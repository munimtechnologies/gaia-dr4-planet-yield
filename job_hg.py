# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for the three Hipparcos-Gaia tests under AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md.

  * Feng et al. 2022 true masses (v0.3.0 rules, fenggrade)
  * Do O et al. 2026 outer giant candidates (v0.4.0 rules, doograde): H1 with its matched control, H2, H3
  * Xiao et al. 2026 outer-giant inclinations (v0.5.0 rules, xiaograde): H1-H4

The grading rules are unchanged. What v0.6.0 fixes is the table set: every DR4 orbit table (nss_two_body_orbit,
nss_multiple_orbits and their _supp tables) and both acceleration tables are read, rows of the multiple-orbit
tables are split into their orbits (dr4tables.components), and each DR3 source maps to its nearest DR4 neighbour.
The original v0.3.0 job (job_feng.py, nss_two_body_orbit only) still runs and is reported next to this one.
DPAC's own exoplanet tables (gaia_exoplanet_candidates, rv_combined_orbital_solutions, rv_constrained_*) are read
for the same stars and reported, never graded.

python job_hg.py --out-dir out [--endpoint URL] [--release gaiadr4|gaiadr3] [--no-control]
(--release gaiadr3 is the dry run on DR3: no wait, no neighbourhood table, DR3 ids used directly.)

Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import csv
import json
import os
import time

import doograde
import dr4tables as dt
import fenggrade
import tapclient
import xiaograde
from fenggrade import num, MJ_MSUN

JOB_VERSION = "0.6"
ENDPOINTS = ["https://gea.esac.esa.int/tap-server/tap", "https://gaia.aip.de/tap"]
NOT_BEFORE_UNIX = 1796211000  # 2026-12-02T11:30:00Z
WAIT_MAX_S = 8 * 3600
HIP_TABLE = "gaiadr3.hipparcos2_best_neighbour"
CONTROL_CHUNKS = 16
CONTROL_SQL = ("SELECT s.source_id FROM gaiadr3.hipparcos2_best_neighbour AS h JOIN gaiadr3.gaia_source AS s "
               "ON s.source_id = h.source_id WHERE s.parallax > 10 AND s.phot_g_mean_mag >= 4.0 AND "
               "s.phot_g_mean_mag <= 11.5 AND s.non_single_star = 0 AND s.source_id >= {lo} AND s.source_id < {hi}")
H2_HIP = 5763


def here(name):
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), name)


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def known_periods(path):
    out = {}
    for r in load_csv(path):
        out.setdefault(int(r["hip"]), []).append(float(r["period_d"]))
    return out


def schema_prefix(endpoint, release):
    """{table_name: set(lower-case columns)} for every table whose name starts with `release`."""
    rows = tapclient.query(endpoint, "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE "
                                     "table_name LIKE '" + release + "%'")
    tabs = {}
    for r in rows:
        tabs.setdefault(r["table_name"].strip(), set()).add(r["column_name"].strip().lower())
    return tabs


def mass_factor(values):
    """Multiply nss_masses m2 by this to get M_J (secondary output only). DR3 stored solar masses; a median below
    2 is read as solar masses, otherwise as Jupiter masses."""
    v = sorted(x for x in values if x is not None and x > 0)
    if not v:
        return None
    return (1.0 / MJ_MSUN) if v[len(v) // 2] < 2.0 else 1.0


def map_ids(order, nb, dr3ids, q):
    """{dr3_source_id: set(DR4 ids)}. Without a neighbourhood table (DR3 dry run) each id maps to itself."""
    ids = sorted({str(i).strip() for i in dr3ids if str(i).strip()})
    if nb is None:
        return {i: {i} for i in ids}
    table, col, has_d = nb
    sel = "dr3_source_id, " + col + (", angular_distance" if has_d else "")
    rows = []
    for k in range(0, len(ids), dt.IN_BATCH):
        _, rr = q(order, "SELECT " + sel + " FROM " + table + " WHERE dr3_source_id IN (" +
                  ",".join(ids[k:k + dt.IN_BATCH]) + ")")
        rows.extend(rr)
    return dt.nearest_counterparts(rows, col, has_d)


def dr4_of(map4, dr3ids):
    out = set()
    for i in dr3ids:
        out |= map4.get(str(i).strip(), set())
    return sorted(out)


def grade_feng(sample, feng_dr3, map4, comps, masses, factor):
    recs = []
    for comp in sample:
        d3 = feng_dr3.get(str(int(comp["hip"])), set())
        d4 = dr4_of(map4, d3)
        o = [c for s in d4 for c in comps.get(s, [])]
        m = [r for s in d4 for r in masses.get(s, [])]
        rec = fenggrade.grade_one(comp, o, m, factor)
        rec["source_ids"] = d4
        rec["orbit_tables_seen"] = sorted({c["_table"] for c in o})
        if not d3:
            rec["status"] = "NO_GAIA_MATCH"
        elif not d4:
            rec["status"] = "NOT_IN_DR4"
        recs.append(rec)
    return {"grade": fenggrade.grade_all(recs), "records": recs}


def flag_set(ids_by_star, comps, accel, known):
    """{star: (flagged, reasons)} by doograde.is_flagged on every orbit component and acceleration row."""
    out = {}
    for star, d4 in ids_by_star.items():
        o = [c for s in d4 for c in comps.get(s, [])]
        a = [r for s in d4 for r in accel.get(s, [])]
        out[star] = doograde.is_flagged(a, o, known.get(star, []))
    return out


def grade_doo(cands, map4, comps, accel, known, control):
    recs, gf, gu = [], [], []
    k = n = 0
    h2 = {"grade": "NOT_IN_DR4"}
    for c in cands:
        hip = int(c["hip"])
        d4 = dr4_of(map4, [c["dr3_source_id"]])
        g = doograde.g_pred(num(c["m_med_mj"]), num(c["a_med_au"]), num(c["parallax_dr3_mas"]))
        rec = {"system": c["system"], "hip": hip, "dr3_source_id": c["dr3_source_id"], "dr4_source_ids": d4,
               "g_pred_mas_yr2": round(g, 5), "rv_trend": int(c["rv_trend"])}
        if not d4:
            rec["status"] = "NOT_IN_DR4"
            recs.append(rec)
            continue
        n += 1
        o = [x for s in d4 for x in comps.get(s, [])]
        a = [r for s in d4 for r in accel.get(s, [])]
        f, why = doograde.is_flagged(a, o, known.get(hip, []))
        rec.update({"status": "IN_DR4", "flagged": f, "reasons": why,
                    "acceleration_rows": [{kk: r.get(kk) for kk in r if not kk.startswith("_")} for r in a]})
        if f:
            k += 1
            gf.append(g)
        else:
            gu.append(g)
        if hip == H2_HIP:
            h2 = doograde.grade_h2(o, a)
        recs.append(rec)
    h1 = doograde.grade_h1(k, n, control.get("flagged", 0), control.get("n", 0))
    h1["control"] = {kk: v for kk, v in control.items() if kk != "ids"}
    trend = [r for r in recs if r.get("status") == "IN_DR4" and r["rv_trend"] == 1]
    other = [r for r in recs if r.get("status") == "IN_DR4" and r["rv_trend"] == 0]
    rep = {"rv_trend_flagged": [sum(1 for r in trend if r["flagged"]), len(trend)],
           "no_trend_flagged": [sum(1 for r in other if r["flagged"]), len(other)]}
    return {"h1": h1, "h2": h2, "h3": doograde.grade_h3(gf, gu), "reported": rep, "records": recs}


def control_rate(order, nb, orbit_t, accel_t, exclude, q):
    """Frozen v0.4.0 control: Hipparcos stars with DR3 parallax > 10 mas, 4.0 <= G <= 11.5, non_single_star = 0,
    minus the candidates; flagged share in DR4 by the same rule (no known-planet exclusion for control stars, which
    can only raise the base rate, i.e. it works against the candidates)."""
    _, rows, pieces = tapclient.query_chunked(order, lambda lo, hi: CONTROL_SQL.format(lo=lo, hi=hi),
                                              n=CONTROL_CHUNKS, q=q)
    d3 = sorted({str(r["source_id"]).strip() for r in rows} - set(exclude))
    map4 = map_ids(order, nb, d3, q)
    all4 = sorted({s for v in map4.values() for s in v})
    orows, of = dt.fetch(order, orbit_t, all4, q)
    arows, af = dt.fetch(order, accel_t, all4, q)
    comps, accel = dt.orbit_components_by_source(orows), dt.by_source(arows)
    flags = flag_set({i: sorted(map4[i]) for i in map4 if map4[i]}, comps, accel, {})
    return {"n_dr3": len(d3), "n": len(flags), "flagged": sum(1 for f, _ in flags.values() if f),
            "query_pieces": pieces, "failed_tables": of + af}


def grade_xiao(sample, map4, comps):
    obd = {}
    for s in sample:
        d4 = dr4_of(map4, [s["dr3_source_id"]])
        obd[s["dr3_source_id"]] = [c for x in d4 for c in comps.get(x, [])]
    g = xiaograde.grade_all(sample, obd)
    for r in g["records"]:
        r["in_dr4"] = bool(dr4_of(map4, [r["dr3_source_id"]]))
        r["orbit_tables_seen"] = sorted({c["_table"] for c in obd.get(r["dr3_source_id"], [])})
    return g


def strip(rows):
    return [{k: v for k, v in r.items() if str(v).strip() != ""} for r in rows]


def main(argv=None, q=tapclient.query_any, get_schema=schema_prefix, now=time.time, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    ap.add_argument("--no-control", action="store_true")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    rel = a.release
    res = {"rules": "AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md (grading rules v0.3.0, v0.4.0, v0.5.0)",
           "job_version": JOB_VERSION, "release": rel,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if rel == "gaiadr4" and now() < NOT_BEFORE_UNIX:
        wait = NOT_BEFORE_UNIX - now()
        if wait > WAIT_MAX_S:
            res["status"] = "TOO_EARLY"
            return finish(a.out_dir, res, {})
        res["waited_s"] = round(wait)
        sleep(wait)
    endpoints = [a.endpoint] if a.endpoint else list(ENDPOINTS)
    tabs, schema_ep = {}, None
    for ep in endpoints:
        try:
            tabs = get_schema(ep, rel)
            if tabs:
                schema_ep = ep
                break
        except Exception as e:
            tapclient.LOG.append({"endpoint_error": ep, "error": str(e)[:300]})
    if schema_ep is None:
        res["status"] = "NO_RELEASE_TABLES"
        return finish(a.out_dir, res, {})
    order = [schema_ep] + [e for e in endpoints if e != schema_ep]
    res["endpoint"] = schema_ep
    orbit_t = dt.find_tables(tabs, rel, dt.ORBIT_SHORTS)
    accel_t = dt.find_tables(tabs, rel, dt.ACCEL_SHORTS)
    mass_t = dt.find_tables(tabs, rel, dt.MASS_SHORTS + ("binary_masses",), need=("source_id", "m2"))
    dpac_t = dt.find_tables(tabs, rel, dt.DPAC_SHORTS)
    nb = None if rel == "gaiadr3" else dt.find_neighbourhood(tabs, rel)
    res["tables"] = {"orbit": orbit_t, "acceleration": accel_t, "masses": mass_t, "dpac_reported": dpac_t,
                     "neighbourhood": list(nb) if nb else None}
    if not orbit_t:
        res["status"] = "NO_ORBIT_TABLES"
        return finish(a.out_dir, res, {})
    feng = load_csv(here("feng22_sample.csv"))
    doo = doograde.load_candidates(here("doo26_candidates.csv"))
    xiao = xiaograde.load_sample(here("xiao26_sample.csv"))
    known = known_periods(here("known_planets_doo26.csv"))
    try:
        hips = sorted({int(r["hip"]) for r in feng})
        _, rows = q(order, "SELECT original_ext_source_id, source_id FROM " + HIP_TABLE +
                    " WHERE original_ext_source_id IN (" + ",".join(str(h) for h in hips) + ")")
        feng_dr3 = {}
        for r in rows:
            feng_dr3.setdefault(str(int(float(str(r["original_ext_source_id"]).strip()))), set()).add(
                str(r["source_id"]).strip())
        res["feng_hip_matched"] = len(feng_dr3)
        all3 = {i for v in feng_dr3.values() for i in v} | {c["dr3_source_id"] for c in doo} | \
               {s["dr3_source_id"] for s in xiao}
        map4 = map_ids(order, nb, all3, q)
        res["dr3_mapped"] = [sum(1 for i in all3 if map4.get(i)), len(all3)]
        res["dr3_with_several_nearest"] = sorted(i for i in all3 if len(map4.get(i, ())) > 1)
        all4 = sorted({s for i in all3 for s in map4.get(i, ())})
        orows, of = dt.fetch(order, orbit_t, all4, q)
        arows, af = dt.fetch(order, accel_t, all4, q)
        mrows, mf = dt.fetch(order, mass_t, all4, q)
        drows, df = dt.fetch(order, dpac_t, all4, q)
        res["failed_tables"] = of + af + mf + df
        factor = None
        if mass_t:
            try:
                _, smp = q(order, "SELECT TOP 999 m2 FROM " + mass_t[0][1] + " WHERE m2 > 0")
                factor = mass_factor([num(r.get("m2")) for r in smp])
            except Exception as e:
                tapclient.LOG.append({"mass_unit_error": str(e)[:300]})
        res["m2_to_mj_factor"] = factor
        comps = dt.orbit_components_by_source(orows)
        accel, masses, dpac = dt.by_source(arows), dt.by_source(mrows), dt.by_source(drows)
        layout = {}
        for lst in comps.values():
            for c in lst:
                key = "%s#%d" % (c["_table"], c["_component"])
                layout[key] = layout.get(key, 0) + 1
        res["component_layout"] = layout
        if a.no_control:
            control = {"skipped": True, "n": 0, "flagged": 0}
        else:
            try:
                control = control_rate(order, nb, orbit_t, accel_t, {c["dr3_source_id"] for c in doo}, q)
            except Exception as e:
                control = {"failed": str(e)[:300], "n": 0, "flagged": 0}
    except Exception as e:
        res["status"] = "QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res, {})
    res["feng"] = grade_feng(feng, feng_dr3, map4, comps, masses, factor)
    res["doo"] = grade_doo(doo, map4, comps, accel, known, control)
    res["xiao"] = grade_xiao(xiao, map4, comps)
    rep = {}
    for name, ids in ([("feng:" + c["companion"], dr4_of(map4, feng_dr3.get(str(int(c["hip"])), ()))) for c in feng]
                      + [("doo:" + c["system"], dr4_of(map4, [c["dr3_source_id"]])) for c in doo]
                      + [("xiao:" + s["companion"], dr4_of(map4, [s["dr3_source_id"]])) for s in xiao]):
        got = [r for i in ids for r in dpac.get(i, [])]
        if got:
            rep[name] = strip(got)
    res["dpac_rows_reported"] = rep
    res["status"] = "GRADED"
    return finish(a.out_dir, res, comps)


def finish(out_dir, res, comps):
    with open(os.path.join(out_dir, "hg_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "hg_orbit_components.json"), "w") as fh:
        json.dump(comps, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "hg_queries.json"), "w") as fh:
        json.dump(tapclient.LOG, fh, indent=1)
    summary = {"status": res.get("status")}
    if res.get("status") == "GRADED":
        summary.update({"feng": res["feng"]["grade"].get("grade"), "feng_direction": res["feng"]["grade"].get(
            "direction"), "doo_h1": res["doo"]["h1"].get("grade"), "doo_h2": res["doo"]["h2"].get("grade"),
            "doo_h3": res["doo"]["h3"].get("grade"), "xiao_h2": res["xiao"]["h2"].get("grade"),
            "xiao_h3": res["xiao"]["h3"].get("grade")})
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
