# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for the Gaia DR4 exoplanet-yield test (PREREGISTRATION.md v0.1.0, frozen 2026-11-30).

python job_planets.py --out-dir out [--endpoint URL] [--release gaiadr4]

Standard library only. Steps: (1) list every table of the release (TAP_SCHEMA, any schema whose name starts with
the release name); (2) find the exoplanet candidate table (exact name <schema>.gaia_exoplanet_candidates, else the
first table whose name contains both 'exoplanet' and 'candidate'); (3) read it in full (source_id ranges) and
check the row count against SELECT COUNT(*); (4) if it has no host-mass column, look up m1 in nss_masses;
(5) positive controls HIP 66074 b and Gaia-4 b; (6) reported, not graded: rows of nss_masses with m2 < 13 M_J;
(7) grade every forecast in forecasts.csv with planetgrade; write results.json and candidates_summary.csv.
Made with AI agents working in MV2's name.
"""
import argparse
import csv
import json
import os
import time

import planetgrade
import tapclient

JOB_VERSION = "0.1"
ENDPOINTS = ["https://gea.esac.esa.int/tap-server/tap", "https://gaia.aip.de/tap"]
NOT_BEFORE_UNIX = 1796211000  # 2026-12-02T11:30:00Z
WAIT_MAX_S = 8 * 3600
CHUNKS = 16
IN_BATCH = 400
# Positive controls: astrometric planets found in Gaia DR3 data and confirmed (NASA Exoplanet Archive, 2026-11-30).
CONTROLS = [("HIP 66074 b", "1712614124767394816", 203.1635632, 75.0071038),
            ("Gaia-4 b", "1457486023639239296", 209.5063762, 31.6954898)]


def schema_prefix(endpoint, release, opener=None):
    """{table_name: set(lower-case columns)} for every table in any schema whose name starts with `release`."""
    kw = {"opener": opener} if opener else {}
    rows = tapclient.query(endpoint, "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE "
                           "table_name LIKE '" + release + "%'", **kw)
    tabs = {}
    for r in rows:
        tabs.setdefault(r["table_name"].strip(), set()).add(r["column_name"].strip().lower())
    return tabs


def find_candidate_table(tabs, release):
    names = sorted(tabs)
    for n in names:
        if n.lower() == release + ".gaia_exoplanet_candidates":
            return n
    for n in names:
        if n.lower().split(".")[-1] == "gaia_exoplanet_candidates":
            return n
    for n in names:
        low = n.lower().split(".")[-1]
        if "exoplanet" in low and "candidate" in low:
            return n
    return None


def find_table(tabs, release, short, need):
    for n in sorted(tabs):
        if n.lower() == release + "." + short and need <= tabs[n]:
            return n
    for n in sorted(tabs):
        if n.lower().split(".")[-1] == short and need <= tabs[n]:
            return n
    return None


def read_table(order, table, cols, q):
    if "source_id" in cols:
        base = "SELECT * FROM " + table + " WHERE source_id >= {lo} AND source_id < {hi}"
        used, rows, _ = tapclient.query_chunked(order, lambda lo, hi: base.format(lo=lo, hi=hi), n=CHUNKS, q=q)
        return ",".join(used), rows
    ep, rows = q(order, "SELECT * FROM " + table)
    return ep, rows


def count_rows(order, table, q):
    _, rows = q(order, "SELECT COUNT(*) AS n FROM " + table)
    return int(float(list(rows[0].values())[0]))


def host_masses(order, table, ids, q):
    out = {}
    ids = sorted(set(i for i in ids if i))
    for k in range(0, len(ids), IN_BATCH):
        part = ids[k:k + IN_BATCH]
        _, rows = q(order, "SELECT source_id, m1 FROM " + table + " WHERE source_id IN (" + ",".join(part) + ")")
        for r in rows:
            sid = str(r.get("source_id", "")).strip()
            v = planetgrade.num(r.get("m1"))
            if sid and v is not None and sid not in out:
                out[sid] = v
    return out


def controls(order, tabs, release, cand_ids, q):
    nb = None
    for n, cols in sorted(tabs.items()):
        if "dr3_source_id" in cols and ("dr4_source_id" in cols or "source_id" in cols):
            nb = (n, "dr4_source_id" if "dr4_source_id" in cols else "source_id")
            break
    src = find_table(tabs, release, "gaia_source", {"source_id", "ra", "dec"})
    found = []
    for name, dr3id, ra, dec in CONTROLS:
        ids, how = {dr3id}, ["dr3_id"]
        if nb:
            try:
                _, rows = q(order, "SELECT " + nb[1] + " FROM " + nb[0] + " WHERE dr3_source_id = " + dr3id)
                new = {str(r[nb[1]]).strip() for r in rows}
                if new:
                    ids |= new
                    how.append("neighbourhood")
            except Exception as e:
                tapclient.LOG.append({"control_error": name, "step": "neighbourhood", "error": str(e)[:300]})
        if src:
            try:
                _, rows = q(order, "SELECT source_id FROM " + src + " WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
                            "CIRCLE('ICRS'," + repr(ra) + "," + repr(dec) + ",0.000277778))")
                new = {str(r["source_id"]).strip() for r in rows}
                if new:
                    ids |= new
                    how.append("cone_1arcsec")
            except Exception as e:
                tapclient.LOG.append({"control_error": name, "step": "cone", "error": str(e)[:300]})
        found.append({"name": name, "ids_checked": sorted(ids), "how": how, "in_catalogue": bool(ids & cand_ids)})
    return found


def nss_m2_count(order, table, q):
    """Reported only: distinct source_id in nss_masses with m2 below 13 M_J (m2 in solar masses, as in DR3)."""
    lim = repr(planetgrade.PLANET_MAX_MJ * planetgrade.MJ_MSUN)
    base = ("SELECT COUNT(DISTINCT source_id) AS n FROM " + table + " WHERE m2 > 0 AND m2 < " + lim +
            " AND source_id >= {lo} AND source_id < {hi}")
    _, rows, _ = tapclient.query_chunked(order, lambda lo, hi: base.format(lo=lo, hi=hi), n=CHUNKS, q=q)
    return sum(int(float(list(r.values())[0])) for r in rows)


def main(argv=None, q=tapclient.query_any, get_schema=schema_prefix, now=time.time, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "forecasts.csv"), newline="") as fh:
        forecasts = list(csv.DictReader(line for line in fh if not line.startswith("#")))
    res = {"rules": "PREREGISTRATION.md v0.1.0", "job_version": JOB_VERSION, "release": a.release,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if a.release == "gaiadr4" and now() < NOT_BEFORE_UNIX:
        wait = NOT_BEFORE_UNIX - now()
        if wait > WAIT_MAX_S:
            res["status"] = "TOO_EARLY"
            return finish(a.out_dir, res, [])
        res["waited_s"] = round(wait)
        sleep(wait)
    endpoints = [a.endpoint] if a.endpoint else list(ENDPOINTS)
    tabs, schema_ep = {}, None
    for ep in endpoints:
        try:
            tabs = get_schema(ep, a.release)
            if tabs:
                schema_ep = ep
                break
        except Exception as e:
            tapclient.LOG.append({"endpoint_error": ep, "error": str(e)[:300]})
    if schema_ep is None:
        res["status"] = "NO_RELEASE_TABLES"
        return finish(a.out_dir, res, [])
    order = [schema_ep] + [e for e in endpoints if e != schema_ep]
    res["endpoint"] = schema_ep
    json.dump({k: sorted(v) for k, v in tabs.items()}, open(os.path.join(a.out_dir, "schema.json"), "w"), indent=1)
    # Reported only: nss_masses m2 < 13 M_J (main and _supp tables).
    rep = {}
    for short in ("nss_masses", "nss_masses_supp"):
        t = find_table(tabs, a.release, short, {"source_id", "m2"})
        if t:
            try:
                rep[t] = nss_m2_count(order, t, q)
            except Exception as e:
                rep[t] = "query failed: " + str(e)[:200]
    res["reported_nss_masses_m2_below_13mj"] = rep
    table = find_candidate_table(tabs, a.release)
    res["candidate_table"] = table
    if not table:
        res["status"] = "NO_CANDIDATE_TABLE"
        return finish(a.out_dir, res, [])
    try:
        ep, rows = read_table(order, table, tabs[table], q)
        res["read_endpoint"] = ep
        expected = count_rows(order, table, q)
    except Exception as e:
        res["status"] = "INCOMPLETE_QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res, [])
    res["rows_read"], res["rows_counted_by_server"] = len(rows), expected
    hm = None
    if not planetgrade.pick(tabs[table], planetgrade.M1_COLS):
        mt = find_table(tabs, a.release, "nss_masses", {"source_id", "m1"})
        if mt:
            try:
                hm = host_masses(order, mt, [str(r.get("source_id", "")).strip() for r in rows], q)
            except Exception as e:
                tapclient.LOG.append({"host_mass_error": str(e)[:300]})
    an = planetgrade.analyse(rows, hm)
    res["analysis"] = an
    cand_ids = {str(r.get("source_id", "")).strip() for r in rows}
    ctrl = controls(order, tabs, a.release, cand_ids, q)
    res["controls"] = ctrl
    n_ok = sum(1 for c in ctrl if c["in_catalogue"])
    graded = planetgrade.grade_all(an, forecasts, n_ok, len(ctrl))
    if len(rows) != expected:
        res["status"] = "INCOMPLETE_ROW_COUNT"  # never grade a partial read
        res["grades_if_complete"] = graded
    else:
        res["status"] = "GRADED"
        res.update(graded)
    return finish(a.out_dir, res, rows)


def finish(out_dir, res, rows):
    with open(os.path.join(out_dir, "candidates.csv"), "w", newline="") as fh:
        cols = sorted({k for r in rows for k in r})
        w = csv.DictWriter(fh, fieldnames=cols or ["source_id"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    json.dump(res, open(os.path.join(out_dir, "results.json"), "w"), indent=1, default=str)
    json.dump(tapclient.LOG, open(os.path.join(out_dir, "queries.json"), "w"), indent=1)
    print(json.dumps({k: res.get(k) for k in ("status", "candidate_table", "rows_read")}, default=str))
    print(json.dumps({k: v.get("grade") for k, v in res.get("grades", {}).items()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
