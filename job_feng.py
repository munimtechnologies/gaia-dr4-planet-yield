# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for AMENDMENT-2026-11-30-feng22-masses.md (gaia-dr4-planet-yield v0.3.0).

python job_feng.py --out-dir out [--endpoint URL] [--release gaiadr4|gaiadr3]

Standard library only. Steps: (0) re-check every frozen row of feng22_sample.csv against IOP's machine-readable
table (reported; a row whose period or mass is not found in the file's line for that companion is listed);
(1) list the release tables; (2) Hipparcos -> Gaia DR3 source_id with gaiadr3.hipparcos2_best_neighbour;
(3) DR3 -> release source_id through any table with a dr3_source_id column (plus the DR3 id itself);
(4) read every nss_two_body_orbit row and every nss_masses (DR3: binary_masses) row of those sources;
(5) grade with fenggrade. --release gaiadr3 is the positive-control dry run on DR3 (no waiting).
Made with AI agents working in MV2's name.
"""
import argparse
import csv
import json
import os
import time
import urllib.request

import bdgrade
import fenggrade
import job_planets
import tapclient

JOB_VERSION = "0.3"
ENDPOINTS = list(job_planets.ENDPOINTS)
NOT_BEFORE_UNIX = job_planets.NOT_BEFORE_UNIX  # 2026-12-02T11:30:00Z
WAIT_MAX_S = 8 * 3600
MRT_URL = "https://content.cld.iop.org/journals/0067-0049/262/1/21/revision1/apjsac7e57t3_mrt.txt"
HIP_TABLE = "gaiadr3.hipparcos2_best_neighbour"


def load_sample(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def check_mrt(sample, text):
    """For each frozen row, the file line(s) starting with the companion name must contain its period (d) and
    mass as whitespace-separated tokens. Returns {"verified": n, "problems": [...]}."""
    lines = text.splitlines()
    ok, problems = 0, []
    for r in sample:
        name = r["companion"].strip()
        cand = [ln for ln in lines if ln.startswith(name + " ") or ln.startswith(name + "\t")]
        hit = any(r["per_d"] in ln.split() and r["mc_mj"] in ln.split() for ln in cand)
        if hit:
            ok += 1
        else:
            problems.append({"companion": name, "lines_found": len(cand)})
    return {"verified": ok, "of": len(sample), "problems": problems}


def fetch_text(url, opener=urllib.request.urlopen, timeout=120):
    req = urllib.request.Request(url, headers={"User-Agent": tapclient.UA})
    with opener(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def in_list(ids):
    return ",".join(str(i) for i in ids)


def find_neighbourhood(tabs):
    for n, cols in sorted(tabs.items()):
        if "dr3_source_id" in cols and ("dr4_source_id" in cols or "source_id" in cols):
            return n, ("dr4_source_id" if "dr4_source_id" in cols else "source_id")
    return None


def main(argv=None, q=tapclient.query_any, get_schema=job_planets.schema_prefix, now=time.time,
         sleep=time.sleep, fetch=fetch_text):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    here = os.path.dirname(os.path.abspath(__file__))
    sample = load_sample(os.path.join(here, "feng22_sample.csv"))
    res = {"rules": "AMENDMENT-2026-11-30-feng22-masses.md v0.3.0", "job_version": JOB_VERSION,
           "release": a.release, "n_sample": len(sample),
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if a.release == "gaiadr4" and now() < NOT_BEFORE_UNIX:
        wait = NOT_BEFORE_UNIX - now()
        if wait > WAIT_MAX_S:
            res["status"] = "TOO_EARLY"
            return finish(a.out_dir, res, [])
        res["waited_s"] = round(wait)
        sleep(wait)
    try:
        res["mrt_check"] = check_mrt(sample, fetch(MRT_URL))
    except Exception as e:
        res["mrt_check"] = {"unreachable": str(e)[:200]}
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
    ot = job_planets.find_table(tabs, a.release, "nss_two_body_orbit", {"source_id", "period", "nss_solution_type"})
    mt = (job_planets.find_table(tabs, a.release, "nss_masses", {"source_id", "m2"}) or
          job_planets.find_table(tabs, a.release, "binary_masses", {"source_id", "m2"}))
    res["tables"] = {"orbit": ot, "masses": mt}
    if not ot:
        res["status"] = "NO_TABLES"
        return finish(a.out_dir, res, [])
    try:
        hips = sorted({int(r["hip"]) for r in sample})
        _, rows = q(order, "SELECT original_ext_source_id, source_id FROM " + HIP_TABLE +
                    " WHERE original_ext_source_id IN (" + in_list(hips) + ")")
        dr3 = {}
        for r in rows:
            dr3.setdefault(str(int(float(str(r["original_ext_source_id"]).strip()))), set()).add(
                str(r["source_id"]).strip())
        res["hip_matched"] = len(dr3)
        ids = {h: set(s) for h, s in dr3.items()}
        nb = None if a.release == "gaiadr3" else find_neighbourhood(tabs)
        res["neighbourhood_table"] = nb[0] if nb else None
        if nb:
            all3 = sorted({i for s in dr3.values() for i in s})
            _, nrows = q(order, "SELECT dr3_source_id, " + nb[1] + " FROM " + nb[0] + " WHERE dr3_source_id IN (" +
                         in_list(all3) + ")")
            back = {}
            for r in nrows:
                back.setdefault(str(r["dr3_source_id"]).strip(), set()).add(str(r[nb[1]]).strip())
            for h in ids:
                for i in list(dr3[h]):
                    ids[h] |= back.get(i, set())
        allids = sorted({i for s in ids.values() for i in s})
        orbit_rows, mass_rows, factor = [], [], None
        if allids:
            _, orbit_rows = q(order, "SELECT * FROM " + ot + " WHERE source_id IN (" + in_list(allids) + ")")
            if mt:
                _, mass_rows = q(order, "SELECT * FROM " + mt + " WHERE source_id IN (" + in_list(allids) + ")")
                _, smp = q(order, "SELECT TOP 999 m2 FROM " + mt + " WHERE m2 > 0")
                res["m2_unit"], factor = bdgrade.mass_unit([bdgrade.num(r.get("m2")) for r in smp])
    except Exception as e:
        res["status"] = "QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res, [])
    by_id_o, by_id_m = {}, {}
    for r in orbit_rows:
        by_id_o.setdefault(str(r.get("source_id", "")).strip(), []).append(r)
    for r in mass_rows:
        by_id_m.setdefault(str(r.get("source_id", "")).strip(), []).append(r)
    records = []
    for comp in sample:
        sids = sorted(ids.get(str(int(comp["hip"])), set()))
        o = [r for s in sids for r in by_id_o.get(s, [])]
        m = [r for s in sids for r in by_id_m.get(s, [])]
        rec = fenggrade.grade_one(comp, o, m, factor)
        rec["source_ids"] = sids
        if not sids:
            rec["status"] = "NO_GAIA_MATCH"
        records.append(rec)
    res["grade"] = fenggrade.grade_all(records)
    res["status"] = "GRADED" if res["grade"]["grade"] != "TOO_FEW_TO_GRADE" else "TOO_FEW_TO_GRADE"
    return finish(a.out_dir, res, records, orbit_rows)


def finish(out_dir, res, records, orbit_rows=None):
    with open(os.path.join(out_dir, "feng_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "feng_records.json"), "w") as fh:
        json.dump(records, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "feng_orbit_rows.json"), "w") as fh:
        json.dump(orbit_rows or [], fh, indent=1, default=str)
    with open(os.path.join(out_dir, "feng_queries.json"), "w") as fh:
        json.dump(tapclient.LOG, fh, indent=1)
    g = res.get("grade", {})
    print(json.dumps({"status": res.get("status"), "grade": g.get("grade"), "direction": g.get("direction"),
                      "n_graded": g.get("n_graded")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
