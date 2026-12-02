# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for AMENDMENT-2026-12-01-hst-fgs-masses.md: Hubble FGS true masses (ups And c and d,
HD 202206 B and c, HD 128311 c) against Gaia DR4's own astrometric orbits.

Uses the same table discovery, DR3 -> DR4 nearest-neighbour match, orbit-table set (every orbit table and _supp
table, multiple-orbit rows split into orbits) and DR4 column-name adapter as job_hg.py (v0.6.0 / v0.7.0).
Acceleration rows and DPAC's own exoplanet tables are reported for the same stars, never graded.

python job_fgs.py --out-dir out [--endpoint URL] [--release gaiadr4|gaiadr3]
Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import json
import os
import time

import dr4tables as dt
import fgsgrade
import job_hg
import tapclient

JOB_VERSION = "0.8"


def here(name):
    return os.path.join(os.path.dirname(os.path.abspath(__file__)), name)


def finish(out_dir, res):
    with open(os.path.join(out_dir, "fgs_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "fgs_queries.json"), "w") as fh:
        json.dump(tapclient.LOG, fh, indent=1)
    print(json.dumps({"status": res.get("status"), "headline": res.get("headline"),
                      "mutual": [p.get("grade") for p in res.get("pairs", [])]}))
    return 0


def main(argv=None, q=tapclient.query_any, get_schema=job_hg.schema_prefix, now=time.time, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    rel = a.release
    res = {"rules": "AMENDMENT-2026-12-01-hst-fgs-masses.md", "job_version": JOB_VERSION, "release": rel,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if rel == "gaiadr4" and now() < job_hg.NOT_BEFORE_UNIX:
        wait = job_hg.NOT_BEFORE_UNIX - now()
        if wait > job_hg.WAIT_MAX_S:
            res["status"] = "TOO_EARLY"
            return finish(a.out_dir, res)
        res["waited_s"] = round(wait)
        sleep(wait)
    endpoints = [a.endpoint] if a.endpoint else list(job_hg.ENDPOINTS)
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
        return finish(a.out_dir, res)
    order = [schema_ep] + [e for e in endpoints if e != schema_ep]
    res["endpoint"] = schema_ep
    orbit_t = dt.find_tables(tabs, rel, dt.ORBIT_SHORTS)
    accel_t = dt.find_tables(tabs, rel, dt.ACCEL_SHORTS)
    dpac_t = dt.find_tables(tabs, rel, dt.DPAC_SHORTS)
    nb = None if rel == "gaiadr3" else dt.find_neighbourhood(tabs, rel)
    res["tables"] = {"orbit": orbit_t, "acceleration": accel_t, "dpac_reported": dpac_t,
                     "neighbourhood": list(nb) if nb else None}
    if not orbit_t:
        res["status"] = "NO_ORBIT_TABLES"
        return finish(a.out_dir, res)
    targets = fgsgrade.load_targets(here("fgs_targets.csv"))
    systems = {}
    for t in targets:
        systems.setdefault(t["system"], []).append(t)
    try:
        d3 = {t["dr3_source_id"] for t in targets}
        map4 = job_hg.map_ids(order, nb, d3, q)
        all4 = sorted({s for i in d3 for s in map4.get(i, ())})
        orows, of = dt.fetch(order, orbit_t, all4, q)
        arows, af = dt.fetch(order, accel_t, all4, q)
        drows, df = dt.fetch(order, dpac_t, all4, q)
        res["failed_tables"] = of + af + df
    except Exception as e:
        res["status"] = "QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res)
    comps = dt.orbit_components_by_source(orows)
    accel, dpac = dt.by_source(arows), dt.by_source(drows)
    res["systems"], res["records"], res["pairs"], res["headline"] = {}, [], [], {}
    for name, ts in sorted(systems.items()):
        ids4 = job_hg.dr4_of(map4, [ts[0]["dr3_source_id"]])
        cs = [c for s in ids4 for c in comps.get(s, [])]
        recs, pairs = fgsgrade.grade_system(ts, cs)
        if not ids4:
            for r in recs:
                r["status"], r["grade"] = "NOT_IN_DR4", "UNGRADED"
        res["records"].extend(recs)
        res["pairs"].extend(pairs)
        res["headline"][name] = fgsgrade.headline(recs, name)
        res["systems"][name] = {
            "dr3_source_id": ts[0]["dr3_source_id"], "dr4_source_ids": ids4,
            "orbit_components": cs,
            "acceleration_rows": job_hg.strip([r for s in ids4 for r in accel.get(s, [])]),
            "dpac_rows": job_hg.strip([r for s in ids4 for r in dpac.get(s, [])])}
    res["status"] = "GRADED"
    return finish(a.out_dir, res)


if __name__ == "__main__":
    raise SystemExit(main())
