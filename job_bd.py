# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for the Gaia DR4 brown-dwarf-yield test (AMENDMENT-2026-11-30-brown-dwarfs.md, v0.2.0).

python job_bd.py --out-dir out [--endpoint URL] [--release gaiadr4]

Standard library only. Steps: (1) list the release tables; (2) find nss_masses (source_id, m1, m2),
nss_two_body_orbit (source_id, period, nss_solution_type) and gaia_source (source_id, parallax, phot_g_mean_mag);
(3) read the unit of m2 from the median of 999 positive values; (4) read every nss_masses row with
10 <= m2 <= 80 M_J (1% slack in the query; the exact rule is applied in Python) joined to its orbit and source,
in 64 source_id ranges; (5) count and grade with bdgrade. Made with AI agents working in MV2's name.
"""
import argparse
import json
import os
import time

import bdgrade
import job_planets
import tapclient

JOB_VERSION = "0.2"
ENDPOINTS = list(job_planets.ENDPOINTS)
NOT_BEFORE_UNIX = job_planets.NOT_BEFORE_UNIX  # 2026-12-02T11:30:00Z
WAIT_MAX_S = 8 * 3600
CHUNKS = 64


def build_query(mt, ot, gs, lo_m2, hi_m2):
    sel = ("SELECT m.source_id, m.m1, m.m2, o.period, o.nss_solution_type, g.parallax, g.phot_g_mean_mag FROM "
           + mt + " AS m JOIN " + ot + " AS o ON o.source_id = m.source_id JOIN " + gs +
           " AS g ON g.source_id = m.source_id WHERE m.m2 >= " + repr(lo_m2) + " AND m.m2 <= " + repr(hi_m2))
    return lambda lo, hi: sel + " AND m.source_id >= " + str(lo) + " AND m.source_id < " + str(hi)


def main(argv=None, q=tapclient.query_any, get_schema=job_planets.schema_prefix, now=time.time,
         sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    res = {"rules": "AMENDMENT-2026-11-30-brown-dwarfs.md v0.2.0", "job_version": JOB_VERSION,
           "release": a.release, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    if a.release == "gaiadr4" and now() < NOT_BEFORE_UNIX:
        wait = NOT_BEFORE_UNIX - now()
        if wait > WAIT_MAX_S:
            res["status"] = "TOO_EARLY"
            return finish(a.out_dir, res)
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
        return finish(a.out_dir, res)
    order = [schema_ep] + [e for e in endpoints if e != schema_ep]
    res["endpoint"] = schema_ep
    mt = job_planets.find_table(tabs, a.release, "nss_masses", {"source_id", "m1", "m2"})
    ot = job_planets.find_table(tabs, a.release, "nss_two_body_orbit", {"source_id", "period", "nss_solution_type"})
    gs = job_planets.find_table(tabs, a.release, "gaia_source", {"source_id", "parallax", "phot_g_mean_mag"})
    res["tables"] = {"nss_masses": mt, "nss_two_body_orbit": ot, "gaia_source": gs}
    if not (mt and ot and gs):
        res["status"] = "NO_TABLES"
        return finish(a.out_dir, res)
    try:
        _, sample = q(order, "SELECT TOP 999 m2 FROM " + mt + " WHERE m2 > 0")
        unit, factor = bdgrade.mass_unit([bdgrade.num(r.get("m2")) for r in sample])
        res["m2_unit"], res["m2_unit_sample"] = unit, len(sample)
        if factor is None:
            res["status"] = "NO_MASS_VALUES"
            return finish(a.out_dir, res)
        lo_m2 = 0.99 * bdgrade.HOLL["m2_min_mj"] / factor
        hi_m2 = 1.01 * bdgrade.HOLL["m2_max_mj"] / factor
        used, rows, pieces = tapclient.query_chunked(order, build_query(mt, ot, gs, lo_m2, hi_m2), n=CHUNKS, q=q)
    except Exception as e:
        res["status"] = "QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res)
    res["read_endpoints"], res["pieces"] = used, pieces
    an = bdgrade.analyse(rows, factor)
    res["analysis"] = an
    res["grades"] = bdgrade.grade_all(an)
    res["status"] = "UNGRADABLE" if an["rows_astrometric"] == 0 else "GRADED"
    with open(os.path.join(a.out_dir, "bd_rows.json"), "w") as fh:
        json.dump(rows, fh)
    return finish(a.out_dir, res)


def finish(out_dir, res):
    with open(os.path.join(out_dir, "bd_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "bd_queries.json"), "w") as fh:
        json.dump(tapclient.LOG, fh, indent=1)
    print(json.dumps({k: res.get(k) for k in ("status", "m2_unit")}))
    print(json.dumps({k: v.get("grade") for k, v in res.get("grades", {}).items()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
