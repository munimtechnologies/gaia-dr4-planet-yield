# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Release-day job for AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md: fetch Gaia DR4 epoch astrometry of
upsilon Andromedae and fit it jointly with the frozen radial-velocity ephemeris of planets c and d (eafit.py).

Source match: the DR3 source (348020482735930112) maps to its nearest DR4 neighbour in dr3_neighbourhood (v0.6.0
rule, job_hg.map_ids). Epoch data: first any DR4 TAP table whose name contains 'epoch_astrometry', then ESA's
DataLink service (several RETRIEVAL_TYPE / ID / FORMAT spellings, because the DR4 values were not public when this
was frozen). The first download that yields transits is used; every attempt is logged.

python job_ea.py --out-dir out [--endpoint URL] [--release gaiadr4]
Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import json
import os
import time
import urllib.parse
import urllib.request

import dr4tables as dt
import eafit
import job_hg
import tapclient

JOB_VERSION = "0.9"
UPS_AND_DR3 = "348020482735930112"
DATALINK = "https://gea.esac.esa.int/data-server/data"


def datalink_urls(sid):
    out = []
    for rt in ("EPOCH_ASTROMETRY", "EPOCH_ASTROMETRY_INDIVIDUAL"):
        for ident in (sid, "Gaia DR4 " + sid):
            for fmt in ("CSV", "ECSV", "VOTABLE"):
                q = {"RETRIEVAL_TYPE": rt, "ID": ident, "RELEASE": "Gaia DR4", "FORMAT": fmt,
                     "DATA_STRUCTURE": "INDIVIDUAL"}
                out.append(DATALINK + "?" + urllib.parse.urlencode(q))
    return out


def http_get(url, timeout=600):
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-planet-yield/0.9 (research)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def write_transits(path, transits):
    keys = ("transit", "t_jd", "psi", "pf", "w", "sigma", "n_ccd")
    with open(path, "w") as fh:
        fh.write(",".join(keys) + "\n")
        for t in transits:
            fh.write(",".join(repr(t[k]) if isinstance(t[k], float) else str(t[k]) for k in keys) + "\n")


def finish(out_dir, res):
    with open(os.path.join(out_dir, "ea_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    with open(os.path.join(out_dir, "ea_queries.json"), "w") as fh:
        json.dump(tapclient.LOG, fh, indent=1)
    p = res.get("primary") or {}
    print(json.dumps({"status": res.get("status"), "headline": p.get("headline"),
                      "grades": {k: v.get("grade") for k, v in (p.get("records") or {}).items()},
                      "mutual": (p.get("mutual") or {}).get("grade")}))
    return 0


def main(argv=None, q=tapclient.query_any, get_schema=job_hg.schema_prefix, get=http_get, now=time.time,
         sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--data-dir", default="")
    ap.add_argument("--endpoint", default="")
    ap.add_argument("--release", default="gaiadr4")
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    rel = a.release
    res = {"rules": "AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md", "job_version": JOB_VERSION, "release": rel,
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
    nb = None if rel == "gaiadr3" else dt.find_neighbourhood(tabs, rel)
    try:
        map4 = job_hg.map_ids(order, nb, [UPS_AND_DR3], q)
    except Exception as e:
        res["status"] = "QUERY_FAILED"
        res["error"] = str(e)[:300]
        return finish(a.out_dir, res)
    ids4 = job_hg.dr4_of(map4, [UPS_AND_DR3])
    res["dr4_source_ids"] = ids4
    if not ids4:
        res["status"] = "NOT_IN_DR4"
        return finish(a.out_dir, res)
    sid = ids4[0]
    attempts, transits, info = [], [], {}
    ea_tabs = sorted(n for n in tabs if "epoch_astrometry" in dt.short_name(n) and "source_id" in tabs[n])
    for t in ea_tabs:
        try:
            _, rows = q(order, "SELECT * FROM " + t + " WHERE source_id = " + sid)
            transits, info = eafit.transits_from_rows(rows, sid)
            attempts.append({"tap": t, "rows": len(rows), "transits": len(transits), "why": info.get("why")})
            if transits:
                break
        except Exception as e:
            attempts.append({"tap": t, "error": str(e)[:300]})
    if not transits:
        for url in datalink_urls(sid):
            try:
                blob = get(url)
                rows = eafit.parse_table(blob)
                transits, info = eafit.transits_from_rows(rows, sid)
                attempts.append({"url": url, "bytes": len(blob), "rows": len(rows), "transits": len(transits),
                                 "why": info.get("why")})
                if transits:
                    with open(os.path.join(a.out_dir, "ea_download.bin"), "wb") as fh:
                        fh.write(blob)
                    break
            except Exception as e:
                attempts.append({"url": url, "error": str(e)[:300]})
    res["attempts"], res["transit_info"] = attempts, info
    if not transits:
        res["status"] = "NO_EPOCH_ASTROMETRY"
        return finish(a.out_dir, res)
    write_transits(os.path.join(a.out_dir, "ea_transits.csv"), transits)
    res["primary"] = eafit.fit(transits)
    res["sensitivity_mcarthur_ephemeris"] = eafit.fit(transits, ephem=eafit.EPHEMERIS_MCARTHUR)
    res["status"] = res["primary"].get("status")
    return finish(a.out_dir, res)


if __name__ == "__main__":
    raise SystemExit(main())
