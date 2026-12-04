# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Gaia DR4 true masses of known RV planets, screen v2: acceleration always fitted, and a blind arm.

Pre-registration: PREREG-2026-12-04-rv-screen-v2-acceleration.md.

The v1 screen (rvscreen_ea.py, PREREG-2026-12-04-rv-planet-true-masses.md) passed its validation against DPAC orbits
but failed its null test: 6 of 84 stars gave delta chi^2 >= 30 at a period where no planet is known, all at long
null periods and all on stars fitted without acceleration terms (GRADING-2026-12-04-rv-screen-v1.md). v2 changes
only this:
  1. every star is fitted with two acceleration terms;
  2. graded planets need a predicted edge-on orbit a0(m sin i) >= 0.05 mas (v1: 0.10);
  3. every eligible null period of a star is fitted (up to six), and the null test counts (star, null period) pairs;
  4. stars are split into a SEEN arm (the 84 stars whose DR4 epoch data v1 read; their saved files are reused
     unchanged) and a BLIND arm (every other selected star; downloaded by this job). The null test must pass in
     both arms, and the validation against DPAC must pass, or no mass is claimed;
  5. more download retries.
Everything else (the archive snapshot saved by v1, the detection threshold, the per-planet grades, the DPAC
coverage rule, the validation rule) is unchanged and reused from rvscreen_ea.py.

Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import json
import os
import time
import urllib.parse

import epseri_ea as E
import rvscreen_ea as R

VERSION = "0.22.0"
PREREG = "PREREG-2026-12-04-rv-screen-v2-acceleration.md"
SNAPSHOT = os.path.join("results", "rvscreen-2026-12-04")
A0_MIN_TARGET = 0.05          # mas (v1: 0.10)
NULL_PAIRS_MIN = 30           # fewer (star, null period) pairs in an arm -> INSUFFICIENT
EPOCH_TRIES = 4
EPOCH_WAIT_S = 60
ARMS = ("seen", "blind")


# ---------------------------------------------------------------- targets (v1 snapshot of the NASA Exoplanet Archive)
def select_targets(rows, a0_min_target=A0_MIN_TARGET):
    """As rvscreen_ea.select_targets, with the a0 threshold as a parameter and acceleration always on."""
    hosts = {}
    for r in rows:
        sid = R.gaia_id(r.get("gaia_dr3_id"))
        plx, ms, P = R.num(r.get("sy_plx")), R.num(r.get("st_mass")), R.num(r.get("pl_orbper"))
        if sid is None or plx is None or plx <= 0.0 or ms is None or ms <= 0.0 or P is None or P <= 0.0:
            continue
        h = hosts.get(sid)
        if h is None:
            h = {"source_id": sid, "hostname": str(r.get("hostname") or "").strip().strip('"'), "plx_mas": plx,
                 "m_star": ms, "gmag": R.num(r.get("sy_gaiamag")), "dist_pc": R.num(r.get("sy_dist")),
                 "planets": []}
            hosts[sid] = h
        h["planets"].append(R.planet_from_row(r, h["plx_mas"], h["m_star"]))
    out = []
    for sid in sorted(hosts):
        h = hosts[sid]
        tg = [p for p in h["planets"] if p["method"] == "Radial Velocity"
              and R.P_MIN_TARGET <= p["period_d"] <= R.P_MAX_TARGET
              and p["a0_min_mas"] is not None and p["a0_min_mas"] >= a0_min_target]
        if not tg:
            continue
        h["fit"] = sorted([p for p in h["planets"] if R.P_MIN_FIT <= p["period_d"] <= R.P_MAX_TARGET
                           and p["a0_min_mas"] is not None and p["a0_min_mas"] >= R.A0_MIN_FIT],
                          key=lambda p: p["period_d"])
        h["targets"] = [p["name"] for p in tg]
        h["acc"] = True
        h["acc_v1"] = any(p["period_d"] > R.P_LONG for p in h["planets"])
        out.append(h)
    return out


def null_periods(host):
    """Every v1 null factor whose period is in 50-3000 d, >10% from all known periods and >5% from 1 yr, 1/2, 1/3 yr."""
    known = [p["period_d"] for p in host["planets"]]
    base = min(p["period_d"] for p in host["fit"] if p["name"] in host["targets"])
    out = []
    for f in R.NULL_FACTORS:
        P = base * f
        if not (R.P_MIN_FIT <= P <= R.P_MAX_TARGET):
            continue
        if any(abs(P / k - 1.0) < 0.10 for k in known) or any(abs(P / k - 1.0) < 0.05 for k in R.NULL_AVOID_D):
            continue
        out.append(P)
    return out


# ---------------------------------------------------------------- one star
def analyse_host(host, transits, rows, known, arm, n_draws=R.MC_DRAWS):
    sid = host["source_id"]
    cov_flag = R.coverage(sid, rows, known)
    hr = {"source_id": sid, "hostname": host["hostname"], "arm": arm, "n_transits": len(transits),
          "dpac_coverage": cov_flag, "dpac_orbits": R.dpac_orbits(sid, rows), "acc_v1": host.get("acc_v1")}
    fit = R.fit_host(transits, host, host["fit"], n_draws=n_draws)
    hr["fit"] = fit
    nulls = []
    for Pn in null_periods(host):
        nullp = {"name": "__null__", "period_d": Pn, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}
        nf = R.fit_host(transits, host, list(host["fit"]) + [nullp], n_draws=20)
        d = nf["planets"]["__null__"]["delta_chi2"] if nf.get("status") == "FITTED" else None
        nulls.append({"period_d": Pn, "status": nf.get("status"), "delta_chi2": d})
    hr["nulls"] = nulls
    null_vals = [n["delta_chi2"] for n in nulls if n["delta_chi2"] is not None]
    null_max = max(null_vals) if null_vals else None
    grades = []
    by_name = {p["name"]: p for p in host["fit"]}
    for name in host["targets"]:
        if fit.get("status") == "FITTED":
            g = R.grade_planet(fit["planets"][name], by_name[name], fit, cov_flag)
        else:
            g = {"name": name, "status": "UNGRADABLE", "why": fit.get("status")}
        g["rules"] = PREREG
        g["arm"] = arm
        if g.get("status") == "GRADED":
            g["reported_max_null_delta_chi2"] = null_max
            g["reported_beats_all_nulls"] = bool(null_max is None or g["delta_chi2"] > null_max)
        grades.append(g)
    hr["grades"] = grades
    return hr


# ---------------------------------------------------------------- controls
def null_gate_arm(hosts, arm, first_only=False):
    """False-detection rate over (star, null period) pairs of one arm; first_only = v1's single null per star."""
    vals, stars = [], set()
    for h in hosts:
        if h.get("arm") != arm or (h.get("fit") or {}).get("mode") != "absolute":
            continue
        ns = [n for n in h.get("nulls", []) if n.get("status") == "FITTED" and n.get("delta_chi2") is not None]
        if first_only:
            ns = ns[:1]
        for n in ns:
            vals.append(n["delta_chi2"])
            stars.add(h["source_id"])
    n = len(vals)
    hits = sum(1 for v in vals if v >= R.DETECT_DCHI2)
    g = {"arm": arm, "n_pairs": n, "n_stars": len(stars), "n_false_detections": hits,
         "rule": "false-detection rate <= %.2f over >= %d (star, null period) pairs" % (R.NULL_FAR_MAX, NULL_PAIRS_MIN)}
    if n < NULL_PAIRS_MIN:
        g["status"] = "INSUFFICIENT"
        return g
    g["rate"] = hits / float(n)
    g["status"] = "PASS" if g["rate"] <= R.NULL_FAR_MAX else "FAIL"
    return g


def headline(grades, vgate, ngates):
    meas = [g for g in grades if g.get("status") == "GRADED" and g.get("headline") == "MEASURED"]
    new = [g for g in meas if g.get("new")]
    h = {"validation": vgate["status"], "null_tests": {k: v["status"] for k, v in ngates.items()},
         "n_graded": sum(1 for g in grades if g.get("status") == "GRADED"), "n_measured": len(meas),
         "n_measured_new": len(new), "n_measured_new_blind": sum(1 for g in new if g.get("arm") == "blind"),
         "n_upper_limits": sum(1 for g in grades if g.get("headline") == "UPPER_LIMIT"),
         "n_rv_inconsistent": sum(1 for g in grades if g.get("headline") == "MEASURED_BUT_RV_INCONSISTENT")}
    if vgate["status"] == "PASS" and all(v["status"] == "PASS" for v in ngates.values()):
        h["status"] = "VALIDATED"
        h["new_true_masses"] = [{"planet": g["name"], "arm": g["arm"], "mass_mj": g["mass_mj_p50"],
                                 "sigma": g["mass_mj_sigma"], "inc_folded_deg": g["inc_folded_p50"],
                                 "nature": g["nature"]} for g in new]
    else:
        h["status"] = "UNVALIDATED"
        h["new_true_masses"] = []
    return h


def summarise(res):
    hosts = res.get("hosts", [])
    grades = [g for h in hosts for g in h.get("grades", [])]
    arm_of = {h["source_id"]: h.get("arm") for h in hosts}
    pairs = R.validation_pairs(hosts)
    for p in pairs:
        p["arm"] = arm_of.get(p["source_id"])
    vg = R.validation_gate(pairs)
    ngates = {arm: null_gate_arm(hosts, arm) for arm in ARMS}
    res["validation_pairs"] = pairs
    res["validation_gate"] = vg
    res["reported_validation_by_arm"] = {arm: R.validation_gate([p for p in pairs if p["arm"] == arm]) for arm in ARMS}
    res["null_gates"] = ngates
    res["reported_null_first_period_only"] = {arm: null_gate_arm(hosts, arm, first_only=True) for arm in ARMS}
    multi = [h for h in hosts if (h.get("sy_snum") or 1) > 1]
    single = [h for h in hosts if (h.get("sy_snum") or 1) <= 1]
    res["reported_null_by_multiplicity"] = {
        "sy_snum_gt_1": {arm: null_gate_arm(multi, arm) for arm in ARMS},
        "sy_snum_le_1": {arm: null_gate_arm(single, arm) for arm in ARMS}}
    res["headline"] = headline(grades, vg, ngates)
    res["grades"] = grades
    return res


# ---------------------------------------------------------------- inputs
def snum_url():
    q = "select gaia_dr3_id,sy_snum from pscomppars where gaia_dr3_id is not null"
    return R.ARCHIVE_TAP + "?" + urllib.parse.urlencode({"query": q, "format": "csv"})


def fetch_snum(get):
    """source_id -> number of stars in the system (NASA Exoplanet Archive sy_snum); reported only. {} on failure."""
    try:
        blob = get(snum_url())
        if not R.csv_has_any(blob, "sy_snum"):
            return {}
        out = {}
        for r in E.parse_table(blob):
            sid, n = R.gaia_id(r.get("gaia_dr3_id")), R.num(r.get("sy_snum"))
            if sid is not None and n is not None:
                out[sid] = int(n)
        return out
    except Exception:  # noqa: BLE001 - reported-only input
        return {}


def load_snapshot(snap):
    with open(os.path.join(snap, "archive_pscomppars.csv"), "rb") as fh:
        arows = E.parse_table(fh.read())
    with open(os.path.join(snap, "dpac_rows.json"), encoding="utf-8") as fh:
        snap_rows = json.load(fh)
    with open(os.path.join(snap, "targets.json"), encoding="utf-8") as fh:
        v1_ids = [str(h["source_id"]) for h in json.load(fh)]
    ok = False
    p = os.path.join(snap, "rvscreen_results.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as fh:
            log = json.load(fh).get("dpac_log") or []
        ok = bool(log) and all("rows" in e and "error" not in e for e in log)
    rows = {t: dict(snap_rows.get(t, {})) for t in R.DPAC_TABLES}
    known = {t: set(v1_ids) if ok else set() for t in R.DPAC_TABLES}
    return arows, rows, known, v1_ids


def load_cached(path, sid):
    with open(path, "rb") as fh:
        blob = fh.read()
    obs, info = E.observations(E.parse_table(blob), source_id=sid)
    return blob, obs, info


# ---------------------------------------------------------------- job
def main(argv=None, get=R.http_get, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--snapshot-dir", default=SNAPSHOT)
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--draws", type=int, default=R.MC_DRAWS)
    ap.add_argument("--pause", type=float, default=3.0, help="seconds between epoch downloads")
    ap.add_argument("--max-blind", type=int, default=0, help="0 = all (testing only)")
    a = ap.parse_args(argv)
    os.makedirs(os.path.join(a.out_dir, "epoch"), exist_ok=True)
    res = {"version": VERSION, "prereg": PREREG, "engine": "epseri_ea.py " + E.VERSION + ", rvscreen_ea.py " + R.VERSION,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "snapshot_dir": a.snapshot_dir}
    arows, rows, known, v1_ids = load_snapshot(a.snapshot_dir)
    targets = select_targets(arows)
    res["archive"] = {"snapshot_rows": len(arows), "n_hosts_selected": len(targets),
                      "n_target_planets": sum(len(h["targets"]) for h in targets)}
    with open(os.path.join(a.out_dir, "targets_v2.json"), "w") as fh:
        json.dump(targets, fh, indent=1, default=str)
    need = [h["source_id"] for h in targets if not all(h["source_id"] in known[t] for t in R.DPAC_TABLES)]
    if need:
        r2, k2, dlog = R.dpac_lookup(need, get, sleep)
        for t in R.DPAC_TABLES:
            rows[t].update(r2[t])
            known[t] |= k2[t]
        res["dpac_log"] = dlog
    with open(os.path.join(a.out_dir, "dpac_rows_v2.json"), "w") as fh:
        json.dump(rows, fh, indent=1, default=str)
    snum = fetch_snum(get)
    res["sy_snum_rows"] = len(snum)
    hosts, n_blind = [], 0
    for n, h in enumerate(targets):
        sid = h["source_id"]
        cached = os.path.join(a.snapshot_dir, "epoch", sid + ".csv")
        arm = "seen" if os.path.exists(cached) else "blind"
        if arm == "blind" and a.max_blind and n_blind >= a.max_blind:
            continue
        try:
            if arm == "seen":
                eblob, obs, info = load_cached(cached, sid)
                elog = [{"cached": "epoch/" + sid + ".csv", "bytes": len(eblob)}]
            else:
                n_blind += 1
                eblob, obs, info, elog = R.fetch_epoch(sid, get, sleep, tries=EPOCH_TRIES, wait_s=EPOCH_WAIT_S)
                if eblob:
                    with open(os.path.join(a.out_dir, "epoch", sid + ".csv"), "wb") as fh:
                        fh.write(eblob)
                if a.pause:
                    sleep(a.pause)
            if not obs:
                hosts.append({"source_id": sid, "hostname": h["hostname"], "arm": arm, "status": "NO_EPOCH_DATA",
                              "download_log": elog, "dpac_coverage": R.coverage(sid, rows, known),
                              "grades": [{"rules": PREREG, "name": nm, "arm": arm, "status": "UNGRADABLE",
                                          "why": "NO_EPOCH_DATA"} for nm in h["targets"]]})
            else:
                hr = analyse_host(h, E.transits_from_obs(obs), rows, known, arm, n_draws=a.draws)
                hr["sy_snum"] = snum.get(sid)
                hr["observation_info"] = {k: v for k, v in info.items() if k != "all_columns"}
                hr["download_log"] = elog
                hr["status"] = "DONE"
                hosts.append(hr)
        except Exception as e:  # noqa: BLE001 - one bad star must not stop the screen
            hosts.append({"source_id": sid, "hostname": h["hostname"], "arm": arm, "status": "FAILED",
                          "error": str(e)[:300],
                          "grades": [{"rules": PREREG, "name": nm, "arm": arm, "status": "UNGRADABLE",
                                      "why": "FAILED"} for nm in h["targets"]]})
        if (n + 1) % 25 == 0:
            res["hosts"] = hosts
            with open(os.path.join(a.out_dir, "rvscreen2_partial.json"), "w") as fh:
                json.dump(res, fh, indent=1, default=str)
    res["hosts"] = hosts
    res["n_hosts_by_arm"] = {arm: sum(1 for h in hosts if h.get("arm") == arm) for arm in ARMS}
    res["n_done_by_arm"] = {arm: sum(1 for h in hosts if h.get("arm") == arm and h.get("status") == "DONE")
                            for arm in ARMS}
    summarise(res)
    res["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    res["status"] = "GRADED"
    with open(os.path.join(a.out_dir, "rvscreen2_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    hl = res["headline"]
    print(json.dumps({"status": res["status"], "hosts": res["n_hosts_by_arm"], "done": res["n_done_by_arm"],
                      "validation": res["validation_gate"], "null_gates": res["null_gates"],
                      "n_measured": hl["n_measured"], "n_measured_new": hl["n_measured_new"],
                      "headline": hl["status"]}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
