# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""True masses of known radial-velocity planets from Gaia DR4 epoch astrometry, with the RV orbit timing fixed.

Pre-registration: PREREG-2026-12-04-rv-planet-true-masses.md (frozen before any epoch data in this screen are read).

Question. DPAC's DR4 pipeline searched each star's astrometry for an orbit with the period free. For a planet whose
period, eccentricity and periastron time are already known from radial velocities (RV), only the four Thiele-Innes
constants remain and the model is linear, so a smaller wobble can be detected. Which known RV planets show their
orbit in DR4 epoch astrometry, how heavy are they, and how many have no DPAC orbit at all?

Controls (written before the data): (1) a validation gate - for planets DPAC did solve, our orbit size must agree with
DPAC's; (2) a null test - every star is also fitted at a period where no planet is known, and the rate of false
detections must stay at or below 2 per cent. If either control fails, no mass is claimed.

Engine: epseri_ea.py v0.18.0 (unchanged): reading DR4 epoch rows, per-transit merging, Kepler, Thiele-Innes,
weighted least squares with jitter. Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import json
import math
import os
import random
import time
import urllib.parse

import epseri_ea as E

VERSION = "0.21.0"
PREREG = "PREREG-2026-12-04-rv-planet-true-masses.md"
ARCHIVE_TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
ESA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALINK = "https://gea.esac.esa.int/data-server/data"

P_MIN_TARGET, P_MAX_TARGET = 100.0, 3000.0   # days; graded planets
P_MIN_FIT = 50.0                             # other known planets in the band 50-3000 d are fitted too
A0_MIN_TARGET = 0.10                         # mas, edge-on photocentre orbit at m sin i
A0_MIN_FIT = 0.03                            # mas, smallest predicted orbit that gets its own four constants
P_LONG = 3000.0                              # a known planet beyond this adds acceleration terms
DETECT_DCHI2 = 30.0
N_MIN_TRANSITS = 20
PLX_TOL_ABS, PLX_TOL_REL = 3.0, 0.10
MC_DRAWS = 2000
MC_SEED = 20261204
RV_Z_MAX = 3.0
MATCH_FRAC = 0.15                            # DPAC period within 15 % of the RV period = same planet
GATE_N_MIN = 5
GATE_MEDIAN_ABSZ = 1.0
GATE_FRAC_Z2 = 0.75
NULL_FAR_MAX = 0.02
NULL_FACTORS = (1.618, 0.618, 1.272, 0.786, 2.058, 0.486)
NULL_AVOID_D = (365.25, 182.625, 121.75)
ECC_MAX = 0.95
DPAC_CHUNK = 40

DPAC_TABLES = ("gaiadr4.nss_two_body_orbit", "gaiadr4.nss_two_body_orbit_supp", "gaiadr4.nss_multiple_orbits",
               "gaiadr4.gaia_exoplanet_candidates")
ORBIT_TABLES = ("gaiadr4.nss_two_body_orbit", "gaiadr4.nss_two_body_orbit_supp")
ARCHIVE_COLUMNS = ("pl_name", "hostname", "gaia_dr3_id", "sy_plx", "sy_gaiamag", "sy_dist", "st_mass",
                   "pl_orbper", "pl_orbeccen", "pl_orbtper", "pl_msinij", "pl_msinijerr1", "pl_msinijerr2",
                   "pl_bmassj", "pl_bmassjerr1", "pl_bmassjerr2", "pl_bmassprov", "discoverymethod")

num = E.num


# ---------------------------------------------------------------- target list (NASA Exoplanet Archive)
def archive_url():
    q = ("select " + ",".join(ARCHIVE_COLUMNS) + " from pscomppars where gaia_dr3_id is not null "
         "and sy_plx is not null and st_mass is not null and pl_orbper is not null")
    return ARCHIVE_TAP + "?" + urllib.parse.urlencode({"query": q, "format": "csv"})


def gaia_id(v):
    """'Gaia DR3 777254360337133312' -> '777254360337133312'; None if there is no all-digit last token."""
    if v is None:
        return None
    toks = str(v).strip().strip('"').split()
    if not toks or not toks[-1].isdigit():
        return None
    return toks[-1]


def norm_tp(tp):
    """Periastron time as JD from JD, MJD / reduced JD (40000-100000) or JD - 2450000 (0-15000); else None."""
    if tp is None:
        return None
    if 2.40e6 < tp < 2.48e6:
        return tp
    if 4.0e4 < tp < 1.0e5:
        return tp + 2400000.5
    if 0.0 < tp < 1.5e4:
        return tp + 2450000.0
    return None


def sym_err(e1, e2, value):
    a = [abs(x) for x in (e1, e2) if x is not None and x != 0.0]
    if a:
        return sum(a) / len(a)
    return 0.1 * value if value else None


def planet_from_row(r, plx, m_star):
    P = num(r.get("pl_orbper"))
    msini, err = num(r.get("pl_msinij")), None
    if msini is not None and msini > 0.0:
        err = sym_err(num(r.get("pl_msinijerr1")), num(r.get("pl_msinijerr2")), msini)
    else:
        msini = None
        prov = str(r.get("pl_bmassprov") or "").strip().strip('"').lower()
        mb = num(r.get("pl_bmassj"))
        if prov == "msini" and mb is not None and mb > 0.0:
            msini = mb
            err = sym_err(num(r.get("pl_bmassjerr1")), num(r.get("pl_bmassjerr2")), mb)
    ecc = num(r.get("pl_orbeccen"))
    tp = norm_tp(num(r.get("pl_orbtper")))
    if ecc is not None and 0.0 < ecc < ECC_MAX and tp is not None:
        ecc_fit, tp_fit, eph = ecc, tp, "eccentric"
    else:
        ecc_fit, tp_fit, eph = 0.0, E.JD_J2017_5, "circular"
    pl = {"name": str(r.get("pl_name") or "").strip().strip('"'), "period_d": P, "ecc": ecc, "tp_jd": tp,
          "ecc_fit": ecc_fit, "tp_fit": tp_fit, "ephemeris": eph, "msini_mj": msini, "msini_err_mj": err,
          "method": str(r.get("discoverymethod") or "").strip().strip('"')}
    pl["a0_min_mas"] = E.a0_photocentre(msini, P, plx, m_star) if msini else None
    return pl


def select_targets(rows):
    """Hosts with at least one RV-discovered planet of 100-3000 d whose edge-on orbit at m sin i is >= 0.10 mas."""
    hosts = {}
    for r in rows:
        sid = gaia_id(r.get("gaia_dr3_id"))
        plx, ms, P = num(r.get("sy_plx")), num(r.get("st_mass")), num(r.get("pl_orbper"))
        if sid is None or plx is None or plx <= 0.0 or ms is None or ms <= 0.0 or P is None or P <= 0.0:
            continue
        h = hosts.get(sid)
        if h is None:
            h = {"source_id": sid, "hostname": str(r.get("hostname") or "").strip().strip('"'), "plx_mas": plx,
                 "m_star": ms, "gmag": num(r.get("sy_gaiamag")), "dist_pc": num(r.get("sy_dist")), "planets": []}
            hosts[sid] = h
        h["planets"].append(planet_from_row(r, h["plx_mas"], h["m_star"]))
    out = []
    for sid in sorted(hosts):
        h = hosts[sid]
        tg = [p for p in h["planets"] if p["method"] == "Radial Velocity"
              and P_MIN_TARGET <= p["period_d"] <= P_MAX_TARGET
              and p["a0_min_mas"] is not None and p["a0_min_mas"] >= A0_MIN_TARGET]
        if not tg:
            continue
        h["fit"] = sorted([p for p in h["planets"] if P_MIN_FIT <= p["period_d"] <= P_MAX_TARGET
                           and p["a0_min_mas"] is not None and p["a0_min_mas"] >= A0_MIN_FIT],
                          key=lambda p: p["period_d"])
        h["targets"] = [p["name"] for p in tg]
        h["acc"] = any(p["period_d"] > P_LONG for p in h["planets"])
        out.append(h)
    return out


def null_period(host):
    """A period where no planet of this host is known (and away from 1 yr and its harmonics)."""
    known = [p["period_d"] for p in host["planets"]]
    base = min(p["period_d"] for p in host["fit"] if p["name"] in host["targets"])
    for f in NULL_FACTORS:
        P = base * f
        if not (P_MIN_FIT <= P <= P_MAX_TARGET):
            continue
        if any(abs(P / k - 1.0) < 0.10 for k in known) or any(abs(P / k - 1.0) < 0.05 for k in NULL_AVOID_D):
            continue
        return P
    return None


# ---------------------------------------------------------------- DPAC coverage (Gaia archive tables)
def dpac_url(table, ids):
    q = "SELECT * FROM %s WHERE source_id IN (%s)" % (table, ",".join(ids))
    return ESA_TAP + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                                   "QUERY": q})


def csv_has_source_id(blob):
    text = blob.decode("utf-8", "replace").lstrip("﻿").lstrip()
    first = text.splitlines()[0].lower() if text else ""
    return "source_id" in first and "<" not in first


def dpac_lookup(ids, get, sleep, tries=4, wait_s=30):
    """rows[table][source_id] -> list of rows; known[table] = set of ids whose lookup succeeded."""
    rows = {t: {} for t in DPAC_TABLES}
    known = {t: set() for t in DPAC_TABLES}
    log = []
    for t in DPAC_TABLES:
        for k in range(0, len(ids), DPAC_CHUNK):
            chunk = ids[k:k + DPAC_CHUNK]
            url = dpac_url(t, chunk)
            for attempt in range(tries):
                try:
                    blob = get(url)
                    if not csv_has_source_id(blob):
                        raise ValueError("response is not a CSV with source_id")
                    got = E.parse_table(blob)
                    for r in got:
                        sid = str(r.get("source_id", "")).strip().strip('"')
                        rows[t].setdefault(sid, []).append(r)
                    known[t].update(chunk)
                    log.append({"table": t, "chunk": k, "rows": len(got)})
                    sleep(2.0)
                    break
                except Exception as e:  # noqa: BLE001 - logged; ids stay unknown
                    log.append({"table": t, "chunk": k, "attempt": attempt, "error": str(e)[:300]})
                    if attempt < tries - 1:
                        sleep(wait_s * (attempt + 1))
    return rows, known, log


def coverage(sid, rows, known):
    """True if any DPAC table has a row for this star, False if every table answered with none, None if unknown."""
    if any(sid in rows[t] for t in DPAC_TABLES):
        return True
    if all(sid in known[t] for t in DPAC_TABLES):
        return False
    return None


def dpac_orbits(sid, rows):
    out = []
    for t in ORBIT_TABLES:
        for r in rows.get(t, {}).get(sid, []):
            P, a, ae = num(r.get("period")), num(r.get("semi_major_axis")), num(r.get("semi_major_axis_error"))
            if P and a and ae and ae > 0.0:
                out.append({"table": t, "solution_type": str(r.get("solution_type") or "").strip().strip('"'),
                            "period_d": P, "a0_mas": a, "a0_err_mas": ae,
                            "inclination_deg": num(r.get("inclination"))})
    return out


# ---------------------------------------------------------------- fit of one star
def host_design(points, planets, acc):
    rows = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        t = (tr["t_jd"] - E.JD_J2017_5) / E.YEAR_D
        r = [s, c, tr["pf"], t * s, t * c]
        if acc:
            r += [0.5 * t * t * s, 0.5 * t * t * c]
        for p in planets:
            X, Y = E.kepler_xy(tr["t_jd"], p["period_d"], p["ecc_fit"], p["tp_fit"])
            r += [X * c, X * s, Y * c, Y * s]
        rows.append(r)
    return rows


def fit_host(points, host, planets, n_draws=MC_DRAWS, seed=MC_SEED):
    """Linear fit with every planet in `planets` (dicts with period_d, ecc_fit, tp_fit, name)."""
    acc = bool(host.get("acc"))
    nb = 7 if acc else 5
    npar = nb + 4 * len(planets)
    res = {"n_points": len(points), "n_parameters": npar, "acc": acc}
    if len(points) < npar + 5:
        res["status"] = "TOO_FEW_POINTS"
        return res
    rows = host_design(points, planets, acc)
    y = [p["w"] for p in points]
    sig = [p["sigma"] for p in points]
    jit, beta, cov, chi2, w = E.fit_with_jitter(rows, y, sig)
    plx_ref = host["plx_mas"]
    tol = max(PLX_TOL_ABS, PLX_TOL_REL * plx_ref)
    res.update({"jitter_mas": jit, "chi2": chi2, "dof": len(rows) - npar, "median_sigma_mas": E.pct(sig, 0.5),
                "parallax_mas": beta[2], "parallax_err_mas": math.sqrt(max(cov[2][2], 0.0)),
                "mode": "absolute" if abs(beta[2] - plx_ref) <= tol else "PARALLAX_MISMATCH"})
    out = {}
    for k, p in enumerate(planets):
        idx = [nb + 4 * k + j for j in range(4)]
        keep = [i for i in range(npar) if i not in idx]
        chi2_wo = E.solve_wls([[r[i] for i in keep] for r in rows], y, w)[2]
        A, B, F, G = (beta[i] for i in idx)
        a0, inc, Om, om = E.campbell(A, B, F, G)
        C = [[0.5 * (cov[i][j] + cov[j][i]) for j in idx] for i in idx]
        L = E.cholesky(C)
        rng = random.Random(seed + k)
        a0s, folds, masses = [], [], []
        for _ in range(n_draws):
            z = [rng.gauss(0.0, 1.0) for _ in range(4)]
            d = [beta[idx[i]] + sum(L[i][m] * z[m] for m in range(i + 1)) for i in range(4)]
            ca = E.campbell(*d)
            a0s.append(ca[0])
            folds.append(E.fold_inc(ca[1]))
            masses.append(E.mass_from_a0(ca[0], p["period_d"], plx_ref, host["m_star"]))
        out[p["name"]] = {
            "period_d": p["period_d"], "ephemeris": p.get("ephemeris", "circular"),
            "thiele_innes_mas": [A, B, F, G], "thiele_innes_err_mas": [math.sqrt(max(cov[i][i], 0.0)) for i in idx],
            "delta_chi2": chi2_wo - chi2, "a0_mas": a0, "inc_deg": inc, "inc_folded_deg": E.fold_inc(inc),
            "node_mod180_deg": Om, "omega_star_deg": om,
            "mass_mj": E.mass_from_a0(a0, p["period_d"], plx_ref, host["m_star"]),
            "mc": {"a0": E.pcts(a0s), "inc_folded": E.pcts(folds), "mass_mj": E.pcts(masses)}}
    res["planets"] = out
    res["status"] = "FITTED"
    return res


# ---------------------------------------------------------------- grades
def half_width(p):
    return 0.5 * (p["p84"] - p["p16"])


def nature(m):
    if m["p97.5"] < 13.0:
        return "PLANET"
    if m["p2.5"] >= 80.0:
        return "STELLAR"
    if m["p2.5"] >= 13.0 and m["p97.5"] < 80.0:
        return "BROWN_DWARF"
    return "AMBIGUOUS"


def grade_planet(pr, planet, host_fit, cov_flag):
    """Frozen per-planet grade (PREREG section 'Grades')."""
    g = {"rules": PREREG, "name": planet["name"]}
    if host_fit.get("status") != "FITTED":
        g.update({"status": "UNGRADABLE", "why": host_fit.get("status")})
        return g
    if host_fit["n_points"] < N_MIN_TRANSITS:
        g.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return g
    if host_fit["mode"] != "absolute":
        g.update({"status": "UNGRADABLE", "why": host_fit["mode"]})
        return g
    mc = pr["mc"]
    det = pr["delta_chi2"] >= DETECT_DCHI2
    m50, sm = mc["mass_mj"]["p50"], half_width(mc["mass_mj"])
    i50, si = mc["inc_folded"]["p50"], half_width(mc["inc_folded"])
    g.update({"detected": det, "delta_chi2": pr["delta_chi2"], "a0_mas_p50": mc["a0"]["p50"],
              "a0_mas_sigma": half_width(mc["a0"]), "a0_min_mas": planet["a0_min_mas"],
              "mass_mj_p50": m50, "mass_mj_sigma": sm, "mass_mj_p2.5": mc["mass_mj"]["p2.5"],
              "mass_mj_p97.5": mc["mass_mj"]["p97.5"], "inc_folded_p50": i50, "inc_folded_sigma": si,
              "msini_rv_mj": planet["msini_mj"], "dpac_coverage": cov_flag})
    if det:
        sn, cs = math.sin(math.radians(i50)), math.cos(math.radians(i50))
        ms = m50 * sn
        ems = math.sqrt((sm * sn) ** 2 + (m50 * cs * math.radians(si)) ** 2)
        g["msini_dr4_mj"], g["msini_dr4_sigma"] = ms, ems
        ref, sref = planet["msini_mj"], planet["msini_err_mj"] or 0.0
        z = (ms - ref) / math.sqrt(ems * ems + sref * sref) if (ems * ems + sref * sref) > 0 else 0.0
        g["z_msini_vs_rv"] = z
        g["rv_check"] = "CONSISTENT" if abs(z) <= 2.0 else ("TENSION" if abs(z) <= RV_Z_MAX else "INCONSISTENT")
        g["nature"] = nature(mc["mass_mj"])
        g["headline"] = "MEASURED" if g["rv_check"] != "INCONSISTENT" else "MEASURED_BUT_RV_INCONSISTENT"
    else:
        lim = mc["mass_mj"]["p97.5"]
        g["mass_upper_limit_mj"] = lim
        if lim > 0.0 and planet["msini_mj"]:
            g["inc_folded_min_deg"] = math.degrees(math.asin(min(1.0, planet["msini_mj"] / lim)))
        g["headline"] = "UPPER_LIMIT"
    g["new"] = bool(cov_flag is False)
    g["status"] = "GRADED"
    return g


def validation_pairs(host_results):
    pairs = []
    for h in host_results:
        fit = h.get("fit") or {}
        if fit.get("status") != "FITTED" or fit.get("mode") != "absolute":
            continue
        for name, pr in fit["planets"].items():
            P = pr["period_d"]
            match = [o for o in h.get("dpac_orbits", []) if abs(o["period_d"] / P - 1.0) <= MATCH_FRAC]
            if not match:
                continue
            o = match[0]
            a, sa = pr["mc"]["a0"]["p50"], half_width(pr["mc"]["a0"])
            z = (a - o["a0_mas"]) / math.sqrt(sa * sa + o["a0_err_mas"] ** 2)
            pairs.append({"source_id": h["source_id"], "planet": name, "a0_ours_mas": a, "a0_ours_sigma": sa,
                          "a0_dpac_mas": o["a0_mas"], "a0_dpac_err_mas": o["a0_err_mas"],
                          "dpac_period_d": o["period_d"], "dpac_table": o["table"], "z": z})
    return pairs


def validation_gate(pairs):
    n = len(pairs)
    g = {"n_pairs": n, "rule": "median |z| <= %.2f and at least %.0f%% within |z| <= 2, with >= %d pairs"
         % (GATE_MEDIAN_ABSZ, 100 * GATE_FRAC_Z2, GATE_N_MIN)}
    if n < GATE_N_MIN:
        g["status"] = "INSUFFICIENT"
        return g
    az = sorted(abs(p["z"]) for p in pairs)
    med = az[n // 2] if n % 2 else 0.5 * (az[n // 2 - 1] + az[n // 2])
    frac = sum(1 for x in az if x <= 2.0) / float(n)
    g.update({"median_abs_z": med, "frac_within_2": frac,
              "status": "PASS" if (med <= GATE_MEDIAN_ABSZ and frac >= GATE_FRAC_Z2) else "FAIL"})
    return g


def null_gate(host_results):
    vals = [h["null"]["delta_chi2"] for h in host_results
            if (h.get("null") or {}).get("status") == "FITTED" and (h.get("fit") or {}).get("mode") == "absolute"]
    n = len(vals)
    hits = sum(1 for v in vals if v >= DETECT_DCHI2)
    g = {"n_hosts": n, "n_false_detections": hits, "rule": "false-detection rate <= %.2f" % NULL_FAR_MAX}
    if n == 0:
        g["status"] = "INSUFFICIENT"
        return g
    g["rate"] = hits / float(n)
    g["status"] = "PASS" if g["rate"] <= NULL_FAR_MAX else "FAIL"
    return g


def headline(grades, vgate, ngate):
    meas = [g for g in grades if g.get("status") == "GRADED" and g.get("headline") == "MEASURED"]
    new = [g for g in meas if g.get("new")]
    h = {"validation": vgate["status"], "null_test": ngate["status"], "n_graded": sum(1 for g in grades
         if g.get("status") == "GRADED"), "n_measured": len(meas), "n_measured_new": len(new),
         "n_upper_limits": sum(1 for g in grades if g.get("headline") == "UPPER_LIMIT"),
         "n_rv_inconsistent": sum(1 for g in grades if g.get("headline") == "MEASURED_BUT_RV_INCONSISTENT")}
    if vgate["status"] == "PASS" and ngate["status"] == "PASS":
        h["status"] = "VALIDATED"
        h["new_true_masses"] = [{"planet": g["name"], "mass_mj": g["mass_mj_p50"], "sigma": g["mass_mj_sigma"],
                                 "inc_folded_deg": g["inc_folded_p50"], "nature": g["nature"]} for g in new]
    else:
        h["status"] = "UNVALIDATED"
        h["new_true_masses"] = []
    return h


# ---------------------------------------------------------------- epoch data
def epoch_urls(sid):
    out = []
    for ds in ("DATAMODEL_STANDARD", "DATAMODEL_GAIA"):
        out.append(DATALINK + "?" + urllib.parse.urlencode(
            {"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "ID": sid, "RELEASE": "Gaia DR4", "FORMAT": "csv",
             "DATA_STRUCTURE": ds, "VALID_DATA": "false"}))
    return out


def fetch_epoch(sid, get, sleep, tries=3, wait_s=20):
    log = []
    for attempt in range(tries):
        for url in epoch_urls(sid):
            try:
                blob = get(url)
                rows = E.parse_table(blob)
                obs, info = E.observations(rows, source_id=sid)
                log.append({"attempt": attempt, "url": url, "bytes": len(blob), "rows": len(rows), "obs": len(obs),
                            "why": info.get("why")})
                if obs:
                    return blob, obs, info, log
            except Exception as e:  # noqa: BLE001
                log.append({"attempt": attempt, "url": url, "error": str(e)[:300]})
        if attempt < tries - 1:
            sleep(wait_s * (attempt + 1))
    return None, [], {}, log


def analyse_host(host, transits, rows, known, n_draws=MC_DRAWS):
    sid = host["source_id"]
    cov_flag = coverage(sid, rows, known)
    hr = {"source_id": sid, "hostname": host["hostname"], "n_transits": len(transits), "dpac_coverage": cov_flag,
          "dpac_orbits": dpac_orbits(sid, rows)}
    fit = fit_host(transits, host, host["fit"], n_draws=n_draws)
    hr["fit"] = fit
    Pn = null_period(host)
    if Pn is None:
        hr["null"] = {"status": "NO_NULL_PERIOD"}
    else:
        nullp = {"name": "__null__", "period_d": Pn, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}
        nf = fit_host(transits, host, list(host["fit"]) + [nullp], n_draws=50)
        hr["null"] = {"status": nf.get("status"), "period_d": Pn,
                      "delta_chi2": nf["planets"]["__null__"]["delta_chi2"] if nf.get("status") == "FITTED" else None}
    grades = []
    by_name = {p["name"]: p for p in host["fit"]}
    for name in host["targets"]:
        if fit.get("status") == "FITTED":
            grades.append(grade_planet(fit["planets"][name], by_name[name], fit, cov_flag))
        else:
            grades.append({"rules": PREREG, "name": name, "status": "UNGRADABLE", "why": fit.get("status")})
    hr["grades"] = grades
    return hr


# ---------------------------------------------------------------- job
def http_get(url, timeout=600):
    return E.http_get(url, timeout=timeout)


def write_json(path, obj):
    with open(path, "w") as fh:
        json.dump(obj, fh, indent=1, default=str)


def summarise(res):
    hosts = res.get("hosts", [])
    grades = [g for h in hosts for g in h.get("grades", [])]
    pairs = validation_pairs(hosts)
    vg = validation_gate(pairs)
    ng = null_gate(hosts)
    res["validation_pairs"] = pairs
    res["validation_gate"] = vg
    res["null_gate"] = ng
    res["headline"] = headline(grades, vg, ng)
    res["grades"] = grades
    return res


def main(argv=None, get=http_get, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--draws", type=int, default=MC_DRAWS)
    ap.add_argument("--max-hosts", type=int, default=0, help="0 = all (testing only)")
    ap.add_argument("--pause", type=float, default=0.5, help="seconds between epoch downloads")
    a = ap.parse_args(argv)
    os.makedirs(os.path.join(a.out_dir, "epoch"), exist_ok=True)
    res = {"version": VERSION, "prereg": PREREG, "engine": "epseri_ea.py " + E.VERSION,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    url = archive_url()
    blob = None
    for attempt in range(4):
        try:
            blob = get(url)
            if csv_has_any(blob, "pl_name"):
                break
            blob = None
        except Exception as e:  # noqa: BLE001
            res.setdefault("archive_errors", []).append(str(e)[:300])
        sleep(60 * (attempt + 1))
    if blob is None:
        res["status"] = "NO_TARGET_LIST"
        write_json(os.path.join(a.out_dir, "rvscreen_results.json"), res)
        print(json.dumps({"status": res["status"]}))
        return 1
    with open(os.path.join(a.out_dir, "archive_pscomppars.csv"), "wb") as fh:
        fh.write(blob)
    arows = E.parse_table(blob)
    targets = select_targets(arows)
    if a.max_hosts:
        targets = targets[:a.max_hosts]
    res["archive"] = {"url": url, "n_rows": len(arows), "n_hosts_selected": len(targets),
                      "n_target_planets": sum(len(h["targets"]) for h in targets)}
    write_json(os.path.join(a.out_dir, "targets.json"), targets)
    ids = [h["source_id"] for h in targets]
    rows, known, dlog = dpac_lookup(ids, get, sleep)
    res["dpac_log"] = dlog
    write_json(os.path.join(a.out_dir, "dpac_rows.json"), rows)
    hosts = []
    for n, h in enumerate(targets):
        try:
            eblob, obs, info, elog = fetch_epoch(h["source_id"], get, sleep)
            if eblob:
                with open(os.path.join(a.out_dir, "epoch", h["source_id"] + ".csv"), "wb") as fh:
                    fh.write(eblob)
            if not obs:
                hosts.append({"source_id": h["source_id"], "hostname": h["hostname"], "status": "NO_EPOCH_DATA",
                              "download_log": elog, "dpac_coverage": coverage(h["source_id"], rows, known),
                              "grades": [{"rules": PREREG, "name": nm, "status": "UNGRADABLE",
                                          "why": "NO_EPOCH_DATA"} for nm in h["targets"]]})
            else:
                transits = E.transits_from_obs(obs)
                hr = analyse_host(h, transits, rows, known, n_draws=a.draws)
                hr["observation_info"] = {k: v for k, v in info.items() if k != "all_columns"}
                hr["download_log"] = elog
                hr["status"] = "DONE"
                hosts.append(hr)
        except Exception as e:  # noqa: BLE001 - one bad star must not stop the screen
            hosts.append({"source_id": h["source_id"], "hostname": h["hostname"], "status": "FAILED",
                          "error": str(e)[:300],
                          "grades": [{"rules": PREREG, "name": nm, "status": "UNGRADABLE", "why": "FAILED"}
                                     for nm in h["targets"]]})
        if (n + 1) % 25 == 0:
            res["hosts"] = hosts
            write_json(os.path.join(a.out_dir, "rvscreen_partial.json"), res)
        if a.pause:
            sleep(a.pause)
    res["hosts"] = hosts
    summarise(res)
    res["finished_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    res["status"] = "GRADED"
    write_json(os.path.join(a.out_dir, "rvscreen_results.json"), res)
    hl = res["headline"]
    print(json.dumps({"status": res["status"], "hosts": len(hosts), "validation": res["validation_gate"],
                      "null_test": res["null_gate"], "n_measured": hl["n_measured"],
                      "n_measured_new": hl["n_measured_new"], "headline": hl["status"]}, default=str))
    return 0


def csv_has_any(blob, column):
    text = blob.decode("utf-8", "replace").lstrip("﻿").lstrip()
    first = text.splitlines()[0].lower() if text else ""
    return column in first and "<" not in first


if __name__ == "__main__":
    raise SystemExit(main())
