# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen fitter and grader for AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md (gaia-dr4-planet-yield v0.9.0).

Question: do Gaia DR4's own epoch astrometry (the along-scan positions of every transit) and the radial-velocity
orbits of upsilon Andromedae c and d agree with the Hubble FGS solution of McArthur et al. 2010 (i_c = 7.868 deg,
i_d = 23.758 deg, 13.98 and 10.25 M_J, mutual inclination 29.917 deg)? Unlike the v0.8.0 test, this does not need
DPAC to have published an orbit for the star: it fits the epoch data directly.

Model (one row per field-of-view transit, w = along-scan abscissa in mas, psi = scan position angle from north
towards east, Pi = along-scan parallax factor, t = years from J2017.5):
    w = (da + mu_a t + g_a t^2/2) sin psi + (dd + mu_d t + g_d t^2/2) cos psi + plx Pi
        + sum over c, d of (B X + G Y) sin psi + (A X + F Y) cos psi
with X = cos E - e, Y = sqrt(1 - e^2) sin E from the frozen RV ephemeris (period, eccentricity, time of periastron).
Given the ephemeris the model is linear: 7 star parameters + 4 Thiele-Innes constants per planet (Gaia DR3
convention, as fgsgrade.campbell). Weighted least squares; an extra jitter is added in quadrature so that the
reduced chi^2 is 1 when it exceeds 1. Uncertainties: 4,000 draws (seed 20261202) from the fitted covariance.

Grades per planet (R = a0 / a0_FGS, a0_FGS the photocentre orbit the FGS mass predicts, fgsgrade.a0_dark):
    FGS_REFUTED    if R(97.5%) < 0.60, or the orbit is detected and R(2.5%) > 1.67
    FGS_SUPPORTED  if the orbit is detected (delta chi^2 >= 30 for its 4 constants) and 0.70 <= R(median) <= 1.43
    INCONCLUSIVE   otherwise
Mutual inclination (both detected): the two values allowed by the 180-deg node ambiguity, sorted per draw into a
lower and an upper branch; their medians are graded with fgsgrade.grade_mutual against 29.917 deg.
Gates (else UNGRADABLE): at least 20 transits; fitted parallax within 3 mas of the DR3 value (absolute abscissae)
or within 3 mas of zero (abscissae given as residuals of a 5-parameter solution).

Standard library only. Made with AI agents working in MV2's name.
"""
import csv
import gzip
import io
import math
import random
import zipfile
import xml.etree.ElementTree as ET

import fgsgrade as fg

JD_J2010 = 2455197.5
JD_J2017_5 = 2457936.875
YEAR_D = 365.25
PLX_REF = 74.19396780666189      # Gaia DR3 parallax of ups And (mas), DR3 348020482735930112
PLX_TOL = 3.0
N_MIN_TRANSITS = 20
DCHI2_DETECT = 30.0
MC_DRAWS = 4000
MC_SEED = 20261202
HOST_MASS = 1.31                 # M_sun, as McArthur et al. 2010
MUTUAL_FGS = 29.917
SYSTEM = "ups And"
PLANETS = ("ups And c", "ups And d")
# Primary ephemeris (frozen): periods and eccentricities from Harada et al. 2025, times of periastron from
# McArthur et al. 2010 (NASA Exoplanet Archive 'ps' table, read 2026-12-01). Check made before freezing: with
# P_c = 241.201 d, McArthur's T_c and Wright et al. 2009's T_c (2454265.57) agree to 1.4 d over 18 cycles.
EPHEMERIS = {
    "ups And c": {"period_d": 241.201, "ecc": 0.274, "tperi_jd": 2449922.532},
    "ups And d": {"period_d": 1281.40, "ecc": 0.3139, "tperi_jd": 2450059.382},
}
# Sensitivity only (reported, never graded): McArthur et al. 2010's own P, e, T.
EPHEMERIS_MCARTHUR = {
    "ups And c": {"period_d": 240.9402, "ecc": 0.245, "tperi_jd": 2449922.532},
    "ups And d": {"period_d": 1281.507, "ecc": 0.316, "tperi_jd": 2450059.382},
}
FGS_MASS_MJ = {"ups And c": 13.98, "ups And d": 10.25}
MSINI_MJ = {"ups And c": 1.96, "ups And d": 4.33}
BASE_COLS = ("ra_offset_mas", "dec_offset_mas", "parallax_mas", "pmra_mas_yr", "pmdec_mas_yr",
             "acc_ra_mas_yr2", "acc_dec_mas_yr2")
TI_NAMES = ("A", "B", "F", "G")

# Column names tried, in order (DR4 prerelease names first: arXiv:2611.41873, arXiv:2611.06915).
COLS = {
    "time": ("obs_time_tcb", "obs_time", "time_tcb", "t_tcb", "epoch", "time"),
    "w": ("centroid_pos_al", "centroid_al", "al_position", "w_obs", "w"),
    "err": ("centroid_pos_error_al", "centroid_pos_al_error", "centroid_pos_al_err", "centroid_error_al",
            "w_error", "w_err", "sigma_al"),
    "psi": ("scan_pos_angle", "scan_angle", "position_angle_scan", "psi"),
    "pf": ("parallax_factor_al", "parallax_factor", "varpi_factor_al", "pf"),
    "transit": ("transit_id",),
    "use": ("used_by_agis_al", "used_in_agis_al", "used_by_agis"),
    "outlier": ("outlier_flag", "is_outlier", "rejected"),
}


# ---------------------------------------------------------------- reading the epoch data
def truthy(v):
    return str(v if v is not None else "").strip().lower() in ("1", "true", "t", "yes", "y")


def to_jd(v):
    """Gaia time in any of: JD, MJD, or days since J2010.0 (JD 2455197.5, Gaia's own convention)."""
    if v is None:
        return None
    if v > 2.3e6:
        return v
    if 4.0e4 < v < 1.0e5:
        return v + 2400000.5
    if -1.0e4 < v < 2.0e4:
        return v + JD_J2010
    return None


def _split(v):
    s = v.strip()
    return [x.strip() for x in s[1:-1].replace(";", ",").split(",")] if len(s) >= 2 else []


def expand_arrays(rows):
    """Rows whose values are arrays ('[a, b, ...]', one entry per CCD) become one row per entry."""
    out = []
    for r in rows:
        arr = {k: _split(v) for k, v in r.items() if isinstance(v, str) and v.strip()[:1] in ("[", "(")}
        if not arr:
            out.append(r)
            continue
        n = max(len(v) for v in arr.values())
        for i in range(n):
            rr = dict(r)
            for k, v in arr.items():
                rr[k] = v[i] if i < len(v) else ""
            out.append(rr)
    return out


def parse_votable(text):
    root = ET.fromstring(text.encode("utf-8"))

    def tag(e):
        return str(e.tag).rsplit("}", 1)[-1].upper()
    rows = []
    for table in root.iter():
        if tag(table) != "TABLE":
            continue
        names = [str(f.get("name", "")).strip().lower() for f in table if tag(f) == "FIELD"]
        for tr in table.iter():
            if tag(tr) == "TR":
                vals = [(td.text or "").strip() for td in tr if tag(td) == "TD"]
                rows.append(dict(zip(names, vals)))
    return rows


def parse_table(blob):
    """Rows (lower-case keys) from a zip, gzip, VOTable (TABLEDATA), ECSV or CSV/TSV download."""
    if blob[:2] == b"PK":
        rows = []
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            for name in sorted(z.namelist()):
                if not name.endswith("/"):
                    rows.extend(parse_table(z.read(name)))
        return rows
    if blob[:2] == b"\x1f\x8b":
        return parse_table(gzip.decompress(blob))
    text = blob.decode("utf-8", "replace").lstrip("﻿")
    head = text.lstrip()[:500].lower()
    if head.startswith("<?xml") or "<votable" in head:
        return parse_votable(text)
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    first = lines[0]
    delim = "\t" if first.count("\t") > first.count(",") else ("," if "," in first else " ")
    out = []
    for r in csv.DictReader(lines, delimiter=delim, skipinitialspace=(delim == " ")):
        out.append({str(k).strip().lower(): (v.strip() if isinstance(v, str) else v)
                    for k, v in r.items() if k is not None})
    return out


def pick(cols, key):
    for c in COLS[key]:
        if c in cols:
            return c
    return None


def transits_from_rows(rows, source_id=None):
    """Per-CCD rows -> one record per field-of-view transit (inverse-variance means of abscissa, time, scan angle
    and parallax factor; sigma = 1/sqrt(sum of weights)). Rows with used_by_agis_al false are dropped; if that
    drops every row, all rows are used and the fact is reported. Returns (transits, info)."""
    rows = expand_arrays(rows or [])
    info = {}
    if not rows:
        info["why"] = "NO_ROWS"
        return [], info
    cols = set()
    for r in rows[:200]:
        cols |= set(r)
    names = {k: pick(cols, k) for k in COLS}
    info["columns"] = names
    for k in ("time", "w", "err", "psi", "pf"):
        if names[k] is None:
            info["why"] = "MISSING_COLUMN_" + k.upper()
            return [], info
    if source_id is not None and "source_id" in cols:
        rows = [r for r in rows if str(r.get("source_id", "")).strip() == str(source_id).strip()]

    def collect(use_flag):
        good, flagged = [], 0
        for r in rows:
            if use_flag and names["use"] and not truthy(r.get(names["use"])):
                flagged += 1
                continue
            if (not use_flag or not names["use"]) and names["outlier"] and truthy(r.get(names["outlier"])):
                flagged += 1
                continue
            v = [fg.num(r.get(names[k])) for k in ("time", "w", "err", "psi", "pf")]
            if any(x is None for x in v) or v[2] <= 0:
                continue
            good.append((r.get(names["transit"]) if names["transit"] else None, v))
        return good, flagged
    good, flagged = collect(True)
    info["use_flag_ignored"] = False
    if not good and flagged:
        good, flagged = collect(False)
        info["use_flag_ignored"] = True
    info["n_rows_used"], info["n_rows_flagged"] = len(good), flagged
    if not good:
        info["why"] = "NO_USABLE_ROWS"
        return [], info
    deg = max(abs(v[3]) for _, v in good) > 2.0 * math.pi + 0.01
    info["scan_angle_unit"] = "deg" if deg else "rad"
    groups, order = {}, []
    for i, (tid, v) in enumerate(good):
        key = str(tid).strip() if tid not in (None, "") else "row%d" % i
        if key not in groups:
            groups[key] = []
            order.append(key)
        groups[key].append(v)
    out = []
    for key in order:
        g = groups[key]
        W = dpsi = t = w = pf = 0.0
        psi0 = math.radians(g[0][3]) if deg else g[0][3]
        for v in g:
            wi = 1.0 / (v[2] * v[2])
            psi = math.radians(v[3]) if deg else v[3]
            dpsi += wi * ((psi - psi0 + math.pi) % (2.0 * math.pi) - math.pi)
            t += wi * v[0]
            w += wi * v[1]
            pf += wi * v[4]
            W += wi
        jd = to_jd(t / W)
        if jd is None:
            info["why"] = "TIME_UNIT_UNKNOWN"
            return [], info
        out.append({"transit": key, "t_jd": jd, "psi": psi0 + dpsi / W, "pf": pf / W, "w": w / W,
                    "sigma": 1.0 / math.sqrt(W), "n_ccd": len(g)})
    out.sort(key=lambda x: x["t_jd"])
    info["n_transits"] = len(out)
    return out, info


# ---------------------------------------------------------------- the fit
def kepler_xy(t_jd, eph):
    P, e, T = eph["period_d"], eph["ecc"], eph["tperi_jd"]
    M = 2.0 * math.pi * (((t_jd - T) / P) % 1.0)
    E = M if e < 0.8 else math.pi
    for _ in range(100):
        d = (E - e * math.sin(E) - M) / (1.0 - e * math.cos(E))
        E -= d
        if abs(d) < 1e-14:
            break
    return math.cos(E) - e, math.sqrt(1.0 - e * e) * math.sin(E)


def design_row(tr, planets, ephem):
    s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
    t = (tr["t_jd"] - JD_J2017_5) / YEAR_D
    row = [s, c, tr["pf"], t * s, t * c, 0.5 * t * t * s, 0.5 * t * t * c]
    for name in planets:
        X, Y = kepler_xy(tr["t_jd"], ephem[name])
        row += [X * c, X * s, Y * c, Y * s]          # A, B, F, G
    return row


def invert(M):
    n = len(M)
    A = [[float(x) for x in M[i]] + [1.0 if j == i else 0.0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-300:
            raise ValueError("singular normal matrix")
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0.0:
                f = A[r][col]
                A[r] = [a - f * b for a, b in zip(A[r], A[col])]
    return [row[n:] for row in A]


def solve_wls(rows, y, w):
    p = len(rows[0])
    N = [[0.0] * p for _ in range(p)]
    b = [0.0] * p
    for r, yi, wi in zip(rows, y, w):
        for j in range(p):
            rj = wi * r[j]
            b[j] += rj * yi
            Nj = N[j]
            for k in range(p):
                Nj[k] += rj * r[k]
    cov = invert(N)
    beta = [sum(cov[j][k] * b[k] for k in range(p)) for j in range(p)]
    chi2 = 0.0
    for r, yi, wi in zip(rows, y, w):
        res = yi - sum(r[j] * beta[j] for j in range(p))
        chi2 += wi * res * res
    return beta, cov, chi2


def fit_with_jitter(rows, y, sig):
    dof = max(len(rows) - len(rows[0]), 1)

    def run(s):
        w = [1.0 / (si * si + s * s) for si in sig]
        beta, cov, chi2 = solve_wls(rows, y, w)
        return beta, cov, chi2, w
    beta, cov, chi2, w = run(0.0)
    if chi2 / dof <= 1.0:
        return 0.0, beta, cov, chi2, w
    lo, hi = 0.0, max(max(sig), 1e-3)
    while run(hi)[2] / dof > 1.0 and hi < 1e5:
        hi *= 2.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if run(mid)[2] / dof > 1.0:
            lo = mid
        else:
            hi = mid
    beta, cov, chi2, w = run(hi)
    return hi, beta, cov, chi2, w


def cholesky(C):
    n = len(C)
    L = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            s = C[i][j] - sum(L[i][k] * L[j][k] for k in range(j))
            if i == j:
                L[i][j] = math.sqrt(max(s, 1e-30))
            else:
                L[i][j] = s / L[j][j]
    return L


def pct(xs, q):
    s = sorted(xs)
    return s[min(len(s) - 1, max(0, int(round(q * (len(s) - 1)))))]


def grade_planet(dchi2, r_med, r_lo, r_hi):
    if r_hi < fg.REFUTE_LO or (dchi2 >= DCHI2_DETECT and r_lo > fg.REFUTE_HI):
        return "FGS_REFUTED"
    if dchi2 >= DCHI2_DETECT and fg.SUPPORT_LO <= r_med <= fg.SUPPORT_HI:
        return "FGS_SUPPORTED"
    return "INCONCLUSIVE"


def fit(transits, ephem=None, planets=PLANETS, n_draws=MC_DRAWS, seed=MC_SEED):
    ephem = ephem or EPHEMERIS
    res = {"n_transits": len(transits), "planets": list(planets),
           "ephemeris": {n: dict(ephem[n]) for n in planets}}
    if len(transits) < N_MIN_TRANSITS:
        res.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return res
    rows = [design_row(t, planets, ephem) for t in transits]
    y = [t["w"] for t in transits]
    sig = [t["sigma"] for t in transits]
    s, beta, cov, chi2, w = fit_with_jitter(rows, y, sig)
    nb, p = len(BASE_COLS), len(rows[0])
    res.update({"jitter_mas": s, "chi2": chi2, "dof": len(rows) - p,
                "median_sigma_mas": pct(sig, 0.5),
                "star": {k: beta[i] for i, k in enumerate(BASE_COLS)},
                "star_err": {k: math.sqrt(max(cov[i][i], 0.0)) for i, k in enumerate(BASE_COLS)}})
    plx = beta[2]
    if abs(plx - PLX_REF) <= PLX_TOL:
        res["mode"] = "absolute"
    elif abs(plx) <= PLX_TOL:
        res["mode"] = "residuals"
    else:
        res.update({"status": "UNGRADABLE", "why": "PARALLAX_MISMATCH"})
        return res
    idx = {name: list(range(nb + 4 * k, nb + 4 * k + 4)) for k, name in enumerate(planets)}
    allidx = [i for name in planets for i in idx[name]]
    C = [[0.5 * (cov[i][j] + cov[j][i]) for j in allidx] for i in allidx]
    L = cholesky(C)
    mean = [beta[i] for i in allidx]
    rng = random.Random(seed)
    m = len(allidx)
    draws = []
    for _ in range(n_draws):
        z = [rng.gauss(0.0, 1.0) for _ in range(m)]
        draws.append([mean[i] + sum(L[i][k] * z[k] for k in range(i + 1)) for i in range(m)])
    recs, camp = {}, {}
    for k, name in enumerate(planets):
        A, B, F, G = (beta[i] for i in idx[name])
        a0, inc, Om, om = fg.campbell(A, B, F, G)
        keep = [i for i in range(p) if i not in idx[name]]
        chi2_wo = solve_wls([[r[i] for i in keep] for r in rows], y, w)[2]
        per = ephem[name]["period_d"]
        a0_fgs = fg.a0_dark(PLX_REF, HOST_MASS, FGS_MASS_MJ[name], per)
        a0_edge = fg.a0_dark(PLX_REF, HOST_MASS, MSINI_MJ[name], per)
        cd = [fg.campbell(*d[4 * k: 4 * k + 4]) for d in draws]
        camp[name] = cd
        Rs = [c[0] / a0_fgs for c in cd]
        incs = [fg.fold(c[1]) for c in cd]
        r_med, r_lo, r_hi = pct(Rs, 0.5), pct(Rs, 0.025), pct(Rs, 0.975)
        dchi2 = chi2_wo - chi2
        recs[name] = {
            "thiele_innes_mas": dict(zip(TI_NAMES, (A, B, F, G))),
            "thiele_innes_err_mas": dict(zip(TI_NAMES, (math.sqrt(max(cov[i][i], 0.0)) for i in idx[name]))),
            "a0_mas": a0, "inc_deg": inc, "inc_folded_deg": fg.fold(inc), "node_mod180_deg": Om, "omega_deg": om,
            "inc_folded_p16_p50_p84": [pct(incs, 0.16), pct(incs, 0.5), pct(incs, 0.84)],
            "delta_chi2": dchi2, "detected": dchi2 >= DCHI2_DETECT,
            "a0_fgs_mas": a0_fgs, "a0_rv_edge_on_mas": a0_edge, "R_best": a0 / a0_fgs,
            "R_edge_on": a0_edge / a0_fgs, "R_p2.5": r_lo, "R_p16": pct(Rs, 0.16), "R_median": r_med,
            "R_p84": pct(Rs, 0.84), "R_p97.5": r_hi,
            "mass_mj_from_a0": fg.mass_from_a0(a0, PLX_REF, per, HOST_MASS),
            "grade": grade_planet(dchi2, r_med, r_lo, r_hi)}
    res["records"] = recs
    if len(planets) == 2:
        n1, n2 = planets
        lo_b, hi_b = [], []
        for c1, c2 in zip(camp[n1], camp[n2]):
            a, b = fg.mutual_pair(c1[1], c1[2], c2[1], c2[2])
            lo_b.append(min(a, b))
            hi_b.append(max(a, b))
        best = fg.mutual_pair(recs[n1]["inc_deg"], recs[n1]["node_mod180_deg"],
                              recs[n2]["inc_deg"], recs[n2]["node_mod180_deg"])
        pair = {"pair": [n1, n2], "fgs_mutual_deg": MUTUAL_FGS, "best_fit_deg": sorted(best),
                "lower_branch_p16_p50_p84": [pct(lo_b, 0.16), pct(lo_b, 0.5), pct(lo_b, 0.84)],
                "upper_branch_p16_p50_p84": [pct(hi_b, 0.16), pct(hi_b, 0.5), pct(hi_b, 0.84)]}
        if recs[n1]["detected"] and recs[n2]["detected"]:
            pair["grade"] = fg.grade_mutual((pct(lo_b, 0.5), pct(hi_b, 0.5)), MUTUAL_FGS)
        else:
            pair["grade"] = "UNGRADED"
        res["mutual"] = pair
    res["headline"] = fg.headline([{"system": SYSTEM, "status": "GRADED", "grade": recs[n]["grade"]}
                                   for n in planets], SYSTEM)
    res["status"] = "GRADED"
    return res
