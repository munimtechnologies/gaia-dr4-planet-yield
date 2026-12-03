# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Weigh epsilon Eridani b with Gaia DR4 epoch astrometry (PREREG-2026-12-03-eps-eri-b-epoch-mass.md).

Question: Llop-Sayson et al. 2026 (arXiv:2609.19131) fit radial velocities, Hipparcos, Hipparcos-Gaia and JWST data
and found 0.913 +- 0.044 Jupiter masses at an inclination of 42 +- 4 degrees; they wrote that Gaia DR4's
intermediate astrometric data "will further constrain the orbit and the dynamical mass". Hubble FGS astrometry
(Benedict et al. 2006) had 1.55 +- 0.24 M_J at 30 deg. What do Gaia DR4's own per-transit positions say?

Model (one row per field-of-view transit; w = along-scan abscissa in mas, psi = scan position angle, Pi = along-scan
parallax factor, t = years from J2017.5 = JD 2457936.875):
    w = (da + mu_a t) sin psi + (dd + mu_d t) cos psi + plx Pi + (B X + G Y) sin psi + (A X + F Y) cos psi
with the orbit circular and its period fixed (X = cos L, Y = sin L, L = 2 pi (t_jd - JD_J2017.5) / P). For a circular
orbit the four Thiele-Innes constants absorb the phase and the argument of periastron, so only P is needed.
The model is linear; weighted least squares with a per-transit jitter added in quadrature so that the reduced chi^2
is 1 when it exceeds 1. Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import csv
import gzip
import io
import json
import math
import os
import random
import re
import time
import urllib.parse
import urllib.request
import zipfile
import xml.etree.ElementTree as ET

VERSION = "0.18.0"
SOURCE_ID = "5164707970261890560"     # epsilon Eridani, Gaia DR3 = DR4 source_id
JD_J2010 = 2455197.5
JD_J2017_5 = 2457936.875
YEAR_D = 365.25
MJD_ZERO = 2400000.5
MJUP_MSUN = 9.547919e-4               # IAU 2015 nominal GM_J / GM_sun
PLX_REF = 310.5773                    # mas, Gaia DR3 parallax (gate and mass scale)
PLX_TOL = 3.0
N_MIN_TRANSITS = 20
DETECT_DCHI2 = 30.0
M_STAR = 0.820                        # Llop-Sayson et al. 2026, Table 2, fit without imaging
MC_DRAWS = 4000
MC_SEED = 20261203
MAX_ERR_MAS = 1000.0                  # larger errors are DR4 sentinels (2.06e8) for unused CCDs
P_LS26_D = 7.278 * YEAR_D             # Llop-Sayson et al. 2026, Table 2, no imaging: 7.278 -0.067 +0.071 yr
P_MAWET_D = 7.37 * YEAR_D             # Mawet et al. 2019: 7.37 +- 0.07 yr (reported-only variant)
ECC_LS26 = 0.044                      # Table 2, no imaging (reported-only eccentric variant)
TP_LS26_JD = 58885.030 + MJD_ZERO     # Table 2, no imaging, t_p (MJD)

# (value, one-sigma); asymmetric errors symmetrised. Inclinations are folded to 0-90 deg (angle from face-on).
REFS = {
    "llop-sayson-2026": {"cite": "Llop-Sayson et al. 2026, arXiv:2609.19131, Table 2 (no imaging)",
                         "mass_mj": (0.913, 0.0435), "inc_deg": (42.28, 3.98), "node_deg": -165.13},
    "thompson-2025": {"cite": "Thompson et al. 2025, AJ (Revised mass and orbit of eps Eri b)",
                      "mass_mj": (1.00, 0.10), "inc_deg": (40.0, 5.5)},
    "benedict-2006-fgs": {"cite": "Benedict et al. 2006, AJ 132, 2206 (HST FGS)",
                          "mass_mj": (1.55, 0.24), "inc_deg": (30.1, 3.8)},
    "llop-sayson-2021": {"cite": "Llop-Sayson et al. 2021, AJ 162, 181 (arXiv:2108.02305)",
                         "mass_mj": (0.66, 0.105), "inc_deg": (78.81, 25.9)},
}
PRIMARY = "llop-sayson-2026"

BASE = ("ra_offset_mas", "dec_offset_mas", "parallax_mas", "pmra_mas_yr", "pmdec_mas_yr")
ACC = ("acc_ra_mas_yr2", "acc_dec_mas_yr2")
TI = ("A", "B", "F", "G")
MODELS = {
    "EA": {"acc": False, "period_d": P_LS26_D, "ecc": 0.0, "tperi_jd": JD_J2017_5, "graded": True},
    "EA_acc": {"acc": True, "period_d": P_LS26_D, "ecc": 0.0, "tperi_jd": JD_J2017_5},
    "EA_P737": {"acc": False, "period_d": P_MAWET_D, "ecc": 0.0, "tperi_jd": JD_J2017_5},
    "EA_ecc": {"acc": False, "period_d": P_LS26_D, "ecc": ECC_LS26, "tperi_jd": TP_LS26_JD},
}

ENDPOINTS = ["https://gaia.ari.uni-heidelberg.de/tap", "https://gea.esac.esa.int/tap-server/tap"]
TAP_TABLES = ["gaiadr4.epoch_astrometry", "gaiadr4.bright_source_epoch_astrometry"]
DATALINK = "https://gea.esac.esa.int/data-server/data"

COLS = {
    "time": ("obs_time_tcb", "observation_time_tcb", "obs_time", "time_tcb", "transit_time", "t_tcb", "epoch"),
    "w": ("centroid_pos_al", "centroid_al", "al_position", "al_abscissa", "abscissa_al", "w_al", "w_obs", "w"),
    "err": ("centroid_pos_error_al", "centroid_pos_al_error", "centroid_error_al", "al_position_error",
            "al_abscissa_error", "w_error", "sigma_al"),
    "psi": ("scan_pos_angle", "scan_position_angle", "scan_angle", "psi", "theta"),
    "pf": ("parallax_factor_al", "al_parallax_factor", "parallax_factor", "pf"),
    "transit": ("transit_id",),
    "use": ("used_by_agis_al", "used_in_agis_al", "used_by_agis"),
}


# ---------------------------------------------------------------- small helpers
def num(v):
    if v is None:
        return None
    s = str(v).strip().strip('"')
    if s == "" or s.lower() in ("null", "nan", "none", "--", "-nan", "inf", "-inf"):
        return None
    try:
        x = float(s)
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def truthy(v):
    return str(v if v is not None else "").strip().strip('"').lower() in ("1", "true", "t", "yes", "y")


def to_jd(v):
    """Gaia time as JD, MJD, days since J2010.0, or nanoseconds since J2010.0 (DR4 obs_time_tcb)."""
    if v is None:
        return None
    if v > 1.0e12:
        return JD_J2010 + v / 8.64e13
    if v > 2.3e6:
        return v
    if 4.0e4 < v < 1.0e5:
        return v + MJD_ZERO
    if -1.0e4 < v < 2.0e4:
        return v + JD_J2010
    return None


_TOKEN_OK = re.compile(r"^(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|nan|-nan|inf|-inf|null|true|false|t|f)$",
                       re.IGNORECASE)


def split_array(v):
    """'(1, 2, 3)', '[1, 2]', '{1,2}' or '1 2 3' -> list of tokens; None if v is not an array of 2+ values."""
    if not isinstance(v, str):
        return None
    s = v.strip()
    if len(s) >= 2 and s[0] in "[({" and s[-1] in "])}":
        s = s[1:-1]
    toks = [x for x in re.split(r"[,;\s]+", s.strip()) if x != ""]
    if len(toks) < 2 or not all(_TOKEN_OK.match(x) for x in toks):
        return None
    return toks


def expand_arrays(rows):
    """Rows whose values are arrays (one entry per CCD) become one row per entry; scalars are repeated."""
    out = []
    for r in rows:
        arr = {}
        for k, v in r.items():
            toks = split_array(v)
            if toks is not None:
                arr[k] = toks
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


# ---------------------------------------------------------------- reading downloads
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
    """Rows (lower-case keys) from a zip, gzip, VOTable (TABLEDATA), ECSV or CSV download."""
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


def pick_columns(cols):
    return {k: next((c for c in cand if c in cols), None) for k, cand in COLS.items()}


def observations(rows, source_id=SOURCE_ID):
    """Per-CCD observations kept: finite time, abscissa, error (< MAX_ERR_MAS), scan angle and parallax factor,
    and used_by_agis_al true when that column exists. Returns (obs, info); obs items are dicts."""
    rows = expand_arrays(rows or [])
    info = {"n_rows_expanded": len(rows)}
    if not rows:
        info["why"] = "NO_ROWS"
        return [], info
    cols = set()
    for r in rows[:500]:
        cols |= set(r)
    names = pick_columns(cols)
    info["columns"] = names
    info["all_columns"] = sorted(cols)
    for k in ("time", "w", "err", "psi", "pf"):
        if names[k] is None:
            info["why"] = "MISSING_COLUMN_" + k.upper()
            return [], info
    if "source_id" in cols:
        rows = [r for r in rows if str(r.get("source_id", "")).strip().strip('"') == str(source_id)]
    obs, n_flag, n_bad = [], 0, 0
    for i, r in enumerate(rows):
        if names["use"] and not truthy(r.get(names["use"])):
            n_flag += 1
            continue
        v = [num(r.get(names[k])) for k in ("time", "w", "err", "psi", "pf")]
        if any(x is None for x in v) or not (0.0 < v[2] < MAX_ERR_MAS):
            n_bad += 1
            continue
        jd = to_jd(v[0])
        if jd is None:
            info["why"] = "TIME_UNIT_UNKNOWN"
            return [], info
        tid = str(r.get(names["transit"])).strip() if names["transit"] else "row%d" % i
        obs.append({"transit": tid, "t_jd": jd, "w": v[1], "sigma": v[2], "psi_raw": v[3], "pf": v[4]})
    info.update({"n_obs": len(obs), "n_not_used_by_agis": n_flag, "n_non_finite_or_sentinel": n_bad})
    if not obs:
        info["why"] = "NO_USABLE_ROWS"
        return [], info
    deg = max(abs(o["psi_raw"]) for o in obs) > 2.0 * math.pi + 0.01
    info["scan_angle_unit"] = "deg" if deg else "rad"
    for o in obs:
        o["psi"] = math.radians(o["psi_raw"]) if deg else o["psi_raw"]
    obs.sort(key=lambda o: o["t_jd"])
    return obs, info


def transits_from_obs(obs):
    """Inverse-variance means per field-of-view transit (sigma = 1 / sqrt(sum of weights))."""
    groups, order = {}, []
    for o in obs:
        if o["transit"] not in groups:
            groups[o["transit"]] = []
            order.append(o["transit"])
        groups[o["transit"]].append(o)
    out = []
    for key in order:
        g = groups[key]
        W = dpsi = t = w = pf = 0.0
        psi0 = g[0]["psi"]
        for o in g:
            wi = 1.0 / (o["sigma"] * o["sigma"])
            dpsi += wi * ((o["psi"] - psi0 + math.pi) % (2.0 * math.pi) - math.pi)
            t += wi * o["t_jd"]
            w += wi * o["w"]
            pf += wi * o["pf"]
            W += wi
        out.append({"transit": key, "t_jd": t / W, "psi": psi0 + dpsi / W, "pf": pf / W, "w": w / W,
                    "sigma": 1.0 / math.sqrt(W), "n_ccd": len(g)})
    out.sort(key=lambda x: x["t_jd"])
    return out


# ---------------------------------------------------------------- orbits
def kepler_xy(t_jd, period_d, ecc, tperi_jd):
    M = 2.0 * math.pi * (((t_jd - tperi_jd) / period_d) % 1.0)
    E = M if ecc < 0.8 else math.pi
    for _ in range(100):
        d = (E - ecc * math.sin(E) - M) / (1.0 - ecc * math.cos(E))
        E -= d
        if abs(d) < 1e-14:
            break
    return math.cos(E) - ecc, math.sqrt(1.0 - ecc * ecc) * math.sin(E)


def thiele_innes(a, i_deg, Omega_deg, omega_deg):
    """(A, B, F, G): offset north = A X + F Y, offset east = B X + G Y."""
    i, O, w = math.radians(i_deg), math.radians(Omega_deg), math.radians(omega_deg)
    ci = math.cos(i)
    A = a * (math.cos(w) * math.cos(O) - math.sin(w) * math.sin(O) * ci)
    B = a * (math.cos(w) * math.sin(O) + math.sin(w) * math.cos(O) * ci)
    F = a * (-math.sin(w) * math.cos(O) - math.cos(w) * math.sin(O) * ci)
    G = a * (-math.sin(w) * math.sin(O) + math.cos(w) * math.cos(O) * ci)
    return A, B, F, G


def campbell(A, B, F, G):
    """Inverse of thiele_innes: (a, i_deg, Omega_deg in [0, 180), omega_deg in [0, 360))."""
    p = math.hypot(A + G, B - F)          # a (1 + cos i)
    q = math.hypot(A - G, B + F)          # a (1 - cos i)
    a = 0.5 * (p + q)
    ci = (p - q) / (p + q) if p + q > 0 else 1.0
    s = math.atan2(B - F, A + G)          # omega + Omega
    d = math.atan2(-(B + F), A - G)       # omega - Omega
    w = math.degrees(0.5 * (s + d))
    O = math.degrees(0.5 * (s - d))
    if O < 0.0:
        O += 180.0
        w += 180.0
    if O >= 180.0:
        O -= 180.0
        w += 180.0
    return a, math.degrees(math.acos(max(-1.0, min(1.0, ci)))), O, w % 360.0


def a0_photocentre(m_mj, period_d, plx=PLX_REF, m_star=M_STAR):
    """Star's orbit semi-major axis (mas) for a dark companion of m_mj Jupiter masses."""
    m = m_mj * MJUP_MSUN
    a_rel = ((m_star + m) * (period_d / YEAR_D) ** 2) ** (1.0 / 3.0)
    return plx * a_rel * m / (m_star + m)


def mass_from_a0(a0_mas, period_d, plx=PLX_REF, m_star=M_STAR):
    if a0_mas <= 0.0:
        return 0.0
    lo, hi = 0.0, 200.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if a0_photocentre(mid, period_d, plx, m_star) < a0_mas:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def fold_inc(i_deg):
    return min(i_deg, 180.0 - i_deg)


# ---------------------------------------------------------------- least squares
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
    for _ in range(40):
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


def pcts(xs):
    return {k: pct(xs, q) for k, q in (("p2.5", 0.025), ("p16", 0.16), ("p50", 0.5), ("p84", 0.84),
                                        ("p97.5", 0.975))}


# ---------------------------------------------------------------- model
def param_names(spec):
    return list(BASE) + (list(ACC) if spec.get("acc") else []) + list(TI)


def design(points, spec):
    rows = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        t = (tr["t_jd"] - JD_J2017_5) / YEAR_D
        r = [s, c, tr["pf"], t * s, t * c]
        if spec.get("acc"):
            r += [0.5 * t * t * s, 0.5 * t * t * c]
        X, Y = kepler_xy(tr["t_jd"], spec["period_d"], spec["ecc"], spec["tperi_jd"])
        r += [X * c, X * s, Y * c, Y * s]
        rows.append(r)
    return rows


def model_w(points, spec, base, ti):
    """Noise-free abscissae for base = (da, dd, plx, mua, mud) and Thiele-Innes ti = (A, B, F, G); for tests."""
    out = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        t = (tr["t_jd"] - JD_J2017_5) / YEAR_D
        X, Y = kepler_xy(tr["t_jd"], spec["period_d"], spec["ecc"], spec["tperi_jd"])
        A, B, F, G = ti
        out.append((base[0] + base[3] * t) * s + (base[1] + base[4] * t) * c + base[2] * tr["pf"]
                   + (A * X + F * Y) * c + (B * X + G * Y) * s)
    return out


def run_model(points, name, n_draws=MC_DRAWS, seed=MC_SEED):
    spec = MODELS[name]
    names = param_names(spec)
    res = {"model": name, "n_points": len(points), "parameters": names,
           "ephemeris": {"period_d": spec["period_d"], "ecc": spec["ecc"], "tperi_jd": spec["tperi_jd"]}}
    if len(points) < len(names) + 5:
        res["status"] = "TOO_FEW_POINTS"
        return res
    rows = design(points, spec)
    y = [p["w"] for p in points]
    sig = [p["sigma"] for p in points]
    jit, beta, cov, chi2, w = fit_with_jitter(rows, y, sig)
    err = [math.sqrt(max(cov[i][i], 0.0)) for i in range(len(names))]
    res.update({"jitter_mas": jit, "chi2": chi2, "dof": len(rows) - len(names), "median_sigma_mas": pct(sig, 0.5),
                "values": dict(zip(names, beta)), "errors": dict(zip(names, err))})
    plx = beta[2]
    res["mode"] = ("absolute" if abs(plx - PLX_REF) <= PLX_TOL else
                   ("residuals" if abs(plx) <= PLX_TOL else "PARALLAX_MISMATCH"))
    idx = [names.index(x) for x in TI]
    keep = [i for i in range(len(names)) if i not in idx]
    chi2_wo = solve_wls([[r[i] for i in keep] for r in rows], y, w)[2]
    A, B, F, G = (beta[i] for i in idx)
    a0, inc, Om, om = campbell(A, B, F, G)
    C = [[0.5 * (cov[i][j] + cov[j][i]) for j in idx] for i in idx]
    L = cholesky(C)
    rng = random.Random(seed)
    a0s, incs, folds, Oms, masses = [], [], [], [], []
    for _ in range(n_draws):
        z = [rng.gauss(0.0, 1.0) for _ in range(4)]
        d = [beta[idx[i]] + sum(L[i][k] * z[k] for k in range(i + 1)) for i in range(4)]
        ca = campbell(*d)
        a0s.append(ca[0])
        incs.append(ca[1])
        folds.append(fold_inc(ca[1]))
        Oms.append(ca[2])
        masses.append(mass_from_a0(ca[0], spec["period_d"]))
    res["planet_b"] = {
        "thiele_innes_mas": [A, B, F, G], "thiele_innes_err_mas": [err[i] for i in idx],
        "delta_chi2": chi2_wo - chi2, "a0_mas": a0, "inc_deg": inc, "inc_folded_deg": fold_inc(inc),
        "node_mod180_deg": Om, "omega_star_deg": om, "mass_mj": mass_from_a0(a0, spec["period_d"]),
        "a0_pred_ls26_mas": a0_photocentre(REFS[PRIMARY]["mass_mj"][0], spec["period_d"]),
        "mc": {"a0": pcts(a0s), "inc": pcts(incs), "inc_folded": pcts(folds), "node": pcts(Oms),
               "mass_mj": pcts(masses)},
    }
    res["status"] = "FITTED"
    return res


def z_grade(x, sx, ref, sref):
    z = (x - ref) / math.sqrt(sx * sx + sref * sref)
    return z, ("CONSISTENT" if abs(z) <= 2.0 else ("TENSION" if abs(z) <= 3.0 else "INCONSISTENT"))


def grade(primary):
    """Frozen grading of model EA (PREREG-2026-12-03-eps-eri-b-epoch-mass.md)."""
    g = {"rules": "PREREG-2026-12-03-eps-eri-b-epoch-mass.md"}
    if primary.get("status") != "FITTED":
        g.update({"status": "UNGRADABLE", "why": primary.get("status")})
        return g
    if primary["n_points"] < N_MIN_TRANSITS:
        g.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return g
    if primary["mode"] == "PARALLAX_MISMATCH":
        g.update({"status": "UNGRADABLE", "why": "PARALLAX_MISMATCH"})
        return g
    g["mode"] = primary["mode"]
    pb = primary["planet_b"]
    mc = pb["mc"]
    det = pb["delta_chi2"] >= DETECT_DCHI2
    m50, sm = mc["mass_mj"]["p50"], 0.5 * (mc["mass_mj"]["p84"] - mc["mass_mj"]["p16"])
    i50, si = mc["inc_folded"]["p50"], 0.5 * (mc["inc_folded"]["p84"] - mc["inc_folded"]["p16"])
    g.update({"detected": det, "delta_chi2": pb["delta_chi2"], "mass_mj_p50": m50, "mass_mj_sigma": sm,
              "mass_mj_p97.5": mc["mass_mj"]["p97.5"], "inc_folded_p50": i50, "inc_folded_sigma": si})
    refs = {}
    for name, ref in REFS.items():
        rm, srm = ref["mass_mj"]
        ri, sri = ref["inc_deg"]
        if det:
            zm, gm = z_grade(m50, sm, rm, srm)
            zi, gi = z_grade(i50, si, ri, sri)
            if gm == "INCONSISTENT" or gi == "INCONSISTENT":
                verdict = "REFUTED"
            elif gm == "CONSISTENT" and gi == "CONSISTENT":
                verdict = "CONFIRMED"
            else:
                verdict = "TENSION"
            refs[name] = {"z_mass": zm, "mass_grade": gm, "z_inc": zi, "inc_grade": gi, "verdict": verdict}
        else:
            lim = mc["mass_mj"]["p97.5"]
            verdict = "REFUTED" if lim < rm - 3.0 * srm else "INCONCLUSIVE"
            refs[name] = {"mass_upper_limit_mj": lim, "verdict": verdict}
    g["references"] = refs
    g["headline"] = refs[PRIMARY]["verdict"]
    g["status"] = "GRADED"
    return g


# ---------------------------------------------------------------- download
def http_get(url, timeout=600):
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-planet-yield/" + VERSION + " (research)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def candidate_urls():
    urls = []
    for rt in ("EPOCH_ASTROMETRY", "EPOCH_ASTROMETRY_BRIGHT"):
        for ds in ("DATAMODEL_STANDARD", "DATAMODEL_GAIA", "INDIVIDUAL"):
            urls.append(DATALINK + "?" + urllib.parse.urlencode(
                {"RETRIEVAL_TYPE": rt, "ID": SOURCE_ID, "RELEASE": "Gaia DR4", "FORMAT": "csv",
                 "DATA_STRUCTURE": ds, "VALID_DATA": "false"}))
    for ep in ENDPOINTS:
        for t in TAP_TABLES:
            urls.append(ep + "/sync?" + urllib.parse.urlencode(
                {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "2000000",
                 "QUERY": "SELECT * FROM " + t + " WHERE source_id = " + SOURCE_ID}))
    return urls


def fetch(get=http_get, sleep=time.sleep, rounds=6, wait_s=300):
    log = []
    for rnd in range(rounds):
        for url in candidate_urls():
            try:
                blob = get(url)
                rows = parse_table(blob)
                obs, info = observations(rows)
                log.append({"round": rnd, "url": url, "bytes": len(blob), "rows": len(rows), "obs": len(obs),
                            "why": info.get("why")})
                if obs:
                    return blob, rows, url, log
            except Exception as e:  # noqa: BLE001 - every failure is logged and the next source tried
                log.append({"round": rnd, "url": url, "error": str(e)[:300]})
        if rnd < rounds - 1:
            sleep(wait_s)
    return None, [], None, log


# ---------------------------------------------------------------- job
def analyse(rows, n_draws=MC_DRAWS):
    obs, info = observations(rows)
    out = {"observation_info": info}
    if not obs:
        out["status"] = "NO_USABLE_DATA"
        return out, [], []
    transits = transits_from_obs(obs)
    out["n_transits"] = len(transits)
    out["n_ccd_observations"] = len(obs)
    out["time_span_jd"] = [transits[0]["t_jd"], transits[-1]["t_jd"]]
    models = {}
    for name in MODELS:
        try:
            models[name] = run_model(transits, name, n_draws=n_draws)
        except Exception as e:  # noqa: BLE001
            models[name] = {"status": "FAILED", "error": str(e)[:300]}
    try:
        models["EA_per_ccd"] = run_model(obs, "EA", n_draws=n_draws)
        models["EA_per_ccd"]["model"] = "EA on single-CCD observations (sensitivity)"
    except Exception as e:  # noqa: BLE001
        models["EA_per_ccd"] = {"status": "FAILED", "error": str(e)[:300]}
    out["models"] = models
    out["grading"] = grade(models["EA"])
    out["reported_only_grades"] = {k: grade(v) for k, v in models.items() if k != "EA"}
    out["status"] = out["grading"]["status"]
    return out, transits, obs


def write_points(path, pts, keys):
    with open(path, "w") as fh:
        fh.write(",".join(keys) + "\n")
        for p in pts:
            fh.write(",".join(repr(p[k]) if isinstance(p[k], float) else str(p[k]) for k in keys) + "\n")


def main(argv=None, get=http_get, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--input", default="", help="local download to use instead of the network")
    ap.add_argument("--draws", type=int, default=MC_DRAWS)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    res = {"version": VERSION, "source_id": SOURCE_ID, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "references": REFS, "primary": PRIMARY, "m_star": M_STAR, "plx_ref_mas": PLX_REF,
           "a0_pred_ls26_mas": a0_photocentre(REFS[PRIMARY]["mass_mj"][0], P_LS26_D),
           "a0_pred_fgs_mass_mas": a0_photocentre(REFS["benedict-2006-fgs"]["mass_mj"][0], P_LS26_D)}
    if a.input:
        with open(a.input, "rb") as fh:
            blob = fh.read()
        rows, url, log = parse_table(blob), a.input, []
    else:
        blob, rows, url, log = fetch(get=get, sleep=sleep)
    res["download"] = {"url": url, "log": log}
    if blob:
        with open(os.path.join(a.out_dir, "epoch_astrometry_raw.csv"), "wb") as fh:
            fh.write(blob)
    out, transits, obs = analyse(rows, n_draws=a.draws)
    res.update(out)
    if transits:
        write_points(os.path.join(a.out_dir, "transits.csv"), transits,
                     ("transit", "t_jd", "psi", "pf", "w", "sigma", "n_ccd"))
    with open(os.path.join(a.out_dir, "epseri_ea_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    g = res.get("grading") or {}
    print(json.dumps({"status": res.get("status"), "headline": g.get("headline"), "detected": g.get("detected"),
                      "mass_mj_p50": g.get("mass_mj_p50"), "inc_folded_p50": g.get("inc_folded_p50"),
                      "references": g.get("references")}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
