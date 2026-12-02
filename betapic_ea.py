# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Weigh both planets of beta Pictoris with Gaia DR4 epoch astrometry (PREREG-2026-12-02-beta-pic-epoch-masses.md).

Question: with the orbital geometry of planets b and c fixed to the GRAVITY interferometer's orbits (Lacour et al.
2021, A&A 654, L2, Table 2, column 'RV + b and c astrometry'), how large is the star's reflex motion in Gaia DR4's
own per-transit along-scan positions, and so what are the masses of b and c?

Model (one row per field-of-view transit; w = along-scan abscissa in mas, psi = scan position angle from north
towards east, Pi = along-scan parallax factor, t = years from J2017.5 = JD 2457936.875):
    w = (da + mu_a t) sin psi + (dd + mu_d t) cos psi + plx Pi
        - k_b [D_b(t) cos psi + R_b(t) sin psi] - k_c [D_c(t) cos psi + R_c(t) sin psi]
where (R_p, D_p) = (B X + G Y, A X + F Y) is planet p's offset from the star (mas, east and north) on GRAVITY's
orbit, A, B, F, G its Thiele-Innes constants (semi-major axis a_au times the DR4 parallax) and X = cos E - e,
Y = sqrt(1 - e^2) sin E. k_p is the star's reflex fraction: k_c = m_c / (M + m_c), k_b = m_b / (M + m_c + m_b)
(Jacobi coordinates, as orbitize!). The model is linear in its 7 parameters; weighted least squares with an extra
per-transit jitter added in quadrature so that the reduced chi^2 is 1 when it exceeds 1.

Primary model 'J' is graded; the others are reported only (see the PREREG note).
Standard library only. Made with AI agents working in MV2's name.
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

VERSION = "0.15.0"
SOURCE_ID = "4792774797545800832"     # beta Pic, Gaia DR3 = DR4 source_id
JD_J2010 = 2455197.5
JD_J2017_5 = 2457936.875
YEAR_D = 365.25
MJD_ZERO = 2400000.5
MJUP_MSUN = 9.547919e-4               # IAU 2015 nominal GM_J / GM_sun
PLX_DR4 = 51.32857920556586           # mas, gaiadr4.nss_two_body_orbit_supp row read 2026-12-02 (v0.14.0)
PLX_TOL = 2.0
N_MIN_TRANSITS = 50
DETECT_SNR = 5.0
M_STAR = 1.75
M_STAR_ERR = 0.03
TAU_REF_MJD = 59000.0
MC_DRAWS = 4000
MC_SEED = 20261202
MAX_ERR_MAS = 1000.0                  # larger errors are DR4 sentinels (2.06e8) for unused CCDs
# Lacour et al. 2021, Table 2, column 4 (RV + b and c astrometry), posterior medians. omega is the planet's own
# argument of periastron (orbitize! convention); tau is the periastron epoch in fractional periods after MJD 59000.
GRAVITY = {
    "c": {"a_au": 2.68, "e": 0.32, "i_deg": 88.95, "omega_deg": 66.0, "Omega_deg": 31.06, "tau": 0.724},
    "b": {"a_au": 9.93, "e": 0.103, "i_deg": 89.00, "omega_deg": 199.3, "Omega_deg": 31.79, "tau": 0.719},
}
REF_MASS_MJ = {"c": (8.89, 0.75), "b": (11.90, 2.99)}   # same column; b's +2.93/-3.04 symmetrised
OTHER_MASSES_MJ = {
    "Brandt et al. 2021 (Hipparcos-Gaia + RV + imaging)": {"b": "9.3 +2.6 -2.5", "c": "8.3 +- 1.0"},
    "Lacour et al. 2021 (GRAVITY + RV)": {"b": "11.90 +2.93 -3.04", "c": "8.89 +- 0.75"},
}
BASE = ("ra_offset_mas", "dec_offset_mas", "parallax_mas", "pmra_mas_yr", "pmdec_mas_yr")
ACC = ("acc_ra_mas_yr2", "acc_dec_mas_yr2")
MODELS = {
    "J": {"acc": False, "reflex": ("b", "c"), "free": (), "graded": True},
    "J_acc": {"acc": True, "reflex": ("b", "c"), "free": ()},
    "J_P1221": {"acc": False, "reflex": ("b", "c"), "free": (), "P_c_d": 1221.0},
    "C_acc": {"acc": True, "reflex": ("c",), "free": ()},
    "F_c_b": {"acc": False, "reflex": ("b",), "free": ("c",)},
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
def periods_d(m_b_mj=REF_MASS_MJ["b"][0], m_c_mj=REF_MASS_MJ["c"][0], m_star=M_STAR):
    """Kepler periods (days) from GRAVITY's semi-major axes, Jacobi masses as orbitize!."""
    mc, mb = m_c_mj * MJUP_MSUN, m_b_mj * MJUP_MSUN
    pc = math.sqrt(GRAVITY["c"]["a_au"] ** 3 / (m_star + mc)) * YEAR_D
    pb = math.sqrt(GRAVITY["b"]["a_au"] ** 3 / (m_star + mc + mb)) * YEAR_D
    return {"b": pb, "c": pc}


def ephemerides(p_c_d=None):
    per = periods_d()
    if p_c_d:
        per["c"] = p_c_d
    eph = {}
    for p in ("b", "c"):
        g = GRAVITY[p]
        eph[p] = {"period_d": per[p], "ecc": g["e"], "tperi_jd": MJD_ZERO + TAU_REF_MJD + g["tau"] * per[p]}
    return eph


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


def rel_ti(planet, plx=PLX_DR4):
    g = GRAVITY[planet]
    return thiele_innes(g["a_au"] * plx, g["i_deg"], g["Omega_deg"], g["omega_deg"])


def mass_c_mj(k_c, m_star=M_STAR):
    return k_c * m_star / (1.0 - k_c) / MJUP_MSUN


def mass_b_mj(k_b, m_c_mj, m_star=M_STAR):
    return k_b * (m_star + m_c_mj * MJUP_MSUN) / (1.0 - k_b) / MJUP_MSUN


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


# ---------------------------------------------------------------- models
def param_names(spec):
    names = list(BASE) + (list(ACC) if spec.get("acc") else [])
    names += ["k_" + p for p in spec["reflex"]]
    for p in spec["free"]:
        names += [x + "_" + p for x in ("A", "B", "F", "G")]
    return names


def design(points, spec, eph, ti):
    rows = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        t = (tr["t_jd"] - JD_J2017_5) / YEAR_D
        r = [s, c, tr["pf"], t * s, t * c]
        if spec.get("acc"):
            r += [0.5 * t * t * s, 0.5 * t * t * c]
        for p in spec["reflex"]:
            X, Y = kepler_xy(tr["t_jd"], eph[p])
            A, B, F, G = ti[p]
            r.append(-((A * X + F * Y) * c + (B * X + G * Y) * s))
        for p in spec["free"]:
            X, Y = kepler_xy(tr["t_jd"], eph[p])
            r += [X * c, X * s, Y * c, Y * s]
        rows.append(r)
    return rows


def model_signal(points, eph, ti, k):
    """Star reflex along scan (mas) for reflex fractions k = {'b': kb, 'c': kc}; used by tests and checks."""
    out = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        v = 0.0
        for p, kp in k.items():
            X, Y = kepler_xy(tr["t_jd"], eph[p])
            A, B, F, G = ti[p]
            v -= kp * ((A * X + F * Y) * c + (B * X + G * Y) * s)
        out.append(v)
    return out


def grade_mass(m, s, ref, sref):
    z = (m - ref) / math.sqrt(s * s + sref * sref)
    g = "CONSISTENT" if abs(z) <= 2.0 else ("TENSION" if abs(z) <= 3.0 else "INCONSISTENT")
    return z, g


def run_model(points, name, n_draws=MC_DRAWS, seed=MC_SEED):
    spec = MODELS[name]
    eph = ephemerides(spec.get("P_c_d"))
    ti = {p: rel_ti(p) for p in ("b", "c")}
    names = param_names(spec)
    res = {"model": name, "n_points": len(points), "parameters": names,
           "ephemeris": {p: dict(eph[p]) for p in ("b", "c")}}
    if len(points) < len(names) + 5:
        res["status"] = "TOO_FEW_POINTS"
        return res
    rows = design(points, spec, eph, ti)
    y = [p["w"] for p in points]
    sig = [p["sigma"] for p in points]
    jit, beta, cov, chi2, w = fit_with_jitter(rows, y, sig)
    err = [math.sqrt(max(cov[i][i], 0.0)) for i in range(len(names))]
    res.update({"jitter_mas": jit, "chi2": chi2, "dof": len(rows) - len(names), "median_sigma_mas": pct(sig, 0.5),
                "values": dict(zip(names, beta)), "errors": dict(zip(names, err))})
    plx = beta[2]
    res["mode"] = ("absolute" if abs(plx - PLX_DR4) <= PLX_TOL else
                   ("residuals" if abs(plx) <= PLX_TOL else "PARALLAX_MISMATCH"))
    # significance of each reflex term: delta chi^2 when it is dropped (same weights)
    for p in spec["reflex"]:
        j = names.index("k_" + p)
        keep = [i for i in range(len(names)) if i != j]
        chi2_wo = solve_wls([[r[i] for i in keep] for r in rows], y, w)[2]
        res["delta_chi2_k_" + p] = chi2_wo - chi2
    kc = beta[names.index("k_c")] if "k_c" in names else None
    skc = err[names.index("k_c")] if "k_c" in names else None
    m_c = mass_c_mj(kc) if kc is not None else REF_MASS_MJ["c"][0]
    masses = {}
    if kc is not None:
        dm = skc * M_STAR / (1.0 - kc) ** 2 / MJUP_MSUN
        masses["c"] = {"k": kc, "k_err": skc, "snr": kc / skc if skc > 0 else None, "mass_mj": m_c,
                       "mass_err_mj": math.hypot(dm, m_c * M_STAR_ERR / M_STAR),
                       "a0_mas": kc * GRAVITY["c"]["a_au"] * PLX_DR4}
    if "k_b" in names:
        kb, skb = beta[names.index("k_b")], err[names.index("k_b")]
        mb = mass_b_mj(kb, m_c)
        dm = skb * (M_STAR + m_c * MJUP_MSUN) / (1.0 - kb) ** 2 / MJUP_MSUN
        masses["b"] = {"k": kb, "k_err": skb, "snr": kb / skb if skb > 0 else None, "mass_mj": mb,
                       "mass_err_mj": math.hypot(dm, mb * M_STAR_ERR / M_STAR),
                       "a0_mas": kb * GRAVITY["b"]["a_au"] * PLX_DR4}
    res["masses"] = masses
    for p in spec["free"]:
        idx = [names.index(x + "_" + p) for x in ("A", "B", "F", "G")]
        A, B, F, G = (beta[i] for i in idx)
        a0, inc, Om, om = campbell(A, B, F, G)
        C = [[0.5 * (cov[i][j] + cov[j][i]) for j in idx] for i in idx]
        L = cholesky(C)
        rng = random.Random(seed)
        a0s, incs, Oms = [], [], []
        for _ in range(n_draws):
            z = [rng.gauss(0.0, 1.0) for _ in range(4)]
            d = [beta[idx[i]] + sum(L[i][k] * z[k] for k in range(i + 1)) for i in range(4)]
            ca = campbell(*d)
            a0s.append(ca[0])
            incs.append(ca[1])
            Oms.append(ca[2])
        res["free_" + p] = {"thiele_innes_mas": [A, B, F, G], "a0_mas": a0, "inc_deg": inc, "node_mod180_deg": Om,
                            "omega_star_deg": om, "a0_p16_p50_p84": [pct(a0s, .16), pct(a0s, .5), pct(a0s, .84)],
                            "inc_p16_p50_p84": [pct(incs, .16), pct(incs, .5), pct(incs, .84)],
                            "node_p16_p50_p84": [pct(Oms, .16), pct(Oms, .5), pct(Oms, .84)],
                            "gravity": dict(GRAVITY[p]),
                            "mass_mj_from_a0": mass_c_mj(a0 / (GRAVITY[p]["a_au"] * PLX_DR4))}
    res["status"] = "FITTED"
    return res


def grade(primary):
    """Frozen grading of model J (PREREG-2026-12-02-beta-pic-epoch-masses.md)."""
    g = {"rules": "PREREG-2026-12-02-beta-pic-epoch-masses.md"}
    if primary.get("status") != "FITTED":
        g["status"] = "UNGRADABLE"
        g["why"] = primary.get("status")
        return g
    if primary["n_points"] < N_MIN_TRANSITS:
        g.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return g
    if primary["mode"] == "PARALLAX_MISMATCH":
        g.update({"status": "UNGRADABLE", "why": "PARALLAX_MISMATCH"})
        return g
    mc = primary["masses"]["c"]
    if mc["snr"] is not None and mc["snr"] < -3.0:
        g.update({"status": "CONVENTION_FLAG", "why": "k_c negative at more than 3 sigma"})
        return g
    per = {}
    for p in ("c", "b"):
        m = primary["masses"][p]
        det = m["snr"] is not None and m["snr"] >= DETECT_SNR
        rec = {"detected": det, "snr": m["snr"], "mass_mj": m["mass_mj"], "mass_err_mj": m["mass_err_mj"]}
        if det:
            z, gr = grade_mass(m["mass_mj"], m["mass_err_mj"], *REF_MASS_MJ[p])
            rec.update({"z_vs_gravity_rv": z, "grade": gr})
        else:
            rec["grade"] = "NOT_DETECTED"
        per[p] = rec
    g["planets"] = per
    g["b_mass_beats_gravity_rv_precision"] = bool(per["b"]["detected"] and per["b"]["mass_err_mj"] <= 1.5)
    g["status"] = "PROVISIONAL_RESIDUALS" if primary["mode"] == "residuals" else "GRADED"
    return g


# ---------------------------------------------------------------- download
def http_get(url, timeout=600):
    req = urllib.request.Request(url, headers={"User-Agent": "gaia-dr4-planet-yield/" + VERSION + " (research)"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def candidate_urls():
    urls = []
    for rt in ("EPOCH_ASTROMETRY", "EPOCH_ASTROMETRY_BRIGHT"):
        for ds in ("DATAMODEL_GAIA", "INDIVIDUAL", "DATAMODEL_STANDARD"):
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
def analyse(rows):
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
            models[name] = run_model(transits, name)
        except Exception as e:  # noqa: BLE001
            models[name] = {"status": "FAILED", "error": str(e)[:300]}
    try:
        models["J_per_ccd"] = run_model(obs, "J")
        models["J_per_ccd"]["model"] = "J on single-CCD observations (sensitivity)"
    except Exception as e:  # noqa: BLE001
        models["J_per_ccd"] = {"status": "FAILED", "error": str(e)[:300]}
    out["models"] = models
    out["grading"] = grade(models["J"])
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
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    res = {"version": VERSION, "source_id": SOURCE_ID, "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "gravity_elements": GRAVITY, "reference_masses_mj": REF_MASS_MJ, "other_masses_mj": OTHER_MASSES_MJ,
           "m_star": M_STAR, "plx_dr4": PLX_DR4, "periods_d": periods_d()}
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
    out, transits, obs = analyse(rows)
    res.update(out)
    if transits:
        write_points(os.path.join(a.out_dir, "transits.csv"), transits,
                     ("transit", "t_jd", "psi", "pf", "w", "sigma", "n_ccd"))
    with open(os.path.join(a.out_dir, "betapic_ea_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    g = res.get("grading") or {}
    print(json.dumps({"status": res.get("status"), "planets": g.get("planets"),
                      "b_precise": g.get("b_mass_beats_gravity_rv_precision")}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
