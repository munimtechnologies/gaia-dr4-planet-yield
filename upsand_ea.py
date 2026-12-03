# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Upsilon Andromedae c and d from Gaia DR4 epoch astrometry.

Rules: AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md (frozen 1 December 2026, before Gaia DR4 opened), carried
over unchanged; what this file replaces (the download and the fitter) is listed in
AMENDMENT-2026-12-03-ups-and-epoch-datalink.md.

Question: do Gaia DR4's own per-transit along-scan positions of upsilon Andromedae (Gaia DR4 348020482735930112,
G = 3.97) show the photocentre orbits that the Hubble FGS solution of McArthur et al. (2010, ApJ 715, 1203) predicts
for planets c (0.62 mas, i = 7.9 deg) and d (1.39 mas, i = 23.8 deg), and what is the mutual inclination of c and d?

Model (one row per field-of-view transit; w = along-scan abscissa in mas, psi = scan position angle from north
towards east, Pi = along-scan parallax factor, t = years from J2017.5 = JD 2457936.875):
    w = (da + mu_a t + 0.5 acc_a t^2) sin psi + (dd + mu_d t + 0.5 acc_d t^2) cos psi + plx Pi
        + sum over planets p of [(A_p X_p + F_p Y_p) cos psi + (B_p X_p + G_p Y_p) sin psi]
with X = cos E - e, Y = sqrt(1 - e^2) sin E from the fixed radial-velocity ephemeris (period, eccentricity, time of
periastron) and (A, B, F, G) the Thiele-Innes constants of the star's photocentre orbit, free. The model is linear in
its 7 + 4 n parameters; weighted least squares with an extra per-transit jitter added in quadrature so that the
reduced chi^2 is 1 when it exceeds 1. The acceleration terms absorb the candidate planet e and the stellar companion.
Primary model 'EA' is graded; the others are reported only.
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

VERSION = "0.16.0"
SOURCE_ID = "348020482735930112"     # ups And, Gaia DR3 = DR4 source_id
JD_J2010 = 2455197.5
JD_J2017_5 = 2457936.875
YEAR_D = 365.25
MJD_ZERO = 2400000.5
MJUP_MSUN = 9.547919e-4               # IAU 2015 nominal GM_J / GM_sun
PLX_DR3 = 74.19                       # mas; parallax gate of the frozen rules
PLX_DR4 = 74.25012269782624           # mas, gaiadr4.nss_two_body_orbit_supp row read 2026-12-02 (v0.11.0)
PLX_TOL = 3.0
N_MIN_TRANSITS = 20
DETECT_DCHI2 = 30.0
M_STAR = 1.31                         # M_sun, as McArthur et al. 2010
MC_DRAWS = 4000
MC_SEED = 20261202
MAX_ERR_MAS = 1000.0                  # larger errors are DR4 sentinels (2.06e8) for unused CCDs

# Frozen radial-velocity ephemeris (amendment of 2026-12-01): P and e from Harada et al. 2025 (NASA Exoplanet Archive
# ps table, read 2026-12-01), times of periastron from McArthur et al. 2010.
EPH_HARADA = {
    "c": {"period_d": 241.201, "ecc": 0.274, "tperi_jd": 2449922.532},
    "d": {"period_d": 1281.40, "ecc": 0.3139, "tperi_jd": 2450059.382},
}
# Sensitivity ephemeris (reported only): Curiel et al. 2011, A&A 525, A78, the archive's default solution on
# 2026-12-02 (pl_orbper, pl_orbeccen, pl_orbtper).
EPH_CURIEL = {
    "c": {"period_d": 241.258, "ecc": 0.2596, "tperi_jd": 2450157.78},
    "d": {"period_d": 1276.46, "ecc": 0.2987, "tperi_jd": 2451347.48},
}
EPHEMERIDES = {"harada": EPH_HARADA, "curiel": EPH_CURIEL}
# McArthur et al. 2010 (HST FGS + RV): true masses, inclinations and nodes; m sin i from the radial velocities.
FGS = {
    "c": {"mass_mj": 13.98, "i_deg": 7.868, "i_err_deg": 1.003, "Omega_deg": 236.853, "msini_mj": 1.98},
    "d": {"mass_mj": 10.25, "i_deg": 23.758, "i_err_deg": 1.316, "Omega_deg": 4.073, "msini_mj": 4.33},
}
FGS_MUTUAL_DEG = 29.917
# Already known before this fit (v0.11.0, read 2026-12-02): DR4's own two-body solution for the star at d's period.
DR4_TWO_BODY_D = {"table": "gaiadr4.nss_two_body_orbit_supp", "period_d": 1247.185, "period_err_d": 87.30,
                  "a0_mas": 0.53323, "a0_err_mas": 0.06608, "inc_deg": 100.42, "inc_err_deg": 7.95,
                  "ecc": 0.125, "ecc_err": 0.288, "significance": 8.07}
BASE = ("ra_offset_mas", "dec_offset_mas", "parallax_mas", "pmra_mas_yr", "pmdec_mas_yr")
ACC = ("acc_ra_mas_yr2", "acc_dec_mas_yr2")
MODELS = {
    "EA": {"acc": True, "free": ("c", "d"), "eph": "harada", "graded": True},
    "EA_noacc": {"acc": False, "free": ("c", "d"), "eph": "harada"},
    "EA_curiel": {"acc": True, "free": ("c", "d"), "eph": "curiel"},
    "EA_d_only": {"acc": True, "free": ("d",), "eph": "harada"},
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


def _collect(rows, names, use_flag):
    obs, n_flag, n_bad = [], 0, 0
    for i, r in enumerate(rows):
        if use_flag and names["use"] and not truthy(r.get(names["use"])):
            n_flag += 1
            continue
        v = [num(r.get(names[k])) for k in ("time", "w", "err", "psi", "pf")]
        if any(x is None for x in v) or not (0.0 < v[2] < MAX_ERR_MAS):
            n_bad += 1
            continue
        jd = to_jd(v[0])
        if jd is None:
            return None, n_flag, n_bad
        tid = str(r.get(names["transit"])).strip() if names["transit"] else "row%d" % i
        obs.append({"transit": tid, "t_jd": jd, "w": v[1], "sigma": v[2], "psi_raw": v[3], "pf": v[4]})
    return obs, n_flag, n_bad


def observations(rows, source_id=SOURCE_ID):
    """Per-CCD observations kept: finite time, abscissa, error (< MAX_ERR_MAS), scan angle and parallax factor,
    and used_by_agis_al true when that column exists (the flag is ignored, and recorded as ignored, only if honouring
    it leaves nothing: frozen rule). Returns (obs, info); obs items are dicts."""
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
    obs, n_flag, n_bad = _collect(rows, names, True)
    if obs is None:
        info["why"] = "TIME_UNIT_UNKNOWN"
        return [], info
    info["used_flag_ignored"] = False
    if not obs and names["use"] and n_flag > 0:
        obs, n_flag, n_bad = _collect(rows, names, False)
        info["used_flag_ignored"] = True
        if obs is None:
            info["why"] = "TIME_UNIT_UNKNOWN"
            return [], info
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


def a_rel_au(period_d, m_total_msun):
    return (m_total_msun * (period_d / YEAR_D) ** 2) ** (1.0 / 3.0)


def a0_from_mass(planet, m_mj, eph=EPH_HARADA, plx=PLX_DR4, m_star=M_STAR):
    """Photocentre semi-major axis (mas) of the star for a dark companion of mass m_mj on the planet's RV period."""
    m = m_mj * MJUP_MSUN
    return plx * a_rel_au(eph[planet]["period_d"], m_star + m) * m / (m_star + m)


def mass_from_a0(planet, a0_mas, eph=EPH_HARADA, plx=PLX_DR4, m_star=M_STAR):
    """Dark-companion mass (M_J) that gives photocentre semi-major axis a0 (fixed point of a0 = plx a_rel m/(M+m))."""
    if a0_mas <= 0.0:
        return 0.0
    m = 0.001
    for _ in range(200):
        m_new = a0_mas * (m_star + m) / (plx * a_rel_au(eph[planet]["period_d"], m_star + m))
        if abs(m_new - m) < 1e-15:
            m = m_new
            break
        m = m_new
    return m / MJUP_MSUN


def mutual_inclinations(i1_deg, O1_deg, i2_deg, O2_deg):
    """The two mutual inclinations (deg) allowed when each node is known only modulo 180 deg: (lower, upper)."""
    i1, i2 = math.radians(i1_deg), math.radians(i2_deg)
    out = []
    for dO in (O2_deg - O1_deg, O2_deg - O1_deg + 180.0):
        c = math.cos(i1) * math.cos(i2) + math.sin(i1) * math.sin(i2) * math.cos(math.radians(dO))
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return min(out), max(out)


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


def summary5(xs):
    return {"p2.5": pct(xs, .025), "p16": pct(xs, .16), "p50": pct(xs, .5), "p84": pct(xs, .84), "p97.5": pct(xs, .975)}


# ---------------------------------------------------------------- models
def param_names(spec):
    names = list(BASE) + (list(ACC) if spec.get("acc") else [])
    for p in spec["free"]:
        names += [x + "_" + p for x in ("A", "B", "F", "G")]
    return names


def design(points, spec, eph):
    rows = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        t = (tr["t_jd"] - JD_J2017_5) / YEAR_D
        r = [s, c, tr["pf"], t * s, t * c]
        if spec.get("acc"):
            r += [0.5 * t * t * s, 0.5 * t * t * c]
        for p in spec["free"]:
            X, Y = kepler_xy(tr["t_jd"], eph[p])
            r += [X * c, X * s, Y * c, Y * s]
        rows.append(r)
    return rows


def model_signal(points, eph, ti):
    """Photocentre orbit along scan (mas) for Thiele-Innes constants ti = {planet: (A, B, F, G)}; used by tests."""
    out = []
    for tr in points:
        s, c = math.sin(tr["psi"]), math.cos(tr["psi"])
        v = 0.0
        for p, (A, B, F, G) in ti.items():
            X, Y = kepler_xy(tr["t_jd"], eph[p])
            v += (A * X + F * Y) * c + (B * X + G * Y) * s
        out.append(v)
    return out


def run_model(points, name, n_draws=MC_DRAWS, seed=MC_SEED):
    spec = MODELS[name]
    eph = EPHEMERIDES[spec["eph"]]
    names = param_names(spec)
    res = {"model": name, "n_points": len(points), "parameters": names, "ephemeris": spec["eph"],
           "ephemeris_values": {p: dict(eph[p]) for p in spec["free"]}}
    if len(points) < len(names) + 5:
        res["status"] = "TOO_FEW_POINTS"
        return res
    rows = design(points, spec, eph)
    y = [p["w"] for p in points]
    sig = [p["sigma"] for p in points]
    jit, beta, cov, chi2, w = fit_with_jitter(rows, y, sig)
    err = [math.sqrt(max(cov[i][i], 0.0)) for i in range(len(names))]
    res.update({"jitter_mas": jit, "chi2": chi2, "dof": len(rows) - len(names), "median_sigma_mas": pct(sig, 0.5),
                "values": dict(zip(names, beta)), "errors": dict(zip(names, err))})
    plx = beta[2]
    res["mode"] = ("absolute" if abs(plx - PLX_DR3) <= PLX_TOL else
                   ("residuals" if abs(plx) <= PLX_TOL else "PARALLAX_MISMATCH"))
    planets = {}
    idx_all = []
    for p in spec["free"]:
        idx = [names.index(x + "_" + p) for x in ("A", "B", "F", "G")]
        idx_all += idx
        keep = [i for i in range(len(names)) if i not in idx]
        chi2_wo = solve_wls([[r[i] for i in keep] for r in rows], y, w)[2]
        A, B, F, G = (beta[i] for i in idx)
        a0, inc, Om, om = campbell(A, B, F, G)
        a0_fgs = a0_from_mass(p, FGS[p]["mass_mj"], eph)
        rec = {"thiele_innes_mas": [A, B, F, G], "thiele_innes_err_mas": [err[i] for i in idx],
               "delta_chi2": chi2_wo - chi2, "a0_mas": a0, "inc_deg": inc, "node_mod180_deg": Om,
               "omega_photocentre_deg": om, "a0_fgs_mas": a0_fgs, "R": a0 / a0_fgs,
               "a0_edge_on_min_mass_mas": a0_from_mass(p, FGS[p]["msini_mj"], eph),
               "mass_mj_from_a0": mass_from_a0(p, a0, eph),
               "mass_mj_from_msini": (FGS[p]["msini_mj"] / math.sin(math.radians(inc))
                                      if 0.0 < inc < 180.0 and math.sin(math.radians(inc)) > 1e-6 else None),
               "fgs": dict(FGS[p])}
        planets[p] = rec
    # Monte Carlo over the joint Thiele-Innes block (frozen: 4000 draws, seed 20261202)
    if idx_all:
        C = [[0.5 * (cov[i][j] + cov[j][i]) for j in idx_all] for i in idx_all]
        L = cholesky(C)
        rng = random.Random(seed)
        draws = {p: {"a0": [], "inc": [], "node": [], "R": []} for p in spec["free"]}
        mut_lo, mut_hi = [], []
        n = len(idx_all)
        for _ in range(n_draws):
            z = [rng.gauss(0.0, 1.0) for _ in range(n)]
            d = [beta[idx_all[i]] + sum(L[i][k] * z[k] for k in range(i + 1)) for i in range(n)]
            cam = {}
            for j, p in enumerate(spec["free"]):
                ca = campbell(*d[4 * j:4 * j + 4])
                cam[p] = ca
                draws[p]["a0"].append(ca[0])
                draws[p]["inc"].append(ca[1])
                draws[p]["node"].append(ca[2])
                draws[p]["R"].append(ca[0] / planets[p]["a0_fgs_mas"])
            if "c" in cam and "d" in cam:
                lo, hi = mutual_inclinations(cam["c"][1], cam["c"][2], cam["d"][1], cam["d"][2])
                mut_lo.append(lo)
                mut_hi.append(hi)
        for p in spec["free"]:
            planets[p]["mc"] = {k: summary5(v) for k, v in draws[p].items()}
        if mut_lo:
            lo0, hi0 = mutual_inclinations(planets["c"]["inc_deg"], planets["c"]["node_mod180_deg"],
                                           planets["d"]["inc_deg"], planets["d"]["node_mod180_deg"])
            res["mutual_inclination_deg"] = {"point_lower": lo0, "point_upper": hi0,
                                             "lower": summary5(mut_lo), "upper": summary5(mut_hi),
                                             "fgs": FGS_MUTUAL_DEG}
    res["planets"] = planets
    res["status"] = "FITTED"
    return res


def grade_planet(rec):
    det = rec["delta_chi2"] >= DETECT_DCHI2
    R = rec["mc"]["R"]
    if R["p97.5"] < 0.60 or (det and R["p2.5"] > 1.67):
        g = "FGS_REFUTED"
    elif det and 0.70 <= R["p50"] <= 1.43:
        g = "FGS_SUPPORTED"
    else:
        g = "INCONCLUSIVE"
    return {"detected": det, "delta_chi2": rec["delta_chi2"], "R_p2.5": R["p2.5"], "R_p50": R["p50"],
            "R_p97.5": R["p97.5"], "a0_mas": rec["a0_mas"], "inc_deg": rec["inc_deg"],
            "mass_mj_from_a0": rec["mass_mj_from_a0"], "grade": g}


def grade(primary):
    """Frozen grading of model EA (AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md)."""
    g = {"rules": "AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md (unchanged; see AMENDMENT-2026-12-03)"}
    if primary.get("status") != "FITTED":
        g.update({"status": "UNGRADABLE", "why": primary.get("status")})
        return g
    if primary["n_points"] < N_MIN_TRANSITS:
        g.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return g
    if primary["mode"] == "PARALLAX_MISMATCH":
        g.update({"status": "UNGRADABLE", "why": "PARALLAX_MISMATCH"})
        return g
    per = {p: grade_planet(primary["planets"][p]) for p in ("c", "d")}
    g["planets"] = per
    gc, gd = per["c"]["grade"], per["d"]["grade"]
    if gc == gd and gc != "INCONCLUSIVE":
        g["headline"] = gc
    elif {gc, gd} == {"FGS_SUPPORTED", "FGS_REFUTED"}:
        g["headline"] = "MIXED"
    else:
        g["headline"] = "INCONCLUSIVE"
    if per["c"]["detected"] and per["d"]["detected"] and "mutual_inclination_deg" in primary:
        mi = primary["mutual_inclination_deg"]
        meds = (mi["lower"]["p50"], mi["upper"]["p50"])
        dist = [abs(m - FGS_MUTUAL_DEG) for m in meds]
        if min(dist) <= 10.0:
            mg = "MUTUAL_CONSISTENT"
        elif min(dist) > 20.0:
            mg = "MUTUAL_INCONSISTENT"
        else:
            mg = "MUTUAL_INCONCLUSIVE"
        g["mutual"] = {"branch_medians_deg": list(meds), "fgs_deg": FGS_MUTUAL_DEG, "grade": mg}
    else:
        g["mutual"] = {"grade": "MUTUAL_UNGRADED", "why": "both orbits must be detected"}
    g["status"] = "PROVISIONAL_RESIDUALS" if primary["mode"] == "residuals" else "GRADED"
    return g


# ---------------------------------------------------------------- download
def http_get(url, timeout=900):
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
        models["EA_per_ccd"] = run_model(obs, "EA")
        models["EA_per_ccd"]["model"] = "EA on single-CCD observations (sensitivity)"
    except Exception as e:  # noqa: BLE001
        models["EA_per_ccd"] = {"status": "FAILED", "error": str(e)[:300]}
    out["models"] = models
    out["grading"] = grade(models["EA"])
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
           "ephemerides": EPHEMERIDES, "fgs": FGS, "fgs_mutual_deg": FGS_MUTUAL_DEG, "m_star": M_STAR,
           "plx_gate_mas": [PLX_DR3, PLX_TOL], "plx_scale_mas": PLX_DR4, "dr4_two_body_d_known_before": DR4_TWO_BODY_D,
           "a0_fgs_mas": {p: a0_from_mass(p, FGS[p]["mass_mj"]) for p in FGS},
           "a0_edge_on_min_mass_mas": {p: a0_from_mass(p, FGS[p]["msini_mj"]) for p in FGS}}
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
    with open(os.path.join(a.out_dir, "upsand_ea_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    g = res.get("grading") or {}
    print(json.dumps({"status": res.get("status"), "headline": g.get("headline"), "planets": g.get("planets"),
                      "mutual": g.get("mutual")}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
