# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grading rules for the Gaia DR4 brown-dwarf-yield test
(AMENDMENT-2026-11-30-brown-dwarfs.md, v0.2.0, frozen 2026-11-30 before Gaia DR4).

Pure functions, standard library only. job_bd.py fetches the DR4 rows; everything that turns rows into grades
lives here so that it can be tested before the data exist.
Made with AI agents working in MV2's name.
"""
import math

MJ_MSUN = 9.547919e-4          # Jupiter mass in solar masses (IAU nominal GM ratio)
MEARTH_PER_MJ = 317.8284
P_MAX_DAYS = 1826.25           # 5 years: both forecasts stop at P < 5 yr

# Holl, Perryman, Lindegren, Segransan & Raimbault 2022 (A&A 661, A151; arXiv:2109.02647): companions of
# 10-80 M_J, 1 d < P < 5 yr, FGK main-sequence and subgiant hosts (F0V-K9V) with G < 17.5; 5-yr mission,
# delta chi2 > 50: 28,000-42,000 astrometric detections, "+-50% uncertainty".
HOLL = {"m2_min_mj": 10.0, "m2_max_mj": 80.0, "m1_min": 0.6, "m1_max": 1.6, "p_min": 1.0, "p_max": P_MAX_DAYS,
        "g_max": 17.5, "lo": 28000, "hi": 42000, "rel_unc": 0.5}

# Wallace & Casey 2026 (arXiv:2601.03539, accepted by PASA): 13-80 M_J, P < 5 yr, Gaia DR3 stars with
# parallax > 5 mas, FLAME mass 0.5-1.5 M_sun, main sequence (110,749 stars). Detectable in DR4 (RUWE > 1.25):
# 134 under the Grether & Lineweaver 2006 desert distribution (0.5% brown-dwarf fraction), 1327 under their own
# DR3-derived distribution. Main sequence is approximated by absolute magnitude M_G >= 2.0 (our frozen proxy).
WC = {"m2_min_mj": 13.0, "m2_max_mj": 80.0, "m1_min": 0.5, "m1_max": 1.5, "p_max": P_MAX_DAYS,
      "plx_min": 5.0, "abs_g_min": 2.0, "desert": 134, "wc": 1327}

# Marcussen et al. 2026 (arXiv:2609.08590): radial-velocity follow-up of 20 Gaia DR3 astrometric substellar
# candidates found 6 brown dwarfs and 13 near-twin impostor binaries. Purity used for the one-sided test: 6/20.
PURITY = 0.30


def num(v):
    """A finite float, or None for empty / non-numeric / NaN / inf."""
    if v is None:
        return None
    try:
        x = float(str(v).strip())
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def mass_unit(values):
    """Unit of a mass column from the median of its positive values: <= 0.1 -> solar masses (as nss_masses m2 in
    DR3), <= 100 -> Jupiter masses, else Earth masses. Returns (unit, factor that converts the column to M_J)."""
    v = sorted(x for x in values if x is not None and x > 0)
    if not v:
        return None, None
    med = v[len(v) // 2] if len(v) % 2 else 0.5 * (v[len(v) // 2 - 1] + v[len(v) // 2])
    if med <= 0.1:
        return "Msun", 1.0 / MJ_MSUN
    if med <= 100:
        return "MJup", 1.0
    return "MEarth", 1.0 / MEARTH_PER_MJ


def is_astrometric(sol_type):
    """Frozen: an astrometric orbit is a solution type containing 'orbital' or 'astrospectro' (DR3 names:
    Orbital, OrbitalAlternative[Validated], OrbitalTargetedSearch[Validated], AstroSpectroSB1)."""
    s = str(sol_type or "").strip().lower()
    return "orbital" in s or "astrospectro" in s


def abs_g(g, plx_mas):
    if g is None or plx_mas is None or plx_mas <= 0:
        return None
    return g + 5.0 * math.log10(plx_mas / 100.0)


def analyse(rows, factor):
    """rows: dicts with source_id, m1 (M_sun), m2 (column unit; factor converts to M_J), period (d),
    nss_solution_type, parallax (mas), phot_g_mean_mag. A source counts once if ANY of its rows passes."""
    holl, wc, types, n_astro = set(), set(), {}, 0
    for r in rows:
        r = {str(k).lower(): v for k, v in r.items()}
        t = str(r.get("nss_solution_type", "")).strip()
        types[t] = types.get(t, 0) + 1
        if not is_astrometric(t):
            continue
        n_astro += 1
        sid = str(r.get("source_id", "")).strip()
        m1, m2, p = num(r.get("m1")), num(r.get("m2")), num(r.get("period"))
        plx, g = num(r.get("parallax")), num(r.get("phot_g_mean_mag"))
        if not sid or m1 is None or m2 is None or p is None or factor is None:
            continue
        mj = m2 * factor
        if (HOLL["m2_min_mj"] <= mj <= HOLL["m2_max_mj"] and HOLL["m1_min"] <= m1 <= HOLL["m1_max"]
                and HOLL["p_min"] <= p <= HOLL["p_max"] and g is not None and g < HOLL["g_max"]):
            holl.add(sid)
        mg = abs_g(g, plx)
        if (WC["m2_min_mj"] <= mj <= WC["m2_max_mj"] and WC["m1_min"] <= m1 <= WC["m1_max"]
                and p < WC["p_max"] and plx is not None and plx > WC["plx_min"]
                and mg is not None and mg >= WC["abs_g_min"]):
            wc.add(sid)
    return {"rows": len(rows), "rows_astrometric": n_astro, "solution_types": types,
            "n_holl": len(holl), "n_wc": len(wc)}


def grade_holl(n):
    """Two-sided, frozen: CONSISTENT inside 28,000-42,000; WITHIN_STATED_UNCERTAINTY inside the +-50% widened
    range 14,000-63,000; else MISSED_LOW / MISSED_HIGH."""
    lo, hi, u = HOLL["lo"], HOLL["hi"], HOLL["rel_unc"]
    wlo, whi = lo * (1 - u), hi * (1 + u)
    if lo <= n <= hi:
        g = "CONSISTENT"
    elif wlo <= n <= whi:
        g = "WITHIN_STATED_UNCERTAINTY"
    elif n < wlo:
        g = "MISSED_LOW"
    else:
        g = "MISSED_HIGH"
    return {"n": n, "range": [lo, hi], "widened": [wlo, whi], "grade": g,
            "n_purity_adjusted": round(n * PURITY, 1), "body_reading": grade_holl_body(n)}


# Reported, not graded: the paper's Sect. 4.1 and Table 1 give 28,000-34,000 (+-15,000) for the same case, while
# the abstract (graded above) gives 28,000-42,000 with +-50%.
HOLL_BODY = {"lo": 28000, "hi": 34000, "pm": 15000}


def grade_holl_body(n):
    lo, hi, pm = HOLL_BODY["lo"], HOLL_BODY["hi"], HOLL_BODY["pm"]
    if lo <= n <= hi:
        g = "CONSISTENT"
    elif lo - pm <= n <= hi + pm:
        g = "WITHIN_STATED_UNCERTAINTY"
    elif n < lo - pm:
        g = "MISSED_LOW"
    else:
        g = "MISSED_HIGH"
    return {"range": [lo, hi], "widened": [lo - pm, hi + pm], "grade": g}


def threshold(mu):
    """A count exceeds a forecast mu only if it is above mu + 2 sqrt(mu) (Poisson, about 2 sigma)."""
    return mu + 2.0 * math.sqrt(mu)


def grade_wc(n):
    """One-sided, frozen. DR4 orbit solutions are taken as a subset of the companions that raise RUWE above 1.25,
    so the purity-adjusted orbit count is a lower bound on what the forecasts count. It can show that a forecast
    is too LOW, never that it is too high."""
    adj = n * PURITY
    t_d, t_w = threshold(WC["desert"]), threshold(WC["wc"])
    if adj > t_w:
        g = "EXCEEDS_BOTH"
    elif adj > t_d:
        g = "DESERT_MODEL_TOO_LOW"
    else:
        g = "NOT_DISCRIMINATING"
    return {"n": n, "purity": PURITY, "n_purity_adjusted": round(adj, 1), "threshold_desert": round(t_d, 1),
            "threshold_wc": round(t_w, 1), "grade": g}


def grade_all(an):
    if an["rows_astrometric"] == 0:
        why = "no astrometric-orbit rows in the BD mass range: schema or solution names differ from DR3"
        return {"BD-HOLL22": {"grade": "UNGRADABLE", "why": why}, "BD-WC26": {"grade": "UNGRADABLE", "why": why}}
    return {"BD-HOLL22": grade_holl(an["n_holl"]), "BD-WC26": grade_wc(an["n_wc"])}
