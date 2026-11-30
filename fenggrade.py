# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grader for AMENDMENT-2026-11-30-feng22-masses.md (gaia-dr4-planet-yield v0.3.0).

Question: do the true masses that Feng et al. 2022 (ApJS 262, 21; arXiv:2208.12720) derived for 44 companions
with 1000-2200 d periods, from radial velocities plus the Hipparcos-Gaia astrometric difference, agree with the
first direct Gaia orbits of the same stars in Gaia DR4?

Primary estimator (frozen): DR4 astrometric orbit -> photocentre semi-major axis a0 from the Thiele-Innes elements
-> companion mass from a0, the DR4 parallax and period, and the host mass implied by Feng's own a and P
(Kepler: m1 = a^3 / P^2 - m_c). The DR4 mass therefore differs from Feng's only through the orbit itself.
The companion is taken as dark (no light from the companion), which holds for the planets and brown dwarfs; for
the few stellar companions the photocentre orbit is smaller than the star's, so their DR4 mass is a LOWER bound
(reported per row).
Secondary (reported): the m2 that DR4's own nss_masses table gives.

Standard library only. Made with AI agents working in MV2's name.
"""
import math

MJ_MSUN = 9.547919e-4          # Jupiter mass in solar masses (IAU nominal GM ratio)
YEAR_D = 365.25
P_MIN_D, P_MAX_D = 1000.0, 2200.0
PERIOD_REL_TOL = 0.20          # the DR4 orbit is the same companion if |P4 - PF| <= max(0.2 PF, 3 sigma_P4)
SIGMA_FLOOR = 0.10             # floor on the combined log-mass uncertainty (host-mass and model systematics)
SIGMA_DR4_DEFAULT = 0.10       # used when DR4 gives no uncertainty
N_MIN = 5                      # fewer graded companions -> TOO_FEW_TO_GRADE
HOLD, MIXED = 0.80, 0.50       # share consistent: >= 0.80 HOLD, >= 0.50 MIXED, else FAIL
FACE_ON_DEG = 10.0             # Feng inclination within 10 deg of face-on (i < 10 or i > 170)
UNINFORMATIVE_RATIO = 10.0     # nss_masses bounds with upper/lower > 10 are not informative (secondary only)


def num(v):
    """A finite float, or None for empty / non-numeric / NaN / inf."""
    if v is None:
        return None
    try:
        x = float(str(v).strip())
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def is_astrometric(sol_type):
    """Frozen (same rule as bdgrade): a solution type containing 'orbital' or 'astrospectro'."""
    s = str(sol_type or "").strip().lower()
    return "orbital" in s or "astrospectro" in s


def feng_host_mass(a_au, per_d, mc_mj):
    """Host mass (M_sun) implied by Feng's own semi-major axis and period: a^3 / P^2 - m_c."""
    p = per_d / YEAR_D
    return a_au ** 3 / p ** 2 - mc_mj * MJ_MSUN


def thiele_innes_a0_inc(A, B, F, G):
    """Photocentre semi-major axis a0 (same unit as A..G) and inclination (deg, 0-180) from Thiele-Innes
    elements (Binnendijk 1960; Halbwachs et al. 2023, Gaia DR3 NSS paper, appendix)."""
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0sq = u + math.sqrt(max(u * u - v * v, 0.0))
    a0 = math.sqrt(a0sq)
    c = max(-1.0, min(1.0, v / a0sq)) if a0sq > 0 else 0.0
    return a0, math.degrees(math.acos(c))


def m2_from_a0(a0_mas, plx_mas, per_d, m1_msun, iters=60):
    """Dark-companion mass (M_sun) from photocentre a0 (mas), parallax (mas), period (d) and host mass (M_sun):
    a0/plx = a_rel * m2/(m1+m2), a_rel^3 = (m1+m2) P^2 (au, yr, M_sun). Solved by fixed-point iteration."""
    if not (a0_mas and plx_mas and per_d and m1_msun) or a0_mas <= 0 or plx_mas <= 0 or m1_msun <= 0:
        return None
    a_star = a0_mas / plx_mas
    p = per_d / YEAR_D
    m2 = 0.0
    for _ in range(iters):
        mt = m1_msun + m2
        a_rel = mt ** (1.0 / 3.0) * p ** (2.0 / 3.0)
        f = a_star / a_rel
        if f >= 1.0:
            return None
        m2_new = f * m1_msun / (1.0 - f)
        if abs(m2_new - m2) < 1e-12:
            m2 = m2_new
            break
        m2 = m2_new
    return m2


def predicted_a0(plx_mas, a_au, mc_mj, m1_msun):
    """Photocentre semi-major axis (mas) that Feng's orbit predicts for a dark companion."""
    if plx_mas is None or plx_mas <= 0:
        return None
    m2 = mc_mj * MJ_MSUN
    return plx_mas * a_au * m2 / (m1_msun + m2)


def feng_sigma(mc, e_mc, E_mc):
    """Log-mass uncertainty from Feng's 16/84% quantiles."""
    lo, hi = num(e_mc) or 0.0, num(E_mc) or 0.0
    return ((lo + hi) / 2.0) / mc if mc > 0 else None


def same_companion(per_f, per_4, sig_4):
    tol = max(PERIOD_REL_TOL * per_f, 3.0 * (sig_4 or 0.0))
    return abs(per_4 - per_f) <= tol


def pick_orbit(rows, per_f):
    """Astrometric DR4 rows (any number per source); the one whose period is closest to Feng's."""
    best = None
    for r in rows:
        if not is_astrometric(r.get("nss_solution_type")):
            continue
        p = num(r.get("period"))
        if p is None:
            continue
        if best is None or abs(p - per_f) < abs(num(best.get("period")) - per_f):
            best = r
    return best


def grade_one(comp, orbit_rows, mass_rows, factor_m2_to_mj):
    """comp: dict from feng22_sample.csv. orbit_rows / mass_rows: DR4 rows for the host's DR4 source_id(s).
    Returns a per-companion record with 'status' in GRADED / NO_ORBIT / OTHER_PERIOD / NO_THIELE_INNES."""
    mc = num(comp["mc_mj"])
    per_f = num(comp["per_d"])
    a_au = num(comp["a_au"])
    m1 = feng_host_mass(a_au, per_f, mc)
    rec = {"companion": comp["companion"], "hip": comp["hip"], "per_d_feng": per_f, "mc_feng_mj": mc,
           "inc_feng_deg": num(comp.get("inc_deg")), "m1_feng_implied_msun": round(m1, 4)}
    sig_f = feng_sigma(mc, comp.get("e_mc"), comp.get("E_mc"))
    rec["sigma_ln_feng"] = round(sig_f, 4) if sig_f is not None else None
    # secondary: DR4 nss_masses m2 (reported only)
    rec["nss_masses"] = secondary_mass(mass_rows, factor_m2_to_mj)
    o = pick_orbit(orbit_rows, per_f)
    if o is None:
        rec["status"] = "NO_ORBIT"
        return rec
    per_4 = num(o.get("period"))
    rec["per_d_dr4"], rec["solution_type"] = per_4, o.get("nss_solution_type")
    if not same_companion(per_f, per_4, num(o.get("period_error"))):
        rec["status"] = "OTHER_PERIOD"
        return rec
    ti = [num(o.get(k + "_thiele_innes")) for k in ("a", "b", "f", "g")]
    plx = num(o.get("parallax"))
    if any(x is None for x in ti) or plx is None:
        rec["status"] = "NO_THIELE_INNES"
        return rec
    a0, inc = thiele_innes_a0_inc(*ti)
    m2 = m2_from_a0(a0, plx, per_4, m1)
    if m2 is None:
        rec["status"] = "NO_THIELE_INNES"
        return rec
    m2_mj = m2 / MJ_MSUN
    errs = [num(o.get(k + "_thiele_innes_error")) for k in ("a", "b", "f", "g")]
    s_plx = num(o.get("parallax_error"))
    if all(e is not None for e in errs) and a0 > 0:
        s_a0 = math.sqrt(sum(e * e for e in errs) / 4.0) / a0
        s_d = math.sqrt(s_a0 ** 2 + ((s_plx / plx) ** 2 if s_plx else 0.0))
    else:
        s_d = SIGMA_DR4_DEFAULT
    s = max(SIGMA_FLOOR, math.sqrt((sig_f or 0.0) ** 2 + s_d ** 2))
    lnr = math.log(m2_mj / mc)
    rec.update({"a0_dr4_mas": round(a0, 5), "inc_dr4_deg": round(inc, 2), "parallax_dr4_mas": plx,
                "m2_dr4_mj": round(m2_mj, 3), "sigma_ln_dr4": round(s_d, 4), "sigma_ln_combined": round(s, 4),
                "ln_ratio_dr4_over_feng": round(lnr, 4), "z": round(lnr / s, 3),
                "predicted_a0_feng_mas": round(predicted_a0(plx, a_au, mc, m1), 5),
                "consistent": abs(lnr) <= 3.0 * s, "status": "GRADED"})
    return rec


def secondary_mass(mass_rows, factor):
    """DR4 nss_masses m2 in M_J with bounds, if present and informative (reported only)."""
    for r in mass_rows or []:
        m2 = num(r.get("m2"))
        lo, hi = num(r.get("m2_lower")), num(r.get("m2_upper"))
        if factor is None:
            return {"note": "unit unknown"}
        out = {"m2_mj": m2 * factor if m2 is not None else None,
               "m2_lower_mj": lo * factor if lo is not None else None,
               "m2_upper_mj": hi * factor if hi is not None else None}
        out["informative"] = bool(lo and hi and lo > 0 and hi / lo <= UNINFORMATIVE_RATIO) or (
            m2 is not None and lo is None and hi is None)
        return out
    return None


def face_on(inc):
    return inc is not None and (inc < FACE_ON_DEG or inc > 180.0 - FACE_ON_DEG)


def grade_all(records):
    """Frozen grade over all GRADED records."""
    g = [r for r in records if r.get("status") == "GRADED"]
    n = len(g)
    n_ok = sum(1 for r in g if r["consistent"])
    bad = [r for r in g if not r["consistent"]]
    n_low = sum(1 for r in bad if r["ln_ratio_dr4_over_feng"] > 0)    # Feng lighter than DR4
    n_high = len(bad) - n_low
    out = {"n_graded": n, "n_consistent": n_ok, "n_inconsistent_feng_too_low": n_low,
           "n_inconsistent_feng_too_high": n_high,
           "status_counts": {}}
    for r in records:
        out["status_counts"][r.get("status")] = out["status_counts"].get(r.get("status"), 0) + 1
    lnrs = sorted(r["ln_ratio_dr4_over_feng"] for r in g)
    out["median_ln_ratio"] = (lnrs[n // 2] if n % 2 else (lnrs[n // 2 - 1] + lnrs[n // 2]) / 2.0) if n else None
    if n < N_MIN:
        out["grade"] = "TOO_FEW_TO_GRADE"
    else:
        share = n_ok / n
        out["share_consistent"] = round(share, 4)
        out["grade"] = "FENG22_MASSES_HOLD" if share >= HOLD else (
            "FENG22_MASSES_MIXED" if share >= MIXED else "FENG22_MASSES_FAIL")
    if len(bad) >= 3 and n_low >= 0.75 * len(bad):
        out["direction"] = "FENG_TOO_LOW"
    elif len(bad) >= 3 and n_high >= 0.75 * len(bad):
        out["direction"] = "FENG_TOO_HIGH"
    else:
        out["direction"] = "NO_DIRECTION"
    fo = [r for r in g if face_on(r.get("inc_feng_deg"))]
    out["face_on_subset"] = [{"companion": r["companion"], "inc_feng_deg": r["inc_feng_deg"],
                              "inc_dr4_deg": r["inc_dr4_deg"], "m2_dr4_mj": r["m2_dr4_mj"],
                              "mc_feng_mj": r["mc_feng_mj"], "consistent": r["consistent"]} for r in fo]
    return out
