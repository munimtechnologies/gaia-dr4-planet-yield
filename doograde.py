# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grader for AMENDMENT-2026-11-30-doo26-outer-giants.md (gaia-dr4-planet-yield v0.4.0).

Question: Do O et al. 2026 (arXiv:2609.37160) used Hipparcos plus Gaia DR2 and DR3 (the G23H catalogue) to
propose 29 outer giant-planet / brown-dwarf companion candidates in known exoplanet systems. None of the 29 has
a Gaia DR3 non-single-star solution. Does Gaia DR4, on its own 66-month data, flag these stars as accelerating
or orbiting far more often than matched stars, and does DR4 resolve the sharpest candidate (HIP 5763)?

H1  count of candidates with a DR4 astrometric non-single-star solution vs a matched base rate (binomial).
H2  HIP 5763: mass from a DR4 astrometric orbit vs the published 7.0 (+1.6/-1.3) M_J.
H3  do the flagged candidates have larger predicted accelerations than the unflagged (Mann-Whitney, permutation)?

v0.7.0 (2026-12-01, before DR4; AMENDMENT-2026-12-01-dr4-column-names.md): is_acceleration now uses
dr4names.is_acceleration_type. DR3 types (Acceleration7, Acceleration9) count exactly as before; the DR4 draft
data model's acceleration-table type Jerk (acceleration plus its time derivative) also counts; variability-induced
movers (VIMA2, VIMA4) do not. The rule is applied the same way to the candidates and to the control stars.

Standard library only. Made with AI agents working in MV2's name.
"""
import csv
import math
import random

from dr4names import is_acceleration_type
from fenggrade import MJ_MSUN, YEAR_D, num, is_astrometric, thiele_innes_a0_inc, m2_from_a0, SIGMA_FLOOR, \
    SIGMA_DR4_DEFAULT

FOUR_PI2 = 4.0 * math.pi ** 2
KNOWN_PERIOD_TOL = 0.10        # an orbit within 10% of a known planet's period is that planet, not the candidate
N_MATCH_MIN = 20               # fewer matched candidates in DR4 -> UNGRADABLE
P_STRONG, P_SUPPORT, P_WEAK = 0.01, 0.01, 0.05
K_MOST = 15                    # a majority of the 29
CONTROL_N_MIN = 1000
# H2 (HIP 5763), frozen from Do O et al. 2026 Table 1
H2_HIP = 5763
H2_M_MED, H2_M_UP, H2_M_LO = 7.0, 1.6, 1.3
H2_A_MED, H2_A_UP, H2_A_LO = 2.5, 3.2, 0.7
H2_M1 = 0.75                   # G23H host-mass median in Table 1 (the text gives 0.72; reported as sensitivity)
H2_MIN_PERIOD_D = 200.0        # ignore orbits shorter than this (the known planet b has P = 30.0 d)
PERM_N, PERM_SEED = 20000, 20261130


def load_candidates(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def g_pred(m_mj, a_au, plx_mas):
    """Acceleration scale (mas/yr^2) a companion of m_mj at separation a_au gives its star at parallax plx_mas:
    G m / a^2 in au/yr^2 (G M_sun = 4 pi^2 au^3/yr^2), times parallax to turn au into mas. The projected,
    phase-dependent acceleration is at most this for a circular orbit."""
    return FOUR_PI2 * (m_mj * MJ_MSUN) * plx_mas / (a_au * a_au)


def predicted_orbit(m_mj, a_au, m1_msun, plx_mas):
    """Period (d) and photocentre semi-major axis (mas) for a dark companion at the posterior medians."""
    m2 = m_mj * MJ_MSUN
    p_yr = math.sqrt(a_au ** 3 / (m1_msun + m2))
    return p_yr * YEAR_D, plx_mas * a_au * m2 / (m1_msun + m2)


def is_acceleration(sol_type):
    return is_acceleration_type(sol_type)


def matches_known(period_d, known_periods):
    return any(abs(period_d - kp) <= KNOWN_PERIOD_TOL * kp for kp in known_periods or [])


def is_flagged(accel_rows, orbit_rows, known_periods=()):
    """Frozen H1 rule: a candidate is flagged if DR4 gives it any acceleration solution, or any astrometric orbit
    (solution type containing 'orbital' or 'astrospectro') whose period does not match a known planet within
    10%. Returns (flagged, reasons)."""
    reasons = []
    for r in accel_rows or []:
        if is_acceleration(r.get("nss_solution_type")):
            reasons.append("acceleration:" + str(r.get("nss_solution_type")))
    for r in orbit_rows or []:
        if not is_astrometric(r.get("nss_solution_type")):
            continue
        p = num(r.get("period"))
        if p is not None and matches_known(p, known_periods):
            reasons.append("excluded_known_planet_orbit:%.1f" % p)
            continue
        reasons.append("orbit:%s" % (r.get("nss_solution_type")))
    return any(not x.startswith("excluded") for x in reasons), reasons


def binom_sf(k, n, r):
    """P(X >= k) for X ~ Binomial(n, r)."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    return min(1.0, sum(math.comb(n, j) * r ** j * (1.0 - r) ** (n - j) for j in range(k, n + 1)))


def grade_h1(k, n, n_ctrl_flag, n_ctrl):
    out = {"k_flagged": k, "n_matched": n, "control_flagged": n_ctrl_flag, "control_n": n_ctrl}
    if n < N_MATCH_MIN or n_ctrl < CONTROL_N_MIN:
        out["grade"] = "UNGRADABLE"
        return out
    r = n_ctrl_flag / n_ctrl
    p = binom_sf(k, n, r)
    out.update({"base_rate": round(r, 5), "expected_k": round(n * r, 3), "p_one_sided": p})
    if p < P_STRONG and k >= K_MOST:
        out["grade"] = "DR4_CONFIRMS_MOST"
    elif p < P_SUPPORT:
        out["grade"] = "DR4_SUPPORTS_CANDIDATES"
    elif p < P_WEAK:
        out["grade"] = "DR4_WEAK_SUPPORT"
    else:
        out["grade"] = "DR4_DOES_NOT_SUPPORT"
    return out


def grade_h2(orbit_rows, accel_rows, m1_msun=H2_M1):
    """HIP 5763. Uses the astrometric orbit (P >= 200 d) closest to the predicted period."""
    p_pred, a0_pred = predicted_orbit(H2_M_MED, H2_A_MED, m1_msun, 31.23692789096664)
    out = {"predicted_period_d": round(p_pred, 1), "predicted_a0_mas": round(a0_pred, 4), "m1_msun": m1_msun}
    best = None
    for r in orbit_rows or []:
        p = num(r.get("period"))
        if not is_astrometric(r.get("nss_solution_type")) or p is None or p < H2_MIN_PERIOD_D:
            continue
        if best is None or abs(p - p_pred) < abs(num(best.get("period")) - p_pred):
            best = r
    if best is None:
        flagged = any(is_acceleration(r.get("nss_solution_type")) for r in accel_rows or [])
        out["grade"] = "ACCELERATION_ONLY" if flagged else "NOT_FLAGGED"
        return out
    ti = [num(best.get(k + "_thiele_innes")) for k in ("a", "b", "f", "g")]
    plx, per = num(best.get("parallax")), num(best.get("period"))
    if any(x is None for x in ti) or plx is None:
        out["grade"] = "ORBIT_WITHOUT_THIELE_INNES"
        return out
    a0, inc = thiele_innes_a0_inc(*ti)
    m2 = m2_from_a0(a0, plx, per, m1_msun)
    if m2 is None:
        out["grade"] = "ORBIT_WITHOUT_THIELE_INNES"
        return out
    m2_mj = m2 / MJ_MSUN
    errs = [num(best.get(k + "_thiele_innes_error")) for k in ("a", "b", "f", "g")]
    s_plx = num(best.get("parallax_error"))
    if all(e is not None for e in errs) and a0 > 0:
        s_d = math.sqrt(math.sqrt(sum(e * e for e in errs) / 4.0) ** 2 / a0 ** 2 + ((s_plx / plx) ** 2 if s_plx else 0.0))
    else:
        s_d = SIGMA_DR4_DEFAULT
    s_post = ((H2_M_UP + H2_M_LO) / 2.0) / H2_M_MED
    s = max(SIGMA_FLOOR, math.sqrt(s_post ** 2 + s_d ** 2))
    lnr = math.log(m2_mj / H2_M_MED)
    a_rel = (m1_msun + m2) ** (1.0 / 3.0) * (per / YEAR_D) ** (2.0 / 3.0)
    out.update({"period_dr4_d": per, "solution_type": best.get("nss_solution_type"), "a0_dr4_mas": round(a0, 5),
                "inc_dr4_deg": round(inc, 2), "m2_dr4_mj": round(m2_mj, 3), "sigma_ln": round(s, 4),
                "z": round(lnr / s, 3), "a_rel_au": round(a_rel, 3),
                "a_inside_68pct": (H2_A_MED - H2_A_LO) <= a_rel <= (H2_A_MED + H2_A_UP)})
    z = abs(lnr) / s
    out["grade"] = "CONSISTENT" if z <= 2.0 else ("TENSION" if z <= 3.0 else "INCONSISTENT")
    return out


def mann_whitney_u(x, y):
    """U = number of (xi, yj) pairs with xi > yj, ties counted 1/2."""
    u = 0.0
    for a in x:
        for b in y:
            u += 1.0 if a > b else (0.5 if a == b else 0.0)
    return u


def grade_h3(g_flagged, g_unflagged, n_perm=PERM_N, seed=PERM_SEED):
    k, m = len(g_flagged), len(g_unflagged)
    out = {"n_flagged": k, "n_unflagged": m}
    if k < 3 or m < 3:
        out["grade"] = "NOT_TESTABLE"
        return out
    u_obs = mann_whitney_u(g_flagged, g_unflagged)
    pool = list(g_flagged) + list(g_unflagged)
    rng = random.Random(seed)
    ge = 0
    for _ in range(n_perm):
        rng.shuffle(pool)
        if mann_whitney_u(pool[:k], pool[k:]) >= u_obs:
            ge += 1
    p = (1 + ge) / (1 + n_perm)
    out.update({"u": u_obs, "auc": round(u_obs / (k * m), 4), "p_one_sided": round(p, 5)})
    out["grade"] = "STRENGTH_TRACKS" if p < 0.05 else "STRENGTH_DOES_NOT_TRACK"
    return out


def candidate_table(cands):
    """Per-candidate predictions (reported with the grade)."""
    rows = []
    for c in cands:
        m, a, plx, m1 = num(c["m_med_mj"]), num(c["a_med_au"]), num(c["parallax_dr3_mas"]), num(c["host_mass_msun"])
        p_d, a0 = predicted_orbit(m, a, m1, plx)
        rows.append({"system": c["system"], "hip": int(c["hip"]), "g_pred_mas_yr2": round(g_pred(m, a, plx), 5),
                     "period_pred_yr": round(p_d / YEAR_D, 2), "a0_pred_mas": round(a0, 4)})
    return rows
