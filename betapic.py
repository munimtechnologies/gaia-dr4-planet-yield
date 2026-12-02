# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""beta Pictoris c in Gaia DR4 (standard library only).

Why it exists (written 2026-12-02, the day Gaia DR4 opened): beta Pic c is the only directly imaged planet whose
period (about 3.3 years) is shorter than Gaia's DR4 baseline (66 months). Wallace & Casey (2024, MNRAS 536, 2485;
arXiv:2411.06705) used it as their test case and wrote that DR4 epoch astrometry should let its orbit be constrained
from astrometry alone, while warning that the star (G = 3.8, a pulsating A star) is bright and active. DR4's
supplementary bright-source table gives beta Pic one astrometric orbit (OrbitalAlternative). This module:

  * re-derives the Campbell elements from DR4's Thiele-Innes elements (a check on the row as read);
  * picks DR4's (omega, Omega) branch with the star's argument of periastron from the GRAVITY orbit of c;
  * compares every element of the DR4 orbit with the GRAVITY + radial-velocity orbit of c (Lacour et al. 2021,
    A&A 654, L2, Table 2 column 4), including the time of periastron propagated over two orbits;
  * converts the photocentre orbit to a mass for planet c, from DR4 alone (period + stellar mass) and with
    GRAVITY's semi-major axis, and reproduces the mass DR4's own nss_masses_supp table lists for the star;
  * estimates how much planet b (period ~24 yr, near conjunction mid-DR4) could leak into the fit.

Not pre-registered: the DR4 row was read before this code was written. Made with AI agents working in MV2's name.
"""
import csv
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, "results", "betapic-dr4-2026-12-02")
MSUN_PER_MJUP = 1047.57
DAYS_PER_YEAR = 365.25
DR4_EPOCH_JD = 2457936.875          # J2017.5, reference epoch of DR4 t_periastron
DR4_HALF_BASELINE_YR = 2.75         # DR4 spans ~66 months (mid-2014 to early 2020)

# Lacour et al. 2021 (A&A 654, L2), Table 2, column (4): RV + b and c astrometry (orbitize!, planet's omega).
LIT_C = {"P": 1221.0, "P_err": 15.0, "a_au": 2.68, "a_err": 0.02, "e": 0.32, "e_err": 0.02,
         "i": 88.95, "i_err": 0.10, "Omega": 31.06, "Omega_err": 0.04, "omega_planet": 66.0, "omega_err": 1.8,
         "tau": 0.724, "tau_err": 0.006, "tau_ref_mjd": 59000.0, "mass_mj": 8.89, "mass_err_mj": 0.75}
LIT_B = {"a_au": 9.93, "mass_mj": 11.90}
MSTAR, MSTAR_ERR = 1.75, 0.025      # Lacour et al. 2021 column (4)


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return v


def read_csv_row(name):
    with open(os.path.join(RESULTS_DIR, name), newline="") as f:
        row = next(csv.DictReader(f))
    keep = ("source_id", "solution_id", "name", "table", "solution_type", "read_utc", "m1_ref",
            "combination_method", "flag")
    return {k: (v if k in keep else _num(v)) for k, v in row.items()}


def campbell_from_thiele_innes(A, B, F, G):
    """(a0, i_deg, omega_plus_Omega_deg mod 360, omega_minus_Omega_deg mod 360) from Thiele-Innes A, B, F, G."""
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt((u + v) * (u - v)))
    inc = math.degrees(math.acos(v / (a0 * a0)))
    wpO = math.degrees(math.atan2(B - F, A + G)) % 360.0
    wmO = math.degrees(math.atan2(-B - F, A - G)) % 360.0
    return a0, inc, wpO, wmO


def angdiff(a, b):
    """Signed a - b folded to (-180, 180]."""
    d = (a - b) % 360.0
    return d - 360.0 if d > 180.0 else d


def pick_branch(omega_deg, Omega_deg, omega_star_deg):
    """Astrometry leaves (omega, Omega) and (omega + 180, Omega + 180) equal; the star's argument of periastron
    from the planet's resolved orbit + radial velocities picks one."""
    cands = [(omega_deg % 360.0, Omega_deg % 360.0), ((omega_deg + 180.0) % 360.0, (Omega_deg + 180.0) % 360.0)]
    return min(cands, key=lambda c: abs(angdiff(c[0], omega_star_deg)))


def mass_dr4_only_mj(a0_mas, plx_mas, period_days, mstar):
    """Dark companion: a0/plx = a_rel m/(M+m), a_rel^3 = (M+m) P^2 (au, yr, Msun)."""
    x = a0_mas / plx_mas
    q = x / (period_days / DAYS_PER_YEAR) ** (2.0 / 3.0)
    m = q * mstar ** (2.0 / 3.0)
    for _ in range(100):
        m = q * (mstar + m) ** (2.0 / 3.0)
    return m * MSUN_PER_MJUP


def mass_with_arel_mj(a0_mas, plx_mas, a_rel_au, mstar):
    """Dark companion with the relative semi-major axis fixed: m/(M+m) = a0 / (plx a_rel)."""
    q = a0_mas / (plx_mas * a_rel_au)
    return mstar * q / (1.0 - q) * MSUN_PER_MJUP


def a0_predicted_mas(mass_mj, plx_mas, a_rel_au, mstar):
    m = mass_mj / MSUN_PER_MJUP
    return plx_mas * a_rel_au * m / (mstar + m)


def planet_b_cubic_leak_mas(plx_mas):
    """Order-of-magnitude size of planet b's reflex motion left after a linear fit over the DR4 window, if b was
    at conjunction mid-window (sky acceleration ~0; Hill-sphere transit 2017-2018): x = a sin(n t) ~ a (n t -
    (n t)^3 / 6); the cubic term after removing a line over [-h, h] peaks at 0.4 h^3."""
    m = LIT_B["mass_mj"] / MSUN_PER_MJUP
    a0_b = plx_mas * LIT_B["a_au"] * m / (MSTAR + m)
    p_b_yr = math.sqrt(LIT_B["a_au"] ** 3 / (MSTAR + m))
    nh = 2.0 * math.pi * DR4_HALF_BASELINE_YR / p_b_yr
    return a0_b, p_b_yr, a0_b * 0.4 * nh ** 3 / 6.0


def analyse():
    r = read_csv_row("dr4_rows.csv")
    mrow = read_csv_row("dr4_masses_row.csv")
    a0, inc, wpO, wmO = campbell_from_thiele_innes(r["a_thiele_innes"], r["b_thiele_innes"],
                                                   r["f_thiele_innes"], r["g_thiele_innes"])
    omega_star_lit = (LIT_C["omega_planet"] + 180.0) % 360.0
    w, O = pick_branch(r["arg_periastron"], r["pos_ascending_node"], omega_star_lit)
    L = LIT_C
    z = {
        "period": (r["period"] - L["P"]) / math.hypot(r["period_error"], L["P_err"]),
        "eccentricity": (r["eccentricity"] - L["e"]) / math.hypot(r["eccentricity_error"], L["e_err"]),
        "inclination": (r["inclination"] - L["i"]) / math.hypot(r["inclination_error"], L["i_err"]),
        "Omega": angdiff(O, L["Omega"]) / math.hypot(r["pos_ascending_node_error"], L["Omega_err"]),
        "omega": angdiff(w, omega_star_lit) / math.hypot(r["arg_periastron_error"], L["omega_err"]),
    }
    # time of periastron: GRAVITY epoch propagated back to the DR4 one by whole orbits of the GRAVITY period
    tp_lit_jd = 2400000.5 + L["tau_ref_mjd"] + L["tau"] * L["P"]
    tp_dr4_jd = DR4_EPOCH_JD + r["t_periastron"]
    n_orb = round((tp_lit_jd - tp_dr4_jd) / L["P"])
    tp_resid = (tp_lit_jd - tp_dr4_jd) - n_orb * L["P"]
    tp_lit_sig = math.hypot(L["tau_err"] * L["P"], n_orb * L["P_err"])
    z["t_periastron"] = tp_resid / math.hypot(r["t_periastron_error"], tp_lit_sig)
    # photocentre size and mass
    a0_pred = a0_predicted_mas(L["mass_mj"], r["parallax"], L["a_au"], MSTAR)
    rel_a0 = r["semi_major_axis_error"] / r["semi_major_axis"]
    rel_mlit = L["mass_err_mj"] / L["mass_mj"]
    z["a0"] = (r["semi_major_axis"] - a0_pred) / math.hypot(r["semi_major_axis_error"], a0_pred * rel_mlit)
    m_dr4 = mass_dr4_only_mj(r["semi_major_axis"], r["parallax"], r["period"], MSTAR)
    m_dr4_err = m_dr4 * math.sqrt(rel_a0 ** 2 + (2.0 / 3.0 * r["period_error"] / r["period"]) ** 2
                                  + (2.0 / 3.0 * MSTAR_ERR / MSTAR) ** 2)
    m_arel = mass_with_arel_mj(r["semi_major_axis"], r["parallax"], L["a_au"], MSTAR)
    m_arel_err = m_arel * math.sqrt(rel_a0 ** 2 + (L["a_err"] / L["a_au"]) ** 2 + (MSTAR_ERR / MSTAR) ** 2)
    m_dr4_at_dpac_m1 = mass_dr4_only_mj(r["semi_major_axis"], r["parallax"], r["period"], mrow["m1"])
    a0_b, p_b, leak = planet_b_cubic_leak_mas(r["parallax"])
    return {
        "dr4_solution": r["solution_type"],
        "ti_check": {"a0": a0, "inclination": inc, "omega_plus_Omega": wpO, "omega_minus_Omega": wmO},
        "branch": {"omega_star": w, "Omega": O, "omega_star_lit": omega_star_lit},
        "z": z,
        "max_abs_z": max(abs(v) for v in z.values()),
        "chi2_sum_z2": sum(v * v for v in z.values()),
        "n_compared": len(z),
        "t_periastron": {"lit_jd": tp_lit_jd, "dr4_jd": tp_dr4_jd, "orbits_between": n_orb,
                         "residual_days": tp_resid, "lit_sigma_days": tp_lit_sig},
        "a0_predicted_from_gravity_mas": a0_pred,
        "a0_ratio_dr4_to_gravity": r["semi_major_axis"] / a0_pred,
        "a0_ratio_err": r["semi_major_axis"] / a0_pred * math.hypot(rel_a0, rel_mlit),
        "mass_c_dr4_only_mj": m_dr4, "mass_c_dr4_only_err_mj": m_dr4_err,
        "mass_c_with_gravity_a_mj": m_arel, "mass_c_with_gravity_a_err_mj": m_arel_err,
        "z_mass_dr4_only_vs_lit": (m_dr4 - L["mass_mj"]) / math.hypot(m_dr4_err, L["mass_err_mj"]),
        "mass_dr4_only_at_dpac_m1_mj": m_dr4_at_dpac_m1,
        "dpac_nss_masses_supp_m2_mj": mrow["m2"] * MSUN_PER_MJUP,
        "dpac_m2_range_mj": [mrow["m2_lower"] * MSUN_PER_MJUP, mrow["m2_upper"] * MSUN_PER_MJUP],
        "planet_b": {"a0_mas": a0_b, "period_yr": p_b, "cubic_leak_mas": leak},
    }


if __name__ == "__main__":
    print(json.dumps(analyse(), indent=1, sort_keys=True))
