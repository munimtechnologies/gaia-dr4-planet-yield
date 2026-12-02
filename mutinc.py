# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""14 Her b from Gaia DR4, and the b-c mutual inclination (standard library only).

Why it exists (written 2026-12-02, the day Gaia DR4 opened): the 2025 JWST orbit of 14 Her c (Bardalez Gagliuffi
et al. 2025, ApJL 988, L18; orbitize!) left the b-c mutual inclination in two modes, about 32 deg if planet b's
inclination is above 90 deg and about 145 deg if it is below, and Lu et al. 2026 (arXiv:2605.30177, accepted ApJ)
wrote that Gaia DR4 "will be decisive in resolving this degeneracy". DR4 gives 14 Her an astrometric orbit at planet
b's period. This module:

  * re-derives the Campbell elements from DR4's Thiele-Innes elements (a check on the row as read);
  * converts the photocentre orbit to a true mass for a dark companion, and to the radial-velocity semi-amplitude it
    implies, to compare with the published radial velocities;
  * picks DR4's (omega, Omega) branch with the radial-velocity argument of periastron of the star;
  * computes the mutual inclination with planet c's orbit, from the angular-momentum unit vectors
    L = (sin(Omega) sin(i), -cos(Omega) sin(i), cos(i)) (the formula of Bardalez Gagliuffi et al. 2021), and
    reproduces both published JWST modes from their own table first.

Not pre-registered: the DR4 row was read before this code was written. Made with AI agents working in MV2's name.
"""
import csv
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(HERE, "results", "14her-dr4-2026-12-02")
AU_PER_DAY_KMS = 149597870.7 / 86400.0      # 1 au/day in km/s
MSUN_PER_MJUP = 1047.57                      # solar mass / Jupiter mass
DAYS_PER_YEAR = 365.25


def read_rows(path=None):
    """DR4 rows for 14 Her (nss_two_body_orbit), as dicts of floats where possible, keyed by solution_type."""
    path = path or os.path.join(RESULTS_DIR, "dr4_rows.csv")
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            d = {}
            for k, v in r.items():
                if k in ("source_id", "solution_id", "name", "solution_type", "read_utc"):
                    d[k] = v                    # 19-digit ids lose digits as floats
                    continue
                try:
                    d[k] = float(v)
                except (TypeError, ValueError):
                    d[k] = v
            out[r["solution_type"]] = d
    return out


def campbell_from_thiele_innes(A, B, F, G):
    """(a0, i_deg, omega_plus_Omega_deg mod 360, omega_minus_Omega_deg mod 360) from Thiele-Innes A, B, F, G."""
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt((u + v) * (u - v)))
    inc = math.degrees(math.acos(v / (a0 * a0)))
    wpO = math.degrees(math.atan2(B - F, A + G)) % 360.0
    wmO = math.degrees(math.atan2(-B - F, A - G)) % 360.0
    return a0, inc, wpO, wmO


def true_mass_mj(a0_mas, plx_mas, period_days, mstar_msun):
    """Companion mass (Jupiter masses) for a dark companion: a0/plx = a_rel * m / (M + m), a_rel^3 = (M + m) P^2."""
    x = a0_mas / plx_mas
    p_yr = period_days / DAYS_PER_YEAR
    q = x / p_yr ** (2.0 / 3.0)                 # = m / (M + m)^(2/3)
    m = q * mstar_msun ** (2.0 / 3.0)
    for _ in range(100):
        m = q * (mstar_msun + m) ** (2.0 / 3.0)
    return m * MSUN_PER_MJUP


def mass_rel_error(a0, sa0, P, sP, M, sM):
    """First-order relative error of the mass: a0, (2/3) P, (2/3) M in quadrature (m << M)."""
    return math.sqrt((sa0 / a0) ** 2 + (2.0 / 3.0 * sP / P) ** 2 + (2.0 / 3.0 * sM / M) ** 2)


def k_from_astrometry_ms(a0_mas, plx_mas, inc_deg, period_days, ecc):
    """Radial-velocity semi-amplitude (m/s) of the star implied by the photocentre orbit (dark companion)."""
    x_au = a0_mas / plx_mas
    k_kms = (2.0 * math.pi * x_au * math.sin(math.radians(inc_deg))
             / (period_days * math.sqrt(1.0 - ecc * ecc)) * AU_PER_DAY_KMS)
    return k_kms * 1000.0


def angdiff(a, b):
    """Signed a - b folded to (-180, 180]."""
    d = (a - b) % 360.0
    return d - 360.0 if d > 180.0 else d


def pick_branch(omega_deg, Omega_deg, omega_rv_deg):
    """DR4 astrometry leaves (omega, Omega) and (omega + 180, Omega + 180) equal; the stellar radial-velocity
    argument of periastron picks one. Returns (omega, Omega, |omega - omega_rv|)."""
    cands = [(omega_deg % 360.0, Omega_deg % 360.0), ((omega_deg + 180.0) % 360.0, (Omega_deg + 180.0) % 360.0)]
    best = min(cands, key=lambda c: abs(angdiff(c[0], omega_rv_deg)))
    return best[0], best[1], abs(angdiff(best[0], omega_rv_deg))


def unit_l(inc_deg, Omega_deg):
    i, O = math.radians(inc_deg), math.radians(Omega_deg)
    return (math.sin(O) * math.sin(i), -math.cos(O) * math.sin(i), math.cos(i))


def mutual_inclination(i1, O1, i2, O2):
    """Angle (deg) between two orbital angular-momentum vectors."""
    a, b = unit_l(i1, O1), unit_l(i2, O2)
    c = sum(p * q for p, q in zip(a, b))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


# Published inputs (see NOTE-2026-12-02-14her-mutual-inclination.md for sources).
JWST = {  # Bardalez Gagliuffi et al. 2025, Table 1 (orbitize!)
    "b_mode1": {"i": 146.7, "Omega": 197.8},   # i_b > 90 deg; paper's Theta = 32.09 (+13.75/-14.90)
    "b_mode2": {"i": 32.66, "Omega": 44.69},   # i_b < 90 deg; paper's Theta = 145.0 (+16.04/-10.89)
    "c": {"i": 116.3, "i_lo": 116.3 - 9.167, "i_hi": 116.3 + 24.64,
          "Omega": 205.1, "Omega_lo": 205.1 - 10.31, "Omega_hi": 205.1 + 7.448},
    "b_mass_mj": 8.9,
}
RV = {"P": 1766.41, "P_err": 0.67, "K": 89.49, "K_err": 0.65, "e": 0.3674, "omega": 23.2, "omega_err": 0.56,
      "msini_mj": 4.85}                       # Rosenthal et al. 2021 (California Legacy Survey), via NASA Exoplanet Archive
MSTAR, MSTAR_ERR = 0.98, 0.04                 # stellar-mass prior of Xiao & Feng 2025
KOZAI_LO, KOZAI_HI = 39.2, 140.7              # nominal window quoted by Lu et al. 2026


def analyse(rows=None):
    rows = rows or read_rows()
    r = rows["OrbitalAlternative"]
    a0, inc, wpO, wmO = campbell_from_thiele_innes(r["a_thiele_innes"], r["b_thiele_innes"],
                                                   r["f_thiele_innes"], r["g_thiele_innes"])
    m = true_mass_mj(r["semi_major_axis"], r["parallax"], r["period"], MSTAR)
    m_err = m * mass_rel_error(r["semi_major_axis"], r["semi_major_axis_error"], r["period"], r["period_error"],
                               MSTAR, MSTAR_ERR)
    k = k_from_astrometry_ms(r["semi_major_axis"], r["parallax"], r["inclination"], r["period"], r["eccentricity"])
    w, O, dw = pick_branch(r["arg_periastron"], r["pos_ascending_node"], RV["omega"])
    O_other = (O + 180.0) % 360.0
    c = JWST["c"]
    out = {
        "dr4_solution": "OrbitalAlternative",
        "ti_check": {"a0": a0, "inclination": inc, "omega_plus_Omega": wpO, "omega_minus_Omega": wmO},
        "true_mass_mj": m, "true_mass_err_mj": m_err,
        "mass_from_rv_msini_mj": RV["msini_mj"] / math.sin(math.radians(r["inclination"])),
        "k_astrometric_ms": k, "k_ratio_to_rv": k / RV["K"],
        "branch": {"omega": w, "Omega": O, "omega_minus_rv_deg": dw},
        "z_period": (r["period"] - RV["P"]) / math.hypot(r["period_error"], RV["P_err"]),
        "z_ecc": (r["eccentricity"] - RV["e"]) / r["eccentricity_error"],
        "theta_jwst_mode1_reproduced": mutual_inclination(JWST["b_mode1"]["i"], JWST["b_mode1"]["Omega"],
                                                          c["i"], c["Omega"]),
        "theta_jwst_mode2_reproduced": mutual_inclination(JWST["b_mode2"]["i"], JWST["b_mode2"]["Omega"],
                                                          c["i"], c["Omega"]),
        "theta_dr4_b_jwst_c": mutual_inclination(r["inclination"], O, c["i"], c["Omega"]),
        "theta_dr4_b_other_branch": mutual_inclination(r["inclination"], O_other, c["i"], c["Omega"]),
        "theta_ic_lo": mutual_inclination(r["inclination"], O, c["i_lo"], c["Omega"]),
        "theta_ic_hi": mutual_inclination(r["inclination"], O, c["i_hi"], c["Omega"]),
        "theta_Oc_lo": mutual_inclination(r["inclination"], O, c["i"], c["Omega_lo"]),
        "theta_Oc_hi": mutual_inclination(r["inclination"], O, c["i"], c["Omega_hi"]),
        "theta_worst_corner": mutual_inclination(r["inclination"], O, c["i_lo"], c["Omega_lo"]),
        "mode2_excluded_sigma": (r["inclination"] - 90.0) / r["inclination_error"],
    }
    return out


if __name__ == "__main__":
    print(json.dumps(analyse(), indent=1, sort_keys=True))
