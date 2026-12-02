# Copyright 2026 Munim, Inc. (MV2)
# SPDX-License-Identifier: Apache-2.0
"""Hold a Gaia DR4 astrometric orbit fixed and ask how well it explains published radial velocities.

Written for HIP 5763 (2 December 2026, not pre-registered): Gaia DR4 gives the star an
OrbitalAlternativeAcceleration orbit (P 968.9 d, e 0.767, i 35.8 deg, a0 0.546 mas), while the
19 CHIRON velocities of Paredes et al. (2021, AJ 162, 176, Table A2) were fitted with a 30-day
planet. Here the DR4 period, eccentricity, argument of periastron and periastron time are held
fixed, and only the systemic velocity gamma and the signed amplitude A are fitted (linear least
squares, equal weights):

    v(t) = gamma + A * [cos(nu(t) + omega) + e cos(omega)]

A > 0 means the catalogue omega is the star's argument of periastron in the usual RV convention;
A < 0 means the velocities need omega + 180 deg, which astrometry alone cannot tell apart.

Standard library only.
"""
import csv
import json
import math
import sys

GAIA_DR4_REF_JD = 2457936.875   # J2017.5; DR4 t_periastron is in days relative to this epoch
RV_JD_OFFSET = 2450000.0        # Paredes et al. Table A2 gives BJD - 2450000
AU_M = 1.495978707e11
DAY_S = 86400.0


def read_dr4_row(path, name):
    """Return the DR4 orbit row for `name` from a by-hand rows CSV (floats where possible)."""
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row["name"] == name:
                out = {}
                for k, v in row.items():
                    try:
                        out[k] = float(v)
                    except (TypeError, ValueError):
                        out[k] = v
                return out
    raise KeyError(name)


def read_rv(path):
    """Return lists (t, rv, err) with t in BJD - 2450000."""
    t, rv, err = [], [], []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            t.append(float(row["bjd_minus_2450000"]))
            rv.append(float(row["rv_m_s"]))
            err.append(float(row["rv_err_m_s"]))
    return t, rv, err


def wrap_pi(x):
    """Wrap an angle to (-pi, pi]."""
    y = math.fmod(x + math.pi, 2.0 * math.pi)
    if y <= 0.0:
        y += 2.0 * math.pi
    return y - math.pi


def kepler_E(M, e, tol=1e-13):
    """Eccentric anomaly for mean anomaly M (radians) and eccentricity 0 <= e < 1."""
    M = wrap_pi(M)
    E = M + 0.85 * e * (1.0 if math.sin(M) >= 0 else -1.0)   # Danby's starting value
    for _ in range(100):
        f = E - e * math.sin(E) - M
        fp = 1.0 - e * math.cos(E)
        dE = -f / fp
        E += dE
        if abs(dE) < tol:
            break
    return E


def shape(t, P, e, omega_deg, tp):
    """cos(nu + omega) + e cos(omega) at time t (same time unit and zero point as tp)."""
    M = 2.0 * math.pi * (t - tp) / P
    E = kepler_E(M, e)
    nu = math.atan2(math.sqrt(1.0 - e * e) * math.sin(E), math.cos(E) - e)
    w = math.radians(omega_deg)
    return math.cos(nu + w) + e * math.cos(w)


def fit_linear(f, y):
    """Equal-weight least squares y = gamma + A f. Returns (A, gamma, rss)."""
    n = len(y)
    mf = sum(f) / n
    my = sum(y) / n
    sxx = sum((a - mf) ** 2 for a in f)
    sxy = sum((a - mf) * (b - my) for a, b in zip(f, y))
    A = sxy / sxx
    gamma = my - A * mf
    rss = sum((b - gamma - A * a) ** 2 for a, b in zip(f, y))
    return A, gamma, rss


def rss_fixed_A(f, y, A):
    """RSS with amplitude fixed at A and gamma refitted."""
    n = len(y)
    gamma = sum(b - A * a for a, b in zip(f, y)) / n
    return sum((b - gamma - A * a) ** 2 for a, b in zip(f, y))


def k_astrometric(a0_mas, parallax_mas, inc_deg, P_days, e):
    """RV semi-amplitude (m/s) of the star implied by a photocentre orbit, assuming a dark companion."""
    a1_au = a0_mas / parallax_mas
    a1_sini_m = a1_au * math.sin(math.radians(inc_deg)) * AU_M
    return 2.0 * math.pi * a1_sini_m / (P_days * DAY_S) / math.sqrt(1.0 - e * e)


def bic(rss, n, k):
    return n * math.log(rss / n) + k * math.log(n)


def analyse(dr4_csv, rv_csv, name="HIP 5763", paredes_rms=16.2, paredes_k=6):
    row = read_dr4_row(dr4_csv, name)
    t, y, err = read_rv(rv_csv)
    P = row["period"]
    e = row["eccentricity"]
    w = row["arg_periastron"]
    tp = GAIA_DR4_REF_JD + row["t_periastron"] - RV_JD_OFFSET
    f = [shape(ti, P, e, w, tp) for ti in t]
    A, gamma, rss = fit_linear(f, y)
    n = len(y)
    my = sum(y) / n
    rss_const = sum((b - my) ** 2 for b in y)
    K_ast = k_astrometric(row["semi_major_axis"], row["parallax"], row["inclination"], P, e)
    sin_i = math.sin(math.radians(row["inclination"]))
    ratio = abs(A) / K_ast
    i_rv = math.degrees(math.asin(min(1.0, ratio * sin_i)))
    resid = [b - gamma - A * a for a, b in zip(f, y)]
    rss_paredes = n * paredes_rms ** 2
    return {
        "n": n,
        "tp_bjd_minus_2450000": tp,
        "shape": f,
        "A_m_s": A,
        "gamma_m_s": gamma,
        "rss": rss,
        "rms_m_s": math.sqrt(rss / n),
        "rms_const_m_s": math.sqrt(rss_const / n),
        "K_astrometric_m_s": K_ast,
        "rms_fixed_K_branch_rv_m_s": math.sqrt(rss_fixed_A(f, y, math.copysign(K_ast, A)) / n),
        "rms_fixed_K_branch_catalogue_m_s": math.sqrt(rss_fixed_A(f, y, K_ast) / n),
        "rms_fixed_K_branch_flipped_m_s": math.sqrt(rss_fixed_A(f, y, -K_ast) / n),
        "K_ratio": ratio,
        "inclination_from_rv_deg": i_rv,
        "residuals_m_s": resid,
        "bic_dr4_fixed_shape": bic(rss, n, 2),
        "bic_paredes_30d_from_rms": bic(rss_paredes, n, paredes_k),
    }


if __name__ == "__main__":
    dr4_csv = sys.argv[1] if len(sys.argv) > 1 else "results/dr4-by-hand-2026-12-02/nss_multiple_orbits_rows.csv"
    rv_csv = sys.argv[2] if len(sys.argv) > 2 else "results/hip5763-rv-2026-12-02/paredes2021_chiron_rv.csv"
    print(json.dumps(analyse(dr4_csv, rv_csv), indent=1))
