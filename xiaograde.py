# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grader for AMENDMENT-2026-11-30-xiao26-coplanarity.md (gaia-dr4-planet-yield v0.5.0).

Question: Xiao, Teng, Huang, Feng, Lai, Dai & Liu 2026 (arXiv:2609.01377, ApJL) combined radial velocities with
the Hipparcos-Gaia proper-motion difference to measure the orbital inclination I of the outer giant in 19 systems
that also have a transiting inner planet, and inferred that the minimum mutual inclination dI = |90 - I| follows
a Rayleigh distribution of scale 15.8 (+2.8/-2.6) deg, far flatter than isotropic. None of the 19 hosts has a
Gaia DR3 non-single-star solution. Gaia DR4 gives the first direct Gaia orbits. Do they agree?

H1  per system: dI from the DR4 astrometric orbit (Thiele-Innes) vs Xiao's posterior (2 / 3 sigma).
H2  population: number of H1 disagreements (|z| > 2) vs the 4.55% expected if the posteriors are right.
H3  population: Rayleigh(15.8 deg) vs isotropic likelihood of the DR4 dI values alone (Bayes factor).
H4  per system: companion mass from the DR4 orbit vs Xiao's true mass (2 / 3 sigma), host mass implied by
    Xiao's own a and P.

dI = |90 - I| is the same whichever way a catalogue counts I (I or 180 - I), so the grade does not depend on the
two papers using the same sign convention. Standard library only. Made with AI agents working in MV2's name.
"""
import csv
import math
import random

from fenggrade import MJ_MSUN, YEAR_D, num, is_astrometric, thiele_innes_a0_inc, m2_from_a0, SIGMA_FLOOR, \
    SIGMA_DR4_DEFAULT

PERIOD_REL_TOL = 0.25          # same companion if |P4 - PX| <= max(0.25 PX, 3 sigma_P4)
MC_N, MC_SEED = 4000, 20261130 # Monte Carlo draws of the Thiele-Innes elements for sigma(dI)
DI_SIGMA_FLOOR = 1.0           # deg, floor on the DR4 dI uncertainty
RAYLEIGH_SIGMA = 15.8          # deg, Xiao et al. 2026 full-sample posterior median
Z_OK, Z_TENSION = 2.0, 3.0
P_OUT = 0.0455                 # chance |z| > 2 for a correct Gaussian posterior
N_MIN = 3                      # fewer graded systems -> TOO_FEW_TO_GRADE
LNB_STRONG = math.log(10.0)    # Bayes factor 10 either way
GRID_STEP = 0.1                # deg, integration grid for H3


def load_sample(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def implied_host_mass(a_au, per_d, m_mj):
    """Host mass (M_sun) implied by Xiao's own a and P (Kepler): a^3 / P^2 - m_c."""
    p = per_d / YEAR_D
    return a_au ** 3 / p ** 2 - m_mj * MJ_MSUN


def predicted_a0(plx_mas, a_au, m_mj, m1_msun):
    """Photocentre semi-major axis (mas) of a dark companion at Xiao's medians."""
    m2 = m_mj * MJ_MSUN
    return plx_mas * a_au * m2 / (m1_msun + m2)


def delta_i(inc_deg):
    """Minimum mutual inclination with an edge-on (I = 90 deg) transiting planet."""
    return abs(90.0 - inc_deg)


def campbell_to_thiele_innes(a0, inc_deg, Omega_deg, omega_deg):
    """Thiele-Innes A, B, F, G from Campbell elements (Gaia DR3 documentation convention)."""
    i, O, w = (math.radians(x) for x in (inc_deg, Omega_deg, omega_deg))
    A = a0 * (math.cos(w) * math.cos(O) - math.sin(w) * math.sin(O) * math.cos(i))
    B = a0 * (math.cos(w) * math.sin(O) + math.sin(w) * math.cos(O) * math.cos(i))
    F = -a0 * (math.sin(w) * math.cos(O) + math.cos(w) * math.sin(O) * math.cos(i))
    G = -a0 * (math.sin(w) * math.sin(O) - math.cos(w) * math.cos(O) * math.cos(i))
    return A, B, F, G


def quantile(sorted_x, q):
    n = len(sorted_x)
    if n == 0:
        return None
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    return sorted_x[lo] + (sorted_x[hi] - sorted_x[lo]) * (pos - lo)


def di_sigma_mc(ti, ti_err, n=MC_N, seed=MC_SEED):
    """Half-width of the 16-84% interval of dI from independent Gaussian draws of the Thiele-Innes elements.
    Correlations between the elements are ignored (frozen approximation). Returns deg, floored."""
    if any(e is None for e in ti_err):
        return None
    rng = random.Random(seed)
    vals = []
    for _ in range(n):
        d = [rng.gauss(x, e) for x, e in zip(ti, ti_err)]
        a0, inc = thiele_innes_a0_inc(*d)
        if a0 > 0:
            vals.append(delta_i(inc))
    vals.sort()
    if len(vals) < n // 2:
        return None
    return max(DI_SIGMA_FLOOR, (quantile(vals, 0.84) - quantile(vals, 0.16)) / 2.0)


def same_companion(per_x, per_4, sig_4):
    return abs(per_4 - per_x) <= max(PERIOD_REL_TOL * per_x, 3.0 * (sig_4 or 0.0))


def pick_orbit(rows, per_x):
    """Astrometric DR4 rows for the host; the one whose period is closest to Xiao's."""
    best = None
    for r in rows or []:
        if not is_astrometric(r.get("nss_solution_type")):
            continue
        p = num(r.get("period"))
        if p is None:
            continue
        if best is None or abs(p - per_x) < abs(num(best.get("period")) - per_x):
            best = r
    return best


def zgrade(z):
    a = abs(z)
    return "CONSISTENT" if a <= Z_OK else ("TENSION" if a <= Z_TENSION else "INCONSISTENT")


def grade_one(s, orbit_rows):
    """s: a row of xiao26_sample.csv. orbit_rows: DR4 rows (any table) for the host's DR4 source.
    status: GRADED / NO_ORBIT / OTHER_PERIOD / NO_THIELE_INNES."""
    per_x, m_x, a_x = num(s["p_d"]), num(s["m_mj"]), num(s["a_au"])
    m1 = implied_host_mass(a_x, per_x, m_x)
    rec = {"companion": s["companion"], "dr3_source_id": s["dr3_source_id"], "p_xiao_d": per_x,
           "inc_xiao_deg": num(s["inc_deg"]), "di_xiao_deg": num(s["di_deg"]), "m_xiao_mj": m_x,
           "m1_implied_msun": round(m1, 4),
           "a0_pred_mas": round(predicted_a0(num(s["parallax_dr3_mas"]), a_x, m_x, m1), 4)}
    o = pick_orbit(orbit_rows, per_x)
    if o is None:
        rec["status"] = "NO_ORBIT"
        return rec
    per_4 = num(o.get("period"))
    rec["p_dr4_d"], rec["solution_type"] = per_4, o.get("nss_solution_type")
    if not same_companion(per_x, per_4, num(o.get("period_error"))):
        rec["status"] = "OTHER_PERIOD"
        return rec
    ti = [num(o.get(k + "_thiele_innes")) for k in ("a", "b", "f", "g")]
    plx = num(o.get("parallax"))
    if any(x is None for x in ti) or plx is None:
        rec["status"] = "NO_THIELE_INNES"
        return rec
    a0, inc = thiele_innes_a0_inc(*ti)
    di4 = delta_i(inc)
    errs = [num(o.get(k + "_thiele_innes_error")) for k in ("a", "b", "f", "g")]
    s_di4 = di_sigma_mc(ti, errs)
    if s_di4 is None:
        s_di4 = 10.0           # frozen fallback when DR4 gives no errors
        rec["di_sigma_fallback"] = True
    # H1: dI
    d = di4 - num(s["di_deg"])
    s_x = num(s["di_up"]) if d > 0 else num(s["di_lo"])
    s_di = math.sqrt(s_x ** 2 + s_di4 ** 2)
    z_di = d / s_di
    rec.update({"a0_dr4_mas": round(a0, 5), "inc_dr4_deg": round(inc, 2), "inc_dr4_flipped_deg": round(180 - inc, 2),
                "di_dr4_deg": round(di4, 2), "sigma_di_dr4_deg": round(s_di4, 2), "z_di": round(z_di, 3),
                "grade_di": zgrade(z_di), "parallax_dr4_mas": plx})
    # H4: mass
    m2 = m2_from_a0(a0, plx, per_4, m1)
    if m2 is not None and m2 > 0:
        m2_mj = m2 / MJ_MSUN
        s_plx = num(o.get("parallax_error"))
        if all(e is not None for e in errs) and a0 > 0:
            s_d = math.sqrt(sum(e * e for e in errs) / 4.0) / a0
            s_d = math.sqrt(s_d ** 2 + ((s_plx / plx) ** 2 if s_plx else 0.0))
        else:
            s_d = SIGMA_DR4_DEFAULT
        lnr = math.log(m2_mj / m_x)
        s_xm = (num(s["m_up"]) if lnr > 0 else num(s["m_lo"])) / m_x
        s_m = max(SIGMA_FLOOR, math.sqrt(s_xm ** 2 + s_d ** 2))
        rec.update({"m2_dr4_mj": round(m2_mj, 3), "z_mass": round(lnr / s_m, 3), "grade_mass": zgrade(lnr / s_m)})
    else:
        rec["grade_mass"] = "NO_MASS"
    rec["status"] = "GRADED"
    return rec


def binom_sf(k, n, r):
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    return min(1.0, sum(math.comb(n, j) * r ** j * (1.0 - r) ** (n - j) for j in range(k, n + 1)))


def grade_h2(records):
    g = [r for r in records if r.get("status") == "GRADED"]
    n = len(g)
    k = sum(1 for r in g if abs(r["z_di"]) > Z_OK)
    out = {"n_graded": n, "n_beyond_2sigma": k,
           "counts": {c: sum(1 for r in g if r["grade_di"] == c) for c in ("CONSISTENT", "TENSION", "INCONSISTENT")}}
    if n < N_MIN:
        out["grade"] = "TOO_FEW_TO_GRADE"
        return out
    p = binom_sf(k, n, P_OUT)
    out["p_one_sided"] = p
    out["grade"] = "XIAO_INCLINATIONS_FAIL" if p < 0.01 else (
        "XIAO_INCLINATIONS_STRAINED" if p < 0.05 else "XIAO_INCLINATIONS_HOLD")
    return out


def rayleigh_pdf(x, sigma=RAYLEIGH_SIGMA):
    """Per degree."""
    return x / sigma ** 2 * math.exp(-x * x / (2.0 * sigma * sigma))


def isotropic_pdf(x):
    """dI = |90 - I| with I isotropic (pdf sin I / 2 on 0-180): pdf cos(dI) per radian, per degree here."""
    return math.cos(math.radians(x)) * math.pi / 180.0


def marginal(y, s, pdf):
    """Integral over true dI in [0, 90] of pdf(x) N(y; x, s)."""
    tot = 0.0
    x = GRID_STEP / 2.0
    while x < 90.0:
        tot += pdf(x) * math.exp(-0.5 * ((y - x) / s) ** 2) / (s * math.sqrt(2 * math.pi)) * GRID_STEP
        x += GRID_STEP
    return tot


def grade_h3(pairs, sigma=RAYLEIGH_SIGMA):
    """pairs: (dI_dr4, sigma_dr4) for each graded system."""
    out = {"n": len(pairs), "rayleigh_sigma_deg": sigma}
    if len(pairs) < N_MIN:
        out["grade"] = "TOO_FEW_TO_GRADE"
        return out
    lnb = 0.0
    for y, s in pairs:
        s = max(DI_SIGMA_FLOOR, s)
        lr, li = marginal(y, s, lambda x: rayleigh_pdf(x, sigma)), marginal(y, s, isotropic_pdf)
        lnb += math.log(max(lr, 1e-300)) - math.log(max(li, 1e-300))
    out["ln_bayes_rayleigh_over_isotropic"] = round(lnb, 4)
    out["grade"] = "COPLANAR_FAVOURED" if lnb >= LNB_STRONG else (
        "ISOTROPIC_FAVOURED" if lnb <= -LNB_STRONG else "INCONCLUSIVE")
    return out


def grade_h4(records):
    g = [r for r in records if r.get("status") == "GRADED" and r.get("grade_mass") in ("CONSISTENT", "TENSION",
                                                                                       "INCONSISTENT")]
    return {"n": len(g), "counts": {c: sum(1 for r in g if r["grade_mass"] == c)
                                    for c in ("CONSISTENT", "TENSION", "INCONSISTENT")}}


def grade_all(sample, orbits_by_dr3):
    """orbits_by_dr3: {dr3_source_id (str): [DR4 orbit rows]}. Returns the full frozen result."""
    recs = [grade_one(s, orbits_by_dr3.get(s["dr3_source_id"], [])) for s in sample]
    g = [r for r in recs if r["status"] == "GRADED"]
    return {"records": recs, "h2": grade_h2(recs),
            "h3": grade_h3([(r["di_dr4_deg"], r["sigma_di_dr4_deg"]) for r in g]), "h4": grade_h4(recs)}
