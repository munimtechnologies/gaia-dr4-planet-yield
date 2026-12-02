# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grader for AMENDMENT-2026-12-01-hst-fgs-masses.md (gaia-dr4-planet-yield v0.8.0).

Question: do the near face-on orbits and large true masses that Hubble Space Telescope Fine Guidance Sensor
(HST/FGS) astrometry gave for radial-velocity companions survive Gaia DR4's own astrometric orbits? Flagship:
upsilon Andromedae c and d (McArthur et al. 2010, ApJ 715, 1203): i_c = 7.868 +- 1.003 deg, i_d = 23.758 +- 1.316 deg,
true masses 13.98 and 10.25 M_J, and the first measured mutual inclination of two exoplanet orbits, 29.917 +- 1 deg.

Primary statistic per companion (frozen): R = a0_DR4 / a0_FGS, the photocentre semi-major axis of the DR4 orbit
at the companion's period over the one the FGS true mass predicts at the DR4 parallax (dark companion):
    a0_FGS = plx * a_rel * m / (M + m),   a_rel = (M + m)^(1/3) P^(2/3)   (au, yr, M_sun)
The radial velocities fix m sin i, so if the orbit is far from face-on the DR4 orbit is much smaller than FGS says:
R tends to (m sin i)/m = sin i_FGS for an edge-on orbit.
    0.70 <= R <= 1.43          -> FGS_SUPPORTED
    R < 0.60 or R > 1.67       -> FGS_REFUTED
    otherwise                  -> INCONCLUSIVE
Reported, not graded: the DR4 inclination folded to 0-90 deg next to the FGS one, and the true mass implied by the
DR4 a0 (dark companion, the FGS host mass).
Mutual inclination (pairs in the same system, both with a DR4 orbit): astrometry alone fixes each node only modulo
180 deg, so both values Phi(dOmega) and Phi(dOmega + 180) are computed; the mutual inclination does not depend on
the sign conventions of the two instruments (a mirror flip changes i -> 180 - i and Omega -> -Omega for both).
    min |Phi - Phi_FGS| <= 10 deg  -> MUTUAL_CONSISTENT
    both |Phi - Phi_FGS| > 20 deg  -> MUTUAL_INCONSISTENT
    otherwise                      -> MUTUAL_INCONCLUSIVE

Standard library only. Made with AI agents working in MV2's name.
"""
import csv
import math

MJ_MSUN = 9.547919e-4
YEAR_D = 365.25
PERIOD_REL_TOL = 0.20            # same companion if |P4 - P| <= max(0.2 P, 3 sigma_P4) (as fenggrade)
SUPPORT_LO, SUPPORT_HI = 0.70, 1.0 / 0.70
REFUTE_LO, REFUTE_HI = 0.60, 1.0 / 0.60
MUTUAL_OK_DEG, MUTUAL_BAD_DEG = 10.0, 20.0
TI = ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")


def num(v):
    if v is None:
        return None
    try:
        x = float(str(v).strip())
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def is_astrometric(sol_type):
    """Same frozen rule as fenggrade/bdgrade: 'orbital' or 'astrospectro' in the solution type."""
    s = str(sol_type or "").strip().lower()
    return "orbital" in s or "astrospectro" in s


def load_targets(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def a_rel_au(m_host, m_comp, per_d):
    return (m_host + m_comp) ** (1.0 / 3.0) * (per_d / YEAR_D) ** (2.0 / 3.0)


def a0_dark(plx_mas, m_host, m_comp_mj, per_d):
    """Photocentre semi-major axis (mas) of a dark companion of m_comp_mj (M_J) around m_host (M_sun)."""
    m = m_comp_mj * MJ_MSUN
    return plx_mas * a_rel_au(m_host, m, per_d) * m / (m_host + m)


def mass_from_a0(a0_mas, plx_mas, per_d, m_host, iters=80):
    """Dark-companion mass (M_J) from a0, parallax, period and host mass (fixed point of a0_dark)."""
    if not (a0_mas and plx_mas and per_d and m_host) or min(a0_mas, plx_mas, per_d, m_host) <= 0:
        return None
    a_star = a0_mas / plx_mas
    m = 0.0
    for _ in range(iters):
        f = a_star / a_rel_au(m_host, m, per_d)
        if f >= 1.0:
            return None
        m_new = f * m_host / (1.0 - f)
        if abs(m_new - m) < 1e-14:
            m = m_new
            break
        m = m_new
    return m / MJ_MSUN


def campbell(A, B, F, G):
    """(a0, i_deg 0-180, Omega_deg 0-180, omega_deg) from Thiele-Innes elements (Gaia DR3 convention:
    A = a0(cw cO - sw sO ci), B = a0(cw sO + sw cO ci), F = -a0(sw cO + cw sO ci), G = -a0(sw sO - cw cO ci)).
    Astrometry alone fixes Omega only modulo 180 deg; it is returned in [0, 180)."""
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0sq = u + math.sqrt(max(u * u - v * v, 0.0))
    a0 = math.sqrt(a0sq)
    c = max(-1.0, min(1.0, v / a0sq)) if a0sq > 0 else 1.0
    inc = math.degrees(math.acos(c))
    wpO = math.atan2(B - F, A + G)
    wmO = math.atan2(-(B + F), A - G)
    Om = math.degrees((wpO - wmO) / 2.0) % 180.0
    om = math.degrees((wpO + wmO) / 2.0) % 360.0
    return a0, inc, Om, om


def fold(inc):
    return None if inc is None else min(inc % 180.0, 180.0 - inc % 180.0)


def mutual_pair(i1, O1, i2, O2):
    """Both mutual inclinations (deg) allowed by a 180-deg node ambiguity: (Phi(dO), Phi(dO + 180))."""
    out = []
    for extra in (0.0, 180.0):
        r = math.radians
        c = (math.cos(r(i1)) * math.cos(r(i2)) +
             math.sin(r(i1)) * math.sin(r(i2)) * math.cos(r(O1 - O2 + extra)))
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    return tuple(out)


def grade_ratio(R):
    if R is None:
        return "UNGRADED"
    if SUPPORT_LO <= R <= SUPPORT_HI:
        return "FGS_SUPPORTED"
    if R < REFUTE_LO or R > REFUTE_HI:
        return "FGS_REFUTED"
    return "INCONCLUSIVE"


def grade_mutual(phis, phi_fgs):
    if not phis or phi_fgs is None:
        return "UNGRADED"
    d = [abs(p - phi_fgs) for p in phis]
    if min(d) <= MUTUAL_OK_DEG:
        return "MUTUAL_CONSISTENT"
    if min(d) > MUTUAL_BAD_DEG:
        return "MUTUAL_INCONSISTENT"
    return "MUTUAL_INCONCLUSIVE"


def pick_orbit(components, per):
    """The astrometric DR4 orbit component (any table) whose period is closest to `per`, if it is the same
    companion by the frozen period rule; else None."""
    best = None
    for c in components:
        if not is_astrometric(c.get("nss_solution_type")):
            continue
        p = num(c.get("period"))
        if p is None or any(num(c.get(k)) is None for k in TI):
            continue
        if best is None or abs(p - per) < abs(num(best["period"]) - per):
            best = c
    if best is None:
        return None
    p4 = num(best["period"])
    if abs(p4 - per) > max(PERIOD_REL_TOL * per, 3.0 * (num(best.get("period_error")) or 0.0)):
        return None
    return best


def grade_one(t, components):
    """t: row of fgs_targets.csv. components: DR4 orbit components (dr4tables.components) of the host."""
    per = float(t["period_d"])
    rec = {"companion": t["companion"], "system": t["system"], "fgs_ref": t["fgs_ref"], "period_d": per,
           "fgs_inc_deg": float(t["fgs_inc_deg"]), "fgs_mass_mj": float(t["fgs_mass_mj"]),
           "msini_mj": float(t["msini_mj"]), "role": t["role"]}
    astro = [c for c in components if is_astrometric(c.get("nss_solution_type"))]
    rec["dr4_astrometric_orbits"] = [{"period": c.get("period"), "type": c.get("nss_solution_type"),
                                      "table": c.get("_table"), "component": c.get("_component")} for c in astro]
    c = pick_orbit(components, per)
    if c is None:
        rec["status"] = "NO_ORBIT" if not astro else "OTHER_PERIOD"
        rec["grade"] = "UNGRADED"
        return rec
    A, B, F, G = (num(c[k]) for k in TI)
    a0, inc, Om, om = campbell(A, B, F, G)
    plx = num(c.get("parallax")) or float(t["parallax_dr3_mas"])
    m_host = float(t["host_mass_msun"])
    p4 = num(c["period"])
    a0_fgs = a0_dark(plx, m_host, rec["fgs_mass_mj"], per)
    a0_edge = a0_dark(plx, m_host, rec["msini_mj"], per)
    R = a0 / a0_fgs if a0_fgs else None
    rec.update({"status": "GRADED", "dr4_period_d": p4, "dr4_table": c.get("_table"),
                "dr4_component": c.get("_component"), "dr4_solution_type": c.get("nss_solution_type"),
                "parallax_used_mas": plx, "a0_dr4_mas": a0, "a0_fgs_mas": a0_fgs, "a0_rv_edge_on_mas": a0_edge,
                "R": R, "R_edge_on": (a0_edge / a0_fgs) if a0_fgs else None, "dr4_inc_deg": inc,
                "dr4_inc_folded_deg": fold(inc), "fgs_inc_folded_deg": fold(rec["fgs_inc_deg"]),
                "dr4_node_mod180_deg": Om, "dr4_mass_mj": mass_from_a0(a0, plx, per, m_host),
                "grade": grade_ratio(R)})
    return rec


def grade_system(targets, components):
    """Grade every target of one system and, for each frozen pair, the mutual inclination."""
    recs = [grade_one(t, components) for t in targets]
    by = {r["companion"]: r for r in recs}
    pairs = []
    for t in targets:
        other = (t.get("mutual_with") or "").strip()
        if not other or other not in by or t["companion"] > other:
            continue
        phi_fgs = num(t.get("fgs_mutual_deg"))
        r1, r2 = by[t["companion"]], by[other]
        p = {"pair": [t["companion"], other], "fgs_mutual_deg": phi_fgs}
        if r1.get("status") == "GRADED" and r2.get("status") == "GRADED":
            if r1["dr4_table"] == r2["dr4_table"] and r1["dr4_component"] == r2["dr4_component"]:
                p.update({"grade": "UNGRADED", "why": "both matched the same DR4 orbit"})
            else:
                phis = mutual_pair(r1["dr4_inc_deg"], r1["dr4_node_mod180_deg"],
                                   r2["dr4_inc_deg"], r2["dr4_node_mod180_deg"])
                p.update({"dr4_mutual_deg_both_nodes": list(phis), "grade": grade_mutual(phis, phi_fgs)})
        else:
            p["grade"] = "UNGRADED"
        pairs.append(p)
    return recs, pairs


def headline(recs, system):
    """System grade: FGS_SUPPORTED / FGS_REFUTED if every graded companion agrees, MIXED if they disagree,
    INCONCLUSIVE if any graded one is inconclusive and none disagree, NO_DR4_ORBIT if none is graded."""
    g = [r["grade"] for r in recs if r["system"] == system and r.get("status") == "GRADED"]
    if not g:
        return "NO_DR4_ORBIT"
    s = set(g)
    if s == {"FGS_SUPPORTED"}:
        return "FGS_SUPPORTED"
    if s == {"FGS_REFUTED"}:
        return "FGS_REFUTED"
    if "FGS_SUPPORTED" in s and "FGS_REFUTED" in s:
        return "MIXED"
    return "INCONCLUSIVE"
