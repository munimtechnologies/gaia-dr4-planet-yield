# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Re-derives results/dr4-by-hand-2026-12-02/grades.csv, hip5763_h2.json and ups_and_d_fgs.json from the raw
Gaia DR4 rows saved in the same folder, with the frozen formulas (fenggrade / xiaograde / doograde / fgsgrade),
copied here so the test runs alone. Standard library only, no network: python -m unittest -v test_dr4_by_hand

Rows come from four DR4 tables read on the Gaia@ARI mirror on 2026-12-02: nss_two_body_orbit,
nss_two_body_orbit_supp ("bright source solutions"), nss_multiple_orbits and nss_multiple_orbits_supp.
See CORRECTION-2026-12-02-supplementary-tables.md for what the first pass missed.

Made with AI agents working in MV2's name.
"""
import csv
import json
import math
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "results", "dr4-by-hand-2026-12-02")
MJ = 9.547919e-4
YR = 365.25


def rows(name):
    with open(os.path.join(D, name), encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def num(v):
    if v is None or str(v).strip() == "":
        return None
    x = float(v)
    return x if math.isfinite(x) else None


def a0_inc(A, B, F, G):
    """fenggrade.thiele_innes_a0_inc / fgsgrade.campbell (a0 and inclination only)"""
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0sq = u + math.sqrt(max(u * u - v * v, 0.0))
    a0 = math.sqrt(a0sq)
    c = max(-1.0, min(1.0, v / a0sq))
    return a0, math.degrees(math.acos(c))


def m2_from_a0(a0, plx, per_d, m1):
    """fenggrade.m2_from_a0 / fgsgrade.mass_from_a0 (M_sun)"""
    a_star = a0 / plx
    p = per_d / YR
    m2 = 0.0
    for _ in range(80):
        a_rel = (m1 + m2) ** (1.0 / 3.0) * p ** (2.0 / 3.0)
        f = a_star / a_rel
        m2_new = f * m1 / (1.0 - f)
        if abs(m2_new - m2) < 1e-14:
            return m2_new
        m2 = m2_new
    return m2


def a0_dark(plx, m_host, m_mj, per_d):
    """fgsgrade.a0_dark (mas)"""
    m = m_mj * MJ
    a_rel = (m_host + m) ** (1.0 / 3.0) * (per_d / YR) ** (2.0 / 3.0)
    return plx * a_rel * m / (m_host + m)


def fold(inc):
    return min(inc % 180.0, 180.0 - inc % 180.0)


def ti(r):
    return [num(r[k + "_thiele_innes"]) for k in "abfg"]


def ti_err(r):
    return [num(r[k + "_thiele_innes_error"]) for k in "abfg"]


def pick(table, sid, soltype=None):
    out = [r for r in table if r["source_id"] == str(sid) and (soltype is None or r["solution_type"] == soltype)]
    assert len(out) == 1, (sid, soltype, len(out))
    return out[0]


def grade_rows(test, target=None):
    g = rows("grades.csv")
    return [r for r in g if r["test"] == test and (target is None or r["target"] == target)]


def zgrade(z):
    a = abs(z)
    return "CONSISTENT" if a <= 2.0 else ("TENSION" if a <= 3.0 else "INCONSISTENT")


def rgrade(R):
    """fgsgrade.grade_ratio"""
    if 0.70 <= R <= 1.0 / 0.70:
        return "FGS_SUPPORTED"
    if R < 0.60 or R > 1.0 / 0.60:
        return "FGS_REFUTED"
    return "INCONCLUSIVE"


def same_companion_fgs(p4, per, sp4):
    """fgsgrade.pick_orbit period rule (20%)"""
    return abs(p4 - per) <= max(0.20 * per, 3.0 * sp4)


class HIP5763Tests(unittest.TestCase):
    """doograde.grade_h2 by hand."""

    def setUp(self):
        self.r = pick(rows("nss_multiple_orbits_rows.csv"), 2783854903410922496)
        with open(os.path.join(D, "hip5763_h2.json"), encoding="utf-8") as fh:
            self.j = json.load(fh)
        self.g = grade_rows("doo26_h2")[0]

    def test_orbit_elements(self):
        a0, inc = a0_inc(*ti(self.r))
        self.assertAlmostEqual(a0, num(self.r["semi_major_axis"]), places=4)
        self.assertAlmostEqual(a0, 0.54558, delta=0.0001)
        self.assertAlmostEqual(inc, 35.77, delta=0.02)
        per = num(self.r["period"])
        self.assertGreaterEqual(per, 200.0)                      # H2_MIN_PERIOD_D
        self.assertGreater(abs(per - 30.014), 0.10 * 30.014)     # not the known planet b
        self.assertEqual(self.r["solution_type"], "OrbitalAlternativeAcceleration")
        self.assertEqual(self.r["dr4_table"], "nss_multiple_orbits")
        self.assertIn("orbital", self.r["solution_type"].lower())  # is_astrometric

    def test_mass_and_grade(self):
        a0, _ = a0_inc(*ti(self.r))
        plx, per = num(self.r["parallax"]), num(self.r["period"])
        m2 = m2_from_a0(a0, plx, per, 0.75) / MJ
        self.assertAlmostEqual(m2, 7.968, delta=0.01)
        self.assertAlmostEqual(self.j["m2_dr4_mj"], m2, delta=0.01)
        self.assertAlmostEqual(num(self.g["dr4_value"]), m2, delta=0.01)
        errs = ti_err(self.r)
        s_plx = num(self.r["parallax_error"])
        s_d = math.sqrt(math.sqrt(sum(e * e for e in errs) / 4.0) ** 2 / a0 ** 2 + (s_plx / plx) ** 2)
        s_post = ((1.6 + 1.3) / 2.0) / 7.0
        s = max(0.10, math.sqrt(s_post ** 2 + s_d ** 2))
        z = math.log(m2 / 7.0) / s
        self.assertAlmostEqual(s_d, 0.0928, delta=0.0005)
        self.assertAlmostEqual(s, 0.2270, delta=0.0005)
        self.assertAlmostEqual(z, 0.571, delta=0.005)
        self.assertAlmostEqual(num(self.g["z"]), z, delta=0.005)
        self.assertEqual(zgrade(z), "CONSISTENT")
        self.assertEqual(self.j["grade"], "CONSISTENT")
        self.assertEqual(self.g["grade"], "CONSISTENT")
        m2_072 = m2_from_a0(a0, plx, per, 0.72) / MJ
        self.assertAlmostEqual(m2_072, self.j["m2_dr4_mj_if_m1_0p72"], delta=0.01)

    def test_prediction_and_separation(self):
        m2p = 7.0 * MJ
        p_pred = math.sqrt(2.5 ** 3 / (0.75 + m2p)) * YR
        a0_pred = 31.23692789096664 * 2.5 * m2p / (0.75 + m2p)
        self.assertAlmostEqual(p_pred, self.j["predicted_period_d"], delta=0.1)
        self.assertAlmostEqual(a0_pred, self.j["predicted_a0_mas"], delta=0.001)
        a0, _ = a0_inc(*ti(self.r))
        m2 = m2_from_a0(a0, num(self.r["parallax"]), num(self.r["period"]), 0.75)
        a_rel = (0.75 + m2) ** (1.0 / 3.0) * (num(self.r["period"]) / YR) ** (2.0 / 3.0)
        self.assertAlmostEqual(a_rel, self.j["a_rel_au"], delta=0.002)
        self.assertEqual((2.5 - 0.7) <= a_rel <= (2.5 + 3.2), self.j["a_inside_68pct"])
        self.assertFalse(self.j["a_inside_68pct"])

    def test_hip5763_not_in_supplementary_tables(self):
        for name in ("nss_two_body_orbit_rows.csv", "nss_two_body_orbit_supp_rows.csv"):
            self.assertEqual([r for r in rows(name) if r["source_id"] == "2783854903410922496"], [])


XIAO = {  # companion: (dr3 id, P_x d, m_x MJ, a_x au, dI_x deg, dI_up, dI_lo, m_up, m_lo) from xiao26_sample.csv
    "TOI-2537 c": (12320268307415552, 1886.0, 8.9, 2.76, 36.0, 19.0, 24.0, 3.7, 1.5),
    "TOI-1736 c": (541725187117160960, 569.98, 8.34, 1.339, 8.0, 34.0, 33.0, 2.4, 0.70),
    "Kepler-94 c": (2119602202081351168, 815.76, 9.5, 1.561, 19.0, 17.0, 33.0, 1.6, 1.1),
    "TOI-2295 c": (2144184945615891712, 965.9, 5.39, 1.898, 16.0, 21.0, 31.0, 1.0, 0.40),
    "HD 50554 b": (3380479015342121600, 1223.1, 4.88, 2.274, 21.0, 6.5, 6.5, 0.31, 0.26),
    "WASP-81 c": (4244243354278985472, 1296.7, 64.0, 2.320, 36.0, 14.0, 21.0, 17.0, 11.0),
}
# pi Men b (HD 39091 b), same source, found in nss_two_body_orbit_supp on the second pass
PIMEN = ("HD 39091 b", 4623036865373793408, 2088.79, 11.39, 3.237, 32.8, 2.8, 3.2, 0.50, 0.47)


def xiao_grade(r, px, mx, ax, dix, diup, dilo, mup, mlo):
    """xiaograde H1 (dI) and H4 (mass) for one DR4 row; sigma(dI) = max(1, DR4 inclination_error) (approximate,
    the frozen Monte Carlo sigma comes with the job). Returns (p4, di4, z_di, a0, m2_mj, z_m)."""
    p4, sp4 = num(r["period"]), num(r["period_error"])
    assert abs(p4 - px) <= max(0.25 * px, 3.0 * sp4)                 # same companion (xiaograde rule)
    inc = num(r["inclination"])
    di4 = abs(90.0 - inc)
    s_di4 = max(1.0, num(r["inclination_error"]))
    d = di4 - dix
    s_x = diup if d > 0 else dilo
    z_di = d / math.sqrt(s_x ** 2 + s_di4 ** 2)
    a0 = num(r["semi_major_axis"])
    t = ti(r) if "a_thiele_innes" in r else [None] * 4
    if all(x is not None for x in t):
        a0_ti, inc_ti = a0_inc(*t)
        assert abs(a0_ti - a0) < 1e-4 and abs(inc_ti - inc) < 0.01
        errs = ti_err(r)
        s_d = math.sqrt(sum(e * e for e in errs) / 4.0) / a0
    else:
        s_d = num(r["semi_major_axis_error"]) / a0
    plx, s_plx = num(r["parallax"]), num(r.get("parallax_error"))
    if s_plx is not None:
        s_d = math.sqrt(s_d ** 2 + (s_plx / plx) ** 2)
    m1 = ax ** 3 / (px / YR) ** 2 - mx * MJ
    m2 = m2_from_a0(a0, plx, p4, m1) / MJ
    lnr = math.log(m2 / mx)
    s_xm = (mup if lnr > 0 else mlo) / mx
    s_m = max(0.10, math.sqrt(s_xm ** 2 + s_d ** 2))
    return p4, di4, z_di, a0, m2, lnr / s_m


class XiaoTests(unittest.TestCase):
    """xiaograde H1 (dI) and H4 (mass) by hand."""

    def setUp(self):
        self.tb = rows("nss_two_body_orbit_rows.csv")
        self.supp = rows("nss_two_body_orbit_supp_rows.csv")

    def check(self, comp, r, args):
        g1 = grade_rows("xiao26_h1", comp)[0]
        g4 = grade_rows("xiao26_h4", comp)[0]
        p4, di4, z_di, a0, m2, z_m = xiao_grade(r, *args)
        self.assertAlmostEqual(num(g1["p_dr4_d"]), p4, delta=0.001, msg=comp)
        self.assertAlmostEqual(num(g1["dr4_value"]), di4, delta=0.01, msg=comp)
        self.assertAlmostEqual(num(g1["z"]), z_di, delta=0.005, msg=comp)
        self.assertEqual(g1["grade"], zgrade(z_di), comp)
        self.assertAlmostEqual(num(g4["a0_dr4_mas"]), a0, delta=0.00001, msg=comp)
        self.assertAlmostEqual(num(g4["dr4_value"]), m2, delta=0.01, msg=comp)
        self.assertAlmostEqual(num(g4["z"]), z_m, delta=0.005, msg=comp)
        self.assertEqual(g4["grade"], zgrade(z_m), comp)

    def test_each_graded_system_main_table(self):
        for comp, (sid, *args) in XIAO.items():
            g1 = grade_rows("xiao26_h1", comp)[0]
            self.assertEqual(g1["dr4_table"], "nss_two_body_orbit", comp)
            self.check(comp, pick(self.tb, sid, g1["dr4_solution_type"]), args)

    def test_pi_men_b_supplementary_table(self):
        comp, sid, *args = PIMEN
        cands = [r for r in self.supp if r["source_id"] == str(sid)]
        self.assertEqual(sorted(r["solution_type"] for r in cands), ["Orbital", "OrbitalAlternative"])
        best = min(cands, key=lambda r: abs(num(r["period"]) - args[0]))  # pick_orbit: closest period
        self.assertEqual(best["solution_type"], "OrbitalAlternative")
        g1 = grade_rows("xiao26_h1", comp)[0]
        self.assertEqual(g1["dr4_table"], "nss_two_body_orbit_supp")
        self.assertEqual(g1["dr4_solution_type"], "OrbitalAlternative")
        self.assertEqual(g1["status_frozen"], "GRADED")          # the Alternative row carries Thiele-Innes elements
        self.assertTrue(all(x is not None for x in ti(best)))
        self.check(comp, best, args)
        p4, di4, z_di, a0, m2, z_m = xiao_grade(best, *args)
        self.assertAlmostEqual(di4, 26.66, delta=0.01)
        self.assertAlmostEqual(z_di, -1.601, delta=0.005)
        self.assertAlmostEqual(m2, 10.837, delta=0.01)
        self.assertAlmostEqual(z_m, -0.498, delta=0.005)         # rms Thiele-Innes error 0.132 mas -> sigma floor 0.10 applies
        errs = ti_err(best)
        self.assertAlmostEqual(math.sqrt(sum(e * e for e in errs) / 4.0), 0.1321, delta=0.001)
        # the other (Campbell-only 'Orbital') row gives the same answer within errors
        other = pick(cands, sid, "Orbital")
        _, di4b, z_dib, _, m2b, z_mb = xiao_grade(other, *args)
        self.assertAlmostEqual(di4b, 26.17, delta=0.01)
        self.assertAlmostEqual(m2b, 10.90, delta=0.01)
        self.assertLess(abs(z_dib), 2.0)
        self.assertLess(abs(z_mb), 2.0)
        # sin i mass from the RV minimum mass (10.02 M_J, Huang et al. 2018) lands between the two
        self.assertAlmostEqual(10.02 / math.sin(math.radians(num(best["inclination"]))), 11.21, delta=0.01)

    def test_strict_frozen_status(self):
        """pick_orbit takes the astrometric row whose period is closest to Xiao's; DR4 'Orbital' rows carry no
        Thiele-Innes elements, so two of the six main-table systems are NO_THIELE_INNES under the rules exactly
        as frozen. pi Men b's closest-period row (supplementary table) carries Thiele-Innes elements: GRADED."""
        strict = {}
        for comp, (sid, px, *_rest) in XIAO.items():
            cands = [r for r in self.tb if r["source_id"] == str(sid)]
            best = min(cands, key=lambda r: abs(num(r["period"]) - px))
            strict[comp] = "GRADED" if all(x is not None for x in ti(best)) else "NO_THIELE_INNES"
            self.assertEqual(grade_rows("xiao26_h1", comp)[0]["status_frozen"], strict[comp], comp)
        self.assertEqual(sorted(c for c, s in strict.items() if s == "NO_THIELE_INNES"), ["TOI-1736 c", "WASP-81 c"])
        graded = [r for r in grade_rows("xiao26_h1") if r["status_frozen"] == "GRADED"]
        self.assertEqual(len(graded), 5)                                        # 4 main-table + pi Men b
        self.assertEqual(sum(1 for r in graded if abs(num(r["z"])) > 2.0), 0)   # H2: none beyond 2 sigma
        self.assertEqual(sum(1 for r in grade_rows("xiao26_h1") if r["grade"] == "CONSISTENT"), 7)
        self.assertEqual(sum(1 for r in grade_rows("xiao26_h4") if r["grade"] == "CONSISTENT"), 7)

    def test_hd73344_other_period(self):
        r = pick(rows("nss_multiple_orbits_rows.csv"), 666427539629086976)
        self.assertGreater(abs(num(r["period"]) - 5849.0), max(0.25 * 5849.0, 3.0 * num(r["period_error"])))
        self.assertEqual(grade_rows("xiao26_h1", "HD 73344 d")[0]["status_frozen"], "OTHER_PERIOD")

    def test_no_other_xiao_hosts_have_orbits(self):
        ids = {r["source_id"] for r in self.tb if r["sample"] == "xiao26"}
        self.assertEqual(ids, {str(v[0]) for v in XIAO.values()})
        ids_supp = {r["source_id"] for r in self.supp if r["sample"] == "xiao26"}
        self.assertEqual(ids_supp, {str(PIMEN[1])})
        self.assertEqual(len(ids | ids_supp), 7)                                 # 7 of 19 hosts (expected 4-7)


class FGSTests(unittest.TestCase):
    """fgsgrade by hand."""

    def test_ups_and_d_refuted(self):
        r = pick(rows("nss_two_body_orbit_supp_rows.csv"), 348020482735930112)
        self.assertEqual(r["solution_type"], "Orbital")
        self.assertEqual(r["solution_id"], "4329406000974479425")
        self.assertTrue(all(x is None for x in ti(r)))                      # read 15:25 UTC: Orbital rows carry no Thiele-Innes
        per, plx = 1281.507, num(r["parallax"])
        p4, sp4 = num(r["period"]), num(r["period_error"])
        self.assertTrue(same_companion_fgs(p4, per, sp4))
        self.assertAlmostEqual(abs(p4 - per), 34.32, delta=0.01)
        a0, s_a0 = num(r["semi_major_axis"]), num(r["semi_major_axis_error"])
        a0_fgs = a0_dark(plx, 1.31, 10.25, per)
        a0_edge = a0_dark(plx, 1.31, 4.33, per)
        R = a0 / a0_fgs
        self.assertAlmostEqual(a0_fgs, 1.3945, delta=0.001)
        self.assertAlmostEqual(a0_edge, 0.5908, delta=0.001)
        self.assertAlmostEqual(R, 0.3824, delta=0.001)
        self.assertAlmostEqual(a0_edge / a0_fgs, 0.4237, delta=0.001)
        self.assertAlmostEqual((a0 - s_a0) / a0_fgs, 0.3350, delta=0.001)
        self.assertAlmostEqual((a0 + s_a0) / a0_fgs, 0.4298, delta=0.001)
        self.assertAlmostEqual((a0 + 3 * s_a0) / a0_fgs, 0.5245, delta=0.001)
        self.assertLess((a0 + 3 * s_a0) / a0_fgs, 0.60)                   # refuted even at a0 + 3 sigma
        self.assertEqual(rgrade(R), "FGS_REFUTED")
        inc = num(r["inclination"])
        self.assertAlmostEqual(fold(inc), 79.58, delta=0.01)
        self.assertGreater((fold(inc) - 23.758) / num(r["inclination_error"]), 7.0)
        m_dr4 = m2_from_a0(a0, plx, per, 1.31) / MJ
        self.assertAlmostEqual(m_dr4, 3.907, delta=0.02)
        self.assertAlmostEqual(4.33 / math.sin(math.radians(inc)), 4.40, delta=0.01)
        g = grade_rows("fgs_r", "ups And d")[0]
        self.assertEqual(g["dr4_table"], "nss_two_body_orbit_supp")
        self.assertAlmostEqual(num(g["dr4_value"]), R, delta=0.001)
        self.assertAlmostEqual(num(g["p_dr4_d"]), p4, delta=0.001)
        self.assertEqual(g["grade"], "FGS_REFUTED")
        self.assertEqual(g["status_frozen"], "NO_THIELE_INNES")           # Orbital rows carry Campbell elements only
        with open(os.path.join(D, "ups_and_d_fgs.json"), encoding="utf-8") as fh:
            j = json.load(fh)
        for key, val in (("R", R), ("a0_fgs_mas", a0_fgs), ("a0_rv_edge_on_mas", a0_edge),
                         ("R_edge_on", a0_edge / a0_fgs), ("R_at_a0_plus_3sigma", (a0 + 3 * s_a0) / a0_fgs)):
            self.assertAlmostEqual(j[key], val, delta=0.001, msg=key)
        self.assertAlmostEqual(j["dr4_mass_mj_dark_companion_from_a0"], m_dr4, delta=0.02)
        self.assertAlmostEqual(j["inc_dr4_folded_deg"], fold(inc), delta=0.01)
        self.assertEqual(j["grade"], "FGS_REFUTED")
        self.assertEqual(j["a0_dr4_mas"], a0)
        self.assertEqual(j["period_dr4_d"], p4)

    def test_ups_and_c_other_period(self):
        r = pick(rows("nss_multiple_orbits_rows.csv"), 348020482735930112)
        self.assertEqual(r["dr4_table"], "nss_multiple_orbits_supp")
        p4 = num(r["period"])
        self.assertFalse(same_companion_fgs(p4, 240.9402, num(r["period_error"])))
        supp = pick(rows("nss_two_body_orbit_supp_rows.csv"), 348020482735930112)
        self.assertFalse(same_companion_fgs(num(supp["period"]), 240.9402, num(supp["period_error"])))
        g = grade_rows("fgs_r", "ups And c")[0]
        self.assertEqual(g["status_frozen"], "OTHER_PERIOD")
        self.assertEqual(g["grade"], "UNGRADED")
        a0, inc = a0_inc(*ti(r))
        self.assertAlmostEqual(a0, num(r["semi_major_axis"]), places=4)
        m_implied = m2_from_a0(a0, num(r["parallax"]), p4, 1.31) / MJ
        self.assertAlmostEqual(m_implied, 239.0, delta=3.0)                 # a 0.23 Msun companion in 1.9 d: excluded by RVs

    def test_hd202206_b_refuted_both_rows(self):
        """Strict pick: the astrometric row with Thiele-Innes elements whose period is closest to 256.33 d is the
        OrbitalAlternativeJerk row (254.19 d) of nss_multiple_orbits; the AstroSpectroSB1 row (253.93 d) of
        nss_two_body_orbit has Campbell elements only. Both give R < 0.60."""
        j = pick(rows("nss_multiple_orbits_rows.csv"), 6832155218215202944)
        s = pick(rows("nss_two_body_orbit_rows.csv"), 6832155218215202944)
        self.assertEqual(j["solution_type"], "OrbitalAlternativeJerk")
        self.assertEqual(j["dr4_table"], "nss_multiple_orbits")
        self.assertEqual(s["solution_type"], "AstroSpectroSB1")
        self.assertTrue(all(x is None for x in ti(s)))
        per = 256.33
        pj, ps = num(j["period"]), num(s["period"])
        self.assertLess(abs(pj - per), abs(ps - per))                       # Jerk row is the closest in period
        self.assertTrue(same_companion_fgs(pj, per, num(j["period_error"])))
        self.assertTrue(same_companion_fgs(ps, per, num(s["period_error"])))
        # strict (Thiele-Innes) row
        a0j, incj = a0_inc(*ti(j))
        self.assertAlmostEqual(a0j, num(j["semi_major_axis"]), places=4)
        self.assertAlmostEqual(incj, num(j["inclination"]), delta=0.01)
        plxj = num(j["parallax"])
        a0_fgs_j = a0_dark(plxj, 1.07, 93.6, per)
        Rj = a0j / a0_fgs_j
        self.assertAlmostEqual(a0_fgs_j, 1.3977, delta=0.001)
        self.assertAlmostEqual(Rj, 0.2655, delta=0.001)
        self.assertEqual(rgrade(Rj), "FGS_REFUTED")
        self.assertAlmostEqual(m2_from_a0(a0j, plxj, per, 1.07) / MJ, 23.89, delta=0.02)
        self.assertAlmostEqual(fold(incj), 58.08, delta=0.01)
        # Campbell-only row
        a0s, plxs = num(s["semi_major_axis"]), num(s["parallax"])
        a0_fgs_s = a0_dark(plxs, 1.07, 93.6, per)
        Rs = a0s / a0_fgs_s
        self.assertAlmostEqual(a0_fgs_s, 1.3994, delta=0.001)
        self.assertAlmostEqual(Rs, 0.2216, delta=0.001)
        self.assertEqual(rgrade(Rs), "FGS_REFUTED")
        self.assertAlmostEqual(m2_from_a0(a0s, plxs, per, 1.07) / MJ, 19.89, delta=0.02)
        self.assertAlmostEqual(fold(num(s["inclination"])), 58.73, delta=0.01)
        g = grade_rows("fgs_r", "HD 202206 B")[0]
        self.assertEqual(g["dr4_table"], "nss_multiple_orbits")
        self.assertEqual(g["dr4_solution_type"], "OrbitalAlternativeJerk")
        self.assertAlmostEqual(num(g["dr4_value"]), Rj, delta=0.001)
        self.assertEqual(g["grade"], "FGS_REFUTED")
        self.assertEqual(g["status_frozen"], "GRADED")

    def test_hd128311_no_orbit(self):
        for name in ("nss_two_body_orbit_rows.csv", "nss_two_body_orbit_supp_rows.csv", "nss_multiple_orbits_rows.csv"):
            self.assertEqual([r for r in rows(name) if r["source_id"] == "1176209886733406592"], [])
        self.assertEqual(grade_rows("fgs_r", "HD 128311 c")[0]["status_frozen"], "NO_ORBIT")

    def test_expectations_scored(self):
        """Frozen expectations (AMENDMENT v0.8.0 / playbook 2026-12-01): ups And d lean FGS_REFUTED, HD 202206 FGS_REFUTED."""
        self.assertEqual(grade_rows("fgs_r", "ups And d")[0]["grade"], "FGS_REFUTED")
        self.assertEqual(grade_rows("fgs_r", "HD 202206 B")[0]["grade"], "FGS_REFUTED")


if __name__ == "__main__":
    unittest.main()
