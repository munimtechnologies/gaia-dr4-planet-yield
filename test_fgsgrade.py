# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests of fgsgrade (AMENDMENT-2026-12-01-hst-fgs-masses.md), including forced misses and a check against the
published ups And numbers. Made with AI agents working in MV2's name."""
import math
import os
import unittest

import fgsgrade as fg

HERE = os.path.dirname(os.path.abspath(__file__))
TARGETS = fg.load_targets(os.path.join(HERE, "fgs_targets.csv"))
T = {t["companion"]: t for t in TARGETS}


def ti_from_campbell(a0, inc, Om, om):
    """Gaia DR3 Thiele-Innes convention (same formulas as xiaograde.campbell_to_thiele_innes)."""
    i, O, w = (math.radians(x) for x in (inc, Om, om))
    A = a0 * (math.cos(w) * math.cos(O) - math.sin(w) * math.sin(O) * math.cos(i))
    B = a0 * (math.cos(w) * math.sin(O) + math.sin(w) * math.cos(O) * math.cos(i))
    F = -a0 * (math.sin(w) * math.cos(O) + math.cos(w) * math.sin(O) * math.cos(i))
    G = -a0 * (math.sin(w) * math.sin(O) - math.cos(w) * math.cos(O) * math.cos(i))
    return A, B, F, G


def comp(per, a0, inc, Om, om=40.0, plx=74.19, sol="Orbital", table="nss_two_body_orbit", k=0):
    A, B, F, G = ti_from_campbell(a0, inc, Om, om)
    return {"period": repr(per), "a_thiele_innes": repr(A), "b_thiele_innes": repr(B), "f_thiele_innes": repr(F),
            "g_thiele_innes": repr(G), "parallax": repr(plx), "nss_solution_type": sol, "_table": table,
            "_component": k}


def mod180_diff(a, b):
    return abs(((a - b + 90.0) % 180.0) - 90.0)


class TestGeometry(unittest.TestCase):
    def test_targets_frozen(self):
        self.assertEqual(sorted(T), ["HD 128311 c", "HD 202206 B", "HD 202206 c", "ups And c", "ups And d"])
        self.assertEqual(T["ups And c"]["mutual_with"], "ups And d")
        self.assertEqual(T["ups And d"]["mutual_with"], "ups And c")
        self.assertAlmostEqual(float(T["ups And c"]["fgs_inc_deg"]), 7.868)
        self.assertAlmostEqual(float(T["ups And d"]["fgs_mass_mj"]), 10.25)

    def test_campbell_round_trip(self):
        for a0, inc, Om, om in ((1.4, 23.758, 4.073, 252.991), (0.62, 7.868, 236.853, 247.66),
                                (0.3, 51.0, 100.0, 10.0), (2.0, 120.0, 170.0, 300.0)):
            a, i, O, w = fg.campbell(*ti_from_campbell(a0, inc, Om, om))
            self.assertAlmostEqual(a, a0, places=9)
            self.assertAlmostEqual(i, inc, places=6)
            self.assertLess(mod180_diff(O, Om), 1e-6)
            self.assertLess(mod180_diff(w, om), 1e-6)

    def test_mutual_inclination_reproduces_mcarthur(self):
        # McArthur et al. 2010: i_c 7.868, Omega_c 236.853, i_d 23.758, Omega_d 4.073 -> mutual 29.917 +- 1 deg.
        # Nodes enter modulo 180 deg, as Gaia gives them; one of the two values must be the published one.
        phis = fg.mutual_pair(7.868, 236.853 % 180.0, 23.758, 4.073)
        self.assertLess(min(abs(p - 29.917) for p in phis), 1.0)
        self.assertGreater(max(abs(p - 29.917) for p in phis), 5.0)
        self.assertEqual(fg.grade_mutual(phis, 29.917), "MUTUAL_CONSISTENT")

    def test_mutual_is_mirror_invariant(self):
        a = fg.mutual_pair(7.868, 56.853, 23.758, 4.073)
        b = fg.mutual_pair(180 - 7.868, (-56.853) % 180, 180 - 23.758, (-4.073) % 180)
        self.assertAlmostEqual(sorted(a)[0], sorted(b)[0], places=9)
        self.assertAlmostEqual(sorted(a)[1], sorted(b)[1], places=9)

    def test_grade_mutual_bands(self):
        self.assertEqual(fg.grade_mutual((5.0, 45.0), 29.9), "MUTUAL_INCONCLUSIVE")   # nearest is 15.1 deg away
        self.assertEqual(fg.grade_mutual((2.0, 70.0), 29.9), "MUTUAL_INCONSISTENT")
        self.assertEqual(fg.grade_mutual((), 29.9), "UNGRADED")

    def test_mass_round_trip(self):
        a0 = fg.a0_dark(74.19, 1.31, 10.25, 1281.507)
        self.assertAlmostEqual(fg.mass_from_a0(a0, 74.19, 1281.507, 1.31), 10.25, places=6)
        # sanity: the FGS orbit of ups And d is about 1.4 mas, of c about 0.62 mas
        self.assertAlmostEqual(a0, 1.40, delta=0.03)
        self.assertAlmostEqual(fg.a0_dark(74.19, 1.31, 13.98, 240.9402), 0.62, delta=0.02)

    def test_ratio_bands(self):
        self.assertEqual(fg.grade_ratio(1.0), "FGS_SUPPORTED")
        self.assertEqual(fg.grade_ratio(0.70), "FGS_SUPPORTED")
        self.assertEqual(fg.grade_ratio(0.65), "INCONCLUSIVE")
        self.assertEqual(fg.grade_ratio(0.59), "FGS_REFUTED")
        self.assertEqual(fg.grade_ratio(1.5), "INCONCLUSIVE")
        self.assertEqual(fg.grade_ratio(1.7), "FGS_REFUTED")
        self.assertEqual(fg.grade_ratio(None), "UNGRADED")


class TestGrading(unittest.TestCase):
    def fgs_orbit(self, name, inc=None, Om=None, **kw):
        t = T[name]
        per = float(t["period_d"])
        a0 = fg.a0_dark(74.19, float(t["host_mass_msun"]), float(t["fgs_mass_mj"]), per)
        return comp(per, a0, float(t["fgs_inc_deg"]) if inc is None else inc,
                    float(t["fgs_node_deg"] or 0) if Om is None else Om, **kw)

    def test_fgs_geometry_is_supported(self):
        r = fg.grade_one(T["ups And d"], [self.fgs_orbit("ups And d")])
        self.assertEqual(r["status"], "GRADED")
        self.assertAlmostEqual(r["R"], 1.0, places=6)
        self.assertEqual(r["grade"], "FGS_SUPPORTED")
        self.assertAlmostEqual(r["dr4_mass_mj"], 10.25, places=4)
        self.assertAlmostEqual(r["dr4_inc_folded_deg"], 23.758, places=5)

    def test_forced_miss_edge_on_orbit_refutes(self):
        t = T["ups And c"]
        per = float(t["period_d"])
        a0 = fg.a0_dark(74.19, 1.31, float(t["msini_mj"]), per)     # RV minimum mass, edge-on
        r = fg.grade_one(t, [comp(per * 1.01, a0, 88.0, 30.0)])
        self.assertEqual(r["status"], "GRADED")
        self.assertLess(r["R"], 0.2)
        self.assertEqual(r["grade"], "FGS_REFUTED")
        self.assertAlmostEqual(r["R"], r["R_edge_on"], places=6)

    def test_period_and_type_rules(self):
        t = T["ups And c"]
        self.assertEqual(fg.grade_one(t, [comp(500.0, 0.6, 8.0, 50.0)])["status"], "OTHER_PERIOD")
        self.assertEqual(fg.grade_one(t, [comp(241.0, 0.6, 8.0, 50.0, sol="SB1")])["status"], "NO_ORBIT")
        self.assertEqual(fg.grade_one(t, [])["status"], "NO_ORBIT")
        # the closest-period astrometric orbit is used: d's orbit does not grade c
        r = fg.grade_one(t, [self.fgs_orbit("ups And d"), self.fgs_orbit("ups And c", k=1,
                                                                            table="nss_multiple_orbits")])
        self.assertAlmostEqual(r["dr4_period_d"], 240.9402)

    def test_system_pair_and_headline(self):
        cs = [self.fgs_orbit("ups And d", table="nss_multiple_orbits", k=0),
              self.fgs_orbit("ups And c", table="nss_multiple_orbits", k=2)]
        recs, pairs = fg.grade_system([T["ups And c"], T["ups And d"]], cs)
        self.assertEqual([r["grade"] for r in recs], ["FGS_SUPPORTED", "FGS_SUPPORTED"])
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0]["pair"], ["ups And c", "ups And d"])
        self.assertEqual(pairs[0]["grade"], "MUTUAL_CONSISTENT")
        self.assertEqual(fg.headline(recs, "ups And"), "FGS_SUPPORTED")

    def test_forced_miss_coplanar_pair(self):
        cs = [self.fgs_orbit("ups And d", inc=80.0, Om=10.0, k=0, table="nss_multiple_orbits"),
              self.fgs_orbit("ups And c", inc=80.0, Om=10.0, k=2, table="nss_multiple_orbits")]
        recs, pairs = fg.grade_system([T["ups And c"], T["ups And d"]], cs)
        self.assertEqual(pairs[0]["grade"], "MUTUAL_INCONSISTENT")      # 0 or 160 deg, both far from 29.9

    def test_no_orbits_leave_the_pair_ungraded(self):
        recs, pairs = fg.grade_system([T["HD 202206 B"], T["HD 202206 c"]], [])
        self.assertEqual(len(pairs), 1)
        self.assertEqual(pairs[0]["grade"], "UNGRADED")
        self.assertEqual(fg.headline(recs, "HD 202206"), "NO_DR4_ORBIT")

    def test_only_one_orbit_leaves_the_pair_ungraded(self):
        recs, pairs = fg.grade_system([T["ups And c"], T["ups And d"]], [self.fgs_orbit("ups And d")])
        self.assertEqual([r["status"] for r in recs], ["OTHER_PERIOD", "GRADED"])
        self.assertEqual(pairs[0]["grade"], "UNGRADED")
        self.assertEqual(fg.headline(recs, "ups And"), "FGS_SUPPORTED")

    def test_headline_mixed(self):
        recs = [{"system": "S", "status": "GRADED", "grade": "FGS_SUPPORTED"},
                {"system": "S", "status": "GRADED", "grade": "FGS_REFUTED"}]
        self.assertEqual(fg.headline(recs, "S"), "MIXED")
        recs[1]["grade"] = "INCONCLUSIVE"
        self.assertEqual(fg.headline(recs, "S"), "INCONCLUSIVE")


if __name__ == "__main__":
    unittest.main()
