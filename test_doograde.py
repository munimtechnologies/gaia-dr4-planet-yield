# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Offline tests for doograde.py (frozen 2026-11-30, before Gaia DR4). Made with AI agents working in MV2's name."""
import math
import os
import unittest

import doograde as d
from fenggrade import MJ_MSUN

HERE = os.path.dirname(os.path.abspath(__file__))


class TestPhysics(unittest.TestCase):
    def test_g_pred_unit(self):
        # 1 M_sun at 1 au seen at 1 mas parallax: 4 pi^2 mas/yr^2
        self.assertAlmostEqual(d.g_pred(1.0 / MJ_MSUN, 1.0, 1.0), 4 * math.pi ** 2, places=9)

    def test_g_pred_hd20794(self):
        # 1.4 M_J at 8.3 au, parallax 165.524 mas -> about 0.1268 mas/yr^2 (hand computed)
        self.assertAlmostEqual(d.g_pred(1.4, 8.3, 165.5242095575573), 0.1268, places=3)

    def test_predicted_orbit_hip5763(self):
        p_d, a0 = d.predicted_orbit(7.0, 2.5, 0.75, 31.23692789096664)
        self.assertTrue(1650 < p_d < 1670, p_d)       # hand: 1659.7 d
        self.assertTrue(0.68 < a0 < 0.70, a0)         # hand: 0.690 mas


class TestFlags(unittest.TestCase):
    def test_acceleration_flags(self):
        f, why = d.is_flagged([{"nss_solution_type": "Acceleration7"}], [])
        self.assertTrue(f)

    def test_orbit_flags(self):
        f, _ = d.is_flagged([], [{"nss_solution_type": "Orbital", "period": "1700"}])
        self.assertTrue(f)

    def test_spectroscopic_only_not_flagged(self):
        f, _ = d.is_flagged([], [{"nss_solution_type": "SB1", "period": "1700"}])
        self.assertFalse(f)

    def test_known_planet_orbit_excluded(self):
        f, why = d.is_flagged([], [{"nss_solution_type": "Orbital", "period": "31.0"}], known_periods=[30.014])
        self.assertFalse(f)
        self.assertTrue(why[0].startswith("excluded"))

    def test_nothing(self):
        self.assertFalse(d.is_flagged([], [])[0])


class TestH1(unittest.TestCase):
    def test_binom(self):
        self.assertAlmostEqual(d.binom_sf(2, 3, 0.5), 0.5, places=12)
        self.assertEqual(d.binom_sf(0, 29, 0.1), 1.0)
        self.assertAlmostEqual(d.binom_sf(10, 10, 0.1), 1e-10, places=15)

    def test_confirms_most(self):
        self.assertEqual(d.grade_h1(16, 29, 2000, 20000)["grade"], "DR4_CONFIRMS_MOST")

    def test_forced_miss(self):
        g = d.grade_h1(3, 29, 2000, 20000)
        self.assertEqual(g["grade"], "DR4_DOES_NOT_SUPPORT")
        self.assertAlmostEqual(g["p_one_sided"], 0.565, places=2)   # hand: 1 - 0.435

    def test_ungradable(self):
        self.assertEqual(d.grade_h1(10, 19, 2000, 20000)["grade"], "UNGRADABLE")
        self.assertEqual(d.grade_h1(10, 29, 50, 500)["grade"], "UNGRADABLE")


def face_on_orbit(a0, period):
    return {"nss_solution_type": "Orbital", "period": str(period), "parallax": "31.23692789096664",
            "parallax_error": "0.02", "a_thiele_innes": str(a0), "b_thiele_innes": "0", "f_thiele_innes": "0",
            "g_thiele_innes": str(a0), "a_thiele_innes_error": "0.01", "b_thiele_innes_error": "0.01",
            "f_thiele_innes_error": "0.01", "g_thiele_innes_error": "0.01"}


class TestH2(unittest.TestCase):
    def test_hit(self):
        p_d, a0 = d.predicted_orbit(7.0, 2.5, 0.75, 31.23692789096664)
        g = d.grade_h2([face_on_orbit(a0, p_d)], [])
        self.assertEqual(g["grade"], "CONSISTENT")
        self.assertAlmostEqual(g["m2_dr4_mj"], 7.0, places=2)
        self.assertTrue(g["a_inside_68pct"])

    def test_forced_miss(self):
        p_d, a0 = d.predicted_orbit(7.0, 2.5, 0.75, 31.23692789096664)
        g = d.grade_h2([face_on_orbit(4 * a0, p_d)], [])
        self.assertEqual(g["grade"], "INCONSISTENT")

    def test_inner_planet_orbit_ignored(self):
        g = d.grade_h2([face_on_orbit(0.01, 30.0)], [{"nss_solution_type": "Acceleration7"}])
        self.assertEqual(g["grade"], "ACCELERATION_ONLY")

    def test_not_flagged(self):
        self.assertEqual(d.grade_h2([], [])["grade"], "NOT_FLAGGED")


class TestH3(unittest.TestCase):
    def test_tracks(self):
        g = d.grade_h3([5, 6, 7, 8], [1, 2, 3, 4], n_perm=2000)
        self.assertEqual(g["auc"], 1.0)
        self.assertEqual(g["grade"], "STRENGTH_TRACKS")       # exact p = 1/70

    def test_forced_miss(self):
        self.assertEqual(d.grade_h3([1, 2, 3, 4], [5, 6, 7, 8], n_perm=2000)["grade"], "STRENGTH_DOES_NOT_TRACK")

    def test_not_testable(self):
        self.assertEqual(d.grade_h3([1, 2], [3, 4, 5])["grade"], "NOT_TESTABLE")


class TestSample(unittest.TestCase):
    def setUp(self):
        self.c = d.load_candidates(os.path.join(HERE, "doo26_candidates.csv"))

    def test_frozen_sample(self):
        self.assertEqual(len(self.c), 29)
        self.assertEqual(len({r["hip"] for r in self.c}), 29)
        self.assertEqual(len({r["dr3_source_id"] for r in self.c}), 29)
        self.assertEqual(sum(int(r["rv_trend"]) for r in self.c), 8)
        self.assertTrue(all(float(r["parallax_dr3_mas"]) > 10 for r in self.c))

    def test_table(self):
        t = {r["hip"]: r for r in d.candidate_table(self.c)}
        self.assertAlmostEqual(t[15510]["g_pred_mas_yr2"], 0.1268, places=3)
        self.assertTrue(1650 < t[5763]["period_pred_yr"] * 365.25 < 1670)


if __name__ == "__main__":
    unittest.main()
