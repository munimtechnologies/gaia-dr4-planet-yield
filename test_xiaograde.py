# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Offline tests for xiaograde.py (frozen 2026-11-30, before Gaia DR4). Made with AI agents working in MV2's name."""
import os
import unittest

import xiaograde as x

HERE = os.path.dirname(os.path.abspath(__file__))
PIMEN = {"companion": "HD 39091 b", "dr3_source_id": "4623036865373793408", "parallax_dr3_mas": "54.682509087903306",
         "p_d": "2088.79", "m_mj": "11.39", "m_up": "0.50", "m_lo": "0.47", "a_au": "3.237", "inc_deg": "57.2",
         "di_deg": "32.8", "di_up": "2.8", "di_lo": "3.2"}
PIMEN_M1 = x.implied_host_mass(3.237, 2088.79, 11.39)
PIMEN_A0 = x.predicted_a0(54.682509087903306, 3.237, 11.39, PIMEN_M1)


def orbit(a0, inc, period, Omega=30.0, omega=100.0, err=0.01, sol="Orbital", plx="54.682509087903306"):
    A, B, F, G = x.campbell_to_thiele_innes(a0, inc, Omega, omega)
    row = {"nss_solution_type": sol, "period": str(period), "period_error": "5", "parallax": plx,
           "parallax_error": "0.02"}
    for k, v in zip("abfg", (A, B, F, G)):
        row[k + "_thiele_innes"] = repr(v)
        row[k + "_thiele_innes_error"] = str(err)
    return row


class TestPhysics(unittest.TestCase):
    def test_host_mass_pimen(self):
        self.assertTrue(1.02 < PIMEN_M1 < 1.033, PIMEN_M1)       # hand: 1.0262

    def test_a0_pimen(self):
        self.assertTrue(1.83 < PIMEN_A0 < 1.88, PIMEN_A0)        # hand: 1.856 mas

    def test_roundtrip_inclination(self):
        for inc, O, w in ((57.2, 30.0, 100.0), (122.0, 250.0, 10.0), (90.0, 0.0, 0.0), (5.0, 80.0, 300.0)):
            a0, i = x.thiele_innes_a0_inc(*x.campbell_to_thiele_innes(1.3, inc, O, w))
            self.assertAlmostEqual(a0, 1.3, places=9)
            self.assertAlmostEqual(i, inc, places=6)

    def test_real_dr3_row(self):
        # Gaia DR3 nss_two_body_orbit, source_id 4071681846220462464 (Orbital, P = 1143.1 d), read 2026-11-30 from
        # Gaia@AIP. Hand computation: a0 = 6.0492 mas, cos i = -0.31038, i = 108.08 deg, dI = 18.08 deg.
        a0, inc = x.thiele_innes_a0_inc(2.8194328632767403, 0.37825268681304064, 4.505845800359713,
                                        -3.42387427039966)
        self.assertAlmostEqual(a0, 6.0492, places=3)
        self.assertAlmostEqual(inc, 108.08, delta=0.05)
        self.assertAlmostEqual(x.delta_i(inc), 18.08, delta=0.05)

    def test_delta_i_convention_free(self):
        self.assertAlmostEqual(x.delta_i(57.2), x.delta_i(180 - 57.2), places=12)
        self.assertEqual(x.delta_i(90.0), 0.0)

    def test_pdfs_normalised(self):
        for pdf in (x.rayleigh_pdf, x.isotropic_pdf):
            tot, t = 0.0, 0.05
            while t < 90.0:
                tot += pdf(t) * 0.1
                t += 0.1
            self.assertAlmostEqual(tot, 1.0, places=3)

    def test_mc_sigma(self):
        ti = list(x.campbell_to_thiele_innes(PIMEN_A0, 57.2, 30.0, 100.0))
        s = x.di_sigma_mc(ti, [0.05] * 4, n=2000)
        self.assertTrue(1.0 <= s < 10.0, s)
        self.assertIsNone(x.di_sigma_mc(ti, [None] * 4))


class TestOne(unittest.TestCase):
    def test_hit(self):
        r = x.grade_one(PIMEN, [orbit(PIMEN_A0, 57.2, 2088.79)])
        self.assertEqual(r["status"], "GRADED")
        self.assertEqual(r["grade_di"], "CONSISTENT")
        self.assertAlmostEqual(r["di_dr4_deg"], 32.8, places=1)
        self.assertAlmostEqual(r["m2_dr4_mj"], 11.39, places=2)
        self.assertEqual(r["grade_mass"], "CONSISTENT")

    def test_flipped_convention_still_hit(self):
        r = x.grade_one(PIMEN, [orbit(PIMEN_A0, 180 - 57.2, 2088.79)])
        self.assertEqual(r["grade_di"], "CONSISTENT")

    def test_forced_miss_edge_on(self):
        r = x.grade_one(PIMEN, [orbit(PIMEN_A0, 90.0, 2088.79)])
        self.assertEqual(r["grade_di"], "INCONSISTENT")
        self.assertLess(r["z_di"], -3)

    def test_forced_miss_mass(self):
        r = x.grade_one(PIMEN, [orbit(4 * PIMEN_A0, 57.2, 2088.79)])
        self.assertEqual(r["grade_mass"], "INCONSISTENT")
        self.assertEqual(r["grade_di"], "CONSISTENT")

    def test_closest_period_chosen(self):
        r = x.grade_one(PIMEN, [orbit(0.05, 90.0, 6.27), orbit(PIMEN_A0, 57.2, 2000.0)])
        self.assertEqual(r["status"], "GRADED")
        self.assertEqual(r["p_dr4_d"], 2000.0)

    def test_other_period(self):
        self.assertEqual(x.grade_one(PIMEN, [orbit(0.5, 57.2, 500.0)])["status"], "OTHER_PERIOD")

    def test_spectroscopic_only(self):
        self.assertEqual(x.grade_one(PIMEN, [{"nss_solution_type": "SB1", "period": "2088"}])["status"], "NO_ORBIT")
        self.assertEqual(x.grade_one(PIMEN, [])["status"], "NO_ORBIT")


def fake(z):
    return {"status": "GRADED", "z_di": z, "grade_di": x.zgrade(z)}


class TestPopulation(unittest.TestCase):
    def test_h2_hold(self):
        self.assertEqual(x.grade_h2([fake(0.5)] * 4 + [fake(2.5)])["grade"], "XIAO_INCLINATIONS_HOLD")

    def test_h2_forced_miss(self):
        g = x.grade_h2([fake(5.0)] * 5)
        self.assertEqual(g["grade"], "XIAO_INCLINATIONS_FAIL")
        self.assertEqual(g["counts"]["INCONSISTENT"], 5)

    def test_h2_too_few(self):
        self.assertEqual(x.grade_h2([fake(0.1)] * 2 + [{"status": "NO_ORBIT"}])["grade"], "TOO_FEW_TO_GRADE")

    def test_binom(self):
        self.assertAlmostEqual(x.binom_sf(1, 5, 0.0455), 1 - 0.9545 ** 5, places=12)

    def test_h3_coplanar(self):
        g = x.grade_h3([(10, 1), (15, 1), (12, 1), (20, 1), (8, 1)])   # hand, no smearing: ln B = 3.49
        self.assertEqual(g["grade"], "COPLANAR_FAVOURED")
        self.assertTrue(3.0 < g["ln_bayes_rayleigh_over_isotropic"] < 4.0, g)

    def test_h3_forced_miss(self):
        self.assertEqual(x.grade_h3([(60, 1), (70, 1), (45, 1), (80, 1)])["grade"], "ISOTROPIC_FAVOURED")

    def test_h3_too_few(self):
        self.assertEqual(x.grade_h3([(10, 1)])["grade"], "TOO_FEW_TO_GRADE")


class TestSample(unittest.TestCase):
    def setUp(self):
        self.s = x.load_sample(os.path.join(HERE, "xiao26_sample.csv"))

    def test_frozen(self):
        self.assertEqual(len(self.s), 19)
        self.assertEqual(len({r["dr3_source_id"] for r in self.s}), 19)
        self.assertEqual(len({r["companion"] for r in self.s}), 19)

    def test_di_matches_inclination(self):
        for r in self.s:
            self.assertAlmostEqual(float(r["di_deg"]), abs(90 - float(r["inc_deg"])), places=6, msg=r["companion"])

    def test_host_masses_plausible(self):
        for r in self.s:
            m1 = x.implied_host_mass(float(r["a_au"]), float(r["p_d"]), float(r["m_mj"]))
            self.assertTrue(0.6 < m1 < 1.45, (r["companion"], m1))

    def test_grade_all_runs(self):
        out = x.grade_all(self.s, {"4623036865373793408": [orbit(PIMEN_A0, 57.2, 2088.79)]})
        self.assertEqual(sum(1 for r in out["records"] if r["status"] == "GRADED"), 1)
        self.assertEqual(out["h2"]["grade"], "TOO_FEW_TO_GRADE")


if __name__ == "__main__":
    unittest.main()
