# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Offline tests of fenggrade (AMENDMENT-2026-11-30-feng22-masses.md). Made with AI agents working in MV2's name."""
import math
import unittest

import fenggrade as fg

HD81040 = {"companion": "HD 81040 b", "hip": "46076", "per_d": "1006.0", "inc_deg": "88.773", "mc_mj": "6.768",
           "e_mc": "0.861", "E_mc": "1.101", "a_au": "1.988"}
# Gaia DR3 nss_two_body_orbit row of HD 81040 (source_id 637329067477530368), read by hand from Gaia@AIP on
# 2026-11-30: the positive control of the Thiele-Innes route.
DR3_81040 = {"source_id": "637329067477530368", "nss_solution_type": "OrbitalTargetedSearchValidated",
             "period": "850.837877194949", "period_error": "112.527145",
             "a_thiele_innes": "0.1958971082152419", "b_thiele_innes": "-0.0639336394165116",
             "f_thiele_innes": "-0.32440685607660497", "g_thiele_innes": "-0.12814041860001074",
             "parallax": "29.00676116818585"}


def synth_orbit(comp, k=1.0, plx=20.0, inc=60.0, sid="1"):
    """A DR4-like astrometric orbit row for a companion of k times Feng's mass (omega = Omega = 0)."""
    per = float(comp["per_d"])
    m1 = fg.feng_host_mass(float(comp["a_au"]), per, float(comp["mc_mj"]))
    m2 = k * float(comp["mc_mj"]) * fg.MJ_MSUN
    a_rel = (m1 + m2) ** (1 / 3) * (per / fg.YEAR_D) ** (2 / 3)
    a0 = plx * a_rel * m2 / (m1 + m2)
    return {"source_id": sid, "nss_solution_type": "Orbital", "period": str(per), "parallax": str(plx),
            "a_thiele_innes": repr(a0), "b_thiele_innes": "0", "f_thiele_innes": "0",
            "g_thiele_innes": repr(a0 * math.cos(math.radians(inc)))}


class TestFengGrade(unittest.TestCase):
    def test_host_mass_from_feng_orbit(self):
        self.assertAlmostEqual(fg.feng_host_mass(1.988, 1006.0, 6.768), 1.02924, places=4)

    def test_thiele_innes_dr3_control(self):
        a0, inc = fg.thiele_innes_a0_inc(0.1958971082152419, -0.0639336394165116, -0.32440685607660497,
                                         -0.12814041860001074)
        self.assertAlmostEqual(a0, 0.38746, delta=5e-4)
        self.assertAlmostEqual(inc, 107.79, delta=0.15)

    def test_m2_dr3_control(self):
        m2 = fg.m2_from_a0(0.38746, 29.00676, 850.8379, 1.029237) / fg.MJ_MSUN
        self.assertAlmostEqual(m2, 8.156, delta=0.05)

    def test_round_trip(self):
        m1, mc, a, per, plx = 0.9, 12.0, 2.5, 1500.0, 30.0
        a0 = fg.predicted_a0(plx, a * ((m1 + mc * fg.MJ_MSUN) ** (1 / 3) * (per / fg.YEAR_D) ** (2 / 3)) / a,
                             mc, m1)
        self.assertAlmostEqual(fg.m2_from_a0(a0, plx, per, m1) / fg.MJ_MSUN, mc, delta=1e-6 * mc)

    def test_face_on_thiele_innes(self):
        a0, inc = fg.thiele_innes_a0_inc(1.0, 0.0, 0.0, 1.0)
        self.assertAlmostEqual(a0, 1.0)
        self.assertAlmostEqual(inc, 0.0, delta=1e-6)

    def test_grade_one_consistent_and_inconsistent(self):
        ok = fg.grade_one(HD81040, [synth_orbit(HD81040, 1.0)], [], None)
        self.assertEqual(ok["status"], "GRADED")
        self.assertTrue(ok["consistent"])
        self.assertAlmostEqual(ok["m2_dr4_mj"], 6.768, delta=0.01)
        bad = fg.grade_one(HD81040, [synth_orbit(HD81040, 3.0)], [], None)
        self.assertFalse(bad["consistent"])
        self.assertGreater(bad["ln_ratio_dr4_over_feng"], 0)

    def test_dr3_control_row(self):
        # DR3's 851 d orbit is within 20% of Feng's 1006 d: graded as a demonstration, consistent.
        rec = fg.grade_one(HD81040, [DR3_81040], [], None)
        self.assertEqual(rec["status"], "GRADED")
        self.assertTrue(rec["consistent"])

    def test_other_period_and_sb1(self):
        o = synth_orbit(HD81040)
        o["period"] = "700"
        self.assertEqual(fg.grade_one(HD81040, [o], [], None)["status"], "OTHER_PERIOD")
        s = synth_orbit(HD81040)
        s["nss_solution_type"] = "SB1"
        self.assertEqual(fg.grade_one(HD81040, [s], [], None)["status"], "NO_ORBIT")
        t = synth_orbit(HD81040)
        del t["a_thiele_innes"]
        self.assertEqual(fg.grade_one(HD81040, [t], [], None)["status"], "NO_THIELE_INNES")

    def test_pick_closest_period(self):
        far, near = synth_orbit(HD81040), synth_orbit(HD81040)
        far["period"] = "300"
        self.assertEqual(fg.pick_orbit([far, near], 1006.0)["period"], near["period"])

    @staticmethod
    def recs(n_ok, n_low, n_high=0):
        out = [{"status": "GRADED", "consistent": True, "ln_ratio_dr4_over_feng": 0.0, "companion": "x",
                "inc_feng_deg": 80.0, "inc_dr4_deg": 80.0, "m2_dr4_mj": 1, "mc_feng_mj": 1}] * n_ok
        out += [{"status": "GRADED", "consistent": False, "ln_ratio_dr4_over_feng": 1.0, "companion": "y",
                 "inc_feng_deg": 2.0, "inc_dr4_deg": 40.0, "m2_dr4_mj": 3, "mc_feng_mj": 1}] * n_low
        out += [{"status": "GRADED", "consistent": False, "ln_ratio_dr4_over_feng": -1.0, "companion": "z",
                 "inc_feng_deg": 80.0, "inc_dr4_deg": 80.0, "m2_dr4_mj": 1, "mc_feng_mj": 3}] * n_high
        return out + [{"status": "NO_ORBIT"}]

    def test_grade_forced_miss(self):
        g = fg.grade_all(self.recs(1, 5))
        self.assertEqual(g["grade"], "FENG22_MASSES_FAIL")
        self.assertEqual(g["direction"], "FENG_TOO_LOW")
        self.assertEqual(len(g["face_on_subset"]), 5)
        self.assertEqual(g["status_counts"]["NO_ORBIT"], 1)

    def test_grade_hold_mixed_too_few(self):
        self.assertEqual(fg.grade_all(self.recs(8, 1, 1))["grade"], "FENG22_MASSES_HOLD")
        self.assertEqual(fg.grade_all(self.recs(3, 1, 2))["grade"], "FENG22_MASSES_MIXED")
        self.assertEqual(fg.grade_all(self.recs(3, 1))["grade"], "TOO_FEW_TO_GRADE")
        self.assertEqual(fg.grade_all(self.recs(3, 2, 3))["direction"], "NO_DIRECTION")
        self.assertEqual(fg.grade_all(self.recs(3, 0, 3))["direction"], "FENG_TOO_HIGH")


if __name__ == "__main__":
    unittest.main()
