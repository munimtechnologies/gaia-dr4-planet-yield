# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Checks for betapic.py: the code must reproduce every hand-worked number in
results/betapic-dr4-2026-12-02/results.json from the raw DR4 rows (standard library only)."""
import json
import os
import unittest

import betapic

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results", "betapic-dr4-2026-12-02", "results.json")


class BetaPicTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = betapic.analyse()
        with open(RES) as f:
            cls.ref = json.load(f)

    def test_thiele_innes_reproduce_campbell(self):
        ti = self.out["ti_check"]
        self.assertAlmostEqual(ti["a0"], 0.7735869, delta=2e-4)
        self.assertAlmostEqual(ti["inclination"], 87.35094, delta=0.05)
        self.assertAlmostEqual(ti["omega_plus_Omega"], (251.0976 + 22.6465) % 360.0, delta=0.05)
        self.assertAlmostEqual(ti["omega_minus_Omega"], (251.0976 - 22.6465) % 360.0, delta=0.05)

    def test_branch_matches_gravity(self):
        b = self.out["branch"]
        self.assertAlmostEqual(b["Omega"], 22.6465, delta=0.01)
        self.assertAlmostEqual(b["omega_star"], 251.0976, delta=0.01)
        self.assertAlmostEqual(b["omega_star_lit"], 246.0, delta=1e-9)

    def test_z_scores_match_hand_values(self):
        for k, v in self.ref["z"].items():
            self.assertAlmostEqual(self.out["z"][k], v, delta=0.02, msg=k)
        self.assertEqual(self.out["n_compared"], 7)
        self.assertAlmostEqual(self.out["max_abs_z"], self.ref["max_abs_z"], delta=0.02)
        self.assertAlmostEqual(self.out["chi2_sum_z2"], self.ref["chi2_sum_z2"], delta=0.1)

    def test_every_element_within_two_sigma(self):
        for k, v in self.out["z"].items():
            self.assertLess(abs(v), 2.0, msg=k)

    def test_periastron_two_orbits_apart(self):
        t = self.out["t_periastron"]
        self.assertEqual(t["orbits_between"], 2)
        self.assertAlmostEqual(t["residual_days"], 3.841, delta=0.1)
        self.assertAlmostEqual(t["lit_jd"], 2459884.504, delta=0.01)
        self.assertAlmostEqual(t["dr4_jd"], 2457438.663, delta=0.01)
        self.assertAlmostEqual(t["lit_sigma_days"], 30.88, delta=0.05)

    def test_photocentre_and_masses(self):
        o, r = self.out, self.ref
        self.assertAlmostEqual(o["a0_predicted_from_gravity_mas"], r["a0_predicted_from_gravity_mas"], delta=0.002)
        self.assertAlmostEqual(o["a0_ratio_dr4_to_gravity"], r["a0_ratio_dr4_to_gravity"], delta=0.005)
        self.assertAlmostEqual(o["a0_ratio_err"], r["a0_ratio_err"], delta=0.005)
        for k in ("mass_c_dr4_only_mj", "mass_c_dr4_only_err_mj", "mass_c_with_gravity_a_mj",
                  "mass_c_with_gravity_a_err_mj", "mass_dr4_only_at_dpac_m1_mj", "dpac_nss_masses_supp_m2_mj"):
            self.assertAlmostEqual(o[k], r[k], delta=0.05, msg=k)
        self.assertAlmostEqual(o["z_mass_dr4_only_vs_lit"], r["z_mass_dr4_only_vs_lit"], delta=0.02)
        for got, want in zip(o["dpac_m2_range_mj"], r["dpac_m2_range_mj"]):
            self.assertAlmostEqual(got, want, delta=0.01)

    def test_our_mass_formula_reproduces_dr4_catalogue_mass(self):
        # Same formula at DR4's own host mass (m1 = 1.624) gives DR4's own m2 within 0.1 Jupiter mass.
        self.assertAlmostEqual(self.out["mass_dr4_only_at_dpac_m1_mj"], self.out["dpac_nss_masses_supp_m2_mj"],
                               delta=0.1)

    def test_planet_b_leak_small(self):
        b, r = self.out["planet_b"], self.ref["planet_b"]
        for k in ("a0_mas", "period_yr", "cubic_leak_mas"):
            self.assertAlmostEqual(b[k], r[k], delta=0.01, msg=k)
        self.assertLess(b["cubic_leak_mas"], 0.15)

    def test_mass_helpers_consistent(self):
        # a0 predicted for a mass, then inverted, returns the mass
        a0 = betapic.a0_predicted_mas(8.89, 51.3286, 2.68, 1.75)
        self.assertAlmostEqual(betapic.mass_with_arel_mj(a0, 51.3286, 2.68, 1.75), 8.89, delta=1e-6)

    def test_angdiff(self):
        self.assertAlmostEqual(betapic.angdiff(10.0, 350.0), 20.0)
        self.assertAlmostEqual(betapic.angdiff(350.0, 10.0), -20.0)


if __name__ == "__main__":
    unittest.main()
