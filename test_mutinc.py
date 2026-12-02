# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for mutinc.py (standard library only, no network). Every number in
results/14her-dr4-2026-12-02/results.json was worked out by hand first; these tests re-derive each one from the raw
DR4 row and the published inputs, so a wrong hand number cannot be committed. Made with AI agents working in MV2's
name."""
import json
import os
import unittest

import mutinc

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results", "14her-dr4-2026-12-02", "results.json")


def load():
    with open(RES) as f:
        return json.load(f)


class RowTests(unittest.TestCase):
    def setUp(self):
        self.rows = mutinc.read_rows()

    def test_two_dr4_rows_same_source(self):
        self.assertEqual(sorted(self.rows), ["Orbital", "OrbitalAlternative"])
        for r in self.rows.values():
            self.assertEqual(r["source_id"], "1385293808145621504")

    def test_thiele_innes_reproduce_campbell(self):
        """The row as read is self-consistent: A, B, F, G give back a0, i and omega +- Omega."""
        r = self.rows["OrbitalAlternative"]
        a0, inc, wpO, wmO = mutinc.campbell_from_thiele_innes(r["a_thiele_innes"], r["b_thiele_innes"],
                                                              r["f_thiele_innes"], r["g_thiele_innes"])
        self.assertAlmostEqual(a0, r["semi_major_axis"], delta=1e-3)
        self.assertAlmostEqual(inc, r["inclination"], delta=0.01)
        self.assertAlmostEqual(wpO, (r["arg_periastron"] + r["pos_ascending_node"]) % 360.0, delta=0.01)
        self.assertAlmostEqual(wmO, (r["arg_periastron"] - r["pos_ascending_node"]) % 360.0, delta=0.01)

    def test_both_dr4_rows_agree(self):
        a, b = self.rows["OrbitalAlternative"], self.rows["Orbital"]
        self.assertLess(abs(a["inclination"] - b["inclination"]), 0.5)
        self.assertLess(abs(a["pos_ascending_node"] - b["pos_ascending_node"]), 0.5)
        self.assertLess(abs(a["semi_major_axis"] - b["semi_major_axis"]), 0.01)


class FormulaTests(unittest.TestCase):
    def test_mutual_inclination_limits(self):
        self.assertAlmostEqual(mutinc.mutual_inclination(30, 100, 30, 100), 0.0, delta=1e-4)
        self.assertAlmostEqual(mutinc.mutual_inclination(30, 100, 150, 280), 180.0, delta=1e-4)
        self.assertAlmostEqual(mutinc.mutual_inclination(0, 0, 90, 0), 90.0, delta=1e-4)

    def test_branch_choice(self):
        w, O, d = mutinc.pick_branch(194.9, 27.66, 23.2)
        self.assertAlmostEqual(w, 14.9, places=6)
        self.assertAlmostEqual(O, 207.66, places=6)
        self.assertAlmostEqual(d, 8.3, places=6)

    def test_mass_of_jupiter_analog(self):
        """Sun + Jupiter at 10 pc: a0 = 0.4968 mas photocentre (5.2029 au * 9.546e-4 / 1.000955 * 100 mas)."""
        m = mutinc.true_mass_mj(0.49619, 100.0, 4332.59, 1.0)
        self.assertAlmostEqual(m, 1.0, delta=0.01)


class ResultTests(unittest.TestCase):
    """Hand numbers in results.json against the code."""

    @classmethod
    def setUpClass(cls):
        cls.got = mutinc.analyse()
        cls.want = load()["results"]

    def close(self, key, tol):
        self.assertAlmostEqual(self.got[key], self.want[key], delta=tol, msg=key)

    def test_ti_check(self):
        for k, tol in (("a0", 1e-3), ("inclination", 0.01), ("omega_plus_Omega", 0.01),
                       ("omega_minus_Omega", 0.01)):
            self.assertAlmostEqual(self.got["ti_check"][k], self.want["ti_check"][k], delta=tol, msg=k)

    def test_mass(self):
        self.close("true_mass_mj", 0.02)
        self.close("true_mass_err_mj", 0.005)
        self.close("mass_from_rv_msini_mj", 0.01)

    def test_k(self):
        self.close("k_astrometric_ms", 0.1)
        self.close("k_ratio_to_rv", 0.002)

    def test_branch(self):
        for k, tol in (("omega", 0.001), ("Omega", 0.001), ("omega_minus_rv_deg", 0.001)):
            self.assertAlmostEqual(self.got["branch"][k], self.want["branch"][k], delta=tol, msg=k)

    def test_z(self):
        self.close("z_period", 0.002)
        self.close("z_ecc", 0.002)
        self.close("mode2_excluded_sigma", 0.01)

    def test_theta(self):
        for k in ("theta_jwst_mode1_reproduced", "theta_jwst_mode2_reproduced", "theta_dr4_b_jwst_c",
                  "theta_dr4_b_other_branch", "theta_ic_lo", "theta_ic_hi", "theta_Oc_lo", "theta_Oc_hi",
                  "theta_worst_corner"):
            self.close(k, 0.05)

    def test_published_modes_reproduced(self):
        """Our formula on the paper's own medians lands near the paper's posterior medians (32.09, 145.0)."""
        self.assertLess(abs(self.got["theta_jwst_mode1_reproduced"] - 32.09), 2.0)
        self.assertLess(abs(self.got["theta_jwst_mode2_reproduced"] - 145.0), 2.0)

    def test_headline(self):
        """DR4: i_b > 90 by > 20 sigma (mode 2 excluded); Theta below the Kozai window at every 1-sigma corner."""
        self.assertGreater(self.got["mode2_excluded_sigma"], 20)
        for k in ("theta_dr4_b_jwst_c", "theta_ic_lo", "theta_ic_hi", "theta_Oc_lo", "theta_Oc_hi",
                  "theta_worst_corner"):
            self.assertLess(self.got[k], mutinc.KOZAI_LO, msg=k)


if __name__ == "__main__":
    unittest.main()
