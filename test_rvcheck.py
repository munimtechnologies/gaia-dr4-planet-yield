# Copyright 2026 Munim, Inc. (MV2)
# SPDX-License-Identifier: Apache-2.0
"""Re-derive every number in results/hip5763-rv-2026-12-02/rv_fit.json with rvcheck.py (stdlib only)."""
import json
import math
import os
import unittest

import rvcheck

HERE = os.path.dirname(os.path.abspath(__file__))
DR4 = os.path.join(HERE, "results", "dr4-by-hand-2026-12-02", "nss_multiple_orbits_rows.csv")
RV = os.path.join(HERE, "results", "hip5763-rv-2026-12-02", "paredes2021_chiron_rv.csv")
HAND = os.path.join(HERE, "results", "hip5763-rv-2026-12-02", "rv_fit.json")


class KeplerTests(unittest.TestCase):
    def test_kepler_solves_equation(self):
        for e in (0.0, 0.3, 0.7668, 0.95):
            for k in range(-31, 32):
                M = k * 0.1
                E = rvcheck.kepler_E(M, e)
                self.assertAlmostEqual(E - e * math.sin(E), rvcheck.wrap_pi(M), places=10)

    def test_circular_shape_is_cosine(self):
        # e = 0: shape = cos(2 pi (t - tp)/P + omega)
        for t in (0.0, 3.0, 7.5, 11.0):
            self.assertAlmostEqual(rvcheck.shape(t, 20.0, 0.0, 30.0, 1.0),
                                   math.cos(2 * math.pi * (t - 1.0) / 20.0 + math.radians(30.0)), places=10)

    def test_fit_linear_recovers_line(self):
        f = [0.1 * i for i in range(10)]
        y = [3.0 - 7.0 * a for a in f]
        A, g, rss = rvcheck.fit_linear(f, y)
        self.assertAlmostEqual(A, -7.0, places=10)
        self.assertAlmostEqual(g, 3.0, places=10)
        self.assertAlmostEqual(rss, 0.0, places=10)

    def test_k_astrometric_matches_textbook(self):
        # Sun-Jupiter seen from 10 pc: a1 = 0.004967 au -> 0.4967 mas; K ~ 12.5 m/s for i = 90
        K = rvcheck.k_astrometric(0.4967, 100.0, 90.0, 4332.59, 0.0489)
        self.assertAlmostEqual(K, 12.5, delta=0.2)


class HandNumbersTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with open(HAND, encoding="utf-8") as fh:
            cls.hand = json.load(fh)
        cls.res = rvcheck.analyse(DR4, RV)

    def test_inputs_match_dr4_row(self):
        row = rvcheck.read_dr4_row(DR4, "HIP 5763")
        inp = self.hand["inputs"]
        for k_hand, k_row in (("period_d", "period"), ("eccentricity", "eccentricity"),
                              ("arg_periastron_deg", "arg_periastron"), ("t_periastron_rel_J2017p5_d", "t_periastron"),
                              ("semi_major_axis_mas", "semi_major_axis"), ("parallax_mas", "parallax"),
                              ("inclination_deg", "inclination")):
            self.assertAlmostEqual(inp[k_hand], row[k_row], places=9)

    def test_nineteen_velocities(self):
        t, y, err = rvcheck.read_rv(RV)
        self.assertEqual(len(t), 19)
        self.assertAlmostEqual(sum(y), -99.7, places=6)

    def test_periastron_in_gap(self):
        tp = self.res["tp_bjd_minus_2450000"]
        self.assertAlmostEqual(tp, self.hand["tp_bjd_minus_2450000"], delta=0.001)
        t, _, _ = rvcheck.read_rv(RV)
        self.assertTrue(max(x for x in t if x < tp) < 8081 and min(x for x in t if x > tp) > 8453)

    def test_shape_values(self):
        for got, want in zip(self.res["shape"], self.hand["shape"]):
            self.assertAlmostEqual(got, want, delta=5e-4)

    def test_fit(self):
        r, h = self.res, self.hand
        self.assertAlmostEqual(r["A_m_s"], h["A_m_s"], delta=0.3)
        self.assertLess(r["A_m_s"], 0.0)
        self.assertAlmostEqual(r["gamma_m_s"], h["gamma_m_s"], delta=0.15)
        self.assertAlmostEqual(r["rss"], h["rss"], delta=3.0)
        self.assertAlmostEqual(r["rms_m_s"], h["rms_m_s"], delta=0.02)
        self.assertAlmostEqual(r["rms_const_m_s"], h["rms_const_m_s"], delta=0.01)
        for got, want in zip(r["residuals_m_s"], h["residuals_m_s"]):
            self.assertAlmostEqual(got, want, delta=0.3)

    def test_astrometric_amplitude(self):
        r, h = self.res, self.hand
        self.assertAlmostEqual(r["K_astrometric_m_s"], h["K_astrometric_m_s"], delta=0.1)
        self.assertAlmostEqual(r["K_ratio"], h["K_ratio"], delta=0.003)
        self.assertAlmostEqual(r["inclination_from_rv_deg"], h["inclination_from_rv_deg"], delta=0.1)
        self.assertAlmostEqual(r["rms_fixed_K_branch_rv_m_s"], h["rms_fixed_K_branch_rv_m_s"], delta=0.05)
        self.assertAlmostEqual(r["rms_fixed_K_branch_catalogue_m_s"], h["rms_fixed_K_branch_catalogue_m_s"], delta=0.05)

    def test_bic(self):
        r, h = self.res, self.hand
        self.assertAlmostEqual(r["bic_dr4_fixed_shape"], h["bic_dr4_fixed_shape"], delta=0.05)
        self.assertAlmostEqual(r["bic_paredes_30d_from_rms"], h["bic_paredes_30d_from_rms"], delta=0.05)
        self.assertGreater(r["bic_paredes_30d_from_rms"] - r["bic_dr4_fixed_shape"], 10.0)


if __name__ == "__main__":
    unittest.main()
