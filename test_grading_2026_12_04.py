# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Hand checks of the 4 December 2026 grading (GRADING-2026-12-04-47-uma-eps-eri-beta-pic.md).

Reads the three results files written by the pre-registered jobs (umab_ea.py v0.19.0, epseri_ea.py v0.18.0,
betapic_ea.py v0.15.0, run on 4 December 2026 from public commit 88b829a) and re-derives: Thiele-Innes -> a0 and
inclination, a0 -> mass, the frozen grades, and the comparisons with DPAC (47 UMa supp orbit) and Kervella et al.
2026 (eps Eri). Standard library only. Made with AI agents working in MV2's name.
"""
import json
import math
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
MJ_MSUN = 9.547919e-4
YEAR_D = 365.25


def load(sub, name):
    with open(os.path.join(HERE, "results", sub, name), encoding="utf-8") as f:
        return json.load(f)


def ti_to_a0_inc(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt(max(u * u - v * v, 0.0)))
    return a0, math.degrees(math.acos(v / (a0 * a0)))


def a0_photocentre(m_mj, period_d, plx_mas, m_star):
    m = m_mj * MJ_MSUN
    a_rel = ((m_star + m) * (period_d / YEAR_D) ** 2) ** (1.0 / 3.0)
    return plx_mas * a_rel * m / (m_star + m)


def mass_from_a0(a0, period_d, plx_mas, m_star):
    lo, hi = 0.0, 200.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if a0_photocentre(mid, period_d, plx_mas, m_star) < a0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class UMaTests(unittest.TestCase):
    R = None

    @classmethod
    def setUpClass(cls):
        cls.R = load("umab-ea-2026-12-04", "umab_ea_results.json")

    def test_prereg_and_gates(self):
        self.assertEqual(self.R["version"], "0.19.0")
        self.assertEqual(self.R["prereg"], "PREREG-2026-12-03-47-uma-b-epoch-mass.md")
        self.assertGreaterEqual(self.R["n_transits"], 20)
        ea = self.R["models"]["EA"]
        self.assertLess(abs(ea["values"]["parallax_mas"] - 72.00696), 3.0)

    def test_thiele_innes_to_orbit(self):
        pb = self.R["models"]["EA"]["planet_b"]
        a0, inc = ti_to_a0_inc(*pb["thiele_innes_mas"])
        self.assertAlmostEqual(a0, 0.32379, places=4)
        self.assertAlmostEqual(inc, 64.84, places=1)
        self.assertAlmostEqual(a0, pb["a0_mas"], places=9)

    def test_mass(self):
        pb = self.R["models"]["EA"]["planet_b"]
        m = mass_from_a0(pb["a0_mas"], 1076.6, 72.00696, 1.005)
        self.assertLess(abs(m - 2.302), 0.005)
        self.assertLess(abs(m - pb["mass_mj"]), 1e-6)

    def test_frozen_grade(self):
        g = self.R["grading"]
        self.assertGreaterEqual(g["delta_chi2"], 30.0)
        self.assertTrue(g["detected"])
        mc = self.R["models"]["EA"]["planet_b"]["mc"]
        m50 = mc["mass_mj"]["p50"]
        sm = 0.5 * (mc["mass_mj"]["p84"] - mc["mass_mj"]["p16"])
        i50 = mc["inc_folded"]["p50"]
        si = 0.5 * (mc["inc_folded"]["p84"] - mc["inc_folded"]["p16"])
        msini = m50 * math.sin(math.radians(i50))
        e = math.sqrt((sm * math.sin(math.radians(i50))) ** 2 +
                      (m50 * math.cos(math.radians(i50)) * math.radians(si)) ** 2)
        z = (msini - 2.438) / math.sqrt(e * e + 0.085 ** 2)
        self.assertLess(abs(z - g["z_msini_vs_rv"]), 1e-9)
        self.assertLess(abs(z), 2.0)
        self.assertLess(mc["mass_mj"]["p97.5"], 13.0)
        self.assertEqual(g["rv_check"], "CONSISTENT")
        self.assertEqual(g["nature"], "PLANET")
        self.assertEqual(g["headline"], "MEASURED")

    def test_agrees_with_dpac_supp_orbit(self):
        # DPAC gaiadr4.nss_two_body_orbit_supp, solution_type Orbital, read 4 Dec 2026 (see the GRADING note)
        a_dpac, ea_dpac, i_dpac, ei_dpac = 0.3176625442863097, 0.0436141, 64.87237690019835, 8.868517
        mc = self.R["models"]["EA"]["planet_b"]["mc"]
        a, sa = mc["a0"]["p50"], 0.5 * (mc["a0"]["p84"] - mc["a0"]["p16"])
        i, si = mc["inc_folded"]["p50"], 0.5 * (mc["inc_folded"]["p84"] - mc["inc_folded"]["p16"])
        za = (a - a_dpac) / math.sqrt(sa * sa + ea_dpac ** 2)
        zi = (i - i_dpac) / math.sqrt(si * si + ei_dpac ** 2)
        self.assertLess(abs(za), 0.5)
        self.assertLess(abs(zi), 0.5)


class EpsEriTests(unittest.TestCase):
    R = None

    @classmethod
    def setUpClass(cls):
        cls.R = load("epseri-ea-2026-12-04", "epseri_ea_results.json")

    def test_orbit_and_mass(self):
        pb = self.R["models"]["EA"]["planet_b"]
        a0, inc = ti_to_a0_inc(*pb["thiele_innes_mas"])
        self.assertAlmostEqual(a0, pb["a0_mas"], places=9)
        self.assertAlmostEqual(inc, pb["inc_deg"], places=6)
        m = mass_from_a0(a0, 7.278 * YEAR_D, 310.5773, 0.820)
        self.assertLess(abs(m - pb["mass_mj"]), 1e-6)

    def test_frozen_grade(self):
        g = self.R["grading"]
        self.assertTrue(g["detected"])
        self.assertEqual(g["headline"], "REFUTED")
        ref = g["references"]["llop-sayson-2026"]
        z = (g["mass_mj_p50"] - 0.913) / math.sqrt(g["mass_mj_sigma"] ** 2 + 0.0435 ** 2)
        self.assertLess(abs(z - ref["z_mass"]), 1e-9)
        self.assertGreater(z, 3.0)

    def test_reported_only_acceleration_variant_not_detected(self):
        g = self.R["reported_only_grades"]["EA_acc"]
        self.assertFalse(g["detected"])
        self.assertLess(g["delta_chi2"], 30.0)

    def test_kervella_comparison(self):
        # Gaia Collaboration, Kervella et al. 2026 (arXiv:2612.03619), Sect. 5.3: M2 = 1.20 +- 0.27 M_J
        g = self.R["grading"]
        z = (g["mass_mj_p50"] - 1.20) / math.sqrt(g["mass_mj_sigma"] ** 2 + 0.27 ** 2)
        self.assertLess(abs(z), 1.0)


class BetaPicTests(unittest.TestCase):
    R = None

    @classmethod
    def setUpClass(cls):
        cls.R = load("betapic-ea-2026-12-04", "betapic_ea_results.json")

    def test_grade(self):
        self.assertGreaterEqual(self.R["n_transits"], 50)
        j = self.R["models"]["J"]
        self.assertLess(abs(j["values"]["parallax_mas"] - 51.33), 2.0)
        c = j["masses"]["c"]
        b = j["masses"]["b"]
        self.assertLess(abs(c["snr"] - c["k"] / c["k_err"]), 1e-6)
        self.assertGreaterEqual(c["snr"], 5.0)
        self.assertLess(b["snr"], 5.0)
        z = (c["mass_mj"] - 8.89) / math.sqrt(c["mass_err_mj"] ** 2 + 0.75 ** 2)
        self.assertLess(abs(z), 2.0)
        self.assertEqual(self.R["grading"]["planets"]["c"]["grade"], "CONSISTENT")
        self.assertEqual(self.R["grading"]["planets"]["b"]["grade"], "NOT_DETECTED")


if __name__ == "__main__":
    unittest.main()
