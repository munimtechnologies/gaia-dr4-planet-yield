# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests of the frozen brown-dwarf grading rules (AMENDMENT-2026-11-30-brown-dwarfs.md).
Includes tests that force a MISS. Made with AI agents working in MV2's name."""
import unittest

import bdgrade as b


def row(sid, m1, m2, p, plx, g, t="Orbital"):
    return {"source_id": sid, "m1": str(m1), "m2": str(m2), "period": str(p), "parallax": str(plx),
            "phot_g_mean_mag": str(g), "nss_solution_type": t}


ROWS = [
    row("1", 1.0, 0.03, 500, 10, 9),                 # 31 M_J, M_G = 4.0: counts for both
    row("1", 1.0, 0.031, 510, 10, 9, "AstroSpectroSB1"),  # same source again: counted once
    row("2", 0.9, 0.0105, 300, 20, 10),              # 11.0 M_J: Holl (10-80) only
    row("3", 1.0, 0.03, 500, 10, 9, "SB1"),          # not an astrometric orbit
    row("4", 0.7, 0.05, 1000, 6, 18),                # G = 18: not Holl; M_G = 11.9: Wallace & Casey
    row("5", 1.0, 0.03, 2000, 10, 9),                # P > 5 yr: neither
    row("6", 1.2, 0.03, 400, 6, 5),                  # M_G = -1.1 (giant): Holl only
    row("7", 0.4, 0.03, 400, 30, 12),                # host below both mass ranges
    row("8", 1.0, "", 400, 30, 12),                  # no mass: skipped
]


class TestBD(unittest.TestCase):
    def test_unit(self):
        self.assertEqual(b.mass_unit([0.03, 0.05, 0.002])[0], "Msun")
        self.assertEqual(b.mass_unit([30.0, 50.0])[0], "MJup")
        self.assertEqual(b.mass_unit([None]), (None, None))

    def test_solution_types(self):
        for t in ("Orbital", "OrbitalAlternativeValidated", "OrbitalTargetedSearch", "AstroSpectroSB1"):
            self.assertTrue(b.is_astrometric(t), t)
        for t in ("SB1", "SB2", "EclipsingSpectro", "Acceleration7", ""):
            self.assertFalse(b.is_astrometric(t), t)

    def test_analyse(self):
        an = b.analyse(ROWS, 1.0 / b.MJ_MSUN)
        self.assertEqual(an["n_holl"], 3)            # sources 1, 2, 6
        self.assertEqual(an["n_wc"], 2)              # sources 1, 4
        self.assertEqual(an["rows_astrometric"], 8)
        self.assertEqual(an["solution_types"]["SB1"], 1)

    def test_holl_grades(self):
        self.assertEqual(b.grade_holl(35000)["grade"], "CONSISTENT")
        self.assertEqual(b.grade_holl(28000)["grade"], "CONSISTENT")
        self.assertEqual(b.grade_holl(50000)["grade"], "WITHIN_STATED_UNCERTAINTY")
        self.assertEqual(b.grade_holl(14000)["grade"], "WITHIN_STATED_UNCERTAINTY")
        self.assertEqual(b.grade_holl(63000)["grade"], "WITHIN_STATED_UNCERTAINTY")
        self.assertEqual(b.grade_holl(10000)["grade"], "MISSED_LOW")     # forced miss
        self.assertEqual(b.grade_holl(70000)["grade"], "MISSED_HIGH")    # forced miss
        self.assertEqual(b.grade_holl(1000)["n_purity_adjusted"], 300.0)
        # reported body reading (Sect. 4.1: 28,000-34,000 +- 15,000)
        self.assertEqual(b.grade_holl(40000)["body_reading"]["grade"], "WITHIN_STATED_UNCERTAINTY")
        self.assertEqual(b.grade_holl(55000)["body_reading"]["grade"], "MISSED_HIGH")
        self.assertEqual(b.grade_holl(55000)["grade"], "WITHIN_STATED_UNCERTAINTY")

    def test_wc_grades(self):
        self.assertAlmostEqual(b.threshold(134), 157.15, places=2)
        self.assertAlmostEqual(b.threshold(1327), 1399.86, places=2)
        self.assertEqual(b.grade_wc(100)["grade"], "NOT_DISCRIMINATING")
        self.assertEqual(b.grade_wc(1000)["grade"], "DESERT_MODEL_TOO_LOW")
        self.assertEqual(b.grade_wc(5000)["grade"], "EXCEEDS_BOTH")

    def test_ungradable(self):
        g = b.grade_all({"rows_astrometric": 0, "n_holl": 0, "n_wc": 0})
        self.assertEqual(g["BD-HOLL22"]["grade"], "UNGRADABLE")
        self.assertEqual(g["BD-WC26"]["grade"], "UNGRADABLE")


if __name__ == "__main__":
    unittest.main()
