# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for the frozen grading rules (planetgrade.py). Made with AI agents working in MV2's name."""
import csv
import os
import unittest

import planetgrade as pg

HERE = os.path.dirname(os.path.abspath(__file__))


def forecasts():
    with open(os.path.join(HERE, "forecasts.csv"), newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def row(sid, p, pe, m2, lo, hi, m1):
    return {"SOURCE_ID": sid, "period": p, "period_error": pe, "m2": m2, "m2_lower": lo, "m2_upper": hi, "m1": m1}


SYN = [
    row("1", "500", "10", "5", "4.8", "5.2", "0.5"),     # well characterised, M dwarf
    row("2", "800", "100", "3", "2.9", "3.1", "0.9"),    # period too loose
    row("3", "600", "5", "14", "13.5", "14.5", "1.0"),   # 14 M_J: not a planet (<13), counts for Perryman (<15)
    row("4", "700", "5", "20", "19", "21", "1.1"),       # 20 M_J: excluded from both
    row("5", "300", "3", "", "", "", "0.3"),             # no mass: counted, bounds unknown
]


class TestGradeCount(unittest.TestCase):
    def test_consistent(self):
        self.assertEqual(pg.grade_count(7000, 7500, 2100)["grade"], "CONSISTENT")
        self.assertEqual(pg.grade_count(9600, 7500, 2100)["grade"], "CONSISTENT")  # |z| = 1 exactly

    def test_tension(self):
        self.assertEqual(pg.grade_count(11000, 7500, 2100)["grade"], "TENSION_HIGH")
        self.assertEqual(pg.grade_count(4000, 7500, 2100)["grade"], "TENSION_LOW")

    def test_forced_miss(self):
        g = pg.grade_count(3000, 7500, 2100)
        self.assertEqual(g["grade"], "MISSED_LOW")
        self.assertAlmostEqual(g["z"], -2.143, places=3)
        self.assertEqual(pg.grade_count(40000, 21000, 6000)["grade"], "MISSED_HIGH")


class TestUnits(unittest.TestCase):
    def test_units(self):
        self.assertEqual(pg.mass_unit([0.005, 0.008, 0.01])[0], "Msun")
        self.assertEqual(pg.mass_unit([3, 5, 10])[0], "MJup")
        self.assertEqual(pg.mass_unit([1000, 2000])[0], "MEarth")
        self.assertEqual(pg.mass_unit([None, -1])[0], None)

    def test_msun_table(self):
        rows = [{"source_id": "1", "m2": "0.005"}, {"source_id": "2", "m2": "0.013"}, {"source_id": "3", "m2": "0.003"}]
        an = pg.analyse(rows)
        self.assertEqual(an["m2_unit"], "Msun")
        self.assertEqual(an["n_planet"], 2)     # 0.013 M_sun = 13.6 M_J is excluded
        self.assertEqual(an["n_planet15"], 3)


class TestAnalyse(unittest.TestCase):
    def setUp(self):
        self.an = pg.analyse(SYN)

    def test_counts(self):
        a = self.an
        self.assertEqual(a["n_all"], 5)
        self.assertEqual(a["n_sources"], 5)
        self.assertEqual(a["m2_unit"], "MJup")
        self.assertEqual(a["n_planet"], 3)
        self.assertEqual(a["n_planet15"], 4)
        self.assertEqual(a["n_excluded_13mj"], 2)

    def test_well(self):
        self.assertEqual(self.an["period_bounds"], ("err", "period_error"))
        self.assertEqual(self.an["m2_bounds"], ("lu", "m2_lower", "m2_upper"))
        self.assertEqual(self.an["n_well"], 1)
        self.assertEqual(self.an["n_well_unknown"], 1)

    def test_mdwarf(self):
        self.assertEqual(self.an["m1_source"], "table:m1")
        self.assertEqual(self.an["n_mdwarf"], 2)
        self.assertEqual(self.an["host_mass_coverage"], 1.0)

    def test_host_mass_lookup(self):
        rows = [{"source_id": "1", "m2": "5"}, {"source_id": "2", "m2": "6"}]
        an = pg.analyse(rows, {"1": 0.4, "2": 0.8})
        self.assertEqual(an["m1_source"], "nss_masses")
        self.assertEqual(an["n_mdwarf"], 1)
        self.assertIsNone(an["n_well"])

    def test_grade_all(self):
        out = pg.grade_all(self.an, forecasts(), 1, 2)
        g = out["grades"]
        self.assertEqual(set(g), {"LW25-total", "P14-total", "LW25-mdwarf", "LW25-well"})
        self.assertEqual(g["LW25-total"]["grade"], "MISSED_LOW")
        self.assertEqual(g["LW25-total"]["n"], 3)
        self.assertEqual(g["P14-total"]["n"], 4)
        self.assertEqual(g["LW25-mdwarf"]["grade"], "MISSED_LOW")
        self.assertEqual(g["LW25-well"]["grade"], "UNGRADABLE")   # 1 of 3 unknown > 10%
        self.assertTrue(out["controls_ok"])

    def test_low_coverage_ungradable(self):
        rows = [{"source_id": str(i), "m2": "5"} for i in range(10)]
        an = pg.analyse(rows, {"1": 0.4})
        g = pg.grade_all(an, forecasts())["grades"]
        self.assertEqual(g["LW25-mdwarf"]["grade"], "UNGRADABLE")

    def test_frozen_forecasts(self):
        f = {r["id"]: (r["quantity"], float(r["value"]), float(r["sigma"])) for r in forecasts()}
        self.assertEqual(f["LW25-total"], ("n_planet", 7500.0, 2100.0))
        self.assertEqual(f["P14-total"], ("n_planet15", 21000.0, 6000.0))
        self.assertEqual(f["LW25-mdwarf"], ("n_mdwarf", 2200.0, 630.0))
        self.assertEqual(f["LW25-well"], ("n_well", 1900.0, 540.0))


if __name__ == "__main__":
    unittest.main()
