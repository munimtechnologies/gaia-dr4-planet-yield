# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Offline tests of dr4tables (AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md). Made with AI agents working in MV2's name."""
import os
import unittest

import dr4tables as dt
import xiaograde as xg
from fenggrade import is_astrometric, num

# Real Gaia DR3 nss_two_body_orbit row of HD 81040 (read from Gaia@AIP on 2026-11-30): a plain two-body row.
DR3_81040 = {"source_id": "637329067477530368", "nss_solution_type": "OrbitalTargetedSearchValidated",
             "period": "850.837877194949", "period_error": "112.527145",
             "a_thiele_innes": "0.1958971082152419", "b_thiele_innes": "-0.0639336394165116",
             "f_thiele_innes": "-0.32440685607660497", "g_thiele_innes": "-0.12814041860001074",
             "parallax": "29.00676116818585"}


def hd50554_ti():
    s = {"p_d": 1223.1, "m_mj": 4.88, "a_au": 2.274, "plx": 32.18549484347468}
    m1 = xg.implied_host_mass(s["a_au"], s["p_d"], s["m_mj"])
    a0 = xg.predicted_a0(s["plx"], s["a_au"], s["m_mj"], m1)
    return xg.campbell_to_thiele_innes(a0, 111.0, 30.0, 50.0)


def multi_row(sid="42", sol="TwoCompanionsAstrometric"):
    """A multiple-orbit row in a suffix layout: an inner 30-d orbit (errors as <name>_error_1) and HD 50554 b
    (errors as <name>_2_error)."""
    A, B, F, G = hd50554_ti()
    r = {"source_id": sid, "nss_solution_type": sol, "parallax": "32.18549484347468", "parallax_error": "0.02",
         "period_1": "30.0", "period_error_1": "0.1", "a_thiele_innes_1": "0.002", "b_thiele_innes_1": "0.001",
         "f_thiele_innes_1": "0.001", "g_thiele_innes_1": "0.002", "a_thiele_innes_error_1": "0.001",
         "period_2": "1223.1", "period_2_error": "3.0", "a_thiele_innes_2": repr(A), "b_thiele_innes_2": repr(B),
         "f_thiele_innes_2": repr(F), "g_thiele_innes_2": repr(G)}
    for k in "abfg":
        r[k + "_thiele_innes_2_error"] = "0.005"
    return r


class TestComponents(unittest.TestCase):
    def test_plain_two_body_row(self):
        c = dt.components(DR3_81040, "nss_two_body_orbit")
        self.assertEqual(len(c), 1)
        self.assertEqual(c[0]["_component"], 0)
        self.assertEqual(c[0]["period"], DR3_81040["period"])
        self.assertEqual(c[0]["nss_solution_type"], "OrbitalTargetedSearchValidated")
        self.assertEqual(c[0]["parallax"], DR3_81040["parallax"])

    def test_suffix_layout_split(self):
        c = dt.components(multi_row(), "nss_multiple_orbits")
        self.assertEqual([x["_component"] for x in c], [1, 2])
        self.assertEqual(c[0]["period"], "30.0")
        self.assertEqual(c[0]["a_thiele_innes_error"], "0.001")
        self.assertEqual(c[1]["period"], "1223.1")
        self.assertEqual(c[1]["period_error"], "3.0")
        self.assertEqual(c[1]["g_thiele_innes_error"], "0.005")
        self.assertEqual(c[1]["parallax"], "32.18549484347468")
        # no 'orbital' in the type, but all four Thiele-Innes elements: astrometric, original string kept
        self.assertTrue(is_astrometric(c[1]["nss_solution_type"]))
        self.assertTrue(c[1]["nss_solution_type"].startswith("TwoCompanionsAstrometric"))

    def test_prefix_layout(self):
        r = {"source_id": "7", "nss_solution_type": "Orbital3Body", "parallax": "10", "orbit_1_period": "500",
             "orbit_2_period": "2000", "orbit_2_a_thiele_innes": "0.5", "orbit_2_b_thiele_innes": "0.1",
             "orbit_2_f_thiele_innes": "0.1", "orbit_2_g_thiele_innes": "0.4"}
        c = dt.components(r, "nss_multiple_orbits_supp")
        self.assertEqual([x["period"] for x in c], ["500", "2000"])
        self.assertEqual(c[1]["a_thiele_innes"], "0.5")
        self.assertEqual(c[1]["nss_solution_type"], "Orbital3Body")   # already astrometric: unchanged

    def test_spectroscopic_stays_non_astrometric(self):
        c = dt.components({"source_id": "1", "nss_solution_type": "SB1", "period": "100"}, "nss_two_body_orbit")
        self.assertFalse(is_astrometric(c[0]["nss_solution_type"]))
        c = dt.components({"source_id": "1", "nss_solution_type": "SB1", "period_1": "100"}, "nss_multiple_orbits")
        self.assertFalse(is_astrometric(c[0]["nss_solution_type"]))   # no Thiele-Innes: not relabelled

    def test_row_without_period(self):
        self.assertEqual(dt.components({"source_id": "1", "nss_solution_type": "Acceleration7"},
                                       "nss_two_body_orbit"), [])

    def test_by_source(self):
        rows = [dict(multi_row("42"), _table="nss_multiple_orbits"), dict(DR3_81040, _table="nss_two_body_orbit"),
                {"source_id": "9", "nss_solution_type": "Acceleration7", "_table": "nss_acceleration_astro"}]
        m = dt.orbit_components_by_source(rows)
        self.assertEqual(len(m["42"]), 2)
        self.assertEqual(len(m["637329067477530368"]), 1)
        self.assertNotIn("9", m)


class TestXiaoThroughMultiOrbit(unittest.TestCase):
    """The v0.6.0 point: an outer giant that DR4 puts in a multiple-orbit row is graded; the old two-body-only
    reading would have called it NO_ORBIT."""
    def setUp(self):
        path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "xiao26_sample.csv")
        self.s = [r for r in xg.load_sample(path) if r["companion"] == "HD 50554 b"][0]

    def test_graded_from_component(self):
        comps = dt.components(multi_row(), "nss_multiple_orbits")
        rec = xg.grade_one(self.s, comps)
        self.assertEqual(rec["status"], "GRADED")
        self.assertAlmostEqual(rec["p_dr4_d"], 1223.1)
        self.assertAlmostEqual(rec["di_dr4_deg"], 21.0, delta=0.05)
        self.assertEqual(rec["grade_di"], "CONSISTENT")
        self.assertEqual(rec["grade_mass"], "CONSISTENT")

    def test_old_reading_misses_it(self):
        # the raw row has no plain 'period', so a two-body-only reader finds no orbit
        rec = xg.grade_one(self.s, [multi_row()])
        self.assertEqual(rec["status"], "NO_ORBIT")


class TestTables(unittest.TestCase):
    TABS = {"gaiadr4.nss_two_body_orbit": {"source_id", "period"},
            "gaiadr4.nss_two_body_orbit_supp": {"source_id", "period"},
            "other.nss_multiple_orbits": {"source_id"},
            "gaiadr4.nss_multiple_orbits": {"source_id", "period_1"},
            "gaiadr4.nss_acceleration_astro": {"source_id"},
            "gaiadr4.nss_masses": {"source_id", "m1"},
            "gaiadr4.dr3_neighbourhood": {"source_id", "dr3_source_id", "angular_distance"},
            "gaiadr4.all_source_match": {"source_id", "dr3_source_id"}}

    def test_find_tables(self):
        t = dt.find_tables(self.TABS, "gaiadr4", dt.ORBIT_SHORTS)
        self.assertEqual(t, [("nss_two_body_orbit", "gaiadr4.nss_two_body_orbit"),
                             ("nss_two_body_orbit_supp", "gaiadr4.nss_two_body_orbit_supp"),
                             ("nss_multiple_orbits", "gaiadr4.nss_multiple_orbits")])
        self.assertEqual(dt.find_tables(self.TABS, "gaiadr4", dt.MASS_SHORTS, need=("source_id", "m2")), [])

    def test_neighbourhood_preferred(self):
        self.assertEqual(dt.find_neighbourhood(self.TABS, "gaiadr4"),
                         ("gaiadr4.dr3_neighbourhood", "source_id", True))

    def test_nearest_rule(self):
        rows = [{"dr3_source_id": "1", "source_id": "10", "angular_distance": "0.4"},
                {"dr3_source_id": "1", "source_id": "11", "angular_distance": "2.5"},
                {"dr3_source_id": "2", "source_id": "20", "angular_distance": ""},
                {"dr3_source_id": "3", "source_id": "30", "angular_distance": "1.0"},
                {"dr3_source_id": "3", "source_id": "31", "angular_distance": "1.0"}]
        m = dt.nearest_counterparts(rows, "source_id", True)
        self.assertEqual(m, {"1": {"10"}, "2": {"20"}, "3": {"30", "31"}})
        self.assertEqual(dt.nearest_counterparts(rows[:2], "source_id", False), {"1": {"10", "11"}})

    def test_fetch_batches_and_failures(self):
        seen = []

        def q(order, adql):
            seen.append(adql)
            if "nss_two_body_orbit_supp" in adql:
                raise RuntimeError("down")
            return "ep", [{"source_id": "5", "period": "100"}]
        ids = [str(i) for i in range(1, 2 * dt.IN_BATCH + 2)]
        rows, failed = dt.fetch(["ep"], [("nss_two_body_orbit", "gaiadr4.nss_two_body_orbit"),
                                         ("nss_two_body_orbit_supp", "gaiadr4.nss_two_body_orbit_supp")], ids, q)
        self.assertEqual(len(rows), 3)                       # three batches of the first table
        self.assertTrue(all(r["_table"] == "nss_two_body_orbit" for r in rows))
        self.assertEqual(failed[0]["table"], "gaiadr4.nss_two_body_orbit_supp")
        self.assertEqual(dt.fetch(["ep"], [("x", "y")], [], q), ([], []))
        self.assertTrue(num(rows[0]["period"]) == 100.0)


if __name__ == "__main__":
    unittest.main()
