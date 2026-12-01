# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for the DR4 column-name adapter (AMENDMENT-2026-12-01-dr4-column-names.md). Hand-written cases; the
DR4 names and solution types are those of ESA's draft DR4 data model (2026-06-26), sections 10.1, 10.4, 10.8.
Made with AI agents working in MV2's name."""
import io
import unittest
import urllib.parse

import doograde
import dr4names as dn
import dr4tables as dt
import tapclient
from fenggrade import is_astrometric

BD_SQL = ("SELECT m.source_id, m.m1, m.m2, o.period, o.nss_solution_type, g.parallax, g.phot_g_mean_mag FROM "
          "gaiadr4.nss_masses AS m JOIN gaiadr4.nss_two_body_orbit AS o ON o.source_id = m.source_id JOIN "
          "gaiadr4.gaia_source AS g ON g.source_id = m.source_id WHERE m.m2 >= 0.0094 AND m.m2 <= 0.077")


class FakeResp:
    def __init__(self, text):
        self.text = text

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def geturl(self):
        return "https://example.invalid/tap/sync"

    def read(self):
        return self.text.encode("utf-8")


class FakeTap:
    """Answers sync TAP POSTs from a list of CSV replies and records the ADQL it was sent."""
    def __init__(self, replies):
        self.replies = list(replies)
        self.sent = []

    def __call__(self, req, timeout=None):
        q = urllib.parse.parse_qs(req.data.decode())
        self.sent.append(q["QUERY"][0])
        return FakeResp(self.replies.pop(0))


DR4_SCHEMA_CSV = ("table_name,column_name\n"
                  "gaiadr4.nss_two_body_orbit,source_id\n"
                  "gaiadr4.nss_two_body_orbit,solution_type\n"
                  "gaiadr4.nss_two_body_orbit,gof\n"
                  "gaiadr4.nss_two_body_orbit,period\n"
                  "gaiadr4.nss_acceleration_astro,source_id\n"
                  "gaiadr4.nss_acceleration_astro,solution_type\n"
                  "gaiadr4.gaia_source,source_id\n")
DR3_SCHEMA_CSV = ("table_name,column_name\n"
                  "gaiadr3.nss_two_body_orbit,source_id\n"
                  "gaiadr3.nss_two_body_orbit,nss_solution_type\n"
                  "gaiadr3.nss_two_body_orbit,goodness_of_fit\n")


class TestRows(unittest.TestCase):
    def test_alias_row_adds_dr3_names(self):
        r = dn.alias_row({"source_id": "1", "solution_type": "Orbital", "gof": "1.5"})
        self.assertEqual(r["nss_solution_type"], "Orbital")
        self.assertEqual(r["goodness_of_fit"], "1.5")
        self.assertEqual(r["solution_type"], "Orbital")

    def test_alias_row_never_overwrites(self):
        r = dn.alias_row({"nss_solution_type": "SB1", "solution_type": "Orbital"})
        self.assertEqual(r["nss_solution_type"], "SB1")

    def test_alias_row_dr3_row_unchanged(self):
        r = {"source_id": "1", "nss_solution_type": "Acceleration7"}
        self.assertEqual(dn.alias_row(dict(r)), r)


class TestSchema(unittest.TestCase):
    def test_dr4_schema_gets_alias_rows(self):
        rows = [{"table_name": "gaiadr4.nss_two_body_orbit", "column_name": "solution_type"},
                {"table_name": "gaiadr4.nss_two_body_orbit", "column_name": "gof"},
                {"table_name": "gaiadr4.nss_acceleration_astro", "column_name": "solution_type"}]
        out, active = dn.augment_schema_rows(rows)
        self.assertEqual(active, {"nss_solution_type": "solution_type", "goodness_of_fit": "gof"})
        extra = {(r["table_name"], r["column_name"]) for r in out[3:]}
        self.assertEqual(extra, {("gaiadr4.nss_two_body_orbit", "nss_solution_type"),
                                 ("gaiadr4.nss_two_body_orbit", "goodness_of_fit"),
                                 ("gaiadr4.nss_acceleration_astro", "nss_solution_type")})

    def test_dr3_schema_untouched(self):
        rows = [{"table_name": "gaiadr3.nss_two_body_orbit", "column_name": "nss_solution_type"}]
        out, active = dn.augment_schema_rows(rows)
        self.assertEqual(active, {})
        self.assertEqual(out, rows)

    def test_table_with_both_names_not_aliased(self):
        rows = [{"table_name": "t", "column_name": "nss_solution_type"}, {"table_name": "t", "column_name": "solution_type"}]
        self.assertEqual(dn.augment_schema_rows(rows)[1], {})


class TestRewrite(unittest.TestCase):
    ACT = {"nss_solution_type": "solution_type", "goodness_of_fit": "gof"}

    def test_brown_dwarf_query(self):
        got = dn.rewrite_adql(BD_SQL, self.ACT)
        self.assertIn("o.solution_type AS nss_solution_type, g.parallax", got)
        self.assertNotIn("o.nss_solution_type", got)
        self.assertEqual(got.replace("o.solution_type AS nss_solution_type", "o.nss_solution_type"), BD_SQL)

    def test_where_clause_and_literal(self):
        sql = "SELECT source_id FROM t WHERE nss_solution_type = 'nss_solution_type' AND goodness_of_fit < 3"
        self.assertEqual(dn.rewrite_adql(sql, self.ACT),
                         "SELECT source_id FROM t WHERE solution_type = 'nss_solution_type' AND gof < 3")

    def test_existing_alias_and_top(self):
        self.assertEqual(dn.rewrite_adql("SELECT nss_solution_type AS t FROM x", self.ACT),
                         "SELECT solution_type AS t FROM x")
        self.assertEqual(dn.rewrite_adql("SELECT TOP 5 goodness_of_fit FROM x", self.ACT),
                         "SELECT TOP 5 gof AS goodness_of_fit FROM x")

    def test_inactive_star_and_schema_unchanged(self):
        self.assertEqual(dn.rewrite_adql(BD_SQL, {}), BD_SQL)
        self.assertEqual(dn.rewrite_adql("SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (1,2)",
                                         self.ACT), "SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (1,2)")
        s = "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE column_name = 'nss_solution_type'"
        self.assertEqual(dn.rewrite_adql(s, self.ACT), s)

    def test_longer_names_untouched(self):
        sql = "SELECT my_nss_solution_type_x, gof_without_astrometric_jitter FROM t"
        self.assertEqual(dn.rewrite_adql(sql, self.ACT), sql)


class TestTapclient(unittest.TestCase):
    def setUp(self):
        tapclient.ACTIVE.clear()

    def tearDown(self):
        tapclient.ACTIVE.clear()

    def test_dr4_end_to_end(self):
        fake = FakeTap([DR4_SCHEMA_CSV,
                        "source_id,m1,m2,period,nss_solution_type,parallax,phot_g_mean_mag\n7,1.0,0.03,500,Orbital,20,9\n",
                        "source_id,solution_type,gof,period\n7,Jerk,0.4,\n"])
        tabs = tapclient.schema("https://example.invalid/tap", "gaiadr4", opener=fake)
        self.assertIn("nss_solution_type", tabs["gaiadr4.nss_two_body_orbit"])
        self.assertIn("goodness_of_fit", tabs["gaiadr4.nss_two_body_orbit"])
        self.assertEqual(tapclient.ACTIVE, {"nss_solution_type": "solution_type", "goodness_of_fit": "gof"})
        rows = tapclient.query("https://example.invalid/tap", BD_SQL, opener=fake)
        self.assertIn("o.solution_type AS nss_solution_type", fake.sent[1])
        self.assertEqual(rows[0]["nss_solution_type"], "Orbital")
        rows = tapclient.query("https://example.invalid/tap",
                               "SELECT * FROM gaiadr4.nss_acceleration_astro WHERE source_id IN (7)", opener=fake)
        self.assertEqual(fake.sent[2], "SELECT * FROM gaiadr4.nss_acceleration_astro WHERE source_id IN (7)")
        self.assertEqual(rows[0]["nss_solution_type"], "Jerk")
        self.assertEqual(rows[0]["goodness_of_fit"], "0.4")

    def test_dr3_runs_as_frozen(self):
        fake = FakeTap([DR3_SCHEMA_CSV, "source_id,nss_solution_type\n7,Orbital\n"])
        tapclient.schema("https://example.invalid/tap", "gaiadr3", opener=fake)
        self.assertEqual(tapclient.ACTIVE, {})
        sql = BD_SQL.replace("gaiadr4", "gaiadr3")
        tapclient.query("https://example.invalid/tap", sql, opener=fake)
        self.assertEqual(fake.sent[1], sql)


class TestSolutionTypes(unittest.TestCase):
    def test_acceleration_types(self):
        for t in ("Acceleration7", "Acceleration9", "Jerk", "jerk"):
            self.assertTrue(dn.is_acceleration_type(t), t)
        for t in ("VIMA2", "VIMA4", "VIM", "", None, "Orbital", "SB1"):
            self.assertFalse(dn.is_acceleration_type(t), t)

    def test_doograde_flags_dr4_jerk_not_vim(self):
        f, why = doograde.is_flagged([dn.alias_row({"solution_type": "Jerk"})], [], [])
        self.assertTrue(f)
        self.assertEqual(why, ["acceleration:Jerk"])
        f, why = doograde.is_flagged([dn.alias_row({"solution_type": "VIMA2"})], [], [])
        self.assertFalse(f)
        self.assertTrue(doograde.is_flagged([{"nss_solution_type": "Acceleration7"}], [], [])[0])

    def test_dr4_orbit_types_under_frozen_astrometric_rule(self):
        for t in ("Orbital", "OrbitalPoorlyConstrained", "OrbitalAlternative", "AstroSpectroSB1", "AstroSpectroSB2",
                  "OrbitalAlternativeAcceleration", "OrbitalAlternativeJerk", "OrbitalAlternativeMultiple"):
            self.assertTrue(is_astrometric(t), t)
        for t in ("SB1", "SB2ScanAngleK1", "EclipsingSpectroSB1", "Pulsation", "VIMO", "SB1SB1", "SB2TrendSB1"):
            self.assertFalse(is_astrometric(t), t)


def dr4_multi_row():
    """A DR4 nss_multiple_orbits row in the draft data model's layout: first orbit plain, second orbit suffix 2."""
    return {"source_id": "42", "solution_type": "OrbitalAlternativeMultiple", "parallax": "25.0",
            "parallax_error": "0.03", "period": "410.0", "period_error": "2.0", "eccentricity": "0.1",
            "a_thiele_innes": "0.30", "a_thiele_innes_error": "0.02", "b_thiele_innes": "0.10",
            "b_thiele_innes_error": "0.02", "f_thiele_innes": "-0.05", "f_thiele_innes_error": "0.02",
            "g_thiele_innes": "0.25", "g_thiele_innes_error": "0.02",
            "period2": "1650.0", "period2_error": "40.0", "eccentricity2": "0.2",
            "a_thiele_innes2": "0.60", "a_thiele_innes2_error": "0.05", "b_thiele_innes2": "0.20",
            "b_thiele_innes2_error": "0.05", "f_thiele_innes2": "0.10", "f_thiele_innes2_error": "0.05",
            "g_thiele_innes2": "0.55", "g_thiele_innes2_error": "0.05"}


class TestComponents(unittest.TestCase):
    def test_dr4_multiple_orbit_row_splits_into_two_astrometric_orbits(self):
        c = dt.components(dn.alias_row(dr4_multi_row()), "nss_multiple_orbits")
        self.assertEqual([x["_component"] for x in c], [0, 2])
        self.assertTrue(all(is_astrometric(x["nss_solution_type"]) for x in c))
        self.assertEqual(c[1]["period"], "1650.0")
        self.assertEqual(c[1]["period_error"], "40.0")
        self.assertEqual(c[1]["a_thiele_innes"], "0.60")
        self.assertEqual(c[1]["a_thiele_innes_error"], "0.05")
        self.assertEqual(c[1]["parallax"], "25.0")

    def test_forced_miss_without_alias(self):
        """What the fix prevents: a DR4 two-body orbit without the alias has no solution type for the graders."""
        r = {"source_id": "9", "solution_type": "Orbital", "period": "800", "parallax": "30"}
        self.assertFalse(is_astrometric(dt.components(dict(r), "nss_two_body_orbit")[0].get("nss_solution_type")))
        self.assertTrue(is_astrometric(dt.components(dn.alias_row(dict(r)), "nss_two_body_orbit")[0]
                                       .get("nss_solution_type")))


if __name__ == "__main__":
    unittest.main()
