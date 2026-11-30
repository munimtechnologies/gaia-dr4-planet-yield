# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of the release-day job against a fake TAP service. Made with AI agents working in MV2's name."""
import json
import os
import re
import shutil
import tempfile
import unittest

import job_planets as jp

TABS = {
    "gaiadr4.gaia_exoplanet_candidates": {"source_id", "period", "period_error", "m2", "m2_lower", "m2_upper"},
    "gaiadr4.nss_masses": {"source_id", "m1", "m2"},
    "gaiadr4.gaia_source": {"source_id", "ra", "dec"},
}
CAND = [
    {"source_id": "1712614124767394816", "period": "311", "period_error": "2", "m2": "5", "m2_lower": "4.9",
     "m2_upper": "5.1"},
    {"source_id": "4000000000000000000", "period": "900", "period_error": "200", "m2": "8", "m2_lower": "7",
     "m2_upper": "9"},
    {"source_id": "6000000000000000000", "period": "400", "period_error": "4", "m2": "2", "m2_lower": "1.95",
     "m2_upper": "2.05"},
]
HM = {"1712614124767394816": "0.70", "4000000000000000000": "0.50", "6000000000000000000": "0.30"}


def make_q(server_count=None):
    def q(endpoints, adql):
        if "COUNT(DISTINCT" in adql:
            return "ep", [{"n": "2"}]
        if "COUNT(*)" in adql:
            return "ep", [{"n": str(len(CAND) if server_count is None else server_count)}]
        if adql.startswith("SELECT * FROM gaiadr4.gaia_exoplanet_candidates"):
            lo, hi = map(int, re.search(r"source_id >= (\d+) AND source_id < (\d+)", adql).groups())
            return "ep", [dict(r) for r in CAND if lo <= int(r["source_id"]) < hi]
        if adql.startswith("SELECT source_id, m1 FROM gaiadr4.nss_masses"):
            ids = re.search(r"IN \(([^)]*)\)", adql).group(1).split(",")
            return "ep", [{"source_id": i, "m1": HM[i]} for i in ids if i in HM]
        if "CONTAINS" in adql:
            return "ep", ([{"source_id": "1712614124767394816"}] if "203.1635632" in adql else [])
        return "ep", []
    return q


class TestJob(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_job(self, q, t):
        jp.main(["--out-dir", self.d], q=q, get_schema=lambda ep, rel: TABS, now=lambda: t,
                sleep=lambda s: None)
        with open(os.path.join(self.d, "results.json")) as fh:
            return json.load(fh)

    def test_graded(self):
        r = self.run_job(make_q(), jp.NOT_BEFORE_UNIX + 10)
        self.assertEqual(r["status"], "GRADED")
        self.assertEqual(r["candidate_table"], "gaiadr4.gaia_exoplanet_candidates")
        self.assertEqual(r["rows_read"], 3)
        an = r["analysis"]
        self.assertEqual(an["n_planet"], 3)
        self.assertEqual(an["m1_source"], "nss_masses")
        self.assertEqual(an["n_mdwarf"], 2)
        self.assertEqual(an["n_well"], 2)          # the 900 +- 200 d orbit is too loose
        self.assertEqual(r["grades"]["LW25-total"]["grade"], "MISSED_LOW")
        self.assertEqual(r["grades"]["LW25-well"]["grade"], "MISSED_LOW")
        c = {x["name"]: x["in_catalogue"] for x in r["controls"]}
        self.assertEqual(c, {"HIP 66074 b": True, "Gaia-4 b": False})
        self.assertTrue(r["controls_ok"])
        self.assertEqual(r["reported_nss_masses_m2_below_13mj"], {"gaiadr4.nss_masses": 2 * jp.CHUNKS})

    def test_incomplete_read_not_graded(self):
        r = self.run_job(make_q(server_count=99), jp.NOT_BEFORE_UNIX + 10)
        self.assertEqual(r["status"], "INCOMPLETE_ROW_COUNT")
        self.assertNotIn("grades", r)
        self.assertIn("grades_if_complete", r)

    def test_too_early(self):
        r = self.run_job(make_q(), jp.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(r["status"], "TOO_EARLY")

    def test_no_candidate_table(self):
        global TABS
        saved = TABS
        try:
            TABS = {k: v for k, v in saved.items() if "exoplanet" not in k}
            r = self.run_job(make_q(), jp.NOT_BEFORE_UNIX + 10)
        finally:
            TABS = saved
        self.assertEqual(r["status"], "NO_CANDIDATE_TABLE")

    def test_table_finder(self):
        self.assertEqual(jp.find_candidate_table({"gaiadr4_pv.gaia_exoplanet_candidates": set()}, "gaiadr4"),
                         "gaiadr4_pv.gaia_exoplanet_candidates")
        self.assertEqual(jp.find_candidate_table({"gaiadr4.exoplanet_candidate_list": set()}, "gaiadr4"),
                         "gaiadr4.exoplanet_candidate_list")
        self.assertIsNone(jp.find_candidate_table({"gaiadr4.nss_two_body_orbit": set()}, "gaiadr4"))

    def test_epoch(self):
        # 2026-12-02T11:30:00Z
        self.assertEqual(jp.NOT_BEFORE_UNIX, (61376 - 40587) * 86400 + 41400)


if __name__ == "__main__":
    unittest.main()
