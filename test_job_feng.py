# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of the Feng et al. 2022 release-day job against a fake TAP service and a fake IOP table.
Made with AI agents working in MV2's name."""
import json
import os
import shutil
import tempfile
import unittest

import job_feng
from test_fenggrade import synth_orbit

TABS = {
    "gaiadr4.nss_masses": {"source_id", "m1", "m2"},
    "gaiadr4.nss_two_body_orbit": {"source_id", "period", "nss_solution_type", "parallax", "a_thiele_innes"},
    "gaiadr4.dr3_neighbourhood": {"dr3_source_id", "dr4_source_id", "angular_distance"},
}
HIPS = ["15799", "85647", "8159", "62534", "74948", "79248"]   # six companions with small Feng uncertainties
SAMPLE = {r["hip"]: r for r in job_feng.load_sample(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), "feng22_sample.csv"))}


def make_q(k_by_hip):
    seen = []

    def q(endpoints, adql):
        seen.append(adql)
        if "hipparcos2_best_neighbour" in adql:
            return "ep", [{"original_ext_source_id": h, "source_id": str(100 + i)} for i, h in enumerate(HIPS)]
        if "dr3_neighbourhood" in adql:
            return "ep", [{"dr3_source_id": str(100 + i), "dr4_source_id": str(200 + i)} for i in range(len(HIPS))]
        if "nss_two_body_orbit" in adql:
            return "ep", [synth_orbit(SAMPLE[h], k_by_hip.get(h, 1.0), sid=str(200 + i)) for i, h in enumerate(HIPS)]
        if adql.startswith("SELECT TOP 999 m2"):
            return "ep", [{"m2": "0.03"}, {"m2": "0.05"}]
        return "ep", []
    q.seen = seen
    return q


def fake_mrt(url):
    lines = ["Title: Orbital parameters", "Byte-by-byte Description of file"]
    for r in list(SAMPLE.values())[:-1]:   # the last row is missing from this fake file
        lines.append(r["companion"] + "      " + r["host"] + "   x.xxx " + r["per_d"] + " 0.4  " + r["mc_mj"] + " 1.0")
    return "\n".join(lines)


class TestJobFeng(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_job(self, q, t, release="gaiadr4"):
        job_feng.main(["--out-dir", self.d, "--release", release], q=q, get_schema=lambda ep, rel: TABS,
                      now=lambda: t, sleep=lambda s: None, fetch=fake_mrt)
        with open(os.path.join(self.d, "feng_results.json")) as fh:
            return json.load(fh)

    def test_sample_is_frozen(self):
        self.assertEqual(len(SAMPLE), 44)
        self.assertEqual(SAMPLE["85647"]["companion"], "GJ 676 A b")
        self.assertEqual(SAMPLE["85647"]["hip_in_table"], "63510")
        for r in SAMPLE.values():
            self.assertTrue(1000.0 <= float(r["per_d"]) <= 2200.0)

    def test_hold(self):
        q = make_q({"15799": 3.0})
        res = self.run_job(q, job_feng.NOT_BEFORE_UNIX + 10)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["hip_matched"], 6)
        self.assertEqual(res["neighbourhood_table"], "gaiadr4.dr3_neighbourhood")
        self.assertEqual(res["grade"]["n_graded"], 6)
        self.assertEqual(res["grade"]["n_consistent"], 5)
        self.assertEqual(res["grade"]["grade"], "FENG22_MASSES_HOLD")
        self.assertEqual(res["grade"]["status_counts"]["NO_GAIA_MATCH"], 38)
        self.assertEqual(res["mrt_check"]["verified"], 43)
        self.assertEqual(len(res["mrt_check"]["problems"]), 1)
        hipq = [a for a in q.seen if "hipparcos2_best_neighbour" in a][0]
        self.assertIn("85647", hipq)
        self.assertNotIn("63510", hipq)

    def test_forced_miss(self):
        res = self.run_job(make_q({h: 3.0 for h in HIPS[:5]}), job_feng.NOT_BEFORE_UNIX + 10)
        self.assertEqual(res["grade"]["grade"], "FENG22_MASSES_FAIL")
        self.assertEqual(res["grade"]["direction"], "FENG_TOO_LOW")
        self.assertIn("GJ 3222 c", [r["companion"] for r in res["grade"]["face_on_subset"]])

    def test_too_early(self):
        res = self.run_job(make_q({}), job_feng.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(res["status"], "TOO_EARLY")

    def test_dr3_dry_run_skips_neighbourhood_and_wait(self):
        tabs3 = {"gaiadr3.nss_two_body_orbit": TABS["gaiadr4.nss_two_body_orbit"],
                 "gaiadr3.binary_masses": {"source_id", "m2"}}
        q = make_q({})
        job_feng.main(["--out-dir", self.d, "--release", "gaiadr3"], q=q, get_schema=lambda ep, rel: tabs3,
                      now=lambda: 0, sleep=lambda s: self.fail("must not wait"), fetch=fake_mrt)
        with open(os.path.join(self.d, "feng_results.json")) as fh:
            res = json.load(fh)
        self.assertIsNone(res["neighbourhood_table"])
        self.assertEqual(res["tables"]["masses"], "gaiadr3.binary_masses")
        # orbits are keyed to DR4-style ids 200+ in the fake service, so nothing matches the DR3 ids 100+
        self.assertEqual(res["grade"]["status_counts"].get("NO_ORBIT"), 6)


if __name__ == "__main__":
    unittest.main()
