# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of the brown-dwarf release-day job against a fake TAP service.
Made with AI agents working in MV2's name."""
import json
import os
import re
import shutil
import tempfile
import unittest

import job_bd

TABS = {
    "gaiadr4.nss_masses": {"source_id", "m1", "m2"},
    "gaiadr4.nss_two_body_orbit": {"source_id", "period", "nss_solution_type", "parallax"},
    "gaiadr4.gaia_source": {"source_id", "ra", "dec", "parallax", "phot_g_mean_mag"},
}


def r(sid, m1, m2, p, plx, g, t="Orbital"):
    return {"source_id": sid, "m1": str(m1), "m2": str(m2), "period": str(p), "nss_solution_type": t,
            "parallax": str(plx), "phot_g_mean_mag": str(g)}


JOINED = [
    r("1000000000000000000", 1.0, 0.03, 500, 10, 9),
    r("3000000000000000000", 0.9, 0.0105, 300, 20, 10),
    r("5000000000000000000", 0.7, 0.05, 1000, 6, 18),
    r("6500000000000000000", 1.0, 0.03, 500, 10, 9, "SB1"),
]


def make_q(rows=JOINED):
    seen = []

    def q(endpoints, adql):
        seen.append(adql)
        if adql.startswith("SELECT TOP 999 m2"):
            return "ep", [{"m2": "0.03"}, {"m2": "0.05"}, {"m2": "0.002"}]
        if " JOIN " in adql:
            lo, hi = map(int, re.search(r"m\.source_id >= (\d+) AND m\.source_id < (\d+)", adql).groups())
            return "ep", [dict(x) for x in rows if lo <= int(x["source_id"]) < hi]
        return "ep", []
    q.seen = seen
    return q


class TestJobBD(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_job(self, q, t, tabs=None):
        job_bd.main(["--out-dir", self.d], q=q, get_schema=lambda ep, rel: (TABS if tabs is None else tabs),
                    now=lambda: t, sleep=lambda s: None)
        with open(os.path.join(self.d, "bd_results.json")) as fh:
            return json.load(fh)

    def test_graded(self):
        q = make_q()
        res = self.run_job(q, job_bd.NOT_BEFORE_UNIX + 10)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["m2_unit"], "Msun")
        self.assertEqual(res["pieces"], job_bd.CHUNKS)
        self.assertEqual(res["analysis"]["n_holl"], 2)
        self.assertEqual(res["analysis"]["n_wc"], 2)
        self.assertEqual(res["grades"]["BD-HOLL22"]["grade"], "MISSED_LOW")
        self.assertEqual(res["grades"]["BD-WC26"]["grade"], "NOT_DISCRIMINATING")
        joins = [a for a in q.seen if " JOIN " in a]
        self.assertEqual(len(joins), job_bd.CHUNKS)
        self.assertIn("m.m2 >= 0.00945", joins[0])

    def test_no_astrometric_rows_is_ungradable(self):
        res = self.run_job(make_q([JOINED[3]]), job_bd.NOT_BEFORE_UNIX + 10)
        self.assertEqual(res["status"], "UNGRADABLE")

    def test_too_early(self):
        res = self.run_job(make_q(), job_bd.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(res["status"], "TOO_EARLY")

    def test_missing_table(self):
        tabs = {k: v for k, v in TABS.items() if "nss_masses" not in k}
        res = self.run_job(make_q(), job_bd.NOT_BEFORE_UNIX + 10, tabs)
        self.assertEqual(res["status"], "NO_TABLES")


if __name__ == "__main__":
    unittest.main()
