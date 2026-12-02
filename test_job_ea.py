# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of job_ea (AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md) against a fake DR4 TAP service
and a fake DataLink download (zip of per-CCD CSV, as the DR4 prerelease epoch astrometry). No network.
Made with AI agents working in MV2's name."""
import io
import json
import os
import tempfile
import unittest
import zipfile

import job_ea
import job_hg
from test_eafit import simulate, to_csv_bytes

TABS = {
    "gaiadr4.nss_two_body_orbit": {"source_id", "period"},
    "gaiadr4.dr3_neighbourhood": {"source_id", "dr3_source_id", "angular_distance"},
}


def fake_q(order, adql):
    if "dr3_neighbourhood" in adql and job_ea.UPS_AND_DR3 in adql:
        return "ep", [{"dr3_source_id": job_ea.UPS_AND_DR3, "source_id": "9001", "angular_distance": "0.1"},
                      {"dr3_source_id": job_ea.UPS_AND_DR3, "source_id": "7777", "angular_distance": "4.0"}]
    return "ep", []


def zipped(rows):
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as z:
        z.writestr("EPOCH_ASTROMETRY-Gaia DR4 9001.csv", to_csv_bytes(rows))
    return buf.getvalue()


class TestJobEA(unittest.TestCase):
    def run_job(self, get, t):
        with tempfile.TemporaryDirectory(prefix="mv2-ea-test-") as d:
            job_ea.main(["--out-dir", d], q=fake_q, get_schema=lambda ep, rel: TABS, get=get, now=lambda: t,
                        sleep=lambda s: None)
            with open(os.path.join(d, "ea_results.json")) as fh:
                res = json.load(fh)
            res["_files"] = sorted(os.listdir(d))
            return res

    def test_release_day_run(self):
        blob = zipped(simulate())
        calls = []

        def get(url):
            calls.append(url)
            if len(calls) == 1:
                raise IOError("HTTP Error 404: first spelling not served")
            return blob
        res = self.run_job(get, job_hg.NOT_BEFORE_UNIX + 5)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["dr4_source_ids"], ["9001"])          # nearest neighbour only
        self.assertEqual(len(res["attempts"]), 2)
        self.assertIn("ID=9001", calls[0])
        self.assertEqual(res["primary"]["headline"], "FGS_SUPPORTED")
        self.assertEqual(res["primary"]["mutual"]["grade"], "MUTUAL_CONSISTENT")
        self.assertIn("sensitivity_mcarthur_ephemeris", res)
        self.assertIn("ea_transits.csv", res["_files"])
        self.assertIn("ea_download.bin", res["_files"])

    def test_no_epoch_data(self):
        def get(url):
            raise IOError("HTTP Error 404")
        res = self.run_job(get, job_hg.NOT_BEFORE_UNIX + 5)
        self.assertEqual(res["status"], "NO_EPOCH_ASTROMETRY")
        self.assertEqual(len(res["attempts"]), len(job_ea.datalink_urls("9001")))

    def test_too_early(self):
        res = self.run_job(lambda url: b"", job_hg.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(res["status"], "TOO_EARLY")


if __name__ == "__main__":
    unittest.main()
