# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of job_fgs (AMENDMENT-2026-12-01-hst-fgs-masses.md) against a fake DR4 TAP service laid out as
ESA's draft DR4 data model describes nss_multiple_orbits (first orbit plain names, second orbit suffix 2).
Made with AI agents working in MV2's name."""
import json
import os
import re
import tempfile
import unittest

import fgsgrade as fg
import job_fgs
import job_hg
from test_fgsgrade import T, ti_from_campbell

UPS3, HD202206_3 = "348020482735930112", "6832155218215202944"
UPS4, HD202206_4 = "9001", "9002"
TABS = {
    "gaiadr4.nss_two_body_orbit": {"source_id", "period", "nss_solution_type", "parallax"},
    "gaiadr4.nss_multiple_orbits": {"source_id", "period", "period2", "nss_solution_type", "parallax"},
    "gaiadr4.nss_acceleration_astro": {"source_id", "nss_solution_type"},
    "gaiadr4.dr3_neighbourhood": {"source_id", "dr3_source_id", "angular_distance"},
}


def orbit_fields(name, suffix, mass=None, inc=None, plx=74.19):
    t = T[name]
    per = float(t["period_d"])
    m = float(t["fgs_mass_mj"]) if mass is None else mass
    a0 = fg.a0_dark(plx, float(t["host_mass_msun"]), m, per)
    A, B, F, G = ti_from_campbell(a0, float(t["fgs_inc_deg"]) if inc is None else inc,
                                  float(t["fgs_node_deg"] or 0), 100.0)
    out = {"period" + suffix: repr(per), "period" + suffix + "_error": "0.5"}
    for k, v in zip("abfg", (A, B, F, G)):
        out[k + "_thiele_innes" + suffix] = repr(v)
        out[k + "_thiele_innes" + suffix + "_error"] = "0.01"
    return out


def ids_in(adql):
    m = re.search(r"IN \(([^)]*)\)", adql)
    return [x.strip() for x in m.group(1).split(",")] if m else []


def make_q(edge_on=False):
    ups = {"source_id": UPS4, "nss_solution_type": "OrbitalAlternativeMultiple", "parallax": "74.19"}
    if edge_on:   # RV minimum masses, edge-on: what the FGS solution would look like if it were wrong
        ups.update(orbit_fields("ups And d", "", mass=float(T["ups And d"]["msini_mj"]), inc=88.0))
        ups.update(orbit_fields("ups And c", "2", mass=float(T["ups And c"]["msini_mj"]), inc=88.0))
    else:
        ups.update(orbit_fields("ups And d", ""))
        ups.update(orbit_fields("ups And c", "2"))
    hd = {"source_id": HD202206_4, "nss_solution_type": "Orbital", "parallax": "21.94"}
    hd.update(orbit_fields("HD 202206 B", "", mass=21.6, inc=51.0, plx=21.94))   # arXiv:2607.04396-like
    store = {"gaiadr4.nss_multiple_orbits": {UPS4: [ups]}, "gaiadr4.nss_two_body_orbit": {HD202206_4: [hd]},
             "gaiadr4.nss_acceleration_astro": {HD202206_4: [{"source_id": HD202206_4,
                                                               "nss_solution_type": "Jerk"}]}}
    nb = {UPS3: [(UPS4, "0.1")], HD202206_3: [(HD202206_4, "0.2"), ("7777", "3.0")]}
    seen = []

    def q(order, adql):
        seen.append(adql)
        ids = ids_in(adql)
        if "dr3_neighbourhood" in adql:
            return "ep", [{"dr3_source_id": i, "source_id": s, "angular_distance": d}
                          for i in ids for s, d in nb.get(i, [])]
        for full, by in store.items():
            if "FROM " + full + " WHERE" in adql:
                return "ep", [dict(r) for i in ids for r in by.get(i, [])]
        return "ep", []
    q.seen = seen
    return q


class TestJobFGS(unittest.TestCase):
    def run_job(self, q, t):
        with tempfile.TemporaryDirectory(prefix="mv2-fgs-test-") as d:
            job_fgs.main(["--out-dir", d], q=q, get_schema=lambda ep, rel: TABS, now=lambda: t,
                         sleep=lambda s: None)
            with open(os.path.join(d, "fgs_results.json")) as fh:
                return json.load(fh)

    def test_release_day_run(self):
        res = self.run_job(make_q(), job_hg.NOT_BEFORE_UNIX + 5)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["headline"], {"HD 128311": "NO_DR4_ORBIT", "HD 202206": "FGS_REFUTED",
                                           "ups And": "FGS_SUPPORTED"})
        rec = {r["companion"]: r for r in res["records"]}
        self.assertEqual(rec["ups And c"]["dr4_component"], 2)
        self.assertEqual(rec["ups And d"]["dr4_component"], 0)
        self.assertEqual(rec["ups And c"]["dr4_table"], "nss_multiple_orbits")
        self.assertAlmostEqual(rec["ups And d"]["R"], 1.0, places=6)
        self.assertTrue(0.2 < rec["HD 202206 B"]["R"] < 0.3)
        self.assertEqual(rec["HD 202206 c"]["status"], "OTHER_PERIOD")
        self.assertEqual(rec["HD 128311 c"]["status"], "NOT_IN_DR4")
        pairs = {tuple(p["pair"]): p for p in res["pairs"]}
        self.assertEqual(pairs[("ups And c", "ups And d")]["grade"], "MUTUAL_CONSISTENT")
        self.assertEqual(pairs[("HD 202206 B", "HD 202206 c")]["grade"], "UNGRADED")
        self.assertEqual(res["systems"]["HD 202206"]["dr4_source_ids"], [HD202206_4])   # nearest neighbour only
        self.assertEqual(res["systems"]["HD 202206"]["acceleration_rows"][0]["nss_solution_type"], "Jerk")

    def test_forced_miss_edge_on(self):
        res = self.run_job(make_q(edge_on=True), job_hg.NOT_BEFORE_UNIX + 5)
        self.assertEqual(res["headline"]["ups And"], "FGS_REFUTED")
        pairs = {tuple(p["pair"]): p for p in res["pairs"]}
        self.assertEqual(pairs[("ups And c", "ups And d")]["grade"], "MUTUAL_INCONSISTENT")

    def test_too_early(self):
        res = self.run_job(make_q(), job_hg.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(res["status"], "TOO_EARLY")


if __name__ == "__main__":
    unittest.main()
