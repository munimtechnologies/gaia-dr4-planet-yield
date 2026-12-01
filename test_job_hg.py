# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""End-to-end test of job_hg (AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md) against a fake DR4 TAP service that puts
orbits in nss_multiple_orbits as well as nss_two_body_orbit. Made with AI agents working in MV2's name."""
import json
import math
import os
import re
import shutil
import tempfile
import unittest

import doograde
import fenggrade as fg
import job_hg
import xiaograde as xg

HERE = os.path.dirname(os.path.abspath(__file__))
FENG = {r["hip"]: r for r in job_hg.load_csv(os.path.join(HERE, "feng22_sample.csv"))}
DOO = doograde.load_candidates(os.path.join(HERE, "doo26_candidates.csv"))
XIAO = xg.load_sample(os.path.join(HERE, "xiao26_sample.csv"))
FENG_HIPS = ["15799", "85647", "8159", "62534", "74948", "79248"]
FENG_DR3 = {h: str(100 + i) for i, h in enumerate(FENG_HIPS)}
CONTROL_DR3 = [str(1000 + i) for i in range(1200)]
TABS = {
    "gaiadr4.nss_two_body_orbit": {"source_id", "period", "nss_solution_type", "parallax", "a_thiele_innes"},
    "gaiadr4.nss_multiple_orbits": {"source_id", "nss_solution_type", "period_1", "period_2", "parallax"},
    "gaiadr4.nss_acceleration_astro": {"source_id", "nss_solution_type"},
    "gaiadr4.nss_masses": {"source_id", "m1", "m2"},
    "gaiadr4.dr3_neighbourhood": {"source_id", "dr3_source_id", "angular_distance"},
}


def d4(d3):
    return "4" + d3


def feng_orbit(comp, sid, k=1.0, plx=20.0, inc=60.0):
    per = float(comp["per_d"])
    m1 = fg.feng_host_mass(float(comp["a_au"]), per, float(comp["mc_mj"]))
    m2 = k * float(comp["mc_mj"]) * fg.MJ_MSUN
    a_rel = (m1 + m2) ** (1 / 3) * (per / fg.YEAR_D) ** (2 / 3)
    a0 = plx * a_rel * m2 / (m1 + m2)
    return {"source_id": sid, "nss_solution_type": "Orbital", "period": str(per), "parallax": str(plx),
            "a_thiele_innes": repr(a0), "b_thiele_innes": "0", "f_thiele_innes": "0",
            "g_thiele_innes": repr(a0 * math.cos(math.radians(inc)))}


def two_orbit_row(sid, plx, p1, ti1, p2, ti2, sol="MultiOrbit"):
    r = {"source_id": sid, "nss_solution_type": sol, "parallax": repr(plx), "parallax_error": "0.02",
         "period_1": repr(p1), "period_2": repr(p2)}
    for k, v1, v2 in zip("abfg", ti1, ti2):
        r[k + "_thiele_innes_1"] = repr(v1)
        r[k + "_thiele_innes_2"] = repr(v2)
        r[k + "_thiele_innes_error_1"] = "0.005"
        r[k + "_thiele_innes_2_error"] = "0.005"
    return r


def build_store():
    nb, orb2, orbm, acc = {}, {}, {}, {}
    for h in FENG_HIPS:
        nb[FENG_DR3[h]] = [(d4(FENG_DR3[h]), "0.3")]
        orb2[d4(FENG_DR3[h])] = [feng_orbit(FENG[h], d4(FENG_DR3[h]))]
    accel_hips = []
    for c in DOO:
        s3 = c["dr3_source_id"]
        nb[s3] = [(d4(s3), "0.2")]
        hip = int(c["hip"])
        if hip == 5763:
            plx = float(c["parallax_dr3_mas"])
            p2, a0 = doograde.predicted_orbit(7.0, 2.5, 0.75, plx)
            orbm[d4(s3)] = [two_orbit_row(d4(s3), plx, 30.0, (0.002, 0.0, 0.0, 0.002), p2, (a0, 0.0, 0.0, a0))]
        elif hip == 15510:   # HD 20794: an orbit at the known planet f's period (647.6 d) is that planet
            orb2[d4(s3)] = [{"source_id": d4(s3), "nss_solution_type": "Orbital", "period": "640.0",
                             "parallax": "165.5", "a_thiele_innes": "0.1", "b_thiele_innes": "0",
                             "f_thiele_innes": "0", "g_thiele_innes": "0.1"}]
        elif hip == 114046:  # GJ 887: only a farther neighbour accelerates; the nearest-neighbour rule ignores it
            nb[s3].append(("5" + s3, "2.8"))
            acc["5" + s3] = [{"source_id": "5" + s3, "nss_solution_type": "Acceleration7"}]
        elif len(accel_hips) < 15:
            accel_hips.append(hip)
            acc[d4(s3)] = [{"source_id": d4(s3), "nss_solution_type": "Acceleration9"}]
    for s in XIAO:
        nb.setdefault(s["dr3_source_id"], [(d4(s["dr3_source_id"]), "0.2")])
        if s["companion"] == "HD 50554 b":
            plx = float(s["parallax_dr3_mas"])
            m1 = xg.implied_host_mass(float(s["a_au"]), float(s["p_d"]), float(s["m_mj"]))
            a0 = xg.predicted_a0(plx, float(s["a_au"]), float(s["m_mj"]), m1)
            ti = xg.campbell_to_thiele_innes(a0, 111.0, 30.0, 50.0)
            orbm[d4(s["dr3_source_id"])] = [two_orbit_row(d4(s["dr3_source_id"]), plx, 40.0,
                                                          (0.001, 0.0, 0.0, 0.001), float(s["p_d"]), ti)]
    for i, c in enumerate(CONTROL_DR3):
        nb[c] = [(d4(c), "0.1")]
        if i < 120:
            acc[d4(c)] = [{"source_id": d4(c), "nss_solution_type": "Acceleration7"}]
    return nb, orb2, orbm, acc, accel_hips


def ids_in(adql):
    m = re.search(r"IN \(([^)]*)\)", adql)
    return [x.strip() for x in m.group(1).split(",")] if m else []


def make_q():
    nb, orb2, orbm, acc, _ = build_store()
    seen = []

    def q(order, adql):
        seen.append(adql)
        if "non_single_star" in adql:
            return "ep", ([{"source_id": c} for c in CONTROL_DR3] if ">= 0 AND" in adql else [])
        if "hipparcos2_best_neighbour" in adql:
            return "ep", [{"original_ext_source_id": h, "source_id": FENG_DR3[h]} for h in FENG_HIPS]
        if adql.startswith("SELECT TOP 999 m2"):
            return "ep", [{"m2": "0.03"}, {"m2": "0.05"}]
        ids = ids_in(adql)
        if "dr3_neighbourhood" in adql:
            return "ep", [{"dr3_source_id": i, "source_id": s, "angular_distance": dist}
                          for i in ids for s, dist in nb.get(i, [])]
        for full, store in (("gaiadr4.nss_two_body_orbit", orb2), ("gaiadr4.nss_multiple_orbits", orbm),
                            ("gaiadr4.nss_acceleration_astro", acc)):
            if "FROM " + full + " WHERE" in adql:
                return "ep", [dict(r) for i in ids for r in store.get(i, [])]
        return "ep", []
    q.seen = seen
    return q


class TestJobHG(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def run_job(self, q, t, tabs=TABS, extra=()):
        job_hg.main(["--out-dir", self.d] + list(extra), q=q, get_schema=lambda ep, rel: tabs,
                    now=lambda: t, sleep=lambda s: None)
        with open(os.path.join(self.d, "hg_results.json")) as fh:
            return json.load(fh)

    def test_full_release_day_run(self):
        q = make_q()
        res = self.run_job(q, job_hg.NOT_BEFORE_UNIX + 10)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["tables"]["neighbourhood"][0], "gaiadr4.dr3_neighbourhood")
        self.assertEqual([t[0] for t in res["tables"]["orbit"]], ["nss_two_body_orbit", "nss_multiple_orbits"])
        self.assertEqual(res["dr3_with_several_nearest"], [])
        # Feng: six synthetic orbits at Feng's masses -> HOLD
        fgr = res["feng"]["grade"]
        self.assertEqual(fgr["n_graded"], 6)
        self.assertEqual(fgr["grade"], "FENG22_MASSES_HOLD")
        self.assertEqual(fgr["status_counts"]["NO_GAIA_MATCH"], 38)
        # Do O: 15 accelerations + HIP 5763 from a multiple-orbit row = 16 of 29; control 120 of 1200
        h1 = res["doo"]["h1"]
        self.assertEqual((h1["k_flagged"], h1["n_matched"]), (16, 29))
        self.assertEqual((h1["control_flagged"], h1["control_n"]), (120, 1200))
        self.assertEqual(h1["grade"], "DR4_CONFIRMS_MOST")
        recs = {r["hip"]: r for r in res["doo"]["records"]}
        self.assertFalse(recs[15510]["flagged"])                       # known planet f's period: excluded
        self.assertTrue(recs[15510]["reasons"][0].startswith("excluded"))
        self.assertFalse(recs[114046]["flagged"])                      # farther neighbour ignored
        self.assertTrue(recs[5763]["flagged"])
        h2 = res["doo"]["h2"]
        self.assertEqual(h2["grade"], "CONSISTENT")
        self.assertAlmostEqual(h2["m2_dr4_mj"], 7.0, places=2)
        self.assertIn("nss_multiple_orbits", h2["solution_type"])
        self.assertIn(res["doo"]["h3"]["grade"], ("STRENGTH_TRACKS", "STRENGTH_DOES_NOT_TRACK"))
        # Xiao: HD 50554 b graded from the second orbit of a multiple-orbit row
        xr = {r["companion"]: r for r in res["xiao"]["records"]}
        self.assertEqual(xr["HD 50554 b"]["status"], "GRADED")
        self.assertEqual(xr["HD 50554 b"]["grade_di"], "CONSISTENT")
        self.assertEqual(xr["HD 50554 b"]["orbit_tables_seen"], ["nss_multiple_orbits"])
        self.assertEqual(xr["HAT-P-11 c"]["status"], "NO_ORBIT")
        self.assertEqual(res["xiao"]["h2"]["grade"], "TOO_FEW_TO_GRADE")
        self.assertEqual(res["component_layout"].get("nss_multiple_orbits#2"), 2)
        self.assertTrue(os.path.exists(os.path.join(self.d, "hg_orbit_components.json")))

    def test_forced_miss_without_accelerations(self):
        q0 = make_q()

        def q(order, adql):
            if "FROM gaiadr4.nss_acceleration_astro WHERE" in adql:
                ids = set(ids_in(adql))
                return "ep", [{"source_id": d4(c), "nss_solution_type": "Acceleration7"} for c in CONTROL_DR3[:120]
                              if d4(c) in ids]
            return q0(order, adql)
        res = self.run_job(q, job_hg.NOT_BEFORE_UNIX + 10)
        h1 = res["doo"]["h1"]
        self.assertEqual(h1["k_flagged"], 1)                           # only HIP 5763's orbit
        self.assertEqual(h1["grade"], "DR4_DOES_NOT_SUPPORT")

    def test_no_control_is_ungradable_but_reported(self):
        res = self.run_job(make_q(), job_hg.NOT_BEFORE_UNIX + 10, extra=["--no-control"])
        self.assertEqual(res["doo"]["h1"]["grade"], "UNGRADABLE")
        self.assertEqual(res["doo"]["h1"]["k_flagged"], 16)

    def test_too_early(self):
        res = self.run_job(make_q(), job_hg.NOT_BEFORE_UNIX - 9 * 3600)
        self.assertEqual(res["status"], "TOO_EARLY")

    def test_dr3_dry_run(self):
        tabs3 = {"gaiadr3.nss_two_body_orbit": TABS["gaiadr4.nss_two_body_orbit"],
                 "gaiadr3.nss_acceleration_astro": {"source_id", "nss_solution_type"},
                 "gaiadr3.binary_masses": {"source_id", "m1", "m2"}}
        q = make_q()
        job_hg.main(["--out-dir", self.d, "--release", "gaiadr3", "--no-control"], q=q,
                    get_schema=lambda ep, rel: tabs3, now=lambda: 0, sleep=lambda s: self.fail("must not wait"))
        with open(os.path.join(self.d, "hg_results.json")) as fh:
            res = json.load(fh)
        self.assertEqual(res["status"], "GRADED")
        self.assertIsNone(res["tables"]["neighbourhood"])
        self.assertEqual(res["tables"]["masses"][0][1], "gaiadr3.binary_masses")
        self.assertFalse(any("dr3_neighbourhood" in a for a in q.seen))
        self.assertEqual(res["feng"]["grade"]["status_counts"].get("NO_ORBIT"), 6)


if __name__ == "__main__":
    unittest.main()
