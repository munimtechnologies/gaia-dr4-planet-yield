# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for epseri_ea.py (PREREG-2026-12-03-eps-eri-b-epoch-mass.md). Standard library only, no network."""
import json
import math
import os
import random
import tempfile
import unittest

import epseri_ea as ee


def synth(a0=1.16, inc=42.3, Om=14.9, om=100.0, noise=0.02, n=120, seed=7, plx=310.58, spec_name="EA"):
    rng = random.Random(seed)
    pts = []
    for k in range(n):
        t = 2456880.0 + 2000.0 * k / (n - 1) + rng.uniform(-2.0, 2.0)
        pts.append({"transit": str(k), "t_jd": t, "psi": rng.uniform(0.0, 2.0 * math.pi),
                    "pf": rng.uniform(-0.9, 0.9), "sigma": noise, "n_ccd": 1})
    ti = ee.thiele_innes(a0, inc, Om, om)
    w = ee.model_w(pts, ee.MODELS[spec_name], (5.0, -3.0, plx, -975.0, 20.0), ti)
    for p, wi in zip(pts, w):
        p["w"] = wi + rng.gauss(0.0, noise)
    return pts


class HandNumbers(unittest.TestCase):
    def test_predicted_orbit_sizes(self):
        # 0.913 M_J, P = 7.278 yr, M = 0.820, plx 310.5773: a_rel = 3.51641 au, m/(M+m) = 0.00106195 -> 1.15977 mas
        self.assertAlmostEqual(ee.a0_photocentre(0.913, ee.P_LS26_D), 1.15977, delta=0.002)
        # Benedict et al. 2006 mass 1.55 M_J at the same period: a_rel 3.51728 au, 0.00180154 -> 1.96798 mas
        self.assertAlmostEqual(ee.a0_photocentre(1.55, ee.P_LS26_D), 1.96798, delta=0.003)

    def test_mass_round_trip(self):
        for m in (0.3, 0.913, 1.55, 5.0):
            a0 = ee.a0_photocentre(m, ee.P_LS26_D)
            self.assertAlmostEqual(ee.mass_from_a0(a0, ee.P_LS26_D), m, places=6)
        self.assertEqual(ee.mass_from_a0(0.0, ee.P_LS26_D), 0.0)

    def test_period_constants(self):
        self.assertAlmostEqual(ee.P_LS26_D, 2658.2895, places=3)
        self.assertAlmostEqual(ee.P_MAWET_D, 2691.8925, places=3)
        self.assertAlmostEqual(ee.TP_LS26_JD, 2458885.53, places=3)

    def test_circular_kepler(self):
        X, Y = ee.kepler_xy(ee.JD_J2017_5 + ee.P_LS26_D / 4.0, ee.P_LS26_D, 0.0, ee.JD_J2017_5)
        self.assertAlmostEqual(X, 0.0, places=9)
        self.assertAlmostEqual(Y, 1.0, places=9)

    def test_campbell_round_trip(self):
        a, i, O, w = ee.campbell(*ee.thiele_innes(1.16, 42.3, 14.9, 100.0))
        self.assertAlmostEqual(a, 1.16, places=9)
        self.assertAlmostEqual(i, 42.3, places=7)
        self.assertAlmostEqual(O, 14.9, places=7)
        self.assertAlmostEqual(w, 100.0, places=7)
        self.assertAlmostEqual(ee.campbell(*ee.thiele_innes(1.0, 137.7, 20.0, 10.0))[1], 137.7, places=7)

    def test_fold(self):
        self.assertEqual(ee.fold_inc(42.0), 42.0)
        self.assertAlmostEqual(ee.fold_inc(137.7), 42.3, places=9)

    def test_reference_inclination(self):
        # Llop-Sayson et al. 2026 Table 2: i = 0.738 -0.068 +0.071 rad
        self.assertAlmostEqual(math.degrees(0.738), ee.REFS["llop-sayson-2026"]["inc_deg"][0], delta=0.01)
        self.assertAlmostEqual(math.degrees(0.0695), ee.REFS["llop-sayson-2026"]["inc_deg"][1], delta=0.01)


class Recovery(unittest.TestCase):
    def test_llop_sayson_world_is_confirmed(self):
        res = ee.run_model(synth(), "EA", n_draws=500)
        self.assertEqual(res["status"], "FITTED")
        self.assertEqual(res["mode"], "absolute")
        pb = res["planet_b"]
        self.assertGreater(pb["delta_chi2"], 30.0)
        self.assertAlmostEqual(pb["a0_mas"], 1.16, delta=0.1)
        self.assertAlmostEqual(pb["inc_folded_deg"], 42.3, delta=6.0)
        self.assertAlmostEqual(pb["mass_mj"], 0.913, delta=0.1)
        g = ee.grade(res)
        self.assertEqual(g["status"], "GRADED")
        self.assertTrue(g["detected"])
        self.assertEqual(g["references"]["llop-sayson-2026"]["verdict"], "CONFIRMED")
        self.assertEqual(g["headline"], "CONFIRMED")

    def test_hubble_world_refutes_primary(self):
        a0 = ee.a0_photocentre(1.55, ee.P_LS26_D)
        res = ee.run_model(synth(a0=a0, inc=30.1, Om=60.0, om=200.0, seed=11), "EA", n_draws=500)
        g = ee.grade(res)
        self.assertEqual(g["status"], "GRADED")
        self.assertAlmostEqual(g["mass_mj_p50"], 1.55, delta=0.12)
        self.assertEqual(g["references"]["llop-sayson-2026"]["mass_grade"], "INCONSISTENT")
        self.assertEqual(g["headline"], "REFUTED")
        self.assertEqual(g["references"]["benedict-2006-fgs"]["verdict"], "CONFIRMED")

    def test_no_signal_refuted_by_upper_limit(self):
        res = ee.run_model(synth(a0=0.0, seed=3), "EA", n_draws=500)
        g = ee.grade(res)
        self.assertEqual(g["status"], "GRADED")
        self.assertFalse(g["detected"])
        self.assertLess(g["mass_mj_p97.5"], 0.78)
        self.assertEqual(g["headline"], "REFUTED")
        self.assertIn("mass_upper_limit_mj", g["references"]["llop-sayson-2026"])

    def test_gates(self):
        g = ee.grade(ee.run_model(synth(plx=200.0), "EA", n_draws=100))
        self.assertEqual(g["status"], "UNGRADABLE")
        self.assertEqual(g["why"], "PARALLAX_MISMATCH")
        g = ee.grade(ee.run_model(synth(n=16), "EA", n_draws=100))
        self.assertEqual(g["status"], "UNGRADABLE")
        self.assertEqual(g["why"], "TOO_FEW_TRANSITS")
        g = ee.grade(ee.run_model(synth(n=12), "EA", n_draws=100))
        self.assertEqual(g["status"], "UNGRADABLE")
        self.assertEqual(g["why"], "TOO_FEW_POINTS")

    def test_extra_noise_absorbed_by_jitter(self):
        pts = synth(noise=0.02, seed=5)
        rng = random.Random(9)
        for p in pts:
            p["w"] += rng.gauss(0.0, 0.1)
        res = ee.run_model(pts, "EA", n_draws=200)
        self.assertGreater(res["jitter_mas"], 0.05)
        self.assertAlmostEqual(res["chi2"] / res["dof"], 1.0, delta=0.01)


class EndToEnd(unittest.TestCase):
    def csv_blob(self):
        pts = synth(n=60, seed=21, noise=0.01)
        rng = random.Random(4)
        head = ("source_id,transit_id,obs_time_tcb,centroid_pos_al,centroid_pos_error_al,scan_pos_angle,"
                "parallax_factor_al,used_by_agis_al")
        lines = [head]
        for p in pts:
            for c in range(2):
                ns = (p["t_jd"] + 0.0001 * c - ee.JD_J2010) * 8.64e13
                w = p["w"] + rng.gauss(0.0, 0.01)
                lines.append("%s,%s,%.0f,%.6f,%.4f,%.8f,%.8f,true" % (
                    ee.SOURCE_ID, "T" + p["transit"], ns, w, 0.0141, math.degrees(p["psi"]), p["pf"]))
            lines.append("%s,%s,%.0f,%.6f,%.4f,%.8f,%.8f,false" % (
                ee.SOURCE_ID, "T" + p["transit"], (p["t_jd"] - ee.JD_J2010) * 8.64e13, 999.0, 0.03,
                math.degrees(p["psi"]), p["pf"]))
        lines.append("%s,%s,%.0f,%.6f,%.4f,%.8f,%.8f,true" % (
            ee.SOURCE_ID, "Tx", (2457000.0 - ee.JD_J2010) * 8.64e13, 0.0, 2.06e8, 10.0, 0.1))
        lines.append("%s,%s,%.0f,%.6f,%.4f,%.8f,%.8f,true" % (
            "123", "Ty", (2457000.0 - ee.JD_J2010) * 8.64e13, 0.0, 0.03, 10.0, 0.1))
        return ("\n".join(lines) + "\n").encode("utf-8")

    def test_observations_and_transits(self):
        rows = ee.parse_table(self.csv_blob())
        obs, info = ee.observations(rows)
        self.assertEqual(info["scan_angle_unit"], "deg")
        self.assertEqual(info["n_not_used_by_agis"], 60)
        self.assertEqual(info["n_non_finite_or_sentinel"], 1)
        self.assertEqual(len(obs), 120)
        tr = ee.transits_from_obs(obs)
        self.assertEqual(len(tr), 60)
        self.assertAlmostEqual(tr[0]["sigma"], 0.0141 / math.sqrt(2.0), places=6)

    def test_main_with_fake_download(self):
        blob = self.csv_blob()
        calls = []

        def fake_get(url):
            calls.append(url)
            return blob
        with tempfile.TemporaryDirectory(prefix="mv2-epseri-test-") as d:
            rc = ee.main(["--out-dir", d, "--draws", "300"], get=fake_get, sleep=lambda s: None)
            self.assertEqual(rc, 0)
            with open(os.path.join(d, "epseri_ea_results.json")) as fh:
                res = json.load(fh)
            self.assertTrue(os.path.exists(os.path.join(d, "transits.csv")))
            self.assertTrue(os.path.exists(os.path.join(d, "epoch_astrometry_raw.csv")))
        self.assertEqual(len(calls), 1)
        self.assertIn("DATAMODEL_STANDARD", calls[0])
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["n_transits"], 60)
        self.assertEqual(res["grading"]["headline"], "CONFIRMED")
        for name in ("EA_acc", "EA_P737", "EA_ecc", "EA_per_ccd"):
            self.assertEqual(res["models"][name]["status"], "FITTED", name)

    def test_fetch_gives_up_cleanly(self):
        def bad_get(url):
            raise OSError("closed")
        blob, rows, url, log = ee.fetch(get=bad_get, sleep=lambda s: None, rounds=2)
        self.assertIsNone(blob)
        self.assertEqual(rows, [])
        self.assertEqual(len(log), 2 * len(ee.candidate_urls()))


if __name__ == "__main__":
    unittest.main()
