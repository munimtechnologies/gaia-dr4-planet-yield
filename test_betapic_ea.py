# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for betapic_ea.py (expected numbers worked by hand where marked). Made with AI agents working in MV2's name."""
import json
import math
import os
import tempfile
import unittest

import betapic_ea as be

CSV = (
    "solution_id,source_id,transit_id,obs_time_tcb,scan_pos_angle,parallax_factor_al,centroid_pos_al,"
    "centroid_pos_error_al,used_by_agis_al\n"
    '1,4792774797545800832,111,"(274978600982187593, 274978600982187593, 274978600982187593)",'
    '"(133.0, 133.0, 133.0)",0.72,"(NaN, 1.0, 3.0)","(2.06267648E8, 1.0, 1.0)","(false, true, true)"\n'
    '1,999,222,"(274978600982187593, 274978600982187593)","(10.0, 10.0)",0.1,"(5.0, 5.0)","(1.0, 1.0)",'
    '"(true, true)"\n'
)

TRUTH = {"ra_offset_mas": 0.4, "dec_offset_mas": -0.3, "parallax_mas": be.PLX_DR4, "pmra_mas_yr": 4.65,
         "pmdec_mas_yr": 83.1}
K_TRUE = {"b": 0.0062, "c": 0.0048}


def synthetic(n=200, sigma=0.01):
    eph = be.ephemerides()
    ti = {p: be.rel_ti(p) for p in ("b", "c")}
    pts = []
    for i in range(n):
        t_jd = 2456863.5 + (2458869.5 - 2456863.5) * i / (n - 1)
        psi = (i * 2.399) % (2.0 * math.pi)
        pf = 0.7 * math.sin(2.0 * math.pi * (t_jd - 2457000.0) / 365.25)
        pts.append({"t_jd": t_jd, "psi": psi, "pf": pf, "sigma": sigma})
    sig = be.model_signal(pts, eph, ti, K_TRUE)
    for p, s in zip(pts, sig):
        t = (p["t_jd"] - be.JD_J2017_5) / be.YEAR_D
        sn, cs = math.sin(p["psi"]), math.cos(p["psi"])
        p["w"] = ((TRUTH["ra_offset_mas"] + TRUTH["pmra_mas_yr"] * t) * sn
                  + (TRUTH["dec_offset_mas"] + TRUTH["pmdec_mas_yr"] * t) * cs
                  + TRUTH["parallax_mas"] * p["pf"] + s)
    return pts


class OrbitTests(unittest.TestCase):
    def test_kepler_hand(self):
        eph = {"period_d": 1000.0, "ecc": 0.3, "tperi_jd": 2457000.0}
        X, Y = be.kepler_xy(2457000.0, eph)
        self.assertAlmostEqual(X, 0.7, places=12)
        self.assertAlmostEqual(Y, 0.0, places=12)
        X, Y = be.kepler_xy(2457500.0, eph)          # half a period: E = pi
        self.assertAlmostEqual(X, -1.3, places=10)
        self.assertAlmostEqual(Y, 0.0, places=10)

    def test_thiele_innes_hand(self):
        for got, want in ((be.thiele_innes(1.0, 90.0, 0.0, 0.0), (1.0, 0.0, 0.0, 0.0)),
                          (be.thiele_innes(2.0, 0.0, 0.0, 0.0), (2.0, 0.0, 0.0, 2.0)),
                          (be.thiele_innes(1.0, 0.0, 90.0, 0.0), (0.0, 1.0, -1.0, 0.0))):
            for g, w in zip(got, want):
                self.assertAlmostEqual(g, w, places=12)

    def test_campbell_roundtrip(self):
        for a, i, O, w in ((1.3, 60.0, 40.0, 100.0), (0.7, 120.0, 150.0, 300.0), (2.0, 88.95, 31.06, 246.0),
                           (0.5, 10.0, 5.0, 200.0)):
            a2, i2, O2, w2 = be.campbell(*be.thiele_innes(a, i, O, w))
            self.assertAlmostEqual(a2, a, places=9)
            self.assertAlmostEqual(i2, i, places=7)
            self.assertAlmostEqual(O2, O, places=7)
            self.assertAlmostEqual(math.cos(math.radians(w2 - w)), 1.0, places=9)

    def test_periods_hand(self):
        per = be.periods_d()
        self.assertLess(abs(per["c"] - 1208.43), 0.5)    # sqrt(2.68^3 / 1.758488) yr
        self.assertLess(abs(per["b"] - 8591.0), 2.0)     # sqrt(9.93^3 / 1.769850) yr
        eph = be.ephemerides()
        self.assertLess(abs(eph["c"]["tperi_jd"] - 2459875.41), 0.4)   # MJD 59000 + 0.724 P_c
        self.assertEqual(be.ephemerides(1221.0)["c"]["period_d"], 1221.0)

    def test_masses_hand(self):
        self.assertLess(abs(be.mass_c_mj(0.0048) - 8.840), 0.01)
        self.assertLess(abs(be.mass_b_mj(0.0062, 8.840) - 11.49), 0.02)
        k = 8.89 * be.MJUP_MSUN / (be.M_STAR + 8.89 * be.MJUP_MSUN)
        self.assertAlmostEqual(be.mass_c_mj(k), 8.89, places=9)


class ReadTests(unittest.TestCase):
    def test_time_units(self):
        self.assertLess(abs(be.to_jd(274978600982187593.0) - 2458380.1227), 1e-3)   # ns since J2010.0
        self.assertEqual(be.to_jd(58000.0), 2458000.5)
        self.assertEqual(be.to_jd(3000.0), 2458197.5)
        self.assertEqual(be.to_jd(2458000.0), 2458000.0)

    def test_split_array(self):
        self.assertEqual(be.split_array("(1.0, 2.5, NaN)"), ["1.0", "2.5", "NaN"])
        self.assertEqual(be.split_array("[true, false]"), ["true", "false"])
        self.assertIsNone(be.split_array("8256"))
        self.assertIsNone(be.split_array("Gaia DR4 123"))

    def test_datalink_csv(self):
        rows = be.parse_table(CSV.encode())
        self.assertEqual(len(rows), 2)
        obs, info = be.observations(rows)
        self.assertEqual(info["columns"]["w"], "centroid_pos_al")
        self.assertEqual(info["scan_angle_unit"], "deg")
        self.assertEqual(len(obs), 2)
        self.assertEqual(info["n_not_used_by_agis"], 1)
        tr = be.transits_from_obs(obs)
        self.assertEqual(len(tr), 1)
        self.assertAlmostEqual(tr[0]["w"], 2.0, places=12)
        self.assertAlmostEqual(tr[0]["sigma"], 1.0 / math.sqrt(2.0), places=12)
        self.assertAlmostEqual(tr[0]["psi"], math.radians(133.0), places=12)
        self.assertAlmostEqual(tr[0]["pf"], 0.72, places=12)
        self.assertEqual(tr[0]["n_ccd"], 2)

    def test_fetch_retries_next_source(self):
        calls = []

        def get(url):
            calls.append(url)
            if len(calls) == 1:
                raise IOError("HTTP Error 500")
            return CSV.encode()
        slept = []
        blob, rows, url, log = be.fetch(get=get, sleep=slept.append, rounds=2, wait_s=1)
        self.assertEqual(url, be.candidate_urls()[1])
        self.assertEqual(len(log), 2)
        self.assertEqual(len(rows), 2)
        self.assertEqual(slept, [])

    def test_main_offline_too_few(self):
        with tempfile.TemporaryDirectory(prefix="betapic-ea-test-") as d:
            p = os.path.join(d, "in.csv")
            with open(p, "w") as fh:
                fh.write(CSV)
            be.main(["--out-dir", d, "--input", p])
            with open(os.path.join(d, "betapic_ea_results.json")) as fh:
                res = json.load(fh)
            self.assertEqual(res["status"], "UNGRADABLE")
            self.assertEqual(res["n_transits"], 1)


class FitTests(unittest.TestCase):
    def test_joint_model_recovers_truth(self):
        res = be.run_model(synthetic(), "J")
        self.assertEqual(res["status"], "FITTED")
        self.assertEqual(res["mode"], "absolute")
        self.assertEqual(res["jitter_mas"], 0.0)
        self.assertLess(abs(res["values"]["k_c"] - K_TRUE["c"]), 1e-7)
        self.assertLess(abs(res["values"]["k_b"] - K_TRUE["b"]), 1e-7)
        self.assertLess(abs(res["values"]["parallax_mas"] - be.PLX_DR4), 1e-6)
        self.assertLess(abs(res["masses"]["c"]["mass_mj"] - 8.840), 0.01)
        self.assertLess(abs(res["masses"]["b"]["mass_mj"] - 11.49), 0.02)
        self.assertLess(abs(res["masses"]["c"]["a0_mas"] - 0.66031), 1e-4)   # 0.0048 * 2.68 * 51.3286
        g = be.grade(res)
        self.assertEqual(g["status"], "GRADED")
        self.assertEqual(g["planets"]["c"]["grade"], "CONSISTENT")
        self.assertEqual(g["planets"]["b"]["grade"], "CONSISTENT")
        self.assertTrue(g["b_mass_beats_gravity_rv_precision"])

    def test_free_c_orbit_recovers_gravity_geometry(self):
        res = be.run_model(synthetic(), "F_c_b", n_draws=200)
        f = res["free_c"]
        self.assertLess(abs(f["a0_mas"] - 0.66031), 1e-4)
        self.assertLess(abs(f["inc_deg"] - 88.95), 1e-3)
        self.assertLess(abs(f["node_mod180_deg"] - 31.06), 1e-3)
        self.assertAlmostEqual(math.cos(math.radians(f["omega_star_deg"] - 246.0)), 1.0, places=6)
        self.assertLess(abs(res["values"]["k_b"] - K_TRUE["b"]), 1e-6)

    def test_negative_k_c_flags_convention(self):
        pts = synthetic()
        res = be.run_model(pts, "J")
        res["masses"]["c"]["snr"] = -4.0
        self.assertEqual(be.grade(res)["status"], "CONVENTION_FLAG")

    def test_parallax_mismatch_ungradable(self):
        pts = synthetic()
        for p in pts:
            p["w"] += 10.0 * p["pf"]
        res = be.run_model(pts, "J")
        self.assertEqual(res["mode"], "PARALLAX_MISMATCH")
        self.assertEqual(be.grade(res)["status"], "UNGRADABLE")


if __name__ == "__main__":
    unittest.main()
