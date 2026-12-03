# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for upsand_ea.py (expected numbers worked by hand where marked). Made with AI agents working in MV2's name."""
import json
import math
import os
import tempfile
import unittest

import upsand_ea as ue

CSV = (
    "solution_id,source_id,transit_id,obs_time_tcb,scan_pos_angle,parallax_factor_al,centroid_pos_al,"
    "centroid_pos_error_al,used_by_agis_al\n"
    '1,348020482735930112,111,"(162284780603903631, 162284780603903631, 162284780603903631)",'
    '"(-77.4, -77.4, -77.4)",0.6028,"(NaN, 1.0, 3.0)","(2.06244512E8, 1.0, 1.0)","(false, true, true)"\n'
    '1,999,222,"(162284780603903631, 162284780603903631)","(10.0, 10.0)",0.1,"(5.0, 5.0)","(1.0, 1.0)",'
    '"(true, true)"\n'
)
CSV_ALL_UNUSED = (
    "solution_id,source_id,transit_id,obs_time_tcb,scan_pos_angle,parallax_factor_al,centroid_pos_al,"
    "centroid_pos_error_al,used_by_agis_al\n"
    '1,348020482735930112,111,"(162284780603903631, 162284780603903631)","(-77.4, -77.4)",0.6028,'
    '"(1.0, 3.0)","(1.0, 1.0)","(false, false)"\n'
)

TRUTH = {"ra_offset_mas": 0.4, "dec_offset_mas": -0.3, "parallax_mas": ue.PLX_DR3, "pmra_mas_yr": -172.6,
         "pmdec_mas_yr": -381.0}


def fgs_ti(planet, i_deg=None, a0=None, omega=100.0):
    f = ue.FGS[planet]
    a = a0 if a0 is not None else ue.a0_from_mass(planet, f["mass_mj"])
    return ue.thiele_innes(a, f["i_deg"] if i_deg is None else i_deg, f["Omega_deg"], omega)


def synthetic(ti, n=200, sigma=0.001):
    pts = []
    for i in range(n):
        t_jd = 2456863.5 + (2458869.5 - 2456863.5) * i / (n - 1)
        psi = (i * 2.399) % (2.0 * math.pi)
        pf = 0.7 * math.sin(2.0 * math.pi * (t_jd - 2457000.0) / 365.25)
        pts.append({"t_jd": t_jd, "psi": psi, "pf": pf, "sigma": sigma})
    sig = ue.model_signal(pts, ue.EPH_HARADA, ti)
    for p, s in zip(pts, sig):
        t = (p["t_jd"] - ue.JD_J2017_5) / ue.YEAR_D
        sn, cs = math.sin(p["psi"]), math.cos(p["psi"])
        p["w"] = ((TRUTH["ra_offset_mas"] + TRUTH["pmra_mas_yr"] * t) * sn
                  + (TRUTH["dec_offset_mas"] + TRUTH["pmdec_mas_yr"] * t) * cs
                  + TRUTH["parallax_mas"] * p["pf"] + s)
    return pts


class OrbitTests(unittest.TestCase):
    def test_kepler_hand(self):
        eph = {"period_d": 1000.0, "ecc": 0.3, "tperi_jd": 2457000.0}
        X, Y = ue.kepler_xy(2457000.0, eph)
        self.assertAlmostEqual(X, 0.7, places=12)
        self.assertAlmostEqual(Y, 0.0, places=12)
        X, Y = ue.kepler_xy(2457500.0, eph)          # half a period: E = pi
        self.assertAlmostEqual(X, -1.3, places=10)
        self.assertAlmostEqual(Y, 0.0, places=10)

    def test_thiele_innes_hand(self):
        for got, want in ((ue.thiele_innes(1.0, 90.0, 0.0, 0.0), (1.0, 0.0, 0.0, 0.0)),
                          (ue.thiele_innes(2.0, 0.0, 0.0, 0.0), (2.0, 0.0, 0.0, 2.0)),
                          (ue.thiele_innes(1.0, 0.0, 90.0, 0.0), (0.0, 1.0, -1.0, 0.0))):
            for g, w in zip(got, want):
                self.assertAlmostEqual(g, w, places=12)

    def test_campbell_roundtrip(self):
        for a, i, O, w in ((1.3, 60.0, 40.0, 100.0), (0.7, 120.0, 150.0, 300.0), (0.62, 7.868, 56.853, 246.0),
                           (1.39, 23.758, 4.073, 200.0), (0.5, 10.0, 5.0, 200.0)):
            a2, i2, O2, w2 = ue.campbell(*ue.thiele_innes(a, i, O, w))
            self.assertAlmostEqual(a2, a, places=9)
            self.assertAlmostEqual(i2, i, places=7)
            self.assertAlmostEqual(O2, O, places=7)
            self.assertAlmostEqual(math.cos(math.radians(w2 - w)), 1.0, places=9)

    def test_a0_fgs_hand(self):
        # d: m = 10.25 M_J = 0.0097866 M_sun, P = 3.50828 yr, a = (1.31979 * 12.3080)^(1/3) = 2.53259 au,
        #    a0 = 74.2501 * 2.53259 * 0.0097866 / 1.31979 = 1.3944 mas (v0.8.0 by-hand file: 1.3945 with P = 1281.5 d)
        self.assertLess(abs(ue.a0_from_mass("d", 10.25) - 1.3944), 0.002)
        # c: m = 13.98 M_J = 0.013348 M_sun, P = 0.660372 yr, a = (1.32335 * 0.436092)^(1/3) = 0.83256 au,
        #    a0 = 74.2501 * 0.83256 * 0.013348 / 1.32335 = 0.6235 mas (amendment: 0.62)
        self.assertLess(abs(ue.a0_from_mass("c", 13.98) - 0.6235), 0.002)
        # edge-on at the RV minimum mass: d 0.5908 mas (R = 0.4237), c 0.0888 mas (R = 0.142)
        self.assertLess(abs(ue.a0_from_mass("d", 4.33) - 0.5908), 0.002)
        self.assertLess(abs(ue.a0_from_mass("d", 4.33) / ue.a0_from_mass("d", 10.25) - 0.4237), 0.002)
        self.assertLess(abs(ue.a0_from_mass("c", 1.98) / ue.a0_from_mass("c", 13.98) - 0.142), 0.002)

    def test_mass_from_a0_hand(self):
        # DR4 two-body a0 of d, 0.53323 mas -> 3.907 M_J in the v0.11.0 by-hand file
        self.assertLess(abs(ue.mass_from_a0("d", 0.5332326539) - 3.907), 0.01)
        for p in ("c", "d"):
            self.assertAlmostEqual(ue.mass_from_a0(p, ue.a0_from_mass(p, 13.98)), 13.98, places=6)
        self.assertEqual(ue.mass_from_a0("c", 0.0), 0.0)

    def test_mutual_inclination_hand(self):
        # FGS geometry: cos T = cos 7.868 cos 23.758 + sin 7.868 sin 23.758 cos(232.780) = 0.906639 - 0.033359
        # = 0.873280 -> 29.158 deg; the other node branch (52.780) gives 0.939998 -> 19.948 deg
        lo, hi = ue.mutual_inclinations(7.868, 236.853, 23.758, 4.073)
        self.assertLess(abs(hi - 29.158), 0.05)
        self.assertLess(abs(lo - 19.948), 0.05)
        lo, hi = ue.mutual_inclinations(90.0, 56.853, 90.0, 4.073)       # both edge-on: 52.78 and 127.22
        self.assertLess(abs(lo - 52.78), 0.01)
        self.assertLess(abs(hi - 127.22), 0.01)
        self.assertLess(ue.mutual_inclinations(30.0, 10.0, 30.0, 10.0)[0], 1e-5)


class ReadTests(unittest.TestCase):
    def test_time_units(self):
        self.assertLess(abs(ue.to_jd(162284780603903631.0) - 2457075.80), 0.01)   # ns since J2010.0
        self.assertEqual(ue.to_jd(58000.0), 2458000.5)
        self.assertEqual(ue.to_jd(3000.0), 2458197.5)
        self.assertEqual(ue.to_jd(2458000.0), 2458000.0)

    def test_split_array(self):
        self.assertEqual(ue.split_array("(1.0, 2.5, NaN)"), ["1.0", "2.5", "NaN"])
        self.assertEqual(ue.split_array("[true, false]"), ["true", "false"])
        self.assertIsNone(ue.split_array("8256"))
        self.assertIsNone(ue.split_array("Gaia DR4 123"))

    def test_datalink_csv(self):
        rows = ue.parse_table(CSV.encode())
        self.assertEqual(len(rows), 2)
        obs, info = ue.observations(rows)
        self.assertEqual(info["columns"]["w"], "centroid_pos_al")
        self.assertEqual(info["scan_angle_unit"], "deg")
        self.assertEqual(len(obs), 2)
        self.assertEqual(info["n_not_used_by_agis"], 1)
        self.assertFalse(info["used_flag_ignored"])
        tr = ue.transits_from_obs(obs)
        self.assertEqual(len(tr), 1)
        self.assertAlmostEqual(tr[0]["w"], 2.0, places=12)
        self.assertAlmostEqual(tr[0]["sigma"], 1.0 / math.sqrt(2.0), places=12)
        self.assertAlmostEqual(tr[0]["psi"], math.radians(-77.4), places=12)
        self.assertAlmostEqual(tr[0]["pf"], 0.6028, places=12)
        self.assertEqual(tr[0]["n_ccd"], 2)

    def test_used_flag_ignored_only_when_nothing_left(self):
        obs, info = ue.observations(ue.parse_table(CSV_ALL_UNUSED.encode()))
        self.assertEqual(len(obs), 2)
        self.assertTrue(info["used_flag_ignored"])

    def test_fetch_retries_next_source(self):
        calls = []

        def get(url):
            calls.append(url)
            if len(calls) == 1:
                raise IOError("HTTP Error 500")
            return CSV.encode()
        slept = []
        blob, rows, url, log = ue.fetch(get=get, sleep=slept.append, rounds=2, wait_s=1)
        self.assertEqual(url, ue.candidate_urls()[1])
        self.assertEqual(len(log), 2)
        self.assertEqual(len(rows), 2)
        self.assertEqual(slept, [])

    def test_main_offline_too_few(self):
        with tempfile.TemporaryDirectory(prefix="upsand-ea-test-") as d:
            p = os.path.join(d, "in.csv")
            with open(p, "w") as fh:
                fh.write(CSV)
            ue.main(["--out-dir", d, "--input", p])
            with open(os.path.join(d, "upsand_ea_results.json")) as fh:
                res = json.load(fh)
            self.assertEqual(res["status"], "UNGRADABLE")
            self.assertEqual(res["n_transits"], 1)
            self.assertLess(abs(res["a0_fgs_mas"]["d"] - 1.3944), 0.002)


class FitTests(unittest.TestCase):
    def test_fgs_truth_is_supported_and_mutual_consistent(self):
        ti = {"c": fgs_ti("c", omega=100.0), "d": fgs_ti("d", omega=200.0)}
        res = ue.run_model(synthetic(ti), "EA", n_draws=300)
        self.assertEqual(res["status"], "FITTED")
        self.assertEqual(res["mode"], "absolute")
        self.assertEqual(res["jitter_mas"], 0.0)
        self.assertLess(abs(res["values"]["parallax_mas"] - ue.PLX_DR3), 1e-6)
        for p, node in (("c", 56.853), ("d", 4.073)):
            rec = res["planets"][p]
            self.assertLess(abs(rec["R"] - 1.0), 1e-4)
            self.assertLess(abs(rec["inc_deg"] - ue.FGS[p]["i_deg"]), 0.01)
            self.assertLess(abs(rec["node_mod180_deg"] - node), 0.01)
            self.assertGreater(rec["delta_chi2"], 1000.0)
            self.assertLess(abs(rec["mass_mj_from_a0"] - ue.FGS[p]["mass_mj"]), 0.01)
        mi = res["mutual_inclination_deg"]
        self.assertLess(abs(mi["point_upper"] - 29.158), 0.1)
        self.assertLess(abs(mi["point_lower"] - 19.948), 0.1)
        self.assertLess(abs(mi["upper"]["p50"] - 29.158), 0.5)
        g = ue.grade(res)
        self.assertEqual(g["status"], "GRADED")
        self.assertEqual(g["planets"]["c"]["grade"], "FGS_SUPPORTED")
        self.assertEqual(g["planets"]["d"]["grade"], "FGS_SUPPORTED")
        self.assertEqual(g["headline"], "FGS_SUPPORTED")
        self.assertEqual(g["mutual"]["grade"], "MUTUAL_CONSISTENT")

    def test_edge_on_minimum_masses_are_refuted(self):
        ti = {"c": fgs_ti("c", i_deg=90.0, a0=ue.a0_from_mass("c", 1.98), omega=100.0),
              "d": fgs_ti("d", i_deg=90.0, a0=ue.a0_from_mass("d", 4.33), omega=200.0)}
        res = ue.run_model(synthetic(ti), "EA", n_draws=300)
        self.assertLess(abs(res["planets"]["d"]["R"] - 0.4237), 0.002)
        self.assertLess(abs(res["planets"]["c"]["R"] - 0.142), 0.002)
        self.assertLess(abs(res["planets"]["d"]["inc_deg"] - 90.0), 0.01)
        self.assertLess(abs(res["mutual_inclination_deg"]["point_lower"] - 52.78), 0.05)
        g = ue.grade(res)
        self.assertTrue(g["planets"]["c"]["detected"] and g["planets"]["d"]["detected"])
        self.assertEqual(g["headline"], "FGS_REFUTED")
        self.assertEqual(g["mutual"]["grade"], "MUTUAL_INCONSISTENT")

    def test_no_signal_large_errors_is_inconclusive(self):
        ti = {"c": (0.0, 0.0, 0.0, 0.0), "d": (0.0, 0.0, 0.0, 0.0)}
        res = ue.run_model(synthetic(ti, sigma=5.0), "EA", n_draws=300)
        g = ue.grade(res)
        self.assertFalse(g["planets"]["c"]["detected"])
        self.assertFalse(g["planets"]["d"]["detected"])
        self.assertEqual(g["planets"]["d"]["grade"], "INCONCLUSIVE")
        self.assertEqual(g["headline"], "INCONCLUSIVE")
        self.assertEqual(g["mutual"]["grade"], "MUTUAL_UNGRADED")

    def test_other_models_and_gates(self):
        ti = {"c": fgs_ti("c"), "d": fgs_ti("d")}
        pts = synthetic(ti)
        for name in ("EA_noacc", "EA_curiel", "EA_d_only"):
            res = ue.run_model(pts, name, n_draws=50)
            self.assertEqual(res["status"], "FITTED")
        self.assertNotIn("mutual_inclination_deg", ue.run_model(pts, "EA_d_only", n_draws=50))
        self.assertEqual(ue.grade(ue.run_model(pts[:10], "EA"))["status"], "UNGRADABLE")
        for p in pts:
            p["w"] += 10.0 * p["pf"]
        res = ue.run_model(pts, "EA", n_draws=50)
        self.assertEqual(res["mode"], "PARALLAX_MISMATCH")
        self.assertEqual(ue.grade(res)["status"], "UNGRADABLE")


if __name__ == "__main__":
    unittest.main()
