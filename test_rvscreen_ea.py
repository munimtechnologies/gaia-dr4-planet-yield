# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for rvscreen_ea.py (synthetic data only; no network). Made with AI agents working in MV2's name."""
import json
import math
import os
import random
import tempfile
import unittest

import epseri_ea as E
import rvscreen_ea as R

TRUE_BASE = (0.1, -0.2, 72.0, -300.0, 50.0)


def fake_points(planets, n=72, seed=7, sigma=0.1, base=TRUE_BASE, t0=2457003.0, span=1830.0):
    """planets: list of (period_d, ecc, tperi_jd, (A, B, F, G)). Returns per-transit dicts."""
    rng = random.Random(seed)
    pts = []
    for k in range(n):
        t = t0 + span * (k + 0.5 * rng.random()) / n
        psi = (0.7 * k + 0.3 * rng.random()) % (2.0 * math.pi)
        pf = 0.9 * math.sin(2.0 * math.pi * (t - t0) / 365.25 + psi)
        s, c = math.sin(psi), math.cos(psi)
        tt = (t - E.JD_J2017_5) / E.YEAR_D
        w = (base[0] + base[3] * tt) * s + (base[1] + base[4] * tt) * c + base[2] * pf
        for (P, e, tp, ti) in planets:
            X, Y = E.kepler_xy(t, P, e, tp)
            A, B, F, G = ti
            w += (A * X + F * Y) * c + (B * X + G * Y) * s
        w += rng.gauss(0.0, sigma)
        pts.append({"transit": str(k), "t_jd": t, "psi": psi, "pf": pf, "w": w, "sigma": sigma})
    return pts


def epoch_csv(pts, sid):
    lines = ["source_id,transit_id,obs_time_tcb,centroid_pos_al,centroid_pos_error_al,scan_pos_angle,"
             "parallax_factor_al,used_by_agis_al"]
    for p in pts:
        lines.append("%s,%s,%r,%r,%r,%r,%r,true" % (sid, p["transit"], p["t_jd"], p["w"], p["sigma"],
                                                    math.degrees(p["psi"]), p["pf"]))
    return ("\n".join(lines) + "\n").encode("utf-8")


ARCHIVE_HEADER = ",".join(R.ARCHIVE_COLUMNS)


def archive_csv():
    rows = [
        "Fake b,Fake,Gaia DR3 1234,72.0,5.0,13.9,1.0,1078.0,0,,2.5,0.1,-0.1,2.5,0.1,-0.1,Msini,Radial Velocity",
        "Other b,Other,Gaia DR3 999,50.0,9.0,20.0,1.0,300.0,0,,3.0,0.1,-0.1,3.0,0.1,-0.1,Msini,Transit",
    ]
    return (ARCHIVE_HEADER + "\n" + "\n".join(rows) + "\n").encode("utf-8")


class HelperTests(unittest.TestCase):
    def test_gaia_id(self):
        self.assertEqual(R.gaia_id("Gaia DR3 777254360337133312"), "777254360337133312")
        self.assertIsNone(R.gaia_id(""))
        self.assertIsNone(R.gaia_id(None))
        self.assertIsNone(R.gaia_id("Gaia DR3"))

    def test_norm_tp(self):
        self.assertEqual(R.norm_tp(2451917.0), 2451917.0)
        self.assertAlmostEqual(R.norm_tp(51917.0), 2451917.5, places=6)
        self.assertAlmostEqual(R.norm_tp(1917.0), 2451917.0, places=6)
        self.assertIsNone(R.norm_tp(None))
        self.assertIsNone(R.norm_tp(-5.0))
        self.assertIsNone(R.norm_tp(3.0e6))

    def test_csv_checks(self):
        self.assertTrue(R.csv_has_source_id(b"source_id,solution_type\n"))
        self.assertFalse(R.csv_has_source_id(b"<html><body>error</body></html>"))
        self.assertFalse(R.csv_has_source_id(b""))
        self.assertTrue(R.csv_has_any(archive_csv(), "pl_name"))


class SelectionTests(unittest.TestCase):
    def rows(self):
        def row(name, host, gid, plx, mass, P, e, tp, msini, method, prov="", bm=""):
            return {"pl_name": name, "hostname": host, "gaia_dr3_id": gid, "sy_plx": plx, "sy_gaiamag": "5",
                    "sy_dist": "10", "st_mass": mass, "pl_orbper": P, "pl_orbeccen": e, "pl_orbtper": tp,
                    "pl_msinij": msini, "pl_msinijerr1": "", "pl_msinijerr2": "", "pl_bmassj": bm,
                    "pl_bmassjerr1": "", "pl_bmassjerr2": "", "pl_bmassprov": prov, "discoverymethod": method}
        return [
            row("47 UMa b", "47 UMa", "Gaia DR3 777254360337133312", "72.4528", "1.06", "1078", "0.032", "2451917",
                "2.53", "Radial Velocity"),
            row("47 UMa d", "47 UMa", "Gaia DR3 777254360337133312", "72.4528", "1.06", "14002", "0.16", "2451736",
                "1.64", "Radial Velocity"),
            row("47 UMa c", "47 UMa", "Gaia DR3 777254360337133312", "72.4528", "1.06", "2391", "0.098", "2452441",
                "0.54", "Radial Velocity"),
            row("Tiny b", "Tiny", "Gaia DR3 11", "10", "1.0", "400", "0", "", "0.5", "Radial Velocity"),
            row("Tr b", "Tr", "Gaia DR3 22", "50", "1.0", "300", "0", "", "3.0", "Transit"),
            row("Fb b", "Fb", "Gaia DR3 33", "20", "1.0", "800", "", "", "", "Radial Velocity", "Msini", "5.0"),
        ]

    def test_select(self):
        t = R.select_targets(self.rows())
        by = {h["hostname"]: h for h in t}
        self.assertEqual(sorted(by), ["47 UMa", "Fb"])
        u = by["47 UMa"]
        self.assertEqual(sorted(u["targets"]), ["47 UMa b", "47 UMa c"])
        self.assertTrue(u["acc"])
        self.assertEqual([p["name"] for p in u["fit"]], ["47 UMa b", "47 UMa c"])
        b = u["fit"][0]
        self.assertEqual(b["ephemeris"], "eccentric")
        self.assertLess(abs(b["a0_min_mas"] - 0.346), 0.01)
        self.assertLess(abs(u["fit"][1]["a0_min_mas"] - 0.126), 0.01)
        fb = by["Fb"]
        self.assertEqual(fb["fit"][0]["msini_mj"], 5.0)
        self.assertAlmostEqual(fb["fit"][0]["msini_err_mj"], 0.5, places=9)
        self.assertEqual(fb["fit"][0]["ephemeris"], "circular")
        self.assertFalse(fb["acc"])

    def test_null_period(self):
        h = {"planets": [{"period_d": 1078.0}, {"period_d": 2391.0}], "fit": [{"name": "b", "period_d": 1078.0}],
             "targets": ["b"]}
        self.assertAlmostEqual(R.null_period(h), 1078.0 * 1.618, places=6)
        h2 = {"planets": [{"period_d": 1000.0}, {"period_d": 1618.0}], "fit": [{"name": "b", "period_d": 1000.0}],
              "targets": ["b"]}
        self.assertAlmostEqual(R.null_period(h2), 618.0, places=6)


class FitTests(unittest.TestCase):
    def test_circular_recovery(self):
        ti = E.thiele_innes(0.35, 60.0, 110.0, 30.0)
        pts = fake_points([(1078.0, 0.0, E.JD_J2017_5, ti)])
        host = {"plx_mas": 72.0, "m_star": 1.0, "acc": False}
        planets = [{"name": "b", "period_d": 1078.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}]
        f = R.fit_host(pts, host, planets, n_draws=300)
        self.assertEqual(f["status"], "FITTED")
        self.assertEqual(f["mode"], "absolute")
        pb = f["planets"]["b"]
        self.assertGreater(pb["delta_chi2"], 30.0)
        self.assertLess(abs(pb["a0_mas"] - 0.35), 0.08)
        self.assertLess(abs(pb["inc_folded_deg"] - 60.0), 20.0)
        self.assertGreater(pb["mass_mj"], 1.5)
        self.assertLess(pb["mass_mj"], 3.5)

    def test_eccentric_recovery(self):
        ti = E.thiele_innes(0.5, 40.0, 20.0, 80.0)
        pts = fake_points([(900.0, 0.3, 2457500.0, ti)], seed=11)
        host = {"plx_mas": 72.0, "m_star": 1.0, "acc": False}
        planets = [{"name": "b", "period_d": 900.0, "ecc_fit": 0.3, "tp_fit": 2457500.0}]
        f = R.fit_host(pts, host, planets, n_draws=200)
        pb = f["planets"]["b"]
        self.assertGreater(pb["delta_chi2"], 30.0)
        self.assertLess(abs(pb["a0_mas"] - 0.5), 0.08)

    def test_two_planets_and_null(self):
        tb = E.thiele_innes(0.35, 60.0, 110.0, 30.0)
        tc = E.thiele_innes(0.25, 50.0, 70.0, 10.0)
        pts = fake_points([(1078.0, 0.0, E.JD_J2017_5, tb), (400.0, 0.0, E.JD_J2017_5, tc)], seed=3)
        host = {"plx_mas": 72.0, "m_star": 1.0, "acc": False}
        pl = [{"name": "c", "period_d": 400.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5},
              {"name": "b", "period_d": 1078.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}]
        f = R.fit_host(pts, host, pl, n_draws=200)
        self.assertGreater(f["planets"]["b"]["delta_chi2"], 30.0)
        self.assertGreater(f["planets"]["c"]["delta_chi2"], 30.0)
        nul = pl + [{"name": "__null__", "period_d": 1078.0 * 1.618, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}]
        g = R.fit_host(pts, host, nul, n_draws=50)
        self.assertLess(g["planets"]["__null__"]["delta_chi2"], 30.0)

    def test_too_few_points(self):
        pts = fake_points([], n=10)
        host = {"plx_mas": 72.0, "m_star": 1.0, "acc": True}
        pl = [{"name": "b", "period_d": 500.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}]
        self.assertEqual(R.fit_host(pts, host, pl)["status"], "TOO_FEW_POINTS")


class GradeTests(unittest.TestCase):
    PR = {"delta_chi2": 68.8,
          "mc": {"a0": {"p2.5": 0.25, "p16": 0.29, "p50": 0.33, "p84": 0.37, "p97.5": 0.42},
                 "mass_mj": {"p2.5": 1.8, "p16": 2.06, "p50": 2.36, "p84": 2.66, "p97.5": 2.96},
                 "inc_folded": {"p2.5": 46.7, "p16": 57.65, "p50": 65.9, "p84": 74.15, "p97.5": 81.4}}}
    PLANET = {"name": "x b", "msini_mj": 2.438, "msini_err_mj": 0.085, "a0_min_mas": 0.343}
    HOST = {"status": "FITTED", "n_points": 72, "mode": "absolute"}

    def test_measured(self):
        g = R.grade_planet(self.PR, self.PLANET, self.HOST, False)
        self.assertEqual(g["status"], "GRADED")
        self.assertTrue(g["detected"])
        self.assertEqual(g["headline"], "MEASURED")
        self.assertEqual(g["rv_check"], "CONSISTENT")
        self.assertEqual(g["nature"], "PLANET")
        self.assertTrue(g["new"])
        self.assertLess(abs(g["z_msini_vs_rv"] + 0.89), 0.03)
        self.assertLess(abs(g["mass_mj_sigma"] - 0.30), 1e-9)

    def test_upper_limit(self):
        pr = dict(self.PR)
        pr["delta_chi2"] = 5.0
        g = R.grade_planet(pr, self.PLANET, self.HOST, True)
        self.assertFalse(g["detected"])
        self.assertEqual(g["headline"], "UPPER_LIMIT")
        self.assertLess(abs(g["inc_folded_min_deg"] - 55.45), 0.3)
        self.assertFalse(g["new"])

    def test_ungradable(self):
        host = dict(self.HOST)
        host["mode"] = "PARALLAX_MISMATCH"
        self.assertEqual(R.grade_planet(self.PR, self.PLANET, host, False)["status"], "UNGRADABLE")
        host = dict(self.HOST)
        host["n_points"] = 12
        self.assertEqual(R.grade_planet(self.PR, self.PLANET, host, False)["why"], "TOO_FEW_TRANSITS")

    def test_nature(self):
        self.assertEqual(R.nature({"p2.5": 20.0, "p97.5": 40.0}), "BROWN_DWARF")
        self.assertEqual(R.nature({"p2.5": 90.0, "p97.5": 150.0}), "STELLAR")
        self.assertEqual(R.nature({"p2.5": 10.0, "p97.5": 16.0}), "AMBIGUOUS")


class GateTests(unittest.TestCase):
    def pairs(self, zs):
        return [{"z": z} for z in zs]

    def test_validation_gate(self):
        self.assertEqual(R.validation_gate(self.pairs([0.1, -0.5, 0.8, 1.2, -0.3]))["status"], "PASS")
        g = R.validation_gate(self.pairs([2.5, -3.0, 0.2, 2.2, -2.4]))
        self.assertEqual(g["status"], "FAIL")
        self.assertAlmostEqual(g["median_abs_z"], 2.4, places=9)
        self.assertEqual(R.validation_gate(self.pairs([0.1, 0.2, 0.3]))["status"], "INSUFFICIENT")

    def test_null_gate(self):
        ok = {"null": {"status": "FITTED", "delta_chi2": 5.0}, "fit": {"mode": "absolute"}}
        bad = {"null": {"status": "FITTED", "delta_chi2": 40.0}, "fit": {"mode": "absolute"}}
        self.assertEqual(R.null_gate([ok] * 60 + [bad])["status"], "PASS")
        self.assertEqual(R.null_gate([ok] * 57 + [bad] * 3)["status"], "FAIL")
        self.assertEqual(R.null_gate([])["status"], "INSUFFICIENT")


class EndToEndTests(unittest.TestCase):
    def run_main(self, dpac_row):
        ti = E.thiele_innes(0.35, 60.0, 110.0, 30.0)
        pts = fake_points([(1078.0, 0.0, E.JD_J2017_5, ti)], seed=5)
        ep = epoch_csv(pts, "1234")

        def get(url, timeout=600):
            if "exoplanetarchive" in url:
                return archive_csv()
            if "tap-server" in url:
                if dpac_row and "nss_two_body_orbit" in url and "nss_two_body_orbit_supp" not in url:
                    return (b"source_id,solution_type,period,semi_major_axis,semi_major_axis_error,inclination\n"
                            b"1234,Orbital,1100.0,0.35,0.04,60.0\n")
                return b"source_id,solution_type\n"
            if "data-server" in url:
                return ep
            raise ValueError("unexpected url " + url)

        with tempfile.TemporaryDirectory(prefix="rvscreen-test-") as d:
            rc = R.main(["--out-dir", d, "--draws", "200", "--pause", "0"], get=get, sleep=lambda s: None)
            self.assertEqual(rc, 0)
            with open(os.path.join(d, "rvscreen_results.json")) as fh:
                res = json.load(fh)
            self.assertTrue(os.path.exists(os.path.join(d, "epoch", "1234.csv")))
        return res

    def test_new_planet_path(self):
        res = self.run_main(False)
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["archive"]["n_hosts_selected"], 1)
        self.assertEqual(len(res["hosts"]), 1)
        g = res["grades"][0]
        self.assertEqual(g["name"], "Fake b")
        self.assertTrue(g["detected"])
        self.assertTrue(g["new"])
        self.assertEqual(res["validation_gate"]["status"], "INSUFFICIENT")
        self.assertEqual(res["headline"]["status"], "UNVALIDATED")
        self.assertEqual(res["null_gate"]["n_hosts"], 1)

    def test_dpac_covered_path(self):
        res = self.run_main(True)
        g = res["grades"][0]
        self.assertFalse(g["new"])
        self.assertEqual(len(res["validation_pairs"]), 1)
        self.assertLess(abs(res["validation_pairs"][0]["z"]), 2.0)


if __name__ == "__main__":
    unittest.main()
