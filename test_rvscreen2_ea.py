# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for rvscreen2_ea.py (synthetic data only; no network). Made with AI agents working in MV2's name."""
import json
import math
import os
import random
import tempfile
import unittest

import epseri_ea as E
import rvscreen_ea as R
import rvscreen2_ea as S


def fake_points(planets, n=72, seed=7, sigma=0.1, base=(0.1, -0.2, 72.0, -300.0, 50.0), acc=(0.0, 0.0),
                t0=2457003.0, span=1830.0):
    """planets: list of (period_d, ecc, tperi_jd, (A, B, F, G)); acc = (RA, Dec) acceleration in mas/yr^2."""
    rng = random.Random(seed)
    pts = []
    for k in range(n):
        t = t0 + span * (k + 0.5 * rng.random()) / n
        psi = (0.7 * k + 0.3 * rng.random()) % (2.0 * math.pi)
        pf = 0.9 * math.sin(2.0 * math.pi * (t - t0) / 365.25 + psi)
        s, c = math.sin(psi), math.cos(psi)
        tt = (t - E.JD_J2017_5) / E.YEAR_D
        w = (base[0] + base[3] * tt + 0.5 * acc[0] * tt * tt) * s + \
            (base[1] + base[4] * tt + 0.5 * acc[1] * tt * tt) * c + base[2] * pf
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


def row(name, host, gid, plx, mass, P, e, tp, msini, method, prov="", bm=""):
    return {"pl_name": name, "hostname": host, "gaia_dr3_id": gid, "sy_plx": plx, "sy_gaiamag": "5",
            "sy_dist": "10", "st_mass": mass, "pl_orbper": P, "pl_orbeccen": e, "pl_orbtper": tp,
            "pl_msinij": msini, "pl_msinijerr1": "", "pl_msinijerr2": "", "pl_bmassj": bm,
            "pl_bmassjerr1": "", "pl_bmassjerr2": "", "pl_bmassprov": prov, "discoverymethod": method}


class SelectionTests(unittest.TestCase):
    def rows(self):
        return [
            row("47 UMa b", "47 UMa", "Gaia DR3 777254360337133312", "72.4528", "1.06", "1078", "0.032", "2451917",
                "2.53", "Radial Velocity"),
            row("47 UMa d", "47 UMa", "Gaia DR3 777254360337133312", "72.4528", "1.06", "14002", "0.16", "2451736",
                "1.64", "Radial Velocity"),
            row("Tiny b", "Tiny", "Gaia DR3 11", "10", "1.0", "400", "0", "", "0.5", "Radial Velocity"),
            row("Mid b", "Mid", "Gaia DR3 44", "20", "1.0", "1000", "0", "", "2.0", "Radial Velocity"),
        ]

    def test_threshold_and_acceleration(self):
        v1 = {h["hostname"] for h in R.select_targets(self.rows())}
        self.assertEqual(v1, {"47 UMa"})
        t = {h["hostname"]: h for h in S.select_targets(self.rows())}
        self.assertEqual(sorted(t), ["47 UMa", "Mid"])
        self.assertTrue(all(h["acc"] for h in t.values()))
        self.assertTrue(t["47 UMa"]["acc_v1"])
        self.assertFalse(t["Mid"]["acc_v1"])
        a0 = t["Mid"]["fit"][0]["a0_min_mas"]
        self.assertGreater(a0, 0.07)
        self.assertLess(a0, 0.08)


class NullPeriodTests(unittest.TestCase):
    def test_all_eligible(self):
        h = {"planets": [{"period_d": 1078.0}, {"period_d": 2391.0}], "fit": [{"name": "b", "period_d": 1078.0}],
             "targets": ["b"]}
        got = S.null_periods(h)
        want = [1744.204, 666.204, 1371.216, 847.308, 523.908]
        self.assertEqual(len(got), len(want))
        for g, w in zip(got, want):
            self.assertAlmostEqual(g, w, places=6)

    def test_range(self):
        h = {"planets": [{"period_d": 2000.0}], "fit": [{"name": "b", "period_d": 2000.0}], "targets": ["b"]}
        got = S.null_periods(h)
        want = [1236.0, 2544.0, 1572.0, 972.0]
        self.assertEqual(len(got), len(want))
        for g, w in zip(got, want):
            self.assertAlmostEqual(g, w, places=6)


class AccelerationTests(unittest.TestCase):
    def test_acceleration_removes_long_period_false_detection(self):
        ti = E.thiele_innes(0.35, 60.0, 110.0, 30.0)
        pts = fake_points([(900.0, 0.0, E.JD_J2017_5, ti)], acc=(0.5, -0.3), seed=21)
        pl = [{"name": "b", "period_d": 900.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5},
              {"name": "__null__", "period_d": 2200.0, "ecc_fit": 0.0, "tp_fit": E.JD_J2017_5}]
        f0 = R.fit_host(pts, {"plx_mas": 72.0, "m_star": 1.0, "acc": False}, pl, n_draws=50)
        f1 = R.fit_host(pts, {"plx_mas": 72.0, "m_star": 1.0, "acc": True}, pl, n_draws=50)
        self.assertGreater(f0["planets"]["__null__"]["delta_chi2"], 30.0)
        self.assertLess(f1["planets"]["__null__"]["delta_chi2"], 30.0)
        f2 = R.fit_host(pts, {"plx_mas": 72.0, "m_star": 1.0, "acc": True}, pl[:1], n_draws=200)
        self.assertGreater(f2["planets"]["b"]["delta_chi2"], 30.0)
        self.assertLess(abs(f2["planets"]["b"]["a0_mas"] - 0.35), 0.1)


class GateTests(unittest.TestCase):
    def host(self, arm, vals, sid):
        return {"source_id": sid, "arm": arm, "fit": {"mode": "absolute"},
                "nulls": [{"status": "FITTED", "delta_chi2": v} for v in vals]}

    def test_null_gate_arm(self):
        ok = [self.host("blind", [5.0, 5.0, 5.0], str(k)) for k in range(20)]
        one = [self.host("blind", [40.0, 5.0, 5.0], "x1")]
        two = one + [self.host("blind", [40.0, 5.0, 5.0], "x2")]
        g = S.null_gate_arm(ok + one, "blind")
        self.assertEqual((g["n_pairs"], g["n_false_detections"], g["status"]), (63, 1, "PASS"))
        self.assertEqual(S.null_gate_arm(ok + two, "blind")["status"], "FAIL")
        self.assertEqual(S.null_gate_arm(ok + one, "seen")["status"], "INSUFFICIENT")
        self.assertEqual(S.null_gate_arm(ok[:5], "blind")["status"], "INSUFFICIENT")
        f = S.null_gate_arm(ok + two, "blind", first_only=True)
        self.assertEqual((f["n_pairs"], f["n_false_detections"]), (22, 2))

    def test_headline(self):
        g = [{"status": "GRADED", "headline": "MEASURED", "new": True, "arm": "blind", "name": "x b",
              "mass_mj_p50": 2.0, "mass_mj_sigma": 0.2, "inc_folded_p50": 70.0, "nature": "PLANET"}]
        p = {"status": "PASS"}
        h = S.headline(g, p, {"seen": p, "blind": p})
        self.assertEqual(h["status"], "VALIDATED")
        self.assertEqual(h["new_true_masses"][0]["planet"], "x b")
        self.assertEqual(h["n_measured_new_blind"], 1)
        h2 = S.headline(g, p, {"seen": p, "blind": {"status": "INSUFFICIENT"}})
        self.assertEqual(h2["status"], "UNVALIDATED")
        self.assertEqual(h2["new_true_masses"], [])


class EndToEndTests(unittest.TestCase):
    def test_seen_and_blind_arms(self):
        header = ",".join(R.ARCHIVE_COLUMNS)
        arch = (header + "\n"
                "Seen b,Seen,Gaia DR3 1234,72.0,5.0,13.9,1.0,1078.0,0,,2.5,0.1,-0.1,2.5,0.1,-0.1,Msini,Radial Velocity\n"
                "Blind b,Blind,Gaia DR3 5678,40.0,6.0,25.0,1.0,900.0,0,,1.5,0.1,-0.1,1.5,0.1,-0.1,Msini,"
                "Radial Velocity\n").encode("utf-8")
        seen_pts = fake_points([(1078.0, 0.0, E.JD_J2017_5, E.thiele_innes(0.35, 60.0, 110.0, 30.0))], seed=5)
        blind_pts = fake_points([(900.0, 0.0, E.JD_J2017_5, E.thiele_innes(0.3, 50.0, 70.0, 10.0))], seed=9,
                                base=(0.3, 0.1, 40.0, 100.0, -50.0))
        blind_csv = epoch_csv(blind_pts, "5678")
        tap_urls = []

        def get(url, timeout=600):
            if "exoplanetarchive" in url:
                return b"gaia_dr3_id,sy_snum\nGaia DR3 1234,2\nGaia DR3 5678,1\n"
            if "tap-server" in url:
                tap_urls.append(url)
                return b"source_id,solution_type\n"
            if "data-server" in url and "ID=5678" in url:
                return blind_csv
            raise ValueError("unexpected url " + url)

        with tempfile.TemporaryDirectory(prefix="rvscreen2-test-") as d:
            snap = os.path.join(d, "snap")
            out = os.path.join(d, "out")
            os.makedirs(os.path.join(snap, "epoch"))
            with open(os.path.join(snap, "archive_pscomppars.csv"), "wb") as fh:
                fh.write(arch)
            with open(os.path.join(snap, "epoch", "1234.csv"), "wb") as fh:
                fh.write(epoch_csv(seen_pts, "1234"))
            dpac = {t: {} for t in R.DPAC_TABLES}
            dpac["gaiadr4.nss_two_body_orbit"]["1234"] = [
                {"source_id": "1234", "solution_type": "Orbital", "period": "1100.0", "semi_major_axis": "0.35",
                 "semi_major_axis_error": "0.04", "inclination": "60.0"}]
            with open(os.path.join(snap, "dpac_rows.json"), "w") as fh:
                json.dump(dpac, fh)
            with open(os.path.join(snap, "targets.json"), "w") as fh:
                json.dump([{"source_id": "1234", "hostname": "Seen"}], fh)
            with open(os.path.join(snap, "rvscreen_results.json"), "w") as fh:
                json.dump({"dpac_log": [{"table": t, "chunk": 0, "rows": 0} for t in R.DPAC_TABLES]}, fh)
            rc = S.main(["--snapshot-dir", snap, "--out-dir", out, "--draws", "200", "--pause", "0"],
                        get=get, sleep=lambda s: None)
            self.assertEqual(rc, 0)
            with open(os.path.join(out, "rvscreen2_results.json")) as fh:
                res = json.load(fh)
            self.assertTrue(os.path.exists(os.path.join(out, "epoch", "5678.csv")))
            self.assertFalse(os.path.exists(os.path.join(out, "epoch", "1234.csv")))
        self.assertEqual(res["status"], "GRADED")
        self.assertEqual(res["n_hosts_by_arm"], {"seen": 1, "blind": 1})
        self.assertEqual(res["n_done_by_arm"], {"seen": 1, "blind": 1})
        self.assertTrue(tap_urls)
        self.assertTrue(all("5678" in u and "1234" not in u for u in tap_urls))
        hosts = {h["hostname"]: h for h in res["hosts"]}
        self.assertEqual(hosts["Seen"]["arm"], "seen")
        self.assertEqual(hosts["Blind"]["arm"], "blind")
        self.assertTrue(hosts["Seen"]["dpac_coverage"])
        self.assertFalse(hosts["Blind"]["dpac_coverage"])
        self.assertEqual(hosts["Seen"]["sy_snum"], 2)
        self.assertEqual(hosts["Blind"]["sy_snum"], 1)
        self.assertTrue(hosts["Seen"]["fit"]["acc"])
        self.assertEqual(len(hosts["Seen"]["nulls"]), 6)
        self.assertEqual(len(hosts["Blind"]["nulls"]), 6)
        grades = {g["name"]: g for g in res["grades"]}
        self.assertTrue(grades["Seen b"]["detected"])
        self.assertFalse(grades["Seen b"]["new"])
        self.assertEqual(grades["Seen b"]["arm"], "seen")
        self.assertTrue(grades["Blind b"]["detected"])
        self.assertTrue(grades["Blind b"]["new"])
        self.assertEqual(grades["Blind b"]["rules"], S.PREREG)
        self.assertEqual(len(res["validation_pairs"]), 1)
        self.assertEqual(res["validation_pairs"][0]["arm"], "seen")
        self.assertEqual(res["null_gates"]["seen"]["status"], "INSUFFICIENT")
        self.assertEqual(res["null_gates"]["blind"]["status"], "INSUFFICIENT")
        self.assertEqual(res["headline"]["status"], "UNVALIDATED")
        self.assertEqual(res["headline"]["new_true_masses"], [])


if __name__ == "__main__":
    unittest.main()
