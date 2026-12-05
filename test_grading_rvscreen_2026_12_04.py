# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Hand checks of GRADING-2026-12-04-rv-screen-v1.md.

Reads the saved output of the pre-registered screen (rvscreen_ea.py v0.21.0, run 4 December 2026 13:03-16:21 UTC) and
recomputes both frozen controls, the six null false detections and their period pattern, the headline counts, the 19
unclaimed candidates, and one orbit (HD 8673 b: Thiele-Innes -> a0, inclination, mass). Standard library only.
Made with AI agents working in MV2's name.
"""
import json
import math
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.join(HERE, "results", "rvscreen-2026-12-04")
MJ_MSUN = 9.547919e-4
YEAR_D = 365.25

CANDIDATES = {"HD 14067 b", "GJ 3512 c", "GJ 3512 b", "HD 128311 b", "HD 128311 c", "Kepler-407 c", "HD 1605 c",
              "HD 8673 b", "HD 28185 b", "HD 290327 b", "GJ 179 b", "K2-232 c", "HD 106270 b", "BD-210397 b",
              "HD 11506 b", "HD 74156 c", "HIP 67537 b", "HD 117207 b", "HD 67087 c"}
NULL_HITS = {"HD 175167", "HD 196885 A", "BD+63 1405", "HD 8673", "HD 70642", "HD 70573"}


def load(name):
    with open(os.path.join(SUB, name), encoding="utf-8") as f:
        return json.load(f)


def median(xs):
    s = sorted(xs)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def ti_to_a0_inc(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt(max(u * u - v * v, 0.0)))
    return a0, math.degrees(math.acos(v / (a0 * a0)))


def a0_photocentre(m_mj, period_d, plx_mas, m_star):
    m = m_mj * MJ_MSUN
    a_rel = ((m_star + m) * (period_d / YEAR_D) ** 2) ** (1.0 / 3.0)
    return plx_mas * a_rel * m / (m_star + m)


def mass_from_a0(a0, period_d, plx_mas, m_star):
    lo, hi = 0.0, 200.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if a0_photocentre(mid, period_d, plx_mas, m_star) < a0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


class ScreenV1Tests(unittest.TestCase):
    R = None

    @classmethod
    def setUpClass(cls):
        cls.R = load("rvscreen_results.json")

    def null_rows(self):
        out = []
        for h in self.R["hosts"]:
            nl = h.get("null") or {}
            if nl.get("status") == "FITTED" and (h.get("fit") or {}).get("mode") == "absolute":
                out.append((h["hostname"], nl["period_d"], nl["delta_chi2"], h["fit"]["acc"]))
        return out

    def test_prereg(self):
        self.assertEqual(self.R["version"], "0.21.0")
        self.assertEqual(self.R["prereg"], "PREREG-2026-12-04-rv-planet-true-masses.md")
        self.assertEqual(self.R["archive"]["n_hosts_selected"], 119)

    def test_null_control_fails(self):
        rows = self.null_rows()
        self.assertEqual(len(rows), 84)
        hits = [r for r in rows if r[2] >= 30.0]
        self.assertEqual(len(hits), 6)
        self.assertGreater(6 / 84.0, 0.02)
        self.assertEqual({r[0] for r in hits}, NULL_HITS)
        g = self.R["null_gate"]
        self.assertEqual((g["n_hosts"], g["n_false_detections"], g["status"]), (84, 6, "FAIL"))

    def test_null_pattern(self):
        rows = self.null_rows()
        hits = [r for r in rows if r[2] >= 30.0]
        self.assertTrue(all(r[1] >= 1300.0 for r in hits))
        self.assertTrue(all(r[3] is False for r in hits))
        short = [r for r in rows if r[1] < 1300.0]
        self.assertEqual(len(short), 25)
        self.assertEqual(sum(1 for r in short if r[2] >= 30.0), 0)
        vals = [r[2] for r in rows]
        self.assertLess(abs(median(vals) - 4.64), 0.01)
        self.assertEqual(sum(1 for v in vals if v >= 10.0), 15)
        self.assertLess(abs(6.0 * math.exp(-5.0) - 0.0404), 0.0005)

    def test_validation_control_passes(self):
        pairs = self.R["validation_pairs"]
        self.assertEqual(len(pairs), 37)
        az = [abs(p["z"]) for p in pairs]
        self.assertLess(abs(median(az) - 0.4753), 0.001)
        self.assertEqual(sum(1 for x in az if x <= 2.0), 35)
        self.assertEqual(self.R["validation_gate"]["status"], "PASS")

    def test_headline(self):
        h = self.R["headline"]
        self.assertEqual(h["status"], "UNVALIDATED")
        self.assertEqual(h["new_true_masses"], [])
        self.assertEqual((h["n_graded"], h["n_measured"], h["n_measured_new"], h["n_upper_limits"],
                          h["n_rv_inconsistent"]), (86, 64, 19, 16, 6))
        new = {g["name"] for g in self.R["grades"] if g.get("headline") == "MEASURED" and g.get("new")}
        self.assertEqual(new, CANDIDATES)

    def test_missing_epoch_data(self):
        miss = [h["hostname"] for h in self.R["hosts"] if h.get("status") == "NO_EPOCH_DATA"]
        self.assertEqual(len(miss), 35)
        for name in ("47 UMa", "eps Eri", "gam Cep", "HD 202206", "HD 190360"):
            self.assertIn(name, miss)

    def test_hd8673b_orbit_by_hand(self):
        host = [h for h in self.R["hosts"] if h["hostname"] == "HD 8673"][0]
        pb = host["fit"]["planets"]["HD 8673 b"]
        a0, inc = ti_to_a0_inc(*pb["thiele_innes_mas"])
        self.assertAlmostEqual(a0, 0.65353, places=4)
        self.assertAlmostEqual(inc, 93.49, places=1)
        self.assertAlmostEqual(a0, pb["a0_mas"], places=9)
        tg = [t for t in load("targets.json") if t["hostname"] == "HD 8673"][0]
        m = mass_from_a0(a0, pb["period_d"], tg["plx_mas"], tg["m_star"])
        self.assertLess(abs(m - pb["mass_mj"]), 1e-4)


if __name__ == "__main__":
    unittest.main()
