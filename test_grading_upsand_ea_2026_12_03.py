# Copyright 2026 MV2, Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
"""Hand checks of the 3 December 2026 grading of upsilon Andromedae c and d (Gaia DR4 epoch astrometry).

Reads results/upsand-ea-2026-12-03/upsand_ea_results.json and transits.csv (output of job upsand-ea-v1,
upsand_ea.py v0.16.0) and re-derives the grade from the frozen v0.9.0 rules, the Thiele-Innes -> a0 / i
conversion, the Hubble FGS predictions and the post-hoc numbers in GRADING-2026-12-03-ups-and-epoch-astrometry.md.
Standard library only.
"""
import csv
import json
import math
import os
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
RES_DIR = os.path.join(HERE, "results", "upsand-ea-2026-12-03")
MJ_MSUN = 0.000954792
M_STAR = 1.31
YEAR_D = 365.25


def load():
    with open(os.path.join(RES_DIR, "upsand_ea_results.json"), encoding="utf-8") as f:
        return json.load(f)


def ti_to_a0_inc(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2.0
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt(max(u * u - v * v, 0.0)))
    inc = math.degrees(math.acos(v / (a0 * a0)))
    return a0, inc


def a0_photocentre(m_mj, period_d, plx_mas, m_star=M_STAR):
    m = m_mj * MJ_MSUN
    a_rel = ((m_star + m) * (period_d / YEAR_D) ** 2) ** (1.0 / 3.0)
    return plx_mas * a_rel * m / (m_star + m)


def mass_from_a0(a0_mas, period_d, plx_mas):
    lo, hi = 1e-7, 0.2  # solar masses
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if a0_photocentre(mid / MJ_MSUN, period_d, plx_mas) < a0_mas:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) / MJ_MSUN


def grade(planet):
    """Frozen v0.9.0 per-planet rule."""
    det = planet["delta_chi2"] >= 30.0
    r = planet["mc"]["R"]
    if r["p97.5"] < 0.60 or (det and r["p2.5"] > 1.67):
        return "FGS_REFUTED"
    if det and 0.70 <= r["p50"] <= 1.43:
        return "FGS_SUPPORTED"
    return "INCONCLUSIVE"


class GradeTests(unittest.TestCase):
    def setUp(self):
        self.r = load()
        self.ea = self.r["models"]["EA"]

    def test_status_and_version(self):
        self.assertEqual(self.r["status"], "GRADED")
        self.assertEqual(self.r["version"], "0.16.0")
        self.assertEqual(self.r["source_id"], "348020482735930112")
        self.assertEqual(self.ea["ephemeris"], "harada")

    def test_gates(self):
        self.assertGreaterEqual(self.r["n_transits"], 20)
        self.assertEqual(self.r["n_transits"], 59)
        self.assertLessEqual(abs(self.ea["values"]["parallax_mas"] - 74.19), 3.0)

    def test_regrade_from_frozen_rules(self):
        c = self.ea["planets"]["c"]
        d = self.ea["planets"]["d"]
        self.assertLess(c["delta_chi2"], 30.0)      # c not detected (2.15)
        self.assertGreaterEqual(d["delta_chi2"], 30.0)  # d detected (50.3)
        self.assertLess(c["mc"]["R"]["p97.5"], 0.60)    # 0.547
        self.assertLess(d["mc"]["R"]["p97.5"], 0.60)    # 0.505
        self.assertEqual(grade(c), "FGS_REFUTED")
        self.assertEqual(grade(d), "FGS_REFUTED")
        g = self.r["grading"]
        self.assertEqual(g["planets"]["c"]["grade"], "FGS_REFUTED")
        self.assertEqual(g["planets"]["d"]["grade"], "FGS_REFUTED")
        self.assertEqual(g["headline"], "FGS_REFUTED")
        self.assertEqual(g["mutual"]["grade"], "MUTUAL_UNGRADED")

    def test_every_reported_variant_agrees(self):
        for name in ("EA_noacc", "EA_curiel", "EA_per_ccd"):
            m = self.r["models"][name]
            self.assertEqual(m["status"], "FITTED")
            self.assertEqual(grade(m["planets"]["c"]), "FGS_REFUTED", name)
            self.assertEqual(grade(m["planets"]["d"]), "FGS_REFUTED", name)
        self.assertEqual(grade(self.r["models"]["EA_d_only"]["planets"]["d"]), "FGS_REFUTED")

    def test_thiele_innes_conversion_by_hand(self):
        for p, a0_hand, inc_hand in (("c", 0.095934, 30.90), ("d", 0.508912, 95.375)):
            pl = self.ea["planets"][p]
            a0, inc = ti_to_a0_inc(*pl["thiele_innes_mas"])
            self.assertAlmostEqual(a0, pl["a0_mas"], places=9)
            self.assertAlmostEqual(inc, pl["inc_deg"], places=6)
            self.assertAlmostEqual(a0, a0_hand, places=4)
            self.assertAlmostEqual(inc, inc_hand, delta=0.02)

    def test_fgs_predictions_by_hand(self):
        plx = self.r["plx_scale_mas"]
        self.assertAlmostEqual(plx, 74.2501, places=3)
        pc = a0_photocentre(13.98, 241.201, plx)
        pd = a0_photocentre(10.25, 1281.4, plx)
        self.assertAlmostEqual(pc / self.r["a0_fgs_mas"]["c"], 1.0, delta=0.002)
        self.assertAlmostEqual(pd / self.r["a0_fgs_mas"]["d"], 1.0, delta=0.002)
        ec = a0_photocentre(1.98, 241.201, plx)
        self.assertAlmostEqual(ec / self.r["a0_edge_on_min_mass_mas"]["c"], 1.0, delta=0.002)
        self.assertAlmostEqual(self.ea["planets"]["c"]["R"],
                               self.ea["planets"]["c"]["a0_mas"] / self.r["a0_fgs_mas"]["c"], places=6)

    def test_hubble_c_would_have_been_detected(self):
        # Post hoc, approximate: delta chi^2 of an FGS-size c orbit given the fitted Thiele-Innes errors.
        a0 = self.r["a0_fgs_mas"]["c"]
        i = math.radians(7.868)
        ti_sq = a0 * a0 * (1.0 + math.cos(i) ** 2)
        self.assertAlmostEqual(ti_sq, 0.770, delta=0.002)
        errs = self.ea["planets"]["c"]["thiele_innes_err_mas"]
        mean_var = sum(e * e for e in errs) / 4.0
        dchi2 = ti_sq / mean_var
        self.assertGreater(dchi2, 80.0)
        self.assertLess(dchi2, 110.0)

    def test_upper_limit_on_c_mass(self):
        plx = self.r["plx_scale_mas"]
        c = self.ea["planets"]["c"]
        m_point = mass_from_a0(c["a0_mas"], 241.201, plx)
        self.assertAlmostEqual(m_point, c["mass_mj_from_a0"], delta=0.005)
        a0_hi = c["mc"]["a0"]["p97.5"]
        self.assertAlmostEqual(a0_hi, c["mc"]["R"]["p97.5"] * self.r["a0_fgs_mas"]["c"], places=4)
        m_hi = mass_from_a0(a0_hi, 241.201, plx)
        self.assertGreater(m_hi, 7.5)
        self.assertLess(m_hi, 7.75)
        i_min = math.degrees(math.asin(1.98 / m_hi))
        self.assertGreater(i_min, 14.8)
        self.assertLess(i_min, 15.4)

    def test_near_minimum_masses(self):
        c = self.ea["planets"]["c"]
        d = self.ea["planets"]["d"]
        self.assertAlmostEqual(c["a0_mas"] / c["a0_edge_on_min_mass_mas"], 1.08, delta=0.01)
        self.assertAlmostEqual(d["a0_mas"] / d["a0_edge_on_min_mass_mas"], 0.8615, delta=0.002)

    def test_transit_table(self):
        with open(os.path.join(RES_DIR, "transits.csv"), encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows), self.r["n_transits"])
        t = sorted(float(x["t_jd"]) for x in rows)
        self.assertAlmostEqual(t[0], self.r["time_span_jd"][0], places=5)
        self.assertAlmostEqual(t[-1], self.r["time_span_jd"][1], places=5)
        # 690 per-CCD rows; 176 not used by AGIS were dropped; the 514 kept are merged into 59 transits.
        self.assertEqual(sum(int(x["n_ccd"]) for x in rows), self.r["n_ccd_observations"])
        self.assertEqual(self.r["n_ccd_observations"], 514)
        info = self.r["observation_info"]
        self.assertEqual(info["n_rows_expanded"] - info["n_not_used_by_agis"], 514)


if __name__ == "__main__":
    unittest.main()
