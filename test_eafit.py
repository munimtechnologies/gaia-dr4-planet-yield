# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests of eafit (AMENDMENT-2026-12-01-ups-and-epoch-astrometry.md) on simulated Gaia per-CCD epoch astrometry,
including forced misses (edge-on orbits must be refuted, a wrong parallax or too few transits must be ungradable).
Made with AI agents working in MV2's name."""
import csv
import gzip
import io
import math
import random
import unittest
import zipfile

import eafit as ea
import fgsgrade as fg
from test_fgsgrade import ti_from_campbell

TRUE = {"ups And c": {"inc": 7.868, "node": 236.853, "omega": 247.659},
        "ups And d": {"inc": 23.758, "node": 4.073, "omega": 252.991}}


def truth_ti(name, mass=None, inc=None):
    eph = ea.EPHEMERIS[name]
    m = ea.FGS_MASS_MJ[name] if mass is None else mass
    a0 = fg.a0_dark(ea.PLX_REF, ea.HOST_MASS, m, eph["period_d"])
    tr = TRUE[name]
    return ti_from_campbell(a0, tr["inc"] if inc is None else inc, tr["node"], tr["omega"])


def simulate(n=150, sigma=0.03, extra_noise=0.0, plx=ea.PLX_REF, pm=(-172.6, -381.0), ti=None, seed=7, ccd=9,
             bad_rows=True, time_mode="j2010", flag="true", deg=False):
    """Per-CCD rows laid out as the DR4 prerelease epoch astrometry (one row per CCD, transit_id per transit)."""
    rng = random.Random(seed)
    ti = ti or {k: truth_ti(k) for k in ea.PLANETS}
    rows = []
    for i in range(n):
        t_jd = 2456900.0 + 1960.0 * (i + 0.5) / n + rng.uniform(-2.0, 2.0)
        psi = rng.uniform(-math.pi, math.pi)
        pf = rng.uniform(-1.0, 1.0)
        s, c = math.sin(psi), math.cos(psi)
        t = (t_jd - ea.JD_J2017_5) / ea.YEAR_D
        w = (0.5 + pm[0] * t) * s + (-0.3 + pm[1] * t) * c + plx * pf
        for name in ea.PLANETS:
            X, Y = ea.kepler_xy(t_jd, ea.EPHEMERIS[name])
            A, B, F, G = ti[name]
            w += (B * X + G * Y) * s + (A * X + F * Y) * c
        if extra_noise:
            w += rng.gauss(0.0, extra_noise)
        tv = {"j2010": t_jd - ea.JD_J2010, "jd": t_jd, "mjd": t_jd - 2400000.5}[time_mode]
        base = {"source_id": "9001", "transit_id": str(1000 + i), "obs_time_tcb": repr(tv),
                "centroid_pos_error_al": repr(sigma * math.sqrt(ccd)),
                "scan_pos_angle": repr(math.degrees(psi) if deg else psi), "parallax_factor_al": repr(pf)}
        for _ in range(ccd):
            r = dict(base)
            r.update({"centroid_pos_al": repr(w), "used_by_agis_al": flag})
            rows.append(r)
        if bad_rows and i % 10 == 0:
            r = dict(base)
            r.update({"centroid_pos_al": repr(w + 50.0), "used_by_agis_al": "false"})
            rows.append(r)
    return rows


def to_csv_bytes(rows, delim=","):
    buf = io.StringIO()
    wr = csv.DictWriter(buf, fieldnames=list(rows[0]), delimiter=delim, lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
    return buf.getvalue().encode("utf-8")


def fit_rows(rows, **kw):
    tr, info = ea.transits_from_rows(rows, "9001")
    return ea.fit(tr, **kw), tr, info


class TestReading(unittest.TestCase):
    def test_kepler(self):
        eph = {"period_d": 100.0, "ecc": 0.0, "tperi_jd": 0.0}
        X, Y = ea.kepler_xy(25.0, eph)
        self.assertAlmostEqual(X, 0.0, places=12)
        self.assertAlmostEqual(Y, 1.0, places=12)
        eph = {"period_d": 100.0, "ecc": 0.3, "tperi_jd": 0.0}
        X, Y = ea.kepler_xy(0.0, eph)
        self.assertAlmostEqual(X, 0.7, places=12)
        self.assertAlmostEqual(Y, 0.0, places=12)
        X, Y = ea.kepler_xy(137.0, eph)              # 1.37 periods: E - e sin E = 2 pi 0.37
        E = math.atan2(Y / math.sqrt(1 - 0.09), X + 0.3)
        self.assertAlmostEqual((E - 0.3 * math.sin(E)) % (2 * math.pi), 2 * math.pi * 0.37, places=10)

    def test_combine_ccds_and_drop_flagged(self):
        rows = simulate(n=30)
        tr, info = ea.transits_from_rows(rows, "9001")
        self.assertEqual(len(tr), 30)
        self.assertEqual(info["n_rows_flagged"], 3)        # i = 0, 10, 20
        self.assertFalse(info["use_flag_ignored"])
        self.assertEqual(info["scan_angle_unit"], "rad")
        self.assertTrue(all(t["n_ccd"] == 9 for t in tr))
        self.assertAlmostEqual(tr[0]["sigma"], 0.03, places=12)
        self.assertAlmostEqual(tr[0]["w"], float(rows[1]["centroid_pos_al"]), places=9)
        self.assertGreater(tr[0]["t_jd"], 2456890.0)
        self.assertLess(tr[-1]["t_jd"], 2458870.0)

    def test_time_and_angle_units(self):
        ref, _ = ea.transits_from_rows(simulate(n=25), "9001")
        for kw in ({"time_mode": "jd"}, {"time_mode": "mjd"}, {"deg": True}):
            tr, info = ea.transits_from_rows(simulate(n=25, **kw), "9001")
            self.assertEqual(len(tr), 25)
            for a, b in zip(ref, tr):
                self.assertAlmostEqual(a["t_jd"], b["t_jd"], places=5)
                self.assertAlmostEqual(math.sin(a["psi"]), math.sin(b["psi"]), places=9)
                self.assertAlmostEqual(math.cos(a["psi"]), math.cos(b["psi"]), places=9)
        self.assertEqual(ea.transits_from_rows(simulate(n=25, deg=True), "9001")[1]["scan_angle_unit"], "deg")

    def test_use_flag_fallback(self):
        tr, info = ea.transits_from_rows(simulate(n=25, flag="false", bad_rows=False), "9001")
        self.assertTrue(info["use_flag_ignored"])
        self.assertEqual(len(tr), 25)

    def test_missing_column_and_other_source(self):
        rows = simulate(n=5)
        for r in rows:
            del r["parallax_factor_al"]
        self.assertEqual(ea.transits_from_rows(rows, "9001")[1]["why"], "MISSING_COLUMN_PF")
        self.assertEqual(ea.transits_from_rows(simulate(n=5), "1234")[1]["why"], "NO_USABLE_ROWS")

    def test_parse_formats(self):
        rows = simulate(n=4)
        raw = to_csv_bytes(rows)
        self.assertEqual(len(ea.parse_table(raw)), len(rows))
        zbuf = io.BytesIO()
        with zipfile.ZipFile(zbuf, "w") as z:
            z.writestr("EPOCH_ASTROMETRY-Gaia DR4 9001.csv", raw)
        self.assertEqual(len(ea.parse_table(zbuf.getvalue())), len(rows))
        self.assertEqual(len(ea.parse_table(gzip.compress(raw))), len(rows))
        ecsv = b"# %ECSV 1.0\n# ---\n# datatype: []\n" + to_csv_bytes(rows, delim=" ")
        got = ea.parse_table(ecsv)
        self.assertEqual(len(got), len(rows))
        self.assertEqual(got[2]["transit_id"], rows[2]["transit_id"])
        vot = (b'<?xml version="1.0"?><VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>'
               b'<FIELD name="transit_id" datatype="long"/><FIELD name="centroid_pos_al" datatype="double"/>'
               b'<DATA><TABLEDATA><TR><TD>1</TD><TD>0.5</TD></TR><TR><TD>2</TD><TD>-0.25</TD></TR></TABLEDATA>'
               b'</DATA></TABLE></RESOURCE></VOTABLE>')
        got = ea.parse_table(vot)
        self.assertEqual(got, [{"transit_id": "1", "centroid_pos_al": "0.5"},
                               {"transit_id": "2", "centroid_pos_al": "-0.25"}])

    def test_array_rows_expand(self):
        rows = [{"transit_id": "7", "centroid_pos_al": "[1.0, 2.0, 3.0]", "x": "5"}]
        got = ea.expand_arrays(rows)
        self.assertEqual([r["centroid_pos_al"] for r in got], ["1.0", "2.0", "3.0"])
        self.assertEqual({r["transit_id"] for r in got}, {"7"})


class TestFit(unittest.TestCase):
    def test_fgs_geometry_is_supported(self):
        r, tr, _ = fit_rows(simulate())
        self.assertEqual(r["status"], "GRADED")
        self.assertEqual(r["mode"], "absolute")
        self.assertEqual(r["jitter_mas"], 0.0)
        self.assertAlmostEqual(r["star"]["parallax_mas"], ea.PLX_REF, places=5)
        self.assertAlmostEqual(r["star"]["pmra_mas_yr"], -172.6, places=5)
        for name in ea.PLANETS:
            rec = r["records"][name]
            self.assertAlmostEqual(rec["R_best"], 1.0, places=5)
            self.assertTrue(0.95 < rec["R_median"] < 1.05)
            self.assertGreater(rec["delta_chi2"], 1000.0)
            self.assertEqual(rec["grade"], "FGS_SUPPORTED")
            self.assertAlmostEqual(rec["inc_folded_deg"], TRUE[name]["inc"], places=3)
            self.assertAlmostEqual(rec["mass_mj_from_a0"], ea.FGS_MASS_MJ[name], places=3)
        self.assertEqual(r["mutual"]["grade"], "MUTUAL_CONSISTENT")
        self.assertAlmostEqual(r["mutual"]["best_fit_deg"][1], 29.17, delta=0.1)   # the published 29.9 branch
        self.assertEqual(r["headline"], "FGS_SUPPORTED")

    def test_forced_miss_edge_on(self):
        ti = {n: truth_ti(n, mass=ea.MSINI_MJ[n], inc=88.0) for n in ea.PLANETS}
        r, _, _ = fit_rows(simulate(ti=ti))
        self.assertEqual(r["status"], "GRADED")
        self.assertAlmostEqual(r["records"]["ups And d"]["R_median"], 0.4236, delta=0.01)
        self.assertAlmostEqual(r["records"]["ups And c"]["R_median"], 0.141, delta=0.02)
        for name in ea.PLANETS:
            self.assertGreater(r["records"][name]["delta_chi2"], ea.DCHI2_DETECT)
            self.assertEqual(r["records"][name]["grade"], "FGS_REFUTED")
        self.assertEqual(r["mutual"]["grade"], "MUTUAL_INCONSISTENT")    # 52.7 or 127.1 deg
        self.assertEqual(r["headline"], "FGS_REFUTED")

    def test_noise_gives_jitter_and_still_supports(self):
        r, _, _ = fit_rows(simulate(extra_noise=0.1, seed=11))
        self.assertEqual(r["status"], "GRADED")
        self.assertTrue(0.07 < r["jitter_mas"] < 0.14)
        self.assertAlmostEqual(r["chi2"] / r["dof"], 1.0, places=3)
        for name in ea.PLANETS:
            self.assertEqual(r["records"][name]["grade"], "FGS_SUPPORTED")

    def test_residual_abscissae(self):
        r, _, _ = fit_rows(simulate(plx=0.0, pm=(0.0, 0.0)))
        self.assertEqual(r["mode"], "residuals")
        self.assertEqual(r["headline"], "FGS_SUPPORTED")

    def test_no_planet_signal_is_not_supported(self):
        ti = {n: (0.0, 0.0, 0.0, 0.0) for n in ea.PLANETS}
        r, _, _ = fit_rows(simulate(ti=ti, extra_noise=0.03, seed=5))
        for name in ea.PLANETS:
            self.assertLess(r["records"][name]["delta_chi2"], ea.DCHI2_DETECT)
            self.assertEqual(r["records"][name]["grade"], "FGS_REFUTED")    # a 1.4 / 0.6 mas orbit is excluded
        self.assertEqual(r["mutual"]["grade"], "UNGRADED")

    def test_gates(self):
        r, _, _ = fit_rows(simulate(plx=40.0))
        self.assertEqual((r["status"], r["why"]), ("UNGRADABLE", "PARALLAX_MISMATCH"))
        r, _, _ = fit_rows(simulate(n=12))
        self.assertEqual((r["status"], r["why"]), ("UNGRADABLE", "TOO_FEW_TRANSITS"))

    def test_grade_planet_bands(self):
        self.assertEqual(ea.grade_planet(100.0, 1.0, 0.9, 1.1), "FGS_SUPPORTED")
        self.assertEqual(ea.grade_planet(10.0, 1.0, 0.5, 1.5), "INCONCLUSIVE")     # not detected
        self.assertEqual(ea.grade_planet(10.0, 0.2, 0.0, 0.5), "FGS_REFUTED")      # upper limit excludes FGS
        self.assertEqual(ea.grade_planet(100.0, 2.0, 1.8, 2.2), "FGS_REFUTED")
        self.assertEqual(ea.grade_planet(100.0, 0.65, 0.6, 0.7), "INCONCLUSIVE")


if __name__ == "__main__":
    unittest.main()
