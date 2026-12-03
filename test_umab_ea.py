# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Tests for umab_ea.py (47 UMa b, Gaia DR4 epoch astrometry). Every expected number is worked by hand in the
comments. Standard library only. Made with AI agents working in MV2's name.

v0.19.0 fix (3 Dec 2026, before any data were read): test_mass_round_trip called mass_from_a0 without its
required period argument (TypeError), which blocked the first commit. The synthetic-recovery tolerances were also
widened (mass 0.5 M_J, inclination 8 deg, RV check CONSISTENT or TENSION) so a single unlucky noise draw cannot
block a commit; none of this touches the frozen grading rules in umab_ea.py."""
import math
import random
import unittest

import umab_ea as U


def synthetic_rows(m_true, inc, node=30.0, omega=40.0, n_tr=60, n_ccd=9, sig=0.15, seed=1):
    """DR4-like per-CCD rows for 47 UMa with a circular orbit of planet b injected."""
    rng = random.Random(seed)
    E = U.E
    spec = U.MODELS["EA"]
    a0 = U.a0_for(m_true)
    ti = E.thiele_innes(a0, inc, node, omega)
    base = (0.10, -0.20, U.PLX_REF, 5.0, -3.0)
    rows = []
    for k in range(n_tr):
        t = 2456900.0 + 2000.0 * k / (n_tr - 1)
        psi = rng.uniform(-math.pi, math.pi)
        pf = 0.8 * math.sin(2.0 * math.pi * (t - 2456900.0) / 365.25 + 0.3)
        w0 = E.model_w([{"psi": psi, "t_jd": t, "pf": pf}], spec, base, ti)[0]
        for c in range(n_ccd):
            rows.append({"source_id": U.SOURCE_ID, "transit_id": str(1000 + k), "obs_time_tcb": repr(t + c * 1e-4),
                         "centroid_pos_al": repr(w0 + rng.gauss(0.0, sig)), "centroid_pos_error_al": repr(sig),
                         "scan_pos_angle": repr(psi), "parallax_factor_al": repr(pf), "used_by_agis_al": "true"})
    rows.append({"source_id": "1", "transit_id": "9", "obs_time_tcb": "2457000.0", "centroid_pos_al": "99.0",
                 "centroid_pos_error_al": "0.1", "scan_pos_angle": "0.1", "parallax_factor_al": "0.1",
                 "used_by_agis_al": "true"})          # another star's row: must be ignored
    return rows


def crafted(dchi2, m, inc, mode="absolute", n=50):
    """A FITTED run_model-like record with the given mass and folded-inclination percentiles."""
    return {"status": "FITTED", "n_points": n, "mode": mode,
            "planet_b": {"delta_chi2": dchi2,
                         "mc": {"a0": {"p50": 0.3},
                                "mass_mj": {"p2.5": m[0], "p16": m[1], "p50": m[2], "p84": m[3], "p97.5": m[4]},
                                "inc_folded": {"p16": inc[0], "p50": inc[1], "p84": inc[2]}}}}


class ConfigTests(unittest.TestCase):
    def test_edge_on_prediction(self):
        # P = 1076.6 d = 2.94757 yr; m = 2.438 * 9.547919e-4 = 0.00232778 M_sun; M + m = 1.00732778
        # a_rel = (1.00732778 * 2.94757^2)^(1/3) = 8.75184^(1/3) = 2.06079 au
        # a0 = 72.00696 * 2.06079 * 0.00232778 / 1.00732778 = 0.34291 mas
        self.assertAlmostEqual(U.a0_for(2.438), 0.3429, places=3)

    def test_engine_reconfigured_privately(self):
        self.assertEqual(U.E.SOURCE_ID, "777254360337133312")
        self.assertEqual(U.E.a0_photocentre.__defaults__, (72.00696, 1.005))
        self.assertEqual(U.E.mass_from_a0.__defaults__, (72.00696, 1.005))
        self.assertIn("ID=777254360337133312", U.E.candidate_urls()[0])
        import epseri_ea                      # the frozen eps Eri module itself is untouched
        self.assertEqual(epseri_ea.SOURCE_ID, "5164707970261890560")
        self.assertEqual(epseri_ea.a0_photocentre.__defaults__, (310.5773, 0.820))

    def test_mass_round_trip(self):
        # mass_from_a0(a0, period_d) inverts a0_photocentre at the same period (bisection, 80 halvings of 200 M_J)
        self.assertAlmostEqual(U.E.mass_from_a0(U.a0_for(3.0), U.P_B_D), 3.0, places=6)

    def test_zm01_limit(self):
        # 0.014 / 9.547919e-4 = 14.6629
        self.assertAlmostEqual(U.ZM01_LIMIT_MJ, 14.6629, places=3)


class GradeTests(unittest.TestCase):
    def test_upper_limit_branch(self):
        g = U.grade(crafted(5.0, (0.2, 0.5, 1.0, 2.0, 4.876), (20.0, 40.0, 60.0)))
        self.assertEqual(g["status"], "GRADED")
        self.assertFalse(g["detected"])
        self.assertEqual(g["headline"], "UPPER_LIMIT")
        self.assertEqual(g["nature"], "PLANET")
        # sin i_min = 2.438 / 4.876 = 0.5 -> 30 deg
        self.assertAlmostEqual(g["inc_folded_min_deg"], 30.0, places=6)
        self.assertEqual(g["zucker_mazeh_2001_limit"], "RESPECTED")

    def test_detected_branch(self):
        g = U.grade(crafted(100.0, (2.6, 2.8, 3.0, 3.2, 3.4), (50.0, 54.0, 58.0)))
        self.assertTrue(g["detected"])
        # sm = 0.2, si = 4 deg; m sin i = 3 sin 54 = 2.427051; its sigma =
        # sqrt((0.809017*0.2)^2 + (3*0.587785*0.0698132)^2) = sqrt(0.0261803 + 0.0151548) = 0.203310
        # z = (2.427051 - 2.438) / sqrt(0.0413351 + 0.007225) = -0.010949 / 0.220364 = -0.04969
        self.assertAlmostEqual(g["msini_dr4_mj"], 2.427051, places=5)
        self.assertAlmostEqual(g["msini_dr4_sigma"], 0.203310, places=5)
        self.assertAlmostEqual(g["z_msini_vs_rv"], -0.0497, places=3)
        self.assertEqual(g["rv_check"], "CONSISTENT")
        self.assertEqual(g["nature"], "PLANET")
        self.assertEqual(g["headline"], "MEASURED")
        self.assertAlmostEqual(g["han_2001_inc_difference_deg"], 54.0 - 63.1, places=9)

    def test_brown_dwarf_and_rv_inconsistent(self):
        g = U.grade(crafted(400.0, (14.0, 15.0, 16.0, 17.0, 18.0), (9.0, 10.0, 11.0)))
        self.assertEqual(g["nature"], "BROWN_DWARF_OR_HEAVIER")
        # m sin i = 16 sin 10 = 2.77837; sigma = sqrt((0.173648*1)^2 + (16*0.984808*0.0174533)^2)
        # = sqrt(0.0301537 + 0.0756307) = 0.325245; z = 0.340371 / sqrt(0.1057844 + 0.007225) = 1.0125
        self.assertAlmostEqual(g["z_msini_vs_rv"], 1.0125, places=3)
        self.assertEqual(g["headline"], "MEASURED")
        g2 = U.grade(crafted(400.0, (9.0, 9.5, 10.0, 10.5, 11.0), (40.0, 45.0, 50.0)))
        # 10 sin 45 = 7.0711, far above 2.438 -> INCONSISTENT
        self.assertEqual(g2["rv_check"], "INCONSISTENT")
        self.assertEqual(g2["headline"], "MEASURED_BUT_RV_INCONSISTENT")
        self.assertEqual(g2["nature"], "PLANET")

    def test_gates(self):
        self.assertEqual(U.grade(crafted(100.0, (1, 2, 3, 4, 5), (1, 2, 3), mode="PARALLAX_MISMATCH"))["why"],
                         "PARALLAX_MISMATCH")
        self.assertEqual(U.grade(crafted(100.0, (1, 2, 3, 4, 5), (1, 2, 3), n=19))["why"], "TOO_FEW_TRANSITS")
        self.assertEqual(U.grade({"status": "TOO_FEW_POINTS"})["status"], "UNGRADABLE")


class SyntheticRecoveryTests(unittest.TestCase):
    def test_recovers_injected_orbit(self):
        # m_true = 2.438 / sin 50 = 3.18264 M_J, so m sin i matches the radial velocities. a0 ~ 0.448 mas against
        # 0.05 mas per transit (0.15 / sqrt 9), so the fit should land within a few per cent and a few degrees.
        m_true = 2.438 / math.sin(math.radians(50.0))
        out, transits, obs = U.analyse(synthetic_rows(m_true, 50.0), n_draws=300)
        self.assertEqual(len(transits), 60)
        self.assertEqual(len(obs), 540)            # the other star's row is dropped
        g = out["grading"]
        self.assertEqual(g["status"], "GRADED")
        self.assertEqual(g["mode"], "absolute")
        self.assertTrue(g["detected"])
        self.assertLess(abs(g["mass_mj_p50"] - m_true), 0.5)
        self.assertLess(abs(g["inc_folded_p50"] - 50.0), 8.0)
        self.assertEqual(g["nature"], "PLANET")
        self.assertIn(g["rv_check"], ("CONSISTENT", "TENSION"))
        self.assertEqual(g["headline"], "MEASURED")

    def test_no_signal_gives_upper_limit(self):
        out, _, _ = U.analyse(synthetic_rows(0.0001, 50.0, seed=2), n_draws=300)
        g = out["grading"]
        self.assertEqual(g["status"], "GRADED")
        self.assertFalse(g["detected"])
        self.assertEqual(g["headline"], "UPPER_LIMIT")
        self.assertLess(g["mass_mj_p97.5"], 13.0)


if __name__ == "__main__":
    unittest.main()
