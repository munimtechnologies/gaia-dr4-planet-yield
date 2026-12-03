# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Weigh 47 Ursae Majoris b with Gaia DR4 epoch astrometry (PREREG-2026-12-03-47-uma-b-epoch-mass.md).

Question: 47 UMa b (Butler & Marcy 1996) was one of the first exoplanets found, and its true mass has never been
measured. Radial velocities give m sin i = 2.438 +- 0.085 Jupiter masses at P = 1076.6 d (Rosenthal et al. 2021).
Hipparcos gave only upper limits (Zucker & Mazeh 2001: 0.014 M_sun; Reffert & Quirrenbach 2011), and an early
Hipparcos inclination of 63.1 deg (Han et al. 2001) was later judged unreliable. Sozzetti et al. (2000) predicted
that Gaia would detect the star's orbit easily. What do Gaia DR4's own per-transit positions say?

Engine: epseri_ea.py v0.18.0, loaded as a private module instance and reconfigured for this star (source id,
parallax, host mass, period). Its reading, merging, least-squares, jitter and Monte Carlo code is used unchanged.
Model EA: circular orbit with only the period fixed; the four Thiele-Innes constants absorb phase and argument of
periastron. Standard library only. Made with AI agents working in MV2's name.
"""
import argparse
import importlib.util
import json
import math
import os
import time

VERSION = "0.19.0"
PREREG = "PREREG-2026-12-03-47-uma-b-epoch-mass.md"
SOURCE_ID = "777254360337133312"      # 47 UMa, Gaia DR3 = DR4 source_id (DR3 cone at 164.8667 +40.4303)
PLX_REF = 72.00696                    # mas, Gaia DR3 parallax (gate and mass scale)
M_STAR = 1.005                        # M_sun, Rosenthal et al. 2021 (as listed in the NASA Exoplanet Archive)
P_B_D = 1076.6                        # Rosenthal et al. 2021: 1076.6 +- 1.3 d, e = 0.016
MSINI_B = 2.438                       # M_J, Rosenthal et al. 2021
MSINI_B_ERR = 0.085
P_GF10_D = 1078.0                     # Gregory & Fischer 2010: P 1078 +- 2 d, e 0.032, T_p JD 2451917 (reported only)
ECC_GF10 = 0.032
TP_GF10_JD = 2451917.0
P_C_D = 2287.0                        # 47 UMa c, Rosenthal et al. 2021 (reported-only variant)
BD_LINE_MJ = 13.0                     # planet / brown-dwarf line used for the nature verdict
ZM01_LIMIT_MJ = 0.014 / 9.547919e-4   # Zucker & Mazeh 2001 Hipparcos upper limit, 0.014 M_sun = 14.66 M_J
HAN01_INC_DEG = 63.1                  # Han et al. 2001 (reported only; no usable error bar)


def _load_engine():
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location("_ea_engine_47uma", os.path.join(here, "epseri_ea.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


E = _load_engine()
MODELS = {
    "EA": {"acc": False, "period_d": P_B_D, "ecc": 0.0, "tperi_jd": E.JD_J2017_5, "graded": True},
    "EA_acc": {"acc": True, "period_d": P_B_D, "ecc": 0.0, "tperi_jd": E.JD_J2017_5},
    "EA_GF10": {"acc": False, "period_d": P_GF10_D, "ecc": ECC_GF10, "tperi_jd": TP_GF10_JD},
    "EA_c_only": {"acc": False, "period_d": P_C_D, "ecc": 0.0, "tperi_jd": E.JD_J2017_5},
}
# Reconfigure the private engine instance for 47 UMa (globals read at call time, and the bound defaults).
E.VERSION = VERSION
E.SOURCE_ID = SOURCE_ID
E.PLX_REF = PLX_REF
E.M_STAR = M_STAR
E.MODELS = MODELS
E.REFS = {"rv-minimum-mass": {"cite": "Rosenthal et al. 2021 (m sin i, i.e. edge-on)",
                              "mass_mj": (MSINI_B, MSINI_B_ERR), "inc_deg": (90.0, 0.0)}}
E.PRIMARY = "rv-minimum-mass"         # so run_model's "a0_pred_ls26_mas" field is the edge-on prediction here
E.observations.__defaults__ = (SOURCE_ID,)
E.a0_photocentre.__defaults__ = (PLX_REF, M_STAR)
E.mass_from_a0.__defaults__ = (PLX_REF, M_STAR)


def a0_for(m_mj, period_d=P_B_D):
    return E.a0_photocentre(m_mj, period_d, PLX_REF, M_STAR)


def zclass(z):
    return "CONSISTENT" if abs(z) <= 2.0 else ("TENSION" if abs(z) <= 3.0 else "INCONSISTENT")


def grade(primary):
    """Frozen grading of model EA (PREREG-2026-12-03-47-uma-b-epoch-mass.md)."""
    g = {"rules": PREREG}
    if primary.get("status") != "FITTED":
        g.update({"status": "UNGRADABLE", "why": primary.get("status")})
        return g
    if primary["n_points"] < E.N_MIN_TRANSITS:
        g.update({"status": "UNGRADABLE", "why": "TOO_FEW_TRANSITS"})
        return g
    if primary["mode"] == "PARALLAX_MISMATCH":
        g.update({"status": "UNGRADABLE", "why": "PARALLAX_MISMATCH"})
        return g
    pb = primary["planet_b"]
    mc = pb["mc"]
    det = pb["delta_chi2"] >= E.DETECT_DCHI2
    m50 = mc["mass_mj"]["p50"]
    sm = 0.5 * (mc["mass_mj"]["p84"] - mc["mass_mj"]["p16"])
    m975, m025 = mc["mass_mj"]["p97.5"], mc["mass_mj"]["p2.5"]
    i50 = mc["inc_folded"]["p50"]
    si = 0.5 * (mc["inc_folded"]["p84"] - mc["inc_folded"]["p16"])
    g.update({"mode": primary["mode"], "detected": det, "delta_chi2": pb["delta_chi2"], "a0_mas_p50": mc["a0"]["p50"],
              "a0_edge_on_min_mass_mas": a0_for(MSINI_B), "mass_mj_p50": m50, "mass_mj_sigma": sm,
              "mass_mj_p2.5": m025, "mass_mj_p97.5": m975, "inc_folded_p50": i50, "inc_folded_sigma": si,
              "zucker_mazeh_2001_limit": "RESPECTED" if m975 < ZM01_LIMIT_MJ else "NOT_EXCLUDED",
              "han_2001_inc_difference_deg": i50 - HAN01_INC_DEG})
    if det:
        s, c = math.sin(math.radians(i50)), math.cos(math.radians(i50))
        msini = m50 * s
        smsini = math.sqrt((s * sm) ** 2 + (m50 * c * math.radians(si)) ** 2)
        z = (msini - MSINI_B) / math.sqrt(smsini ** 2 + MSINI_B_ERR ** 2)
        g.update({"msini_dr4_mj": msini, "msini_dr4_sigma": smsini, "z_msini_vs_rv": z, "rv_check": zclass(z),
                  "nature": ("PLANET" if m975 < BD_LINE_MJ else
                             ("BROWN_DWARF_OR_HEAVIER" if m025 > BD_LINE_MJ else "AMBIGUOUS"))})
        g["headline"] = "MEASURED" if g["rv_check"] != "INCONSISTENT" else "MEASURED_BUT_RV_INCONSISTENT"
    else:
        sin_min = min(1.0, MSINI_B / m975) if m975 > 0 else 1.0
        g.update({"nature": "PLANET" if m975 < BD_LINE_MJ else "UNDETERMINED",
                  "inc_folded_min_deg": math.degrees(math.asin(sin_min)), "headline": "UPPER_LIMIT"})
    g["status"] = "GRADED"
    return g


def analyse(rows, n_draws=E.MC_DRAWS):
    obs, info = E.observations(rows, SOURCE_ID)
    out = {"observation_info": info}
    if not obs:
        out["status"] = "NO_USABLE_DATA"
        out["grading"] = {"rules": PREREG, "status": "UNGRADABLE", "why": info.get("why")}
        return out, [], []
    transits = E.transits_from_obs(obs)
    out["n_transits"] = len(transits)
    out["n_ccd_observations"] = len(obs)
    out["time_span_jd"] = [transits[0]["t_jd"], transits[-1]["t_jd"]]
    models = {}
    for name in MODELS:
        try:
            models[name] = E.run_model(transits, name, n_draws=n_draws)
        except Exception as e:  # noqa: BLE001
            models[name] = {"status": "FAILED", "error": str(e)[:300]}
    try:
        models["EA_per_ccd"] = E.run_model(obs, "EA", n_draws=n_draws)
        models["EA_per_ccd"]["model"] = "EA on single-CCD observations (sensitivity)"
    except Exception as e:  # noqa: BLE001
        models["EA_per_ccd"] = {"status": "FAILED", "error": str(e)[:300]}
    out["models"] = models
    out["grading"] = grade(models["EA"])
    out["reported_only_grades"] = {k: grade(v) for k, v in models.items() if k != "EA"}
    out["status"] = out["grading"]["status"]
    return out, transits, obs


def main(argv=None, get=None, sleep=time.sleep):
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--input", default="", help="local download to use instead of the network")
    ap.add_argument("--draws", type=int, default=E.MC_DRAWS)
    a = ap.parse_args(argv)
    os.makedirs(a.out_dir, exist_ok=True)
    res = {"version": VERSION, "source_id": SOURCE_ID, "prereg": PREREG,
           "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "m_star": M_STAR, "plx_ref_mas": PLX_REF, "period_d": P_B_D, "msini_mj": [MSINI_B, MSINI_B_ERR],
           "a0_edge_on_min_mass_mas": a0_for(MSINI_B), "a0_han2001_mas": a0_for(MSINI_B / math.sin(
               math.radians(HAN01_INC_DEG))), "a0_bd_line_mas": a0_for(BD_LINE_MJ)}
    if a.input:
        with open(a.input, "rb") as fh:
            blob = fh.read()
        rows, url, log = E.parse_table(blob), a.input, []
    else:
        blob, rows, url, log = E.fetch(get=get or E.http_get, sleep=sleep)
    res["download"] = {"url": url, "log": log}
    if blob:
        with open(os.path.join(a.out_dir, "epoch_astrometry_raw.csv"), "wb") as fh:
            fh.write(blob)
    out, transits, obs = analyse(rows, n_draws=a.draws)
    res.update(out)
    if transits:
        E.write_points(os.path.join(a.out_dir, "transits.csv"), transits,
                       ("transit", "t_jd", "psi", "pf", "w", "sigma", "n_ccd"))
    with open(os.path.join(a.out_dir, "umab_ea_results.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)
    g = res.get("grading") or {}
    print(json.dumps({"status": res.get("status"), "headline": g.get("headline"), "detected": g.get("detected"),
                      "delta_chi2": g.get("delta_chi2"), "mass_mj_p50": g.get("mass_mj_p50"),
                      "inc_folded_p50": g.get("inc_folded_p50"), "nature": g.get("nature"),
                      "rv_check": g.get("rv_check")}, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
