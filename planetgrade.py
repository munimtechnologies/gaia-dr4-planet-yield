# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Frozen grading rules for the Gaia DR4 exoplanet-yield test (PREREGISTRATION.md, v0.1.0, 2026-11-30).

Pure functions, standard library only. job_planets.py fetches the DR4 tables; everything that turns rows into
grades lives here so that it can be tested before the data exist.
Made with AI agents working in MV2's name.
"""
import math

MJ_MSUN = 9.547919e-4            # Jupiter mass in solar masses (IAU nominal GM ratio)
MEARTH_PER_MJ = 317.8284         # Earth masses per Jupiter mass
PLANET_MAX_MJ = 13.0             # Lammers & Winn 2025: best-fit mass < 13 M_J
PERRYMAN_MAX_MJ = 15.0           # Perryman et al. 2014: planets of 1-15 M_J
M_DWARF_MAX_MSUN = 0.6           # Lammers & Winn 2025: M dwarfs are hosts below 0.6 M_sun
WELL_RATIO = 1.2                 # Lammers & Winn 2025, Fig. 1: P84/P16 < 1.2 and m84/m16 < 1.2
HOST_MASS_COVERAGE = 0.9         # F3 is graded only if >= 90% of counted candidates have a host mass

# Column names searched, in this order (lower case). Frozen before DR4.
PERIOD_COLS = ["period", "period_days", "orbital_period"]
M2_COLS = ["m2", "mass2", "companion_mass", "planet_mass", "mass_planet", "m2_median", "m_p", "mp",
           "mass_companion"]
M1_COLS = ["m1", "mass1", "host_mass", "primary_mass", "m1_median", "mass_host", "stellar_mass", "mass_star",
           "m1_flame"]


def num(v):
    """A finite float, or None for empty / non-numeric / NaN / inf."""
    if v is None:
        return None
    try:
        x = float(str(v).strip())
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def pick(cols, names):
    """First name in `names` that is a column (case-insensitive); None if none is."""
    low = {c.lower() for c in cols}
    for n in names:
        if n in low:
            return n
    return None


def bounds_of(cols, base):
    """How the uncertainty of column `base` is given: ('lu', lower, upper), ('err', error) or None."""
    low = {c.lower() for c in cols}
    for lo, hi in ((base + "_lower", base + "_upper"), (base + "_lo", base + "_hi"),
                   (base + "_p16", base + "_p84"), (base + "_16", base + "_84")):
        if lo in low and hi in low:
            return ("lu", lo, hi)
    for e in (base + "_error", base + "_err", base + "_sigma"):
        if e in low:
            return ("err", e)
    return None


def lower_keys(row):
    return {str(k).lower(): v for k, v in row.items()}


def mass_unit(values):
    """Unit of a companion-mass column from the median of its positive values: <= 0.1 -> solar masses,
    <= 100 -> Jupiter masses, else Earth masses. Returns (unit, factor to Jupiter masses)."""
    v = sorted(x for x in values if x is not None and x > 0)
    if not v:
        return None, None
    med = v[len(v) // 2] if len(v) % 2 else 0.5 * (v[len(v) // 2 - 1] + v[len(v) // 2])
    if med <= 0.1:
        return "Msun", 1.0 / MJ_MSUN
    if med <= 100:
        return "MJup", 1.0
    return "MEarth", 1.0 / MEARTH_PER_MJ


def grade_count(n, mu, sigma):
    """Frozen count rule: |z| <= 1 CONSISTENT, 1 < |z| <= 2 TENSION_LOW/HIGH, |z| > 2 MISSED_LOW/HIGH."""
    z = (n - mu) / float(sigma)
    side = "HIGH" if z > 0 else "LOW"
    if abs(z) <= 1:
        g = "CONSISTENT"
    elif abs(z) <= 2:
        g = "TENSION_" + side
    else:
        g = "MISSED_" + side
    return {"n": n, "forecast": mu, "sigma": sigma, "z": round(z, 3), "grade": g}


def ratio_ok(kind, row, base, b):
    """True/False if the 84/16 ratio of `base` is below WELL_RATIO; None if it cannot be computed."""
    x = num(row.get(base))
    if b is None:
        return None
    if b[0] == "lu":
        lo, hi = num(row.get(b[1])), num(row.get(b[2]))
        if lo is None or hi is None or lo <= 0 or hi < lo:
            return None
        return hi / lo < WELL_RATIO
    e = num(row.get(b[1]))
    if x is None or e is None or e < 0:
        return None
    if x - e <= 0:
        return False
    return (x + e) / (x - e) < WELL_RATIO


def analyse(rows, host_mass=None):
    """Counts from the DR4 exoplanet candidate table.
    rows: list of dicts (one per candidate row); host_mass: optional {source_id: m1 in M_sun} from nss_masses,
    used only when the table has no host-mass column of its own."""
    rows = [lower_keys(r) for r in rows]
    cols = set()
    for r in rows:
        cols |= set(r)
    out = {"n_all": len(rows), "columns": sorted(cols)}
    out["n_sources"] = len({str(r.get("source_id", "")).strip() for r in rows if r.get("source_id") not in (None, "")})
    m2c = pick(cols, M2_COLS)
    out["m2_column"] = m2c
    factor = None
    if m2c:
        unit, factor = mass_unit([num(r.get(m2c)) for r in rows])
        out["m2_unit"] = unit
    counted = []
    for r in rows:
        m = num(r.get(m2c)) if m2c else None
        if m is not None and factor is not None and m * factor >= PLANET_MAX_MJ:
            continue  # best-fit mass at or above 13 M_J: not a planet under the forecast's rule
        counted.append(r)
    out["n_planet"] = len(counted)
    out["n_excluded_13mj"] = len(rows) - len(counted)
    # Perryman et al. 2014 counted planets up to 15 M_J; same rule with that limit.
    out["n_planet15"] = sum(1 for r in rows if not (m2c and factor is not None and num(r.get(m2c)) is not None
                                                    and num(r.get(m2c)) * factor >= PERRYMAN_MAX_MJ))
    # F4: well characterised (period and mass both with 84/16 ratio < 1.2)
    pc = pick(cols, PERIOD_COLS)
    pb = bounds_of(cols, pc) if pc else None
    mb = bounds_of(cols, m2c) if m2c else None
    out["period_column"], out["period_bounds"], out["m2_bounds"] = pc, pb, mb
    if pb and mb:
        well = 0
        unknown = 0
        for r in counted:
            a, b = ratio_ok("p", r, pc, pb), ratio_ok("m", r, m2c, mb)
            if a is None or b is None:
                unknown += 1
            elif a and b:
                well += 1
        out["n_well"] = well
        out["n_well_unknown"] = unknown
    else:
        out["n_well"] = None
    # F3: M-dwarf hosts
    m1c = pick(cols, M1_COLS)
    out["m1_source"] = ("table:" + m1c) if m1c else ("nss_masses" if host_mass else None)
    m1vals = []
    for r in counted:
        v = num(r.get(m1c)) if m1c else None
        if v is None and not m1c and host_mass:
            v = num(host_mass.get(str(r.get("source_id", "")).strip()))
        m1vals.append(v)
    have = [v for v in m1vals if v is not None]
    out["n_with_host_mass"] = len(have)
    if have and sorted(have)[len(have) // 2] > 5:
        out["host_mass_unit_problem"] = True  # host masses not in solar masses: F3 ungradable
        out["n_mdwarf"] = None
    else:
        out["n_mdwarf"] = sum(1 for v in have if v < M_DWARF_MAX_MSUN) if have else None
    out["host_mass_coverage"] = round(len(have) / float(len(counted)), 4) if counted else None
    return out


def grade_all(an, forecasts, controls_found=None, controls_total=None):
    """Grades for every frozen forecast (forecasts.csv rows: id, quantity, value, sigma, source)."""
    grades = {}
    for f in forecasts:
        q, mu, sd = f["quantity"], float(f["value"]), float(f["sigma"])
        g = None
        why = ""
        if q in ("n_planet", "n_planet15"):
            g = grade_count(an[q], mu, sd)
        elif q == "n_mdwarf":
            cov = an.get("host_mass_coverage")
            if an.get("n_mdwarf") is None or cov is None or cov < HOST_MASS_COVERAGE:
                why = "host masses missing for more than 10% of candidates, or not in solar masses"
            else:
                g = grade_count(an["n_mdwarf"], mu, sd)
        elif q == "n_well":
            if an.get("n_well") is None:
                why = "the table gives no 16th/84th-percentile bounds or errors for both period and mass"
            elif an["n_planet"] and an.get("n_well_unknown", 0) > 0.1 * an["n_planet"]:
                why = "bounds missing for more than 10% of candidates"
            else:
                g = grade_count(an["n_well"], mu, sd)
        else:
            why = "unknown quantity"
        if g is None:
            g = {"grade": "UNGRADABLE", "why": why}
        g.update({"id": f["id"], "quantity": q, "source": f.get("source", "")})
        grades[f["id"]] = g
    out = {"grades": grades}
    if controls_total is not None:
        out["controls_found"] = controls_found
        out["controls_total"] = controls_total
        out["controls_ok"] = bool(controls_found)
    return out
