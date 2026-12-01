# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Which Gaia DR4 tables the Hipparcos-Gaia tests read, and how one DR4 row becomes one or more orbits.

Frozen in AMENDMENT-2026-11-30-v0.6.0-dr4-tables.md, before any Gaia DR4 table is public. Why: ESA's DR4 content
page (cosmos.esa.int/web/gaia/dr4, read 2026-11-30) lists, besides nss_two_body_orbit, a table of solutions with
more than two bodies (nss_multiple_orbits, 16,681 rows) and "_supp" tables holding the bright-source solutions of
the astrometric NSS pipelines (nss_two_body_orbit_supp, nss_multiple_orbits_supp, nss_acceleration_astro_supp).
The hosts in these tests are bright nearby stars, many with several planets, so an orbit can sit in any of them.
The draft DR4 data model was not readable to us, so the column layout of the multiple-orbit table is unknown: a
row is split into components by trying the usual layouts (plain names; a numeric suffix such as period_1 or
period1; a prefix such as orbit_1_period), and every split is written to the results.

Standard library only. Made with AI agents working in MV2's name.
"""
from fenggrade import num, is_astrometric

ORBIT_SHORTS = ("nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_multiple_orbits", "nss_multiple_orbits_supp")
ACCEL_SHORTS = ("nss_acceleration_astro", "nss_acceleration_astro_supp")
MASS_SHORTS = ("nss_masses", "nss_masses_supp")
# DPAC's own exoplanet tables (reported next to the grades, never graded)
DPAC_SHORTS = ("gaia_exoplanet_candidates", "rv_combined_orbital_solutions", "rv_constrained_single_systems",
               "rv_constrained_multiple_systems")
MULTI_SHORTS = ("nss_multiple_orbits", "nss_multiple_orbits_supp")
ORBIT_FIELDS = ("period", "period_error", "eccentricity", "eccentricity_error",
                "a_thiele_innes", "a_thiele_innes_error", "b_thiele_innes", "b_thiele_innes_error",
                "f_thiele_innes", "f_thiele_innes_error", "g_thiele_innes", "g_thiele_innes_error")
SHARED_FIELDS = ("source_id", "nss_solution_type", "parallax", "parallax_error")
TI = ("a_thiele_innes", "b_thiele_innes", "f_thiele_innes", "g_thiele_innes")
MAX_COMPONENTS = 6
IN_BATCH = 300
PATTERNS = ("{f}_{k}", "{f}{k}", "{f}_orbit_{k}", "orbit_{k}_{f}", "orbit{k}_{f}", "comp_{k}_{f}", "{f}_comp_{k}")


def short_name(full):
    return str(full).strip().split(".")[-1].lower()


def find_tables(tabs, release, shorts, need=("source_id",)):
    """[(short, full name)] for each short name present with the needed columns; the release schema's own table
    (e.g. gaiadr4.nss_two_body_orbit) is preferred over a same-named table elsewhere."""
    need = set(need)
    out = []
    for s in shorts:
        exact = [n for n in sorted(tabs) if n.lower() == release + "." + s and need <= tabs[n]]
        other = [n for n in sorted(tabs) if short_name(n) == s and need <= tabs[n]]
        pick = exact or other
        if pick:
            out.append((s, pick[0]))
    return out


def find_neighbourhood(tabs, release):
    """(table, DR4-id column, has_angular_distance) of the DR3 -> DR4 cross-match. DR4 names it dr3_neighbourhood
    (columns source_id, dr3_source_id, angular_distance); any other table with dr3_source_id is a fallback."""
    def ok(cols):
        return "dr3_source_id" in cols and ("dr4_source_id" in cols or "source_id" in cols)
    names = sorted(tabs)
    pref = [n for n in names if short_name(n) == "dr3_neighbourhood" and ok(tabs[n])]
    pref.sort(key=lambda n: 0 if n.lower().startswith(release + ".") else 1)
    rest = [n for n in names if ok(tabs[n]) and n not in pref]
    for n in pref + rest:
        cols = tabs[n]
        return n, ("dr4_source_id" if "dr4_source_id" in cols else "source_id"), "angular_distance" in cols
    return None


def nearest_counterparts(rows, idcol, has_dist):
    """{dr3_source_id: set(DR4 ids)}. Frozen rule: if a DR3 source has several DR4 neighbours, only the nearest is
    kept (all of them if the table has no angular_distance, or on an exact tie)."""
    by = {}
    for r in rows:
        d3 = str(r.get("dr3_source_id", "")).strip()
        d4 = str(r.get(idcol, "")).strip()
        if d3 and d4:
            by.setdefault(d3, []).append((num(r.get("angular_distance")) if has_dist else None, d4))
    out = {}
    for d3, lst in by.items():
        dists = [d for d, _ in lst if d is not None]
        if not dists:
            out[d3] = {d4 for _, d4 in lst}
        else:
            m = min(dists)
            out[d3] = {d4 for d, d4 in lst if d is not None and d == m}
    return out


def _lookup(low, field, k):
    """Value of `field` for component k, trying the suffix/prefix layouts; error fields also as <base>_<k>_error."""
    cands = [p.format(f=field, k=k) for p in PATTERNS]
    if field.endswith("_error"):
        base = field[:-len("_error")]
        cands += [p.format(f=base, k=k) + "_error" for p in PATTERNS]
    for c in cands:
        if c in low and str(low[c]).strip() != "":
            return low[c]
    return None


def has_ti(c):
    return all(num(c.get(k)) is not None for k in TI)


def components(row, table_short):
    """One dict per orbit in the row, with the field names the graders expect (period, period_error,
    a_thiele_innes, ..., parallax, nss_solution_type), plus _table and _component (0 = plain names, k = k-th
    indexed orbit). Frozen rule: a component of a multiple-orbit table that carries all four Thiele-Innes elements
    is astrometric even if its solution-type string lacks 'orbital'; its type is then labelled so the graders'
    is_astrometric test sees it (the original string is kept in front)."""
    low = {str(k).strip().lower(): v for k, v in row.items()}
    shared = {f: low[f] for f in SHARED_FIELDS if f in low}
    out = []
    if num(low.get("period")) is not None:
        c = dict(shared)
        for f in ORBIT_FIELDS:
            if f in low:
                c[f] = low[f]
        c["_component"] = 0
        out.append(c)
    for k in range(1, MAX_COMPONENTS + 1):
        per = _lookup(low, "period", k)
        if num(per) is None:
            continue
        c = dict(shared)
        for f in ORBIT_FIELDS:
            v = _lookup(low, f, k)
            if v is not None:
                c[f] = v
        c["_component"] = k
        out.append(c)
    for c in out:
        c["_table"] = table_short
        if table_short in MULTI_SHORTS and has_ti(c) and not is_astrometric(c.get("nss_solution_type")):
            c["nss_solution_type"] = "%s [orbital component %d of %s]" % (
                str(c.get("nss_solution_type") or "").strip(), c["_component"], table_short)
    return out


def fetch(order, tables, ids, q):
    """Every row of each (short, full) table for the given source ids, tagged with _table. A table whose query
    fails everywhere is skipped and listed in `failed` (the grade then says which table is missing)."""
    ids = sorted({str(i).strip() for i in ids if str(i).strip()})
    rows, failed = [], []
    if not ids:
        return rows, failed
    for short, full in tables:
        got = []
        try:
            for k in range(0, len(ids), IN_BATCH):
                _, rr = q(order, "SELECT * FROM " + full + " WHERE source_id IN (" + ",".join(ids[k:k + IN_BATCH])
                          + ")")
                for r in rr:
                    r = dict(r)
                    r["_table"] = short
                    got.append(r)
        except Exception as e:
            failed.append({"table": full, "error": str(e)[:300]})
            continue
        rows.extend(got)
    return rows, failed


def by_source(rows):
    out = {}
    for r in rows:
        out.setdefault(str(r.get("source_id", "")).strip(), []).append(r)
    return out


def orbit_components_by_source(rows):
    """{DR4 source_id: [orbit components]} from rows of any ORBIT_SHORTS table."""
    out = {}
    for r in rows:
        t = r.get("_table")
        if t not in ORBIT_SHORTS:
            continue
        for c in components(r, t):
            out.setdefault(str(c.get("source_id", "")).strip(), []).append(c)
    return out
