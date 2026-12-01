# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Gaia DR4 column names vs the DR3 names the frozen graders use (AMENDMENT-2026-12-01-dr4-column-names.md).

Why (written 2026-12-01, before any Gaia DR4 table is public): ESA's draft DR4 data model
(gaia-dr4-prerelease-draft-data-model_2026-06-26.zip, sections 10.1, 10.4 and 10.8) names the model column of
nss_two_body_orbit, nss_multiple_orbits and nss_acceleration_astro `solution_type` and the goodness of fit `gof`.
Gaia DR3 called them `nss_solution_type` and `goodness_of_fit`. Every grader in this repository reads
`nss_solution_type`, so without this module a DR4 orbit would carry no solution type, the graders' astrometric test
would reject it, and the tests would say "Gaia saw nothing" about orbits Gaia did publish.

What it does (no rule, cut or threshold changes):
  * alias_row: a row that has a DR4 name but not the DR3 name gets the DR3 name as well (same value).
  * augment_schema_rows: a TAP_SCHEMA.columns answer gets one extra row with the DR3 name for each table that has
    the DR4 name and lacks the DR3 one; the renames found are returned (`active`).
  * rewrite_adql: if a rename is active, a DR3 name written in ADQL becomes the DR4 name; inside the SELECT list it
    keeps its DR3 name through AS, so result headers do not change. TAP_SCHEMA queries are never rewritten.
If ESA's final release keeps the DR3 names, nothing is active and every query runs exactly as frozen.

The draft also changes the acceleration table: its solution types are Jerk, VIMA2 and VIMA4 (no Acceleration7 or
Acceleration9). is_acceleration_type is the frozen "any acceleration solution" rule written for both releases:
a type containing 'acceleration' (DR3 Acceleration7/Acceleration9) or 'jerk' (DR4 Jerk: acceleration plus its time
derivative, the DR4 counterpart of DR3 Acceleration9) counts; variability-induced movers (VIMA2, VIMA4, VIM*) do
not, because their photocentre motion comes from a variable star, not from a companion's pull.

Standard library only. Made with AI agents working in MV2's name.
"""
import re

RENAMES = (("nss_solution_type", "solution_type"), ("goodness_of_fit", "gof"))


def alias_row(row):
    """Add the DR3 name next to a DR4 name in one result row (in place; also returned). Never overwrites."""
    if not isinstance(row, dict):
        return row
    for old, new in RENAMES:
        if new in row and old not in row:
            row[old] = row[new]
    return row


def augment_schema_rows(rows):
    """rows: TAP_SCHEMA.columns answer (dicts with table_name, column_name). Returns (rows + alias rows, active),
    where active maps each DR3 name to its DR4 name if some table has the DR4 name and lacks the DR3 one."""
    cols = {}
    for r in rows:
        cols.setdefault(str(r.get("table_name", "")).strip(), set()).add(str(r.get("column_name", "")).strip().lower())
    extra, active = [], {}
    for table in sorted(cols):
        for old, new in RENAMES:
            if new in cols[table] and old not in cols[table]:
                extra.append({"table_name": table, "column_name": old, "alias_of": new})
                active[old] = new
    return list(rows) + extra, active


def is_schema_query(adql):
    return "tap_schema" in str(adql).lower()


def _swap(text, old, new, keep_name):
    pat = re.compile(r"\b((?:[A-Za-z_][A-Za-z0-9_]*\.)?)" + old + r"\b(\s+AS\b)?", re.IGNORECASE)

    def rep(m):
        if m.group(2) or not keep_name:
            return m.group(1) + new + (m.group(2) or "")
        return m.group(1) + new + " AS " + old
    return pat.sub(rep, text)


def _split_select(adql):
    """(head 'SELECT [TOP n] ', select list, rest from ' FROM ...') of the outer query, or None."""
    m = re.match(r"(?is)^(\s*SELECT\s+(?:DISTINCT\s+)?(?:TOP\s+\d+\s+)?)(.*?)(\s+FROM\s.*)$", adql)
    return (m.group(1), m.group(2), m.group(3)) if m else None


def rewrite_adql(adql, active):
    """DR3 names -> DR4 names for the active renames. String literals ('...') are never edited."""
    if not active or is_schema_query(adql):
        return adql
    parts = re.split(r"('(?:[^']|'')*')", adql)       # odd indices are string literals

    def fix(text, keep_name):
        for old, new in RENAMES:
            if old in active:
                text = _swap(text, old, active[old], keep_name)
        return text
    out = []
    split = _split_select(parts[0]) if parts else None
    for i, p in enumerate(parts):
        if i % 2:
            out.append(p)
        elif i == 0 and split:
            head, sel, rest = split
            out.append(head + fix(sel, True) + fix(rest, False))
        else:
            out.append(fix(p, False))
    return "".join(out)


def is_acceleration_type(sol_type):
    s = str(sol_type or "").strip().lower()
    if s.startswith("vim"):
        return False
    return "acceleration" in s or "jerk" in s
