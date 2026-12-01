# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2, mv2@munimtech.com)
"""Small TAP client for Gaia release-day jobs (standard library only).

Why it exists (written 2026-11-29, before Gaia DR4): on release day the archive is under heavy load, and a
synchronous ADQL query that scans a 5.9-million-row orbit table can time out. Since ESA's archive upgrade of
October 2026, an anonymous synchronous query that runs longer than about 30 s returns at most 2,000 rows,
anonymous asynchronous jobs are aborted after about a minute, and asynchronous jobs that ask for CSV are rejected
(github.com/naamach/gaia-dr4-workshop, section 0 and section 9). So:
  * every query is tried synchronously (CSV) first;
  * if that fails, or returns a row count equal to a known cap (SYNC_CAPS), the same ADQL is re-run as an
    asynchronous (UWS) job, asking for CSV and then for JSON;
  * if one endpoint fails completely, the next one (the Gaia@AIP mirror, which has no anonymous time limit)
    is tried;
  * full-table scans are split into source_id ranges (query_chunked) so that each piece is short.
The selection logic of the ADQL is never changed; chunking only adds a source_id range to the WHERE clause.

v0.3 (2026-12-01, before DR4; AMENDMENT-2026-12-01-dr4-column-names.md): DR4 renames nss_solution_type to
solution_type and goodness_of_fit to gof (ESA draft data model). query() now (1) adds DR3-named alias rows to
TAP_SCHEMA.columns answers when only the DR4 name exists and remembers the active renames (ACTIVE), (2) rewrites
DR3 names in later ADQL to the DR4 names (keeping the DR3 name as the column header), and (3) adds the DR3 name to
every result row that has only the DR4 name. All of it is logged. Nothing changes if DR4 keeps the DR3 names.

Made with AI agents working in MV2's name.
"""
import csv
import io
import json
import re
import time
import urllib.parse
import urllib.request

import dr4names

UA = "mv2-gaia-dr4/0.3 (research; Munim, Inc.; mv2@munimtech.com)"
# Row counts at which a synchronous reply may have been cut by a server cap (ESA: 2,000 rows for slow anonymous
# queries); such a reply is re-run asynchronously. Any other count is taken as complete.
SYNC_CAPS = (1000, 2000, 5000, 10000, 50000, 100000)
ASYNC_FORMATS = ("csv", "json")
# Every Gaia source_id is below 12 * 4**12 * 2**35 (HEALPix level-12 index times 2**35), so ranges of source_id
# split a table into sky regions; each piece is a short, indexed query.
SOURCE_ID_MAX = 6917529027641081856
LOG = []
ACTIVE = {}   # DR3 column name -> DR4 column name, filled from the first TAP_SCHEMA.columns answer that shows it


def _now():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def parse_csv(text):
    """CSV text -> list of dicts. A reply that starts with '<' is a VOTable/HTML error page."""
    if text.lstrip().startswith("<"):
        raise RuntimeError("TAP error: " + text.strip()[:800])
    return list(csv.DictReader(io.StringIO(text)))


def parse_json(text):
    """ESA-style TAP JSON ({"metadata": [{"name": ...}], "data": [[...], ...]}) -> list of dicts of strings,
    the same shape parse_csv gives (null -> empty string)."""
    if text.lstrip().startswith("<"):
        raise RuntimeError("TAP error: " + text.strip()[:800])
    d = json.loads(text)
    names = [m["name"] for m in d["metadata"]]
    out = []
    for row in d["data"]:
        out.append({n: ("" if v is None else (repr(v) if isinstance(v, float) else str(v)))
                    for n, v in zip(names, row)})
    return out


def parse(text, fmt):
    return parse_json(text) if fmt == "json" else parse_csv(text)


def _read(opener, req, timeout):
    with opener(req, timeout=timeout) as r:
        return r.geturl(), r.read().decode("utf-8", "replace")


def run_sync(endpoint, adql, timeout=600, opener=urllib.request.urlopen):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "QUERY": adql}).encode()
    req = urllib.request.Request(endpoint.rstrip("/") + "/sync", data=data, headers={"User-Agent": UA})
    return _read(opener, req, timeout)[1]


def job_url_from(create_url, body, base):
    """The UWS job URL: the redirect target if the service redirected, else base + '/async/' + jobId."""
    u = (create_url or "").rstrip("/")
    if u and not u.endswith("/async"):
        return u
    m = re.search(r"<(?:[\w-]+:)?jobId>\s*([^<\s]+)\s*</", body or "")
    if not m:
        raise RuntimeError("async: no job id in reply: " + (body or "")[:300])
    return base.rstrip("/") + "/async/" + m.group(1)


def run_async(endpoint, adql, fmt="csv", max_wait=5400, poll=15, timeout=300, opener=urllib.request.urlopen,
              sleep=time.sleep):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt,
                                   "QUERY": adql, "PHASE": "RUN"}).encode()
    req = urllib.request.Request(endpoint.rstrip("/") + "/async", data=data, headers={"User-Agent": UA})
    url, body = _read(opener, req, timeout)
    job = job_url_from(url, body, endpoint)
    waited = 0
    while True:
        phase = _read(opener, urllib.request.Request(job + "/phase", headers={"User-Agent": UA}),
                      timeout)[1].strip().upper()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            detail = ""
            try:
                detail = _read(opener, urllib.request.Request(job + "/error", headers={"User-Agent": UA}),
                               timeout)[1][:500]
            except Exception:  # the phase is the error; the detail is a courtesy
                pass
            raise RuntimeError("async job " + phase + ": " + detail)
        if phase == "PENDING":
            run = urllib.parse.urlencode({"PHASE": "RUN"}).encode()
            _read(opener, urllib.request.Request(job + "/phase", data=run, headers={"User-Agent": UA}), timeout)
        if waited >= max_wait:
            raise TimeoutError("async job still " + phase + " after " + str(waited) + " s: " + job)
        sleep(poll)
        waited += poll
    return _read(opener, urllib.request.Request(job + "/results/result", headers={"User-Agent": UA}),
                 timeout)[1]


def _query_raw(endpoint, adql, opener, sleep, sync_timeout, max_wait):
    """Rows for one ADQL query at one endpoint: sync first, async (CSV, then JSON) if sync fails or may be cut."""
    t0 = time.time()
    mode = "sync"
    try:
        rows = parse_csv(run_sync(endpoint, adql, sync_timeout, opener))
        if len(rows) in SYNC_CAPS:
            LOG.append({"at": _now(), "endpoint": endpoint, "note": "sync returned %d rows; re-run async in "
                        "case of a row cap" % len(rows), "adql": adql[:400]})
            raise OverflowError("possible sync row cap")
    except Exception as e:
        if not isinstance(e, OverflowError):
            LOG.append({"at": _now(), "endpoint": endpoint, "sync_error": str(e)[:300], "adql": adql[:400]})
        rows, last = None, None
        for fmt in ASYNC_FORMATS:
            try:
                rows = parse(run_async(endpoint, adql, fmt=fmt, max_wait=max_wait, opener=opener, sleep=sleep), fmt)
                mode = "async-" + fmt
                break
            except TimeoutError:
                raise
            except Exception as e2:
                last = e2
                LOG.append({"at": _now(), "endpoint": endpoint, "async_error": fmt, "error": str(e2)[:300]})
        if rows is None:
            raise RuntimeError("async failed: " + str(last)[:400])
    LOG.append({"at": _now(), "endpoint": endpoint, "mode": mode, "rows": len(rows),
                "seconds": round(time.time() - t0, 1), "adql": adql[:1500]})
    return rows


def query(endpoint, adql, opener=urllib.request.urlopen, sleep=time.sleep, sync_timeout=600, max_wait=5400):
    """_query_raw plus the DR4 column-name adapter (dr4names): schema answers get DR3-named alias rows, later ADQL
    is rewritten for the active renames, and every result row also carries the DR3 names."""
    sent = dr4names.rewrite_adql(adql, ACTIVE)
    if sent != adql:
        LOG.append({"at": _now(), "dr4_names_rewrite": True, "adql_frozen": adql[:600], "adql_sent": sent[:600]})
    rows = _query_raw(endpoint, sent, opener, sleep, sync_timeout, max_wait)
    if dr4names.is_schema_query(adql):
        rows, active = dr4names.augment_schema_rows(rows)
        if active:
            ACTIVE.update(active)
            LOG.append({"at": _now(), "endpoint": endpoint, "dr4_names_active": dict(active)})
        return rows
    return [dr4names.alias_row(r) for r in rows]


def query_any(endpoints, adql, **kw):
    """(endpoint, rows) from the first endpoint that answers."""
    last = None
    for ep in endpoints:
        try:
            return ep, query(ep, adql, **kw)
        except Exception as e:
            last = e
            LOG.append({"at": _now(), "endpoint": ep, "failed": str(e)[:300], "adql": adql[:400]})
    raise RuntimeError("all endpoints failed; last error: " + str(last)[:300])


def id_ranges(n, lo=0, hi=SOURCE_ID_MAX + 1):
    """n half-open source_id ranges [a, b) that together cover [lo, hi)."""
    step = -(-(hi - lo) // n)
    out = []
    for k in range(n):
        a, b = lo + k * step, min(lo + (k + 1) * step, hi)
        if a < b:
            out.append((a, b))
    return out


def query_chunked(endpoints, build, n=64, q=None, split=4, depth=2):
    """Run build(lo, hi) -> ADQL for n source_id ranges and concatenate the rows. A piece that fails everywhere is
    split into `split` smaller pieces, up to `depth` times, before the whole query is declared failed.
    Returns (sorted endpoints used, rows, pieces run)."""
    q = q or query_any
    used, rows = set(), []
    count = [0]

    def run(a, b, d):
        try:
            ep, r = q(endpoints, build(a, b))
        except Exception as e:
            if d <= 0:
                raise
            LOG.append({"at": _now(), "split": [a, b], "error": str(e)[:200]})
            for a2, b2 in id_ranges(split, a, b):
                run(a2, b2, d - 1)
            return
        used.add(ep)
        rows.extend(r)
        count[0] += 1

    for a, b in id_ranges(n):
        run(a, b, depth)
    return sorted(used), rows, count[0]


def schema(endpoint, release, opener=urllib.request.urlopen, sleep=time.sleep):
    """{table_name: set(lower-case column names)} for every table of one release schema (e.g. 'gaiadr4')."""
    rows = query(endpoint, "SELECT table_name, column_name FROM TAP_SCHEMA.columns WHERE table_name LIKE '"
                 + release + ".%'", opener=opener, sleep=sleep)
    tabs = {}
    for r in rows:
        tabs.setdefault(r["table_name"].strip(), set()).add(r["column_name"].strip().lower())
    return tabs
