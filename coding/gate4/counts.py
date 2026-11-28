#!/usr/bin/env python3
"""
Gate 4, step 1: parse the published stellar census out of W13 Table 4.

Weidner, Kroupa & Pflamm-Altenburg (2013) do not measure M_ecl for most
clusters. They count stars in a stated mass interval and extrapolate with a
canonical IMF (their §2 and Appendix A):

    M_ecl = N_obs(> m_lo) * <m> / [Phi(m_hi) - Phi(m_lo)]        (count)

or, for the few rows where the table quotes a *mass* rather than a number,

    M_ecl = M_obs(> m_lo) / [mass fraction above m_lo]           (mass)

The census lives in the `n_stars_raw` column of data/weidner2013_table4.csv,
copied verbatim from the LaTeX table. 112 distinct strings, all of which this
module classifies. Nothing is hand-entered and nothing is imputed.

Grammar actually present (see `python counts.py` for the census):

    N > lo                N >= lo M_            N +- e > lo
    N > lo / M > lo2      N (lo - hi)           N +- e (lo - hi)
    MASS M_ > lo          A - B > lo            -

Outputs
-------
results/gate4/counts_parsed.csv    long format, one row per candidate census
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import _paths  # noqa: F401,E402  (puts coding/core on sys.path)

import pit_core

GATE4 = pit_core.RESULTS / "gate4"

# The three orderings of the comparator that appear, plus the truncated unit
# `M_` that the table extractor leaves behind.
_OPS = r"(>=|>|=>)"
_NUM = r"(\d+(?:\.\d+)?)"


def _clean(s: str) -> str:
    s = s.replace("M_", " ")
    s = s.replace("\\ge", ">=").replace("\\leq", "<=")
    s = s.replace("≥", ">=").replace("≤", "<=")
    s = s.replace("−", "-").replace("–", "-")
    s = re.sub(r"\s+", " ", s).strip()
    return s


def parse_entry(entry: str):
    """Classify one census entry. Returns a dict or None if empty.

    `kind` is "count" or "mass"; `N` is the number (or mass) quoted; `m_lo`
    and `m_hi` are the mass limits of the interval, with m_hi=150 when the
    table says "above" (the IMF upper limit, W13 Appendix A).
    """
    raw = entry.strip()
    if not raw or raw == "-":
        return None

    # A mass rather than a star count: the unit precedes the comparator,
    # e.g. "583 M_ > 1.6". ("103 >= 1.9 M_" is a count: the unit trails.)
    kind = "mass" if re.match(rf"^{_NUM}\s*M_\s*{_OPS}", raw) else "count"

    s = _clean(raw)

    # Bounded interval in parentheses, e.g. "42 (6 - 12)".
    lo_b = hi_b = None
    m = re.search(rf"\(\s*{_NUM}\s*-\s*{_NUM}\s*\)", s)
    if m:
        lo_b, hi_b = float(m.group(1)), float(m.group(2))
        s = (s[: m.start()] + s[m.end():]).strip()

    # N, optional "A - B" count range, optional "+- e", optional comparator.
    m = re.match(
        rf"^{_NUM}(?:\s*-\s*{_NUM})?(?:\s*(?:\+-|\+/-)\s*{_NUM})?\s*"
        rf"(?:{_OPS}\s*{_NUM})?$",
        s,
    )
    if not m:
        return dict(kind="unparsed", N=None, sigma_N=None, m_lo=None,
                    m_hi=None, raw=raw)

    a, b, err, op, lim = m.groups()
    if b is not None:                      # "400 - 500 > 1"
        n = 0.5 * (float(a) + float(b))
        sigma = 0.5 * (float(b) - float(a))
    else:
        n = float(a)
        sigma = float(err) if err is not None else None

    if op is not None:
        m_lo = float(lim)
        m_hi = 150.0
    elif lo_b is not None:
        m_lo, m_hi = lo_b, hi_b
    else:
        return dict(kind="unparsed", N=n, sigma_N=sigma, m_lo=None,
                    m_hi=None, raw=raw)

    return dict(kind=kind, N=n, sigma_N=sigma, m_lo=m_lo, m_hi=m_hi, raw=raw)


def parse_census(raw: str):
    """All candidate entries in one table cell (some rows quote two counts)."""
    if raw is None:
        return []
    raw = raw.strip()
    if not raw or raw == "-":
        return []
    out = []
    for part in raw.split("/"):
        e = parse_entry(part)
        if e is not None:
            e["raw"] = raw
            out.append(e)
    return out


def load_rows():
    """W13 analysis rows (keep=True) joined to their census strings."""
    table = {r["name"]: r for r in
             csv.DictReader(open(pit_core.DATA / "weidner2013_table4.csv"))}
    rows = pit_core.load_catalogue("Weidner2013")
    for r in rows:
        r["n_stars_raw"] = table[r["name"]]["n_stars_raw"]
    return rows


FIELDS = ["uid", "name", "M_ecl", "m_max", "n_stars_raw", "entry",
          "kind", "N", "sigma_N", "m_lo", "m_hi"]


def main():
    GATE4.mkdir(parents=True, exist_ok=True)
    rows = load_rows()

    out, census = [], {}
    for r in rows:
        entries = parse_census(r["n_stars_raw"])
        census[r["n_stars_raw"].strip()] = len(entries)
        if not entries:
            out.append(dict(uid=r["uid"], name=r["name"], M_ecl=r["M_ecl"],
                            m_max=r["m_max"], n_stars_raw=r["n_stars_raw"],
                            entry=-1, kind="none", N="", sigma_N="",
                            m_lo="", m_hi=""))
            continue
        for k, e in enumerate(entries):
            out.append(dict(uid=r["uid"], name=r["name"], M_ecl=r["M_ecl"],
                            m_max=r["m_max"], n_stars_raw=r["n_stars_raw"],
                            entry=k, kind=e["kind"],
                            N="" if e["N"] is None else f"{e['N']:.6g}",
                            sigma_N="" if e["sigma_N"] is None else f"{e['sigma_N']:.6g}",
                            m_lo="" if e["m_lo"] is None else f"{e['m_lo']:.6g}",
                            m_hi="" if e["m_hi"] is None else f"{e['m_hi']:.6g}"))

    with open(GATE4 / "counts_parsed.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=FIELDS)
        wr.writeheader()
        wr.writerows(out)

    # ---- census -------------------------------------------------------------
    kinds = {}
    for o in out:
        kinds[o["kind"]] = kinds.get(o["kind"], 0) + 1
    n_rows = len(rows)
    n_none = sum(1 for o in out if o["kind"] == "none")
    n_two = sum(1 for k, v in census.items() if v == 2)
    n_bad = sum(1 for o in out if o["kind"] == "unparsed")

    print(f"clusters            {n_rows}")
    print(f"distinct cells      {len(census)}")
    print(f"rows with no census {n_none}")
    print(f"cells with 2 counts {n_two}")
    print(f"entry kinds         {kinds}")
    print(f"unparsed entries    {n_bad}")

    if n_bad:
        for o in out:
            if o["kind"] == "unparsed":
                print(f"  UNPARSED {o['uid']} {o['name']}: {o['n_stars_raw']!r}")
        raise SystemExit(1)
    print(f"\nwrote {GATE4/'counts_parsed.csv'}")


if __name__ == "__main__":
    main()
