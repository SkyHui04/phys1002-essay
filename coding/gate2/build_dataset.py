#!/usr/bin/env python3
"""
Build the analysis-ready cluster table from the two extracted compilations.

Two catalogues measure the same relation two different ways:

  Weidner+2013 (Table 4)   M_ecl  [M_sun, integrated, canonical-IMF extrapolation]
                           m_max  [M_sun, from spectral type]
                           age, distance, spectral type
  M&C 2008 (Appendix B)    n      [membership number]
                           m_max  [M_sun]
                           -> M_ecl = n * 0.36 M_sun, the catalogue's own
                              mean stellar mass after brown-dwarf subtraction
                              (M&C 2008, Appendix B, first paragraph)

Both catalogues contain nested or repeated entries for the same physical
region. Including them all would weight a few well-studied regions many times
over and, worse, mix a spatial sub-region with the region as a whole. The
resolution rule below is mechanical so that it can be audited:

    within a duplicate group, keep the entry with the largest M_ecl
    (equivalently, the most complete aperture).

For Taurus-Auriga and Cha I that keeps the whole-field entry over the
sub-clusters; for IC 348 it keeps the more massive of the two sub-clusters;
for repeated literature measurements of one cluster it keeps the most
complete member count.

Outputs
-------
data/unified_clusters.csv
data/duplicates_resolved.csv
"""

from __future__ import annotations

import csv
import re
import unicodedata
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"

MEAN_STELLAR_MASS = 0.36  # M_sun, M&C 2008 Appendix B

# Cross-catalogue identifications that name normalisation cannot make.
# key: normalised Weidner name -> normalised M&C name
CROSS_ALIASES = {
    "ρ oph": "ρ ophiuchi",
    "σ ori": "σ orionis",
    "berkeley 86": "ber 86",
    "bd 40 4124": "bd+40 4124",
    "ser svs2": "ser svs 2",
    "taurus-auriga (whole field)": "taurus-auriga",
}


def norm(name: str) -> str:
    s = unicodedata.normalize("NFKC", name).lower()
    s = re.sub(r"\[[^\]]*\]\s*", "", s)      # [FSR2007] 734 -> 734
    s = s.replace("α", "alpha")
    s = re.sub(r"[^a-z0-9+]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def weidner_group(name: str):
    """Nested-aperture groups inside Weidner+2013."""
    if re.match(r"taurus-auriga", name.lower()):
        return "Taurus-Auriga"
    if re.match(r"cha i\b", name.lower()):
        return "Cha I"
    if re.match(r"ic 348\b", name.lower()):
        return "IC 348"
    return None


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def fnum(x):
    return None if x in ("", None) else float(x)


def main():
    w = load(DATA / "weidner2013_table4.csv")
    m = load(DATA / "maschberger_clarke2008_appB.csv")

    rows = []

    # ---------------- Weidner+2013 ----------------
    groups = defaultdict(list)
    for r in w:
        g = weidner_group(r["name"])
        if g:
            groups[g].append(r["id"])
    keep_w = {}
    for g, ids in groups.items():
        best = max(ids, key=lambda i: fnum(next(x for x in w if x["id"] == i)["M_ecl"]))
        keep_w[g] = best

    for r in w:
        g = weidner_group(r["name"])
        keep = True
        reason = ""
        if g and keep_w[g] != r["id"]:
            keep = False
            reason = f"nested_aperture:{g}"
        rows.append(dict(
            uid=f"W{int(r['id']):03d}",
            catalogue="Weidner2013",
            name=r["name"],
            duplicate_group=g or "",
            M_ecl=fnum(r["M_ecl"]),
            M_ecl_err_lo=fnum(r["M_ecl_err_lo"]),
            M_ecl_err_hi=fnum(r["M_ecl_err_hi"]),
            m_max=fnum(r["m_max"]),
            m_max_err_lo=fnum(r["m_max_err_lo"]),
            m_max_err_hi=fnum(r["m_max_err_hi"]),
            age_lo=fnum(r["age_lo"]),
            age_hi=fnum(r["age_hi"]),
            n_stars=None,
            distance_kpc=fnum(r["distance_kpc"]),
            flags=r["flags"],
            keep=keep,
            exclusion_reason=reason,
            mass_definition="integrated_M_ecl",
        ))

    # ---------------- M&C 2008 ----------------
    g2 = defaultdict(list)
    for i, r in enumerate(m):
        g2[norm(r["name"])].append(i)
    keep_m = {}
    for g, idxs in g2.items():
        keep_m[g] = max(idxs, key=lambda i: fnum(m[i]["n_stars"]))

    for i, r in enumerate(m):
        g = norm(r["name"])
        keep = keep_m[g] == i
        n = fnum(r["n_stars"])
        rows.append(dict(
            uid=f"M{i+1:03d}",
            catalogue="MaschbergerClarke2008",
            name=r["name"],
            duplicate_group=r["name"] if len(g2[g]) > 1 else "",
            M_ecl=None if n is None else round(n * MEAN_STELLAR_MASS, 4),
            M_ecl_err_lo=None,
            M_ecl_err_hi=None,
            m_max=fnum(r["m_max"]),
            m_max_err_lo=None,
            m_max_err_hi=None,
            age_lo=None,
            age_hi=None,
            n_stars=n,
            distance_kpc=None,
            flags="",
            keep=keep,
            exclusion_reason="" if keep else "repeated_measurement",
            mass_definition="n_x_0.36",
        ))

    # ---------------- cross-match ----------------
    w_index = {norm(r["name"]): r["uid"] for r in rows if r["catalogue"] == "Weidner2013"}
    for r in rows:
        if r["catalogue"] != "MaschbergerClarke2008":
            r["matched_in_other"] = ""
            continue
        key = norm(r["name"])
        key = CROSS_ALIASES.get(key, key)
        r["matched_in_other"] = w_index.get(key, "")

    fields = ["uid", "catalogue", "name", "duplicate_group", "M_ecl",
              "M_ecl_err_lo", "M_ecl_err_hi", "m_max", "m_max_err_lo",
              "m_max_err_hi", "age_lo", "age_hi", "n_stars", "distance_kpc",
              "mass_definition", "flags", "keep", "exclusion_reason",
              "matched_in_other"]
    with open(DATA / "unified_clusters.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        wr.writerows(rows)

    # ---------------- duplicate report ----------------
    dup = [r for r in rows if r["duplicate_group"]]
    with open(DATA / "duplicates_resolved.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["catalogue", "duplicate_group", "uid",
                                           "name", "M_ecl", "m_max", "keep",
                                           "exclusion_reason"])
        wr.writeheader()
        for r in sorted(dup, key=lambda x: (x["catalogue"], x["duplicate_group"])):
            wr.writerow({k: r[k] for k in wr.fieldnames})

    kept_w = [r for r in rows if r["catalogue"] == "Weidner2013" and r["keep"]]
    kept_m = [r for r in rows if r["catalogue"] == "MaschbergerClarke2008" and r["keep"]]
    matched = [r for r in kept_m if r["matched_in_other"]]
    print(f"Weidner+2013 : {len(w):3d} rows -> {len(kept_w):3d} kept "
          f"({len(w)-len(kept_w)} nested-aperture duplicates removed)")
    print(f"M&C 2008     : {len(m):3d} rows -> {len(kept_m):3d} kept "
          f"({len(m)-len(kept_m)} repeated measurements removed)")
    print(f"cross-matched: {len(matched)} M&C clusters identified in Weidner+2013")
    print("\nmatched pairs:")
    for r in matched:
        wrow = next(x for x in rows if x["uid"] == r["matched_in_other"])
        print(f"  {r['name']:<22} m_max {r['m_max']:>6} (M&C)  vs  "
              f"{wrow['m_max']:>6} (W)   M_ecl {r['M_ecl']:>9.1f} vs {wrow['M_ecl']:>9.1f}")


if __name__ == "__main__":
    main()
