#!/usr/bin/env python3
"""
Extract the two published m_max-Mecl compilations from their arXiv LaTeX sources.

Sources
-------
Weidner, Kroupa & Pflamm-Altenburg (2013), MNRAS 434, 84, arXiv:1306.1229
    Appendix A, Table 4 ("Literature data for the m_max-Mecl relation").
Maschberger & Clarke (2008), MNRAS 391, 711, arXiv:0808.4089
    Appendix B ("Data of the used clusters").

The raw sources are downloaded by `fetch_sources.sh` into `data/raw/<arxiv-id>/`.
Nothing here is hand-edited: every number is parsed from the LaTeX.

Usage
-----
    python3 coding/gate2/extract_tables.py
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data"

# --------------------------------------------------------------------------
# LaTeX helpers
# --------------------------------------------------------------------------


GREEK = {
    "alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "epsilon": "ε",
    "zeta": "ζ", "eta": "η", "theta": "θ", "iota": "ι", "kappa": "κ",
    "lambda": "λ", "mu": "μ", "nu": "ν", "xi": "ξ", "pi": "π", "rho": "ρ",
    "sigma": "σ", "tau": "τ", "upsilon": "υ", "phi": "φ", "chi": "χ",
    "psi": "ψ", "omega": "ω", "Omega": "Ω", "Delta": "Δ", "Sigma": "Σ",
    "Gamma": "Γ", "Theta": "Θ", "Lambda": "Λ", "Phi": "Φ", "Psi": "Ψ",
}

def strip_latex(s: str) -> str:
    s = s.replace("$", "").replace("\\,", " ").replace("\\ ", " ")
    s = s.replace("\\pm", "+-").replace("\\cdot", "*")
    s = s.replace("\\geq", ">=").replace("\\le", "<=").replace("\\ge", ">=")
    s = s.replace("^{\\circ}", "deg")
    s = s.replace("\\ast", "").replace("\\dagger", "")
    s = s.replace("^{a,}", "").replace("^{a}", "")
    for k, v in GREEK.items():
        s = s.replace("\\" + k, v)
    s = s.replace("{", "").replace("}", "").replace("^", "")
    s = re.sub(r"\\[a-zA-Z]+", "", s)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


NUM = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"


def parse_value_with_errors(field: str):
    """Return (value, err_lo, err_hi) from one LaTeX numeric cell.

    Handles the three forms actually used in the sources:
        7_{-4}^{+8}      asymmetric errors
        16 \\pm 8        symmetric error
        1.3 \\cdot 10^{4} \\pm 3000
    A missing value is returned as None.
    """
    s = strip_latex(field)
    if not s or s in {"-", "?", "--"}:
        return None, None, None

    # scientific notation written as 1.3 * 10^4
    s = re.sub(r"(%s)\s*\*\s*10\^?\s*(%s)" % (NUM, NUM),
               lambda m: repr(float(m.group(1)) * 10 ** float(m.group(2))), s)

    m = re.search(r"(%s)\s*\+\s*-\s*(%s)" % (NUM, NUM), s)
    if m:
        v, e = float(m.group(1)), float(m.group(2))
        return v, e, e

    m = re.search(r"(%s)\s*_\s*-\s*(%s)\s*\^?\s*\+\s*(%s)" % (NUM, NUM, NUM), s)
    if m:
        return float(m.group(1)), float(m.group(2)), float(m.group(3))

    # "<1", "0.1-1", "1-2", "2-4" style ranges -> midpoint, bounds kept separately
    m = re.search(r"(%s)\s*-\s*(%s)" % (NUM, NUM), s)
    if m and not re.match(r"^%s$" % NUM, s.strip()):
        lo, hi = float(m.group(1)), float(m.group(2))
        return 0.5 * (lo + hi), lo, hi

    m = re.search(r"(%s)" % NUM, s)
    if m:
        return float(m.group(1)), None, None
    return None, None, None


def parse_age(field: str):
    """Return (age_lo, age_hi) in Myr. Upper limits are encoded as (0, bound)."""
    s = strip_latex(field).replace("<", "").replace("=", "").strip()
    if not s or s == "?":
        return None, None
    m = re.search(r"(%s)\s*\+\s*-\s*(%s)" % (NUM, NUM), s)
    if m:
        v, e = float(m.group(1)), float(m.group(2))
        return max(0.0, v - e), v + e
    m = re.search(r"(%s)\s*_\s*-\s*(%s)\s*\^?\s*\+\s*(%s)" % (NUM, NUM, NUM), s)
    if m:
        return float(m.group(1)) - float(m.group(2)), float(m.group(1)) + float(m.group(3))
    m = re.search(r"(%s)\s*-\s*(%s)" % (NUM, NUM), s)
    if m:
        return float(m.group(1)), float(m.group(2))
    m = re.search(r"(%s)" % NUM, s)
    if m:
        return float(m.group(1)), float(m.group(1))
    return None, None


# --------------------------------------------------------------------------
# Weidner, Kroupa & Pflamm-Altenburg (2013), Table 4
# --------------------------------------------------------------------------

def extract_weidner2013():
    tex = (RAW / "1306.1229" / "WKP_IMFpropornot_astroph.tex").read_text(errors="replace")
    start = tex.index(r"\caption{\label{tab:newclusters}")
    end = tex.index(r"\end{longtable}", start)
    body = tex[start:end]

    # Row 66 (Alicante 5) is wrapped over two source lines, so join first.
    logical, buf = [], ""
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("\\") or line.startswith("%"):
            continue
        if not buf and not re.match(r"^\d+&", line):
            continue
        buf = f"{buf} {line}".strip() if buf else line
        if buf.endswith("\\\\"):
            logical.append(buf)
            buf = ""
    if buf:
        logical.append(buf)

    rows = []
    for line in logical:
        if not re.match(r"^\d+&", line):
            continue
        line = re.sub(r"\\\\\s*$", "", line).strip()
        cells = [c.strip() for c in line.split("&")]
        if len(cells) < 8:
            continue
        no = int(cells[0])
        name_raw = cells[1]
        name = strip_latex(name_raw).strip(" ,;")
        flags = []
        if "\\ast" in name_raw:
            flags.append("new_in_2013")
        if "dagger" in name_raw:
            flags.append("low_error")
        if re.search(r"\^\{a", name_raw):
            flags.append("corrected")

        mecl, mecl_lo, mecl_hi = parse_value_with_errors(cells[2])
        mmax, mmax_lo, mmax_hi = parse_value_with_errors(cells[3])
        age_lo, age_hi = parse_age(cells[4])

        # distance: take the first numeric token, keep the raw cell for auditing
        dist_s = strip_latex(cells[5])
        dm = re.search(NUM, dist_s)
        dist = float(dm.group(0)) if dm else None

        rows.append(dict(
            source="Weidner2013",
            id=no,
            name=name,
            M_ecl=mecl,
            M_ecl_err_lo=mecl_lo,
            M_ecl_err_hi=mecl_hi,
            m_max=mmax,
            m_max_err_lo=mmax_lo,
            m_max_err_hi=mmax_hi,
            age_lo=None if age_lo is None else round(age_lo, 6),
            age_hi=None if age_hi is None else round(age_hi, 6),
            distance_kpc=dist,
            n_stars_raw=strip_latex(cells[6]),
            mmax_star_id=strip_latex(cells[7]).strip(" ,;"),
            sp_type=strip_latex(cells[8]).strip(" ,;") if len(cells) > 8 else "",
            flags=";".join(flags),
            raw_line=line,
        ))
    return rows


# --------------------------------------------------------------------------
# Maschberger & Clarke (2008), Appendix B
# --------------------------------------------------------------------------

def extract_maschberger2008():
    tex = (RAW / "0808.4089" / "mmax_revised.tex").read_text(errors="replace")
    start = tex.index(r"\begin{tabbing}")
    end = tex.index(r"\end{tabbing}", start)
    body = tex[start:end]

    rows = []
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("\\") or line.startswith("%"):
            continue
        # Name \> \> m_max \' \> n \' \> Ref
        parts = [p.strip() for p in line.split("\\>")]
        if len(parts) < 3:
            continue
        name = strip_latex(parts[0])
        if not name or name.lower().startswith("name"):
            continue
        tail = "\\>".join(parts[2:])
        nums = [p.strip() for p in tail.split("\\'")]
        if len(nums) < 2:
            continue
        mmax_s, n_s = nums[0], nums[1]
        ref = nums[2].replace("\\>", "").strip() if len(nums) > 2 else ""

        def first_num(s):
            m = re.search(NUM, strip_latex(s))
            return float(m.group(0)) if m else None

        rows.append(dict(
            source="MaschbergerClarke2008",
            name=name,
            m_max=first_num(mmax_s),
            n_stars=first_num(n_s),
            ref=ref,
            raw_line=line,
        ))
    return rows


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    w = extract_weidner2013()
    fields = ["source", "id", "name", "M_ecl", "M_ecl_err_lo", "M_ecl_err_hi",
              "m_max", "m_max_err_lo", "m_max_err_hi", "age_lo", "age_hi",
              "distance_kpc", "n_stars_raw", "mmax_star_id", "sp_type", "flags", "raw_line"]
    with open(OUT / "weidner2013_table4.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        wr.writerows(w)

    m = extract_maschberger2008()
    fields2 = ["source", "name", "m_max", "n_stars", "ref", "raw_line"]
    with open(OUT / "maschberger_clarke2008_appB.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields2)
        wr.writeheader()
        wr.writerows(m)

    print(f"Weidner+2013 Table 4 : {len(w)} rows")
    print(f"M&C 2008 Appendix B  : {len(m)} rows")

    bad = [r for r in w if r["M_ecl"] is None or r["m_max"] is None]
    print(f"  rows with missing M_ecl or m_max: {len(bad)}")
    for r in bad:
        print("   ", r["id"], r["name"], r["M_ecl"], r["m_max"])
    bad2 = [r for r in m if r["m_max"] is None or r["n_stars"] is None]
    print(f"  M&C rows with missing values: {len(bad2)}")
    for r in bad2:
        print("   ", r["name"])


if __name__ == "__main__":
    main()
