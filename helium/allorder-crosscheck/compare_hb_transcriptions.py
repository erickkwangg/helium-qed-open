#!/usr/bin/env python3
"""S6: compare the lead's H-B data (data/, task S5) with the blind checker's (check/, task S6).

The checker's files were written and committed (e06e154, aa85937) before the lead's
files were opened. This script reads only the CSV files; it does not use the lead's code.

For every value present in both transcriptions it compares, exactly:
  * the value and the uncertainty, as rationals (so 0.52490 = 0.5249 but 0.5249 != 0.5248),
  * the printed digits (after removing LaTeX thin spaces, $ and \\multicolumn/\\nicefrac
    wrappers), so a dropped trailing zero or a different printed precision also counts,
  * the unit (after removing descriptive notes in parentheses).
It then lists the keys found in only one of the two files.

Keys: (paper, table, row, variant, column). Rows and columns are matched by a fixed
normalisation (spaces, braces, '_', '^', '|', ',' removed; "Z = 10" and "10" both become
Z=10). The three quoted constants are matched by the explicit map CONSTANTS below.

Usage: python3 compare_hb_transcriptions.py [--lead DIR] [--check DIR]
Exit status 0 if there are no differences in values present in both files.
"""
import argparse
import csv
import re
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

# lead (row, column) of YPP23_quoted_constants.csv -> checker row name in quoted_constants_check.csv
CONSTANTS = {
    ("B_50 (two-loop hydrogenic coefficient)", ""): "B_50",
    ("delta_1, 1/Z coefficient of the Dirac delta matrix element", "2^3S"): "delta_1(2^3S)",
    ("delta_1, 1/Z coefficient of the Dirac delta matrix element", "2^3P"): "delta_1(2^3P)",
}


def canon_col(s):
    s = re.sub(r"\s*=\s*2\^\d[SP](_\d)?$", "", s.strip())     # lead's "(1s2s)_1 = 2^3S_1"
    return re.sub(r"[\s{}|^_]", "", s)


def canon_row(s):
    s = re.sub(r"[\s,]", "", s)
    if re.fullmatch(r"\d+", s):
        s = f"Z={s}"
    return s


def canon_variant(s):
    s = s.strip()
    return {"": "main", "this work": "main", "Coulomb gauge": "Coulomb"}.get(s, s)


def canon_unit(s):
    s = re.sub(r"\s*\((function|E\^).*\)$", "", s.strip())
    return s.split(",")[0].strip()


def canon_printed(s):
    s = s.strip()
    m = re.fullmatch(r"\\multicolumn\{\d+\}\{[lcr]\}\{(.*)\}", s)
    if m:
        s = m.group(1)
    s = re.sub(r"\s+", "", s.replace("\\,", "").replace("$", ""))
    m = re.fullmatch(r"\\nicefrac\{(\d+)\}\{(\d+)\}", s)
    if m:
        s = f"{m.group(1)}/{m.group(2)}"
    return s


def exact(s):
    s = s.strip()
    if s == "":
        return None
    if "/" in s:
        return Fraction(s)
    return Fraction(Decimal(s))


def table_id(s):
    m = re.match(r"Table (\d+) \(", s)
    return int(m.group(1)) if m else "text"


def load_lead(d):
    out = {}
    for f in sorted(Path(d).glob("*.csv")):
        with open(f, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                t = table_id(r["table"])
                if t == "text":
                    key = (r["key"], "text", CONSTANTS[(r["row"], r["column"])], "main", "value")
                else:
                    key = (r["key"], t, canon_row(r["row"]), canon_variant(r["variant"]),
                           canon_col(r["column"]))
                assert key not in out, ("duplicate lead key", key)
                out[key] = dict(r, file=f.name)
    return out


def load_check(d):
    out = {}
    for f in sorted(Path(d).glob("*.csv")):
        if f.name == "MANIFEST.csv":
            continue
        with open(f, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                if r["table"] == "text":
                    key = (r["source"], "text", r["row"], "main", "value")
                else:
                    key = (r["source"], int(r["table"]), canon_row(r["row"]),
                           canon_variant(r["variant"]), canon_col(r["column"]))
                assert key not in out, ("duplicate checker key", key)
                out[key] = dict(r, file=f.name)
    return out


def compare(lead, check):
    """Return (n_matched, differences, lead_only, check_only)."""
    diffs = []
    common = sorted(set(lead) & set(check), key=str)
    for k in common:
        a, b = lead[k], check[k]
        problems = []
        if exact(a["value"]) != exact(b["value"]):
            problems.append(f"value {a['value']} (lead) != {b['value']} (checker)")
        if exact(a["uncertainty"]) != exact(b["uncertainty"]):
            problems.append(f"uncertainty {a['uncertainty']!r} (lead) != {b['uncertainty']!r} (checker)")
        if canon_printed(a["printed"]) != canon_printed(b["printed"]):
            problems.append(f"printed {a['printed']!r} (lead) != {b['printed']!r} (checker)")
        if canon_unit(a["unit"]) != canon_unit(b["unit"]):
            problems.append(f"unit {a['unit']!r} (lead) != {b['unit']!r} (checker)")
        if a["arxiv"] != b["arxiv"]:
            problems.append(f"arXiv version {a['arxiv']} (lead) != {b['arxiv']} (checker)")
        if problems:
            diffs.append((k, problems))
    lead_only = sorted(set(lead) - set(check), key=str)
    check_only = sorted(set(check) - set(lead), key=str)
    return len(common), diffs, lead_only, check_only


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--lead", default=str(HERE / "data"))
    ap.add_argument("--check", default=str(HERE / "check"))
    a = ap.parse_args(argv)
    lead, check = load_lead(a.lead), load_check(a.check)
    n, diffs, lead_only, check_only = compare(lead, check)
    print(f"lead values: {len(lead)}; checker values: {len(check)}")
    print(f"values in both: {n}; differences: {len(diffs)}")
    for k, probs in diffs:
        print(f"  DIFFERENCE {k}: " + "; ".join(probs))
    print(f"lead only (not in the checker's files): {len(lead_only)}")
    for k in lead_only:
        print(f"  lead only {k}: {lead[k]['printed']}")
    print(f"checker only (not in the lead's files): {len(check_only)}")
    groups = {}
    for k in check_only:
        groups.setdefault((k[0], k[1], k[3]), []).append(k)
    for g, ks in sorted(groups.items(), key=str):
        print(f"  checker only, {g[0]} table {g[1]}, variant {g[2]!r}: {len(ks)} values")
        if len(ks) <= 4:
            for k in ks:
                print(f"    {k}: {check[k]['printed']}")
    return 0 if not diffs else 1


if __name__ == "__main__":
    sys.exit(main())
