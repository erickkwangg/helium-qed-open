#!/usr/bin/env python3
"""Lead transcription for task S5: the all-order and Zα-expansion data that H-B uses.

Reads the arXiv LaTeX sources of YPP22a (arXiv:2206.14161) and YPP23
(arXiv:2211.17062), extracts the tables listed in helium/targets/SOURCES.md (c),
and writes one CSV per table to helium/allorder-crosscheck/data/. Data only: no
fitting or analysis (that is task R2, after the preregistration is posted).

The blind re-check (task S6) must not read this file or its output.

Run from the repository root:  python helium/allorder-crosscheck/lead/transcribe_hb.py [--cache DIR]
"""

import argparse
import csv
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helium" / "targets" / "lead"))
from transcribe import clean_number, fetch, rows_of, table_body  # noqa: E402

OUT = ROOT / "helium" / "allorder-crosscheck" / "data"
PAPERS = {
    "YPP22a": ("2206.14161v1", "10.1103/PhysRevA.106.022815"),
    "YPP23": ("2211.17062v1", "10.1103/PhysRevA.107.012810"),
}
JJ = ["(1s1s)_0", "(1s2s)_0", "(1s2s)_1 = 2^3S_1", "(1s2p1/2)_0 = 2^3P_0", "(1s2p1/2)_1",
      "(1s2p3/2)_1", "(1s2p3/2)_2 = 2^3P_2", "offdiag"]
TABLES = [
    # file stem, key, label, table number, unit, layout, columns
    ("YPP22a_table1_screened_self_energy", "YPP22a", "tab:sescr", 1, "alpha^2 (Z alpha)^3 (function G_sescr)", "by_Z", JJ),
    ("YPP22a_table2_screened_vacuum_polarization", "YPP22a", "tab:vpscr", 2, "alpha^2 (Z alpha)^3 (function G_vpscr)", "by_Z", JJ),
    ("YPP22a_table3_two_photon_exchange", "YPP22a", "tab:twoph", 3, "eV", "by_Z", JJ),
    ("YPP22a_table4_two_photon_coefficients", "YPP22a", "tab:coef:2ph:nonmix", 4, "dimensionless", "by_state",
     ["a20", "a40"]),
    ("YPP22a_table5_expansion_coefficients", "YPP22a", "tab:coef:nonmix", 5, "dimensionless", "by_state",
     ["a51", "a50", "a61", "a60", "a72", "a71"]),
    ("YPP22a_table6_higher_order_nonmixing", "YPP22a", "tab:ho:nonmix", 6, "m alpha^2 (Z alpha)^5", "sections_by_Z",
     ["1/Z^0", "1/Z^1", "1/Z^2+", "FNS", "Total"]),
    ("YPP23_table2_malpha7_coefficients", "YPP23", "tab:ma7", 2, "m alpha^7, divided by Z^6", "by_Z",
     ["2^3S E(7,2)/Z^6", "2^3S E(7,1)/Z^6", "2^3S E(7,0)/Z^6", "2^3P E(7,2)/Z^6", "2^3P_0 E(7,1)/Z^6",
      "2^3P_0 E(7,0)/Z^6", "2^3P_2 E(7,1)/Z^6", "2^3P_2 E(7,0)/Z^6"]),
]
QUOTED = [
    # quantity, state, printed, value, unit, location
    ("B_50 (two-loop hydrogenic coefficient)", "", "-21.554 47", "-21.55447", "dimensionless",
     "YPP23, Sec. on comparison with all-order results, text after the formula for c_1^(7,0)(2loop)"),
    ("delta_1, 1/Z coefficient of the Dirac delta matrix element", "2^3S", "-0.211 484", "-0.211484", "dimensionless",
     "YPP23, same section, text after the formula for c_1^(8,1) (quoted from Drake, Can. J. Phys. 66, 586 (1988))"),
    ("delta_1, 1/Z coefficient of the Dirac delta matrix element", "2^3P", "-0.085 951", "-0.085951", "dimensionless",
     "YPP23, same section, text after the formula for c_1^(8,1) (quoted from Drake, Can. J. Phys. 66, 586 (1988))"),
]
FIELDS = ["key", "arxiv", "doi", "table", "row", "variant", "column", "printed", "value", "uncertainty", "unit"]


def clean(cell):
    m = re.search(r"\\nicefrac\{?(\d+)\}?\{?(\d+)\}?", cell)
    if m:
        frac = f"{m.group(1)}/{m.group(2)}"
        return frac, "", frac
    return clean_number(cell)


def state_label(cell):
    text = re.sub(r"\\[,!]", "", cell).replace("$", "").replace("{", "").replace("}", "").replace(" ", "")
    text = text.replace("\\multicolumn1l", "")
    return text


def extract(entry, sources):
    stem, key, label, number, unit, layout, columns = entry
    arxiv, doi = PAPERS[key]
    rows, section, last_z = [], None, None
    for cells in rows_of(table_body(sources, label)):
        first = cells[0]
        if len(cells) == 1:
            section = state_label(first)
            continue
        variant = ""
        if layout in ("by_Z", "sections_by_Z"):
            z = first.strip()
            if re.fullmatch(r"\d+", z):
                last_z = z
            elif z.startswith("$c_") or z.startswith("c_"):
                last_z = state_label(z)
            elif z == "":
                tail = cells[-1]
                if "Coulomb" in tail:
                    variant = "Coulomb gauge"
                else:
                    continue  # rows quoting other papers are not transcribed
            else:
                continue
            row = f"Z = {last_z}" if last_z.isdigit() else last_z
            if layout == "sections_by_Z":
                row = f"{section}, {row}"
        else:
            row = state_label(first)
        for index, name in enumerate(columns, start=1):
            if index >= len(cells):
                break
            parsed = clean(cells[index])
            if parsed is None:
                continue
            value, uncertainty, printed = parsed
            rows.append({"key": key, "arxiv": arxiv, "doi": doi, "table": f"Table {number} ({label})",
                         "row": row, "variant": variant, "column": name, "printed": printed,
                         "value": value, "uncertainty": uncertainty, "unit": unit})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--cache", type=pathlib.Path, default=ROOT / ".agent" / "arxiv-cache")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    sources = {key: fetch(arxiv, args.cache) for key, (arxiv, _) in PAPERS.items()}
    total = 0
    for entry in TABLES:
        rows = extract(entry, sources[entry[1]])
        with open(OUT / f"{entry[0]}.csv", "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        total += len(rows)
        print(f"{entry[0]}.csv: {len(rows)} values")
    arxiv, doi = PAPERS["YPP23"]
    with open(OUT / "YPP23_quoted_constants.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for quantity, state, printed, value, unit, where in QUOTED:
            writer.writerow({"key": "YPP23", "arxiv": arxiv, "doi": doi, "table": where, "row": quantity,
                             "variant": "", "column": state, "printed": printed, "value": value,
                             "uncertainty": "", "unit": unit})
    print(f"YPP23_quoted_constants.csv: {len(QUOTED)} values; total {total + len(QUOTED)}")


if __name__ == "__main__":
    main()
