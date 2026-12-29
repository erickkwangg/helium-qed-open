#!/usr/bin/env python3
"""W5: compare task step 4 (d11_rad23.json) with PYP21's eq:QED2 and eq:QED3.

Run only after d11_rad23.json was pushed (commit 4af784b, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex: the text on the electron-electron terms (lines 406-409), eq:QED2 (line 412)
and eq:QED3 (line 418, the prefactor; its bracket, lines 419-427, equals the S-state C40 exactly by task C8's check,
helium/checks/c8/REPORT.md row "Three-loop bracket", and is not re-read here).

  python helium/w5/compare_d11.py [--sources DIR] > helium/w5/compare_d11_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("electron-nucleus contact only", 407, r"results, keeping only the part proportional to the electron-nucleus contact interaction, whereas"),
    ("electron-electron terms vanish", 408, r"the electron-electron contact interaction terms vanish because the nonrelativistic wave function"),
    ("antisymmetry", 409, r"is antisymmetric with respect to the exchange $\vec r_1\leftrightarrow\vec r_2$. Therefore, the"),
    ("eq:QED2", 412, r"E^{(7)}_{\rm rad2} = \frac{Z^2}{2\pi^2}\,Q_1\, B_{50}\,,"),
    ("eq:QED3 prefactor", 418, r"E^{(7)}_{\rm rad3} = &\ \frac{Z}{2\pi^3}\,Q_1\,"),
]


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21/hea7lamb_v2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d11_rad23.json").read_text())
    print("W5 step 4: the operator forms of E_rad2 and E_rad3, ours against PYP21 (arXiv:2103.01037v2)")
    print("Ours: helium/w5/d11_rad23.json (pushed in 4af784b before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    Z, Q1, B50, C40 = sp.symbols("Z Q1 B50 C40")
    loc = {"Z": Z, "Q1": Q1, "B50": B50, "C40": C40}
    o2 = sp.sympify(ours["helium_operator"]["rad2"], locals=loc)
    o3 = sp.sympify(ours["helium_operator"]["rad3"], locals=loc)
    rows = [
        ("E_rad2 = (Z^2/(2 pi^2)) Q1 B50 (412)", o2, Z**2 / (2 * sp.pi**2) * Q1 * B50),
        ("E_rad3 = (Z/(2 pi^3)) Q1 C40 (418; bracket = C40 by C8)", o3, Z / (2 * sp.pi**3) * Q1 * C40),
        ("electron-electron terms on triplets (406-409, by reading)", sp.Integer(0) if ours["ee_terms_on_triplets"].startswith("0") else sp.nan, 0),
    ]
    w = max(len(x[0]) for x in rows)
    n_eq = 0
    print(f"  {'row (PYP21 line)':<{w}}  {'ours':<24}  {'printed':<24}  result")
    for name, o, p in rows:
        eq = sp.simplify(o - p) == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(o):<24}  {str(p):<24}  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("The third row compares a reason, not a number: PYP21 says the electron-electron contact terms vanish because the")
    print("wave function is antisymmetric; ours adds the power counting that at this order every such term is delta^3(r)")
    print("times a function regular at r = 0 (no derivative terms), which is what makes the antisymmetry enough.")


if __name__ == "__main__":
    main()
