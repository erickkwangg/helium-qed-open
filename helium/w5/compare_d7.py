#!/usr/bin/env python3
"""W5: compare stage D7 part 1 (d7_hydrogen_shr.json) with PYP21r's hydrogenic formulas (Appendix app:hydr).

Run only after d7_hydrogen_shr.json was pushed (commit 711d4ef, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: E_0 (line 2779), E^(4) (2780), the hydrogenic limit
of <H_R' G' H_R> (2797) and the one-electron H_R, H_R' (2802-2804).

  python helium/w5/compare_d7.py [--sources DIR] > helium/w5/compare_d7_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("E0", 2779, r"&E_0 =-\frac{Z^2}{2n^2}"),
    ("E4", 2780, r"&E^{(4)} = Z^4\bigg(\frac{3}{8n^4} - \frac{1}{2n^3}\bigg)"),
    ("S_HR", 2797, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle &=& Z^6\bigg(-\frac{1}{n^6}-\frac{4}{3n^5}+\frac{3}{n^4}+\frac{7}{3n^3}\bigg)"),
    ("H_R", 2802, r"H_R|\phi\rangle &=&\bigg[-\frac12\bigg(E_0+\frac{Z}{r}\bigg)^2-\frac{Z}{4}\frac{\vec r\cdot\vec\nabla}{r^3}"),
    ("H_R'", 2804, r"H_R'|\phi\rangle &=& -2Z\frac{\vec r\cdot\vec\nabla}{r^3}|\phi\rangle"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d7_hydrogen_shr.json").read_text())
    print("W5 stage D7 part 1: the one-electron limit of S_HR, ours against PYP21r Appendix app:hydr (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d7_hydrogen_shr.json (pushed in 711d4ef before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    Z, n = sp.symbols("Z n", positive=True)
    printed = {"E0": -Z**2 / (2 * n**2), "E4": Z**4 * (sp.Rational(3, 8) / n**4 - sp.Rational(1, 2) / n**3),
               "S_HR": Z**6 * (-1 / n**6 - sp.Rational(4, 3) / n**5 + 3 / n**4 + sp.Rational(7, 3) / n**3)}
    red = ours["reduction"]
    ok_ops = (red["a"], red["ap"]) == ("-1/4", "2")
    print(f"  one-electron H_R, H_R' (lines 2802-2804): ours -(1/2)(E0 + Z/r)^2 - (Z/4) r.nabla/r^3 and -2 Z r.nabla/r^3:"
          f" {'equal' if ok_ops else 'DIFFER'}")
    n_eq, n_all = int(ok_ops), 1
    print("")
    print("   state  quantity  ours            printed (line)            ")
    for st, nn in (("1s", 1), ("2s", 2)):
        for key, line in (("E0", 2779), ("E4", 2780), ("S_HR", 2797)):
            o = sp.sympify(ours["states"][st][key if key != "S_HR" else "S_HR"], locals={"Z": Z})
            p = sp.simplify(printed[key].subs(n, nn))
            eq = sp.simplify(o - p) == 0
            n_eq += eq
            n_all += 1
            print(f"   {st}     {key:<8}  {str(o):<15} {str(p):<15} ({line})  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {n_all} rows equal.")
    print("Reading. Our one-electron S_HR, from our own H_R and H_R' (stage D3 part 1) and an exact solution of the")
    print("first-order equation, equals PYP21r's closed formula at n = 1 and n = 2, and our <H_R> equals the Breit energy.")
    print("This is the hydrogenic value PYP21r uses to fix E_SE's electron-nucleus delta coefficient (its matching to the")
    print("hydrogen 1S result). Two values of n test the formula's four terms only in part.")
    print("Not blind: before deriving them I had evaluated the printed formula at n = 1 and 2 (3 Z^6 and 27 Z^6/64).")


if __name__ == "__main__":
    main()
