#!/usr/bin/env python3
"""W5: compare stage D8 part 2b (d8_vp_en_assembly.json) with PYP21r's H_L^en and the delta terms of E_VP^en.

Run only after d8_vp_en_assembly.json was pushed (commit 2804753, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: H_L^en (lines 2098-2100); the input taken as printed,
E_sec^en's delta coefficient (lines 2121-2122; checked here only as a transcription); the delta coefficient
and the p delta p term of E_Ue^en (lines 2187-2188, 2192) and of VP:total (lines 2288-2289). The ln alpha term
of those lines comes from rescaling (Z alpha)^2/r_1^4 to atomic units, which the assembly does not include;
it is reported, not compared.

  python helium/w5/compare_d8c.py [--sources DIR] > helium/w5/compare_d8c_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("H_L^en", 2098, r"-\frac{13\,\alpha^2}{210 }\vec\nabla^2 Z\,\delta^d(r_1) + (1\leftrightarrow2)"),
    ("H_L^en rewritten", 2099, r"&=&\frac{13\,\alpha^2}{105 }\bigg[2\bigg(E_0-V-\frac{p_2^2}{2}\bigg)Z\,\delta^d(r_1)"),
    ("H_L^en rewritten, p delta p", 2100, r"-\vec p_1\,Z\,\delta^d(r_1)\,\vec p_1\bigg]"),
    ("E_sec^en delta coefficient (input)", 2121, r"\Big(2E_0-\frac{2\alpha}{r_2}+\Big\langle\frac{\alpha}{r}\Big\rangle"),
    ("E_sec^en delta coefficient (input), cont.", 2122, r"+\frac{(Z\alpha)^2}{2\epsilon}-2(Z\alpha)^2\Big)\,\pi Z\alpha\, \delta^3(r_1)"),
    ("E_Ue^en delta coefficient", 2187, r"\bigg(\frac{1}{7}E_0-\frac{1}{7\,r_2}-\frac{13Z}{7\,r_2}+\frac{13p_2^2}{14}+\bigg\langle\frac{1}{r}\bigg\rangle"),
    ("E_Ue^en delta coefficient, cont.", 2188, r"+\frac{127}{105}Z^2-2Z^2\ln\alpha\bigg)\,\pi Z \delta^3(r_1)"),
    ("E_Ue^en p delta p", 2192, r"+\frac{13}{14}\vec p_1\,\pi Z\delta^3(r_1)\,\vec p_1"),
    ("VP:total delta coefficient", 2288, r"\bigg(\frac{1}{7}E_0-\frac{1}{7\,r_2}-\frac{13Z}{7\,r_2}+\frac{13p_2^2}{14}+\Big\langle\frac{1}{r}\Big\rangle"),
    ("VP:total delta coefficient, cont.", 2289, r"+\frac{127}{105}Z^2+Z^2\ln\alpha^{-2}\bigg)\,\pi Z \delta^3(r_1)"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d8_vp_en_assembly.json").read_text())
    print("W5 stage D8 part 2b: H_L^en and the delta terms of E_VP^en, ours against PYP21r (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d8_vp_en_assembly.json (pushed in 2804753 before this script existed; its cited input line")
    print("was corrected from 2117 to 2121-2122 in the commit of this script, no value changed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    Z, E0, eps, inv_r2, p2sq, inv_r_avg = sp.symbols("Z E0 epsilon inv_r2 p2sq inv_r_avg")
    loc = {"Z": Z, "E0": E0, "epsilon": eps, "inv_r2": inv_r2, "p2sq": p2sq, "inv_r_avg": inv_r_avg}
    S = lambda s: sp.sympify(s, locals=loc)
    rows = []
    # H_L^en (2099-2100): (13/105)[2(E0 - V - p2^2/2) Z delta(r1) - p1 Z delta(r1) p1], V delta(r1) = (1 - Z)/r2 delta(r1)
    printed_HL_delta = sp.Rational(13, 105) * 2 * (E0 - (1 - Z) * inv_r2 - p2sq / 2) * Z
    printed_HL_pdp = -sp.Rational(13, 105) * Z
    rows.append(("H_L^en, delta(r_1) term (2099)", S(ours["H_L_en"]["delta(r_1) coefficient"]), printed_HL_delta))
    rows.append(("H_L^en, p_1 delta(r_1) p_1 term (2100)", S(ours["H_L_en"]["p1 delta(r_1) p1 coefficient"]), printed_HL_pdp))
    # the input, as transcribed
    printed_Xsec = 2 * E0 - 2 * inv_r2 + inv_r_avg + Z**2 / (2 * eps) - 2 * Z**2
    rows.append(("input: E_sec^en delta coefficient (2121-2122)", S(ours["X_sec_input_as_printed"]), printed_Xsec))
    # the assembled delta coefficient, without the ln alpha term
    printed_X = E0 / 7 - inv_r2 / 7 - 13 * Z * inv_r2 / 7 + 13 * p2sq / 14 + inv_r_avg + sp.Rational(127, 105) * Z**2
    rows.append(("E_Ue^en delta coefficient (2187-2188), without ln alpha", S(ours["X_total"]), printed_X))
    rows.append(("  its 1/eps part", S(ours["X_total_pole"]), sp.Integer(0)))
    rows.append(("E_Ue^en p_1 pi Z delta p_1 (2192)", S(ours["Y_L"]), sp.Rational(13, 14)))
    rows.append(("VP:total delta coefficient (2288-2289), without ln alpha", S(ours["X_total"]), printed_X))
    w = max(len(r[0]) for r in rows)
    n_eq = 0
    print(f"  {'row (PYP21r line)':<{w}}  ours - printed   result")
    for name, o, p in rows:
        diff = sp.simplify(sp.expand(o - p))
        eq = diff == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(diff):<15}  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Not compared: the ln alpha term (-2 Z^2 ln alpha in line 2188, Z^2 ln alpha^-2 in line 2289), which the")
    print("assembly does not include, and E_sec^en's input (row 3 checks only that it is transcribed as printed).")
    print("So rows 4, 5 and 7 test our H_L^en (part 1's coefficient, part 2b's rewriting) and E_H (part 2a) in")
    print("combination with that printed input; they do not test the input itself.")


if __name__ == "__main__":
    main()
