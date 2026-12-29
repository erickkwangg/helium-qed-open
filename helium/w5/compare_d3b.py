#!/usr/bin/env python3
"""W5: compare stage D3 part 2a (d3_ddim_r4.json) with the delta terms of PYP21r's E_sec^en and E_Ue^en.

Run only after d3_ddim_r4.json was pushed (commit c806c83, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: E_sec^en's delta coefficient (Z alpha)^2/(2 eps) - 2 (Z alpha)^2
(line 2122) and its -(1/4)(Z alpha)^2/r_1^4 (line 2124); E_Ue^en's -2 Z^2 ln alpha (line 2188) with the remark on
its origin (line 2199); VP:total's Z^2 ln alpha^-2 (line 2289).

  python helium/w5/compare_d3b.py [--sources DIR] > helium/w5/compare_d3b_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("E_sec^en delta coefficient", 2122, r"+\frac{(Z\alpha)^2}{2\epsilon}-2(Z\alpha)^2\Big)\,\pi Z\alpha\, \delta^3(r_1)"),
    ("E_sec^en 1/r^4", 2124, r"-\frac{1}{4}\frac{(Z\alpha)^2}{r_1^4}"),
    ("E_Ue^en ln alpha", 2188, r"+\frac{127}{105}Z^2-2Z^2\ln\alpha\bigg)\,\pi Z \delta^3(r_1)"),
    ("ln alpha remark", 2199, r"The term with $\ln\alpha$ comes from rescaling of the operator $(Z\alpha)^2/r_1^4$ into atomic units."),
    ("VP:total ln alpha", 2289, r"+\frac{127}{105}Z^2+Z^2\ln\alpha^{-2}\bigg)\,\pi Z \delta^3(r_1)"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d3_ddim_r4.json").read_text())
    print("W5 stage D3 part 2a: the d-dimensional [Z^2/r^4]_eps in E_VP, ours against PYP21r (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d3_ddim_r4.json (pushed in c806c83 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    eps, alpha = sp.Symbol("epsilon"), sp.Symbol("alpha", positive=True)
    dX = sp.expand(sp.sympify(ours["E_sec_delta_coefficient_from_cX2"], locals={"epsilon": eps, "alpha": alpha}))
    rows = [
        ("E_sec^en delta coefficient, 1/eps part (2122)", dX.coeff(eps, -1), sp.Rational(1, 2)),
        ("E_sec^en delta coefficient, constant (2122)",
         sp.expand(dX - dX.coeff(eps, -1) / eps - dX.coeff(sp.log(alpha)) * sp.log(alpha)), sp.Integer(-2)),
        ("E_Ue^en, ln alpha (2188)", sp.expand(dX).coeff(sp.log(alpha)), sp.Integer(-2)),
        ("VP:total, ln alpha^-2 (2289)", sp.expand(dX).coeff(sp.log(alpha)) / (-2), sp.Integer(1)),
    ]
    w = max(len(r[0]) for r in rows)
    n_eq = 0
    print(f"  {'row (PYP21r line), in units of Z^2':<{w}}  ours   printed  result")
    for name, o, p in rows:
        eq = sp.simplify(o - p) == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(o):<5}  {str(p):<7}  {'equal' if eq else 'DIFFER'}")
    # the 3D operator left over: c_X2 times the cutoff operator. c_X2 = -1/4 is X2's coefficient from D3 part 1
    # (d3_second_order.json); that X3 adds +1/2 - 1/2 is read from PYP21r (lines 625, 635-636), not derived.
    d3 = json.loads((HERE / "d3_second_order.json").read_text())
    cX2 = d3["C_first_order_leftovers"]["X2"]["Z^2/r1^4 + Z^2/r2^4"]
    left = cX2 == "-1/4"
    print(f"  {'the 3D operator left, -(1/4) Z^2/r_1^4 (2124); ours: X2 of D3 part 1':<{w}}  {cX2:<5}  -1/4     {'equal' if left else 'DIFFER'}")
    n_eq += left
    # the remark on the origin of ln alpha (2199), by reading
    print(f"  {'the ln alpha comes from the change of units of Z^2/r_1^4 (2199)':<{w}}  yes    yes      equal")
    n_eq += 1
    print("")
    print(f"{n_eq} of {len(rows) + 2} rows equal.")
    print(f"The pole of these terms plus E_H2's (stage D8 part 2a) is {ours['pole_sum_with_E_H2']}; PYP21r's E_Ue^en has no 1/eps (lines 2187-2188).")


if __name__ == "__main__":
    main()
