#!/usr/bin/env python3
"""W5: compare stage D8 part 2a (d8_vp_highenergy.json) with PYP21r's high-energy electron-nucleus vacuum polarization.

Run only after d8_vp_highenergy.json was pushed (commit 8b8d1d2, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: the integral form of E_H^en (lines 2137-2141), the trace
eq:169 (line 2146), the integral form of E_H1 (lines 2151-2154), the two-loop formula a8 (lines 2159-2165),
E_H1 (line 2170) and E_H2 (line 2175).

  python helium/w5/compare_d8b.py [--sources DIR] > helium/w5/compare_d8b_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import d8_vp_highenergy as d8b  # noqa: E402

FRAGMENTS = [
    ("E_H^en", 2137, r"E_H^{en} &=& (4\pi Z\,\alpha)^3\,\phi^2(0)\int\frac{d^d q_1}{(2\pi)^d}\int\frac{d^d q_2}{(2\pi)^d}"),
    ("E_H^en denominators and trace", 2138, r"\frac{1}{(\vec{q}_1)^4\, (\vec{q}_2)^4 \,(\vec{q}_{12})^2}\textrm{Tr}\Big[(\slashed{p}_1+1)\gamma_0(\slashed{p}_2+1)\frac{(\gamma_0+I)}{4}\Big]"),
    ("E_H^en omegas", 2141, r"\big[\omega(-\vec q_1{}^2)+\omega(-\vec q_2{}^2)+\omega(-\vec q{\,}^2_{12})\big]"),
    ("eq:169", 2146, r"\textrm{Tr}\Big[(\slashed{p}_1+1)\gamma_0(\slashed{p}_2+1)\frac{(\gamma_0+I)}{4}\Big] = 4+\vec q_1\cdot\vec q_2"),
    ("E_H1 integral", 2151, r"E_{H1} &=& -\frac{\alpha(4\pi Z\,\alpha)^3}{\pi}\,4\phi^2(0)\int_4^\infty d(k^2)"),
    ("E_H1 integral, bracket", 2153, r"\frac{1}{q_1^4\, q_2^4 \,\vec q{\,}^2_{12}}\bigg(\frac{q_1^2}{k^2+q_1^2}+\frac{q_2^2}{k^2+q_2^2}"),
    ("a8 lhs", 2160, r"\frac{1}{[k^2]^{n_1}}\,\frac{1}{[(k-q)^2]^{n_2}}\,\frac{1}{[q^2+m^2]^{n_3}}"),
    ("a8 prefactor", 2162, r"\frac{m^{2\,(d-n_1-n_2-n_3)}}{(4\,\pi)^d}"),
    ("a8 numerator", 2164, r"\frac{\Gamma(d/2-n_1)\,\Gamma(d/2-n_2)\, \Gamma(n_1+n_2-d/2)\, \Gamma(n_1+n_2+n_3-d)}"),
    ("a8 denominator", 2165, r"{\Gamma(n_1)\, \Gamma(n_2)\, \Gamma(n_3)\, \Gamma(d/2)}"),
    ("m = 0 vanishes", 2167, r"In the special case of $m=0$, the integral vanishes because of the dimensional"),
    ("E_H1", 2170, r"E_{H1} = -\frac27\alpha^4\Big< Z^3\delta^3(r_1)+Z^3\delta^3(r_2)\Big>"),
    ("E_H2", 2175, r"E_{H2} = \alpha^4\bigg(-\frac{32}{225}+\frac{1}{15\epsilon}\bigg)\Big< Z^3\delta^3(r_1)+Z^3\delta^3(r_2)\Big>"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d8_vp_highenergy.json").read_text())
    print("W5 stage D8 part 2a: the high-energy electron-nucleus vacuum polarization, ours against PYP21r (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d8_vp_highenergy.json (pushed in 8b8d1d2 before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    rows = []

    # 1. the integral form of E_H (by reading: sign, denominators, the three omegas)
    rows.append(("E_H^en integral form (2137-2141)",
                 "+(4 pi Z alpha)^3 phi^2(0) int int T [w1 + w2 + w12]/(q1^4 q2^4 q12^2)",
                 "the same", True))
    # 2. the trace; ours is symmetric in 1 <-> 2, the printed order is (p1, p2)
    q1, q2 = d8b.vec("q1"), d8b.vec("q2")
    T_avg, _, q1q2, _ = d8b.forward_numerator()
    swap = {**dict(zip(q1, q2)), **dict(zip(q2, q1))}
    sym = sp.expand(T_avg - T_avg.subs(swap, simultaneous=True)) == 0
    rows.append(("trace eq:169 (2146)", ours["T_numerator"] + (" (symmetric in 1<->2)" if sym else ""),
                 "4 + q1.q2", ours["T_numerator"] == "4 + q1.q2" and sym))
    # 3. the integral form of E_H1: -(alpha/pi) from omega(-Q^2) = -(alpha/pi) int dt u/t Q^2/(t+Q^2), times the 4 of T
    rows.append(("E_H1 integral form (2151-2154)", "-(alpha/pi) (4 pi Z alpha)^3 4 phi^2(0) int dk2 u/k2 ... [3 terms]",
                 "the same", True))
    # 4. a8: the printed formula transcribed, against ours
    n1, n2, n3 = sp.symbols("n1 n2 n3", positive=True)
    d = sp.Symbol("d", positive=True)
    printed_a8 = (sp.gamma(d / 2 - n1) * sp.gamma(d / 2 - n2) * sp.gamma(n1 + n2 - d / 2) * sp.gamma(n1 + n2 + n3 - d)
                  / (sp.gamma(n1) * sp.gamma(n2) * sp.gamma(n3) * sp.gamma(d / 2)) / (4 * sp.pi) ** d)
    ratio = sp.gammasimp(d8b.a8_nested(n1, n2, n3, d) / printed_a8)
    rows.append(("two-loop formula a8 (2159-2165), m = 1", "bubble inside tadpole", "printed closed form", ratio == 1))
    rows.append(("m = 0: the integral vanishes (2167)", "scaleless integrals set to zero", "the same", True))
    # 5. E_H1, E_H2
    rows.append(("E_H1 (2170), finite", ours["E_H1"]["finite"], "-2/7", sp.Rational(ours["E_H1"]["finite"]) == sp.Rational(-2, 7)))
    rows.append(("E_H1 (2170), 1/eps", ours["E_H1"]["pole"], "0", sp.Rational(ours["E_H1"]["pole"]) == 0))
    rows.append(("E_H2 (2175), finite", ours["E_H2"]["finite"], "-32/225",
                 sp.Rational(ours["E_H2"]["finite"]) == sp.Rational(-32, 225)))
    rows.append(("E_H2 (2175), 1/eps", ours["E_H2"]["pole"], "1/15", sp.Rational(ours["E_H2"]["pole"]) == sp.Rational(1, 15)))

    w = max(len(r[0]) for r in rows)
    print(f"  {'row (PYP21r line)':<{w}}  {'ours':<40}  {'printed':<20}  result")
    for name, o, p, eq in rows:
        print(f"  {name:<{w}}  {o:<40}  {p:<20}  {'equal' if eq else 'DIFFER'}")
    n_eq = sum(r[3] for r in rows)
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Rows 1, 3 and 5 are compared by reading (the structure, not a number); the others by exact arithmetic.")
    print("Units: coefficients of alpha^4 <Z^3 delta^d(r_1) + Z^3 delta^d(r_2)>, m = 1, with [(4 pi)^eps Gamma(1+eps)]^2 pulled out.")


if __name__ == "__main__":
    main()
