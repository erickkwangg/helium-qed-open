#!/usr/bin/env python3
"""W5: compare stage D9 part 3 (d9_vp_qbasis.json) with PYP21's E_VP in the Q basis.

Run only after d9_vp_qbasis.json was pushed (commit 5b80c7d, before this script existed).

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex: E_VP^(7) (lines 389-396) and E_VP^sec (lines 402-403); the operators Q_k
are those of Table 4 (lines 754-826).

  python helium/w5/compare_d9c.py [--sources DIR] > helium/w5/compare_d9c_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("E_VP first line", 389, r"E_\textrm{VP}^{(7)} &=& \frac{1}{\pi}\bigg\{\frac{8}{15} E_0 E^{(4)}  + \bigg(-\frac{E_0}{105}"
                             r" + \frac{137}{1050}Z^2 - \frac{\pi^2}{54} Z^2 - \frac{1}{15} Q_7-\frac{1}{15}Z^2\,\ln\alpha^{-2}\bigg) Z\, Q_1"),
    ("Q3, Q4", 390, r"+\frac{1+13Z}{105}Z\, Q_3 - \frac{13}{210} Z\,Q_4"),
    ("Q6T .. Q12", 391, r"&&+ \frac{13}{63} Q_{6T} - \frac{4}{15} E^{(4)} Q_7  - \frac{4}{15} E_0 Z^2\, Q_{11}"
                        r" - \frac{8}{15} E_0 Z^2\, Q_{12}"),
    ("Q13 .. Q16", 392, r"+\frac{8}{15} E_0 Z\, Q_{13} + \frac{8}{15} Z^2 \, Q_{14} - \frac{8}{15} Z^3 \, Q_{15}+ \frac{4}{15}Z^2 \, Q_{16}"),
    ("Q17, Q21", 393, r"&& - \frac{4}{15}Z\,Q_{17}  - \frac{2}{15} Z^2\, Q_{21}"),
    ("Q22, Q24, Q28", 394, r"-\frac{2}{15} Z^2\, Q_{22} - \frac{4}{15} Z\, Q_{24} + \frac{2}{15} Z\, Q_{28}"),
    ("Q51, Q53, Q57", 395, r" - \frac{13}{210} Z\, Q_{51} - \frac{4}{15} E_0^2 Z\, Q_{53}+ \frac{Z^2}{15} Q_{57}"),
    ("E_VP^sec", 402, r"E_\textrm{VP}^{\rm sec} = -\frac{2}{15\pi}\,"),
    ("E_VP^sec, S_HR", 403, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle."),
    ("Table 4: Q6T", 759, r"$Q_{6T} $ & $4 \pi\,\vec{p}\,\delta^3(r)\,\vec{p} $"),
    ("Table 4: Q24", 777, r"$Q_{24}$ & $p_1^i\,(r^i r^j+\delta^{ij} r^2)/(r_1 r^3)\, p_2^j$"),
    ("Table 4: Q51", 818, r"$Q_{51} $ & $4 \pi\,\vec p_1\,\delta^3(r_1)\,\vec p_1 $"),
    ("Table 4 caption: p", 745, r"$\vec P = \vec{p}_1+\vec{p}_2$, $\vec p = \nicefrac12"),
]


def check_sources(src):
    text = (Path(src) / "pyp21" / "hea7lamb_v2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


Z, E0, alpha, Q7 = sp.symbols("Z E0 alpha Q7")
R = sp.Rational
# PYP21 lines 389-395, transcribed by hand: the coefficient of each Q_k (and of E0 E^(4), E^(4) Q7) inside (1/pi){...}
PRINTED = {
    "E0 E4": (R(8, 15), 389),
    "Q1": ((-E0 / 105 + R(137, 1050) * Z**2 - sp.pi**2 / 54 * Z**2 - Q7 / 15 - Z**2 / 15 * sp.log(alpha**-2)) * Z, 389),
    "Q3": ((1 + 13 * Z) / 105 * Z, 390),
    "Q4": (-R(13, 210) * Z, 390),
    "Q6T": (R(13, 63), 391),
    "E4 Q7": (-R(4, 15), 391),
    "Q11": (-R(4, 15) * E0 * Z**2, 391),
    "Q12": (-R(8, 15) * E0 * Z**2, 391),
    "Q13": (R(8, 15) * E0 * Z, 392),
    "Q14": (R(8, 15) * Z**2, 392),
    "Q15": (-R(8, 15) * Z**3, 392),
    "Q16": (R(4, 15) * Z**2, 392),
    "Q17": (-R(4, 15) * Z, 393),
    "Q21": (-R(2, 15) * Z**2, 393),
    "Q22": (-R(2, 15) * Z**2, 394),
    "Q24": (-R(4, 15) * Z, 394),
    "Q28": (R(2, 15) * Z, 394),
    "Q51": (-R(13, 210) * Z, 395),
    "Q53": (-R(4, 15) * E0**2 * Z, 395),
    "Q57": (Z**2 / 15, 395),
}
PRINTED_SHR = (R(-2, 15), 402)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21/hea7lamb_v2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d9_vp_qbasis.json").read_text())
    print("W5 stage D9 part 3: E_VP of the triplet states in PYP21's Q basis, ours against PYP21 (arXiv:2103.01037v2)")
    print("Ours: helium/w5/d9_vp_qbasis.json (pushed in 5b80c7d before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("Coefficients of (1/pi){...} in alpha^7 m; Q7 = <1/r>; E4 = E^(4).")
    print("")
    loc = {"Z": Z, "E0": E0, "alpha": alpha, "Q7": Q7}
    oc = {k: sp.sympify(v, locals=loc) for k, v in ours["coefficients"].items()}
    rows = [(f"{k} ({line})", oc.get(k, 0), p) for k, (p, line) in PRINTED.items()]
    rows.append(("E_VP^sec: S_HR prefactor times pi (402)", sp.sympify(ours["pref_SHR_times_pi"]), PRINTED_SHR[0]))
    rows.append(("operators of ours not printed", len(set(oc) - set(PRINTED)), 0))
    w = max(len(r[0]) for r in rows)
    print(f"  {'coefficient of (PYP21 line)':<{w}}  {'ours':<58}  {'printed':<58}  result")
    n_eq, differ = 0, []
    for name, o, p in rows:
        eq = sp.simplify(sp.expand_log(sp.sympify(o) - sp.sympify(p), force=True)) == 0
        n_eq += eq
        if not eq:
            differ.append((name, o, p))
        print(f"  {name:<{w}}  {str(o):<58}  {str(p):<58}  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    for name, o, p in differ:
        print(f"DIFFER: {name}: ours {o}, printed {p}, ratio printed/ours = {sp.nsimplify(sp.sympify(p) / sp.sympify(o))}")
    print("The Q6T row is the electron-electron term of stage D8 part 1 (VP3, claim P-185): ours (26/63) <p delta^3(r) p>")
    print("is half the printed (52/63); in this basis 13/126 against 13/63. Every other coefficient, the delta terms and")
    print("the ln alpha included, is now from our own derivation, except the Wichmann-Kroll constant (a hydrogenic input,")
    print("C8). This compares operator coefficients only; no energy is evaluated here.")


if __name__ == "__main__":
    main()
