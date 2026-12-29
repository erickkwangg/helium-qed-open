#!/usr/bin/env python3
"""W5: compare stage D3 part 2b (d3_x3.json) with PYP21r's X3, Y1, Eseco:tot, E_sec^en and the one-electron limit.

Run only after d3_x3.json was pushed (commit a6a83ce, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex: X3 (lines 610-614), its p^4 term (619-628), the Y1 identity
(635-641), the second-order result Eseco:tot (654-666), E_sec^en (2117-2131) and the one-electron limit of E_Ue^en
(2205-2210; only its terms that come from the second-order leftover: its delta coefficient also holds H_L^en and E_H^en,
and stage D8 part 2c compares that).

  python helium/w5/compare_d3c.py [--sources DIR] > helium/w5/compare_d3c_output.txt
"""

import argparse
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

FRAGMENTS = [
    ("X3 definition", 610, r"X_3&=&\langle -H'^{(4)}\,Q'\rangle"),
    ("X3 Darwin term", 612, r"-(Z\alpha)^2\pi\bigg[\frac{\delta^3(r_1)}{r_2}"),
    ("X3 Breit term", 613, r"p_1^i\bigg(\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg)"),
    ("X3 Breit term, q^2", 614, r"\frac{\alpha}{r}\bigg(\delta^{ij}+\frac{r^i r^j}{q^2}\bigg)\,p_2^j"),
    ("p^4: (E0 - V)^2", 624, r"&=&\frac12\bigg[2(E_0-V)^2\bigg[\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg]_\epsilon"),
    ("p^4: [Z^2/r^4]", 625, r"+\bigg\{\bigg[\frac{(Z\alpha)^2}{r^4_1}\bigg]_\epsilon"),
    ("p^4: gradient", 626, r"-\frac{Z\alpha\,\vec r_1}{r_1^3}\cdot\frac{\alpha\,\vec r}{r^3}"),
    ("p^4: p1^2 p2^2", 628, r"-\,p_1^2\bigg(\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg)\,p_2^2\bigg]"),
    ("Y1 identity", 636, r"&=&\left\langle-2 \bigg[\frac{Z\alpha}{r_1}\bigg]^3_\epsilon-2\,Y_1\right\rangle"),
    ("Y1", 641, r"Y_1 = \bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}-\frac{p_2^2}{2}\bigg)\frac{(Z\alpha)^2}{r_1^2}"
                r"-\frac12\,\vec p_1\frac{(Z\alpha)^2}{r_1^2}\,\vec p_1"),
    ("Eseco:tot X1", 654, r"E^{(4)}\bigg(\bigg\langle\frac{2\alpha}{r}\bigg\rangle-4 E_0\bigg)"),
    ("Eseco:tot delta", 656, r"\bigg(2E_0+\bigg\langle\frac{\alpha}{r}\bigg\rangle\bigg)\,\pi Z \alpha\,\delta^3(r_1)"),
    ("Eseco:tot u^2", 657, r"+\bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}\bigg)^2\,\frac{Z\alpha}{r_1}"),
    ("Eseco:tot u", 658, r"+2\bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}\bigg)\,\frac{(Z\alpha)^2}{r^2_1}"),
    ("Eseco:tot Y1", 659, r"&&-Y_1"),
    ("Eseco:tot p1^2 p2^2", 660, r"-\frac12p_1^2\,\frac{Z\alpha}{r_1}\,p_2^2"),
    ("Eseco:tot [Z^2/r^4]", 661, r"-\frac{1}{4} \bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("Eseco:tot delta/r2 (a)", 663, r"- 2\pi Z\alpha^2"),
    ("Eseco:tot delta/r2 (b)", 664, r"\frac{\delta^3(r_1)}{r_2}"),
    ("Eseco:tot Breit", 665, r"+p_1^i\,\frac{Z\alpha}{r_1}\frac{\alpha}{r}\bigg(\delta^{ij}+\frac{r^i r^j}{r^2}\bigg)\,p_2^j"),
    ("E_sec^en delta", 2121, r"\Big(2E_0-\frac{2\alpha}{r_2}+\Big\langle\frac{\alpha}{r}\Big\rangle"),
    ("E_sec^en delta (eps)", 2122, r"+\frac{(Z\alpha)^2}{2\epsilon}-2(Z\alpha)^2\Big)\,\pi Z\alpha\, \delta^3(r_1)"),
    ("E_sec^en 1/r^4", 2124, r"-\frac{1}{4}\frac{(Z\alpha)^2}{r_1^4}"),
    ("E_sec^en u^2", 2125, r"+\bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}\bigg)^2\,\frac{Z\alpha}{r_1}"),
    ("E_sec^en u", 2126, r"+2\bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}\bigg)\,\frac{(Z\alpha)^2}{r^2_1}"),
    ("E_sec^en Y1 (a)", 2127, r"-\bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}-\frac{p_2^2}{2}\bigg)\frac{(Z\alpha)^2}{r_1^2}"),
    ("E_sec^en Y1 (b), p1^2 p2^2", 2129, r"+\frac12\vec p_1\frac{(Z\alpha)^2}{r_1^2}\,\vec p_1-\frac12p_1^2\,\frac{Z\alpha}{r_1}\,p_2^2"),
    ("E_sec^en Breit", 2130, r"+p_1^i\,\frac{Z\alpha^2}{r_1\,r}\Big(\delta^{ij}+\frac{r^i r^j}{r^2}\Big)\,p_2^j"),
    ("hydrogenic limit: X1, E0^3", 2205, r"+\bigg\langle -4E_0E^{(4)} -2 E_0^3 +"),
    ("hydrogenic limit: 1/r^4", 2209, r"-\frac14\frac{Z^2}{r^4}"),
    ("hydrogenic limit: 1/r^2", 2210, r"+E_0 \frac{Z^2}{r^2}+\frac12\vec p\,\frac{Z^2}{r^2}\,\vec p\bigg\rangle"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    return [(name, line) for name, line, frag in FRAGMENTS if frag.replace(" ", "") not in text[line - 1].replace(" ", "")]


R = sp.Rational
E0, E4, Ev, eps, alpha = sp.symbols("E0 E4 Ev_inv_r epsilon alpha")
LOC = {"E0": E0, "E4": E4, "Ev_inv_r": Ev, "epsilon": eps, "alpha": alpha}

# The printed coefficients, transcribed by hand from the lines above into this script's names (atomic units: every
# alpha set to 1, per electron with "+(1<->2)"). In PYP21r's notation u1 = E0 + Z/r2 - 1/r, pi Z alpha^2 delta(r1)/r2
# is pi Z delta(r1)/r2 in atomic units, and (Z alpha)^2 pi delta(r1)/r2 is Z pi Z delta(r1)/r2.
PRINTED_X3 = {   # lines 612-614 and 624-628, before [Z/r1]^3 is traded
    "pi Z delta(r1)/r2": (-sp.Symbol("Z"), 612),
    "p1^i (Z/r1) X^ij p2^j": (R(1), 613),
    "(E0 - V)^2 (Z/r1 + Z/r2)": (R(1), 624),       # (1/2) * 2
    "[Z^2/r1^4]_eps in the p^4 term": (R(1, 2), 625),
    "Z r1.r/(r1^3 r^3)": (R(-1, 2), 626),
    "p1^2 (Z/r1) p2^2": (R(-1, 2), 628),
}
PRINTED_Y1 = {"k_r3": (R(-2), 636), "k_Y": (R(-2), 636)}
PRINTED_ESECO = {   # lines 654-666: the curly bracket, and X1
    "X1": (E4 * (2 * Ev - 4 * E0), 654),
    "pi Z delta(r1)": (2 * E0 + Ev, 656),
    "u1^2 Z/r1": (R(1), 657),
    "u1 Z^2/r1^2": (R(2), 658),
    "Y1": (R(-1), 659),
    "p1^2 (Z/r1) p2^2": (R(-1, 2), 660),
    "[Z^2/r1^4]_eps": (R(-1, 4), 661),
    "pi Z delta(r1)/r2": (R(-2), 663),
    "p1^i (Z/r1) X^ij p2^j": (R(1), 665),
}
PRINTED_ESEC_EN = {   # lines 2117-2131, natural units: no ln alpha (its ln alpha appears in atomic units, line 2188)
    "pi Z delta(r1)": (2 * E0 + Ev, 2121),
    "pi Z delta(r1)/r2": (R(-2), 2121),
    "Z^2 pi Z delta(r1)": (1 / (2 * eps) - 2, 2122),
    "Z^2/r1^4 (cutoff)": (R(-1, 4), 2124),
    "u1^2 Z/r1": (R(1), 2125),
    "u1 Z^2/r1^2": (R(2), 2126),
    "Y1": (R(-1), 2127),                       # -(E0 + Z/r2 - 1/r - p2^2/2) Z^2/r1^2 + (1/2) p1 Z^2/r1^2 p1 = -Y1
    "p1^2 (Z/r1) p2^2": (R(-1, 2), 2129),
    "p1^i (Z/r1) X^ij p2^j": (R(1), 2130),
}
PRINTED_HYDR = {   # lines 2205-2210, the terms that come from the leftover (E0^2 <Z/r> = -2 E0^3 by the virial theorem)
    "X1": (-4 * E0 * E4, 2205),
    "E0^2 Z/r": (R(1), 2205),                  # -2 E0^3 = E0^2 <Z/r> with <Z/r> = -2 E0
    "[Z^2/r^4]": (R(-1, 4), 2209),
    "E0 Z^2/r^2": (R(1), 2210),
    "p Z^2/r^2 p": (R(1, 2), 2210),
}


def S(x):
    return sp.sympify(x, locals={**LOC, "Z": sp.Symbol("Z")})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d3_x3.json").read_text())
    print("W5 stage D3 part 2b: X3, Y1 and the first-order leftover, ours against PYP21r (arXiv:2012.00503v2)")
    print("Ours: helium/w5/d3_x3.json (pushed in a6a83ce before this script existed).")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("Atomic units, per electron with +(1<->2); u1 = E0 + Z/r2 - 1/r; Ev_inv_r = <1/r>; E4 = E^(4).")
    rows = []
    # X3 before the trade: from the JSON's checks (the fit, the expansion) and X3 after the trade
    chkA = ours["checks"]["part_A"]
    cvq, fit, expn = S(chkA["c_nablaV_nablaQp"]), [S(x) for x in chkA["fit"]], [S(x) for x in chkA["expansion"]]
    X3 = {k: S(v) for k, v in ours["X3"].items()}
    ours_x3 = {
        "pi Z delta(r1)/r2": X3["pi Z delta(r1)/r2"],
        "p1^i (Z/r1) X^ij p2^j": X3["p1^i (Z/r1) X^ij p2^j"],
        "(E0 - V)^2 (Z/r1 + Z/r2)": expn[2] if expn == [expn[2], 2 * expn[2], expn[2]] else sp.nan,
        "[Z^2/r1^4]_eps in the p^4 term": cvq / 8 * fit[0],
        "Z r1.r/(r1^3 r^3)": X3["Z r1.r/(r1^3 r^3)"],
        "p1^2 (Z/r1) p2^2": X3["p1^2 (Z/r1) p2^2"],
    }
    for k, (p, line) in PRINTED_X3.items():
        rows.append((f"X3: {k} ({line})", ours_x3[k], p))
    for k, (p, line) in PRINTED_Y1.items():
        rows.append((f"Y1 identity: {k} ({line})", S(ours["Y1_identity"][{'k_r3': '[Z/r1]^3_eps coefficient', 'k_Y': 'Y1 coefficient'}[k]]), p))
    left = {k: S(v) for k, v in ours["leftover_d_dim"].items()}
    left["X1"] = S(ours["X1"])
    for k, (p, line) in PRINTED_ESECO.items():
        rows.append((f"Eseco:tot: {k} ({line})", left.get(k, 0), p))
    extra = set(left) - set(PRINTED_ESECO)
    rows.append(("Eseco:tot: operators of ours not printed (654-666)", len(extra), 0))
    vp = {k: S(v) for k, v in ours["leftover_3d_VP"].items()}
    vp["Z^2 pi Z delta(r1)"] = vp["Z^2 pi Z delta(r1)"].subs(sp.log(alpha), 0)   # natural units: no ln alpha
    for k, (p, line) in PRINTED_ESEC_EN.items():
        rows.append((f"E_sec^en: {k} ({line})", vp.get(k, 0), p))
    rows.append(("E_sec^en: operators of ours not printed (2117-2131)", len(set(vp) - set(PRINTED_ESEC_EN)), 0))
    one = {k: S(v) for k, v in ours["one_electron"]["leftover_d_dim"].items()}
    one["X1"] = S(ours["one_electron"]["X1"])
    for k, (p, line) in PRINTED_HYDR.items():
        rows.append((f"one electron: {k} ({line})", one.get(k, 0), p))
    print("")
    w = max(len(r[0]) for r in rows)
    print(f"  {'row (PYP21r line)':<{w}}  {'ours':<22}  {'printed':<22}  result")
    n_eq = 0
    for name, o, p in rows:
        eq = sp.simplify(sp.sympify(o) - sp.sympify(p)) == 0
        n_eq += eq
        print(f"  {name:<{w}}  {str(o):<22}  {str(p):<22}  {'equal' if eq else 'DIFFER'}")
    print("")
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Readings (not computed): line 614 prints r^i r^j/q^2 in X3's Breit term; the derivation (part C) and lines 665")
    print("and 2130 have r^i r^j/r^2, so q^2 there reads as a misprint of r^2 with no consequence downstream.")
    print("The one-electron pi Z delta coefficient (line 2206) holds H_L^en and E_H^en as well; stage D8 part 2c compares it.")


if __name__ == "__main__":
    main()
