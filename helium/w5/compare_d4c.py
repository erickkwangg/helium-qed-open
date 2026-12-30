#!/usr/bin/env python3
"""W5: stage D4 part 2 (E_L3^Lambda and the low-energy total H_L^Lambda) compared after its push with PYP21r.

Run after d4_l3.py and its output were pushed (d17afcf). PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex,
transcribed by hand (m = 1; lnL = ln Lambda_eps; our basis as in d4_l3.py: dEV = pi Z alpha delta^d(r_1)(E0 - V -
p_2^2/2), NN = [(Z alpha)^2/r_1^4]_eps, NF = [Z alpha r_1/r_1^3]_eps.[alpha r/r^3]_eps, pdp = p_1^i pi Z alpha
delta^d(r_1) p_1^i, each + (1<->2), times alpha/pi; electron-electron kernels times alpha^2, Y = [(P1-P2).q]^2/q^2;
pi alpha^3 q):
  the k^2 terms (lines 906-908): p_1^i [(3/2)(H0 - E0)^2 k^2 + p.k (H0 - E0) p.k + 2 (p.k)^2 (H0 - E0)] p_1^j
  prefactors (lines 917, 936-941, 991-996): (3e^2/2) int d^dk/((2pi)^d 2k^3) delta_perp <p X^2 p>;
      e^2/(d(d+2)) int d^dk/((2pi)^d 2k^3) <d p^i p^j X p^i p^j - p^2 X p^2>;
      e^2 int d^dk/((2pi)^d 2k^3) (d-1)/(d(d+2)) <[p^i p^2, [V, p^i]]>
  E_L3^A (lines 924-930): (alpha/pi){(5/6 + lnL/2) NN - (5/3 + lnL) NF + (1<->2)} + pi alpha^3 (-5/3 - lnL - 2 ln 2
      + 2 lnq) q
  E_L3^B (lines 965-985): (alpha/pi)<(2/225 + lnL/120)[p^2,[V,p^2]] + (3/25 + lnL/20)(p^i [p^j,[V,p^j]] p^i
      + p^2 [p^i,[V,p^i]])> + (1<->2) = (alpha/pi){(8/225 + lnL/30)(NN - NF) + (3/25 + lnL/20)(p_1 4 pi Z alpha delta
      p_1 + (E0 - V - p_2^2/2) 8 pi Z alpha delta) + (1<->2)} + alpha^2{-(32/225) Y - (24/25)(P1-P2)^2 - (48/25) P1.P2
      - (64/225)(P1.q)(P2.q)/q^2 + lnL(-(2/5)(P1-P2)^2 - (2/15) Y - (4/5) P1.P2 - (4/15)(P1.q)(P2.q)/q^2)}
  E_L3^C (lines 998-1009): (alpha/pi){(62/225 + (2/15) lnL)(4 pi Z alpha delta (E0 - V - p_2^2/2) + NN - NF) + (1<->2)}
      + alpha^2 (124/225 + (4/15) lnL)(-(P1-P2)^2 - q^2/2 - 2 P1.P1 - 2 Y - 4 (P1.q)(P2.q)/q^2)   [line 1007 prints
      "-2 P1.P1"; compared as printed and with the reading -2 P1.P2]
  E_L3^Lambda (lines 1017-1041) and H_L^Lambda (LEtot2, lines 1055-1074): the coefficients in the rows below.

  python helium/w5/compare_d4c.py [--sources DIR] > helium/w5/compare_d4c_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
LNL, LNQ, D = sp.Symbol("lnL"), sp.Symbol("lnq"), sp.Symbol("d")
P1P1, P2P2, P1P2, P1q, P2q, qq = sp.symbols("P1P1 P2P2 P1P2 P1q P2q qq")
LOC = {"lnq": LNQ, "d": D}

FRAGMENTS = [
    (906, r"&=& \delta_{k^2}\bigg[p_1^i\,\bigg(H_0-E_0-\vec p_1\cdot\vec k+\frac{k^2}{2}\bigg)^3\,p_1^j\bigg]"),
    (907, r"&=&p_1^i\bigg[\frac32(H_0-E_0)^2\,k^2+\vec p_1\cdot\vec k\,(H_0-E_0)\,\vec p_1\cdot\vec k"),
    (908, r"+2\,\big(\vec p_1\cdot\vec k\big)^2\,(H_0-E_0)\bigg]\,p_1^j\,."),
    (917, r"E_{L3}^A &=& \frac{3e^2}{2}\int_\Lambda^\infty \frac{d^dk}{(2\pi)^d2k^3}\,\delta_\perp^{ij}(k)"),
    (924, r"E_{L3}^A &=&\bigg\langle\phi\bigg|\frac{\alpha}{\pi}\bigg\{\bigg(\frac{5}{6}+\frac12\ln\Lambda_{\epsilon}\bigg)"),
    (926, r"-\bigg(\frac{5}{3}+\ln\Lambda_{\epsilon}\bigg)"),
    (930, r"+\pi\alpha^3\bigg(-\frac{5}{3}-\ln\Lambda_{\epsilon}-2\ln2+2\ln q\bigg)\,q\bigg|\phi\bigg\rangle\,."),
    (936, r"E_{L3}^B &=& e^2\int_\Lambda^\infty \frac{d^dk}{(2\pi)^d2k^5}\,\delta_\perp^{ij}(k)k^m k^n"),
    (939, r"&=&\frac{e^2}{d(d+2)}\int_\Lambda^\infty \frac{d^dk}{(2\pi)^d2k^3}"),
    (940, r"\,\bigg\langle\phi\bigg|d\,p_1^i p_1^j\,(H_0-E_0)\,p_1^i p_1^j"),
    (941, r"-p_1^2\,(H_0-E_0)\,p_1^2\bigg|\phi\bigg\rangle"),
    (965, r"&=& \frac{\alpha}{\pi}\,\bigg\langle\phi\bigg|\bigg(\frac{2}{225}+\frac{1}{120}\ln\Lambda_{\epsilon}\bigg)"),
    (967, r"+\bigg(\frac{3}{25}+\frac{1}{20}\ln\Lambda_{\epsilon}\bigg)"),
    (973, r"\bigg(\frac{8}{225}+\frac{1}{30}\ln\Lambda_{\epsilon}\bigg)\bigg(\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon-"),
    (977, r"\times\bigg(p_1^i\,4\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i"),
    (978, r"+\bigg(E_0-V-\frac{p_2^2}{2}\bigg)\,8\pi Z\alpha\,\delta^{d}(r_1) \bigg)"),
    (980, r"&&+\alpha^2\bigg\{-\frac{32}{225}\frac{\big[(\vec P_1-\vec P_2)\cdot\vec q\big]^2}{q^2}"),
    (981, r"-\frac{24}{25}(\vec P_1-\vec P_2)^2-\frac{48}{25}\vec P_1\cdot\vec P_2"),
    (982, r"-\frac{64}{225}\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}"),
    (983, r"&&+\ln\Lambda_{\epsilon}\bigg(-\frac25(\vec P_1-\vec P_2)^2"),
    (984, r"-\frac{2}{15}\frac{\big[(\vec P_1-\vec P_2)\cdot\vec q\big]^2}{q^2}"),
    (985, r"-\frac45 \vec P_1\cdot\vec P_2-\frac{4}{15}\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg)\bigg\}"),
    (991, r"E_{L3}^C &=& 2e^2\int_\Lambda^\infty \frac{d^dk}{(2\pi)^d2k^5}\,\delta_\perp^{ij}(k)k^m k^n"),
    (995, r"\frac{(d-1)}{d(d+2)}"),
    (996, r"\,\big[p_1^i p_1^2,\big[V,p_1^i\big]\big]\bigg|\phi\bigg\rangle"),
    (998, r"&=&\bigg\langle\phi\bigg|\frac{\alpha}{\pi}\bigg\{\bigg(\frac{62}{225}+\frac{2}{15}\ln\Lambda_{\epsilon}\bigg)"),
    (999, r"\bigg(4\pi Z\alpha\,\delta^{d}(r_1)\bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    (1004, r"+\alpha^2\bigg(\frac{124}{225}+\frac{4}{15}\ln\Lambda_{\epsilon}\bigg)"),
    (1005, r"\bigg(-\big(\vec P_1-\vec P_2\big)^2-\frac12 q^2"),
    (1007, r"-2\vec P_1\cdot\vec P_1"),
    (1008, r"-2\frac{\big[(\vec P_1-\vec P_2)\cdot\vec q\big]^2}{q^2}"),
    (1009, r"-4\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg)\bigg|\phi\bigg\rangle"),
    (1017, r"\bigg\{\frac{464}{225}\pi Z\alpha\,\delta^{d}(r_1)\bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    (1018, r"+\frac{103}{90}"),
    (1020, r"-\frac{103}{45}"),
    (1023, r"+\frac{3}{25}p_1^i\,4\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i"),
    (1025, r"\frac{14}{15}\pi Z\alpha\,\delta^{d}(r_1)\bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    (1026, r"&&+\frac{2}{3}"),
    (1027, r"\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon-\frac{4}{3}"),
    (1029, r"+\frac{1}{20}p_1^i\,4\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i"),
    (1032, r"&&+\alpha^2\bigg\{-\frac{68}{45}\big(\vec P_1-\vec P_2\big)^2-\frac{62}{225} q^2"),
    (1033, r"-\frac{136}{45}\vec P_1\cdot\vec P_2"),
    (1034, r"-\frac{112}{45}\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}"),
    (1036, r"-\frac{2}{3}\big(\vec P_1-\vec P_2\big)^2-\frac{2}{15} q^2 -\frac{4}{3}\vec P_1\cdot\vec P_2"),
    (1037, r"-\frac{4}{3}\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg)"),
    (1041, r"+\pi\alpha^3\bigg(-\frac{103}{45}-\frac43\ln\Lambda_{\epsilon}-\frac83\ln2+\frac83\ln q\bigg)\,q"),
    (1055, r"-\frac{161}{225}\bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    (1056, r"-\frac{11}{15}\ln\Lambda_\epsilon \bigg(E_0-V-\frac{p_2^2}{2}\bigg)\bigg]"),
    (1057, r"+\frac{53}{90}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon-\frac{53}{45}"),
    (1060, r"+\frac{341}{450}p_1^i\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i"),
    (1061, r"+\ln\Lambda_\epsilon\bigg(\frac{1}{3}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    (1062, r"-\frac{2}{3}\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    (1063, r"+\frac{11}{30}p_1^i\,\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i\bigg)"),
    (1065, r"+\pi\alpha^3\bigg\{-\frac{73}{45}-\frac43\ln\Lambda_{\epsilon}-\frac{8}{3}\ln2+\frac{8}{3}\ln q"),
    (1067, r"+\alpha^2\bigg\{-\frac{2}{5}\big(\vec P_1-\vec P_2\big)^2"),
    (1068, r"+\frac{188}{225} q^2"),
    (1069, r"+\frac{64}{45}\vec P_1\cdot\vec P_2"),
    (1071, r"-\frac{4}{15}\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}"),
    (1073, r"\frac{4}{3}\vec P_1\cdot\vec P_2+\frac{8}{15} q^2\bigg)"),
    (1074, r"+\sigma_1\cdot\sigma_2\bigg(\frac{7}{27}+\frac19\ln\Lambda_{\epsilon}\bigg)q^2\bigg\}\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [line for line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def kern_basis(k):
    """Basis kernels in Gram symbols."""
    return {"(P1-P2)^2": P1P1 + P2P2 - 2 * P1P2, "q^2": qq, "P1.P2": P1P2, "(P1.q)(P2.q)/q^2": P1q * P2q / qq,
            "Y": (P1q - P2q) ** 2 / qq, "P1.P1": P1P1, "s1s2 q^2": sp.Symbol("s1s2") * qq}[k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    print("W5 stage D4 part 2 compared with PYP21r (arXiv:2012.00503v2): E_L3^A, E_L3^B, E_L3^C, E_L3^Lambda, LEtot2")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d4_l3.json").read_text())
    assert ours["all_checks_pass"]
    rows, readings = [], []

    def same(a, b):
        return sp.simplify(sp.expand(sp.expand_log(sp.sympify(a) - sp.sympify(b), force=True))) == 0

    def row(name, printed, our, store=rows):
        ok = same(printed, our)
        store.append({"row": name, "printed": str(printed), "ours": str(our), "result": "equal" if ok else "DIFFERENT"})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {name}: printed {printed}; ours {our}")
        return ok

    s = lambda x: sp.sympify(x, locals=LOC)  # noqa: E731

    # prefactors: printed d-structure relative to J = e^2 int d^dk/((2pi)^d 2k^3)
    c = ours["coefficients_of_alpha/pi_I_eps"]
    J = 2 * D / (D - 1)
    print("prefactors (relative to J = e^2 int d^dk/((2pi)^d 2k^3); the angular average of delta_perp in A is (d-1)/d):")
    row("E_L3^A: (3/2)(d-1)/d", R(3, 2) * (D - 1) / D, s(c["A <p^a X^2 p^a>"]) / J)
    row("E_L3^B: d/(d(d+2)) for p^i p^j X p^i p^j", D / (D * (D + 2)), s(c["B S1"]) / J)
    row("E_L3^B: -1/(d(d+2)) for p^2 X p^2", -1 / (D * (D + 2)), s(c["B S2"]) / J)
    row("E_L3^C: (d-1)/(d(d+2)) for [p^i p^2,[V,p^i]]", (D - 1) / (D * (D + 2)), s(c["C W1 + W2"]) / J)

    # the k^2 terms: ours Pk Pk X + X Pk Pk; printed 2 (p.k)^2 X (expectation values; delta_perp symmetric, so the two
    # orderings give complex-conjugate matrix elements, equal for the real operators here)
    X, Pk = sp.symbols("X Pk", commutative=False)
    t = sp.Symbol("t")
    ours_k2 = sp.sympify(ours["k2_terms"], locals={"X": X, "Pk": Pk, "t": t})
    printed_k2 = R(3, 2) * t * X**2 + Pk * X * Pk + 2 * Pk**2 * X
    sym = lambda e: sp.expand(e).subs(X * Pk**2, Pk**2 * X)  # noqa: E731
    ok = sp.expand(sym(ours_k2) - printed_k2) == 0
    rows.append({"row": "k^2 terms, with X (p.k)^2 read as (p.k)^2 X inside <...> (expectation values)",
                 "printed": str(printed_k2), "ours": str(ours_k2), "result": "equal" if ok else "DIFFERENT"})
    print(f"  {'equal    ' if ok else 'DIFFERENT'} k^2 terms (X (p.k)^2 read as (p.k)^2 X): printed {printed_k2}; ours {ours_k2}")

    def part_rows(label, our, en_printed, ee_printed, q_printed):
        for k, v in en_printed.items():
            v = sp.expand(v)
            row(f"{label} {k}: finite", v.coeff(LNL, 0), s(our["en"][k]["finite"]))
            row(f"{label} {k}: lnL", v.coeff(LNL, 1), s(our["en"][k]["lnLambda_eps"]))
        for k, v in ee_printed.items():
            v = sp.expand(v)
            row(f"{label} alpha^2 {k}: finite", v.coeff(LNL, 0), s(our["ee"][k]["finite"]))
            row(f"{label} alpha^2 {k}: lnL", v.coeff(LNL, 1), s(our["ee"][k]["lnLambda_eps"]))
        if q_printed is not None:
            q_printed = sp.expand(q_printed)
            row(f"{label} pi alpha^3 q: finite (with ln 2, ln q)", q_printed.coeff(LNL, 0), s(our["pi alpha^3 q"]["finite"]))
            row(f"{label} pi alpha^3 q: lnL", q_printed.coeff(LNL, 1), s(our["pi alpha^3 q"]["lnLambda_eps"]))

    print("E_L3^A (lines 924-930):")
    part_rows("E_L3^A", ours["E_L3_A"], {"NN": R(5, 6) + LNL / 2, "NF": -(R(5, 3) + LNL)}, {},
              R(-5, 3) - LNL - 2 * sp.log(2) + 2 * LNQ)
    print("E_L3^B, first form (lines 965-971):")
    bf = ours["E_L3_B_first_form"]
    row("E_L3^B [p^2,[V,p^2]]: finite", R(2, 225), s(bf["[p1^2,[V,p1^2]]"]["finite"]))
    row("E_L3^B [p^2,[V,p^2]]: lnL", R(1, 120), s(bf["[p1^2,[V,p1^2]]"]["lnLambda_eps"]))
    kk = "p1^i [p1^j,[V,p1^j]] p1^i and p1^2 [p1^i,[V,p1^i]]"
    row("E_L3^B p^i[p^j,[V,p^j]]p^i and p^2[p^i,[V,p^i]]: finite", R(3, 25), s(bf[kk]["finite"]))
    row("E_L3^B p^i[p^j,[V,p^j]]p^i and p^2[p^i,[V,p^i]]: lnL", R(1, 20), s(bf[kk]["lnLambda_eps"]))
    print("E_L3^B, second form (lines 972-985), before the identity for Y:")
    cb = R(3, 25) + LNL / 20
    part_rows("E_L3^B", ours["E_L3_B"],
              {"NN": R(8, 225) + LNL / 30, "NF": -(R(8, 225) + LNL / 30), "pdp": 4 * cb, "dEV": 8 * cb},
              {"Y": R(-32, 225) - R(2, 15) * LNL, "(P1-P2)^2": R(-24, 25) - R(2, 5) * LNL,
               "P1.P2": R(-48, 25) - R(4, 5) * LNL, "(P1.q)(P2.q)/q^2": R(-64, 225) - R(4, 15) * LNL, "q^2": 0}, None)
    print("E_L3^C (lines 998-1009), before the identity for Y:")
    cc = R(62, 225) + R(2, 15) * LNL
    part_rows("E_L3^C", ours["E_L3_C"], {"dEV": 4 * cc, "NN": cc, "NF": -cc, "pdp": 0}, {}, None)
    cC = R(124, 225) + R(4, 15) * LNL
    ourC = sum(s(ours["E_L3_C"]["ee"][k]["finite"]) * kern_basis(k) for k in ours["E_L3_C"]["ee"]) + LNL * sum(
        s(ours["E_L3_C"]["ee"][k]["lnLambda_eps"]) * kern_basis(k) for k in ours["E_L3_C"]["ee"])
    bracket = lambda pp: (-kern_basis("(P1-P2)^2") - qq / 2 - 2 * pp - 2 * kern_basis("Y")  # noqa: E731
                          - 4 * kern_basis("(P1.q)(P2.q)/q^2"))
    for pp, label in ((P1P1, "as printed, -2 P1.P1 (line 1007)"), (P1P2, "with the reading -2 P1.P2")):
        pr = sp.expand(cC * bracket(pp))
        store = readings if pp == P1P1 else rows
        row(f"E_L3^C alpha^2 kernel {label}: finite", pr.coeff(LNL, 0), sp.expand(ourC).coeff(LNL, 0), store)
        row(f"E_L3^C alpha^2 kernel {label}: lnL", pr.coeff(LNL, 1), sp.expand(ourC).coeff(LNL, 1), store)
    print("E_L3^Lambda (lines 1017-1041):")
    part_rows("E_L3", ours["E_L3"],
              {"dEV": R(464, 225) + R(14, 15) * LNL, "NN": R(103, 90) + R(2, 3) * LNL,
               "NF": -R(103, 45) - R(4, 3) * LNL, "pdp": 4 * (R(3, 25) + LNL / 20)},
              {"(P1-P2)^2": R(-68, 45) - R(2, 3) * LNL, "q^2": R(-62, 225) - R(2, 15) * LNL,
               "P1.P2": R(-136, 45) - R(4, 3) * LNL, "(P1.q)(P2.q)/q^2": R(-112, 45) - R(4, 3) * LNL},
              R(-103, 45) - R(4, 3) * LNL - R(8, 3) * sp.log(2) + R(8, 3) * LNQ)
    print("H_L^Lambda, LEtot2 (lines 1055-1074):")
    part_rows("H_L", ours["H_L"],
              {"dEV": R(-161, 225) - R(11, 15) * LNL, "NN": R(53, 90) + LNL / 3, "NF": -R(53, 45) - R(2, 3) * LNL,
               "pdp": R(341, 450) + R(11, 30) * LNL},
              {"(P1-P2)^2": R(-2, 5), "q^2": R(188, 225) + R(8, 15) * LNL, "P1.P2": R(64, 45) + R(4, 3) * LNL,
               "(P1.q)(P2.q)/q^2": R(-4, 15), "s1s2 q^2": R(7, 27) + LNL / 9},
              R(-73, 45) - R(4, 3) * LNL - R(8, 3) * sp.log(2) + R(8, 3) * LNQ)

    # the paper's own arithmetic: printed A + B + C (C's kernel with each reading of line 1007), with the printed
    # identity 2ph:to:3ph (alpha^2 c Y -> (alpha/pi)(c/4)(NF + (1<->2)) + pi alpha^3 (c/2)(1 + eps(2 ln 2 - 2 lnq)) q,
    # i.e. through eps^0 with the pole of lnL: c = c0 + c1 lnL gives c/2 q plus c1 (ln 2 - lnq) q from lnL's 1/eps)
    print("the paper's own sum of its printed A, B, C (with its identity) against its printed E_L3^Lambda:")
    for pp, label in ((P1P1, "line 1007 as printed"), (P1P2, "line 1007 read as -2 P1.P2")):
        kern = sp.expand(cC * bracket(pp) + (R(-32, 225) - R(2, 15) * LNL) * kern_basis("Y")
                         + (R(-24, 25) - R(2, 5) * LNL) * kern_basis("(P1-P2)^2")
                         + (R(-48, 25) - R(4, 5) * LNL) * P1P2
                         + (R(-64, 225) - R(4, 15) * LNL) * kern_basis("(P1.q)(P2.q)/q^2"))
        cY = sp.expand(sp.expand(kern * qq).coeff(P1q, 2))      # coefficient of Y (P1q^2/qq appears only in Y)
        rest = sp.expand(kern - cY * kern_basis("Y"))
        target = sp.expand((R(-68, 45) - R(2, 3) * LNL) * kern_basis("(P1-P2)^2") + (R(-62, 225) - R(2, 15) * LNL) * qq
                           + (R(-136, 45) - R(4, 3) * LNL) * P1P2
                           + (R(-112, 45) - R(4, 3) * LNL) * kern_basis("(P1.q)(P2.q)/q^2"))
        nf = sp.expand(-(R(5, 3) + LNL) - (R(8, 225) + LNL / 30) - cc + cY / 4)
        # the q term: A's plus c_Y/2 times (1 + eps(2 ln 2 - 2 lnq)) with lnL's 1/eps: c1 lnL eps -> c1 (2 ln 2 - 2 lnq)/1
        c0, c1 = cY.coeff(LNL, 0), cY.coeff(LNL, 1)
        qsum = sp.expand(R(-5, 3) - LNL - 2 * sp.log(2) + 2 * LNQ + c0 / 2 + c1 * LNL / 2
                         + (c1 / 2) * (2 * sp.log(2) - 2 * LNQ))
        ok = (sp.expand(rest - target) == 0 and sp.expand(nf - (-R(103, 45) - R(4, 3) * LNL)) == 0
              and sp.expand(qsum - (R(-103, 45) - R(4, 3) * LNL - R(8, 3) * sp.log(2) + R(8, 3) * LNQ)) == 0)
        store = readings if pp == P1P1 else rows
        store.append({"row": f"PYP21r's printed A + B + C = its printed E_L3^Lambda ({label})", "printed": "",
                      "ours": "", "result": "equal" if ok else "DIFFERENT"})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} printed A + B + C = printed E_L3^Lambda ({label})")
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    print(f"line 1007 as printed: {sum(r['result'] == 'equal' for r in readings)} of {len(readings)} rows equal "
          "(its -2 P1.P1 is not symmetric under 1<->2; with -2 P1.P2 the rows above are equal)")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows), "line_1007_as_printed": readings,
           "source_check_missing": bad, "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "ours": "d4_l3.json (pushed in d17afcf before this script was run)"}
    (HERE / "compare_d4c.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
