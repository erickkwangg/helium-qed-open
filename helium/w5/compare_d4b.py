#!/usr/bin/env python3
"""W5: stage D4 part 1b (E_L2^C, the identity 2ph:to:3ph and H_L2) compared after its push with PYP21r.

Run after d4_l2c.py and its output were pushed. This script was first written while d4_l2c.py was running, before its
output existed (NOTES 23e); it was run only after that output was pushed.

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand (m = 1; lnL = ln Lambda_eps; F =
[alpha r/r^3]_eps, N_1 = [Z alpha r_1/r_1^3]_eps, N_1.N_1 = [(Z alpha)^2/r_1^4]_eps; lnq = ln q):
  E_L2^C (line 847):   pi alpha^3 (-4/9 - (2/3) lnL - (4/3) ln 2 + (4/3) lnq) q
  eq. 2ph:to:3ph (lines 854-857): alpha [(P1 - P2).q]^2/q^2 = {(1/(4 pi)) N_1.F + (1<->2)}
                                                               + (pi alpha^2/2) {1 + eps (2 ln 2 - 2 lnq)} q
  H_L2 (lines 862-870): (alpha/pi) {(-5/9 - lnL/3)(N_1.N_1 - 2 N_1.F + 4 pi Z alpha delta^d(r_1)(E0 - V - p_2^2/2))
                        + (1<->2)} + alpha^2 (20/9 + (4/3) lnL)((1/2)(P1 - P2)^2 + P1.P2 + q^2/4 + 2 (P1.q)(P2.q)/q^2)
                        + (2 pi/3) alpha^3 q
  In our basis 4 pi Z alpha delta(r_1)(E0 - V - p_2^2/2) = 4 pi [Z alpha delta(r_1)(E0 - V)] - 2 pi [p_2 Z alpha delta(r_1) p_2]
  (the expectation-value reading used by PYP21r's eq. 14; delta(r_1) commutes with p_2).

  python helium/w5/compare_d4b.py [--sources DIR] > helium/w5/compare_d4b_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
LNL, LNQ, EPS = sp.Symbol("lnLambda_eps"), sp.Symbol("lnq"), sp.Symbol("epsilon")
P1P1, P2P2, P1P2, P1q, P2q, qq = sp.symbols("P1P1 P2P2 P1P2 P1q P2q qq")
LOC = {"P1P1": P1P1, "P2P2": P2P2, "P1P2": P1P2, "P1q": P1q, "P2q": P2q, "qq": qq, "lnq": LNQ, "epsilon": EPS,
       "lnLambda_eps": LNL}

FRAGMENTS = [
    ("E_L2^C a", 842, r"E_{L2}^C&=&e^2\frac{d-1}{d}\int_\Lambda^\infty\frac{d^dk}{(2\pi)^d2k^3}"),
    ("E_L2^C b", 843, r"\big\langle\phi\big|\,\bigg(- \frac{\alpha}{2}\bigg[\frac{\delta^{ij}}{r}+\frac{r^i r^j}{r^3}\bigg]_\epsilon\bigg)"),
    ("E_L2^C c", 844, r"\bigg[\,p_2^j,\bigg[\bigg[\frac{\alpha}{r}\bigg]_\epsilon,p_1^i\bigg]\bigg]\,\big|\phi\big\rangle"),
    ("E_L2^C d", 847, r"\pi \alpha^3\bigg\langle\phi\bigg|\bigg(-\frac{4}{9}-\frac23\ln{\Lambda_{\epsilon}}-\frac43\ln2+\frac43\ln q\bigg)q\bigg|\phi\bigg\rangle"),
    ("2ph:to:3ph a", 854, r"\alpha\frac{\big[(\vec P_1-\vec P_2)\cdot\vec q\big]^2}{q^2}"),
    ("2ph:to:3ph b", 855, r"=\bigg\{\frac{1}{4\pi}\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("2ph:to:3ph c", 857, r"+\frac{\pi\alpha^2}{2}\big\{1+\epsilon\,(2\ln2-2\ln q)\big\}q\,,"),
    ("H_L2 a", 862, r"H_{L2}=&\ \frac{\alpha}{\pi}\bigg\{\bigg(-\frac{5}{9}-\frac13\ln\Lambda_{\epsilon}\bigg)"),
    ("H_L2 b", 863, r"\bigg(\bigg[\frac{ (Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("H_L2 c", 864, r"-2\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("H_L2 d", 865, r"+4\pi Z\alpha\,\delta^{d}(r_1)\bigg(E_0-V-\frac{p_2^2}{2m}\bigg)\bigg)"),
    ("H_L2 e", 867, r"&\ + \alpha^2\bigg(\frac{20}{9}+\frac43\ln{\Lambda_{\epsilon}}\bigg)"),
    ("H_L2 f", 868, r"\bigg(\frac12\big(\vec P_1-\vec P_2\big)^2+\vec P_1\cdot\vec P_2+\frac14 q^2"),
    ("H_L2 g", 869, r"+2\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg)"),
    ("H_L2 h", 870, r"+\frac{2\pi}{3} \alpha^3 \,q\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    print("W5 stage D4 part 1b compared with PYP21r (arXiv:2012.00503v2): E_L2^C, eq. 2ph:to:3ph, H_L2")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d4_l2c.json").read_text())
    assert ours["all_checks_pass"]
    rows = []

    def row(name, printed, our):
        ok = sp.simplify(sp.expand(sp.expand_log(sp.sympify(printed) - sp.sympify(our), force=True))) == 0
        rows.append({"row": name, "printed": str(printed), "ours": str(our), "result": "equal" if ok else "DIFFERENT"})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {name}: printed {printed}; ours {our}")

    s = lambda x: sp.sympify(x, locals=LOC)  # noqa: E731
    C = ours["E_L2_C"]
    row("E_L2^C, pi alpha^3 q: finite part (with ln 2, ln q)", R(-4, 9) - R(4, 3) * sp.log(2) + R(4, 3) * LNQ,
        s(C["finite"]))
    row("E_L2^C, pi alpha^3 q: lnLambda_eps", R(-2, 3), s(C["lnLambda_eps"]))
    I = ours["identity_2ph"]
    row("2ph:to:3ph: coefficient of {N_1.F + (1<->2)}", 1 / (4 * sp.pi), s(I["NF_coefficient"]))
    row("2ph:to:3ph: coefficient of alpha^2 q", sp.pi / 2, s(I["q_coefficient_alpha2"]))
    gq = sp.expand(s(I["q_factor_through_eps1"]))
    row("2ph:to:3ph: the q factor at eps^0", 1, gq.coeff(EPS, 0))
    row("2ph:to:3ph: the q factor at eps^1", 2 * sp.log(2) - 2 * LNQ, gq.coeff(EPS, 1))
    H = ours["H_L2"]
    c = R(-5, 9) - LNL / 3
    printed = {"(alpha/pi) N1.N1": c, "(alpha/pi) N1.F": -2 * c,
               "(alpha/pi) Z alpha delta(r1)(E0 - V)": 4 * sp.pi * c,
               "(alpha/pi) p2 Z alpha delta(r1) p2": -2 * sp.pi * c}
    for k, v in printed.items():
        v = sp.expand(v)
        row(f"H_L2 {k}: finite", v.coeff(LNL, 0), s(H[k]["finite"]))
        row(f"H_L2 {k}: lnLambda_eps", v.coeff(LNL, 1), s(H[k]["lnLambda_eps"]))
    br = R(1, 2) * (P1P1 - 2 * P1P2 + P2P2) + P1P2 + qq / 4 + 2 * P1q * P2q / qq
    row("H_L2 alpha^2 momentum kernel: finite", sp.expand(R(20, 9) * br), s(H["alpha^2 momentum kernel R (finite)"]))
    row("H_L2 alpha^2 momentum kernel: lnLambda_eps", sp.expand(R(4, 3) * br), s(H["alpha^2 momentum kernel R (lnL)"]))
    row("H_L2 pi alpha^3 q: finite", R(2, 3), s(H["pi alpha^3 q"]["finite"]))
    row("H_L2 pi alpha^3 q: lnLambda_eps", 0, s(H["pi alpha^3 q"]["lnLambda_eps"]))
    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    print("Not compared (not derived yet): E_L3 (lines 873-1045) and the total LEtot2 (lines 1050-1075).")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "ours": "d4_l2c.json (pushed before this script was run)"}
    (HERE / "compare_d4b.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
