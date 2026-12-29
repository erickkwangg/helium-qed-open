#!/usr/bin/env python3
"""W5: compare stage D6 part 4 (d6_e5_e6.json) with PYP21r's E_5 + E_6, eq. nabla1V and H_12 + H_13.

Run only after d6_e5_e6.json was pushed (commit c61f633, before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex. Transcribed by hand (m = 1; e^2 = 4 pi alpha;
r = r_1 - r_2; sigma1.sigma2 = sigma1^ij sigma2^ij):
  vertices (eq. trafo3)   line 289: -(e/4)(1 + kappa) sigma^ij B^ij;  lines 291-292: -(e/8)(1 + 2 kappa)
                          [div E + sigma^ij {E^i, pi^j}];  line 298: (kappa^2 + kappa + 1) e^2 E^2/8
  Table tab:Ei1           lines 1250-1251: E_5 = (e^2/4) sigma^ij E_par^i A^j with -(e/4) kappa sigma.B;
                          lines 1252-1253: E_6 = -(e/4) sigma.B with (e^2/2) kappa sigma^ij E_par^i A^j;
                          line 1262: E_12 has the vertex (e^2/8) kappa E_par^2
  E_5 + E_6  line 1     lines 1422-1425: -(3e^2/8) kappa int d^dk/((2pi)^d 2k^2) delta_perp^ij(k)
                          <sigma_1^ki nabla_1^k e^{ik.r} sigma_2^lj nabla_2^l V> + h.c. + (1<->2)
             line 2     lines 1426-1429: -(3e^2/16) kappa (sigma1.sigma2/d) int d^dk/(2pi)^d (k^l/k^2)
                          <e^{ik.r} [V, p_2^l]> + h.c. + (1<->2)
  H_5 + H_6             lines 1434-1437: sigma1.sigma2 [ { -(alpha/(16 pi)) [Z alpha r_1/r_1^3]_eps .
                          [alpha r/r^3]_eps + (1<->2) } - (pi alpha^3/8) q ]
  E_12 + E_13           lines 1628-1629: (kappa/8 + chi) <(nabla_1 V)^2> + (1<->2)
  eq. nabla1V           lines 1633-1636: (nabla_1 V)^2 = [(Z alpha)^2/r_1^4]_eps - 2 [Z alpha r_1/r_1^3]_eps .
                          [alpha r/r^3]_eps - pi^2 alpha^2 {1 + eps (2 ln 2 - 2 ln q)} q
  H_12 + H_13           lines 1640-1646: alpha (11/48 - 1/(3 eps) + eps/4) { (1/pi)[(Z alpha)^2/r_1^4]_eps
                          - (2/pi) [Z alpha r_1/r_1^3]_eps . [alpha r/r^3]_eps + (1<->2) }
                          + pi alpha^3 (-11/24 + 2/(3 eps) + (4/3) ln 2 - (4/3) ln q) q
  chi                   line 339: chi = (alpha/pi)(1/6 - 1/(3 eps))  (an input here: not derived)
  loop factor           lines 341-342: (4 pi)^eps Gamma(1 + eps) pulled out of each loop integral
Kernel rules: the printed integrand is written as X(k) e^{ik.r} with nabla_1^k on e^{ik.r} -> i k^k and
nabla_2^l V -> G^l (the field at the seagull's electron, a real function); h.c. adds X(-k)^* (k -> -k
brings e^{-ik.r} back to e^{ik.r}); the spin average is written out here, independently of the
derivation's code.

  python helium/w5/compare_d6e.py [--sources DIR] > helium/w5/compare_d6e_output.txt
"""

import argparse
import json
import re
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
EPS = sp.Symbol("epsilon")
KAP = sp.Symbol("kappa")
KR = sp.Symbol("kr", real=True)
DSYM = sp.Symbol("d", positive=True)
LNQ = sp.Symbol("lnq")
R = sp.Rational
I = sp.I

FRAGMENTS = [
    ("vertex: magnetic", 289, r"\frac{e}{4\,m}\,(1+\kappa)\,\sigma^{ij}\,B^{ij}"),
    ("vertex: spin-orbit a", 291, r"-\frac{e}{8\,m^2}\,(1+2\,\kappa)\,"),
    ("vertex: spin-orbit b", 292, r"\left[\vec\nabla\cdot\vec E+\sigma^{ij}\,\{E^i,\pi^j\}\right]"),
    ("vertex: E^2", 298, r"+\frac{(\kappa^2+\kappa+1)}{8\,m^3}\,e^2\,\vec E^2"),
    ("table E_5 a", 1250, r"\frac{e^2}{4}\sigma^{ij}{E}_\parallel^i A^j&"),
    ("table E_5 b", 1251, r"-\frac{e}{4}\kappa\,\sigma\cdot B & e\,A^0 &(H-E)^0&E_5\\[8pt]"),
    ("table E_6 a", 1252, r"-\frac{e}{4}\sigma\cdot B&"),
    ("table E_6 b", 1253, r"\frac{e^2}{2}\kappa\,\sigma^{ij}{E}_\parallel^i A^j & e\,A^0 &(H-E)^0&E_6\\[8pt]"),
    ("table E_12", 1262, r"e A^0 &  \frac{e^2}{8}\kappa\, \vec E_\parallel^2 & e A^0 &\,(H-E)^0& E_{12}\\[8pt]"),
    ("E_5+E_6 a", 1422, r"E_5+E_6 &=&-\frac{3e^2}{8}\kappa\int\frac{d^dk}{(2\pi)^d \,2k^2}\delta_\perp^{ij}(k)"),
    ("E_5+E_6 b", 1423, r"\langle\phi|\sigma_1^{ki}\nabla_1^k\,e^{{\rm i}\vec{k}\cdot\vec{r}}"),
    ("E_5+E_6 c", 1424, r"\,\sigma_2^{lj}\,\nabla_2^l\,V|\phi\rangle"),
    ("E_5+E_6 d", 1425, r"+\textrm{h.c.} + (1\leftrightarrow2)\nonumber \\"),
    ("E_5+E_6 e", 1426, r"&=&-\frac{3e^2}{16}\kappa\,\frac{\sigma_1\cdot\sigma_2}{d}"),
    ("E_5+E_6 f", 1427, r"\int\frac{d^dk}{(2\pi)^d}\,\frac{k^l}{k^2}"),
    ("E_5+E_6 g", 1428, r"\langle\phi|\,e^{{\rm i}\vec{k}\cdot\vec{r}} \,[V,p_2^l]|\phi\rangle"),
    ("E_5+E_6 h", 1429, r"+\textrm{h.c.} + (1\leftrightarrow2)"),
    ("H_5+H_6 a", 1434, r"H_5+H_6 = \sigma_1\cdot\sigma_2"),
    ("H_5+H_6 b", 1435, r"\bigg[\bigg\{-\frac{\alpha}{16\pi}\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon"),
    ("H_5+H_6 c", 1436, r"\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("H_5+H_6 d", 1437, r"+(1\leftrightarrow2)\bigg\}-\frac{\pi\alpha^3}{8}q\bigg]\,."),
    ("E_12+E_13 a", 1628, r"E_{12}+E_{13} = \bigg(\frac\kappa8+\chi\bigg)\langle\phi|\big(\vec\nabla_1 V\big)^2|\phi\rangle"),
    ("E_12+E_13 b", 1629, r"+(1\leftrightarrow2)\,."),
    ("nabla1V a", 1633, r"\big(\vec\nabla_1 V\big)^2 &=& \bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("nabla1V b", 1634, r"-2\,\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon\nonumber\\"),
    ("nabla1V c", 1636, r"-\pi^2 \alpha^2\big\{1+\epsilon\,(2\ln2-2\ln q)\big\}q\,,"),
    ("H_12+H_13 a", 1640, r"H_{12}+H_{13} = &\ \alpha\bigg("),
    ("H_12+H_13 b", 1641, r"\frac{11}{48}-\frac{1}{3\epsilon}+\frac14\epsilon\bigg)"),
    ("H_12+H_13 c", 1642, r"\bigg\{\frac1\pi\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon"),
    ("H_12+H_13 d", 1644, r"-\frac{2}{\pi}\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon"),
    ("H_12+H_13 e", 1645, r"+(1\leftrightarrow2)\bigg\}\nonumber\\ &"),
    ("H_12+H_13 f", 1646, r"+\pi\alpha^3\,\bigg(-\frac{11}{24}+\frac{2}{3\epsilon}+\frac43\ln2-\frac43\ln q\bigg) q \,."),
    ("chi", 339, r"\chi = \frac{\alpha}{\pi}\bigg(\frac16-\frac{1}{3\epsilon}\bigg)\,,"),
    ("loop factor a", 341, r"a common factor of \mbox{$\big[(4\pi)^\epsilon\,"),
    ("loop factor b", 342, r"\Gamma(1+\epsilon)\big]$} for each loop integration is pulled out from all matrix elements."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def laurent(x, order=1):
    return sp.expand(sp.series(sp.together(x), EPS, 0, order + 1).removeO())


def printed_line1(d):
    """lines 1422-1425 as X(k) e^{ik.r}, spin-averaged; returns the coefficient of sigma1.sigma2."""
    k = sp.symbols(f"k0:{d}", real=True)
    G = sp.symbols(f"G0:{d}", real=True)
    k2 = sum(x * x for x in k)
    perp = lambda i, j: (1 if i == j else 0) - k[i] * k[j] / k2  # noqa: E731
    delta = lambda i, j: 1 if i == j else 0  # noqa: E731
    X = 0
    # sigma_1^{ki} (i k^k) sigma_2^{lj} G^l delta_perp^{ij};  sigma_1^{ab} sigma_2^{ce} -> s1s2 (d^ac d^be - d^ae d^bc)/(d(d-1))
    for kk in range(d):
        for i in range(d):
            for l_ in range(d):
                for j in range(d):
                    avg = delta(kk, l_) * delta(i, j) - delta(kk, j) * delta(i, l_)
                    if avg == 0:
                        continue
                    X += avg * I * k[kk] * G[l_] * perp(i, j)
    X = -R(3, 8) * KR * X / (2 * k2) / (d * (d - 1))
    Xm = X.subs({x: -x for x in k}, simultaneous=True)
    tot = sp.cancel(X + sp.conjugate(Xm))
    form = I * sum(a * b for a, b in zip(G, k)) / k2
    return sp.cancel(tot / form).subs(KR, KAP)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None, help="folder with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d6_e5_e6.json").read_text())
    loc = {"epsilon": EPS, "kappa": KAP, "d": DSYM}
    rows = []

    def row(name, printed, our, equal):
        rows.append({"row": name, "printed": str(printed), "ours": str(our), "result": "equal" if equal else "DIFFERENT"})
        print(f"  {'equal    ' if equal else 'DIFFERENT'} {name}: printed {printed}; ours {our}")

    print("W5 stage D6 part 4 against PYP21r (arXiv:2012.00503v2)")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        bad = None
        print("source-line check: skipped (no --sources)")
    print("")
    print("1. The vertex pairs of Table tab:Ei1 against ours (seagull (e^2/4)(1 + 2 kappa), magnetic -(e/4)(1 + kappa))")
    sea, magn = R(1, 4) * (1 + 2 * KAP), -R(1, 4) * (1 + KAP)
    row("E_5 = seagull tree x magnetic kappa part", "(1/4, -kappa/4)", (sea.subs(KAP, 0), sp.expand(magn - magn.subs(KAP, 0))),
        sea.subs(KAP, 0) == R(1, 4) and sp.expand(magn - magn.subs(KAP, 0)) == -KAP / 4)
    row("E_6 = magnetic tree x seagull kappa part", "(-1/4, kappa/2)", (magn.subs(KAP, 0), sp.expand(sea - sea.subs(KAP, 0))),
        magn.subs(KAP, 0) == -R(1, 4) and sp.expand(sea - sea.subs(KAP, 0)) == KAP / 2)
    e2 = (KAP ** 2 + KAP + 1) / 8
    row("E_12 vertex = kappa-linear part of trafo3's E^2 term", "kappa/8", sp.expand(e2).coeff(KAP, 1) * KAP,
        sp.expand(e2).coeff(KAP, 1) * KAP == KAP / 8)

    print("")
    print("2. The printed integrand (lines 1422-1425) as a kernel, spin-averaged, in explicit d; ours from")
    print("   d6_e5_e6.json mapped to the paper's e^{ik.(r_B - r_S)} (k -> -k), kappa-linear part 3 kappa X(d)/(c_a c_b)")
    Xd = sp.sympify(ours["exchange_coefficient_over_e2"]["X(d)"], locals={"c_a": sp.Symbol("c_a"), "c_b": sp.Symbol("c_b"), "d": DSYM})
    cacb = sp.expand(Xd.subs({sp.Symbol("c_a"): 1 + 2 * KAP, sp.Symbol("c_b"): 1 + KAP}))
    ours_kernel = -sp.expand(cacb).coeff(KAP, 1) * KAP      # coefficient of i s1s2 (G.k)/k^2 e^{ik.(r_B - r_S)}
    for d in (3, 4, 5, 6):
        pk = printed_line1(d)
        ok = sp.simplify(pk - ours_kernel.subs(DSYM, d)) == 0
        row(f"line 1 kernel, d = {d}", pk, ours_kernel.subs(DSYM, d), ok)
    # line 2: -(3/16) kappa (s1s2/d) (k^l/k^2) e^{ikr} [V, p_2^l] + h.c.;  [V, p_2^l] = i G^l; h.c. doubles it
    line2 = 2 * (-R(3, 16) * KAP / DSYM)
    row("line 2 kernel (symbolic d)", line2, ours_kernel, sp.simplify(line2 - ours_kernel) == 0)

    print("")
    print("3. H_5 + H_6 (lines 1434-1437) at eps -> 0")
    h56 = ours["H"]["H5+H6"]
    c_cross = sp.sympify(h56["sigma1.sigma2 (alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["eps0"])
    c_q = sp.sympify(h56["sigma1.sigma2 pi alpha^3 g(eps) q^(1-2eps)"]["eps0"])
    row("cross term, x (alpha/pi) sigma1.sigma2 {N_1.F + (1<->2)}", R(-1, 16), c_cross, c_cross == R(-1, 16))
    row("q term, x pi alpha^3 sigma1.sigma2 q", R(-1, 8), c_q, c_q == R(-1, 8))

    print("")
    print("4. eq. nabla1V (lines 1633-1636)")
    NN, NF, FF = sp.symbols("NN NF FF")
    rhs = ours["nabla1V_squared"].split("=", 1)[1]
    rhs = rhs.replace("N_1.N_1", "NN").replace("N_1.F", "NF").replace("F.F", "FF")
    rhs = sp.sympify(re.sub(r"(\d)\s+([A-Z])", r"\1*\2", rhs), locals={"NN": NN, "NF": NF, "FF": FF})
    row("coefficient of [(Z alpha)^2/r_1^4]_eps", 1, rhs.coeff(NN), rhs.coeff(NN) == 1)
    row("coefficient of [Z alpha r_1/r_1^3]_eps.[alpha r/r^3]_eps", -2, rhs.coeff(NF), rhs.coeff(NF) == -2)
    g0 = sp.sympify(ours["F.F_momentum_space"]["g0"])
    g1 = sp.sympify(ours["F.F_momentum_space"]["g1"])
    fq = sp.expand(rhs.coeff(FF) * (-1) * (g0 + g1 * EPS) * (1 - 2 * EPS * LNQ))   # x pi^2 alpha^2 q
    printed_q = sp.expand(-(1 + EPS * (2 * sp.log(2) - 2 * LNQ)))
    row("q term, eps^0 (x pi^2 alpha^2 q)", printed_q.coeff(EPS, 0), fq.coeff(EPS, 0), sp.simplify(fq.coeff(EPS, 0) - printed_q.coeff(EPS, 0)) == 0)
    row("q term, eps^1 (x pi^2 alpha^2 q)", printed_q.coeff(EPS, 1), sp.expand_log(fq.coeff(EPS, 1), force=True),
        sp.simplify(sp.expand_log(fq.coeff(EPS, 1) - printed_q.coeff(EPS, 1), force=True)) == 0)

    print("")
    print("5. H_12 + H_13 (lines 1640-1646): our E_12 (kappa from D1) plus the printed chi (line 339, an input)")
    h12 = ours["H"]["H12 (kappa part)"]
    chi = R(1, 6) - 1 / (3 * EPS)
    n2 = sp.sympify(h12["(alpha/pi) {[(Z alpha)^2/r1^4]_eps + (1<->2)}"]["exact"], locals=loc) + chi * rhs.coeff(NN)
    cr = sp.sympify(h12["(alpha/pi) {[Z alpha r1/r1^3]_eps.[alpha r/r^3]_eps + (1<->2)}"]["exact"], locals=loc) + chi * rhs.coeff(NF)
    # q term: ours (x pi alpha^3 g q^(1-2eps)) + chi's: 2 chi (alpha/pi) F.F -> 2 chi (-1) pi alpha^3 g q^(1-2eps)
    qq = sp.sympify(h12["pi alpha^3 g(eps) q^(1-2eps)"]["exact"], locals=loc) + 2 * chi * rhs.coeff(FF) * (-1)
    qser = sp.expand(laurent(qq, 1) * (g0 + g1 * EPS) * (1 - 2 * EPS * LNQ))
    qser = sp.expand(sum(qser.coeff(EPS, n) * EPS ** n for n in (-1, 0)))
    pr_n2 = R(11, 48) - 1 / (3 * EPS) + EPS / 4
    pr_q = R(-11, 24) + 2 / (3 * EPS) + R(4, 3) * sp.log(2) - R(4, 3) * LNQ
    ln2 = laurent(n2, 1)
    lcr = laurent(cr, 1)
    row("x (alpha/pi){[(Z alpha)^2/r_1^4]_eps + (1<->2)}, through eps^1", pr_n2, ln2, sp.simplify(ln2 - pr_n2) == 0)
    row("x (alpha/pi){N_1.F + (1<->2)}, through eps^1", sp.expand(-2 * pr_n2), lcr, sp.simplify(lcr + 2 * pr_n2) == 0)
    row("x pi alpha^3 q, through eps^0", pr_q, sp.expand_log(qser, force=True),
        sp.simplify(sp.expand_log(qser - pr_q, force=True)) == 0)

    n_eq = sum(r_["result"] == "equal" for r_ in rows)
    print("")
    print(f"{n_eq} of {len(rows)} rows equal")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex"}
    (HERE / "compare_d6e.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
