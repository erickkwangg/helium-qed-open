#!/usr/bin/env python3
"""W5: compare stage D6 part 1 (d6_e9_e11.json) with PYP21r's E_9, E_10 and E_11.

Run only after d6_e9_e11.json was pushed (before this script existed).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, section sec:EH. Transcribed by hand (m = 1):
  lines 1531-1537  the single-electron bilinears (ubar' gamma^0 u), (ubar' gamma^i u), (ubar' q^j [gamma^j, gamma^0] u),
                   (ubar' q^j [gamma^j, gamma^i] u), as w'* (...) w
  lines 1547-1552  U before the momentum change and the spin average (sigma1^ik sigma2^jk q^i q^j kept)
  lines 1557-1559  the spin-average identity sigma1^ik sigma2^jk q^i q^j = (sigma1.sigma2/d) q^2
  lines 1564-1570  U(p1, p2, q) = e^2 { F1'(0) [-1 + q^2/4 + P1.P2 + sigma1.sigma2 q^2/(4d)] + F1''(0) q^2/2
                                       + F2'(0) [q^2/4 + sigma1.sigma2 q^2/(4d)] + (1 <-> 2) }
  lines 1576-1579  H_9 = alpha^2 [ -(9/20) q^2 - P1.P2 + (1/eps)(-(8/15) q^2 - (4/3) P1.P2)
                                   + sigma1.sigma2 (-11/108 - 1/(9 eps)) q^2 ]
  line 1587, 1591  E_10's vertex -(e/8)[F1' + 2 F2' + 4 F1''] nabla^2 div E, i.e. (1/8)[...] nabla^4 V on the nucleus
  lines 1598-1602  H_10 = alpha^2 (-13/40 - 11/(30 eps)) { -2 (E0 - V - p2^2/2) Z delta^d(r_1) + p1 Z delta^d(r_1) p1 + (1<->2) }
                   ("omitting linear in eps terms", line 1596)
  lines 1609, 1612 E_11's vertex (1/16) kappa {p^2, div E}, i.e. -(kappa/16) {p^2, nabla^2 V} (e div E = -nabla^2 V)
  line 1618        H_11 = alpha^2 [ -(1/2)(E0 - V - p2^2/2) Z delta^d(r_1) + (1<->2) ]
  line 1950        sigma1.sigma2 = 2 vec sigma1 . vec sigma2 = 2 (d = 3, triplet)

  python helium/w5/compare_d6.py [--sources DIR] > helium/w5/compare_d6_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e9_e11 as d6  # noqa: E402  (our code, for the bilinears in d = 3)

F1p, F1pp, F2p, kappa = sp.symbols("F1p F1pp F2p kappa")
EPS = sp.Symbol("epsilon")
R = sp.Rational

FRAGMENTS = [
    ("J^0", 1531, r"1-\frac{q^2}{8}+\frac{{\rm i}}{4}\sigma_1^{ij}q^i p^j_1"),
    ("J^i", 1533, r"\frac12(w_1')^*\big({\rm i}\,\sigma_1^{ji}q^j+2p^i_1+q^i\big)"),
    ("T^0", 1535, r"q^2 + 2\,{\rm i}\, \sigma_1^{ij} q^j p_1^i"),
    ("T^i", 1537, r"(w_1')^*\,2\,{\rm i}\, \sigma_1^{ij} q^j\,w_1"),
    ("U unaveraged, F1'", 1547, r"F_1'(0)\bigg[-1+\frac{q^2}{4}"),
    ("U unaveraged, spin", 1548, r"+\frac14\bigg(\sigma_1^{ik}\sigma_2^{jk}\, q^i q^j"),
    ("U unaveraged, momenta", 1550, r"+ (2\vec p_1+\vec q)(2\vec p_2-\vec q)\bigg)\bigg] + \frac12F_1''(0)\,q^2"),
    ("U unaveraged, F2'", 1552, r"+ F_2'(0) \bigg[\frac{q^2}{4}+\frac14\sigma_1^{ik}\sigma_2^{jk}\, q^i q^j\bigg]+(1\leftrightarrow2)\bigg\}"),
    ("spin identity", 1558, r"\sigma_1^{ik}\sigma_2^{jk}\, q^i q^j &=&"),
    ("spin identity rhs", 1559, r"\frac{\sigma_1\cdot\sigma_2}{d}\, q^2"),
    ("U, F1'", 1564, r"F_1'(0)\bigg[-1+\frac{q^2}{4} + \vec P_1\cdot\vec P_2"),
    ("U, F1' spin", 1565, r"+\frac{\sigma_1\cdot\sigma_2}{4d}\, q^2\bigg]"),
    ("U, F1''", 1567, r"+ \frac12F_1''(0)\,q^2"),
    ("U, F2'", 1568, r"+ F_2'(0) \bigg[\frac{q^2}{4}+\frac{\sigma_1\cdot\sigma_2}{4d}\, q^2\bigg]"),
    ("U, 1<->2", 1570, r"+(1\leftrightarrow2)\bigg\}"),
    ("H_9 a", 1576, r"H_{9} = &\ \alpha^2\bigg[-\frac{9}{20} q^2-\vec P_1\cdot\vec P_2"),
    ("H_9 b", 1577, r"+\frac{1}{\epsilon}\bigg(-\frac{8}{15} q^2 - \frac43\vec P_1\cdot\vec P_2\bigg)"),
    ("H_9 c", 1579, r"+\sigma_1\cdot\sigma_2\bigg(-\frac{11}{108}-\frac{1}{9\epsilon}\bigg)q^2\bigg]"),
    ("E_10 vertex", 1587, r"$-\frac{e}{8}\big[F_1'(0)+2F_2'(0)+4F_1''(0)\big]\vec\nabla^2\vec\nabla\cdot\vec E$"),
    ("E_10", 1591, r"E_{10} &= \frac{1}{8}\Big[F_1'(0)+2F_2'(0)+4F_1''(0)\Big]\langle\phi|\vec\nabla_1^4 \bigg[-\frac{Z\alpha}{r_1}\bigg]_\epsilon|\phi\rangle"),
    ("H_10 eps truncation", 1596, r"omitting linear in $\epsilon$ terms"),
    ("H_10 a", 1600, r"-\frac{13}{40}-\frac{11}{30\epsilon}\bigg)\bigg\{-2\,\bigg(E_0-V-\frac{p_2^2}{2}\bigg)Z\,\delta^{d}(r_1)"),
    ("H_10 b", 1602, r"+\vec p_1\,Z\delta^{d}(r_1)\,\vec p_1 +(1\leftrightarrow2)\bigg\}"),
    ("E_11 vertex", 1609, r"vertex being $\frac{1}{16}\kappa\,\{\vec p{}^2,\vec\nabla\cdot\vec E\}$"),
    ("E_11", 1612, r"E_{11} = -\frac{1}{8}\kappa\,\langle\phi|\vec p_1{}^2\,\vec\nabla_1^2V|\phi\rangle"),
    ("H_11", 1618, r"\bigg[-\frac12\bigg(E_0-V-\frac{p_2^2}{2}\bigg)Z\,\delta^d(r_1)+(1\leftrightarrow2)\bigg]"),
    ("sigma1.sigma2 = 2", 1950, r"$\sigma_1\cdot\sigma_2=2\,\vec\sigma_1\cdot\vec\sigma_2=2$"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def printed_bilinears_d3():
    """The printed bilinears (lines 1531-1537) in d = 3 with explicit Pauli matrices, compared with ours."""
    gens = d6.clifford(3)
    p, pf = d6.vec("p", 3), d6.vec("pf", 3)
    J, T = d6.bilinears(gens, pf, p, 2)
    eta = d6.ETA
    q = [eta * (pf[k] - p[k]) for k in range(3)]
    pe = [eta * c for c in p]
    q2 = sum(c ** 2 for c in q)
    S = lambda i, j: d6.sig2(gens, i, j)  # noqa: E731
    I2 = sp.eye(2)
    rows = []
    J0 = I2 * (1 - q2 / 8) + sp.I / 4 * sum((S(i, j) * q[i] * pe[j] for i in range(3) for j in range(3)), sp.zeros(2))
    rows.append(("(ubar' gamma^0 u), line 1531", d6.trunc(J[0] - J0, 2) == sp.zeros(2)))
    ok = True
    for i in range(3):
        Ji = sp.Rational(1, 2) * (sp.I * sum((S(j, i) * q[j] for j in range(3)), sp.zeros(2)) + (2 * pe[i] + q[i]) * I2)
        ok &= d6.trunc(J[i + 1] - Ji, 1) == sp.zeros(2)
    rows.append(("(ubar' gamma^i u), line 1533", bool(ok)))
    T0 = q2 * I2 + 2 * sp.I * sum((S(i, j) * q[j] * pe[i] for i in range(3) for j in range(3)), sp.zeros(2))
    rows.append(("(ubar' q^j [gamma^j, gamma^0] u), line 1535", d6.trunc(T[0] - T0, 2) == sp.zeros(2)))
    ok = True
    for i in range(3):
        Ti = 2 * sp.I * sum((S(i, j) * q[j] for j in range(3)), sp.zeros(2))
        ok &= d6.trunc(T[i + 1] - Ti, 1) == sp.zeros(2)
    rows.append(("(ubar' q^j [gamma^j, gamma^i] u), line 1537", bool(ok)))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", help="directory with pyp21r/hela7rad_corrected2.tex")
    args = ap.parse_args()
    ours = json.loads((HERE / "d6_e9_e11.json").read_text())
    print("W5 stage D6 part 1: E_9, E_10, E_11, ours against PYP21r (arXiv:2012.00503v2, section sec:EH)")
    print(f"Ours: helium/w5/d6_e9_e11.json (pushed before this script existed); its checks pass: {ours['all_checks_pass']}.")
    if args.sources:
        bad = check_sources(args.sources)
        print("Source lines checked: " + ("all fragments found" if not bad else f"NOT FOUND: {bad}"))
    else:
        print("Source lines not checked (no --sources).")
    print("")
    rows = []

    def row(name, o, p, equal):
        rows.append({"row": name, "ours": str(o), "printed": str(p), "equal": bool(equal)})
        print(f"  {name:<58} ours {str(o):<44} printed {str(p):<44} {'equal' if equal else 'DIFFERENT'}")

    print("1. Single-electron bilinears (ours recomputed in d = 3 by d6_e9_e11.bilinears; printed transcribed):")
    for name, eq in printed_bilinears_d3():
        row(name, "computed", "as printed", eq)
    print("")

    print("2. The kernel U / e^2, both diagrams (printed: the bracket of lines 1564-1570 doubled by its (1<->2)):")
    loc = {"F1p": F1p, "F1pp": F1pp, "F2p": F2p, "kappa": kappa, "epsilon": EPS}
    k = ours["ee_kernel_over_e2"]
    printed_U = {
        "const": 2 * (-F1p),
        "q^2": 2 * (F1p / 4 + F1pp / 2 + F2p / 4),
        "P1.P2": 2 * F1p,
        # ours: c sigma1^ik sigma2^jk q^i q^j -> c sigma1.sigma2 q^2/d; printed: (F1' + F2') sigma1.sigma2 q^2/(4d), doubled
        "sigma1^ik sigma2^jk q^i q^j": 2 * (F1p + F2p) / 4,
    }
    for key, pv in printed_U.items():
        o = sp.sympify(k[key], locals=loc)
        row(f"U: coefficient of {key}", o, sp.expand(pv), sp.expand(o - pv) == 0)
    # the unaveraged printed form (lines 1547-1552), with (2 p1 + q).(2 p2 - q) = 4 P1.P2: the same coefficients
    print("   (lines 1547-1552 give the same four coefficients: (2p1 + q).(2p2 - q)/4 = P1.P2 with P1 = p1 + q/2, "
          "P2 = p2 - q/2, and the spin term before its average)")
    print("")

    print("3. H_9 (alpha^2 units), through eps^0 (ours exact in eps; printed lines 1576-1579):")
    printed_H9 = {
        "q^2": -R(9, 20) - R(8, 15) / EPS,
        "P1.P2": -1 - R(4, 3) / EPS,
        "sigma1.sigma2 q^2": -R(11, 108) - R(1, 9) / EPS,
    }
    for key, pv in printed_H9.items():
        o = sp.sympify(ours["H9_exact"][key], locals=loc)
        ol = sp.expand(sp.series(o, EPS, 0, 1).removeO())
        row(f"H_9: coefficient of {key}", ol, pv, sp.expand(ol - pv) == 0)
    print("")

    print("4. E_10 and E_11:")
    d2b = json.loads((HERE / "d2_static_p4.json").read_text())
    c_n4 = sp.sympify(d2b["general"]["nabla^4 V"], locals=loc)
    pv = R(1, 8) * (F1p + 2 * F2p + 4 * F1pp)
    row("E_10 vertex: coefficient of nabla^4 V (line 1591)", c_n4, sp.expand(pv), sp.expand(c_n4 - pv) == 0)
    o10 = sp.sympify(ours["H10"]["coefficient_exact"], locals=loc)
    o10l = sp.expand(sp.series(o10, EPS, 0, 1).removeO())
    pv10 = -R(13, 40) - R(11, 30) / EPS
    row("H_10: coefficient through eps^0 (lines 1599-1600)", o10l, pv10, sp.expand(o10l - pv10) == 0)
    print(f"     H_10's operator, ours: {ours['H10']['operator']}  (the same operator as lines 1600-1602)")
    c_p2 = sp.sympify(d2b["general"]["{p^2, nabla^2 V}"], locals=loc)
    kap_part = sp.expand(c_p2 - c_p2.subs(kappa, 0))
    pv = -kappa / 16   # (1/16) kappa {p^2, div E} with e div E = -nabla^2 V
    row("E_11 vertex: kappa part of {p^2, nabla^2 V} (line 1609)", kap_part, pv, sp.expand(kap_part - pv) == 0)
    o11 = sp.sympify(ours["H11"]["coefficient_exact"], locals=loc)
    o11l = sp.expand(sp.series(o11, EPS, 0, 1).removeO())
    pv11 = -R(1, 2)
    row("H_11: coefficient through eps^0 (line 1618)", o11l, pv11, sp.expand(o11l - pv11) == 0)
    print(f"     H_11's operator, ours: {ours['H11']['operator']}  (the same operator as line 1618)")
    print("")

    print("5. Convention: sigma1.sigma2 = sigma1^ij sigma2^ij = 2 vec sigma1 . vec sigma2 = 2 on a triplet in d = 3 (line 1950):")
    row("sigma1.sigma2 on the triplet, d = 3", "2" if ours["checks"]["sigma1.sigma2_triplet_d3_is_2"] else "not 2",
        "2", ours["checks"]["sigma1.sigma2_triplet_d3_is_2"])
    print("")

    n_eq = sum(r["equal"] for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal.")
    print("Not compared (the paper drops them): our O(eps) terms, e.g. H_9's -eps q^2 - 4 eps P1.P2 - (10/81) eps sigma1.sigma2 q^2,")
    print("H_10's -eps/2 and H_11's -2 eps. They matter only if the expectation value of the operator they multiply has a")
    print("1/eps pole of its own; that is not tested here.")
    (HERE / "compare_d6.json").write_text(json.dumps({"rows": rows, "n_equal": int(n_eq), "n_rows": len(rows)},
                                                     indent=1) + "\n")


if __name__ == "__main__":
    main()
