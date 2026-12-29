#!/usr/bin/env python3
"""W5: stage D4 part 1 (E_L1^Lambda, E_L2^A, E_L2^B) compared after its push with PYP21r.

Run after d4_low_energy.py and its output were pushed (commit 58d4c60).

PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex, section sec:hamma7 (lines 720-838). Transcribed by hand below
(m = 1; lnL = ln Lambda_eps; electron-electron operators as momentum-space kernels, q = p1' - p1, P_a = (p_a + p_a')/2):
  eq:L:1, eq:L:2 (lines 724-727, 745-746): E_L1 = e^2 int_Lambda d^dk/((2pi)^d 2k) delta_perp^{ij} (1/(2k^2))
                                             <[p_1^i, [H^(4), p_1^j]]> + (1<->2)  (second-order term omitted)
  H_L1, first form (lines 758-765): alpha^2 (5/36 + lnL/12) Z [nabla_1^2 delta^d(r_1) + nabla_2^2 delta^d(r_2)]
      - alpha^2 { s1s2 (-7/27 - lnL/9) q^2 + (-5/9 - lnL/3) [q^2 + 4 P1.P2 - 4 (P1.q)(P2.q)/q^2] }
  H_L1, final form (lines 777-786): alpha^2 { Z delta^d(r_1) (-5/9 - lnL/3)(E0 - V - p2^2/2)
      + (5/18 + lnL/6) p_1 Z delta^d(r_1) p_1 + (1<->2) } + alpha^2 { s1s2 (7/27 + lnL/9) q^2
      + (5/9 + lnL/3) [q^2 + 4 P1.P2 - 4 (P1.q)(P2.q)/q^2] }
  delta j_1 (line 798): -(1/2) p_1^i p_1^2 - (alpha/2) [delta^{ij}/r + r^i r^j/r^3]_eps p_2^j
  E_L2 (lines 809-811): e^2 (d-1)/d int_Lambda d^dk/((2pi)^d 2k^3) <[delta j_1^i, [V, p_1^i]]> + (1<->2)
  E_L2^A (lines 817-823): -e^2 (d-1)/(2d) int ... <[p_1^i p_1^2, [-[Z alpha/r_1]_eps, p_1^i]]> + (1<->2)
      = (alpha/pi)(-5/18 - lnL/6) <-[V, [p_1^2, [Z alpha/r_1]_eps]] + 8 pi Z alpha delta^d(r_1)(E0 - V)
                                  - p_2 4 pi Z alpha delta^d(r_1) p_2> + (1<->2)
  E_L2^B (lines 829-836): alpha^2 (20/9 + (4/3) lnL) < (1/2)(P1 - P2)^2 + P1.P2 + q^2/4 + [(P1 - P2).q]^2/q^2
                                                     + 2 (P1.q)(P2.q)/q^2 >
The printed prefactors are evaluated here in units of (alpha/pi) I_eps, I_eps = pi^2 (d-1)/d int d^dk/((2pi)^d k^3)
(PYP21r line 424), with e^2 = 4 pi alpha and the angular average (d-1)/d of delta_perp: e^2 int d^dk/((2pi)^d 2k)
x (1/(2k^2)) (d-1)/d = (e^2/(4 pi^2)) I_eps, and e^2 (d-1)/d int d^dk/((2pi)^d 2k^3) = (e^2/(2 pi^2)) I_eps.

  python helium/w5/compare_d4.py [--sources DIR] > helium/w5/compare_d4_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
LNL = sp.Symbol("lnLambda_eps")
P1P1, P2P2, P1P2, P1q, P2q, qq = sp.symbols("P1P1 P2P2 P1P2 P1q P2q qq")
ALPHA = sp.Symbol("alpha", positive=True)

FRAGMENTS = [
    ("eq:L:1", 725, r"E_{L1}^{\Lambda} &=& e^2\int_{\Lambda}^\infty \frac{d^dk}{(2\pi)^d2k}\,"),
    ("eq:L:2 1/(2k^2) H4", 745, r"+ \frac{1}{2\,k^2}\,\Big<\phi\Big|[p_1^i,[H^{(4)},p_1^j]]\Big|\phi\Big>"),
    ("H_L1 a", 758, r"H_{L1} &=& \alpha^2\bigg(\frac{5}{36}+\frac{1}{12}\ln\Lambda_{\epsilon}\bigg)"),
    ("H_L1 b", 759, r"Z\,\big[\nabla_1^2\delta^{d}(r_1)+\nabla_2^2\delta^{d}(r_2)\big]"),
    ("H_L1 c", 761, r"-\alpha^2\bigg\{\sigma_1\cdot\sigma_2\bigg(-\frac{7}{27}-\frac19\ln{\Lambda_{\epsilon}}"),
    ("H_L1 d", 764, r"+\bigg(-\frac{5}{9}-\frac13\ln{\Lambda_{\epsilon}}\bigg)\,"),
    ("H_L1 e", 765, r"\bigg[q^2+4\vec P_1\cdot\vec P_2 - 4\frac{\big(\vec P_1\cdot \vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg]\bigg\}"),
    ("H_L1 final a", 779, r"\bigg(-\frac59-\frac13\ln\Lambda_{\epsilon}\bigg)\bigg(E_0-V-\frac{p_2^2}{2}\bigg)"),
    ("H_L1 final b", 780, r"+\bigg(\frac{5}{18}+\frac{1}{6}\ln\Lambda_{\epsilon}\bigg)\,\vec p_1\,Z\delta^{d}(r_1)\,\vec p_1"),
    ("H_L1 final c", 782, r"&&+\alpha^2\bigg\{\sigma_1\cdot\sigma_2\bigg(\frac{7}{27}+\frac19\ln{\Lambda_{\epsilon}}"),
    ("H_L1 final d", 785, r"+\bigg(\frac{5}{9}+\frac13\ln{\Lambda_{\epsilon}}\bigg)\,"),
    ("delta j", 798, r"=-\frac{1}{2} p_1^i p_1^2 - \frac{\alpha}{2}\bigg[\frac{\delta^{ij}}{r}+\frac{r^i r^j}{r^3}\bigg]_\epsilon\,p_2^j\,,"),
    ("E_L2", 809, r"E_{L2}^{\Lambda} = e^2\frac{d-1}{d}\int_\Lambda^\infty\frac{d^dk}{(2\pi)^d2k^3}"),
    ("E_L2^A a", 817, r"E_{L2}^A&=&-e^2\frac{d-1}{2d}\int_\Lambda^\infty\frac{d^dk}{(2\pi)^d2k^3}"),
    ("E_L2^A b", 818, r"\bigg[p_1^i\,p_1^2,\bigg[-\bigg[\frac{Z\alpha}{r_1}\bigg]_\epsilon,p_1^i\bigg]\bigg]"),
    ("E_L2^A c", 820, r"&=& \frac{\alpha}{\pi}\bigg(-\frac{5}{18}-\frac16\ln\Lambda_{\epsilon}\bigg)"),
    ("E_L2^A d", 821, r"\bigg\langle\phi\bigg|-\bigg[V,\bigg[p_1^2,\bigg[\frac{Z\alpha}{r_1}\bigg]_\epsilon\bigg]\bigg]"),
    ("E_L2^A e", 822, r"+8\pi Z\alpha\,\delta^{d}(r_1)\,\big(E_0-V\big)"),
    ("E_L2^A f", 823, r"-\vec p_2\,4\pi Z\alpha\,\delta^{d}(r_1)\,\vec p_2\bigg|\phi\bigg\rangle"),
    ("E_L2^B a", 831, r"\bigg[-\frac12 p_1^i\,p_1^2,\bigg[\bigg[\frac{\alpha}{r}\bigg]_\epsilon,p_1^i\bigg]\bigg]"),
    ("E_L2^B b", 833, r"&=&\alpha^2\bigg(\frac{20}{9}+\frac43\ln{\Lambda_{\epsilon}}\bigg)\bigg\langle\phi\bigg|"),
    ("E_L2^B c", 834, r"\frac12\big(\vec P_1-\vec P_2\big)^2+\vec P_1\cdot\vec P_2+\frac14 q^2"),
    ("E_L2^B d", 835, r"+\frac{\big[\big(\vec P_1-\vec P_2\big)\cdot\vec q\big]^2}{q^2}"),
    ("E_L2^B e", 836, r"+2\frac{\big(\vec P_1\cdot\vec q\big)\big(\vec P_2\cdot\vec q\big)}{q^2}\bigg|\phi\bigg\rangle"),
    ("ln Lambda_eps", 432, r"\ln{\Lambda_{\epsilon}} = \frac{1}{\epsilon}+2\ln(\alpha^{-2})-2\ln(2\lambda)\,."),
    ("I_eps", 424, r"\mathcal{I}_\epsilon &=& \pi^2\frac{d-1}{d}\int_\Lambda^\infty \frac{d^dk}{(2\pi)^dk^3}\nonumber\\"),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [(name, line) for name, line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def sym(s):
    loc = {"P1P1": P1P1, "P2P2": P2P2, "P1P2": P1P2, "P1q": P1q, "P2q": P2q, "qq": qq, "alpha": ALPHA}
    return sp.sympify(s, locals=loc)


def printed_prefactors():
    """The printed prefactors in units of (alpha/pi) I_eps (see the docstring)."""
    e2 = 4 * sp.pi * ALPHA
    unit = ALPHA / sp.pi
    # e^2 int d^dk/((2pi)^d 2k) (1/(2k^2)) (d-1)/d = (e^2/4) int d^dk/((2pi)^d k^3)(d-1)/d = (e^2/(4 pi^2)) I_eps
    L1 = sp.simplify(e2 / 4 / sp.pi**2 / unit)
    # e^2 (d-1)/d int d^dk/((2pi)^d 2k^3) = (e^2/(2 pi^2)) I_eps; E_L2^A's -(1/2) of that
    L2 = sp.simplify(e2 / 2 / sp.pi**2 / unit)
    L2A = sp.simplify(-e2 / 4 / sp.pi**2 / unit)
    return L1, L2, L2A


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    print("W5 stage D4 part 1 compared with PYP21r (arXiv:2012.00503v2): E_L1^Lambda, E_L2^A, E_L2^B")
    bad = None
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments found on their lines"
              + (f"; missing: {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    ours = json.loads((HERE / "d4_low_energy.json").read_text())
    assert ours["all_checks_pass"]
    rows = []

    def row(name, printed, our):
        ok = sp.simplify(sp.expand(sp.sympify(printed) - sp.sympify(our))) == 0
        rows.append({"row": name, "printed": str(printed), "ours": str(our), "result": "equal" if ok else "DIFFERENT"})
        print(f"  {'equal    ' if ok else 'DIFFERENT'} {name}: printed {printed}; ours {our}")

    # prefactors
    L1, L2, L2A = printed_prefactors()
    import importlib.util
    spec = importlib.util.spec_from_file_location("d4", HERE / "d4_low_energy.py")
    d4 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(d4)
    c_L1, c_L2 = d4.prefactors()
    row("E_L1 prefactor (eq:L:1 with eq:L:2's 1/(2k^2)), units (alpha/pi) I_eps", L1, c_L1)
    row("E_L2 prefactor (line 809), units (alpha/pi) I_eps", L2, c_L2)
    # E_L2^A: printed -(1/2) of E_L2's prefactor on [p^i p^2, [-h, p^i]] = +(1/2) on [p^i p^2, [h, p^i]] ... in
    # units (alpha/pi) I_eps: L2A * (-1) for the sign inside; ours: c_L2 * (-1/2) * (-1)
    row("E_L2^A prefactor of <[p1^i p1^2, [[Z alpha/r1]_eps, p1^i]]>, units (alpha/pi) I_eps", -L2A,
        sp.Rational(c_L2) * R(-1, 2) * (-1))

    H = ours["H_L1"]
    # H_L1 first form
    row("H_L1 en: Z[nabla^2 delta(r1) + nabla^2 delta(r2)], finite", R(5, 36), sym(H["en_nabla2delta"]["finite"]))
    row("H_L1 en: Z[nabla^2 delta(r1) + nabla^2 delta(r2)], lnLambda_eps", R(1, 12),
        sym(H["en_nabla2delta"]["lnLambda_eps"]))
    row("H_L1 ee: s1s2 q^2, finite (first form, -(-7/27))", R(7, 27), sym(H["ee_sigma1.sigma2_q^2"]["finite"]))
    row("H_L1 ee: s1s2 q^2, lnLambda_eps (first form, -(-1/9))", R(1, 9), sym(H["ee_sigma1.sigma2_q^2"]["lnLambda_eps"]))
    key = "ee_[q^2+4P1.P2-4(P1.q)(P2.q)/q^2]"
    row("H_L1 ee: [q^2 + 4P1.P2 - 4(P1.q)(P2.q)/q^2], finite (first form, -(-5/9))", R(5, 9), sym(H[key]["finite"]))
    row("H_L1 ee: [q^2 + 4P1.P2 - 4(P1.q)(P2.q)/q^2], lnLambda_eps (first form, -(-1/3))", R(1, 3),
        sym(H[key]["lnLambda_eps"]))
    # the whole ee kernel, from our exact-in-d expression at the d-independent parts (a second route)
    ee_exact = sym(H["ee_exact_in_d_over_alpha2_I_eps"])
    s1s2 = sp.Symbol("s1s2")
    printed_ns = (R(5, 9) + LNL / 3) * (qq + 4 * P1P2 - 4 * P1q * P2q / qq)
    ours_ns = sp.expand(ee_exact.coeff(s1s2, 0)) * (R(5, 18) + LNL / 6)
    row("H_L1 ee spin-independent kernel, the whole (finite + lnL)", sp.expand(printed_ns), sp.expand(ours_ns))
    # H_L1 final form
    E = H["en_rewritten"]
    row("H_L1 final: Z delta(r1)(E0 - V - p2^2/2), finite", R(-5, 9), sym(E["Zdelta(r1)(E0-V-p2^2/2)"]["finite"]))
    row("H_L1 final: Z delta(r1)(E0 - V - p2^2/2), lnLambda_eps", R(-1, 3),
        sym(E["Zdelta(r1)(E0-V-p2^2/2)"]["lnLambda_eps"]))
    row("H_L1 final: p1 Z delta(r1) p1, finite", R(5, 18), sym(E["p1 Zdelta(r1) p1"]["finite"]))
    row("H_L1 final: p1 Z delta(r1) p1, lnLambda_eps", R(1, 6), sym(E["p1 Zdelta(r1) p1"]["lnLambda_eps"]))
    row("H_L1 final: s1s2 q^2 (finite, lnL) as in the first form", R(7, 27) + LNL / 9,
        sym(H["ee_sigma1.sigma2_q^2"]["finite"]) + LNL * sym(H["ee_sigma1.sigma2_q^2"]["lnLambda_eps"]))
    row("H_L1 final: [q^2 + 4P1.P2 - ...] (finite, lnL) as in the first form", R(5, 9) + LNL / 3,
        sym(H[key]["finite"]) + LNL * sym(H[key]["lnLambda_eps"]))

    # delta j (line 798): not a row. Our script checks pointwise that i[H^(4), r_1] gives exactly this form
    # (d4_low_energy.json checks); typing it twice would not test anything.
    c = ours["checks"]
    dj_ok = c["delta j: i[-p^4/8, r^k] = -(1/2) p^k p^2 (d=3)"] and c[
        "delta j: i[orbit-orbit, r1^k] = -(alpha/2) W^{kj} p2^j (d=3)"]
    print(f"  note: delta j_1 (line 798) is the form our script checked pointwise as i[H^(4), r_1]: {dj_ok}")

    # E_L2^A: coefficient x operator vector over ([V,[p1^2,h]], Z alpha delta(r1)(E0 - V), p2 Z alpha delta(r1) p2)
    A = ours["E_L2_A"]
    cA = sym(A["finite"]) + LNL * sym(A["lnLambda_eps"])
    ours_vec = [cA * 1, cA * (-8 * sp.pi), cA * (4 * sp.pi)]
    pr_c = R(-5, 18) - LNL / 6
    pr_vec = [pr_c * (-1), pr_c * (8 * sp.pi), pr_c * (-4 * sp.pi)]
    for name, p, o in zip(["[V,[p1^2,[Z alpha/r1]_eps]]", "Z alpha delta^d(r1)(E0 - V)", "p2 Z alpha delta^d(r1) p2"],
                          pr_vec, ours_vec):
        row(f"E_L2^A: (alpha/pi) x {name}", sp.expand(p), sp.expand(o))

    # E_L2^B: the kernel
    B = ours["E_L2_B"]
    ours_B = sym(B["finite_alpha2"]) + LNL * sym(B["lnLambda_eps_alpha2"])
    br = (R(1, 2) * (P1P1 - 2 * P1P2 + P2P2) + P1P2 + qq / 4 + (P1q - P2q) ** 2 / qq + 2 * P1q * P2q / qq)
    pr_B = (R(20, 9) + R(4, 3) * LNL) * br
    pr_B, ours_B = sp.expand(pr_B), sp.expand(ours_B)
    row("E_L2^B kernel, finite part (alpha^2)", pr_B.coeff(LNL, 0), ours_B.coeff(LNL, 0))
    row("E_L2^B kernel, lnLambda_eps part (alpha^2)", pr_B.coeff(LNL, 1), ours_B.coeff(LNL, 1))

    n_eq = sum(r["result"] == "equal" for r in rows)
    print(f"{n_eq} of {len(rows)} rows equal")
    print("Not compared (not derived yet): E_L2^C (lines 841-848), the identity 2ph:to:3ph (lines 853-858), "
          "H_L2 (lines 861-871), E_L3 (lines 873-1045), LEtot2 (lines 1050-1075).")
    res = {"rows": rows, "n_equal": n_eq, "n_rows": len(rows),
           "source_check_missing": None if bad is None else [list(b) for b in bad],
           "source": "PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex",
           "ours": "d4_low_energy.json (pushed in 58d4c60 before this script existed)"}
    (HERE / "compare_d4.json").write_text(json.dumps(res, indent=1) + "\n")
    if n_eq != len(rows) or (bad is not None and bad):
        sys.exit(1)


if __name__ == "__main__":
    main()
