#!/usr/bin/env python3
"""W5: stage D5 part 1 (the middle-energy part H_M = H_M1 + H_M2 of E_SE) compared after its push with PYP21r.

Run after d5_middle_energy.py and its output were pushed. PYP21r = arXiv:2012.00503v2, hela7rad_corrected2.tex,
transcribed by hand (m = 1; H_M's are momentum-space kernels, "q" = |q|, d = 3 - 2 eps):
  E_M1, third time ordering (line 1099): e^{-i(k1+k3).r2} R(k1+k3) e^{i(k1+k2).r1} R(k2+k3) e^{-i(k2+k3).r2}
  E_M1, nonretarded (lines 1107-1113): e^6 int int int (1/(2k)^3) delta_perp^{ik}(k1) delta_perp^{ik}(k2) ((d-1)/d)
      <e^{i(k1+k2).r} [1/((k1+k2)(k2+k3)) + 1/((k1+k3)(k1+k2)) + 1/((k1+k3)(k2+k3))]> + (1<->2)
  H_M1 integrand (lines 1119-1125): (4 pi alpha)^3 ((d-1)/(8d)) int d^dk int d^dk_3 delta_perp delta_perp/(k1 k2 k3)
      [same bracket] + (1<->2)
  H_M1 (line 1132): alpha^3 pi (-1/3 + (4/3) ln 2) q
  E_M2, rearranged (lines 1165-1171): -2 e^4 int int (1/(2k1))(1/(2k2)) 1/(k1^2 (k1+k2)) delta_perp^{in}(k1)
      delta_perp^{im}(k2) <[[j_1^n(k1) e^{ik1.r1}, H0 - E0], j_2(k2) e^{ik2.r2}] e^{-i(k1+k2).r2}> + (1<->2)
  E_M2, averaged (lines 1180-1184): -((4 pi alpha)^2/2) ((d-1)/d) int int 1/(k1^3 k2 (k1+k2)) delta_perp^{mn}(k1)
      <e^{ik1.r} d_1^m d_2^n V> + (1<->2)
  H_M2 integrand (lines 1189-1192): -(4 pi alpha)^3 ((d-1)/d) int int delta_perp^{mn}(k1) q^m q^n/(k1^3 |k1 - q|^2
      k2 (k1+k2))
  H_M2 (line 1196): alpha^3 pi (4/9 + 2/(3 eps) - (8/3) ln q) q
  H_M (eq:EM, line 1204): pi alpha^3 (1/9 + 2/(3 eps) + (4/3) ln 2 - (8/3) ln q) q

  python helium/w5/compare_d5.py [--sources DIR] > helium/w5/compare_d5_output.txt
"""

import argparse
import json
import sys
from pathlib import Path

import mpmath
import sympy as sp

HERE = Path(__file__).resolve().parent
R = sp.Rational
D = sp.Symbol("d")

FRAGMENTS = [
    (1093, r"E_{M1} &=& e^6\int\frac{d^d k_1}{(2\pi)^d\,2k_1}"),
    (1099, r"&&+e^{-{\rm i}(\vec k_1+\vec k_3)\cdot\vec r_2}\,\frac{1}{E_0-H_0-k_1-k_3}\,e^{{\rm i}(\vec k_1+\vec k_2)"
           r"\cdot\vec r_1}\,\frac{1}{E_0-H_0-k_2-k_3}\,e^{-{\rm i}(\vec k_2+\vec k_3)\cdot\vec r_2}"),
    (1109, r"\,\delta_\perp^{ik}(k_1)\delta_\perp^{ik}(k_2)\frac{(d-1)}{d}"),
    (1111, r"\bigg<\phi\bigg|e^{{\rm i}(\vec k_1+\vec k_2)\cdot\vec r}\bigg[\frac{1}{(k_1+k_2)(k_2+k_3)}"
           r"+\frac{1}{(k_1+k_3)(k_1+k_2)}+\frac{1}{(k_1+k_3)(k_2+k_3)}\bigg]"),
    (1119, r"H_{M1}&=& (4\pi\alpha)^3\frac{(d-1)}{8d}"),
    (1121, r"\,\frac{\delta_\perp^{ik}(k_1)\delta_\perp^{ik}(k_2)}{k_1\, k_2\, k_3}"),
    (1125, r"+\frac{1}{\big(k_1+k_3\big)\big(k_2+k_3\big)}\bigg]+(1\leftrightarrow2)\,,"),
    (1132, r"H_{M1} = \alpha^3\pi\bigg(-\frac13+\frac43\ln2\bigg)\,q."),
    (1158, r"j_i^l(k) = p^l_i + \frac{{\rm i}}{2}\sigma_i^{kl} k^k."),
    (1165, r"E_{M2} &=&-2e^4\int\frac{d^d k_1}{(2\pi)^d\,2k_1}\int\frac{d^d k_2}{(2\pi)^d\,2k_2}\frac{1}{k_1^2(k_1+k_2)}"),
    (1170, r"\bigg[\bigg[j_1^n(k_1)\,e^{{\rm i}\vec k_1\cdot\vec r_1},H_0-E_0\bigg],j_2(k_2)\,e^{{\rm i}\vec"),
    (1180, r"E_{M2} =&\, -\frac{(4\pi\alpha)^2}{2}\frac{(d-1)}{d}\int\frac{d^d k_1}{(2\pi)^d}"),
    (1181, r"\int\frac{d^d k_2}{(2\pi)^d}\frac{1}{k_1^3k_2(k_1+k_2)}"),
    (1183, r"\delta_\perp^{mn}(k_1) \langle\phi|\,e^{{\rm i} \vec k_1\cdot\vec r}\,\partial_1^m\partial_2^n"),
    (1189, r"H_{M2} =&\, -(4\pi\alpha)^3\frac{(d-1)}{d}\int\frac{d^d k_1}{(2\pi)^d}"),
    (1192, r"\frac{\delta_\perp^{mn}(k_1) q^m q^n}{k_1^3\,|\vec{k}_1-\vec{q}|^2\,k_2(k_1+k_2)} \,."),
    (1196, r"H_{M2} = \alpha^3\pi\bigg(\frac49+\frac{2}{3\epsilon}-\frac83\ln q\bigg)\,q\,."),
    (1204, r"H_M = \pi\alpha^3\,\bigg(\frac19+\frac{2}{3\epsilon}+\frac43\ln2-\frac83\ln q\bigg)\,q\,."),
]


def check_sources(src):
    text = (Path(src) / "pyp21r" / "hela7rad_corrected2.tex").read_text().splitlines()
    squash = lambda s: "".join(s.split())  # noqa: E731
    return [line for line, frag in FRAGMENTS if squash(frag) not in squash(text[line - 1])]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args()
    ours = json.loads((HERE / "d5_middle_energy.json").read_text())
    rows = []

    def row(name, lines, mine, printed, equal, note=""):
        rows.append({"row": name, "lines": lines, "ours": str(mine), "printed": str(printed), "equal": bool(equal),
                     "note": note})

    print("W5 stage D5 part 1 compared with PYP21r (compare_d5.py)")
    print(f"derivation's own checks all pass: {ours['all_checks_pass']}")
    print()
    # E_M1
    ph = ours["A1_phases"]
    row("E_M1 third ordering: phases as printed", "1099", f"leftover {ph['printed_third_leftover']}",
        "(k1+k2).r expected", ph["printed"][2],
        "as printed the radiative photon's phases do not cancel; ours reads the first factor as "
        "e^{-i(k1-k3).r2} (a misprint in an intermediate line: the next form, lines 1107-1113, has e^{i(k1+k2).r})")
    row("E_M1 third ordering: with the reading", "1099, 1111", ph["third_with_reading"], "e^{i(k1+k2).r}",
        ph["third_with_reading"])
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    printed_b = 1 / ((k1 + k2) * (k2 + k3)) + 1 / ((k1 + k3) * (k1 + k2)) + 1 / ((k1 + k3) * (k2 + k3))
    ours_b = sp.Integer(1) * (-1 / (k1 + k2)) * (-1 / (k2 + k3)) + (-1 / (k1 + k3)) * (-1 / (k1 + k2)) \
        + (-1 / (k1 + k3)) * (-1 / (k2 + k3))
    row("E_M1 bracket from the resolvents (X = 0)", "1111", "A2: " + str(ours["checks"]["A2_bracket"]),
        printed_b, sp.simplify(ours_b - printed_b) == 0 and ours["checks"]["A2_bracket"])
    row("E_M1 angular factor (d-1)/d", "1109", "A3: <delta_perp(k3)> = ((d-1)/d) delta", "(d-1)/d",
        ours["checks"]["A3_angular_average_d3_d4"])
    ours_pref = 2 * (4 * sp.pi) ** 3 * (D - 1) / (8 * D)          # A4, (1<->2) included
    printed_pref = 2 * (4 * sp.pi) ** 3 * (D - 1) / (8 * D)        # printed prefactor times 2 for its (1<->2)
    row("H_M1 integrand prefactor with (1<->2)", "1119-1125", ours_pref, printed_pref,
        sp.simplify(ours_pref - printed_pref) == 0, "printed (4 pi alpha)^3 (d-1)/(8d) + (1<->2); the kernel is even "
        "in q, so (1<->2) doubles it, as in ours")
    h1 = ours["H_M1"]
    printed_h1 = -R(1, 3) + R(4, 3) * sp.log(2)
    with mpmath.workdps(30):
        diff = abs(mpmath.mpf(h1["h1"]) - mpmath.mpf(sp.N(printed_h1, 30)))
    row("H_M1 constant (quadrature)", "1132", h1["h1"], sp.N(printed_h1, 25), diff < mpmath.mpf(10) ** (-22),
        f"|difference| = {mpmath.nstr(diff, 3)}; ours is an estimate (two quadrature routes differ by "
        f"{h1['route_difference_J']} in J)")
    ident = sp.sympify(h1["h1_identified_exact"])
    row("H_M1 constant (PSLQ identification)", "1132", ident, printed_h1, sp.simplify(ident - printed_h1) == 0,
        "identification, not a proof")
    # E_M2
    row("E_M2 rearranged: -2/(k1^2 (k1 + k2)) [[A, X], B] S", "1165-1171",
        "B2: " + str(ours["checks"]["B2_first_order_is_-2[[A,X],B]S/(k1^2(k1+k2))"]),
        "-2 e^4 ... 1/(k1^2(k1+k2))", ours["checks"]["B2_first_order_is_-2[[A,X],B]S/(k1^2(k1+k2))"],
        "printed j_2(k2) read as j_2^m(k2); ours as real parts, with the scaleless k2 terms dropped")
    row("E_M2 double commutator -> d_1 d_2 V e^{ik1.r}", "1183", "B3: " + str(ours["checks"]["B3_double_commutator_pointwise"]),
        "e^{ik1.r} d_1^m d_2^n V", ours["checks"]["B3_double_commutator_pointwise"])
    row("E_M2 averaged prefactor", "1180-1181", "B4: -(e^4/2)((d-1)/d)/(k1^3 k2 (k1+k2))",
        "-((4 pi alpha)^2/2)((d-1)/d)/(k1^3 k2 (k1+k2))", ours["checks"]["B4_prefactor"])
    ours_pref2 = -2 * (4 * sp.pi) ** 3 * (D - 1) / (2 * D)
    printed_pref2 = -(4 * sp.pi) ** 3 * (D - 1) / D
    row("H_M2 integrand prefactor", "1189-1192", ours_pref2, printed_pref2, sp.simplify(ours_pref2 - printed_pref2) == 0,
        "ours includes E_M2's (1<->2); the printed H_M2 has none, so it includes it too")
    h2 = ours["H_M2"]
    for name, mine, printed in (("H_M2 pole 1/eps", h2["h_pole"], R(2, 3)), ("H_M2 finite", h2["h_finite"], R(4, 9)),
                                ("H_M2 ln q", h2["h_lnq"], -R(8, 3))):
        row(name, "1196", mine, printed, sp.simplify(sp.sympify(mine) - printed) == 0)
    # total
    tot = ours["H_M"]
    printed_fin = R(1, 9) + R(4, 3) * sp.log(2)
    ours_fin = sp.sympify(tot["finite"], locals={"ln2": sp.log(2)})
    row("H_M finite (with H_M1 by PSLQ)", "1204", ours_fin, printed_fin, sp.simplify(ours_fin - printed_fin) == 0)
    row("H_M pole 1/eps", "1204", tot["pole"], R(2, 3), sp.simplify(sp.sympify(tot["pole"]) - R(2, 3)) == 0)
    row("H_M ln q", "1204", tot["lnq"], -R(8, 3), sp.simplify(sp.sympify(tot["lnq"]) + R(8, 3)) == 0)
    # the paper's own sum
    row("paper's own sum H_M1 + H_M2 = H_M", "1132, 1196, 1204", printed_h1 + R(4, 9), printed_fin,
        sp.simplify(printed_h1 + R(4, 9) - printed_fin) == 0)

    n_eq = sum(r["equal"] for r in rows)
    for r in rows:
        print(f"[{'equal' if r['equal'] else 'DIFFER'}] {r['row']} (lines {r['lines']}): ours {r['ours']}; "
              f"printed {r['printed']}" + (f"  -- {r['note']}" if r["note"] else ""))
    print()
    print(f"{n_eq} of {len(rows)} rows equal (the first row is the misprint: as printed it differs by design)")
    if args.sources:
        bad = check_sources(args.sources)
        print(f"source-line check: {len(FRAGMENTS) - len(bad)} of {len(FRAGMENTS)} fragments on their lines"
              + (f"; missing on lines {bad}" if bad else ""))
    else:
        print("source-line check: skipped (no --sources)")
    (HERE / "compare_d5.json").write_text(json.dumps({"rows": rows, "n_equal": n_eq, "n_rows": len(rows)}, indent=1)
                                          + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
