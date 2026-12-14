"""H2 run 6: c0^(7,0) and c1^(7,0) of YPP23 eq:4 assembled from runs 1-6, with beta_L (and S_FS) as symbols.

Exploratory (D-003). Source: YPP23 = arXiv:2211.17062v1, eq:4 and E_sec (transcribed and mechanically read in
e70_parts.py, run 5). E^(7,0) = Z^6 (c0 + c1/Z + ...) (YPP23 eq:18). Each factor X of scaling dimension k
(e70_parts.DIM) is expanded as X(Z) = Z^k (X_0 + X_1/Z + ...); beta_L (k = 0) as beta_L0 + beta_L1/Z; the hydrogenic
constants B50 and C40 do not depend on Z. The Z^6 coefficient is c0, the Z^5 coefficient c1 (SymPy, exact in the
symbols). This script does no physics of its own: it reads the committed outputs of runs 1-6 (or recomputes exact
values with their functions) and inserts them.

Inputs (where each value comes from):
  X_0 exact: c1_parts.leading_values() (run 1: Q1, Q3, Q6T, Q7, Q11-Q16, Q18, Q53, Q62, E0, E4); Q24_0
      (gradient_pair_lo.py, run 2); Q4_0, Q21_0, Q22_0, Q28_0 (pair_function_output.txt, run 2); Q51_0, Qt57_0
      (q51/qt57_first_order_output.txt, run 3); S_HR_0 (s_hr_dl.s0_exact, run 4); Qt52_0
      (e70_lo_quadrature.exact_values, run 5).
  X_0 estimates: Q9, Q25, Q59, Q61, Qt55, Qt58, Qt60, Qt63 (e70_lo_quadrature_output.txt, run 5); S_R3_0
      (s_r3_lo_output.txt, this run).
  X_1 (first-order; p = 6 factors only): as in c1_first_order.py (E0_1 = <1/r12>_0 and Q53_1 = -E0_1/2 exact;
      pair-function estimates for Q1, Q3, Q11, Q12, Q15, Q21, Q22, Q4, Q28; E4_1, Q51_1, Qt57_1 from run 3);
      S_HR_1 (run 4; for 2^3P plus the orbit-orbit part T3_OO, as c1_71_result.py does).
  B50 = -21.55447 (YPP23 line 310; the hydrogenic two-loop coefficient, transcribed here; its Z^5 term equals YPP23's
      c1^(7,0)(2loop), checked in run 1).
Not known (kept as symbols): beta_L0, beta_L1 (the relativistic Bethe logarithm, YPP23 line 311: "defined as in
  Ref. yerokhin:22:bethe" = Eur. Phys. J. D 76, 1 (2022)); S_FS_0, S_FS_1 (S_FS = <H_fs^(5) R H_fs^(4)>).
Judgment (power counting, stated in the output): for 2^3S, S_FS = O(Z^4), so S_FS_0 = S_FS_1 = 0. Reason: the
  one-body spin-orbit operator (Z/4) sum_a r_a x p_a . sigma_a / r_a^3 (YPP23 eq. fs) annihilates the leading 1s2s
  function (both electrons are s waves; checked symbolically below), so it acts only on the first-order part of the
  wave function (one power of 1/Z), and the two-body spin-spin and spin-other-orbit parts are one power of Z lower
  than the one-body part (1/r^3 ~ Z^3 against Z/r_a^3 x p ~ Z^4). Every product in S_FS therefore carries at least
  Z^4 x Z^4 / Z^2 x Z^-2 or Z^4 x Z^3 / Z^2 x Z^-1 or Z^3 x Z^3 / Z^2 = Z^4. The resolvent stays O(Z^-2): H_fs keeps J
  and parity, and the only other even-parity state at E0, 1s2s 1S0, has J = 0, so no intermediate state is degenerate.
  (For 2^3P this fails: 1s2p 1P1 is degenerate with 2^3P1 at leading order; NOTES.md section 4f.)
For 2^3P the centroid needs S_FS_1, and Table 2 prints 2^3P_0 and 2^3P_2 only (they also need the non-log
  J-dependent terms of arXiv:1001.5116v2, NOTES 6 (c')), so 2^3P is assembled but not compared.
Comparison (2^3S only): YPP23 Table 2 (S5/S6-checked CSV) prints c0^(7,0) = -11.324577 (analytic, YPP23 eq:27) and
  c1^(7,0) = 0.3211(4) (a fit). Since beta_L is not computed yet, the script prints the beta_L0 and beta_L1 that
  these published numbers imply. Those are TARGETS for a later beta_L calculation, not results.
Uncertainty of the known part (an ESTIMATE): sum over the estimated inputs of |d c1/d X| u_X (linear, conservative).
"""

import csv
import pathlib
import re
import sys

import sympy as sp
from sympy import Rational as R

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))
import c1_71_result as c71  # noqa: E402
import c1_first_order as cfo  # noqa: E402
import c1_parts as cp  # noqa: E402
import e70_lo_quadrature as elq  # noqa: E402
import e70_parts as e70  # noqa: E402
import gradient_pair_lo as gp  # noqa: E402
import s_hr_dl as dl  # noqa: E402

Z = e70.Z
S = e70.S
CSV = HERE.parents[1] / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"
B50_VALUE = sp.Float("-21.55447", 15)  # YPP23 line 310
CONSTANTS = {S["B50"], S["C40"]}


def expansion():
    """(c0, c1, x0, x1): the Z^6 and Z^5 coefficients of E^(7,0) as polynomials in the X_0, X_1 symbols."""
    x0 = {s: sp.Symbol(f"{s}_0") for s in e70.SYMS if s not in CONSTANTS}
    x1 = {s: sp.Symbol(f"{s}_1") for s in e70.SYMS if s not in CONSTANTS}
    sub = {s: Z ** e70.DIM[s] * (x0[s] + x1[s] / Z) for s in x0}
    full = sp.expand(e70.E70.subs(S["Esec"], e70.ESEC))
    e = sp.expand(full.subs(sub, simultaneous=True))
    poly = sp.Poly(e, Z)
    assert poly.degree() == 6, poly.degree()
    c0, c1 = sp.expand(e.coeff(Z, 6)), sp.expand(e.coeff(Z, 5))
    for term in sp.Add.make_args(c0):
        assert not (term.free_symbols & set(x1.values())), term  # c0 has no first-order factor
    for term in sp.Add.make_args(c1):
        assert sp.Poly(term, *x1.values()).total_degree() <= 1, term  # at most one first-order factor
    return c0, c1, x0, x1


def read_lo_quadrature():
    """{(st, name): (value, u)} from e70_lo_quadrature_output.txt (run 5)."""
    text = (HERE / "e70_lo_quadrature_output.txt").read_text()
    out = {}
    for m in re.finditer(r"^\s+2\^3([SP]) (Q\w+)\s+=\s+(-?[\d.]+e[+-]\d+)\s+u ([\d.]+e[+-]\d+)", text, re.M):
        out[(m.group(1), m.group(2))] = (sp.Float(m.group(3), 15), float(m.group(4)))
    return out


def read_s_r3():
    out = {}
    for line in (HERE / "s_r3_lo_output.txt").read_text().splitlines():
        if line.startswith("  RESULT "):
            p = line.split()
            out[p[1][1]] = (sp.Float(p[3], 15), float(p[4]))
    return out


def read_exact(fname, tag):
    """{st: exact X_0} from a run-3 output line '  <tag> = <exact> ...' in each state block."""
    text = (HERE / fname).read_text()
    out = {}
    for state, st in (("3S", "S"), ("3P", "P")):
        block = text.split(f"== {state} ")[1].split("\n== ")[0]
        m = re.search(rf"{tag} = (.+?)(?: = | \()", block)
        out[st] = sp.sympify(m.group(1).strip(), locals={"log": sp.log})
    return out


def published(column):
    with open(CSV, newline="") as fh:
        rows = {(r["row"], r["column"]): r for r in csv.DictReader(fh)}
    c0 = rows[("c_0", column)]
    c1 = rows[("c_1", column)]
    return (float(c0["value"]), c0["printed"]), (float(c1["value"]), float(c1["uncertainty"]), c1["printed"])


def so_annihilates_s_waves():
    """SymPy: (r x p) f(|r|) = 0 for any radial f (so the one-body spin-orbit operator annihilates 1s2s)."""
    x, y, z = sp.symbols("x y z", real=True)
    f = sp.Function("f")
    rr = sp.sqrt(x**2 + y**2 + z**2)
    g = f(rr)
    grad = [sp.diff(g, v) for v in (x, y, z)]
    rv = (x, y, z)
    lx = [rv[(i + 1) % 3] * grad[(i + 2) % 3] - rv[(i + 2) % 3] * grad[(i + 1) % 3] for i in range(3)]
    return all(sp.simplify(c) == 0 for c in lx)


def values(st, x0, x1):
    """(vals0, vals1, unc): exact or estimated inputs for state st ('S' or 'P')."""
    state = "3" + st
    lo = cp.leading_values()[st]
    vals0 = {x0[s]: v for s, v in lo.items()}
    vals0[x0[S["Q24"]]] = gp.expectation(state, gp.k_q24)
    unc = {}
    E1 = cfo.E1[st]
    vals1 = {x1[e70.E0]: E1, x1[S["Q53"]]: -E1 / 2}
    for (st_, sym), (a0, est, u) in cfo.read_pair_function_output().items():
        if st_ != st:
            continue
        if x0[sym] in vals0:
            assert vals0[x0[sym]] == a0, (sym, vals0[x0[sym]], a0)
        vals0[x0[sym]] = a0
        vals1[x1[sym]] = sp.Float(est, 15)
        unc[x1[sym]] = u
    e41, u41 = cfo.read_breit_output()[st]
    vals1[x1[e70.E4]], unc[x1[e70.E4]] = sp.Float(e41, 15), u41
    for sym, fname, tag in ((S["Q51"], "q51_first_order_output.txt", "Q51_1"),
                            (S["Qt57"], "qt57_first_order_output.txt", "Qt57_1")):
        v, u = cfo.read_estimate(fname, tag)[st]
        vals1[x1[sym]] = sp.Float(v, 15) if v != 0 else sp.Integer(0)
        if u:
            unc[x1[sym]] = u
    vals0[x0[S["Q51"]]] = read_exact("q51_first_order_output.txt", "Q51_0")[st]
    vals0[x0[S["Qt57"]]] = read_exact("qt57_first_order_output.txt", "Qt57_0")[st]
    assert vals0[x0[S["Qt57"]]] == {"S": R(-67, 16), "P": R(-191, 48)}[st] + 4 * sp.log(2)
    vals0[x0[S["S_HR"]]] = dl.s0_exact(state)[0]
    sh = c71.s_hr_1()[state]
    s1, us1 = sh[0], sh[1]
    if sh[2]:  # 2^3P: add the orbit-orbit part of T3 (oo_t3_3p.py), as c1_71_result.py does
        t, ut = c71.t3_oo()
        s1, us1 = s1 + t, us1 + ut
    vals1[x1[S["S_HR"]]], unc[x1[S["S_HR"]]] = sp.Float(s1, 15), us1
    vals0[x0[S["Qt52"]]] = elq.exact_values()[st]["Qt52"]
    quad = read_lo_quadrature()
    for name in ("Q9", "Q25", "Q59", "Q61", "Qt55", "Qt58", "Qt60", "Qt63"):
        v, u = quad[(st, name)]
        vals0[x0[S[name]]], unc[x0[S[name]]] = v, u
    v, u = read_s_r3()[st]
    vals0[x0[S["S_R3"]]], unc[x0[S["S_R3"]]] = v, u
    return vals0, vals1, unc


def eq3_selfcheck(vals0, vals1, x0, x1):
    """Regression check of the input collection: the same X_0, X_1 inserted into YPP23 eq:3 (c1_parts.E71) must give
    run 4's c1^(7,1) (c1_71_result_output.txt: 2^3S, 2^3P centroid)."""
    assert all(s in x0 for s in cp.SYMS), [s for s in cp.SYMS if s not in x0]
    sub = {s: Z ** cp.DIM[s] * (x0[s] + x1[s] / Z) for s in cp.SYMS}
    e = sp.expand(cp.E71.subs(sub, simultaneous=True))
    c1 = sp.expand(e.coeff(Z, 5)).subs({**vals0, **vals1})
    return float(c1)


def run4_c1_71():
    text = (HERE / "c1_71_result_output.txt").read_text()
    out = {}
    for label, st in (("2^3S:", "S"), ("2^3P centroid:", "P")):
        m = re.findall(rf"{re.escape(label)} known part .*?c1\^\(7,1\) = (-?[0-9.]+)", text)
        out[st] = float(m[-1])
    return out


def split(expr, unknown):
    """expr = const + sum coef_i * unknown_i (checked); returns (const, {unknown: coef})."""
    expr = sp.expand(expr)
    zero = {f: 0 for f in unknown}
    const = expr.subs(zero)
    coefs = {f: sp.expand(expr.coeff(f, 1).subs(zero)) for f in unknown}
    rest = sp.expand(expr - const - sum(c * f for f, c in coefs.items()))
    assert rest == 0, rest
    return const, coefs


def main():
    print("H2 run 6: c0^(7,0) and c1^(7,0) (YPP23 eq:4) from runs 1-6; beta_L and S_FS kept as symbols.")
    print("Exploratory (D-003). Our numbers are exact or ESTIMATES (labelled); implied values are TARGETS.")
    c0, c1, x0, x1 = expansion()
    print(f"1. One-body spin-orbit annihilates s waves ((r x p) f(r) = 0, SymPy): {so_annihilates_s_waves()}")
    print("   => for 2^3S, S_FS = O(Z^4) (judgment, module docstring): S_FS_0 = S_FS_1 = 0 there.")
    unknown_syms = [x0[S["betaL"]], x1[S["betaL"]], x0[S["S_FS"]], x1[S["S_FS"]]]
    for st, label, column in (("S", "2^3S", "2^3S E(7,0)/Z^6"), ("P", "2^3P centroid", None)):
        vals0, vals1, unc = values(st, x0, x1)
        vals0[sp.Symbol("B50")] = B50_VALUE
        sub = {**vals0, **vals1}
        sub = {k: v for k, v in sub.items() if k not in unknown_syms}
        e0 = sp.expand(c0.subs(S["B50"], B50_VALUE).subs(sub))
        e1 = sp.expand(c1.subs(S["B50"], B50_VALUE).subs(sub))
        left = (e0.free_symbols | e1.free_symbols) - set(unknown_syms)
        assert not left, left
        k0, co0 = split(e0, unknown_syms)
        chk = eq3_selfcheck(vals0, vals1, x0, x1)
        print(f"   self-check: the same inputs in eq:3 give c1^(7,1) = {chk:.6f}; run 4/5 (c1_71_result_output.txt):"
              f" {run4_c1_71()[st]:.6f}")
        assert abs(chk - run4_c1_71()[st]) < 1e-6
        k1, co1 = split(e1, unknown_syms)
        # uncertainty of the known part of c1 (linear): only estimated inputs carry u
        base = sp.expand(c1.subs(S["B50"], B50_VALUE))
        u1 = 0.0
        for s, u in unc.items():
            d = sp.diff(base, s).subs(sub).subs({f: 0 for f in unknown_syms})
            u1 += abs(float(d)) * u
        print()
        print(f"2. {label}")
        print(f"   c0^(7,0) = {sp.N(k0, 12)} (known part; every input exact)"
              + "".join(f" + ({sp.nsimplify(c, [sp.pi])}) {f}" for f, c in co0.items() if c != 0))
        print(f"   c1^(7,0) = {float(k1):.9f} (known part, u = {u1:.1e}, an ESTIMATE)"
              + "".join(f" + ({sp.N(c, 10)}) {f}" for f, c in co1.items() if c != 0))
        # the p = 5 part alone (leading-order values only) and the p = 6 part (first-order values)
        p5 = sp.expand(sum(t for t in sp.Add.make_args(c1) if not (t.free_symbols & set(x1.values()))))
        p5v = sp.expand(p5.subs(S["B50"], B50_VALUE).subs(sub))
        k5, co5 = split(p5v, unknown_syms)
        assert all(c == 0 for c in co5.values())
        print(f"   of which the Z^5 terms (leading-order values, 21 terms incl. S_R3): {float(k5):.9f};"
              f" the first-order part of the Z^6 terms: {float(k1 - k5):.9f}")
        cb = {k: float(co1[f]) for k, f in (("C1B0", x0[S["betaL"]]), ("C1B1", x1[S["betaL"]]),
                                              ("C1FS", x1[S["S_FS"]]))}
        print(f"  RESULT 3{st} K0 {float(k0):.14f} CB0 {float(co0[x0[S['betaL']]]):.14f} K1 {float(k1):.12f} U1 {u1:.3e}"
              + "".join(f" {k} {v:.14f}" for k, v in cb.items()))
        if column:
            (p0, p0s), (p1, pu1, p1s) = published(column)
            q10, q11 = vals0[x0[S["Q1"]]], vals1[x1[S["Q1"]]]
            b0 = (p0 - float(k0)) / float(co0[x0[S["betaL"]]])
            b1 = (p1 - float(k1) - float(co1[x0[S["betaL"]]]) * b0) / float(co1[x1[S["betaL"]]])
            ub1 = (pu1 + u1) / abs(float(co1[x1[S["betaL"]]]))
            print(f"   YPP23 Table 2: c0 = {p0s} (analytic, eq:27), c1 = {p1s} (fit). With S_FS = 0 (judgment above):")
            print(f"     beta_L0 implied by c0: {b0:.6f}   (TARGET; coefficient Q1_0/(2 pi), Q1_0 = {q10})")
            print(f"     beta_L1 implied by c1 and that beta_L0: {b1:.4f} (+- {ub1:.4f} from the published 4e-4 and"
                  f" our u; TARGET; Q1_1 = {float(q11):.9f})")
            print(f"     i.e. the beta_L part of c1 must be {p1 - float(k1):+.5f} for agreement")
    print()
    print("Still needed for c1^(7,0): beta_L0 and beta_L1 (relativistic Bethe logarithm, both states); S_FS_1 (2^3P);")
    print("for 2^3P_0 and 2^3P_2 the non-log J-dependent terms (arXiv:1001.5116v2; NOTES 6 (c')).")


if __name__ == "__main__":
    main()
