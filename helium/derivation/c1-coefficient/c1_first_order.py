"""H2: the Z^5 coefficient c1^(7,1) of YPP23 eq:3, with what is known after run 2 (exploratory, D-003).

E^(7,1) (YPP23 eq:3, transcribed and checked in c1_parts.py as E71) is a sum of monomials in Z, E0, E4,
expectation values Q_i and the second-order term S_HR. Each factor X of scaling dimension k (c1_parts.DIM)
is expanded as X(Z) = Z^k (X0 + X1/Z + ...). The Z^5 coefficient of E^(7,1) is c1^(7,1) (YPP23 eq:18).
It needs X0 of every factor and X1 of every factor of a Z^6 (p = 6) monomial.

Known (this script's inputs):
  X0: exact, from c1_parts.leading_values() (hydrogenic_lo.py); for Q4, Q21, Q22, Q28 the exact
      leading-order values of pair_function.py (checked there by SymPy integration of the orbitals);
      for Q24 the exact value of gradient_pair_lo.py (0 for 2^3S, (128 ln 2 - 176)/2187 for 2^3P).
  X1: E0 -> E1 = <1/r12>_0 (exact); Q53 -> -E1/2 (exact, Hellmann-Feynman); Q1, Q3, Q11, Q12, Q15, Q21,
      Q22, Q4, Q28 -> the estimates (with uncertainties) printed in pair_function_output.txt.
  E4 -> E4_1 (run 3, breit_first_order.py: route B estimate, checked against route A and YP10's c_1);
  Q51 -> Q51_1 (run 3, q51_first_order.py: exactly 0 for 2^3S, an estimate for 2^3P; C4a's L = 0 rule);
  Qt57 -> Qt57_1 (run 3, qt57_first_order.py: cutoff-regularized 1/r1^4 without YPP23's ln Z part).
Not known yet (kept as a symbol): S_HR_1.
So the printed number is a PARTIAL sum. It is not comparable with YPP23 Table 2 until the symbols are known.
"""

import pathlib
import re
import sys

import sympy as sp
from sympy import Rational as R

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c1_parts as cp  # noqa: E402
import gradient_pair_lo as gp  # noqa: E402

Z = cp.Z
NAMES = {"Q1 = 4 pi delta(r1)": cp.Q1, "Q11 = 1/r1^2": cp.Q11, "Q3 = 4 pi delta(r1)/r2": cp.Q3,
         "Q12 = 1/(r1 r2)": cp.Q12, "Q15 = 1/(r1^2 r2)": cp.Q15, "Q21 = p2^2/r1^2": cp.Q21,
         "Q22 = p1 (1/r1^2) p1": cp.Q22, "Q4 = 4 pi delta(r1) p2^2": cp.Q4, "Q28 = p1^2 (1/r1) p2^2": cp.Q28}
E1 = {"S": R(137, 729), "P": R(1481, 6561)}


def read_pair_function_output():
    """{(state, symbol): (A0 exact, estimate, u)} from the committed pair_function_output.txt."""
    text = (HERE / "pair_function_output.txt").read_text()
    out = {}
    for state, st in (("3S", "S"), ("3P", "P")):
        block = text.split(f"== {state} ")[1].split("\n== ")[0]
        parts = re.split(r"\n  (?=\S)", block)
        for part in parts[1:]:
            name = part.splitlines()[0].strip()
            if name not in NAMES:
                continue
            a0 = re.search(r"A_0 = (\S+)", part).group(1)
            m = re.search(r"estimate (-?\d+\.\d+) \(u = ([\d.e+-]+)\)", part)
            out[(st, NAMES[name])] = (sp.Rational(a0), float(m.group(1)), float(m.group(2)))
    return out


def read_breit_output():
    """{state: (E4_1 estimate, u)} from the committed breit_first_order_output.txt (run 3)."""
    text = (HERE / "breit_first_order_output.txt").read_text()
    out = {}
    for state, st in (("3S", "S"), ("3P", "P")):
        m = re.search(rf"  {state}: E4_1 = (-?\d+\.\d+) \(u = ([\d.e+-]+)\)", text)
        out[st] = (float(m.group(1)), float(m.group(2)))
    return out


def read_estimate(fname, tag):
    """{state: (estimate, u)} from a run-3 output file; Q51_1 of 2^3S is exactly 0 ('all zero as rationals')."""
    text = (HERE / fname).read_text()
    out = {}
    for state, st in (("3S", "S"), ("3P", "P")):
        block = text.split(f"== {state} ")[1].split("\n== ")[0]
        m = re.search(rf"{tag} estimate (-?\d+\.\d+) \(u = ([\d.e+-]+)\)", block)
        if m:
            out[st] = (float(m.group(1)), float(m.group(2)))
        else:
            assert tag == "Q51_1" and state == "3S" and "all zero as rationals: True" in block, (fname, state)
            out[st] = (0, 0.0)
    return out


def z5_coefficient_symbolic():
    """Z^5 coefficient of E71 with X -> Z^k (X0 + X1/Z): a polynomial in the symbols X0, X1."""
    x0 = {s: sp.Symbol(f"{s}_0") for s in cp.SYMS}
    x1 = {s: sp.Symbol(f"{s}_1") for s in cp.SYMS}
    sub = {s: Z ** cp.DIM[s] * (x0[s] + x1[s] / Z) for s in cp.SYMS}
    e = sp.expand(cp.E71.subs(sub, simultaneous=True))
    top = sp.Poly(e, Z)
    assert top.degree() == 6
    c1 = sp.expand(e.coeff(Z, 5))
    # guard: each term of the Z^5 coefficient has at most one first-order factor X1
    for term in sp.Add.make_args(c1):
        assert sp.Poly(term, *x1.values()).total_degree() <= 1, term
    return c1, x0, x1


def main():
    print("H2 runs 2-3: c1^(7,1) (YPP23 eq:3) from leading-order values and first-order 1/Z coefficients.")
    print("Exploratory (D-003). PARTIAL: symbols are pieces not computed yet. Units: E^(7,1) = Z^6 (c0 + c1/Z + ...).")
    c1, x0, x1 = z5_coefficient_symbolic()
    pf_vals = read_pair_function_output()
    lo = cp.leading_values()
    for st, label in (("S", "2^3S"), ("P", "2^3P centroid")):
        vals0 = {x0[s]: v for s, v in lo[st].items()}
        vals0[x0[cp.Q24]] = gp.expectation("3S" if st == "S" else "3P", gp.k_q24)  # exact
        unc = {}
        vals1 = {x1[cp.E0]: E1[st], x1[cp.q["Q53"]]: -E1[st] / 2}
        for (st_, sym), (a0, est, u) in pf_vals.items():
            if st_ != st:
                continue
            if x0[sym] in vals0:
                assert vals0[x0[sym]] == a0, (sym, vals0[x0[sym]], a0)
            vals0[x0[sym]] = a0
            vals1[x1[sym]] = sp.Float(est, 15)
            unc[x1[sym]] = u
        # run 3: E4_1, the 1/Z coefficient of the Breit energy (breit_first_order.py, route B; an estimate)
        e41, u41 = read_breit_output()[st]
        vals1[x1[cp.E4]] = sp.Float(e41, 15)
        unc[x1[cp.E4]] = u41
        # run 3: Q51_1 (q51_first_order.py; exactly 0 for 2^3S) and Qt57_1 (qt57_first_order.py); estimates
        for sym, fname, tag in ((cp.Q51, "q51_first_order_output.txt", "Q51_1"),
                                (cp.Qt57, "qt57_first_order_output.txt", "Qt57_1")):
            v, u = read_estimate(fname, tag)[st]
            vals1[x1[sym]] = sp.Float(v, 15) if v != 0 else sp.Integer(0)
            if u:
                unc[x1[sym]] = u
        expr = sp.expand(c1.subs(vals0).subs(vals1))
        free = sorted(expr.free_symbols, key=str)
        const = expr.subs({f: 0 for f in free})
        # uncertainty: linear propagation of the estimates' u (conservative sum of absolute values)
        u_tot = sum(abs(float(sp.diff(c1.subs(vals0), s).subs(vals1).subs({f: 0 for f in free}))) * u
                    for s, u in unc.items())
        print()
        print(f"{label}:")
        print(f"  known part = {float(const):.9f}  (u = {u_tot:.1e} from the first-order estimates; the exact parts")
        print("               are exact; pi is kept exact until this float)")
        print("  plus the unknown pieces, with their exact coefficients:")
        for f in free:
            coef = sp.nsimplify(expr.coeff(f, 1).subs({g: 0 for g in free}), [sp.pi])
            print(f"    {sp.sstr(coef):>28s} * {f}   (= {float(coef):+.9f} * {f})")
        rest = sp.expand(expr - const - sum(expr.coeff(f, 1).subs({g: 0 for g in free}) * f for f in free))
        assert rest == 0, rest
    print()
    print("Included: Q24_0 (gradient_pair_lo.py, exact); E4_1, Q51_1, Qt57_1 (run 3). Missing (NOTES.md section 6):")
    print("S_HR_1 (first-order change of the second-order sum). Then the J-dependent terms for 2^3P_0, 2^3P_2.")


if __name__ == "__main__":
    main()
