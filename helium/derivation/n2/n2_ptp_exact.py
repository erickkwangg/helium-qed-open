"""N2, run 6: exact values of the two radial integrals behind run 5's <p1 T p1>_0 (NOTES.md 7.2 and 8.7).

Exploratory (DEVIATIONS.md D-007). Exact computer algebra (SymPy). Item 3 of NOTES.md section 7.6 ("prove
<p1 T p1>_0 = Q18_0 - 1/486, an identity seen numerically").

Run 5 (n2_l3first_cross.py, ptp_ee) reduced <p1^i T^ij p1^j>_0 for 2^3S, T = PV(delta^ij/r^3 - 3 r^i r^j/r^5), r = r1 - r2,
to F1 + F2 with Psi = (R1s(r1) R2s(r2) - R2s(r1) R1s(r2))/sqrt2 and Psi_1 = d Psi/d r1:
    F1 = -int_0^inf r2^2 dr2 [-Psi_1(r2, r2)^2 + 2 int_r2^inf Psi_1(r1, r2)^2/r1 dr1],
    F2 = -(1/3) int_0^inf r^2 Psi_1(r, r)^2 dr,
and found F1 = Q18_0 and F2 = -1/486 to 1e-33 by quadrature. This script evaluates F1 and F2 exactly:
    F2 directly; F1 with the order of integration swapped, int_0^inf dr1 (1/r1) int_0^r1 r2^2 Psi_1^2 dr2 (the inner
    integral is elementary; the outer one is a regulated sum of Gamma functions, limit s -> 0, as for D in
    n2_l2a_cross.py),
and compares them with H2's exact leading-order Q18 (c1_parts.leading_values) and with -1/486.
What this proves: the two radial integrals of run 5's reduction are exactly Q18_0 and -1/486. It does not re-derive
the reduction itself (by parts in r1 and the angular average; run 5's docstring), nor YPP18's T5-T7.

Run: python helium/derivation/n2/n2_ptp_exact.py   (about 30 s)
"""

import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
sys.path.insert(0, str(HERE))
import c1_parts as cp  # noqa: E402  (H2: exact leading-order expectation values)
import n2_groups as ng  # noqa: E402  (operator symbols)


def regulated_outer(expr, r1, s):
    """int_0^inf expr dr1 for expr = sum c r1^j e^(-a r1) with integrable total but possibly divergent terms:
    sum c Gamma(s + j + 1)/a^(s + j + 1), limit s -> 0."""
    tot = 0
    for t in sp.Add.make_args(sp.expand(expr)):
        c, rest = t.as_independent(r1)
        pw, a = sp.Integer(0), sp.Integer(0)
        for f in sp.Mul.make_args(rest):
            if f == r1:
                pw += 1
            elif f.is_Pow and f.base == r1:
                pw += f.exp
            elif isinstance(f, sp.exp):
                a += -sp.expand(f.args[0] / r1)
            else:
                raise ValueError(f)
        tot += c * sp.gamma(s + pw + 1) / a ** (s + pw + 1)
    return sp.limit(tot, s, 0)


def f1_f2():
    r1, r2, s = sp.symbols("r1 r2 s", positive=True)
    R1 = lambda r: 2 * sp.exp(-r)
    R2 = lambda r: (1 - r / 2) * sp.exp(-r / 2) / sp.sqrt(2)
    P1 = (sp.diff(R1(r1), r1) * R2(r2) - sp.diff(R2(r1), r1) * R1(r2)) / sp.sqrt(2)
    diag = sp.integrate(sp.expand((r1**2 * P1**2).subs(r2, r1)), (r1, 0, sp.oo))
    F2 = sp.nsimplify(sp.simplify(-sp.Rational(1, 3) * diag))
    inner = sp.integrate(sp.expand(r2**2 * P1**2), (r2, 0, r1)) / r1
    F1 = sp.simplify(diag - 2 * regulated_outer(inner, r1, s))
    return F1, F2


def main():
    F1, F2 = f1_f2()
    q18 = cp.leading_values()["S"][ng.S["Q18"]]
    d1 = sp.simplify(F1 - q18)
    d2 = sp.simplify(F2 + sp.Rational(1, 486))
    lines = [
        "N2 run 6: exact values of run 5's radial integrals for <p1 T p1>_0 (2^3S). Exploratory (D-007). Exact (SymPy).",
        f"F1 = {F1} = {sp.N(F1, 30)}",
        f"Q18_0 (H2, c1_parts.leading_values) = {q18} = {sp.N(q18, 30)}",
        f"F1 - Q18_0 = {d1}",
        f"F2 = {F2};  F2 + 1/486 = {d2}",
        f"So <p1 T p1>_0 = F1 + F2 = Q18_0 - 1/486 exactly (given run 5's reduction): {d1 == 0 and d2 == 0}",
    ]
    text = "\n".join(lines) + "\n"
    print(text, end="")
    (HERE / "n2_ptp_exact_output.txt").write_text(text)


if __name__ == "__main__":
    main()
