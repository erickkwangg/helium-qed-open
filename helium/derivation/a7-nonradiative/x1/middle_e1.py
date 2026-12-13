"""Task X1, step 2: three-body terms of the middle-energy triple retardation H_1 (exploratory).

E_1^nn = e^2 int d^dk/((2pi)^d 2k^5) delta_perp^ij(k) <[[A, H], [H, [H, B]]]>,
A = p1^i e^{ik.r1}, B = p2^j e^{-ik.r2}, with the exponentials kept whole and k integrated over
all of R^d in dimensional regularization (the region k ~ m alpha). Same identity and kernel
algebra as step 1 (low_energy.py); the three-body part has one nuclear potential (electron 2),
one e-e Coulomb potential and one kinetic energy.

Symmetrization: <A(H-E)^3 B> + <B(H-E)^3 A> = <DC> holds for expectation values only, so the
operator DC (A on electron 1) is not symmetric under 1<->2: it splits the single-commutator
structure b3 unequally between the nucleus at electron 2 and at electron 1. The coefficient of
the form "X(nucleus at 2) + (1<->2)" is therefore taken from (DC_1 + DC_2)/2, DC_2 being the
mirror operator (A on electron 2), exactly as PYP20 writes "+(1<->2)" and as low_energy.py does.
Both give the same expectation value for any state whose |phi|^2 is symmetric under 1<->2.
b1 and b2 come out the same in both orientations; b3 does not (see middle_e1_output.txt).

The k integral: after the polarization sum and dropping the terms linear in P (real wave
functions), the integrand is a polynomial in K = |k|, k.Q and k.s over K^5 |k - Q|^2. The k.s
dependence (degree <= 2) is tensor-reduced, k.Q = (K^2 + Q^2 - |k-Q|^2)/2, and the scalar
integrals are the standard massless one-loop formula

  int d^dk/(2pi)^d K^(-a) |k-Q|^(-b)
     = Q^(d-a-b) Gamma((a+b-d)/2) Gamma((d-a)/2) Gamma((d-b)/2)
       / [(4pi)^(d/2) Gamma(a/2) Gamma(b/2) Gamma(d-(a+b)/2)],

each divided by (4pi)^eps Gamma(1+eps) as in step 1. The result is written in the structures
b1, b2, b3 of low_energy.py, in units of alpha^3/m^3, with ln q = ln Q.

Run:  python3 middle_e1.py   (writes middle_e1_output.txt next to this file)
"""

import pathlib
import sys

import sympy as sp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dimreg  # noqa: E402
import kernels as kn  # noqa: E402
from kernels import K, comm, op, vec  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
eps = dimreg.eps
e1, e2, n, Q, s = (vec(x) for x in ("e1", "e2", "n", "Q", "s"))
QQ, sQ, ss = kn.dot_symbol("Q", "Q"), kn.dot_symbol("s", "Q"), kn.dot_symbol("s", "s")
nQ, ns = kn.dot_symbol("n", "Q"), kn.dot_symbol("n", "s")
kQ, ks, D2 = sp.symbols("kQ ks D2")  # k.Q, k.s, |k-Q|^2
lnq = sp.Symbol("lnq")
IDM1 = sp.Symbol("IDM1")  # 1/(d-1), kept as a symbol until the eps expansion

# PYP20 (arXiv:2004.12728v2) lines 675-678, for comparison only.
PYP20_H1 = {
    "b1": -sp.Rational(4, 5) - sp.Rational(4, 15) / eps + sp.Rational(8, 15) * sp.log(2)
    + sp.Rational(8, 15) * lnq,
    "b2": sp.Rational(16, 15) + sp.Rational(16, 15) / eps - sp.Rational(32, 15) * sp.log(2)
    - sp.Rational(32, 15) * lnq,
    "b3": -sp.Rational(2, 15) + sp.Rational(14, 15) / eps - sp.Rational(28, 15) * sp.log(2)
    - sp.Rational(28, 15) * lnq,
}


def kernel_orientation(a_el, b_el, sign):
    """Polarization-summed, P-reduced three-body (VN2) kernel of the double commutator."""
    q = Q - n.scale(sign * K)
    A = op((("P", a_el, e1), ("X", a_el, n.scale(K))))
    B = op((("P", b_el, e2), ("X", b_el, n.scale(-K))))
    H = op((("T",),), (("VN2",),), (("VeeNoFactor", q),))
    dc = comm(comm(A, H), comm(H, comm(H, B)))
    p1_in = vec("P1") - Q.scale(sp.Rational(1, 2))
    p2_in = vec("P2") - (s - Q).scale(sp.Rational(1, 2))
    total = sp.Integer(0)
    for c, w in dc:
        if kn.count(w, "VN2") == 1 and kn.count(w, "VeeNoFactor") == 1 and kn.count(w, "T") == 1:
            f, _, _ = kn.word_kernel(w, p1_in, p2_in)
            total += c * f
    total = kn.polarization_sum(sp.expand(total))
    total = kn.drop_linear_P(total)
    return total  # to be divided by |Q - sign*k|^2


def f_d(a, b, dim):
    """Scalar integral int d^dk/(2pi)^d K^-a |k-Q|^-b divided by Q^(d-a-b)."""
    a, b = sp.sympify(a), sp.sympify(b)
    if b <= 0 and b % 2 == 0:
        return sp.Integer(0)  # scaleless (polynomial in |k-Q|^2 times K^-a): zero
    if a <= 0 and a % 2 == 0:
        return sp.Integer(0)
    return (sp.gamma((a + b - dim) / 2) * sp.gamma((dim - a) / 2) * sp.gamma((dim - b) / 2)
            / ((4 * sp.pi) ** (dim / 2) * sp.gamma(a / 2) * sp.gamma(b / 2)
               * sp.gamma(dim - (a + b) / 2)))


def integrate(kernel_expr, sign):
    """int d^dk/((2pi)^d 2 K^5) kernel / |Q - sign k|^2, normalized, expanded to O(eps^0)."""
    if sign != 1:
        # orientation 2: |Q + k|^2; substitute k -> -k (the measure and K are even)
        kernel_expr = kernel_expr.subs({nQ: -nQ, ns: -ns})
    expr = sp.expand(kernel_expr)
    # n.Q = kQ/K, n.s = ks/K
    expr = sp.expand(expr.subs({nQ: kQ / K, ns: ks / K}))
    expr = sp.expand(expr / (2 * K**5))  # the 1/(2k^5) of the formula; 1/D2 kept implicit
    # tensor reduction in ks (degree <= 2), with F the rest of the integrand
    poly = sp.Poly(expr, ks)
    assert poly.degree() <= 2, poly.degree()
    red = sp.Integer(0)
    for (deg,), coeff in poly.terms():
        if deg == 0:
            red += coeff
        elif deg == 1:
            red += sQ / QQ * kQ * coeff
        else:
            # int k^i k^j F = A1 delta^ij + A2 Q^i Q^j
            a1 = (K**2 * coeff - kQ**2 / QQ * coeff) * IDM1
            a2 = (kn.d * kQ**2 / QQ * coeff - K**2 * coeff) * IDM1 / QQ
            red += a1 * ss + a2 * sQ**2
    red = sp.expand(red.subs(kQ, (K**2 + QQ - D2) / 2))
    # now a sum of c * K^m * D2^j; the integrand is that over D2 (from the Coulomb factor)
    dim = 3 - 2 * eps
    groups = {}
    for term in sp.Add.make_args(red):
        c, m = term.as_coeff_exponent(K)
        c, j = c.as_coeff_exponent(D2)
        assert not c.has(K) and not c.has(D2), term
        groups[(m, j)] = groups.get((m, j), 0) + c
    out = sp.Integer(0)
    norm = (4 * sp.pi) ** eps * sp.gamma(1 + eps)
    cache = {}
    for (m, j), coeff in groups.items():
        a = -m          # K^m = K^(-a)
        b = 2 - 2 * j   # D2^(j-1) = |k-Q|^(-b)
        key = (a, b)
        if key not in cache:
            val = f_d(a, b, dim)
            if val == 0:
                cache[key] = sp.Integer(0)
            else:
                # Q^(d-a-b) = Q^(3-a-b) * exp(-2 eps lnq); QQ = Q^2
                ser = sp.series(val * sp.exp(-2 * eps * lnq) / norm, eps, 0, 1).removeO()
                cache[key] = (sp.expand(ser), 3 - a - b)
        if cache[key] == 0:
            continue
        ser, power = cache[key]
        coeff_d = sp.expand(coeff).subs(IDM1, 1 / (kn.d - 1))
        # coefficients can depend on d (tensor reduction): expand them in eps too
        term = sp.series(coeff_d.subs(kn.d, dim) * ser, eps, 0, 1).removeO()
        out += sp.expand(term) * QQ ** sp.Rational(power, 2)
    return sp.expand(out)


def decompose(R):
    """R (with QQ powers) -> coefficients of b1, b2, b3 (units of V_N(s) alpha^2)."""
    num = sp.expand(R * QQ**2)
    num = sp.expand(sp.powsimp(num))
    c1 = -num.coeff(ss).coeff(QQ, 1)
    c2 = -num.coeff(sQ, 2).coeff(QQ, 0)
    c3 = num.coeff(sQ, 1).coeff(QQ, 1)
    rest = sp.simplify(sp.expand(num + c1 * ss * QQ + c2 * sQ**2 - c3 * sQ * QQ))
    return {"b1": sp.expand(c1), "b2": sp.expand(c2), "b3": sp.expand(c3)}, rest


def main():
    lines = []
    out = lines.append
    out("Task X1, step 2: three-body terms of the middle-energy triple retardation H_1 (exploratory, D-001)")
    out("Coefficients of b1, b2, b3 (as in low_energy_output.txt), units alpha^3/m^3; lnq = ln q.")
    out("Derived here; PYP20's printed values (lines 675-678) shown for comparison.")
    out("")
    results = []
    for (a_el, b_el, sign) in ((1, 2, +1), (2, 1, -1)):
        ker = kernel_orientation(a_el, b_el, sign)
        R = integrate(ker, sign)
        # prefactor: e^2 (4 pi alpha for the Coulomb kernel) = 16 pi^2 alpha^2
        coeffs, rest = decompose(16 * sp.pi**2 * R)
        results.append((coeffs, rest))
        out(f"orientation A on electron {a_el}: " + ", ".join(
            f"{k} = {sp.simplify(coeffs[k])}" for k in ("b1", "b2", "b3")) + f"; other structures: {rest}")
    # E_1 = (1/2) [orientation 1 + orientation 2] (both equal after the k integral, see NOTES.md)
    coeffs = {k: sp.expand((results[0][0][k] + results[1][0][k]) / 2) for k in ("b1", "b2", "b3")}
    rest = sp.simplify(results[0][1] + results[1][1])
    out("")
    out(f"structures outside b1, b2, b3: {rest}")
    for key in ("b1", "b2", "b3"):
        got = sp.nsimplify(sp.simplify(coeffs[key]))
        ref = PYP20_H1[key]
        out(f"  {key}: derived {sp.simplify(coeffs[key])}")
        out(f"       PYP20   {ref}")
        out(f"       difference {sp.simplify(sp.expand(coeffs[key] - ref))}")
    contact = sp.simplify(sp.expand(coeffs["b1"] + coeffs["b2"] / 3))
    out("")
    out(f"Middle-energy H_1 part of the contact combination b1 + b2/3: {contact}")
    text = "\n".join(lines) + "\n"
    (HERE / "middle_e1_output.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
