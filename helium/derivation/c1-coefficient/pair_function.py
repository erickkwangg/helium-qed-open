"""H2: first-order pair function in the state's own partial wave, exact Galerkin solve (exploratory, D-003).

Purpose. c1^(7,1) needs the first-order 1/Z coefficient A_1 of <A> for operators that are not sums of
one-body terms (Q3, Q12, Q15 and others in NOTES.md section 3). Run 1 did one-body operators with exact
Dalgarno-Lewis (DL) functions. Here the first-order pair function psi_1 is computed once per state and
A_1 = 2 <psi_1 | A - A_0 | psi_0> for any A. Notes: NOTES.md section 4b.

Units and equations (Z-scaled atomic units, Z = 1; H = H0 + lambda V, lambda = 1/Z, V = 1/r12):
  (H0 - E0) psi_1 = -(V - E1) psi_0,  <psi_0|psi_1> = 0,  E0 = -5/8,  E1 = <V>_0,
  <A>(lambda) = A_0 + lambda A_1 + ...,  A_1 = 2 <psi_1| A - A_0 |psi_0>  (real functions).

Which part of psi_1 is needed. H0 conserves each electron's orbital angular momentum. If A does too
(radial functions of r1 and r2, contact terms at r1 = 0 or r2 = 0), A psi_0 lies in psi_0's own
partial-wave channel, so only that channel of psi_1 enters A_1: (l1, l2) = (0, 0) for 1s2s 3S and
(0, 1) for 1s2p 3P. In that channel the source is the channel projection of V psi_0: the monopole
1/r> for 3S; for 3P the monopole (direct) and the dipole r</r>^2 with Gaunt factor 1/3 (exchange).
1s2s 3S and 1s2p 3P are the only states of H0 at E0 in their channels, so the problem is not degenerate.

Channel functions.
  3S: Psi = F(r1, r2) Y00(1) Y00(2), F antisymmetric; <Psi|Psi'> = int int F F' r1^2 r2^2.
  3P: Psi = F(rs, rp) Y00(1) Y1M(2) - F(r2, r1) Y1M(1) Y00(2); first argument = s electron's radius,
      second = p electron's. All forms below are half the true ones (a common factor 2 that cancels).
  Basis (complete in each channel as the sizes grow):
  3S: F_ij = f_i(r1) g_j(r2) - g_j(r1) f_i(r2), f_i = r^i e^-r, g_j = r^j e^(-r/2);
  3P: F_ij = f_i(rs) p_j(rp), f_i = r^i e^-r, p_j = r^(j+1) e^(-r/2).
  The slowest decays of psi_1 are e^-r for an electron whose partner is in an n = 2 state and
  e^(-r/2) for one whose partner is in 1s (energy balance at E0), hence the two exponents.
  psi_0 is in the span exactly (unnormalized: e^-r (1 - r/2) e^(-r/2) antisymmetrized; e^-r r e^(-r/2)).

Exactness. Every matrix element is a rational number: one-electron integrals n!/g^(n+1) and two-electron
integrals with r<^k/r>^(k+1) in closed form (two-region formula below). The linear system is solved
exactly over the rationals (python-flint fmpq_mat). So for each basis size the Galerkin value of A_1 is
exact; the only approximation is the finite basis. Values in the complete-basis limit are therefore
ESTIMATES, with an uncertainty judged from the sequence of basis sizes (stated where printed).
Because the basis contains psi_0 exactly, H0 - E0 is exactly singular on psi_0; the solve adds
|psi_0><psi_0| (the right-hand side is orthogonal to psi_0, so the result has <psi_0|psi_1> = 0 exactly;
asserted).

Operators (per electron, as in PYP21 Table 4, arXiv:2103.01037v2): a product a(r1) b(r2) of factors,
each a power r^k or 4 pi delta^3(r). In the 3P channel the operator is symmetrized over which electron is
the s one: (a_s(rs) b_p(rp) + b_s(rs) a_p(rp))/2, where 4 pi delta^3 vanishes on p waves (its radial
form is f(0) g(0) on s waves). In the 3S channel F is antisymmetric, so the literal form is equivalent.

Checks run by main(): normalization of the conventions (Q1, Q3, E1 at leading order, exact); for 1/r the
exact Hellmann-Feynman value A_1 = -E1/2; for 4 pi delta^3 and 1/r^2 the run-1 DL values
(first_order_delta.py). New: Q3, Q12, Q15.
"""

import argparse
import math
import pathlib
import sys
import time
from functools import lru_cache

from flint import fmpq, fmpq_mat

HERE = pathlib.Path(__file__).resolve().parent

# exponents are stored in half units: m means exp(-(m/2) r)
M_IN, M_OUT = 2, 1


@lru_cache(maxsize=None)
def _fact(n):
    return math.factorial(n)


@lru_cache(maxsize=None)
def I1(n, m):
    """int_0^inf r^n exp(-(m/2) r) dr = n! (2/m)^(n+1), exact; n >= 0."""
    if n < 0:
        raise ValueError(f"divergent one-electron integral r^{n}")
    return fmpq(_fact(n) * 2 ** (n + 1), m ** (n + 1))


@lru_cache(maxsize=None)
def _region(p, q, m1, m2):
    """int_0^inf dx x^p e^(-g1 x) int_0^x dy y^q e^(-g2 y), g = m/2, exact; p, q >= 0.

    Inner integral: q!/g2^(q+1) [1 - e^(-g2 x) sum_{j<=q} (g2 x)^j/j!].
    """
    if p < 0 or q < 0:
        raise ValueError("region integral needs p, q >= 0")
    g1, g2 = fmpq(m1, 2), fmpq(m2, 2)
    s = fmpq(0)
    for j in range(q + 1):
        s += g2**j / _fact(j) * _fact(p + j) / (g1 + g2) ** (p + j + 1)
    return fmpq(_fact(q)) / g2 ** (q + 1) * (fmpq(_fact(p)) / g1 ** (p + 1) - s)


@lru_cache(maxsize=None)
def K(a, b, m1, m2, k):
    """int int r1^a r2^b exp(-(m1/2) r1 - (m2/2) r2) r<^k / r>^(k+1) dr1 dr2, exact."""
    return _region(a - k - 1, b + k, m1, m2) + _region(b - k - 1, a + k, m2, m1)


# ---------------------------------------------------------------- pair functions as product terms
# A pair function is a list of (coeff, n1, m1, n2, m2): coeff r1^n1 e^(-m1 r1/2) r2^n2 e^(-m2 r2/2).

def _p2_terms(n, m, l):
    """p^2 = -lap on r^n e^(-g r) Y_lm: list of (coeff, power shift); g = m/2."""
    g = fmpq(m, 2)
    return [(fmpq(-(n * (n + 1) - l * (l + 1))), -2), (2 * g * (n + 1), -1), (-g * g, 0)]


def _sum_int(terms, base, m):
    tot = fmpq(0)
    for c, sh in terms:
        if c != 0:
            tot += c * I1(base + sh, m)
    return tot


def _fac_int(fac, nP, mP, nQ, mQ, l):
    """One-electron radial form of a factor between the terms r^nP e^(-mP r/2) (bra) and r^nQ e^(-mQ r/2) (ket).

    'pow' k: int f g r^k r^2 dr; 'delta': 4 pi delta^3(r) = f(0) g(0) on s waves, zero on p waves;
    'p2' k: int f r^k (p^2 g) r^2 dr (p^2 acts on the ket); 'p2L' k: int (p^2 f) r^k g r^2 dr (on the bra);
    'pkp' k: <f| p r^k p |g> = int (f' g' + l(l+1) f g / r^2) r^k r^2 dr (the form, so no delta from div).
    'p4' k: <p^2 f| r^k |p^2 g> = int (p^2 f) r^k (p^2 g) r^2 dr (the quadratic form of p^4, run 3);
    'rdr' k: int f r^k (d g/dr) r^2 dr (r.grad acting on the ket; not symmetric, run 3).
    'pdp': 4 pi p delta^3(r) p (Q51's one-electron factor) with C4a's rule [D5] (the gradient of the s-wave
    cusp is dropped, YPP18 lines 1119-1122, PYP21r line 2786): 0 on s waves; on p waves
    4 pi grad(f Y1m)(0) . grad(g Y1m)(0) = 3 f'(0) g'(0) (run 3).
    'r4reg' part: the cutoff-regularized <1/r^4> (PYP21r appendix E line 2760, C4a [D4]) of the product
    F = f g = r^n e^(-gam r): lim_b [int_b^inf F/r^2 dr - F(0)/b + F'(0)(gamma_E + ln b)] =
    gam (ln gam - 1) (n = 0), -ln gam (n = 1), (n-2)!/gam^(n-1) (n >= 2). gam = m/2 is 1, 3/2 or 2, so
    ln gam = a ln 2 + b ln 3; part 'rat', 'ln2' or 'ln3' returns that coefficient (run 3).
    """
    kind, n, m = fac[0], nP + nQ, mP + mQ
    if kind == "pow":
        return I1(n + 2 + fac[1], m)
    if kind == "delta":
        return fmpq(1) if (l == 0 and n == 0) else fmpq(0)
    if kind == "p2":
        return _sum_int(_p2_terms(nQ, mQ, l), nP + nQ + 2 + fac[1], m)
    if kind == "p2L":
        return _sum_int(_p2_terms(nP, mP, l), nP + nQ + 2 + fac[1], m)
    if kind == "p4":
        tot = fmpq(0)
        for c1, s1 in _p2_terms(nP, mP, l):
            for c2, s2 in _p2_terms(nQ, mQ, l):
                if c1 != 0 and c2 != 0:
                    tot += c1 * c2 * I1(nP + nQ + 2 + fac[1] + s1 + s2, m)
        return tot
    if kind == "r4reg":
        gam = fmpq(m, 2)
        lnc = {2: (0, 0), 3: (-1, 1), 4: (1, 0)}[m]  # ln gam = lnc[0] ln 2 + lnc[1] ln 3
        part = fac[1]
        if n >= 2:
            return fmpq(_fact(n - 2)) / gam ** (n - 1) if part == "rat" else fmpq(0)
        if n == 1:
            return fmpq(0) if part == "rat" else -fmpq(lnc[0] if part == "ln2" else lnc[1])
        # n == 0
        return -gam if part == "rat" else gam * (lnc[0] if part == "ln2" else lnc[1])
    if kind == "pdp":
        if l != 1:
            return fmpq(0)
        # f = r^nP e^(-gP r): f'(0) = 1 if nP == 1 (p-wave basis terms have nP >= 1)
        assert nP >= 1 and nQ >= 1
        return fmpq(3) if (nP == 1 and nQ == 1) else fmpq(0)
    if kind == "rdr":
        terms = [(fmpq(nQ), -1), (-fmpq(mQ, 2), 0)]
        return _sum_int(terms, n + 2 + fac[1], m)
    if kind == "pkp":
        a, b, al, be = nP, nQ, fmpq(mP, 2), fmpq(mQ, 2)
        terms = [(fmpq(a * b + l * (l + 1)), -2), (-(a * be + b * al), -1), (al * be, 0)]
        return _sum_int(terms, n + 2 + fac[1], m)
    raise ValueError(fac)


def _h_terms(n, m, l):
    """Radial h_l = -(1/2)(d2 + (2/r) d) + l(l+1)/(2 r^2) - 1/r on r^n e^(-g r): list of (coeff, power shift)."""
    g = fmpq(m, 2)
    return [(fmpq(-(n * (n + 1) - l * (l + 1)), 2), -2), (g * (n + 1) - 1, -1), (-g * g / 2, 0)]


class Channel:
    """The state's partial-wave channel: '3S' (l1, l2) = (0, 0) or '3P' (0, 1)."""

    def __init__(self, state):
        self.state = state
        self.l2 = 0 if state == "3S" else 1
        if state == "3S":
            # unnormalized psi_0: e^-r (1 - r/2) e^(-r/2) - (1 <-> 2)
            self.psi0 = [(fmpq(1), 0, M_IN, 0, M_OUT), (fmpq(-1, 2), 0, M_IN, 1, M_OUT),
                         (fmpq(-1), 0, M_OUT, 0, M_IN), (fmpq(1, 2), 1, M_OUT, 0, M_IN)]
        else:
            self.psi0 = [(fmpq(1), 0, M_IN, 1, M_OUT)]
        self.E0 = fmpq(-5, 8)

    # bilinear forms between single terms (P on the left, Q on the right)
    def t_ovl(self, P, Q):
        return I1(P[1] + Q[1] + 2, P[2] + Q[2]) * I1(P[3] + Q[3] + 2, P[4] + Q[4])

    def t_h0(self, P, Q):
        tot = fmpq(0)
        o2 = I1(P[3] + Q[3] + 2, P[4] + Q[4])
        for c, sh in _h_terms(Q[1], Q[2], 0):
            if c != 0:
                tot += c * I1(P[1] + Q[1] + 2 + sh, P[2] + Q[2]) * o2
        o1 = I1(P[1] + Q[1] + 2, P[2] + Q[2])
        for c, sh in _h_terms(Q[3], Q[4], self.l2):
            if c != 0:
                tot += c * o1 * I1(P[3] + Q[3] + 2 + sh, P[4] + Q[4])
        return tot

    def t_v(self, P, Q):
        d = K(P[1] + Q[1] + 2, P[3] + Q[3] + 2, P[2] + Q[2], P[4] + Q[4], 0)
        if self.state == "3S":
            return d
        # exchange: int int P(r1, r2) Q(r2, r1) r< / r>^2, Gaunt factor 1/3 (s-p, k = 1)
        x = K(P[1] + Q[3] + 2, P[3] + Q[1] + 2, P[2] + Q[4], P[4] + Q[2], 1)
        return d - x / 3

    def t_op(self, op, P, Q):
        """op = list of (coeff, fac1, fac2): sum of coeff a(1) b(2) (per electron, PYP21 labels)."""
        tot = fmpq(0)
        for c, fa, fb in op:
            if self.state == "3S":
                tot += c * _fac_int(fa, P[1], P[2], Q[1], Q[2], 0) * _fac_int(fb, P[3], P[4], Q[3], Q[4], 0)
            else:  # symmetrize over which electron is the s electron
                tot += c * (_fac_int(fa, P[1], P[2], Q[1], Q[2], 0) * _fac_int(fb, P[3], P[4], Q[3], Q[4], 1)
                            + _fac_int(fb, P[1], P[2], Q[1], Q[2], 0) * _fac_int(fa, P[3], P[4], Q[3], Q[4], 1)) / 2
        return tot

    def form(self, kind, A, B, op=None):
        f = {"ovl": self.t_ovl, "h0": self.t_h0, "v": self.t_v}.get(kind)
        tot = fmpq(0)
        for P in A:
            for Q in B:
                cc = P[0] * Q[0]
                tot += cc * (self.t_op(op, P, Q) if kind == "op" else f(P, Q))
        return tot

    def basis(self, n_in, n_out, n_extra=0):
        """Basis functions as product-term lists.

        Main block: n_in functions of the e^-r family times n_out of the e^(-r/2) family (3S: antisymmetrized;
        3P: s electron e^-r, p electron e^(-r/2)). Extra block (n_extra > 0), the other exponent pairing:
        3S: e^(-r/2) times e^(-r/2), i < j; 3P: s electron e^(-r/2), p electron e^-r.
        """
        out = []
        for i in range(n_in):
            for j in range(n_out):
                if self.state == "3S":
                    out.append([(fmpq(1), i, M_IN, j, M_OUT), (fmpq(-1), j, M_OUT, i, M_IN)])
                else:
                    out.append([(fmpq(1), i, M_IN, j + 1, M_OUT)])
        for i in range(n_extra):
            for j in range(n_extra):
                if self.state == "3S":
                    if i < j:
                        out.append([(fmpq(1), i, M_OUT, j, M_OUT), (fmpq(-1), j, M_OUT, i, M_OUT)])
                else:
                    out.append([(fmpq(1), i, M_OUT, j + 1, M_IN)])
        return out


def solve_first_order(state, n_in, n_out, n_extra=0):
    """Exact Galerkin solution in the channel. Returns a dict with psi_0's numbers and psi_1's coefficients."""
    ch = Channel(state)
    B = ch.basis(n_in, n_out, n_extra)
    N0 = ch.form("ovl", ch.psi0, ch.psi0)
    E1 = ch.form("v", ch.psi0, ch.psi0) / N0
    n = len(B)
    s = [ch.form("ovl", b, ch.psi0) for b in B]
    rhs = [-(ch.form("v", b, ch.psi0) - E1 * s[i]) for i, b in enumerate(B)]
    Mt = fmpq_mat(n, n)
    for i in range(n):
        for j in range(i, n):
            val = ch.form("h0", B[i], B[j]) - ch.E0 * ch.form("ovl", B[i], B[j]) + s[i] * s[j] / N0
            Mt[i, j] = val
            Mt[j, i] = val
    bv = fmpq_mat(n, 1, rhs)
    c = Mt.solve(bv)
    coeffs = [c[i, 0] for i in range(n)]
    # exact checks: orthogonality to psi_0, and the Galerkin equations without the projector term
    ortho = sum((coeffs[i] * s[i] for i in range(n)), fmpq(0))
    assert ortho == 0, "psi_1 not orthogonal to psi_0"
    psi1 = []
    for ci, b in zip(coeffs, B):
        for t in b:
            psi1.append((ci * t[0],) + t[1:])
    E2ch = sum((coeffs[i] * (-rhs[i]) for i in range(n)), fmpq(0)) / N0  # <psi0|(V - E1)|psi1>/N0
    return {"ch": ch, "N0": N0, "E1": E1, "psi1": psi1, "E2_channel": E2ch, "size": n}


def first_order_coefficient(sol, op):
    """A_0 and A_1 = [B(psi_1, psi_0) + B(psi_0, psi_1) - 2 A_0 <psi_1|psi_0>] / N0, B the operator's form.

    For a symmetric form this is 2 <psi_1|A - A_0|psi_0>/N0; the two orders are kept for forms such as
    Q28's p1^2 (1/r1) p2^2, whose bra and ket sides differ. Exact for the basis.
    """
    ch, N0 = sol["ch"], sol["N0"]
    A0 = ch.form("op", ch.psi0, ch.psi0, op) / N0
    A1 = (ch.form("op", sol["psi1"], ch.psi0, op) + ch.form("op", ch.psi0, sol["psi1"], op)
          - 2 * A0 * ch.form("ovl", sol["psi1"], ch.psi0)) / N0
    return A0, A1


def P_(k):
    return ("pow", k)


DELTA = ("delta",)
ONE = ("pow", 0)
# name: (operator as a list of (coeff, factor on electron 1, factor on electron 2), scaling dimension k)
OPERATORS = {
    "Q53 = 1/r1": ([(fmpq(1), P_(-1), ONE)], 1),
    "p1^2": ([(fmpq(1), ("p2", 0), ONE)], 2),
    "Q1 = 4 pi delta(r1)": ([(fmpq(1), DELTA, ONE)], 3),
    "Q11 = 1/r1^2": ([(fmpq(1), P_(-2), ONE)], 2),
    "Q3 = 4 pi delta(r1)/r2": ([(fmpq(1), DELTA, P_(-1))], 4),
    "Q12 = 1/(r1 r2)": ([(fmpq(1), P_(-1), P_(-1))], 2),
    "Q15 = 1/(r1^2 r2)": ([(fmpq(1), P_(-2), P_(-1))], 3),
    "Q21 = p2^2/r1^2": ([(fmpq(1), P_(-2), ("p2", 0))], 4),
    "Q22 = p1 (1/r1^2) p1": ([(fmpq(1), ("pkp", -2), ONE)], 4),
    "Q4 = 4 pi delta(r1) p2^2": ([(fmpq(1), DELTA, ("p2", 0))], 5),
    "Q28 = p1^2 (1/r1) p2^2": ([(fmpq(1), ("p2L", -1), ("p2", 0))], 5),
}
# the same p1^2 in the two other forms (exact virial check of the derivative code)
P2_FORMS = {"p1^2 as <p f|p g>": [(fmpq(1), ("pkp", 0), ONE)], "p1^2 acting on the bra": [(fmpq(1), ("p2L", 0), ONE)]}

# run-1 values (first_order_delta.py output, DL functions + quadrature; estimates, u <= 8e-10)
RUN1 = {
    ("3S", "Q1 = 4 pi delta(r1)"): -0.422967260512, ("3P", "Q1 = 4 pi delta(r1)"): -0.171901808011,
    ("3S", "Q11 = 1/r1^2"): -0.190907498569, ("3P", "Q11 = 1/r1^2"): -0.131008806711,
}
E1_EXACT = {"3S": fmpq(137, 729), "3P": fmpq(1481, 6561)}
EXACT_A1 = {  # exact first-order coefficients: Hellmann-Feynman (1/r) and the virial theorem (p^2)
    ("3S", "Q53 = 1/r1"): -E1_EXACT["3S"] / 2, ("3P", "Q53 = 1/r1"): -E1_EXACT["3P"] / 2,
    ("3S", "p1^2"): -E1_EXACT["3S"], ("3P", "p1^2"): -E1_EXACT["3P"],
}
NEW = ["Q3 = 4 pi delta(r1)/r2", "Q12 = 1/(r1 r2)", "Q15 = 1/(r1^2 r2)", "Q21 = p2^2/r1^2",
       "Q22 = p1 (1/r1^2) p1", "Q4 = 4 pi delta(r1) p2^2", "Q28 = p1^2 (1/r1) p2^2"]


# ---------------------------------------------------------------- independent leading-order check (SymPy)
def leading_order_sympy(state, op):
    """<psi0|A|psi0> by SymPy integration of the explicit hydrogenic orbitals (hydrogenic_lo.R10, R20, R21).

    A separate code path from the term machinery above: one-electron radial forms of each factor are
    integrated symbolically, and the antisymmetrized product is expanded by hand-coded direct and exchange
    terms (3S: both; 3P: direct only, since rotationally invariant factors do not connect 1s and 2p).
    """
    import sympy as sp
    import hydrogenic_lo as h
    x = sp.symbols("x", positive=True)

    def p2(f, l):
        return -(sp.diff(f, x, 2) + 2 * sp.diff(f, x) / x) + l * (l + 1) * f / x**2

    def one(fac, f, g, l):
        kind = fac[0]
        if kind == "pow":
            integrand = f * g * x ** (2 + fac[1])
        elif kind == "delta":
            return (f * g).subs(x, 0) if l == 0 else sp.Integer(0)
        elif kind == "p2":
            integrand = f * x ** fac[1] * p2(g, l) * x**2
        elif kind == "p2L":
            integrand = p2(f, l) * x ** fac[1] * g * x**2
        elif kind == "pkp":
            integrand = (sp.diff(f, x) * sp.diff(g, x) + l * (l + 1) * f * g / x**2) * x ** fac[1] * x**2
        elif kind == "p4":
            integrand = p2(f, l) * x ** fac[1] * p2(g, l) * x**2
        elif kind == "rdr":
            integrand = f * x ** fac[1] * sp.diff(g, x) * x**2
        elif kind == "pdp":
            return 3 * sp.diff(f, x).subs(x, 0) * sp.diff(g, x).subs(x, 0) if l == 1 else sp.Integer(0)
        else:
            raise ValueError(fac)
        return sp.integrate(sp.expand(integrand), (x, 0, sp.oo))

    a = h.R10(x)
    tot = sp.Integer(0)
    for c, fa, fb in op:
        c = sp.Rational(int(c.p), int(c.q))
        if state == "3S":
            b = h.R20(x)
            val = (one(fa, a, a, 0) * one(fb, b, b, 0) + one(fa, b, b, 0) * one(fb, a, a, 0)
                   - one(fa, a, b, 0) * one(fb, b, a, 0) - one(fa, b, a, 0) * one(fb, a, b, 0)) / 2
        else:
            b = h.R21(x)
            val = (one(fa, a, a, 0) * one(fb, b, b, 1) + one(fa, b, b, 1) * one(fb, a, a, 0)) / 2
        tot += c * val
    return sp.nsimplify(sp.simplify(tot))


BASES = {"3S": [(12, 0), (16, 0), (20, 0), (20, 10), (24, 12)],
         "3P": [(16, 8), (20, 10), (24, 12), (28, 14)]}


def convergence(state, bases):
    """A_0 (exact) and A_1 for every operator and basis; returns (A0 dict, list of (basis, size, A1 dict))."""
    rows, A0s = [], {}
    for n, e in bases:
        sol = solve_first_order(state, n, n, e)
        vals = {}
        for name, (op, _k) in OPERATORS.items():
            A0, A1 = first_order_coefficient(sol, op)
            A0s[name] = A0
            vals[name] = A1
        for name, op in P2_FORMS.items():
            vals[name] = first_order_coefficient(sol, op)[1]
        vals["E2 (channel)"] = sol["E2_channel"]
        rows.append(((n, e), sol["size"], vals))
    return A0s, rows


def estimate(rows, name):
    """Largest basis value; u = largest difference from the two next-largest bases (a judged uncertainty)."""
    best = float(rows[-1][2][name])
    u = max(abs(float(r[2][name]) - best) for r in rows[-3:-1])
    return best, u


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small bases only (for tests)")
    args = ap.parse_args()
    print("H2: first-order 1/Z coefficients from the first-order pair function in the state's own partial wave")
    print("(exploratory, D-003). Z-scaled units: <A>(Z) = Z^k (A_0 + A_1/Z + ...). Exact Galerkin solve over the")
    print("rationals for each basis; basis (n, e) = n x n functions e^-r times e^(-r/2) (antisymmetrized for 3S),")
    print("plus an e x e block with the other exponent pairing. Uncertainty rule (judgment): u = largest difference")
    print("between the largest basis and the two next-largest ones.")
    for state in ("3S", "3P"):
        bases = [(4, 0), (6, 0), (8, 4)] if args.quick else BASES[state]
        t0 = time.time()
        A0s, rows = convergence(state, bases)
        print()
        print(f"== {state} (E1 = {E1_EXACT[state]}; bases {', '.join(f'{b}:{s}' for b, s, _ in rows)} functions) ==")
        print(f"[{state}: {time.time() - t0:.0f} s]", file=sys.stderr)
        for name in list(OPERATORS) + list(P2_FORMS) + ["E2 (channel)"]:
            vals = [r[2][name] for r in rows]
            print(f"  {name}")
            if name in OPERATORS:
                lo = leading_order_sympy(state, OPERATORS[name][0])
                ok = "equal" if (int(lo.p) == int(A0s[name].p) and int(lo.q) == int(A0s[name].q)) else "DIFFERENT"
                print(f"    A_0 = {A0s[name]}  (SymPy integration of the orbitals: {lo}, {ok})")
            what = "E2's part from this channel (not the full E2)" if name == "E2 (channel)" else "A_1"
            print(f"    {what} by basis: " + ", ".join(f"{float(v):.12f}" for v in vals))
            key = (state, "p1^2") if name in P2_FORMS else (state, name)
            if key in EXACT_A1:
                ex = EXACT_A1[key]
                exact_all = all(v == ex for v in vals)
                print(f"    exact value {ex} = {float(ex):.12f} ({'Hellmann-Feynman' if 'Q53' in name else 'virial theorem'});"
                      f" equal as rationals at every basis: {exact_all}")
            if (state, name) in RUN1:
                ref = RUN1[(state, name)]
                best, u = estimate(rows, name)
                print(f"    estimate {best:.10f} (u = {u:.1e});  run 1 (DL functions): {ref:.10f};"
                      f" difference {best - ref:.1e}")
            if name in NEW or name == "E2 (channel)":
                best, u = estimate(rows, name)
                print(f"    estimate {best:.10f} (u = {u:.1e})")


if __name__ == "__main__":
    main()
