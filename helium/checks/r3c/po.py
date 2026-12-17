"""R3c (blind checker), run 15: exact overlap and Hamiltonian matrices for odd-parity P states of helium
(the intermediate states of the Bethe logarithm), and the vector b_k = <F_k| (grad1 + grad2) psi> for an
S state psi. My construction, after derive_po.py (SymPy); written independently of helium/wavefunctions/
pstate.py (task H3), which I have not opened.

Basis (spatially antisymmetric, so 3P-odd, for sign = -1; 1P-odd for sign = +1):

    F_k = x1 phi_k(1, 2) + sign * x2 phi_k(2, 1),     phi = r1^a r2^b r^c exp(-alpha r1 - beta r2),

with x1, x2 the electron position vectors; matrix elements are summed over the three Cartesian components.
F is odd (sign = -1) or even under the exchange P12; for an exchange-symmetric operator O,
<F_k|O|F_l> = 2 <x1 phi_k| O F_l>. By derive_po.py, identity (2),

    H (x1 A + x2 B) = x1 [K0 A - A_1/r1 - A_r/r + B_r/r] + x2 [K0 B - B_2/r2 - B_r/r + A_r/r],
    K0 = -(lap1 + lap2)/2 - Z/r1 - Z/r2 + lam/r,

and <x1 f| x1 g + x2 h> = Int f (r1^2 g + d h), d = r1 . r2 = (r1^2 + r2^2 - r^2)/2. So, with A = phi_l and
B = sign * phi_l(2, 1) (each with its own exponential),

    S_kl = 2 Int phi_k [r1^2 phi_l + sign d phi~_l],
    H_kl = 2 Int phi_k [X1(phi_l) + sign X2(phi~_l)],
    X1(g) = r1^2 (K0 g - g_1/r1 - g_r/r) + d g_r/r,      X2(g) = r1^2 g_r/r + d (K0 g - g_2/r2 - g_r/r),

and, by identity (1), for psi = sum_m x_m [chi_m + s_psi chi~_m] (the S8 solver's symmetrized basis),

    b_k = 2 sum_m x_m Int phi_k [P(chi_m) + s_psi P(chi~_m)],     P(g) = r1 g_1 + d g_2/r2.

Every term is a Hylleraas integral of task S7 (helium/wavefunctions/integrals.py, indices >= -1), so the
matrices are exact rationals (true integrals are pi^2 times them). H comes from a non-symmetric formula,
so its exact symmetry is a test. lam = 0 switches off the electron repulsion (for a test with an exact
eigenvalue).
"""
import os
import sys

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from integrals import IntegralTable, to_fmpq  # noqa: E402
from pe import C1, C2, HALF, d1, d2, dr, lin, mono, mul  # noqa: E402
from solver import hylleraas_set  # noqa: E402

Q = flint.fmpq
R1SQ = {(2, 0, 0): Q(1)}
DOT = {(2, 0, 0): HALF, (0, 2, 0): HALF, (0, 0, 2): -HALF}      # r1 . r2


def k0_action(prim, Z, lam):
    """K0 g (monomials r1^p r2^q r^s times g's exponential), with its partials g_1, g_2, g_r."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    lap1 = lin((1, d1(f1, al)), (2, mul(f1, mono(-1, 0, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (2, mul(C1, dr(f1))))
    lap2 = lin((1, d2(f2, be)), (2, mul(f2, mono(0, -1, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (-2, mul(C2, dr(f2))))
    V = lin((-Z, mono(-1, 0, 0)), (-Z, mono(0, -1, 0)), (lam, mono(0, 0, -1)))
    return lin((-HALF, lap1), (-HALF, lap2), (1, mul(V, f))), f, f1, f2, fr


def x1_action(prim, Z, lam):
    """X1(g) = r1^2 (K0 g - g_1/r1 - g_r/r) + d g_r/r:  <x1 phi| H (x1 g)> = Int phi X1(g)."""
    K0, f, f1, f2, fr = k0_action(prim, Z, lam)
    fr_r = mul(fr, mono(0, 0, -1))
    inner = lin((1, K0), (-1, mul(f1, mono(-1, 0, 0))), (-1, fr_r))
    return lin((1, mul(R1SQ, inner)), (1, mul(DOT, fr_r)))


def x2_action(prim, Z, lam):
    """X2(g) = r1^2 g_r/r + d (K0 g - g_2/r2 - g_r/r):  <x1 phi| H (x2 g)> = Int phi X2(g)."""
    K0, f, f1, f2, fr = k0_action(prim, Z, lam)
    fr_r = mul(fr, mono(0, 0, -1))
    inner = lin((1, K0), (-1, mul(f2, mono(0, -1, 0))), (-1, fr_r))
    return lin((1, mul(R1SQ, fr_r)), (1, mul(DOT, inner)))


def p_action(prim):
    """P(g) = r1 g_1 + d g_2/r2:  <x1 phi| (grad1 + grad2) g> = Int phi P(g)."""
    f = mono(prim.a, prim.b, prim.c)
    return lin((1, mul(d1(f, prim.alpha), mono(1, 0, 0))), (1, mul(DOT, mul(d2(f, prim.beta), mono(0, -1, 0)))))


class Elements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 14
        self.tables = {}

    def table(self, al, be):
        key = (al, be)
        if key not in self.tables:
            self.tables[key] = IntegralTable(al, be, self.max_index)
        return self.tables[key]

    def integral(self, bra, monos, ket):
        """Int bra * (monomials times ket's exponential), / pi^2."""
        I = self.table(bra.alpha + ket.alpha, bra.beta + ket.beta).value
        tot = Q(0)
        for (p, q, s), v in monos.items():
            tot += v * I(bra.a + p, bra.b + q, bra.c + s)
        return tot


def build_matrices(basis, Z, sign=-1, lam=1, upper_only=False):
    """Exact S and H (flint.fmpq_mat, divided by pi^2) for F_k = x1 phi_k + sign x2 phi_k(2, 1).
    upper_only: compute j >= i and mirror (faster; the full build is the symmetry test)."""
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    max_power = max(f.a + f.b + f.c for f in basis) + 2
    el = Elements(max_power)
    n = len(basis)
    sw = [g.swapped() for g in basis]
    s_l = [mul(R1SQ, mono(g.a, g.b, g.c)) for g in basis]
    s_t = [mul(DOT, mono(g.a, g.b, g.c)) for g in sw]
    h_l = [x1_action(g, Z, lam) for g in basis]
    h_t = [x2_action(g, Z, lam) for g in sw]
    S = flint.fmpq_mat(n, n)
    H = flint.fmpq_mat(n, n)
    for i, f in enumerate(basis):
        for j in range(i if upper_only else 0, n):
            g, gt = basis[j], sw[j]
            S[i, j] = 2 * (el.integral(f, s_l[j], g) + sign * el.integral(f, s_t[j], gt))
            H[i, j] = 2 * (el.integral(f, h_l[j], g) + sign * el.integral(f, h_t[j], gt))
            if upper_only:
                S[j, i] = S[i, j]
                H[j, i] = H[i, j]
    return H, S


def b_vector(basis, psi_prims, psi_x, s_psi=-1):
    """b_k / pi^2 = <F_k| (grad1 + grad2) psi> / pi^2 for psi = sum_m x_m [chi_m + s_psi chi_m(2, 1)].
    psi_x: exact (fmpq) or arb coefficients; returns a list of the same kind."""
    max_power = max(max(f.a + f.b + f.c for f in basis), max(g.a + g.b + g.c for g in psi_prims)) + 2
    el = Elements(max_power)
    parts = []
    for g in psi_prims:
        gt = g.swapped()
        parts.append(((g, p_action(g)), (gt, p_action(gt))))
    out = []
    for f in basis:
        tot = 0
        for xm, ((g, pg), (gt, pgt)) in zip(psi_x, parts):
            tot += xm * (el.integral(f, pg, g) + s_psi * el.integral(f, pgt, gt))
        out.append(2 * tot)
    return out


def po_set(omega, alpha, beta, max_a=None, max_c=None):
    """Primitives phi = r1^a r2^b r^c exp(-alpha r1 - beta r2), a + b + c <= omega. Both orders of a
    pair matter here (x1 carries the first electron), so no a <= b reduction even when alpha == beta."""
    al, be = to_fmpq(alpha), to_fmpq(beta)
    fs = []
    for prim in hylleraas_set(omega, "1", "2", triplet=False):     # all (a, b, c) with a + b + c <= omega
        if max_a is not None and prim.a > max_a:
            continue
        if max_c is not None and prim.c > max_c:
            continue
        fs.append(type(prim)(prim.a, prim.b, prim.c, al, be))
    return fs
