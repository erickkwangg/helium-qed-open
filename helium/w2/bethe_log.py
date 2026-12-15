"""Task R3 (W2): the nonrelativistic Bethe logarithm ln k0 of a helium triplet S state.

Definition (Pachucki 2006, arXiv:physics/0610122v3, unnumbered equation after label `04`;
the same in arXiv:1704.06902v4, helsum.tex lines 293-297), atomic units, infinite nuclear mass:

    ln k0 = <P (H - E0) ln[2 (H - E0)] P> / (2 pi Z <delta^3(r1) + delta^3(r2)>),   P = p1 + p2.

Method (every number from it is an **estimate**; its uncertainty comes from basis convergence):
the operator P = -i (grad1 + grad2) takes the 3S state to odd-parity 3P states. H is
diagonalized in a finite 3P basis (pseudostates n, energies E_n), and with w_n = |<n|P|0>|^2,
omega_n = E_n - E0,

    N = sum_n w_n omega_n ln|2 omega_n|,   D = sum_n w_n omega_n,   ln k0 = N / D.

D is the basis value of the sum rule D = 2 pi Z <delta(r1) + delta(r2)> (it converges to it from
below); using the same D in the ratio is the choice of Drake and Goldman, Can. J. Phys. 77, 835
(1999). The pseudostates must reach very high energies, so the 3P basis contains exponent pairs
in a geometric ladder (BASIS in run_bethe_log.py).

Matrix elements are exact rationals. The 3P basis and its H and S matrices are those of
helium/wavefunctions/pstate.py: Phi_g = r1_m phi_g(r1, r2, r12) - r2_m phi_g(r2, r1, r12). The
new ingredient is the gradient vector

    b_g = <Phi_g,z | (d/dz1 + d/dz2) | Psi> / (2 pi^2),   Psi = sum_f x_f [phi_f - phi_f(swapped)],

whose kernel is derived below in SymPy with pstate.py's vector algebra (nothing typed by hand):
(grad1 + grad2) phi does not contain the r12 derivative, and the rotational average of
z1 (grad1 + grad2)_z phi_f is a Laurent polynomial in r1, r2, r12, so b_g is a sum of the
Hylleraas integrals of integrals.py. By exchange symmetry
<Phi_g|D|Psi> = 2 [<z1 phi_g|D|phi_f> - <z1 phi_g|D|phi_f(swapped)>].

Normalization: both solvers drop 2 pi^2, so for one Cartesian component
|<n|d_z|Psi>|^2 / <Psi|Psi> = (c_n^T b)^2 / (x^T S x) with c_n^T S_P c_n = 1; the three
components m give the factor 3 in w_n.
"""

import pathlib
import sys
from functools import lru_cache

import flint
import sympy as sp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "wavefunctions"))
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pstate import (_SYM, _add, _angular_average, _dot, _exactify, _monomial_terms,  # noqa: E402
                    _r1, _r2, _r12, _scale, _z1)

__all__ = ["gradient_terms", "gradient_vector", "spectral_weights", "bethe_sums"]


@lru_cache(maxsize=None)
def gradient_terms():
    """Rotational average of z1 [(grad1 + grad2) phi_f]_z / phi_f as [(coefficient, p, q, s)].

    phi_f = r1^ap r2^bp r12^cp exp(-alp r1 - bep r2) (the primed symbols of pstate._SYM).
    The kernel is sum coefficient * r1^p r2^q r12^s.
    """
    _, _, _, _, _, ap, bp, cp, alp, bep = _SYM
    d1 = ap / _r1 - alp
    d2 = bp / _r2 - bep
    d12 = cp / _r12
    rel = {"R1": sp.Integer(1), "R2": sp.Integer(-1)}
    grad1 = _add(_scale(d1 / _r1, {"R1": 1}), _scale(d12 / _r12, rel))
    grad2 = _add(_scale(d2 / _r2, {"R2": 1}), _scale(-d12 / _r12, rel))
    total = _add(grad1, grad2)
    z_component = _dot(total, {"Z": sp.Integer(1)})
    return tuple(_monomial_terms(_angular_average(_z1 * z_component)))


@lru_cache(maxsize=None)
def _compiled_gradient():
    return [(_exactify(coeff), p, q, s) for coeff, p, q, s in gradient_terms()]


class _GradElements:
    def __init__(self, max_index):
        self.max_index = max_index
        self.tables = {}
        self.terms = _compiled_gradient()

    def table(self, p, q):
        key = (p, q)
        t = self.tables.get(key)
        if t is None:
            t = self.tables[key] = IntegralTable(p, q, self.max_index)
        return t

    def kernel(self, g, f):
        """<z1 phi_g | (d/dz1 + d/dz2) | phi_f> / pi^2, exactly."""
        I = self.table(g.alpha + f.alpha, g.beta + f.beta).value
        A, B, C = g.a + f.a, g.b + f.b, g.c + f.c
        values = (g.a, g.b, g.c, g.alpha, g.beta, f.a, f.b, f.c, f.alpha, f.beta)
        total = flint.fmpq(0)
        for evaluate, p, q, s in self.terms:
            coeff = evaluate(values)
            if coeff != 0:
                total += coeff * I(A + p, B + q, C + s)
        return total


def gradient_matrix(p_basis, s_basis):
    """Exact matrix G[g, f] = <Phi_g,z|(d/dz1 + d/dz2)|phi_f - phi_f(swapped)> / (2 pi^2)."""
    top = max(f.a + f.b + f.c for f in p_basis) + max(f.a + f.b + f.c for f in s_basis)
    el = _GradElements(top + 10)
    G = flint.fmpq_mat(len(p_basis), len(s_basis))
    for i, g in enumerate(p_basis):
        for j, f in enumerate(s_basis):
            G[i, j] = el.kernel(g, f) - el.kernel(g, f.swapped())
    return G


def gradient_vector(p_basis, s_basis, x, prec=512):
    """b = G x as an arb column (x: the S-state coefficients, a list of arb)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        G = flint.arb_mat(gradient_matrix(p_basis, s_basis))
        return G * flint.arb_mat([[v] for v in x])
    finally:
        flint.ctx.prec = old


def spectral_weights(K, S, b, prec=512):
    """Eigenvalues omega_n of K c = omega S c and weights (c_n^T b)^2 / (c_n^T S c_n).

    K, S: symmetric matrices (fmpq_mat or arb_mat), S positive definite; b: arb column.
    Uses flint's approximate (non-certified) QR at `prec` bits. Returns (omegas, weights, checks),
    where checks compares sum w and sum w*omega with b^T S^-1 b and b^T S^-1 K S^-1 b computed
    by linear solves (two independent tests of the decomposition).
    """
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ka, Sa = flint.arb_mat(K), flint.arb_mat(S)
        M = Sa.solve(Ka, algorithm="approx")
        vals, R = M.eig(right=True, algorithm="approx")
        Rr = flint.arb_mat([[R[i, j].real.mid() for j in range(R.ncols())] for i in range(R.nrows())])
        proj = Rr.transpose() * b                       # c_n^T b
        SR = Sa * Rr
        n = Rr.nrows()
        omegas, weights = [], []
        for k in range(n):
            norm = flint.arb(0)
            for i in range(n):
                norm += Rr[i, k] * SR[i, k]
            omegas.append(vals[k].real.mid())
            weights.append((proj[k, 0] ** 2 / norm).mid())
        y = Sa.solve(b, algorithm="approx")             # S^-1 b
        closure = (b.transpose() * y)[0, 0]
        first = (y.transpose() * (Ka * y))[0, 0]
        sum_w = sum(weights, flint.arb(0))
        sum_wo = sum((w * o for w, o in zip(weights, omegas)), flint.arb(0))
        max_imag = max(abs(float(v.imag.mid())) for v in vals)
        checks = {"closure_rel": float(((sum_w - closure) / closure).mid()),
                  "first_moment_rel": float(((sum_wo - first) / first).mid()),
                  "max_imag": max_imag}
        return omegas, weights, checks
    finally:
        flint.ctx.prec = old


def bethe_sums(omegas, weights, prec=512):
    """(N, D, P2): sum w omega ln|2 omega|, sum w omega, sum w (as arb midpoints).

    A term with omega = 0 contributes nothing (the limit of omega ln|omega|); this happens for
    hydrogen 2s, whose 2p partner is degenerate with it."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        N = D = P2 = flint.arb(0)
        for o, w in zip(omegas, weights):
            if abs(float(o)) > 1e-60:
                N += w * o * abs(2 * o).log()
            D += w * o
            P2 += w
        return N.mid(), D.mid(), P2.mid()
    finally:
        flint.ctx.prec = old
