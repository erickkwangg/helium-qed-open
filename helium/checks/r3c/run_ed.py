"""R3c (blind checker), run 10: E_D of P06 for helium 2³S (second order, ³Dᵉ intermediate states), groundwork. NOTES.md 5r.

P06 (arXiv:physics/0610122v3), for 2³S₁: E_D = (1/3) sum_ij <Q_D^ij (E - H)^-1 Q_D^ij>, with (derive_weights.py, derive_de.py)
Q_D^ij psi = (1/2)(delta^ij/r^3 - 3 r^i r^j/r^5) psi = -(3/2) P[r^i r^j] psi/r^5. On de.py's basis,

    b_k = Int F_k : Q_D psi dtau,   kind 1: F_k : Q_D psi = -(3/2)(psi/r^5) [w_1 phi_k(1, 2) - w_2 phi_k(2, 1)],
                                    kind 3: G_k : Q_D psi = -(3/2)(psi/r^5) w_3 [phi_k(1, 2) - phi_k(2, 1)],

w_a = P[t_a] : P[r r], in the forms that keep their accuracy where the electrons meet (r -> 0, where each w_a is O(r^2)
but its expanded terms are O(r1^4)): with d s = r1^2 - r2^2 = (r1 - r2)(r1 + r2), u1 = r1 . r = (d s + r^2)/2,
u2 = r2 . r = (d s - r^2)/2, p = r1 . r2,
    w_1 = u1^2 - r1^2 r^2/3,   w_2 = u2^2 - r2^2 r^2/3,   w_3 = 2 u1 u2 - 2 p r^2/3.
(tests/test_r3c_run_ed.py checks them against de.CONTRACTIONS and the integrand against explicit 3 x 3 tensors.)
E_D = (1/3) b^T (E S - H)^-1 b, S and H exact (de.py, times pi^2), b by quadrature (ops.rule, both orderings), the solve
in 320-bit arb. Every number is an estimate; nothing here is compared with any published or lead value.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import ops  # noqa: E402

WEIGHT = 1.0 / 3.0


def w_values(x1, x2, x):
    """w_1, w_2, w_3 = P[t_a] : P[r r] at the points, in the stable forms above."""
    ds = (x1 - x2) * (x1 + x2)
    r2 = x * x
    u1 = (ds + r2) / 2
    u2 = (ds - r2) / 2
    p = (x1 * x1 + x2 * x2 - r2) / 2
    return u1 * u1 - x1 * x1 * r2 / 3, u2 * u2 - x2 * x2 * r2 / 3, 2 * u1 * u2 - 2 * p * r2 / 3


def source_values(state, x1, x2, x):
    """-(3/2) psi/r^5 for the normalized psi."""
    p = ops.psi_partials(state, x1, x2, x)
    return -1.5 * p["0"] / x ** 5 / math.sqrt(state["norm"])


def b_vector(state, basis, quad, chunk=20000):
    """b_k for basis = [(kind, Primitive)] (de.py), by quadrature over both orderings of the rule's points."""
    kinds = np.array([k for k, _ in basis])
    a = np.array([f.a for _, f in basis], dtype=float)
    b = np.array([f.b for _, f in basis], dtype=float)
    c = np.array([f.c for _, f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for _, f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for _, f in basis])
    one = (kinds == 1)[:, None]
    r1q, r2q, rq, wq = quad
    out = np.zeros(len(basis))
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, w = A1[sl], A2[sl], rq[sl], wq[sl]
            g = w * source_values(state, x1, x2, x)
            w1, w2, w3 = w_values(x1, x2, x)
            l1, l2, l3 = np.log(x1), np.log(x2), np.log(x)
            ph = np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3 - al[:, None] * x1 - be[:, None] * x2)
            phs = np.exp(b[:, None] * l1 + a[:, None] * l2 + c[:, None] * l3 - be[:, None] * x1 - al[:, None] * x2)
            f = np.where(one, w1 * ph - w2 * phs, w3 * (ph - phs))
            out += f @ g
    return out


def second_order(basis, E, bs, prec=320):
    """weight b^T (E S - H)^-1 b for each b in bs, S and H exact (de.py)."""
    import flint
    H, S = de.build_matrices(basis, 2)
    flint.ctx.prec = prec
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    n = len(basis)
    rhs = flint.arb_mat(n, len(bs))
    for k, bv in enumerate(bs):
        for i in range(n):
            rhs[i, k] = flint.arb(repr(float(bv[i])))
    sol = A.solve(rhs, nonstop=True)
    vals = []
    for k in range(len(bs)):
        tot = flint.arb(0)
        for i in range(n):
            tot += rhs[i, k] * sol[i, k]
        vals.append(WEIGHT * float(tot.mid()))
    return vals
