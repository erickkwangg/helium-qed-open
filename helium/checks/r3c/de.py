"""R3c (blind checker), run 10: exact overlap and Hamiltonian matrices for even-parity D states of helium, the response space
of E_D (NOTES.md 5r). No E_D value is formed here.

Basis (my construction; see derive_de.py), spatially antisymmetric (³Dᵉ, for the triplet psi), of two kinds:

    kind 1:  F_k = P[t_1] phi_k(1, 2) - P[t_2] phi_k(2, 1),
    kind 3:  G_k = P[t_3] [phi_k(1, 2) - phi_k(2, 1)],
    t_1 = r1^i r1^j, t_2 = r2^i r2^j, t_3 = r1^i r2^j + r2^i r1^j, P[.] the traceless part,
    phi = r1^a r2^b r^c exp(-alpha r1 - beta r2).

Matrix elements are full contractions over i, j (what sum_ij <Q_D^ij R Q_D^ij> needs). By derive_de.py,
H(P[t_b] f) = sum_c P[t_c] K_bc f with
    K_11 f = H_S f - 2 f_1/r1 - 2 f_r/r,  K_13 f = f_r/r,   (K_22, K_23 the same with 1 and 2 swapped),
    K_33 f = H_S f - f_1/r1 - f_2/r2 - 2 f_r/r,  K_31 f = K_32 f = 2 f_r/r,
H_S the S-state form of H (ops.py), so <P[t_a] f | P[t_b] g> = Int C_ab f g and <P[t_a] f | H | P[t_b] g> =
sum_c Int C_ac f K_bc g, with the contractions C_ab = P[t_a]:P[t_b] of derive_de.py. Both functions of a basis element
are images of one another under the exchange P12, so <F_k|X|Psi> = 2 <P[t_1] phi_k|X|Psi> for antisymmetric Psi (the same
for G_k with t_3). Every term is a Hylleraas integral of task S7; the matrices are exact rationals (the true integrals are
pi^2 times them). H comes out of a non-symmetric formula, so its exact symmetry tests the couplings K_bc against the
contractions C_ab.
"""
import os
import sys

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from integrals import IntegralTable, to_fmpq  # noqa: E402
from pe import C1, C2, HALF, Q, d1, d2, dr, lin, mono, mul  # noqa: E402
from solver import Primitive  # noqa: E402

_P = {(2, 0, 0): HALF, (0, 2, 0): HALF, (0, 0, 2): -HALF}          # p = r1 . r2
_PP = mul(_P, _P)
_T = Q(1, 3)
CONTRACTIONS = {(1, 1): {(4, 0, 0): 2 * _T}, (2, 2): {(0, 4, 0): 2 * _T},
                (1, 2): lin((1, _PP), (-_T, mono(2, 2, 0))),
                (1, 3): lin((4 * _T, mul(mono(2, 0, 0), _P))), (2, 3): lin((4 * _T, mul(mono(0, 2, 0), _P))),
                (3, 3): lin((2, mono(2, 2, 0)), (2 * _T, _PP))}
for (_a, _b) in list(CONTRACTIONS):
    CONTRACTIONS[(_b, _a)] = CONTRACTIONS[(_a, _b)]
PARTNER = {1: 2, 3: 3}          # the channel of the exchanged half of a kind-1 or kind-3 element


def couplings(prim, Z):
    """K_bc g as monomials (times g's exponential): dict (b, c) -> monomials."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    lap1 = lin((1, d1(f1, al)), (2, mul(f1, mono(-1, 0, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (2, mul(C1, dr(f1))))
    lap2 = lin((1, d2(f2, be)), (2, mul(f2, mono(0, -1, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (-2, mul(C2, dr(f2))))
    V = lin((-Z, mono(-1, 0, 0)), (-Z, mono(0, -1, 0)), (1, mono(0, 0, -1)))
    hs = lin((-HALF, lap1), (-HALF, lap2), (1, mul(V, f)))
    f1r1, f2r2, frr = mul(f1, mono(-1, 0, 0)), mul(f2, mono(0, -1, 0)), mul(fr, mono(0, 0, -1))
    return {(1, 1): lin((1, hs), (-2, f1r1), (-2, frr)), (1, 3): frr,
            (2, 2): lin((1, hs), (-2, f2r2), (-2, frr)), (2, 3): frr,
            (3, 3): lin((1, hs), (-1, f1r1), (-1, f2r2), (-2, frr)), (3, 1): lin((2, frr)), (3, 2): lin((2, frr))}


class Elements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 14
        self.tables = {}

    def integral(self, bra, weight, ket_monos, ket):
        """Int weight * bra * ket_monos (times both exponentials), / pi^2."""
        key = (bra.alpha + ket.alpha, bra.beta + ket.beta)
        if key not in self.tables:
            self.tables[key] = IntegralTable(key[0], key[1], self.max_index)
        I = self.tables[key].value
        tot = Q(0)
        for (p, q, s), v in mul(weight, ket_monos).items():
            tot += v * I(bra.a + p, bra.b + q, bra.c + s)
        return tot

    def channel_pair(self, a, f, b, g, Z):
        """(<P[t_a] f | P[t_b] g>, <P[t_a] f | H | P[t_b] g>)."""
        s = self.integral(f, CONTRACTIONS[(a, b)], mono(g.a, g.b, g.c), g)
        K = couplings(g, Z)
        h = Q(0)
        for (bb, c), mon in K.items():
            if bb == b:
                h += self.integral(f, CONTRACTIONS[(a, c)], mon, g)
        return s, h


def build_matrices(basis, Z):
    """Exact S and H (flint.fmpq_mat, divided by pi^2) on basis = [(kind, Primitive)], kind 1 or 3."""
    Z = to_fmpq(Z)
    el = Elements(max(f.a + f.b + f.c for _, f in basis))
    n = len(basis)
    S = flint.fmpq_mat(n, n)
    H = flint.fmpq_mat(n, n)
    for i, (ka, f) in enumerate(basis):
        for j, (kb, g) in enumerate(basis):
            s1, h1 = el.channel_pair(ka, f, kb, g, Z)
            s2, h2 = el.channel_pair(ka, f, PARTNER[kb], g.swapped(), Z)
            S[i, j] = 2 * (s1 - s2)
            H[i, j] = 2 * (h1 - h2)
    return H, S


def mp_couplings(prim):
    """Run 24: M_bc g as monomials, with p1.p2 (P[t_b] g) = sum_c P[t_c] M_bc g, from derive_eiv.py (8) (p1.p2 = -grad1.grad2):
    M_bb g = -D g + 2 g_r/r (pe.MP_action's bracket), M_13 = -(g_2/r2 + g_r/r), M_23 = -(g_1/r1 + g_r/r),
    M_31 = -2 (g_1/r1 + g_r/r), M_32 = -2 (g_2/r2 + g_r/r)."""
    import pe
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    diag = pe.MP_action(prim)
    f1r1, f2r2, frr = mul(f1, mono(-1, 0, 0)), mul(f2, mono(0, -1, 0)), mul(fr, mono(0, 0, -1))
    return {(1, 1): diag, (2, 2): diag, (3, 3): diag, (1, 3): lin((-1, f2r2), (-1, frr)), (2, 3): lin((-1, f1r1), (-1, frr)),
            (3, 1): lin((-2, f1r1), (-2, frr)), (3, 2): lin((-2, f2r2), (-2, frr))}


def build_mp(basis):
    """Run 24: the exact p1.p2 matrix (flint.fmpq_mat, divided by pi^2) on basis = [(kind, Primitive)], as build_matrices
    builds H. From a non-symmetric formula, so its exact symmetry tests the couplings against the contractions."""
    el = Elements(max(f.a + f.b + f.c for _, f in basis))
    n = len(basis)
    M = flint.fmpq_mat(n, n)

    def chan(a, f, b, g):
        tot = Q(0)
        for (bb, c), mon in mp_couplings(g).items():
            if bb == b:
                tot += el.integral(f, CONTRACTIONS[(a, c)], mon, g)
        return tot
    for i, (ka, f) in enumerate(basis):
        for j, (kb, g) in enumerate(basis):
            M[i, j] = 2 * (chan(ka, f, kb, g) - chan(ka, f, PARTNER[kb], g.swapped()))
    return M


def de_set(omega, alpha, beta, kinds=(1, 3)):
    """[(kind, Primitive)]: kind 1 with every (a, b, c), a + b + c <= omega; kind 3 with a < b when alpha == beta (its
    element is odd under a <-> b then, and zero for a == b)."""
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    out = []
    for kind in kinds:
        for total in range(omega + 1):
            for c in range(total + 1):
                for a in range(total - c + 1):
                    b = total - c - a
                    if kind == 3 and alpha == beta and a >= b:
                        continue
                    out.append((kind, Primitive(a, b, c, alpha, beta)))
    return out
