"""W3c (blind checker), run 54: the subtracted form's T+ sources of P_L3 for 2³P in the odd channels ³Fᵒ, ³Dᵒ and ³Pᵒ,

    sigma_n = <F_n|(E - H)|X_f> = E b_n - <H F_n|X_f>,   X_f = T+ Phi_f (he_2p_odd.tplus_source, velocity form;
                                                         in ³Pᵒ he_2p_odd.tplus_po_source on R3c's po basis),

with code checks, and the first readings of the odd channels' parts of R_N(k) on the shared 2³P states (NOTES.md section
67). No integral over k, no QED number, no rule.

Why (section 66): the direct form's rows carry their basis's (G3_N - G3) k^2, so rule HE2P-E3 needs
P_L3 = G3 k + F3 + R(k)/10, whose T part is R_T(k) = 3 sum_L w_L <A X_L|G_L|A X_L>/N (A = E - H, w_L of
he_2p_t0.TWEIGHTS), on a basis -3 sum_L w_L sigma_L^T (H_L - (E - k) S_L)^-1 sigma_L / N.

Route (section 66 item 3): H acts on the regular basis function, H(P[t_b] g) = sum_c P[t_c] K_bc g
(he_2p_odd.couplings, identity (1) of derive_odd_channels), and the ket is antisymmetric like F_n, so

    <H F_n|X> = 2 sum_{c, c'} Int C_(c, c') (K_{kn, c} phi_n) s_c'      (X = sum_c' P[t_c'] s_c', both halves),

a sum of monomials r1^i r2^j r^k exp(-A r1 - B r2) integrated over both electrons (/ pi^2, summed over components).
In ³Pᵒ (F_k = x1 phi_k - x2 phi_k(2, 1)), by po.py's identity (2) the first half of H F_k is x1 a_k + x2 b_k with
a = K0 phi - phi_1/r1 - phi_r/r and b = phi_r/r, paired as Int [a (r1^2 A + d B) + b (d A + r2^2 B)] with the source
x1 A + x2 B (he_pl3_sub.p_vectors' route for 2³S).
integrals.IntegralTable does i, j, k >= -1 exactly; by run 53's inventory the T+ sources add only j = -2 (r2^-2) and
k = -2 (r^-2) with the other two indices >= -1, done by the closed forms he_pl3_sub.rm2_exact (I(i, -2, k)) and
he_pl2.r2_exact (I(i, j, -2)) at 200 digits. i = -2 (which the 1s2p check's pairing of X with itself makes) by
exchange, I(-2, j, k; A, B) = I(j, -2, k; B, A). Any other index below -1 raises.

Code checks (`checks`; tests/test_w3c_2p_sub.py), exact on model bases unless said otherwise, in each of the three
channels (³Pᵒ: po_check_s1 to po_check_s3, against po_source_vector, po.build_matrices and tplus_po_identity's basis):
  (S1) with the identity in place of H the same pairing gives he_2p_odd.source_matrix's b, velocity and length forms;
  (S2) with a basis function F_l in place of X it gives fast_matrices' exact H[n, l] (H on the bra here, on the ket
       there; equal by Hermiticity for regular functions), for lam = 1 and lam = 0;
  (S3) on the non-interacting 1s2p state Phi0 (E0 = -Z^2/2 - Z^2/8, lam = 0), T+ = (i/2)[Q2, H0] makes the velocity
       source X = -(1/2)(H0 - E0) L with L = Q2 Phi0 (the length source), which the basis holds: L = sum_n c_n F_n,
       c = S^-1 l. So c^T sigma = <(E0 - H0) L|X> = 2 <X|X>, with <X|X> from the same pairing of X with itself
       (bra: X's first half). Both sides carry singular integrals (r1^-2, r2^-2), so this checks the H action against
       the T+ tables on a ket that is not a basis function; it cannot check the singular integrals' values, which
       enter both sides through the same monomials (their own tests compare them with quadrature).
  (S4) the singular integrals as dispatched here against he_pl2.quad_I's 80-digit quadrature on monomials that occur
       (slow; in main and the slow test).

Readings (`readings`; estimates on finite bases): per channel at k = 0 the subtracted form's
(3/10) w_L sigma^T (H - E S)^-1 sigma / N, a lower bound on (3/10) w_L <X|(H - E)|X>/N (H - E > 0 on ³Fᵒ and ³Dᵒ:
their lowest levels, 1s4f and 2p3d-like, lie above 2³P; in ³Pᵒ the 2³P state's own space breaks the bound by the own
level's part -(3/10) w (u^T sigma)^2 / (k_p N), which po_own_level measures; u^T sigma is not k_p u^T b, since u is an
eigenvector of the projected H only), against the direct form's projection
(3/10) w_L y^T (H - E S) y / N, y = S^-1 b; both tend to the T part of F3 in that channel. And the subtracted form's
-(3/10) w_L sigma^T S^-1 sigma / N, that channel's T part of the basis's A3_N = lim k R_N(k)/10.

Run:  python helium/checks/w3c/he_2p_sub.py                  (the checks (S1) to (S4))
      python helium/checks/w3c/he_2p_sub.py read OMEGA [KAPPA ...]   (readings on the shared 2³P state at OMEGA,
                                                                       odd bases of he_2p_t0.t_chan with these steep rungs)
      python helium/checks/w3c/he_2p_sub.py readc2|readboth|readch OMEGA CHANNEL[,CHANNEL] [KAPPA ...]
          (the same readings in the given channels only: steep functions with c <= 2 in ³Fᵒ and ³Dᵒ (readc2), steep pairs
          in both orders (readboth), or the bases of read (readch, run 56))
"""
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import derive_odd_channels as dc  # noqa: E402
import he_2p_odd as odd  # noqa: E402
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pe import lin, mono, mul  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq
DPS = 200


# ------------------------------------------------------------------------------------------------------------------
# bras and kets

def bra_basis(channel, kn, phi, Z=2, lam=1, act=True):
    """First half of H F_n (act) or of F_n (not act) as [(kind c, monomials, Primitive)]: sum_c P[t_c] K_{kn,c} phi."""
    if not act:
        return [(kn, mono(phi.a, phi.b, phi.c), phi)]
    return [(c, mon, phi) for (b, c), mon in odd.couplings(channel, phi, Z, lam).items() if b == kn]


def ket_basis(channel, kl, phi):
    """The whole basis function F_l = P[t_kl] phi - s P[t_partner] phi~ as a ket {kind: [(monomials, Primitive)]}."""
    g = phi.swapped()
    sx = dc.EXCHANGE_SIGN[channel]
    out = {kl: [(mono(phi.a, phi.b, phi.c), phi)]}
    out.setdefault(dc.PARTNER[channel][kl], []).append((lin((-sx, mono(g.a, g.b, g.c))), g))
    return out


def tplus_first_half(channel, f, form):
    """The first half of the channel's part of T+ Phi_f as a bra [(kind c, monomials, Primitive)] (he_2p_odd's
    tplus_source without its exchange half)."""
    out = []
    for c, items in dc.TPLUS[channel][form].items():
        for name, cf in items:
            out.append((c, lin((Q(cf.numerator, cf.denominator), odd._FUNCTIONS[name](f))), f))
    return out


def pair_terms(channel, bra, ket):
    """{(A, B): {(i, j, k): coefficient}}: <bra|ket>/2 before integration (bra a first half, ket a whole function)."""
    C = odd.contractions(channel)
    out = {}
    for c, bmon, bp in bra:
        for c2, items in ket.items():
            w = mul(C[(c, c2)], bmon)
            for monos, kp in items:
                acc = out.setdefault((bp.alpha + kp.alpha, bp.beta + kp.beta), {})
                for idx, v in mul(w, monos).items():
                    acc[idx] = acc.get(idx, 0) + v
    return out


# ------------------------------------------------------------------------------------------------------------------
# integrals

class Integrator:
    """Exact IntegralTable values for i, j, k >= -1; the closed forms (200 digits) for one index at -2."""

    def __init__(self, dps=DPS):
        self.dps = dps
        self.tables = {}
        self.sing = {}
        self.patterns = {}

    def table(self, A, B, need):
        t = self.tables.get((A, B))
        if t is None or t.max_index < need:
            t = IntegralTable(A, B, max(need + 4, 24))
            self.tables[(A, B)] = t
        return t

    def singular(self, idx, A, B):
        key = (idx, A, B)
        if key not in self.sing:
            import he_pl2
            import he_pl3_sub
            i, j, k = idx
            sa, sb = str(A), str(B)
            if j == -2 and i >= -1 and k >= -1:
                v, pat = he_pl3_sub.rm2_exact(i, k, sa, sb, self.dps), "r2^-2"
            elif i == -2 and j >= -1 and k >= -1:
                v, pat = he_pl3_sub.rm2_exact(j, k, sb, sa, self.dps), "r1^-2"
            elif k == -2 and i >= -1 and j >= -1:
                v, pat = he_pl2.r2_exact(i, j, sa, sb, self.dps), "r^-2"
            else:
                raise ValueError(f"no closed form for the index triple {idx}")
            self.sing[key] = v
            self.patterns[pat] = self.patterns.get(pat, 0) + 1
        return self.sing[key]

    def integrate(self, terms):
        """(exact part as fmpq, singular part as mpf at self.dps, number of singular monomials) of sum coef * I."""
        ex, ns = Q(0), 0
        with mp.workdps(self.dps):
            sing = mp.mpf(0)
            for (A, B), mons in terms.items():
                need = max((max(i, j) + k + 3 for (i, j, k) in mons), default=0)
                tab = None
                for idx, v in mons.items():
                    if v == 0:
                        continue
                    if min(idx) >= -1:
                        if tab is None:
                            tab = self.table(A, B, need)
                        ex += v * tab.value(*idx)
                    else:
                        sing += mp.mpf(int(v.p)) / int(v.q) * self.singular(idx, A, B)
                        ns += 1
        return ex, sing, ns


def _arb(ex, sing, dps=DPS):
    if sing == 0:
        return flint.arb(ex)
    with mp.workdps(dps):
        return flint.arb(ex) + flint.arb(mp.nstr(sing, dps - 5))


# ------------------------------------------------------------------------------------------------------------------
# matrices and vectors

def h_source_parts(channel, basis, kets, Z=2, lam=1, act=True, integ=None):
    """[n][j] = (exact, singular, count) of <H F_n|ket_j> (act) or <F_n|ket_j>, divided by pi^2, summed over components."""
    integ = Integrator() if integ is None else integ
    out = []
    for kn, phi in basis:
        bra = bra_basis(channel, kn, phi, Z, lam, act)
        row = []
        for ket in kets:
            ex, sg, ns = integ.integrate(pair_terms(channel, bra, ket))
            with mp.workdps(integ.dps):  # run 55: 2 * sg at mpmath's default 53 bits rounded every singular part
                row.append((2 * ex, 2 * sg, ns))
        out.append(row)
    return out


def exact_matrix(parts):
    """The parts as an fmpq_mat when no singular integral occurred (else ValueError)."""
    n, m = len(parts), len(parts[0]) if parts else 0
    M = flint.fmpq_mat(n, m)
    for i in range(n):
        for j in range(m):
            ex, sg, ns = parts[i][j]
            if ns:
                raise ValueError("singular integrals present")
            M[i, j] = ex
    return M


def arb_matrix(parts, prec=384):
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, m = len(parts), len(parts[0]) if parts else 0
        M = flint.arb_mat(n, m)
        for i in range(n):
            for j in range(m):
                ex, sg, _ = parts[i][j]
                M[i, j] = _arb(ex, sg)
        return M
    finally:
        flint.ctx.prec = old


def h_x_matrix(channel, basis, p_basis, Z=2, lam=1, integ=None, prec=384):
    """<H F_n|X_f> / pi^2 (velocity form) as an arb_mat (n_basis x n_p), and the count of singular monomials."""
    kets = [odd.tplus_source(channel, f, "vel") for f in p_basis]
    parts = h_source_parts(channel, basis, kets, Z, lam, True, integ)
    return arb_matrix(parts, prec), sum(p[2] for row in parts for p in row)


def sigma_matrix(channel, basis, p_basis, E, Z=2, lam=1, integ=None, prec=384, Bv=None):
    """sigma[n, f] = E b[n, f] - <H F_n|X_f> (arb_mat), b = he_2p_odd.source_matrix (velocity)."""
    Bv = odd.source_matrix(channel, basis, p_basis, "vel") if Bv is None else Bv
    HX, ns = h_x_matrix(channel, basis, p_basis, Z, lam, integ, prec)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return flint.arb(E) * flint.arb_mat(Bv) - HX, ns
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------------------------
# ³Pᵒ on R3c's po basis, F_k = x1 phi_k - x2 phi_k(2, 1) (written before W3 started). By po.py's identity (2) the first
# half of H F_k is x1 a_k + x2 b_k, a = K0 phi - phi_1/r1 - phi_r/r, b = phi_r/r, and
# <x1 a + x2 b|x1 A + x2 B> = Int [a (r1^2 A + d B) + b (d A + r2^2 B)], d = r1 . r2 (he_pl3_sub.p_vectors' pairing).

R2SQ = {(0, 2, 0): Q(1)}


def po_bra(phi, Z=2, lam=1, act=True):
    """(a, b) of the first half x1 a + x2 b of H F (act) or of F (not act), as monomials on phi's exponentials."""
    import po
    if not act:
        return mono(phi.a, phi.b, phi.c), {}
    K0, f, f1, f2, fr = po.k0_action(phi, to_fmpq(Z), to_fmpq(lam))
    fr_r = mul(fr, mono(0, 0, -1))
    return lin((1, K0), (-1, mul(f1, mono(-1, 0, 0))), (-1, fr_r)), fr_r


def po_ket_basis(phi):
    """The whole po function x1 phi - x2 phi~ as a ket {1: [(monomials, Primitive)], 2: [...]} (x1 and x2 parts)."""
    g = phi.swapped()
    return {1: [(mono(phi.a, phi.b, phi.c), phi)], 2: [(lin((-1, mono(g.a, g.b, g.c))), g)]}


def po_first_half(f, form):
    """(a, b) of the first half of the ³Pᵒ part of T+ Phi_f (derive_odd_channels.TPLUS_PO, as he_2p_odd.tplus_po_source
    without its exchange half), on f's exponentials."""
    parts = {1: {}, 2: {}}
    for v, items in dc.TPLUS_PO[form].items():
        for name, m in items:
            parts[v] = lin((1, parts[v]), (1, mul(odd._fmpq_poly(m), odd._FUNCTIONS[name](f))))
    return parts[1], parts[2]


def po_pair_terms(bra, phi, ket):
    """{(A, B): {(i, j, k): coefficient}} of <x1 a + x2 b|ket> (bra = (a, b) on phi's exponentials, a first half)."""
    a, b = bra
    out = {}
    for mons, wA, wB in ((a, R1SQ, DOT), (b, DOT, R2SQ)):
        if not mons:
            continue
        for v, w in ((1, wA), (2, wB)):
            ww = mul(w, mons)
            for monos, kp in ket.get(v, []):
                acc = out.setdefault((phi.alpha + kp.alpha, phi.beta + kp.beta), {})
                for idx, c in mul(ww, monos).items():
                    acc[idx] = acc.get(idx, 0) + c
    return out


R1SQ = {(2, 0, 0): Q(1)}
DOT = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}


def po_parts(basis, kets, Z=2, lam=1, act=True, integ=None):
    """[n][j] = (exact, singular, count) of <H F_n|ket_j> (act) or <F_n|ket_j> on the po basis, / pi^2."""
    integ = Integrator() if integ is None else integ
    out = []
    for phi in basis:
        bra = po_bra(phi, Z, lam, act)
        row = []
        for ket in kets:
            ex, sg, ns = integ.integrate(po_pair_terms(bra, phi, ket))
            with mp.workdps(integ.dps):  # run 55: 2 * sg at mpmath's default 53 bits rounded every singular part
                row.append((2 * ex, 2 * sg, ns))
        out.append(row)
    return out


def po_sigma_matrix(basis, p_basis, E, Z=2, lam=1, integ=None, prec=384, Bv=None):
    """sigma[n, f] = E b[n, f] - <H F_n|Y_f> on the po basis (arb_mat), b = he_2p_odd.po_source_vector (velocity)."""
    if Bv is None:
        Bv = flint.fmpq_mat(len(basis), len(p_basis))
        for j, f in enumerate(p_basis):
            cv = odd.po_source_vector(basis, f, "vel")
            for i in range(len(basis)):
                Bv[i, j] = cv[i, 0]
    parts = po_parts(basis, [odd.tplus_po_source(f, "vel") for f in p_basis], Z, lam, True, integ)
    HY = arb_matrix(parts, prec)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return flint.arb(E) * flint.arb_mat(Bv) - HY, sum(p[2] for row in parts for p in row)
    finally:
        flint.ctx.prec = old


def po_check_s1(basis, p_basis):
    out = {}
    for form in ("vel", "len"):
        mine = exact_matrix(po_parts(basis, [odd.tplus_po_source(f, form) for f in p_basis], act=False))
        ref = flint.fmpq_mat(len(basis), len(p_basis))
        for j, f in enumerate(p_basis):
            cv = odd.po_source_vector(basis, f, form)
            for i in range(len(basis)):
                ref[i, j] = cv[i, 0]
        out[form] = mine == ref
    return out


def po_check_s2(basis, Z=2, lam=1, H=None):
    import po
    H = po.build_matrices(basis, Z, sign=-1, lam=lam)[0] if H is None else H
    mine = exact_matrix(po_parts(basis, [po_ket_basis(g) for g in basis], Z, lam, True))
    return mine == H, H


def po_check_s3(Z=2, omega=2, others=(("3/5", "2"),), prec=384):
    """(S3) for ³Pᵒ on he_2p_odd.tplus_po_identity's basis (omega >= 2 holds the length functions)."""
    import po
    Z = to_fmpq(Z)
    basis = po.po_set(omega, Z / 2, Z) + po.po_set(omega, Z, Z / 2)
    for al, be in others:
        basis += po.po_set(omega, al, be)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    H0, S = po.build_matrices(basis, Z, sign=-1, lam=0)
    integ = Integrator()
    sig, ns = po_sigma_matrix(basis, [f0], E0, Z, 0, integ, prec)
    l = odd.po_source_vector(basis, f0, "len")
    c = S.solve(l)
    yy = integ.integrate(po_pair_terms(po_first_half(f0, "vel"), f0, odd.tplus_po_source(f0, "vel")))
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        lhs = (flint.arb_mat(c).transpose() * sig)[0, 0]
        rhs = 4 * _arb(yy[0], yy[1])
        return dict(lhs=lhs, rhs=rhs, diff=lhs - rhs, n=len(basis), sing_sigma=ns, sing_xx=yy[2],
                    patterns=dict(integ.patterns))
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------------------------
# checks

def check_s1(channel, basis, p_basis):
    """(S1): the pairing with the identity in place of H equals source_matrix (both forms), exactly."""
    out = {}
    for form in ("vel", "len"):
        kets = [odd.tplus_source(channel, f, form) for f in p_basis]
        mine = exact_matrix(h_source_parts(channel, basis, kets, act=False))
        out[form] = mine == odd.source_matrix(channel, basis, p_basis, form)
    return out


def check_s2(channel, basis, Z=2, lam=1, H=None):
    """(S2): <H F_n|F_l> through this route equals fast_matrices' H[n, l], every entry, exactly."""
    H = odd.fast_matrices(channel, basis, Z, lam)[0] if H is None else H
    kets = [ket_basis(channel, kl, g) for kl, g in basis]
    mine = exact_matrix(h_source_parts(channel, basis, kets, Z, lam, True))
    return mine == H, H


def check_s3(channel, Z=2, omega=1, others=(("3/5", "2"),), prec=384):
    """(S3) on 1s2p (lam = 0): returns (c^T sigma, 2 <X|X>, their difference) as arb, and the singular counts."""
    Z = to_fmpq(Z)
    basis = odd.odd_set(channel, omega, Z / 2, Z) + odd.odd_set(channel, omega, Z, Z / 2)
    for al, be in others:
        basis += odd.odd_set(channel, omega, al, be)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    E0 = -Z * Z / 2 - Z * Z / 8
    H0, S = odd.fast_matrices(channel, basis, Z, lam=0)
    integ = Integrator()
    sig, ns = sigma_matrix(channel, basis, [f0], E0, Z, 0, integ, prec)
    l = odd.source_matrix(channel, basis, [f0], "len")
    c = S.solve(l)
    xx = integ.integrate(pair_terms(channel, tplus_first_half(channel, f0, "vel"), odd.tplus_source(channel, f0, "vel")))
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        lhs = (flint.arb_mat(c).transpose() * sig)[0, 0]
        rhs = 2 * 2 * _arb(xx[0], xx[1])
        return dict(lhs=lhs, rhs=rhs, diff=lhs - rhs, n=len(basis), sing_sigma=ns, sing_xx=xx[2],
                    patterns=dict(integ.patterns))
    finally:
        flint.ctx.prec = old


def check_s4(integ, count=6):
    """(S4): up to `count` singular integrals of each pattern that integ evaluated, against he_pl2.quad_I (80 digits):
    [(pattern, idx, A, B, relative difference)]."""
    import he_pl2
    seen, out = {}, []
    for (idx, A, B), v in sorted(integ.sing.items(), key=lambda t: (t[0][0], str(t[0][1]), str(t[0][2]))):
        pat = "r1^-2" if idx[0] == -2 else ("r2^-2" if idx[1] == -2 else "r^-2")
        if seen.get(pat, 0) >= count:
            continue
        seen[pat] = seen.get(pat, 0) + 1
        q = he_pl2.quad_I(idx[0], idx[1], idx[2], 0, str(A), str(B))
        with mp.workdps(60):
            out.append((pat, idx, A, B, abs(mp.mpf(v) / q - 1)))
    return out


def model_p_basis():
    """A model P state's primitives (not a helium state): omega 1 on (1, 2) and (3/5, 2), as he_2p_w.SETS' style."""
    import he_2p_channels as hc
    return hc.p_basis_of(1, [(Fraction(1), Fraction(2)), (Fraction(3, 5), Fraction(2))])


def checks(verbose=True):
    res = {}
    pb = model_p_basis()
    for ch in ("Fo", "Do"):
        basis = odd.model_basis(ch, omega=1)
        t = time.time()
        res[(ch, "S1")] = check_s1(ch, basis, pb)
        ok1, _ = check_s2(ch, basis, lam=1)
        ok0, _ = check_s2(ch, basis, lam=0)
        res[(ch, "S2")] = (ok1, ok0)
        r3 = check_s3(ch)
        res[(ch, "S3")] = r3
        if verbose:
            print(f"{ch}: model basis {len(basis)} functions, model P state {len(pb)} primitives "
                  f"({time.time() - t:.1f} s)", flush=True)
            print(f"  (S1) identity in place of H gives source_matrix exactly: velocity {res[(ch, 'S1')]['vel']}, "
                  f"length {res[(ch, 'S1')]['len']}", flush=True)
            print(f"  (S2) <H F_n|F_l> by this route equals fast_matrices' H exactly: lam 1 {ok1}, lam 0 {ok0}", flush=True)
            print(f"  (S3) 1s2p ({r3['n']} functions): c^T sigma = {r3['lhs'].str(30)}, 2<X|X> = {r3['rhs'].str(30)}, "
                  f"difference {r3['diff'].str(3)}; singular monomials {r3['sing_sigma']} in sigma, {r3['sing_xx']} in "
                  f"<X|X>, patterns {r3['patterns']}", flush=True)
    import po
    basis = po.po_set(2, "1", "2") + po.po_set(2, "3/5", "2")
    t = time.time()
    res[("Po", "S1")] = po_check_s1(basis, pb)
    ok1, _ = po_check_s2(basis, lam=1)
    ok0, _ = po_check_s2(basis, lam=0)
    res[("Po", "S2")] = (ok1, ok0)
    r3 = po_check_s3()
    res[("Po", "S3")] = r3
    if verbose:
        print(f"Po: R3c's po basis, omega 2 on (1, 2) and (3/5, 2), {len(basis)} functions, model P state {len(pb)} "
              f"primitives ({time.time() - t:.1f} s)", flush=True)
        print(f"  (S1) identity in place of H gives po_source_vector exactly: velocity {res[('Po', 'S1')]['vel']}, "
              f"length {res[('Po', 'S1')]['len']}", flush=True)
        print(f"  (S2) <H F_n|F_l> by this route equals po.build_matrices' H exactly: lam 1 {ok1}, lam 0 {ok0}", flush=True)
        print(f"  (S3) 1s2p on tplus_po_identity's basis ({r3['n']} functions): c^T sigma = {r3['lhs'].str(30)}, 2<Y|Y> = "
              f"{r3['rhs'].str(30)}, difference {r3['diff'].str(3)}; singular monomials {r3['sing_sigma']} in sigma, "
              f"{r3['sing_xx']} in <Y|Y>, patterns {r3['patterns']}", flush=True)
    return res


# ------------------------------------------------------------------------------------------------------------------
# readings on the shared 2³P states (estimates)

def readings(omega, steep=(), prec=384, channels=("Fo", "Do", "Po"), st=None, show=None, steep_max_c=1,
             steep_both=False):
    """Per channel the readings of the docstring; show(L, d) is called as each channel is done (so a run stopped part
    way keeps what it made)."""
    import he_2p_t0 as t0
    from states import STATE_SETUPS, solve_state
    st = solve_state("2^3P", omega, prec=prec) if st is None else st
    chan = t0.t_chan(omega, STATE_SETUPS["2^3P"]["sets"], steep=steep, steep_max_c=steep_max_c, steep_both=steep_both)
    out = dict(omega=omega, steep=steep, n_p=len(st.basis), E=st.energy, ch={})
    for L in channels:
        basis = chan[L]
        t = time.time()
        integ = Integrator()
        if L == "Po":
            import po
            H, S = po.build_matrices(basis, 2, sign=-1)
            Bv = flint.fmpq_mat(len(basis), len(st.basis))
            for j, f in enumerate(st.basis):
                cv = odd.po_source_vector(basis, f, "vel")
                for i in range(len(basis)):
                    Bv[i, j] = cv[i, 0]
            t1 = time.time()
            sig, ns = po_sigma_matrix(basis, st.basis, st.energy, 2, 1, integ, prec, Bv)
        else:
            H, S = odd.fast_matrices(L, basis, 2)
            Bv = odd.source_matrix(L, basis, st.basis, "vel")
            t1 = time.time()
            sig, ns = sigma_matrix(L, basis, st.basis, st.energy, 2, 1, integ, prec, Bv)
        t2 = time.time()
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            xa = flint.arb_mat([[v] for v in st.x])
            N = 6 * st.s
            w = t0.TWEIGHTS[L]
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            b = flint.arb_mat(Bv) * xa
            s = sig * xa
            M0 = Ha - st.energy * Sa
            sub0 = 3 * w * (s.transpose() * M0.solve(s))[0, 0] / (10 * N)
            y = Sa.solve(b)
            dir0 = 3 * w * (y.transpose() * M0 * y)[0, 0] / (10 * N)
            a3t = -3 * w * (s.transpose() * Sa.solve(s))[0, 0] / (10 * N)
            g3t = -3 * w * (b.transpose() * y)[0, 0] / (10 * N)
            out["ch"][L] = dict(n=len(basis), sub0=sub0, dir0=dir0, a3t=a3t, g3t=g3t, sing=ns,
                                patterns=dict(integ.patterns), t_build=t1 - t, t_sigma=t2 - t1)
            if L == "Po":
                out["ch"][L].update(po_own_level(H, S, Ha, Sa, s, b, st.energy, N, w, prec))
        finally:
            flint.ctx.prec = old
        if show is not None:
            show(L, out["ch"][L])
    return out


def po_own_level(H, S, Ha, Sa, s, b, E, N, w, prec, shift=Fraction(-2134, 1000)):
    """The ³Pᵒ channel's own lowest level u (S-normalized; he_2p_pl3.TChannels' inverse iteration): k_p = E - E_low,
    c = u^T b (the direct form's residue A_p = w c^2/N), c_sub = u^T sigma, and that level's part of the k = 0 reading,
    (3/10) w c_sub^2 / ((E_low - E) N) = -(3/10) w c_sub^2 / (k_p N), with the reading without it."""
    from solver import lowest_eigenvalue
    Elow, u = lowest_eigenvalue(H, S, shift, prec=prec)
    u = u * (1 / (u.transpose() * Sa * u)[0, 0].sqrt())
    for _ in range(2):
        rho = (u.transpose() * Ha * u)[0, 0] - flint.arb("1e-35")
        z = (Ha - rho * Sa).solve(Sa * u)
        u = z * (1 / (z.transpose() * Sa * z)[0, 0].sqrt())
        u = flint.arb_mat([[u[i, 0].mid()] for i in range(u.nrows())])
        u = u * (1 / (u.transpose() * Sa * u)[0, 0].sqrt())
    Elow = (u.transpose() * Ha * u)[0, 0]
    kp = E - Elow
    c = (u.transpose() * b)[0, 0]
    cs = (u.transpose() * s)[0, 0]
    pole0 = -3 * w * cs * cs / (10 * kp * N)
    return dict(kp=kp, c=c, c_sub=cs, pole0=pole0)


def print_readings(r):
    print(f"omega {r['omega']} (N_P {r['n_p']}), steep {', '.join(r['steep']) or 'none'}; E = {r['E'].str(15)}", flush=True)
    for L, d in r["ch"].items():
        print_channel(L, d)


def print_channel(L, d):
    print(f"  {L} ({d['n']} functions; matrices {d['t_build']:.1f} s, sigma {d['t_sigma']:.1f} s, {d['sing']} singular "
          f"monomials {d['patterns']}): k = 0, subtracted (3/10) w s^T (H - E S)^-1 s / N = {d['sub0'].str(12)}, direct "
          f"(3/10) w y^T (H - E S) y / N = {d['dir0'].str(12)}, difference {(d['dir0'] - d['sub0']).str(5)}; "
          f"A3 T part -(3/10) w s^T S^-1 s / N = {d['a3t'].str(12)}; G3 T part -(3/10) w b^T S^-1 b / N = "
          f"{d['g3t'].str(12)}", flush=True)
    if "kp" in d:
        print(f"    own level: k_p = {d['kp'].str(6)}, u^T b = {d['c'].str(6)}, u^T sigma = {d['c_sub'].str(6)}, its part of "
              f"the k = 0 reading -(3/10) w (u^T sigma)^2/(k_p N) = {d['pole0'].str(6)}; the reading without it "
              f"{(d['sub0'] - d['pole0']).str(12)}", flush=True)


def main(argv):
    if argv and argv[0] in ("read", "readc2", "readboth", "readch"):
        # readc2 / readboth OMEGA CHANNEL[,CHANNEL] KAPPA ...: trials of section 67 in ³Fᵒ and ³Dᵒ: steep functions with
        # c <= 2, or steep pairs in both orders (c <= 1); readch (run 56): the given channels only, bases as in read
        if argv[0] in ("readc2", "readboth", "readch"):
            omega, chans, steep = int(argv[1]), tuple(argv[2].split(",")), tuple(argv[3:])
            mc, both = {"readc2": (2, False), "readboth": (1, True), "readch": (1, False)}[argv[0]]
        else:
            omega, chans, steep, mc, both = int(argv[1]), ("Fo", "Do", "Po"), tuple(argv[2:]), 1, False
        print(f"omega {omega}, steep {', '.join(steep) or 'none'}, steep c <= {mc} in ³Fᵒ and ³Dᵒ, both orders {both}, "
              f"channels {', '.join(chans)} (each channel printed when done)", flush=True)
        r = readings(omega, steep, channels=chans, show=print_channel, steep_max_c=mc, steep_both=both)
        print(f"  (N_P {r['n_p']}; E = {r['E'].str(15)})", flush=True)
        return
    t = time.time()
    checks()
    integ = Integrator()
    pb = model_p_basis()
    for ch in ("Fo", "Do"):
        basis = odd.model_basis(ch, omega=1) + [(k, f) for k, f in odd.odd_set(ch, 1, "10", "3/5") if f.a <= 1]
        _, ns = sigma_matrix(ch, basis, pb, Q(-2), 2, 1, integ)
    rows = check_s4(integ)
    for pat, idx, A, B, rel in rows:
        print(f"(S4) {pat} {idx} at (A, B) = ({A}, {B}): closed form against quadrature, relative {mp.nstr(rel, 3)}",
              flush=True)
    print(f"(S4) patterns evaluated on the model bases with a steep pair (10, 3/5): {integ.patterns}; "
          f"{time.time() - t:.1f} s in all", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
