"""W3c (blind checker), run 46: exact overlap and Hamiltonian matrices of the odd-parity channels ³Dᵒ and ³Fᵒ of 2³P, for
P_L3 of 2³P (NOTES.md section 60). No helium number, no rule, no integral over k; checked on model bases only.

Basis, spatially antisymmetric (triplets); one element per kind b and phi = r1^a r2^b r^c exp(-alpha r1 - beta r2):

    E = u - P12 u,   u = P[t_b] phi(1, 2),   P12 u = s P[t_pb] phi(2, 1),

with the tensors, partners pb and exchange signs s of derive_odd_channels.py:
  ³Fᵒ: kinds 1 (t_1 = r1 r1 r1) and 3 (t_3 = sym(r1 r1 r2)), partners 2 and 4, s = +1: E = P[t_b] phi(1, 2) - P[t_pb] phi(2, 1);
  ³Dᵒ: kind 1 (t_A = r1 c + c r1, c = r1 x r2), partner 2 (t_B = r2 c + c r2), s = -1: E = P[t_A] phi(1, 2) + P[t_B] phi(2, 1).
Kinds 1 and 3 of ³Fᵒ give the degrees (3, 0) and (2, 1) of the electron pair, their partners (0, 3) and (1, 2).

Matrix elements, summed over every Cartesian component and divided by pi^2 (the S7 convention of integrals.py):

    <E_a|X|E_b> = 2 (<u_a|X|u_b> - <u_a|X|P12 u_b>) = 2 (<P[t_a] f|X|P[t_b] g> - s <P[t_a] f|X|P[t_pb] g~>),  g~ = g(2, 1),
    <P[t_a] f|P[t_c] g> = Int C_ac f g,    <P[t_a] f|H|P[t_b] g> = sum_c Int C_ac f (K_bc g),

with the contractions C (derive_odd_channels.contraction_monomials, computed by SymPy at import) and the couplings K from
its table LAP (identity (1) there): K_bb g = H_S g - (n1 g_1/r1 + n2 g_2/r2 + nr g_r/r)/2, K_bc g = -(m/2) g_r/r. H_S is the
S-state form of H (as in R3c's de.py), with the electron repulsion lam/r (lam = 1 for helium; lam = 0 for the
non-interacting checks). H comes out of a non-symmetric formula, so its exact symmetry tests K against C.

Exact checks (main and tests/test_w3c_2p_odd.py; model bases, rational arithmetic):
  (O1) H and S exactly symmetric; S positive definite (arb Cholesky).
  (O2) lam = 0: the antisymmetrized non-interacting eigenstates that lie in the basis satisfy (H - E S) e_k = 0 exactly,
       against every function of the basis: ³Fᵒ 1s4f (kind 1, alpha = Z/4, beta = Z; E = -Z^2/2 - Z^2/32) and 2p3d (kind 3,
       alpha = Z/3, beta = Z/2; E = -Z^2/8 - Z^2/18); ³Dᵒ 2p3d (kind 1, alpha = Z/3, beta = Z/2).
  (O3) one diagonal overlap in closed form by SymPy (separable radial integrals; the cross term vanishes by parity).
  (O4) the sources of P_L3's T+ in both channels (tplus_source, from derive_odd_channels (4)): on the non-interacting 1s2p
       state Phi0 (E0 = -Z^2/2 - Z^2/8), T+ = (i/2)[Q2, H0] gives b = -(1/2) (H0 - E0 S) S^-1 l exactly, b the velocity
       source vector and l the length one, when the length functions lie in the basis (they do on the pairs (Z/2, Z) and
       (Z, Z/2)). Tests the sources against the matrices' one-body parts. The same for the ³Pᵒ part of T+ on R3c's po basis
       (tplus_po_identity; po.build_matrices with lam = 0). On 1s2p (no r dependence) the terms in q = phi_r/r vanish, so
       (O4) does not test them; they rest on derive_odd_channels' SymPy check (4), whose tables TPLUS and TPLUS_PO this
       code reads directly.
Run:  python helium/checks/w3c/he_2p_odd.py            (the checks, with timings)
      python helium/checks/w3c/he_2p_odd.py sabotage   (the checks with a coupling or a contraction broken on purpose)
      python helium/checks/w3c/he_2p_odd.py time OMEGA [KAPPA,...] [slow]   (build times on a larger model basis)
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

import derive_odd_channels as dc  # noqa: E402
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pe import C1, C2, HALF, Q, d1, d2, dr, lin, mono, mul  # noqa: E402
from solver import Primitive  # noqa: E402

BASE_KINDS = {"Fo": (1, 3), "Do": (1,)}


def _fmpq_poly(poly):
    return {k: Q(v.numerator, v.denominator) for k, v in poly.items()}


_CONTRACTIONS = {}


def contractions(channel):
    if channel not in _CONTRACTIONS:
        _CONTRACTIONS[channel] = {key: _fmpq_poly(p) for key, p in dc.contraction_monomials(channel).items()}
    return _CONTRACTIONS[channel]


def couplings(channel, prim, Z, lam=1):
    """{(b, c): K_bc g as monomials (times g's exponential)} for every kind b of the channel."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    lap1 = lin((1, d1(f1, al)), (2, mul(f1, mono(-1, 0, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (2, mul(C1, dr(f1))))
    lap2 = lin((1, d2(f2, be)), (2, mul(f2, mono(0, -1, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (-2, mul(C2, dr(f2))))
    V = lin((-Z, mono(-1, 0, 0)), (-Z, mono(0, -1, 0)), (lam, mono(0, 0, -1)))
    hs = lin((-HALF, lap1), (-HALF, lap2), (1, mul(V, f)))
    f1r1, f2r2, frr = mul(f1, mono(-1, 0, 0)), mul(f2, mono(0, -1, 0)), mul(fr, mono(0, 0, -1))
    out = {}
    for (b, c), coef in dc.LAP[channel].items():
        if b == c:
            n1, n2, nr = coef
            out[(b, c)] = lin((1, hs), (Q(-n1, 2), f1r1), (Q(-n2, 2), f2r2), (Q(-nr, 2), frr))
        else:
            out[(b, c)] = lin((Q(-coef, 2), frr))
    return out


class Elements:
    def __init__(self, channel, max_power):
        self.channel = channel
        self.C = contractions(channel)
        self.max_index = 2 * max_power + 18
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

    def pair(self, a, f, b, g, Z, lam):
        """(<P[t_a] f|P[t_b] g>, <P[t_a] f|H|P[t_b] g>)."""
        s = self.integral(f, self.C[(a, b)], mono(g.a, g.b, g.c), g)
        h = Q(0)
        for (bb, c), mon in couplings(self.channel, g, Z, lam).items():
            if bb == b:
                h += self.integral(f, self.C[(a, c)], mon, g)
        return s, h


def build_matrices(channel, basis, Z=2, lam=1):
    """Exact (H, S) as flint.fmpq_mat, divided by pi^2 and summed over components, on basis = [(kind, Primitive)]."""
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    el = Elements(channel, max(f.a + f.b + f.c for _, f in basis))
    sgn = dc.EXCHANGE_SIGN[channel]
    n = len(basis)
    S = flint.fmpq_mat(n, n)
    H = flint.fmpq_mat(n, n)
    for i, (ka, f) in enumerate(basis):
        for j, (kb, g) in enumerate(basis):
            s1, h1 = el.pair(ka, f, kb, g, Z, lam)
            s2, h2 = el.pair(ka, f, dc.PARTNER[channel][kb], g.swapped(), Z, lam)
            S[i, j] = 2 * (s1 - sgn * s2)
            H[i, j] = 2 * (h1 - sgn * h2)
    return H, S


def odd_ket(channel, kb, g, Z, a, lam=1, cache=None):
    """{(alpha, beta): (S poly, H poly)} of the channel function of kind kb on g as a ket, against bras of kind a:
    pair(a, f, kb, g) - s pair(a, f, PARTNER[kb], g~), as build_matrices (the form of he_2p_fastmat.de_ket)."""
    import he_2p_fastmat as fm
    C = contractions(channel)
    sgn = dc.EXCHANGE_SIGN[channel]
    out = {}
    for h, b, s in ((g, kb, 1), (g.swapped(), dc.PARTNER[channel][kb], -sgn)):
        key = (h.a, h.b, h.c, h.alpha, h.beta)
        if cache is not None and key in cache:
            K = cache[key]
        else:
            K = couplings(channel, h, Z, lam)
            if cache is not None:
                cache[key] = K
        sp = mul(C[(a, b)], mono(h.a, h.b, h.c))
        hp = {}
        for (bb, c), mon in K.items():
            if bb == b:
                hp = lin((1, hp), (1, mul(C[(a, c)], mon)))
        fm._merge(out, (h.alpha, h.beta), fm._scaled(sp, s), fm._scaled(hp, s))
    return out


def fast_matrices(channel, basis, Z=2, lam=1, stats=None):
    """Exact (H, S) of build_matrices(channel, basis, Z, lam), by he_2p_fastmat's block products (FLINT, in C)."""
    import he_2p_fastmat as fm
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    kinds = sorted({k for k, _ in basis})
    cache = {}
    S, H = fm.block_build(basis, lambda ka: [odd_ket(channel, kb, g, Z, ka, lam, cache) for kb, g in basis], kinds,
                          2 * max(f.a + f.b + f.c for _, f in basis) + 18, len(basis), 2, stats)
    return 2 * H, 2 * S


def odd_set(channel, omega, alpha, beta, kinds=None):
    """[(kind, Primitive)]: every (a, b, c) with a + b + c <= omega, for each base kind of the channel."""
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    out = []
    for kind in (BASE_KINDS[channel] if kinds is None else kinds):
        for total in range(omega + 1):
            for c in range(total + 1):
                for a in range(total - c + 1):
                    out.append((kind, Primitive(a, total - c - a, c, alpha, beta)))
    return out


# ------------------------------------------------------------------------------------------------------------------
# the T+ source of P_L3 on a ³Pᵒ function Phi_f^l = r1^l f(1, 2) - r2^l f(2, 1)

def _phi(h):
    return mono(h.a, h.b, h.c)


def _U(h):
    f = _phi(h)
    return lin((1, mul(d1(f, h.alpha), mono(-1, 0, 0))), (1, mul(dr(f), mono(0, 0, -1))))


def _W(h):
    f = _phi(h)
    return lin((1, mul(d2(f, h.beta), mono(0, -1, 0))), (1, mul(dr(f), mono(0, 0, -1))))


def _q(h):
    return mul(dr(_phi(h)), mono(0, 0, -1))


_FUNCTIONS = {"phi": _phi, "U": _U, "W": _W, "q": _q}


def tplus_source(channel, f, form, table=None):
    """{kind c: [(monomials, ket Primitive)]}: the channel's part of T+ Phi_f (form 'vel': the real factor of -i T+;
    form 'len': Q2 Phi_f) as sum_c P[t_c] s_c. First half: derive_odd_channels.TPLUS (checked there by SymPy); second half,
    -r2^l f(2, 1) = -P12 (first half): kind c -> s_ex P[t_partner(c)] and F[f] -> SWAP_FUNCTION[F][g], g = f(2, 1)
    (both checked there), with the sign -1."""
    table = dc.TPLUS[channel][form] if table is None else table
    g = f.swapped()
    sx = dc.EXCHANGE_SIGN[channel]
    out = {}
    for c, items in table.items():
        for name, cf in items:
            co = Q(cf.numerator, cf.denominator)
            out.setdefault(c, []).append((lin((co, _FUNCTIONS[name](f))), f))
            pc = dc.PARTNER[channel][c]
            out.setdefault(pc, []).append((lin((-sx * co, _FUNCTIONS[dc.SWAP_FUNCTION[name]](g))), g))
    return out


def _swap_poly(m):
    return {(q, p, s): v for (p, q, s), v in m.items()}


def tplus_po_source(f, form, table=None):
    """{v: [(monomials, ket)]} with the ³Pᵒ part of T+ Phi_f = r1 A + r2 B (v = 1: A, v = 2: B): first half from
    derive_odd_channels.TPLUS_PO (checked there), second half -P12 of it: -(r2 P~ F~[g] + ...), F~ = SWAP_FUNCTION[F]."""
    table = dc.TPLUS_PO[form] if table is None else table
    g = f.swapped()
    out = {1: [], 2: []}
    for v, items in table.items():
        for name, m in items:
            mq = _fmpq_poly(m)
            out[v].append((mul(mq, _FUNCTIONS[name](f)), f))
            out[3 - v].append((lin((-1, mul(_fmpq_poly(_swap_poly(m)), _FUNCTIONS[dc.SWAP_FUNCTION[name]](g)))), g))
    return out


def po_source_vector(basis, f, form, table=None):
    """b_k = <F_k| the ³Pᵒ part of T+ Phi_f> / pi^2 on R3c's po basis F_k = x1 phi_k - x2 phi_k(2, 1) (written before W3
    started): 2 Int phi_k (r1^2 A + d B), as po.build_matrices' S (both functions antisymmetric)."""
    import po
    mp_ = max(max(g.a + g.b + g.c for g in basis), f.a + f.b + f.c) + 4
    el = po.Elements(mp_)
    src = tplus_po_source(f, form, table)
    B = flint.fmpq_mat(len(basis), 1)
    for i, phi in enumerate(basis):
        tot = Q(0)
        for v, weight in ((1, po.R1SQ), (2, po.DOT)):
            for monos, ket in src[v]:
                tot += el.integral(phi, mul(weight, monos), ket)
        B[i, 0] = 2 * tot
    return B


def tplus_po_identity(Z=2, omega=2, others=(("3/5", "2"),), table=None):
    """(O4) for ³Pᵒ on R3c's po basis (omega >= 2 holds the length functions, which carry d = r1 . r2)."""
    import po
    Z = to_fmpq(Z)
    basis = po.po_set(omega, Z / 2, Z) + po.po_set(omega, Z, Z / 2)
    for al, be in others:
        basis += po.po_set(omega, al, be)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    H0, S = po.build_matrices(basis, Z, sign=-1, lam=0)
    b = po_source_vector(basis, f0, "vel", table)
    l = po_source_vector(basis, f0, "len")
    E0 = -Z * Z / 2 - Z * Z / 8
    r = 2 * b + (H0 - E0 * S) * S.solve(l)
    return max(abs(r[i, 0]) for i in range(r.nrows())), len(basis), max(abs(b[i, 0]) for i in range(b.nrows()))


def source_matrix(channel, basis, p_basis, form):
    """B[n, f] = <E_n | the channel's part of T+ Phi_f> / pi^2 (exact; summed over components): 2 sum_c Int C_(kn, c) phi_n s_c,
    the source being antisymmetric like E_n."""
    mp_ = max(max(f.a + f.b + f.c for _, f in basis), max(f.a + f.b + f.c for f in p_basis))
    el = Elements(channel, mp_)
    B = flint.fmpq_mat(len(basis), len(p_basis))
    for j, f in enumerate(p_basis):
        src = tplus_source(channel, f, form)
        for i, (kn, phi) in enumerate(basis):
            tot = Q(0)
            for c, items in src.items():
                for monos, ket in items:
                    tot += el.integral(phi, el.C[(kn, c)], monos, ket)
            B[i, j] = 2 * tot
    return B


def tplus_identity(channel, Z=2, omega=1, others=(("3/5", "2"),)):
    """(O4): the exact vector 2 b + (H0 - E0 S) S^-1 l on the 1s2p state, on a model basis with the pairs (Z/2, Z), (Z, Z/2)
    and others; all zero when the sources and the matrices agree. Returns (max |entry|, n, |b|_max)."""
    Z = to_fmpq(Z)
    basis = odd_set(channel, omega, Z / 2, Z) + odd_set(channel, omega, Z, Z / 2)
    for al, be in others:
        basis += odd_set(channel, omega, al, be)
    f0 = Primitive(0, 0, 0, Z / 2, Z)
    H0, S = fast_matrices(channel, basis, Z, lam=0)
    b = source_matrix(channel, basis, [f0], "vel")
    l = source_matrix(channel, basis, [f0], "len")
    E0 = -Z * Z / 2 - Z * Z / 8
    c = S.solve(l)
    r = 2 * b + (H0 - E0 * S) * c
    return max(abs(r[i, 0]) for i in range(r.nrows())), len(basis), max(abs(b[i, 0]) for i in range(b.nrows()))


# ------------------------------------------------------------------------------------------------------------------
# exact checks on model bases

def is_symmetric(M):
    return all(M[i, j] == M[j, i] for i in range(M.nrows()) for j in range(i + 1, M.ncols()))


def positive_definite(S, prec=256):
    """True when arb's Cholesky of S succeeds (S exact, so a failure means S is not positive definite at this precision)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        A = flint.arb_mat(S)
        n = S.nrows()
        L = [[flint.arb(0)] * n for _ in range(n)]
        for j in range(n):
            d = A[j, j] - sum((L[j][k] ** 2 for k in range(j)), flint.arb(0))
            if not d > 0:
                return False
            L[j][j] = d.sqrt()
            for i in range(j + 1, n):
                L[i][j] = (A[i, j] - sum((L[i][k] * L[j][k] for k in range(j)), flint.arb(0))) / L[j][j]
        return True
    finally:
        flint.ctx.prec = old


EIGEN = {  # channel, name: (kind, alpha/Z, beta/Z, E/Z^2) of a non-interacting eigenstate in the basis
    ("Fo", "1s4f"): (1, Q(1, 4), Q(1), -Q(1, 2) - Q(1, 32)),
    ("Fo", "2p3d"): (3, Q(1, 3), Q(1, 2), -Q(1, 8) - Q(1, 18)),
    ("Do", "2p3d"): (1, Q(1, 3), Q(1, 2), -Q(1, 8) - Q(1, 18)),
}


def model_basis(channel, Z=2, omega=2, others=(("3/5", "2"), ("1", "3/2"))):
    """A model basis: every non-interacting eigenstate of EIGEN for the channel (a = b = c = 0) plus omega-sets on
    generic exponent pairs. Not a helium basis of any rule."""
    Z = to_fmpq(Z)
    basis = []
    for (ch, _), (kind, al, be, _e) in EIGEN.items():
        if ch == channel:
            basis.append((kind, Primitive(0, 0, 0, al * Z, be * Z)))
    for al, be in others:
        basis += odd_set(channel, omega, al, be)
    return basis


def eigen_residuals(channel, basis, H0, S, Z=2):
    """{name: max |(H0 - E S)[i, k]| over i} for each non-interacting eigenstate k of EIGEN in the basis (exact)."""
    Z = to_fmpq(Z)
    out = {}
    for (ch, name), (kind, al, be, e) in EIGEN.items():
        if ch != channel:
            continue
        k = next(i for i, (kb, g) in enumerate(basis)
                 if kb == kind and (g.a, g.b, g.c) == (0, 0, 0) and g.alpha == al * Z and g.beta == be * Z)
        E = e * Z * Z
        col = [H0[i, k] - E * S[i, k] for i in range(len(basis))]
        row = [H0[k, i] - E * S[k, i] for i in range(len(basis))]
        out[name] = max(abs(x) for x in col + row)
    return out


def closed_form_overlap(alpha, beta):
    """<E|E> / pi^2 for the ³Fᵒ kind-1 element with a = b = c = 0, by SymPy: 2 Int C_11 f^2 (the exchange term
    Int C_12 f f~ vanishes: C_12 is odd in r2's direction at fixed lengths, as f f~ has no r dependence)."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    al, be = sp.Rational(alpha.p, alpha.q), sp.Rational(beta.p, beta.q)
    c11 = dc.contraction_formulas("Fo")[(1, 1)].coeff(dc.U ** 3)
    rad1 = sp.integrate(r ** 2 * r ** 6 * sp.exp(-2 * al * r), (r, 0, sp.oo))
    rad2 = sp.integrate(r ** 2 * sp.exp(-2 * be * r), (r, 0, sp.oo))
    return 2 * c11 * 16 * rad1 * rad2          # (4 pi)^2 / pi^2 = 16


def checks(channel, Z=2, build=None, basis=None):
    """{(O1) and (O2) results} on the channel's model basis; build defaults to build_matrices."""
    build = build_matrices if build is None else build
    basis = model_basis(channel, Z) if basis is None else basis
    H, S = build(channel, basis, Z)
    H0, S0 = build(channel, basis, Z, lam=0)
    res = eigen_residuals(channel, basis, H0, S, Z)
    return {"H symmetric": is_symmetric(H), "H0 symmetric": is_symmetric(H0), "S symmetric": is_symmetric(S),
            "S0 == S": S0 == S, "S positive definite": positive_definite(S), "eigen residuals zero": all(
                r == 0 for r in res.values()), "residuals": res, "n": len(basis)}


def sabotage(Z=2, build=None):
    """Each change below must make (O1) or (O2) fail: [(description, caught)]. build defaults to fast_matrices (the
    changes act on the couplings and contractions that both builds share)."""
    build = fast_matrices if build is None else build
    out = []
    trials = [("Fo", "LAP (3, 4): -4 -> -3", ("LAP", (3, 4), -3)),
              ("Fo", "LAP (1, 1): n1 6 -> 5", ("LAP", (1, 1), (5, 0, 6))),
              ("Fo", "LAP (4, 2): -6 -> -5", ("LAP", (4, 2), -5)),
              ("Do", "LAP (1, 2): -2 -> -1", ("LAP", (1, 2), -1)),
              ("Do", "LAP (1, 1): nr 6 -> 4", ("LAP", (1, 1), (4, 2, 4))),
              ("Fo", "C_13 times 11/10", ("C", (1, 3), Q(11, 10))),
              ("Do", "C_12 times 11/10", ("C", (1, 2), Q(11, 10)))]
    for channel, desc, (what, key, val) in trials:
        saved_lap = dict(dc.LAP[channel])
        saved_c = _CONTRACTIONS.get(channel)
        try:
            if what == "LAP":
                dc.LAP[channel][key] = val
            else:
                C = dict(contractions(channel))
                for kk in (key, key[::-1]):
                    C[kk] = {m: v * val for m, v in C[kk].items()}
                _CONTRACTIONS[channel] = C
            r = checks(channel, Z, build)
            ok = r["H symmetric"] and r["H0 symmetric"] and r["eigen residuals zero"] and r["S positive definite"]
            out.append((f"{channel}: {desc}", not ok))
        finally:
            dc.LAP[channel].clear()
            dc.LAP[channel].update(saved_lap)
            if saved_c is None:
                _CONTRACTIONS.pop(channel, None)
            else:
                _CONTRACTIONS[channel] = saved_c
    return out


def timing_basis(channel, omega, steep=()):
    """A larger model basis for timings: omega-sets on (3/5, 2) and (1, 3/2), plus, for each steep exponent kappa, the
    omega - 1 set on (kappa, 3/5) (the shape of the rules' steep ladders; not a helium basis of any rule)."""
    basis = odd_set(channel, omega, "3/5", "2") + odd_set(channel, omega, "1", "3/2")
    for kappa in steep:
        basis += odd_set(channel, max(omega - 1, 0), kappa, "3/5")
    return basis


def main(argv=()):
    Z = 2
    if argv and argv[0] == "sabotage":
        for desc, caught in sabotage(Z):
            print(f"sabotage {desc}: caught {caught}")
        return
    if argv and argv[0] == "time":
        omega = int(argv[1])
        steep = tuple(argv[2].split(",")) if len(argv) > 2 else ()
        for channel in ("Fo", "Do"):
            basis = timing_basis(channel, omega, steep)
            t0 = time.time()
            H1, S1 = fast_matrices(channel, basis, Z)
            t1 = time.time()
            line = f"{channel}: timing basis omega {omega}, steep {steep}: n = {len(basis)}; fast build {t1 - t0:.1f} s"
            if len(argv) > 3 and argv[3] == "slow":
                H2, S2 = build_matrices(channel, basis, Z)
                t2 = time.time()
                line += f", slow build {t2 - t1:.1f} s, equal {H1 == H2 and S1 == S2}"
            print(line + f", H symmetric {is_symmetric(H1)}, S symmetric {is_symmetric(S1)}")
        return
    for channel in ("Fo", "Do"):
        for name, build in (("slow", build_matrices), ("fast", fast_matrices)):
            t0 = time.time()
            r = checks(channel, Z, build)
            dt = time.time() - t0
            print(f"{channel} ({name} build): model basis of {r['n']} functions (the eigenstates plus omega 2 on (3/5, 2) "
                  f"and (1, 3/2)); {dt:.1f} s")
            print(f"  (O1) H symmetric {r['H symmetric']}, H0 symmetric {r['H0 symmetric']}, S symmetric "
                  f"{r['S symmetric']}, S0 == S {r['S0 == S']}, S positive definite {r['S positive definite']}")
            for nm, res in r["residuals"].items():
                print(f"  (O2) {nm}: max |(H0 - E S)| over its row and column = {res}")
        basis = model_basis(channel, Z)
        same = build_matrices(channel, basis, Z) == fast_matrices(channel, basis, Z)
        print(f"  slow and fast builds equal entry by entry: {same}")
    f = Primitive(0, 0, 0, Q(3, 5), Q(2))
    H, S = build_matrices("Fo", [(1, f)], Z)
    cf = closed_form_overlap(f.alpha, f.beta)
    print(f"(O3) Fo kind 1, (0, 0, 0; 3/5, 2): S = {S[0, 0]}, SymPy closed form {cf}, equal {str(S[0, 0]) == str(cf)}")
    for channel in ("Fo", "Do"):
        for omega in (1, 2):
            t0 = time.time()
            res, n, bmax = tplus_identity(channel, Z, omega)
            print(f"(O4) {channel}, omega {omega} on (1, 2), (2, 1), (3/5, 2) ({n} functions): max |2 b + (H0 - E0 S) S^-1 l| "
                  f"= {res} (max |b| = {float(bmax):.3g}); {time.time() - t0:.1f} s")
    for omega in (2, 3):
        t0 = time.time()
        res, n, bmax = tplus_po_identity(Z, omega)
        print(f"(O4) Po (R3c's po basis), omega {omega} on (1, 2), (2, 1), (3/5, 2) ({n} functions): max |2 b + (H0 - E0 S) "
              f"S^-1 l| = {res} (max |b| = {float(bmax):.3g}); {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1:])
