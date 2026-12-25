"""W3c (blind checker), run 51: YPP18 appendix C's G3 = (1/5) <p1^i (2 delta^ij r^2 - r^i r^j) p2^j> on 2³P states (NOTES.md
section 64), a new matrix element on pstate.py's primitives, exact in rational arithmetic. No integral over k, no QED number.

For a real P state Phi^k = r1^k F - r2^k F~ (F = phi_f(1, 2), F~ = phi_f(2, 1), one primitive phi_f = r1^a r2^b r^c
exp(-alpha r1 - beta r2) per term), with M^ij = 2 delta^ij r^2 - r^i r^j (r = r1 - r2; d_i M^ij = 0, so p1^i M^ij p2^j is
Hermitian and equals M^ij p1^i p2^j), by parts

    <p1^i M^ij p2^j> N = sum_k Int (d1^i Phi^k) M^ij (d2^j Phi^k),   N = sum_k <Phi^k|Phi^k>   (everything / pi^2).

With d1 h = r1 U1(h) + r2 U2(h), U1 = h_1/r1 + h_r/r, U2 = -h_r/r, and d2 h = r1 V1(h) + r2 V2(h), V1 = -h_r/r,
V2 = h_2/r2 + h_r/r, and <a, b>_M = a^i M^ij b^j = 2 r^2 (a.b) - (a.r)(b.r) (r1.r = r1^2 - d, r2.r = d - r2^2, d = r1.r2),
the sum over k of the bra f's d1 Phi_f and the ket g's d2 Phi_g is nine scalar terms (A = d1 F, B = d1 F~, C = d2 G,
D = d2 G~; delta^ij M^ij = 5 r^2):

    F <r1, C>_M - 5 r^2 F G~ - F <r2, D>_M + r1^2 <A, C>_M - G~ <A, r1>_M - d <A, D>_M - d <B, C>_M + G~ <B, r2>_M
    + r2^2 <B, D>_M.

(GP) checks these nine terms pointwise against SymPy, which applies d1 and d2 to explicit Cartesian Phi^k and contracts
with M directly (check_pointwise). The integrals are R3c's exact tables (po.Elements, written before W3 started). Exact
checks on every matrix built: (GS) the matrix is exactly symmetric, G_fg = G_gf (exchange antisymmetry of Phi; the nine
terms treat bra and ket differently, so this is a real test); (GN) the same decomposition of sum_k Phi_f^k Phi_g^k
reproduces 6 S of pstate.py exactly (the normalization and the pairing of the exponentials).

(GD) the definition side: k P_L3 -> G3 k^2 gives G3 = -(3/10) ||T||^2 - <L^2>/4 + (1/5) <W.P> (`eq:PL3c`), and the printed
G3 needs no Schrodinger equation, so the two must agree as quadratic forms on any P functions. ||T||^2 and <W.P> come
from pairing the source tables directly (Pairer: run 46's T+ sources in ³Pᵒ, ³Dᵒ, ³Fᵒ with weights 3/5, 2/3, 1; run 50's
W sources against he_2p_channels' velocity sources in ³S, ³Pᵉ, ³Dᵉ with weights 1/3, 1/2, 1/4), <L^2> = 2 times the
overlap 6 S. identity_gd checks sym(-(3/10) P_T + (1/5) Q_W - (1/2) 6 S - (1/5) G) = 0 entry by entry, in rationals, on
gd_basis() (a, b, c >= 2, where every product of two sources has non-negative powers; the tables need indices >= -1).

Run:  python helium/checks/w3c/he_2p_g3.py [omega ...]   ((GP), (GS), (GN), (GD) and their sabotage cases on model bases,
                                                          then G3 on the shared 2³P states at these omega)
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
import po  # noqa: E402
from pe import d1, d2, dr, lin, mono, mul  # noqa: E402
from pstate import build_components_p  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq
R1SQ, R2SQ, RSQ = mono(2, 0, 0), mono(0, 2, 0), mono(0, 0, 2)
DOT = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}
ONE = mono(0, 0, 0)
DOTS = {(1, 1): R1SQ, (1, 2): DOT, (2, 1): DOT, (2, 2): R2SQ}          # r_s . r_t
RDOT = {1: lin((1, R1SQ), (-1, DOT)), 2: lin((1, DOT), (-1, R2SQ))}     # r_s . r


def mform(s, t):
    """<r_s, r_t>_M = 2 r^2 (r_s . r_t) - (r_s . r)(r_t . r) as monomials."""
    return lin((2, mul(RSQ, DOTS[(s, t)])), (-1, mul(RDOT[s], RDOT[t])))


MF = {(s, t): mform(s, t) for s in (1, 2) for t in (1, 2)}


def _m(p):
    return mono(p.a, p.b, p.c)


def grad1(p):
    """(U1, U2) of primitive p: d1 p = r1 U1 + r2 U2 (monomials times p's exponential)."""
    m = _m(p)
    q = mul(dr(m), mono(0, 0, -1))
    return {1: lin((1, mul(d1(m, p.alpha), mono(-1, 0, 0))), (1, q)), 2: lin((-1, q))}


def grad2(p):
    """(V1, V2) of primitive p: d2 p = r1 V1 + r2 V2."""
    m = _m(p)
    q = mul(dr(m), mono(0, 0, -1))
    return {1: lin((-1, q)), 2: lin((1, mul(d2(m, p.beta), mono(0, -1, 0))), (1, q))}


def g3_terms(f, g, scale=None):
    """The nine terms as [(bra exponent primitive, monomials, ket exponent primitive)]: sum_k d1 Phi_f^k M d2 Phi_g^k.
    scale: {term index 0..8: factor}, for the sabotage checks only."""
    ft, gt = f.swapped(), g.swapped()
    A, B, C, D = grad1(f), grad1(ft), grad2(g), grad2(gt)
    out = []
    count = [0]

    def add(bra, ket, poly):
        fac = Q(1) if scale is None else Q(scale.get(count[0], 1))
        count[0] += 1
        if poly:
            out.append((bra, lin((fac, poly)), ket))

    # F <r1, C>_M, -5 r^2 F G~, -F <r2, D>_M
    add(f, g, mul(_m(f), lin(*[(1, mul(C[t], MF[(1, t)])) for t in (1, 2)])))
    add(f, gt, mul(_m(f), mul(_m(gt), lin((-5, RSQ)))))
    add(f, gt, mul(_m(f), lin(*[(-1, mul(D[t], MF[(2, t)])) for t in (1, 2)])))
    # r1^2 <A, C>_M, -G~ <A, r1>_M, -d <A, D>_M
    add(f, g, mul(R1SQ, lin(*[(1, mul(mul(A[s], C[t]), MF[(s, t)])) for s in (1, 2) for t in (1, 2)])))
    add(f, gt, mul(_m(gt), lin(*[(-1, mul(A[s], MF[(s, 1)])) for s in (1, 2)])))
    add(f, gt, mul(DOT, lin(*[(-1, mul(mul(A[s], D[t]), MF[(s, t)])) for s in (1, 2) for t in (1, 2)])))
    # -d <B, C>_M, +G~ <B, r2>_M, r2^2 <B, D>_M
    add(ft, g, mul(DOT, lin(*[(-1, mul(mul(B[s], C[t]), MF[(s, t)])) for s in (1, 2) for t in (1, 2)])))
    add(ft, gt, mul(_m(gt), lin(*[(1, mul(B[s], MF[(s, 2)])) for s in (1, 2)])))
    add(ft, gt, mul(R2SQ, lin(*[(1, mul(mul(B[s], D[t]), MF[(s, t)])) for s in (1, 2) for t in (1, 2)])))
    return out


def overlap_terms(f, g):
    """sum_k Phi_f^k Phi_g^k = r1^2 F G - d F G~ - d F~ G + r2^2 F~ G~, in the same format."""
    ft, gt = f.swapped(), g.swapped()
    return [(f, mul(R1SQ, mul(_m(f), _m(g))), g), (f, lin((-1, mul(DOT, mul(_m(f), _m(gt))))), gt),
            (ft, lin((-1, mul(DOT, mul(_m(ft), _m(g))))), g), (ft, mul(R2SQ, mul(_m(ft), _m(gt))), gt)]


def _integrate(el, terms):
    tot = Q(0)
    for bra, poly, ket in terms:
        b0 = Primitive(0, 0, 0, bra.alpha, bra.beta)
        tot += el.integral(b0, poly, ket)
    return tot


def matrix(p_basis, which="g3", scale=None):
    """G_fg = sum_k Int d1 Phi_f^k M d2 Phi_g^k / pi^2 (which = "g3"), or sum_k Int Phi_f^k Phi_g^k / pi^2 ("overlap")."""
    mp_ = max(f.a + f.b + f.c for f in p_basis) + 4
    el = po.Elements(mp_)
    fn = (lambda f, g: g3_terms(f, g, scale)) if which == "g3" else overlap_terms
    n = len(p_basis)
    G = flint.fmpq_mat(n, n)
    for i, f in enumerate(p_basis):
        for j, g in enumerate(p_basis):
            G[i, j] = _integrate(el, fn(f, g))
    return G


def exact_checks(p_basis, scale=None):
    """(GS) max |G - G^T| and (GN) max |overlap - 6 S| (both 0 when right), with max |G|."""
    G = matrix(p_basis, scale=scale)
    n = len(p_basis)
    gs = max(abs(G[i, j] - G[j, i]) for i in range(n) for j in range(n))
    O = matrix(p_basis, "overlap")
    S = build_components_p(list(p_basis))[0]
    gn = max(abs(O[i, j] - 6 * S[i, j]) for i in range(n) for j in range(n))
    return gs, gn, max(abs(G[i, j]) for i in range(n) for j in range(n)), G


def check_pointwise(cases=((1, 0, 1, "3/5", "2"), (0, 2, 1, "5/2", "5/2"), (2, 1, 2, "1", "1/3")), digits=40, scale=None):
    """(GP): SymPy's sum_k (d1^i Phi_f^k) M^ij (d2^j Phi_g^k) at one point, against the nine terms; max relative difference
    over all ordered pairs of the cases."""
    import sympy as sp
    x = sp.symbols("x1:4", real=True)
    y = sp.symbols("y1:4", real=True)
    r1 = sp.sqrt(sum(v ** 2 for v in x))
    r2 = sp.sqrt(sum(v ** 2 for v in y))
    rv = [x[i] - y[i] for i in range(3)]
    r = sp.sqrt(sum(v ** 2 for v in rv))
    point = {x[0]: sp.Rational(3, 10), x[1]: sp.Rational(-7, 10), x[2]: sp.Rational(11, 20),
             y[0]: sp.Rational(-2, 5), y[1]: sp.Rational(1, 4), y[2]: sp.Rational(9, 10)}
    prims = [Primitive(a, b, c, Q(*[int(t) for t in (al.split("/") + ["1"])[:2]]),
                       Q(*[int(t) for t in (be.split("/") + ["1"])[:2]])) for a, b, c, al, be in cases]

    def sym(p, s1, s2):          # phi_p at (s1, s2): r1 -> s1, r2 -> s2
        return s1 ** p.a * s2 ** p.b * r ** p.c * sp.exp(-sp.Rational(int(p.alpha.p), int(p.alpha.q)) * s1
                                                          - sp.Rational(int(p.beta.p), int(p.beta.q)) * s2)

    def Phi(p):
        return [x[k] * sym(p, r1, r2) - y[k] * sym(p, r2, r1) for k in range(3)]

    Mij = [[2 * (1 if i == j else 0) * r ** 2 - rv[i] * rv[j] for j in range(3)] for i in range(3)]
    pv = {"r1": sp.sqrt(sum(point[v] ** 2 for v in x)), "r2": sp.sqrt(sum(point[v] ** 2 for v in y)),
          "r": sp.sqrt(sum((point[x[i]] - point[y[i]]) ** 2 for i in range(3)))}
    worst = 0.0
    for f in prims:
        for g in prims:
            Pf, Pg = Phi(f), Phi(g)
            tot = 0
            for k in range(3):
                g1 = [sp.diff(Pf[k], x[i]) for i in range(3)]
                g2 = [sp.diff(Pg[k], y[j]) for j in range(3)]
                tot += sum(g1[i] * Mij[i][j] * g2[j] for i in range(3) for j in range(3))
            ref = sp.N(tot.subs(point), digits)
            mine = 0
            for bra, poly, ket in g3_terms(f, g, scale):
                ex = sp.exp(-(sp.Rational(int(bra.alpha.p), int(bra.alpha.q)) + sp.Rational(int(ket.alpha.p), int(ket.alpha.q)))
                            * pv["r1"] - (sp.Rational(int(bra.beta.p), int(bra.beta.q))
                                          + sp.Rational(int(ket.beta.p), int(ket.beta.q))) * pv["r2"])
                for (p_, q_, s_), v in poly.items():
                    mine += sp.Rational(int(v.p), int(v.q)) * pv["r1"] ** p_ * pv["r2"] ** q_ * pv["r"] ** s_ * ex
            mine = sp.N(mine, digits)
            worst = max(worst, float(abs(mine - ref) / max(abs(ref), sp.Float("1e-30"))))
    return worst


# ------------------------------------------------------------------------------------------------------------------
# (GD) the definition side exactly: ||T+ Phi||^2 and <w Phi|grad Phi> by pairing the source tables directly (run 51)

VW = {(1, 1): R1SQ, (1, 2): DOT, (2, 1): DOT, (2, 2): R2SQ}          # (r_v . r_w) for the ³Pᵒ vector sources


def _grouped(items):
    """[(monos, ket)] -> the same function with the monomials of each exponential summed."""
    out = {}
    for monos, ket in items:
        key = (ket.alpha, ket.beta)
        out[key] = (lin((1, out[key][0]), (1, monos)), out[key][1]) if key in out else (monos, ket)
    return list(out.values())


class Pairer:
    """<A|B> / pi^2 of two source functions in one channel's own convention (the convention of its S matrix and of its
    source vectors b = <basis|source>, so that b^T S^-1 b tends to <A|A>): ³S scalar (po.Elements), ³Pᵉ (r1 x r2) times
    a scalar (pe.Elements, which carries |r1 x r2|^2), ³Dᵉ, ³Dᵒ, ³Fᵒ sums of P[t_c] s_c (contractions C_cd), ³Pᵒ
    r1 A + r2 B."""

    def __init__(self, max_power):
        import de
        import he_2p_odd as odd
        import pe
        self.de_mod = de
        self.el = {"S": po.Elements(max_power), "Pe": pe.Elements(max_power), "De": de.Elements(max_power),
                   "Fo": odd.Elements("Fo", max_power), "Do": odd.Elements("Do", max_power)}

    @staticmethod
    def _scalar(fn, A, B, weight=None):
        tot = Q(0)
        for ma, ka in _grouped(A):
            b0 = Primitive(0, 0, 0, ka.alpha, ka.beta)
            for mb, kb in _grouped(B):
                m = mul(ma, mb)
                tot += fn(b0, m if weight is None else mul(weight, m), kb)
        return tot

    def pair(self, L, A, B):
        if L in ("S", "Pe"):
            return self._scalar(self.el[L].integral, A, B)
        if L == "Po":
            return sum((self._scalar(self.el["S"].integral, A[v], B[w], VW[(v, w)]) for v in (1, 2) for w in (1, 2)),
                       Q(0))
        el = self.el[L]
        C = self.de_mod.CONTRACTIONS if L == "De" else el.C
        tot = Q(0)
        for c, ia in A.items():
            for d, ib in B.items():
                tot += self._scalar(lambda b0, m, kb, w=C[(c, d)]: el.integral(b0, w, m, kb), ia, ib)
        return tot


def gd_basis():
    """Primitives with a, b, c >= 2 (two exponent pairs): every product of two sources then has non-negative powers. On
    pstate.py's own sets (a, b or c = 0, 1) such products reach r^-2 or r1^-2, below the integral tables' range (>= -1)."""
    return [Primitive(a, b, c, al, be) for (a, b, c) in ((2, 2, 2), (3, 2, 2), (2, 3, 2), (2, 2, 3))
            for (al, be) in ((Q(3, 5), Q(2)), (Q(5, 2), Q(5, 2)))]


def definition_matrices(p_basis, tw=None, ww=None):
    """Exact (P_T, Q_W): P_T[f, g] = sum_L w_L <T_L(f)|T_L(g)> over ³Pᵒ, ³Dᵒ, ³Fᵒ (he_2p_t0.TWEIGHTS, run 46's velocity
    sources), Q_W[f, g] = sum_L W_L <W_L(f)|grad_L(g)> over ³S, ³Pᵉ, ³Dᵉ (he_2p_channels.WEIGHTS; he_2p_w.w_sources and
    he_2p_channels' velocity sources); all / pi^2. On a state x: ||T||^2 N = x^T P_T x, <W.P> N = x^T Q_W x."""
    import he_2p_channels as hc
    import he_2p_odd as odd
    import he_2p_t0 as t0
    import he_2p_w as hw
    tw = t0.TWEIGHTS if tw is None else tw
    ww = hc.WEIGHTS if ww is None else ww
    mp_ = max(f.a + f.b + f.c for f in p_basis) + 8
    pr = Pairer(mp_)
    tsrc = [{"Po": odd.tplus_po_source(f, "vel"), "Do": odd.tplus_source("Do", f, "vel"),
             "Fo": odd.tplus_source("Fo", f, "vel")} for f in p_basis]
    wsrc = [hw.w_sources(f) for f in p_basis]
    vsrc = [{"S": hc.s_source(f, "vel"), "Pe": hc.pe_source(f, "vel"), "De": hc.de_source(f, "vel")} for f in p_basis]
    n = len(p_basis)
    PT, QW = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i in range(n):
        for j in range(n):
            PT[i, j] = sum((tw[L] * pr.pair(L, tsrc[i][L], tsrc[j][L]) for L in ("Po", "Do", "Fo")), Q(0))
            QW[i, j] = sum((ww[L] * pr.pair(L, wsrc[i][L], vsrc[j][L]) for L in ("S", "Pe", "De")), Q(0))
    return PT, QW


def identity_gd(p_basis, G=None, tw=None, ww=None, l2=Q(2)):
    """(GD): the symmetric part of -(3/10) P_T + (1/5) Q_W - (1/2) 6 S - (1/5) G, every entry (zero when the printed G3
    equals the definition -(3/10)||T||^2 - <L^2>/4 + (1/5)<W.P> as a quadratic form, <L^2> = 2 on P functions).
    Returns (max |entry|, max |(1/5) G|, P_T, Q_W)."""
    PT, QW = definition_matrices(p_basis, tw, ww)
    G = matrix(p_basis) if G is None else G
    S = build_components_p(list(p_basis))[0]
    n = len(p_basis)
    R = -Q(3, 10) * PT + Q(1, 10) * (QW + QW.transpose()) - (l2 / 4) * 6 * S - Q(1, 5) * G
    R = (R + R.transpose()) * Q(1, 2)
    return (max(abs(R[i, j]) for i in range(n) for j in range(n)),
            max(abs(G[i, j]) for i in range(n) for j in range(n)) / 5, PT, QW)


def shared_state_g3(omega, prec=384, st=None):
    """G3 = (1/5) x^T G x / N on the shared 2³P state at omega (arb), with the exact checks (GS) and (GN) on its basis."""
    from states import solve_state
    st = st if st is not None else solve_state("2^3P", omega, prec=prec)
    gs, gn, gmax, G = exact_checks(st.basis)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        val = (xa.transpose() * flint.arb_mat(G) * xa)[0, 0] / (6 * st.s) / 5
    finally:
        flint.ctx.prec = old
    return dict(G3=val, GS=gs, GN=gn, gmax=gmax, n_p=len(st.basis))


def model_basis():
    from he_2p_channels import p_basis_of
    return p_basis_of(1, [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))])


def main(argv=()):
    t = time.time()
    gp = check_pointwise()
    print(f"(GP) nine terms against SymPy's direct sum_k d1 Phi_f M d2 Phi_g (3 primitives, 9 ordered pairs, one point): "
          f"max relative difference {gp:.3g}  ({time.time() - t:.1f} s)", flush=True)
    if gp > 1e-30:
        raise AssertionError("(GP) fails")
    t = time.time()
    pb = model_basis()
    gs, gn, gmax, _ = exact_checks(pb)
    print(f"(GS), (GN) on {len(pb)} model P primitives: max |G - G^T| = {gs}, max |overlap - 6 S| = {gn} (max |G| = "
          f"{float(gmax.p) / float(gmax.q):.6g})  ({time.time() - t:.1f} s)", flush=True)
    if gs != 0 or gn != 0:
        raise AssertionError("(GS) or (GN) fails")
    t = time.time()
    gb = gd_basis()
    G = matrix(gb)
    worst, scale, _, _ = identity_gd(gb, G)
    print(f"(GD) definition = appendix C as a quadratic form, on {len(gb)} primitives with a, b, c >= 2: max |sym(-(3/10) P_T"
          f" + (1/5) Q_W - (<L^2>/4) 6S - (1/5) G)| = {worst} (max |G/5| = {float(scale.p) / float(scale.q):.6g})  "
          f"({time.time() - t:.1f} s)", flush=True)
    if worst != 0:
        raise AssertionError("(GD) fails")
    import he_2p_channels as hc
    import he_2p_t0 as t0
    cases = [("T weight of ³Fᵒ times 11/10", dict(tw={**t0.TWEIGHTS, "Fo": t0.TWEIGHTS["Fo"] * Q(11, 10)})),
             ("T weight of ³Pᵒ times 11/10", dict(tw={**t0.TWEIGHTS, "Po": t0.TWEIGHTS["Po"] * Q(11, 10)})),
             ("W weight of ³Dᵉ times 11/10", dict(ww={**hc.WEIGHTS, "De": hc.WEIGHTS["De"] * Q(11, 10)})),
             ("<L^2> = 2 replaced by 11/5", dict(l2=Q(11, 5)))]
    cases += [(f"G term {idx} doubled", dict(G=matrix(gb, scale={idx: 2}))) for idx in (1, 5, 6)]
    for label, kw in cases:
        kw.setdefault("G", G)
        bad, _, _, _ = identity_gd(gb, **kw)
        print(f"(GD) sabotage, {label}: max residual {float(bad.p) / float(bad.q):.3g} "
              f"({'caught' if bad != 0 else 'NOT CAUGHT'})", flush=True)
        if bad == 0:
            raise AssertionError(f"(GD) sabotage not caught: {label}")
    for idx in range(9):
        bad_gs, _, _, _ = exact_checks(pb, {idx: 2})
        print(f"sabotage, term {idx} doubled: (GS) max |G - G^T| = {float(bad_gs.p) / float(bad_gs.q):.3g} "
              f"({'caught' if bad_gs != 0 else 'not caught by (GS)'})", flush=True)
    for idx in range(9):
        bad = check_pointwise(cases=((1, 0, 1, "3/5", "2"), (0, 2, 1, "5/2", "5/2")), scale={idx: 2})
        print(f"sabotage, term {idx} doubled: (GP) max relative difference {bad:.3g} "
              f"({'caught' if bad > 1e-20 else 'NOT CAUGHT'})", flush=True)
        if bad <= 1e-20:
            raise AssertionError("(GP) sabotage not caught")
    for om in [int(a) for a in argv if a.isdigit()]:
        t = time.time()
        o = shared_state_g3(om)
        print(f"G3 by appendix C, shared 2³P at omega {om} (N_P {o['n_p']}): {o['G3'].str(15)}; (GS) {o['GS']}, (GN) "
              f"{o['GN']}  ({time.time() - t:.1f} s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
