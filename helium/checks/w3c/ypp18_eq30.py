"""W3c (blind checker), run 50: YPP18 equation `30` checked in SymPy, P_L3's weights for 2³P related to run 46's, <L^2>
of a P state, and the W operator of P_L3 on a ³Pᵒ state (NOTES.md section 63). No helium number, no rule, no integral.

Source: YPP18 = arXiv:1808.00806v3, e-print sha256 970ec38b552e33b1..., one file `bethe_rel_v4.tex` (re-downloaded in
run 50, same sha256 as run 1's): `eq:PL3c` (source lines 306 to 322), the normalization <phi^i|phi^i> = 1 (line 421),
equation `30` with T^ijk, T^ij, T^i and T'^i (lines 466 to 486), and the weights of P^sym_L3,1..3 (lines 494 to 496).

(A) Equation `30`, on a general tensor A^ijk = sum_a r_a^i p_a^j phi^k (27 symbols; every factor's order kept as written):
        (1/2) sum_a (r_a^i p_a^j + r_a^j p_a^i) phi^k = T^ijk + eps^ikl T^lj + eps^jkl T^li + delta^ik T^j + delta^jk T^i
                                                       + delta^ij T'^k,
    with YPP18's T^ijk = (A^ijk)^(3), T^ij = (1/12)[eps^jlm (A^ilm + A^lim) + eps^ilm (A^jlm + A^ljm)],
    T^i = (1/20)[3 (A^ill + A^lil) - 2 A^lli], T'^i = (1/10)[4 A^lli - A^ill - A^lil]; T^ijk and T^ij symmetric, traceless.
(B) On X^ijk, the part of the left side traceless in (i, j) (eq:PL3c's first-term tensor; run 46's tplus_half builds it with
    derive_odd_channels._sym_traceless_ij), run 46's parts (X3, Z, Y) = derive_odd_channels.parts(X) are YPP18's tensors
    up to constants: T^ijk = X3, T^ij = Z/3, T^i = (3/10) Y, and T'^k = (A^llk - 2 T^k)/3. The trace part of A has no
    T^ijk, T^ij or T^i.
(C) Weights. For two general tensors A, A' (bilinear, so for any operator G acting on the functions only):
        sum_ijk X X' = T3.T3' + 6 T2.T2' + (20/3) T1.T1' = X3.X3' + (2/3) Z.Z' + (3/5) Y.Y'   (no cross terms; unique).
    eq:PL3c's first term is (k^2/10) 3 <X|G|X> (summed over i, j and the reference components k, with <phi^i|phi^i> = 1),
    so its L = 1, 2, 3 weights are (3/10)(20/3, 6, 1) k^2 = (2, 9/5, 3/10) k^2 on YPP18's T^i, T^ij, T^ijk, which are YPP18's
    printed (3k^2/2)(4/3, 6/5, 1/5); and (3/10)(3/5, 2/3, 1) k^2 = (9/50, 1/5, 3/10) k^2 on run 46's Y, Z, X3, divided by
    N = sum_j <Phi^j|Phi^j> in W3c's code (he_2p_channels.py's convention).
(D) <L^2> of a P state: L^2 (r1^k f) = 2 r1^k f and L^2 (r2^k f) = 2 r2^k f for a generic f(r1, r2, r). So eq:PL3c's second
    term is -(k^2/10)(5/(2k)) 2 = -k/2, and k P_L3 gets exactly -k^2/2 from it.
(E) The W operator of eq:PL3c's third term. With M_a^ij = 2 delta^ij r_a^2 - r_a^i r_a^j: (E1) d_a^i M_a^ij = 0, so
    p_a^i M_a^ij = M_a^ij p_a^i and W^j = sum_a M_a^ij p_a^i = -i w^j, w^j = sum_a M_a^ij d_a^i, is Hermitian.
    (E2) On the two halves of a ³Pᵒ state (generic f):
        w^i (r1^j f) = delta^ij 2 r1^2 f + r1^i r1^j alpha + r2^i r1^j beta,
        w^i (r2^j f) = delta^ij 2 r2^2 f + r2^i r2^j alpha~ + r1^i r2^j beta~,
    alpha, beta from the table W_TERMS (the second half by the exchange map EXCHANGE), checked component by component.
    (E3) Their L = 0, 1, 2 parts (YPP18's angular decomposition, as for P in he_2p_channels.py):
        trace: 6 r1^2 f + r1^2 alpha + d beta;   eps^mij w^i (r1^j f) = -(r1 x r2)^m beta;
        w^i(r1^j f) + w^j(r1^i f) - (2/3) delta^ij trace = 2 P[t1] alpha + P[t3] beta  (t1 = r1 r1, t3 = r1 r2 + r2 r1),
    and for the second half 6 r2^2 f + r2^2 alpha~ + d beta~, +(r1 x r2)^m beta~ and 2 P[t2] alpha~ + P[t3] beta~.
    (E4) The by-parts identity he_2p_w.py tests on channel bases, pointwise: for any vector function Phi,
        2 sum_ij (w^i Phi^j)(R^i Phi^j) + 5 (r1^2 + r2^2) Phi.Phi = sum_a d_a^l [M_a^il R^i Phi.Phi]   (R = r1 + r2),
    a total divergence; so sum_ij <w^i Phi^j|R^i Phi'^j> + <R^i Phi^j|w^i Phi'^j> = -5 <Phi|r1^2 + r2^2|Phi'>.
(F) The same for T+ (he_2p_t0.py): with X^ij = sum_a (r_a^j d_a^i)^(2) and Q^ij = sum_a (r_a^i r_a^j)^(2),
        2 sum_ijk (X^ij Phi^k)(Q^ij Phi^k) + (10/3)(r1^2 + r2^2) Phi.Phi = sum_a d_a^i [Q^ij r_a^j Phi.Phi],
    so sum <X Phi|Q Phi'> + <Q Phi|X Phi'> = -(10/3) <Phi|r1^2 + r2^2|Phi'>.

Run:  python helium/checks/w3c/ypp18_eq30.py     (prints each identity and OK, or raises)
"""
import itertools
import os
import random
import sys
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))

import derive_odd_channels as DO  # noqa: E402
import derive_pe as P  # noqa: E402

IDX3 = list(itertools.product(range(3), repeat=3))
IDX2 = list(itertools.product(range(3), repeat=2))


def delta(i, j):
    return 1 if i == j else 0


def eps(i, j, k):
    return int(sp.LeviCivita(i, j, k))


def general(name):
    return {ix: sp.Symbol(name + "%d%d%d" % ix) for ix in IDX3}


def sym_traceless3(t):
    """(t)^(3): the fully symmetric traceless part of a rank-3 tensor (written here, independent of run 46's)."""
    s = {ix: sum(t[p] for p in itertools.permutations(ix)) / 6 for ix in IDX3}
    tau = [sum(s[(l, l, k)] for l in range(3)) for k in range(3)]
    return {(i, j, k): s[(i, j, k)] - sp.Rational(1, 5) * (delta(i, j) * tau[k] + delta(i, k) * tau[j]
                                                           + delta(j, k) * tau[i]) for (i, j, k) in IDX3}


def ypp_tensors(A):
    """YPP18's (T^ijk, T^ij, T^i, T'^i) of A^ijk = sum_a r_a^i p_a^j phi^k, as printed (source lines 475 to 486)."""
    T3 = sym_traceless3(A)
    T2 = {(i, j): sp.Rational(1, 12) * sum(eps(j, l, m) * (A[(i, l, m)] + A[(l, i, m)])
                                          + eps(i, l, m) * (A[(j, l, m)] + A[(l, j, m)])
                                          for l in range(3) for m in range(3)) for (i, j) in IDX2}
    T1 = [sp.Rational(1, 20) * sum(3 * (A[(i, l, l)] + A[(l, i, l)]) - 2 * A[(l, l, i)] for l in range(3))
          for i in range(3)]
    Tp = [sp.Rational(1, 10) * sum(4 * A[(l, l, i)] - A[(i, l, l)] - A[(l, i, l)] for l in range(3)) for i in range(3)]
    return T3, T2, T1, Tp


def _zero(name, exprs):
    bad = [e for e in exprs if sp.expand(e) != 0]
    if bad:
        raise AssertionError(f"{name}: {len(bad)} components do not vanish, e.g. {bad[0]}")
    print(f"{name}: OK")


def check_eq30():
    A = general("a")
    T3, T2, T1, Tp = ypp_tensors(A)
    lhs = {(i, j, k): (A[(i, j, k)] + A[(j, i, k)]) / 2 for (i, j, k) in IDX3}
    rhs = {(i, j, k): T3[(i, j, k)] + sum(eps(i, k, l) * T2[(l, j)] + eps(j, k, l) * T2[(l, i)] for l in range(3))
           + delta(i, k) * T1[j] + delta(j, k) * T1[i] + delta(i, j) * Tp[k] for (i, j, k) in IDX3}
    _zero("(A) equation 30 on a general tensor (27 components)", [lhs[ix] - rhs[ix] for ix in IDX3])
    _zero("(A) T^ijk fully symmetric", [T3[ix] - T3[p] for ix in IDX3 for p in itertools.permutations(ix)])
    _zero("(A) T^ijk traceless", [sum(T3[(l, l, k)] for l in range(3)) for k in range(3)])
    _zero("(A) T^ij symmetric and traceless", [T2[(i, j)] - T2[(j, i)] for (i, j) in IDX2]
          + [sum(T2[(l, l)] for l in range(3))])


def check_relation():
    A = general("a")
    T3, T2, T1, Tp = ypp_tensors(A)
    X = DO._sym_traceless_ij(A)                    # run 46's code path: X^ijk from the raw r^j d^i (r1^k phi) tensor
    X3, Z, Y = DO.parts(X)
    _zero("(B) T^ijk = X3", [T3[ix] - X3[ix] for ix in IDX3])
    _zero("(B) T^ij = Z/3", [T2[ix] - Z[ix] / 3 for ix in IDX2])
    _zero("(B) T^i = (3/10) Y", [T1[i] - sp.Rational(3, 10) * Y[i] for i in range(3)])
    _zero("(B) T'^k = (A^llk - 2 T^k)/3", [Tp[k] - (sum(A[(l, l, k)] for l in range(3)) - 2 * T1[k]) / 3
                                           for k in range(3)])
    tau = sp.symbols("tau0:3")
    At = {(i, j, k): delta(i, j) * tau[k] for (i, j, k) in IDX3}
    t3, t2, t1, tp = ypp_tensors(At)
    _zero("(B) the trace part has no T^ijk, T^ij or T^i", list(t3.values()) + list(t2.values()) + list(t1))
    _zero("(B) ... and its T'^k is tau^k", [tp[k] - tau[k] for k in range(3)])


def _dot(u, v):
    if isinstance(u, dict):
        return sum(u[k] * v[k] for k in u)
    return sum(a * b for a, b in zip(u, v))


@sp.cacheit
def _weights_solved():
    A, B = general("a"), general("b")
    XA, XB = DO._sym_traceless_ij(A), DO._sym_traceless_ij(B)
    lhs = sp.expand(_dot(XA, XB))
    TA, TB = ypp_tensors(A), ypp_tensors(B)
    PA, PB = DO.parts(XA), DO.parts(XB)
    w = sp.symbols("w1 w2 w3")
    syms = sorted(set(A.values()) | set(B.values()), key=lambda s: s.name)
    out = []
    for (a1, a2, a3), (b1, b2, b3) in (((TA[2], TA[1], TA[0]), (TB[2], TB[1], TB[0])),
                                        ((PA[2], PA[1], PA[0]), (PB[2], PB[1], PB[0]))):
        rhs = sp.expand(w[0] * _dot(a1, b1) + w[1] * _dot(a2, b2) + w[2] * _dot(a3, b3))
        sol = sp.solve(sp.Poly(lhs - rhs, *syms).coeffs(), w, dict=True)
        if len(sol) != 1:
            raise AssertionError("(C) weights: no unique solution")
        out.append(tuple(sol[0][x] for x in w))
    return tuple(out)


def weights():
    """((w1, w2, w3) on YPP18's (T^i, T^ij, T^ijk), (w1, w2, w3) on run 46's (Y, Z, X3)), solved on general A, A'."""
    return _weights_solved()


def pl3_sym_weights():
    """eq:PL3c's first term (k^2/10) 3 sum <X|G|X>: coefficients of k^2 <T_L|G|T_L> for L = 1, 2, 3, both normalizations."""
    (y1, y2, y3), (r1, r2, r3) = weights()
    pre = sp.Rational(3, 10)
    return (pre * y1, pre * y2, pre * y3), (pre * r1, pre * r2, pre * r3)


YPP18_PRINTED = (sp.Rational(3, 2) * sp.Rational(4, 3), sp.Rational(3, 2) * sp.Rational(6, 5),
                 sp.Rational(3, 2) * sp.Rational(1, 5))          # source lines 494 to 496, on T^i, T^ij, T^ijk


def check_weights():
    ypp, r46 = weights()
    if ypp != (sp.Rational(20, 3), 6, 1):
        raise AssertionError(f"(C) weights on YPP18's tensors: {ypp}")
    if r46 != (sp.Rational(3, 5), sp.Rational(2, 3), 1):
        raise AssertionError(f"(C) weights on run 46's parts: {r46}")
    if tuple(Fraction(int(sp.fraction(w)[0]), int(sp.fraction(w)[1])) for w in r46) != tuple(
            Fraction(int(sp.fraction(w)[0]), int(sp.fraction(w)[1])) for w in reversed(DO.weights())):
        raise AssertionError("(C) run 46's own weights() differ")
    print(f"(C) sum X.X' = {ypp[2]} T3.T3' + {ypp[1]} T2.T2' + {ypp[0]} T1.T1' = {r46[2]} X3.X3' + {r46[1]} Z.Z' "
          f"+ {r46[0]} Y.Y' (unique; equals run 46's weights()): OK")
    py, pr = pl3_sym_weights()
    if py != YPP18_PRINTED:
        raise AssertionError(f"(C) eq:PL3c gives {py}, YPP18 prints {YPP18_PRINTED}")
    print(f"(C) P_L3^sym weights on (T^i, T^ij, T^ijk): (3/10)(20/3, 6, 1) = {py} = YPP18's printed (3/2)(4/3, 6/5, 1/5)"
          f": OK")
    print(f"(C) P_L3^sym weights on run 46's (Y, Z, X3): (3/10)(3/5, 2/3, 1) = {pr} (times k^2, divided by N)")
    rng = random.Random(50)
    n = 3
    xs = [{ix: sp.Rational(rng.randint(-9, 9), rng.randint(1, 5)) for ix in IDX3} for _ in range(n)]
    G = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            G[i, j] = G[j, i] = sp.Rational(rng.randint(-9, 9), rng.randint(1, 7))
    Xs = [DO._sym_traceless_ij(x) for x in xs]
    Ts = [ypp_tensors(x) for x in xs]
    lhs = sum(G[a, b] * _dot(Xs[a], Xs[b]) for a in range(n) for b in range(n))
    rhs = sum(G[a, b] * (ypp[2] * _dot(Ts[a][0], Ts[b][0]) + ypp[1] * _dot(Ts[a][1], Ts[b][1])
                         + ypp[0] * _dot(Ts[a][2], Ts[b][2])) for a in range(n) for b in range(n))
    if sp.nsimplify(lhs - rhs) != 0:
        raise AssertionError("(C) operator form fails")
    print(f"(C) operator form, X^c = sum_n x_n^c f_n with 3 random rational tensors and a random symmetric G: "
          f"sum_c <X^c|G|X^c> = {lhs} = sum_L w_L <T_L|G|T_L>: OK")


# ------------------------------------------------------------------------------------------------------------------
# (D) <L^2> of a P state, (E) the W operator: generic f(r1, r2, r) through R3c's derive_pe chain rule

def _x(which):
    return P.X[0:3] if which == 1 else P.X[3:6]


def r_cross_grad(expr, m):
    """(r1 x grad1 + r2 x grad2)_m expr  (= i L_m expr)."""
    out = 0
    for which, rv in ((1, P.R1v), (2, P.R2v)):
        xs = _x(which)
        for u in range(3):
            for v in range(3):
                e = eps(m, u, v)
                if e:
                    out += e * rv[u] * P.diff(expr, xs[v])
    return out


def check_l2():
    f = P.d(0, 0, 0)
    for which, rv in ((1, P.R1v), (2, P.R2v)):
        for k in range(3):
            phi = rv[k] * f
            l2 = -sum(r_cross_grad(r_cross_grad(phi, m), m) for m in range(3))
            P.check(f"(D) L^2 (r{which}^{k} f) = 2 r{which}^{k} f", l2, 2 * phi)


def m_tensor(rv, i, j):
    return 2 * delta(i, j) * rv.dot(rv) - rv[i] * rv[j]


def w_apply(expr, i):
    """w^i expr = sum_a M_a^li d_a^l expr  (W^i = -i w^i)."""
    out = 0
    for which, rv in ((1, P.R1v), (2, P.R2v)):
        xs = _x(which)
        for l in range(3):
            out += m_tensor(rv, l, i) * P.diff(expr, xs[l])
    return out


# The table that he_2p_w.py also reads: alpha and beta of the first half r1^j f, as sums of coef * poly * F, with
# poly in {"1", "r1sq", "r2sq", "d"} and F in {"phi", "r1phi1", "r2phi2", "q"} (q = phi_r/r, d = r1 . r2).
W_TERMS = {
    "alpha": [(1, "1", "r1phi1"), (-1, "1", "phi"), (1, "r1sq", "q"), (1, "d", "q"), (-2, "r2sq", "q")],
    "beta": [(1, "1", "r2phi2"), (1, "r2sq", "q"), (1, "d", "q"), (-2, "r1sq", "q")],
}
EXCHANGE = {"1": "1", "r1sq": "r2sq", "r2sq": "r1sq", "d": "d", "phi": "phi", "r1phi1": "r2phi2", "r2phi2": "r1phi1",
            "q": "q"}


def terms(name, half):
    t = W_TERMS[name]
    return t if half == 1 else [(c, EXCHANGE[p], EXCHANGE[F]) for c, p, F in t]


def _sym_value(key):
    r1, r2, r = P.D
    return {"1": 1, "r1sq": P.R1v.dot(P.R1v), "r2sq": P.R2v.dot(P.R2v), "d": P.R1v.dot(P.R2v),
            "phi": P.d(0, 0, 0), "r1phi1": r1 * P.d(1, 0, 0), "r2phi2": r2 * P.d(0, 1, 0), "q": P.d(0, 0, 1) / r}[key]


def claimed(name, half):
    return sum(c * _sym_value(p) * _sym_value(F) for c, p, F in terms(name, half))


def check_w():
    x, y, z = sp.symbols("x y z", real=True)
    rv = sp.Matrix([x, y, z])
    for j in range(3):
        s = sum(sp.diff(m_tensor(rv, i, j), q) for i, q in zip(range(3), (x, y, z)))
        if sp.expand(s) != 0:
            raise AssertionError(f"(E1) d^i M^ij != 0 for j = {j}")
    print("(E1) d^i (2 delta^ij r^2 - r^i r^j) = 0 for every j, so W is Hermitian: OK")
    f = P.d(0, 0, 0)
    r1v, r2v = P.R1v, P.R2v
    own = {1: r1v, 2: r2v}
    other = {1: r2v, 2: r1v}
    rsq = {1: r1v.dot(r1v), 2: r2v.dot(r2v)}
    c = r1v.cross(r2v)
    for half in (1, 2):
        a_, b_ = claimed("alpha", half), claimed("beta", half)
        ro, rt = own[half], other[half]
        act = {(i, j): w_apply(ro[j] * f, i) for (i, j) in IDX2}
        for (i, j) in IDX2:
            P.check(f"(E2) half {half}: w^{i} (r{half}^{j} f)", act[(i, j)],
                    delta(i, j) * 2 * rsq[half] * f + ro[i] * ro[j] * a_ + rt[i] * ro[j] * b_)
        tr = sum(act[(i, i)] for i in range(3))
        P.check(f"(E3) half {half}: L = 0 part", tr, 6 * rsq[half] * f + rsq[half] * a_ + r1v.dot(r2v) * b_)
        sign = -1 if half == 1 else 1
        for m in range(3):
            v = sum(eps(m, i, j) * act[(i, j)] for (i, j) in IDX2)
            P.check(f"(E3) half {half}: L = 1 part, component {m}", v, sign * c[m] * b_)
        t_own = {(i, j): ro[i] * ro[j] for (i, j) in IDX2}
        t3 = {(i, j): r1v[i] * r2v[j] + r2v[i] * r1v[j] for (i, j) in IDX2}
        pt_own, pt3 = DO.traceless(t_own, 2), DO.traceless(t3, 2)
        for (i, j) in IDX2:
            v = act[(i, j)] + act[(j, i)] - sp.Rational(2, 3) * delta(i, j) * tr
            P.check(f"(E3) half {half}: L = 2 part ({i}, {j})", v, 2 * pt_own[(i, j)] * a_ + pt3[(i, j)] * b_)


def check_by_parts():
    """(E4) on Phi^j = r1^j f + r2^j g with two generic functions f and g."""
    f = P.d(0, 0, 0)
    # g: a second generic function. derive_pe.diff treats every symbol d<i><j><k> as a partial of f and raises one digit
    # per derivative, so the symbol d555 behaves as an independent function whose partials are d655, d565, ...; the
    # digits of f's partials stay below 5 here (second derivatives at most), so the two sets never meet.
    g = sp.Symbol("d555")
    r1v, r2v = P.R1v, P.R2v
    R = r1v + r2v
    Phi = [r1v[j] * f + r2v[j] * g for j in range(3)]
    lhs = 0
    for i in range(3):
        for j in range(3):
            lhs += 2 * w_apply(Phi[j], i) * R[i] * Phi[j]
    pp = sum(Phi[j] ** 2 for j in range(3))
    lhs += 5 * (r1v.dot(r1v) + r2v.dot(r2v)) * pp
    div = 0
    for which, rv in ((1, r1v), (2, r2v)):
        xs = _x(which)
        for l in range(3):
            div += P.diff(sum(m_tensor(rv, i, l) * R[i] for i in range(3)) * pp, xs[l])
    P.check("(E4) 2 sum (w^i Phi^j)(R^i Phi^j) + 5 (r1^2 + r2^2) Phi.Phi = a total divergence", lhs, div)


def check_tplus_by_parts():
    """(F) the by-parts identity of he_2p_t0.py, pointwise: with X^ij = sum_a (r_a^j d_a^i)^(2) (run 46's velocity form of
    T+) and Q^ij = sum_a (r_a^i r_a^j)^(2) (its length form), on Phi^k = r1^k f + r2^k g (two generic functions),
        2 sum_ijk (X^ij Phi^k)(Q^ij Phi^k) + (10/3)(r1^2 + r2^2) Phi.Phi = sum_a d_a^i [Q^ij r_a^j Phi.Phi]."""
    f, g = P.d(0, 0, 0), sp.Symbol("d555")          # g: a second generic function, as in check_by_parts
    r1v, r2v = P.R1v, P.R2v
    Phi = [r1v[k] * f + r2v[k] * g for k in range(3)]
    rr = r1v.dot(r1v) + r2v.dot(r2v)
    Qm = {(i, j): r1v[i] * r1v[j] + r2v[i] * r2v[j] - sp.Rational(1, 3) * delta(i, j) * rr for (i, j) in IDX2}

    def X(expr, i, j):
        def raw(a, b):
            return r1v[b] * P.diff(expr, P.X[a]) + r2v[b] * P.diff(expr, P.X[3 + a])
        tr = sum(raw(m, m) for m in range(3))
        return (raw(i, j) + raw(j, i)) / 2 - (tr / 3 if i == j else 0)
    lhs = 2 * sum(X(Phi[k], i, j) * Qm[(i, j)] * Phi[k] for (i, j) in IDX2 for k in range(3))
    pp = sum(v * v for v in Phi)
    lhs += sp.Rational(10, 3) * rr * pp
    div = sum(P.diff(sum(Qm[(i, j)] * rv[j] for j in range(3)) * pp, P.X[off + i])
              for off, rv in ((0, r1v), (3, r2v)) for i in range(3))
    P.check("(F) 2 sum (X^ij Phi^k)(Q^ij Phi^k) + (10/3)(r1^2 + r2^2) Phi.Phi = a total divergence", lhs, div)


def main():
    check_eq30()
    check_relation()
    check_weights()
    check_l2()
    check_w()
    check_by_parts()
    check_tplus_by_parts()
    print("all identities: OK")


if __name__ == "__main__":
    main()
