"""W3c (blind checker), run 46: SymPy groundwork for the odd-parity channels ³Dᵒ and ³Fᵒ of 2³P (NOTES.md section 60).
No helium number, no rule, no integral over k.

Why: P_L3 of 2³P (YPP18 v3, equation `30`; NOTES.md section 2) needs, besides the even channels of P_L2, the odd channels
³Pᵒ, ³Dᵒ and ³Fᵒ that the symmetric traceless tensor T (p^i r^j of both electrons, even parity) makes from the ³Pᵒ state.
³Pᵒ is the 2³P state's own space (R3c's po.py, the shared pstate.py); ³Dᵒ and ³Fᵒ are new, and are set up here.

Tensors (my construction; c = r1 x r2; sym(...) is the sum over the distinct orderings of the factors; P[.] the fully
symmetric traceless part):
  ³Fᵒ (L = 3, natural parity):   t_1 = r1 r1 r1, t_2 = r2 r2 r2, t_3 = sym(r1 r1 r2), t_4 = sym(r1 r2 r2);
  ³Dᵒ (L = 2, unnatural parity): t_1 = r1 c + c r1 ("t_A"), t_2 = r2 c + c r2 ("t_B"); both are traceless already.
A natural-parity state of L = 3 needs only the pairs l1 + l2 = 3 (degree (3, 0), (2, 1), (1, 2), (0, 3)), which t_1 to t_4
carry once each; the unnatural ³Dᵒ needs l1 + l2 = 3 coupled to L = 2, which t_A (degree (2, 1)) and t_B (1, 2) carry.

Derived here, for a generic function f of the three distances (R3c's derive_pe chain rule, written before W3 started):
 (1) lap(P[t_b] f) = sum_c P[t_c] L_bc f  (lap = lap_1 + lap_2), with the integers of LAP below:
     L_bb f = lap f + n1 f_1/r1 + n2 f_2/r2 + nr f_r/r  and  L_bc f = m f_r/r  (b != c).
     So H = -lap/2 + V gives H(P[t_b] f) = sum_c P[t_c] K_bc f with K_bb f = H_S f - (n1 f_1/r1 + n2 f_2/r2 + nr f_r/r)/2
     and K_bc f = -(m/2) f_r/r (H_S the S-state form of H). Checked component by component, P[t] built from its definition.
 (2) The contractions C_ab = P[t_a] . P[t_b] (summed over every Cartesian component) as polynomials in u = r1^2, v = r2^2,
     w = r1 . r2: fitted in a plane, then checked in general position; and C_11 of ³Fᵒ against l!/(2l - 1)!! r1^6.
 (3) Exchange (r1 <-> r2): t_b -> s t_partner(b), with s = +1 for ³Fᵒ and s = -1 for ³Dᵒ (c changes sign).
 (4) The source of P_L3's T+ (YPP18 v3 `eq:PL3c`: T+^ij = sum_a (r_a^j p_a^i)^(2), the symmetric traceless part in i, j;
     p = -i grad, the factor -i dropped) on one half Phi^l = r1^l phi of a ³Pᵒ state: X^ijl = sum_a (r_a^j d_a^i)^(2) (r1^l phi)
     splits into L = 3 (X3 = the fully symmetric traceless part), L = 2 (Z^im = the symmetric part in i, m of
     eps^mjl X^ijl) and L = 1 (Y^i = X^ijj), with sum_ijl X^2 = W3 X3.X3 + W2 Z.Z + W1 Y.Y (weights WEIGHTS, derived on a
     general X). With U = phi_1/r1 + phi_r/r, W = phi_2/r2 + phi_r/r, q = phi_r/r and d = r1 . r2:
         X3 = P[t_1] U + P[t_4] W/3 - (2/3) P[t_3] q,     Z = (t_A q - t_B W)/2,
         Y  = r1 [(5/3) phi + (2/3) r1^2 U - (1/3) r2^2 W - (1/3) d q] + r2 [d W - r1^2 q];
     and the length form, Q2^ij = (r1^i r1^j + r2^i r2^j)^(2) on the same half:
         X3_Q = (P[t_1] + P[t_4]/3) phi,   Z_Q = -t_B phi/2,   Y_Q = r1 (2 r1^2 - r2^2) phi/3 + r2 d phi.
     T+ = (i/2) (Q2 H0 - H0 Q2) for any H0 = p1^2/2 + p2^2/2 + V, so on an eigenstate of H0, X = -(1/2) (H0 - E0) X_Q in
     every L (he_2p_odd's check (O4)).
Run:  python helium/checks/w3c/derive_odd_channels.py     (prints each identity and OK, or raises)
"""
import itertools
import os
import sys
from fractions import Fraction
from functools import lru_cache

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))

import derive_pe as P  # noqa: E402

CHANNELS = ("Fo", "Do")
RANK = {"Fo": 3, "Do": 2}
KINDS = {"Fo": (1, 2, 3, 4), "Do": (1, 2)}
PARTNER = {"Fo": {1: 2, 2: 1, 3: 4, 4: 3}, "Do": {1: 2, 2: 1}}
EXCHANGE_SIGN = {"Fo": 1, "Do": -1}                 # P12 t_b = s t_partner(b)
DEGREE = {"Fo": {1: (3, 0), 2: (0, 3), 3: (2, 1), 4: (1, 2)}, "Do": {1: (2, 1), 2: (1, 2)}}
# (1): diagonal entries (n1, n2, nr), off-diagonal entries m (coefficient of f_r/r)
LAP = {
    "Fo": {(1, 1): (6, 0, 6), (2, 2): (0, 6, 6), (3, 3): (4, 2, 6), (4, 4): (2, 4, 6),
           (1, 3): -2, (2, 4): -2, (3, 1): -6, (3, 4): -4, (4, 2): -6, (4, 3): -4},
    "Do": {(1, 1): (4, 2, 6), (2, 2): (2, 4, 6), (1, 2): -2, (2, 1): -2},
}


def _vec(sym):
    return sp.Matrix(sym)


def tensors(channel, r1, r2):
    """{kind: dict index-tuple -> expression}, the unprojected tensors t_b."""
    idx = list(itertools.product(range(3), repeat=RANK[channel]))
    if channel == "Fo":
        t1 ={(i, j, k): r1[i] * r1[j] * r1[k] for (i, j, k) in idx}
        t2 = {(i, j, k): r2[i] * r2[j] * r2[k] for (i, j, k) in idx}
        t3 = {(i, j, k): r1[i] * r1[j] * r2[k] + r1[i] * r2[j] * r1[k] + r2[i] * r1[j] * r1[k] for (i, j, k) in idx}
        t4 = {(i, j, k): r1[i] * r2[j] * r2[k] + r2[i] * r1[j] * r2[k] + r2[i] * r2[j] * r1[k] for (i, j, k) in idx}
        return {1: t1, 2: t2, 3: t3, 4: t4}
    c = r1.cross(r2)
    tA = {(i, j): r1[i] * c[j] + c[i] * r1[j] for (i, j) in idx}
    tB = {(i, j): r2[i] * c[j] + c[i] * r2[j] for (i, j) in idx}
    return {1: tA, 2: tB}


def traceless(t, rank):
    """The traceless part of a fully symmetric tensor of rank 2 or 3."""
    if rank == 2:
        tr = sum(t[(l, l)] for l in range(3))
        return {(i, j): t[(i, j)] - (tr / 3 if i == j else 0) for (i, j) in t}
    tau = [sum(t[(l, l, k)] for l in range(3)) for k in range(3)]
    out = {}
    for (i, j, k) in t:
        corr = (tau[k] if i == j else 0) + (tau[j] if i == k else 0) + (tau[i] if j == k else 0)
        out[(i, j, k)] = t[(i, j, k)] - sp.Rational(1, 5) * corr
    return out


def projected(channel, r1, r2):
    return {b: traceless(t, RANK[channel]) for b, t in tensors(channel, r1, r2).items()}


# ------------------------------------------------------------------------------------------------------------------
# (1) the Laplacian identities

def lap_rhs(channel, b, comp, pt):
    f, f1, f2, fr = P.d(0, 0, 0), P.d(1, 0, 0), P.d(0, 1, 0), P.d(0, 0, 1)
    R1, R2, R = P.D
    lf = P.lap(f, 1) + P.lap(f, 2)
    out = 0
    for (bb, c), coef in LAP[channel].items():
        if bb != b:
            continue
        if c == b:
            n1, n2, nr = coef
            out += pt[c][comp] * (lf + n1 * f1 / R1 + n2 * f2 / R2 + nr * fr / R)
        else:
            out += pt[c][comp] * coef * fr / R
    return out


def components(channel):
    return sorted(set(tuple(sorted(ix)) for ix in itertools.product(range(3), repeat=RANK[channel])))


def check_laplacian(channel, kinds=None, comps=None):
    pt = projected(channel, P.R1v, P.R2v)
    for b in (KINDS[channel] if kinds is None else kinds):
        for comp in (components(channel) if comps is None else comps):
            lhs = P.lap(pt[b][comp] * P.d(0, 0, 0), 1) + P.lap(pt[b][comp] * P.d(0, 0, 0), 2)
            P.check(f"{channel} lap(P[t_{b}] f)[{comp}]", lhs, lap_rhs(channel, b, comp, pt))


# ------------------------------------------------------------------------------------------------------------------
# (2) the contractions

U, V, Wd = sp.symbols("u v w")


def _ansatz(deg1, deg2):
    terms = []
    for k in range(min(deg1, deg2) + 1):
        if (deg1 - k) % 2 or (deg2 - k) % 2:
            continue
        terms.append(U ** ((deg1 - k) // 2) * V ** ((deg2 - k) // 2) * Wd ** k)
    return terms


def _contract(ta, tb):
    return sp.expand(sum(ta[ix] * tb[ix] for ix in ta))


@lru_cache(maxsize=None)
def contraction_formulas(channel):
    """{(a, b): polynomial in u = r1^2, v = r2^2, w = r1 . r2} for every pair of kinds, fitted in the plane
    r1 = (0, 0, p), r2 = (q, 0, s), then checked in general position."""
    p, q, s = sp.symbols("p q s", positive=True)
    pt = projected(channel, sp.Matrix([0, 0, p]), sp.Matrix([q, 0, s]))
    pt_gen = projected(channel, P.R1v, P.R2v)
    inv = {U: p ** 2, V: q ** 2 + s ** 2, Wd: p * s}
    inv_gen = {U: P.R1v.dot(P.R1v), V: P.R2v.dot(P.R2v), Wd: P.R1v.dot(P.R2v)}
    out = {}
    for a in KINDS[channel]:
        for b in KINDS[channel]:
            if (b, a) in out:
                out[(a, b)] = out[(b, a)]
                continue
            deg1 = DEGREE[channel][a][0] + DEGREE[channel][b][0]
            deg2 = DEGREE[channel][a][1] + DEGREE[channel][b][1]
            terms = _ansatz(deg1, deg2)
            coefs = sp.symbols(f"k0:{len(terms)}")
            target = _contract(pt[a], pt[b])
            trial = sp.expand(sum(cf * t for cf, t in zip(coefs, terms)).subs(inv))
            eqs = sp.Poly(sp.expand(trial - target), p, q, s).coeffs()
            sol = sp.solve(eqs, coefs, dict=True)
            if len(sol) != 1:
                raise AssertionError(f"{channel} contraction {a}{b}: no unique fit")
            formula = sp.expand(sum(sol[0][cf] * t for cf, t in zip(coefs, terms)))
            if sp.expand(_contract(pt_gen[a], pt_gen[b]) - formula.subs(inv_gen)) != 0:
                raise AssertionError(f"{channel} contraction {a}{b}: fails in general position")
            out[(a, b)] = formula
    return out


@lru_cache(maxsize=None)
def contraction_monomials(channel):
    """{(a, b): {(i, j, k): Fraction}}: C_ab as a polynomial in r1, r2 and r (w = (r1^2 + r2^2 - r^2)/2)."""
    x1, x2, xr = sp.symbols("x1 x2 xr", positive=True)
    out = {}
    for key, formula in contraction_formulas(channel).items():
        poly = sp.Poly(sp.expand(formula.subs({U: x1 ** 2, V: x2 ** 2, Wd: (x1 ** 2 + x2 ** 2 - xr ** 2) / 2})),
                       x1, x2, xr)
        out[key] = {m: Fraction(int(sp.Rational(cf).p), int(sp.Rational(cf).q)) for m, cf in poly.terms()}
    return out


def check_contractions():
    for channel in CHANNELS:
        for (a, b), formula in sorted(contraction_formulas(channel).items()):
            print(f"{channel} contraction C_{a}{b} = {formula}: OK (fitted in a plane, checked in general position)")
    c11 = contraction_formulas("Fo")[(1, 1)]
    want = sp.factorial(3) / sp.factorial2(5) * U ** 3
    if sp.expand(c11 - want) != 0:
        raise AssertionError(f"Fo C_11 = {c11}, not l!/(2l-1)!! r1^6 = {want}")
    print("Fo C_11 = 3!/5!! r1^6: OK")


# ------------------------------------------------------------------------------------------------------------------
# (3) exchange

def check_exchange():
    for channel in CHANNELS:
        t = tensors(channel, P.R1v, P.R2v)
        swap = dict(zip(P.X, P.X[3:] + P.X[:3]))
        for b in KINDS[channel]:
            pb, s = PARTNER[channel][b], EXCHANGE_SIGN[channel]
            for ix, expr in t[b].items():
                if sp.expand(expr.xreplace(swap) - s * t[pb][ix]) != 0:
                    raise AssertionError(f"{channel} exchange of t_{b}[{ix}]")
            print(f"{channel} exchange t_{b} -> {s:+d} t_{pb}: OK")


def check_traceless():
    for channel in CHANNELS:
        pt = projected(channel, P.R1v, P.R2v)
        for b, t in pt.items():
            r = RANK[channel]
            for rest in itertools.product(range(3), repeat=r - 2):
                tr = sum(t[(l, l) + rest] for l in range(3))
                if sp.expand(tr) != 0:
                    raise AssertionError(f"{channel} P[t_{b}] not traceless")
            # unchanged under every permutation of its indices
            for ix in t:
                for perm in itertools.permutations(ix):
                    if sp.expand(t[ix] - t[perm]) != 0:
                        raise AssertionError(f"{channel} P[t_{b}] not symmetric")
        print(f"{channel} P[t_b] symmetric and traceless: OK")


# ------------------------------------------------------------------------------------------------------------------
# (4) the T+ source on one half of a ³Pᵒ state

EPS = {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1, (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}


def _sym_traceless_ij(raw):
    X = {}
    for l in range(3):
        tr = sum(raw[(m, m, l)] for m in range(3))
        for i in range(3):
            for j in range(3):
                X[(i, j, l)] = (raw[(i, j, l)] + raw[(j, i, l)]) / 2 - (tr / 3 if i == j else 0)
    return X


def tplus_half(length=False):
    """X^ijl on Phi^l = r1^l phi (velocity form, or with length=True the form of Q2)."""
    F = P.d(0, 0, 0)
    r1, r2 = P.R1v, P.R2v
    raw = {}
    for i, j, l in itertools.product(range(3), repeat=3):
        g = r1[l] * F
        if length:
            raw[(i, j, l)] = (r1[i] * r1[j] + r2[i] * r2[j]) * g
        else:
            raw[(i, j, l)] = r1[j] * P.diff(g, P.X[i]) + r2[j] * P.diff(g, P.X[3 + i])
    return _sym_traceless_ij(raw)


def parts(X):
    """(X3, Z, Y) of a tensor X^ijl symmetric traceless in i, j."""
    symX = {}
    for ix in itertools.product(range(3), repeat=3):
        symX[ix] = sum(X[pm] for pm in itertools.permutations(ix)) / 6
    X3 = traceless(symX, 3)
    Z = {}
    for i, m in itertools.product(range(3), repeat=2):
        a = sum(e * X[(i, j, l)] for (mm, j, l), e in EPS.items() if mm == m)
        b = sum(e * X[(m, j, l)] for (ii, j, l), e in EPS.items() if ii == i)
        Z[(i, m)] = (a + b) / 2
    Y = [sum(X[(i, j, j)] for j in range(3)) for i in range(3)]
    return X3, Z, Y


@lru_cache(maxsize=None)
def weights():
    """(W3, W2, W1) with sum_ijl X^2 = W3 X3.X3 + W2 Z.Z + W1 Y.Y for every real X symmetric traceless in (i, j)."""
    xs = sp.symbols("x0:15")
    X, n = {}, 0
    for l in range(3):
        a, b, c, e, g = xs[5 * l:5 * l + 5]
        m = sp.Matrix([[a, b, c], [b, e, g], [c, g, -a - e]])
        for i, j in itertools.product(range(3), repeat=2):
            X[(i, j, l)] = m[i, j]
    X3, Z, Y = parts(X)
    lhs = sp.expand(sum(v ** 2 for v in X.values()))
    w = sp.symbols("w3 w2 w1")
    rhs = sp.expand(w[0] * sum(v ** 2 for v in X3.values()) + w[1] * sum(v ** 2 for v in Z.values())
                    + w[2] * sum(v ** 2 for v in Y))
    sol = sp.solve(sp.Poly(lhs - rhs, *xs).coeffs(), w, dict=True)
    if len(sol) != 1:
        raise AssertionError("weights: no unique solution")
    return tuple(sol[0][x] for x in w)


# (4)'s forms as a table, used both by _claimed (checked here) and by he_2p_odd.tplus_source (so the builder's coefficients
# are the checked ones): {channel: {form: {kind c: [(function, coefficient)]}}} on the first half, sum_c P[t_c] coef F[phi],
# F one of "phi", "U", "W", "q". The ³Pᵒ part Y is not a tensor of these kinds and is checked by _claimed only.
TPLUS = {
    "Fo": {"vel": {1: [("U", Fraction(1))], 3: [("q", Fraction(-2, 3))], 4: [("W", Fraction(1, 3))]},
           "len": {1: [("phi", Fraction(1))], 4: [("phi", Fraction(1, 3))]}},
    "Do": {"vel": {1: [("q", Fraction(1, 2))], 2: [("W", Fraction(-1, 2))]},
           "len": {2: [("phi", Fraction(-1, 2))]}},
}
SWAP_FUNCTION = {"phi": "phi", "U": "W", "W": "U", "q": "q"}       # F[phi](r2, r1, r) = SWAP_FUNCTION[F][phi(2, 1)]


def _dot(c):
    """c d = c (r1^2 + r2^2 - r^2)/2 as monomials in (r1, r2, r)."""
    return {(2, 0, 0): c / 2, (0, 2, 0): c / 2, (0, 0, 2): -c / 2}


# The ³Pᵒ part Y = r1 Y_1 + r2 Y_2 on the first half, Y_v = sum (polynomial in r1, r2, r) F[phi]: {form: {v: [(F, poly)]}}.
TPLUS_PO = {
    "vel": {1: [("phi", {(0, 0, 0): Fraction(5, 3)}), ("U", {(2, 0, 0): Fraction(2, 3)}),
                ("W", {(0, 2, 0): Fraction(-1, 3)}), ("q", _dot(Fraction(-1, 3)))],
            2: [("W", _dot(Fraction(1))), ("q", {(2, 0, 0): Fraction(-1)})]},
    "len": {1: [("phi", {(2, 0, 0): Fraction(2, 3), (0, 2, 0): Fraction(-1, 3)})], 2: [("phi", _dot(Fraction(1)))]},
}


def _claimed(length):
    F, f1, f2, fr = P.d(0, 0, 0), P.d(1, 0, 0), P.d(0, 1, 0), P.d(0, 0, 1)
    R1, R2, R = P.D
    fun = {"phi": F, "U": f1 / R1 + fr / R, "W": f2 / R2 + fr / R, "q": fr / R}
    Uf, Wf, q = fun["U"], fun["W"], fun["q"]
    r1, r2 = P.R1v, P.R2v
    d = r1.dot(r2)
    form = "len" if length else "vel"
    out = []
    for channel in ("Fo", "Do"):
        pt = projected(channel, r1, r2)
        out.append({ix: sum(pt[c][ix] * sp.Rational(cf.numerator, cf.denominator) * fun[name]
                            for c, items in TPLUS[channel][form].items() for name, cf in items) for ix in pt[1]})
    def poly(m):
        return sum(sp.Rational(v.numerator, v.denominator) * R1 ** i * R2 ** j * R ** k for (i, j, k), v in m.items())
    yv = {v: sum(poly(m) * fun[name] for name, m in items) for v, items in TPLUS_PO[form].items()}
    Y = [r1[i] * yv.get(1, 0) + r2[i] * yv.get(2, 0) for i in range(3)]
    return out[0], out[1], Y


def check_swap_functions():
    """SWAP_FUNCTION: each F of a generic phi, with r1 and r2 exchanged, is SWAP_FUNCTION[F] of phi(2, 1); checked on
    phi = r1^a r2^b r^c exp(-al r1 - be r2) with symbolic a, b, c, al, be."""
    x1, x2, xr, a, b, c, al, be = sp.symbols("x1 x2 xr a b c al be", positive=True)

    def F(name, phi):
        return {"phi": phi, "U": sp.diff(phi, x1) / x1 + sp.diff(phi, xr) / xr,
                "W": sp.diff(phi, x2) / x2 + sp.diff(phi, xr) / xr, "q": sp.diff(phi, xr) / xr}[name]
    phi = x1 ** a * x2 ** b * xr ** c * sp.exp(-al * x1 - be * x2)
    phit = phi.subs({x1: x2, x2: x1}, simultaneous=True)
    for name, other in SWAP_FUNCTION.items():
        lhs = F(name, phi).subs({x1: x2, x2: x1}, simultaneous=True)
        if sp.simplify(lhs - F(other, phit)) != 0:
            raise AssertionError(f"SWAP_FUNCTION[{name}]")
    print("exchange of the source functions (U <-> W, phi and q unchanged): OK")


def check_tplus():
    print(f"weights (W3, W2, W1) = {weights()}: OK")
    check_swap_functions()
    for length in (False, True):
        name = "length" if length else "velocity"
        X3, Z, Y = parts(tplus_half(length))
        c3, cz, cy = _claimed(length)
        for ix in components("Fo"):
            P.check(f"T+ {name} X3[{ix}]", X3[ix], c3[ix])
        for ix in components("Do"):
            P.check(f"T+ {name} Z[{ix}]", Z[ix], cz[ix])
        for i in range(3):
            P.check(f"T+ {name} Y[{i}]", Y[i], cy[i])


def main(argv=()):
    check_traceless()
    check_exchange()
    check_contractions()
    for channel in CHANNELS:
        check_laplacian(channel)
    check_tplus()


if __name__ == "__main__":
    main(sys.argv[1:])
