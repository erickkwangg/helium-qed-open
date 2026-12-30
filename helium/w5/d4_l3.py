#!/usr/bin/env python3
"""W5 stage D4, part 2: E_L3^Lambda, the retardation piece of E_SE's low-energy part, and the low-energy total
H_L^Lambda = H_L1 + H_L2 + H_L3.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D4; section 24 records this part). Pushed
before any comparison with a printed expression. Uses stage D4 part 1 (d4_low_energy.py and .json: I_eps, the
expansion rule, the momentum-space Gram algebra, H_L1), part 1b (d4_l2c.py and .json: the identity 2ph:to:3ph, H_L2)
and stage D6 part 4 (d6_e5_e6.json: F.F in momentum space, g(eps)).

    python helium/w5/d4_l3.py      # writes d4_l3.json and d4_l3_output.txt (under a minute)

m = 1, e^2 = 4 pi alpha, d = 3 - 2 eps, lnL = ln Lambda_eps (PYP21r line 432, a convention), lnq = ln|q|. Notation as in
stage D4 part 1b: N_1 = [Z alpha r_1/r_1^3]_eps = grad_1 v_1 with v_1 = -[Z alpha/r_1]_eps, F = [alpha r/r^3]_eps =
-grad_1 [alpha/r]_eps, r = r_1 - r_2, so grad_1 V = N_1 - F. NN = N_1.N_1 = [(Z alpha)^2/r_1^4]_eps, NF = N_1.F,
dEV = pi Z alpha delta^d(r_1)(E0 - V - p_2^2/2), pdp = p_1^i pi Z alpha delta^d(r_1) p_1^i; these four carry
"+ (1<->2)". Electron-electron operators are momentum-space kernels (q = p1' - p1, P_a = (p_a + p_a')/2).

The definition (PYP21r, the third term of eq:low:1; the same starting point and prefactor as E_L1 and E_L2 in part 1):
  E_L3 = e^2 int_Lambda d^dk/((2 pi)^d 2k) delta_perp^{ij}(k) delta_{k^2} <p_1^i e^{ik.r_1} (E0 - H0 - k)^-1 p_1^j
         e^{-ik.r_1}> + (1<->2),
where delta_{k^2} keeps the k^2 terms of the exponentials. How (exact, SymPy, unless a check says numerical):
  1. The resolvent at large k (part 1): its (H0 - E0)^3/k^4 term is the one whose k^2 terms give a logarithmic k
     integral, int dk k^(d-4); the lower terms give powers of Lambda, dropped as in part 1 (PYP21r's statement, not
     re-derived). The shift e^{ik.r} f(p) e^{-ik.r} = f(p - k) (checked pointwise for p^j and p^2/2) and
     delta_perp^{ij} k^j = 0 give, with X = H0 - E0 and Pk = p_1.k (noncommuting),
       delta_{k^2} [(X - Pk + k^2/2)^3] = (3/2) k^2 X^2 + Pk Pk X + Pk X Pk + X Pk Pk   (expanded in code).
  2. The angular average of delta_perp^{ij}(k) khat^m khat^n in d dimensions: the isotropic tensor
     [a delta^{ij} delta^{mn} + b (delta^{im} delta^{jn} + delta^{in} delta^{jm})] fixed by the trace over (i, j) and by
     transversality (contraction of i with m), solved in symbolic d; checked component by component against explicit
     integration over the sphere in d = 3 and d = 4.
  3. Index contraction of the operator words (p's commute with each other, not with X), done by a small
     canonicalizer: p^i p^m X p^n p^j -> S1 = p^a p^b X p^a p^b or S2 = p^2 X p^2; p^i p^m p^n X p^j and
     p^i X p^m p^n p^j -> W1 = p^2 p^a X p^a and W2 = p^a X p^a p^2. With J = e^2 int d^dk/((2 pi)^d 2k^3) =
     (2d/(d - 1)) (alpha/pi) I_eps (I_eps of part 1):
       E_L3^A = J (3/2)(d - 1)/d <p^a X^2 p^a>,  E_L3^B = J <(d S1 - S2)>/(d (d + 2)),  E_L3^C = J (d - 1) <W1 + W2>/(d (d + 2)).
  4. Expectation values on an eigenstate (checked in a matrix model: commuting Hermitian p^a, a symmetric V, phi an
     eigenvector of H0 = sum p_a^2/2 + V; a non-eigenvector fails): <p^a X^2 p^a> = <[p^a, V][V, p^a]> =
     <(grad_1 V)^2>; <A X A> = (1/2)<[A, [V, A]]> for A = p^a p^b and A = p^2; <W1 + W2> = <[p^a p^2, [V, p^a]]>.
  5. Electron-nucleus parts (v_1 = -[Z alpha/r_1]_eps), pointwise identities on test functions:
     (a) (1/2) sum [p^a p^b, [v, p^a p^b]] = Herm{(1/2) p^2 (nabla^2 v) + (1/4)[p^2, [v, p^2]] + (1/2) p^a (nabla^2 v) p^a}
         (generic v, d = 2 and 3), the form PYP21r prints;
     (b) [p_1^2, [v_1, p_1^2]] = 2[X, [v_1, p_1^2]] + 4 grad_1 v_1 . grad_1 V (generic v_1(r_1), V(r_1, r_2); d = 2 and 3;
         with 2 in place of 4 it fails), so <[p_1^2, [v_1, p_1^2]]> = 4 <NN - NF>;
     (c) part 1's identity for [p^i p^2, [h, p^i]] (h = -v_1), with its negative control;
     (d) Herm(p_1^2 f(r_1)) = {X, f} + 2(E0 - V) f - f p_2^2 (pointwise), so <p_1^2 f> = 2 <(E0 - V - p_2^2/2) f>;
         p_2^j f(r_1) p_2^j = f(r_1) p_2^2;
     (e) sum_a (grad_a V)^2 = {NN - 2 NF + (1<->2)} + 2 F.F with explicit Coulomb functions at random points (d = 3);
     with Gauss' law nabla^2 v_1 = 4 pi Z alpha delta^d(r_1) (as in parts 1 and 1b).
  6. Electron-electron parts as kernels with K = 4 pi alpha/q^2 (the kernel of [alpha/r]_eps): [A, [K, B]] ->
     (A(p') - A(p))(B(p) - B(p')) K, for both electrons. S1's kernel by two routes (directly, and through 5(a)'s form
     with nabla^2 [alpha/r] -> -q^2 K); they agree. F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps) (stage D6 part 4).
  7. The symmetric kernels are written in PYP21r's basis (P1 - P2)^2, P1.P2, q^2, (P1.q)(P2.q)/q^2 and
     Y = [(P1 - P2).q]^2/q^2; Y is then moved to coordinate space by part 1b's identity,
     alpha Y = (1/(4 pi)) {NF + (1<->2)} + (pi alpha^2/2) g(eps) q^(1 - 2 eps). Every d-dependent coefficient c(eps)
     times I_eps (and times g(eps) q^(-2 eps) for the q terms) is expanded through eps^0 by part 1's rule.
  8. H_L = H_L1 + H_L2 + H_L3 in that basis, with H_L1 and H_L2 read from parts 1 and 1b's JSON (H_L1's electron-
     electron kernel re-expanded here from its exact-in-d form and checked against the stored one).
"""

import itertools
import json
import pathlib
import random
import time

import numpy as np
import sympy as sp

import d4_low_energy as d4
import d4_l2c as d4b

HERE = pathlib.Path(__file__).resolve().parent
EPS, D, ALPHA, Z, LNL = d4.EPS, d4.D, d4.ALPHA, d4.Z, d4.LNL
LNQ = d4b.LNQ
GRAM_SYMS = [d4.P1P1, d4.P2P2, d4.P1P2, d4.P1q, d4.P2q, d4.qq]
GRAM_NAMES = ["P1P1", "P2P2", "P1P2", "P1q", "P2q", "qq"]


# ---------------------------------------------------------------------------------------------------------------
# 1. the k^2 terms
# ---------------------------------------------------------------------------------------------------------------

def k2_terms():
    """delta_{k^2} of (X - Pk + k^2/2)^3 with X, Pk noncommuting: returns (ok, expression)."""
    X, Pk = sp.symbols("X Pk", commutative=False)
    t, lam = sp.symbols("t lam")          # t = k^2; lam counts powers of k
    expr = sp.expand((X - lam * Pk + lam**2 * t / 2) ** 3)
    k2 = sp.expand(expr.coeff(lam, 2))
    target = sp.Rational(3, 2) * t * X**2 + Pk * Pk * X + Pk * X * Pk + X * Pk * Pk
    k1 = sp.expand(expr.coeff(lam, 1))
    return sp.expand(k2 - target) == 0, str(k2), str(k1)


def check_shift(n=3):
    """e^{ik.r} p^j e^{-ik.r} g = (p^j - k^j) g and e^{ik.r} (p^2/2) e^{-ik.r} g = ((p - k)^2/2) g, pointwise."""
    xs = sp.symbols(f"x1:{n + 1}", real=True)
    ks = sp.symbols(f"k1:{n + 1}", real=True)
    g = sp.Function("g")(*xs)
    ph = sp.exp(sp.I * sum(k * x for k, x in zip(ks, xs)))
    ok = True
    for j in range(n):
        lhs = ph * (-sp.I * sp.diff(g / ph, xs[j]))
        rhs = -sp.I * sp.diff(g, xs[j]) - ks[j] * g
        ok = ok and sp.simplify(sp.expand(lhs - rhs)) == 0
    lhs = ph * (-sum(sp.diff(g / ph, x, 2) for x in xs) / 2)
    rhs = (-sum(sp.diff(g, x, 2) for x in xs) / 2 + sp.I * sum(k * sp.diff(g, x) for k, x in zip(ks, xs))
           + sum(k**2 for k in ks) * g / 2)
    return ok and sp.simplify(sp.expand(lhs - rhs)) == 0


# ---------------------------------------------------------------------------------------------------------------
# 2. angular averages
# ---------------------------------------------------------------------------------------------------------------

def tensor_symbolic_d():
    """<delta_perp^{ij} khat^m khat^n> = a delta^{ij} delta^{mn} + b (delta^{im} delta^{jn} + delta^{in} delta^{jm}).
    Trace over (i, j): (a d + 2 b) delta^{mn} = (d - 1)/d delta^{mn}; contraction i = m: (a + b (d + 1)) delta^{jn} = 0."""
    a, b = sp.symbols("a b")
    sol = sp.solve([a * D + 2 * b - (D - 1) / D, a + b * (D + 1)], [a, b], dict=True)[0]
    return sp.simplify(sol[a]), sp.simplify(sol[b])


def sphere_average(d, expo, cache={}):
    """(1/Omega) int over S^(d-1) of prod_i khat_i^expo_i, by explicit integration (d = 3: spherical angles; d = 4:
    hyperspherical angles)."""
    key = (d, tuple(expo))
    if key in cache:
        return cache[key]
    if d == 3:
        th, ph = sp.symbols("theta phi", real=True)
        kh = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
        w, lims = sp.sin(th), [(ph, 0, 2 * sp.pi), (th, 0, sp.pi)]
    else:
        a, b, c = sp.symbols("a b c", real=True)
        kh = [sp.cos(a), sp.sin(a) * sp.cos(b), sp.sin(a) * sp.sin(b) * sp.cos(c), sp.sin(a) * sp.sin(b) * sp.sin(c)]
        w, lims = sp.sin(a) ** 2 * sp.sin(b), [(c, 0, 2 * sp.pi), (b, 0, sp.pi), (a, 0, sp.pi)]
    f = sp.Integer(1)
    for k, e in zip(kh, expo):
        f *= k**e
    num, den = f * w, w
    for lim in lims:
        num = sp.integrate(num, lim)
        den = sp.integrate(den, lim)
    val = sp.nsimplify(sp.simplify(num / den))
    cache[key] = val
    return val


def check_tensor_explicit(d):
    """All d^4 components of <(delta^{ij} - khat^i khat^j) khat^m khat^n> against the symbolic-d formula at this d."""
    a, b = tensor_symbolic_d()
    a, b = a.subs(D, d), b.subs(D, d)
    dl = lambda i, j: 1 if i == j else 0  # noqa: E731
    ok = True
    for i, j, m, n in itertools.product(range(d), repeat=4):
        e2 = [0] * d
        e2[m] += 1
        e2[n] += 1
        e4 = list(e2)
        e4[i] += 1
        e4[j] += 1
        avg2 = 0 if any(x % 2 for x in e2) else sphere_average(d, e2)
        avg4 = 0 if any(x % 2 for x in e4) else sphere_average(d, e4)
        explicit = dl(i, j) * avg2 - avg4
        formula = a * dl(i, j) * dl(m, n) + b * (dl(i, m) * dl(j, n) + dl(i, n) * dl(j, m))
        ok = ok and sp.simplify(explicit - formula) == 0
    # one odd moment by explicit integration (it must vanish): <khat_1^3 khat_2>
    ok = ok and sphere_average(d, [3, 1] + [0] * (d - 2)) == 0
    return ok


# ---------------------------------------------------------------------------------------------------------------
# 3. index contraction of operator words
# ---------------------------------------------------------------------------------------------------------------

def canon(word, pairs):
    """word: list of segments of index labels, separated by X; p's commute within a segment. pairs: the deltas.
    Returns the canonical name for one-X words: S1 = p^a p^b X p^a p^b, S2 = p^2 X p^2, W1 = p^2 p^a X p^a,
    W2 = p^a X p^a p^2."""
    seg_of = {lab: s for s, seg in enumerate(word) for lab in seg}
    n0 = n1 = c = 0
    for x, y in pairs:
        sx, sy = seg_of[x], seg_of[y]
        if sx == sy == 0:
            n0 += 1
        elif sx == sy == 1:
            n1 += 1
        else:
            c += 1
    return {(0, 2, 0): "S1", (1, 0, 1): "S2", (1, 1, 0): "W1", (0, 1, 1): "W2"}[(n0, c, n1)]


def contract(words):
    """sum over words of T^{ijmn} word^{ijmn}, T = [(d+1) d^{ij} d^{mn} - d^{im} d^{jn} - d^{in} d^{jm}]/(d(d+2)) (the
    symbolic-d tensor, written with its solved a and b)."""
    a, b = tensor_symbolic_d()
    out = {}
    pairings = [((("i", "j"), ("m", "n")), a), ((("i", "m"), ("j", "n")), b), ((("i", "n"), ("j", "m")), b)]
    for word in words:
        for pairs, wgt in pairings:
            name = canon(word, pairs)
            out[name] = sp.simplify(out.get(name, 0) + wgt)
    return out


# ---------------------------------------------------------------------------------------------------------------
# 4. eigenstate reductions in a matrix model (numerical, float64)
# ---------------------------------------------------------------------------------------------------------------

def matrix_model(seed=3, n=7, eigen=True):
    """Commuting Hermitian p^1, p^2 (diagonal), real symmetric V, H0 = sum p_a^2/2 + V; phi an eigenvector (or, for the
    negative control, a random vector). Returns the largest relative residual of the four reductions of item 4."""
    rng = np.random.default_rng(seed)
    P = [np.diag(rng.normal(size=n)) for _ in range(2)]
    A0 = rng.normal(size=(n, n))
    V = (A0 + A0.T) / 2
    H = sum(p @ p for p in P) / 2 + V
    w, U = np.linalg.eigh(H)
    vecs = [(w[k], U[:, k]) for k in range(n)] if eigen else [(w[0], rng.normal(size=n))]
    comm = lambda A, B: A @ B - B @ A  # noqa: E731
    psq = sum(p @ p for p in P)
    worst = 0.0
    for E0, phi in vecs:
        X = H - E0 * np.eye(n)
        ev = lambda M: float(phi @ M @ phi)  # noqa: E731
        scale = 1 + max(abs(ev(p @ p @ p @ p)) for p in P) + abs(ev(psq @ psq))
        r = []
        r.append(sum(ev(p @ X @ X @ p) - ev(comm(p, V) @ comm(V, p)) for p in P))
        s1 = sum(ev(P[a] @ P[b] @ X @ P[a] @ P[b]) for a in range(2) for b in range(2))
        s1r = sum(ev(comm(P[a] @ P[b], comm(V, P[a] @ P[b]))) for a in range(2) for b in range(2)) / 2
        r.append(s1 - s1r)
        r.append(ev(psq @ X @ psq) - ev(comm(psq, comm(V, psq))) / 2)
        wsum = sum(ev(psq @ p @ X @ p) + ev(p @ X @ p @ psq) for p in P)
        r.append(wsum - sum(ev(comm(p @ psq, comm(V, p))) for p in P))
        worst = max(worst, max(abs(x) for x in r) / scale)
    return worst


# ---------------------------------------------------------------------------------------------------------------
# 5. pointwise identities
# ---------------------------------------------------------------------------------------------------------------

def check_S1_identity(n):
    """(1/2) sum_ab [p^a p^b, [v, p^a p^b]] g = (1/2)(R + R^dagger) g, R = (1/2) p^2 (lap v) + (1/4)[p^2,[v,p^2]]
    + (1/2) p^a (lap v) p^a; generic v(x), g(x). Also returns whether LHS = R itself (it should not: R is not
    Hermitian)."""
    xs = sp.symbols(f"x1:{n + 1}", real=True)
    v = sp.Function("v")(*xs)
    g = sp.Function("g")(*xs)
    p = lambda i, u: -sp.I * sp.diff(u, xs[i])  # noqa: E731
    lap = lambda u: sum(sp.diff(u, x, 2) for x in xs)  # noqa: E731
    p2 = lambda u: -lap(u)  # noqa: E731
    lhs = 0
    for a in range(n):
        for b in range(n):
            A = lambda u, a=a, b=b: p(a, p(b, u))  # noqa: E731
            cvA = lambda u, A=A: v * A(u) - A(v * u)  # noqa: E731
            lhs += (A(cvA(g)) - cvA(A(g))) / 2
    lv = lap(v)
    cvp2 = lambda u: v * p2(u) - p2(v * u)  # noqa: E731
    dc = p2(cvp2(g)) - cvp2(p2(g))           # [p^2, [v, p^2]] g
    mid = sum(p(a, lv * p(a, g)) for a in range(n))
    R = p2(lv * g) / 2 + dc / 4 + mid / 2
    Rd = lv * p2(g) / 2 + dc / 4 + mid / 2
    herm_ok = sp.expand(lhs - (R + Rd) / 2) == 0
    plain_ok = sp.expand(lhs - R) == 0
    return herm_ok, plain_ok


def check_p2v1p2(n, coef=4):
    """[p1^2, [v1, p1^2]] g = 2 [X, [v1, p1^2]] g + coef grad_1 v1 . grad_1 V g, X = p1^2/2 + p2^2/2 + V - E0; generic
    v1(r1), V(r1, r2), g(r1, r2). coef = 2 is a negative control."""
    xs, ys = d4.coords(n)
    E0 = sp.Symbol("E0")
    v1 = sp.Function("v1")(*xs)
    V = sp.Function("V")(*xs, *ys)
    g = sp.Function("g")(*xs, *ys)
    lap1 = lambda u: sum(sp.diff(u, x, 2) for x in xs)  # noqa: E731
    lap2 = lambda u: sum(sp.diff(u, y, 2) for y in ys)  # noqa: E731
    p1sq = lambda u: -lap1(u)  # noqa: E731
    X = lambda u: -lap1(u) / 2 - lap2(u) / 2 + V * u - E0 * u  # noqa: E731
    B = lambda u: v1 * p1sq(u) - p1sq(v1 * u)  # noqa: E731
    lhs = p1sq(B(g)) - B(p1sq(g))
    rhs = 2 * (X(B(g)) - B(X(g))) + coef * sum(sp.diff(v1, x) * sp.diff(V, x) for x in xs) * g
    return sp.expand(lhs - rhs) == 0


def check_herm_p2f(n=2):
    """(1/2)(p1^2 f + f p1^2) g = (X f + f X) g + 2 (E0 - V) f g - f p2^2 g for f = f(r1), pointwise; and
    p2^j f p2^j g = f p2^2 g."""
    xs, ys = d4.coords(n)
    E0 = sp.Symbol("E0")
    f = sp.Function("f")(*xs)
    V = sp.Function("V")(*xs, *ys)
    g = sp.Function("g")(*xs, *ys)
    lap1 = lambda u: sum(sp.diff(u, x, 2) for x in xs)  # noqa: E731
    lap2 = lambda u: sum(sp.diff(u, y, 2) for y in ys)  # noqa: E731
    X = lambda u: -lap1(u) / 2 - lap2(u) / 2 + V * u - E0 * u  # noqa: E731
    lhs = (-lap1(f * g) - f * lap1(g)) / 2
    rhs = X(f * g) + f * X(g) + 2 * (E0 - V) * f * g + f * lap2(g)
    ok1 = sp.expand(lhs - rhs) == 0
    p2fp2 = sum(-sp.diff(f * sp.diff(g, y), y) for y in ys)
    ok2 = sp.expand(p2fp2 - f * (-lap2(g))) == 0
    return ok1 and ok2


def check_grad_squares(sign_cross=-2):
    """sum_a (grad_a V)^2 = {NN - 2 NF + (1<->2)} + 2 F.F, with (1<->2) of N_1.F equal to -N_2.F; also grad_1 v_1 = N_1
    and grad_1 V = N_1 - F; d = 3, explicit Coulomb functions at five random rational points (50 digits). sign_cross =
    +2 is a negative control."""
    r1 = sp.symbols("a1:4", real=True)
    r2 = sp.symbols("b1:4", real=True)
    rr = [r1[m] - r2[m] for m in range(3)]
    nrm = lambda v: sp.sqrt(sum(c**2 for c in v))  # noqa: E731
    v1 = -Z * ALPHA / nrm(r1)
    V = -Z * ALPHA / nrm(r1) - Z * ALPHA / nrm(r2) + ALPHA / nrm(rr)
    F = [ALPHA * c / nrm(rr) ** 3 for c in rr]
    N1 = [Z * ALPHA * c / nrm(r1) ** 3 for c in r1]
    N2 = [Z * ALPHA * c / nrm(r2) ** 3 for c in r2]
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))  # noqa: E731
    g1V = [sp.diff(V, x) for x in r1]
    g2V = [sp.diff(V, y) for y in r2]
    lhs = dot(g1V, g1V) + dot(g2V, g2V)
    NF1, NF2img = dot(N1, F), -dot(N2, F)
    rhs = dot(N1, N1) + sign_cross * NF1 + dot(N2, N2) + sign_cross * NF2img + 2 * dot(F, F)
    exprs = [lhs - rhs] + [sp.diff(v1, r1[m]) - N1[m] for m in range(3)] + [g1V[m] - (N1[m] - F[m]) for m in range(3)]
    rnd = random.Random(24)
    ok = True
    for _ in range(5):
        pt = {v: sp.Rational(rnd.randint(-9, 9), rnd.randint(1, 5)) for v in (*r1, *r2)}
        pt[Z], pt[ALPHA] = sp.Rational(rnd.randint(1, 9), 2), sp.Rational(1, rnd.randint(2, 9))
        for e in exprs:
            ok = ok and abs(sp.N(e.subs(pt), 50)) < sp.Float("1e-40")
    return ok


def check_commutator_squares(n=3):
    """[p^a, V][V, p^a] g = (d_a V)^2 g summed, pointwise (generic V)."""
    xs = sp.symbols(f"x1:{n + 1}", real=True)
    V = sp.Function("V")(*xs)
    g = sp.Function("g")(*xs)
    p = lambda i, u: -sp.I * sp.diff(u, xs[i])  # noqa: E731
    tot = 0
    for a in range(n):
        cVp = lambda u, a=a: V * p(a, u) - p(a, V * u)  # noqa: E731  [V, p^a]
        tot += p(a, V * cVp(g)) - V * p(a, cVp(g))      # [p^a, V] applied to [V, p^a] g
    return sp.expand(tot - sum(sp.diff(V, x) ** 2 for x in xs) * g) == 0


# ---------------------------------------------------------------------------------------------------------------
# 6, 7. electron-electron kernels and the basis
# ---------------------------------------------------------------------------------------------------------------

def ee_kernels():
    """Per electron a, kernels relative to K (K = 4 pi alpha/q^2): S1 = (1/2) sum [p^a p^b,[K,p^a p^b]],
    S2 = (1/2)[p^2,[K,p^2]], W = [p^a p^2,[K,p^a]]; and S1 by the second route (5(a)'s form). Summed over a = 1, 2."""
    tot = {"S1": 0, "S2": 0, "W": 0, "S1_route2": 0}
    for a in (1, 2):
        f, i = d4.MOM[a]
        ff, ii, fi = d4.dot(f, f), d4.dot(i, i), d4.dot(f, i)
        tot["S1"] += -sp.Rational(1, 2) * (ff**2 - 2 * fi**2 + ii**2)
        tot["S2"] += -sp.Rational(1, 2) * (ff - ii) ** 2
        Af = d4.scal(ff, f)
        Ai = d4.scal(ii, i)
        tot["W"] += d4.dot(d4.add(Af, d4.scal(-1, Ai)), d4.add(i, d4.scal(-1, f)))
        # route 2: Herm{(1/2) p^2 (lap K) + (1/4)[p^2,[K,p^2]] + (1/2) p^a (lap K) p^a}, lap K -> -q^2 K
        lapK = -d4.qq
        tot["S1_route2"] += (sp.Rational(1, 2) * (ff + ii) / 2 * lapK - sp.Rational(1, 4) * (ff - ii) ** 2
                             + sp.Rational(1, 2) * fi * lapK)
    return {k: sp.expand(v) for k, v in tot.items()}


def swap12(expr):
    """Electron exchange on a kernel: P1 <-> P2, q -> -q."""
    return sp.expand(expr.subs({d4.P1P1: d4.P2P2, d4.P2P2: d4.P1P1, d4.P1q: -d4.P2q, d4.P2q: -d4.P1q},
                               simultaneous=True))


def to_basis(kern):
    """A symmetric kernel a(P1^2 + P2^2) + b P1.P2 + c q^2 + e ((P1.q)^2 + (P2.q)^2)/q^2 + f (P1.q)(P2.q)/q^2 written as
    {(P1-P2)^2: a, P1.P2: b + 2a, q^2: c, Y: e, (P1.q)(P2.q)/q^2: f + 2e}; asserts that the kernel has this form."""
    kern = sp.expand(kern)
    assert sp.expand(kern - swap12(kern)) == 0, "kernel not symmetric under 1<->2"
    poly = sp.Poly(sp.expand(kern * d4.qq), *GRAM_SYMS)
    get = lambda **e: poly.coeff_monomial(tuple(e.get(n, 0) for n in GRAM_NAMES))  # noqa: E731
    a, b = get(P1P1=1, qq=1), get(P1P2=1, qq=1)
    c, e, f = get(qq=2), get(P1q=2), get(P1q=1, P2q=1)
    out = {"(P1-P2)^2": a, "P1.P2": sp.expand(b + 2 * a), "q^2": c, "Y": e, "(P1.q)(P2.q)/q^2": sp.expand(f + 2 * e)}
    back = (out["(P1-P2)^2"] * (d4.P1P1 + d4.P2P2 - 2 * d4.P1P2) + out["P1.P2"] * d4.P1P2 + out["q^2"] * d4.qq
            + out["Y"] * (d4.P1q - d4.P2q) ** 2 / d4.qq + out["(P1.q)(P2.q)/q^2"] * d4.P1q * d4.P2q / d4.qq)
    assert sp.expand(back - kern) == 0, "kernel outside the basis"
    return out


# ---------------------------------------------------------------------------------------------------------------
# bookkeeping: a result is {basis key: coefficient(eps) times I_eps}; expansion through eps^0
# ---------------------------------------------------------------------------------------------------------------

EN_KEYS = ["dEV", "NN", "NF", "pdp"]
EE_KEYS = ["(P1-P2)^2", "q^2", "P1.P2", "(P1.q)(P2.q)/q^2", "Y", "s1s2 q^2"]


def rule(c_trunc):
    """Part 1's rule, checked there and again in main() (d4.rule_check): for c = c0 + c1 eps,
    c I_eps = c0 (5/18 + lnL/6) + c1/6 + O(eps). I_eps has a simple pole, so c through eps^1 is all that enters."""
    c0, c1 = c_trunc.coeff(EPS, 0), c_trunc.coeff(EPS, 1)
    return sp.expand(c0 * sp.Rational(5, 18) + c1 / 6), sp.expand(c0 / 6)


def expand_coef(c):
    """c(eps) I_eps -> (finite, coefficient of lnL); c may depend on d. Truncating c at eps^1 first is exact here (the
    direct series of the product took about 50 s per coefficient)."""
    c = sp.sympify(c).subs(D, 3 - 2 * EPS)
    if c == 0:
        return sp.Integer(0), sp.Integer(0)
    return rule(d4b.trunc1(c))


def expand_q(c):
    """c(eps) g(eps) q^(-2 eps) I_eps -> finite (with ln 2, lnq) + lnL coefficient, for pi alpha^3 q terms."""
    if c == 0:
        return sp.Integer(0), sp.Integer(0)
    cc = d4b.trunc1(sp.sympify(c).subs(D, 3 - 2 * EPS) * G_EPS * sp.exp(-2 * EPS * LNQ))
    fin, lg = rule(sp.expand(sp.expand_log(cc, force=True)))
    return sp.expand(sp.expand_log(fin, force=True)), sp.expand(lg)


def g_eps():
    d6e = json.loads((HERE / "d6_e5_e6.json").read_text())
    assert d6e["F.F_momentum_space"]["statement"].startswith("F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps)")
    return sp.sympify(d6e["F.F_momentum_space"]["g(eps)"], locals={"epsilon": EPS})


G_EPS = g_eps()


def finalize(raw):
    """raw: {"en": {key: c(d)}, "ee": {key: c(d)}, "q": c(d)} -> expanded {"en": {key: (fin, lnL)}, ...}."""
    out = {"en": {}, "ee": {}}
    for k in EN_KEYS:
        out["en"][k] = expand_coef(raw["en"].get(k, 0))
    for k in EE_KEYS:
        out["ee"][k] = expand_coef(raw["ee"].get(k, 0))
    out["q"] = expand_q(raw.get("q", 0))
    return out


def move_Y(raw):
    """Apply part 1b's identity to the Y term: alpha^2 c I_eps Y -> (alpha/pi)(c/4) I_eps {NF + (1<->2)}
    + pi alpha^3 (c/2) I_eps g q^(-2 eps) q. Returns a new raw dict without Y."""
    c = raw["ee"].get("Y", 0)
    new = {"en": dict(raw["en"]), "ee": {k: v for k, v in raw["ee"].items() if k != "Y"}, "q": raw.get("q", 0)}
    new["en"]["NF"] = sp.simplify(new["en"].get("NF", 0) + c / 4)
    new["q"] = sp.simplify(new["q"] + c / 2)
    return new


def fmt(res):
    s = []
    for part in ("en", "ee"):
        for k, (fin, lg) in res[part].items():
            if fin != 0 or lg != 0:
                s.append(f"{part}:{k}: {fin} + ({lg}) lnL")
    fin, lg = res["q"]
    s.append(f"pi alpha^3 q: {fin} + ({lg}) lnL")
    return s


def as_json(res):
    j = {part: {k: {"finite": str(f), "lnLambda_eps": str(l)} for k, (f, l) in res[part].items()} for part in ("en", "ee")}
    j["pi alpha^3 q"] = {"finite": str(res["q"][0]), "lnLambda_eps": str(res["q"][1])}
    return j


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    checks = {}
    res = {"stage": "D4 part 2", "units": "m = 1; (alpha/pi) times the electron-nucleus operators dEV = pi Z alpha "
           "delta^d(r_1)(E0 - V - p_2^2/2), NN = [(Z alpha)^2/r_1^4]_eps, NF = N_1.F, pdp = p_1^i pi Z alpha delta^d(r_1) "
           "p_1^i (each + (1<->2)); alpha^2 times the electron-electron kernels (q = p1' - p1, P_a = (p_a + p_a')/2, "
           "Y = [(P1-P2).q]^2/q^2); pi alpha^3 q; (4 pi)^eps Gamma(1 + eps) pulled out per loop; lnLambda_eps = 1/eps + "
           "2 ln(alpha^-2) - 2 ln(2 lambda); lnq = ln|q|"}
    out("W5 stage D4 part 2: E_L3^Lambda (retardation) and the low-energy total H_L = H_L1 + H_L2 + H_L3")

    # 1
    ok, k2, k1 = k2_terms()
    checks["delta_{k^2}(X - Pk + k^2/2)^3 = (3/2)k^2 X^2 + Pk Pk X + Pk X Pk + X Pk Pk"] = ok
    out(f"  k^2 terms: {k2};  k^1 terms (odd, vanish on averaging): {k1}")
    checks["shift e^{ikr} f(p) e^{-ikr} = f(p - k) for p^j and p^2/2 (d=3, pointwise)"] = check_shift(3)
    checks["part 1's rule c(eps) I_eps = c0 (5/18 + lnL/6) + c1/6, from I_eps's closed form"] = d4.rule_check()
    fin_dir, lg_dir = d4.expand_with_I(2 * (3 - 2 * EPS) / ((2 - 2 * EPS) * (5 - 2 * EPS)))
    checks["the rule equals the direct series for one coefficient of E_L3^B, 2d/((d-1)(d+2))"] = (
        expand_coef(2 * D / ((D - 1) * (D + 2))) == (sp.expand(fin_dir), sp.expand(lg_dir)))
    rs = d4.resolvent_series()
    checks["resolvent's 1/k^4 coefficient is +(H0 - E0)^3 (part 1's series)"] = rs[3] == 1

    # 2
    ta, tb = tensor_symbolic_d()
    out(f"  <delta_perp^ij khat^m khat^n> = {ta} d^ij d^mn + ({tb})(d^im d^jn + d^in d^jm)")
    checks["tensor: a = (d+1)/(d(d+2)), b = -1/(d(d+2)) (symbolic d)"] = (
        sp.simplify(ta - (D + 1) / (D * (D + 2))) == 0 and sp.simplify(tb + 1 / (D * (D + 2))) == 0)
    checks["tensor: all 81 components by explicit integration in d = 3"] = check_tensor_explicit(3)
    checks["tensor: all 256 components by explicit integration in d = 4"] = check_tensor_explicit(4)

    # 3: prefactors and contractions
    J = sp.simplify((4 * sp.pi * ALPHA / 2) * D / (sp.pi**2 * (D - 1)) / (ALPHA / sp.pi))
    checks["J = e^2 int d^dk/((2pi)^d 2k^3) = (2d/(d-1)) (alpha/pi) I_eps"] = sp.simplify(J - 2 * D / (D - 1)) == 0
    cA = sp.simplify(J * sp.Rational(3, 2) * (D - 1) / D)
    cB = contract([[["i", "m"], ["n", "j"]]])
    cC = contract([[["i", "m", "n"], ["j"]], [["i"], ["m", "n", "j"]]])
    cB = {k: sp.simplify(J * v) for k, v in cB.items()}
    cC = {k: sp.simplify(J * v) for k, v in cC.items()}
    out(f"  coefficients of (alpha/pi) I_eps: A: {cA} <p^a X^2 p^a>; B: {cB}; C: {cC}")
    checks["E_L3^A coefficient 3 (no d)"] = cA == 3
    checks["E_L3^B = (2/((d-1)(d+2))) (d S1 - S2)"] = (set(cB) == {"S1", "S2"}
                                                      and sp.simplify(cB["S1"] - 2 * D / ((D - 1) * (D + 2))) == 0
                                                      and sp.simplify(cB["S2"] + 2 / ((D - 1) * (D + 2))) == 0)
    checks["E_L3^C = (2/(d+2)) (W1 + W2)"] = (set(cC) == {"W1", "W2"} and sp.simplify(cC["W1"] - 2 / (D + 2)) == 0
                                              and sp.simplify(cC["W2"] - 2 / (D + 2)) == 0)
    cS1, cS2, cW = cB["S1"], cB["S2"], cC["W1"]

    # 4
    worst = matrix_model()
    worst_bad = matrix_model(eigen=False)
    out(f"  matrix model: largest relative residual {worst:.1e} on eigenvectors, {worst_bad:.1e} on a random vector")
    checks["eigenstate reductions in the matrix model (relative 1e-10)"] = worst < 1e-10
    checks["negative control: the reductions fail on a non-eigenvector"] = worst_bad > 1e-3
    checks["<A X A> = (1/2)<[A,[X,A]]> (part 1's exact matrix example)"] = d4.double_commutator_matrix_check()

    # 5
    h2, p2 = check_S1_identity(2)
    h3, p3 = check_S1_identity(3)
    checks["S1 identity as Hermitian parts (d=2, pointwise)"] = h2
    checks["S1 identity as Hermitian parts (d=3, pointwise)"] = h3
    checks["S1 identity does not hold without the Hermitian part (d=2): its right side is not Hermitian"] = not p2
    checks["[p1^2,[v1,p1^2]] = 2[X,[v1,p1^2]] + 4 grad v1.grad V (d=2, pointwise)"] = check_p2v1p2(2)
    checks["[p1^2,[v1,p1^2]] = 2[X,[v1,p1^2]] + 4 grad v1.grad V (d=3, pointwise)"] = check_p2v1p2(3)
    checks["negative control: with 2 grad v1.grad V it fails (d=2)"] = not check_p2v1p2(2, coef=2)
    checks["part 1's [p^i p^2,[h,p^i]] identity (d=2, pointwise)"] = d4.check_identity_L2A(2)
    checks["part 1's [p^i p^2,[h,p^i]] identity (d=3, pointwise)"] = d4.check_identity_L2A(3)
    checks["negative control: part 1's identity with the p2 term's sign flipped fails (d=2)"] = (
        not d4.check_identity_L2A(2, sign_p2=+1))
    checks["[V,[p1^2,h]] = 2 grad h.grad V (d=3, pointwise)"] = d4.check_comm_V_p2_h(3)
    checks["Herm(p1^2 f) = {X,f} + 2(E0-V)f - f p2^2 and p2 f(r1) p2 = f p2^2 (d=2, pointwise)"] = check_herm_p2f(2)
    checks["sum_a (grad_a V)^2 = {NN - 2NF + (1<->2)} + 2F.F; grad v1 = N1; grad_1 V = N1 - F (d=3, explicit)"] = (
        check_grad_squares())
    checks["negative control: with +2 NF it fails"] = not check_grad_squares(sign_cross=2)
    checks["[p^a,V][V,p^a] = (grad V)^2 (d=3, pointwise)"] = check_commutator_squares(3)

    # electron-nucleus operators of each word, in the basis (coefficients of dEV, NN, NF, pdp):
    #   lap v1 = 4 pi Z alpha delta = 4 (pi Z alpha delta); Herm(p1^2 pi Z alpha delta) -> 2 dEV;
    #   grad v1 . grad_1 V = NN - NF; (grad_1 V)^2 = NN - 2 NF + F.F
    gv_gV = {"NN": 1, "NF": -1}
    S1_en = {"dEV": sp.Rational(1, 2) * 4 * 2, "pdp": sp.Rational(1, 2) * 4}
    for k, v in gv_gV.items():
        S1_en[k] = S1_en.get(k, 0) + sp.Rational(1, 4) * 4 * v       # (1/4)<[p^2,[v1,p^2]]> = (1/4) 4 <NN - NF>
    S2_en = {k: sp.Rational(1, 2) * 4 * v for k, v in gv_gV.items()}  # (1/2)<[p^2,[v1,p^2]]>
    # W: [p^i p^2,[v1,p^i]] = -[p^i p^2,[h,p^i]] = -[V,[p1^2,h]] - 2 lap h (E0 - V) + p2 lap h p2, h = -v1:
    #   -[V,[p1^2,h]] = -2 grad h.grad V = 2 grad v1.grad V; lap h = -4 (pi Z alpha delta) -> 8 pi Z alpha delta (E0-V)
    #   - 4 pi Z alpha delta p2^2 = 8 dEV
    W_en = {"dEV": 8}
    for k, v in gv_gV.items():
        W_en[k] = W_en.get(k, 0) + 2 * v
    out(f"  electron-nucleus words: S1 -> {S1_en}, S2 -> {S2_en}, W1 + W2 -> {W_en}")

    # 6
    ek = ee_kernels()
    checks["S1's kernel by two routes (direct; 5(a)'s Hermitian form)"] = sp.expand(ek["S1"] - ek["S1_route2"]) == 0
    out(f"  electron-electron kernels / K, both electrons: S1 {ek['S1']}; S2 {ek['S2']}; W {ek['W']}")
    # (alpha/pi) I_eps c (4 pi alpha/q^2) kernel = alpha^2 I_eps 4 c kernel/q^2 (c, which depends on d, is applied to
    # the basis coefficients afterwards)
    toK = lambda kern: sp.expand(4 * kern / d4.qq)  # noqa: E731

    # ---------------- E_L3^A ----------------
    rawA = {"en": {"NN": cA, "NF": -2 * cA}, "ee": {},
            # (alpha/pi) cA I_eps 2 F.F, F.F -> -pi^2 alpha^2 g q^(1-2eps): pi alpha^3 q x (-2 cA) g q^(-2eps) I_eps
            "q": -2 * cA}
    # ---------------- E_L3^B ----------------
    rawB = {"en": {k: sp.simplify(cS1 * S1_en.get(k, 0) + cS2 * S2_en.get(k, 0)) for k in EN_KEYS}}
    bS1, bS2 = to_basis(toK(ek["S1"])), to_basis(toK(ek["S2"]))
    rawB["ee"] = {k: sp.simplify(cS1 * bS1[k] + cS2 * bS2[k]) for k in bS1}
    rawB["q"] = 0
    # B in the "first form": coefficients of [p^2,[V,p^2]] and of p^i [p^j,[V,p^j]] p^i (= that of p^2 [p^i,[V,p^i]])
    B_first = {"[p1^2,[V,p1^2]]": expand_coef(cS1 / 4 + cS2 / 2),
               "p1^i [p1^j,[V,p1^j]] p1^i and p1^2 [p1^i,[V,p1^i]]": expand_coef(cS1 / 2)}
    # ---------------- E_L3^C ----------------
    rawC = {"en": {k: sp.simplify(cW * W_en.get(k, 0)) for k in EN_KEYS}}
    rawC["ee"] = {k: sp.simplify(cW * v) for k, v in to_basis(toK(ek["W"])).items()}
    rawC["q"] = 0
    C_first = {"[p1^i p1^2,[V,p1^i]]": expand_coef(cW)}

    parts = {}
    for name, raw in (("E_L3_A", rawA), ("E_L3_B", rawB), ("E_L3_C", rawC)):
        parts[name] = finalize(raw)
        out("")
        out(f"{name} (before the identity for Y):")
        for s in fmt(parts[name]):
            out(f"    {s}")
    out(f"  E_L3^B first form: {B_first}")
    out(f"  E_L3^C first form: {C_first}")

    # ---------------- E_L3 total ----------------
    rawT = {"en": {}, "ee": {}, "q": 0}
    for raw in (rawA, rawB, rawC):
        for part in ("en", "ee"):
            for k, v in raw[part].items():
                rawT[part][k] = sp.simplify(rawT[part].get(k, 0) + v)
        rawT["q"] = sp.simplify(rawT["q"] + raw["q"])
    sumAB = finalize(rawT)
    EL3 = finalize(move_Y(rawT))
    out("")
    out("E_L3^Lambda = E_L3^A + E_L3^B + E_L3^C, Y moved by part 1b's identity:")
    for s in fmt(EL3):
        out(f"    {s}")
    checks["E_L3 total: no Y left"] = EL3["ee"]["Y"] == (0, 0)

    # ---------------- H_L = H_L1 + H_L2 + H_L3 ----------------
    p1 = json.loads((HERE / "d4_low_energy.json").read_text())
    p1b = json.loads((HERE / "d4_l2c.json").read_text())
    assert p1["all_checks_pass"] and p1b["all_checks_pass"]
    S1S2 = sp.Symbol("s1s2")
    loc = dict(zip(GRAM_NAMES, GRAM_SYMS))
    loc.update({"s1s2": S1S2, "d": D})
    # H_L1: electron-nucleus (alpha^2 Z delta = (alpha/pi) pi Z alpha delta), kernel from its exact-in-d form
    L1 = {"en": {k: (sp.Integer(0), sp.Integer(0)) for k in EN_KEYS}, "ee": {}}
    e1 = p1["H_L1"]["en_rewritten"]
    L1["en"]["dEV"] = (sp.sympify(e1["Zdelta(r1)(E0-V-p2^2/2)"]["finite"]),
                       sp.sympify(e1["Zdelta(r1)(E0-V-p2^2/2)"]["lnLambda_eps"]))
    L1["en"]["pdp"] = (sp.sympify(e1["p1 Zdelta(r1) p1"]["finite"]), sp.sympify(e1["p1 Zdelta(r1) p1"]["lnLambda_eps"]))
    k1 = sp.expand(sp.sympify(p1["H_L1"]["ee_exact_in_d_over_alpha2_I_eps"], locals=loc))
    k1_spin = sp.expand(k1.coeff(S1S2))
    k1_rest = sp.expand(k1 - k1_spin * S1S2)
    rawL1ee = to_basis(k1_rest)
    rawL1ee["s1s2 q^2"] = sp.simplify(k1_spin / d4.qq)
    L1["ee"] = {k: expand_coef(rawL1ee.get(k, 0)) for k in EE_KEYS}
    stored = p1["H_L1"]
    checks["H_L1 kernel re-expanded here equals part 1's stored coefficients"] = (
        L1["ee"]["s1s2 q^2"] == (sp.sympify(stored["ee_sigma1.sigma2_q^2"]["finite"]),
                                 sp.sympify(stored["ee_sigma1.sigma2_q^2"]["lnLambda_eps"]))
        and all(sp.simplify(L1["ee"][k][0] - m * sp.sympify(stored["ee_[q^2+4P1.P2-4(P1.q)(P2.q)/q^2]"]["finite"])) == 0
                and sp.simplify(L1["ee"][k][1]
                                - m * sp.sympify(stored["ee_[q^2+4P1.P2-4(P1.q)(P2.q)/q^2]"]["lnLambda_eps"])) == 0
                for k, m in (("q^2", 1), ("P1.P2", 4), ("(P1.q)(P2.q)/q^2", -4))))
    L1["q"] = (sp.Integer(0), sp.Integer(0))
    # H_L2
    h2 = p1b["H_L2"]
    pr = lambda e: (sp.sympify(e["finite"]), sp.sympify(e["lnLambda_eps"]))  # noqa: E731
    dE, pdp2 = pr(h2["(alpha/pi) Z alpha delta(r1)(E0 - V)"]), pr(h2["(alpha/pi) p2 Z alpha delta(r1) p2"])
    checks["H_L2's delta(E0 - V) and p2 delta p2 terms combine into dEV (ratio -1/2)"] = all(
        sp.simplify(pdp2[m] + dE[m] / 2) == 0 for m in (0, 1))
    L2 = {"en": {"dEV": (sp.simplify(dE[0] / sp.pi), sp.simplify(dE[1] / sp.pi)),
                 "NN": pr(h2["(alpha/pi) N1.N1"]), "NF": pr(h2["(alpha/pi) N1.F"]),
                 "pdp": (sp.Integer(0), sp.Integer(0))}}
    Rf = to_basis(sp.sympify(h2["alpha^2 momentum kernel R (finite)"], locals=loc))
    Rl = to_basis(sp.sympify(h2["alpha^2 momentum kernel R (lnL)"], locals=loc))
    L2["ee"] = {k: (sp.sympify(Rf.get(k, 0)), sp.sympify(Rl.get(k, 0))) for k in EE_KEYS}
    checks["H_L2's kernel has no Y"] = L2["ee"]["Y"] == (0, 0)
    L2["q"] = pr(h2["pi alpha^3 q"])
    HL = {"en": {}, "ee": {}}
    for part, keys in (("en", EN_KEYS), ("ee", EE_KEYS)):
        for k in keys:
            HL[part][k] = tuple(sp.expand(sp.expand_log(L1[part][k][m] + L2[part][k][m] + EL3[part][k][m], force=True))
                                for m in (0, 1))
    HL["q"] = tuple(sp.expand(sp.expand_log(L1["q"][m] + L2["q"][m] + EL3["q"][m], force=True)) for m in (0, 1))
    out("")
    out("H_L^Lambda = H_L1 + H_L2 + H_L3:")
    for s in fmt(HL):
        out(f"    {s}")

    res["k2_terms"] = k2
    res["angular_tensor"] = {"a": str(ta), "b": str(tb),
                             "statement": "<delta_perp^ij khat^m khat^n> = a d^ij d^mn + b (d^im d^jn + d^in d^jm)"}
    res["coefficients_of_alpha/pi_I_eps"] = {"A <p^a X^2 p^a>": str(cA), "B S1": str(cS1), "B S2": str(cS2),
                                             "C W1 + W2": str(cW)}
    res["electron_nucleus_words"] = {"S1": {k: str(v) for k, v in S1_en.items()},
                                     "S2": {k: str(v) for k, v in S2_en.items()},
                                     "W1+W2": {k: str(v) for k, v in W_en.items()}}
    res["electron_electron_kernels_over_K"] = {k: str(v) for k, v in ek.items()}
    for name in parts:
        res[name] = as_json(parts[name])
    res["E_L3_B_first_form"] = {k: {"finite": str(f), "lnLambda_eps": str(l)} for k, (f, l) in B_first.items()}
    res["E_L3_C_first_form"] = {k: {"finite": str(f), "lnLambda_eps": str(l)} for k, (f, l) in C_first.items()}
    res["E_L3_sum_before_identity"] = as_json(sumAB)
    res["E_L3"] = as_json(EL3)
    res["H_L"] = as_json(HL)
    res["H_L1_in_basis"] = as_json(L1)
    res["H_L2_in_basis"] = as_json(L2)
    res["checks"] = {k: bool(v) for k, v in checks.items()}
    res["all_checks_pass"] = all(res["checks"].values())
    res["inputs"] = ["the definition of E_L3 (PYP21r eq:low:1's third term, the prefactor e^2 int d^dk/((2pi)^d 2k) "
                     "as for E_L1 and E_L2 in part 1)",
                     "d4_low_energy.json and d4_low_energy.py (I_eps and its expansion rule, Gram algebra, H_L1; "
                     "stage D4 part 1, 58d4c60)",
                     "d4_l2c.json (the identity 2ph:to:3ph and H_L2; stage D4 part 1b, 9e3324f)",
                     "d6_e5_e6.json (F.F in momentum space, g(eps); stage D6 part 4)"]
    res["notes"] = ["the lower terms of the resolvent with the k^2 terms of the exponentials give powers of Lambda, "
                    "not logarithms; they are dropped as in part 1 (a statement, not a check)",
                    "Gauss' law in d dimensions, nabla^2 v_1 = 4 pi Z alpha delta^d(r_1), as in parts 1 and 1b",
                    "the four electron-nucleus operators carry + (1<->2); for electron 2, NF stands for the (1<->2) "
                    "image of N_1.F, which is -N_2.F (checked in item 5(e))"]
    out("")
    for k, v in res["checks"].items():
        out(f"  check {k}: {v}")
    out(f"all checks pass: {res['all_checks_pass']}")
    out(f"time {time.time() - t0:.1f} s")
    (HERE / "d4_l3.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d4_l3_output.txt").write_text("\n".join(lines) + "\n")
    assert res["all_checks_pass"]


if __name__ == "__main__":
    main()
