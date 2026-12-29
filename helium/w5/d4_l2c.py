#!/usr/bin/env python3
"""W5 stage D4, part 1b: E_L2^C, the identity that moves E_L2^B's [(P1 - P2).q]^2/q^2 term to coordinate space, and the
assembled H_L2 of E_SE's low-energy part.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D4; section 23 records this part). Pushed
before any comparison with a printed expression. Uses stage D4 part 1 (d4_low_energy.py and .json: the prefactor
(2 alpha/pi) I_eps of E_L2, E_L2^A and E_L2^B) and stage D6 part 4 (d6_e5_e6.py and .json: the bubble integral and
F.F in momentum space).

    python helium/w5/d4_l2c.py      # writes d4_l2c.json and d4_l2c_output.txt (seconds)

m = 1, e^2 = 4 pi alpha, d = 3 - 2 eps, lnL = ln Lambda_eps (PYP21r line 432, a convention). Notation as in stage D6
part 4: F = [alpha r/r^3]_eps = -grad_1 [alpha/r]_eps, N_a = [Z alpha r_a/r_a^3]_eps = grad_a(-[Z alpha/r_a]_eps),
r = r_1 - r_2. Electron-electron operators are momentum-space kernels (q = p1' - p1, P_a = (p_a + p_a')/2).

1. E_L2^C = (2 alpha/pi) I_eps <[dj_1^i, [V, p_1^i]]> + (1<->2) with the orbit-orbit part of dj_1,
   -(alpha/2) W^{ij} p_2^j (W = [delta^{ij}/r + r^i r^j/r^3]_eps), and the electron-electron part of V:
   [dj_1^i, [[alpha/r], p_1^i]] = -(alpha/2) W^{ij} [p_2^j, i d_1^i [alpha/r]] = (alpha/2) W^{ij} d^i d^j [alpha/r]
   (checked pointwise on test functions; (1<->2) gives the same, so the sum is alpha W^{ij} d^i d^j [alpha/r]).
   In momentum space, with (alpha/2) W^{ij} -> (4 pi alpha/k^2) delta_perp^{ij}(k) (the orbit-orbit kernel of H^(4),
   stage D4 part 1) and d^i d^j [alpha/r] -> -q^i q^j 4 pi alpha/q^2, the product is the convolution
     alpha W^{ij} d^i d^j [alpha/r] -> -32 pi^2 alpha^2 I_C,  I_C = int d^dk/(2pi)^d [l^2 - (k.l)^2/k^2]/(k^2 l^2), l = q - k.
   I_C is reduced in code to the one-loop integrals G(a, b) = int d^dk/(2pi)^d 1/(k^2a l^2b) (Feynman parameters;
   G = 0 if a or b is a non-positive integer, scaleless), with k.l = (q^2 - k^2 - l^2)/2, and one loop factor
   (4 pi)^eps Gamma(1 + eps) is pulled out of the convolution (PYP21r line 341; as for F.F in stage D6 part 4).
   Checks: G(1,1) equals stage D6 part 4's bubble exactly in d; G(2,1) and G(1,1) by numerical Feynman-parameter
   integration at d = 9/2 and 27/10, where the x integral converges (relative 1e-9); at d = 3 a second route in
   coordinate space: W^{ij} d^i d^j (1/r) = 2/r^4 for r != 0 (explicit), and the
   d = 3 Fourier transform of r^-4 by analytic continuation, -pi^2 q, give the same -2 pi^2 alpha^2 q.
2. The identity. T = (p1^2 + p2^2)/2 has T' - T = (P1 - P2).q on a kernel (Gram algebra), so
   alpha [(P1 - P2).q]^2/q^2 is the kernel of (1/(4 pi)) [T, [T, [alpha/r]_eps]]. With T = H0 - V and K = [alpha/r]:
   [T, [T, K]] = [H0 - E0, [T, K]] - sum_a grad_a K . grad_a V pointwise (checked on test functions, d = 2 and 3); the
   first term has zero expectation value on eigenstates. And -sum_a grad_a K . grad_a V = {N_1.F + (1<->2)} - 2 F.F
   (checked with explicit Coulomb functions in d = 3). With stage D6 part 4's F.F = -pi^2 alpha^2 g(eps) q^(1-2eps):
     alpha [(P1 - P2).q]^2/q^2 = (1/(4 pi)) {N_1.F + (1<->2)} + (pi alpha^2/2) g(eps) q^(1 - 2 eps)  (expectation values).
3. H_L2 = E_L2^A + E_L2^B + E_L2^C, with E_L2^A's [V, [p1^2, [Z alpha/r1]]] = 2 grad_1(Z alpha/r1) . grad_1 V
   = -2 N_1.N_1 + 2 N_1.F (N_1.N_1 = [(Z alpha)^2/r_1^4]_eps) and E_L2^B's [(P1 - P2).q]^2/q^2 term replaced by item 2,
   each product with I_eps expanded through eps^0 (the O(eps) terms of g, q^(-2 eps) and I_C meet I_eps's pole).
"""

import json
import pathlib
import time

import mpmath
import sympy as sp

import d4_low_energy as d4
import d6_e5_e6 as d64

HERE = pathlib.Path(__file__).resolve().parent
EPS, D, ALPHA, Z, LNL = d4.EPS, d4.D, d4.ALPHA, d4.Z, d4.LNL
LNQ = sp.Symbol("lnq")   # ln|q| (m = 1)


def trunc1(x):
    """x through eps^1 (x analytic at eps = 0), exact."""
    return sp.expand(sp.simplify(sp.series(x, EPS, 0, 2).removeO()))


def G(a, b, d=D):
    """int d^dk/(2pi)^d 1/((k^2)^a ((q - k)^2)^b) / (q^2)^(d/2 - a - b), Euclidean, by Feynman parameters:
    Gamma(a + b - d/2) B(d/2 - a, d/2 - b) / ((4 pi)^(d/2) Gamma(a) Gamma(b)); 0 for a or b a non-positive integer."""
    a, b = sp.sympify(a), sp.sympify(b)
    if (a.is_integer and a <= 0) or (b.is_integer and b <= 0):
        return sp.Integer(0)
    return (sp.gamma(a + b - d / 2) * sp.gamma(d / 2 - a) * sp.gamma(d / 2 - b)
            / ((4 * sp.pi) ** (d / 2) * sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b)))


def G_numeric(a, b, d):
    """The same by numerical integration over the Feynman parameter x (40 digits): Gamma(a+b-d/2)/((4pi)^(d/2)
    Gamma(a)Gamma(b)) int_0^1 x^(a-1) (1-x)^(b-1) [x(1-x)]^(d/2-a-b) dx. The x integral converges only for d > 2a and
    d > 2b; elsewhere the Gamma functions continue it."""
    with mpmath.workdps(40):
        f = lambda x: x ** (a - 1) * (1 - x) ** (b - 1) * (x * (1 - x)) ** (d / 2 - a - b)  # noqa: E731
        return (mpmath.gamma(a + b - d / 2) / ((4 * mpmath.pi) ** (d / 2) * mpmath.gamma(a) * mpmath.gamma(b))
                * mpmath.quad(f, [0, mpmath.mpf(1) / 2, 1]))


def rel_close(exact, num, tol=1e-9):
    e = sp.N(exact, 40)
    return abs((e - sp.Float(mpmath.nstr(num, 40), 40)) / e) < tol


def reduce_IC():
    """I_C = int [l^2 - (k.l)^2/k^2]/(k^2 l^2) as sum of c q^(2n) G(a, b), with k.l = (q^2 - k^2 - l^2)/2.
    Returns the coefficient C(d) of q^(d-2) and the list of terms."""
    K2, L2, Q2 = sp.symbols("K2 L2 Q2", positive=True)
    kl = (Q2 - K2 - L2) / 2
    integrand = sp.expand((L2 - kl**2 / K2) / (K2 * L2))
    total = 0
    terms = []
    for term in sp.Add.make_args(integrand):
        powers = term.as_powers_dict()
        ek = powers.get(K2, 0)
        el = powers.get(L2, 0)
        eq = powers.get(Q2, 0)
        c = sp.simplify(term / (K2**ek * L2**el * Q2**eq))
        g = G(-ek, -el)
        # Q2^eq * (q^2)^(d/2 + ek + el) G -> coefficient of q^(d-2) needs 2 eq + d + 2 ek + 2 el = d - 2
        if g != 0:
            assert 2 * eq + 2 * ek + 2 * el == -2, term
        total += c * g
        terms.append((str(c), int(-ek), int(-el), int(eq), str(g != 0)))
    return sp.simplify(total), terms


def coordinate_route_d3():
    """d = 3, r != 0: W^{ij} d^i d^j (1/r) with W = delta^{ij}/r + r^i r^j/r^3 is 2/r^4; the d = 3 transform of r^-4,
    int d^3r e^{-iq.r} r^-a = pi^(3/2) 2^(3-a) Gamma((3-a)/2)/Gamma(a/2) q^(a-3) at a = 4, is -pi^2 q. So
    alpha W d d [alpha/r] -> 2 alpha^2 (-pi^2 q) = -2 pi^2 alpha^2 q."""
    x, y, z = sp.symbols("x y z", real=True)
    X = [x, y, z]
    r = sp.sqrt(x**2 + y**2 + z**2)
    W = [[sp.KroneckerDelta(i, j) / r + X[i] * X[j] / r**3 for j in range(3)] for i in range(3)]
    s = sum(W[i][j] * sp.diff(1 / r, X[i], X[j]) for i in range(3) for j in range(3))
    two_over_r4 = sp.simplify(s - 2 / r**4) == 0
    a = 4
    ft = sp.pi ** sp.Rational(3, 2) * sp.Integer(2) ** (3 - a) * sp.gamma(sp.Rational(3 - a, 2)) / sp.gamma(sp.Rational(a, 2))
    return two_over_r4, sp.simplify(2 * ft)   # coefficient of alpha^2 q


def check_EL2C_commutator(n=3):
    """[-(alpha/2) W^{ij} p2^j, i d_1^i K] g = (alpha/2) W^{ij} (d^i d^j K) g for K = K(r1 - r2), pointwise. K and the
    symmetric W^{ij} are concrete smooth functions of r = r1 - r2 with free coefficients (SymPy keeps derivatives of an
    undefined K(r1 - r2) as Subs objects that simplify does not cancel); g(r1, r2) is generic."""
    xs, ys = d4.coords(n)
    rel = [xs[m] - ys[m] for m in range(n)]
    c = sp.symbols(f"c0:{n + 2}", real=True)
    rr = sum(v**2 for v in rel)
    g = sp.Function("g")(*xs, *ys)
    K = (c[0] + sum(c[m + 1] * rel[m] for m in range(n)) + c[n + 1] * rr) * sp.exp(-rr)
    W = [[(rel[i] * rel[j] + sp.KroneckerDelta(i, j) * (1 + c[0] * rr)) * sp.exp(-rr / 2) for j in range(n)]
         for i in range(n)]
    Xi = [sp.I * sp.diff(K, xs[i]) for i in range(n)]       # [K, p1^i] = i d_1^i K

    def dj(u, i):  # -(alpha/2) W^{ij} p2^j u
        return -ALPHA / 2 * sum(W[i][j] * d4.p_op(ys, j)(u) for j in range(n))
    lhs = sum(dj(Xi[i] * g, i) - Xi[i] * dj(g, i) for i in range(n))
    # d^i d^j K with d = d/dr: d_1 = d, d_2 = -d, so d_2^j d_1^i K = -d^i d^j K
    rhs = ALPHA / 2 * sum(W[i][j] * sp.diff(K, xs[i], xs[j]) for i in range(n) for j in range(n)) * g
    return sp.expand(sp.powsimp(sp.expand(lhs - rhs))) == 0


def check_TTK(n):
    """[T,[T,K]] = [H0 - E0, [T, K]] - sum_a grad_a K . grad_a V pointwise, T = (p1^2 + p2^2)/2, H0 = T + V, K, V
    multiplicative (generic functions of r1, r2)."""
    xs, ys = d4.coords(n)
    E0 = sp.Symbol("E0")
    K = sp.Function("K")(*xs, *ys)
    V = sp.Function("V")(*xs, *ys)
    g = sp.Function("g")(*xs, *ys)
    lap = lambda u: sum(sp.diff(u, v, 2) for v in (*xs, *ys))  # noqa: E731
    T = lambda u: -lap(u) / 2  # noqa: E731
    H0mE = lambda u: T(u) + V * u - E0 * u  # noqa: E731
    TK = lambda u: T(K * u) - K * T(u)  # noqa: E731
    lhs = T(TK(g)) - TK(T(g))
    first = H0mE(TK(g)) - TK(H0mE(g))
    grads = sum(sp.diff(K, v) * sp.diff(V, v) for v in (*xs, *ys))
    return sp.simplify(sp.expand(lhs - first + grads * g)) == 0


def check_gradK_gradV(sign_FF=-2):
    """-sum_a grad_a K . grad_a V = (N_1.F - N_2.F) - 2 F.F for K = alpha/r, V = -Z alpha/r1 - Z alpha/r2 + alpha/r,
    d = 3, explicit derivatives, compared at random points; N_1.F + (1<->2) = N_1.F - N_2.F (under 1<->2, F -> -F)."""
    r1 = sp.symbols("a1:4", real=True)
    r2 = sp.symbols("b1:4", real=True)
    rr = [r1[m] - r2[m] for m in range(3)]
    n = lambda v: sp.sqrt(sum(c**2 for c in v))  # noqa: E731
    K = ALPHA / n(rr)
    V = -Z * ALPHA / n(r1) - Z * ALPHA / n(r2) + ALPHA / n(rr)
    s = sum(sp.diff(K, v) * sp.diff(V, v) for v in (*r1, *r2))
    F = [ALPHA * c / n(rr) ** 3 for c in rr]
    N1 = [Z * ALPHA * c / n(r1) ** 3 for c in r1]
    N2 = [Z * ALPHA * c / n(r2) ** 3 for c in r2]
    dot = lambda u, v: sum(a * b for a, b in zip(u, v))  # noqa: E731
    target = dot(N1, F) - dot(N2, F) + sign_FF * dot(F, F)     # sign_FF = +2 is a negative control
    # exact at five random rational points (the difference is an algebraic function; a nonzero one would not vanish
    # at all five), evaluated to 50 digits
    import random
    rnd = random.Random(14)
    ok = True
    for _ in range(5):
        pt = {v: sp.Rational(rnd.randint(-9, 9), rnd.randint(1, 5)) for v in (*r1, *r2)}
        pt[Z], pt[ALPHA] = sp.Rational(rnd.randint(1, 9), 2), sp.Rational(1, rnd.randint(2, 9))
        val = sp.N((-s - target).subs(pt), 50)
        ok = ok and abs(val) < sp.Float("1e-40")
    return ok


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    checks = {}
    res = {"stage": "D4 part 1b", "units": "m = 1; alpha/pi, alpha^2 or alpha^3 times operators as in PYP21r; F = "
           "[alpha r/r^3]_eps, N_a = [Z alpha r_a/r_a^3]_eps; electron-electron operators as momentum-space kernels; "
           "(4 pi)^eps Gamma(1 + eps) pulled out per loop; lnLambda_eps = 1/eps + 2 ln(alpha^-2) - 2 ln(2 lambda); "
           "lnq = ln|q|"}
    out("W5 stage D4 part 1b: E_L2^C, the identity for [(P1 - P2).q]^2/q^2, and H_L2")
    p1 = json.loads((HERE / "d4_low_energy.json").read_text())
    assert p1["all_checks_pass"]
    _, cL2 = d4.prefactors()
    checks["E_L2 prefactor (2 alpha/pi) I_eps (stage D4 part 1)"] = cL2 == 2

    # 1. E_L2^C
    checks["E_L2^C commutator: (alpha/2) W^{ij} d^i d^j K (d=3, pointwise)"] = check_EL2C_commutator(3)
    checks["G(1,1) equals D6 part 4's bubble (symbolic d)"] = sp.simplify(sp.gammasimp(G(1, 1) - d64.bubble(D))) == 0
    with mpmath.workdps(40):
        checks["G(2,1) by numerical Feynman-parameter integration at d = 9/2"] = rel_close(
            G(2, 1, sp.Rational(9, 2)), G_numeric(2, 1, mpmath.mpf(9) / 2))
        checks["G(1,1) by numerical Feynman-parameter integration at d = 27/10"] = rel_close(
            G(1, 1, sp.Rational(27, 10)), G_numeric(1, 1, mpmath.mpf(27) / 10))
    C_d, terms = reduce_IC()
    out(f"  I_C = C(d) q^(d-2), C(d) = {C_d}")
    out(f"  terms (c, a, b, power of q^2, nonzero): {terms}")
    C3 = sp.simplify(C_d.subs(D, 3))          # finite at d = 3: sin(3 pi/2) = -1, Gamma(1) = 1
    checks["I_C at d = 3 is q/16"] = sp.simplify(C3 - sp.Rational(1, 16)) == 0
    two_r4, coord = coordinate_route_d3()
    checks["coordinate route d=3: W d d (1/r) = 2/r^4 for r != 0"] = two_r4
    checks["coordinate route d=3: alpha W d d [alpha/r] -> -2 pi^2 alpha^2 q, equal to -32 pi^2 alpha^2 I_C(d=3)"] = (
        sp.simplify(coord - (-32 * sp.pi**2 * C3)) == 0)
    # E_L2^C = (2 alpha/pi) I_eps (-32 pi^2 alpha^2) C(d) q^(1 - 2 eps) / [(4 pi)^eps Gamma(1 + eps)]
    pref = sp.Integer(cL2) / sp.pi * (-32 * sp.pi**2)        # x alpha^3 I_eps C q
    c_eps = (C_d.subs(D, 3 - 2 * EPS) / ((4 * sp.pi) ** EPS * sp.gamma(1 + EPS))) * sp.exp(-2 * EPS * LNQ)
    # I_eps has a simple pole, so c(eps) I_eps through eps^0 needs c through eps^1 only (the rule checked in stage D4
    # part 1); truncating c first is exact here and much faster than expanding the whole product
    c_eps = trunc1(c_eps)
    out(f"  C(3 - 2 eps) q^(-2 eps)/((4 pi)^eps Gamma(1 + eps)) = {c_eps} + O(eps^2)")
    rC, pC = d4.expand_with_I(c_eps)
    EC_fin = sp.expand(sp.simplify(pref * rC) / sp.pi)       # coefficient of pi alpha^3 q
    EC_log = sp.expand(sp.simplify(pref * pC) / sp.pi)
    EC_fin = sp.expand(sp.expand_log(EC_fin, force=True))
    out(f"  E_L2^C = pi alpha^3 ({EC_fin} + ({EC_log}) lnL) q")
    res["E_L2_C"] = {"operator": "pi alpha^3 q", "finite": str(EC_fin), "lnLambda_eps": str(EC_log),
                     "C(d)": str(C_d), "from": "(2 alpha/pi) I_eps <alpha W^{ij} d^i d^j [alpha/r]_eps>"}

    # 2. the identity
    T_diff = sp.expand(d4.dot(d4.p1f, d4.p1f) / 2 + d4.dot(d4.p2f, d4.p2f) / 2
                       - d4.dot(d4.p1i, d4.p1i) / 2 - d4.dot(d4.p2i, d4.p2i) / 2)
    checks["T' - T = (P1 - P2).q on a kernel"] = sp.expand(T_diff - (d4.P1q - d4.P2q)) == 0
    checks["[T,[T,K]] = [H0-E0,[T,K]] - sum grad K.grad V (d=2, pointwise)"] = check_TTK(2)
    checks["[T,[T,K]] = [H0-E0,[T,K]] - sum grad K.grad V (d=3, pointwise)"] = check_TTK(3)
    checks["-sum grad_a K.grad_a V = {N1.F + (1<->2)} - 2 F.F (d=3, explicit)"] = check_gradK_gradV()
    checks["negative control: with + 2 F.F it fails"] = not check_gradK_gradV(sign_FF=2)
    d6e = json.loads((HERE / "d6_e5_e6.json").read_text())
    g = sp.sympify(d6e["F.F_momentum_space"]["g(eps)"], locals={"epsilon": EPS})
    checks["F.F statement of stage D6 part 4 read"] = d6e["F.F_momentum_space"]["statement"].startswith(
        "F.F -> -pi^2 alpha^2 g(eps) q^(1 - 2 eps)")
    # alpha [(P1-P2).q]^2/q^2 = (1/(4 pi)) {N1.F + (1<->2)} + (-2 F.F)/(4 pi), -2 F.F = 2 pi^2 alpha^2 g q^(1-2eps)
    id_q = sp.simplify(2 * sp.pi**2 / (4 * sp.pi))          # x alpha^2 g q^(1 - 2 eps): pi/2
    g_ser = sp.expand(sp.series(g * sp.exp(-2 * EPS * LNQ), EPS, 0, 2).removeO())
    out(f"  identity: alpha [(P1-P2).q]^2/q^2 = (1/(4 pi)) {{N1.F + (1<->2)}} + ({id_q}) alpha^2 g(eps) q^(1-2eps),"
        f" g q^(-2 eps) = {g_ser}")
    res["identity_2ph"] = {"NF_coefficient": "1/(4*pi)", "q_coefficient_alpha2": str(id_q),
                           "q_factor_through_eps1": str(g_ser),
                           "statement": "alpha [(P1 - P2).q]^2/q^2 = (1/(4 pi)) {N_1.F + (1<->2)} + "
                                        "(pi alpha^2/2) g(eps) q^(1 - 2 eps), expectation values"}

    # 3. H_L2
    A = p1["E_L2_A"]
    cA = sp.sympify(A["finite"]) + LNL * sp.sympify(A["lnLambda_eps"])   # (alpha/pi) x <[V,[p^2,h]] - 8pi... + 4pi...>
    # [V,[p1^2,h]] = -2 N1.N1 + 2 N1.F
    H = {"(alpha/pi) N1.N1": -2 * cA, "(alpha/pi) N1.F": 2 * cA,
         "(alpha/pi) Z alpha delta(r1)(E0 - V)": -8 * sp.pi * cA,
         "(alpha/pi) p2 Z alpha delta(r1) p2": 4 * sp.pi * cA}
    # E_L2^B: our kernel (alpha^2 I_eps units) = 8 [(P1-P2).q]^2/q^2 + R
    Bk = sp.sympify(p1["E_L2_B"]["kernel_over_alpha2_I_eps"],
                    locals={k: v for k, v in zip(["P1P1", "P2P2", "P1P2", "P1q", "P2q", "qq"],
                                                 [d4.P1P1, d4.P2P2, d4.P1P2, d4.P1q, d4.P2q, d4.qq])})
    Y = (d4.P1q - d4.P2q) ** 2 / d4.qq
    Rk = sp.expand(Bk - 8 * Y)
    checks["E_L2^B kernel minus 8 [(P1-P2).q]^2/q^2 has no [(P1-P2).q]^2 left (P1q^2 terms gone)"] = (
        sp.expand(Rk * d4.qq).coeff(d4.P1q, 2) == 0)
    rI, pI = d4.expand_with_I(sp.Integer(1))
    H["alpha^2 momentum kernel R (finite)"] = sp.expand(Rk * rI)
    H["alpha^2 momentum kernel R (lnL)"] = sp.expand(Rk * pI)
    # 8 alpha^2 I_eps Y = 8 alpha I_eps { (1/(4 pi)) {N1.F + (1<->2)} + (pi/2) alpha^2 g q^(1-2eps) }
    #   -> (alpha/pi) 2 I_eps {N1.F + ...} + 4 pi alpha^3 I_eps g q^(-2 eps) q
    H["(alpha/pi) N1.F"] = sp.expand(H["(alpha/pi) N1.F"] + 2 * (rI + pI * LNL))
    rY, pY = d4.expand_with_I(trunc1(g * sp.exp(-2 * EPS * LNQ)))
    qY_fin = sp.expand(sp.expand_log(sp.simplify(8 * id_q * rY) / sp.pi, force=True))    # x pi alpha^3 q
    qY_log = sp.expand(sp.simplify(8 * id_q * pY) / sp.pi)
    q_fin = sp.expand(qY_fin + EC_fin)
    q_log = sp.expand(qY_log + EC_log)
    out(f"  q term: from E_L2^B via the identity pi alpha^3 ({qY_fin} + ({qY_log}) lnL) q;"
        f" with E_L2^C: pi alpha^3 ({q_fin} + ({q_log}) lnL) q")
    checks["H_L2's q term has no lnLambda_eps, no ln q and no ln 2"] = (
        q_log == 0 and not q_fin.has(LNQ) and not q_fin.has(sp.log(2)))
    out("  H_L2 = (1<->2)-symmetric sum of:")
    res["H_L2"] = {}
    for k, v in H.items():
        v = sp.expand(v)
        if k.startswith("alpha^2 momentum"):
            res["H_L2"][k] = str(v)
            out(f"    {k}: {v}")
        else:
            fin, lg = sp.expand(v.coeff(LNL, 0)), sp.expand(v.coeff(LNL, 1))
            res["H_L2"][k] = {"finite": str(fin), "lnLambda_eps": str(lg)}
            out(f"    {k}: {fin} + ({lg}) lnL")
    res["H_L2"]["pi alpha^3 q"] = {"finite": str(q_fin), "lnLambda_eps": str(q_log)}
    out(f"    pi alpha^3 q: {q_fin} + ({q_log}) lnL")
    res["H_L2"]["note"] = ("electron-nucleus terms carry + (1<->2); the momentum kernel and the q term are the whole "
                           "electron-electron part")

    res["checks"] = {k: bool(v) for k, v in checks.items()}
    res["all_checks_pass"] = all(res["checks"].values())
    res["inputs"] = ["d4_low_energy.json (E_L2^A, E_L2^B; stage D4 part 1, 58d4c60)",
                     "d6_e5_e6.json (F.F, g(eps); stage D6 part 4) and d6_e5_e6.bubble",
                     "d3_second_order.json (I_eps_closed, via d4_low_energy.expand_with_I)"]
    out("")
    for k, v in res["checks"].items():
        out(f"  check {k}: {v}")
    out(f"all checks pass: {res['all_checks_pass']}")
    out(f"time {time.time() - t0:.1f} s")
    (HERE / "d4_l2c.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d4_l2c_output.txt").write_text("\n".join(lines) + "\n")
    assert res["all_checks_pass"]


if __name__ == "__main__":
    main()
