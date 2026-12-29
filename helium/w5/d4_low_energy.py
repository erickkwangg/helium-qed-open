#!/usr/bin/env python3
"""W5 stage D4, part 1: E_L1^Lambda and two of the three pieces of E_L2^Lambda (A and B) of E_SE's low-energy part.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D4; section 23 records this part). Pushed
before any comparison with a printed expression. Not derived here: E_L2^C (it needs a d-dimensional convolution),
the expectation-value identity that turns E_L2's [(P1 - P2).q]^2/q^2 term into coordinate space, the assembled H_L2,
and E_L3 (the retardation part).

    python helium/w5/d4_low_energy.py     # writes d4_low_energy.json and d4_low_energy_output.txt (seconds)

What these pieces are (PYP21r = arXiv:2012.00503v2, section sec:hamma7; m = 1, e^2 = 4 pi alpha). The k > Lambda
tail of the one-loop dipole self-energy, perturbed to relative order alpha^2:
  E_L1: e^2 int_Lambda d^dk/((2 pi)^d 2k) delta_perp^{ij}(k) delta<p_1^i (E0 - H0 - k)^{-1} p_1^j> + (1<->2), the
        perturbation by the Breit Hamiltonian H^(4) of the wave function, E0 and H0;
  E_L2: the same with one current p_a replaced by its correction delta j_a = i[H^(4), r_a] (twice: either vertex).
Inputs, not derived here:
  * H^(4) in d = 3 - 2 eps dimensions (PYP21r eq:hbreit, lines 205-227). Its pieces are checked below against our
    earlier stages: the Darwin coefficient 1/8 (stage D2 part 1, from the Dirac spinors) gives its two delta terms;
    the Fermi contact term -(pi alpha/d) sigma1^{ij} sigma2^{ij} delta^d(r) and the orbit-orbit kernel
    -(4 pi alpha/q^2)(P1.P2 - (P1.q)(P2.q)/q^2) were reproduced by the one-photon exchange code of stage D6
    (d6_e1_e16.json and d6_e5_e6.json record those checks; read here as flags).
  * I_eps = pi^2 (d-1)/d int_Lambda^oo d^dk/((2 pi)^d k^3) in closed form, with (4 pi)^eps Gamma(1 + eps) pulled out
    per loop: stage D3 part 1 (d3_second_order.json).
  * The definition ln Lambda_eps = 1/eps + 2 ln(alpha^-2) - 2 ln(2 lambda), Lambda = alpha^2 lambda (PYP21r line 432):
    a convention for writing results, not a result. With it I_eps = 5/18 + (1/6) ln Lambda_eps + O(eps) (checked).

How (exact, SymPy):
  1. The resolvent at large k: 1/(E0 - H0 - k) = -1/k + (H0 - E0)/k^2 - ... (a series in code, H0 - E0 -> x). The
     1/k term is of order alpha^6 m and is not part of these alpha^7 m pieces (PYP21r's statement, not re-derived).
  2. The average of delta_perp^{ij}(k) over the directions of k is (d-1)/d delta^{ij} (explicit integration on the
     sphere in d = 3 and d = 4, and the trace argument in symbolic d).
  3. <A (H0 - E0) A> = (1/2)<[A, [H0 - E0, A]]> for Hermitian A on an eigenstate (checked on a matrix example). So
     E_L1 = (alpha/pi) I_eps sum_a <[p_a^i, [H^(4), p_a^i]]>, after dropping the wave-function term
     <[p,[V,p]] G' H^(4)>, which is part of the second-order term 2<H^(4) G' H^(5)> (stage D3); E0's perturbation
     drops out of the double commutator. And E_L2 = (2 alpha/pi) I_eps sum_a <[delta j_a^i, [V, p_a^i]]>. The
     prefactors are computed in code from e^2 int d^dk/((2 pi)^d 2k) k^-2 (d-1)/d.
  4. delta j_a = i[H^(4), r_a]: checked pointwise on test functions for the p^4 term (-(1/2) p^i p^2) and by the
     canonical commutator for the orbit-orbit term (-(alpha/2) W^{ij} p_2^j, W = [delta^{ij}/r + r^i r^j/r^3]_eps).
     Spin-dependent parts of H^(4) linear in one sigma drop out of the centroid (Tr sigma^{ij} = 0).
  5. Electron-electron operators in momentum space: an operator K is its kernel <p1' p2'|K|p1 p2> with q = p1' - p1
     = p2 - p2', P_a = (p_a + p_a')/2. A function A(p_a) multiplies from the left with p_a' and from the right with
     p_a, so [A, K] -> (A(p_a') - A(p_a)) K. Vectors are combinations of P1, P2, q with a symbolic Gram matrix, so
     the algebra holds in every d. The spin average sigma1^{ab} sigma2^{cd} -> sigma1.sigma2 (delta^ac delta^bd -
     delta^ad delta^bc)/(d(d-1)) (as in stage D6; sigma1.sigma2 = sigma1^{ij} sigma2^{ij}, = 2 on a triplet at d = 3)
     removes the traceless spin-spin tensor term exactly in d.
  6. Electron-nucleus operators in coordinate space: [p^i, [f, p^i]] = nabla^2 f, checked pointwise on test
     functions. The two rewritings to the printed operator basis are expectation-value identities on eigenstates of
     H0 = p1^2/2 + p2^2/2 + V:
       (a) nabla_1^2 f = -4 (E0 - V - p2^2/2) f + 2 p1 f p1 (PYP21r eq. 14's form): the operator identity
           [p^i,[f,p^i]] = 2 p^i f p^i - p^2 f - f p^2 is checked pointwise, then p1^2 = 2(H0 - E0) + 2(E0 - V) - p2^2;
       (b) for E_L2^A, with h = h(r1): [p^i p^2, [h, p^i]] = [V, [p1^2, h]] + 2 (nabla^2 h)(E0 - V) - p2 (nabla^2 h) p2
           + 2i[(H0 - E0) W - W^dagger (H0 - E0)], W = p1^i (d_1^i h), checked pointwise on test functions of
           (r1, r2) with generic h and V in d = 2 and d = 3; the last term has zero expectation value on eigenstates.
     With nabla^2 [Z alpha/r1]_eps = -4 pi Z alpha delta^d(r1) (Gauss' law in d dimensions, checked in stage D6 part 4).
  7. Expansion: a d-dependent operator coefficient c(eps) times I_eps gives c(0) (5/18 + (1/6) ln Lambda_eps) +
     c'(0)/6 + O(eps); computed from the closed form of I_eps, and checked against that rule.
Checks without the printed answer are listed in the output; the alpha^5 check: the same steps with the unperturbed
matrix element give E_L0^Lambda = (alpha/pi) I_eps sum_a nabla_a^2 V, the input of stage D2 part 1.
"""

import json
import pathlib
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
EPS = sp.Symbol("epsilon")
D = sp.Symbol("d")
ALPHA, LAM, Z = sp.symbols("alpha lambda Z", positive=True)
LNL = sp.Symbol("lnLambda_eps")   # ln Lambda_eps = 1/eps + 2 ln(alpha^-2) - 2 ln(2 lambda)


# ---------------------------------------------------------------------------------------------------------------
# 1-3. the k integral, the resolvent and the angular average
# ---------------------------------------------------------------------------------------------------------------

def resolvent_series():
    """Coefficients of 1/(E0 - H0 - k) in 1/k, with x = H0 - E0 commuting: -1/k + x/k^2 - x^2/k^3 + x^3/k^4."""
    x, k = sp.symbols("x k", positive=True)
    ser = sp.series(1 / (-x - k), x, 0, 4).removeO()
    return [sp.simplify(ser.coeff(x, n) * k ** (n + 1)) for n in range(4)]


def angular_average_d3():
    """(1/Omega_3) int dOmega (delta^{ij} - khat^i khat^j) for (i, j) = (1, 1), (1, 2): (2/3, 0)."""
    th, ph = sp.symbols("theta phi", real=True)
    kh = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    w = sp.sin(th)
    avg = lambda f: sp.integrate(sp.integrate(f * w, (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)) / (4 * sp.pi)  # noqa: E731
    return sp.simplify(avg(1 - kh[0] ** 2)), sp.simplify(avg(-kh[0] * kh[1]))


def angular_average_d4():
    """The same on S^3 (hyperspherical angles): (1/Omega_4) int (1 - khat_1^2) = 3/4."""
    a, b, c = sp.symbols("a b c", real=True)
    k1 = sp.cos(a)                                     # first component
    w = sp.sin(a) ** 2 * sp.sin(b)
    num = sp.integrate(sp.integrate(sp.integrate((1 - k1**2) * w, (c, 0, 2 * sp.pi)), (b, 0, sp.pi)), (a, 0, sp.pi))
    den = sp.integrate(sp.integrate(sp.integrate(w, (c, 0, 2 * sp.pi)), (b, 0, sp.pi)), (a, 0, sp.pi))
    return sp.simplify(num / den)


def double_commutator_matrix_check():
    """<A (H - E) A> = (1/2)<[A, [H - E, A]]> on an eigenvector, for a symmetric 4 x 4 example (exact; H diagonal
    in its eigenbasis, A a generic symmetric matrix)."""
    H = sp.diag(1, 3, 4, 7)
    A = sp.Matrix([[1, 2, 0, 1], [2, 0, 1, 0], [0, 1, 3, 1], [1, 0, 1, 2]])
    ok = True
    for n in range(4):
        v = sp.zeros(4, 1)
        v[n] = 1
        HE = H - H[n, n] * sp.eye(4)
        lhs = (v.T * A * HE * A * v)[0]
        rhs = (v.T * (A * (HE * A - A * HE) - (HE * A - A * HE) * A) * v)[0] / 2
        ok = ok and sp.simplify(lhs - rhs) == 0
    return ok


def prefactors():
    """J = e^2 int d^dk/((2 pi)^d 2k) k^-2 (d-1)/d, in units of (alpha/pi) I_eps, I_eps = pi^2 (d-1)/d int d^dk/((2pi)^d k^3).

    E_L1 = J (1/2) sum_a <[p_a, [H^(4), p_a]]> (step 3's 1/2); E_L2 = 2 J Re<dj (H0 - E0) p> = 2 J (1/2) <[dj, [V, p]]>
    (2: either vertex carries dj). Returns the coefficients of (alpha/pi) I_eps: (J/2, J)."""
    e2 = 4 * sp.pi * ALPHA
    J = sp.simplify((e2 / 2) / sp.pi**2 / (ALPHA / sp.pi))   # (e^2/2) int d^dk/((2pi)^d k^3)(d-1)/d = (e^2/(2 pi^2)) I_eps
    return sp.simplify(J / 2), sp.simplify(2 * J / 2)


def I_eps_closed():
    d3 = json.loads((HERE / "d3_second_order.json").read_text())
    Lam = sp.Symbol("Lambda", positive=True)
    expr = sp.sympify(d3["D_coefficients"]["I_eps_closed"], locals={"Lambda": Lam, "d": D})
    return expr, Lam


def expand_with_I(c_of_eps):
    """c(eps) I_eps through eps^0, written with ln Lambda_eps (PYP21r line 432); exact from I_eps's closed form."""
    expr, Lam = I_eps_closed()
    I_eps = expr.subs(D, 3 - 2 * EPS) / ((4 * sp.pi) ** EPS * sp.gamma(1 + EPS))
    prod = (I_eps * c_of_eps).subs(Lam, ALPHA**2 * LAM)
    ser = sp.expand(sp.series(prod, EPS, 0, 1).removeO())
    ser = sp.expand(sp.expand_log(ser, force=True))
    pole = sp.simplify(ser.coeff(EPS, -1))
    finite = sp.expand(sp.simplify(ser - pole / EPS))
    # write 1/eps = lnL - 2 ln(alpha^-2) + 2 ln(2 lambda): pole/eps + finite = pole*lnL + (finite + pole*(...))
    rest = sp.expand(sp.expand_log(finite + pole * (-2 * sp.log(ALPHA**-2) + 2 * sp.log(2 * LAM)), force=True))
    return sp.simplify(rest), pole    # c(eps) I_eps = rest + pole * lnLambda_eps + O(eps)


def rule_check():
    """c(eps) I_eps = c(0) (5/18 + lnL/6) + c'(0)/6 for c = a + b eps."""
    a, b = sp.symbols("a b")
    rest, pole = expand_with_I(a + b * EPS)
    return sp.simplify(rest - (a * sp.Rational(5, 18) + b / 6)) == 0 and sp.simplify(pole - a / 6) == 0


# ---------------------------------------------------------------------------------------------------------------
# 4, 6. coordinate-space operator identities on test functions
# ---------------------------------------------------------------------------------------------------------------

def coords(n):
    return sp.symbols(f"x1:{n + 1}", real=True), sp.symbols(f"y1:{n + 1}", real=True)


def p_op(xs, i):
    return lambda g: -sp.I * sp.diff(g, xs[i])


def check_double_commutator_is_laplacian(n=3):
    """[p^i, [f, p^i]] g = (nabla^2 f) g, summed over i, pointwise, generic f and g in n dimensions."""
    xs, _ = coords(n)
    f = sp.Function("f")(*xs)
    g = sp.Function("g")(*xs)
    tot = 0
    for i in range(n):
        p = p_op(xs, i)
        inner = lambda h, i=i: f * p_op(xs, i)(h) - p_op(xs, i)(f * h)  # noqa: E731  [f, p^i] h
        tot += p(inner(g)) - inner(p(g))
    lap = sum(sp.diff(f, xs[i], 2) for i in range(n))
    return sp.simplify(sp.expand(tot - lap * g)) == 0


def check_identity_14(n=3):
    """[p^i,[f,p^i]] = 2 p^i f p^i - p^2 f - f p^2, pointwise (the operator form behind PYP21r eq. 14)."""
    xs, _ = coords(n)
    f = sp.Function("f")(*xs)
    g = sp.Function("g")(*xs)
    lap = lambda h: sum(sp.diff(h, xs[i], 2) for i in range(n))  # noqa: E731
    p2 = lambda h: -lap(h)  # noqa: E731
    pfp = sum(p_op(xs, i)(f * p_op(xs, i)(g)) for i in range(n))
    rhs = 2 * pfp - p2(f * g) - f * p2(g)
    return sp.simplify(sp.expand(lap(f) * g - rhs)) == 0


def check_current_p4(n=3):
    """i[-p^4/8, x^k] g = -(1/2) p^k p^2 g, pointwise."""
    xs, _ = coords(n)
    g = sp.Function("g")(*xs)
    lap = lambda h: sum(sp.diff(h, xs[i], 2) for i in range(n))  # noqa: E731
    p4 = lambda h: lap(lap(h))  # noqa: E731  p^4 = (nabla^2)^2
    ok = True
    for k in range(n):
        lhs = sp.I * (-(p4(xs[k] * g)) / 8 + xs[k] * p4(g) / 8)
        rhs = -sp.Rational(1, 2) * p_op(xs, k)(-lap(g))
        ok = ok and sp.simplify(sp.expand(lhs - rhs)) == 0
    return ok


def check_current_orbit_orbit(n=3):
    """i[-(alpha/2) p1^i W^{ij}(r1 - r2) p2^j, x1^k] g = -(alpha/2) W^{kj} p2^j g, pointwise, generic W^{ij}."""
    xs, ys = coords(n)
    g = sp.Function("g")(*xs, *ys)
    W = [[sp.Function(f"W{i}{j}")(*[xs[m] - ys[m] for m in range(n)]) for j in range(n)] for i in range(n)]

    def op(h):  # -(alpha/2) p1^i W^{ij} p2^j h
        return -ALPHA / 2 * sum(p_op(xs, i)(W[i][j] * p_op(ys, j)(h)) for i in range(n) for j in range(n))
    ok = True
    for k in range(n):
        lhs = sp.I * (op(xs[k] * g) - xs[k] * op(g))
        rhs = -ALPHA / 2 * sum(W[k][j] * p_op(ys, j)(g) for j in range(n))
        ok = ok and sp.simplify(sp.expand(lhs - rhs)) == 0
    return ok


def check_identity_L2A(n, sign_p2=-1):
    """For h = h(r1), V = V(r1, r2), H0 = p1^2/2 + p2^2/2 + V, W = p1^i (d_1^i h), pointwise on generic g(r1, r2):
       [p^i p^2, [h, p^i]] - 2i[(H0 - E0) W - W^dagger (H0 - E0)] = [V, [p1^2, h]] + 2 (nabla_1^2 h)(E0 - V)
                                                                      - p2 (nabla_1^2 h) p2.  sign_p2 = +1 is a negative control (must fail)."""
    xs, ys = coords(n)
    E0 = sp.Symbol("E0")
    h = sp.Function("h")(*xs)
    V = sp.Function("V")(*xs, *ys)
    g = sp.Function("g")(*xs, *ys)
    lap1 = lambda u: sum(sp.diff(u, xs[i], 2) for i in range(n))  # noqa: E731
    lap2 = lambda u: sum(sp.diff(u, ys[i], 2) for i in range(n))  # noqa: E731
    p1sq = lambda u: -lap1(u)  # noqa: E731
    H0mE = lambda u: -lap1(u) / 2 - lap2(u) / 2 + V * u - E0 * u  # noqa: E731
    hi = [sp.diff(h, xs[i]) for i in range(n)]
    # [p^i p^2, [h, p^i]] g, with [h, p^i] = i h_i
    lhs = 0
    for i in range(n):
        A = lambda u, i=i: p_op(xs, i)(p1sq(u))  # noqa: E731
        lhs += A(sp.I * hi[i] * g) - sp.I * hi[i] * A(g)
    Wop = lambda u: sum(p_op(xs, i)(hi[i] * u) for i in range(n))  # noqa: E731  W = p^i h_i
    Wdag = lambda u: sum(hi[i] * p_op(xs, i)(u) for i in range(n))  # noqa: E731  W^dagger = h_i p^i
    extra = 2 * sp.I * (H0mE(Wop(g)) - Wdag(H0mE(g)))
    comm = lambda A, B, u: A(B(u)) - B(A(u))  # noqa: E731
    Vop = lambda u: V * u  # noqa: E731
    hop = lambda u: h * u  # noqa: E731
    rhs = (comm(Vop, lambda u: comm(p1sq, hop, u), g)
           + 2 * lap1(h) * (E0 - V) * g
           + sign_p2 * sum(p_op(ys, j)(lap1(h) * p_op(ys, j)(g)) for j in range(n)))
    return sp.simplify(sp.expand(lhs - extra - rhs)) == 0


def check_comm_V_p2_h(n=3):
    """[V, [p1^2, h]] = 2 grad_1 h . grad_1 V (multiplicative), pointwise."""
    xs, ys = coords(n)
    h = sp.Function("h")(*xs)
    V = sp.Function("V")(*xs, *ys)
    g = sp.Function("g")(*xs, *ys)
    lap1 = lambda u: sum(sp.diff(u, xs[i], 2) for i in range(n))  # noqa: E731
    inner = lambda u: -lap1(h * u) + h * lap1(u)  # noqa: E731  [p1^2, h] u
    lhs = V * inner(g) - inner(V * g)
    rhs = 2 * sum(sp.diff(h, xs[i]) * sp.diff(V, xs[i]) for i in range(n)) * g
    return sp.simplify(sp.expand(lhs - rhs)) == 0


# ---------------------------------------------------------------------------------------------------------------
# 5. electron-electron kernels in momentum space
# ---------------------------------------------------------------------------------------------------------------

P1P1, P2P2, P1P2, P1q, P2q, qq = sp.symbols("P1P1 P2P2 P1P2 P1q P2q qq")
GRAM = {("P1", "P1"): P1P1, ("P2", "P2"): P2P2, ("q", "q"): qq,
        ("P1", "P2"): P1P2, ("P1", "q"): P1q, ("P2", "q"): P2q}


def vec(**c):
    return {k: sp.sympify(v) for k, v in c.items()}


def add(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, 0) + c
    return out


def scal(s, v):
    return {k: s * c for k, c in v.items()}


def dot(u, v):
    tot = 0
    for a, ca in u.items():
        for b, cb in v.items():
            key = (a, b) if (a, b) in GRAM else (b, a)
            tot += ca * cb * GRAM[key]
    return sp.expand(tot)


P1, P2, Q = vec(P1=1), vec(P2=1), vec(q=1)
p1f, p1i = add(P1, scal(sp.Rational(1, 2), Q)), add(P1, scal(-sp.Rational(1, 2), Q))   # p1', p1
p2f, p2i = add(P2, scal(-sp.Rational(1, 2), Q)), add(P2, scal(sp.Rational(1, 2), Q))   # p2', p2
MOM = {1: (p1f, p1i), 2: (p2f, p2i)}


def dc_p_K_p(a):
    """Kernel factor of [p_a^i, [K, p_a^i]] relative to K: (p_a'^i - p_a^i)(p_a^i - p_a'^i)."""
    f, i = MOM[a]
    return dot(add(f, scal(-1, i)), add(i, scal(-1, f)))


def dc_A_K_p(a):
    """Kernel factor of [A^i(p_a), [K, p_a^i]] with A^i(p) = -(1/2) p^i p^2: (A^i(p') - A^i(p))(p^i - p'^i)."""
    f, i = MOM[a]
    Af = scal(-sp.Rational(1, 2) * dot(f, f), f)
    Ai = scal(-sp.Rational(1, 2) * dot(i, i), i)
    return dot(add(Af, scal(-1, Ai)), add(i, scal(-1, f)))


def breit_ee_kernels():
    """The centroid-relevant electron-electron kernels of H^(4) in momentum space, in units of alpha (m = 1).

    -pi alpha delta^d(r)                                    -> -pi
    -(alpha/2) p1^i [delta^{ij}/r + r^i r^j/r^3]_eps p2^j   -> -(4 pi/q^2) p1'^i delta_perp^{ij}(q) p2^j
    -(pi alpha/d) sigma1^{ij} sigma2^{ij} delta^d(r)       -> -(pi/d) s1s2
    (1/4) sigma1^{ik} sigma2^{jk} (d^i d^j - delta^{ij} nabla^2/d)[alpha/r]_eps
                                                            -> (pi/q^2) sigma1^{ik} sigma2^{jk} (-q^i q^j + delta^{ij} q^2/d),
       whose spin average is s1s2 T^{ii}/d (T the tensor), computed below.
    """
    s1s2 = sp.Symbol("s1s2")
    oo = -(4 * sp.pi / qq) * (dot(p1f, p2i) - dot(p1f, Q) * dot(p2i, Q) / qq)
    # tensor term: spin average sigma1^{ik} sigma2^{jk} T^{ij} -> s1s2 (delta^{ij} delta^{kk} - delta^{ik} delta^{jk})
    # T^{ij}/(d(d-1)) = s1s2 (d - 1) T^{ii}/(d (d-1)), with T^{ii} = -q^2 + d q^2/d
    T_trace = -qq + D * qq / D
    tensor_avg = sp.simplify((sp.pi / qq) * s1s2 * (D - 1) * T_trace / (D * (D - 1)))
    return {"darwin_ee": -sp.pi, "orbit_orbit": sp.simplify(oo), "fermi": -sp.pi / D * s1s2,
            "tensor_spin_average": tensor_avg}, s1s2


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    checks = {}
    res = {"stage": "D4 part 1", "units": "m = 1; alpha^2 or alpha/pi times operators as in PYP21r; electron-electron "
           "operators as momentum-space kernels (q = p1' - p1, P_a = (p_a + p_a')/2); (4 pi)^eps Gamma(1 + eps) "
           "pulled out per loop; lnLambda_eps = 1/eps + 2 ln(alpha^-2) - 2 ln(2 lambda)"}

    out("W5 stage D4 part 1: E_L1^Lambda and E_L2^A, E_L2^B (low-energy part of E_SE)")
    # 1-3
    rs = resolvent_series()
    checks["resolvent_series_-1/k_+x/k^2_-x^2/k^3_+x^3/k^4"] = rs == [-1, 1, -1, 1]
    a33 = angular_average_d3()
    checks["angular_average_delta_perp_d3_(2/3,0)"] = a33 == (sp.Rational(2, 3), 0)
    a4 = angular_average_d4()
    checks["angular_average_delta_perp_d4_3/4"] = a4 == sp.Rational(3, 4)
    checks["<A(H-E)A> = (1/2)<[A,[H-E,A]]> on eigenvectors"] = double_commutator_matrix_check()
    c_L1, c_L2 = prefactors()
    checks["prefactor_E_L1_is_alpha/pi_I_eps"] = c_L1 == 1
    checks["prefactor_E_L2_is_2alpha/pi_I_eps"] = c_L2 == 2
    out(f"  prefactors: E_L1 = ({c_L1}) (alpha/pi) I_eps sum_a <[p_a,[H4,p_a]]>;"
        f"  E_L2 = ({c_L2}) (alpha/pi) I_eps sum_a <[dj_a,[V,p_a]]>")
    checks["rule_c(eps)I_eps = c0(5/18 + lnL/6) + c1/6"] = rule_check()
    rest1, pole1 = expand_with_I(sp.Integer(1))
    checks["I_eps = 5/18 + lnL/6 + O(eps)"] = (sp.simplify(rest1 - sp.Rational(5, 18)) == 0
                                               and pole1 == sp.Rational(1, 6))

    # alpha^5 check: unperturbed, [p^i,[H0 - E0, p^i]] = [p^i,[V,p^i]] = nabla^2 V; E_L0 = (alpha/pi) I_eps nabla^2 V
    checks["alpha5: E_L0^Lambda = (alpha/pi) I_eps sum nabla_a^2 V (same steps, D2 part 1's input)"] = (
        c_L1 == 1 and check_double_commutator_is_laplacian(3))

    # 4, 6: identities
    checks["[p^i,[f,p^i]] = nabla^2 f (d=3, pointwise)"] = check_double_commutator_is_laplacian(3)
    checks["[p^i,[f,p^i]] = nabla^2 f (d=2, pointwise)"] = check_double_commutator_is_laplacian(2)
    checks["identity 14 operator form (d=3, pointwise)"] = check_identity_14(3)
    checks["delta j: i[-p^4/8, r^k] = -(1/2) p^k p^2 (d=3)"] = check_current_p4(3)
    checks["delta j: i[orbit-orbit, r1^k] = -(alpha/2) W^{kj} p2^j (d=3)"] = check_current_orbit_orbit(3)
    checks["E_L2^A eigenstate identity (d=2, pointwise)"] = check_identity_L2A(2)
    checks["E_L2^A eigenstate identity (d=3, pointwise)"] = check_identity_L2A(3)
    checks["negative control: E_L2^A identity with the p2 term's sign flipped fails (d=2)"] = (
        not check_identity_L2A(2, sign_p2=+1))
    checks["[V,[p1^2,h]] = 2 grad h . grad V (d=3)"] = check_comm_V_p2_h(3)

    # H^(4)'s delta terms from the Darwin coefficient of stage D2 part 1 (tree level, from the Dirac spinors)
    d2 = json.loads((HERE / "d2_h5_se.json").read_text())
    darwin = sp.Rational(d2["tree_Darwin"])
    # (1/8) nabla^2 V per electron: V_en = -[Z alpha/r_a] -> nabla^2 V_en = 4 pi Z alpha delta; V_ee: two electrons,
    # nabla_a^2 [alpha/r] = -4 pi alpha delta(r) each
    en_delta = darwin * 4 * sp.pi * Z          # coefficient of alpha delta^d(r_a)
    ee_delta = darwin * 2 * (-4 * sp.pi)       # coefficient of alpha delta^d(r)
    checks["H4 delta terms from D2's Darwin 1/8: pi Z alpha/2 and -pi alpha"] = (
        en_delta == sp.pi * Z / 2 and ee_delta == -sp.pi)
    d6c = json.loads((HERE / "d6_e1_e16.json").read_text())["checks"]
    d6e = json.loads((HERE / "d6_e5_e6.json").read_text())["checks"]
    checks["H4 orbit-orbit and Fermi terms reproduced by stage D6 (flags)"] = bool(
        d6c.get("breit_orbit_orbit_d3") and d6c.get("fermi_contact_d3")
        and all(d6e.get(f"fermi_contact_d{k}") for k in (3, 4, 5, 6)))

    # ---------------- E_L1 ----------------
    out("")
    out("E_L1^Lambda = (alpha/pi) I_eps sum_a <[p_a^i, [H^(4), p_a^i]]>  (centroid part)")
    kern, s1s2 = breit_ee_kernels()
    checks["spin-spin tensor term averages to zero in d"] = kern["tensor_spin_average"] == 0
    dc1, dc2 = dc_p_K_p(1), dc_p_K_p(2)
    checks["[p_a,[K,p_a]] -> -q^2 K for both electrons"] = (sp.expand(dc1 + qq) == 0 and sp.expand(dc2 + qq) == 0)
    # electron-electron: sum_a [p_a,[K,p_a]] with K = alpha * (kernels); times (alpha/pi) I_eps -> alpha^2 I_eps (...)/pi
    K_sum = kern["darwin_ee"] + kern["orbit_orbit"] + kern["fermi"]
    ee_L1 = sp.expand(sp.simplify((dc1 + dc2) * K_sum / sp.pi))      # coefficient of alpha^2 I_eps, d-dependent
    out(f"  electron-electron, alpha^2 I_eps x: {ee_L1}")
    # split into s1s2 part and the rest; expand each coefficient with I_eps
    ee_spin = sp.expand(ee_L1.coeff(s1s2))
    ee_nospin = sp.expand(ee_L1 - ee_spin * s1s2)
    # ee_spin = c(d) qq; ee_nospin is d-independent
    c_spin = sp.simplify(ee_spin / qq).subs(D, 3 - 2 * EPS)
    r_spin, p_spin = expand_with_I(c_spin)
    ee_nospin_over = sp.simplify(ee_nospin)
    checks["E_L1 ee spin-independent part has no d"] = not ee_nospin_over.has(D)
    # write the spin-independent part as N * [q^2 + 4 P1.P2 - 4 (P1.q)(P2.q)/q^2]
    basis_L1 = qq + 4 * P1P2 - 4 * P1q * P2q / qq
    N = sp.simplify(ee_nospin_over / basis_L1)
    checks["E_L1 ee spin-independent part is proportional to q^2 + 4P1.P2 - 4(P1.q)(P2.q)/q^2"] = N.is_number
    r_ns, p_ns = expand_with_I(N)
    out(f"  H_L1 (ee) = alpha^2 {{ s1s2 ({r_spin} + ({p_spin}) lnL) q^2"
        f" + ({r_ns} + ({p_ns}) lnL) [q^2 + 4 P1.P2 - 4 (P1.q)(P2.q)/q^2] }}")
    # electron-nucleus: (alpha/pi) I_eps (pi Z alpha/2) nabla_a^2 delta(r_a) = alpha^2 Z I_eps/2 nabla^2 delta
    c_en = en_delta / sp.pi / Z      # coefficient of alpha^2 Z I_eps nabla_a^2 delta^d(r_a)
    r_en, p_en = expand_with_I(c_en)
    out(f"  H_L1 (en) = alpha^2 ({r_en} + ({p_en}) lnL) Z [nabla_1^2 delta^d(r_1) + nabla_2^2 delta^d(r_2)]")
    # rewriting with identity (a): nabla^2 f = -4 (E0 - V - p2^2/2) f + 2 p f p
    r_en_a, p_en_a = sp.expand(-4 * r_en), sp.expand(-4 * p_en)
    r_en_b, p_en_b = sp.expand(2 * r_en), sp.expand(2 * p_en)
    out(f"  rewritten: alpha^2 {{ Z delta^d(r_1) ({r_en_a} + ({p_en_a}) lnL)(E0 - V - p2^2/2)"
        f" + ({r_en_b} + ({p_en_b}) lnL) p_1 Z delta^d(r_1) p_1 + (1<->2) }}")
    res["H_L1"] = {
        "en_nabla2delta": {"operator": "alpha^2 Z [nabla_1^2 delta^d(r_1) + nabla_2^2 delta^d(r_2)]",
                           "finite": str(r_en), "lnLambda_eps": str(p_en)},
        "en_rewritten": {"Zdelta(r1)(E0-V-p2^2/2)": {"finite": str(r_en_a), "lnLambda_eps": str(p_en_a)},
                         "p1 Zdelta(r1) p1": {"finite": str(r_en_b), "lnLambda_eps": str(p_en_b)},
                         "note": "plus (1<->2); alpha^2 times these"},
        "ee_sigma1.sigma2_q^2": {"finite": str(r_spin), "lnLambda_eps": str(p_spin)},
        "ee_[q^2+4P1.P2-4(P1.q)(P2.q)/q^2]": {"finite": str(r_ns), "lnLambda_eps": str(p_ns)},
        "ee_exact_in_d_over_alpha2_I_eps": str(ee_L1),
    }

    # ---------------- E_L2^A and E_L2^B ----------------
    out("")
    out("E_L2^Lambda = (2 alpha/pi) I_eps sum_a <[dj_a^i, [V, p_a^i]]>, dj_1 = -(1/2) p1^i p1^2 - (alpha/2) W^{ij} p2^j")
    # A: dj = -(1/2) p^i p^2 with the nuclear part of V, -[Z alpha/r1]: (2 alpha/pi) I_eps (-1/2)
    #    <[p^i p^2, [-h, p^i]]>, h = [Z alpha/r1] -> (alpha/pi) I_eps <[p^i p^2, [h, p^i]]>
    #    = (alpha/pi) I_eps <[V,[p1^2,h]] + 2 nabla^2 h (E0 - V) - p2 nabla^2 h p2>, nabla^2 h = -4 pi Z alpha delta
    cA = sp.Rational(c_L2) * sp.Rational(-1, 2) * (-1)      # coefficient of (alpha/pi) I_eps <[p^i p^2,[h,p^i]]>
    rA, pA = expand_with_I(cA)
    out(f"  E_L2^A = (alpha/pi)({rA} + ({pA}) lnL) <[V,[p1^2,[Z alpha/r1]_eps]] - 8 pi Z alpha delta^d(r1)(E0 - V)"
        f" + p2 4 pi Z alpha delta^d(r1) p2> + (1<->2)")
    res["E_L2_A"] = {"operator": "(alpha/pi) <[V,[p1^2,[Z alpha/r1]_eps]] - 8 pi Z alpha delta^d(r1)(E0 - V) "
                                 "+ p2 4 pi Z alpha delta^d(r1) p2> + (1<->2)",
                     "finite": str(rA), "lnLambda_eps": str(pA),
                     "from": "(alpha/pi) I_eps <[p1^i p1^2, [[Z alpha/r1]_eps, p1^i]]> + (1<->2), identity (b)"}
    # B: dj = -(1/2) p^i p^2 with the electron-electron part of V, [alpha/r] -> kernel 4 pi alpha/q^2
    KB = 4 * sp.pi / qq
    B_ker = sp.expand(sp.simplify((dc_A_K_p(1) + dc_A_K_p(2)) * KB * c_L2 / sp.pi))   # alpha^2 I_eps x
    out(f"  E_L2^B kernel, alpha^2 I_eps x: {sp.factor(B_ker)}")
    rB, pB = expand_with_I(sp.Integer(1))
    B_fin = sp.expand(B_ker * rB)
    B_log = sp.expand(B_ker * pB)
    out(f"  E_L2^B = alpha^2 {{ ({B_fin}) + ({B_log}) lnL }}")
    res["E_L2_B"] = {"kernel_over_alpha2_I_eps": str(B_ker), "finite_alpha2": str(B_fin),
                     "lnLambda_eps_alpha2": str(B_log),
                     "from": "(2 alpha/pi) I_eps sum_a <[-(1/2) p_a^i p_a^2, [[alpha/r]_eps, p_a^i]]>"}
    # C is not derived here: -(alpha/2) W^{ij} [p2^j, [[alpha/r], p1^i]] + (1<->2), a convolution in d dimensions
    res["not_derived"] = ["E_L2^C", "identity 2ph:to:3ph", "H_L2 assembled", "E_L3"]
    # dj's orbit-orbit part with the nuclear field of V gives nothing: [V_en(r1), p1^i] = i d_1^i V_en(r1) commutes
    # with W^{ij}(r) p2^j's p2^j only up to [p2^j, d_1^i V_en(r1)] = 0 (a statement, not a check)
    res["notes"] = ["dj_1's orbit-orbit part with the nuclear part of V gives no term: p2 commutes with V_en(r1)",
                    "E_L2^C = (2 alpha/pi) I_eps <-(alpha/2) W^{ij} [p2^j, [[alpha/r]_eps, p1^i]]> + (1<->2) is not "
                    "evaluated here (it needs the d-dimensional convolution of two electron-electron kernels)",
                    "the alpha5 check uses the same prefactor and [p,[V,p]] = nabla^2 V; it shows that the input "
                    "E_L0^Lambda of stage D2 part 1 follows from these steps, and is not independent of them"]

    res["checks"] = {k: bool(v) for k, v in checks.items()}
    res["all_checks_pass"] = all(res["checks"].values())
    res["inputs"] = ["PYP21r eq:hbreit (H^(4) in d dimensions, lines 205-227), as printed",
                     "d3_second_order.json (I_eps_closed)", "d2_h5_se.json (tree_Darwin)",
                     "d6_e1_e16.json, d6_e5_e6.json (check flags only)",
                     "PYP21r line 432 (the definition of ln Lambda_eps)"]
    out("")
    for k, v in res["checks"].items():
        out(f"  check {k}: {v}")
    out(f"all checks pass: {res['all_checks_pass']}")
    out(f"time {time.time() - t0:.1f} s")
    (HERE / "d4_low_energy.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d4_low_energy_output.txt").write_text("\n".join(lines) + "\n")
    assert res["all_checks_pass"]


if __name__ == "__main__":
    main()
