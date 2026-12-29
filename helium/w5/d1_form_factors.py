#!/usr/bin/env python3
"""W5 stage D1: the one-loop electron form factors F1(q^2) and F2(q^2) to order q^4, with their 1/eps and O(eps)
terms, in D = 4 - 2 eps, from the Feynman rules. Pushed before any comparison with a printed expression.

    python helium/w5/d1_form_factors.py      # writes d1_form_factors.json and d1_form_factors_output.txt

What is computed (exact; SymPy rationals in eps):
- The one-loop vertex in Feynman gauge with a massless photon, on-shell electrons p^2 = p'^2 = m^2 = 1, q = p' - p,
  Q = q^2 (the Lorentz square; Q < 0 for spacelike q):
      -ie dGamma^mu = int d^Dk/(2pi)^D (-ie gamma^nu) i(k'slash + m)/(k'^2 - m^2) (-ie gamma^mu) i(kslash + m)/(k^2 - m^2)
                      (-ie gamma_nu) (-i)/((p - k)^2),        k' = k + q,
  so dGamma^mu = -i e^2 int d^Dk/(2pi)^D N^mu/[...] with N^mu = gamma^nu (k'slash + m) gamma^mu (kslash + m) gamma_nu.
  The constant (-ie)^3 i i (-i) = -e^3 is computed in the code, not typed.
- Feynman parameters x (k^2 - m^2), y (k'^2 - m^2), z ((k - p)^2): l = k + y q - z p, Delta = (1 - z)^2 - x y Q
  (both derived in the code from the denominators). The l integrals in D dimensions (Minkowski, after Wick rotation):
      int d^Dl/(2pi)^D 1/(l^2 - Delta)^3   = -i/(4pi)^(D/2) Gamma(1 + eps)/2 Delta^(-1-eps),
      int d^Dl/(2pi)^D l^2/(l^2 - Delta)^3 =  i/(4pi)^(D/2) (D/2) Gamma(eps)/2 Delta^(-eps),
  and l^a l^b -> g^ab l^2/D. With (4pi)^eps Gamma(1 + eps) pulled out (the per-loop factor of PYP21r, NOTES section 0)
  and mu = m: dGamma^mu = (alpha/(4pi)) int dF [-N0 Delta^(-1-eps) + (D/(2 eps)) N2 Delta^(-eps)], with
  int dF = int_0^1 dz int_0^1 du (1 - z), x = (1 - z) u, y = (1 - z)(1 - u). Since x y = (1 - z)^2 u (1 - u),
  Delta = (1 - z)^2 [1 - u(1 - u) Q], so the expansion in Q is uniform in z and every integral is a Beta function
  of integer arguments shifted by eps: rational in eps.
- The Dirac algebra is done by a D-dimensional trace routine written here (Tr 1 = 4; g^mu_mu = D; contracted indices
  substituted recursively). The vertex is projected on gamma^mu, P^mu/(2m) and q^mu/(2m) (P = p + p') by the traces
  Tr[(p'slash + m) X^mu (pslash + m) O_mu] with O = gamma_mu, P_mu, q_mu; solving the 3 x 3 system gives the
  coefficients c1, c2, c3; then F1 + F2 = c1, F2 = -c2 (Gordon identity), and c3 must vanish (current conservation).
  The 2 x 2 block for c1, c2 has det = 2 Q (D - 2)(Q - 4)^2 (the two structures coincide at q = 0), so the code uses
  Q A^-1, one more order in Q, and requires the 1/Q term of c1 and c2 to integrate to zero (it stops otherwise).
- F1 is renormalized on shell: F1(Q) - F1(0). F1(0) itself is returned and checked against the on-shell Z2.

Checks that use no printed form-factor expansion:
  1. the trace routine against explicit 4 x 4 Dirac matrices in D = 4 on random rational vectors;
  2. the q^mu projection Pi_3, integrated, vanishes at each order in Q (current conservation; the projection matrix
     is block-triangular, which the code checks, so this is c3 = 0);
  3. F2(0) at eps = 0 is 1/2 in units of alpha/pi (Schwinger's kappa = alpha/(2 pi));
  4. F1(0), unrenormalized, is (alpha/(4 pi))(3/eps + 4) = -delta Z2 on shell (Ward identity; the on-shell
     Z2 = 1 - (alpha/(4 pi))(3/eps + 4) with UV and IR poles both in eps and the same per-loop factor);
  5. F2 has no 1/eps at any order in Q (it is UV and IR finite);
  6. the 1/eps of F1's slope is -1/6, opposite to the UV pole 1/(6 eps) of the low-energy integral I_eps
     (task C1's row 15; D3 part 1), as it must be for their sum to be finite;
  7. at eps = 0, the Q and Q^2 coefficients of F2 against a direct numerical integration of the textbook
     four-dimensional Feynman-parameter form F2(Q) = (alpha/pi) int dF m^2 z(1 - z)/Delta (Peskin and Schroeder,
     An Introduction to Quantum Field Theory, section 6.3, derived there in D = 4; a numerical cross-check of the
     eps^0 parts only).
"""

import itertools
import json
import pathlib
import random
import sys
from functools import lru_cache

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
eps, Q, L, Dsym = sp.symbols("epsilon Q L D")
x, y, z, u = sp.symbols("x y z u")
M = sp.Integer(1)  # electron mass
ORDER_Q = 2  # through Q^2 (q^4)
ORDER_EPS = 1  # through eps^1

# ------------------------------------------------------------------ D-dimensional Dirac traces
BASIS = ("l", "p", "pp")


def vec(**c):
    return ("v", tuple(sorted((k, sp.sympify(v)) for k, v in c.items() if v != 0)))


def idx(name):
    return ("i", name)


def dot_symbol(a, b):
    a, b = sorted((a, b))
    return sp.Symbol(f"d_{a}_{b}")


def dot(va, vb):
    s = 0
    for (a, ca) in va[1]:
        for (b, cb) in vb[1]:
            s += ca * cb * dot_symbol(a, b)
    return s


@lru_cache(maxsize=None)
def trace(slots):
    """Tr of a product of gamma-slots in D dimensions: ('v', vector) is a slashed vector, ('i', name) a gamma
    with an index; every index appears exactly twice (contracted)."""
    n = len(slots)
    if n == 0:
        return sp.Integer(4)
    if n % 2:
        return sp.Integer(0)
    a, rest = slots[0], slots[1:]
    total = 0
    for k in range(len(rest)):
        b = rest[k]
        sign = 1 if k % 2 == 0 else -1
        remaining = list(rest[:k] + rest[k + 1:])
        if a[0] == "v" and b[0] == "v":
            factor = dot(a, b)
        elif a[0] == "i" and b[0] == "i" and a[1] == b[1]:
            factor = Dsym
        else:
            # g between an index and something: substitute the index's other occurrence by that something
            ind, other = (a, b) if a[0] == "i" else (b, a)
            pos = [j for j, s in enumerate(remaining) if s == ind]
            if len(pos) != 1:
                raise ValueError(f"index {ind} not contracted exactly once in the rest: {slots}")
            remaining[pos[0]] = other
            factor = sp.Integer(1)
        total += sign * factor * trace(tuple(remaining))
    return sp.expand(total)


def expand_product(factors):
    """factors: list of lists of (coefficient, slot or None); returns list of (coefficient, tuple of slots)."""
    out = []
    for combo in itertools.product(*factors):
        c = sp.Integer(1)
        slots = []
        for coef, slot in combo:
            c *= coef
            if slot is not None:
                slots.append(slot)
        out.append((c, tuple(slots)))
    return out


def tr_product(factors):
    return sp.expand(sum(c * trace(s) for c, s in expand_product(factors)))


def slash_plus_m(v, m=M):
    return [(sp.Integer(1), v), (m, None)]


def gamma(name):
    return [(sp.Integer(1), idx(name))]


def slash(v):
    return [(sp.Integer(1), v)]


# ------------------------------------------------------------------ check 1: traces against 4 x 4 matrices in D = 4
def dirac_matrices():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    g0 = sp.Matrix(sp.BlockMatrix([[I2, Z2], [Z2, -I2]]))
    gs = [sp.Matrix(sp.BlockMatrix([[Z2, s], [-s, Z2]])) for s in sig]
    return [g0] + gs


def check_traces_d4(n_cases=6, seed=7):
    G = dirac_matrices()
    metric = [1, -1, -1, -1]
    rnd = random.Random(seed)
    comps = {b: [sp.Rational(rnd.randint(-5, 5), rnd.randint(1, 4)) for _ in range(4)] for b in BASIS}

    def mslash(c):
        return sum((metric[mu] * c[mu] * G[mu] for mu in range(4)), sp.zeros(4))

    def mdot(a, b):
        return sum(metric[mu] * a[mu] * b[mu] for mu in range(4))

    subs = {dot_symbol(a, b): mdot(comps[a], comps[b]) for a in BASIS for b in BASIS}
    subs[Dsym] = 4
    ok = True
    cases = [
        [slash_plus_m(vec(pp=1)), gamma("n"), slash_plus_m(vec(l=1, p=2)), gamma("m"), slash_plus_m(vec(l=1, pp=-1)),
         gamma("n"), slash_plus_m(vec(p=1)), gamma("m")],
        [slash_plus_m(vec(pp=1)), gamma("n"), slash(vec(l=1, p=1)), slash(vec(p=1, pp=1)), slash(vec(l=1)),
         gamma("n"), slash_plus_m(vec(p=1))],
        [gamma("a"), gamma("b"), gamma("a"), gamma("b")],
        [slash(vec(l=1)), gamma("a"), slash(vec(p=1)), gamma("a"), slash(vec(pp=2)), slash(vec(l=1, p=-1))],
    ]
    for case in cases[:n_cases]:
        sym = tr_product(case).subs(subs)
        # explicit: sum over every index value with the metric
        names = sorted({s[1] for f in case for _, s in f if s is not None and s[0] == "i"})
        total = 0
        for vals in itertools.product(range(4), repeat=len(names)):
            assign = dict(zip(names, vals))
            mat = sp.eye(4)
            for f in case:
                term = sp.zeros(4)
                for coef, s in f:
                    if s is None:
                        term += coef * sp.eye(4)
                    elif s[0] == "v":
                        c = [sum(cc * comps[b][mu] for b, cc in s[1]) for mu in range(4)]
                        term += coef * mslash(c)
                    else:
                        term += coef * G[assign[s[1]]]
                mat = mat * term
            # each contracted index appears twice: one lower (metric factor once per index)
            w = 1
            for nm in names:
                w *= metric[assign[nm]]
            total += w * mat.trace()
        ok = ok and sp.simplify(sym - total) == 0
    return ok


# ------------------------------------------------------------------ the vertex
def vertex_projections():
    """Pi_j(N) for j = 1, 2, 3 as polynomials in l^2 (L), x, y, Q, D after l^a l^b -> g^ab L/D."""
    m = M
    k = vec(l=1, p=1 - x, pp=-y)
    kp = vec(l=1, p=-x, pp=1 - y)
    P = vec(p=1, pp=1)
    q = vec(p=-1, pp=1)
    left = slash_plus_m(vec(pp=1))
    right = slash_plus_m(vec(p=1))
    N_core = lambda mu_slot: [gamma("n"), slash_plus_m(kp), mu_slot, slash_plus_m(k), gamma("n")]  # noqa: E731
    pis = []
    pis.append(tr_product([left] + N_core([(1, idx("m"))]) + [right, gamma("m")]))
    pis.append(tr_product([left] + N_core([(1, P)]) + [right]))
    pis.append(tr_product([left] + N_core([(1, q)]) + [right]))
    return [reduce_l(pi) for pi in pis]


def onshell_subs():
    return {dot_symbol("p", "p"): M**2, dot_symbol("pp", "pp"): M**2, dot_symbol("p", "pp"): M**2 - Q / 2}


def reduce_l(expr):
    """Symmetric l integration: odd powers of l vanish; (l.a)(l.b) -> L (a.b)/D; l.l -> L."""
    lp, lpp, ll = dot_symbol("l", "p"), dot_symbol("l", "pp"), dot_symbol("l", "l")
    poly = sp.Poly(sp.expand(expr), lp, lpp, ll)
    out = 0
    for (a, b, c), coef in poly.terms():
        if (a + b) % 2:
            continue
        if a + b == 0:
            out += coef * L**c
        elif a + b == 2:
            pair = {(2, 0): dot_symbol("p", "p"), (1, 1): dot_symbol("p", "pp"), (0, 2): dot_symbol("pp", "pp")}[(a, b)]
            out += coef * L**c * L * pair / Dsym
        else:
            raise ValueError("more than two powers of l.a")
    return sp.expand(out.subs(onshell_subs()))


def basis_projections():
    """M[j][k] = Pi_j(S_k), S = gamma^mu, P^mu/(2m), q^mu/(2m)."""
    left = slash_plus_m(vec(pp=1))
    right = slash_plus_m(vec(p=1))
    P = vec(p=1, pp=1)
    q = vec(p=-1, pp=1)
    sub = onshell_subs()
    trLR = tr_product([left, right]).subs(sub)
    PP, Pq, qq = dot(P, P).subs(sub), dot(P, q).subs(sub), dot(q, q).subs(sub)
    Mx = sp.zeros(3, 3)
    Mx[0, 0] = tr_product([left, gamma("m"), right, gamma("m")]).subs(sub)
    Mx[1, 0] = tr_product([left, slash(P), right]).subs(sub)
    Mx[2, 0] = tr_product([left, slash(q), right]).subs(sub)
    Mx[0, 1] = tr_product([left, right, slash(P)]).subs(sub) / (2 * M)
    Mx[1, 1] = PP * trLR / (2 * M)
    Mx[2, 1] = Pq * trLR / (2 * M)
    Mx[0, 2] = tr_product([left, right, slash(q)]).subs(sub) / (2 * M)
    Mx[1, 2] = Pq * trLR / (2 * M)
    Mx[2, 2] = qq * trLR / (2 * M)
    return sp.simplify(Mx)


def denominators_check():
    """Derive l and Delta from x(k^2 - m^2) + y(k'^2 - m^2) + z (k - p)^2 with x + y + z = 1 (on shell)."""
    # components-free: treat k as l - (y q - z p) and expand with dot products
    kk = vec(l=1, p=1 - x, pp=-y)  # k = l - y q + z p with z = 1 - x - y
    kp = vec(l=1, p=-x, pp=1 - y)
    kmp = vec(l=1, p=-x, pp=-y)
    sub = onshell_subs()
    expr = (x * (dot(kk, kk) - M**2) + y * (dot(kp, kp) - M**2) + (1 - x - y) * dot(kmp, kmp)).subs(sub)
    expr = sp.expand(expr)
    lin = [sp.expand(expr).coeff(dot_symbol("l", b)) for b in ("p", "pp")]
    rest = sp.expand(expr - dot_symbol("l", "l") - sum(c * dot_symbol("l", b) for c, b in zip(lin, ("p", "pp"))))
    delta = sp.expand(-rest)
    target = sp.expand((1 - (1 - x - y))**2 * M**2 - x * y * Q)
    return all(c == 0 for c in lin) and sp.expand(delta - target) == 0


# ------------------------------------------------------------------ Feynman-parameter integrals
def integrate(num_poly, power_shift, order=ORDER_Q):
    """int dF num * Delta^(-power_shift - eps), Delta = (1 - z)^2 [1 - u(1 - u) Q]; num a polynomial in x, y, Q, D
    (z = 1 - x - y). Returns sum_n Q^n R_n(eps) through Q^order, exact in eps."""
    w = sp.Symbol("w")  # w = 1 - z
    num = sp.expand(num_poly.subs({x: w * u, y: w * (1 - u)}))
    poly = sp.Poly(num, w, u, Q)
    out = 0
    a = power_shift + eps  # Delta^(-a)
    for (pw, pu, pq), coef in poly.terms():
        # factor (1 - z) from the measure, (1 - z)^(-2a), and the bracket [1 - u(1-u)Q]^(-a)
        wexp = pw + 1 - 2 * a  # integrate w^wexp dw from 0 to 1: 1/(wexp + 1), by analytic continuation
        wint = 1 / (wexp + 1)
        for n in range(0, order + 1 - pq):
            poch = sp.rf(a, n) / sp.factorial(n)
            # int_0^1 u^(pu + n) (1 - u)^n du = (pu + n)! n!/(pu + 2n + 1)!
            uint = sp.factorial(pu + n) * sp.factorial(n) / sp.factorial(pu + 2 * n + 1)
            out += coef * wint * poch * uint * Q**(n + pq)
    return sp.expand(out)


def series_eps(expr, order=ORDER_EPS):
    return sp.series(sp.together(expr), eps, 0, order + 1).removeO()


def form_factors():
    """c1, c2 (the coefficients of gamma^mu and P^mu/(2m)) and the integral of Pi_3, each as {n: coefficient of Q^n}."""
    pis = vertex_projections()
    Mx = basis_projections()
    block = [Mx[0, 2], Mx[1, 2], Mx[2, 0], Mx[2, 1]]
    if any(sp.simplify(b) != 0 for b in block):
        raise ValueError("the projection matrix is not block-triangular")
    A = Mx[:2, :2]
    # det A = 2 Q (D - 2)(Q - 4)^2: gamma^mu and P^mu/(2m) coincide on shell at q = 0, so A^-1 has a 1/Q.
    # Work with Q A^-1 (regular), one order higher in Q, and check that the 1/Q term of each c_k integrates to 0.
    QAinv = (Q * A.inv()).applyfunc(sp.simplify)
    Ainv_ser = QAinv.applyfunc(lambda e_: sp.expand(sp.series(sp.together(e_), Q, 0, ORDER_Q + 2).removeO()))
    e = sp.Symbol("e", positive=True)
    alpha = sp.Symbol("alpha", positive=True)
    const_vertex = sp.expand(((-sp.I * e) ** 3 * sp.I * sp.I * (-sp.I)) / (-sp.I * e))  # = -i e^2
    D_ = 4 - 2 * eps
    # l integrals (P&S-type formulas in the docstring) times Feynman's factor 2; Gamma(1+eps)/(4pi)^(D/2) pulled out
    # as (4pi)^eps Gamma(1+eps) / (16 pi^2); e^2/(16 pi^2) = alpha/(4 pi) = (alpha/pi)/4
    pref0 = const_vertex * (-sp.I) / 2 * 2 / e**2
    pref2 = const_vertex * sp.I * (D_ / 2) / eps / 2 * 2 / e**2
    to_alpha_over_pi = sp.simplify((4 * sp.pi * alpha / (4 * sp.pi) ** 2) / (alpha / sp.pi))  # = 1/4

    def truncate(expr, order):
        expr = sp.expand(expr)
        return sum(expr.coeff(Q, n) * Q**n for n in range(order + 1))

    def integrated(num, order):
        num = truncate(num, order)
        if sp.diff(num, L, 2) != 0:
            raise ValueError("numerator not linear in l^2")
        N0 = sp.expand(num.subs(L, 0))
        N2 = sp.expand(sp.diff(num, L))
        N0, N2 = N0.subs(Dsym, D_), N2.subs(Dsym, D_)
        val = sp.expand((pref0 * integrate(N0, 1, order) + pref2 * integrate(N2, 0, order)) * to_alpha_over_pi)
        return {n: sp.simplify(val.coeff(Q, n)) for n in range(order + 1)}

    cs = []
    pole_terms = []
    for kk in range(2):
        qc = integrated(sum(Ainv_ser[kk, j] * pis[j] for j in range(2)), ORDER_Q + 1)  # Q * c_k
        pole_terms.append(qc[0])
        cs.append({n: qc[n + 1] for n in range(ORDER_Q + 1)})
    if any(sp.simplify(t) != 0 for t in pole_terms):
        raise ValueError(f"the 1/Q term of c_k does not integrate to zero: {pole_terms}")
    pi3 = integrated(pis[2], ORDER_Q)
    return cs[0], cs[1], pi3, const_vertex


def main():
    lines = []
    w = lines.append
    w("W5 stage D1: one-loop F1, F2 to q^4 with 1/eps and O(eps) terms, D = 4 - 2 eps, (4 pi)^eps Gamma(1+eps) pulled out,")
    w("mu = m = 1; units alpha/pi; Q = q^2 (Lorentz square). Derived from the Feynman rules (d1_form_factors.py).")
    chk = {}
    chk["1_traces_vs_4x4_matrices"] = check_traces_d4()
    chk["denominators_l_and_Delta"] = denominators_check()
    c1, c2, c3, const_vertex = form_factors()
    F2 = {n: sp.simplify(-c2[n]) for n in c2}
    F1 = {n: sp.simplify(c1[n] + c2[n]) for n in c1}
    ser = lambda e_, o=ORDER_EPS: sp.expand(series_eps(e_, o))  # noqa: E731
    F1s = {n: ser(F1[n]) for n in F1}
    F2s = {n: ser(F2[n]) for n in F2}
    c3s = {n: ser(c3[n]) for n in c3}
    chk["const_vertex_is_-i_e^2"] = sp.simplify(const_vertex + sp.I * sp.Symbol("e", positive=True) ** 2) == 0
    chk["2_q_mu_projection_vanishes"] = all(sp.simplify(c3[n]) == 0 for n in c3)
    chk["3_F2(0)_eps0_is_1/2"] = sp.limit(F2[0], eps, 0) == sp.Rational(1, 2)
    # F1(0) unrenormalized in alpha/pi: (1/4)(3/eps + 4) = 3/(4 eps) + 1
    f10 = sp.expand(series_eps(F1[0], 0))
    chk["4_F1(0)_is_-dZ2_onshell"] = sp.simplify(f10 - (sp.Rational(3, 4) / eps + 1)) == 0
    chk["5_F2_no_pole"] = all(sp.expand(F2s[n]).coeff(eps, -1) == 0 for n in F2s)
    slope_pole = sp.expand(F1s[1]).coeff(eps, -1)
    chk["6_F1_slope_pole_is_-1/6"] = slope_pole == sp.Rational(-1, 6)
    # check 7: eps^0 of F2's Q and Q^2 coefficients against the 4-D Feynman-parameter form, numerically
    import mpmath as mp
    mp.mp.dps = 30
    # F2(Q) = int dF z(1-z)/Delta  (alpha/pi units, m = 1; P&S 6.56 has alpha/(2pi) * 2 m^2 z(1-z)/Delta)
    # with dF = (1-z) dz du and Delta = (1-z)^2 [1 - u(1-u)Q]: coefficient of Q^n is int (1-z) z(1-z)/(1-z)^2 dz * int (u(1-u))^n du
    num7 = {n: mp.quad(lambda zz: zz, [0, 1]) * mp.quad(lambda uu: (uu * (1 - uu)) ** n, [0, 1]) for n in range(3)}
    chk["7_F2_eps0_vs_4D_form"] = all(abs(mp.mpf(sp.N(F2s[n].coeff(eps, 0), 30)) - num7[n]) < 1e-20 for n in range(3))
    w("")
    w("Checks (none uses a printed form-factor expansion): " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in chk.items()))
    w(f"All checks pass: {all(chk.values())}")
    w("")
    w("F1(Q) - F1(0) = (alpha/pi) [ Q * (" + str(F1s[1]) + ") + Q^2 * (" + str(F1s[2]) + ") ]")
    w("F2(Q)         = (alpha/pi) [ " + str(F2s[0]) + " + Q * (" + str(F2s[1]) + ") + Q^2 * (" + str(F2s[2]) + ") ]")
    w("F1(0) unrenormalized = (alpha/pi) (" + str(f10) + ")  [= -delta Z2 on shell]")
    w("Exact in eps (before expansion):")
    for n in (1, 2):
        w(f"  F1 coefficient of Q^{n}: {sp.factor(F1[n])}")
    for n in (0, 1, 2):
        w(f"  F2 coefficient of Q^{n}: {sp.factor(F2[n])}")
    out = {
        "stage": "D1",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out per loop; mu = m = 1; Q = q^2 (Lorentz)",
        "checks": {k: bool(v) for k, v in chk.items()},
        "all_checks_pass": bool(all(chk.values())),
        "F1_minus_F1_0": {f"Q^{n}": str(F1s[n]) for n in (1, 2)},
        "F2": {f"Q^{n}": str(F2s[n]) for n in (0, 1, 2)},
        "F1_0_unrenormalized": str(f10),
        "exact_in_eps": {"F1": {f"Q^{n}": str(sp.factor(F1[n])) for n in (1, 2)},
                         "F2": {f"Q^{n}": str(sp.factor(F2[n])) for n in (0, 1, 2)}},
    }
    (HERE / "d1_form_factors.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (HERE / "d1_form_factors_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
