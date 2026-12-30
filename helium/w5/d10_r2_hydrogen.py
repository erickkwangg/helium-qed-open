#!/usr/bin/env python3
"""W5 stage D10 part 5, step 1: the one-electron check of the second regularization R2 (NOTES 35d). Pushed before
its comparison with D2's d-dimensional result (compare_d10_r2.py).

    python helium/w5/d10_r2_hydrogen.py      # writes d10_r2_hydrogen.json and d10_r2_hydrogen_output.txt (about a minute)

R2 (NOTES 35d): d = 3 throughout; a photon mass mu in the high-energy vertex; the low-energy tail as an ordinary
integral from the cutoff Lambda to a photon-momentum cutoff K (binding << Lambda << K << m); the soft region below K
from the nonrelativistic (NR) theory with the same massive photon in the same gauge as the vertex (Feynman gauge,
its scalar and longitudinal parts included). The cutoff Lambda and W3's E_L are unchanged. This script derives the
spin-independent coefficient of nabla^2 V per electron (units alpha/pi, m = 1, as D2 part 1), which for hydrogen nS
is the alpha (Z alpha)^4 self-energy constant beside E_L:

    R2 = [F1'(0) + F2(0)/4]_mu  -  S(mu, K)  +  T(Lambda, K),

- [F1'(0) + F2(0)/4]_mu: D2 part 1's reduction of the static vertex (its JSON's "radiative" = F1p + kappa/4, derived
  there with explicit Pauli matrices in d = 3) with the form factors at photon mass mu, derived here (part A);
- S(mu, K): the part of the same free-electron amplitude with photon momenta |k| < K, from the NR theory with the
  massive Feynman-gauge photon (part C); so [F1' + F2/4]_mu - S is the vertex above K;
- T(Lambda, K): the dipole self-energy (Coulomb gauge, massless photon, as in E_L) between Lambda and K (part D).

Part A, the vertex at photon mass mu (Feynman gauge; D = 4 - 2 eps only for the UV pole of F1(0); mu -> 0, O(mu)
dropped). D1's code is imported unchanged for the Dirac algebra: its D-dimensional trace routine, its projections of
the numerator gamma^nu (k'slash + m) gamma^mu (kslash + m) gamma_nu on gamma^mu, P^mu/(2m), q^mu/(2m), and its
prefactors. Only the photon denominator changes: (k - p)^2 - mu^2, so (derived here from the denominators)
Delta = (1 - z)^2 - x y Q + z mu^2 = B - w^2 u(1 - u) Q with w = 1 - z, B = w^2 + (1 - w) mu^2. The N0 term
(Delta^-1) is UV and IR finite, so it is taken at eps = 0; the N2 term is (D/(2 eps)) N2 Delta^-eps =
M0/eps + M1 - M0 ln B + M0 sum_n t^n/n + O(eps), (D/2) N2 = M0 + eps M1, t = w^2 u(1 - u) Q/B. Every w integral is
int_0^1 w^p B^-j dw or int_0^1 w^p ln B dw, evaluated for mu -> 0 by three rules:
  int w^p B^-j -> 1/(p - 2j + 1) if p - 2j > -1;  -> -ln mu - H_(j-1)/2 if p - 2j = -1 (H the harmonic number);
  int w^p ln B -> -2/(p + 1)^2 (p > -1);  any p - 2j < -1 stops the script.
Each rule is checked numerically (mpmath) at mu = 1e-12 for every (p, j) the script uses.

Part B, the Ward identity (built-in check of F1(0)): the self-energy at photon mass mu from its Feynman rules,
Sigma = -i e^2 int d^Dk/(2pi)^D gamma^nu (pslash - kslash + m) gamma_nu / ([(p - k)^2 - m^2][k^2 - mu^2]), with
D1's trace routine and Feynman parameters derived here; delta Z2 = dSigma/dpslash on shell. Check: the unrenormalized
F1(0) of part A equals -delta Z2, UV pole and ln mu included.

Part C, the soft region below K. Second-order perturbation theory for the NR electron (H = p^2/2 + V, m = 1) and one
photon mode of momentum k, omega = sqrt(k^2 + mu^2). Feynman gauge: the propagator -g_{mu nu}/(k^2 - mu^2), so each
spatial component enters like a physical field and A^0 with the opposite sign. Couplings: transverse
-e p.eps e^{ik.r}; longitudinal -(e/2){khat.p, e^{ik.r}}; scalar e e^{ik.r}. The binding is << mu here (a free
electron in V), so the resolvents are expanded in (H - E)/omega; the nabla^2 V terms are the terms linear in V.
Derived in code:
  C1. on a generic function: [P, [V, P]] = (P-direction derivative)^2 V for P = a.p; [H, e^{ik.r}] =
      e^{ik.r}(k.p + k^2/2); (1/2){k.p, e^{ik.r}} = [H, e^{ik.r}] (current conservation, so the longitudinal coupling
      is -(e/|k|)[H, e^{ik.r}]);
  C2. on a matrix model (exact rationals): <P (H - E) P> = (1/2)<[P, [H, P]]> and <(d + H - E)^3> = <d^3> + <d (H - E) d>
      in an eigenstate;
  C3. polarization sums averaged over the k direction (integrated over the sphere): transverse 2/3, longitudinal 1/3;
  C4. longitudinal + scalar: with X = H - E_n and rho = e^{ik.r}, the two modes give e^2 <rho^+ F(X) rho>/(2 omega) with
      F = (1/k^2) X^2/(-X - omega) - 1/(-X - omega) = -(X - omega)/k^2 - (mu^2/k^2)/(X + omega) (an identity checked
      here). The first part is state-independent (<rho^+ X rho> = k^2/2); the second vanishes at mu = 0, so at mu = 0
      Feynman and Coulomb gauge agree mode by mode (up to constants). Its term linear in V is the j = 3 term of
      <rho^+ (X + omega)^-1 rho> = <(omega' + d + X)^-1>, omega' = omega + k^2/2, d = k.p, with recoil omega' -> omega
      (leading order in 1/m).
  C5. the k integrands of the nabla^2 V coefficient (alpha/pi units): transverse k^2/(3 omega^3), longitudinal +
      scalar k^2 mu^2/(6 omega^5); their integrals to K, for K >> mu.
Part D, the tail T(Lambda, K): the transverse integrand at mu = 0 from Lambda to K; and, as a second route, the term
linear in w of the single-level dipole integral int_Lambda^K k dk/(-w - k) (D3 part 1's form of E_L's integrand),
times <p (H - E) p> = (1/2)<nabla^2 V>.

Checks without any printed value:
  1. F2(0) = 1/2 (units alpha/pi) at photon mass mu, with no ln mu;
  2. the Ward identity F1(0) = -delta Z2 at photon mass mu (part B);
  3. the 1/Q term of c1, c2 integrates to zero and the q^mu projection vanishes (current conservation), as in D1;
  4. the denominators give D1's Delta plus z mu^2, and the self-energy's Delta_Sigma, derived;
  5. every asymptotic w-integral rule numerically at mu = 1e-12;
  6. the operator identities C1, C2, C3, C4;
  7. at mu = 0 the longitudinal + scalar sum has no state-dependent part (gauge invariance mode by mode); with the
     wrong sign for A^0 it does (negative control);
  8. ln mu cancels between the vertex and S; ln K cancels between S and T;
  9. the two routes to T agree.
The comparison with D2 part 1's d-dimensional result is not made here; compare_d10_r2.py makes it.
"""

import itertools
import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_form_factors as d1  # noqa: E402  (D1's Dirac algebra, imported unchanged)

eps, Q, L, Dsym = d1.eps, d1.Q, d1.L, d1.Dsym
x, y = d1.x, d1.y
w, u = sp.symbols("w u")
mu = sp.Symbol("mu", positive=True)
lnmu, lnK, lnLam = sp.symbols("ln_mu ln_K ln_Lambda")
ORDER = 1  # F1 through Q^1, F2 at Q^0
USED_W_INTEGRALS = set()  # (kind, p, j) actually used, for the numerical check


# ------------------------------------------------------------------ the mu -> 0 rules for the w integrals
def w_int(p, j):
    """mu -> 0 limit of int_0^1 w^p B^-j dw, B = w^2 + (1 - w) mu^2, O(mu) dropped; ln mu kept as lnmu."""
    USED_W_INTEGRALS.add(("pow", p, j))
    if j == 0:
        return sp.Rational(1, p + 1)
    s = p - 2 * j
    if s > -1:
        return sp.Rational(1, s + 1)
    if s == -1:
        return -lnmu - sp.harmonic(j - 1) / 2
    raise ValueError(f"power-divergent w integral p = {p}, j = {j}")


def w_log_int(p):
    """mu -> 0 limit of int_0^1 w^p ln B dw."""
    if p <= -1:
        raise ValueError("log integral needs p > -1")
    USED_W_INTEGRALS.add(("log", p, 0))
    return sp.Rational(-2, (p + 1) ** 2)


def check_w_rules(mu_num=mp.mpf("1e-12")):
    """Every rule used, against mpmath quadrature at small mu; returns (ok, worst deviation)."""
    mp.mp.dps = 40
    worst = mp.mpf(0)
    for kind, p, j in sorted(USED_W_INTEGRALS):
        B = lambda t: t**2 + (1 - t) * mu_num**2  # noqa: E731
        pts = [0, mu_num, 10 * mu_num, 1000 * mu_num, mp.mpf("1e-3"), 1]
        if kind == "pow":
            num = mp.quad(lambda t: t**p / B(t) ** j, pts)
            rule = w_int(p, j)
        else:
            num = mp.quad(lambda t: t**p * mp.log(B(t)), pts)
            rule = w_log_int(p)
        val = mp.mpf(sp.N(rule.subs(lnmu, sp.log(sp.Float(str(mu_num), 50))), 40))
        worst = max(worst, abs(num - val))
    return worst < mp.mpf("1e-9"), float(worst)


def u_int(a, b):
    """int_0^1 u^a (1 - u)^b du."""
    return sp.factorial(a) * sp.factorial(b) / sp.factorial(a + b + 1)


# ------------------------------------------------------------------ part A: the vertex at photon mass mu
def denominators_check_mu():
    """x(k^2 - m^2) + y(k'^2 - m^2) + z((k - p)^2 - mu^2), z = 1 - x - y, on shell: l^2 - Delta with
    Delta = (1 - z)^2 - x y Q + z mu^2 (D1's routing k = l - y q + z p)."""
    kk = d1.vec(l=1, p=1 - x, pp=-y)
    kp = d1.vec(l=1, p=-x, pp=1 - y)
    kmp = d1.vec(l=1, p=-x, pp=-y)
    sub = d1.onshell_subs()
    zz = 1 - x - y
    expr = (x * (d1.dot(kk, kk) - 1) + y * (d1.dot(kp, kp) - 1) + zz * (d1.dot(kmp, kmp) - mu**2)).subs(sub)
    expr = sp.expand(expr)
    lin = [expr.coeff(d1.dot_symbol("l", b)) for b in ("p", "pp")]
    rest = sp.expand(expr - d1.dot_symbol("l", "l") - sum(c * d1.dot_symbol("l", b) for c, b in zip(lin, ("p", "pp"))))
    delta = sp.expand(-rest)
    target = sp.expand((1 - zz) ** 2 - x * y * Q + zz * mu**2)
    return all(sp.expand(c) == 0 for c in lin) and sp.expand(delta - target) == 0


def to_wu(expr):
    return sp.expand(expr.subs({x: w * u, y: w * (1 - u)}))


def integrate_vertex(num, order):
    """(1/4)[pref0 int dF N0 Delta^-1 + int dF (eps pref2) N2 Delta^-eps / eps] through Q^order, at eps^0 (and the 1/eps
    pole), mu -> 0; int dF = int_0^1 dw int_0^1 du w, x = w u, y = w (1 - u)."""
    e = sp.Symbol("e", positive=True)
    const_vertex = sp.expand(((-sp.I * e) ** 3 * sp.I * sp.I * (-sp.I)) / (-sp.I * e))
    D_ = 4 - 2 * eps
    pref0 = sp.simplify(const_vertex * (-sp.I) / 2 * 2 / e**2)        # D1's pref0
    pref2 = sp.simplify(const_vertex * sp.I * (D_ / 2) / eps / 2 * 2 / e**2)  # D1's pref2 = (D/2)/eps
    alpha = sp.Symbol("alpha", positive=True)
    to_aop = sp.simplify((4 * sp.pi * alpha / (4 * sp.pi) ** 2) / (alpha / sp.pi))
    num = sp.expand(num)
    num = sum(num.coeff(Q, n) * Q**n for n in range(order + 1))
    if sp.diff(num, L, 2) != 0:
        raise ValueError("numerator not linear in l^2")
    N0 = sp.expand(num.subs(L, 0).subs(Dsym, 4))      # finite term: eps = 0
    N2 = sp.expand(sp.diff(num, L).subs(Dsym, D_))
    Mfull = sp.together(pref2 * eps * N2)            # (D/2) N2, rational in eps
    M0 = sp.expand(sp.limit(Mfull, eps, 0)) if Mfull.has(eps) else sp.expand(Mfull)
    M1 = sp.expand(sp.limit(sp.diff(Mfull, eps), eps, 0)) if Mfull.has(eps) else sp.Integer(0)
    out = 0
    # N0 term: pref0 * int dF N0 sum_n (w^2 u(1-u) Q)^n B^(-1-n)
    for (pw, pu, pq), c in sp.Poly(to_wu(N0), w, u, Q).terms():
        for n in range(0, order + 1 - pq):
            out += pref0 * c * u_int(pu + n, n) * w_int(pw + 1 + 2 * n, 1 + n) * Q ** (pq + n)
    # N2 term: M0/eps + M1 - M0 ln B + M0 sum_{n>=1} t^n/n
    for (pw, pu, pq), c in sp.Poly(to_wu(M0), w, u, Q).terms():
        out += c * u_int(pu, 0) * sp.Rational(1, pw + 2) * Q**pq / eps
        out += -c * u_int(pu, 0) * w_log_int(pw + 1) * Q**pq
        for n in range(1, order + 1 - pq):
            out += c * sp.Rational(1, n) * u_int(pu + n, n) * w_int(pw + 1 + 2 * n, n) * Q ** (pq + n)
    if M1 != 0:
        for (pw, pu, pq), c in sp.Poly(to_wu(M1), w, u, Q).terms():
            out += c * u_int(pu, 0) * sp.Rational(1, pw + 2) * Q**pq
    out = sp.expand(out * to_aop)
    return {n: sp.expand(out.coeff(Q, n)) for n in range(order + 1)}, pref0, sp.simplify(pref2 * eps), to_aop


def vertex_at_photon_mass():
    pis = d1.vertex_projections()
    Mx = d1.basis_projections()
    block = [Mx[0, 2], Mx[1, 2], Mx[2, 0], Mx[2, 1]]
    if any(sp.simplify(b) != 0 for b in block):
        raise ValueError("the projection matrix is not block-triangular")
    A = Mx[:2, :2]
    QAinv = (Q * A.inv()).applyfunc(sp.simplify)
    Ainv_ser = QAinv.applyfunc(lambda e_: sp.expand(sp.series(sp.together(e_), Q, 0, ORDER + 2).removeO()))
    cs, pole_terms = [], []
    for kk in range(2):
        qc, pref0, pref2e, to_aop = integrate_vertex(sum(Ainv_ser[kk, j] * pis[j] for j in range(2)), ORDER + 1)
        pole_terms.append(sp.simplify(qc[0]))
        cs.append({n: qc[n + 1] for n in range(ORDER + 1)})
    pi3, _, _, _ = integrate_vertex(pis[2], ORDER)
    F2 = {n: sp.expand(-cs[1][n]) for n in cs[1]}
    F1 = {n: sp.expand(cs[0][n] + cs[1][n]) for n in cs[0]}
    return F1, F2, pole_terms, pi3, (pref0, pref2e, to_aop)


# ------------------------------------------------------------------ part B: the self-energy at photon mass mu
def delta_Z2_at_photon_mass():
    """delta Z2 = dSigma/dpslash at pslash = m = 1, units alpha/pi, (4 pi)^eps Gamma(1 + eps) pulled out."""
    P2 = sp.Symbol("P2", positive=True)
    xs = sp.Symbol("xs")  # Feynman parameter of the electron line; k = l + xs p
    # Delta_Sigma from xs((p - k)^2 - m^2) + (1 - xs)(k^2 - mu^2)
    pmk = d1.vec(l=-1, p=1 - xs)
    kv = d1.vec(l=1, p=xs)
    sub = {d1.dot_symbol("p", "p"): P2}
    expr = sp.expand((xs * (d1.dot(pmk, pmk) - 1) + (1 - xs) * (d1.dot(kv, kv) - mu**2)).subs(sub))
    lin = expr.coeff(d1.dot_symbol("l", "p"))
    rest = sp.expand(expr - d1.dot_symbol("l", "l") - lin * d1.dot_symbol("l", "p"))
    DeltaS = sp.expand(-rest)
    ok_den = sp.expand(lin) == 0 and sp.expand(DeltaS - (xs - xs * (1 - xs) * P2 + (1 - xs) * mu**2)) == 0
    # numerator gamma^nu ((1 - xs) pslash + m) gamma_nu (the l-odd part integrates to zero): a pslash + b m
    num = [(1 - xs, d1.vec(p=1)), (sp.Integer(1), None)]
    trp = d1.tr_product([d1.gamma("n"), num, d1.gamma("n"), d1.slash(d1.vec(p=1))]).subs(sub)
    tr1 = d1.tr_product([d1.gamma("n"), num, d1.gamma("n")]).subs(sub)
    a = sp.expand(trp / (4 * P2))
    b = sp.expand(tr1 / 4)
    # prefactor: Sigma = -i e^2 int ...; int d^Dl/(2pi)^D (l^2 - Delta)^-2 = i/(4pi)^(D/2) Gamma(eps) Delta^-eps
    e, alpha = sp.symbols("e alpha", positive=True)
    pref = sp.simplify((-sp.I * e**2) * sp.I / (16 * sp.pi**2) * (4 * sp.pi * alpha / e**2) / alpha * sp.pi)  # times 1/eps
    # Sigma = (pref/eps) int dxs [a pslash + b] Delta^-eps;  dSigma/dpslash = (pref) int [ (a/eps) Delta^-eps
    #         + 2 (a + b)(-dDelta/dP2) Delta^(-1-eps) ] at P2 = 1
    D_ = 4 - 2 * eps
    a_e, b_e = a.subs(Dsym, D_), b.subs(Dsym, D_)
    a0, a1 = sp.expand(a_e.subs(eps, 0)), sp.expand(sp.diff(a_e, eps).subs(eps, 0))
    b0 = sp.expand(b_e.subs(eps, 0))
    dDdP2 = sp.diff(DeltaS, P2)
    Bx = sp.expand(DeltaS.subs(P2, 1))
    ok_B = sp.expand(Bx - (xs**2 + (1 - xs) * mu**2)) == 0
    tot = 0
    for (px,), c in sp.Poly(sp.expand(a0), xs).terms():
        tot += c * sp.Rational(1, px + 1) / eps - c * w_log_int(px)
    for (px,), c in sp.Poly(sp.expand(a1), xs).terms():
        tot += c * sp.Rational(1, px + 1)
    for (px,), c in sp.Poly(sp.expand(2 * (a0 + b0) * (-dDdP2)), xs).terms():
        tot += c * w_int(px, 1)
    return sp.expand(pref * tot), ok_den and ok_B, {"a": str(a), "b": str(b), "Delta_Sigma": str(DeltaS)}


# ------------------------------------------------------------------ part C: the NR soft region
def nr_operator_checks():
    X, Y, Zc = sp.symbols("X Y Zc", real=True)
    k1, k2, k3, a1, a2, a3 = sp.symbols("k1 k2 k3 a1 a2 a3", real=True)
    g = sp.Function("g")(X, Y, Zc)
    Vf = sp.Function("Vf")(X, Y, Zc)
    co = (X, Y, Zc)
    pc = lambda h, c: -sp.I * sp.diff(h, c)  # noqa: E731
    Pa = lambda h: sum(av * pc(h, c) for av, c in zip((a1, a2, a3), co))  # noqa: E731
    H = lambda h: -sum(sp.diff(h, c, 2) for c in co) / 2 + Vf * h  # noqa: E731
    out = {}
    # [P, [V, P]] g = (a.nabla)^2 V g
    comm = Pa(Vf * Pa(g) - Pa(Vf * g)) - (Vf * Pa(Pa(g)) - Pa(Vf * Pa(g)))
    adV = sum(av * sp.diff(Vf, c) for av, c in zip((a1, a2, a3), co))
    ad2V = sum(av * sp.diff(adV, c) for av, c in zip((a1, a2, a3), co))
    out["C1_[P,[V,P]]=(a.grad)^2V"] = sp.simplify(sp.expand(comm - ad2V * g)) == 0
    # [H, e^{ik.r}] g = e^{ik.r} (k.p + k^2/2) g
    rho = sp.exp(sp.I * (k1 * X + k2 * Y + k3 * Zc))
    kp = lambda h: sum(kv * pc(h, c) for kv, c in zip((k1, k2, k3), co))  # noqa: E731
    lhs = H(rho * g) - rho * H(g)
    rhs = rho * (kp(g) + (k1**2 + k2**2 + k3**2) / 2 * g)
    out["C1_[H,rho]=rho(k.p+k^2/2)"] = sp.simplify(sp.expand((lhs - rhs) / rho)) == 0
    # (1/2){k.p, rho} g = [H, rho] g
    anti = (kp(rho * g) + rho * kp(g)) / 2
    out["C1_current_conservation"] = sp.simplify(sp.expand((anti - lhs) / rho)) == 0
    return out


def matrix_model_checks():
    """Exact identities in an eigenstate of a diagonal H (rationals)."""
    En = [sp.Rational(-1, 2), sp.Rational(-1, 8), sp.Rational(1, 3), sp.Rational(2, 1), sp.Rational(7, 2)]
    Hm = sp.diag(*En)
    vals = [sp.Rational(3, 7), sp.Rational(-2, 5), sp.Rational(1, 3), sp.Rational(5, 4), sp.Rational(-1, 6),
            sp.Rational(2, 9), sp.Rational(-3, 8), sp.Rational(4, 11), sp.Rational(1, 2), sp.Rational(-5, 7)]
    it = iter(vals * 3)
    P = sp.zeros(5)
    for i, j in itertools.combinations_with_replacement(range(5), 2):
        P[i, j] = P[j, i] = next(it)
    dmat = sp.Matrix(5, 5, lambda i, j: P[i, j] * (i + 2 * j + 1) + P[j, i] * (j + 2 * i + 1))  # another Hermitian one
    ok = True
    for n in range(5):
        A = Hm - En[n] * sp.eye(5)
        e_n = sp.Matrix([1 if i == n else 0 for i in range(5)])
        ev = lambda M_: (e_n.T * M_ * e_n)[0, 0]  # noqa: E731
        c1 = ev(P * A * P) - sp.Rational(1, 2) * ev(P * (Hm * P - P * Hm) - (Hm * P - P * Hm) * P)
        Y_ = dmat + A
        c2 = ev(Y_**3) - ev(dmat**3) - ev(dmat * A * dmat)
        ok = ok and sp.simplify(c1) == 0 and sp.simplify(c2) == 0
    return ok


def polarization_averages():
    th, ph = sp.symbols("theta phi", real=True)
    kh = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    avg = lambda f: sp.simplify(sp.integrate(sp.integrate(f * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)) / (4 * sp.pi))  # noqa: E731
    T = sp.eye(3) - kh * kh.T
    Lg = kh * kh.T
    Tav = T.applyfunc(avg)
    Lav = Lg.applyfunc(avg)
    okT = sp.simplify(Tav - sp.Rational(2, 3) * sp.eye(3)) == sp.zeros(3)
    okL = sp.simplify(Lav - sp.Rational(1, 3) * sp.eye(3)) == sp.zeros(3)
    return sp.Rational(2, 3) if okT else None, sp.Rational(1, 3) if okL else None, okT and okL


def longitudinal_scalar_identity(sign_A0=-1):
    """F(X) = (1/k^2) X^2/(-X - omega) + sign_A0 * 1/(-X - omega), the longitudinal + scalar kernel (X = H - E_n);
    returns (F, the part proportional to 1/(X + omega) as a residue)."""
    X, k = sp.symbols("X k", positive=True)
    om = sp.sqrt(k**2 + mu**2)
    F = X**2 / (k**2 * (-X - om)) + sign_A0 / (-X - om)
    resid = sp.simplify(sp.limit((X + om) * F, X, -om))  # coefficient of 1/(X + omega)
    poly_part = sp.simplify(sp.cancel(F - resid / (X + om)))
    return F, resid, poly_part, X, k, om


def soft_region():
    """The nabla^2 V coefficients (alpha/pi units, m = 1) of the soft region with the massive Feynman-gauge photon."""
    k = sp.Symbol("k", positive=True)
    alpha = sp.Symbol("alpha", positive=True)
    e2 = 4 * sp.pi * alpha
    om = sp.sqrt(k**2 + mu**2)
    measure = 4 * sp.pi * k**2 / ((2 * sp.pi) ** 3 * 2 * om)  # d^3k/((2pi)^3 2 omega) after the angles
    Tavg, Lavg, ok_pol = polarization_averages()
    # transverse: <P R P>, R = (E - H - omega)^-1 = -sum_j (-(H - E))^j/omega^(j+1); the V-linear term is j = 1:
    # + <P (H - E) P>/omega^2 = (1/2)<[P, [V, P]]>/omega^2 = (1/2)(a.grad)^2 V/omega^2 -> pol avg Tavg nabla^2 V
    j1_T = sp.Rational(1, 2) / om**2
    cT = sp.simplify(e2 * measure * Tavg * j1_T / (alpha / sp.pi))
    # longitudinal + scalar: e^2/(2 omega) <rho^+ F(X) rho>, F = -(X - omega)/k^2 - (mu^2/k^2)/(X + omega)
    F, resid, poly_part, Xs, ks, oms = longitudinal_scalar_identity(-1)
    resid_k = sp.simplify(resid.subs(ks, k))  # = -mu^2/k^2
    # <rho^+ (X + omega)^-1 rho> = <(omega' + d + (H - E))^-1>, j = 3 term: -<Y^3>/omega^4 with <Y^3> = <d (H - E) d>
    # = (1/2)<[d, [V, d]]> = (1/2)(k.grad)^2 V -> angular avg (k^2/3)(1/2) nabla^2 V
    j3 = -(k**2 * Lavg * sp.Rational(1, 2)) / om**4  # Lavg = 1/3 is the average of khat_i khat_j
    cLS = sp.simplify(e2 * measure * resid_k * j3 / (alpha / sp.pi))
    K = sp.Symbol("K", positive=True)
    IT = sp.simplify(sp.integrate(cT, (k, 0, K)))
    ILS = sp.simplify(sp.integrate(cLS, (k, 0, K)))
    # K >> mu: series in mu at fixed K (asinh(a) = ln(a + sqrt(a^2 + 1)) first: SymPy has no asinh series at infinity)
    def asym(expr):
        expr = sp.expand_log(sp.simplify(expr.replace(sp.asinh, lambda a: sp.log(a + sp.sqrt(a**2 + 1)))), force=True)
        s = sp.series(expr, mu, 0, 1).removeO()
        s = sp.expand(sp.expand_log(s, force=True))
        return sp.expand(s.subs({sp.log(mu): lnmu, sp.log(K): lnK}))
    return {"cT": cT, "cLS": cLS, "IT_exact": IT, "ILS_exact": ILS, "IT": asym(IT), "ILS": asym(ILS),
            "resid": resid_k, "poly_part": poly_part, "ok_pol": ok_pol, "Tavg": Tavg, "Lavg": Lavg, "k": k, "K": K}


def gauge_checks():
    """Mode by mode at mu = 0: the longitudinal + scalar kernel has no 1/(X + omega) part (state-independent);
    with the wrong sign for A^0 it has one (negative control)."""
    F, resid, poly_part, X, k, om = longitudinal_scalar_identity(-1)
    target = -(X - om) / k**2 - (mu**2 / k**2) / (X + om)
    ok_identity = sp.simplify(F - target) == 0
    ok_mu0 = sp.simplify(resid.subs(mu, 0)) == 0
    Fw, residw, _, _, _, _ = longitudinal_scalar_identity(+1)
    wrong_fails = sp.simplify(residw.subs(mu, 0)) != 0
    # the polynomial part: -(X - omega)/k^2; <rho^+ X rho> = <d> + k^2/2 = k^2/2 (state-independent)
    ok_poly = sp.simplify(poly_part + (X - om) / k**2) == 0
    return ok_identity, ok_mu0, wrong_fails, ok_poly


def tail():
    """T(Lambda, K): transverse integrand at mu = 0 from Lambda to K; second route: the w-linear term of
    (2/3) int_Lambda^K k dk/(-w - k) times <p (H - E) p> = (1/2) nabla^2 V, for Lambda, K >> w."""
    k, K, Lam, wv = sp.symbols("k K Lambda w", positive=True)
    cT0 = sp.simplify(sp.Rational(1, 3) / k)  # cT at mu = 0 (checked against soft_region below)
    T1 = sp.integrate(cT0, (k, Lam, K))
    T1 = sp.expand(sp.expand_log(T1, force=True)).subs({sp.log(K): lnK, sp.log(Lam): lnLam})
    exact = sp.integrate(k / (-wv - k), (k, Lam, K))
    lin = sp.diff(exact, wv).subs(wv, 0)  # the term linear in w
    lin = sp.expand(sp.expand_log(sp.simplify(lin), force=True)).subs({sp.log(K): lnK, sp.log(Lam): lnLam})
    T2 = sp.expand(sp.Rational(2, 3) * lin * sp.Rational(1, 2))  # (2 alpha/(3 pi)) prefactor -> 2/3 in alpha/pi units
    return T1, T2, cT0, k


def main():
    lines = []
    wr = lines.append
    wr("W5 stage D10 part 5, step 1: one-electron check of R2 (photon mass mu, momentum cutoff K, d = 3) (d10_r2_hydrogen.py)")
    wr("Units: alpha/pi times nabla^2 V per electron, m = 1; mu -> 0 with O(mu) dropped; Lambda << K << m.")
    chk = {}
    # part A
    chk["4a_denominators_Delta_mu"] = denominators_check_mu()
    F1, F2, pole_terms, pi3, prefs = vertex_at_photon_mass()
    chk["3a_1/Q_term_integrates_to_zero"] = all(sp.simplify(t) == 0 for t in pole_terms)
    chk["3b_q_mu_projection_vanishes"] = all(sp.simplify(pi3[n]) == 0 for n in pi3)
    chk["prefactors_as_D1"] = (sp.simplify(prefs[0] + 1) == 0 and sp.simplify(prefs[1] - (2 - eps)) == 0
                               and prefs[2] == sp.Rational(1, 4))
    F1_0 = sp.expand(F1[0])
    F1p = sp.expand(F1[1])
    F20 = sp.expand(F2[0])
    wr("")
    wr("A. The one-loop vertex at photon mass mu (Feynman gauge; D1's Dirac algebra; D = 4 - 2 eps for the UV only):")
    wr(f"   F1(0), unrenormalized = {F1_0}")
    wr(f"   F1'(0) (coefficient of Q = q^2 in F1 - F1(0)) = {F1p}")
    wr(f"   F2(0) = {F20}")
    chk["1_F2(0)_is_1/2_no_ln_mu"] = sp.simplify(F20 - sp.Rational(1, 2)) == 0
    # part B
    dZ2, ok_denS, se_parts = delta_Z2_at_photon_mass()
    chk["4b_denominators_Delta_Sigma"] = ok_denS
    chk["2_Ward_F1(0)=-dZ2"] = sp.simplify(F1_0 + dZ2) == 0
    wr("")
    wr("B. Self-energy at photon mass mu: Sigma = (1/(4 eps)) int dx [a pslash + b] Delta_Sigma^-eps,"
       f" a = {se_parts['a']}, b = {se_parts['b']}, Delta_Sigma = {se_parts['Delta_Sigma']}")
    wr(f"   delta Z2 = dSigma/dpslash on shell = {dZ2};  F1(0) + delta Z2 = {sp.simplify(F1_0 + dZ2)}")
    # D2's reduction: radiative = F1p + kappa/4
    d2 = json.loads((HERE / "d2_h5_se.json").read_text())
    rad = sp.sympify(d2["radiative"], locals={"F1p": sp.Symbol("F1p"), "kappa": sp.Symbol("kappa")})
    V_mu = sp.expand(rad.subs({sp.Symbol("F1p"): F1p, sp.Symbol("kappa"): F20}))
    wr(f"   D2 part 1's static reduction (its JSON: radiative = {d2['radiative']}) at photon mass mu: {V_mu}")
    # part C
    opc = nr_operator_checks()
    chk.update({"6_" + kk: vv for kk, vv in opc.items()})
    chk["6_C2_matrix_model"] = matrix_model_checks()
    soft = soft_region()
    chk["6_C3_polarization_averages_2/3_1/3"] = soft["ok_pol"]
    ok_identity, ok_mu0, wrong_fails, ok_poly = gauge_checks()
    chk["6_C4_longitudinal_scalar_identity"] = ok_identity and ok_poly
    chk["7_mu0_longitudinal_scalar_state_independent"] = ok_mu0
    chk["7_negative_control_wrong_A0_sign_fails"] = wrong_fails
    S = sp.expand(soft["IT"] + soft["ILS"])
    wr("")
    wr("C. Soft region |k| < K, NR electron, massive Feynman-gauge photon (binding << mu << K):")
    wr(f"   transverse integrand {soft['cT']}, integral to K: {soft['IT_exact']}  ->  {soft['IT']}")
    wr(f"   longitudinal + scalar integrand {soft['cLS']} (kernel's resolvent coefficient {soft['resid']}),"
       f" integral to K: {soft['ILS_exact']}  ->  {soft['ILS']}")
    wr(f"   S(mu, K) = {S}")
    # part D
    T1, T2, cT0, kk_ = tail()
    chk["9_tail_two_routes_agree"] = sp.simplify(T1 - T2) == 0
    chk["9_tail_integrand_is_transverse_at_mu0"] = sp.simplify(soft["cT"].subs(mu, 0).subs(soft["k"], kk_) - cT0) == 0
    wr("")
    wr(f"D. Tail Lambda -> K (massless transverse, d = 3): {T1}; second route (w-linear term of the dipole integral): {T2}")
    # assembly
    R2 = sp.expand(V_mu - S + T1)
    chk["8_ln_mu_cancels"] = sp.expand(V_mu - S).coeff(lnmu) == 0 and R2.coeff(lnmu) == 0
    chk["8_ln_K_cancels"] = R2.coeff(lnK) == 0
    above_K = sp.expand(V_mu - S)
    wr("")
    wr(f"Vertex above K: [F1' + F2/4]_mu - S = {above_K}")
    wr(f"R2 = [F1' + F2/4]_mu - S + T = {R2}   (coefficient of (alpha/pi) nabla^2 V; ln Lambda = ln of Lambda/m)")
    # negative controls (not checks of R2; each must differ)
    neg = {
        "transverse_only_soft_part": sp.expand(V_mu - soft["IT"] + T1 - R2),
        "no_F2/4_in_the_vertex": sp.expand(F1p - S + T1 - R2),
    }
    wr("Negative controls (differences from R2; each must be nonzero): "
       + ", ".join(f"{kk}: {vv}" for kk, vv in neg.items()))
    chk["negative_controls_differ"] = all(sp.simplify(vv) != 0 for vv in neg.values())
    ok_w, worst = check_w_rules()
    chk["5_w_integral_rules_numerical"] = ok_w
    wr(f"w-integral rules used: {len(USED_W_INTEGRALS)}; largest deviation from quadrature at mu = 1e-12: {worst:.2e}")
    wr("")
    wr("Checks: " + ", ".join(f"{kk}: {'pass' if vv else 'FAIL'}" for kk, vv in chk.items()))
    wr(f"All checks pass: {all(chk.values())}")
    out = {
        "stage": "D10 part 5, step 1",
        "units": "alpha/pi times nabla^2 V per electron; m = 1; mu -> 0 (O(mu) dropped); Lambda << K << m; "
                 "ln_mu = ln(mu/m), ln_K = ln(K/m), ln_Lambda = ln(Lambda/m)",
        "F1_0_unrenormalized": str(F1_0), "delta_Z2": str(dZ2), "F1p_mu": str(F1p), "F2_0_mu": str(F20),
        "vertex_F1p_plus_F2_over_4_mu": str(V_mu),
        "soft_transverse": str(soft["IT"]), "soft_longitudinal_plus_scalar": str(soft["ILS"]), "soft_S": str(S),
        "vertex_above_K": str(above_K), "tail_T": str(T1), "R2": str(R2),
        "negative_controls": {kk: str(vv) for kk, vv in neg.items()},
        "w_integrals_used": sorted([list(t) for t in USED_W_INTEGRALS]),
        "checks": {kk: bool(vv) for kk, vv in chk.items()}, "all_checks_pass": bool(all(chk.values())),
        "inputs": ["d1_form_factors.py (imported unchanged: traces, projections, prefactors)",
                   "d2_h5_se.json (radiative = F1p + kappa/4, the static reduction)"],
    }
    outdir = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        outdir = pathlib.Path(sys.argv[2])
    (outdir / "d10_r2_hydrogen.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_hydrogen_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
