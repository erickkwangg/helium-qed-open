#!/usr/bin/env python3
"""W5 stage D1 part 2, step 1 (NOTES 45b): the engine for chi of delta H_3, checked on the one-loop vertex.

    python helium/w5/d1_chi_engine.py      # writes d1_chi_engine.json and d1_chi_engine_output.txt

Pushed before its output. No printed value is read: the targets are our own committed D1 form factors
(d1_form_factors.json, a Feynman-parameter route) and D1's own Ward-identity value of F1(0).

The engine is a second route, written for chi (45b), and checked here where its answer is known:
- Dirac algebra in D dimensions by contraction identities, not by D1's index substitution: every contracted pair
  gamma^mu X gamma_mu is removed first by the recursion gamma^mu X a gamma_mu = 2 a X - (gamma^mu X gamma_mu) a,
  with gamma^mu gamma_mu = D (a may be a slashed vector or another indexed gamma); then the trace of slashed vectors
  by the pairing recursion, Tr 1 = 4. Check: against explicit 4 x 4 Dirac matrices at D = 4.
- The loop integral by the hard-region expansion: every electron propagator around the rest momentum t = (1, 0),
  1/((p - k)^2 - 1) = sum_n (2 k.P)^n / (k^2 - 2 k.t)^(n + 1) for p = t + P on shell, so every integral is of the
  on-shell type J(a, b) = int d^Dk/(i pi^(D/2)) [(-k^2)^a (-k^2 + 2 k.t)^b]^-1
                        = Gamma(a + b - D/2) Gamma(D - 2a - b) / (Gamma(b) Gamma(D - a - b)),
  rational in eps once Gamma(1 + eps) is pulled out (D = 4 - 2 eps). For the on-shell vertex the hard region is the
  whole Taylor coefficient, since the soft region is scaleless in dimensional regularization.
- Components along t and transverse: k = (k.t) t + k_perp; a spatial vector e has e.t = 0, so k.e = k_perp.e and
  <(k_perp.e)^(2n)> = (e.e)^n (k_perp^2)^n (2n - 1)!! / prod_{j<n} (D - 1 + 2j), k_perp^2 = k^2 - (k.t)^2.
- Normalization: -ie dGamma^mu = (-ie gamma^nu) iS (-ie gamma^mu) iS (-ie gamma_nu) (-i/k^2), so
  dGamma^mu = -i e^2 int d^Dk/(2pi)^D N^mu/(...) = (alpha/(4 pi)) (4 pi)^eps int_J N^mu/(...), int_J the measure
  d^Dk/(i pi^(D/2)); in units of alpha/pi with (4 pi)^eps Gamma(1 + eps) pulled out: (1/4) int_J/Gamma(1 + eps).
  The constant is computed from the factors in the code, not typed.
- Breit frame: p = E t - (s/2) e_z, p' = E t + (s/2) e_z, E = sqrt(1 + s^2/4), q = p' - p = s e_z, Q = q^2 = -s^2.
  Projections Tr[(p' + 1) X^mu (p + 1) O_mu] with O = gamma_mu, P_mu, q_mu (P = p + p'), solved for
  dGamma^mu = c1 gamma^mu + c2 P^mu/2 + c3 q^mu/2: F1 + F2 = c1, F2 = -c2, c3 = 0 (current conservation).

Checks (all must pass; the JSON records each):
  1. traces against explicit 4 x 4 Dirac matrices at D = 4 on random rational vectors, words with two contracted
     pairs included;
  2. J(a, b) against a direct numerical integration of its one-parameter Feynman form at D = 5.3 (convergent there),
     and J(0, b) against the tadpole Gamma(b - D/2)/Gamma(b);
  3. c3 = 0 at every order kept, and the 1/Q terms of c1, c2 vanish (the projection is singular at q = 0);
  4. F1(Q) - F1(0) and F2(Q), exact in eps, equal D1's committed exact forms (d1_form_factors.json, exact_in_eps)
     at every order in Q computed here;
  5. F1(0) before renormalization equals D1's committed value through eps^0, and -delta Z2 on shell (D1 check 4);
  6. negative controls: a wrong sign of the 2 k.P term, and D = 4 in the contraction identity, each change F2(0).
"""

import json
import pathlib
import random
import sys
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
eps, s, lam = sp.symbols("epsilon s lambda")
D = 4 - 2 * eps
kk, kt, kz = sp.symbols("kk kt kz")  # k.k, k.t, k.e_z
ORDER_Q = 2  # F through Q^2 needs the projections through s^6 (one extra order for the 1/Q of the projection)

# ------------------------------------------------------------------ Clifford algebra in D dimensions
# A word is a tuple of slots: ('v', name) a slashed basis vector, ('i', name) an indexed gamma.
# An element is a dict {word: coefficient}.
BASIS_DOT = {("t", "t"): sp.Integer(1), ("t", "z"): sp.Integer(0), ("z", "z"): sp.Integer(-1),
             ("k", "t"): kt, ("k", "z"): kz, ("k", "k"): kk}


def vdot(a, b):
    key = (a, b) if (a, b) in BASIS_DOT else (b, a)
    return BASIS_DOT[key]


def el_add(acc, el, c=1):
    for w, v in el.items():
        acc[w] = acc.get(w, 0) + c * v
    return acc


@lru_cache(maxsize=None)
def contract_inner(x, dim):
    """gamma^mu X gamma_mu for a word X (no slot of X carries mu); returns a tuple of (word, coefficient)."""
    if len(x) == 0:
        return (((), dim),)
    xp, a = x[:-1], x[-1]
    out = {}
    out[(a,) + xp] = out.get((a,) + xp, 0) + 2
    for w, c in contract_inner(xp, dim):
        out[w + (a,)] = out.get(w + (a,), 0) - c
    return tuple((w, c) for w, c in out.items() if c != 0)


def remove_indices(word, dim):
    """Remove every contracted pair; returns dict {vector-only word: coefficient}."""
    for i, slot in enumerate(word):
        if slot[0] == "i":
            j = word.index(slot, i + 1)
            rot = word[i:] + word[:i]  # cyclic: valid inside a trace
            jj = j - i
            inner, rest = rot[1:jj], rot[jj + 1:]
            out = {}
            for w, c in contract_inner(inner, dim):
                el_add(out, remove_indices(w + rest, dim), c)
            return out
    return {word: sp.Integer(1)}


@lru_cache(maxsize=None)
def trace_vectors(word):
    n = len(word)
    if n == 0:
        return sp.Integer(4)
    if n % 2:
        return sp.Integer(0)
    a, rest = word[0], word[1:]
    tot = 0
    for j, b in enumerate(rest):
        tot += (-1) ** j * vdot(a[1], b[1]) * trace_vectors(rest[:j] + rest[j + 1:])
    return sp.expand(tot)


def trace(word, dim=D):
    return sp.expand(sum(c * trace_vectors(w) for w, c in remove_indices(word, dim).items()))


def trace_element(el, dim=D):
    return sp.expand(sum(c * trace(w, dim) for w, c in el.items()))


def product(*factors):
    """Each factor: dict {word: coefficient}; returns the product element."""
    out = {(): sp.Integer(1)}
    for f in factors:
        new = {}
        for w1, c1 in out.items():
            for w2, c2 in f.items():
                w = w1 + w2
                new[w] = new.get(w, 0) + c1 * c2
        out = new
    return out


def vec(**comp):
    """Slashed vector sum_b comp[b] gamma.b plus an optional mass term m (key 'm')."""
    el = {}
    for b, c in comp.items():
        if c == 0:
            continue
        if b == "m":
            el[()] = el.get((), 0) + c
        else:
            el[(("v", b),)] = el.get((("v", b),), 0) + c
    return el


def gam(name):
    return {(("i", name),): sp.Integer(1)}


# ------------------------------------------------------------------ check 1: against 4 x 4 matrices at D = 4
def dirac4():
    I2, Z2 = sp.eye(2), sp.zeros(2)
    sig = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]
    g0 = sp.Matrix(sp.BlockMatrix([[I2, Z2], [Z2, -I2]]))
    gs = [sp.Matrix(sp.BlockMatrix([[Z2, si], [-si, Z2]])) for si in sig]
    return [g0] + gs


def check_traces_d4(n_cases=5, seed=11):
    rng = random.Random(seed)
    G = dirac4()
    metric = [1, -1, -1, -1]

    def mslash(c):
        return sum((metric[m] * c[m] * G[m] for m in range(4)), sp.zeros(4))

    ok = True
    for case in range(n_cases):
        vecs = {b: [sp.Rational(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(4)] for b in ("t", "z", "k")}
        dots = {}
        for a in vecs:
            for b in vecs:
                dots[(a, b)] = sum(metric[m] * vecs[a][m] * vecs[b][m] for m in range(4))
        # a word with two interleaved contracted pairs and slashed vectors, as in the vertex projection
        names = [rng.choice(["t", "z", "k"]) for _ in range(5)]
        word = (("v", names[0]), ("i", "nu"), ("v", names[1]), ("i", "mu"), ("v", names[2]), ("i", "nu"),
                ("v", names[3]), ("i", "mu"), ("v", names[4]), ("v", names[0]))
        # brute force: sum over mu, nu with the metric
        brute = 0
        for mu in range(4):
            for nu in range(4):
                mats = []
                for sl in word:
                    if sl[0] == "v":
                        mats.append(mslash(vecs[sl[1]]))
                    else:
                        m_ = mu if sl[1] == "mu" else nu
                        mats.append(G[m_])
                prod = sp.eye(4)
                for mm in mats:
                    prod = prod * mm
                brute += metric[mu] * metric[nu] * prod.trace()
        # the same contraction and trace algorithm, with the random vectors' dot products
        ours_num = trace_random(word, dots)
        ok = ok and sp.simplify(ours_num - brute) == 0
    return ok


def trace_random(word, dots):
    """The same algorithm with arbitrary dot products (for check 1 only)."""
    @lru_cache(maxsize=None)
    def tv(w):
        n = len(w)
        if n == 0:
            return sp.Integer(4)
        if n % 2:
            return sp.Integer(0)
        a, rest = w[0], w[1:]
        return sp.expand(sum((-1) ** j * dots[(a[1], b[1])] * tv(rest[:j] + rest[j + 1:]) for j, b in enumerate(rest)))
    return sp.expand(sum(c * tv(w) for w, c in remove_indices(word, sp.Integer(4)).items()))


# ------------------------------------------------------------------ the on-shell integral table
def gamma_ratio(n, c):
    """Gamma(n + c eps)/Gamma(1 + c eps) for integer n, as a rational function of eps."""
    r = sp.Integer(1)
    if n >= 1:
        for j in range(1, n):
            r *= (j + c * eps)
    else:
        for j in range(n, 1):
            r /= (j + c * eps)
    return r


@lru_cache(maxsize=None)
def J(a, b):
    """J(a, b)/Gamma(1 + eps) with D = 4 - 2 eps; zero for b <= 0 (scaleless)."""
    if b <= 0:
        return sp.Integer(0)
    # Gamma(a + b - 2 + eps) Gamma(4 - 2a - b - 2 eps) / (Gamma(b) Gamma(4 - a - b - 2 eps)); Gamma(1 + eps) pulled out
    num = gamma_ratio(a + b - 2, 1) * gamma_ratio(4 - 2 * a - b, -2)
    den = sp.factorial(b - 1) * gamma_ratio(4 - a - b, -2)
    return sp.cancel(num / den)


def check_J_numeric():
    mp.mp.dps = 30
    ok = True
    rows = []
    Dn = mp.mpf("5.3")
    for a, b in [(1, 2), (1, 1), (2, 1), (0, 3)]:
        # J = Gamma(a+b-D/2)/(Gamma(a)Gamma(b)) int_0^1 x^(D-2a-b-1) (1-x)^(a-1) dx (one Feynman parameter)
        if a == 0:
            num = mp.gamma(b - Dn / 2) / mp.gamma(b)
        else:
            integ = mp.quad(lambda x: x ** (Dn - 2 * a - b - 1) * (1 - x) ** (a - 1), [0, 1])
            num = mp.gamma(a + b - Dn / 2) / (mp.gamma(a) * mp.gamma(b)) * integ
        closed = mp.gamma(a + b - Dn / 2) * mp.gamma(Dn - 2 * a - b) / (mp.gamma(b) * mp.gamma(Dn - a - b))
        # and the rational form times Gamma(1 + eps) at eps = (4 - D)/2
        e_val = (4 - Dn) / 2
        rat = complex(J(a, b).subs(eps, sp.Float(str(e_val), 30)).evalf(30))
        rat_full = mp.mpf(rat.real) * mp.gamma(1 + e_val)
        good = (abs(num - closed) < mp.mpf("1e-15") * max(1, abs(closed))
                and abs(rat_full - closed) < mp.mpf("1e-12") * max(1, abs(closed)))
        rows.append({"a": a, "b": b, "D": "5.3", "quadrature": mp.nstr(num, 15), "closed_form": mp.nstr(closed, 15),
                     "rational_times_Gamma": mp.nstr(rat_full, 15), "agree": bool(good)})
        ok = ok and good
    return ok, rows


# ------------------------------------------------------------------ the vertex in the hard region
def series_trunc(expr, order):
    """Truncate a polynomial in lam at lam^order."""
    expr = sp.expand(expr)
    return sum(expr.coeff(lam, n) * lam ** n for n in range(order + 1))


def k_integral(poly, a0, b0):
    """int_J poly(kk, kt, kz) / (kk^a0 * B0^b0), B0 = kk - 2 kt, divided by Gamma(1 + eps).
    poly is a polynomial in kk, kt, kz with other symbols allowed in the coefficients."""
    poly = sp.Poly(sp.expand(poly), kk, kt, kz)
    total = 0
    for (i, j, l), c in poly.terms():
        if l % 2:
            continue
        n = l // 2
        # (k.e_z)^(2n) -> (e.e)^n (kk - kt^2)^n (2n-1)!!/prod (D - 1 + 2m), e.e = -1
        df = sp.Integer(1)
        for m in range(1, 2 * n, 2):
            df *= m
        den = sp.Integer(1)
        for m in range(n):
            den *= (D - 1 + 2 * m)
        red = sp.expand(c * (-1) ** n * df / den * kk ** i * kt ** j * (kk - kt ** 2) ** n)
        # now kt -> (kk - B0)/2: expand in kk and B0 with a placeholder
        B0s = sp.Symbol("B0s")
        red = sp.expand(red.subs(kt, (kk - B0s) / 2))
        pr = sp.Poly(red, kk, B0s)
        for (ii, jj), cc in pr.terms():
            ipow = ii - a0  # power of kk
            bpow = b0 - jj  # power of B0 in the denominator
            # kk^ipow / B0^bpow = (-A)^ipow / (-B)^bpow -> (-1)^(ipow + bpow) A^ipow B^-bpow -> J(-ipow, bpow)
            total += cc * (-1) ** (ipow + bpow) * J(-ipow, bpow)
    return sp.expand(total)


def vertex_projections(order_s, sign_kP=1, dim=D):
    """Projections Pi_O of the hard-region vertex (units alpha/pi, Gamma(1+eps) out) through s^order_s."""
    E = sp.sqrt(1 + lam ** 2 * s ** 2 / 4)
    Es = sp.series(E, lam, 0, order_s + 1).removeO()
    # p = E t - (s/2) z, p' = E t + (s/2) z, each with lam marking the order
    p = {"t": Es, "z": -lam * s / 2}
    pp = {"t": Es, "z": lam * s / 2}
    kP = (Es - 1) * kt - lam * s / 2 * kz      # k.P,  P  = p  - t  (z component -s/2, k.z = kz)
    kPp = (Es - 1) * kt + lam * s / 2 * kz     # k.P', P' = p' - t
    # electron propagator numerators: p - k + 1, p' - k + 1
    Np = vec(t=p["t"], z=p["z"], k=-1, m=1)
    Npp = vec(t=pp["t"], z=pp["z"], k=-1, m=1)
    proj_left = vec(t=pp["t"], z=pp["z"], m=1)   # (p' + 1)
    proj_right = vec(t=p["t"], z=p["z"], m=1)    # (p + 1)
    P_vec = {"t": 2 * Es}                         # P = p + p'
    q_vec = {"z": lam * s}                        # q = p' - p
    # expansion of the two denominators: 1/((p-k)^2-1) = sum_n (2 sign k.P)^n / B0^(n+1)
    out = {}
    for name, O in (("gamma", None), ("P", P_vec), ("q", q_vec)):
        if O is None:
            el = product(proj_left, gam("nu"), Npp, gam("mu"), Np, gam("nu"), proj_right, gam("mu"))
        else:
            el = product(proj_left, gam("nu"), Npp, vec(**O), Np, gam("nu"), proj_right)
        num = trace_element(el, dim)
        num = series_trunc(num, order_s)
        total = 0
        for n1 in range(order_s + 1):
            for n2 in range(order_s + 1 - n1):
                fac = series_trunc(sp.expand((2 * sign_kP * kP) ** n1 * (2 * sign_kP * kPp) ** n2), order_s)
                integrand = series_trunc(sp.expand(num * fac), order_s)
                if integrand == 0:
                    continue
                # 1/(kk * B0^(n1+1) * B0^(n2+1)); the photon 1/k^2 and the measure constant (1/4)
                for o in range(order_s + 1):
                    co = integrand.coeff(lam, o)
                    if co == 0:
                        continue
                    total += lam ** o * k_integral(co, 1, n1 + n2 + 2)
        # constant: dGamma^mu = (1/4) int_J N/(k^2 D' D); 1/(k^2 D' D) -> 1/(kk B0 B0) already in k_integral
        out[name] = sp.expand(sp.Rational(1, 4) * total)
    return out


def basis_projections(order_s):
    """Tr[(p'+1) B_i (p+1) O_j] for B = gamma^mu, P^mu/2, q^mu/2 and O = gamma_mu, P_mu, q_mu."""
    E = sp.sqrt(1 + lam ** 2 * s ** 2 / 4)
    Es = sp.series(E, lam, 0, order_s + 1).removeO()
    pt, pz, ppz = Es, -lam * s / 2, lam * s / 2
    left = vec(t=pt, z=ppz, m=1)
    right = vec(t=pt, z=pz, m=1)
    Pd = {"t": 2 * Es}
    qd = {"z": lam * s}
    PP = 4 * Es ** 2          # P.P
    qq = -lam ** 2 * s ** 2   # q.q
    Pq = 0
    base = trace_element(product(left, right))
    A = {}
    A[("g", "g")] = trace_element(product(left, gam("mu"), right, gam("mu")))
    A[("g", "P")] = trace_element(product(left, vec(**Pd), right))
    A[("g", "q")] = trace_element(product(left, vec(**qd), right))
    A[("P", "g")] = trace_element(product(left, right, vec(**Pd))) / 2
    A[("P", "P")] = PP / 2 * base
    A[("P", "q")] = Pq / 2 * base
    A[("q", "g")] = trace_element(product(left, right, vec(**qd))) / 2
    A[("q", "P")] = Pq / 2 * base
    A[("q", "q")] = qq / 2 * base
    return {k: series_trunc(sp.expand(v), order_s + 2) for k, v in A.items()}


def solve_form_factors(order_s, sign_kP=1, dim=D):
    Pi = vertex_projections(order_s, sign_kP, dim)
    A = basis_projections(order_s)
    names = ("g", "P", "q")
    Am = sp.Matrix(3, 3, lambda i, j: A[(names[i], names[j])])
    Piv = sp.Matrix(1, 3, [Pi["gamma"], Pi["P"], Pi["q"]])
    # c A = Pi  ->  c = Pi A^-1; work with lam = 1 after collecting by powers of s
    Am1 = Am.subs(lam, 1)
    Piv1 = Piv.subs(lam, 1)
    c = (Piv1 * Am1.inv())
    c = [sp.simplify(ci) for ci in c]
    return c, Pi, A


def series_in_Q(expr, nmax):
    """expr(s) -> dict {n: coefficient of Q^n}, Q = -s^2; also returns the negative and odd parts (must vanish)."""
    ser = sp.series(sp.simplify(expr), s, 0, 2 * nmax + 1).removeO()
    ser = sp.expand(ser)
    coeffs = {}
    bad = []
    for pw in range(-4, 2 * nmax + 1):
        cpw = sp.simplify(ser.coeff(s, pw))
        if cpw == 0:
            continue
        if pw < 0 or pw % 2:
            bad.append((pw, cpw))
        else:
            coeffs[pw // 2] = sp.simplify(cpw * (-1) ** (pw // 2))
    return coeffs, bad


def main():
    checks = {}
    t0 = __import__("time").time()
    checks["1_traces_vs_4x4_matrices"] = check_traces_d4()
    okJ, rowsJ = check_J_numeric()
    checks["2_J_closed_form_numeric"] = okJ

    order_s = 2 * ORDER_Q + 2
    c, Pi, A = solve_form_factors(order_s)
    c1, c2, c3 = c
    F2 = -c2
    F1 = c1 + c2
    nQ = ORDER_Q
    F1c, badF1 = series_in_Q(F1, nQ)
    F2c, badF2 = series_in_Q(F2, nQ)
    c3c, badc3 = series_in_Q(c3, nQ)
    checks["3_c3_vanishes_and_no_1/Q"] = (all(sp.simplify(v) == 0 for v in c3c.values()) and not badc3
                                          and not badF1 and not badF2)

    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    ex = d1["exact_in_eps"]
    rows = {}
    ok4 = True
    for n in range(1, nQ + 1):
        ours = sp.simplify(F1c.get(n, 0))
        theirs = sp.sympify(ex["F1"][f"Q^{n}"], locals={"epsilon": eps})
        eq = sp.simplify(ours - theirs) == 0
        rows[f"F1_Q^{n}"] = {"ours": str(sp.factor(ours)), "D1": str(sp.factor(theirs)), "equal": bool(eq)}
        ok4 = ok4 and eq
    for n in range(0, nQ + 1):
        ours = sp.simplify(F2c.get(n, 0))
        theirs = sp.sympify(ex["F2"][f"Q^{n}"], locals={"epsilon": eps})
        eq = sp.simplify(ours - theirs) == 0
        rows[f"F2_Q^{n}"] = {"ours": str(sp.factor(ours)), "D1": str(sp.factor(theirs)), "equal": bool(eq)}
        ok4 = ok4 and eq
    checks["4_F1_F2_equal_D1_exact_in_eps"] = ok4

    F10 = sp.simplify(F1c.get(0, 0))
    F10_laurent = sp.series(F10, eps, 0, 1).removeO()
    d1_F10 = sp.sympify(d1["F1_0_unrenormalized"], locals={"epsilon": eps})
    dZ2 = -(sp.Rational(3, 4) / eps + 1)  # D1's check 4: Z2 = 1 - (alpha/(4 pi))(3/eps + 4), in alpha/pi
    checks["5_F1(0)_unrenormalized_equals_D1_and_-dZ2"] = (sp.simplify(F10_laurent - d1_F10) == 0
                                                          and sp.simplify(F10_laurent + dZ2) == 0)

    # negative controls (lowest order only, to keep them cheap): F2(0) must change
    cw, _, _ = solve_form_factors(2, sign_kP=-1)
    F2w, _ = series_in_Q(-cw[1], 0)
    c4, _, _ = solve_form_factors(2, dim=sp.Integer(4))
    F2_4, _ = series_in_Q(-c4[1], 0)
    target = sp.sympify(ex["F2"]["Q^0"], locals={"epsilon": eps})
    ctrl = {"wrong_sign_of_2kP": str(sp.factor(F2w.get(0, 0))), "D=4_in_contractions": str(sp.factor(F2_4.get(0, 0)))}
    checks["6_negative_controls_change_F2(0)"] = (sp.simplify(F2w.get(0, 0) - target) != 0
                                                  and sp.simplify(F2_4.get(0, 0) - target) != 0)

    out = {
        "stage": "W5 D1 part 2, step 1 (NOTES 45b): the engine for chi, checked on the one-loop vertex",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out per loop; m = 1; Q = q^2 (Lorentz)",
        "method": "hard-region expansion around t = (1, 0); on-shell integrals J(a, b); D-dimensional traces by "
                  "contraction identities; Breit frame; projections on gamma^mu, P^mu, q^mu",
        "F1_minus_F1_0_exact": {f"Q^{n}": str(sp.factor(F1c.get(n, 0))) for n in range(1, nQ + 1)},
        "F2_exact": {f"Q^{n}": str(sp.factor(F2c.get(n, 0))) for n in range(0, nQ + 1)},
        "F1_0_unrenormalized_exact": str(sp.factor(F10)),
        "F1_0_unrenormalized_through_eps0": str(F10_laurent),
        "comparison_with_D1": rows,
        "J_numeric_rows": rowsJ,
        "negative_controls_F2(0)": ctrl,
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_form_factors.json (D1 part 1, our own; exact_in_eps and F1_0_unrenormalized)"],
        "seconds": round(__import__("time").time() - t0, 1),
    }
    (HERE / "d1_chi_engine.json").write_text(json.dumps({k: v for k, v in out.items() if k != "seconds"},
                                                        indent=1, sort_keys=True) + "\n")
    lines = ["W5 stage D1 part 2, step 1: the engine for chi, checked on the one-loop vertex (NOTES 45b)",
             "Units: " + out["units"], ""]
    for k, v in rows.items():
        lines.append(f"  {k}: ours {v['ours']}   D1 {v['D1']}   equal: {v['equal']}")
    lines.append(f"  F1(0) unrenormalized: {out['F1_0_unrenormalized_exact']}  (through eps^0: {F10_laurent})")
    lines.append("  J(a, b) numerically at D = 5.3: " + ", ".join(f"({r['a']},{r['b']}) {r['agree']}" for r in rowsJ))
    lines.append(f"  negative controls, F2(0): {ctrl}  (target {target})")
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    (HERE / "d1_chi_engine_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"({out['seconds']} s)")
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
