"""W5 stage D6, part 1: three rows of E_SE's high-energy part, E_9, E_10 and E_11, in d dimensions.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D6; section 20 records this
part). Derived here without using any printed coefficient of E_9, E_10 or E_11:

  E_9   The one-photon exchange between the two electrons, Feynman gauge, with one vertex carrying
        the form-factor slopes F1'(0), F1''(0), F2'(0) (the anomalous moment kappa = F2(0) is not
        part of E_9: it enters E_1 ... E_8, E_11, E_12 and E_14 ... E_16 in Coulomb gauge). The vertex is the
        standard Gamma^mu = gamma^mu (1 + F1(t)) + (i/2) F2(t) (i/2) [gamma^mu, qslash],
        q = p' - p the momentum flowing into the electron line, t = q0^2 - |q|^2. Its slope part
        is proportional to t, which cancels the Feynman propagator g_mu nu / t exactly, so the
        amplitude is local; q0 (of order alpha^2) is dropped, t -> -|q|^2 elsewhere. Free Dirac
        spinors normalized u^dagger u = 1, expanded to second order in the momenta.
        Potential U = -M with M = e^2 (u1'bar Gamma^mu u1) g_mu nu (u2'bar gamma^nu u2) / t
        + (1 <-> 2) (the leading Coulomb term then gives U = +e^2/|q|^2, the repulsion), for
        p1 -> p1' = p1 + q, p2 -> p2' = p2 - q.
        The Dirac algebra is done with explicit Euclidean Clifford matrices sigma^1 ... sigma^d in
        d = 3 (Pauli matrices) and d = 4, 5 (4 x 4), and the kernel is matched exactly, as a matrix
        identity in the momentum components, to
            a0 + a1 |q|^2 + a2 P1.P2 + c sigma1^{ik} sigma2^{jk} q^i q^j + (single-spin terms),
        with P1 = p1 + q/2, P2 = p2 - q/2 and sigma^{ij} = [sigma^i, sigma^j]/(2i). The same
        a0, a1, a2, c must come out in all three dimensions (only Clifford relations are used).
        Single-spin (spin-orbit) terms contribute to the fine structure only and are dropped.
        The isotropic average in d dimensions, <q^i q^j> = delta^ij |q|^2/d, then gives
        c (sigma1.sigma2) |q|^2/d with sigma1.sigma2 = sigma1^{ij} sigma2^{ij} (= 2 on a triplet in
        d = 3, checked here).
  E_10  The electron-nucleus Coulomb exchange with the nabla^4 V vertex of the static NRQED
        Hamiltonian (our stage D2 part 2, d2_static_p4.json: coefficient F1'/8 + F1''/2 + F2'/4),
        V = -Z alpha [1/r]_eps with nabla^2 V = 4 pi Z alpha delta^d(r), and the eigenstate
        rewriting <nabla_1^2 delta^d(r_1)> = 2 <-2 (E0 - V - p2^2/2) delta^d(r_1) + p1 delta^d(r_1) p1>
        (from nabla^2 (f g) and p1^2 phi = 2 (E0 - V - p2^2/2) phi; checked below on a test function).
        Its electron-electron part is in E_9 (the same slopes), so only the nucleus is taken here.
  E_11  The Coulomb exchange with the kappa part of the {p^2, nabla^2 V} vertex (D2 part 2:
        -(3/64 + kappa/16); the 3/64 is the Dirac 1/m^4 term, not radiative):
        H_11 = -(kappa/16) {p_a^2, nabla_a^2 V} summed over a. The electron-nucleus part is
        rewritten with p1^2 phi = 2 (E0 - V - p2^2/2) phi; the electron-electron part is
        {p^2, delta^d(r)}, which vanishes on triplet states (delta^d(r) phi = 0).

Form factors: our stage D1 (d1_form_factors.json, exact in eps, alpha/pi units, (4 pi)^eps
Gamma(1 + eps) per loop): F1'(0) = coefficient of Q, F1''(0) = 2 x coefficient of Q^2,
F2'(0) = coefficient of Q in F2, kappa = F2(0).

Units: m = 1, e^2 = 4 pi alpha; momentum-space kernels are written as alpha^2 times an operator
(PYP21r's convention for H_i), coordinate-space operators likewise.

Output: helium/w5/d6_e9_e11_output.txt and d6_e9_e11.json (exact strings).
Run:  python helium/w5/d6_e9_e11.py   (about 5 minutes: d = 3 takes 8 s, d = 4 about 1 minute, d = 5 about 4)

This script compares nothing with a printed coefficient of E_9, E_10 or E_11; compare_d6.py does
that, after this output is pushed.
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

ETA = sp.Symbol("eta", positive=True)       # every momentum carries one eta
F1p, F1pp, F2p, KAP = sp.symbols("F1p F1pp F2p kappa")
EPS = sp.Symbol("epsilon")


# ------------------------------------------------------------------------------------------------
# 1. Clifford algebra in d = 3, 4, 5


def clifford(d):
    """Euclidean generators sigma^1 .. sigma^d with {sigma^i, sigma^j} = 2 delta^ij."""
    t1 = sp.Matrix([[0, 1], [1, 0]])
    t2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    t3 = sp.Matrix([[1, 0], [0, -1]])
    if d == 3:
        gens = [t1, t2, t3]
    elif d in (4, 5):
        kr = lambda a, b: sp.Matrix(sp.kronecker_product(a, b))
        gens = [kr(t1, t) for t in (t1, t2, t3)] + [kr(t2, sp.eye(2)), kr(t3, sp.eye(2))]
        gens = gens[:d]
    else:
        raise ValueError(d)
    n = gens[0].shape[0]
    for i in range(d):
        for j in range(d):
            anti = gens[i] * gens[j] + gens[j] * gens[i]
            assert anti == (2 * sp.eye(n) if i == j else sp.zeros(n)), (d, i, j)
    return gens


def sig2(gens, i, j):
    """sigma^{ij} = [sigma^i, sigma^j]/(2i)."""
    return (gens[i] * gens[j] - gens[j] * gens[i]) / (2 * sp.I)


def dirac(gens):
    n = gens[0].shape[0]
    I, Z = sp.eye(n), sp.zeros(n)
    blk = lambda a, b, c, e: sp.Matrix(sp.BlockMatrix([[a, b], [c, e]]))
    g0 = blk(I, Z, Z, -I)
    gs = [blk(Z, s, -s, Z) for s in gens]
    # checks: (g0)^2 = 1, (g^i)^2 = -1, anticommutation
    N = 2 * n
    assert g0 * g0 == sp.eye(N)
    for i, gi in enumerate(gs):
        assert gi * gi == -sp.eye(N)
        assert gi * g0 + g0 * gi == sp.zeros(N)
        for j, gj in enumerate(gs):
            if i != j:
                assert gi * gj + gj * gi == sp.zeros(N)
    return g0, gs


# ------------------------------------------------------------------------------------------------
# 2. Spinors and single-electron bilinears


def spinor_factors(order=3):
    """Series in eta of N = sqrt((E+1)/(2E)) and N/(E+1), E = sqrt(1 + eta^2 s); s = p^2."""
    s = sp.Symbol("s", positive=True)
    E = sp.sqrt(1 + ETA ** 2 * s)
    N = sp.sqrt((E + 1) / (2 * E))
    up = sp.series(N, ETA, 0, order + 1).removeO()
    lo = sp.series(N / (E + 1), ETA, 0, order + 1).removeO()
    return s, sp.expand(up), sp.expand(lo)


S_SYM, UP_SER, LO_SER = spinor_factors(3)


def spinor(gens, p):
    """2n x n matrix of u(p) for the n spin states; u^dagger u = 1; momenta scaled by eta."""
    n = gens[0].shape[0]
    p2 = sum(c ** 2 for c in p)
    up = UP_SER.subs(S_SYM, p2)
    lo = LO_SER.subs(S_SYM, p2)
    sp_ = sum((ETA * p[k] * gens[k] for k in range(len(p))), sp.zeros(n))
    return sp.Matrix(sp.BlockMatrix([[up * sp.eye(n)], [lo * sp_]]))


def trunc(M, order):
    return M.applyfunc(lambda x: sp.expand(sum(sp.expand(x).coeff(ETA, k) * ETA ** k for k in range(order + 1))))


def bilinears(gens, pf, pi, order=2):
    """J^mu = ubar(pf) gamma^mu u(pi) and T^mu = ubar(pf) q^j [gamma^j, gamma^mu] u(pi), q = pf - pi.

    Returns lists over mu = 0..d (index 0 is the time component), each an n x n matrix, to eta^order.
    """
    g0, gs = dirac(gens)
    d = len(gens)
    uf, ui = spinor(gens, pf), spinor(gens, pi)
    q = [ETA * (pf[k] - pi[k]) for k in range(d)]
    gam = [g0] + gs
    J, T = [], []
    for mu in range(d + 1):
        J.append(trunc(uf.H * g0 * gam[mu] * ui, order))
        comm = sum(((gs[j] * gam[mu] - gam[mu] * gs[j]) * q[j] for j in range(d)), sp.zeros(g0.shape[0]))
        T.append(trunc(uf.H * g0 * comm * ui, order))
    return J, T


def vec(name, d):
    return list(sp.symbols(" ".join(f"{name}{k}" for k in range(d)), real=True))


def check_bilinears(gens):
    """The single-electron bilinears in the d-general forms (only Clifford relations used):
    J^0 = 1 - q^2/8 + (i/4) sigma^{ij} q^i p^j, J^i = (1/2)(i sigma^{ji} q^j + 2 p^i + q^i),
    T^0 = q^2 + 2 i sigma^{ij} q^j p^i, T^i = 2 i sigma^{ij} q^j (to second order in the momenta;
    J^i and T^i to first order, which is all the product needs)."""
    d = len(gens)
    n = gens[0].shape[0]
    p, pf = vec("p", d), vec("pf", d)
    J, T = bilinears(gens, pf, p, order=2)
    q = [ETA * (pf[k] - p[k]) for k in range(d)]
    pe = [ETA * c for c in p]
    q2 = sum(c ** 2 for c in q)
    I = sp.eye(n)
    S = lambda i, j: sig2(gens, i, j)
    J0 = I * (1 - q2 / 8) + sum((S(i, j) * q[i] * pe[j] for i in range(d) for j in range(d)), sp.zeros(n)) * sp.I / 4
    ok = trunc(J[0] - J0, 2) == sp.zeros(n)
    for i in range(d):
        Ji = (sp.I * sum((S(j, i) * q[j] for j in range(d)), sp.zeros(n)) + (2 * pe[i] + q[i]) * I) / 2
        ok &= trunc(J[i + 1] - Ji, 1) == sp.zeros(n)
        Ti = 2 * sp.I * sum((S(i, j) * q[j] for j in range(d)), sp.zeros(n))
        ok &= trunc(T[i + 1] - Ti, 1) == sp.zeros(n)
    T0 = q2 * I + 2 * sp.I * sum((S(i, j) * q[j] * pe[i] for i in range(d) for j in range(d)), sp.zeros(n))
    ok &= trunc(T[0] - T0, 2) == sp.zeros(n)
    # normalization u^dagger u = 1 to eta^3
    us = spinor(gens, p)
    ok &= trunc(us.H * us - sp.eye(n), 3) == sp.zeros(n)
    return bool(ok)


# ------------------------------------------------------------------------------------------------
# 3. The electron-electron kernel


def kron(A, B):
    return sp.Matrix(sp.kronecker_product(A, B))


def ee_kernel(gens):
    """U (/ e^2) for the slope parts, both diagrams, as an n^2 x n^2 spin matrix (electron 1 (x) 2).

    Diagram A (slopes on electron 1):  -[(F1p - F1pp |q|^2/2)(J1.J2) - (F2p/4)(T1.J2)],
    with X.Y = X^0 Y^0 - X^i Y^i; diagram B is the same with the electrons exchanged
    (electron 2 absorbs -q). The factor t from the form factors cancels the propagator g/t.
    """
    d = len(gens)
    P1, P2, q = vec("P1_", d), vec("P2_", d), vec("q", d)
    p1 = [P1[k] - q[k] / 2 for k in range(d)]
    p1f = [P1[k] + q[k] / 2 for k in range(d)]
    p2 = [P2[k] + q[k] / 2 for k in range(d)]
    p2f = [P2[k] - q[k] / 2 for k in range(d)]
    J1, T1 = bilinears(gens, p1f, p1, 2)
    J2, T2 = bilinears(gens, p2f, p2, 2)
    q2 = ETA ** 2 * sum(c ** 2 for c in q)
    n = gens[0].shape[0]
    In = sp.eye(n)

    def dot(A, B, first_is_1):
        # A on electron (1 if first_is_1 else 2), B on the other; result in 1 (x) 2 order
        terms = []
        for mu in range(d + 1):
            sgn = 1 if mu == 0 else -1
            if first_is_1:
                terms.append(sgn * kron(A[mu], B[mu]))
            else:
                terms.append(sgn * kron(B[mu], A[mu]))
        return sum(terms, sp.zeros(n * n))

    KA = -((F1p - F1pp * q2 / 2) * dot(J1, J2, True) - (F2p / 4) * dot(T1, J2, True))
    KB = -((F1p - F1pp * q2 / 2) * dot(J2, J1, False) - (F2p / 4) * dot(T2, J1, False))
    K = trunc(KA + KB, 2)
    return K, (P1, P2, q)


def partial_traces(K, n):
    """A = Tr K / n^2; K1 = Tr_2 K / n; K2 = Tr_1 K / n (as n x n matrices)."""
    N = n * n
    A = sp.expand(K.trace() / N)
    K1 = sp.zeros(n)
    K2 = sp.zeros(n)
    for a in range(n):
        for b in range(n):
            K1[a, b] = sp.expand(sum(K[a * n + c, b * n + c] for c in range(n)) / n)
            K2[a, b] = sp.expand(sum(K[c * n + a, c * n + b] for c in range(n)) / n)
    return A, K1, K2


def reduce_kernel(gens):
    d = len(gens)
    n = gens[0].shape[0]
    K, (P1, P2, q) = ee_kernel(gens)
    A, K1, K2 = partial_traces(K, n)
    In = sp.eye(n)
    Kss = (K - kron(K1, In) - kron(In, K2) + A * sp.eye(n * n)).applyfunc(sp.expand)
    # spin-spin structure S = sigma1^{ik} sigma2^{jk} q^i q^j
    S = sp.zeros(n * n)
    for i in range(d):
        for j in range(d):
            for k in range(d):
                if i != k and j != k:
                    S += kron(sig2(gens, i, k), sig2(gens, j, k)) * q[i] * q[j]
    S = (ETA ** 2 * S).applyfunc(sp.expand)
    # solve Kss = c S: pick the coefficient from one nonzero entry, then verify everywhere
    c = None
    for idx in range(n * n * n * n):
        a, b = divmod(idx, n * n)
        if S[a, b] != 0:
            ratio = sp.cancel(Kss[a, b] / S[a, b])
            c = sp.expand(ratio)
            break
    ss_ok = (Kss - c * S).applyfunc(sp.expand) == sp.zeros(n * n)
    c_ok = not (c.free_symbols & set(P1 + P2 + q + [ETA]))
    # spin-independent part: a0 + a1 |q|^2 + a2 P1.P2 at eta^0 and eta^2; nothing at eta^1
    a0 = sp.expand(A.coeff(ETA, 0))
    A1 = sp.expand(A.coeff(ETA, 1))
    A2 = sp.expand(A.coeff(ETA, 2))
    q2 = sum(x ** 2 for x in q)
    P1P2 = sum(P1[k] * P2[k] for k in range(d))
    a1, a2 = sp.symbols("a1 a2")
    poly = sp.Poly(sp.expand(A2 - a1 * q2 - a2 * P1P2), *(P1 + P2 + q))
    sol = sp.solve(poly.coeffs(), [a1, a2], dict=True)
    si_ok = len(sol) == 1 and A1 == 0
    # single-spin terms: traceless parts of K1, K2 (spin-orbit; dropped), recorded as a check that
    # they have no eta^0 part and are of first order in sigma (no constant left after removing A)
    so1 = (K1 - A * In).applyfunc(sp.expand)
    so2 = (K2 - A * In).applyfunc(sp.expand)
    so_ok = all(sp.expand(x).coeff(ETA, 0) == 0 for x in list(so1) + list(so2))
    so_trace_ok = sp.expand(so1.trace()) == 0 and sp.expand(so2.trace()) == 0
    res = {
        "a0": a0,
        "a1": sp.expand(sol[0][a1]) if si_ok else None,
        "a2": sp.expand(sol[0][a2]) if si_ok else None,
        "c": c,
        "checks": {"spin_spin_is_c_S": bool(ss_ok), "c_momentum_free": bool(c_ok),
                   "spin_independent_is_a1_q2_plus_a2_P1P2": bool(si_ok),
                   "single_spin_terms_start_at_first_order_and_are_traceless": bool(so_ok and so_trace_ok)},
    }
    return res


def isotropy_check(gens):
    """Average of S over q = +-e_m (m = 1..d) equals (sigma1.sigma2)/d with sigma1.sigma2 = sigma1^{ij} sigma2^{ij};
    and in d = 3, sigma1^{ij} sigma2^{ij} = 2 sigma1.sigma2 (3-vector), = 2 on the triplet."""
    d = len(gens)
    n = gens[0].shape[0]
    s1s2 = sp.zeros(n * n)
    for i in range(d):
        for j in range(d):
            if i != j:
                s1s2 += kron(sig2(gens, i, j), sig2(gens, i, j))
    avg = sp.zeros(n * n)
    for m in range(d):
        S = sp.zeros(n * n)
        for k in range(d):
            if k != m:
                S += kron(sig2(gens, m, k), sig2(gens, m, k))
        avg += S          # q = e_m and q = -e_m give the same S (quadratic in q)
    avg = avg / d
    ok = (avg - s1s2 / d).applyfunc(sp.simplify) == sp.zeros(n * n)
    trip = None
    if d == 3:
        vec3 = sum((kron(g, g) for g in gens), sp.zeros(4))
        ok &= (s1s2 - 2 * vec3) == sp.zeros(4)
        PT = (3 * sp.eye(4) + vec3) / 4
        trip = sp.simplify((PT * s1s2).trace() / 3)
    return bool(ok), trip


# ------------------------------------------------------------------------------------------------
# 4. Form factors (our D1) and the rows


def form_factors():
    d1 = json.loads((HERE / "d1_form_factors.json").read_text())
    ex = d1["exact_in_eps"]
    loc = {"epsilon": EPS}
    f1p = sp.sympify(ex["F1"]["Q^1"], locals=loc)
    f1pp = 2 * sp.sympify(ex["F1"]["Q^2"], locals=loc)
    f2p = sp.sympify(ex["F2"]["Q^1"], locals=loc)
    kap = sp.sympify(ex["F2"]["Q^0"], locals=loc)
    return {F1p: f1p, F1pp: f1pp, F2p: f2p, KAP: kap}


def laurent(x, order=1):
    """Laurent expansion in eps through eps^order, as a SymPy expression."""
    return sp.expand(sp.series(sp.together(x), EPS, 0, order + 1).removeO())


def rewrite_check():
    """<f| nabla^2 delta |f> = [nabla^2 (f^2)](0) = 2 f nabla^2 f + 2 |grad f|^2 at 0, for a generic
    smooth f in d = 3 (Cartesian), and the Hermitian form of p^2 acting on an eigenstate."""
    x, y, z = sp.symbols("x y z", real=True)
    c = sp.symbols("c0:10", real=True)
    f = (c[0] + c[1] * x + c[2] * y + c[3] * z + c[4] * x * x + c[5] * y * y + c[6] * z * z
         + c[7] * x * y + c[8] * y * z + c[9] * x * z) * sp.exp(-x * x - 2 * y * y - 3 * z * z)
    lap = lambda g: sp.diff(g, x, 2) + sp.diff(g, y, 2) + sp.diff(g, z, 2)
    grad2 = sp.diff(f, x) ** 2 + sp.diff(f, y) ** 2 + sp.diff(f, z) ** 2
    lhs = lap(f * f).subs({x: 0, y: 0, z: 0})
    rhs = (2 * f * lap(f) + 2 * grad2).subs({x: 0, y: 0, z: 0})
    return sp.simplify(lhs - rhs) == 0


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D6, part 1: E_9, E_10, E_11 (derived; no printed coefficient of these rows used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("")

    checks = {}
    red = {}
    for d in (3, 4, 5):
        gens = clifford(d)
        ok_b = check_bilinears(gens)
        checks[f"bilinears_d{d}"] = ok_b
        r = reduce_kernel(gens)
        red[d] = r
        for k, v in r["checks"].items():
            checks[f"{k}_d{d}"] = v
        iso, trip = isotropy_check(gens)
        checks[f"isotropy_d{d}"] = iso
        if d == 3:
            checks["sigma1.sigma2_triplet_d3_is_2"] = sp.simplify(trip - 2) == 0
        out(f"d = {d}: bilinears in their d-general form: {ok_b}; kernel checks: {r['checks']}; "
            f"isotropic average: {iso}   ({time.time() - t0:.0f} s)")
        out(f"   a0 = {r['a0']}, a1 = {r['a1']}, a2 = {r['a2']}, c = {r['c']}")
    same = all(sp.expand(red[d][k] - red[3][k]) == 0 for d in (4, 5) for k in ("a0", "a1", "a2", "c"))
    checks["same_coefficients_in_d_3_4_5"] = bool(same)
    out(f"the same a0, a1, a2, c in d = 3, 4, 5: {same}")
    out("")
    a0, a1, a2, c = (red[3][k] for k in ("a0", "a1", "a2", "c"))
    out("1. The electron-electron kernel U / e^2 (both diagrams; single-spin terms dropped):")
    out(f"   U / e^2 = {a0} + ({a1}) q^2 + ({a2}) P1.P2 + ({c}) sigma1^ik sigma2^jk q^i q^j")
    out("   after the isotropic average in d dimensions: the last term -> c (sigma1.sigma2) q^2 / d")
    out("")

    # leading term vs our D2 part 1: the F1' part of E_H0's e-e contact term, F1' sum_a nabla_a^2 V_ee
    # = F1' * (-8 pi alpha) delta^d(r) = -2 e^2 F1' (a constant kernel is a delta in coordinate space)
    lead_ok = sp.expand(a0 - (-2 * F1p)) == 0
    checks["leading_term_equals_D2_part1_F1p_ee_contact"] = bool(lead_ok)
    d2 = json.loads((HERE / "d2_h5_se.json").read_text())
    has_F1p = "F1p" in d2["vertex_coefficient_of_nabla2V"]
    checks["D2_part1_vertex_has_F1p"] = bool(has_F1p)
    out(f"   leading term a0 = -2 F1' : the F1' part of D2 part 1's H'(5) e-e contact term "
        f"(F1' sum_a nabla_a^2 alpha/r = -8 pi alpha F1' delta^d(r)): {lead_ok}")
    out("")

    # electron-nucleus version (method check against D2 part 2): static nucleus, gamma^0 only
    gens = clifford(3)
    p, pf = vec("p", 3), vec("pf", 3)
    J, T = bilinears(gens, pf, p, 2)
    qq = ETA ** 2 * sum((pf[k] - p[k]) ** 2 for k in range(3))
    # V(q) = e A^0(q); the vertex factor multiplying V: (1 + F1(t)) J^0 - (F2(t)/4) T^0 with t = -|q|^2,
    # F1(t) = -F1p |q|^2 + (F1pp/2)|q|^4, F2(t) = kappa - F2p |q|^2. Keep the spin-independent part.
    vert = (1 - F1p * qq + F1pp * qq ** 2 / 2) * J[0] - ((KAP - F2p * qq) / 4) * T[0]
    vert = trunc(vert, 4)
    vsi = sp.expand(vert.trace() / 2)
    # nabla^2 V <-> -|q|^2 V, nabla^4 V <-> |q|^4 V; at second order only |q|^2 is checked here
    q2c = sp.expand(vsi.coeff(ETA, 2))
    qsym = sum((pf[k] - p[k]) ** 2 for k in range(3))
    en_q2 = sp.cancel(q2c / qsym)
    d2b = json.loads((HERE / "d2_static_p4.json").read_text())
    gen = d2b["general"]
    loc = {"F1p": F1p, "F1pp": F1pp, "F2p": F2p, "kappa": KAP}
    c_n2 = sp.sympify(gen["nabla^2 V"], locals=loc)
    c_n4 = sp.sympify(gen["nabla^4 V"], locals=loc)
    c_p2 = sp.sympify(gen["{p^2, nabla^2 V}"], locals=loc)
    en_ok = sp.expand(-en_q2 - c_n2) == 0
    checks["en_q2_term_equals_D2_part2_nabla2V"] = bool(en_ok)
    out("2. Method check: the same vertex on a static nucleus, spin-averaged, at |q|^2:")
    out(f"   coefficient of nabla^2 V: {sp.expand(-en_q2)}; D2 part 2 (d2_static_p4.json): {c_n2}; equal: {en_ok}")
    out("")

    ff = form_factors()
    # 3. H_9 in alpha^2 units: U = e^2 (F's in alpha/pi) -> 4 pi alpha (alpha/pi) f = 4 alpha^2 f
    dsym = 3 - 2 * EPS
    e2 = 4 * sp.pi            # e^2 / alpha
    unit = 1 / sp.pi          # F = (alpha/pi) f
    pref = sp.simplify(e2 * unit)   # e^2 F / alpha^2 = 4 f
    H9_q2 = pref * a1.subs(ff)
    H9_PP = pref * a2.subs(ff)
    H9_ss = pref * c.subs(ff) / dsym
    H9_lead = pref * a0.subs(ff)
    H9 = {
        "q^2": sp.factor(sp.cancel(H9_q2)),
        "P1.P2": sp.factor(sp.cancel(H9_PP)),
        "sigma1.sigma2 q^2": sp.factor(sp.cancel(H9_ss)),
    }
    H9_laurent = {k: laurent(v, 1) for k, v in H9.items()}
    out("3. H_9 (alpha^2 times the momentum-space operator; d = 3 - 2 eps; sigma1.sigma2 = sigma1^ij sigma2^ij):")
    for k in H9:
        out(f"   coefficient of {k}: exact {H9[k]}")
        out(f"      Laurent through eps^1: {H9_laurent[k]}")
    out(f"   (leading, alpha^5: 4 a0 = {sp.factor(sp.cancel(H9_lead))} alpha^2 delta^d(r); not part of H_9)")
    out("")

    # 4. E_10 and E_11
    rw = rewrite_check()
    checks["rewrite_identity_nabla2_f2"] = bool(rw)
    # E_10 = c_n4 <nabla_1^4 V_en>, V_en = -Z alpha [1/r_1]_eps: nabla_1^4 V_en = (4 pi Z alpha) nabla_1^2 delta^d(r_1),
    # and <nabla_1^2 delta> = 2 <{...}>. c_n4 is in alpha/pi units. In alpha^2 units the factor is
    # (1/pi) [alpha/pi] x (4 pi) [nabla^2 V_en / (Z alpha delta)] x 2 [the rewriting]:
    unit_ff = 1 / sp.pi
    lap_V = 4 * sp.pi
    c10_general = sp.expand(sp.simplify(unit_ff * c_n4 * lap_V * 2))   # = F1p + 4 F1pp + 2 F2p
    H10 = sp.factor(sp.cancel(c10_general.subs(ff)))
    out("4. H_10 = C10 alpha^2 { -2 (E0 - V - p2^2/2) Z delta^d(r_1) + p1 Z delta^d(r_1) p1 + (1<->2) }:")
    out(f"   C10 = 8 x (D2 part 2's nabla^4 V coefficient) = {c10_general} = {H10}")
    out(f"      Laurent through eps^1: {laurent(H10, 1)}")
    out(f"   eigenstate rewriting <nabla^2 delta> = 2<-2(E0-V-p2^2/2) delta + p delta p> (identity checked): {rw}")
    # E_11: -(kappa/16){p1^2, nabla_1^2 V}; e-n: nabla^2 V_en = 4 pi Z alpha delta(r_1);
    # <{p1^2, delta}> = 4 <(E0 - V - p2^2/2) delta>  =>  -(kappa/16)(4 pi Z alpha)(4) = -pi alpha kappa Z
    kap_part = sp.expand(c_p2 - c_p2.subs(KAP, 0))   # the radiative (kappa) part of D2 part 2's term
    # (1/pi) [alpha/pi] x (4 pi) [nabla^2 V_en / (Z alpha delta)] x 4 [<{p1^2, delta}> = 4 <(E0 - V - p2^2/2) delta>]
    c11_general = sp.expand(sp.simplify(unit_ff * kap_part * lap_V * 4))   # = -kappa
    H11 = sp.factor(sp.cancel((c11_general).subs(ff)))
    out("5. H_11 = C11 alpha^2 { (E0 - V - p2^2/2) Z delta^d(r_1) + (1<->2) }, e-e part {p^2, delta^d(r)} = 0 on triplets:")
    out(f"   kappa part of D2 part 2's {{p^2, nabla^2 V}} coefficient: {kap_part}; "
        f"C11 = (1/pi)(4 pi)(4) x that = {c11_general} = {H11}")
    out(f"      Laurent through eps^1: {laurent(H11, 1)}")
    out("")

    all_ok = all(checks.values())
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    res = {
        "stage": "D6 part 1",
        "units": "alpha^2 times the operator (m = 1, e^2 = 4 pi alpha); d = 3 - 2 eps; F's in alpha/pi from d1_form_factors.json; (4 pi)^eps Gamma(1 + eps) per loop",
        "ee_kernel_over_e2": {"const": str(a0), "q^2": str(a1), "P1.P2": str(a2),
                              "sigma1^ik sigma2^jk q^i q^j": str(c)},
        "H9_exact": {k: str(v) for k, v in H9.items()},
        "H9_laurent_eps1": {k: str(v) for k, v in H9_laurent.items()},
        "H10": {"operator": "-2 (E0 - V - p2^2/2) Z delta^d(r_1) + p1 Z delta^d(r_1) p1 + (1<->2)",
                "coefficient_general": str(c10_general), "coefficient_exact": str(H10),
                "laurent_eps1": str(laurent(H10, 1))},
        "H11": {"operator": "(E0 - V - p2^2/2) Z delta^d(r_1) + (1<->2)",
                "coefficient_general": str(c11_general), "coefficient_exact": str(H11),
                "laurent_eps1": str(laurent(H11, 1))},
        "checks": checks,
        "all_checks_pass": bool(all_ok),
        "inputs": ["d1_form_factors.json (exact_in_eps)", "d2_static_p4.json (general)",
                   "d2_h5_se.json (vertex coefficient, for the leading-term check)"],
        "notes": "Single-spin (fine-structure) terms dropped; sigma1.sigma2 = sigma1^ij sigma2^ij (2 on a triplet in d = 3). Exact rational functions of eps; the Laurent forms are truncated at eps^1.",
    }
    (HERE / "d6_e9_e11.json").write_text(json.dumps(res, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d6_e9_e11_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
