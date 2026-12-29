"""W5 stage D6, part 2: E_1, E_3, E_4, E_7 + E_8, E_15 and E_16 of E_SE's high-energy part.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D6; section 21 records this
part). Derived here without using the printed H_1, H_3, H_4, H_7 + H_8, H_15, H_16 or their integrands.

What these rows are. Each is the exchange of one photon between the two electrons in which one vertex
carries the anomalous moment kappa = F2(0) once. The vertices are the one-photon terms of the NRQED
Hamiltonian delta H_1 (PYP21r = arXiv:2012.00503v2, eq. trafo3, lines 287-302), taken here as input
(m = 1; e the electron charge, e^2 = 4 pi alpha; sigma.B = sigma^{ij} B^{ij}, B^{ij} = d^i A^j - d^j A^i):
    magnetic          -(e/4)(1 + kappa) sigma^{ij} B^{ij}
    p^2-magnetic      (e/16)[(1 + kappa/2){p^2, sigma.B} + 4 kappa p^k sigma^{ki} B^{ij} p^j + kappa p sigma.B p]
    spin-orbit        -(e/8)(1 + 2 kappa) sigma^{ij} {E^i, p^j}
    convection        -(e/2){p, A}   (from pi^2/2)
    time derivative   -(e kappa/16) {p^k, d_t E^k + d^i B^{ik}}
which rows they form follows PYP21r's Table tab:Ei1 (the split is not derived here). That Hamiltonian
was not derived in this repository beyond its static spin-independent part (stage D2 part 2), so these
rows rest on it as printed.

How they are computed (all exact, SymPy):
  * E_1, E_3, E_4, E_7 + E_8: time-ordered perturbation theory with one transverse photon in Coulomb
    gauge, both time orderings, in d dimensions. A photon of momentum k and polarization eps has the mode
    factor 1/sqrt(2|k|); sum over eps gives delta_perp^{ij}(k) = delta^ij - k^i k^j/k^2. The resolvent
    1/(E0 - H0 - |k|) is expanded at large |k|: -sum_n (-1)^n (H0 - E0)^n / |k|^(n+1). The factors
    (H0 - E0) are moved onto the vertex that is a function of the positions only (sigma.B), using
    (H0 - E0)|phi> = 0: <A (H0-E0) B> = <A [T, B]> and <A (H0-E0)^2 B> = <[A, T][T, B]>, which is
    exact because the potential commutes with such a vertex. In the plane-wave (momentum) representation
    that is a factor of kinetic-energy differences. E_perp = -d_t A gives +i|k| at an absorbing vertex
    and -i|k| at an emitting one. The order in the momenta fixes n: n = 2 for E_1, n = 0 for E_3 and E_4,
    n = 1 for E_7 + E_8. The script also evaluates the other n and checks that they cancel or belong
    to a lower order.
  * E_15 and E_16 by a different route, Maxwell's equations: d_t E^k + d^i B^{ik} = -j^k exactly, so
    the time-derivative vertex is a contact interaction with the other electron's current density
    j = (e/2){p_2, delta^d(r_1 - r_2)}. Its transverse part gives E_15 and its longitudinal part
    (d_t E_par = -j_par, from the continuity equation) gives E_16. The identity is checked here in
    Fourier space with the Coulomb-gauge field equations and charge conservation.
  * Momentum representation: electron 1 goes p1 -> p1' = p1 + q, electron 2 p2 -> p2' = p2 - q;
    P1 = p1 + q/2, P2 = p2 - q/2. The kernels are matched exactly to products of dot products of q, P1,
    P2 (unique in d >= 3).
  * Spin: each of these rows has one sigma on each electron or none. The rotational average in d
    dimensions, sigma1^{ab} sigma2^{cd} -> sigma1.sigma2 (delta^ac delta^bd - delta^ad delta^bc)/(d(d - 1))
    (sigma1.sigma2 = sigma1^{ij} sigma2^{ij}; its trace formula is checked in d = 3, 4, 5 by part 1b's
    function), is applied to the explicit tensors in d = 3, 4, 5 and 6; each coefficient is fitted as
    a quadratic in d over d(d - 1) on d = 3, 4, 5 and checked on d = 6. Single-spin terms are fine
    structure and are dropped.

Checks without the paper (all must pass):
  * The same engine with two convection vertices at n = 0 gives the Breit orbit-orbit kernel
    -e^2 [P1.P2 - (P1.q)(P2.q)/q^2]/q^2, and with two tree magnetic vertices at n = 0 the Fermi contact
    interaction -(e^2/(4 d)) sigma1.sigma2 = -(pi alpha/3) sigma1.sigma2 at d = 3, i.e.
    -(2 pi alpha/3) sigma1(3-vector).sigma2(3-vector) delta(r) (textbook values; fix the signs and the
    normalization of the engine).
  * The n = 1 term of the magnetic-magnetic exchange and the n = 0 term of the spin-orbit-magnetic
    exchange cancel between the two time orderings.
  * Every kernel is Hermitian: K(P1, P2, q)^* = K(P1, P2, -q) (a real kernel odd in q fails the test).
  * The Maxwell identity above, symbolically.
  * The d-fits are checked on a fourth dimension.

Form factor: kappa from stage D1 (d1_form_factors.json, exact in eps, alpha/pi units).
Output: helium/w5/d6_e1_e16_output.txt and d6_e1_e16.json (exact strings).
Run:  python helium/w5/d6_e1_e16.py   (about 25 seconds)

This script compares nothing with the printed rows; compare_d6c.py does that, after this output is
pushed.
"""

import itertools
import json
import sys
import time
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d6_e9_e11 as d6  # noqa: E402

I = sp.I
R = sp.Rational
EPS = d6.EPS
DSYM = sp.Symbol("d")
QABS = sp.Symbol("Qabs", positive=True)   # |q|, kept only where its power is odd


# ------------------------------------------------------------------------------------------------
# 1. Kinematics in d dimensions (explicit components)


def kin(d):
    P1, P2, q = d6.vec("P1_", d), d6.vec("P2_", d), d6.vec("q", d)
    p1 = [P1[k] - q[k] / 2 for k in range(d)]
    p1f = [P1[k] + q[k] / 2 for k in range(d)]
    p2 = [P2[k] + q[k] / 2 for k in range(d)]
    p2f = [P2[k] - q[k] / 2 for k in range(d)]
    return P1, P2, q, p1, p1f, p2, p2f


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


# ------------------------------------------------------------------------------------------------
# 2. One-photon vertices (coefficient of e and of the polarization component eps^i)
#
# A vertex is (S0, S): S0[i] the spin-independent part, S[(i, a, b)] the coefficient of sigma^{ab}.
# k is the wavevector of the exponential e^{i k.r} at this electron (p_out = p_in + k); tau = +1 for an
# absorbing vertex, -1 for an emitting one; E_perp = -d_t A gives tau * i * |k|, and the |k| is counted
# by the caller (n_tau).


def vertex(kind, c, p_in, p_out, k, tau, d):
    S0 = [0] * d
    S = {}

    def add(key, val):
        S[key] = S.get(key, 0) + val

    kp = dot(k, p_in)
    if kind == "mag":            # -(e/4) c sigma^{ab} B^{ab} = -(e/2) c sigma^{ab} d^a A^b
        for i in range(d):
            for a in range(d):
                add((i, a, i), -c * I * k[a] / 2)
    elif kind == "p2mag":        # (e/16) c {p^2, sigma.B}
        pp = dot(p_out, p_out) + dot(p_in, p_in)
        for i in range(d):
            for a in range(d):
                add((i, a, i), c * pp * 2 * I * k[a] / 16)
    elif kind == "e4":           # (e/16) c [ (1/2){p^2, sigma.B} + 4 p^k sigma^{ki} B^{ij} p^j + p sigma.B p ]
        pp = dot(p_out, p_out) + dot(p_in, p_in)
        pdp = dot(p_out, p_in)
        for i in range(d):
            for a in range(d):
                add((i, a, i), c * (pp / 2) * 2 * I * k[a] / 16)          # (1/2){p^2, sigma.B}
                add((i, a, i), c * pdp * 2 * I * k[a] / 16)               # p sigma.B p
            # 4 p'^k sigma^{kl} B^{lj} p^j with B^{lj} -> i (k^l eps^j - k^j eps^l)
            for kk in range(d):
                for l in range(d):
                    add((i, kk, l), c * 4 * I * p_out[kk] * k[l] * p_in[i] / 16)
                add((i, kk, i), -c * 4 * I * p_out[kk] * kp / 16)
    elif kind == "conv":         # -(e/2){p, A}
        for i in range(d):
            S0[i] += -(p_out[i] + p_in[i]) / 2
    elif kind == "so_perp":      # -(e/8) c sigma^{ij} {E_perp^i, p^j}, E_perp -> tau i |k| eps (|k| counted outside)
        for i in range(d):
            for j in range(d):
                add((i, i, j), -c * tau * I * (p_out[j] + p_in[j]) / 8)
    else:
        raise ValueError(kind)
    return S0, S


N_TAU = {"mag": 0, "p2mag": 0, "e4": 0, "conv": 0, "so_perp": 1}
POSITION_ONLY = {"mag": True, "p2mag": False, "e4": False, "conv": False, "so_perp": False}


def contract(V1, V2, q, d):
    """sum_ij (q^2 delta^ij - q^i q^j) V1^i V2^j, spin-averaged: returns (spin_independent, coefficient of
    sigma1.sigma2); single-spin terms dropped. The factor q^2 of the projector is removed by the caller."""
    S01, S1 = V1
    S02, S2 = V2
    q2 = dot(q, q)
    proj = [[(q2 if i == j else 0) - q[i] * q[j] for j in range(d)] for i in range(d)]
    si = 0
    for i in range(d):
        for j in range(d):
            if proj[i][j] != 0 and S01[i] != 0 and S02[j] != 0:
                si += proj[i][j] * S01[i] * S02[j]
    # sigma1^{ab} sigma2^{cd} -> s1s2 (delta^ac delta^bd - delta^ad delta^bc)/(d(d-1))
    ss = 0
    S2d = {}
    for (j, c_, e_), v in S2.items():
        S2d.setdefault(j, {})[(c_, e_)] = v
    for (i, a, b), v1 in S1.items():
        if a == b:
            continue
        for j in range(d):
            if proj[i][j] == 0 or j not in S2d:
                continue
            row = S2d[j]
            t = row.get((a, b), 0) - row.get((b, a), 0)
            if t != 0:
                ss += proj[i][j] * v1 * t
    return sp.expand(si), sp.expand(ss / (d * (d - 1)))


def exchange(kind1, c1, kind2, c2, n, d, kinem):
    """One transverse photon between electron 1 (kind1, c1) and electron 2 (kind2, c2), retardation
    order n, both time orderings. Returns (spin_independent, sigma1.sigma2 coefficient) of U/e^2."""
    P1, P2, q, p1, p1f, p2, p2f = kinem
    mq = [-x for x in q]
    q2 = dot(q, q)
    T = lambda a, b: (dot(a, a) + dot(b, b)) / 2  # noqa: E731
    Ti, Tf = T(p1, p2), T(p1f, p2f)
    n_tau = N_TAU[kind1] + N_TAU[kind2]
    # power of |q|: 1/(2|q|) * |q|^-(n+1) * |q|^n_tau; an odd power keeps one symbol |q| (QABS)
    pw = 1 + (n + 1) - n_tau
    pref = -(-1) ** n / (2 * q2 ** (pw // 2) * (QABS if pw % 2 else 1))
    tot_si, tot_ss = 0, 0
    for order in (1, 2):
        if order == 1:      # electron 2 emits, electron 1 absorbs; operator order V1 R V2
            t1, t2 = +1, -1
            Tm = T(p1, p2f)
            left_is_1 = True
        else:               # electron 1 emits, electron 2 absorbs; operator order V2 R V1
            t1, t2 = -1, +1
            Tm = T(p1f, p2)
            left_is_1 = False
        V1 = vertex(kind1, c1, p1, p1f, q, t1, d)
        V2 = vertex(kind2, c2, p2, p2f, mq, t2, d)
        # tau factors: i is inside the vertex; the sign t is inside too
        if n == 0:
            fac = 1
        elif n == 1:
            # (H0 - E0) onto the position-only vertex (electron 2's if both are)
            pos2, pos1 = POSITION_ONLY[kind2], POSITION_ONLY[kind1]
            assert pos1 or pos2
            target = 2 if pos2 else 1                      # the vertex that receives (H0 - E0)
            target_is_right = (target == 2) == left_is_1   # V1 R V2: electron 2 is on the right
            fac = (Tm - Ti) if target_is_right else (Tm - Tf)
        elif n == 2:
            assert POSITION_ONLY[kind1] and POSITION_ONLY[kind2]
            fac = (Tm - Tf) * (Tm - Ti)
        else:
            raise ValueError(n)
        si, ss = contract(V1, V2, q, d)
        tot_si += pref * fac * si / q2      # / q2 removes the q^2 put into the projector
        tot_ss += pref * fac * ss / q2
    return sp.cancel(sp.together(tot_si)), sp.cancel(sp.together(tot_ss))


def both(kindA, cA, kindB, cB, n, d, kinem):
    """kind A on electron 1 and B on electron 2, plus A on electron 2 and B on electron 1."""
    a = exchange(kindA, cA, kindB, cB, n, d, kinem)
    b = exchange(kindB, cB, kindA, cA, n, d, kinem)
    return sp.cancel(a[0] + b[0]), sp.cancel(a[1] + b[1])


# ------------------------------------------------------------------------------------------------
# 3. Invariants


def invariant_basis(P1, P2, q, degree):
    vecs = {"q": q, "P1": P1, "P2": P2}
    names = ["q", "P1", "P2"]
    pairs = [(a, b) for i, a in enumerate(names) for b in names[i:]]
    dots = {f"({a}.{b})": sp.expand(dot(vecs[a], vecs[b])) for a, b in pairs}
    keys = list(dots)
    basis = {}
    for combo in itertools.combinations_with_replacement(keys, degree // 2):
        name = "".join(combo)
        val = 1
        for c_ in combo:
            val *= dots[c_]
        basis[name] = sp.expand(val)
    return basis


def match(expr, P1, P2, q, max_qpow=3):
    """expr = sum c_b b / (q.q)^m with b products of dot products; smallest m that works; exact."""
    expr = sp.cancel(sp.together(expr))
    if expr == 0:
        return {}, 0
    q2 = sp.expand(dot(q, q))
    var = list(P1) + list(P2) + list(q)
    for m in range(0, max_qpow + 1):
        num = sp.cancel(expr * q2 ** m)
        numer, denom = sp.fraction(sp.together(num))
        if sp.Poly(denom, *var).total_degree() != 0:
            continue
        numer = sp.expand(numer / denom)
        deg = sp.Poly(numer, *var).total_degree()
        if deg % 2:
            return None, m
        basis = invariant_basis(P1, P2, q, deg)
        cs = sp.symbols(f"c0:{len(basis)}")
        trial = sum(c * b for c, b in zip(cs, basis.values()))
        eqs = sp.Poly(sp.expand(numer - trial), *var).coeffs()
        sol = sp.solve(eqs, cs, dict=True)
        if len(sol) != 1:
            return None, m
        out = {}
        for c, name in zip(cs, basis):
            v = sp.nsimplify(sol[0].get(c, c))
            if v.free_symbols & set(cs):
                return None, m
            if v != 0:
                out[name] = v
        return out, m
    return None, None


def hermitian(expr, q):
    """K(P1, P2, q)^* = K(P1, P2, -q) with real momenta and a real kappa (the symbol KAP is not
    declared real, so it is replaced by a real one first)."""
    expr = expr.subs(d6.KAP, sp.Symbol("kappa_real", real=True))
    flipped = expr.subs({x: -x for x in q}, simultaneous=True)
    return sp.simplify(sp.conjugate(expr) - flipped) == 0


# ------------------------------------------------------------------------------------------------
# 4. Maxwell's equations for the time-derivative vertex (E_15, E_16)


def maxwell_check():
    """In Fourier space (grad -> i q, d_t -> -i w), Coulomb gauge: A0 = rho/q^2,
    A_perp = delta_perp j/(q^2 - w^2), charge conservation w rho = q.j. Then
    d_t E^k + d^i B^{ik} = -j^k and d_t E_par^k = -j_par^k, with E = -grad A0 - d_t A."""
    d = 3
    w = sp.Symbol("w")
    q = d6.vec("k", d)
    j = d6.vec("j", d)
    q2 = dot(q, q)
    rho = dot(q, j) / w
    jperp = [j[k] - q[k] * dot(q, j) / q2 for k in range(d)]
    A0 = rho / q2
    A = [jperp[k] / (q2 - w ** 2) for k in range(d)]
    E = [-I * q[k] * A0 + I * w * A[k] for k in range(d)]
    Epar = [-I * q[k] * A0 for k in range(d)]
    B = [[I * (q[a] * A[b] - q[b] * A[a]) for b in range(d)] for a in range(d)]
    ok = True
    for k in range(d):
        lhs = -I * w * E[k] + sum(I * q[i] * B[i][k] for i in range(d))
        ok &= sp.simplify(lhs + j[k]) == 0
        ok &= sp.simplify(-I * w * Epar[k] + q[k] * dot(q, j) / q2) == 0
    return bool(ok)


def e15_e16(d, kinem):
    """U/e^2 of E_15 and E_16 from the contact form -(e kappa/16){p_1^k, -j^k(r_1)}, j = e P2-kernel;
    transverse part -> E_15, longitudinal part -> E_16; plus (1 <-> 2)."""
    P1, P2, q, p1, p1f, p2, p2f = kinem
    q2 = dot(q, q)
    kap = d6.KAP
    perp = lambda i, j: (1 if i == j else 0) - q[i] * q[j] / q2  # noqa: E731
    par = lambda i, j: q[i] * q[j] / q2  # noqa: E731
    # {p_1^k, X(r_1)} -> (p1' + p1)^k = 2 P1^k ; j_2^l(r_1) -> e (p2' + p2)^l / 2 = e P2^l
    u15 = sum((kap / 16) * (p1f[k] + p1[k]) * perp(k, l) * (p2f[l] + p2[l]) / 2 for k in range(d) for l in range(d))
    u16 = sum((kap / 16) * (p1f[k] + p1[k]) * par(k, l) * (p2f[l] + p2[l]) / 2 for k in range(d) for l in range(d))
    # (1 <-> 2): electron 2 carries the vertex; its exponential has wavevector -q (projectors even in q)
    u15b = sum((kap / 16) * (p2f[k] + p2[k]) * perp(k, l) * (p1f[l] + p1[l]) / 2 for k in range(d) for l in range(d))
    u16b = sum((kap / 16) * (p2f[k] + p2[k]) * par(k, l) * (p1f[l] + p1[l]) / 2 for k in range(d) for l in range(d))
    return sp.cancel(u15 + u15b), sp.cancel(u16 + u16b)


# ------------------------------------------------------------------------------------------------
# 5. Main


ROWS = {
    # name: list of (kindA, cA, kindB, cB, n); A on electron 1 and B on electron 2, plus swapped
    "E1": [("mag", d6.KAP, "mag", 1, 2)],
    "E3": [("p2mag", 1, "mag", d6.KAP, 0)],
    "E4": [("mag", 1, "e4", d6.KAP, 0)],
    "E7+E8": [("so_perp", 2 * d6.KAP, "mag", 1, 1), ("so_perp", 1, "mag", d6.KAP, 1)],
}


def fit_in_d(values):
    """values: {d: rational}. Fit N(d)/(d(d-1)), N quadratic, on d = 3, 4, 5; check on d = 6."""
    a0, a1, a2 = sp.symbols("a0 a1 a2")
    Nd = a0 + a1 * DSYM + a2 * DSYM ** 2
    eqs = [sp.Eq(Nd.subs(DSYM, dd) / (dd * (dd - 1)), values[dd]) for dd in (3, 4, 5)]
    sol = sp.solve(eqs, [a0, a1, a2], dict=True)[0]
    f = sp.factor(Nd.subs(sol) / (DSYM * (DSYM - 1)))
    ok = all(sp.simplify(f.subs(DSYM, dd) - values[dd]) == 0 for dd in values)
    return f, ok


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    out("W5 stage D6, part 2: E_1, E_3, E_4, E_7 + E_8, E_15, E_16 (derived; the printed rows not used)")
    out(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    out("")
    checks = {}
    dims = (3, 4, 5, 6)
    per_d = {}
    for d in dims:
        kinem = kin(d)
        P1, P2, q = kinem[:3]
        res = {}
        # checks of the engine (tree level, no kappa)
        if d == 3:
            si, ss = exchange("conv", 1, "conv", 1, 0, d, kinem)
            breit = -(dot(P1, P2) - dot(P1, q) * dot(P2, q) / dot(q, q)) / dot(q, q)
            checks["breit_orbit_orbit_d3"] = sp.simplify(si - breit) == 0 and ss == 0
            si, ss = exchange("mag", 1, "mag", 1, 0, d, kinem)
            checks["fermi_contact_d3"] = sp.simplify(ss + R(1, 4 * d)) == 0 and si == 0
            si, ss = both("mag", d6.KAP, "mag", 1, 1, d, kinem)
            checks["mag_mag_n1_cancels_d3"] = sp.simplify(si) == 0 and sp.simplify(ss) == 0
            si, ss = both("so_perp", 2 * d6.KAP, "mag", 1, 0, d, kinem)
            si2, ss2 = both("so_perp", 1, "mag", d6.KAP, 0, d, kinem)
            checks["soperp_mag_n0_cancels_d3"] = all(sp.simplify(x) == 0 for x in (si, ss, si2, ss2))
            # negative control of the Hermiticity test: a real kernel odd in q is not Hermitian
            checks["hermitian_test_rejects_q.P1"] = not hermitian(d6.KAP * dot(q, P1), q)
        for name, parts in ROWS.items():
            tsi, tss = 0, 0
            for (kA, cA, kB, cB, n) in parts:
                si, ss = both(kA, cA, kB, cB, n, d, kinem)
                tsi += si
                tss += ss
            tsi, tss = sp.cancel(tsi), sp.cancel(tss)
            if d == 3:
                checks[f"hermitian_{name}"] = hermitian(tsi, q) and hermitian(tss, q)
            if name == "E3":
                # E_3 must be c sigma1.sigma2 sum_a {p_a^2, delta^d(r)}: kernel c sum_a (p_a^2 + p_a'^2)
                P1_, P2_, q_, p1_, p1f_, p2_, p2f_ = kinem
                form = dot(p1_, p1_) + dot(p1f_, p1f_) + dot(p2_, p2_) + dot(p2f_, p2f_)
                ratio = sp.cancel(tss / form)
                checks[f"E3_is_p2_delta_form_d{d}"] = tsi == 0 and not (ratio.free_symbols - {d6.KAP})
            res[name] = (tsi, tss)
        u15, u16 = e15_e16(d, kinem)
        res["E15"] = (u15, 0)
        res["E16"] = (u16, 0)
        per_d[d] = {}
        for name, (si, ss) in res.items():
            msi, m_si = match(si, P1, P2, q) if si != 0 else ({}, 0)
            mss, m_ss = match(ss, P1, P2, q) if ss != 0 else ({}, 0)
            checks[f"matched_{name}_d{d}"] = msi is not None and mss is not None
            per_d[d][name] = (msi or {}, mss or {}, m_si, m_ss)
        out(f"d = {d} done ({time.time() - t0:.0f} s)")
    checks["maxwell_identity"] = maxwell_check()
    for d in (3, 4, 5):
        checks[f"isotropic_average_trace_formula_d{d}"] = __import__("d6_e14").isotropic_average_check(d)

    # assemble: U/e^2 per invariant / (q.q)^m, with its d-dependence
    out("")
    out("1. U/e^2 (kappa symbolic) per row: coefficient x invariant / (q.q)^m, fitted in d (spin part: sigma1.sigma2)")
    table = {}
    for name in list(ROWS) + ["E15", "E16"]:
        table[name] = {}
        for part, idx in (("spin_independent", 0), ("sigma1.sigma2", 1)):
            keys = set()
            ms = set()
            for d in dims:
                keys |= set(per_d[d][name][idx].keys())
                ms.add(per_d[d][name][2 + idx])
            if not keys:
                continue
            checks[f"same_qpower_{name}_{part}"] = len(ms) == 1
            m = ms.pop()
            for key in sorted(keys):
                vals = {d: sp.nsimplify(per_d[d][name][idx].get(key, 0)) for d in dims}
                coeffs = {d: sp.cancel(v / d6.KAP) for d, v in vals.items()}
                if all(sp.simplify(c_ - coeffs[3]) == 0 for c_ in coeffs.values()):
                    f, ok = coeffs[3], True
                else:
                    f, ok = fit_in_d(coeffs)
                checks[f"d_fit_{name}_{part}_{key}"] = ok
                table[name][f"{part}: {key} / (q.q)^{m}"] = f
                out(f"   {name:6s} {part:16s} kappa x [{f}] x {key} / (q.q)^{m}")
    # alpha^2 units: e^2 kappa = 4 pi alpha (alpha/pi) kappa~ = 4 alpha^2 kappa~, d = 3 - 2 eps
    ff = d6.form_factors()
    kap_t = ff[d6.KAP]          # kappa~ (kappa in units of alpha/pi), exact in eps
    out("")
    out("2. H (alpha^2 units): 4 kappa~ x coefficient(d = 3 - 2 eps); kappa~ from D1, exact in eps; eps -> 0 value")
    final = {}
    for name, rows in table.items():
        final[name] = {}
        for key, f in rows.items():
            val = sp.factor(sp.cancel(4 * kap_t * sp.sympify(f).subs(DSYM, 3 - 2 * EPS)))
            e0 = sp.limit(val, EPS, 0)
            ser = d6.laurent(val, 1)
            final[name][key] = {"exact": str(val), "eps0": str(e0), "laurent_to_eps1": str(ser)}
            out(f"   {name:6s} {key:55s} eps->0: {e0};  to O(eps): {ser}")
    all_ok = all(checks.values())
    out("")
    out(f"checks: {checks}")
    out(f"all checks pass: {all_ok}")
    res = {
        "stage": "D6 part 2",
        "units": "U/e^2 per row in section 1 (kappa symbolic, d explicit); H in alpha^2 units in section 2 "
                 "(m = 1, e^2 = 4 pi alpha, kappa = (alpha/pi) kappa~ from d1_form_factors.json, d = 3 - 2 eps); "
                 "spin part in PYP21r's sigma1.sigma2 = sigma1^ij sigma2^ij",
        "per_row_over_e2_kappa_in_d": {n_: {k: str(v) for k, v in r.items()} for n_, r in table.items()},
        "H_alpha2": final,
        "checks": {k: bool(v) for k, v in checks.items()},
        "all_checks_pass": bool(all_ok),
        "inputs": ["PYP21r trafo3 (the vertices, lines 287-302)", "d1_form_factors.json (kappa)",
                   "d6_e9_e11.py (vectors, form factors, laurent)", "d6_e14.py (isotropic-average trace check)"],
        "notes": "Invariants are products of dot products of q, P1, P2 divided by (q.q)^m; P1 = p1 + q/2, "
                 "P2 = p2 - q/2, electron 1 absorbs q. Single-spin terms dropped. Both kappa assignments "
                 "(the (1 <-> 2)) and both time orderings included.",
    }
    (HERE / "d6_e1_e16.json").write_text(json.dumps(res, indent=1) + "\n")
    out(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d6_e1_e16_output.txt").write_text("\n".join(lines) + "\n")
    if not all_ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
