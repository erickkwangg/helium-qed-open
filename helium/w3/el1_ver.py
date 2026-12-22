#!/usr/bin/env python3
"""W3 (E_L1), run 10 (2026-12-22): P_ver(k), the vertex half of the response of E_L1, for helium 2^3S, from
one S basis and one 3P basis. Every number from this file is an **estimate**. Its rows are TRIAL rows
(diagnostics): no rule exists yet, this script forms NO value of E_L1 and compares nothing with a published
number. The other half, P_pwf, is el1_pwf.py (run 9; NOTES.md section 17).

    python helium/w3/el1_ver.py check                       # the two identities (SymPy)
    python helium/w3/el1_ver.py build --omega-s 6 --omega-p 4 --low --bulk44 4 --out helium/w3/el1_ver_rows/X.json
    python helium/w3/el1_ver.py table helium/w3/el1_ver_rows/*.json

DEFINITION (YPP18 = arXiv:1808.00806v3, bethe_rel_v4.tex, lines 385-402). With G(k) = 1/(E - H - k),
    P_ver(k) = <P G [H_B - 2 k Q_B - k^2/2 - <H_B>] G P> - <[2 P Q_B + k P] G P> - (1/2) <P^2>,
    Q_B = -E/2 - (1/4)(Z/r1 + Z/r2 - 2/r),
    H_B = -(1/2)(E - V)(E - 1/r) + (1/4) lap_1 lap_2 - (Z/4) p_1 (1/r1 + 1/r2) p_1 - (Z/4) p_2 (1/r1 + 1/r2) p_2
          - (1/2) p_1^i (delta^ij/r + r^i r^j/r^3) p_2^j,
which is the second term of P_L1, <P G [H4 - <H4>] G P>, after YPP18's identity
    H4 = H_B + {H - E, Q_B} - (1/2)(H - E)^2                                                             (*)
and (H - E) G P psi = -k G P psi - P psi.

THE IDENTITY (*), CHECKED HERE BEFORE USE (`check_identity`, `weak_identity_one_electron`; SymPy, exact).
1. Pointwise, on a generic function f of the six Cartesian coordinates, away from r1 = 0, r2 = 0, r = 0:
   -(1/8)(lap_1^2 + lap_2^2) f equals [H_B without its orbit-orbit term + {H - E, Q_B} - (1/2)(H - E)^2] f,
   every coefficient of every derivative of f vanishing separately. (The orbit-orbit term is the same operator
   on both sides and is left out of both.)
2. The delta functions. Pointwise, (*) cannot see them. As printed, (*) holds without the term pi delta^3(r)
   of H4: the Z pi/2 [delta(r1) + delta(r2)] of H4 is produced by {p_a^2/2, 1/r_a}, but nothing on the right
   produces pi delta^3(r). For a triplet state every function here vanishes at r = 0, so that term is zero and
   (*) is used as printed. The nuclear deltas are checked in the weak sense on one electron, between two
   functions with a cusp that are eigenfunctions of nothing (`weak_identity_one_electron`):
   -(1/8)<p^2 f|p^2 g> + (Z pi/2) f(0) g(0) = <f|H_B|g> + <(H-E) f|Q_B g> + <Q_B f|(H-E) g> - (1/2)<(H-E) f|(H-E) g>,
   with <f|H_B|g> = -(E/2)<f|(E - V)|g> - (Z/4)<grad f|(1/r)|grad g>.

METHOD (real functions; d = grad_1 + grad_2, so P psi = -i d psi). u = G(k) d psi is a 3P function,
u_m = sum_N C_N(k) Phi_N,m with Phi_N,m = r1_m phi_N - r2_m phi~_N (el2_pl2.family_basis). In the solvers'
normalization (matrices averaged over m and divided by 2 pi^2; b_N = (1/3)<Phi_N,m|d_m psi>/(2 pi^2) exact,
s = x^T S x),
    C(k) = -[H - (E - k) S]^-1 b                                (from the pseudostates of the 3P basis),
    P_ver(k) = (3/s) [ C^T H_B C - E4 C^T S C - 2 k C^T Q_B C - 2 qB^T C ] - (1/2) || k u + d psi ||^2,
    qB_N = -(E/2) b_N + qy_N,   qy_N = (1/3)<Phi_N,m|Q_Y d_m psi>/(2 pi^2),   Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r),
    <H_B> = <H4> = E4 (R3's value; both identities above with f = g = psi).
- Exact, from matrices: C^T S C, C^T Q_B C (the solver's S, V, W taken to the pseudostates in arb), b^T C.
- (1/2)||k u + d psi||^2 = (k^2/2)<u|u> + k <d psi|u> + (1/2)<P^2>. Two forms are stored. The basis's own:
  (3/2s) sum_n beta_n^2 omega_n^2/(omega_n + k)^2, which is what the three terms give when <P^2> is replaced by
  the basis's closure (3/s) sum beta^2. And the defect delta = <P^2>(exact, the S basis's matrix) - closure,
  which enters P_ver as -delta/2, a constant in k (a term linear in k in k P_ver: run 7's missing-weight term).
- By quadrature (el2_helium.steep_rule): qy_N, and C^T H_B C pointwise. For each k of a grid the fields of u
  (value, both gradients, both Laplacians; second_order.basis_fields contracted with C) give the density
      -(1/2)(E - V)(E - 1/r)|u|^2 + (1/4) lap_1 u . lap_2 u - (Z/4)(1/r1 + 1/r2)(|grad_1 u|^2 + |grad_2 u|^2)
      - (1/2) d_1i u_m (delta_ij + rhat_i rhat_j)/r d_2j u_m
  (each derivative moved onto one factor by parts, as in H5's second_order.vectors).

BUILT-IN CHECKS of a row (stored; none looks at a published number). At every k, the same pointwise sums
against the exact matrices: <u|u>, <u|1/r1 + 1/r2|u>, <u|1/r|u>, and <u|T|u> twice, from the gradients and
from the Laplacians. And b_N by the same quadrature against the exact b_N.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2.0
KGRID = [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]


# ------------------------------------------------------------------------------------------------
# The identities (SymPy)

def check_identity(pfp=None, qb_constant=None):
    """Identity (*) pointwise on a generic f(x1, ..., z2), without the orbit-orbit term (common to both
    sides). Returns the list of the simplified coefficients of f and of each of its derivatives in
    lhs - rhs (every entry must be 0). E and Z are symbols. `pfp` is the factor of Z p_a (1/r1 + 1/r2) p_a in
    H_B (printed: -1/4) and `qb_constant` the factor of E in Q_B (printed: -1/2); the tests show that other
    values fail, so the check is not empty."""
    import sympy as sp
    pfp = sp.Rational(-1, 4) if pfp is None else sp.sympify(pfp)
    qb_constant = sp.Rational(-1, 2) if qb_constant is None else sp.sympify(qb_constant)
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    E, Zs = sp.symbols("E Z", real=True)
    f = sp.Function("f")(*X)
    c1, c2 = X[:3], X[3:]
    r1 = sp.sqrt(sum(u**2 for u in c1))
    r2 = sp.sqrt(sum(u**2 for u in c2))
    r = sp.sqrt(sum((u - v)**2 for u, v in zip(c1, c2)))
    V = -Zs / r1 - Zs / r2 + 1 / r
    lap = lambda g, c: sum(sp.diff(g, u, 2) for u in c)                           # noqa: E731
    hE = lambda g: -(lap(g, c1) + lap(g, c2)) / 2 + (V - E) * g                   # noqa: E731   (H - E) g
    QB = qb_constant * E - (Zs / r1 + Zs / r2 - 2 / r) / 4
    w = 1 / r1 + 1 / r2
    # p_a (w p_a g) = -div_a (w grad_a g)
    pwp = lambda g: -sum(sp.diff(w * sp.diff(g, u), u) for u in X)               # noqa: E731
    HB = -(E - V) * (E - 1 / r) * f / 2 + lap(lap(f, c2), c1) / 4 + pfp * Zs * pwp(f)
    rhs = HB + hE(QB * f) + QB * hE(f) - hE(hE(f)) / 2
    lhs = -(lap(lap(f, c1), c1) + lap(lap(f, c2), c2)) / 8
    diff = sp.expand(lhs - rhs)
    atoms = sorted(diff.atoms(sp.Derivative) | {f}, key=str)
    poly = sp.collect(diff, atoms, evaluate=False)
    return [sp.simplify(c) for c in poly.values()]


def weak_identity_one_electron():
    """The nuclear delta of identity (*) in the weak sense: one electron, f = exp(-a r), g = exp(-b r) (cusps
    that fit no charge, eigenfunctions of nothing), E and Z symbols. Returns lhs - rhs of the docstring's item 2
    (must be 0)."""
    import sympy as sp
    r, a, b, Zs = sp.symbols("r a b Z", positive=True)
    E = sp.Symbol("E", real=True)
    f, g = sp.exp(-a * r), sp.exp(-b * r)
    lap = lambda h: sp.diff(h, r, 2) + 2 * sp.diff(h, r) / r                      # noqa: E731
    integ = lambda h: sp.integrate(sp.expand(h) * 4 * sp.pi * r**2, (r, 0, sp.oo))   # noqa: E731
    V = -Zs / r
    hE = lambda h: -lap(h) / 2 + (V - E) * h                                      # noqa: E731
    QB = -E / 2 - Zs / (4 * r)
    lhs = -integ(lap(f) * lap(g)) / 8 + Zs * sp.pi / 2                            # f(0) g(0) = 1
    hb = -E / 2 * integ(f * (E - V) * g) - Zs / 4 * integ(sp.diff(f, r) * sp.diff(g, r) / r)
    rhs = hb + integ(hE(f) * QB * g) + integ(QB * f * hE(g)) - integ(hE(f) * hE(g)) / 2
    return sp.simplify(lhs - rhs)


def one_electron_ver(charge, k, exponents=None, dps=60):
    """The regularized P_ver of the docstring for the hydrogen-like 1s state, in a basis of p-wave Slater
    functions Phi_j,m = x_m exp(-a_j r) with closed-form matrices (mpmath; an estimate that converges with the
    basis). One electron: H_B = -(E/2)(E - V) - (Z/4) p (1/r) p, Q_B = -E/2 - Z/(4r), E4 = -Z^4/8, <P^2> = Z^2.
    To be compared with run 1's `hydrogen_el.responses(Z, k)["ver"]`, which is the unregularized form
    -(1/8)||p^2 u||^2 - E4 <u|u> by Sturmian sums: a test of every term and sign of YPP18's P_ver as typed
    in `assemble`."""
    import mpmath as mp
    with mp.workdps(dps):
        Zc, k = mp.mpf(charge), mp.mpf(k)
        if exponents is None:
            exponents = [Zc * mp.mpf(2) ** (mp.mpf(j) / 2) for j in range(-6, 33)]
        a = [mp.mpf(e) for e in exponents]
        n = len(a)
        E, E4 = -Zc**2 / 2, -Zc**4 / 8
        norm = mp.sqrt(Zc**3 / mp.pi)                                   # psi = norm exp(-Z r), <psi|psi> = 1
        f = 4 * mp.pi / 3
        S = mp.matrix(n, n)
        R1 = mp.matrix(n, n)
        T = mp.matrix(n, n)
        G1 = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                p = a[i] + a[j]
                S[i, j] = f * 24 / p**5                                  # (1/3) sum_m <Phi_i,m|Phi_j,m>
                R1[i, j] = f * 6 / p**4                                  # ... 1/r
                T[i, j] = 16 * mp.pi * a[i] * a[j] / p**5                # ... -lap/2
                G1[i, j] = f * (1 / p**2 + 6 * a[i] * a[j] / p**4)       # (1/3) sum_m <grad Phi|1/r|grad Phi>
        b = mp.matrix([-Zc * norm * f * 6 / (aj + Zc) ** 4 for aj in a])                 # (1/3)<Phi_j,m|d_m psi>
        qy = mp.matrix([(-Zc / 4) * (-Zc * norm) * f * 2 / (aj + Zc) ** 3 for aj in a])   # ... Q_Y d_m psi
        H = T - Zc * R1
        HB = -(E / 2) * (E * S + Zc * R1) - (Zc / 4) * G1
        QB = -(E / 2) * S - (Zc / 4) * R1
        C = -mp.lu_solve(H - (E - k) * S, b)
        quad = lambda M: (C.T * M * C)[0]                                # noqa: E731
        qB = -(E / 2) * b + qy
        pver = 3 * (quad(HB) - E4 * quad(S) - 2 * k * quad(QB) - k**2 / 2 * quad(S) - 2 * (qB.T * C)[0]
                    - k * (b.T * C)[0]) - Zc**2 / 2
        return float(pver)


# ------------------------------------------------------------------------------------------------
# The pointwise sums

NAMES = ("uu", "ne", "ee", "t_grad", "t_lap", "hb_pot", "hb_lap", "hb_pfp", "hb_oo")


def u_sums(val, g1, g2, l1, l2, r1, r2, r, ur, w, energy, charge=Z):
    """The weighted sums over the points of the densities of a set of 3P functions u_k (last axis k).
    val (n, 3, K); g1, g2 (n, 3, 3, K) with axes (point, component m, derivative j, k); l1, l2 (n, 3, K).
    Returns a dict of arrays (K,): the norm, the two potentials, T twice, and the four parts of H_B."""
    u2 = np.einsum("nmk,nmk->nk", val, val)
    gg = np.einsum("nmjk,nmjk->nk", g1, g1) + np.einsum("nmjk,nmjk->nk", g2, g2)
    ne = 1 / r1 + 1 / r2
    V = -charge * ne + 1 / r
    dot = np.einsum("nmjk,nmjk->nk", g1, g2)
    a1 = np.einsum("nmjk,nj->nmk", g1, ur)
    a2 = np.einsum("nmjk,nj->nmk", g2, ur)
    oo = (dot + np.einsum("nmk,nmk->nk", a1, a2)) / r[:, None]
    out = {"uu": w @ u2, "ne": (w * ne) @ u2, "ee": (w / r) @ u2,
           "t_grad": 0.5 * (w @ gg), "t_lap": -0.5 * (w @ np.einsum("nmk,nmk->nk", val, l1 + l2)),
           "hb_pot": (-0.5 * w * (energy - V) * (energy - 1 / r)) @ u2,
           "hb_lap": 0.25 * (w @ np.einsum("nmk,nmk->nk", l1, l2)),
           "hb_pfp": (-(charge / 4) * w * ne) @ gg,
           "hb_oo": -0.5 * (w @ oo)}
    return out


def hb_mean_on_state(omega=6, order=8, chunk=4000):
    """<H_B> of the 2^3S state itself by the same density (`u_sums` with one component), on
    quadrature.symmetric_rule. By identity (*) it must equal <H4> = E4 (R3's value from exact matrices,
    eq_23S.json): a test of the typed density, all four parts, on a two-electron function with its cusps.
    Returns (<H_B>, its four parts, the quadrature norm over the exact norm minus 1)."""
    import quadrature as qd
    import second_order
    from states import solve_state
    st = solve_state("2^3S", omega)
    x = np.array([float(v.mid()) for v in st.x])[:, None]
    r1, r2, r, w, *_ = qd.symmetric_rule(order)
    acc = dict.fromkeys(NAMES, 0.0)
    for s0 in range(0, r1.size, chunk):
        sl = slice(s0, s0 + chunk)
        x1, x2, xr = r1[sl], r2[sl], r[sl]
        val, g1, g2, l1, l2 = second_order.basis_fields(st.basis, "S", x1, x2, xr)
        ur = qd.frame(x1, x2, xr)[2] / xr[:, None]
        part = u_sums(*(np.tensordot(a, x, axes=([1], [0])) for a in (val, g1, g2, l1, l2)), x1, x2, xr, ur, w[sl],
                      float(st.energy.mid()))
        for name in NAMES:
            acc[name] += float(part[name][0])
    norm = acc["uu"]
    parts = {name: acc[name] / norm for name in NAMES if name.startswith("hb")}
    return sum(parts.values()), parts, norm / (2 * math.pi**2 * float(st.s.mid())) - 1


_W = {}


def _worker(span):
    import el2_helium as el2
    import quadrature as qd
    import second_order
    ev, pb, C, (r1, r2, r, w), chunk, energy = (_W[k] for k in ("ev", "pb", "C", "rule", "chunk", "E"))
    N, K = C.shape
    acc = {name: np.zeros(K) for name in NAMES}
    vec = np.zeros((N, 2))
    for s0 in range(span[0], span[1], chunk):
        sl = slice(s0, min(s0 + chunk, span[1]))
        x1, x2, x, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, dpsi, _, _, _ = el2.psi_fields(ev, x1, x2, x)
        val, g1, g2, l1, l2 = second_order.basis_fields(pb, "P", x1, x2, x)
        qy = -(Z / 4) * (1 / x1 + 1 / x2) + 1 / (2 * x)
        proj = np.einsum("nNm,nm->nN", val, dpsi)
        vec += proj.T @ np.stack([ww, ww * qy], axis=1)
        vr = qd.frame(x1, x2, x)[2]
        ur = vr / x[:, None]
        part = u_sums(np.tensordot(val, C, axes=([1], [0])), np.tensordot(g1, C, axes=([1], [0])),
                      np.tensordot(g2, C, axes=([1], [0])), np.tensordot(l1, C, axes=([1], [0])),
                      np.tensordot(l2, C, axes=([1], [0])), x1, x2, x, ur, ww, energy)
        for name in NAMES:
            acc[name] += part[name]
    return acc, vec


def pointwise(state, p_basis, C, rule, energy, chunk=600, workers=1):
    """The sums of `u_sums` for the columns of C (N, K), and the vectors b_N and qy_N, all in the solvers'
    normalization (divided by 3 * 2 pi^2)."""
    from hessian import Evaluator2
    r1, r2, r, w = rule[:4]
    _W.update(ev=Evaluator2(state.float_coefficients()), pb=p_basis, C=np.ascontiguousarray(C),
              rule=(r1, r2, r, w), chunk=chunk, E=float(energy))
    n = r1.size
    if workers <= 1:
        parts = [_worker((0, n))]
    else:
        edges = np.linspace(0, n, 8 * workers + 1).astype(int)
        spans = [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, spans, chunksize=1)
    scale = 1 / (3 * 2 * math.pi**2)
    sums = {name: sum(p[0][name] for p in parts) * scale for name in NAMES}
    vec = sum(p[1] for p in parts) * scale
    return sums, vec[:, 0], vec[:, 1], int(n)


# ------------------------------------------------------------------------------------------------
# The pseudostates, with their coefficients

def whiten(S, mats, vectors, prec=512):
    """M with M S M^T = 1 (el2_pl2.chol_inverse, arb), the whitened matrices M A M^T as doubles and the
    whitened vectors M v as doubles. Returns (M as arb_mat, [A'], [v'], orthonormality defect)."""
    import flint
    import el2_pl2
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa = flint.arb_mat(S)
        M = el2_pl2.chol_inverse(Sa)
        n = Sa.nrows()
        resid = (M * Sa * M.transpose()).mid()
        ortho = max(abs(float((resid[i, j] - (1 if i == j else 0)).mid())) for i in range(n) for j in range(n))
        Mt = M.transpose()
        out = []
        for A in mats:
            Ap = (M * flint.arb_mat(A) * Mt).mid()
            Ad = np.array([[float(Ap[i, j].mid()) for j in range(n)] for i in range(n)])
            out.append(0.5 * (Ad + Ad.T))
        vs = []
        for v in vectors:
            mv = M * el2_pl2._col(v)
            vs.append(np.array([float(mv[i, 0].mid()) for i in range(n)]))
        return M, out, vs, ortho
    finally:
        flint.ctx.prec = old


def primitive_coefficients(M, Yc, prec=512):
    """C = M^T Yc in arb, returned as doubles: the columns of Yc are coefficients over the whitened basis."""
    import flint
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n, K = Yc.shape
        Y = flint.arb_mat([[flint.arb(float(Yc[i, j])) for j in range(K)] for i in range(n)])
        C = M.transpose() * Y
        return np.array([[float(C[i, j].mid()) for j in range(K)] for i in range(n)])
    finally:
        flint.ctx.prec = old


EDGES = [1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 50, 70, 100, 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000]


def gl_grid(edges=EDGES, n=5):
    """Gauss-Legendre nodes for int_0^K f(k) dk at every K of `edges`: one panel [0, edges[0]] in k, then one
    panel in ln k between neighbouring edges. Returns (k, w, last) with
    sum(w[:last[j]] * f(k[:last[j]])) ~ int_0^edges[j] f dk."""
    x, wx = np.polynomial.legendre.leggauss(n)
    ks, ws, last = list(0.5 * edges[0] * (x + 1)), list(0.5 * edges[0] * wx), [n]
    for lo, hi in zip(edges[:-1], edges[1:]):
        a, b = math.log(lo), math.log(hi)
        k = np.exp(0.5 * (b - a) * x + 0.5 * (b + a))
        ks += list(k)
        ws += list(0.5 * (b - a) * wx * k)                             # dk = k dt
        last.append(len(ks))
    return np.array(ks), np.array(ws), last


def _closed(x):
    """ln(1 + x) + 1/(1 + x) - 1 = int_0^x t/(1 + t)^2 dt, without the cancellation at small x (the series
    x^2/2 - 2 x^3/3 + 3 x^4/4 - ... below 0.01). The first version of `low_integrals` used the plain formula; its
    rounding, times omega^2, showed as 7e-6 in the guard at K = 0.001 (run 10, NOTES.md 18g)."""
    x = np.asarray(x, float)
    xs = np.minimum(x, 0.01)
    series = sum((-1) ** n * (n - 1) / n * xs**n for n in range(2, 12))
    return np.where(x < 0.01, series, np.log1p(x) + 1 / (1 + x) - 1)


def low_integrals(row):
    """F_ver(K) = int_0^K k P_ver dk at the edges of a row built with --gl, by its Gauss-Legendre weights; and
    the same quadrature on two pieces whose integral is known in closed form from the pseudostates,
    int_0^K k sum_n beta_n^2 f_n/(omega_n + k)^2 dk = sum_n beta_n^2 f_n [ln(1 + K/omega_n) + omega_n/(omega_n + K) - 1]
    with f_n = omega_n^2 (the square term) and f_n = 1 (<u|u>): the guards of the k quadrature (relative)."""
    g = row["gl"]
    k, w = np.array(row["k"]), np.array(g["weights"])
    om, be = np.array(row["omegas"]), np.array(row["beta"])
    kp = np.array(row["k_P_ver"])
    out = {"K": g["edges"], "F_ver": [], "guard_square": [], "guard_uu": []}
    sq = k * np.sum((be[None, :] * om[None, :] / (om[None, :] + k[:, None]))**2, axis=1)
    uu = k * np.sum((be[None, :] / (om[None, :] + k[:, None]))**2, axis=1)
    for K, m in zip(g["edges"], g["last"]):
        closed = _closed(K / om)
        out["F_ver"].append(float(np.sum(w[:m] * kp[:m])))
        out["guard_square"].append(float(np.sum(w[:m] * sq[:m]) / np.sum(be**2 * om**2 * closed) - 1))
        out["guard_uu"].append(float(np.sum(w[:m] * uu[:m]) / np.sum(be**2 * closed) - 1))
    return out


def _closed_first(x):
    """x - ln(1 + x) = int_0^x t/(1 + t) dt, without the cancellation at small x (the series
    x^2/2 - x^3/3 + x^4/4 - ... below 0.01)."""
    x = np.asarray(x, float)
    xs = np.minimum(x, 0.01)
    series = sum((-1) ** n / n * xs**n for n in range(2, 12))
    return np.where(x < 0.01, series, x - np.log1p(x))


def pwf_low_integral(row, K):
    """F_pwf(K) = int_0^K k P_pwf dk of a stored row of el1_pwf.py, in closed form from its pseudostates:
    k P_pwf = -(6/s) k sum_n alpha_n beta_n/(omega_n + k) (el1_pwf.kp_row), so
    F_pwf(K) = -(6/s) sum_n alpha_n beta_n omega_n [K/omega_n - ln(1 + K/omega_n)].
    The partner of `low_integrals`'s F_ver(K) in the low integral of the rule for E_L1 (NOTES.md 18i). Written at
    the end of run 10 and tested on made-up pseudostates only: run 10 did not apply it to a helium row."""
    om, al, be = (np.array(row[key], float) for key in ("omegas", "alpha", "beta"))
    return float(-6 / row["s"] * np.sum(al * be * om * _closed_first(K / om)))


def assemble(ks, omegas, beta, exact, sums, qy_w, Y, s, energy, e4, p2_exact, charge=Z):
    """P_ver(k) on the grid from the exact pieces and the pointwise H_B sums. Returns a dict of lists.
    exact: {"V": V', "W": W'} whitened; beta = Y^T M b; qy_w = M qy (whitened)."""
    ks = np.asarray(ks, float)
    amp = -beta[None, :] / (omegas[None, :] + ks[:, None])           # coefficients of u_k over the pseudostates
    yc = Y @ amp.T                                                    # (n, K): over the whitened basis
    uu = np.sum(amp**2, axis=1)
    ne = np.einsum("ik,ij,jk->k", yc, exact["V"], yc)
    ee = np.einsum("ik,ij,jk->k", yc, exact["W"], yc)
    tt = np.einsum("ik,ij,jk->k", yc, exact["T"], yc)
    qb = -energy / 2 * uu - charge / 4 * ne + ee / 2                  # C^T Q_B C
    bu = np.sum(amp * beta[None, :], axis=1)                          # b^T C = -sum beta^2/(omega + k)
    qyu = qy_w @ yc                                                   # qy^T C
    hb = sums["hb_pot"] + sums["hb_lap"] + sums["hb_pfp"] + sums["hb_oo"]
    square = 1.5 / s * np.sum((beta[None, :] * omegas[None, :] / (omegas[None, :] + ks[:, None]))**2, axis=1)
    closure = 3 * float(np.sum(beta**2)) / s
    main = (3 / s) * (hb - e4 * uu - 2 * ks * qb - 2 * (-energy / 2 * bu + qyu))
    pver = main - square
    return {"k": [float(k) for k in ks], "P_ver": [float(v) for v in pver], "k_P_ver": [float(v) for v in ks * pver],
            "parts": {"hb": [float(v) for v in 3 / s * hb], "minus_E4_uu": [float(v) for v in -3 / s * e4 * uu],
                      "minus_2k_QB": [float(v) for v in -6 / s * ks * qb],
                      "minus_2_QB_dpsi_u": [float(v) for v in -6 / s * (-energy / 2 * bu + qyu)],
                      "minus_half_square": [float(v) for v in -square]},
            "closure_P2": closure, "P2_exact": p2_exact, "defect_delta": p2_exact - closure,
            "exact": {"uu": [float(v) for v in uu], "ne": [float(v) for v in ne], "ee": [float(v) for v in ee],
                      "T": [float(v) for v in tt]},
            "coefficients_whitened": yc}


def build(args):
    import flint
    import el2_helium as el2
    import el2_pl2
    import parallel_build
    from bethe_log import gradient_matrix
    from recoil_e5 import p2_matrix
    from states import solve_state
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    s = float(st.s.mid())
    energy = float(st.energy.mid())
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        _, P2 = p2_matrix(st.basis)
        p2_exact = float(((xa.transpose() * flint.arb_mat(P2) * xa)[0, 0] / st.s).mid())
    finally:
        flint.ctx.prec = old
    ladder = el2_pl2.LADDER[:args.rungs] + [str(5120 * 2 ** j) for j in range(1, args.extra + 1)]
    if args.low:
        ladder = ["5"] + ladder
    pb = el2_pl2.family_basis(args.omega_p, ladder, args.amax, args.cmax, bulk44=args.bulk44)
    NP = len(pb)
    S, T, V, W = parallel_build.components_p(pb, workers=args.workers)
    H = T - int(Z) * V + W
    flint.ctx.prec = 512
    try:
        bx = flint.arb_mat(gradient_matrix(pb, st.basis)) * xa
    finally:
        flint.ctx.prec = old
    bx = [bx[i, 0] for i in range(NP)]
    bxf = np.array([float(v.mid()) for v in bx])
    t1 = time.time()
    print(f"2^3S Omega_S = {args.omega_s} (N = {len(st.basis)}); 3P basis Omega_P = {args.omega_p}, ladder {ladder[0]} "
          f"to {ladder[-1]}, bulk44 = {args.bulk44}: N = {NP}; exact matrices and b: {t1 - t0:.0f} s", flush=True)
    M, (Hw, Vw, Ww, Tw), (bw,), ortho = whiten(S, [H, V, W, T], [bx])
    vals, Y = np.linalg.eigh(Hw)
    omegas = vals - energy
    beta = Y.T @ bw
    gl = None
    if getattr(args, "gl", None):
        ks, gw, last = gl_grid(n=args.gl)
        gl = {"edges": EDGES, "n": args.gl, "weights": [float(v) for v in gw], "last": last}
    else:
        ks = np.array(args.kgrid if args.kgrid else KGRID, float)
    amp = -beta[None, :] / (omegas[None, :] + ks[:, None])
    C = primitive_coefficients(M, Y @ amp.T)
    t2 = time.time()
    print(f"pseudostates and the coefficients of u_k at {ks.size} k: {t2 - t1:.0f} s; orthonormality {ortho:.1e}; "
          f"max |C| = {np.max(np.abs(C)):.2e}", flush=True)
    radii = el2_pl2.steep_radii(ladder, args.reach)
    sums, bq, qy, npts = pointwise(st, pb, C, el2.steep_rule(args.order, radii), energy, chunk=args.chunk,
                                   workers=args.workers)
    t3 = time.time()
    print(f"pointwise sums (order {args.order}, {npts} points): {t3 - t2:.0f} s", flush=True)
    flint.ctx.prec = 512
    try:
        mq = M * el2_pl2._col(list(qy))
        qy_w = np.array([float(mq[i, 0].mid()) for i in range(NP)])
    finally:
        flint.ctx.prec = old
    e4 = float(json.loads((ROOT / "helium" / "w2" / "eq_23S.json").read_text())["values"]["E4"])
    res = assemble(ks, omegas, beta, {"V": Vw, "W": Ww, "T": Tw}, sums, qy_w, Y, s, energy, e4, p2_exact)
    res.pop("coefficients_whitened")
    ex = res["exact"]
    rel = lambda a, b: [float(x / y - 1) for x, y in zip(a, b)]                   # noqa: E731
    checks = {"b_quadrature_error": float(np.max(np.abs(bq - bxf)) / np.max(np.abs(bxf))),
              "uu": rel(sums["uu"], ex["uu"]), "ne": rel(sums["ne"], ex["ne"]), "ee": rel(sums["ee"], ex["ee"]),
              "T_from_gradients": rel(sums["t_grad"], ex["T"]), "T_from_laplacians": rel(sums["t_lap"], ex["T"])}
    row = {"label": "TRIAL row (estimates, diagnostics); no value of E_L1; P_ver only",
           "omega_s": args.omega_s, "N_S": len(st.basis), "E": energy, "s": s, "E4": e4,
           "omega_p": args.omega_p, "ladder": ladder, "amax": args.amax, "cmax": args.cmax, "bulk44": args.bulk44,
           "N_P": NP, "order": args.order, "points": npts, "reach": args.reach, "orthonormality": ortho,
           "max_abs_C": float(np.max(np.abs(C))), "checks": checks,
           "hb_sums": {name: [float(v) for v in 3 / s * sums[name]] for name in NAMES if name.startswith("hb")},
           "seconds": {"matrices": t1 - t0, "pseudostates": t2 - t1, "pointwise": t3 - t2}, **res,
           "omegas": [float(v) for v in omegas], "beta": [float(v) for v in beta]}
    if gl:
        row["gl"] = gl
        row["low_integrals"] = low_integrals(row)
        print("  F_ver(K) = int_0^K k P_ver dk at K = 100, 300, 1000, 3000:",
              [round(row["low_integrals"]["F_ver"][EDGES.index(K)], 6) for K in (100, 300, 1000, 3000)])
        print("  guards of the k quadrature (largest relative error, square term and <u|u>):",
              max(abs(v) for v in row["low_integrals"]["guard_square"]), max(abs(v) for v in row["low_integrals"]["guard_uu"]))
    worst = {k: (v if isinstance(v, float) else float(np.max(np.abs(v)))) for k, v in checks.items()}
    print("  checks (largest relative difference from the exact matrices over the k grid):", worst, flush=True)
    print(f"  closure of <P^2>: {res['closure_P2']:.9f}; exact: {p2_exact:.9f}; defect {res['defect_delta']:.2e}")
    print("  k:        " + "".join("%12g" % k for k in ks))
    print("  k P_ver:  " + "".join("%12.5f" % v for v in res["k_P_ver"]), flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


def table(files, out=None):
    """The stored trial rows, and next to them the exactly known P_ver of He+(1s) (run 1's
    hydrogen_el.responses at Z = 2) scaled by the density at the nucleus, B_1/(sqrt(2) Z^5). A look, not a
    test and not a value."""
    import flint
    import hydrogen_el as hel
    rows = [json.loads(pathlib.Path(f).read_text()) for f in files]
    rows = [r for r in rows if "gl" not in r]                # rows on Gauss-Legendre nodes: see low_integrals
    rows.sort(key=lambda r: (r["omega_s"], r["N_P"], r["order"]))
    b1 = float(json.loads((HERE / "el1_a1_23S.json").read_text())["B1_C1"]["B1"]["value"])
    ratio = b1 / (math.sqrt(2) * Z**5)
    L = ["W3 run 10: P_ver(k) of helium 2^3S, the stored TRIAL rows of el1_ver.py (estimates; diagnostics; no value",
         "of E_L1 is formed; nothing here is compared with a published number)", ""]
    for r in rows:
        ks = r["k"]
        old = flint.ctx.prec
        flint.ctx.prec = 256
        try:
            hyd = [float((flint.arb(k) * hel.responses(2, k, parts=(1,))["ver"]).mid()) for k in ks]
        finally:
            flint.ctx.prec = old
        c = r["checks"]
        L.append(f"S{r['omega_s']} (N_S = {r['N_S']}) / P{r['omega_p']} (N_P = {r['N_P']}, ladder {r['ladder'][0]} to "
                 f"{r['ladder'][-1]}, bulk44 = {r['bulk44']}, order {r['order']}, {r['points']} points): seconds "
                 + " + ".join(f"{v:.0f}" for v in r["seconds"].values()))
        L.append(f"   b by quadrature against the exact b: {c['b_quadrature_error']:.1e};  closure of <P^2> "
                 f"{r['closure_P2']:.9f}, exact {r['P2_exact']:.9f}, defect {r['defect_delta']:.2e};  max |C| {r['max_abs_C']:.1e}")
        L.append("   %10s" % "k" + "".join("%12g" % k for k in ks))
        for key, name in (("uu", "<u|u>"), ("ne", "<u|1/r1+1/r2|u>"), ("ee", "<u|1/r|u>"), ("T_from_gradients", "<u|T|u>, gradients"),
                          ("T_from_laplacians", "<u|T|u>, Laplacians")):
            L.append("   pointwise/exact - 1, %-22s" % name + "".join("%10.1e" % v for v in c[key]))
        L.append("   %-24s" % "k P_ver" + "".join("%12.6f" % v for v in r["k_P_ver"]))
        L.append("   %-24s" % "sqrt(k) k P_ver" + "".join("%12.5f" % (math.sqrt(k) * v) for k, v in zip(ks, r["k_P_ver"])))
        L.append("   %-24s" % "He+(1s) exact, scaled" + "".join("%12.6f" % (ratio * v) for v in hyd))
        L.append("   %-24s" % "ratio to it" + "".join("%12.5f" % (v / (ratio * h)) for v, h in zip(r["k_P_ver"], hyd)))
        for name, vals in r["parts"].items():
            L.append("   k * %-20s" % name + "".join("%12.5f" % (k * v) for k, v in zip(ks, vals)))
        L.append(f"   (-B_1 = {-b1:.5f}; the defect's term in k P_ver is -k delta/2 = "
                 + ", ".join("%.2e" % (-k * r["defect_delta"] / 2) for k in ks[-4:]) + " at the last four k)")
        L.append("")
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def sum_table(pwf_file, ver_file, out=None):
    """k P_L1 = k P_pwf + k P_ver from one stored row of el1_pwf.py and one of this file on the same S and 3P
    bases, next to the exact He+(1s) response (run 1) scaled by the density at the nucleus, and what is left
    after the four large-k terms with OUR constants: A_1 of the same S basis (rule A1's row), B_1, C_1, and
    D_1 of rule D1 (whose verdict is "in between"; NOTES.md 16d', 17c). A look at trial rows: no value of E_L1
    is formed, and nothing is compared with a published number."""
    import flint
    import sympy as sp
    import el1_pwf
    import hydrogen_el as hel
    pw, ve = json.loads(pathlib.Path(pwf_file).read_text()), json.loads(pathlib.Path(ver_file).read_text())
    for key in ("omega_s", "omega_p", "ladder", "bulk44", "N_P", "amax", "cmax"):
        assert pw[key] == ve[key], key
    ks = np.array(ve["k"])
    kpw, kve = el1_pwf.kp_row(pw, ks), np.array(ve["k_P_ver"])
    a1 = el1_pwf.own_a1(pw["omega_s"])
    cst = json.loads((HERE / "el1_a1_23S.json").read_text())["B1_C1"]
    b1, c1 = float(cst["B1"]["value"]), float(cst["C1"]["value"])
    d1 = float(json.loads((HERE / "el1_d1_23S.json").read_text())["rule"]["value"])
    ratio = b1 / (math.sqrt(2) * Z**5)
    hc = {k_: float(sp.N(v, 30)) for k_, v in hel.constants(2)[1].items()}
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        hy = [hel.responses(2, float(k), parts=(1,)) for k in ks]
        hpw = np.array([float((flint.arb(float(k)) * h["pwf"]).mid()) for k, h in zip(ks, hy)])
        hve = np.array([float((flint.arb(float(k)) * h["ver"]).mid()) for k, h in zip(ks, hy)])
    finally:
        flint.ctx.prec = old
    rest = ks * (kpw + kve - a1 - b1 / np.sqrt(ks)) - c1 * np.log(ks) - d1
    hrest = ks * (hpw + hve - hc["A"] - hc["B"] / np.sqrt(ks)) - hc["C"] * np.log(ks) - hc["D"]
    fmt = lambda v: "".join("%12.6f" % x for x in v)                              # noqa: E731
    L = [f"W3 run 10: k P_L1 = k P_pwf + k P_ver of helium 2^3S on common TRIAL rows (estimates; diagnostics; no value of",
         "E_L1 is formed; nothing here is compared with a published number)",
         f"rows: {pathlib.Path(pwf_file).name} (P_pwf, order {pw['order']}) and {pathlib.Path(ver_file).name} (P_ver, order "
         f"{ve['order']}); Omega_S = {pw['omega_s']}, N_P = {pw['N_P']}",
         f"our constants: A_1 = {a1:.9f} (this S basis, rule A1's row), B_1 = {b1:.9f}, C_1 = {c1:.9f}, D_1 = {d1:.7f} "
         f"(rule D1, 'in between'); density ratio {ratio:.6f}", "",
         "%-34s" % "k" + "".join("%12g" % k for k in ks),
         "%-34s" % "k P_pwf" + fmt(kpw), "%-34s" % "k P_ver" + fmt(kve), "%-34s" % "k P_L1" + fmt(kpw + kve),
         "%-34s" % "k P_L1 - A_1" + fmt(kpw + kve - a1),
         "%-34s" % "He+: ratio (k P_L1 - A_1)" + fmt(ratio * (hpw + hve - hc["A"])),
         "%-34s" % "sqrt(k) (k P_L1 - A_1)   [B_1]" + fmt(np.sqrt(ks) * (kpw + kve - a1)),
         "%-34s" % "rest = k(kP_L1-A-B/sqrt k)-C ln k-D" + fmt(rest),
         "%-34s" % "He+: ratio * rest" + fmt(ratio * hrest),
         "%-34s" % "rest - ratio * rest(He+)" + fmt(rest - ratio * hrest), ""]
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check")
    rg = sub.add_parser("reguard")
    rg.add_argument("files", nargs="+")
    st = sub.add_parser("sum")
    st.add_argument("pwf")
    st.add_argument("ver")
    st.add_argument("--out")
    t = sub.add_parser("table")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6)
    b.add_argument("--omega-p", type=int, default=4)
    b.add_argument("--rungs", type=int, default=99)
    b.add_argument("--extra", type=int, default=0)
    b.add_argument("--low", action="store_true", help="a rung at 5 below the ladder (run 4's repair)")
    b.add_argument("--bulk44", type=int, help="the bulk set of the state's second exponent pair (4, 4), to this Omega")
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cmax", type=int, default=1)
    b.add_argument("--order", type=int, default=6)
    b.add_argument("--reach", type=float, default=64.0)
    b.add_argument("--chunk", type=int, default=600)
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--kgrid", type=float, nargs="*")
    b.add_argument("--gl", type=int, help="Gauss-Legendre nodes per panel of EDGES instead of a k grid; stores F_ver(K)")
    b.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "check":
        print("identity (*) pointwise, coefficients of lhs - rhs:", check_identity())
        print("one electron, weak sense, lhs - rhs:", weak_identity_one_electron())
        print("<H_B> of 2^3S (Omega = 6, order 8), its parts, the norm:", hb_mean_on_state())
    elif args.cmd == "table":
        table(args.files, args.out)
    elif args.cmd == "sum":
        sum_table(args.pwf, args.ver, args.out)
    elif args.cmd == "reguard":
        for f in args.files:                      # recompute F_ver and the guards of stored --gl rows (no new points)
            row = json.loads(pathlib.Path(f).read_text())
            row["low_integrals"] = low_integrals(row)
            pathlib.Path(f).write_text(json.dumps(row) + "\n")
            li = row["low_integrals"]
            print(f, "largest guards:", max(abs(v) for v in li["guard_square"]), max(abs(v) for v in li["guard_uu"]))
    else:
        build(args)


if __name__ == "__main__":
    main()
