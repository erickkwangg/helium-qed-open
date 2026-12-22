#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), E_L1: the second-order term S_2 = <H_A G' W> of the large-k constant D_1 for a P
state, with a multiplier BY PART on both sides, and D_1 of 2^3P. Run 25 (2026-12-22). The one-electron part
is exact (SymPy); every helium number is an **estimate**.

SOURCE. YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex): D_1 (lines 738-753), H_A (label `eq:HA`). W =
r1vec/r1^3 . grad1 + r2vec/r2^3 . grad2. The formula is el1_d1.py's (run 8, NOTES.md 16d) with two different
multipliers, written out here:

    f = (H_A - <H_A>) psi,   w = (W - <W>) psi,   G' = 1/(E - H)',
    Q_A psi, Q_W psi: two functions, minus the parts of G' f and of G' w that the basis describes poorly,
    g_A = (H - E) Q_A psi,   g_W = (H - E) Q_W psi,   ft = f - g_A,   wt = w - g_W,
    chi_wt = G' wt   (in the state's own basis; its right-hand side by quadrature),

    S_2 = <chi_wt|ft> - [<Q_W psi|H_A psi> - <H_A><Q_W psi|psi>] - [<Q_A psi|W psi> - <W><Q_A psi|psi>]
          + <g_A|Q_W psi>.

(From <f|G'|w> with G' g = -(Q psi - <Q psi|psi> psi) for an eigenfunction psi, and <psi|ft> = <psi|wt> = 0.
With Q_W = (4/Z) Q_A = (4/Z) Q_L it is run 8's formula.) The formula holds for ANY pair of multipliers; they
decide how much of the two perturbed functions the basis has to describe.

THE MULTIPLIERS BY PART (el1_p_a1.py, NOTES.md 32d, 32e). psi_m = A_m + B_m, A_m = r_1m F(r1, r2, r12),
B_m = -r_2m F(r2, r1, r12). At nucleus 1, A is a p wave at leading order and B an s wave; at nucleus 2 the
other way round.
    H_A side:  Q_A psi = [q_1(r1) + q_0(r2)] A + [q_0(r1) + q_1(r2)] B,   q_0 = (Z^2/2) ln r,
               q_1 = (Z^2/3) ln r - (Z/4)/r                       (rule A1P's multiplier);
    W side:    Q_W psi = [p_1(r1) + p_0(r2)] A + [p_0(r1) + p_1(r2)] B,   p_0 = 2Z ln r,   p_1 = 1/r
               (el1_p_a1.multiplier_w: for a p wave W psi = (H - E)(psi/r) exactly, with no logarithm).
Both are `multiplied` below with (lam0, lam1, mu): q = lam0 ln r on an s wave, lam1 ln r - mu/r on a p wave.
What this leaves in, on both sides: the part of B that is a p wave at nucleus 1 (of relative order r1, from
its dependence on r12) is treated as an s wave, and the same for A at nucleus 2. That is the kind of term
that made S_2 of 2^3S creep (NOTES.md 17c, 17c').

EXACT TEST OF THE FORMULA (`formula_one_electron`; SymPy; --check and tests/test_w3_el1_p_s2.py). On the
nodeless hydrogen-like 2p and 3d functions with Q_A = q_l and Q_W = kappa/r: for kappa = 1 the W side is
exact (wt = 0); for kappa != 1, chi_wt = (kappa - 1)(1/r - <1/r>) psi in closed form and every term of the
formula is nonzero. The formula must give el1_p_a1.one_electron_s2: 5 Z^5/384 (2p), Z^5/2916 (3d).

A ROW (`s2_row_p`; `ea_prime.log_rule` of order n; sums over the three Cartesian components).
Pass 1: the vectors <Phi_n|W psi>, <Phi_n|g_W>, <Phi_n|psi> over the 3P^o basis (values of the basis
functions only, summed in blocks of `block` points in double precision), and every integral over psi.
Then chi_wt from the exact matrices S and H = T - Z V + W of the basis (512-bit arb, el1_d1.solve_rhs).
Pass 2: chi_wt at the points, <chi_wt|H_A psi> (el1_a1.integrands) and <chi_wt|g_A>.
Three routes on the H_A side, all with the same chi_wt (so they cost nothing extra): "parts" (the formula
above), "s" (Q_A = Q_L = (Z^2/2)(ln r1 + ln r2) on the whole function, run 8's), "plain" (Q_A = 0).
Guard quantities (identities; none looks at a published number): the quadrature norm against the exact
one; the vector <Phi_n|psi> against the exact S x; <chi_wt|psi> = 0; <chi_wt|W psi> from the vectors
against the pointwise sum; and <g_A|Q_W psi> = <Q_A psi|g_W>, true for any psi (H - E is symmetric): it
tests both typed g's and the quadrature at the nuclei. Reported, not guards: <psi|g_A>, <psi|g_W> (they
hold the state's own residual), <W> + Q1 (zero for an exact state), <H_A>.

RULE S2P (fixed here; pushed before any S_2 or D_1 of helium 2^3P is computed, printed or stored; rule R0
of NOTES.md)
- State: 2^3P on H3's double basis (states.STATE_SETUPS); `ea_prime.log_rule`. Rows (Omega, order, block):
  (6, 10, 20000), (7, 10, 20000), (8, 10, 20000), (9, 10, 20000), (10, 10, 20000); for the rounding
  (9, 10, 7000) and (10, 10, 7000); for the quadrature (8, 12, 20000).
- The top: Omega = 10 if every guard passes on both of its rows; otherwise Omega = 9 if every guard passes
  on both of ITS rows; otherwise no value. (Run 9 met rounding in the double-precision vectors at N = 658;
  here N = 572 at Omega = 10 and 444 at Omega = 9. The fall-back is fixed now so that a failure at the top
  does not cost the value.) The rows two units below the top and the order-12 row must pass as well.
- Value: S_2 by the route "parts" at the top, order 10, blocks of 20000.
- u, added linearly:
  (a) SIX times |S_2(top) - S_2(top - 2)|. Not twice: run 9 found that S_2 of 2^3S creeps (steps of about
      1e-5 per unit of Omega that do not shrink), so twice the last step has no support for this kind of
      sum. The factor is a judgment from the three cases this project has: the remainder of S_2(2^3S) at
      Omega = 10 that the published D_1 implies is 4.4 of its last steps (if the first-order terms are
      right; NOTES.md 17a); R3's E'_A without its third term lay 1.2 (Omega = 10) and 4.3 (Omega = 12)
      last steps from the sum with it (NOTES.md 17c').
  (b) |S_2(8, order 12) - S_2(8, order 10)|;
  (c) |S_2(top, blocks of 7000) - S_2(top, blocks of 20000)|;
  (d) |route "s" - route "parts"| at the value's row.
- Guards on every row used (any failure on a row the rule needs: no value, or the fall-back above):
  (i) norm_rel within 1e-8; (ii) vec_psi within 1e-7; (iii) |<chi_wt|psi>| within 3e-7;
  (iv) chi_w_rel within 1e-6; (v) |<g_A|Q_W psi> - <Q_A psi|g_W>| within 1e-6.
  Over the rows: (vi) |s - parts| at the top is below the same at Omega = 6.
  (i), (ii) and (iv) are rule S2's limits (run 8). (iii) is three times rule S2's 1e-7, on purpose: run 9
  found this guard far more sensitive to the rounding of the vectors than S_2 is (at Omega = 11 of 2^3S it
  read 1.0046e-7 and failed while the two block sizes agreed to 3e-9 in S_2; at 5.9e-7 and 6.4e-5 the block
  sizes differed by 1e-4), and here the rounding is also measured in S_2 itself, by term (c). (v) is new;
  its limit is rule A1P's for its own new identity, set after the smoke rows below.
- Our own rows seen before the push (el1_p_s2_smoke.json; `smoke_view`: guard quantities and DIFFERENCES
  between routes; no S_2 of helium was printed, read or stored): Omega = 4 at orders 6, 8, 10 and Omega = 6
  at orders 8, 10. Seen at order 10: norm_rel -2.7e-11; vec_psi 5.1e-10 (Omega = 4) and 1.7e-9 (Omega = 6);
  <chi_wt|psi> -5.6e-10; chi_w_rel 2e-15; (v) -2.8e-10 and -2.9e-10 (-1.8e-7 at order 8, -7.1e-5 at order
  6: it falls by 400 to 600 per step of the order, so both typed g's are right). s - parts -2.03e-3
  (Omega = 4) and -3.85e-4 (Omega = 6); plain - parts +6.9e-3 and +2.9e-3. <psi|g_A> -5.9e-5 and -4.2e-6
  (rule A1P's rows had the same), <psi|g_W> -1.2e-4 and -8.1e-6. Timings: 122 s (Omega = 4) and 136 s
  (Omega = 6) at order 10 with four jobs on four cores; the largest basis is chosen from these timings and
  from run 9's rounding (N = 658 failed).
- Reported, not guards: the three routes on every row, the unit steps (creeping or not), <H_A>, <W> + Q1.
- There is no published S_2: nothing is compared. D_1 follows under rule D1P.

RULE D1P (fixed here, with rule S2P; `helium_d1_p`). YPP18's D_1 as el1_d1.d1_assemble reads it (run 8's
reading of the first-order bracket in PYP21 Table 4's operators; the same code as rule D1), with:
- the eighteen operators of the 2^3P column of helium/checks/h5/assemble_h5.json (`ours`, with their u);
- E at Omega = 18 of helium/checks/h5/results_h5_23P.json, u = twice its change from Omega = 16;
- E4 = <H_A> of rule S2P's value row (our own regularized operator on our own state; for 2^3S that agreed
  with R3's E4 to 3e-9), u = twice its change from the row two units below plus its change with the order
  at Omega = 8;
- S_2 and its u from rule S2P.
  u = sum of |dD_1/d input| u(input). Guards: all inputs finite; rule S2P gave a value; |<W> + Q1| of the
  value row within 1e-4 (the state of the row against H5's delta function).
- Then, and only after the value is pushed: compare_el1_p_constants.py compares it with YPP18 Table 1's D_1
  of 2^3P under the section 2 rule. An intermediate row of the preregistered E_L, not the confirmatory total.
- WHAT I KNEW when these rules were written. NOT BLIND: run 8 printed all of YPP18's Table 1; the published
  D_1 of 2^3P is -127.498 493 92(10) (NOTES.md section 16, read today). I know that D_1 of 2^3S came out
  "in between" (ours 3.35e-4 above the published value) and that its S_2 creeps. I have NOT formed, from the
  published D_1 and the other inputs, the S_2 that it would imply for 2^3P, and no S_2 of helium 2^3P was
  printed, read or stored before this rule was pushed: the smoke rows show guard quantities and differences
  between routes only (`smoke_view`).
- What the reading of the first-order bracket has and has not been tested on: the one-electron 1s limit
  (exact), and the 2^3S comparison, which came out "in between". For a P state the term (Z/8) Q51 is not
  zero (Q51 with YPP18's projection, as in rule D3, whose 2^3P value agreed with Table 1).
- What I expect: a creep like that of 2^3S, so u(S_2) of the order of 1e-4 and u(D_1) of the order of 4e-4;
  the verdict may again be "in between".

    python helium/w3/el1_p_s2.py --check
    python helium/w3/el1_p_s2.py --smoke --omega 4 --order 6
    python helium/w3/el1_p_s2.py --rows --omega 10 --orders 10 --blocks 20000 7000 --out rows_10.json
    python helium/w3/el1_p_s2.py --assemble helium/w3/el1_p_s2_rows/*.json --out helium/w3/el1_s2_23P.json
    python helium/w3/el1_p_s2.py --d1 --out helium/w3/el1_d1_23P.json
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for _p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / _p))

import el1_p_a1  # noqa: E402

Z = 2
_r = el1_p_a1._r
A_SIDE = (Z**2 / 2, Z**2 / 3, Z / 4)        # (lam0, lam1, mu): q_0 = lam0 ln r, q_1 = lam1 ln r - mu/r
W_SIDE = (2.0 * Z, 0.0, -1.0)               # p_0 = 2Z ln r, p_1 = 1/r


# ------------------------------------------------------------------------------------------------
# The formula with two multipliers, exact on the nodeless one-electron functions
# ------------------------------------------------------------------------------------------------
def formula_one_electron(charge, l, kappa=1):
    """Exact: the formula of the docstring for r^l exp(-Z r/(l+1)) Y_l (l >= 1) with Q_A = q_l
    (el1_p_a1.multiplier) and Q_W = kappa/r. Returns S_2, its four terms and the residual of chi_wt's
    equation (0). For kappa = 1 chi_wt = 0."""
    if l < 1:
        raise ValueError("l >= 1")
    Zs, n, kappa = sp.Integer(charge), l + 1, sp.nsimplify(kappa)
    a = 2 * Zs / n
    R = _r**l * sp.exp(-Zs * _r / n)
    E = -Zs**2 / (2 * sp.Integer(n)**2)
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    hE = lambda f: -lap(f) / 2 - Zs / _r * f - E * f                                           # noqa: E731
    norm = el1_p_a1.radial_integral(R**2, a)

    def avg(f):
        f = sp.expand(f)
        return sp.Integer(0) if f == 0 else sp.simplify(el1_p_a1.radial_integral(f, a) / norm)

    hA = -sp.Rational(1, 2) * (E + Zs / _r)**2 * R - (Zs / 4) * sp.diff(R, _r) / _r**2
    wR = sp.diff(R, _r) / _r**2
    hA_mean, w_mean = avg(R * hA), avg(R * wR)
    qA, qW = el1_p_a1.multiplier(charge, l), kappa / _r
    gA, gW = hE(qA * R), hE(qW * R)
    ft, wt = hA - hA_mean * R - gA, wR - w_mean * R - gW
    chi = (kappa - 1) * (1 / _r - avg(R * R / _r)) * R
    residual = sp.simplify(E * chi + lap(chi) / 2 + Zs / _r * chi - wt)
    terms = {"chi_ft": avg(chi * ft), "f_QW": avg(qW * R * hA) - hA_mean * avg(qW * R * R),
             "QA_w": avg(qA * R * wR) - w_mean * avg(qA * R * R), "gA_QW": avg(gA * qW * R)}
    s2 = sp.simplify(terms["chi_ft"] - terms["f_QW"] - terms["QA_w"] + terms["gA_QW"])
    return {"S2": s2, "terms": terms, "residual": residual, "gA_QW_minus_QA_gW": sp.simplify(terms["gA_QW"] - avg(qA * R * gW))}


# ------------------------------------------------------------------------------------------------
# Helium 2^3P (estimates)
# ------------------------------------------------------------------------------------------------
def multiplied(A, gA, hA, B, gB, hB, x1, x2, xr, E0, lam0, lam1, mu, charge=Z):
    """Q psi = q_A A + q_B B for ONE Cartesian component, q_A = q_1(r1) + q_0(r2), q_B = q_0(r1) + q_1(r2),
    q_0 = lam0 ln r, q_1 = lam1 ln r - mu/r. Returns (Q psi, its gradient (n, 6), its Laplacian in electron
    1's and in electron 2's coordinates, g = (H - E) Q psi). With el1_p_a1's constants it is `part_terms`."""
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731
    a1, a2, a = (np.sqrt(dot(v, v)) for v in (x1, x2, xr))
    u1, u2 = x1 / a1[:, None], x2 / a2[:, None]
    V = -charge / a1 - charge / a2 + 1 / a
    q0 = lambda t: lam0 * np.log(t)                         # noqa: E731
    q1 = lambda t: lam1 * np.log(t) - mu / t                # noqa: E731
    d0 = lambda t: lam0 / t                                 # noqa: E731   (dq/dr)
    d1 = lambda t: lam1 / t + mu / t**2                     # noqa: E731
    qA, qB = q1(a1) + q0(a2), q0(a1) + q1(a2)
    gqA1, gqA2 = d1(a1)[:, None] * u1, d0(a2)[:, None] * u2
    gqB1, gqB2 = d0(a1)[:, None] * u1, d1(a2)[:, None] * u2
    lap1 = lambda h: np.einsum("nii->n", h[:, :3, :3])      # noqa: E731
    lap2 = lambda h: np.einsum("nii->n", h[:, 3:, 3:])      # noqa: E731
    val = qA * A + qB * B
    grad = (np.concatenate([gqA1 * A[:, None] + gqB1 * B[:, None], gqA2 * A[:, None] + gqB2 * B[:, None]], axis=1)
            + qA[:, None] * gA + qB[:, None] * gB)
    # the Laplacian of ln r is 1/r^2 and 1/r is harmonic away from the nucleus, where A or B vanishes
    L1 = (qA * lap1(hA) + 2 * dot(gqA1, gA[:, :3]) + (lam1 / a1**2) * A
          + qB * lap1(hB) + 2 * dot(gqB1, gB[:, :3]) + (lam0 / a1**2) * B)
    L2 = (qA * lap2(hA) + 2 * dot(gqA2, gA[:, 3:]) + (lam0 / a2**2) * A
          + qB * lap2(hB) + 2 * dot(gqB2, gB[:, 3:]) + (lam1 / a2**2) * B)
    return val, grad, L1, L2, (V - E0) * val - (L1 + L2) / 2


def basis_parts(basis, r1, r2, r):
    """(direct, swapped), arrays (points, N): phi_n(r1, r2, r12) and phi_n(r2, r1, r12) for
    phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2). The 3P^o basis function is Phi_n,m = r_1m direct - r_2m swapped."""
    ia, ib, ic = (np.array([getattr(f, k) for f in basis]) for k in "abc")
    al = np.array([int(f.alpha.p) / int(f.alpha.q) for f in basis])
    be = np.array([int(f.beta.p) / int(f.beta.q) for f in basis])
    kp = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    P1, P2, P12 = r1[:, None]**kp, r2[:, None]**kp, r[:, None]**kp
    direct = P1[:, ia] * P2[:, ib] * P12[:, ic] * np.exp(-np.outer(r1, al) - np.outer(r2, be))
    swapped = P1[:, ib] * P2[:, ia] * P12[:, ic] * np.exp(-np.outer(r1, be) - np.outer(r2, al))
    return direct, swapped


def prepare_p(state):
    """The exact matrices S and H of the 3P^o basis (pstate.build_components_p), S x as floats, s."""
    from pstate import build_components_p
    S, T, V, W = build_components_p(state.basis)
    N = len(state.basis)
    xf = np.array([float(v.mid()) for v in state.x])
    Sf = np.array([[float(S[i, j].p) / float(S[i, j].q) for j in range(N)] for i in range(N)])
    return {"S": S, "H": T - Z * V + W, "Sx": Sf @ xf, "s": float(state.s.mid())}


def s2_row_p(state, n=8, block=20000, chunk=20000, prep=None, w_mult=None):
    """One row of rule S2P: S_2 = <H_A G' W> of a 3P^o state by the formula of the docstring (estimates).
    `w_mult` (added after the rule was applied, for the diagnostics of NOTES.md 33f; the rule's rows use the
    default, W_SIDE): another triple (lam0, lam1, mu) for the multiplier on the W side."""
    w_mult = W_SIDE if w_mult is None else tuple(w_mult)
    import ea_prime
    import quadrature as qd
    from el1_a1 import coefficient_dict, integrands
    from el1_d1 import solve_rhs
    from hessian import Evaluator2, cartesian_derivatives
    t0 = time.time()
    prep = prep or prepare_p(state)
    ev_psi = Evaluator2(state.float_coefficients())
    r1, r2, r, wq = ea_prime.log_rule(n)
    E0, N, s = float(state.energy.mid()), len(state.basis), prep["s"]
    lamL = Z**2 / 2
    wv, gv, sv = np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {}
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731

    def add(key, arr, w):
        sums[key] = sums.get(key, 0.0) + float(np.sum(w * arr))

    def w_field(grad, x1, x2, a1, a2):
        return dot(grad[:, :3], x1) / a1**3 + dot(grad[:, 3:], x2) / a2**3

    for i in range(0, r1.size, block):                       # pass 1: the vectors and the integrals over psi
        sl = slice(i, i + block)
        b1, b2, b, w = r1[sl], r2[sl], r[sl], wq[sl]
        (A, gA, hA), (B, gB, hB) = el1_p_a1.parts_derivatives(ev_psi, b1, b2, b)
        x1, x2, xr = qd.frame(b1, b2, b)
        a1, a2 = np.sqrt(dot(x1, x1)), np.sqrt(dot(x2, x2))
        direct, swapped = basis_parts(state.basis, b1, b2, b)
        f1 = {k: np.zeros(b1.size) for k in ("w", "g", "s")}     # sum over m of x_1m f_m and of x_2m f_m
        f2 = {k: np.zeros(b1.size) for k in ("w", "g", "s")}
        QL = lamL * (np.log(a1) + np.log(a2))
        for m in range(3):
            psi, grad, hess = A[:, m] + B[:, m], gA[:, m] + gB[:, m], hA[:, m] + hB[:, m]
            part = (A[:, m], gA[:, m], hA[:, m], B[:, m], gB[:, m], hB[:, m], x1, x2, xr, E0)
            qa, _, _, _, ga = multiplied(*part, *A_SIDE)
            qw, qwgrad, qwl1, qwl2, gw = multiplied(*part, *w_mult)
            Wpsi = w_field(grad, x1, x2, a1, a2)
            qwhess = np.zeros_like(hess)                      # only the two Laplacians of Q_W psi are used
            qwhess[:, 0, 0], qwhess[:, 3, 3] = qwl1, qwl2
            own = integrands(psi, grad, hess, psi, grad, hess, x1, x2, xr, E0)
            withqw = integrands(psi, grad, hess, qw, qwgrad, qwhess, x1, x2, xr, E0)
            for key, arr in (("norm", own["norm"]), ("ha", own["plain"]), ("w", psi * Wpsi),
                             ("qA", qa * psi), ("qW", qw * psi), ("qL", own["ql"]),
                             ("qW_ha", withqw["plain"]), ("qA_w", qa * Wpsi), ("qL_w", QL * psi * Wpsi),
                             ("gA_qW", ga * qw), ("qA_gW", qa * gw), ("gs_qW", withqw["chi_g"]),
                             ("psi_gA", psi * ga), ("psi_gW", psi * gw), ("psi_gs", own["psi_g"])):
                add(key, arr, w)
            for key, fld in (("w", Wpsi), ("g", gw), ("s", psi)):
                f1[key] += x1[:, m] * fld
                f2[key] += x2[:, m] * fld
        for key, vec in (("w", wv), ("g", gv), ("s", sv)):
            vec += (w * f1[key]) @ direct - (w * f2[key]) @ swapped
    scale = 1 / (3 * 2 * math.pi**2)
    wv, gv, sv = wv * scale, gv * scale, sv * scale
    c, mean = solve_rhs(prep["S"], prep["H"], state.x, state.energy, wv - gv)
    cf = np.array([float(v.mid()) for v in c])
    ev_chi = Evaluator2(coefficient_dict(state.basis, c))
    for i in range(0, r1.size, chunk):                       # pass 2: chi_wt at the points
        sl = slice(i, i + chunk)
        b1, b2, b, w = r1[sl], r2[sl], r[sl], wq[sl]
        (A, gA, hA), (B, gB, hB) = el1_p_a1.parts_derivatives(ev_psi, b1, b2, b)
        chi, cgrad, chess = cartesian_derivatives(ev_chi, "P", b1, b2, b)
        x1, x2, xr = qd.frame(b1, b2, b)
        a1, a2 = np.sqrt(dot(x1, x1)), np.sqrt(dot(x2, x2))
        for m in range(3):
            psi, grad, hess = A[:, m] + B[:, m], gA[:, m] + gB[:, m], hA[:, m] + hB[:, m]
            vals = integrands(psi, grad, hess, chi[:, m], cgrad[:, m], chess[:, m], x1, x2, xr, E0)
            ga = multiplied(A[:, m], gA[:, m], hA[:, m], B[:, m], gB[:, m], hB[:, m], x1, x2, xr, E0, *A_SIDE)[4]
            for key, arr in (("chi_ha", vals["plain"]), ("chi_gs", vals["chi_g"]), ("chi_psi", vals["chi_psi"]),
                             ("chi_gA", chi[:, m] * ga), ("chi_w", chi[:, m] * w_field(grad, x1, x2, a1, a2))):
                add(key, arr, w)
    norm = sums["norm"]
    q = {k: v / norm for k, v in sums.items()}
    w_side = -(q["qW_ha"] - q["ha"] * q["qW"])
    routes = {"parts": (q["chi_ha"] - q["chi_gA"]) + w_side - (q["qA_w"] - q["w"] * q["qA"]) + q["gA_qW"],
              "s": (q["chi_ha"] - q["chi_gs"]) + w_side - (q["qL_w"] - q["w"] * q["qL"]) + q["gs_qW"],
              "plain": q["chi_ha"] + w_side}
    norm_rel = norm / (3 * 2 * math.pi**2 * s) - 1
    extra = {} if w_mult == W_SIDE else {"w_side": list(w_mult)}
    return {**extra, "omega": state.omega, "N": N, "order": n, "block": block, "points": int(r1.size), "E": E0,
            "S2": routes["parts"], "S2_s": routes["s"], "S2_plain": routes["plain"],
            "smooth_part": q["chi_ha"] - q["chi_gA"], "H_A_mean": q["ha"], "W_mean": q["w"],
            "pieces": {k: q[k] for k in ("chi_ha", "chi_gA", "chi_gs", "qW_ha", "qW", "qA", "qL", "qA_w", "qL_w",
                                         "gA_qW", "gs_qW")},
            "wt_mean_from_vectors": mean, "norm_rel": norm_rel,
            "vec_psi": float(np.max(np.abs(sv - prep["Sx"])) / np.max(np.abs(prep["Sx"]))),
            "chi_psi": q["chi_psi"], "chi_w_rel": float(wv @ cf) / s / (1 + norm_rel) / q["chi_w"] - 1,
            "sym_g": q["gA_qW"] - q["qA_gW"], "psi_gA": q["psi_gA"], "psi_gW": q["psi_gW"], "psi_gs": q["psi_gs"],
            "seconds": round(time.time() - t0)}


# diagnostics (NOTES.md 33f): "s" is run 8's multiplier 2Z(ln r1 + ln r2) on the whole function, "none" no multiplier
W_VARIANTS = {"parts": W_SIDE, "s": (2.0 * Z, 2.0 * Z, 0.0), "none": (0.0, 0.0, 0.0)}
GUARD_KEYS = ("norm_rel", "vec_psi", "chi_psi", "chi_w_rel", "sym_g")
REPORT_KEYS = ("psi_gA", "psi_gW", "psi_gs")
LIMITS = {"norm_rel": 1e-8, "vec_psi": 1e-7, "chi_psi": 3e-7, "chi_w_rel": 1e-6, "sym_g": 1e-6}
BASE = [(6, 10, 20000), (7, 10, 20000), (8, 10, 20000), (9, 10, 20000), (10, 10, 20000)]
ROUNDING = [(9, 10, 7000), (10, 10, 7000)]
QUADRATURE = (8, 12, 20000)
BASIS_FACTOR = 6


def guards(row):
    """The names of the per-row guards (i) to (v) of rule S2P that fail on a row (empty: all pass)."""
    return sorted(k for k, lim in LIMITS.items() if not abs(row[k]) <= lim)


def apply_rule_s2p(rows):
    """Rule S2P of the docstring on rows of `s2_row_p`. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"], r["block"]): r for r in rows}
    need = BASE + ROUNDING + [QUADRATURE]
    missing = [k for k in need if k not in by]
    if missing:
        return {"value": None, "why": {"missing rows": missing, "failed guards": {}}}
    bad = {str(k): guards(by[k]) for k in need if guards(by[k])}
    top = None
    for cand in (10, 9):
        used = [(cand, 10, 20000), (cand, 10, 7000), (cand - 2, 10, 20000), QUADRATURE, (8, 10, 20000), (6, 10, 20000)]
        if not any(guards(by[k]) for k in used):
            top = cand
            break
    if top is None:
        return {"value": None, "why": {"missing rows": [], "failed guards": bad}}
    row = by[(top, 10, 20000)]
    gap = {om: abs(by[(om, 10, 20000)]["S2_s"] - by[(om, 10, 20000)]["S2"]) for om in (6, top)}
    if not gap[top] < gap[6]:
        return {"value": None, "why": {"missing rows": [], "failed guards": {"routes": gap}}}
    v = row["S2"]
    budget = {"basis": BASIS_FACTOR * abs(v - by[(top - 2, 10, 20000)]["S2"]),
              "quadrature": abs(by[QUADRATURE]["S2"] - by[(8, 10, 20000)]["S2"]),
              "rounding": abs(v - by[(top, 10, 7000)]["S2"]),
              "routes": gap[top]}
    seq = [by[k] for k in BASE if k[0] <= top]
    return {"value": v, "u": sum(budget.values()), "budget": budget, "top": top,
            "label": "estimate; rule S2P of el1_p_s2.py: the route 'parts' at the top Omega, order 10; u = six times the "
                     "change from two units below, plus the order step at Omega = 8, plus the change with the other "
                     "block size, plus |route 's' - route 'parts'|",
            "failed guards on rows not used": {k: v_ for k, v_ in bad.items()},
            "unit_steps": {"Omega %d -> %d" % (a["omega"], b["omega"]): b["S2"] - a["S2"] for a, b in zip(seq, seq[1:])},
            "s_minus_parts": {str(r["omega"]): r["S2_s"] - r["S2"] for r in seq},
            "plain_minus_parts": {str(r["omega"]): r["S2_plain"] - r["S2"] for r in seq},
            "minus_2Z_S2": -2 * Z * v, "H_A_mean": row["H_A_mean"], "W_mean": row["W_mean"],
            "guards_at_the_value_row": {k: row[k] for k in LIMITS}}


def helium_d1_p(s2_file=None, charge=2.0):
    """Rule D1P of the docstring: D_1 of 2^3P from rule S2P's outcome and stored inputs."""
    from el1_d1 import D1_INPUTS, d1_assemble, d1_first_order_per_electron
    h5 = ROOT / "helium" / "checks" / "h5"
    s2 = json.loads(pathlib.Path(s2_file or HERE / "el1_s2_23P.json").read_text())
    out = {"label": "estimate; rule D1P of el1_p_s2.py: YPP18's D_1 (el1_d1.d1_assemble) with rule S2P's S_2, <H_A> of its "
                    "value row as E4, and H5's Table 4 values of 2^3P; u = sum of |dD_1/d input| u(input)",
           "value": None, "u": None, "guards_pass": False}
    rule = s2["rule"]
    if rule["value"] is None:
        out["guards"] = {"S2": "its rule gave no value"}
        return out
    ops = json.loads((h5 / "assemble_h5.json").read_text())["2^3P"]["operators"]
    energies = {r["omega"]: float(r["E"]) for r in json.loads((h5 / "results_h5_23P.json").read_text())["runs"]}
    by = {(r["omega"], r["order"], r["block"]): r for r in s2["rows"]}
    top = rule["top"]
    row = by[(top, 10, 20000)]
    x = {k: float(ops[k]["ours"]) for k in D1_INPUTS}
    u = {k: float(ops[k]["u"]) or 1e-8 for k in D1_INPUTS}
    x.update(E=energies[18], E4=row["H_A_mean"], S2=rule["value"])
    u.update(E=2 * abs(energies[18] - energies[16]),
             E4=2 * abs(row["H_A_mean"] - by[(top - 2, 10, 20000)]["H_A_mean"])
             + abs(by[QUADRATURE]["H_A_mean"] - by[(8, 10, 20000)]["H_A_mean"]),
             S2=rule["u"])
    ln2 = math.log(2)

    def f(v):
        return d1_assemble(v["E"], charge, v, ln2, v["E4"], v["S2"], electrons=2)

    guards_ = {"finite": all(math.isfinite(v) for v in list(x.values()) + list(u.values())),
               "W_mean_plus_Q1": row["W_mean"] + x["Q1"]}
    ok = guards_["finite"] and abs(guards_["W_mean_plus_Q1"]) < 1e-4
    out.update(guards=guards_, guards_pass=ok)
    if not ok:
        return out
    coeff = {}
    for k in x:
        h = 1e-4 * max(1.0, abs(x[k]))
        coeff[k] = (f(dict(x, **{k: x[k] + h})) - f(dict(x, **{k: x[k] - h}))) / (2 * h)
    budget = {k: abs(coeff[k]) * u[k] for k in x}
    out.update(value=f(x), u=sum(budget.values()), budget=budget,
               inputs={k: {"value": x[k], "u": u[k], "coefficient": coeff[k]} for k in x},
               parts={"minus_2Z_S2": -2 * charge * x["S2"], "E4_term": x["E4"] * (2 * x["Q7"] - 4 * x["E"]),
                      "first_order": 2 * d1_first_order_per_electron(x["E"], charge, x, ln2)})
    return out


def smoke_view(row):
    """What --smoke may show of a row: its shape, the guard quantities, and differences between routes. No S_2."""
    out = {k: row[k] for k in ("omega", "N", "order", "block", "points", "seconds")}
    out.update({k: row[k] for k in GUARD_KEYS + REPORT_KEYS})
    out["s_minus_parts"] = row["S2_s"] - row["S2"]
    out["plain_minus_parts"] = row["S2_plain"] - row["S2"]
    return out


def check():
    for l, charge in ((1, 1), (1, 2), (2, 1), (2, 2)):
        ref = el1_p_a1.one_electron_s2(charge, l)["S2_W_side"]
        for kappa in (1, sp.Rational(1, 2), 3):
            res = formula_one_electron(charge, l, kappa)
            print("l = %d, Z = %d, Q_W = (%s)/r: formula %s (exact %s); terms %s; residual of chi_wt %s; "
                  "<g_A|Q_W psi> - <Q_A psi|g_W> = %s" % (l, charge, kappa, res["S2"], ref, res["terms"], res["residual"],
                                                           res["gA_QW_minus_QA_gW"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="the exact one-electron test of the formula (SymPy)")
    ap.add_argument("--smoke", action="store_true", help="one helium row: guards and route differences only")
    ap.add_argument("--rows", action="store_true", help="rows of rule S2P for one --omega: --orders and --blocks")
    ap.add_argument("--omega", type=int, default=4)
    ap.add_argument("--order", type=int, default=6)
    ap.add_argument("--orders", type=int, nargs="+", default=[10])
    ap.add_argument("--blocks", type=int, nargs="+", default=[20000])
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply rule S2P and write --out")
    ap.add_argument("--d1", action="store_true", help="rule D1P from --s2 (default helium/w3/el1_s2_23P.json)")
    ap.add_argument("--s2")
    ap.add_argument("--w-side", default="parts", choices=sorted(W_VARIANTS),
                    help="diagnostics only (NOTES.md 33f): the multiplier on the W side")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.check:
        check()
    elif args.d1:
        out = {"state": "2^3P", "quantity": "D_1, the 1/k constant of the large-k expansion of k P_L1 (a.u.)",
               "rule": helium_d1_p(args.s2)}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps({k: out["rule"].get(k) for k in ("value", "u", "guards", "guards_pass")}, indent=1))
    elif args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"], -r["block"]))
        out = {"state": "2^3P", "quantity": "S_2 = <H_A G' W> (a.u.)", "rule": apply_rule_s2p(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
    elif args.rows or args.smoke:
        from states import solve_state
        st = solve_state("2^3P", args.omega)
        prep = prepare_p(st)
        rows = []
        for n in (args.orders if args.rows else [args.order]):
            for block in args.blocks:
                rows.append(s2_row_p(st, n, block=block, prep=prep, w_mult=W_VARIANTS[args.w_side]))
                if args.smoke:
                    print(json.dumps(smoke_view(rows[-1]), indent=1), flush=True)
                else:
                    print(json.dumps({"omega": args.omega, "order": n, "block": block, "failed guards": guards(rows[-1]),
                                      "seconds": rows[-1]["seconds"]}), flush=True)
                if args.out:
                    payload = {"state": "2^3P", "rows": rows if args.rows else [smoke_view(r) for r in rows]}
                    pathlib.Path(args.out).write_text(json.dumps(payload, indent=1) + "\n")


if __name__ == "__main__":
    main()
