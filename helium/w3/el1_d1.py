#!/usr/bin/env python3
"""W3 (E_L1): toward the large-k constant D_1 of P_L1. Run 8 (2026-12-22): the formula for its second-order
term, checked exactly on one electron. NO helium row, NO rule, NO value here; the next run adds them.

SOURCE. YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), the final D_1 (lines 738-753):
    D_1 = -2Z <H_A G' W> + E^(4) (<2/r> - 4E) + first-order terms,     W = r1/r1^3 . grad1 + r2/r2^3 . grad2,
with G' = 1/(E - H)' and H_A the regularized Breit operator of el1_a1.py. The first-order terms (not treated
here) are p1 pi delta(r1) p1, (Z/r1)(E - V)^2, X_1, p1^2 (Z/r1) p2^2, the orbit-orbit term with Z/r1 and the
delta-function terms; rules D2 and D3 (el2_d2.py, el3_d3.py) wrote the same kind of formula in PYP21 Table 4's
operators.

THE SECOND-ORDER TERM S_2 = <H_A G' W>. Both sides are singular at a nucleus: H_A psi -> -(Z^2/4) psi/r1^2 and
W psi -> -Z psi/r1^2, so both perturbed functions hold ln r1 and neither can be had from exact matrices, as
chi was for A_1. With Q_L = (Z^2/2)(ln r1 + ln r2), Q_W = (4/Z) Q_L, g = (H - E) Q_L psi (el1_a1.py's g),
    f = (H_A - <H_A>) psi = ft + g,          (W - <W>) psi = wt + (4/Z) g,
ft and wt have no 1/r1^2 term, and with qf = <Q_L psi|H_A psi>, q = <Q_L>, qW = <Q_L psi|W psi>, qg = <Q_L psi|g>
    S_2 = <chi_wt|ft> - (4/Z)(qf - <H_A> q) - (qW - <W> q) + (4/Z) qg,          chi_wt = G' wt.
chi_wt is smooth, so the state's own basis describes it; its right-hand side <Phi_n|wt> = <Phi_n|W psi> -
(4/Z) <Phi_n|g> needs only the VALUES of the basis functions at the quadrature points (no derivatives of them),
and <chi_wt|ft> = <chi_wt|H_A psi> - <chi_wt|g> is el1_a1.py's pointwise sum with chi_wt in place of chi.
`one_electron_s2` checks this formula exactly (SymPy) on the hydrogen-like 1s state, where
chi_W = G'(W - <W>) psi = (-2Z ln r - 2Z^2 r + c) psi in closed form: the transformed formula equals
<chi_W|H_A psi>, and -2Z S_2 equals the second-order term of run 1's exact D_1 of 1s (`hydrogen_el.derive`,
`sec`), which the free fit of run 1's response confirmed (P-133).

RULE S2 for S_2 of helium 2^3S (fixed here, pushed before any helium row of S_2 with Omega >= 6; rule R0)
- Rows (`s2_row`): 2^3S at Omega = 6, 8, 10 with `ea_prime.log_rule` at order 10, Omega = 10 at order 8, and
  Omega = 10 at order 10 once more with the vectors summed in blocks of 7000 points instead of 20 000 (the
  vectors are double-precision sums that the solve then amplifies; R3 met this at Omega = 12).
- Value: S_2 at Omega = 10, order 10. u = 2 |S_2(Omega = 10) - S_2(Omega = 8)| + |S_2(order 10) - S_2(order 8)|
  + |the change with the other block size|.
- Guards, each row (any failure: no value; none looks at a published number): quadrature norm within 1e-8;
  <chi_wt|psi> within 1e-7 of zero; <psi|g> within 1e-6 of zero; the vector <Phi_n|psi> within 1e-7
  (relative to its largest entry) of the exact S x; <chi_wt|W psi> from the vectors within 1e-6 (relative)
  of the same by the pointwise sum.
- No comparison: no published number for S_2 exists. It is one term of D_1 = -2Z S_2 + ..., whose first-order
  terms are the next run's work. What I knew: the published D_1 of 2^3S (-132.158 242 69(5), seen by the
  mistake recorded in el1_a1.py), the one-electron S_2 = -3 Z^5/2, and one trial row at Omega = 4, order 6
  (run to see that the code runs; not a row of the rule).

OUTCOME of rule S2 (03:02 UTC): NO value. One guard failed on one row: the vector <Phi_n|psi> of the row
Omega = 10 at order 8 is 4.5e-7 from S x (limit 1e-7; at order 10: 3.3e-9). Rule S2 above is unchanged.

RULE S2b (run 8, pushed before its one new row; rule R0: a new rule that says what it knows)
- What I knew: all five rows of rule S2 (el1_s2_23S.json). S_2 = -50.762 999, -50.762 837, -50.762 818 at
  Omega = 6, 8, 10 (order 10); -50.762 799 at Omega = 10, order 8; the other block size changes it by 4.5e-8.
  Between orders 8 and 10 the part that the vectors feed (the smooth part) moves by 7e-8; the change of S_2,
  1.9e-5, sits in the three logarithmic integrals qf, qW, qg. I had set the vector limit without having seen an
  order-8 vector. No published S_2 exists; I have seen the published D_1 and have not formed our D_1.
- This rule loosens nothing. It does not use the order-8 row. Its rows: rule S2's four rows at order 10
  (Omega = 6, 8, 10, and Omega = 10 with blocks of 7000) and ONE NEW row, Omega = 10 at order 12, which does not
  exist when this is pushed.
- Value: S_2 at Omega = 10, order 12. u = 2 |S_2(Omega = 10) - S_2(Omega = 8)| at order 10, plus
  |S_2(order 12) - S_2(order 10)| at Omega = 10, plus |the change with the other block size| at order 10.
- Guards: rule S2's, with rule S2's limits, on every row this rule uses (any failure: no value).
- What I expect, written before the row: a value near -50.762 82, an order step below 2e-6, u near 4e-5.

RULE D1 (run 8, pushed before any helium D_1 is formed; rule R0)
D_1 = -2 Z S_2 + E4 (<2/r> - 4 E) + 2 x (the first-order bracket of YPP18 lines 744-750), by `d1_assemble`.
- What I know when writing this: I HAVE SEEN THE PUBLISHED D_1 of 2^3S (YPP18 Table 1: -132.158 242 69(5)).
  No D_1 of ours exists: `d1_assemble` has run only on the exact one-electron values of its test (where it gives
  run 1's exact D_1 of 1s for Z = 1, 2, 3). I know the inputs one by one (H5's Table 4 values, E, E4, S_2) but I
  have not combined them, in code or otherwise, and have not estimated the sum.
- The reading of the first-order terms (docstring of `d1_first_order_per_electron`) is tested only in the
  one-electron limit: the two-electron terms (Q3, Q4, Q7, Q12-Q17, Q21, Q24, Q28) and the convention of Q51
  (YPP18 project p delta p on L = 0; in the 1s test it is zero) are untested. If the comparison disagrees, these
  are the suspects; the rule and the reading are not changed after the number exists (a new rule would say so).
- Inputs: q = the column `ours` of helium/checks/h5/assemble_h5.json (2^3S) for D1_INPUTS, with its u (where
  the stored u is exactly 0, for Q7 and Q53, a floor of 1e-8, above the u of every other Coulomb average
  without a squared singularity); E = the energy at Omega = 18 of results_h5_23S.json with u = 2 |E(18) - E(16)|
  (as rule D2); E4 = values.E4 of helium/w2/eq_23S.json with its u (R3); S_2 and its u from rule S2b
  (el1_s2_23S_b.json); Z = 2.
- Value: d1_assemble on these inputs. u = sum over all inputs of |dD_1/d input| u(input), the derivatives by
  central differences (exact: D_1 is of degree two at most in each input).
- Guards (a failure means no value): every input is finite; E4 is within 1e-3 of <H_A> of rule S2b's value row
  (the same quantity by two codes; the limit only catches a different definition: the orbit-orbit term alone is
  3.3e-3, and the trial row at Omega = 4 was already within 1e-4).
- What I expect: u near 2.4e-4 (S_2: 1.6e-4; Q56: 0.8e-4). Then, after the push, the section 2 comparison with
  Table 1 (compare_el1_constants.py).

RULE S2c (run 9, 2026-12-22, pushed before its one new row; rule R0: a new rule that says what it knows)
- Why: rule D1's value is 3.35e-4 above the published D_1, 1.4 times the allowed difference ("in between").
  S_2 has no row above Omega = 10. This rule adds one.
- What I knew: everything in rule S2b and rule D1 and their outcomes (S_2 = -50.762 818 9, u 3.9e-5;
  D_1 = -132.157 907 6, u 2.4e-4; published D_1 -132.158 242 69(5)). I know that S_2 alone would have to move by
  -8.4e-5 to close the gap. No row at Omega = 12 exists when this is pushed.
- Rows: rule S2b's rows (order 10 at Omega = 6, 8, 10; Omega = 10 at order 12; Omega = 10 at order 10 with
  blocks of 7000) and ONE NEW row, Omega = 12 at order 12 (`s2_row` unchanged).
- Value: S_2 at Omega = 12, order 12. u = 2 |S_2(Omega = 12) - S_2(Omega = 10)| at order 12, plus
  |S_2(order 12) - S_2(order 10)| at Omega = 10, plus |the change with the other block size| (Omega = 10,
  order 10).
- Guards: rule S2's, with rule S2's limits, on every row this rule uses (any failure: no value).
- What I expect, written before the row: the steps in Omega were +1.6e-4 and +1.9e-5, so a step near +2e-6
  (between +1e-6 and +5e-6), a value near -50.762 817, u near 5e-6. If that holds, S_2 is NOT the cause of the
  gap in D_1.

RULE D1b (run 9, pushed with rule S2c, before rule S2c's new row exists)
- Rule D1 with one change: S_2 and its u come from rule S2c (el1_s2_23S_c.json), and the guard on E4 uses rule
  S2c's value row. The reading, the other inputs, their u (H5's stored u, also for Q56, although the comparison
  with Table 4 shows that one to be far too wide) and the guards are rule D1's, unchanged.
- What I know: the published D_1 and rule D1's outcome. If rule S2c gives what I expect, this rule gives
  D_1 near -132.157 916 with u near 1.1e-4 (Q56 0.8e-4, S_2 0.2e-4), about 3.3e-4 above the published value:
  near three times the allowed difference, on one side or the other of the section 2 limit 3U. Whichever side:
  a lead's row cannot be "disagree" (section 2 asks for the checker and the expert), and the first suspect is
  my own reading of the two-electron terms, which is still untested. The script prints the verdict by the
  numbers; the notes say this.

OUTCOME of rules S2c and D1b (applied once, 03:42 UTC on 2026-12-22): NO value from either. Rule S2c's new row
(Omega = 12, order 12, N = 658) fails two of rule S2's guards: <chi_wt|psi> = -5.9e-7 (limit 1e-7) and
<chi_wt|W psi> from the vectors against the pointwise sum, 5.4e-6 (limit 1e-6). The rules above are unchanged.
For the record, not a value: the failed row's S_2 is -50.762 803 3, +1.6e-5 from Omega = 10.

CORRECTION (run 9, after the outcome; the rules' values, u and guards do not depend on it). Rule S2c's "What I
knew" says that S_2 alone would have to move by -8.4e-5 to close the gap in D_1; run 8's notes and one of its
commit messages say the same. THE SIGN IS WRONG. D_1 = -2Z S_2 + ..., and ours is 3.35e-4 ABOVE the published
value, so S_2 would have to move by +8.4e-5: the direction of every basis step so far (+1.6e-4, +1.9e-5). So S_2
is a more natural suspect than those texts say, although its clean steps shrink too fast to supply +8.4e-5
(NOTES.md section 17 has the numbers).

RULE S2d (run 9, pushed before its two new rows; rule R0: a new rule that says what it knows)
- Why: rule S2c gave no value, because at Omega = 12 the row is too noisy for rule S2's guards. What the stored
  rows say about that noise (looked at after rule S2c's outcome): at Omega = 10, changing only the block size
  (the order of the additions) moves the smooth part by 4.6e-8 and the guards from 1e-10 to 1e-8, while going
  from order 10 to order 12 lowers the quadrature error of the vectors two hundred times and moves neither. So
  the noise is rounding of the double-precision vectors, amplified by the solve; a higher order would not help.
  From Omega = 10 to 12 it grows about a thousand times. A row at Omega = 11 should still pass the guards.
- What I knew: every row so far, with the failed one (Omega = 12, order 12: S_2 = -50.762 803 3, +1.57e-5 from
  Omega = 10, all of it in the smooth part, which is where the noise sits); the published D_1 and rule D1's
  outcome; the corrected sign (S_2 would have to move by +8.4e-5 to close the gap). And an exploratory row at
  Omega = 12, order 12 with blocks of 7000, started after rule S2c's outcome, which finished while this rule
  was being written: S_2 = -50.762 901 6, that is 9.8e-5 from the same row with blocks of 20 000, with
  <chi_wt|psi> = 6.4e-5. So at Omega = 12 the rounding noise is about 1e-4, two thousand times that at
  Omega = 10 (4.6e-8), and the failed row's step of +1.57e-5 means nothing. Midway (the geometric mean) the
  noise at Omega = 11 would be about 2e-6.
- Rows: rule S2b's rows, and TWO NEW rows (`s2_row` unchanged): Omega = 11 at order 12, with blocks of 20 000
  and with blocks of 7000.
- Value: S_2 at Omega = 11, order 12, blocks of 20 000. u = 2 |S_2(Omega = 11) - S_2(Omega = 10)| at order 12,
  plus |S_2(order 12) - S_2(order 10)| at Omega = 10, plus |the change with the other block size| AT OMEGA = 11
  (the rounding where the value is taken). The basis step is one unit of Omega, not two as before: twice it
  covers the rest only if the steps keep shrinking as they did (each about a third of the last per unit).
- Guards: rule S2's, with rule S2's limits, on every row this rule uses (any failure: no value).
- What I expect, written before the rows: a step near +2e-6 if the steps keep shrinking as from 6 to 10; a
  rounding term of about 2e-6, so u near 7e-6 and a step that is barely resolved; and perhaps an even chance
  that a guard fails on one of the two rows (<chi_wt|psi> between 1e-8 and 3e-7 against the limit 1e-7), in
  which case there is no value and the next step is vectors in extended precision (NOTES.md section 17).

RULE D1c (run 9, pushed with rule S2d): rule D1 with S_2 and its u from rule S2d (el1_s2_23S_d.json) and the
guard on E4 at rule S2d's value row; nothing else changed. What I know: as for rule D1b. If rule S2d gives what
I expect, D_1 would be near -132.157 915 with u near 1.1e-4 (Q56 0.8e-4, S_2 0.3e-4), about 3.3e-4 above the
published value: close to three times the allowed difference, on one side or the other of the section 2 limit.
A lead's row cannot be "disagree" (section 2 asks for the checker and the expert), and my own reading of the
two-electron terms is still untested.

OUTCOME of rules S2d and D1c (applied once, 04:08 UTC on 2026-12-22): NO value from either. One guard fails on
one row, narrowly: <chi_wt|psi> of the row with blocks of 7000 is -1.0046e-7 (limit 1e-7; the other row -2.1e-8;
every other guard passes on both rows). The rules above are unchanged. For the record, not a value: the two rows
give S_2 = -50.762 808 081 and -50.762 808 077 (3e-9 apart), +1.09e-5 from Omega = 10. I had expected +2e-6 and
noise of 2e-6; both expectations were wrong. S_2 is not converged at Omega = 10: its slow part has the size and
sign that R3's records predict for the direction-dependent 1/r1^2 term at each nucleus, which this file leaves
in on both sides (H_A's third piece is -(Z/4) W; R3's P-088 (g), P-089; NOTES.md section 17c). The next rule
for S_2 should take that term out as R3 did for E'_A, and should not take u from twice the last step alone.

    python helium/w3/el1_d1.py --check
    python helium/w3/el1_d1.py --rows --omegas 11 --orders 12 --out helium/w3/el1_s2_rows/rows_11_12.json   (S2d)
    python helium/w3/el1_d1.py --rows --omegas 11 --orders 12 --block 7000 --out helium/w3/el1_s2_rows/rows_11_12_block.json
    python helium/w3/el1_d1.py --assemble helium/w3/el1_s2_rows/*.json --rule d --out helium/w3/el1_s2_23S_d.json
    python helium/w3/el1_d1.py --d1 --s2 d --out helium/w3/el1_d1_23S_c.json             (rule D1c)
    python helium/w3/el1_d1.py --rows --omegas 12 --orders 12 --out helium/w3/el1_s2_rows/rows_12_12.json   (S2c)
    python helium/w3/el1_d1.py --assemble helium/w3/el1_s2_rows/*.json --rule c --out helium/w3/el1_s2_23S_c.json
    python helium/w3/el1_d1.py --d1 --s2 c --out helium/w3/el1_d1_23S_b.json             (rule D1b)
    python helium/w3/el1_d1.py --d1 --out helium/w3/el1_d1_23S.json                     (rule D1)
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 12 --out rows_10_12.json      (rule S2b's new row)
    python helium/w3/el1_d1.py --assemble rows*.json --rule b --out helium/w3/el1_s2_23S_b.json
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 8 10 --out rows_10.json
    python helium/w3/el1_d1.py --rows --omegas 10 --orders 10 --block 7000 --out rows_10_block.json
    python helium/w3/el1_d1.py --assemble rows*.json --out helium/w3/el1_s2_23S.json
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_a1  # noqa: E402  (also puts helium/wavefunctions, helium/w2 and helium/checks/h5 on the path)

Z = el1_a1.Z
S2_NEED = [(6, 10), (8, 10), (10, 8), (10, 10)]
S2_LIMITS = {"norm_rel": 1e-8, "chi_psi": 1e-7, "psi_g": 1e-6, "vec_psi": 1e-7, "chi_w_rel": 1e-6}


def basis_values(basis, r1, r2, r):
    """Phi_n = phi_n - phi_n(1 <-> 2) at the points, array (points, N), double precision."""
    ia, ib, ic = (np.array([getattr(f, k) for f in basis]) for k in "abc")
    al = np.array([int(f.alpha.p) / int(f.alpha.q) for f in basis])
    be = np.array([int(f.beta.p) / int(f.beta.q) for f in basis])
    kp = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    P1, P2, P12 = r1[:, None]**kp, r2[:, None]**kp, r[:, None]**kp
    direct = P1[:, ia] * P2[:, ib] * np.exp(-np.outer(r1, al) - np.outer(r2, be))
    swapped = P1[:, ib] * P2[:, ia] * np.exp(-np.outer(r1, be) - np.outer(r2, al))
    return (direct - swapped) * P12[:, ic]


def fields(psi, grad, x1, x2):
    """W psi and g = (H - E) Q_L psi at the points (the formulas of el1_a1.integrands; a test compares them)."""
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731
    a1, a2 = np.sqrt(dot(x1, x1)), np.sqrt(dot(x2, x2))
    d1, d2 = dot(grad[:, :3], x1) / a1, dot(grad[:, 3:], x2) / a2
    lam = Z**2 / 2
    return d1 / a1**2 + d2 / a2**2, -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)


def solve_rhs(S, H, x, energy, rhs, prec=512):
    """c with (E S - H + S x x^T S) c = rhs - (x^T rhs / s) S x in arb (rhs: floats), as floats; and x^T rhs/s."""
    import flint
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        bm = flint.arb_mat([[flint.arb(float(v))] for v in rhs])
        mean = (xa.transpose() * bm)[0, 0] / s
        c = (Sa * energy - Ha + Sx * Sx.transpose()).solve(bm - Sx * mean)
        return [c[i, 0] for i in range(c.nrows())], float(mean.mid())
    finally:
        flint.ctx.prec = old


def s2_row(state, n=8, block=20000, chunk=20000):
    """One row of rule S2: S_2 = <H_A G' W> of an S state by the transformed formula (estimates)."""
    import ea_prime
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    from rayleigh import build_components
    t0 = time.time()
    comp = build_components(state.basis, triplet=True)
    ev_psi = Evaluator2(state.float_coefficients())
    r1, r2, r, wq = ea_prime.log_rule(n)
    E0, lam, N = float(state.energy.mid()), Z**2 / 2, len(state.basis)
    wv, gv, sv = np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {}

    def add(key, arr, w):
        sums[key] = sums.get(key, 0.0) + float(np.sum(w * arr))

    for i in range(0, r1.size, block):                       # pass 1: the vectors and the integrals over psi
        sl = slice(i, i + block)
        a1, a2, a, w = r1[sl], r2[sl], r[sl], wq[sl]
        psi, grad, hess = (v[:, 0] for v in cartesian_derivatives(ev_psi, "S", a1, a2, a))
        x1, x2, xr = qd.frame(a1, a2, a)
        Wpsi, g = fields(psi, grad, x1, x2)
        vals = basis_values(state.basis, a1, a2, a)
        wv += (w * Wpsi) @ vals
        gv += (w * g) @ vals
        sv += (w * psi) @ vals
        QL = lam * (np.log(a1) + np.log(a2))
        gQ = np.concatenate([lam * x1 / (a1**2)[:, None], lam * x2 / (a2**2)[:, None]], axis=1)      # grad Q_L
        qpsi, qgrad = QL * psi, QL[:, None] * grad + psi[:, None] * gQ
        lapq = [QL * np.einsum("nii->n", hess[:, b:b + 3, b:b + 3]) + 2 * np.einsum("ni,ni->n", gQ[:, b:b + 3], grad[:, b:b + 3])
                + psi * lam / rr**2 for b, rr in ((0, a1), (3, a2))]
        qhess = np.zeros_like(hess)                           # only the two Laplacians of Q_L psi are used
        qhess[:, 0, 0], qhess[:, 3, 3] = lapq
        own = el1_a1.integrands(psi, grad, hess, psi, grad, hess, x1, x2, xr, E0)
        withq = el1_a1.integrands(psi, grad, hess, qpsi, qgrad, qhess, x1, x2, xr, E0)
        for key, arr in (("norm", own["norm"]), ("ha", own["plain"]), ("psi_g", own["psi_g"]), ("w", psi * Wpsi),
                         ("q", withq["chi_psi"]), ("qf", withq["plain"]), ("qg", withq["chi_g"]), ("qw", qpsi * Wpsi)):
            add(key, arr, w)
    scale = 1 / (2 * math.pi**2)
    wv, gv, sv = wv * scale, gv * scale, sv * scale
    c, mean = solve_rhs(comp.S, comp.hamiltonian(Z), state.x, state.energy, wv - (4 / Z) * gv)
    cf = np.array([float(v.mid()) for v in c])
    s = float(state.s.mid())
    xf = np.array([float(v.mid()) for v in state.x])
    Sx = np.array([[float(comp.S[i, j].p) / float(comp.S[i, j].q) for j in range(N)] for i in range(N)]) @ xf
    ev_chi = Evaluator2(el1_a1.coefficient_dict(state.basis, c))
    for i in range(0, r1.size, chunk):                       # pass 2: chi_wt at the points
        sl = slice(i, i + chunk)
        a1, a2, a, w = r1[sl], r2[sl], r[sl], wq[sl]
        psi, grad, hess = (v[:, 0] for v in cartesian_derivatives(ev_psi, "S", a1, a2, a))
        chi, cgrad, chess = (v[:, 0] for v in cartesian_derivatives(ev_chi, "S", a1, a2, a))
        x1, x2, xr = qd.frame(a1, a2, a)
        vals = el1_a1.integrands(psi, grad, hess, chi, cgrad, chess, x1, x2, xr, E0)
        for key, arr in (("chi_ha", vals["plain"]), ("chi_g", vals["chi_g"]), ("chi_psi", vals["chi_psi"]),
                         ("chi_w", chi * fields(psi, grad, x1, x2)[0])):
            add(key, arr, w)
    norm = sums["norm"]
    q = {k: v / norm for k, v in sums.items()}
    smooth = q["chi_ha"] - q["chi_g"]
    s2 = smooth - (4 / Z) * (q["qf"] - q["ha"] * q["q"]) - (q["qw"] - q["w"] * q["q"]) + (4 / Z) * q["qg"]
    return {"omega": state.omega, "N": N, "order": n, "block": block, "points": int(r1.size), "E": E0, "S2": s2,
            "smooth_part": smooth, "qf": q["qf"], "H_A_mean": q["ha"], "QL_mean": q["q"], "qW": q["qw"],
            "W_mean": q["w"], "qg": q["qg"], "wt_mean_from_vectors": mean,
            "norm_rel": norm / (2 * math.pi**2 * s) - 1, "chi_psi": q["chi_psi"], "psi_g": q["psi_g"],
            "vec_psi": float(np.max(np.abs(sv - Sx)) / np.max(np.abs(Sx))),
            "chi_w_rel": float(wv @ cf) / s / (norm / (2 * math.pi**2 * s)) / q["chi_w"] - 1,
            "seconds": round(time.time() - t0)}


def s2_guards(row):
    return sorted(k for k, lim in S2_LIMITS.items() if not abs(row[k]) <= lim)


def apply_rule_s2(rows):
    """Rule S2 of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    other = [r for r in rows if (r["omega"], r["order"]) == (10, 10) and r["block"] == 7000]
    missing = [k for k in S2_NEED if k not in by] + ([] if other else ["(10, 10) with blocks of 7000"])
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in rows if s2_guards(r)
           and ((r["omega"], r["order"]) in S2_NEED)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v = by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v - by[(8, 10)]["S2"]), "quadrature": abs(v - by[(10, 8)]["S2"]),
              "rounding": abs(v - other[0]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2 of el1_d1.py: Omega = 10 at order 10; u = twice the change from Omega = 8 "
                     "plus the change from order 8 plus the change with the other block size",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v - by[(8, 10)]["S2"]},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(10, 10)][k] for k in S2_LIMITS}}


def one_electron_s2(charge):
    """SymPy, exact, hydrogen-like 1s: (S_2 direct, S_2 by the transformed formula, -2Z <G' H_A psi|W psi> with
    the closed-form perturbed function of H_A as in run 1, the two residuals of the perturbed-function
    equations). The first two must be equal, the third must equal -2Z times them, the residuals must be 0."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    Zs = sp.Integer(charge)
    psi = sp.exp(-Zs * r)
    E, V = -Zs**2 / 2, -Zs / r
    lap = lambda f: sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r                     # noqa: E731
    integ = lambda f: sp.integrate(sp.expand(f) * 4 * sp.pi * r**2, (r, 0, sp.oo))    # noqa: E731
    norm = integ(psi**2)
    avg = lambda f: sp.simplify(integ(f) / norm)                                 # noqa: E731
    EmH = lambda f: E * f + lap(f) / 2 - V * f                                   # noqa: E731  (E - H) f
    hA = -sp.Rational(1, 2) * (E - V)**2 * psi - (Zs / 4) * sp.diff(psi, r) / r**2
    Wpsi = sp.diff(psi, r) / r**2
    mean_hA, mean_W = avg(psi * hA), avg(psi * Wpsi)
    QL = Zs**2 / 2 * sp.log(r)
    g = -lap(QL) * psi / 2 - sp.diff(QL, r) * sp.diff(psi, r)
    c = sp.Symbol("c")
    # direct: chi_W = G' (W - <W>) psi
    u = -2 * Zs * sp.log(r) - 2 * Zs**2 * r + c
    chi_W = u.subs(c, sp.solve(avg(u * psi**2), c)[0]) * psi
    res_W = sp.simplify((EmH(chi_W) - (Wpsi - mean_W * psi)) / psi)
    direct = avg(chi_W * hA)
    # transformed: chi_wt = G' wt, wt = (W - <W>) psi - (4/Z) g
    wt = Wpsi - mean_W * psi - (4 / Zs) * g
    ut = -2 * Zs**2 * r + c
    chi_wt = ut.subs(c, sp.solve(avg(ut * psi**2), c)[0]) * psi
    res_wt = sp.simplify((EmH(chi_wt) - wt) / psi)
    qf, q, qW, qg = avg(QL * psi * hA), avg(QL * psi**2), avg(QL * psi * Wpsi), avg(QL * psi * g)
    transformed = (avg(chi_wt * hA) - avg(chi_wt * g) - (4 / Zs) * (qf - mean_hA * q) - (qW - mean_W * q)
                   + (4 / Zs) * qg)
    # run 1's form of the same term: the perturbed function of H_A in closed form, then W
    uA = -Zs**2 / 2 * sp.log(r) + c
    chi_A = uA.subs(c, sp.solve(avg(uA * psi**2), c)[0]) * psi
    res_A = sp.simplify((EmH(chi_A) - (hA - mean_hA * psi)) / psi)
    sec = -2 * Zs * avg(chi_A * Wpsi)
    return sp.simplify(direct), sp.simplify(transformed), sp.simplify(sec), (res_W, res_wt, res_A)


def apply_rule_s2b(rows):
    """Rule S2b of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    other = [r for r in rows if (r["omega"], r["order"]) == (10, 10) and r["block"] == 7000]
    need = [(6, 10), (8, 10), (10, 10), (10, 12)]
    missing = [k for k in need if k not in by] + ([] if other else ["(10, 10) with blocks of 7000"])
    used = [by[k] for k in need if k in by] + other
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in used if s2_guards(r)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v, v10 = by[(10, 12)]["S2"], by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v10 - by[(8, 10)]["S2"]), "quadrature": abs(v - v10), "rounding": abs(v10 - other[0]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2b of el1_d1.py: Omega = 10 at order 12; u = twice the change from Omega = 8 "
                     "(order 10) plus the change from order 10 plus the change with the other block size",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v10 - by[(8, 10)]["S2"], "order 10 -> 12 (Omega 10)": v - v10},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(10, 12)][k] for k in S2_LIMITS}}


def apply_rule_s2c(rows):
    """Rule S2c of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    other = [r for r in rows if (r["omega"], r["order"]) == (10, 10) and r["block"] == 7000]
    need = [(6, 10), (8, 10), (10, 10), (10, 12), (12, 12)]
    missing = [k for k in need if k not in by] + ([] if other else ["(10, 10) with blocks of 7000"])
    used = [by[k] for k in need if k in by] + other
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in used if s2_guards(r)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v, v10, v1010 = by[(12, 12)]["S2"], by[(10, 12)]["S2"], by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v - v10), "quadrature": abs(v10 - v1010), "rounding": abs(v1010 - other[0]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2c of el1_d1.py: Omega = 12 at order 12; u = twice the change from Omega = 10 "
                     "(order 12) plus the change from order 10 (Omega = 10) plus the change with the other block size",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v1010 - by[(8, 10)]["S2"],
                      "Omega 10 -> 12 (order 12)": v - v10, "order 10 -> 12 (Omega 10)": v10 - v1010},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(12, 12)][k] for k in S2_LIMITS}}


def apply_rule_s2d(rows):
    """Rule S2d of the docstring. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows if r["block"] == 20000}
    alt = {(r["omega"], r["order"]): r for r in rows if r["block"] == 7000}
    need = [(6, 10), (8, 10), (10, 10), (10, 12), (11, 12)]
    missing = [k for k in need if k not in by] + [f"{k} with blocks of 7000" for k in ((10, 10), (11, 12)) if k not in alt]
    used = [by[k] for k in need if k in by] + [alt[k] for k in ((10, 10), (11, 12)) if k in alt]
    bad = {str((r["omega"], r["order"], r["block"])): s2_guards(r) for r in used if s2_guards(r)}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    v, v10, v1010 = by[(11, 12)]["S2"], by[(10, 12)]["S2"], by[(10, 10)]["S2"]
    budget = {"basis": 2 * abs(v - v10), "quadrature": abs(v10 - v1010), "rounding": abs(v - alt[(11, 12)]["S2"])}
    return {"value": v, "u": sum(budget.values()), "budget": budget,
            "label": "estimate; rule S2d of el1_d1.py: Omega = 11 at order 12; u = twice the change from Omega = 10 "
                     "(order 12) plus the change from order 10 to 12 (Omega = 10) plus the change with the other "
                     "block size at Omega = 11",
            "steps": {"Omega 6 -> 8 (order 10)": by[(8, 10)]["S2"] - by[(6, 10)]["S2"],
                      "Omega 8 -> 10 (order 10)": v1010 - by[(8, 10)]["S2"],
                      "Omega 10 -> 11 (order 12)": v - v10, "order 10 -> 12 (Omega 10)": v10 - v1010,
                      "blocks 20000 -> 7000 (Omega 10, order 10)": alt[(10, 10)]["S2"] - v1010,
                      "blocks 20000 -> 7000 (Omega 11, order 12)": alt[(11, 12)]["S2"] - v},
            "minus_2Z_S2": -2 * Z * v,
            "guards_at_the_value_row": {k: by[(11, 12)][k] for k in S2_LIMITS}}


D1_INPUTS = ("Q1", "Q3", "Q4", "Q7", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q21", "Q22", "Q24", "Q28",
             "Q51", "Q53", "Q56")


def d1_first_order_per_electron(E, Z, q, ln2):
    """The first-order bracket of YPP18's D_1 (arXiv:1808.00806v3, lines 744-750) for electron 1, in the
    operators of PYP21 Table 4 (definitions: the `quantity` strings of the Table 4 records in
    helium/targets/reference_values.yaml). Works with floats or SymPy. Term by term:
      (Z/2) p1 pi delta(r1) p1                          = (Z/8) Q51
      (Z/r1)(E - V)^2, V = -Z/r1 - Z/r2 + 1/r           = Z [E^2 Q53 + Z^2 Q56 + 3 Z^2 Q15 + Q17 + 2 E Z Q11
                                                             + 2 E Z Q12 - 2 E Q13 - 2 Z Q16 - 2 Z Q14]
        (<1/(r1 r2^2)> = <1/(r1^2 r2)> = Q15 by the symmetry of the state; Z^3/r1^3 is Q56, as in rule D2)
      -X_1/2, X_1 as in el2_d2.py                       = -(Z^2/2) [E Q11 + Z Q56 + Z Q15 - Q16 - Q21/2 - Q22/2]
      -(1/2) p1^2 (Z/r1) p2^2                           = -(Z/2) Q28
      p1^i (Z/r1)(delta^ij/r + r^i r^j/r^3) p2^j        = Z Q24
      [E - (Z+1)/r2 + p2^2/2 + <1/r> + Z^2(9 ln 2 - 7)] pi Z delta(r1)
                                                        = (Z/4) [(E + Q7 + Z^2(9 ln 2 - 7)) Q1 - (Z+1) Q3 + Q4/2]
    RUN 8: THIS READING IS TESTED ONLY IN THE ONE-ELECTRON LIMIT (tests/test_w3_el1_d1.py: the terms with Q1, Q11,
    Q22, Q53, Q56 and E; Q51 is zero there, and no two-electron term is tested). It has not been run on helium
    values: no D_1 of helium exists, and rule D1 must be pushed before one is formed."""
    ev2 = (E**2 * q["Q53"] + Z**2 * q["Q56"] + 3 * Z**2 * q["Q15"] + q["Q17"] + 2 * E * Z * q["Q11"]
           + 2 * E * Z * q["Q12"] - 2 * E * q["Q13"] - 2 * Z * q["Q16"] - 2 * Z * q["Q14"])
    x1 = Z**2 * (E * q["Q11"] + Z * q["Q56"] + Z * q["Q15"] - q["Q16"] - q["Q21"] / 2 - q["Q22"] / 2)
    delta = (Z / 4) * ((E + q["Q7"] + Z**2 * (9 * ln2 - 7)) * q["Q1"] - (Z + 1) * q["Q3"] + q["Q4"] / 2)
    return (Z / 8) * q["Q51"] + Z * ev2 - x1 / 2 - (Z / 2) * q["Q28"] + Z * q["Q24"] + delta


def d1_assemble(E, Z, q, ln2, e4, s2, electrons=2):
    """YPP18's D_1 = -2 Z S_2 + E4 (<2/r> - 4 E) + electrons x (the first-order bracket); <1/r> = Q7."""
    return -2 * Z * s2 + e4 * (2 * q["Q7"] - 4 * E) + electrons * d1_first_order_per_electron(E, Z, q, ln2)


S2_SOURCES = {"b": ("el1_s2_23S_b.json", (10, 12), "rule D1 of el1_d1.py: YPP18's D_1 with rule S2b's S_2"),
              "c": ("el1_s2_23S_c.json", (12, 12), "rule D1b of el1_d1.py: YPP18's D_1 with rule S2c's S_2"),
              "d": ("el1_s2_23S_d.json", (11, 12), "rule D1c of el1_d1.py: YPP18's D_1 with rule S2d's S_2")}


def helium_d1(Z=2.0, s2_rule="b"):
    """Rule D1 (s2_rule "b") or rule D1b (s2_rule "c") of the module docstring: D_1 of 2^3S from stored inputs.
    Returns the rule's outcome."""
    s2_file, s2_key, s2_label = S2_SOURCES[s2_rule]
    here = pathlib.Path(__file__).resolve().parent
    h5 = here.parents[0] / "checks" / "h5"
    ops = json.loads((h5 / "assemble_h5.json").read_text())["2^3S"]["operators"]
    res = json.loads((h5 / "results_h5_23S.json").read_text())
    energies = {r["omega"]: float(r["E"]) for r in res["runs"]}
    eq = json.loads((here.parents[0] / "w2" / "eq_23S.json").read_text())
    s2 = json.loads((here / s2_file).read_text())
    if s2["rule"]["value"] is None:
        return {"label": "estimate; " + s2_label, "guards": {"S2": "its rule gave no value"}, "guards_pass": False,
                "value": None, "u": None}
    x = {k: float(ops[k]["ours"]) for k in D1_INPUTS}
    u = {k: float(ops[k]["u"]) or 1e-8 for k in D1_INPUTS}
    x.update(E=energies[18], E4=float(eq["values"]["E4"]), S2=float(s2["rule"]["value"]))
    u.update(E=2 * abs(energies[18] - energies[16]), E4=float(eq["u"]["E4"]), S2=float(s2["rule"]["u"]))
    ln2 = math.log(2)

    def f(v):
        return d1_assemble(v["E"], Z, v, ln2, v["E4"], v["S2"], electrons=2)

    row = [r for r in s2["rows"] if (r["omega"], r["order"]) == s2_key and r["block"] == 20000][0]
    guards = {"finite": all(math.isfinite(v) for v in list(x.values()) + list(u.values())),
              "E4_minus_H_A_mean": x["E4"] - float(row["H_A_mean"])}
    ok = guards["finite"] and abs(guards["E4_minus_H_A_mean"]) < 1e-3
    out = {"label": "estimate; " + s2_label + ", R3's E4 and H5's Table 4 "
                    "values; u = sum of |dD_1/d input| u(input)",
           "guards": guards, "guards_pass": ok, "value": None, "u": None}
    if not ok:
        return out
    coeff = {}
    for k in x:
        h = 1e-4 * max(1.0, abs(x[k]))
        coeff[k] = (f(dict(x, **{k: x[k] + h})) - f(dict(x, **{k: x[k] - h}))) / (2 * h)
    budget = {k: abs(coeff[k]) * u[k] for k in x}
    out.update(value=f(x), u=sum(budget.values()), budget=budget,
               inputs={k: {"value": x[k], "u": u[k], "coefficient": coeff[k]} for k in x},
               parts={"minus_2Z_S2": -2 * Z * x["S2"], "E4_term": x["E4"] * (2 * x["Q7"] - 4 * x["E"]),
                      "first_order": 2 * d1_first_order_per_electron(x["E"], Z, x, ln2)})
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--rows", action="store_true")
    ap.add_argument("--assemble", nargs="+")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6, 8, 10])
    ap.add_argument("--orders", type=int, nargs="+", default=[10])
    ap.add_argument("--block", type=int, default=20000)
    ap.add_argument("--rule", default="a", choices=("a", "b", "c", "d"))
    ap.add_argument("--d1", action="store_true")
    ap.add_argument("--s2", default="b", choices=("b", "c", "d"), help="with --d1: rule D1 (b), D1b (c) or D1c (d)")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.d1:
        out = {"state": "2^3S", "quantity": "D_1, the 1/k constant of the large-k expansion of k P_L1 (a.u.)",
               "rule": helium_d1(s2_rule=args.s2)}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps({k: out["rule"][k] for k in ("value", "u", "guards", "guards_pass")}, indent=1))
        sys.exit(0)
    if args.check:
        for z in (1, 2):
            print(f"hydrogen-like 1s, Z = {z}: (S_2 direct, S_2 transformed, -2Z S_2 by run 1's form, residuals) =",
                  one_electron_s2(z))
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"], -r["block"]))
        out = {"state": "2^3S", "quantity": "S_2 = <H_A G' W>, the second-order term of D_1 (a.u.)",
               "rule": {"a": apply_rule_s2, "b": apply_rule_s2b, "c": apply_rule_s2c, "d": apply_rule_s2d}[args.rule](rows),
               "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
    elif args.rows:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3S", omega)
            for n in args.orders:
                rows.append(s2_row(st, n, block=args.block))
                print(json.dumps(rows[-1]), flush=True)
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "rows": rows}, indent=1) + "\n")
