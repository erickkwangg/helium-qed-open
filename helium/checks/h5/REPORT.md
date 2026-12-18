# H5: the rest of PYP21 Table 4, and E_SE, E_VP, E_rad2, E_rad3 from our own values

**Exploratory** (DEVIATIONS.md D-003). Every number of ours here is an **estimate**: a finite
variational basis and double-precision quadrature. u is basis tail (assemble_h3.basis_uncertainty)
plus the change between two quadrature orders; it is not a bound. Sources: PYP21 = arXiv:2103.01037v2
(`hea7lamb_v2.tex`), Table 4 at lines 760–835, Table 5; PYP21r = arXiv:2012.00503v2 (appendix E,
lines 2755 and 2760, for Q₅₆ and Q₅₇, as C4a states them).

Run 1 (2026-12-13) was a local agent stopped part-way; it left code and rows but no report. Run 2
(2026-12-18, GitHub Actions) reviewed part of that work, replaced the Q₅₆/Q₅₇ rows, finished the
comparison and the re-assembly, and wrote this report. Run 3 (2026-12-18, GitHub Actions) computed
Q₄₀ and Q₄₁ of 2³P, the last two Table 4 values (section 5).

## 1. Result

- **Table 4.** 2³S: all 64 entries have our number; 63 agree under PREREGISTRATION.md section 2
  (U = u(ours) + half a unit of the printed last digit), and Q₆₃ disagrees (not confirmed). 2³P:
  all 64 have our number (Q₄₀ and Q₄₁ since run 3); 62 agree, Q₆₀ is "in between", Q₆₃ disagrees
  (not confirmed).
- **Table 5, re-assembled from our values** (C0's checked formulas, spin rows ×2 as C0's M3). The
  table below gives our assembly minus the assembly with Table 4's own values: that difference is
  what our Q values change. Apart from E_exch (Q₆₃) and E_SE of 2³P (Q₅₇, inside its u), every
  shift is below 1 × 10⁻⁵ α⁷m.

| term | 2³S ours | ours − Table 4 assembly | Table 5 | verdict | 2³P ours | ours − Table 4 assembly | Table 5 | verdict |
|---|---|---|---|---|---|---|---|---|
| E_SE | −379.060 963 | +0.000 008 | −379.061 | agree | −359.256 515 | +0.000 937 (u 0.004 2) | −359.257 | agree |
| E_VP | −36.094 819 | −0.000 002 | −36.094 | in between* | −34.381 307 | +0.000 006 | −34.381 | agree |
| E_rad2 | −72.471 659 | −0.000 001 | −72.471 | in between* | −69.096 350 | 0.000 000 | −69.096 | agree |
| E_rad3 | 0.223 415 | 0.000 000 | 0.223 | agree | 0.213 009 | 0.000 000 | 0.213 | agree |
| E_exch | −10.638 197 | +0.000 933 | −10.639 | in between | −9.952 583 | −0.001 725 | −9.950 | disagree (unconfirmed) |

(α⁷m; 1 α⁷m ≈ 0.137 MHz.) \* The assembly with Table 4's own values already differs from Table 5
by −0.000 82 (E_VP) and −0.000 66 (E_rad2): that is C0's M4 (Table 5 looks truncated, not rounded,
in some entries), not our values. E_exch's shift is Q₆₃ alone (as H3 found), and for 2³P M4 adds
−0.000 86.

So: no operator other than Q₆₃ moves any of the five terms by more than 0.001 α⁷m (0.14 kHz), and
Q₆₃ moves E_exch by +0.000 93 and −0.001 73 α⁷m (+0.13 and −0.24 kHz). Both are 2 000 to 4 000 times
too small for the 3.5 α⁷m anomaly. Full table: `assemble_h5_output.txt`; data: `assemble_h5.json`.

## 2. Q₅₆ and Q₅₇: a new route

Run 1 formed f(r₁) (the density around the nucleus) by quadrature and subtracted f(0) and f′(0)r₁
inside ∫(…)/r₁² dr₁. A small mismatch between the quadrature f and the exact f(0) is amplified by
1/r₁. Its Q₅₇ rows moved by 3 × 10⁻⁶ from Ω = 12 to 14, then by 2.7 × 10⁻⁴ and 5.3 × 10⁻³ (2³S,
Ω = 16, 18) and by 1.7 × 10⁻² (2³P, Ω = 18). Steps that grow with the basis fail a check that needs no
reference value. (RV1 had called the Ω = 18 value noise, P-040.)

Run 2 integrates by parts (`q57_log.py`):
Q₅₆ = f(0)γ − ∫₀^∞ f′(r) ln r dr and Q₅₇ = f′(0)(1 + γ) − ∫₀^∞ f″(r) ln r dr, with f′ and f″ from
the gradient and Hessian of ψ along the ray of r⃗₁. Only a ln r₁ singularity is left, integrated by
`ea_prime.log_rule`. The identity is checked to 40 digits for three test functions
(`tests/test_h5_q57_log.py`), and f′, f″ against finite differences.

The rule for the value and u was pushed (c7a1d06) before any row was computed, but after Table 4
and run 1's rows had been read: largest Ω of the run (12), order 10; u = basis tail + |order 10 −
order 8|.

| | Ω = 8 | 10 | 12 | order 8 at Ω = 12 | value (u) | Table 4 | verdict |
|---|---|---|---|---|---|---|---|
| Q₅₇ 2³S | 25.512 045 9 | 25.511 832 6 | 25.511 834 5 | 25.511 794 2 | 25.511 834 5 (4.2e-5) | 25.511 837 | agree |
| Q₅₆ 2³S | −23.022 546 9 | −23.022 534 3 | −23.022 534 6 | −23.022 524 5 | −23.022 534 6 (1.0e-5) | −23.022 535 | agree |
| Q₅₇ 2³P | 24.527 055 9 | 24.526 085 0 | 24.525 819 9 | 24.525 777 2 | 24.525 820 (3.1e-4) | 24.525 751 | agree |
| Q₅₆ 2³P | −21.886 227 4 | −21.886 160 0 | −21.886 144 5 | −21.886 133 8 | −21.886 144 5 (2.6e-5) | −21.886 142 | agree |

The 2³S value also agrees with RV1's independent closed form 25.511 84(10) (P-040). The quadrature
term dominates u for 2³S; the basis term dominates for 2³P (still converging, as run 1's rows to
Ω = 14 also showed). With Kato's cusp f′(0) = −2Z f(0) in place of the basis' own f′(0), Q₅₇ moves by
4 × 10⁻⁷ (2³S) and 4 × 10⁻⁵ (2³P) at Ω = 12.

## 3. Q₆₃

Q₆₃ enters only E_exch (first-order part, coefficient (2/15)Z/π; PYP21 lines 245–258), and through it
the 1/Z groups of N2 and the c₁ work that use YPP23's variables. H3 (REPORT.md section 5) already
tried every reading the papers allow: ln r₁ or ln r₂ for ln r, no γ, (ln r + γ)², the e–e tensor,
a δ³(r₁) shift, a multiple of Q₆₂. None fits both states. RV1's independent code gives our value for
the printed operator (P-040). Run 2 adds nothing new here; the finding stands as P-022 states it,
unconfirmed, and still needs the blind checker or the authors.

## 4. The check of PYP21's printed integral formulas

Run 1 found two formulas (lines 621 and 642: kernels 1/(r₁²r₂r²) and its (ln r + γ) partner) off from
quadrature by about 10⁻⁵ relative, changing with quadrature order. Run 2 settles which side is wrong:
the quadrature. Evidence (`check_pyp21_integrals_output.txt`):
- the difference formula − quadrature is the same for all three parameter sets (to 6 × 10⁻¹² and
  7 × 10⁻¹¹), and it shrinks with the order (6.96 → 3.74 × 10⁻⁶ and −8.88 → −5.01 × 10⁻⁵, n = 16 → 22).
  An error located at the origin, where the exponential is 1, behaves like this;
- the exact scaling law (r → r/λ): for a kernel of degree −5, I(2p) = I(p)/2. The printed formula
  obeys it; the quadrature violates it by exactly half its offset (−3.48 × 10⁻⁶). The run's last
  section prints this test for every kernel, with the ln 2 shift for the log kernels.
So the printed formulas are not in doubt. Run 1's grid for this check reaches 10⁻⁹ at the origin;
that is not enough for these kernels. No Table 4 value uses that grid.

## 5. Not done, and what it needs

- **Q₄₀ = p₁²p₂²P² and Q₄₁ for 2³P: done in run 3** (`q40_q41_p.py`, `q40_q41_23P.json`). 2³S has them
  from R3 run 16 (`helium/w2/e6_recoil_vi_23S.json`). R3's Laplacian tables were S-only; run 3 writes
  the P-state form, lap₁ψ_m = x₁_m a + x₂_m b and lap₂ψ_m = x₁_m c + x₂_m d with a, b, c, d functions of
  the triangle (derivation in the docstring), so D_k = ∂₁ₖ + ∂₂ₖ of them needs only r₁ and r₂ partials.
  The tables are checked against SymPy third derivatives of ψ_m in Cartesian coordinates
  (`tests/test_h5_q40_q41_p.py`). Q₄₁ needs the Hessian only (R3's `cartesian_pass`, unchanged). The
  rule (R3 run 16's, unchanged) was pushed in 703fc16 before any row; the values in 9568ac9 before the
  comparison.

  | | Ω = 8 | 10 | 12 | order 8 at Ω = 12 | value (u) | Table 4 | verdict |
  |---|---|---|---|---|---|---|---|
  | Q₄₀ 2³P | 24.527 891 3 | 24.527 720 1 | 24.527 696 5 | 24.527 696 7 | 24.527 696 5 (4.7e-5) | 24.527 699 | agree |
  | Q₄₁ 2³P | 0.067 200 30 | 0.067 201 03 | 0.067 201 26 | 0.067 201 26 | 0.067 201 26 (4.6e-7) | 0.067 201 | agree |

  Guards (Ω = 12, order 10): both norms off by −2.4 × 10⁻¹¹; Q₂₇ by the tables and by the Hessian
  within 4 × 10⁻¹¹ of H5's stored row; ⟨p₁⁴ + p₂⁴⟩ by the two routes within 6 × 10⁻¹¹. u is almost all
  basis: Q₄₀ still falls by 2.4 × 10⁻⁵ from Ω = 10 to 12. Q₄₀ and Q₄₁ do not enter the five terms.
- **Q₆₀ of 2³P** is "in between" (−4.3 × 10⁻⁶ against U 3.3 × 10⁻⁶). H3 noted it still converging at
  Ω = 18; it moves no term by more than 10⁻⁷ α⁷m.
- **The second-order sums of PYP21 Tables 2–3 (S_HR, S_EX and the spin rows)** were not recomputed;
  the assembly takes them from the paper. Run 1's `second_order.py` has code for S_HR and S_EX, not
  reviewed and not run here. What they need is what R3 built for the mα⁶ second-order terms
  (`helium/w2/`: the regularized vectors of `ea_prime.vectors_regularized`, the reduced Green's
  function in the pseudo-state basis, long-double sums at large Ω), with the α⁷ operators of PYP21
  lines 245–334 in place of the α⁶ ones.
- **Review of run 1's code.** Run 2 did not re-derive every kernel of `table4_ops.py`. It checked
  Q₄₈'s kernel against the printed definition, recomputed run 1's Ω = 6 rows with the committed code
  (`review_run1.py`, section 6), and replaced the Q₅₆/Q₅₇ route. Agreement with Table 4 is the main
  evidence for the other kernels; that is not an independent check.

## 6. Run 1's rows: reproduction and the 2³P quadrature order

`review_run1.py`, output `review_run1_output.txt`.
- (a) Run 1's Ω = 6 rows of both states, recomputed with the committed code at order 10, equal the
  stored ones to 10⁻¹³ for every operator, except Q₅₇ (run 1's route) to 3 × 10⁻⁹. So the stored
  rows were made by this code; whether the code's kernels are right is the question of section 5.
- (b) Run 1 left the 2³P quadrature-order check unfinished, so run 1's 2³P u's hold no quadrature
  term (2³S's do, from order 12 at Ω = 18). The proxy (Ω = 10 at order 12) did not fit this run and
  was stopped. For 2³S the quadrature term was at most 2 × 10⁻⁸ outside Q₅₆/Q₅₇; if 2³P is similar, no
  verdict changes, but that is not shown.
