# RV1 area G — wave functions, H3 (E_exch), H5 partial work, R1

Written by the RV1 area-G reviewer (claude-fable-5-2). Saved to this file by the lead reviewer
from the area reviewer's final message, unchanged in substance: the harness stopped the area
reviewer from writing report files after its second draft. The lead reviewer compared the
decisive numbers below (E, Q1, Q3, Q52, Q57, Q63, the R1 margin) with the output files in this
directory; they match. Everything is exploratory (DEVIATIONS.md D-004). Every number is an
estimate (finite variational basis, floating point) unless marked exact.

## 0. Bottom line

- **The project's 2³S wave function and operator code are right.** The reviewer's own code
  (different basis, integral formulas and solver; no project imports) reproduces the energy and
  the operators that carry E_exch.
- **Q63: the project's value is right for 2³S; Table 4's is not the printed operator.** Reviewer:
  −0.034594. Project: −0.0345938. Table 4: −0.045609. The same run reproduces Table 4 for Q62,
  Q58, Q18, Q9 and Q10.
- **"E_exch reproduces Table 5" is worded too strongly for 2³P.** The gap is 0.0026 α⁷m, about
  5 times the allowed U under the preregistered rule. The cause is Q63 alone and it is physically
  irrelevant (0.35 kHz).
- **H5's unfinished assembly holds one misleading number.** Its E_SE is 0.074 (2³S) and 0.173
  (2³P) α⁷m from Table 5. That is noise in Q57 = ⟨1/r₁⁴⟩, read at the largest basis, where it has
  broken down. The reviewer's closed-form Q57 for 2³S agrees with Table 4.
- **H5's open question on PYP21's printed integral formulas is settled:** the formulas are right;
  H5's quadrature is off.
- **R1's certificate holds.** The reviewer's own integral code gives the identical exact rational
  margin.
- No second-order sum has been computed by the project. E_exch's S_EX is PYP21's number.

## 1. Findings by severity

### Critical
None.

### Major

**M1. H5: E_SE "ours" is corrupted by noise in Q57. Do not quote it.**
- Where: `helium/checks/h5/assemble_h5.json` (E_SE ours −378.9865 and −359.0841; Table 5 −379.061
  and −359.257); `assemble_h5.py` takes each value at the largest Ω.
- What: Q57 (regularized, arXiv:2012.00503v2 lines 2758–2761) has total coefficient 13.46 α⁷m per
  unit in E_SE + E_VP (PYP21 lines 315, 325, 395). H5's series is flat and then runs away:

| Ω | 6 | 8 | 10 | 12 | 14 | 16 | 18 | Table 4 |
|---|---|---|---|---|---|---|---|---|
| Q57, 2³S | 25.50937 | 25.51208 | 25.511863 | 25.511865 | 25.511868 | 25.512138 | **25.517400** | 25.511837 |
| Q57, 2³P | 24.5313 | 24.5271 | 24.5262 | 24.5259 | 24.52577 | 24.5212 | **24.5387** | 24.525751 |

- How checked: `indep_q57.py`, `indep_q57_output.txt`. The reviewer's own wave function, Q57 in
  closed form (no quadrature, no cutoff): 25.512439, 25.512268, 25.512107, 25.512001, 25.511937
  for N = 120 to 364. Tail estimate 25.51184 ± 0.0001. The same script gives Q56 = −23.022542
  (Table 4: −23.022535) and Q11 = 4.1704456 (4.170446), and the hydrogenic values exactly.
- What it changes: with Q57 right, E_SE(2³S) moves back onto Table 5. H5 states u(Q57) = 0.017
  and 0.052, so nothing false is claimed yet. But its budget (0.22 and 0.71 α⁷m) cannot test E_SE
  at the 0.1 level.

**M2. H3: "E_exch reproduces Table 5" is an overstatement for 2³P.**
- Where: `helium/checks/h3/REPORT.md` lines 17 and 161. Claim P-022 is worded correctly.
- What: ours − Table 5 = +0.00080 (2³S) and −0.00258 (2³P). The project's u is 2 × 10⁻⁷ and
  2 × 10⁻⁶. Table 5 prints three decimals, so u(ref) = 0.0005. By PREREGISTRATION.md section 2
  that is 1.6 U ("in between") and about 5 U ("disagree"). Even with u(ref) = 0.001, 2³P is 2.6 U.
- Also: the project's Q63 moves E_exch away from Table 5 in both states. The Table-4 assembly is
  −0.00013 and −0.00086 from Table 5. So Table 5 was evidently computed with PYP21's own Q63.
- How checked: `assemble_check.py`, `assemble_check_output.txt`. The reviewer's own transcription
  of PYP21 lines 245–258 and 272–275 reproduces the project's four numbers to six decimals.
- What it changes: wording only.

### Minor

- **m1. H3's u is not the preregistered one and is smaller.** `assemble_h3.basis_uncertainty` uses
  a geometric tail; the preregistration says twice the last change. H3's u is below that for 14 of
  18 operators in 2³P and 3 in 2³S, by up to a factor 2 (`uncertainty_check_output.txt`). No
  verdict changes: with the preregistered u every row but Q63 agrees with Table 4. The deviation
  is not flagged.
- **m2. The Ω = 18 quadrature values are noisier than the Ω = 16 ones.** In 2³S the last change
  exceeds the one before for all 12 quadrature operators (Q55 5 × 10⁻⁸, Q63 6 × 10⁻⁹). In 2³P:
  Q62 8 × 10⁻⁸, Q63 2 × 10⁻⁷. "Reliable to 1e-8 to 1e-9" (report section 9) is too optimistic
  there. Same mechanism as M1.
- **m3. E_exch's u omits the borrowed S_EX.** −0.030546 and 0.000059(2) from PYP21 Tables 2–3 add
  about 10⁻⁶ and 4 × 10⁻⁶. The quoted ±2 × 10⁻⁷ and ±2 × 10⁻⁶ count only the project's own
  operators.
- **m4. H5's integral check claims 1e-10 accuracy for a quadrature that is off by 7 × 10⁻⁶ and
  9 × 10⁻⁵.** `check_pyp21_integrals.py` leaves open which side is wrong for PYP21 lines 621 and
  642. A third route (1D integration over α of the line 619 and 640 formulas, 30 digits) shows
  the printed formulas are right to 27 digits (`check_integral_621_642_output.txt`). The test
  integrand does not vanish at r = 0, unlike a triplet state, so the Table 4 values are not
  affected.
- **m5. H3's "independent review" of Q63 shared the wave function and the definition.** The
  report says so. For 2³S this review closes that gap. For 2³P it is still the only check.

### Notes

- **N1. Q63 conventions.** Table 4 line 830 prints the Q62 kernel times (ln r + γ). PYP20
  (arXiv:2004.12728v2, lines 1929–1931) has (Z/15π) × kernel × (… + γ + ln r) + (1↔2). The
  factor 2 gives PYP21's (2/15) Z Q63/π with Q63 for electron 1 only. The project's reading, pair
  convention and coefficient 0.08488 are consistent with both papers. The effect is +0.000935 and
  −0.001726 α⁷m; "at most 0.002" is right.
- **N2. Regularization.** The kernel is conditionally convergent at r₁ → 0. In the reviewer's run
  the integral of its absolute value grows with the grid (16.6, 17.7, 18.7) while the signed
  integral is stable. Angle first is the prescription under which Q62 matches Table 4.
- **N3. Other readings for 2³S:** (ln r₁ + γ) gives −0.01620; (ln r₂ + γ) gives −0.00186; ln r
  alone gives −0.02438. None is −0.045609.
- **N4. Oddity.** Table 4's two Q63 values differ by 0.5% between the states; Q62 differs by a
  factor 2.9.
- **N5. The project's own share of E_exch.** The first-order part (13 operators) and the small
  second-order bracket are its own. S_EX is PYP21's: −0.061092 (0.57% of E_exch, 2³S) and
  +0.000118 (2³P).
- **N6. Second-order sums.** `second_order.py` exists but has no output. The sum ⟨H_R′ G′ H_R⟩
  (203.05 and 190.80) has coefficient 2.08 α⁷m per unit, so it needs 0.05 absolute accuracy to
  test E_SE at 0.1 α⁷m.

## 2. Confirmed right

2³S. "Reviewer": one Hylleraas exponent pair (2, 17/20), perimetric-coordinate integrals,
gradient-form kinetic energy, Arb inverse iteration; delta operators and Q11, Q56, Q57 in closed
form; the rest by the reviewer's own 3D quadrature. Independent of the project in basis, formulas
and code. Only the printed operator definitions are shared.

| Quantity | Reviewer (N = 364; 286 for quadrature) | Project (Ω = 18) | PYP21 Table 4 |
|---|---|---|---|
| E | −2.17522937791 (3.3 × 10⁻¹⁰ above reference) | −2.175229378236791303 | — |
| Q1 | 16.5920732 (tail estimate 16.592071) | 16.5920713 | 16.592071 |
| Q3 | 4.6487242 | 4.6487244 | 4.648724 |
| Q52 | 8.1259829 | 8.1259816 | 8.125982 |
| Q7 | 0.268197855 | 0.268197855 | 0.268198 |
| Q53 | 1.15466415 | 1.15466415 | 1.154664 |
| Q9 | 0.0388615 | 0.0388614857 | 0.038861 |
| Q10 | 0.026567 | 0.0265667830 | 0.026567 |
| Q11 | 4.1704456 | 4.1704456 (H5) | 4.170446 |
| Q18 | 0.0113311 | 0.0113311232 | 0.011331 |
| Q58 | 0.0265155 | 0.0265154229 | 0.026515 |
| Q56 | −23.022542 | −23.022535 (H5) | −23.022535 |
| Q57 | 25.51194 (tail estimate 25.51184) | 25.51186 at Ω 10–14; 25.5174 used | 25.511837 |
| Q62 | −0.0176878 | −0.0176879504 | −0.017688 |
| **Q63** | **−0.0345944** | **−0.0345937960** | **−0.045609** |
| E_exch first order (reviewer's 10 operators, Table 4 for the other 7) | −10.577868 | −10.577870 | −10.578803 |

- **R1 certificate (exact).** `r1_independent_check.py` re-evaluates the 355-function Rayleigh
  quotient with the reviewer's own integral code in exact rationals. The margin,
  1.806325986850679 × 10⁻¹⁰, equals the stored 650/659-digit rational exactly. This also confirms
  S7's integrals for every power and exponent used. It took 13 s.
- **R1 logic.** The threshold −Z²/2 is right for infinite nuclear mass. The trial function is a
  symmetric singlet with non-negative integer powers and positive exponents, so it is in the form
  domain; the reviewer's kinetic energy is the quadratic form itself and agrees exactly.
  `check_certificate.py` rebuilds everything from the stored rationals, trusts no stored
  intermediate, and fixes 9111/10000 in code.

## 3. Verdict per task

- **S7, S8, S9:** sound.
- **R1:** sound. A blind checker (R1c) is still formally due; this check used R1's certificate
  file but the reviewer's own integrals.
- **H3:** sound with caveats (M2, m1, m2, m3, m5). 2³P rests on the project's own P-state code
  plus agreement with Table 4.
- **H5 (partial):** not yet usable. 62 of 64 operators are computed (Q40, Q41 missing) and agree
  with Table 4 to about 10⁻⁶, except Q57 (M1) and Q63. No second-order sums.

## 4. Not covered

- 2³P by an independent wave function.
- S_EX and `second_order.py` (header read only).
- Q6T, Q25, Q54, Q55, Q59, Q60, Q61 for 2³S (0.003 to 0.02 α⁷m each in E_exch).
- All 2³P operators and the other H5 operators: judged only by agreement with Table 4.
- The derivation of the coefficients. The project's test suite was not run.

## 5. Suggestions

1. H5: compute Q56 and Q57 in closed form or in Arb; read each operator at the basis where it is
   stable; re-assemble E_SE.
2. H3 report: replace "reproduces Table 5" by the statement in M2; quote u by the preregistered
   rule or record the deviation.
3. Add a blind checker for Q63 in 2³P with an independent P-state code.
4. H5 report: record that PYP21's printed integral formulas are correct.

## Files

All in `reviews/RV1/G_wavefunctions/`: `indep_hyl.py`, `indep_q63.py`, `indep_q57.py`,
`assemble_check.py`, `uncertainty_check.py`, `check_integral_621_642.py`,
`r1_independent_check.py` (each with its `_output.txt`), and `run_all.sh`. Sources:
arXiv:2103.01037v2, 2004.12728v2, 2012.00503v2 (hashes in `../sources.sha256`).
