# RV1 — Independent review of every result so far

Reviewer: claude-fable-5-2 (the research was done by claude-opus-5-5). Review run 4,
2026-12-14, GitHub Actions run 49348818201. Status: **complete** for the task's "Done when";
what was not covered is listed in section 7.

Everything here is **exploratory** (DEVIATIONS.md D-004). Every number of the reviewer's is an
**estimate** unless marked exact. Nothing of another task was changed: no code, result, claim or
status. Line numbers refer to the repository at commit 2002e83 and to the arXiv LaTeX sources
whose hashes are in `reviews/RV1/sources.sha256`.

How the review was done: seven areas, each with its own scripts and outputs under
`reviews/RV1/<area>/`. Areas C, D, E and G were reviewed by separate reviewer agents of the same
model, each working from the sources and writing its own code; the lead reviewer did areas A, B
and F and compared the decisive numbers of the others with their output files. Section 8 says
how their findings reached this file.

## 1. Bottom line

1. **No computed number of the project was found wrong beyond its stated uncertainty.** The
   wave functions, the operator values, the 1/Z coefficients, the re-assembly of the published
   table, the divergence bookkeeping and the re-derivation of the −193/165 term all survive
   re-computation with independent code.
2. **Several conclusions are stated more strongly than the evidence allows.** The pattern is the
   same each time: the project re-evaluates a published formula, gets the published number, and
   writes "confirmed" or "ruled out". That confirms the paper's arithmetic. It cannot confirm
   that the formula is complete. Findings 1 to 9 below.
3. **The all-order cross-check (R2, H1) has no power at the size of the anomaly.** The
   extrapolated deviation is set by the assumed fit form, not by the data (finding 4).
4. **What the hunt has missed is the possibility that nothing is wrong with the α⁷ formulas.**
   The two largest two-electron α⁷ terms (E_exch, −10.6 α⁷m, and the two-electron part of E_L,
   +9.9) are one physical effect: a photon exchanged between the 1s core and the outer electron,
   with retardation. Their shared logarithm, ln(α·r₂·k₀), is nearly zero for n = 2, which means
   the expansion parameter of this effect is of order one there.
5. **A model of that effect, kept exact in α·r₂, gives a remainder beyond α⁷ of −3.43 α⁷m for
   2³S** (−0.47 MHz; with a real wave function and no adjustable number). The anomaly is
   −3.505(384) α⁷m. For 2³P the model gives −3.1 to −3.2 (anomaly −3.25 to −3.65). The same
   model, with no free number, accounts for the Z-dependence of the published all-order
   two-photon-exchange data for 2³S between Z = 10 and 40: all of it with the factor 1.1 of
   section 4.3, and all but 4 to 6% of the change without it.
6. **The model is a lead, not a result.** It is one mechanism in a frozen-core picture. It has
   one clear tension: it moves the 3³D₁ level by −0.10 MHz, and the data say −0.008(37) MHz.
   Its test for the 2³P states against the all-order data is not clean. It has not been
   blind-checked.
7. **Recommended next step:** compute the two-electron retardation energy without the α
   expansion and with all diagrams (task N1), and in parallel two cheap tests that can refute
   the lead (N2, N3). Section 6.

## 2. Findings, ranked by severity

### Critical (a result is wrong beyond its uncertainty)

None.

### Major (a conclusion is unjustified or overclaimed, or a check is circular or was not done)

**1. The hunt assumes that a correct α⁷ formula is enough. That is untested, and probably false
for this effect.**
- Where: the hunt's framing, `helium/TASKS.md` line 103 ("What is already settled"), and
  `helium/approaches/A1_anatomy.md` line 76 ("The mechanism must therefore be ...
  short-ranged").
- What: every task checks whether published α⁷ formulas were derived and evaluated correctly.
  None asks whether the series in α converges for the two-electron retardation term at n = 2.
  PYP21's α⁸ estimate scales one-electron terms with the density at the nucleus and cannot
  contain this effect. A1's "short-ranged" does not follow from its data: they only say that the
  3³D₁ level is shifted by less than about 0.08 MHz (2σ).
- How checked: `F_overall/noncontact_decomposition.py` (the two large terms cancel to 10%:
  −10.639 + 9.853 for 2³S); `F_overall/thomson_model.py` and `thomson_remainder.py` (the
  mechanism exact in α·r₂: at the helium distance the α⁷ truncation is near zero and the exact
  value is −1.2 times the coefficient of the logarithm); `thomson_real_wavefunction.py`
  (−3.43 α⁷m for 2³S); `thomson_group_N.py` (all-order data). Details in section 4.
- What it changes: the ranking of next tasks (section 6), and the reading of every "the formula
  is right" result: such results do not shorten the list of suspects by much.

**2. "E_exch is ruled out as the cause" is too strong.**
- Where: the summary in the RV1 task text (`helium/TASKS.md` line 166) and line 103. X1's own
  journal entry is more careful ("an unlikely cause, within the limits above").
- What is shown: the coefficient of the dominant operator of E_exch (99.2% of it for 2³S) is
  right, and its expectation values are right.
- What is not shown: that PYP20's list of contributions is complete; that the low-energy
  partner inside E_L is numerically right; anything beyond order α⁷.
- How checked: three computations of the coefficient now agree: X1; the area D reviewer's
  `D_exch_derivation/rv1d_thomson_euclid.py` (Euclidean photon propagator, coordinate space, no
  cutoff, no regions: difference exactly 0 for the seagull chain, 80/88 of the logarithm) and
  `rv1d_h1_chain.py` (the other chain, 1.6 × 10⁻²⁰); and the lead's `F_overall/thomson_model.py`
  check C5 (time-ordered, 1 × 10⁻¹⁷). Expectation values: area G's independent code.
- What it changes: wording. Suggested: "The dominant term of the published E_exch operator is
  confirmed, coefficient and expectation values. If the cause is in the exchange sector, it is
  a contribution outside PYP20's list, an error in the low-energy partner E_L, or the orders
  beyond α⁷."

**3. H2: "c₁⁽⁷,¹⁾ is right" is stated without its scope, and H1's variant CR2 is dismissed by a
category mistake.**
- Where: `JOURNAL.md` lines 381 and 394; `helium/derivation/c1-coefficient/NOTES.md` lines 307,
  312, 349, 350; `helium/TASKS.md` H2 notes (line 122: "need not be weighed in any state now").
- What: H2 and YPP23 evaluate the same formula (YPP23 eq. 3). Their agreement shows that
  YPP23's fitted numbers follow from that formula at order 1/Z. It cannot show the formula is
  complete. CR2 compares the all-order data with the formula and can see a missing logarithm;
  H2 cannot. So "the direct value fixes the extra single log at 1.3 × 10⁻⁵" is wrong: CR2's
  +0.07 ± 0.14 remains the only test, and the helium anomaly would need only 0.013 there.
- How checked: `E_c1_coefficient/rv1e_eq3_assembly.py` (own reading of eq. 3; the hydrogen
  limit c₀ agrees exactly), `rv1e_scope_audit.py` (the sentences and the scale 270.5 α⁷m per
  unit of c₁⁽⁷,¹⁾).
- What it changes: CR2 stays a live variant. H2's conclusion should read: "YPP23's fitted
  c₁⁽⁷,¹⁾ is what eq. 3 gives at order 1/Z; whether eq. 3 is complete is not tested."
- The numbers themselves are right: section 3.

**4. R2 and H1: the fit form, not the data, sets the deviation D. The label O3 is not robust, and
H1's "disagree under ALT" should be dropped.**
- Where: `helium/allorder-crosscheck/RESULT.md` lines 7–12 and 66–67; `CLAIMS.md` P-006 and
  P-021; `helium/allorder-crosscheck/h1/PLAN.md` line 50; `h1/REPORT.md` lines 11, 81–87.
- What: for 2³S, polynomial degrees 1 to 6 give D = −0.350, −0.251, −0.195, −0.124, −0.075,
  +0.072. Forms that all fit the points give D from −0.73 to +0.11. With the cubic as primary
  fit the plan's own rules give "agree" (O6). On a function with a known limit (the hydrogenic
  self-energy) the same procedure errs to one side, and H1's ALT rule under-covers the true
  error by a factor 2.2. The three same-sign deviations are one common-mode curve, not three
  observations. YPP23's own extrapolation, read from its Figure 1, is −0.158(90), −0.140(97),
  −0.145(91): 40% smaller than R2's.
- How checked: `C_allorder/FINDINGS.md` (run 1) with `rv1c_fits_output.txt`,
  `rv1c_closure_hydrogen_output.txt`, `rv1c_common_mode_output.txt`, `rv1c_figure_output.txt`.
  R2's own numbers are reproduced exactly by an independent parser and fit code.
- What it changes: read P-006 as "no power at the anomaly's size; D between about −0.3 and 0
  for conventional forms". The work order that R2's label implies has no evidential basis, as
  `RESULT.md` itself says.
- New in run 4 (`F_overall/thomson_group_N.py`): for 2³S the model of finding 1 turns D from
  −0.25 into −0.06 to +0.01 (section 4.4).

**5. X1 did half of its assignment and was marked done.**
- Where: `helium/TASKS.md` X1, "Do" (line 215): "... and its counterparts in E_SE and E_VP."
  `helium/derivation/a7-nonradiative/x1/NOTES.md` does not mention E_SE or E_VP. The "Done
  when" line is narrower than the "Do" line.
- Why it could matter: the same operator Q₃ = ⟨4πδ³(r₁)/r₂⟩ carries −37.9 α⁷m in E_SE's
  logarithm for 2³S, three times E_exch's; a 9% error there equals the anomaly
  (`D_exch_derivation/rv1d_sizes_output.txt`).
- Why the risk is smaller than that: the lead's frozen-core test
  (`F_overall/frozen_core_test.py`, run 1). A distant outer electron shifts the core's potential
  by a constant, so a radiative correction of the core must not respond to it. The printed E_SE
  and E_VP satisfy this exactly: with a 1s core and an outer electron in a distant orbit, the
  1/n² part of each vanishes identically in Z. Changing any one Q₃ coefficient alone breaks it
  (the output lists eight cases) and would give a distant electron a spurious long-range
  energy, which is the kind of error the anomaly would need. The core coefficients in that
  identity are fixed by the hydrogen limit, which C0 and C8 confirm. What the test cannot see
  is an error that vanishes for a distant electron.
- What it changes: X1's entry should say what was left out. A separate derivation of those
  counterparts is low priority.

**6. H2 run 6: the c₁⁽⁷,⁰⁾ comparison (claim P-034) is circular in β_L.**
- Where: `JOURNAL.md` line 416; `CLAIMS.md` P-034.
- What: YPP23 line 492 says its values used the relativistic Bethe logarithm of YPP22b. That is
  the table from which the project fits β_L,₁. So β_L cancels in the comparison; the check would
  pass just the same if β_L were wrong. "If the published β_L is right" points the wrong way.
  What is tested is the rest, −0.105 of the 0.321, to about ±0.004 to ±0.01.
- How checked: `E_c1_coefficient/rv1e_published_fits.py` (weighted fits of the table give
  β_L,₁ = 1.181 to 1.192; the project's u = 0.0097 is conservative), `rv1e_eq4_reading.py`.
- What it changes: wording of P-034 and of the journal's conclusion. The limited conclusion
  stands: YPP23's fit of this coefficient is not the source of a −0.25 deviation.

**7. X1 is a re-computation from PYP20's starting formulas, not an independent derivation; its
second scheme shares the integrands; H4 item (ii) is complete only relative to PYP20's Table I.**
- Where: X1's title and status lines; claims P-013 and P-025; the journal's "comes out exactly
  as published, in two schemes".
- What: every input of `assemble.py` starts from an expression PYP20 writes. A missed diagram
  or a wrong split of the calculation would be reproduced. `cutoff_scheme.py` re-integrates the
  same integrands with a sharp cutoff: a test of the regularization, not of the physics.
  `h4_other_diagrams.py` checks the classes of PYP20's Table I; a class the paper missed is not
  in the table. X1's and the claims' "limits" paragraphs say all this; the headlines do not.
- How checked: reading of the scripts against PYP20; the two reviewer computations of finding 2
  supply the missing test of the set-up for the larger chain.
- What it changes: wording ("independent re-computation from the published starting formulas,
  with two regularizations"; "of PYP20's Table I").

**8. H5's unfinished assembly holds a misleading number: its E_SE is off by noise in Q₅₇.**
- Where: `helium/checks/h5/assemble_h5.json` (E_SE "ours" −378.9865 and −359.0841; Table 5:
  −379.061 and −359.257); `assemble_h5.py` takes each value at the largest basis.
- What: Q₅₇ = ⟨1/r₁⁴⟩ (regularized) is flat up to Ω = 14 and then runs away (25.511868,
  25.512138, 25.517400 for Ω = 14, 16, 18; Table 4: 25.511837). Its coefficient in E_SE + E_VP
  is 13.46 α⁷m per unit.
- How checked: `G_wavefunctions/indep_q57.py`: Q₅₇ in closed form with the reviewer's own wave
  function gives 25.51184(10).
- What it changes: do not quote H5's E_SE yet. H5 states a large u for Q₅₇, so nothing false is
  claimed, but its budget (0.22 and 0.71 α⁷m) cannot test E_SE at the 0.1 level.

**9. H3: "E_exch reproduces Table 5" is too strong for 2³P.**
- Where: `helium/checks/h3/REPORT.md` lines 17 and 161 (claim P-022 is worded correctly).
- What: ours − Table 5 = +0.00080 (2³S) and −0.00258 (2³P). With the preregistered rule that is
  "in between" and about 5 U ("disagree"). The cause is Q₆₃ alone: the project's value is right
  for the printed operator, and Table 5 was evidently computed with PYP21's own Q₆₃
  (−0.045609; reviewer and project: −0.034594). The effect is 0.35 kHz.
- How checked: `G_wavefunctions/indep_q63.py`, `assemble_check.py`.
- What it changes: wording only.

### Minor

| # | Where | What | Checked by | Changes |
|---|---|---|---|---|
| 10 | `c1-coefficient/qt57_first_order_output.txt` | Q̃₅₇,₁(2³S) is 0.332 505 68, not 0.332 534: off by 1.0 of its stated u. The rule "take the largest basis" picks a worse basis; three inputs sit at exactly 1 u. | `E_c1_coefficient/rv1e_first_order_pair.py`, `rv1e_basis_pattern.py` | c₁⁽⁷,¹⁾(2³S) moves from −0.482 877 to −0.482 886, towards YPP23's −0.482 89(4) |
| 11 | `CLAIMS.md` P-035 | H2 run 7: u = 2 × 10⁻⁷ for the Bethe-logarithm coefficient has no outside confirmation; "agrees to 5 digits" is what is established | `rv1e_published_fits.py` part B | wording |
| 12 | Claims P-013, P-023 to P-025, P-028, P-030 to P-032 | They cite "cold reviews" by helper agents whose code and outputs are not in the repository (scripts exist only for H2 runs 5 and 6). CLAUDE.md: agents "show all of it". The helpers were the same model, briefed by the lead with its own reading of the formulas. | reading | keep helper scripts, or stop citing them as evidence |
| 13 | `x1/NOTES.md` 5c and section 4; H2 notes (S_FS, Q₅₁, 2³P centroid) | Steps argued in prose, against "No hand algebra". None is wrong; the seagull prefactor is confirmed in code by `rv1d_thomson_euclid.py` | areas D, E | move them into code when touched next |
| 14 | `x1/NOTES.md` sections 1 and 5d, P-011, P-013, `assemble.py` | The contact term is cited at PYP20 "lines 1937–1939"; it is at 1932–1934 (eq. H7exch runs 1914–1936) | area D | fix the citation |
| 15 | `x1/b3_size_estimate.py`, P-012, P-024 | The sign of P-012's shift is not established (it rests on a rewrite "not derived here"); the magnitude 0.50 kHz is confirmed | `rv1d_p012_check.py` | none for the anomaly |
| 16 | `helium/checks/h3/assemble_h3.py` | H3's basis uncertainty is not the preregistered "twice the last change" and is smaller for 14 of 18 operators in 2³P; the Ω = 18 quadrature values are noisier than Ω = 16; E_exch's u omits the borrowed S_EX | `G_wavefunctions/uncertainty_check.py` | no verdict changes |
| 17 | `helium/checks/h5/check_pyp21_integrals.py` | Claims 10⁻¹⁰ for a quadrature that is off by 7 × 10⁻⁶ and 9 × 10⁻⁵; PYP21's printed formulas (lines 621, 642) are right to 27 digits | `G_wavefunctions/check_integral_621_642.py` | H5's open question is settled: the paper is right |
| 18 | A3 plan line 148; `RESULT.md` | u for a₆₀ too small (5 × 10⁻⁵ assumed, refits give 3 × 10⁻⁴ to 1.5 × 10⁻³); the fit family lacks the leading expected term x²L³; H0's new 2³P₀ target makes the primary fit fail the plan's own admissibility test, and H1 did not report it | area C m1–m3 | U grows slightly; no verdict changes |
| 19 | `h1/REPORT.md` 9–11, 86; P-021 (c) | "The hint survives" was decided before H1 ran: its fixed-coefficient fit is R2's fit | area C m4 | say "H1 adds no constraint to R2's total" |
| 20 | Claims P-031 to P-035 | "GitHub Actions (task H2, run N, lead)" without a run ID; CLAIMS.md asks for run IDs | reading | add the IDs |
| 21 | `helium/checks/c0/REPORT.md` line 14 and C0's journal entry | The factor-of-2 question is given as 0.72 and 5.47 kHz; C0c narrowed it to the B and C rows, 0.553 and 5.065 kHz | reading of C0c | already corrected by C0c; nothing to do |
| 22 | `reviews/RV1/F_overall/thomson_model.py` (the reviewer's own) | Its check C3 prints a mismatch of 0.7. That is the check's integrator failing, not the formula (`c3_quadosc_artifact.py`) | lead | rewrite C3 before anyone reuses the script |

### Rule points (CLAUDE.md)

- No gate was marked passed and no claim is above `derived`.
- Exploratory work is labelled as such, and sources carry arXiv IDs with lines throughout.
- Breaks, all small: hand algebra in the places of finding 13; helper-agent evidence that
  cannot be re-run (12); missing run IDs (20).
- Transcriptions used inside H2 (eq. 3, eq. 4, four tables) have no blind checker. The area E
  reviewer's own converter gives difference 0, but a review is not a `checker` task.

## 3. Verdict per task

"Sound" means: the decisive steps were re-run or re-derived with independent code and agree.

| Task | Verdict | Basis |
|---|---|---|
| C0, C0c (Table 5 re-assembly) | **Sound.** | Lead and blind checker agree to 8 × 10⁻⁸. The reviewer's own typing of E_exch, E_SE and E_VP equals C0's symbol for symbol (`frozen_core_test_output.txt`). Both He⁺ typos (sign of β; missing 1/π) confirmed by the reviewer's arithmetic from the source lines, with A₆₀ = −30.924 149 46 (`A_prereg_checks/rv1a_checks_output.txt`). The factor of 2 in the spin-dependent rows was not re-derived; it is 0.1% of the anomaly. |
| C1 (divergences) | **Sound, within its stated scope.** | 201 of 201 citations found on their lines in the reviewer's copies. Scope: it shows the coefficients of the cutoff logarithms cancel. It does not test that the finite parts of E_L and E_exch use the same cutoff (section 5, item 2); C1's own finding F3 says the cancellation "protects 88/45, not −193/165". |
| C4a (operator definitions) | **Sound** (light check). | 92 of 92 citations found. Area G's closed forms for Q₅₆, Q₅₇ agree with Table 4, which tests the definitions with γ and atomic units. Not re-derived by the reviewer. |
| C8 (hydrogenic constants) | **Sound.** | A₆₀, A₆₁, A₆₂, the constant −3.664 239 98 and V₆₁ = −2/15 reproduced (`rv1a_checks_output.txt`). C8's own caveat stands: every A₆₀ value traces to two papers. |
| S3, S3b, S4 (target transcriptions) | **Sound.** | Third mechanical reading: 321 of 321 values found in the LaTeX (`B_setup_H0/rv1b_transcription_presence_output.txt`); 87 values (Pachucki 2006 and one other source) not on the reviewer's disk, not checked. |
| S5, S6 (H-B data) | **Sound.** | Area C's independent parser reproduces R2's inputs and results. |
| S7, S8, S9 (integrals, solver, Rayleigh quotient) | **Sound.** | Area G's independent 2³S code: E = −2.175 229 377 91, Q₁, Q₃, Q₅₂ to 6–7 digits; the R1 margin is the identical exact rational with independent integrals. |
| A1 (anatomy) | **Sound, one conclusion to correct** | Arithmetic checked (0.477 MHz = 3.50 α⁷m). "Short-ranged" at line 76 does not follow (finding 1). |
| A3 (plan for H-B) | **Sound as a plan; weak as a test.** | The quadratic was chosen as "closest to YPP23's polynomial"; their figure shows degree 3 or 4. The family lacks x²L³ and half-integer powers (findings 4, 18). |
| R2, R2c | **Numbers right; conclusion not robust.** | Finding 4. R2c checks the arithmetic, not the analysis. |
| H0 (literature since 2024) | **Sound as a search record** (not re-run). | Its window is 2024–2026. It did not look at the older literature on retardation in two-electron atoms, where this review's lead points (task N5). |
| H1 | **Sound with caveats.** | The split by contribution is right; the ALT verdicts should be dropped (finding 4). |
| H2 runs 1–5 | **Numbers right; conclusions overclaimed.** | Finding 3. All leading-order inputs and 10 of 12 first-order inputs recomputed: −0.482 886 against −0.482 877(9). |
| H2 run 6 | **Sound with caveats.** | Finding 6. |
| H2 run 7 | **Sound with caveats.** | Finding 11. |
| H3 | **Sound with caveats.** | Findings 9, 16. The project's Q₆₃ is right for 2³S. |
| H4 | **Sound with caveats.** | Items (ii), (iii): findings 7 and 15. Item (iv), the gauge work, was read in summary only. |
| H5 (partial) | **Not yet usable.** | Finding 8, 17. No second-order sum has been computed by the project. |
| X1 | **Result right; scope overstated; assignment half done.** | Findings 2, 5, 7. |
| X1, claim P-012 | **Sound, and irrelevant in size.** | \|b₃\| = 1.024 298 confirmed; 0.50 kHz. |
| R1 (not in the task's list; checked because it rests on S7–S9) | **Sound.** | Margin 1.806 325 986 85 × 10⁻¹⁰ reproduced as the same exact rational. |
| Conclusions in JOURNAL.md | **Three need rewording.** | Lines 381, 394 (finding 3), 416 (finding 6). The journal is frozen, so by a new entry. |
| CLAIMS.md | **Statuses correct; several claims need their limits in the headline.** | P-006, P-013, P-021, P-025, P-034, P-035; evidence gaps of findings 12 and 20. |

## 4. The reviewer's lead, with its evidence and its limits

Full account: `F_overall/FINDINGS.md`. This section is a **model estimate**. It must not be
quoted as a result about helium.

### 4.1 The model

- A frozen 1s core of charge Z and an outer electron at distance r₂. The core electron emits
  and re-absorbs a transverse photon; the outer electron scatters it once (the e²A²/2m term).
  In the α expansion this is PYP20's seagull diagram plus the cross term of YPP18's current
  correction: 80/88 of the three-body logarithm.
- Kept exact in α·r₂: energy beyond the α⁶ term = (2Z/(3π²)) ⟨4πδ³(r₁) T(Z²αr₂)/r₂⟩ α⁷m, with
  T(s) built from the exact dipole response of the 1s electron and the exact retardation
  factors. The α⁷ truncation of T is a logarithm plus a constant.
- Assumptions: frozen core; one mechanism; the outer electron as a free static scatterer;
  dipole approximation for the core.

### 4.2 Checks that passed

| Check | Result |
|---|---|
| Three time orderings reduce to one kernel (SymPy) | exact |
| Order α⁶: reproduces α⁴⟨p²⟩/(4r₂²), the square of the Breit vector potential | −3π²/16, both ways |
| Order α⁷: logarithm and constant against PYP20 and X1, (16/9)[ln(2αr) + γ] − 272/135 + (8/45) ln 2 plus the Bethe-logarithm partner | agree to 1 × 10⁻¹⁷ |
| The same α⁷ constant by the area D reviewer's different formalism | exact agreement |
| 1s dipole response: closed form against a basis-set solve; sum rule; Bethe logarithm 2.984 128 556 | 1 × 10⁻²⁶ |
| Far zone: the α⁶ term is cancelled, leaving α³/(2πr₂³) | moments −3π²/16, −π/4, 0, 5π/8 |
| Wave-function input: Q₁, Q₃, Q₅₂ from the same radial weight | 16.592075, 4.648724, 8.125983 (Table 4: 16.592071, 4.648724, 8.125982) |
| The whole function T(s) by a second route: Euclidean propagator plus an explicit sum over the hydrogen spectrum (`thomson_crosscheck_euclid.py`) | nine values of s from 0.001 to 4 agree to 1.5 × 10⁻⁷ |
| The same at the five points of the queued blind check N3, s = 0.1 to 10, and the far-zone series at s = 10 to 160 (`thomson_n3_reference.py`) | the two routes agree to 4 × 10⁻⁷; the three far-zone terms are confirmed numerically |

The two routes for T(s) share the model, not a formula or a code path. No blind check has been
done.

### 4.3 What it gives for helium

| State | α⁷ term of the model | exact | remainder beyond α⁷ | anomaly |
|---|---|---|---|---|
| 2³S, real wave function | +0.353 | −3.073 | **−3.426 α⁷m = −0.466 MHz** | −3.505(384) α⁷m |
| 2³P, hydrogenic 2p (two choices of charge) | +0.33 to +0.50 | −2.55 to −2.88 | **−3.05 to −3.22 α⁷m = −0.42 to −0.44 MHz** | −3.65(13) (A1); about −3.25 with the 2025 remeasurement (H0) |
| 3³D₁, hydrogenic 3d | +1.08 | −0.74 | −1.82 | see below |

- If the 8/88 of the logarithm that the model leaves out behaves alike, multiply by 1.1:
  −3.77 (2³S), −3.4 to −3.5 (2³P).
- The remainder is not a small correction to the α⁷ term. At small distance it goes as the
  square root of α·r₂, a term of order mα^7.5 that no expansion in integer powers contains.
- `F_overall/thomson_real_wavefunction.py`, `thomson_remainder.py`.

### 4.4 The all-order data at 1/Z¹ (`thomson_group_N.py`)

The mechanism is a two-photon exchange, so it should appear in that group of the published
all-order data and nowhere else. At 1/Z¹ the model has no free number.

| Z | 10 | 14 | 20 | 28 | 40 |
|---|---|---|---|---|---|
| two-photon-exchange remainder, 2³S, logs removed | 0.260(36) | 0.230(10) | 0.199(3) | 0.1655(8) | 0.1259(2) |
| model remainder | −0.244 | −0.273 | −0.305 | −0.337 | −0.373 |
| data − 1.1 × model | 0.529 | 0.530 | 0.534 | 0.536 | 0.537 |

- For 2³S the difference is constant within the published errors: 0.5366(2), χ² = 4.0 for 11
  degrees of freedom, no slope and no leftover logarithm (−0.0010(6)). Without the model the
  data need a quadratic, and a fit with a free logarithm "finds" a spurious one of +0.055(1).
- Consequence: the α⁷ constant of this group is 0.50 to 0.54, not the 0.31 to 0.33 of
  polynomial extrapolation, and R2's D(2³S) = −0.25 becomes −0.06 to +0.01.
- For 2³P₀ and 2³P₂ the difference is **not** constant (0.90 → 0.54 and 0.74 → 0.54). Only the
  centroid's logarithm coefficient was available; J-dependent logarithms may be what is left.
  The test is open for the P states.
- Strength: one parameter-free curve removes the Z-dependence for one state out of three; a
  quadratic with three free numbers also fits those points. Evidence, not proof.

### 4.5 Against every fact of A1 section 2

| Fact | Model | |
|---|---|---|
| F1: 2³S theory too high by 0.477(52) MHz | level moves by −0.466 MHz (−0.51 with the factor 1.1) | fits |
| F2: 2³P too high by 0.497(17) MHz (0.442 after H0) | −0.42 to −0.44 MHz (−0.46 to −0.48) | fits |
| F3: the 2³S–2³P interval agrees to 0.020(54) MHz | interval moves by +0.03 to +0.05 MHz | fits |
| F4: the 3³D₁ level is right to −0.008(37) and −0.015(61) MHz | level moves by −0.10 MHz (−0.11) | **tension: 2.5σ and 1.4σ** (2.8σ and 1.6σ with the factor 1.1) |
| F5: Rydberg levels are right | the effect falls faster than 1/n³ | fits |
| F6: same offset in ³He and ⁴He | no dependence on the nuclear mass | fits |
| F7: 2¹S | theory there is good only to ±1.9 MHz | no test |
| F8: He-like ions deviate with one sign for the three states | section 4.4: 2³S explained; P states open | partly |
| F9: the hydrogenic (Z⁶) part is right | the effect is purely two-electron | fits |
| F10: "some unknown contribution shifting 2³S and 2³P by about the same value" | yes | fits |

On F4: published 3D theory has the α⁶ retardation term and no two-electron α⁷ term
(arXiv:2006.05115v1, lines 224–227). The published α⁷ three-body term, applied to 3³D₁ as it
stands, would move that level by +0.15 MHz, four standard deviations the other way. So the
α expansion of this effect fails at the 3D distance in any case; whether the exact effect is
−0.10 MHz or smaller depends on the diagrams the model leaves out, which matter more at 10 a.u.
than at 3 a.u.

## 5. What the hunt has missed

1. **Convergence of the α expansion for the two-electron retardation effect** (finding 1,
   section 4). The leading suspect in the reviewer's judgment.
2. **Whether the numerical E_L pairs with the exchange formula in its finite part.** E_L and
   E_exch each drop a logarithm of the photon cutoff. C1 checks that the coefficients cancel.
   Nobody outside the authors has checked that the two finite parts use the same cutoff.
   - Sizes and signs for the three-body term. YPP18 uses two conventions in one paper: line
     168 drops ln 2Λ for the Bethe logarithm, lines 200–203 drop ln Λ for its relativistic
     corrections. If E_L's numbers had dropped ln 2Λ where the exchange formula assumes ln Λ,
     the published levels would be too high by 2.01 α⁷m (2³S) and 1.88 (2³P): the anomaly's
     sign, and a little over half its size. A cutoff scaled with Z² in E_L, the kind of mismatch
     that PYP20's erratum repaired (A2 section 6), would be 4.01 and 3.75 α⁷m in the wrong
     direction.
   - Against it: the printed definitions pair correctly (check C5 and the area D reviewer's
     reading); the model's low-energy partner for 2³S, 9.67, is close to the published
     non-contact E_L, 9.85 (a plausibility check good to about 1 α⁷m only, because the rest of
     E_L's two-electron part is not known).
   - Only a recomputation of E_L settles it. E_L's two-electron part is the largest
     two-electron number in the theory and rests on one calculation.
3. **The 3³D₁ level as a quantitative test** of any long-range candidate (A1 uses it only as a
   label).
4. **The single-logarithm coefficient at order 1/Z.** After finding 3 it is tested only to
   ±0.14 where 0.013 matters.
5. **The second-order terms.** The radiative sum ⟨H_R′ G′ H_R⟩ (203.05 for 2³S, coefficient
   2.08 α⁷m per unit) and S_EX are PYP21's numbers. H5 has the code and no output yet.
6. **Completeness of the list of α⁷ contributions.** X1 and H4 check the entries of PYP20's
   Table I. An enumeration from the NRQED Hamiltonian is missing.
7. **The older literature on retardation in Rydberg helium** (Au, Feinberg and Sucher; Babb and
   Spruch; Drake), where the retarded two-electron interaction is used whole, not expanded.

## 6. Proposed next tasks, ranked by the chance of finding the 3.5 α⁷m

No task entry was changed; these are proposals for the owner. The labels are those of
`F_overall/FINDINGS.md` section 5, under which the owner queued N2, N3, N5, N1 and N2b in
`helium/TASKS.md` on 2026-12-14 (DEVIATIONS.md D-007). An earlier version of this list had the
labels N3 and N4 the other way round; the content and the ranking are unchanged.

1. **N1. The two-electron retardation energy without the α expansion.** In code: two-photon
   exchange between a bound core electron and an outer electron, with the exact
   nonrelativistic response of the core and the exact retardation phase; all time orderings;
   both couplings of the outer electron (seagull and p·A); the Coulomb–transverse exchange.
   Three limits to reproduce: the α⁶ term; the published α⁷ three-body term with −193/165; the
   known far zone (Kelsey and Spruch). Then evaluate with the project's 2³S, 2³P and 3³D wave
   functions (only ψ(0, r₂) is needed) and compare with the anomaly and with 3³D₁. Start from
   `reviews/RV1/F_overall/thomson_model.py` and `D_exch_derivation/rv1d_thomson_euclid.py`.
   Outside W3–W5, so it needs a deviation entry.
2. **N2. The α⁷ constant of the two-photon-exchange group at 1/Z¹ from the α expansion.**
   Cheap. Split the published 1/Z¹ coefficient into the three groups of the all-order data
   (E_exch whole, plus the cross terms of E_L between the two electrons, with hydrogenic
   functions). The model says 0.50 to 0.54 for 2³S; polynomial extrapolation of the data says
   0.31 to 0.33. A value near 0.3 refutes the model. A value near 0.5 leaves two readings: the
   model, or an error of −0.2 in that published constant. Its follow-up **N2b**, after N1:
   subtract N1's parameter-free 1/Z¹ remainder from the all-order data and redo R2's fits,
   for all three states.
3. **N4. W3 (our own relativistic Bethe logarithm), with the two-electron part reported
   separately, plus one limit test:** for a 1s core and a distant hydrogenic outer electron the
   finite two-electron part of E_L2 must equal (8Z/(9π)) Q₃ ln(Z²k₀/2), k₀ = 19.77 Ry. This is
   parameter-free and tests the cutoff pairing (section 5, item 2).
4. **N3. The model's kernel, blind.** A `checker` task that derives T(s) at five values and
   the 2s, 2p, 3d averages from the model statement only. Needed before anything is built on
   N1; it finds nothing by itself, but it can refute the model's arithmetic. Reference numbers
   at the points of the queued task are in `F_overall/thomson_n3_reference_output.txt`. One
   correction to the queued text: the α⁷ truncation Φ₇ agrees with T_ex at small s, not at
   large s.
5. **N5. Literature task** on retardation in two-electron atoms: is the near-zone expansion
   known to contain half-integer powers, and what does the retarded potential give for 3D
   states? Could shorten N1.
6. **N6. H5's second-order sums to 0.05 absolute**, with Q₅₇ taken from a converged method.
7. **N7. An enumeration, from the NRQED Hamiltonian, of every α⁷ term with one nuclear Coulomb
   vertex and two derivatives on it** (instead of a blind X1c: three computations of the
   coefficient already agree).
8. **N8. An independent derivation of the single-logarithm terms at order 1/Z** (finding 3).
9. Lower: more fit forms for R2 and H1 (no power); a Feynman-gauge redo of X1; the E_SE and
   E_VP counterparts of X1 (finding 5); Q₆₃.

Rewording that costs nothing (new entries, since the journal is frozen): findings 2, 3, 4, 6, 7,
9; the task notes of X1 and H2; A1 line 76.

## 7. Coverage

Covered: C0, C0c, C1, C4a, C8, S3, S3b, S4, S5, S6, S7, S8, S9, A1 (arithmetic and the
fingerprint), A3 (plan), R2, R2c, H0 (read, not re-run), H1, H2 runs 1–7, H3, H4 items
(ii)–(iii), H5's partial work, X1, CLAIMS.md, the conclusions in JOURNAL.md, and R1.

Not covered, or covered lightly:
- H4 item (iv), the gauge work: summary read only.
- H2: S_HR,₁ and Q₂₈,₁ for 2³S (S_HR,₁ is the largest single piece, −0.249 of c₁) and
  everything for 2³P were not recomputed; the Bethe-logarithm code was not re-run.
- X1: b₁ and b₂ separately (only the combination that enters Q₃); scheme 1 part by part.
- 2³P wave functions: no independent code (area G's is 2³S only). H3's 2³P numbers and Q₆₃(2³P)
  rest on the project's code and on Table 4.
- C4a and C8 were not re-derived, only spot-checked. C0's factor of 2 was not re-derived.
- 87 transcribed values whose sources were not on the reviewer's disk.
- A2 and A4 (planning documents) were read for context, not audited.
- The full test suite was not run by the area reviewers; the lead ran the tests listed in the
  journal entry.
- The reviewer's own model: no blind check; no real 2³P wave function; the Kelsey–Spruch
  coefficient was quoted from memory, not re-read.

## 8. How the area findings reached this file

- Areas A, B and F: written by the lead (`F_overall/FINDINGS.md`; scripts in `A_prereg_checks/`
  and `B_setup_H0/`).
- Area C: `C_allorder/FINDINGS.md`, from review run 1.
- Area G: the reviewer agent returned its findings as text; the lead saved them early in this
  run as `G_wavefunctions/FINDINGS.md` after comparing its decisive numbers with the output
  files.
- Areas D and E: the harness refused these reviewer agents' report files ("return findings as
  text"), and each then asked the lead to write the file for it. The lead's instructions are to
  decline such requests and tell the owner, so no file was written on their behalf. Their
  scripts and outputs are in `D_exch_derivation/` and `E_c1_coefficient/`; their findings are
  in this report in the lead's words, after the lead compared the decisive numbers with those
  output files. `D_exch_derivation/FINDINGS.md` is that reviewer's early draft and is superseded
  by this report. The reviewers' full texts are in this run's transcript. Whether to store them
  as files, as was done for C and G, is the owner's decision.
- No text in any paper or file asked the reviewer to act outside CLAUDE.md.
