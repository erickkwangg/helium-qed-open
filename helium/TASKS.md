# Helium task queue

Agents: follow [CLAUDE.md](../CLAUDE.md). Take an `in progress` task if there is one; otherwise the first `todo` task whose prerequisites are all `done`.

- **Tags:** `setup` tasks may run before the preregistration is posted. `checker` tasks must not read the lead task's notes or code. `needs-spark` tasks wait for the DGX Spark.
- **Status values:** `todo`, `in progress`, `done`, `blocked`.

## Setup phase (allowed before the preregistration is posted)

### Approach tasks (thinking about how to solve the problem)

These tasks produce written analysis in `helium/approaches/`, not new QED results. You may do arithmetic on published numbers (from `helium/targets/reference_values.yaml` and `helium/allorder-crosscheck/data/`) and small exploratory calculations, but do not compute any QED correction and compare it with a published value (that is milestone work, after registration). Label every judgment as a judgment and give its reasoning. Cite sources by table or equation.

### A1 — Anatomy of the gap `setup` `planning`
- Status: done
- Prerequisites: S2
- Notes: done 2026-12-12 (lead run, github-actions, Actions run 48938258825). `helium/approaches/A1_anatomy.md`, with the arithmetic in `helium/approaches/a1_gap_arithmetic.py` (output committed as `a1_gap_arithmetic_output.txt`; `tests/test_a1_gap_arithmetic.py`). Gap = +0.4772 MHz = 3.505(384) α⁷m = 480 α⁸m; 0.27% of E⁽⁷⁾(2³S), 7.7% of its ionization-energy part, 33% of E_exch, 3.0× the α⁸ estimate. 25 hypotheses in 7 groups, each with signatures and a verdict. Main findings: (1) the published data (PYP21 Table 7, B25, D26, CFA26) say both 2³S and 2³P are too high by 0.48–0.50 MHz, the 3³D₁ level is right to 8(37) kHz, and the ³He and ⁴He offsets agree to 5(10) kHz; (2) a fixed fraction of the ionization-energy part of any α⁷ term except E_exch, or the α⁸ estimate's own shape, moves 2³P the opposite way to 2³S (excluded by the 2³S–2³P agreement); (3) shortlist: E_exch or a missing nonradiative two-electron piece; the two-electron part of E_L + E_SE; a large α⁸ two-electron term; α⁶. Next calculation recommended: R2, with the threshold ΔG(Z → 0) ≈ −0.11 for 2³S, 2³P₀ and 2³P₂ written into A3 in advance. Caveat found: "2¹S agrees with theory" only to ±1.9 MHz (the singlet α⁷ term is an estimate, PPY17 Table 1), so it constrains nothing at 0.5 MHz. New numbers quoted from PYP21 Table 7, CFA26, B25, D26 are single readings, listed in section 8 of the document; a blind checker task for them is proposed.
- Do: write `helium/approaches/A1_anatomy.md`. Express the 0.477(52) MHz gap in the paper's own units (α⁷m, and as a fraction of each α⁷ term and of the α⁸ estimate). List every hypothesis that could produce it: an error in one specific α⁷ term (E_L, E_SE, E_VP, E_rad2, E_rad3, E_exch), a missing α⁷ term, an underestimated α⁸ term, experiment-side effects (Rydberg-series extrapolation, quantum-defect model, Stark shifts), constants, and new physics. For each, state what it would predict elsewhere: the 2³P and 2¹S ionization energies, the 2³S–2³P interval, the ³He–⁴He isotope shift, and the Z-dependence in helium-like ions (YPP23). Use the known facts: the offset is the same in ³He and ⁴He, the 2¹S level agrees with theory, the 2³S–2³P interval agrees, and the He-like-ion inconsistency has the same sign for 2³S, 2³P₀ and 2³P₂. End with a ranked shortlist and the single most informative next calculation.
- Done when: every hypothesis has a predicted signature and a verdict (favoured, possible, disfavoured) with reasons.

### A2 — Map of the α⁷ derivation's weak points `setup` `planning`
- Status: done
- Prerequisites: S2
- Notes: done 2026-12-12 (lead run, github-actions, Actions run 49030109280). `helium/approaches/A2_audit_map.md`: 52 steps in 8 tables, one per row of PYP21 Table 5 plus shared steps and assembly, each with where an error could hide, what already protects it, and a proposed check (C0–C9, ranked in section 7 with cost and phase). Arithmetic on published numbers in `a2_piece_sizes.py` (output committed; `tests/test_a2_piece_sizes.py`); `tests/test_a2_audit_map.py` checks the "Done when" mechanically. Main findings: (1) the authors' checks cover the 1/Z⁰ part, the logarithms and the λ cancellation; the 1/Z¹ part only through YPP23's comparison (which shows the small deviation); the 1/Z² and higher parts (−8.3 α⁷m for 2³S, 2.4 times the gap) by nothing. (2) E_exch is carried by two operators, Z Q₃ = Zδ³(r₁)/r₂ (−15.6 α⁷m) and Z Q₅₂ (+5.1); both come from one three-body term of PYP20's `eq:H7exch`, (88/45)Zδ³(r₁)/r(−193/165 + …), which maps exactly onto PYP21's coefficients (script) and was derived by one method only (PYP20 lines 199–203, 1675–1685, 1699–1713). An extra −1.18·Z Q₃/π would give the gap with the right S/P pattern. (3) Operators with the anomaly's S/P pattern are long-range or nucleus-weighted (δ³(r₁)/r₂, 1/r, 1/(r₁r₂)); the triplet-specific short-range ones (1/r³, 1/r⁴, pδ³(r)p) and the conditionally convergent p₁δ³(r₁)p₁ (P/S = 27) are not. (4) arXiv version diffs show what the errata changed: PYP20, the cutoff normalization m(Zα)²λ → mα²λ; YPP18, D₃ and E_L3 for 2³P only (−0.057 α⁷m, −7.8 kHz). (5) PYP21r drops pure electron–nucleus δ terms and restores them by hydrogenic matching; the boundary with the kept δ-times-potential terms is a two-electron weak point (row SE4). Open for humans: whether check C0 (re-assembling Table 5 from the printed formulas) and C1 (symbolic λ and 1/ε bookkeeping) may run as setup tasks. (6) A full second reading of PYP21r (helper agent) found two factor-of-2 questions: the spin-dependent second-order term lacks its 2 in `total2` (PYP21 has it, so most likely a typo), and the electron–electron vacuum polarization may be doubled by a (1↔2) term (52/63 against 26/63). Both are below 0.04 α⁷m, about 1% of the gap or less (rows SE15, VP3). Helper agents mapped PYP20 and gave a second reading of PYP21r; their computer-algebra checks are not in the repository and count as leads only (section 8).
- Do: read the derivations in PYP20, PYP21r, PYP21 and YPP18 (sources in `helium/targets/SOURCES.md`). Write `helium/approaches/A2_audit_map.md`: a step-by-step map of how E⁽⁷⁾ is assembled, marking each step where an error could hide unnoticed (cancellations of divergences between the low-, middle- and high-energy parts, consistency of the regularization across parts, second-order terms with singular operators, the exchange term, operator identities, numerical extrapolations). For each, propose an independent check that our project can run (a different gauge or regularization, a sum rule, a known limit such as He⁺ or large Z, a numerical cross-check), and estimate its cost.
- Done when: every step of E⁽⁷⁾ in PYP21 Table 5 has a row in the map, with a proposed check.

### A3 — H-B analysis plan, written before the analysis `setup` `planning`
- Status: done
- Prerequisites: S5
- Notes: done 2026-12-12 (lead runs, github-actions, Actions runs 49034631683, 49036681786 and 49038076206; the earlier A3 run 49033459005 failed and left nothing). `helium/approaches/A3_hb_analysis_plan.md`: exact input rows and how to parse them; constants (CODATA 2018 α and the E_h that YPP22a quotes); gates I1–I5 before anything is computed (S6 passed, a₇₂/c₁⁽⁷,²⁾/δ₁ and a₇₁/c₁⁽⁷,¹⁾ agree between the papers, gauge check at Z = 20, 50- vs 80-digit arithmetic); reconstruction R1–R4 (YPP22a `eq1`, `eq3`, `eq4`; YPP23 `eq:ma7nlog`); per-point uncertainties added linearly; 6 fit forms × 3 Z ranges; admissible set V = {A-F1, A-F2, A-G2, B-F1}, applied as a rule (U_min ≤ |D*|/2 for all three states, with its reasoning), and primary fit A-F2 (quadratic in Zα, all 12 points), chosen from a design calculation that uses only the Z grid and the published uncertainties (`a3_design.py`, output committed; `tests/test_a3_design.py` scrambles every all-order value and checks that the output does not change); u_model by PREREGISTRATION.md section 2; χ² defined and reported only; decision rule (agree ≤ U, disagree > 3U, in between); what each verdict allows, with the disclosure steps of POLICIES.md; gap-sized test against D* = −0.1095(120) (2³S) and −0.1141(39) (2³P₀, 2³P₂); joint mean; outcomes O1–O6 mapped to the H-B ranking and to where W4 and W5 start; secondary analyses X1–X7 (X7 refits YPP23's own Z = 2–12 values to check the target c₁⁽⁷,⁰⁾); what R2 must not do; a review record (section 11) of a cold reading by a fresh helper agent and how each point was settled. Cold reading: the first helper's reading was lost when run 49036681786 ended; a second fresh helper read the plan in run 49038076206, found no formula error and raised 15 points, all settled in the plan. Main changes: X1 recomputes V with its own rule (V(X1) = {A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1}); the primary stays A-F2 and the u_model spread runs over V ∪ {A-F1, A-F2} even if a corrected transcription changes V; u(D*) stays a quadrature combination, with its reason, and the linear alternative changes no conclusion; "in between" is final for H-B (an adaptation of the H1 rule); verdicts use full-precision numbers; O2 relabelled "not shown to be of the gap's size"; the O1 window closes at a mean u_model of 0.012; R2c may use the S6-checked CSV files but not a3_design.py; the Wichmann–Kroll term YPP22a omits stays neglected, with its effect on b₀ bounded by the script (at most 1.3 × 10⁻⁴ for a smooth term, 0.0036 in the worst case, which R2 reports next to U; both assume the term falls at least as fast as x² toward low Z, a stated judgment). The helper re-checked the edits: all 15 points settled; its three wording fixes were applied. The lead re-checked every equation against both LaTeX sources (arXiv lists only v1 of each) and added a test that every number in the plan's section 8 table equals the script output. Targets T = 2.778015 (2³S), 1.795124 (2³P₀), 1.457724 (2³P₂) (arithmetic on YPP23 numbers). Design finding, stated in advance and now computed by the script (`joint_design`): with linear error propagation the primary fit's uncertainty is at least 0.0376, 0.0531 and 0.0515 (mean 0.0474), so a gap-sized deviation (−0.113) cannot reach "disagree" (needs |D̄| > 0.142), O5 is impossible (needs Ū < 0.0464; the margin is only 0.001), and 0 and D* separate only if the mean u_model < 0.0056; R2 will likely end O4 or O6. With independent errors (X1) the test is about three times stronger. Claim P-003 (derived). Open for humans, before registration: (1) linear or quadrature errors for the ranking only (claims stay linear); (2) where R2 runs: the plan proposes a private place (DGX Spark or a private copy), because a "disagree" found in this public repository would be public before the disclosure steps; (3) add A3 to R2's prerequisites; (4) add a checker task R2c that re-runs the plan with its own code, without R2's code or notes; (5) carry the adapted "in between" rule (plan section 6.2: final for H-B, no refinement step) into the preregistration text.
- Do: write `helium/approaches/A3_hb_analysis_plan.md`: the exact procedure R2 will follow to rebuild G_2elQED⁽⁷⁺⁾(Z) from YPP22a Tables 1 to 3 and 5, subtract the known logarithms (YPP23 equation `eq:ma7nlog`), extrapolate to Z = 0 (fit forms, Z ranges, how the fit uncertainty is estimated) and compare with c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop). Fix the decision rule in advance. Do not run the analysis. Write it so it can be pasted into the preregistration as an appendix.
- Done when: a person could run R2 from this plan without making any choice that affects the result.

### A4 — Independent routes to α⁷ and α⁸ `setup` `planning`
- Status: todo
- Prerequisites: S2
- Do: write `helium/approaches/A4_routes.md`, comparing ways to check the theory independently: (i) re-deriving the NRQED α⁷ operators with automated algebra and a different regularization; (ii) all-order (in Zα) two-electron QED evaluated directly at Z = 2; (iii) extrapolating high-Z all-order results to Z = 2; (iv) a better α⁸ estimate, since it dominates the 52 kHz theory uncertainty; and any other route you find in the literature. For each: what it would establish, the main technical risk, the compute it needs (our budget: a DGX Spark, about $2,000 a month of cloud compute, and Claude agents), and the time to a first result. Recommend an order of work.
- Done when: the recommendation is justified against the alternatives.

### S1 — Pinned environment `setup`
- Status: done
- Prerequisites: none
- Notes: pinned with Python 3.12.16 (the version the GitHub Actions runs use). Checked on 2026-12-12: in a fresh virtual environment, `pip install -r requirements.lock && python -m pytest` passes (15 tests).
- Do: install the packages in `requirements.in`; write `requirements.lock` with exact versions; add `tests/test_smoke.py` that imports each package; add a short "How to set up" section to `README.md`.
- Done when: in a fresh virtual environment, `pip install -r requirements.lock && python -m pytest` passes.

### S2 — Source inventory `setup`
- Status: done
- Prerequisites: S1
- Notes: done 2026-12-12; see `helium/targets/SOURCES.md`. Gaps handed on: the all-order remainder G_2elQED⁽⁷⁺⁾ that H-B needs is not tabulated in any paper and must be rebuilt from YPP22a Tables 1 to 3 and 5 (R2); Drake 1988 is not on arXiv (use quoted values for now); P06's LaTeX source would not download, so S3 reads the PDF; two papers have errata to check in S3.
- Do: create `helium/targets/SOURCES.md`, listing every reference that supplies a number we will compare against or use as input, with links. For each, name the exact tables or equations that hold:
  - (a) the mα⁷ contributions for 2³S and 2³P, term by term (claim T-002);
  - (b) the lower-order contributions, mα⁴ to mα⁶ including the Bethe logarithm, for 2³S (claim T-003);
  - (c) the all-order and Zα-expansion results for helium-like ions that H-B will use.
- Done when: every needed value has a pinpointed source location.

### S3 — Transcribe comparison targets `setup`
- Status: done
- Prerequisites: S2
- Notes: done 2026-12-12. `helium/targets/reference_values.yaml` holds every (a) and (b) value except P06's (split off as S3b), each with its printed form, its uncertainty in the same units, the table, row and column, and how the authors obtained it. It was produced from the arXiv LaTeX sources by `helium/targets/lead/transcribe.py`. Claims T-001 to T-003 are "transcribed, unchecked" until S4.

### S3b — Transcribe the mα⁶ operator tables of Pachucki 2006 `setup`
- Status: done
- Prerequisites: S2
- Notes: done 2026-12-12 (lead run, github-actions). arXiv now serves the v3 LaTeX source (`h6hel.tex`, dated 14 Nov 2007), so P06 was read from LaTeX like the other papers, by `helium/targets/lead/transcribe.py` (new entries in TABLES and MANUAL). 83 P06 records added to `reference_values.yaml` (now 408), 2³S and 2³P only: Table I (`TBL1`) 30 operator expectation values for the 2³P centroid (Table I has no 2³S column); Table II (`TBL2`) 20 values of the ℰ⁽⁶⁾ contributions (for 2³P the paper prints one merged entry E_B + E_C + E_D = −0.168704(2), taken from J. Phys. B 35, 3087 (2002), recorded as such); Table III (`TBL3`) 24 MHz contributions, E_the and E_exp; and 9 numbers from the running text after Table III. The 325 earlier records are unchanged (checked by diff); a fix to `table_body` for nested braces in column specs only changes unused header text. Checks: `tests/test_p06_lead.py` (Table II subtotals and totals and Table III sums agree within last-digit rounding); `helium/targets/lead/check_p06_pdf.py` found all 83 printed values in the PDF text (`pdftotext`). Open point: the erratum paragraph's numbers do not add up under the naive reading (11.903751 − 15.838656 + 4 = 0.065095, printed 0.049702); the digits match the PDF, so this is about what the paragraph includes, for a human to judge. P06 is out of scope of the S4 comparison (`OUT_OF_SCOPE` in `compare_transcriptions.py`) and needs its own blind checker task. Not transcribed: the 2¹S and 2¹P columns and 2¹-state text values (outside the task).
- Do: P06 (Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122v3) is available only as a PDF. Read its tables of mα⁶ operator expectation values for 2³S and 2³P, and add them to `helium/targets/reference_values.yaml` in the same format, with printed table numbers.
- Done when: every P06 value for 2³S and 2³P is in the file with its location.
- Do: transcribe the S2 (a) and (b) values into `helium/targets/reference_values.yaml`. For each value record the number, unit, stated uncertainty and how the authors obtained it, and the source with its table or equation. Mark claims T-002 and T-003 in `CLAIMS.md` as "transcribed, unchecked".
- Done when: every S2 (a) and (b) value is in the file with its source location.

### S4 — Blind re-transcription of targets `setup` `checker`
- Status: done
- Prerequisites: S3
- Notes: done 2026-12-12 (checker run, github-actions). `helium/targets/check/transcribe_check.py` (own parser, written without opening the lead file or code) read whole tables from the arXiv LaTeX sources listed in SOURCES.md (a) and (b) into `helium/targets/reference_values_check.yaml` (750 values; JSON, which is valid YAML, because PyYAML is not installed). It was committed (1fd4a34) before the lead file was opened. `helium/targets/compare_transcriptions.py` then matched all 322 in-scope lead values cell by cell: 0 differences in value or uncertainty, first time. The only fixes were to the script's key matching (a `\cite` in a row label); no value needed re-reading. A deliberately altered value is caught (tested). Limits: (1) C25 (T-001, 3 values) is outside S2 (a)/(b) and was not checked; the checker saw those lead values, so a later blind task should do it. (2) 428 values were transcribed by the checker only, because the lead did not include them: K19 Tables 1 (other states, earlier refs) and 2 (mass dependence), PYP16 Tables 1 and 2 (Q operators), YPP22b Z = 3–12 rows, PPY17 states other than 2³S and 2³P. They are single transcriptions, not checked. K19 Table 2 and PYP16 Tables 1–2 are listed in SOURCES.md (b), so the lead file is missing them. (3) Errata: YPP18 v3 and PYP20 v2 were posted in February 2021, after their errata; the checker did not compare against the journal errata themselves. (4) PYP20 and PYP21r have no numerical tables to transcribe. (5) The checker had read the S3 journal entry (which quotes −1302.348) before starting, because CLAUDE.md asks every session to read the journal.
- Do: without opening `reference_values.yaml`, `helium/targets/lead/` or S3's notes, transcribe the same values from the sources into `helium/targets/reference_values_check.yaml`. Use `helium/targets/SOURCES.md` for the list of tables (from S2, not S3). Write `helium/targets/compare_transcriptions.py` to compare the two files exactly. Resolve every mismatch by re-reading the source, and record each resolution.
- Done when: the comparison script reports no differences, and `CLAIMS.md` records T-002 and T-003 as transcription-checked.

### S5 — H-B input data `setup`
- Status: done
- Prerequisites: S2
- Notes: done 2026-12-12: 692 values in 8 CSV files in `helium/allorder-crosscheck/data/` (see its README), produced from the arXiv LaTeX sources by `helium/allorder-crosscheck/lead/transcribe_hb.py`. YPP22a Table 5 and YPP23 Table 2 agree where they overlap (a₇₂ = c₁⁽⁷,²⁾ = 0.067 317 and a₇₁ = −0.4829 against c₁⁽⁷,¹⁾ = −0.482 89(4) for 2³S). Not transcribed: the secondary YS19 tables and Drake 1988, which is not on arXiv; its values quoted in YPP23 are in `YPP23_quoted_constants.csv`.
- Do: transcribe the S2 (c) values into CSV files in `helium/allorder-crosscheck/data/`, with sources. Data only: no fitting or analysis.
- Done when: every S2 (c) value is in a data file with its source location.

### S6 — Blind re-transcription of H-B data `setup` `checker`
- Status: todo
- Prerequisites: S5
- Do: as S4, for the S5 data files: without opening `helium/allorder-crosscheck/data/`, `helium/allorder-crosscheck/lead/` or S5's notes, re-transcribe the tables listed in `helium/targets/SOURCES.md` (c) into `helium/allorder-crosscheck/check/`, then compare with a script.
- Done when: the comparison script reports no differences.

### S7 — Exact two-electron integrals `setup`
- Status: done
- Prerequisites: S1
- Notes: done 2026-12-12 in `helium/wavefunctions/integrals.py`; derivation in its docstring (angular average from Sack, J. Math. Phys. 5, 245 (1964), then an exact recurrence for the ordered radial integrals). `tests/test_integrals.py`: closed forms, 2D quadrature agreeing to 10⁻²² at random rational exponents (including the singular -1 indices), a 3D quadrature that avoids the angular formula (agrees to 7×10⁻⁹, its own accuracy limit), and symmetry and scaling.
- Do: implement in `helium/wavefunctions/integrals.py` the Hylleraas-type integrals ∫ r₁^i r₂^j r₁₂^k e^(−α r₁ − β r₂) d³r₁ d³r₂, over the index ranges the Hamiltonian needs (including the 1/r₁, 1/r₂ and 1/r₁₂ terms), exact for rational α and β. Document the formula and its source.
- Done when: unit tests pass against at least three independent checks: known closed forms, high-precision numerical quadrature (mpmath) at random rational parameters, and symmetry relations.

### S8 — Variational solver and validation `setup`
- Status: done
- Prerequisites: S7
- Notes: done 2026-12-12 in `helium/wavefunctions/solver.py`, with `run_convergence.py` and `convergence.md`. Against Aznabaev, Bekbaev and Korobov, Phys. Rev. A 98, 012510 (2018): 1¹S agrees to 12 significant digits (double basis, N = 504, off by 1.7×10⁻¹² hartree) and 2³S to 11 (N = 969, off by 7.7×10⁻¹²). Deviation from the task text: the eigenproblem is solved in python-flint's arbitrary-precision arb arithmetic (512 bits) rather than mpmath, because it is about 100 times faster; both are extended precision. Tests check the kinetic energy against an independent Laplacian form, exactly.
- Do: build Hamiltonian and overlap matrices for singlet and triplet S states (infinite nuclear mass) in a Hylleraas-type basis, and solve the generalized eigenproblem in extended precision (mpmath).
- Done when: the code reproduces published nonrelativistic energies of helium's 1¹S and 2³S states to at least 10 significant digits, with a basis-size convergence table in `helium/wavefunctions/convergence.md` and the published values cited.

### S9 — Exact Rayleigh quotient `setup`
- Status: done
- Prerequisites: S8
- Notes: done 2026-12-12 in `helium/wavefunctions/rayleigh.py`: R(Z) = (t − Z v + w)/s with exact rationals t, v, w, s, so the bound holds for any rational Z with no rounding. Tests: textbook ζ² − 2Zζ + 5ζ/8 exactly; agreement with the 256-bit eigenvalue to better than 10⁻⁴⁰. Runtime on an Apple-silicon laptop, Python 3.12: N = 95 (Ω = 8): exact matrices 0.09 s, exact quotient 0.003 s; N = 125: 0.17 s and 0.008 s. The critical-charge bound itself (R1) was not computed.
- Do: given a basis and a rational coefficient vector, compute ⟨ψ|H|ψ⟩ / ⟨ψ|ψ⟩ exactly in rational arithmetic, with the nuclear charge Z as a rational parameter.
- Done when: tests show exact and floating-point results agree for small bases, and the runtime for a basis of about 100 functions is recorded. Do not compute the critical-charge bound itself; that is R1, after registration.

## After the preregistration is posted (not yet allowed)

### R1 — H-0 certified critical-charge bound
- Status: blocked (preregistration)
- Prerequisites: S9

### R2 — H-B all-order cross-check analysis
- Status: blocked (preregistration)
- Prerequisites: S4, S6

### R3 — W2 lower orders, the competence gate
- Status: blocked (preregistration; expert collaborator)
- Prerequisites: S4, S8
