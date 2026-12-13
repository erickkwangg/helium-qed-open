# R2: H-B all-order cross-check, result (exploratory)

> **Exploratory.** Run on 2026-12-13, before the preregistration was posted, under deviation D-001 ([DEVIATIONS.md](../../DEVIATIONS.md)). It follows the analysis plan [A3_hb_analysis_plan.md](../approaches/A3_hb_analysis_plan.md) exactly as committed in 6c36296 (2026-12-12 23:31 UTC, before any data were fitted). The plan file and its design script are unchanged since then; `tests/test_r2_analysis.py` checks their SHA-256. Claim P-006, status `derived`. The blind checker task R2c (proposed below) has not reproduced it yet. Every number here is an estimate: the published numerical error estimates, propagated linearly as PREREGISTRATION.md section 2 prescribes. Nothing here is certified.

## Summary

- **Outcome O3: "a hint at the 1/Z¹ part, no claim"** (plan section 6.5).
- **The data fall below the target in all three states.** Extrapolated to Z = 0, the published all-order data lie below the α-expansion value. D = −0.251 (2³S₁), −0.242 (2³P₀) and −0.231 (2³P₂), in units of mα²(Zα)⁵.
- **Every verdict is "in between", and every gap test is "gap-compatible".** The total uncertainties are U = 0.236, 0.210 and 0.219. Each |D| is just above its U (ratios 1.06, 1.15 and 1.06), so each verdict is "in between", which claims nothing. Each D also lies within U + u(D*) of the gap-sized value D* ≈ −0.11.
- **Joint statement:** D̄ = −0.241, Ū = 0.221. Verdict "in between", gap test "gap-compatible", outcome O3.
- **The extrapolation, not the data, sets the uncertainty.** 75 to 84% of each U is the model term u_model: twice the difference between the quadratic and the linear extrapolation. The design calculation said in advance that the test separates "no deviation" from a gap-sized one only if the mean u_model is below 0.0056 (plan section 8, point 3). It is 0.174.
- **The margin to O6 is thin.** The verdicts would become "agree" if each U were larger by 0.012 to 0.032 (6 to 15%). The outcome would then be O6, "the test cannot tell".
- **This matches YPP23's own description** (secondary analysis X5): the same sign in all three states, and |D|/U between 1 and 3.
- **For the work order,** O3 puts the 1/Z¹ part of the one-loop α⁷ terms first. W4 and W5 each start with their 1/Z¹ coefficient. Because O3 claims nothing, this is a choice of work order, not evidence of an error.

## What was compared (plan section 1)

- **The all-order side.** YPP22a computed the one-loop two-electron QED correction to all orders in Zα for Z = 10 to 40. R2 removes the known terms of its Zα expansion and the known logarithms (YPP23), leaving the remainder G_nlog(Z). If both published calculations are right, G_nlog tends, as Z → 0, to T.
- **The α-expansion side.** T = c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop) is the 1/Z¹ coefficient of the non-logarithmic α⁷ correction from the α expansion (YPP23 Table 2), minus its two-loop part.
- **The estimand.** D = Ĝ_nlog(0) − T, where Ĝ_nlog(0) is the extrapolated value.
- **What D can and cannot say.** A nonzero D means that one of the two published calculations is off in this part. R2 cannot say which one.
- **What the test covers.** Only the 1/Z¹ part of the one-loop α⁷ terms (E_L, E_SE, E_VP and E_exch). It says nothing about the 1/Z² and higher parts, which hold −8.3 α⁷m of the 2³S value, and nothing about α⁸.

Sources: YPP22a = Yerokhin, Patkóš & Pachucki, Phys. Rev. A 106, 022815 (2022), arXiv:2206.14161v1, Tables 1–5. YPP23 = the same authors, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1, Table 2 and the constants quoted in its text. Both were transcribed in S5 and checked blind in S6 (claim T-006).

## Gates (plan section 2.4): all pass

| Gate | Check | Result |
|---|---|---|
| I1 | S6 comparison passed | Re-run: 692 values, 0 differences, and every lead value was compared, including YPP23's c₁ row and the 3 quoted constants |
| I2 | Double logarithm agrees between the papers | a₇₂ = c₁⁽⁷,²⁾ as printed for each state; \|−δ₁/π − c₁⁽⁷,²⁾\| ≤ 4.5 × 10⁻⁷ (limit 10⁻⁶) |
| I3 | Single logarithm agrees between the papers | \|a₇₁ − c₁⁽⁷,¹⁾\| = 1, 7 and 8 × 10⁻⁵, against limits of 9, 10 and 10 × 10⁻⁵ |
| I4 | Gauge check at Z = 20 | The Feynman- and Coulomb-gauge values are identical |
| I5 | 50 against 80 digits | 1838 numbers agree to 2.6 × 10⁻⁴² (relative, at worst); the classifications are identical |

Before fitting, R2 re-ran [a3_design.py](../approaches/a3_design.py) on the S6-checked files, as plan section 5.3 asks.

- **Design output.** It reproduces its committed output exactly.
- **Weights.** The analysis script's own weights give the same u_data, u_coef and U_min for all 54 fit variants (difference 0 at 50 digits).
- **Admissible set.** The rule gives V = {A-F1, A-F2, A-G2, B-F1}, as the plan states.

## Primary result: fit A-F2 (plan sections 5.4, 6.2 and 6.3)

Units: mα²(Zα)⁵. A-F2 is the quadratic in x = Zα over all 12 points (Z = 10 to 40).

| State | Ĝ_nlog(0) | T | D | u_data | u_coef | u_model | u_T | U | \|D\|/U | Verdict | D* ± u(D*) | Gap test |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 2³S₁ | 2.5271 | 2.7780 | −0.251 | 0.036 | 0.0017 | 0.198 | 0.0004 | 0.236 | 1.06 | in between | −0.110 ± 0.012 | gap-compatible |
| 2³P₀ | 1.5530 | 1.7951 | −0.242 | 0.051 | 0.0016 | 0.157 | 0.0004 | 0.210 | 1.15 | in between | −0.114 ± 0.004 | gap-compatible |
| 2³P₂ | 1.2270 | 1.4577 | −0.231 | 0.049 | 0.0018 | 0.167 | 0.0010 | 0.219 | 1.06 | in between | −0.114 ± 0.004 | gap-compatible |
| Joint (means) | | | −0.241 | | | | | 0.221 | 1.09 | in between | −0.113 ± 0.007 | gap-compatible |

- **u_model.** In every state it comes from the first term of its rule, 2 |b₀(A-F2) − b₀(A-F1)|. The spread over V′ = {A-F1, A-F2, A-G2, B-F1} is half as large (0.099, 0.078 and 0.084).
- **Same sign.** All three D are negative.
- **Outcome: O3** (joint verdict "in between", joint gap test "gap-compatible").

Full tables are in [analysis/r2_analysis_output.txt](analysis/r2_analysis_output.txt): G_2ph, G_2elQED, G⁽⁷⁺⁾, G_nlog and uᵢ at every Z, and all 18 fit variants per state (X3). Numbers to 25 digits are in [analysis/r2_results.json](analysis/r2_results.json). [analysis/r2_gnlog.svg](analysis/r2_gnlog.svg) is a figure for reading only.

## How firm the outcome is (descriptive; changes nothing)

- **Margins.** A state's verdict would become "agree" if its U were larger by 0.015 (2³S₁), 0.032 (2³P₀) or 0.012 (2³P₂), that is by 6%, 15% or 6%. The joint verdict would become "agree" if Ū were larger by 0.020 (9%). The outcome would then be O6 ("the test cannot tell", default ranking b, a, c).
- **The two hypotheses are not separated.** |D̄ − D̄*| = 0.129, against Ū + ū* = 0.228. D̄ is also only 1.09 Ū from 0.
- **Wichmann–Kroll worst case** (plan section 2.1). Adding 0.0028, 0.0036 and 0.0027 to the three U changes no classification.
- **Independent errors (secondary analysis X1).** U = 0.212, 0.175 and 0.185. u_model still dominates. Every verdict and gap test is unchanged, and the outcome is O3.
- **Constants and gauge.** With CODATA 2022 α (X4), D changes by less than 6 × 10⁻⁷. With the Coulomb gauge at Z = 20 (X6), D changes by less than 1.5 × 10⁻⁴.
- **The central value taken at face value.** The "in between" verdict does not allow this reading; it is arithmetic, not a claim. D/D* = 2.3, 2.1 and 2.0. If all of D sat in the α-expansion coefficient, it would move the helium 2³S₁ level by 32 × 0.251 α⁷m = 8.0 α⁷m ≈ 1.09 MHz. That is about twice the 0.477 MHz anomaly, in its direction. The 1U interval of D contains both 0 and D*.
- **Dependence on the fit form (X3).** On range A, b₀ rises toward T as the polynomial degree grows. For 2³S₁, D = −0.35, −0.25, −0.20 and −0.12 for degrees 1 to 4; 2³P₀ and 2³P₂ behave the same way. The degree-3 and degree-4 fits have u_data from 0.12 to 0.58 and are consistent with D = 0. The plan excluded them from V before any data were fitted, because they cannot separate 0 from D*. Every admissible variant gives D between −0.23 and −0.35. 52 of the 54 variants give D < 0. The two exceptions, C-F4 for 2³S₁ and C-F3 for 2³P₂, have u_data of 11 and 2.4.

## Secondary analyses (plan section 7; exploratory, never change the outcome)

| ID | Result |
|---|---|
| X1 | Independent point errors (quadrature u_data); V(X1) = {A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1} as planned. U = 0.212, 0.175, 0.185; every verdict "in between", every gap test "gap-compatible"; joint D̄ = −0.241, Ū = 0.191; outcome O3. |
| X2 | Free single logarithm, b_L L + b₀ + b₁x on range A. b_L − c₁⁽⁷,¹⁾ = +0.077, +0.063 and +0.064, against u_data(b_L) = 0.027, 0.041 and 0.038 (linear): "inconsistent" by the plan's rule in all three states. |
| X3 | All 18 variants per state: output file. Summary in the section above. |
| X4 | CODATA 2022 α. D of the primary fit changes by at most 5.5 × 10⁻⁷, below the 10⁻⁶ the plan expected. Over all 54 variants b₀ changes by up to 1.3 × 10⁻⁵ (C-F4 for 2³P₀), so the expectation holds for the primary fit but not for every variant. V and the outcome are unchanged. |
| X5 | Do the three D have the same sign? Yes. Is 1 < \|D\|/U ≤ 3 in all three states? Yes (1.06, 1.15, 1.06). Both agree with YPP23's words ("same sign", "only slightly larger than the estimated uncertainties of the fit"). |
| X6 | Coulomb gauge at Z = 20: b₀ changes by +4.7 × 10⁻⁵, −1.1 × 10⁻⁴ and −1.4 × 10⁻⁴. |
| X7 | Fits in 1/Z to YPP23's own Z = 2–12 values. With K = 3 and 4 terms they reproduce the printed c₁⁽⁷,⁰⁾; K = 2 fits badly (χ² from 63 to 674). Spread over K = 2 to 4: 0.005, 0.015 and 0.013. Between K = 3 and 4 alone: 0.0012, 0.0057 and 0.0056. Both are larger than the printed uncertainties (0.0004, 0.0004 and 0.0010) but at least 14 times smaller than U, so the target's uncertainty does not matter here. As the plan expected, X7 most likely repeats YPP23's extrapolation rather than checking it. |

**How to read X2 (judgment).** X2's form has no x² term. The planned form, a fixed logarithm plus a quadratic (A-F2), also describes the data: χ² = 2.7, 1.4 and 0.8 for 9 degrees of freedom, against 0.09, 0.07 and 0.07 for X2's form. The uᵢ are linear sums of error estimates, so χ² far below the degrees of freedom is expected. So the data alone cannot tell a shifted single-log coefficient from curvature in the remainder. The design had already shown that adding x² to X2 makes b_L too uncertain to test (u_data(b_L) = 0.14 to 0.20). X2's χ² is reported beyond the plan, as a description.

## What this means for the work order (plan section 6.5)

- **O3's ranking** is (a) the 1/Z¹ part of the one-loop α⁷ terms, then (b) the 1/Z² and higher parts of E⁽⁷⁾, then (c) α⁸ and terms missing from E⁽⁷⁾.
- **Consequence:** W4 and W5 each start with their 1/Z¹ coefficient.
- **Change from the default.** The default ranking was b, a, c, so (a) moves up one place.
- **W4 still comes before W5** (plan judgment: no outcome changes that).
- **Task X1 fits this order.** It derives E_exch's three-body term, whose 1/Z¹ part this test covers.
- **Not evidence of an error.** O3 claims nothing, so this is a choice of work order only.

## Checks of this run (lead checks, not the blind check R2c)

- **Equations against the sources.** The lead re-read the plan's equations in the arXiv v1 LaTeX sources: YPP22a `eq1`, `eq3`, `eq4` and `eq4b`, and the Table 3 caption (energies in eV); YPP23 `eq:ma7nlog`, the c₁⁽⁸,¹⁾ formula, `eq:ma7nlogNRQED` and the c₁⁽⁷,⁰⁾(2loop) formula. R1 to R4 and T match them.
- **Helper review.** A fresh helper agent first recomputed everything from the plan and the CSV files with its own code (mpmath at 50 and 80 digits, and numpy for the fits), before it opened the analysis script. It recorded its numbers, then checked the script line by line against the plan.
  - Its numbers agree with all 578 values in `r2_results.json` to 1.4 × 10⁻⁴³.
  - It gets the same V and V(X1), the same verdicts and gap tests, and the same outcome, O3.
  - It found no departure that changes any number or classification.
  - It was briefed by the lead and saw the lead's code afterwards, so its review is a lead check, not the blind reproduction R2c.
- **Changed after the review.** No number changed, and `r2_results.json` is byte-identical.
  - The re-run of a3_design.py now happens before any fit, as plan section 5.3 says. V never depended on the order, because it uses no data values.
  - Every quantity is now computed at 50 digits. The X4 and X6 differences and the X5 ratios had been formed at mpmath's default 15 digits.
  - X4 now states that 14 of its 54 b₀ changes exceed the 10⁻⁶ the plan expected.
  - X4 and X6 are repeated at 80 digits; they agree to 6 × 10⁻⁴⁴.
  - The figure now uses Z on its horizontal axis, as section 9 says.
- **Kept, with the reason.**
  - The Wichmann–Kroll increments and D* come from their formulas, not the plan's rounded values. The helper checked that the rounded values change no classification.
  - The code is in `analysis/`, as the task asks; plan section 9 names `allorder-crosscheck/r2_analysis.py`.
  - X4 changes only α; E_h stays the value YPP22a quotes.
  - X7's overlap test uses closed intervals. No value lies on a boundary.
  - Additions beyond the plan are labelled: X2's χ², the u_coef and "in V" columns of X3, and X4's outcome check.

## Limits

- **Exploratory.** It ran before registration (D-001). A blind checker must reproduce it before it counts for more (R2c, below).
- **No refinement.** "In between" is final for H-B (plan section 6.2). Refining on the same published data would be a choice made after seeing them.
- **Which side is wrong.** R2 cannot tell whether the all-order data or the α-expansion coefficient is off.
- **Coverage.** Only the 1/Z¹ part of the one-loop α⁷ terms.
- **Source versions.** Both papers were read in their arXiv v1, the only version on arXiv. The journal versions were not compared.
- **Uncertainty rule.** It is linear throughout, as preregistered. The plan's proposal to allow quadrature for the ranking only is still open for the humans. Secondary analysis X1 shows that the choice changes nothing here.
- **Disclosure.** No verdict, per state or joint, is "disagree". Under the plan's own proposal (section 6.2) the result can therefore be published as soon as a human has read it, and no disclosure step is needed. The repository is private at present (README.md).

## Files

| File | What it is |
|---|---|
| [analysis/r2_analysis.py](analysis/r2_analysis.py) | The analysis, sections 2 to 7 of the plan. `python helium/allorder-crosscheck/analysis/r2_analysis.py` from the repository root, about 2 s. |
| [analysis/r2_analysis_output.txt](analysis/r2_analysis_output.txt) | Its output, committed |
| [analysis/r2_results.json](analysis/r2_results.json) | The main numbers to 25 digits |
| [analysis/r2_gnlog.svg](analysis/r2_gnlog.svg) | G_nlog against Zα, with the A-F2 fit, b₀ ± U and T (for reading only) |
| [../../tests/test_r2_analysis.py](../../tests/test_r2_analysis.py) | Checks: the output regenerates exactly; the plan and design script are the 6c36296 versions; the gates pass; V follows the rule; all nine verdict and gap-test combinations map to the right outcome; one point recomputed by hand; every classification follows from the numbers |

## Proposed checker task R2c (for the humans to add)

> **R2c — Blind re-run of the H-B analysis** `waived` `checker`. Prerequisites: R2. Do: run `helium/approaches/A3_hb_analysis_plan.md` (as committed in 6c36296) with your own code, from the plan, the two papers (arXiv:2206.14161v1, arXiv:2211.17062v1) and the S6-checked CSV files in `helium/allorder-crosscheck/data/` only. Do not open `helium/allorder-crosscheck/analysis/`, `RESULT.md`, `helium/approaches/a3_design.py`, R2's task notes or claim P-006. CLAUDE.md asks every session to read the last journal entries, and R2's entry quotes the headline numbers: record that as a limit, as S4 and S6 did. Recompute V and the design numbers yourself. Put the code and output in `helium/allorder-crosscheck/check-r2/`, commit them, then compare with `r2_results.json` with a script. Done when: every per-state D, U, verdict and gap test, the joint values and the outcome are compared, with each difference resolved.

The plan names R2c (sections 6.2 and 9). The tag `waived` would need the owner's decision, because D-001 names only R2 and X1.
