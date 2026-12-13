# R2c report: blind re-run of the H-B analysis

**Exploratory.** Task R2c (checker), run on 2026-12-13 in GitHub Actions run 49091851818, before the preregistration was posted, under DEVIATIONS.md D-002. All numbers are estimates propagated linearly by the plan (PREREGISTRATION.md section 2). None is certified.

## Summary

- I re-ran the H-B analysis plan (`helium/approaches/A3_hb_analysis_plan.md`, commit 6c36296, unchanged since) with my own code. My only inputs were the plan, the two papers' arXiv LaTeX sources and the S6-checked CSV files. I committed and pushed the code and its output (860d766) before opening any of R2's files.
- My blind result is **outcome O3**: "a hint at the 1/Z¹ part, no claim". Each of the three states is "in between" and "gap-compatible", and so is the joint mean. The quadrature variant X1 also gives O3.
- **R2 is reproduced.** All 581 numbers in R2's `r2_results.json` agree with mine to 4.8 × 10⁻²⁵ (relative to max(1, |value|); R2 stores about 25 digits). All 97 classifications are identical: V, V(X1), the per-state verdicts and gap tests (primary and X1), the joint values and outcomes, and the X2, X7 and degrees-of-freedom entries. The gates, X4, X5, X6 and the Wichmann–Kroll check appear only in R2's text output. There, 73 more numbers and 9 more classifications agree at R2's printed rounding.
- **No difference was found, so none needed resolving.**

## 1. What I did

1. **Sources.** I downloaded the arXiv e-prints of YPP22a (arXiv:2206.14161v1) and YPP23 (arXiv:2211.17062v1) and checked the plan's formulas against them:
   - R1: YPP22a `eq1`, line 930. R2: `eq3`, line 942. R3: `eq4`, line 952, with `eq4b`, `eq6` and `eq7`.
   - R4: YPP23 `eq:ma7nlog`, line 548, with c₁⁽⁸,¹⁾ on line 559.
   - The target: c₁⁽⁷,⁰⁾(2loop) on line 537 and `eq:ma7nlogNRQED` on line 567.
   - The units of Tables 1 to 3 (captions on lines 304, 450 and 640).
   - The E_h caption (line 1466).
   - The Wichmann–Kroll bound (Sec. IV).
   
   All agree with the plan. The Z = 20 gauge rows of Tables 1 and 3 print the same values in both gauges, with different uncertainties in some columns. I checked this in the LaTeX source.
2. **Code** (`r2c_check.py`). It implements:
   - gates I1 to I5;
   - reconstruction R1 to R4;
   - the point uncertainties of plan section 4;
   - all 18 fits per state, each solved twice (normal equations, then QR, which must agree);
   - U_min, V and V(X1) by the plan's rule, and the design numbers of plan section 8;
   - u_data, u_coef, u_model, u_T and U;
   - the verdicts, gap tests, joint statement and outcome;
   - the Wichmann–Kroll check;
   - X1 to X7.
   
   It runs in mpmath at 50 digits and again at 80 digits. Gate I5: 1912 quantities agree to 1.5 × 10⁻⁴², with identical classifications.
3. **Blind commit.** I committed `r2c_check.py`, `r2c_output.txt` and `r2c_results.json`, and pushed them in 860d766.
4. **Comparison.** Only then did I open R2's results. `compare_with_r2.py` compares every entry of `r2_results.json`, and parses R2's text output for the entries it holds alone. Output: `compare_with_r2_output.txt`. I did not open `r2_analysis.py`.

## 2. Gates and design numbers (before any fit)

- **I1 to I5 all pass.**
  - I1: S6 compared all 692 rows with 0 differences, including YPP23's c₁ row and the 3 quoted constants.
  - I2: a₇₂ = c₁⁽⁷,²⁾ as printed; |−δ₁/π − c₁⁽⁷,²⁾| = 4.5 × 10⁻⁷ (2³S) and 5.3 × 10⁻⁸ (2³P).
  - I3: |a₇₁ − c₁⁽⁷,¹⁾| = 1, 7 and 8 × 10⁻⁵, within the limits 9, 10 and 10 × 10⁻⁵.
  - I4: the gauge differences at Z = 20 are 0 as printed.
- **V and V(X1)** come out as the plan states:
  - V = {A-F1, A-F2, A-G2, B-F1};
  - V(X1) = {A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1}.
- **The plan's section 8 table is reproduced** to its printed digits:
  - u_data(A-F2) = 0.0355, 0.0510, 0.0487;
  - u_coef = 0.0017, 0.0016, 0.0018;
  - U_min = 0.0376, 0.0531, 0.0515, with Ū_min = 0.0474;
  - quadrature u_data = 0.0112, 0.0164, 0.0155.
- **The plan's thresholds are reproduced:**
  - "disagree" needs |D̄| > 0.142;
  - the O1 window is [−0.167, −0.142) and closes at a mean u_model of 0.012;
  - O5 needs Ū < 0.0464, so it is impossible;
  - 0 and D* separate only if the mean u_model is below 0.0056;
  - X1: Ū_min = 0.0167, and the O1 window is [−0.136, −0.089];
  - with linear-sum u(D*), the room for u_model is 0.0050.
- **Wichmann–Kroll** (plan 2.1):
  - smooth term: at most 1.27 × 10⁻⁴ in b₀;
  - worst case: 0.0028, 0.0036 and 0.0027.
  
  These are the plan's numbers. (Limit: the plan prints them, so this part was not blind.)

## 3. The comparison the task asks for

Primary analysis (fit A-F2, linear rule). Units: mα²(Zα)⁵.

| State | Quantity | R2c (blind) | R2 | Same? |
|---|---|---|---|---|
| 2³S₁ | D | −0.250873 | −0.250873 | yes (8.8 × 10⁻²⁷) |
| | U | 0.235855 | 0.235855 | yes (1.9 × 10⁻²⁶) |
| | verdict | in between | in between | yes |
| | gap test | gap-compatible | gap-compatible | yes |
| 2³P₀ | D | −0.242095 | −0.242095 | yes (3.0 × 10⁻²⁶) |
| | U | 0.209849 | 0.209849 | yes (1.0 × 10⁻²⁶) |
| | verdict | in between | in between | yes |
| | gap test | gap-compatible | gap-compatible | yes |
| 2³P₂ | D | −0.230730 | −0.230730 | yes (1.9 × 10⁻²⁶) |
| | U | 0.218545 | 0.218545 | yes (2.4 × 10⁻²⁶) |
| | verdict | in between | in between | yes |
| | gap test | gap-compatible | gap-compatible | yes |
| Joint | D̄, Ū | −0.241233, 0.221416 | −0.241233, 0.221416 | yes |
| | D̄*, ū* | −0.112558, 0.006601 | −0.112558, 0.006601 | yes |
| | verdict, gap test | in between, gap-compatible | in between, gap-compatible | yes |
| | same sign | yes | yes | yes |
| | **outcome** | **O3** | **O3** | **yes** |

Also compared, all equal:

- the parts of U (u_data, u_coef, u_model, u_T) and b₀;
- X1's U, D, u_model, verdicts, gap tests, joint values and outcome (O3);
- T, u_T, D* and u(D*);
- the 12 reconstructed points per state (x, G_2ph, G_2elQED, G⁽⁷⁺⁾, G_nlog, uᵢ);
- the 18 fits per state (b₀, u_data, quadrature u_data, u_coef, χ², degrees of freedom);
- X2 and X7, and the Wichmann–Kroll worst case.

From R2's text output, all equal:

- the gate results;
- X4's 54 changes of b₀, its 3 changes of D, and the count of 14 changes above 10⁻⁶;
- X5's two answers;
- X6's 12 numbers;
- the Wichmann–Kroll numbers, and the finding that no classification changes.

## 4. What the numbers say (descriptive; from `r2c_notes.py`)

These points describe the result. None of them is a verdict under the plan, and none changes the outcome.

1. **The "in between" verdicts rest on u_model.** u_model is 84%, 75% and 76% of U (2³S₁, 2³P₀, 2³P₂). It is set by twice the change from the linear fit A-F1 to the quadratic A-F2. A-F1 fits poorly: χ² = 84, 25 and 31 for 10 degrees of freedom, against 2.7, 1.4 and 0.8 for 9 with A-F2. Without u_model, |D|/U_min would be 6.7, 4.6 and 4.5 (joint 5.1). Under the plan's rule, u_model is part of U, so the verdict is "in between" (|D|/U = 1.06, 1.15, 1.06). The joint verdict would turn to "disagree" only if Ū were below 0.080. The plan fixed this rule before the data were seen; these numbers only show how much it matters.
2. **The central value overshoots the gap-sized deviation.** D/D* is 2.3, 2.1 and 2.0 (joint 2.1). It is still "gap-compatible", because U + u(D*) (0.21 to 0.25) exceeds |D − D*| (0.12 to 0.14).
3. **X2 (free single logarithm), "inconsistent" for all three states.** The fitted b_L exceeds c₁⁽⁷,¹⁾ by 0.077, 0.063 and 0.064, against u_data(b_L) = 0.027, 0.041 and 0.038. Judgment: the X2 form has no x² term, and the plan notes that adding one would make u_data(b_L) 0.14 to 0.20. So this may reflect the form, not an error in c₁⁽⁷,¹⁾. It is exploratory only.
4. **X4: the plan expected every change of b₀ below 10⁻⁶; 14 of 54 exceed it.** The largest is 1.3 × 10⁻⁵ (2³P₀, C-F4), and the primary D changes by at most 5.5 × 10⁻⁷. 2³P₀ is the sensitive state. My reading (checker's arithmetic, not a plan item): its a₄₀ (−0.304) is about 7 times the others' (−0.043, −0.047), so its −a₄₀x⁻³ term responds more to α, and the higher-order fits amplify that.
5. **X5: YPP23's description holds** under this plan. The three D_s have the same sign, and 1 < |D_s|/U_s ≤ 3 for all three states.
6. **X6:** the Coulomb-gauge values at Z = 20 move b₀ by +4.7 × 10⁻⁵, −1.1 × 10⁻⁴ and −1.4 × 10⁻⁴.
7. **X7:** YPP23's own Table 2 values reproduce the printed c₁⁽⁷,⁰⁾ with K = 3 and K = 4 (overlap: yes), but not with K = 2 (χ² = 674, 83, 63). The spread of the three fits is 0.0054, 0.0147 and 0.0128, larger than u(c₁⁽⁷,⁰⁾) = 0.0004, 0.0004 and 0.0010.

## 5. Limits

1. **R2's outcome label was visible before the blind run.** My first command of the session listed the 20 most recent commits (`git log --oneline`). Among them were R2's commit subjects, which name "outcome O3". No R2 number was seen.
2. **The design numbers were known in advance.** The plan prints them, and so do A3's task notes and claim P-003, which CLAUDE.md requires every session to read. My code recomputes them independently, but the recomputation was not blind.
3. **R2's journal entry was skipped on purpose.** CLAUDE.md asks for the last few entries. I read the last four, which quote no R2 number. The fifth from the end, R2's own, quotes its headline numbers, so I skipped it. R2's task notes, claim P-006, `tests/test_r2_analysis.py`, `RESULT.md`, `r2_analysis.py`, `a3_design.py` and its output were not opened at any time. After the blind commit, I opened only `r2_results.json` and `r2_analysis_output.txt`, for the comparison.
4. **Shared inputs.** Both runs implement the same plan on the same S6-checked files, and both use mpmath. My checks against the LaTeX sources cover the plan's formulas. But neither run can catch a choice in the plan that is faithfully implemented and wrong, or a transcription error that S4 and S6 both missed.
5. **Two code paths.** Mine solves each fit two ways. R2's method is unknown to me, because I did not read its code. The agreement to 25 digits shows that both implement the same arithmetic.

## 6. For the humans

- **Claim P-006** (R2's result) meets the conditions for `reproduced` that CLAUDE.md sets: a checker task, independent code, without R2's notes or code. Following C0c's precedent, I did not open P-006 or change it. My result is recorded as claim P-015 (`derived`).
- **The outcome stays O3.** It is a hint, not a claim, and needs no disclosure (plan section 6.2). The plan's caveat stands: a "disagree" would need confirmation by an expert as well as by this checker.
- **Point 1 of section 4 matters for reading O3.** The verdict is "in between" because of the u_model rule. Whether the preregistration keeps "twice the change from F1 to F2" as the model uncertainty when F1 fits this badly is a question for the humans, before registration. Changing it now, for R2, would be a post-hoc choice (plan section 10).
