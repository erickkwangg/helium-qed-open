# H1: where in the 1/Z¹ part is R2's deviation? (exploratory)

> **Exploratory.** Run on 2026-12-13 under deviation D-003, on the owner's Mac (Claude Code subagent, claude-opus-5-5). R2's preregistered result (claim P-006) is unchanged. The plan, [PLAN.md](PLAN.md), was committed (a28b8e5) and pushed before any per-contribution fit was run. Every number is an estimate: the published numerical error estimates propagated as the plan states. Nothing is certified. Claim P-021, status `derived`.

## The answer in brief

- **The α-expansion side cannot be split by contribution at α⁷.** The papers print the 1/Z¹ α⁷ coefficient (the target T) only as a total. The single-log coefficient c₁⁽⁷'¹⁾ is also printed only as a total, except for its small vacuum-polarization part. So a per-contribution deviation D_c = (all-order value) − (α-expansion value) cannot be formed from published numbers.
- **Below α⁷ the split works, and each contribution agrees with its own α-expansion.** At α⁵ the split works for all three states. At α⁶ it works for 2³S, and for 2³P up to one convention, which the data decide. The self-energy, vacuum-polarization and two-photon data each agree with their own α⁵ and α⁶ coefficients under R2's rule. So no contribution's all-order data look broken where they can be checked.
- **The hint survives the known-coefficient constraints, by the rule fixed in advance, but it does not get stronger.** R2 had already fixed every published coefficient (the logarithms and c₁⁽⁸'¹⁾); no other one exists. With all of them fixed, D = −0.251, −0.242 and −0.231 (2³S₁, 2³P₀, 2³P₂), as in R2.
  - Under R2's rule the verdict is "in between" in every state.
  - Under the second rule, fixed in advance (ALT: the change at the next polynomial degree), it is "disagree" in every state.
  - Seen afterwards: ALT assumes that the degree sequence converges, and it does not. The step from degree 3 to 4 is as large as the step from 2 to 3. With degree 3 as the primary fit, ALT also gives "in between".
  - Releasing c₁⁽⁸'¹⁾ makes the fit too imprecise to say anything (D ≈ −0.10 ± 0.45).
- **The deviation cannot be located in one contribution.** At α⁷, which part of the extrapolation, radiative or two-photon, carries it depends on how the unpublished c₁⁽⁷'¹⁾ is split between them. A plausible split (|c₇₁,N| ≈ 0.1) moves the whole effect from one part to the other. A joint fit cannot pin that split down: its value depends on the fit form and differs between 2³S and 2³P.
- **For A1:** nothing here separates the radiative hypotheses T1/T2 from the nonradiative T6/M1. One weak indication, under ALT only: D is nearly the same in 2³S and 2³P (ratio 1.04 and 1.09). A local, hydrogen-like radiative term would give 2.46. But a bias common to all three extrapolations would also give a ratio near 1.
- **What would settle it:** the 1/Z¹ two-photon part of c₁⁽⁷'¹⁾ and of T. Both are leading-order hydrogenic matrix elements, which task H2 can compute. With them, per-contribution fits and a per-contribution D become possible.

## What was done

R2 compares one number: the all-order remainder G_nlog (screened self-energy + screened vacuum polarization + two-photon exchange, YPP22a Tables 1–3), extrapolated to Z = 0, against YPP23's α-expansion coefficient T. H1 does three things.

1. **Splits the α-expansion's coefficients by contribution, wherever a published formula assigns them** (PLAN.md section 2). It traces each formula to its LaTeX line; 30 lines are quote-checked by [h1_quotes.py](h1_quotes.py), output [h1_quotes_output.txt](h1_quotes_output.txt).
2. **Tests each contribution's all-order data against its own coefficients** at α⁵ (D5) and α⁶ (D6).
3. **Repeats the α⁷ comparison with every known coefficient fixed, then with constraints released,** adds a joint fit of the radiative and two-photon parts, and decomposes the extrapolated value and its model dependence into contributions.

Groups: SE (screened self-energy), VP (screened vacuum polarization), N (two-photon exchange), R = SE + VP (radiative), TOT. All arithmetic in mpmath at 50 digits, repeated at 80 (30 497 numbers agree to 5 × 10⁻⁴¹ relative).

### Which coefficients split, and from where

| Coefficient | SE | VP | 2ph | Status |
|---|---|---|---|---|
| a₅₁ (α⁵ log) | 4δ₁/(3π) | 0 | 0 | clean. YP10 `E5log` (lines 277–279); YPP19 A₄₁ (line 305). Reproduces Table 5 within rounding. |
| a₅₀ (α⁵) | (4/3π)[(5/6 − ℓ₀)δ₁ − ℓ₁δ₀] + fs₅ | −4δ₁/(15π) | rest (Araki–Sucher 1/r³ term) | clean, given two identifications (below). YP10 `E5nlog` (lines 283–287); YPP19 A₄₀ and the VP expansion (lines 306, 257); YP10 Bethe-log coefficients ℓ₀, ℓ₁ (lines 1259–1260). ℓ₀ equals the density-weighted hydrogenic Bethe logs of YPP19 to 4 × 10⁻⁹. fs₅ is the anomalous-moment fine-structure term (line 304), from the J-centroid. |
| a₆₀ (α⁶) | (139/32 − 2 ln 2)δ₁ | (5/48)δ₁ | rest | clean for 2³S. YP10 H_R1⁽⁶⁾ (line 444); YPP19 A₅₀ (line 310). For 2³P the J-dependent part fs₆ is not assigned by any source. Convention P-N puts it in the two-photon part, P-R in the self-energy. **The data reject P-R** (D6 "disagree" under both rules for 2³P₀ and 2³P₂). |
| c₁⁽⁷'²⁾ | all | 0 | 0 | clean. YPP22a `eq6` (line 971): induced by the self-energy A₆₂. |
| c₁⁽⁷'¹⁾ | rest − c₇₁,N | −2δ₁/(15π) | **c₇₁,N not published** | VP part from PYP21r `VP:total` (line 2289) with YPP23's ln(Zα) factorization (line 198). The SE/2ph split is printed nowhere. Convention K0: c₇₁,N = 0. |
| c₁⁽⁸'¹⁾ | all (convention) | (in SE) | 0 | YPP23 (lines 555, 559): one-loop SE + VP. The SE/VP split is not in the cited sources. |
| T = c₁⁽⁷'⁰⁾ − 2-loop | **not published** | **not published** | **not published** | YPP23 Table 2 prints only the total. |

Identifications that are physics judgments, not quotes:

- the Araki–Sucher term is the two-photon exchange;
- the anomalous-moment operator H_fs⁽⁵⁾ belongs to the screened self-energy;
- all of ℓ₁, the 1/Z part of the Bethe logarithm, belongs to the self-energy. The reviewer points out that the Bethe log's cross terms (one electron emits the radiative photon, the other absorbs it) may belong to two-photon exchange in the all-order language. No cited line decides this. The 2³S two-photon D5 test (+0.0001 ± 0.002) shows no sign of a problem.

## Results

### Per-contribution D and U below α⁷ (primary fits, range A)

D = (extrapolated value) − (α-expansion coefficient of that contribution). The table gives U under rule R2 and rule ALT; "a" = agree, "b" = in between, "d" = disagree. The full tables are in [h1_output.txt](h1_output.txt), section 3.

**D5 (α⁵, coefficient a₅₀; fit F2)**

| State | SE | VP | 2ph | R = SE + VP | Total |
|---|---|---|---|---|---|
| 2³S₁ | −0.0049 (0.016 a; 0.0032 b) | −0.0002 (0.003 a; 0.00003 d) | +0.0001 (0.002 a; 0.0002 a) | −0.0049 (0.019 a; 0.003 b) | −0.0049 (0.019 a; 0.003 b) |
| 2³P₀ | −0.0017 (0.003 a; 0.0013 b) | +0.0001 (0.003 a; 0.0002 a) | −0.0023 (0.021 a; 0.004 a) | −0.0015 (0.0013 b; 0.0010 b) | −0.0038 (0.018 a; 0.005 a) |
| 2³P₂ | −0.0025 (0.007 a; 0.0008 b) | −0.0001 (0.0008 a; 0.00005 b) | +0.0015 (0.003 a; 0.0002 d) | −0.0026 (0.008 a; 0.0008 d) | −0.0012 (0.007 a; 0.0008 b) |

**D6 (α⁶, coefficient a₆₀; fit F2 for VP and the total, H2 with a free x L term for SE, 2ph and R; convention P-N)**

| State | SE | VP | 2ph | R | Total |
|---|---|---|---|---|---|
| 2³S₁ | −0.007 (0.11 a; 0.014 a) | +0.0008 (0.0015 a; 0.0006 b) | −0.003 (0.033 a; 0.011 a) | −0.008 (0.11 a; 0.015 a) | +0.028 (0.24 a; 0.015 b) |
| 2³P₀ | −0.042 (0.059 a; 0.012 d) | +0.0008 (0.003 a; 0.0007 b) | +0.041 (0.13 a; 0.021 b) | −0.044 (0.051 a; 0.009 d) | +0.018 (0.23 a; 0.008 b) |
| 2³P₂ | −0.043 (0.030 b; 0.011 d) | +0.0002 (0.0003 a; 0.0003 a) | +0.035 (0.059 a; 0.021 b) | −0.044 (0.029 b; 0.010 d) | +0.018 (0.12 a; 0.010 b) |

How to read the two tables:

- **Under R2's rule every contribution agrees,** except 2³P₂ SE and R at α⁶ ("in between"). No group is "disagree" under both rules, so the plan's flag (section 6.2a) is raised nowhere under P-N.
- **The ALT "disagree" entries at α⁵ are fit-form artefacts.** The reviewer checked this: the D5 forms ignore known x²L² and x²L terms, and subtracting them moves D5 by about 0.01, while ALT's U is 10⁻⁴.
- **2³P at α⁶ shows a consistent pattern.** SE sits about 0.04 below its coefficient and the two-photon part about 0.04 above, in both J states; the two cancel in the total. The data seem to place the J-independent remainder of a₆₀ (−0.033) in the self-energy, not in the two-photon exchange as the split assumes. This is an open question about the split at α⁶. It does not touch the total.
- **The convention P-R fails clearly.** SE D6 is +0.34 (2³P₀) and −0.13 (2³P₂), "disagree" under both rules. The J-dependent α⁶ part sits in the two-photon data.

### α⁷: the total with every known coefficient fixed, and released

Primary fit A-F2. U is given under rule R2 and rule ALT. T is YPP23's α-expansion value.

| Variant | 2³S₁ D | 2³P₀ D | 2³P₂ D | U (R2) | U (ALT) | Joint verdict R2 / ALT |
|---|---|---|---|---|---|---|
| CR0: all known coefficients fixed (= R2) | −0.251 | −0.242 | −0.231 | 0.236, 0.210, 0.219 | 0.059, 0.066, 0.048 | in between / disagree |
| JF: joint fit, R and 2ph separate quadratics, shared log split | −0.251 | −0.241 | −0.228 | 0.235, 0.211, 0.220 | 0.059, 0.064, 0.047 | in between / disagree |
| CR1: c₁⁽⁸'¹⁾ released | −0.099 | −0.079 | −0.114 | 0.45, 0.65, 0.53 | 0.18, 0.19, 0.19 | agree / agree |
| CR2: c₁⁽⁷'¹⁾ released | −0.69 | −0.70 | −0.57 | 0.93, 1.36, 1.31 | 0.40, 0.45, 0.49 | agree / in between |

- **By the rule fixed in advance (PLAN.md 6.1), the hint survives.** All three D are negative under CR0 and under JF, and neither joint verdict is "agree" under either rule.
- **Seen afterwards: ALT's "disagree" is fragile.** The extrapolated value has not converged with polynomial degree. The steps are +0.099, +0.056, +0.071 for 2³S₁, and similar for 2³P₀ and 2³P₂ (output section 9). ALT with degree 3 as the primary gives |D|/U = 2.3, 2.0 and 2.2: "in between". So the hint is as R2 found it, a hint.
- **Releasing a coefficient costs too much precision.** The fitted extra α⁸ log in CR1 is −0.73 ± 1.4 (2³S, linear): consistent with zero, but unconstrained. The extra single log in CR2 is +0.07 ± 0.14, as in R2's X2.
- **Every variant is reported** in output section 4, on all three ranges. Degree 4 on range A gives D = −0.12, −0.11 and −0.13, but with u_data = 0.4 to 0.6.

### α⁷: which contribution carries the extrapolation's model dependence?

The total fit's b₀ and its changes with degree split exactly into a radiative part R and a two-photon part N, using the same fit weights (output section 6). Convention K0/P-N, range A:

| State | Step F2 − F1: R / N | Step F3 − F2: R / N | Change of N's step per unit c₇₁,N (F2−F1 / F3−F2) |
|---|---|---|---|
| 2³S₁ | +0.142 / −0.043 | +0.092 / −0.037 | −1.28 / −0.80 |
| 2³P₀ | −0.001 / +0.079 | −0.093 / +0.154 | −1.26 / −0.84 |
| 2³P₂ | +0.017 / +0.067 | −0.084 / +0.126 | −1.29 / −0.81 |

- **Under the primary convention,** the radiative part carries the step for 2³S and the two-photon part for 2³P.
- **The unknown split changes that.** Each 0.1 of c₇₁,N moves about 0.13 of the F2 − F1 step between the parts. The joint fit's own estimate of c₇₁,N is −0.10 ± 0.06 for 2³S, and +0.15 ± 0.05 and +0.14 ± 0.09 for 2³P₀ and 2³P₂ (A-F2, linear errors). It changes to −0.10, +0.02 and +0.03 with straight lines, so the data do not fix it. Such values reverse the attribution in every state.
- **So the location is undetermined.** The step sits in whichever part the unpublished log split assigns it to. Fits of each group with its own weights (output section 7) tell the same story. The radiative group alone is poorly described by quadratics for 2³P (χ² = 138 for 9 degrees of freedom, 2³P₀), a sign that the K0 log split is wrong for 2³P.

### The S/P pattern

- **Observed:** D(2³S₁)/D(2³P₀) = 1.04 and D(2³S₁)/D(2³P₂) = 1.09.
- **A deviation in a local, δ-function-scaled radiative coefficient** (the hydrogen-like part) would give 2.46.
- **Under ALT** the δ₁-scaled pattern misses by more than U (|D_P − 0.406 D_S| = 0.14 and 0.13, against U = 0.09 and 0.07). A state-independent pattern fits (0.009 and 0.020).
- **Under R2's rule** both patterns fit.
- **The caveat:** a common bias in the extrapolations would look state-independent too.

## What it implies for A1's hypotheses

- **T1/T2 (two-electron part of the radiative E_L + E_SE) against T6/M1 (nonradiative E_exch, or a missing nonradiative piece):** H1 cannot tell them apart. Neither side has a published per-contribution α⁷ target. The extrapolation's model dependence can be put in either part by an unpublished split of the single logarithm.
- **Weakly disfavoured (under ALT only):** an error in a δ-function-scaled ("hydrogenic") radiative coefficient, such as B₅₀, c₁⁽⁸'¹⁾ or the local A₆ᵢ parts. Its S/P pattern would be 2.46, not about 1. This was already A1's view of T3/T4.
- **Supported:** each contribution's all-order data agree with their own α⁵ and α⁶ coefficients. A gross error in one all-order table is therefore unlikely to be the cause.
- **For H2:** H1 points nowhere, so by H2's own rule it starts with the two-photon exchange and nonradiative part. The most useful first numbers are the 1/Z¹ two-photon parts of c₁⁽⁷'¹⁾ and of c₁⁽⁷'⁰⁾. Both come from leading-order (hydrogenic) expectation values of the E_exch operators. With c₇₁,N known, the per-contribution extrapolation becomes possible; with T_N known, a per-contribution D.

## Review (step 4 of the task)

A fresh helper agent read PLAN.md and recomputed the key numbers with its own code before opening the script:

- the split coefficients for all three states;
- G_2ph per point;
- the total b₀, D and U under both rules;
- D5 and D6 for several groups;
- the joint fit;
- the decomposition.

Everything matched to the printed digits, except where the script departed from the plan. What it found, and what was done:

| # | Finding | Action |
|---|---|---|
| 1 | D6 also subtracted the α⁸ log x²c₁⁽⁸'¹⁾L, which the plan does not list. That changed some D6 values and verdicts. | Fixed: D6 now follows the plan. The variant with the α⁸ log subtracted is kept and labelled "P-N+c81, addition beyond the plan". |
| 2 | ALT's "disagree" is fragile: the step from degree 3 to 4 is larger than from 2 to 3. With degree 3 as primary, ALT gives "in between". | Reported (output section 9, and the α⁷ section above), labelled as seen after the results. No verdict changed. |
| 3 | The joint fit's sign of β is opposite to the plan's. | The script prints c₇₁,N, and the output says it equals −β of the plan. |
| 4 | The joint fit was run only under convention P-N. | Added under P-R for 2³P (D = −0.263 and −0.222). P-R is rejected by the α⁶ test anyway. |
| 5 | The label of the fs₆ derivative was wrong. | Fixed. |
| 6 | The plan asks for the observed S/P ratio, not only difference tests. | Added (1.04, 1.09). |
| 7 | The D5 forms ignore known x²L terms, so ALT's tiny U at α⁵ is an artefact. | Stated above. |
| 8 | Most tests checked things that hold by construction. | Added a test that pins the D6 data to the plan's formula, and a test that the joint fit recovers known parameters from synthetic data. |
| 9 | All of ℓ₁ assigned to SE is unsupported by any cited line; the α⁶ data suggest the 2³P centroid remainder is radiative; c₁⁽⁸'¹⁾'s SE/VP split exists in the wider literature (not in the cited sources). | Recorded above as open points. They concern the split between contributions, not the total. |

The reviewer was briefed by the lead and read the plan, so this is a lead check, not a blind reproduction.

## Limits

- **Exploratory** (D-003). It ran after R2's results were known (PLAN.md says what was known).
- **New transcriptions were read once.** They are YP10's Bethe-log coefficients ℓ₀, ℓ₁ and YPP19's A₄₀ values; the script checks that each sits on its cited line and column. ℓ₁ is a fit whose uncertainty is not stated; it is taken at half a unit.
- **Uncertainty rules.** R2's rule as the task describes it: twice the step from degree 1 to 2, without R2's admissible-set spread, which is smaller here. ALT was fixed in advance, and its convergence premise fails (above).
- **No new physics was computed.** No α⁷ coefficient was calculated; H2 does that.
- **2³P input.** H0 (claim P-020) found that the 2³P offset is now about 0.44 MHz rather than 0.50. H1 uses no gap-sized target, so nothing here changes.
- **Possible second data set.** H0 notes a possible second set of screened self-energy values from another group. It was not used.

## Files

| File | What it is |
|---|---|
| [PLAN.md](PLAN.md) | The plan, fixed before any per-contribution fit (commit a28b8e5; SHA-256 tested) |
| [h1_analysis.py](h1_analysis.py) | The analysis. `python helium/allorder-crosscheck/h1/h1_analysis.py` from the repository root (about 10 s). It reuses R2's reader and fitting code. |
| [h1_output.txt](h1_output.txt), [h1_results.json](h1_results.json) | Its output, committed. Every variant, and the numbers to 25 digits. |
| [h1_sources.csv](h1_sources.csv), [h1_inputs.csv](h1_inputs.csv) | Cited source lines with their quotes and file SHA-256; the new transcriptions |
| [h1_quotes.py](h1_quotes.py), [h1_quotes_output.txt](h1_quotes_output.txt) | The mechanical quote check: 30 lines, 0 problems. The arXiv sources are not in the repository: YP10 1001.0406v2 (e-print SHA-256 49b846ec…), YPP19 1809.00462v3 (7622b99a…), plus the YPP22a, YPP23 and PYP21r files used before. |
| [../../../tests/test_h1_analysis.py](../../../tests/test_h1_analysis.py) | 13 tests, including: the output regenerates exactly; the plan is unchanged; the split sums to the published totals; the α⁷ total equals R2's; the decomposition is additive; the joint fit is independent of the log convention and recovers synthetic parameters; the D6 data follow the plan; both rules by hand. |
