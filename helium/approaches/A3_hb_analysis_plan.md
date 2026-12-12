# A3 — H-B analysis plan, fixed before the analysis

**What this is.** The exact procedure that task R2 will follow for the all-order cross-check H-B (PREREGISTRATION.md section 3, question H2). It was written in task A3 on 2026-12-12, before anyone in this project computed any of the quantities it describes. It is meant to be pasted into the preregistration as an appendix. Nothing here is a result.

Only two kinds of numbers were computed while writing it:

- arithmetic on published coefficients: the comparison targets (section 6.1) and the gap-equivalent values (section 6.3);
- a design calculation that uses only the Z grid and the published *uncertainties* of the all-order tables, never their values ([a3_design.py](a3_design.py), output [a3_design_output.txt](a3_design_output.txt)). A least-squares intercept is linear in the data, b₀ = Σᵢ cᵢ yᵢ, and the weights cᵢ depend only on the Z grid and the uncertainties. So the precision of every fit can be known before the fit is run. `tests/test_a3_design.py` replaces every all-order value with random digits and checks that the design output does not change.

**What the author knew when writing it.** A plan should say this.

- YPP23 (arXiv:2211.17062v1, text after `eq:ma7nlogNRQED`) reports that its own polynomial extrapolation differs from the α-expansion at Z = 0 by "only slightly" more than the fit uncertainty, with the same sign and similar size for 2³S, 2³P₀ and 2³P₂. Its Figure 1 was not opened.
- A1 worked out the value a 1/Z¹ error would need to carry the whole gap: ΔG ≈ −0.11 (A1 section 7 of its script output).
- While checking the CSV format, the first rows of each file were printed, which shows a few Z = 10 values. While reading YPP22a, the author made one rough mental estimate of the two-photon part at Z = 10 for 2³S, to see how large the cancellation in equation R1 is. No G_2elQED, G⁽⁷⁺⁾ or G_nlog value was computed, and no fit was run.
- A second session (Actions run 49036681786) continued the plan. From Tables 1 to 3 it printed only the `row`, `variant`, `column` and `uncertainty` fields, to word X6. It printed YPP23 Table 2's c₀, c₁ and c₂ rows and its Z = 2 and Z = 12 values of E⁽⁷,⁰⁾/Z⁶, to word X7; these are published α-expansion numbers, not all-order data. A helper agent started a cold reading under the same restrictions, but that session ended before it reported.
- A third session (Actions run 49038076206) finished the plan. From Tables 1 to 3 it printed only the `row`, `variant` and `column` fields and the number of decimals of Table 2's printed strings. It printed YPP22a Tables 4 and 5, YPP23's quoted constants, YPP23 Table 2's c₀, c₁ and c₂ rows and its E⁽⁷,⁰⁾/Z⁶ values at every Z for the three states (α-expansion numbers, to fix X7's uncertainty rule), and re-read the equations of both papers in their arXiv sources, including YPP22a's paragraph on the Wichmann–Kroll term. A new fresh helper agent read the plan cold under the same restrictions. Section 11 records its points and how each was settled.

**Sources.** YPP22a = Yerokhin, Patkóš & Pachucki, Phys. Rev. A **106**, 022815 (2022), arXiv:2206.14161v1. YPP23 = the same authors, Phys. Rev. A **107**, 012810 (2023), arXiv:2211.17062v1. Equations are cited by their LaTeX labels; tables by their printed numbers. Both sources were re-read from arXiv for this plan. arXiv lists only v1 of each (checked 2026-12-12); the journal versions were not compared.

## 1. Question and estimand

YPP22a computes the one-loop two-electron QED correction to all orders in Zα for Z ≥ 10, as a function G_2elQED(Zα) (equation `eq3`):

- ΔE_2elQED = mα²(Zα)³ G_2elQED, with G_2elQED = G_sescr + G_vpscr + G_2ph.
- Its Zα expansion (`eq4`): G_2elQED = L a₅₁ + a₅₀ + α L a₆₁ + (Zα) a₆₀ + (Zα)² G⁽⁷⁺⁾, with L = ln[(Zα)⁻²].

YPP23 removes the known logarithms (`eq:ma7nlog`):

- G_nlog = G⁽⁷⁺⁾ − c₁⁽⁷,²⁾ L² − c₁⁽⁷,¹⁾ L − c₁⁽⁸,¹⁾ (Zα) L, with c₁⁽⁸,¹⁾ = (427/192 − ln 2) δ₁.

and states that, if both calculations are right (`eq:ma7nlogNRQED`):

- G_nlog(Z → 0) = c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop), with c₁⁽⁷,⁰⁾(2loop) = (B₅₀/π²)(1 + δ_l0/n³).

**Estimand.** For each state s, the deviation D_s = Ĝ_nlog,s(0) − T_s, where Ĝ_nlog,s(0) is extrapolated from the all-order data by section 5, and T_s = c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop) is the α-expansion value (section 6.1).

**States.** 2³S₁ = (1s2s)₁, 2³P₀ = (1s2p₁/₂)₀ and 2³P₂ = (1s2p₃/₂)₂, the three states YPP23 compares. Not 2³P₁ (it mixes with 2¹P₁) and not the singlet states (their a₇₁ is unknown).

**Units.** G_2elQED, G_sescr, G_vpscr and G_2ph multiply mα²(Zα)³ (`eq3`); G⁽⁷⁺⁾, G_nlog, D and every uncertainty in sections 4 to 8 are in units of mα²(Zα)⁵ = α⁷m·Z⁵. A change ΔG of the 1/Z¹ coefficient moves the Z = 2 level by 32 ΔG α⁷m.

**What the test covers.** G collects every one-loop two-electron QED effect at first order in 1/Z: screened self-energy, screened vacuum polarization and the QED part of two-photon exchange. So D_s tests the 1/Z¹ part of all one-loop α⁷ terms of PYP21 Table 5 (E_L, E_SE, E_VP and E_exch) at once. Two-loop effects are left out of the comparison: the all-order G has none, and their part c₁⁽⁷,⁰⁾(2loop) is subtracted from the α-expansion side. The test says nothing about the 1/Z² and higher parts of E⁽⁷⁾, which hold −8.3 α⁷m of the 2³S value (A1, section 8 of its script output), and nothing about α⁸. A2's top suspect, the Z Q₃ term of E_exch, scales as Z⁵ at leading order, so its 1/Z¹ part is inside what R2 tests; its higher parts are not. R2 also cannot tell which side is wrong: a nonzero D_s means either the α-expansion coefficient or the all-order data are off.

## 2. Inputs

### 2.1 Data

All from the S5 files in `helium/allorder-crosscheck/data/`. R2 may start only after the blind re-transcription S6 has passed (gate I1). Nothing else is used.

| Input | File | Rows used |
|---|---|---|
| G_sescr and its uncertainty | `YPP22a_table1_screened_self_energy.csv` | `variant` empty (Feynman gauge); columns `(1s2s)_1 = 2^3S_1`, `(1s2p1/2)_0 = 2^3P_0`, `(1s2p3/2)_2 = 2^3P_2`; Z = 10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40 |
| G_vpscr (no uncertainty printed) | `YPP22a_table2_screened_vacuum_polarization.csv` | same |
| ΔE_2ph in eV and its uncertainty | `YPP22a_table3_two_photon_exchange.csv` | same |
| Coulomb-gauge values at Z = 20 | Tables 1 and 3, `variant` = `Coulomb gauge` | gate I4 and secondary X6 only |
| a₂₀, a₄₀ | `YPP22a_table4_two_photon_coefficients.csv` | rows `2^3S_1`, `2^3P_0`, `2^3P_2` |
| a₅₁, a₅₀, a₆₁, a₆₀ (and a₇₂, a₇₁ for gates I2, I3) | `YPP22a_table5_expansion_coefficients.csv` | rows `2^3S`, `2^3P_0`, `2^3P_2` |
| c₁⁽⁷,²⁾, c₁⁽⁷,¹⁾, c₁⁽⁷,⁰⁾ with stated uncertainties | `YPP23_table2_malpha7_coefficients.csv` | row `c_1`; columns `s E(7,1)/Z^6` and `s E(7,0)/Z^6` with s = `2^3S`, `2^3P_0` or `2^3P_2`. For c₁⁽⁷,²⁾: `2^3S E(7,2)/Z^6`, and for both 2³P₀ and 2³P₂ the `2^3P E(7,2)/Z^6` column (YPP23 prints one 2³P value; it does not depend on J) |
| B₅₀ = −21.554 47; δ₁(2³S) = −0.211 484; δ₁(2³P) = −0.085 951 | `YPP23_quoted_constants.csv` | the δ₁(2³P) value for both 2³P₀ and 2³P₂ |

Not used: YPP22a Table 6 (its 1/Z¹ column mixes G⁽⁷⁺⁾ with other terms; see SOURCES.md (c)), YPP23 Figure 1 (no values may be read off it), YS19, and the other states. All published values are taken as printed. YPP22a states that Tables 1 and 3 are for a point nucleus and the Feynman gauge (text after `eq:se:5`, and before Table 4). YPP22a leaves out the Wichmann–Kroll correction to the exchanged photon. It bounds it below 10⁻⁵ in G_vpscr at Z = 40 for n = 2 and says it falls quickly at lower Z (Sec. IV). After equation R3 that is 1.17 × 10⁻⁴ in G at Z = 40. It is neglected, as YPP22a and YPP23 do. Judgment, from the last lines of a3_design_output.txt: a term B (x/x₄₀)ᵏ with k = 0 to 4 and |B| at most this bound moves b₀(A-F2) by at most 1.3 × 10⁻⁴ (0.3% of U_min), because the quadratic fit reproduces constant, linear and quadratic terms exactly. Even the worst case, every point off by 1.17 × 10⁻⁴ in the most harmful direction, moves it by at most 0.0036 (7% of U_min). Both numbers assume that the term in G_vpscr falls at least as fast as x² toward low Z, so that after the division by x² it is nowhere larger than at Z = 40. YPP22a says only that it "diminishes quickly", so this assumption is a judgment. R2 reports whether any classification of section 6 would change if each U_s were larger by its worst case (0.0028, 0.0036 and 0.0027 for 2³S₁, 2³P₀ and 2³P₂) and Ū by their mean. This is reported only; it changes no verdict.

### 2.2 Constants

- α⁻¹ = 137.035 999 084 (CODATA 2018). YPP22a does not print α. CODATA 2018 matches its Hartree energy.
- E_h = 27.211 386 245 988 eV (CODATA 2018), the value YPP22a quotes in the caption of its ionization-energy table. The caption reads "1 eV = 27.211 386 245 988 a.u.", which can only mean 1 a.u. = 27.211 386 245 988 eV.
- x = Zα. L = ln(x⁻²), natural logarithm.

### 2.3 Arithmetic

Every number is read from the `value` and `uncertainty` fields of the CSV files as a decimal string and converted exactly (mpmath `mpf` of the string at the working precision, never through a float). The `printed` field is used only to count decimals for the half-unit h of section 4 (Table 2) and section 5.4 (coefficients without a stated uncertainty), as `half_unit` in a3_design.py does. All arithmetic is done in mpmath with 50 significant digits and repeated with 80 (gate I5). The cancellations are severe: in equation R1 the three terms cancel to about five digits at Z = 10, and R3 divides by x² ≈ 0.005. Double precision is not acceptable.

### 2.4 Gates before any G is computed

| Gate | Check | Pass when |
|---|---|---|
| I1 | S6, the blind re-transcription of the H-B data, has passed | 0 differences, and S6 covered YPP23 Table 2's c₁ row and the quoted constants |
| I2 | The double logarithm agrees between the papers | a₇₂ (YPP22a Table 5) equals c₁⁽⁷,²⁾ (YPP23 Table 2) as printed, for each state; and \|−δ₁/π − c₁⁽⁷,²⁾\| ≤ 10⁻⁶ (YPP22a `eq6`) |
| I3 | The single logarithm agrees between the papers | \|a₇₁ − c₁⁽⁷,¹⁾\| ≤ 0.000 05 + u(c₁⁽⁷,¹⁾), for each state (a₇₁ is printed to 4 decimals) |
| I4 | Gauge check at Z = 20 | for each state, \|G_sescr(Feynman) − G_sescr(Coulomb)\| ≤ the sum of their uncertainties, and the same for ΔE_2ph |
| I5 | Precision | for every quantity in sections 3 to 6, its 50-digit value q and its 80-digit value q′ satisfy \|q − q′\| ≤ 10⁻²⁰ max(1, \|q′\|) |

If any gate fails, R2 stops before computing G_nlog, records the failure in TASKS.md and the journal, and a human decides what to do.

## 3. Reconstruction

For each state and each of the 12 values of Z:

- **R1** (YPP22a `eq1`): ε = ΔE_2ph / E_h, then G_2ph = (ε − a₂₀ − x² a₄₀) / x³.
- **R2** (`eq3`): G_2elQED = G_sescr + G_vpscr + G_2ph.
- **R3** (`eq4`): G⁽⁷⁺⁾ = (G_2elQED − a₅₁ L − a₅₀ − α a₆₁ L − x a₆₀) / x². Here a₆₁ = 0 for all three states (YPP22a Table 5), but the term stays in the code.
- **R4** (YPP23 `eq:ma7nlog`): G_nlog = G⁽⁷⁺⁾ − c₁⁽⁷,²⁾ L² − c₁⁽⁷,¹⁾ L − c₁⁽⁸,¹⁾ x L, with c₁⁽⁸,¹⁾ = (427/192 − ln 2) δ₁.

YPP22a writes the same coefficients as a₇₂, a₇₁ and a₈₁ = (427/192 − ln 2) c₁ (`eq4b`, `eq6`, `eq7`). R2 uses YPP23's values, as the task specifies; gates I2 and I3 check that the two papers agree.

## 4. Uncertainty of each point

uᵢ = [u(G_sescr) + h(G_vpscr)] / x² + u(ΔE_2ph) / (E_h x⁵),

where u is the printed uncertainty and h is half a unit in the last printed digit (Table 2 prints no uncertainty). The three parts are added linearly, because PREREGISTRATION.md section 2 combines numerical error estimates linearly. Roundings of the coefficients a₂₀ … δ₁ are not included here. They are the same at every Z, so they are treated in section 5.4.

The design calculation shows how strongly the reconstruction amplifies errors. For 2³S, uᵢ is 0.057 at Z = 10 and 0.0004 at Z = 40. At Z = 10, most of it comes from the two-photon exchange, whose uncertainty is divided by x⁵ ≈ 2 × 10⁻⁶ (a3_design_output.txt).

## 5. Extrapolation to Z = 0

### 5.1 Fit forms

Every fit is a weighted linear least-squares fit of G_nlog(xᵢ) against x = Zα, with weights 1/uᵢ². The extrapolated value is the constant term b₀.

| Form | Function |
|---|---|
| F1 | b₀ + b₁x |
| F2 | b₀ + b₁x + b₂x² |
| F3 | b₀ + b₁x + b₂x² + b₃x³ |
| F4 | b₀ + b₁x + b₂x² + b₃x³ + b₄x⁴ |
| G1 | b₀ + b₁x + b₂x²L |
| G2 | b₀ + b₁x + b₂x²L² |

Why these (judgment): once the known logarithms are removed, the remainder should behave like a₇₀ + a₈₀x + x²(…) + …, where the x² terms may carry powers of L whose coefficients are unknown. The F forms are polynomials, as in YPP23, which says only that the data "were fitted by a polynomial" (no degree or Z range is given). G1 and G2 test whether a logarithm in the x² term changes the answer.

### 5.2 Z ranges

| Range | Z values | Points |
|---|---|---|
| A | 10 to 40 | 12 |
| B | 10 to 30 | 9 |
| C | 10 to 20 | 6 |

No point is ever dropped for any other reason. There is no outlier rejection.

### 5.3 Admissible variants and the primary fit

A variant (form, range) is **admissible** if, for every one of the three states, U_min = u_data + u_coef + u_T ≤ |D*_s|/2 (sections 5.4 and 6.3), with u_data and u_coef computed from the variant's own weights cᵢ. U_min does not depend on the data values, so this choice was made from the design calculation alone. It gives:

- **V = {A-F1, A-F2, A-G2, B-F1}** (computed by `admissible_set` in a3_design.py; its output prints V).
- B-G2 passes for 2³S (0.043) but not for 2³P₀ (0.069) or 2³P₂ (0.062). Every other variant fails for every state; for example A-F3 has U_min = 0.12 to 0.18.

Why this threshold (judgment). R2 asks whether D_s is closer to 0 or to the gap-sized D*_s. If U_min > |D*_s|/2, the 1U intervals around 0 and around D*_s overlap before any model uncertainty is added, so that variant cannot answer the question whatever the data are. Letting it into u_model would only add its own noise to the primary result. The threshold uses U_min, not U, because U contains u_model, which needs the data.

V is applied as a rule, not as a list. Before fitting, R2 re-runs a3_design.py on the S6-checked files. If a corrected transcription changes some U_min and so changes V, R2 uses the V the rule gives and reports the change. This needs no data values, so it opens no choice. Whatever V is, the primary fit stays A-F2, and the spread in u_model (section 5.4) runs over V ∪ {A-F1, A-F2}; if V were empty, it would run over {A-F1, A-F2} alone. This matters because A-F2's margin is small for 2³P₀: U_min = 0.0531 against |D*|/2 = 0.0570.

The **primary fit is A-F2** whatever V is, the quadratic over all 12 points: Ĝ_nlog(0) = b₀(A-F2). Why (judgment): it is the simplest form that allows curvature, which the higher-order terms make unavoidable at x up to 0.29. It is also the form closest to YPP23's "fitted by a polynomial".

### 5.4 Uncertainty of the extrapolated value

All parts are added linearly.

- **u_data** = Σᵢ |cᵢ| uᵢ, where b₀ = Σᵢ cᵢ yᵢ in the primary fit. (For the admissibility test of section 5.3 and for X3, each variant uses its own weights cᵢ, here and in u_coef.) This is the largest possible error if each point is off by up to its own uncertainty in either direction. Judgment: PREREGISTRATION.md section 2 states the linear rule for U = u(ours) + u(reference); this plan applies the same reasoning, that numerical error estimates are not independent random errors, to every combination of them, including the propagation through the fit. The quadrature value √(Σᵢ cᵢ² uᵢ²), which assumes independent errors, is reported as secondary analysis X1.
- **u_coef** = Σₖ |Σᵢ cᵢ ∂yᵢ/∂pₖ| hₖ, over the published coefficients pₖ = a₂₀, a₄₀, a₅₁, a₅₀, a₆₀, c₁⁽⁷,²⁾, c₁⁽⁷,¹⁾ and δ₁. hₖ is the stated uncertainty if one is printed (c₁⁽⁷,¹⁾), otherwise half a unit in the last printed digit. The derivatives of y = G_nlog are −x⁻⁵ (a₂₀), −x⁻³ (a₄₀), −L x⁻² (a₅₁), −x⁻² (a₅₀), −x⁻¹ (a₆₀), −L² (c₁⁽⁷,²⁾), −L (c₁⁽⁷,¹⁾) and −(427/192 − ln 2) x L (δ₁). E_h and α are fixed constants and add nothing.
- **u_model** = max(2 |b₀(A-F2) − b₀(A-F1)|, max over V′ of b₀ − min over V′ of b₀), with V′ = V ∪ {A-F1, A-F2}. This is the preregistration's rule (section 2: "twice the change between the two largest bases, or the spread between extrapolation methods if that is larger"), with the polynomial degree in place of the basis size.
- **u_T** = u(c₁⁽⁷,⁰⁾) + h(B₅₀)(1 + δ_l0/8)/π², the uncertainty of the target.
- **U = u_data + u_coef + u_model + u_T.**

The χ² of every fit is reported (X3), but it is never used to scale an uncertainty or to choose a fit. Definition: χ² = Σᵢ [(yᵢ − f(xᵢ; b̂))/uᵢ]² over the points of the range, where f is the fit form, b̂ its weighted least-squares parameters and uᵢ the section 4 uncertainty (the same uᵢ as in the weights). The degrees of freedom are the number of points minus the number of parameters. The uᵢ are linear sums of error estimates, not standard deviations, so χ² is not expected to follow a χ² distribution; no p-value is computed.

## 6. Decision rule

### 6.1 Targets

T_s = c₁⁽⁷,⁰⁾ − (B₅₀/π²)(1 + δ_l0/n³), with n = 2 and the YPP23 Table 2 values. This is arithmetic on published numbers (a3_design_output.txt):

| State | c₁⁽⁷,⁰⁾ | c₁⁽⁷,⁰⁾(2loop) | T_s | u_T |
|---|---|---|---|---|
| 2³S₁ | 0.3211(4) | −2.456 915 | 2.778 015 | 0.000 40 |
| 2³P₀ | −0.3888(4) | −2.183 924 | 1.795 124 | 0.000 40 |
| 2³P₂ | −0.7262(10) | −2.183 924 | 1.457 724 | 0.001 00 |

### 6.2 Per-state verdict

D_s = Ĝ_nlog,s(0) − T_s, compared with U_s by the H1 rule of PREREGISTRATION.md section 2:

- **agree** if |D_s| ≤ U_s;
- **disagree** if |D_s| > 3U_s;
- **in between** otherwise. No claim is made. For H-B this verdict is final. PREREGISTRATION.md section 2 says to refine until the verdict resolves, but R2's inputs are fixed published tables, so any refinement would be a choice made after seeing the data. A later analysis with new data would need its own plan. This adapts the H1 rule to H-B; it is stated here, before registration, for the humans to carry into the preregistration text.

All classifications in sections 6.2 to 6.5 use the working-precision values (50 digits, checked against 80 digits by gate I5). Numbers are rounded only for reporting.

What a verdict allows (PREREGISTRATION.md section 2 and POLICIES.md, "Responsible disclosure"):

- R2 records its outcome as a claim at status `derived`, whatever it is. A "disagree" states only what the published data give under this plan. It does not say which published calculation is wrong (section 1).
- A "disagree" is confirmed only when the checker task R2c reaches the same verdict and the expert reviewer agrees. R2c gets this plan, the papers and the S6-checked CSV files. It does not read or run R2's code, R2's notes or a3_design.py, so it recomputes V and the design numbers with its own code.
- After that, the humans, never an agent, write privately to the authors of YPP22a and YPP23 with the evidence, and wait four weeks before posting (POLICIES.md steps 2 and 3).
- "In between" claims nothing (PREREGISTRATION.md section 2) and needs no disclosure.

Where R2 runs (proposal for the humans, to settle before registration). This repository is public, and every agent run here publishes its transcript. A "disagree" found by an agent run here would be public before the steps above. POLICIES.md asks for the affected files to stay private until the four weeks are over. So this plan proposes that R2 and R2c run where their output stays private until a human has read the outcome, for example on the DGX Spark or in a private copy of the repository. If no verdict, joint or per-state, is "disagree", the result is then published at once. Otherwise it is published after the disclosure steps. The full preregistered result is published in every case, whatever the authors reply. The humans may instead decide that R2 runs in public, because it uses only published numbers and YPP23 has itself published the inconsistency R2 measures. Either way, the choice changes only when the result is published, not the result.

### 6.3 Gap-sized test

D* is the deviation that would carry the whole helium gap if the error sat entirely in the 1/Z¹ coefficient (A1):

- 2³S₁: D* = −3.505/32 = **−0.1095 ± 0.0120**, from the 2³S₁ gap of 3.505(384) α⁷m (claim P-001).
- 2³P₀ and 2³P₂: D* = −(0.497 MHz / 0.136 154 4 MHz)/32 = **−0.1141 ± 0.0039**, from the 2³P ionization energy, theory − experiment = −0.497(17) MHz (A1 section 6). The same value is used for both J, because the 2³P fine structure agrees with experiment, so the shift cannot depend much on J (judgment, from A1). A1's script output also gives −0.1122 for 2³P₀ (section 7), from a 2³P₀ offset of 0.489(32) MHz found by way of the 3³D₁ level (section 6), that is −0.1122 ± 0.0073. The plan uses the 2³P ionization energy instead, because it compares theory and experiment for the 2³P level directly and assumes nothing about the 3³D₁ theory. The two agree within their uncertainties.

u(D*) is combined in quadrature, not linearly. It comes from an experimental standard deviation and from the published theory's estimate of uncalculated higher orders, not from numerical error estimates of a calculation. The published gap's uncertainty, 0.052 MHz (claim T-001), matches this combination (0.0523 MHz), not the linear sum (0.0580 MHz). The 2³P value is combined the same way. With linear sums (0.0580 MHz and 0.0222 MHz), u(D*) would be 0.0133 (2³S₁) and 0.0051 (2³P). a3_design.py repeats the section 8 thresholds that way, and none of their conclusions changes: O5 stays impossible, and the room for u_model in section 8 point 3 becomes 0.0050 instead of 0.0056.

For each state:

- **gap-compatible** if |D_s − D*_s| ≤ U_s + u(D*_s);
- **gap-excluded** if |D_s − D*_s| > 3[U_s + u(D*_s)];
- **gap-undetermined** otherwise.

### 6.4 Joint statement

D̄ is the mean of the three D_s, and Ū the mean of the three U_s. This simple mean treats the three states' errors as fully correlated, which is the cautious choice: they come from the same codes. D̄* and ū* are the means of D*_s and u(D*_s). D̄ is classified by 6.2 and 6.3. R2 also reports whether all three D_s have the same sign, as a description only.

### 6.5 Outcomes and the H-B ranking

The H-B ranking orders three classes of possible error:

- (a) the 1/Z¹ part of the one-loop α⁷ terms (what R2 tests);
- (b) the 1/Z² and higher parts of E⁽⁷⁾;
- (c) α⁸, and terms missing from E⁽⁷⁾.

The joint classification picks exactly one outcome. The per-state verdicts are reported next to it and do not change it.

| Joint verdict (6.2) | Joint gap test (6.3) | Outcome | Ranking | Consequence for H-A |
|---|---|---|---|---|
| disagree | gap-compatible | O1: the 1/Z¹ part is implicated | a, b, c | W4 and W5 each start with their 1/Z¹ coefficient |
| disagree | gap-excluded or gap-undetermined | O2: a 1/Z¹ problem, not shown to be of the gap's size | a and b tied, then c | as O1; the deviation is not shown to account for the gap (it may leave the gap open or overshoot it), so W4 also continues with its 1/Z² and higher parts |
| in between | gap-compatible | O3: a hint at the 1/Z¹ part, no claim | a, b, c | as O1 |
| in between | gap-excluded or gap-undetermined | O4: unresolved | b, a, c (default) | default order |
| agree | gap-excluded | O5: the 1/Z¹ part is ruled out as the whole cause | b, c, a | W4 starts with its 1/Z² and higher parts and missing two-electron terms; the α⁸ estimate (H-C) moves up |
| agree | gap-compatible or gap-undetermined | O6: the test cannot tell | b, a, c (default) | default order |

The default ranking puts (b) before (a) because the 1/Z² and higher parts are checked by nothing, while the 1/Z¹ part is at least checked by YPP23's comparison (judgment, from A2). The default work order follows A1 and A2: W4 (E_exch) before W5, because E_exch is the only α⁷ term with the anomaly's 2³S/2³P pattern (A1) and its Z Q₃ term is the top weak point (A2, check C3). The preregistration's milestone table puts W3 first in months 3 and 4 in any case.

Judgment: with these inputs, no outcome puts W5 before W4. What R2 decides is where each workstream starts: the 1/Z¹ coefficient (O1 to O3) or the higher orders (O5).

## 7. Secondary analyses

These are reported in full, labelled exploratory, and never change the outcome of section 6.

| ID | Analysis | Reported |
|---|---|---|
| X1 | The primary procedure with u_data replaced by the quadrature value √(Σ cᵢ² uᵢ²). This assumes independent point errors. V is recomputed by the rule of section 5.3 with this u_data: V(X1) = {A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1} (printed by a3_design.py), and the u_model spread runs over V(X1) ∪ {A-F1, A-F2}. u_coef, u_T and u(D*) are unchanged. | U, D, verdicts and outcome under this rule |
| X2 | Free single logarithm. Fit y′ᵢ = G⁽⁷⁺⁾ − c₁⁽⁷,²⁾L² − c₁⁽⁸,¹⁾xL (that is, G_nlog + c₁⁽⁷,¹⁾L) by b_L L + b₀ + b₁x over range A, with the section 4 uᵢ as weights. This tests the logarithm subtraction. | b_L, its linear u_data(b_L) and its quadrature value, and b_L − c₁⁽⁷,¹⁾. Described as "consistent" if \|b_L − c₁⁽⁷,¹⁾\| ≤ u_data(b_L) + u(c₁⁽⁷,¹⁾), otherwise "inconsistent". b₀ of this fit is not reported. The design gives u_data(b_L) = 0.027 to 0.041; with an added x² term it would be 0.14 to 0.20, too weak to fix b_L, so that form is not run. |
| X3 | Every form of 5.1 on every range of 5.2 with at least one degree of freedom | b₀, u_data, the quadrature value, χ² and degrees of freedom: 18 rows per state |
| X4 | α⁻¹ = 137.035 999 177 (CODATA 2022) instead of CODATA 2018 | change of b₀ for every X3 variant (18 per state) and of D for the primary fit; expected below 10⁻⁶ |
| X5 | Comparison with YPP23's description ("same sign", "only slightly larger than the estimated uncertainties of the fit") | two yes-or-no answers: do the three D_s have the same sign; is 1 < \|D_s\|/U_s ≤ 3 for all three states. No values from YPP23's figure |
| X6 | Gauge. At Z = 20 only, G_sescr and ΔE_2ph and their uncertainties are taken from the `Coulomb gauge` rows of Tables 1 and 3 (one per state). G_vpscr is unchanged (Table 2 has no Coulomb-gauge row). u at Z = 20, and so the weights, are recomputed by section 4. | b₀(A-F2) and D for each state, and their change from the primary values |
| X7 | Target check, from YPP23 Table 2 alone. For each state, take every printed Z (2 to 12 for 2³S, 2 to 10 for 2³P₀ and 2³P₂) and form yᵢ = Zᵢ [E⁽⁷,⁰⁾(Zᵢ)/Zᵢ⁶ − c₀⁽⁷,⁰⁾], with uncertainty Zᵢ times the printed one. c₀⁽⁷,⁰⁾ is taken as exact: its rounding, at most 12 × 5 × 10⁻⁷ = 6 × 10⁻⁶ in yᵢ, is below every point's uncertainty. Fit y = c₁ + Σₖ dₖ Z⁻ᵏ (k = 1 to K) by weighted least squares for K = 2, 3 and 4; the intercept is c₁. Whether this is an independent check depends on how YPP23 obtained c₁⁽⁷,⁰⁾: if it fitted these same values, X7 only repeats that extrapolation and tells whether u(c₁⁽⁷,⁰⁾) covers the spread between fit forms. YPP23 does not say how it obtained c₁⁽⁷,⁰⁾ (checked in its arXiv source: text and Table 2); judgment: its stated uncertainty looks like that of such a fit, so X7 is most likely a repeat, not an independent check. | for each K: the fitted c₁, its linear u_data and χ²; the spread of the three c₁ (largest minus smallest); and whether each fitted c₁ ± u_data overlaps the printed c₁⁽⁷,⁰⁾ ± u(c₁⁽⁷,⁰⁾) |

## 8. Expected precision (design calculation, stated in advance)

From [a3_design_output.txt](a3_design_output.txt), which uses no data values. U_min = u_data + u_coef + u_T is the uncertainty before u_model, which can only grow it.

| State | u_data (A-F2) | u_coef | u_T | U_min | \|D*\|/U_min | quadrature u_data (X1) |
|---|---|---|---|---|---|---|
| 2³S₁ | 0.0355 | 0.0017 | 0.0004 | 0.0376 | 2.9 | 0.0112 |
| 2³P₀ | 0.0510 | 0.0016 | 0.0004 | 0.0531 | 2.2 | 0.0164 |
| 2³P₂ | 0.0487 | 0.0018 | 0.0010 | 0.0515 | 2.2 | 0.0155 |
| Joint | | | | Ū_min = 0.047 | 2.4 | |

What follows, before any data are fitted. The joint numbers are computed by `joint_design` in a3_design.py (last section of its output): Ū_min = 0.0474, D̄* = −0.1126 and ū* = 0.0066, with u_model at its smallest possible value, 0.

1. **R2 cannot confirm a gap-sized deviation at the 3U level.** "Disagree" needs |D̄| > 3Ū ≥ 0.142, more than the gap-sized 0.113. With u_model = 0, O1 needs D̄ between −0.167 and −0.142. The window narrows as u_model grows and closes when Ū reaches (|D̄*| + ū*)/2 = 0.0596, that is, at a mean u_model of 0.012. A gap-sized deviation gives at best O3, a hint.
2. **R2 cannot rule out the 1/Z¹ part (O5).** O5 needs |D̄| ≤ Ū and |D̄ − D̄*| > 3(Ū + ū*). Since |D̄ − D̄*| ≤ |D̄| + |D̄*| ≤ Ū + |D̄*|, both hold only if Ū < (|D̄*| − 3ū*)/2 = 0.0464. But Ū ≥ Ū_min = 0.0474. The margin is small (0.001), so this conclusion depends on the published uncertainties as transcribed; if S6 changes them, a3_design.py says whether it still holds.
3. **Even the weaker question, "is D̄ closer to 0 or to D*?", needs a mean u_model below 0.0056.** The 1U intervals around 0 and around D̄* are separate only if 2Ū + ū* < |D̄*|, that is Ū < 0.0530. Unless the extrapolation is very stable, the likely outcomes are O4 or O6.
4. **With independent errors (X1), the test is about three times stronger,** comparing Ū_min only (X1's larger V can make its u_model larger). Ū_min would be 0.0167; "disagree" would need |D̄| > 0.050, O1 would need D̄ between −0.136 and −0.089, O5 becomes possible, and the two hypotheses separate if the mean u_model is below 0.036. Under the preregistration's linear rule, this result is exploratory only.
5. The precision is limited by the two-photon exchange at low Z and by the long extrapolation from x ≥ 0.07. The coefficient roundings matter little (u_coef ≈ 0.002).

So, as A1 asked: with the published uncertainties added linearly, R2 cannot split the shortlist unless the extrapolation turns out very stable. A1's recommendation to start H-A with W4 does not depend on R2.

**Proposal for the humans, to settle before registration:** either keep the linear rule for everything (this plan), or allow the quadrature rule (X1) for the *ranking only*, which sets work order and is not a claim. The linear rule stays for every claim either way. This plan uses the linear rule throughout until a human decides otherwise.

## 9. Reporting

R2 writes:

- `helium/allorder-crosscheck/r2_analysis.py` and its committed output;
- for each state, a table of G_2ph, G_2elQED, G⁽⁷⁺⁾, G_nlog and uᵢ at every Z;
- the X3 table;
- for the primary fit: b₀, each part of U, D, the per-state verdicts, the joint values and the outcome O1 to O6;
- X1 to X7;
- a figure of G_nlog against Z with the primary fit and T_s (for reading only).

It records one new claim at status `derived`, stating the outcome, and proposes the checker task R2c. R2c gets this plan, the papers and the S6-checked CSV files only, not R2's code, R2's notes or a3_design.py (section 6.2).

## 10. What R2 must not do

- Change any fit form, range, weight, uncertainty rule or threshold after seeing data. Any change goes in DEVIATIONS.md before it takes effect and is reported as a deviation next to the planned result.
- Drop, down-weight or replace any of the 12 points, except in the labelled secondary analysis X6.
- Read values off YPP23 Figure 1, or use YPP22a Table 6 or YS19 in place of the inputs in section 2.1.
- Scale uncertainties by χ², or pick a fit because its result looks better.
- Tune anything to reproduce YPP23's description (X5 only reports it).
- Run before the preregistration has an OSF DOI and S6 has passed.

## 11. Review record

A second session (Actions run 49036681786) made these changes to the first draft (Actions run 49034631683):

- Section 5.3: the reason for the admissibility threshold, and V applied as a rule, recomputed without data values if S6 corrects a transcription.
- Section 5.4: χ² defined; the linear propagation through the fit labelled a judgment.
- Section 6.2: what each verdict allows, the disclosure steps, and where R2 runs (a proposal for the humans).
- Section 8: the joint thresholds are now computed by a3_design.py (`admissible_set`, `joint_design`) and tested, not worked out by hand. Point 2 had a wrong step ("Ū ≤ 0.05" does not follow); it now uses the triangle inequality, and the margin (0.001) is stated.
- Sections 1, 2.3 and 7: units of each G stated; how the CSV fields are parsed; X2, X6 and the new X7 written so they can be coded without a choice.

A fresh helper agent started a cold reading in that session (Actions run 49036681786), but the session ended before it reported, so that reading was lost. A new fresh helper read the plan cold in Actions run 49038076206, as the person who must run R2, with the same restrictions. It printed no all-order value and ran no fit; from Tables 1 to 3 its scripts printed only counts and yes-or-no checks. It found no formula error. It confirmed equations R1 to R4, the logarithm L, c₁⁽⁸,¹⁾, c₁⁽⁷,⁰⁾(2loop), the units, the derivatives of section 5.4, the targets, the parsing of every input, and that every number quoted in sections 4, 5.3, 7 and 8 matches a3_design_output.txt.

Its 15 points, most important first, and how each was settled:

1. **Which V does X1 use?** Settled: X1 recomputes V by the same rule with its own u_data. V(X1) = {A-F1, A-F2, A-G2, B-F1, B-F2, B-G2, C-F1}, printed by a3_design.py and tested (section 7).
2. **Nothing covered A-F2 dropping out of V** (its margin for 2³P₀ is 7.5%). Settled: the primary fit is A-F2 whatever V is, and the u_model spread runs over V ∪ {A-F1, A-F2} (sections 5.3 and 5.4).
3. **u(D*) is a quadrature combination, although the plan says "linear throughout".** Settled: kept, with the reason now stated (section 6.3). The linear alternative is computed by a3_design.py; it changes no conclusion of section 8 (tested).
4. **The H1 rule says "refine until it resolves", and the plan dropped that step.** Settled: for H-B, "in between" is final. This is stated as an adaptation of the H1 rule (section 6.2), for the humans to carry into the preregistration.
5. **Are verdicts classified from rounded or full-precision numbers?** Settled: working precision; numbers are rounded only for reporting (section 6.2).
6. **O2's label "not of the gap's size" overstates the gap-undetermined case.** For example, D̄ = −0.20 would be "disagree" and "gap-undetermined". Settled: O2 is relabelled "not shown to be of the gap's size", and its consequence now says the deviation is not shown to account for the gap: it may leave the gap open or overshoot it (section 6.5). Under the linear rule a negative "disagree" already lies beyond D̄*, so "gap-excluded" there means an overshoot or the wrong sign. The table already covered all nine combinations exactly once.
7. **"Only if u_model is near 0" (section 8, point 1) was vague.** Settled: the O1 window closes at Ū = 0.0596, a mean u_model of 0.012. This is now computed by a3_design.py and tested.
8. **Why D*(2³P₀) = −0.1141 and not A1's −0.1122?** Settled: the reason is stated (section 6.3).
9. **For the admissibility test, u_data and u_coef need each variant's own weights.** Settled: stated (sections 5.3 and 5.4); the script already did this.
10. **X7 left c₀⁽⁷,⁰⁾'s rounding and the word "spread" undefined.** Settled: c₀ is exact; the spread is the largest minus the smallest value (section 7).
11. **X4: which b₀?** Settled: every X3 variant, and D of the primary fit (section 7).
12. **Gate I5: is 10⁻²⁰ absolute or relative?** Settled: the 50-digit value q and the 80-digit value q′ must satisfy \|q − q′\| ≤ 10⁻²⁰ max(1, \|q′\|) (section 2.4).
13. **What may R2c use?** Settled: this plan, the papers and the S6-checked CSV files. It may not use R2's code or notes, or a3_design.py, so it checks V and the design numbers independently (sections 6.2 and 9).
14. **The Wichmann–Kroll bound is twice Table 2's rounding at Z = 40. Why neglect it?** Settled: it is still neglected, as in YPP22a and YPP23, with its effect now computed by a3_design.py. A smooth term moves b₀ by at most 1.3 × 10⁻⁴; the worst case is 0.0036. Both numbers assume the term falls at least as fast as x² toward low Z, a judgment now stated. R2 reports whether the worst case would change any classification (section 2.1).
15. **The script's docstring cited section 5.3 for u_model.** Settled: it now cites 5.4.

The helper then checked the edited plan and script against its points: all 15 settled. Its three wording fixes (the notation of gate I5, O2's consequence, and the assumption behind the Wichmann–Kroll numbers) and one clarification (section 8, point 4: "three times stronger" compares Ū_min only) were applied.

The lead also checked the equations against both LaTeX sources and made three additions:

- the exact YPP23 column names (section 2.1);
- a note that arXiv lists only v1 of both papers (Sources);
- a test (`tests/test_a3_design.py`) that every number in the section 8 table equals the script output, rounded as printed.

Judgment of the lead after these changes: the plan meets its acceptance test, because a person can run R2 from it without making a choice that affects the result. What remains open are decisions for the humans before registration: linear or quadrature errors for the ranking (section 8), where R2 runs (section 6.2), carrying the adapted "in between" rule into the preregistration (section 6.2), and the task-list changes (A3 as a prerequisite of R2, and a checker task R2c). The plan states a default for each.
