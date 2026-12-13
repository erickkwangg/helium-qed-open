# H1 plan, fixed before any per-contribution fit

> **Exploratory** (DEVIATIONS.md D-003). Written 2026-12-13 18:30 UTC, before any fit of the per-contribution data was run, and committed before the analysis script exists. R2's preregistered result (claim P-006) is unchanged by anything here.

**What the author knew when writing this.** R2's RESULT.md and R2c's REPORT.md: the total D ≈ −0.25, −0.24, −0.23 (A-F2), the linear fit gives about −0.35 for 2³S, degree 3 and 4 move toward zero (−0.20, −0.12 for 2³S), and the free single-log fit X2 gives b_L − c₁⁽⁷'¹⁾ ≈ +0.07. The author had not looked at the per-contribution data beyond R2's printed tables (no per-contribution fit, no per-contribution G⁽⁷⁺⁾). Two numbers were computed while reading the sources, to see whether the split below is sensible: with the split of section 2, the α⁵ and α⁶ two-photon coefficients of 2³S come out small (about −0.005 and −0.004). Nothing else.

Sources: YPP22a = arXiv:2206.14161v1; YPP23 = arXiv:2211.17062v1; YP10 = Yerokhin & Pachucki, PRA 81, 022507 (2010), arXiv:1001.0406v2 (`helike8.tex`); YPP19 = Yerokhin, Pachucki & Patkóš, Ann. Phys. 531, 1800324 (2019), arXiv:1809.00462v3 (`Hreview7c.tex`); PYP21r = arXiv:2012.00503v2. Line numbers refer to those LaTeX files (SHA-256 in `h1_sources.csv`).

## 1. Units and notation

G_c(x), x = Zα, L = ln x⁻², for c ∈ {SE, VP, 2ph}: YPP22a Table 1, Table 2, and Table 3 through R1 (G_2ph = (ΔE_2ph/E_h − a₂₀ − x²a₄₀)/x³, YPP22a `eq1`). Units mα²(Zα)³ for G, mα²(Zα)⁵ for G⁽⁷⁺⁾ and every α⁷ quantity. Groups: R = SE + VP (one-loop radiative), N = 2ph (the QED part of two-photon exchange). States 2³S₁, 2³P₀, 2³P₂ as in R2. Constants, data rows and per-point uncertainties as in R2 (A3 plan sections 2–4): u_SE printed, u_VP half a unit, u_2ph = u(ΔE)/(E_h x³) at the level of G.

## 2. The α-expansion side, per contribution

Each total coefficient of YPP22a Table 5 / YPP23 Table 2 is split only where a published formula assigns it. δ₀ = 1 + δ_l0/8 (YPP23, formula for c₁⁽⁷'⁰⁾(2loop)); δ₁ from YPP23 (quoted from Drake 1988).

| Coefficient (total source) | SE | VP | 2ph | Basis |
|---|---|---|---|---|
| a₅₁ (Table 5) | 4δ₁/(3π) | 0 | 0 | YP10 `E5log` (lines 277–281): the e–n log is (4Z/3) ln(Zα)⁻² Σ⟨δ³(r_a)⟩; the e–e log multiplies ⟨δ³(r_ab)⟩, which is zero for triplets (YP10 Table `tab:E6`, log rows are 0 for 2³S and 2³P, with `E6`, line 354). YPP19 Table `tab:se` (line 305): A₄₁ = 4/3 δ_l0 is self-energy; `eq:vp:za` (lines 256–262) has no (Zα)⁴ log. Script checks that 4δ₁/(3π) reproduces Table 5's a₅₁. |
| a₅₀ (Table 5) | (4/3π)[(5/6 − ℓ₀)δ₁ − ℓ₁δ₀] + fs₅ | −4δ₁/(15π) | rest | YP10 `E5nlog` (lines 283–289): [19/30 − ln(k₀/Z²)](4Z/3)Σ⟨δ³(r_a)⟩ + ⟨H_fs⁽⁵⁾⟩ − (14/3)Σ Q̃_ab (+ (164/15)Σ⟨δ³(r_ab)⟩ = 0). (4/3)(19/30) = 10/9 − 4/15 splits into SE (YPP19 Table `tab:se` A₄₀, line 306) and VP (YPP19 `eq:vp:za`, line 257). ℓ₀, ℓ₁: YP10 Table `tab:bethelog`, 1/Z coefficients c₀, c₁ of ln(k₀/Z²) (lines 1259–1260; c₁ is a fit). fs₅ = 1/Z¹ part of ⟨H_fs⁽⁵⁾⟩, the anomalous-moment (self-energy) fine-structure operator (YP10 lines 304–308): fs₅ = a₅₀(J) − ā₅₀ with ā₅₀ = [a₅₀(³P₀) + 3a₅₀(³P₁) + 5a₅₀(³P₂)]/9, since H_fs⁽⁵⁾ does not shift the spin-orbit average (YP10 lines 305–307); fs₅ = 0 for 2³S. The 2ph part is the Araki–Sucher term −(14/3)Q̃ (an identification). |
| a₆₁ | 0 | 0 | 0 | Table 5 |
| a₆₀ (Table 5, two-loop removed) | (139/32 − 2 ln 2)δ₁ [+ fs₆ in convention P-R] | (5/48)δ₁ | rest [incl. fs₆ in convention P-N] | YP10 `E6` (lines 354–357) and H_R1⁽⁶⁾ (lines 443–447): Z²(427/96 − 2 ln 2)πΣδ³(r_a) + (…)πδ³(r) (= 0). The one-loop factor 427/96 − 2 ln 2 is split by YPP19's A₅₀ = (139/32 − 2 ln 2)π (line 310, SE) and (5/48)π (line 257, VP); script checks 139/32 + 5/48 = 427/96. fs₆ = a₆₀(J) − ā₆₀ (centroid as for a₅₀) contains H_fs⁽⁶⁾ (nonradiative) and H_fs,amm⁽⁶⁾ (radiative) (YP10 lines 357–358 and 376–379); no source splits it. Two conventions: **P-N** (primary, fixed now): fs₆ → 2ph; **P-R**: fs₆ → SE. Both are reported; 2³S has fs₆ = 0. |
| c₁⁽⁷'²⁾ = a₇₂ | all | 0 | 0 | YPP22a `eq6` (lines 969–974): induced by the self-energy coefficient A₆₂. |
| c₁⁽⁷'¹⁾ = a₇₁ (YPP23 Table 2) | rest − c₇₁,N | −2δ₁/(15π) | c₇₁,N: **not published** | PYP21r `VP:total` (line 2289): the only explicit log in E_VP⁽⁷⁾ is −(2/15π)Z² ln α⁻² · πZ Σδ³(r_a); with YPP23's statement that all ln Z and ln α combine into ln(Zα) (lines 194–199), c₇₁,VP = −2δ₁/(15π) (identification). The SE/2ph split of the rest is printed nowhere: YPP23 `eq:3` mixes operators of E_L, E_SE and E_exch, and their 1/Z¹ parts are not published. Convention **K0** (primary): c₇₁,N = 0. Sensitivity ∂b₀/∂c₇₁,N reported; joint fit JF (section 4) lets the data choose it. |
| c₁⁽⁸'¹⁾ = (427/192 − ln 2)δ₁ | all (convention) | not separable | 0 | YPP23 (text after `eq:ma7nlog`): one-loop SE and VP. The SE/VP split is in none of the sources; assigned to SE. |
| T = c₁⁽⁷'⁰⁾ − c₁⁽⁷'⁰⁾(2loop) | **not published** | **not published** | **not published** | YPP23 Table 2 prints only the total. PYP21 Table 5 splits E⁽⁷⁾ by term only at Z = 2. |

**Consequence, stated now.** A per-contribution α⁷ deviation D_c = Ĝ_nlog,c(0) − T_c cannot be formed from published numbers: T_c does not exist, and c₇₁ is published only as a total. The clean per-contribution comparisons are at α⁵ (a₅₀; all states) and α⁶ (a₆₀; VP in all states; SE and 2ph for 2³S, and for 2³P_J up to the fs₆ convention). At α⁷ only the total can be compared, and the contributions can only be located through the decomposition of section 4.

## 3. Lower-order per-contribution tests (the clean split)

For each group g ∈ {SE, VP, 2ph, R = SE + VP, total} and state:

- **D5 (α⁵).** y = G_g − a₅₁,g L. Fit forms in x: F1 = b₀ + b₁x, F2 = + b₂x², F3 = + b₃x³. D5 = b₀ − a₅₀,g.
- **D6 (α⁶).** y = (G_g − a₅₁,g L − a₅₀,g)/x minus the known α⁷ logs of g, x(c₇₂,g L² + c₇₁,g L), where known (VP and total: all known; SE and R: c₇₂ known, c₇₁ not; 2ph: none). Forms: where c₇₁,g is known, F1, F2, F3; where it is not, H1 = b₀ + b_L xL + b₁x, H2 = + b₂x², H3 = + b₃x³. D6 = b₀ − a₆₀,g.

Ranges A (Z = 10–40), B (10–30), C (10–20); weights 1/uᵢ²; every variant reported. Primary: range A, F2 (D5; D6 for VP and total) or H2 (D6 for SE, 2ph, R).

## 4. The α⁷ part

- **Total, all known coefficients fixed (CR0).** R2's G_nlog: a₅₁, a₅₀, a₆₁, a₆₀ (YPP22a Table 5), c₁⁽⁷'²⁾, c₁⁽⁷'¹⁾, c₁⁽⁸'¹⁾ (YPP23) fixed. These are all the published coefficients up to α⁸ at 1/Z¹; no α⁸ non-log or α⁹ coefficient is published. Forms F1, F2, F3, F4 (and R2's G1, G2) on ranges A, B, C, as R2.
- **Released constraints, to show what each fixed coefficient does.** CR1: c₁⁽⁸'¹⁾ released (free x L term with F2). CR2: c₁⁽⁷'¹⁾ released (free L term with F2; R2's X2 used F1).
- **Joint fit JF.** G_nlog,R and G_nlog,N fitted together, each with its own polynomial (F1 or F2), plus one shared parameter β that moves log weight between them (G_nlog,R − βL and G_nlog,N + βL; their sum, and so c₁⁽⁷'¹⁾, is unchanged). This uses the known structure of both contributions. The total b₀ is the sum of the two intercepts.
- **Decomposition.** With the primary weights cᵢ of the total fit, b₀ = Σᵢ cᵢ (y_R,i + y_N,i) splits exactly into R and N (and R into SE and VP). The same is done for the changes b₀(F2) − b₀(F1) (R2's model term) and b₀(F3) − b₀(F2). Conventions K0 and P-N; the derivatives with respect to c₇₁,N and fs₆ are reported, so any other convention can be read off. A share above 2/3 of a quantity is called "carried by" that group.
- **VP alone** (secondary): G_nlog,VP with c₇₁,VP fixed, b₀ reported for information (no target exists).

## 5. Uncertainty rules, both fixed now

- **Rule R2** (R2's rule, as the task states it): U = u_data + u_coef + u_model + u_T, all linear; u_data = Σ|cᵢ|uᵢ; u_coef = Σ_k |∂b₀/∂p_k| h_k over every coefficient used (stated uncertainty, otherwise half a unit in the last printed digit; ℓ₁ is a fit, taken at half a unit); u_model = 2|b₀(primary) − b₀(one degree lower, same range)|; u_T as R2 (α⁷ only).
- **Rule ALT**: U = √(σ_data² + u_model,ALT²) + u_coef + u_T, with σ_data = √(Σcᵢ²uᵢ²) (independent point errors, R2's X1) and u_model,ALT = |b₀(one degree higher, same range) − b₀(primary)|, the change when the primary fit is enlarged by one more term. Reason: R2's rule doubles the step from a straight line, which the data already reject at large Z; the step to the next degree tests whether the primary has converged. Known in advance from R2's X3: for the total this rule will give a smaller u_model than R2's rule, because degree 3 moves toward zero by less than twice the linear-to-quadratic step. This rule is not chosen to find a deviation; section 6 says how both are used.
- **Verdicts** (both rules): agree if |D| ≤ U; disagree if |D| > 3U; otherwise in between. Joint statement for α⁷: the mean of the three D and of the three U, as R2.
- All arithmetic in mpmath at 50 digits, repeated at 80 (results must agree to 10⁻²⁰ relative).

## 6. How the questions will be answered (fixed now)

1. **Does the hint survive the known-coefficient constraints?** "Survives" if, with all known coefficients fixed (CR0, primary A-F2) and in the joint fit JF (F2), all three D are negative and the joint verdict is not "agree" under **both** rules. "Does not survive" if the joint verdict is "agree" under both. Otherwise "unresolved", and the report says which rule makes the difference.
2. **Which contribution?** (a) A group whose lower-order test (D5 or D6, primary) is "disagree" under both rules is flagged: its data or its split is suspect. (b) At α⁷ the decomposition of section 4 says which group carries b₀'s model dependence (R2's u_model and the F2 → F3 step), under K0/P-N, and how much a change of convention could move it. (c) A deviation in a coefficient proportional to δ₁ (the local, hydrogen-like part of the radiative terms) would make D(2³S)/D(2³P) ≈ δ₁(S)/δ₁(P) = 2.46; a state-independent one ≈ 1. The observed ratio is reported with its uncertainty. No attribution is claimed beyond what (a)–(c) support.
3. Every variant is reported; no variant is preferred after seeing results. The primary choices above stay primary.
