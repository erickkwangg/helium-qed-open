# N2b — The complete 1/Z¹ function against the all-order data (notes)

> **Exploratory** (DEVIATIONS.md D-007). Lead run 1, 2026-12-15, claude-opus-5-5. Every number is an estimate (PREREGISTRATION.md section 2); nothing is certified. Claim P-067 (`derived`). R2's own result (O3, claim P-006) is not changed: this is a separate analysis that reuses R2's code, chosen after R2's data had been seen.

## 1. What was computed

**The function.** N1's complete two-photon exchange between a polarizable 1s core and a static outer electron (classes T + SS + CT; equal to the Au–Feinberg–Sucher potential; claims P-054, P-055) is

  E = (2Z/(3π²)) ⟨4πδ³(r₁) F(Z²αr₂)/r₂⟩ α⁷m,

with F = R = T − Φ₇, the remainder beyond α⁷ (N1's grid `n1_tgrid.json`, 41 points, s = 10⁻⁴ to 10).

**At 1/Z¹** the wave function is the antisymmetrized product of hydrogenic orbitals of charge Z. Nothing is fitted. With x = Zr₂ and s = Zα·x, in R2's unit mα²(Zα)⁵:

| State | Weight w(x), with ΔG(Zα) = ∫ w(x) R(Zα x) dx |
|---|---|
| 2³S (1s2s triplet) | (2/(3π²)) x [(1 − x/2)e^{−x/2} − e^{−x}]² |
| 2³S, direct term only | (2/(3π²)) x (1 − x/2)² e^{−x} |
| 2³P, any J | (1/(18π²)) x³ e^{−x} |

- The e^{−x} term in the 2³S weight comes from antisymmetry: ψ(0, r₂) also contains φ₂ₛ(0)φ₁ₛ(r₂), the configuration with the 2s electron at the nucleus. Its square and its cross term with the direct part are called "exchange" here. It is the 1/Z¹ form of what N1 did with the real wave functions (the full ψ(0, r₂)).
- Every term uses the 1s response function T(s), N1's convention, as in the published α⁷ operator's δ³(r₁) form. For the configuration with the 2s electron at the nucleus that is an approximation. The direct-only variant shows how much rides on it.
- Check of the normalization: with F/r₂ replaced by 1/r₂, the weight gives ⟨4πδ³(r₁)/r₂⟩ = Z⁴(3/4 − 8/27) = 0.4537 Z⁴ at 1/Z¹. Its direct part, Z⁴/2, equals N1's 4.000 for He⁺ 1s × hydrogenic 2s (charge 1) after rescaling the outer orbital.
- φ₂ₚ(0) = 0, so 2³P has no exchange term.
- The potential is spin-independent, so 2³P₀ and 2³P₂ get the same ΔG.

**R2's fits.** `n2b_subtract.py` imports `helium/allorder-crosscheck/analysis/r2_analysis.py` without changing it. It takes G_nlog(Z) from R2's `reconstruct()`, subtracts λ·ΔG(Zα), and runs R2's `fit_variant`, `admissible`, `primary` and `classify` (plan `A3_hb_analysis_plan.md` at 6c36296). λ = 1 is the parameter-free case. λ = 0 reproduces R2.

**RV1's group-N test.** `n2b_group_N.py` redoes RV1's test (FINDINGS.md 3.5, `thomson_group_N.py`) with ΔG in place of RV1's model. It uses H1's split of the data into groups (imported) and RV1's choice of the group's log coefficient.

## 2. Checks

- **The interpolant** (6-point Lagrange in ln s, as N1) agrees with N1's own `rem_total` to 4 × 10⁻¹⁵ at seven points.
- **N1's hydrogenic helium averages** are reproduced: 2s −3.03396, 2p −3.24814, 3d −1.93865 α⁷m, against P-055(b) and P-056(b).
- **RV1's own 1/Z¹ numbers** (RV1's mechanism alone, direct term; FINDINGS 3.5 table) are reproduced to the printed digits:
  - Z = 10: 2s −0.2444, 2p −0.2618 (RV1: −0.244, −0.262);
  - Z = 20: −0.3047, −0.3264 (−0.305, −0.326);
  - Z = 40: −0.3734, −0.3996 (−0.373, −0.400);
  - Z = 2: −0.1377, −0.1473 (−0.138, −0.147).
- **Numerics.** The 4-point and 6-point rules differ by ≤ 3 × 10⁻⁷. The shares of ΔG from outside the grid are ≤ 5 × 10⁻¹¹.
- **λ = 0 reproduces R2's** D, U, V, outcome, X1 and X2 (RESULT.md).
- **Tests.** `tests/test_n2b_subtract.py` (5 tests, 2 s): both outputs regenerate; the function's properties; R2's rules applied to the numbers; the N2 comparison.

## 3. Results

**The function at 1/Z¹** (ΔG in mα²(Zα)⁵, remainder beyond α⁷):

| Z | 10 | 20 | 30 | 40 |
|---|---|---|---|---|
| 2³S (with exchange) | −0.2746 | −0.3409 | −0.3838 | −0.4158 |
| 2³P | −0.2793 | −0.3488 | −0.3939 | −0.4279 |

- Electron exchange adds 4–5% to the 2³S value.
- The Coulomb–transverse class is 6.3–6.7% of the total.
- Together they are about the factor 1.1 that RV1 applied to its model by hand.

**R2's primary fit A-F2 with λ = 1** (units mα²(Zα)⁵):

| State | b₀ (R2, λ = 0) | b₀ (λ = 1) | T | D | U | \|D\|/U | Verdict | Gap test |
|---|---|---|---|---|---|---|---|---|
| 2³S₁ | 2.5271 | 2.7505 | 2.7780 | −0.028 | 0.119 | 0.23 | agree | gap-compatible |
| 2³P₀ | 1.5530 | 1.7815 | 1.7951 | −0.014 | 0.090 | 0.15 | agree | gap-undetermined |
| 2³P₂ | 1.2270 | 1.4523 | 1.4577 | −0.005 | 0.096 | 0.06 | agree | gap-undetermined |
| Joint | | | | −0.016 | 0.102 | 0.15 | agree | gap-compatible |

- **Outcome O6** under the plan's table ("agree" with "gap-compatible"): "the test cannot tell". R2 had O3.
- The admissible set V is unchanged, because it uses no data values.
- **u_model falls** from 0.198 / 0.157 / 0.167 to 0.082 / 0.037 / 0.044: after the subtraction the linear and quadratic extrapolations nearly agree.
- **χ² of A-F2 falls** from 2.7, 1.4, 0.8 to 0.61, 0.33, 0.11 (9 degrees of freedom; linear-sum errors).
- **Degree dependence (R2's X3).** On range A, D for polynomial degree 1 to 4 was −0.35 → −0.12 for 2³S. It is now −0.068, −0.028, −0.004, +0.044. The P states behave the same way. Of the 18 variants per state, 16 (2³S), 15 (2³P₀) and 17 (2³P₂) have \|D\| < 0.1. The exceptions are range-C fits (C-F3, C-F4, and C-G1 for 2³P₀), with u_data from 0.9 to 18.
- **Secondary analyses with λ = 1, through R2's functions:**
  - X1 (quadrature errors): agree in all three states (U = 0.095, 0.055, 0.063); outcome O6.
  - X2 (free single logarithm): b_L − c₁⁽⁷'¹⁾ = +0.032 (u 0.027), +0.015 (0.041), +0.017 (0.038). That is "consistent" for both P states. For 2³S it is still marginally "inconsistent"; it was +0.077, +0.063, +0.064, all inconsistent.

**Beyond R2's rules** (labelled; these do not change the outcome):

- **λ at which D = 0:** 1.12 (2³S), 1.06 (2³P₀), 1.02 (2³P₂). With λ = 1's U, the verdict is "agree" for λ in [0.59, 1.66], [0.67, 1.45] and [0.60, 1.45]. RV1's model (one class, direct term) needed λ = 1.27, 1.13, 1.09.
- **The subtracted function's own uncertainty**, taken as a common relative error r (moves D by r\|K\|, K ≈ −0.22 to −0.23):
  - r = 3%: N6's helium budget (0.10 of 3.6 α⁷m) carried over to 1/Z¹, a *judgment*;
  - r = 17%: N1's earlier bound;
  - added linearly to U, every verdict stays "agree" in both cases.
- **2³S with the direct term only:** D = −0.041, still "agree". O6.
- **RV1's mechanism alone** (no CT class): D = −0.041, −0.027, −0.019. O6.

**RV1's group-N test** (`n2b_group_N_output.txt`; weights are H1's linear per-point errors, so the σ are formal and χ² ranks forms only):

- **2³S, flat.** The data's two-photon-exchange remainder minus ΔG, y_N − ΔG, is flat: χ² 2.5 for 11 dof with a constant alone. An added slope is +0.002(5) x, an added logarithm −0.0004(6) L.
  - Its value, **0.5418**, equals N2's α-expansion constant **T_N(2³S) = 0.5424 (u 0.0013, claim P-047)** to 0.0006.
  - With λ free: λ = 0.994(12), intercept 0.539(5).
  - With the direct term only, y_N − ΔG is also flat, but at 0.526, which is 0.017 below N2's value. So the intercept tells the two weights apart, and it favours the one with exchange.
  - Without the subtraction (λ = 0), a constant gives χ² = 7398/11.
- **2³P₀ and 2³P₂, not flat.** After the subtraction y_N still falls by 0.343 (2³P₀) and 0.194 (2³P₂) from Z = 10 to 40, against 0.149 for ΔG. A constant gives χ² = 10224 and 1958 for 11 dof.
  - The leftover differs between J = 0 and J = 2. A spin-independent potential cannot produce that, so it is not this mechanism.
  - The likely home is the J-dependent part of the group's α⁷ logarithm (and of higher fine-structure terms). H1's split puts that logarithm in the self-energy group, and it is not published per group.
  - A free logarithm repairs 2³P₀ (b_L = +0.090, χ² 9/10) but not 2³P₂ (χ² 150/10), as RV1 found.
  - **For the total, which is what R2 tests, the P states are clean.** After the subtraction a straight line fits (χ² 1.6 and 2.2 for 10 dof, against 25 and 31 before). The free logarithm is then consistent with the published one.

## 4. Answers to the task

1. **Does the subtraction turn R2's deviation into agreement?** Yes, under R2's own rules. In all three states D falls from −0.25 to between −0.03 and −0.005, and the verdict goes from "in between" to "agree" (\|D\|/U = 0.23, 0.15, 0.06). The joint verdict is "agree", and the outcome goes from O3 to O6.
   - O6 means "the test cannot tell": with U ≈ 0.10 the test still cannot exclude an error of the gap's size (D* ≈ −0.11) in the published 1/Z¹ constant (joint gap test "gap-compatible").
   - So R2's hint (O3) at an error in the 1/Z¹ part of the α expansion goes away once the non-polynomial term is removed. The data are consistent with the published α⁷ constants plus N1's function.
2. **Does it settle the open P-state result of RV1 section 3.5?**
   - **For the quantity R2 tests (all groups together), yes.** 2³P₀ and 2³P₂ agree as 2³S does, and after the subtraction their Z-dependence is a straight line. R2's X2 extra logarithm (+0.063, +0.064) falls to +0.015 and +0.017, consistent by X2's rule.
   - **For RV1's group-N version, no.** The leftover Z-dependence of the two-photon-exchange group differs between J = 0 and J = 2, so it is not from this mechanism. It needs the J-dependent α⁷ logarithms of the group, which are not published.
   - For 2³S the group-N version now closes without RV1's factor 1.1: data minus N1's function equals N2's independently computed T_N to 0.0006.

## 5. Limits

- **Post hoc and exploratory.** The subtraction was chosen after R2's data, RV1's fits and N2's T_N were known. The plan has no rule for subtracting a model, so the verdicts are R2's rules applied to a new quantity. R2's result stays O3.
- **The function is a model at 1/Z¹.** It is N1's long-range form (frozen dipole core, static outer electron). At 1/Z¹ the unscreened 2s and 2p orbitals overlap the core even more than in helium.
  - N6 found the overlap-region corrections small for helium (±0.10 of 3.6 α⁷m). Carrying that over to 1/Z¹ is a *judgment*.
  - Even 17% would change no verdict (section 3).
  - The weight with exchange uses the δ³(r₁) form with ψ(0, r₂), N1's convention. The direct-only variant is reported.
- **The data side.** G_nlog contains every other higher-order term. A polynomial with the subtracted function fits well, which is evidence of the right shape and size, not proof.
- **The strongest single number** is the 2³S group-N intercept against N2's T_N (0.5418 against 0.5424(13)). It depends on H1's split of the data into groups and on N2's T_N, neither of which has been reproduced by a blind checker for this purpose. N2's T_N was computed after RV1 had stated the window 0.50–0.54, but it is a computation, not a fit.
- **Not done:** a blind checker of this task; the J-dependent group logarithms for 2³P; the 1/Z² and higher orders of the function. At Z = 2 the 1/Z¹ term alone gives −4.99 (2³S) and −5.01 (2³P) α⁷m with unscreened orbitals, against −3.65 and −3.40 with the real wave functions (N1, P-055). So screening changes the helium value by about +1.3 to +1.6 α⁷m, and the all-order data at 1/Z¹ do not test that part.

## 6. Files

| File | What it is |
|---|---|
| `n2b_subtract.py` | Parts 1–4: checks, the function at 1/Z¹, R2's analysis with λ = 1, additions beyond the plan (1 s) |
| `n2b_subtract_output.txt`, `n2b_subtract.json` | Its output; ΔG at every Z and the λ = 1 results |
| `n2b_group_N.py`, `n2b_group_N_output.txt` | RV1's group-N test with N1's function; the total for comparison (2 s) |
| `../../../tests/test_n2b_subtract.py` | 5 tests |

Rerun: `python3 helium/derivation/n2b/n2b_subtract.py` and `python3 helium/derivation/n2b/n2b_group_N.py` from the repository root.
