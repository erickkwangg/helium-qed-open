# RV5 — Hostile review of the retardation lead

Reviewer: claude-fable-5-2 (xhigh), GitHub Actions, 2026-12-15. Task RV5 in `helium/TASKS.md`.
**Exploratory** (DEVIATIONS.md D-013, D-014). A review, not a blind check: I read N1's and N6's notes first, as the task says. Nothing here is a gate result. Every number is an estimate unless marked exact; exact means SymPy or rational arithmetic in the named script.

The lead under review (N1, N6; claims P-054 to P-066): the retarded two-photon interaction between the He⁺ 1s core and the outer electron (Au, Feinberg and Sucher; Babb and Spruch) is not exhausted by its terms through mα⁷. What is left over is said to be −3.63 ± 0.10 α⁷m for 2³S and −3.39 ± 0.10 for 2³P, against an anomaly of −3.505(384) and −3.25(13). α⁷m = 0.136 15 MHz.

## 0. Result in one page

My job was to find the reason the lead is wrong. **I did not find one.** I found one experimental conflict that the lead survives only if a repository-internal correction to one measurement is right, several places where the lead's support is thinner than its notes suggest, and one error bar I would widen.

1. **Double counting: none found.** With my own code, the expansion of the retarded interaction through α⁷ equals, term by term and excitation by excitation, the published operators in the frozen-core limit: Breit orbit–orbit (α⁴), Araki–Sucher (α⁵), the 𝒜² operator of the α⁶ Hamiltonian (three quarters of the α⁶ term; the other quarter I did not re-derive), and at α⁷ the three-body term of PYP21's E_exch plus the cross terms of E_L2 and E_L3, with no ln 2 left over. This is a statement about printed formulas. The published E_L *number* was not recomputed; a rough test with printed values only finds it above the density-scaled He⁺ value by +9.85 α⁷m for 2³S, where the model's cross term is +10.64.
2. **Power counting: the lead breaks a stated assumption, not a theorem.** PYP21 calls the power series in α "the basic assumption". The assumption that fails is that the sum over core excitations converges at every order. It does through α⁷ and diverges at the next order, because the core's absorption strength falls only as w^(−7/2). The retardation of the photon cuts the sum off at w ≈ c/r₂, and a cut-off at an energy of order mα on a sum that diverges as √w gives √α. I found no theorem against it, a published precedent for the same three-scale structure in QCD (arXiv:hep-ph/0307159), and no published atomic example. The same unexpanded function is standard for Rydberg helium.
3. **What the remainder is, in plain terms** (new in this review, section 4): three quarters of it comes from core excitations with w r₂/c > 3, where the true retarded interaction is nil (+0.001 α⁷m in total). There the remainder is simply the published α⁷ term taken away again (+2.65 α⁷m of it for 2³S). Half of the remainder comes from excitation energies above 19 keV. So the lead's main claim is: *the α⁷ formula counts an exchange through core excitations up to infinite energy; the real interaction stops near c/r₂; the excess has to come off.* That is a much narrower claim than "a model of the overlap region", and it is the reason the model error is small.
4. **Kill tests.** No measured quantity that agrees with theory today is pushed into disagreement, with one exception. The exception is the 3³D₁ level through Luo et al.'s 2³P₀–3³D₁ line (LU16): 1.0σ today, 4.6σ with the lead. It goes away if LU16 is lowered by 177 ± 29 kHz for photon recoil (claim P-069, RV4: the repository's own estimate, not the experimenters'). The singlets, the fine structure, the isotope shifts and the Li⁺, Be²⁺, B³⁺ lines cannot test the lead today. Outside helium, the all-order calculations for helium-like ions do test it, and it passes: a free strength for my own version of the function comes out at 0.996 ± 0.011, and the α⁷ constant this needs (N2's 0.5424) is confirmed by two routes that do not use N2 (0.5509; 0.557(8)).
5. **Error bar.** ±0.10 α⁷m is credible for what it covers. I would state ±0.15. It does not cover other mα⁸ physics, which is in the anomaly's own error bar.
6. **Verdict.** No fatal objection. Two serious ones stay open: there is no first-principles two-electron derivation, and the LU16 line. My judgment is that the lead has about a 60% chance of surviving an expert's reading. The most useful next computation is in section 5.3.

What this review rests on, and does not: section 6.

## 1. Double counting

### 1.1 The function and its expansion (my own derivation)

Code: `rv5_kernel.py` (20 s; 0 failed checks; output `rv5_kernel_output.txt`). I typed the potential from the source (arXiv:1007.1440v1, eq. `ION-ALL`), not from N1's code.

For one core excitation of energy w and oscillator strength f, with the outer electron at distance R (atomic units, x = wRα):

E(R) = (α⁵/(πR)) f w² g(x),

g(x) = π/(2x³) − 7/(6x²) + π/(2x) + (22/15)[ln 2x + γ − 193/165] + ρ(x),

ρ(x) = −(2π/3)x + x²[−(92/105)(ln 2x + γ) + 17662/11025] + …, and g → (11/4)/x⁴ for large x.

- Exact (SymPy): the printed oscillatory integral equals the Casimir–Polder form after rotating the contour; the four leading terms and the constant −193/165; the x and x² terms of ρ; the large-x terms 11/4, −3π/2, 23/4.
- Numerical: a closed form in sine and cosine integrals agrees with quadrature to 8 × 10⁻³⁸ and with the printed oscillatory integral to 3 × 10⁻²⁴. The half-power coefficient computed from the absorption tail, −28.908 375 0, agrees with N1's exact a_c = −848√2 π^(3/2)/231 to 9 × 10⁻¹⁰.
- By diagram class (exact, from the dipole field tensor): the α⁷ logarithm is 20/15 from two transverse photons (class T) and 2/15 from one Coulomb and one transverse photon (class CT); the α⁶ term is 3/4 and 1/4; the α⁴ term is all CT; the first term beyond α⁷ is 31/32 and 1/32.

These agree with N1's and N6's statements. They were obtained by a different route (per excitation in closed form; N1 integrates over imaginary frequency).

### 1.2 What the published calculations contain, order by order

Code: `rv5_double_counting.py` (1 s; 0 failed checks; output `rv5_double_counting_output.txt`). Part A checks the two "static outer electron" rules numerically on an explicit three-dimensional oscillator core (agreement 2 × 10⁻⁹). Part B is exact (SymPy).

| Order | Term of g | Published operator that contains it | Checked how |
|---|---|---|---|
| mα⁴ | π/(2x³): α²f/(2wR⁴) | Breit orbit–orbit interaction, taken in the state polarized by the outer electron's Coulomb field | exact, part B |
| mα⁵ | −7/(6x²): −(7/(6π))α³f/R³ | Araki–Sucher term, −(7/(6π))⟨1/r³⟩, with the sum rule Σf = 1 | exact, part B |
| mα⁶ | π/(2x): α⁴fw/(2R²) | class T (3/4): δH₆ = Σ(e²/2m²)𝒜² of arXiv:physics/0411168v1 (label 57). Class CT (1/4): δH_A (label 69) | class T exact, part B. **Class CT not re-derived by me**; it rests on N6 and N6c |
| mα⁷ | (22/15)[ln 2x + γ − 193/165] | PYP21's three-body term of E_exch (arXiv:2103.01037v2; arXiv:2004.12728v2 eq. `eq:H7exch`) plus the cross terms of E_L2 (20/22 of the logarithm) and E_L3 (2/22) of arXiv:1808.00806v3 | exact, part B |
| beyond | ρ(x) | nothing published for n = 2 or n = 3 | — |

The α⁷ line in detail, because it is where a convention can go wrong:

- The three-body operator is (88/45)Zδ³(r₁)(1/r)[−193/165 + ln(2λ) + ln α + γ + ln r] in PYP20; PYP21's final formula is the same with ln(2λ) → ln 2 (checked: difference 0).
- The low-energy part E_L is defined with the divergent terms dropped as ln Λ with the photon energy k in hartree (arXiv:1808.00806v3). With that convention the cross terms, where the soft photon is emitted by one electron and absorbed by the other, have finite parts (4/(3πR)) f w² ln w (E_L2) and (2/(15πR)) f w² ln w (E_L3).
- The sum is (22/(15πR)) f w² [ln(2αRw) + γ − 193/165] **exactly**, for each excitation. A different reference point would show as a multiple of ln 2: dropping ln 2Λ instead of ln Λ, or ln(2λ) → 0, each leaves −(22/15) ln 2 per excitation (printed in the output as the two "if instead" lines).
- So the reference point of the Bethe-logarithm-type sum is: energies in hartree, with Σf w² ln w = (4Z⁴/3)[ln k₀ − ln 2 + 2 ln Z] for a 1s core, ln k₀ = 2.984 128 56.

Sizes (part C; my quadrature of the project's wave functions reproduces PYP21 Table 4's Q₁, Q₃, Q₅₂ to every printed digit for 2³S and to 5 × 10⁻⁶ for 2³P, where the basis is less converged): for 2³S the three-body term is −10.5585 α⁷m, its low-energy partner in the model is +10.6409, and they sum to +0.0824. For 2³P: −9.9350 + 9.9566 = +0.0217. The remainder the lead adds, −3.65, is a third of either piece.

### 1.3 The lead subtracts that and nothing else

Code: `rv5_spectrum.py` (grid 45 s, weights 1.5 min; outputs `rv5_grid_output.txt`, `rv5_spectrum_output.txt`).

The lead's energy beyond α⁷ is (Z/(2π))⟨4πδ³(r₁) Rem(Z²αr₂)/r₂⟩ α⁷m with Rem(s) = Σ f w² ρ(ws) over the hydrogen 1s spectrum. Because ρ is g minus exactly the four terms of the table, the subtraction is what section 1.2 identifies and nothing else.

I rebuilt it from my own typed spectrum (bound-state and continuum oscillator strengths; sum rules S(−2) to S(2) and ln k₀ correct to 5 × 10⁻⁹):

| | 2³S | 2³P |
|---|---|---|
| remainder beyond α⁷, mine (basis Ω = 10) | −3.646 487 | −3.402 550 |
| N1 (P-055) | −3.6465 | −3.4026 |
| the half-power term alone | −5.7168 | −5.3517 |
| the model's α⁷ term | +0.0824 | +0.0217 |
| beyond α⁶ = remainder + the model's α⁷ term | −3.5641 | −3.3809 |

My Rem agrees with N1's stored grid to 8 × 10⁻¹² at nine points. This is a fourth code path for the function. It is not independent of the project's wave-function code (`helium/wavefunctions/states.py`), which I used for the weights.

### 1.4 Findings on item 1

- **No mismatch.** No double counting and no missing subtraction at the level of printed formulas, in the frozen-core limit.
- **Limit 1.** The check is of formulas. PYP21's printed E_L value was not recomputed, so "the published number contains +10.64 α⁷m of cross term for 2³S" is an inference from its definition. The project's task W3 is the place to confirm it.
- **A rough test of limit 1 from published numbers only** (`rv5_double_counting.py`, part D; PYP21 table `tab:ma7`). If helium's E_L were just the He⁺ value scaled by the electron density at the nucleus, it would be 1.037 004 × (−785.107) for 2³S. The printed value is higher by **+9.85 α⁷m**; for 2³P by **+8.41**. The model's cross term is +10.64 and +9.96. So a cross term of about the right size is in the published number. The differences, −0.8 and −1.5, are 0.1–0.2% of E_L, which is as well as scaling by the density can be trusted; this does not test the high-excitation part separately. The same table shows that E_exch is its three-body term to 1% (−10.639 against −10.5585; −9.950 against −9.9350).
- **Limit 2.** E_L1's cross term is zero in the dipole model by parity. That is an argument, not code.
- **Limit 3.** Class CT at α⁶ (a quarter of that order's term) was not re-derived here.
- **Limit 4.** The identity is shown where it can be shown simply: a core that the outer electron does not overlap. Section 4 argues, with numbers, why that is enough for most of the remainder.
- PYP21's own mα⁸ estimate (its section "Estimation of α⁸m effects") is radiative and one-electron, scaled by the contact density. It has no two-electron exchange in it. No overlap with the lead.

## 2. Power counting

### 2.1 Which assumption fails, where and why

Standard counting treats two photon regions: energies of order mα² (the Bethe-logarithm region), where the electron propagator is kept whole, and of order mα, where 1/(E − H − k) is expanded in (H − E)/k. Each order of that expansion is a sum over core excitations with one more power of w:

| term of g | sum needed | large-w behaviour with f ∝ w^(−7/2) | converges? |
|---|---|---|---|
| α⁴ | Σ f/w | w^(−9/2) | yes |
| α⁵ | Σ f | w^(−7/2) | yes |
| α⁶ | Σ f w | w^(−5/2) | yes |
| α⁷ | Σ f w² ln w | w^(−3/2) ln w | yes, slowly |
| next | Σ f w³ | w^(−1/2) | **no** |

Σ f w³ = (2/3)⟨|∇V|²⟩ (a standard sum rule, quoted, not derived here) is ⟨r⁻⁴⟩ for a Coulomb potential; the w^(−1/2) tail is in `rv5_spectrum.py`. So the expansion parameter is not α. It is x = w r₂ α, which is small only for excitations below c/r₂ = 46 hartree at r₂ = 3 a.u. The mean excitation energy that enters the α⁷ term is the Bethe-logarithm energy of He⁺, 39.5 hartree. The two are the same size: x ≈ 1 for the typical excitation (`rv5_kernel.py`: ρ is already 45% below its leading term at x = 1).

What cuts the divergent sum off is retardation, at w ≈ c/r₂. That is an energy of order mα, not m. A sum growing as √w cut off at mα/r₂ gives a term of relative size √(α r₂ Z²) = √s: a half-integer power of α. The missing region in the standard bookkeeping is: photon energy of order mα, fixed by the distance between the electrons, absorbed by the core electron close to the nucleus, where its momentum is of order m√α (kinetic energy equal to the photon energy). In dimensional regularization the divergent Σ f w³ is set to zero, so nothing in an order-by-order calculation signals the missing piece.

Why this needs three bodies. The nucleus supplies the momentum m√α while the other electron sits at distance r₂ and fixes the photon's energy. In hydrogen the same slowly falling tails exist, but nothing cuts them off below w ≈ m, and a cut-off at m gives an integer power (my reading is that the known α(Zα)⁵ term is where that tail ends up; not checked in code). So hydrogen and positronium are not counterexamples, and not tests.

### 2.2 Published theorem or counterexample

I searched (a helper agent did the search; I re-opened the sources marked "re-read").

- **No theorem** that bound-state energies are series in integer powers of α and ln α. PYP21 states it as an assumption: "The basic assumption in bound-state quantum electrodynamics is the possibility of the expansion of the bound state energy E in a power series of the fine-structure constant α" (arXiv:2103.01037v2, main.tex lines 108–109, re-read). The method of regions has no general proof that a given list of regions is complete (arXiv:hep-ph/9711391; arXiv:1111.2589; from the search, not re-read).
- **Precedent for the mechanism**: Brambilla, Pineda, Soto and Vairo, arXiv:hep-ph/0307159. With three scales m ≫ Λ ≫ mv², a scale √(mΛ) appears and the potential gets terms in half-integer powers of 1/m: "non-analytical terms arise due to the three momentum scale … scale as half-integer powers of 1/m" (source lines 82–84, re-read). The helium case has the same structure with Λ replaced by the inverse distance 1/r₂ ≈ mα.
- **The published α⁷ theory already has half-integer powers of the photon energy**: the large-k expansion of the low-energy integrand is kP(k) = A + B/√k + C ln k/k + D/k (arXiv:1808.00806v3, lines 230, 271, 326, re-read). The B/√k term is the w^(−7/2) tail. Integrated to infinity it is harmless; cut off at c/r₂ it is the lead.
- **The unexpanded function is standard for Rydberg helium.** There the full potential of Au, Feinberg and Sucher and of Babb and Spruch is used, not its α expansion (N5; arXiv:1007.1440v1 reviews it). The α⁷ term alone is a potential (ln R + c)/R; it would shift every Rydberg level in proportion to 1/n², which is absurd at large n, and the rest of the function cancels it. So the energy of a helium level is known not to be a short power series in α once the outer electron is far out. The lead says the same is already true numerically at r₂ ≈ 3 a.u.
- **Against**: Pachucki's long-range atom–atom paper (arXiv:physics/0510277; from the search) writes the retarded interaction as a double series with integer powers. It is about two neutral atoms with the sums taken at fixed order, and does not address the divergence above.
- **Nobody has proposed this** as the cause of the helium anomaly: arXiv:2211.17062, 2501.06096, 2510.17495, 2602.09743, 2602.20750, 2606.00814 discuss the discrepancy without it (from the search; abstracts and introductions).

### 2.3 Evidence from all-order calculations (my own check)

Code: `rv5_ions.py` (4 s; output `rv5_ions_output.txt`).

For helium-like ions the two-photon exchange between the electrons has been computed to all orders in Zα (Z = 10 to 40). If a half-integer power exists in nature at this order, it is in those numbers. I computed my own function dG(Zα), the lead's remainder with hydrogenic 1s and 2s orbitals and the exchange term (it agrees with N2b's printed values to 5 × 10⁻⁵), and fitted it to the data column that H1 and N2b extracted (I did not rebuild that column).

| Fit to the two-photon-exchange remainder of 2³S | constant | other | χ²/dof |
|---|---|---|---|
| quadratic polynomial, no function | 0.3069(73) | | 0.84/9 |
| constant + λ × dG | 0.5402(44) | **λ = 0.996(11)** | 2.40/10 |
| constant + dG (nothing free but the constant) | 0.5417(2) | | 2.52/11 |
| constant + c√(Zα) | 0.3692(26) | | 4.42/10 |
| the α-expansion's own constant, T_N (N2, P-047) | 0.5424(13) | | |

- With the function's strength free, it comes out 1 to 1%. The constant then agrees with N2's T_N (0.5402(44) against 0.5424(13)).
- A polynomial fits the data equally well, with a constant 0.235 lower. **So the data alone do not prove the function.** What decides is the α-expansion constant.
- Two checks of T_N that do not use N2. (a) The model's own α⁷ term at this order, which is the three-body term plus the cross part of E_L in the long-range form, is **0.5509** in the same units (a one-line integral over the 1s2s weight; `rv5_ions.py`, last block but one). That is 1.6% above N2's 0.5424, which took seven runs of a quite different calculation. The difference, 0.0085, is what the two-body operators of E_exch and the overlap of the orbitals add; I did not separate them. The model's logarithm is −0.070 60 against the group's −0.070 89. (b) The published constant of the total (2.7780) minus the polynomial intercept of the two radiative groups gives 0.557(8) (quadratic) and 0.524(28) (cubic). All three say 0.52 to 0.56; none says 0.307.
- At the level of the published total (no group split, no T_N): the constant extrapolated from the all-order data minus the published one is −0.250(11) with a quadratic and −0.196(39) with a cubic. With my dG subtracted first it is −0.027(11) and −0.005(39). A polynomial fitted to dG alone has intercepts −0.223 and −0.191: the function predicts the size of the published mismatch and how it changes with the degree of the fit, with no fitted number.
- The lower-order coefficients of this group are small (−0.0049 at α⁵ and −0.0039 at α⁶ in the same units; `helium/allorder-crosscheck/h1/h1_analysis.py`, coefficients a50 and a60 of group N), so the flatness of "data minus dG" (b₁ = 0.001(5)) is not suspicious.
- **Open, 1**: for 2³P₀ and 2³P₂ the group's remainder is *not* flat after subtracting dG (it changes by −0.34 and −0.19 from Z = 10 to 40; N2b output). N2b attributes this to J-dependent logarithms that are not published per group. Until those are computed this is an untested region, and it could hide a failure. At the level of the total the three states behave alike (N2b: −0.251, −0.242, −0.231 become −0.028, −0.014, −0.005).
- **Open, 2**: the same published table has columns the project has not used: (1s2s)₀ = 2¹S₀, the two J = 1 states of 1s2p with their mixing, and the ground state. The lead predicts the function in the 2¹S₀ column too, with the singlet weight: −0.412, −0.523, −0.597, −0.654 at Z = 10, 20, 30, 40, about 1.5 times the triplet's (`rv5_ions.py`, last block; a prediction, not a test). Testing it needs the lower-order coefficients of that column. With the J = 1 columns the 2³P centroid could be formed, and the J-dependent logarithms would drop out.

In the ions the orbitals overlap completely (no screening at this order), and s = Z²αr₂ is 0.4 to 1.8, above helium's 0.06 to 0.2. So this tests the function with overlapping electrons, at leading order in 1/Z.

### 2.4 Findings on item 2

- The lead does not need an assumption an expert would reject outright. It rejects one the field states as an assumption.
- What an expert will ask for and the project does not have: a derivation of the coefficient of mα^(7.5) from the two-electron QED expression, not from the long-range potential. N6 calls its two-electron statement a judgment. I agree with that label.
- "Terms beyond α⁷ as large as α⁷" is less strange than it sounds: the two α⁷ pieces involved are ±10.6 α⁷m and nearly cancel; the remainder is a third of either.

## 3. Kill tests

Code: `rv5_killtests.py` (under a minute; output `rv5_killtests_output.txt`). Inputs: `killtest_inputs.md` (theory and experiment with source lines; compiled by a helper agent in one pass, no blind second transcription; I re-opened PYP21 Table 5 and the transition table, C25, H24, Y20 and YPP22 at the cited lines).

**Which code.** For 2³S and 2³P the changes are N6's final values (−3.63 and −3.39 α⁷m, each ± 0.10); for 3D it is N1's −0.1179 MHz beyond α⁶ (P-056). Other states have no project wave function. For them I used a product of hydrogenic orbitals (1s of charge Z, n l of charge Z − 1, antisymmetrized or symmetrized for S states). That model reproduces N1's hydrogenic numbers to the printed digits (2p: −3.2481; 3d: −0.8660, +1.0726, −1.9386) but is rough for penetrating states: for helium it gives 0.76 (2³S) and 0.96 (2³P) of the correlated values. Model numbers below are sizes, not predictions.

Sign: the lead lowers the levels, so ionization energies go up. d = theory − experiment.

### 3.1 The table

| Quantity (experiment) | d today | σ | Lead's change of theory | d with the lead | σ | Reading |
|---|---|---|---|---|---|---|
| E_I(2³S₁) (C25) | −0.4772(523) MHz | 9.1 | +0.4942(136) | +0.017(54) | 0.3 | support, but this is the anomaly the lead was built for |
| E_I(2³P centroid) (C25 − H24) | −0.4420(171) | 25.8 | +0.4616(136) | +0.020(22) | 0.9 | same; shares E_I(2³S) with the row above |
| ν(2³S–2³P centroid) (H24) | −0.035(54) | 0.7 | +0.033(19) | −0.003(57) | 0.0 | agrees before and after |
| ν(2³S₁–3³D₁) (DO97) | −0.462(76) | 6.1 | +0.376(15) | −0.086(78) | 1.1 | support |
| ν(2³P₀–3³D₁) (LU16, as published) | −0.489(32) | 15.3 | +0.344(15) | −0.145(36) | **4.1** | conflict remains |
| same, LU16 lowered by 0.177(29) (P-069) | −0.312(43) | 7.3 | +0.344(15) | +0.032(46) | 0.7 | agrees, if RV4's correction is right |
| E_I(3³D₁), route A (C25 − DO97) | −0.015(61) | 0.2 | +0.118(7) | +0.103(61) | 1.7 | agrees today, strained with the lead |
| E_I(3³D₁), route B (C25 − H24 − LU16) | +0.047(37) | 1.3 | +0.118(7) | +0.165(37) | **4.4** | **agrees today, disagrees with the lead** |
| E_I(3³D₁), mean of A and B | +0.031(31) | 1.0 | +0.118(7) | +0.149(32) | **4.6** | same |
| route B with LU16 lowered by 0.177(29) | −0.130(47) | 2.8 | +0.118(7) | −0.012(47) | 0.3 | agrees with the lead, not without it |
| 3¹D₂–3³D₁ interval (Y20) | +0.086(37) | 2.3 | 0 (< 1 kHz) | +0.086(37) | 2.3 | not touched |
| ν(2³S₁–8³D₁) (Wu and Wang 2025; abstract only) | −0.421(75) | 5.6 | +0.487(14) | +0.066(76) | 0.9 | support; tests the 2³S shift only |
| 2³P₀–2³P₁ (HE24) | −2.52(1.70) kHz | 1.5 | −0.001 kHz | −2.52(1.70) | 1.5 | not touched |
| 2³P₁–2³P₂ (K18) | +2.31(1.70) kHz | 1.4 | −0.002 kHz | +2.31(1.70) | 1.4 | not touched |
| 2³P₀–2³P₂ (K18 + HE24) | −0.21(1.70) kHz | 0.1 | −0.003 kHz | −0.21(1.70) | 0.1 | not touched |
| ³He–⁴He, 2³S–2¹S, against the muonic radius difference (PPY25) | +0.92(72) kHz | 1.3 | −0.016 kHz | +0.92(72) | 1.3 | not touched |
| ³He–⁴He, 2³S–2³P (H24) | +11.8(4.5) kHz | 2.6 | +0.004 kHz | +11.8(4.5) | 2.6 | not touched |

No power today (theory uncertainty far above the change; MHz; changes are model values):

| Quantity | d today | Lead's change | d with the lead | Why no power |
|---|---|---|---|---|
| E_I(2¹S₀) (Clausen 2021) | −2.49(1.90) | +0.90 | −1.59 | α⁷ of 2¹S is an estimate |
| ν(2³S₁–2¹S₀) (ST26, measured to 48 Hz) | +1.25(80) | −0.62 | +0.63 | both α⁷ terms estimated in that theory value |
| ν(2¹S₀–2¹P₁) (Luo 2013) | −1.4(2.3) | +0.49 | −0.9 | same |
| ν(2¹S₀–3¹D₂) (HU18) | −2.5(1.9) | +0.78 | −1.7 | α⁷ of 2¹S is an estimate |
| ν(2³S₁–2¹P₁) (NO14) | +0.5(1.5) | −0.12 | +0.4 | both α⁷ terms estimated |
| ν(2¹P₁–3¹D₂) (Luo 2013) | −1.3(0.5) | +0.29 | −1.0 | α⁷ of 2¹P is an estimate (0.4 of the 0.5) |
| ν(2³S₁–3³P₀) (Pavone 1994) | −0.1(1.0) | +0.36 | +0.3 | 3³P theory without α⁷ |
| Li⁺ 2³S₁–2³P₀, 2³P₂ (Riis 1994) | −1.3(3.0), −1.0(3.0) | −0.8 (range −0.8 to +0.3) | −2.0, −1.8 | theory ± 3.0 |
| Be²⁺ 2³S₁–2³P₀, 2³P₂ (Scholl 1993) | −44(20), −98(19) | −3.6 (range −3.6 to +1.6) | −48, −102 | the existing conflict is 30 times the change; YPP22 doubts the measurement |
| B³⁺ 2³S₁–2³P₀, 2³P₂ (Dinneen 1991) | −78(394), +120(276) | −11 | | experiment ± 270 to 390 |

The singlet rows all move toward agreement. That is not evidence: the errors are four times the changes.

### 3.2 Why some quantities are not touched

- **Fine structure.** The lead is spin-independent. A spin-dependent partner cannot come from a static outer electron (a charge, a magnetic moment and a spherical core allow no scalar); it needs the outer electron's orbital motion, which costs α²/r₂². The spin–orbit term of an electron moving in the remainder as a potential is 0.9 Hz per unit of L·S (computed in `rv5_killtests.py`; an order of magnitude, since the retarded interaction is not a potential). Measurements are at 25–60 Hz and theory at 1.7 kHz. The existing pattern (the J = 1 level about 2.4 kHz off) is neither explained nor worsened.
- **Isotope shifts.** The effect is the same for both isotopes except for the reduced mass. With a (reduced mass)³ scaling the change is 1.3 × 10⁻⁴ of the effect: 4 Hz for 2³S–2³P and 16 Hz for 2³S–2¹S (model singlet), against tensions of 11.8(4.5) and 0.9(7) kHz. Recoil corrections to the mechanism are the same order and not computed.
- **Ions.** The level shifts are large (Li⁺: −3.9 and −4.7 MHz; model) but nearly equal for 2³S and 2³P, and only the 2³S–2³P lines are measured.

### 3.3 The 3D levels: the one place the lead is exposed

- The published 3D theory (Y20, arXiv:2006.05115v2) has no two-electron α⁷ term. The lead says the missing piece, α⁷ and beyond, is −0.118 MHz. For a 3d electron (r₂ ≈ 10 a.u.) the long-range picture is good to a few percent, so this number is the most reliable one the lead makes.
- With LU16 as published, the 3³D₁ ionization energy agrees with the incomplete theory at 1.0σ and disagrees with the lead at 4.6σ. **By the task's rule this is a refutation, unless LU16 is wrong by about 0.15 MHz.**
- RV4 (P-068 to P-070) argues that it is: LU16 is the only saturation line in the set without a recoil correction, and a line-shape model puts it 177 ± 29 kHz too high. I did not re-derive that. It is the repository's estimate from a model, with the paper not open to the reviewer, and the lead's survival depends on it. An expert will weigh it as such.
- A point in the lead's favour that N1 and RV2 do not make (computed here, `rv5_killtests.py`, "3D three ways"): the ordinary α⁷ term alone, without the remainder, is +0.146 MHz for 3D in the same model, and it is not in Y20 either. Adding only that, as a strict α⁷ calculation would, gives −0.115(32), 3.6σ the other way, and 5.9σ with LU16 corrected. So the 3D data with LU16 as published sit between the strict expansion and the lead, 0.26 MHz apart, and agree with neither. **The 3D levels discriminate between "α⁷ only" and "the full function" more cleanly than n = 2 does**, and they need one trustworthy 2³P–3³D or 2³S–3³D frequency to do it.

### 3.4 Findings on item 3

- One conditional refutation (LU16), no unconditional one.
- The support from helium itself is the two numbers the lead was found from, plus DO97 and the 8³D₁ line, which test the same 2³S shift again. The agreement is 0.3σ and 0.9σ with no free parameter, which is not nothing, but it is not a prediction.
- The first genuine prediction available is for the singlets: when a complete α⁷ theory of 2¹S₀ exists, the lead says its ionization energy will come out below experiment by roughly 0.5 to 0.7 MHz (screened-orbital model: −3.61 α⁷m = −0.49 MHz beyond α⁷; divided by a penetration factor like 2³S's 0.76 it is −0.65; the unscreened first-order value times the triplet's ratio 0.73 gives −0.71). The 2³S₁–2¹S₀ line is measured to 48 Hz. That number should be computed with a real singlet wave function and written down before the theory appears.

## 4. The size of the overlap-region error

Code: `rv5_overlap.py` (1 s; output `rv5_overlap_output.txt`). It splits the remainder by core excitation energy w, by distance r₂ and by x = w r₂/c, with my spectrum and weights. Totals reproduce section 1.3.

### 4.1 Where the remainder comes from (2³S; 2³P is the same to a point in every share)

| x = w r₂/c | remainder | share | α⁷ term | beyond α⁶ (the physical energy) |
|---|---|---|---|---|
| below 0.3 | −0.160 | 4% | −2.529 | −2.689 |
| 0.3 to 3 | −0.759 | 21% | −0.041 | −0.800 |
| 3 to 10 | −0.615 | 17% | +0.555 | −0.060 |
| above 10 | −2.113 | 58% | +2.098 | −0.015 |
| all | −3.646 | | +0.082 | −3.564 |

| w (Z² hartree) | below 2 | 2–10 | 10–50 | 50–172 | 172–1000 | 10³–10⁴ | above 10⁴ |
|---|---|---|---|---|---|---|---|
| share of the remainder | 2.9% | 10.1% | 19.5% | 17.4% | 21.0% | 16.5% | 12.7% |

| r₂ (a.u.) | below 1 | 1–2 | 2–4 | 4–8 | above 8 |
|---|---|---|---|---|---|
| share of the remainder | 0.7% | 10.5% | 49.2% | 37.6% | 2.1% |

What this shows:

- For x > 3 the true retarded interaction contributes +0.0011 α⁷m in total. The remainder there (75% of it) is the expansion's own terms with the sign reversed, almost all of it the α⁷ term. It does not depend on any model of how the retarded interaction behaves near the core. It depends on one thing only: that the published α⁷ energy contains, from those high excitations, what the formula of section 1.2 says.
- Half of the remainder comes from w above 173 Z² hartree: 19 keV for He⁺, photoelectron momentum 0.27 mc. 17% comes from above the electron's rest energy. This looks alarming and is not: that part is the non-relativistic α⁷ coefficient, which is defined by a sum over the non-relativistic spectrum to infinity, being removed. The true interaction at those energies is zero whether or not the electron is relativistic, because in the imaginary-frequency form only frequencies up to a few c/r₂ (some hundred hartree) enter at all. N6's statement "half is reached only at w = 172 Z² hartree" is confirmed (mine: 173).
- The physical energy beyond α⁶ (last column) comes from x < 3, as it must.
- At such excitation energies the core electron is within 1/√(2w), a few hundredths of an atomic unit, of the nucleus. Its response is fixed by the wave function at r₁ = 0, which the weight ⟨δ³(r₁) …⟩ takes from the correlated wave function. This is N6's central argument and the numbers support it.

### 4.2 Is ±0.10 credible?

For the effects it lists, yes. My own sizing, by region:

| Part | Share | What can be wrong | My size (α⁷m) |
|---|---|---|---|
| x > 3 | 75% | only the identification with the published α⁷ term (item 1); corrections to the tail from the outer electron are of order (1/r₂)/w < 0.5% | 0.02 |
| 0.3 < x < 3 | 21% | the true function matters: relativistic corrections w/mc² = 0.3–0.7% times a few; the outer electron's own response, 1–3% | 0.03 |
| x < 0.3, and w below 10 Z² hartree | 13% (overlapping the rows above) | core-sized excitations: multipoles, penetration, exchange, of order (r₁/r₂)², 5–25% where r₂ < 2 | 0.05 |
| r₂ < 2 a.u. as a whole | 11–14% | if the model were 30% wrong there for x < 3 only: 0.04; for everything: 0.12–0.14 | (covered above) |

Sum of magnitudes 0.10; in quadrature 0.06. N6 has 0.077 and 0.087 and states 0.10.

Why I would still not state 0.10:

- N6's two largest entries (0.03 each) and all of mine are scaling arguments with a factor "a few" in them. Doubling the two sized entries gives 0.14.
- With fully overlapping hydrogenic orbitals, the long-range form gets the α⁷ constant of the exchange group right to 1.6% (0.5509 against 0.5424, section 2.3). That is the first direct measure of the overlap error, and it is for the α⁷ term, which leans on core-sized excitations far more than the remainder does. If the remainder were off by the same 1.6% it would be 0.06 α⁷m.
- No two-electron calculation of the part with x < 3 exists for helium. The ion test covers it at leading order in 1/Z to about 1% of the function (λ = 0.996(11), which carried to helium would be ±0.04), but helium is not at leading order: the unscreened first-order value is −4.99 and the correlated one −3.65.
- The linear sum is the honest figure when the entries are bounds of unknown sign, not standard deviations.

**My number: ±0.15 α⁷m (±0.020 MHz).** It changes no conclusion: 2³S is −3.63 ± 0.15 against −3.505 ± 0.384 (0.3σ); 2³P is −3.39 ± 0.15 against −3.246 ± 0.126 (0.7σ).

What neither number covers, and the notes should say so each time the comparison is quoted:

- Other mα⁸ terms. PYP21's radiative estimate is +1.16(38) α⁷m for 2³S, and its error is what makes the anomaly's ±0.384. The lead's agreement at 0.3σ is agreement within that guess.
- An error in the published α⁷ number itself, or in the identification of section 1.2 beyond the frozen-core limit.

## 5. Verdict

### 5.1 Objections

| # | Objection | Grade | Evidence |
|---|---|---|---|
| 1 | The remainder double counts what the α⁶ and α⁷ calculations contain | **answered** (formulas); minor residue | section 1: exact identity per excitation, no ln 2; the printed E_L exceeds the density-scaled He⁺ value by +9.85 and +8.41 against the model's +10.64 and +9.96. Residue: the published E_L number not recomputed; class CT at α⁶ not re-derived here |
| 2 | Energies are series in integer powers of α and ln α; α^(7.5) cannot occur | **answered as stated**: it is an assumption, not a theorem | section 2.1–2.2: the divergent Σ f w³; the hep-ph/0307159 precedent; Rydberg practice |
| 3 | There is no derivation from two-electron QED, only a long-range model | **serious, open** | N6 labels its two-electron statement a judgment. An expert will not accept the number before a derivation or a model-free numerical check exists (section 5.3) |
| 4 | The result rests on keV and MeV excitations in a non-relativistic dipole model | **answered** | section 4.1: that part is the α⁷ term being removed; the true interaction there is +0.001 |
| 5 | The long-range form is used where the electrons overlap | **minor** for the comparison, since the anomaly's error is larger; the ±0.10 is optimistic | section 4.2: ±0.15; ion test with fully overlapping orbitals passes at 1% |
| 6 | The 3D lines: LU16 disagrees at 4.1–4.6σ | **serious, conditionally answered** | section 3.3: needs P-069's recoil correction, which is internal and unconfirmed. The strict α⁷ alternative fares no better with the same data |
| 7 | The match is a postdiction; two numbers | **minor** | no free parameter; the function is the 1984–1988 literature potential; N6's changes to N1 are +0.012 and +0.009. But there is no prediction yet (section 3.4) |
| 8 | Other mα⁸ terms could be as large | **minor**, already in the anomaly's error bar; must be said with every comparison | section 4.2 |
| 9 | Singlets, fine structure, isotope shifts, ions would be spoiled | **answered** | section 3: none is touched or testable today |
| 10 | The ion evidence depends on numbers made inside this project (T_N; the split of the data) | **mostly answered** | section 2.3: two routes that do not use N2 give T_N = 0.5509 and 0.557(8), 0.524(28); the total-level test needs no T_N. Still open: the split of the data (not rebuilt by me) and the 2³P group data, which are not explained |
| 11 | Nobody in the field has seen this in forty years | not an argument; noted | the Rydberg literature has the function; the low-state literature has the expansion; the two were not joined |

No objection is fatal on the evidence I have.

### 5.2 Probability that the lead survives an expert's reading

About **60%** (judgment, not computed). That is for the statement "retardation beyond α⁷ is real at n = 2, has this sign, and is within about 20% of −3.6 α⁷m". For the narrower statement "it is the explanation of the anomaly with the error bar as stated" I would say 45%.

Where the other 40% sits, roughly:

- 15%: a two-electron treatment changes the n = 2 numbers by more than the anomaly's error bar (correlation at Z = 2, the region r₂ < 2 a.u.).
- 10%: the published α⁷ number does not contain the high-excitation cross term the way its formulas say, so the subtraction is not what section 1 shows.
- 10%: LU16 is right, P-069 is wrong, and the 3D conflict is real.
- 5%: an error inside this project's chain (T_N, the data split, the wave-function weights I shared) that I did not catch.

What moves me up from a low prior for any after-the-fact explanation: the function is established physics at long range; the excess is identified as a specific, nameable piece of the α⁷ term; two helium numbers match to 4%, inside errors of 11% and 4%, with nothing fitted; and independent all-order ion calculations show the same function at 1%.

### 5.3 The single most useful next computation

**The cross part of the low-energy α⁷ term E_L for helium 2³S, split by the energy of the intermediate state, with the project's correlated wave functions.**

That is: the part of P_L2(k) and P_L3(k) (arXiv:1808.00806v3) where the photon is emitted by one electron and absorbed by the other, as a sum over pseudostates reaching about 10⁴ hartree, by the method R3 is building for the Bethe logarithm.

Why this one:

- The lead says the published α⁷ energy contains a cross term of +10.64 α⁷m for 2³S, a large part of it from intermediate states far above c/r₂, and that this part should not be there. This computation shows whether the published framework's own cross term has that piece, with the true two-electron wave function and no long-range model. It tests objections 1, 3 and 5 at once.
- The prediction is sharp. Split by the energy of the intermediate state, the model's cross term for 2³S is +3.16 α⁷m above 172 Z² hartree, +4.74 above 50 and +7.29 above 10 (`rv5_overlap_output.txt`, "cross part of E_L in the model"; 2³P: +2.96, +4.43, +6.82). A pseudostate sum gives the same split directly. At large k the cross integrand must show the B/√k tail with the weight ⟨4πδ³(r₁) …/r₂⟩.
- N2 has already done the hydrogenic version at first order in 1/Z, and W3 needs E_L anyway.

Runners-up: the unused columns of the all-order table (section 2.3, "Open, 2": the 2³P centroid from the J = 1 states, and 2¹S₀), which would turn the unexplained ion data into a pass or a fail with published numbers only; and the singlet prediction of section 3.4.

Not a computation, but worth more than any: an independent measurement of a 2³P–3³D or 2³S–3³D frequency at 20 kHz.

## 6. What this review rests on, and what it did not do

- My own code: the kernel and its expansion, the class split, the double-counting identities, the hydrogen spectrum, the grid of Rem(s), the averages, the ion function and fits, the kill-test arithmetic, the breakdown by region.
- Shared with the lead: the project's wave-function code for 2³S and 2³P (I have no second one; its Q₁, Q₃, Q₅₂ match PYP21 Table 4). The ion data column and T_N are the project's (H1, N2b, N2).
- Taken from others without re-derivation: class CT at α⁶ (N6, N6c); P-069's recoil correction (RV4); N6's +0.012 and +0.009 corrections to N1; N1's quantum-defect correction at 3D.
- Literature: experimental and theory values in `killtest_inputs.md` are one transcription; many experimental papers were read as abstracts or as quoted (listed there). The literature search for item 2 was done by a helper agent; I re-opened three quotes. A negative search result ("nobody has proposed this") is weak.
- I did not recompute any published α⁷ number.
- Sources used (arXiv versions): 1007.1440v1, 2103.01037v2, 2004.12728v2, 1808.00806v3, physics/0411168v1, 2211.17062v1, 2206.14161v1, 2501.02983v1, 2411.09958v1, 2006.05115v2, hep-ph/0307159; others are listed with hashes in `killtest_inputs.md`. No text in any source asked for an action.

## 7. Where each number comes from

| Numbers | Script | Output |
|---|---|---|
| g, ρ, class splits, a_c (sections 1.1, 2.1) | `rv5_kernel.py` | `rv5_kernel_output.txt`, `rv5_kernel.json` |
| order-by-order identities; −10.5585, +10.6409 (1.2); the published-E_L test (1.4) | `rv5_double_counting.py` | `rv5_double_counting_output.txt`, `.json` |
| −3.646 487, −3.402 550 and the rows of 1.3 | `rv5_spectrum.py` (`--grid`, `--weights`, then no flag) | `rv5_grid_output.txt`, `rv5_spectrum_output.txt`, `rv5_grid.json`, `rv5_weights.json`, `rv5_spectrum.json` |
| ion fits, degree scan, implied T_N (2.3) | `rv5_ions.py` | `rv5_ions_output.txt`, `rv5_ions.json` |
| kill-test tables, fine structure, isotope shift, 3D three ways (3) | `rv5_killtests.py` | `rv5_killtests_output.txt`, `rv5_killtests.json` |
| shares by x, w, r₂; stress numbers (4) | `rv5_overlap.py` | `rv5_overlap_output.txt`, `rv5_overlap.json` |
| theory and experiment inputs (3) | — | `killtest_inputs.md` |

Tests: `tests/test_rv5_review.py` (11, fast) and `tests/test_rv5_review_slow.py` (6: the exact kernel derivation and re-runs of the scripts against their committed outputs).
