# H2 notes: an independent 1/Z¹ coefficient of the α⁷m correction (exploratory)

Task H2 in [../../TASKS.md](../../TASKS.md), tag `waived`. **Exploratory** under DEVIATIONS.md D-003 (run before the preregistration was posted). Every number here is either exact (SymPy) or labelled as an estimate with how its error was judged. Nothing is certified.

## 0. Status after run 7 (2026-12-14, GitHub Actions, lead)

- **Bethe-logarithm machinery built and tested on a published number** (section 4g). It is the warm-up for β_L that section 6 (e) suggested: the 1/Z coefficient of the nonrelativistic Bethe logarithm for 2³S, by first-order perturbation theory on one-electron pseudo-states (the spectral form of the photon-momentum integral).
  - **ℓ₁(2³S) = 0.027 758 3, u = 2 × 10⁻⁷** (an estimate, from the grid-spacing and basis-range changes). YP10 Table `tab:bethelog` (arXiv:1001.0406v2) prints 0.027 759 43, from fits over Z = 2…12. The difference is 1.1 × 10⁻⁶: agreement to 5 significant digits.
  - Fits of YP10's own Z = 2…12 values give c₁ from 0.027 744 to 0.027 778, median 0.027 758 0. With c₁ fixed at our value, the fits are as good as with c₁ free. So the published Bethe logarithms agree with our direct value; the small difference is in the printed fitted c₁ (judgment).
  - Built-in check: the same first-order code with F(x) = x gives D₁ = 2π × (1/Z coefficient of ⟨δ³(r₁) + δ³(r₂)⟩) = −0.422 967 260 35. Run 1's Dalgarno–Lewis value is −0.422 967 260 6: agreement to 2.5 × 10⁻¹⁰.
  - The first-order formula (Daleckii–Krein) and every angular factor are checked in code (bethe_log_dk_check.py).
  - A basis lesson: the source functions must lie exactly in the span, or the spectral sums diverge (section 4g).
- Still missing for an independent c₁⁽⁷,⁰⁾: β_L,₀ and β_L,₁ (the same first-order structure with V → H_Breit, plus the current and retardation parts and RBL22's finite-part convention); for 2³P also ℓ₁ as the next warm-up, S_FS,₁ and the non-log J-dependent terms (section 6).

Status after run 6:

- **S_R3 at leading order**, the tenth and last new Z⁵ value of eq:4 (section 4f): S_R3,₀ = ⟨r⁻³ R₀ h_R⁰⟩₀ = 0.008 606 015 625 (2³S) and 0.011 279 139 914 (2³P). These are estimates (u = 10⁻¹³). The r₁₂ integral is done in closed form by SymPy, then a 2D quadrature runs over (r₁, r₂). The same pipeline reproduces run 5's ⟨1/r³⟩ to 10⁻¹⁶. A second code path converges to these values, to within 3 × 10⁻⁸. A cold review by a helper agent, with its own code and without our numbers, agrees to about 10⁻²² and gave ⟨1/r₁₂³⟩ in closed form (section 4f; scripts in cold_review_run6/).
- **c₀⁽⁷,⁰⁾ and c₁⁽⁷,⁰⁾ assembled** from runs 1–6, with the relativistic Bethe logarithm β_L(Z) = β_L,₀ + β_L,₁/Z + … and S_FS kept as symbols (section 4f). For 2³S, S_FS = O(Z⁴), so it does not enter c₀ or c₁ (a judgment from power counting; its key step, that the one-body spin–orbit operator annihilates s waves, is checked in SymPy):
  - c₀⁽⁷,⁰⁾(2³S) = −1.519 429 598 + (9/(8π)) β_L,₀ (every input exact);
  - c₁⁽⁷,⁰⁾(2³S) = −1.948 447 (u = 7 × 10⁻⁶) − 0.067 317 β_L,₀ + 0.358 099 β_L,₁.
- **Conditional check against YPP23 Table 2**, using the published β_L of arXiv:2207.04722v1 (the paper YPP23 cites for β_L; its Table `tab:S`, transcribed, with a mechanical reading that agrees):
  - c₀ = −11.324 577 4 against −11.324 577 (YPP23 eq:27, analytic), with the analytic hydrogenic β_L,₀ = −27.381 138. This checks every exact leading-order input of eq:4 at once.
  - c₁ = 0.3210 (u = 0.0097) against 0.3211(4). Here β_L,₁ comes from fits of the published β_L(Z), Z = 2…12, and their spread sets u.
  - Read the other way, YPP23's c₀ and c₁ need β_L,₀ = −27.381 137 and β_L,₁ = 1.1905(11). Both are targets for our own β_L calculation, not results.
- Still missing for an independent c₁⁽⁷,⁰⁾: β_L,₀ and β_L,₁ from our own calculation, for both states. For the 2³P centroid also S_FS,₁; for 2³P₀ and 2³P₂ also the non-log J-dependent terms (section 6).

Status after run 5:

- **c₁⁽⁷,¹⁾ is now complete and agrees with YPP23 Table 2 for all three levels it prints**, with no published fine-structure number used: 2³P₀ −0.368 020 (u = 8 × 10⁻⁶) against −0.368 03(5), and 2³P₂ −0.255 674 (u = 6 × 10⁻⁶) against −0.255 68(5) (section 4e). 2³S (run 4): −0.482 877 against −0.482 89(4).
- Run 5 computed the J-dependent ln[(Zα)⁻²] terms of the 2³P fine structure itself: arXiv:1001.5116v2 eq. `E7log`, transcribed (mechanical reading of the LaTeX agrees), at leading order exactly and at first order in 1/Z. At leading order it reproduces that paper's exact Z → ∞ values (1/(96π) and 1/(32π) for the (0,1) and (0,2) intervals). At first order the intervals are −0.050 921 and −0.112 346; fits of that paper's own Z = 2…10 table give −0.050 85 … −0.050 94 and −0.112 22 … −0.112 37.
- A cold review by a helper agent, with its own code and method, gave the same exact A₀, B₀, C₀ for every J. Its κ₁ agrees with ours to 1.45 × 10⁻⁸, 0.04 of our uncertainty (section 4e; scripts in cold_review_run5/). It was not a blind `checker` task.
- Started c₁⁽⁷,⁰⁾:
  - YPP23 eq:4 is transcribed, with the mechanical reading agreeing (difference 0), and power-counted.
  - Nine of its ten new leading-order values are computed: H3's quadrature on the hydrogenic states (estimates, u ≤ 10⁻¹¹), and Q̃₅₂ exact.
- Still not done for c₁⁽⁷,⁰⁾, the remaining part of H2 (section 6):
  - S_R3 at leading order;
  - the p = 5 assembly;
  - S_FS;
  - β_L's 1/Z coefficient.

Status after run 4:

- **c₁⁽⁷,¹⁾ for 2³S is complete and agrees with YPP23 Table 2**: −0.482 877 (u = 9.4 × 10⁻⁶; an estimate) against −0.482 89(4), a difference of 1.3 × 10⁻⁵ (section 4d).
- The last piece, S_HR,₁, uses closed-form one-electron Dalgarno–Lewis functions, so no resolvent is expanded in a basis. The leading value S_HR,₀ is now exact: 169379/46656 (2³S) and 571/192 (2³P centroid). It reproduces Table 2's analytic c₀⁽⁷,¹⁾ to all printed digits in both states, which replaces run 3's extrapolation.
- 2³P centroid: c₁⁽⁷,¹⁾ = −0.288 632 (u = 4 × 10⁻⁶), complete; the orbit–orbit part of S_HR,₁ is by quadrature. Table 2 prints only 2³P₀ and 2³P₂. Adding the published J-dependent log terms (arXiv:1001.5116v2, Table `tab:E7`, 1/Z coefficient by a fit) gives −0.367 9…−0.368 0 and −0.255 67…−0.255 71, against −0.368 03(5) and −0.255 68(5): consistent at about 10⁻⁴, conditional on that published input (section 4d). Computing the J-dependent terms ourselves is next (section 6).
- A cold review by a helper agent, with its own code and method and without our numbers, reproduced S_HR,₀ exactly and S_HR,₁ for 2³S and the 2³P centroid within our uncertainties. That included the orbit–orbit part, which it did semi-analytically. It was not a blind `checker` task (section 4d).

Status after run 3:

- Run 3 done (section 4c): E₄,₁, the 1/Z coefficient of the Breit energy, by two routes that agree, and it **agrees with the published value** (YP10, arXiv:1001.0406v1, Table `tab:E4`): 0.076 935 31 against 0.076 935 23 (2³S), 0.090 472 007 against 0.090 472 011 (2³P centroid). The orbit–orbit term at leading order exactly (0 for 2³S, 160/6561 for 2³P). Q₅₁,₁ with C4a's rule (exactly 0 for 2³S; −0.160 382 67 for 2³P). Q̃₅₇ at leading order exactly and at first order.
- c₁⁽⁷,¹⁾ is now complete **except one piece**, the first-order change S_HR,₁ of the second-order term ⟨H_R′ (E₀ − H₀)′⁻¹ H_R⟩: c₁⁽⁷,¹⁾ = −0.233 934 (2³S), −0.235 891 (2³P centroid) + (2/3π) S_HR,₁. Not comparable with Table 2 yet.
- Started S_HR (section 4c): its leading value S_HR,₀ in the same exact channel basis, with the reading of the matrix element fixed (H_R′ acts on the eigenstate). It converges slowly (like 1/n), but extrapolated it reproduces YPP23's analytic c₀⁽⁷,¹⁾: 1.913 20 against 1.913 246 (2³S), and 1.698 75 against the centroid 1.698 736 (2³P). This checks all the leading-order inputs of eq:3 together, including this run's.

Earlier status (run 2):

- Run 2 done: the first-order pair function in each state's own partial wave, solved exactly over the rationals for each basis size ([pair_function.py](pair_function.py)); two exact identities hold at every basis size, the one-body values reproduce run 1's independent Dalgarno–Lewis numbers within the stated uncertainties, and it gives first-order 1/Z coefficients of seven more operators that c₁⁽⁷,¹⁾ needs: Q₃, Q₁₂, Q₁₅, Q₂₁, Q₂₂, Q₄, Q₂₈ (section 4b). With them and Q₂₄, c₁⁽⁷,¹⁾ is known except for four pieces, kept as symbols ([c1_first_order.py](c1_first_order.py), section 4b). **c₁⁽⁷,¹⁾ is still not complete.**
- Also run 2: Q₂₄ at leading order, exactly: 0 for 2³S (an angular cancellation) and (128 ln 2 − 176)/2187 for 2³P ([gradient_pair_lo.py](gradient_pair_lo.py)). A cold review by a helper agent with its own method agreed with all the new first-order values (section 4b).
- Still missing for c₁⁽⁷,¹⁾: first-order coefficients of Q̃₅₇, Q₅₁, E₄ (the Breit energy) and S_HR; the J-dependent terms (section 6).

Status after run 1:
- Done: the published c₁ values located and their origin read (a fit, section 1); YPP23's eq:3 for E⁽⁷,¹⁾ transcribed and checked two ways (section 2); power counting of every term of eq:3 (section 3); exact leading-order (hydrogenic) values of 13 operators for 1s2s ³S and 1s2p ³P, checked by independent routes (section 4); first exact pieces and one structural finding (sections 4–5); the first-order 1/Z correction of the contact density, δ₁, from exact Dalgarno–Lewis functions: it matches Drake's printed values to all six digits, so the first-order method works and c₁⁽⁷,²⁾ is reproduced; the same method for general one-body operators, including p waves, passes an exact Hellmann–Feynman check and gives the first-order coefficient of Q₁₁ (section 4).
- Not done: Q₂₄ at leading order; the first-order 1/Z corrections of the other p = 6 operators (section 6); the second-order sum S_HR; the transcription of eq:4 (E⁽⁷,⁰⁾); β_L's 1/Z coefficient; the J-dependent terms for 2³P₀ and 2³P₂. So **neither c₁⁽⁷,¹⁾ nor c₁⁽⁷,⁰⁾ is complete yet**; the only finished c₁ is the double-log one, c₁⁽⁷,²⁾, which is a check of method, not the target.
- Next steps, in order: section 6.

## 1. What c₁ is, and where the published values come from

Source: YPP23 = Yerokhin, Patkóš & Pachucki, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1, `helike_ma7_4.tex` (SHA-256 of the .tex `961cd108…70b4`; e-print `7c735565…2df8`, the files R2c and H1 read; re-downloaded and re-hashed in this run).

- eq:1 (line 204): E⁽⁷⁾ = E⁽⁷,²⁾ ln²[(Zα)⁻²] + E⁽⁷,¹⁾ ln[(Zα)⁻²] + E⁽⁷,⁰⁾, where the E⁽⁷,ⁱ⁾ "do not contain any logarithms in their 1/Z expansion" (line 206).
- eq:18 (line 506): E⁽⁷,ⁱ⁾ = Z⁶ (c₀⁽⁷,ⁱ⁾ + c₁⁽⁷,ⁱ⁾/Z + c₂⁽⁷,ⁱ⁾/Z² + …).
- Table 2 (`tab:ma7`, line 627): c₁⁽⁷,²⁾ = 0.067 317 (2³S), 0.027 359 (2³P); c₁⁽⁷,¹⁾ = −0.482 89(4), −0.368 03(5) (2³P₀), −0.255 68(5) (2³P₂); c₁⁽⁷,⁰⁾ = 0.3211(4), −0.3888(4), −0.7262(10). Already transcribed and blind-checked in S5/S6 (`helium/allorder-crosscheck/data/YPP23_table2_malpha7_coefficients.csv`).
- **How they were obtained.** c₀ is analytic (eq:27, line 511). Lines 515–520 say the numerical E⁽⁷,ⁱ⁾ of Table 2 (Z = 2 … 12) were fitted to eq:18 and the fitted c₀ compared with eq:27. The text does not say in so many words that the printed c₁ and c₂ come from that fit; their quoted uncertainties (for example 0.3211(4)) suggest they do. *Judgment:* c₁ and c₂ are fit results. A direct perturbative c₁ is then an independent check of the numerical E⁽⁷⁾(Z) values and the fit, not of the formulas (H2 uses YPP23's own formulas).
- **Why it matters for R2 and H1.** The all-order comparison uses G_nlog(Z → 0) = c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop) (eq:ma7nlogNRQED, line 568), after subtracting c₁⁽⁷,²⁾ ln² and c₁⁽⁷,¹⁾ ln from the all-order data (eq:ma7nlog, lines 548–552). So c₁⁽⁷,¹⁾ enters R2's and H1's extrapolation directly (H1's CR2: releasing it moves D by about 0.4), and c₁⁽⁷,⁰⁾ is the target T.
- **Order of work chosen in run 1 (decision).** The task says to start with the two-photon and nonradiative part. But E⁽⁷,¹⁾ is the better first complete target: its formula (eq:3) has no relativistic Bethe logarithm, so c₁⁽⁷,¹⁾ can be finished with hydrogenic matrix elements, first-order 1/Z corrections and one second-order sum, and then compared with a printed number. Its two-photon part is H1's c₇₁,N. c₁⁽⁷,⁰⁾ additionally needs β_L's 1/Z coefficient, the hardest input, so it comes second.

## 2. Formulas

- **E⁽⁷,²⁾** (line 209): −Z³Q₁/(2π).
- **E⁽⁷,¹⁾** (eq:3, lines 213–232): hand transcription in [c1_parts.py](c1_parts.py). Checks:
  - a mechanical reading of the same lines with C0's LaTeX converter (`helium/checks/c0/check_formula_transcription.py`) gives the same expression (difference 0; output section 1a);
  - term by term against the ln(α⁻²/2) coefficients of PYP21's E_exch, E_SE and E_VP (C0's checked transcription, `helium/checks/c0/formulas.py`; PYP21 lines 245–258, 297–326, 332–334, 389–396): **26 of 27 monomials agree exactly**. The remaining one, Z³Q₁, differs by exactly ln 2·Z³Q₁/π, the cross term of PYP21's −½ ln²(α⁻²/2) Z³Q₁/π (line 326) when ln(α⁻²/2) = ln[(Zα)⁻²] + ln Z² − ln 2 (output section 1b). So eq:3 is PYP21's log coefficients rewritten, and the relativistic Bethe-log term E_L adds no single-log term outside Z³Q₁.
- **E⁽⁷,⁰⁾** (eq:4, lines 236–289; Q̃ definitions lines 298–307; E_sec lines 315–321; H_R and H_R′ lines 328–336): not transcribed yet.
- Operators Q_i: PYP21 Table 4 (`oprsQ1`, arXiv:2103.01037v2, `hea7lamb_v2.tex`), with p = (p₁ − p₂)/2, r = r₁ − r₂, P = p₁ + p₂; regularized ones as C4a found.

## 3. Power counting of E⁽⁷,¹⁾ (output section 2)

At leading order an expectation value scales as Z^k (lengths 1/Z, momenta Z, δ³ as Z³); E₀ ~ Z², E₄ ~ Z⁴, S_HR = ⟨H_R′ (E₀ − H₀)′⁻¹ H_R⟩ ~ Z⁶. Each term of eq:3 then scales as Z^p:

| p | Terms of 3π E⁽⁷,¹⁾ | What c₁⁽⁷,¹⁾ needs |
|---|---|---|
| 6 | (9/8 + 8 ln 2) Z³Q₁, 8Z³Q₁₅, 4E₀Z²Q₁₁, 8E₀Z²Q₁₂, −(11/5)Z²Q₃, 2Z²Q₂₁, 2Z²Q₂₂, 3Z²Q̃₅₇, 4E₀²ZQ₅₃, −(1/5)E₀ZQ₁, (11/10)ZQ₄, −2ZQ₂₈, (11/10)ZQ₅₁, −8E₀E₄, 2S_HR | the first-order 1/Z correction of every factor (first-order perturbation theory in 1/r₁₂, and for S_HR the first-order change of a second-order sum) |
| 5 | −8Z²Q₁₄, −4Z²Q₁₆, −8E₀ZQ₁₃, ZQ₁Q₇, −(19/15)ZQ₃, −(38/5)ZQ₁₈, 4ZQ₂₄, −(1/5)ZQ₆₂, 4E₄Q₇, −(39/10)Q₆T | leading-order (hydrogenic) values only |
| 4 | 4ZQ₁₇, (26/5)Q₁₀ | nothing (they feed c₂) |

E₀'s first-order correction is ⟨1/r₁₂⟩₀ (137/729, 1481/6561); E₄'s, Q₁'s and the rest need Dalgarno–Lewis functions or Sturmian sums.

**J dependence.** eq:3 is the J-centroid formula. Table 2 gives different c₁⁽⁷,¹⁾ for 2³P₀ and 2³P₂, so YPP23 adds J-dependent log terms elsewhere (not yet located). They are needed before the 2³P₀ and 2³P₂ values can be compared.

## 4. Results of run 1 (all exact unless labelled)

**Leading-order values** (Z-scaled, Z = 1; ⟨Q⟩(Z) = Z^k ⟨Q⟩₀ + O(Z^(k−1))), from [hydrogenic_lo.py](hydrogenic_lo.py) (output in [c1_parts_output.txt](c1_parts_output.txt), end):

| Q | k | 1s2s ³S | 1s2p ³P |
|---|---|---|---|
| Q₁ = 4πδ³(r₁) | 3 | 9/4 | 2 |
| Q₃ = 4πδ³(r₁)/r₂ | 4 | 49/108 | 1/2 |
| Q₆T = 4π p δ³(r) p | 5 | 1/162 | 13/486 |
| Q₇ = 1/r | 1 | 137/729 | 1481/6561 |
| Q₁₁ = 1/r₁² | 2 | 9/8 | 25/24 |
| Q₁₂ = 1/(r₁r₂) | 2 | 601/2916 | 1/4 |
| Q₁₃ = 1/(r₁r) | 2 | 721/5832 | 2675/17496 |
| Q₁₄ = 1/(r₁r₂r) | 3 | 23/486 | 109/1458 |
| Q₁₅ = 1/(r₁²r₂) | 3 | 473/1944 | 7/24 |
| Q₁₆ = 1/(r₁²r) | 3 | −1673/1944 + ln(9·3^(1/4)/4) = 0.224 986 580 564 | −835/1944 + ln(9·2^(601/729)/8) = 0.259 698 612 497 |
| Q₁₈ = (r₁·r)/(r₁³r³) | 4 | 176/81 + ln(16√3/243) = 0.001 672 929 406 | 308/243 + ln(16·2^(128/243)/81) = 0.010 743 843 747 |
| Q₅₃ = 1/r₁ | 1 | 5/8 | 5/8 |
| Q₆₂ = rⁱrʲ(δⁱʲr₁² − 3r₁ⁱr₁ʲ)/(r₁⁵r³) | 4 | 15319/162 + (5576/27) ln 2 − (1731/8) ln 3 = −0.002 776 720 973 | 28591/486 + (37960/243) ln 2 − (1217/8) ln 3 = −0.017 888 347 564 |
| E₄ (one-electron Dirac α⁴) | 4 | −21/128 | −55/384 (2p J-centroid) |

How they were checked:
- normalization 1 and ⟨1/r₁₂⟩ = 137/729, 1481/6561, the textbook J − K values, by two routes (Hylleraas coordinates; Laplace expansion with Slater integrals);
- Q₁, Q₁₁, Q₁₂, Q₅₃ against one-line closed forms; Q₁₃ and Q₁₄ by the Slater route (exact agreement); Q₆T by a separate radial formula (exact agreement);
- every multiplicative value against product Gauss–Legendre quadrature with no symbolic integration ([check_lo_numeric.py](check_lo_numeric.py), output [check_lo_numeric_output.txt](check_lo_numeric_output.txt)): largest difference 6 × 10⁻¹³ (Q₆₂, from cancellation near r₁ → 0), all others ≤ 2 × 10⁻¹⁵;
- plausibility against PYP21 Table 4 at Z = 2 (correlated values): ratios 0.09 (Q₆T, 2³P) to 0.99 (Q₁, 2³P), smaller for operators that weight the outer electron near the nucleus, as screening predicts. Not a precision test.
- Q₆₂ is computed with the angle between r₁ and r₂ integrated first, the spherical prescription C4a requires for its traceless kernel.

**Exact checks of conventions against YPP23 (output section 3a).** c₀⁽⁷,²⁾ = −Q₁,₀/(2π) = −9/(8π) = −0.358 099 and −1/π = −0.318 310, as printed. The Z⁵ part of E_rad2 = Z²B₅₀Q₁/(2π²) equals YPP23's c₁⁽⁷,⁰⁾(2loop) = (B₅₀/π²)(1 + δ_l0/n³) (line 537) exactly. Also: c₁⁽⁷,²⁾/c₀⁽⁷,²⁾ = −0.187 98 (2³S) and −0.085 95 (2³P) from Table 2 equal δ₁/δ₀ with Drake's δ₁ (YPP23 line 562) and δ₀ = 9/8, 1, so δ₁ is the 1/Z coefficient of ⟨δ³(r₁) + δ³(r₂)⟩ in units of Z³/π.

**The p = 5 part of c₁⁽⁷,¹⁾ (output section 3b; incomplete, Q₂₄ missing):** −0.103 113 (2³S), −0.144 938 (2³P). This is one piece of c₁⁽⁷,¹⁾ and cannot be compared with anything until the p = 6 corrections and Q₂₄ are in.

**First-order 1/Z correction of the contact density ([first_order_delta.py](first_order_delta.py), output [first_order_delta_output.txt](first_order_delta_output.txt); about 30 s for the whole script).** Write Q₁ = 4π⟨δ³(r₁)⟩ = 2Z³(δ₀ + δ₁/Z + …). First-order perturbation theory in λ = 1/Z for the one-body operator A = 2π[δ³(r₁) + δ³(r₂)] gives δ₁ = −(T1 − T2 + T3 − T4), four Slater integrals of the one-electron Dalgarno–Lewis functions u_n against the hydrogenic orbitals (formula in the script's docstring). The u_n are exact (SymPy, by reduction of order; the radial equation, the R_n(0)/r source term and orthogonality to φ_n are verified exactly):
- u₁ₛ(r) = e^(−r)[2/r + 10 − 4γ − 4 ln 2 − 4r − 4 ln r];
- u₂ₛ(r) = (e^(−r/2)/√2)[1/r + 3/2 − 2γ − 2 ln r + r(γ − 13/4 + ln r) + r²/4];
- u₂ₚ = 0, since δ³ vanishes on p orbitals.

The Slater integrals are done by composite Gauss–Legendre quadrature, so δ₁ is an **estimate**. The same routine reproduces ⟨1/r₁₂⟩ = 137/729 and 1481/6561 to all 14 printed decimals, and the uncertainty below is the change from 40 to 56 nodes per panel (the changes 24 → 40 and 40 → 56 shrink by a factor of about 23, as for N⁻⁶ convergence, so this overstates the remaining error):

| | δ₁ (this work) | Drake 1988, quoted in YPP23 line 562 | c₁⁽⁷,²⁾ = −δ₁/π | YPP23 Table 2 |
|---|---|---|---|---|
| 2³S | −0.211 483 630 3 (8 × 10⁻¹⁰) | −0.211 484 | 0.067 317 330 | 0.067317 |
| 2³P (M-averaged) | −0.085 950 904 0 (2 × 10⁻¹²) | −0.085 951 | 0.027 359 023 | 0.027359 |

Both agree to every printed digit. Since E⁽⁷,²⁾ = −Z³Q₁/(2π) (YPP23 line 209), this reproduces c₁⁽⁷,²⁾; but Table 2's c₁⁽⁷,²⁾ was presumably obtained from the same δ₁ (*judgment*), so the comparison tests our δ₁, and with it the first-order machinery that the p = 6 terms of c₁⁽⁷,¹⁾ need, not anything new about the QED.

**General one-body operators (same script, `dl_function`, `first_order_one_body`).** For a smooth a(r) the reduction of order gives v′ = 2(∫ᵣ^∞ (a − ⟨a⟩)W₁²)/W₁², now also for p waves, so u₂ₚ ≠ 0. Per electron, ⟨a(r₁)⟩ = Z^k(a₀ + a₁/Z + …):
- a = 1/r (Q₅₃): the Hellmann–Feynman theorem (dE/dZ = −⟨1/r₁ + 1/r₂⟩) gives a₁ = −e₁/2 exactly, with e₁ = ⟨1/r₁₂⟩₀; the code gives −137/1458 and −1481/13122 to all 14 printed decimals (difference ≈ 2 × 10⁻¹⁶). This checks the p-wave functions and the u₂ₚ terms that δ₁ did not use. Exact DL functions: u₁ₛ = e^(−r)(3 − 2r), u₂ₚ = e^(−r/2)√6(5r − r²)/24.
- a = 1/r² (Q₁₁, needed for the Z⁶ term E₀Z²Q₁₁): a₁ = −0.190 907 499 (2³S) and −0.131 008 807 (2³P), estimate (quadrature; change from 40 to 56 nodes 8 × 10⁻¹⁰ and 2 × 10⁻¹²). Plausibility only: at Z = 2, Z²a₀ + Za₁ = 4.118 and 3.905 against PYP21 Table 4's correlated 4.170 and 4.015 (leading order alone: 4.500 and 4.167).

**E_exch's Z⁵ coefficient of ln(α⁻²/2) (output section 3c):** (1/π)[−(22/45)q₃ − (19/90)q₆T + (2/15)q₁₈ − (1/15)q₆₂] =
- 2³S: −90943/(14580π) − 1072 ln 2/(81π) + 553 ln 3/(40π) = **−0.070 889 420 484**;
- 2³P (centroid): −175093/(43740π) − 2384 ln 2/(243π) + 1153 ln 3/(120π) = **−0.078 770 995 402**.

Since eq:3's log coefficients are exactly PYP21's (section 2), this is the E_exch share of c₁⁽⁷,¹⁾, and under the convention "two-photon part = PYP21's E_exch" it is H1's c₇₁,N. H1's joint fit estimated c₇₁,N = −0.10 ± 0.06 (2³S; consistent), +0.15 ± 0.05 (2³P₀) and +0.14 ± 0.09 (2³P₂) (not consistent; H1 found these depend on the fit form). Read with section 5 before using it.

## 4b. Run 2: first-order coefficients from the first-order pair function

Script [pair_function.py](pair_function.py), output [pair_function_output.txt](pair_function_output.txt) (about 4 minutes); tests `tests/test_h2_pair_function.py`.

**Why one partial wave is enough.** H₀ = h₁ + h₂ keeps each electron's orbital angular momentum. So does every operator treated here: radial functions, contact terms 4πδ³(r₁), and rotationally invariant derivative operators (p², p r^k p). Then A ψ₀ stays in ψ₀'s own channel, (l₁, l₂) = (0, 0) for 1s2s ³S and (0, 1) for 1s2p ³P, and only that channel of ψ₁ enters A₁ = 2⟨ψ₁|A − A₀|ψ₀⟩. In the channel, the source (V − E₁)ψ₀ reduces to the monopole 1/r_> (³S), or the monopole plus the dipole exchange term r_</r_>² with Gaunt factor 1/3 (³P). E₀ = −5/8 is the only level of H₀ in either channel at that energy, and it lies below the −1/2 continuum, so there is no degeneracy. (Operators that change l, such as the orbit–orbit Breit term or p₁·p₂, need other channels; none is used here.)

**Method.** Basis: products of r^i e^(−r) and r^j e^(−r/2) (³S: antisymmetrized; ³P: s electron e^(−r), p electron r^(j+1) e^(−r/2)), plus optionally a block with the other exponent pairing. These exponents are the slowest decays that energy balance at E₀ allows (e^(−r/2) only when the partner is in 1s). Every matrix element is a rational number: one-electron integrals n!/g^(n+1), and two-electron integrals with r_<^k/r_>^(k+1) in closed form (two-region sums). The linear system is solved exactly over the rationals (python-flint `fmpq_mat`). So for each basis the Galerkin value of A₁ is exact; only the finite basis is an approximation, and the limit values are **estimates**. ψ₀ lies in the span, so H₀ − E₀ is exactly singular there; the solve adds |ψ₀⟩⟨ψ₀|, and ⟨ψ₀|ψ₁⟩ = 0 is asserted exactly.

**Checks (all in the output).**
- Two exact identities hold as rational equalities at every basis size: Hellmann–Feynman (A₁ of ⟨1/r₁⟩ = −E₁/2) and the virial theorem (A₁ of ⟨p₁²⟩ = −E₁, since ⟨T⟩ = −E for Coulomb forces). The virial check is passed by three separate implementations of p² (acting on the ket, on the bra, and as the form ⟨∇f|∇g⟩), so it tests the derivative code. These two operators are not a test of convergence: their Dalgarno–Lewis functions are polynomials times exponentials, so they lie in the basis.
- Every leading-order value A₀ (exact rational) equals a separate SymPy integration of the explicit orbitals, and for the multiplicative operators also run 1's hydrogenic_lo.py.
- The one-body first-order values agree with run 1's independent Dalgarno–Lewis values (section 4): 4πδ³: differences 3.2 × 10⁻⁷ (³S) and 2 × 10⁻¹⁰ (³P); 1/r²: 4.3 × 10⁻⁹ and 3.5 × 10⁻¹². Each lies within the uncertainty u given by the rule below.
- Control (test): giving the ³P exchange term the wrong sign changes E₁ (to the singlet's J + K) and Q₁'s A₁.

**Results.** Per electron, Z-scaled: ⟨A⟩(Z) = Z^k (A₀ + A₁/Z + …). A₀ exact; A₁ estimates with u = the largest difference between the largest basis and the two next-largest ones (a judgment; bases up to 642 functions for ³S and 980 for ³P, listed in the output).

| Operator (PYP21 Table 4) | k | 2³S A₀ | 2³S A₁ (u) | 2³P A₀ | 2³P A₁ (u) |
|---|---|---|---|---|---|
| Q₃ = 4πδ³(r₁)/r₂ | 4 | 49/108 | −0.331 790 03 (4 × 10⁻⁸) | 1/2 | −0.430 458 4 (2.3 × 10⁻⁶) |
| Q₁₂ = 1/(r₁r₂) | 2 | 601/2916 | −0.123 254 706 (6 × 10⁻¹⁰) | 1/4 | −0.198 087 79 (3 × 10⁻⁸) |
| Q₁₅ = 1/(r₁²r₂) | 3 | 473/1944 | −0.175 623 830 (3 × 10⁻⁹) | 7/24 | −0.271 846 5 (2.6 × 10⁻⁷) |
| Q₂₁ = p₂²/r₁² | 4 | 217/1944 | −0.149 293 501 (5 × 10⁻⁹) | 7/24 | −0.468 116 7 (5 × 10⁻⁷) |
| Q₂₂ = p₁(1/r₁²)p₁ | 4 | 37/32 | −0.275 238 1 (3.2 × 10⁻⁷) | 101/96 | −0.221 438 891 (1 × 10⁻⁸) |
| Q₄ = 4πδ³(r₁)p₂² | 5 | 17/108 | −0.212 346 69 (5 × 10⁻⁸) | 1/2 | −0.817 941 (5 × 10⁻⁶) |
| Q₂₈ = p₁²(1/r₁)p₂² | 5 | 2843/23328 | −0.169 762 01 (2 × 10⁻⁸) | 41/96 | −0.738 902 (2 × 10⁻⁶) |

Also printed: the part of the second-order energy E₂ that comes from ψ₀'s own channel, −0.045 320 75 (³S) and −0.070 525 0 (³P). This is not the full E₂ (other partial waves add to it) and is not used.

Conventions (judgments, stated so they can be checked): Q₂₂ is the quadratic form ∫|∇₁ψ|²/r₁² (applying p(1/r²)p to an s wave as a differential operator would also produce a δ-function term from ∇·(r̂/r²)); Q₂₈, printed "p₁² /r₁ p₂²" in PYP21 Table 4, is read as p₁² (1/r₁) p₂², i.e. ⟨p₁²ψ|1/r₁|p₂²ψ⟩, and since that form is not symmetric, A₁ uses both orders. Precision needed: these A₁ enter c₁⁽⁷,¹⁾ with coefficients of order 1/π, so the largest u here (5 × 10⁻⁶) moves c₁ by about 10⁻⁶, well below Table 2's 4–5 × 10⁻⁵.

**Cold review (this run).** A helper agent of this run checked these numbers with its own code. It did not read this directory or see our numbers, and this was not a blind `checker` task, so the claim stays `derived`. Its method differs from ours. It cut the (r₁, r₂) quadrant along r₁ = r₂, so the kink of 1/r_> lies on the boundary of each piece instead of inside it. It used polynomial-times-exponential bases on the triangle (also with added short-range families) and arb ball arithmetic at 768 bits. Its calibrations: Hellmann–Feynman exact; δ₁ = −0.211 483 630 for 2³S, as in run 1. Comparison (computed in code, not by hand):
- All 14 new values (7 operators × 2 states) agree with ours within the sum of the two uncertainties. All but one are also within our own u; the exception is Q₂₂ for 2³P, at 1.2 u, which is inside the reviewer's 2 × 10⁻⁸. Its values for 2³S are more precise than ours (it states 10⁻¹⁴ to 1.5 × 10⁻⁹): Q₃ −0.331 790 056 3, Q₁₂ −0.123 254 705 441 75, Q₁₅ −0.175 623 828 861 2, Q₂₁ −0.149 293 497 86, Q₂₂ −0.275 238 404 7, Q₄ −0.212 346 690 5, Q₂₈ −0.169 762 008 9. For 2³P: Q₃ −0.430 458 68, Q₁₂ −0.198 087 788 898, Q₁₅ −0.271 846 488 8, Q₂₁ −0.468 116 713 4, Q₂₂ −0.221 438 88, Q₄ −0.817 941 9, Q₂₈ −0.738 901 8.
- For several operators the difference exceeds the reviewer's own, smaller, uncertainty but not ours. The largest case is Q₂₈ for 2³P: 6 × 10⁻⁷ apart, against the reviewer's 1.5 × 10⁻⁷ and our 1.7 × 10⁻⁶. The reviewer reports that this one converges slowest.
- Our largest-basis δ for 2³S (−0.422 966 942) is 3.2 × 10⁻⁷ from both the reviewer and run 1's Dalgarno–Lewis value, exactly at our u. The extended basis made this point value slightly worse, not better.
- The by-product "part of E₂ from this channel" for 2³S is the one number outside our u: ours −0.045 320 75 (u = 2.8 × 10⁻⁸), the reviewer's −0.045 320 784, 3.2 × 10⁻⁸ apart. Our uncertainty rule underestimates there. The number is not used.
- None of this moves c₁⁽⁷,¹⁾ by more than about 10⁻⁶.
- The reviewer read Q₂₂ as ∫|∇₁ψ|²/r₁² (as we do) and noted that the radial-only form ∫(∂_r P)² with P = r f gives a different answer, so the reading matters. Its code stayed in its scratch directory and is not in the repository. This is therefore a recorded cross-check, not evidence anyone can rerun.

**Q₂₄ at leading order ([gradient_pair_lo.py](gradient_pair_lo.py), output [gradient_pair_lo_output.txt](gradient_pair_lo_output.txt), about 1 minute).** Q₂₄ = p₁ⁱ(rⁱrʲ + δⁱʲr²)/(r₁r³)p₂ʲ (PYP21 Table 4) has scaling dimension 4, and c₁⁽⁷,¹⁾ needs only its leading value. For a real state, ⟨p₁ⁱKⁱʲp₂ʲ⟩ = ∫(∂₁ᵢψ)Kⁱʲ(∂₂ⱼψ). The script builds this integrand from Cartesian orbitals (M-averaged for 2³P). It is rotationally invariant, so it is evaluated at one configuration and written in r₁, r₂ and r. hydrogenic_lo.triangle_integral then integrates it exactly. Results:
- 2³S: **Q₂₄,₀ = 0**, exactly. This is structural: for two s electrons the gradients are radial, and the average of r̂₁ⁱKⁱʲr̂₂ʲ over the angle between r₁ and r₂ vanishes at every pair of radii (exactly: SymPy integrates the angle average in closed form for r₁ > r₂ and r₁ < r₂, test `test_s_wave_angular_average_vanishes_exactly`; numerically 10⁻¹⁷ at three radius pairs). Since the vanishing happens at fixed radii, it holds for this kernel times any function of r₁ and r₂. In particular the orbit–orbit Breit kernel (δⁱʲr² + rⁱrʲ)/r³ (the same kernel without 1/r₁) then also has zero leading-order expectation value in 2³S; next run's E₄ work should confirm this in code, not assume it.
- 2³P: **Q₂₄,₀ = (128 ln 2 − 176)/2187 = −0.039 907 252 349**.
- Checks:
  - Through the same pipeline, ⟨1⟩ = 1, and K = δⁱʲ gives ⟨p₁·p₂⟩ = 0 (2³S) and −512/6561 (2³P). These equal a one-electron route, −(1/3)(∫R₂₁R₁₀′r²dr)² per M state, which tests the gradient and M-average algebra.
  - A floating-point quadrature over the triangle (separate integration code, panels split at r₁ = r₂) gives −0.039 907 248 (48 nodes; 32 nodes: −0.039 907 231) and 4 × 10⁻⁹ for 2³S. This is consistent with the exact values at the quadrature's own level of convergence.

**Partial c₁⁽⁷,¹⁾ ([c1_first_order.py](c1_first_order.py), output [c1_first_order_output.txt](c1_first_order_output.txt)).** Every factor X of each monomial of eq:3 is expanded as Z^k(X₀ + X₁/Z), and the Z⁵ coefficient is taken symbolically. The known X₀ and X₁ (exact ones from run 1 and above, estimates from the table, Q₂₄,₀ exact) are inserted; the four unknown pieces stay as symbols with exact coefficients:

- 2³S: c₁⁽⁷,¹⁾ = −0.380 597 9 (u = 3 × 10⁻⁷) + (5/3π) E₄,₁ + (11/30π) Q₅₁,₁ + (1/π) Q̃₅₇,₁ + (2/3π) S_HR,₁;
- 2³P centroid: c₁⁽⁷,¹⁾ = −0.289 236 9 (u = 2 × 10⁻⁶) + the same four terms with the 2³P values.
- Q₂₄,₀ (coefficient 4/(3π)) is included: it adds 0 (2³S) and −0.016 937 2 (2³P). Before it was computed, the 2³P known part was −0.272 299 7.

Here X₀ and X₁ are the leading and first-order coefficients of X in Z-scaled units (X(Z) = Z^k(X₀ + X₁/Z)). The known part is not comparable with Table 2: the missing terms need not be small. Their coefficients are 0.12 to 0.53, and the first-order coefficients computed so far range from 0.09 to 0.82 in size. A test checks that with every X₁ set to zero the same code gives run 1's p = 5 sum (−0.103113, −0.144938), so the Z⁵ extraction agrees with c1_parts.py's power counting.

## 4c. Run 3: the Breit energy E₄,₁, Q₅₁,₁, Q̃₅₇,₁, and the start of S_HR

All values per electron and Z-scaled (⟨A⟩(Z) = Z^k(A₀ + A₁/Z + …)), from the exact rational channel solve of section 4b (the same bases: up to 642 functions for ³S, 980 for ³P). Limits are **estimates** with u = largest difference between the largest basis and the two next-largest (a judgment). New forms in pair_function._fac_int: `p4` (⟨p²f|p²g⟩), `rdr` (r^k d/dr on the ket), `pdp` (Q₅₁'s factor), `r4reg` (the cutoff-regularized 1/r⁴). Tests: `tests/test_h2_run3.py`.

**E₄,₁, the 1/Z coefficient of the Breit energy ([breit_first_order.py](breit_first_order.py), output [breit_first_order_output.txt](breit_first_order_output.txt), about 4 minutes).** H⁽⁴⁾ from PYP20 (arXiv:2004.12728v2) eq. `breit`, lines 217–236, which PYP21 line 157 cites as "Eq. (7) of Ref. patkos:20". Its spin-independent part is −πδ³(r) + Σₐ[−pₐ⁴/8 + (πZ/2)δ³(rₐ)] − ½p₁ⁱ(δⁱʲ/r + rⁱrʲ/r³)p₂ʲ. On triplets δ³(r) gives 0; the spin terms vanish for 2³S and average to zero over the 2³P J-centroid. So E₄,₁ = −P4₁/4 + Q1₁/4 + OO₀ (route A), with OO₀ the orbit–orbit term at leading order (it carries 1/r₁₂, so it is one order down). Route B uses PYP21 eq. (13) (lines 278–285): H_R, "equivalent to H⁽⁴⁾" for expectation values on eigenstates, with less singular operators; its λ¹ coefficient also has an explicit part −(5/4)E₁ + 2Q₁₃,₀ = 1/81 (³S), 155/6561 (³P), exact (formula in the script's docstring).
- Leading order: both routes give E₄,₀ = −21/128 and −55/384 exactly (the one-electron Dirac sums).
- Orbit–orbit at leading order (gradient_pair_lo pipeline, kernel (δⁱʲr² + rⁱrʲ)/r³): **OO₀ = 0 (2³S)**, confirming in code the s–s angular cancellation that section 4b predicted, and **160/6561 = 0.024 386 526 (2³P)**; floating-point quadrature: 4 × 10⁻⁹ and 0.024 386 523.
- E₄,₁, route A and route B (largest bases): 2³S 0.076 935 151 and 0.076 935 306 (A − B = −1.5 × 10⁻⁷); 2³P 0.090 472 007 3 and 0.090 472 007 4 (A − B = 10⁻¹⁰). Used value (route B; u = max(u_B, |A − B|)): **2³S 0.076 935 31 (u = 1.5 × 10⁻⁷), 2³P centroid 0.090 472 007 4 (u = 4 × 10⁻⁹)**.
- Published check ([breit_compare_yp10.py](breit_compare_yp10.py), output [breit_compare_yp10_output.txt](breit_compare_yp10_output.txt)): YP10 = Yerokhin & Pachucki, PRA 81, 022507 (2010), arXiv:1001.0406v1 (helike7.tex; e-print SHA-256 45b3aa18…7365), Table `tab:E4` (lines 1132–1186), c₁ of ℰ⁽⁴⁾_∞: 2³S 0.076 935 23 (analytic, from Mohr 1985 per the caption); 2³P₀ 0.219 768 22, 2³P₁ 0.130 428 76, 2³P₂ 0.040 638 72, so the (2J+1)-weighted centroid is 0.090 472 011 (and the c₀ centroid is exactly −55/384, as ours). Differences: +7.6 × 10⁻⁸ (0.5 u) and −3.7 × 10⁻⁹ (inside the rounding of the printed values). **E₄,₁ agrees in both states.** The YP10 numbers are a hand transcription, confirmed by a mechanical reading of the same LaTeX row in the script, but not yet re-transcribed blind by a `checker` task.

**Q₅₁ = 4π p₁δ³(r₁)p₁ ([q51_first_order.py](q51_first_order.py), output [q51_first_order_output.txt](q51_first_order_output.txt), about 2 minutes).** Definition from C4a [D5]: the gradient of the s-wave cusp is dropped (YPP18 lines 1119–1122: "implicit projection into the L = 0 state between p₁ operators"; PYP21r line 2786). So only the l₁ = 1 part of ψ at r₁ = 0 contributes. Consequences, by angular momentum (docstring): **2³S: Q₅₁,₀ = Q₅₁,₁ = 0 exactly** (ψ₀ has no l₁ = 1 part, so Q₅₁ is second order in 1/Z; PYP21 Table 4's small 0.009 993 at Z = 2 fits this). 2³P: only ψ₁'s (l₁, l₂) = (1, 0) part enters, which is the state's own channel by antisymmetry: **Q₅₁,₀ = 1/16, Q₅₁,₁ = −0.160 382 67 (u = 2 × 10⁻⁷)**. Plausibility at Z = 2 (PYP21 Table 4: 0.270 964): Z⁵(Q₅₁,₀ + Q₅₁,₁/Z) = −0.57, so the 1/Z series of this operator converges badly at Z = 2 (it scales like the 2p density gradient at the nucleus, roughly Z_eff⁵). Not a precision test.

**Q̃₅₇, the ln Z-free regularized ⟨1/r₁⁴⟩ ([qt57_first_order.py](qt57_first_order.py), output [qt57_first_order_output.txt](qt57_first_order_output.txt), about 2.5 minutes).** Q₅₇ = ⟨1/r₁⁴⟩ (PYP21 Table 4, line 824) with the cutoff definition of PYP21r appendix E (line 2760; C4a [D4]): lim [∫ₐ^∞ f/r² dr − f(0)/a + f′(0)(γ + ln a)], f = 4π × the spherically averaged density. YPP23 lines 302–303: Q₅₇ = Q̃₅₇ − Z ln Z⁻² Q₁. Scaling (in the script): ⟨1/r₁⁴⟩(Z) = Z⁴{R[f_s] − f_s′(0) ln Z}, and the cusp condition f_s′(0) = −2f_s(0) makes the second part exactly YPP23's subtraction, so Q̃₅₇ = Z⁴R[f_s] and Q̃₅₇,ₖ is R applied to the k-th coefficient of the density. R on r^n e^(−γr) has closed forms (γ(ln γ − 1), −ln γ, (n−2)!/γ^(n−1)), checked against mpmath quadrature (2 × 10⁻¹²); the scaling is checked on the hydrogenic 1s density at Z = 2 and 5.
- **Q̃₅₇,₀ = 4 ln 2 − 67/16 = −1.414 911 278 (2³S), 4 ln 2 − 191/48 = −1.206 577 944 (2³P)**, exact, the same at every basis, and equal to quadrature on the orbital densities (4 × 10⁻¹²).
- **Q̃₅₇,₁ = 0.332 534 (u = 2.8 × 10⁻⁵; 2³S), 0.075 611 008 (u = 7 × 10⁻⁷; 2³P)**. The 2³S sequence is not monotone (0.332 506, 0.332 549, 0.332 534 for the last three bases; spread 4.4 × 10⁻⁵): the functional weights the density near the nucleus as 1/r² after subtracting its value and slope, and the basis does not impose the cusp. It moves c₁ by at most 1.4 × 10⁻⁵.
- Plausibility at Z = 2 against PYP21 Table 4 (Q₅₇ = 25.511 837, 24.525 751; Q₁ = 16.592 071, 15.819 309): Q̃₅₇/Z⁴ = −1.2807 (2³S), −1.2084 (2³P); leading order −1.4149, −1.2066; with the first order −1.2486, −1.1688. For 2³P the first order overshoots, as Q₁ does for 2³P at Z = 2 (16 → 15.31 against 15.82). Not a precision test.

**Cold review (this run).** A helper agent of this run computed Q₅₁,₁ and the orbit–orbit term with its own code and method. It did not read this directory or see our numbers, and this was not a blind `checker` task, so the claim stays `derived`. Its scripts stayed in its scratch directory, so this is a recorded cross-check, not evidence anyone can rerun.
- Q₅₁,₁ for 2³P: it projected the first-order equation on 1s(r₂), solved the resulting p-wave equation with an exact Green's function (r e^(−r/2) and an Ei-type second solution), and took the slope at the nucleus from one mpmath integral; a separate Chebyshev-collocation solve gives the same slope to about 10⁻¹¹. Result **−0.160 382 667 70**, 7 × 10⁻¹⁰ from ours (u = 2 × 10⁻⁷). It identified the closed form −2617/19683 − (512/6561) ln 2 + (637/26244) ln 3 by PSLQ (residual 2 × 10⁻⁴¹; an identification, not a proof). Calibrations: E₁ = 1481/6561 and the exact Hellmann–Feynman coefficient of ⟨1/r₁⟩.
- Q₅₁,₁ = 0 for 2³S, by the same angular-momentum argument as ours.
- OO₀ = 160/6561 (2³P) and 0 (2³S), exactly, by a different route: in momentum space the kernel is transverse, so the direct term vanishes and only the transverse part of the exchange current b∇a contributes (zero for two s orbitals, whose current is radial). Monte Carlo of the full integral, without the direct/exchange algebra: 0.024 376 ± 0.000 010 and 0.000 007 ± 0.000 010. One step (that J = −a∇b gives the same as b∇a) was used analytically; its code check timed out.
- E₄,₁ was not part of the review; it has the published check (YP10) instead.

**c₁⁽⁷,¹⁾ with everything but S_HR,₁ ([c1_first_order.py](c1_first_order.py), output [c1_first_order_output.txt](c1_first_order_output.txt)):**
- **2³S: c₁⁽⁷,¹⁾ = −0.233 934 (u = 9 × 10⁻⁶) + (2/3π) S_HR,₁**;
- **2³P centroid: −0.235 891 (u = 2 × 10⁻⁶) + (2/3π) S_HR,₁**.
Agreement with YPP23 Table 2's −0.482 89(4) (2³S) would need S_HR,₁ = −1.173. That number is a target for the next run, **not a result**; S_HR,₁ has not been computed.

**S_HR, started ([s_hr_lo.py](s_hr_lo.py), output [s_hr_lo_output.txt](s_hr_lo_output.txt)).** YPP23 eq:3 ends with + 2⟨H_R′ (E₀ − H₀)′⁻¹ H_R⟩ inside (1/3π)[…] (line 230); H_R as in route B above, H_R′|φ⟩ = −2Z Σₐ (rₐ·∇ₐ/rₐ³)|φ⟩ (lines 323–336). Both are defined by their action on an eigenstate.
- **Reading (judgment):** the matrix element is ⟨H_R′φ| R |H_Rφ⟩, both operators acting on the eigenstate. Applied to the intermediate state R H_Rφ instead, H_R′ gives a divergent sum: R H_Rφ ~ −½ ln r at the nucleus, because H_Rφ ~ −φ(0)/(4r²) there. A first version did that and grew with the basis (9.3, 11.3).
- Check of the leading value S_HR,₀: c₀⁽⁷,¹⁾ is analytic (YPP23 eq:27, (1/π)[A₆₁(1s) + A₆₁(nl)/n³]) and printed in Table 2 (1.913 246 for 2³S; checked transcription S5/S6). With every other leading value exact (including this run's Q₅₁,₀ and Q̃₅₇,₀), c₀⁽⁷,¹⁾ = 1.142 855 127 + (2/3π) S_HR,₀ for 2³S, so agreement needs S_HR,₀ = 3.630 381. The channel solve gives (exact per basis):
  - 2³S: S_HR,₀ = 3.4290, 3.4994, 3.5334, 3.5533 for n × n bases with n = 8, 12, 16, 20 (64 to 400 functions), and 3.5542 with an extra block (445). The differences fit a 1/n law (ratios 2.08 and 1.70; 2.0 and 1.67 for 1/n). Extrapolation (estimate; the model is a judgment): S + c/n + d/n² through n = 12, 16, 20 gives **3.630 16**, so c₀⁽⁷,¹⁾ = **1.913 20**; the c/n model through the last two gives 3.633 12 (c₀ = 1.913 83). YPP23 Table 2: **1.913 246**, which needs 3.630 381.
  - 2³P centroid: 2.7568, 2.8334, 2.8703, 2.8918 (80 to 500 functions); extrapolated 2.974 03 (c/n + d/n²) or 2.978 00 (c/n), so c₀⁽⁷,¹⁾ = **1.698 75** or 1.699 59. Table 2 prints 2³P₀ (1.705 367) and 2³P₂ (1.695 420), not the centroid. Since eq:27 is one-electron and ³P₀, ³P₂ are (1s 2p₁/₂) and (1s 2p₃/₂) at leading order, the centroid is (c₀(P₀) + 2c₀(P₂))/3 = **1.698 736** (*judgment*, reasoning in the script).
  - So **c₀⁽⁷,¹⁾ agrees in both states** (differences 5 × 10⁻⁵ and 1.4 × 10⁻⁵), well inside the spread of the two extrapolation models (6 × 10⁻⁴ and 8 × 10⁻⁴). This checks, at leading order, every input of eq:3's Z⁶ part together: the exact leading values of runs 1–3 (including Q₅₁,₀ = 0 and 1/16, Q̃₅₇,₀, Q₂₄,₀, E₄,₀), the transcription of eq:3, and the reading of S_HR. It does not check the first-order coefficients, and the extrapolation is an estimate.
  - For S_HR,₁ this convergence is not good enough: see section 6, item 1.

## 4d. Run 4: S_HR from closed-form Dalgarno–Lewis functions; c₁⁽⁷,¹⁾ complete for 2³S (agrees with YPP23) and the 2³P centroid

**Method ([s_hr_dl.py](s_hr_dl.py), [s_hr_first_order.py](s_hr_first_order.py)).** Run 3's basis value of S_HR,₀ converged like 1/n because h′ψ₀ and h_Rψ₀ behave like 1/r² at the nucleus, so the resolvent turns them into functions with ln r, which r^i e^(−γr) bases cannot represent. Run 4 removes the resolvent from the basis altogether.
- At leading order ψ₀ = A[u(1)v(2)] (u = 1s, v = 2s or 2p), H₀ is separable, and both operators act on ψ₀ as sums of **one-body** operators: h′ = −2Σₐ rₐ⁻²∂ₐ, and h_R⁰[u v] = [o_u(1) + o_v(2)] u v with o_x = −½(ε_x + 1/r)² − ¼ r⁻²∂_r. The second holds because ¼∇₁²∇₂² u v = (ε_u + 1/r₁)(ε_v + 1/r₂) u v and −½(a + b)² + ab = −½(a² + b²) with a = ε_u + 1/r₁, b = ε_v + 1/r₂ (run 3's operator h_R⁰; the code checks ⟨h_R⁰⟩ = E₄,₀ = −21/128 and the one-electron means are the Dirac values −1/8, −5/128, −7/384).
- Then R₀(Oψ₀) = A[w_u(1)v(2) + u(1)w_v(2)] exactly, with the one-electron Dalgarno–Lewis (DL) function w_x = (ε_x − h)′⁻¹(O − ⟨O⟩_x)x. Reason: (E₀ − H₀)[w_u(1)v(2)] = [(ε_u − h)w_u](1)v(2); the sum is orthogonal to ψ₀; and 1s2s ³S and 1s2p ³P are the only states at E₀ in their symmetry, so the reduced resolvent is unique.
- The four DL functions per state (w′_x for h′, w^R_x for o_x) are solved **exactly** by an ansatz e^(−γr)[P(r) + ln r Q(r)] (SymPy, rational coefficients plus γ_E and ln 2 from the orthogonality condition). The ODE residual is checked to be identically zero and ⟨x|w_x⟩ = 0 exactly. They are printed in [s_hr_dl_output.txt](s_hr_dl_output.txt); for example w^R_1s = e^(−r)[3/4 − (γ_E + ln 2)/2 − ½ ln r].

**S_HR,₀, exact.** S₀ = ⟨h′ψ₀|χ_R⟩ with χ_R = R₀h_R⁰ψ₀; all integrals are one-electron, ∫rⁿ lnᵏr e^(−γr) dr in closed form. γ_E, ln 2 and ln 3 cancel:
- **2³S: S_HR,₀ = 169379/46656 = 3.630 379 801**; YPP23 Table 2's c₀⁽⁷,¹⁾ = 1.913 246 needs 3.630 381 (run 3). Difference −1.2 × 10⁻⁶, inside the rounding of the printed c₀ (±5 × 10⁻⁷ in c₀ is ±2.4 × 10⁻⁶ in S₀).
- **2³P centroid: S_HR,₀ = 571/192 = 2.973 958 333**; the centroid (c₀(P₀) + 2c₀(P₂))/3 = 1.698 736 needs 2.973 959. Difference −6.7 × 10⁻⁷, inside the rounding.
- So c₀⁽⁷,¹⁾ = 1.913 245 6 (2³S) and 1.698 735 4 (2³P centroid) with every input exact. Both agree with Table 2 to all printed digits. This replaces run 3's extrapolated check (section 4c). It confirms the reading of S_HR (both operators act on the eigenstate) and run 3's centroid judgment (P₀ + 2P₂)/3 for c₀.

**S_HR,₁: the formula.** S(λ) = ⟨h′φ_λ|R_λ|h_R(λ)φ_λ⟩ with R_λ = (E_λ − H_λ)′⁻¹. Differentiating R(E − H) = Q = 1 − |φ⟩⟨φ| (with Rφ = 0) gives dR/dλ = R(V − E₁)R − |ψ₀⟩⟨ψ₁|R − R|ψ₁⟩⟨ψ₀| at λ = 0 (ψ₁ = dφ/dλ, ⟨ψ₀|ψ₁⟩ = 0). [s1_formula_check.py](s1_formula_check.py) checks it in code (output [s1_formula_check_output.txt](s1_formula_check_output.txt)): on random real symmetric H₀, V with non-symmetric A (like h′) and B(λ) = B₀ + λB₁, the formula below agrees with Richardson-extrapolated finite differences of S(λ) from exact diagonalization to 4 × 10⁻⁹ (relative), while dropping one projector term gives 2 × 10⁻². The same script checks that χ′ and χ_R satisfy the two-electron equation (E₀ − H₀)χ = Oψ₀ − ⟨O⟩ψ₀ on the term dicts (h_R⁰ in its operator form, not the one-body reduction) to 10⁻⁴⁰. With ⟨ψ₀|χ⟩ = 0 this shows χ = R₀Oψ₀ directly. Hence S₁ = T1 + T2 + T3 + T4a + T4b + T4c:
- T1 = ⟨h′ψ₁|χ_R⟩, T2 = ⟨χ′|h_R⁰ψ₁⟩ (χ′ = R₀h′ψ₀; h_R⁰ in its operator form on ψ₁), T3 = ⟨χ′|h_R¹ψ₀⟩ with h_R¹ = −(ε₀ + 1/r₁ + 1/r₂)(E₁ − 1/r₁₂) + orbit–orbit, T4a = ⟨χ′|(V − E₁)|χ_R⟩, T4b = −⟨h′ψ₀|ψ₀⟩⟨ψ₁|χ_R⟩, T4c = −⟨χ′|ψ₁⟩⟨h_R⁰⟩₀.
- No resolvent is expanded in a basis. T3 and T4a use only closed forms. Their two-electron integrals with r_<^k/r_>^(k+1) and ln r factors use ∫₀^∞dx x^p e^(−ax)∫₀^x dy y^q e^(−by) = Γ(p+q+2)/((q+1)(a+b)^(p+q+2)) ₂F₁(1, p+q+2; q+2; b/(a+b)), with the logarithms as derivatives in p, q (mpmath, 40 digits). Self-tests: the log-free cases agree with pair_function.K's exact rationals to 10⁻³¹, and a log case agrees with direct quadrature to 10⁻²⁹. T1, T2, T4b and T4c use ψ₁ from pair_function.py (the state's own channel, exact rational solve per basis).
- The orbit–orbit part of T3 (OO = −½p₁ⁱKⁱʲp₂ʲ, K = (δⁱʲr² + rⁱrʲ)/r³, the λ¹ part of H_R) vanishes for 2³S. χ′ and ψ₀ are both s–s functions, and the angular average of the kernel between two radial gradients vanishes at every r₁, r₂, for any radial functions. Run 2 checked this exactly in code for the kernel (rⁱrʲ + δⁱʲr²)/r³ (tests/test_h2_gradient_lo.py, `test_s_wave_angular_average_vanishes_exactly`). That is the orbit–orbit kernel itself; Q₂₄'s kernel is it times 1/r₁. For 2³P it does not vanish. It is computed separately, by quadrature ([oo_t3_3p.py](oo_t3_3p.py), below).

**S_HR,₁, results ([s_hr_first_order_output.txt](s_hr_first_order_output.txt), about 1 minute).** Values are estimates; u = largest difference between the largest basis and the two next-largest.

| Basis (functions) | 2³S S₁ | 2³P S₁ without orbit–orbit |
|---|---|---|
| 64 / 80 | −1.173 220 56 | −0.239 445 15 |
| 144 / 180 | −1.173 115 06 | −0.239 493 74 |
| 256 / 320 | −1.173 117 64 | −0.239 500 84 |
| 400 / 500 | −1.173 117 95 | −0.239 502 83 |
| 445 | −1.173 118 34 | — |

- **2³S: S_HR,₁ = −1.173 118 3 (u = 7 × 10⁻⁷).** The parts: T1 = −1.896 639, T2 = −0.882 391, T3 = −0.322 816 0, T4a = −0.121 488 5, T4b = 1.435 119, T4c = 0.615 096. T1 and T2 each moved by about 2 × 10⁻⁶ in the last step and mostly cancel.
- 2³P: S_HR,₁ without the orbit–orbit part of T3 = −0.239 503 (u = 9 × 10⁻⁶).
- **Orbit–orbit part of T3 for 2³P ([oo_t3_3p.py](oo_t3_3p.py), output [oo_t3_3p_output.txt](oo_t3_3p_output.txt), about 1.5 minutes).** T3_OO = −½∫(∂₁ᵢχ′)Kⁱʲ(∂₂ⱼψ₀)d⁶r / ⟨ψ₀|ψ₀⟩, with χ′ from s_hr_dl.py in Cartesian form and M-averaged. It uses run 2's reduction to (r₁, r₂, r₁₂) and composite Gauss–Legendre panels, graded towards r = 0 for the ln r of w′_1s. Checks through the same pipeline: ⟨ψ₀|ψ₀⟩ = 64π² to 12 digits, and ⟨p₁Kp₂⟩₀ = −320/6561 (run 3's OO₀ = 160/6561) to 3.7 × 10⁻⁸ at 32 nodes. ⟨χ′|p₁Kp₂|ψ₀⟩/N = 0.018 060 9, 0.018 065 8, 0.018 067 76, 0.018 068 11 at 12, 16, 24, 32 nodes. **T3_OO = −0.009 034 05 (u = 1.7 × 10⁻⁷**, half the last difference; an estimate).
- **2³P centroid: S_HR,₁ = −0.248 537 (u = 9.3 × 10⁻⁶).**

**c₁⁽⁷,¹⁾ ([c1_71_result.py](c1_71_result.py), output [c1_71_result_output.txt](c1_71_result_output.txt)).** It adds (2/3π)S_HR,₁ to run 3's known part:
- **2³S: c₁⁽⁷,¹⁾ = −0.482 877 (u = 9.4 × 10⁻⁶).** YPP23 Table 2 (S5/S6-checked transcription): **−0.482 89(4)**. Difference +1.3 × 10⁻⁵, 0.3 combined uncertainties: **they agree.** The S_HR,₁ the published value implies is −1.173 18; ours is −1.173 118.
- **2³P centroid: c₁⁽⁷,¹⁾ = −0.288 632 (u = 4 × 10⁻⁶)**, complete but **not compared**. Table 2 prints 2³P₀ and 2³P₂ only, and at first order in 1/Z the combination (P₀ + 2P₂)/3 = −0.293 13 need not be the centroid, because two-body spin terms enter. So the J-dependent terms (section 6) are needed before any 2³P comparison.

**2³P₀ and 2³P₂, conditional on published J-dependent terms ([fs_log_compare.py](fs_log_compare.py), output [fs_log_compare_output.txt](fs_log_compare_output.txt)).** YPP23 builds its 2³P₀,₂ values as centroid + "the corresponding corrections to the fine structure from Ref. pachucki:10:hefs" (lines 494–499). That reference is arXiv:1001.5116v2. Its Table `tab:E7` lists the ln[(Zα)⁻²] coefficient ℰ⁽⁷⁾_log/Z⁶ for the intervals (0,1) and (0,2) at Z = 2…10, plus the exact Z → ∞ value. This is a hand transcription; a mechanical reading of the LaTeX rows (`--source`) agrees, but no blind checker has re-transcribed it. Levels: E₀ − E_c = (3ν₀₁ + 5ν₀₂)/9 and E₂ − E_c = −(ν₀₂ + 3ν₁₂)/9, taking interval (J, J′) = E(P_J) − E(P_J′) (*judgment* from the caption).
- Leading order: our exact centroid c₀ plus the exact Z → ∞ values gives 1.705 366 8 (P₀) and 1.695 419 8 (P₂). Table 2 prints 1.705 367 and 1.695 420 (differences −1.6 × 10⁻⁷, rounding). The printed values satisfy ν₀₂ = 3ν₀₁ (0.009 947 against 3 × 0.003 316), which is exactly why run 3's (P₀ + 2P₂)/3 equals the centroid at leading order.
- First order: our centroid c₁⁽⁷,¹⁾ = −0.288 632 plus a₁, the 1/Z coefficient of a fit of the PRL table (y = a₀ + a₁/Z + … + a_K/Z^K, a₀ fixed to the exact value; an *estimate*). With K = 4, 5, 6: P₀ −0.367 93, −0.367 97, −0.368 04 against Table 2's **−0.368 03(5)**; P₂ −0.255 71, −0.255 70, −0.255 67 against **−0.255 68(5)**. K = 3 is off by 1.3 × 10⁻³ and 3 × 10⁻⁴, so the fit model matters at that level.
- So **our 2³P centroid is consistent with Table 2's 2³P₀ and 2³P₂ to about 10⁻⁴**, the spread of the fits. This is conditional on the published J-dependent input. It is not an independent check of that input; computing it ourselves from eq. `E7log` is section 6(b).

**Cold review (this run).** A helper agent of this run recomputed S_HR,₀ and S_HR,₁(2³S) with its own code and method. It did not read this directory, and it did not see these numbers: it reports that the only lead material in its context was the session's starting commit subjects (run 3), which contain no values of these quantities. This was not a blind `checker` task, so claim P-032 stays `derived`. Its scripts stayed in its scratch directory, so this is a recorded cross-check, not rerunnable evidence.
- S_HR,₀ = **169379/46656** (2³S) and **571/192** (2³P), exactly (SymPy). It got each from two expressions (the Green's function on the h′ side and on the h_R side), plus a float quadrature to 1.5 × 10⁻¹³. Its own reduction: h_R⁰φ₀ = [−17/128 + Σₐ Oₐ]φ₀ with O = −½r⁻² − ¼r⁻²∂_r − ε_orb/r. That is our one-body form up to constants absorbed by the projection.
- S_HR,₁(2³S) = **−1.173 117 972 9** (its estimate; spread 10⁻⁹ over Laguerre exponents, basis sizes 40–100 per electron and grid parameters). It used the same structure as here: closed-form χ′, χ_R, and only the smooth ψ₁ expanded, but with its own basis and integration on a log-mapped grid. Ours: −1.173 118 34 (u = 7 × 10⁻⁷); difference 3.7 × 10⁻⁷, inside u. Its terms against ours (largest basis; in brackets the 400-function basis):
  - T1 −1.896 640 859 (ours −1.896 638 7 [−1.896 640 857]);
  - T2 −0.882 388 299 (ours −0.882 390 8 [−0.882 388 274]);
  - T3 −0.322 815 997 615, T4a −0.121 488 473 036 and T4b 1.435 119 279 907, all equal to ours to about 10⁻¹²;
  - T4c 0.615 096 375 478 (ours 0.615 096 375 483).
  So our extra block (the 445-function basis) moved T1 and T2 by about 2 × 10⁻⁶ each, in opposite directions; the 400-function sum is within 3 × 10⁻⁸ of the reviewer's. This changes c₁⁽⁷,¹⁾ by less than 10⁻⁷.
- Its own derivation of the first-order formula matches a 5-point finite difference on a random 9 × 9 model to 10⁻¹¹. It found the orbit–orbit contribution zero for 2³S by the transverse-kernel argument, plus a numerical angular average (10⁻³¹).
- A cruder independent route (everything in one basis, H(λ) diagonalized, finite difference in λ, extrapolated in 1/M) gave S₀ ≈ 3.630 38 and S₁ ≈ −1.173 11 to −1.173 21.
- Follow-up, 2³P (same helper, same rules, asked after its first report; it had still seen none of our numbers):
  - **S_HR,₁(2³P centroid) = −0.248 536 594** (spread 3 × 10⁻⁹ over basis sizes 50–100, exponents and grids). Ours: −0.248 536 884 (u = 9.3 × 10⁻⁶); difference 2.9 × 10⁻⁷.
  - **Orbit–orbit part −0.009 034 138 0**, semi-analytic: only the s↔p exchange currents survive; the angular reduction gives the Legendre-1 kernel 2/r_> − (2/5)r_<²/r_>³, checked by direct and 3-D angular quadrature, and by 160/6561 for OO₀. Ours, by quadrature: −0.009 034 055 (u = 1.7 × 10⁻⁷); difference 8 × 10⁻⁸.
  - Its parts against ours:
    - T4a −0.010 497 419 750, T4b 0.800 052 643 677, T4c 0.019 548 344 738, and T3 without orbit–orbit −0.091 818 790 292: all equal to ours to about 10⁻¹².
    - T1 −0.911 315 121 (ours −0.911 314 023) and T2 −0.045 472 113 (ours −0.045 473 585): basis differences of about 10⁻⁶, inside our u.
  - Its crude all-in-one-basis finite difference gave −0.248 56 to −0.248 58, and S₀ = 2.973 952–2.973 956.
  - With its values our c₁⁽⁷,¹⁾(2³P centroid) is unchanged at −0.288 632.
- Not reviewed: the fs_log_compare step (published input).

**What the 2³S agreement means** (*judgment*):
- (i) It checks together every first-order input of eq:3 from runs 1–4: the transcription of eq:3, the Breit coefficient E₄,₁, Q₅₁ with C4a's rule, Q̃₅₇, the seven pair-function coefficients, Q₂₄, and S_HR,₁. An error in any one would have to be cancelled by another to about 10⁻⁵.
- (ii) YPP23's c₁⁽⁷,¹⁾, which their text suggests comes from a fit over Z = 2 to 12 (section 1), is confirmed by a direct perturbative calculation for 2³S at the 3 × 10⁻⁵ level.
- (iii) For R2 and H1 this closes one route. Their 1/Z¹ deviation in the all-order comparison cannot come from an error in the subtracted c₁⁽⁷,¹⁾ for 2³S. What remains for the all-order comparison is c₁⁽⁷,⁰⁾ (eq:4, with β_L's 1/Z coefficient) and the all-order data themselves.

**Comparison with H1** (helium/allorder-crosscheck/h1/REPORT.md):
- H1's robustness variant CR2 released c₁⁽⁷,¹⁾ in the all-order fit. The fitted extra single log was +0.07 ± 0.14 for 2³S (REPORT.md, the paragraph after its robustness table; R2's X2 found the same). The direct value now fixes that extra log at +1.3 × 10⁻⁵ ± 4 × 10⁻⁵ (ours minus YPP23's). That is consistent with H1's fit and 10⁴ times tighter.
- So fixing c₁⁽⁷,¹⁾ at YPP23's value, as R2 and H1's primary fit do (CR0), is justified for 2³S. For 2³S, variant CR2 (D = −0.69, U = 0.93) no longer needs to be weighed: the coefficient it released is now known directly (*judgment*).
- Not settled: H1's split of c₁⁽⁷,¹⁾ into radiative and two-photon parts (c₇₁,N). The total says nothing about the split; section 5 explains why E_exch's share (−0.0709 for 2³S, run 1) is a convention-dependent stand-in.
- 2³P₀ and 2³P₂ are not compared yet (J-dependent terms).

## 4e. Run 5: our own J-dependent log terms; c₁⁽⁷,¹⁾ for 2³P₀ and 2³P₂

**Source and transcription ([fs_log_terms.py](fs_log_terms.py)).** YPP23 builds its 2³P₀,₂ values as the centroid plus "the corresponding corrections to the fine structure from Ref. pachucki:10:hefs" (lines 494–499). That is Pachucki & Yerokhin, PRL 104, 070403 (2010), arXiv:1001.5116v2 (`main.tex`, e-print SHA-256 4d453203…8971a4, re-downloaded this run, hash as recorded in run 4). Its eq. `E7log` (lines 240–256):

ℰ⁽⁷⁾_log = ln[(Zα)⁻²] [ (2Z/3)⟨i p₁×δ³(r₁)p₁·σ₁⟩ − ¼⟨(σ₁·∇)(σ₂·∇)δ³(r)⟩ − (3/2)⟨i p₁×δ³(r)p₁·σ₁⟩ + (8Z/3)⟨H⁽⁴⁾_fs (E₀ − H₀)′⁻¹ [δ³(r₁) + δ³(r₂)]⟩ ].

H⁽⁴⁾_fs is "Eq. (3) of Ref. pachucki:09:hefs" = arXiv:0905.3046 (`fine_yer_submitted.tex`, e-print SHA-256 eadb5de5…d47167b). In that arXiv version, eq. (3) (label `fs2`, line 183) is the split H_fs = H⁽⁴⁾_fs + H⁽⁵⁾_fs + …, so H⁽⁴⁾_fs is its eq. (1) (lines 152–170) with a_e = 0: spin–spin (¼)[σ₁·σ₂/r³ − 3σ₁·r σ₂·r/r⁵], spin–orbit (Z/4)Σₐ rₐ×pₐ·σₐ/rₐ³, spin–other-orbit (1/(4r³))[(σ₂ + 2σ₁)·r×p₂ − (σ₁ + 2σ₂)·r×p₁]. A mechanical reading (`--source main.tex fine_yer_submitted.tex`) parses the four terms of `E7log` (signs, coefficients, operators) and agrees with the transcription used, and finds all four pieces of H_fs verbatim. Not yet re-transcribed blind by a `checker` task.

**Reading (judgment, then checked).** The operators are taken literally: electron 1 only where the formula writes p₁, σ₁, with no implied sum over electrons. At leading order only the first term survives, and the literal reading reproduces the paper's exact Z → ∞ values. A sum over electrons would double them.

**Method.** Z-scaled units. The leading-order ³P_J states are built explicitly (Cartesian hydrogenic 1s and 2p, Clebsch–Gordan coupling to the triplet, spinors as 4-vectors). Each operator is evaluated for every M_J (they agree). Angular integrals use exact sphere moments, radial integrals are exact (SymPy). The four terms:
- A = ⟨i p₁×δ³(r₁)p₁·σ₁⟩ (Z⁵; enters as (2Z/3)A, so Z⁶). Exact: A₀ = 1/(32π), 1/(64π), −1/(64π) for J = 0, 1, 2. That is A₀ = −(Q₅₁,₀/(4π))⟨L·S⟩_J with run 3's Q₅₁,₀ = 1/16 (checked in code). First order: in a pure triplet with L = 1 only the (l₁, l₂) = (1, 0) part of the slope at r₁ = 0 enters the cross term, and it has the leading spin–angle structure, so A₁ = −(Q₅₁,₁/(4π))⟨L·S⟩_J with run 3's Q₅₁,₁ = −0.160 382 67 (the argument is in the script's docstring; the leading-order identity is checked in code, the first-order one is not checked separately).
- B = ⟨(σ₁·∇)(σ₂·∇)δ³(r)⟩ (Z⁵, leading order only). Exact: B₀ = −37/(972π), 25/(972π), 1/(4860π). Its J-centroid 13/(2916π) is not zero (the scalar part (1/3)σ₁·σ₂∇²δ³(r)), and the rest has the spin–spin pattern (5/3, −5/6, 1/6) (test).
- C = ⟨i p₁×δ³(r)p₁·σ₁⟩ (Z⁵, leading order only). Exact: C₀ = 1/(81π), 1/(162π), −1/(162π) = −⟨L·S⟩_J/(162π).
- D = ⟨H⁽⁴⁾_fs R₀ [δ³(r₁) + δ³(r₂)]⟩. Its one-body spin–orbit part scales as Z⁴, so (8Z/3)D could reach Z⁶. But D₀ = 0: R₀δψ₀ = A[w_δ(1) 2p(2)] with w_δ orthogonal to 1s, spin–orbit gives zero on s waves, and ⟨1s|SO|2p⟩ = 0 (code: S_D,0 = −5 × 10⁻³³). So D contributes only at first order: D₁.

**D₁, the one-body spin–orbit part ([fs_log_d1.py](fs_log_d1.py)).** Only triplet intermediate states occur, because δ, R₀ and H₀ are spin-independent and both states are triplets. So σₐ → S, the 2¹P₁ level is never reached, and every piece equals κ⟨L·S⟩_J with κ the M_L = 1, z-component matrix element (projection theorem). In the (0,1) channel, X_z = (1/4)r_p⁻³. Run 4's first-order formula (checked in code by s1_formula_check.py) is used with h′ → B = δ³(r₁) + δ³(r₂) on the bra and h_R → (1/4)r⁻³ on the ket. Closed-form DL functions:
- w_SO(2p) = e^(−r/2)[−1/4 + (γ_E/12 − 31/144)r + r²/48 + (r/12) ln r], mean 1/96;
- w_δ(1s) = e^(−r)[−1/(2πr) + (2γ_E + ln 4 − 5)/(2π) + r/π + (ln r)/π], mean ⟨δ³⟩ = 1/π. The ODE holds identically for r > 0, the 1/r coefficient is fixed by ∇²(1/r) = −4πδ³, and ⟨1s|w_δ⟩ = 0.
- T4a (closed form) = 0.001 799 318; T1, T2, T4b, T4c use run 2's ψ₁. **κ₁ = 0.004 261 60 (u = 3.3 × 10⁻⁷; bases of 80 to 500 functions; an estimate).**

**D₁, the two-body part T3 ([fs_log_t3.py](fs_log_t3.py)).** The spin–other-orbit and spin–spin terms of H⁽⁴⁾_fs are one order down (λ¹), so they enter at leading order: T3 = ⟨χ_δ|H_fs,2-body|ψ₀⟩. Projected onto the triplet (checked numerically to 10⁻¹⁵): SOO → S·Y with Y = −(3/(4r³)) r×(p₁ − p₂), and SS → −(3/2)Σᵢⱼ ½{Sⁱ,Sʲ}Qⁱʲ/r⁵. The reduced spatial elements come from rotationally invariant contractions over the Cartesian p multiplets (κ_SOO for ⟨L·S⟩, τ for the rank-2 part, with Σᵢⱼ Tr TⁱʲTⁱʲ = 5). They are integrated by run 4's (r₁, r₂, r₁₂) quadrature pipeline, which reproduces ⟨ψ₀|ψ₀⟩ = 64π² per M to all printed digits. The 1/r³ kernels are integrable because both functions vanish linearly at r₁ = r₂. J factors come from explicit 9 × 9 matrices: ⟨L·S⟩ = −2, −1, 1 and ⟨Σ Tⁱʲ{Sⁱ,Sʲ}/2⟩ = 5/3, −5/6, 1/6. **κ_SOO = 0.004 222 610 (u = 4 × 10⁻⁸), τ = 0.002 191 635 (u = 2 × 10⁻⁸)**, both estimates from 16, 24, 32 nodes.

**Assembly ([fs_log_result.py](fs_log_result.py), output [fs_log_result_output.txt](fs_log_result_output.txt)).** ℰ⁽⁷⁾_log/[Z⁶ ln(Zα)⁻²] = c₀(J) + c₁(J)/Z + …, with c₀(J) = (2/3)A₀ and c₁(J) = (2/3)A₁ − B₀/4 − (3/2)C₀ + (8/3)[κ₁⟨L·S⟩_J + T3(J)]:

| Level | c₀ | c₁ (u) |
|---|---|---|
| P₀ | 1/(48π) = 0.006 631 5 | −0.079 742 6 (2 × 10⁻⁶) |
| P₁ | 1/(96π) = 0.003 315 7 | −0.028 821 7 (1 × 10⁻⁶) |
| P₂ | −1/(96π) = −0.003 315 7 | +0.032 603 0 (1 × 10⁻⁶) |

- **(i) Against the published table.** Leading-order intervals: (0,1) = 1/(96π) = 0.003 315 7 and (0,2) = 1/(32π) = 0.009 947 2, against Table `tab:E7`'s exact Z → ∞ values 0.003 316 and 0.009 947. First-order intervals: (0,1) −0.050 921 and (0,2) −0.112 346 (u ≈ 3 × 10⁻⁶). The 1/Z coefficients of fits of that table (Z = 2…10, a₀ fixed, K = 4, 5, 6 terms; estimates) are −0.050 854, −0.050 884, −0.050 941 and −0.112 222, −0.112 270, −0.112 370. Ours lie inside the fits' spread, 2 × 10⁻⁵ from the K = 6 fit. Each of the four pieces is needed: without D₁ the first-order intervals would be −0.006 and −0.031.
- **(ii) c₁⁽⁷,¹⁾ for the levels.** As YPP23 does, level = centroid + fine-structure offset. The offset is c₁(J) minus the J-centroid of c₁ (−0.000 354 8, the scalar part of term B, which belongs to the centroid formula). **2³P₀: −0.288 632 − 0.079 388 = −0.368 020 (u = 8 × 10⁻⁶) against Table 2's −0.368 03(5); 2³P₂: −0.288 632 + 0.032 958 = −0.255 674 (u = 6 × 10⁻⁶) against −0.255 68(5). They agree** (0.18 and 0.10 combined uncertainties). Leading order: 1.705 366 9 and 1.695 419 7 against 1.705 367 and 1.695 420. Uncertainties are linear sums, with the offset's doubled (conservative).
- What it checks (*judgment*): run 4's centroid c₁⁽⁷,¹⁾ (−0.288 632) together with our own fine-structure log terms reproduces both printed 2³P levels. So YPP23's fitted c₁⁽⁷,¹⁾ is confirmed by a direct calculation for all three levels, and run 4's conditional route (fs_log_compare.py, borrowed numbers) is no longer needed. It also confirms that the fine-structure part YPP23 added is the PRL's `E7log` read literally. For R2 and H1: the c₁⁽⁷,¹⁾ they subtract is right in all three states, so their 1/Z¹ deviation cannot come from it.
- Against H1 (helium/allorder-crosscheck/h1/REPORT.md, robustness table; h1_output.txt section 4): its variant CR2 released c₁⁽⁷,¹⁾ and gave D = −0.69, −0.70, −0.57 (2³S, 2³P₀, 2³P₂) with U (R2 rule) = 0.93, 1.36, 1.31. H1 printed the fitted extra single log only for 2³S (+0.07 ± 0.14; run 4 fixed it at +1.3 × 10⁻⁵ ± 4 × 10⁻⁵). For 2³P₀ and 2³P₂ the direct values now fix it at +1.0 × 10⁻⁵ and +5.7 × 10⁻⁶ (ours minus YPP23's, each within about 6 × 10⁻⁵ combined). So variant CR2 need not be weighed in any of the three states, and fixing c₁⁽⁷,¹⁾ as R2 and H1's primary fits do is justified (*judgment*). H1's radiative/two-photon split of c₁⁽⁷,¹⁾ (c₇₁,N) is still not settled by the totals (section 5).

**Also in run 5: YPP23 eq:4 transcribed and power-counted ([e70_parts.py](e70_parts.py), output [e70_parts_output.txt](e70_parts_output.txt)).** This is the first step towards c₁⁽⁷,⁰⁾. eq:4 (lines 236–289) and E_sec (lines 315–321) are hand-transcribed. A mechanical reading of the same lines with C0's converter, after pre-substitutions for Q̃ᵢ, E₄, β_L, C₄₀, E_sec and the three second-order matrix elements, gives **difference 0 for both**. E_sec = 2S_FS + (1/π)(19/45 − (2/3)ln 2)S_HR − (7/(3π))S_R3, with S_FS = ⟨H⁽⁵⁾_fs R H⁽⁴⁾_fs⟩ and S_R3 = ⟨r⁻³ R H_R⟩. Power counting (Z^p at leading order, β_L ~ Z⁰):
- p = 6 (17 terms; need first-order values): E₀²ZQ₅₃, E₀E₄, E₀ZQ₁, E₀Z²Q₁₁, E₀Z²Q₁₂, Z³Q₁, Z³β_L Q₁, Z³Q₁₅, Z²Q₂₁, Z²Q₂₂, ZQ₂₈, Z²Q₃, ZQ₄, ZQ₅₁, Z²Q̃₅₇, S_FS, S_HR. **Every one except β_L and S_FS already has its first-order value from runs 1–4** (the operators of eq:3).
- p = 5 (21 terms; leading-order values only): already known: ZQ₃, Q₆T, ZQ₁₈, ZQ₂₄, ZQ₆₂, Z²Q₁₄, Z²Q₁₆, E₀ZQ₁₃, E₄Q₇, ZQ₁Q₇, Z²B₅₀Q₁ (run 1). New: Q₂₅, Q₆₁, ZQ₅₉, ZQ₉Q₅₃, ZQ̃₅₂, Q̃₅₅, ZQ̃₅₈, Q̃₆₀, ZQ̃₆₃, S_R3.
- p = 4 (5 terms): not in c₁.
So c₁⁽⁷,⁰⁾ needs three kinds of new work. First, β_L to first order in 1/Z, the relativistic Bethe logarithm and the hard part. Second, S_FS, a spin-dependent second-order term. Z⁶ is its generic power; for 2³S the one-body spin–orbit part vanishes on the leading 1s2s function, so its true leading power there may be lower (not worked out; the two-body parts reach ³P and ³D intermediate states). Third, ten leading-order values, several of them singular two-body kernels (1/r³, 1/r⁵, p r⁻³ p) with YPP23's ln Z-free definitions (lines 298–307), where C4a's rules apply.

**Cold review (this run).** A helper agent of this run recomputed A₀, B₀, C₀ for J = 0, 1, 2 and κ₁ with its own code and method. It was given the operators and conventions, not our numbers. It did not read this directory, JOURNAL, CLAIMS or TASKS. This was not a blind `checker` task, so claim P-033 stays `derived`. Its scripts are in [cold_review_run5/](cold_review_run5/), copied unchanged. The comparison is computed in code ([compare_with_lead.py](cold_review_run5/compare_with_lead.py)):
- A₀, B₀, C₀ are identical for every J. It found them two ways: explicit 9 × 9 (M_L × M_S) matrices with Clebsch–Gordan projection, and a reduction near coalescence.
- It found the same structure: A₀ = −⟨L·S⟩/(64π), C₀ = −⟨L·S⟩/(162π), B₀ = 13/(2916π) + (31/(1458π)) × {−2, 1, −1/5}.
- It read term C as acting on electron 1 only, as we do; both electrons would double C₀.
- κ₁: its value is 0.004 261 582 977 3, an estimate. It came from 140-digit semi-analytic integrals and agrees with a separate 12-digit nested quadrature. It used no basis: closed-form one-electron DL functions, plus separability of H₀, which sums the two pair-function terms to ⟨Vφ₀|α⊗β⟩. PSLQ also identified a closed form; that is an identification, not a derivation.
- Ours minus its value is +1.45 × 10⁻⁸, which is 0.04 of our u. All of the difference is in the pair-function part: its third-order piece equals our closed-form T4a to 4 × 10⁻¹⁸.
- So our 500-function value is slightly high, even though our basis sequence increases monotonically. Our u, six times the last basis step, was conservative.
- Using its κ₁ would move c₁(J) by at most 8 × 10⁻⁸. No value is changed: the results above remain our own computation.

**Also in run 5: nine of the ten new p = 5 leading-order values ([e70_lo_quadrature.py](e70_lo_quadrature.py), output [e70_lo_quadrature_output.txt](e70_lo_quadrature_output.txt), about 1 minute).**

Method:
- H3's quadrature (helium/wavefunctions/quadrature.py) takes the leading-order 1s2s and 1s2p triplet functions as they are: each is a one-term Hylleraas function.
- It handles the 1/r³ kernels and the counterterms of Q₅₅ and Q₆₀.
- Its integrands match YPP23's Table `oprsQ` (lines 376–420, read this run).
- Scaling its definitions reproduces YPP23's Q → Q̃ split (lines 297–308) exactly. So the leading-order Q̃ values are H3's values for the Z = 1 states.
- The regularization convention is PYP20's (see section 6).

Checks:
- At quadrature orders 8 and 12, Q₇, Q₅₃, Q₁₈ and Q₆₂ agree with run 1's exact values to 5 × 10⁻¹¹ or better. The norms agree to 6 × 10⁻¹¹.
- Exact values: Q₃ = 49/108 and 1/2, as in run 1. Q̃₅₂ = 1 − (59/108) ln 2 + (8/27) ln 3 = 0.946 851 015 for 2³S, and 11/12 for 2³P. Q̃₅₂ comes from the closed form ∫rⁿe^(−λr)(ln r + γ)dr = n!/λⁿ⁺¹(Hₙ − ln λ).

- A second code path checks Q₉, Q₅₉ and Q̃₅₈ ([e70_lo_check.py](e70_lo_check.py), output [e70_lo_check_output.txt](e70_lo_check_output.txt)). It is run 4's (r₁, r₂, r₁₂) quadrature with the densities written out directly. It converges monotonically to H3's values: at 16, 24, 32 nodes it differs by −5.5, −1.2, −0.37 × 10⁻⁷ for Q₉ (both states) and by −2.8 (−3.1), −0.6, −0.2 × 10⁻⁷ for Q₅₉. For Q̃₅₈ it ends 3 × 10⁻¹² away. Its control Q₁₈ is 6 × 10⁻¹³ from run 1's exact value.

Values: estimates, with u ≤ 1 × 10⁻¹¹ from the two quadrature orders.

| | Q₉ | Q₅₉ | Q₆₁ | Q₂₅ | Q̃₅₅ | Q̃₅₈ | Q̃₆₀ | Q̃₆₃ |
|---|---|---|---|---|---|---|---|---|
| 2³S | 0.013 141 590 | 0.009 629 922 | 0.021 655 609 | 0.008 999 820 | 0.003 203 826 | 0.004 905 966 | 0.010 099 894 | −0.006 419 564 |
| 2³P | 0.025 946 896 | 0.022 331 994 | 0.036 134 730 | −0.011 885 493 | 0.009 332 265 | 0.016 808 032 | 0.025 119 481 | −0.029 289 130 |

- The nine terms, coefficient × value, sum to 0.290 292 for 2³S and 0.267 762 for 2³P. ZQ̃₅₂ dominates both.
- These sums are not a result. The p = 5 part still needs S_R3 at leading order, a second-order term with a 1/r³ vertex, and the eleven terms whose values are already known (assembly).

## 4f. Run 6: S_R3 at leading order; c₀⁽⁷,⁰⁾ and c₁⁽⁷,⁰⁾ assembled; conditional check with the published β_L

**S_R3 ([s_r3_lo.py](s_r3_lo.py), output [s_r3_lo_output.txt](s_r3_lo_output.txt), about 30 s).**
- Definition: S_R3 = ⟨r⁻³ (E₀ − H₀)′⁻¹ H_R⟩ (YPP23 E_sec, lines 315–321), with r = |r₁ − r₂| and H_R acting on the ket eigenstate. Its coefficient in E⁽⁷,⁰⁾ is −7/(3π). It is a Z⁵ term, so c₁ needs only its leading value S_R3,₀.
- Method: at leading order χ_R = R₀h_R⁰ψ₀ = A[w_u v + u w_v], with run 4's closed-form Dalgarno–Lewis functions (s_hr_dl.py). There, ⟨h′ψ₀|χ_R⟩ reproduced YPP23's c₀⁽⁷,¹⁾ exactly, which fixes the sign and the reading of R₀. S_R3,₀ = Σ_M⟨ψ₀,M|r⁻³|χ_M⟩/Σ_M⟨ψ₀,M|ψ₀,M⟩ needs no regularization, because both functions are antisymmetric and smooth at r₁ = r₂.
  - Angular reduction: Σ_M ψ_Mχ_M = P + Q cos θ₁₂ for 2³P (P = AC + BD, Q = −(AD + BC)); for 2³S it is (A − B)(C − D). It is checked against the Cartesian functions at 20 random points (10⁻¹⁶).
  - The r₁₂ integral is done in closed form by SymPy. SymPy also checks the cancellation-free form used numerically: 2m[r₁r₂(A − B)(C − D)/|r₁² − r₂²| − mQ/(r₁ + r₂)], with m = min(r₁, r₂).
  - What remains is a 2D Gauss–Legendre quadrature with the diagonal r₁ = r₂ as a panel edge and panels graded towards r = 0.
- Checks:
  - The norms equal the exact 16π² and 3 × 64π².
  - The same pipeline with χ → ψ₀ gives ⟨1/r³⟩ = Q₉,₀. It agrees with run 5's value from task H3's quadrature (a different code) to 8 × 10⁻¹⁷ (2³S) and 3 × 10⁻¹⁶ (2³P).
  - Second code path: run 4's (r₁, r₂, r₁₂) triangle quadrature of Σψχ/r₁₂³, built from the Cartesian functions. At 16, 24, 32 nodes it approaches our value monotonically from below: −3.6, −0.76, −0.25 × 10⁻⁷ (2³S) and −9.6, −2.0, −0.65 × 10⁻⁸ (2³P).
  - Round-off check ([s_r3_lo_mp_output.txt](s_r3_lo_mp_output.txt), `python s_r3_lo.py --mp 16 24`, about 4 minutes): route 1 redone in mpmath at 30 digits (nodes, weights, panel edges and functions all in mpmath). It gives S_R3,₀ = 0.008 606 015 625 345 823 69 (2³S) and 0.011 279 139 913 827 356 18 (2³P). 16 and 24 nodes per panel agree to 2 × 10⁻²¹, and the norms equal the exact values to 3 × 10⁻²². The double-precision values agree with these to the 14 decimals printed (4 × 10⁻¹⁵ and 3 × 10⁻¹⁵).
- Values (estimates): route 1 is unchanged from 16 to 32 nodes per panel (changes ~10⁻¹⁷). u = 10⁻¹³ is a stated floor for double-precision round-off (judgment). The 30-digit check shows the floor is conservative.
  - **S_R3,₀(2³S) = 0.008 606 015 625**
  - **S_R3,₀(2³P) = 0.011 279 139 914**
  - Contributions −7/(3π) × S_R3,₀ to c₁⁽⁷,⁰⁾: −0.006 391 886 and −0.008 377 277.
- Cold review (a helper agent of this run, with its own code; not a blind `checker` task, so the claim stays `derived`). It was given the definition of S_R3,₀, not our code or our numbers, and it reports that it read nothing in the repository. Its scripts are copied unchanged into [cold_review_run6/](cold_review_run6/README.md).
  - It built its own Dalgarno–Lewis functions in closed form (SymPy) and checked exactly that χ solves its defining equation; a deliberately corrupted input fails that check.
  - Two integration routes: the angular integral exactly and one radial integral analytically, the last one in mpmath at 40 to 120 digits; and a separate double-precision (r₁, r₂, r₁₂) quadrature.
  - Its S_R3,₀ agrees with ours to 5 × 10⁻²³ (2³S) and 1.3 × 10⁻²² (2³P), comparing our 30-digit values; our double-precision values differ from it by 4 × 10⁻¹⁵ and 3 × 10⁻¹⁵. The comparison is in code: [compare_with_lead.py](cold_review_run6/compare_with_lead.py).
  - It gave ⟨1/r₁₂³⟩ exactly: −3926/405 + (376/27) ln 2 + (4/81) ln 3 for 2³S and −1654/1215 + (160/81) ln 2 + (4/243) ln 3 for 2³P. Run 5's Q₉ agrees to 8 × 10⁻¹⁷ and 3 × 10⁻¹⁶.
  - PSLQ at 120 digits identified closed forms for S_R3,₀ in π², ln 2, ln 3 and (2³P only) Li₂(1/3). That is an identification, not a derivation (cold_review_run6/README.md).
  - It flagged a sign slip in the hint we gave it (∇²φ = 2(ε + 1/r)φ; correct is −2). It used the correct sign; our code does not depend on the hint. It also notes that χ is singular at the nucleus (its s parts go like ln r), so basis sets built on r^l behaviour converge slowly for it.

**Assembly ([c1_70_assembly.py](c1_70_assembly.py), output [c1_70_assembly_output.txt](c1_70_assembly_output.txt), about 40 s).**
- E⁽⁷,⁰⁾ is eq:4 with E_sec inserted (e70_parts.py). Each factor is expanded as X(Z) = Z^k(X₀ + X₁/Z), and β_L(Z) = β_L,₀ + β_L,₁/Z. SymPy takes the Z⁶ and Z⁵ coefficients.
- Inputs are read from the committed outputs of runs 1–6 or recomputed with their exact functions (list in the docstring).
- Regression check of the input collection: the same inputs put into eq:3 give c₁⁽⁷,¹⁾ = −0.482 877 (2³S) and −0.288 632 (2³P centroid), exactly run 4's values (c1_71_result_output.txt).
- B₅₀ = −21.554 47 (YPP23 line 310) enters c₁ through Z²B₅₀Q₁/(2π²). Run 1 checked that this term equals YPP23's c₁⁽⁷,⁰⁾(2loop).
- S_FS for 2³S (judgment):
  - H_fs's one-body spin–orbit part annihilates the leading 1s2s function (SymPy: (r × p)f(r) = 0). So it acts only on the first-order wave function, which costs one power of 1/Z.
  - The two-body parts are one power of Z below the one-body part.
  - So every product in ⟨H_fs⁽⁵⁾RH_fs⁽⁴⁾⟩ is O(Z⁴), and S_FS,₀ = S_FS,₁ = 0 for 2³S.
  - For 2³P the one-body part acts at leading order, so S_FS,₁ is needed there. The 2¹P₁ state is degenerate with 2³P₁ at leading order and couples to it through the (σ₁ − σ₂) part of the one-body spin–orbit term. So S_FS for the centroid needs care with the reduced resolvent (not worked out).
  - Power counting of that term (judgment): numerator Z⁴ × Z⁴, energy denominator E(2³P₁) − E(2¹P₁) ~ Z (the exchange splitting), so it grows like Z⁷, faster than the Z⁶ of eq:18. YPP23 must therefore exclude 2¹P₁ from the centroid's resolvent or treat it separately ("it mixes with the 2¹P₁ state and thus requires a separate treatment", lines 496–498). Read how YPP23 and PYP21 define the 2³P centroid's S_FS before computing S_FS,₁.
  - No such state exists for 2³S. H_fs keeps J and parity, and the only other even-parity state at E₀, 1s2s ¹S₀, has J = 0. So the reduced resolvent stays of order Z⁻² there.
- Results: c₀'s known part is exact. c₁'s known part is an estimate, its u the linear sum over the estimated inputs.

| | c₀⁽⁷,⁰⁾ | c₁⁽⁷,⁰⁾ |
|---|---|---|
| 2³S | −1.519 429 598 + (9/(8π))β_L,₀ | −1.948 447 (u = 7 × 10⁻⁶) − 0.067 317 β_L,₀ + 0.358 099 β_L,₁ |
| 2³P centroid | −1.347 256 118 + (1/π)β_L,₀ + 2S_FS,₀ | −1.869 324 (u = 9 × 10⁻⁷) − 0.027 359 β_L,₀ + 0.318 310 β_L,₁ + 2S_FS,₁ |

Inside c₁(2³S), the 21 Z⁵ terms sum to −2.278 083 and the first-order parts of the Z⁶ terms to +0.329 635.

**Conditional comparison ([c1_70_compare.py](c1_70_compare.py), output [c1_70_compare_output.txt](c1_70_compare_output.txt); `--source bethelog_helike3.tex` adds the mechanical reading).**
- The β_L source: YPP23 line 311 cites yerokhin:22:bethe = Eur. Phys. J. D 76 (2022). That is arXiv:2207.04722 (v1, `bethelog_helike3.tex`).
  - Its definition (lines 709–716), β_L = [E_L + log terms]/(Z³⟨Σₐδ³(rₐ)⟩), matches YPP23's Z³β_LQ₁/(2π).
  - Tables `tab:S` and `tab:P` (lines 624–690) list β_L for Z = 2…12, the fitted Z → ∞ value, and the analytic hydrogenic limit. That limit is −27.381 138 for 2³S and −27.341 771 for 2³P, from its Refs. jentschura:03:prl and jentschura:05:sese.
  - The hand transcription of the β_L column agrees with a mechanical reading of the LaTeX rows. No blind checker yet.
- **c₀(2³S)** with the analytic β_L,₀ = −27.381 138 is −11.324 577 4. YPP23 Table 2 prints −11.324 577 (analytic, eq:27). The difference, −3.8 × 10⁻⁷, is below the printed precision.
  - This checks every exact leading-order input of eq:4 at once: the Z⁶ terms E₀E₄, Q₁, Q₃, Q₄, Q₁₁, Q₁₂, Q₁₅, Q₂₁, Q₂₂, Q₂₈, Q₅₁, Q̃₅₇, Q₅₃ and S_HR,₀, and our transcription of eq:4. It is the analogue of run 4's c₀⁽⁷,¹⁾ check.
  - It is conditional only on the hydrogenic β_L,₀.
- **c₁(2³S)**: β_L,₁ comes from 12 polynomial fits in 1/Z of the published β_L(Z), with β_L,₀ fixed (2 to 5 terms; Z from 2, 3 or 4 up to 12).
  - The fits give 1.173 to 1.200, median 1.190 1 (an estimate).
  - So **c₁⁽⁷,⁰⁾(2³S) = 0.320 95**, u = 0.0097. That u is 0.358 (β_L,₁'s coefficient) times the full spread of the fitted β_L,₁ (0.027), plus our 7 × 10⁻⁶. It is conservative: it includes 2-term fits whose residuals are much larger than the table's printed uncertainties.
  - YPP23 Table 2 prints 0.3211(4). The difference is −1.5 × 10⁻⁴: **they agree**.
  - The value YPP23's c₁ needs, β_L,₁ = 1.1905(11), lies inside the fitted range, next to its median.
- What this means (judgment):
  - YPP23's fitted c₁⁽⁷,⁰⁾(2³S) is consistent with a direct 1/Z expansion of its own formula. All the inputs other than β_L are ours, including the ten new Z⁵ values and S_R3.
  - The check is conditional on the published β_L(Z), which we have not computed. It is also limited to about 10⁻² by the β_L fit. So it is not yet the independent check H2 asks for; that needs our own β_L,₁ (section 6).
  - For R2 and H1: R2's 1/Z¹ deviation for 2³S is D = −0.251 (U = 0.236; claim P-006), about 25 times the u here. So, if the published β_L is right, an error in YPP23's fit of c₁⁽⁷,⁰⁾(2³S) cannot explain it.

## 4g. Run 7: Bethe-logarithm machinery; the 1/Z coefficient of the nonrelativistic Bethe logarithm for 2³S

**Why.** β_L, the relativistic Bethe logarithm, is the last missing input of c₁⁽⁷,⁰⁾(2³S) (section 4f). Computing it needs photon-momentum integrals over resolvents of the full two-electron H, at first order in 1/Z. Section 6 (e) suggested a warm-up that uses exactly that machinery on a simpler quantity with published targets: the nonrelativistic Bethe logarithm ln(k₀/Z²) = ℓ₀ + ℓ₁/Z + …. Targets: YP10 = arXiv:1001.0406v2 (helike8.tex), Table `tab:bethelog` (lines 1220–1262). Its row c₀ comes from hydrogen theory: 2.964 977 59 (2³S), 2.980 376 47 (2³P). Its row c₁ comes from fits of their Z = 2…12 values: 0.027 759 43 (2³S), 0.009 627 97 (2³P). YP10's text (lines 621–636) says these c₁ agree with Drake and Goldman's "up to about 4–5 digits for S states and about 3–4 digits for P states". In the LaTeX the printed numbers carry a stray "x" between digit groups (e.g. `2.984\,1x28\,56`), which is not a digit. Hand transcription; no blind checker yet.

**Method ([bethe_log_ps.py](bethe_log_ps.py), [bethe_log_1z.py](bethe_log_1z.py)).**
- Spectral form of RBL22 eq:5 (arXiv:2207.04722v1, first line; YP10 eq. `bethe`): ln(k₀/Z²) = N/D, with N = ⟨v|F(H − E)|v⟩, F(x) = x ln(2x), D = ⟨v|(H − E)|v⟩ = 2π⟨δ³(r₁) + δ³(r₂)⟩ and v = (∇₁ + ∇₂)ψ, in Z-scaled atomic units (H = h₁ + h₂ + λ/r₁₂, λ = 1/Z). So ℓ₀ = N₀/D₀ and ℓ₁ = (N₁ − ℓ₀D₁)/D₀.
- One-electron pseudo-states: Rayleigh–Ritz for h = p²/2 − 1/r in each angular channel, in Slater bases r^n e^(−ζr) with even-tempered ζ = 2^(k/sub), k/sub ∈ [−5, 16]. All integrals are exact (k!/s^(k+1)); mpmath, 50 digits.
- **A basis lesson, found in this run** (trials not committed; recorded in bethe_log_ps.py's docstring). The source functions, the radial parts of ∇φ, must lie *exactly* in the span. Otherwise the L² projection error spreads over every pseudo-state, up to energies ~ζ_max². Then Σw_m x_m does not converge to ⟨D|h − ε|D⟩ = 2/n³; it grows without bound as the range grows (1s: 2.0 → 2.4 → 122 as ζ_max went 10⁴ → 10⁶ → 10⁸, with functions r e^(−ζr)). The p channel therefore uses r⁰e^(−ζr), because ∇ of an s state is finite at the nucleus. The grid ζ = 2^(k/sub) contains ζ = 1 and 1/2, and r e^(−r/2) is added, so every source (and 1s, 2s, 2p) is in the span. Then Σw_m = ⟨D|D⟩ and Σw_m x_m = 2/n³ hold to 10⁻⁴⁰ for every basis (printed).
- First order: the Daleckii–Krein formula. With A = H − E = A₀ + λA₁, A₀ diagonal on the pseudo-state products and A₁ = V − E₁: N₁ = 2Σ_n v₁ₙF(xₙ)v₀ₙ + Σ_{n,n′} v₀ₙv₀ₙ′ F[xₙ, xₙ′](A₁)ₙₙ′, with F[x, y] the divided difference. Only states in the support of v₀ enter. The same formula with F(x) = x gives D₁, a check.
- 2³S (a = 1s, b = 2s): v₀ = Σ_m [c^a_m Φ_{m,b} − c^b_m Φ_{m,a}], where Φ_{m,c} = A[P_m Y₁ ⊗ φ_c] are antisymmetrized products of p-wave pseudo-states and an orbital, and c^c_m = ⟨P_m|R_c′⟩.
  - The A₁ block is the direct monopole minus (1/3) times the exchange dipole.
  - The ψ₁ term uses v₁ = −⟨div Φ|ψ₁⟩/√3, with ψ₁ = R₀′(V − E₁)ψ₀, in two channels. The (0,0) channel uses the s-wave reduced Green function at the other orbital's energy (s pseudo-states; the basis contains 1s and 2s exactly). The (1,1)₀ channel uses a double sum over p pseudo-states.
  - Slater integrals of Slater functions come from exact finite sums (function K; checked against F⁰(1s,1s) = 5/8, E₁ = 137/729 and a direct double integral).
- Checks in code ([bethe_log_dk_check.py](bethe_log_dk_check.py), output [bethe_log_dk_check_output.txt](bethe_log_dk_check_output.txt)):
  - The first-order formula agrees with a central finite difference of the exact matrix function to 10⁻²² for random spectra spread over six decades, also with v₀ on a subspace. A deliberately wrong variant (no divided differences) is off by 1.3.
  - The angular factors (divergence √3(P′ + 2P/r)Y₀₀, the (1,1)₀ coefficient 1, ⟨(1,1)₀|cos θ₁₂|(0,0)⟩ = 1/√3, the exchange factor 1/3, direct monopole only) agree with quadrature on the sphere to 10⁻¹¹ or better.
  - In bethe_log_1z.py: D₀ = 9/4 exactly; the identity ⟨div Φ_{m,b}|ψ₀⟩ = −√3 c^a_m to 10⁻⁴¹.

**Leading order ([bethe_log_ps_output.txt](bethe_log_ps_output.txt), about 6 minutes).**
- Hydrogenic ln k₀(nl) converge to the literature values.
  - The range of ζ, not the spacing, limits the s states, because their high-energy tail goes like x^(−3/2). From k/sub ∈ [−5, 16] to [−6, 22] at sub = 3, ln k₀(1s) moves by 7.9 × 10⁻⁶; from sub = 2 to 3 at [−6, 22], by 4.5 × 10⁻⁸.
  - Final values ([−6, 22], sub = 3; u is the sum of those two changes, a stated rule): ln k₀(1s) = 2.984 128 43 against 2.984 128 56 (YP10's c₀ for 1¹S). ln k₀(2p) converges fast: −0.030 016 71 against −0.030 016 709 (Drake and Swainson 1990, as quoted in the H2 tests; not a transcribed target).
- Helium c₀: ℓ₀ = (2 ln k₀(1s) + ln k₀(2s)/4)/(9/4) for 2³S and ln k₀(1s) + ln k₀(2p)/8 for 2³P. This gives 2.964 977 47 and 2.980 376 34 (u = 8 × 10⁻⁶), against YP10's 2.964 977 59 and 2.980 376 47. bethe_log_1z.py at [−6, 28] gives ℓ₀(2³S) = 2.964 977 591 directly.
- Why 2³P is the hydrogenic combination: the exchange cross terms remove the Pauli-forbidden 1s1s intermediate state and a third of the 2p2p one, and their x ln|2x| contributions cancel exactly (±3/8 with equal weight; derivation in the bethe_log_ps.py comment). That is why YP10's c₀ is the hydrogenic combination.

**First order, 2³S ([bethe_log_1z_output.txt](bethe_log_1z_output.txt)).**

| sub (range [−5, 16] unless stated) | p, s basis | D₁ − 2δ₁ (run 1) | N₁ | ℓ₁ |
|---|---|---|---|---|
| 1 | 23, 23 | −2.1 × 10⁻² | −1.767 197 | −0.200 232 |
| 2 | 44, 44 | 4.5 × 10⁻⁵ | −1.190 475 | 0.028 211 7 |
| 3 | 65, 65 | −9.9 × 10⁻⁹ | −1.191 629 92 | 0.027 757 86 |
| 4 | 86, 86 | 2.5 × 10⁻¹⁰ | −1.191 630 36 | 0.027 757 96 |
| 3, range [−6, 22] | 86, 86 | 2.3 × 10⁻⁸ | −1.191 632 19 | 0.027 758 28 |
| 3, range [−6, 28] | 104, 104 | 2.0 × 10⁻⁸ | −1.191 632 15 | 0.027 758 33 |

- **D₁ = −0.422 967 260 35** at sub = 4. Run 1's 2δ₁ (Dalgarno–Lewis, a different method) is −0.422 967 260 6 (u = 1.5 × 10⁻⁹). They agree to 2.5 × 10⁻¹⁰. This checks the ψ₁ term and the vertex term together: D₁ uses the same v₁ and A₁ block as N₁, with F(x) = x.
- **ℓ₁(2³S) = 0.027 758 3, u = 2 × 10⁻⁷** (an estimate). The value is the widest range ([−6, 28], sub = 3; [bethe_log_1z_range_output.txt](bethe_log_1z_range_output.txt), about 4 minutes). u is the sum of the last spacing change (sub 3 → 4 at [−5, 16]: 1.1 × 10⁻⁷) and the last range change ([−6, 22] → [−6, 28]: 4.5 × 10⁻⁸), rounded up; a stated rule.
- YP10's printed c₁ is 0.027 759 43. The difference, −1.1 × 10⁻⁶, is about 5u, so the printed value is slightly off. **Its own table agrees with our value** ([bethe_log_fit_compare.py](bethe_log_fit_compare.py), output [bethe_log_fit_compare_output.txt](bethe_log_fit_compare_output.txt)):
  - YP10's column of ln(k₀/Z²) for 2³S, Z = 2…12, was transcribed by hand; a mechanical reading of the LaTeX agrees on all 11 rows (no blind checker yet).
  - Fits with c₀ fixed, 3 to 7 terms and Z from 2, 3 or 4, give c₁ between 0.027 744 and 0.027 778, median 0.027 758 0. The printed 0.027 759 43 matches the 5-term fit from Z = 2 (0.027 759 54).
  - With c₁ fixed at our value, the fits with 5 or more terms have the same rms residual as the free fits (about 1 × 10⁻⁹, the table's last digit).
  - So the published Bethe logarithms are consistent with our direct ℓ₁, and the 1.1 × 10⁻⁶ difference is fit uncertainty in the printed c₁ (judgment). YP10 says its c₁ agree with Drake and Goldman's to "about 4–5 digits" for S states.
- ℓ₁ converges much faster than ℓ₀ (at [−5, 16], ℓ₀ is still 6 × 10⁻⁶ low at sub = 4, while ℓ₁ moves by 1 × 10⁻⁷). A likely reason (judgment, consistent with the numbers): the slowly converging high-energy tail is set by the density at the nucleus, so its discretisation error in N(λ) is close to e·D(λ) for one constant e. That error then cancels in ℓ₁ = (N₁ − ℓ₀D₁)/D₀.
- Parts at sub = 4: the ψ₁ term of N₁ is −1.215 642, the vertex term +0.024 011; for D₁, −0.441 257 and +0.018 290.

**What it means (judgment).** The first-order spectral machinery reproduces the 1/Z coefficient of the nonrelativistic Bethe logarithm for 2³S. It matches the published fitted c₁ to 1.1 × 10⁻⁶ and the median of fits of the published table to 3 × 10⁻⁷. That machinery is: pseudo-states, v₀ in antisymmetrized products, the ψ₁ term through R₀′ in two channels, and the Daleckii–Krein vertex term. It is a direct calculation; YP10's value is a fit over Z = 2…12. The relativistic Bethe logarithm's first part, P_L1 (RBL22 eq:12), has the same structure, with V replaced by H_Breit. So this is the tool for β_L,₁. Not done: ℓ₁ for 2³P; anything relativistic.

## 5. Is PYP21's E_exch the all-order "two-photon" part? (output section 3d)

H1 split the all-order data into radiative (R) and two-photon (N) groups, and its c₇₁,N is the ln[(Zα)⁻²] coefficient of the N group. The natural NRQED counterpart of N is PYP21's E_exch (the photon-exchange contribution, PYP20). *That identification is a judgment.* One computed fact bears on it:

- In E_exch, each logarithmic operator pairs with a ln(α⁻²/2) term: (Q₅₂ ↔ ZQ₃), (Q₅₄ ↔ Q₁₀), (Q₅₈ ↔ ZQ₁₈), (Q₆₃ ↔ ZQ₆₂), and the regularized Q₅₅, Q₆₀ ↔ Q₆T. With YPP23's split Q = Q̃ + (ln Z terms) (lines 298–307), the coefficients a (of ln α⁻²) and b (of ln Z) are: Q₃: a = −22/45, b = −44/45; Q₁₀: −4/15, −8/15; Q₁₈: 2/15, 4/15; Q₆₂: −1/15, −2/15; Q₆T: −19/90, 9/5.
- A ln[(Zα)⁻²] structure needs b = −2a. For Q₃, Q₁₀, Q₁₈ and Q₆₂ it is b = +2a, so E_exch's logarithms combine as ln(α⁻²Z²); for Q₆T neither.
- The mismatch does not cancel in the sum either. Since b ln Z + a ln α⁻² = a ln[(Zα)⁻²] + (b + 2a) ln Z, the leftover is (b + 2a) ln Z. Summed over the Z⁵ terms (ZQ₃, Q₆T, ZQ₁₈, ZQ₆₂) at leading order, its coefficient is −0.279 191 291 179 (2³S) and −0.296 162 954 994 (2³P centroid), in units α⁷m Z⁵ (exact SymPy sum, output section 3d).
- So **E_exch alone is not a ln(Zα)-consistent subset.** The total is (YPP23 lines 196–199; our check 1b covers the log coefficients), so the compensating ln Z terms must sit in other parts of E⁽⁷⁾. *Judgment, not checked:* most likely in the low-energy (relativistic Bethe-log) part E_L, which YPP23 writes as Z³β_L Q₁/(2π) (eq:4, line 288), with β_L defined as in its Ref. yerokhin:22:bethe (line 311). Whether those E_L pieces count as "two-photon" or "radiative" in the all-order language is a further judgment: a soft photon emitted by one electron and absorbed by the other, together with the electrons' Coulomb interaction, is a two-photon diagram there. H1's reviewer raised the same point for the α⁵ Bethe logarithm.
- Cold review (run 1; a helper agent of the lead's run with its own code, which did not read these files; not a `checker` task): it agreed with Q₃, Q₆T, Q₁₈ and Q₆₂ (exact Legendre projection), with every a and b, with the summed leftover (its −0.877 and −0.930 are ours times π, i.e. in the units of the printed a, b), and with the power counting. It added two points. (i) PYP21's second-order E_exch part cannot supply the missing ln Z: its only ln α multiplies δ³(r), which vanishes on triplet states (*the reviewer's argument; not checked here*). (ii) For Q₃, Q₁₀, Q₁₈, Q₆₂ the ln Z comes from an explicit (ln r + γ) and its sign is fixed; for Q₆T it comes from the regularization of Q₅₅ and Q₆₀, and the reviewer's derivation assumed the convention "cut-off at r = ε plus counterterms in (γ + ln ε)", which neither YPP23 nor PYP21 states. Checked after the review: PYP20 (arXiv:2004.12728v2, heliuma7v13.tex) states exactly that convention for (1/r³)_ε (lines 1834–1840; Q₆₀ = p(1/r³)p) and for (1/r⁵)_ε (lines 1891–1897; Q₅₅ = 1/r⁵). Our a and b for Q₆T use YPP23's explicit split (lines 298–307), which the reviewer re-derived under that convention, so this point is settled at the level of the sources (not re-derived in code here).
- Consequence: the number in section 4 is the two-photon log coefficient only if the all-order N group corresponds to E_exch alone. Whether it does, and where the compensating ln Z terms and with them part of T_N belong, is not settled here. **It is not yet a determination of c₇₁,N**; it is the E_exch share of c₁⁽⁷,¹⁾, exact.

## 6. Next steps (for the next run)

Status after run 7: the Bethe-logarithm machinery reproduces ℓ₁(2³S) (section 4g). Next, in order:
- (e1) **ℓ₁ for 2³P** with the same code (target YP10: 0.009 627 97; c₀ 2.980 376 47).
  - Gradient of 2p: s and d channels, with the source functions of bethe_log_ps.STATES.
  - v₀ now has exchange cross terms. With 1s's gradient, the intermediate 2p ⊗ 2p appears; with 2p's gradient, 1s ⊗ 1s, which antisymmetrization removes. So the support needs the M-resolved 2p orbital: work in Cartesian components, or in coupled ³S, ³P^e, ³D intermediate symmetries (RBL22 eq. `eq:a:2`).
  - A simplification (worked out in this run, not yet in code): take ψ₀ = A[1s ⊗ 2p_z]. Its gradient component i is A[(R′_1s/√3) Y_1i ⊗ 2p_z] + A[1s ⊗ ∂_i 2p_z]. Here ∂_i 2p_z = δ_iz (R′ + 2R/r)/√3 Y₀₀ + √(3/4π)(R′ − R/r)(x_i z/r² − δ_iz/3).
    - Expand in antisymmetrized products Φ = A[u ⊗ w] of pseudo-states. The p basis contains 2p exactly and the s basis contains 1s exactly, so their Gram matrix is diagonal.
    - The Pauli-forbidden states have zero norm: A[2p_z ⊗ 2p_z] (i = z) and A[1s ⊗ 1s]. Simply drop them. This is the "cross term" bookkeeping: a third of the 2p ⊗ 2p weight and all of the 1s ⊗ 1s weight go.
    - Their x ln|2x| contributions cancel (±3/8), as section 4g says.
    - Check first that this reproduces c₀(2³P) = 2.980 376 47 from the two-electron sums, not just the hydrogenic combination.
  - ψ₁ is needed in the (0,1), (1,0), (1,2) and (2,1) channels, through R₀′ as in 4g.
  - The degenerate 1s2s ³S intermediate state has x = 0 at leading order and zero weight (⟨2s|∇|2p⟩ = 0). Keep it out of the support, as the 2p state is kept out for 2³S.
- (e2) **β_L for 2³S**, in RBL22's convention (arXiv:2207.04722v1 eqs. `eq:11`–`eq:17`, regularized operators `eq:r:1`–`eq:r:6`; β_L defined at lines 709–716 with the cutoff m(Zα)²).
  - P_L1 is the first-order structure of 4g with V → H_Breit (and E₁ → ⟨H_Breit⟩).
  - P_L2 (current correction δj) and P_L3 (retardation; quadrupole-type operators, ³D intermediate states for 2³S) are new matrix elements.
  - The finite parts need the photon-momentum cutoff in spectral form: per pseudo-state, ∫₀^K dk k/(x + k) = K − x ln(1 + K/x). The large-k coefficients A, B, C, D (RBL22 eq:15) are subtracted analytically. In the 1/Z expansion, the ln Z, ln²Z terms of β_L's definition must cancel.
  - First test: β_L,₀ = the hydrogenic ℒ(1s), ℒ(2s) (targets −27.259 909 for 1s; β_L,₀(2³S) = −27.381 138, RBL22 line 733 and Table `tab:S`). Then β_L,₁ against the implied 1.1905(11) (section 4f).
  - The computing cost is modest: sub = 4 took about 2 minutes for ℓ₁. So no `needs-spark` task is expected, but split the work over runs.
- (f), (c′), (d) are unchanged (below).

Status after run 6: S_R3,₀ is done, and c₀⁽⁷,⁰⁾ and c₁⁽⁷,⁰⁾ are assembled with β_L and S_FS as symbols (section 4f). For 2³S, the conditional check with the published β_L(Z) agrees with YPP23 Table 2 (c₀ to 4 × 10⁻⁷; c₁ 0.3210(97) against 0.3211(4)). Next, in order:
- (e) **β_L ourselves**, the last input of c₁⁽⁷,⁰⁾(2³S). Targets implied by YPP23's c₀ and c₁ (c1_70_assembly_output.txt): β_L,₀ = −27.381 137 (the hydrogenic value is −27.381 138) and β_L,₁ = 1.1905(11).
  - β_L,₀ is a one-electron quantity: arXiv:2207.04722v1 lines 722–727 give β₀(1snl) = (1 + δ_l0/n³)⁻¹[ℒ(1s) + ℒ(nl)/n³], with the hydrogenic low-energy parts ℒ from its Refs. jentschura:03:prl and jentschura:05:sese. It quotes ℒ(1s) = −27.259 909 (line 733, from jentschura:05:sese). Computing ℒ(1s) and ℒ(2s) ourselves is a well-defined first step, a one-electron calculation. Its finite-part convention is eqs. `eq:15`–`eq:17`, and the β_L definition at lines 709–716 (cutoff E_h → m(Zα)²) must be matched.
  - β_L,₁ needs the 1/Z expansion of the relativistic Bethe logarithm itself: its three parts β_L1, β_L2, β_L3 (arXiv:2207.04722v1, labels `eq:11` to `eq:17`, lines 282–345, with δj in `eq:10`: photon-momentum integrals over resolvents of the full H) with first-order perturbed states. This is the hard part and probably needs its own task, `needs-spark` if any single computation exceeds 30 minutes. A suggested warm-up (judgment): first reproduce the 1/Z coefficient of the *nonrelativistic* Bethe logarithm. That is the same photon-momentum integral (eqs. `eq:3`–`eq:5`) with a first-order perturbed state, and its published values ℓ₀, ℓ₁ (YP10, arXiv:1001.0406v2 lines 1259–1260, used by H1) are a test of the machinery before β_L,₁.
  - Before that, a blind `checker` re-transcription of `tab:S` (β_L column) and of the analytic limits.
- (f) For the 2³P centroid: S_FS,₁. Mind the 2¹P₁ state, which is degenerate with 2³P₁ at leading order and couples through (σ₁ − σ₂). Then β_L for 2³P (targets would need YPP23's centroid c₀, c₁, which Table 2 does not print).
- (c′) is unchanged: the non-log J-dependent terms for 2³P₀ and 2³P₂.
- (d) For `checker` tasks (the humans' choice), add: S_R3,₀ (section 4f), and the ten Z⁵ values of section 4e.

Status after run 5: item (b) is done (section 4e); c₁⁽⁷,¹⁾ is complete for all three levels. Next, in order:
- (c) **c₁⁽⁷,⁰⁾**, the remaining part of H2. Run 5 did three things (section 4e): the transcription of eq:4 and its power counting (e70_parts.py); nine of the ten new p = 5 leading-order values, as quadrature estimates with Q̃₅₂ exact (e70_lo_quadrature.py). Next come:
  - S_R3 at leading order;
  - the p = 5 assembly, which adds the eleven known-value terms;
  - S_FS;
  - β_L's first two 1/Z coefficients.

  If exact values are wanted for the nine, the quadrature values are the targets. Note from a run 5 trial (not committed): hydrogenic_lo.triangle_integral returns NaN for ⟨1/r³⟩ and ⟨1/(r₁r³)⟩, because its two half-planes diverge separately at r₁ = r₂ and cancel only together. Use instead the antisymmetrized density in relative coordinates, or fs_log_t3.py's quadrature pipeline (which handles 1/r³ kernels between triplet functions) as a floating-point check with the existing tools: pair_function.py for first-order values, the DL method of s_hr_dl.py and fs_log_d1.py for E_sec, and oo_t3_3p.py or fs_log_t3.py for two-body singular kernels. β_L's 1/Z coefficient (relativistic Bethe log) is the hard piece; it may need its own task (`needs-spark` if it exceeds 30 minutes).
- (c′) For 2³P₀ and 2³P₂, c₁⁽⁷,⁰⁾ also needs the non-log J-dependent terms of arXiv:1001.5116v2 (ℰ_first, ℰ_sec, ℰ_L of eq. `ma7`, its Table `tab:E7` columns 5–7). This is a large piece of work, so do the centroid first.
- (d) For `checker` tasks (the humans' choice): a blind re-transcription of eq. `E7log` and of H⁽⁴⁾_fs; a blind recomputation of B₀, C₀ and κ₁, κ_SOO, τ (section 4e); S_HR,₀ and S_HR,₁ (section 4d).

Status after run 4: item 1 below is done (section 4d). c₁⁽⁷,¹⁾ is complete for 2³S, where it agrees with Table 2, and for the 2³P centroid. Next, in order:
- (a) Done in run 4: the orbit–orbit part of T3 for 2³P, by quadrature (oo_t3_3p.py). An exact route, if wanted: only exchange terms survive (the kernel is transverse and s–s currents are radial), so a multipole expansion of the transverse kernel with s_hr_first_order.J's radial integrals.
- (b) The J-dependent terms for 2³P₀ and 2³P₂ (item 2 below), then the comparison with Table 2's −0.368 03(5) and −0.255 68(5). Pointer, read in run 4 (YPP23 e-print re-downloaded, SHA-256 7c735565…2df8 as recorded): lines 494–499 say the 2³P₀,₂ values combine "the mα⁷ correction for the 2³P centroid energy calculated in this work and the corresponding corrections to the fine structure from Ref. pachucki:10:hefs". That bibitem (line 825) is K. Pachucki and V. A. Yerokhin, Phys. Rev. Lett. 104, 070403 (2010). Per the arXiv API's journal references (metadata only; the papers are not read yet), that is **arXiv:1001.5116** (v2). The α⁷ fine-structure derivation is arXiv:0905.3046 (Phys. Rev. A 79, 062516 (2009), erratum 80, 019902(E)). arXiv:1011.1370 (Can. J. Phys. 89, 95 (2011)) covers helium and light helium-like ions. 2³P₁ is left out there because it mixes with 2¹P₁ (yerokhin:22:helike). So the next step is the 1/Z¹ coefficient of the ln-α part of the α⁷ fine-structure correction. Located in run 4 (read, not yet transcribed into code): arXiv:1001.5116v2 (`main.tex`, e-print SHA-256 4d453203…8971a4), eq. `E7log` (lines 240–253):
  ℰ⁽⁷⁾_log = ln[(Zα)⁻²] [ (2Z/3)⟨i p₁×δ³(r₁)p₁·σ₁⟩ − ¼⟨(σ₁·∇)(σ₂·∇)δ³(r)⟩ − (3/2)⟨i p₁×δ³(r)p₁·σ₁⟩ + (8Z/3)⟨H⁽⁴⁾_fs (E₀ − H₀)′⁻¹ [δ³(r₁) + δ³(r₂)]⟩ ],
  with H⁽⁴⁾_fs the spin-dependent Breit–Pauli Hamiltonian, "Eq. (3) of Ref. pachucki:09:hefs" (= arXiv:0905.3046). Its Table `tab:E7` (from line 167) lists ℰ⁽⁷⁾_log/[Z⁶ ln(Zα)⁻²] for the intervals (J, J′) at Z = 2…10, with extrapolated and exact Z → ∞ values.
  Power counting (*judgment*): the one-body contact term and the second-order term scale as Z⁶, so they need first-order 1/Z values (pair_function.py; the second-order term with run 4's DL method, since R₀δ³ψ₀ is a DL function too). The two two-body contact terms scale as Z⁵ and need only leading-order values. The levels follow from the intervals: E(P_J) − centroid, with centroid = (P₀ + 3P₁ + 5P₂)/9.
  A transcription of eq. `E7log` and of the table needs a blind `checker` re-transcription before it counts as checked (CLAUDE.md).
- (c) E⁽⁷,⁰⁾ (item 3 below). The DL machinery of run 4 should also serve the second-order term E_sec of eq:4.
- (d) A blind `checker` task for S_HR,₀ = 169379/46656 and 571/192 and for S_HR,₁ (the humans' choice).

Run 3's list, kept for reference (item 1 is done for 2³S):

1. **S_HR,₁**, the last missing piece of c₁⁽⁷,¹⁾ (coefficient 2/(3π) = 0.212). Use the reading of section 4c (both operators act on the eigenstate). In Z-scaled units S(λ) = ⟨h′φ_λ| R_λ |h_R(λ)φ_λ⟩, with h′ = −2Σ r⁻²∂_r (no λ) and h_R(λ)φ = [h_R⁰ + λh_R¹]φ, h_R¹ = −(ε₀ + 1/r₁ + 1/r₂)(E₁ − 1/r) + orbit–orbit. Its λ¹ coefficient: S₁ = ⟨h′ψ₁|R₀|h_R⁰ψ₀⟩ + ⟨h′ψ₀|R₀|h_R⁰ψ₁⟩ + ⟨h′ψ₀|R₀|h_R¹ψ₀⟩ + ⟨h′ψ₀|R₀(V − E₁)R₀|h_R⁰ψ₀⟩ − ⟨h′ψ₀|ψ₁⟩⟨ψ₀|… (the two projector terms of dR/dλ = R(V − E₁)R − |ψ₀⟩⟨ψ₁|R − R|ψ₁⟩⟨ψ₀|; derive them in code, not by hand). Every operator keeps the channel except the orbit–orbit term. For 2³S its channel block vanishes (the s–s angular cancellation of section 4b holds for any two s–s functions). For 2³P it needs the (0,1)→(0,1) block of p₁ⁱKⁱʲp₂ʲ. The middle V needs only its channel block (monopole; plus the dipole exchange for ³P), as in pair_function.t_v. 1/r₁ × 1/r_> needs a variant of t_v with a shifted power.
   **Convergence is the problem.** S_HR,₀ converges like 1/n in the present basis (section 4c), and S₁ needs about 2 × 10⁻⁴ for Table 2's precision. Options: add functions with the nucleus singularity (r^i ln r e^(−γr); exact rationals are then lost, so use arb/mpmath with interval or high-precision floats); or remove the singular parts analytically with one-electron Dalgarno–Lewis functions in closed form, as run 1 did for δ³; or extrapolate in n with a stated model (weakest). Check the method on S_HR,₀ first: c₀⁽⁷,¹⁾ = 1.913 246 (2³S) needs S_HR,₀ = 3.630 381.
2. Then c₁⁽⁷,¹⁾ for 2³S compared with Table 2 (−0.482 89(4)), and the 2³P centroid. For 2³P₀ and 2³P₂, YPP23 (lines 495–498) adds the α⁷ fine-structure corrections of its Ref. pachucki:10:hefs to the centroid. Locate that paper and its J-dependent log terms (cite arXiv ID and equation), then compare with Table 2's −0.368 03(5) and −0.255 68(5). Also compare with H1's c₇₁ extrapolation.
3. Then E⁽⁷,⁰⁾: transcribe eq:4 (with a mechanical reading), its p = 5 operators (Q₂₅, Q₅₉, Q₆₁, Q̃₅₂, Q̃₅₅, Q̃₅₈, Q̃₆₀, Q̃₆₃, Q₉Q₅₃), E_sec, and β_L's 1/Z coefficient (relativistic Bethe log; a separate, large piece; consider a `needs-spark` task).
4. For a `checker` task (the humans' choice): blind re-transcription of YP10 Table `tab:E4` (c₀, c₁ rows for 2³S and 2³P₀,₁,₂), which section 4c uses as a check.

## 7. Files

| File | What it is |
|---|---|
| [hydrogenic_lo.py](hydrogenic_lo.py) | Exact leading-order expectation values (two routes for 1/r₁₂-type operators) |
| [check_lo_numeric.py](check_lo_numeric.py), [check_lo_numeric_output.txt](check_lo_numeric_output.txt) | Floating-point check by product quadrature (about 10 s) |
| [c1_parts.py](c1_parts.py), [c1_parts_output.txt](c1_parts_output.txt) | Transcription and checks of eq:3, power counting, exact pieces (about 10 s; `--source helike_ma7_4.tex` adds the mechanical reading) |
| [first_order_delta.py](first_order_delta.py), [first_order_delta_output.txt](first_order_delta_output.txt) | First-order 1/Z corrections of one-body operators (δ³, 1/r, 1/r²): exact Dalgarno–Lewis functions, Slater integrals by quadrature (about 30 s) |
| [pair_function.py](pair_function.py), [pair_function_output.txt](pair_function_output.txt) | Run 2: first-order pair function in the state's own channel, exact rational Galerkin solve; first-order coefficients of 11 operators with convergence tables (about 4 minutes) |
| [c1_first_order.py](c1_first_order.py), [c1_first_order_output.txt](c1_first_order_output.txt) | Run 2: the Z⁵ coefficient of eq:3 with the known pieces inserted and the unknown ones as symbols (about 10 s) |
| [gradient_pair_lo.py](gradient_pair_lo.py), [gradient_pair_lo_output.txt](gradient_pair_lo_output.txt) | Run 2: exact leading-order values of two-electron gradient operators p₁ⁱKⁱʲp₂ʲ (Q₂₄), with ⟨p₁·p₂⟩ and quadrature checks (about 1 minute) |
| [breit_first_order.py](breit_first_order.py), [breit_first_order_output.txt](breit_first_order_output.txt) | Run 3: E₄,₁ by two routes (H⁽⁴⁾ and H_R), orbit–orbit at leading order (about 4 minutes) |
| [breit_compare_yp10.py](breit_compare_yp10.py), [breit_compare_yp10_output.txt](breit_compare_yp10_output.txt) | Run 3: E₄,₁ against YP10 Table `tab:E4` (`--source helike7.tex` adds the mechanical reading) |
| [q51_first_order.py](q51_first_order.py), [q51_first_order_output.txt](q51_first_order_output.txt) | Run 3: Q₅₁ with C4a's rule, leading and first order (about 2 minutes) |
| [qt57_first_order.py](qt57_first_order.py), [qt57_first_order_output.txt](qt57_first_order_output.txt) | Run 3: Q̃₅₇ (cutoff-regularized 1/r₁⁴ without the ln Z part), leading and first order (about 2.5 minutes) |
| [s_hr_lo.py](s_hr_lo.py), [s_hr_lo_output.txt](s_hr_lo_output.txt) | Run 3: leading-order S_HR in the channel basis and the c₀⁽⁷,¹⁾ check (about 2 minutes) |
| [s_hr_dl.py](s_hr_dl.py), [s_hr_dl_output.txt](s_hr_dl_output.txt) | Run 4: closed-form one-electron DL functions and the exact S_HR,₀ (about 5 s) |
| [s_hr_first_order.py](s_hr_first_order.py), [s_hr_first_order_output.txt](s_hr_first_order_output.txt) | Run 4: S_HR,₁ (closed-form parts and ψ₁ from pair_function.py; about 1 minute) |
| [c1_71_result.py](c1_71_result.py), [c1_71_result_output.txt](c1_71_result_output.txt) | Run 4: c₁⁽⁷,¹⁾ assembled and compared with YPP23 Table 2 (reads the committed outputs) |
| [oo_t3_3p.py](oo_t3_3p.py), [oo_t3_3p_output.txt](oo_t3_3p_output.txt) | Run 4: orbit–orbit part of S_HR,₁ for 2³P by quadrature, with norm and OO₀ checks (about 1.5 minutes) |
| [fs_log_compare.py](fs_log_compare.py), [fs_log_compare_output.txt](fs_log_compare_output.txt) | Run 4: 2³P₀, 2³P₂ = our centroid + the published J-dependent log terms (arXiv:1001.5116v2 Table `tab:E7`; `--source main.tex` adds the mechanical reading) |
| [fs_log_terms.py](fs_log_terms.py), [fs_log_terms_output.txt](fs_log_terms_output.txt) | Run 5: eq. `E7log` transcribed; exact leading-order A₀, B₀, C₀ per J and the check against the exact Z → ∞ values (`--source main.tex fine_yer_submitted.tex` adds the mechanical reading; about 20 s) |
| [fs_log_d1.py](fs_log_d1.py), [fs_log_d1_output.txt](fs_log_d1_output.txt) | Run 5: one-body spin–orbit part κ₁ of the second-order term's first-order coefficient (closed-form DL functions and ψ₁; about 15 s) |
| [fs_log_t3.py](fs_log_t3.py), [fs_log_t3_output.txt](fs_log_t3_output.txt) | Run 5: two-body part (spin–other-orbit κ_SOO, spin–spin τ) by quadrature, triplet spin algebra and J factors (about 30 s) |
| [e70_parts.py](e70_parts.py), [e70_parts_output.txt](e70_parts_output.txt) | Run 5: YPP23 eq:4 and E_sec transcribed, mechanical reading (`--source helike_ma7_4.tex`), power counting for c₁⁽⁷,⁰⁾ |
| [e70_lo_quadrature.py](e70_lo_quadrature.py), [e70_lo_quadrature_output.txt](e70_lo_quadrature_output.txt) | Run 5: leading-order values of nine of the ten new p = 5 terms (H3's quadrature on the hydrogenic states, Q̃₅₂ exact) and their coefficient × value (about 1 minute) |
| [e70_lo_check.py](e70_lo_check.py), [e70_lo_check_output.txt](e70_lo_check_output.txt) | Run 5: Q₉, Q₅₉, Q̃₅₈ by a second code path (run 4's quadrature), converging to e70_lo_quadrature's values (about 1 minute) |
| [s_r3_lo.py](s_r3_lo.py), [s_r3_lo_output.txt](s_r3_lo_output.txt), [s_r3_lo_mp_output.txt](s_r3_lo_mp_output.txt) | Run 6: S_R3,₀ (exact r₁₂ integral by SymPy, 2D quadrature; Q₉ pipeline check; the triangle quadrature as a second code path; about 30 s). `--mp 16 24`: route 1 in mpmath at 30 digits (about 4 minutes) |
| [c1_70_assembly.py](c1_70_assembly.py), [c1_70_assembly_output.txt](c1_70_assembly_output.txt) | Run 6: c₀⁽⁷,⁰⁾ and c₁⁽⁷,⁰⁾ of eq:4 from runs 1–6, with β_L and S_FS as symbols; implied β_L targets for 2³S (about 40 s) |
| [c1_70_compare.py](c1_70_compare.py), [c1_70_compare_output.txt](c1_70_compare_output.txt) | Run 6: 2³S against YPP23 Table 2, conditional on the published β_L(Z) of arXiv:2207.04722v1 (`--source bethelog_helike3.tex` adds the mechanical reading) |
| [bethe_log_ps.py](bethe_log_ps.py), [bethe_log_ps_output.txt](bethe_log_ps_output.txt) | Run 7: pseudo-state machinery; hydrogenic ln k₀(1s, 2s, 2p) with sum-rule checks and convergence in the grid spacing; helium c₀ (about 3 minutes) |
| [bethe_log_1z.py](bethe_log_1z.py), [bethe_log_1z_output.txt](bethe_log_1z_output.txt) | Run 7: ℓ₁ of the nonrelativistic Bethe logarithm for 2³S (first-order spectral formula; D₁ check against run 1; `--subs 1 2 3 4 --range-check`, about 8 minutes on one core) |
| [bethe_log_dk_check.py](bethe_log_dk_check.py), [bethe_log_dk_check_output.txt](bethe_log_dk_check_output.txt) | Run 7: code checks of the first-order (Daleckii–Krein) formula and of the angular factors (seconds) |
| [cold_review_run5/](cold_review_run5/) | Run 5: the helper agent's cold-review scripts (copied unchanged; README) and the comparison with our values ([compare_with_lead.py](cold_review_run5/compare_with_lead.py)) |
| [fs_log_result.py](fs_log_result.py), [fs_log_result_output.txt](fs_log_result_output.txt) | Run 5: assembly; intervals against the table fits; c₁⁽⁷,¹⁾ for 2³P₀ and 2³P₂ against YPP23 Table 2 (reads the committed outputs) |
| [s1_formula_check.py](s1_formula_check.py), [s1_formula_check_output.txt](s1_formula_check_output.txt) | Run 4: code checks of the S_HR,₁ formula (random matrices) and of χ = R₀Oψ₀ (two-electron equation on the term dicts; about 10 s) |
| [../../../tests/test_h2_c1.py](../../../tests/test_h2_c1.py), [../../../tests/test_h2_pair_function.py](../../../tests/test_h2_pair_function.py), [../../../tests/test_h2_gradient_lo.py](../../../tests/test_h2_gradient_lo.py), [../../../tests/test_h2_run3.py](../../../tests/test_h2_run3.py), [../../../tests/test_h2_run4.py](../../../tests/test_h2_run4.py), [../../../tests/test_h2_run5.py](../../../tests/test_h2_run5.py), [../../../tests/test_h2_run6.py](../../../tests/test_h2_run6.py), [../../../tests/test_h2_run7.py](../../../tests/test_h2_run7.py) | Tests |

The arXiv sources are not stored in the repository: YPP23 2211.17062v1 (e-print SHA-256 7c735565…2df8), PYP21 2103.01037v2 (baae273a…), PYP20 2004.12728v2 (e5d6fb59…2cbe4c53), YP10 1001.0406v1 (45b3aa18…7365, run 3), PY10 1001.5116v2 (4d453203…8971a4, runs 4–5), PY09 0905.3046 (eadb5de5…d47167b, run 5), RBL22 2207.04722v1 (e-print 49f75019…1d69096, `bethelog_helike3.tex` 324cd37b…beca45, run 6; re-downloaded in run 7, same hash), YP10 1001.0406v2 (e-print 49b846ec…67858b99, `helike8.tex` 3577c121…0e1461ed, run 7), downloaded 2026-12-14 from https://arxiv.org/e-print/ (run 3 re-downloaded and re-hashed YPP23, PYP21 and PYP20; the hashes match).
