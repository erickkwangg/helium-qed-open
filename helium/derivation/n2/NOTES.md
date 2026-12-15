# N2 — the α⁷ constant of the two-photon-exchange group at 1/Z¹

> **Exploratory** (DEVIATIONS.md D-007). Task N2 in [helium/TASKS.md](../../TASKS.md). Lead run 1: 2026-12-14, Claude Opus 5.5 (claude-opus-5-5, max effort), GitHub Actions. The bookkeeping is exact computer algebra (SymPy). The numbers use task H2's inputs (exact, or estimates as labelled there). So every constant below is an **estimate**, with u propagated linearly from H2's stated input uncertainties. Fits to the all-order data are estimates too, with formal errors from H1's per-point uncertainties.

## 1. What is asked, and the answer so far

The all-order data of YPP22a (arXiv:2206.14161) come in three groups: screened self-energy (SE), screened vacuum polarization (VP) and two-photon exchange (N). At 1/Z¹ each group's α⁷ part is mα²(Zα)⁵ [c₇₂ L² + c₇₁ L + T_g], with L = ln(Zα)⁻². The sum T = T_SE + T_VP + T_N is YPP23's c₁⁽⁷'⁰⁾ minus its two-loop part: 0.3211(4) + 2.456 915 = 2.7780 for 2³S.

RV1 (reviews/RV1/F_overall/FINDINGS.md 3.5) found two readings of the all-order data for T_N(2³S):
- 0.50–0.54 if RV1's retardation model is subtracted;
- 0.31–0.33 from plain polynomial extrapolation.

The VP group should extrapolate simply; its polynomial intercepts are 0.054–0.055.

**Results of run 1** ([n2_groups.py](n2_groups.py) → [n2_groups_output.txt](n2_groups_output.txt); [n2_vp_data.py](n2_vp_data.py) → [n2_vp_data_output.txt](n2_vp_data_output.txt)):

| 2³S | value | how |
|---|---|---|
| c₇₁ of VP | +0.008 976 | E_VP's ln α term; equals H1's VP share |
| **T_VP** | **+0.057 432** (u 7 × 10⁻⁷) | E_VP of PYP21 at Z⁵ with H2's inputs |
| c₇₁ of E_exch | −0.070 889 42 | equals the value RV1 assumed (H2 run 1) |
| **T_N, E_exch part** | **+0.221 706** (u 3 × 10⁻¹²) | E_exch of PYP21 at Z⁵ (ln Z dropped; see section 2) |
| T_N, E_L cross part | **+0.3207 (u 0.0013), computed (runs 2 and 4–7)** | = (Q₁,₀/2π) β_L1,cross = 0.358 099 β_L1,cross, so β_L1,cross = 0.8955. The pieces: two-body current (section 4), E_L1's e–e Breit part (section 6), E_L3's cross part (section 7), E_L2's one-body current (section 8), E_L1's one-body part (section 9); the sum is in section 9.4 |
| T_SE, E_SE formula part | +0.229 330 (u 6 × 10⁻⁶) | E_SE of PYP21 at Z⁵ |
| T_L (all of E_L at Z⁵) | +2.269 55 | implied by the published total, not computed |

2³P centroid (same scripts): T_VP = +0.024 143, c₇₁,VP = +0.003 648; E_exch part of T_N = +0.208 234, c₇₁ = −0.078 771; coefficient of β_L1,cross 0.318 310.

**Answer (run 7, section 9.4): T_N(2³S) = 0.5424 (u 0.0013; estimate).** It is 0.21 above the polynomial window and 0.0024 above the model window's upper edge. So it supports the model picture below (*judgment*; section 9.4 says what it does not show). The rest of this section is run 1's set-up of the question.

**So T_N(2³S) = 0.2217 + 0.3581 β_L1,cross.** Which picture the α expansion supports depends on one number not yet computed: the 1/Z¹ coefficient of the cross terms between the electrons in the relativistic Bethe logarithm.
- RV1's model picture (T_N = 0.50–0.54) needs T_L,cross = +0.28 to +0.32, that is β_L1,cross = +0.78 to +0.89.
- The polynomial picture (T_N = 0.31–0.33) needs T_L,cross = +0.09 to +0.11, that is β_L1,cross = +0.25 to +0.30.

The two windows are 0.17 apart in T_L,cross. That is far larger than any uncertainty here, so a computation of the cross part to about ±0.05 decides between them.

The self-energy group is the mirror image, because T_SE = T − T_VP − T_N with T and T_VP fixed:
- If T_N = 0.50–0.54, then T_SE = 2.18–2.22. The all-order SE data give polynomial intercepts 2.163 (quadratic) and 2.198 (cubic), with the VP share of the α⁸ log moved out of SE (n2_vp_data_output.txt; 2.165 and 2.200 as H1/RV1 had them).
- If T_N = 0.31–0.33, then T_SE = 2.39–2.41, about 0.2 above the SE data.

So either the deficit sits in the two-photon-exchange group's extrapolation (RV1's reading) or in the self-energy group's. The cross part of E_L decides which.

**VP test (passes once the VP group's own α⁸ logarithm is subtracted).** H1's construction of the group remainders puts all of the α⁸ log c₁⁽⁸'¹⁾ into SE, so the VP remainder still carries the VP share. YPP23 (lines 553–563) gives c₁⁽⁸'¹⁾ = (427/192 − ln 2)δ₁ "from the one-loop self-energy and vacuum-polarization" α(Zα)⁶ ln terms of hydrogen. *Judgment:* 427/192 − ln 2 = 2[(139/128 − ½ ln 2) + 5/192], the hydrogenic A₇₁ of the self-energy and of the vacuum polarization (5π/192). So the VP share is (5/96)δ₁ = −0.011 015 for 2³S. This identification is not a transcription; Karshenboim 1997 and Mohr 1975, cited there, should confirm it. Results:
- The same rule is exact for H1's α⁶ split: the total c₁⁽⁸'¹⁾ coefficient is half the total a₆₀ coefficient, (427/192 − ln 2) = (139/32 − 2 ln 2 + 5/48)/2, and the VP share used here is half of H1's VP a₆₀ share, (5/96) = (5/48)/2 (SymPy check in n2_vp_data.py). This matches A₇₁ = A₅₀/4 in hydrogen for both loops.
- With that share subtracted, the polynomial intercepts are +0.056 48(64) (quadratic) and +0.056 46(202) (cubic). They are stable between the two degrees, against our 0.057 43. The differences are 0.000 95 and 0.000 97, that is 1.5 and 0.5 formal errors.
- With T_VP fixed at our value, the same forms fit with χ² = 4.1/10 and 2.1/9 (H1's linear uncertainties, so χ² only ranks forms).
- Without the subtraction, the intercepts are 0.0544 and 0.0552 (RV1's numbers). A free x L term instead gives coefficient −0.016(3) to −0.021 and an intercept consistent with ours.
- Reading (*judgment*): the α expansion's T_VP agrees with the all-order VP data. The polynomial intercept 0.054–0.055 was biased low by the unsubtracted α⁸ log. This checks the bookkeeping of section 2 (formulas, log conventions, ln Z-free operators, H2's inputs) on the one group where nothing else is in question.
- For 2³P the VP data depend on J (2³P₀ about 0.039, 2³P₂ about 0.013), and PYP21's E_VP is a centroid formula. The J-dependent α⁷ VP terms are not in hand, so no P-state VP test was made.

## 2. The bookkeeping (n2_groups.py)

- **Formulas.** E_SE, E_VP, E_exch, E_rad2 and E_rad3 are C0's transcriptions of PYP21 (helium/checks/c0/formulas.py). Each was checked against the LaTeX by a mechanical second reading (12 of 12 agree). PYP21 writes L = ln(α⁻²/2) and La = ln α⁻², and some operators carry ln Z implicitly.
- **Variables.** YPP23 (arXiv:2211.17062v1, helike_ma7_4.tex, SHA-256 961cd108…70b4, lines 297–308) defines ln Z-free operators: Q₅₂ = Q̃₅₂ − ln Z·Q₃, Q₅₄ = Q̃₅₄ − ln Z·Q₁₀, Q₅₅ = Q̃₅₅ − (1/3) ln Z·Q₆T, Q₅₇ = Q̃₅₇ + 2Z ln Z·Q₁, Q₅₈ = Q̃₅₈ − ln Z·Q₁₈, Q₆₀ = Q̃₆₀ − ln Z·Q₆T, Q₆₃ = Q̃₆₃ − ln Z·Q₆₂. The script substitutes these, together with L = L_z + 2 ln Z − ln 2 and La = L_z + 2 ln Z, where L_z = ln(Zα)⁻².
- **Second-order symbols.** The second-order symbols map as C0's reading A has them: S_EX = −(7/(6π)) S_R3 and S_SPIN = 2S_FS.
- **Identity with YPP23 (exact).** YPP23's eq:2–4 (H2's transcriptions, mechanically checked) minus the five PYP21 groups leaves a difference D. D contains **no L_z**, as it must: in PYP21, E_L is a number without α dependence. D equals (Z³/2π)β_L Q₁ plus explicit ln Z and ln² Z terms. So PYP21's E_L and YPP23's β_L differ only by ln Z terms, and nothing else in the formulas is unaccounted for.
- **ln Z by group.** An all-order group is a function of Zα alone at fixed 1/Z order, so its α expansion can contain ln Z only inside ln(Zα).
  - E_VP is ln Z-free by itself.
  - E_exch is not. Its leftover is (2/(45π)) ln Z·(−44ZQ₃ + 12ZQ₁₈ − 6ZQ₆₂ + 31Q₆T − 24Q₁₀), two-body operators only. The ZQ₃ term is the three-body logarithm (88/45 of PYP20).
  - E_SE has its own ln Z leftover.
  - D's ln Z terms are exactly minus the sum of these (checked).
  - So the N group E_exch + E_L,cross is ln Z-free only if E_L's cross terms carry exactly minus E_exch's ln Z terms. That fixes how E_L's ln Z terms split between the groups. Dropping ln Z in each part after the substitution is therefore an exact split of the ln Z-free sum T_N. This is the convention of the E_exch row above, and β_L,cross must be defined in the same convention (Z-scaled photon energies, as YPP23's β_L).
- **Checks in the output.**
  - PYP21's E_rad3 bracket equals YPP23's C₄₀ = 0.417 503 770.
  - The groups' Z⁵ L_z coefficients add up to H2 run 4's c₁⁽⁷'¹⁾ (−0.482 877 for 2³S, −0.288 632 for the 2³P centroid).
  - E_exch's L_z coefficient is the −0.070 889 4 that RV1 assumed for c₇₁,N.
- **No Z⁶ term in the N group.** E_exch has no Z⁶ term; all its operators enter at Z⁵ with leading-order values. The two-photon exchange is order α², so it starts at mα²(Zα)⁵. Hence E_L,cross also starts at Z⁵, β_L0,cross = 0, and T_N = T_N(E_exch) + (Q₁,₀/2π)β_L1,cross. This is a structural argument (*judgment*), not a computation of E_L's cross terms at leading order.
- **Inputs.** All inputs are H2's, collected by `c1_70_assembly.values()` (exact values, or estimates with u). E_exch at Z⁵ needs only leading-order values: Q₃, Q₆T, Q₁₈, Q₆₂, Q₂₅, Q₆₁, ZQ₅₉, Q₉Q₅₃, Q̃₅₂, Q̃₅₅, Q̃₅₈, Q̃₆₀, Q̃₆₃ and S_R3. Its u (3 × 10⁻¹²) is H2's quadrature floor.

## 3. What remains for N2

> Written by run 1. Run 2 did part of item 1; section 4 has the current state and the plan.

1. **The cross part of E_L at 1/Z¹, T_L,cross = (Q₁,₀/2π)β_L1,cross, for 2³S.** This is the only missing number. It is the two-electron (current of electron 1 × current of electron 2) part of the relativistic Bethe logarithm at first order in 1/Z. The 1/Z perturbation theory starts from hydrogenic functions, in YPP23's β_L convention (RBL22, arXiv:2207.04722v1), with the photon energy Z-scaled.
   - At leading order the cross terms vanish for 1s2s (dipole currents between s states; structural argument above).
   - At 1/Z¹ they come from one e–e Coulomb interaction: in the wave function, in the energy, or inside the resolvent.
   - Tools: H2 run 7's tested 1/Z Bethe-log machinery (helium/derivation/c1-coefficient/bethe_log_1z.py and bethe_log_ps.py) does this for the nonrelativistic Bethe log. Restricting its current to p₁ ⊗ p₂ gives the nonrelativistic cross part. The relativistic parts follow RBL22's decomposition (E_L1: H⁽⁴⁾ perturbations; E_L2: current corrections; E_L3: retardation of the dipole approximation).
   - Its ln Z part is fixed by section 2. It must cancel E_exch's, which is a check on the result.
   - **RBL22's definitions, read in this run** (arXiv:2207.04722v1, `bethelog_helike3.tex`, SHA-256 324cd37b…bebbeca45, downloaded to a scratch directory, not committed).
     - E_L⁽⁷⁾ = E_L1 + E_L2 + E_L3 (eq:11), with P_L1 (eq:12: the Breit Hamiltonian, eq:7, perturbing the wave function, the energy and the resolvent), P_L2 (eq:13: the current correction δj of eq:10) and P_L3 (eq:14: retardation, double sums over a and b).
     - Finite parts subtract the large-k asymptotics kP_Li = G_i k² + F_i k + A_i + B_i/√k + C_i ln k/k + D_i/k (eq:15–16), with θ(k − E_h) on the log terms.
     - β_Li = [E_Li + (2/(3π))((C_i/2) ln² Z² + D_i ln Z²)]/(Z³⟨Σ_a δ³(r_a)⟩) (lines 713–716). Z³⟨Σδ⟩ = Z³Q₁/(2π), so this is YPP23's (Z³/2π)β_L Q₁. The explicit ln Z terms that n2_groups.py finds in E_L (section 2) are these −(2/(3π))(…) terms. A useful check for the next run: rebuild them from YPP18's analytic C_i, D_i (arXiv:1808.00806, cited by RBL22 for them), and compare with n2_groups_output.txt section 1.
   - **Which terms are "cross" at Z⁵ for 2³S** (*judgment*, to be confirmed in code). There are two kinds.
     - (A) First-order Coulomb (1/Z) corrections to the p_a … p_b (a ≠ b) terms that carry one-body relativistic operators: −p⁴/8 and the nuclear δ in E_L1, −p_a p_a²/2 in δj, and the one-body retardation in E_L3.
     - (B) Leading-order terms that carry a two-body operator: the e–e Breit terms of H_Breit inside E_L1's cross terms, and the two-body part of δj, −(α/2m)Σ_{a≠b}(δ^ij/r_ab + r^i r^j/r³)p_b^j. In the dipole approximation, which electron emits the soft photon at a two-body current is not defined, so that term's split between SE and N is a convention.
   - **Where the analytic constants are.** YPP18 (arXiv:1808.00806v3, `main.tex`, SHA-256 9c93d826…cb63943c; scratch download, not committed), appendices A–C (lines 647–1123): C₁ and D₁ (D₁ at line 738), D₂ (line 843), D₃ (line 1107). D₂ and D₃ contain the three-body operators (Z/r₂)·4πZδ³(r₁) and (1/r₂)·4πZδ³(r₁), the Q₃ type. RBL22 (around line 601) notes that its P_L2 differs from YPP18's by a factor 2, and so do the corresponding constants.
   - **What fixes the convention.** The cross part's own constants D_i (and C_i) must reproduce E_exch's ln Z leftover exactly, (2/(45π))(−44ZQ₃ + 12ZQ₁₈ − 6ZQ₆₂ + 31Q₆T − 24Q₁₀). This is analytic, so do it first, before any numerics. Only a split that passes it makes the N group ln Z-free, as an all-order group must be.
2. **Done in run 1: the group assignment tested at α⁵ ([n2_bethe_cross.py](n2_bethe_cross.py) → [n2_bethe_cross_output.txt](n2_bethe_cross_output.txt)).** H1 put all of ℓ₁, the 1/Z coefficient of the ordinary Bethe logarithm, into SE. It found the 2³S two-photon data at α⁵ agree to +0.0001, with U = 0.002. The assignment used here puts ℓ₁'s cross part into N. So the cross part was computed.
   - **Method.** For the triplet, with v = (∇₁ + ∇₂)ψ and w = (∇₁ − ∇₂)ψ, the cross part is N_cross = (⟨v|F|v⟩ − ⟨w|F|w⟩)/2. Here w lives in the spatially symmetric space. This identity was checked on random matrices.
   - H2 run 7's tested code was run in both symmetries. The only changes are two signs: the exchange integral and the (1,1) part of the first-order vector.
   - **Built-in check.** The cross part of the denominator is 4π⟨δ(r₁₂)⟩, which is 0 for a triplet. It comes out 10⁻⁴⁵ to 10⁻⁴⁹ in every basis. The total ℓ₁ reproduces run 7's committed values digit for digit at every basis.
   - **Result (estimate): ℓ₁,cross = 1.711 041 52 × 10⁻⁴.** The basis sequence (sub = 2, 3, 4) changes it by 8 × 10⁻¹¹, then 2 × 10⁻¹⁵, and the wider exponent range by 2 × 10⁻¹⁸. So u is well below 10⁻¹⁰. The leading-order cross part is exactly 0 for 1s2s.
   - It is 0.6% of ℓ₁. Moving it from SE to N changes a₅₀(N) by −8.2 × 10⁻⁵, so H1's D5(N) becomes about +0.0002 against U = 0.002. A cross part above 0.004 would have been visible.
   - **Reading (*judgment*):** at α⁵ the cross term is far too small for the data to tell the two conventions apart. The α⁵ data accept this run's assignment, but they do not test it. At α⁷ the needed cross part, T_L,cross = 0.09 to 0.32 in units of mα²(Zα)⁵, is more than a thousand times this α⁵ effect (8 × 10⁻⁵ in units of mα²(Zα)³). It must come from the relativistic current and retardation terms (E_L2, E_L3), as the frozen-core estimate below suggests, not from the dipole cross term. So the α⁷ cross part has to be computed directly.
3. **2³P₀ and 2³P₂.** These need the J-dependent α⁷ terms of each group (fine-structure VP and SE; arXiv:1001.5116v2), plus S_FS. This run gives only the centroid's E_exch part and VP.

Context only, not evidence (*judgment*). The largest expected cross piece is the partner of the seagull term in E_L2. In RV1's frozen-core form (claim P-037: (8Z/(9π)) Q₃ ln(Z²k₀/2), 80/88 of the logarithm) it gives (8/(9π))Q₃,₀(ln k₀(1S) − ln 2) = 0.294 with ln k₀(1S) = 2.984 128 556. That lies inside the model window above, as it must, since it is the same model. It is not the α expansion's cross term for overlapping 1s2s electrons, and it has not passed N3's blind check. So it says nothing about which picture is right.

## 4. Run 2: which E_L terms are cross, and the largest cross piece

> Run 2: 2026-12-14, GitHub Actions run 49385659280, Claude Opus 5.5 (claude-opus-5-5, max effort). Sections 4.1–4.3 are exact SymPy, apart from the labelled judgments. Section 4.4 is an **estimate**.

### 4.1 Convention, from PYP21's own definition

PYP21 (arXiv:2103.01037v2, `hea7lamb_v2.tex` lines 221–223) defines E_exch by excluding "all diagrams with photons emitted and absorbed by the same electron". So E_L is split by the electrons at which the soft photon is emitted and absorbed. Call this the **vertex label**.
- Electron a's current is i[H, r_a] (RBL22 eq:10): δj_a = −½ p_a p_a² − ½ O_ab p_b, with O^ij = δ^ij/r + r^i r^j/r³.
- A term is cross when the emitting electron a and the absorbing electron b differ.
- So the two-body current paired with p_b, −½⟨O_ab p_b G p_b⟩, is **cross**, although both momenta act on electron b.
- *Judgment*: PYP21's class of diagrams is taken to match the all-order N group, as in run 1.
- The alternative **momentum label** would count that term as direct (SE group). Section 4.3 gives a test that separates the two labels.

### 4.2 The large-k log constants of the cross terms ([n2_cross_logs.py](n2_cross_logs.py) → [output](n2_cross_logs_output.txt))

D_cross is the 1/k coefficient of k P(k) for the cross terms, in RBL22's normalisation (P_L2 = 2⟨δj G P⟩). How it was derived:
- the operator algebra was done in SymPy on a generic potential and a test function;
- the contact term of ∂^i∂^j(1/r), −(4π/3)δ^ij δ³(r), was checked by a Gaussian test integral.

Results:
- **E_L1's cross part has no Z-dependent operator.** The Z-dependent parts of H_Breit are functions of r_a alone, so they commute with p_b. The second-order part is 8π⟨H_B G′ δ³(r₁₂)⟩, which is 0 for a triplet. This holds for the raw commutator form. Eigenstate identities can turn e–e operators into combinations that contain Z, for example YPP18's identity for p(δ/r³ − 3rr/r⁵)p, which produces (Zr₁/r₁³ − Zr₂/r₂³)·r/r³, a ZQ₁₈-type operator.
- **E_L2's one-body current** p_a p_a² meets only the e–e potential in [V, p_b], so it carries no Z either.
- **E_L2's two-body current:** D_2b,cross = −ZQ₆₂ − (4/3)ZQ₃ − 2Q₁₀. Q₁₀ scales as Z⁴, so it does not reach 1/Z¹. The Z-dependent part is exactly twice YPP18's D_2b^L (arXiv:1808.00806v3, `bethe_rel_v4.tex`, SHA-256 9c93d826…cb63943c, lines 808–812; the file name differs from the `main.tex` that run 1's note gave, but the hash is the same). So under the vertex label all of YPP18's D_2b^L is cross. Its partner paired with p_a has +2Q₁₀ and no Z; that is why YPP18's total has no Q₁₀.

### 4.3 The test that decides the label

1. **An exact pattern in E_exch.** Take E_exch's log coefficient c_L (the coefficient of L) and its implicit ln Z (inside Q₅₂, Q₅₄, Q₅₈, Q₆₃). For ZQ₃, Q₁₀, ZQ₁₈ and ZQ₆₂, the implicit ln Z equals 2c_L exactly; for Q₆T it does not.
2. **What the pattern means.** For those four operators, E_exch contains c_L ln(1/(αr)²). That is a logarithm cut off at k ~ 1/(αr), where the dipole approximation fails for a photon passing between the electrons.
3. **The condition** (*judgment*). Then D_cross = 3π c_L for these four operators. The same condition is exactly what cancels E_exch's ln Z leftover: −(4/(3π)) D_cross ln Z = −4 c_L ln Z.
4. **What E_L3 must supply.** The table gives, for each operator, the required D_cross, the two-body current's share, and E_L3's cross constant under each label.

| operator | D_cross needed | two-body current | E_L3 cross, vertex label | E_L3 cross, momentum label |
|---|---|---|---|---|
| ZQ₃ | −22/15 | −4/3 | **−2/15** | **−22/15** |
| ZQ₆₂ | −1/5 | −1 | +4/5 | −1/5 |
| ZQ₁₈ | +2/5 | 0 | +2/5 | +2/5 |

- **Assumption behind the table.** After reduction to PYP21's operator basis, E_L1's cross part and the one-body current's cross part add nothing to ZQ₃, ZQ₆₂ or ZQ₁₈. For ZQ₃ PYP20's split of the diagrams supports this (see below). For ZQ₆₂ and ZQ₁₈ it is not checked, because of the identities noted in section 4.2. So only the ZQ₃ row is a firm test.
- So the two-body current carries 10/11 of the three-body logarithm. That is RV1's "80/88" (P-037), now derived from the α expansion.
- The ZQ₃ coefficient of E_L3's cross constant decides the label: −2/15 under the vertex label, −22/15 under the momentum label. It is not computed yet. It needs ⟨T_a (H − E)³ T_b⟩ and ⟨W_a (H − E)³ p_b⟩ (YPP18 eq:PL3c and appendix C) for a ≠ b, to first order in the e–e interaction.
- **Support from the literature, not our own computation.** RV1 recomputed PYP20's chain "H₁ + E_L3" from PYP20's starting formula (claim P-037). That chain carries 8/45 of the 88/45 three-body logarithm, which is exactly the 1/11 (−2/15 of −22/15) that the vertex label leaves to E_L3. Under the momentum label E_L3 would have to carry all of it. So PYP20's own split of the diagrams agrees with the vertex label.
- At leading order, with no e–e interaction in H, E_L3's cross part is 0 for 1s2s: the operators are of rank 1 and 2 between s states. Its Z⁵ part comes from one e–e interaction, as ℓ₁,cross did at α⁵.

### 4.4 The two-body-current cross term at leading order ([n2_l2b_cross.py](n2_l2b_cross.py) → [output](n2_l2b_cross_output.txt))

- **A one-electron problem.** At leading order (hydrogenic 1s2s, G₀ without the e–e interaction), electron a enters only through the averaged tensor Ō(r) = ∫ρ(r₁) O(r₁ − r) d³r₁. Only its longitudinal part W(r) = 2Φ − Ψ″ acts, because the absorbing electron goes s → p → s. Here Φ = ∫ρ/|r₁ − r| and Ψ = ∫ρ |r₁ − r|, using O^ij = 2δ^ij/r − ∂^i∂^j r (checked in SymPy). The densities are |1s|², |2s|² and the exchange density 1s·2s. W is in closed form; W_1s(0) = 4/3, W_1s → 2/r at large r.
- **Method.** The p-channel pseudo-states of H2 run 7 (bethe_log_ps.py, sources in the span) give E_L2,B = (2/(3π)) Σ_t s_t Σ_m c_m Δ_m ln Δ_m, with c_m = ⟨χ_m|W R_L′⟩⟨χ_m|R_R′⟩ over the four direct and exchange terms. The left overlaps are computed by quadrature.
- **Check (sum rule).** −Σ_t s_t Σ_m c_m Δ_m must equal the exact D_2b,cross at leading order, −(4/3)Q₃,₀ − Q₆₂,₀ = −0.602 162 (section 4.2, with H2's exact Q₃,₀ = 49/108). Result: the sum rule misses by 1.5 × 10⁻⁵ with the coarse bases (zeta spacing 2^(1/2)), by 5 × 10⁻⁸ at spacing 2^(1/3), and by 1 × 10⁻¹⁰ at 2^(1/4). The value of E_L2,B moves with the spacing accordingly (table in the output file).
- **Result (estimate): E_L2,B = +0.289 268**, in units of mα²(Zα)⁵. How u was obtained: u = 8 × 10⁻⁶. It is the sum of two parts: the shift from extrapolating in the basis range (k P_B − A − D/k falls as k^(−3/2), so the truncation error goes as 1/ζ_max; spacing 2^(1/3), ζ_max = 2¹² and 2¹⁴), and the change from spacing 2^(1/3) to 2^(1/4) at ζ_max = 2¹². The seven bases span 0.288 86 to 0.289 26.
- **By term** (basis spacing 2^(1/3), ζ_max = 2¹⁴; output file). The term where the 1s electron absorbs the photon and W comes from the 2s density, +M(1s; W_2s; 1s), gives +0.327 and carries most of the log constant (D part −0.642). The other direct term, +M(2s; W_1s; 2s), gives +0.160. The two exchange terms together give −0.198. So the piece is mainly the inner electron's Bethe-log-like response to the outer electron's averaged Breit field, the picture of RV1's frozen-core model.
- **Comparison with RV1.** RV1's frozen-core estimate of this piece (P-037; section 3 above) was 0.294. The exact leading-order value is 0.005 (1.7%) lower. In effective-log form: E_L2,B = −(2/(3π)) D_2b,cross ln k_eff gives ln k_eff = 2.264, against RV1's ln k₀(1S) − ln 2 = 2.291.

### 4.5 Where T_N stands

T_N = 0.2217 + T_L,cross, with T_L,cross = E_L2,B + (the rest).
- **With E_L2,B alone, T_N = 0.2217 + 0.2893 = 0.511.** That is inside RV1's model window (0.50–0.54) and about 0.18 above the polynomial window (0.31–0.33).
- **The rest is not computed:**
  - E_L1's cross part at leading order with the e–e Breit operators (the O term and πδ(r₁₂)) in H_B. It is nonzero for 1s2s, because an e–e operator can move both electrons between s and p;
  - the corrections with one e–e interaction (order 1/Z) to the cross terms with one-body operators: E_L1 (p⁴, Zδ), E_L2 (p_a p_a²) and E_L3 (retardation). Under the vertex label, E_L3 must carry −2/15 of the ZQ₃ logarithm. The α⁵ analogue ℓ₁,cross was tiny (1.7 × 10⁻⁴), but these are different operators.
- **Size of the rest, by the log constants only** (*judgment*, a heuristic and not a computation):
  - At Z⁵ the computed piece holds 91% of the cross log constant D_cross for the operators of section 4.3. E_L3 must hold the other 9%: D = −0.062, under the vertex label.
  - If E_L3's cross part had the same effective logarithm as E_L2,B (ln k_eff = 2.264), it would add +0.030, so T_N ≈ 0.54.
  - The other pieces have small or zero log constants for 2³S. By the argument of section 4.2, E_L1's e–e cross term has only e–e operators in its log constant: contact terms like Q₆T, and Q₁₈-type terms through identities. For 2³S these are small (Q₆T,₀ = 1/162, Q₁₈,₀ = 0.0017); this was not computed term by term. A small log constant does not bound a finite part.
  - So the polynomial window (0.31–0.33) would need the uncomputed pieces to add about −0.19. Nothing in the log constants points to that.
- *Reading (judgment)*: the cross piece that carries 10/11 of the three-body logarithm is now computed, and it sits where RV1's model put it. Whether the rest is small decides between the two pictures. So far this leans towards RV1's reading, but it is not yet evidence for the model.

### 4.6 Next run, in order

> Run 3 did item 1 (section 5). Section 5.5 has the current plan.

1. E_L3's cross D constant for ZQ₃, to first order in the e–e interaction. It decides the label (−2/15 under the vertex label).
2. E_L1's leading-order cross term with the e–e Breit operators. This needs two-electron intermediate states: a product basis of one-electron pseudo-states, as in n2_bethe_cross.py.
3. The 1/Z corrections of the one-body cross terms (E_L1, E_L2, E_L3), extending n2_bethe_cross.py (run 1) to the relativistic operators.
4. Then T_N with u, and the comparison with 0.50–0.54 and 0.31–0.33.

## 5. Run 3: E_L3's cross constant, and the label test

> Run 3: 2026-12-14, GitHub Actions, Claude Opus 5.5 (claude-opus-5-5, max effort). Everything in this section is exact SymPy, apart from the labelled judgments. No new estimate.

### 5.1 What was computed ([n2_l3_cross.py](n2_l3_cross.py) → [output](n2_l3_cross_output.txt))

The Z-dependent part of the large-k constant D of E_L3's cross terms, derived from its definition.
- **Definition.** D₃ is the 1/k coefficient of k P_L3(k). Its a ≠ b part is (3/4)⟨[[A, H], [H, [H, B]]]⟩ + (1↔2), with A = p₁ⁱe^{−ik·r₁} and B = p₂ʲe^{ik·r₂}, angular-averaged with the transverse projector (YPP18 eq:L3a and eq:C12).
  - RBL22's P_L3 (eq:14) has the same normalisation as YPP18's. RBL22's factor 2 (line 601) concerns P_L2 only. So D₃ needs no conversion, unlike D₂.
  - In E_L3 the photon couples to p_a e^{ik·r_a}. The electron at a vertex is the electron whose momentum appears there. So the vertex label and the momentum label give the same E_L3 cross part: the a ≠ b terms.
- **Which terms carry Z (checked in code).** H = K + V_N + V_ee, with V_N = −Z/r₁ − Z/r₂. Expanding the three slots gives YPP18's eight terms T₁…T₈.
  - T₁ and T₃ vanish for any V, because [V, [V, B]] = 0. T₈ has no V. In T₅–T₇, and in the V_N V_N parts of T₂ and T₄, replacing V by V_N leaves a commutator of an electron-1 operator with an electron-2 operator, so they vanish too. The code confirms all of this at a test point: below 10⁻¹⁶⁹, with 40-digit arithmetic.
  - So the Z part of D₃,cross is (3/4)(T₂ + T₄), each with one V_N slot and one V_ee slot.
  - T₂ and T₄ are multiplication operators. T₄ = ∇L·∇R, with L = [A, V] and R = [V, B]; the identity [f, [K, g]] = ∇f·∇g was checked on generic functions.
- **Contact term.** Only T₄ has one. It comes from ∂∂(Z/r_a) = regular part − (4π/3)Zδ^{ij}δ³(r_a). It gives −(4/45)[4πZδ³(r₁)/r₂ + (1↔2)].
  - The regular parts are spherical principal values, which is how PYP21's Q₆₂ is defined.
  - Contact terms at r₁₂ = 0 multiply functions that are regular there, so they vanish for triplet states and were dropped.
- **Exactness.** The exponentials are truncated after k², which is exact for the k² coefficient. The regular parts were evaluated exactly at seven configurations with integer |r₁|, |r₂| and |r₁ − r₂|, so no square roots remain, and with r₁ different at each point. They were fitted to PYP21's operators Q₁₈ = r₁·r/(r₁³r³) and Q₆₂ = rⁱrʲ(δⁱʲr₁² − 3r₁ⁱr₁ʲ)/(r₁⁵r³) at two points. The residuals at the other five points are exactly 0.
- **Check against the literature.** Our T₂ and T₄ agree exactly with YPP18's printed T₂ and T₄ (arXiv:1808.00806v3, `bethe_rel_v4.tex`, appendix C, after eq:C12): the Z parts, the contact term, and the e–e 1/r⁴ parts, at all seven points. YPP18's equations were read by this run and not re-transcribed blind. They serve only as a comparison, not as an input.

### 5.2 Result

**Z part of D₃,cross = −(2/15) ZQ₃ + (4/5) ZQ₆₂ + (7/5) ZQ₁₈** (raw commutator form; the Z-free e–e operators are not included).

For 2³S at leading order (H2's exact leading values) this is −0.060 373, of which ZQ₃ alone gives −0.060 494.

### 5.3 The label test

| operator | needed (3πc_L) | two-body current, vertex label | E_L3 cross (this run) | total, vertex label | total, momentum label |
|---|---|---|---|---|---|
| ZQ₃ | −22/15 | −4/3 | −2/15 | **−22/15, passes** | −2/15, fails by 4/3 |
| ZQ₆₂ | −1/5 | −1 | +4/5 | **−1/5, passes** | +4/5, fails by 1 |
| ZQ₁₈ | +2/5 | 0 | +7/5 | +7/5, off by +1 | +7/5, off by +1 |

- **The ZQ₃ row is the firm test (section 4.3), and the vertex label passes it.** Under the momentum label the three-body log would not cancel between E_exch and E_L,cross. So, given run 2's judgment D_cross = 3πc_L, the cross part of E_L is fixed: the two-body current paired with p_b is cross.
- **The three-body logarithm splits 10/11 to 1/11, both parts now computed.** The two-body current carries −4/3 = 10/11 of −22/15. E_L3's cross part carries −2/15 = 1/11. That is the same 1/11 as RV1's recomputation of PYP20's H₁ + E_L3 chain (8/45 of 88/45, P-037), now from E_L3's definition.
- **ZQ₆₂ passes too**, in raw form.
- **ZQ₁₈ is off by +1** in raw form, under both labels. This row was never firm. Eigenstate identities turn e–e operators into ZQ₁₈ terms, and E_L3 itself carries one: YPP18's T₅–T₇ give p(δ/r³ − 3rr/r⁵)p with coefficient 1 in D₃,cross (YPP18's printed terms; not computed here). YPP18's identity turns that operator into (1/4)(Zr₁/r₁³ − Zr₂/r₂³)·r/r³ plus e–e terms, which is +½ZQ₁₈. E_L1's e–e Breit terms can do the same. So the ZQ₁₈ row can only be judged once all the e–e operators of E_L1, E_L2 and E_L3 are reduced to PYP21's basis together. That gives the next run a check: after the reduction, the cross parts must bring ZQ₁₈ to +2/5.

### 5.4 Where T_N stands

- Unchanged: T_N = 0.2217 + 0.2893 + (the rest) = 0.511 + (the rest).
- E_L3's cross part at Z⁵ is entirely a first-order effect of the e–e interaction. At leading order its P(k) vanishes for 1s2s (section 4.3). Its D at Z⁵ (−0.0604) comes from operators with one V_N and one V_ee.
- *Heuristic, not a computation:* run 2 put E_L3's cross finite part at about +0.03 by giving it E_L2,B's effective logarithm, with D = −0.062. With this run's D = −0.0604 that heuristic moves by less than 0.001.
- So the open pieces are as in section 4.5: E_L1's e–e cross term at leading order, and the first-order corrections of the one-body cross terms (E_L1, E_L2's one-body current, E_L3).

### 5.5 Next run, in order

> Run 4 did item 1 (section 6). Section 6.5 has the current plan.

1. E_L1's leading-order cross term with the e–e Breit operators (product basis of one-electron pseudo-states). Its log constant, reduced together with the e–e operators of E_L2 and E_L3, must bring the ZQ₁₈ row to +2/5. That is a check on it.
2. The first-order (1/Z) corrections of the one-body cross terms (E_L1, E_L2's one-body current, E_L3) for 2³S, extending n2_bethe_cross.py.
3. T_N with u, and the comparison with 0.50–0.54 and 0.31–0.33. 2³P is still open.

## 6. Run 4: E_L1's cross term with the e–e Breit operators

> Run 4: 2026-12-14, GitHub Actions run 49415770730, Claude Opus 5.5 (claude-opus-5-5, max effort). The kernel and the identities are exact SymPy; the value is an **estimate** (pseudo-state sums).

### 6.1 What was computed ([n2_l1ee_cross.py](n2_l1ee_cross.py) → [output](n2_l1ee_cross_output.txt))

Item 1 of section 5.5: the cross part of E_L1 at leading order in 1/Z, for 2³S.
- **Definition.** RBL22 eq:12: P_L1 = 2⟨H_B G′ P G P⟩ + ⟨P G (H_B − ⟨H_B⟩) G P⟩, with H_B of eq:7. The cross part has p₁ at one photon vertex and p₂ at the other (vertex label, section 4.1). Leading order means hydrogenic 1s2s and resolvents without the e–e interaction.
- **Only the e–e Breit operators contribute.** They are H_ee = πδ³(r₁₂) − ½p₁ⁱOⁱʲp₂ʲ.
  - The one-body terms (−p⁴/8 and (πZ/2)δ³(r_a)) keep each electron's angular momentum. So p₁ … p₂ cannot bring both electrons back to s states.
  - The −⟨H_B⟩ term multiplies ⟨p₁G²p₂⟩, which is 0 at leading order.
- **Two parts.**
  - Vertex: H_ee sits between the two photon resolvents.
  - Perturbed wave function (pwf): H_ee changes ψ, and the change needs a component with both electrons in p states.
  - In the pwf part πδ³(r₁₂) drops out, because ψ(r, r) = 0 for a triplet.
- **Method.**
  - O is divergence-free, so each electron's momentum may act on the bra or on the ket, with one sign per move. Every matrix element is written with transition currents that never differentiate a pseudo-state.
  - The angular integral then gives one kernel: **Ω(r₁, r₂) = (32π²/3)/r_> − (32π²/15) r_<²/r_>³**. It is exact SymPy, from the definition of O.
  - The radial double integrals have a closed form (a ₂F₁).
  - The intermediate states are H2 run 7's p-channel pseudo-states, as in run 2.

### 6.2 Checks

- **Kernel.**
  - Ω agrees with direct angular quadrature to 8 × 10⁻²⁵.
  - A second derivation gives the same K for test functions, to 15 digits. It uses the divergence form ∫∫J₁OJ₂ = 2∫∫J₁·J₂/r₁₂ + ∫∫(∇·J₁) r₁₂ (∇·J₂) with multipole expansions.
  - The ₂F₁ radial formula agrees with quadrature, including a negative outer power (tests).
- **Vertex sum rule (completeness).** The pseudo-state sum of the log constant equals the direct evaluation with the source functions, to 10⁻³⁷.
- **The log constant against an exact value.** This is the strongest check.
  - The total log constant of this piece is ⟨[p₁ᵏ, [H_ee, p₂ᵏ]]⟩. The extra term 8π⟨H_B G′δ³(r₁₂)⟩ vanishes for a triplet (run 2).
  - With [p₁ᵏ, [f(r₁ − r₂), p₂ᵏ]] = −∇²f and ∇²Oⁱʲ = (2/r⁵)(δⁱʲr² − 3rⁱrʲ) − (16π/3)δⁱʲδ³(r) (both SymPy), this is −π⟨∇²δ³(r₁₂)⟩ + ⟨(δⁱʲ/r³ − 3rⁱrʲ/r⁵)p₁ⁱp₂ʲ⟩ − (8π/3)⟨δ³(r₁₂)p₁·p₂⟩.
  - For s-orbital products at leading order, the last two terms vanish (*judgment*, argued in words): O is transverse, the currents φ_c∇φ_a of s orbitals are gradients, and ψ(r, r) = 0.
  - The first term is −Q6T/2, with Q6T = 4π⟨p δ³(r) p⟩, p = (p₁ − p₂)/2 (H2's hydrogenic_lo.q6t gives Q6T,₀ = 1/162).
  - **The pseudo-state sums agree.** The δ part comes out −1/324 = −Q6T,₀/2, to 2 × 10⁻³⁸. The Breit-tensor parts of the vertex (−0.007 422) and of the pwf (+0.007 422) cancel to 10⁻⁴⁰.
  - This checks the relative sign and normalisation of the vertex and pwf Breit forms, which are derived differently, and the δ term's angular factor against H2's independent code.
- **Convergence.** Five bases (22 to 44 functions, spacings 2^(1/2) and 2^(1/3)) agree to 3 × 10⁻¹¹.
- **The framework against run 1 (α⁵ analogue).** With H_ee replaced by the Coulomb 1/r₁₂, the same vertex and pwf formulas give the cross part of the first-order nonrelativistic Bethe logarithm.
  - Result: ℓ₁,cross = 1.711 041 519 5 × 10⁻⁴, against run 1's 1.711 041 519 4 × 10⁻⁴ (difference 10⁻¹⁴).
  - Run 1 used H2 run 7's machinery in a different formulation (divided differences of x ln 2x, both exchange symmetries).
  - The split also agrees to all printed digits: ψ₁ part −0.004 823 835 151 and vertex +0.005 208 819 493. To compare, our parts are converted to run 1's log cutoff (k = ½ instead of 1), which shifts each part by ln 2 times its log constant (±0.006 401). The total log constant is 0.
  - This checks the factors of 2, the exchange signs, the two-resolvent k-integral and the pwf normalisation of this run's framework. It does not check the Breit kernel itself; the kernel checks above do that.

### 6.3 Result

**E_L1,ee,cross = +0.001 148 335 (u 3 × 10⁻¹¹; estimate, the spread over the bases)**, in units of mα²(Zα)⁵, in RBL22's β_L convention (as E_L2,B).
- Vertex +0.000 545 (Breit tensor +0.000 971, δ term −0.000 427); pwf +0.000 604.
- So this piece is 250 times smaller than E_L2,B. It cannot move T_N.
- Its log constant at leading order is the contact value −Q6T,₀/2 for 2³S. In raw operator form it also contains p₁ⁱ(δⁱʲ/r³ − 3rⁱrʲ/r⁵)p₂ʲ, the type that YPP18's identity turns into ZQ₁₈ terms (section 5.3). So this operator belongs in run 3's ZQ₁₈ bookkeeping, although its value vanishes here. That bookkeeping is still open.

### 6.4 Where T_N stands

- T_N = 0.2217 (E_exch) + 0.2893 (E_L2,B) + 0.0011 (E_L1,ee) + (the rest) = **0.512 + (the rest)**.
- The rest is item 2 of section 5.5: the first-order (1/Z) corrections of the cross terms with one-body operators. That is, one e–e Coulomb interaction in ψ, in E or in a resolvent, combined with:
  - E_L1's one-body Breit terms (p⁴, Zδ);
  - E_L2's one-body current p_a p_a²;
  - E_L3's retardation terms. Their log constant has Z part −0.0604 (run 3), the only sizeable one left.
- *Heuristic, not a computation* (as in sections 4.5 and 5.4): with E_L2,B's effective logarithm, E_L3's cross part would add about +0.03. The α⁵ analogue of the one-body cross terms (ℓ₁,cross, run 1) was 1.7 × 10⁻⁴.
- The polynomial window (0.31–0.33) still needs the rest to be about −0.19. Nothing computed so far points that way. But the rest is not computed, so T_N is still not decided.

### 6.5 Next run, in order

> Run 5 did item 1 (section 7). Section 7.6 has the current plan.

1. **E_L3's cross part at first order in the e–e interaction (2³S).**
   - From RBL22 eq:a:4 with ⟨L²⟩ = 0: P_L3 = (k²/10)[3⟨Q G Q⟩ − 2⟨M G P⟩], with Q = Σ_a (r_a p_a)⁽²⁾ (rank 2) and Mʲ = Σ_a p_aⁱ(2δⁱʲr_a² − r_aⁱr_aʲ).
   - The cross parts are Q₁GQ₂ (needs the quadrupole exchange term of 1/r₁₂, d-channel pseudo-states, and ψ₁'s d–d part) and M₁Gp₂ (dipole type, as in run 1's code).
   - First check the large-k structure of the cross part, k P = G k² + F k + A + B/√k + C ln k/k + D/k. With pseudo-states the moments Σ c Δⁿ show whether B and C vanish for the cross part.
   - A constraint on C (*judgment*, from the group structure): E_L's only ln²Z term, −2Q₁Z³/π, is cancelled by E_SE alone, and E_exch has no ln²Z term (n2_groups_output.txt sections 1 and 2). Since C terms give ln²Z, the total C of all cross parts must be 0. The group structure says nothing about B/√k, which gives no ln Z.
   - B and C from their derivations (*judgment*): YPP18 (`bethe_rel_v4.tex` lines 712–720, 817–820, 1078–1090) obtains B₁, B₂, B₃, C₁ and C₃ from forward scattering of one electron off the nucleus. All are Z²⟨δ³(r_a)⟩ or Z³⟨δ³(r_a)⟩, with the soft photon on the same electron at both ends. Under the vertex label these are direct terms. So the cross parts should have no B/√k and no C ln k/k term. Their large-k form is G k² + F k + A + D/k + …, and the pseudo-state sums need only the polynomial subtractions used in runs 2 and 4. Check this numerically: the moments Σ c Δⁿ must converge with the basis.
   - Its D must reproduce run 3's −(2/15)ZQ₃ + (4/5)ZQ₆₂ + (7/5)ZQ₁₈ at Z⁵ (−0.060 373) plus the e–e operators.
2. **E_L2's one-body current at first order.** −2⟨p₁p₁²Gp₂⟩ + (1 ↔ 2). The source p p²|s⟩ ∝ (ε + 1/r)R′ − R/r² is not square-integrable at r = 0. Rewrite p² = 2(h + Z/r) so that every source stays in the span of the basis (H2 run 7's lesson).
3. **E_L1's one-body terms at first order.** Use RBL22's regularised H′_B and H″_B (eq:r:1–r:6), to avoid p⁴ and δ³(r_a) sources.
4. Then T_N with u, and the comparison. 2³P is still open.

## 7. Run 5: E_L3's cross part at first order in the e–e interaction

> Run 5: 2026-12-15, GitHub Actions run 49423363034, Claude Opus 5.5 (claude-opus-5-5, max effort). The angular algebra is exact SymPy; the value is an **estimate** (pseudo-state sums at finite photon energy plus a fitted tail).

### 7.1 What was computed ([n2_l3first_cross.py](n2_l3first_cross.py) → [output](n2_l3first_cross_output.txt))

Item 1 of section 6.5: E_L3's cross part at first order in 1/Z, for 2³S.
- **Definition.** For a ³S state RBL22's eq:a:4 reads P_L3 = (k²/10)[3⟨QⁱʲGQⁱʲ⟩ − 2⟨MʲGPʲ⟩], with Q the symmetric traceless (r_a p_a) tensor and Mʲ = Σ_a p_aⁱ(2δⁱʲr_a² − r_aⁱr_aʲ) (⟨L²⟩ = 0). The script checks in SymPy that eq:14's k̂ average gives (1/15)(3Q·Q′ + 5A·A′), with no scalar part, for generic tensors.
- **Cross part.** In E_L3 the vertex and momentum labels agree (section 5.1): the cross part is the a ≠ b terms. By exchange symmetry, P_cross = (k²/10)[6⟨Q₁GQ₂⟩ − 4⟨M₁Gp₂⟩].
  - The antisymmetric (L_a) part, 5Σ_{a≠b}⟨A_aGA_b⟩, starts at 1/Z², because L₂ψ₀ = 0 for 1s2s.
  - Q and M are Hermitian. On an s orbital they give a d wave with radial source rR′ (Q) and a p wave with source r²R′ (M); p gives R′.
- **First order.** One 1/r₁₂ in the bra wave function, in the ket wave function, or between the two resolvents (vertex). The E₁ shift multiplies ⟨Q₁G₀²Q₂⟩ = 0. Only the matching multipole of 1/r₁₂ acts: l = 2 for Q, l = 1 for M. The angular factors are 2/15 and 1/3 (SymPy).
- **Basis.** H2 run 7's code, in the p and d channels, with extra Slater functions so that every source (R′, r²R′, rR′) lies exactly in the span (the H2 lesson; source norms to 3 × 10⁻⁴⁰).

### 7.2 Checks

- **Exact F coefficient.** YPP18's F₃ = ⟨E − V − 1/(5r)⟩. Its −1/(5r) is exactly the a ≠ b part, derived in SymPy in the script (check_F_cross: the double commutator with 1/r₁₂, its k² coefficient and the k̂ average). So the k¹ coefficient of the cross part is −(1/5)⟨1/r₁₂⟩₀ = −137/3645 for 2³S. The pseudo-state sums give it to 2 × 10⁻⁴² in every basis. This tests the relative weight of the Q and M terms, both angular factors, and the vertex and wave-function parts together.
- **α⁵ analogue.** The same code with p at both vertices reproduces run 1's ℓ₁,cross = 1.711 041 519 4 × 10⁻⁴ to 10⁻¹⁴.
- **The 1/k constant D, against an independent target.** D_cross at Z⁵ = (3/4)(T₂ + T₄ + T₅ + T₆ + T₇) of YPP18 (eq:C12):
  - run 3's Z part (T₂, T₄): −0.060 373;
  - plus the e–e part (T₅–T₇, printed by YPP18 and read here, not re-derived): −(7/15)Q6T + (1/4)⟨PTP⟩ + ⟨pTp⟩ = −(7/15)Q6T₀ + ½⟨p₁Tp₁ + p₂Tp₂⟩₀, with T = δⁱʲ/r³ − 3rⁱrʲ/r⁵ (principal value);
  - ⟨p₁Tp₁⟩₀ by a 2D quadrature (script, 30 digits) = Q₁₈,₀ − 1/486 = −0.000 385. The two pieces match Q₁₈,₀ and −1/486 to 10⁻³³ (proved exactly in run 6, section 8.7);
  - **target D = −0.063 638.**
  - Fits of k R(k) with D free (form D + E/√k + E₂/k) give −0.0626, −0.0629 and −0.0632 as the fit window moves up (2⁴–2⁹, 2⁵–2⁹, 2⁶–2¹⁰). They approach the target from above, within 1%.
- **No ln k/k term.** A fit with an added C ln k term has larger residuals, and its C (−0.0021, −0.0017, −0.0011 over the same windows) shrinks towards 0 as the window moves up. So the data support run 4's judgment (NOTES 6.5) that the cross parts carry no C ln k/k term, for this piece.
- **Convergence.** At fixed k ≤ 512, the bases with spacings 2^(1/3) and 2^(1/4) agree to 5 × 10⁻⁵ in k R(k). A larger range (ζ up to 2¹² instead of 2⁸) changes k R(512) by 10⁻⁶.
- **Caught in my own work.**
  - The equal-pole limit (a = b, every diagonal term) of R(k) and of its integral first had the wrong sign. The moments do not use that branch, so the exact F check passed anyway. The bug showed up as a 30% change of the Q term between basis spacings. It is fixed, and a test now checks both formulas against brute force.
  - Before that fix, a coarse basis (spacing 2^(1/2)) also suggested a ln k/k term in the M term. Finer spacing and the fix removed it.

### 7.3 Why the pseudo-state D cannot be used here

The source p|s⟩ = R′ is a p wave that does not vanish at r = 0 (the cusp of the s orbital). (h − ε)R′ ≈ −2/r², which is not square-integrable. So in a finite basis the moments with two or three powers of (h − ε) on that side grow with the basis range: the pseudo-state "D" is 0.12, 44.8, −0.07 and −0.13 in the four bases. At fixed k the resolvent damps those states, and k R(k) converges. So the finite part is computed as:
- E_L3,cross = (2/(3π))[∫₀^K R dk − D ln K + ∫_K^∞ (R − D/k) dk], with R(k) = kP − Gk² − Fk − A;
- the first integral is exact for the pseudo-state function;
- D is the target above;
- the tail comes from the fitted E k^(−3/2) + E₂ k^(−2).

Runs 2 and 4 used the pseudo-state sum rules directly. That worked there because their log constants need only one power of (h − ε).

### 7.4 Result

**E_L3,cross = +0.0292 (u 0.0013; estimate)**, in units of mα²(Zα)⁵, in RBL22's β_L convention (as E_L2,B and E_L1,ee).
- Central value: basis spacing 2^(1/4), ζ ≤ 2¹⁰ (53 + 50 functions); fit window 2⁵–2⁹, form with E₂; K = 256.
- u is the largest deviation over 72 variants: four bases, three fit windows, two tail forms and K = 128, 256, 512. The forms without E₂ fit worse and give the low end (0.0279).
- Almost all of it is the M term. k R(k) of the Q term stays near −0.0015 at every k.
- In effective-log form, −(2/(3π)) D ln k_eff with D = −0.063 638 gives ln k_eff = 2.16 (E_L2,B: 2.26). Run 2's heuristic (+0.03) was close.

### 7.5 Where T_N stands

- T_N = 0.2217 (E_exch) + 0.2893 (E_L2,B) + 0.0011 (E_L1,ee) + 0.0292 (E_L3,cross) = **0.541 + (the rest)**. That is at the upper edge of RV1's model window (0.50–0.54) and 0.21 above the polynomial window (0.31–0.33).
- The rest: the first-order cross terms of E_L1's one-body Breit operators (p⁴, Zδ) and of E_L2's one-body current p_a p_a². Their log constants have no Z part (run 2). Their e–e parts at Z⁵ are not evaluated. The α⁵ analogue of such terms (ℓ₁,cross) was 1.7 × 10⁻⁴.
- *Reading (judgment):* the polynomial window would now need the rest to be about −0.22. Nothing computed so far is that large except E_L2,B itself. T_N is still not decided.

### 7.6 Next run, in order

> Run 6 did item 1 (section 8). Section 8.6 has the current plan.

1. **E_L2's one-body current at first order:** −2⟨p₁p₁²Gp₂⟩ + (1↔2) at Z⁵.
   - The source p p²|s⟩ is not square-integrable at r = 0. Rewrite p² = 2(h + Z/r) (section 6.5), or evaluate at fixed k as in this run.
   - Its F-type check is the a ≠ b part of the k⁰ moment.
   - Its D at Z⁵ has e–e operators only; derive them before comparing.
2. **E_L1's one-body terms at first order,** with RBL22's regularised Breit operators (eq:r:1–r:6), by the fixed-k method.
3. **Then T_N with u,** and the comparison with 0.50–0.54 and 0.31–0.33. 2³P is still open.
4. Optional: prove ⟨p₁Tp₁⟩₀ = Q₁₈,₀ − 1/486 (an identity seen numerically here).

## 8. Run 6: E_L2's one-body-current cross term at first order

> Run 6: 2026-12-15, GitHub Actions, Claude Opus 5.5 (claude-opus-5-5, max effort). The target D is exact SymPy; the value is an **estimate** (pseudo-state sums).

### 8.1 What was computed ([n2_l2a_cross.py](n2_l2a_cross.py) → [output](n2_l2a_cross_output.txt))

Item 1 of section 7.6: the cross term of E_L2's one-body current at first order in 1/Z, for 2³S.
- **Definition.** RBL22 eq:13 and eq:10, re-read this run from the arXiv source (`bethelog_helike3.tex`, same SHA-256 as in section 3): P_L2 = 2⟨δj G P⟩ with δjⁱ = −½ Σ_a p_aⁱp_a² − ½ Σ_{a≠b} O_abⁱʲ p_bʲ.
  - The one-body current of electron a paired with p_b, a ≠ b, is cross (vertex label, section 4.1).
  - By exchange symmetry, k P_1b,cross = −2k⟨p₁ⁱp₁² G p₂ⁱ⟩ in total.
  - Section 7.6 wrote "−2⟨p₁p₁²Gp₂⟩ + (1↔2)"; read literally, that counts the exchange partner twice. Only that plan's wording was wrong; the code uses the expression above.
- **First order.** The same three parts as run 5's M term: one 1/r₁₂ between the resolvents (vertex), or in the bra or the ket wave function (pwf_L, pwf_R).
  - X = p p² on electron 1, Y = p on electron 2; dipole part of 1/r₁₂; angular factor 1/3.
  - k P carries one power of k, and there is no G or F term (RBL22: G₂ = F₂ = 0).
  - The E₁ shift multiplies ⟨X₁G₀²Y₂⟩ = 0.
- **The singular source.** p p²|s⟩ = −i φ′ x̂ Y₀₀ with φ = p²R. For hydrogenic orbitals φ′ = 2(ε + 1/r)R′ − 2R/r², which goes as 1/r² at the nucleus.
  - It is not square-integrable. But it pairs finitely with every p-channel basis function (e^(−ζr) does not vanish at r = 0), and the resolvent maps it into L².
  - The weights x_n = ⟨χ_n|p p²|s⟩ were computed two ways. One is the direct overlap with the singular source. The other is the Galerkin identity ⟨χ_n|p²|R′⟩ = 2(e_n⟨χ_n|R′⟩ + ⟨χ_n|R′/r⟩), exact because R′ is in the span.
- **The degenerate 2s–2p pole.** The 2p pseudo-state has Δ = 0 relative to 2s.
  - Its velocity-form weight ⟨2p|p|2s⟩ vanishes, because p = i[h, r] and the two states are degenerate. So the doubly degenerate vertex term (which would diverge at k → 0) and the zero-pole pwf_L terms vanish. The code checks this (10⁻⁵¹).
  - Terms with one zero pole are finite and kept.

### 8.2 The constants A and D

- **A** = −2⟨δj P⟩_cross = 2⟨p₁ⁱp₁²p₂ⁱ⟩ at first order. It comes from the pwf sums: **+0.016 463 654 891**, the same to 10⁻¹⁵ in every basis.
- **D** = 2⟨δj (H − E) P⟩_cross = −2⟨p₁ⁱp₁² [H, p₂ⁱ]⟩ = −2∫(∂₁ⁱ∇₁²ψ)(∂₂ⁱV)ψ.
  - The nuclear part of ∂₂V depends on r₂ only. It drops out, because ∂ⁱ∇² is anti-self-adjoint in r₁ and ψ is real. So D has no Z, as run 2 found in raw form; this run gives its value.
  - With run 5's angular average θ(r₁ − r₂)/r₁², **D_target = −703/162 + ln(3⁹/2⁸) = +0.002 826 980 694** for 2³S. It is exact (SymPy: the inner integral is elementary, the outer one is a regulated sum of Γ functions). A 30-digit quadrature agrees to 5 × 10⁻³⁵.
- **Unlike run 5, the pseudo-state D converges.** It misses D_target by 9 × 10⁻⁹ (spacing 2^(1/3)) and by 7–8 × 10⁻¹¹ (2^(1/4)); five bases of 35–61 functions.
  - Why it converges here: it needs at most one power of (h − ε) on the singular side, and (h − ε) of a regular p wave is bounded at r = 0. Run 5's D needed two or three powers.
  - Why it is a check: the pseudo-state D uses the weights, the signs, the vertex and pwf normalisations and the radial double integrals. D_target uses none of them.

### 8.3 Checks

- **Source.** The source built by term-list algebra equals the hydrogenic form at test radii (difference exactly 0).
- **Weights.** Direct and Galerkin weights agree to 10⁻³⁵–10⁻⁴².
- **α⁵ analogue.** The same code with p at both vertices reproduces run 1's ℓ₁,cross = 1.711 041 519 4 × 10⁻⁴, to about 10⁻¹⁴.
- **D.** The pseudo-state D against the exact target (section 8.2).
- **Swap.** ⟨p₁p₁²Gp₂⟩ = ⟨p₁Gp₂p₂²⟩. Moving the singular source to the other vertex changes which sums it enters (pwf_L and pwf_R swap roles), but k P(k), A, D and the finite part stay the same to 10⁻⁴⁵ (test, 21-function basis).
- **No ln k/k term.** Fits of k R(k) = k(kP − A) with D free (form D + E/√k + E₂/k) give 0.002 827 2 to 0.002 828 0 for the windows 2⁴–2⁹, 2⁵–2⁹ and 2⁶–2¹⁰, against the target 0.002 827 0. With an added C ln k term, C = 3.4, 2.3 and 1.1 × 10⁻⁵ over the same windows: it shrinks as the window moves up, and the residuals are larger. So, as in run 5, the data show no ln k/k term in this cross piece.
- **Two methods.** Method (I) is the pseudo-state sums with their own A and D, as in runs 2 and 4. Method (II) is run 5's fixed-k evaluation, with D = D_target and a fitted k^(−3/2) + k^(−2) tail.
  - With the tail form that includes E₂, they agree within 3 × 10⁻⁷.
  - The form without E₂ fits about 100 times worse and gives up to 0.001 331. It sets u.
  - Method (I) over the five bases: 0.001 317 228 2, 0.001 317 239 9 (spacing 2^(1/3)); 0.001 317 199 6, 0.001 317 199 8, 0.001 317 199 8 (spacing 2^(1/4)). The two largest bases agree to 1.3 × 10⁻¹¹; the finer spacing moves the value by 3–4 × 10⁻⁸.

### 8.4 Result

**E_L2,1b,cross = +0.001 317 2 (u 1.3 × 10⁻⁵; estimate)**, in units of mα²(Zα)⁵, in RBL22's β_L convention (as the other pieces).
- Central value: method (I) in the largest basis.
- u is the larger of twice the change between the two largest bases and the spread between the methods. The spread between the methods is the larger one.
- Parts: vertex +0.004 109, pwf_L −0.001 043, pwf_R −0.001 749.
- So this piece is about as small as E_L1,ee (+0.001 148), and 220 times smaller than E_L2,B.

### 8.5 Where T_N stands

- T_N = 0.2217 (E_exch) + 0.2893 (E_L2,B) + 0.0011 (E_L1,ee) + 0.0292 (E_L3,cross) + 0.0013 (E_L2,1b) = **0.5426 + (the rest)**. The computed part has u = 0.0013 (linear sum; almost all of it from E_L3,cross).
- That is 0.003 above the upper edge of RV1's model window (0.50–0.54), and 0.21 above the polynomial window (0.31–0.33).
  - For reference (RV1 FINDINGS.md 3.5, read, not recomputed): the window's upper end is RV1's version of the model scaled to the whole three-body logarithm (factor 1.1 = 88/80), for which y_N − 1.1 × model is constant at 0.5366(2). The computed part of T_N is 0.006 above that. The missing piece and the model's own approximations (frozen core) are both larger than our u, so this difference is not a test yet.
- **The rest** is E_L1's one-body Breit terms, −p_a⁴/8 + (πZ/2)δ³(r_a), at first order in the e–e interaction.
  - Its log constant D is 0 at Z⁵. ⟨[p₁, [H_B, p₂]]⟩ vanishes for the one-body H_B, because the operator on electron 2 commutes with p₁. And 2⟨H_B G′ [p₁, [V, p₂]]⟩ = 8π⟨H_B G′ δ³(r₁₂)⟩ = 0 for a triplet (run 2). So no log constant drives this piece.
  - Every first-order cross piece computed so far is between 0.001 and 0.03 in size.
- *Reading (judgment):* for the polynomial window, the last piece would have to be about −0.22. Nothing computed so far is that large except E_L2,B itself. T_N is still not decided until that piece is computed.

### 8.6 Next run, in order

> Run 7 did items 1 and 2 (section 9). It did not need RBL22's eq:r:1–r:6 for the main method; it used and checked their one-electron form in check (vii).

1. **E_L1's one-body terms at first order (the last missing piece).**
   - Definition: RBL22 eq:12, P_L1 = 2⟨H_B G′ P G P⟩ + ⟨P G (H_B − ⟨H_B⟩) G P⟩, with the one-body part of H_B (eq:7).
   - The cross part (p₁ at one photon vertex, p₂ at the other) at first order in 1/r₁₂ is second order in two perturbations, H_B and V. H_B and V can each sit in the bra or ket wave function, between the resolvents, or in the energy (⟨H_B⟩ and E₁).
   - Large-k constants: A = −2⟨H_B G′ P²⟩_cross = −4⟨H_B G′ p₁·p₂⟩ at first order; D = 0 (section 8.5).
   - Use RBL22's regularised H′_B (eq:r:1–r:6), so that no p⁴ or δ³ source is needed. Read this run (`bethelog_helike3.tex` lines 356–400): H′_B = −½(E − V)² + ¼∇₁²∇₂² − (Z/4)(r₁/r₁³)·∇₁ − (Z/4)(r₂/r₂³)·∇₂ − ½p₁Op₂ with H_B|φ⟩ = H′_B|φ⟩ + {H − E, Q}|φ⟩, Q = −¼(Z/r₁ + Z/r₂ − 2/r) (eq:r:1–r:3), used in the pwf part (eq:r:4); the vertex part uses the Hermitian H″_B with Q′ = Q − E/2 and −½(H − E)² (eq:r:5–r:6). These forms treat the one-body and e–e Breit terms together (through −½(E − V)²). So the natural target is the whole E_L1 cross part at Z⁵, which must equal run 4's E_L1,ee (+0.001 148) plus the missing one-body piece. Run 4's number then serves as a partial check.
   - **Check eq:r:2 in SymPy before using it** (*judgment*, not checked this run). RBL22 says it holds "for any trial function". But −Σp_a⁴/8 = −½T² + ¼∇₁²∇₂² with T = H − V, and −½T² contains −½(H − E)², which vanishes only on eigenstates. In eq:r:4 the operator acts on the eigenstate (⟨ψ|H_B), so this may be harmless there; eq:r:6 (vertex part) keeps the −½(H − E)² term explicitly. Verify on which states each identity holds, including the δ terms from ∇²(1/r_a) and ∇²(1/r), before building on it.
   - The fixed-k method of run 5 and this run's two-way weights carry over.
   - **The terms** (derived in words this run, *not yet in code*). E_L1 is the first-order change of the Bethe-log integral under H → H + λB, B = b₁ + b₂ the one-body Breit terms: ψ → ψ + λG′Bψ, E → E + λ⟨B⟩, G → G + λG(B − ⟨B⟩)G. At zeroth order in V = 1/r₁₂ every cross term vanishes (B keeps each electron's l). At first order only the dipole part of V can make the needed flip ((s, p) ↔ (p, s), or (s, s) ↔ (p, p)). With G = G₀ + G₀(V − E_V)G₀, ψ = ψ₀ + ψ_V and G′ expanded likewise, the nonzero cross terms are:
     - from 2⟨B G′ P G P⟩: ψ_V's (p, p) part in the bra or the ket; V inside G (between p₂ and p₁); V inside G′ (G′₀VG′₀ and its projector terms);
     - from ⟨P G (B − ⟨B⟩) G P⟩: ψ_V in the bra or the ket; V in either G.
     - The E_V and first-order ⟨B⟩ shifts multiply terms with no flip, so they vanish.
   - **A pitfall for the basis.** The p-channel basis of runs 1–6 uses e^(−ζr) functions, which do not vanish at r = 0, so that R′ is in the span. On those functions ⟨χ|p⁴|χ⟩ diverges (p²χ ~ 1/r²). So b = −p⁴/8 must not be applied to p-channel pseudo-states directly. Either use the regularised form, or a regular p basis (r e^(−ζr)) for the states that b acts on. The true intermediate state G₀(k)p₂ψ₀ is regular (it goes as r at the origin), so the quantity itself is finite.
2. **Then T_N with u,** the comparison with 0.50–0.54 and 0.31–0.33, and the journal statement. 2³P is still open.
3. Done in this run: the identity ⟨p₁Tp₁⟩₀ = Q₁₈,₀ − 1/486 of section 7.2 (section 8.7).

### 8.7 Run 5's ⟨p₁Tp₁⟩₀ identity, now exact ([n2_ptp_exact.py](n2_ptp_exact.py) → [output](n2_ptp_exact_output.txt))

Item 3 of section 7.6. Run 5 reduced ⟨p₁Tp₁⟩₀ to two radial integrals F1 + F2 and found F1 = Q₁₈,₀ and F2 = −1/486 to 10⁻³³ by quadrature.
- This run evaluates both in exact arithmetic (SymPy): F2 directly, and F1 with the order of integration swapped (elementary inner integral; regulated Γ sums for the outer one, as for D in section 8.2).
- **F1 = 176/81 + ln(16√3/243) = Q₁₈,₀ exactly** (H2's exact leading value), and **F2 = −1/486 exactly**.
- So run 5's e–e part of the target D, −(7/15)Q6T₀ + Q₁₈,₀ − 1/486, is exact, given run 5's reduction (by parts and the angular average, derived in its docstring) and YPP18's printed T₅–T₇ (read, not re-derived).

## 9. Run 7: E_L1's one-body cross term, and T_N

> Run 7: 2026-12-15, GitHub Actions run 49440308919, Claude Opus 5.5 (claude-opus-5-5, max effort). The values are **estimates** (pseudo-state sums). The one-electron shifts, the Z-scaling test and the identity of check (vii) are exact.

### 9.1 What was computed ([n2_l1b_cross.py](n2_l1b_cross.py) → [output](n2_l1b_cross_output.txt))

Item 1 of section 8.6: the cross term of E_L1's one-body Breit operators, b = −p⁴/8 + (πZ/2)δ³(r) on each electron, at first order in 1/Z, for 2³S.
- **Idea.** RBL22's P_L1 (eq:12) is exactly d/dλ of the nonrelativistic P(k) = ⟨PGP⟩ under H → H + λH_B. The one-body part of H_B only changes the one-electron Hamiltonian, h → h + λb, in every channel.
  - So the cross part at first order in V = 1/r₁₂ is run 6's α⁵ analogue (vertex and both wave-function parts, dipole part of V), evaluated with λ-dependent one-electron data.
  - E_L1,1b,cross = (2/(3π)) dI/dλ at λ = 0, with I the method-(I) finite part. The derivative is a central difference (λ = 10⁻¹⁵, 50 digits).
  - The λ-dependent data: the 1s and 2s energies and orbitals (first order, from the s-channel pseudo-states), the p-channel pseudo-states of h + λb, and V's dipole matrix elements with the changed orbitals.
  - D_L1,cross = 0 (section 8.5), and the pseudo-state D stays 0 at every λ. So the finite part subtracts only A.
  - Spin–orbit terms drop out: they are rank 1 in the orbital space, and the dipole sum of an S state is a scalar.
- **The p channel.** The p basis contains e^(−ζr), so that R′ is in the span, and ⟨p⁴⟩ diverges on those functions.
  - On the true intermediate states (regular p waves) p⁴/4 = (h + 1/r)², and δ³ gives 0.
  - So b is −½(h_Gal + 1/r)² there: the basis matrix −½[HS⁻¹H + HS⁻¹W + WS⁻¹H + W2], with W = ⟨1/r⟩ and the finite W2 = ⟨1/r²⟩.
  - *Judgment:* this converges to the true matrix elements. For Galerkin resolvent images h_Gal u_N → hu, and u_N/r → u/r by Hardy's inequality.
- **The s channel.** True matrix elements of b: finite on Slater s functions φ_i, with the δ³ term φ_i(0)φ_j(0)/8.
- RBL22's regularised operators (eq:r:1–r:6) are not needed for the main method. Section 8.6 asked to check eq:r:2 before using it. Only its one-electron form is used, in check (vii), and it is checked there.
- **Radial double integrals:** run 4's formula, with a finite-sum form (a Frullani integral for r⁻¹) at 110 digits in place of the ₂F₁. It is about 40 times faster and agrees with the ₂F₁ form to 10⁻⁴⁰ (test).

### 9.2 Checks

- **Z-scaling, the strongest test of the machinery.** With b = 1/r the one-electron Hamiltonian is p²/2 − (1 − λ)/r.
  - The first-order cross integral scales as Z′³ (Z′⁴ from the k integral, 1/Z′ from V; D = 0, so no log). So dI/dλ = −3I(0) exactly, and A = −2⟨p₁·p₂⟩ scales as Z′.
  - The code gives dI/dλ + 3I(0) = 1 × 10⁻⁸ (spacing 2^(1/2)), 2 × 10⁻¹³ (2^(1/3)) and 5 × 10⁻¹⁶ to 5 × 10⁻¹⁹ (2^(1/4)); dA/dλ + A(0) = 2 × 10⁻¹⁶ to 2 × 10⁻¹⁸ (2^(1/4)).
  - This checks every part of the λ machinery (orbital changes, energy shifts, p-state perturbation, V matrices), except the (h + 1/r)² form of the p channel.
- **One-electron shifts, exact:** ⟨b⟩ = −1/8 (1s) and −5/128 (2s), the Dirac values without spin–orbit; ⟨2p|b|2p⟩ = −7/384.
- **λ = 0** reproduces run 1's ℓ₁,cross (1.711 041 52 × 10⁻⁴).
- **D stays 0:** dD/dλ is below 10⁻²⁹ in every basis.
- **The singular orbital, two ways (check vii).** The true first-order orbital is singular at the nucleus.
  - With q = −1/(4r): bR = b′R + (h − ε)(qR), where b′ = −½(ε + 1/r)² − ¼(r/r³)·∇. This is RBL22's eq:r:1–r:2 for one electron: the δ³ term and the singular part of p⁴ cancel against (h − ε)(qR).
  - The identity was verified on every s basis function, both sides as exact integrals: error below 4 × 10⁻³⁵.
  - Hence δR = g′b′R − (q − ⟨q⟩)R, because g′(h − ε) = −(1 − |s⟩⟨s|). The singular +R/(4r) part is exact, and only g′b′R goes through the basis.
  - The main method instead builds +R/(4r) from the even-tempered e^(−ζr) functions (an exponential-sum approximation of 1/r down to r ~ 1/ζ_max).
  - The two agree. In the bases (−2, 8, 2), (−2, 8, 3), (−2, 12, 3), (−2, 8, 4) and (−2, 12, 4) (notation (kmin, kmax, sub) for ζ = 2^(k/sub)), the regularised form gives −0.000 250 643, −0.000 250 146, −0.000 250 149, −0.000 250 140 and −0.000 250 140, against the main method's −0.000 243 630, −0.000 250 191, −0.000 250 189, −0.000 250 141 and −0.000 250 140. In (−2, 12, 4) they differ by 1 × 10⁻¹⁰. The regularised form converges faster: its coarsest basis is off by 5 × 10⁻⁷, the main method's by 7 × 10⁻⁶.
  - Caught in my own work: my first version of this check had the sign of the explicit part wrong (I wrote +(q − ⟨q⟩)R). It gave +0.000 71. With the sign fixed, the two methods agree.
- **Second discretisation of p⁴ (check vi):** −½(H + W)S⁻¹(H + W) gives the same value to 10 digits. This check is weak: in a one-off look at basis (−2, 8, 2) (not in the committed output) the two matrices differed by at most 2.5 × 10⁻⁴, against entries up to 10³.
- **Large k:** k[kP_L1 − A_L1] falls like 1/k from k = 64 to 16 384 in every basis. So there is no 1/k, k^(−1/2) or ln k/k term, as section 6.5 expected for cross parts.
- **Split** (a one-off run in basis (−2, 8, 2), not in the committed output): the p-channel part is −0.001 83 and the s-channel part +0.001 59; they cancel to −0.000 24. The energy shifts alone give +1.0 × 10⁻⁵.

### 9.3 Result

**E_L1,1b,cross = −0.000 250 14 (u 9.8 × 10⁻⁸; estimate)**, in units of mα²(Zα)⁵, RBL22's β_L convention, as the other pieces.
- Central value: the largest basis (ζ = 2^(k/4), k/4 from −3 to 12; 65 p and 62 s functions).
- Over the bases: −0.000 243 630 (spacing 2^(1/2)); −0.000 250 191, −0.000 250 189 and −0.000 250 189 (2^(1/3), kmax 8, 10, 12); −0.000 250 141, −0.000 250 140, −0.000 250 140 and −0.000 250 140 (2^(1/4), kmax 8, 10, 12, and kmin −3).
- u is the largest of: twice the largest change among the largest bases (range at both ends, and spacing), the spread between the two p⁴ forms, and the difference from the regularised s channel (9.8 × 10⁻⁸, from the spacing change 2^(1/3) → 2^(1/4) at kmax 12; 3 × 10⁻¹⁶; 1.6 × 10⁻¹¹).
- So the last piece is tiny, like the other first-order pieces (0.001 to 0.03 in size).

### 9.4 T_N for 2³S ([n2_tn_assembly.py](n2_tn_assembly.py) → [output](n2_tn_assembly_output.txt))

The assembly script reads each piece from its committed output file, so the sum cannot drift from them.

| Piece | Run | Value | u |
|---|---|---|---|
| T_N(E_exch): PYP21's E_exch at Z⁵ | 1 | +0.221 706 | 3 × 10⁻¹² |
| E_L2,B: two-body current, leading order | 2 | +0.289 268 | 8 × 10⁻⁶ |
| E_L1,ee: e–e Breit operators, leading order | 4 | +0.001 148 | 3 × 10⁻¹¹ |
| E_L3,cross: retardation, first order | 5 | +0.029 197 | 0.0013 |
| E_L2,1b: one-body current, first order | 6 | +0.001 317 | 1.3 × 10⁻⁵ |
| E_L1,1b: one-body Breit terms, first order | 7 | −0.000 250 | 1 × 10⁻⁷ |
| **T_N** | | **0.5424** | **0.0013** |

- T_L,cross = +0.3207, that is β_L1,cross = 0.8955.
- **Comparison with the two windows** (RV1 FINDINGS.md 3.5, read, not recomputed):
  - Polynomial window 0.31–0.33: T_N is 0.212 above its upper edge, about 160 u.
  - RV1's model window 0.50–0.54: T_N is 0.0024 above its upper edge (1.8 u). Against the model scaled to the whole three-body logarithm, 0.5366(2), T_N is 0.0058 above it (3.8 U, U = u + 0.0002).
- **The mirror check.** T_SE = T − T_VP − T_N = 2.1782 (u 0.0017). It lies between the all-order SE data's polynomial intercepts with the VP share of the α⁸ log moved out: quadratic 2.1627(30), cubic 2.1982(98). In the polynomial picture T_SE would be 2.39–2.41, about 0.2 above both.
- **Reading (judgment).** The α expansion's T_N is far from the polynomial window and close to the top of RV1's model window.
  - So the result supports the model picture. The all-order two-photon-exchange data agree with the α expansion only if they contain a non-polynomial 1/Z¹ remainder of the size RV1's retardation model gives. The self-energy group, in turn, extrapolates normally.
  - It does not test the model's size beyond that. T_N is 0.0058 above the model scaled to the whole three-body logarithm, 3.8 times the combined numerical U (0.0015). But U leaves out the model's own approximations (frozen core; not yet blind-checked, task N3), which are probably larger (*judgment*).
  - The comparison is not a preregistered test (D-007). Neither window is a published value, so PREREGISTRATION.md section 2's decision rule does not apply.
- **What T_N rests on.**
  - PYP21's E_exch formula (C0's transcriptions) with H2's inputs.
  - RBL22's β_L convention.
  - The vertex label for splitting E_L (section 4.1, tested by the ZQ₃ row, section 5.3).
  - The judgment that the cross parts have no k^(−1/2) or ln k/k terms. The data of runs 5–7 support it piece by piece.

### 9.5 What is not done

- **2³P₀ and 2³P₂.** Not feasible inside N2. They need the J-dependent α⁷ terms of each group (arXiv:1001.5116v2) and S_FS (section 3, item 3), plus the cross terms of the relativistic Bethe logarithm for a P state. That means a new set of runs like runs 2–7. *Proposal for the owner:* a separate task, if the 2³P comparison is wanted.
- **A global log check, not yet made.** The five computed log constants add up to D_cross = −0.666 06 at Z⁵ (n2_tn_assembly_output.txt, last block):
  - D_2b,cross −0.602 162 (run 2), D_L1,ee −1/324 (run 4), D_L3,cross −0.063 638 (run 5), D_L2,1b +0.002 827 (run 6), D_L1,1b 0 (run 7).
  - Run 2's pattern needs 3πc_L = −0.664 208 for the ZQ₃, ZQ₆₂ and ZQ₁₈ part. The remaining −0.001 85 should be accounted for by the e–e operators (Q₆T, Q₁₀), whose log pattern run 2 left open.
  - A future run, or a checker, could close this.
- **An independent check.** Nothing in N2 is reproduced yet. *Proposal for the owner:* a blind checker task for T_N(2³S), from the definitions (RBL22 eq:11–16, PYP21's E_exch), without this file.

## 10. Files

| File | What |
|---|---|
| [n2_groups.py](n2_groups.py), [n2_groups_output.txt](n2_groups_output.txt) | Sections 1–2: identity with YPP23, ln Z by group, group constants for 2³S and the 2³P centroid (about 40 s) |
| [n2_vp_data.py](n2_vp_data.py), [n2_vp_data_output.txt](n2_vp_data_output.txt) | The all-order VP group against T_VP (seconds); imports H1's h1_analysis.py read-only, as RV1 did |
| [n2_bethe_cross.py](n2_bethe_cross.py), [n2_bethe_cross_output.txt](n2_bethe_cross_output.txt) | Section 3 item 2: direct and cross parts of ℓ₁ (2³S), reusing H2 run 7's code in both exchange symmetries (sub 2, 3, 4 in about 3 minutes; range check about 2 minutes) |
| tests/test_n2_groups.py | Identity, ln Z structure, a deliberately wrong substitution that must fail, the 2³S numbers, the VP fit, the cross split (7 tests, about 1 minute) |
| [n2_cross_logs.py](n2_cross_logs.py), [n2_cross_logs_output.txt](n2_cross_logs_output.txt) | Run 2, sections 4.1–4.3: the cross constants D of E_L1 and E_L2 (vertex label), E_exch's log pattern, and the target for E_L3 (about 25 s) |
| [n2_l2b_cross.py](n2_l2b_cross.py), [n2_l2b_cross_output.txt](n2_l2b_cross_output.txt) | Run 2, section 4.4: the two-body-current cross term at leading order by pseudo-state sums (five bases; `--quick` runs two) |
| tests/test_n2_cross_logs.py | Run 2: operator algebra, contact term, D_2b = 2 × YPP18's D_2b^L, the E_exch log pattern, the E_L3 targets (4 tests, about 30 s) |
| [n2_l3_cross.py](n2_l3_cross.py), [n2_l3_cross_output.txt](n2_l3_cross_output.txt) | Run 3, section 5: the Z part of E_L3's cross constant from its definition, the comparison with YPP18's printed T₂ and T₄, and the label test (about 4 minutes) |
| tests/test_n2_l3_cross.py | Run 3: the commutator identity, the contact term, T₂ and T₄ against YPP18 with the exact fit, the label rows, the vanishing Z-free terms, the committed result lines (5 tests, about 4 minutes) |
| [n2_l1ee_cross.py](n2_l1ee_cross.py), [n2_l1ee_cross_output.txt](n2_l1ee_cross_output.txt) | Run 4, section 6: E_L1's cross term with the e–e Breit operators at leading order, by pseudo-state sums; the kernel Ω, its checks, the log-constant split (five bases, about 6 minutes; `--quick` runs two) |
| tests/test_n2_l1ee_cross.py | Run 4: Ω in closed form and its three routes, the ₂F₁ formula against quadrature, the SymPy identities, the sum rule and log constant (−Q6T,₀/2, Breit parts cancelling) in a small basis, the Coulomb analogue against run 1's ℓ₁,cross and split, the committed central value and sum rules (6 tests, about 2 minutes) |
| [n2_l3first_cross.py](n2_l3first_cross.py), [n2_l3first_cross_output.txt](n2_l3first_cross_output.txt) | Run 5, section 7: E_L3's cross part at first order by pseudo-state sums at fixed k, the exact F check, the target D, the tail fits and the finite part (four bases, about 6 minutes; `--quick` runs two) |
| tests/test_n2_l3first_cross.py | Run 5: the angular algebra, the SymPy derivation of the F target, the pole formulas against brute force (including the equal-pole limit), the exact F and the α⁵ analogue in a small basis, the e–e part of the target D, the committed result (6 tests, about 1 minute) |
| [n2_l2a_cross.py](n2_l2a_cross.py), [n2_l2a_cross_output.txt](n2_l2a_cross_output.txt) | Run 6, section 8: E_L2's one-body-current cross term at first order, by pseudo-state sums (method I) and at fixed k (method II); the singular source two ways; the exact target D; tail fits (five bases, about 11 minutes on a loaded 4-core runner; `--quick` runs two) |
| tests/test_n2_l2a_cross.py | Run 6: the source and a₁, the exact D target, the pole formulas against brute force (zero and equal poles), a small basis (Galerkin weights, degenerate 2p, A, D, the α⁵ analogue), the committed result (5 tests, about 40 s) |
| [n2_ptp_exact.py](n2_ptp_exact.py), [n2_ptp_exact_output.txt](n2_ptp_exact_output.txt) | Run 6, section 8.7: run 5's radial integrals for ⟨p₁Tp₁⟩₀ in exact arithmetic (about 30 s) |
| tests/test_n2_ptp_exact.py | Run 6: F1 = Q₁₈,₀ and F2 = −1/486 exactly; the committed output (2 tests, about 25 s) |
| [n2_l1b_cross.py](n2_l1b_cross.py), [n2_l1b_cross_output.txt](n2_l1b_cross_output.txt) | Run 7, section 9: E_L1's one-body Breit cross term at first order as a λ-derivative; the Z-scaling check; the second p⁴ form; the regularised s channel; large-k data (eight bases plus the checks, about 15 minutes on a 4-core runner; `--quick` runs two) |
| tests/test_n2_l1b_cross.py | Run 7: the finite-sum radial integrals against the ₂F₁ form, the exact one-electron shifts, the Z-scaling check and the α⁵ limit, the smallest committed Breit value and its large-k fall-off, the regularised s channel (identity and agreement), the committed result (6 tests, about 1 minute) |
| [n2_tn_assembly.py](n2_tn_assembly.py), [n2_tn_assembly_output.txt](n2_tn_assembly_output.txt) | Run 7, section 9.4: T_N(2³S) summed from the committed outputs of runs 1–7, the comparison with both windows, the mirror T_SE, and the sum of the log constants (seconds) |
| tests/test_n2_tn_assembly.py | Run 7: the six pieces as read from the outputs, the committed sum and its reading (2 tests, seconds) |
