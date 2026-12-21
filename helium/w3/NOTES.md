# W3: the relativistic Bethe logarithm E_L for 2³S and 2³P (lead's notes)

Task W3 in `helium/TASKS.md`. Preregistered, confirmatory for the total E_L (PREREGISTRATION.md section 0). Lead: Claude Fable 5.2 at max effort (D-005). Not blind: the lead knows the published values, so every value follows a rule pushed before its rows, and every number is pushed before a script compares it.

All numbers in this file are **estimates** unless a line says "exact".

## 0. Status

- Run 1 (2026-12-21, GitHub Actions): this plan (step 1 of the task), pushed before any row of W3 was computed. Then the start of step 2, the one-electron limit (section 9 says how far it got).
- Run 2 (2026-12-21, GitHub Actions): step 3 started with E_L2 of 2³S: the current operator, the four large-k constants A₂, B₂, C₂, D₂ under rules and compared, the source vector over a ³P basis with tests, and two first-look trials of the response. No value of E_L2 yet (section 10).
- Run 3 (2026-12-21, GitHub Actions): a fast evaluator for the source vector, a production driver for P_L2(k), trial D, and rule E2a: **E_L2(2³S) = 335.849 (u 0.39), a first-milestone estimate; it agrees with the published 335.8675(36)** (section 11). Not yet: the second milestone, the no-repulsion test, 2³P, E_L3, E_L1.

## 1. Sources (versions and checksums of the files read in run 1)

| Key | What | arXiv version, file | SHA-256 of the e-print |
|---|---|---|---|
| YPP18 | Yerokhin, Patkóš, Pachucki, Phys. Rev. A 98, 032503 (2018), with erratum | 1808.00806v3, `bethe_rel_v4.tex` | 970ec38b…14e76d |
| PYP21 | Patkóš, Yerokhin, Pachucki, Phys. Rev. A 103, 042809 (2021) | 2103.01037v2, `hea7lamb_v2.tex` | baae273a…a81488d |
| YPP22b | Yerokhin, Patkóš, Pachucki, Eur. Phys. J. D (2022) | 2207.04722v1, `bethelog_helike3.tex` | 49f75019…f1d69096 |
| JCP05 | Jentschura, Czarnecki, Pachucki, Phys. Rev. A 72, 062102 (2005) | physics/0603123v1, `nrqed4.tex` | 34edb879…55dc6e |

Line numbers below refer to these files. The published target values are already in `helium/targets/reference_values.yaml` (S3, checked blind by S4), except JCP05's Table I, which C8 read once (`helium/checks/c8/REPORT.md`, F1) and I read again in run 1 (lines 1244–1245): for 1S, β₁ = −3.268 213 21(1), β₂ = −40.647 026 69(1), β₃ = 16.655 330 43(1), 𝓛 = −27.259 909 48(1). Two readings by leads; no blind transcription yet.

## 2. Definitions (PYP21's convention)

Atomic units, the factor α⁷m dropped (PYP21 Table 1 and Table 5 print E_L in units of α⁷m; YPP18 Table 1 prints the same digits "in atomic units"). P⃗ = p⃗₁ + p⃗₂, r = r₁₂, G(k) = 1/(E − H − k), V = −Z/r₁ − Z/r₂ + 1/r.

E_L = E_L1 + E_L2 + E_L3 (YPP18 lines 196–198; PYP21 lines 184–186).

**Cutoff.** PYP21 lines 176–193: the photon momentum is cut at Λ = λα² (λ in atomic units of energy), and E_L is what remains when every λ-dependent term is dropped. YPP18 writes the same thing as an integral to infinity with the terms A, B/√k taken off everywhere and (C ln k + D)/k taken off above k = 1 a.u. (lines 236–248, 277–288, 331–343). The two agree because ∫₁^λ (C ln k + D)/k dk = (C/2) ln²λ + D ln λ has no constant term. The dropped terms cancel against E_SE and E_exch (C1's findings P-016, P-017); that cancellation is not part of W3.

**The three parts** (YPP18's normalization; YPP22b's P_L2 is twice YPP18's, line 601):

- Breit correction (lines 210–218): E_L1 = (2/3π) ∫ k dk P_L1(k),
  P_L1 = 2⟨H⁽⁴⁾ [1/(E−H)′] P⃗ G P⃗⟩ + ⟨P⃗ G [H⁽⁴⁾ − ⟨H⁽⁴⁾⟩] G P⃗⟩, with the spin-independent Breit Hamiltonian H⁽⁴⁾ of line 221 (label `H4`).
- Current correction (lines 256–268): E_L2 = (4/3π) ∫ k dk P_L2(k), P_L2 = ⟨δj⃗ G P⃗⟩, δjⁱ = i[H⁽⁴⁾, r₁ⁱ + r₂ⁱ] = −½(p₁ⁱp₁² + p₂ⁱp₂²) − ½(δⁱʲ/r + rⁱrʲ/r³)(p₁ʲ + p₂ʲ).
- Retardation (lines 295–321): E_L3 = (2/3π) ∫ k dk P_L3(k), with P_L3 of label `eq:PL3c`: (k²/10) [3⟨T G T⟩ − (5/2k)⟨L²⟩ − 2⟨W G P⟩], T the symmetric traceless part of Σ p_aⁱr_aʲ and Wʲ = Σ p_aⁱ(2δⁱʲr_a² − r_aⁱr_aʲ).

**Finite parts** (labels `eqL1`, `eqL2`, `eqL3`): with k P_Li = G_i k² + F_i k + A_i + B_i/√k + C_i ln k/k + D_i/k + w_i(k) (G, F only for i = 3) and any K ≥ 1,

E_Li = c_i { ∫₀^K k P_Li dk + ∫_K^∞ w_i dk − [G_i K³/3 + F_i K²/2 + A_i K + 2B_i √K + (C_i/2) ln²K + D_i ln K] },  c₁ = c₃ = 2/3π, c₂ = 4/3π.

The result must not depend on K: that is a built-in check of every row.

**Other conventions.** YPP22b's β_Li = [E_Li + (2/3π)((C_i/2) ln²Z² + D_i ln Z²)]/(Z³⟨δ³(r₁) + δ³(r₂)⟩) moves the cut from 1 a.u. to Z² a.u. (lines 709–716; with YPP22b's own C₂, D₂, twice YPP18's). JCP05's hydrogen β₁, β₂, β₃ (labels `defbeta1`–`defbeta3`, cut at (Zα)²) are, for S states: β₁ ↔ E_L1, β₂ ↔ E_L3 (quadrupole), β₃ ↔ E_L2 (current). The spin terms of JCP05's H_R and δj drop out for an S state after the sum over the photon polarization (to be checked in code, not assumed, when a P reference state is used).

**What is compared** (section 2 rule, per term and for the total; records named by `location` in `reference_values.yaml`):

| Row | Target | Status |
|---|---|---|
| E_L1, E_L2, E_L3 of 2³S, 2³P | PYP21 Table 1 = YPP18 Table 1 | not seen before; intermediate rows of the preregistered total |
| E_L of 2³S, 2³P | PYP21 Table 5 | **preregistered, confirmatory** |
| E_L of He⁺(1S) | PYP21 Table 5 (−785.107) | built-in one-electron check; C0 re-assembled it from the printed formula (exploratory, seen) |
| E_L(He) − E_L(He⁺) | derived from the two rows above | reported; not a printed number |
| β_L1, β_L2, β_L3, β_L at Z = 2 | YPP22b Tables 1, 2 | the same quantities in another convention; reported, not counted twice |
| A_i, D_i, F₃, G₃, D | YPP18 Table 1 | intermediate; D was seen in W2 (exploratory there) |
| β₁, β₂, β₃ of hydrogen 1S | JCP05 Table I | built-in one-electron check |

## 3. The large-k constants

Formulas: YPP18 Appendix A (A₁ line 665, B₁ 715, C₁ 720, D₁ 738–753), Appendix B (A₂ 781, B₂ 820, C₂ 834, D₂ 843–849), Appendix C (G₃ 875, F₃ 885, A₃ 893–905, B₃ 1084, C₃ 1088, D₃ 1107–1116), with ⟨1/r₁³⟩ regularized as in lines 760–763 and p⃗₁ 4πδ³(r₁) p⃗₁ read with the projection of lines 1119–1122. C1 (P-017) found a typo in the intermediate D₃ᴴ, not in the final D₃.

- B_i and C_i are multiples of ⟨δ³(r₁) + δ³(r₂)⟩: B₁ = √2 Z²π⟨δ⟩, C₁ = Z³π⟨δ⟩, B₂ = −4√2 Z²π⟨δ⟩, C₂ = 2Z³π⟨δ⟩, B₃ = 8√2 Z²π⟨δ⟩, C₃ = −8Z³π⟨δ⟩ (⟨δ⟩ short for the sum over both electrons).
- A_i, D_i, F₃, G₃ are first-order expectation values, except the second-order terms in A₁ and D₁. Most operators are in H3's and H5's tables (the Q_i of PYP21 Table 4, already compared); the rest are new first-order work, by the exact Hylleraas integrals where the powers allow and by H5's quadrature otherwise.
- **Check C5 (A2's map):** each constant is also obtained from a free fit of our own k P_Li(k) at large k. A constant that the fit does not reproduce is a finding, and blocks that part's value.
- A sum rule from the one-electron limit, to be tested in code and not used before that: PYP21's He⁺ formula (lines 683–685) fixes the hydrogen 1s combination D₁ + 2D₂ + D₃ (YPP18 normalization) and C₁ + 2C₂ + C₃ = −3Z⁶.

## 4. Step 2: the one-electron limit (hydrogen-like 1s)

**Why first.** It tests every definition of section 2 (the factors 2/3π and 4/3π, the subtraction, the cut at k = 1 a.u.) against JCP05's ten-digit values, gives our own E_L(He⁺, 1S) for step 5, and gives the exact shape of the large-k tail that the helium fits will need.

**Method** (`helium/w3/hydrogen_el.py`). One electron, charge Z. For ε = E − k < 0 put κ = √(−2ε), ν = Z/κ. The Sturmian functions S_n(r) = (2κr)^(l+1) e^(−κr) L_n^(2l+1)(2κr) are orthogonal with weight 1/r and diagonalize the radial operator: (H_l − ε) S_n = [κ(n + l + 1) − Z] S_n / r. So ⟨f|(H_l − ε)⁻¹|g⟩ = Σ_n ⟨f|S_n⟩⟨S_n|g⟩ / (N_n [κ(n + l + 1) − Z]), N_n = (n + 2l + 1)!/n!. For sources r^m e^(−Zr) (and r^m ln r e^(−Zr) for the perturbed 1s function) the overlaps have closed generating functions. The sums run in ball arithmetic (python-flint `arb`) until the terms fall below the working precision. These identities are checked in code: against SymPy for small n, against a separate linear solve in a Slater basis at a few k, and against the closed form of the dipole P(k).

- P_L2: the source δj ψ = −p⃗[(E + Z/r)ψ] and p⃗ψ, p waves.
- P_L3: p-wave sources r²ψ′, ψ′ and the d-wave source rψ′ (L² = 0 for 1s).
- P_L1: the perturbed function [1/(E−H)′]H⁽⁴⁾ψ in closed form (it has a ln r term), and the vertex term from u_k = G(k)p⃗ψ with ⟨u|u⟩, ⟨u|1/r|u⟩, ⟨u|1/r²|u⟩ in the Sturmian basis.
- The k integrals: Gauss–Legendre on panels; the tail beyond the last panel from a fitted expansion in ν.

**Rule H (hydrogen), fixed here before any hydrogen row.** For each of E_L1, E_L2, E_L3 at Z = 1: the value is the row with K = 10 at the finest setting; u is the sum of the absolute changes when (i) K goes to 100, (ii) the quadrature order is lowered one step, (iii) the tail fit loses its last term, (iv) the working precision is halved; and never less than 10⁻¹². The constants A to G come from YPP18's formulas in the one-electron limit, evaluated exactly (SymPy); the free fit of check C5 must reproduce each of them, or the part has no value. E_L(He⁺, 1S) is computed at Z = 2 by the same code under the same rule (not by scaling), and the scaling law from Z = 1 is then a check. Our numbers are committed and pushed; only then are they compared with JCP05 Table I and with PYP21's −785.107.

## 5. Steps 3 and 4: helium, method by piece (a plan; each production script states its own rule first)

Wave functions: the project's Hylleraas functions with exact rational matrices (`helium/wavefunctions/`, `pstate.py`), the intermediate-state bases of R3 (`bethe_log.py` for ³Pᵒ, `pe_states.py`, `de_states.py`) with its "ladder" sectors of large exponents for the high-energy response.

1. **P_Li(k) on a k grid by linear solves**, in the symmetry of the intermediate states, with basis sectors adapted to k (exponents near √(2k)), as R3c's `lk_he.py` does for the dipole response. For a 2³S reference state E − H − k is negative definite on ³Pᵒ and ³Dᵉ, so each symmetric form ⟨f|G|f⟩ converges from one side as the basis grows; mixed forms ⟨g|G|f⟩ are split by polarization into two symmetric ones. For 2³P the ³S channel holds 2³S below the reference energy, so the low part of the integral is a principal value, done through pseudostates (YPP22b lines 577–578).
2. **Low part ∫₀^K** from pseudostates of one fixed basis (closed form per pseudostate), cross-checked by the linear solves on the overlap interval.
3. **Tail.** Subtract A to G analytically; fit w_i(k) on the grid with the forms of YPP18 lines 526–530; integrate the fit. The leading tail coefficients (order k^(−3/2)) should be ⟨δ⟩-scaled hydrogen values from section 4; that is tested by a free fit before it is used.
4. **Order:** E_L2 for 2³S first (one new source vector), then E_L3 (new ³Dᵉ and ³Pᵒ sources), then E_L1 (the perturbed function with its logarithmic singularity, the hardest; R3's regularized second-order solvers `ea_prime.py` and R3c's `ea_cond.py` handle the same H_A). Then 2³P in the same order.
5. **Built-in checks for every part:** independence of K; the constants from the free fit (C5); the same code on the product state without electron repulsion must return the hydrogen values of section 4 (R3's test case 5b); norms and sum rules of each basis.

**Precision targets (a judgment, not a rule).** The anomaly is 3.5 α⁷m. First milestone: u(E_L) ≤ 0.35 for 2³S, enough to say whether E_L can hold an error of the anomaly's size. Second: 0.035. The published 0.005 (bases of 3000 to 5000 functions in YPP18) is likely beyond the cloud runner; a `needs-spark` sub-task W3a will carry the larger bases once the scripts exist.

## 6. Rules for values and u (all parts)

- **R0, order.** Rule in the script's docstring, pushed before its rows. Number pushed before any comparing script runs. A rule that gives no value is not changed afterwards; a new rule says which rows it has seen.
- **R1, value and u.** PREREGISTRATION.md section 2: the value is the row of the largest basis; u is twice the change between the two largest bases, or the spread between extrapolation methods if that is larger. Added linearly: the change between two quadrature orders, between two K, between two tail-fit forms and between two working precisions, and u of each constant A to G times its weight in the bracket of section 2.
- **R2, sums.** u(E_L) = u(E_L1) + u(E_L2) + u(E_L3), and the same for He − He⁺, unless a script forms the sum on common rows and says so first.
- **R3, comparison.** Section 2 of the preregistration: agree if |ours − reference| ≤ u(ours) + u(reference); disagree only above three times that, and only once the checker (W3c) and the expert confirm; nothing is claimed in between.

## 7. Step 6 (exploratory, after step 5 is pushed and compared)

(a) E_L2's two-electron part and its limit test, RV1's proposal N4. (b) The cross part of E_L for 2³S split by the energy of the intermediate states, RV5 section 5.3. Both are by-products of the pseudostate form of step 2 of section 5: the split is a partial sum. Neither changes a value or a verdict.

## 8. Spend

W3's cap is $2,000 (PREREGISTRATION.md section 5); the stop rule applies at twice that. Each journal entry adds this task's spend from `runs/log.jsonl`.

## 9. Run 1 (2026-12-21, GitHub Actions run 50874969386): steps 1 and 2 done; helium not started

**Order kept (rule R0).** Plan 011f65f → code and rule H's details in the docstring of `hydrogen_el_rule.py` 8a93ade → Z = 1 values 17e0d1d → Z = 2 values 393105c → the comparison, run once, 662f29a. `compare_hydrogen.py` was committed with 17e0d1d but not run before 393105c was on `main`.

**9a. Values under rule H** (`hydrogen_el_Z1.json`, `hydrogen_el_Z2.json` and the `.txt` tables; atomic units, α⁷m dropped, cut at k = 1 a.u.; estimates). All four steps of the rule were below 2 × 10⁻¹³, so every u is the floor 10⁻¹²; u(E_L) = 3 × 10⁻¹² (R2).

| | E_L1 | E_L2 | E_L3 | E_L |
|---|---|---|---|---|
| H(1s), Z = 1 | −1.040 304 575 796 | 5.301 556 333 582 | −12.938 350 440 083 | −8.677 098 682 298 |
| He⁺(1s), Z = 2 | −41.329 518 597 934 | 313.609 993 189 180 | −1057.387 608 934 300 | **−785.107 134 343 054** |

Z = 2 was computed at Z = 2, not scaled. The scaling law E_Li(Z) = Z⁶ E_Li(1) − c_i [(C_i/2) ln²Z² + D_i ln Z²] (c_i of section 2; C_i, D_i at charge Z) then holds to 5 × 10⁻¹⁶. What the K step tests: that the bracket of section 2 is the integral of the subtracted terms (it moved the values by 10⁻⁵⁰); it does not test P_Li itself. Those are tested in `tests/test_w3_hydrogen.py` against a Slater-basis Galerkin solve and quadrature, which share nothing with the Sturmian sums.

**9b. Check C5.** A free fit of k P_Li on 2000 ≤ k ≤ 10⁶ gives back every constant: Z = 1, fit minus exact: A₁ 2 × 10⁻²⁶, B₁ −5 × 10⁻²¹, C₁ 3 × 10⁻¹⁶, D₁ −7 × 10⁻¹⁵; A₂ 3 × 10⁻²⁸, B₂ −4 × 10⁻²⁴, C₂ 7 × 10⁻²¹, D₂ −1 × 10⁻¹⁹; G₃ 2 × 10⁻⁴¹, F₃ −3 × 10⁻³⁴, A₃ 5 × 10⁻²⁷, B₃, C₃ below 4 × 10⁻²⁰, D₃ −5 × 10⁻¹⁹. Exact values (SymPy, `python helium/w3/hydrogen_el.py --constants`): A₁ = −2Z⁴, A₂ = 5Z⁴/2, G₃ = 0, F₃ = Z²/2, A₃ = −3Z⁴, B₁ = √2 Z⁵, C₁ = Z⁶, B₂ = −4√2 Z⁵, C₂ = 2Z⁶, B₃ = 8√2 Z⁵, C₃ = −8Z⁶, D₁ = Z⁶(ln(16384/Z⁴) − 11)/2, D₂ = Z⁶(9 − ln(1024 Z⁴)), D₃ = 2Z⁶(ln(4096 Z⁸) − 5). The sum rules of section 3 hold exactly: C₁ + 2C₂ + C₃ = −3Z⁶ and, at Z = 1, D₁ + 2D₂ + D₃ = 5/2 + 11 ln 2, which is what PYP21's He⁺ formula (lines 683–685) needs.

**9c. Comparison** (`compare_hydrogen.py`, `compare_hydrogen_output.txt`; section 2 rule; β_i = π E_Li at Z = 1):

| Quantity | Ours | Reference | Difference | U | Verdict |
|---|---|---|---|---|---|
| β₁(1S) = π E_L1 | −3.268 213 212 818 | −3.268 213 21(1), JCP05 Table I | −2.8 × 10⁻⁹ | 1.0 × 10⁻⁸ | agree |
| β₂(1S) = π E_L3 | −40.647 026 692 136 | −40.647 026 69(1) | −2.1 × 10⁻⁹ | 1.0 × 10⁻⁸ | agree |
| β₃(1S) = π E_L2 | 16.655 330 430 173 | 16.655 330 43(1) | 1.7 × 10⁻¹⁰ | 1.0 × 10⁻⁸ | agree |
| 𝓛(1S) = π E_L | −27.259 909 474 781 | −27.259 909 48(1) | 5.2 × 10⁻⁹ | 1.0 × 10⁻⁸ | agree |
| E_L(He⁺, 1S) | −785.107 134 343 | −785.107, PYP21 Table 5 | −1.3 × 10⁻⁴ | 5 × 10⁻⁴ (half the last digit) | agree |

So the definitions of section 2 are the published ones: the prefactors 2/3π and 4/3π, the subtraction, the cut at 1 a.u., and the map β₁ ↔ E_L1, β₂ ↔ E_L3, β₃ ↔ E_L2. JCP05's four numbers are typed in `compare_hydrogen.py` with their source line; they are not in `reference_values.yaml` and have had no blind transcription (W3c should re-type them).

**9d. Findings.**

1. **YPP18's printed formula for A₃ (lines 893–905) does not have the right one-electron limit.** Of its terms only −(4/5)(E − V)² and −2πZ δ³(r_a) survive for one electron, and with the printed overall factor 1/10 they give −3Z⁴/10. Our A₃ is −3Z⁴: from the exact moments ⟨(H − E)²⟩ of the 1s sources (SymPy), and independently from the free fit (to 5 × 10⁻²⁷). So in the printed formula at least these two terms should stand outside the 1/10. This looks like a misprint in the formula, not an error in YPP18's numbers: F₃ = ⟨E − V − 1/(5r)⟩ and G₃ have the right limit, and a rough estimate in run 1 (not kept as a script; do not rely on it) put −(4/5)⟨(E − V)²⟩ − D near Table 1's A₃ = −49.768 for 2³S. Whether the remaining two-electron terms keep the 1/10 cannot be seen from hydrogen. **Open, for the next run:** evaluate the printed formula for 2³S in both readings by script (all its operators are bulk integrands of Ψ, ∇Ψ and the Hessian, as in H5's `helium/checks/h5/table4_ops.py`), and derive A₃ for two electrons in SymPy. Not a claim of an error in the paper; a question for the expert.
2. **The reading of ⟨p⃗ 4πδ³(r) p⃗⟩ in D₁, D₂, D₃** (YPP18 lines 1119–1122: only the L = 0 part, so zero for a 1s state) is confirmed by the free fit and by the D sum rule.
3. **Deviation from rule H's wording.** Section 4 says the constants A to G come from YPP18's formulas. Because of finding 1, A_i, F₃, G₃ come from our own SymPy moments and B_i, C_i, D_i from YPP18's formulas in the one-electron limit. This was written in the docstring of `hydrogen_el_rule.py` before any row (8a93ade). A₂, F₃, G₃ equal YPP18's printed formulas in this limit (tested in SymPy); A₁ is YPP18's definition (label `A1`) evaluated with our perturbed 1s function; only A₃ differs.
4. **The tail beyond YPP18's constants** (exploratory; `hydrogen_tail_forms.py`): with y = (k/Z²)^(−1/2), l = ln(k/Z²), w₁ = Z⁴{y³[−2√2 l + √2(13/12 + π²/12 + (14/3) ln 2)] + y⁴[l² + …]}, w₂ = Z⁴{√2(π²/6 − 1) y³ + y⁴[2l + …]}, w₃ = Z⁴{−√2(10 + 4π²/3) y³ + y⁴[12 l + …]}. Recognized numerically from the Z = 1 fit (not derived); the Z = 2 fit agrees to its own accuracy. So the helium tails start at k^(−3/2) and E_L1's has logarithms up to l^(j−2) at order y^j: the fit forms of `hydrogen_el_rule.py` (`_tail_terms`) are the ones to start from.

**9e. Mistakes and repairs in run 1.** (i) I first downloaded physics/0506227 for JCP05; that is another paper (the g factor). C8's report gave the right ID, physics/0603123. (ii) SymPy's limit for the regularized ⟨1/r³⟩ returned a spurious iπ; the code now uses γR(0)² − ∫(R²)′ ln r dr, with a test of the definition. (iii) The test file's comment said it takes a minute and marked it slow; it takes 13 s, so the mark was removed (2545565). (iv) Two bugs in my own test of the angular reduction (a derivative with respect to an expression; a Python `bool` times a SymPy sum), fixed before the test was committed.

**9f. What the next run does (step 3, 2³S; nothing below has been computed).**

1. **E_L2 first.** P_L2 = ⟨δj⃗ G P⃗⟩ = −⟨D⃗ψ|G|(∇₁ + ∇₂)ψ⟩ for real ψ, with D^i = −½ Σ_a ∂_a^i ∇_a² + ½ (δ^ij/r + r^i r^j/r³)(∂₁^j + ∂₂^j) (to be derived in SymPy, not taken from this line; its one-electron limit is the form `hydrogen_el.py` uses). Source vectors over a ³Pᵒ basis: ⟨Φ|P⃗ψ⟩ exists (`helium/w2/bethe_log.py`). For ⟨Φ|δj⃗ψ⟩ move one derivative to Φ, ⟨Φ^i|∂_a^i ∇_a² ψ⟩ = −⟨∇_a·Φ⃗|∇_a² ψ⟩: then no integrand is more singular than 1/r² where the electrons meet, which is integrable (the Breit part has (∇₁ + ∇₂)ψ, which has no r derivative, times 1/r). As monomials these integrands still hold r⁻² and r⁻³ (a factor 1/r from each side; r̂ r̂ written with r₁² − r₂² + r²), so the exact rational integrals (`helium/wavefunctions/integrals.py`, powers ≥ −1) do not cover them: use the quadrature, as H5's `second_order.py` does for vectors of this kind over ³S and ³P functions, with the change between two quadrature orders in u. Linear solves at Gauss–Legendre nodes in k as in R3c's `lk_he.py`; rule in the script's docstring first.
2. **Constants for helium:** B_i, C_i from ⟨δ³(r₁) + δ³(r₂)⟩ (section 3); A₂, D₂ from YPP18 Appendix B as first-order expectation values (H3/H5 operators where they exist); each must come back from the free fit (C5).
3. **The no-repulsion test** (section 5, item 5) needs the hydrogen-like 2s response as well. `hydrogen_el.Sturm` assumes sources e^(−Zr); for 2s the source exponent is Z/2 while the resolvent keeps Z, so the two roles of Z in `_series` (ν = Z/κ in s and q) and in the eigenvalue κ(n + l + 1) − Z must be separated. The 1s2s product state also has exchange terms between the two orbitals; derive them in code before comparing.
4. **Then E_L3** (F₃ = ⟨E − V − 1/(5r)⟩ is a quick first check of the conventions; A₃ as in finding 1), **then E_L1**, then 2³P, step 5 with our own E_L(He⁺) = −785.107 134 343, step 6.
5. Cost of step 2 for scale: one set of hydrogen rows (800 nodes in k: 20 panels of order 40, 256 bits) takes 1 to 2 minutes on the runner's 4 cores. Helium at the published accuracy will need the `needs-spark` sub-task of section 5; open it (W3a) when the first helium script exists.

## 10. Run 2 (2026-12-21, GitHub Actions run 50884794779): E_L2 of 2³S begun; its four constants done; no E_L2 yet

**Order kept (rule R0),** each rule in a docstring, pushed before its number, and each number pushed before `compare_el2_constants.py` ran on it:

| Quantity | Rule pushed | Number pushed | Compared |
|---|---|---|---|
| A₂ of 2³S, direct (rule A2, `el2_helium.py`) | f94cff1 | 90ea120 | f15ab21 |
| D₂, B₂, C₂ of 2³S (rule D2, `el2_d2.py`) | 76de8c6 | 417ccb0 | f088b40 |
| D₂ of 2³P (the same rule D2) | 76de8c6 | 686711b | 78ffd21 |
| A₂ of 2³S, second route (rule A2g, `el2_a2_global.py`) | e1a40d4 | 93cb942 | 960826b |
| F₃ of 2³S and 2³P, for E_L3 (rule F3, `el3_f3.py`) | 2f42b7a | f796637 | 9157628 |
| G₃ of 2³S, for E_L3 (rule G3, `el3_g3.py`) | 4f2ac03 | 0a70ddb | b432670 |

**Two disclosures.** (i) I am not blind, and in this run I saw more than I meant to: a search of YPP18's source for "A_2", "D_2" and "E_{L2}" also printed the three lines of Table 1 with A₂, D₂ and E_L2 of both states, before any rule of this section was written. The rules use none of it, and D₂'s inputs were fixed by H3 and H5 before W3 began. (ii) Before rule A2 was pushed I ran one plumbing row outside it (Ω = 4, order 6: 42.6954) to see that the code runs.

**10a. The operator** (`el2_helium.check_operator`, SymPy, a generic function of the six coordinates): i[H⁽⁴⁾, r₁ⁱ + r₂ⁱ] = −i Dⁱ with Dⁱ = ½ Σ_a ∂_aⁱ ∇_a² − ½ (δⁱʲ/r + rⁱrʲ/r³)(∂₁ʲ + ∂₂ʲ); the residual is 0 for each component, and not 0 with the other sign of the second term. So YPP18's second line of `eq:deltaj` is right, and for a real state P_L2(k) = Σᵢ ⟨Dⁱψ|G(k)|(∂₁ + ∂₂)ⁱψ⟩. (Section 9f wrote D with the opposite overall sign and a minus in front; the two are the same P_L2.)

**10b. A₂ of 2³S, two routes.** A₂ = −⟨δj·P⟩ = ½ [⟨p₁⁴ + p₂⁴⟩ + cross + K], cross = ⟨(∇₁² + ∇₂²)ψ|∂₁·∂₂ψ⟩, K = ⟨∂ψ|(δ + r̂r̂)/r|∂ψ⟩ with ∂ = ∂₁ + ∂₂. On an exact eigenstate this is YPP18's printed A₂ (line 781).

Rule A2 (direct; ⟨p₁⁴ + p₂⁴⟩ as ∫(∇₁²ψ)² + (∇₂²ψ)², H5's quadrature; guards: norm and ⟨T⟩ against the exact matrices):

| Ω (N) | order | A₂ | ⟨p₁⁴ + p₂⁴⟩ | cross | K | norm − 1 | ⟨T⟩ − exact |
|---|---|---|---|---|---|---|---|
| 6 (118) | 8 | 42.692 536 822 | 83.670 592 103 | 0.031 239 475 | 1.683 242 067 | −3.6e-9 | 2.0e-8 |
| 6 | 10 | 42.692 536 754 | 83.670 591 960 | 0.031 239 484 | 1.683 242 064 | −5.9e-12 | 3.7e-11 |
| 8 (235) | 8 | 42.692 793 828 | 83.671 109 157 | 0.031 237 115 | 1.683 241 383 | −3.6e-9 | 2.0e-8 |
| 8 | 10 | 42.692 793 759 | 83.671 109 014 | 0.031 237 124 | 1.683 241 381 | −6.0e-12 | 3.7e-11 |
| 10 (411) | 8 | 42.692 779 783 | 83.671 081 087 | 0.031 237 099 | 1.683 241 379 | −3.6e-9 | 2.0e-8 |
| 10 | 10 | **42.692 779 715** | 83.671 080 945 | 0.031 237 108 | 1.683 241 377 | −6.0e-12 | 3.7e-11 |

Value 42.692 779 715, u = 2.8 × 10⁻⁵ (twice the step Ω 8 → 10, −1.40 × 10⁻⁵, plus the step in order, −6.8 × 10⁻⁸). Only ⟨p₁⁴ + p₂⁴⟩ is slow: from Ω = 8 to 10 it moves by −2.8 × 10⁻⁵, cross by −1.6 × 10⁻⁸ and K by −4 × 10⁻⁹.

Rule A2g (second route): ⟨p₁⁴ + p₂⁴⟩ = 4⟨(E − V)²⟩ − 2⟨p₁²p₂²⟩ from our Table 4 values (Q53, Q7, Q11, Q12, Q13, Q8, Q27 of `helium/checks/h5/assemble_h5.json`), cross and K from the Ω = 10, order 10 row above. Value **42.692 780 165, u = 5.0 × 10⁻⁷** (mostly Q11: 16 × 1.9 × 10⁻⁸). It differs from the direct value by +4.5 × 10⁻⁷, inside the sum of the two u (the two routes agree only for the exact state, so this also measures the wave function). Why a second route: A₂ is subtracted from k P_L2(k) over the whole range of k, so in E_L2 its error is multiplied by (4/3π) times the largest k used; with k up to 10⁴ rule A2's u would alone cost 0.12 in E_L2, rule A2g's 0.002.

**10c. D₂, B₂, C₂** (`el2_d2.py`): YPP18's final D₂ (lines 843–849) written in Table 4's operators, per electron and doubled: D₂ = 2{−(Z/4)Q62 − Z[(E/2 − Z²(5 − 3 ln 2)/2)Q1 + (3Z − 1)/6 Q3 − Q4/4] + Z²[E Q11 + Z Q56 + Z Q15 − Q16 − Q21/2 − Q22/2] + (Z/2)Q18}; B₂ = −√2 Z²(2Q1), C₂ = (Z³/2)(2Q1). The reading (the tensor term is −Q62's kernel; the Z³/r₁³ inside X₁ is the regularized ⟨1/r₁³⟩ = Q56) is tested in SymPy: with the exact 1s values the bracket gives run 1's exact D₂ = Z⁶(9 − ln(1024 Z⁴)) at Z = 1, 2, 3. u = Σ|coefficient| u(input); almost all of it is Q56 (16 × 1.0 × 10⁻⁵ for 2³S).

| | 2³S | 2³P |
|---|---|---|
| D₂ | −53.768 700 5 (u 1.7e-4) | −50.260 490 1 (u 4.4e-4) |
| B₂ | −187.717 858 248 | −178.975 049 637 |
| C₂ | 132.736 570 517 | 126.554 471 261 |

**10d. Comparison** (`compare_el2_constants.py`, `compare_el2_constants_output.txt`; section 2 rule; targets by location from `reference_values.yaml`). Intermediate rows of the preregistered E_L, not the confirmatory total. B₂ and C₂ have no row in Table 1.

| Quantity | Ours | u | YPP18 Table 1 | Difference | U | Verdict |
|---|---|---|---|---|---|---|
| A₂ (2³S), rule A2 | 42.692 779 715 | 2.8e-5 | 42.692 780 038 | −3.2e-7 | 2.8e-5 | agree |
| A₂ (2³S), rule A2g | 42.692 780 165 | 5.0e-7 | 42.692 780 038 | +1.3e-7 | 5.0e-7 | agree |
| D₂ (2³S) | −53.768 700 493 | 1.7e-4 | −53.768 709 997(3) | +9.5e-6 | 1.7e-4 | agree |
| D₂ (2³P) | −50.260 490 148 | 4.4e-4 | −50.260 445 50(9) | −4.5e-5 | 4.4e-4 | agree |

So YPP18's printed A₂ and D₂ are right as printed (unlike A₃, P-134), and our reading of them is the published one.

**F₃ of E_L3, ahead of its turn** (`el3_f3.py`, `compare_el3_constants.py`, `compare_el3_constants_output.txt`; section 9f had named it as a quick check of E_L3's conventions). F₃ = ⟨E − V − 1/(5r)⟩ = E + 2Z Q53 − (6/5) Q7 from H3's exact matrix values at Ω = 18, u = twice the step from Ω = 16 (rule F3; I had not seen Table 1's F₃). 2³S: 2.121 589 807 15 (the step is at the rounding of double precision, 9 × 10⁻¹⁶); 2³P: 2.079 835 929 09 (u 1.1 × 10⁻¹²). YPP18 Table 1: 2.121 589 807 and 2.079 835 929; both agree to the last printed digit (differences 1.5 × 10⁻¹⁰ and 9 × 10⁻¹¹, U 5 × 10⁻¹⁰). One-electron limit Z²/2, run 1's value (tested).

**G₃ of E_L3 for 2³S, also ahead of its turn** (`el3_g3.py`; rule G3 is rule A2's recipe; I had not seen Table 1's G₃). G₃ = ⅕⟨p₁ⁱ(2δⁱʲr² − rⁱrʲ)p₂ʲ⟩ = ⅕∫[2r²(∂₁ψ·∂₂ψ) − (r⃗·∂₁ψ)(r⃗·∂₂ψ)], YPP18's printed formula (lines 871–876), not derived here. Rows at order 10: 0.032 569 442 9 (Ω = 6), 0.032 569 624 4 (Ω = 8), 0.032 569 624 5 (Ω = 10); the step from order 8 is +1.9 × 10⁻⁸; guards as in rule A2 (norm within 6 × 10⁻¹², ⟨T⟩ within 5 × 10⁻¹² at order 10). Value **0.032 569 624 5, u = 1.9 × 10⁻⁸**; YPP18 Table 1: 0.032 569 625; difference −4.6 × 10⁻¹⁰, agree. The pointwise integrand is tested against SymPy. So for E_L3 of 2³S, G₃ and F₃ are in hand; A₃ (P-134) and D₃ are not.

**10e. The source vector and two first-look trials** (`el2_helium.source_vectors`, `pseudostates`, `pl2`; `el2_response_trial.py`; trials A and B are diagnostics with no rule: they give no value of E_L2 and are compared with nothing published).

Over pstate.py's ³P functions Φ_N: a_N = ⟨Φ_N,i|Dⁱψ⟩ per component, with one derivative moved to Φ (−½ Σ_a ⟨∇_a·Φ_N|∇_a²ψ⟩ − ½⟨Φ_N,i|Kⁱʲ∂ʲψ⟩), by H5's quadrature; b_N = ⟨Φ_N,i|∂ⁱψ⟩ is exact in R3's `bethe_log.py` and also computed by the quadrature, which gives a direct measure of the quadrature error for every basis function. P_L2(k) = 3 aᵀ[(E − k)S − H]⁻¹b/(xᵀSx). Tests (`tests/test_w3_el2.py`, 11 tests): the commutator; every pointwise integrand against SymPy derivatives in Cartesian coordinates; b and the overlap matrix by quadrature against the exact rational ones; the p³ part of a_N, with its integration by parts, against exact radial integrals for functions without r₁₂; the one-electron limits of D₂, of the second route to A₂ and of F₃; G₃'s integrand against SymPy; the rule for steep functions.

Trials (2³S at Ω = 8; ³P basis: bulk pairs (5/2, 4/5), (4/5, 5/2) to Ω_P = 4, plus steep pairs (κ, 4/5), (κ, 5/2) with a ≤ 1, c ≤ 1; order 8):

| | Trial A: κ = 10, 40, 160 (N = 142) | Trial B: κ to 640, 2560 (N = 190) |
|---|---|---|
| Thomas–Reiche–Kuhn sum (2 if complete) | 1.999 387 | 1.999 387 |
| closure −3Σαβ/s (→ A₂ = 42.692 78) | 42.194 5 | 42.528 4 |
| quadrature b against exact b, bulk pairs | 4e-8, 1.4e-7 | the same |
| the same, κ = 10 to 160 | 4e-8 to 5.5e-6 | the same |
| the same, κ = 640; 2560 | | 1.7e-5; 3.5e-4 |
| k [k P_L2 − A₂ − B₂/√k − C₂ ln k/k] at k = 30, 100, 300, 1000 | −8.7, −30.3, −44.3, −69.7 | −8.7, −30.2, −43.2, −60.6 |

What they show. (1) The pipeline runs end to end and has the right shape: k P_L2 rises towards A₂, and the last row heads for D₂ = −53.8 plus terms of order k^(−1/2) until the basis runs out. (2) These bases are far too small: the last row should level off, and it does not. (3) **H5's quadrature does not resolve steep functions:** its first panel in the middle variable is 10⁻³ r wide, several decay lengths of e^(−κr₁) at κ ≥ 640. Trials C and C2 below repair this. (4) Cost: the vectors took 251 s (A) and 312 s (B) on the runner's 4 cores, almost all in `second_order.basis_fields`, which also builds Laplacians and full gradients that a_N does not use. At N ≈ 1000 and order 10 that is about an hour, over the 30-minute limit unless the basis is split into blocks or the evaluator is made lean.

**Trials C and C2: a rule for steep functions** (`el2_helium.steep_rule`; `el2_response_trial.py --steep-check`; `el2_response_trial_c.txt`, `_c2.txt`; diagnostics on b_N only, the quantity with an exact value). `steep_rule` is H5's symmetric rule with extra break points of the middle variable at given radii; with none it is H5's rule point for point (tested). The radii are 2ʲ/(2κ_max), up to a multiple of the decay length of the least steep exponent. Largest error of b per exponent pair, relative to the largest b of the pair, at order 8, 2³S at Ω = 8:

| pairs (κ, 4/5) and (κ, 5/2) | H5's rule | C: radii to 16/κ_min, κ = 160 to 2560 | C2: radii to 64/κ_min, κ = 10 to 2560 |
|---|---|---|---|
| κ = 10 | 1.9e-6, 4.2e-8 | | 3.7e-12, 1.6e-11 |
| κ = 40 | 2.1e-6, 4.6e-6 | | 4.6e-12, 6.4e-12 |
| κ = 160 | 1.9e-6, 5.5e-6 | 2.3e-7, 1.3e-6 | 8.9e-13, 3.9e-12 |
| κ = 640 | 1.7e-5, 1.1e-6 | 2.1e-12, 3.2e-12 | 2.1e-12, 3.2e-12 |
| κ = 2560 | 3.5e-4, 2.2e-4 | 1.2e-12, 3.5e-12 | 1.2e-12, 3.5e-12 |

Trial C left 10⁻⁶ at κ = 160. My reading: its radii stopped at 16 decay lengths of that exponent, and about 10⁻⁵ of such an integral lies beyond, in one coarse panel. C2 is the test of that reading: it takes the radii to 64 decay lengths (16 radii, 17% more points), and b is then right to 2 × 10⁻¹¹ for every steep function. Between H5's rule and trial C's, a_N moved by up to 1.5 × 10⁻³ at κ = 2560 and 5.5 × 10⁻⁵ at κ = 640, so trial B had a_N wrong at that level for its steepest functions (at κ = 160, trial A's steepest, it moved by 2 × 10⁻⁶). a_N itself has no exact value, and its integrand is more singular than b's where the electrons meet; the production rule must also vary the order.

**10f. Mistakes and repairs in run 2.** (i) The disclosure above: the search that printed Table 1's rows. (ii) My first launch of rule A2's rows lost one process (Ω = 10 at order 10, started in a detached subshell that ended with its parent); it was started again unchanged. (iii) My first tolerance in the test of b against the exact b (10⁻⁷ at order 6) failed at 7 × 10⁻⁶; order 6 is that coarse (its norm is off by 1.3 × 10⁻⁶, order 8 by 3.6 × 10⁻⁹), so the test now allows 2 × 10⁻⁵ and says why. (iv) The new test file takes about a minute and a half and carries the slow mark. (v) Trial C2's first printout showed a column headed "H5's rule" that was a copy of the steep rule's (H5's rule was not run in that mode); I corrected the print code and ran the trial again before committing its output.

**10g. What the next run does (nothing below has been computed).**

1. **The production script for P_L2(k) of 2³S, rule first.** (a) The quadrature: `steep_rule` with radii to 64 decay lengths of the least steep exponent (trial C2), with an acceptance test stated in the rule (every function's b against the exact b, within a tolerance) and a_N checked by changing the order. (b) A lean evaluator for a_N (values and the two divergences of Φ only), or blocks of the basis, so that one computation stays under 30 minutes; otherwise open W3a (`needs-spark`) with the exact commands. (c) The ³P basis: R3's family (`bethe_log_23S.py`: common ladder of ratio 2, several powers per rung, bulk sets) or R3c's dense ladders (`lk_he.py`), grown until the closure reaches A₂ and the tail row of the trials levels off. (d) The integral: ∫₀^K analytically from the pseudostates, −(3/s)Σαβ[K − ω ln(1 + K/ω)], and the tail from a fit of w(k) with YPP18's forms (lines 526–530), started from run 1's hydrogen-like tail (section 9d, item 4). (e) Decide in the rule which constants are subtracted: the state's own (the variational ψ has its own ⟨δ⟩, and the trials used it for B₂, C₂) or the converged ones of 10b and 10c; R3c's `lk_he.py` used the state's own D.
2. **Built-in checks of that script:** closure against A₂; the free fit must give back A₂, B₂, C₂, D₂ of this section (check C5); the sum rules; independence of K; and the no-repulsion test of section 9f, item 3, which is still open.
3. **2³P:** A₂ needs `psi_fields` for three components (`cartesian_derivatives` has them); D₂ is done. The intermediate states of a 2³P reference are ³S, ³Pᵉ and ³D (`pe_states.py`, `de_states.py`).
4. Then E_L3 (F₃ and, for 2³S, G₃ are done; A₃ in both readings, P-134, and D₃ are not), then E_L1, steps 5 and 6.

## 11. Run 3 (2026-12-21, GitHub Actions run 50895671681): P_L2(k) of 2³S at production speed; a first value of E_L2 under rule E2a

**Order kept (rule R0).**

| Step | Commit | Time (UTC) |
|---|---|---|
| Lean evaluator and driver; no rule, no value | 5d71f13 | 21:06 |
| Rule E2a, in the docstring of `el2_rule.py` | df10e0a | pushed 21:17:44 |
| The rule's two new rows (S10/P7, S10/P6) started | | 21:18:03 |
| The value, `el2_23S.json` | e2f8e9b | pushed 21:29:27 |
| `compare_el2.py`, run once | 7e49901 | 21:29:30 |

**What I knew.** In this run I did not open the published E_L2 until the value was pushed (I looked up the target's `location` strings with a script that prints no value). Run 2's lead had seen Table 1's line (section 10), so the task is not blind. Of trial D below, the rows S8/P4, S8/P5, S8/P6 and S8/P5 with a ≤ 2 were seen before the rule was written, and the rule's docstring lists what they gave; the other three were being computed and were first looked at after the rule was pushed.

**11a. The lean evaluator** (`el2_lean.py`). a_N and b_N need the values of Φ_N and its two divergences, nothing else. For Φ = r⃗₁φ − r⃗₂φ̃ (φ̃: φ with the electrons swapped): div₁Φ = φ[3 + a − αr₁ + c s₁/r] − φ̃[(b/r₁ − β)t/r₁ + c s₂/r] and div₂Φ = φ[(b/r₂ − β)t/r₂ − c s₁/r] − φ̃[3 + a − αr₂ − c s₂/r], with s₁ = r⃗₁·r̂, s₂ = r⃗₂·r̂, t = r⃗₁·r⃗₂ (SymPy, residual 0). Every sum over the points becomes a matrix product. It equals run 2's tested `source_vectors` to 1 × 10⁻¹⁵ and takes 77 s for 310 functions at order 8 (2.46 million points, 4 cores); run 2's took 1.3 s per function.

**11b. The driver** (`el2_pl2.py`), one row per basis.

- *Family:* R3c's design for the dipole response (`lk_he.py`, 'T1d'), rebuilt from `pstate.py`'s functions: the pairs (5/2, 4/5) and (4/5, 5/2) to Ω_P; for each κ of the ladder 10, 20, …, 5120 the pairs (κ, 4/5) and (κ, 5/2) with a ≤ 1, c ≤ 1, a + b + c ≤ Ω_P − 1. Row names: S⟨Ω_S⟩/P⟨Ω_P⟩.
- *Why not R3's ladder with five powers per rung:* a_N is known only to double precision. In a basis whose overlap matrix is nearly singular, a vector with rounding noise loses its digits in the response. Check 2 measures this on the vector that has an exact value.
- *Linear algebra:* exact rational S and H (`parallel_build`), exact b; Cholesky of S in 512-bit arb by recursive blocks (`chol_inverse`; python-flint has none), then L⁻¹HL⁻ᵀ and the two vectors in doubles and `numpy.linalg.eigh`. The response and ∫₀^K k P_N dk are closed sums over the pseudostates.
- *Three built-in checks, every row:* (1) b by the same quadrature against the exact b: at most 2.7 × 10⁻¹¹; (2) the dipole response J(k) with the quadrature b in place of the exact b, on the whole k grid: at most 8 × 10⁻¹² (1 × 10⁻¹⁰ for the half-step ladder, whose basis is worse conditioned); (3) the double-precision spectrum against 512-bit solves of J at k = 0.1, 100, 10⁴: at most 2.2 × 10⁻⁹ (largest at k = 0.1).

**11c. Trial D** (Ω_S = 8, order 8; `el2_pl2_rows/`, `el2_pl2_trial_d.txt`, `el2_pl2_survey.txt`; convergence data, compared with nothing published). E0(K) is defined in 11d.

| Row | N_P | Thomas–Reiche–Kuhn | closure (→ 42.692 79) | E0(100) | E0(500) | E0(2000) |
|---|---|---|---|---|---|---|
| S8/P4 | 310 | 1.999 421 | 42.673 76 | 333.4041 | 334.5710 | 334.9728 |
| S8/P5 | 432 | 1.999 967 | 42.680 29 | 333.4113 | 334.6168 | 335.1808 |
| S8/P6 | 568 | 1.999 998 | 42.682 99 | 333.4120 | 334.6204 | 335.1967 |
| S8/P7 | 720 | 1.999 999 9 | 42.684 10 | 333.4121 | 334.6210 | 335.2000 |
| S8/P5, a ≤ 2 | 532 | 1.999 972 | 42.686 88 | 333.4118 | 334.6200 | 335.1965 |
| S8/P5, half-step ladder | 720 | 1.999 974 | 42.687 56 | 333.4119 | 334.6203 | 335.1979 |
| S8/P5, order 10 | 432 | as S8/P5 | as S8/P5 | 333.4113 | 334.6168 | 335.1808 |

What it shows. (1) The spectator direction Ω_P converges fast below K = 1000: the steps of E0(500) are +0.046, +0.0036, +0.0006. (2) More powers on the steep electron and a denser ladder repair the same thing that Ω_P = 6 repairs: S8/P5 is short by about 0.004 at K = 500, and each of the three extensions brings it to 334.620. (3) The basis follows the tail to about k = 2000 (S8/P7 moves by +0.003 there, by +0.010 at 5000); the closure deficit (0.009) only matters far above that. (4) The quadrature order does not matter (3 × 10⁻⁷ in the extrapolated value). (5) Cost: S10/P7 (N = 720) took 232 s for the exact matrices, 255 s for a_N and 83 s for the spectrum, on two of the four cores.

**11d. The hydrogen-like tail** (`el2_tail.py`). With ρ = B₂(He)/B₂(He⁺ 1s) = 1.037 004 46 (the ratio of the electron densities at the nucleus), the difference k P_L2(He) − ρ k P_L2(He⁺) has no 1/√k and no ln k/k term. So for any K

E_L2 = (4/3π) [F_N(K) + ρ T_H(K) + T_d(K)],  E0(K) = (4/3π) [F_N(K) + ρ T_H(K)],

where F_N(K) is the row's partial integral minus the bracket of section 2, T_H(K) = ∫_K^∞ w_H dk is exact from run 1's He⁺ code (T_H = 36.2008, 9.6279, 2.6687 at K = 100, 1000, 10⁴; orders 32 and 40 agree to 10⁻¹⁰), and T_d is the integral of dw = w − ρ w_H. **dw is not small:** on row S10/P7, k^(3/2) dw rises from 23 at k = 100 to 32 at k = 2000 to 3000, against ρ times hydrogen's limit 116.7 (hydrogen's own k^(3/2) w_H is still 164 at k = 2000). The fit of 11e gives p = 31.7, that is a k^(−3/2) coefficient of dw of 3πp/8 = 37: helium's coefficient is about 1.3 times the density-scaled hydrogen-like one. So the k^(−3/2) term of w is not a multiple of ⟨δ⟩ alone (section 5, item 3 had hoped so; that hope is now tested and false). My reading, not derived: the energy left to the electron at the nucleus enters at this order, as it would through 1/√(k − ε).

**11e. Rule E2a and its outcome** (`el2_rule.py`, `el2_23S.json`). E0(K) is extrapolated with form L, E − p x − x²(q + s ln K), x = K^(−1/2), on K = 200 … 2000; the value is that of the new row S10/P7.

| Term of u | What | Size |
|---|---|---|
| (a) Ω_P | 2 × (S10/P7 − S10/P6) = 2 × 0.0156 | 0.031 |
| (b) Ω_S | 2 × (S10/P6 − S8/P6) = 2 × (−0.0197) | 0.039 |
| (c) quadrature order | S8/P5 at order 10 against 8 | 3 × 10⁻⁷ |
| (d) powers a | 2 × (S8/P5 a ≤ 2 − S8/P5) = 2 × 0.0741 | 0.148 |
| (e) ladder density | 2 × (S8/P5 half − S8/P5) = 2 × 0.0803 | 0.161 |
| (f) tail forms and grids | spread of 335.8494, 335.8420, 335.8521, 335.8402 | 0.012 |
| (g) constants | A₂, B₂, C₂, D₂ moved by their u | 0.003 |

**E_L2(2³S) = 335.849, u = 0.39 (α⁷m; estimate; first milestone).** Fit: p = 31.74, q = −12.1, s = −13.4; residuals below 8 × 10⁻⁵; all guards pass. Terms (d) and (e) are measured at S8/P5, which is not converged above K = 500; they mostly measure what that basis lacks (item 2 of 11c) and overstate the effect at Ω_P = 7. The rule said so before it was pushed and is not changed. Without them the sum is 0.085. The rule's docstring lists what u does not cover: c ≤ 1, the ends of the ladder, the spectator exponents, functions with the vector on the electron that is not steep, the tail beyond the two forms, and the no-repulsion test, which this value has not passed.

**Check C5 for helium** (a free fit of d(k) = k P_N − ρ k P_H on k = 100 … 2000, row S10/P7). All four constants free: fit minus exact A₂ −3 × 10⁻⁵, B₂ +0.006, C₂ −0.17, D₂ +1.3, each inside its tolerance; on this window the joint fit is a weak test. One constant free, the other three exact: **A₂ +4.8 × 10⁻⁷, B₂ +4.4 × 10⁻⁵, C₂ +4.9 × 10⁻⁴, D₂ +5.1 × 10⁻³.** So our own response gives back run 2's four constants, D₂ to one part in 10⁴. That is the first test of D₂ that does not go through YPP18's formula.

**11f. Comparison** (`compare_el2.py`, `compare_el2_output.txt`; section 2 rule; an intermediate row of the preregistered E_L, not the confirmatory total).

| Quantity | Ours | u | Reference | Difference | U | Verdict |
|---|---|---|---|---|---|---|
| E_L2 (2³S) | 335.849 | 0.39 | 335.8675(36), YPP18 Table 1 and PYP21 Table 1 | −0.018 | 0.40 | agree |

By-product, not a printed number: E_L2(He 2³S) − E_L2(He⁺ 1s) = 335.849 − 313.610 = 22.239 (u 0.39).

**11g. Two exploratory rows after the comparison** (not part of rule E2a; they change neither the value nor its u; they are here because the rule lists these directions as not varied). At S8/P5: powers of r₁₂ on the rungs to c ≤ 2 (N = 532) move the extrapolated value by +0.011; **removing the top rung of the ladder (κ = 5120) moves it by −0.043** (E0(2000) by −0.008). So the top of the ladder is not converged at the level of the terms (a), (b) and (f). It is the first direction for the next rule to vary (10 240 and beyond; the quadrature radii follow κ_max automatically).

**11h. Mistakes and repairs in run 3.** (i) The rule's first draft took term (b) from a row S10/P5. I stopped that row before it finished, to free the cores for the rule's rows, and changed (b) to S10/P6 − S8/P6 before the rule was pushed; the pushed text is the only version. (ii) The command that stopped that row (`pkill -f` with a pattern) also matched its own shell and ended it before it could start the rule's rows; they were started by the next command, at 21:18:03. No row was affected. (iii) Terms (d) and (e) of the rule are measured at a base that is not converged, so u is about four times larger than the other terms justify; said in the rule before the push. (iv) Two docstrings of this run stated things that became wrong and are corrected with a note of what they said (`el2_pl2.py`: "no rule exists yet"; `el2_tail.py`: "about a quarter", now 0.3). (v) `el2_rule.py` got a table option (`--survey`) after the rule was pushed; the rule's text and functions were not touched. (vi) The new test file takes one to four minutes depending on load; it is marked slow. (vii) `el2_lean.py` set the environment variable OMP_NUM_THREADS when it used several processes, a side effect on whatever runs after it. The line was removed after the rows were computed; it enters no sum, and the test file passed again without it. (viii) The commit message of 5d71f13 says "about 30 times faster". Measured on the runner: about 20 times per basis function (0.06 s against 1.3 s), and 6 times for a whole vector of 310 functions, because the fields of ψ are a fixed cost.

**11i. What the next run does (nothing below has been computed).**

1. **Rule E2b for E_L2 of 2³S, second milestone (u ≤ 0.035).** Measure every direction at a converged base (S10/P6 or S10/P7), each row after the rule is pushed: the top of the ladder (10 240, 20 480; first), a ≤ 2, the half-step ladder, c ≤ 2, a spectator exponent 4 (the 2³S basis has a pair (4, 4)), functions with the vector on the electron that is not steep (R3c's 'x' channel), Ω_S = 12, Ω_P = 8. The rule must say that it was written knowing this run's comparison (ours − published = −0.018). Costs here: N = 720 takes about 10 minutes on two cores; N near 1000 should still fit 30 minutes on four.
2. **The tail.** Term (f) is small only because the fit window reaches K = 2000. Either follow the tail further (the ladder top and Ω_P = 8), or derive the k^(−3/2) coefficient of helium's w (section 11d) in SymPy and fix p.
3. **The no-repulsion test** (section 9f, item 3) is still open and is a condition for W3's final E_L2.
4. **β_L2** in YPP22b's convention from this value (section 2), reported beside YPP22b Table 1; not counted twice.
5. Then 2³P (A₂ of 2³P needs the three-component form; intermediate states ³S, ³Pᵉ, ³D), E_L3 (A₃ in both readings, P-134; D₃), E_L1, steps 5 and 6. `el2_lean.py` and `el2_pl2.py` carry over to E_L3's sources with new point vectors.
