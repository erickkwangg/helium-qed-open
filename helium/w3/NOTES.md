# W3: the relativistic Bethe logarithm E_L for 2³S and 2³P (lead's notes)

Task W3 in `helium/TASKS.md`. Preregistered, confirmatory for the total E_L (PREREGISTRATION.md section 0). Lead: Claude Fable 5.2 at max effort (D-005). Not blind: the lead knows the published values, so every value follows a rule pushed before its rows, and every number is pushed before a script compares it.

All numbers in this file are **estimates** unless a line says "exact".

## 0. Status

- Run 1 (2026-12-21, GitHub Actions): this plan (step 1 of the task), pushed before any row of W3 was computed. Then the start of step 2, the one-electron limit (section 9 says how far it got).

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
