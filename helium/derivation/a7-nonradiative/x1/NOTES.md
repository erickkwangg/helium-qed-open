# X1 — Independent derivation of E_exch's three-body contact term (notes)

**Status:** done (2026-12-13, runs 1 to 3). In the reference conventions the derivation reproduces PYP20's (88/45) Z δ³(r₁)/r (−193/165 + ln(2λ) + ln α + γ + ln r) exactly (section 5d); in a second scheme, d = 3 with a sharp photon-momentum cutoff instead of dimensional regularization, it gives the same operator, constant and ln(2λ) included (section 5e). **Exploratory:** run before the preregistration was posted, under deviation D-001 (DEVIATIONS.md).

## 1. The target

PYP20 = Patkóš, Yerokhin & Pachucki, *Nonradiative α⁷m QED effects in Lamb shift of helium triplet states*, arXiv:2004.12728**v2** (LaTeX source `heliuma7v13.tex`; arXiv e-print tarball SHA-256 `e5d6fb59bac8f92b9a4f36ae3f3de03010c6a75bf22a22ee84d446e92cbe4c53`, the file A2 read). Line numbers below are lines of that `.tex` file.

The final operator `eq:H7exch` (lines 1911–1944) contains the three-body term

(88/45) Z δ³(r₁)/r (−193/165 + ln(2λ) + ln α + γ + ln r) + (1↔2),

in units of α⁷m, with r in atomic units (the overall α⁷ is pulled out after rescaling p → αp, line 1794); the term itself sits at lines 1937–1939. A2 (claim P-002) showed it is exactly PYP21's Z Q₃ and Z Q₅₂ terms, which carry almost all of E_exch.

## 2. Where the term comes from (structure of PYP20)

E_exch = E_L^Λ + E_M + E_H (`eq:2`, line 179): photon momenta of order mα², mα and m.

In momentum space (line 1726 onward, before the coordinate-space transform) the nucleus enters only through three structures, each plus (1↔2), in units of α³/m³:

| Name | Operator | Kernel (V_N(s) = −4πZα/s², s = nuclear transfer) |
|---|---|---|
| b1 | [p₂ⁱ, [−Z/r₂, p₂ʲ]] δⁱʲ / q² | −(s·s)/q² · V_N(s)/α |
| b2 | [p₂ⁱ, [−Z/r₂, p₂ʲ]] (qⁱqʲ/q²) / q² | −(s·q)²/q⁴ · V_N(s)/α |
| b3 | [p₂ʲ, −Z/r₂] qʲ / q² | (s·q)/q² · V_N(s)/α |

q = p₁′ − p₁ is the momentum given to electron 1; a momentum-space 1/q² is 1/(4πr) in coordinate space (PYP20's Breit term, lines 214–236 against lines 325–330).

In d = 3, [p₂ⁱ,[−Z/r₂,p₂ʲ]] = ∂ⁱ∂ʲ(−Z/r₂), whose trace is 4πZδ³(r₂). So the coefficient of Z δ³(r₂)/r is **c_contact = c(b1) + c(b2)/3** (after the 1/ε poles cancel), b3 gives no δ function, and ln q/q² → −(ln r + γ)/(4πr). With the rescaling ln q → ln q + ln α (line 1794), c_contact = −1544/675 − (88/45)(ln[α⁻²] − ln(2λ) + ln q) becomes the target above (−1544/675 ÷ 88/45 = −193/165). This step is now coded (`assemble.py`, section 5d), starting from the derived parts rather than PYP20's printed total.

Which parts of PYP20 feed b1 and b2 (read from the text; the printed values are used only as checkpoints, never as inputs):

| Part | PYP20 lines | What it is |
|---|---|---|
| H_L2 | 351–383 | low energy: correction to the current, δj = i[H⁽⁴⁾, r], transverse Breit part |
| H_L3 | 385–423; App. E, 2544–2722 | low energy: retardation (quadrupole) |
| H_1 (three-body part) | 627–681; App. F from 2724 | middle energy: triple retardation of the nonrelativistic transverse photon |
| H_4 (three-body part E_4,3) | 820–1021 | middle energy: retardation in the single seagull |
| E_H | 1560–1696 | none ("there is no three-photon high-energy part", line 1696) |
| Schrödinger-equation rewrite | 1699–1713 | turns ⟨[(P₁−P₂)·q]² f(q)⟩ into −⟨[V,p₁][p₁,f]⟩: one commutator, so it feeds b3 only |

Arithmetic on the printed coefficients (a consistency map, not a result): b1: H_L −316/225 − (16/15)L, H_M^3ph −8/15 + 16/(15ε) − (32/15) ln q; b2: H_L 64/225 + (4/15)L, H_M^3ph −4/3 − 4/(15ε) + (8/15) ln q; with L = ln Λ_ε = 1/ε + 2 ln[α⁻²] − 2 ln(2λ) the poles cancel and the totals are PYP20's −436/225 and −236/225 (lines 1730–1733). **So the target constant −193/165 is fixed by four pieces: H_L2, H_L3, H_1 and H_4.**

## 3. Reference conventions (Pass 1) and how they were fixed

- d = 3 − 2ε, Coulomb gauge, units m = 1 (PYP20 lines 189–193).
- Low-energy cutoff Λ = mα²λ (line 286; the v2 erratum normalization).
- Every one-loop integral is divided by (4π)^ε Γ(1+ε). PYP20 does not state this; it is inferred, and step 1 confirms it: with it, ∫_{k>Λ} d^dk/((2π)^d 2k³) = (ln Λ_ε + 2)/(8π²) + O(ε), exactly PYP20's "α(2 + ln Λ_ε)" (line 2603), and ln Λ becomes ln(2λ). The factor cancels in the total because every part has one photon loop; a single part's constants depend on it.
- d-dimensional angular averages (PYP20 Eqs. C1, C2): the general formula (sum over pairings divided by d(d+2)…) is coded in `kernels.angular_average`.

## 4. Method

1. **Starting points** (standard NRQED, identical to PYP20): the dipole photon-exchange energy E_L0 (lines 264–270), the Breit Hamiltonian H⁽⁴⁾ (lines 214–236), the large-k expansion of the resolvent (line 397).
2. **Eigenstate identities** (for H|φ⟩ = E|φ⟩): ⟨A(H−E)B⟩ + ⟨B(H−E)A⟩ = ⟨[A,[H,B]]⟩ and ⟨A(H−E)³B⟩ + ⟨B(H−E)³A⟩ = ⟨[[A,H],[H,[H,B]]]⟩. Proof: (H−E)B|φ⟩ = [H,B]|φ⟩, (H−E)[H,B]|φ⟩ = [H,[H,B]]|φ⟩, ⟨φ|A(H−E) = ⟨φ|[A,H], and ⟨φ|[H,[H,B]][A,H]|φ⟩ = −⟨B(H−E)³A⟩. Tested on random matrices (`tests/test_x1_low_energy.py`). The outer commutator keeps only connected terms: a term whose electron-1 and electron-2 parts are not linked by the e–e interaction is a commutator of operators on different electrons and vanishes identically. No other use of the Schrödinger equation is made for b1 and b2.
3. **Kernel algebra** (`kernels.py`): every operator word is evaluated on plane waves |p₁, p₂⟩ with symbolic vectors; scalar products are symbols, so the algebra holds in any d. The photon direction n enters through the polarization sum δ⊥ⁱʲ(n) and the d-dimensional angular average.
4. **Real wave functions:** with incoming momenta p_a = P_a − Δ_a/2 (Δ_a = transfer to electron a), a term linear in P₁, P₂ times a function of the transfers has zero expectation value for a real φ (substitute p → −p − Δ). The code drops such terms and asserts that no quadratic ones remain.
5. **Low-energy retardation:** in momentum space, expanding e^{±ik·r} to k² means expanding the kernel at fixed total transfers (Q to electron 1, s − Q to electron 2), including the Coulomb factor 1/|Q ∓ k|², and keeping the K² term (PYP20's δ_{k²}, line 2559).

## 5. Step 1 (done): the three-body terms of the low-energy part

`low_energy.py` → `low_energy_output.txt` (about 2 minutes). Coefficients in units of α³/m³, L = ln Λ_ε:

| Part | Coefficient before the k integral (exact in d) | After the k integral, O(ε⁰) | PYP20 printed |
|---|---|---|---|
| E_L2, b1 | −(d−1)/d | −20/9 − (4/3)L | same (lines 374–376) |
| E_L2, b2 | +(d−1)/d | +20/9 + (4/3)L | same |
| E_L2, b3 | 0 | 0 | same |
| E_L3, b1 | 2/(d(d+2)) | 184/225 + (4/15)L | same (lines 410–416) |
| E_L3, b2 | −(d²−d+2)/(d(d+2)) | −436/225 − (16/15)L | same |
| E_L3, b3 | −(d−1)(3d−2)/(2d(d+2)) | −254/225 − (14/15)L | same |
| Sum, contact b1 + b2/3 | | −884/675 − (44/45)L | follows from H_L (lines 431–436) |

All six coefficients agree exactly, and the E_L3 kernel has no structure outside b1, b2, b3. The low-energy part alone fixes the target's ln(2λ) coefficient: −2 × (−44/45) = 88/45 (as in `eq:H7exch`). The constant −193/165 needs steps 2 and 3.

Limits: E_L2 used PYP20's form of the current correction δj (line 354), which I re-derived only for its transverse Breit part (i[H″⁽⁴⁾, r₁]; the kinetic and spin parts give no three-body term); spin-dependent three-body terms were not considered (PYP20 drops terms "contributing to the fine structure only", line 492).

## 5b. Step 2 (done): the three-body terms of the middle-energy triple retardation H_1

`middle_e1.py` → `middle_e1_output.txt` (about 2 minutes). E_1^nn = e²∫d^dk/((2π)^d 2k⁵) δ⊥ⁱʲ ⟨[[A,H],[H,[H,B]]]⟩ with A = p₁ⁱe^{ik·r₁}, B = p₂ʲe^{−ik·r₂}, the exponentials kept whole and k over all of ℝ^d (PYP20 lines 629–650 and App. F). Method: the same kernels; polarization sum; terms linear in P dropped; tensor reduction in k·s (rank ≤ 2); k·Q = (k² + Q² − |k−Q|²)/2; the massless one-loop formula ∫d^dk/(2π)^d k^{−a}|k−Q|^{−b} = Q^{d−a−b} Γ((a+b−d)/2)Γ((d−a)/2)Γ((d−b)/2)/[(4π)^{d/2}Γ(a/2)Γ(b/2)Γ(d−(a+b)/2)] (standard; checked against 1/(8Q) for a = b = 2 and against quadrature in `tests/test_x1_middle_e1.py`; it is PYP20's Eq. C4); each loop divided by (4π)^ε Γ(1+ε).

| Structure | Derived (units α³/m³) | PYP20 lines 675–678 |
|---|---|---|
| b1 | −4/5 − 4/(15ε) + (8/15) ln 2 + (8/15) ln q | same |
| b2 | 16/15 + 16/(15ε) − (32/15) ln 2 − (32/15) ln q | same |
| b3 | −2/15 + 14/(15ε) − (28/15) ln 2 − (28/15) ln q | same |
| contact b1 + b2/3 | −4/9 + 4/(45ε) − (8/45)(ln q + ln 2) | follows |

**Region check:** the k² term of the middle-energy integrand at small k, angular-averaged, equals the low-energy kernel of step 1 for every structure (test), so the infrared pole of H_1 cancels the ultraviolet pole of H_L3 structure by structure.

**Symmetrization (a lesson, now built in).** The identity ⟨A(H−E)³B⟩ + ⟨B(H−E)³A⟩ = ⟨DC⟩ holds for expectation values only. The operator DC with A on electron 1 is not mirror symmetric: before the k integral its k² kernel gives b3 = −2(d−1)²/(d(d+2)) with the photon taken from electron 2 and −(d−1)/(d+2) with it taken from electron 1 (b1 and b2 agree). The coefficient of the form "X(nucleus at electron 2) + (1↔2)" must come from the mirror-symmetrized operator (DC₁ + DC₂)/2, as PYP20's "+(1↔2)" does; for any state with |φ|² symmetric under 1↔2 both give the same expectation value. A first run that used DC₁ alone got a b3 that differed from PYP20 by (2/15)(1/ε − 2 ln q − 2 ln 2 − 3); that was this extraction error, not a disagreement.

**Partial sum of the contact combination (steps 1–2):** H_L + H_1 = −884/675 − (44/45)L − 4/9 + 4/(45ε) − (8/45)(ln q + ln 2). Its 1/ε pole is −44/45 + 4/45 = −8/9, so the remaining piece, H_4, must supply a contact pole of exactly +8/9: a built-in check for step 3 that uses none of PYP20's H_4 numbers.

## 5c. Step 3 (done, run 2): the three-body terms of the single-seagull retardation H_4

`middle_e4.py` → `middle_e4_output.txt` (about 3.5 minutes; most of it is SymPy's exact b3 integral).

**Starting point, derived here rather than copied.** The diagram has the seagull (e²/2m)A² on one electron and two vertices −(e/m)p·A on the other (PYP20 Table I, row E_4). From the photon field A = ∫d^dk/√((2π)^d 2k) ε(a e^{ik·r} + h.c.): the seagull gives (e²/2m)·2 (two ways to contract A² with two distinct photons), the p·A vertices (e/m)², so the prefactor is e⁴/m³; each photon line carries ∫d^dk/((2π)^d 2k); the polarization sums give δ⊥ⁿⁱ(k₁)δ⊥ⁱᵐ(k₂) (the seagull contracts the two polarizations). Third-order perturbation theory has exactly three time orderings (seagull last, in the middle, first): ⟨S G(k₁+k₂) a G(k₂) b⟩, ⟨a G(k₁) S G(k₂) b⟩, ⟨a G(k₁) b G(k₁+k₂) S⟩, with G(x) = 1/(E − H − x), x a sum of photon magnitudes, a, b the p·A vertices of photons k₁, k₂, and S = e^{iq·r} the seagull (k → −k used where needed; the integrand is even). These are the three terms PYP20 writes at lines 823–836, including the prefactor e⁴/m. Order α⁷m is the first order of G(x) = −1/x + (H − E)/x² − …: six terms ⟨X (H − E) Y⟩. The code works in the mirror configuration (seagull on electron 1, p·A vertices and the nucleus on electron 2), which gives the structures b1, b2, b3 directly.

**Method.** Each ⟨X(H − E)Y⟩ is evaluated as ⟨X [H, Y]⟩ and, as a check, as ⟨[X, H] Y⟩ (both exact for an eigenstate); only words with one nuclear potential of electron 2 are kept (S commutes with V_N(r₂) and with all electron-2 operators, so these are all the three-body terms; the spin parts of the vertices commute with V and drop out, so the three-body part is spin-independent). The kernel engine gained a basis vector k₁ (k₂ = q − k₁) and a two-photon polarization sum (`kernels.polarization_sum_two`, tested against a 3-d matrix product). Then P-linear terms are dropped (real wave functions), k₁·k₁ = K₁², q·k₁ = (q² + K₁² − K₂²)/2, and k₁·s is tensor-reduced in d dimensions; each structure becomes a scalar integrand, a rational function of K₁ = |k₁|, K₂ = |q − k₁|. The change of variables k₁ → q − k₁ swaps K₁ and K₂ and leaves every integral unchanged, so integrands are compared after symmetrizing in K₁ ↔ K₂.

**Findings (all exact):**
- Of the six terms, ⟨ab(H−E)S⟩ and ⟨S(H−E)ab⟩ have no three-body part; the other four have one common integrand I, so the sum is −C_s/(4K₁K₂)·I with C_s = 1/(K₁²K₂) + 1/(K₁K₂²) + (1/K₁² + 1/K₂²)/(K₁ + K₂), the symmetric weight of PYP20's eq. (E4).
- ⟨X[H,Y]⟩ and ⟨[X,H]Y⟩ give identical integrands for every structure (so this part of the representation question, section 6, does not arise here).
- The derived integrand equals PYP20's intermediate form (E4) (lines 858–873; its second term has no nuclear potential) for every structure, and equals PYP20's reduced E_4,3 (lines 954–961) for the s·s and (s·q)² structures. So b1 and b2 are the integrals computed exactly in run 1 (`seagull_integrals.py`): **b1 = 4/15 + 4/(3ε) − (8/15) ln 2 − (8/3) ln q, b2 = −12/5 − 4/(3ε) + (32/15) ln 2 + (8/3) ln q**, PYP20's printed H_4,3 (lines 966–970). Contact combination −8/15 + 8/(9ε) + (8/45) ln 2 − (16/9) ln q: the pole is **+8/9, the value steps 1–2 required** (section 5b), a check that uses no PYP20 number.
- **b3 (not the target).** The derived integrand, and PYP20's own (E4), also contain an s·q (b3) term: the term i k₁ᵐ ∂ⁿV that the exact identity [[pⁿe^{ik₁·r}, V], pᵐe^{ik₂·r}] = (∂ᵐ∂ⁿV + i k₁ᵐ∂ⁿV) e^{i(k₁+k₂)·r} produces (section 6, step 3 (iii) of run 1). Its scalar integrand F (printed in the output) behaves as K₁⁻² at K₁ → 0, the same at K₂ → 0, and as K₁⁻⁵ at large K₁, so it is finite in d = 3 and has no pole and no ln q. Exactly (elliptic coordinates, SymPy; mpmath quadrature in two coordinate systems agrees to about 1e-33 in a scratch run and 1e-13 in the test): ∫d³k₁/(2π)³ F = (ln 8 − 4)/(30π²), so **b3(H_4) = −32/15 + (8/5) ln 2 ≈ −1.0243**. PYP20's E_4,3 writes the operator as [p₁ᵐ,[V,p₁ⁿ]] e^{i(k₁+k₂)·r} (the exponential outside the commutator), and its H_4,3 and H_4 show no b3 term; the b3 total at lines 1726–1729 is consistent with H_4 contributing none (section 5d). Observation, not evidence: adding this term would remove the only bare ln 2 from the b3 total (the b1 and b2 totals have none). Whether the term is compensated somewhere the text does not show, for instance a rewriting of the two-body terms, or hidden in an operator-ordering convention (if the outer pᵐ of [p₁ᵐ,[V,p₁ⁿ]] were meant to act on e^{i(k₁+k₂)·r} too, the momentum-space kernel and the coordinate-space transform at lines 1800–1944 would have to show it), is not settled: that needs the two-body bookkeeping of E_4 (E_4,2) in the same representation, a blind checker, and an expert. It cannot change b1 or b2, so it does not touch the target. **Size (estimate, `b3_size_estimate.py`):** in PYP20's final operator the b3 structure is −(2Z/(15π)) (r₁·r)/(r₁³r³)(bracket) + (1↔2) with bracket = (15/8)·b3 (this reproduces the printed ln(2λ) and −3 ln 2 entries, lines 1926–1928), so the term would change the bracket by −4 + 3 ln 2 (and cancel its −3 ln 2). With ⟨Q₁₈⟩ = ⟨(r₁·r)/(r₁³r³)⟩ = 0.011331 (2³S) and 0.030284 (2³P) from PYP21 Table 4 (transcription-checked, T-002), Z = 2 and α⁷mc²/h = 136.15 kHz: ΔE ≈ +0.50 kHz (2³S) and +1.34 kHz (2³P), i.e. −0.50 kHz on the 2³S ionization energy and +0.84 kHz on the 2³S–2³P transition. About 0.1% of the 477 kHz anomaly, similar in size to C0's open factor-of-2 question (0.7 kHz). The arithmetic is good to about 3 digits; the real uncertainty is whether the term belongs at all.

## 5d. Step 4 (done, run 2): assembly and comparison with PYP20

`assemble.py` → `assemble_output.txt` (seconds). It reads the b1, b2, b3 coefficients of H_L (step 1), H_1 (step 2) and H_4 (step 3) from the committed outputs (each regenerated by its own test), substitutes L = 1/ε + 2 ln[α⁻²] − 2 ln(2λ), and sums.

| Structure | Sum H_L + H_1 + H_4 (units α³/m³) | PYP20 total, lines 1730–1733 |
|---|---|---|
| b1 | −436/225 − (32/15)(ln[α⁻²] − ln(2λ) + ln q), pole 0 | same |
| b2 | −236/225 + (8/15)(ln[α⁻²] − ln(2λ) + ln q), pole 0 | same |
| contact b1 + b2/3 | −1544/675 − (88/45)(ln[α⁻²] − ln(2λ) + ln q), pole 0 | follows |

Then, in code: [p₂ⁱ,[−Z/r₂,p₂ⁱ]] = ∇²(−Z/r₂) = 4πZ δ³(r₂); the d = 3 Fourier transforms from the d-dimensional master formula, 1/q² → 1/(4πr) and ln q/q² → −(ln r + γ)/(4πr) (tested against direct quadrature); atomic units (r → r/α, ln[α⁻²] = −2 ln α). Result: **(88/45) Z δ³(r₂)/r (−193/165 + ln(2λ) + ln α + γ + ln r)**, exactly PYP20's `eq:H7exch` term (lines 1937–1939; coefficient and constant differences 0). This is the X1 deliverable in the reference conventions.

The b3 sum of the three parts is (28/15)(ln(2λ) − ln[α⁻²] − ln q) − 764/225 − (4/15) ln 2, including the step-3 term. PYP20's b3 total also contains the Schrödinger-equation rewrite of the two-photon term (lines 1699–1713), not derived here, so no b3 comparison is made. By difference, if H_4 contributes no b3 (as PYP20 prints), the rewrite supplies 62/45 + (4/15) ln 2 + (4/3)(ln[α⁻²] − ln(2λ) + ln q). That is exactly −X, where X = −62/45 − (4/15) ln 2 − (4/3)(ln[α⁻²] − ln(2λ) + ln q) is the total coefficient of [(P₁ − P₂)·q]²/q² in H_L (line 443: −10/9 − (2/3)L) and in the middle-energy two-photon total H_M^2ph (`eq:2phM`, lines 1533–1548: −4/15 + 2/(3ε) − (4/3) ln q − (4/15) ln 2), as expected if the rewrite carries that coefficient into b3 with a factor −1 (the sign of the rewrite is not derived here). So PYP20's b3 total is internally consistent with H_4 contributing no b3 (arithmetic on printed coefficients, not a derivation).

**What the agreement rests on (limits).** (1) Which parts feed b1 and b2: H_L2, H_L3, H_1 and H_4 (section 2). Judgment, from PYP20 Table I and this run's reading: a b1/b2 term needs ∂ⁱ∂ʲV_N of one electron, i.e. V_N between two momentum operators of the same electron, linked to the other electron by photons. In the one-photon diagrams with one retardation (E_2, E_7, E_8, E_9), ⟨[A₁,[H,B₂]]⟩ with A₁ on electron 1 and B₂ on electron 2 links the electrons only through e–e terms (a commutator of operators on different electrons vanishes), so no nuclear term survives; in E_8 the nucleus also sits in a vertex (E_∥ = −∇V_N), but that vertex has no momentum operator, so its nuclear part commutes with every e–e link; the double seagull E_3 has no momentum in its vertices; the diagrams without retardation (E_5, E_6, E_10–E_17) contain V_N only through E_∥ = −∇V_N, one derivative, with no momentum operator of the same electron next to it; the high-energy part has no three-photon term (line 1696). Not checked by code; a checker should look at it. (2) E_L2 uses PYP20's form of the current correction (P-007). (3) The (4π)^ε Γ(1+ε) normalization is inferred; it cancels in the total because every part has one loop. (4) Representation: b1 and b2 do not depend on where (H − E) acts in step 3 (checked) or on rewriting ⟨[H, O]⟩ = 0 for O bilinear in momenta (such a commutator gives (1/2)(∂ⁿf ∂ᵐV − ∂ᵐf ∂ⁿV): one derivative of V only, so b3 only). (5) The seagull diagram's three time orderings and its factor (e²/2m)·2 with a free sum over the two photons (section 5c) are checked in code against exact third-order Rayleigh–Schrödinger perturbation theory in a toy model (two photon modes, random electron matrices; `tests/test_x1_time_orderings.py`, agreement to about 1e-10; dropping an ordering or halving the factor fails). The physical vertex factors (−(e/m)p·A, A's normalization 1/√((2π)^d 2k)) are standard and as in PYP20.

## 5e. Step 5 (done, run 3): the same term in a second scheme

`cutoff_scheme.py` → `cutoff_scheme_output.txt` (about 35–60 seconds). Test: `tests/test_x1_cutoff_scheme.py`.

**Scheme 2.** Everything in d = 3. A sharp cutoff μ on the transverse-photon momentum separates the low-energy region (Λ < |k| < μ) from the middle-energy region (|k| > μ), with mα² ≪ μ ≪ mα. Both schemes compute the same thing, the integral over |k| > Λ of the full d = 3 integrand, split into regions. So μ must drop out, and the μ-free total, written with ln(2λ), must equal scheme 1's. Scheme 2 reuses the integrands of steps 1–3 at d = 3 (polarization sum δ − nn; angular average and tensor reduction at d = 3, where H_4's integrand and the low-energy kernels come from the general-d formulas evaluated at d = 3). It uses none of the following: d = 3 − 2ε, the (4π)^ε Γ(1+ε) normalization, the one-loop Γ-function formula, ε × 1/ε terms. In particular the factor 2 in ln(2λ), which scheme 1 gets from its normalization and the d-dimensional matching (section 3), has to come out of the d = 3 integrals unaided.

**Regions.** Low energy: the step-1 kernels at d = 3 times 16π² ∫_{Λ<|k|<μ} d³k/((2π)³ 2k³) = 4 ln(μ/Λ). H_1: the photon momentum k is cut; the Coulomb line |k − q| is not (it is instantaneous, and 1/|k − q|² is integrable). H_4: both photons are cut (|k₁| > μ and |q − k₁| > μ), because either photon can be the soft one. The integrand is symmetric under k₁ → q − k₁, so this equals twice the half-region K₁ < K₂, where only K₁ can be soft.

**Method (|q| = 1; the q dependence follows from dimensional analysis).** Bipolar coordinates K₁ = |k₁|, K₂ = |q − k₁|, d³k₁ = 2π K₁K₂ dK₁dK₂. The K₂ integral is exact (SymPy, rational integrand) and gives h(K₁). Its Laurent expansion at K₁ → 0 is exact: the 1/K₁ coefficient gives the ln μ coefficient exactly. The 1/K₁³ and 1/K₁² terms give pure powers of μ. Only H_1's b2 has one, (4/3)/μ². These are dropped: with a sharp cutoff on the same variable in both regions they cannot produce a log or a constant, and in dimensional regularization they are scaleless. The constant B is the convergent remainder. It is computed by mpmath quadrature at 40 and 60 digits: Gauss–Legendre with raised working precision on [0, 1/32] and in the tail (as u = 1/K₁), where the closed form cancels heavily, and tanh-sinh in between. The two precisions agree to 2.4e-41 or better. Its closed form is then found by PSLQ in the basis {1, ln 2}, with residuals of 5e-52 or less. The quadrature is tested on two integrals with known exact values: a log-divergent toy with the H_1 region (B = 2), and the finite seagull remainder of `seagull_integrals.py` with the H_4 half-region.

**Results (units α³/m³; middle parts A ln(q/μ) + B):**

| Part | b1 | b2 | b3 |
|---|---|---|---|
| low energy, 4 c_L(3) ln(μ/Λ): c_L(3) = E_L2 + E_L3 | −2/3 + 2/15 = −8/15 | 2/3 − 8/15 = 2/15 | 0 − 7/15 = −7/15 |
| H_1: A; B | 8/15; 4/225 | −32/15; −196/225 | −28/15; −284/225 |
| H_4: A; B | −8/3; −88/45 + (32/15) ln 2 | 8/3; −8/45 − (8/15) ln 2 | 0; −32/15 + (8/5) ln 2 |
| ln μ coefficient of the sum | 0 | 0 | 0 |
| sum: ln(q/Λ) coefficient; constant | −32/15; −436/225 + (32/15) ln 2 | 8/15; −236/225 − (8/15) ln 2 | −28/15; −764/225 + (8/5) ln 2 |

With Λ = mα²λ, ln(q/Λ) = ln q + ln[α⁻²] − ln(2λ) + ln 2. So the sum is exactly scheme 1's (section 5d): b1 = −436/225 − (32/15)(ln[α⁻²] − ln(2λ) + ln q), b2 = −236/225 + (8/15)(…), and the same for b3's partial sum. The ln 2 that turns ln λ into ln(2λ) comes from the H_4 constants. Contact combination: c(q) = −(88/45)(ln[α⁻²] − ln(2λ) + ln q) − 1544/675. With the same Fourier transforms and atomic units as `assemble.py`, this is **(88/45) Z δ³(r₂)/r (−193/165 + ln(2λ) + ln α + γ + ln r)**, PYP20's `eq:H7exch` term (coefficient and constant differences 0).

**Per part.** A middle-energy part with infrared kernel c(d)/(2k³) has, in scheme 2, B = F₁ + a₁/2. Here F₁ is its scheme-1 finite part (ln q = 0) and a₁ the order-ε coefficient of 8π² c(d) Ω_d/((2π)^d (4π)^ε Γ(1+ε)). The pole coefficients pair H_1 with E_L3 and H_4 with E_L2. With the step-1 kernels as functions of d, the six predicted constants (exact) equal the scheme-2 constants as identified by PSLQ, whose quadratures they match to about 1e-52 (output section 5). So each part agrees separately, not only the sum. This also confirms, to order ε, that the infrared kernels of H_1 and H_4 equal the d-dimensional low-energy kernels. Scheme 1 needs this for its ε × 1/ε terms, and run 1 had checked it for H_1 only.

**Review (run 3).** A fresh helper agent read the script cold and integrated every structure with its own code, sharing only the step-1 to step-3 kernels: explicit vectors, the unsymmetrized integrands, H_1 with each orientation's own Coulomb factor, H_4 over the full two-photon cut region, float64 spherical quadrature at seven values of μ from 0.08 to 0.00125, and a fit of the form P₂/μ² + P₁/μ + A ln(1/μ) + B + …. Every A agreed within 4e-6. With A fixed, every B agreed to between 8e-14 and 2.7e-9; the 2.7e-9 is H_1 b2, where float64 limits the fit next to its 1/μ² term. Only H_1 b2 has a μ⁻² term (4/3), and no part has a μ⁻¹ term. It found no error affecting the result. Fixed after the review: the pole coefficients are now subtracted at the raised working precision, which took H_1 b2's precision gap from 2e-33 to 1e-41; the Laurent step asserts that nothing beyond K₁⁻⁵ occurs; and the wording on exactness and on the d = 3 use of the general-d formulas was corrected.

**What this tests, and what it does not.** It tests the integration and regularization machinery and the matching between the regions. That is everything in scheme 1 that depends on dimensional regularization: the one-loop formula, the normalization, the d-dimensional tensor reduction and angular averages, the ε × 1/ε terms, and the origin of ln(2λ). It does not test the integrands, which both schemes share: the diagrams, the time orderings, the operator algebra, the Coulomb gauge and the operator representation. An error there would show up identically in both. A different gauge for the middle-energy part (Feynman gauge, option (b) of section 6) or a blind re-derivation would test those. The B values are quadrature results (estimates; precision as stated above), identified with closed forms by PSLQ; the identifications are checked to about 1e-52, not proved. The ln μ and ln q coefficients and the predicted per-part conversions are exact. The b3 term of H_4 (P-012) is finite, so it is the same in both schemes: scheme 2 says nothing new about it.

## 6. Next steps (in order)

3. **H_4, three-body part: done in run 2 (section 5c).** The run-1 plan is kept below for the record. The point (iii) it raised is settled: the i k₁ᵐ∂ⁿV term is real, survives in both evaluation orders and in PYP20's (E4), and gives b3(H_4) = −32/15 + (8/5) ln 2, absent from PYP20's E_4,3 and H_4,3.
   **Groundwork done in run 1 (`seagull_integrals.py`, a technique check, not the step-3 derivation).** (i) The integrals with 1/(k₁ + k₂) need no g_d functions: 1/(k₁³k₂)(1/k₂ + 1/(k₁+k₂)) = 2/(k₁³k₂²) − 1/(k₁²k₂²(k₁+k₂)) (SymPy identity). The first term is a standard massless one-loop integral (f_d of step 2); the second is finite in d = 3 (≈1/k₁² at k₁ → 0, ≈1/k₂² at k₂ → 0, ≈1/k⁵ at large k) and integrates exactly in elliptic coordinates s = k₁ + k₂ ∈ [q, ∞), t = k₁ − k₂ ∈ [−q, q], with d³k₁ = 2π k₁k₂ dk₁dk₂/q. For |q| = 1 the two contractions of −δ⊥(k₁)δ⊥(k₂)/(k₁²k₂²(k₁+k₂)) give (1 − 22 ln 2)/(15π²) (trace) and (1 − 2 ln 2)/(5π²) (q̂q̂), confirmed by mpmath quadrature to about 1e-13. (ii) Applied to PYP20's reduced E_4,3 (lines 954–961: −(e⁴/4m³)∫∫ (1/(k₁³k₂))(1/k₂ + 1/(k₁+k₂)) δ⊥ⁱⁿ(k₁)δ⊥ⁱᵐ(k₂)⟨[p₁ᵐ,[V,p₁ⁿ]] e^{i(k₁+k₂)·r}⟩), this reproduces PYP20's printed b1 and b2 coefficients of H_4,3 (lines 966–970) exactly; contact pole +8/9, as section 5b requires. So PYP20's integration of that expression is confirmed; what step 3 must still do is derive the reduced expression (or an equivalent one) from the three time orderings, with the kernel engine extended to two photons (two directions; polarization sum δ⊥ⁿⁱ(k₁)δ⊥ⁱᵐ(k₂); the seagull contracts i). (iii) A point to settle there: a direct reduction of the V part gives [p₁ᵐe^{ik₂·r₁}, (∂ⁿV)e^{ik₁·r₁}] ∝ (∂ᵐ∂ⁿV + i k₁ᵐ ∂ⁿV)e^{i(k₁+k₂)·r₁}; the second term (one derivative of V, so b3 type, not in the target) does not appear in PYP20's E_4,3. Check whether it cancels between time orderings or orientations; it cannot change b1 or b2. Why it matters for b3: the first term of PYP20's eq. (E4) has a coefficient symmetric under k₁ ↔ k₂, so only the symmetric part 2∂ᵐ∂ⁿV + i(qᵐ∂ⁿV + qⁿ∂ᵐV) of [[A₁,V],A₂] + [[A₂,V],A₁] counts (k₁ᵐδ⊥ⁱᵐ(k₂) = qᵐδ⊥ⁱᵐ(k₂) at fixed q = k₁ + k₂), and the extra piece is proportional to the q̂·δ⊥(k₂)·δ⊥(k₁)·q̂ contraction of that kernel. That contraction vanishes as k₁ → 0 or k₂ → 0, so the piece has no 1/ε pole and pole cancellation cannot detect it; a scratch quadrature in run 1 (not kept, not a result) found the contraction's integral nonzero. Step 3 must compute it in tested code and say whether PYP20's b3 (not the target) is complete.
4. **Assemble: done in run 2 (section 5d).** The real assembly (not only the rehearsal) reproduces PYP20's b1, b2 totals and the `eq:H7exch` term exactly; the coordinate-space transforms are coded and tested.
5. **Second scheme: done in run 3 (section 5e)**, as option (a′) of the run-2 plan: d = 3 with a photon-momentum cutoff. It reproduces the target term, constant and ln(2λ) included. The run-2 plan said: "(a) a photon-mass (or other) regulator for the low/middle split instead of dimensional regularization plus the cutoff; (b) Feynman gauge for the middle part … (a′) a pure d = 3 scheme with a photon-momentum cutoff on the soft photon … compare the μ-independent total, written with ln(2λ); the factor 2 in ln(2λ) itself … must come out of the cutoff calculation unaided."
6. **Open beyond the task's "Done when"** (proposals for new tasks; none is needed for the X1 result):
   (i) a blind checker (X1c) that re-derives H_4 and the assembly without reading this code or these notes;
   (ii) a code check that no other diagram of PYP20 Table I has a b1/b2 term (section 5d, limit 1);
   (iii) the two-body part of E_4 (E_4,2) in the same representation, to settle whether the b3 term of section 5c (P-012) is compensated anywhere;
   (iv) the middle-energy part in Feynman gauge, the one variant that would also test the integrands (section 5e).

Representation caveat for every comparison: an operator's coefficient is defined only once the operator basis is fixed, because Schrödinger-equation identities (⟨[H, X]⟩ = 0) trade Z δ³(r₁)/r for other operators. Steps 1–4 use the same identities and the same 1↔2 symmetrization as PYP20 (Section 4, point 2; section 5b), so term-by-term comparison is meaningful; a different representation must be compared through expectation values (needs W1 numerics for 2³S and 2³P).

## 7. Files

| File | What it does |
|---|---|
| `kernels.py` | Momentum-space kernel algebra: symbolic vectors, operator words, commutators, polarization sum (one photon, and two photons at a seagull since run 2), d-dimensional angular average, P-linear reduction |
| `dimreg.py` | The low-energy k integral with the (4π)^ε Γ(1+ε) normalization, ε expansion, rewriting in terms of ln Λ_ε |
| `low_energy.py` | Step 1: three-body terms of E_L2 and E_L3; writes `low_energy_output.txt` |
| `middle_e1.py` | Step 2: three-body terms of H_1, both orientations and their average; writes `middle_e1_output.txt` |
| `seagull_integrals.py` | Step-3 groundwork: integrals with the seagull denominator 1/(k₁+k₂) (standard part plus exact d = 3 remainder); technique check on PYP20's reduced E_4,3; writes `seagull_integrals_output.txt` |
| `tests/test_x1_low_energy.py` | Building blocks, eigenstate identities, sensitivity, committed output |
| `tests/test_x1_middle_e1.py` | One-loop formula (exact value, quadrature), small-k region check, committed output |
| `tests/test_x1_seagull_integrals.py` | Split identity, exact remainder against quadrature, technique check against PYP20 lines 966–970, committed output |
| `middle_e4.py` | Step 3: the three time orderings of the single seagull, first order in H − E, three-body part; identities against PYP20's (E4) and reduced E_4,3; b1, b2 (via `seagull_integrals.py`) and the exact b3 integral; writes `middle_e4_output.txt` |
| `b3_size_estimate.py` | Step-3 side result: rough energy size of the b3 term (an estimate, from PYP21's ⟨Q₁₈⟩); writes `b3_size_estimate_output.txt`; test `tests/test_x1_b3_size.py` |
| `assemble.py` | Step 4: sums H_L + H_1 + H_4 from the committed outputs, pole cancellation, comparison with PYP20's momentum-space totals, d = 3 Fourier transforms, atomic units, comparison with `eq:H7exch`; writes `assemble_output.txt` |
| `tests/test_x1_middle_e4.py` | Two-photon polarization sum against a matrix product, integrand identities, b3 finiteness and quadrature, committed output |
| `tests/test_x1_assemble.py` | Fourier transforms against quadrature, assembled totals, committed output |
| `tests/test_x1_time_orderings.py` | Toy-model check that third-order perturbation theory gives exactly the three seagull time orderings with the factor (e²/2m)·2 |
| `cutoff_scheme.py` | Step 5: the second scheme (d = 3, photon-momentum cutoff μ): d = 3 integrands of steps 1–3, exact K₂ integrals and Laurent coefficients, mpmath quadrature for the constants, PSLQ closed forms, cancellation of μ, comparison with scheme 1 and PYP20, per-part conversion check; writes `cutoff_scheme_output.txt` |
| `tests/test_x1_cutoff_scheme.py` | Quadrature on two exactly known integrals (H_1 region, H_4 half-region), cancellation of μ, agreement with scheme 1 and `eq:H7exch`, per-part conversion, committed output |
