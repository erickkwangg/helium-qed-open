# X1 — Independent derivation of E_exch's three-body contact term (notes)

**Status:** in progress. Steps 1 and 2 of 5 done (2026-12-13, run 1). **Exploratory:** run before the preregistration was posted, under deviation D-001 (DEVIATIONS.md).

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

In d = 3, [p₂ⁱ,[−Z/r₂,p₂ʲ]] = ∂ⁱ∂ʲ(−Z/r₂), whose trace is 4πZδ³(r₂). So the coefficient of Z δ³(r₂)/r is **c_contact = c(b1) + c(b2)/3** (after the 1/ε poles cancel), b3 gives no δ function, and ln q/q² → −(ln r + γ)/(4πr). With the rescaling ln q → ln q + ln α (line 1794), c_contact = −1544/675 − (88/45)(ln[α⁻²] − ln(2λ) + ln q) becomes the target above (−1544/675 ÷ 88/45 = −193/165). *This last step is arithmetic on PYP20's printed momentum-space total; it is still to be coded (step 4).*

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

## 6. Next steps (in order)

3. **H_4, three-body part** (single seagull with retardation; next run). Derive the time-ordered expression from the NRQED vertices (PYP20 eqs. `eq:ST`, `eq:DT`, lines 469–492: the seagull e²A²/2m and the p·A vertices) in Coulomb gauge, with one V_N (PYP20's form has no e–e Coulomb insertion: the two transverse photons are the e–e interaction), then integrate as in step 2; the 1/(k₁ + k₂) denominators need new integrals (done in run 1 by the split technique in the groundwork paragraph below; PYP20's App. C g_d functions are not needed). Its contact pole must be +8/9 (section 5b). Plan for the code: PYP20 starts from three time orderings (lines 824–838: seagull e²A²/2m on electron 2, two p·A vertices on electron 1, energy denominators 1/(E−H−k₁), 1/(E−H−k₂), 1/(E−H−k₁−k₂)); expand each denominator to first order in H − E (−1/k + (H−E)/k²) and evaluate ⟨X (H−E) Y⟩ = ⟨X [H, Y]⟩ with the kernel engine (no further identity needed), keeping one V_N. (An alternative for the 1/(k₁+k₂) integrals, if the split technique ever fails: 1/(2k₁k₂(k₁+k₂)) = ∫dx/(2π) 1/((k₁²+x²)(k₂²+x²)), the idea behind PYP20's g_d(1,1) = 2f_{d+1}(2,2).) Checkpoint: lines 952–972 and 1017–1021. PYP20 writes this part as a k₁, k₂ integral with two transverse photons, a seagull and the energy denominator 1/(k₁ + k₂), with ⟨[p₁ᵐ,[V,p₁ⁿ]] e^{i(k₁+k₂)·r}⟩ (lines 954–961): the nucleus enters through ∂∂V_N directly (the 1/(k₁ + k₂) integrals are handled by the split technique below). Derive that expression from the time-ordered NRQED diagrams before comparing. This is the hardest step. (Line 952 calls E_4,3 "spin-dependent"; lines 876–877 define it as the spin-independent three-photon part, so line 952 is a typo.)
   **Groundwork done in run 1 (`seagull_integrals.py`, a technique check, not the step-3 derivation).** (i) The integrals with 1/(k₁ + k₂) need no g_d functions: 1/(k₁³k₂)(1/k₂ + 1/(k₁+k₂)) = 2/(k₁³k₂²) − 1/(k₁²k₂²(k₁+k₂)) (SymPy identity). The first term is a standard massless one-loop integral (f_d of step 2); the second is finite in d = 3 (≈1/k₁² at k₁ → 0, ≈1/k₂² at k₂ → 0, ≈1/k⁵ at large k) and integrates exactly in elliptic coordinates s = k₁ + k₂ ∈ [q, ∞), t = k₁ − k₂ ∈ [−q, q], with d³k₁ = 2π k₁k₂ dk₁dk₂/q. For |q| = 1 the two contractions of −δ⊥(k₁)δ⊥(k₂)/(k₁²k₂²(k₁+k₂)) give (1 − 22 ln 2)/(15π²) (trace) and (1 − 2 ln 2)/(5π²) (q̂q̂), confirmed by mpmath quadrature to about 1e-13. (ii) Applied to PYP20's reduced E_4,3 (lines 954–961: −(e⁴/4m³)∫∫ (1/(k₁³k₂))(1/k₂ + 1/(k₁+k₂)) δ⊥ⁱⁿ(k₁)δ⊥ⁱᵐ(k₂)⟨[p₁ᵐ,[V,p₁ⁿ]] e^{i(k₁+k₂)·r}⟩), this reproduces PYP20's printed b1 and b2 coefficients of H_4,3 (lines 966–970) exactly; contact pole +8/9, as section 5b requires. So PYP20's integration of that expression is confirmed; what step 3 must still do is derive the reduced expression (or an equivalent one) from the three time orderings, with the kernel engine extended to two photons (two directions; polarization sum δ⊥ⁿⁱ(k₁)δ⊥ⁱᵐ(k₂); the seagull contracts i). (iii) A point to settle there: a direct reduction of the V part gives [p₁ᵐe^{ik₂·r₁}, (∂ⁿV)e^{ik₁·r₁}] ∝ (∂ᵐ∂ⁿV + i k₁ᵐ ∂ⁿV)e^{i(k₁+k₂)·r₁}; the second term (one derivative of V, so b3 type, not in the target) does not appear in PYP20's E_4,3. Check whether it cancels between time orderings or orientations; it cannot change b1 or b2. Why it matters for b3: the first term of PYP20's eq. (E4) has a coefficient symmetric under k₁ ↔ k₂, so only the symmetric part 2∂ᵐ∂ⁿV + i(qᵐ∂ⁿV + qⁿ∂ᵐV) of [[A₁,V],A₂] + [[A₂,V],A₁] counts (k₁ᵐδ⊥ⁱᵐ(k₂) = qᵐδ⊥ⁱᵐ(k₂) at fixed q = k₁ + k₂), and the extra piece is proportional to the q̂·δ⊥(k₂)·δ⊥(k₁)·q̂ contraction of that kernel. That contraction vanishes as k₁ → 0 or k₂ → 0, so the piece has no 1/ε pole and pole cancellation cannot detect it; a scratch quadrature in run 1 (not kept, not a result) found the contraction's integral nonzero. Step 3 must compute it in tested code and say whether PYP20's b3 (not the target) is complete.
4. **Assemble** (first, cheaply: a rehearsal with the reduced E_4,3 of `seagull_integrals.py` in place of the derived H_4, compared in code with PYP20's momentum-space b1, b2 totals at lines 1726–1733 and then with `eq:H7exch`; this tests the whole chain except the seagull reduction; then the real assembly) H_L + H_1 + H_4, check that the 1/ε poles cancel in b1, b2 and b3 (b3 also receives the Schrödinger-equation rewrite of the two-photon terms, PYP20 lines 1699–1713; b3 is not needed for the target), form c_contact, transform to coordinate space in code (d-dimensional Fourier transforms of q⁻², qⁱqʲq⁻⁴ and ln q · q⁻², tested numerically), rescale to atomic units and compare with `eq:H7exch`. This is the X1 deliverable in the reference conventions; record it as a claim (derived, exploratory).
5. **Second scheme.** Options, to be chosen with reasons: (a) a photon-mass (or other) regulator for the low/middle split instead of dimensional regularization plus the cutoff; (b) Feynman gauge for the middle part. In a second scheme the coefficient of Z δ³(r₁)/r alone is not comparable (the split between E_L and E_exch moves constants between them); compare the scheme-independent combination, e.g. the λ-free sum of the contact coefficients of E_exch and of the matching part of E_L (YPP18), or expectation values.

Representation caveat for every comparison: an operator's coefficient is defined only once the operator basis is fixed, because Schrödinger-equation identities (⟨[H, X]⟩ = 0) trade Z δ³(r₁)/r for other operators. Steps 1–4 use the same identities and the same 1↔2 symmetrization as PYP20 (Section 4, point 2; section 5b), so term-by-term comparison is meaningful; a different representation must be compared through expectation values (needs W1 numerics for 2³S and 2³P).

## 7. Files

| File | What it does |
|---|---|
| `kernels.py` | Momentum-space kernel algebra: symbolic vectors, operator words, commutators, polarization sum, d-dimensional angular average, P-linear reduction |
| `dimreg.py` | The low-energy k integral with the (4π)^ε Γ(1+ε) normalization, ε expansion, rewriting in terms of ln Λ_ε |
| `low_energy.py` | Step 1: three-body terms of E_L2 and E_L3; writes `low_energy_output.txt` |
| `middle_e1.py` | Step 2: three-body terms of H_1, both orientations and their average; writes `middle_e1_output.txt` |
| `seagull_integrals.py` | Step-3 groundwork: integrals with the seagull denominator 1/(k₁+k₂) (standard part plus exact d = 3 remainder); technique check on PYP20's reduced E_4,3; writes `seagull_integrals_output.txt` |
| `tests/test_x1_low_energy.py` | Building blocks, eigenstate identities, sensitivity, committed output |
| `tests/test_x1_middle_e1.py` | One-loop formula (exact value, quadrature), small-k region check, committed output |
| `tests/test_x1_seagull_integrals.py` | Split identity, exact remainder against quadrature, technique check against PYP20 lines 966–970, committed output |
