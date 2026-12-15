# N6 — The retardation energy where the outer electron overlaps the core (exploratory, D-010)

Lead task. Run 1 on 2026-12-15 by claude-fable-5-2 at max effort (GitHub Actions). Everything here is **exploratory** (DEVIATIONS.md D-010). Results marked *exact* are SymPy identities checked in code. Numbers are **estimates**, with the uncertainty stated. *Judgment* marks my opinions.

**Status after run 4: done.** Run 3 (Fable) stopped at its usage limit while writing its wrap-up, so the TASKS.md notes, the checker task N6c, claim P-066, the journal entry and two edits to section 11 were never committed. Run 4 (claude-opus-5-5, DEVIATIONS.md D-012) re-ran run 3's two scripts (same outputs), restored the two edits (marked in section 11), wrote the rest, and derived in code the two sum rules that runs 1 to 3 had used as standard results (section 12). The paragraph below is run 3's status line, which was true only after run 4.

**Status after run 3: done, with the limits listed at the end of section 11.** Run 3 added section 11: class CT of the key check at α⁶ is complete for the model (the whole first term of the published operator, by distance), and the final result with its budget. The blind checker task N6c is in TASKS.md. The two paragraphs below are the earlier status lines.

**Status after run 2: in progress.** Run 2 added section 10: the low-excitation end computed from the two-electron wave functions (+0.003 and −0.002 α⁷m at leading order), and the key check at α⁶ for class T (matches N1's potential at large distance). Class CT of the key check is still open. The rest of this paragraph is run 1's status.

**Status after run 1: in progress.** Done: a new way to look at N1's number (section 2), where it comes from (section 3), step 1 for the quadrupole (section 4), step 3 (section 5), and a formulation for step 2 with reasons (section 6). **Not done: the two-electron evaluation of step 2 and its α-expansion check.** So the uncertainty in section 7 is still a judgment, now with computed numbers behind most of it. Section 8 says where to resume.

## 1. The question, and the short answer so far

N1 found the retardation energy beyond α⁷ to be −3.6465 α⁷m for 2³S and −3.4026 for 2³P, from a model: a frozen He⁺ 1s core, treated as a point dipole, and a static outer electron. About 60% of it comes from r₂ < 4 a.u., where the outer electron overlaps the core. N1 sized the possible error at ±0.6 α⁷m, mostly from two effects it could not compute: the core's quadrupole response and exchange inside the potential. It sized them with the radius of the 1s orbital, ⟨r₁²⟩/r₂².

Run 1's answer: **that sizing was too pessimistic, by about a factor of ten** (*judgment*, sections 3–7). The reason is where the remainder comes from:

- Only about 3% of it comes from core excitations the size of the core. More than half is carried by excitations far above the energy c/r₂ of the exchanged photons.
- Those excitations are made within a few hundredths of an atomic unit of the nucleus. There the core looks the same whatever the outer electron does: only the density at the nucleus matters, and N1 already used the exact, correlated one.
- The quadrupole term, computed here, is +0.005 α⁷m, and all terms of that order together about +0.010. N1's upper size was 0.35.

## 2. N1's function, one core excitation at a time (`n6_spectral.py`, parts A–C)

N1's result (its NOTES section 2), in units scaled to Z = 1 (energies in Z² hartree, s = Z²αR):

E = α⁵(Z⁴/(πR)) U(s) hartree, U(s) = −s⁻⁵∫dξ α₁(iξ) ξ⁻² b(ξs), b(u) = e^{−2u}(u⁴+2u³+5u²+6u+3) − 3, α₁(iξ) = Σ fₙ/(wₙ²+ξ²).

So each core excitation (energy w, oscillator strength f) contributes by itself:

**U(s) = Σ fₙ wₙ² g(wₙ s)**, with one universal function g of x = ws = wR/c. Here x is the core excitation energy divided by c/R, the energy of a photon whose wavelength is the distance between the electrons.

- **Closed form** (*exact*; checked against quadrature of the definition to 5 × 10⁻⁴¹): g(x) = −B(x)/x⁵, where B is a combination of sine and cosine integrals of 2x with polynomial coefficients (function `B_closed`).
- **Small x** (*exact*, SymPy series): g(x) = π/(2x³) − 7/(6x²) + π/(2x) + (22/15)[ln(2x) + γ − 193/165] + ρ(x), with ρ(x) = −(2π/3)x + x²[−(92/105)(ln 2x + γ) + 17662/11025] + …
  - The first four terms are the α⁴, α⁵, α⁶ and α⁷ terms. With the 1s sums S(−1) = 2, S(0) = 1, S(1) = 2/3, S(2) = 4/3 and the Bethe logarithm they give N1's limits, including (88/45)[ln s + ln k₀ + γ − 193/165].
  - **ρ(x) is the part beyond α⁷, per excitation.** For one excitation it starts with an ordinary α⁸ term.
- **Large x** (*exact*): g → (11/4)/x⁴. This is the Kelsey–Spruch far zone, per excitation. An excitation far above c/R gives almost nothing to the true energy. But the α⁷ term counts it at full weight, growing like ln x. So for x ≫ 1, ρ is simply minus the α-expansion's terms.
- **Check** (*estimates*): with the exact oscillator strengths of H(1s) (sum rules to 10⁻²¹; Bethe logarithm to 6 × 10⁻¹⁶), Σ f w² ρ(ws) reproduces N1's T − Φ₇ at seven grid points to **6 × 10⁻¹⁵**, and T(0.0823) = −5.949 944 761 4. With N1's weights it gives **−3.646 486 (2³S) and −3.402 550 (2³P)**, the same as N1 and N1c. This is a third code path: N1 integrates over imaginary frequency, N1c sums oscillators before the radial integral, and here each excitation carries a closed-form function.

## 3. Where the remainder comes from (`n6_spectral.py`, part D; *estimates*)

Split of the remainder beyond α⁷ by x = w r₂/c, with the correlated wave functions (Ω = 10; Ω 8 → 10 changes the totals by 1.3 and 5.6 × 10⁻⁶), in α⁷m:

| x = w r₂/c | 2³S | 2³P | what it is |
|---|---|---|---|
| below 0.1 | −0.041 (1.1%) | −0.038 | low excitations; ordinary α⁸ and higher terms |
| 0.1 to 1 | −0.421 (11.6%) | −0.392 | transition region |
| 1 to 10 | −1.071 (29.4%) | −0.997 | excitations near the photon energy |
| above 10 | −2.114 (58.0%) | −1.976 | excitations that give nothing to the true energy; this is the α⁷ term's content, removed |
| total | −3.6465 | −3.4026 | |

Split by the core excitation energy itself (w in Z² hartree; for He⁺ one unit is 4 hartree = 109 eV), cumulative share of the remainder, the same for both states to 0.1%:

| w below | 0.5 (bound 1s → np) | 1 | 2 | 5 | 10 | 50 | 300 | 1000 | 10⁴ |
|---|---|---|---|---|---|---|---|---|---|
| share | 0.3% | 1.2% | 2.8% | 7.5% | 13% | 33% | 57% | 71% | 88% |

- Half of the remainder is reached only at w = 172 Z² hartree (19 keV for He⁺). The photoelectron's momentum there is 37 a.u., so its wavelength over 2π is 0.03 a.u. The 1s orbital's radius is 0.75 a.u.
- At fixed r₂ = 1, 2, 3, 4 a.u. the bound excitations carry 0.14, 0.21, 0.27, 0.31% and all excitations below 5 Z² hartree carry 4.0, 5.6, 6.9, 7.9%.
- **What this means.** The remainder is not a property of the He⁺ orbital as a whole. It says: the α⁷ term (the three-body operator with its Bethe-logarithm partner) sums core excitations up to infinite energy, while retardation switches the exchange off for excitations above about c/r₂. That energy is 34–137 hartree for r₂ = 4–1 a.u., not far above the Bethe-logarithm energy of He⁺ (39.5 hartree). This is RV2's one-line reason for the poor convergence, now as a spectrum.
- **A caution about the last column.** 12% of the remainder is assigned to excitations above 10⁴ Z² hartree, which is beyond mc². That is not a relativistic problem of the true energy: the true energy gets nothing from there (g ∝ x⁻⁴). It is the nonrelativistic α⁷ coefficient's own content, which is what the published α⁷ theory contains.
- **A sized correction, resolved by excitation energy** (the law is a *judgment*; the weights are computed). An excitation of energy w is formed within about 1/k of the nucleus, k = Z√(2w − 1). Take the relative size of the leading multipole, penetration and exchange corrections as min(1, 1/(k r₂)²), and min(1, 3/(Z r₂)²) for bound excitations. Summed over |contributions|: **0.007 α⁷m** for both states. N1 applied ⟨r₁²⟩/r₂² to the whole remainder and got 0.35.

## 4. Step 1: the quadrupole term (`n6_quadrupole.py`; written by a forked sub-agent of this run, checked by me)

**The formula** (*exact* algebra, SymPy, part A). The core couples to the field gradient through ½ r_i r_j ∂_i E_j. Put into N1's final (Casimir–Polder) form, where the outer electron answers the field like a free charge, 1/ξ², and the Coulomb–Coulomb part is removed because it is in the Schrödinger energy, this gives

E_Q(R) = −(1/(12πR⁸)) ∫₀^∞ dξ ξ⁻² α_q(iξ) b_Q(ξR/c), b_Q(u) = e^{−2u}(u⁶ + 6u⁵ + 27u⁴ + 84u³ + 162u² + 180u + 90) − 90,

where α_q(iξ) = Σ 2wₙ|⟨n|r²P₂|0⟩|²/(wₙ² + ξ²) is the core's quadrupole polarizability at imaginary frequency.

- **How it was obtained, and its limit.** This is the multipole extension of N1's final formula, which contains the classes T, SS and CT together. It was **not** re-derived class by class from time orderings, as N1 did for the dipole. Three things support it: the same code returns N1's dipole kernel; the static limit below; and the α⁵ check further down.
- The removed part and the retarded part come from the same field tensor G, so the split into classes is not needed for the total.
- The polynomial is the retarded dipole–quadrupole polynomial of the Casimir–Polder literature. I know it from memory only; no source was checked. Here it is derived.
- **Static limit** (*exact*): the removed Coulomb–Coulomb part is −α_q/(2R⁶), the known static quadrupole polarization energy. This fixes the normalization.
- **Sum rules of H(1s)** (*exact*, from expectation values): S_Q(−2) = α_q(0) = 15, S_Q(−1) = 9, S_Q(0) = 6, S_Q(1) = 24/5, S_Q(2) = 28/5, S_Q(3) = 104/5. S_Q(4) diverges at the nucleus.
- **The response** (*estimates*): α_q(iξ) from a Coulomb–Sturmian series at 30 digits. Checks: α_q(0) = 15; ∫α_q dξ = 9π/2 to 8 × 10⁻¹⁹; the tail 6/ξ² − (28/5)/ξ⁴ + c_Q ξ^{−11/2}, c_Q ≈ 50.5 (estimate).

**Its α expansion** (*exact* coefficients; general Z, per unit outer density):

E_Q = (27/4) α²/(Z⁴R⁶) − (45/(8π)) α³/(Z²R⁵) + (3/5) α⁴/R⁴ − 0.341 65 Z²α⁵/R³ + [remainder beyond α⁷],

and the remainder starts with **+(13/15) Z⁴α⁶/R²**, an ordinary α⁸ term (then a half power, α⁸·⁵). The first four terms are the quadrupole pieces of the published α⁴ to α⁷ theory, which has the exact operators at those orders. So only the remainder is new. The numerical remainder divided by s⁶ tends to the exact −52π/5 as s → 0: one check of the kernel series, the subtracted coefficients, the sum rules and the quadrature together.

**Retarded form at large r₂** (`n6_quadrupole_farzone.py`; *exact*, SymPy). For x = wR/c → ∞ the formula gives

E_Q → (91/(16π)) α α_q/R⁷ − (15/4) S_Q(−3)/R⁸ + …, with 91/(16π) = 1.810 387,

from ∫₀^∞ b_Q(u)u⁻² du = −273/4. This is the quadrupole partner of the dipole's Kelsey–Spruch term.

- The same code applied to the dipole kernel gives ∫b u⁻² du = −11/4, so (11/(4π)) α α_d/R⁵ (claim P-054(c)), and the next term −(3/2)S(−3)/R⁶ that N1c found. Both are checks of the script.
- Numerical check (*estimate*): at x = 10⁴ the per-excitation integral agrees with the two exact terms to 1.4 × 10⁻⁴ of the second one, for both kernels.
- For a hydrogenic 1s core (α_q = 15/Z⁶) the far-zone form equals the near-zone term (27/4)α²/(Z⁴R⁶) at Z²αR = 455/(36π) = 4.0, which is r₂ = 138 a.u. for He⁺. So it does not matter for n = 2.
- **No source was checked for the coefficient 91/(16π).** It rests on the same formula as the rest of this section. The task asked for "the known … retarded form"; I do not know a published value to compare with.

**Numbers** (*estimates*; Z = 2 core, α⁷m per unit outer density):

| r₂ (a.u.) | dipole remainder | E2 remainder | ratio |
|---|---|---|---|
| 1 | −7.890 | +0.0642 | −0.81% |
| 2 | −5.183 | +0.0139 | −0.27% |
| 3 | −4.028 | +0.0056 | −0.14% |
| 4 | −3.358 | +0.0029 | −0.09% |
| 10 | −1.847 | +0.0003 | −0.02% |

Averaged with the outer electron's density when the core electron is at the nucleus (N1's weight; for a term that is not a contact term this is a model choice): **+0.0053 α⁷m for 2³S and +0.0055 for 2³P** (Ω = 8 and 10 agree to 10⁻⁷). The same code gives the dipole remainders −3.646 487 and −3.402 550.

**A second term of the same order, found by a check** (part G, *exact* arithmetic). The order-r₁² pieces must add up to the r₁² term of the known α⁵ operator, −(7/(6π))α³⟨1/r₁₂³⟩. The quadrupole gives −15/8 of the required −7/6 (in units of ⟨r₁²⟩α³/(πR⁵)) and the core's diamagnetic term −5/24. The rest must come from the retardation correction of the dipole operator itself, r → r(1 + κq²r²), and the sum closes only for κ = 1/10, the long-wavelength form of the electric-dipole operator. My brief to the sub-agent had κ = 1/30, from the electric coupling alone; that was incomplete, and this check caught it.

- The diamagnetic term is a pure α⁵ term at every distance. It has no remainder.
- The dipole-operator correction ("E1′") has one. With κ = 1/10 **assumed at every frequency** (the check fixes it only at the α⁵ level; the frequency dependence of its magnetic part is not derived), its remainder starts with +(16/15)Z⁴α⁶/R² and averages to **+0.0045 (2³S) and +0.0048 (2³P)** (part H).
- Together the order-r₁² terms change the remainder by about **+0.010 α⁷m (0.3%)** for both states. N1's upper size was 0.35.

**Higher multipoles.** By the same counting the octupole's remainder also starts at α⁸, as a number times Z²α⁶/R⁴. That is smaller than the quadrupole's by about 1/(Z r₂)², so below 0.001 α⁷m (*judgment*, not computed). Multipole series stop making sense when the outer electron is inside the core; that concerns only the core-sized excitations of section 3 (3% of the remainder) at r₂ ≲ 1 a.u. (0.7% of it).

## 5. Step 3: the half-integer term

**Does it survive a two-electron treatment? Yes** (*exact* for the mechanism; the two-electron statement is a *judgment* resting on it).

- The term comes only from the high-energy tail of the core's photoabsorption strength, df/dw → C w^{−7/2}. In code (part C): a_c = (3π/4) C ∫₀^∞ x^{−3/2} ρ(x) dx with C = 2^{7/2}/(3π) for H(1s). The integral is −10.220 654 and a_c = −28.908 374 965, against the exact −848√2π^{3/2}/231 = −28.908 374 965 (agreement 7 × 10⁻¹²).
- Per excitation there is no half-integer power: ρ starts at −(2π/3) f w³ s, an α⁸ term. The half power appears because Σ f w³ diverges. Σ f w³ is (2/3)⟨p(H − E)²p⟩ ∝ Z²⟨r₁⁻⁴⟩, which diverges at the nucleus.
- The tail constant is a property of the wave function at the nucleus: C = (2^{7/2}/3) Z² |ψ(0)|² per electron (the high-energy limit of the photoeffect). Checked on a second state: for a 2s core the continuation of the 2s → np strengths (sum rules to 10⁻¹⁹) has exactly 1/8 of the 1s tail, as |ψ(0)|² does.
- In a two-electron atom the same tail is fixed by |Ψ(0, r₂)|² and the nuclear cusp. The outer electron enters the tail only at relative order (energy shifts)/w. So the term is
  **E₇.₅ = (2Z²a_c/(3π²)) α^{1/2} ⟨4πδ³(r₁) r₁₂^{−1/2}⟩ α⁷m**, with the correlated wave function (r₁₂ = r₂ at r₁ = 0). This is N1's operator. A note on the prefactor: the task entry and N1's NOTES (section 6, item 2a) print 4Z⁵a_c/(3π²) in front of the two-electron bracket. That prefactor belongs to the frozen-core form, where it multiplies the outer electron's own ⟨r₂^{−1/2}⟩ (RV2's form; ⟨4πδ³(r₁) f(r₂)⟩ → 2Z³⟨f⟩ per electron label). With the two-electron bracket the prefactor is 2Z²a_c/(3π²), which follows from N1's normalization E = (2Z/(3π²))⟨4πδ³(r₁)F/r₂⟩ and F → a_c√s. The numbers below use it.
  - Values (Ω = 10): ⟨4πδ³(r₁) r₂^{−1/2}⟩ = 8.567 98 (2³S) and 8.020 78 (2³P), so E₇.₅ = **−5.717 and −5.352 α⁷m**. The full remainders are 0.638 and 0.636 of these.
  - The series beyond it converges slowly: its terms go in steps of √s with coefficients that carry the photoeffect's πZ/k. That is why the whole function is needed.
- **Would standard NRQED with a scale mα^{1/2} produce it?** (*judgment*; no NRQED derivation in code)
  - The term is made by a core electron with kinetic energy near the photon energy mα, so with momentum p ~ mα^{1/2}. It gets that momentum from two Coulomb exchanges with the nucleus (one in the amplitude, one in its conjugate), which gives the factor Z²|ψ(0)|². Counting powers for this region gives (Zα)²|ψ(0)|² (mω)^{−3/2}/ω, a factor Zα^{1/2} below the α⁷ three-body term. That matches.
  - The usual bookkeeping has three photon regions (k ~ mα², mα, m) with electron momenta ~ mα in the first two. In the middle region it expands the electron propagator in (H − E)/k. That expansion gives ⟨p(H − E)²p⟩/k³ at the next order. The divergence is a power, not a logarithm, so dimensional regularization sets it to zero and nothing signals a missing region. An expansion organized in whole powers of α and logarithms therefore does not see this term.
  - So: yes, NRQED produces it once the region (k ~ mα, p ~ mα^{1/2}) is added; no, the published α⁷ theory and its α⁸ estimate do not contain it. For one electron there is no such term: the electron's own photon is re-absorbed within a distance 1/p, so nothing pins k at mα. From memory, not checked against a source: the analogous √ term of the one-electron low-energy part is what joins onto the known (Zα)⁵ term A₅₀ at k ~ m.

## 6. Step 2: the formulation, and what the stress test says

**Formulation chosen: imaginary-frequency (Casimir–Polder) form, matched by excitation energy.**

- The complete two-electron expression is E = −(1/2π)∫dξ ξ⁻² ⟨Ψ| F†(ξ) (resolvent at E₀ ± iξ) F(ξ) |Ψ⟩ summed over both electrons as the responding one, where F is the retarded field of electron 1's current at electron 2 (the full dyadic G(ξ/c, r₂ − r₁), no multipole expansion, Coulomb–Coulomb part removed), Ψ is the antisymmetrized correlated state and the resolvent is the two-electron one. Exchange is then automatic.
- Section 3 shows that this expression has two parts of very different character.
  - **High excitations** (w ≳ 10 Z² hartree; 87% of the remainder): formed at the nucleus, so they need only Ψ(0, r₂) and the Coulomb problem of charge Z. N1's formula with the correlated contact weight is this part. Its corrections are of relative order (energy shifts)/w, (1/(k r₂))² and α/r₂.
  - **Low excitations** (w ≲ 10 Z² hartree; 13%, of which core-sized ones 3%): here the true two-electron response can differ from the frozen-core one by a sizeable fraction. This is the only place where a two-electron computation is needed, and it needs no extreme basis functions, because the difference between the true and the model response falls off quickly with w.
- Why not NRQED with split photon regions: the function is needed to all orders in s = Z²αr₂ (section 5), and the region split is exactly what loses the half power.

**A stress test of the first part** (`n6_spectral.py`, part E; *estimates*). Replace the 1s core by a hydrogenic 2s core: four times less bound, four times larger, a different bound spectrum. Per unit density at the nucleus, the remainder changes by:

| s | 0.001 | 0.01 | 0.03 | 0.06 | 0.1 | 0.2 | 0.4 |
|---|---|---|---|---|---|---|---|
| r₂ for a He⁺ core (a.u.) | 0.03 | 0.34 | 1.0 | 2.1 | 3.4 | 6.9 | 13.7 |
| 2s / 1s | 0.9981 | 0.9946 | 0.9914 | 0.9887 | 0.9865 | 0.9831 | 0.9794 |

- So a wholesale change of the core state moves the remainder by 0.9–1.4% in the n = 2 range. In helium the core is a 1s orbital that the outer electron perturbs slightly. Sizes (`n6_sizes.py`; beyond the constant 1/r₂ that all compact core states share): at r₂ = 1 a.u. the 1s level moves by 0.055 hartree from penetration (exact, first order) and 0.14 hartree from polarization (leading term, which overestimates there), together 13% of He⁺'s 1s–2s difference of 1.5 hartree; at r₂ = 2 a.u. 0.6% of it; at 4 a.u. 0.04%. Scaling the 2s test by these fractions, and with only 11–14% of the remainder from r₂ < 2 a.u., the effect on the averages is below 0.1% (*judgment*; the linear scaling is a guess).
- This test covers the core's spectrum in the dipole form. It does not cover multipoles (section 4), the outer electron's own motion (N1's sizes: 0.03 α⁷m together), or the low-excitation part's exchange.

**Not done:** the two-electron computation of the low-excitation part, and the key check of the task: that the expression, expanded in α with the same wave functions, gives the published α⁶ retardation terms and the α⁷ three-body term. N1 and N1c did that check for the frozen core only.

## 7. Step 4: the result so far

| | 2³S | 2³P |
|---|---|---|
| remainder beyond α⁷, N1's form (reproduced here by a third code path) | −3.6465 | −3.4026 |
| + terms of order r₁² (section 4: quadrupole +0.005 computed; dipole-operator correction +0.005 under an assumption) | about +0.010 → **−3.637** | about +0.010 → **−3.392** |
| anomaly (A1, RV2; not re-derived) | −3.505(384) | −3.25 to −3.65 |

**Model uncertainty** (*judgment*, in α⁷m; "computed" means a number of this run or of N1):

| Source | N1's size, 2³S / 2³P | after run 1 | basis |
|---|---|---|---|
| multipoles beyond dipole | 0.35 / 0.37 (upper size) | a shift of +0.010, ± 0.01 | computed for the quadrupole (frozen core, model weight); the dipole-operator correction under an assumption; octupole sized |
| the core's spectrum changed by the outer electron (penetration, polarization, correlation) | 0.03 / 0.05 (penetration only) | ± 0.01 | computed stress test: 0.9–1.4% for replacing 1s by 2s; helium's change is far smaller |
| exchange inside the response | 0.21 / 0.11 (law guessed) | ± 0.03 | not computed. Only core-sized excitations overlap the outer orbital; excitations below 2 Z² hartree carry 2.8% of the remainder (0.10 α⁷m) |
| the outer electron's motion: binding, p·A twice, recoil | 0.015 + 0.009 + 0.004 | ± 0.03 | N1's scaling laws, unchanged |
| relativistic corrections to the core response near w ≈ c/r₂ | not listed | ± 0.03 | relative size w/mc² = α/r₂ at x = 1 (0.2–0.7%), times a few |
| numerical | 5 × 10⁻⁶ / 1.5 × 10⁻⁵ | the same | three code paths agree |
| **sum of magnitudes** | **0.62 / 0.56** | **about 0.1** | |

- **u_model ≈ 0.1 α⁷m** (*judgment*), down from N1's 0.6. It is below the 0.25 the task asks for. It becomes a tested number only when step 2's low-excitation part is computed and a blind checker has repeated this run.
- With it, 2³S is −3.64 ± 0.10 (model) against the anomaly's −3.505 ± 0.384: 0.13 apart, or 0.3σ. 2³P is −3.39 ± 0.10 against −3.25 (2³P₀ with the 2024 frequency) to −3.65(13) (A1). The comparison is now limited by the anomaly's own error bar, not by the model. A model error of 0.6 could have hidden a mismatch of 1 α⁷m; this one cannot. So at n = 2 the lead passes a test it could have failed (*judgment*, with the two conditions above).
- What this does not cover: QED effects outside this mechanism (other α⁸ terms; the published α⁸ estimate for 2³S is +0.158(52) MHz = +1.16(38) α⁷m, which is where the anomaly's error bar comes from, A1), and the 3D conflict (RV2, RV3), which nothing here changes: the 3D shift comes from r₂ = 4–13 a.u., where the model was never in doubt.

- Independent evidence still to come: N2b will compare N1's function with the all-order data of helium-like ions at 1/Z¹ (Z = 10–40). N2's first look (TASKS.md, N2 run 7) found the α⁷ constant computed from the published theory (0.5424) within 1.1% of the one the data imply once RV1's model, scaled by 1.1, is subtracted (0.5366).

## 8. Next runs

1. **Step 2, the low-excitation part.** For core excitations below about 10 Z² hartree, compute the two-electron response with the full couplings and exchange, and subtract the frozen-core one. Suggested route: p-wave (for 2³S) pseudo-states of the two-electron Hamiltonian in the project's Hylleraas basis (`helium/wavefunctions/pstate.py` has the ³P symmetry), as in a Bethe-logarithm calculation but only up to moderate energies; fold each pseudo-state with ρ, the part of g beyond α⁷ (section 2), and compare with the 1s strengths times the contact weight. Expect a change of the remainder below 1% (*judgment*).
   - Only ρ is needed: the α⁴ to α⁷ terms of the published theory already use the true two-electron operators.
   - ρ depends on r₁₂ through x = w r₁₂/c, so the fold is not "strength times a number": it needs matrix elements of functions of r₁₂ between Ψ and the pseudo-states. The series of ρ in x converges for every x (B is an entire function plus ln x times an entire function), and for w below 10 Z² hartree at n = 2 distances x is below about 1. So a modest number of powers r₁₂ⁿ and r₁₂ⁿ ln r₁₂ should do; check the convergence in code.
   - The excitations below 10 Z² hartree carry 0.47 α⁷m of the remainder in the frozen-core form, those below 2 Z² hartree 0.10. The correction is the relative change of that part.
2. **The α-expansion check of step 2**: identify, in Pachucki 2006's operator list (task S3b) and PYP21's E_exch, the operators that the three classes T, SS and CT give at α⁶ and α⁷ with full couplings, and show the expansion reproduces them with the same wave functions.
3. **The rest of step 1**: derive the frequency dependence of the dipole operator's retardation correction (section 4 assumed κ = 1/10 at every frequency); re-derive the quadrupole formula class by class from time orderings; find a published value for the quadrupole far zone, 91/(16π), to compare with. Octupole and penetration (r₁ > r₂) matter only for the core-sized excitations; a partial-wave evaluation with the exact radial Green's function would settle both. Low priority given sections 3 and 4.
4. **Then**: the claim for the final numbers, and the blind checker task **N6c** in TASKS.md (suggested content: rebuild the per-excitation function and the spectral split from N1's formula alone; recompute the quadrupole kernel, its sum rules and its remainder; redo the 2s test).

## 9. Files

| File | Content |
|---|---|
| `n6_weights.py`, `n6_weights.json` | the δ³(r₁) radial weights of 2³S and 2³P (Ω = 8, 10), dumped once from `helium/wavefunctions/states.py` (75 s) |
| `n6_spectral.py`, `_output.txt`, `.json` | parts A–E: the per-excitation function (exact), the rebuild of N1's function, the half-power coefficient from the tail, the split by excitation energy, the 2s stress test (about 1.5 min) |
| `n6_quadrupole.py`, `_output.txt`, `.json` | step 1: the E2 kernel (exact), sum rules (exact), the 1s quadrupole response, the α expansion of the E2 term and its remainder, averages |
| `n6_sizes.py`, `_output.txt` | two sizes quoted in section 6: how far a static outer electron moves the He⁺ 1s level (seconds) |
| `n6_quadrupole_farzone.py`, `_output.txt`, `.json` | the far zone of the quadrupole term (exact), with the dipole's Kelsey–Spruch term as a check (seconds) |
| `tests/test_n6_spectral.py`, `tests/test_n6_quadrupole.py` | check the committed numbers and recompute a few |

## 10. Run 2: step 2 — the low-excitation end from the two-electron wave functions (`n6_lowenergy.py`), and the key check at α⁶ for class T (`n6_alpha6.py`)

Run 2 on 2026-12-15 by claude-fable-5-2 at max effort (GitHub Actions). Exploratory (D-010). This section adds to sections 6–8; where it gives a newer number, it says so.

**What was open.** Section 6 split the problem by excitation energy. High core excitations need only the density at the nucleus. For low ones (13% of the remainder, of which core-sized ones 3%) the true two-electron response can differ from the frozen-core model. Section 7 carried two sized entries for that: "core spectrum" ±0.01 and "exchange inside the response" ±0.03.

**The idea.** Per excitation, the part beyond α⁷ starts with a term that does not depend on the distance: ρ(x) = −(2π/3)x + …, which is the energy −(2/3)α⁶ f w³ hartree = −(2/3)α f w³ α⁷m (*exact*, part A: the u⁶ coefficient 4/3 of b and the finite part (π/2)w³ of the frequency integral). It comes from photons of wavelength c/w, far longer than the atom. For such photons no multipole expansion, no static outer electron and no frozen core is needed: the sum over the spectrum is a ground-state expectation value,

Σ f w³ = (2/3)⟨p(H − E)²p⟩ = (2/3)⟨|∇V|²⟩.

- This sum diverges at the nucleus (⟨r⁻⁴⟩; that is the half-integer term of section 5). N1's model has the same divergence with the same coefficient, because it is weighted with the true density at the nucleus, and the next term of the tail is fixed by the nuclear cusp. So the **difference** between the true atom and the model is finite:

  D₃ = (2/3)[ Z²·4π∫₀^∞ dr (n(r) − n(0)e^{−2Zr})/r² + 2⟨r₁₂⁻⁴⟩ − 4Z⟨r̂₁·r̂₁₂/(r₁²r₁₂²)⟩ ], and ΔE = −(2/3) α D₃ (α⁷m).

  Here n(r) is the spherically averaged density of both electrons, from the correlated, antisymmetrized wave function.
- The first term is the change of the response by everything the model leaves out near the core: the outer electron's own density there (the model treats it as 1s-like), penetration and polarization. The last two are the electron–electron force inside the response; they are H3's Q10 and Q18. Exchange and correlation are in the wave function. The outer electron's own current (N1's "outer p·A twice") is included: the sum runs over both electrons.
- Class split (*exact*, part A): of the distance-independent term, class T carries 31/32 and class CT 1/32. The same split of the kernel gives N1's 1/4 at α⁶ and 8/88 of the α⁷ logarithm. The two-electron form above is class T's (one electron's current twice, the other's seagull, both labelings). For the CT part the same operator is used; with 1/32 of a 0.003 effect, that is an error below 10⁻⁴ α⁷m.
- The closure identity Σ f w³ = (2/3)⟨|∇V|²⟩ is the standard one ([H, p] = i∇V); it is not derived in code, but part B checks its consequence numerically. The gradient algebra for V = −Z/r₁ − Z/r₂ + 1/r₁₂ is checked with SymPy (part A).

**Check on a solvable case** (part B; *exact* value, *estimate* for the sums). For a hydrogenic 2s orbital against 1s, D₃ = (1/3)(5/4 − 2 ln 2) from the density integral (SymPy), so 8D₃ = −0.363 451 629 653 per unit 1s density at the nucleus. The exact oscillator strengths of run 1 give for Σ[8f(2s) − f(1s)]w³ the partial sums −0.3318, −0.3531, −0.3601, −0.3624, −0.3631 up to w = 10³ … 10⁷, and −0.363 451 629 652 extrapolated: agreement to 7 × 10⁻¹³. Each sum alone is 7552 at w = 10⁷.

**How good is the leading order at n = 2 distances?** Run 1's 2s stress test (section 6) is the full fold for the same pair of spectra. Full difference over leading-order form:

| s | 0.001 | 0.01 | 0.03 | 0.06 | 0.1 | 0.2 | 0.4 |
|---|---|---|---|---|---|---|---|
| ratio | 0.88 | 0.71 | 0.59 | 0.51 | 0.44 | 0.36 | 0.27 |

So the leading order has the right sign and overestimates the size, by a factor 1.7 to 2.8 for r₂ = 1–7 a.u. The reason: the difference of two spectra falls off slowly (w^{−9/2} against w^{−7/2}), and the full function cuts it off above w = c/r₂.

**Helium** (part C; *estimates*, double precision; Ω = 10, with Ω = 6 and 8 for convergence):

| | 2³S | 2³P |
|---|---|---|
| density of both electrons at the nucleus, n(0) | 2.640 710 | 2.517 722 |
| core term Z²·4π∫(n − n(0)e^{−2Zr})/r² | −1.0068 | +0.6483 |
| … from r < 0.1 / 0.1–0.5 / 0.5–1.5 / 1.5–4 / > 4 a.u. | −0.312 / −0.575 / −0.161 / +0.038 / +0.003 | +0.127 / +0.294 / +0.179 / +0.047 / +0.003 |
| electron–electron force terms 2Q10 − 4Z·Q18 | −0.0375 | −0.1556 |
| D₃ (hartree³) | −0.6962 | +0.3285 |
| **ΔE at leading order, −(2/3)αD₃ (α⁷m)** | **+0.0034** | **−0.0016** |
| change Ω 8 → 10 | −2 × 10⁻⁵ | −9 × 10⁻⁵ |
| scaled by the 2s ratio at s = 0.03–0.2 (*judgment*) | +0.0012 to +0.0020 | −0.0006 to −0.0010 |

- Quadrature checks: the same grid reproduces the exact norm and ⟨1/r₁⟩ to 10⁻¹³ or better. The variational wave functions miss the nuclear cusp by 2–4 × 10⁻⁶; that leaves a spurious logarithm worth about 10⁻⁵ α⁷m.
- What the signs mean. In 2³S the outer electron has density at the nucleus (0.094 of the 2.641). The model gives it the response of a 1s electron; in truth it is a loosely bound 2s-like electron. A He⁺-like 2s orbital with that density would give −1.29 for the core term (computed in the test); the wave function gives −1.01. In 2³P the outer electron has no density at the nucleus, and its density near the core adds a positive term.
- Another diagram class, for information: one current from each electron, the seagull on either one (a radiative correction to one-photon exchange, not part of T, SS or CT). At the same order it gives +0.000 03 (2³S) and +0.000 34 (2³P) per seagull electron. Adding it to the T-class terms gives the total-momentum form, where the electron–electron force cancels: a check of the algebra.

**What this settles, and what it does not.**
- The two sized entries of section 7 are replaced by a computed number: **+0.003 (2³S) and −0.002 (2³P) α⁷m at leading order, and about half of that after the cut-off** (*judgment* for the half). N1's size for exchange inside the potential was 0.21 and 0.11.
- It is the leading term in x = w r₁₂/c only. The next terms weight the difference of the spectra with w⁴r₁₂ ln and higher. For every single excitation the full function is below its leading term: ρ(x)/(−(2π/3)x) falls steadily from 1 to 0 (0.88 at x = 0.1, 0.55 at x = 1, 0.18 at x = 10; checked numerically in the test for x = 10⁻⁴ to 10⁴). So I take the leading-order size as the uncertainty of this entry: ±0.004 (*judgment*; not a bound, because the difference of the spectra could change sign).
- The α-expansion key check of step 2: see the next block.

**The key check at α⁶ for class T** (`n6_alpha6.py`; *estimates*, Ω = 8). The task asks that the two-electron expression, expanded in α, give the published operators with the same wave functions, and that its large-distance part match N1's potential.

- With full couplings, class T at order α⁶ is the energy of one electron in the instantaneous transverse field of the other's current: H = (α⁴/8) Σ_{a≠b} p_a^i [(δ^{ij} + 3 r̂^i r̂^j)/r₁₂²] p_a^j hartree. The kernel algebra is checked with SymPy, and so is the operator ordering: the field kernel is divergence-free, so the square of the field is the Hermitian form p^j(XX)^{jk}p^k that the script evaluates. Its frozen-core limit is Z²α⁴/(4R²), which is N1's class-T share (3/4) of the α⁶ term (P-054(c)).
- Source for the operator (lead's transcription, no blind check): K. Pachucki, Phys. Rev. A 71, 012503 (2005), arXiv:physics/0411168v1, LaTeX equations labelled `52` (the static transverse field, e𝒜_a^i = Σ_{b≠a}(α/(2r_ab))(δ^{ij} + r_ab^i r_ab^j/r_ab²)p_b^j/m plus a spin term) and `57` (δH₆ = Σ_a (e²/(2m²))𝒜_a², printed so; the coupling in `56` is (e²/(2m))A²). The operator used here is its orbital, spin-independent part; the spin term of 𝒜 is not included. The final formula of Pachucki 2006 (arXiv:physics/0610122v3, label `08`) is algebraically transformed and does not show this term. The first part of the operator is the tabulated Q23 = p₁ r₁₂⁻² p₁. The script gives 0.243 753 6 (2³S) and 0.279 230 5 (2³P), against PYP21's Table 4 values 0.243 754 and 0.279 229 and H5's 0.243 753 6 and 0.279 229 5.
- The expectation value is split by which electron carries the current: the one nearer the nucleus ("core current", the class N1 computed) or the farther one ("outer current", the mirrored class, which N1 sized). Two independent quadratures agree to five digits. In units of α⁴ hartree:

| | 2³S | 2³P |
|---|---|---|
| two-electron operator, core current | 0.109 88 | 0.106 77 |
| two-electron operator, outer current | 0.015 38 | 0.022 24 |
| N1's class T in the contact-weight form, ⟨4πδ³(r₁)/r₂²⟩/(8Z) | 0.100 93 | 0.102 17 |

- By distance R of the farther electron from the nucleus, core current over N1's model:

| R (a.u.) | 1 | 1.5 | 2 | 3 | 4 | 6 | 10 |
|---|---|---|---|---|---|---|---|
| 2³S | 1.376 | 1.186 | 1.092 | 1.029 | 1.013 | 1.005 | 1.002 |
| 2³P | 1.094 | 1.038 | 1.026 | 1.017 | 1.011 | 1.005 | 1.002 |

- **The large-distance part matches N1's potential.** The excess falls off as 0.19/R² for both states at 6–10 a.u. That is the size of a multipole correction (⟨r₁²⟩/4 = 0.1875 for He⁺; the coefficient is read off the numbers, not derived).
- **In the overlap region the α⁶ operator and the model differ by 9% at 2 a.u. and 38% at 1 a.u. (2³S).** At α⁶ every excitation that matters is core-sized, so this is the full multipole and penetration error of the dipole form. In the remainder beyond α⁷ only a few percent of the weight is core-sized (section 3), which is why the computed quadrupole term is 0.1–0.8% there (section 4): between 1/14 and 1/46 of the α⁶ numbers at the same distance. The two are consistent. A sizing with these numbers (*judgment*: every excitation below 5 Z² hartree taken as core-sized, weighted with the remainder by region) gives 0.008 (2³S) and 0.003 (2³P) α⁷m, against the computed order-r₁² terms of about +0.010. It supports ±0.01 for multipoles; it does not by itself prove it.
- The outer current adds 5–14% at α⁶ (the outer electron's own kinetic energy). In the remainder this class is weighted with w³ and the outer electron's excitation energies are small; at leading order it is inside D₃ above.
- **Class CT at α⁶ (a quarter of N1's α⁶ term): the limit is confirmed, the comparison by distance is half done.** (This bullet first said class CT was not evaluated; the part below was added at the end of run 2.) Its published counterpart is the retardation correction to one-photon exchange, δH_A in the same paper (label `69`), which has four commutator terms. The first is −(1/8)∇_aV·K·∇_bV with K^{ij} = (r^i r^j − 3δ^{ij}r²)/r. Take the nuclear force on one electron and the pair's Coulomb force on the other: since K^{ij}r^j/r³ = −2r^i/r² (SymPy), this piece is (Z/4)(r⃗₁/r₁³ − r⃗₂/r₂³)·r⃗/r², a term of the published helium formula (arXiv:physics/0610122v3, label `08`) with expectation value (Z/2)·Q19. For a frozen 1s core it is Z²/(12R²), N1's class-CT term (SymPy). Numbers (`n6_alpha6.py`, Ω = 8, *estimates*):

  | | 2³S | 2³P |
  |---|---|---|
  | Q19 from this quadrature | 0.054 634 9 | 0.075 372 7 |
  | Q19, H5 (Ω = 18); PYP21 Table 4 | 0.054 634 9; 0.054 635 | 0.075 372 7; 0.075 373 |
  | nuclear force on the nearer electron | 0.038 20 | 0.053 23 |
  | nuclear force on the farther electron | 0.016 43 | 0.022 15 |
  | N1's class CT, ⟨4πδ³(r₁)/r₂²⟩/(24Z) | 0.033 64 | 0.034 06 |
  | nearer over model at R = 1, 2, 4, 6, 10, 14 a.u. | 0.81, 1.17, 1.19, 1.14, 1.08, 1.056 | 2.14, 1.65, 1.23, 1.14, 1.08, 1.055 |

  The approach to the model is slow, like 1 + 3/(4R), because the outer electron polarizes the core. SymPy derives this from zero mean force on the core electron at a fixed position of the outer one: nearer/model → 1 + 3/(Z²R), farther/model → 3/(ZR). The numbers follow: (ratio − 1)·R = 0.77–0.82 at R = 6–14 a.u. (limit 0.75), and 1.487–1.498 (limit 1.5). The same SymPy block shows that these 1/R³ terms cancel against the two pieces of that term **not evaluated here**: (nuclear force)×(nuclear force) and (pair force)×(pair force), the second being −1/(4r³), which needs its regularized form. (Run 3: that last clause was wrong for triplet states. Their wave functions vanish where the electrons meet, so ⟨1/r³⟩ is an ordinary integral; section 11.) So a comparison by distance as clean as class T's needs those two pieces. The three other terms of δH_A are not analysed.
- **At α⁷ the check holds by construction:** per excitation the α⁷ term is (22/15) f w²[ln 2x + γ − 193/165], and Σ f w² over the true two-electron spectrum is (1/3)⟨∇₁²V⟩ = (4π/3)⟨Zδ³(r₁) − δ³(r₁₂)⟩. The second delta vanishes on triplet states, so the operator is the contact operator that N1 and N1c evaluated with these wave functions (Q3 and Q52), and that X1 identified with the published three-body term. This is the standard double-commutator sum rule; it is not derived in code here.
- So the key check is **partly done**: class T at α⁶ behaves as it must (match at large distance, a multipole-sized difference in the overlap region), and the α⁷ term is exact. It is not the check the task describes, because run 1 chose a matched formulation and not one two-electron expression valid at every excitation energy. What replaces the all-orders expression is: the contact form for high excitations, D₃ for the low end, and the multipole terms in between.

**Result after run 2** (α⁷m; this replaces the table rows of section 7 that it repeats):

| | 2³S | 2³P |
|---|---|---|
| N1's form | −3.6465 | −3.4026 |
| + order-r₁² terms (section 4) | +0.010 | +0.010 |
| + low-excitation two-electron correction (this section; half the leading order) | +0.002 | −0.001 |
| **remainder beyond α⁷** | **−3.63** | **−3.39** |
| anomaly (A1, RV2; not re-derived) | −3.505(384) | −3.25 to −3.65 |

Budget (*judgment*): multipoles ±0.01; low excitations, two-electron ±0.004 (was ±0.01 and ±0.03); the outer electron's motion at high excitations ±0.03 (N1's laws; at low excitations it is now computed); relativistic corrections to the core response ±0.03. Sum of magnitudes 0.074. I keep **±0.10** as the stated model uncertainty until a blind checker has repeated runs 1 and 2. So 2³S is −3.63 ± 0.10 against −3.505 ± 0.384 (0.3σ), and the comparison stays limited by the anomaly's own error bar. No step so far shows that the lead cannot hold.

**Next, in this order.**
1. Finish the key check for class CT at α⁶: evaluate by distance the two remaining pieces of the first term of δH_A (arXiv:physics/0411168v1, label `69`), (nuclear force)×(nuclear force) and (pair force)×(pair force), and settle in code what its three other terms correspond to in N1's model. (This item first asked for class CT as a whole; the main piece is done above.)
2. The two sized entries that now dominate the budget: the outer electron's motion at high excitations, and the relativistic correction to the core response near w ≈ c/r₂.
3. The rest of step 1, as in section 8, item 3.
4. Then the final claim and the blind checker task N6c. Suggested content: section 8, item 4, plus this section's density integral with its 2s check, and the α⁶ class-T profile, from the wave functions alone.

**Files added in run 2.** `n6_lowenergy.py` with `_output.txt` and `.json` (about 2 minutes); `n6_alpha6.py` with `_output.txt` and `.json` (about 2 minutes); `tests/test_n6_lowenergy.py` and `tests/test_n6_alpha6.py` (exact parts, committed numbers, one recomputation each).

## 11. Run 3: class CT at α⁶ completed (`n6_alpha6_ct.py`), the state of the key check, and the final result

Run 3 on 2026-12-15 by claude-fable-5-2 at max effort (GitHub Actions). Exploratory (D-010). Numbers are estimates.

**What was open.** Section 10 compared one piece of the published class-CT operator with N1's model and found that it approaches the model only slowly, like 1 + 3/(4R). Two pieces of the same term were missing, and the three other terms of the operator had not been looked at.

**The whole first term.** The published operator is δH_A of arXiv:physics/0411168v1 (LaTeX label `69`). It has four terms. The first is −(1/8)∇_aV·K·∇_bV with K^{ij} = (r^i r^j − 3δ^{ij}r²)/r. With V = −Z/r₁ − Z/r₂ + 1/r it is a sum of four pieces (*exact*: checked against SymPy's own gradients at three rational points), and all of them are tabulated expectation values. In α⁴ hartree, Ω = 8:

| Piece | Operator | Tabulated as | 2³S | 2³P |
|---|---|---|---|---|
| nuclear force on the nearer electron × pair force | (Z/4) r⃗₁·r⃗/(r₁³r²), electron 1 nearer | part of (Z/2)·Q19 | +0.038 20 | +0.053 23 |
| nuclear force on the farther electron × pair force | the same, electron 1 farther | part of (Z/2)·Q19 | +0.016 43 | +0.022 15 |
| nuclear force × nuclear force | −(Z²/8) r₁^i r₂^j K^{ij}/(r₁³r₂³) | −(Z²/8)·Q20 | −0.013 54 | −0.045 19 |
| pair force × pair force | −1/(4r³) | −(1/4)·Q9 | −0.009 72 | −0.011 98 |
| **whole first term** | | | **+0.031 38** | **+0.018 20** |
| N1's class CT, ⟨4πδ³(r₁)/r₂²⟩/(24Z) | | | 0.033 64 | 0.034 06 |

- The quadrature gives Q19, Q20 and Q9 as 0.054 634 9, 0.027 082 4, 0.038 861 5 (2³S) and 0.075 372 7, 0.090 381 0, 0.047 927 1 (2³P). PYP21 Table 4 prints 0.054 635, 0.027 082, 0.038 861 and 0.075 373, 0.090 381, 0.047 927; our own larger-basis values (H5 for Q19 and Q20, H3 for Q9) agree to the digits shown.
- A correction to section 10: it said −1/(4r³) "needs its regularized form". Not for triplet states. Their wave functions vanish where the electrons meet, so ⟨1/r³⟩ is an ordinary integral; it is Q9 of the published table.

**Exact statement** (SymPy, part A2). Take a core in a spherical state and the other electron far away, at R. Then the whole term is Z²/(12R²), N1's class-CT term, with no 1/R³ term. Reason: the mean force on the core electron is zero. What survives is the correlation of the nuclear force with the change of K·∇_bV across the core, −(1/8)(Z/3)⟨1/r_a⟩ ∂_i[K^{ij}∇_b^jV] = Z²/(12R²) for a 1s core. So the 1/R³ tails that section 10 found in single pieces cancel in the sum. (The mean force is zero exactly on average. At a fixed position of the outer electron it is zero up to terms with the outer electron's motion; the numbers below show no 1/R³ term.)

**By distance.** Whole first term over N1's model, as densities in the distance R of the farther electron from the nucleus:

| R (a.u.) | 1 | 1.5 | 2 | 3 | 4 | 6 | 8 | 10 | 14 |
|---|---|---|---|---|---|---|---|---|---|
| 2³S | 0.697 | 0.877 | 0.947 | 0.978 | 0.982 | 0.988 | 0.993 | 0.9955 | 0.998 |
| 2³P | −0.195 | 0.237 | 0.562 | 0.860 | 0.949 | 0.987 | 0.994 | 0.9964 | 0.999 |

- **The large-distance part matches N1's potential**, to 0.5% at 10 a.u. The difference falls like −0.4/R²: (ratio − 1)·R² is −0.42, −0.45, −0.45 for 2³S and −0.46, −0.39, −0.36 for 2³P at 6, 8, 10 a.u. That is the size of a multipole correction, as for class T (+0.19/R², section 10).
- **In the overlap region the two differ, far more for 2³P.** At 2 a.u. the published term is 5% (2³S) and 44% (2³P) below the model. For 2³P it is negative inside about 1.3 a.u. In total it is 0.93 (2³S) and 0.53 (2³P) of the model's value. The cause is the three pieces the model does not have: the nucleus pulling on the farther electron, and the pair force acting twice. For 2³P the nuclear × nuclear piece alone is −0.045.
- This concerns α⁶, where the published theory has the exact operator. It changes no published number.

**What it means for the remainder beyond α⁷** (`n6_ct_split.py`; the split is computed, the conclusion is a *judgment*).
- Class CT's own part of the remainder, computed: per excitation the class has the closed-form function g_CT(x) = x⁻⁴[6 + 6G(x) + 2(3 − x²)F(x)/x − 3π/x] (F, G: the auxiliary sine and cosine integral functions of section 2). Its series gives N1's class-CT limits, π/(2x³) − 2/(3x²) + π/(8x) + (2/15)[ln x + γ − 23/15], then −(π/48)x; at large x it tends to 4/x⁴ (*exact*, SymPy; the closed form agrees with quadrature of its definition to 2 × 10⁻²⁴). Folded with the H(1s) spectrum and the contact weights: **−0.2206 α⁷m (2³S) and −0.2060 (2³P), 6.05% of each remainder**. The same code returns the totals −3.646 486 and −3.402 550, and classes T and SS give −3.4259 for 2³S, which is N1's value for RV1's model (−3.426).
- Where it comes from: core excitations below 2 / 10 / 100 Z² hartree carry 1.6% / 8.1% / 32% of class CT's part (the whole remainder: 2.8% / 13% / 42%). So the excitations below 10 Z² hartree (40 hartree) carry only **−0.018 α⁷m (2³S) and −0.017 (2³P)** of it.
- The pieces outside the model come from the motion of the farther electron and from the core as a whole, so from excitation energies of a few hartree. Even if the model's class CT were wrong by the full α⁶ mismatch for every excitation below 40 hartree, the error would be 0.07 × 0.018 = 0.001 (2³S) and 0.47 × 0.017 = 0.008 (2³P).
- A second sizing, from the kernel: per excitation, class CT's first term beyond α⁷ is x²/6 times its α⁶ term, with x = wRα (1/4 of the α⁶ term, 1/32 of the next). Weighting the α⁶ mismatch at each R with that factor gives 0.0002 to 0.003 α⁷m for 2³S and 0.001 to 0.013 for 2³P, for w between 4 and 16 hartree.
- Computed in run 2: the cross term of the two electrons' currents at the same order is 0.000 03 (2³S) and 0.000 34 (2³P) α⁷m (section 10).
- New budget entry, "class-CT pieces outside the model": ±0.003 (2³S) and ±0.013 (2³P). It cannot exceed 0.018 unless high excitations are affected too.
- Caught by a check: I first wrote that class CT has no α⁵ term, because its kernel has no u³ term. The series check failed. The α⁵ term comes from a moment of the kernel, and is −2/(3x²), as in N1's table.

**A published coefficient for the far zone** (`n6_ct_split.py`, part A5; *exact*). (Written by run 3 and lost with its last edit; restored by run 4 from run 3's transcript, `runs/transcripts/gha-49503941075.md`, step 144. Run 4 re-read the equation in the arXiv source, arXiv:1007.1440v1, file `jfbabbcas.tex`, lines 721–725, and re-ran part A5: same output.)
- Step 1 asks for the known retarded form of the quadrupole term at large r₂. Run 1 derived 91/(16π) and had no source for it. A literature search in run 3 found none either. (A sub-agent of run 3 searched; run 3 re-read the one equation it quotes in the arXiv source.) The likely sources, Feinberg and Sucher 1983 and Au 1985, could not be read.
- What the search did find is the dipole's next far-zone term. It is printed in arXiv:1007.1440v1 (LaTeX label `ion-asymp`, credited there to Feinberg and Sucher 1983): U(r) ~ −(1/2)e²α_e r⁻⁴ + (11/(4π))ƛ_C e²α_e/r⁵ + (23/(4π))(e²ƛ_C/a₀²)γ(0)/r⁷.
- N1's kernel gives the same numbers. Per excitation g → (11/4)/x⁴ − (3π/2)/x⁵ + (23/4)/x⁶, with 23/4 = ∫₀^∞(b(u) + 3)du (SymPy; checked numerically at x = 400). So the energy is (11/(4π))αS(−2)/R⁵ − (3/2)S(−3)/R⁶ + (23/(4π))S(−4)/(αR⁷). The middle term has no α; it belongs to the nonretarded series (N1c's −3β/R⁶).
- The last term equals the printed one if γ(0) is the coefficient of k² in the core's polarizability, α_d(k) = α_d(0) + γ(0)k² with k = ω/c, so γ(0) = S(−4)/α² in atomic units. That is a reading: the paper does not define γ(0) (run 4 checked the source: γ appears only in this equation and in two lines of the discussion after it).
- This checks the dipole kernel one order further against print. It does not check the quadrupole coefficient.

**The three other terms of δH_A** (part A3, by structure).
- Terms 3 and 4 contain [K, p_a²/2m]. That is zero when K is taken at the core's centre, which is the dipole form.
- Terms 2 and 4 contain [p_b²/2m_b, K], proportional to 1/m_b. That is zero for a static outer electron.
- So in N1's model only the first term exists, and the comparison above is complete for the model.
- In the real atom the three terms are corrections at α⁶ for the core's size and the outer electron's motion. **They are not evaluated here.** Term 4 needs second derivatives of the wave function and has contact terms. Expected size at α⁶ (*judgment*): the ratio of the outer electron's energies to the core's, several percent at any distance. In the remainder the same ratio is taken at w ≈ c/r₂ and is below 0.5% (N1's "binding" and "recoil" entries).

**State of the key check.**

| Order | Class | Compared with | Result |
|---|---|---|---|
| α⁶ | T (3/4 of N1's term) | orbital part of δH₆ (label `57`) | matches at large R (+0.19/R²); 9% (2³S) and 3% (2³P) above at 2 a.u. |
| α⁶ | CT (1/4) | first term of δH_A (label `69`), all four pieces | matches at large R (−0.4/R²); 5% and 44% below at 2 a.u. |
| α⁶ | CT | the three other terms of δH_A | zero in the model; not evaluated in the real atom |
| α⁷ | all | the three-body term with −193/165 | exact per excitation in code (section 2); summed over the spectrum by the sum rule Σfw² = (1/3)⟨∇²V⟩ (standard; not derived in code) |

- The check passes in the form "the large-distance part matches N1's potential".
- In the overlap region the model is not the two-electron operator at α⁶. It does not need to be: the published α⁶ theory has the exact operators, and the remainder is carried by excitations that see only the density at the nucleus (sections 3 and 10).
- It is still not the check the task describes, because there is no single two-electron expression here (section 10).

**Final result of N6** (α⁷m):

| | 2³S | 2³P |
|---|---|---|
| N1's form (three code paths) | −3.6465 | −3.4026 |
| + order-r₁² terms (section 4) | +0.010 | +0.010 |
| + low-excitation two-electron correction (section 10) | +0.002 | −0.001 |
| **remainder beyond α⁷** | **−3.63 ± 0.10** | **−3.39 ± 0.10** |
| anomaly (A1, RV2; not re-derived) | −3.505(384) | −3.25 to −3.65 |

Budget (*judgment* unless marked):

| Source | 2³S | 2³P | Basis |
|---|---|---|---|
| multipoles beyond dipole | 0.01 | 0.01 | shift computed (section 4) |
| low excitations, two-electron | 0.004 | 0.004 | computed at leading order (section 10) |
| class-CT pieces outside the model | 0.003 | 0.013 | sized, with the class's low-excitation part computed (this section) |
| the outer electron's motion at high excitations | 0.03 | 0.03 | N1's scaling laws |
| relativistic corrections to the core response | 0.03 | 0.03 | sized (section 7) |
| numerical | 10⁻⁵ | 10⁻⁵ | three code paths |
| **sum** | **0.077** | **0.087** | stated as ±0.10 |

- 2³S is 0.13 from the anomaly's central value: 0.3σ of the anomaly's own error bar. The model uncertainty is a quarter of that error bar, so the comparison is limited by the anomaly, not by the model. The task's aim (below 0.25) is met as a judgment, not as a bound.
- No step shows that the lead cannot hold.
- As before, this does not cover QED effects outside this mechanism, or the 3D conflict (section 7).

**What the result rests on, and what was not done.**
1. There is no single two-electron expression valid at every excitation energy. The result is matched: the contact form for high excitations, D₃ at leading order for the low end, and multipole terms in between.
2. The two largest budget entries (0.03 + 0.03) are sized, not computed.
3. The three other terms of δH_A are not evaluated with the real wave functions.
4. Step 1: the quadrupole formula is not re-derived class by class; κ = 1/10 is assumed at every frequency; the octupole is sized. No published value was found for the quadrupole far zone 91/(16π) (see the paragraph on the far zone above). (Run 4: this sentence replaces a placeholder word that was committed when run 3's last edit was lost.)
5. Two sum rules (Σfw² and Σfw³) are used as standard results. One is checked numerically (section 10). (Run 4: both are now derived in code, section 12.)
6. The operators of arXiv:physics/0411168v1 (labels `52`, `57`, `69`) are my own transcription, with no blind check. The quadratures reproduce four published expectation values (Q9, Q19, Q20, Q23). That checks the pieces, not the paper's coefficients.
7. Step 3's statement about NRQED is a judgment.
8. No blind check yet. Task N6c (TASKS.md) asks for one.

**Files added in run 3.** `n6_alpha6_ct.py` with `_output.txt` and `.json` (about 1 minute); `tests/test_n6_alpha6_ct.py` (5 tests: the exact part, the totals against the tabulated values, the same pieces as run 2, the approach to the model, one recomputed point). `n6_ct_split.py` with `_output.txt` and `.json` (seconds); `tests/test_n6_ct_split.py` (3 tests: the exact part, the per-excitation function, the fold recomputed).

## 12. Run 4: the two sum rules derived in code (`n6_sumrules.py`), and run 3's wrap-up restored

Run 4 on 2026-12-15 by claude-opus-5-5 at max effort (GitHub Actions run 49590120650; DEVIATIONS.md D-012: Fable is at its usage limit). Exploratory (D-010). Everything in this section is *exact* (SymPy).

**What was open.** Runs 1 to 3 used two closure sums over the core electron's dipole excitations as standard results (section 11, item 5): Σfw² gives N1's contact weight, and Σfw³ gives run 2's D₃. Here f_n = (2/3)w_n|⟨n|r⃗₁|0⟩|², w_n = E_n − E₀, over all states of the two-electron Hamiltonian H = −(∇₁² + ∇₂²)/2 + V. CLAUDE.md asks for derivations in code.

**Derivation** (`n6_sumrules.py`, five parts, about 1 second):
- A1. For any potential V(r₁, r₂) and any ψ: [H, x₁] = −∂/∂x₁ and [H, [H, x₁]] = ∂V/∂x₁ (also for the total dipole x₁ + x₂).
- A2. Closure: Σ_n w_n^k|⟨n|X|0⟩|² = ⟨0|X(H − E₀)^kX|0⟩ and (H − E₀)X|0⟩ = [H, X]|0⟩. Checked in exact rational arithmetic, k = 0 to 4, on a 6 × 6 model with rational eigenvectors. This is linear algebra; the model only guards against a slip in the statement.
- A3. Integration by parts, as total-derivative identities for any real ψ and V: Σf = 1 (TRK), Σfw² = (1/3)⟨∇₁²V⟩, Σfw³ = (2/3)⟨|∇₁V|²⟩ (no integration by parts needed for the last).
- A4. For V = −Z/r₁ − Z/r₂ + 1/r₁₂: ∇₁²V = 0 away from r₁ = 0 and r₁ = r₂, and the flux of ∇₁V through a small sphere is 4πZ around the nucleus and −4π around the other electron. So ∇₁²V = 4πZδ³(r₁) − 4πδ³(r₁₂), and **Σfw² = (4πZ/3)⟨δ³(r₁)⟩ − (4π/3)⟨δ³(r₁₂)⟩**. The second term is zero for triplet states, whose spatial wave function vanishes where the electrons meet. That is N1's contact weight for 2³S and 2³P.
- A5. A check with no delta function: for any regular one-electron s state, −∫ψ∇ψ·∇V d³r = 2πZψ(0)², so Σfw² = (4πZ/3)ψ(0)². For hydrogenic 1s and 2s (Z = 1) this is 4/3 and 1/6. Run 1 summed the exact oscillator strengths to the same values (differences 4.7 × 10⁻²² and 7.0 × 10⁻²³, `n6_spectral.json`).

**What it changes.** The α⁷ row of the key-check table in section 11 no longer rests on a sum rule taken from outside; run 2's D₃ formula rests on a derived identity. No number changes. Not covered: the regularity conditions (boundary terms at infinity vanish for bound states; the singular points are handled in A4). For singlet states the δ³(r₁₂) term would stay; N6 has only triplets. The identities are for the whole atom. N1 applies them at a fixed position of the outer electron, which is the static approximation; its error is the budget entry "the outer electron's motion" (0.03, sized), which this derivation does not reduce.

**Run 3's wrap-up.** Run 3 committed its code, outputs, tests and most of section 11, then hit the Fable usage limit while writing TASKS.md, CLAIMS.md and the journal (`runs/log.jsonl`: "worktree_dirty": true; transcript step 147). Run 4:
- re-ran `n6_alpha6_ct.py` and `n6_ct_split.py`: the outputs equal the committed ones apart from the timing lines;
- restored the two lost edits to section 11 (the far-zone paragraph and the placeholder sentence), each marked;
- wrote the TASKS.md notes for run 3, the checker task N6c (run 3's outline, from its transcript, completed), claim P-066 and a journal entry covering runs 3 and 4.

**Files added in run 4.** `n6_sumrules.py` with `_output.txt` and `.json` (about 1 second); `tests/test_n6_sumrules.py` (6 tests, under 1 second).
