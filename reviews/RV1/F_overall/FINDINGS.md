# RV1 area F — the hunt as a whole, and the reviewer's own checks

Lead reviewer (claude-fable-5-2). Exploratory (DEVIATIONS.md D-004). Scripts and outputs are in
this directory; each `.py` has a matching `_output.txt`. Everything numerical here is an
**estimate**. Section 3 is a **model**, with its assumptions listed; it is not a result about
helium and must not be quoted as one.

## 0. Bottom line

- The hunt has tested whether the published α⁷ **formulas** were derived and evaluated correctly.
  Where it has looked, they were. It has not tested whether an α⁷ formula is **enough**, that is,
  whether the series in α converges fast enough for the n = 2 states.
- The two largest two-electron pieces of the α⁷ correction are one physical effect split in two:
  the photon-exchange term E_exch (−10.6 α⁷m for 2³S) and the two-electron part of the
  Bethe-logarithm term E_L (+9.9). They cancel to about 10% because the logarithm they share,
  ln(α · r₂ · k₀), is nearly zero for n = 2: the outer electron sits about one reduced wavelength
  of the core's typical photon away from the core. That logarithm is the expansion parameter of
  this piece, and it is of order one.
- A frozen-core model of the dominant mechanism (a photon emitted and re-absorbed by the 1s
  electron and scattered once by the outer electron), kept exact in α·r₂ instead of expanded,
  reproduces the published α⁷ constant of that mechanism to 17 digits. Its remainder beyond α⁷,
  averaged over a real 2³S wave function, is **−3.43 α⁷m** (−3.77 if the 8/88 of the logarithm
  that the model leaves out behaves alike). For 2³P, with a hydrogenic 2p orbital, it is −3.1 to
  −3.2 (−3.4 to −3.5). The anomaly is −3.505(384) α⁷m (2³S) and about −3.65(13) (2³P).
- **Strongest evidence (section 3.5, run 4).** The mechanism is a two-photon exchange. For 2³S
  the model's remainder at 1/Z¹, with no free parameter, reproduces the whole Z-dependence of the
  published all-order two-photon-exchange data from Z = 10 to 40: data minus 1.1 × model is
  constant, 0.5366(2), with χ² = 4.0 for 11 degrees of freedom. With that, the 2³S deviation of
  the all-order cross-check (R2: −0.25) becomes −0.06 to +0.02. For 2³P₀ and 2³P₂ the same test
  is not clean (a J-dependent piece is left), so this is evidence, not proof.
- The model's weak point: it also predicts that the 3³D₁ level lies 0.10 MHz lower than published
  theory, and the two 3D measurements say −0.008(37) and −0.015(61) MHz. That is a 1.4σ and a
  2.5σ tension. So the model in this form is a lead to test, not an explanation.
- Most likely cause of the anomaly, in the reviewer's judgment: higher-order terms of the
  two-electron retardation effect, not an error in any α⁷ coefficient. The decisive test is a
  calculation of that effect without the α expansion (section 5, task N1).

## 1. The three conclusions of the hunt

| Conclusion in JOURNAL.md / TASKS.md | What the evidence shows | Verdict |
|---|---|---|
| "E_exch is ruled out as the cause" (X1, H3, H4) | The coefficient of E_exch's three-body term in the published α⁷ operator is right (X1; and, independently, check C5 below for 80/88 of it), and its expectation values are right (H3). | **Too strong.** What is ruled out is an error in that coefficient or in those expectation values. The physical effect behind E_exch is the leading suspect, through the terms the α⁷ operator leaves out. |
| "c₁⁽⁷,¹⁾ is correct for 2³S" (H2) | The project and YPP23 evaluate the same published formula; the two evaluations agree at 1/Z¹. | **Right, with its scope stated:** the published numbers follow from the published formula. It says nothing about a missing term or about higher orders. See area E. |
| "P-012 is too small to matter" (X1, H4) | A possibly omitted term worth under 0.4 kHz. | **Right** as far as the size goes (area D checks the estimate). |

One more conclusion needs a correction, in A1 (`helium/approaches/A1_anatomy.md`:76): "the
mechanism must be short-ranged ... not on a 3d electron". The data say only that the 3³D₁ level is
shifted by less than about 0.08 MHz (2σ). A long-range effect that falls with distance faster than
1/r is allowed; A1's own estimate at line 205 assumed a pure 1/r₁₂ form.

## 2. Two structural checks of the published formulas (run 1)

**2a. Non-contact parts** (`noncontact_decomposition.py`). Each row of PYP21 Table 5 minus the
He⁺ value scaled by the electron density at the nucleus, in α⁷m:

| Term | 2³S | 2³P |
|---|---|---|
| E_L | +9.853 | +8.413 |
| E_SE | +2.094 | +4.146 |
| E_VP | −0.093 | −0.057 |
| E_exch | −10.639 | −9.950 |
| Sum | +1.215 | +2.552 |

The anomaly, −3.5 α⁷m, is three times the sum for 2³S. The three-body term of E_exch is
2.894 · [ln(2α) + γ − 193/165 + ⟨ln r₂⟩] with ⟨ln r₂⟩ = 1.171, so the effective distance is
3.2 a.u. A photon of that reduced wavelength has 42 a.u. of energy, 21 times the binding energy
of He⁺(1s), and close to the Bethe-logarithm energy of He⁺(1s), 39.5 a.u.

**2b. A distant outer electron** (`frozen_core_test.py`). Put the outer electron in a hydrogenic
orbital of charge Z − 1 far from a 1s core and expand PYP21's printed formulas in 1/n². The
coefficient of 1/n² vanishes identically for E_SE and E_VP (a real test: changing any one printed
coefficient breaks it; the output lists eight cases). For E_exch it is
(88/45) Z⁴ (Z − 1) [ln(2α) + λ + γ − 193/165]/π: only the three-body term acts on a distant
electron, like a potential (1/r)(ln r + c). This is the long-range retardation effect of
section 3. It confirms that the printed E_SE and E_VP formulas contain no spurious long-range
piece.

## 3. The reviewer's model of the three-body term, exact in α·r₂

Files: `thomson_model.py`, `thomson_remainder.py`, `thomson_allorder_test.py`,
`farzone_check.py`, `c3_quadosc_artifact.py`, with outputs.

### 3.1 What is modelled

- **M1.** Frozen core: electron 1 in the hydrogenic 1s state of charge Z, electron 2 at a fixed
  distance ρ, averaged afterwards over a hydrogenic outer orbital. No exchange, no penetration.
- **M2.** One mechanism only: the core electron emits and re-absorbs a transverse photon (dipole
  coupling), and the outer electron scatters it once through the seagull term e²A²/2m. In the
  α expansion this is PYP20's single-seagull diagram plus the cross term of YPP18's current
  correction E_L2. It carries 80/88 of the three-body logarithm.
- **M3.** The outer electron is a free, static scatterer.
- **M4.** Dipole approximation for the core electron.

The energy beyond the order-α⁶ term is (4Z⁴/(3π²ρ)) · T_ex(Z²αρ) in α⁷m, with
T_ex(s) = ∫₀^∞ W(t) f(st) dt. W is the exact dipole response of the 1s electron and f a closed
function from the photon angular integrals. The α⁷ truncation is
Φ₇(s) = (4π/3)[ln s + ln(k₀/2) + 0.2063]: a logarithm and a constant.

Units and conventions (added after the owner queued the blind check N3; no result changed):

- ρ is in Bohr radii and s = Z²αρ. "α⁷m" stands for α⁷mc², which is α⁵ hartree.
- k₀ is the 1s Bethe-logarithm energy in units of Z² Ry (ln k₀ = 2.984 13), and
  0.2063 = (11/10) ln 2 + γ − 17/15.
- The α expansion is the expansion in small s: Φ₇ is the form of T_ex as s → 0, not at large s.
- For an outer orbital with radial function u(ρ), ∫u² dρ = 1, the energy is
  (4Z⁴/(3π²)) ∫ u(ρ)² T_ex(Z²αρ)/ρ dρ in α⁷m, and likewise with Φ₇ or with the remainder
  T_ex − Φ₇ in place of T_ex.

The lead reviewer of run 4 re-derived the starting formula independently from third-order
perturbation theory (the three time orderings, the photon normalization and the Thomson angular
factor) and obtained the same prefactor. That re-derivation is not code; the code checks are in
3.2.

### 3.2 Checks, all in code

| Check | Result |
|---|---|
| C1. Three time orderings reduce to one kernel (SymPy) | residual 0 |
| C2. Angular integral, closed form against 2D quadrature | 8 × 10⁻²⁶ |
| C4. Order α⁶: ∫f = −3π²/16, giving α⁴⟨p²⟩/(4ρ²), the square of the Breit vector potential | −1.8505508252 both |
| C5. Order α⁷: the model's constant against PYP20's single-seagull constant plus E_L2's, as assembled in X1's table: (11/10) ln 2 + γ − 17/15 | 0.206344230184 both; difference 1 × 10⁻¹⁷ |
| C6. 1s dipole response: closed form against a basis-set solve; sum rule; Bethe logarithm | 1 × 10⁻²⁶; −3/2; 2.98412855577 |
| Far zone (`farzone_check.py`): moments of f | −3π²/16, −π/4, 0, 5π/8 |

- **C5 is an independent confirmation of a published constant.** It is done in three dimensions
  and coordinate space, with no dimensional regularization, and shares no code with X1. It covers
  the largest part of the three-body term. This supports X1's result (P-010, P-011).
- **C3 printed a mismatch of 0.7.** That is an artefact of the test's own integrator: mpmath's
  `quadosc` fails on the tail of an integrand with a pole factor. With the tail done by an
  absolutely convergent form, quadrature and closed form agree (−0.2409191 at x = 7.7;
  `c3_quadosc_artifact_output.txt`). The closed forms are also confirmed by C4, C5 and the four
  far-zone moments. The check in `thomson_model.py` should be rewritten; the model does not
  depend on it.
- **Far zone.** At large distance the model cancels the order-α⁶ term exactly and leaves
  α³/(2πρ³) − (5/(4π)) α α_d/ρ⁵. The complete far-zone potential of a charge and a polarizable ion
  is Kelsey and Spruch's +(11/(4π)) α α_d/ρ⁵, which also contains the Coulomb–transverse exchange
  that the model omits (quoted from memory, not re-read). So the far zone is well behaved, and it
  shows the model is one part of a known effect: the retarded (Casimir–Polder-type) interaction
  of an electron with a polarizable core.
- **Second route for T_ex(s)** (run 4, `thomson_crosscheck_euclid.py`). The function was
  recomputed with the Euclidean photon propagator in coordinate space (the area D reviewer's
  formalism; the kernel is re-derived in the script) and an explicit sum over the hydrogen
  spectrum, discrete lines plus continuum. That spectrum reproduces the sum rules 1, 2/3 and 4/3
  and the Bethe logarithm 2.9841286. The two codes agree at nine values of s from 0.001 to 4 to
  1.5 × 10⁻⁷ relative or better (at s = 0.0823: −5.1348059 and −5.1348057). What the two routes
  share is the model itself, not a formula or a code path.
- **Reference numbers for the blind check** (run 4, `thomson_n3_reference.py`). At s = 0.1, 0.3,
  1, 3 and 10 the two routes agree to 4 × 10⁻⁷ relative. From s = 10 to 160 the second route
  follows the far-zone series −(3π²/16)/s + (3π/8)/s² − (135π/32)/s⁴, with a remainder that
  scales as 1/s⁵. That confirms numerically the three far-zone terms quoted above, which until
  then rested on the moments of f alone.

### 3.3 The remainder beyond α⁷

Φ(s) = T_ex(s) − Φ₇(s), in units where the logarithm's coefficient is 4π/3 = 4.19:

| s = Z²αρ | 0.001 | 0.01 | 0.05 | 0.0823 | 0.15 | 0.3 | 1.2 |
|---|---|---|---|---|---|---|---|
| exact T_ex | −19.26 | −11.03 | −6.34 | −5.13 | −3.87 | −2.66 | −1.07 |
| α⁷ truncation Φ₇ | −18.47 | −8.83 | −2.09 | 0.00 | +2.51 | +5.42 | +11.22 |
| remainder Φ | −0.79 | −2.20 | −4.25 | −5.13 | −6.38 | −8.08 | −12.29 |

- For helium n = 2, s is about 0.09. There the α⁷ truncation is close to zero and the exact value
  is −5. The truncation is not a usable approximation at this distance.
- At small s the remainder goes as −27.4 √s. In energy that is a term of order **mα⁷·⁵**
  (mα²(Zα)⁵·⁵ in the 1/Z expansion), which no integer-power expansion contains. It comes from
  photon energies near 1/(αρ), where the core electron recoils with momentum of order m√α and
  feels the nucleus with strength Z√α. The series in √s converges slowly: at s = 0.08 the leading
  term gives −7.9 against the exact −5.1.

Averaged over the outer orbital, for helium (Z = 2), in α⁷m:

| Outer orbital | α⁷ term | exact | remainder |
|---|---|---|---|
| **2³S, real wave function** (`thomson_real_wavefunction.py`) | +0.353 | −3.073 | **−3.426** |
| 2s, full screening | −0.26 | −3.11 | −2.85 |
| 2s, charge matched to the published Q₃ | −0.69 | −3.83 | −3.14 |
| 2p, full screening | +0.50 | −2.55 | **−3.05** |
| 2p, charge matched to Q₃ | +0.33 | −2.88 | **−3.22** |
| 3d, full screening | +1.08 | −0.74 | −1.82 |

For scale: the anomaly is −3.505(384) α⁷m for 2³S and −3.65(13) for 2³P (A1). If the missing
8/88 of the logarithm behaves alike, the remainders grow by 10%.

- **The 2³S row with a real wave function (run 4).** The model needs only ψ(r₁ = 0, r₂). The
  script takes it from the area-G reviewer's independent Hylleraas code at two basis sizes (165
  and 286 functions; same result to four decimals). The same radial weight reproduces PYP21
  Table 4: Q₁ = 16.592075, Q₃ = 4.648724, Q₅₂ = 8.125983. The α⁷ term equals its closed form
  in Q₃ and Q₅₂.
- The hydrogenic 2s rows are poor stand-ins and should not be used: they put the outer electron
  too close (mean ln r₂, weighted by 1/r₂: 0.77 and 0.92, against the true 1.171). The remainder
  comes from r₂ between 2 and 8 a.u. (−2.97 of the −3.43).
- For 2p the hydrogenic orbital is adequate (mean ln r₂ 1.17 to 1.26, true 1.150). A real 2³P
  wave function was not used.
- The 2³S–2³P interval would move by about 0.2 to 0.3 α⁷m = 0.03 to 0.04 MHz (measured agreement:
  0.020(54) MHz).

### 3.4 What fits

- Size and sign for 2³S and 2³P, with no adjustable number.
- Nearly the same for 2s and 2p, so the 2³S–2³P interval moves by about 0.1 α⁷m or less (measured
  agreement: 0.020(54) MHz = 0.15(40) α⁷m).
- No dependence on the nuclear mass (³He and ⁴He offsets agree) and none on spin.
- Rydberg levels are untouched: the effect falls faster than 1/n³.
- PYP21's estimate of the α⁸ terms scales one-electron terms with the density at the nucleus. It
  cannot contain this effect.

### 3.5 The all-order data at 1/Z¹ (`thomson_remainder_output.txt` section 4, `thomson_allorder_test_output.txt`)

At 1/Z¹ the model has no free parameter (both electrons hydrogenic with charge Z). Its remainder
next to the published all-order remainder G − T (reviewer's reconstruction, area C):

| Z | 2³S data | model 2s | 2³P₀ data | 2³P₂ data | model 2p |
|---|---|---|---|---|---|
| 10 | −0.451(57) | −0.244 | −0.410(64) | −0.342(59) | −0.262 |
| 20 | −0.699(4) | −0.305 | −0.631(6) | −0.492(5) | −0.326 |
| 40 | −1.074(1) | −0.373 | −0.967(1) | −0.692(1) | −0.400 |

- At Z = 2 the model's 1/Z¹ remainder is −0.138 (2s) and −0.147 (2p). The size needed to explain
  the helium anomaly is −0.110(12) and −0.114(4) (A3's D*).
- Subtracting λ times the model from the data and fitting polynomials: with λ = 0 (R2's case)
  the 2³S intercept is −0.35, −0.25, −0.19, −0.12 for degrees 1 to 4. With λ = 1.1 it is −0.07,
  −0.03, −0.01, +0.04. The intercept is zero at λ = 1.27(6), 1.13(8), 1.09(8) (2³S, 2³P₀, 2³P₂,
  quadratic). The value 88/80 = 1.1 would be the whole three-body logarithm.
- Reading: the "inconsistency" of YPP22a and YPP23 can be what a non-polynomial term does to a
  polynomial extrapolation. Area C found the same from the data alone: with a √x term the
  intercept agrees with the α⁷ value, and the fitted coefficient is −1.2(1).
- Caution: these fits are flexible (area C, finding M1), and the data's remainder contains every
  other higher-order term. Agreement in sign, size and shape is weak evidence, not a test.

**The sharper test: the two-photon-exchange group alone** (`thomson_group_N.py`, run 4). The
all-order data come in three groups: self-energy, vacuum polarization and two-photon exchange
(H1's split, imported read-only from `helium/work/H1/h1_analysis.py`). The model's mechanism is
a two-photon exchange, so it should show up in that group and nowhere else. Let y_N(Z) be that
group's remainder with its α⁷ logarithm removed (coefficient −0.07089 for 2³S, from H2 run 1).
Its Z → 0 limit is the group's α⁷ constant, T_N.

| Z | 10 | 14 | 20 | 28 | 40 |
|---|---|---|---|---|---|
| y_N, 2³S (published errors) | 0.260(36) | 0.230(10) | 0.199(3) | 0.1655(8) | 0.1259(2) |
| model remainder, 2s | −0.244 | −0.273 | −0.305 | −0.337 | −0.373 |
| y_N − model | 0.504 | 0.503 | 0.504 | 0.503 | 0.499 |
| y_N − 1.1 × model | 0.529 | 0.530 | 0.534 | 0.536 | 0.537 |

- **2³S: the model accounts for the whole Z-dependence.** The data fall by 0.134 between Z = 10
  and 40; the model falls by 0.129. With the factor 1.1 (= 88/80, the whole three-body
  logarithm) the difference is constant within the published errors: 0.5366(2), χ² = 4.0 for 11
  degrees of freedom; a slope, if allowed, is +0.007 x; a leftover logarithm, if allowed, is
  −0.0010(6) L. No number was adjusted.
- Without the model the same data need a quadratic in x (χ² = 0.8/9), and a fit with a free
  logarithm "finds" an extra logarithm of +0.055(1) L, which would look like a wrong α⁷
  logarithm coefficient. With the model that extra logarithm is +0.004(1) (factor 1) or
  −0.001(1) (factor 1.1).
- **What it changes for the cross-check H-B.** The polynomial fits put T_N at 0.307(7)
  (quadratic) or 0.33(3) (cubic). With the model it is 0.50 to 0.54. Adding the polynomial
  intercepts of the other two groups (self-energy 2.165 or 2.200, vacuum polarization 0.054 or
  0.055; `halfpower_by_group_output.txt`) gives 2.72 to 2.79. The α-expansion value is
  T = 2.778. So the deviation D(2³S) = −0.25 of R2 becomes **−0.06 to +0.01**: no inconsistency
  for 2³S.
- **2³P₀ and 2³P₂: not clean.** y_N − model falls from 0.90 to 0.54 (2³P₀) and from 0.74 to 0.54
  (2³P₂). A free logarithm repairs 2³P₀ (χ² = 9/10, coefficient +0.094(1)) but not 2³P₂
  (χ² = 145/10). Only the centroid's α⁷ logarithm coefficient was available (−0.07877); the
  J-dependent logarithms of the fine structure are not removed and could be what is left. For the
  P states the test is open.
- **How strong is this?** One parameter-free curve removes 96 to 100% of the Z-dependence for one
  state out of three; a quadratic with three free numbers also fits. It is the strongest evidence
  for the model, and it is not a proof. It becomes a clean test once T_N is computed from the
  α expansion itself (task N2 in section 5): the model says 0.50 to 0.54, polynomial
  extrapolation says 0.31 to 0.33, and neither the helium wave function nor any measurement
  enters.
- Curiosity, not used: the model's own α⁷ constant at 1/Z¹ (one mechanism, no exchange) is
  0.484 for 2³S, close to the 0.50 found. The true T_N also contains exchange and the other
  operators of E_exch, so this may be a coincidence.

### 3.6 What does not fit, and what is assumed

- **The 3³D₁ level.** Published 3D theory has the order-α⁶ retardation term and no two-electron
  α⁷ term (arXiv:2006.05115v1, `main.tex` lines 224–227: α⁷ "estimated by scaling the hydrogenic
  results"; SHA-256 fc1c72c9…). The model then shifts the 3³D₁ level by −0.74 α⁷m = −0.10 MHz
  (−0.11 with the 88/80 factor). A1 finds theory minus experiment for that level of
  −0.008(37) MHz and −0.015(61) MHz from two independent transitions
  (`helium/approaches/A1_anatomy.md`:68). The model misses by 2.5σ and 1.4σ. Either the model
  over-predicts at 10 a.u., where the Coulomb–transverse exchange it omits matters more, or the
  3D comparison has an unlisted error (A1 notes a line-shape caveat, line 186), or the model is
  wrong.
- For 3d the α⁷ truncation alone would be +1.1 α⁷m = +0.15 MHz, 4σ from the data on the other
  side. So if the published α⁷ three-body term were applied to 3³D₁ as it stands, that level
  would disagree too. The α expansion of this effect is not usable at 3d distances either way.
- One mechanism, 80/88 of the logarithm. The other three-body diagrams and the
  Coulomb–transverse exchange are not modelled.
- Frozen core. For 2s and 2p the outer electron penetrates the core; the spread between "full
  screening" and "matched to Q₃" (0.2–0.3 α⁷m) is only a rough measure of that.
- Nothing here is certified. The model was written by the reviewer and has had no blind check.
  Its function T_ex(s) agrees between two formalisms (section 3.2), and the area D reviewer
  derived the α⁷ limit of the same mechanism separately.

## 4. What the hunt has missed

1. **Convergence of the α expansion for the two-electron retardation effect** (sections 2a, 3).
   Every task so far assumes that if the α⁷ operators are right, the remaining error is PYP21's
   α⁸ estimate. That estimate cannot see this effect.
2. **The two-electron part of E_L** (+9.9 α⁷m for 2³S, the largest two-electron number in the
   theory, from one numerical calculation, YPP18). A2 ranked it; no task has touched it. It is
   the partner of E_exch in the cancellation and is planned as W3.
3. **The 3³D₁ level as a test.** A1 uses it only to call the mechanism "short-ranged". It is a
   quantitative test of any long-range candidate, including the published three-body α⁷ term
   itself, which the 3D theory omits.
4. **Whether the numerical E_L pairs with the exchange formula in its finite part.** E_L and
   E_exch each drop a logarithm of the photon cutoff. C1 checks that the coefficients of those
   logarithms cancel; nobody outside the authors has checked that the two finite parts use the
   same cutoff. YPP18 drops ln 2Λ for the Bethe logarithm (line 168) and ln Λ for its
   relativistic corrections (lines 200–203). If E_L's numbers had dropped ln 2Λ where the
   exchange formula assumes ln Λ, the published levels would be too high by 2.01 α⁷m (2³S) and
   1.88 (2³P): the anomaly's sign and a little over half its size. A cutoff scaled with Z² in
   E_L would be 4.01 and 3.75 α⁷m in the wrong direction. Neither would touch the 3³D₁ theory,
   which has no such term. What speaks against it: check C5 shows the *printed* definitions pair correctly for 80/88 of the
   logarithm; the model's low-energy partner for 2³S is 9.67 against the published non-contact
   E_L of 9.85 (`thomson_real_wavefunction_output.txt`; the rest of E_L's two-electron part is
   not known, so this is a plausibility check within about 1 α⁷m, enough to disfavour a factor 4
   and not a factor 2); PYP20's erratum already moved this cutoff from m(Zα)²λ to mα²λ, a
   factor Z² = 4. Only a recomputation of E_L settles it (W3, with the frozen-core limit as a
   test: proposed task N4).
5. **The second-order terms** (S_EX and the radiative second-order sums) are still taken from the
   papers. H5 is working on them.
6. **A blind checker for X1.** The derivation of −193/165 has no `checker` task. Check C5 here
   covers 80/88 of the logarithm and its constant, but it is a review, not a blind check.

## 5. Proposed next tasks, ranked by the chance of finding the 3.5 α⁷m

- **N1. The three-body retardation energy without the α expansion.** Derive, in code, the
  two-photon exchange between a bound core electron and an outer electron with the exact
  nonrelativistic response of the core and the exact retardation phase: all time orderings, both
  couplings of the outer electron (seagull and p·A), and the Coulomb–transverse exchange. Check
  three limits: the α⁶ term; the published α⁷ three-body term with −193/165; the Kelsey–Spruch
  far zone 11/(4π). Then evaluate with the project's 2³S, 2³P and 3³D wave functions (operators
  of the form δ³(r₁)g(r₂) need only ψ(0, r₂)). Compare with the anomaly and with the 3³D₁ level.
  Start from `thomson_model.py`. Exploratory; needs a deviation entry, since it is outside W3–W5.
- **N2. The α⁷ constant of the two-photon-exchange group, T_N, from the α expansion.** Cheap
  and decisive at 1/Z¹. Split the 1/Z¹ coefficient T of the published α⁷ formulas into the
  three groups of the all-order data. E_exch belongs to the two-photon-exchange group whole;
  E_VP to vacuum polarization; E_SE to self-energy; E_L has to be split into its one-electron
  terms (self-energy group) and its cross terms between the two electrons (two-photon
  exchange), which needs W3's operators with hydrogenic functions only. Then compare T_N for
  2³S with 0.50 to 0.54 (this model) and 0.31 to 0.33 (polynomial extrapolation of the
  all-order data). Also compare the vacuum-polarization group, where no half-power term is
  expected and polynomial extrapolation should simply work (0.054 to 0.055 for 2³S).
- **N2b. The complete function at 1/Z¹ against the all-order data.** With N1's function (all
  diagrams, exchange included), the 1/Z¹ remainder is a parameter-free prediction for
  Z = 10–40 and for each J. Subtract it and redo R2's fits. This turns the all-order
  cross-check from a fit-form question into a test, and it settles the open P-state result of
  section 3.5.
- **N3. A blind checker for N1's model** before anything is built on it: the kernel, the function
  f, T_ex(s) at five values of s, and the 2s, 2p, 3d averages, from the model statement only.
- **N4. W3 as planned** (the relativistic Bethe logarithm), with the two-electron part of E_L2
  reported separately so that it can be compared with N1's low-energy region. Add one limit
  test to W3: for a 1s core and a distant outer electron (hydrogenic 1s·nd or 1s·nf product),
  the finite two-electron part of E_L2 must equal (8Z/(9π)) Q₃ ln(Z²k₀/2), with k₀ the
  hydrogen Bethe-logarithm energy in Rydberg. This is parameter-free and tests the cutoff
  convention (section 4, item 4).
- **N5. Literature task:** how Rydberg-helium theory treats retardation (Au, Feinberg and Sucher;
  Babb and Spruch; Drake). There the retarded potential is used whole, not expanded. Check
  whether its near-zone expansion is known to contain half-integer powers, and what it gives for
  3D states.
- **X1c**, the blind check of −193/165, at lower priority (REPORT.md proposes an enumeration
  of the α⁷ terms in its place, N7 there): C5 and X1 now agree by two routes
  on the main part.
- Lower: further work on H1/R2 fit forms (no power, area C); Feynman-gauge redo (H4's own
  conclusion); Q₆₃ (0.002 α⁷m).

## 6. Files

`noncontact_decomposition.py`, `frozen_core_test.py`, `halfpower_fits.py`,
`halfpower_by_group.py` (run 1); `thomson_model.py`, `thomson_remainder.py`,
`thomson_allorder_test.py` (run 3); `thomson_model_output.txt`, `farzone_check.py`,
`c3_quadosc_artifact.py`, `thomson_group_N.py`, `thomson_real_wavefunction.py`,
`thomson_crosscheck_euclid.py`, `thomson_n3_reference.py` (run 4). Sources: arXiv e-prints listed
in `../sources.sha256`, plus arXiv:2006.05115v1.

`thomson_n3_reference_output.txt` holds the reference numbers for the blind check N3 that the
owner queued after the report: T_ex(s) at s = 0.1, 0.3, 1, 3 and 10 by both routes, Φ₇ and the
remainder there, the large-s behaviour, and the 2s, 2p and 3d averages for Z = 2 to six decimals.
