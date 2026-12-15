# N1 — The three-body retardation energy without the α expansion (exploratory, D-007)

Lead task, run 1 on 2026-12-15 by claude-opus-5-5 (GitHub Actions). Everything here is **exploratory** (DEVIATIONS.md D-007). Results marked *exact* are SymPy identities checked in code; numbers are **estimates** with the uncertainty stated. *Judgment* marks my opinions.

Status after run 1: **the kernel is done** (derivation, identity with the literature potential, the three limits, numerics), and a **first pass of the averages** with the project's 2³S and 2³P wave functions is done (section 4b). **Not done yet:** the 3D levels with the comparison to the three experimental routes, a correction for the region r₂ < 4 a.u. where the long-range form is not derived, and the blind checker task N1c. Section 6 says exactly where to resume.

Status after run 2 (2026-12-15, claude-opus-5-5, GitHub Actions run 49470677118): **the 3D levels and their comparison are done** (section 4c), **the region r₂ < 4 a.u. is sized** (section 4d: how much rests on it and how far simpler weights move the result; nothing replaces the long-range form there), and the blind checker task **N1c** is added to TASKS.md. N1's "Done when" is met. What stays open is in section 6.

## 1. What N1 asks, and what this run did

TASKS.md asks for: the two-photon exchange between a bound core electron and an outer electron, with the exact nonrelativistic core response and the exact retardation phase; all time orderings; both couplings of the outer electron (seagull and p·A); the Coulomb–transverse exchange. Three limits in code: the α⁶ term, the published α⁷ three-body term with −193/165, the Kelsey–Spruch far zone 11/(4π). RV2 (REPORT.md section 4.4) proposed that the target be the Au–Feinberg–Sucher (AFS) kernel as a *function*, not only its limits.

This run:
- `n1_kernel_derivation.py` (*exact*, 15 s): derives the energy from time-ordered perturbation theory in Coulomb gauge, class by class, and proves that the sum equals the AFS potential as printed in arXiv:1007.1440v1 (eq. label `ION-ALL`, RV2's transcription), for any core spectrum. Then derives all limits from its own formula, class by class.
- `n1_kernel_numerics.py` (*estimates*, 3 min): evaluates the derived formula by imaginary-frequency quadrature and compares it with RV2's real-frequency numbers (complete potential and RV1's model) and with N3's blind numbers for RV1's model.

I read, as N1's lead may: RV1 FINDINGS.md sections 0–5, RV2 REPORT.md sections 0, 2 and 4, RV2's `rv2_kernel_exact.py`, N3's NOTES.md and `n3_derive.py`/`n3_kernel.py`. I reuse N3's closed-form hydrogen response J(ζ) (Lerch form) in the numerics, nothing else.

## 2. The derivation (`n1_kernel_derivation.py`)

**Setup.** Gaussian atomic units (ħ = m = e = 1, c = 1/α), electron charge −1, H = Σ_a (p_a + A(r_a)/c)²/2 + V_Coulomb + H_rad, so each electron has the vertices (1/c)p·A and A²/(2c²). The core electron is in the dipole approximation; for the derivation it is one oscillator (excitation energy w, oscillator strength f; ⟨n|p|0⟩ = iw⟨n|r|0⟩ from p = i[H, r]). Any real core is a positive sum of oscillators, so identities proved per oscillator hold for the 1s core. The outer electron sits at R, static (its excitation energies are neglected against w and the photon energy K = ck) and is kept to first order in 1/m: for a real, localized wave packet ⟨(ε·p)g⟩ = −(i/2)ε·∇g and ⟨g(ε·p)⟩ = +(i/2)ε·∇g. The dipole part of the core–outer Coulomb interaction is V_C = r₁·R/R³.

**Diagram classes.** A small engine walks every ordering of the vertices, tracks the core state, the photons in flight and the order of the outer-electron operators, and applies Rayleigh–Schrödinger signs (each resolvent −1/E):

| Class | Vertices | Orderings | Sum of (matrix-element phases)/(energies) |
|---|---|---|---|
| T (RV1's mechanism) | core p·A twice, outer seagull | 3 | w²d² · 2(w+K+K′)/((w+K)(w+K′)(K+K′)) (N3's sum, recovered) |
| SS | core seagull, outer seagull | 2 | −1/(K+K′) per ordered photon pair |
| CT (Coulomb–transverse) | V_C, core p·A, outer p·A | 6 | d²(ε·∇f) · (−2/(w+K)); the i's cancel |

**Gauge structure (*exact*).** With the Thomas–Reiche–Kuhn sum Σf = 1, T + SS = −Σ f K K′/((w+K)(w+K′)(K+K′)): the length-gauge (E·d) form. The core seagull removes the constant that the velocity form of T carries. RV1's model keeps T only; that is the origin of its spurious far-zone 1/R³ term (section 3).

**Imaginary frequency (*exact*).** −KK′/((w+K)(w+K′)(K+K′)) = −(2/π)∫₀^∞dξ KK′ξ²/((w²+ξ²)(K²+ξ²)(K′²+ξ²)) and 1/(K(w+K)) = (2w/π)∫₀^∞dξ 1/((w²+ξ²)(K²+ξ²)), checked by partial fractions in ξ² (SymPy's own `integrate` returned a wrong closed form for the three-factor case; the script says so and checks one value numerically). The photon sums give the Coulomb-gauge transverse propagator D(ξ/c, R) (its two Fourier pairs checked in SymPy), and −4π(ξ/c)²D + G_L = G exactly, where G = (∇∇ − q²)e^{−qR}/R is the full field of an oscillating dipole and G_L = ∇∇(1/R) its instantaneous Coulomb part.

**Result (*exact*).** With u = ξR/c:

- E_T+SS = −(8π/c⁴)∫dξ ξ²α_A(iξ) Tr D² and E_CT = (4/c²)∫dξ α_A(iξ) Tr[D G_L].
- Both are the Casimir–Polder form with the free-charge (Thomson) response α_B(iξ) = 1/ξ² of the outer electron:
  **E(R) = −(1/2π)∫₀^∞dξ α_A(iξ) ξ⁻² [Tr G² − Tr G_L²] = −(1/(πR⁶))∫₀^∞dξ α_A(iξ) ξ⁻² [e^{−2u}(u⁴+2u³+5u²+6u+3) − 3].**
- R⁶ Tr G_T² = 2e^{−2u}(u⁴+2u³+5u²+6u+3) − 4e^{−u}(u²+3u+3) + 6 (T + SS) and R⁶·2Tr G_T G_L = 4e^{−u}(u²+3u+3) − 12 (CT). The one-photon e^{−u} terms cancel in the sum.

**Equality with the printed potential (*exact*).** The Mellin transforms in R of my E(R) and of AFS's V(r) = (α/π)∫dk k⁴ F(k) I(kr), for one oscillator, have ratio exactly 1 (`gammasimp`), and 40-digit evaluation at five complex points of the strip 4 < Re z < 5 agrees to 10⁻⁴². A direct evaluation of both at one radius (w = 1/2, c = 137, R = 300) agrees to 6 × 10⁻¹² (quadrature). So **the AFS potential is exactly the sum of the three classes T, SS and CT**, derived here from the Hamiltonian; until now the project had it only as a transcription (RV2).

**Left out, and why** (each is a statement about the model, not computed): the Coulomb–Coulomb term (the nonrelativistic polarization potential, inside the Schrödinger energy; its dynamic part is the nonadiabatic correction of standard Rydberg theory); two outer p·A vertices (suppressed by K/(mc²), a recoil correction); spin (magnetic) couplings; the core's quadrupole and higher multipoles; the outer electron's own excitation energies in the denominators (static limit). Exchange and penetration are outside a long-range potential altogether. Their sizes at n = 2 are the open question of section 6.

## 3. The limits, from this derivation's own formula (`n1_kernel_derivation_output.txt` section H)

Mellin analysis of each class (*exact*), with the H(1s) sums S(−1) = 2, S(0) = 1, S(1) = 2/3, S(2) = 4/3, α(0) = 9/2 and k₀ the 1s Bethe-logarithm energy in Ry. Z = 1 scaling, s = Z²αR, E = α⁵(Z⁴/(πR))U(s) hartree.

| Term in U(s) | T (RV1's mechanism) | SS | CT | Total | Known result |
|---|---|---|---|---|---|
| α⁴: s⁻³ | 0 | 0 | π | **π** | α²/(Z²R⁴) (Babb, KSBT-short) |
| α⁵: s⁻² | 0 | −1/2 | −2/3 | **−7/6** | −(7/(6π))α³/R³ (Araki–Sucher tail) |
| α⁶: s⁻¹ | π/4 | 0 | π/12 | **π/3** | Z²α⁴/(3R²); **limit 1 passes** |
| α⁷ log: coefficient of ln s | 80/45 | 0 | 8/45 | **88/45** | 88/45 of PYP20/X1 |
| α⁷ constant c (next to ln s + ln(k₀/2)) | (11/10)ln 2 + γ − 17/15 | — | γ − 23/15 | **ln 2 + γ − 193/165** | **limit 2 passes**: (88Z⁴/(45πR))[ln(2αR) + γ − 193/165 + ln(Z²k₀/2)], the published three-body term with the partner ln(Z²k₀/2) |
| far zone, αα_d/R⁵ (×1/π) | −5/4 | 0 | 4 | **11/4** | Kelsey–Spruch 11/(4π); **limit 3 passes** |
| far zone, α³/R³ (×1/π) | +1/2 | −1/2 | 0 | **0** | none (the 1/R³ of RV1's model is cancelled by SS) |

- RV1's mechanism (T) is reproduced with its own constant (11/10)ln 2 + γ − 17/15 and its far zone (−5/(4π), +α³/(2πρ³)), as RV1 and N3 found.
- **The 8/88 of the α⁷ logarithm that RV1's model leaves out is the Coulomb–transverse exchange**, with constant γ − 23/15. The core seagull (SS) is a pure −α³/(2πR³) at every distance: it touches only the α⁵ term and cancels the model's far-zone 1/R³.
- So the α⁴ term is pure Coulomb–transverse (the Breit–Coulomb polarization term), and the α⁶ term splits 3/4 (T) to 1/4 (CT), as RV2 found by comparing kernels.

## 4. Numbers (`n1_kernel_numerics_output.txt`)

T(s) is everything beyond the α⁶ term, in RV1's and RV2's normalization: U = (power terms) + (4/(3π))T(s). Quadrature at 40 digits, the core response α₁(iξ) from N3's closed form (checked here: α(0) = 9/2, ξ²α → 1, S(−4) = 319/12, ∫α dξ = π).

| s | T total (N1) | RV2 T_complete | T of RV1's mechanism (N1) | CT (N1) |
|---|---|---|---|---|
| 0.001 | −21.640 615 523 | −21.640 615 526 | −19.260 448 768 | −2.380 167 |
| 0.0823 | −5.949 944 761 | −5.949 944 783 | −5.134 805 684 | −0.815 139 |
| 0.3 | −3.149 791 049 | −3.149 791 089 | −2.663 807 458 | −0.485 984 |
| 1.2 | −1.302 971 973 | −1.302 972 049 | −1.067 557 106 | −0.235 415 |
| 10 | −0.224 614 507 | −0.224 614 693 | −0.173 897 137 | −0.050 717 |

- Against **N3's blind code** (its results.json, 20 digits) for RV1's mechanism at seven values of s: largest relative difference **2 × 10⁻¹⁵** (the printing limit of stored values). Two independent codes, two formalisms (N3: velocity form; here: length form minus the SS term).
- Against **RV2** (real frequency, oscillator strengths, oscillatory I(x)): largest relative difference **1.1 × 10⁻⁶**, growing with s from 10⁻¹⁰ at s = 0.001. It is in RV2's numbers: mine agree with N3's to 10⁻¹⁵ at the same s. RV2 stated 2 × 10⁻⁷ between its own two routes, so its tabulated T at s ≥ 3 is good to about 10⁻⁶ rather than 2 × 10⁻⁷. This changes none of RV2's conclusions (its orbital averages are good to 2 × 10⁻⁴ by its own statement).
- The Coulomb–transverse exchange is 11–23% of the total beyond α⁶, with the same sign at every s (11% at s = 0.001, 14% at s = 0.08, 23% at s = 10). It adds to RV1's mechanism; it does not cancel it.
- **Orbital averages by class, from RV2's table (arithmetic on RV2 REPORT 2.3 and 2.6, not recomputed here).** Since SS has nothing beyond its own α⁵ term, RV2's "complete − model" is exactly the Coulomb–transverse exchange (beyond its own α⁶ term, or beyond its own α⁷ term), in α⁷m, Z = 2 core, hydrogenic outer orbital of charge 1:

  | | CT beyond α⁶ | CT beyond α⁷ |
  |---|---|---|
  | 3d | −0.866 − (−0.736) = **−0.130** (−0.018 MHz) | −1.939 − (−1.818) = −0.121 |
  | 2p | −2.965 − (−2.554) = −0.411 | −3.248 − (−3.051) = −0.197 |
  | 2s | −3.580 − (−3.107) = −0.473 | −3.034 − (−2.850) = −0.184 |
  | 2³S, RV1's real-wave-function weight | — | −3.647 − (−3.426) = −0.221 |

  So "the Coulomb–transverse exchange" that RV1 listed as an open correction is a number now: about 6% of the 2³S remainder and 15% of the 3d shift beyond α⁶, both making the shift larger. The next run recomputes these with its own averages.

## 4b. First averages (`n1_tgrid.py`, `n1_averages.py`; *estimates*)

- **Grid.** T(s) (total and RV1's mechanism) at 41 points, s = 10^(k/8) from 10⁻⁴ to 10, same code path as part 2 (it reproduces part 2's table at the common points to 10⁻¹¹ and N3's T_ex(1) to 10⁻¹²). The remainder T − Φ₇ is interpolated in ln s with 6-point Lagrange; the 4-point rule differs by ≤ 3 × 10⁻⁶ α⁷m in every average below. Below s = 10⁻⁴ the matched √s law, above s = 10 the 1/s law (no weight there).
- **Hydrogenic check** (Z = 2 core, outer charge 1), against RV2 REPORT 2.3: 3d beyond α⁶ **−0.866 02** (RV2 −0.8661, and −0.866 02 with its own 6-point rule), α⁷ term +1.0726, remainder −1.9386; 2p −2.9648 / +0.2834 / −3.2481; 2s −3.5805 / −0.5466 / −3.0340. All agree. 3d in MHz: −0.1179.
- **The project's wave functions** (`helium/wavefunctions/states.py`, H3's bases, Ω = 6, 8, 10; E and the exact Q₃ printed in the output). E = (2Z/(3π²))⟨4πδ³(r₁) F(Z²αr₂)/r₂⟩ α⁷m, RV1's normalization, with ⟨4πδ³(r₁)h(r₂)⟩ = 8∫r²D h dr/s; the quadrature of D reproduces the exact Q₃ to 10⁻¹⁰. In α⁷m:

  | State (Ω = 10) | beyond α⁶ | α⁷ term (truncation) | **remainder beyond α⁷** | u (basis, 2 × last change; interpolation) | r₂ < 2 | 2–4 | > 4 a.u. |
  |---|---|---|---|---|---|---|---|
  | 2³S | −3.564 06 | +0.0824 | **−3.6465** (−0.4965 MHz) | 2 × 10⁻⁶; 3 × 10⁻⁶ | −0.405 | −1.793 | −1.449 |
  | 2³P | −3.380 90 | +0.0217 | **−3.4026** (−0.4633 MHz) | 1.2 × 10⁻⁵; 3 × 10⁻⁶ | −0.475 | −1.453 | −1.474 |

  - u is the numerical uncertainty only. It does not include the error of the long-range form itself (next point), which is far larger.
  - **Most of it rests on the long-range form where that form is not derived:** 2³S takes 60% of its remainder from r₂ < 4 a.u. (11% from r₂ < 2), 2³P 57% (14%). There the outer electron overlaps the core, and exchange, penetration and the static approximation are not small (RV2 4.3). These numbers are the frozen-core long-range potential evaluated with a real weight, not a result about helium.
  - 2³S agrees with RV2's −3.647 (RV1's independent weight), so the weight is not the issue.
- **Against the anomaly** (*exploratory*, D-007; anomaly values from A1 and RV2, not re-derived here): 2³S −3.505(384) α⁷m, so the remainder is 0.4σ from it; 2³P about −3.25 (2³P₀ with the 2024 frequency, RV2 2.6) or −3.65(13) (A1, older frequency), so −3.40 lies between. The 2³S–2³P interval moves by 0.24 α⁷m = 0.033 MHz (measured agreement 0.020(54) MHz, RV1). *Judgment:* size and sign match the anomaly for both states, as RV1 and RV2 found with simpler weights; whether this survives a proper treatment of r₂ < 4 a.u. is the open question, and the 3D tension (RV2: 4.4σ on the triplet route) is unchanged by anything here.

## 4c. The 3D levels (`n1_3d.py`, run 2; *estimates*)

**By class, hydrogenic 3d** (charge 1, Z = 2 core), in α⁷m; the 4-point rule differs from the 6-point rule by ≤ 2 × 10⁻⁶:

| | beyond α⁶ | α⁷ term | remainder beyond α⁷ |
|---|---|---|---|
| complete potential (AFS) | **−0.866 02** | +1.072 62 | −1.938 65 |
| RV1's mechanism T | −0.736 25 | +1.081 43 | −1.817 68 |
| Coulomb–transverse exchange CT | −0.129 77 | −0.008 80 | −0.120 96 |

- In MHz: beyond α⁶ **−0.1179** (the level moves down, so E_I(3D) goes up by 0.1179), α⁷ term +0.1460, remainder −0.2640.
- CT carries 15.0% of the shift beyond α⁶ (−17.7 kHz) and 6.2% of the remainder. Run 1 had these by arithmetic on RV2's table (−0.130, −0.121); now they come from N1's own averages.
- RV2's 3d numbers (REPORT 2.3) are reproduced: −0.8661 and −0.7363.

**Real 3D states.** In the δ³(r₁) form the weight of a 1s nd state is |Ψ(0, r₂)|². The exchange term carries φ_nd(0) = 0, so it vanishes exactly. So 3³D₁ and 3¹D₂ get the same shift, except for the difference of their nd radial functions, which the quantum defect measures. I sized that with model 3d orbitals (finite differences, h = 0.01 a.u., r ≤ 160 a.u.; the method's error on the hydrogenic orbital is 5 × 10⁻⁷ α⁷m and cancels in the differences):

| Model 3d orbital | quantum defect | change of "beyond α⁶" (α⁷m) | change of the remainder |
|---|---|---|---|
| in the Hartree field of the frozen He⁺ 1s (penetration) | +0.000 09 | −0.000 29 (0.03%) | −0.000 21 |
| plus the core's dipole polarization (α_d = 9/32, cutoff 1 a.u.) | +0.002 15 | −0.004 13 (0.48%) | −0.003 51 |
| plus twice that | +0.004 24 | −0.008 09 (0.94%) | −0.006 89 |

- Slope: −1.91 α⁷m per unit of quantum defect. A quantum defect of 0.003 (RV2's figure for 3D, not re-checked) changes the shift by 0.006 α⁷m = 0.8 kHz.
- So the non-hydrogenic correction is below 1%, and the singlet and triplet shifts agree to better than 1 kHz.
- The other corrections, sized by the scaling law of each one's leading term and weighted with the 3d distribution (`n1_corrections.py`, part 9; the laws are *judgment*, the weighting is computed):

  | Correction | law (relative) | at 3d |
  |---|---|---|
  | multipoles beyond dipole | ⟨r₁²⟩/R², ⟨r₁²⟩ = 3/Z² (an upper size) | −0.018 α⁷m (2.1%; 2.5 kHz) |
  | core penetration | share of the 1s charge beyond R | −0.0003 (0.04%) |
  | the outer electron's p·A coupling (twice) | α/R | −0.0009 (0.11%) |
  | recoil of the outer electron | α/(2R) | −0.0005 (0.05%) |
  | its binding energy in the denominators | E_b α R | −0.0029 (0.33%) |
  | exchange | zero in the weight; inside the potential (∫\|R₁ₛR₃d\|r²dr)² | 0.03% (37 Hz) |

  The relativistic core response is (p/mc)² ≈ 10⁻³ (RV2 2.7). RV2's α⁶ test supports these sizes: Y20's nonradiative mα⁶ of nD agrees with this potential to 1–2%.
- I take the 3D shift as **−0.118 ± 0.007 MHz**: 0.8 kHz from the quantum defect plus 5% for the rest (*judgment*). That covers the 2.5 kHz upper size of the multipole term twice over.

**Comparison** (exploratory, D-007). Theory − experiment for E_I(3D), in MHz. The inputs are as printed in RV2 REPORT 1.6–1.7; they are not re-derived here and have no blind second copy. σ = experiment ⊕ theory ⊕ the shift's 0.007.

| Route | published theory | + N1's shift (+0.118) |
|---|---|---|
| 3³D₁, A (Dorrer 1997) | −0.015(61): −0.2σ | +0.103: +1.7σ |
| 3³D₁, B (Luo 2016, with the 2024 2³S₁–2³P₀ value) | +0.047(37): +1.3σ | +0.165: **+4.4σ** |
| 3³D₁, A and B combined (correlation 0.25) | +0.035(35): +1.0σ | +0.153: **+4.3σ** |
| 3¹D₂, via C25 − RE18 − HU18 | −0.096(24): **−4.0σ** | +0.022: +0.9σ |
| 3¹D₂, via CL21 − HU18 | −0.027(39): −0.7σ | +0.091: +2.3σ |
| 3¹D₂, via D26 − HU18 | −0.068(31): −2.2σ | +0.050: +1.6σ |
| 3¹D₂ − 3³D₁ interval | +0.142(39): 3.7σ | unchanged: the shift is the same for both levels to < 1 kHz |
| 3³D₁, A with DO97 lowered by the interference shift 0.012 MHz (natural width) | −0.027: −0.4σ | +0.091: +1.5σ |
| A and B combined, the same | +0.033: +0.9σ | +0.151: +4.2σ |
| 3³D₁, A with DO97 lowered by 0.027 MHz (the shift at 0.151 Torr) | −0.042: −0.7σ | +0.076: +1.2σ |
| A and B combined, the same | +0.030: +0.8σ | +0.148: +4.1σ |

- The interference shift of DO97 (arXiv:2103.14365v4, as quoted in RV2 1.5: δ_NR = +0.0124(4) MHz at the natural width, 0.027 MHz at 0.151 Torr, up to 0.082 over the experimental pressures) is bracketed by its two quoted values. It moves route A towards the shifted theory, but changes the combined triplet tension by only 0.1–0.2σ (RV2's weights 0.20 for A, 0.80 for B).
- This agrees with RV2's "+ complete potential" column, as it must. It is the same potential, now derived here, averaged with N1's own code, and corrected for the real 3d orbital (< 1%).
- *Judgment*: the 3D data do not settle the lead.
  - The triplet routes reject the shifted theory (4.3σ combined).
  - The best singlet route rejects the published theory (−4.0σ) and accepts the shifted one (0.9σ).
  - The interval, which the shift cannot change, says the two gas-cell measurements (LU16, HU18) disagree by 0.14 MHz (3.7σ).
  - Until that is resolved, the 3D levels cannot test a 0.12 MHz shift. Nothing computed here at 3D moves it by more than 7 kHz.

## 4d. The region r₂ < 4 a.u. at n = 2 (`n1_inner.py`, run 2; *estimates*)

**How much rests on it.** Correlated wave functions at Ω = 10; going from Ω = 8 to 10 changes the totals by ≤ 6 × 10⁻⁶. Cumulative share of the remainder beyond α⁷ coming from r₂ below 1, 2, 3, 4, 5 and 6 a.u.:
- 2³S: 0.7, 11.1, 35.0, **60.3**, 78.7, 89.6%;
- 2³P: 1.7, 14.0, 35.1, **56.7**, 73.7, 85.1%.

**How far it moves with the weight.** The same remainder in the same δ³(r₁) form with simpler weights. Values in α⁷m; Q₃ = ⟨4πδ³(r₁)/r₂⟩.

| 2³S weight | remainder | Q₃ | r₂ < 2 | 2–4 | > 4 |
|---|---|---|---|---|---|
| He⁺ 1s × hydrogenic 2s (charge 1), direct term only | −3.034 | 4.000 | −0.510 | −0.458 | −2.067 |
| He⁺ 1s × 2s in the Hartree field of the core, direct only | −3.408 | 4.793 | −0.471 | −1.186 | −1.752 |
| the same, antisymmetrized (exchange in the weight; overlap −0.114) | −3.181 | 3.778 | −0.124 | −1.279 | −1.778 |
| correlated wave function (part 4) | **−3.6465** | 4.6487 | −0.405 | −1.793 | −1.449 |

| 2³P weight | remainder | Q₃ | r₂ < 2 | 2–4 | > 4 |
|---|---|---|---|---|---|
| He⁺ 1s × hydrogenic 2p, direct only | −3.248 | 4.000 | −0.324 | −1.275 | −1.649 |
| He⁺ 1s × Hartree 2p (exchange drops out exactly: φ_2p(0) = 0) | −3.284 | 4.076 | −0.356 | −1.305 | −1.623 |
| correlated wave function (part 4) | **−3.4026** | 4.3498 | −0.475 | −1.453 | −1.474 |

- For 2³S the weights span **0.61 α⁷m**, 1.6 times the anomaly's error bar (0.38). For 2³P they span 0.15.
- The differences sit at r₂ < 4 a.u.:
  - the real outer electron is pulled closer in than a hydrogenic one (Q₃ 4.65 against 4.00);
  - exchange alone moves the Hartree 2³S number by +0.23.
- So the correlated weight is needed. It is the one part 4 used, and it reproduces the exact Q₃ to 10⁻¹⁰.
- These tables test the weight, not the potential. The potential is the open part.

**What the remainder is made of there.** At r₂ = 1, 2, 3 and 4 a.u., T − Φ₇ is 0.74, 0.69, 0.65 and 0.63 times its leading half-power term a_c√s. That term comes only from core excitations far above the atomic scale. So it overshoots by 35–60%, and the rest of the remainder comes from the whole core spectrum, including excitations the size of the core. N3 found the same for RV1's model.

**What replaces the long-range potential at r₂ < 4 a.u.: nothing, in this task.**
- The n = 2 numbers use the long-range potential at every r₂, weighted with the correlated δ³(r₁) density.
- This is the natural extension of the published α⁷ operator, which has exactly this δ³(r₁)g(r₂) form at every r₂. Beyond α⁷ it is an assumption.

**Each correction as a number** (`n1_corrections.py`, part 9). Scaling law of each one's leading term (*judgment*, as in 4c), weighted with the correlated distribution of the remainder (computed), in α⁷m:

| Correction | 2³S (remainder −3.6465) | 2³P (remainder −3.4026) |
|---|---|---|
| multipoles beyond dipole, ⟨r₁²⟩/R² (an upper size) | −0.346 (9.5%) | −0.367 (11.0%) |
| core penetration (1s charge beyond R) | −0.034 (0.9%) | −0.054 (1.6%) |
| the outer electron's p·A coupling twice, α/R | −0.009 (0.2%) | −0.008 (0.2%) |
| its recoil, α/(2R) | −0.004 (0.1%) | −0.004 (0.1%) |
| its binding energy in the denominators, E_b α R (E_b = 0.15) | −0.015 (0.4%) | −0.015 (0.4%) |
| exchange in the weight (Hartree product, above; included in the correlated weight) | +0.228 | 0 exactly |
| exchange inside the potential, (∫\|R₁ₛR₂ₗ\|r²dr)² (a guess at the law) | −0.21 (5.8%) | −0.11 (3.1%) |
| **sum of magnitudes, without the exchange already in the weight** | **0.62** | **0.56** |

- Recoil is about 0.1% at every distance that matters. So the √s term survives the outer electron's recoil at this order, which was N5's question. The p·A coupling is as small.
- The large items are the multipoles and exchange inside the potential. Both sit mostly at r₂ < 4 a.u., and neither is computed here.

**A sized bound** (*judgment*, from scaling, not computed). Region by region:
- r₂ < 2 a.u.: there is no small parameter, so I count the whole part as uncertain: 0.41 (2³S), 0.48 (2³P).
- 2–4 a.u.: the dipole approximation of the core costs about ⟨r₁²⟩/R², with ⟨r₁²⟩ = 3/Z² = 0.75 a.u.² for He⁺ 1s. That is 5–19% across the band; I take 10%, giving 0.18 (2³S) and 0.15 (2³P).
  - This is the low-frequency size. The high-frequency part of the remainder involves smaller core distances and is less sensitive.
- Beyond 4 a.u.: ≲ 3%, i.e. 0.04.
- Sum: about **0.6 α⁷m** for both states.
- Three estimates land at the same size:
  - this region-by-region bound;
  - the sum of the corrections above (0.62 and 0.56);
  - the spread of the weights (0.61 for 2³S).
- So I take **u_model ≈ 0.6 α⁷m** for the n = 2 remainders, as a *judgment*. The numerical u (≤ 1.5 × 10⁻⁵) is negligible beside it.

**So** (*judgment*): the n = 2 remainders, −3.65 and −3.40 α⁷m, match the anomaly in sign and size. But the match sits inside a model uncertainty of about ±0.6 α⁷m, which is larger than the anomaly's own error bar. The long-range potential can neither confirm nor refute the lead at n = 2. That needs a two-electron treatment of the retarded exchange at r₂ ≲ 4 a.u. (section 6).

## 4e. RV2's remaining limit targets (`n1_halfpower.py`, `n1_n10.py`, run 2)

The owner's Done-when (2026-12-15) adds two of RV2's targets to the limits of section 3.

- **The half-power coefficient** (*exact*, SymPy).
  - If α₁(iξ) contains c ξ^{−9/2} at large ξ, then part 1's formula U(s) = −s⁻⁵∫dξ α₁(iξ)ξ⁻²b(ξs) gives a_c = −(3π/4) c M_b(−11/2). Here M_b is the Mellin transform of b, continued analytically: M_b(−11/2) = 424√2√π/231 exactly.
  - With c = 8/3 this gives a_c = **−848√2π^{3/2}/231 = −28.908**, RV2's value. The difference simplifies to 0.
  - c = 8/3 is checked on the 1s response used in the numerics (*estimate*): ξ^{9/2}[α₁ − 1/ξ² + (4/3)/ξ⁴] = 2.5422, 2.6256, 2.6535, 2.6625, 2.6653 at ξ = 10³ … 10⁷, extrapolating to 8/3 within 3 × 10⁻⁶.
  - The grid remainder over a_c√s rises towards 1 as s → 0: 0.910 at s = 10⁻³ and 0.962 at 10⁻⁴. The approach goes like √s ln s, i.e. the next term is O(s ln s).
- **The eight published n = 10 values** of RV2 REPORT 2.9 (*estimates*). Hydrogenic n = 10 orbitals of charge 1, Z = 2 core, unit 2R∞c; T from N1's grid. Values in kHz:

  | Quantity | published | N1 |
  |---|---|---|
  | whole potential, 10G | 62.686 | 62.6857 |
  | whole potential, 10H | 20.486 | 20.4863 |
  | ΔV″_ret D–F, F–G, G–H | −2.397, −1.223, −0.714 | −2.3973, −1.2234, −0.7135 |
  | ΔV″_ret H–I, I–K, K–L | −0.453, −0.304, −0.213 | −0.4525, −0.3042, −0.2134 |

  - All eight agree to the last printed digit; the largest difference is 0.48 Hz.
  - The published values are as RV2 transcribed them (Babb and Spruch via Drake 1989; Au and Mesa via Drake and Yan 1992, Table XXIII). I did not re-read those papers, and there is no blind second copy.
  - This is N1's own grid (imaginary frequency), not RV2's real-frequency code. So the potential, coded twice, matches the published evaluations.

## 5. What this means (*judgment*)

- The function RV2 transcribed is now derived from QED diagrams in code. The route is of the same kind as Babb and Spruch's (Coulomb-gauge time-ordered diagrams; N5 found AFS used dispersion theory), but the code is my own and their paper is not open, so I could not compare step by step. The literature potential, RV1's model and N3's check are all special cases of one formula, `E = −(1/2π)∫dξ α_A α_B Tr[G² − G_L²]` with α_B = 1/ξ².
- Nothing in the derivation is specific to large distances except the two physical assumptions: a dipole core and a static outer electron that does not overlap the core. That is the frozen-core long-range picture. For 3D (ρ = 4–13 a.u.) it is good to a few per cent (RV2 section 2.7, and Y20's α⁶ numbers). For n = 2, where half of the 2³S remainder comes from r₂ < 4 a.u. (RV2 2.6), it is not derived, and the next run must say what replaces it there.

## 6. What stays open after run 2

N1's "Done when", in the owner's wording of 2026-12-15, item by item:

- the kernel as a function: section 2; RV2's targets: section 3, 4 (T at RV2's ten s, within RV2's 10⁻⁶) and 4e (a_c, the eight n = 10 values);
- r₂ < 4 a.u.: split by region, what replaces the long-range form there (nothing), and a bound with u: section 4d (u_model ≈ 0.6 α⁷m, *judgment*);
- each correction as a number: 4c (3d) and 4d (n = 2), including recoil and the √s question;
- the remainder with u for 2³S, 2³P, 3³D₁ and 3¹D₂ (hydrogenic 3d, with the expected difference from a real 3d stated and computed): 4b, 4c, 4d;
- the 3D comparison for both multiplicities, all three routes, the DO97 interference shift bracketed, the interval and the correlation, and no single verdict: 4c;
- claims at `derived` (P-054 to P-057); N1c is in TASKS.md.

Still open:

1. **N1c**, the blind check (TASKS.md).
2. **The inner region at n = 2** (section 4d). Proposed as a follow-up task; no entry was added, so the owner decides. Three possible routes:
   - (a) In NRQED terms: the kernel's first term beyond α⁷ is the operator (4Z⁵a_c/(3π²)) α^{1/2} ⟨4πδ³(r₁) r₂^{−1/2}⟩ α⁷m, a half-integer power. Does NRQED with the scale m α^{1/2} produce a matching term with a two-electron wave function?
   - (b) A two-electron evaluation of the T, SS and CT classes at r₂ ≲ 4 a.u., with the full e^{ik·r} couplings of both electrons and exchange in the potential.
   - (c) At least the core's quadrupole term.
3. **N2b** can use the long-range function as it stands. The inner-region caveat carries over, scaled with Z.
4. **3D**: nothing more from theory at this level. The open question there is experimental (the LU16–HU18 interval).

The items below are run 1's plan, kept for the record. Items 1–4 are done (sections 4b, 4c, 4d); item 5 is done in run 2.

Items 1–2 were done as a first pass late in run 1 (section 4b): keep them, and add a better treatment of r₂ < 4 a.u.

1. **2³S and 2³P with the project's wave functions** (done, first pass). `helium/wavefunctions/states.py` (task H3) gives Ψ(r₁ = 0, r₂) for 2³S and 2³P in exact arb arithmetic (see its docstring: "δ³(r1) sets r1 = 0"). States are built by `solve_state(name, omega)` (as in `helium/checks/h3/run_h3.py --state 2^3S --omegas 6 8 10 …`; no solved state is committed). `TripletState._delta_r1_function()` returns the m-averaged |Ψ(0, r)|² as a `RadialSum` Σ c rⁿ e^{−λr}, and ⟨4πδ³(r₁) g(r₂)⟩ = 8∫ r² D(r) g(r) dr / (xᵀSx) (docstring: Q₃ = 8∫ r D dr/s). Because D is a sum of rⁿe^{−λr} and the kernel of section 2 is a sum of e^{−2u}, e^{−u} and powers, the r₂-integral can be done in closed form for each ξ, leaving one ξ-integral against α₁(iξ): a quadrature route with no s-grid at all (suggested, as a second route for N1c or a refinement; the power terms are integrable for these triplet weights, since Ψ(0, r₂) vanishes at r₂ = 0, but they must be subtracted to get the parts beyond α⁶ and α⁷). Form the radial weight w(r₂) = ⟨δ³(r₁)⟩-normalised density of the outer electron at r₁ = 0, check that it reproduces PYP21 Table 4's Q₁, Q₃, Q₅₂ (as RV1 did with its own code), and average T(s) − Φ₇(s) (remainder beyond α⁷) with the formula E = (2Z/(3π²))⟨4πδ³(r₁) T(Z²αr₂)/r₂⟩ α⁷m (RV1 FINDINGS 3.1; check the normalisation against RV1's 2³S row first: model −3.426, complete −3.647). Use T total from `n1_kernel_numerics.py` on a grid in ln s (0.0002 to 30; RV2 found linear interpolation biases by 3–6 × 10⁻⁵, so use a 6-point or spline rule) and Φ₇ from section 3. u: quadrature and grid (two grids), plus basis size (two bases), per PREREGISTRATION.md section 2.
2. **Report the n = 2 numbers split by region of r₂** (done, section 4b: 60% of the 2³S remainder from r₂ < 4 a.u.). What is still missing is a treatment of that region beyond the long-range form. A first measure of the penetration error: replace the frozen 1s response by the response weighted with the true density at the nucleus (that is what the δ³(r₁) form does) and compare with the hydrogenic-orbital result.
3. **3D.** No D-state solver exists in the project. Use hydrogenic 3d (charge 1; quantum defect 0.003) for both 3³D₁ and 3¹D₂ (spin-independent shift), and give the expected size of the non-hydrogenic correction from the α⁶ test (RV2 2.4: 1–2%). Expected: beyond α⁶ −0.866 α⁷m = −0.118 MHz (RV2); CT's share follows from the table above.
4. **Comparison.** With the anomaly (2³S −3.505(384) α⁷m; 2³P from A1 with the 2024 2³S₁–2³P₀ value, RV2/H0) and with the three 3D routes of RV2's table 1.6–1.7 (Luo, Dorrer, Huang) and the 3¹D₂–3³D₁ interval, correlation 0.25 between the triplet routes. Do not quote a single 3D verdict while the interval is off by 3.7σ (RV2).
5. Then: claim at `derived` for the n = 2 and 3D numbers; add the blind checker task **N1c** to TASKS.md (from the claim statement and the literature only: re-derive the CT ordering sum and the identity with the printed potential, recompute T(s) at five s and the 2³S average).

## 7. Files

| File | Content |
|---|---|
| `n1_kernel_derivation.py`, `_output.txt`, `.json` | part 1, exact: orderings, gauge structure, Wick identities, propagators, the CP form, the Mellin identity with AFS, the limits by class (15 s) |
| `n1_kernel_numerics.py`, `_output.txt`, `.json` | part 2, estimates: T(s) by class at RV2's ten s values, against RV2 and N3 (3 min) |
| `n1_tgrid.py`, `_output.txt`, `.json` | part 3, estimates: T(s) on 41 points (run in three parallel parts and merged: `--part LO HI TAG`, `--merge`) |
| `n1_averages.py`, `_output.txt`, `.json` | part 4, estimates: hydrogenic averages (check against RV2) and the project's 2³S, 2³P (`--states 6 8 10`, 5 min) |
| `tests/test_n1_kernel.py` | re-runs part 1 in a temporary directory and checks its key lines; checks the committed numbers; recomputes one point of part 2; checks the grid and the averages (6 tests) |
| `n1_3d.py`, `_output.txt`, `.json` | part 5 (run 2), estimates: hydrogenic 3d by class; model 3d orbitals (finite differences); the comparison with RV2's routes (1 min) |
| `n1_inner.py`, `_output.txt`, `.json` | part 6 (run 2), estimates: the n = 2 remainders by region of r₂; simpler weights; the share of the half-power term (3 min) |
| `n1_halfpower.py`, `_output.txt`, `.json` | part 7 (run 2): a_c from N1's formula (exact); the response's ξ^{−9/2} tail and the grid's approach to a_c√s (estimates) |
| `n1_n10.py`, `_output.txt`, `.json` | part 8 (run 2), estimates: the eight n = 10 values of RV2 REPORT 2.9 from N1's grid |
| `n1_corrections.py`, `_output.txt`, `.json` | part 9 (run 2), estimates: each correction to the long-range potential sized by its scaling law, for 3d, 2³S and 2³P (1 min) |
| `tests/test_n1_levels.py` | checks the committed numbers of parts 5–9; recomputes the 3d class split, one model orbital's quantum defect, the Q₃ of the product weights, a_c (exact) and the 10G value (8 tests) |
