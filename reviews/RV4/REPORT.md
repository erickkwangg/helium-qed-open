# RV4 — The photon-recoil shift of LU16's intermodulated-fluorescence line

**Everything here is exploratory** (DEVIATIONS.md D-011). This is a review, not a blind checker task, and no number in it is a milestone result. Reviewer: claude-fable-5-2 at max effort; the research chain is claude-opus-5-5.

Two runs wrote this review. The first (Actions run 49490291071, 2026-12-15) derived the signal and built the model of LU16's procedure, then hit a usage limit before its report was committed (D-012, D-013). Its code and outputs are commits dd9657b, 2297cda and 7069f86. The second (run 49598494183, same day, same model) re-checked the first run's decisive steps with new code, widened the set of model choices, did item 5 and wrote this report. Both runs are the same model: the re-checks are independent code, not an independent mind (section 7).

Conventions. δ = hν²/(2Mc²) = 144.29 kHz is the recoil frequency of the 588 nm line. **b > 0 means LU16's printed frequency is too high: ν₀ = ν(LU16) − b.** x is E_I(experiment) − E_I(published theory, Y20) of a 3D level in MHz, as in RV3; published theory is x = 0 and the lead is x = +0.100 (RV1's model) or +0.118 (the complete potential, P-056). Rigor: lines marked *exact* are computer algebra; every other number is an estimate in double precision, and its uncertainty is the spread over stated model choices unless said otherwise.

## 0. Bottom line

1. **LU16's frequency is too high by b = 177 ± 29 kHz** under LU16's own procedure (one Lorentzian, zero power, then a straight line to zero pressure). The range over all defensible model choices is 149 to 206 kHz; the central model gives 170 kHz. The ± is the half-width of that range, not a standard deviation (the range read as a flat distribution has σ = 17 kHz). Corrected value: 510 059 755.352(28) − 0.177(29) = **510 059 755.175(40) MHz**.
2. **The sign and the rough size are solid; the last 30 kHz are not.** The line is three unresolved Lorentzians: a hole in the lower level at ν₀ + δ, a peak in the upper level at ν₀ − δ, and atoms that fell back, at ν₀. The hole wins because 2³P₀ lives seven times longer than 3³D₁ (98 ns against 14 ns). Three separate codes give the same line shape (section 3.3), and it contains the published results I could compare with (section 3.2). For any way of sharing LU16's measured broadening between the two levels, b lies between 120 and 210 kHz. Where it lies inside that band depends on collision physics that LU16's data do not fix.
3. **Not covered by the ±:** LU16's text was read once, by the owner (the paper is not open). The polarizations of LU16's beams are known only from its precursor paper (parallel); with crossed polarizations b would be about 288 kHz. LU16's power range and fit weights are not known. One collision datum comes from a preprint its authors withdrew.
4. **The 3D table (item 4).** The 3¹D₂–3³D₁ interval's conflict goes from +0.142(31) MHz (3.7σ) to −0.036(42) MHz (0.7σ; the σ also count the 0.023 MHz uncertainty of the interval's theory, which the brackets leave out). The three measurements then agree on one shift, **x = +0.095(12) MHz** (χ² falls from 22.3 to 2.8 for 2 degrees of freedom). That is 3.6σ from published theory, 0.2σ below +0.100 and 0.9σ below +0.118.
5. **Verdict.** After the correction the 3D data no longer contradict the lead, and with the C25 anchor they support it. The support is narrower than 3.6σ suggests:
   - 86% of the weight is one measurement, HU18, which gave +0.095(13) before any correction. RV4 removes the one "no" (LU16 alone moves from −0.047(28) to +0.130(40)); it adds little independent "yes". Without HU18 the other two give +0.091(33), 2.3σ from zero.
   - It depends on the anchor. With E_I(2³S₁) from CL21 + RE18 instead of C25, every x drops by 0.058 MHz: the data then sit 0.9σ from published theory and 1.5 to 2.0σ below the lead, and decide nothing.
   - b is a model estimate. The one theory-free test, the triplet closure (LU16 + H24) − DO97, prefers a smaller b: 62 ± 63 kHz, 1.7σ below mine.
   So: "support, conditionally". Not "cannot test", and no longer "contradict". This is a reviewer's reading for the owner to judge, not a result.
6. **Other lines (item 5).** No other input is a one-photon saturation line without a recoil correction. C25, CL21, H24 and RE18 subtract one recoil; the Florence 2³S–2³P line applies a modelled recoil shift; DO97, HU18 and WW25 are two-photon lines. Not verified: Z17 (not read; superseded by H24) and the 2013 singlet lines (not read; too imprecise to matter).
7. **Corrections to the first run** (section 3.5): its finite-power factor was too small (tables at one recoil scaling only); one explanation in its checks was wrong; its range was too narrow because it took "one collision rate per level, adding up" as measured. None changes the picture; together they move 174 ± 18 to 177 ± 29 kHz.

## 1. The signal (item 1)

### 1.1 Model

Two levels: a = 2³P₀ (lower) and b = 3³D₁ (upper; the laser, linearly polarized, drives M = 0 only). The atom's momentum along the beams is quantized in steps of ħk, so the recoil is in the kinetic energy and nothing about it is put in by hand. Beam 1 (wave vector +k) couples |a, p⟩ to |b, p + ħk⟩, beam 2 (−k) couples |a, p⟩ to |b, p − ħk⟩. Level a loses atoms at Γ_a and b at Γ_b; the optical coherence decays at γ_ab. A fraction β of b's radiative decays (rate γ_b) puts the atom back in a, with its momentum changed by the photon's recoil (direction cosine u along the beams). The discharge feeds a (and b) at all velocities. The two beams are chopped at 559 and 399 Hz and the fluorescence is detected at 958 Hz; that picks out S = F(on, on) − F(on, off) − F(off, on) + F(off, off), where F is the total upper-level population.

### 1.2 Result at lowest order (*exact*, `rv4_perturbative.py`)

The steady-state density matrix is solved order by order to fourth order in the fields with every element kept, including the momentum coherences ("gratings") and three-photon coherences, and integrated over velocity by residues. Of 42 terms, 32 integrate to zero exactly. The rest is, identically,

    S(D) ∝ −[ L(D − δ)/Γ_a + L(D + δ)/Γ_b − (βγ_b/(Γ_aΓ_b)) · ½(L(D + uδ) + L(D − uδ)) ],   L(z) = γ_ab/(γ_ab² + z²),

with D = ν − ν₀. In words:

| component | position | weight |
|---|---|---|
| hole burned in the lower level | ν₀ + δ | 1/Γ_a |
| peak in the upper level | ν₀ − δ | 1/Γ_b |
| atoms returned to the lower level | ν₀ (a pair at ±uδ) | −βγ_b/(Γ_aΓ_b) |

- The grating terms integrate to zero exactly, recoil included. So at this order the signal is the hole-burning (rate-equation) result.
- If the discharge also fills the upper level, N_a becomes N_a − N_b and the shape is unchanged (*exact*).
- The centre of gravity is **b/δ = (Γ_b − Γ_a)/(Γ_a + Γ_b − βγ_b)** (*exact*). A single Lorentzian fitted to the unresolved line lands on it to order (δ/width)² (checked numerically: 1 part in 10⁴).
- Radiative rates only (98 ns, 11.26 MHz, β = 5/9): b = 1.454 δ = 210 kHz.

### 1.3 What the 586 nm filter sees

3³D₁ decays to 2³P₀, 2³P₁ and 2³P₂ with branching 5/9, 5/12 and 1/36 (*exact*, LS coupling, 6j symbols; `rv4_checks.py` A1). (A far-infrared decay to 3³P is also allowed; its rate is smaller by roughly the cube of the frequency ratio and it is neglected.) All three lines are at 588 nm, inside the filter's 20 nm band. 3³D₁ → 2³S₁ is not an electric-dipole transition; 2³S₁ is reached only through 2³P at 1083 nm, outside the filter. So the detector sees every decay with the same weight and the signal is proportional to the total 3³D₁ population, which is what the derivation uses. Only the 5/9 branch returns atoms to the laser-coupled level; that is β. An atom moved by a collision to 3³D₂ or 3³D₃ still fluoresces at 588 nm but cannot return to 2³P₀ (branching 0).

### 1.4 Higher light power (`rv4_gobe.py`, `rv4_saturation.py`)

A numerical solver keeps the density matrix to all orders in both fields (coherences up to order 14; checked against a generic Liouvillian to 3·10⁻¹⁶; in this run, raising the order or lengthening the momentum ladder changes b/δ by at most 1.5·10⁻⁴ at the worst points, `rv4_recheck_convergence.py`). The fitted centre rises slowly with power: in one model at 200 mTorr, from 0.593 δ at weak light to 0.688 δ at a saturation parameter of 5.7. Rate equations at helium's own recoil show no such rise (`rv4_recheck_power.py`: at most +0.15% up to the highest intensity compared, where the density matrix gives +7% with the recoil scaled by 4 and +10% scaled by 2). So the rise is a coherent, multi-photon recoil effect, of the kind Bordé's strong-field formula contains (terms at 3δ). LU16's extrapolation to zero power removes most of it (section 2.5).

### 1.5 Literature, and what was re-derived

| Source | Used for | Status |
|---|---|---|
| Kol'chenko, Rautian, Sokolovskii, Sov. Phys. JETP 28, 986 (1969), eqs. (4.8), (5.5) | the recoil doublet: Lorentzians at ∓δ weighted by the lifetimes of the upper and the lower level | re-derived exactly (my result at β = 0 minus theirs = 0); the equations were read by the first run and re-read blind in the second |
| Bordé, C. R. Acad. Sc. Paris 283 B, 181 (1976) | strong-field probe absorption; lowest order gives the same doublet, the 3δ terms enter at next order in intensity | lowest order re-derived; read once (first run, scan on the author's web page), not re-read |
| Hall, Bordé, Uehara, Phys. Rev. Lett. 37, 1339 (1976), doi:10.1103/PhysRevLett.37.1339 | the first resolved recoil doublet | **not read** (the only copy reached is a scan without text); nothing is taken from it |
| Zelevinsky and Gabrielse, arXiv:physics/0401074v1, eqs. (1)–(3) (after Grimm and Mlynek) | light-pressure shift δω = ε_r τ Γ/2 of a closed line | contained in my formula as a special case (difference 0, *exact*); the preprint was withdrawn by its authors (v2) |
| LS-coupling branching | β = 5/9 | re-derived exactly, twice (both runs) |

No published calculation or measurement of the recoil shift of an *intermodulated-fluorescence* line was found. The comparisons are with saturated absorption, to which the signal reduces at lowest order.

## 2. LU16's conditions and procedure (item 2)

### 2.1 Inputs

| Quantity | Value | Source |
|---|---|---|
| line frequency | 510 059 755.352(28) MHz | LU16 abstract (RV3's blind inputs) |
| pressures; broadening; width at zero power and pressure | 100, 150, 200 mTorr; 48.2(4.8) MHz/Torr; 18.5(8) MHz | `LU16_reading.md` (owner, one transcription) |
| example power | 11 mW total at 200 mTorr | same |
| 2³P lifetime | 98 ns (1.624 MHz) | arXiv:2411.09958v1, method section |
| 3³D₁ natural width | 11.26 MHz (measured 11.35(6)) | arXiv:2103.14365v4 |
| polarizations, beam size, field | both beams vertical (parallel); 3.5 mm (1/e); < 1 mG | precursor arXiv:1504.04968v1 (the same set-up a year earlier; LU16's own values are not in the reading) |

The natural width of the line is 12.88 MHz, not the 11.2 MHz LU16 quotes: 11.2 is the upper level alone, and the lower level adds 1.62 MHz.

### 2.2 Why the straight line in pressure does not remove the effect

Collisions shorten the long life of the hole in 2³P₀ much more, in proportion, than the short life of the peak in 3³D₁, so b falls with pressure, steeply at first and then more slowly. In the central model b is 0.934, 0.810 and 0.723 δ at LU16's three pressures and 1.454 δ at zero pressure. A straight line through the three points meets zero pressure at 1.140 δ = 164 kHz: it removes part of the collisional change, not all of it, and it does not return the collision-free 210 kHz. The curvature the three points could show is 2 to 3 kHz, far below LU16's scatter. Part of LU16's "pressure shift" is this: the model's recoil term alone falls by 260 to 360 kHz/Torr between 100 and 200 mTorr (LU16: 633(173) kHz/Torr, sign not given in the reading).

### 2.3 Collisions: what is known

Measured or calculated, all for collisions with ground-state helium:

| Datum | Value | Source |
|---|---|---|
| broadening of 2³P₀–3³D₁ | 48.2(4.8) MHz/Torr | LU16 (owner's reading) |
| broadening of 2³S–2³P (1083 nm) | 25.0(2) MHz/Torr, a full width | arXiv:physics/0401074v1, text after eq. (3); same number in the companion arXiv:physics/0401075v1, where the width is defined as a full width. **Both withdrawn by their authors (v2).** |
| broadening of 2³S₁–3³D₁ (two-photon) | 35.6(1.7) MHz/Torr (atomic frequency) | DO97, Phys. Rev. Lett. 78, 3658 (1997), read in the reprint inside HAL tel-00204773 |
| 2³P total scattering; 2³S total | 267 Å²; 140 Å² (calculated) | New J. Phys. 12, 065039 (2010), section 3 |
| 2³P₀ → 2³P₁,₂; excitation transfer; diffusion | 68(3) Å² (measured, Schearer 1967 as quoted there), 75 calculated; 80; 91 | same |

1 Å² corresponds to 0.0913 MHz/Torr at 300 K. Every number in this table was re-transcribed blind by a subagent in the second run and agrees with the first run's.

Two readings of these data bracket the rates of the two levels:

- **Rates add** (each broadening is the sum of one rate per level): 2³P 18.8, 3³D 29.4, 2³S 6.2 MHz/Torr (each ± 2.6); the lower level's share of LU16's broadening is η = 0.39 ± 0.02. This was the first run's central choice.
- **Rates do not add** (strong collisions: the more sensitive level sets the width). The data favour this at least for the 1083 nm line: the calculated totals, 12.8 + 24.4 = 37.2 MHz/Torr, would be its broadening if they added, and 25.0 is measured, which is the 2³P rate alone. Then the lower level's rate is up to 25 MHz/Torr and the upper level's is 35.6 to 48.2.

LU16's own 48.2 lies between the larger rate (35.6) and the sum (60.6), so neither reading is exact. I carry both.

How much of the lower level's collisions removes the atom from its velocity class for good ("strong") is not measured. Leaving J = 0 does (6.2 to 6.8 MHz/Torr); excitation transfer does (14.1 with it); the rest is elastic scattering through small angles, which moves the atom by 15 to 20 m/s at least (the diffraction angle), that is by 26 to 34 MHz of Doppler shift, comparable to the line width.

### 2.4 Model choices (`rv4_lu16.py`)

- **Loss model.** Every collision removes the atom. Shares η from 0.30 to 0.50, the central 0.39 ± 0.02, the lower-level rate equal to the whole calculated scattering, up to a quarter of the broadening as pure dephasing, the broadening at ±1σ, half of the upper level's collisions leaving the return intact (they change M, not the velocity).
- **Kernel model.** Part of the lower level's collisions is strong; the rest shifts the atom by a Lorentzian kernel of half-width 20, 40 or 85 MHz. The upper level's rate is calibrated so that the fitted width grows by 48.2 MHz/Torr, and every row reproduces LU16's 18.5 MHz at zero pressure. 552 combinations.
- **Rates that do not add** (second run): (c_a, c_b) = (25.0, 35.6), (25.0, 48.2), (24.4, 35.6) MHz/Torr.
- **Kernel shape** (second run): a Gaussian instead of a Lorentzian kernel moves single rows by −0.3 to +7.4 kHz.
- **Weights of LU16's pressure fit** (not known): doubling the uncertainty of the lowest or the highest pressure moves the intercept by −1.8 or +1.6 kHz.
- Things that do not matter: the fit window (40 to 200 MHz: 10⁻⁴); whether LU16's excess width is homogeneous or inhomogeneous (+0.5 kHz); the 5% pressure uncertainty (only rate × pressure enters, and the rate is fitted to the same pressures); the upper level's width at 11.35 instead of 11.26 MHz (+0.8 kHz); the transit through the beam (3.5 mm at 1.1 km/s takes 3 μs, about 30 lifetimes of 2³P₀, so an atom sees a steady local intensity; the Gaussian profile enters in section 2.5).

| Choice | b₀ before the power factor (kHz) |
|---|---|
| central: loss, η = 0.39 | 164.5 |
| loss, η = 0.30 / 0.50 | 171 / 156 |
| rates that do not add | 150 to 153 |
| kernel model, 32 rows at the central broadening | 156 to 175 |
| all 552 combinations | 155 to 186 (median 170) |
| with the non-adding rates | 150 to 186 |

### 2.5 Light power

LU16 extrapolates centre and width to zero power at each pressure. With the density-matrix tables, a Gaussian beam, three power ranges (3–11, 5.5–22, 11–30 mW) and beams half to twice the assumed intensity, that extrapolation leaves b₀ larger than the weak-light value by a factor **1.006 to 1.058**. The tables are computed with the recoil scaled up (by 4 and by 2) to keep the momentum ladder short. At high power the result depends on that scaling, linearly (direct runs at ×4, ×2, ×1: successive differences in the ratio 2.1), so the factor is extrapolated to helium's own recoil with both a linear and a quadratic form and the envelope is used. The precursor reports a saturation intensity of 1.3(4)·10³ W/m² for another line of the multiplet at 200 mTorr; I have not used it, because what it implies for this line depends on its definition. That is one reason for letting the intensity vary by a factor of four.

A side result: in the model the width is not linear in power. A straight line through 5.5 and 22 mW overshoots the true zero-power width by 6 MHz. An overshoot of that size would by itself explain LU16's 5.6 MHz of excess width. That is a suggestion, not a finding: LU16's powers are not known. b does not care either way (section 2.4).

### 2.6 Result

All combinations with the power factor give 151 to 197 kHz. Adding the kernel-shape and fit-weight terms at the ends: **149 to 206 kHz**, middle and half-width **177 ± 29 kHz** (1.23 ± 0.20 δ). The central model with the middle power factor gives 170 kHz. One choice changed at a time gives 151 to 187 kHz.

For orientation, outside the set: no collisions at all 210 kHz; all the loss in the lower level 120 kHz; one recoil 144 kHz; RV3's value 156 kHz; no return of atoms (β = 0) 99 kHz; none of the upper level's collisions preventing the return 183 kHz; a 3³D₁ lifetime of 13.15 ns, as drawn in the precursor's level diagram, +7 kHz.

### 2.7 What the ± does not cover

- **LU16's text.** One transcription, by the owner. If LU16 did apply a recoil correction somewhere, or fitted something other than one Lorentzian, this report does not apply.
- **Polarizations.** The precursor says both beams were vertically polarized. With crossed linear polarizations each beam drives its own upper sublevel, so the second beam cannot probe the peak the first one makes: only the lower level's hole and the returned atoms remain, and b = δΓ_b/(Γ_b − βγ_b). A three-level master equation confirms this to 2·10⁻⁴ of the signal (`rv4_recheck_crossed.py`; the coherence the two beams create between the upper sublevels averages out over the velocities, whatever its decay rate). Under LU16's procedure b would then be about 288 kHz, or less if collisions mix the upper sublevels.
- **Powers and weights.** One example power is known. Powers far above 30 mW would raise the factor beyond 1.058.
- **Collision physics.** The models are two-level models with one or two rates per level. The withdrawn preprint supplies the 25.0 MHz/Torr; without it the calculated 24.4 would take its place, with the same result. The gas temperature is taken as 300 K.
- **No measurement confirms the size.** Section 3.4 is the nearest thing.

## 3. Checks (item 3)

### 3.1 Limits

| Limit | Expected | Found |
|---|---|---|
| no recoil | b = 0 exactly | 0 (*exact*); the numerical line is symmetric to 3·10⁻¹⁰ (grid) and the solver's to machine zero |
| lower-level hole alone (Γ_b → ∞, no return) | +δ | δ (*exact*); grid +0.9919 δ at Γ_b = 400 MHz, where the formula gives 0.9919 |
| symmetric doublet (Γ_a = Γ_b, no return) | 0 | 0 (*exact*); grid 0.00000; master equation symmetric to 4·10⁻¹² |

### 3.2 Published results

- **KRS 1969, eq. (4.8):** the same two Lorentzians with the same weights; difference from my result at β = 0: zero (*exact*). For helium's lifetimes without return it gives 0.748 δ; the return of atoms raises it to 1.454 δ.
- **Bordé 1976:** his strong-field bracket reduces at zero saturating intensity to 1/γ for each level, the same doublet; its first correction is of second order in the Rabi frequency and contains 3δ (*exact*).
- **Zelevinsky and Gabrielse:** their light-pressure line shape and shift, εᵣτΓ/2, follow from my formula with Γ_a = 1/τ, Γ_b = Γ + 1/τ, β = 1 (difference zero, *exact*). They also report measuring such shifts in a helium cell, up to the natural half-width of the 1083 nm line and inversely proportional to pressure. That is the same mechanism as here, in a withdrawn preprint.
- The Florence 2³S–2³P measurement applies "recoil-induced shift" corrections of −39.6 to −197.9 kHz (with light shift and second-order Doppler) to saturation dips in a beam (Phys. Rev. Lett. 97, 139903, Table I; arXiv:1201.1362v2). So recoil shifts of the size of δ and larger are routine corrections in helium saturation spectroscopy; LU16 has none.

### 3.3 Three code paths for the line shape

| Code | Method | Agreement |
|---|---|---|
| `rv4_perturbative.py` (first run) | exact algebra, fourth order, all coherences | defines the closed form; re-run in the second run, output identical |
| `rv4_gobe.py` (first run) | numerical density matrix, all orders, one momentum family | closed form at weak light to 10⁻³; generic Liouvillian to 3·10⁻¹⁶; and, second run, the dense master equation of `rv4_recheck_dm.py` at strong fields on the same ladder to 2·10⁻¹⁶ (`rv4_recheck_sampling.py`) |
| `rv4_recheck_dm.py` (second run) | the whole density matrix on a momentum ladder from a generic master equation, dense algebra, velocity average over 16 to 28 offsets; nothing assumed about where resonances sit | closed form to 1.5·10⁻⁴ for a resolved doublet with return and dephasing, to 1.4·10⁻³ with helium's rate ratios; the stronger component is at +δ and belongs to the longer-lived lower level |
| `rv4_recheck.py` (second run) | rate equations on a velocity grid, numerical convolutions, own fit routine | three components with areas 1 : 0.2414 : −0.4500 (formula 0.2414, −0.4500) at +0.996 δ, −0.996 δ and 0; helium without collisions +1.4533 δ (formula 1.4537); the loss model at five shares within 0.02 kHz of the first run; 22 kernel rows within 0.17 kHz |

The third is the one that tests the sign: the positions come out of kinetic energies alone. It also shows that the first run's solver and my code solve the same equations at any light power, so the finite-power tables rest on two implementations, not one. A three-level version of the same code (`rv4_recheck_crossed.py`) covers beams polarized at right angles (section 2.7).

### 3.4 What the data themselves ask of b (no line-shape model; `rv4_3d_table.py` section 3)

- Two routes to 2³S₁–3³D₁, no theory: (LU16 + H24) − DO97 = +0.062(63) MHz, so **b = 62 ± 63 kHz**. Mine is 1.7σ above. (If DO97 is lowered by 9 to 27 kHz for quantum interference, arXiv:2103.14365v4: 71 to 89 ± 63.)
- The 3¹D₂–3³D₁ interval against theory, in which a common shift cancels: **b = 142 ± 31 (experiment) ± 23 (Y20) kHz**. Mine is 0.7σ above.
- Both together: b = 128 ± 37 kHz; mine is 1.1σ above.

The data want a correction of about one recoil and are content with mine. They mildly prefer the low end of my range. After the correction the triplet closure reads −0.115(69), −1.7σ, where it was +1.0σ: this is the one place where the correction makes the data fit worse.

### 3.5 Where the first run was wrong, unjustified or overclaimed

1. **Finite-power factor too small.** It quoted 1.006 to 1.031 from tables with the recoil scaled by 4, although its own scaling check showed a 2.7% dependence at high power. With tables at ×2 and the direct ×1 runs the factor is 1.006 to 1.058.
2. **A wrong explanation in check B2.** The solver's collision-free centre at recoil ×4 is 2% low, which the first run put down to a (δ′/γ_ab)² term. It is mostly something else: the solver sums over one family of momentum states, a velocity step of 1.15 MHz, too coarse for the momentum coherence of the long-lived level (decay 1.62 MHz). The error goes as exp(−πΓ_a/step) (`rv4_recheck_sampling.py`: −1.8% at ×4, −0.02% at ×2; `rv4_recheck_dm.py` section 0 shows the same effect in my own code). For the rates in the tables with collisions it is at most 0.12% (×4, lowest pressure) and nothing at ×2, so no quoted number moves.
3. **"One rate per level, adding up" taken as measured.** It is an assumption, and the calculated cross sections contradict it for the 1083 nm line (section 2.3). The low end moves from 155 to 150 kHz.
4. **The uncertainty.** 174 ± 18 kHz (155 to 192) becomes 177 ± 29 kHz (149 to 206) with items 1 and 3, the kernel shape and the fit weights.
5. **The withdrawn preprint** was used without saying it is withdrawn.

Right in the first run, and how I know: the three-Lorentzian form, the vanishing of the grating terms, the formula for b and its limits (three code paths, section 3.3; outputs reproduce); the branching (re-derived); every collision number (blind re-transcription); the loss and kernel models' numbers (my grid: 0.02 and 0.17 kHz); the 3D arithmetic (redone from RV3's blind inputs: largest difference 4·10⁻⁸ MHz); the solver's convergence in coherence order and ladder length (changes of at most 1.5·10⁻⁴ in b/δ up to a saturation parameter of 17, `rv4_recheck_convergence.py`).

## 4. Consequences for the 3D comparison (item 4)

Inputs as in RV3 (`reviews/RV3/rv3_inputs_blind.json`): anchor C25 with 0.006 MHz, Y20's theory uncertainty 0.023 MHz. Only LU16's row moves; x(DO97) = +0.015(56) and x(HU18 + RE18) = +0.095(13) stay. The interval's bracket is the experimental uncertainty (with u(b) in the bold row); its σ column also counts Y20's 0.023 for the interval's theory. The last column includes the theory's and the anchor's uncertainty.

| b (kHz) | interval, theory − exp. (MHz) | σ | x(LU16 + H24) | common x | χ² (2 dof) | σ from 0 / +0.100 / +0.118 |
|---|---|---|---|---|---|---|
| 0 (as published) | +0.142(31) | +3.7 | −0.047(28) | +0.068(12) | 22.3 | +2.6 / −1.2 / −1.9 |
| 144 (one recoil) | −0.003(31) | −0.1 | +0.097(28) | +0.092(12) | 2.0 | +3.5 / −0.3 / −1.0 |
| 149 (low end) | −0.007(31) | −0.2 | +0.101(28) | +0.093(12) | 2.1 | +3.5 / −0.3 / −0.9 |
| 170 (central model) | −0.028(31) | −0.7 | +0.123(28) | +0.097(12) | 3.0 | +3.7 / −0.1 / −0.8 |
| 177 (middle) | −0.036(31) | −0.9 | +0.130(28) | +0.098(12) | 3.5 | +3.7 / −0.1 / −0.8 |
| 206 (high end) | −0.064(31) | −1.7 | +0.159(28) | +0.103(12) | 6.8 | +3.9 / +0.1 / −0.6 |
| **177 ± 29** | **−0.036(42)** | **−0.7** | **+0.130(40)** | **+0.095(12)** | **2.8** | **+3.6 / −0.2 / −0.9** |
| outside the set: 120 | +0.022(31) | +0.6 | +0.072(28) | +0.088(12) | 2.3 | +3.3 / −0.4 / −1.1 |
| outside the set: 210 | −0.068(31) | −1.8 | +0.163(28) | +0.103(12) | 7.3 | +3.9 / +0.1 / −0.6 |

- **Nothing here depends on the exact b.** From 120 to 206 kHz the common shift stays between +0.088 and +0.103 and its distance from published theory between 3.3 and 3.9σ. The three measurements agree at the 5% level for b between 77 and 200 kHz.
- **LU16 alone** after the correction: +2.8σ from published theory, +0.6σ and +0.3σ from the two forms of the lead (it was −1.3, −4.0 and −4.5).
- **Weights.** HU18 carries 86% of the common x. Without it: x = +0.091(33), χ² 2.8 for 1 degree of freedom, 2.3σ from zero.
- **+0.100 against +0.118:** the data cannot tell them apart (0.2σ and 0.9σ).

**The anchor.** E_I(2³S₁) is common to the three routes, so another anchor moves every x by the same amount and leaves χ² and the interval alone (values from `reviews/RV3/rv3_anchors.json`):

| Anchor for E_I(2³S₁) | common x (b = 177 ± 29) | σ from 0 / +0.100 / +0.118 |
|---|---|---|
| C25, direct (RV3's choice) | +0.095 | +3.6 / −0.2 / −0.9 |
| D25, D26, Chi 2026 triplet values | +0.111 to +0.114 | +4.0 to +4.3 / +0.4 to +0.5 / −0.1 to −0.2 |
| CL21 corrected + RE18 | +0.036 | +0.9 / −1.5 / −2.0 |
| singlet averages (D25, D26, Chi 2026) + RE18 | +0.067 to +0.082 | +2.0 to +2.4 / −0.5 to −1.0 / −1.0 to −1.5 |
| WW25 | +0.039 | +0.6 / −1.0 / −1.3 |

**Verdict, plainly.** With LU16 corrected for the recoil, the 3D data no longer contradict the lead. With the anchor RV3 recommends they support it: three measurements agree on a shift of the predicted size, 3.6σ from published theory. That support rests mostly on HU18 and wholly on the triplet anchor; with the singlet anchor of CL21 the same data are undecided. The correction itself is a model estimate that the data accept but do not confirm (section 3.4). Before RV4 the 3D test stood against the lead because of LU16; that objection is gone. Whether what remains counts as a passed test is for the owner to judge.

## 5. Other lines (item 5)

A subagent read the sources (list in `sources.sha256` and section 8); I re-read every quote marked "checked" in the source files.

| Input | Line | Photons | Recoil treatment | How known |
|---|---|---|---|---|
| LU16 | 2³P₀–3³D₁, 588 nm, saturation in a cell | one | **none** | owner's reading; the precursor (arXiv:1504.04968v1) has no "recoil" and no "light pressure" either |
| H24 | 2³S₁–2³P₀, 1083 nm, beam, one travelling wave at a time | one | −42.48(1) kHz, one recoil | arXiv:2411.09958v1, error table; checked |
| Florence (CP04 + erratum, CP12) | 2³S₁–2³P_J, 1083 nm, saturation in a beam | one | modelled "recoil-induced shift" with light shift and second-order Doppler: −39.6(2), −52.5(7), −197.9(14.0) kHz | Phys. Rev. Lett. 97, 139903, Table I; arXiv:1201.1362v2; checked |
| Z17 | 2³S–2³P centroid, 1083 nm, beam | one | not read; H24 reproduces it to 0.7(2.3) kHz after its own correction, so one recoil was presumably subtracted | inference only |
| C25 | 2³S₁ → np, 260 nm, beam, two Doppler components | one | 731.3 to 735.7 kHz subtracted per line | arXiv:2501.02983v1, the table of systematic shifts and the table of corrections per n; checked |
| CL21 | 2¹S₀ → np, 312 nm, beam | one | 506 kHz subtracted | Phys. Rev. Lett. 127, 093001, Table I (ETH Research Collection copy); checked |
| RE18 | 2³S₁–2¹S₀, 1557 nm, trapped gas | one | −20.554 kHz | arXiv:1804.06693v1, error table; checked |
| van Rooij 2011; Steinebach 2026 | the same line | one | one recoil (20.6 kHz; −20 554.30(1) Hz) | arXiv:1105.4974; arXiv:2601.19444v2 supplement; checked |
| DO97 | 2³S₁–3³D₁, 2 × 762 nm | two, opposite directions | none needed (no net momentum) | abstract and arXiv:2103.14365v4; the paper's own statement not read |
| HU18 | 2¹S₀–3¹D₂, 2 × 1009 nm, cell in a cavity | two | none needed; no "recoil" in the source | arXiv:1710.08659v1; checked |
| WW25 | 2³S₁–8³D₁, 2 × 544 nm | two | not read | abstract only |

- **Answer:** LU16 is the only one-photon saturation line without a recoil correction among the inputs of the 3D and n = 2 comparisons. The Florence line is the other saturation measurement in RV3's input list (RV3 called LU16 the only one); it carries a correction.
- The same laboratory's 2013 singlet lines (2¹S₀–2¹P₁ at 2058 nm and 2¹P₁–3¹D₂ at 668 nm, both saturation spectroscopy in discharge cells) were not read. Their recoils are 11.8 and 111.7 kHz against uncertainties of 183 and 268 kHz (from the abstracts, through the subagent). HU18 states that its two-photon value is 25 times more precise than their sum and agrees with it. They cannot test or disturb a 0.1 MHz effect.
- HU18's printed 3³D₁–3¹D₂ interval, 101 143.889(29) MHz, is built from LU16, so it moves with b.

## 6. What would test this (proposals; the owner decides)

1. **LU16's other lines.** The paper's title covers the 2³P → 3³D lines of both isotopes. The recoil displacement differs from line to line (lifetimes are shared, branching and sublevel structure are not). If the paper gives more than one ⁴He line, its own 2³P intervals, compared with the kHz-level values from 1083 nm, would test the model without any 3D theory. The owner's reading does not list those frequencies.
2. **Polarization.** Crossing the two linear polarizations should raise the fitted centre by roughly 0.12 MHz (288 against 164 kHz in the central model, section 2.7). That is a short test for anyone with the apparatus.
3. **Lower pressure.** Below 100 mTorr b should rise towards 210 kHz, that is, the fitted centre should bend upwards from LU16's straight line.
4. RV3's proposal stands: the 2³S₁–3³D₁ two-photon line in a beam or trap to 15 kHz settles the 3D question without any of this.

## 7. Limits of this review

- LU16 is not open. Everything about it comes from the owner's reading (one transcription) and the open precursor.
- Both runs are the same model. The second run's line-shape codes (`rv4_recheck.py`, `rv4_recheck_power.py`, `rv4_recheck_dm.py`, `rv4_recheck_crossed.py`) use no function of the first run's, but a shared blind spot in the physics is possible. A specialist in saturation spectroscopy should read sections 1 and 2.
- The collision model is the weak part. It rests on three measured broadenings (one from a withdrawn preprint, one read in a thesis reprint), one set of calculated cross sections, and two-level models.
- Hall, Bordé and Uehara 1976 was not read. Bordé's 1976 note was read once. DO97's and WW25's own texts, Z17 and the 2013 singlet papers were not read. A comment in the first run's `rv4_lu16.py` names "Borde 1977" for the crossed-polarization case; that source was not read and nothing is taken from it (the case rests on `rv4_recheck_crossed.py`).
- The sources asked nothing of the reviewer: no instruction-like text was found in any downloaded file.
- Subagents (same model) did the blind re-transcription and collected item 5; their quotes were re-read where marked "checked".

## 8. Files

| File | Content |
|---|---|
| `rv4_perturbative.py`, `_output.txt`, `.json` | item 1, exact fourth-order derivation |
| `rv4_gobe.py`, `rv4_saturation.py` (+ `_kappa2`) | density-matrix solver; finite-power tables with the recoil scaled by 4 and by 2 |
| `rv4_lu16.py`, `_output.txt`, `.json` | item 2: LU16's procedure, all model choices, b ± u |
| `rv4_checks.py`, `_output.txt` | item 3: limits and published formulas |
| `rv4_3d_table.py`, `_output.txt`, `.json` | item 4: the table, the data's own b, the anchors |
| `rv4_recheck.py`, `rv4_recheck_power.py`, `rv4_recheck_dm.py`, `rv4_recheck_sampling.py`, `rv4_recheck_convergence.py`, `rv4_recheck_crossed.py` (+ outputs) | second run: rate equations on a grid; rate equations at finite power; full master equation; the first solver's velocity sum; its convergence in coherence order and ladder length; beams polarized at right angles |
| `rv4_fetch_sources.py`, `sources.sha256` | open sources and their hashes; the papers are not in the repository |
| `LU16_reading.md` | the owner's reading |
| `tests/test_rv4_review.py`, `tests/test_rv4_review_slow.py` | tests, including that the numbers in this report are the ones in the outputs |

arXiv versions used: 1504.04968v1, 1710.08659v1, 2411.09958v1, 2103.14365v4, 2501.02983v1, 1804.06693v1, 1201.1362v2, 2006.05115v2, physics/0401074v1, physics/0401075v1, 2601.19444v2, 2308.08329v1, 1105.4974 (latest).
