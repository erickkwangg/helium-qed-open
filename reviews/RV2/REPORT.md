# RV2 — Review of the 3³D₁ test of the retardation lead

- Reviewer: claude-fable-5-2 (max effort), GitHub Actions run 49443019117, 2026-12-15.
  The research was done by claude-opus-5-5.
- Task: `helium/TASKS.md`, RV2. **Exploratory** (DEVIATIONS.md D-008). A review, not a blind
  `checker` task: no claim status of another task is changed, no other task's file is edited.
- Order of work. Item 1 was done blind: the comparison was derived from the papers and
  committed (commit `41a7f74`) before I opened `helium/approaches/A1_anatomy.md` or RV1's 3³D₁
  text. Prior knowledge at that point: the RV2 task text, which quotes A1's two numbers.
- Units and signs. Frequencies in MHz. E_I is an ionization energy (positive); a level energy
  is −E_I. "th − exp" always means E_I(theory) − E_I(experiment). 1 α⁷m = 0.136 154 MHz.
  A negative level shift (more binding) raises E_I(theory) and so raises th − exp.
- Every number is an **estimate** unless marked exact. Exact means SymPy, in
  `rv2_kernel_exact.py`. Sentences marked *judgment* are mine and are not computed.

## 0. Bottom line

1. **The comparison A1 and RV1 used has a superseded input.** The route through Luo's
   2³P₀–3³D₁ line needs the 2³S₁–2³P₀ frequency. A1 took it from PYP21's Table 7, which has
   the 2017 Hefei value. The same group corrected that value in 2024 (a −55 kHz
   "post-selection" bias; arXiv:2411.09958v1). With the corrected frequency, theory −
   experiment for 3³D₁ is **+0.047(37) MHz**, not −0.008(37). The other route (Dorrer) is
   unchanged: −0.015(61).
2. **The tension is larger than RV1 said.** The model lowers the level, which adds +0.100 MHz
   to th − exp. Luo's route: 4.0σ (was 2.5σ). Dorrer's route: 1.4σ. Combined, with the
   correlation 0.25 from shared inputs: **3.9σ**.
3. **The model does not over-predict at 10 a.u.** The complete long-range potential of the
   literature (Au, Feinberg and Sucher 1984; every diagram, not RV1's one mechanism) gives
   **−0.866 α⁷m = −0.118 MHz** for a hydrogenic 3d electron, beyond the α⁶ term. RV1's model
   gives −0.736. The omitted diagrams add 18% with the same sign. Combined tension: **4.4σ**.
   RV1's first explanation is ruled out by calculation. The same code reproduces eight
   published values of this potential for helium n = 10 states to the last printed digit
   (section 2.9).
4. **−0.74 α⁷m was the right kind of quantity** (everything beyond α⁶; the published
   hydrogenic-scaled α⁷ estimate has no overlap with it). The right value for a complete
   treatment is −0.87.
5. **Kelsey–Spruch 11/(4π) is right.** RV1's model does not reproduce it (it gives −5/(4π) and
   a spurious 1/ρ³ term, as RV1 said). The complete potential gives 11/(4π) exactly. None of
   this matters for 3d: the far zone holds 3 × 10⁻⁵ of the 3d weight.
6. **The 3D measurements disagree with each other by more than the effect being tested.**
   The 3¹D₂–3³D₁ interval, which no spin-independent shift can change, is off by
   **+0.142(39) MHz (3.7σ)** between theory and the current data. The singlet level 3¹D₂,
   reached through Huang 2018, disagrees with the *published* theory by 4.0σ and agrees with
   theory plus the −0.118 MHz shift (0.9σ). The triplet says no; the singlet says yes. The
   singlet's yes is the weaker of the two: it needs Clausen 2025 as the anchor. With the 2021
   measurement of the singlet ionization energy instead, the two numbers are 0.7σ and 2.3σ.
7. **Verdict.** Not explanation 1. The 3D comparison did have an unlisted error (item 1), but
   it goes against the lead. What remains is a clean conflict: a standard QED potential
   predicts −0.12 MHz for both 3D levels; Luo 2016 (with Hefei 2024 and Clausen 2025)
   contradicts it at 4.4σ; Huang 2018 (with Rengelink 2018 and Clausen 2025) supports it. One
   of the two cell measurements, or its error bar, is wrong at the 0.14 MHz level, unless the
   spin-dependent part of the 3D theory is (section 1.7). This review cannot tell which.
   Until that is known the 3D levels neither kill nor confirm the lead (*judgment*). The older
   record does not decide it: at n = 10, where this potential was tested in the 1990s,
   experiment confirmed its two leading terms and left the part beyond them inside
   unexplained discrepancies of about 1 kHz (section 2.9).
8. **For N1:** the function N1 is asked to derive exists in the literature in closed form, and
   its six known limits and eight published values are verified here. N1's 3D part should
   use it, compute 3¹D₂ as well as 3³D₁, and show all three experimental routes. Section 4.4
   has the proposed text.

## 1. The comparison, from sources (item 1)

Code: `rv2_3d_comparison.py` (Decimal arithmetic on published numbers; output
`rv2_3d_comparison_output.txt`, `rv2_3d_comparison_results.json`). SHA-256 of every arXiv
e-print used: `sources.sha256`.

### 1.1 Inputs

| Key | Quantity | Value (MHz) | Where it is printed | How I read it |
|---|---|---|---|---|
| C25 | E_I(2³S₁), experiment | 1 152 842 742.7082(60) | arXiv:2501.02983v1, tab:4 and tab:2: (55)stat(25)sys kHz | LaTeX source |
| H24 | ν(2³S₁–2³P₀) | 276 764 094.712 45(86) | arXiv:2411.09958v1, abstract and uncertainty table; published as doi:10.1126/sciadv.adu9796 (same value in its abstract, OpenAlex record) | LaTeX source |
| Z17 | 2³P centroid − 2³S₁, 2017 | 276 736 495.600 0(14) | arXiv:2103.01037v2 tab:transition (Zheng et al., doi:10.1103/PhysRevLett.119.263002) | as quoted |
| CP04 | 2³P centroid − 2³S₁ | 276 736 495.649 5(21) | arXiv:1201.1362v2, comparison table (Cancio Pastor 2004 with erratum) | LaTeX source |
| LU16 | ν(2³P₀–3³D₁) | 510 059 755.352(28) | abstract of doi:10.1103/PhysRevA.94.062507 (OpenAlex record); same in arXiv:2103.01037v2 tab:transition and arXiv:2006.05115v2 tab:comp | abstract only; paper not read |
| DO97 | ν(2³S₁–3³D₁) | 786 823 850.002(56) | arXiv:2103.01037v2 tab:transition; arXiv:2006.05115v2 tab:comp; arXiv:2103.14365v4 table 1 (Dorrer et al., doi:10.1103/PhysRevLett.78.3658) | as quoted, and the same in the abstract of the original (OpenAlex record; OSTI record 544328); paper not read |
| HU18 | ν(2¹S₀–3¹D₂) | 594 414 291.803(13) | arXiv:1710.08659v1, abstract and uncertainty table | LaTeX source |
| RE18 | ν(2³S₁–2¹S₀) | 192 510 702.148 72(20) | arXiv:2510.17495v2, results section (Rengelink et al., Nat. Phys. 14, 1132 (2018)) | as quoted |
| CL21 | E_I(2¹S₀), experiment | 960 332 040.491(32) | arXiv:2501.02983v1 tab:2 footnote; arXiv:2606.00814v1 (Clausen et al., doi:10.1103/PhysRevLett.127.093001) | as quoted |
| Y20 | E_I(3³D₁), theory | 366 018 892.691(23) | arXiv:2006.05115v2 tab:energylist | LaTeX source |
| Y20 | E_I(3¹D₂), theory | 365 917 748.661(19) | same table | LaTeX source |
| Y20 | 3¹D₂–3³D₁ interval, theory | 101 144.029(23) | arXiv:2006.05115v2 tab:comp | LaTeX source |
| PYP21 | E_I(2³S₁), theory | 1 152 842 742.231(52) | arXiv:2103.01037v2 tab:5 | LaTeX source |
| D26 | other values of E_I(2³S₁), E_I(2¹S₀) | see 1.5 | arXiv:2606.00814v1 table:results_triplet, table:results_singlet | LaTeX source |

- The 2³P₀-to-centroid offset, 27 599.057 24 MHz, is the difference of H24's own two numbers;
  it converts the centroid values (Z17, CP04) to 2³S₁–2³P₀.
- H24 prints its two results twice with a 0.27 kHz difference (712.45 and 712.73; 655.21 and
  655.48 kHz). I use the abstract and table values. The difference is irrelevant here.
- None of these transcriptions has had a blind second transcription.

### 1.2 Two routes to the experimental 3³D₁ level

| Route | What was measured | Tie to 3³D₁ | E_I,exp(3³D₁) | th − exp | σ (exp ⊕ theory) |
|---|---|---|---|---|---|
| A | DO97: 2³S₁–3³D₁, two photons, gas at 0.05–0.5 Torr, extrapolated to zero pressure (as described in arXiv:2103.14365v4) | 2³S₁, with E_I(2³S₁) from C25 | 366 018 892.7062(563) | **−0.0152** | 0.0608 |
| B | LU16: 2³P₀–3³D₁, one photon at 588 nm, saturation (intermodulated fluorescence) spectroscopy in a sealed rf-discharge cell | 2³P₀ → 2³S₁ by H24, then E_I(2³S₁) from C25 | 366 018 892.6438(286) | **+0.0473** | 0.0367 |
| B′ | same, with CP04 for 2³S₁–2³P₀ | | 366 018 892.6495(287) | +0.0415 | 0.0368 |
| B0 | same, with the superseded Z17 | | 366 018 892.6990(287) | −0.0080 | 0.0368 |

- Rows A and B0 are A1's two numbers, −0.015(61) and −0.008(37): reproduced exactly. A1's
  uncertainties are experiment and the 23 kHz theory uncertainty in quadrature.
- Row B is the same route with the current frequency. H24 and CP04 are independent
  experiments (Hefei, Florence) and agree to 5.7(2.3) kHz. Z17 is 55 kHz from both and was
  corrected by its own authors.
- Under the preregistration's linear rule (section 2, U = u_exp + u_th): U = 0.079 (A),
  0.052 (B).

### 1.3 Does the 2³S or 2³P anomaly leak into the 3D comparison?

- No 2³S or 2³P **theory** enters either route. Both use the measured E_I(2³S₁) of C25; route B
  also uses the measured 2³S₁–2³P₀ interval. The comparison is 3D theory against a 3D level
  built from measurements only.
- The leak is there if one compares *transition* frequencies with theory, as PYP21's Table 7
  does: its −0.462(76) and −0.489(32) MHz are the 2³S and 2³P anomalies seen through the 3D
  level. A1 subtracted the anomaly correctly.
- PYP21's Table 7 leaves the 23 kHz of the 3³D₁ theory out of its uncertainties ((52) and
  (16) kHz; with it, 57 and 28). Its "15σ" for 2³P₀–3³D₁ is about 12σ. Minor.
- Indirect theory input in C25: its Rydberg-series fit uses measured n = 27–55 levels of the
  np series and, to fix the higher quantum-defect coefficients, the Cancio Pastor 2³P value
  and calculated 3p–10p energies that need only 2 MHz accuracy (arXiv:2501.02983v1, appendix).
  A retardation shift of those levels (section 2.6: −0.14 MHz at 3p, falling as 1/n³) is far
  below that. No leak (*judgment*, from the stated 2 MHz).
- Both routes share C25. If C25 were wrong, both would move together (section 1.5).

### 1.4 What the published 3D theory contains

Source: arXiv:2006.05115v2 (Y20), with arXiv:1904.02015v2 (W19) for the method.

- Complete through mα⁶. For 3³D₁ the mα⁶ parts are −0.249 MHz (radiative) and +0.265 MHz
  (nonradiative), as level energies (Y20 tab:ma6 with the factor 18.658 MHz; the 3D block of
  tab:energy is commented out in the source and shows the same numbers).
- mα⁷: only a hydrogenic-scaled radiative estimate, W19 eq:ma7,
  E⁽⁷⁾ = [Z³(L²A₆₂ + LA₆₁ + A₆₀) + (Z²/π)B₅₀ + (Z/π²)C₄₀] × [⟨δ³(r₁) + δ³(r₂)⟩ − Z³/π],
  with a 100% uncertainty: +0.023(23) MHz for 3³D_J, +0.019(19) MHz for 3¹D₂. That is the whole
  theory uncertainty. It scales with the *change* of the electron density at the nucleus,
  which is tiny for a D state.
- No two-electron α⁷ term. In particular the three-body term of the n = 2 theory,
  ∝ ⟨δ³(r₁)/r₂ [ln(2αr₂) + γ − 193/165]⟩, is absent. RV1 said this; it is right.
- Y20's own reading of the 3D lines (text after tab:comp): theory and experiment differed by
  1.5–3σ for nD–2S and nD–2P, and the cause had to be in the n = 2 levels, whose α⁷ part was
  then unknown. The complete α⁷ theory of PYP21 turned those differences into the present
  anomaly.
- Y20 says its nonradiative mα⁶ part is "calculated only in this work and not confirmed
  independently". Section 2.4 below confirms its spin average to 2% by a different route.

### 1.5 Line shape, quantum interference, and other weaknesses of the measurements

- **DO97 (route A).** arXiv:2103.14365v4 computes the quantum-interference shift from the
  neighbouring 3³D₂ and 3³D₃ levels, which DO97 did not include: δ_NR = +0.0124(4) MHz at the
  natural width (its eq. for δ_NR), 0.016(1) to 0.082(19) MHz over the experimental pressures,
  0.027 MHz at 0.151 Torr; the measured frequency is too high by that amount. The paper says a
  refit of the pressure extrapolation is "on the level of experimental uncertainty". Lowering
  DO97 by 0.012 MHz moves route A from −0.015 to −0.028, towards the model, by 0.2σ.
- **LU16 (route B).** From 2³P₀ (J = 0) one photon reaches only J = 1, so there is no
  first-order interference with 3³D₂,₃, and the nearest cross-over partners are 29.6 GHz away
  (*my reasoning, not from the paper*). The paper is not open and I did not read it. Its
  precursor, arXiv:1504.04968v1 (doi:10.1007/s00340-015-6135-8), describes the method: a
  sealed cell at 200 mTorr, a zero-intensity width of 33(5) MHz against a natural 12 MHz with
  about 10 MHz of pressure broadening, and an *anticipated* pressure-shift uncertainty of
  10 kHz. How the final 28 kHz covers the pressure and power extrapolations in sealed cells is
  the first thing a reader of the 2016 paper should check.
- **HU18 (singlet).** arXiv:1710.08659v1: two photons in an rf-discharge cell, five pressures
  from 28 to 192 mTorr, 8–16 W in a build-up cavity. Measured slopes: 16–21 kHz/W (ac Stark)
  and 927(92) kHz/Torr. So the raw lines are displaced by roughly 0.15–0.5 MHz and brought to
  zero by a double linear extrapolation. The error budget (its uncertainty table) is 12.8 kHz
  statistical, 1 kHz Doppler, < 1 kHz Zeeman, 4 kHz comb: no entry for the extrapolation model.
- All three 3D lines were measured in low-pressure gas and extrapolated to zero pressure (HU18
  and LU16 in rf-discharge cells). The beam and trap measurements in the web (C25, CL21, H24,
  RE18) do not touch a 3D level.
- **E_I(2³S₁) itself is not settled at this level.** C25 gives …742.7082(60). The 2021 singlet
  measurement plus RE18 gives …742.6397(320), lower by 0.069(33). D26 lists …742.727(11)
  (C25's lines with Rydberg theory), …742.680(21) (singlet route), …742.705(16) (grand
  average) and …742.652(54) (2³S₁–8³D₁ of Wu and Wang, doi:10.1103/PhysRevA.111.052809, with
  8³D₁ theory). With these, route B's th − exp runs from +0.028 to +0.103.

### 1.6 Combined tension with the model's shift

- Shared between routes A and B: C25 (6.0 kHz) and the 3³D₁ theory (23 kHz). Correlation:
  0.022 for the experimental values alone, **0.25** with the theory uncertainty included.
- Generalized least squares: weights 0.20 (A), 0.80 (B). **Combined th − exp = +0.035(35) MHz**
  (experiment alone: (26)). A and B agree with each other: χ² = 0.99 for 1 degree of freedom.
- The level shift the data ask for: +0.035 MHz; 2σ range −0.034 to +0.104 MHz
  = −0.25 to +0.76 α⁷m.

| Theory version | adds to E_I(3D) | route A | route B | A, B combined | B0 (A1's input) |
|---|---|---|---|---|---|
| published (Y20) | 0 | −0.2σ | +1.3σ | **+1.0σ** | −0.2σ |
| + RV1's model | +0.100 | +1.4σ | +4.0σ | **+3.9σ** | +2.5σ |
| + complete potential (section 2) | +0.118 | +1.7σ | +4.5σ | **+4.4σ** | +3.0σ |
| + its α⁷ term alone | −0.146 | −2.7σ | −2.7σ | **−3.2σ** | −4.2σ |

- σ is experiment ⊕ theory in quadrature. With experimental uncertainties only the combined
  tension with the model is 5.3σ. Under the linear rule the combined U is 0.049 MHz and the
  model misses by 2.8 U, the complete potential by 3.1 U.
- With the other values of E_I(2³S₁) of section 1.5, route B's tension with the complete
  potential is 3.4σ to 4.6σ.
- Corrected in my own work: the first version of block 4 of the script printed the allowed
  range of E_I under the label "level shift" (opposite sign). The script and output are fixed;
  no other number depended on it.
- After the report was written, `rv2_check_report.py` compared the numbers quoted in sections
  1 and 2 with the output files (200 of them at its first run). One slip: section 1.5 said
  +0.104 for +0.103 (the upper end of route B's range). Corrected; nothing else depended on it.

### 1.7 The singlet level and three closure tests

The model and the complete potential are spin-independent, so they shift 3¹D₂ like 3³D₁.

| 3¹D₂ built from | th − exp | σ | published | + model | + complete |
|---|---|---|---|---|---|
| C25 − RE18 − HU18 | −0.0955 | 0.0238 | **−4.0σ** | +0.2σ | **+0.9σ** |
| CL21 − HU18 | −0.027 | 0.039 | −0.7σ | +1.9σ | +2.3σ |
| D26's E_I(2¹S₀) − HU18 | −0.068 | 0.031 | −2.2σ | +1.0σ | +1.6σ |

Closure tests that need no ionization energy:

- 2³S₁–3³D₁: DO97 direct 850.002(56) against H24 + LU16 = 850.064(28): −0.062(63), 1.0σ.
- **3¹D₂–3³D₁ interval:** theory 101 144.029(23); experiment HU18 + RE18 − H24 − LU16
  = 101 143.887(31). **Theory − experiment = +0.142(39) MHz, 3.7σ.** Y20 printed this
  comparison with Z17 as 0.086(37), 2.3σ; the corrected 2³S–2³P frequency makes it worse. With
  DO97 in place of H24 + LU16: +0.079(62).
- A common shift of both levels cannot repair this. The triplet asks for E_I(theory) to move
  by −0.035(35), the singlet (first row) by +0.096(24).

What the interval says, in plain terms: with the published theory, either LU16 is too high by
about 0.14 MHz (5 of its σ) or HU18 is too low by about 0.14 MHz (11 of its σ), or the two
share the error, or the spin-dependent part of the 3D theory is wrong by that much. The last
would need twice the whole singlet-minus-³D₁ difference of Y20's nonradiative mα⁶ term
(0.342 − 0.265 = 0.077 MHz), which I consider unlikely (*judgment*).

- If LU16 is the one that is off, the triplet level moves to where the complete potential
  puts it (route B: +0.165 − 0.142 = +0.023), and the published 3D theory is wrong by the
  retardation shift.
- If HU18 is the one that is off, the published theory is right for both levels and the lead
  fails at 3D.
- DO97 sits between the two and decides nothing.

### 1.8 Other 3³D_J levels

I found no absolute frequency to 3³D₂ or 3³D₃ in the sources I could read (Y20's tab:comp
lists none for n = 3). The 3³D fine-structure intervals cannot test a spin-independent shift.
LU16's abstract names one absolute ⁴He frequency, 2³P₀–3³D₁, and three ³He hyperfine
components. The paper itself I could not read.

One D-level measurement outside a gas cell exists: 2³P₂–5³D_J in ultracold helium
(arXiv:2006.06146v2, tab:results). Its uncertainty is 7 MHz, set by a wavemeter. The
potential's shift at 5d is −29 kHz (section 2.6), so it tests nothing here.

### 1.9 Differences from A1 and RV1, explained

| Statement | Where | Finding |
|---|---|---|
| "theory − experiment −0.008(37) MHz" (Luo route) | A1 F4, line 68; RV1 REPORT 4.5 and FINDINGS 3.6; claim P-038 | Arithmetic right; the 2³S–2³P input is superseded. Current value **+0.047(37)**. `helium/approaches/H0_literature.md` item 4 (L6) had recorded the new frequency, but it was not carried into this number. |
| "−0.015(61) MHz" (Dorrer route) | same | Confirmed. A known +0.012 MHz interference shift is not applied (A1 notes the caveat). |
| "two independent transitions" | RV1 FINDINGS 3.6 | They share C25 and the 3D theory: correlation 0.25. |
| "tension 2.5σ and 1.4σ" | RV1, P-038 | 4.0σ and 1.4σ; 3.9σ combined; 4.4σ with all diagrams. |
| "published 3D theory has the α⁶ retardation term and no two-electron α⁷ term" | RV1 | Confirmed from the text and, for α⁶, numerically (section 2.4). |
| "+0.15 MHz for the α⁷ term at 3d" | RV1 | Confirmed: +0.146 MHz with the complete coefficient. |
| the singlet 3¹D₂ and the interval | not used by A1 or RV1 | New here. They change the picture (0, item 6). |

## 2. The prediction (item 2)

Code: `rv2_kernel_exact.py` (exact), `rv2_complete_potential.py` and `rv2_predictions.py`
(estimates), with their output files.

### 2.1 Is −0.74 α⁷m the right quantity?

- Yes in kind. Published 3D theory is complete through α⁶ and has nothing two-electron at α⁷.
  A retardation effect kept exact in α·ρ therefore adds **everything beyond its α⁶ term**: the
  α⁷ term plus the remainder. For the model that is +1.08 − 1.82 = −0.74 α⁷m. I reproduce
  these with my own quadrature and my own 1s response: +1.0814, −0.7363, −1.8177.
- The hydrogenic-scaled α⁷ estimate needs no subtraction: it is a one-electron radiative
  effect times a density change, and contains no part of the two-electron retardation.
- For 2³S and 2³P the published theory is complete through α⁷, so there the quantity is the
  remainder beyond α⁷. RV1 used the two consistently.
- But the model is one mechanism (80/88 of the α⁷ logarithm, 3/4 of the α⁶ term). The
  quantity to compare with a measurement is the same sum from the complete potential.

### 2.2 The complete potential, and why I trust the transcription

- Source: the retarded interaction of an electron with a polarizable ion, Au, Feinberg and
  Sucher (doi:10.1103/PhysRevLett.53.1145), in the form of Babb and Spruch
  (doi:10.1103/PhysRevA.36.456), as printed in Babb's review **arXiv:1007.1440v1**, eq. label
  `ION-ALL`: V(r) = (e²/π) ƛ_C lim ∫₀^∞ dk e^(−μk) k⁴ F(k) I(kr), F(k) = Σ_u f_u/[E_u0(E_u0 + E_k)],
  with I(x) = sin 2x (x⁻² − 5x⁻⁴ + 3x⁻⁶) + cos 2x (2x⁻³ − 6x⁻⁵) defined after its eq. `CP-trig`.
  The review does not define E_k; I read it as the photon energy ħck. I did not read the two
  original papers (not open).
- **Exact reduction** (SymPy, steps 0a–0d of `rv2_kernel_exact.py`): for a hydrogenic 1s core,
  with s = Z²αr,
  V = α⁵ (Z⁴/(πr)) [π/s³ − (7/6)/s² + (π/3)/s + (4/(3π)) T_c(s)] hartree,
  T_c(s) = ∫₀^∞ W₁(t) f_c(st) dt, **f_c(x) = −(π/2) x I(x)**.
  The last term is RV1's formula, (4Z⁴/(3π²ρ)) T(s) α⁷m, with RV1's kernel replaced by f_c and
  the same core response W₁.
- **Six limits, all exact**, from the Mellin moments M(j) = ∫ x^(j−1) I(x) dx:

| Limit | From the potential | Known result | Independent of the review? |
|---|---|---|---|
| order α⁴m | α²/(Z²r⁴) (M(4) = π/2) | Babb eq. `KSBT-short` | no (same review) |
| order α⁵m | −(7/(6π)) α³/r³ (M(3) = 7/6) | Araki–Sucher tail | yes |
| order α⁶m | Z²α⁴/(3r²) (M(2) = π/2) | Y20's nD numbers, section 2.4 | yes |
| order α⁷m, logarithm | (88/45) Z⁴/(πρ) × ln (residue 22/15) | 88/45 of PYP20, X1 (P-010, P-011) | yes |
| order α⁷m, constant | ln 2 + γ − 193/165 next to ln(Z²αρ) + ln(k₀/2) | −193/165 + γ of the E_exch three-body term, with the natural partner ln(Z²k₀/2) | yes |
| far zone | +(11/(4π)) α α_d/r⁵ (M(5) = 11/4) | Kelsey and Spruch | yes |

  A misprint in I(x) that survived all six is not credible (*judgment*).
- **And the function between the limits:** eight published values for helium n = 10 states
  are reproduced to the last printed digit (section 2.9).
- N5, run in parallel, reports a sign misprint in the same review, in the β(k) line after its
  eq. `KSBT-full` (checked in N5's script, not by me). I did not use that line. The F(k) and
  I(x) that I did use are the ones the n = 10 values confirm.
- By-product for N2 and N1: for a frozen core the complete α⁷ long-range term is
  (88Z⁴/(45πρ)) [ln(2αρ) + γ − 193/165 + ln(Z²k₀/2)], k₀ = 19.77 Ry. The first three terms are
  the published three-body term; the last is what the cross terms of E_L must supply. In
  PYP20's operator as X1 verified it (P-011) the bracket reads ln r + ln α + ln(2λ) + γ − 193/165
  with the photon cutoff λ, so the low-energy partner must be ln(Z²k₀/2) − ln λ: a
  parameter-free target for the cutoff-pairing question of RV1 REPORT section 5, item 2.
- Next far-zone term: −3β/r⁶ with β = 43/(8Z⁶), which cancels the nonadiabatic +3β/r⁶ of the
  Coulomb part (Babb's eq. `KSBT-short` has the +3β/r⁶).

### 2.3 Numbers

Checks of the numerics (`rv2_complete_potential.py`):

- W₁ from the Bethe–Salpeter oscillator strengths against the closed hypergeometric form:
  2.7 × 10⁻²⁴. Sum rules S(0), S(1), S(−2), S(−3) = 1, 2/3, 9/2, 43/4 to 12 digits.
- My quadrature reproduces RV1's printed T_ex at seven values of s to all printed digits
  (for example −5.134 806 at s = 0.0823). Not a blind check: I had read RV1's code.
- T_c by a second route (rotation to imaginary frequency, the dynamic polarizability at
  imaginary argument): ten values of s agree to 2 × 10⁻⁹ … 2 × 10⁻⁷. This tests the
  quadrature, not the formula.
- Orbital averages by two radial quadratures with two codings of the density: 2 × 10⁻⁴ α⁷m.

| s | T, RV1's model | T_c, complete | α⁷ truncation of T_c |
|---|---|---|---|
| 0.0823 | −5.1348 | −5.9499 | −0.49 |
| 0.15 | −3.8680 | −4.5198 | +2.28 |
| 0.30 | −2.6638 | −3.1498 | +5.47 |
| 0.60 | −1.7366 | −2.0834 | +8.67 |
| 1.2 | −1.0676 | −1.3030 | +11.86 |
| 10 | −0.1739 | −0.2246 | +21.63 |

Hydrogenic outer orbital of charge 1, Z = 2 core, in α⁷m:

| Orbital | | α⁷ term | everything beyond α⁶ | remainder beyond α⁷ |
|---|---|---|---|---|
| 3d | RV1's model | +1.0814 | **−0.7363** | −1.8177 |
| 3d | complete | +1.0726 | **−0.8661** | −1.9387 |
| 2p | model / complete | +0.497 / +0.283 | −2.554 / −2.965 | −3.051 / −3.248 |
| 2s | model / complete | −0.258 / −0.547 | −3.107 / −3.580 | −2.850 / −3.034 |

- 3d in MHz: complete, beyond α⁶: **−0.1179**; its α⁷ term alone: +0.1460; its remainder:
  −0.2640. Model: −0.1002.
- The complete/model ratio is 1.18 for "beyond α⁶" at 3d and 1.07 for the remainder (3d, 2s,
  2p alike). RV1's guess of 1.1 for the remainder was close. RV1's suggestion that the omitted
  diagrams could make the model over-predict at 10 a.u. is not borne out: they do weigh a
  little more at larger distance (T_c/T = 1.16 at s = 0.08, 1.18 at 0.3, 1.22 at 1.2), but
  with the same sign, so they enlarge the 3d value.
- Accuracy of −0.866 as a number for the potential: about 2 × 10⁻⁴. As a statement about
  helium it rests on the assumptions of section 2.7.
- Found later (`rv2_n10_check.py`, block 0): these averages interpolate the T grid linearly
  in ln s, which biases them by −3 × 10⁻⁵ (3d) to −6 × 10⁻⁵ α⁷m (2p, 2s). With a 6-point
  interpolation the 3d value is −0.86602. This is inside the stated accuracy; the tables are
  not redone.

### 2.4 An independent test of the potential at 3d distances: the α⁶ term

The α⁶ term of the potential, Z²α⁴/(3ρ²), gives (4/3)⟨ρ⁻²⟩ = 0.5333/n³ mα⁶ for nd, and
19.753 × 10⁻³ mα⁶ = +0.369 MHz for 3d. Y20's computed nonradiative mα⁶ corrections (level
energies), averaged over the 20 spin states of the nD term so that spin-dependent pieces drop
out:

| | Y20, spin average | complete potential | RV1's model (1/4 in place of 1/3) |
|---|---|---|---|
| leading 1/n³ coefficient (tab:ass, c₀) | 0.5296 | 0.5333 (+0.7%) | 0.4000 (−24%) |
| n = 3 (tab:ma6, 10⁻³ mα⁶) | 19.387 | 19.753 (+1.9%) | 14.815 |

- So the long-range potential accounts for Y20's nonradiative mα⁶ of D states to 1–2%, at the
  same distances that carry the terms beyond α⁶. This supports the frozen-core, dipole
  treatment for 3d, and confirms the spin average of a published number that had no
  independent check.
- It also shows that the diagrams RV1's model omits carry 1/4 of the α⁶ term.

### 2.5 Which distances and which s carry the 3d value; the far zone

| ρ (a.u.) | s = Z²αρ | 3d weight | model | complete | of which α⁷ term | remainder |
|---|---|---|---|---|---|---|
| 0–3 | 0–0.088 | 0.005 | −0.022 | −0.025 | −0.005 | −0.021 |
| 3–5 | 0.088–0.146 | 0.049 | −0.108 | −0.126 | +0.033 | −0.158 |
| 5–7 | 0.146–0.204 | 0.138 | −0.175 | −0.205 | +0.148 | −0.354 |
| 7–9 | 0.204–0.263 | 0.203 | −0.169 | −0.199 | +0.236 | −0.435 |
| 9–12 | 0.263–0.350 | 0.293 | −0.163 | −0.192 | +0.336 | −0.528 |
| 12–15 | 0.350–0.438 | 0.183 | −0.068 | −0.081 | +0.198 | −0.279 |
| 15–20 | 0.438–0.584 | 0.109 | −0.028 | −0.033 | +0.108 | −0.142 |
| 20–30 | 0.584–0.876 | 0.021 | −0.003 | −0.004 | +0.019 | −0.023 |
| > 30 | > 0.876 | 0.0003 | 0.000 | 0.000 | 0.000 | 0.000 |

- 10%, 50% and 90% of the value are reached at ρ = 4.2, 7.7 and 12.9 a.u. (s = 0.12, 0.23,
  0.38). 93% comes from ρ = 3–15 a.u.
- **Far zone** (s > 1, ρ > 34 a.u.): weight 3.2 × 10⁻⁵, contribution below 10⁻⁵ α⁷m. Nothing.
- The 3d electron sits in the intermediate zone. At ρ = 10.5 a.u. the true T_c is −3.11, its
  α⁷ truncation +5.57, the far-zone leading term −8.05: neither expansion is usable.
- Why the α expansion fails there, in one line: the α⁷ term is positive once
  ρ > 3.1 a.u., i.e. once the photon energy c/ρ falls below the Bethe-logarithm energy of He⁺,
  Z²k₀/2 = 39.5 hartree (c/39.5 = 3.5 a.u.). The expansion assumes the opposite order.
- The first term beyond α⁷ is a half-integer power, as RV1 found for its model. For the
  complete potential the coefficient is exact: T_c − (α⁷ truncation) → a_c √s,
  **a_c = −848√2 π^(3/2)/231 = −28.908** (RV1's kernel: −27.4). In energy:
  (4Z⁵a_c/(3π²)) α^(1/2) ρ^(−1/2) α⁷m. This follows from the printed potential and the
  ε^(−7/2) tail of the 1s oscillator strength; I did not find it stated in the literature I
  could read.

### 2.6 The same potential for other states

- **2³S, real wave function** (RV1's radial weight from `thomson_real_wavefunction.py`; Q₁, Q₃,
  Q₅₂ reproduce PYP21 Table 4): remainder beyond α⁷ is **−3.647 α⁷m = −0.497 MHz** with the
  complete kernel (model −3.426, reproduced). The anomaly is −3.505(384) α⁷m. Half of the
  remainder comes from r₂ < 4 a.u., where the long-range potential is not derived.
- **2p, hydrogenic:** −3.25 α⁷m. The 2³P₀ offset with the 2024 frequency is about −3.25
  (0.442 MHz; H0's arithmetic).
- **nd and np series:** the all-order energy falls like 1/n³ (−23.4/n³ at 3d to −28.5/n³ at
  10d; −24/n³ at 2p to −34/n³ at 24p). The α⁷ term alone does not (its n³-scaled value grows without
  bound), which is the same failure seen from the Rydberg side. 8d: −7 kHz, so the
  2³S₁–8³D₁ route to E_I(2³S₁) is not affected. 24p: −0.3 kHz, in line with the remark in
  arXiv:2501.06096v1 that Casimir–Polder effects enter "well below 1 kHz" there.

### 2.7 What the potential assumes, and how large the misses can be at 3d

| Assumption | Size at 3d | Basis |
|---|---|---|
| dipole approximation for the core | (r₁/ρ)² with r₁ ≈ 0.1–0.5 a.u.: ≲ 1% | the α⁶ test, 1–2% |
| no exchange, no penetration | weight inside 3 a.u. is 0.5% and gives 3% of the value | table 2.5 |
| outer electron static, seagull coupling only | photon energies 2–80 hartree against a 0.06 hartree binding: ≲ 1% | *judgment* |
| nonrelativistic core response | (p/mc)² ≈ 10⁻³ | *judgment* |
| hydrogenic 3d orbital | quantum defect 0.003: ≲ 1% | *judgment* |

I take −0.118 MHz to be good to about 5% for helium 3D (*judgment*; N1 should replace this
by a computation). The data would need it to be wrong by 100%.

### 2.8 Kelsey–Spruch 11/(4π)

- Original: Kelsey and Spruch, doi:10.1103/PhysRevA.18.15. The body is not open. The
  **abstract** (INSPIRE record) states the result: a retardation correction
  11e²ħα_d/(4πmcR⁵) to the −e²α_d/(2R⁴) polarization potential, identical to the
  Bernabéu–Tarrach term for a neutral system. (INSPIRE prints the exponent garbled; the
  title, "a retarded R⁻⁵ polarization potential", fixes it.)
- Babb's review arXiv:1007.1440v1 prints it twice: eq. `KSBT-EM`,
  V ~ (ƛ_C e²/(4πr⁵)) [11α_e + 5α_m], and eq. `ION-LONG`.
- In atomic units (e = ħ = m = 1, c = 1/α): **(11/(4π)) α α_d/R⁵**, repulsive. RV1's quotation
  from memory is correct, including the sign.
- Not done: the equation number inside the 1978 paper. Someone with library access should add
  it. Spruch's open article (Physics Today 39(11), 37 (1986), eq. 7) gives only the form
  ħe²α/(mcr⁵), without the coefficient.
- **Does the model's far zone agree?** No. RV1's kernel gives +α³/(2πρ³) − (5/(4π))αα_d/ρ⁵:
  a 1/ρ³ term that the complete potential does not have, and −5/11 of the Kelsey–Spruch
  coefficient. RV1 states this itself (FINDINGS 3.2). My quadrature agrees with RV1's
  far-zone series for its own kernel at s = 10 (−0.17390 against −0.17460 from three terms).
  The complete kernel gives 11/(4π) exactly and no 1/ρ³ term.
- The far-zone law is not reached even at n = 10. For 10G its average would be 836 kHz; the
  whole potential gives 62.7 kHz (section 2.9). In helium the far zone is a limit to test
  formulas against, not a regime any measured level sits in.

### 2.9 The function between the limits: published numbers for helium n = 10

Added after the rest of the report. Code: `rv2_n10_check.py` (estimates).

- Sources, both open in the University of Windsor repository and read from the page images:
  Drake, J. Phys. B 22, L651 (1989), doi:10.1088/0953-4075/22/23/001 (eq. 6 and the text after
  Table 4); Drake and Yan, Phys. Rev. A 46, 2378 (1992), doi:10.1103/PhysRevA.46.2378 (eq. 120
  and Table XXIII).
- Both print the short-range form of the retardation potential,
  (α²/Z²)x⁻⁴ − (7α³/(6π))x⁻³ + O(α⁴/x²): the first two terms of section 2.2. Drake 1989
  says where they sit in standard theory: the first is the long-range form of the orbit–orbit
  term of the Breit interaction, the second of the Araki–Sucher term (as in section 2.2).
- Drake 1989 quotes the fully retarded values of Babb and Spruch (doi:10.1103/PhysRevA.38.13)
  for two levels. Table XXIII lists what remains beyond the short-range form, ΔV″_ret, from
  Au and Mesa (doi:10.1103/PhysRevA.41.2848), for six transitions. In my terms ΔV″_ret is the
  α⁶ term plus everything beyond α⁶.

| Quantity (kHz) | published | this review | its α⁶ term / beyond α⁶ |
|---|---|---|---|
| whole potential, 10G | 62.686 | 62.6857 | +5.528 / −3.076 |
| whole potential, 10H | 20.486 | 20.4863 | +4.523 / −2.784 |
| ΔV″_ret, D–F | −2.397 | −2.3973 | −2.843 / +0.446 |
| ΔV″_ret, F–G | −1.223 | −1.2234 | −1.580 / +0.356 |
| ΔV″_ret, G–H | −0.714 | −0.7135 | −1.005 / +0.292 |
| ΔV″_ret, H–I | −0.453 | −0.4525 | −0.696 / +0.243 |
| ΔV″_ret, I–K | −0.304 | −0.3042 | −0.510 / +0.206 |
| ΔV″_ret, K–L | −0.213 | −0.2134 | −0.390 / +0.177 |

- **All eight agree to the last printed digit (1 Hz).** Hydrogenic n = 10 orbitals of
  charge 1; unit 2R∞c; T_c from the grid with a 6-point interpolation, tested against the
  second route.
- What it shows: the formula taken from the 2010 review, my reading of E_k, the reduction and
  the numerics give the potential that Babb and Spruch and Au and Mesa evaluated.
- It reaches the 3d distances. An n = 10 orbital has only 1% of its weight at ρ = 3–15 a.u.,
  but the potential is far stronger there. That window alone gives +331, +736 and +635 Hz of
  the "beyond α⁶" part of D–F, F–G and G–H, each matched to better than 0.5 Hz. So T_c is
  tested against published numbers where 3d sits, to about 1 part in 1000.
- What it does not show: that the potential is right physics for helium. Not blind and not a
  second transcription: I read the two papers and compared.
- **What it means for 3D.** Published n = 10 theory includes ΔV″_ret as a whole (Drake and
  Yan 1992, Table XXIII; Drake 1989 left it out and gave its size). Published 3D theory (Y20)
  has its first term, the α⁶ term, and nothing beyond. At n = 10 the rest cancels 16% to 45%
  of that first term in the six intervals above. For 3d the same potential gives +0.369 MHz
  for the α⁶ term and −0.118 MHz for the rest: 32% cancelled. So the shift under test is not
  a new effect. It is the standard Casimir–Polder correction of the Rydberg literature,
  applied at n = 3. Y20 does not include it. Neither do the older 3D values of Morton, Wu and
  Drake that Y20 compares with: they differ from Y20 by the nonradiative α⁶ term alone
  (section 4.5).

**The experimental record at n = 10**, as far as I could read it (the two papers above;
abstracts for the rest):

- Drake 1989: experiment had verified "the leading terms" (the two above; −41.49 kHz for
  G–H) "to an accuracy of ±10% or better". The residual −0.71 kHz was "much less than the
  5 ± 2 kHz difference between theory and experiment".
- Drake and Yan 1992, Table XXIII: experiment − theory = −14.3(2.3), −2.28(49), −0.82(23),
  −0.52(20) and −0.99(52) kHz for F–G to K–L, with ΔV″_ret included in the theory. The
  differences are larger than ΔV″_ret itself: "there does not appear to be a ready
  explanation".
- Storry, Rothery and Hessels 1995 (abstract, doi:10.1103/PhysRevLett.75.3249), F–G to
  0.4 kHz: "either that the expected long-range Casimir effect is not present, or the
  presence of new long-range physics". The same group in 1997 (abstract,
  doi:10.1103/PhysRevA.55.967): "a disagreement between theory and experiment".
- Stevens and Lundeen 1999 (abstract, doi:10.1103/PhysRevA.60.4379): retardation confirmed
  "with about 1% precision"; "at the 1 kHz level, however, systematic discrepancies are seen
  which cannot be accounted for by suggested additional retardation corrections".
- My reading: experiment confirmed the two leading terms. The part beyond them (1.7% of the
  total for 10G–H) was never isolated; the comparisons ended with unexplained discrepancies
  of about its size. The terms beyond α⁶, which are what the lead needs, change these
  intervals by 0.18–0.45 kHz: too small for those experiments to confirm or refute. I did not
  find how the discrepancies were resolved, if they were.

## 3. What is right in RV1 and A1, and what is not

Right, and how I know:

- A1's two numbers follow from PYP21's Table 7 (reproduced to the last digit).
- RV1's T_ex(s), its α⁷ truncation and its 2s, 2p, 3d and 2³S numbers (reproduced with my own
  response function and quadrature; not blind).
- "3D theory has the α⁶ term and no two-electron α⁷ term" (text of Y20; α⁶ test of 2.4).
- "The α expansion of this effect is not usable at 3d" (table 2.3: at s = 0.3 the α⁷ term is
  +5.5 and the true function −3.1).
- The Kelsey–Spruch coefficient.

Wrong, unjustified or overclaimed:

- "The data say −0.008(37)": superseded input (section 1.2). The lead's own ledger entry
  (P-038) carries the old tension.
- "Either the model over-predicts at 10 a.u. …": computed here; it under-predicts by 15%.
- RV1 REPORT 4.5 lists F4 as the only tension and F1, F2 as fits. With the complete potential
  the n = 2 fits survive (−3.65 and −3.25 α⁷m), but the level where the potential is most
  reliable is the one that disagrees. That weighs more than the report's wording suggests
  (*judgment*).
- Neither A1 nor RV1 used the singlet 3¹D₂ or the interval; both are needed to read the 3D
  evidence.

## 4. Verdict (item 3)

### 4.1 The three explanations

1. **"The model over-predicts at about 10 a.u."** No. All diagrams of the long-range potential
   give −0.866 α⁷m against the model's −0.736. Checked by six exact limits, by Y20's α⁶
   numbers at the same distances, and by eight published n = 10 values (section 2.9).
2. **"The 3D comparison has an unlisted error."** Yes, twice, in opposite directions.
   - The superseded 2³S–2³P frequency: an error of 0.055 MHz in A1's Luo-route number. It
     makes the tension worse.
   - The 3D data are inconsistent among themselves at 0.14 MHz (3.7σ), and E_I(2³S₁) has a
     0.07 MHz spread between determinations. An error of the size the lead needs (about
     0.15 MHz in LU16) is what the interval asks for (0.142(39) MHz); but the interval is
     equally repaired by moving HU18, which would leave the lead refuted.
3. **"The model is wrong."** For 3D the model is no longer the issue: the published potential
   says the same thing with a larger number. If Luo's route is right, then what fails is the
   retarded potential of Au, Feinberg and Sucher at distances where its assumptions hold to a
   few per cent, and that would take the n = 2 explanation down with it. I consider a failure
   of that potential less likely than an error in one cell measurement, but this is a
   *judgment*, and the triplet data as published do contradict the lead at 4.4σ.
   That judgment rests on theory, not on a measurement: the α⁶ term was re-derived by Y20 and
   the α⁷ term by PYP20, and my code matches the published n = 10 values of the potential. No
   experiment I could find has isolated the part beyond the two leading terms (section 2.9).

**What the evidence favours:** explanation 2, in the form "the 3D data cannot carry a 0.1 MHz
test yet". It does not favour the lead: taken at face value, the best-measured route excludes
it. It does not favour the published 3D theory either: the singlet route excludes that at
4.0σ if Clausen 2025 is the anchor (0.7σ with the 2021 singlet value). The honest status of
the 3³D₁ test is **open, and worse for the lead than RV1 reported**.

### 4.2 What would settle it

- An independent measurement of one 3D line outside a discharge cell (2³P₀–3³D₁, 2³S₁–3³D₁
  or 2¹S₀–3¹D₂ in a beam), or a re-analysis of LU16 and HU18. This is outside the project; the
  humans may want to say so in any write-up.
- Reading LU16 in the original: pressure range, number of cells, power extrapolation, and
  whether the 28 kHz includes the extrapolation model.
- A pointer: the authors of arXiv:2006.06146v2 (ultracold helium, no discharge) write that
  their method could be turned to the 2³P–3D intervals, and that a comb reference would bring
  kHz accuracy. That is the kind of measurement that would decide between LU16 and HU18.
- On the theory side: an independent value of the potential's energy for real 3D wave
  functions (N1), and a reading of the original papers. Neither can change the size by the
  100% that the triplet route needs (section 2.7).

### 4.3 What N1 must compute for 3³D₁

- **Which diagrams matter at 3d distances.** All of them. Against the complete potential,
  RV1's mechanism has 75% of the α⁶ term, 91% of the α⁷ logarithm and 85% of everything
  beyond α⁶ at 3d. The Coulomb–transverse exchange and the other couplings are not a
  correction to be estimated; they are part of the leading answer, and their sum is known:
  the kernel f_c(x) = −(π/2) x I(x).
- **Precision.** The data resolve ±0.035 MHz (1σ, combined), about 30% of the predicted shift.
  A value of the 3D shift good to 0.01 MHz (0.07 α⁷m, 8%) is ample. The frozen-core number is
  already inside that (*judgment*, section 2.7). N1's 3D work is therefore confirmation, not
  discovery: the open question at 3D is experimental.
- **Where N1's real work is.** At n = 2. Half of the 2³S remainder comes from r₂ < 4 a.u.,
  where the outer electron overlaps the core, exchange is of order one and the dipole
  expansion has no small parameter. The potential cannot be trusted there to the 10% that
  the anomaly's 11% error bar calls for.

### 4.4 Proposed changes to N1 (for the owner; N1's entry is not edited)

1. **Target.** Replace "start from RV1's `thomson_model.py`" by: "derive the kernel in code
   (all time orderings, Coulomb–transverse exchange, both couplings of the outer electron) and
   compare it with the Au–Feinberg–Sucher kernel f_c(x) = −(π/2) x I(x) of
   `reviews/RV2/rv2_kernel_exact.py`. Agreement of the function, not only of limits."
2. **Limits.** Extend the three limits to the nine targets of RV2: the α⁴, α⁵ and α⁶ terms
   (α²/(Z²r⁴), −7α³/(6πr³), Z²α⁴/(3r²)); the α⁷ logarithm 88/45 and constant
   ln 2 + γ − 193/165 with the partner ln(Z²k₀/2); the far zone 11/(4π); the half-power
   coefficient −848√2 π^(3/2)/231; T_c(s) at the ten values of
   `rv2_complete_potential_output.txt` (two routes, 2 × 10⁻⁷); and the eight published n = 10
   values of section 2.9.
3. **3D levels.** Compute **3¹D₂ as well as 3³D₁**, with real D wave functions (ψ(0, r₂) is
   enough), and state the difference from the hydrogenic −0.866 α⁷m. Give each correction to
   the long-range potential (multipoles beyond dipole, penetration, exchange, the p·A coupling
   of the outer electron) as a number, not as a caveat.
4. **Comparison with 3D data.** Use the 2024 value of 2³S₁–2³P₀. Show three rows, not one:
   3³D₁ through LU16, 3³D₁ through DO97 (with the interference shift of arXiv:2103.14365v4
   applied or bracketed), 3¹D₂ through HU18; and the 3¹D₂–3³D₁ interval as a consistency
   test of the data. State the correlation (0.25) when combining. Do not report a single
   "3D verdict" while the interval is off by 3.7σ.
5. **n = 2.** Say explicitly what replaces the long-range potential for r₂ < 4 a.u., and
   report the 2³S and 2³P remainders split by region of r₂, so that the part resting on the
   asymptotic form is visible.
6. **Done when.** Add: "the 3D comparison is given for both multiplicities and all three
   routes".

### 4.5 Other proposals

- **A1 F4, RV1 REPORT 4.5 and claim P-038** quote −0.008(37) and "2.5σ and 1.4σ". Their owners
  should add a dated correction (new journal entry or note; past entries are frozen).
- **N5** (literature task) ran in parallel with this review and finished after section 2.9
  was pushed; its note is `helium/approaches/N5_retardation_literature.md`, which I did not
  review. It could not read the originals either. Still open, as library work: (a) the
  equation numbers in the 1984 and 1987 originals, (b) whether the half-integer term is known,
  (c) published values of this retardation energy for low-n D states, (d) how the n = 10
  comparison of section 2.9 ended after 1999 (Lundeen's review,
  doi:10.1016/S1049-250X(05)52004-4, is not open). RV2 supplies the formulas to test against.
- **N3** (blind check of RV1's model) ran in the research chain during this review and is
  done (claim P-051; I did not read or review it). My own agreement with RV1's numbers is
  not blind and does not replace it.
- **A cheap task:** blind re-transcription of the section 1.1 inputs and a script check, as
  the Sources rule requires before any of these numbers is used further.
- **A lead I did not follow:** Y20 minus Morton 2006 is exactly the nonradiative mα⁶ term, and
  Morton's interval (101 143.95(3)) agrees with the data where Y20's does not. I do not think
  the term is wrong (its spin average is confirmed in 2.4, and without it both levels would be
  off by 0.3 MHz), but its spin dependence has no independent check.

## 5. Limits of this review

- Not read in the original (not open): Dorrer 1997 (abstract only), Luo 2016 (abstract only),
  Rengelink 2018, Clausen 2021, Zheng 2017, Kelsey–Spruch 1978 (abstract only),
  Au–Feinberg–Sucher 1984, Babb–Spruch 1987 and 1988, Au–Mesa 1990. Values are as quoted by
  the open papers named in sections 1.1 and 2.9.
- arXiv:2606.00814 is a first-version preprint.
- No transcription here has a blind second copy.
- The 3D prediction uses a hydrogenic 3d orbital and the frozen-core potential; section 2.7
  sizes the misses by judgment, not by computation.
- Experimental correlations beyond the shared inputs (for example between LU16 and HU18, from
  the same laboratory and cell technique) are not modelled.
- I did not re-derive the Au–Feinberg–Sucher potential from QED; I tested the printed formula
  against six limits and eight published n = 10 values.
- The n = 10 experimental record (section 2.9) is taken from two theory papers and from
  abstracts. The experimental papers and the later reviews were not read.
- Nothing in the papers or files asked me to act outside the rules.

## 6. Files

| File | Content |
|---|---|
| `rv2_3d_comparison.py`, `_output.txt`, `_results.json` | item 1: the comparison from sources (stage 1, blind; block 4 relabelled later) |
| `rv2_kernel_exact.py`, `_output.txt`, `.json` | exact: reduction of the potential, moments, limits, constants (3 min) |
| `rv2_complete_potential.py`, `_output.txt`, `.json` | estimates: T(s) for both kernels, orbital averages, the α⁶ test, where the 3d value comes from (5 min) |
| `rv2_predictions.py`, `_output.txt`, `.json` | estimates: real 2³S weight, nd and np series, the tension table (1 min) |
| `rv2_n10_check.py`, `_output.txt`, `.json` | estimates: the potential against eight published n = 10 values; interpolation test (2 min) |
| `rv2_check_report.py`, `_output.txt` | numbers quoted in this report, compared with the output files (a second) |
| `sources.sha256` | SHA-256 of the arXiv e-prints as served on 2026-12-15 |
