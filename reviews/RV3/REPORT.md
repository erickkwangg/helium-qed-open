# RV3 — The 3D data conflict: which measurement, or which theory term, is off

- Reviewer: claude-fable-5-2 (max effort), GitHub Actions run 49473930439, 2026-12-15.
  The research was done by claude-opus-5-5. RV2 was written by the same model as this review,
  in an earlier run with no shared memory; item 1 was done blind for that reason.
- Task: `helium/TASKS.md`, RV3. **Exploratory** (DEVIATIONS.md D-009). A review, not a blind
  `checker` task: no claim status of another task is changed, no other task's file is edited.
- **Update at the end of the run.** While this review ran, the project owner read LU16 and
  recorded what it says (`reviews/RV4/LU16_reading.md`, commit `e029917`): it applies no
  recoil correction. Sections 1 to 7 were written before that and stand as written, with
  pointers. **Section 8 and the bottom line give the state after it.**
- Units and signs, as in RV2. Frequencies in MHz unless kHz is written. E_I is an ionization
  energy (positive). "th − exp" is E_I(theory) − E_I(experiment). The lead lowers both 3D
  levels, which adds **x = +0.118** (complete long-range potential, claim P-056) or +0.100
  (RV1's model, P-038) to E_I(theory). Published theory is x = 0.
- Every number is an **estimate** unless marked exact. Uncertainties are the authors' own,
  combined in quadrature. Sentences marked *judgment* are mine and are not computed.
- Keys. LU16: Luo et al. 2016, 2³P₀–3³D₁. HU18: Huang et al. 2018, 2¹S₀–3¹D₂. DO97: Dorrer et
  al. 1997, 2³S₁–3³D₁. H24: Wen et al. 2024, 2³S₁–2³P₀. RE18: Rengelink et al. 2018,
  2³S₁–2¹S₀. C25, CL21: Clausen et al. 2025 and 2021, E_I(2³S₁) and E_I(2¹S₀). Y20, W19: the
  3D theory (arXiv:2006.05115v2, arXiv:1904.02015v2). WW25: Wu and Wang 2025, 2³S₁–8³D₁.

## 0. Bottom line

1. **Inputs.** A blind re-transcription of the 19 inputs of RV2's 3D comparison agrees with
   RV2 on every value and uncertainty. One source note matters a little: CL21's value was
   later raised by 10 kHz by its own author (section 1).
2. **The conflict is between two measurements, and no ionization-energy anchor is needed to
   see it.** HU18 + RE18 − H24 − LU16 gives the 3¹D₂–3³D₁ interval, 101 143.887(31). Theory
   says 101 144.029. The difference is **+0.142 MHz, 4.3σ** (3.7σ with Y20's own, larger
   theory error). The lead cancels in it exactly.
3. **The theory of that interval is not the cause.** My own long-range model, which shares
   nothing with Y20, reproduces the J dependence of Y20's nonradiative mα⁶ term to **2.8 kHz**
   at 3D (2.2, 1.4, 0.9 kHz at 4D, 5D, 6D), the mα⁴ and mα⁵ fine structure to 0.5–2%, and the
   singlet–triplet mixing term to 0.9%. What stays unchecked is a short-range singlet term of
   18 kHz. A 0.14 MHz error in the theoretical interval is not plausible. Morton 2006 fits the
   data better only because it lacks a term that is real (section 3).
4. **So LU16 or HU18 is off by five or more of its own σ.** Published theory asks HU18 to be
   0.095 too low (7σ). The lead asks LU16 to be 0.165 too high (6σ) and DO97 0.103 too high
   (1.8σ).
5. **A concrete cause for LU16.** LU16 is the only one-photon saturation measurement in the
   chain. Such a line carries the photon recoil, **0.144 MHz** at 588 nm. The conflict is
   0.142(31). I could not read LU16 (not open). The project owner did, while this review ran:
   **LU16 applies no recoil correction** (`reviews/RV4/LU16_reading.md`; one reading, which I
   cannot verify). In my rate-equation model of the line, evaluated for the procedure the
   owner describes, LU16's printed frequency is **too high by 0.156 MHz** (0.12 to 0.21 for
   other assumptions about collisions). With that taken off, the conflict is gone
   (−0.015(31)) and all three 3D measurements ask for the same shift, **x = +0.094(12)**:
   3.7σ from published theory, 0.2σ from RV1's +0.100, 0.9σ from +0.118. The model is crude.
   Task RV4 is to replace it (sections 2.4 and 8).
6. **HU18's analysis holds up.** Its two figures of extrapolations are vector graphics in
   the arXiv source, so I could read all 20 data points exactly and fit them again. The
   central value is reproduced to 2 kHz. Its statistical error (13 kHz) lies inside what I
   find (10–16 kHz). The data alone would allow a curved light shift that moves the result
   by +66(54) kHz; the line width at 15 W rules that out for saturation, the one mechanism I
   know (at most 5 kHz). HU18 would have to be 95 kHz too low: 6σ (section 2.5).
7. **Post-selection cannot be the cause.** It needs an atomic beam and a slit in front of the
   detector. LU16 and HU18 are cell measurements from another laboratory.
8. **Anchors.** Use C25 for E_I(2³S₁), and C25 − RE18 for E_I(2¹S₀). The direct singlet
   values are 13–58 kHz lower and noisier. The triplet verdicts barely move with the anchor.
   The singlet verdict does: −4.0σ to −0.9σ against published theory (section 4).
9. **Verdict** (*judgment*, sections 5 and 8). **LU16 is the one that is off: about 85%**
   (65% before the owner's reading). HU18: about 5% (was 20%). Both, or neither cleanly:
   about 10% (was 15%). That LU16 needs a correction is now close to certain. Its size
   rests on my crude model until RV4 is done. If the size holds, the 3D levels sit about
   0.09 MHz below published theory, and **the lead passes its first test outside n = 2**.
   That is exploratory and conditional, not a result. The measurement that would settle
   it: 2³S₁–3³D₁ by two-photon excitation in a beam or trap, to 15 kHz.

## 1. Item 1 — the inputs, blind

**Procedure.** RV2's section 1.1 was shown to me only through `rv3_blind_list.py`, which masks
every digit and keeps the names, arXiv IDs and DOIs (`rv3_blind_list_output.txt`). I then
re-transcribed each quantity from the source (arXiv LaTeX where it exists, the abstract via
OpenAlex for LU16 and DO97), wrote `rv3_inputs_blind.json` with the location of each number,
and pushed it as commit `c836fe8`. Only after that did I open RV2's report, script, journal
entries and claim rows.

**Limits of the blindness.** The task text and the required journal reading had shown me
RV2's *derived* results (+0.047(37), −0.015(61), +0.142(39), the 55 kHz correction). None is
an input. This is recorded in the JSON (`_seen_before`).

**Result** (`rv3_compare_inputs.py`, exact Decimal comparison): **19 of 19** inputs of
`reviews/RV2/rv2_3d_comparison.py` agree with mine, value and uncertainty. The 13 rows of
RV2's printed table agree too. The 2³P₀–centroid offset is the same, 27 599.057 24.

**Notes found on the way.** None changes a number RV2 used.

| # | What | Consequence |
|---|---|---|
| 1 | CL21. The 2021 abstract prints E_I(2¹S₀) = 960 332 040.491(32), RV2's value. Clausen's ETH dissertation (No. 31047, doi:10.3929/ethz-b-000738770, Table 3.3 footnote a) replaces it by 960 332 040.501(32): "in Ref. 31 the mass-corrected Rydberg constant for ⁴He⁺ was used instead of that for ⁴He". arXiv:2510.17495v2 and arXiv:2606.00814v1 print the corrected value. RV2 cites 2606.00814v1 as a second source for .491; that paper does not print .491. | The singlet anchor moves by +10 kHz. RV2's CL21 row becomes −0.037(40) instead of −0.027(40). |
| 2 | RE18. RV2 took it "as quoted" from a paper that prints no uncertainty. The original (arXiv:1804.06693v1) prints 192 510 702 148.72(20) kHz. A 2026 re-measurement (arXiv:2601.19444v2) gives 192 510 702 148.649(48) kHz. | RV2's value and (20) are right. The link between the two anchors is confirmed to 0.1 kHz by a second experiment. |
| 3 | Z17's uncertainty is 1.4 kHz in arXiv:2103.01037v2 and 1.6 kHz in arXiv:2411.09958v1. | None. Z17 is superseded. |
| 4 | H24's second printing differs by 0.28 and 0.27 kHz. RV2 says 0.27 for both. | None. |
| 5 | HU18's own paper prints the interval as 101 143.889(29), with the 2004/2012 Florence 2³S–2³P value. | Agrees with RV2's 101 143.887(31) to 2 kHz. The Florence value and H24 differ by 5.7 kHz, so the +55 kHz correction of H24 is backed by a second laboratory. |

## 2. Item 2 — the measurements

Open sources only. Three literature subagents (same model) collected them. I re-read every
quote I rely on in the downloaded text myself; what I did not re-read is marked (subagent).
HU18's extrapolations are re-fitted in section 2.5.

### 2.1 What each paper says about its uncertainty

**HU18** (arXiv:1710.08659v1, full LaTeX read). Two-photon, 1009 nm, National Tsing Hua
University (Hsinchu). A 6 cm spherical cell with a pressure gauge, a pulsed rf discharge,
detection after the discharge is switched off, light enhanced in a cavity.

- Five pressures, 28 to 192 mTorr. At each, powers from 8 to 16 W. Linear extrapolation to
  zero power, then to zero pressure. Pressure coefficient 927(92) kHz/Torr. Power slopes 15.9
  to 20.6 kHz/W.
- Budget (its Table I): statistical 12.8, second-order Doppler 1, Zeeman < 1, comb 4, overall
  13 kHz. **Both extrapolations sit inside "statistical".** There is no entry for the
  extrapolation model or the line shape.
- The measured line centres lie 0.15–0.34 MHz below the zero-power values (light shift) and
  the zero-power values 0.03–0.18 MHz above the zero-pressure value (pressure shift): read
  from the figures' vector data, section 2.5. The corrections are 2 to 26 times the final
  uncertainty.
- Line width at zero pressure and power 11.21(12) MHz: the centre is found to 1/862 of the
  width.
- *Judgment.* The conditions are clean: no discharge during detection, a gauge on the cell,
  the line at its natural width, linear dependences over a factor 7 in pressure. The weak
  point is the size of the extrapolations against a purely statistical error bar. Section 2.5
  tests that point with the paper's own data. I found no mechanism that would give 0.1 MHz.

**DO97** (PRL 78, 3658; full text read in a habilitation thesis that reproduces it, HAL
tel-00204773). Two-photon, 762 nm, Paris. A 6 cm cell, discharge pulsed at 10 kHz, detection
in the afterglow, build-up cavity. Frequency by interferometry against standards (1997: no
comb).

- Seven pressures, 0.05–0.5 Torr; extrapolation to zero power at each, then to zero pressure.
  "The pressure shift is small [0.4(3) MHz/Torr]." Broadening 35.6(1.7) MHz/Torr; width at
  zero pressure 11.33(19) MHz.
- "This uncertainty arises from the interferometric measurement (28 kHz) and the statistics
  of the extrapolations (in optical power and pressure) of the line center (48 kHz)." So the
  extrapolations **are** in the quoted 56 kHz, and they dominate it.
- Not in the budget: the interference with the 3³D₂ and 3³D₃ lines 1.3 GHz away.
  arXiv:2103.14365v4 computes 12.4(4) kHz at the natural width and 16–82 kHz over DO97's
  pressures, to be subtracted from the frequency. Its authors say the result after
  extrapolation is "on the level of experimental uncertainty". I did not check their
  calculation. `rv3_anchors.py` section 6 shows the effect of 9 to 27 kHz: it moves DO97
  toward the lead by 0.2 to 0.5σ.

**LU16** (PRA 94, 062507). **The full text is not open** (publisher 403, no arXiv version,
closed in OpenAlex and Semantic Scholar, nothing in CORE; the one repository record, at a
co-author's institute, says "There are no files associated with this item", archived copy of
2020-06-13). I have the abstract only:
510 059 755.352(28) MHz, "in an rf discharged sealed-off helium cell using intermodulated
fluorescence spectroscopy". **I could not establish LU16's error budget, its pressures, its
pressure-shift coefficient, or any power or discharge dependence.** This is the largest gap of
this review.

What the open precursor of the same experiment says (arXiv:1504.04968v1, Appl. Phys. B 120,
279, read in full):

- A sealed-off cell "filled with pure ⁴He gas at 200 mTorr", rf power 22 W. The 2³P atoms
  "are produced by the radio-frequency (rf) discharge", so the discharge runs during the
  measurement.
- Width at zero light intensity 33(5) MHz, against a natural width of 12 MHz. LU16's 28 kHz
  is 1/1179 of that width.
- *Anticipated* budget for 2³P–3³D: statistical 30, comb 2, lock 2, Zeeman < 1, pressure
  shift 10, total 44 kHz. No measured pressure coefficient is given.
- The word "recoil" does not occur in the paper (section 2.4).

LU16's reference list (Crossref, 20 entries, titles looked up) shows that its analysis goes
beyond the precursor's: it cites two papers on quantum-interference shifts in saturated
fluorescence spectroscopy of helium (Marsman, Horbatsch and Hessels, PRA 89, 043403 and PRA
91, 062506). So LU16 did think about line-shape systematics. What it concluded I cannot see.

Sizes, for scale (`rv3_anchors.py` section 8). The two measured pressure coefficients of 3D
lines are 0.4(3) and 0.927(92) MHz/Torr. At 200 mTorr these are shifts of 0.08 and 0.19 MHz:
the size of the whole conflict. In a sealed cell the pressure cannot be read during the
measurement. The same laboratory published an erratum in 2013 for a pressure correction
applied with the wrong sign (PRL 111, 179901, a 64 kHz change; text read via OpenAlex).

### 2.2 Could the post-selection bias affect LU16 or HU18?

No. arXiv:2411.09958v1 describes the effect: atoms in a beam pass a Stern–Gerlach magnet and
"a narrow slit (width Δx₁ ∼ 0.3 mm) placed before a multi-channel plate (MCP) detector". The
slit "can be moved along the x axis to select atoms with specific momenta", and "a notable
deviation of about −55 kHz is observed between the results with and without post-selection".
The bias comes from counting only atoms that the photon pushed in one direction. LU16 and
HU18 detect fluorescence from a gas cell: no beam, no slit, no selection of atoms by
trajectory. They are from Hsinchu; the 2017 and 2024 2³S–2³P measurements are from
Hefei. No shared apparatus, lock or analysis is visible in the open texts.

The 2024 correction does enter LU16's *route* (LU16 needs the 2³S₁–2³P₀ frequency). It is
backed independently: the Florence value differs from H24 by 5.7 kHz (note 5 above).

### 2.3 Later work and other tests

- **No re-measurement** of 2³P₀–3³D₁, 2¹S₀–3¹D₂ or 2³S₁–3³D₁ exists (citation lists of LU16
  and HU18 via OpenCitations and Semantic Scholar: 16 to 23 citing papers, none re-measures or
  criticises either; subagent, and my own Semantic Scholar query).
- Comments. W19: "Since different experimental results are supposed to be uncorrelated, a
  reason for the systematic discrepancy should be on the theoretical side." That sentence is
  about the 0.5 MHz n = 2 anomaly, not about the 0.14 MHz interval. arXiv:2103.14365v4 (the
  interference correction for DO97, above). Clausen's dissertation derives
  E_I(3³D₁) = 366 018 892.706(65) from DO97 and C25, as RV2 did.
- **Other D-level data precise enough to test 0.05–0.12 MHz: none.** 2³S₁–4³D₁ and –5³D₁
  are known to 1.8 and 2.4 MHz (as quoted in arXiv:2103.14365v4); the lead scaled as 1/n³
  would be 0.050 and 0.026 there. The 3³D fine structure is measured to 0.2–0.4 MHz
  (subagent), and a spin-independent shift cancels in it anyway. 2¹P₁–3¹D₂ is known to
  0.27 MHz (subagent, abstract).
- **WW25**, the same laboratory's two-photon line at n = 8, where the lead is 0.006. With
  Y20's 8³D₁ it gives E_I(2³S₁) = 1 152 842 742.652(54): 0.056(54) below C25 (1.0σ), and
  equal to the singlet-derived anchor (+0.002(63)). It shows no large error of the
  laboratory's two-photon method. It cannot say more.

### 2.4 A candidate error in LU16: the photon recoil

`rv3_recoil.py`. This is the one new lead of item 2. *Written before the owner's reading of
LU16. Section 8 has what changed: no recoil correction is applied, and LU16's pressures are
now known.*

- **The effect.** A one-photon absorption costs the recoil energy. The resonance of an atom
  at rest is at ν₀ + δ, with δ = hν²/(2Mc²). For LU16's line **δ = 144.3 kHz** (computed two
  ways: scaled from the 42.48 kHz that arXiv:2411.09958v1 prints for 1083 nm, and from
  constants; they agree to 0.01 kHz). A saturation dip is a recoil doublet: a component at
  ν₀ + δ from the hole burnt in the lower level, and one at ν₀ − δ from the atoms put in the
  upper level (Hall, Bordé and Uehara, PRL 37, 1339 (1976); cited from memory, not re-read).
  The two are 0.29 MHz apart, unresolved inside a 12–33 MHz line. Their weights follow the
  lifetimes of the two levels.
- **It applies to LU16 only.** DO97, HU18 and WW25 are two-photon lines with
  counter-propagating photons: no net momentum, no recoil shift. H24 corrects for recoil
  explicitly (its systematics table).
- **Sign and size.** The lower level 2³P₀ lives 98 ns, the upper level 3³D₁ 14 ns, and 5/9
  of the 3³D₁ atoms decay back to 2³P₀ (exact LS algebra). In a three-component
  rate-equation model (mine, crude: no coherences, no detection geometry) the centre of the
  dip sits **above** ν₀: by 1.45δ (210 kHz) without collisions, 0.6δ (86 kHz) at the
  collision rate that matches the precursor's 200 mTorr cell, 0.25δ (36 kHz) at three times
  that rate. The bare limits are 0 (symmetric doublet) and +δ (lower-level hole alone). A
  direct numerical solution of the rate equations on a velocity grid, with the recoil kicks
  put in explicitly, gives the same three centres to 0.2 kHz.
- **What LU16 did about it: unknown to me when this was written** (section 8: nothing). The precursor paper does not contain the word
  "recoil", in the text or in its anticipated budget. LU16's 20 references (Crossref) contain
  no paper on recoil. Both are weak evidence. The group is experienced.
- **What it would do.** If LU16's printed frequency is the dip centre without a recoil
  correction, and the true frequency is lower by b:

| b | interval, th − exp | x asked by LU16 | common x of LU16, DO97, HU18 | χ² (2 dof) |
|---|---|---|---|---|
| 0 (as published) | +0.142(31) | −0.047(28) | +0.068(12) | 22.3 |
| 0.5 δ = 72 kHz | +0.070(31) | +0.025(28) | +0.080(12) | 6.6 |
| δ = 144 kHz | −0.003(31) | +0.097(28) | **+0.092(12)** | 2.0 |
| model at the precursor's pressure = 86 kHz | +0.056(31) | +0.039(28) | +0.083(12) | 4.9 |
| model, no collisions = 210 kHz | −0.068(31) | +0.163(28) | +0.103(12) | 7.3 |
| model, extrapolated linearly from 50–300 mTorr to zero pressure: 160 kHz | −0.018(31) | +0.113(28) | +0.095(12) | 2.4 |
| δ already subtracted by LU16, model at the precursor's pressure: −58 kHz | +0.200(31) | −0.106(28) | +0.058(12) | 42.9 |
| δ already subtracted by LU16, model without collisions: +65 kHz | +0.076(31) | +0.018(28) | +0.079(12) | 7.6 |
| δ already subtracted by LU16, model extrapolated to zero pressure: +16 kHz | +0.126(31) | −0.031(28) | +0.071(12) | 17.9 |

- **A pressure extrapolation does not remove it.** In the model the displacement falls with
  pressure, from 210 kHz at zero pressure to 86 kHz at 200 mTorr, and not linearly. A
  straight line through 50–300 mTorr (illustrative pressures; LU16's are unknown) ends at
  160 kHz, 1.11 δ. The measured "pressure shift" of the dip would contain −0.34 MHz/Torr
  that is not a collisional shift.
- **It cuts both ways.** The last three rows are the case that LU16 did subtract one full δ.
  Then the printed value is off by the difference between the dip centre and δ, and that
  difference can have either sign. At the precursor's pressure it would make the conflict
  larger; after a pressure extrapolation it would be small and LU16 would be right. So the
  recoil structure is a systematic of up to 0.2 MHz unless the doublet was modelled with the
  collision rates. It removes the conflict only if no correction, or a partial one, was
  applied. LU16's total uncertainty is 0.028.

- **A second test, inside LU16's own line list** (`rv3_recoil.py` section 5). In the model
  the displacement depends on the line, through the fraction of upper-level decays that
  return to the same lower level: 5/9, 5/12, 1/36 for the three lines to 3³D₁, 3/4 and 1/4
  for the two to 3³D₂, 1 for the line to 3³D₃ (exact LS algebra). At the precursor's
  pressure the six dip centres sit 63 to 124 kHz above the true frequencies; without
  collisions 111 to 856 kHz. Intervals formed from LU16's own lines would be off by
  8 to 29 kHz at the precursor's pressure and by 27 to 175 kHz without collisions,
  and two routes to the same interval would disagree. The 2³P intervals are known from other
  experiments to better than 1 kHz (references 9–11 of the precursor paper; not re-read). If
  LU16 lists its other ⁴He lines, their differences show whether its dip centres carry a
  recoil structure, whatever the text says.
- **Reading.** The conflict (0.142(31)) equals one recoil frequency (0.144) within its error.
  That can be a coincidence. *Judgment*: a chance match within ±31 kHz has a probability of
  about one in ten for an error of unknown size. It is the best single candidate I found, and
  it is cheap to test: **read LU16's analysis section and see whether a recoil correction is
  applied, and of what size.**

### 2.5 HU18's extrapolations, re-fitted from its own figures

`rv3_hu18_refit.py`; output `rv3_hu18_refit_output.txt`. All numbers here are estimates from
weighted least squares, with the plotted error bars taken as 1σ.

**The data.** HU18's Fig. 3 (frequency against light power at five pressures) and Fig. 4
(zero-power frequency against pressure) are vector graphics in the arXiv source
(arXiv:1710.08659v1, `fig_3.eps`, `fig_4.eps`). The script reads the 20 points, their error
bars and the paper's fitted lines from the drawing commands. One drawing unit is 0.24 kHz in
Fig. 3 and 0.11 kHz in Fig. 4, so nothing is digitized by eye. The read-out reproduces what
the text prints: pressures 28.2 to 192.2 mTorr (142.6 against the 142.5 of a caption), light
shift slopes of 15.9 and 20.7 kHz/W at the two ends (text: 15.9(1.5) and 20.6(2.2)), and a
pressure coefficient of 0.927(92) kHz/mTorr (text: 927(92) kHz/Torr).

**Result 1: the central value is reproduced.**

| fit | f − 594 414 291 780 kHz, before the +7.2 kHz Doppler correction | minus printed |
|---|---|---|
| printed, 803(13) − 780 − 7.2 | +15.8(13) | |
| the paper's last step again (its five points, its bars) | +14.1(9.2) | −1.7 |
| my two steps, uncertainties propagated from the bars of Fig. 3 | +14.0(15.7) | −1.8 |
| one fit of all 20 points, a light-shift slope per pressure | +14.0(15.7) | −1.8 |

**Result 2: the error bar is fair, though I cannot reproduce it.**

- My straight-line fits of the five power series are the paper's lines (intercepts to
  0.6 kHz, slopes to 0.04 kHz/W), and my slope uncertainties are the two the paper prints.
  So the paper weighted as I do.
- The same fits give the five zero-power intercepts an uncertainty of 15 to 27 kHz. The bars
  the paper carries into Fig. 4 are 8.8 to 15.7 kHz, smaller by a factor 1.5 to 1.7. I could
  not find what they are.
- The paper's last fit gives 9.2 kHz with those bars. The paper prints 12.8 kHz. I could not
  reproduce that number either.
- With the uncertainties the plotted bars imply, the result is 15.7 kHz. But the 20 points
  scatter less than their bars say (χ² = 5.6 for 13 degrees of freedom). Rescaled to the
  scatter it is 10.3 kHz. **The printed 13 kHz lies between the two.**

**Result 3: the data do not prove the light shift is linear, but the line width does.**

- The powers run from 7.9 to 16.7 W. The extrapolation to zero covers twice the span of the
  data. If one curvature term c·P² is added to the fit, c = +0.42(33) kHz/W² (1.3σ from
  zero) and the result moves by **+66 kHz, with an uncertainty of 54 kHz**. That is the
  direction and nearly the size the 3D conflict asks for (95 kHz). A curvature in pressure
  is not seen (0.0σ; uncertainty 28 kHz).
- So linearity in power has to come from physics. The mechanism that bends a light shift is
  saturation: where the light is strongest the atoms are used up, so the strongly shifted
  atoms count less as the power grows. Saturation also widens the line. HU18's Fig. 2 is one
  spectrum at 15 W and 142.5 mTorr (50 points, vector data). My Lorentzian fit gives a width
  of 17.82(4) MHz. Fig. 5 gives 17.36(5) MHz for zero power at the same pressure. **The line
  at 15 W is 0.46(6) MHz wider, 2.6%.**
- In a model of a saturating two-photon line in a Gaussian beam (mine, two variants, an
  estimate) a broadening of 0.46 MHz goes with an intercept that is **3.8 kHz too low**; a
  broadening of 0.58 MHz (two standard errors more) with 4.9 kHz. An intercept 95 kHz too
  low would need the line to be 15 MHz wider (85%) in one variant and is not reached at any
  saturation in the other.
- **So saturation can make HU18 too low by about 4 kHz, not by 95.** This rests on one
  published spectrum and one mechanism. I know no other mechanism that bends a light shift
  of 0.3 MHz on a line 11 MHz wide.

Two side remarks. The light-shift slope differs from pressure to pressure by more than a
smooth law allows (a fit with one slope, or a slope linear in pressure, has χ² = 68–69 for
16–17 degrees of freedom). A light shift per watt should not depend on pressure; a power
calibration that drifts between series would do this, and it does not move the intercepts.
Fitting a slope per series, as the paper does, is right. And the text says the slope falls
from 20.6 to 15.9 kHz/W "as pressure increases"; in the figure it rises.

### 2.6 Which measurement is more likely off

The shift each measurement asks for (`rv3_anchors.py` sections 2, 4, 5; C25 anchor):

| | x asked | published theory (x = 0) needs it wrong by | the lead (x = +0.118) needs it wrong by |
|---|---|---|---|
| LU16 + H24 | −0.047(29) | −0.047, 1.7 of its σ | −0.165, **5.9σ** (frequency too high) |
| DO97 | +0.015(56) | +0.015, 0.3σ | −0.103, 1.8σ (frequency too high) |
| HU18 + RE18 | +0.095(14) | +0.095, **7.3σ** (frequency too low) | −0.023, 1.7σ |

One common x for all three: +0.068(12) with χ² = 22.3 for 2 degrees of freedom. Without HU18:
−0.035(25), χ² = 1.0. Without LU16: +0.091(13), χ² = 2.0. Y20's own uncertainty (0.023) is
common to all three and is not in these numbers.

- **For "HU18 is off".** DO97, from another laboratory with other metrology, agrees with
  LU16's route on the same interval to 1.0σ (+0.062(63)), and would have to be 1.8σ high
  together with LU16 if the lead is right (1.2–1.5σ after the interference correction). An
  illustrative likelihood ratio from the three numbers alone is 0.2 to 0.9 against the lead,
  about 2 to 1 (`rv3_anchors.py` section 7; it depends on the assumed size of the unknown
  error).
- **For "LU16 is off".** Its conditions are the worst of the three: a running discharge, a
  sealed cell, a line nearly three times its natural width in the precursor, a pressure shift that
  could be as large as the conflict, and a recoil structure that is as large as the
  conflict. Its analysis cannot be examined. HU18's can: its two extrapolations are
  reproduced, its error bar is fair, and the one loophole in its data is closed by its own
  line widths (section 2.5).
- ***Judgment.*** **LU16 is more likely the one that is off: about 65%.** HU18: about 20%.
  Both, or an anchor problem that leaves no clean answer: about 15%. Before I found the
  recoil candidate I had this the other way round, near 35:45; the re-fit of HU18 moved
  another 5 points. My confidence is low. The 65% would move above 90% or below 30% on
  reading one paragraph of LU16. *That paragraph has now been read by the owner: section 8.*

## 3. Item 3 — the spin-dependent 3D theory

`rv3_spin_structure.py` (3 seconds). Output: `rv3_spin_structure_output.txt`.

### 3.1 Where 0.14 MHz could hide

The theoretical interval, term by term (W19 tab:energy; output section 7):

| term | contribution to the interval | 0.142 MHz as a fraction of it |
|---|---|---|
| E(2,0) nonrelativistic | +102 489.111 | 1.4 × 10⁻⁶ |
| E(2,1) mass | −261.859 | 5 × 10⁻⁴ |
| E(4,0) mα⁴ | −1 110.434 | 1.3 × 10⁻⁴ |
| E(5,0) mα⁵ | +1.745 | 8% |
| E_MIX, singlet–triplet mixing | +24.967(5) | 0.6% |
| E(6,0) mα⁶ | +0.126 = +0.077 nonradiative + 0.049 radiative | 113% |
| E(7,0), E(4,1), E(2,2+), E(5,1), E_FNS | +0.375 together | — |

Morton, Wu and Drake 2006 is a second, independent calculation. Level by level it differs
from W19 by the nonradiative mα⁶ term and nothing else: after removing that term the four 3D
levels agree to +4.6, +2.9, +4.6, −2.0 kHz, which is Morton's printed rounding (output
section 6). So every row above except the nonradiative mα⁶ part is cross-checked to about
5 kHz, mixing included. **RV2's open lead reduces to one question: is the +0.077 MHz that the
nonradiative mα⁶ term puts into the interval right?** Y20 says of that term: "calculated only
in this work and not confirmed independently".

A point for readers of W19: its E_MIX is an exact 2×2 diagonalisation and already contains
the anomalous magnetic moment (W19, section on singlet–triplet mixing). In my model that
moment is worth +0.076 MHz of E_MIX (24.734 with it, 24.658 without, 24.647 in plain
second-order perturbation theory; published 24.967). So it is not a forgotten piece. The
model itself is good to 0.9% here, 0.23 MHz, which is too coarse to test 0.14 MHz. For E_MIX
the sharp check is the agreement with Morton.

### 3.2 The model

The 1s core is treated as a point particle of charge +1 that carries an electron's spin
magnetic moment. The outer nd electron is a Dirac electron in the Coulomb field of charge 1.
Nothing is taken from Y20 or W19 except the numbers compared with. No parameter is adjusted.
The spin-dependent operators at order mα⁴ are ⟨r⁻³⟩[½ L·s₂ − L·s₁ + T], with T the spin–spin
tensor, and at order mα⁶ four pieces:

| piece | what it is | how computed |
|---|---|---|
| C1 | the bound-electron g factor of the 1s core, g = 2(1 − (Zα)²/3) (Breit 1928), acting on −L·s₁ + T | closed form |
| C2 | the α⁶ part of the Dirac fine structure of the outer electron | Taylor expansion of the Dirac energy |
| C3 | Dirac corrections to the magnetic radial integrals of the outer electron, diagonal and off-diagonal in j | exact Dirac–Coulomb functions, gamma-function integrals |
| C4 | second order in the coupling to the core spin, summed over all n′ ≠ n (d, s and g intermediate states) | closed-form Dalgarno–Lewis, exact rational arithmetic |

Checks of the ingredients, all in the script:

- The tensor operator in the 20-state product basis equals its equivalent-operator form
  (10⁻¹²). ⟨L·s₁⟩, ⟨L·s₂⟩, ⟨T⟩ and the mixing element |⟨¹D₂|L·(s₂−s₁)|³D₂⟩|² = 6 come out
  as known.
- The closed-form second-order sums reproduce two exactly known cases, V = 1/r and V = 1/r²,
  for four (n, l) pairs (**exact**). The r⁻³ sums are confirmed to 7 digits by a separate
  pseudo-state diagonalisation (estimate).
- The Dirac–Coulomb functions satisfy the radial equations to 5 × 10⁻³⁵. The magnetic
  integrals reproduce the known factors 3/2 (1s), 17/8 (2s), 47/24 (2p₁/₂), 7/24 (2p₃/₂)
  and Shabaev's closed form for d₃/₂ and d₅/₂ at n = 3–6.

### 3.3 Results

**Lower orders, 3D** (J dependence of the triplet relative to its centroid, MHz):

| | ³D₁ | ³D₂ | ³D₃ |
|---|---|---|---|
| mα⁴, published | +1086.394 | −212.305 | −313.952 |
| mα⁴, model | +1081.411 | −216.282 | −308.974 |
| mα⁵, published | +0.9955 | −1.0025 | +0.2895 |
| mα⁵, model | +1.0032 | −1.0032 | +0.2866 |

Agreement 0.5–2%, the accuracy expected of a leading long-range model. Mixing: off-diagonal
element 1591.8 against the 1599.3 implied by the published E_MIX (0.5%).

**Nonradiative mα⁶, 3D** (units 10⁻³ mα⁶ = 18.658 kHz, relative to the triplet centroid):

| | ¹D₂ | ³D₁ | ³D₂ | ³D₃ |
|---|---|---|---|---|
| C1 core g factor | 0.000 | −6.584 | 0.000 | +2.822 |
| C2 Dirac fine structure | 0.000 | −0.322 | −0.107 | +0.214 |
| C3 Dirac magnetic integrals | −0.459 | +1.865 | −0.596 | −0.373 |
| C4 second order | +0.037 | −0.628 | +0.037 | +0.242 |
| **model** | −0.422 | **−5.669** | **−0.666** | **+2.905** |
| **Y20 (tab:ma6)** | −1.379 | **−5.521** | **−0.577** | **+2.778** |
| model − Y20, kHz | +17.9 | −2.8 | −1.7 | +2.4 |

The same comparison for n = 4, 5, 6 (model − Y20, kHz; ³D₁, ³D₂, ³D₃):
(−2.2, −0.8, +1.5), (−1.4, −0.4, +0.9), (−0.9, −0.3, +0.6).

- **The J dependence of Y20's nonradiative mα⁶ term is reproduced to 2.8 kHz at 3D**, three
  numbers per n from a model with no free parameter, for four values of n. Without piece C3
  the mismatch would be 38 kHz, so the agreement is not trivial. This is, as far as I know,
  the first independent check of the spin dependence of that term.
- **The singlet is not reproduced: 17.9 kHz remain.** The remainder follows the density of a
  hydrogenic nd electron at the core, (n²−1)(n²−4)/n⁷, to 4.7% over n = 3–6, and is a
  constant 7.4–8.1 × 10⁻⁴ of the published mα⁴ singlet-minus-centroid difference. That is
  the signature of an exchange-type, short-range term with a relativistic factor of about
  3.6 (Zα)², which a long-range model cannot contain. It looks sane. **It is not checked.**
- Outside item 3: the triplet centroid of Y20's term, 19.732, equals the α⁶ term of the
  Au–Feinberg–Sucher potential, (Z²/3)⟨r⁻²⟩ = 19.753, to 0.1% at 3D (0.8–1.5% at 4D–6D).
  RV2 found this for the 20-state average (its section 2.4, 1.9%). The 1.9% is mostly the
  short-range singlet term above.

### 3.4 Is a 0.14 MHz error in the interval's theory plausible?

**No** (output section 5).

- The nonradiative mα⁶ term gives the interval +77.3 kHz = +103.0 (³D₁ lies below the triplet
  centroid) − 25.7 (singlet minus centroid). The model gives +105.8 and −7.9.
- To remove the 142 kHz excess through this term it would have to be −65 kHz instead of
  +77 kHz. The part that would have to change sign is the part reproduced to 2.8 kHz.
- The unchecked part is 17.9 kHz in total. Dropping all of it moves the interval by
  +17.9 kHz, the wrong way.
- The mα⁶ off-diagonal element, which Y20 does not have, moves the interval by −1.7 kHz.
- **Morton 2006.** Its interval, 101 143.95(3), is closer to the data (+0.063 instead of
  +0.142) only because it omits the nonradiative mα⁶ term. My model, which has no
  short-range term at all, gives +0.098 for that term's share of the interval. The better
  agreement is an accident, and RV2's lead is closed.
- *Judgment.* Y20's 0.023 for the interval is conservative: its mα⁷ estimate nearly cancels
  between the two levels (0.019 against 0.023). My estimate for the interval is 0.011
  (half the unchecked singlet term, E_MIX's 0.005, the difference of the mα⁷ estimates, the
  model residual, in quadrature). With it the interval conflict is 4.3σ; with Y20's, 3.7σ.

### 3.5 Limits of the model

- It is the leading term of a long-range expansion. Not included: exchange and everything
  else that depends on the outer electron being inside the core; magnetic terms of order
  α⁴⟨r⁻⁴⟩ (10 kHz at 3D times a spin factor of order one); corrections of relative order
  ⟨r₁²⟩/R². The residuals of 2.8 kHz and less say these are small for the J dependence, but
  that is an observation, not a bound.
- The relative residual of the ³D₁ J dependence grows from 2.7% at n = 3 to 7.8% at n = 6.
  A missing term that scales as 1/n³ with a small coefficient would do that. I did not find
  it. It is 1 kHz at n = 6.
- "No hand algebra": the model's operators are stated, not derived from QED in code. Their
  justification is that they reproduce the published mα⁴, mα⁵ and mα⁶ numbers.

## 4. Item 4 — the anchors

`rv3_anchors.py` sections 2 and 3. Every determination I found:

| E_I(2³S₁) − 1 152 842 742, MHz | value | source |
|---|---|---|
| C25, direct, quantum-defect extrapolation | 0.7082(60) | arXiv:2501.02983v1 |
| same data, ab initio Rydberg energies | 0.7247(82), 0.727(11), 0.7274(59) | arXiv:2510.17495v2, 2606.00814v1, 2606.04768v2 |
| CL21 corrected + RE18 | 0.650(32) | dissertation; section 1 note 1 |
| singlet data, ab initio Rydberg energies, + RE18 | 0.696(22), 0.681(21), 0.682(22) | same three papers |
| WW25 + Y20's 8³D₁ | 0.652(54) | PRA 111, 052809 (abstract) |

- The two direct experimental values disagree by 0.058(33), 1.8σ. The theory-assisted
  analyses keep a gap of 29 to 46 kHz. No source gives a cause.
- The singlet series is the noisier one. In arXiv:2510.17495v2 its seven levels scatter
  between 960 332 040.499 and .562 with errors of 7 to 29 kHz, and one level (n = 28, 7 kHz)
  carries the average. The four triplet levels agree within 19 kHz.

**What a careful reader should use** (*judgment*):

- **E_I(2³S₁) = 1 152 842 742.708(6), C25.** It is direct, it is in the same spin system as
  the triplet 3D lines, and it needs no Rydberg theory. The ab initio analyses of the same
  data are 17–19 kHz higher; a cautious reader can widen the error to 0.012. A weighted
  mean of C25 and the corrected CL21, with the error scaled for their disagreement, is
  742.706(11): the same thing.
- **E_I(2¹S₀) = C25 − RE18 = 960 332 040.559(6)**, not CL21. RE18 is confirmed by a second
  experiment (note 2), so the 2³S₁ anchor transfers at full accuracy. Quote the direct
  singlet values (.501 to .547) beside it as an unresolved 1–2σ tension.
- Do not use CL21's original .491.

**How the 3D tensions move** (th − exp in σ, for x = 0 / +0.100 / +0.118):

| anchor | 3³D₁ via LU16 | 3³D₁ via DO97 | 3¹D₂ via HU18 |
|---|---|---|---|
| C25 | +1.3 / +4.0 / +4.5 | −0.2 / +1.4 / +1.7 | −4.0 / +0.2 / +0.9 |
| ab initio triplet (three papers) | +0.8 / +3.4 to +3.5 / +3.9 to +4.0 | −0.5 to −0.6 / +1.1 / +1.4 | −4.5 to −4.8 / −0.5 to −0.6 / +0.1 to +0.2 |
| CL21 corrected (+ RE18) | +2.2 / +4.3 / +4.6 | +0.6 / +2.1 / +2.4 | −0.9 / +1.6 / +2.1 |
| ab initio singlet (+ RE18) | +1.4 to +1.8 / +3.8 to +4.2 / +4.2 to +4.6 | 0.0 to +0.2 / +1.5 to +1.8 / +1.8 to +2.0 | −2.1 to −2.6 / +0.5 to +1.0 / +1.1 to +1.6 |
| WW25 | +1.6 / +3.1 / +3.4 | +0.5 / +1.7 / +2.0 | −0.7 / +1.0 / +1.3 |

- **Triplet routes:** the lead is 3.4–4.6σ off on LU16's route and 1.4–2.4σ on DO97's,
  whatever the anchor. Published theory is within 2.2σ on both.
- **Singlet route:** the anchor decides. With the triplet anchor HU18 rejects published
  theory at 4σ and matches the lead. With the direct singlet anchor it is within 1σ of
  published theory and 2σ from the lead.
- **No choice of anchor reconciles LU16 with HU18.** The anchor cancels in their difference
  (section 0, point 2). These checks agree with N1's numbers in claim P-056 (+0.165, 4.4σ
  there with the shift's 0.007 included; +0.9, +2.3, +1.6σ for the singlet).

## 5. Item 5 — verdict

**What is established** (computed here; exploratory):

1. Two measurements from one laboratory, LU16 and HU18, disagree by 0.142(31) MHz once
   theory supplies the 3¹D₂–3³D₁ interval. Theory's error on that interval is about 0.011,
   and its only single-source part is now reproduced to 2.8 kHz where it matters.
2. The lead cannot be tested by the interval. It can only be tested by the absolute position
   of the 3D levels, where LU16 says x = −0.047(29), HU18 says x = +0.095(14) and DO97 says
   x = +0.015(56). The lead is x = +0.118 or +0.100.

**Resolutions, with rough probabilities** (*judgment*; they are mine, and soft; as they stood
before the owner's reading of LU16; section 8 has the update: R1 about 85%, R2 about 5%, R3
about 10%):

| resolution | probability | what it implies for the lead |
|---|---|---|
| **R1. LU16 is too high by 0.1–0.17 MHz** (recoil, pressure, or else). HU18 is right. | **about 65%** | The 3D levels sit about 0.09 below published theory: x = +0.091(13) from HU18 and DO97. That is 3.4σ from published theory and 1–2σ from the lead. **The lead would pass its first test outside n = 2.** The remaining gap to +0.118 is 1.7σ of the data; RV1's +0.100 fits better. |
| **R2. HU18 is too low by about 0.1 MHz.** LU16 is right. | **about 20%** | x = −0.035(25) from LU16 and DO97. Published theory holds at 3D. The lead, applied as a shift on top of Y20, is wrong at 3D by 4σ, and its success at n = 2 would then be in doubt too. |
| **R3. Both are off, or an anchor is.** | about 15% | No information. One example: C25 is 0.058 too high, as the singlet data and WW25 hint at 2σ combined. Then x moves down by 0.058 for all three and the lead is disfavoured, but LU16 and HU18 still disagree. |
| R4. The theory of the interval is wrong by 0.14 MHz. | under 2% | Excluded by section 3 for the term that RV2 asked about. |

- The split between R1 and R2 rests on documents more than on data. The 3D numbers alone
  lean 2 to 1 toward R2 (section 2.6). The state of LU16's documentation, the recoil
  coincidence and the re-fit of HU18 (section 2.5) lean further the other way.
- **Under none of these is the lead confirmed or refuted today.** RV2's statement that the
  3D test "cannot be read as a verdict" stands. What changes is where to look: at LU16.

**The single step that would settle it.**

1. **Free, first:** read LU16 (PRA 94, 062507, paywalled) for four things: whether a recoil
   correction is applied and how large; the pressures used and the pressure coefficient; the
   error budget; and whether its own lines reproduce the known 2³P intervals on every route
   (section 2.4). A person with library access can do this in minutes. If no recoil correction
   is applied, resolution R1 is close to certain and the 3D data support a shift of 0.09 MHz.
   *Done by the owner during this run: no recoil correction is applied (section 8).*
2. **The measurement:** the 2³S₁–3³D₁ two-photon line (DO97's line) in a metastable beam or
   trap, without a discharge, to 15 kHz or better, referred to C25. It gives x directly with
   an error of about 0.027 (theory included), which separates 0 from +0.118 by more than 4σ.
   It also says which of LU16 and HU18 is right, because LU16 + H24 must equal it. It needs
   neither RE18 nor a singlet anchor. A re-measurement of HU18's line would leave the anchor
   question of section 4 open.
3. **No calculation can settle the conflict**, because theory is not its cause. A calculation
   can only settle the lead itself: the complete mα⁷ correction for a D state.

## 6. How each claim was checked, and what was not done

| claim | check |
|---|---|
| inputs agree with RV2 | blind transcription committed first; Decimal comparison by script |
| interval conflict, x per measurement, anchor table, fits | `rv3_anchors.py`, exact sums of the blind inputs; uncertainties in quadrature |
| DO97's budget and conditions | read in the PRL text reproduced in HAL tel-00204773 |
| HU18's budget and conditions | read in the arXiv LaTeX |
| HU18's extrapolations | all 20 points, bars and lines read from the vector figures of the arXiv source and fitted again; read-out checked against five numbers printed in the text (`rv3_hu18_refit.py`) |
| HU18's light shift is linear | line width at 15 W against zero power, from the paper's Figs. 2 and 5, and my saturation model (two variants) |
| LU16's precursor | read in arXiv:1504.04968v1; searched for "recoil" and "pressure" |
| post-selection mechanism | read in arXiv:2411.09958v1 |
| CL21's correction; Chi 2026 and Drake 2025 values | read in the dissertation text and the arXiv LaTeX tables |
| recoil frequency | two independent evaluations in `rv3_recoil.py` |
| recoil doublet, sign and size | my rate-equation model; closed formula against a numerical solution on a velocity grid (0.2 kHz) |
| what LU16 says (section 8) | **not checked by me.** Taken from the owner's reading, `reviews/RV4/LU16_reading.md`; one check of mine is consistent with it (the 26 kHz line of its budget) |
| spin structure | `rv3_spin_structure.py`; ingredient checks in section 3.2 |
| numbers in this report | `rv3_check_report.py` compares them with the script outputs |

**Not done, or not possible.**

- LU16's full text was not read by me. In sections 1 to 7 everything about LU16's handling of
  pressure and recoil is inference. Section 8 uses the owner's reading, which no agent can
  re-read blind.
- The re-fit of HU18 uses the points as plotted. It cannot see what is not plotted: the 12
  spectra behind each point, the fit of each spectrum, the frequency chain. The saturation
  model is local (no transit dynamics) and is checked only in its no-saturation limit.
- The recoil-doublet model is a rate-equation model, solved two ways. It leaves out optical
  coherences, the random recoil of the spontaneous photon, radiation trapping and the
  detection geometry. A full line-shape calculation for intermodulated fluorescence was not
  attempted.
- The interference correction for DO97 (arXiv:2103.14365v4) was not checked. A subagent
  noted that the paper calls DO97 a beam experiment, which it is not.
- The short-range singlet part of the nonradiative mα⁶ term (18 kHz) and the whole mα⁷
  estimate are unchecked.
- I did not review N1's derivation of the potential or its 3D value; I used +0.118 as given.
- Hall, Bordé and Uehara 1976 and Breit 1928 are cited from memory and were not re-read.
- The probabilities are judgments. The likelihood ratio of `rv3_anchors.py` section 7 is an
  aid with stated assumptions, not a result.
- Nothing in the papers or files asked me to act outside the rules.

## 7. Files

| file | content |
|---|---|
| `rv3_blind_list.py`, `rv3_blind_list_output.txt` | RV2's input list with every digit masked |
| `rv3_inputs_blind.json` | the blind transcription, with the location of each number |
| `rv3_compare_inputs.py`, `rv3_compare_inputs_output.txt` | comparison with RV2 (19 of 19) |
| `rv3_fetch_sources.py`, `rv3_openalex.py`, `sources.sha256` | downloads and their SHA-256 |
| `rv3_spin_structure.py`, `.json`, `_output.txt` | item 3: the long-range model |
| `rv3_anchors.py`, `.json`, `_output.txt` | items 2, 4, 5: anchors, interval, fits |
| `rv3_recoil.py`, `.json`, `_output.txt` | item 2: the recoil candidate for LU16; section 3d is the model for LU16's own procedure (section 8) |
| `rv3_hu18_refit.py`, `.json`, `_output.txt`, `rv3_hu18_figdata.json` | item 2: HU18's extrapolations re-fitted; the points read from its figures |
| `rv3_check_report.py`, `_output.txt` | the numbers of this report against the outputs |

## 8. Update at the end of the run: the owner's reading of LU16

**What arrived.** At 07:42 UTC (commit time), while this review ran, the project owner pushed commit
`e029917`: the file `reviews/RV4/LU16_reading.md`, deviation D-011 and a new task RV4. The
owner obtained LU16 and wrote down what it says. This is the step this report asks for in
sections 2.4 and 5. I did not edit those files. The paper is not in the repository, so I
cannot check the reading. It is one transcription by one person, and is used here as such.

**What the reading says** (all from that file):

- LU16 applies **no recoil correction**. The word "recoil" does not occur in the paper. Its
  budget has one shift, 4(1) kHz for the second-order Doppler effect.
- Cells of ⁴He at 100, 150 and 200 mTorr. At each pressure the centre is extrapolated to
  zero light power. Then a straight line is drawn to zero pressure.
- Pressure shift 633(173) kHz/Torr. Pressure broadening 48.2(4.8) MHz/Torr. Width at zero
  power and pressure 18.5(8) MHz; the natural width is 11.2 MHz. Each spectrum is fitted
  with a single Lorentzian.
- Budget: statistical 26 kHz, comb 2, locking 2, second-order Doppler 1, Zeeman under 1.
  Total 28 kHz.

**What that settles for item 2 of the task** (`rv3_recoil.py` section 3d).

- *Are the extrapolations in the quoted uncertainty?* Only their statistical part. A
  straight line through three points at these pressures, with a slope known to
  173 kHz/Torr, has an intercept uncertainty of 26.9 kHz. LU16's statistical line is 26. So
  that line is the pressure extrapolation. The correction it carries is 63 to 127 kHz, 2.3
  to 4.5 times the total uncertainty. Nothing is budgeted for the straight-line model, for
  the power extrapolation, or for the line shape.
- *The line shape is not understood at the level needed.* 7.3 MHz of the width at zero
  power and pressure (65% above natural) has no stated cause. The recoil doublet is
  0.29 MHz wide and is not that cause. The centre is quoted to about 1/660 of the width.

**What my model gives for LU16's own procedure.** The model is that of section 2.4: three
components, rate equations, no free parameter fitted to the conflict. The collision loss
rate is taken from LU16's own broadening. The dip centres at the three pressures are then
121.4, 100.3 and 85.5 kHz above the true frequency, and the straight line ends at zero pressure
**156 kHz above it** (1.08 δ).

| assumption about collisions | printed frequency too high by |
|---|---|
| all broadening is loss, shared equally by the two levels | **156 kHz** |
| half that loss rate; twice that rate | 186 kHz; 116 kHz |
| all the loss in the lower level; all in the upper level | 120 kHz; 193 kHz |
| no loss at all (broadening is pure dephasing) | 210 kHz |
| four times the loss, all in the lower level (beyond what the broadening allows) | 52 kHz |

Within what the measured broadening allows, the displacement is 120 to 210 kHz. **The
conflict asks for 142(31) kHz.** The sign is robust: the lower level lives seven times
longer than the upper one, so the hole it carries dominates the dip. Collisions that empty
the lower level reduce the displacement. In the model 0.36 MHz/Torr of the dip's motion with
pressure is not a collisional shift. That is 0.57 of the size LU16 measured (the reading
gives no sign for the 633 kHz/Torr). Three pressures cannot show the model's curvature: the
middle point lies 3.1 kHz off the straight line through the outer two.

**The 3D data after that correction** (`rv3_recoil.py` section 4; estimates):

| LU16 lowered by | interval, th − exp | x asked by LU16 | common x of the three | χ² (2 dof) |
|---|---|---|---|---|
| 0 (as published) | +0.142(31) | −0.047(28) | +0.068(12) | 22.3 |
| 156 kHz (model, LU16's procedure) | −0.015(31) | +0.109(28) | **+0.094(12)** | 2.3 |
| 116 kHz (twice the loss rate) | +0.026(31) | +0.069(28) | +0.088(12) | 2.5 |
| 186 kHz (half the loss rate) | −0.044(31) | +0.138(28) | +0.099(12) | 4.3 |

Against the three theories, for the 156 kHz row, with Y20's own 0.023 included (left out):
published theory is off by 3.7σ (8.2σ); RV1's +0.100 by 0.2σ (0.5σ); the complete
potential's +0.118 by 0.9σ (1.8σ). For the other two rows published theory is off by 3.4σ
and 3.9σ.

**Updated judgment** (*judgment*; the numbers of section 5 are kept there as they stood):

| resolution | before the reading | now | why |
|---|---|---|---|
| R1. LU16 is too high by 0.1–0.2 MHz, HU18 is right | 65% | **about 85%** | A one-photon saturation line with no recoil correction is displaced unless the doublet is symmetric. Here the two lifetimes differ by a factor seven, and in the model collisions fast enough to even them out would broaden the line more than LU16 measured. The model's size matches the conflict with nothing tuned. |
| R2. HU18 is too low by 0.1 MHz, LU16 is right | 20% | about 5% | Needs the recoil displacement to be under about 40 kHz, which no row within the broadening bound gives, and a 6σ error in HU18, whose analysis I re-fitted. |
| R3. Both are off, or an anchor is | 15% | about 10% | A partial displacement (the 52 kHz row) would leave half the conflict. The anchor question of section 4 is untouched. |
| R4. The interval's theory is wrong | under 2% | under 1% | Section 3. |

Section 2.6 said the 65% would move above 90% on such a reading. I stop at 85% for two
reasons. The reading is one transcription that I cannot check. And the size of the
displacement comes from a rate-equation model without coherences, detection geometry or
separate collision rates for the two levels. That LU16 needs a correction of the order of
the recoil frequency I hold at about 95%. That the correction is between 0.10 and 0.20 MHz I
hold at about 85%.

**What it implies for the lead** (exploratory; conditional on the size of the correction).

- The 3D conflict was the reason RV2 could not read the 3D test. If LU16 is lowered by 0.12
  to 0.19 MHz, there is no conflict: the three measurements agree (χ² 2.3 to 4.3 for 2
  degrees of freedom) on **x = +0.09 to +0.10**.
- That is 3.4σ to 3.9σ from published theory, with Y20's own uncertainty included. The 3D
  levels would then show the same kind of discrepancy as n = 2, in levels where the
  short-range terms are small.
- RV1's +0.100 fits. The complete potential's +0.118(7) is 0.7σ to 1.1σ high (1.4σ to 2.3σ
  if Y20's uncertainty is left out). The data cannot tell the two apart.
- This does not rest on LU16. Without LU16 at all, HU18 and DO97 give x = +0.091(13)
  (section 2.6). What the reading changes is that LU16 no longer contradicts it.
- It is still not a confirmation. One model stands between the reading and the number, the
  anchor question (section 4) can move every x by up to 0.058, and HU18 carries most of the
  weight. The owner decides what it means.

**What comes next.** RV4 (added by the owner; not started by me, and not mine to start in
this run) derives the intermodulated-fluorescence signal properly and computes the
displacement with an uncertainty. Three things from this review may save it time:

1. The closed formula and the velocity-grid solution in `rv3_recoil.py` sections 3 and 3b
   agree to 0.2 kHz, so the rate-equation level is done; what is missing is everything
   beyond rate equations.
2. The answer depends on how the collision loss is shared between the two levels (120 to
   193 kHz). The measured broadening fixes only the sum. Cross sections for 2³P and 3³D
   atoms in helium would narrow it.
3. LU16 measured other 2³P_J–3³D_J' lines. In the model their displacements differ
   (section 2.4, last bullet but one), so the paper's own 2³P intervals test the model. The
   owner's reading does not list those lines.

The measurement that would settle it is unchanged: 2³S₁–3³D₁ by two-photon excitation in a
beam or trap, to 15 kHz. A new one-photon measurement of LU16's line would not do, unless it
resolves or models the doublet.
