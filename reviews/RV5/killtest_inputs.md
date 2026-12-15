# RV5 kill-test inputs: theory versus experiment for precisely measured helium quantities

Compiled 2026-12-15 by a helper agent for task RV5. Status: one transcription, no blind second
transcription. Exploratory, like the rest of RV5.

## Conventions

- Frequencies in MHz unless a column says kHz or cm⁻¹. "th - exp" is theory minus experiment. Its
  uncertainty is the quadrature sum of the two printed uncertainties, unless marked "printed".
- "L.n" is line n of the named .tex file inside the arXiv e-print (sha256 at the end).
- "OA" is the abstract in the OpenAlex record of the DOI (api.openalex.org/works/doi:...), fetched
  2026-12-15. The paper itself was not read.
- "computed here" is arithmetic on the printed numbers named in the same row (Python Decimal,
  run outside the repository; the formula is in the row). It is not a published value.
- "α⁷ complete?" refers to the mα⁷ term of the level energies that enter the theory value.
- No text in any source asked for an action.

Source keys (file read):

| Key | Source |
|---|---|
| C25 | arXiv:2501.02983v1, Clausen et al., Phys. Rev. A 111, 012817 (2025); He4_triplet_article_resubmission.tex |
| PYP21 | arXiv:2103.01037v2, Patkóš, Yerokhin, Pachucki, Phys. Rev. A 103, 042809 (2021); main.tex |
| PPY17 | arXiv:1704.06902v4, Pachucki, Patkóš, Yerokhin, Phys. Rev. A 95, 062510 (2017); helsum.tex |
| H24 | arXiv:2411.09958v1, Wen et al. (Hefei), Sci. Adv. 11, eadu9796 (2025); He202411.tex |
| CP12 | arXiv:1201.1362v2, Cancio Pastor et al., Phys. Rev. Lett. 108, 143001 (2012); final_proof.tex |
| RE18 | arXiv:1804.06693v1, Rengelink et al., Nat. Phys. 14, 1132 (2018); Manuscript_RJR_WV.tex |
| ST26 | arXiv:2601.19444v2, Steinebach, Koelemeij, Bethlem, Eikema (2026); main.tex |
| DB25 | arXiv:2510.17495v2, Drake and Bondy (2025); PRA25_10_21a.tex |
| D26 | arXiv:2606.00814v1, Drake and Bondy (2026); PRA26_05_29.tex |
| Y20 | arXiv:2006.05115v2, Yerokhin, Patkóš, Puchalski, Pachucki, Phys. Rev. A 102, 012807 (2020); main.tex |
| HU18 | arXiv:1710.08659v1, Huang et al., Phys. Rev. A 97, 032516 (2018); apssamp.tex |
| NO14 | arXiv:1404.1759v1, Notermans and Vassen, Phys. Rev. Lett. 112, 253002 (2014); HighPrecisionSpectroscopyInHelium_Combined.tex |
| PY10 | arXiv:1001.5116v2, Pachucki and Yerokhin, Phys. Rev. Lett. 104, 070403 (2010); main.tex |
| K18 | arXiv:1807.07923v1, Kato, Skinner, Hessels, Phys. Rev. Lett. 121, 143002 (2018); He2018SmallInterval.tex |
| HE24 | arXiv:2310.17040v1, Heydarizadmotlagh et al., Phys. Rev. Lett. 132, 163001 (2024); main.tex |
| PPY24 | arXiv:2411.05621v2, Pachucki, Patkóš, Yerokhin, Phys. Rev. A 110, 062806 (2024); main.tex |
| PPY25 | arXiv:2512.04623v1, Pachucki, Patkóš, Yerokhin (2025; Phys. Rev. A 113, 012824 according to ST26's bibliography); hel_iso_a5.tex |
| QI24 | arXiv:2409.09279v1, Qi et al. (published as Phys. Rev. Research 7, L022020 (2025)); main.tex |
| VDW23 | arXiv:2306.02333v1, van der Werf et al. (published as Science 388, 850 (2025)); 3He_spectro_paper_draft.tex |
| SCH23 | arXiv:2305.11679v2, Schuhmann et al. (published as Science 388, 854 (2025)); main.tex |
| YPP22 | arXiv:2211.17062v1, Yerokhin, Patkóš, Pachucki (2022); helike_ma7_4.tex |
| ZKS21 | arXiv:2103.14365v4; He_27-08-2021.tex |
| TH20 | arXiv:2002.04811v3, Thomas et al., Phys. Rev. Lett. 125, 013002 (2020); main.tex |

## 1. ⁴He 2³S₁ ionization energy

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| E_I(2³S₁), Rydberg-series extrapolation of 2³S₁–np ³P, n = 27–55 | 1 152 842 742.7082(55)stat(25)sys; combined 0.0060 | C25 abstract L.88; text L.268; tab:4 L.283; tab:2 L.297 | 1 152 842 742.231(52); yes (complete mα⁷ = -6.168(1); mα⁸ estimated, 0.158(52)) | PYP21 tab:5, row Total L.891 (α⁷, α⁸ rows L.887, L.888); also C25 L.298 | -0.4772(523) computed here. C25 L.291 prints 476(54) kHz | LaTeX lines |
| same, from E_I(2¹S₀) of Clausen 2021 plus ν(2³S₁–2¹S₀) of RE18 | 1 152 842 742.640(32) | C25 tab:2 L.298 and its footnote; OA of doi:10.1103/PhysRevLett.127.093001 | same | same | -0.409(61) computed here | LaTeX line (as quoted) and abstract |
| same, C25's lines plus calculated n³P energies (no extrapolation), n ≤ 35 | 1 152 842 742.728(6); table value 742.7247(78)stat(25)sys | DB25 abstract L.42; table L.475 | same | same | -0.497(52) computed here. DB25 abstract prints 0.468(55) | LaTeX lines |
| same, extended to n ≤ 102: triplet lines; singlet route; grand average | 742.727(11); 742.680(21); 1 152 842 742.705(16) | D26 L.838, L.839, L.840 | same | D26 L.843 | grand average: -0.474(52) printed (D26 L.844; abstract L.47); quadrature gives (54) | LaTeX lines |
| same, from ν(2³S₁–8³D₁) of Wu and Wang 2025 plus calculated E_I(8³D₁) | 1 152 842 742.652(54) | OA of doi:10.1103/PhysRevA.111.052809; D26 L.842 | same | same | -0.421(75) computed here | abstract only, and as quoted in D26 |

## 2. ⁴He 2³P ionization energy (centroid and 2³P₀)

How it is obtained: no direct measurement. It is E_I(2³S₁) minus a measured 2³S₁–2³P frequency.
The centroid frequency itself is built from a measured component and fine-structure intervals:
H24 measures 2³S₁–2³P₀ and adds the measured intervals of Zheng et al. 2017 (PRL 118, 063001)
(H24 L.203); the Florence value is (6E₀ + 3E₁ - 5E₀₂)/9 with E₀, E₁ from Cancio Pastor 2004 and
E₀₂ from Smiciklas 2010 (PPY17 tab:rms footnote, L.750); PYP21 quotes Zheng 2017 (PRL 119,
263002) "using theoretical results for the 2³P fine structure" (PYP21 L.932).

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| E_I(2³P centroid) = E_I(2³S₁)[C25] - ν_c[H24] | 876 106 247.0530(61) computed here | C25 L.268; H24 L.203 and table "centroid" L.307 (276 736 495 655.21(87) kHz) | 876 106 246.611(16); yes (mα⁷ = 2.280(1); mα⁸ estimated, -0.048(16)) | PYP21 tab:5 L.905 | -0.4420(171) computed here | LaTeX lines; difference computed here |
| same with ν_c of Cancio Pastor 2004 (with erratum) | 876 106 247.0587(64) computed here | C25 L.268; CP12 tabella2 L.242 (276 736 495 649.5(2.1) kHz) | same | same | -0.4477(172) computed here | LaTeX lines; difference computed here |
| same, as printed by Clausen et al. 2021 (2¹S₀ route, RE18, Zheng 2017 and Cancio Pastor 2004) | 876 106 247.025(39) | OA of doi:10.1103/PhysRevLett.127.093001 | same | same | -0.414(42) computed here | abstract only |
| E_I(2³P₀) = E_I(2³S₁)[C25] - ν(2³S₁–2³P₀)[H24] | 876 078 647.9958(61) computed here | C25 L.268; H24 abstract L.62, L.203, table "errbar" L.269 | 876 078 647.5538(160) computed here = centroid - 27 599.0572(8); yes | PYP21 L.905; PPY17 tab:fs1 L.639 (2³P₀ relative to centroid) | -0.4420(171) computed here | LaTeX lines; both sides computed here |
| E_I(2³P₁), E_I(2³P₂) | not measured separately at this level in the sources read | – | 876 108 264.5063(160), 876 110 555.6852(160) computed here = centroid + 2017.8953(8), + 4309.0742(8); yes | PYP21 L.905; PPY17 tab:fs1 L.649, L.659 | – | LaTeX lines; computed here |

- H24's own offset 2³P₀ minus centroid (difference of its two numbers): 27 599.05724. Theory: 27 599.0572(8) (PPY17 L.639).

## 3. ⁴He 2³S₁–2³P transition

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| centroid, Hefei 2024 | 276 736 495.65521(87) | H24 L.203; table "centroid" L.307; L.522. The appendix text L.333 prints 655.48(87) kHz | 276 736 495.620(54); yes | PYP21 tab:transition L.926; text L.706; H24 L.305 quotes "620, 54" | -0.0352(540) computed here | LaTeX lines |
| centroid, Cancio Pastor 2004 with 2006 erratum | 276 736 495.6495(21) | CP12 tabella2 L.242; H24 L.301; PPY17 L.730 | same | same | -0.0295(540) computed here | LaTeX lines (as quoted in three sources); the 2004 paper and its erratum not read |
| centroid, Zheng et al. 2017 as published (H24 says it is shifted by the post-selection effect) | 276 736 495.6000(14) | OA of doi:10.1103/PhysRevLett.119.263002; PYP21 L.926 and L.708. H24 L.302 prints the uncertainty as 1.6 kHz | same | same | +0.020(54) printed, PYP21 L.926 | abstract, and as quoted; no arXiv version found |
| centroid, Zheng et al. 2017 with H24's correction | 276 736 495.6545(21) | H24 table "centroid" L.303 | same | same | -0.0345(540) computed here | LaTeX line |
| 2³S₁–2³P₀, Hefei 2024 | 276 764 094.71245(86) | H24 abstract L.62; L.203; table "errbar" L.269. The appendix text L.291 prints 712.73(86) kHz | 276 764 094.6772(540) computed here = centroid theory + 27 599.0572(8); yes | PYP21 L.926; PPY17 L.639 | -0.0352(540) computed here | LaTeX lines; theory computed here |

- Between experiments (computed here): Cancio Pastor - H24 = -5.71(2.27) kHz; Zheng 2017 - H24 = -55.21(1.65) kHz.
- PYP21 L.701–702: the mα⁷ and mα⁸ terms shift the 2³S–2³P frequency by -8.447 MHz and 0.206(54) MHz.

## 4. ⁴He 2³S₁–2¹S₀ transition

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| ν(2³S₁–2¹S₀), Amsterdam 2026 | 192 510 702.148649(48) | ST26 abstract L.101 (48 Hz); table L.202; text L.213 | 192 510 703.4(0.8); no (mα⁷ of both levels estimated by rescaling hydrogenic values, 50% uncertainty: PPY17 L.342–345; 2¹S₀: -3.7(1.9), 2³S₁: -5.2(1.3)) | PPY17 tab:transition L.606; RE18 L.132 prints the same, "192 510 703 400 (800)" kHz | +1.25(80) computed here. PPY17 L.607 prints -1.3(0.8) (exp - th, against the 2011 measurement) | LaTeX lines |
| ν(2³S₁–2¹S₀), Rengelink 2018 | 192 510 702.14872(20) | RE18 table L.129; text L.147 | same | same | +1.25(80) computed here | LaTeX lines |
| same experiments, theory rebuilt from levels: E_I(2³S₁)[PYP21] - E_I(2¹S₀)[PPY17] | as above | as above | 192 510 704.23(1.90) computed here; complete for 2³S₁ only | PYP21 L.891; PPY17 L.526 | +2.08(1.90) computed here | computed here; not printed in any source; correlation between the two calculations ignored |

- ST26 - RE18 = -0.071(206) kHz (computed here).
- Difference of the two measured ionization energies, E_I(2³S₁)[C25] - E_I(2¹S₀)[Clausen 2021, 960 332 040.491(32)] = 192 510 702.2172(326), which is 0.0686(326) above ST26 (computed here). C25 L.291 prints the same thing as "67(33) kHz".
- No complete mα⁷ theory for a singlet state was found (arXiv API listing of helium papers by Pachucki and Yerokhin, newest entry 2512.04623, checked 2026-12-15). D26 (2026-06) still uses PPY17 for 2¹S₀ (L.810).

## 5. ⁴He 2¹S₀ ionization energy

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| E_I(2¹S₀), Clausen et al. 2021, as published | 960 332 040.491(32) | OA of doi:10.1103/PhysRevLett.127.093001; consistent with C25 L.298 (742.640(32) = this + RE18) | 960 332 038.0(1.9); no, estimate only (-3.7(1.9)) | PPY17 tab:energy L.526 (α⁷ row L.524) | -2.49(1.90) computed here | abstract only |
| same, as printed in 2026 | 960 332 040.501(32) | D26 table:results_singlet L.809, row "QDT Extrap.", table footnote to Clausen 2021; DB25 L.468 prints 1152 842 742.650(32)stat(20)sys = this + RE18 | same; D26 L.810 prints it as 960 332 038.0(2.0) | same | -2.50(1.90) computed here. D26 L.811 prints 2.5(2.0) | LaTeX lines, as quoted. Neither source says why it is 10 kHz above the 2021 abstract (see "Could not verify") |
| same, Clausen 2021 lines plus calculated n¹P₁ energies, n = 24–102 | 960 332 040.532(21) (n ≤ 35 only: 960 332 040.547(9), DB25 L.467) | D26 L.808; text L.861 | same | same | -2.53(1.90) computed here | LaTeX lines |
| E_I(2³S₁)[C25] - ν(2³S₁–2¹S₀)[ST26] | 960 332 040.5596(60) computed here | C25 L.268; ST26 L.213 | same | same | -2.56(1.90) computed here | LaTeX lines; computed here |
| ν(2¹S₀–3¹D₂)[HU18] + E_I(3¹D₂)[Y20 theory] | 960 332 040.464(23) computed here. HU18 abstract L.103 prints 960 332 040.866(24) with an older 3¹D₂ energy | HU18 L.103; Y20 tab:energylist L.509 | same | same | -2.46(1.90) computed here | LaTeX lines; computed here |

## 6. ⁴He 2¹P₁ (ionization energy, 2¹S₀–2¹P₁, and neighbours)

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| ν(2¹S₀–2¹P₁), Luo et al. 2013 with erratum | 145 622 892.886(183). The Letter's abstract has 145 622 892.822(183) | OA of the erratum doi:10.1103/PhysRevLett.111.179901 and of doi:10.1103/PhysRevLett.111.013002; PPY17 L.590 | 145 622 891.5(2.3); no, estimates | PPY17 tab:transition L.591 | -1.4(2.3); printed 1.4(2.3) as exp - th, L.592 | abstracts, and as quoted in PPY17 |
| E_I(2¹P₁) = E_I(2¹S₀)[Clausen 2021, .491(32)] - ν(2¹S₀–2¹P₁) | 814 709 147.605(186) computed here | rows above | 814 709 146.46(40); no, estimate only (0.81(40)) | PPY17 tab:energy L.548 (α⁷ row L.546) | -1.14(44) computed here | abstracts; computed here |
| E_I(2¹P₁) = E_I(2³S₁)[C25] - ν(2³S₁–2¹P₁)[NO14] | 814 709 148.31(50) computed here. NO14 prints 814 709 148.6(5), using E_I(2³S₁) = 1 152 842 742.97(6) (L.93) | C25 L.268; NO14 abstract L.32, L.91 | same | same | -1.85(64) computed here | LaTeX lines; computed here |
| E_I(2¹P₁) = ν(2¹P₁–3¹D₂) + E_I(3¹D₂)[Y20 theory] | 814 709 147.774(269) computed here. Luo et al.'s abstract prints 814 709 148.133(269) with an older 3¹D₂ energy; the erratum above prints 814 709 147.938(193) from other transitions | OA of doi:10.1103/PhysRevA.88.054501 (448 791 399.113(268)); Y20 L.509 | same | same | -1.31(48) computed here | abstract; computed here |
| ν(2³S₁–2¹P₁), Notermans and Vassen 2014 | 338 133 594.4(5) | NO14 L.32, L.91 | 338 133 594.9(1.4); no | PPY17 L.603 | +0.5(1.5) computed here. PPY17 L.604 prints -0.5(2.2) (exp - th) | LaTeX lines |
| ν(2¹P₁–3¹D₂), Luo et al. 2013 | 448 791 399.113(268) | OA of doi:10.1103/PhysRevA.88.054501; PPY17 L.593; Y20 L.572 | 448 791 397.8(0.4); no. PPY17 L.594 printed 448 791 397.4(0.4) with the 2006 3¹D₂ energy | Y20 tab:comp L.574 | -1.3(0.5); Y20 L.575 prints 1.3(0.5) as exp - th | abstract, and as quoted |

## 7. ⁴He lines to 3D levels (copied from reviews/RV2/REPORT.md section 1.1 and 1.2)

Copied from the repository's RV2 table with its citations. Each number was re-opened at the
source line named in the last column.

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| ν(2¹S₀–3¹D₂), Huang et al. 2018 (RV2 key HU18) | 594 414 291.803(13) | arXiv:1710.08659v1, abstract and uncertainty table | 594 414 289.3(1.9); no (2¹S₀ estimate; 3¹D₂ hydrogenic-scaled radiative estimate) | Y20 tab:comp L.553 | -2.5(1.9); Y20 L.554 prints 2.5(1.9) as exp - th | copied from RV2 1.1; re-opened: HU18 L.103, L.186; Y20 L.551–554 |
| ν(2³S₁–3³D₁), Dorrer et al. 1997 (RV2 key DO97) | 786 823 850.002(56) | doi:10.1103/PhysRevLett.78.3658, as quoted in PYP21 tab:transition, Y20 tab:comp, ZKS21 table | 786 823 849.540(52); complete for 2³S₁; 3³D₁ from Y20, E_I = 366 018 892.691(23), estimate only | PYP21 tab:transition L.924 and footnote a L.931 | -0.462(76) printed, PYP21 L.924 | copied from RV2 1.1; re-opened: PYP21 L.924; ZKS21 L.258; OA abstract of the original |
| ν(2³P₀–3³D₁), Luo et al. 2016 (RV2 key LU16) | 510 059 755.352(28) | abstract of doi:10.1103/PhysRevA.94.062507; same in PYP21 tab:transition and Y20 tab:comp | 510 059 754.863(16); complete for 2³P (fine structure from theory, footnote b); 3³D₁ estimate only | PYP21 tab:transition L.925 and footnotes L.931–932 | -0.489(32) printed, PYP21 L.925 | copied from RV2 1.1 (abstract only; paper not read); re-opened: OA abstract; PYP21 L.925 |
| 3¹D₂–3³D₁ interval | 101 143.943(31) (combination of HU18, RE18, Zheng 2017, LU16 per the caption) | Y20 tab:comp L.616 and caption | 101 144.029(23); no | Y20 tab:comp L.618 | +0.086(37) printed, Y20 L.619 | copied from RV2 1.1; re-opened: Y20 L.616–619 |
| E_I(3³D₁), RV2 route A: E_I(2³S₁)[C25] - DO97 | 366 018 892.7062(563) | RV2 REPORT 1.2 | 366 018 892.691(23); no (hydrogenic-scaled radiative mα⁷ estimate, 100% uncertainty: RV2 1.4) | Y20 tab:energylist L.509 | -0.0152(608) | copied from RV2 1.2; recomputed here, same |
| E_I(3³D₁), RV2 route B: E_I(2³S₁)[C25] - ν(2³S₁–2³P₀)[H24] - LU16 | 366 018 892.6438(286) | RV2 REPORT 1.2 | same | same | +0.0473(367) | copied from RV2 1.2; recomputed here: +0.0472(367) |

- Repository-internal, not from the literature: CLAIMS.md P-069 (task RV4, exploratory) estimates that LU16 is too high by 177 ± 29 kHz from photon recoil; corrected value there 510 059 755.175(40).
- ZKS21 L.221, L.237: quantum-interference shift of the DO97 line, δ_NR = 0.0124(4) MHz at the natural width, 0.027 MHz at 0.151 Torr (not applied in DO97).

## 8. ⁴He 2³S₁–3³P₀

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| ν(2³S₁–3³P₀), Pavone et al. 1994 | 770 732 839.058(190) | OA of doi:10.1103/PhysRevLett.73.42 | 770 732 838.9(1.0) computed here = E_I(2³S₁)[PYP21] - (E_I(3³P centroid) - shift of 3³P₀); complete for 2³S₁ only. 3³P from DB25: centroid 382 117 481.1(7), 3³P₀ shift 7577.8(7); its uncertainty is "the entire amount of the residual QED contribution of order α⁴ Ry" (DB25 L.328), so mα⁷ is not included | PYP21 L.891; DB25 table "alln" L.340, table "fine" L.386 | -0.1(1.0) computed here | abstract only for the experiment; theory combined here, not printed in any source |
| E_I(3³P₀) = E_I(2³S₁)[C25] - ν(2³S₁–3³P₀) | 382 109 903.650(190) computed here | C25 L.268; row above | 382 109 903.3(1.0) computed here (DB25 values above, uncertainties in quadrature; linear sum 1.4); no | DB25 L.340, L.386 | -0.4(1.0) computed here | computed here |

- C25 tab:app L.322 lists the 2³S₁–3³P centroid as 770 725 260.0(2.6) (from the 2004/2006 compilations it cites).

## 9. ⁴He 2³P fine-structure intervals (kHz)

Theory: Pachucki and Yerokhin 2010, complete through mα⁷ ("all quantum electrodynamical effects up
to order α⁵ Ry", PY10 abstract L.95–97); uncertainty 1.7 kHz. Values as reprinted with a newer α
in PPY17 tab:fs L.674 (PPY17 L.398–399 says why they differ slightly from PY10). PY10 tab:compar
prints ν₀₁ = 29 616.952 3(17) MHz (L.504) and ν₁₂ = 2291.178 9(17) MHz (L.513).

| quantity | experiment (value, unc), kHz | exp source | theory (value, unc; α⁷ complete?), kHz | theory source | th - exp (unc), kHz | how verified |
|---|---|---|---|---|---|---|
| 2³P₀–2³P₁, Heydarizadmotlagh et al. 2024 | 29 616 955.018(60) | HE24 abstract L.78; L.1419 | 29 616 952.5(1.7); yes | PPY17 tab:fs L.674 | -2.52(1.70) computed here. Against PY10's 952.3: -2.72(1.70); HE24 L.1470 says "1.6 times the estimated theoretical uncertainty" | LaTeX lines |
| 2³P₀–2³P₁, Zheng et al. 2017 (difference of its two intervals) | 29 616 953.42(23) computed here | OA of doi:10.1103/PhysRevLett.118.063001; the same number is in a comment line of HE24, L.1487 | same | same | -0.92(1.72) computed here | abstract; computed here |
| 2³P₁–2³P₂, Kato, Skinner, Hessels 2018 | 2 291 176.590(25) | K18 abstract L.62; L.1203 | 2 291 178.9(1.7); yes | PPY17 tab:fs L.674; PY10 L.513 | +2.31(1.70) computed here | LaTeX lines |
| 2³P₁–2³P₂, Zheng et al. 2017 | 2 291 177.56(19) | OA of doi:10.1103/PhysRevLett.118.063001; PPY17 L.676 | same | same | +1.34(1.71) computed here | abstract, and as quoted |
| 2³P₀–2³P₂, Kato 2018 plus Heydarizadmotlagh 2024 | 31 908 131.608(65) | HE24 L.1441 | 31 908 131.4(1.7); yes | PPY17 tab:fs L.674 | -0.21(1.70) computed here | LaTeX lines |
| 2³P₀–2³P₂, Zheng et al. 2017 | 31 908 130.98(13) | OA of doi:10.1103/PhysRevLett.118.063001; PPY17 L.676 | same | same | +0.42(1.70) computed here | abstract, and as quoted |

- Between experiments (computed here), Zheng 2017 minus the Hessels group: 2³P₀–2³P₂ -0.628(145), 2³P₁–2³P₂ +0.970(192), 2³P₀–2³P₁ -1.598(238) kHz. HE24 L.1484 prints the last as 6.7 times Zheng's uncertainty.

## 10. ³He–⁴He isotope shifts, expressed as δr² = r²(³He) - r²(⁴He)

In this table the "theory" columns give the isotope-shift theory used and the resulting δr², and
the sixth column gives δr² minus the muonic value 1.0636(31) fm², and that difference times |C|
in kHz where C is printed (computed here). C(2¹S–2³S) = -214.353 kHz/fm² (PPY25 L.601);
C(2³P–2³S) = -1212.2(1) kHz/fm² (PPY17 L.733; H24 L.323).

| quantity | experiment (value, unc) | exp source | theory used; δr² (fm²) | theory source | δr² - muonic (unc); × \|C\| | how verified |
|---|---|---|---|---|---|---|
| muonic ³He⁺, ⁴He⁺ Lamb shifts (reference) | δr² = 1.0636(6)exp(30)theo fm² | SCH23 L.158, L.548; quoted in PPY25 L.604 | – | – | – | LaTeX lines |
| 2³S–2¹S: ³He van der Werf et al.; ⁴He RE18 | ³He 192 504 914 418.96(17) kHz; ⁴He 192 510 702 148.72(20) kHz | VDW23 table L.111, L.118; RE18 L.129; both in PPY25 tab:five L.594–595 | PPY25: point-nucleus QED 8 034 146.901(105) kHz, hyperfine mixing -79.056 kHz, nuclear structure 0.157(20) kHz; δr² = 1.0679(12)exp(5)the | PPY25 tab:five L.597–603; text L.553 (1.0679(13)) | +0.0043(34) fm²; 0.92(72) kHz | LaTeX lines; last column computed here |
| 2³S–2¹S: ³He van der Werf et al.; ⁴He ST26 | ⁴He 192 510 702 148.649(48) kHz | ST26 L.202, L.213 | theory of PPY24 and PPY25; δr² = 1.0676(10) | ST26 abstract L.101; L.233 | +0.0040(33) fm²; 0.86(70) kHz. ST26 L.244 prints "within 1.2σ" | LaTeX lines; last column computed here |
| 2³S–2¹S, same data as the second row, earlier theory | as the second row | as the second row | 1.0757(15) (theory PPY17) → 1.0693(15) (hyperfine mixing with n > 2, QI24) → 1.0678(7) (PPY24; uncertainty corrected to 0.0014 by PPY25) | VDW23 L.129; QI24 abstract L.78; PPY24 tab:tot L.919; PPY25 L.556–558 | +0.0121(34); +0.0057(34); +0.0042(34) fm² | LaTeX lines |
| 2³S–2³P centroid: ³He Cancio Pastor 2012; ⁴He H24 | ³He 276 702 827 204.8(2.4) kHz; ⁴He 276 736 495 655.21(87) kHz | CP12 abstract L.44, L.236; H24 table "is_cal" L.319–321 | PPY17: point-nucleus -δE_iso = 33 667 149.3(0.9) kHz; δr² = 1.0733(21). QI24 L.369: the hyperfine-mixing change for this transition is 0.0004 fm², not applied | H24 abstract L.62, table L.320–324; PPY17 L.731–733 | +0.0097(37) fm²; 11.8(4.5) kHz | LaTeX lines; last column computed here |
| 2³S–2³P centroid: ³He and ⁴He both Cancio Pastor | ⁴He 276 736 495 649.5(2.1) kHz | CP12 L.242; PPY17 L.729–730 | PPY17; δr² = 1.069(3). CP12 itself printed 1.074(3) (L.369) | PPY17 tab:rms L.734 | +0.0054(43) fm²; 6.5(5.2) kHz | LaTeX lines |
| 2³S–2³P: Shiner et al. 1995 | 810 599.0(3.0) kHz (³He 2³P₀ F=1/2 – 2³S₁ F=3/2 minus ⁴He 2³P₂–2³S₁) | as quoted in PPY17 tab:rms L.739 | PPY17; δr² = 1.061(3) | PPY17 L.746 | -0.0026(43) fm²; -3.2(5.2) kHz | LaTeX lines (as quoted) |
| 2³S–2³P: ⁴He Zheng 2017, ³He Cancio Pastor 2012 | – | – | δr² = 1.028(2) | as quoted in QI24 L.97 | -0.0356(37) fm² | as quoted; the ⁴He input is the value H24 corrects |
| ionization energy of 2³S₁: ³He Clausen and Merkt 2025, ⁴He C25 | ³He 1 152 788 844.6154(77)stat(25)sys MHz; isotope shift 53 898.093(9) MHz | OA of doi:10.1103/PhysRevLett.134.223001 | not stated in the abstract; δr² = 1.060(10) | same abstract | -0.0036(105) fm² | abstract only |
| 2¹S₀–3¹D₂: Huang et al. 2020 | ³He 594 384 761.556(12) MHz; isotope shift 29.530246(18) GHz | OA of doi:10.1103/PhysRevA.101.062507 | not stated in the abstract; δr² = 1.059(25) | same abstract | -0.005(25) fm² | abstract only |
| 2³S–2¹S: ⁴He RE18, ³He van Rooij 2011 | – | – | δr² = 1.041(7) | RE18 L.159 | -0.0226(77) fm² | LaTeX line; the ³He input was replaced by VDW23 (5σ shift, VDW23 L.118) |

## 11. Helium-like ions, 2³S₁–2³P_J (cm⁻¹ as printed; MHz with 1 cm⁻¹ = 29 979.2458 MHz)

Copied from YPP22 tab:transen (helike_ma7_4.tex L.728–754). Theory: mα⁷ calculated, mα⁸ and
higher estimated from hydrogenic theory (YPP22 L.662 and section "sec:ho", L.427). So "α⁷
complete?" is yes for every row.

| quantity | experiment (value, unc), cm⁻¹ | exp source | theory (value, unc), cm⁻¹ | theory source | th - exp (unc): printed, cm⁻¹; in MHz | how verified |
|---|---|---|---|---|---|---|
| ⁷Li⁺ 2³S₁–2³P₀ | 18 231.301972(14) [0.42 MHz] | Riis et al. 1994, doi:10.1103/PhysRevA.49.207, as quoted in YPP22 L.728 | 18 231.30193(10) [3.0 MHz] | YPP22 L.728 | -0.00004(10); -1.2(3.0) MHz (from the unrounded values: -1.26(3.03)) | LaTeX line; original not read |
| ⁷Li⁺ 2³S₁–2³P₂ | 18 228.198963(15) [0.45 MHz] | same, YPP22 L.748 | 18 228.19893(10) [3.0 MHz] | YPP22 L.748 | -0.00003(10); -0.9(3.0) MHz (unrounded: -0.99(3.03)) | LaTeX line; original not read |
| ⁹Be²⁺ 2³S₁–2³P₀ | 26 864.6120(4) [12 MHz] | Scholl et al. 1993, doi:10.1103/PhysRevLett.71.2188, as quoted in YPP22 L.731 | 26 864.61052(54) [16 MHz] | YPP22 L.731 | -0.0015(7); -45(21) MHz (unrounded: -44.4(20.1)) | LaTeX line; OA abstract of the original prints 28 864.6120(4), see "Could not verify" |
| ⁹Be²⁺ 2³S₁–2³P₂ | 26 867.9484(3) [9 MHz] | same, YPP22 L.751; OA abstract agrees | 26 867.94512(54) [16 MHz] | YPP22 L.751 | -0.0033(6); -99(18) MHz (unrounded: -98.3(18.5)) | LaTeX line and abstract |
| ¹¹B³⁺ 2³S₁–2³P₀ | 35 393.627(13) [390 MHz] | Dinneen et al. 1991, doi:10.1103/PhysRevLett.66.2859, as quoted in YPP22 L.734 | 35 393.6244(20) [60 MHz] | YPP22 L.734 | -0.003(13); -90(390) MHz (unrounded: -78(394)) | LaTeX line; original not read |
| ¹¹B³⁺ 2³S₁–2³P₂ | 35 430.084(9) [270 MHz] | same, YPP22 L.754 | 35 430.0880(20) [60 MHz] | YPP22 L.754 | +0.004(9); +120(270) MHz (unrounded: +120(276)) | LaTeX line; original not read |

- Earlier theory in the same table: 2010 values (L.729, L.732, L.736, L.749, L.752, L.756) and the 2022 all-order values for B³⁺ (L.735, L.755).
- YPP22 L.667–670: the Be²⁺ measurement also disagrees with the fine-structure theory; an independent check is called for.
- Guan et al. 2020 (doi:10.1103/PhysRevA.102.030801, ⁷Li⁺): the abstract gives a total uncertainty below 100 kHz for the 2³S₁–2³P_J lines but no absolute frequency (OA abstract only).

## 12. Other ⁴He measurements better than 0.5 MHz involving an n = 2 or n = 3 triplet level

| quantity | experiment (value, unc) | exp source | theory (value, unc; α⁷ complete?) | theory source | th - exp (unc) | how verified |
|---|---|---|---|---|---|---|
| ν(2³S₁–8³D₁), two-photon, Wu and Wang 2025 | 1 101 410 219.422(54) | OA of doi:10.1103/PhysRevA.111.052809 | 1 101 410 219.0006(520) computed here = E_I(2³S₁)[PYP21] - E_I(8³D₁)[Y20, 51 432 523.2304(20)]; complete for 2³S₁; 8³D₁ estimate only | PYP21 L.891; Y20 tab:energylist L.514 | -0.421(75) computed here | abstract only for the experiment; theory combined here |
| E_I(8³D₁) = E_I(2³S₁)[C25] - ν(2³S₁–8³D₁) | 51 432 523.2862(543) computed here | C25 L.268; row above | 51 432 523.2304(20); no | Y20 L.514 | -0.0558(544) computed here | computed here |
| ν(2³S₁–3³S₁), Thomas et al. 2020 | 700 939 271(5): not at the 0.5 MHz level | TH20 L.398 | no complete-α⁷ value for 3³S₁ found; TH20 compares with 700 939 269(8) (2006) | TH20 L.398 | – | LaTeX line |
| 2³P–3³S | none found | – | – | – | – | – |
| 2³P₂–5³D₂ and similar (Ross et al. 2020) | 744 396 218(7): not at the 0.5 MHz level | as quoted in Y20 tab:comp L.609 | 744 396 227.7(0.7) | Y20 L.610 | – | LaTeX line (as quoted) |

- Otherwise none found. The 2³S₁–np ³P Rydberg lines (n = 27–55) are the inputs of C25 (table 1); the ³He 2³S₁ ionization energy is in table 10.

## Could not verify

1. Zheng et al. 2017 (Phys. Rev. Lett. 119, 263002 and 118, 063001): no arXiv version found (arXiv API searches by author and title). Values are from the OpenAlex abstracts and from quotations in PYP21, PPY17 and H24. The centroid's uncertainty is 1.4 kHz in the abstract and PYP21, 1.6 kHz in H24 L.302.
2. Clausen et al. 2021 (Phys. Rev. Lett. 127, 093001): paper not read; 960 332 040.491(32) is from the OpenAlex abstract. The value 960 332 040.501(32) is printed in D26 (L.809) and implied by DB25 (L.468), both attributing it to Clausen 2021. Neither says it is a correction. D26's table has a footnote "Includes a Stark shift correction" (citing Clausen's ETH dissertation No. 31047 and a private communication), attached to the transition frequencies for n ≥ 45, not to this row. No erratum was found: the Crossref record of the DOI lists no update (checked 2026-12-15), and two web searches found none. So the 10 kHz change is seen in print but not confirmed as a published correction.
3. Abstract only, paper not read: Luo et al. 2013 (both papers and the erratum), Luo et al. 2016, Dorrer et al. 1997, Pavone et al. 1994, Wu and Wang 2025, Clausen and Merkt 2025, Huang et al. 2020, Guan et al. 2020, Riis et al. 1994, Scholl et al. 1993, Dinneen et al. 1991. The erratum abstract of Luo 2013 is cut off in the record after "814 709 147.938(193) MHz (new determination 1) is obtained by the experimental transition frequencies of".
4. Scholl et al. 1993: the OpenAlex abstract prints σ(2³S₁–2³P₀) = 28 864.6120(4) cm⁻¹; YPP22 prints 26 864.6120(4). The other two lines in the abstract (26 853.0534(3), 26 867.9484(3)) fit 26 864. Original not read.
5. Published versions not read where an arXiv version was used: van der Werf et al. (the Science abstract prints 1.0757(12)exp(9)theo), Schuhmann et al., Qi et al. (the arXiv v1 title differs from the journal title), PPY25, Wen et al. (H24).
6. H24 prints each of its two results twice with a 0.27–0.28 kHz difference (712.45 and 712.73; 655.21 and 655.48 kHz). The abstract and table values are used here, as in RV2 and RV3.
7. Theory for 2³S₁–3³P₀ (table 8) and for 2³S₁–8³D₁ (table 12), the rebuilt 2³S₁–2¹S₀ theory (table 4) and the 2³P₀ level theory (tables 2, 3) are combinations made here, not printed in any source. In table 8 the two DB25 uncertainties (both "the entire residual QED term") were added in quadrature; a linear sum gives 1.4 MHz. Morton, Wu and Drake 2006 (Can. J. Phys. 84, 83) was not available.
8. DB25's abstract prints a discrepancy of 0.468(55) MHz, while its 742.728 minus PYP21's 742.231 is 0.497. Not resolved.
9. PPY17 L.604 prints the 2³S₁–2¹P₁ difference as -0.5(2.2); the quadrature of the two printed uncertainties is 1.5.
10. Li⁺: no absolute 2³S₁–2³P_J frequency newer than Riis et al. 1994 was found (three arXiv API searches; Guan et al. 2020 from its abstract only).
11. Whether the Science Advances version of H24 and the journal versions of DB25, D26 and ST26 print the same numbers as the arXiv versions was not checked.

## SHA-256 of the e-prints

Downloaded for this file on 2026-12-15 from https://arxiv.org/e-print/<id>:

```
3aeb349a2c515d10d4b42c3433e9116fe6fdde52f33e15e188abba59c8bd7d90  arXiv:2501.02983v1
6097c6568435760bb2042e29709ec73e914f31d1a1eae77301eca3402e25394e  arXiv:2411.09958v1
391a4688070148fa35683767f12d1b38e6fed9464d380bed62d1210b3bb64d08  arXiv:1201.1362v2
db26b9c60019a41394f439b3d4bc3abb404b5218f4bb5086835e1993e4e3dd26  arXiv:1804.06693v1
3f2396be824de707891dac184db0f1cfc88d2ecb92160896917165fadd9a0549  arXiv:2601.19444v2
7b4e4ed531ecb9f79e7521c4b62da1e7ae7fa8d2c552de2962ba422ee9ebf2ea  arXiv:2510.17495v2
b289d1afb0bd662f7c0379ab25386cd358de02338b69f707ef187acafc45c155  arXiv:2606.00814v1
0c74dd2f1a0c0fe54942a3ebed8fbb0f1aaf8e84218f607ab2154b204ee3800a  arXiv:1704.06902v4 (fetched without a version and as v4: same file)
5e3d5c4dee31390c87588990f9170672323b0f944a69480ab609591b183fc975  arXiv:1710.08659v1
fc1c72c9bf267c63f8851d32dec440a93af6fa92b594cf5fca7779195e656941  arXiv:2006.05115v2
b5f2abc877cf011d8d811c2f7987325fa8188a202606481be79aab3341ced79e  arXiv:2103.14365v4
7077e6d7159c0f2f0a38dabba7571d64982cf3d7424258b47ea9d5d5400ebe49  arXiv:2512.04623v1
1256f411bc7fb561c7a0613e4c9551ccb66cf3f2b40ecbf25f06a527002ecc74  arXiv:2411.05621v2
11afcf358b4e998e779fb0063e649ae938dbd667bab7f793de74b745f5e88eea  arXiv:2306.02333v1
6753c5a1f916cbc442ca9597130b661031a3a7857259fda9541a5400790d5e9b  arXiv:2305.11679v2
16ebdadd6c19694609a4054058c37dface35c0df452eda236bb4006f70c0a673  arXiv:1807.07923v1
67ed7f4e8adcaf22c439385f57d333fca9f78178b94b231862583a9db182654e  arXiv:2310.17040v1
3791ebb7d36cf595c5af82dc019b717eba99266c073d655a57f237a8cedb96ea  arXiv:2409.09279v1 (fetched without a version; v1 is the only version listed)
a97f9a7dac77abd3bd4e607c4a40da5a87697f8f9cfa7f91deb48255b101d60c  arXiv:1404.1759v1 (fetched without a version; v1 is the only version listed)
e1485bd990a9aa8c2a7c44c9f222f3b428e3d83e2b0fc1545b3e015e1af238fc  arXiv:2002.04811v3 (fetched without a version; v3 is the latest listed)
```

Already unpacked under /tmp/rv5src and read there (not downloaded by this helper):

```
baae273ad400cb3ac6df6618194c67a4155e19980597f49e2ce2c573ca81488d  arXiv:2103.01037v2
7c735565177b09aeb4f68d118664a9da5642c0126f941dafdcd3cad4be2f2df8  arXiv:2211.17062v1
4d453203669aa95172620b59482c3937dec45f432f9749fe5789dd156a8971a4  arXiv:1001.5116v2
```

The hashes of 2501.02983v1, 2411.09958v1, 1201.1362v2, 1804.06693v1, 2601.19444v2, 2510.17495v2,
2606.00814v1, 1710.08659v1, 2006.05115v2, 2103.14365v4 and 2103.01037v2 equal those in
reviews/RV2/sources.sha256 and reviews/RV3/sources.sha256.
