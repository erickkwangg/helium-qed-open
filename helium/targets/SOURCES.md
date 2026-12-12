# Source inventory (task S2)

Every published number this project compares against or uses as input, and exactly where it is printed. Tables are numbered as in the papers. Equations are given by their LaTeX label in the arXiv source, because the label is unambiguous; S3 adds the printed equation number when it transcribes.

Versions: the arXiv versions listed were read on 2026-12-12. Two papers have errata (marked below), and their arXiv listings cite them. S3 must still confirm, value by value, that the arXiv numbers match the corrected journal versions.

## Reference list

| Key | Reference | arXiv | Used for |
|---|---|---|---|
| PYP21 | V. Patkóš, V. A. Yerokhin, K. Pachucki, *Complete α⁷m Lamb shift of helium triplet states*, Phys. Rev. A **103**, 042809 (2021), doi:10.1103/PhysRevA.103.042809 | 2103.01037v2 | (a), (b), T-001 |
| PYP20 | V. Patkóš, V. A. Yerokhin, K. Pachucki, *Nonradiative α⁷m QED effects in Lamb shift of helium triplet states*, Phys. Rev. A **101**, 062516 (2020); erratum Phys. Rev. A **103**, 029902 (2021), doi:10.1103/PhysRevA.101.062516 | 2004.12728v2 | (a) |
| PYP21r | V. Patkóš, V. A. Yerokhin, K. Pachucki, *Radiative α⁷m QED contribution to the helium Lamb shift*, Phys. Rev. A **103**, 012803 (2021), doi:10.1103/PhysRevA.103.012803 | 2012.00503v2 | (a) |
| YPP18 | V. A. Yerokhin, V. Patkóš, K. Pachucki, *Relativistic corrections to the Bethe logarithm for the 2³S and 2³P states of He*, Phys. Rev. A **98**, 032503 (2018); erratum Phys. Rev. A **103**, 029901 (2021), doi:10.1103/PhysRevA.98.032503 | 1808.00806v3 | (a) |
| YPP22b | V. A. Yerokhin, V. Patkóš, K. Pachucki, *Relativistic Bethe logarithm for triplet states of helium-like ions*, Eur. Phys. J. D **76**, 142 (2022), doi:10.1140/epjd/s10053-022-00474-8 | 2207.04722v1 | (a), (c) |
| PPY17 | K. Pachucki, V. Patkóš, V. A. Yerokhin, *Testing fundamental interactions on the helium atom*, Phys. Rev. A **95**, 062510 (2017), doi:10.1103/PhysRevA.95.062510 | 1704.06902v4 | (b) |
| P06 | K. Pachucki, *Helium energy levels including mα⁶ corrections*, Phys. Rev. A **74**, 062510 (2006), doi:10.1103/PhysRevA.74.062510 | physics/0610122v3 | (b) |
| PYP16 | V. Patkóš, V. A. Yerokhin, K. Pachucki, *Higher-order recoil corrections for triplet states of the helium atom*, Phys. Rev. A **94**, 052508 (2016), doi:10.1103/PhysRevA.94.052508 | 1610.04060v1 | (b) |
| K19 | V. I. Korobov, *Bethe logarithm for the helium atom*, Phys. Rev. A **100**, 012517 (2019), doi:10.1103/PhysRevA.100.012517 | 1905.08248v2 | (b) |
| YPP22a | V. A. Yerokhin, V. Patkóš, K. Pachucki, *QED calculations of energy levels of helium-like ions with 5 ≤ Z ≤ 30*, Phys. Rev. A **106**, 022815 (2022), doi:10.1103/PhysRevA.106.022815 | 2206.14161v1 | (c) |
| YPP23 | V. A. Yerokhin, V. Patkóš, K. Pachucki, *QED mα⁷ effects for triplet states of helium-like ions*, Phys. Rev. A **107**, 012810 (2023), doi:10.1103/PhysRevA.107.012810 | 2211.17062v1 | (c) |
| YP10 | V. A. Yerokhin, K. Pachucki, *Theoretical energies of low-lying states of light helium-like ions*, Phys. Rev. A **81**, 022507 (2010), doi:10.1103/PhysRevA.81.022507 | 1001.0406v2 | (c) |
| YS19 | V. A. Yerokhin, A. Surzhykov, *Theoretical energy levels of 1sns and 1snp states of helium-like ions*, J. Phys. Chem. Ref. Data **48**, 033104 (2019), doi:10.1063/1.5121413 | 1908.08940v1 | (c), secondary |
| D88 | G. W. F. Drake, Can. J. Phys. **66**, 586 (1988) | not on arXiv | (c) |
| C25 | G. Clausen, S. Gamlin, J. A. Agner, H. Schmutz, F. Merkt, *Metrology in a two-electron atom: The ionization energy of metastable triplet helium (2³S₁)*, Phys. Rev. A **111**, 012817 (2025), doi:10.1103/PhysRevA.111.012817 | 2501.02983v1 | T-001 |

Context only (no numbers used): the review by Delaunay, Karr and Soreq (arXiv:2602.20750); Cong et al. on a new-boson explanation (arXiv:2602.09743, doi:10.1103/djwc-193y); Rydberg-state theory by Drake and coworkers (arXiv:2501.06096, 2606.00814); QED recoil in the isotope shift (arXiv:2512.04623).

## T-001: the anomaly

- Experiment: C25, Table 4 (label `tab:2`), "This measurement": E_I(2³S₁)/h = 1 152 842 742.7082(55)stat(25)sys MHz. The same table lists the earlier value 1 152 842 742.640(32) MHz.
- Theory: PYP21, Table 6 (label `tab:5`), 2³S "Total": −1 152 842 742.231(52) MHz.
- Sign convention, confirmed: PYP21 tabulates level energies relative to the ionization threshold (negative), and C25 tabulates ionization energies (positive), so E_I = −E. Then E_I(experiment) − E_I(theory) = +0.477 MHz. The measured state lies 0.477 MHz deeper than theory predicts. The 52 kHz theory uncertainty is almost all the α⁸ estimate in the same table (0.158(52) MHz).

## (a) The mα⁷ correction, term by term (claim T-002)

Primary: **PYP21**.

- Table 5 (label `tab:ma7`), in units of α⁷m unless stated, for 2³S, 2³P (centroid) and He⁺(1S): E_L⁽⁷⁾, E_SE⁽⁷⁾, E_VP⁽⁷⁾, E_rad2⁽⁷⁾, E_rad3⁽⁷⁾, E_exch⁽⁷⁾, the total E⁽⁷⁾, E⁽⁷⁾ in MHz, and He − He⁺ in MHz (2³S: −6.168(1) MHz; 2³P: 2.280(1) MHz). The same table quotes the 2017 values (−5.2(1.3) and 2.9(0.7) MHz).
- Structure of the result: equation `eq:0` (E⁽⁷⁾ = E_L⁽⁷⁾ + E_exch⁽⁷⁾ + E_rad⁽⁷⁾); the unlabelled equation after it (E_exch/rad = ⟨H⁽⁷⁾⟩ + 2⟨H⁽⁴⁾ (E₀ − H₀)⁻¹′ H⁽⁵⁾⟩); equation `14` (E_rad = E_SE + E_VP + E_rad2 + E_rad3); equations `eq:QED2` and `eq:QED3` (E_rad2, E_rad3); the He⁺ self-energy formula near the end of Sec. IV (β = 27.259 909 48).
- Inputs printed in the same paper: Table 1 (`tab:1`, relativistic Bethe logarithm for 2³S and 2³P, α⁷m units); Tables 2 and 3 (`tab:sec:2S1`, `tab:sec:2P1`, second-order corrections); Table 4 (`oprsQ1`, expectation values of operators for 2³S and 2³P).
- The α⁸ estimate used in Table 6: equations `eq:ma8a`, `eq:ma8b`, `eq:ma8c`.

Derivations behind the terms:

- E_exch⁽⁷⁾, the nonradiative part: **PYP20** (with erratum). The final effective operator H_exch⁽⁷⁾ is in the section "Total result in coordinate space". Table 1 (`tab:Ei`) lists the 17 middle-energy diagrams. The paper has no numerical table for 2³S; its numbers appear as E_exch⁽⁷⁾ in PYP21 Table 5.
- E_rad⁽⁷⁾, the radiative part: **PYP21r**, Table 1 (`tab:Ei1`, contributions from δH₁, δH₂, δH₃).
- E_L⁽⁷⁾, the relativistic Bethe logarithm: **YPP18** (with erratum), Table 1 (`tab:1`, the terms D, A₁, D₁, E_L1, A₂, D₂, E_L2, G₃, F₃, A₃, D₃, … in atomic units). PYP21 Table 1 gives the values used in the final result, so use those for comparison and record both.
- How E_L⁽⁷⁾ depends on Z: **YPP22b**, Table 1 (`tab:S`, 2³S: β_L1, β_L2, β_L3, β_L by Z; the Z = 2 row is helium: β_L = −26.969 37(2)) and Table 2 (`tab:P`, 2³P).

## (b) Lower orders, mα⁴ to mα⁶ with the Bethe logarithm, for 2³S (claim T-003)

- **PYP21**, Table 6 (`tab:5`): contributions to the 2³S and 2³P ionization energies of ⁴He in MHz, by order (α², α⁴, α⁵, α⁶, α⁷, α⁸, nuclear size, nuclear polarizability) and by powers of m/M, with the constants used: R∞c = 3.289 841 960 250 8(64) × 10¹⁵ Hz, M/m = 7294.299 541 42(24), 1/α = 137.035 999 206(11), nuclear radius 1.678 24(83) fm.
- **PPY17**, Table 1 (`tab:energy`): the 2017 breakdown for 1¹S, 2¹S, 2³S, 2¹P and 2³P, with different constants (M/m = 7294.299 541 36(24), r = 1.6755(28) fm). Useful as a check on how the values changed.
- **K19**, Table 1 (`tb:results`): the nonrelativistic Bethe logarithm ln k₀ for infinite nuclear mass; 2³S: 4.364 036 820 476(1). Table 2 (`tab:mass`): its mass dependence.
- **P06**: the mα⁶ operators and their 2³S and 2³P expectation values. Its LaTeX source could not be downloaded (arXiv returned an empty file), so S3 must read the PDF and record the table numbers there. *Update (S3b, 2026-12-12):* arXiv now serves the v3 LaTeX source (`h6hel.tex`). Table I (`TBL1`): mα⁶ operator expectation values for 2¹P₁ and the 2³P centroid (no 2³S column; P06 points to earlier work for 2³S). Table II (`TBL2`): contributions to ℰ⁽⁶⁾ for 2¹S, 2¹P, 2³S, 2³P. Table III (`TBL3`): contributions to the n = 2 ionization energies in MHz.
- **PYP16**, Table 3 (`Es`): the α⁶m²/M recoil corrections for 2³S and 2³P. Tables 1 and 2 (`oprsQ`, `oprsQ2`): expectation values of the operators Q₁ to Q₅₀ and of the Breit Hamiltonian.

## (c) All-order and Zα-expansion data for the cross-check H-B

The question H-B tests: YPP23 found that the all-order calculation and the α-expansion disagree slightly at Z → 0, with the same sign for 2³S, 2³P₀ and 2³P₂, and suggested this may be linked to the helium anomaly.

**YPP23** (the α-expansion side):

- Table 2 (`tab:ma7`): E⁽⁷,ⁱ⁾/Z⁶ for i = 2, 1, 0 and Z = 2 to 12, for 2³S, 2³P, 2³P₀ and 2³P₂, plus the 1/Z-expansion coefficients c₀, c₁, c₂ for each column.
- The comparison quantity: equation `eq:ma7nlog` (G_nlog⁽⁷⁺⁾, the all-order remainder with known logarithms removed) and equation `eq:ma7nlogNRQED` (its Z → 0 limit should equal c₁⁽⁷,⁰⁾ minus its two-loop part).
- Unlabelled formulas in the same section: the two-loop part c₁⁽⁷,⁰⁾(2loop) = (B₅₀/π²)(1 + δ_l0/n³), with B₅₀ = −21.554 47, and c₁⁽⁸,¹⁾ = (427/192 − ln 2) δ₁, with δ₁(2³S) = −0.211 484 and δ₁(2³P) = −0.085 951 (taken from D88).
- Figure 1 shows the disagreement. Its data points are not tabulated, so H-B must recompute them from YPP22a; reading values off the figure is not acceptable.

**YPP22a** (the all-order side):

- Definitions: equation `eq3` (G_2elQED = G_sescr + G_vpscr + G_2ph, one-loop only), `eq4` (its Zα expansion: a₅₁, a₅₀, a₆₁, a₆₀ and the remainder G_2elQED⁽⁷⁺⁾), `eq4b` (the remainder's expansion: a₇₂, a₇₁, a₇₀, a₈₁), `eq6` (a₇₂ = −c₁/π), `eq7` (the δ-function 1/Z coefficients), `eq10` (E_add⁽⁷⁺⁾).
- All-order values: Table 1 (`tab:sescr`, screened self-energy, units α²(Zα)³), Table 2 (`tab:vpscr`, screened vacuum polarization, same units), Table 3 (`tab:twoph`, two-photon exchange, in eV). Columns are jj-coupled states; the ones H-B needs are (1s2s)₁ = 2³S₁, (1s2p₁/₂)₀ = 2³P₀ and (1s2p₃/₂)₂ = 2³P₂.
- Zα-expansion coefficients: Table 5 (`tab:coef:nonmix`), with a₅₁, a₅₀, a₆₁, a₆₀, a₇₂ and a₇₁ for each state. Check for S5: a₇₂(2³S) = 0.067 317 and a₇₁(2³S) = −0.4829 here match c₁⁽⁷,²⁾ and c₁⁽⁷,¹⁾ in YPP23 Table 2. Table 4 (`tab:coef:2ph:nonmix`) holds the two-photon-exchange coefficients.
- Table 6 (`tab:ho:nonmix`): the higher-order QED totals in units of mα²(Zα)⁵. **Caution:** its 1/Z¹ column mixes three things (the one-photon exchange E_1ph⁽⁷⁺⁾, the one-loop remainder G_2elQED⁽⁷⁺⁾, and a two-loop term in the hydrogenic approximation; see the paragraph after `eq10`). So G_2elQED⁽⁷⁺⁾ itself is printed nowhere. H-B must rebuild it from Tables 1 to 3 minus the expansion in Table 5, using `eq3` and `eq4`.

Supporting:

- **YP10**: the original NRQED fits that gave a₅₁, a₅₀, a₆₁ and a₆₀.
- **D88**, Table I: the 1/Z coefficients of the δ-function matrix elements. It is not on arXiv. Until someone checks it in a library, use the values quoted in YPP23 and YPP22a, and mark them as quoted.
- **YS19**: independent all-order energies for 1sns and 1snp states (Table 3, `tab:compare`, compares n = 1 and n = 2 ionization energies). A secondary cross-check only.

## Gaps for the next tasks

1. G_2elQED⁽⁷⁺⁾(Z) is not tabulated anywhere (see (c)). S5 transcribes the parts it is built from, and the reconstruction itself belongs to R2.
2. D88 is not on arXiv. For now, use the values quoted in YPP23 and YPP22a.
3. P06's table numbers must be read from the PDF in S3. (Resolved in S3b: the LaTeX source is now available; all 83 transcribed values were also found in the PDF text.)
4. PYP20 and YPP18 have errata. S3 checks each transcribed value against the corrected versions.
5. Constants: PYP21 used the constants listed in (b). Any new comparison should use CODATA 2022 and state which set it uses.
