# H0 — What is new since the sources were collected

Task H0 in [../TASKS.md](../TASKS.md) (`waived`, `planning`; exploratory under DEVIATIONS.md D-003). Written 2026-12-13 by the lead agent (claude-opus-5-5, GitHub Actions run). A literature search only: no QED term is computed and no number is compared with ours. Numbers quoted below are single readings of abstracts or LaTeX sources, not transcription-checked; none was entered in `../targets/reference_values.yaml`. Statements marked **Judgment** are opinions with their reasons. Hypothesis and fact labels (T1–T6, M1, O1–O3, E1–E4, C1–C5, N1–N3, F1–F10) are those of [A1_anatomy.md](A1_anatomy.md).

## Answer

**No published work found resolves the discrepancy.** As of 2026-12-13:

1. **No erratum or new version** of YPP18, PYP20, PYP21r, PYP21, YPP22a, YPP22b, YPP23, PPY17 or C25. The Crossref title search finds only the two errata known since S2 (Phys. Rev. A 103, 029901 and 029902, both 2021), which served as positive controls; the latest arXiv versions are the ones the project read (S2).
2. **No new or corrected α⁷ or α⁸ calculation** for the helium n = 2 triplet states, by the original group or anyone else, and **no singlet α⁷ result**. The original group's work since 2024 that touches helium is on the isotope shift (section 3, D11, D12) and on hydrogenic and He-like-ion QED inputs (D1–D3, D5).
3. **Every new determination confirms the gap.** A second Rydberg-theory code (Chi et al. 2026, C4 below), Drake et al.'s n ≤ 35 and n ≤ 102 analyses, and a new 2³S₁–8³D₁ measurement (Wu & Wang 2025, B2) all give a 2³S₁ ionization energy 0.42–0.50 MHz above the PYP21 theory.
4. **One input has changed.** The 2³S₁–2³P₀ frequency was remeasured with a −55 kHz "post-selection" bias removed (Wen et al. 2025, B3). The 2³S–2³P interval still agrees with theory (F3: theory − experiment +20(54) kHz for the 2³P centroid with the 2017 measurement, PYP21 Table 7; −35(54) kHz for 2³S₁–2³P₀ with the 2025 one, CFA26 Table 1). But the 2³P offset obtained through the 2³S₁ ionization energy falls by about 55 kHz: from 0.497(17) MHz (A1's F2, centroid, 2017 measurement) to about 0.44 MHz (2³P₀, 2025 measurement). A1 (F2, the 2³P₀ gap-sized target ΔG ≈ −0.112) and A3's D*(2³P) = −0.1141(39) used the earlier value. With 0.442 MHz, D*(2³P₀) would be about −0.101 (arithmetic). In A3, D* does more than set the gap-sized test: a fit variant is admissible only if its U_min ≤ |D*|/2, and that threshold would fall from 0.057 to 0.051, below the primary fit's design U_min for 2³P₀ (0.0531, A3 section 8). So the admissible set, and with it R2's model uncertainty, could change. R2's result stands as preregistered; whether its outcome would change is for H1 (or a deviation) to work out, not for this search (section 4).
5. **New physics has narrowed.** CFA26 (now Phys. Rev. D 114, 095010) leaves only a light scalar boson (below about 800 eV), and newer papers propose tests (positronium, PC26; g factors of highly charged ions, F3). CFA26 also notes that the agreement of the 2³S–2³P interval may be "a coincidental cancellation" and calls for revisiting the α⁷ terms, the reading A1 already takes.

For A1's hypothesis table, nothing changes a verdict. Several items add evidence for verdicts already given (E1, C4, C5, N1–N3 stay disfavoured; F1 gets three more independent lines). One item (B3) changes a number behind F2 without changing its conclusion.

## 1. How the search was done

### Scripted search (reproducible)

[h0_search.py](h0_search.py), run 2026-12-13 18:20 UTC (`python -I helium/approaches/h0_search.py <new scratch dir> helium/approaches/h0_search_output.json`). The raw responses stayed in a scratch directory outside the repository; [h0_search_output.json](h0_search_output.json) keeps, for every request, the query, HTTP status and each hit's identifier, date and title. Every recorded request returned HTTP 200, except INSPIRE's lookup of YPP22a (404: the paper is not in INSPIRE). Window: **2024-01-01 to 2026-12-13**.

| Service | What was asked | Hits |
|---|---|---|
| arXiv API | 33 queries on titles and abstracts (list in the JSON): helium with "ionization energy", QED, "Lamb shift", "Bethe logarithm", "fine structure", triplet spectroscopy, metastable frequency, Rydberg energy, "isotope shift", discrepancy/anomaly/tension/disagreement, boson/"new physics"/"fifth force"/"new interaction", "charge radius", relativistic correlated, singlet QED, "higher-order" corrections; "helium-like" with QED; "two-electron" with QED; positronium with helium; authors Pachucki, Yerokhin, Patkos, Korobov, Puchalski, and (with helium) Drake, Merkt, Yan, Zhong, Hu, Eikema, Hessels, Shi, Jentschura, Shabaev | 524 hits, 431 distinct papers |
| arXiv API | latest version of each source paper | all unchanged: YPP18 v3, PYP20 v2, PYP21r v2, PYP21 v2, YPP22a v1, YPP22b v1, YPP23 v1, PPY17 v4, C25 v1 |
| Crossref | for each of the 9 source DOIs: notices registered as updating it, its "updated-by" field, and a title search "Erratum &lt;title&gt;" | no registered notices (APS registers none for errata, so these two checks are blind); the title search found both known errata (controls passed) and no other notice for these papers |
| Crossref | 6 keyword queries from 2024-01-01 ("helium ionization energy metastable triplet QED" and others, in the JSON) | 240 hits, almost all unrelated; one new relevant item (D11's journal version) |
| OpenAlex | works since 2024-01-01 citing PYP21, PYP20, PYP21r, YPP23, YPP22a, C25 | 118 citations, 67 distinct works |
| INSPIRE-HEP | records citing the same papers (YPP22a is not in INSPIRE) | 81 citations; two not seen elsewhere (F3 and one unrelated thesis) |

Fixes made before the final run, recorded so the search can be judged: the first run (18:15 UTC) used author queries of the form `au:Surname_I`, which the arXiv API silently answers with nothing; INSPIRE's `refersto:arxiv:` form returned the whole database; and the Crossref "updates" filter missed the two known errata. The final run uses bare surnames, INSPIRE record numbers, and the Crossref title search with the known errata as controls.

### Manual lookups (same day)

- Abstracts of every candidate through the arXiv API (versions in section 3) and, for journal-only items, through OpenAlex. Journal versions confirmed through Crossref.
- LaTeX source of CFA26 (arXiv:2602.09743v1): Table 1 (`tab:DeltaE`), its bibliography, and the conclusion.
- Web searches (18:14–18:25 UTC), to catch journal-only items and errata: "helium 2³S ionization energy discrepancy QED theory 2026"; "metastable helium ionization energy 3He Clausen Merkt Physical Review Letters 2025"; "helium triplet states alpha^8 QED correction calculation Pachucki Patkos Yerokhin 2025"; "erratum Complete α7m Lamb shift of helium triplet states"; "helium singlet states complete α⁷m QED correction 2¹S 2¹P calculation"; "new measurement helium 2³S–2³P transition frequency 2025 OR 2026 precision spectroscopy"; "independent calculation helium QED corrections triplet ionization energy Korobov OR Zhong OR Yan 2025 2026"; "helium ionization energy anomaly explanation proposed 2026 arXiv"; "Wen post-selection shift helium 2³S–2³P transition frequency Physical Review A 112 052814"; "helium-like ions all-order QED two-photon exchange screened self-energy low Z 2025 calculation triplet"; "helium 2³S–3³D₁ OR 2³P–3³D transition measurement 2024 2025 kHz"; "Physical Review Letters 10.1103/rwg9-my6x helium"; "Patkóš Yerokhin Pachucki 2026 helium arXiv new calculation"; "helium ionization energy 2³S₁ theory experiment 9σ resolved OR explained OR recalculation 2026"; "van der Werf Science 2025 alpha helion charge radius difference quantum degenerate helium". Search-engine summaries were used only to find items; every statement below rests on the item's own abstract or source. (One summary called C4's 0.019(10) MHz a conflicting theory result; it is not, see C4.)

### Limits

- Titles and abstracts only, except CFA26's LaTeX. No full text of a journal-only paper was read.
- Papers neither on arXiv nor citing one of the six key papers, and wording none of the queries used, would be missed. Chinese-language journals are covered only where OpenAlex lists a citation (one Acta Physica Sinica review, D-list below).
- Conference talks and theses were not searched systematically. Clausen's 2025 ETH thesis (cited by CFA26 for the "coincidental cancellation" remark) and Steinebach's 2026 VU thesis (doi:10.5463/thesis.1697) were not read.

## 2. Screening

Every title in the JSON was read. A paper is listed in section 3 if it bears on the n = 2 triplet ionization energies, the α⁷ and α⁸ theory or its inputs, the facts F1–F10, or a hypothesis of A1; the rest (astrophysics, combinatorics and other homonyms, molecular hydrogen, muonic atoms, heavy-ion structure) is not. "Found by" says which route returned the item: **A** arXiv query, **O** OpenAlex citations, **I** INSPIRE citations, **C** Crossref keyword query, **W** web search, **S** a source read in this task. A test (`tests/test_h0_literature.py`) checks the A, O and I marks against the JSON.

## 3. Items

### Errata and new versions of the sources

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| E-a | Crossref: Erratum to YPP18, Phys. Rev. A 103, 029901 (2021), doi:10.1103/PhysRevA.103.029901 | C | Nothing new: known since S2 (positive control). |
| E-b | Crossref: Erratum to PYP20, Phys. Rev. A 103, 029902 (2021), doi:10.1103/PhysRevA.103.029902 | C | Nothing new: known since S2 (positive control). |
| E-c | No other notice (erratum, correction, publisher's note, comment or reply; the title search flags each kind) for YPP18, PYP20, PYP21r, PYP21, YPP22a, YPP22b, YPP23, PPY17 or C25; arXiv versions unchanged | A, C | No source value moves. T1–T6 and M1 stand as A1 left them. |

### New measurements

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| B1 | Clausen & Merkt, *Ionization energy of metastable ³He (2³S₁) …*, Phys. Rev. Lett. 134, 223001 (2025), doi:10.1103/PhysRevLett.134.223001 (A1's C25b; not on arXiv) | O, W | Nothing: F6 already uses it through CFA26. Journal reference now confirmed. |
| B2 | Wu & Wang, *Frequency measurement of the 2³S₁–8³D₁ two-photon transition in atomic ⁴He*, Phys. Rev. A 111, 052809 (2025), doi:10.1103/PhysRevA.111.052809 (not on arXiv). Abstract: 2³S₁–8³D₁ = 1 101 410 219.422(54) MHz; with 8³D₁ theory, E_I(2³S₁) = 1 152 842 742.652(54) MHz; "A discrepancies of approximately 0.4 MHz remains" | O | **Adds to F1** a route through a D state instead of the P Rydberg series, so it further disfavours E1. It agrees with C25 within about 1σ (742.652(54) against 742.7082(60) MHz; arithmetic). It relies on 8³D₁ theory; F4 says the 3³D₁ level is right. |
| B3 | Wen, Tang, Lv, Sun, Zou, Dong & Hu, *Postselection shifts the transition frequency of helium in an atomic beam*, Sci. Adv. 11, eadu9796 (2025), doi:10.1126/sciadv.adu9796, arXiv:2411.09958v1. Abstract: a post-selection shift of about −55 kHz; corrected 2³S₁–2³P₀ = 276 764 094 712.45(86) kHz | A, O, W, S | **F3 holds; F2's number changes.** CFA26 Table 1 (arXiv:2602.09743v1, `tab:DeltaE`) sets this against the theory, 276 764 094 677(54) kHz: theory − experiment −35(54) kHz (CFA26 prints μ = −35). PYP21 Table 7 had +20(54) kHz for the 2³P centroid with the 2017 measurement. Then δ(2³P₀) through the 2³S₁ ionization energy is 0.477 − 0.035 ≈ 0.442 MHz, against A1's 0.497(17) MHz for the 2³P centroid (arithmetic, single readings). The other route in F2, +0.489(32) MHz through 2³P₀–3³D₁, is independent of this frequency. **Judgment:** the S ≈ P fingerprint stands (offsets 0.48 and 0.44–0.49 MHz), but every 2³P gap-sized target derived from F2 (A1 section 3; A3's D*(2³P) = −0.1141(39)) should be recomputed before H1 uses it. |
| B4 | Tang, Wen, Dong, Sun, Lv & Hu, *Postselection effect in the spectroscopy of the helium 2³S − 2³P transition*, Phys. Rev. A 112, 052814 (2025), doi:10.1103/n47z-tg2d | O, W | Nothing beyond B3: theory and simulation of the same effect ("frequency shifts on the order of tens of kilohertz"). |
| B5 | Steinebach, Koelemeij, Bethlem & Eikema, *Spectroscopy of ⁴He at 0.25 ppt uncertainty …*, Phys. Rev. Lett. 136, 243001 (2026), doi:10.1103/rwg9-my6x, arXiv:2601.19444v2 (A4's S26). 2³S₁ → 2¹S₀ to 48 Hz; the QED discrepancy "is not apparent in the isotope shift" | A, O, W | Nothing new: supports C4 (nuclear radius) and F6, as A4 noted. |
| B6 | van der Werf, Steinebach, Jannin, Bethlem & Eikema, *Alpha and helion particle charge radius difference determined from quantum-degenerate helium*, Science 388, 850 (2025), doi:10.1126/science.adj2462 | O, I, W | Context for C4 only (³He 2³S–2¹S; radius difference). |
| B7 | Schuhmann et al. (CREMA), *The helion charge radius from laser spectroscopy of muonic helium-3 ions*, Science (2025), doi:10.1126/science.adj2610 | O, I | Context for C4 only. |
| B8 | Buß et al., *Collinear laser spectroscopy of the 1s2s ³S₁ → 1s2p ³P₀,₂ transitions in helium-like ¹¹B³⁺*, arXiv:2609.33056v1 (2026). Fine-structure level energies "in reasonable agreement … with theory" | A, O | Nothing for F8: route (v) of A4 (He-like-ion spectroscopy). **Judgment:** at Z = 5 the comparison is not precise enough to see a 1/Z¹ α⁷ shift of the F8 kind. |
| B9 | Müller et al., *Splitting isotope shift in the 1s2p ³P₀,₁,₂ fine-structure triplet in ¹²,¹³,¹⁴C⁴⁺*, Phys. Rev. A (2026), doi:10.1103/24k3-r2gp, arXiv:2510.13779 | O, I | Nothing: the splitting isotope shift is built so that higher-order QED cancels. |

### New theory of the ionization energies (Rydberg route)

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| C1 | Bondy et al., Phys. Rev. A 111, L010803 (2025), doi:10.1103/PhysRevA.111.L010803, arXiv:2501.06096v1 (A1's B25) | A, O, W | Nothing new (in F1 and F5). Journal reference confirmed. |
| C2 | Drake, Bondy, Hallett & Najem, *Theory for the Rydberg states of helium: results for 2 ≤ n ≤ 35 …*, Phys. Rev. A (2026), doi:10.1103/1dbh-rjjn, arXiv:2510.17495v2. From 11 transitions of C25: E_I(2³S₁) = 1 152 842 742.728(6) MHz, 14(17) kHz above C25's extrapolation; "confirms a much larger 9σ discrepancy of 0.468±0.055 MHz" with PYP21 | A, O, W | **Adds to F1**; tests the quantum-defect extrapolation to ±17 kHz, so E1 is further disfavoured. |
| C3 | Drake & Bondy, Phys. Rev. A (2026), doi:10.1103/jzjp-k8yc, arXiv:2606.00814v1 (A1's D26) | A, O, I | Nothing new (in F1). Journal reference confirmed. |
| C4 | Chi, Fang, Zhang, Tang & Shi, *Ionization energies for Rydberg ⁴He (1snp ¹,³P) states using the correlated B-spline basis function method*, Phys. Rev. A 114, 042804 (2026), doi:10.1103/2mj4-k8xt, arXiv:2606.04768v2 (A4's C26). E_I(2³S) = 1 152 842 742.7274(53)stat(25)sys MHz and E_I(2¹S) = 960 332 040.533(10)(20) MHz from Rydberg data; 2³S "difference is 0.019(10) MHz" from the extrapolated experimental value | A, O, W | **Adds to F1 from a second, independent theory code** (agreeing with the Hylleraas results of C2), so E1 is further disfavoured. The 0.019(10) MHz is experiment against experiment-plus-Rydberg-theory, not against PYP21. With PYP21 the same number implies a gap of about 0.50 MHz (arithmetic). |
| C5 | Fang et al., *Precise ab initio calculations of ⁴He(1snp ³P_J) fine structure of high Rydberg states*, Phys. Rev. A (2026), doi:10.1103/j3by-7j54, arXiv:2510.27405v1 | A, O | Nothing (Rydberg fine structure; F5 context). |
| C6 | Chi et al., *Accurate nonrelativistic energy calculations for helium 1snp ¹,³P (n = 2 to 27) …*, Atoms 13, 72 (2025), doi:10.3390/atoms13080072 | O | Nothing (groundwork for C4). |

### Theory inputs and related calculations (no new helium α⁷ or α⁸)

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| D1 | Yerokhin, Harman & Keitel, *Two-loop electron self-energy for low nuclear charges*, Phys. Rev. Lett. 133, 251803 (2024), doi:10.1103/PhysRevLett.133.251803, arXiv:2411.12459v1. Extrapolated to hydrogen, differs from CODATA 2018 by 2.8σ | A | Nothing for the verdicts. **Judgment:** helium's α⁷ two-loop term uses the analytic B₅₀ (checked in C8), and a hydrogenic two-loop change at higher order enters helium through the α⁸ estimate, scaled by the contact density, which has the wrong S/P pattern (A1 section 3, O1). Values matter only if a later task revisits the α⁸ estimate. |
| D2 | Yerokhin, Harman & Keitel, *Two-loop electron self-energy with accelerated partial-wave expansion*, Phys. Rev. A 111, 042820 (2025), doi:10.1103/PhysRevA.111.042820, arXiv:2502.13623v1 (n = 1, 2 states) | A | As D1. |
| D3 | Yerokhin, Harman & Keitel, *One-loop electron self-energy with accelerated partial-wave expansion in Coulomb gauge*, Phys. Rev. A 111, 012802 (2025), doi:10.1103/PhysRevA.111.012802, arXiv:2411.19135v1: all-order one-loop self-energy now reaches Z < 5 | A | Nothing for A1. For A4 route (ii-b), the one-electron part of a low-Z all-order calculation is no longer the bottleneck (**Judgment**; the two-electron parts remain). |
| D4 | Malyshev, Prokhorchuk & Shabaev, *Convergence-acceleration approach to partial-wave expansion of two-electron self-energy contributions to the Lamb shift*, Phys. Rev. A 109, 062802 (2024), doi:10.1103/PhysRevA.109.062802, arXiv:2404.04742v1: two-electron self-energy of He-like ions, compared with "state-of-the-art values" | A, O | Nothing for A1. Possibly an independent set of screened self-energy values, the largest input of R2 (YPP22a Table 1). H1 should check which states and charges it covers. |
| D5 | Sommerfeldt, Yerokhin, Harman & Keitel, *Wichmann–Kroll correction to the interelectronic interaction in He- and Li-like ions*, arXiv:2607.12168v2 (2026): all orders in αZ; agrees with Artemyev et al. for He-like ions | A | Nothing for A1. This is the screened vacuum-polarization piece YPP22a omits; A3 bounded its effect on R2's b₀ (at most 1.3 × 10⁻⁴ for a smooth term, 0.0036 in the worst case). H1 can replace the bound with numbers. |
| D6 | Sommerfeldt et al., *The two-loop Lamb shift: the final missing contribution*, arXiv:2611.05978v1 (2026); Volkov et al., *Two-loop vacuum polarization in a Coulomb field*, arXiv:2509.03284v2 (2025) | A | Nothing. **Judgment:** both target heavy ions; for helium these terms are hydrogenic and beyond α⁷. |
| D7 | Zhou, Yang & Qiao, *Nonrelativistic expansion of the Dirac–Coulomb energy and the nonretarded Breit-interaction correction up to order α⁸*, Phys. Rev. A 111, 022814 (2025), doi:10.1103/PhysRevA.111.022814, arXiv:2409.06195v2: helium ground state only | O | Nothing for O2 or O3 (ground state, no QED). Shows a second route to the Coulomb–Breit parts of α⁶ and α⁸. |
| D8 | Jeszenszki & Mátyus, *Double-pair Coulomb and Coulomb–Breit photon correction to the correlated relativistic energy*, Phys. Rev. A (2026), doi:10.1103/dv76-8rkt, arXiv:2510.04571 | O, I | Nothing (A4 route (ii-a), still at α³E_h-level checks). |
| D9 | Yang, Chi, Zhou, Tang, Zhong & Shi, *Convergence acceleration method for precision calculation of the Bethe logarithm*, J. Phys. B (2025), doi:10.1088/1361-6455/adea00, arXiv:2409.08575 | O | Nothing: the nonrelativistic (α⁵) Bethe logarithm was already independently known (O3). |
| D10 | Korobov, *Relativistic corrections of order mα⁶: singular operators and regularization*, arXiv:2505.16645v4 (2025): hydrogen-like and three-body (molecular-ion) formalism | A | Nothing for A1; method reference for W2 and for C4a-type definitions. |
| D11 | Pachucki, Patkóš & Yerokhin, *QED nuclear recoil effect in helium isotope shift*, Phys. Rev. A (2026), doi:10.1103/3p73-984r, arXiv:2512.04623v1: mα⁵ to second order in m/M | A, C, W | Nothing for M2 (**Judgment:** an (m/M)² mα⁵ term is far below 0.48 MHz and isotope-dependent, against F6). |
| D12 | Pachucki, Patkóš & Yerokhin, *Second-order hyperfine correction to H, D, and ³He energy levels*, arXiv:2411.05621v2 (2024): −0.305 kHz for ³He 2³S | A, W | Nothing for F6: below F6's 10 kHz resolution. |
| D13 | Qi et al., *Toward resolving the discrepancy in helium-3 and helium-4 nuclear charge radii*, Phys. Rev. Research 7, L022020 (2025), doi:10.1103/PhysRevResearch.7.L022020, arXiv:2409.09279v1: −1.37 kHz in the ³He 2¹S–2³S isotope shift | O, I | Nothing for F6 (kHz level, singlet–triplet isotope shift). |
| D14 | Li Muli, Richardson & Bacca, Phys. Rev. Lett. 134, 032502 (2025), doi:10.1103/PhysRevLett.134.032502, arXiv:2401.13424v1; Pachucki, Phys. Rev. A 111, 032820 (2025), arXiv:2506.08879v2; Yerokhin, Harman & Keitel, Rep. Prog. Phys. 89, 117901 (2026), arXiv:2607.26902v2; Wu et al., Nucl. Sci. Tech. (2026), doi:10.1007/s41365-026-02037-7 | A, O, I | Nothing: nuclear-structure, radiative nuclear-size and field-shift corrections. C4 and C5 stay disfavoured (**Judgment:** the whole nuclear-size term is 2.6 MHz; corrections to it are α times smaller or less, and F6 holds). |

### Proposed explanations and new-physics tests

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| F1 | Cong, Ficek, Abdullin, Kozlov & Budker, Phys. Rev. D 114, 095010 (2026), doi:10.1103/djwc-193y, arXiv:2602.09743v1 (A1's CFA26) | A, O, I, W, S | Nothing for the verdicts (N1, N2). Journal reference confirmed. Its conclusion (LaTeX source, not commented out): the interval agreement "may therefore arise from a coincidental cancellation, highlighting the importance of revisiting higher-order QED contributions, including the α⁷ terms" (citing Clausen's 2025 thesis). That is A1's fingerprint (S and P each off by about 0.5 MHz). No published statement that a recalculation is under way was found. |
| F2 | Pérez-Ríos & Cassidy, *Precision positronium spectroscopy as a test of the helium ionization energy anomaly*, Phys. Rev. Lett. (2026), doi:10.1103/hwwq-vj83, arXiv:2608.12747v1 (A4's PC26): the scalar reading implies a positronium 1³S₁ → 2³S₁ shift of 0.25–0.85 MHz | A, O, I, W | Nothing now (N1): a future test. Journal reference confirmed. |
| F3 | Moretti, de Jonge, Jaeckel, Keitel & Harman, *Testing new scalar interactions in few-electron highly charged ions*, arXiv:2608.23703v1 (2026): g factors of Li-like ions give "bounds on electron-electron interactions … over a broad mass range" | I | N1 stays disfavoured. Whether these bounds close CFA26's remaining scalar window is not stated in the abstract (not read further). |
| F4 | West & Roberts, *Atomic structure calculations for constraining new electron-electron forces*, Phys. Rev. A 114, 052813 (2026), doi:10.1103/s326-3nvs, arXiv:2608.26532v2: parity-odd couplings only | O, I | Nothing (N2 context; not helium). |
| F5 | Potvliege, New J. Phys. 27, 045002 (2025), arXiv:2412.16315v2 (electron–nucleon fifth forces from H, D, ³He, ⁴He); Qi et al., Phys. Rev. A (2026), doi:10.1103/2kgw-k593 (He-like carbon isotope shifts and new bosons); Serao & Capolupo, arXiv:2611.06129v1 (X17) | A, O | Nothing (N3 context). |
| F6 | Delaunay, Karr & Soreq, Annu. Rev. Nucl. Part. Sci. (2026), doi:10.1146/annurev-nucl-100324-025126, arXiv:2602.20750v1 (A1's DKS26) | O, I | Nothing (F10). Journal reference confirmed. |
| F7 | Bondy, *Precision spectroscopy reaffirms gap between theory and experiment*, Physics 18, 110 (2025), doi:10.1103/Physics.18.110 (viewpoint on B1) | O | Nothing. |

### Searched for and not found

- **Singlet α⁷:** no calculation for 2¹S or 2¹P. F7 stands: 2¹S theory is good to ±1.9 MHz only.
- **α⁸ for helium triplets** (complete, logarithmic or partial): none. O1 and O2 keep A1's verdicts.
- **An independent recomputation of any part of E⁽⁷⁾** for helium: none outside this project.
- **A new 2³S–3³D₁ or 2³P–3³D₁ measurement:** none since 2024 (F4 unchanged); the new D-state route is B2 (8³D₁).

## 4. What this means for the next tasks (Judgment)

- **H1** should use B3's 2³S₁–2³P₀ value when it states a gap-sized 1/Z¹ target for 2³P₀, and say so; for 2³P₂ the corresponding change needs the 2³S₁–2³P₂ frequency from the same measurement (not read here). Because A3's admissibility rule uses D*, H1 should also report which fit variants pass the rule with the new target. Changing R2's own plan would need a deviation entry; that is for the humans. It can use D5 to replace A3's bound on the omitted Wichmann–Kroll term, and check whether D4 gives independent screened self-energy values.
- **H2, H3, H4** are unaffected: no new α⁷ formula, erratum or operator value appeared.
- The fingerprint behind A1's ranking (S ≈ P, D and Rydberg levels right, isotope-independent) is unchanged. The new evidence makes the experiment-side hypotheses (E1–E4) less likely still: three more independent routes (B2, C2, C4) give the same 2³S₁ gap.

## 5. Values later tasks need (for a transcription task; not entered in reference_values.yaml)

| Value | Where | Needed by |
|---|---|---|
| 2³S₁–2³P₀ = 276 764 094 712.45(86) kHz; post-selection shift ≈ −55 kHz; the 2³S₁–2³P₁,₂ and centroid values of the same measurement (not read) | Wen et al. 2025 (B3): Sci. Adv. 11, eadu9796, tables; arXiv:2411.09958v1 abstract | H1 (2³P gap-sized targets), any update of A1 F2/F3 |
| Theory 2³S₁–2³P₀ = 276 764 094 677(54) kHz and μ = −35 kHz; ³He row of the same table | CFA26 Table 1, arXiv:2602.09743v1 `tab:DeltaE` (lines 324–345 of `main-arXiv.tex`) | as above |
| 2³S₁–8³D₁ = 1 101 410 219.422(54) MHz; E_I(2³S₁) = 1 152 842 742.652(54) MHz; 2³S₁ Lamb shift 4057.403(54) MHz | Wu & Wang 2025 (B2), Phys. Rev. A 111, 052809, abstract and tables | an update of A1 F1 |
| E_I(2³S₁) = 1 152 842 742.728(6) MHz (triplet route), 14(17) kHz from C25; 0.468(55) MHz from PYP21 | Drake et al. (C2), arXiv:2510.17495v2 abstract | as above |
| E_I(2³S) = 1 152 842 742.7274(53)(25) MHz; E_I(2¹S) = 960 332 040.533(10)(20) MHz; 0.019(10) MHz | Chi et al. (C4), arXiv:2606.04768v2 abstract | as above |
| Wichmann–Kroll correction to the one-photon exchange, He-like 2³S₁, 2³P₀, 2³P₂, Z = 10–40 | Sommerfeldt et al. (D5), arXiv:2607.12168v2 tables (not read) | H1 |
| Two-electron self-energy for He-like n = 2 states, any Z overlapping YPP22a | Malyshev et al. (D4), arXiv:2404.04742v1 tables (not read) | H1 |

**Proposal:** fold these into the blind transcription task A1 already proposed (A1 section 8), so that one checker task covers A1's and H0's single readings.
