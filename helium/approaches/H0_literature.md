# H0 — What is new since the sources were collected

Task H0 in [../TASKS.md](../TASKS.md) (`waived`, `planning`; exploratory under DEVIATIONS.md D-003). Written 2026-12-13 by the lead agent (claude-opus-5-5, GitHub Actions run 49145294087). A literature search only: no QED term is computed and no number is compared with ours. Numbers quoted below are single readings of abstracts or LaTeX sources, not transcription-checked; none was entered in `../targets/reference_values.yaml`. Statements marked **Judgment** are opinions with their reasons.

**Labels.** Items found here are numbered L1–L39. Labels of [A1_anatomy.md](A1_anatomy.md) are always written with "A1's" in front: its facts F1–F10 and its hypotheses T1–T6, M1, M2, O1–O3, R1, R2, E1–E4, C1–C5, N1–N3. Task names (R2, H1, …) are written "task R2" and so on.

## Answer

**No published work found resolves the discrepancy.** As of 2026-12-13:

1. **No erratum or new version** of YPP18, PYP20, PYP21r, PYP21, YPP22a, YPP22b, YPP23, PPY17 or C25. The Crossref title search finds only the two errata known since task S2 (Phys. Rev. A 103, 029901 and 029902, both 2021), which served as positive controls; the latest arXiv versions are the ones the project read.
2. **No new or corrected α⁷ or α⁸ calculation** for the helium n = 2 triplet states, by the original group or anyone else, and **no singlet α⁷ result**. The original group's work since 2024 that touches helium is on the isotope shift (L29, L30) and on hydrogenic and few-electron-ion QED inputs (L19–L21, L23).
3. **Every new determination confirms the gap.** Three new ones put the 2³S₁ ionization energy 0.42–0.50 MHz above the PYP21 theory: a 2³S₁–8³D₁ measurement (Wu & Wang 2025, L5), which is experimentally independent of C25; and two Rydberg-theory analyses, Drake et al. (L14) and a second, independent code (Chi et al. 2026, L16), which reuse C25's measured frequencies and so test only its series extrapolation.
4. **One input has changed.** The 2³S₁–2³P₀ frequency was remeasured with a −55 kHz "post-selection" bias removed (Wen et al. 2025, L6). The 2³S–2³P interval still agrees with theory (A1's F3: theory − experiment +20(54) kHz for the 2³P centroid with the 2017 measurement, PYP21 Table 7; −35(54) kHz for 2³S₁–2³P₀ with the 2025 one, arithmetic on CFA26 Table 1). But the 2³P offset obtained through the 2³S₁ ionization energy falls by about 55 kHz: from 0.497(17) MHz (A1's F2, centroid, 2017 measurement) to about 0.442 MHz (2³P₀, 2025 measurement; arithmetic). A1's F2 value and task A3's D*(2³P) = −0.1141(39) used the earlier value; A1's own 2³P₀ target, ΔG ≈ −0.1122, came from the 3³D₁ route and is unaffected. With 0.442 MHz, D*(2³P₀) would be about −0.101, a shift of about 3 times u(D*) (arithmetic). In A3, D* does more than set the gap-sized test. A fit variant is admissible only if its U_min ≤ |D*|/2 (A3 section 5.3), and the outcome O1–O6 follows from the gap test (A3 section 6.5). The threshold |D*|/2 would fall from 0.057 to 0.051, below the primary fit's design U_min for 2³P₀ (0.0531, A3 section 8), so the admissible set, R2's model uncertainty and possibly its outcome could change. Task R2's result stands as preregistered; working out what would change is for task H1 (or a deviation), not for this search (section 4).
5. **New physics has narrowed.** CFA26 (now Phys. Rev. D 114, 095010) leaves only a light scalar boson (below about 800 eV), and newer papers propose tests (positronium, L34; g factors of highly charged ions, L35). CFA26 also says the agreement of the 2³S–2³P interval may be "a coincidental cancellation" and calls for revisiting the α⁷ terms, the reading A1 already takes.

For A1's hypothesis table, nothing changes a verdict. Several items add evidence for verdicts already given: A1's E1 (series extrapolation) is further disfavoured by L5, L14 and L16; A1's E2 and E3 (C25's own systematics) only by L5; A1's E4 (line shapes in 2³S–n³D two-photon measurements) by none, since L5 is itself such a measurement. A1's C4, C5 and N1–N3 stay disfavoured. One item (L6) changes a number behind A1's F2 without changing its conclusion.

## 1. How the search was done

### Scripted search (reproducible)

[h0_search.py](h0_search.py), run 2026-12-13 18:20 UTC (`python -I helium/approaches/h0_search.py <new scratch dir> helium/approaches/h0_search_output.json`). The raw responses stayed in a scratch directory outside the repository; [h0_search_output.json](h0_search_output.json) keeps, for every request, the query, HTTP status and each hit's identifier, date and title. Every recorded request returned HTTP 200, except INSPIRE's lookup of YPP22a (404: the paper is not in INSPIRE). Window: **2024-01-01 to 2026-12-13**.

| Service | What was asked | Hits |
|---|---|---|
| arXiv API | 33 queries on titles and abstracts (list in the JSON): helium with "ionization energy", QED, "Lamb shift", "Bethe logarithm", "fine structure", triplet spectroscopy, metastable frequency, Rydberg energy, "isotope shift", discrepancy/anomaly/tension/disagreement, boson/"new physics"/"fifth force"/"new interaction", "charge radius", relativistic correlated, singlet QED, "higher-order" corrections; "helium-like" with QED; "two-electron" with QED; positronium with helium; authors Pachucki, Yerokhin, Patkos, Korobov, Puchalski, and (with helium) Drake, Merkt, Yan, Zhong, Hu, Eikema, Hessels, Shi, Jentschura, Shabaev | 524 hits, 431 distinct papers |
| arXiv API | latest version of each source paper | all unchanged: YPP18 v3, PYP20 v2, PYP21r v2, PYP21 v2, YPP22a v1, YPP22b v1, YPP23 v1, PPY17 v4, C25 v1 |
| Crossref | for each of the 9 source DOIs: notices registered as updating it, its "updated-by" field, and a title search "Erratum &lt;title&gt;" | no registered notices (APS registers none for errata, so these two checks are blind); the title search found both known errata (controls passed) and no other notice for these papers |
| Crossref | 6 keyword queries from 2024-01-01 ("helium ionization energy metastable triplet QED" and others, in the JSON) | 240 hits, almost all unrelated; one new relevant item (L29's journal version) |
| OpenAlex | works since 2024-01-01 citing PYP21, PYP20, PYP21r, YPP23, YPP22a, C25 | 118 citations, 67 distinct works |
| INSPIRE-HEP | records citing the same papers (YPP22a is not in INSPIRE) | 81 citations; two not seen elsewhere (L35 and one unrelated thesis) |

Fixes made before the final run, recorded so the search can be judged: the first run (18:15 UTC) used author queries of the form `au:Surname_I`, which the arXiv API silently answers with nothing; INSPIRE's `refersto:arxiv:` form returned the whole database; and the Crossref "updates" filter missed the two known errata. The final run uses bare surnames, INSPIRE record numbers, and the Crossref title search with the known errata as controls.

### Manual lookups (same day)

- Abstracts of every candidate through the arXiv API (versions in section 3) and, for journal-only items, through OpenAlex. Journal versions through Crossref.
- LaTeX sources: CFA26 (arXiv:2602.09743v1: Table 1 `tab:DeltaE`, its bibliography, the conclusion, and its commented-out text) and L23 (arXiv:2607.12168v2: table captions).
- Web searches (18:14–18:25 UTC), to catch journal-only items and errata: "helium 2³S ionization energy discrepancy QED theory 2026"; "metastable helium ionization energy 3He Clausen Merkt Physical Review Letters 2025"; "helium triplet states alpha^8 QED correction calculation Pachucki Patkos Yerokhin 2025"; "erratum Complete α7m Lamb shift of helium triplet states"; "helium singlet states complete α⁷m QED correction 2¹S 2¹P calculation"; "new measurement helium 2³S–2³P transition frequency 2025 OR 2026 precision spectroscopy"; "independent calculation helium QED corrections triplet ionization energy Korobov OR Zhong OR Yan 2025 2026"; "helium ionization energy anomaly explanation proposed 2026 arXiv"; "Wen post-selection shift helium 2³S–2³P transition frequency Physical Review A 112 052814"; "helium-like ions all-order QED two-photon exchange screened self-energy low Z 2025 calculation triplet"; "helium 2³S–3³D₁ OR 2³P–3³D transition measurement 2024 2025 kHz"; "Physical Review Letters 10.1103/rwg9-my6x helium"; "Patkóš Yerokhin Pachucki 2026 helium arXiv new calculation"; "helium ionization energy 2³S₁ theory experiment 9σ resolved OR explained OR recalculation 2026"; "van der Werf Science 2025 alpha helion charge radius difference quantum degenerate helium". Search-engine summaries were used only to find items; every statement below rests on the item's own abstract or source. (One summary called L16's 0.019(10) MHz a conflicting theory result; it is not, see L16.)

### Limits

- Titles and abstracts only, except the two LaTeX sources above. No full text of a journal-only paper was read.
- Papers neither on arXiv nor citing one of the six key papers, and wording none of the queries used, would be missed. Chinese-language journals are covered only where OpenAlex lists a citation: two Acta Physica Sinica papers (doi:10.7498/aps.74.20241728, a B-spline methods review; doi:10.7498/aps.73.20240554, a metastable-helium source), both screened out.
- Conference talks and theses were not searched systematically. Clausen's 2025 ETH thesis (cited by CFA26 for the "coincidental cancellation" remark) and Steinebach's 2026 VU thesis (doi:10.5463/thesis.1697) were not read.

## 2. Screening

Every title in the JSON was read. A paper is listed in section 3 if it bears on the n = 2 triplet ionization energies, the α⁷ and α⁸ theory or its inputs, A1's facts, or one of A1's hypotheses; the rest (astrophysics, combinatorics and other homonyms, molecular hydrogen, muonic atoms, heavy-ion structure) is not. "Found by" says which route returned the item: **A** arXiv query, **O** OpenAlex citations, **I** INSPIRE citations, **C** Crossref, **W** web search, **S** a source read in this task. A test (`tests/test_h0_literature.py`) checks the A, O, I and C marks against the JSON.

## 3. Items

### Errata and new versions of the sources

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| L1 | Crossref: Erratum to YPP18, Phys. Rev. A 103, 029901 (2021), doi:10.1103/PhysRevA.103.029901 | C | Nothing new: known since task S2 (positive control). |
| L2 | Crossref: Erratum to PYP20, Phys. Rev. A 103, 029902 (2021), doi:10.1103/PhysRevA.103.029902 | C | Nothing new: known since task S2 (positive control). |
| L3 | No other notice (erratum, correction, publisher's note, comment or reply; the title search flags each kind) for YPP18, PYP20, PYP21r, PYP21, YPP22a, YPP22b, YPP23, PPY17 or C25; arXiv versions unchanged | A, C | No source value moves. A1's T1–T6 and M1 stand as A1 left them. |

### New measurements

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| L4 | Clausen & Merkt, *Ionization energy of metastable ³He (2³S₁) …*, Phys. Rev. Lett. 134, 223001 (2025), doi:10.1103/PhysRevLett.134.223001 (A1's C25b; not on arXiv) | O, W | Nothing: A1's F6 already uses it through CFA26. Journal reference now confirmed. |
| L5 | Wu & Wang, *Frequency measurement of the 2³S₁–8³D₁ two-photon transition in atomic ⁴He*, Phys. Rev. A 111, 052809 (2025), doi:10.1103/PhysRevA.111.052809 (not on arXiv). Abstract: 2³S₁–8³D₁ = 1 101 410 219.422(54) MHz; with 8³D₁ theory, E_I(2³S₁) = 1 152 842 742.652(54) MHz; "A discrepancies of approximately 0.4 MHz remains" | O | **Adds to A1's F1** a determination that is experimentally independent of C25 and goes through a D state instead of the P Rydberg series. It agrees with C25 within about 1σ (742.652(54) against 742.7082(60) MHz; arithmetic) and lies 0.421 MHz above PYP21. It lowers A1's E1, E2 and E3, not E4: it is itself a 2³S–n³D two-photon measurement, the class E4 is about. It relies on 8³D₁ theory; A1's F4 says the 3³D₁ level is right. |
| L6 | Wen, Tang, Lv, Sun, Zou, Dong & Hu, *Postselection shifts the transition frequency of helium in an atomic beam*, Sci. Adv. 11, eadu9796 (2025), doi:10.1126/sciadv.adu9796, arXiv:2411.09958v1. Abstract: a post-selection shift of about −55 kHz; corrected 2³S₁–2³P₀ = 276 764 094 712.45(86) kHz | A, O, I, W, S | **A1's F3 holds; the number behind A1's F2 changes.** CFA26 Table 1 (arXiv:2602.09743v1, `tab:DeltaE`) sets this against the theory, 276 764 094 677(54) kHz, so theory − experiment is −35(54) kHz (arithmetic). Caution for transcription: CFA26's caption defines μ = Expt − Theory, which its ⁴He row follows (−477), but this row prints μ = −35 where Expt − Theory = +35.45. PYP21 Table 7 had +20(54) kHz for the 2³P centroid with the 2017 measurement. A commented-out (unprinted) row of CFA26's source gives Wen et al.'s centroid, 276 736 495 655.21(87) kHz against theory 620(54) kHz, also −35 kHz; a lead only. Then δ(2³P₀) through the 2³S₁ ionization energy is 0.477 − 0.035 ≈ 0.442 MHz, against A1's 0.497(17) MHz for the centroid (arithmetic, single readings). A1's other 2³P₀ route, +0.489(32) MHz through 2³P₀–3³D₁, is independent of this frequency. **Judgment:** the S ≈ P fingerprint stands (offsets 0.48 and 0.44–0.49 MHz), but task A3's D*(2³P) (Answer, item 4) should be recomputed before task H1 uses it. |
| L7 | Tang, Wen, Dong, Sun, Lv & Hu, *Postselection effect in the spectroscopy of the helium 2³S − 2³P transition*, Phys. Rev. A 112, 052814 (2025), doi:10.1103/n47z-tg2d | O, W | Nothing beyond L6: theory and simulation of the same effect ("frequency shifts on the order of tens of kilohertz"). |
| L8 | Steinebach, Koelemeij, Bethlem & Eikema, *Spectroscopy of ⁴He at 0.25 ppt uncertainty …*, Phys. Rev. Lett. 136, 243001 (2026), doi:10.1103/rwg9-my6x, arXiv:2601.19444v2 (A4's S26). 2³S₁ → 2¹S₀ to 48 Hz; the QED discrepancy "is not apparent in the isotope shift" | A, O, W | Nothing new: evidence against A1's C4 (a nuclear-radius explanation), consistent with A1's F6, as task A4 noted. |
| L9 | van der Werf, Steinebach, Jannin, Bethlem & Eikema, *Alpha and helion particle charge radius difference determined from quantum-degenerate helium*, Science 388, 850 (2025), doi:10.1126/science.adj2462 | O, I, W | Context for A1's C4 only (³He 2³S–2¹S; radius difference). |
| L10 | Schuhmann et al. (CREMA), *The helion charge radius from laser spectroscopy of muonic helium-3 ions*, Science (2025), doi:10.1126/science.adj2610 | O, I | Context for A1's C4 only. |
| L11 | Buß et al., *Collinear laser spectroscopy of the 1s2s ³S₁ → 1s2p ³P₀,₂ transitions in helium-like ¹¹B³⁺*, arXiv:2609.33056v1 (2026). Fine-structure level energies "in reasonable agreement … with theory" | A, O | Nothing for A1's F8 (task A4's route (v), He-like-ion spectroscopy). **Judgment:** a 2³S–2³P measurement cannot see the F8 deviation at any Z, because that deviation "largely cancels in the 2³S–2³P difference" (YPP23, quoted in A1's F8). |
| L12 | Müller et al., *Splitting isotope shift in the 1s2p ³P₀,₁,₂ fine-structure triplet in ¹²,¹³,¹⁴C⁴⁺*, Phys. Rev. A (2026), doi:10.1103/24k3-r2gp, arXiv:2510.13779 | O, I | Nothing: the splitting isotope shift is built so that higher-order QED cancels. |

### New theory of the ionization energies (Rydberg route)

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| L13 | Bondy et al., Phys. Rev. A 111, L010803 (2025), doi:10.1103/PhysRevA.111.L010803, arXiv:2501.06096v1 (A1's B25) | A, O, W | Nothing new (in A1's F1 and F5). Journal reference confirmed. |
| L14 | Drake, Bondy, Hallett & Najem, *Theory for the Rydberg states of helium: results for 2 ≤ n ≤ 35 …*, Phys. Rev. A (2026), doi:10.1103/1dbh-rjjn, arXiv:2510.17495v2. From 11 transitions of C25: E_I(2³S₁) = 1 152 842 742.728(6) MHz, "larger than the experimental value by 14 ± 17 kHz"; "confirms a much larger 9σ discrepancy of 0.468±0.055 MHz" with PYP21 | A, O, W | **Adds to A1's F1**, through C25's own measured frequencies, so it tests only the series extrapolation (A1's E1, further disfavoured), to ±17 kHz. Caution for transcription: the abstract's two differences do not follow from its own 742.728 MHz (742.728 − 742.7082 = 19.8 kHz, not 14; 742.728 − 742.231 = 0.497 MHz, not 0.468, which equals L13's n = 24 figure; arithmetic). The paper body must decide. |
| L15 | Drake & Bondy, Phys. Rev. A (2026), doi:10.1103/jzjp-k8yc, arXiv:2606.00814v1 (A1's D26) | A, O, I | Nothing new (in A1's F1). Journal reference confirmed. |
| L16 | Chi, Fang, Zhang, Tang & Shi, *Ionization energies for Rydberg ⁴He (1snp ¹,³P) states using the correlated B-spline basis function method*, Phys. Rev. A 114, 042804 (2026), doi:10.1103/2mj4-k8xt, arXiv:2606.04768v2 (A4's C26). E_I(2³S) = 1 152 842 742.7274(53)stat(25)sys MHz and E_I(2¹S) = 960 332 040.533(10)(20) MHz from Rydberg data; 2³S "difference is 0.019(10) MHz" from the extrapolated experimental value | A, O, W | **Adds to A1's F1 from a second, independent theory code** (agreeing with the Hylleraas results of L14). It uses measured 2S → nP frequencies, so like L14 it tests the extrapolation (A1's E1), not C25's systematics. The 0.019(10) MHz is experiment against experiment-plus-Rydberg-theory, not against PYP21; against PYP21 the same value lies 0.496 MHz above (arithmetic). |
| L17 | Fang et al., *Precise ab initio calculations of ⁴He(1snp ³P_J) fine structure of high Rydberg states*, Phys. Rev. A (2026), doi:10.1103/j3by-7j54, arXiv:2510.27405v1 | A, O | Nothing (Rydberg fine structure; context for A1's F5). |
| L18 | Chi et al., *Accurate nonrelativistic energy calculations for helium 1snp ¹,³P (n = 2 to 27) …*, Atoms 13, 72 (2025), doi:10.3390/atoms13080072 | O | Nothing (groundwork for L16). |

### Theory inputs and related calculations (no new helium α⁷ or α⁸)

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| L19 | Yerokhin, Harman & Keitel, *Two-loop electron self-energy for low nuclear charges*, Phys. Rev. Lett. 133, 251803 (2024), doi:10.1103/PhysRevLett.133.251803, arXiv:2411.12459v1. Extrapolated to hydrogen, differs from CODATA 2018 by 2.8σ | A | Nothing for the verdicts. **Judgment:** helium's α⁷ two-loop term uses the analytic B₅₀ (checked in task C8), and a hydrogenic two-loop change at higher order enters helium through the α⁸ estimate, scaled by the contact density, which has the wrong S/P pattern (A1 section 3; A1's O1). Values matter only if a later task revisits the α⁸ estimate. |
| L20 | Yerokhin, Harman & Keitel, *Two-loop electron self-energy with accelerated partial-wave expansion*, Phys. Rev. A 111, 042820 (2025), doi:10.1103/PhysRevA.111.042820, arXiv:2502.13623v1 (n = 1, 2 states) | A | As L19. |
| L21 | Yerokhin, Harman & Keitel, *One-loop electron self-energy with accelerated partial-wave expansion in Coulomb gauge*, Phys. Rev. A 111, 012802 (2025), doi:10.1103/PhysRevA.111.012802, arXiv:2411.19135v1: all-order one-loop self-energy now reaches Z < 5 | A | Nothing for A1. For task A4's route (ii-b), the one-electron part of a low-Z all-order calculation is no longer the bottleneck (**Judgment**; the two-electron parts remain). |
| L22 | Malyshev, Prokhorchuk & Shabaev, *Convergence-acceleration approach to partial-wave expansion of two-electron self-energy contributions to the Lamb shift*, Phys. Rev. A 109, 062802 (2024), doi:10.1103/PhysRevA.109.062802, arXiv:2404.04742v1: two-electron self-energy of He-like ions, compared with "state-of-the-art values" | A, O | Nothing for A1. Possibly an independent set of screened self-energy values, the largest input of task R2 (YPP22a Table 1). Task H1 should check which states and charges it covers (not read). |
| L23 | Sommerfeldt, Yerokhin, Harman & Keitel, *Wichmann–Kroll correction to the interelectronic interaction in He- and Li-like ions*, arXiv:2607.12168v2 (2026): all orders in αZ; agrees with Artemyev et al. for He-like ions. Its tables (LaTeX, `Tab:He` and `Tab:Li`) give the He-like **ground state** and the Li-like 2s, 2p₁/₂, 2p₃/₂ valence states, not the He-like n = 2 triplets | A, S | Nothing for A1. It is the kind of screened vacuum-polarization term YPP22a omits, which task A3 bounded (at most 1.3 × 10⁻⁴ on task R2's b₀ for a smooth term, 0.0036 in the worst case). Its numbers do not cover the triplet states, so they cannot replace that bound directly; its method could. **Judgment:** its He-like ground-state values give a scale check of the bound at best. |
| L24 | Sommerfeldt et al., *The two-loop Lamb shift: the final missing contribution*, arXiv:2611.05978v1 (2026); Volkov et al., *Two-loop vacuum polarization in a Coulomb field*, arXiv:2509.03284v2 (2025) | A | Nothing. **Judgment:** both target heavy ions; for helium these terms are hydrogenic and beyond α⁷. |
| L25 | Zhou, Yang & Qiao, *Nonrelativistic expansion of the Dirac–Coulomb energy and the nonretarded Breit-interaction correction up to order α⁸*, Phys. Rev. A 111, 022814 (2025), doi:10.1103/PhysRevA.111.022814, arXiv:2409.06195v2: helium ground state only | O | Nothing for A1's O2 or O3 (ground state, no QED). Shows a second route to the Coulomb–Breit parts of α⁶ and α⁸. |
| L26 | Jeszenszki & Mátyus, *Double-pair Coulomb and Coulomb–Breit photon correction to the correlated relativistic energy*, Phys. Rev. A (2026), doi:10.1103/dv76-8rkt, arXiv:2510.04571 | O, I | Nothing (task A4's route (ii-a), still at α³E_h-level checks). |
| L27 | Yang, Chi, Zhou, Tang, Zhong, Shi & Qiao, *Convergence acceleration method for precision calculation of the Bethe logarithm*, J. Phys. B (2025), doi:10.1088/1361-6455/adea00, arXiv:2409.08575 | O | Nothing: the nonrelativistic (α⁵) Bethe logarithm was already independently known (A1's O3). |
| L28 | Korobov, *Relativistic corrections of order mα⁶: singular operators and regularization*, arXiv:2505.16645v4 (2025): hydrogen-like and three-body (molecular-ion) formalism | A | Nothing for A1; a method reference for W2 and for task C4a-type definitions. |
| L29 | Pachucki, Patkóš & Yerokhin, *QED nuclear recoil effect in helium isotope shift*, Phys. Rev. A (2026), doi:10.1103/3p73-984r, arXiv:2512.04623v1: mα⁵ to second order in m/M | A, C, W | Nothing for A1's M2 (**Judgment:** an (m/M)² mα⁵ term is far below 0.48 MHz and isotope-dependent, against A1's F6). |
| L30 | Pachucki, Patkóš & Yerokhin, *Second-order hyperfine correction to H, D, and ³He energy levels*, arXiv:2411.05621v2 (2024): −0.305 kHz for ³He 2³S | A, W | Nothing for A1's F6: below its 10 kHz resolution. |
| L31 | Qi et al., *Toward resolving the discrepancy in helium-3 and helium-4 nuclear charge radii*, Phys. Rev. Research 7, L022020 (2025), doi:10.1103/PhysRevResearch.7.L022020, arXiv:2409.09279v1: −1.37 kHz in the ³He 2¹S–2³S isotope shift | O, I | Nothing for A1's F6 (kHz level, singlet–triplet isotope shift). |
| L32 | Li Muli, Richardson & Bacca, Phys. Rev. Lett. 134, 032502 (2025), doi:10.1103/PhysRevLett.134.032502, arXiv:2401.13424v1; Pachucki, *Radiative corrections to the nuclear size and polarizability effects in atomic systems*, Phys. Rev. A 112, 012816 (2025), doi:10.1103/mc55-lfhj, arXiv:2506.08879v2 (its arXiv record gives a wrong journal reference, Phys. Rev. A 111, 032820, which Crossref assigns to another paper); Yerokhin, Harman & Keitel, Rep. Prog. Phys. 89, 117901 (2026), arXiv:2607.26902v2; Wu et al., Nucl. Sci. Tech. (2026), doi:10.1007/s41365-026-02037-7 | A, O, I | Nothing: nuclear-structure, radiative nuclear-size and field-shift corrections. A1's C4 and C5 stay disfavoured (**Judgment:** the whole nuclear-size term is 2.6 MHz; corrections to it are α times smaller or less, and A1's F6 holds). |

### Proposed explanations and new-physics tests

| # | Item | Found by | What it changes for A1 |
|---|---|---|---|
| L33 | Cong, Ficek, Abdullin, Kozlov & Budker, Phys. Rev. D 114, 095010 (2026), doi:10.1103/djwc-193y, arXiv:2602.09743v1 (A1's CFA26) | A, O, I, W, S | Nothing for the verdicts (A1's N1, N2). Journal reference confirmed. Its printed conclusion: the interval agreement "may therefore arise from a coincidental cancellation, highlighting the importance of revisiting higher-order QED contributions, including the α⁷ terms" (citing Clausen's 2025 thesis), which is A1's reading. Lead only: commented-out (unprinted) text in the same source says "a recalculation of the α⁷ contributions is already on the theoretical agenda". No printed statement that a recalculation is under way was found. |
| L34 | Pérez-Ríos & Cassidy, *Precision positronium spectroscopy as a test of the helium ionization energy anomaly*, Phys. Rev. Lett. (2026), doi:10.1103/hwwq-vj83, arXiv:2608.12747v1 (A4's PC26): the scalar reading implies a positronium 1³S₁ → 2³S₁ shift of 0.25–0.85 MHz | A, O, I, W | Nothing now (A1's N1): a future test. Journal reference confirmed. |
| L35 | Moretti, de Jonge, Jaeckel, Keitel & Harman, *Testing new scalar interactions in few-electron highly charged ions*, arXiv:2608.23703v1 (2026). Abstract: g-factor spectroscopy "provides competitive constraints on scalar interactions over a broad mass range and, in particular, yields bounds on electron-electron interactions from bound-state QED observables" | I | A1's N1 stays disfavoured. Whether these bounds close CFA26's remaining scalar window is not stated in the abstract (not read further). |
| L36 | West & Roberts, *Atomic structure calculations for constraining new electron-electron forces*, Phys. Rev. A 114, 052813 (2026), doi:10.1103/s326-3nvs, arXiv:2608.26532v2: parity-odd couplings only | O, I | Nothing (context for A1's N2; not helium). |
| L37 | Potvliege, New J. Phys. 27, 045002 (2025), arXiv:2412.16315v2 (electron–nucleon fifth forces from H, D, ³He, ⁴He); Qi et al., Phys. Rev. A (2026), doi:10.1103/2kgw-k593 (He-like carbon isotope shifts and new bosons); Serao & Capolupo, arXiv:2611.06129v1 (X17) | A, O | Nothing (context for A1's N3). |
| L38 | Delaunay, Karr & Soreq, Annu. Rev. Nucl. Part. Sci. (2026), doi:10.1146/annurev-nucl-100324-025126, arXiv:2602.20750v1 (A1's DKS26) | O, I | Nothing (A1's F10). Journal reference confirmed. |
| L39 | Bondy, *Precision spectroscopy reaffirms gap between theory and experiment*, Physics 18, 110 (2025), doi:10.1103/Physics.18.110 (viewpoint on L4) | O | Nothing. |

### Searched for and not found

- **Singlet α⁷:** no calculation for 2¹S or 2¹P. A1's F7 stands: 2¹S theory is good to ±1.9 MHz only.
- **α⁸ for helium triplets** (complete, logarithmic or partial): none. A1's O1 and O2 keep their verdicts.
- **An independent recomputation of any part of E⁽⁷⁾** for helium: none outside this project.
- **A new 2³S–3³D₁ or 2³P–3³D₁ measurement:** none since 2024 (A1's F4 unchanged); the new D-state route is L5 (8³D₁).

The cold reviewer (section 6) ran its own arXiv searches (2024–2026; authors Patkóš, Pachucki, Yerokhin, Drake, Merkt; helium with ionization energy, Lamb shift, QED, fine structure or transition frequency) and found nothing missed.

## 4. What this means for the next tasks (Judgment)

- **Task H1** should use L6's 2³S₁–2³P₀ value when it states a gap-sized 1/Z¹ target for 2³P₀, and say so; for 2³P₂ the corresponding change needs the 2³S₁–2³P₂ frequency from the same measurement (not read here). Because task A3's admissibility rule and outcome use D*, H1 should also report which fit variants pass the rule with the new target and whether the outcome would change. Changing task R2's own plan would need a deviation entry; that is for the humans. H1 can check whether L22 gives independent screened self-energy values; L23 does not cover the triplet states.
- **Tasks H2, H3, H4** are unaffected: no new α⁷ formula, erratum or operator value appeared.
- The fingerprint behind A1's ranking (S ≈ P, D and Rydberg levels right, isotope-independent) is unchanged. The experiment-side hypotheses become less likely still: the series extrapolation (A1's E1) through L5, L14 and L16; C25's own systematics (A1's E2, E3) through L5 alone.

## 5. Values later tasks need (for a transcription task; not entered in reference_values.yaml)

| Value | Where | Needed by |
|---|---|---|
| 2³S₁–2³P₀ = 276 764 094 712.45(86) kHz; post-selection shift ≈ −55 kHz; the 2³S₁–2³P₁,₂ and centroid values of the same measurement (not read; CFA26's commented-out row gives a centroid of 276 736 495 655.21(87) kHz, a lead only) | Wen et al. 2025 (L6): Sci. Adv. 11, eadu9796, tables; arXiv:2411.09958v1 abstract | task H1 (2³P gap-sized targets), any update of A1's F2 and F3 |
| Theory 2³S₁–2³P₀ = 276 764 094 677(54) kHz; the printed μ = −35 kHz (sign inconsistent with the caption, see L6); the ³He row of the same table | CFA26 Table 1, arXiv:2602.09743v1 `tab:DeltaE` (lines 324–345 of `main-arXiv.tex`) | as above |
| 2³S₁–8³D₁ = 1 101 410 219.422(54) MHz; E_I(2³S₁) = 1 152 842 742.652(54) MHz; 2³S₁ Lamb shift 4057.403(54) MHz | Wu & Wang 2025 (L5), Phys. Rev. A 111, 052809, abstract and tables | an update of A1's F1 |
| E_I(2³S₁) = 1 152 842 742.728(6) MHz (triplet route); the differences 14(17) kHz from C25 and 0.468(55) MHz from PYP21 (inconsistent with the 742.728, see L14) | Drake et al. (L14), arXiv:2510.17495v2 abstract and body | as above |
| E_I(2³S) = 1 152 842 742.7274(53)(25) MHz; E_I(2¹S) = 960 332 040.533(10)(20) MHz; 0.019(10) MHz | Chi et al. (L16), arXiv:2606.04768v2 abstract | as above |
| Two-electron self-energy for He-like n = 2 states, any Z overlapping YPP22a | Malyshev et al. (L22), arXiv:2404.04742v1 tables (not read) | task H1 |

**Proposal:** fold these into the blind transcription task A1 already proposed (A1 section 8), so that one checker task covers A1's and H0's single readings.

## 6. Review

A fresh helper agent read this document cold in the same run, with the JSON, A1 and the source inventory, fetched every abstract and DOI record itself, and edited nothing. It confirmed all quoted abstract numbers and the arithmetic (L5 differs from C25 by 1.03σ; L6 gives 0.442 MHz; L16 gives 0.0192 MHz from C25 and 0.496 MHz from PYP21), found every other DOI, journal and author list correct, and found no missed paper. It raised ten points; all are settled in this version:

1. Item 4 of the Answer said task R2's verdict does not depend on D*, and that A1's 2³P₀ target used the old frequency. Both wrong: D* also sets A3's admissible fits and outcome, and A1's −0.1122 came from the 3³D₁ route. Rewritten. (The lead had found the first half before the review arrived.)
2. L23 covers the He-like ground state and Li-like valence states, not the n = 2 triplets (confirmed in its LaTeX). Row, section 4 and section 5 corrected.
3. L32 repeated a wrong arXiv journal reference for arXiv:2506.08879; corrected from Crossref.
4. "Three more independent lines" overstated: L14 and L16 reuse C25's measured frequencies, and L5 belongs to the class A1's E4 concerns. Rewritten in the Answer, L5, L14, L16 and section 4.
5. Item labels collided with A1's labels (C1–C5, F1–F10). Items renumbered L1–L39, and A1's labels are now always written "A1's …".
6. L14's abstract numbers do not follow from its own value; flagged for transcription.
7. CFA26's printed μ for the 2³S₁–2³P₀ row has the opposite sign to its caption's definition; flagged. Its commented-out centroid row is noted as a lead.
8. CFA26's commented-out remark that a recalculation is "on the theoretical agenda" is now recorded, as an unprinted lead (L33).
9. The Limits paragraph pointed to an Acta Physica Sinica row that did not exist; both such papers are now named as screened out.
10. Minor: L27's author list completed (Qiao); L35's quote restored to the abstract's order; L11's judgment now gives the stronger reason (YPP23's own remark that the deviation cancels in 2³S–2³P).
