# Claims ledger

Every result this project might report is recorded here first, with its evidence. A claim moves to a higher status only with new evidence. Rows are never deleted: a claim shown wrong is marked "refuted", with the evidence.

## Statuses

| Status | Meaning |
|---|---|
| external | A value taken from the literature as a comparison target. A second agent or person must check the transcription. |
| proposed | Stated, with no evidence yet. |
| derived | Produced by a logged run, with evidence in the repository. |
| reproduced | Reproduced by an independent checker that did not see the lead's notes, using a different code path. |
| expert-checked | Reviewed by a named human expert. |
| refuted | Shown to be wrong, with the evidence attached. |

Only claims at "reproduced" or higher may appear in a paper.

## Evidence rules

- Evidence is a path in this repository (a script, an output file with its SHA-256, a Lean file, a convergence table) or a DOI.
- Every derived or reproduced claim lists its run IDs from `runs/log.jsonl`.
- Numbers used as proof are exact or interval-certified. All other numbers are labeled estimates.

## Comparison targets (external)

| ID | Claim | Source | Status | Transcription checked by | Date |
|---|---|---|---|---|---|
| T-001 | Measured and calculated 2³S₁ ionization energies of ⁴He differ by 0.477(52) MHz (9σ). Sign convention confirmed in S2: the measured ionization energy is the larger one (1 152 842 742.7082(55)(25) MHz against 742.231(52) MHz in theory), so the measured level lies deeper than theory predicts. | Clausen et al., Phys. Rev. A 111, 012817 (2025), Table 4; Patkóš, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), Table 6. See [helium/targets/SOURCES.md](helium/targets/SOURCES.md) | external | — | 2026-12-12 |
| T-002 | Term-by-term mα⁷ contributions to the 2³S and 2³P energies of helium | Patkóš, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), Table 5, with the derivations listed in [helium/targets/SOURCES.md](helium/targets/SOURCES.md) (a) | external; transcription-checked in S4: a blind re-transcription (helium/targets/reference_values_check.yaml) matches all lead values exactly (helium/targets/compare_transcriptions.py, 0 differences) | S4 checker agent (claude-opus-5-5, github-actions) | 2026-12-12 |
| T-003 | Published lower-order corrections (mα⁴ through mα⁶, including the Bethe logarithm) for 2³S, used by the helium gate | Phys. Rev. A 103, 042809 (2021), Table 6; Korobov, Phys. Rev. A 100, 012517 (2019), Table 1; others listed in [helium/targets/SOURCES.md](helium/targets/SOURCES.md) (b) | external; transcription-checked in S4: a blind re-transcription (helium/targets/reference_values_check.yaml) matches all lead values exactly (helium/targets/compare_transcriptions.py, 0 differences). The P06 values (Pachucki, Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122v3, Tables I–III), added later in S3b, are transcribed, unchecked | S4 checker agent (claude-opus-5-5, github-actions); S3b lead agent | 2026-12-12 |
| T-004 | Critical nuclear charge Z_c ≈ 0.91102822407725573(4) (numerical). Proved bounds: 1/2 ≤ Z_c < 1. | arXiv:2101.02445; Left to Solve problem two-electron-atom-critical-nuclear-charge | external | — | 2026-12-11 |
| T-005 | The spin-2 AKLT square-lattice gap is claimed proved, with computer-assisted steps. The text is labeled primarily AI-generated, with no parts claimed to be understood by a human; independent assessment is pending. A follow-up extends it to free boundaries. This replaces the earlier entry, which recorded the problem as open (Guo, Pomata & Wei 2021). | Aronow & Lopatto, Hexagon 2611.00580 (18 Nov 2026); Zhong, Hexagon 2611.00644 (19 Nov 2026) | external | — | 2026-12-11 |

## Project claims

| ID | Claim | Evidence | Status | Runs | Checked by | Date |
|---|---|---|---|---|---|---|
| P-001 | Arithmetic on published numbers only (no QED computed): (a) the 2³S₁ gap of +0.4772 MHz equals 3.505(384) α⁷m (1 α⁷m = 2R∞cα⁵ = 0.136 154 4 MHz), that is 0.27% of E⁽⁷⁾(2³S), 7.7% of its ionization-energy part (He − He⁺), 33% of E_exch, and 3.0 times the α⁸ estimate; (b) the published values give theory − experiment = −0.497(17) MHz for the 2³P ionization energy and −8(37) kHz for the 3³D₁ ionization energy; (c) an error that is a fixed fraction of the ionization-energy part of E_L, E_SE, E_VP, E_rad2, E_rad3 or E⁽⁷⁾, or that has the α⁸ estimate's shape, would move 2³P opposite to 2³S and change the 2³S–2³P interval by 0.59–0.91 MHz, against the published +0.020(54) MHz; E_exch is the only α⁷ term without this property. Inputs T-001 and T-003, plus values from PYP21 Table 7 and CFA26 Table 1 that are single readings (helium/approaches/A1_anatomy.md section 8). | helium/approaches/a1_gap_arithmetic.py (SHA-256 85ae96d2…ae03e); output helium/approaches/a1_gap_arithmetic_output.txt (SHA-256 47e6acae…1b322a); tests/test_a1_gap_arithmetic.py; discussion in helium/approaches/A1_anatomy.md | derived | GitHub Actions run 48938258825 (task A1, lead) | — | 2026-12-12 |
| P-002 | Arithmetic and bookkeeping on published numbers and formulas only (no QED computed, nothing compared with PYP21 Table 5): (a) in PYP21's first-order photon-exchange formula, the Z Q₃ terms (Q₃ = ⟨4πδ³(r₁)/r₂⟩) give −15.617 α⁷m for 2³S (−13.235 from the ln(α⁻²/2) part) and the Z Q₅₂ term +5.058; each of the other 11 operator terms and the second-order part is below 0.07 α⁷m in size; (b) PYP20's three-body term (88/45) Z δ³(r₁)/r (−193/165 + ln(2λ) + ln α + γ + ln r) (arXiv:2004.12728v2, `eq:H7exch`) gives exactly PYP21's coefficients of Z Q₃/π (−772/675, (22/45) ln 2, −(22/45) ln(α⁻²/2)) and of Z Q₅₂/π (44/45) when λ → 1; (c) an added term c·Z Q₃/π moves 2³S by the gap (−3.505 α⁷m) for c = −1.184 and then moves 2³P by −3.28 α⁷m; (d) inside E_SE for 2³S, the ln² term is −1767.67 α⁷m and the second-order piece (1/π)(5/9 + (2/3) ln(α⁻²/2))⟨H_R′G′H_R⟩ is +430.06 α⁷m; (e) the 2³P/2³S ratios of all 64 operators of PYP21 Table 4 (for example Q₇ 0.994, Q₃ 0.936, Q₁₀ 1.63, Q₆T 2.76, Q₅₁ 27.1); (f) the YPP18 erratum (arXiv:1808.00806 v2 → v3) changed only the 2³P column: D₃ by +0.026 153 58 and E_L3 by −0.057 α⁷m (−7.76 kHz); the PYP20 erratum (v1 → v2) changed the cutoff normalization from m(Zα)²λ to mα²λ; (g) PYP21r's electron–electron vacuum-polarization coefficient 4/35 + (4/15)(8/3) = 52/63 (arXiv:2012.00503v2, lines 2233–2275); halving it to 26/63 would move 2³S by −0.00092 and 2³P by −0.0026 α⁷m; the printed spin-dependent second-order self-energy rows sum to −0.0053 (2³S) and −0.040 (2³P) α⁷m. Inputs: T-002 (S4-checked) plus formula coefficients and erratum values read in task A2 (single readings, helium/approaches/A2_audit_map.md section 8). | helium/approaches/a2_piece_sizes.py (SHA-256 ed2afeda…5eb3fd); output helium/approaches/a2_piece_sizes_output.txt (SHA-256 3316a5ba…c08161); tests/test_a2_piece_sizes.py; discussion in helium/approaches/A2_audit_map.md | derived | GitHub Actions run 49030109280 (task A2, lead) | — | 2026-12-12 |
