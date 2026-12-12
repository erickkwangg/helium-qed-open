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
| — | None yet | | | | | |
