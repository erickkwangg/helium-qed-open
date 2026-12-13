# H-B input data (task S5)

Published numbers that the all-order cross-check (H-B, task R2) will use, transcribed from the arXiv LaTeX sources by `../lead/transcribe_hb.py`. They are data only, with no fitting or analysis. Every row gives the paper, its table, row and column, the number as printed, the value and uncertainty in the same units, and the unit.

| File | Contents |
|---|---|
| `YPP22a_table1_screened_self_energy.csv` | All-order screened self-energy G_sescr by Z and jj-coupled state, with Coulomb-gauge repeats at Z = 20 |
| `YPP22a_table2_screened_vacuum_polarization.csv` | All-order screened vacuum polarization G_vpscr |
| `YPP22a_table3_two_photon_exchange.csv` | All-order two-photon exchange, in eV |
| `YPP22a_table4_two_photon_coefficients.csv` | Zα-expansion coefficients a₂₀, a₄₀ of the two-photon exchange |
| `YPP22a_table5_expansion_coefficients.csv` | Zα-expansion coefficients a₅₁, a₅₀, a₆₁, a₆₀, a₇₂, a₇₁ by state |
| `YPP22a_table6_higher_order_nonmixing.csv` | Higher-order QED by order in 1/Z, units mα²(Zα)⁵. Its 1/Z¹ column is not G_2elQED⁽⁷⁺⁾ alone; see `../../targets/SOURCES.md` (c) |
| `YPP23_table2_malpha7_coefficients.csv` | E⁽⁷,ⁱ⁾/Z⁶ for Z = 2 to 12 and the 1/Z coefficients c₀, c₁, c₂ |
| `YPP23_quoted_constants.csv` | B₅₀ and the δ-function coefficients δ₁(2³S), δ₁(2³P), as quoted in YPP23's text |

Rows that quote other papers' values inside these tables (marked "Ref." in the papers) are not transcribed. Status: transcription-checked in S6 (2026-12-13). A blind re-transcription in [`../check/`](../check/README.md) matches all 692 values exactly ([`../compare_hb_transcriptions.py`](../compare_hb_transcriptions.py), 0 differences). Two printed zeros in the (2¹P₁, 2³P₁) mixing row are not in these files: a₂₀ in Table 4 and a₅₁ in Table 5. H-B does not use that row.
