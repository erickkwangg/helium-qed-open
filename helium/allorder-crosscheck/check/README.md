# S6: blind re-transcription of the H-B input data (checker)

Task S6 in [../../TASKS.md](../../TASKS.md), done on 2026-12-13 by a checker agent (claude-opus-5-5, GitHub Actions). It checks the S5 files in [../data/](../data/) against an independent transcription of the same tables.

## Order of work

1. The checker wrote its own parser and transcribed the tables listed in [SOURCES.md](../../targets/SOURCES.md) (c) **without opening `../data/`, `../lead/` or the lead's code**. Committed in e06e154.
2. It checked its own files against the arXiv PDFs (`check_hb_pdf.py`). Committed in aa85937, still before opening the lead's files.
3. Only then did it open `../data/` (the CSV files and their README; never `../lead/`) and write [../compare_hb_transcriptions.py](../compare_hb_transcriptions.py).

## Files

| File | Contents |
|---|---|
| `transcribe_hb_check.py` | The checker's parser. Reads whole tables from the arXiv LaTeX sources. |
| `YPP22a_table1_sescr.csv` … `YPP22a_table6_ho_nonmix.csv` | YPP22a (arXiv:2206.14161v1) Tables 1–6, every row and column, including the rows that quote earlier work ("Ref.") and the states H-B does not use |
| `YPP23_table2_ma7.csv` | YPP23 (arXiv:2211.17062v1) Table 2 (`tab:ma7`), including the c₀, c₁, c₂ rows |
| `quoted_constants_check.csv` | 13 numbers from the running text: B₅₀ (printed twice in YPP23), C₄₀, δ₁(2³S), δ₁(2³P), the 427/192 of c₁⁽⁸,¹⁾ and a₈₁, A₆₂(ns) = −1, and the E⁽⁸⁾ coefficients of YPP23's section "Higher-order effects" (outside SOURCES.md (c)) |
| `MANIFEST.csv` | SHA-256 of the LaTeX files and of the arXiv e-print archives |
| `check_hb_pdf.py`, `check_hb_pdf_output.txt` | Check of the checker's own values against `pdftotext -layout` of the arXiv PDFs |

CSV columns: `source, arxiv, table, label, row, variant, column, printed, value, uncertainty, unit, tex_line`. `printed` is the LaTeX cell as printed. `value` is that number with thin spaces removed. `uncertainty` is in the same units as `value` and converted exactly: "−2.410 58(36)" gives 0.00036. An empty `uncertainty` means none was printed. `tex_line` is the line of the LaTeX file. In Tables 1–3, `variant` is "this work" for the paper's own rows, "Coulomb" for its Coulomb-gauge repeat, or the citation key of the earlier work quoted.

## How to regenerate

```bash
mkdir -p /tmp/src/a /tmp/src/b   # empty directories: the sources are untrusted data
curl -sSL -o /tmp/src/a/e https://arxiv.org/e-print/2206.14161v1 && (cd /tmp/src/a && tar xzf e)
curl -sSL -o /tmp/src/b/e https://arxiv.org/e-print/2211.17062v1 && (cd /tmp/src/b && tar xzf e)
python3 -I transcribe_hb_check.py --ypp22a /tmp/src/a/helike_new6.tex --ypp23 /tmp/src/b/helike_ma7_4.tex \
    --ypp22a-archive /tmp/src/a/e --ypp23-archive /tmp/src/b/e
```

The output must reproduce the committed CSV files, and the hashes must match `MANIFEST.csv`. The PDF check (the PDF hashes are in the first lines of its output file):

```bash
mkdir -p /tmp/pdf
curl -sSL -o /tmp/pdf/a.pdf https://arxiv.org/pdf/2206.14161v1 && pdftotext -layout /tmp/pdf/a.pdf /tmp/pdf/a.txt
curl -sSL -o /tmp/pdf/b.pdf https://arxiv.org/pdf/2211.17062v1 && pdftotext -layout /tmp/pdf/b.pdf /tmp/pdf/b.txt
python3 -I check_hb_pdf.py --ypp22a-txt /tmp/pdf/a.txt --ypp23-txt /tmp/pdf/b.txt
```

The comparison: `python3 ../compare_hb_transcriptions.py` (exit status 0 when there are no differences).

## Results

**Comparison** ([../compare_hb_transcriptions_output.txt](../compare_hb_transcriptions_output.txt)). All 692 lead values have a checker value with the same key. There are **0 differences** in value, uncertainty (both compared exactly as rationals), printed digits, unit or arXiv version, and there were none at the first comparison. No value needed re-reading, and neither transcription was changed. The lead's files contain no value that the checker's lack.

**Checker-only values (81)**, each resolved:

- 69 values in rows that quote earlier work (YPP22a Table 1: Artemyev et al. 2005 and Yerokhin 1997; Table 2: Artemyev 2005; Table 3: Kozhedub 2019, Artemyev 2005, Lindgren/Åsen). The lead's README says these rows were left out on purpose. H-B does not use them.
- 2 printed zeros that the lead's files lack: a₂₀ in YPP22a Table 4 and a₅₁ in Table 5, both in the (2¹P₁, 2³P₁) mixing row and printed as `\multicolumn{1}{c}{0}`. Re-reading the source confirms that both cells hold the number 0. H-B uses only 2³S₁, 2³P₀ and 2³P₂, so the omission does not affect it.
- 10 constants from the text that the lead did not transcribe (listed above). The lead's 3 constants (B₅₀ after the c₁⁽⁷,⁰⁾(2loop) formula, δ₁(2³S), δ₁(2³P)) all match.

**PDF check** ([check_hb_pdf_output.txt](check_hb_pdf_output.txt)). All 766 decimal values occur in the PDF text, and all 124 table rows occur in column order. One row (YPP22a Table 6, 1¹S, Z = 14) is split by the PDF layout over two lines because Eq. (24) is typeset beside the table; its values are still in column order. The 7 exact fractions (1/16, 1/81, 1/243, 427/192 twice, −429/32768, −5/32768) are stacked in the PDF, so they were read from the LaTeX only.

**Relations between the papers**, computed on the checker's own numbers and tested in `tests/test_hb_transcription_check.py`. This is arithmetic on published numbers only:

- a₇₂ = −δ₁/π (YPP22a `eq6`) holds to every printed digit for 2³S and 2³P.
- YPP23's c₁⁽⁷,²⁾ equals YPP22a's a₇₂ exactly.
- YPP23's c₁⁽⁷,¹⁾ agrees with YPP22a's a₇₁ within u(c₁) plus half a unit of a₇₁'s last digit. The differences are 0.00001 for 2³S, 0.00007 for 2³P₀ and −0.00008 for 2³P₂. For 2³P₀ and 2³P₂, rounding YPP23's value to 4 decimals does not give YPP22a's printed digit.
- In YPP22a Table 6, each Total equals the sum of its four parts within rounding (largest difference 0.005).
- B₅₀ is printed identically in both places in YPP23.

## Limits

1. **Not fully blind.** Before starting, the checker had read S5's notes in TASKS.md and the journal, because CLAUDE.md asks every session to read them. The notes quote a₇₂ = 0.067 317, a₇₁ = −0.4829 and c₁⁽⁷,¹⁾ = −0.482 89(4), the number of files and values (8, 692) and one file name. The A3 and A4 notes and claims P-003 and P-004 quote numbers derived from the data. The checker transcribed whole tables by script, so these could not steer which numbers it read, but it had seen them.
2. **One source for both.** Both transcriptions read the same arXiv LaTeX (v1, the only version of each paper), and the PDF check uses the PDF built from that source. A difference between arXiv v1 and the journal versions would not be caught. Crossref lists no erratum for either DOI (queried 2026-12-13).
3. **Not transcribed by either:** YP10 (a supporting source in SOURCES.md (c)), YS19 (secondary), D88 (not on arXiv), YPP22a Tables 7–10 and YPP23 Tables 1 and 3 (outside (c)).
4. **Single transcriptions.** The 81 checker-only values come from one transcription only, checked against the PDF text but not by a second agent.
