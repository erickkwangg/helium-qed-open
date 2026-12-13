# R2c: blind re-run of the H-B analysis (checker)

**Exploratory.** Run on 2026-12-13, before the preregistration was posted, under DEVIATIONS.md D-002.

This directory holds task R2c's independent re-run of the H-B analysis plan, `helium/approaches/A3_hb_analysis_plan.md` as committed in 6c36296 (unchanged since). The code was written from three sources only:

- the plan;
- the arXiv LaTeX sources of YPP22a (arXiv:2206.14161v1, `helike_new6.tex`) and YPP23 (arXiv:2211.17062v1, `helike_ma7_4.tex`), downloaded on 2026-12-13 (SHA-256 of the e-print archives: d8501bdb…ab02062 and 7c735565…2df8). The plan's equations R1 to R4, c₁⁽⁷,⁰⁾(2loop), c₁⁽⁸,¹⁾, the units of Tables 1 to 3 and the E_h caption were checked against these sources (line numbers in the docstring of `r2c_check.py`);
- the S6-checked CSV files in `../data/`.

| File | What it is |
|---|---|
| `r2c_check.py` | The whole plan: gates I1 to I5, reconstruction R1 to R4, point uncertainties, 18 fits per state, V and V(X1), design numbers, primary result, gap test, joint values and outcome, the Wichmann–Kroll check, X1 to X7. mpmath at 50 digits, repeated at 80 digits (gate I5). Every fit is solved twice, by the normal equations and by QR. Runs in about 2 s. |
| `r2c_output.txt` | Its output |
| `r2c_results.json` | The same numbers, 30 digits, for the comparison script |
| `compare_with_r2.py` | Written after the blind commit (860d766): compares every entry of R2's `r2_results.json`, and the gates, X4, X5, X6 and Wichmann–Kroll lines of R2's text output |
| `compare_with_r2_output.txt` | Its output: 581 + 73 numbers and 97 + 9 classifications compared, 0 differences |
| `r2c_notes.py`, `r2c_notes_output.txt` | Descriptive arithmetic on the checker's own results, quoted in the report |
| `REPORT.md` | The report |

Run: `python3 helium/allorder-crosscheck/check-r2/r2c_check.py`, then `compare_with_r2.py` and `r2c_notes.py`. Tests: `tests/test_r2c_check.py`.

## What the checker did not open, and what it knew

Not opened before the blind stage was committed: `../analysis/`, `../RESULT.md`, `helium/approaches/a3_design.py` and its output, R2's task notes in `helium/TASKS.md`, claim P-006 in `CLAIMS.md`, `tests/test_r2_analysis.py`, and R2's journal entry. After the blind commit, only `../analysis/r2_results.json` and `../analysis/r2_analysis_output.txt` were opened, for the comparison. None of the others was ever opened.

Limits on blindness:

1. **R2's outcome label was visible.** The checker's first command of the session listed the 20 most recent commits (`git log --oneline`). They include R2's commit subjects "R2: RESULT.md (outcome O3, exploratory) …" and "R2 done: … outcome O3 …". So the checker knew R2's outcome label (O3), but none of R2's numbers.
2. **The design numbers were known.** The plan prints them (section 8, V, U_min, the thresholds), and so do A3's task notes and claim P-003, which the checker read as CLAUDE.md requires. The checker recomputed them with its own code, but not blind.
3. **R2's journal entry was skipped on purpose.** CLAUDE.md asks every session to read the last few journal entries. The checker read the last four (X1 three times, C0c), which quote no R2 number, and skipped the fifth from the end (R2's own), which the task says quotes R2's headline numbers.
4. Both runs use the same S6-checked CSV files and the same plan, so a transcription error or a plan error would affect both alike.

The comparison with R2's `r2_results.json` is done afterwards by a separate script and reported in `REPORT.md`.
