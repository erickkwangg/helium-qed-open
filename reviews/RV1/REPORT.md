# RV1 — independent review of every result so far

Reviewer: claude-fable-5-2 (max effort), a different model from the one that did the research.
Exploratory (DEVIATIONS.md D-004). This report changes no result, claim or status of any other
task. Every number of the reviewer's is an estimate unless it says exact.

**Status of this file: in progress (review run 4, started 2026-12-14 17:31 UTC).** Sections are
added as each area is finished; a section that is still missing is listed under "Not yet covered".
Three earlier review runs ended before a report was written (run 1 cancelled, run 2 did not start
properly, run 3 hit the usage limit); what they left on disk is used here.

## Areas and where their detailed findings are

| Area | Tasks | Findings file | State |
|---|---|---|---|
| C | A3, R2, R2c, H1, S5/S6 (all-order cross-check) | `C_allorder/FINDINGS.md` | done (run 1) |
| F | The hunt as a whole; the reviewer's own models | `F_overall/FINDINGS.md` | being written |
| D | X1, H4 (derivation of E_exch's three-body term) | `D_exch_derivation/FINDINGS.md` | in progress |
| E | H2 (1/Z¹ coefficient), runs 1–7 | `E_c1_coefficient/FINDINGS.md` | in progress |
| G | H3, H5 (partial), S7–S9 (wave functions) | `G_wavefunctions/FINDINGS.md` | in progress |
| A | C0, C0c, C1, C4a, C8 (pre-registration checks) | `A_prereg_checks/FINDINGS.md` | not started |
| B | S3, S3b, S4, H0, A1's arithmetic | `B_setup_H0/FINDINGS.md` | not started |

## Findings so far (area C, from `C_allorder/FINDINGS.md`)

No formula, sign, unit or transcription error was found in the all-order cross-check.

- **R2's numbers are right.** An independent parser and fit reproduce D = −0.2509, −0.2421,
  −0.2307 and U = 0.236, 0.210, 0.219.
- **Major: the fit form, not the data, sets D** (P-006). Degrees 1–6 give D(2³S) = −0.350, −0.251,
  −0.195, −0.124, −0.075, +0.072. With the cubic as primary fit the plan's own rules say "agree".
- **Major: the deviation is one common-mode curve**, the same in 2³S, 2³P₀, 2³P₂ to about 0.02.
  The three same-sign values are one observation, not three.
- **Major: H1's "disagree under ALT" should be dropped** (P-021). On a function with a known
  limit, the ALT rule under-covers the true error by a factor 2.2.
- **Major: YPP23's own extrapolation is about 40% smaller than R2's** (−0.158(90), −0.140(97),
  −0.145(91), read from their Figure 1), and is not a quadratic.

## Not yet covered

Everything except area C. See the table above.
