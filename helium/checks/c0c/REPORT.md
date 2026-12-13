# C0c: blind re-assembly of PYP21 Table 5 (checker report)

Task C0c in [helium/TASKS.md](../../TASKS.md), run on 2026-12-13 by the checker agent (claude-opus-5-5, github-actions). It is setup-phase bookkeeping on published formulas. It computes no new QED and changes nothing in the paper's numbers.

## In short

- I recomputed all 26 entries of Table 5 of PYP21 (Patkóš, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2) from the paper's own formulas and input tables. I used my own code and certified interval arithmetic, and wrote it without opening C0's code, notes, claim or tests.
- **Result:** Table 5 is reproduced only with three changes to what is printed. With all three, 21 entries match within rounding and 5 differ by less than one unit in the last printed digit; none differ by more. The three changes:
  1. The He⁺ constant β (PYP21 line 686) must be −27.25990948, not +27.25990948.
  2. The He⁺ vacuum-polarization formula of the derivation paper (PYP21r line 2215) needs a factor 1/π.
  3. Every spin-dependent second-order row of Tables 2 and 3 must be counted twice in E_SE.
- **The question the task asks.** Yes: to reproduce Table 5's E_SE, the spin-dependent second-order rows must be counted twice, all of them, for both states. The data fix the multiplier at 2.005 ± 0.15 (2³S) and 1.989 ± 0.020 (2³P). Measured from the printed value in units of its last digit (2³S, 2³P), counting them once misses by 5.0 and 39.4, doubling only the Q_D rows by 3.8 and 36.4, and doubling only the B and C rows by 0.96 and 2.2.
- **Something C0's journal entry does not mention.** The printed prefactors of the B and C rows are exactly their parts of the paper's formula (lines 369–381). The Q_D rows are exactly half of theirs, because the formula has Q′_D = 2Q_D (line 353) while the rows square Q_D. So the formula, read with the row labels as printed, already counts the Q_D rows twice. The disagreement with Table 5 is confined to the B and C rows. If Table 5 is the side in error, the 2³S and 2³P levels would move by +0.55 and +5.07 kHz, and the 2³S–2³P transition by +4.5 kHz. The ionization-energy anomaly is 477 kHz. The paper cannot tell us which side is wrong.
- **Comparison with C0** (done after the blind work was committed and pushed in 8e37e99): all 78 values (26 entries × 3 readings) agree to 8 × 10⁻⁸, and every verdict is the same. The sub-results C0 printed also agree: the pieces of E_exch, E_SE and E_VP, the He⁺ constant A₆₀, and the B₅₀ windows.

All numbers below are in units of α⁷m unless marked MHz or kHz. 1 α⁷m = 2R∞c α⁵ = 0.136 154 398 9 MHz with the constants of PYP21 Table 6.

## Limits of the blind check

- Before starting I read the last journal entries, as CLAUDE.md asks every session to. C0's entry names its findings: the two typos (β sign, 1/π) and the factor of 2 in the spin-dependent second-order rows, with sizes 0.7 and 5.5 kHz. So I knew what to look for. I still made every reading myself from the sources, and my script computes all the alternatives, not just C0's choice. S4 and S6 recorded the same kind of limit.
- I did not open `helium/checks/c0/` before commit 8e37e99. After it, I opened only `c0_reassemble_output.txt`. I did not read C0's task notes, its REPORT.md, claim P-005, `tests/test_c0_reassemble.py`, A2's notes, or claim P-002. (I saw P-002's first few hundred characters in a listing of the claim IDs.)
- Both checks read the same arXiv version of each paper and the same transcribed tables, which S4 checked against a blind re-transcription. A misprint shared by the arXiv source and our transcriptions would not show. The journal versions were not compared.
- The check is bookkeeping. It tests whether Table 5 follows from the printed formulas and inputs. It does not test whether those formulas or inputs are right.

## Sources

| Item | Where | Used for |
|---|---|---|
| PYP21 | arXiv:2103.01037v2, file `hea7lamb_v2.tex`, SHA-256 `df23ca82…f49e` | formulas (lines below), Tables 1–6 |
| PYP21r | V. Patkóš, V. A. Yerokhin, K. Pachucki, Phys. Rev. A 103, 012803 (2021), arXiv:2012.00503v2, file `hela7rad_corrected2.tex`, SHA-256 `818a6e37…59d4` | He⁺ vacuum polarization (lines 2215, 2224), δ-function forms of the two- and three-loop terms (lines 2315, 2324), the spin-dependent α⁵ operator and second-order term (lines 271, 486–490, 520) |
| Input tables | `helium/targets/reference_values.yaml` (PYP21 Tables 1–4 and 6, transcription-checked in S4) | Q₁…Q₆₄, E_L1–E_L3, second-order rows, E₀ and E⁽⁴⁾ (via Table 6) |
| E₀(2³S) check value | Aznabaev, Bekbaev & Korobov, Phys. Rev. A 98, 012510 (2018), Table II, as quoted in `helium/wavefunctions/convergence.md` | consistency check only |

Each formula is transcribed in `c0c_reassemble.py` with its source line in a comment. A provenance check run against the LaTeX files confirms that 86 coefficient strings from the code appear verbatim on the cited lines (80 on 70 lines of PYP21, 6 on 5 lines of PYP21r), and that both files have the SHA-256 recorded above (output, end of `c0c_reassemble_output.txt`).

| Entry | Formula used (PYP21 line numbers unless stated) |
|---|---|
| E⁽⁷⁾ | E_L + E_exch + E_rad (146); E_rad = E_SE + E_VP + E_rad2 + E_rad3 (292) |
| E_L | E_L1 + E_L2 + E_L3 (185), values from Table 1 (208–212) |
| E_exch | first-order expression (245–257) + E_exch^sec (272–275) |
| E_SE | first-order expression (297–326) + E_SE^sec (332–334, 369–382) with Tables 2–3 |
| E_VP | first-order expression (389–396) + E_VP^sec (402–403) |
| E_rad2, E_rad3 | (412, B₅₀ from 414) and (418–427, a₄ from 429) |
| He⁺ E_SE, E_L | (679–685), β (686), Λ → α² (689) |
| He⁺ E_VP | PYP21r line 2215 at n = 1 (Uehling) + line 2224 (Wichmann–Kroll), with ⟨Z³δ³(r)⟩ = Z⁶/π for 1s |
| He⁺ E_rad2, E_rad3 | PYP21r lines 2315 and 2324 for one electron, ⟨δ³(r)⟩ = Z³/π: Z⁵B₅₀/π² and Z⁴C/π³ |
| He⁺ E_exch | 0, as printed (no electron–electron exchange in a one-electron ion) |
| MHz rows | E⁽⁷⁾ × α⁵ × 2R∞c, with 1/α = 137.035 999 206 and R∞c = 3.289 841 960 250 8 × 10¹⁵ Hz (Table 6 caption, 864–865) |

## Readings I had to decide

1. **E₀ and E⁽⁴⁾ = ⟨H⁽⁴⁾⟩** are needed by the E_SE and E_VP formulas but are not in Tables 1–4. I took them from the same paper's Table 6, column (m/M)⁰, which lists He minus He⁺(1S) in MHz. For E₀ I used the α² row and E₀(He⁺) = −Z²/2. For E⁽⁴⁾ I used the α⁴ row and the Dirac term −Z⁴/8 for He⁺. This gives E₀(2³S) = −2.175 229 378 237 ± 3 × 10⁻¹⁰, equal to the Aznabaev–Bekbaev–Korobov value within that interval. C0 took E₀ from that paper and E⁽⁴⁾ from PYP16 Table II instead; the inputs differ by at most 4 × 10⁻⁹, which moves no entry by more than 10⁻⁷.
2. **The sign of β** (line 686 prints +27.259 909 48). I use −27.259 909 48, for two reasons:
   - With +β, E_L(He⁺) = +325.56, against −785.107 in Table 5. That would also break the strong He/He⁺ cancellation the paper itself describes (lines 691–693).
   - With −β, E_L + E_SE for He⁺ equals (Z⁶/π)(A₆₀ + A₆₁L − L²), where L = ln(Zα)⁻² and A₆₁ = 28/3 ln 2 − 21/20. Its constant is A₆₀ = −30.924 149 46, the hydrogenic 1S one-loop self-energy constant. With +β it would be +23.6. I recall A₆₀ = −30.924 149 46 from the hydrogen literature, but did not re-read a source for it in this run, so this point is supporting evidence only.
3. **The 1/π in PYP21r line 2215.** Line 2215 evaluates the expression on lines 2201–2211, which carries an overall −2/(15π), yet the printed result has no 1/π. With the 1/π restored, E_VP(He⁺) = −34.716 00, matching Table 5. Without it, the value is −111.54. Task C8 should still confirm this against an independent hydrogen reference.
4. **The E_exch second-order row** (Table 2 row 2, Table 3 row 2) is read as its label says: ⟨H_exch⁽⁵⁾ G H_R⟩ with H_exch⁽⁵⁾ = −7/(6π r³) included, entering E_exch^sec as 2 × row. This reproduces E_exch for both states.
5. **The spin-dependent rows.** The script computes four readings: rows once; only the Q_D rows twice; only the B and C rows twice; all rows twice. Only the last reproduces Table 5 (next section).

## The factor of 2

The printed Table 5 values, and the E_SE values computed under each reading:

| State | Table 5 E_SE | rows once | Q_D rows twice | B, C rows twice | all rows twice | multiplier Table 5 needs |
|---|---|---|---|---|---|---|
| 2³S | −379.061 | −379.055 68 | −379.056 91 | −379.059 75 | −379.060 97 | 2.005 ± 0.15 |
| 2³P | −359.257 | −359.217 31 | −359.220 25 | −359.254 51 | −359.257 45 | 1.989 ± 0.020 |

Each computed value is a certified enclosure with radius 3 × 10⁻⁴. "Multiplier" is the number m that, multiplying the sum of the printed spin-dependent rows, gives Table 5's value. It is computed as an interval and includes the rounding of every input and of Table 5. Measured from the printed value in units of its last digit (2³S, 2³P), the other readings miss by: rows once 5.0 and 39.4; Q_D rows twice 3.8 and 36.4; B and C rows twice 0.96 and 2.2. Only "all rows twice" is within half a unit for both states.

**Answer to the task's question:** yes. Table 5's E_SE is reproduced, for both states, only if every spin-dependent second-order row of Tables 2–3 (the B, C and Q_D rows) is counted twice.

**What the paper's own formulas say** (`angular_check.py`, run after the comparison with C0 but independent of it):

- The formula on lines 369–381 is 2⟨H″⁽⁴⁾ G H″⁽⁵⁾⟩ (line 332) with κ = α/(2π), after the spin trace. The script checks the spin traces with explicit Pauli matrices: 2/3 for (σ₁+σ₂)/2, 1/3 for (σ₁−σ₂)/2 into singlets, and 1/3 for the tensor term.
- The derivation paper writes the same term, 2⟨H″⁽⁴⁾ G H″⁽⁵⁾_SE⟩ with κ ≈ α/(2π) (PYP21r lines 271, 520). Its H″⁽⁵⁾_SE (lines 486–490) has the same κ-dependent spin-orbit, spin-other-orbit and spin-spin terms as PYP21's H_fs (lines 341–353). `operator_check.py` confirms this with SymPy: the difference simplifies to exactly 0.
- Rotational symmetry fixes each row's angular factor. The script computes the ratio of each printed row to the matching part of the formula:
  - all three B rows and all three C rows (one of each for 2³S, two of each for 2³P): exactly 1;
  - all four Q_D rows (one for 2³S, three for 2³P): exactly 1/2, because the rows square Q_D while the formula has Q′_D = 2Q_D (line 353).
- So the printed rows and formulas together say E_SE^spin = (B rows) + (C rows) + 2 × (Q_D rows). Table 5 uses 2 × (all rows). The two agree on the Q_D rows and differ by exactly the B + C rows:

| State | B + C rows | Q_D rows | Table 5 minus the formula's reading |
|---|---|---|---|
| 2³S | −0.004 063 (−0.553 kHz) | −0.001 225 (−0.167 kHz) | −0.004 063 (−0.553 kHz) |
| 2³P | −0.037 201 (−5.065 kHz) | −0.002 939 (−0.400 kHz) | −0.037 201 (−5.065 kHz) |

Two readings fit everything printed, and the paper alone cannot separate them:

- **(a)** The rows and formulas are right, and Table 5 counts the B and C rows twice. Then the published 2³S and 2³P levels are too low by 0.553 and 5.065 kHz. The 2³S–2³P transition would rise by 4.51 kHz; its stated theory uncertainty is 54 kHz (line 706). The 2³S ionization-energy anomaly would grow by 0.55 kHz, from 477 kHz.
- **(b)** Table 5 is right, and the B and C rows (together with the B and C prefactors of the formula on lines 369–381) are printed at half their size.

C0's journal entry gives 0.7 and 5.5 kHz. Those equal the sums of all spin-dependent rows (0.553 + 0.167 = 0.720 and 5.065 + 0.400 = 5.465 kHz here), which is the shift if every row belongs in E_SE once. Read with the printed labels, the formulas put the Q_D rows in twice, as Table 5 does, so those rows are not in question. Only an independent derivation of the spin-dependent second-order term, or the authors, can tell (a) from (b).

## All entries (reading: β < 0, 1/π restored, all spin-dependent rows twice)

| Entry | State | Table 5 | C0c (midpoint ± enclosure radius) | Verdict | C0 (Pass 3) |
|---|---|---|---|---|---|
| E_L | 2³S | −804.306(5) | −804.305 500 ± 1.5e-4 | match | −804.305 500 |
| E_L | 2³P | −767.828(10) | −767.828 400 ± 6.0e-4 | match | −767.828 400 |
| E_L | He⁺ | −785.107 | −785.107 134 ± 1.0e-7 | match | −785.107 134 |
| E_SE | 2³S | −379.061 | −379.060 971 ± 3.0e-4 | match | −379.060 971 |
| E_SE | 2³P | −359.257 | −359.257 452 ± 3.1e-4 | match | −359.257 452 |
| E_SE | He⁺ | −367.554 | −367.553 512 ± 1e-8 | match | −367.553 512 |
| E_VP | 2³S | −36.094 | −36.094 817 ± 5e-6 | last digit (0.81) | −36.094 817 |
| E_VP | 2³P | −34.381 | −34.381 313 ± 5e-6 | match | −34.381 313 |
| E_VP | He⁺ | −34.716 | −34.716 004 ± 2e-11 | match | −34.716 004 |
| E_rad2 | 2³S | −72.471 | −72.471 658 ± 2e-5 | last digit (0.64) | −72.471 658 |
| E_rad2 | 2³P | −69.096 | −69.096 350 ± 2e-5 | match | −69.096 350 |
| E_rad2 | He⁺ | −69.885 | −69.885 581 ± 2e-5 | last digit (0.57) | −69.885 581 |
| E_rad3 | 2³S | 0.223 | 0.223 415 ± 7e-9 | match | 0.223 415 |
| E_rad3 | 2³P | 0.213 | 0.213 009 ± 7e-9 | match | 0.213 009 |
| E_rad3 | He⁺ | 0.215 | 0.215 442 | match | 0.215 442 |
| E_exch | 2³S | −10.639 | −10.639 130 ± 7e-6 | match | −10.639 130 |
| E_exch | 2³P | −9.950 | −9.950 857 ± 1.1e-5 | last digit (0.85) | −9.950 857 |
| E_exch | He⁺ | 0.000 | 0 | match | 0 |
| E⁽⁷⁾ | 2³S | −1302.348(5) | −1302.348 662 ± 4.8e-4 | match | −1302.348 662 |
| E⁽⁷⁾ | 2³P | −1240.301(10) | −1240.301 363 ± 9.4e-4 | match | −1240.301 364 |
| E⁽⁷⁾ | He⁺ | −1257.046 | −1257.046 790 ± 1.6e-5 | last digit (0.77) | −1257.046 790 |
| E⁽⁷⁾ [MHz] | 2³S | −177.320(1) | −177.320 499 ± 6.5e-5 | match | −177.320 499 |
| E⁽⁷⁾ [MHz] | 2³P | −168.872(1) | −168.872 487 ± 1.3e-4 | match | −168.872 487 |
| E⁽⁷⁾ [MHz] | He⁺ | −171.152 | −171.152 450 ± 2.2e-6 | match | −171.152 450 |
| He − He⁺ [MHz] | 2³S | −6.168(1) | −6.168 049 ± 6.8e-5 | match | −6.168 049 |
| He − He⁺ [MHz] | 2³P | 2.280(1) | 2.279 963 ± 1.3e-4 | match | 2.279 963 |

"match" means the enclosure meets the printed value ± half a unit of its last digit. "last digit (x)" means it misses that interval by x units of the last digit, x < 1. The C0 column is C0's Pass 3 midpoint, copied by `compare_with_c0.py`; all its values are in `compare_with_c0_output.txt`. The "Prev. theory" row of Table 5 quotes the 2017 values and is not a re-assembly, so it is not compared.

**The five last-digit cases.** In all five, the printed value equals ours cut toward zero rather than rounded. For the two E_rad2 cases (2³S and He⁺) there is a second explanation. Any B₅₀ in [−21.554 424, −21.554 204] reproduces all three printed E_rad2 entries, and that window overlaps the printed B₅₀ = −21.554 47(13) on [−21.554 424, −21.554 34]. C0 gives the same windows. The He⁺ total also contains E_rad2; I did not test it with a shifted B₅₀. The other two cases (E_VP 2³S, E_exch 2³P) contain no B₅₀. These differences are below the printed precision and change no conclusion.

**Printed uncertainties.** E_L's uncertainty in Table 5, (5) for 2³S and (10) for 2³P, is the quadrature sum of the three Table 1 uncertainties (0.0050 and 0.0096). The linear sum would be 0.0074 and 0.0156. Note that the preregistration combines our own uncertainties linearly (PREREGISTRATION.md section 2).

## Comparison with C0, entry by entry

`compare_with_c0.py` (output: `compare_with_c0_output.txt`) matches C0's Pass 1, 2 and 3 to my readings S0 (everything as printed), S1 (β < 0 and 1/π) and S3 (also all rows twice):

- All 78 values agree within the two enclosures plus 10⁻⁶ for the different E₀ and E⁽⁴⁾ inputs. The largest difference is 7.8 × 10⁻⁸ (E_SE 2³P), caused by the 4 × 10⁻⁹ difference in E⁽⁴⁾(2³P).
- Every verdict is the same: my "match" is C0's "reproduced (overlap)", for all 78.
- Also equal: C0's printed pieces (first- and second-order parts of E_exch, E_SE and E_VP for both states), the "only Q_D rows twice" values, A₆₀, He⁺ E_L + E_SE, and the B₅₀ windows. All agree within 10⁻⁶; most within 10⁻⁸.

There is no difference to resolve. The one new point is the interpretation of the factor of 2 above: Table 5's reading differs from the formulas only in the B and C rows, by 0.553 and 5.065 kHz, not by 0.720 and 5.465 kHz.

## Files

| File | What it is |
|---|---|
| `c0c_reassemble.py`, `c0c_reassemble_output.txt`, `c0c_results.json` | The blind re-assembly (committed in 8e37e99 before C0's output was opened); with `--latex` and `--latex-r` it also runs the provenance check |
| `compare_with_c0.py`, `compare_with_c0_output.txt` | The entry-by-entry comparison with C0, and a recomputation of C0's B₅₀ windows |
| `angular_check.py`, `angular_check_output.txt` | Row prefactors against the formula, and the size of the B + C rows |
| `operator_check.py`, `operator_check_output.txt` | SymPy: PYP21r's H″⁽⁵⁾_SE equals the κ-linear part of PYP21's H_fs (about 30 s) |
| `tests/test_c0c_reassemble.py` | Tests: inputs complete, E₀ check, spin traces, the four readings, the multiplier, the He⁺ constants, the angular ratios, a numerical spot check of the operator identity |

Reproduce with `python helium/checks/c0c/c0c_reassemble.py` (about 1 s), then `python helium/checks/c0c/compare_with_c0.py`, `python helium/checks/c0c/angular_check.py` and `python helium/checks/c0c/operator_check.py`. The provenance check needs the two arXiv source files: `--latex hea7lamb_v2.tex --latex-r hela7rad_corrected2.tex`.

## For the humans

1. Table 5 is reproduced by an independent code path, using only the printed formulas and tables, once its three printed slips are corrected. All of C0's numbers are confirmed. Claim P-014 records this at status `derived`. As the checker I did not open P-005, so I did not change it. Whether this check lets P-005 move to `reproduced` is your decision.
2. On the factor of 2, the open question is narrower than C0's journal entry states. It concerns only the B and C rows: 0.553 kHz for 2³S and 5.065 kHz for 2³P on the level, or 4.5 kHz on the 2³S–2³P transition. Either Table 5 or the printed B and C rows, with the matching B and C prefactors on lines 369–381, are off by a factor of 2. The size is about 0.1% of the 477 kHz anomaly and 8% of the transition's 54 kHz theory uncertainty. It cannot explain the anomaly. Whether to write to the authors, and when, remains your decision (POLICIES.md). An independent derivation of the spin-dependent second-order term in a later W5 task would settle it without them.
3. C8 should confirm the β sign (through the hydrogen 1S constant A₆₀) and the 1/π in PYP21r line 2215 against an independent hydrogen reference. This check only showed that the corrected values reproduce Table 5.
