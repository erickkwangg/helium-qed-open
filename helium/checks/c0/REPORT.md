# C0 — PYP21 Table 5 re-assembled from the printed formulas

Task C0 in [../../TASKS.md](../../TASKS.md) (`setup`). Lead run, 2026-12-13, claude-opus-5-5 (effort max), GitHub Actions run 49069390000.

**What this is.** A bookkeeping check of one published table. It evaluates the formulas printed in PYP21 (Patkóš, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2) with the numbers printed in its Tables 1–4, and compares the results with its Table 5 (label `tab:ma7`), the α⁷m contributions to the 2³S and 2³P energies of helium and to He⁺(1S). The owner approved it on 2026-12-13 as setup work, because it derives nothing new. It computes no QED correction of ours.

**What it is not.** A match says only that the table follows from the printed formulas and inputs. It says nothing about whether the formulas or the inputs are physically right. That needs W2–W6.

## Result

- Table 5 has 26 entries that come from formulas (9 rows × 3 columns, less He − He⁺ for He⁺) and 2 quoted from earlier work ("Prev. theory").
- **With every formula exactly as printed, 11 of the 26 reproduce.** The other 15 trace to four causes, M1–M4 below.
- **M1 and M2 are typos in printed formulas** (a sign in PYP21, a missing 1/π in PYP21r). Table 5 used the correct forms. They change no published number.
- **M3 is an unresolved factor of 2.** Table 5's self-energy E_SE follows from the printed formulas and Tables 2–3 only if the spin-dependent second-order rows of Tables 2–3 are counted twice. Either those rows are printed at half the value used, or Table 5 counts the term twice. If it is Table 5, its E⁽⁷⁾ is too negative by 0.0053 α⁷m (0.72 kHz) for 2³S and 0.040 α⁷m (5.47 kHz) for 2³P. That is 0.15% and 1.1% of the 0.48 MHz anomaly, so it cannot explain it.
- **M4: five entries differ from our values by less than one unit of the last printed digit** (at most 0.00086 α⁷m = 0.12 kHz). All five are what cutting off digits (truncation) gives, where rounding was expected.
- With M1 and M2 corrected and the spin rows counted twice (M3), **21 entries reproduce and the other 5 are the M4 last-digit cases.** Every entry is accounted for, which is the task's "Done when".
- **The two "Prev. theory" entries** are the same as PPY17 Table 1, row α⁷ (−5.2(1.3) and 2.9(0.7) MHz).

The computation is in [c0_reassemble.py](c0_reassemble.py). Its output is committed as [c0_reassemble_output.txt](c0_reassemble_output.txt). The formulas are transcribed by hand in [formulas.py](formulas.py). A second, mechanical reading of the same LaTeX lines agrees with the hand transcription exactly for all 12 formulas ([check_formula_transcription.py](check_formula_transcription.py), output [check_formula_transcription_output.txt](check_formula_transcription_output.txt)). Tests: [tests/test_c0_reassemble.py](../../../tests/test_c0_reassemble.py).

## Inputs

| Input | Value used | Source | How it was checked |
|---|---|---|---|
| PYP21 Tables 1–4 (E_L1–E_L3, second-order sums, Q₁–Q₆₃) and Table 5 | as printed | `helium/targets/reference_values.yaml` | Transcription checked blind in S4 (claim T-002) |
| Formulas for E_exch, E_SE, E_VP, E_rad2, E_rad3 and the He⁺ E_SE and E_L | — | PYP21 `hea7lamb_v2.tex`, lines 245–258, 272–275, 297–326, 332–334, 389–396, 402–403, 412, 418–427, 679–684 | Hand transcription plus a mechanical second reading: 12 of 12 agree |
| He⁺ E_VP (not printed in PYP21) | Hydrogenic Uehling term for nS with n = 1, plus the Wichmann–Kroll term | PYP21r (arXiv:2012.00503v2) `hela7rad_corrected2.tex`, lines 2215 and 2224 | Same two readings |
| He⁺ E_rad2 and E_rad3 (not printed) | The helium formulas with Q₁ → 2Z³ | PYP21 lines 406–410: the helium terms are the hydrogenic ones times the contact density. ⟨Σₐ4πδ³(rₐ)⟩ = 2Q₁ in helium and 4Z³ for He⁺(1S). **Interpretation.** | This gives E_rad2(He⁺) = Z⁵B₅₀/π², the standard hydrogenic form |
| E₀(2³S), E₀(2³P) | −2.175 229 378 236 791 305 738 978 278 206 811 25; −2.133 164 190 779 283 205 146 992 763 80 | Aznabaev, Bekbaev & Korobov, Phys. Rev. A 98, 012510 (2018), arXiv:1810.11288, Table II (label `energies`), lines 259 and 265 | Single reading. Agrees with the virial theorem on Table 4, E₀ = −ZQ₅₃ + Q₇/2, to 4 × 10⁻⁷ and 7 × 10⁻⁷, within Table 4's rounding (1.25 × 10⁻⁶) |
| E⁽⁴⁾ = ⟨H⁽⁴⁾⟩ | −2.164 477 972 (2³S); −1.967 358 377 (2³P) | PYP16 (arXiv:1610.04060v1) Table II (label `oprsQ2`), line 1993 | Two readings (S4 checker's file and mine; mine was not blind). Cross-check: PYP21 Table 6's α⁴ (m/M)⁰ entry, converted with −Z⁴/8 for He⁺, gives the same to 1.1 × 10⁻⁹ (2³S) and 4.1 × 10⁻⁹ (2³P). The 2³P gap is 3 times the MHz rounding; it moves E_SE by less than 10⁻⁷ α⁷m |
| 1/α, R∞c | 137.035 999 206; 3.289 841 960 250 8 × 10¹⁵ Hz | PYP21 Table 6 caption, lines 864–865 | Single reading. 1 α⁷m = 2R∞cα⁵ = 0.136 154 4 MHz, as A1 found |
| B₅₀ | −21.554 47 | PYP21 line 414 (printed −21.554 47(13)) | Single reading |
| a₄ | Li₄(1/2), computed | PYP21 line 429 defines a₄ = Σ 1/(2ⁿn⁴) | Agrees with the printed 0.517 479 061… |
| β | 27.259 909 48 as printed (see M1) | PYP21 line 686 | Single reading |

## Method

- **Interval arithmetic.** Every printed input with d decimals is taken as the interval ±0.5 × 10⁻ᵈ around the printed value: the unrounded values the authors could have used. The formulas are evaluated in ball arithmetic (python-flint `arb`, 200 bits). This gives a certified enclosure of every value the formula can take on those inputs.
- **Decision rule, fixed before the comparison.** An entry is *reproduced* if our enclosure overlaps the printed value ±0.5 in its last digit. The script also reports whether our midpoint value *rounds to* the printed value, and whether it is *consistent with truncation*, that is, cutting off toward zero would give the printed digits.
- **Three passes.** Pass 1 uses every formula as printed. Pass 2 corrects the two typos M1 and M2. Pass 3 also counts the spin rows twice (M3). Each pass changes only what it says.
- **Exactness of the transcription.** `check_formula_transcription.py` converts the same LaTeX lines to SymPy with fixed text rules and checks that the difference from `formulas.py` expands to zero. It verifies the SHA-256 of both source files, so it can be rerun from a fresh download.

## Entry by entry

Units α⁷m except the last two rows (MHz). "Ours" is from the midpoints of the printed inputs. The enclosure radius from input rounding is at most 0.000 93, in E⁽⁷⁾(2³P).

| Entry | State | Printed | Ours, pass 1 (as printed) | Ours, pass 3 | Outcome |
|---|---|---|---|---|---|
| E_L | 2³S | −804.306(5) | −804.3055 | same | reproduced |
| E_L | 2³P | −767.828(10) | −767.8284 | same | reproduced |
| E_L | He⁺ | −785.107 | **+325.5615** | −785.10713 | M1 (sign of β) |
| E_SE | 2³S | −379.061 | **−379.05568** | −379.06097 | M3 (spin rows ×2) |
| E_SE | 2³P | −359.257 | **−359.21731** | −359.25745 | M3 (spin rows ×2) |
| E_SE | He⁺ | −367.554 | −367.55351 | same | reproduced |
| E_VP | 2³S | −36.094 | −36.09482 | same | M4 (last digit) |
| E_VP | 2³P | −34.381 | −34.38131 | same | reproduced |
| E_VP | He⁺ | −34.716 | **−111.5364** | −34.71600 | M2 (1/π) |
| E_rad2 | 2³S | −72.471 | −72.47166 | same | M4 (last digit) |
| E_rad2 | 2³P | −69.096 | −69.09635 | same | reproduced |
| E_rad2 | He⁺ | −69.885 | −69.88558 | same | M4 (last digit) |
| E_rad3 | 2³S | 0.223 | 0.22341 | same | reproduced |
| E_rad3 | 2³P | 0.213 | 0.21301 | same | reproduced |
| E_rad3 | He⁺ | 0.215 | 0.21544 | same | reproduced |
| E_exch | 2³S | −10.639 | −10.63913 | same | reproduced |
| E_exch | 2³P | −9.950 | −9.95086 | same | M4 (last digit) |
| E_exch | He⁺ | 0.000 | 0 (no electron–electron exchange) | same | reproduced |
| E⁽⁷⁾ | 2³S | −1302.348(5) | **−1302.34337** | −1302.34866 | follows M3; reproduced in pass 3 |
| E⁽⁷⁾ | 2³P | −1240.301(10) | **−1240.26122** | −1240.30136 | follows M3; reproduced in pass 3 |
| E⁽⁷⁾ | He⁺ | −1257.046 | **−223.1986** | −1257.04679 | follows M1, M2; then M4 |
| E⁽⁷⁾ [MHz] | 2³S | −177.320(1) | −177.31978 | −177.32050 | reproduced |
| E⁽⁷⁾ [MHz] | 2³P | −168.872(1) | **−168.86702** | −168.87249 | follows M3; reproduced in pass 3 |
| E⁽⁷⁾ [MHz] | He⁺ | −171.152 | **−30.3895** | −171.15245 | follows M1, M2; reproduced in pass 3 |
| He − He⁺ [MHz] | 2³S | −6.168(1) | **−146.9303** | −6.16805 | follows M1–M3; reproduced in pass 3 |
| He − He⁺ [MHz] | 2³P | 2.280(1) | **−138.4776** | 2.27996 | follows M1–M3; reproduced in pass 3 |

Bold: not reproduced in pass 1. Pass 1 reproduces 11 entries, pass 2 14, pass 3 21. The remaining 5 are M4.

## The four causes

### M1 — Sign of β in the He⁺ E_L formula: a typo in PYP21's text

PYP21 lines 683–686 print E_L(He⁺,1S) = (Z⁶/π){β + (5/3 + (22/3) ln 2) ln[Λ/(Zα)²] − ln²[Λ/(Zα)²]} with "β = β₁ + β₂ + β₃ = 27.25990948", and Λ → α² (line 689). As printed, this gives +325.56 α⁷m. With β = −27.259 909 48 it gives −785.107 13, which matches Table 5. Three facts support the minus sign:

1. YPP22b (arXiv:2207.04722v1, line 733) quotes the same hydrogenic constant as "𝓛(1s) = −27.259 909", citing Jentschura et al. 2005, and its Tables 1 and 2 list β_L ≈ −27 for every Z.
2. With −β, the Λ-independent sum E_L + E_SE for He⁺ equals (Z⁶/π)[−ln²(Zα)⁻² + A₆₁ ln(Zα)⁻² + A₆₀], with A₆₁ = (28/3) ln 2 − 21/20 and A₆₀ = −30.924 149 46. That is the known hydrogenic 1S value as I recall it from Jentschura, Czarnecki & Pachucki, Phys. Rev. A 72, 062102 (2005). I did not re-read it in this task; check C8 should confirm it from the source.
3. The printed He⁺ E_SE formula is reproduced without any change (−367.553 51 against −367.554), so the cutoff convention Λ → α² is read correctly.

**Effect:** none on Table 5. Anyone using the printed formula would get E_L(He⁺) wrong by 1110.7 α⁷m.

### M2 — The 1/π in PYP21r's hydrogenic vacuum polarization: a typo in PYP21r

PYP21 prints no formula for E_VP(He⁺). PYP21r gives the hydrogenic limit of its Uehling term for nS states as Z⁶[19/(35n⁵) − 4/(15n⁴) − 1724/(1575n³) + (4/(15n³))(γ + Ψ(n) − ln(n/2)) − (2/(15n³)) ln(Zα)⁻²] (line 2215). The Wichmann–Kroll term is (19/45 − π²/27)⟨Z³δ³(r₁) + Z³δ³(r₂)⟩ (line 2224). Taken as printed, they give −111.536 for He⁺. With a factor 1/π on line 2215, they give −34.716 00, which matches Table 5. The 1/π is the one in the prefactor −2/(15π) of the expression line 2215 is the limit of. A2 (section 6) already listed this as a possible typo, from its helper's reading.

**Effect:** none on Table 5.

### M3 — The spin-dependent second-order rows enter E_SE twice: unresolved

PYP21 writes the second-order self-energy as E_SE^sec = 2⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ + (1/π)(5/9 + (2/3) ln(α⁻²/2))⟨H_R′G′H_R⟩ (lines 332–334). Lines 369–382 give the same after the spin trace: (1/π){⟨Q′_A G′ Q_A⟩ + (2/3)⟨Q′_B G′ Q_B⟩ + (1/3)⟨Q′_C G′ Q_C⟩ + (1/3)⟨Q′_D G′ Q_D⟩}. Tables 2 and 3 print the spin-dependent pieces with these prefactors included (2/(3π), 1/(3π), …), and the factor 2 in front of ⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ is already in them, since 2κ = α/π (**Interpretation** of the labels). So the printed formulas say: E_SE = first-order part + (1/π)(5/9 + (2/3)L)·(Table row 1) + (sum of the spin rows).

That does not give Table 5. The shortfall equals the sum of the spin rows, to within rounding:

| State | Printed − ours (pass 2) | Sum of the spin rows | Residual | Allowed by rounding |
|---|---|---|---|---|
| 2³S | −0.005 317 | −0.005 288 (3 rows of Table 2) | −0.000 03 | ±0.000 8 |
| 2³P | −0.039 688 | −0.040 140 (7 rows of Table 3) | +0.000 45 | ±0.000 8 |

The 2³P/2³S ratio of the shortfall (7.5) matches that of the spin rows (7.6). No other single term has that ratio (the H_R′G′H_R term has 0.94), so the match is not a coincidence (**Judgment**). A narrower reading also fails: Q′_D = 2Q_D (from the (1 + κ)² in H_D) makes the rows with Q_D look ambiguous, but doubling only those rows leaves E_SE off by 0.0041 (2³S) and 0.0367 (2³P), far outside rounding. All the spin rows have to be doubled.

So Table 5 = the printed formula with the spin rows counted twice. Two explanations fit, and the printed material cannot tell them apart:

- **(a)** Tables 2–3 print the spin-dependent rows at half the value that was used. For example, they might be ⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ without the 2, under labels that include it. Then Table 5 is right and only the tables' labels or values are off.
- **(b)** Table 5 counts the factor 2 twice. Then E_SE and E⁽⁷⁾ in Table 5 are too negative by 0.005 29 α⁷m = 0.72 kHz for 2³S and by 0.040 14 α⁷m = 5.47 kHz for 2³P. The computed 2³S and 2³P levels would move up by those amounts (the ionization energies down), and the 2³S–2³P transition frequency would rise by 4.7 kHz. The published theory–experiment difference for that transition, 0.020(54) MHz (PYP21 Table 7, label `tab:transition`, line 926), would become 0.025(54) MHz.

This is the same factor of 2 that PYP21r prints inconsistently. It has the 2 in `Eseco:tot` (line 647) and `eq:setot:1` (line 1791), but not in `total2` (line 1955); this is A2's row SE15. A2 judged the missing 2 in `total2` "most likely a typo", because PYP21 has the 2. C0 adds that PYP21's own Table 5 is consistent with the spin rows counted twice, so that judgment no longer settles the question.

**Size against the anomaly:** at most 0.72 kHz on 2³S, against the 477(52) kHz anomaly (PREREGISTRATION.md section 1). M3 cannot be the anomaly. For 2³P, 5.47 kHz is a third of the paper's own 16 kHz uncertainty for the 2³P ionization energy (PYP21 Table 6, label `tab:5`, line 905: −876 106 246.611(16) MHz).

**Responsible disclosure.** Possibility (b) would be an error in a published calculation, so POLICIES.md ("Responsible disclosure") applies before any use outside this repository: confirm it first (an independent checker and an expert), then a human decides whether to write privately to the authors. See "For the humans" below.

### M4 — Five last-digit cases: printing convention, or inputs slightly different from the printed ones

| Entry | Ours (pass 3) | Printed | Rounding gives | Truncation gives |
|---|---|---|---|---|
| E_VP(2³S) | −36.094 82 | −36.094 | −36.095 | −36.094 |
| E_rad2(2³S) | −72.471 66 | −72.471 | −72.472 | −72.471 |
| E_rad2(He⁺) | −69.885 58 | −69.885 | −69.886 | −69.885 |
| E_exch(2³P) | −9.950 86 | −9.950 | −9.951 | −9.950 |
| E⁽⁷⁾(He⁺) | −1257.046 79 | −1257.046 | −1257.047 | −1257.046 |

Each differs from the printed value by less than one unit of the last digit (at most 0.000 86 α⁷m = 0.12 kHz), and each matches truncation. Not every entry is truncated, though: E_SE(He⁺) (−367.553 51, printed −367.554) and E_L(2³S) (−804.3055, printed −804.306) match rounding only. So either the table mixes the two conventions, or the authors' unrounded inputs differ from the printed ones by more than the rounding. C0 cannot tell which.

For E_rad2 there is a specific alternative. E_rad2 depends only on Q₁ and B₅₀, and all three E_rad2 entries round correctly if B₅₀ lies in [−21.554 424, −21.554 204], instead of the printed central value −21.554 47. Part of that window is inside the printed uncertainty (±0.000 13).

**Effect:** below 0.001 α⁷m in every case. No physics consequence.

## Independent recomputation (review record)

A fresh helper agent, started in this run, recomputed E_SE for 2³S and 2³P and the He⁺ E_L. It read Tables 2–4 straight from the LaTeX with its own parser and wrote its own mpmath code (40 digits). It was told not to open `helium/checks/` and did not see this report. It was given E₀, E⁽⁴⁾ and 1/α, and was asked to decide itself how the rows of Tables 2–3 enter, and whether Table 5 is reproduced with the spin rows counted once, twice or neither. Its scripts stayed in its scratch directory and are not in the repository, so its result counts as a lead, not as an independent check under CLAUDE.md.

| Quantity (α⁷m) | Helper | This check |
|---|---|---|
| E_SE first-order part, 2³S | −809.105 127 | −809.105 127 |
| (1/π)(5/9 + (2/3)L)·⟨H_R′G′H_R⟩, 2³S | 430.054 732 | 430.054 732 |
| Spin rows summed once, 2³S | −0.005 288 | −0.005 288 |
| E_SE first-order part, 2³P | −763.281 061 | −763.281 061 |
| (1/π)(5/9 + (2/3)L)·⟨H_R′G′H_R⟩, 2³P | 404.103 889 | 404.103 889 |
| Spin rows summed once, 2³P | −0.040 140 | −0.040 140 |
| E_SE with spin rows once / twice, 2³S | −379.055 683 / −379.060 971 | same |
| E_SE with spin rows once / twice, 2³P | −359.217 312 / −359.257 452 | same |
| E_L(He⁺) with β as printed / with −β | +325.561 497 / −785.107 134 | same |

The helper reached the same conclusions independently. The printed rows, counted once as the traced formulas of lines 366–382 require, do not give Table 5. Counted twice they do. Doubling only the Q_D rows does not. The printed sign of β does not reproduce the He⁺ E_L. It read the products in the E_SE formula (E₀E⁽⁴⁾, Q₇·Q₁, E⁽⁴⁾Q₇, E₀²Q₅₃) as products of expectation values, as this check does. The operator reading is not available anyway: δ³(r₁)/r would be Q₃. It found no other ambiguous term.

## Other things this check settles

- **Which reading of Table 2/3 row 2.** The row ⟨H_exch⁽⁵⁾G′H_R⟩ includes the prefactor −7/(6π) of H_exch⁽⁵⁾ = −(7/6π)/r³, as its label says. Reading it as the plain 1/r³ sum misses E_exch(2³S) by 0.084.
- **The rest of Table 5's arithmetic is consistent.**
  - The six printed 2³S rows add to the printed E⁽⁷⁾. For 2³P the printed rows add to −1240.299, and the printed total −1240.301 is the sum of the unrounded values (ours: −1240.3014).
  - E⁽⁷⁾ in MHz is E⁽⁷⁾ × 2R∞cα⁵ with the Table 6 constants.
  - The He − He⁺ row is the difference of the printed MHz rows.
- **The printed uncertainties** of E_L and E⁽⁷⁾, (5) and (10), are the Table 1 uncertainties combined in quadrature (0.0050 and 0.0096). Added linearly they would be 0.0074 and 0.0156.
- **E_rad3.** The three-loop bracket of `eq:QED3` evaluates to 0.417 503 769 6. Check C8 should compare it with the hydrogen literature.
- **Every first-order formula, as printed, gives its Table 5 entry.** The exceptions are M3 (the second-order spin term) and the M4 last digits. This covers A2's rows SE11, VP4 and X9 ("a term dropped or doubled in the transcription to PYP21's form"): no slip larger than 0.001 α⁷m. The He⁺ column (A2 row AS3) follows from the printed formulas once M1 and M2 are corrected.

## What this does not establish

- Nothing about the physics. Tables 1–4 themselves (the Bethe-logarithm corrections, the second-order sums and the 64 operator expectation values) are taken as printed. Recomputing them is W2–W3 work, after registration.
- The He⁺ formulas and the hydrogenic constants (β, B₅₀, the three-loop bracket, the Uehling and Wichmann–Kroll terms) are not checked here against an independent hydrogen reference. That is check C8.
- M3 is not resolved. Resolving it needs either the authors, or an independent evaluation of the spin-dependent second-order sums (W2 work, after registration).

## Limits

- I wrote the formula transcriptions once, by hand. The mechanical second reading checks them against the same LaTeX lines, but it uses symbol mappings I chose. For example, ⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ is mapped to half the sum of the spin rows, which is the reading M3 tests.
- E₀ is a single reading, protected by the virial cross-check. E⁽⁴⁾ has two readings and the Table 6 cross-check. α, R∞c, B₅₀ and β are single readings, but the entries they feed reproduce.
- Before this task I had read A2, including row SE15 about the factor 2. So I was not blind to that hypothesis. The test itself is numerical: the residuals above. The helper agent that recomputed E_SE was not blind to it either. Its brief asked whether Table 5 is reproduced with the spin rows counted once, twice or neither. But it computed every number itself and decided itself how the rows enter.
- "Truncation" in M4 is a hypothesis that fits the numbers. It is not shown.

## For the humans

1. **M3 and responsible disclosure.** It is a suspected inconsistency in a published paper, at most 5.5 kHz, and irrelevant to the anomaly. POLICIES.md asks to confirm first, then write privately, then wait four weeks with the affected files on a private branch. Agents cannot keep anything private: this report, like every run transcript, is in the public repository, and A2 had already published the factor-2 question. Decide whether to (a) add a blind checker task C0c that re-assembles Table 5 without this report or its code, and (b) after C0c and an expert look, write to the authors about M3 and, if you wish, the typos M1 and M2.
2. **What it means for later work.** W2–W5 comparisons with PYP21 must use β = −27.259 909 48, the 1/π in PYP21r's hydrogenic VP limit, and a decision on the spin-dependent second-order factor. Until M3 is settled, any comparison of E_SE or E⁽⁷⁾ with Table 5 should carry an extra ±0.0053 α⁷m (2³S) and ±0.040 α⁷m (2³P) (**Judgment**).

## Files

- `formulas.py`: the hand transcription, with the source lines.
- `c0_reassemble.py`: the evaluation, with output `c0_reassemble_output.txt`.
- `check_formula_transcription.py`: the mechanical second reading, with output `check_formula_transcription_output.txt`. It needs the arXiv LaTeX sources on disk; the docstring says how to get them.
- `tests/test_c0_reassemble.py`: the tests. They check the committed output, the classification of every entry, that a perturbed input or coefficient is caught, the external-input cross-checks, and the second reading (rerun when the sources are present).
