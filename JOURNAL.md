# Journal

One entry per agent session, newest at the bottom. The format is in [CLAUDE.md](CLAUDE.md).

## 2026-12-11 — Setup for autonomous work
- Did: added the agent rules (CLAUDE.md), the helium task queue (helium/TASKS.md) and this journal, so a scheduled cloud agent can work while the owner's computers are off.
- Found: nothing yet.
- Next: S1, pinned environment.
- Status: done

## 2026-12-12 03:28 UTC — Agent runs moved to GitHub Actions
- Did: added a GitHub Actions workflow that starts the agent every 6 hours on the next eligible task. A pre-check skips the run, at no cost, when no task is eligible or logged spend reaches the cap. Each run is logged automatically with exact tokens, cost and a transcript.
- Found: the one-off cloud session started on 11 December pushed nothing in about six hours. It most likely never got access to the repository.
- Next: the owner adds the ANTHROPIC_API_KEY secret. The first run then takes S1.
- Status: done

## 2026-12-12 03:35 UTC — S1 Pinned environment
- Did: pinned exact package versions in requirements.lock (Python 3.12.16, same as the GitHub Actions runs), added smoke tests that check each package works (high-precision pi, an exact integral, exact fractions and certified error bounds), and a "How to set up" section in README.md.
- Found: in a fresh environment, installing from requirements.lock and running the tests passes (15 tests).
- Next: S2, the source inventory: pinpoint the exact tables and equations for every number we will compare against.
- Status: done

## 2026-12-12 03:41 UTC — S2 Source inventory
- Did: listed every paper that supplies a number we compare against or use, and pinned each number to its table or equation (helium/targets/SOURCES.md). Read the LaTeX sources of 13 papers.
- Found: the 9σ gap checks out from the two primary tables: the measured ionization energy is 0.477 MHz larger than theory, and the theory error bar (52 kHz) is almost entirely the estimate of the next order, α⁸. The term-by-term α⁷ numbers are in one table (Table 5 of the 2021 paper). The all-order quantity behind the reported "inconsistency" for helium-like ions is not printed anywhere; our cross-check must rebuild it from the 2022 paper's tables.
- Next: S7, exact two-electron integrals (the S3 transcription is left for the scheduled cloud agent).
- Status: done

## 2026-12-12 03:45 UTC — S7 Exact two-electron integrals
- Did: wrote the exact Hylleraas integrals ∫ r₁^i r₂^j r₁₂^k e^(−αr₁−βr₂) for i, j, k ≥ −1 (helium/wavefunctions/integrals.py). Results are exact fractions (times π²), computed from a short closed formula.
- Found: all checks pass: closed forms (including the textbook 5Z/8 electron-repulsion integral), agreement with high-precision numerical integration to 22 digits at random exponents, and symmetry and scaling laws.
- Next: S8, the variational solver for the 1¹S and 2³S energies.
- Status: done

## 2026-12-12 04:01 UTC — S8 Variational solver and validation
- Did: built the helium solver (helium/wavefunctions/solver.py). The Hamiltonian matrices are exact fractions built from the S7 integrals, and the energy comes from a 512-bit eigenvalue solve. Wrote a convergence study (convergence.md) that regenerates with one command in about 2 minutes on a laptop.
- Found: the solver reproduces the published nonrelativistic energies, 1¹S to 12 significant digits (−2.90372437703) and 2³S to 11 (−2.1752293782), beating the 10-digit target. The kinetic energy agrees exactly with an independent formula, and the simplest trial function gives the textbook −(27/16)².
- Next: S9, the exact Rayleigh quotient. After that the setup phase waits for the preregistration (OSF DOI).
- Status: done

## 2026-12-12 04:03 UTC — S9 Exact Rayleigh quotient
- Did: added the exact energy expectation value of any trial wave function with rational coefficients, valid for any nuclear charge Z (helium/wavefunctions/rayleigh.py). This is the tool the critical-charge proof (R1) will use after registration.
- Found: it is exact and fast: for about 100 basis functions, the exact matrices take 0.1 s and the quotient a few milliseconds. It agrees with the high-precision solver to better than 40 digits.
- Next: S3 and S5, transcribing the comparison numbers. The blind re-checks S4 and S6 are left for the scheduled cloud agent, so they are done independently.
- Status: done

## 2026-12-12 04:07 UTC — S3 Transcribe comparison targets
- Did: transcribed 325 published numbers (the term-by-term α⁷ values, the lower orders, the Bethe logarithms, operator expectation values, and the experiment) into helium/targets/reference_values.yaml. Each has its table, row and column, and the uncertainty converted to the same units. They were read straight from the papers' LaTeX sources by a script (helium/targets/lead/transcribe.py), so nothing was retyped by hand.
- Found: the transcription checks out internally: the six α⁷ terms for 2³S add up exactly to the printed total (−1302.348 α⁷m), and the other columns agree within last-digit rounding. Pachucki's 2006 mα⁶ tables exist only as a PDF and were split off as a new task, S3b.
- Next: S5, the all-order data for H-B. S4 and S6, the blind re-checks, are for the scheduled cloud agent, which has not seen this work.
- Status: done

## 2026-12-12 04:10 UTC — S5 H-B input data
- Did: transcribed the all-order and Zα-expansion data for the cross-check H-B into 8 CSV files (692 numbers, helium/allorder-crosscheck/data/), straight from the LaTeX sources of the 2022 and 2023 papers. Data only, no analysis.
- Found: the two papers agree where they overlap (the logarithmic coefficients for 2³S). As S2 found, the all-order remainder that H-B tests is printed nowhere, so it will be rebuilt from these tables in R2.
- Next: the remaining setup tasks are S3b (reading a 2006 paper's PDF tables) and the two blind re-checks, S4 and S6. All three are for the scheduled cloud agent once the ANTHROPIC_API_KEY secret is added. After those, the project waits for the preregistration (OSF DOI) before any milestone results.
- Status: done

## 2026-12-12 04:54 UTC — Agent runs use the Claude subscription
- Did: switched the scheduled workflow to the owner's Claude subscription. It now uses the CLAUDE_CODE_OAUTH_TOKEN secret, made with `claude setup-token`, instead of a separate API key. An API key still works as a fallback.
- Found: nothing new.
- Next: the owner adds the CLAUDE_CODE_OAUTH_TOKEN secret. The agent then takes S3b, S4 and S6.
- Status: done

## 2026-12-12 05:31 UTC — S4 Blind re-transcription of targets
- Did: as the checker, re-read the comparison numbers from the papers' LaTeX sources with my own script, without opening the lead's file or code (helium/targets/check/). I took whole tables, 750 values, and committed them before looking at the lead's file. Then I wrote helium/targets/compare_transcriptions.py, which matches the two files cell by cell.
- Found: all 322 lead values in scope agree exactly, value and uncertainty, with 0 differences. No number needed re-reading. The only fixes were to how the script lines up row names. T-002 and T-003 are now marked transcription-checked.
- Found (gaps): the lead file leaves out some tables that SOURCES.md lists: Korobov 2019 Table 2, and Patkóš 2016 Tables 1 and 2. My copies of those are single, unchecked transcriptions. The 3 experiment values (C25, claim T-001) were out of scope. I saw the lead's numbers for them, so a later blind task should check them. Before starting I had read the S3 journal entry, which quotes one total (−1302.348); CLAUDE.md asks every session to read the journal.
- Proposal: add a `checker` task to blind-check C25 Table 4 (T-001), and have S3 add the missing SOURCES.md (b) tables.
- Next: S3b (the 2006 PDF tables) and S6 (blind re-check of the H-B data) are still open. After those, the project waits for the preregistration.
- Status: done

## 2026-12-12 05:40 UTC — S3b Transcribe the mα⁶ operator tables of Pachucki 2006
- Did: added Pachucki's 2006 helium numbers for 2³S and 2³P to helium/targets/reference_values.yaml: 83 values from Tables I, II and III and the text. The paper was listed as PDF-only, but arXiv now serves its LaTeX source (v3), so the same script that read the other papers reads this one. No number was typed by hand.
- Found: the 325 earlier values are unchanged. All 83 new values also appear in the PDF. The printed subtotals and totals add up within last-digit rounding. One oddity for a human: a paragraph correcting the author's 2002 paper gives numbers that do not add up as I read them (0.065095 against the printed 0.049702). The digits match the PDF, so this is about what the sentence includes, not about the transcription.
- Proposal: add a `checker` task that blind-checks the P06 values. Until then they count as transcribed but unchecked (claim T-003 notes this). The S4 comparison now skips P06 explicitly.
- Next: S6, the blind re-check of the H-B data. After that, the project waits for the preregistration (OSF DOI).
- Status: done

## 2026-12-12 06:13 UTC — A1 Anatomy of the gap
- Did: wrote helium/approaches/A1_anatomy.md, a planning analysis of the 0.477 MHz helium gap. A short script (a1_gap_arithmetic.py) does all the arithmetic on published numbers; no QED was computed. I also read five newer papers: two theory papers on Rydberg states (n = 24 and n ≤ 102), the new-boson analysis, a 2026 review and a line-shape study.
- Found: the gap is 3.5 in the units of the α⁷ calculation (α⁷m): 0.27% of the whole α⁷ correction, a third of its nonradiative term E_exch (−10.6), and 3 times the α⁸ estimate. The published data say both n = 2 triplet levels (2³S and 2³P) sit too high by the same 0.48–0.50 MHz. The 3³D level is right to 8(37) kHz, and ³He and ⁴He agree to 5(10) kHz. Any error proportional to how most α⁷ terms enter the ionization energy would move 2³P the wrong way; only E_exch, the nonradiative term, has the right pattern. It is my top suspect, with a missing two-electron term and the radiative two-electron part next. All experiment-side, constants, nuclear and most new-physics explanations are disfavoured, each for stated reasons.
- Found (caveat): "the 2¹S level agrees with theory" holds only to ±1.9 MHz, because the singlet α⁷ term is still an estimate (PPY17 Table 1). It says nothing at the 0.5 MHz level. Proposal: reword that line in PREREGISTRATION.md section 1 before registering (I did not edit it; the file is frozen).
- Next: the most informative calculation is R2 (after registration). If the error sits in the part of α⁷ that the He-like-ion data test, R2 should find a shift of about −0.11 at Z → 0 for 2³S, 2³P₀ and 2³P₂; A3 should fix that threshold in advance. Proposal: add a `checker` task to blind-check the new numbers I quoted (PYP21 Table 7, CFA26 Table 1, the two Rydberg papers) and C25 Table 4. Remaining setup tasks: A2, A3, A4, S6.
- Status: done

## 2026-12-12 22:09 UTC — A2 Map of the α⁷ derivation's weak points
- Did: read the four papers that build the α⁷ correction from their LaTeX sources (the 2018 Bethe-logarithm paper, the 2020 exchange paper, the 2021 radiative paper and the 2021 summary), plus earlier arXiv versions to see what the two published errata changed. Wrote helium/approaches/A2_audit_map.md: 52 steps, each with where an error could hide, what already guards it, and a proposed check with a rough cost. A short script (a2_piece_sizes.py) sizes the published pieces. It adds nothing up and compares nothing with the published table. A helper agent mapped the 2020 paper; I checked its main claim against the source.
- Found: the authors' own checks guard the hydrogen-like part, the logarithms and the cancellation of the cutoff well. The two-electron constants are checked only at first order in 1/Z, by a comparison that already shows a small unexplained deviation. Nothing checks the higher orders, which hold 8 units of the 2³S result (2.4 times the gap).
- Found: the exchange term (−10.6 units) is carried by just two operators. Both come from one term of the 2020 paper that was derived by one method only; the paper's second method does not cover it. A change of about −1.2 in one coefficient would explain the whole gap, with the right pattern for 2³S and 2³P. This is the top target for an independent derivation (check C3).
- Found: both published errata were of the kind the map flags. One changed how the cutoff joins the parts (2020 paper). The other changed a 2³P coefficient of the Bethe-logarithm correction, by 7.8 kHz (2018 paper).
- Found: a second helper read the whole 2021 radiative paper. It found two places where a factor of 2 may be wrong. In one, the final formula drops a 2 that the numbers paper keeps, so it is most likely a typo. The other is a possible double count in a small vacuum-polarization term. Even if both are real, they move the results by at most 0.04 units, about 1% of the gap. A checker should look at them, but they cannot explain the gap.
- Proposal: a human decides whether two cheap checks may run before registration. C0 recomputes the published table from the printed formulas, so it compares with a published table. C1 checks symbolically that all divergent terms cancel, with no finite numbers compared.
- Next: A3 (the H-B analysis plan), then A4 and S6.
- Status: done

## 2026-12-12 23:32 UTC — A3 H-B analysis plan, written before the analysis
- Did: finished the plan for the all-order cross-check (helium/approaches/A3_hb_analysis_plan.md). The last session's outside review was lost when that session ended, so a fresh helper agent read the plan again, as the person who will have to run it. I settled each of its 15 points in the plan, and the helper then confirmed all 15 were settled. Section 11 of the plan records each point and its answer. I also re-checked every equation against the two papers' LaTeX sources.
- Found: no formula errors. The helper found places where the person running the analysis would still have had to choose: which fits count in the "independent errors" side analysis, what to do if a corrected transcription knocks the main fit out of the allowed set, whether verdicts use rounded numbers, and what "refine until it resolves" means when the data are fixed. Each now has one written answer. The design script computes the new thresholds, and tests check them and every number in the plan's precision table.
- Found: the main design result stands. With the published uncertainties added up, as the preregistration asks, the test cannot confirm or rule out a gap-sized error in the part of the theory it checks. The likely outcome is "unresolved". If the errors were treated as independent, the test would be about three times stronger.
- Found: a small term the source paper leaves out (Wichmann–Kroll vacuum polarization) can move the extrapolated value by at most 0.0036 in the worst case, against an uncertainty of about 0.05, if it shrinks toward low Z as the paper says. It stays out, as in the papers, and the analysis will report its effect.
- Found (tooling): running `tools/agent_preflight.py` inside an Actions run, as the run prompt suggests, writes "Agent run skipped" into that run's summary page and step outputs. I emptied both files, which held only those lines. Proposal: the prompt or the script should skip the GitHub files when an agent runs the check.
- Next: the humans decide five things before registering (TASKS.md, A3 notes): linear or independent errors for the ranking only; where the analysis runs (private until the disclosure steps, or in public); carrying the adapted "in between" rule into the preregistration; adding A3 to R2's prerequisites; and adding a checker task R2c. Setup tasks still open for agents: A4 and S6, so the setup phase is not complete yet.
- Status: done

## 2026-12-13 00:14 UTC — A4 Independent routes to α⁷ and α⁸
- Did: compared the ways this project could check the helium α⁷ theory and the α⁸ estimate independently, and recommended an order of work (helium/approaches/A4_routes.md). A short script (a4_route_numbers.py) turns each route's needs into numbers. It uses published numbers and published uncertainties only: no QED was computed and nothing was compared. I searched arXiv for newer work and read the new papers' abstracts. A fresh helper agent then read the document cold. It found no wrong number, and raised 17 points; all are settled (section 8 of the document).
- Found: only a fresh derivation of the α⁷ formulas (route i) can test the part nothing checks today (the 1/Z² and higher terms, 2.4 times the gap) and the top suspect term. It must be compared in the original paper's conventions, because the constants depend on the scheme.
- Found: a fully all-order calculation at Z = 2 would need 90 to 150 times finer precision than the leading method of that kind reports, so it is out of reach. New all-order points at low nuclear charge help the H-B test only if they are 8 to 36 times more precise than the published Z = 10 point; less precise points make it weaker, because the preregistered rule adds uncertainties linearly. The helper found a cheaper way: a two-photon-exchange calculation 3 times more precise at the existing charges would make the test strong enough to see a gap-sized error.
- Found: a better α⁸ value cannot close the gap on its own (it would need about −2 times the current estimate). The α⁸ piece hidden in R2's fit slope is too sensitive to the fit form to be useful beyond an exploratory number. As far as arXiv shows, nobody has recomputed helium's α⁷ or computed its α⁸ since 2023.
- Found (tooling): I ran tools/agent_preflight.py once before remembering the last run's note, so it again wrote "Agent run skipped" into this run's summary page and step outputs. I emptied both files, which held only those lines, and used `env -u GITHUB_OUTPUT -u GITHUB_STEP_SUMMARY` afterwards. The last run's proposal stands.
- Next: S6, the blind re-check of the H-B data (queued), so the setup phase is not complete yet. Humans decide: whether C1, C8 and C0 may run before registration; whether R2 adds the exploratory α⁸ slope (X8); whether W3 may run alongside the start of W4 (the preregistration puts W3 first); and whether the extra all-order work (iii-e, ii-b) is ever funded. The $2,000 expert-gate ceiling applies before any workstream cap.
- Status: done

## 2026-12-13 00:30 UTC — S6 Blind re-transcription of H-B data
- Did: as the checker, I re-read the data for the all-order cross-check (H-B) with my own script, without opening the lead's files or code. The script read 773 numbers from seven tables and the text of the 2022 and 2023 papers, straight from their LaTeX sources. I committed these and checked them against the papers' PDFs before I opened the lead's files. Then I wrote a script that compares the two transcriptions number by number (helium/allorder-crosscheck/compare_hb_transcriptions.py).
- Found: all 692 numbers in the lead's files agree exactly with mine, in value, uncertainty and printed digits. There were 0 differences at the first comparison, and nothing needed re-reading. Every one of my decimal numbers also appears in the PDFs, in the right table row and column order.
- Found (gaps): the lead's files leave out two zeros printed in a row that H-B does not use (the mixing of the 2¹P₁ and 2³P₁ states). They also leave out, on purpose, 69 values the tables quote from earlier papers. My copies of these, and of 10 extra constants from the text, are single transcriptions.
- Found: the two papers agree with each other where they overlap. One detail for whoever runs R2: for 2³P₀ and 2³P₂, the 2022 paper's a₇₁ (4 decimals) is one unit off in its last digit from the 2023 paper's value rounded to 4 decimals. The difference is within the 2023 uncertainty. Claim T-006 records the check.
- Limits: before starting I had read the lead's task notes and this journal, as CLAUDE.md asks every session to. They quote a few of these numbers and the file count. Both transcriptions read the same arXiv version (each paper has only v1), so a difference from the journal versions would not show. Crossref lists no erratum for either paper.
- Next: the setup phase is complete. `tools/agent_preflight.py` finds no eligible task, so the project is waiting for the preregistration (an OSF DOI in README.md). The human decisions listed in the A2, A3 and A4 entries are still open. Proposal: one blind checker task for all values that are still single transcriptions: C25 Table 4 (T-001), the P06 tables, the S4 checker-only tables, and the S6 extras. Also decide whether R2 needs YP10, a supporting source that nobody has transcribed.
- Status: done

## 2026-12-13 05:27 UTC — C0 Re-assemble PYP21 Table 5 from the printed formulas
- Did: recomputed every entry of the 2021 paper's α⁷ table (Table 5) from the formulas and input tables printed in the same paper, as a bookkeeping check the owner approved before registration. Every input was treated as an interval (± half a unit of its last digit) and the arithmetic was done with certified error bounds. I typed each formula in by hand, then a second script re-read the same LaTeX lines mechanically: all 12 formulas agree exactly. Report: helium/checks/c0/REPORT.md.
- Found: with every formula exactly as printed, 11 of the 26 entries come out right. Each of the other 15 traces to one of four causes.
- Found (two typos): the printed constant for the He⁺ ion has the wrong sign (+27.26 instead of −27.26); with the right sign the table's value comes out. In the derivation paper, one formula for the He⁺ vacuum polarization lacks a factor 1/π (an earlier task had flagged it). The table itself used the correct forms, so no published number changes.
- Found (one open question): the table's self-energy values for both states come out only if a small group of terms (the spin-dependent second-order rows of Tables 2–3) is counted twice. Either those rows are printed at half their size, or the table counts them twice. If it is the table, the computed 2³S and 2³P levels are off by 0.7 and 5.5 kHz. That is far too small to explain the 477 kHz anomaly. It is the same factor of 2 that an earlier task (A2) found printed inconsistently in the derivation paper.
- Found (rounding): five entries differ from our values by less than one unit in the last printed digit (at most 0.12 kHz). All five look like digits cut off rather than rounded.
- Found: once the two typos are fixed and the terms are counted twice, every entry is accounted for: 21 match and 5 are the last-digit cases. The check also settled how to read one second-order row, and showed the published uncertainties were combined in quadrature. Claim P-005 (derived).
- Note (policy): the open factor-of-2 question would be an error in a published calculation if the table is the side that is wrong. POLICIES.md asks to confirm such things privately before publishing, but agents can keep nothing private here (reports and run transcripts are public), and A2 had already raised the question publicly. A human should decide on a blind checker task (C0c), an expert look, and whether to write to the authors.
- Check: a fresh helper agent recomputed the self-energy entries and the He⁺ constant with its own code, without seeing mine. It got the same numbers to 6 decimals and the same conclusions. It also showed that doubling only part of those terms does not fit. Its work counts as a lead, not as a formal independent check.
- Next: during this run the owner queued R2 and X1 to run before registration as exploratory work (deviation D-001), ahead of C1, C4a and C8. So the setup phase is not complete. C8 should confirm the He⁺ constant's sign and the hydrogen vacuum-polarization terms against an independent source.
- Status: done

## 2026-12-13 05:53 UTC — R2 H-B all-order cross-check, run before registration
- Did: ran the all-order cross-check (H-B) exactly as the plan fixed it on 12 December (A3, commit 6c36296, unchanged since). The owner allowed it to run before the preregistration (D-001), so the result is exploratory. The code rebuilds, from the published tables of the 2022 and 2023 papers, the part of the one-loop α⁷ correction that both kinds of calculation share. It extrapolates that part to helium's end of the series (Z → 0) and compares it with the α-expansion value. All five pre-checks (gates) passed. I also re-read the plan's equations in the papers' LaTeX sources; they match. A fresh helper agent recomputed everything with its own code before reading mine. It agrees with every number and found nothing in my code that changes a result. I fixed the small points it raised; no number changed. Result: helium/allorder-crosscheck/RESULT.md.
- Found: in all three states (2³S₁, 2³P₀, 2³P₂), the extrapolated all-order value lies below the α-expansion value, by 0.23 to 0.25 units. The uncertainty is about as large, 0.21 to 0.24, and almost all of it comes from the choice between a straight-line and a curved extrapolation. So every verdict is "in between", which claims nothing. The plan's outcome is O3: "a hint at the 1/Z¹ part, no claim".
- Found: the margin is thin. With uncertainties 6 to 15% larger, the verdicts would be "agree" and the outcome "the test cannot tell". Fits with more terms, which the plan set aside in advance as too imprecise, come out closer to zero difference. Treating the errors as independent changes nothing (still O3). The 2023 paper describes its own comparison the same way: the same sign for all three states, slightly beyond the fit's uncertainty.
- Found: taken at face value, which the "in between" verdict does not allow, the central value is about twice the size that would explain the helium anomaly. Its error bar covers both zero and the anomaly-sized value.
- Found: a side analysis lets the known logarithm's coefficient float. It comes out 0.06 to 0.08 off the known value, "inconsistent" by the plan's rule. But the planned fit, with the known logarithm and a curved remainder, describes the data equally well, so this does not point to an error by itself.
- Next: by the plan, O3 means W4 and W5 each start with their 1/Z¹ coefficient. X1, next in the queue, fits that order. Proposal: add the blind checker task R2c (text in RESULT.md; its `waived` tag needs the owner). No verdict is "disagree", so no disclosure step is needed. The setup phase is not complete: X1, C1, C4a and C8 remain.
- Status: done

## 2026-12-13 06:24 UTC — X1 Independent derivation of E_exch's three-body contact term (run 1)
- Did: started the independent derivation of the term that carries almost all of E_exch, the "Z δ³(r₁)/r" term of the 2020 paper (PYP20). The owner allowed this before registration, so it is exploratory (D-001). I read the paper's LaTeX source to find exactly which pieces produce the term: four, two from low photon energies and two from middle energies. I built a small computer-algebra engine (SymPy) for two-electron operators in momentum space, valid in any number of dimensions, and used it to derive the two low-energy pieces from the standard starting formulas. Plan and conventions: helium/derivation/a7-nonradiative/x1/NOTES.md.
- Found: all six low-energy coefficients agree exactly with the paper, including the term's ln λ coefficient, 88/45. This also pins down a convention the paper does not state (how each loop integral is normalized). The constant −193/165, which the anomaly hypothesis is about, also needs the two middle-energy pieces; they are next.
- Found (caveat for the final comparison): one operator's coefficient is only defined once the set of operators is fixed, because the Schrödinger equation lets one trade an operator for others. My derivation uses the same identities as the paper, so a term-by-term comparison is meaningful. The planned second scheme will have to compare a combination or expectation values instead.
- Found (minor): one sentence of the paper (line 952) calls a term "spin-dependent" that its own definition calls spin-independent. A typo with no effect on any number.
- Next: step 2, the middle-energy "triple retardation" piece (one-loop integrals in d dimensions); then the seagull piece, the assembly and comparison with the paper's final formula, and a second scheme. Claim P-007 (derived, exploratory). The setup phase is not complete: X1 continues, and C1, C4a and C8 are queued.
- Status: in progress

## 2026-12-13 06:58 UTC — X1 Independent derivation of E_exch's three-body contact term (run 1, continued)
- Did: step 2 of 5, the middle-energy "triple retardation" piece (H₁), with the same engine plus one-loop integrals in d dimensions. Tests check the integral formula against a known value and numerical integration.
- Found: all three of its nucleus-dependent coefficients agree exactly with the paper (lines 675–678). Its small-photon-momentum limit matches step 1 term by term, so the divergences of the two regions cancel as they should.
- Found (my own slip, fixed): my first version took the photon from one electron only. That changed one coefficient (b3, not part of the target) by (2/15)(1/ε − 2 ln q − 2 ln 2 − 3). The paper, and my step 1, symmetrize over the two electrons; with that, the coefficient agrees. This is now built in and written up in NOTES.md.
- Found: steps 1 and 2 leave a 1/ε pole of −8/9 in the target's combination, so the last piece (H₄, the "seagull" diagram) must supply +8/9. That is a built-in check for step 3.
- Did (groundwork for step 3): the seagull integrals have a new denominator, 1/(k₁ + k₂). I split each into a standard integral plus a finite remainder that SymPy integrates exactly; numerical integration agrees to about 13 digits.
- Found: applied to the paper's own reduced seagull expression (lines 954–961), this reproduces the paper's nucleus-dependent seagull coefficients exactly (lines 966–970), pole +8/9 included. This checks the paper's integration, not yet its reduction from the diagrams; that reduction is what step 3 still has to derive. Claim P-009.
- Found (to settle in step 3): reducing the seagull's potential term directly gives an extra term with one derivative of the nuclear potential, which the paper's expression does not show. It cannot touch the target (wrong structure), but step 3 must find out where it goes.
- Next: step 3, derive the seagull piece from its three time orderings (extend the engine to two photons), then the assembly and the comparison with the paper's −193/165, then a second scheme. Claims P-008 and P-009 (derived, exploratory). The setup phase is not complete: X1 continues, and C1, C4a and C8 are queued.
- Status: in progress

## 2026-12-13 08:42 UTC — X1 Independent derivation of E_exch's three-body contact term (run 3, done)
- Did: step 5 of 5, the second scheme. Steps 1–4 tamed the infinities the way the 2020 paper does, by computing in 3 − 2ε dimensions ("dimensional regularization"). This run redid the calculation in ordinary 3 dimensions, with a sharp cut on the photon momentum between the low-energy and middle-energy parts. It reuses the formulas derived in steps 1–3, but none of the dimensional-regularization tools. The infinite parts are exact. The finite constants are computed numerically to 40 and 60 digits and then matched to exact forms a + b ln 2. Script: helium/derivation/a7-nonradiative/x1/cutoff_scheme.py; notes in NOTES.md section 5e.
- Found: the cut drops out exactly, as it must, and the result is the same as before: (88/45) Z δ³(r)/r (−193/165 + ln(2λ) + ln α + γ + ln r), exactly the 2020 paper's term. The "2" inside ln(2λ) comes out of the 3-dimensional seagull integrals on their own; the first scheme got it from its conventions. Each middle-energy part also agrees separately with the first scheme, after the predicted conversion. Claim P-013 (derived, exploratory).
- Found (limits): both schemes use the same diagrams and operator algebra, so a mistake there would show in both. A blind re-derivation or a different gauge would test that part. This run says nothing new about the possible missing b3 term (P-012): that term is finite, so it is the same in both schemes.
- So: A2 had marked this term's constant as protected by no check, and found that shifting it by −1.18 would produce the whole helium anomaly, with the right pattern for 2³S and 2³P. The constant now comes out exactly as published, in two schemes. That makes an error in this coefficient's derivation an unlikely cause of the anomaly, within the limits above. This is exploratory; a blind checker and an expert are still needed.
- Check: a fresh helper agent reviewed the new script cold and integrated every piece with its own code and its own handling of the cut regions. It reproduced every number (log coefficients to 4e-6, constants to 1e-9 or better) and found no error. I fixed its three small points: a precision artifact in one subtraction, a missing assertion, and wording that overstated what is exact. All tests pass (177 before the fixes; the step-5 tests again after).
- Next: X1 is done. Proposals for the owner: X1c, a blind checker that re-derives the seagull part and the assembly; a code check that no other diagram feeds this term; the two-body part of the seagull, to settle P-012; and the middle-energy part in Feynman gauge. Still queued: C0c, R2c, C1, C4a and C8, so the setup phase is not complete.
- Status: done

## 2026-12-13 09:06 UTC — C0c Blind re-assembly of PYP21 Table 5
- Did: as the checker, I recomputed every entry of the 2021 paper's α⁷ table (Table 5) with my own code, from the paper's printed formulas and tables, in certified interval arithmetic. I did not open C0's code, notes, claim or tests. I committed and pushed that work (8e37e99), and only then opened C0's output and compared the two with a script. Report: helium/checks/c0c/REPORT.md.
- Found: the table comes out only with the same three changes C0 found. The He⁺ constant's sign must be flipped, a 1/π must be restored in the derivation paper's He⁺ vacuum-polarization formula, and the spin-dependent second-order rows of Tables 2–3 must be counted twice. Then 21 of 26 entries match; 5 are off by less than one unit in the last digit (cut off instead of rounded); none differ.
- Found: the answer to the task's question is yes, all of those rows, for both states. Counting them once, or doubling only some of them, does not fit.
- Found: C0's numbers are confirmed. All 78 compared values (26 entries in 3 readings) agree to 8 × 10⁻⁸, with the same verdict for each.
- Found (new): two side scripts check the rows' printed factors against the paper's own formula. The formula already counts one group of rows (the spin–spin ones) twice, so the open factor of 2 concerns only the other rows. If the table is the side in error, the 2³S and 2³P levels move by 0.55 and 5.1 kHz, not the 0.7 and 5.5 kHz in C0's entry. That is about 0.1% of the 477 kHz anomaly. The paper alone cannot tell whether the table or the printed rows are wrong. Claim P-014 (derived).
- Limits: C0's journal entry, which I read first as every session must, named its findings. Both checks used the same arXiv versions and transcriptions.
- Next: R2c, the blind re-run of the H-B analysis (`tools/agent_preflight.py` picks it). C1, C4a and C8 are still queued, so the setup phase is not complete. For the humans: whether P-005 can move to `reproduced` (I did not open it); whether and when to write to the authors about the factor of 2; C8 should confirm the β sign and the 1/π against an independent hydrogen reference.
- Status: done

## 2026-12-13 09:33 UTC — R2c Blind re-run of the H-B analysis
- Did: as the checker, I re-ran the H-B analysis plan (A3) with my own code. The analysis extrapolates published high-charge calculations down to helium and compares them with the published helium theory. I used only the plan, the two papers' LaTeX sources (which agree with the plan's formulas) and the checked data files. I committed and pushed my code and results (860d766) before opening anything of R2's, then compared the two with a script. Exploratory (D-002). Report: helium/allorder-crosscheck/check-r2/REPORT.md.
- Found: my blind run gives the same outcome as R2, O3: a hint, no claim. For all three states (2³S₁, 2³P₀, 2³P₂) the extrapolation lies below the helium theory value, by 0.23 to 0.25 in the plan's units. That is about twice the shift the 9σ anomaly would need. With error bars of 0.21 to 0.24, it is "in between" no deviation and a clear one, and still compatible with the anomaly's size.
- Found: R2 is reproduced exactly. All 581 numbers in R2's results file agree with mine to 25 digits, and all 97 verdicts and labels are identical. So are 73 more numbers and 9 more labels in R2's text output: gates, side analyses X4–X6, and the Wichmann–Kroll check. There was no difference to resolve.
- Found (worth knowing when reading O3): the verdict is "in between" mainly because of the plan's model-uncertainty rule. That rule is twice the change from a straight-line fit to a quadratic fit, and the straight line fits the data poorly. It makes up 75–84% of the error bar. Without it the deviations would be 4.5–6.7 times their error bars. The plan fixed this rule in advance, so it stands for R2. Whether to keep it is a question for the humans before registration.
- Limits: R2's commit messages, visible in the git log at the start, name "outcome O3"; no R2 number was seen. The plan prints the design numbers. I read the last four journal entries and skipped R2's own entry on purpose, because it quotes R2's numbers. I never opened R2's notes, code, tests or claim P-006.
- Next: C1 (`tools/agent_preflight.py` picks it). C1, C4a and C8 are still queued, so the setup phase is not complete. For the humans: whether P-006 can move to `reproduced` (I did not open it, as in C0c); the model-uncertainty rule above. My result is claim P-015 (derived, exploratory).
- Status: done
