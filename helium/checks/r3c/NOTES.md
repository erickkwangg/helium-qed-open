# R3c — blind check of the W2 lower orders: notes

Checker task R3c (helium/TASKS.md). Model: Claude Opus 5.5 (`claude-opus-5-5`), effort max, GitHub Actions.
Every number here is an **estimate** (double-precision quadrature on variational wave functions), with
*u* from the basis-size rule of PREREGISTRATION.md section 2 unless stated otherwise.

## 0. Blindness

Run 1 (2026-12-16) did not open `helium/w2/`, `tests/test_w2_*.py`, R3's entry in TASKS.md, R3's journal
entries, the claim rows that cite R3 (P-071, P-072, P-077 to P-109; P-073 to P-076 do not cite R3 and
were not read either), R3's transcripts, or the `notes` of R3's rows in `runs/log.jsonl`. It used the
shared S7 to S9 code (`helium/wavefunctions/integrals.py`, `solver.py`, `rayleigh.py`) and nothing else
from `helium/wavefunctions/`: the H3/H5 modules there (`quadrature.py`, `hessian.py`, `states.py`) were
not used, so the quadrature and the operator code below are a separate code path. It did not open the
S3b transcription of P06 (`reference_values.yaml`, `helium/targets/lead/`), because R3c must
re-transcribe P06 Table II blind later.

What I have seen: the P06 paper itself, including its Table II, because the formulas are in it.
No comparison with a published or lead value has been made by script in run 1.

**Breach, run 1.** To find where to append my claim, I printed the last lines of CLAIMS.md with `tail`.
That showed the beginning of rows P-107 and P-108, which give the lead's values of E_i of PYP16's
α⁶m²/M correction and of the mα⁶ recoil row of 2³S, and the first words of P-109. My numbers for
those two quantities, when R3c gets to them, are therefore **not blind**; the comparison table must say
so, or a different checker must do those two. (Lesson: append to the ledger with a script that does
not print it.)

**Breach 2, run 1.** Checking the journal's format, I printed the last lines of JOURNAL.md, which are R3's
closing entry (run 21). I saw no number, but I read that the lead's row for E_iii (part of PYP16's
α⁶m²/M correction, worth 0.07 kHz) carries the word "disagree", and that two questions about PYP16 are
open in the lead's work: "the sign of one term, and a factor π in two operators". When R3c reaches E_iii
and PYP16's operators, that knowledge can bias where I look; the table must say so. Nothing else was seen.

**Breach 3, run 2 (2026-12-16, about 18:00 UTC).** CLAUDE.md says to read the last few journal
entries first. I printed the last 12,000 characters of JOURNAL.md without first listing the headings,
as R3c's blind rule asks. They held the end of R3's run-20 entry and all of its run-21 entry, with the
lead's numbers: the mα⁶ total of 2³S, the mα⁵ total, ln k₀, the two recoil rows (each with its u), and
the counts of rows that "agree" (27 of 29; E_iii "disagree"; an old E'_A row "in between").
**Breach 4, run 2, a minute later.** A `grep` over helium/TASKS.md whose pattern matched "R3c" also
printed lines of R3's own entry: among them two trial numbers of the lead for E_ii and E_iii, the u of
the lead's ln k₀, the U and the difference of its E_i comparison, the size of the six smaller parts of
the mα⁶ recoil row, and that the lead's one-term E'_A cross-check row was "in between" with a u too
small by a factor 1.35. Consequence: from run 2 on, my comparisons of the mα⁶ total, the mα⁵ total,
ln k₀, the two recoil rows, E_ii, E_iii and E_i with the lead are **not blind**; the final table must
say so. My own numbers do not depend on them: none of these is an input to any code here, and no rule
below uses them. (Lesson: list the headings with `grep -n '^## '` and print only chosen line ranges.)
**Breach 5, run 3 (2026-12-16, 19:04 UTC).** I repeated breach 3: following CLAUDE.md's first step, I printed
the last 20,000 characters of JOURNAL.md before listing its headings. They held R3's run-20 and run-21
entries in full: the quantities of breaches 1 and 3 again (the lead's E_i with its u, the two recoil rows,
the mα⁶ and mα⁵ totals, ln k₀, the row counts), and no quantity I had not seen before. The rest of run 3
printed only R3c's and R3d's task entries, the claims ledger's header and P-110, and my own files.
**Breach 6, run 4 (2026-12-16, about 20:06 UTC).** The same slip a third time: following CLAUDE.md's first
step, I printed the last 120 lines of JOURNAL.md before listing its headings. They held R3's run-21 entry and
its correction, with the quantities of breaches 3 and 5 (the mα⁶ and mα⁵ totals with their u, ln k₀ with its u,
the two recoil rows, the row counts, the size of E_iii) and nothing I had not seen before.
**Breach 7, run 4, a minute later.** To find my own claim row I ran `grep -n "R3c" CLAIMS.md`, which also
matched the lead's rows that name R3c, and printed the first 600 characters of each. New to me:
(a) P-072: the method of the lead's ln k₀ (a pseudostate sum over a ³P° Hylleraas basis with a geometric
ladder of exponents, weights from the matrix elements of p1 + p2) and its two validations (hydrogen 1s;
two electrons without repulsion), and that its mα⁵ assembly gives PYP21's printed total when the
published ln k₀ is put in; (b) P-094: the lead's E_vii of PYP16's α⁶m²/M correction, with its u, in units
and in kHz, against PYP16 Table 3, "agree"; (c) P-103: the lead's E_iii with its u, the value PYP16 prints,
and their difference with U (it was already "disagree" to me from breach 2; now I know the numbers);
(d) P-109: the row counts again, and that the lead's E'_A row is P-091 and "agrees" (no number of it).
Consequence: my later E_vii and E_iii are **not blind**, and my ln k₀ should use a different method
anyway (R3c's "Do" asks for the photon-energy integral). No code or rule of mine uses any of it.
(Lesson, again: to find a row of one's own, grep for its ID, `grep -n '^| P-110'`.)

**Run 5 (2026-12-16, from 21:18 UTC): the journal's end was read safely.** I printed the last 12,000 characters
of JOURNAL.md; they held only R3c's own entries (runs 1 to 4). Then only the headings of TASKS.md and R3c's entry.
**Breach 8, run 5 (about 21:19 UTC).** The run's instructions said the last CI run failed in two tests of the
lead's file `tests/test_w2_recoil_e6_vi_rows.py`. To see whether they fail here without opening the file, I ran
it with `pytest -v --tb=no -rN`. That prints no message or number, but it printed the names of its eight tests,
and names carry content. New to me: the lead's E_v and E_vi of PYP16's α⁶m²/M correction cancel to about two
per cent of each other (`test_e_v_and_e_vi_cancel_to_two_per_cent`); its mα⁴ recoil row is formed as a
"delta_m E4" term in MHz; its stored part uses 33 stored operators; and a diagnostic row outside its rule says
that "the new pieces have stopped moving". Reading the CI log for the failing shard, I printed only its summary
lines and its list of test files (names such as `test_w2_ea_third.py`, `test_w2_recoil_y_slow.py`; no content).
Consequence: my later E_v and E_vi are **not blind** as to their relative size. No code or rule of mine uses
any of it. (Lesson: to test a file one may not read, print only the counts, `pytest -q --tb=no -rN`.)

**Run 7 (2026-12-16, from 23:12 UTC): no new breach.** The end of the journal held only R3c's entries. The run's instructions named the two failing tests of the lead's file `tests/test_w2_recoil_e6_vi_rows.py`; both names were known to me from breach 8. To find the cause of that CI failure I ran the lead's file after other files, each time with `pytest -q --tb=no -rN` and printing only the final counts (the progress dots show no name). I opened no lead file; the cause was a precision setting left behind by `tests/test_h4_ee.py` (task H4), which I may read.

**Run 8 (2026-12-17, from 00:12 UTC): no new breach.** The end of the journal held only R3c's entries (runs 2 to 7). I printed only the headings of TASKS.md and R3c's entry, and of CLAIMS.md only its header and my own row (`grep -n '^| P-110'`). No lead file was opened, and the CI run my instructions named had passed.

**Run 9 (2026-12-17, from 01:19 UTC): no new breach.** The end of the journal held only R3c's entries (runs 1 to 8). I printed only the headings of TASKS.md and R3c's entry (with R3d's, which may be read), and of CLAIMS.md only its header and my own row. The fast tests ran with `-q --tb=no -rN` (counts only). No lead file was opened, and the CI run my instructions named had passed.

**Run 10 (2026-12-17, from 02:26 UTC): no new breach.** The end of the journal held only R3c's entries (runs 3 to 9). I printed only the headings of TASKS.md and R3c's entry, and of CLAIMS.md its header, the list of claim IDs (the ID column only) and my own row. The fast tests passed, so they printed only dots and counts. A grep of P06's LaTeX source for H_D also printed P06's Table II row for E_D: a published value, which I had transcribed blind in run 2; nothing of the lead's. No lead file was opened, and the CI run my instructions named had passed.

**Run 11 (2026-12-17, from 03:10 UTC): no new breach.** The end of the journal held only R3c's entries (runs 1 to 10). I printed only the headings of TASKS.md and R3c's entry; CLAIMS.md was not opened (no claim changed). The fast tests printed only dots and counts. No lead file was opened, and the CI run my instructions named had passed.

**Run 12 (2026-12-17, from 04:09 UTC): no new breach.** I listed the journal's headings first and printed only R3c's entries (runs 1 to 11). One grep of TASKS.md (pattern `^## \|^### \|R3c`) could have matched lines of R3's entry that name R3c; its output was too long and only its first 2 KB were shown, the headings down to R3's own heading (line 593), and I did not open the rest, which the tool saved to a file. Then only R3c's and R3d's entries. CLAIMS.md was not opened (no claim changed). The fast tests printed only dots and counts. No lead file was opened, and the CI run my instructions named had passed.

**Run 13 (2026-12-17, from 05:03 UTC): no new breach.** I listed the journal's headings first and printed only R3c's entries (runs 1 to 12). Of TASKS.md I printed the headings and then lines 828 on (R3c's entry; the first print, to line 842, would also have shown R3d's, which may be read, but the tool saved it to a file and showed only R3c's first 2 KB). Of CLAIMS.md: its first 30 lines cut at 300 characters (the header and the first three target rows, T-001 to T-003, without values of the lead) and my own row P-110. To learn the row layout of P06's Table II for the total, I printed my own transcription (`p06_table2_r3c.yaml`) with every number masked, so no published value was shown in this run. The fast tests printed only dots and counts. No lead file was opened, and the CI run my instructions named had passed.

**Run 14 (2026-12-17, from 06:17 UTC): no new breach.** I printed the last 80 lines of JOURNAL.md before listing its headings (the slip of breaches 3, 5 and 6); they held only R3c's own entries (runs 10 to 13). Of TASKS.md I printed the headings and lines 828 to 842 (R3c's and R3d's entries; the tool saved them to a file, which I read). Of CLAIMS.md only my own row P-110 (`grep -n '^| P-110'`). The fast tests ran with `-q --tb=no -rN` (dots and counts only), with a JUnit file kept outside the repository in case a failure had to be found. No lead file was opened, and the CI run my instructions named had passed.

**Run 15 (2026-12-17, from 07:04 UTC): no new breach.** I printed the last 15,000 characters of JOURNAL.md before listing its headings (the slip of breaches 3, 5 and 6 again); they held only R3c's own entries (runs 9 to 14). Of TASKS.md: one grep whose pattern also matched "R3c" was too long, and the tool showed only its first 2 KB (the headings down to R3's own heading, line 593) and saved the rest to a file I did not open; then the headings, and R3c's entry (lines 828 to 835). CLAIMS.md was not opened. Seen outside the lead's work: a grep of PPY17's source printed eight α⁵ rows of its tables (published values), and an arXiv title search listed titles of Bethe-log papers, among them one on helium (arXiv:1903.08802), which I did not open. One more thing a reader should know: my training memory holds a published value of helium 2³S's ln k₀ to about four digits. I did not look it up, and no rule or code here uses it; but my later comparison of ln k₀ with the published value cannot be called blind in the strict sense. No lead file was opened, and the CI run my instructions named had passed.

**Run 16 (2026-12-17, from 08:01 UTC): one small breach (breach 9).** I listed the journal's headings first and then printed lines 2236 to the
end (R3c's own entries, runs 6 to 15). Of TASKS.md I printed the headings and then lines 828 to 835 (R3c's entry only; the tool
saved it to a file, which I read). Of CLAIMS.md: its first 25 lines (the header, no claim row), the IDs of the last five rows
(`grep -o`, IDs only: P-106 to P-110) and my own row P-110. I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast
set ran them with `-q` (dots and counts only). Sources read: PPY17 v4 (H⁽⁵⁾ again), PYP16 v1 (eq. labels `07`, `47` to `67`, `Ei`
to the start of `Ev`), CODATA 2006 (arXiv:0801.0028v1) and Eides et al. (arXiv:hep-ph/0002158), only the displays cited in 7a.
The check of 7a is not blind to the question named in breach 2 (that "a factor π in PYP16" was open for the lead); the check
itself uses only those sources. Breach 9: at 08:51 UTC, checking my journal heading with `grep -n "run 16)" JOURNAL.md`, I
printed the heading of R3's run-16 entry and one line from inside an R3 entry: "5. The hydrogen formula from CODATA 2010 is still my
transcription alone (run 16)." No number. New to me: the lead takes some hydrogen formula from CODATA 2010. My check of 7a uses
CODATA 2006 and was pushed before (b4a93c8, 08:16 UTC). Lesson: grep JOURNAL.md only for R3c headings.

**Run 17 (2026-12-17, from 08:55 UTC): no new breach.** I listed the journal's last 15 headings (`grep -n '^## '`, all R3c's)
and printed lines 2339 to the end (R3c's entries, runs 11 to 16). Of TASKS.md I printed the headings (with the "Tags" and "Status
values" lines) and then lines 828 to 835 (R3c's entry only; the tool saved it to a file, whose end I read). Of CLAIMS.md: its first
20 lines (the header, no claim row), the IDs of the last three rows (`grep -o`: P-109 to P-111), the first 60 characters of rows
P-110 and P-111, then those two rows (mine). I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast set ran them with
`-q`. No paper was read in this run.

**Run 18 (2026-12-17, from 09:35 UTC): no new breach.** I listed the journal's headings first and printed only lines 2142 to the
end (R3c's own entries, runs 1 to 17). Of TASKS.md I printed the headings and then lines 828 to 835 (R3c's entry only; the tool
saved it to a file, which I read). Of CLAIMS.md: its first 20 lines (the header, no claim row), the IDs of the last five rows and
my own row P-112. To find PYP21's arXiv ID I ran `grep -rl "042809"` (file names only), then printed the matching lines of
`helium/targets/` and `helium/approaches/` only: the source list's PYP21 row and one line of `helium/targets/lead/transcribe.py`
(PYP21's arXiv ID and DOI; no number). I then read the source list `helium/targets/SOURCES.md` (setup task S2, no lead number; it
shows PYP21's published total and the measured value, which define the anomaly and were known). Printing PYP21's sixth table
with every digit masked still shows the sign and the number of digits of each entry. I opened no file of `helium/w2/` or
`tests/test_w2_*.py`; the fast set ran with `-q --tb=no -rN` (dots and counts only). Papers read in this run: PYP21 v2 (eq. labels
`04`, `05`, its sixth table's layout), PPY17 v4 (the E^(4,1) display, H⁽⁴⁾, δ_M H⁽⁴⁾, δ_M H⁽⁵⁾), YP10 v2 (eq. labels `e1`, `e2`,
`E51`, `E511`, `be4`).

**Run 19 (2026-12-17, from 10:24 UTC): no new breach.** I listed the journal's last 15 headings (all R3c's) and printed lines 2378
to the end (R3c's entries, runs 13 to 18). Of TASKS.md I printed the headings, then `sed -n 828,842p` (R3c's entry and R3d's, which
names no lead number; the tool saved it to a file and showed its first 2 KB, R3c's start), then the end of R3c's entry, and later
`grep -n "^- Status: in progress"` (two status lines, R3c's and H2's; no number). I did not open CLAIMS.md. I opened no file of
`helium/w2/` or `tests/test_w2_*.py`; the fast set ran them with `-q`, and I read only its counts. Papers read in this run: YP10
v2 (eq. labels `MP`, `H4`, `fsrec`, `E5log`, `E5nlog`, `Q`, `rcube`, `bethe`, `E51`, `E511`, the next display, `be2` to `be4`, and
the start of its 1/r³ appendix) and EGS = arXiv:hep-ph/0002158v1 (Table VIII, the S-state α(Zα)⁴ total display after `pol3lamb`,
`diracslope`, `totrecza5lamb`).

**Run 20 (2026-12-17, from 11:28 UTC): no new breach.** I listed the journal's last 15 headings (all R3c's) and printed lines
2378 to the end (R3c's entries, runs 13 to 19). Of TASKS.md I printed the headings, then `sed -n 828,835p` (R3c's entry only;
the tool saved it to a file and showed its first 2 KB), then the end of R3c's entry. Of CLAIMS.md I printed only the claim IDs
(`grep -o`, the highest is my P-113), the count of lines naming R3c, my own rows P-110 to P-113 (first 400 characters) and the
file's header. I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast set ran them with `-q`, and I read only its
counts. No paper was read in this run.

**Run 21 (2026-12-17, from 12:30 UTC): one breach (breach 10).** I listed the journal's last 15 headings (all R3c's) and printed
lines 2417 to the end (R3c's entries, runs 15 to 20). Of TASKS.md I printed the headings, then `sed -n 814,843p` (the tool saved it
to a file and showed its first 2 KB: R3a's entry and the start of R3b's, which name no number of the lead's), then the end of R3c's
entry (from run 18 on). Of CLAIMS.md: the IDs of the last three rows (`grep -o`), its first 12 lines (the header, no claim row), the
header rows of its two tables, and my own row P-113. I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast set ran
them with `-q --tb=no -rN`, and I read only its counts. **Breach 10**, at about 12:42 UTC: reading PYP16 v1
(arXiv:1610.04060v1) to plan E_i to E_vii, I ran `grep -n` over its source with a pattern that matched `vii`, and the output ended
with one row of a table near the end of the source (line 2016): the E_vii row, two numbers. That is a published value, so my later
comparison of E_vii with PYP16 is not blind (it was already not blind to the lead's E_vii and its agreement with PYP16, breach 7).
I then estimated in my head the size of two terms of E_vii from my inputs and noticed that they did not match the printed size; I
stopped there and did not pursue it. Consequences: E_vii is not formed in this run; when it is, its formula and units must be fixed
from the paper's definitions and text (eq. labels `10`, `55` to `58`, `Evii`) in a note pushed first, and the comparison table must
say that I saw the published row, and my mismatch of sizes, before computing. Lesson: grep papers through `grep -v '&'`, which
drops table rows.

**Run 22 (2026-12-17, from 13:40 UTC): no new breach.** I listed the journal's last 15 headings (all R3c's) and printed lines
2417 to the end (R3c's entries, runs 15 to 21). Of TASKS.md: a grep whose pattern also matched "R3c" was too long, and the tool
showed only its first 2 KB (the headings down to R3's own heading, line 593) and saved the rest to a file I did not open; then the
`### ` headings; then `sed -n 828,842p` (also saved to a file, which I did not open; the tool showed its first 2 KB, R3c's start);
then R3c's entry, lines 828 to 835, in parts. Of CLAIMS.md: the IDs of the last three rows (`grep -o`), my own row P-114, and its
first 12 lines (the header, no claim row). I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast set ran them with
`-q --tb=no -rN` (counts only). Papers read in this run: PYP16 v1 (sections "Notations" and "NRQED approach", eq. labels `47` to
`58`, section "Final formula"; a list of its `\label` lines through `grep -v '&'`, which also showed the introduction's measured
2³S–2³P centroid; the captions of its two operator tables with every digit masked; the first column of those two tables only,
`cut -d'&' -f1`), and CODATA 2006 (arXiv:0801.0028v1: its statements on the reduced-mass factor of the self-energy, vacuum-
polarization and two-photon terms, and eq. label `eq:b40`). No published or lead value of any quantity computed here was seen.
One near miss: a `ps` listing filtered on `dq_pol.py` also matched a pytest shard whose command line holds my
`tests/test_r3c_dq_pol.py`, and printed that command line's last three arguments: three test file names, two of them the lead's
(`test_w2_recoil_e6_vi_ops.py`, `test_w2_recoil_y2.py`). Names only, no content; that the lead has files for E_vi's operators
was known from breach 8.

**Run 23 (2026-12-17, from 14:28 UTC): no new breach; one slip without content.** I printed the journal's last 120 lines (R3c's
entries, runs 18 to 22). Of TASKS.md: `grep -n "R3c"` was too long; the tool showed its first 2 KB and saved the rest to a file I
did not open. That preview held three lines of R3's entry: 596 (the owner's note on the models and the `fable` tag), 598 (R3's
"Done when") and 606 (one line saying R3c was added). No number and no result of the lead's; I record it as a slip. Then the `### `
headings and R3c's entry, lines 828 to 842, and the part of line 831 from "Run 20" on. Of CLAIMS.md: its first 12 lines (the header,
no claim row); the IDs of rows that mention R3c (`cut -c1-12`: P-072, P-094, P-103, P-109 and mine; IDs only); the first 200
characters of my own rows P-110 to P-116, and P-116 in full. I opened no file of `helium/w2/` or `tests/test_w2_*.py`; the fast
set ran them with `-q --tb=no -rN` (counts only). PYP16 v1 read in this run: its `\label` names with line numbers only; its
section and table line numbers; eq. labels `79` to `86`, the section "Final formula"; the operator column of table `oprsQ2`
(`cut -d'&' -f1`: the caption, the operators and the row names E⁽⁴⁾, δ_M E, δ_M E⁽⁴⁾, no number); and the subsection "Recoil
correction for hydrogenic limit" (eq. labels `D17` to `D32`, closed forms for hydrogen; a grep for decimals there found none).
No published or lead value of any quantity computed here was seen.

**Run 24 (2026-12-17, from 15:05 UTC): no new breach; one slip without content.** I printed the journal's last 15 000 characters
(R3c's entries, runs 19 to 23). Of TASKS.md: the `## ` and `### ` headings; then, by mistake, `sed -n 593,600p` (R3's lines) with
R3c's lines 814 to 842 in the same command. The output was too long; the tool showed its first 2 KB and saved the rest to a file I
did not open. That preview held R3's lines 593 to 595: its heading, its status line (closed by the lead in run 21; the run IDs of
runs 1 to 21) and its prerequisites (S4, S8). No number and no result of the lead's; I record it as a slip. Then the lengths and
first 150 characters of lines 828 to 835 (R3c's), R3c's lines 832 to 834 in full, and the first 6000 and last 9000 characters of
line 831 (R3c's notes). Of CLAIMS.md: `cat | head -60` was too long; the tool showed its first 2 KB (the title, the status and
evidence tables, and the header and row of target T-001, the 9σ gap, which I do not compute) and saved the rest to a file I did not
open; then my own row P-117 and the IDs of the last three rows. I opened no file of `helium/w2/` or `tests/test_w2_*.py`. PYP16 v1
read in this run: a `grep -n` for eight `\label` names and the `table` environments' first and last lines (line numbers and the
label lines only), then lines 125 to 150 (eq. labels `09`, `10`), 600 to 640 (`47` to `52`) and 860 to 900 (section "Final
formula" from `Ei` to the start of `Ev`). No published or lead value of any quantity computed here was seen.

**Run 25 (2026-12-17, from 16:04 UTC): no breach; one slip without content.** I printed the journal's last 15 000 characters (R3c's
entries, runs 20 to 24); of TASKS.md the `## ` and `### ` headings, R3c's lines 828 to 836 (line 836 is R3d's heading, which may be
read) and the start and end of R3c's lines; of CLAIMS.md the title and status table (lines 1 to 12), the ID, evidence and status
columns of rows P-110 to P-119 (all R3c's), my row P-118 and the first 60 characters of the last rows. The slip: to find the test
files that use `ed_sing.py`, `grep -l ed_sing tests/*.py` listed, by a substring match, the lead's `tests/test_w2_recoil_e6_i.py`
(its name only), and I started pytest on the list. I stopped it about 6 seconds after it started (R3c's first file alone takes
about a minute) and deleted its log unread; then ran R3c's files alone. No content of the lead's file was seen. Sections 8bb's and the
journal's "no slip" were written before this; the task entry says it. No published or lead value of any quantity was seen.
Run 26: no breach and no slip. I printed only R3c's own task entry (its offsets found by a script), my claim rows P-119 and P-120 (by their IDs), the first 12 lines of CLAIMS.md (its header and status table) and the last journal entries (all R3c's). The fast test set ran with --tb=no (no failure, so nothing of the lead's files was printed).
Run 27: no breach and no slip. I printed the journal's last headings and R3c's entries (runs 21 to 26), of TASKS.md the headings and R3c's entry (lines 828 to 836, line 836 being R3d's heading), of CLAIMS.md its first 22 lines (header, statuses, evidence rules), the IDs of its last three rows, a count of the word "refuted" (2, no content) and my rows P-119 and P-120 by ID. Process listings printed only the first 60 characters of the pytest shards' command lines (no file name) and one test subprocess of task N1. The fast test set ran with --tb=no.
**Run 28 (2026-12-17, from 19:04 UTC): one breach, for E_iv.** At about 19:19:30 UTC, looking for the tests that import
`eiv_row.py`, I ran `grep -n eiv_row tests/*.py`. The glob took in the lead's `tests/test_w2_r3.py`, and grep printed three of
its lines (238 to 240): assertions on the lead's committed table row for E_iv of PYP16's α⁶m²/M correction, holding the lead's
value and u, a second value and u (by the column order, the published one), their difference and the verdict "agree". I do not
repeat the numbers here. So **my check of E_iv (eq. label `Eiv`) can no longer be blind in this task**: E_iv cannot count as
blindly reproduced by R3c, and its comparison must say so. Every formula and constant of rule DD-2 (`dd_sing.py`,
`dd_sing_store.py`, `dd_rule2.py` and their tests) was written before the slip (dd_rule2.py last edited 19:18:31, its tests
passing at 19:19:21) and committed unchanged in 8af5100 (pushed 19:19:52); section 8bk describes that code and adds nothing
to it. D_D enters E_iv only, so the other quantities are unaffected. A slip without content earlier in the run: reading why
CI's last full run failed, `gh run view --log` printed shard 0's list of test files, which names lead files
(`tests/test_w2_*.py`, names only). Otherwise I printed the journal's last entries (R3c's, runs 23 to 27), R3c's task entry
(by line number), and NOTES.md sections 5ai, 5aj and 8az to 8bj. From now on every grep over tests/ is limited to
`tests/test_r3c_*.py`.
**Run 29 (2026-12-17, from 20:20 UTC): no breach and no slip.** I printed the journal's last 12 000 characters (R3c's entries,
runs 25 to 28); of TASKS.md the `## ` and `### ` headings and R3c's lines 828 to 834 (a `sed` of lines 820 to 845 went to a saved
file I did not open; its preview showed R3b's entry, which may be read, and R3c's first lines), the start of R3c's notes line and
its part from run 24 on; of CLAIMS.md its first 12 lines, the IDs and task cells of rows P-110 to P-121 (all R3c's), my rows P-120
and P-121, and the first 200 characters of the last three rows (P-119 to P-121, mine); NOTES.md sections 7c, 8af, 8bg to 8bl and
this section's run-25 to run-28 entries. Every grep over tests/ was limited to `tests/test_r3c_*.py`. The fast test set ran with
`-q --tb=no` (dots and the summary line only). No published or lead value of any quantity was seen.

**Run 30 (2026-12-17, from 22:52 UTC): no breach and no slip.** I printed the journal's lines 2655 to 2766 (R3c's entries, runs 25
to 29, after listing the headings); of TASKS.md the `## ` and `### ` headings (a first grep whose pattern also matched "R3c" went
to a saved file I did not open; its preview showed headings only, up to R3's heading line) and R3c's own lines 830 to 835 (the
end of its notes, its blind rule, Do and Done when); of CLAIMS.md its first 30 lines (header, statuses, evidence rules and the first
300 characters of rows T-001 to T-003: the measured and theoretical ionization energies of T-001, which R3c does not compute, and no
number of T-002 or T-003) and my row P-122 by ID; PYP16's source lines 602 to 616, 660 to 725 and 864 to 878 (no number). Every grep
over tests/ was limited to R3c's files; the fast test set ran with `-q --tb=no`. No published or lead value of any quantity
computed here was seen.

**Run 31 (2026-12-17 23:56 UTC to 2026-12-18): one slip, no number.** A first `grep -n "R3c"` of TASKS.md went to a saved file
that I did not open, but its preview showed three lines of R3's entry (lines 596, 598 and 606: the owner's note on R3's model and
tags, R3's "Done when", and the line saying that R3c was added). They hold no number. Otherwise I printed: the journal's lines 2686
to 2785 (R3c's entries, runs 26 to 30, after listing the headings); of TASKS.md the `### ` headings and lines 828 to 842 (R3c's own
entry and R3d's, which may be read); of CLAIMS.md only my row P-123, by ID; PYP16's source lines 125 to 200 (definitions, `09` to
`07`), 600 to 618 and 683 to 725 (no number); and my own stored values E41(m), dH4(m) (MR4) and the keys of `ea_split.json`. Every
grep over tests/ was limited to R3c's files. The fast test set's log was read by its summary line and the IDs of failed tests only.
No published or lead value of any quantity was seen.

**Run 32 (2026-12-18 01:11 to 02:30 UTC): no breach, no slip.** I printed: the journal's last 12 000 characters (R3c's entries,
runs 28 to 31); of TASKS.md a grep of `^## `, `^### ` and `R3c` whose output went to a saved file that I did not open (its preview
showed only the headings of lines 8 to 593, ending with R3's heading line), the `### ` headings, and lines 828 to 835 (R3c's own
entry); of CLAIMS.md its first 30 lines cut to 300 characters (statuses, evidence rules, the start of the target rows T-001 to
T-003: no value of any quantity computed here), the task and status columns of my rows P-110 to P-123 by ID, and my row P-123;
my own NOTES sections 0, 8af, 8bu to 8bw and lines found by `grep rebuil`. Every grep over tests/ was limited to R3c's files; the
fast test set's logs were read by their summary lines. No published or lead value of any quantity was seen.

**Run 33 (2026-12-18 02:27 to 03:25 UTC): one slip, no number.** A grep of `R3c` over TASKS.md went to a saved file
that I did not open, but its 2 KB preview showed three lines of R3's entry (lines 596, 598 and 606: its owner note, its "Done
when", and the line adding R3c; the same three as run 31's slip): no number. To see why CI's shard 1 died, I printed the tail of
that job's log (the shard's file list, which names seven lead test files, and its progress dots), and ran `pytest --collect-only`
on the shard's 49 files, which imports those lead test files; the collected list went to a file in /tmp and I printed only its
items 169 to 178, all R3c's. No line of a lead file, no published or lead value of any quantity was seen. Otherwise I printed:
the journal's R3c entries of runs 25 to 32, TASKS.md's `^#` headings and lines 828 to 835 (R3c's entry; its notes from run 31
on), my NOTES sections 8bw and 8bx and the end of this section, my claim rows P-121 to P-123 (by ID), the count of `| P-` rows
and the first 12 characters of the rows P-120 and later (IDs only), and git logs of R3c's own files and of the shared solver.

**Run 34 (2026-12-18, from 03:21 UTC): one slip, no number; one slip, names only.** A grep of `R3c` over TASKS.md went to a
saved file that I did not open, but its preview showed three lines of R3's entry (596, 598 and 606: its owner note, its "Done
when" and the line adding R3c; the same three as in runs 31 and 33): no number. Listing test files whose names contain "row"
(`ls tests | grep -i row`) printed the names of four lead test files (`test_w2_recoil_e6_ii_iii_rows.py`, `..._iv_rows.py`,
`..._v_rows.py`, `..._vi_rows.py`): names only, no content; that the lead has such files was known (breach 8). Otherwise I
printed: the journal's last 80 lines before listing its headings (the slip of breaches 3, 5 and 6; they held only R3c's entries,
runs 29 to 33), then its last 8 headings (all R3c's); of TASKS.md the `## ` and `### ` headings, R3c's lines 828 to 835 cut to
3000 characters and the last 9000 characters of its notes line; of CLAIMS.md its first 12 lines cut to 400 characters (title,
statuses), the header rows of its two tables, the ID and runs columns of the rows that name R3c in their runs column (P-110 to
P-124, all mine), and my rows P-110 to P-125 by ID; this section in full (for step 2 of 8ch), and my sections 6, 8c, 8j, 8ae,
8af, 8ah, 8aq, 8br, 8bv and 8cd's end; my own output files; PREREGISTRATION.md sections 2, 4 and 6. The fast test set ran with
`-q` into files of which I read only progress and summary lines. No published or lead value of any quantity was seen.
Added at 03:54 UTC, after every number of mine was pushed (P-125 at 03:28): reading `helium/targets/SOURCES.md` part (b) to plan the comparisons printed K19's published ln k₀ of 2³S (my ln k₀ was pushed in run 17), and I printed the 2³S Subtotal, E_LG and Total rows of my own run-2 transcription of P06's Table II (seen already in run 1). These are the first published values seen in the comparison phase; the line above was written before them. No lead value was seen.

## 1. Source

P06 = K. Pachucki, Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122**v3** (LaTeX `h6hel.tex`,
dated 14 Nov 2007, fetched from https://arxiv.org/e-print/physics/0610122v3 on 2026-12-16).
Used: eq. label `03` (H^(4)), `07` (E^(6) as first plus second order), `08` (the operators of E_Q),
`11` (H'_A), the E_R1 and E_R2 formulas, and the E_sec formula for 2³S₁.

Reading notes:
- Eq. label `11` prints `-Z/4 r1/r1^3 . nabla_1` twice. I read the second as electron 2
  (`-Z/4 r2/r2^3 . nabla_2`): the operator must be symmetric, and the SymPy check of section 4 needs it.
- Table II is "contributions to ionization energy": each row is He(2³S) minus He⁺(1s), and the row
  `-E_Dirac(He+)` = Z⁶/16 = 4 is the m alpha^6 Dirac energy of He⁺(1s) with its sign changed.
  For E_R1 and E_R2 I therefore subtract the same formula for one electron in He⁺(1s), where
  pi <delta^3(r)> = Z³. This is my reading of "ionization energy"; it is stated so it can be checked.

## 2. Wave function and quadrature

- 2³S from the shared S8 solver (`solve_states.py`): single exponent pair (alpha, beta) = (5/2, 4/5),
  all a + b + c <= Omega, Omega = 8, 10, 12, 14, 16 (N = 165 to 969). Energies equal convergence.md.
- Quadrature (`ops.py`, my own design): measure 8 pi² r1 r2 r dr1 dr2 dr; outer R = max(r1, r2)
  (composite Gauss–Legendre, 20 panels to R = 62), q = min/max (panels refined geometrically to
  q = 1 - 2^-12, where the electrons can meet), inner t = ln r on [ln R(1-q), ln R(1+q)]; both orderings.
  'std' = 16 x 16 x 32 points per panel, 4.6 million points; 'fine' = 22 x 22 x 44.
- Cartesian gradient and Hessian by the chain rule from partials in (r1, r2, r), in the frame r1 on
  the z axis.
- Checks: against exact S7–S9 values, the std rule gives the norm, <1/r1>, <1/r12> and <T> to 1e-13
  (Omega <= 12; 1e-10 at Omega = 16, where double-precision cancellation in Psi sets in).
  std against fine at Omega = 8 and 12: E_Q changes by 2.2e-8 and 2.3e-8.
  Known answers (tests/test_r3c_ops.py): an exactly representable 1s2s triplet (Z = 2) gives
  <4 pi delta(r1)> = 18, <p1^4> = 46.5, <1/r1^2> = 4.5 and <T> = 2.5 to 1e-9 or better.
- delta-function terms (Q1, Q3, Q4 and Q6' = <4 pi p delta(r) p>) are one-dimensional integrals on the
  surfaces r1 = 0 and r = 0: Q4 = 16 pi² ∫ rho² g0'(rho)² d rho with g0(rho) = Psi(0, rho, rho), and
  Q6' = 16 pi² ∫ R² Psi_1(R, R, 0)² dR (for a triplet, grad_r Psi at r = 0 is Psi_1 R-hat).

## 3. E_Q (P06 eq. label `08`) for 2³S

Triplet: sigma1.sigma2 = 1; every term with delta^3(r) alone vanishes (Psi = 0 at r = 0), while
p delta^3(r) p does not. Each term is written out with its reading in `run_eq.py` (`assemble`). E^(4)
in the term (E² + 2E^(4))/(4r) is <H^(4)> of the same state, spin-independent part (the spin terms of
eq. label `03` vanish in first order for an S state): E^(4) = -(1/4)<p1^4> + (Z/4) Q1 - (1/2)<OO>.

Results (`collect.py` → `results_m6.json`; outputs `out/eq_single_*.json`), units m alpha^6 (E^(4): m alpha^4):

| Quantity | Omega 8 | 10 | 12 | 14 | 16 | value | u |
|---|---|---|---|---|---|---|---|
| E_Q | 13.052124467 | 13.052112154 | 13.052109800 | 13.052109243 | 13.052109094 | 13.0521091 | 3.2e-7 |
| E_R1 (He − He⁺) | | | | | | 3.6253977 | 6.6e-7 |
| E_R2 (He − He⁺) | | | | | | 0.032330749 | 6e-9 |
| −E_Dirac(He⁺ 1s) | | | | | | 4 | exact |
| E^(4)(He 2³S) | −2.1644803469 | −2.1644785325 | −2.1644781208 | −2.1644780174 | −2.1644779901 | −2.16447799 | 5.5e-8 |
| Q1 = <4 pi delta(r1)> | 16.5920756127 | 16.5920723293 | 16.5920715844 | 16.5920713960 | 16.5920713420 | 16.5920713 | 1.1e-7 |

u = 2 x (change from Omega 14 to 16) + |std − fine| at Omega 12. The successive changes of E_Q shrink
by factors 0.19, 0.24, 0.27, so a geometric tail would add about −5e-8, inside u.
These numbers were pushed in commit 633f6fd (2026-12-16 17:21:47 UTC) before any comparison.

## 4. E'_A (second order with H'_A): method, and why there is no value yet

Method (`run_ea.py`). I do not apply eq. label `11` itself. For a basis function phi_i,
b_i = <phi_i|H_A|psi> − <(H − E) phi_i | Q psi> with Q = −(Z/4)(1/r1 + 1/r2) + 1/(2r), all in hermitian
form (p⁴ as <lap phi|lap psi>, delta(r_a) as surface integrals, the Breit term symmetrized), and
E'_A = b^T (E S − H)'^{-1} b over the same triplet-S basis, with psi projected out by a bordered linear
system in 320-bit arb arithmetic. `derive_ha.py` (SymPy, generic function f of six coordinates) checks
that this Q turns H_A into P06's eq. label `11` up to terms that vanish for an eigenfunction, and that
the opposite sign of the 1/(2r) part does not (a control that can fail). Internal check: the first-order
<psi|H'_A|psi> from the same code equals E^(4) to 1e-6 at Omega = 8 (−2.1644794 against −2.1644803);
it must, since <psi|(H − E)Q|psi> = 0 for an eigenfunction.

Results so far (coarse quadrature, `out/ea_*.json`):

| Basis | N | E'_A | change | with 1e-13 relative noise on b |
|---|---|---|---|---|
| single, Omega 6 | 84 | −15.5190101 | | ±3e-10 |
| single, Omega 8 | 165 | −15.9092387 | −0.390 | |
| single, Omega 10 | 286 | −16.1520663 | −0.243 | up to 1.9e-4 |
| single, Omega 12 | 455 | −16.3170757 | −0.165 | −19.57 and −21.66 |
| ladder, Omega 8 | 460 | −64.76 | | −107.9 and −285.4 |
| ladder, Omega 10 | 581 | −48.65 | | |

The plain basis converges slowly (the response to H'_A psi behaves like ln r_a at a nucleus, which
polynomials times one exponential represent poorly). The "ladder" basis (extra exponent pairs (10, 4/5),
(40, 4/5), (160, 4/5), (640, 4/5) with Omega capped at 7, 6, 5, 4) gives unstable values; the noise test
shows why: the second-order sum amplifies rounding errors in b along the near-null directions of S, and
the sensitivity grows fast with basis size (3e-10 at Omega 6, 2e-4 at Omega 10 for 1e-13 noise). With b
in double precision, no basis rich enough to converge E'_A is usable. **No value of E'_A is claimed.**

Why the rounding matters so much here: for a basis function peaked at a nucleus (exponent kappa), the
hermitian form makes b_i the small remainder (order 1/kappa) of pieces of order 1 that cancel (the p⁴
term, the delta term and the Q term), so its relative rounding error grows with kappa. Errors that are
the same for every basis function (in psi, or in the quadrature rule) do not matter; errors that differ
from one basis function to the next are amplified along the near-null directions of S.

80-bit long double for b (`run_ea.py ... coarse_ld`): single Omega 10 gives −16.152 065 98, stable to
4e-10 under 1e-17 noise; the double-precision value (−16.152 066 27) was off by 3e-7. So extended
precision cures the plain basis at this size. The ladder basis in long double: see the table update
at the end of this section if it finished in run 1.

`p06form.py` (written at the end of run 1, not yet validated): h = H'_A psi from eq. label `11` directly,
with lap1 lap2 psi derived in SymPy from partials of psi up to fourth order, and b_i = ∫ phi_i h
(`run_ea.py ... <quad>_p06`). First check: <psi|h> = −2.164 476 3 at Omega 8, against E^(4) =
−2.164 480 3; the difference, 4e-6, is of the size expected from (H − E) psi ≠ 0 for a variational psi.

Last runs of run 1 (`out/ea_single_6_coarse_p06.json`, `out/ea_ladder_8_p06.json`), **not values**:

| Basis | b from | E'_A | with 1e-13 noise on b |
|---|---|---|---|
| single, Omega 6 | P06 form, double | −15.520 163 0 | ±2e-10 |
| single, Omega 6 | hermitian form, double | −15.519 010 1 | ±3e-10 |
| ladder, Omega 8 | P06 form, double | −17.183 475 5 | −169.0 and −160.5 |
| ladder, Omega 8 | hermitian form, **80-bit long double** | −17.186 681 9 | −17.186 684 0 and −17.186 684 7 (1e-17 noise) |

The last row (`out/ea_ladder_8_ld.json`, finished at 17:57 UTC) is the first stable number on a basis with
large exponents: long double removes the rounding problem of the hermitian form (the same basis in double
gave −64.8). It differs from the P06-form row by 3.2e-3, from the variational (H − E) psi terms, from the
P06 row's double rounding, or both. Best route for the next run: the hermitian form with b in long double,
on an Omega series of ladder bases (the run costs about 25 CPU minutes at Omega 8).

At Omega 6 the two forms differ by 1.2e-3, the size expected from (H − E) psi ≠ 0; the difference must
shrink as the basis grows. The ladder basis with the P06 form moves E'_A from −15.9 (plain basis,
Omega 8) to −17.18, so the large exponents carry the missing short-range part; but the noise test says
that the sum is still extremely sensitive to errors that differ between basis functions. With double
rounding (about 1e-16 per value, a thousand times below the test noise), a shift of order 0.1 cannot be
excluded from this run's data. I know the published value (P06 Table II, −17.189 809(10)), so I state
plainly: −17.18 is an unvalidated intermediate, not a result, and no rule for E'_A's value and u has
been fixed yet. The next run must fix that rule (bases, precision, what u is) before computing the
production points.

Plan for the next run, in order:
1. The explicit form of eq. label `11` as one function h = H'_A psi (needs lap1 lap2 psi, that is,
   partials of psi up to fourth order), then b_i = ∫ phi_i h. All the cancellation then sits inside
   h, which is computed once, so it no longer varies from one basis function to the next. For a
   variational psi this b differs from the hermitian one by terms in (H − E) psi (the SymPy identity
   of `derive_ha.py` gives them), which vanish as the basis grows; the difference is itself a check.
2. If that is not enough: b in extended precision (the 80-bit run below), or exact integrals (S7
   extended to r1^-2 and r12^-2 powers, finite only in the antisymmetrized combinations).
3. Then a ladder or multi-exponent basis, an Omega series, and u by the rule.

## 4b. Rule EA-1 for the value of E'_A (run 2; fixed and pushed before any of its points was started)

What I knew when I wrote it: every point of section 4, among them L(8) below (the same basis as run 1's
"ladder, Omega 8": −17.186 681 9 with b in long double), and P06's published value (Table II). Nothing
else about E'_A.

Inputs: `run_ea.py <state> ladder2_ld --save` (the hermitian form of section 4; b in 80-bit long double;
quadrature 'ladder2' = 10 x 10 x 20 Gauss points per panel with geometric panels down to 2^-14 in R and
q; the bordered solve in 320-bit arb), on the 2³S states of `solve_states.py` for these bases, all from
the exponent pairs (5/2, 4/5), (10, 4/5), (40, 4/5), (160, 4/5), (640, 4/5), (2560, 4/5):
- L(n): the first five pairs, with a + b + c at most n, n − 1, n − 2, n − 3, n − 4 (L(8) = run 1's ladder 8);
- L3(n): L(n) without the pair (640, 4/5); L5(n): L(n) plus (2560, 4/5) with cap n − 5.
Points: L(6), L(7), L(8), L(9), L3(9), L5(8), L5(9); and L(6) once more with quadrature 'ladder2fine'
(14 x 14 x 28 points per panel, panels down to 2^-16).

Guards (a point that fails one is not used):
- G1, rounding: each of the two noise draws (relative Gaussian noise 1e-17 on every b_i) moves E'_A by
  at most 1e-3. (Run 1's data say this noise is about 100 times the real long-double rounding of b.)
- G2, first order: the <H'_A> printed by the same run lies within 1e-5 of E^(4) = −2.164 477 99 (section 3).

Value: E'_A of L5(9), the basis that contains every other one.
u = 2 (T_n + T_d) + |dq| + d_noise, where
- dn = E(L5(9)) − E(L5(8)); r_n = |E(L(9)) − E(L(8))| / |E(L(8)) − E(L(7))|; T_n = |dn| max(1, r_n/(1 − r_n));
- dd = E(L5(9)) − E(L(9)); r_d = |dd| / |E(L(9)) − E(L3(9))|; T_d = |dd| max(1, r_d/(1 − r_d));
- dq = E(L(6), ladder2fine) − E(L(6), ladder2), the quadrature check;
- d_noise = the largest noise shift (G1) among the points used.
T_n and T_d are the geometric tails of the degree and the depth directions, each at least the last step.
No value if: L5(9), L5(8), L(9), L(8), L(7) or L3(9) fails a guard; r_n or r_d is 0.9 or more; or a
point is missing. Then the next run writes a new rule and says that it knows these points.

## 4c. Outcome of rule EA-1 (run 2)

The eight points were started at 18:06:27 UTC, after the rule was pushed (07e006c, 18:05:40 UTC).
`ea_rule.py --write` applied the rule as written (`results_ea.json`). Points (`out/ea_*_ladder2_ld.json`):

| Basis | N | E'_A | largest noise shift (1e-17 on b) | <H'_A> | G1 | G2 |
|---|---|---|---|---|---|---|
| L_6 | 205 | -17.310130720 | 6.7e-12 | -2.164473992 | pass | pass |
| L_7 | 315 | -17.197201518 | 5.9e-10 | -2.164478850 | pass | pass |
| L_8 | 460 | -17.186701999 | 8.9e-06 | -2.164478237 | pass | pass |
| L_9 | 645 | -23.455327228 | 3.4e+00 | -2.164478082 | FAIL | pass |
| L3_9 | 589 | -18.241897777 | 1.6e+00 | -2.164478104 | FAIL | pass |
| L5_8 | 480 | -17.242872252 | 5.8e-06 | -2.164478483 | pass | pass |
| L5_9 | 680 | -35.869001759 | 2.4e+00 | -2.164478031 | FAIL | pass |
| L_6 fine | 205 | -17.310130720 | 6.7e-12 | -2.164473992 | pass | pass |

**Outcome: rule EA-1 gives no value:** L5_9 fails a guard (G1 False, G2 True); L_9 fails a guard (G1 False, G2 True); L3_9 fails a guard (G1 False, G2 True).
Nothing here has been compared with a published or a lead value.

What the points say (read after the rule was applied; the next rule will be written knowing them, and
knowing P06's published value):
1. **Rounding.** At n = 9 the noise probe moves E'_A by 1.6 to 3.4, so b in 80-bit long double is not
   enough for these bases; their values (−18.2 to −35.9) are rounding noise. Up to n = 8 the probe
   moves E'_A by at most 9e-6.
2. **Quadrature.** At L(6) the finer rule changes E'_A by 2e-10. But L(8) on run 1's coarser 'ladder' rule
   (−17.186 681 9) and on 'ladder2' here (−17.186 702 0) differ by 2e-5.
3. **The degree series rises:** −17.310 131 (L6), −17.197 202 (L7), −17.186 702 (L8). For a fixed exact
   psi, a larger nested basis could only lower this sum. Here each basis has its own psi, and the
   hermitian form leaves out <phi_i|Q (H − E) psi>, which vanishes only for an exact psi.
4. **Depth.** Adding the pair (2560, 4/5) (20 functions) at n = 8 moves E'_A by −0.056, ten times the
   last degree step. Either the response has that much weight within about 1/2560 of a nucleus, or the
   left-out term of item 3 grows as the basis probes the nucleus more finely. I cannot tell which yet.

For the next run, before any new rule: (a) measure <phi_i|Q (H − E) psi> for the steep functions, as the
difference between the P06-form b (`p06form.py`, ported to long double) and the hermitian b; (b) get n = 9
past the rounding probe: b in higher precision (double-double, or mpmath for the steep functions), or a
pruned, better-conditioned ladder. The eight points cost 4 cores for 53 minutes. Their b vectors, with the
four parts of the hermitian form (p4, breit, Q, delta), are kept in `out/b_vectors/` (numpy .npz, float128 =
x86-64 80-bit long double), so the next run can form the difference of item (a) without recomputing
them; the states themselves take seconds to rebuild with `solve_states.py <n> L|L3|L5`.

## 4d. Run 3: the cusp defect of the hermitian b; criteria fixed before the diagnostic numbers

Written and pushed (d90d20d, 19:20:14 UTC on 2026-12-16; an earlier version of this line said 19:21, which
was wrong) before any E'_A number of run 3 was read. The four diagnostic runs
(L(6), L(7), L(8), L5(8), `run_ea.py ... ladder2_ld --with-d`) were started at 19:09:51, and P(9),
P(10) at 19:19:27; none had finished.

Hypothesis (from the operator algebra, `ea_defect.py` docstring): the hermitian b of section 4 is the
distributional <phi_i|[H_A - (H - E) Q] psi>, which holds three delta functions at each nucleus whose
sum, pi [Z psi + d psi/d r1](r1 = 0) delta(r1), vanishes only if psi obeys the nuclear cusp condition.
A variational psi does not, so b carries a defect D_i that grows like kappa^(3/2) for a normalized
steep function. P06's explicit H'_A psi has no delta function. Also the left-out term
d_i = -<phi_i|Q (H - E) psi> of section 4 (now computed by `run_ea.py --with-d`).

Variants computed for each point: b (run 2's form), b + d, b - D, b + d - D, and b with its delta part
on a graded one-dimensional rule (run_ea.py's rule has a first panel [0, 1/8] that does not resolve the
swapped primitives exp(-kappa rho), kappa up to 2560).

Criteria for the form of b in the next rule (EA-2), fixed now:
- C1 (depth): |E(L5(8)) - E(L(8))| <= |E(L(8)) - E(L(7))|.
- C2 (degree): |E(L(8)) - E(L(7))| < 0.5 |E(L(7)) - E(L(6))|.
- C3 (rounding): every 1e-17 noise probe of the points used moves E'_A by at most 1e-3.
- Among the forms that pass C1 to C3, the order of preference is b + d - D (the point-by-point
  operator H_A - {H - E, Q} on the variational psi: no delta function and nothing left out), then b - D,
  then b + d, then b. If none passes, there is no EA-2 from these forms, and the next route is P06's
  point-by-point form of eq. label `11` with h in double and b accumulated in long double.
- The pruned bases P(n) (`solve_states.py`, kind 'P') are a test of conditioning: they qualify for EA-2
  only if P(9) and P(10) pass C3.
- Closeness to P06's published value (known to me) is not a criterion. No comparison is made here.

## 4e. Run 3: what the diagnostic shows (read after 4d was pushed)

Points: `run_ea.py <state> ladder2_ld --with-d --save` (b and d in long double), then `ea_defect.py` (D on a
graded 1D rule; one arb solve per point for all forms, two 1e-17 noise draws per form), then `ea_diag.py`
(table and the criteria of 4d; `out/ea_diag_run3.json`). E'_A, in parentheses the larger noise shift:

| Basis | N | b | b + d | b - D | b + d - D |
|---|---|---|---|---|---|
| L(6) | 205 | -17.310130720 (4e-12) | -17.309650816 (4e-12) | -17.236878108 (7e-12) | -17.237530329 (7e-12) |
| L(7) | 315 | -17.197201519 (9e-10) | -17.197134567 (9e-10) | -17.176951551 (2e-10) | -17.177007264 (4e-10) |
| L(8) | 460 | -17.186677681 (4e-06) | -17.186666748 (4e-06) | -17.183028218 (6e-06) | -17.183035926 (3e-06) |
| L5(8) | 480 | -17.242868843 (3e-06) | -17.242832431 (2e-05) | -17.171179841 (5e-06) | -17.171198008 (2e-06) |
| P(9) | 371 | -17.196839512 (2e-11) | -17.196826447 (2e-11) | -17.155272023 (3e-12) | -17.155275815 (1e-11) |

**Outcome of the criteria of 4d: no form passes.** All four fail C1 (depth): adding the pair (2560, 4/5) at
n = 8 moves E'_A by -0.056 (b, b + d) or +0.012 (b - D, b + d - D), more than the last degree step
(+0.0105, or -0.0061). C2 and C3 pass for all four. So, as fixed in 4d, there is no rule EA-2 from these
forms; the next route is P06's point-by-point form (below). P(10) was stopped unfinished (time), so the
P test of 4d is incomplete. Nothing here has been compared with a published or lead value.

What else the points show:
1. **D is real and large.** At L(6) it moves E'_A by +0.073; at L5(8) by +0.072, which removes the -0.056
   depth step of run 2 but overshoots. d (the left-out term of section 4) is small: at most 5e-4.
   The cusp ratio -psi_1/psi at r1 = 0 is off from Z = 2 by up to 11 % (L(6), rho = 0.5) and by 0.5 to 1.4 %
   at L(8), L5(8): the bases do not enforce the cusp, so every form whose b feels the cusp error near the
   nucleus (all four do: p1^4 acts on psi in all of them) moves by hundredths between bases.
2. **The bases disagree with each other by hundredths in every form:** with b - D, L(8) gives -17.183,
   L5(8) -17.171 and P(9) -17.155. The spread is far larger than any noise shift. These forms cannot give
   E'_A to better than a few hundredths on these bases.
3. **Rounding: the pruning works.** P(9) has 371 functions (L5(9): 680) and the same 2³S energy to 2e-12
   (-2.175229377535 against -2.175229377536); its noise shifts are 2e-11, against 1.6 to 3.4 for the n = 9
   bases of rule EA-1. Keeping only a <= 1, c <= 1 (a, c <= 2 for kappa = 10) in the steep pairs removes the
   near-linear dependence.
4. **The n = 9 failure of EA-1 is conditioning, not quadrature.** On run 2's L5(9) vector the graded 1D
   delta rule moves E'_A by 8e-8 and D by 2e-3; every form still fails the noise probe by 1 to 8
   (`out/eadef_L5_9_stored_b.json`: `ea_defect.py` on run 2's stored L5(9) vector, whose state was rebuilt).
5. **The 1e-17 probe understated the real error of the hermitian b.** The recomputed b differs from run 2's
   stored b: by about 1e-16 relative for the soft functions, but by up to 5e-14 (L(6)) and 1e-12 (L(7))
   for the 640 functions, and in every part, the delta part included. That part depends only on psi's
   coefficients and a fixed 1D rule, so the two runs' psi must differ at a level the energy does not show;
   the b code did not change and the solver starts from a fixed vector. **Not explained.** E'_A(b) moved by
   2e-13 (L(6)), 1e-9 (L(7)), 2.4e-5 (L(8): -17.186 677 7 against run 2's -17.186 702 0) and 3.4e-6
   (L5(8)). At L(8) that is three times the probe's 9e-6. A guard on b's rounding must compare two
   independent evaluations, not add noise.

Next route (fixed in 4d, before these numbers): b from P06's explicit H'_A psi (eq. label `11`), point by
point: h in double, phi_i and the sums in long double (`run_ea.py <state> <quad>_p06ld`, written in run 3;
at single Omega 6 it reproduces run 1's double-precision value, -15.520 162 972 2, to 3e-12). In that form
p1^4 never acts on psi alone (P06 rewrites it as (E - V)^2 and p1^2 p2^2), so the cusp error enters more
weakly. On the pruned bases P(n), which pass the rounding probe. Before a rule EA-3: one trial pair,
P(9) and P(10) in the P06 form, and a second evaluation of b (another chunking or quadrature order) as the
rounding guard; then the rule, then its points. Cost: about 5 CPU-s per basis function per point in long
double on 'ladder2' (1.6 million points per ordering; L(8): about 2,300 CPU-s for 460 functions); P(10) is
about 40 CPU-minutes.

## 4f. Run 4: P06's form on the pruned bases, and a cusp correction; criteria fixed before the numbers

Written and pushed before any number of this trial was read. The four points
(`ea_p06c.py cache/2S3_P_<n>.json ladder2 --save`, n = 7, 8, 9, 10; N = 221, 291, 371, 462) were started at
20:17:41 UTC; none had finished when this section was pushed.

Why a cusp correction (`ea_p06c.py` docstring). P06's explicit h = H'_A psi has, near nucleus 1, the
singular part [-(Z²/2) psi - (Z/4) d psi/d r1](r1 = 0)/r1² (spherical average). With the exact cusp
(d psi/d r1 = -Z psi at r1 = 0) that is -(Z²/4) psi(0, r2, r2)/r1². A variational psi has the cusp function
c(rho) = [d psi/d r1 + Z psi](0, rho, rho), so its h carries an extra -(Z/4) c(r2)/r1². The second-order sum
answers a 1/r1² source with a ln r1 term, so E'_A is first order in c, and the steep basis functions,
which change psi's slope at the nucleus from one basis to the next, make that error jump between bases.
The corrected source h_c = h + (Z/4)[c(r2) w(r1)/r1² - c(r1) w(r2)/r2²], w(s) = exp(-gamma s), equals h for
the exact psi and has a 1/r1² coefficient that does not depend on the slope. gamma = 4 and 16 are both
computed; their difference shows how much the arbitrary fade-out matters. (The P06 form has no delta
function, so the defect D of 4d does not enter.)

Forms: b (P06 form, h in double at each point, the sums in long double), b + bc(4), b + bc(16).

Criteria, fixed now:
- T1 (rounding): every 1e-17 noise probe moves E'_A by at most 1e-6, for every point and form.
- T2 (convergence): with s_n = E(P(n)) - E(P(n - 1)), a form converges here if |s10| < |s9| < |s8| and
  |s10| <= 1e-3.
- T3 (the fade-out): for a corrected form, |E(gamma = 4) - E(gamma = 16)| at P(10) is at most |s10|.
- Reading: if a corrected form passes T1 to T3 and b does not, the cusp hypothesis is supported, and the
  next rule (EA-3, in a later run, written before its points) uses that form on a P family, with a finer
  quadrature and a second evaluation of b as guards. If no form passes, the next route is separate bases:
  one fixed psi without steep functions, and nested response bases (psi's basis plus pruned steep pairs),
  for which the response series must fall monotonically, so its tail can be bounded.
- Closeness to P06's published value (known to me) is not a criterion. No comparison is made here.

## 4g. Run 4: separate bases for psi and the response; criteria fixed before the numbers

Written and pushed before any of these three points finished; they were started at 20:29:00 UTC, while the
trial of 4f was still running (`run_ea_sep.py`, tests in `tests/test_r3c_ea_sep.py`). psi is a state without
steep functions: S(m) = the single pair (5/2, 4/5) with a + b + c <= m (N = 165, 286 for m = 8, 10). The
response basis R(m; n) is psi's basis plus the steep pairs of P(n) (126 functions for n = 8, 176 for n = 10).
E is psi's energy; psi lies in the span, so the bordered solve projects it out exactly. Source: P06's h of
psi, with and without the cusp correction of 4f. Points: (m, n) = (10, 8), (10, 10), (8, 10).

Why: with psi, E and h fixed, the computed value is the maximum of a concave functional over the response
space, so it can only fall as the response basis grows. In runs 2 and 3 psi changed with every basis, so
no such bound held, and the series rose. Here the response series is monotone by construction, and psi's
own error is a separate, smooth direction (m).

Criteria, fixed now:
- U1 (monotone): for every form, E(10, 10) <= E(10, 8). If this fails, the route is broken (a bug, or E - H
  not negative on the complement of psi).
- U2 (rounding): every 1e-17 noise probe moves E'_A by at most 1e-6.
- U3 (psi): |E(10, 10) - E(8, 10)| is reported per form; no threshold (a diagnostic).
- Reading: if U1 and U2 pass, the next rule (EA-3, in a later run, written before its points) uses separate
  bases: a psi series m = 10, 12, 14 and a response series n, with u from the monotone response tail and the
  psi tail. If U1 fails, the bug or the reason comes first.
- Closeness to P06's published value is not a criterion. No comparison is made here.

## 4h. Run 4: the depth direction with separate bases; written before these two points finished

Read so far (20:51 UTC): P(7), P(8), P(9) of 4f and the point (10, 8) of 4g (4i gives the numbers). The P
family adds polynomial degree at a fixed set of exponents (up to 2560), so its steps say nothing about
the depth direction: the response to h's -(Z²/4) psi(0)/r1² behaves like ln r1, which a basis follows only
down to r1 of about 1/kappa_max. A rough expectation, not a derivation and not used for any number: the
part missed below r1 = eps costs about (1/2) Int |grad delta chi|² = 2 pi K² eps per nucleus, with
K² = (Z⁴/4)<delta³(r1)>, that is about 66 eps for both nuclei. With eps ~ 1/2560 that is of order 1e-2, and it
falls by about 4 with each fourfold step in kappa_max.

Two points, started at 20:53:05 UTC: psi = S(10), response R(10; 8) plus the pair (10240, 4/5), and plus
(10240, 4/5) and (40960, 4/5) (each pair: a + b + c <= 3, a and c <= 1, 12 functions; N = 424, 436), on the
rule 'ladder3' (graded to 2^-20; 2,368,000 points per ordering). `run_ea_sep.py ... --deep=...`. The base point
(10, 8) used 'ladder2'; the effect of the rule on it is not measured, so the first depth step mixes the two.
What will be read: the steps d1 = E(+10240) - E(10, 8) and d2 = E(+10240, 40960) - E(+10240); both must be
<= 0 (monotone, U1 of 4g); their ratio. No value of E'_A is formed from them, and no comparison is made.

## 4i. Run 4: what the trial of 4f and the points of 4g show (read after 4f, 4g were pushed)

`ea_trial4.py` applies the criteria as written (`out/ea_trial_run4.json`). E'_A for the pruned bases P(n), each
basis giving both psi and the response (`out/ea_P_<n>_ladder2_p06c.json`); last column, the first-order
<psi|h>, which must approach E^(4) = -2.164 477 99 (section 3):

| n | N | b (P06 form) | b + bc(gamma=4) | b + bc(gamma=16) | <psi|h> |
|---|---|---|---|---|---|
| P(7) | 221 | -17.185534729 | -17.181561245 | -17.177839249 | -2.164482897 |
| P(8) | 291 | -17.185571003 | -17.185461241 | -17.184333430 | -2.164478379 |
| P(9) | 371 | -17.185583323 | -17.187242777 | -17.186737267 | -2.164477689 |
| P(10) | 462 | -17.185620660 | -17.184758876 | -17.185024077 | -2.164478129 |

**Outcome of 4f: no form passes.** T1 passes for all (largest noise shift 1.8e-10). T2 fails for all: the P06
form's steps are -3.6e-5, -1.2e-5, -3.7e-5 (they do not shrink); the corrected forms' steps are 2e-3 to 6e-3
and change sign. T3 passes (2.7e-4 at P(10)). As fixed in 4f, the next route is separate bases.

What else the trial shows:
1. **P06's form is far steadier than the hermitian forms.** Its four values span 8.6e-5; the four forms of runs 2
   and 3 spread by hundredths over similar bases. In P06's form p1⁴ never acts on psi alone and there is no
   delta function, so psi's errors at the nucleus enter weakly.
2. **The cusp correction makes it worse.** On bases with steep functions, psi's cusp function at the nucleus
   jumps from basis to basis (c(0.5) = -3.2e-4, 4.0e-4, 6.8e-5, -1.1e-4 for P(7) to P(10)), and the corrected
   values follow it. So the hypothesis of 4f, that the 1/r1² coefficient drives the spread, is not supported
   for P06's form. The correction is dropped.
3. The P family adds degree at fixed exponents (up to 2560). Its steps say nothing about depth (4h).

Separate bases (4g; `out/easep_single_10_R<n>_ladder2.json`; psi = S(10), <psi|h> = -2.164 477 56):

| psi, response | N | b (P06 form) | b + bc(gamma=4) | b + bc(gamma=16) |
|---|---|---|---|---|
| S(8), R(8; 10) | 341 | -17.185553917 | -17.185568087 | -17.185568362 |
| S(10), R(10; 8) | 412 | -17.185599161 | -17.185616114 | -17.185607443 |
| S(10), R(10; 10) | 462 | -17.185609532 | -17.185626541 | -17.185617871 |

**Outcome of 4g: U1 and U2 pass.** With psi fixed, the larger response basis lowers E'_A by 1.04e-5, as the bound
requires; the noise shifts are at most 1.4e-10. For this smooth psi the cusp correction is small (-1.7e-5 for
gamma = 4, -8.7e-6 for gamma = 16) and the response step is the same in all three forms. As fixed in 4g, the
next rule (EA-3) uses separate bases. U3 (no threshold): E(10, 10) - E(8, 10) = -5.6e-5 in P06's form, five
times the response step; it mixes psi's change with the change of the response basis's smooth part. The point
(8, 10) was first stopped at 20:31 UTC to free the CPU, then run again from 20:54:29, after the other numbers
of this section had been read (<psi|h> = -2.164 476 30; 323 s).

Cost: P06's h at every point dominates (0.3 to 0.6 s per 1,500 points for a six-pair psi). P(10) took 2,100 s
and the separate-bases points 1,330 s and 1,370 s of wall time, all while sharing 4 cores with 5 to 7 jobs.

## 4j. Run 4: the depth points (read after 4h was pushed), and what rule EA-3 must cover

psi = S(10) in all four rows (`out/easep_single_10_R8*.json`); P06's form, b:

| Response | Rule | N | E'_A | step | largest noise shift |
|---|---|---|---|---|---|
| R(10; 8) | ladder2 | 412 | -17.185599161 | | 4e-11 |
| R(10; 8) + (10240) | ladder3 | 424 | -17.188613355 | d1 = -3.014e-3 | 4e-11 |
| R(10; 8) + (10240) + (40960) | ladder3 | 436 | -17.189381363 | d2 = -7.68e-4 | 1e-10 |
| R(10; 8) + (10240) + (40960) + (163840) | ladder3 | 448 | -17.189576439 | d3 = -1.95e-4 | 4e-11 |

**Depth is the dominant direction.** All three steps fall, as the bound requires, and d2/d1 = 0.255: each fourfold step
in the steepest exponent lowers E'_A about four times less, as the rough expectation of 4h said (written before
these numbers). The third row (started at 21:04:09, after 4j's first version was pushed) keeps the ratio:
d3/d2 = 0.254. The P family of 4f never moved in this direction, so its steadiness to 1e-5 said nothing about
it. A geometric tail with this ratio would add about -2.6e-4 beyond 40960, and about -6.6e-5 beyond 163840;
that is a reading, not a value. The same deepest basis on the rule 'ladder4' (graded to 2^-24; started with the
third row) gives -17.189 576 438 8, 5e-12 from 'ladder3': the rule is not a limit at these depths.
The base point on ladder3 (`out/easep_single_10_R8_ladder3.json`, started at 20:54:29 after 4h was pushed) gives
-17.185 599 161 4: the change of rule moves it by 5e-12, so d1 is a pure depth step. The corrected forms move by
the same steps (to 2e-8).

The psi direction, one more point (started at 21:01:22, after U3 was read): psi = S(12) (N = 455), response
R(12; 8) (N = 581), ladder2: -17.185 638 159 (noise shift 1.5e-8; <psi|h> = -2.164 477 86). Against S(10) on the
same steep pairs: E(12, 8) - E(10, 8) = -3.9e-5, after -5.6e-5 for S(8) to S(10) (U3, on R(.; 10)). If these two
steps were one series, the ratio would be about 0.7: psi converges slowly, and EA-3 needs S(14) and more.

What rule EA-3 must cover (to be written and pushed in the next run, before its points; it must say that it
knows every point of 4i and 4j, and P06's published value):
- Form: P06's explicit h, b in long double, no cusp correction; separate bases, psi without steep functions.
- Three directions, each a monotone or measured series: depth (pairs up to 163840 or 655360, each with its
  12 functions; the rule graded deeper, 2^-24 or more, and checked against a finer one); degree of the
  response at fixed depth (n = 8, 10, and the caps of the deep pairs); psi (S(10) to S(16) at least, since the
  two psi steps so far shrink only by about 0.7).
- u: the geometric tails of the depth and degree series (each at least the last step), plus the psi tail,
  plus the quadrature check. The psi direction is not bounded by the variational argument (psi's error enters
  at first order), so its tail needs at least three points.
- Cost: a separate-bases point takes 5 to 10 minutes of one core at N = 340 to 440 (P06's h for a one-pair
  psi is cheap), so a dozen points fit in one run.

## 4k. Rule EA-3 for the value of E'_A (run 5; fixed and pushed before any of its new points was started)

What I knew when I wrote it: every point of sections 4 to 4j (among them the depth series and the psi point
S(12) of 4j), and P06's published value of E'_A (Table II, re-transcribed in run 2). In this run, before
writing it: only the energies of the psi states S(10), S(12), S(14) (`solve_states.py m single`; 21:20 UTC).
No new E'_A number.

Method: `run_ea_sep.py`, entry "b (P06 form)" only (P06's explicit h, b in long double, no cusp correction;
the corrected entries are printed but not used). E(m; n; D; c; q) is E'_A with psi = S(m), response basis
R(m; n) (psi's basis plus the steep pairs of P(n)) plus the deep pairs (kappa, 4/5) for kappa in D, each with
a + b + c <= c and a, c <= 1 (c = 3 unless stated; `--deepcap`), quadrature q. D4 = (10240, 40960, 163840,
655360); D3 = its first three. 'ladder4' grades to 2^-24 (10 x 10 x 20 points per panel); 'ladder5' (new)
grades to 2^-28 with 12 x 12 x 24 points per panel.

New points (N = size of the response basis):
- A = E(10; 8; D4; 3; ladder4), N = 460. Depth step d4 = A - E(10; 8; D3; 3; ladder4), the latter from 4j
  (-17.189 576 438 8); the previous step d3 = -1.950 76e-4 (4j, ladder3).
- B = E(10; 8; D4; 3; ladder5), N = 460. Quadrature check dq = B - A.
- C = E(10; 10; D4; 5; ladder4), N = 542. Degree step dg = C - A: every steep pair of P gets 2 more in its
  cap, and every deep pair goes from cap 3 to cap 5. C's basis contains A's (test `test_deep_cap`).
- E12 = E(12; 8; D4; 3; ladder4), N = 629; E14 = E(14; 8; D4; 3; ladder4), N = 854. The psi series is A, E12,
  E14, with steps s1 = E12 - A and s2 = E14 - E12.
- Check, not used in the value: E16 = E(16; 8; D4; 3; ladder4), N = 1143, in this run if the CPU allows,
  otherwise in the next one.

Guards (if one fails, there is no value; the next run writes a new rule and says that it knows these points):
- G1 rounding: each 1e-17 noise probe moves its P06-form point by at most 1e-6.
- G2 first order: <psi|h> of each point lies within 1e-5 of E^(4) = -2.164 477 99 (section 3).
- G3 monotone: d4 <= 1e-9 and dg <= 1e-9 (both bases are nested, so both steps must fall).
- G4 depth: r_d = d4/d3 satisfies 0 < r_d < 0.9.
- G5 psi: s1 and s2 have the same sign and r_psi = s2/s1 < 0.9.
- G6 quadrature: |dq| <= 1e-6.
- G7 additivity: X = (E12 - E(12; 8; -; 3; ladder2)) - (A - E(10; 8; -; 3; ladder2)), the change of the whole
  steep-and-deep part when psi goes from S(10) to S(12) (the two points without deep pairs are 4j's
  -17.185 638 159 and 4i's -17.185 599 161); |X| <= 5e-5.

Value and u (an estimate):
- Tails: T_d = d4 r_d/(1 - r_d) (depth beyond 655360) and T_psi = s2 r_psi/(1 - r_psi) (psi beyond S(14)),
  geometric with the ratio of the last two steps.
- V = E14 + dg + T_d + T_psi. The degree step and the depth tail are measured at psi = S(10) and taken to
  hold at S(14); X measures that assumption for the depth part.
- u = (2|s2| + |T_psi|) + (2|d4| + |T_d|) + 2|dg| + |dq| + |X| + d_noise, where d_noise is the largest noise
  shift of the points used. Per direction: twice the last step (PREREGISTRATION.md section 2) plus the size
  of the extrapolation (the spread between extrapolating and not), all summed linearly.
- The check E16: if |E16 - (E14 + s2 r_psi)| > u, the value is withdrawn (the next run says so and writes a
  new rule). E16 cannot change V or u.
- Closeness to P06's value is not a criterion. No comparison is made in this task until all my numbers are
  pushed.

## 4l. Outcome of rule EA-3 (run 5)

`ea_rule3.py` applies the rule as written (`out/ea_rule3.json`). Points, P06 form (`out/easep_*655360*.json`;
all started at 21:24:21 UTC, after the rule was pushed, except B, started at 21:40:04):

| Point (m; n; D; cap; rule) | N | E'_A | largest noise shift | <psi|h> | wall s |
|---|---|---|---|---|---|
| A = (10; 8; D4; 3; ladder4) | 460 | -17.189 625 910 | 4e-11 | -2.164 477 56 | 1536 |
| C = (10; 10; D4; 5; ladder4) | 542 | -17.189 635 919 | 4e-11 | -2.164 477 56 | 1863 |
| E12 = (12; 8; D4; 3; ladder4) | 629 | -17.189 655 961 | 4.3e-8 | -2.164 477 86 | 2037 |
| E14 = (14; 8; D4; 3; ladder4) | 854 | -17.189 676 261 | **1.3e-3** | -2.164 477 94 | 2528 |
| B = (10; 8; D4; 3; ladder5) | 460 | -17.189 625 910 | 4e-11 | -2.164 477 56 | 2262 |

**Outcome: no value. Guard G1 fails at E14.** Its two noise probes (relative 1e-17 on every b_i) move it by
-1.3e-3 and -1.9e-4; at S(12) the same probe moved E12 by only 4e-8. The single-pair psi basis at m = 14
(680 functions) is so close to linearly dependent that long double is not enough for it, as for the n = 9
bases of rule EA-1. As the rule says, the next run writes a new rule and says that it knows these points.

The rest, read after the outcome was clear:
- Depth: d4 = A - (10; 8; D3; ladder4) = -4.947e-5, and r_d = d4/d3 = 0.254 (d3 = -1.950 75e-4; the rule's
  text says -1.950 76e-4, a rounding slip; the script uses the stored points). Three ratios in a row near 1/4
  (0.255, 0.254, 0.254). G3 and G4 pass. A geometric tail beyond 655360 would be -1.7e-5.
- Degree: dg = C - A = -1.00e-5; it falls, as it must (G3). Without deep pairs the n step alone was -1.04e-5 (4i).
- psi: s1 = E12 - A = -3.0e-5. E14 would give s2 = -2.0e-5 and r_psi = 0.68, but E14 is not usable.
- Additivity: X = +8.9e-6 (G7 passes). The steep-and-deep part, -4.027e-3 at S(10), is 0.2 per cent smaller
  at S(12): it depends on psi near the nucleus, where a single-pair psi converges slowly.
- Quadrature: dq = B - A = +1.8e-12 (G6 passes): the finer rule, graded to 2^-28, changes nothing that matters.
- G2 passes for every point (|<psi|h> - E^(4)| <= 5e-8).

What the next rule (EA-4) must handle: the psi direction beyond S(12) needs a better-conditioned solve. Routes:
(i) drop the near-null directions of S from the response basis (canonical orthogonalization at a fixed
threshold, in arb); for nested bases and one threshold the value still falls as the basis grows, and the
threshold's effect can be measured; (ii) b in more than long-double precision; (iii) a psi series on
better-conditioned bases (two exponent pairs at lower degree). The check point E16 is moot until then; it
was started at 21:27:51 and stopped at 21:40 for CPU (the machine has 2 physical cores, 4 threads).

## 4m. Rule EA-4 for the value of E'_A (run 6; fixed and pushed before any conditioned solve was made)

What I knew when I wrote it: every point of sections 4 to 4l, among them all five points of rule EA-3 and
the failed E14, and P06's published value of E'_A (Table II, re-transcribed in run 2). In this run, before
writing it: the energies of S(12) and S(14) again (the same as in run 5), and the tests of `ea_cond.py` on a
small basis. The b vectors of E12 and E14 were being recomputed by run 5's code with run 5's arguments while I
wrote this; that only reproduces run 5's b, whose plain values are known (4l). No conditioned value existed.

Method: EA-3's points and quantities (4k, 4l) stay as they are, except E14. E14 is replaced by a conditioned
solve on the same b (`ea_cond.py`): scale the exact S of the response basis to unit diagonal, run a greedy
pivoted Cholesky on it in long double, keep the functions taken while the residual is at least tau, and solve the
bordered system on that subset in arb (320 bits), with the full psi projected out. For one psi and one b the
subset value can only be higher than the full-basis value, and it falls as tau falls (nested subsets; tests in
`tests/test_r3c_ea_cond.py`). P(tau) is point P solved this way; P(0) is the plain solve on all functions.
T = (1e-8, 1e-9, 1e-10, 1e-11, 1e-12, 1e-13, 1e-14), for E12 and E14.

Choice of tau, fixed now: tau* is the smallest tau in T for which both noise probes (relative 1e-17 on every
b_i, seed 6, as in run_ea_sep.py) move E14(tau) by at most 1e-6.

Guards (if one fails, there is no value; the next run writes a new rule and says that it knows these points):
- G0 same b: the recomputed plain E12(0) agrees with run 5's E12 (-17.189 655 960 697) within 1e-9.
- G1' rounding: tau* exists, and it is not the largest tau in T (so a tau step can be measured).
- G2 to G4, G6, G7 as in EA-3 (they passed in run 5 on points that do not change).
- G5 psi: s1 = E12(0) - A and s2 = E14(tau*) - E12(0) have the same sign, and r_psi = s2/s1 < 0.9.
- G8 truncation: the cost of dropping functions, measured at E12 where the plain solve is good,
  |E12(tau*) - E12(0)|, is at most 2|E12(tau*) - E12(10 tau*)| + 1e-7 (the estimate used for E14 below, made
  the same way at E12, plus E12's own noise level).

Value and u (an estimate):
- V = E14(tau*) + dg + T_d + T_psi, with dg, d4, r_d, T_d, dq, X from 4l, s1 and s2 as in G5, and
  T_psi = s2 r_psi/(1 - r_psi).
- Truncation: t14 = 2|E14(tau*) - E14(10 tau*)| (twice the last tau step). Its term in u is the change of V
  when E14(tau*) is lowered by t14 (through E14 and through s2 in T_psi).
- u = (2|s2| + |T_psi|) + (2|d4| + |T_d|) + 2|dg| + |dq| + |X| + d_noise + (truncation term), d_noise being
  the largest noise shift of A, C, E12(0) and E14(tau*).
- Check, not used in the value (a later run): E16 = (16; 8; D4; 3; ladder4) solved at tau*. If
  |E16(tau*) - (E14(tau*) + s2 r_psi)| > u, the value is withdrawn.
- Closeness to P06's value is not a criterion. No comparison is made in this task until all my numbers are
  pushed.

## 4n. Outcome of rule EA-4 (run 6)

The b vectors of E12 and E14 were recomputed with run 5's code and arguments (started 22:25:50 UTC, before the rule
was written; done 22:50 and 22:58). This time they are kept in `out/b_vectors/sep_single_1[24]_R8_*_ladder4_b.npz`,
so a later run can solve again without the 25 to 35 minutes of quadrature. The plain values reproduce run 5's within
2.0e-11 (E12: -17.189 655 960 718) and 1.0e-7 (E14: -17.189 676 361, whose noise probes move it by 1.3e-3). So b is
not bitwise reproducible from run to run (cause not looked into); for E12 that is far below its noise level.

Conditioned solves (`ea_cond.py`, started 22:50:58 for E12 and 22:58:18 for E14, after the rule was pushed at
22:30:20; `out/eacond_single_1[24]_R8_*_ladder4.json`; noise = the larger shift of the two probes):

| tau | E12: kept of 629 | E12(tau) | noise | E14: kept of 854 | E14(tau) | noise |
|---|---|---|---|---|---|---|
| 0 (all) | 629 | -17.189 655 961 | 4.3e-8 | 854 | -17.189 676 361 | 1.3e-3 |
| 1e-8 | 280 | -17.189 487 204 | 4e-15 | 309 | -17.189 483 385 | 0 |
| 1e-9 | 321 | -17.189 519 489 | 4e-15 | 356 | -17.189 527 546 | 4e-15 |
| 1e-10 | 362 | -17.189 560 945 | 1e-14 | 405 | -17.189 558 015 | 7e-15 |
| 1e-11 | 400 | -17.189 585 563 | 1e-14 | 448 | -17.189 583 926 | 1e-14 |
| 1e-12 | 436 | -17.189 598 503 | 4e-14 | 493 | -17.189 592 659 | 1e-14 |
| 1e-13 | 473 | -17.189 616 600 | 1.8e-13 | 540 | -17.189 615 550 | 1.4e-13 |
| 1e-14 | 501 | -17.189 627 462 | 5.9e-13 | 581 | -17.189 623 968 | 8.9e-14 |

**Outcome (`ea_rule4.py`, `out/ea_rule4.json`): no value. G5 and G8 fail.** tau* = 1e-14: every tau of T moves E14
by at most 1.4e-13, so G1' passes. But dropping functions costs far more than the rule allows. At E12 the measured
cost |E12(1e-14) - E12(0)| is 2.85e-5, against the estimate 2|E12(1e-14) - E12(1e-13)| = 2.17e-5 (G8). And E14(tau*)
lies 3.2e-5 above E12(0), so the psi step changes sign (s2 = +3.2e-5 against s1 = -3.0e-5; G5). G0 to G4, G6 and G7
pass. As the rule says, the next run writes a new rule and says that it knows these points.

Diagnostic outside the rule, read after the outcome (`--taus`, `out/eacond_*_diag15to18.json`, `*_diag19to21.json`):

| tau | E12 kept | E12(tau) | noise | E14 kept | E14(tau) | noise |
|---|---|---|---|---|---|---|
| 1e-15 | 526 | -17.189 637 917 | 6.7e-13 | 622 | -17.189 647 278 | 3.5e-12 |
| 1e-16 | 545 | -17.189 645 335 | 9.2e-13 | 658 | -17.189 651 966 | 4.5e-12 |
| 1e-17 | 559 | -17.189 647 588 | 2.6e-12 | 685 | -17.189 659 675 | 4.0e-12 |
| 1e-18 | 568 | -17.189 650 234 | 1.1e-11 | 697 | -17.189 661 838 | 1.8e-11 |

Below 1e-18 the long-double pivoting takes no more functions (at 1e-19 to 1e-21 the subsets stay at 568 and 697): the
residuals of the rest are below what long double resolves.

What this shows:
- Dropping near-duplicate functions does cure the rounding problem: down to residual 1e-18 the probes move E12 and
  E14 by at most 2e-11, against 4e-8 and 1.3e-3 on the full bases.
- But the dropped directions carry a real part of the response. The value keeps falling as tau falls, with steps that
  do not shrink steadily (at E12 from 1e-13 down: -1.1e-5, -1.05e-5, -7.4e-6, -2.3e-6, -2.6e-6), and at the last
  subset long double can resolve, E12 still lies 5.7e-6 above its full-basis value. So these directions cannot be
  dropped at the 1e-6 level; long double cannot resolve them, yet they matter.
- In the separate-bases design the response basis grows with psi's basis. So the "psi steps" of 4i, 4j and 4l mix a
  better psi with a richer response, and the near-null directions of S(m) are part of that richer response.

For rule EA-5 (next run; fixed before its points), two routes:
- (a) b beyond long double (for example double-double sums of the monomials r1^a r2^b r^c, whose rounding is what
  breaks the near-dependences; the exponential factors are common to a pair and do not), so the full basis can be kept;
- (b) a response basis that does not need near-dependent high powers: leave psi's own basis out of the response
  (the border projects psi out anyway, as `ea_cond.py` does for subsets) and use a well-conditioned set of several
  exponent pairs at moderate degree, plus the steep and deep pairs, with its own convergence direction. Then the psi
  direction changes only psi. A first check of (b): psi = S(12), such a response, against E12(0) = -17.189 655 96.
The E16 check of EA-3 and EA-4 stays moot until then.

## 4o. Run 6: the psi steps split into "better psi" and "richer response" (a diagnostic outside any rule)

Read after 4n. The response bases R(m; 8) + D4 are nested as sets of functions, and b_i = <phi_i|h psi> does not
depend on the other functions of the response, so the stored b of psi = S(m) gives E'_A for that psi on any smaller
response R(m'; 8) + D4 by a subset solve (`ea_split.py`, `out/ea_split.json`; psi projected out through the border):

| psi | response R(10; 8) + D4 (N = 460) | response R(12; 8) + D4 (N = 629) | response R(14; 8) + D4 (N = 854) |
|---|---|---|---|
| S(10) | -17.189 625 910 (A, run 5; noise 4e-11) | | |
| S(12) | -17.189 630 225 (noise 1.3e-10) | -17.189 655 961 (E12; noise 4.3e-8) | |
| S(14) | -17.189 631 561 (noise 4e-11) | -17.189 657 346 (noise 1.7e-8) | -17.189 676 361 (noise 1.3e-3; unusable) |

- At a fixed response the psi steps are small and shrink fast: S(10) to S(12) moves E'_A by -4.3e-6, S(12) to S(14) by
  -1.34e-6 (ratio 0.31); on the response R(12; 8) the second step is -1.38e-6, nearly the same, so the two directions
  add well.
- At a fixed psi the response step R(10) to R(12) is -2.58e-5 (psi = S(14)) or -2.57e-5 (psi = S(12)).
- So EA-3's "psi step" s1 = -3.0e-5 was mostly a richer response (-2.6e-5), and only -4.3e-6 a better psi. The slow
  direction is the response: what the higher powers of the single pair (5/2, 4/5) add to it. Those are the same
  near-null directions that 4n could not drop.
- For rule EA-5 this favours route (b) of 4n: fix psi high (S(14); its own tail, at ratio 0.31, would be near -6e-7),
  and enrich the response with well-conditioned functions (more exponent pairs at moderate degree) instead of high
  powers of one pair, with the response direction measured on its own. The stored b vectors of S(12) and S(14) serve
  every response that is a subset of R(14; 8) + D4; a new response function needs b recomputed (25 to 35 minutes per
  psi on this machine).

## 4p. Run 6: which added functions carry the response step (a diagnostic outside any rule)

Read after 4o. psi = S(14), response R(10; 8) + D4 (-17.189 631 561) plus one part of the 169 functions of S(12) beyond
S(10) (a + b + c = 11 or 12; a goes with the exponent 5/2, b with 4/5, c is the power of r12). `ea_split.py --parts`,
`out/ea_split_parts.json`. All of them added (R(12; 8) + D4) gives -17.189 657 346, a gain of -2.58e-5.

| part added | functions | E'_A | gain | share of -2.58e-5 | noise |
|---|---|---|---|---|---|
| c <= 1 | 48 | -17.189 642 335 | -1.08e-5 | 42 % | 5e-10 |
| c >= 2 | 121 | -17.189 648 545 | -1.70e-5 | 66 % | 9e-10 |
| a <= 2 | 69 | -17.189 646 005 | -1.44e-5 | 56 % | 1.8e-8 |
| a >= 3 | 100 | -17.189 650 435 | -1.89e-5 | 73 % | 3e-11 |
| b <= 2 | 69 | -17.189 647 622 | -1.61e-5 | 62 % | 1.2e-10 |
| b >= 3 | 100 | -17.189 644 512 | -1.30e-5 | 50 % | 1.1e-8 |

No single kind of function carries the gain: each half of each split gives 40 to 75 per cent, and the two halves
overlap (their gains add to 108 to 129 per cent). The response wants more radial freedom in general, with the high
powers of r1 at the exponent 5/2 a little ahead. For rule EA-5 that suggests a second inner exponent (smaller than
5/2) and a second outer one, at moderate degree, rather than a fix in one coordinate. A suggestion only; the rule's
own convergence direction must show it.

## 4q. Rule EA-5 for the value of E'_A (run 7; fixed and pushed before any of its points was computed)

What I knew when I wrote it: every point of sections 4 to 4p, among them, at psi = S(14) on the stored b of run 6,
R(10; 8) + D4 = -17.189 631 561 and R(12; 8) + D4 = -17.189 657 346 (4o), the full R(14; 8) + D4 (noise 1.3e-3), the
conditioned subsets of 4n and the parts of 4p; and P06's published value of E'_A (Table II, re-transcribed in run 2).
In this run, before writing it: only the energies of S(12) and S(14), regenerated by `solve_states.py` (the same as in
runs 5 and 6), and the number of extra functions below. Their b (`ea_b_extra.py`) was started at 23:20:54 UTC, before
this rule was pushed; that script computes b only and prints no E'_A value.

Why this rule: 4o showed that the slow direction is the response, and that the stored b of psi = S(14) serves every
response that is a subset of R(14; 8) + D4; a subset solve costs seconds. So every direction is measured at the final
psi, S(14), by subset solves, and the depth ladder gets a fifth pair. The rule aims at an honest u, not at 1e-6: the
response converges slowly, so its tail is taken from a power law in m, which is longer than a geometric tail with the
same last ratio.

Method (`ea_rule5.py`): psi = S(14). b = the stored P06-form b of run 6 (`out/b_vectors/sep_single_14_R8_D4_ladder4_b.npz`,
quadrature ladder4) extended by the b of extra functions from `ea_b_extra.py` (same psi, same quadrature; b_i depends
only on phi_i): deep5 = the pair (2621440, 4/5) with a + b + c <= 3 and a, c <= 1 (12 functions), and deg10 = the 82
functions that EA-3's degree step adds (every steep pair of P two more in its cap, every deep pair cap 5). Solves:
`ea_cond.Bordered` on the union, subsets by index, psi projected out through the border, 320-bit arb. Noise of a point:
the larger shift under the two probes of `run_ea_sep.py` (relative 1e-17 on every b_i, seed 6).

F(m; n; D; c) = E'_A at psi = S(14) on the response S(m) + steep pairs of P(n) + deep pairs D at cap c (c = 3 unless
stated); Dk = the first k of (10240, 40960, 163840, 655360, 2621440). All responses of one series are nested, so for
the fixed psi and b each series can only fall.

Points (all new):
- Response series: F(m; 8; D4) for m = 8 to 13. It ends at m* = 13 if F(13; 8; D4) passes G1, else at m* = 12 (then
  F(13) is reported, not used). Steps t_m = F(m) - F(m - 1); t = t_m*, r = t_m* / t_(m*-1), r' = t_(m*-1) / t_(m*-2).
- Depth series at m*: F(m*; 8; Dk), k = 0 to 5 (computed at m = 12 and at m = 13; only m* is used). Steps
  d_k = F(m*; Dk) - F(m*; D(k-1)); r_d = d5/d4, r_d' = d4/d3.
- Degree: dg = F(m*; 10; D4; 5) - F(m*; 8; D4; 3). If F(m*; 10; D4; 5) fails G1, dg = EA-3's C - A (psi S(10),
  response R(10)) instead, and |X5| is counted twice in u.
- Additivity: X5 = [F(m*; 8; D4) - F(m*; 8; D0)] - [F(10; 8; D4) - F(10; 8; D0)], the change of the whole deep part
  when the response grows from m = 10 to m*.
- psi direction, from 4o (known points, at the response R(10; 8) + D4): s1 = E'_A(S(12)) - A = -4.315e-6,
  s2 = E'_A(S(14)) - E'_A(S(12)) = -1.336e-6, r_psi = s2/s1.
- Quadrature: dq = B - A of EA-3 (ladder5 against ladder4). It does not cover the new pair 2621440; G4's second
  condition is the check there (a quadrature failure would break the run of depth ratios near 1/4).

Guards (if one fails, there is no value; the next run writes a new rule and says that it knows these points):
- G1 rounding: noise <= 1e-7 for every point used (F(13; 8; D4) only decides m*; F(m*; 10; D4; 5) only decides dg).
- G2 first order: <psi|h> (from the full stored b) within 1e-5 of E^(4) = -2.164 477 99.
- G3 monotone: every t_m, every d_k and dg <= 1e-9.
- G4 depth: 0 < r_d < 0.9 and |r_d - r_d'| <= 0.05.
- G5 response: 0 < r' < 1 and 0 < r < (m* - 1)/m* (so that the power law below has a finite tail).
- G6 quadrature: |dq| <= 1e-6.
- G7 additivity: |X5| <= 5e-5.
- G8 psi: s1, s2 of the same sign and r_psi < 0.9.

Value and u (an estimate):
- Response tail: T_geo = t r/(1 - r); power law: steps t_k = t (m*/k)^q with q = ln r / ln((m* - 1)/m*), so
  T_pow = t m*^q zeta(q, m* + 1) (Hurwitz zeta). T_resp = whichever of the two is larger in size.
- Depth tail T_d = d5 r_d/(1 - r_d); psi tail T_psi = s2 r_psi/(1 - r_psi).
- V = F(m*; 8; D5) + dg + T_resp + T_d + T_psi.
- u = (2|t| + |T_resp|) + (2|d5| + |T_d|) + (2|s2| + |T_psi|) + 2|dg| + |dq| + |X5| + d_noise, with d_noise the
  largest noise of the points used. Per direction: twice the last step plus the size of the extrapolation, summed
  linearly (at least as large as PREREGISTRATION.md section 2 asks).
- Closeness to P06's value is not a criterion. No comparison is made in this task until all my numbers are pushed.

## 4r. Outcome of rule EA-5 (run 7)

The b of the 94 extra functions took 546 s (`out/b_vectors/..._extra_deep5_deg10_b.npz`). The points were started at
23:30:04 UTC, after the rule was pushed (362c762, 23:23:21 UTC): 19 subset solves on the union of 948 functions, 5 minutes
in all (`out/ea_rule5_points.json`). `ea_rule5.py apply` gives `out/ea_rule5.json`. psi = S(14), <psi|h> = -2.164 477 937.

Response series F(m; 8; D4):

| m | N | F | step t_m | t_m m² | ratio | noise |
|---|---|---|---|---|---|---|
| 8 | 339 | -17.189 593 741 | | | | 1e-12 |
| 9 | 394 | -17.189 614 578 | -2.084e-5 | -1.688e-3 | | 1e-11 |
| 10 | 460 | -17.189 631 561 | -1.698e-5 | -1.698e-3 | 0.815 | 4e-11 |
| 11 | 538 | -17.189 645 583 | -1.402e-5 | -1.697e-3 | 0.826 | 1.8e-10 |
| 12 | 629 | -17.189 657 346 | -1.176e-5 | -1.694e-3 | 0.839 | 1.7e-8 |
| 13 | 734 | -17.189 667 362 | (-1.00e-5) | | (0.852) | **3.7e-6: fails G1, not used** |

Depth series F(12; 8; Dk) (noise 1.7e-8 to 1.8e-8):

| k | pair added | F | d_k | ratio |
|---|---|---|---|---|
| 0 | none | -17.185 639 543 | | |
| 1 | 10240 | -17.188 646 619 | -3.007e-3 | |
| 2 | 40960 | -17.189 413 192 | -7.666e-4 | 0.2549 |
| 3 | 163840 | -17.189 607 948 | -1.948e-4 | 0.2541 |
| 4 | 655360 | -17.189 657 346 | -4.940e-5 | 0.2536 |
| 5 | 2621440 | -17.189 669 857 | -1.251e-5 | 0.2533 |

Degree: F(12; 10; D4; 5) = -17.189 667 135, so dg = -9.79e-6 (EA-3 had -1.00e-5 at psi = S(10)). Additivity: the deep
part is -4.017 80e-3 at m = 12 and -4.026 75e-3 at m = 10, X5 = +8.9e-6. psi: s1 = -4.31e-6, s2 = -1.34e-6, r_psi = 0.31.
Quadrature: dq = 1.8e-12.

**Outcome: a value. All guards pass, m* = 12 (F(13) fails G1).**

**E'_A = -17.189 817 4, u = 2.2e-4** (an estimate; V and u exactly as the rule says: V = F(12; 8; D5) + dg + T_resp + T_d +
T_psi = -17.189 669 857 - 0.000 009 79 - 0.000 132 88 - 0.000 004 24 - 0.000 000 60).

| part of u | size |
|---|---|
| response: 2\|t\| + \|T_resp\| (T_resp = T_pow = -1.329e-4, q = 2.02; T_geo would be -6.1e-5) | 1.56e-4 |
| depth: 2\|d5\| + \|T_d\| (T_d = -4.2e-6) | 2.9e-5 |
| degree: 2\|dg\| | 2.0e-5 |
| additivity \|X5\| | 8.9e-6 |
| psi: 2\|s2\| + \|T_psi\| | 3.3e-6 |
| noise, quadrature | 2e-8 |
| **u** | **2.17e-4** |

What the points show (read after the outcome):
- The response steps follow t_m m² = const within 0.6 per cent from m = 9 to 12 (the last column of the table; the ratios
  0.815, 0.826, 0.839 are those of m^-2: 0.810, 0.826, 0.840). So F(m) approaches its limit like C/m with C near 1.7e-3,
  and the power-law tail the rule chose is the right model here; the geometric tail would have been half as large. The
  unusable F(13) continues the pattern (t_13 13² = -1.69e-3), within its noise.
- A diagnostic outside the rule, run after the outcome (`ea_split.split(12, ...)`, `out/ea_split_series12.json`): the
  same series with psi = S(12) on its own stored b, m = 8 to 12, gives the steps -2.083e-5, -1.696e-5, -1.400e-5, -1.174e-5,
  with t_m m² = -1.687e-3, -1.696e-3, -1.694e-3, -1.690e-3. So the m^-2 law belongs to the response family, not to one
  psi, and the steps barely depend on psi (by less than 0.3 per cent between S(12) and S(14)). From m = 10 on, |t_m m²|
  falls slightly in both series, so the asymptotic power is a little above 2 and the tail of the rule (q = 2.02) is, if
  anything, slightly too large.
- The depth ladder is the cleanest direction: the step ratio is 0.2549, 0.2541, 0.2536, 0.2533 over four fourfold steps (five pairs).
  So the deep part converges like 1/kappa. The new pair has no quadrature check of its own; its step ratio fitting the
  run is the check G4 asks for in its place.
- Three quarters of u is the response tail. A sharper value needs a response that converges faster in m. A fit of
  F(m) = F_inf + C/m + D/m² to the clean series would also help, but it is a new rule. Running m higher with the same
  single pair is blocked by rounding (F(13) fails already).
- This value is the first one for E'_A in this task. It is not compared with anything yet: the comparisons with R3 and
  with P06 come after all my numbers are pushed.

## 5. E_B and E_C: groundwork (run 2); E_D not started

P06's weights for 2³S₁: E_B = (2/3) <Q_B^j (E − H)^{-1} Q_B^j>, E_C = (1/3) <Q_C^j (E − H)^{-1} Q_C^j>,
E_D = (1/3) <Q_D^ij (E − H)^{-1} Q_D^ij>, with H_B = Q_B.s, H_C = Q_C.(sigma1 − sigma2)/2, H_D = Q_D^ij s^i s^j.

- `derive_pe.py` (SymPy; f's partials as independent symbols, chain rule through the three distances,
  then the frame r1 = (0, 0, a), r2 = (b, e, c)): (1) lap_a[(r1 x r2) f] = (r1 x r2)[lap_a f + 2 f_a/r_a
  + 2 f_r/r], so H[(r1 x r2) f] = (r1 x r2)[H f − f_1/r1 − f_2/r2 − 2 f_r/r]; (2) (r1/r1³) x grad1 f =
  −(r1 x r2) f_r/(r1³ r) and (r2/r2³) x grad2 f = (r1 x r2) f_r/(r2³ r); (3) (r/r³) x (grad1 ∓ grad2) f
  = (r1 x r2)(f_1/r1 ∓ f_2/r2)/r³. Control: the S-form Laplacians of ops.py come out too, and two
  wrong variants are rejected (`tests/test_r3c_derive_pe.py`).
- Hence Q_B psi = −i (r1 x r2) G_B, G_B = (Z/4)(psi_r/r)(1/r2³ − 1/r1³) − (3/4)(psi_1/r1 − psi_2/r2)/r³,
  and Q_C psi = −i (r1 x r2) G_C, G_C = −(Z/4)(psi_r/r)(1/r1³ + 1/r2³) + (1/4)(psi_1/r1 + psi_2/r2)/r³.
  For the triplet psi, G_B is even under exchange (³Pᵉ) and G_C odd (¹Pᵉ).
- `pe.py`: exact S and H (rationals times pi², S7 integrals) for F_k = (r1 x r2)[phi_k ± phi_k(2,1)],
  summed over the three components, with the weight |r1 x r2|² = r1² r2² − (r1² + r2² − r²)²/4.
  Tests (`tests/test_r3c_pe.py`): H, built from a non-symmetric formula, is exactly symmetric for both
  signs and two exponent pairs; single elements of S and H agree with my quadrature to 1e-10.
  Plausibility (no cited value used): with the pair (1, 1) the lowest ³Pᵉ level is −0.710 498, −0.710 500 1,
  −0.710 500 15 at Omega 4, 6, 8, the known size of helium's bound 2p² ³Pᵉ state.
- `run_ebc.py`: b_k = ∫ |r1 x r2|² f_k G by my quadrature (double), E_X = weight b^T (E S − H)^{-1} b in
  320-bit arb. E − H is negative definite on both spaces (lowest P-even levels near −0.71 and above −0.5),
  so no projection is needed. **No value yet.** Two trials (single pair (5/2, 4/5), 'std' quadrature,
  psi of single Omega 8; printed, not saved): E_B = −0.012 98 (Omega 2, N = 10) and −0.015 32
  (Omega 4, N = 35); the noise probe (1e-13 on b) moves them by 1e-14. They only show that the code
  runs and that convergence is slow without large exponents. I stopped the E_C trials to free the CPU
  for the E'_A points.
- What the next run must know: the response to Q_B psi tends at r1 = 0 to a constant times
  (r1-hat x r2), which (r1 x r2) r1^a with a ≥ 0 cannot represent; terms with a = −1 would need S7
  integrals with index −2 (finite, but not in the shared code). So, as for E'_A: a ladder of inner
  exponents (`PAIRS` in run_ebc.py mirrors L and L5), a rule written and pushed first, then the points.
- E_D: needs a ³Dᵉ basis (three channels: the traceless parts of r1^i r1^j, r2^i r2^j and
  r1^i r2^j + r2^i r1^j, times functions of r1, r2, r). Not started.

## 5b. Run 5: the pruned P-even ladder for E_B and E_C (code and tests; no point yet)

`run_ebc.py` now builds, for both P-even spaces, a response basis of rule EA-3's shape (`ladder_basis`, kind 'P'):
the smooth pair (5/2, 4/5) with a + b + c <= n, the steep pairs of L5 with caps n - 1 to n - 5, pruned as in
P (a, c <= 2 for the pair 10; a, c <= 1 for the others), and deep pairs (kappa, 4/5) with a + b + c <= 3 (or
`--deepcap`), a, c <= 1. Sizes, the same for both signs: 291 (n = 8), 339 (n = 8 with D4), 462 (n = 10), 510
(n = 10 with D4). New quadrature names as in `run_ea_sep.py` (ladder3, ladder4, ladder5).
Tests (`tests/test_r3c_ebc_ladder.py`, 4): counts, pruning and nesting; and, on a small psi, the value of both
E_B and E_C falls as the nested basis grows (n = 1, n = 2, n = 2 plus a deep pair), and stays negative.

Why this shape: psi comes from its own state file, so E_B and E_C always had separate bases. E - H is negative
definite on the P-even spaces, so for a fixed psi the value is monotone in the response basis, and the depth
direction should behave as for E'_A (the response tends to a constant times r1-hat x r2 at r1 = 0, so the part
missed below r1 = 1/kappa_max should fall about fourfold per fourfold step; a rough expectation, not used).

Plan for the next run: (1) criteria for a trial, pushed before it (monotone steps; the noise probe, 1e-13 on the
double-precision b; a reading of the depth ratio); (2) the trial with psi = S(10): n = 8 with D = none, D1, D2,
D3, and n = 10 with D3, for E_B and E_C (about 10 minutes of one core per point at N = 300 to 500, by the cost
of the E'_A points); (3) rule EB-1 for both terms, written and pushed before its points, with a psi series as
in EA-3. If the noise probe fails, b in long double as for E'_A.

## 5c. Run 5: a first E_B and E_C trial on the P-even ladder; criteria fixed before its points

Pushed before its four points were started. psi = S(10); `run_ebc.py <S(10)> <B|C> 6 P ladder3 [--deep=10240]`:
the P-even ladder of 5b at n = 6 (N = 160), without and with one deep pair (N = 172). A diagnostic only: no
value of E_B or E_C is formed from it, and no comparison is made.
What will be read: (1) monotone: for each term, the point with the deep pair is not higher; (2) the noise probe
(relative 1e-13 on the double-precision b) moves each point by at most 1e-9 of its size, or long double is needed
for b, as for E'_A; (3) the size of the depth step against the value (no threshold).

Process note: the criteria commit (5e600dc, 22:11:20 UTC) was made before the four points were started
(22:11:21), but its push failed (unstaged edits blocked the pull) and went through at 22:11:29, after they had
started and before any of them finished (each took about 135 s).

Reading (`out/eb_single_10_P_6*_ladder3.json`, `out/ec_single_10_P_6*_ladder3.json`; estimates, not values):

| Term | n = 6, N = 160 | n = 6 + (10240), N = 172 | depth step | largest relative noise shift |
|---|---|---|---|---|
| E_B | -0.016 471 849 1 | -0.016 472 030 5 | -1.8e-7 | 3.3e-11 |
| E_C | -0.001 106 022 9 | -0.001 106 113 5 | -9.1e-8 | 5.7e-11 |

All three criteria pass: both steps fall; the noise probe moves each point by about 5e-11 of its size, so b in
double precision is enough here; the first depth step is small (1e-5 and 8e-5 of the value), far smaller than
for E'_A, where the source has a stronger singularity at the nucleus. So for E_B and E_C the degree and psi
directions will likely dominate.

## 5d. Run 5: the degree direction of the E_B and E_C trial; criteria fixed before its points

Pushed before its four points were started. psi = S(10), rule ladder3; the P-even ladder at n = 7 and 8 with the
pair (10240) (N = 233, 303), so with 5c the degree series n = 6, 7, 8 at one depth, for E_B and E_C. Read: each
step falls (nested bases); the noise probe as in 5c; the ratio of the two degree steps (no threshold). A
diagnostic only: no value, no comparison. The next run's rule EB-1 will say that it knows these points.

Reading of 5d (`out/e[bc]_single_10_P_[78]_deep10240_ladder3.json`; estimates, not values):

| Term | n = 6 (N = 172) | n = 7 (N = 233) | n = 8 (N = 303) | steps | ratio | largest relative noise shift |
|---|---|---|---|---|---|---|
| E_B | -0.016 472 030 5 | -0.016 788 313 6 | -0.017 032 124 3 | -3.16e-4, -2.44e-4 | 0.77 | 6.4e-10 |
| E_C | -0.001 106 113 5 | -0.001 106 651 5 | -0.001 106 982 3 | -5.4e-7, -3.3e-7 | 0.62 | 1.2e-9 |

Both series fall, as they must. **E_B converges slowly in degree** (ratio 0.77, steps of 3e-4 and 2e-4, 1 to 2 per cent of
the value): far more than its depth step. A likely cause, to be checked: G_B holds (psi_1/r1 - psi_2/r2)/r³, which
for the triplet psi goes like 1/r² as r = r12 -> 0, and powers of r12 follow the response there only slowly.
E_C, whose G_C has the + sign, converges faster. The noise probe passes for E_B and, narrowly, fails for E_C at
n = 8 (1.2e-9 against the 1e-9 of 5c): for larger n, b needs long double. For rule EB-1 (next run): a longer degree
series (n to 10 or 12, b in long double), and a test of the r12 behaviour of the response.

## 5e. Run 6: why E_B converges slowly in degree (analysis only; no new point)

Near the electron-electron coalescence (r = r12 -> 0, r1 and r2 -> R), the triplet psi goes like g(R) (r1 - r2) with
r1 - r2 ~ R-hat . r (r the vector r1 - r2), so psi_1 -> g and psi_2 -> -g there, and (psi_1/r1 - psi_2/r2) -> 2g/R stays
finite. The second term of G_B (section 5) is then about -(3/2) g/(R r³), and with r1 x r2 = -R x r the source is,
up to the factor -i, Q_B psi ~ (3/2) g (R-hat x r-hat)/r²: it grows like 1/r12² at the coalescence, with a P-wave angular factor in the
relative coordinate. The response chi of (E - H) chi = Q_B psi then tends there to a constant times (R-hat x r-hat):
for a P wave f(r) r-hat, -lap gives -(f'' + 2f'/r - 2f/r²) r-hat, and a constant f answers a 1/r² source. So the response
needs (r1 x r2)/r12-like terms. The P-even basis (r1 x r2) r1^a r2^b r12^c with c >= 0 cannot represent them, and the
degree series converges only slowly, as in 5d (ratio 0.77). In G_C the sum (psi_1/r1 + psi_2/r2) vanishes at the coalescence
(it goes like r1 - r2), so Q_C psi grows only like 1/r12 and its response is smoother there; that fits E_C's faster
convergence (ratio 0.62).

Routes for rule EB-1 (next run), to choose before any point:
- (a) add basis terms with c = -1. Their overlap and Hamiltonian integrals contain monomials whose single terms
  diverge (the weight |r1 x r2|² has an r^0 part), so the shared S7 integrals cannot be used term by term; it needs
  its own integrals.
- (b) remove the 1/r12² part of the source by a transformation, as H'_A does for E_A: write Q_B psi =
  Q'_B psi + (E - H) W psi with W psi ~ (r1 x r2) w(r1, r2) / r12 near the coalescence chosen so that Q'_B psi is
  finite there; then E_B = <Q'_B|(E - H)^{-1}|Q'_B> plus first-order terms in W. A SymPy derivation first.
- (c) keep the basis, lengthen the degree series (n to 12; b in long double) and accept a wide u from the slow tail.
A cheap test of the diagnosis before choosing: at fixed n, raise only the largest power of r12 in the response and
see whether that is where the degree steps come from. Checked in SymPy later in run 6 (`derive_eb_coal.py`, tests in
`tests/test_r3c_derive_eb_coal.py`): for every triplet psi = (r1 - r2) Phi(r1 + r2, r1 r2, r), psi_1/r1 - psi_2/r2 tends to
2 Phi/R at r1 = r2 and psi_1/r1 + psi_2/r2 vanishes there; and -lap(f(r) r-hat) = -(f'' + 2f'/r - 2f/r²) r-hat, so a
constant answers a 1/r² source. The remaining steps (the bound |r1 x r2| <= R r, the reduced mass 1/2) are elementary.
It only chooses what to test; no value rests on it.

## 5f. Run 7: E_B's source split into its two parts (a diagnostic; what will be read, fixed before its points)

G_B = G_B1 + G_B2 with G_B1 = (Z/4)(psi_r/r)(1/r2³ - 1/r1³) (the nucleus part) and G_B2 = -(3/4)(psi_1/r1 - psi_2/r2)/r³
(the electron-electron part, which grows like 1/r12² at the coalescence, 5e). `ebc_split.py` computes b for each part
on the points of 5c and 5d (psi = S(10), the P-even ladder at n = 6, 7, 8 with the pair 10240, quadrature ladder3)
and solves for E_B(1) = (2/3) b1^T (E S - H)^{-1} b1, E_B(2) the same with b2, and E_B(full) with b1 + b2.
What will be read: (1) E_B(full) must reproduce 5c and 5d (-0.016 472 030 5, -0.016 788 313 6, -0.017 032 124 3) within
1e-12; (2) the degree steps of E_B(1) and E_B(2) and their ratios. 5e predicts that E_B(2) carries the slow steps
(ratio near 0.77) and E_B(1) converges clearly faster. If E_B(1) is as slow, 5e's reading is wrong or incomplete.
A diagnostic only: no value of E_B is formed and nothing is compared.

Reading (criteria pushed in 348899e at 23:41:59 UTC; the three points started at 23:42:01; `out/ebsplit_single_10_P_*`;
estimates, not values):

| n | N | E_B(1), nucleus part | E_B(2), electron-electron part | cross term | E_B(full) |
|---|---|---|---|---|---|
| 6 | 172 | -7.818 83e-4 | -1.923 791e-2 | +3.547 76e-3 | -0.016 472 030 484 |
| 7 | 233 | -7.821 05e-4 | -1.954 842e-2 | +3.542 21e-3 | -0.016 788 313 577 |
| 8 | 303 | -7.822 08e-4 | -1.978 904e-2 | +3.539 13e-3 | -0.017 032 124 288 |
| steps 6 to 7, 7 to 8 | | -2.2e-7, -1.0e-7 | -3.105e-4, -2.406e-4 | -5.6e-6, -3.1e-6 | -3.163e-4, -2.438e-4 |
| ratio | | 0.47 | **0.775** | 0.56 | 0.771 |

- (1) E_B(full) reproduces the stored points of 5c and 5d within 5e-15. Passes.
- (2) **5e's reading holds.** The electron-electron part carries 98 per cent of each degree step, with the slow ratio
  0.775; the nucleus part converges fast (ratio 0.47, steps of 1e-7) and the cross term in between (0.56).
- For rule EB-1: a power-law tail on this basis (as in EA-5, from the last ratio of the full series) would be about
  8 times the last step, near -2.0e-3, or 12 per cent of E_B. So the basis must change where the electrons meet: route (a) or (b) of 5e. The nucleus part needs nothing new.

## 5g. Run 7: stored b vectors for E_C (no value; groundwork for rule EC-1)

E_C converges fast in degree (5d: ratio 0.62) and its source has no 1/r12² part (5e), so it can follow rule EA-5's
pattern. To save the next run the quadrature, `ebc_store_b.py` (tested in `tests/test_r3c_ebc_split.py`) computed and
stored, without solving, b of E_C on the largest response a rule would use: the P-even ladder at n = 10 with the four
deep pairs D4 at cap 3 (510 functions), quadrature ladder4, for psi = S(10), S(12) and S(14)
(`out/b_vectors/ebc_C_single_<m>_P_10_deep10240_40960_163840_655360_ladder4_b.npz`; started 23:54:32 UTC). No E_C value
has been formed from them.

Plan for rule EC-1 (to be written and pushed before any solve on these vectors): every point by subset solves of
(E S - H) y = b on nested subsets (no border needed: E - H is negative definite on the P-even space; exact S and H from
pe.py); a degree series n = 6 to 10 at D4 and psi = S(14); a depth series D0 to D4 at n = 10; a psi series S(10), S(12),
S(14) at the n = 10 response; noise probes (b is in double precision, so relative 1e-13 as in 5c, with an absolute
threshold well below the expected u); per direction twice the last step plus the larger of a geometric and a power-law
tail, as in EA-5. The rule must say that it knows 5c and 5d (E_C at n = 6, 7, 8 with one deep pair, psi = S(10)).

## 5h. Rule EC-1 for the value of E_C (run 7; fixed and pushed before any solve on the stored b)

What I knew when I wrote it: the E_C trial points of 5c and 5d (psi = S(10), ladder3: n = 6 without and with the pair
10240, n = 7 and 8 with it; steps -5.4e-7, -3.3e-7, ratio 0.62; the depth step at n = 6, -9.1e-8; relative noise 1.2e-9
at n = 8), the stored b of 5g (no value formed from them), everything about E'_A and E_B, and P06's published value
of E_C (Table II, re-transcribed in run 2).

Method (`ec_rule1.py`): F(m; n; Dk) = E_C with psi = S(m) on the P-even response ladder_basis(n, -1, Dk), Dk the first k
of the deep pairs (10240, 40960, 163840, 655360) at cap 3; subset solves of (E S - H) y = b on the stored b of psi
(`ebc_store_b.py`, ladder4, double precision), exact S and H, 320-bit arb, weight 1/3. No border: E - H is negative
definite on the P-even space. Noise of a point: the larger shift under two probes, relative 1e-13 on every b_k (seed 3,
as in run_ebc.py).

Points: F(14; n; D4), n = 6 to 10; F(14; n; Dk), n = 8, 9, 10, k = 0 to 3; F(10; n; D4) and F(12; n; D4), n = 8, 9, 10;
and, for the quadrature, F(10; 8; D1) on the ladder4 b against 5d's ladder3 point (-0.001 106 982 3; the stored value).
- Degree series at psi = S(14), D4: it ends at n*, the largest n in 8 to 10 such that every F(14; j; D4), j <= n, passes
  G1. Steps t_n = F(n) - F(n - 1); tail T_deg = the larger in size of the geometric tail t r/(1 - r) and the power-law
  tail (as in EA-5, with m* replaced by n*), r = t_n*/t_(n*-1).
- Depth series at n*: steps d_k = F(14; n*; Dk) - F(14; n*; D(k-1)), k = 1 to 4; T_d = d4 r_d/(1 - r_d), r_d = d4/d3.
- psi series at the response (n*, D4): s1 = F(12) - F(10), s2 = F(14) - F(12); T_psi = s2 r_psi/(1 - r_psi).
- Any pair of last steps both below 1e-10 in size counts as converged: that tail is 0 and no ratio is needed.
- dq = F(10; 8; D1) on ladder4 minus 5d's ladder3 value.

Guards (if one fails, there is no value; the next run writes a new rule and says that it knows these points):
- G1 rounding: noise <= 1e-9 (absolute) for every point used.
- G3 monotone: every t_n and d_k <= 1e-12.
- G4 depth: 0 < r_d < 0.9 (unless converged).
- G5 degree: 0 < r < (n* - 1)/n* and 0 < r' < 1 for the ratio before it (unless converged).
- G6 quadrature: |dq| <= 1e-8.
- G8 psi: s1, s2 of the same sign and r_psi < 0.9 (unless converged).

Value and u (an estimate): V = F(14; n*; D4) + T_deg + T_d + T_psi;
u = (2|t_n*| + |T_deg|) + (2|d4| + |T_d|) + (2|s2| + |T_psi|) + |dq| + d_noise, d_noise the largest noise of the points
used. Closeness to P06's value is not a criterion. No comparison is made in this task until all my numbers are pushed.

## 5i. Outcome of rule EC-1 (run 7)

Rule pushed in 3e40c4c (00:02:19 UTC); points started at 00:02:22 (25 subset solves, 8.5 minutes;
`out/ec_rule1_points.json`, `out/ec_rule1.json`). Estimates, in units of mα⁶:

| psi = S(14), D4 | n = 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| F | -0.001 106 145 6 | -0.001 106 683 9 | -0.001 107 013 1 | -0.001 107 222 2 | -0.001 107 360 3 |
| step | | -5.38e-7 | -3.29e-7 | -2.09e-7 | -1.38e-7 |
| ratio | | | 0.612 | 0.635 | 0.660 |

Depth at n = 10 (D0 to D4): steps -8.88e-8, -2.29e-8, -5.84e-9, -1.49e-9 (ratios 0.257, 0.256, 0.254). psi at (10, D4):
S(10) -0.001 107 362 64, S(12) -0.001 107 359 87, S(14) -0.001 107 360 32, so s1 = +2.78e-9 and s2 = -4.5e-10.
Largest noise 2.2e-10 (n = 10). dq = -3.6e-15: the ladder4 b reproduces 5d's ladder3 point.

**Outcome: no value. G8 fails**: the two psi steps differ in sign, and s1 is above the 1e-10 floor. Every other guard
passes (n* = 10). I did not change the rule.

Reading, after the outcome: the psi direction is tiny (a few 1e-9) next to the degree tail (the power-law tail would be
-4.1e-7). It need not be monotone: a new psi changes both E and the source. So the same-sign test with a 1e-10 floor
was too strict for this term. Rule EC-2 (next run) should bound such a direction by twice its largest step, with no
tail, when that is far below the other parts of u, and say that it knows these points. The degree steps fall more
slowly than geometrically (ratios 0.61, 0.64, 0.66 rising), as for E'_A, so the power-law tail fits there too.

## 5j. Rule EC-2 for the value of E_C (run 8; fixed and pushed before its two new check points were computed)

What I knew when I wrote it: all 25 points of rule EC-1 and its outcome (5i: no value, G8 failed on psi steps of
+2.78e-9 and -4.5e-10; every other guard passed, n* = 10), the trial points of 5c and 5d, everything about E'_A and
E_B, and P06's published value of E_C (re-transcribed in run 2). So EC-2 is not blind to its own points. What keeps
it honest: it changes only the treatment of the psi direction, which 5i found about 100 times smaller than the
degree part of u, as 5i proposed before this run; and it adds two check points that no rule has seen, one for the
new psi treatment and one for the degree tail, which carries most of u. Closeness to P06's value is not a criterion.

Kept from EC-1 unchanged (5h, `ec_rule1.py`): its points and their noise (`out/ec_rule1_points.json`), n* (G1), the
degree tail T_deg, the depth tail T_d, the guards G1, G3, G4, G5 and G6, dq, d_noise, and V and u except the psi part.

Changed: the psi direction. s1 = F(12) - F(10), s2 = F(14) - F(12) at (n*, D4); s_max = max(|s1|, |s2|);
U_deg = 2|t_n*| + |T_deg|, the degree part of u.
- If s_max <= 0.1 U_deg (a small psi direction): T_psi = 0 and the psi part of u is 2 s_max. No sign or ratio test:
  a new psi changes both E and the source, so F need not be monotone in psi.
- Otherwise EC-1's G8 and T_psi apply as written.

New check points (computed only after this rule is pushed; `ec_rule2.py points`):
- C16(n) = F(16; n; D4), n = 8, 9, 10: psi = S(16) (`solve_states.py 16 single`, 969 functions), its b on the same
  n = 10 D4 ladder with quadrature ladder4 (`ebc_store_b.py`), subset solves, noise probes as in EC-1.
- C11 = F(14; 11; D4): the b of the 103 functions that the n = 11 ladder adds (ladder4, psi = S(14) re-solved; its
  energy string must equal the one stored with run 7's b), joined to run 7's stored b; one solve on all 613
  functions, noise probes as in EC-1. The same matrix restricted to the n = 10 functions must reproduce EC-1's
  F(14; 10; D4) within 1e-13 (it is the same subset of exact S and H and the same b).

New guards (if one fails, there is no value; I will not change this rule after the check points are in):
- G9 psi check: s3 = C16(n*) - F(14; n*; D4) has |s3| <= 2 s_max, and the noise of C16(n*) is at most 1e-9.
- G10 degree check: with t_next = F(14; n* + 1; D4) - F(14; n*; D4) (C11 when n* = 10): -|t_n*| <= t_next <= 1e-12
  (the next step falls and is not larger than the last), F(14; n* + 1; D4) >= V - u (the next point stays inside
  the value's band), and its noise is at most 0.1 u.
- G11 reproduction: the C11 solve restricted to the n = 10 functions equals EC-1's F(14; 10; D4) within 1e-13, and the
  re-solved S(14) has the stored energy string.

Value and u (an estimate): V = F(14; n*; D4) + T_deg + T_d + T_psi; u = U_deg + (2|d4| + |T_d|) + U_psi + |dq| + d_noise,
with U_psi = 2 s_max (small psi) or 2|s2| + |T_psi| (otherwise). The check points enter neither V nor u. No
comparison is made in this task until all my numbers are pushed.

## 5l. Outcome of rule EC-2 (run 8)

Rule pushed in 5ad2d56 (00:20:02 UTC); its check points started at 00:20:05 (`ec_rule2.py points`, 8 minutes:
S(16)'s b on the n = 10 D4 ladder, 510 functions; the b of the 103 functions the n = 11 ladder adds; subset solves);
`out/ec_rule2_points.json`, `out/ec_rule2.json`, the new b in `out/b_vectors/`. Estimates, in units of mα⁶.

**Outcome: E_C = -0.001 107 766, u = 6.9e-7 (an estimate). Every guard passes.** n* = 10.

| Part | Value | Its part of u |
|---|---|---|
| F(14; 10; D4) | -0.001 107 360 32 | |
| degree tail T_deg (power law, q = 3.94; the geometric one is -2.7e-7) | -4.05e-7 | 2 x 1.38e-7 + 4.05e-7 = 6.81e-7 |
| depth tail T_d (ratio 0.254) | -5.1e-10 | 3.5e-9 |
| psi (small: s_max = 2.78e-9 <= 0.1 x 6.81e-7) | 0 | 2 s_max = 5.6e-9 |
| quadrature dq; d_noise | | 3.6e-15; 2.2e-10 |
| V; u | **-0.001 107 766 05** | **6.91e-7** |

The check points:
- G9 psi: C16(10) = -0.001 107 360 84, so s3 = F(16) - F(14) = -5.2e-10, inside the bound 2 s_max = 5.6e-9. Noise 2.2e-10.
- G10 degree: C11 = F(14; 11; D4) = -0.001 107 454 85, so the n = 11 step is -9.45e-8: it falls, it is smaller than the n = 10
  step, and the point lies inside [V - u, F(10)]. Its noise, 1.0e-8, is 50 times that at n = 10 (b in double precision),
  below the 0.1 u = 6.9e-8 the check allows, but above G1's 1e-9: so n = 11 could not have been a point of the value.
- G11: the C11 matrix restricted to the n = 10 functions gives EC-1's F(14; 10; D4) exactly (difference 0), and the
  re-solved S(14) has the stored energy string.

Reading, after the outcome: the step ratio at n = 11 is 0.6845; the power law fitted at n = 10 (q = 3.94) predicted
(10/11)^3.94 = 0.6869, a step of -9.49e-8 against the -9.45e-8 found. So the out-of-sample point supports the power-law
tail, which is two thirds of u. The new psi step (-5e-10) is smaller than both earlier ones, so the psi direction is
indeed tiny next to the degree tail. Not compared with anything yet.

## 5k. Run 8: a singular response function for E_B (route (b) of 5e, in variational form); a trial, criteria fixed before its points

Method (`eb_sing.py`; tests `tests/test_r3c_eb_sing.py`). Write E_B's electron-electron source part as G_B2 = -2B/r³ with
B = (3/8)(psi_1/r1 - psi_2/r2), and add to the P-even response basis (sign +1) one function with a free coefficient:
chi_s = (r1 x r2) y_s, y_s = B/r. By derive_pe.py's identity, (E - H)[(r1 x r2) y] = (r1 x r2)[(E - H) y + y_1/r1 +
y_2/r2 + 2y_r/r]; for y = B/r the radial Laplacian gives only B_rr/r (1/r is harmonic) and 2y_r/r = 2B_r/r² - 2B/r³.
So (E - H) chi_s carries exactly the 1/r³ term of G_B, for any psi (SymPy check in the test). What is left of the source
grows like 1/r² in G, as E_C's whole source does (5e), and E_C converges much faster (5i: ratios 0.61 to 0.66).
B is even under exchange, so chi_s lies in E_B's space. Its matrix elements are by quadrature, with the gradient form of
K = H - E (formula in `eb_sing.py`; it needs psi's second partials, which ops.py has). Checks, all passing:
(1) for ordinary P-even functions (both signs, a steep pair included) the quadrature form equals pe.py's exact
pi² (H - E S): relative 5e-12 on the test rule, 9e-16 on a finer one; (2) for chi_s itself, k(f_k, y_s) equals the
non-symmetric form Int w [(H_eff - E) f_k] y_s within 1e-8 (Green's identity; no boundary term survives);
(3) the augmented solve reproduces the plain one when the added function is an ordinary basis function, and adding
chi_s lowers the value on a small basis, as it must. With chi_s added the value still falls as the basis grows.

Trial (`eb_trial.py`; a diagnostic, no value of E_B is formed): psi = S(10), the ladder of 5d (n = 6, 7, 8 with the pair
10240), b by ladder3 as in 5d, chi_s's elements by ladder3 with q_levels = 30 (panels toward q = 1 down to 2^-30, for the
log singularity of k(y_s, y_s) at coalescence), and at n = 8 again by a finer rule. What will be read:
1. The plain values reproduce 5d (-0.016 472 030 5, -0.016 788 313 6, -0.017 032 124 3) within 1e-12.
2. At each n the value with chi_s is below the plain one (it must be).
3. The degree steps with chi_s and their ratio. 5e and the reasoning above predict steps at least 5 times smaller than
   the plain ones (-3.2e-4, -2.4e-4) and a ratio clearly below the plain 0.77, near E_C's 0.6. If not, this route does
   not cure the slow convergence, and rule EB-1 must use another (5e (a)).
4. The coefficient of chi_s in the solution: near 1 (within 10 per cent at n = 8), because the basis cannot hold the
   1/r12 part and chi_s answers the 1/r³ term of the source with coefficient exactly 1.
5. Noise: relative 1e-13 on b, a_k, alpha and beta moves each value with chi_s by less than 1e-9.
6. Quadrature: the finer rule moves the n = 8 value with chi_s by less than 1e-8.
Rule EB-1 (next run) will say that it knows these points.

Reading of the trial (criteria pushed in f95e553 at 00:26:57 UTC; started 00:27:00; `out/eb_trial_run8.json`; 12 minutes;
estimates, not values; in units of mα⁶, the weight 2/3 included):

| n | N (with chi_s) | plain | with chi_s | coefficient of chi_s | noise |
|---|---|---|---|---|---|
| 6 | 173 | -0.016 472 030 484 | -0.018 287 458 8 | 0.844 | 1.3e-11 |
| 7 | 234 | -0.016 788 313 577 | -0.018 335 710 2 | 0.829 | 2.2e-11 |
| 8 | 304 | -0.017 032 124 288 | -0.018 365 322 6 | 0.812 | 5.0e-11 |
| steps 6 to 7, 7 to 8 | | -3.16e-4, -2.44e-4 | **-4.83e-5, -2.96e-5** | | |
| ratio | | 0.77 | **0.61** | | |

1. Passes: the plain values equal the stored 5d points within 2e-14.
2. Passes: with chi_s each value is lower, by 1.8e-3, 1.5e-3, 1.3e-3.
3. Passes: the steps with chi_s are 6.6 and 8.2 times smaller than the plain ones, and their ratio is 0.61, as for E_C.
4. **Fails**: the coefficient of chi_s is 0.81 at n = 8, not within 10 per cent of 1, and it moves away from 1 as n grows.
5. Passes: noise at most 5e-11.
6. **Fails**: the finer rule moves the n = 8 value by -7.5e-6 (alpha by -9e-7 relative, beta by +1.1e-4 relative).
Reading, after the numbers: B = (3/8)(psi_1/r1 - psi_2/r2) grows like 1/r1 at the nucleus (psi_1 -> -Z psi there), so chi_s
also carries a r1-hat x r2 term at r1 -> 0 whose size is fixed by B, not by the source there. The basis cannot cancel it
(its functions vanish like r1), so the free coefficient is a compromise between the coalescence (which wants 1) and the
nucleus; that fits 4. The same 1/r1 behaviour makes the integrands of alpha and beta steep at the nucleus, which may
explain 6. Both point to the fix tried in 5m.

## 5m. Run 8: chi_s from B', finite at the nuclei; a second trial, criteria fixed before its points

B' = (3/4)(psi_1 - psi_2)/(r1 + r2) equals B wherever r1 = r2, so at every coalescence point, and stays finite where r1 or
r2 -> 0. With y' = B'/r the 1/r³ term still cancels exactly (it depends only on B at r = 0, where r1 = r2); what is left,
-2(B - B')/r³, is O(1/r²) because B - B' vanishes where r1 = r2. So the remaining source is again of E_C's kind.
(`eb_sing.ys_values(..., kind="sum")`; test: B' = B at r1 = r2, and B'/r stays finite as r1 -> 0 where B/r grows like 1/r1.)
Trial: `eb_trial.py <S(10)> sum`, everything else as in 5k. What will be read: criteria 1 to 6 of 5k, unchanged, and:
7. Against 5k: the n = 8 value with chi_s' is not higher than with chi_s by more than 1e-5 (chi_s' should do the
   coalescence job as well), and its degree ratio stays near 0.6.
If 4 and 6 now pass, rule EB-1 (next run) will use chi_s'; if not, the cause is elsewhere and the next run looks for it
before any rule. A diagnostic only: no value of E_B is formed.

Reading of the second trial (criteria pushed with bcd8071 at 00:41:58 UTC; the first push attempt failed on unstaged
edits, as in run 5, and the trial was started only after the push went through; `out/eb_trial_run8_sum.json`; 11 minutes;
estimates, not values; units of mα⁶, weight 2/3 included):

| n | N | plain | with chi_s' | coefficient of chi_s' | noise | against chi_s of 5k |
|---|---|---|---|---|---|---|
| 6 | 173 | -0.016 472 030 484 | -0.018 710 912 2 | 1.0082 | 3e-12 | -4.2e-4 |
| 7 | 234 | -0.016 788 313 577 | -0.018 716 221 3 | 1.0058 | 7e-12 | -3.8e-4 |
| 8 | 304 | -0.017 032 124 288 | -0.018 718 879 6 | 1.0039 | 1.2e-11 | -3.5e-4 |
| steps | | -3.16e-4, -2.44e-4 | **-5.3e-6, -2.7e-6** | | | |
| ratio | | 0.77 | **0.50** | | | |

1, 2, 5: pass (plain values equal 5d within 5e-16; each value with chi_s' is lower, by 1.7e-3 to 2.2e-3; noise at most
1.2e-11). 3: passes: the steps are 60 and 90 times smaller than the plain ones, ratio 0.50. 4: **passes**: the coefficient is
1.004 at n = 8 and moves toward 1 as n grows. 7: passes: chi_s' gives values lower than chi_s by 3.5e-4 to 4.2e-4, so it
does the coalescence job better. 6: **fails again**: the finer rule moves the n = 8 value by -9.6e-6. Almost all of it comes
from alpha and beta (alpha moves by -2.1e-5 relative, beta by +1.2e-4; (2/3)(2 d beta + d alpha) = -9.5e-6 with the
coefficient near 1), not from the a_k. So route (b) works for the coalescence, and what is left before rule EB-1 is the
quadrature of the two singular integrals. A plausible cause, not yet tested: near q = 1 the t = ln r interval reaches
ln(1 - q), about 20 units at q_levels = 30, and its 20 Gauss points must resolve both the rise of w near r = |r1 - r2| and
the structure near r = R; the integrands of alpha and beta stay O(1) in t down to r ~ |r1 - r2|, unlike those of b.

## 5n. Run 8: why the quadrature check of 5k and 5m failed: rounding in the weight w, not the rule (a study of integration accuracy; no E_B value)

`eb_quadstudy.py` computes only alpha and beta of chi_s' (psi = S(10)) on rules that refine one parameter of the trials'
rule (nR 10, nq 10, nr 20, graded0 20, q_levels 30) at a time. Run first with the code of the trials, where w was the
expanded r1² r2² - (r1² + r2² - r²)²/4 (`out/eb_quadstudy_run8.json`, `_b`, `_c`). Relative changes against that base, and
the change they imply for the n = 8 value, (2/3)(2 d beta + d alpha):

| refined | alpha | beta | value |
|---|---|---|---|
| nr 40 (t = ln r) | -1.3e-11 | +7.1e-11 | -6e-12 |
| graded0 28 (nuclei) | 1e-15 | 6e-16 | 6e-17 |
| nq 16 | +4.0e-7 | -2.2e-6 | +1.8e-7 |
| nR 14 | +7.6e-7 | -4.2e-6 | +3.5e-7 |
| q_levels 45 | **-7.7e-3** | **+4.2e-2** | **-3.5e-3** |

So my guess in 5m (the t direction) was wrong, and the q_levels change was far too large to be a quadrature error: near q = 1
the analytic integrand of beta in q only grows like ln(1/(1 - q)). The cause is rounding: where r and |r1 - r2| are both tiny,
the expanded w is a difference of terms of size r1² r2², so it keeps an absolute error near 1e-16 R⁴, and the integrands
of alpha and beta, about w/r⁴ there, magnify it. Deeper q panels (2^-40, 2^-45) reach smaller r and make it worse; that is
the "finer rule" of 5k and 5m (q_levels 40). Fix (`eb_sing.weight`): w = (r² - (r1 - r2)²)((r1 + r2)² - r²)/4, and c1, c2 in
the same factored way. Rerun with it (`out/eb_quadstudy_run8_stable_*.json`): q_levels 30, 40 and 45 now agree to 5e-13
(alpha) and 3e-12 (beta), a change of 1.5e-13 in the value; at q_levels 30 the expanded form had been off by 2.8e-7 and
1.6e-6 (1.3e-7 in the value). The trial values of 5k and 5m carry that 1e-7 error, far below their steps; their readings
stand except criterion 6, which measured the rounding. The gradient-form tests still pass.
The nq and nR rows above were measured with the expanded w; redone with the factored one at the end of run 8
(`out/eb_quadstudy_run8_stable_nq16.json`, `_nR14.json`) they move the value by -9e-14 and 1e-15. So those rows were
rounding too, and the trials' rule is converged to about 1e-13 in nR, nq and q_levels (nr and graded0: 6e-12 and less,
measured with the expanded w at the same q points). For rule EB-1: keep a quadrature guard on alpha, beta and b anyway. run_ebc.b_vector keeps the expanded w; it is
harmless there at q_levels 12 (smallest |r1 - r2| about 2.4e-4 R, and b's integrand is only about w/r³), but a rule that
raises q_levels for b should switch it too.

## 5o. Rule EB-1 for the value of E_B (run 9; fixed and pushed before any solve on its stored vectors)

What I knew when I wrote it: the plain E_B points of 5c, 5d and 5f (psi = S(10), ladder3, n = 6 to 8 with D1), the two
trials with chi_s and chi_s' (5k, 5m: with chi_s' the degree steps at n = 7, 8 are -5.3e-6 and -2.7e-6, ratio 0.50, the
coefficient 1.008 to 1.004, noise at most 1.2e-11), the quadrature study of 5n, everything about E'_A and E_C (rules and
outcomes, 4q, 4r, 5h to 5l), and P06's published value of E_B (Table II, re-transcribed in run 2). Closeness to it is not a
criterion. The stores for S(10), S(12), S(14) and for Q (below) were started at 01:23 UTC, before this rule was written; those
for S(16) and for the n = 11 functions start once S(16) is solved. They compute integrals only (no solve, no value), and no
E_B value of the rule's response spaces had been formed when the rule was pushed.

Method (`eb_rule1.py`). F(m; n; Dk) = E_B with psi = S(m) on the response spanned by run_ebc.ladder_basis(n, +1, Dk) (Dk the
first k of the deep pairs 10240, 40960, 163840, 655360 at cap 3) and chi_s' of 5m (`eb_sing` kind 'sum') with a free
coefficient; weight 2/3. With A = (E S - H) pi^2 exact (pe.py) on the subset, u = A^-1 b and v = A^-1 a:
F = (2/3)[b^T u - (beta + a^T u)^2/(alpha + a^T v)], the bordered form of eb_sing.augmented_solve (equal to it to 1e-13
in the test), solved in 320-bit arb, one factorization per subset. Stored vectors (`eb_store.py --kind=sum`): b by ladder4 (as
E_C's b; run_ebc.b_vector, unchanged), chi_s' elements a_k, alpha, beta by ladder4q30 (nR 10, nq 10, nr 20, graded0 24,
q_levels 30, the factored weight of 5n), on the n = 10 D4 ladder (510 functions), for psi = S(10), S(12), S(14) and, for a check
point, S(16). Noise of a point: the larger shift under two probes, relative 1e-13 on every b_k, a_k, alpha and beta (seed 3,
as in the trials).

Points (all subset solves): F(14; n; D4), n = 6 to 10; F(14; n; Dk), n = 8, 9, 10, k = 0 to 3; F(10; n; D4) and F(12; n; D4),
n = 8, 9, 10; the plain value of F(10; 8; D1) (b only), against 5d's stored ladder3 value -0.017 032 124 288 (dq_b); and
Q = F(10; 10; D4) with b by ladder5 (nR 12, nq 12, nr 24, graded0 28) and chi_s' by ladder4q40 (nR 10, nq 12, nr 20, graded0 24,
q_levels 40), against F(10; 10; D4) (dq).
Check points (they enter neither V nor u): C16(n) = F(16; n; D4), n = 8, 9, 10; C11 = F(14; 11; D4), from the stored n = 10
vectors joined with those of the 103 functions the n = 11 ladder adds (`eb_store.py ... --extra=10`), on an A built anew
for the joined basis; C11's restriction to the n = 10 functions (C11_repro10).

- Degree series at psi = S(14), D4: it ends at n*, the largest n in 8 to 10 such that every F(14; j; D4), j <= n, passes G1.
  Steps t_n; tail T_deg = the larger in size of the geometric and the power-law tail (EC-1's `tail`, unchanged).
- Depth series at n*: steps d_k, k = 1 to 4; T_d = d4 r_d/(1 - r_d), r_d = d4/d3.
- psi at (n*, D4): s1 = F(12) - F(10), s2 = F(14) - F(12), s_max = max(|s1|, |s2|), U_deg = 2|t_n*| + |T_deg|. As EC-2: if
  s_max <= 0.1 U_deg, T_psi = 0 and the psi part of u is 2 s_max (no sign test: chi_s' and the source both change with psi);
  otherwise s1, s2 of the same sign and r_psi = s2/s1 < 0.9, T_psi = s2 r_psi/(1 - r_psi), psi part 2|s2| + |T_psi|.

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 rounding: noise <= 1e-8 (absolute) for every point used. Not EC-1's 1e-9: E_B is 17 times E_C, the trials' degree steps
  (2.7e-6 at n = 8) put u near 1e-6 or more, and the noise enters u anyway.
- G3 monotone: every t_n and d_k <= 1e-12 (nested responses, one psi, one chi_s').
- G4 depth: 0 < r_d < 0.9 (unless converged). G5 degree: 0 < r < (n* - 1)/n* and 0 < r' < 1 (unless converged).
- G6 quadrature: |dq| <= 1e-8, |dq_b| <= 1e-8, and the noise of Q at most 1e-8.
- G7 the coefficient of chi_s' at (14; n*; D4) lies within 0.05 of 1 (5k's reasoning: chi_s' answers the 1/r12^3 term of the
  source exactly, so a coefficient far from 1 means it does something else).
- G8 psi: as above.
- G9 psi check: s3 = C16(n*) - F(14; n*; D4) has |s3| <= the psi part of u, and C16(n*)'s noise is at most 1e-8.
- G10 degree check: t_next = F(14; n* + 1; D4) - F(14; n*; D4) (C11 when n* = 10) has -|t_n*| <= t_next <= 1e-12; that point
  lies at or above V - u; its noise is at most 0.1 u.
- G11 reproduction: C11_repro10 equals F(14; 10; D4) within 1e-13; the n = 11 store has the same alpha and beta as the
  n = 10 store (relative 1e-14), no function of it is in the n = 10 store, and both and the cached S(14) have the energy
  string of the S(14) used with E_C's b (run 7).

Value and u (an estimate): V = F(14; n*; D4) + T_deg + T_d + T_psi; u = U_deg + (2|d4| + |T_d|) + (psi part) + |dq| + |dq_b|
+ d_noise, d_noise the largest noise of the points used. No comparison is made in this task until all my numbers are pushed.

## 5p. Outcome of rule EB-1 (run 9)

Rule pushed in 52f41c8 (01:28:37 UTC). Stores (`eb_store.py --kind=sum`, 26 to 36 minutes each on the shared 2-core machine):
S(10), S(12), S(14) and Q started at 01:23, S(16) and the n = 11 functions at 01:28:54. The solves (`eb_rule1.py points`)
started as each store finished (01:52 to 02:01) and ended at 02:04:46. Files: `out/eb_rule1_points_*.json`,
`out/eb_rule1.json`, the stores `out/b_vectors/eb_single_*_sum*.npz`. Estimates, in units of mα⁶, the weight 2/3 included.

**Outcome: no value. G10 fails**: the noise of the n = 11 check point C11, 4.4e-7, is above 0.1 u = 3.2e-7. Every other
guard passes (n* = 10). I did not change the rule. The rejected V and u are in `out/eb_rule1.json`; they are not a value.

| psi = S(14), D4 | n = 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|
| F | -0.018 710 730 5 | -0.018 716 029 1 | -0.018 718 672 8 | -0.018 720 070 5 | -0.018 720 850 3 |
| step | | -5.30e-6 | -2.64e-6 | -1.40e-6 | -7.80e-7 |
| ratio | | | 0.499 | 0.529 | 0.558 |
| coefficient of chi_s' | 1.0082 | 1.0058 | 1.0039 | 1.0024 | 1.0012 |
| noise | 3e-12 | 1.3e-11 | 4.2e-11 | 1.1e-10 | 9.5e-9 |

- Degree tail at n* = 10: power law, q = 5.54, T_deg = -1.36e-6 (the geometric one is -9.8e-7); U_deg = 2.9e-6.
- Depth at n = 10: steps -1.78e-7, -4.57e-8, -1.17e-8, -2.97e-9 (ratios 0.257, 0.256, 0.254); T_d = -1.0e-9.
- psi at (10, D4): S(10) -0.018 721 002 6, S(12) -0.018 720 888 3, S(14) -0.018 720 850 3, so s1 = +1.14e-7, s2 = +3.80e-8.
  Small (s_max <= 0.1 U_deg = 2.9e-7): no tail, psi part of u 2.3e-7.
- G6: dq = -1.4e-12 (b by ladder5 and chi_s' by ladder4q40, at (10; 10; D4)); dq_b = +3.2e-14 (the plain value at
  (10; 8; D1) on the ladder4 b against 5d's ladder3 point). G7: coefficient 1.0012. Largest noise of the points used 9.5e-9
  (n = 10), under G1's 1e-8.
- G9: C16(10) = -0.018 720 837 5, s3 = +1.28e-8, inside 2.3e-7 (noise 9.6e-9). G11: the C11 matrix restricted to n = 10 gives
  F(14; 10; D4) exactly; the n = 11 store has the same alpha and beta; the energy strings agree.
- G10: C11 = F(14; 11; D4) = -0.018 721 307 2, a step of -4.57e-7. It falls, it is smaller than the n = 10 step, and it lies
  inside the band; but its noise is 4.35e-7, above 0.1 u.

Reading, after the outcome:
- The rule failed on the reliability of its own check point, not on a sign of trouble in the series. The n = 11 step lies where
  the power law fitted at n = 10 predicted (ratio 0.586 against (10/11)^5.54 = 0.590). But at this noise the check is weak:
  the probe shift is as large as the step. (The same test one degree lower, inside the rule's points: the power law fitted at
  n = 9, q = 5.41, predicts the n = 10 ratio 0.565; found 0.558.)
- The noise grows 50 to 90-fold per degree from n = 9 (1.1e-10, 9.5e-9, 4.4e-7), as E_C's did (5l: 2.2e-10 at n = 10,
  1.0e-8 at n = 11). It is the shift under the relative 1e-13 probe of double-precision inputs; the solve is in 320-bit arb.
  So at n = 11 the ladder is too ill-conditioned for that probe.
- The coefficient of chi_s' falls toward 1 as 5k argued: 1.0082, 1.0058, 1.0039, 1.0024, 1.0012, and 1.0002 at n = 11.
- The psi direction is small and regular: +1.14e-7, +3.80e-8, then +1.28e-8 to S(16) (ratios 0.33, 0.34). It raises E_B.
- With chi_s' the degree steps are 200 times smaller than the plain ones at n = 10 (-7.8e-7 against -1.56e-4).
- For rule EB-2 (next run; it must say that it knows these points): a degree check point whose noise is small next to u.
  Routes: (a) b and a_k summed in long double, as for E'_A, with a probe matched to that precision; (b) prune
  near-dependent functions from the n = 11 ladder, as the P family did for E'_A; (c) keep EB-1 and replace only G10's noise
  test, with a new check point no rule has seen. The diagnostic below says which input carries the noise.

Diagnostic after the outcome (outside any rule; written and run after 5p's outcome; `eb_noise_split.py`,
`out/eb_noise_split_run9.json`; no E_B value is formed). The probes of EB-1, applied to one input at a time, on the S(14) stores
(the n = 11 matrix restricted as needed):

| response | b only | a_k only | alpha, beta only | all three (EB-1's probes) |
|---|---|---|---|---|
| n = 10 (511) | 7.6e-12 | 4.2e-9 | 1.8e-14 | 4.3e-9 |
| n = 11 (614) | 2.1e-9 | 3.8e-7 | 1.8e-14 | 4.4e-7 |

So the noise is carried by the coupling a_k = k(f_k, y_s') of chi_s' to the basis, not by b: the Schur complement
alpha + a^T A^-1 a is a small difference when the basis nearly holds the smooth part of chi_s'. (The n = 10 row differs from
EB-1's 9.5e-9 for F(14; 10; D4) only because the probe draws run over 613 entries here.) For rule EB-2 this points to a_k:
summed in long double with a probe to match, or chi_s' made nearly orthogonal to the smooth basis so that the Schur
complement is not a small difference.

A second look after the outcome (numpy only, no solve, no value): how far the stored inputs of psi = S(10) move between the
two rules of the quadrature point Q (a_k: ladder4q30 against ladder4q40; b: ladder4 against ladder5). The real input changes
are not uniformly small: a_k moves by up to 3.1e-7 relative for the deepest pair (655360; 2.4e-8 for 163840, 2.5e-9 for
40960, 1e-12 or less for the pairs up to 640), and b by up to 6.9e-10 for the smooth pair's high powers of r (c = 7 to 9).
110 of the 510 a_k and 496 of the 510 b_k move by more than the probe's 1e-13. Yet the value at (10; 10; D4) moves by only
1.4e-12 (dq), against the probe's 9.5e-9. So the random 1e-13 probe is a test of conditioning, not a model of the real
input errors: those sit in directions the value hardly feels (the deep pairs carry depth steps of 1e-9 and less). For rule
EB-2 the direct test of the check point is the same as for Q: C11 on two rules (and a_k in long double for the rounding
part), with the random probe kept as a separate, stated conditioning test.

That test, as a diagnostic at psi = S(10) (outside any rule, after the outcome; `eb_c11_quad.py`, `out/eb_c11_quad_run9.json`;
the b and chi_s' elements of the 103 functions the n = 11 ladder adds, stored on both rules, 5 and 8 minutes; no value
formed): changing both rules moves the n = 11 point by -7.1e-12 (n = 10: -1.4e-12, the dq of EB-1, as it must be), while the
random probe moves it by 4.3e-7 (n = 10: 4.3e-9). So the real quadrature error of the n = 11 point is about 60,000 times
smaller than the probe shift that made G10 fail. Not measured yet: the rounding part of a_k (a long-double sum against the
double one), which the probe was meant to cover. Rule EB-2 can rest G10 on these two direct tests.

## 5q. Rule EB-2 for the value of E_B (run 10; fixed and pushed before any solve on its new stores)

What I knew when I wrote it: every point of rule EB-1 and its outcome (5p and `out/eb_rule1.json`: n* = 10; every guard
passes but G10, on its noise clause; the rejected V and u are in that file, u about 3.2e-6), the diagnostics after it (5p:
the probe noise sits in a_k; at psi S(10) the stored inputs of the two rule pairs differ by up to 3e-7 relative while the
value moves by 1.4e-12; `eb_c11_quad.py` at psi S(10): changing both rule pairs moves the n = 11 point by -7.1e-12, the
probe by 4.3e-7), and everything before. The two stores this rule adds were started at 02:30:44 UTC, before it was
written; they compute integrals only (no solve, no value). S(14) was solved again for them (`solve_states.py 14 single`;
the cache is not kept in git); G12 checks its energy string.

Why a new rule. G10's third clause asked the check point C11 for a probe noise of at most 0.1 u. The probe (random relative
1e-13 changes of every input) measures conditioning, not the real errors of the inputs: at psi S(10) the inputs of the two
rule pairs differ by more than 1e-13 in 110 of the 510 a_k, yet the n = 11 point moves by 7e-12, against the probe's 4.3e-7,
because the real errors sit in directions the value hardly feels. The direct test of a point's input error is the one G6
already uses for the value: every input recomputed on the second, finer rule pair, and the point solved again on the same
matrix. It covers rounding too: the two pairs evaluate every integrand at different points, so their rounding errors are
independent (run 8's rounding in w showed up exactly so, 5n). What it cannot see is an error both pairs share: a wrong
formula (the tests of eb_sing against exact matrices and by Green's identity cover those) or psi itself (G8, G9).

Rule EB-2 (`eb_rule2.py`, tests `tests/test_r3c_eb_rule2.py` on made-up points and a small real basis): rule EB-1 as
written, applied by `eb_rule1.apply` to EB-1's stored points (`out/eb_rule1_points_*.json`, none recomputed), with two
changes.
- G10, third clause: instead of C11's probe noise, its real input error e11 = C11' - C11 must have |e11| <= 0.1 u. C11' is
  C11 with every input on G6's second rule pair (b by ladder5, chi_s' by ladder4q40) at psi S(14): `eb_store.py --kind=sum`
  for the n = 10 D4 ladder and, with `--extra=10`, for the 103 functions the n = 11 ladder adds; joined as for C11 and
  solved on the same matrix, in one factorization with the first pair's inputs and EB-1's two probes. The first two
  clauses stay (-|t_10| <= t_next <= 1e-12; C11 >= V - u). C11's probe noise is reported, not tested. (If n* were below
  10, G10 would stay EB-1's; n* is 10.)
- G12, added: the same rule change at the value's base point, e10 = F'(14; 10; D4) - F(14; 10; D4) from that solve, has
  |e10| <= 1e-8 (G6's bound); the second-pair stores are consistent (the same functions in the same order as the first
  pair's; the same alpha and beta in their n = 10 and n = 11 stores, relative 1e-14; the energy string of the first pair's
  stores and of the S(14) cache); and the first-pair values of the solve reproduce EB-1's C11 and F(14; 10; D4) within
  1e-13.
- V is EB-1's V; u is EB-1's u plus |e10|. So a value under EB-2 is EB-1's rejected V with that u: this rule adds tests,
  not a number. I will not change it after its points are in.

## 5s. Outcome of rule EB-2 (run 10)

Rule pushed in 369a09b (02:33:14 UTC). Stores on the second rule pair at psi S(14) (`eb_store.py --kind=sum`, integrals
only): the n = 10 D4 ladder (510 functions, 739 s) and the 103 functions of n = 11 (`--extra=10`, 532 s), both started at
02:30:44, after S(14) was solved again (the same energy string as before, G12). The joined solve (`eb_rule2.py points`,
169 s) started at 02:44:30. Files: `out/eb_rule2_points.json`, `out/eb_rule2.json`, the two stores in `out/b_vectors/`.
Estimates, in units of mα⁶, the weight 2/3 included.

**Outcome: a value. E_B = -0.018 722 22 mα⁶, u = 3.2e-6** (V = -0.018 722 215 3, u = 3.17e-6; an estimate). Every guard
passes, G1 to G12.

- The real input error of the check point: C11 = -0.018 721 307 192 on the first rule pair, C11' = -0.018 721 307 190 on
  the second, so e11 = +2.7e-12, against 0.1 u = 3.2e-7. C11's probe noise (4.35e-7) is 160,000 times larger. At the base
  point e10 = +2.3e-12 (bound 1e-8). The second-pair stores are consistent, and the joined solve reproduces EB-1's C11 and
  F(14; 10; D4) exactly. Between the two rule pairs the coefficient of chi_s' at n = 11 moves by 1.5e-8, the value
  without chi_s' by 6e-12.
- V and u are EB-1's (5p), with |e10| added to u. V = F(14; 10; D4) + T_deg + T_d + T_psi = -0.018 720 850 3 - 1.364e-6
  - 1.0e-9 + 0. u = 2.92e-6 (degree: 2|t_10| + |T_deg|) + 7.0e-9 (depth) + 2.29e-7 (psi, 2 s_max) + 1.5e-12 (dq, dq_b)
  + 9.5e-9 (noise) + 2.3e-12 (e10). The degree part is 92 per cent of u.
- G10's other clauses: t_next = -4.57e-7 lies in [-7.80e-7, 1e-12], and C11 lies above V - u = -0.018 725 384.

Reading:
- The degree extrapolation is now checked one degree out: the n = 11 step (-4.57e-7) is where the power-law tail fitted at
  n = 10 put it (-4.60e-7, 5p), and the real error of its inputs is 1e-5 of that step. u is 2.3 times the tail.
- The random probe stays a fair test of conditioning: at n = 11 the ladder is ill-conditioned (relative 1e-13 random
  changes move the point by 4e-7), but the inputs' real errors, quadrature and rounding together, move it by 3e-12.
- Not compared with anything yet.

## 5r. Run 10: P06's spin factors checked, and groundwork for E_D (no E_D value)

- `derive_weights.py` (SymPy, explicit 4 x 4 spin matrices; tests `tests/test_r3c_derive_weights.py`). With
  Q_D^ij = (1/2)(delta^ij/r^3 - 3 r^i r^j/r^5), P06's H_D = (1/4)(sigma_1.sigma_2/r^3 - 3 sigma_1.r sigma_2.r/r^5) equals
  Q_D^ij s^i s^j exactly, on all four spin states (the factors 1 and 1/4 are rejected). For each triplet state (M = 1, 0,
  -1) the spin factors are w_B = 2/3, w_C = 1/3 and w_D = 1/3, the weights P06 prints for 2³S₁, and the H_B-H_C cross
  factor <s^a d^b> is 0. The one input not derived: for an S state psi, <psi|A^a R B^b|psi> is isotropic (delta^ab/3 for
  vectors, Pi^{kl,ij}/5 for symmetric traceless tensors), by rotational invariance. Rules EB-1, EC-1 and EC-2 took the
  weights 2/3 and 1/3 from P06; this checks them.
- `derive_de.py` (SymPy, derive_pe.py's chain rule; tests `tests/test_r3c_derive_de.py`, with controls). The response to
  Q_D psi lives on three D-even channels P[t_c] f_c: t_1 = r1 r1, t_2 = r2 r2, t_3 = r1 r2 + r2 r1, P the traceless part.
  H(P[t_1] f) = P[t_1](H f - 2 f_1/r1 - 2 f_r/r) + P[t_3] f_r/r (the same with 1 and 2 swapped), and
  H(P[t_3] f) = P[t_3](H f - f_1/r1 - f_2/r2 - 2 f_r/r) + 2 (P[t_1] + P[t_2]) f_r/r. The source is
  Q_D psi = -(3/2)(P[t_1] + P[t_2] - P[t_3]) psi/r^5. The contractions P[t_a]:P[t_b] are polynomials in r1, r2, r (listed in
  the script), so the exact overlaps and H elements reduce to S7 integrals, as in pe.py.
- `de.py` (tests `tests/test_r3c_de.py`): exact S and H (S7 integrals, rationals times pi^2) on an antisymmetric ³Dᵉ basis
  of two kinds, F_k = P[t_1] phi_k(1, 2) - P[t_2] phi_k(2, 1) and G_k = P[t_3][phi_k(1, 2) - phi_k(2, 1)], from the couplings
  and contractions above. H comes out exactly symmetric (two exponent pairs, one with alpha = beta), and a wrong coupling
  (K_31 = f_r/r) breaks that. Plausibility, no cited value: with the pair (1/3, 2) the lowest ³Dᵉ level is -2.055 625 1
  (20 functions) and -2.055 633 7 (70 functions), falling, just below the hydrogenic -2 - 1/18 = -2.055 556 of helium's
  1s3d ³D (the core's polarization lowers it). Since that level lies above E(2³S), E - H is negative definite here too.
- What E_D needs next: b by quadrature, and care where the electrons meet. There psi vanishes linearly, so Q_D psi grows like
  1/r^2 and the response tends to a direction-dependent limit that powers r^c with c >= 0 cannot form: E_B's situation
  (5e). A singular function like chi_s' (its (E - H) image carrying the 1/r^2 term exactly) is the route that worked for
  E_B (5m to 5q). Then a rule before any value, as for E_C.
- `run_ed.py` (tests `tests/test_r3c_run_ed.py`): b_k = Int F_k : Q_D psi by quadrature, with w_a = P[t_a] : P[r r] in forms
  that keep their accuracy where the electrons meet (tested there at separations down to 1e-7, against explicit 3 x 3
  tensors and against de.CONTRACTIONS), and E_D = (1/3) b^T (E S - H)^-1 b on de.py's exact matrices.

## 5t. Run 10: a first E_D trial; what it is read for, fixed before its points (a diagnostic, no value)

What I knew: no E_D number of my own; P06's printed E_D (Table II, transcribed blind in run 2), which is not a criterion.
Trial (`ed_trial.py`): psi = S(10); response = de.py's basis on the single pair (5/2, 4/5), kinds 1 and 3, Omega = 4 to 8
(N = 70 to 330) as nested subsets; b on the rule ladder4q30 and, as a quadrature check, on ladder4q40; two noise probes
(relative 1e-13 on b). Read for:
1. The series falls as Omega grows (nested responses, E - H < 0). A rise of more than 1e-12 means a fault in the code.
2. The step ratios. E_D's source grows like 1/r^2 where the electrons meet, and the response there has a direction-
   dependent limit that these functions cannot form (5r), so I expect slow convergence, like E_B's plain series (ratio
   about 0.77, 5d), not E_C's (about 0.6). Ratios near 0.6 or below would say the coalescence matters less than I think.
3. Rounding: the probes move each value by less than 1e-3 of the last step.
4. Quadrature: ladder4q40 against ladder4q30 changes each value by less than a tenth of the last step.
None of this forms a value; a rule for E_D comes later, with whatever the trial shows is needed (deep pairs are not
expected to matter: Q_D has no term at a nucleus).

## 5u. Run 10: the E_D trial of 5t (read after 5t was pushed; no value)

Criteria pushed in cccea74 (02:55:34 UTC). b stored from 02:55:41 (`out/b_vectors/ed_single_10_de8_ladder4q30.npz` and
`..._ladder4q40.npz`, 110 s and 167 s), then solved (43 s): `out/ed_trial_run10.json`. Estimates in mα⁶, weight 1/3
included.

| Omega | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| N | 70 | 112 | 168 | 240 | 330 |
| E_D, trial | -0.002 903 388 | -0.003 224 387 | -0.003 406 612 | -0.003 499 123 | -0.003 573 452 |
| step | | -3.21e-4 | -1.82e-4 | -9.25e-5 | -7.43e-5 |
| ratio | | | 0.568 | 0.508 | 0.803 |
| noise | 4.5e-15 | 1.2e-14 | 8.1e-15 | 1.5e-13 | 3.2e-13 |
| ladder4q40 - ladder4q30 | -2.5e-17 | -6.5e-18 | -3.6e-17 | 3.2e-16 | 2.2e-15 |

- Criteria 1, 3 and 4 pass: the series falls at every step; the probes move it by at most 3.2e-13 (4e-9 of the last
  step); the finer rule by at most 2.2e-15.
- Criterion 2: the convergence is slow, as expected. The ratios are irregular (0.57, 0.51, then 0.80), and the last step is
  still 2 per cent of the value. A degree tail from these points would be several times the last step, far above 1e-6.
- Reading: as for E_B, the plain degree series cannot give E_D to the accuracy needed; the response needs a function with
  the direction-dependent limit where the electrons meet. A lead for the next run, to be derived in SymPy (no hand
  algebra): with y a function of r alone, derive_de.py's identities give H(P[r r] y) = P[r r](-y_rr - 6 y_r/r + V y), so
  chi_D = P[r r] y with y about psi/(4 r^3) would carry the 1/r^2 part of the source -(3/2) P[r r] psi/r^5; but psi's
  dependence on r1 and r2 adds terms through the other channels that may be of the same order there. Settle that
  first, as 5k and 5m did for E_B, then a trial with chi_D, then rule ED-1.

## 5v. Run 11: E_D's coalescence function, derived in SymPy; its matrix elements (no E_D value)

- The lead of 5u was incomplete. Near the coalescence the source -(3/2) P[r r] psi/r^5 is, with psi = (r1 - r2) Phi,
  -(3/2) Phi P[r^ r^](R^ . r^)/r^2 (R = (r1 + r2)/2). Its angular factor holds an l = 3 part, T3 . R^, and an l = 1 part,
  (1/5) P[R^ r^ + r^ R^]; -lap_r of a constant times an l-harmonic is l(l + 1)/r^2 times it. Answering each part gives
  chi_D = (Phi/8)[P[r^ r^](R^ . r^) + P[R^ r^ + r^ R^]], that is
  **chi_D = (1/8)[P[r r] psi/r^3 + P[t_1 - t_2](psi_1 - psi_2)/((r1 + r2) r)]** (t_1 - t_2 = R r + r R; psi_1 - psi_2 -> 2 Phi
  and r1 + r2 -> 2R at the coalescence). This reasoning only chose what to check; the check is code.
- `derive_ed_coal.py` (SymPy; tests `tests/test_r3c_derive_ed_coal.py`): with Phi's partials as independent symbols and T
  applied through derive_de.py's channel identities, T chi_D - (3/2) P[r r] psi/r^5 is built as a tensor in a frame that
  approaches the coalescence along every direction of a plane through r1 (the rest by rotation; the lengths scaled to
  r1 = 1 by homogeneity). Every one of its 76 coefficients is O(1/r): what is left of the source grows only like 1/r, as
  E_C's whole source does. Controls, each leaving a 1/r^2 part: 5u's lead P[r r] psi/(4 r^3) alone; the right first term
  alone; the second term with factor 1/4; c_y = 1/7; no chi_D. The kinetic cross terms and the channel couplings were
  what 5u's lead missed: they are of the same order at the coalescence.
- `ed_sing.py` (tests `tests/test_r3c_ed_sing.py`, slow): chi_y = P[r r] psi/(8 r^3) and chi_z = P[M] (psi_1 - psi_2)/
  (8 (r1 + r2) r), M = r1 r1 - r2 r2, both antisymmetric, bounded and finite at the nuclei. a_k = Int chi : (H - E) F_k by
  Green's identity, with (H - E) F_k from de.py's couplings and the exact partials of F_k, and chi contracted through
  w_c = P[t_c] : P[r r] (run_ed) and v_c = P[t_c] : P[M] in forms stable where the electrons meet (v_1 = u1 (r1^2 + p) -
  ds r1^2/3, v_2 = u2 (p + r2^2) - ds r2^2/3, v_3 = (4/3) p ds; tested against de.CONTRACTIONS); beta = Int chi : Q_D psi;
  alpha (2 x 2, for chi_y and chi_z) by a Cartesian gradient form built point by point in a frame whose vectors are formed
  without cancellation. Tests: the gradient form equals de.py's exact pi^2 (H - E S) on ordinary functions (relative
  4e-6, 6e-10, 1e-14 on three rules of growing size, so the formula is exact and the rest is quadrature), a 10 per cent
  error in the tensor derivatives is rejected, a_k by Green's identity equals the gradient form for chi_y and chi_z, b
  equals run_ed.b_vector, and alpha is positive definite.

## 5w. Run 11: a second E_D trial, with chi_D; what it is read for, fixed before any solve (a diagnostic, no value)

What I knew: run 10's trial (5u: the plain series -0.002 903 388 to -0.003 573 452 at Omega 4 to 8, steps -3.21e-4,
-1.82e-4, -9.25e-5, -7.43e-5); P06's printed E_D (Table II, transcribed blind in run 2), which is not a criterion. The two
stores (`ed_trial2.py store ladder4q30` and `ladder4q40`; integrals only, no solve) were started at 03:34:47 UTC, before this
was written. Trial (`ed_trial2.py`): run 10's psi (S(10)) and basis (Omega = 4 to 8, 330 functions), plus chi_D with one free
coefficient ('one'), and chi_y, chi_z with one each ('two'); bordered solves in 320-bit arb, two noise probes (relative
1e-13 on every input). Read for:
1. The plain values reproduce 5u within 1e-12, and the new store's b equals run 10's stored b within 1e-12 relative.
2. With chi_D every value is below the plain one, and 'two' is not above 'one' (nested spaces, E - H < 0).
3. The degree steps with chi_D ('one'): at least 5 times smaller than the plain ones at Omega 7 and 8, and their ratio
   clearly below the plain 0.80 (near E_C's 0.6 or E_B's 0.5 with chi_s'). If not, chi_D does not cure the slow convergence.
4. The coefficient of chi_D within 0.1 of 1 at Omega = 8 (5v: chi_D answers the 1/r^2 part with coefficient exactly 1). In
   'two', the coefficients of chi_y and chi_z are read (no threshold): both near 1 would confirm both parts of 5v.
5. Noise: the probes move each value by less than 1e-9.
6. Quadrature: ladder4q40 against ladder4q30 changes each value with chi_D by less than 1e-8.
None of this forms a value; rule ED-1 comes after it, with a psi series, deep pairs if needed, and a degree check.

## 5x. Run 11: the E_D trial of 5w (read after 5w was pushed; no value)

5w was pushed in d50223f (03:35:11 UTC); the stores had started at 03:34:47 (integrals only: ladder4q30 822 s, ladder4q40
1030 s, sharing the CPU with the fast tests). The solve (one factorization per subset, tested against a direct bordered
solve) ran first on the ladder4q30 store alone (03:50, `out/ed_trial2_run11_q30only.json`), then on both (03:52,
`out/ed_trial2_run11.json`); the values agree exactly. Estimates in mα⁶, weight 1/3 included.

| Omega | N | plain | with chi_D ('one') | coef | with chi_y, chi_z ('two') | coefs (y, z) |
|---|---|---|---|---|---|---|
| 4 | 70 | -0.002 903 388 4 | -0.003 745 241 2 | 0.642 | -0.003 759 650 0 | 0.871, 0.550 |
| 5 | 112 | -0.003 224 387 3 | -0.003 767 745 4 | 0.648 | -0.003 782 725 7 | 0.896, 0.535 |
| 6 | 168 | -0.003 406 611 8 | -0.003 782 852 6 | 0.666 | -0.003 796 188 3 | 0.910, 0.535 |
| 7 | 240 | -0.003 499 122 9 | -0.003 798 671 8 | 0.697 | -0.003 810 480 9 | 0.938, 0.548 |
| 8 | 330 | -0.003 573 452 1 | -0.003 817 089 6 | 0.780 | -0.003 822 586 7 | 0.943, 0.643 |
| steps 5 to 8 | | -3.21e-4, -1.82e-4, -9.25e-5, -7.43e-5 | **-2.25e-5, -1.51e-5, -1.58e-5, -1.84e-5** | | -2.31e-5, -1.35e-5, -1.43e-5, -1.21e-5 | |

1. Passes: the new store's b equals run 10's within 5.5e-16 relative; the plain values equal 5u's within 8e-15.
2. Passes: every value with chi_D is below the plain one (by 2.4e-4 at Omega 8), and 'two' is below 'one'.
3. **Fails.** The steps with chi_D are 14, 12 and 5.8 times smaller than the plain ones at Omega 5 to 7, but only 4.0 times
   at Omega 8, and they do not shrink (ratios 0.67, 1.05, 1.16).
4. **Fails.** The coefficient of chi_D is 0.78 at Omega 8 and drifts (0.64 to 0.78). In 'two', chi_y's moves toward 1
   (0.87 to 0.94) while chi_z's stays far from it (0.55 to 0.64).
5. Passes: noise at most 6.3e-12. 6. Passes: ladder4q40 changes each value by at most 4.4e-14.

Reading, after the numbers. chi_D does what 5v says at the coalescence: it takes 2.4e-4 off E_D at Omega 8, several times the
plain series' last steps. But the basis cannot follow it elsewhere. The steps stay flat while the coefficients drift, so each degree step mostly moves the
coefficients. A likely cause, not yet tested, is chi_z's long range. Where one electron is far (r1 large), chi_z = P[M] z
tends to about P[r1^ r1^] (psi_1 - psi_2)/8, as large as psi_1 itself, while the true response there falls like the source,
psi/r^3. The basis (no negative powers) must cancel that excess, so the solve shrinks chi_z's coefficient (0.64). E_B's
chi_s' has (r1 x r2)/((r1 + r2) r) in the same place, which falls like 1/r1; that fits its coefficient near 1 (5m). chi_y
= P[r r] psi/(8 r^3) falls like psi/r there, which fits its better coefficient. A fix to test first: a damping factor of r
alone that is 1 + O(r) where the electrons meet, for example 1/(1 + gamma r)^k, on y and z. By the product rule it
should not change the 1/r^2 cancellation of 5v (T(g chi) - g T chi is O(1/r) for such g, and (g - 1) times the source is
O(1/r)), but that is reasoning, not yet code. The SymPy check of derive_ed_coal.py with a symbolic gamma ran more than 10
minutes and was stopped; with numbers for gamma it ran more than 2.5 minutes and was stopped too. Both were dropped from
this run. The next run should let that check finish, or simplify the expressions first.
A second possible cause: at the next order the residual source holds the angular factor P[r^ r^](R^ . r^) times 1/r,
whose l = 3 part answers as r Y_3, which polynomials cannot form either. Settle it in SymPy before a rule. Either way
there is no rule ED-1 yet.

## 5y. Run 12: chi_D damped far from the coalescence; a third E_D trial, what it is read for, fixed before any store or solve (a diagnostic, no value)

What I knew: 5x (run 11: with undamped chi_D the 'one' coefficient drifts 0.64 to 0.78, the steps are -2.25e-5, -1.51e-5,
-1.58e-5, -1.84e-5; 'two' gives chi_y 0.94, chi_z 0.64 at Omega 8); P06's printed E_D (Table II, transcribed blind in run 2),
which is not a criterion.
- 5x's fix, checked in SymPy (`derive_ed_coal.check_damping`, 25 s; tests `tests/test_r3c_ed_damp.py`): for g(r) analytic at
  r = 0 with g(0) = 1, T(g chi_D) - src = (T chi_D - src) + sum_n g_n T(r^n chi_D) (T is linear), and T(r^n chi_D) is
  O(r^(n - 2)) for n = 1, 2, 3 (eps^2 times every coefficient has order >= n; control: n = 0 keeps the 1/r^2 part). So g chi_D
  still leaves only an O(1/r) source. The terms beyond n = 3 follow by the same power count (not checked). Run 11's slow
  attempt put the rational g itself into SymPy; the power series avoids that.
- Code: `ed_sing.damp` (g = (1 + gamma r)^-k and g'), `damped_parts` ((g f)_r = g f_r + g' f), `a_beta_damped` and
  `alpha_damped` (every damping in one pass). Tests: without damping they equal run 11's b_and_a and alpha_matrix; with it,
  Green's identity (a_k from chi's values alone) equals the gradient form, and dropping the g' f term is rejected.
- Trial (`ed_trial3.py`): 5w's trial (psi = S(10), run 10's basis, Omega = 4 to 8, run 10's stored plain b) for eight
  dampings, chosen now and not changed: none (run 11's chi_D) and (gamma, k) = (1/4, 1), (1/2, 1), (1, 1), (1/4, 2), (1/2, 2),
  (1, 2), (1/2, 3). Where one electron is far, g chi_y falls like psi/r^(1 + k) and g chi_z like psi/r^k. 'one': g chi_D with
  one free coefficient; 'two': g chi_y and g chi_z with one each. Stores on ladder4q30 and ladder4q40 (integrals only), then
  one solve.

Read for (Omega 4 to 8; steps are differences of consecutive Omega):
1. The undamped store equals run 11's (a_y, a_z, beta, alpha within 1e-12 relative), and its values equal 5x's within 1e-12.
2. Every damped 'one' value is below the plain value; 'two' is not above 'one'.
3. A damping cures the slow convergence if its 'one' steps at Omega 7 and 8 are each at least 5 times smaller than the plain
   ones (|step| <= 1.85e-5 and <= 1.49e-5) and shrink (step(7)/step(6) < 0.8 and step(8)/step(7) < 0.8).
4. And if its 'one' coefficient is within 0.1 of 1 at Omega 8 and moves by less than 0.05 from Omega 6 to 8.
5. Noise: the probes move each value by less than 1e-9. 6. Quadrature: ladder4q40 changes each value by less than 1e-8.
What follows, fixed now. If some damping passes 3 and 4, chi_z's long range was the main cause, and rule ED-1 will use the one
of those with the smallest |step at Omega 8| (ties: smaller k, then smaller gamma), fixed in the rule before its points. If none
passes but the coefficient moves toward 1 as the damping grows, the long range is part of the cause and the rest is looked for
next (5x's second cause, the l = 3 part at the next order). If the damping changes little, the cause is elsewhere. Read
without a threshold: the spread of the Omega-8 'one' values over the dampings that pass 3 and 4. None of this forms a value.

## 5z. Run 12: the E_D trial of 5y (read after 5y was pushed; no value)

5y was pushed in 12c5c24 (04:16:05 UTC); the stores started at 04:16:12 (integrals only; ladder4q30: a 771 s, alpha 353 s;
ladder4q40: a 969 s, alpha 494 s; four at once on 4 cores). The solve ran first on the ladder4q30 stores alone (04:32,
`out/ed_trial3_run12_q30only.json`), then on both (04:34, `out/ed_trial3_run12.json`); the values agree exactly.
`ed_trial3.py read` applies the criteria. Estimates in mα⁶, weight 1/3 included; 'one' steps in units of 1e-5.

| damping (gamma, k) | 'one' at Omega 8 | steps, Omega 5 to 8 | ratios at 7, 8 | coef at 6, 8 | 'two' at Omega 8 | coefs (y, z) at 8 |
|---|---|---|---|---|---|---|
| none (run 11) | -0.003 817 090 | -2.25, -1.51, -1.58, -1.84 | 1.05, 1.16 | 0.666, 0.780 | -0.003 822 587 | 0.943, 0.643 |
| (1/4, 1) | -0.003 831 272 | -3.26, -1.98, -1.97, -0.84 | 0.99, 0.43 | 0.923, 0.962 | -0.003 831 273 | 0.963, 0.960 |
| (1/2, 1) | -0.003 828 919 | -4.56, -2.90, -2.31, -0.99 | 0.80, 0.43 | 1.012, 1.010 | -0.003 828 934 | 1.019, 0.999 |
| (1, 1) | -0.003 824 671 | -7.44, -4.55, -2.82, -1.52 | 0.62, 0.54 | 1.107, 1.071 | -0.003 825 196 | 1.130, 1.002 |
| (1/4, 2) | -0.003 823 017 | -6.51, -4.29, -3.05, -1.46 | 0.71, 0.48 | 1.015, 1.008 | -0.003 823 069 | 1.025, 0.986 |
| (1/2, 2) | -0.003 818 088 | -11.75, -6.93, -3.81, -2.32 | 0.55, 0.61 | 1.097, 1.067 | -0.003 819 033 | 1.147, 0.973 |
| (1, 2) | -0.003 809 022 | -18.09, -9.73, -4.62, -3.26 | 0.47, 0.71 | 1.199, 1.150 | -0.003 813 213 | 1.360, 0.955 |
| (1/2, 3) | -0.003 811 893 | -17.89, -9.64, -4.63, -3.18 | 0.48, 0.69 | 1.146, 1.111 | -0.003 814 694 | 1.269, 0.952 |

The plain series is 5u's (-0.003 573 452 1 at Omega 8; steps -9.25e-5 and -7.43e-5 at Omega 7 and 8).
1. Passes: the undamped store equals run 11's within 9.5e-14 relative (a_y, a_z; beta 3.6e-16, alpha 8.5e-15), and its values
   equal 5x's within 2.8e-14.
2. Passes for every damping.
3. **Fails for every damping.** The step at Omega 7 is never 5 times below the plain one (at best 3.3 times, (1, 1)); the
   gentlest dampings also fail the ratio at Omega 7 ((1/4, 1): 0.99).
4. Passes for (1/4, 1), (1/2, 1), (1, 1), (1/4, 2), (1/2, 2); fails for none, (1, 2) and (1/2, 3) (coefficients 0.78, 1.15, 1.11).
5. Passes: noise at most 6.3e-12. 6. Passes: ladder4q40 changes each value by at most 5.7e-14.

Outcome, by 5y's fixed reading: no damping passes 3 and 4, so none is chosen for a rule. The coefficient moves toward 1 as
the damping grows (0.78 undamped, 0.96 at (1/4, 1), 1.01 at (1/2, 1)), and beyond it for strong damping: chi_z's long range
was part of the cause, as 5x guessed. With gentle damping both parts come near 1 in 'two' ((1/2, 1): 1.019 and 0.999),
which confirms both terms of 5v. Reading, after the numbers: the damping trades the long range for the middle range. Strong
damping gives regular ratios ((1, 1): 0.61, 0.62, 0.54, like E_C's) but large early steps and coefficients above 1; gentle
damping gives small last steps but irregular ones. For a fixed psi every value lies above the exact second-order sum
(E - H < 0 on the response space), so the exact sum on psi = S(10) is below -0.003 831 27, the lowest point; the Omega-8
values of the five dampings that pass 4 spread over 1.3e-5. A single fixed damping shape is the limit; 5aa lets the solve
choose the radial shape.

## 5aa. Run 12: a fourth E_D trial, chi_y and chi_z times a flexible factor of r; what it is read for, fixed before its store and any solve (a diagnostic, no value)

What I knew: everything of 5y's trial (its outcome, 5z, is written after this section is pushed; in short: no damping passes
5y's criteria 3 and 4 together; gentle damping brings the coefficients to about 1, but the degree steps at Omega 7 and 8 stay
above a fifth of the plain ones). P06's printed E_D, which is not a criterion.
Trial (`ed_trial4.py`): family K_m, m = 1, 2, 3: the 2m functions g_j chi_y and g_j chi_z (j = 1 to m, g_j = (1 + r/2)^-j), each
with a free coefficient. The span is (1 + r/2)^-m times polynomials of degree m - 1 in r: the solve picks the radial shape,
and from m = 2 the span holds r chi_y and r chi_z, the next order where the electrons meet (5x's second cause). K_1 is 5y's
'two' at (1/2, 1). a and beta come from 5y's stores; the cross terms of alpha from a new store (`ed_sing.alpha_family`,
ladder4q30 and ladder4q40). Two noise probes as before. Tests: alpha_family's diagonal blocks equal alpha_damped's, the
general bordered solve equals run 11's for two functions.
Read for (steps as in 5y):
1. K_1 equals 5y's 'two' at (1/2, 1) within 1e-12, and alpha_family's diagonal blocks equal 5y's alpha within 1e-12 relative.
2. Nested: K_3 <= K_2 <= K_1 at each Omega (within 1e-12).
3. K_3's degree steps at Omega 7 and 8 at least 5 times smaller than the plain ones and shrinking (5y's criterion 3).
4. At Omega 8 in K_3, the sum of the coefficients of chi_y, and that of chi_z (their values where the electrons meet), each
   within 0.1 of 1.
5. Noise below 1e-9 (the g_j are not far from dependent). 6. ladder4q40 changes each value by less than 1e-8.
7. Read without a threshold: the steps in m at Omega 8 (K_2 - K_1, K_3 - K_2).
What follows, fixed now: if K_3 passes 1 to 6, rule ED-1 will use this family (gamma = 1/2, m = 3), with m as one more direction
of the rule. If not, no rule yet; the next trial is chosen from what fails. None of this forms a value.

## 5ab. Run 12: the E_D trial of 5aa (read after 5aa was pushed; no value)

5aa was pushed in d1626f1 (04:36:24 UTC); the alpha_family stores ran right after (ladder4q30 132 s, ladder4q40 221 s), then one
solve on both (04:41, 84 s, `out/ed_trial4_run12.json`). Estimates in mα⁶, weight 1/3 included; steps in units of 1e-6.

| | Omega 4 | 5 | 6 | 7 | 8 | steps, Omega 5 to 8 | ratios | coef sums at 8 (y, z) |
|---|---|---|---|---|---|---|---|---|
| K_1 | -0.003 724 776 | -0.003 767 877 | -0.003 796 081 | -0.003 819 054 | -0.003 828 934 | -43.1, -28.2, -23.0, -9.9 | 0.65, 0.81, 0.43 | 1.019, 0.999 |
| K_2 | -0.003 762 765 | -0.003 791 562 | -0.003 809 215 | -0.003 825 330 | -0.003 833 045 | -28.8, -17.7, -16.1, -7.7 | 0.61, 0.91, 0.48 | 1.211, 0.916 |
| K_3 | -0.003 813 135 | -0.003 831 268 | -0.003 839 855 | -0.003 843 595 | -0.003 845 414 | **-18.1, -8.6, -3.7, -1.8** | **0.47, 0.44, 0.49** | 0.955, 1.022 |

1. Passes: K_1 equals 5z's 'two' at (1/2, 1) exactly, and alpha_family's diagonal blocks equal 5y's alpha exactly (the same
   arithmetic on the same points).
2. Passes: K_3 < K_2 < K_1 at every Omega (each m-step at most -4.1e-6).
3. Passes: K_3's steps at Omega 7 and 8 (-3.74e-6, -1.82e-6) are 25 and 41 times smaller than the plain ones, ratios 0.44, 0.49.
4. Passes: at Omega 8 the coefficient sums are 0.955 (chi_y) and 1.022 (chi_z).
5. Passes: noise at most 1.5e-12. 6. Passes: ladder4q40 changes each value by at most 8.4e-15.
7. The steps in m at Omega 8: K_2 - K_1 = -4.1e-6, K_3 - K_2 = -1.24e-5. They grow.
Outcome, by 5aa's fixed reading: rule ED-1 will use this family (gamma = 1/2, m = 3), with m as one more direction of the rule.
Reading, after the numbers: K_3's degree series is the first regular one for E_D (ratios near 0.47, like E_B's with chi_s'),
and its coefficient sums are near 1. But the m direction is not converged: its second step is three times its first, and
seven times K_3's last degree step. So m = 3 cannot be the rule's end point; the m direction must be seen to converge first
(5ac). The individual coefficients are large and of alternating sign (chi_z's: 5.6, -16.7, 12.2 at Omega 8), because the g_j
are nearly dependent; the noise stays at 1.5e-12. K_3 at Omega 8 lies 1.4e-5 below the lowest point of 5z.

## 5ac. Run 12: a fifth E_D trial, the family of 5aa to m = 5; what it is read for, fixed before any solve (a diagnostic, no value)

What I knew: 5ab. Its stores (`ed_trial5.py`, integrals only: a and beta of g_4 chi and g_5 chi, alpha_family for j = 1 to 5, on
ladder4q30 and ladder4q40) were started at 04:42:58 UTC, before this section was written; no solve on them has been made.
Trial: K_m for m = 1 to 5, everything else as 5aa. Read for:
1. K_1 to K_3 equal 5ab's within 1e-12, and the new alpha store's first 6 x 6 block equals 5aa's within 1e-12 relative.
2. Nested: K_5 <= K_4 <= K_3 at every Omega (within 1e-12).
3. The m direction at Omega 8: the steps K_4 - K_3 and K_5 - K_4 shrink (|K_5 - K_4| < 0.8 |K_4 - K_3| < 0.8 |K_3 - K_2|).
4. K_5's degree steps at Omega 7 and 8 pass 5y's criterion 3, and its coefficient sums at Omega 8 lie within 0.1 of 1.
5. Noise below 1e-9 (the g_j grow more nearly dependent with m). 6. ladder4q40 changes each value by less than 1e-8.
What follows, fixed now: if 1 to 6 pass, rule ED-1 will use this family with m as a direction (its end point and check
point chosen in the rule, before its points). If 3 fails, the powers (1 + r/2)^-j are not a good radial family, and the next
run tries another (for example r^j (1 + r/2)^-k with one k, or a second gamma) in a new trial, before any rule. If 5 fails, the
family must be made less dependent first. None of this forms a value.

## 5ad. Run 12: the E_D trial of 5ac (read after 5ac was pushed; no value)

5ac was pushed in 7f973b5 (04:43:39 UTC); the stores had started at 04:42:58 (integrals only; ladder4q30: a 718 s, alpha 304 s;
ladder4q40: a 882 s, alpha 438 s). The solve ran first on the ladder4q30 stores alone (04:55, `out/ed_trial5_run12_q30only.json`),
then on both (04:59, `out/ed_trial5_run12.json`); the values agree exactly. Estimates in mα⁶, weight 1/3 included; steps in
units of 1e-6.

| | Omega 4 | 5 | 6 | 7 | 8 | steps, Omega 5 to 8 | ratios | coef sums at 8 (y, z) |
|---|---|---|---|---|---|---|---|---|
| K_3 | -0.003 813 134 | -0.003 831 267 | -0.003 839 855 | -0.003 843 595 | -0.003 845 414 | -18.1, -8.6, -3.7, -1.8 | 0.47, 0.44, 0.49 | 0.955, 1.022 |
| K_4 | -0.003 820 879 | -0.003 835 609 | -0.003 842 361 | -0.003 844 769 | -0.003 845 844 | -14.7, -6.8, -2.4, -1.1 | 0.46, 0.36, 0.45 | 1.016, 0.991 |
| K_5 | -0.003 821 132 | -0.003 835 869 | -0.003 842 514 | -0.003 844 883 | -0.003 845 924 | **-14.7, -6.6, -2.4, -1.0** | **0.45, 0.36, 0.44** | 0.976, 1.001 |

Steps in m at Omega 8: K_2 - K_1 = -4.11e-6, K_3 - K_2 = -12.4e-6, K_4 - K_3 = -0.430e-6, K_5 - K_4 = -0.080e-6 (at Omega 4:
-38.0, -50.4, -7.7, -0.25, in 1e-6; they shrink at every Omega from m = 3 on).
1. Passes: K_1 to K_3 equal 5ab's exactly, and the new alpha store's first 6 x 6 block equals 5aa's exactly.
2. Passes: every m-step at every Omega is negative (at most -8.0e-8).
3. Passes: |K_5 - K_4| = 8.0e-8 < 0.8 x 4.3e-7, and |K_4 - K_3| = 4.3e-7 < 0.8 x 1.24e-5.
4. Passes: K_5's steps at Omega 7 and 8 (-2.37e-6, -1.04e-6) are 39 and 71 times smaller than the plain ones, ratios 0.36 and
   0.44; its coefficient sums at Omega 8 are 0.976 and 1.001.
5. Passes: noise at most 6.2e-12 (K_5). 6. Passes: ladder4q40 changes each value by at most 8.4e-15.
Outcome, by 5ac's fixed reading: rule ED-1 will use this family (g_j = (1 + r/2)^-j times chi_y and chi_z, free coefficients),
with m as a direction; its end point and check point are chosen in the rule, before its points.
Reading, after the numbers: the m direction needs three terms and then converges fast (a factor 5 to 30 per term at Omega 8).
The degree series at m = 5 falls by a factor of about 0.4 per step, near E_B's with chi_s'. The individual coefficients of
K_5 are large and of alternating sign (up to 132 in size), so the g_j are nearly dependent; the noise (6e-12) shows the 320-bit
solve copes, but a rule should watch it. For orientation only (not a value, no rule): a geometric tail from K_5's last step
(ratio 0.44) is about -0.8e-6, so on psi = S(10) the sum is near -0.003 846 7; the psi direction is not yet tested.
What rule ED-1 still needs: psi = S(12), S(14) (and a check psi), the degree direction to Omega 9 or a check point there, the
m direction to 6 as a check, and the stores for each psi (about 15 minutes per rule and psi on one core).

## 5ae. Rule ED-1 for the value of E_D (run 13; fixed and pushed before any solve on its new stores)

What I knew when I wrote it: every E_D trial (5t to 5ad; the last, 5ad, at psi = S(10): K_5 = -0.003 845 924 at Omega 8, degree
steps -14.7, -6.6, -2.4, -1.0 (1e-6), steps in m at Omega 8 -4.11e-6, -12.4e-6, -0.430e-6, -0.080e-6, coefficient sums 0.976
and 1.001, noise 6.2e-12, ladder4q40 - ladder4q30 4e-15), rules EB-1 and EB-2 and their outcomes (5o to 5s), and P06's printed
E_D (Table II, transcribed blind in run 2). Closeness to it is not a criterion. S(12), S(14), S(16) were solved again
(`solve_states.py m single`; energies only) and the seven stores below were started at 05:06:04 UTC, before this rule was
written. They compute integrals only (no solve, no value), and no E_D value on S(12), S(14) or S(16) had been formed when the
rule was pushed.

Method (`ed_rule1.py`). F(p; Omega; m) = E_D with psi = S(p), on the response space spanned by de.de_set(Omega, 5/2, 4/5)
(kinds 1 and 3; 330 functions at Omega 8, 440 at Omega 9) and the family K_m of 5aa (g_j chi_y, g_j chi_z, j = 1..m,
g_j = (1 + r/2)^-j), every coefficient free; weight 1/3 (P06's, checked in 5r). With A = (E S - H) pi^2 exact (de.py) on the
subset and E psi's energy, F is the bordered value of ed_trial4.bordered_general (b^T u - g^T C^-1 g), solved in 320-bit arb,
one factorization per subset. Noise of a point: the larger shift under two probes, relative 1e-13 on every input (b, a, beta,
alpha; seed 3, ed_trial4.probe). Inputs: for S(12), S(14), S(16), `ed_store.py` on ladder4q30 (b by run_ed.b_vector, a and beta
by ed_sing.a_beta_damped, alpha by ed_sing.alpha_family; j up to 6 for S(14), up to 5 otherwise; for S(14) also the 110
functions of total degree 9); for S(10), run 12's stores (ed_trial5.inputs, ladder4q30 and ladder4q40).

Points (subset solves): F(14; Omega; 5), Omega = 4 to 8; F(14; 8; m), m = 1 to 5; F(10; 8; 5) and F(12; 8; 5); Q = F(10; 8; 5)
with every input on ladder4q40 (run 12's stores), dq = Q - F(10; 8; 5).
Check points (they enter neither V nor u): C16 = F(16; 8; 5); C9 = F(14; 9; 5), on an A built anew for the 440 functions, the
S(14) [0, 8] store joined with its degree-9 store, and C9_repro8, the same solve restricted to Omega <= 8; Cm6 = F(14; 8; 6).

- Degree series at psi = S(14), m = 5: steps t_O = F(14; O; 5) - F(14; O - 1; 5), O = 5 to 8; tail T_deg = the larger in size of
  the geometric and the power-law tail at Omega* = 8 (EC-1's `tail`, unchanged); U_deg = 2|t_8| + |T_deg|.
- m series at psi = S(14), Omega 8: steps mu_m = F(14; 8; m) - F(14; 8; m - 1), m = 2 to 5; tail T_m geometric from mu_5 and
  mu_4 (EC-1's `tail`, kind 'geo'); U_m = 2|mu_5| + |T_m|.
- psi at (8, 5): s1 = F(12) - F(10), s2 = F(14) - F(12), s_max = max(|s1|, |s2|). As EB-1: if s_max <= 0.1 U_deg, T_psi = 0 and
  the psi part is 2 s_max (no sign test: chi and the source both change with psi); otherwise s1, s2 of the same sign and
  r_psi = s2/s1 < 0.9, T_psi = s2 r_psi/(1 - r_psi), psi part 2|s2| + |T_psi|.

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 rounding: noise <= 1e-8 (absolute) for every point used (the degree and m series, the psi points, Q).
- G2 reproduction: F(10; 8; 5) by this rule's code equals 5ad's K_5 at Omega 8 (`out/ed_trial5_run12.json`) within 1e-13;
  C9_repro8 equals F(14; 8; 5) within 1e-13; every new store of a psi carries the energy string of that psi's cache file; the
  degree-9 store of S(14) has the same beta as its [0, 8] store (relative 1e-14) and none of its functions; the parts of each
  store cover its functions in de_set's order (`ed_store.join`).
- G3 monotone: every t_O and mu_m <= 1e-12 (nested responses, one psi).
- G4 m direction: 0 < mu_5/mu_4 < 0.9 (unless both are below 1e-10 in size).
- G5 degree: 0 < r < 7/8 and 0 < r' < 1, r = t_8/t_7, r' = t_7/t_6 (EC-1's test: a power-law tail must converge).
- G6 quadrature: |dq| <= 1e-8 and the noise of Q at most 1e-8.
- G7 coefficient sums: at (14; 8; 5) the sum of the 5 coefficients of the g_j chi_y, and that of the g_j chi_z (their values
  where the electrons meet, since g_j(0) = 1), each within 0.1 of 1 (5v: the coalescence fixes both at 1; 0.1 as in the trials).
- G8 psi: as above.
- G9 psi check: s3 = C16 - F(14; 8; 5) has |s3| <= the psi part of u, and C16's noise is at most 1e-8.
- G10 degree check: t_9 = C9 - F(14; 8; 5) has -|t_8| <= t_9 <= 1e-12; C9 >= V - u; C9's noise is at most 0.1 u.
- G11 m check: mu_6 = Cm6 - F(14; 8; 5) has -|mu_5| <= mu_6 <= 1e-12; Cm6 >= V - u; Cm6's noise is at most 0.1 u.

Value and u (an estimate): V = F(14; 8; 5) + T_deg + T_m + T_psi; u = U_deg + U_m + (psi part) + |dq| + d_noise, d_noise the
largest noise of the points used. There is no depth direction: the source Q_D psi has no term at a nucleus (5t), and the
degree series of one exponent pair is complete. What the rule cannot see: an error both quadrature rules share (the tests of
ed_sing against de.py's exact matrices and by Green's identity cover the formulas), and a second exponent pair (not tried).
No comparison is made in this task until all my numbers are pushed.

## 5af. Outcome of rule ED-1 (run 13)

Rule pushed in f8a03e9 (05:07:54 UTC). Stores (`ed_store.py`, integrals only, all on ladder4q30, four at a time on 4 cores;
each process also ran 4 BLAS threads, which slowed them): started at 05:06:04, alpha S(14) j <= 6 (680 s), ab S(16) (to
05:36:42), ab S(14) j <= 6 (to 05:34:00), ab S(12) (1546 s); then alpha S(16) (628 s), ab S(14) degree 9 (05:27:53 to
05:40:07), alpha S(12) (05:31:50 to 05:39:08). Solves (`ed_rule1.py points`, 50 to 93 s each) as each store finished: S(10) at
05:11, S(14) at 05:34, S(16) at 05:36, S(12) at 05:39, S(14) with degree 9 at 05:40. Files: `out/ed_rule1_points_*.json`,
`out/ed_rule1.json`, the stores `out/b_vectors/ed1_single_*`. Estimates in mα⁶, weight 1/3 included.

**Outcome: no value. G11 fails**: the m check point Cm6 = F(14; 8; 6) lies 2.35e-7 below F(14; 8; 5), three times the last
step in m (|mu_5| = 7.9e-8); the rule allows at most |mu_5|. Every other guard passes, G1 to G10. I did not change the rule.
The rejected V and u are in `out/ed_rule1.json` (V = -0.003 847 094, u = 3.4e-6); they are not a value.

| psi = S(14), m = 5 | Omega = 4 | 5 | 6 | 7 | 8 | 9 (C9, check) |
|---|---|---|---|---|---|---|
| F | -0.003 821 124 9 | -0.003 835 862 0 | -0.003 842 506 9 | -0.003 844 876 7 | -0.003 845 917 6 | -0.003 846 691 9 |
| step (1e-6) | | -14.74 | -6.645 | -2.370 | -1.041 | -0.774 |
| ratio | | | 0.451 | 0.357 | 0.439 | 0.744 |
| coefficient sums (y, z) | 1.009, 0.978 | 0.991, 0.991 | 0.986, 0.994 | 0.979, 0.999 | 0.976, 1.001 | 0.979, 1.002 |
| noise | 3.0e-13 | 5.7e-13 | 4.2e-13 | 2.6e-12 | 3.8e-12 | 4.2e-11 |

| psi = S(14), Omega = 8 | m = 1 | 2 | 3 | 4 | 5 | 6 (Cm6, check) |
|---|---|---|---|---|---|---|
| F | -0.003 828 924 9 | -0.003 833 035 5 | -0.003 845 407 8 | -0.003 845 838 1 | -0.003 845 917 6 | -0.003 846 152 9 |
| step (1e-6) | | -4.111 | -12.372 | -0.4303 | -0.0795 | **-0.2353** |
| coefficient sums (y, z) | 1.019, 0.999 | 1.211, 0.916 | 0.955, 1.022 | 1.016, 0.991 | 0.976, 1.001 | 1.034, 0.968 |

- Degree tail at Omega 8: power law, q = 6.16, T_deg = -1.16e-6 (geometric -8.2e-7); U_deg = 3.24e-6.
- m tail: ratio mu_5/mu_4 = 0.185, T_m = -1.8e-8; U_m = 1.8e-7.
- psi at (8, 5): S(10) -0.003 845 923 96, S(12) -0.003 845 919 23, S(14) -0.003 845 917 58, so s1 = +4.73e-9, s2 = +1.65e-9;
  small (s_max <= 0.1 U_deg): psi part 9.5e-9. G9: C16 = -0.003 845 916 92, s3 = +6.6e-10.
- G2: F(10; 8; 5) by this rule's code equals 5ad's K_5 exactly; C9 restricted to Omega <= 8 equals F(14; 8; 5) exactly; every
  store is consistent. G6: dq = +3.9e-15. G7: 0.976, 1.001. Largest noise of the points used 6.2e-12.
- G10: t_9 = -7.74e-7 lies in [-1.04e-6, 1e-12], C9 lies above V - u = -0.003 850 521, its noise 4.2e-11.
- G11: mu_6 = -2.35e-7 is below -|mu_5| = -7.9e-8 (fails); Cm6 lies above V - u and its noise is 3.7e-12 (pass).

Reading, after the outcome:
- The rule failed on the m direction, the radial freedom of the coalescence functions. The tail from the last two steps in m
  (ratio 0.18) said 1.8e-8 was left; the next step alone is 13 times that. The noise is 3.7e-12, so this is not rounding.
- A diagnostic after the m check point was seen (outside any rule; `ed_mgrid.py`, `out/ed_mgrid_run13.json`, no value): the
  full grid F(14; Omega; m), Omega 4 to 8, m 1 to 6, from the rule's S(14) stores. The step from m = 5 to 6 grows with Omega
  (-0.020, -0.090, -0.152, -0.225, -0.235 in 1e-6 for Omega 4 to 8), while the step from 4 to 5 shrinks (-0.253, -0.260,
  -0.153, -0.114, -0.080). The degree steps at m = 6 equal those at m = 5 within 1 per cent (-1.051e-6 against -1.041e-6 at
  Omega 8). So K_6 adds something the functions up to Omega 8 cannot form, and it does not fade as Omega grows: the m direction
  is not converged at m = 5, and these points do not bound it.
- The degree check passed, but its step is 0.74 of the one before, where the power-law tail assumed 0.48 ((8/9)^6.16). The
  degree ratios already alternate (0.45, 0.36, 0.44, as at S(10) in 5ad); a rule ED-2 must treat Omega 9 as a known point.
- The psi direction is tiny (4.7e-9, 1.7e-9, then 6.6e-10 to S(16)), and rounding and quadrature are harmless.
- For orientation only, not a value: F(14; 8; 6) = -0.003 846 153, and the degree steps beyond Omega 8 add about -1e-6 to
  -3e-6, so E_D is near -0.003 847 to -0.003 849; how much the m direction adds beyond m = 6 is open.
- What rule ED-2 needs (it must say that it knows these points): the m direction seen to converge (trial 6, 5ag, asks whether
  it does with m = 7 and 8), or a radial family that converges (another scale gamma, or the next-order coalescence term of
  5x derived in SymPy); and the degree direction read with Omega 9 known.

## 5ag. Run 13: a sixth E_D trial, the family to m = 8 at psi = S(14); what it is read for, fixed before any solve (a diagnostic, no value)

What I knew: 5af (rule ED-1's points and outcome, and the grid of `ed_mgrid.py`). Its stores (`ed_store.py`, integrals only)
were started at 05:42:57 UTC, before this was written: `abj 14 ladder4q30 0 8 7 8` (b, and a and beta of g_7 chi and g_8 chi,
on the Omega <= 8 functions) and alpha_family for j <= 8 in two halves of the rule's points (`alpha 14 ladder4q30 8 i 2`).
Trial (`ed_trial6.py`): psi = S(14), Omega 4 to 8, K_m for m = 1 to 8 (the family of 5aa: g_j = (1 + r/2)^-j), inputs of
j <= 6 from rule ED-1's S(14) store and of j = 7, 8 from the new one, alpha from the new halves summed; two probes as in ED-1.
Read for:
1. The new store's b equals ED-1's S(14) b exactly, and the summed alpha's first 12 x 12 block equals ED-1's within 1e-12
   relative; K_1 to K_6 equal `ed_mgrid.py`'s grid within 1e-12.
2. Nested: K_8 <= K_7 <= K_6 at every Omega (within 1e-12).
3. The m direction at Omega 8: it converges here if |mu_8| < |mu_7| < |mu_6| (2.35e-7) and |mu_8| < 0.5 |mu_6|.
4. Noise below 1e-9.
5. Read without a threshold: the steps from m = 6 to 7 and 7 to 8 at every Omega (do they grow with Omega, as 5 to 6 does?),
   and the coefficient sums at Omega 8.
What follows, fixed now: if 1 to 4 pass, rule ED-2 may use this family with m as a direction ending at m = 7 or 8 and a
check beyond; if 3 fails, ED-2 needs another radial family or the next-order coalescence term first. None of this forms a
value.

## 5ah. Run 13: the E_D trial of 5ag (read after 5ag was pushed; no value)

5ag was pushed in 1e6b583 (05:44:16 UTC); its stores had started at 05:42:57 (integrals only, one BLAS thread each this time:
the two alpha halves 157 s and 165 s, `abj` for j = 7, 8 to 05:51:54). One solve (05:53, 33 s): `out/ed_trial6_run13.json`.
Estimates in mα⁶, weight 1/3 included; psi = S(14).

| Omega 8 | m = 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|
| F | -0.003 845 838 1 | -0.003 845 917 6 | -0.003 846 152 9 | -0.003 846 298 5 | -0.003 846 299 1 |
| step in m (1e-6) | -0.430 | -0.0795 | -0.235 | -0.146 | -0.0005 |
| coefficient sums (y, z) | 1.016, 0.991 | 0.976, 1.001 | 1.034, 0.968 | 0.990, 1.000 | 0.994, 0.998 |
| noise | 3.1e-12 | 4.0e-12 | 2.1e-11 | 2.1e-10 | 3.2e-10 |

Steps in m from 6 to 7 and 7 to 8, for Omega 4 to 8 (1e-6): -0.227, -0.338, -0.242, -0.205, -0.146 and -0.165, -0.122,
-0.011, -0.004, -0.0005. Degree steps at m = 8: -14.88, -6.50, -2.40, -0.989 (1e-6), ratios 0.44, 0.37, 0.41.
1. **Fails as written on one clause**: the new store's b differs from ED-1's S(14) b in 6 of 330 entries, by at most 6.7e-16
   relative (2.8e-14 absolute), where I asked for exact equality. Cause: ED-1's stores ran with 4 BLAS threads and this one with
   1, so the sums in b_vector's matrix product are taken in another order. The rest passes: the summed alpha's 12 x 12 block
   equals ED-1's within 1.4e-15 relative, and K_1 to K_6 equal `ed_mgrid.py`'s grid within 4.8e-14.
2. Passes: every step from m = 6 to 7 and 7 to 8 is negative, at every Omega.
3. Passes: at Omega 8, |mu_8| = 5e-10 < |mu_7| = 1.46e-7 < |mu_6| = 2.35e-7, and |mu_8| < 0.5 |mu_6|.
4. **Fails** at the smallest bases: the noise of K_8 is 5.4e-9 (Omega 4) and 5.2e-9 (Omega 5), above 1e-9. Everywhere else it
   is at most 3.5e-10 (K_8 at Omega 6 to 8) and 3.3e-10 (K_7).
Outcome, by 5ag's fixed reading: not every criterion passes, so this trial does not clear the family for rule ED-2 as it
stands; 3 passes, so the "another family" branch does not apply either. Reading, after the numbers:
- The m direction converges once m reaches 7 or 8: at Omega 8 the step to m = 8 is 5e-10, about the noise of K_8 there
  (3.2e-10), and the coefficient sums of K_7 and K_8 are within 0.01 of 1. Unlike the step from 5 to 6, the step from 7 to 8
  shrinks fast as Omega grows. So ED-1's m tail (1.8e-8) was too small by about -3.8e-7, the sum of the steps to m = 8.
- The degree steps hardly depend on m (at Omega 8: -1.041e-6 at m = 5, -0.989e-6 at m = 8).
- The noise jumps with j = 7 and 8 at the smallest bases (at Omega 4: 7.1e-13 for K_6, 3.3e-10 for K_7, 5.4e-9 for K_8), where
  the g_j are least separated from the polynomial functions; at Omega 8 it stays near 3e-10. A rule ED-2 needs a noise bound for K_7 and K_8 that says this, or a family
  made less dependent.
- The b clause failed on rounding of 1 ulp, from a thread count I did not fix; rules that compare stores should allow
  1e-15 relative, or fix the thread count (here OMP_NUM_THREADS=1 from now on).
- For orientation only, not a value: F(14; 8; 8) = -0.003 846 299, and the degree steps beyond Omega 8 add about -1e-6 to
  -3e-6 (5af), so E_D is near -0.003 847 3 to -0.003 849 3.
- Stores for a rule ED-2 at m = 7, started at 05:54:20 UTC, before any such rule (integrals only; `ed_store.py`, one BLAS
  thread): j = 6, 7 on the Omega <= 8 functions for S(12) and S(16), j = 7, 8 on the degree-9 functions for S(14), j <= 7 for
  S(10) by this run's code path (S(10) solved again, `solve_states.py 10 single`), and alpha_family for j <= 7 for S(10),
  S(12), S(16). Those that finished in this run are committed in `out/b_vectors/`; the run's TASKS.md entry lists them.

## 5ai. Rule ED-2 for the value of E_D (run 14; fixed and pushed before any of its new points)

What I knew when I wrote it: every E_D point so far (5t to 5ah): rule ED-1's points and outcome (5af; it failed on its m check),
the grid F(14; Omega <= 8; m <= 6) (`ed_mgrid.py`), trial 6's grid F(14; Omega <= 8; m <= 8) (5ah: at Omega 8 the steps in m to
6, 7, 8 are -0.235, -0.146, -0.0005 in 1e-6; the degree steps at m = 8 are -14.88, -6.50, -2.40, -0.989 in 1e-6), ED-1's check
point C9 = F(14; 9; 5) (step -0.774e-6, 0.74 of the one before), the psi points at m = 5 (steps +4.7e-9, +1.7e-9; C16 +6.6e-10),
ED-1's quadrature change at m = 5 (+3.9e-15), and P06's printed E_D (Table II, transcribed blind in run 2); closeness to it is
not a criterion. Inputs: run 13's stores (j = 6, 7 for S(12) and S(16), j <= 7 for S(10), j = 7, 8 on the degree-9 functions of
S(14), alpha for j <= 7; 5ah) and four new ones started at 06:23:23 UTC, before this rule was written (`ed_store.py`, integrals
only, one BLAS thread each): `abj 14 ladder4q30 0 9 9 9` (g_9 chi on the 440 functions of degree <= 9), `abo 14 ladder4q30 10
10 9 10` (the 132 functions of degree 10, j <= 9; `abo` is new: the functions of de_set(10)), `ab 10 ladder4q40 0 8 7` and the
alphas `alpha 14 ladder4q30 9` (two parts) and `alpha 10 ladder4q40 7`. The four psi caches were rebuilt (`solve_states.py m
single`; their energy strings equal every store's). No solve has been made on any of these stores, and before the push I
looked only at the agreement of stores with each other (b, beta and alpha of run 13 against ED-1's: 1e-16 relative at most).

Method (`ed_rule2.py`): F(p; Omega; m) as in rule ED-1 (5ae: bordered value with K_m, g_j = (1 + r/2)^-j, every coefficient
free, weight 1/3, 320-bit arb, one factorization per subset; noise = the larger shift under two probes of relative 1e-13 on
every input, seed 3). Inputs are put together by function key (`assemble`): every (function, j) entry must be covered, and
where two stores hold the same b or the same beta they must agree. psi = S(14) is solved on B14 = subset(0, 8) + subset(9, 9) +
subset(10, 10) (572 functions; the first 330 and 440 are ED-1's subsets in ED-1's order) with j = 1..9: b from ED-1's stores
(degree <= 9) and the degree-10 store; the g_j chi columns for j <= 6 from ED-1's, j = 7, 8 from run 13's, j = 9 from run 14's
store, the degree-10 functions from their own store; alpha for j <= 9, the sum of its two parts, symmetrized. psi = S(10),
S(12), S(16) on subset(0, 8) with j = 1..7; S(10) also with every input on ladder4q40. Every K_m of every subset is solved and
kept; the rule reads only the points named below.

- Base point B = F(14; 9; 8).
- Degree series at psi = S(14), m = 8: t_O = F(14; O; 8) - F(14; O - 1; 8), O = 5 to 9. T_deg = EC-1's `tail` at Omega* = 9
  (the larger in size of the geometric and the power-law tail from t_9 and t_8); U_deg = 2|t_9| + |T_deg|.
- m direction at psi = S(14), Omega 9: mu_m = F(14; 9; m) - F(14; 9; m - 1), m = 6, 7, 8. No tail in m (T_m = 0): the steps
  in m are not regular (5af, 5ah), so neither a geometric nor a power-law tail is justified. U_m = 2 max(|mu_7|, |mu_8|), twice
  the larger of the last two steps, so that a step after a small one (as m = 6 after m = 5 in ED-1) is covered if it is no
  larger than the larger of the two before it.
- psi direction at (Omega 8, m 7), the largest (Omega, m) stored for every psi: s1 = F(12; 8; 7) - F(10; 8; 7),
  s2 = F(14; 8; 7) - F(12; 8; 7), s_max = max(|s1|, |s2|). As ED-1: if s_max <= 0.1 U_deg, T_psi = 0 and the psi part is
  2 s_max; otherwise s1, s2 of one sign with r_psi = s2/s1 < 0.9, T_psi = s2 r_psi/(1 - r_psi), psi part 2|s2| + |T_psi|.
- Quadrature: Q = F(10; 8; 7) with every input on ladder4q40; dq = Q - F(10; 8; 7).

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 rounding: noise <= 1e-8 (absolute) for every point used: F(14; O; 8), O = 4 to 9; F(14; 9; m), m = 5 to 8; the three psi
  points; Q.
- G2 reproduction: F(14; O; m) for O <= 8, m <= 8 by this rule's code equals trial 6's grid (`out/ed_trial6_run13.json`) within
  1e-12; F(14; 9; 5) equals ED-1's C9, and F(10; 8; 5), F(12; 8; 5), F(16; 8; 5) equal ED-1's points within 1e-12 each; every
  store of a psi carries that psi's energy string, the keys of its subset and its family; the assembled inputs are complete and
  the stores agree where they overlap (b norm-relative, a and beta relative, 1e-14); the alphas' leading blocks equal the
  earlier alpha stores (S(14): trial 6's j <= 8 and ED-1's j <= 6; S(12), S(16): ED-1's j <= 5) within 1e-13 relative.
- G3 monotone: every t_O and mu_m <= 1e-12.
- G4 m direction: |mu_8| <= 0.5 max(|mu_6|, |mu_7|) (unless all three are below 1e-10 in size).
- G5 degree: 0 < r < 8/9 and 0 < r' < 1, r = t_9/t_8, r' = t_8/t_7 (EC-1's test).
- G6 quadrature: |dq| <= 1e-8 and Q's noise at most 1e-8.
- G7 coefficient sums: at B, the sum of the 8 coefficients of the g_j chi_y, and that of the g_j chi_z, each within 0.1 of 1.
- G8 psi: as above.
- G9 psi check: s3 = F(16; 8; 7) - F(14; 8; 7) has |s3| <= the psi part of u, and its noise is at most 1e-8.
- G10 degree check: C10 = F(14; 10; 8); t_10 = C10 - B has -|t_9| <= t_10 <= 1e-12; C10 >= V - u; C10's noise <= 0.1 u.
- G11 m check: Cm9 = F(14; 9; 9); mu_9 = Cm9 - B has -max(|mu_7|, |mu_8|) <= mu_9 <= 1e-12; Cm9 >= V - u; its noise <= 0.1 u.

Value and u (an estimate): V = B + T_deg + T_psi; u = U_deg + U_m + (psi part) + |dq| + d_noise, d_noise the largest noise of
the points used. As in ED-1 there is no depth direction (the source has no term at a nucleus, 5t). What the rule cannot see:
an error both quadrature rules share (ed_sing's tests against de.py's exact matrices and by Green's identity cover the
formulas); the quadrature of g_8 chi and g_9 chi (Q covers j <= 7); the psi direction at the base itself (it is measured at
(8, 7)); a second exponent pair (not tried). No comparison is made in this task until all my numbers are pushed.

## 5aj. Outcome of rule ED-2 (run 14)

Rule pushed in 92fe012 (06:29:17 UTC). Stores (`ed_store.py`, integrals only, one BLAS thread each, four at a time on two
physical cores, started at 06:23:23): alpha S(14) j <= 9 in two parts (259 s, 315 s), degree 10 of S(14) with j <= 9 (809 s),
alpha S(10) on ladder4q40 j <= 7 (491 s), ab S(10) on ladder4q40 j <= 7 (1244 s), g_9 chi on the degree <= 9 functions of S(14)
(1472 s). Solves (`ed_rule2.py points`): S(12) and S(16) at 06:31 and 06:33 (119 s, 128 s), S(10) with its ladder4q40 twin at
06:46 (63 s), S(14) on 572 functions at 06:51 (140 s). Files: `out/ed_rule2_points_*.json`, `out/ed_rule2.json`, the new stores
in `out/b_vectors/ed1_single_*`. Estimates in mα⁶, weight 1/3 included.

**Outcome: E_D = -0.003 848 815, u = 3.3e-6** (an estimate). All eleven guards pass. Not compared with anything yet.

| psi = S(14), m = 8 | Omega = 4 | 5 | 6 | 7 | 8 | 9 (base) | 10 (C10, check) |
|---|---|---|---|---|---|---|---|
| F | -0.003 821 536 9 | -0.003 836 412 0 | -0.003 842 911 2 | -0.003 845 310 5 | -0.003 846 299 1 | -0.003 846 941 4 | -0.003 847 171 2 |
| step (1e-6) | | -14.875 | -6.499 | -2.399 | -0.989 | -0.642 | -0.230 |
| ratio | | | 0.437 | 0.369 | 0.412 | 0.650 | 0.358 |
| coefficient sums (y, z) | 1.002, 0.980 | 0.985, 0.988 | 0.993, 0.997 | 0.992, 0.998 | 0.994, 0.998 | 0.995, 0.998 | 0.996, 0.998 |
| noise | 7.0e-9 | 6.7e-9 | 1.6e-10 | 1.3e-10 | 7.6e-11 | 9.8e-10 | 1.9e-8 |

| psi = S(14), Omega = 9 | m = 5 | 6 | 7 | 8 (base) | 9 (Cm9, check) |
|---|---|---|---|---|---|
| F | -0.003 846 691 9 | -0.003 846 862 5 | -0.003 846 941 1 | -0.003 846 941 4 | -0.003 846 942 4 |
| step in m (1e-6) | | -0.1706 | -0.0786 | -0.0003 | -0.0010 |
| noise | 3.8e-11 | 1.4e-10 | 1.0e-9 | 9.8e-10 | 7.8e-10 |

- Degree tail at Omega 9: r = 0.650, r' = 0.412; power law q = 3.66, T_deg = -1.873e-6 (geometric -1.19e-6); U_deg = 3.16e-6.
- m: U_m = 2 max(|mu_7|, |mu_8|) = 1.57e-7; G4: |mu_8| = 3.1e-10 <= 0.5 x 1.71e-7.
- psi at (8, 7): S(10) -0.003 846 305 33, S(12) -0.003 846 300 27, S(14) -0.003 846 298 52, so s1 = +5.06e-9, s2 = +1.75e-9;
  small: psi part 1.0e-8. G9: S(16) -0.003 846 297 86, s3 = +6.6e-10.
- G6: dq = -4.4e-13 (Q at m = 7 on ladder4q40). G7: 0.995, 0.998. d_noise 7.0e-9 (K_8 at Omega 4).
- G2: trial 6's grid reproduced exactly (largest difference 0); C9 within 4.8e-15; F(10; 8; 5) within 3.2e-14 (run 12's stores
  against run 13's, the same b), F(12; 8; 5) and F(16; 8; 5) within 5e-16; the stores agree where they overlap (b 1.2e-17
  norm-relative, beta 3.6e-15 relative, the alphas' leading blocks 5e-16 or less).
- G10: t_10 = -2.30e-7 lies in [-6.4e-7, 1e-12], C10 lies above V - u = -0.003 852 147, its noise 1.9e-8 (bound 3.3e-7).
- G11: mu_9 = -1.0e-9 lies in [-7.9e-8, 1e-12], Cm9 lies above V - u, its noise 7.8e-10.
- u = 3.16e-6 (degree, 95 per cent) + 1.6e-7 (m) + 1.0e-8 (psi) + 4e-13 (quadrature) + 7e-9 (noise) = 3.33e-6.

Reading, after the outcome (no change to the rule):
- The degree ratios keep alternating (0.44, 0.37, 0.41, 0.65, 0.36). The tail from the last two steps (ratio 0.65) assumed the
  next step would be 0.68 of t_9; it was 0.36. Steps taken in pairs fall by about 0.26 per two degrees ((t_7 + t_8) = -3.39e-6,
  (t_9 + t_10) = -0.87e-6), which would leave about -0.3e-6 beyond Omega 10, so E_D near -0.003 847 5: 1.3e-6 above V, inside u.
  The rule's power-law tail is the cautious one here.
- The value can only fall as the response space grows (E - H is negative definite on the ³Dᵉ space; G3), so for this psi and
  quadrature E_D lies below C10 = -0.003 847 171. V lies 1.6e-6 below C10.
- The m direction has converged: the steps to m = 9 are -3.5e-9, -1.0e-9 and -3e-10 at Omega 8, 9 and 10, at the noise there.
  U_m (1.6e-7) is a hundred times larger than they are; it costs little, since the degree part dominates.
- At Omega 10 the noise grows (1.9e-8 for K_8, 1.8e-7 for K_7): the next degree would need a less dependent family or the
  inputs in higher precision.
- The ψ direction is as small as at m = 5 (5af): 5.1e-9, 1.7e-9, then 6.6e-10 to S(16).
- With E_D, `m6_total.py` (which now reads `out/ed_rule2.json`) gives my infinite-mass mα⁶ table for 2³S, each row He minus
  He⁺(1s), u added linearly: Subtotal = E_Q + E'_A + E_B + E_C + E_D - E_Dirac(He⁺) = -0.161 387 1, Total = Subtotal + E_R1 +
  E_R2 = 3.496 341 3, u = 2.25e-4 and 2.26e-4 (E'_A's u is 96 per cent of it). `out/m6_total.json`. Not compared with anything.

## 6. Other items of R3c's "Do"

- ln k₀ (preferably by the integral over the photon energy) and the m alpha^5 row; the recoil rows; the
  checks of PYP16's contact operators and of the recoil terms of H_B and H_C. Not started.
- **Plan for ln k₀ (run 14; nothing computed; to be fixed as a rule before any helium point).**
  1. Definitions from the sources first, with their equation labels: the mα⁵ operator and the definition of ln k₀ (the
     unit inside the logarithm) in PPY17 (arXiv:1704.06902v4) and P06; the normalization D = <p (H - E) p> =
     2 pi Z <delta(r1) + delta(r2)>, p = p1 + p2 (a commutator identity, to be checked in SymPy).
  2. Method, not the pseudostate sum: the integral over the photon energy k. With J(k) = <psi| p (H - E + k)^-1 p |psi>,
     sum_n |p_n|^2 e_n ln e_n = lim_K [D ln K - int_0^K dk (<p^2> - k J(k))], so ln k₀ follows from J(k) on a k grid:
     Gauss-Legendre below a split point; above it the large-k form <p^2> - k J(k) = D/k + c k^(-3/2) + ..., its leading
     coefficients derived in SymPy (hydrogen first), the rest fitted, and the spread of the tail models taken into u.
  3. Code: a ³P° basis (vector functions r1 phi(1, 2) - r2 phi(2, 1), phi Hylleraas), exact S and H from the S7
     integrals as pe.py does for ³Pᵉ, derived in SymPy first; a ladder of exponents, since at large k the response sits
     within about 1/sqrt(2k) of a nucleus; the projections of p psi exact.
  4. Validation before helium: hydrogen 1s (known to many digits; cite the source when used) and two non-interacting
     electrons; on one basis the k integral and the pseudostate sum must agree (two code paths).
  5. Then rule LK-1 (basis ladder, k grid, split point, tail model; u from the basis direction, the k quadrature and the
     tail models), pushed before its points; then the mα⁵ row with my own expectation values.
- **P06 Table II, re-transcribed blind (run 2):** `p06_table2_r3c.yaml`, all four columns, from the v3
  LaTeX source (table label TBL2), committed in 9f05c94 before the lead's transcription was opened. In
  each column the rows add up to the printed subtotal and total within 1 in the last digit. Then
  `compare_p06_table2.py` compared it with the lead's 20 records (S3b; 2³S and 2³P): **all 20 agree
  exactly**, value and uncertainty. The lead files the paper's merged 2³P entry E_B + E_C + E_D under
  E_C, where the paper prints it. Recorded in claim T-003. Tests: `tests/test_r3c_p06_table2.py`.
- Every comparison of my computed numbers (with R3's values and with the published ones) comes last,
  after all my numbers are pushed.

## 6a. Run 15: ln k₀ and the mα⁵ operator, from the source

PPY17 = arXiv:1704.06902**v4** (LaTeX `helsum.tex`, fetched from https://arxiv.org/e-print/1704.06902v4 on
2026-12-17). Equation numbers below are my count of the numbered displays in that source.
- H⁽⁵⁾ (eq. (18), lines 279 to 291): Σ_a (19/30 + ln(α⁻²) − ln k₀)(4Z/3) δ³(r_a) + (164/15 + (14/3) ln α) δ³(r)
  − (7/(6π)) P(1/r³), and the recoil part δ_M H⁽⁵⁾ in the same display.
- ln k₀ (eq. (19), lines 293 to 297) = ⟨Σ_a p_a (H − E) ln[2(H − E)] Σ_b p_b⟩ / (2πZ⟨Σ_c δ³(r_c)⟩), so the unit
  inside the logarithm is the Rydberg (2(H − E) with H in hartree).
- P(1/r³) (eq. (20), lines 299 to 306): the Araki–Sucher distribution.
- Seen while finding these lines: a grep for "alpha^5" printed eight α⁵ rows of PPY17's tables (published
  values in MHz). No number of the lead's.

## 6b. Run 15: the photon-energy integral, validated on hydrogen-like 1s (`lk_hyd.py`, `out/lk_hyd_run15.json`)

- Identity (exact): Σ_n |p_n|² e_n ln e_n = D ln K₀ − ∫₀^K₀ f(k) dk + ∫_K₀^∞ (D/k − f(k)) dk, with
  f(k) = Σ_n |p_n|² e_n/(e_n + k) = ⟨p²⟩ − k J(k), J(k) = ⟨p (H − E + k)⁻¹ p⟩, D = ⟨p (H − E) p⟩ = 2πZ⟨Σδ(r_a)⟩.
- Large k: k (D/k − f) = ⟨∇V ψ|(H − E + k)⁻¹|∇V ψ⟩, and ∇V ψ → Z r̂/r² ψ(0) at a nucleus; with the free resolvent
  this gives D/k − f → 2√2 Z D k^(−3/2). The next term fits −2Z²D ln k / k² (slope of k²(D/k − f) − 2√2 Z D √k
  per unit ln k: −3.96 at k = 10⁴ to 10⁵ for Z = 1, D = 2, and −249.5 for Z = 2, D = 32; the limits −4 and −256
  are approached like k^(−1/2)). Numerical, not derived; both values of Z agree with −2Z²D.
- Basis: x r e^(−ζr) radial functions, even-tempered ζ = 0.02 · 1.5^i, 44 and 52 functions, mpmath at 70 digits;
  exact one-electron matrix elements (in the script's docstring).
- Two code paths agree: ∫₀^K₀ f dk from the pseudostates in closed form and by Gauss–Legendre (160 nodes in
  ln(1 + k)) over linear solves agree to 25 digits (Z = 1 and 2); f at k = 1, 100, 10⁴ agrees to 25 digits.
- The plain pseudostate sum is poor here: Σ|p_n|²e_n comes out 2.0002 to 2.0026 (exact 2) and ln k₀ 2.987 to
  3.022, depending on the basis. The k integral is stable: the low part changes by 7e-15 from 44 to 52 functions.
- Tail models (fitted on 13 points in [K₀/100, K₀], the k^(−3/2) term exact): M1 = c₂ ln k + c₂' (c₂ free);
  M2 = −2Z²D ln k + c₂' + c₃ k^(−1/2); M3 adds c₃' ln k · k^(−1/2); M4 adds c₄/k.
  Hydrogen 1s (52 functions), against JM05 = arXiv:quant-ph/0504002v1, its table (file `tex.full.num`),
  n = 1, l = 0: ln k₀ = 2.984 128 56:
  K₀ = 10⁴: M2 −1.8e-6, M3 +1.6e-7, M4 −1.5e-7; K₀ = 10⁵: M2 −4.3e-7, M3 −4.6e-7, M4 −5.2e-7 (M1 +2.8e-7).
  Z = 2 (exact: ln k₀(1s) + 2 ln 2 = 4.370 422 92): K₀ = 10⁴: M3 +2.8e-6, M4 +5e-7; K₀ = 10⁵: −6e-7 to −9e-7.
  So the method reaches about 1e-6 here, and the spread of M2 to M4 is a fair first measure of the tail's error.
  The loss at K₀ = 10⁵ is probably the basis at k near 10⁵ (not tested further).

## 6c. Run 15: the ³P° basis (`derive_po.py`, `po.py`, tests `tests/test_r3c_po.py`)

- `derive_po.py` (SymPy, 2 s): (∇₁ + ∇₂)ψ = x₁ψ₁/r₁ + x₂ψ₂/r₂; the Laplacians of x₁A and x₂B, hence
  H(x₁A + x₂B) = x₁[K₀A − A₁/r₁ − A_r/r + B_r/r] + x₂[K₀B − B₂/r₂ − B_r/r + A_r/r]; (∇₁ + ∇₂)(1/r) = 0, so
  D = 2πZ⟨Σδ(r_a)⟩. A wrong variant (dropping the x₂ term) is rejected.
- `po.py`: F_k = x₁φ_k − x₂φ_k(2, 1), exact S and H from the S7 integrals (H from a non-symmetric formula, exactly
  symmetric: tested), b_k = ⟨F_k|(∇₁ + ∇₂)ψ⟩ exact (equal to a second route with the divergence on the bra:
  tested). With the electron repulsion off, x₁e^(−r₁−2r₂) − x₂e^(−2r₁−r₂) is an exact eigenstate at −5/2 (tested).
  The lowest ³P° level of a 45-function basis is −2.133 117 9, in the tested window (−2.1332, −2.13). Written without opening
  `helium/wavefunctions/pstate.py` (task H3).
- `lk_he.py`: exact D and ⟨p²⟩ of ψ (rationals), the matrices stored, and f(k) by solves in arb (320 bits).
- **A slip, recorded:** section 6's plan said no helium point before a written rule. While testing the driver I
  ran it once on the smallest basis (ψ = S(8), ³P° degree 3, N = 120), and it printed ln k₀ for that basis:
  4.339 to 4.365 at K₀ = 100 and 4.3632 to 4.3639 at K₀ = 1000 (M2 to M4), with ⟨p²⟩_N = 4.364 42 against the
  exact 4.365 34, and D = 33.184 151 23. (A first run had ⟨p²⟩_N at half the exact value: my driver doubled a norm
  that was already the full ⟨ψ|ψ⟩; fixed before any other point.) The trial below and rule LK-1 know this point.

## 6d. Run 15: trial LK-T1, what it is read for (fixed before its points; a diagnostic, no value)

Integrals for its bases were started at 07:19:46 UTC (integrals only); no solve on them before this is pushed.
- Points: ψ = S(8); ³P° basis `basis_lk(ω)` (ψ's pair (5/2, 4/5) in both orders to degree ω; steep pairs
  (κ, 4/5) and (κ, 5/2), κ = 10, 40, 160, 640, 2560, with a ≤ 1, c ≤ 1, degree ≤ ω − 1); ω = 3 (seen), 4, 5, 6;
  K₀ = 100 and 1000; 48 Gauss–Legendre nodes in ln(1 + k); tail models M2, M3, M4 on 9 points in [K₀/100, K₀];
  320 bits. Checks: ψ = S(10) at ω = 5; 64 nodes at ω = 5; 200 bits at ω = 5.
- Read for: (1) ⟨p²⟩_N below the exact ⟨p²⟩, the gap shrinking with ω; (2) the steps of ln k₀ (M3, K₀ = 1000) in ω
  and their ratios; (3) the spread of M2 to M4 at K₀ = 1000 against those steps; (4) 64 nodes and 200 bits each
  change ln k₀ by less than 1e-9; (5) ψ = S(10) against S(8) at ω = 5; (6) the fitted c₂' per unit D against the
  hydrogen-like Z = 2 fit (lk_hyd, M3, K₀ = 10⁴: 635.4/32 = 19.9).
- Nothing here is a value; rule LK-1 comes after, knowing these points.

## 6e. Run 15: the points of trial LK-T1 (read after 6d was pushed; a diagnostic, no value)

`out/lk_T1_*.json`, summary `out/lk_T1_summary.json` (`lk_trial1_read.py`). ψ = S(8): D = 33.184 151 225,
exact ⟨p²⟩ = 4.365 342 974. ln k₀ with the tail model M3 (M4 in brackets), K₀ = 1000:
| ω | N | ⟨p²⟩ − ⟨p²⟩_N | ln k₀, K₀ = 1000 | step |
|---|---|---|---|---|
| 3 | 120 | 9.3e-4 | 4.363 927 4 (4.363 736 7) | |
| 4 | 190 | 6.2e-5 | 4.364 365 0 (4.364 320 0) | +4.4e-4 |
| 5 | 272 | 2.1e-5 | 4.364 342 7 (4.364 332 4) | −2.2e-5 |
| 6 | 368 | 1.0e-5 | 4.364 285 7 (4.364 283 0) | −5.7e-5 |
- (1) passes: ⟨p²⟩_N stays below the exact value and the gap shrinks.
- (2) fails: the steps in ω do not shrink. Split into the part without tail, ln 2 + (D ln K₀ − ∫₀^K₀ f)/D, and the
  tail: the tail settles (steps +3.8e-5, +5e-7), the low part does not (+1.7e-4, −6.1e-5, −5.8e-5). f(k) at
  k ≈ 190 still moves by 4.5e-6 per ω step (ratio 0.75): the response near a nucleus converges slowly here.
- (3) M2 is far off at K₀ = 1000 (spread M2 to M4 7e-4 to 9e-4); M3 − M4 = 1.9e-4, 4.5e-5, 1.0e-5, 2.7e-6.
  At K₀ = 100 the models differ by 0.026: K₀ = 100 is useless.
- (4) passes: 64 nodes change ln k₀ by −6.0e-11 (ω = 5); 200 bits change it by less than 1e-15.
- (5) ψ = S(10) instead of S(8), ω = 5: −4.7e-7 (K₀ = 1000), so ψ is not the limit.
- (6) c₂'/D from M3: 19.6 to 20.1, near the hydrogen-like value 19.9.

## 6f. Run 15: trial LK-T2, what it is read for (fixed before its points; a diagnostic, no value)

Written after the first T1 points (ω = 3 to 5, ψ = S(10) at ω = 5) were seen; their reading is in 6e. T1 showed that
at K₀ = 1000 the tail models M3 and M4 differ by about 1e-5, and the ω series does not refine the steep ladder
(ratio 4 between exponents), so two more directions are needed. Integrals for the dense ladder were started at
07:24:53 UTC (integrals only).
- Points: (a) on T1's stores (ψ = S(8), ω = 4, 5, 6): K₀ = 3000 and 10⁴ (window [K₀/100, K₀], 9 points, 48 nodes);
  (b) the ladder twice as dense, κ = 10 · 2^j, j = 0 to 9 (label T1d, `STEEP_DENSE`), at ω = 5, with K₀ = 1000,
  3000 and 10⁴; (c) 64 nodes at ω = 5, K₀ = 10⁴ (T1's basis).
- Read for: (1) the M3 to M4 spread at K₀ = 10⁴ (hydrogen-like Z = 2, 6b: 2.3e-6); (2) the change from the dense
  ladder at each K₀ (the error of the ratio-4 ladder); (3) the ω steps at K₀ = 10⁴; (4) whether K₀ = 1000, 3000
  and 10⁴ agree within their spreads; (5) 64 against 48 nodes at K₀ = 10⁴ (below 1e-8).
- Nothing here is a value; rule LK-1 comes after, knowing these points.

## 6h. Run 15: trial LK-T3, what it is read for (fixed before its points; a diagnostic, no value)

Written after T2's points were seen (6g). T2 showed that the ratio-4 ladder was T1's main error; the ω direction on
the dense ladder is not known yet.
- Points: ψ = S(8); the dense ladder (T1d) at ω = 4 and 6; the dense ladder extended by κ = 10240 (label T1e,
  `STEEP_EXT`) at ω = 5; K₀ = 3000 and 10⁴; 48 nodes; 320 bits. Integrals not started before this is pushed.
- Read for: (1) the ω steps on the dense ladder at K₀ = 10⁴ (M3 and M4) and their ratio; (2) the change from
  κ = 10240 at K₀ = 10⁴ (the top of the ladder); (3) the M3 to M4 spread at K₀ = 10⁴ at each point.
- Nothing here is a value; rule LK-1 comes after, knowing these points.

## 6g. Run 15: the points of trial LK-T2 (read after 6f was pushed; a diagnostic, no value)

`out/lk_T1_*_K*.json`, `out/lk_T1d_*`, summary `out/lk_T2_summary.json` (`lk_trial2_read.py`). ψ = S(8); M3 (M4):
| basis | ω | N | K₀ = 1000 | K₀ = 3000 | K₀ = 10⁴ |
|---|---|---|---|---|---|
| ratio 4 | 4 | 190 | 4.364 365 0 (4.364 320 0) | 4.364 160 4 (4.364 079 8) | 4.363 229 3 (4.362 877 1) |
| ratio 4 | 5 | 272 | 4.364 342 7 (4.364 332 4) | 4.364 327 7 (4.364 319 2) | 4.363 935 0 (4.363 773 8) |
| ratio 4 | 6 | 368 | 4.364 285 7 (4.364 283 0) | 4.364 323 7 (4.364 336 6) | 4.364 143 8 (4.364 061 1) |
| ratio 2 | 5 | 432 | 4.364 086 1 (4.364 063 5) | 4.364 041 1 (4.364 028 8) | 4.364 017 7 (4.364 012 2) |
- (1) M3 − M4 at K₀ = 10⁴: 1.6e-4 and 8.3e-5 on the ratio-4 ladder (ω = 5, 6); 5.5e-6 on the dense one
  (hydrogen-like Z = 2: 2.3e-6). M2 on the dense ladder: 4.364 000 1.
- (2) The dense ladder (κ = 10 · 2^j, j ≤ 9) changes ln k₀ at ω = 5 by −2.6e-4 (K₀ = 1000), −2.9e-4 (3000) and
  +8.3e-5 (10⁴), and the ⟨p²⟩ gap from 2.1e-5 to 1.2e-6. So the ratio-4 ladder was T1's main error, larger than
  every ω step it showed.
- (3) On the ratio-4 ladder the ω steps at K₀ = 10⁴ are +7.1e-4 and +2.1e-4: f at k above 1000 is poor there.
- (4) On the dense ladder K₀ = 1000, 3000 and 10⁴ agree within 7e-5 and fall toward the largest K₀, as for
  hydrogen-like Z = 2 (6b: at K₀ = 1000 the tail fit reads high by 4e-5 to 6e-5). On the ratio-4 ladder they
  differ by up to 1.1e-3 (ω = 4).
- (5) passes: 64 nodes change ln k₀ at K₀ = 10⁴ by −4.6e-10.
- For orientation only, not a value: on the dense ladder at ω = 5, K₀ = 10⁴, ln k₀ ≈ 4.364 01 to 4.364 02 for ψ = S(8);
  the ω direction on that ladder is unknown (trial T3).

## 6i. Run 15: the points of trial LK-T3 (read after 6h was pushed; a diagnostic, no value)

`out/lk_T1d_*`, `out/lk_T1e_*`, summary in `out/lk_T2_summary.json`. ψ = S(8), the dense ladder (κ = 10 · 2^j, j ≤ 9);
M3 (M4), and the gap ⟨p²⟩ − ⟨p²⟩_N:
| ω | N | gap | K₀ = 3000 | K₀ = 10⁴ | step at 10⁴ |
|---|---|---|---|---|---|
| 4 | 310 | 1.4e-5 | 4.363 996 4 (4.363 975 7) | 4.363 930 1 (4.363 910 4) | |
| 5 | 432 | 1.2e-6 | 4.364 041 1 (4.364 028 8) | 4.364 017 7 (4.364 012 2) | +8.8e-5 (+1.02e-4) |
| 6 | 568 | 8.7e-8 | 4.364 052 4 (4.364 041 9) | 4.364 037 6 (4.364 034 9) | +2.0e-5 (+2.3e-5) |
- (1) On the dense ladder the ω steps at K₀ = 10⁴ shrink with ratio 0.23 (M3) and 0.22 (M4); the part without tail
  steps by +5.9e-5 and +1.4e-5. At K₀ = 3000 the steps are +4.5e-5 and +1.1e-5.
- (2) Adding κ = 10240 (ω = 5, N = 464) changes ln k₀ by −1.8e-8 at K₀ = 10⁴ (−2.5e-9 at 3000): the ladder's top
  is not a limit.
- (3) M3 − M4 at K₀ = 10⁴: 2.0e-5, 5.5e-6, 2.7e-6 (ω = 4, 5, 6); at K₀ = 3000, 1.1e-5 at ω = 6. K₀ = 3000 reads
  1.5e-5 above K₀ = 10⁴ at ω = 6, the direction the hydrogen-like calibration (6b) shows for a lower K₀.
- For orientation only, not a value: a geometric ω tail at ratio 0.23 would add about 6e-6, so ln k₀(2³S) ≈ 4.364 04
  on this basis family, with tail-model and ladder questions still open. Not compared with anything.
- What rule LK-1 needs, from T1 to T3: the dense ladder; K₀ = 10⁴ (or higher, the ladder allows it); the ω series
  with a check point at ω = 7 (N ≈ 720); u from the ω tail, the tail-model spread with the hydrogen-like calibration
  of 6b, a ladder-density check (ratio √2 at one ω, or a ≤ 2 in the steep pairs), and ψ (S(10) against S(8) was
  −4.7e-7 on the ratio-4 ladder; to be redone on the dense one).

## 6j. Run 15: trial LK-T4, what it is read for (fixed before its point; a diagnostic, no value)

Written after T3 (6i). ω = 7 on the dense ladder is left unseen on purpose, so that rule LK-1 can use it as a
check point no trial has seen.
- Point: ψ = S(10) on the dense ladder (T1d) at ω = 5; K₀ = 3000 and 10⁴; 48 nodes; 320 bits.
- Read for: the change against ψ = S(8) at the same ω, ladder and K₀ (on the ratio-4 ladder it was −4.7e-7 at
  K₀ = 1000); whether it stays below a tenth of the last ω step (2.0e-5).

## 6k. Run 15: the point of trial LK-T4 (read after 6j was pushed; a diagnostic, no value)

`out/lk_T1d_psi10_om5_p320_n48_K3000-10000.json`. ψ = S(10) (D = 33.184 144 66, against 33.184 151 23 for S(8);
exact ⟨p²⟩ = 4.365 343 008) on the dense ladder at ω = 5, minus ψ = S(8) at the same point: K₀ = 10⁴: M3 −4.0e-8,
M4 +3.5e-8, M2 −1.2e-7; K₀ = 3000: M3 −2.8e-7. All far below a tenth of the last ω step (2.0e-6), so ψ is not a
limit at this level.

## 6l. Rule LK-1 for the value of ln k₀(2³S) (run 16; fixed and pushed before any of its new points)

What I knew when I wrote it: every ln k₀ point of run 15 (6c, 6e, 6g, 6i, 6k), the hydrogen-like calibration (6b) and my
memory of a published ln k₀(2³S) to about four digits (closeness to it is not a criterion). On the dense ladder T1d
(κ = 10 · 2^j, j ≤ 9), ψ = S(8), model M4 at K₀ = 10⁴: ω = 4, 5, 6 give 4.363 910 441, 4.364 012 162, 4.364 034 917 (steps
+1.017e-4, +2.276e-5, ratio 0.224); M3 − M4 at ω = 6 is +2.69e-6; M4(K₀ = 3000) − M4(10⁴) is 6.53e-5, 1.67e-5, 6.95e-6 at
ω = 4, 5, 6; ψ = S(10) at ω = 5 moves M3 by −4.0e-8 and M4 by +3.5e-8; the ratio-4 ladder T1 at ω = 4 lies 1.033e-3 below
T1d (M4). New stores (integrals only, `lk_he.py build`, started at 08:03:50 and 08:05:49 UTC; no solve on any of them before
this push): T1d ψ = S(8) at ω = 7 (N = 720), ω = 8 (N = 890) and ω = 4 (N = 310, rebuilt); T1h ψ = S(8) at ω = 4 (N = 526;
`STEEP_HALF`: T1d plus the midpoints 15 · 2^j, j ≤ 8, so neighbouring exponents differ by 3/2 and 4/3, about √2); T1d
ψ = S(12) at ω = 5 (N = 432).

Method: `lk_he.solve` as in run 15 (48 Gauss–Legendre nodes in ln(1 + k) on [0, ln(1 + K₀)], 320-bit arb solves, the tail
models of 6b fitted on 9 points in [K₀/100, K₀]), now also recording the largest arb radius of f(k) and the M1 fit (a
diagnostic only). F(ψ; ω; ladder; K₀) is ln k₀ so computed; ψ = S(8), ladder T1d and K₀ = 10⁴ unless said. The value's model
is M4 (6b: at K₀ = 10⁴ the hydrogen-like Z = 2 value is off by 5e-7 with M4, 2.8e-6 with M3). `lk_rule1.py` applies the rule
as written (tests on made-up points).

New points: F7 = F(8; 7) and F7' = F(8; 7; K₀ = 3000); C8 = F(8; 8), the ω check; H4 = F(8; 4; T1h), the ladder density;
P12 = F(12; 5), the ψ check; Q4 = F(8; 4) with 64 nodes; A4 = F(8; 4) again, by this run's code. Seen points used: F4, F5, F6
(and F6 at K₀ = 3000), P10 = F(10; 5), R4 = F(8; 4; T1).

Directions (M4 unless said):
- ω: s5 = F5 − F4, s6 = F6 − F5, s7 = F7 − F6; T_ω = EC-1's `tail` at n = 7 (the larger in size of the geometric and the
  power-law tail from s7 and s6); U_ω = 2|s7| + |T_ω|.
- Tail model: u_K = max(|F7 in M3 − F7 in M4|, |F7' − F7|).
- Ladder density: d_lad = H4 − F4; U_lad = 2|d_lad|.
- ψ: s_ψ = P10 − F5, in M3 and in M4; U_ψ = max(2 max(|s_ψ(M3)|, |s_ψ(M4)|), 1e-7).
- Quadrature: dq = Q4 − F4; U_q = 2|dq|.
- Rounding: noise = the largest `noise_bound` of the new points (K₀² · 1000 · the largest radius of f / D).

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 ω series: s5, s6, s7 > 0; 0 < s6/s5 < 1; 0 < s7/s6 < 6/7 (EC-1's degree test at n = 7).
- G2 tail model: |F7(M3) − F7(M4)| ≤ |F6(M3) − F6(M4)| = 2.69e-6, and |F7' − F7| ≤ |F6(3000) − F6| = 6.95e-6.
- G3 ladder: |d_lad| ≤ 0.1 |F4 − R4| (= 1.03e-4).
- G4 ψ check: |P12 − P10| ≤ U_ψ.
- G5 quadrature: |dq| ≤ 1e-8.
- G6 reproduction: A4 equals run 15's F4 at K₀ = 10⁴ within 1e-12 in M2, M3 and M4.
- G7 rounding: noise ≤ 1e-12.
- G8 basis: ⟨p²⟩_N < ⟨p²⟩ at ω = 4 to 8, and the gap falls at each ω step.
- G9 ω check: s8 = C8 − F7 has 0 < s8 ≤ s7, and |C8 − V| ≤ u.

Value and u (an estimate): V = F7 + T_ω; u = U_ω + u_K + U_lad + U_ψ + U_q + noise. What the rule cannot see: the coefficient
−2Z²D of the ln k/k² term, which M2 to M4 hold fixed (found numerically for hydrogen-like Z = 1 and 2, not derived; in T1 the
fitted c₂'/D matched hydrogen-like Z = 2; M1's free coefficient is reported as a diagnostic); the ladder density, the ψ
direction and the quadrature at ω = 7 (measured at ω = 4, 5 and 4); a second exponent pair for the ψ-like functions of the ³P°
basis. If C8 is not finished in run 16, the outcome waits for run 17, with no value before G9 is read. No comparison is made in
this task until all my numbers are pushed.

## 6m. The mα⁵ row (infinite mass), how it is formed (run 16; written before it is formed, and before rule LK-1's outcome)

Re-read in PPY17 v4 (`helsum.tex`, fetched again on 2026-12-17, lines 279 to 306): H⁽⁵⁾ as in 6a, so for 2³S (ψ vanishes
where the electrons meet, ⟨δ³(r)⟩ = 0 and ⟨P(1/r³)⟩ = ⟨r⁻³⟩, a convergent integral) and for He⁺(1s) (⟨δ³(r)⟩ = Z³/π), with
L = ln(α⁻²):
- E⁽⁵⁾(2³S) = (4Z/3)(19/30 + L − ln k₀)⟨Σ_a δ³(r_a)⟩ − (7/(6π))⟨r⁻³⟩, with ⟨Σ_a δ³(r_a)⟩ = Q1/(2π), Q1 = ⟨4πδ³(r₁)⟩;
- E⁽⁵⁾(He⁺ 1s) = (4Z/3)(19/30 + L − ln k₀(1s; Z))(Z³/π), ln k₀(1s; Z) = ln k₀(1s; 1) + 2 ln Z.
The row is He(2³S) minus He⁺(1s), as my mα⁶ rows (section 1), in units of mα⁵, written as A + B·L so that no value of α is
needed: B = (4Z/3)(Q1/(2π) − Z³/π), A = the rest.
Inputs: ln k₀ = rule LK-1's V and u (6l; if LK-1 gives no value, no row is formed); Q1 = 16.592 071 3, u = 1.1e-7 (section 3,
run 1); ⟨r⁻³⟩ = 0.038 861 485 7 at S(16) (`out/eq_single_16_std.json`; steps −1.65e-8, −4.0e-9, −1.0e-9, −2.7e-10 from S(8),
std against fine at S(12) 1.6e-17), u = 2 × 2.7e-10 + 1.6e-17 = 5.4e-10, the rule of section 3; ln k₀(1s; 1) = 2.984 128 56 from
JM05 (arXiv:quant-ph/0504002v1, its table, n = 1, l = 0; 6b), u = 5e-9 for the last printed digit; my own photon-energy integral
reproduces it within 1.6e-7 (Z = 1) and 5e-7 (Z = 2, M4, K₀ = 10⁴), so the transcription is checked by an independent number.
u is added linearly over the inputs (each input's u times the size of its coefficient). Script: `m5_row.py`.

## 7a. Run 16: PYP16's contact operators H₈ to H₁₁ on hydrogen-like 1s (`check_contact.py`, tests `tests/test_r3c_check_contact.py`)

The check R3c's "Do" asks for before these operators are used. PYP16 = arXiv:1610.04060v1 (`herecoil.tex`, fetched on
2026-12-17), eq. labels `55` to `58`, as printed (units mα⁶, each times [δ³(r₁) + δ³(r₂)]): H₈ = Z³(m/M)(4 ln 2 − 7/2);
H₉ = Z²(m/M)(35/36 − 448/(27π²) − 2 ln 2 + 6ζ(3)/π²); H₁₀ = πZ²(139/32 − 2 ln 2 + 5/48); H₁₁ = (Z/π)(−4358/1296 − (10/27)π²
+ (3/2)π² ln 2 − (9/4)ζ(3)). The paper says H₈ is "taken from hydrogenic results", H₉ is the radiative recoil, H₁₀ and H₁₁ the
one- and two-loop corrections, and cites Eides, Grotch, Shelyuto, Phys. Rep. 342, 63 (2001).
- Hydrogen results (n = 1, S state, leading order in m/M), from CODATA 2006 = arXiv:0801.0028v1 (`main.tex`): D₆₀ = 4 ln 2 − 7/2
  in E_R = (m/M)(Zα)⁶ m/n³ [D₆₀ + ...] (eq. label `eq:errd60s` and the display before it); the radiative-recoil constant
  [6ζ(3) − 2π² ln 2 + 35π²/36 − 448/27] times α(Zα)⁵ (m/M) m/(π² n³) (`eq:radrec`); A₅₀ = (139/32 − 2 ln 2)π (`eq:sepows`) and
  V₅₀ = (5/48)π, each times (α/π)(Zα)⁵ m/n³; B₄₀ (S states) = 3π² ln 2/2 − 10π²/27 − 2179/648 − 9ζ(3)/4, times
  (α/π)²(Zα)⁴ m/n³. D₆₀ also agrees with Eides et al., arXiv:hep-ph/0002158 (`REVIEW.TEX`, eq. label `tot`).
- On one electron in 1s, ⟨δ³(r)⟩ = Z³/π. SymPy ratios, printed operator over hydrogen result: **H₈ 1/π, H₉ 1/π, H₁₀ 1, H₁₁ 1.**
  The brackets are right (H₉'s is CODATA's constant over π², H₁₁'s is B₄₀); the prefactors of H₈ and H₉ lack the factor π that
  H₁₀ has: with πZ³ and πZ² they reproduce the hydrogen results. A control (H₁₀ without its π) fails the same check.
- Reading: as printed, H₈ and H₉ are a factor π too small. I take this to be a slip in the printed operators. Whether PYP16's
  numbers used πZ³ and πZ² can only be seen from its values, at comparison time. My recoil rows will use the forms that
  reproduce hydrogen, πZ³(m/M)(4 ln 2 − 7/2) and πZ²(m/M)(...), and will say so.
- Blindness: this check is not blind to the question. In run 1 (section 0) I saw that the lead's journal calls "a factor π in
  PYP16" an open question; I did not see which operator, nor the lead's conclusion. The check uses only PYP16, CODATA 2006,
  Eides et al. and SymPy.

## 7b. Run 16: the recoil terms of H_B and H_C (and H_A) derived from PYP16's eq. label `07` (`derive_recoil_bc.py`, tests `tests/test_r3c_derive_recoil_bc.py`)

The second check R3c's "Do" asks for before the recoil rows. PYP16 v1, eq. label `07` (the Breit–Pauli Hamiltonian with a
moving nucleus), recoil part, in units of mα⁴: −(Z/2)(m/M) Σ_a [(r_a/r_a³ × P_I)·σ_a − p_a^i (δ^ij/r_a + r_a^i r_a^j/r_a³) P_I^j],
with P_I = −Σ_a p_a = −P in the centre-of-mass frame (the paper's statement after that display).
- SymPy: (1) the order of r_a/r_a³ and P in the cross product does not matter (ε^kij ∂_j(r_a^i/r_a³) = 0 with ∂ = ∇₁ + ∇₂);
  (2) the spin part, as a 4 × 4 matrix in the two-electron spin space, equals the recoil terms printed in eq. labels `49` and
  `50`, +(Z/2)(m/M)(r₁/r₁³ ± r₂/r₂³) × P · (σ₁ ± σ₂)/2, every component; (3) the spinless part equals `48`'s term
  −(Z/2)(m/M)[p₁^i(δ^ij/r₁ + r₁^i r₁^j/r₁³) + (1 ↔ 2)]P^j; (4) for one electron the spin-orbit coefficient becomes
  (Z/4)(1 + 2m/M). Controls: with P_I = +P, (2) and (3) fail.
- **Found: the recoil terms of H_B and H_C, and of H_A, follow from eq. label `07` as printed, signs included.** This checks the
  split of `07` into `48` to `50`; it does not check `07` itself against an outside source (its non-recoil part is P06's
  H⁽⁴⁾, which my mα⁶ work already uses).

## 7c. Run 16: which H_R acts on G′(P²/2)φ in the second term of PYP16's E_i (a reading; nothing computed)

R3c's "Do" asks which object I take H_R to be in the second term of eq. label `Ei`, 2⟨H_R G′[H_R − ⟨H_R⟩]G′ P²/2⟩, where the
middle H_R acts on G′(P²/2)φ: the operator of eq. label `59` (H_R = H_A − {H − E, Q}) or the differential expression of eq.
label `61` (H_R|φ⟩ = {−(E − V)²/2 − ... − p₁^i V^ij p₂^j}|φ⟩).
- `61` is H_R's action on the eigenstate φ only: it uses (H − E)φ = 0 (for example to replace p₁⁴ + p₂⁴ by 4(E − V)² and
  commutator terms). `59` is an operator identity, and only as an operator does it give ⟨H_A G′ H_A⟩ = ⟨H_R G′ H_R⟩ + first-order
  terms for the full problem with a moving nucleus. Expanding ⟨φ_M|H_R^M G′_M H_R^M|φ_M⟩ in m/M, the change of φ_M puts H_R
  between G′(P²/2)φ and G′H_Rφ, neither of which is an eigenstate. So my reading is: there H_R is the operator of `59`.
- The two choices differ on χ = G′(P²/2)φ by terms proportional to (H − E)χ = −(P²/2 − δ_M E)φ, which are first-order matrix
  elements. If PYP16 used `61` there, those terms must be in E_v or E_vi, or E_i differs from the operator form by them. The
  operator form may also need care: H_A holds p⁴ and δ functions, and between two perturbed states such matrix elements may be
  singular.
- Plan, when E_i is computed: evaluate the second term both ways, derive the difference in code (SymPy) and check it
  numerically, and say which one the comparison uses and why. No value depends on this note yet.
- Run 30: the reading above is wrong. It assumed that `62` is the derivative of the operator `59`; it is the derivative of the
  expression `61` (proved in SymPy, 8bp), so the middle H_R must be `61`. The plan to compute both ways stands.

## 6o. Run 16: trial LK-T5, what it is read for (fixed before its points; a diagnostic, no value)

Written after rule LK-1's point H4 was seen (T1h at ω = 4 lies 1.376e-4 above T1d in M4, more than G3 allows, so LK-1 gives no
value; its outcome with every point is 6n) and before LK-1's other points were read. Integrals for the trial's bases were started
at 08:21:20 UTC (integrals only).
- Points (ψ = S(8), K₀ = 10⁴, 48 nodes, 320 bits): the density series at ω = 3, T1 (ratio 4, N = 120), T1d (ratio 2, N = 200),
  T1h (about √2, N = 344) and T1q (`STEEP_QUARTER`: 10, 12, 14, 17 times 2^j, ratios 1.17 to 1.21, about 2^(1/4); N = 632);
  and T1h at ω = 5 (N = 720).
- Read for: (1) at ω = 3, the step of ln k₀ (M4; M3 in brackets) from each ladder to the next denser one, and their ratios (at
  ω = 4 the steps were +1.033e-3 and +1.376e-4, ratio 0.13); (2) the density step T1h − T1d at ω = 5, against +1.376e-4 at
  ω = 4: does it fall with ω?; (3) the ⟨p²⟩ gaps; (4) M3 − M4 at each point.
- Why: a rule LK-2 needs the density direction measured where its base is, or a basis that separates it from ω (for example
  steep functions with fewer powers of r₂ on a denser ladder). Nothing here is a value.

## 6n. Outcome of rule LK-1 (run 16)

`out/lk_rule1.json` (`lk_rule1.py`); new points in `out/lk_T1d_psi8_om7_p320_n48_K{10000,3000}.json`,
`lk_T1d_psi8_om8_p320_n48_K10000.json`, `lk_T1h_psi8_om4_p320_n48_K10000.json`, `lk_T1d_psi12_om5_p320_n48_K10000.json`,
`lk_T1d_psi8_om4_p320_n{64,48}_K10000.json`. Solves started at 08:10:02 UTC, after the rule was pushed (08:09:52).
**No value: G3 fails.** The √2 ladder T1h at ω = 4 lies 1.376e-4 above T1d (M4), more than a tenth of the step from the ratio-4
ladder (1.033e-3 at ω = 4), which G3 allows. The density step at ω = 4 is six times the ω = 6 step on T1d and 58 times the ω = 7
step. Every other guard passes:
- G1: ω steps on T1d (M4, K₀ = 10⁴) +1.017e-4, +2.276e-5, +2.39e-6 (ratios 0.224, 0.105).
- G2: at ω = 7, M3 − M4 = 2.38e-6 (limit 2.69e-6) and M4(3000) − M4(10⁴) = 5.88e-6 (limit 6.95e-6).
- G4: S(12) − S(10) at ω = 5 is −2.4e-8 (M4; M3 −4.1e-8), inside U_ψ = 1e-7.
- G5: 64 nodes change ln k₀ by −4.6e-10. G6: this run's code reproduces run 15's F4 to all 15 printed digits (M2, M3, M4).
- G7: the largest rounding bound is 7.7e-58 (arb radii of f at most 2.6e-67).
- G8: the ⟨p²⟩ gaps at ω = 4 to 8 are 1.36e-5, 1.23e-6, 8.7e-8, 1.66e-8, 2.9e-9 (each below the one before).
- G9: C8 (ω = 8, N = 890) = 4.364 037 788 (M4; M3 4.364 040 104): s8 = +4.83e-7, 0.20 of s7, inside V ± u.
- Rejected numbers, not a value: V = F7 + T_ω = 4.364 037 722 (T_ω = +4.2e-7, the power-law tail), u = 2.86e-4, of which 2.75e-4 is U_lad (`V_if_passed`, `u_if_passed`).
- M1 (diagnostic): its free ln k/k² coefficient per unit D is −6.99 at ω = 7 (K₀ = 10⁴), the same as the hydrogen-like Z = 2 fit
  on the same window (6b's run: −223.6/32 = −6.99). So helium's f(k) is consistent with the fixed −2Z²D of M2 to M4.
- Reading: on T1d the ω series converges fast (last ratio 0.105), but to a limit that the ladder sets. The density direction is
  the larger error, at least at ω = 4. Whether it shrinks with ω is what trial LK-T5 (6o, 6p) measures.

## 6p. Run 16: the points of trial LK-T5 (read after 6o was pushed; a diagnostic, no value)

`out/lk_{T1,T1d,T1h,T1q}_psi8_om3_p320_n48_K10000.json`, `out/lk_T1h_psi8_om5_p320_n48_K10000.json`. ψ = S(8), K₀ = 10⁴, M4:
- (1) ω = 3, ladders T1, T1d, T1h, T1q (N = 120, 200, 344, 632): 4.359 335 5, 4.362 648 8, 4.364 238 9, 4.364 852 6; steps
  +3.31e-3, +1.59e-3, +6.14e-4 (ratios 0.48, 0.39); ⟨p²⟩ gaps 9.3e-4 down to 3.2e-4; M3 − M4 from 9.6e-4 down to 2.5e-5. At
  ω = 3 the ψ-like part is far from converged (the gap is 3e-4), and the denser ladders read above T1d's ω = 8 value: ω = 3 is no
  guide to higher ω.
- (2) ω = 5: T1h (N = 720) = 4.364 035 545 (M3 − M4 = 2.6e-6, gap 3.7e-7). The density step T1h − T1d is +2.34e-5 (M3 +2.05e-5),
  against +1.376e-4 at ω = 4: it falls by a factor 0.17 per ω step, about as fast as T1d's ω steps. T1h at ω = 5 lies 2.2e-6
  below T1d at ω = 8 (4.364 037 788).
- (3), (4): above. M1's free coefficient per unit D is −6.99 again. The largest arb radius of f was 7e-38 (T1q); harmless.
- Reading: the density step and the ω steps shrink together, so T1d's ω series to ω = 8 has probably absorbed most of the density
  error; above ω = 5 this is not measured. For orientation only, not a value: ln k₀(2³S) ≈ 4.364 038 on these bases. Not compared
  with anything.
- What a rule LK-2 needs: the density step at ω = 6 (T1h, N = 928, about 30 minutes alone on one core) as a check point no trial has
  seen, with the steps at ω = 4 and 5 (ratio 0.17) as its series; the base T1d at ω = 8 (seen) with its ω tail; the tail models, ψ
  and quadrature as in LK-1, where all passed.

## 6q. Run 16: the k integral split over processes (`lk_he.py`, tests `tests/test_r3c_lk_split.py`)

`lk_he.py solve PSI OMEGA LABEL PREC NODES K0S part I N` computes f(k) at every N-th k from the I-th (in the order the integral asks
for them) and stores it in the git-ignored `cache/`; `... combine N` then finishes exactly as an unsplit solve. On a tiny basis the
two give the same file to the last printed digit (test), and on run 16's T1 point at ω = 3 (K₀ = 10⁴) the refactored unsplit
path, and a three-way split, reproduce the stored point exactly (every model, the low part, ⟨p²⟩_N, the radii, the f samples).
So rule LK-2's point T1h at ω = 6 (N = 928, about 36 CPU minutes) takes about 10 minutes over four processes.

## 6r. Rule LK-2 for the value of ln k₀(2³S) (run 17; fixed and pushed before any of its new points)

What I knew when I wrote it: every ln k₀ point of runs 15 and 16 (6c to 6q), rule LK-1 and its failed guard G3 (6n), trial
LK-T5 (6p), and my memory of a published ln k₀(2³S) to about four digits (closeness to it is not a criterion). The integrals
of the new check point (T1h, ψ = S(8), ω = 6, N = 928) were built from 08:56:54 to 08:58:23 UTC (`lk_he.py build 8 6 T1h`,
integrals only; no solve on them before this push).

Points, all ψ = S(8), K₀ = 10⁴, model M4 unless said (`lk_he.solve` as in 6l: 48 Gauss–Legendre nodes, 320 bits, tail fits on 9
points in [K₀/100, K₀]). Seen: T1d at ω = 4 to 8 (F4 to F7, C8), F6 and F7 at K₀ = 3000, T1h at ω = 4 and 5 (H4, H5), ψ = S(10)
and S(12) at ω = 5 (P10, P12), 64 nodes at ω = 4 (Q4), T1d at ω = 3 (R3, run 16). New: **H6** = T1h at ω = 6 (the density
check point no trial has seen), computed by `lk_he.py ... part I 4` and `combine 4`; **A3** = T1d at ω = 3 again, by the same
split over four processes (stored as `out/lk_T1d_psi8_om3_p320_n48_K10000_split4.json`). `lk_rule2.py` applies the rule as
written (tests on made-up points, `tests/test_r3c_lk_rule2.py`).

Directions:
- ω, base ω = 8 on T1d: s5 to s8 (seen: +1.017e-4, +2.276e-5, +2.39e-6, +4.83e-7); T_ω = EC-1's `tail` at n = 8 from s6, s7,
  s8 (the larger in size of the geometric and power-law tails; from seen points it is +1.68e-7, the power law, q = 12.0);
  U_ω = 2|s8| + |T_ω| (seen: 1.13e-6).
- Tail model: u_K = max(|C8(M3) − C8(M4)|, |F7(K₀ = 3000) − F7|) (seen: 2.32e-6 and 5.88e-6; no K₀ = 3000 point exists at ω = 8).
- Ladder density: d_ω = T1h − T1d at ω = 4, 5, 6 (seen: d4 = +1.376e-4, d5 = +2.34e-5, ratio 0.17); ρ6 = d6/d5;
  U_lad = 2|d6|·ρ6: the ω = 6 step carried one ω step further (to ω = 7, though the base is at ω = 8), and doubled for ladders
  denser than √2 (at ω = 3 the step from T1h to the quarter-octave ladder was 0.39 of the step from T1d to T1h, 6p).
- ψ: U_ψ = max(2 max(|P10 − F5| in M3 and M4), 1e-7) (seen: 1e-7). Quadrature: U_q = 2|Q4 − F4| (seen: 9.1e-10).
- Rounding: noise = the largest `noise_bound` of F7, F7(3000), C8, H4, H5, H6, P12, Q4.

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 ω series (seen): s5 to s8 > 0; s6/s5 and s7/s6 in (0, 1); `tail` accepts n = 8 (0 < s8/s7 < 7/8).
- G2 tail model (seen): |C8(M3) − C8(M4)| ≤ |F6(M3) − F6(M4)| (2.69e-6) and |F7(3000) − F7| ≤ |F6(3000) − F6| (6.95e-6).
- G3 density (new): d4, d5, d6 > 0 and 0 < ρ6 ≤ 1/2.
- G4 ψ (seen): |P12 − P10| ≤ U_ψ. G5 quadrature (seen): |Q4 − F4| ≤ 1e-8.
- G6 reproduction (new): A3 equals R3 within 1e-12 in M2, M3 and M4.
- G7 rounding: noise ≤ 1e-12.
- G8 basis: ⟨p²⟩_N < ⟨p²⟩ at every T1d and T1h point; the T1h gap falls from ω = 4 to 5 to 6; at ω = 6 the T1h gap lies below
  T1d's (T1h contains T1d).
- G9 check point (new): |H6 − V| ≤ u.

Value and u (an estimate): V = C8 + T_ω (= 4.364 037 957, from seen points only); u = U_ω + u_K + U_lad + U_ψ + U_q + noise
(7.1e-6 from seen points, plus U_lad). What the rule cannot see: the density step at ω = 7 and 8 (extrapolated from ω = 6);
K₀ = 3000 at ω = 8 (taken at ω = 7); the fixed −2Z²D of the ln k/k² term (M1's free fit agreed, 6n); ψ and the quadrature at
ω = 8 (measured at ω = 5 and 4); the pruning of the steep functions (a ≤ 1, c ≤ 1) and a second exponent pair for the ψ-like
functions. If G9 cannot be read in run 17, the outcome waits, with no value before it. If LK-2 gives a value, the mα⁵ row is
formed by 6m with LK-2's V and u in place of LK-1's (`m5_row.py` now reads `out/lk_rule2.json`). No comparison is made in this
task until all my numbers are pushed.

## 6s. Outcome of rule LK-2 (run 17)

`out/lk_rule2.json` (`lk_rule2.py`). New points: H6 = `out/lk_T1h_psi8_om6_p320_n48_K10000.json` (four parts started at 09:01:00
UTC, after the rule was pushed at 09:00:56; 785 to 821 s each; combined at 09:15:22) and A3 =
`out/lk_T1d_psi8_om3_p320_n48_K10000_split4.json`. **All nine guards pass: ln k₀(2³S) = 4.364 037 957, u = 7.8e-6** (an estimate;
ψ = S(8), infinite mass, the Rydberg as the unit inside the logarithm, PPY17 eq. (19)).
- G3: the density step at ω = 6 is d6 = +2.85e-6 (M3 +2.47e-6), against +1.376e-4 and +2.34e-5 at ω = 4 and 5: ratios 0.170, then
  ρ6 = 0.122. U_lad = 2|d6|ρ6 = 6.9e-7.
- G9: H6 = 4.364 037 764 lies 1.9e-7 below V (in M3, 2.1e-6 above), far inside u.
- G6: A3 equals R3 to every printed digit (M2, M3, M4, the low part, ⟨p²⟩_N, the f samples).
- G7: the largest rounding bound is 4.1e-53 (H6; arb radius of f at most 1.4e-62). G8: T1h's ⟨p²⟩ gaps at ω = 4, 5, 6 are 9.1e-6,
  3.7e-7, 1.4e-8; T1d's at ω = 6 is 8.7e-8.
- Seen guards, as stated in 6r: G1 (ratios 0.224, 0.105, 0.202; T_ω = +1.68e-7, the power-law tail, q = 12.0), G2 (M3 − M4 at
  ω = 8 is 2.32e-6; K₀ = 3000 minus 10⁴ at ω = 7 is 5.88e-6), G4 (S(12) − S(10) = −2.4e-8), G5 (64 nodes: −4.6e-10).
- u = U_ω 1.13e-6 + u_K 5.88e-6 + U_lad 6.9e-7 + U_ψ 1.0e-7 + U_q 9e-10 + rounding. Three quarters of u is u_K, the step from
  K₀ = 3000 to 10⁴ at ω = 7; on hydrogen-like Z = 2 (6b) the error at K₀ = 10⁴ was about a tenth of that step, so u is probably
  generous there.
- M1's free ln k/k² coefficient is −231.82 at both H6 and C8 (−6.99 per unit D, as before).
- Reading: the density step falls with ω about as fast as T1d's ω steps, and the denser ladder at ω = 6 lands 1.9e-7 from V. So the
  ladder question that stopped rule LK-1 is settled at the level of u. Not compared with anything.

## 6t. The mα⁵ row (run 17; formed by 6m with rule LK-2's value)

`out/m5_row.json` (`m5_row.py`). He(2³S) minus He⁺(1s), infinite mass, in units of mα⁵, E⁽⁵⁾ = A + B ln(α⁻²) (estimates):
**A = −0.908 536 06, u = 5.5e-5; B = 0.251 282 882, u = 4.6e-8.**
- Parts: He(2³S) A = −26.285 657 4, B = (8/3)Q1/(2π) = 7.041 893 79; He⁺(1s) A = −25.377 121 3, B = 64/(3π) = 6.790 610 91.
- u_A: from ln k₀ 5.50e-5 (99.6 per cent), Q1 1.7e-7, ln k₀(1s) (JM05) 3.4e-8, ⟨r⁻³⟩ 2e-10. u_B: from Q1 only.
- Inputs as 6m: ln k₀ = 4.364 037 957 (6s), Q1 = 16.592 071 3 (run 1), ⟨r⁻³⟩ = 0.038 861 485 7 (S(16)), ln k₀(1s; 1) = 2.984 128 56
  (JM05, checked by my own photon-energy integral, 6b). No value of α is used, and nothing was compared.

## 8. The recoil rows (run 17 on)

## 8a. Rule MP-1 for the mass-polarization coefficients of 2³S (run 17; fixed and pushed before any of its points)

Groundwork (this run, no helium value): `mpol.py` builds p₁·p₂ = −∇₁·∇₂ exactly (rationals from the S7 integrals) in the S8
solver's basis and convention. The formula for ∇₁f·∇₂g in r₁, r₂, r₁₂ is checked against Cartesian differentiation in SymPy
(`derive_mpol.py`; two wrong variants are rejected), and the Laurent factors are multiplied out in code. Tests
(`tests/test_r3c_mpol.py`): the matrices from the two orders of integration by parts are equal and exactly symmetric; functions
without r₁₂ give exactly zero; for Z = 3 (so no helium number is seen) the central difference of the lowest triplet eigenvalue of
H + λP equals ⟨P⟩ within 1e-12.

Definitions (from the Hamiltonian, not from a paper): in the centre-of-mass frame H = Σ p_a²/(2m) + (p₁ + p₂)²/(2M) + V =
Σ p_a²/(2μ) + p₁·p₂/M + V, μ = mM/(m + M); scaling lengths by m/μ gives E = (μ/m) ε(μ/M), with ε(λ) the lowest ³S level of
h(λ) = p₁²/2 + p₂²/2 + V + λ p₁·p₂ (a standard scaling, stated here). ε₁ = ε′(0) = ⟨p₁·p₂⟩ and ε₂ = ε″(0)/2 (second-order mass
polarization). `mp_rule1.series` expands E in m/M in SymPy: E = ε₀ + (m/M)(ε₁ − ε₀) + (m/M)²(ε₀ − 2ε₁ + ε₂) + ... (tested).
He⁺(1s) has no p₁·p₂: ε = −Z²/2 exactly. Which form a comparison uses is decided when the lead's and published rows are read.

Points (`mp_rule1.py points`; the psi caches S(10) to S(16) were rebuilt from 09:20:29 UTC, energies only, seen in run 1): for
Ω = 8, 10, 12, 14, 16 (ψ = S(Ω), run 1's single pair (5/2, 4/5), N = 165 to 969): e1 = x^T P x / x^T S x from the cached vector;
the lowest eigenvalues of h(0) and h(±λ), λ = 10⁻⁸, by the shared `lowest_eigenvalue` (512 bits, shift −2.1752); d1 = the central
difference (a second path to ε₁); e2 = [ε(λ) − 2ε(0) + ε(−λ)]/(2λ²); and e2 at Ω = 12 with λ = 10⁻⁷.

Value (an estimate, section 3's rule): ε₁ = e1(16), u = 2|e1(16) − e1(14)|; ε₂ = e2(16), u = 2|e2(16) − e2(14)|.
Guards (if one fails, no value; not changed after the points are in): G1 the steps of e1 and of e2 shrink in size from Ω = 12 to 14
to 16; G2 |d1 − e1| ≤ 1e-12 at every Ω; G3 e2 < 0 at every Ω; G4 |e2(12; λ = 10⁻⁷) − e2(12; 10⁻⁸)| ≤ 1e-9; G5 ε(0) equals the
cached energy within 1e-35. What it cannot see: a second exponent pair (the response to p₁·p₂ is smooth, but this is not tested);
for e2 the response space is ψ's basis, and since the second-order sum in a basis lies above the full one (Hylleraas), e2 can only
fall with a richer response space; u comes from the Ω step only.

## 8b. Outcome of rule MP-1 (run 17)

`out/mp_rule1.json`; points `out/mp_points_{8,10,12,14,16}.json` and `out/mp_points_12_lam7.json` (started at 09:22:13 and 09:22:53
UTC, after the rule was pushed at 09:22:10; the Ω = 16 point took 6.5 minutes). **All five guards pass** (estimates, reduced-mass
atomic units, 2³S):
- **ε₁ = ⟨p₁·p₂⟩ = 0.007 442 130 710 2, u = 4.3e-11.** Steps from Ω = 8: −7.52e-9, −9.68e-10, −1.36e-10, −2.14e-11 (ratios 0.13,
  0.14, 0.16). The central difference of eigenvalues agrees with x^T P x / x^T S x to 4.8e-19 at every Ω (the λ² term).
- **ε₂ = −0.057 496 501 946, u = 3.4e-10.** Steps: +5.18e-9, +2.93e-9, +7.04e-10, +1.72e-10 (ratios 0.57, 0.24, 0.25). They are
  positive, so ψ's own convergence outweighs the richer response space here (with a fixed ψ the second-order sum could only fall).
  λ = 10⁻⁷ against 10⁻⁸ at Ω = 12: −2.3e-16. ε(0) reproduces the cached energies to all 40 printed digits.
- The series in m/M (`series`, units mα²; ε₀ = −2.175 229 378 229, the S(16) energy of run 1): E(2³S) = ε₀ + (m/M)(ε₁ − ε₀) +
  (m/M)²(ε₀ − 2ε₁ + ε₂) + ... with coefficients −2.175 229 378 23, +2.182 671 508 94, −2.247 610 141 60. He⁺(1s):
  −2/(1 + m/M) = −2 + 2(m/M) − 2(m/M)² + ... (exact).
- Not compared with anything. A geometric tail at the last ratios would move ε₁ by about −4e-12 and ε₂ by about +6e-11, inside u.
- The scaling E = (μ/m) ε(μ/M) of 8a is now checked in code (`tests/test_r3c_mpol.py`, `test_reduced_mass_scaling`): for Z = 3,
  M = 7, μ = 7/8 in exact rationals, the level of T/μ + p₁·p₂/M − Z/r₁ − Z/r₂ + 1/r₁₂ on a basis equals μ times the level of
  h(μ/M) on the basis with exponents divided by μ, to 1e-49; without the factor μ/M on p₁·p₂ they differ by more than 1e-8.

## 8c. Plan for the rest of the recoil rows (run 17; nothing computed)

Each item gets a rule pushed before its points; the comparisons come last.
1. Nonrelativistic m/M row: from ε₀, ε₁, ε₂ (8b) and He⁺(1s) exactly. Its form (μ/M or m/M, with or without He⁺) is set when the
   lead's and published rows are read. If a third order is needed, ε₃ follows from eigenvalues at ±λ and ±2λ with the same code.
2. mα⁴ recoil row (PYP21 Table 6, column (m/M)¹): find PYP21's arXiv ID and its definition of the column first. Expected parts:
   the reduced-mass scaling of each Breit–Pauli term; the recoil part of H_A from PYP16's eq. label `07` (checked in 7b) as an
   expectation value (a new operator, like the orbit–orbit term with r_a in place of r₁₂); and the cross term 2⟨H⁽⁴⁾ G′ p₁·p₂⟩, as
   the λ-derivative of ⟨H⁽⁴⁾⟩ on the eigenvectors of h(±λ) (`mpol.py` and the run-1 quadrature; the first-order change of ψ under
   p₁·p₂ is smooth, unlike E′_A's).
3. mα⁵ recoil row: PPY17 v4 eq. (18), δ_M H⁽⁵⁾, re-read first. It needs the λ-derivatives of ⟨δ³(r_a)⟩ and ⟨r⁻³⟩ (as in item 2)
   and the mass correction to ln k₀ (the k integral of 6b with h(λ) and the recoil factor in the dipole operator, from the source).
4. PYP16's α⁶m²/M terms E_i to E_vii: H₈ to H₁₁ in the forms that reproduce hydrogen (7a); the recoil terms of H_B and H_C as
   derived (7b); E_i's second term both ways (7c).
5. The mα⁶ recoil row as a whole (PYP21 Table 6), stating for each of the seven parts its He⁺(1s) part and whether it is computed
   or taken from the paper.
- ln k₀ (6s): three quarters of its u is the K₀ = 3000 to 10⁴ step at ω = 7. A K₀ = 3 × 10⁴ point at ω = 8 (the dense ladder reaches
  κ = 5120) would show whether the tail-model term can be cut; not needed for the comparison with u as it is.

## 8d. Rule MR4-1 for the mα⁴ recoil row of 2³S (run 18; fixed and pushed before any of its points)

Sources (run 18). PYP21 = arXiv:2103.01037**v2** (`hea7lamb_v2.tex`, fetched 2026-12-17). Its sixth table (source label
`tab:5`, caption "Breakdown of theoretical contributions to the ionization (centroid) energies ... in MHz") has the columns
(m/M)⁰, (m/M)¹, (m/M)², (m/M)³ of the expansion of its eq. labels `04` and `05`: E = Σ_i α^i E⁽ⁱ⁾(m/M),
E⁽ⁱ⁾ = E^(i,0) + (m/M) E^(i,1) + .... So "the mα⁴ recoil row" is α⁴ (m/M) E^(4,1) mc², in m/M (not μ/M). I printed the table's
layout with every digit masked: the signs show that each row is He(2³S) minus He⁺(1s) (the α² (m/M)⁰ entry is negative), as
in P06's Table II. PYP21 takes the theory to mα⁶ from PPY17 (arXiv:1704.06902v4, `helsum.tex`), whose display after eq. label
`e23` and `10` gives, with δ_M H = P²/2, P = −p₁ − p₂ (eq. label `10`):
E^(4,1) = 2⟨H⁽⁴⁾ (E − H)'⁻¹ δ_M H⟩ + ⟨δ_M H⁽⁴⁾⟩, H⁽⁴⁾ = −(p₁⁴ + p₂⁴)/8 + (Zπ/2)[δ³(r₁) + δ³(r₂)] + πδ³(r) − (1/2)p₁^i(δ^ij/r + r^i r^j/r³)p₂^j,
δ_M H⁽⁴⁾ = (Z/2) Σ_a p_a^i (δ^ij/r_a + r_a^i r_a^j/r_a³) P^j (spinless nucleus; spin terms do not enter the centroid).

Reading (mine, stated so it can be checked). The operator O_a^ij = δ^ij/r_a + r_a^i r_a^j/r_a³ is transverse (∂_i O^ij = 0), so
p_a^i O_a^ij P^j is hermitian and, for real ψ, ⟨δ_M H⁽⁴⁾⟩ = −(Z/2) Σ_a ∫ ∇_aψ·O_a·(∇₁ + ∇₂)ψ = −Z[R11 + R12] with
R11 = ∫ ∇₁ψ·O₁·∇₁ψ and R12 = ∫ ∇₁ψ·O₁·∇₂ψ (normalized; the a = 2 terms equal the a = 1 terms by exchange). δ_M H = T + p₁·p₂ with
T = (p₁² + p₂²)/2, so the cross term splits into a normal part N and a mass-polarization part M. For an exact eigenfunction,
H + xT = (1 + x)T + V has eigenfunctions ψ(r/(1 + x)), so N = −4⟨−Σp_a⁴/8⟩ − 3⟨(Zπ/2)Σδ³(r_a) − OO/2⟩ = ⟨p₁⁴⟩ − (3Z/4)Q1 + (3/2)⟨OO⟩
(run 1's quantities, section 3). The πδ³(r) term is zero for a triplet, also in first order (p₁·p₂ and T keep ψ antisymmetric).
He⁺(1s): the same formulas give N = 5Z⁴/2 − 3Z⁴/2 = Z⁴ and ⟨δ_M H⁽⁴⁾⟩ = −(Z/2)·2Z³ = −Z⁴, so E^(4,1)(He⁺ 1s) = 0 (to be checked in
SymPy in this run's tests; the same code gives Z⁴(n − 1)/(2n⁴) for a hydrogen-like ns state, which is the m/M term of the
reduced-mass Dirac formula with its −μ²(f − 1)²/(2(m + M)) term as I remember it; not re-read from a source here).
So the row is E41 = E^(4,1)(He 2³S) − 0.

Points (`recoil4.py`, this run), for ψ = S(Ω), Ω = 8, 10, 12, 14, 16 (run 1's single pair, cached vectors x), quadrature 'std'
of section 2, and Ω = 12 also on 'fine':
- N_s(Ω) = ⟨p₁⁴⟩ − (3Z/4)Q1 + (3/2)⟨OO⟩ from this run's pass (it must reproduce run 1's values; G4).
- Response vectors x'_A = −(H − ES)⁺(A − ⟨A⟩S)x for A = T and A = P = p₁·p₂, from exact rational H, S, T (the S8 solver's element
  routine) and P (`mpol.py`), by the bordered system [[H − ES, Sx], [xᵀS, 0]] solved in 512-bit arb, E = xᵀHx/xᵀSx.
- N_r(Ω) = 2⟨H⁽⁴⁾(E − H)'⁻¹ T⟩ and M_r(Ω) = 2⟨H⁽⁴⁾(E − H)'⁻¹ p₁·p₂⟩, each as 2[B(ψ, φ) − ⟨H⁽⁴⁾⟩⟨ψ|φ⟩]/⟨ψ|ψ⟩, with φ the function of x'_A
  and B the symmetric bilinear form of H⁽⁴⁾ on the same quadrature (p⁴ as ∇₁²ψ ∇₁²φ, OO symmetrized, δ³(r₁) by the
  one-dimensional rule of section 2).
- R11(Ω), R12(Ω) by quadrature in two forms: Cartesian (frame of section 2), and from the partials in (r₁, r₂, r) with the
  direction cosines K1, K2, K3 of `mpol.py` (the formula checked in SymPy against Cartesian derivatives in this run).
- E41(Ω) = N_s + M_r − Z(R11 + R12).

Value: V = E41(16). u = max(2|E41(16) − E41(14)|, |N_r(16) − N_s(16)|) + |E41_fine(12) − E41_std(12)|: twice the last basis step,
or the spread of the two paths of the normal part if larger (PREREGISTRATION.md section 2), plus the quadrature check.
Guards (if one fails, no value; not changed after the points are in):
- G1: |E41(12) − E41(10)| > |E41(14) − E41(12)| > |E41(16) − E41(14)|.
- G2: the response vectors are right: at every Ω, xᵀ(P − ⟨P⟩S)x'_P / xᵀSx equals run 17's second-order e2(Ω)
  (`out/mp_points_Ω.json`) within 1e-12, and the quadrature ⟨ψ|φ⟩/⟨ψ|ψ⟩ is below 1e-10 in size for both responses.
- G3: the Cartesian and partials forms of R11 and of R12 agree within 1e-10 at every Ω.
- G4: ⟨H⁽⁴⁾⟩ of this pass equals run 1's E4(Ω) (`out/eq_single_Ω_std.json`) within 1e-10 at every Ω.
- G5: |N_r(Ω) − N_s(Ω)| shrinks from Ω = 12 to 14 to 16.
What it cannot see: a second exponent pair (as for every first-order quantity of run 1), and any error common to N_s and N_r.
A diagnostic, not a guard: the second-order T energy xᵀ(T − ⟨T⟩S)x'_T/xᵀSx, which tends to E for an exact eigenfunction.
Nothing is compared with the lead or a paper in this rule; the conversion to MHz waits for the comparison script.

## 8e. Outcome of rule MR4-1 (run 18)

Points `out/r4_point_{8,10,12,14,16}_std.json` (started at 09:47:27 UTC, after the rule was pushed at 09:43; the Ω = 12 'fine'
point was still running when this was written). **No value: G2 fails at Ω = 16.** The quadrature overlaps ⟨ψ|φ⟩/⟨ψ|ψ⟩ of the
two responses are −6.95e-10 (T) and −9.98e-10 (p₁·p₂), above the 1e-10 the rule allowed; at Ω = 14 they were −6.3e-11 and
−1.5e-11, at Ω ≤ 12 at most 2.4e-12. The cause is double-precision cancellation in evaluating ψ and φ at Ω = 16: the quadrature
norm of ψ itself is off by 1.65e-10 there (run 1 saw the same, section 2), and the rule's 1e-10 did not allow for it. The rest:
- G2's first clause passes: xᵀ(P − ⟨P⟩S)x'_P/xᵀSx equals run 17's e2 to 2.3e-21 or better at every Ω (a linear solve against a
  second difference of eigenvalues). G3 passes (the two forms of R11 and R12 agree to 2e-18). G4 passes (⟨H⁽⁴⁾⟩ equals run 1's E4
  within 1.1e-14). G1 and G5 pass (below).
- E41 (mα⁴ units, coefficient of m/M): 0.089 202 645 (Ω 8), 0.089 187 902 (10), 0.089 185 707 (12), 0.089 185 213 (14),
  0.089 185 089 (16); steps −1.47e-5, −2.20e-6, −4.94e-7, −1.24e-7 (ratios 0.149, 0.225, 0.251).
- N_r − N_s: 2.31e-5, 5.27e-6, 1.54e-6, 4.86e-7, 1.52e-7 (ratios 0.23, 0.29, 0.32, 0.31).
- Parts at Ω = 16: N_s = 16.952 319 201, M_r = 0.042 196 766, −Z(R11 + R12) = −16.905 330 878 (R11 = 8.442 452 06, R12 = 0.010 213 38).
  E41 is a cancellation of two parts of size 17 to 0.5 per cent.
- The second-order T energy tends to E: −2.175 229 10 (Ω 8) ... −2.175 229 377 6 (Ω 16), against E = −2.175 229 378 2.
Rejected, not a value: E41(16) with MR4-1's u.

## 8f. Rule MR4-2 for the mα⁴ recoil row (run 18; written knowing every point of 8e, pushed before its new points)

MR4-2 is MR4-1 with one change: the overlap clause of G2, which only measured double-precision cancellation, is replaced by a
direct rounding probe at Ω = 16, and its result enters u. New points (`recoil4.py probe 16 SEED`, seeds 1 and 2; not seen by
any rule): the Ω = 16 pass repeated with every double coefficient of x, x'_T and x'_P multiplied by (1 + η), η Gaussian with
standard deviation 1e-15 (about nine times the double rounding unit; the evaluation's own rounding is of that kind).
- G2 (new): the first clause of MR4-1's G2 (e2 to 1e-12 at every Ω); the overlaps below 1e-10 at Ω ≤ 14; and each probe moves
  E41(16) by at most 1e-8 (a twelfth of the last basis step).
- G1, G3, G4, G5 as in MR4-1 (they passed).
- V = E41(16). u = max(2|E41(16) − E41(14)|, |N_r(16) − N_s(16)|) + |E41_fine(12) − E41_std(12)| + max |probe shift of E41(16)|.
If the 'fine' point of MR4-1 is missing, no value. What it cannot see: as MR4-1.

## 8g. Outcome of rule MR4-2 (run 18)

The Ω = 12 'fine' point (`out/r4_point_12_fine.json`, finished at 10:00 UTC, before MR4-2 was pushed but read after it): E41
changes by +3.5e-12 against 'std'. Probe 1 (`out/r4_probe_16_1.json`, started at 10:00:43 after MR4-2 was pushed at 10:00:28):
**E41(16) moves by +1.83e-7, so G2 fails and MR4-2 gives no value.** The same probe moves E4 by −4.2e-8, N_s by +1.24e-7, M_r by
+5.7e-8 and the overlap ⟨ψ|φ_P⟩ by −1.4e-8. So at Ω = 16 a relative 1e-15 change of the coefficients (about nine rounding units)
moves E41 by more than the last basis step (−1.24e-7): the Ω = 16 point is limited by double-precision evaluation of ψ and φ,
and its step cannot set u. Probe 2 was still running when this was written; it is recorded in `out/r4_probe_16_2.json`.

## 8h. Rule MR4-3 for the mα⁴ recoil row (run 18; written knowing every point of 8e and 8g, pushed before its new points)

Base Ω = 14, the largest basis whose overlaps passed MR4-1's 1e-10. New points, not seen by any rule: `recoil4.py probe 14 SEED`,
seeds 1 and 2 (relative 1e-15 noise on every coefficient of x, x'_T and x'_P, as in MR4-2).
- V = E41(14). u = max(2|E41(14) − E41(12)|, |N_r(14) − N_s(14)|) + |E41_fine(12) − E41_std(12)| + max |probe shift of E41(14)|.
- G1': |E41(10) − E41(8)| > |E41(12) − E41(10)| > |E41(14) − E41(12)|. G2': MR4-1's e2 clause at every Ω; overlaps ≤ 1e-10 at
  Ω ≤ 14; each Ω = 14 probe moves E41(14) by at most a tenth of u without its probe term. G3, G4 as in MR4-1.
  G5': |N_r − N_s| shrinks from Ω = 10 to 12 to 14. G6 (check point, seen): |E41(16) − V| ≤ u.
- If a probe is missing, no value. What it cannot see: as MR4-1; and the basis direction beyond Ω = 14 only through G6.

## 8i. Plan for the mα⁵ recoil row (run 18; a reading, nothing computed)

PPY17 gives δ_M H⁽⁵⁾ but defines δ_M ln k₀ only in words. YP10 = arXiv:1001.0406**v2** (`helike8.tex`, fetched 2026-12-17; in the
shared source list) writes the same correction out, in m/M (eq. labels `e1`, `e2`): `E51` 𝓔⁽⁵⁾_M = (m/M)(𝓔₁ + 𝓔₂ + 𝓔₃) +
⟨H⁽⁵⁾_fs,rec⟩ (the last term enters the fine structure only); `E511` 𝓔₁ = −3𝓔⁽⁵⁾_∞ + (4Z/3)Σ⟨δ³(r_a)⟩ − (14/3)Σ⟨δ³(r_ab)⟩ (the
last term is zero for a triplet); the next display, 𝓔₂ = Z²[−(2/3)ln(Zα) + 62/9 − (8/3)ln(k₀/Z²)]Σ⟨δ³(r_a)⟩ − (14Z²/3)ΣQ̃_a;
and 𝓔₃, the first-order change of 𝓔⁽⁵⁾_∞ under the mass-polarization operator (eq. label `MP`), which contains ln(k₀)_M of
the appendix, eq. label `be4` (a photon-energy integral, with J_M(k), w_M(k), R_M(κ) and δφ = δ_Mφ − φ δ_M D/D written out).
Steps for the next run, each under a rule written first:
1. A SymPy check that YP10's 𝓔₁ + 𝓔₂ + 𝓔₃ and PPY17's 2⟨H⁽⁵⁾(E − H)'⁻¹δ_M H⟩ + ⟨δ_M H⁽⁵⁾⟩ are the same, term by term (the T part
   of δ_M H by scaling: δ³ and P(1/r³) scale as s⁻³, ln k₀ shifts with the energy unit), and which parts each puts in δ_M ln k₀.
2. The 2³S pieces: the p₁·p₂ change of Σ⟨δ³(r_a)⟩ (recoil4's δ bilinear with φ_P) and of ⟨1/r³⟩ (a 1/r³ bilinear, finite for a
   triplet); Q̃_a (the regularized electron–nucleus ⟨1/r_a³⟩, new: a subtraction at r_a = 0 on the one-dimensional rule); ln(k₀)_M
   by `be4` with `lk_he.py`'s k integral and the ³S response φ_P of `recoil4.responses`, at Ω ≤ 14 (8g: Ω = 16 is limited by
   double precision in the quadrature).
3. He⁺(1s) by the same formulas (one electron: no p₁·p₂, so ln(k₀)_M = 0 there), so the row is He minus He⁺.

## 8j. Outcome of rule MR4-3 (run 18)

Probes `out/r4_probe_14_{1,2}.json` (started at 10:10:26 UTC, after MR4-3 was pushed at 10:10:25); `recoil4.py apply` writes
`out/r4_rule{1,2,3}.json` (MR4-1 and MR4-2 again: no value, G2). **All six guards of MR4-3 pass** (estimates):
- **E^(4,1)(2³S) = E41(14) = 0.089 185 213, u = 1.0e-6** (mα⁴ units, the coefficient of m/M; He⁺(1s) contributes 0, so this is
  the row He minus He⁺). u = 9.88e-7 (twice the Ω = 12 to 14 step) + 1.4e-8 (the larger probe) + 3e-12 (quadrature).
- The probes move E41(14) by −3.5e-9 and −1.4e-8 (at Ω = 16: +1.8e-7 and −8.4e-8). The check point Ω = 16 lies 1.24e-7 below V.
  The steps (ratios 0.15, 0.23, 0.25) suggest the limit lies about 0.16e-6 below V, well inside u.
- Parts at Ω = 14: N_s = 16.952 319 335 (⟨p₁⁴⟩ = 41.835 541 13, Q1 = 16.592 071 40, ⟨OO⟩ = 0.003 256 86); N_r − N_s = 4.9e-7;
  M_r = 0.042 196 760; ⟨δ_M H⁽⁴⁾⟩ = −Z(R11 + R12) = −16.905 330 882 (R11 = 8.442 452 06, R12 = 0.010 213 38).
- In MHz the row is α⁴(m/M)E41 times mc²/h; that conversion, with PYP21's constants, belongs to the comparison script.
Not compared with anything yet.

## 8k. A first reading: YP10's mα⁵ recoil terms against PPY17's δ_M H⁽⁵⁾ (run 18; by hand on paper, to be checked in SymPy)

This is a reading to guide step 1 of 8i, not a derivation (CLAUDE.md: derivations are code). For a triplet (δ³(r) terms zero):
- YP10 eq. label `Q` with `rcube`: Q̃_a = ⟨P(1/r_a³)⟩/(4π) + ln Z ⟨δ³(r_a)⟩. So YP10's −(14Z²/3)ΣQ̃_a = −(7Z²/(6π))Σ⟨P(1/r_a³)⟩ −
  (14Z²/3) ln Z Σ⟨δ³(r_a)⟩, and the ln Z part cancels the +(14/3)Z² ln Z that −(2/3)ln(Zα) − (8/3)ln(k₀/Z²) carries against
  PPY17's (1/3)ln(α⁻²) − (8/3)ln k₀. What is left of YP10's 𝓔₂ is PPY17's ⟨δ_M H⁽⁵⁾⟩ without its δ_M ln k₀ term.
- The T part of δ_M H = P²/2 rescales every energy by 1/(1 + x), so it shifts ln k₀ by −x: its share of PPY17's
  −(4Z/3)δ_M ln k₀ Σ⟨δ³(r_a)⟩ is +(4Z/3)Σ⟨δ³(r_a)⟩, YP10's second term of 𝓔₁. Its share of the cross term (ln k₀ fixed; δ³ and
  P(1/r³) scale as s⁻³) is −3𝓔⁽⁵⁾_∞, YP10's first term of 𝓔₁.
- The p₁·p₂ part gives YP10's 𝓔₃ (the cross term with ln k₀ fixed, plus −(4Z/3)Σ⟨δ³⟩ ln(k₀)_M/(m/M) from `be4`).
- The −8 ln k₀ (Z²/3) of δ_M H⁽⁵⁾ is twice Z times −(4Z/3) ln k₀: by my reading the cross term of the nuclear and electron
  dipole currents, (1 + Zm/M)² to first order. Not part of δ_M ln k₀.
If the SymPy check confirms this, E^(5,1) = −3𝓔⁽⁵⁾_∞ + (4Z/3)Σ⟨δ³⟩ + 𝓔₂ + 𝓔₃ for 2³S, and He⁺(1s) follows from the same formulas.
Checked in SymPy later in run 18 (`derive_m5_recoil.py`, test `tests/test_r3c_derive_m5_recoil.py`): the bookkeeping holds. YP10's
`E5log` + `E5nlog` equal PPY17's H⁽⁵⁾ for a triplet, and PPY17's 2⟨H⁽⁵⁾(E − H)'⁻¹δ_M H⟩ + ⟨δ_M H⁽⁵⁾⟩ equals YP10's 𝓔₁ + 𝓔₂ + 𝓔₃,
given the two inputs above (the dilation by T, and δ_M ln k₀ = −1 + ln(k₀)_M per unit m/M), which the check takes as given.
Three wrong variants differ (Q̃ without ln Z; δ_M ln k₀ without the −1; the T cross term with the opposite sign). Still to do
before any point: derive input (i) in code (the dilation shift of ln k₀ from its definition, eq. label `bethe`).

## 8l. Run 19: input (i) of 8k derived in code; rule MR5-1 for three parts of the mα⁵ recoil row (fixed and pushed before any of its points)

Input (i) (`derive_dilation.py`, test `tests/test_r3c_m5rec.py::test_dilation_derivation`; SymPy, controls must fail):
(a) H(x) = (1 + x)T + V maps f(r/s) to (1/s)(Hf)(r/s) with s = 1 + x (two electrons, Cartesian, on two concrete functions; without
the factor 1 + x it fails), so E(x) = E/s and ψ_x is ψ dilated. (b) For a normalized dilated density, ⟨δ³⟩ scales as s⁻³, and
YP10's regularized ⟨1/r³⟩ (`rcube`) as s⁻³[⟨1/r³⟩ + 4π ln s ⟨δ³(r)⟩] (pure s⁻³ fails when ⟨δ³(r)⟩ ≠ 0); in H⁽⁵⁾ of a triplet only
the electron–electron 1/r³ appears, whose δ³(r) is zero, so the T cross term is −3𝓔⁽⁵⁾_∞ with ln k₀ fixed. Also from `rcube`:
⟨1/r³⟩ = −4Z³ ln(2Z) for hydrogen-like 1s. (c) YP10's ln k₀ (eq. label `bethe`: ⟨Σp (H₀ − E₀) ln[2(H₀ − E₀)] Σp⟩ over
2πZ⟨Σδ³(r_c)⟩) shifts by −ln s: momentum matrix elements of dilated states scale as 1/s (hydrogen 1s–2p in SymPy), excitation
energies as 1/s, and the denominator, equal to ⟨Σp(H − E)Σp⟩ for an eigenstate (checked on 1s), as s⁻³. So δ_M ln k₀ gets −1 per
unit m/M from T. With this, the only input of `derive_m5_recoil.py` still taken as given is (ii), that PPY17's δ_M ln k₀ is the
change of ln k₀ under all of δ_M H; YP10 writes the same split out (`E511` and `be4`), so the row below follows YP10.

The row (YP10 = arXiv:1001.0406v2; for a triplet, ln Z terms cancel, L = ln α⁻²), fixed now, before any part is computed:
- E₁ = −3𝓔⁽⁵⁾_∞ + (4Z/3)D, 𝓔⁽⁵⁾_∞ = (4Z/3)(19/30 + L − ln k₀)D − (7/(6π))R3, D = Σ_a⟨δ³(r_a)⟩ = Q1/(2π), R3 = ⟨r⁻³⟩ (electrons).
- E₂ = Z²[L/3 + 62/9 − (8/3)ln k₀]D − (7Z²/(6π))A, A = Σ_a⟨1/r_a³⟩ by `rcube` (YP10's −(2/3)ln Z, +(16/3)ln Z and −(14/3)ln Z
  from Q̃_a cancel).
- E₃ = (4Z/3)(19/30 + L − ln k₀)dD − (7/(6π))dR3 − (4Z/3)D·lkM, dD = 2⟨Σ_aδ³(r_a)(E − H)'⁻¹p₁·p₂⟩, dR3 = 2⟨r⁻³(E − H)'⁻¹p₁·p₂⟩,
  lkM = YP10's ln(k₀)_M per unit m/M (`be4`), still to be computed (next item: ln k₀ of h(λ) = T + V + λp₁·p₂ by the photon-energy
  integral at ±λ, which needs p₁·p₂ in the ³P° basis, against `be4`'s first-order form if time allows).
- E^(5,1)(2³S) = E₁ + E₂ + E₃ = A₁ + B₁L; He⁺(1s) by the same formulas with D = Z³/π, A = −4Z³ln(2Z), R3 = dD = dR3 = lkM = 0 and
  ln k₀(1s) = 2.984 128 56 + 2 ln Z (JM05, as in `m5_row.py`); the row is He minus He⁺, in units of mα⁵ per unit m/M.
  The He⁺ part is to be checked against a hydrogen recoil formula from a source before the comparison.

Code (`m5rec.py`, tests `tests/test_r3c_m5rec.py`, no helium value): A by a subtracted integrand, ⟨1/r₁³⟩ =
∫(Ψ² − Ψ(0, r₂, r₂)² e^{−λr₁})/r₁³ / ⟨Ψ|Ψ⟩ − 4π ln λ ⟨δ³(r₁)⟩ (the bracket is O(r₁), so the integrand is bounded at r₁ = 0) on run 1's
quadrature, for λ = 4 and λ = 2; on the antisymmetrized 1s2s product (Z = 2) it gives ⟨1/r³⟩_1s + ⟨1/r³⟩_2s from SymPy's `rcube` to
1e-11 on the test grid and 1.4e-14 on 'std'. dD and dR3 as bilinears with φ_P = x'_P (`recoil4.responses`, the bordered arb solve),
with the overlap term subtracted as in recoil4; the bilinears obey the polarization identity.

**Rule MR5-1** (the three parts A, dD, dR3 of 2³S; infinite-mass atomic units). Points, none computed before this rule was pushed
(the ψ caches S(8) to S(14) were rebuilt at 10:32 UTC, energies only, seen in run 1): `m5rec.py point Ω` for Ω = 8, 10, 12, 14
('std'), `m5rec.py point 12 fine`, and `m5rec.py probe 14 SEED` for seeds 1 and 2 (relative 1e-15 noise on every coefficient of x
and x'_P, as rule MR4-3). Base Ω = 14, because run 18 found Ω = 16 limited by double precision in the quadrature (8g).
- Value X(14) for each part X; u_X = 2|X(14) − X(12)| + |X_fine(12) − X_std(12)| + max |probe shift of X(14)|.
- G1: for each part, |X(10) − X(8)| > |X(12) − X(10)| > |X(14) − X(12)|.
- G2: at every Ω, xᵀ(P − ⟨P⟩S)x'_P/xᵀSx equals run 17's e2(Ω) within 1e-12, and |⟨ψ|φ_P⟩/⟨ψ|ψ⟩| ≤ 1e-10 on the quadrature.
- G3: at every Ω, A with λ = 4 and λ = 2 agree within 1e-9.
- G4: at every Ω, D and R3 of this pass equal run 1's Q1/(2π) and ⟨r⁻³⟩ (`out/eq_single_Ω_std.json`) within 1e-10.
- G5: each probe moves each part by at most a tenth of its u without the probe term.
If a point is missing or a guard fails, no value; the rule is not changed after its points are in. What it cannot see: the basis
beyond Ω = 14 (no check point), a second exponent pair, any error common to both λ. Nothing is compared with anything.

## 8m. Rule MR5-2 for the three parts (run 19; written knowing MR5-1's points below, pushed before its new points)

What I knew when I wrote it: MR5-1's 'std' points Ω = 8 to 14 and both Ω = 14 probes (all started at 10:36:30 UTC, after MR5-1
was pushed in 0d5a159); not the Ω = 12 'fine' point, still running. MR5-1 will give no value: **G1 fails for dR3**, whose steps are
+7.79e-8, −1.77e-9, −4.85e-9 (Ω 8→10, 10→12, 12→14; the last is larger than the one before). A and dD pass G1: steps of A
+2.14e-5, +5.30e-6, +1.39e-6 (ratios 0.25, 0.26); of dD +2.43e-6, +1.54e-7, +1.48e-8 (ratios 0.06, 0.10). The λ = 4 and λ = 2
values of A differ by 7e-15, 1.3e-12, −1.2e-11, 6.8e-10 (Ω 8 to 14; rounding grows with Ω, G3's 1e-9 still holds). Overlaps
|⟨ψ|φ_P⟩| ≤ 1.5e-11. The Ω = 14 probes move A by −1.6e-9 and −1.4e-8, dD by −1.1e-9 and −5.3e-10, dR3 by −1.6e-11 and −1.9e-11.
Also seen (a code check, not part of any rule): `lkm.py dcheck 8` gives dD at Ω = 8 by a second, independent path, the central
difference of `lk_he.exact_psi_terms`' exact rational D along x ± 10⁻⁴x′_P; it equals MR5-1's dD(8) to 1.3e-12.

MR5-2 is MR5-1 with these changes (`m5rec.apply2`, tests on made-up points in `tests/test_r3c_m5rec.py`):
- G1 for A and dD only. For dR3, u = 2(|s₁₂| + |s₁₄|) + |fine − std|(12) + max probe shift at Ω = 14 (s the steps above;
  about 1.3e-8 before the fine term), wider than MR5-1's because its steps do not shrink.
- New points, not seen by any rule: `m5rec.py point 16` and `m5rec.py probe 16 1`. G6: |dR3(16) − dR3(14)| ≤ u_dR3/2. G7: the
  probe moves dR3(16) by at most u_dR3/10. (Ω = 16 is a check point only: run 18 found it limited by double precision, 8g. Its A and
  dD are recorded as diagnostics, not guards.)
- G2 to G5 as MR5-1 (G5 with dR3's new u). Values A(14), dD(14), dR3(14). If a point is missing or a guard fails, no value.
In E^(5,1), dR3 enters as −(7/(6π))dR3, so its u is far below the other inputs' whatever the outcome.

## 8n. Outcome of rule MR5-1 (run 19)

`out/m5r_rule1.json` (`m5rec.py apply`); points `out/m5r_point_{8,10,12,14}_std.json` and the probes `out/m5r_probe_14_{1,2}.json`
(started at 10:36:30 UTC, after MR5-1 was pushed in 0d5a159), and `out/m5r_point_12_fine.json` (finished at about 10:51, read
after MR5-2 was pushed). **No value: G1 fails for dR3** (8m). The other guards pass: the response's second-order energy equals
run 17's e2 to 2.3e-18 at every Ω; overlaps |⟨ψ|φ_P⟩| ≤ 1.5e-11; A at λ = 4 and 2 agrees to 6.8e-10; D and R3 equal run 1's to
1e-16; every probe shift is below a tenth of its u. The 'fine' quadrature at Ω = 12 moves A by −2.8e-11, dD by −3.6e-12 and dR3
by −5e-14. By Ω (8, 10, 12, 14), for the record, not values of the rule:
- A = Σ_a⟨1/r_a³⟩: −46.045 099 039, −46.045 077 659, −46.045 072 357, −46.045 070 966.
- dD: 0.004 343 449 712, 0.004 345 879 187, 0.004 346 032 990, 0.004 346 047 795.
- dR3: −0.004 770 358 614, −0.004 770 280 746, −0.004 770 282 516, −0.004 770 287 366.
- D (14) = 2.640 710 178 8 and R3 (14) = 0.038 861 486 0, as in run 1.
Not compared with anything. The first launch of MR5-2's Ω = 16 jobs (10:49:48) stopped at once: the S(16) ψ cache had not been
rebuilt in this run. It was rebuilt at 10:51 (energy only, seen in run 1) and the two jobs restarted at 10:51:28 UTC.

## 8o. Outcome of rule MR5-2 (run 19)

`out/m5r_rule2.json` (`m5rec.py apply`); new points `out/m5r_point_16_std.json` and `out/m5r_probe_16_1.json` (restarted at
10:51:28 UTC, after MR5-2 was pushed at 10:49:47). **All seven guards pass** (estimates; 2³S, infinite-mass atomic units):
- **A = Σ_a⟨1/r_a³⟩ (YP10's `rcube`) = −46.045 070 966, u = 2.8e-6** (2|s₁₄| = 2.78e-6, probes 1.5e-8, fine 3e-11).
- **dD = 2⟨Σ_aδ³(r_a)(E − H)'⁻¹p₁·p₂⟩ = 0.004 346 047 795, u = 3.1e-8** (2|s₁₄| = 2.96e-8, probes 1.1e-9).
- **dR3 = 2⟨r⁻³(E − H)'⁻¹p₁·p₂⟩ = −0.004 770 287 366, u = 1.3e-8** (2(|s₁₂| + |s₁₄|) = 1.32e-8, probes 1.9e-11).
- The check point: dR3(16) − dR3(14) = −2.84e-9 (G6 allowed 6.6e-9). The Ω = 16 probe moves dR3(16) by −1.04e-9 (G7 allowed
  1.33e-9; close to its limit, so Ω = 16 is near the double-precision floor for dR3 too).
- Diagnostics at Ω = 16 (no guard): A(16) − A(14) = +4.1e-7 (the step before was +1.39e-6), but the probe moves A(16) by 2.6e-7,
  so A at Ω = 16 is limited by rounding, as E41 was (8g); dD(16) − dD(14) = −2.1e-9 (probe 3e-11).
- With them, the parts of E^(5,1)(2³S) other than ln(k₀)_M are in hand (D, R3, ln k₀ from runs 1 and 17). Not compared with
  anything.

## 8p. Run 19: the He⁺(1s) part of the mα⁵ recoil row against a second source (`derive_m5_ion.py`, test in `tests/test_r3c_m5r_row.py`)

EGS = Eides, Grotch, Shelyuto, arXiv:hep-ph/0002158**v1** (`REVIEW.TEX`, fetched 2026-12-17). Two displays: the one-loop part of
the S-state α(Zα)⁴ total (the δE_{l=0} display of the subsection "Total Correction of Order α(Zα)⁴", after eq. label `pol3lamb`):
[(4/3)ln(m(Zα)⁻²/m_r) − (4/3)ln k₀(n, 0) + 38/45]·α(Zα)⁴m/(πn³)·(m_r/m)³; and the (Zα)⁵(m/M)m recoil term, eq. label
`totrecza5lamb` (its Table VIII gives the same parts). With x = m/M, m_r/m = 1/(1 + x) and EGS's ln k₀ in Z²Ry units (YP10's
plus −2 ln Z), the coefficient of x at n = 1 equals `m5r_row.ion` (YP10's E₁ + E₂ with D = Z³/π, A = −4Z³ln(2Z)) to 1e-18 at
three sets of (Z, α, ln k₀); without the ln(m/m_r) in the leading log, or without (m_r/m)³ on the leading term, it does not.
So the He⁺ part of the row is checked; in particular YP10's 62/9 and the ln 2 from Q̃ match EGS's 7 − 1/9 and (14/3)ln 2.

## 8q. Plan for ln(k₀)_M, the last input of the mα⁵ recoil row (run 19; nothing computed)

YP10's ln(k₀)_M (`be4`) is the first-order change of ln k₀ (`bethe`) when H₀ → H₀ + λp₁·p₂ (wave function, energy and the
intermediate-state Hamiltonian all change; the dipole operator Σp and the definition's 2πZ⟨Σδ³⟩ stay as defined). Route,
different from YP10's analytic first-order form: a central difference of my photon-energy integral (`lk_he.py`), with
- x± = x ± λx′_P (x′_P from `recoil4.responses`, rounded to rationals), E± = E ± λ⟨p₁·p₂⟩: first order is all the
  derivative needs, and the error of the central difference is O(λ²);
- H_P± = H_P ± λP_P in the ³P° basis, P_P from `po_mpol.build_P` (this run: identities (4), (5) in SymPy; exact symmetry; the
  2p·1s product value exact);
- b±, ⟨ψ|ψ⟩±, D± and ⟨p²⟩± from `po.b_vector` and `lk_he.exact_psi_terms` on x±; the k integral and tail models as rule LK-2.
- `lkm.py store OMEGA_PSI OMEGA LABEL` (`lam_store`, written in run 19; plumbing tested on a tiny case in `tests/test_r3c_lkm.py`)
  writes the ±λ stores from lk_he's base store, so `lk_he.py solve OMEGA_PSI OMEGA LABEL_lam1e-4` runs unchanged.
lkM = [ln k₀(+λ) − ln k₀(−λ)]/(2λ) per unit m/M, λ = 1e-4 and 2e-4 (their agreement is a check).
Built-in cross-checks before any rule: dD/dλ from D± equals 2πZ times rule MR5-1's dD at the same ψ (two independent codes;
done at ψ = S(8) with `lkm.py dcheck`: 1.3e-12, 8m), and d⟨p²⟩/dλ from ⟨p²⟩± must equal 2⟨(∇₁ + ∇₂)ψ|(∇₁ + ∇₂)φ_P⟩ by quadrature. Then a rule LK-M1 (written first): ψ = S(8) and
S(10) as in LK-2, T1d at ω = 6, 7, 8, u from the ω steps and the λ pair. Cost: each ln k₀ solve at ω = 8 took 10 to 23 min;
P_P at N = 890 costs about as much as H_P. Then `m5r_row.py` gives the row (its He⁺(1s) part is checked, 8p).

## 8r. Run 19: trial LKM-T1 for ln(k₀)_M, what it is read for (fixed and pushed before its points; a diagnostic, no value)

Points (none computed before this push): ψ = S(8); base stores `lk_he.py build 8 ω T1d` for ω = 3 and 4 (integrals only); the ±λ
stores `lkm.py store 8 3 T1d 1e-4 -1e-4 2e-4 -2e-4` and `lkm.py store 8 4 T1d 1e-4 -1e-4`; then `lk_he.py solve 8 ω T1d_lamΛ 320
48 10000` on each (K₀ = 10⁴, 48 nodes, 320 bits, as rule LK-2). lkM(ω; λ) = [ln k₀(+λ) − ln k₀(−λ)]/(2λ), per unit λ (so per unit
m/M in `m5r_row.py`), in tail model M4 (M3 as a diagnostic). Read for:
(a) the size and sign of lkM; (b) at ω = 3, λ = 1e-4 against 2e-4: a difference above 1e-5 would mean the central difference is
not yet clean (rounding in the k integral divided by 2λ, or curvature); (c) the ω step 3 → 4 of lkM, compared in size with the
ω step of ln k₀ itself at the same ω (run 16's T1d points); (d) |M3 − M4| of lkM. Not a value: rule LK-M1, written knowing these
points, comes next run, at ω = 6 to 8 as LK-2.

## 8s. Run 19: the points of trial LKM-T1 (read after 8r was pushed; a diagnostic, no value)

`out/lk_T1d_lam{±1e-4,±2e-4}_psi8_om3_p320_n48_K10000.json` and `..._lam±1e-4_psi8_om4_...` (stores built from 11:08:30 UTC,
after 8r was pushed). lkM per unit λ (M4; M3 in brackets):
- ω = 3: 0.005 540 992 (0.005 529 451) with λ = 1e-4; 0.005 540 992 (0.005 529 450) with λ = 2e-4. (b): the two λ agree to
  6.5e-10, and (ln k₀(+λ) + ln k₀(−λ))/2 lies 1.0e-9 (λ = 1e-4) and 4.1e-9 (λ = 2e-4) above run 16's base point, as a λ²
  term should. The central difference is clean.
- ω = 4: 0.004 845 209 (0.004 840 172). (c): the ω step 3 → 4 is −6.96e-4, 13 per cent of lkM, while ln k₀ itself moves by
  +1.26e-3 over the same step; so lkM is far from converged at these bases. (d): |M3 − M4| is 1.15e-5 (ω = 3) and 5.0e-6 (ω = 4).
- (a): lkM is positive, about 0.005 here. In E^(5,1) it enters as −(4Z/3)D·lkM ≈ −7.0·lkM.
Not compared with anything.

## 8t. Run 19: trial LKM-T2, what it is read for (fixed and pushed before its points; a diagnostic, no value)

The same as LKM-T1 at ω = 5 and 6 (λ = ±1e-4 only): `lk_he.py build 8 ω T1d`, `lkm.py store 8 ω T1d 1e-4 -1e-4`, `lk_he.py solve
8 ω T1d_lam±1e-4 320 48 10000`. Read for: the ω steps 4 → 5 and 5 → 6 of lkM and their ratio, against ln k₀'s own steps there
(run 16: +1.02e-4 and +2.28e-5), to choose rule LK-M1's bases and its u (next run). Not a value.

## 8u. Run 19: the points of trial LKM-T2 (read after 8t was pushed; a diagnostic, no value)

`out/lk_T1d_lam±1e-4_psi8_om{5,6}_p320_n48_K10000.json` (stores from 11:13:07 UTC, after 8t was pushed; solves 386 s and 617 s).
lkM per unit λ (M4; M3 in brackets): ω = 5: 0.004 812 834 (0.004 809 527); ω = 6: 0.004 786 895 (0.004 786 324).
- The ω steps of lkM (M4): −6.96e-4 (3 → 4), −3.24e-5 (4 → 5), −2.59e-5 (5 → 6); the last ratio is 0.80, while ln k₀'s own steps
  there fall with ratio 0.22 (+1.02e-4, +2.28e-5). So lkM converges slowly in ω on T1d; rule LK-M1 must reach ω = 7 and 8 and
  allow for a slow tail (for example the larger of the geometric and power-law tails of EC-1's `tail`, as LK-2), and should look
  at the denser ladder T1h, since the steep functions carry the response of the high-k region.
- |M3 − M4| falls: 1.15e-5, 5.0e-6, 3.3e-6, 5.7e-7 (ω = 3 to 6).
- For orientation only, not a value: lkM is near 0.0047 per unit m/M; in E^(5,1) that is about −0.033.
Not compared with anything.

## 8v. Run 20: trial LKM-T3, the steep pairs in the other order; what it is read for (fixed and pushed before its points; a diagnostic, no value)

What I knew: every point of 8s and 8u, nothing else about lkM. A reading of why lkM settles slowly on T1d: every steep function
of T1d carries the vector on the steep electron (pairs (κ, 4/5), (κ, 5/2); po.py's x⃗₁φ − x⃗₂φ̃), so near the nucleus T1d holds
the steep electron in a p-like state and the outer one in an s-like state. p₁·p₂ (in H_P + λP_P, and in ψ′) moves the steep
electron to s or d and the outer one to p. The s-steep, p-outer channel is in T1d only through r₁₂ (c = 1), which more powers
of r₂ (larger ω) mend only slowly; ln k₀ itself needs no such channel. `T1dx` (`lk_he.basis_lk`, this run) is T1d plus the pairs
in the other order, (4/5, κ) and (5/2, κ) with b ≤ 1, c ≤ 1 and degree ≤ ω − 1, κ over the dense ladder: N = 360, 550, 752, 968 at
ω = 3 to 6 (T1d: 200, 310, 432, 568).

Points (none computed before this push): ψ = S(8), λ = ±1e-4, K₀ = 10⁴, 48 nodes, 320 bits, as 8r: X3 = lkM on T1dx at ω = 3 and
X4 at ω = 4 (`lk_he.py build 8 ω T1dx`, `lkm.py store 8 ω T1dx 1e-4 -1e-4`, `lk_he.py solve 8 ω T1dx_lam±1e-4 320 48 10000`).
Read for:
(a) x3 = X3 − F3 and x4 = X4 − F4 (M4; F from 8s) against T1d's ω steps (s4 = −6.96e-4, s5 = −3.24e-5, s6 = −2.59e-5). If |x4|
    is well above |s6|, the channel is what T1d lacks, and rule LK-M1 is built on T1dx; if |x4| ≤ |s6|, it is built on T1d at
    ω = 7 and 8, with the channel as one direction of its u.
(b) whether x falls from ω = 3 to 4.
(c) |M3 − M4| of lkM on T1dx.
(d) ln k₀ itself on T1dx (the mean of ±λ) against T1d's at the same ω: if the reading is right, the new pairs move ln k₀ much
    less than they move lkM.
Not a value. Stores built before this push, integrals only, no solve on any of them (11:31 to 11:36 UTC): T1d ψ = S(8) at ω = 7
and 8, T1h at ω = 4 and 5, T1d ψ = S(10) at ω = 5, T1dx at ω = 3, 4, 5, and the ±λ stores of some of them. Which of them a rule
uses is open until it is written.

## 8w. Run 20: the points of trial LKM-T3 (read after 8v was pushed; a diagnostic, no value), and a derivative path for lkM

Trial LKM-T3 (`out/lk_T1dx_lam±1e-4_psi8_om{3,4}_p320_n48_K10000.json`; solves from 11:36:42 UTC, after 8v was pushed at 11:35:35).
lkM per unit λ (M4; M3, M2 in brackets):
- ω = 3 (N = 360): X3 = 0.005 545 077 (0.005 523 069, 0.005 492 510); x3 = X3 − F3 = +4.1e-6 (M3 −6.4e-6, M2 −1.5e-5).
- ω = 4 (N = 550): X4 = 0.004 754 552 (0.004 760 030, 0.004 765 368); **x4 = X4 − F4 = −9.07e-5** (M3 −8.0e-5, M2 −6.9e-5).
- (a) |x4| is 3.5 times |s6| (2.59e-5): by 8v, rule LK-M1 is built on T1dx. X4 already lies 3.2e-5 below T1d's ω = 6 point, in
  the direction T1d's slow steps were going. (b) x does not fall from ω = 3 to 4 (at ω = 3 nothing is converged; 6p). (c) M3 − M4 of
  lkM on T1dx: −2.2e-5 (ω = 3), +5.5e-6 (ω = 4). (d) ln k₀ itself (mean of ±λ, M4) moves by −3.5e-4 at ω = 3 but +2.7e-5 at ω = 4,
  where lkM moves by −9.1e-5: at ω = 4 the reading of 8v holds (the pairs matter more for lkM than for ln k₀).
Not compared with anything.

The derivative path (`lkm.py dprep`, `dpart`, `dcombine`, written this run before LK-M1): along h(λ), with y = M⁻¹b and
M = H − (E − k)S, J′ = [2b′ᵀy − yᵀM′y]/n − Jn′/n with M′ = P_P − ⟨P⟩S, p2N′ = 2b′ᵀS⁻¹b/n − p2N·n′/n, f′ = p2N′ − kJ′; then
lkM = [ln k₀(+λ) − ln k₀(−λ)]/(2λ) with f(±λ) = f ± λf′ and the exact D(±λ) put through lk_he's `_loops` unchanged. One solve per k
instead of two. b′ = b_vector(x′_P) exactly (b is linear in x); n′ is exact (the norm is quadratic in x; here n′ = 0, since x′_P is
S-orthogonal to x). Checks: (1) `tests/test_r3c_lkm_d.py`, on the 1s2s product with a small P basis (no helium number): f′ equals the
central difference of lk_he's f on lam_store_dict's ±λ stores to 1e-9 at four k, f equals lk_he's f, and dropping the yᵀM′y term
changes f′ (a control). (2) A3 = T1d at ω = 3 by this path (`out/lkmd_T1d_psi8_om3_p320_n48_K10000.json`, 11:39 UTC): lkM (M4) =
0.005 540 992 65 against the seen central differences 0.005 540 992 45 (λ = 1e-4) and 0.005 540 991 80 (λ = 2e-4), whose λ²
(Richardson) extrapolation is 0.005 540 992 67; M3 and M2 agree with theirs to 6e-11 and 5e-11; its ln k₀ at λ = 0 equals run 16's
R3 in every printed digit (M1 to M4). dD/dλ = 0.054 581 398 805 (= 2πZ times 0.004 343 449 710, run 19's dcheck).

## 8x. Rule LK-M1 for the value of ln(k₀)_M of 2³S (run 20; written knowing every point of 8s, 8u and 8w, pushed before its new points)

lkM is YP10's ln(k₀)_M (8q), per unit m/M. Every new point uses the derivative path of 8w (ψ = S(8), λ = 1e-4 in the pipeline,
K₀ = 10⁴, 48 nodes, 320 bits, model M4 unless said). Stores built before this push, integrals and exact first-order data only (no k
solve on any): T1dx at ω = 5, 6, T1dxw at ω = 4, T1h at ω = 4, 5, T1d at ω = 4, 5, ψ = S(10) T1d at ω = 5.
New points: **X5, X6** = T1dx at ω = 5, 6 (N = 752, 968); **W4** = T1dxw at ω = 4 (N = 790: T1dx with the steep powers to a ≤ 2,
c ≤ 2 and the swapped pairs' to b ≤ 2, c ≤ 2; it contains T1dx); **H4, H5** = T1h at ω = 4, 5 (the original steep part on the
denser ladder); **P10** = ψ = S(10), T1d at ω = 5; **K5** = T1d at ω = 5 with K₀ = 3000 (its own nodes and tail window); **A4** = T1d
at ω = 4 by the derivative path. Seen: F3 to F6 (T1d) and X3, X4 (T1dx) by central differences, F3 at λ = 2e-4, A3. `lkm_rule1.py`
applies the rule as written (tests on made-up points, `tests/test_r3c_lkm_rule1.py`) and writes `out/lkm_rule1.json`.

Directions:
- ω on T1dx, base ω = 6: s4 = X4 − X3 (seen, −7.905e-4), s5 = X5 − X4, s6 = X6 − X5; T_ω = EC-1's `tail` at n = 6 (the larger in
  size of the geometric and power-law tails from s5, s6); U_ω = 2|s6| + |T_ω|.
- Pruning of the steep powers: w4 = W4 − X4; U_pr = 2|w4| (the ω = 4 step taken undiminished to ω = 6, doubled).
- Ladder density (original part): d4 = H4 − F4, d5 = H5 − F5; U_lad = 2|d5|.
- ψ: U_ψ = max(2|P10 − F5| in M3 and M4, 1e-8).
- K₀ and tail model: u_K = max(|X6(M3) − X6(M4)|, |K5 − F5|).
- λ and path: U_λ = |F3(λ = 2e-4) − F3(λ = 1e-4)| (seen, 6.5e-10).
- Rounding: noise = the largest `noise_bound` of the new points (K₀² · 1000 · the largest radius of f′ / D).

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 ω series: s5 < 0 and s6 < 0 (the sign of s4); |s5| < |s4|; `tail` accepts n = 6 (0 < s6/s5 < 5/6).
- G2 tail model: |X6(M3) − X6(M4)| ≤ |X4(M3) − X4(M4)| (seen: 5.48e-6).
- G3 density: |d5| < |d4|.
- G4 pruning: |w4| ≤ |x4|/2 (the looser powers move lkM at most half as much as the swapped pairs did at the same ω, 9.07e-5).
- G5 reproduction: |A4 − F4| ≤ 1e-8 in M2, M3 and M4 (the derivative path against the central difference at a seen point).
- G6 rounding: noise ≤ 1e-12.
- G7 basis: ⟨p²⟩_N < ⟨p²⟩ at every new point, and the T1dx gap falls from ω = 4 to 5 to 6.

Value and u (an estimate): V = X6 + T_ω; u = U_ω + U_pr + U_lad + U_ψ + u_K + U_λ + noise. What the rule cannot see: ω > 6 beyond
the tail model; the density of the swapped pairs, and the pruning at ω > 4; ψ, K₀ and density measured on T1d at ω = 5 (or on T1dx
at ω = 4), not on T1dx at ω = 6; channels outside T1dxw; the second exponent pair of the ψ-like functions. If X6 is not in by the
end of run 20, the outcome waits for run 21, with no value before it. Then `m5r_row.py` forms the mα⁵ recoil row with V and u. No
comparison is made in this task until all my numbers are pushed.

## 8y. Outcome of rule LK-M1 (run 20)

`out/lkm_rule1.json` (`lkm_rule1.py`). New points by the derivative path (`out/lkmd_*.json`; the queue started at 11:48:15 UTC,
after 8x was pushed at 11:47:22; X6 over four processes, 596 to 808 s each). **Rule LK-M1 gives no value: G1 and G3 fail.** I did
not change the rule.
- G1: the T1dx ω steps are s4 = −7.905e-4, s5 = +3.336e-5, s6 = −4.856e-6. s5 has the wrong sign, and EC-1's `tail` rejects the
  series (ratios −0.042, −0.146).
- G3: the density step grows: d4 = H4 − F4 = +2.31e-6, d5 = H5 − F5 = −2.208e-5.
- The other guards pass. G2: M3 − M4 at X6 is 1.1e-7 (5.5e-6 at X4). G4: w4 = W4 − X4 = +2.71e-5, under half of |x4| = 9.07e-5.
  G5: A4 − F4 = 2.0e-10, 2.0e-10, 2.5e-10 in M2, M3, M4, so the derivative path reproduces the central difference at ω = 4 as
  at ω = 3. G6: largest rounding bound 1.7e-51. G7: T1dx's ⟨p²⟩ gaps are 1.09e-5, 7.2e-7, 4.5e-8 at ω = 4, 5, 6.
- Points (M4; M3 in brackets): X5 = 0.004 787 916 (0.004 787 353), X6 = 0.004 783 060 (0.004 782 951), W4 = 0.004 781 656
  (0.004 783 540), H4 = 0.004 847 523, H5 = 0.004 790 752, P10 = 0.004 814 480 (ψ step at ω = 5: +1.65e-6; M3 +1.84e-6),
  K5 = 0.004 801 443 (K₀ = 3000 minus K₀ = 10⁴ on T1d at ω = 5: −1.14e-5).
- The derivative path's ln k₀ at λ = 0 equals run 16's stored points to every printed digit at T1d ω = 4 (4.363 910 440 636) and T1h
  ω = 4 and 5 (4.364 048 025 016, 4.364 035 545); on T1dx at ω = 6 it is 4.364 035 987 (M4).
- The swapped pairs' effect, X − F, falls fast: −9.07e-5, −2.49e-5, −3.83e-6 at ω = 4, 5, 6 (ratios 0.27, 0.15). The T1dx point
  at ω = 4 is the odd one: it lies 2.9e-5 below X6, while W4 (looser powers at ω = 4) lies 1.4e-6 from X6.
- Had the guards passed: V = X6 = 0.004 783 060 (T_ω = 0), u = 1.23e-4 (U_pr 5.4e-5, U_lad 4.4e-5, u_K 1.1e-5, U_ω 9.7e-6,
  U_ψ 3.7e-6). Not a value.
- Reading: every basis direction at ω ≥ 5, and W4, lands between 0.004 781 and 0.004 791 (X5, X6, W4, F6, H5). But the T1dx series
  is not yet monotonic, the density step at ω = 5 is as large as the swapped pairs' step there, and the K₀ step (1.1e-5 at ω = 5)
  is the largest spread measured near the base. For orientation only, not a value: lkM ≈ 0.004 78 per unit m/M. Not compared
  with anything. So there is no mα⁵ recoil row yet (`m5r_row.py` finds no value in `lkm_rule1.json`).

## 8z. What a rule LK-M2 needs (run 20; a plan, nothing computed)

Written knowing every point above. Base on T1dx at ω = 6 (X6, seen). The derivative path makes a point cost one solve per k;
the stores are rebuilt in about a minute each (the cache is not kept between runs). New, unseen points, about 150 CPU minutes,
40 minutes on four processes:
- The density near the base: H6 = T1h at ω = 6 (N = 928, about 50 CPU minutes over four processes), so d6 = H6 − F6 shows whether
  the density step falls after ω = 5. On ln k₀ the steps fell 0.17 and 0.12 per ω; here d5/d4 is −9.5.
- K₀ at the base: X6 at K₀ = 3000 (N = 968, about 45 CPU minutes), since the K₀ step at ω = 5 (1.1e-5) is the largest measured.
- The swapped pairs on the denser ladder at ω = 4 (T1h plus the swapped pairs over `STEEP_HALF`, N = 982, about 45 CPU minutes;
  needs a new label, the 'x' part now uses `STEEP_DENSE` only).
Then u from the last T1dx step (2|s6|), the density (from d6, falling or not), the pruning (2|w4|, seen), K₀, ψ (seen) and λ
(seen), with guards that compare each new step with the seen ones. X7 (N = 1200, about 90 CPU minutes) would test the ω direction
but does not fit with the others in one run. No comparison is made in this task until all my numbers are pushed.

## 8aa. Run 20: trial LKM-T4, the K₀ step of lkM on T1d; what it is read for (fixed and pushed before its points; a diagnostic, no value)

Points (none computed before this push): T1d, ψ = S(8), by the derivative path at K₀ = 3000 (its own nodes and tail window):
F4′ at ω = 4 and F6′ at ω = 6 (`lk_he.py build 8 6 T1d`, `lkm.py dprep`, `dpart ... 3000`, `dcombine ... 3000`). Read for: the K₀
steps F4′ − F4 and F6′ − F6 (M4; F4 and F6 from 8s and 8u) against K5 − F5 = −1.14e-5 at ω = 5 (8y), and against ln k₀'s own K₀
steps (6.53e-5, 1.67e-5, 6.95e-6 at ω = 4, 5, 6; 6l). If the step falls with ω as ln k₀'s did, rule LK-M2 can take u_K from X6 at
K₀ = 3000 alone (8z); if not, u_K needs a larger K₀ as well. Not a value. Rule LK-M2's unseen points (8z) are not touched.

## 8ab. Run 20: the points of trial LKM-T4 (read after 8aa was pushed; a diagnostic, no value)

`out/lkmd_T1d_psi8_om{4,6}_p320_n48_K3000.json` (solves from 12:25 UTC, after 8aa was pushed at 12:24:56). lkM at K₀ = 3000 (M4):
F4′ = 0.004 827 817, F6′ = 0.004 784 917. The K₀ steps (K₀ = 3000 minus 10⁴; M4, M3 in brackets) at ω = 4, 5, 6: −1.74e-5
(−1.63e-5), −1.14e-5 (−1.02e-5), −1.98e-6 (−1.74e-6). They fall with ω (ratios 0.65, 0.17), as ln k₀'s did (6.53e-5, 1.67e-5,
6.95e-6). So rule LK-M2 can take u_K from X6 at K₀ = 3000 (8z). Not compared with anything.

## 8ac. Rule LK-M2 for the value of ln(k₀)_M of 2³S (run 21; written knowing every point of 8s, 8u, 8w, 8y and 8ab, pushed before its new points)

What I knew when writing it: every point of runs 19 and 20 (8s, 8u, 8w, 8y, 8ab), the failed rule LK-M1 (G1: the T1dx ω steps
change sign; G3: the density step grows from ω = 4 to 5) and the plan 8z. It departs from 8z in one way: 8z put this run's compute
into X6 at K₀ = 3000 and into the swapped pairs on the denser ladder at ω = 4; this rule puts it into X7 instead, because the ω
direction is what failed G1, while the K₀ step at ω = 6 is already measured on T1d (8ab: −1.98e-6, falling with ω), so it enters u
doubled. Stores built before this push, integrals and exact first-order data only (no k solve on any): ψ = S(8) re-solved
(`solve_states.py 8`; the cache is not kept between runs), T1dx at ω = 7 (N = 1200) and T1h at ω = 6 (N = 928), with `lkm.py dprep`.
`lkm_rule2.py` applies the rule as written (tests on made-up points, `tests/test_r3c_lkm_rule2.py`) and writes `out/lkm_rule2.json`.

New points (the derivative path of 8w; ψ = S(8), λ = 1e-4, K₀ = 10⁴, 48 nodes, 320 bits; each split over four processes): **X7** =
T1dx at ω = 7; **H6** = T1h at ω = 6. Model M4 unless said. Seen: the points of `lkm_rule1.py` and F4K, F6K (T1d at K₀ = 3000, 8ab).

Directions:
- ω on T1dx, base ω = 7: s6 = X6 − X5 (seen, −4.856e-6), s7 = X7 − X6, r7 = s7/s6. If 0 < r7 < 5/6, T_ω = s7 r7/(1 − r7) (the
  geometric tail; the power-law form of EC-1's `tail` needs the step before to have the same sign, which s5 has not); otherwise
  T_ω = 0. U_ω = 2 max(|s6|, |s7|) + |T_ω|: twice the larger of the last two steps, since the series changed sign at ω = 5.
- Density of the original steep part: d6 = H6 − F6 (F6 by central difference, 8u; the two paths agree to 2.5e-10 at ω = 4, 8y);
  U_lad = 2|d6|.
- Density of the swapped pairs (not measured): U_xlad = 2 max(|d6|, |X6 − F6|), as large as the original part's density step or as
  the whole swapped part's effect at ω = 6 (−3.83e-6, seen), whichever is larger. The two steep parts have 400 functions each at ω = 6.
- Pruning (seen): U_pr = 2|W4 − X4| = 5.42e-5.
- ψ (seen): U_ψ = max(2|P10 − F5| in M3 and M4, 1e-8) = 3.68e-6.
- K₀ and tail model: u_K = max(|X7(M3) − X7(M4)|, 2|F6K − F6|); the second is seen (3.96e-6).
- λ and path (seen): U_λ = |F3(λ = 2e-4) − F3(λ = 1e-4)| + max over M2 to M4 of |A4 − F4| (6.5e-10 + 2.5e-10).
- Rounding: noise = the larger `noise_bound` of X7 and H6.

Guards (if one fails, there is no value; I will not change this rule after its points are in):
- G1 ω: |s7| ≤ |s6|, and r7 < 5/6 if r7 > 0.
- G2 tail model: |X7(M3) − X7(M4)| ≤ |X4(M3) − X4(M4)| (5.48e-6, seen).
- G3 density: |d6| < |d5| (2.208e-5, seen).
- G4 basis: ⟨p²⟩_N < ⟨p²⟩ at X7 and H6; the T1dx gap falls from ω = 6 to 7, and the T1h gap from ω = 5 to 6.
- G5 rounding: noise ≤ 1e-12.
- G6 plumbing: dD/dλ at X7 and H6 equals X6's to a relative 1e-12 (it depends only on ψ and x′_P, so a store or prep built from
  another ψ would show here).

Value and u (an estimate): V = X7 + T_ω; u = U_ω + U_lad + U_xlad + U_pr + U_ψ + u_K + U_λ + noise. What the rule cannot see: ω > 7
beyond the doubled steps; the density at ω = 7, and of the swapped pairs at all (taken from d6 and X6 − F6); the pruning at ω > 4;
ψ and K₀ measured on T1d at ω = 5 and 6, not at the base; channels outside T1dxw. If X7 or H6 is not in by the end of run 21, the
outcome waits for run 22, with no value before it. Then `m5r_row.py` forms the mα⁵ recoil row with V and u (from this run it reads
`out/lkm_rule2.json`). No comparison is made in this task until all my numbers are pushed.

## 8ad. Outcome of rule LK-M2 (run 21)

`out/lkm_rule2.json` (`lkm_rule2.py`). New points by the derivative path: `out/lkmd_T1h_psi8_om6_p320_n48_K10000.json` (H6, solves
from 12:38:30 UTC) and `out/lkmd_T1dx_psi8_om7_p320_n48_K10000.json` (X7, solves from 12:39), both after 8ac was pushed at 12:37:17.
To fit four N = 1200 processes in memory (3 GB each), X7's 57 k values ran as parts 0 and 1 of 4, and the k values of parts 2 and 3 of
4 as parts 2, 3 of 8 and 6, 7, 14, 15 of 16; those files were merged into parts 2 and 3 of 4 before `dcombine` (the same k values,
each solved on its own by the same code; the merge asserts that the sets are disjoint and complete). **Rule LK-M2 gives a value: all
six guards pass.**
- G1: s7 = X7 − X6 = +1.91e-7 against s6 = −4.856e-6 (r7 = −0.039): the sign changes again, but the step is 25 times smaller. T_ω = 0.
- G3: d6 = H6 − F6 = −2.976e-6 against d5 = −2.208e-5: the density step fell 7.4-fold from ω = 5 to 6 (after growing from ω = 4).
- G2: M3 − M4 at X7 is −1.45e-7 (limit 5.48e-6). G4: ⟨p²⟩ gaps X5, X6, X7 = 7.2e-7, 4.5e-8, 8.9e-9; H5, H6 = 3.7e-7, 1.4e-8.
  G5: largest rounding bound 1.5e-48 (H6). G6: dD/dλ = 0.054 581 398 805 at X6, X7 and H6.
- Points (M4; M3 in brackets): **X7 = 0.004 783 252 (0.004 783 106)**, H6 = 0.004 783 919 (0.004 783 694). The derivative path's
  ln k₀ at λ = 0 (M4): 4.364 037 519 (X7), 4.364 037 764 (H6).
- **Value (an estimate): ln(k₀)_M = 0.004 783 252, u = 8.5e-5**, per unit m/M (YP10's appendix `be4`). u = pruning 5.42e-5 (seen, 64
  per cent) + ω 9.7e-6 + density of the swapped pairs 7.7e-6 + density 6.0e-6 + K₀ 4.0e-6 + ψ 3.7e-6 + λ and path 9e-10.
- Reading: every point at ω ≥ 6 (X6, X7, H6, F6, F6K) lies within 3.7e-6 of the value, a twenty-third of u; most of u is the
  pruning allowance measured at ω = 4, which the rule could not see at larger ω. Not compared with anything.

## 8ae. The mα⁵ recoil row (run 21; formed by 8l with rule LK-M2's value)

`out/m5r_row.json` (`m5r_row.py`). He(2³S) minus He⁺(1s), per unit m/M, in units of mα⁵, E^(5,1) = A1 + B1 ln(α⁻²) (estimates):
**A1 = 3.786 304 9, u = 6.6e-4; B1 = −0.616 617 744, u = 2.0e-7.**
- Parts: He(2³S) A = 104.063 058 8, B = −17.593 145 0; He⁺(1s) A = 100.276 753 9, B = −16.976 527 3.
- u_A1: from ln(k₀)_M 6.0e-4 (91 per cent), ln k₀ 5.5e-5, A 4.2e-6, dD 3.1e-7, D 2.3e-7, ln k₀(1s) (JM05) 3.4e-8, dR3 4.9e-9.
  u_B1: from D 1.1e-7 and dD 8.2e-8.
- Inputs: ln(k₀)_M (8ad), A, dD, dR3 (rule MR5-2, 8o), ln k₀ = 4.364 037 957 (rule LK-2, 6s), D = Q1/(2π) and ⟨r⁻³⟩ (run 1, S(16)),
  ln k₀(1s; 1) = 2.984 128 56 (JM05). No value of α is used, and nothing was compared. Recorded as claim P-114 (derived).

## 8af. Plan for PYP16's E_i to E_vii (run 21; a reading, nothing computed)

PYP16 v1 (`herecoil.tex`), section "Final formula": E_recoil = E_i + ... + E_vii (eq. labels `Ei`, `Eii`, `Eiii`, `Eiv`, `91`,
`Ev`, `Evi`, `Evii`), in the notation of its section "Notations": X_M = X + (m/M)δ_M X, and δ_M⟨X⟩ = 2⟨(P_I²/2)(E − H)'⁻¹X⟩
(eq. label `10`, P_I = −P the nucleus's momentum).
- E_vii = ⟨δ_M H₈ + δ_M H₉⟩ + δ_M⟨H₁₀ + H₁₁⟩ (eq. labels `55` to `58`; H₁₀, H₁₁ carry no m/M of their own). With the forms of 7a
  that reproduce hydrogen (πZ³ and πZ² for H₈, H₉) and the dilation of 8l (the T part of P²/2 gives −3⟨Σδ³⟩), it needs only
  ⟨Σδ³⟩ (run 1) and dD (rule MR5-2): no new basis work. Not blind (breaches 7 and 10). Before forming it: fix its units and its
  He⁺(1s) part from the paper's text and definitions (not from any table), in a note pushed first.
- E_v and E_vi: first-order expectation values of PYP16's operators Q₁ to Q₅₀ (its two operator tables, source labels `oprsQ`,
  `oprsQ2`) and their δ_M⟨Q_i⟩ (responses to P²/2, as dD and dR3 in `m5rec.py`). Many Q_i are singular (1/r³, p⁴ and contact
  types); each needs its own regularization check before a rule.
- E_i to E_iv: second- and third-order matrix elements with H_R, H_B, H_C, H_D, G′ and P²/2, as E′_A, E_B, E_C, E_D were, now
  differentiated under P²/2 (the derivative path of 8w carries over to those bases); E_i also needs the choice of 7c.
- Order, cheapest first: E_vii; then E_v and E_vi; then E_ii to E_iv; then E_i. Then the mα⁶ recoil row as a whole (PYP21's sixth
  table, column (m/M)¹), saying for each of the seven parts what its He⁺(1s) part is and whether it is computed or taken from the paper.

## 8ag. Run 22: how E_vii is formed (fixed and pushed before it is formed; nothing computed)

Source: PYP16 = arXiv:1610.04060v1 (`herecoil.tex`, fetched again on 2026-12-17 at 13:41 UTC). Read in this run, by line range
only: its sections "Notations" and "NRQED approach" (eq. labels `09`, `10`, `03`, `04`, `06`, `07`, `08`), eq. labels `47` to `58`,
and the section "Final formula" (`Ei` to `Evii`). No table was printed (the tables are at the end of the source, after its line
1905; I first listed their line ranges so as to avoid them). A list of the source's `\label` lines, filtered through `grep -v '&'`,
also printed the introduction's measured 2³S–2³P centroid (an experimental value, known) and nothing else with a number.
- Units: eq. labels `03` and `04` write E_M^(6) = E^(6) + (m/M)δ_M E^(6) + O((m/M)²), and the paper derives δ_M E^(6) for triplet
  states as E_recoil = E_i + ... + E_vii. So E_vii is a coefficient of (m/M)mα⁶ (that is, of α⁶m²/M), with the operators in atomic
  units (m = 1), as in eq. label `48`. It is the recoil part of the level energy of the atom; no He⁺ term is in E_recoil.
- Definitions (section "Notations"): X_M = X + (m/M)δ_M X; δ_M⟨X⟩ = ⟨φ|(P_I²/2)(E − H)'⁻¹X|φ⟩ + c.c. = 2⟨(P²/2)(E − H)'⁻¹X⟩
  (eq. label `10`), with φ, E, H of infinite nuclear mass, P_I = −P, P = p₁ + p₂.
- E_vii = ⟨δ_M H₈ + δ_M H₉⟩ + δ_M⟨H₁₀ + H₁₁⟩ (eq. label `Evii`). H₈^M and H₉^M are already of first order in m/M, so only their
  m/M coefficient enters, with φ: c₈D + c₉D, D = Σ_a⟨δ³(r_a)⟩. H₁₀^M and H₁₁^M carry no m/M of their own (eq. labels `57`, `58`), so
  only the change of φ enters: (c₁₀ + c₁₁)δ_M D.
- δ_M D: P²/2 = T + p₁·p₂ with T = (p₁² + p₂²)/2. The T part is the dilation of 8l (`derive_dilation.py`: under H + xT, ψ is
  dilated by s = 1 + x and ⟨δ³⟩ scales as s⁻³), so 2⟨T(E − H)'⁻¹D⟩ = −3D. The p₁·p₂ part, 2⟨p₁·p₂(E − H)'⁻¹Σ_aδ³(r_a)⟩, is rule
  MR5-2's dD (8o; the same (E − H)' and the same factor 2). So **δ_M D = dD − 3D**, and
  **E_vii(2³S) = (c₈ + c₉)D + (c₁₀ + c₁₁)(dD − 3D).**
- Coefficients of Σ_aδ³(r_a), units mα⁶, Z = 2: c₈ = πZ³(4 ln 2 − 7/2) and c₉ = πZ²(35/36 − 448/(27π²) − 2 ln 2 + 6ζ(3)/π²), the
  forms that reproduce hydrogen (7a, fixed in run 16); c₁₀ = πZ²(139/32 − 2 ln 2 + 5/48) and c₁₁ = (Z/π)(−4358/1296 − (10/27)π² +
  (3/2)π² ln 2 − (9/4)ζ(3)), as printed (7a: they reproduce hydrogen as printed).
- He⁺(1s), for the row of PYP21's sixth table: one electron, P = p, P²/2 = T, so δ_M⟨δ³⟩ = −3Z³/π (the reduced-mass factor
  (1 + m/M)⁻³ at first order) and E_vii(He⁺) = (c₈ + c₉ − 3c₁₀ − 3c₁₁)Z³/π. Before use, a SymPy check that this equals the m/M-linear
  part of the hydrogen terms of 7a (CODATA 2006: D₆₀, the radiative recoil, and A₅₀, V₅₀, B₄₀, each with (m_r/m)³ on ⟨δ³⟩); a
  control without the −3 must fail.
- Reported (`e7_row.py` -> `out/e7_row.json`): E_vii(2³S), PYP16's quantity; E_vii(He⁺ 1s); the row He(2³S) minus He⁺(1s), as the
  mα⁵ recoil row (8l); each split into its four parts. As a labelled alternative only, not a value: the same with c₈ and c₉ as
  printed (without the π), because at comparison time one must see which form PYP16's numbers used (7a).
- Inputs: D = Q1/(2π) (run 1, S(16), `results_m6.json`) and dD (rule MR5-2, `out/m5r_rule2.json`). u = |∂E/∂D|u_D + |∂E/∂dD|u_dD,
  added linearly; the coefficients are exact. No new numerical point and no basis work, so no rule with guards: the inputs' rules
  already hold. An estimate.
- Blindness: E_vii is **not blind**. Breach 7 (run 4) showed me the lead's E_vii with its u and that it agrees with PYP16's table;
  breach 10 (run 21) showed me PYP16's printed E_vii row (two numbers) and I noticed then that rough sizes of two of my terms did not
  match it. I have not looked at those numbers again, and I do not recall them. The formula above is fixed from the paper's text
  and definitions; the only choice in it, the π in c₈ and c₉, was fixed in 7a (run 16), before breach 10.

## 8ah. E_vii (run 22; formed by 8ag)

`out/e7_row.json` (`e7_row.py`, tests `tests/test_r3c_e7_row.py`), formed at about 13:47 UTC, after 8ag (0f3f653, pushed at
13:44:22) and the code (20a0159, 13:46:14) were pushed. Units mα⁶ per unit m/M (α⁶m²/M); estimates.
- The He⁺(1s) part equals the m/M-linear part of CODATA 2006's hydrogen terms exactly (SymPy, `ion_check`); the three controls
  (c₈, c₉ as printed; no dilation; +3 in place of −3) differ, as they must.
- Inputs: D = 2.640 710 170 (u 1.7e-8), dD = 0.004 346 047 795 (u 3.1e-8), so δ_M D = dD − 3D = −7.917 784 463.
- **E_vii(2³S) = −400.897 804, u = 3.8e-6.** Parts: ⟨δ_M H₈⟩ = −48.277 039, ⟨δ_M H₉⟩ = −45.279 440, δ_M⟨H₁₀⟩ = −304.624 727,
  δ_M⟨H₁₁⟩ = −2.716 597.
- E_vii(He⁺ 1s) = −386.754 849 (exact constants; parts −46.554 322, −43.663 689, −293.915 741, −2.621 096).
- **The row He(2³S) minus He⁺(1s) = −14.142 955, u = 3.8e-6** (from D 2.6e-6, from dD 1.2e-6).
- Alternative, not a value (c₈ and c₉ as printed, without the π): E_vii(2³S) = −337.121 276, He⁺(1s) −325.254 122, row −11.867 154.
- Reading: three quarters of E_vii is the one-loop part, through the reduced-mass factor (−3D); the p₁·p₂ part of δ_M D is
  0.05 per cent of it. Not compared with anything (not blind: 8ag).

## 8ai. Run 22: E_v and E_vi as printed, and how they will be computed (a plan; no helium number)

`pyp16_ev.py` (tests `tests/test_r3c_pyp16_ev.py`) holds PYP16's eq. labels `Ev` and `Evi` as printed, and the operators Q₁ to Q₅₀
as printed in the first column of its tables `oprsQ` and `oprsQ2` (only that column was read: `cut -d'&' -f1` on the table rows,
so no number of those tables was shown). Found:
- **E_v's coefficients equal P06's E_Q coefficients**, operator by operator (all 27: Q₁, Q₃, Q₄, Q₆, Q₇ to Q₉, Q₁₁ to Q₃₀), as my
  run-1 code assembles E_Q from P06 (`run_eq.assemble`, P06 eq. label `08`), with E⁽⁴⁾ held fixed; a changed coefficient is
  caught. So E_v = Σ_i c_i δ_M⟨Q_i⟩ is "δ_M acting on the Q's of E_Q", and two papers, read separately, agree on it.
- Q₁ to Q₃₀ are P06's operators, which `ops.py` already computes (Q₆ = 4π p δ³(r) p with p = (p₁ − p₂)/2, P06's, as run 1).
  New for E_vi: Q₃₁, Q₃₂ and Q₃₄ to Q₅₀ (Q₃₃ = p₁·p₂ is in `mpol.py`).
- Scaling degrees k_i (momenta count 1, δ³ counts 3; the multiplicative factor's degree found in SymPy): `pyp16_ev.DEGREE`.
  By the dilation of 8l, **δ_M⟨Q_i⟩ = −k_i⟨Q_i⟩ + dQ_i, dQ_i = 2⟨p₁·p₂(E − H)'⁻¹Q_i⟩**, for every Q_i of E_v whose ⟨Q_i⟩ is
  finite for a triplet (all 27; Q₂, Q₅, Q₁₀ do not enter). This is the same split as δ_M D = dD − 3D in 8ag.
Plan (each step under a rule written and pushed before its points):
1. dQ_i for the 27 operators of E_v: the p₁·p₂ response φ_P = x′_P (as in `m5rec.py`) and the bilinear ⟨ψ|Q_i|φ_P⟩ by
   polarization of `ops.py`'s quadratic forms, [Q(ψ + tφ) − Q(ψ − tφ)]/(4t), so no integrand is re-coded. Code checks first:
   t-independence and symmetry on a tiny state; dQ₁ = 2π·dD and dQ₉ = dR3 against rule MR5-1's points at the same Ω.
2. ⟨Q_i⟩ of Q₁ to Q₃₀ are in run 1's points (`out/eq_single_*`); Q₃₁, Q₃₂, Q₃₄ to Q₅₀ need new integrands, each tested (by a
   second form, for example after integration by parts, or on a product state with SymPy values) before use. δ_M E = −E +
   ⟨p₁·p₂⟩ (eq. label `91`), E⁽⁴⁾ (run 1) and δ_M E⁽⁴⁾ (rule MR4-3, the 2³S value, 8j) are in hand.
3. E_v and E_vi by `pyp16_ev.py`'s tables; u per direction as before. Their He⁺(1s) parts: to be fixed from the paper's text
   (its section on the hydrogen limit) in a note pushed before they are formed.
Blindness: not blind as to their relative size (breach 8: the lead's E_v and E_vi cancel to about two per cent).

## 8aj. Run 22: `dq_pol.py` (step 1 of 8ai) and what its first point is checked against (written before that point finished)

`dq_pol.py` (tests `tests/test_r3c_dq_pol.py`, slow, 4 tests, passed): dQ_i = 2⟨p₁·p₂(E − H)'⁻¹Q_i⟩ for the 27 operators of
E_v by polarization of `ops.py`'s quadratic forms, ⟨ψ|Q|φ⟩ = [q(ψ + tφ) − q(ψ − tφ)]/(4t), with t chosen so that t²⟨φ|φ⟩ =
⟨ψ|ψ⟩, φ = x′_P from the same bordered solve as `m5rec.py`, and δ_M⟨Q_i⟩ = −k_i⟨Q_i⟩ + dQ_i. Tested on a tiny made-up state:
the polarized forms do not depend on t (to 1e-11 of each form), the polarized ⟨a|4πδ(r₁)|b⟩ equals `recoil4.delta_bilinear`
(to 1e-12), and a non-quadratic control does depend on t.
The first helium point, `dq_pol.py point 8 std` (S(8), started at 13:53:45 UTC), is a code check, not a value. It passes if:
(a) dQ₁ equals 2π·dD and dQ₉ equals dR3 of rule MR5-1's point `out/m5r_point_8_std.json` (direct bilinears, other code) within
1e-9 relative; (b) every ⟨Q_i⟩ equals run 1's `out/eq_single_8_std.json` within 1e-10 relative; (c) the quadrature overlap
|⟨ψ|φ⟩|/⟨ψ|ψ⟩ is at most 1e-10. Its dQ_i are not read for a value; a rule for them (Ω series, probes, a fine point) comes first.

## 8ak. Outcome of the S(8) check of 8aj, and rule EV-1 for E_v of 2³S (run 22; pushed before any of its new points)

Timing, for the record: 8aj was written while the S(8) point ran, but its commit (f97b35f, 13:57:23 UTC) came 8 s after the point's
file was written (13:57:16); I had not read the point's output when I committed. The point passes all three checks of 8aj:
(a) dQ₁/(2π·dD) − 1 = 3.9e-11 and dQ₉/dR3 − 1 = −5.2e-15 against MR5-1's S(8) point (direct bilinears, other code); (b) every
⟨Q_i⟩ equals run 1's S(8) value within 6.9e-14 relative; (c) the quadrature overlap is 2.3e-14. Its dQ_i were not otherwise read.
No E_v value was formed from it.

**Rule EV-1** (E_v of 2³S, PYP16 eq. label `Ev`, units mα⁶ per unit m/M). Written knowing only the S(8) point above and run 1's
⟨Q_i⟩ (no E_v at any Ω was formed before this rule was pushed).
- Points: `dq_pol.py point Ω std` for Ω = 10, 12, 14; `dq_pol.py probe 14 1` (relative 1e-15 noise on x and x′_P);
  `dq_pol.py point 8 fine`; and the S(8) 'std' point above.
- At each point: E_v = Σ_i c_i δ_M⟨Q_i⟩ with c_i = `pyp16_ev.EV` at Z = 2, E = the point's Rayleigh energy and E⁽⁴⁾ = run 1's
  value for the same state and rule (`out/eq_single_Ω_std.json`, key E4); δ_M⟨Q_i⟩ = −k_i⟨Q_i⟩ + dQ_i (8ai).
- Value E_v(14). u = 2|E_v(14) − E_v(12)| + |E_v(8, fine) − E_v(8, std)| + |probe shift of E_v(14)|.
- G1: |E_v(10) − E_v(8)| > |E_v(12) − E_v(10)| > |E_v(14) − E_v(12)|.
- G2: at every point, |⟨ψ|φ⟩_q|/⟨ψ|ψ⟩_q ≤ 1e-10.
- G3: at Ω = 10, 12, 14, dQ₁ = 2π·dD and dQ₉ = dR3 of MR5-1's points within 1e-9 relative.
- G4: at every 'std' point, each ⟨Q_i⟩ equals run 1's within 1e-10 relative.
- G5: the probe moves E_v(14) by at most a tenth of u without the probe term.
If a point is missing or a guard fails, no value; the rule is not changed after its points are in. What it cannot see: Ω beyond
14; steep functions near the nucleus in the response (ln(k₀)_M needed them, 8v; dD and dR3 on S(Ω) did not, 8o); E_v's He⁺(1s)
part (not part of PYP16's E_v of the atom). Nothing is compared with anything.

## 8al. Outcome of rule EV-1 (run 22), and rule EV-2 (written knowing every EV-1 point; pushed before its two new points)

`out/ev_rule1.json` (`ev_rule1.py`). Points started at 13:58:47 to about 13:59:10 UTC, after EV-1 was pushed (3fdf5e5, 13:58:37).
**No value: G2, G3 and G4 fail**, each only at Ω = 14 or its probe, at the rounding level; the rule was not changed.
- G2: the probe's overlap is 1.98e-10 (limit 1e-10); the unprobed points have 2.3e-14 to 5.4e-11.
- G3: at Ω = 14, dQ₁/(2π·dD) − 1 = −6.5e-8 (limit 1e-9); dQ₉/dR3 − 1 = −6.0e-10. At Ω = 10 and 12 both are below 1.1e-10.
  MR5-1's own probes moved dD(14) by up to 1.1e-9, that is 2.5e-7 of dD (8m), so a limit of 1e-9 was below the known noise of
  the reference at Ω = 14: my error in writing EV-1.
- G4: at Ω = 14 the worst ⟨Q_i⟩ differs from run 1's by 1.4e-10 relative (limit 1e-10); 5.1e-12 at Ω = 12. Same code and state;
  the sums are taken in other chunks.
- G1 and G5 pass. E_v by Ω (8, 10, 12, 14): −58.048 124 963, −58.048 065 921, −58.048 061 191, −58.048 060 872; steps
  +5.90e-5, +4.73e-6, +3.19e-7 (ratios 0.080, 0.067); fine − std at Ω = 8: −1.05e-7; the probe moves E_v(14) by 8.7e-9.
  Had the guards passed: V = −58.048 060 87, u = 7.5e-7.

**Rule EV-2** = EV-1 with these changes (`ev_rule2.py`):
- G2 for the unprobed points only (as MR5-1's G2, which held for its 'std' points).
- G3 at Ω = 14: limit 5e-7 relative, twice MR5-1's largest relative probe shift of dD there; at Ω = 10 and 12 still 1e-9.
- G4 at Ω = 14 is replaced by its effect on E_v: with run 1's ⟨Q_i⟩ in the −k_i⟨Q_i⟩ terms, E_v(14) may move by at most u₀/10;
  at Ω = 10 and 12 unchanged (1e-10 relative).
- Two new points, unseen by any rule: `dq_pol.py point 16 std` and `dq_pol.py point 12 fine`. G6: |E_v(16) − E_v(14)| ≤ u₀/2.
  G7: |E_v(12, fine) − E_v(12, std)| ≤ u₀/2. (Ω = 16 is a check point only; no G2 to G4 there.)
- u₀ = 2|E_v(14) − E_v(12)| + |E_v(8, fine) − E_v(8, std)| + the probe shift (EV-1's u). The value is E_v(14) with
  u = 2|E_v(14) − E_v(12)| + max of the two fine − std differences (Ω = 8, 12) + the probe shift.
If a point is missing or a guard fails, no value. What it cannot see: as EV-1. Nothing is compared with anything.

## 8am. Outcome of rule EV-2 (run 22)

`out/ev_rule2.json` (`ev_rule2.py`). New points `out/dq_point_12_fine.json` (started 14:11:00 UTC) and `out/dq_point_16_std.json`
(started when the S(16) cache was rebuilt, about 14:12:40; energy only, seen in run 1), both after EV-2 was pushed (93bff0b,
14:10:56). **Rule EV-2 gives a value: all seven guards pass.**
- G6: E_v(16) − E_v(14) = −1.77e-7 (allowed u₀/2 = 3.8e-7). The step changes sign (the steps before were +5.9e-5, +4.7e-6,
  +3.2e-7); Ω = 16 had no probe, and other parts were near the double-precision floor there (8g, 8o).
- G7: E_v(12, fine) − E_v(12, std) = −1.047e-7, equal to the Ω = 8 difference (−1.047e-7) to 1e-11: the quadrature error is a
  fixed offset, not a basis effect.
- G2: overlaps of the unprobed points 2.3e-14 to 5.4e-11. G3 at Ω = 14: −6.5e-8 and −6.0e-10 (limit 5e-7). G4: 5.1e-12 relative
  at Ω ≤ 12; at Ω = 14, run 1's ⟨Q_i⟩ move E_v by 8.8e-10 (limit 7.5e-8). G5: the probe moves E_v(14) by 8.7e-9.
- **Value (an estimate): E_v(2³S) = −58.048 060 87, u = 7.5e-7**, in units of mα⁶ per unit m/M (PYP16's eq. label `Ev`; the
  atom's level, no He⁺ part). u = 2|E_v(14) − E_v(12)| 6.4e-7 + quadrature 1.05e-7 + probe 8.7e-9.
- Split at Ω = 14: the dilation part Σc_i(−k_i⟨Q_i⟩) = −57.973 071, the p₁·p₂ part Σc_i dQ_i = −0.074 990. The largest single
  terms c_iδ_M⟨Q_i⟩ are Q₂₂ (−66.90), Q₁₁ (+36.28), Q₁₅ (−30.33), Q₁ (−27.05) and Q₃ (+14.12), so E_v is a sum with cancellation.
- Inputs: E = the Rayleigh energy of S(14), E⁽⁴⁾ = −2.164 478 017 (run 1, S(14)). Not compared with anything; not blind as to
  its relative size to the lead's E_vi (breach 8). Recorded as claim P-116 (derived).

## 8an. Run 23: `ops_vi.py`, the operators new in E_vi (step 2 of 8ai), and its tests (no helium number)

Source again: PYP16 = arXiv:1610.04060v1 (`herecoil.tex`, fetched on 2026-12-17 at 14:29 UTC). Read in this run by line range:
the subsections "Recoil correction from the first-order terms" and "Cancellation of singularities" (eq. labels `79` to `86`),
the section "Final formula" (`Ei` to `Evii`), and the operator column of table `oprsQ2` (`cut -d'&' -f1`, so no number of the
table was shown). The operator column agrees with `pyp16_ev.Q_TEXT`; eq. label `Evi` agrees with `pyp16_ev.EVI`, term by term.
Where the operators come from (my reading of `80`, `81`): Q42 to Q46 are the Z/r_a parts of (E − V) times the tensors of δ_M H⁽⁶⁾;
Q48 and Q49 are the four products in the Z²/8 term of `81`, which give +Z²/4 Q48 − Z²/4 Q49 for a state of definite exchange
symmetry, as in `Evi`; Q31 is the p₁·p₂ part of the δ³(r₁) term of `80` (−3/4 · (−p₁·p₂) · πZ · 2 = (3/8)Z · 4π), as in `Evi`.

`ops_vi.py` computes Q31 to Q50 (and Q33 = ⟨p₁·p₂⟩) on run 1's states and quadrature; its docstring gives each integral.
Choices, all mine: the expectation of p^i g^ij q^j is ∫(∂_iψ)g^ij(∂′_jψ) (ψ real); Q40 = Σ_ijk ∫(∂₁ᵢ∂₂ⱼ(∂₁ₖ + ∂₂ₖ)ψ)² (all
three commute; at most two derivatives act on a cusp, so this form is finite); Q41 = Σ_k ∫(∂₁ᵢφ_k)a^ij(r)(∂₂ⱼφ_k) with
φ_k = (∂₁ₖ + ∂₂ₖ)ψ (P commutes with a(r), p₁, p₂); Q31's δ³(r₁) averages over the direction of r₁, which gives the 1D form
(16π²/norm)∫ρ²g₀[Ψ_2r + Ψ_rr + 2Ψ_r/ρ](0, ρ, ρ)dρ (form A; form B is it by parts). The third derivatives Q40 needs come from the
(r₁, r₂, r) partials of Ψ up to order 3 and `ops.cartesian` applied to Ψ_1 and Ψ_2 (P r = 0 gives φ_k = Ψ_1 n₁ + Ψ_2 n₂).
Tests (`tests/test_r3c_ops_vi.py`, slow, 4 tests, passed in 45 s), on a made-up two-group state:
1. Every integrand Q32 to Q50 equals the operator written in SymPy straight from the printed text (explicit index sums and
   Cartesian derivatives, nothing contracted by me) at three random points, to 1e-10 relative; a control (one sign of Q50's
   tensor flipped) differs.
2. Q31: −∇₁·∇₂ψ averaged over the six directions ±x, ±y, ±z at |r₁| = 1e-12 (40 digits) equals form A's bracket; a control
   without the 2Ψ_r/ρ term fails. Forms A and B agree to 1e-10.
3. By parts (second forms, `bp*` keys): Q32, Q47 (∇₁ moved off 1/r₁), Q48, Q49 (r/r³ = ∇₂(1/r); the fields are divergence free,
   checked in SymPy with a control), Q34, Q35, Q37 to Q39 (P moved), and Q36, whose by-parts form needs the flux through a small
   sphere at r₁ = 0 (B36 = −(16π²/norm)∫ρ²g₀Ψ_1(0, ρ, ρ)dρ; the test's control shows it is not zero): all agree with the direct
   forms within 2e-6 relative on a coarse quadrature.
Timing: one chunk of 5000 points of S(14) (values discarded, nothing read) takes 0.19 s, so a 'std' point is about 3 CPU minutes.

## 8ao. Rule EVI-1 for E_vi of 2³S (run 23; pushed before any helium point of `ops_vi.py`)

E_vi = PYP16 eq. label `Evi` = EVI_CONST + Σ_i EVI[i]⟨Q_i⟩ (`pyp16_ev.py`, Z = 2), units mα⁶ per unit m/M (α⁶m²/M), the atom's
level (no He⁺ part). Written knowing no helium value of any new operator; the old ⟨Q_i⟩ (run 1) and the inputs below are known.
- Points: `evi_point.py Ω std` for Ω = 8, 10, 12, 14, 16 and `evi_point.py Ω fine` for Ω = 8, 12 (the cached S(Ω) are rebuilt by
  `solve_states.py`; their energies equal run 1's).
- At each point (`evi_rule1.py`): E = the cached energy; E⁽⁴⁾ = run 1's value for the same state and quadrature
  (`out/eq_single_Ω_quad.json`, key E4); δ_M E = −E + ⟨Q33⟩ (eq. label `91`); δ_M E⁽⁴⁾ = 0.089 185 213 (rule MR4-3, 8j; u 1.0e-6);
  ⟨Q_i⟩ of the 16 operators shared with E_Q from run 1's file of the same point; ⟨Q31⟩ (form A) and ⟨Q32⟩ to ⟨Q50⟩ from the point.
- Value: E_vi(14). u = 2|E_vi(14) − E_vi(12)| + max over Ω = 8, 12 of |E_vi(fine) − E_vi(std)| + (⟨Q7⟩/2)·1.0e-6 (δ_M E⁽⁴⁾).
- G0: every point's state is run 1's (|E − E_run1| ≤ 1e-13).
- G1: |E_vi(10) − E_vi(8)| > |E_vi(12) − E_vi(10)| > |E_vi(14) − E_vi(12)|.
- G2: at Ω = 8 to 14 (std), ⟨Q33⟩ equals run 17's exact ⟨p₁·p₂⟩ (`out/mp_points_Ω.json`, e1) within 1e-9.
- G3: at every point, Q31's forms A and B agree within 1e-9 relative.
- G4: at Ω = 14 (std), Σ_i |EVI[i]|·|⟨Q_i⟩ − ⟨Q_i⟩_by parts| over Q32, Q34 to Q39, Q47 to Q49 (Q36 with B36) and Q31 (form B)
  is at most u/2.
- G5: the check point Ω = 16: |E_vi(16) − E_vi(14)| ≤ u/2.
- G6: at Ω = 8 to 14 (std), the quadrature norm equals the exact norm within 1e-10 relative.
If a point is missing or a guard fails, no value; the rule is not changed after its points are in. What it cannot see: Ω beyond
16; bases other than S(Ω) (no response function enters E_vi: every term is a first-order expectation value of ψ, as in E_Q,
which converged on S(Ω) in run 1); rounding in the sums (no solve; ψ from the 40-digit cache). Nothing is compared with anything.
Blindness: not blind as to E_vi's relative size to the lead's E_v (breach 8: they cancel to about two per cent).

## 8ap. Outcome of rule EVI-1 (run 23), and rule EVI-2 (written knowing every EVI-1 point; pushed before its two new points)

`out/evi_rule1.json` (`evi_rule1.py`). Points `out/vi_point_Ω_quad.json`, started at 14:41:43 UTC, after EVI-1 was pushed
(acb238b, 14:41:38); all seven finished by 14:48:08 (90 to 384 s each). **No value: G3 fails**, only at the check point Ω = 16;
the rule was not changed.
- G3: Q31's forms A and B differ by −3.0e-8 relative at Ω = 16 (limit 1e-9); at Ω = 8 to 14 by 5.6e-13, −8.0e-12, −6.5e-11 and
  −4.3e-10 (the fine points as their std ones). The difference grows with Ω as rounding does: run 1's norm check at Ω = 16 was
  already −1.6e-10 (8al and 8am saw the same floor). A limit of 1e-9 at Ω = 16 was below known noise: my error in writing EVI-1.
  Its effect on E_vi there is |c₃₁|·|A − B| = 0.75 × 1.2e-9 = 9e-10.
- The other six guards pass. E_vi by Ω (std; 8, 10, 12, 14, 16): 56.945 711 370, 56.945 693 458, 56.945 689 139, 56.945 687 940,
  56.945 687 532; steps −1.79e-5, −4.32e-6, −1.20e-6, then −4.1e-7 (ratios 0.24, 0.28, 0.34). fine − std: 1.1e-13 (Ω = 8),
  1.8e-11 (Ω = 12). G2: ⟨Q33⟩ − exact ⟨p₁·p₂⟩ ≤ 1.4e-13. G4: the by-parts forms move E_vi(14) by 3.2e-9 in all. G5: E_vi(16) −
  E_vi(14) = −4.1e-7 (allowed 1.27e-6). G6: |norm_q/norm − 1| ≤ 3.2e-11. Had G3 passed: V = 56.945 687 94, u = 2.53e-6 (2 × step
  2.4e-6, quadrature 1.8e-11, δ_M E⁽⁴⁾ term 1.3e-7).

**Rule EVI-2** = EVI-1 with these changes (`evi_rule2.py`, tests `tests/test_r3c_evi_rule2.py`):
- G3: 1e-9 relative at every point with Ω ≤ 14 (std, fine and the new points); at the check point Ω = 16, the effect on E_vi,
  |c₃₁|·|A − B| ≤ u/10.
- Two new points, unseen by any rule: `evi_point.py 14 fine` and `evi_point.py probe 14 1` (relative 1e-15 noise on x, std
  quadrature). Run 1 has no fine point at Ω = 14, so E_vi(14, fine*) takes the new ⟨Q_i⟩ from the fine point and the 16 old ones
  from run 1's 14 'std' file: fine* − std is the quadrature shift of the new operators there (the old ones' shift at Ω = 8 and 12
  is inside the fine − std of those points). G7: the probe moves E_vi(14) by at most u₀/10; G8: |E_vi(14, fine*) − E_vi(14)| ≤
  u₀/10, with u₀ = EVI-1's u (2.53e-6).
- Value E_vi(14). u = 2|E_vi(14) − E_vi(12)| + max(|fine − std| at Ω = 8, 12; |fine* − std| at 14) + |probe shift| + (⟨Q7⟩/2)·1.0e-6.
  G4 and G5 compare with this u.
If a point is missing or a guard fails, no value. What it cannot see: as EVI-1. Nothing is compared with anything.

## 8aq. Run 23: the He⁺(1s) part of E_i + ... + E_vi, from PYP16's hydrogen limit (`derive_ion6.py`, test `tests/test_r3c_derive_ion6.py`)

PYP16's appendix subsection "Recoil correction for hydrogenic limit" (eq. labels `D17` to `D32`) derives, for a hydrogen-like nS
state, δ_M E⁽⁶⁾ = Z⁶(1/(2n⁶) − 1/n⁵ + 3/(8n⁴) + 1/(8n³)) (`D31`, mα⁶ per unit m/M): the reduced-mass rescaling plus the extra
recoil operators of H⁽⁴⁾ and H⁽⁶⁾, that is, the one-electron analogue of E_i + ... + E_vi. (The QED parts are E_vii; run 22 computed
its He⁺ part, 8ah.) The appendix splits the ion's correction its own way (its "E_i" is the rescaling, its "E_ii" the extra
operators), which is not the helium split into seven parts; so for the ion only the sum is defined by the paper.
Checked in SymPy: (a) D31 equals the (Zα)⁶ coefficient of (1 − E_D²)/2 (`D32`; E_D the Dirac energy of nS₁/₂ over m) for
n = 1 to 6; (b) D31 is zero at n = 1; (c) (1 − E_D²)/2 is the m/M-linear part of the Barker–Glover form
m_r(f − 1) − m_r²(f − 1)²/(2(m + M)), f = E_D/m (my reading of the standard hydrogen recoil formula), so D32 is that formula's first
order. Controls (one coefficient of D31 changed; j = 3/2) fail. The first SymPy run reported (a) false: `d31` took Python integers,
so 1/n⁶ became a float; the values agreed (n = 3: 17/2916 against its float to 9e-19), and the check is now exact.
So, for the mα⁶ recoil row (PYP21's sixth table, column (m/M)¹, He(2³S) minus He⁺(1s)): **the He⁺(1s) part of E_i + ... + E_vi is
zero**, taken from the paper's derivation and checked against the Dirac formula, not computed from the one-electron forms of the
helium operators (which would split that zero among the parts; R3d's item 2 plans that as a refinement). The row is then
E_i + ... + E_vi of the atom plus the E_vii row of 8ah.

## 8ar. Outcome of rule EVI-2 (run 23), and rule EVI-3 (written knowing every EVI-1 and EVI-2 point; pushed before its two new points)

`out/evi_rule2.json` (`evi_rule2.py`). New points `out/vi_point_14_fine.json` and `out/vi_probe_14_1.json`, started at 14:50:12
UTC, after EVI-2 was pushed (7c0e006, 14:50:07). **No value: G3 fails**, at the probe; the rule was not changed.
- G3: at the probe (Ω = 14, relative 1e-15 noise on x) Q31's forms differ by +3.7e-9 relative (limit 1e-9): the noise moved form
  A by +1.6e-10 (3.9e-9 relative) and form B by 6e-12. So at Ω = 14 the rounding floor of form A is a few 1e-9 relative: Q31
  (0.040) is a small sum of large second derivatives of Ψ at r₁ = 0. Applying the 1e-9 limit to a rounding probe was my error in
  writing EVI-2. The effect on E_vi is 0.75 × 1.5e-10 = 1.1e-10. At Ω = 16 the effect is 8.9e-10 (allowed u/10 = 2.5e-7).
- The other eight guards pass. G7: the probe moves E_vi(14) by +1.6e-9 (allowed 2.5e-7). G8: E_vi(14, fine*) − E_vi(14) =
  +1.7e-11. Had G3 passed: V = 56.945 687 94, u = 2.53e-6.

**Rule EVI-3** = EVI-2 with these changes (`evi_rule3.py`, tests `tests/test_r3c_evi_rule3.py`):
- G3 at every point (std, fine, the probes, Ω = 16) as the effect on E_vi, |c₃₁|·|A − B| ≤ u/10; and, as a code check where
  rounding is below it, |A − B| ≤ 1e-9|A| at the unprobed points with Ω ≤ 12 (seen: at most 6.5e-11 there).
- Two new points, unseen by any rule: `evi_point.py probe 14 2` and `evi_point.py probe 12 1`. G7: each probe at Ω = 14 (seeds 1
  and 2) moves E_vi(14) by at most u₀/10; G9: the probe at Ω = 12 moves E_vi(12) by at most u₀/10 (u₀ = EVI-1's u, 2.53e-6).
- u = 2|E_vi(14) − E_vi(12)| + max(|fine − std| at Ω = 8, 12; |fine* − std| at 14) + max |probe shift at 14| + (⟨Q7⟩/2)·1.0e-6.
If a point is missing or a guard fails, no value. This is the third rule for this value; the two failures were both in the code
check of one small term (Q31), never in the value's convergence. Nothing is compared with anything.

## 8as. Outcome of rule EVI-3 (run 23)

`out/evi_rule3.json` (`evi_rule3.py`). New points `out/vi_probe_14_2.json` and `out/vi_probe_12_1.json`, started at 14:59:22
UTC, after EVI-3 was pushed (4ba97d5, 14:59:17). **Rule EVI-3 gives a value: all ten guards pass.**
- G7: the probes move E_vi(14) by +1.6e-9 and −4.6e-9 (allowed 2.5e-7). G9: the probe at Ω = 12 moves E_vi(12) by +1.6e-10.
  G3: the largest effect of Q31's form difference on E_vi is 8.9e-10 (Ω = 16; allowed u/10 = 2.5e-7); at the unprobed points
  with Ω ≤ 12 the forms agree to 6.5e-11 relative or better. G8: fine* − std at Ω = 14 is +1.7e-11. G0 to G2, G4 to G6 as in 8ap.
- **Value (an estimate): E_vi(2³S) = 56.945 687 94, u = 2.5e-6**, in units of mα⁶ per unit m/M (PYP16's eq. label `Evi`; the
  atom's level, no He⁺ part). u = 2|E_vi(14) − E_vi(12)| 2.40e-6 + δ_M E⁽⁴⁾ input 1.3e-7 + probe 4.6e-9 + quadrature 1.8e-11.
  The unseen Ω = 16 point lies 4.1e-7 below it (inside u/2); the steps (ratios 0.24, 0.28, 0.34) suggest the limit lies about
  6e-7 to 1e-6 below E_vi(14), inside u.
- Split at Ω = 14: the constant −(3/2)E³ − 3EE⁽⁴⁾ − 2E²δ_M E = −19.341 318; the 16 operators shared with E_Q, +29.859 609; the
  19 new ones, +46.427 397. The largest single terms c_i⟨Q_i⟩: Q22 (+100.32), Q42 (+66.92), Q36 (−52.51), Q1 (−48.35), Q34 (+32.46).
  Inputs: δ_M E = 2.182 671 509 (−E + ⟨p₁·p₂⟩), E⁽⁴⁾ = −2.164 478 017 (run 1, S(14)), δ_M E⁽⁴⁾ = 0.089 185 213 (8j).
- With E_v (8am): E_v + E_vi = −1.102 372 93 (u 3.3e-6), so the two cancel to 1.9 per cent of E_v; that they cancel to about two
  per cent was known from breach 8. Not compared with anything. Recorded as claim P-117 (derived).

## 8at. Plan for E_ii, E_iii and E_iv (run 23; a reading, nothing computed)

PYP16's eq. labels `Eii`, `Eiii`, `Eiv` (read in this run) are each the total derivative of an infinite-mass second-order term
under H → H + λP²/2: E_ii = δ_M E_B, E_iii = δ_M E_C (with δ_M H_B, δ_M H_C, the recoil terms checked in 7b), E_iv = δ_M E_D (no
δ_M H_D term is printed). The first term of each is the change of the resolvent, the second (factor 2) the change of φ, the third
the recoil operator. My reading, to be checked in code before use:
- Split P²/2 = T + p₁·p₂. Under H + λT, φ is dilated (8l) and H_B, H_C, H_D are homogeneous of degree 3 in inverse length, so the
  T part of each derivative is −5 times the infinite-mass term (E_X(λ) = (1 + λ)^(1−2·3) E_X), as PYP16's hydrogen limit has
  −5A and −5B (`D17`, `D18`). To check: the degrees in SymPy (as `pyp16_ev.degree_check`), and −5 against a small finite
  difference in λ on a small basis.
- The p₁·p₂ part: ⟨H_X(E − H)⁻¹(p₁·p₂ − ⟨p₁·p₂⟩)(E − H)⁻¹H_X⟩ + 2⟨H_X(E − H)⁻¹H_X(E − H)′⁻¹(p₁·p₂ − ⟨p₁·p₂⟩)φ⟩. Two routes:
  (a) a central difference in λ of the whole E_X(λ) with H + λp₁·p₂ in both spaces (φ_λ from the ³S problem as in run 17's
  `mp_points`, the intermediate space's p₁·p₂ matrix new: P-even ³Pᵉ for E_B and E_C, ³Dᵉ for E_D), reusing the stores of rules
  EB-2, EC-2, ED-2 with b recomputed from φ_±λ; (b) the derivative path of 8w (one solve per term). Route (a) reuses the most
  tested code; its cost is two stores per term (EB-2's took 739 s and 532 s).
- 2⟨H_B(E − H)⁻¹δ_M H_B⟩ and the same for H_C: new b vectors for the spatial parts of (Z/2)(r₁/r₁³ ± r₂/r₂³) × P (7b), with the
  spin factors of P06 as in 5r.
- Sizes for orientation (my values): −5E_B = +0.094, −5E_C = +0.005 5, −5E_D = +0.019 mα⁶ per unit m/M; the p₁·p₂ parts were
  about 0.1 per cent of E_v. So modest relative accuracy suffices beside E_v, E_vi (±57) and E_vii (−401).
Then E_i (with the choice of 7c), then the mα⁶ recoil row (8aq: its He⁺(1s) part of E_i + ... + E_vi is zero). Rules first.

## 8au. Run 24: E_ii to E_iv split into three parts; `derive_eii.py`; rule XBC-1 for the recoil cross terms (pushed before any solve with the new sources)

Source: PYP16 v1 (`herecoil.tex`, fetched again on 2026-12-17 at 15:07 UTC); read in this run: eq. labels `10` (δ_M⟨X⟩), `47` to
`51` (H_A^M to H_D^M) and the section "Final formula" from `Ei` to the start of `Ev`. With P²/2 = T + p₁·p₂ (P = p₁ + p₂, eq. `91`):
E_ii = −5 E_B + D_B + X_B, E_iii = −5 E_C + D_C + X_C, E_iv = −5 E_D + D_D, where
- −5 E_X is the T part of the first two terms (the change of the resolvent and of φ under H → H + λT): H → (1 + λ)T + V is H/(1 + λ)
  in the dilated coordinates r/(1 + λ), and H_B, H_C, H_D are of degree 3 in inverse length, so E_X(λ) = (1 + λ)⁻⁵ E_X;
- D_X is the p₁·p₂ part of the same two terms (the derivative of E_X under H → H + λ p₁·p₂, with E and φ moving: NOTES.md 8at);
- X_B = 2⟨H_B G δ_M H_B⟩ and X_C = 2⟨H_C G δ_M H_C⟩, the third terms, with δ_M H_B, δ_M H_C the m/M terms of `49`, `50` (7b).
`derive_eii.py` (SymPy, derive_pe.py's method; tests `tests/test_r3c_derive_eii.py`, each with a control that fails):
(4), (5) (Z/2)(r₁/r₁³ ± r₂/r₂³) × P acting on an S state φ(r₁, r₂, r) is −i(r₁ × r₂)G_R with G_RB = (Z/2)[φ₂/(r₁³r₂) − φ₁/(r₁r₂³)],
G_RC = (Z/2)[φ₂/(r₁³r₂) + φ₁/(r₁r₂³)]; (6) ∇₁·∇₂[(r₁ × r₂)f] = (r₁ × r₂)[∇₁·∇₂f − 2f_r/r], and the S form of ∇₁·∇₂f (for D_B, D_C
later); (7) G_B, G_C, G_RB, G_RC scale as s⁻⁵ and Q_D as s⁻³ under the dilation, which is the degree-3 statement behind −5 E_X.
`run_ebc.g_values` now takes 'RB' and 'RC' (tested against PYP16's operators applied in Cartesian coordinates by finite differences;
G_RB is exchange-symmetric and G_RC antisymmetric for a triplet φ, so δ_M H_B φ lies in E_B's ³Pᵉ space and δ_M H_C φ in E_C's
¹Pᵉ space; both share the spin factor of H_B, H_C, so their weights are 2/3 and 1/3, 5r). Sizes for orientation (my values, 8at):
−5 E_B = +0.093 611, −5 E_C = +0.005 53, −5 E_D = +0.019; D_X and X_X not yet known.

**Rule XBC-1 for X_B and X_C of 2³S** (`xbc_rule1.py`, tests `tests/test_r3c_xbc_rule1.py`). What I knew when I wrote it: every
point of rules EB-1, EB-2, EC-1, EC-2 (E_B, E_C and their convergence), and nothing about X_B, X_C: no solve with a recoil source
had been made. The 13 recoil-source stores (`xbc_store.py`, integrals only, no solve, no value) were started at 15:12 and 15:15 UTC,
before this rule was written; S(10) to S(16) were solved again for them (`solve_states.py m single`).
- F_X(m; n; Dk) = 2 w b_Xᵀ A⁻¹ b_R on run_ebc.ladder_basis(n, sign, Dk), ψ = S(m): w = 2/3, sign +1, b_X = b_B of the EB stores
  (`eb_single_m_P_10_..._ladder4_ladder4q30_sum.npz`, its b only) for X_B; w = 1/3, sign −1, b_X = b_C of the EC stores
  (`ebc_C_single_m_P_10_..._ladder4_b.npz`) for X_C; b_R by `xbc_store.py` (ladder4); A = (E S − H)π² exact (pe.py), E = ψ's
  energy, 320-bit arb. No chi_s′: the cross term's error is a product of the errors of the two responses (Galerkin), and the
  recoil source has no 1/r² part where the electrons meet. Noise of a point: the larger shift under two probes, relative 1e-13 on
  every element of both b (seed 3).
- Points: degree F(14; n; D4), n = 6 to 10; depth F(14; 10; Dk), k = 0 to 3; ψ F(10; 10; D4), F(12; 10; D4); quadrature
  Fq = F(14; 10; D4) with both b on ladder5 (X_B: b_B of the EB-2 ladder5 store; X_C: b_C by `xbc_store.py C`). Check points,
  in neither V nor u: C11 = F(14; 11; D4) (the n = 10 stores joined with the n = 11 extra stores, as EB-2 and EC-2 did) and
  C16 = F(16; 10; D4).
- Value V = F(14; 10; D4), no tail added (a cross term need not be monotone). u = u_deg + u_depth + u_psi + |dq| + noise:
  u_deg = 2|t₁₀| + |t₁₀| r/(1 − r), r = |t₁₀/t₉| (t_n = F(14; n) − F(14; n − 1)); u_depth = 2|d₄| + |d₄| r_d/(1 − r_d),
  r_d = |d₄/d₃| (d_k = F(14; 10; Dk) − F(14; 10; D(k−1))); u_psi = 2 max(|s₁|, |s₂|), s₁ = F(12) − F(10), s₂ = F(14) − F(12)
  (rule EC-2's ψ bound, no ratio); dq = Fq − F(14; 10; D4); noise the largest of the points used. A direction whose last two
  steps are both below 1e-10 in size counts as converged: its part is 2|last step| and no ratio is needed.
- Guards (if one fails for a term, that term has no value; the next run writes a new rule and says it knows these points):
  G1 noise ≤ 1e-8 for every point used; G2 degree |t₁₀| < |t₉| < |t₈| and r < 0.9 (unless converged); G3 depth r_d < 0.9
  (unless converged); G4 |dq| ≤ 1e-8; G5 the stores agree (b_X and b_R on the same functions in the same order, the same energy
  string, which equals the cache's; the n = 10 order is ladder_basis(10)'s; the joined n = 11 set is ladder_basis(11)'s);
  G6 |C11 − V| ≤ u and |C16 − V| ≤ u.
- Closeness to anything published or to the lead is not a criterion; no comparison is made in this task until all my numbers are
  pushed. I will not change the rule after its points are in.

## 8av. Run 24: the p₁·p₂ parts D_B, D_C (code and tests), and rule DX-1 for them (pushed before any of its points, and before any point of rule XBC-1 was read)

- `pe.build_mp` (with `pe.MP_action`): the exact matrix of p₁·p₂ on the P-even ladder, from derive_eii.py (6) and (6s): p₁·p₂ on
  (r₁ × r₂)f is (r₁ × r₂)[−C12 f₁₂ + f_rr + 4f_r/r + C1 f₁r − C2 f₂r]. Tests (`tests/test_r3c_pe_mp.py`): exactly symmetric for both
  exchange signs (it comes from a non-symmetric formula); three elements against my quadrature of the symmetric form
  ∫Σ_im ∂₁ₘF_i ∂₂ₘG_i with the Cartesian gradients written out (agreement 1e-9; the wrong sign of (6)'s 2f_r/r fails); and the
  diagonal element of a pure p × p function is 0, as parity requires.
- `dx_store.py`: b₁, the source of E_B or E_C with φ replaced by φ₁ = (E − H)′⁻¹(p₁·p₂ − k)φ (x′ of recoil4.responses through
  lkm.first_order, 512-bit, xᵀSx′ = 0; cached per state in `cache/fo_m.json`), with φ's normalization, on the functions of the
  EB-2 and EC-2 stores in their order; k = ⟨p₁·p₂⟩ from the same solve. Test (`tests/test_r3c_dx.py`): the state of φ₁ is the one
  recoil4.make_state builds, with φ's norm, and g_values is linear in it.
- `dx_rule1.py`: D_X = w[2b₁ᵀc + cᵀ(K − kS)π²c], c = A⁻¹b, A = (ES − H)π² (320-bit arb). This is dE_X/dλ under H → H + λp₁·p₂
  with E → E + λk, φ → φ + λφ₁ and the P-even space fixed. Test: it equals a central difference of
  w b(λ)ᵀA(λ)⁻¹b(λ) on a tiny basis with the exact S, H, K and made-up b, b₁, E, k, to 1e-6 relative; with −K it does not.

**Rule DX-1 for D_B and D_C of 2³S.** What I knew when I wrote it: what 8au lists, the code and tests above, and ⟨p₁·p₂⟩ of S(10)
(0.007 442 13, printed by a timing run of dx_store). No D_X value and no XBC-1 point had been formed or read. The first-order solves
for S(12), S(14), S(16) were started at 15:21 UTC, before this rule was written (they give x′ and k, no value of D_X).
- F(m; n; Dk) = D_X with ψ = S(m) on run_ebc.ladder_basis(n, sign, Dk), b from the stores XBC-1 uses (xbc_rule1.x_path), b₁ by
  `dx_store.py` on the same functions (ladder4; ladder5 for the quadrature point), k of S(m). No chi_s′ (as XBC-1).
- Points, value, u and guards: exactly rule XBC-1's (8au), applied by xbc_rule1.apply_term to these points: degree n = 6 to 10 and
  depth k = 0 to 3 at S(14); ψ at S(10), S(12); quadrature Fq with both b and b₁ on ladder5; noise from two probes (relative 1e-13
  on every element of b and b₁, seed 3); check points C11 (n = 11) and C16 (ψ = S(16)), in neither V nor u; G1 to G6 with the same
  limits. V = F(14; 10; D4).
- E_ii and E_iii are then −5E_X + D_X + X_X, with E_B, E_C from rules EB-2 and EC-2 (u added linearly, −5 u_X for the first part).
- Closeness to anything published or to the lead is not a criterion. I will not change the rule after its points are in.

## 8aw. Outcome of rule XBC-1 (run 24), and rules XBC-2 and DX-2 (written knowing every XBC-1 point and no DX-1 point; pushed before their new points)

XBC-1's points (`out/xbc_rule1_points_B.json`, `_C.json`; 426 s and 388 s, started at 15:27 UTC after 65236aa) and outcome
(`out/xbc_rule1.json`). **No value for either term: G1 fails.** The probe noise of the points at n = 10 is 3.3e-8 (X_B) and
1.3e-8 (X_C), above my limit 1e-8; every other guard passes (G2 to G6), and every store is consistent. The probe (relative 1e-13 on
every element of both b) measures conditioning: the real input error, every element recomputed on the finer rule ladder5, moves
the base point by dq = 2.0e-11 (X_B) and 4.5e-12 (X_C), 1600 and 2900 times less (5q found the same for E_B). Rejected values, for
the record: X_B = −0.046 303 790, u = 2.0e-5 (degree 98 per cent: steps +7.6e-6, +8.8e-6, +6.8e-6, +4.7e-6, ratio 0.69; depth
ratio 0.25; ψ steps −6.0e-8, −1.9e-8); X_C = −0.013 774 537, u = 6.6e-7 (degree steps −1.6e-6, −6.7e-7, −2.6e-7, −1.1e-7, ratio
0.43; depth ratio 0.25; ψ steps −1.3e-7, −3.9e-8). Check points: C11 − V = +3.1e-6 (B), −5.6e-8 (C); C16 − V = −2.3e-8, −1.2e-8.
My limit was my error: I set it without knowing the conditioning of a cross term at n = 10 (E_C's own noise there was 8.5e-11).

**Rule XBC-2** (`xbc_rule2.py`): rule XBC-1 as written, applied to XBC-1's stored points (none recomputed), with G1 changed and two
checks added; V and u by XBC-1's formulas (so the noise stays in u).
- G1′: the noise of every point used is at most 0.1 u (conditioning must be a small part of the error budget).
- G7 (new, unseen): the base point with two new probes (seed 11): its noise is at most 0.1 u.
- G8 (new, unseen): the real input error at the check point C11: C11′ − C11, with every b of the n = 11 point on ladder5 (the
  ladder5 stores of n = 10 joined with new ladder5 stores of the 103 functions n = 11 adds; for X_B, b_B's exists in the EB-2
  store), solved on the same matrix: |C11′ − C11| ≤ 0.1 u.
**Rule DX-2** (`dx_rule1.py`, applied by `xbc_rule2.apply_term2`): rule DX-1 with the same change: if DX-1's points pass every
guard of DX-1, DX-1's value stands and DX-2 is not used; otherwise DX-2 applies XBC-2's guards G1′ to G8 to DX-1's points plus the
two new check points of D_X (a seed-11 probe of the base point; C11′ with b and b₁ of the n = 11 point on ladder5, new dx ladder5
extra stores). Written before any DX-1 point was formed.
I will not change these rules after their points are in.

## 8ax. Outcomes of rules XBC-2 and DX-1 (run 24)

**XBC-2** (`out/xbc_rule2.json`; its two new check points `out/xbc_rule2_checks_X_B.json`, `_X_C.json`, started at 15:44:49 UTC
after 46429e0 was pushed at 15:36:25; the five ladder5 n = 11 stores they needed at 15:35:39, integrals only): **every guard passes
for both terms.** Estimates, mα⁶ per unit m/M, the atom's level:
- **X_B = 2⟨H_B G δ_M H_B⟩ = −0.046 303 79, u = 2.0e-5** (degree 2.0e-5, depth 1.4e-7, ψ 1.2e-7, quadrature 2e-11, noise 3.3e-8).
  G7: the seed-11 probe noise is 4.3e-8 (limit 2.0e-6); G8: C11′ − C11 = −2.4e-10 (limit 2.0e-6). The solve reproduces XBC-1's C11
  exactly. The unseen n = 11 point lies +3.1e-6 away, where the degree tail puts it.
- **X_C = 2⟨H_C G δ_M H_C⟩ = −0.013 774 537, u = 6.6e-7** (degree 3.1e-7, ψ 2.7e-7, depth 7.0e-8, noise 1.3e-8). G7: 1.2e-8 (limit
  6.6e-8); G8: +3.6e-10. C11 − V = −5.6e-8, C16 − V = −1.2e-8.
**DX-1** (`out/dx_rule1.json`; points `out/dx_rule1_points_B.json`, `_C.json`, started at 15:44 UTC; k = ⟨p₁·p₂⟩(S(14)) =
0.007 442 130 73, the same in both):
- **D_C = 0.005 794 532, u = 3.6e-7**: every guard of DX-1 passes (noise 6.5e-9 ≤ 1e-8); degree steps −6.8e-7, −3.6e-7, −1.8e-7,
  −7.9e-8 (ratio 0.45), depth ratio 0.25, ψ steps +4.9e-8, −6.6e-10; C11 − V = −3.6e-8, C16 − V = −5.4e-9. DX-2 is not used for D_C.
- **D_B: no value under DX-1**, G1 fails (noise 1.67e-8 > 1e-8); the other guards pass. DX-2 applies (its checks are computed
  next). Rejected V = −0.002 554 773, u = 2.0e-4: the degree steps (−9.5e-5, −6.5e-5, −4.8e-5, −3.7e-5, ratio 0.77) shrink slowly,
  and the unseen n = 11 point lies −3.0e-5 away. This is the slow degree convergence of the B response where the electrons meet
  (5e), now in its derivative; E_B itself needed the singular function χ_s′ for it. A sharper D_B needs χ_s′ in the derivative (its
  K row and its b₁ element), a later item.

## 8ay. Outcome of rule DX-2 for D_B (run 24), and E_ii, E_iii formed (`eii_row.py`)

DX-2's two new check points (`out/xbc_rule2_checks_D_B.json`, `_D_C.json`, started at 15:51 UTC, after DX-1's points; outcome
`out/dx_rule2.json`): **every guard passes for D_B. D_B = −0.002 554 773, u = 2.0e-4** (DX-1's rejected V and u: degree 2.0e-4,
ψ 7.8e-7, depth 7.6e-8, noise 1.7e-8). G1′: noise 1.7e-8 ≤ 2.0e-5; G7: seed-11 noise 2.2e-8; G8: C11′ − C11 = +1.1e-9. The same
checks pass for D_C (G7 5.9e-9, G8 −9.5e-11), whose value is DX-1's.

E_ii and E_iii by 8av (`eii_row.py`, test `tests/test_r3c_eii_row.py`; `out/eii_eiii.json`), mα⁶ per unit m/M, the atom's level,
estimates:
- **E_ii(2³S) = −5E_B + D_B + X_B = +0.093 611 077 − 0.002 554 773 − 0.046 303 790 = 0.044 752 5, u = 2.4e-4** (D_B 85 per cent,
  X_B 9, E_B 7).
- **E_iii(2³S) = −5E_C + D_C + X_C = +0.005 538 830 + 0.005 794 532 − 0.013 774 537 = −0.002 441 175, u = 4.5e-6** (E_C 77 per cent).
E_ii's u is wide because D_B settles slowly with the basis (8ax); χ_s′ in the derivative should narrow it. Not compared with anything.

## 8az. Run 24: groundwork for E_iv = −5E_D + D_D (no E_iv value)

- `derive_eiv.py` (SymPy, derive_de.py's channels; tests `tests/test_r3c_derive_eiv.py`, two controls fail): identity (8), ∇₁·∇₂ on
  the three ³Dᵉ channels: ∇₁·∇₂(t₁f) = t₁[Df − 2f_r/r] + t₃[f₂/r₂ + f_r/r], ∇₁·∇₂(t₂f) = t₂[Df − 2f_r/r] + t₃[f₁/r₁ + f_r/r],
  ∇₁·∇₂(t₃f) = t₃[Df − 2f_r/r] + 2t₁[f₁/r₁ + f_r/r] + 2t₂[f₂/r₂ + f_r/r] + 2δf (D f = ∇₁·∇₂f, derive_eii (6s)); on the traceless
  parts the δ term drops. A first control at component (0, 1) did not bite (t₃ vanishes there in the frame r₁ = (0, 0, a)); the
  test uses (0, 2).
- `de.build_mp` (with `de.mp_couplings`): the exact p₁·p₂ matrix on de.py's ³Dᵉ basis, p₁·p₂(P[t_b]g) = Σ_c P[t_c]M_bc g with
  M_bb = pe.MP_action's bracket, M₁₃ = −(g₂/r₂ + g_r/r), M₂₃ = −(g₁/r₁ + g_r/r), M₃₁ = −2(g₁/r₁ + g_r/r), M₃₂ = −2(g₂/r₂ + g_r/r).
  Test (`tests/test_r3c_de_mp.py`): exactly symmetric on two exponent sets (622 of 784 elements nonzero); M₃₁ with factor 1
  breaks the symmetry.
- What D_D still needs: φ₁'s source on the ED-2 basis (run_ed.b_vector with dx_store.first_order_state's φ₁), and the singular
  functions of rule ED-2 (χ_D and its family, 5v to 5ai) either kept fixed with their p₁·p₂ rows and b₁ elements, or left out
  with a check of what that costs; then a rule written first, as DX-1.

## 8ba. Run 25: D_D on the plain ³Dᵉ basis (code and tests); rule DD-1 (pushed before any of its points)

Why the plain basis. E_D needed the coalescence family K_m (g_j χ_y, g_j χ_z; 5v to 5ai), since its source grows like 1/r² where
the electrons meet. Keeping that family in D_D needs, beside rule ED-2's stores, the p₁·p₂ elements of every g_j χ with every
basis function and with each other, and their b₁ elements: new quadrature code and about an hour of stores per ψ. It would also
not be enough: near the coalescence H + λp₁·p₂ has the relative kinetic term −(1 − λ)∇²_r, so the singular part of the response
is χ[ψ(λ)]/(1 − λ), and its λ-derivative is χ[φ₁] + χ[ψ] (a reading, to be derived in SymPy before any use); χ[φ₁] is a second
family. So this rule uses the plain basis, as rule DX-1 did for D_B (no χ_s′), and lets u carry the slow degree convergence. A
sharper D_D (both families) is a later item; it can only narrow u.

Code and tests:
- `dd_store.py`: b (E_D's source, as run_ed.b_vector) and b₁ (the same with ψ replaced by φ₁ = (E − H)′⁻¹(p₁·p₂ − k)ψ,
  dx_store.first_order_state, ψ's normalization) on de.de_set(Ω, 5/2, 4/5), in one pass over the rule's points; also k and the
  energy string. Test (`tests/test_r3c_dd.py`): equals run_ed.b_vector for each of two states to 1e-13 relative.
- `dd_rule1.DerivD`: D_D = w[2b₁ᵀc + cᵀ(K − kS)π²c], c = A⁻¹b, A = (ES − H)π², w = 1/3, with S, H exact (de.build_matrices) and
  K exact (de.build_mp), in 320-bit arb; also the plain E_D = w bᵀc. Test: equals a central difference of E_D(λ) on a tiny ³Dᵉ
  basis with made-up b, b₁, E, k to 1e-6 relative, and its plain value w bᵀA⁻¹b; with −K the difference does not match.
- de.build_mp against an independent quadrature of the gradient form ∫Σ_α ∂₁_αF : ∂₂_αG (ed_sing's Cartesian fields; slow test
  `tests/test_r3c_de_mp_grad.py`). Run 24 checked only its exact symmetry, which the overall sign or scale of p₁·p₂ would keep.
  On four functions of both kinds the two agree to 8.6e-7 relative on the rule (12, 12, 16, 16) and to 7.2e-11 on
  (16, 16, 24, 24), so the difference was quadrature error; −K is rejected. (Corrected after the push of this section: it first
  said that a common sign of the four off-diagonal couplings keeps the symmetry. That was wrong: the flip breaks it, largest
  asymmetry 0.51, so the symmetry test already rejects it. The test now checks both.)
- `eiv_row.py`: E_iv = −5E_D + D_D (8au: no recoil term of H_D is printed), E_D from rule ED-2, u added linearly.

**Rule DD-1 for D_D of 2³S** (`dd_rule1.py`). What I knew when I wrote it: every E_D point (5t to 5aj; the plain trial 5u at S(10):
steps −3.21e-4, −1.82e-4, −9.25e-5, −7.43e-5 at Ω = 5 to 8, ratios 0.57, 0.51, 0.80, and the plain value 7 per cent above ED-2's
E_D at Ω = 8), rules DX-1, DX-2, XBC-1, XBC-2 and their outcomes (8au to 8ay; D_B on the plain P-even ladder: degree ratio 0.77,
u 2.0e-4), and k = ⟨p₁·p₂⟩(S(14)) = 0.007 442 130 73. No D_D value or point had been formed. S(10) to S(16) and their first-order
caches were rebuilt at 16:08 to 16:12 UTC (energies and φ₁ only). The five stores of this rule (`dd_store.py`, integrals only, no
solve) were started at 16:11:34 and 16:12:15 UTC, before this rule was written: S(14) on de_set(11) (ladder4q30) and on de_set(10)
(ladder4q40); S(10), S(12), S(16) on de_set(10) (ladder4q30).
- F(m; Ω) = D_D with ψ = S(m) on de_set(Ω) (kinds 1 and 3; 70, 112, 168, 240, 330, 440, 572, 728 functions at Ω = 4 to 11), b and
  b₁ on ladder4q30, E and k of S(m). Noise of a point: the largest shift under four probes (relative 1e-13 on every element of b
  and b₁; seeds 3 and 11, two each).
- Points: degree F(14; Ω), Ω = 4 to 10; ψ F(10; 10), F(12; 10); quadrature Fq = F(14; 10) with b and b₁ on ladder4q40. Check
  points, in neither V nor u: C11 = F(14; 11) and C16 = F(16; 10).
- Degree: t_Ω = F(14; Ω) − F(14; Ω − 1); T_deg = EC-1's `tail` at Ω* = 10 (the larger in size of the geometric and the power-law
  tail from t₁₀ and t₉; it needs 0 < t₁₀/t₉ < 9/10 and 0 < t₉/t₈ < 1); U_deg = 2|t₁₀| + |T_deg|.
- ψ at Ω = 10: s₁ = F(12) − F(10), s₂ = F(14) − F(12), s_max = max(|s₁|, |s₂|). If s_max ≤ 0.1 U_deg, T_ψ = 0 and the ψ part is
  2 s_max; otherwise s₁, s₂ of one sign with r_ψ = s₂/s₁ < 0.9, T_ψ = s₂r_ψ/(1 − r_ψ), ψ part 2|s₂| + |T_ψ|.
- Quadrature: dq = Fq − F(14; 10).
- V = F(14; 10) + T_deg + T_ψ (the tail is added, as rules ED-1 and ED-2 do: on this basis the error is the missing coalescence
  behaviour, approached from one side when G2 passes); u = U_deg + (ψ part) + |dq| + noise (the largest of the points used).
Guards (if one fails, there is no value; the next run writes a new rule and says it knows these points):
- G1 noise: the noise of every point used is at most 0.1 u.
- G2 degree: EC-1's test above (0 < r < 9/10, 0 < r′ < 1).
- G3 ψ: as above.
- G4 quadrature: |dq| ≤ 0.1 u.
- G5 checks: t₁₁ = C11 − F(14; 10) has |t₁₁| ≤ |t₁₀|; |C11 − V| ≤ u; |C16 − F(14; 10)| ≤ the ψ part; the noise of C11 and of C16
  at most 0.1 u.
- G6 consistency: the plain E_D of S(10) at Ω = 4 to 8 by this code equals trial 5u's (`out/ed_trial_run10.json`) within 1e-12;
  each new b equals rule ED-2's stored b on the shared functions within 1e-14 norm-relative (572 functions for S(14), 330 for
  S(10), S(12), S(16)); the stores' function keys are de_set's, in order; the energy strings equal the caches'; the k strings of
  S(14)'s two stores agree.
Then E_iv = −5E_D + D_D (`eiv_row.py`). Closeness to anything published or to the lead is not a criterion; no comparison is made
in this task until all my numbers are pushed. I will not change the rule after its points are in.

## 8bb. Outcome of rule DD-1 (run 25), E_iv formed, and a diagnostic after the outcome that says DD-1's u is too small

Rule pushed in 8da6370 (16:19:52 UTC). Stores (`dd_store.py`, integrals only, one BLAS thread each): S(10) 461 s, S(12) 542 s,
S(14) on de_set(11) 642 s, S(16) 702 s, S(14) on de_set(10) with ladder4q40 755 s. Points (`dd_rule1.py points`): ψ points
started at 16:22:07 (572 exact matrices built in 383 s, each solve about 15 s), S(14) points at 16:23:54 (728 matrices in 527 s;
an edit before the start only moved the matrix build ahead of the store loads, so that it could begin while the last store
ran; the rule is unchanged). Files: `out/dd_rule1_points_14.json`, `_psi.json`, `out/dd_rule1.json`, the stores
`out/b_vectors/dd_single_*`. Estimates, mα⁶ per unit m/M, the atom's level, weight 1/3 included.

**Outcome: D_D = −0.000 720 120, u = 6.3e-5. All six guards pass.**

| ψ = S(14) | Ω = 4 | 5 | 6 | 7 | 8 | 9 | 10 (base) | 11 (C11, check) |
|---|---|---|---|---|---|---|---|---|
| N | 70 | 112 | 168 | 240 | 330 | 440 | 572 | 728 |
| D_D, plain | −0.000 116 985 | −0.000 379 734 | −0.000 506 382 | −0.000 577 581 | −0.000 643 451 | −0.000 674 275 | −0.000 691 272 | −0.000 704 332 |
| step (1e-6) | | −262.7 | −126.6 | −71.2 | −65.9 | −30.8 | −17.0 | −13.1 |
| ratio | | | 0.48 | 0.56 | 0.93 | 0.47 | 0.55 | 0.77 |
| E_D, plain | −0.002 903 388 | −0.003 224 387 | −0.003 406 611 | −0.003 499 122 | −0.003 573 451 | −0.003 616 035 | −0.003 646 991 | −0.003 669 363 |
| noise of D_D | 3e-15 | 2e-14 | 6e-14 | 3e-13 | 8e-13 | 6e-12 | 2.4e-11 | 8.6e-11 |

- G2: r = t₁₀/t₉ = 0.551 < 9/10, r′ = 0.468; power law q = 5.65, T_deg = −2.88e-5 (geometric −2.09e-5); U_deg = 6.28e-5.
- G3: ψ steps at Ω = 10: S(10) → S(12) +2.3e-9, S(12) → S(14) +3.3e-9; small, ψ part 6.6e-9. C16 − F(14; 10) = +1.9e-9.
- G4: dq = +4.1e-14 (ladder4q40). G1: largest noise of the points used 2.4e-11.
- G5: t₁₁ = −1.31e-5 (|t₁₁| ≤ |t₁₀|); C11 − V = +1.58e-5 ≤ u; noise of C11 8.6e-11.
- G6: the plain E_D of S(10) at Ω = 4 to 8 reproduces trial 5u within 1.7e-15; every new b equals rule ED-2's on the shared
  functions within 2.0e-16 norm-relative (572 for S(14), 330 for the others); keys, energies and k strings agree.
- u = 6.28e-5 (degree, all but 1e-4 of it) + 6.6e-9 (ψ) + 4e-14 (quadrature) + 2.4e-11 (noise).

**E_iv(2³S) = −5E_D + D_D = +0.019 244 074 − 0.000 720 120 = 0.018 523 95, u = 8.0e-5** (`eiv_row.py`, `out/eiv.json`; E_D from rule
ED-2, 5u = 1.7e-5; u added linearly). Not compared with anything.

Reading, after the outcome (no change to the rule): **DD-1's u is very likely too small.** The plain E_D of the same points has a
known limit, rule ED-2's E_D = −0.003 848 815 (with the coalescence functions). The plain E_D series is still 2.0e-4 above it at
Ω = 10, 6.5 times its last step there, and 8.0 times at Ω = 11: the plain basis converges like a slow power law, and the gap in
units of the last step grows with Ω. DD-1 allows at most 5.4 times D_D's last step below F(14; 10). A diagnostic outside any
rule (`dd_calib.py`, `out/dd_calib_run25.json`): if the plain-basis error of E_D(λ) is A(λ)f(Ω) at large Ω, D_D's error is
(A′/A) times E_D's, and κ = t_Ω(D_D)/t_Ω(E_D) tends to A′/A. κ = 0.82, 0.70, 0.77, 0.89, 0.72, 0.55, 0.58 for Ω = 5 to 11 (not yet
settled), and the D_D each κ implies, F_D(14; Ω) + κ[E_D − F_E(14; Ω)], is −0.000 891, −0.000 814, −0.000 847, −0.000 887,
−0.000 843, −0.000 802, −0.000 809. Every one lies below V − u = −0.000 783; the two largest Ω give −0.000 80 to −0.000 81,
1.3 to 1.4 u below V. This is not a value (no rule fixed it beforehand), but it says the plain-basis tail of D_D is far longer
than its own steps show, as E_D's was. The fix is the coalescence families in the derivative (8ba): χ[ψ] with its p₁·p₂ rows and
b₁ elements, and χ[φ₁]. D_B has the same weakness (plain P-even ladder, no χ_s′; 8ax) and its u should get the same diagnostic
against E_B's plain series before the comparison.
Blindness: no breach and no slip in this run (only R3c's own entry, journal entries and claim rows were printed; CLAIMS.md was
read by its ID, evidence and status columns for rows P-110 to P-119, all R3c's).

## 8bc. Run 25: the same diagnostic for D_B (outside any rule; written after DX-1's and DX-2's outcomes)

`db_calib.py` (`out/db_calib_run25.json`). Rule EB-1's points at ψ = S(14) on the plain P-even ladder (n = 6 to 10, the stores
DX-1 used) carry the plain E_B (without χ_s′), and rule EB-2's points add it at n = 11; its limit is EB-2's E_B = −0.018 722 215.
The plain E_B is still 1.34e-3 above it at n = 10: 8.6 times its last step there, 9.4 times at n = 11. DX-1's u for D_B allows
5.5 times D_B's last step on each side of F(14; 10).

| n | 7 | 8 | 9 | 10 | 11 (C11) |
|---|---|---|---|---|---|
| step of D_B (1e-6) | −94.6 | −65.3 | −48.0 | −37.2 | −29.9 |
| step of plain E_B (1e-6) | −316.3 | −243.7 | −193.0 | −156.3 | −128.9 |
| κ = ratio of the two | 0.299 | 0.268 | 0.249 | 0.238 | 0.232 |
| implied D_B | −0.002 982 | −0.002 923 | −0.002 890 | −0.002 874 | −0.002 866 |

Here κ settles smoothly, unlike D_D's (8bb), and the implied D_B converges (its steps 5.9e-5, 3.3e-5, 1.6e-5, 7.7e-6) towards
about −0.002 86. That is 3.1e-4 below DX-2's D_B = −0.002 554 773, 1.5 times its u (2.0e-4). With it, E_ii would be about
0.044 45 instead of 0.044 752 5 (claim P-119, u 2.4e-4). Not a value (no rule fixed it beforehand), but the same reading as 8bb:
on a basis without the coalescence function, the p₁·p₂ derivative inherits the slow power-law tail of the plain second-order
energy, and a u built from its own last steps is too small. Claim P-119 now says so. The fix: χ_s′ in the derivative (its
p₁·p₂ row and b₁ element, and the derivative's own coalescence function, as for D_D in 8ba). X_B may have a longer tail than its
u too (steps +6.8e-6, +4.7e-6, ratio 0.69, on the plain ladder); there the fix is cheap, since the bordered space of EB-2 needs
only one new element, ⟨χ_s′|δ_M H_B φ⟩. D_C and X_C sit on E_C's space, whose plain series converged fast (5i), so no change
is expected there.

## 8bd. Run 25: the derivative's own coalescence function, derived (`derive_dd_coal.py`; groundwork for rules DD-2 and DX-3, no value)

The reading of 8ba, now in SymPy (tests `tests/test_r3c_derive_dd_coal.py`, each with a control that fails):
(1) with R = (r₁ + r₂)/2 and r = r₁ − r₂, ∇₁·∇₂ = ¼∇²_R − ∇²_r and ∇₁² + ∇₂² = ½∇²_R + 2∇²_r, checked on every plane wave
exp(a·R + b·r) with symbolic a, b (equal symbols mean equal constant-coefficient operators); a wrong R = r₁ + r₂ fails;
(2) so the kinetic part of H + λp₁·p₂ is −¼(1 + λ)∇²_R − (1 − λ)∇²_r: the relative motion carries 1 − λ (the opposite sign of
p₁·p₂ would give 1 + λ, the control). The singular part of the response answers the 1/r² part of the source with the relative
kinetic term alone (derive_eb_coal.py, derive_ed_coal.py), and χ is linear in ψ, so χ_λ = χ[ψ + λφ₁]/(1 − λ) and
dχ_λ/dλ = χ[φ₁] + χ[ψ] at λ = 0. A basis that holds χ[ψ] (E_B's χ_s′, E_D's family) therefore also needs χ[φ₁] for D_B and D_D.
What rules DD-2 and DX-3 need, in order: (a) p₁·p₂ − k between the plain functions and each coalescence function, by Green's
identity with the p₁·p₂ channels of the plain functions (de.mp_couplings, pe.MP_action) evaluated at the quadrature points, tested
against the exact matrices; (b) the same between coalescence functions, by the gradient form of `tests/test_r3c_de_mp_grad.py`;
(c) b₁ of each coalescence function (its source element with φ₁); (d) the family built on φ₁ (χ_s′[φ₁]; g_j χ_y[φ₁], g_j χ_z[φ₁])
with all of E_B's or E_D's elements (a, α, β) plus (a) to (c); (e) a trial, then the rules.
Step (a), done in run 25: `ed_sing.mp_channels` gives the channels of (p₁·p₂ − k)F_k for de.py's functions at the quadrature points
(the couplings of de.mp_couplings, with D f = C12 f₁₂ − f_rr − 2f_r/r − C1 f₁r + C2 f₂r as in pe.MP_action). Test
(`tests/test_r3c_ed_mp.py`): ∫F_i : (p₁·p₂ − k)F_j over the rule's points equals π²(K − kS)_ij from de.build_mp and
de.build_matrices to 4.2e-11 relative on the rule (16, 16, 24, 24) (4.9e-7 on (12, 12, 16, 16)); a wrong sign of M₁₃ fails.
With it, ⟨F_k|p₁·p₂ − k|g_j χ⟩ = ∫ g_j χ : (p₁·p₂ − k)F_k follows as a_k does in ed_sing.b_and_a (Green's identity).
Step (b), done in run 25: `ed_sing.mp_cross` (⟨F_k|p₁·p₂ − k|g_d χ_y⟩ and ⟨F_k|p₁·p₂ − k|g_d χ_z⟩ by Green's identity with
mp_channels), `ed_sing.mp_density` (the gradient form, symmetrized, minus k F : G) and `ed_sing.mp_family` (the 2D × 2D matrix
of p₁·p₂ − k between g_d χ_y, g_d χ_z, ordered as alpha_family). Test (same file, now slow): on χ_y and χ_z of a small state the
Green's-identity and gradient forms differ by 9.1e-8 and 1.4e-6 relative on the rule (8, 8, 14, 20), 1.7e-10 and 2.8e-9 on
(10, 10, 18, 26), 1.9e-13 and 5.2e-12 on (12, 12, 22, 32): quadrature error, so Green's identity holds for p₁·p₂ on the
coalescence functions; mp_family equals the gradient form; mp_density on plain functions equals the exact π²(K − kS) to 1e-9.
Left: (c) b₁ of each coalescence function, (d) the family on φ₁ with all its elements (mixed χ[ψ]–χ[φ₁] blocks need a two-state
version of alpha_family and mp_family), (e) a trial, then rules DD-2 and DX-3 (for D_B the same pieces on the P-even space).

## 8be. Run 26: χ_s′ and its first-order partner inside D_B (`db_sing.py`, `db_store.py`); rule DX-3 for D_B (pushed before any of its points)

Order of work: 8bd planned D_D first. I take D_B first: it needs one coalescence function, not a family, its diagnostic gap is the
larger (1.5 u, 8bc), and D_B is 85 per cent of E_ii's u. D_D (steps (c) to (e) of 8bd) follows.

The response space: the plain P-even ladder plus χ₀ = χ_s′[ψ] and χ₁ = χ_s′[φ₁] (eb_sing kind 'sum'; φ₁ with ψ's normalization,
dx_store.first_order_state), each with a free coefficient. By 8bd the singular part of the response at λ is χ[ψ_λ]/(1 − λ),
whose λ-derivative χ[φ₁] + χ[ψ] lies in this space. On the fixed space D = w[2b₁ᵀc + cᵀ(K − kS)c], c = A⁻¹b, as dx_rule1.

Code and tests (`tests/test_r3c_db_sing.py`, slow, 7 tests):
- `db_sing.mp_coefs`: the symmetric gradient form of p₁·p₂ − k between (r₁ × r₂)f and (r₁ × r₂)g, which needs first derivatives
  only: −2(r₁·r₂)fg − (w/r)(fg_r + gf_r) + (w/2)[C12(f₁g₂ + f₂g₁) − C1(f₁g_r + f_rg₁) + C2(f₂g_r + f_rg₂) − 2f_rg_r]. SymPy test: the
  unsymmetrized form equals Σ_j ∇₁u_j·∇₂v_j computed from the Cartesian definition at random points (1e-9), and the symmetrized
  coefficients match the sum over both orders; the wrong sign of the first term fails. On plain functions (both exchange signs)
  it equals pe.build_mp's exact π²(K − kS) to 1e-7 of the largest element on a coarse rule (2e-8 seen), and so does the
  non-symmetric form with pe.MP_action's bracket evaluated at the points (`_partials_and_bracket`, `mp_green_plain`); the
  flipped first term misses by order 1.
- `db_sing.two_state_elements(s0, s1, ...)`: in one pass, a_jk = ⟨F_k|H − E|χ_j⟩, m_jk = ⟨F_k|p₁·p₂ − k|χ_j⟩ (gradient form) and
  mg_jk (Green's identity: the bracket on F_k), the 2 × 2 blocks α, μ (and the overlap σ), and β_ij = ∫w G_B[s_i] y_j (b of χ_j is
  β₀ⱼ, b₁ of χ_j is β₁ⱼ). Tests: χ₀'s a, α, β, s equal eb_sing.singular_elements' (1e-12); m equals mg (Green's identity for
  p₁·p₂ on the coalescence functions, 1e-7 on a coarse rule); α, μ, σ symmetric; every element linear in the second state.
  `db_sing.y_and_gb` (y of χ_s′ and G_B from one evaluation of ψ's partials) equals eb_sing.ys_values and run_ebc.g_values (1e-13).
- `dx_rule3.ExtDeriv`: the bordered derivative by the Schur complement on the ladder block (arb, 320 bits); equals the dense
  float formula `db_sing.extended` + `deriv_value` on a tiny ladder with made-up border elements (1e-9), its χ₀-only value is
  EB-1's bordered form, and `deriv_value` equals a central difference of w b(λ)ᵀA(λ)⁻¹b(λ) (1e-6; −Kd fails).
- `db_store.py m n quad [--extra=10]`: the elements on the functions of rule EB-2's stores, ψ = S(m), φ₁ and k from the cached
  first-order solve. Seven stores (integrals only, no solve, no value) were started at 17:09:45 UTC, before this rule was
  written: S(14), S(10), S(12), S(16) on the n = 10 D4 ladder and S(14) on the 103 functions n = 11 adds, by ladder4q30; S(14)
  n = 10 and its n = 11 extra by ladder4q40. A timing run on 24 functions of S(14) was stopped before it printed any element.

**Rule DX-3 for D_B of 2³S** (`dx_rule3.py`). What I knew when I wrote it: every point of DX-1 and DX-2 (D_B on the plain ladder:
steps −9.5e-5, −6.5e-5, −4.8e-5, −3.7e-5, ratio 0.77; C11 − V = −3.0e-5; u 2.0e-4), the diagnostic of 8bc (calibrated on the plain
E_B series, D_B near −0.002 86), every point of EB-1 and EB-2 (E_B with χ_s′: degree ratio about 0.5; probe noise 9.5e-9 at n = 10,
4.4e-7 at n = 11, where the real input error is 3e-12), DD-1's points, and the tests above. No D_B with χ₀ or χ₁ had been formed.
- F(m; n; Dk) = D_B with ψ = S(m) on run_ebc.ladder_basis(n, +1, Dk) plus χ₀ and χ₁; w = 2/3; A = (ES − H)π² and K exact (pe.py);
  b from EB-2's stores (ladder4), b₁ from the dx_B stores (ladder4), χ₀'s own a_k, α, β from EB-2's stores (ladder4q30), every
  other χ element from db_store.py (ladder4q30); E and k of S(m). Second rule pair: b and b₁ on ladder5, every χ element on
  ladder4q40. Noise of a point: the larger shift under two probes (seed 3), relative 1e-13 on every input element.
- Points: degree F(14; n; D4), n = 6 to 10; depth F(14; 10; Dk), k = 0 to 3; ψ F(10; 10; D4), F(12; 10; D4); quadrature
  Fq = F(14; 10; D4) on the second rule pair. Check points, in neither V nor u: C11 = F(14; 11; D4), C16 = F(16; 10; D4), the base
  point with two seed-11 probes (G7), C11′ = C11 on the second rule pair (G8).
- V and u: rule DX-2's, unchanged (XBC-1's formulas): V = F(14; 10; D4), u = u_deg + u_depth + u_ψ + |dq| + noise.
- Guards (if one fails, there is no value; the next run writes a new rule and says it knows these points): DX-2's G1′ (noise ≤
  0.1 u), G2 (|t₁₀| < |t₉| < |t₈|, r < 0.9, unless converged), G3 (depth ratio < 0.9), G4 (|dq| ≤ 1e-8), G5 (every store consistent:
  DX-1's checks, and the db stores' functions, energy and k strings equal the EB and dx stores'; the new stores' recomputation of
  χ₀'s a, α, β equals EB-2's within 1e-12 relative; m equals mg (Green's identity) within 1e-6 relative in every store; the 2 × 2
  blocks of the n = 10 and extra stores agree), G6 (|C11 − V| ≤ u, |C16 − V| ≤ u), G7 (seed-11 noise ≤ 0.1 u), G8 (|C11′ − C11| ≤
  0.1 u); and G9 (new): the χ₀-only E_B of this code at F(14; 10; D4) and at C11 reproduces EB-1's stored points within 1e-12
  relative.
- Then E_ii = −5E_B + D_B + X_B as in 8au (E_B from EB-2, X_B from XBC-2), and claim P-119 is updated. X_B keeps 8bc's remark.
- Closeness to anything published or to the lead is not a criterion; no comparison is made in this task until all my numbers are
  pushed. I will not change the rule after its points are in.

## 8bf. Outcome of rule DX-3 (run 26): no value (G2 fails); every point lies near −0.002 856

Rule pushed in 2a2e565 (17:13:38 UTC). Stores (`db_store.py`, integrals only): the four n = 10 ladder4q30 stores from 17:09:45
(S(10) 2624 s, the others finished by 17:58), S(14)'s ladder4q40 n = 10 store in three parts from 17:15:19 (merged at 17:53:41;
`merge` checks that the parts' 2 × 2 blocks, energy and k strings are identical and that the joined functions are the ladder's, in
order), the two n = 11 extra stores from 17:26:14; eleven processes on four cores. Points (`dx_rule3.py points main`, `psi`)
started at 17:14:39, after the push: exact matrices first (683 s and 1080 s), then the solves as the stores arrived. Edits after
the push that leave the rule unchanged: the matrices are built before the stores are loaded (with a check that their functions are
the stores'); `--part`/`--merge` in db_store.py; eii_row.py takes D_B from DX-3 when DX-3 has a value (8be). Both point runs
computed every point and then stopped in json.dump at a numpy boolean of the consistency flags (fixed: cast to bool). Their files
held every row before the flags; I read the rows back from them and recomputed the flags by `dx_rule3.load` to see the outcome.
A second, clean run of both (started 17:58:57, finished 18:05) gave rows bitwise identical to those; `out/dx_rule3_points_*.json`
and the outcome `out/dx_rule3.json` are from that clean run. Estimates, mα⁶ per unit m/M, the atom's level, weight 2/3 included.

**Outcome: no value. G2 fails**: the degree steps do not shrink at the end. Every other guard passes, G1′, G6, G7 and G8 only
because u is undefined; their numbers are below.

| ψ = S(14), D4 | n = 6 | 7 | 8 | 9 | 10 (base) | 11 (C11, check) |
|---|---|---|---|---|---|---|
| D_B with χ₀, χ₁ | −0.002 852 331 | −0.002 855 728 | −0.002 856 659 | −0.002 856 609 | −0.002 856 253 | −0.002 855 865 |
| step (1e-7) | | −34.0 | −9.3 | +0.5 | +3.6 | +3.9 |
| E_B with χ₀ alone (= EB-1's) | −0.018 710 731 | −0.018 716 029 | −0.018 718 673 | −0.018 720 071 | −0.018 720 850 | −0.018 721 307 |
| E_B with χ₀ and χ₁ | −0.018 711 388 | −0.018 716 352 | −0.018 718 824 | −0.018 720 139 | −0.018 720 881 | −0.018 721 320 |
| coefficient of χ₀, χ₁ | 1.074, 0.161 | 1.058, 0.129 | 1.044, 0.098 | 1.032, 0.073 | 1.022, 0.052 | 1.015, 0.037 |

- G2: t₁₀/t₉ = 7.2 (|t₁₀| > |t₉|, and the sign turns at n = 9), so no degree tail and no u. Rejected V = F(14; 10; D4) =
  −0.002 856 253.
- Passing: depth steps +1.9e-6, +5.0e-7, +1.3e-7, +3.2e-8 (ratio 0.25); ψ steps at n = 10 +1.7e-7, +1.1e-7 (u_ψ 3.3e-7);
  quadrature dq = −1.7e-11; noise of the points used ≤ 3.9e-8 (base 5.3e-9); G7 seed-11 noise 6.6e-8; G8 C11′ − C11 = −4.9e-11;
  C11 − V = +3.9e-7, C16 − V = +6.7e-8; G9 the χ₀-only E_B reproduces EB-1's F(14; 10; D4) and C11 exactly (0.0); G5 every store
  consistent: the new stores' χ₀ elements equal EB-2's to 2.4e-15, Green's identity for p₁·p₂ holds to 2.3e-7 to 3.4e-7 relative
  (limit 1e-6), the 2 × 2 blocks of the n = 10 and extra stores agree.
- E_ii is unchanged (`eii_row.py` still takes DX-2's D_B; `out/eii_eiii.json` rewritten, same values).

Reading (no value; nothing here is used as one):
- With χ₀ and χ₁ the derivative moves by less than 1e-6 from n = 7 to n = 11 (its points lie within 5e-7 of −0.002 856 2),
  against 2.3e-4 on the plain ladder over the same range (8ax). That is 3.0e-4 below DX-2's D_B = −0.002 554 773, 1.5 times its
  u = 2.0e-4. So DX-2's u was too small, as 8bc's diagnostic said (its implied value at n = 11, −0.002 866, is 1.0e-5 away).
  E_ii with such a D_B would be near 0.044 451, not 0.044 752 5 (claim P-119 says this now).
- Why G2 fails: D on a fixed space is not variational. Its error is the product of the errors of the response c and of its
  λ-derivative z = A⁻¹(b₁ + Kd c) (Galerkin), and a product of two errors need not have one sign. The late steps (+3.6e-7, +3.9e-7)
  are of the size of E_B's own last steps (−7.8e-7, −4.6e-7), which EB-2 bounded. The coefficient of χ₁ falls towards 0
  (0.16 to 0.04) and that of χ₀ towards 1, as they must at convergence (at λ = 0 the response's singular part is χ₀ alone).
- What a rule DX-4 could use (for the next run to decide; it knows every DX-3 point): a degree part that does not need a ratio
  (for example a multiple of the largest of the last two or three steps), and a new unseen check point, such as n = 12 (EB, dx_B
  and db stores for the functions n = 12 adds) or ψ = S(18).

## 8bg. Rule DX-4 for D_B (run 27; written knowing every DX-3 point, pushed before its new points)

What I knew when I wrote it: every point of DX-3 and its outcome (8bf, `out/dx_rule3_points_*.json`, `out/dx_rule3.json`), every
point of DX-1, DX-2, EB-1, EB-2 and the diagnostics 8bb, 8bc. In particular C11 = F(14; 11; D4) = −0.002 855 864 748, its real
input error C11′ − C11 = −4.9e-11, and its probe noise 5.8e-6 (the bordered n = 11 system is ill-conditioned; 5q's argument: the
probe measures conditioning, the second rule pair measures the inputs' real errors). No point at n = 12 had been formed.

Why a new rule: DX-3's G2 asks the last degree steps to shrink with a ratio below 0.9. They do not (+3.6e-7, +3.9e-7), but they
are 500 times smaller than on the plain ladder, and the points from n = 7 to 11 lie within 5e-7 of each other. A product of two
errors (8bf) need not decay steadily, so a ratio is the wrong test here. DX-4 instead allows ten more steps of the present size
and checks one degree further out, at a point nobody has seen.

**Rule DX-4 for D_B of 2³S** (`dx_rule4.py`, tests `tests/test_r3c_dx_rule4.py`). F(m; n; Dk) is DX-3's (the same code,
`dx_rule3.ExtDeriv`, and the same stores).
- V = C11 = F(14; 11; D4), the largest basis.
- u = u_deg + u_depth + u_ψ + |e11| + noise:
  - u_deg = 10 × max(|t₁₀|, |t₁₁|), t_n = F(14; n; D4) − F(14; n − 1; D4). No ratio. It covers any later decay with ratio up to
    0.9, or a few more steps of the present size before the decay starts.
  - u_depth and u_ψ: DX-3's, from xbc_rule1's formulas at n = 10 (the deep pairs and ψ do not change with n).
  - e11 = C11′ − C11, the real input error of V (every input on the second rule pair, solved on the same matrix).
  - noise: the largest probe noise of the points the parts use (F(14; 9), F(14; 10), the depth points, F(10; 10), F(12; 10)).
    C11's probe noise is reported, not used.
  - With DX-3's points: **V = −0.002 855 864 748, u = 4.33e-6** (degree 3.88e-6, depth 7.6e-8, ψ 3.34e-7, e11 4.9e-11, noise
    3.9e-8). The new points below cannot change V or u; they can only stop the rule.
- New points (not seen when this was written): C12 = F(14; 12; D4), on the 729 functions of ladder_basis(12) (n = 11's 613 and
  the 116 that n = 12 adds), and C12′, the same point with every input on the second rule pair (b and b₁ by ladder5, every χ
  element by ladder4q40). Both solved on one matrix, with C11 and C11′ again (G10). The stores of the 116 functions (`eb_store.py
  --kind=sum --extra=11`, `dx_store.py 14 B 12 --extra=11`, `db_store.py 14 12 --extra=11`, both rule pairs; integrals only, no
  solve) were started at 18:12:15 and 18:14:47 UTC, before this rule was written. S(14) and its first-order state were solved
  again (`solve_states.py 14 single`, 24 s; `dx_store.cached_first_order(14)`, 36 s); the cache is not kept in git.
- Guards (if one fails, there is no value; the next rule says it knows these points):
  - Known when written, all passing: G1′ noise ≤ 0.1 u; G1″ |e11| ≤ 0.1 u; G3 depth ratio < 0.9; G4 |dq| at n = 10 ≤ 1e-8; G6
    |C16 − F(14; 10; D4)| ≤ u; G7 seed-11 noise ≤ 0.1 u; G9 the χ₀-only E_B reproduces EB-1's (DX-3's G9).
  - New: **G2′** |t₁₂| ≤ 1.5 × max(|t₁₀|, |t₁₁|) = 5.82e-7, with t₁₂ = C12 − C11 (the steps do not grow by more than half; that
    is what u_deg assumes); **G6′** |C12 − V| ≤ u; **G8′** |C12′ − C12| ≤ 0.1 u (C12's real input error); **G10** this solve
    reproduces DX-3's C11 and C11′ within 1e-12 relative; **G5** every store consistent (DX-3's checks, plus for the new stores:
    the same functions in the same order in all three, equal to ladder_basis(12) minus ladder_basis(11); energy and k strings
    equal to the n = 10 stores' and to the S(14) cache; χ₀'s elements equal EB's within 1e-12; Green's identity within 1e-6; the
    2 × 2 blocks equal the n = 10 store's).
- Reported, not part of the rule: C12's probe noise; E_B at n = 12 with χ₀ alone and with χ₀ and χ₁ (one degree beyond rule
  EB-2's check point, read against EB-2's V and u only).
- Then E_ii = −5E_B + D_B + X_B as in 8au (`eii_row.py` now takes D_B from DX-4 when DX-4 gives one), and claim P-119 is
  updated. X_B keeps 8bc's remark (its plain-ladder tail may be longer than its u).
- Closeness to anything published or to the lead is not a criterion; no comparison is made in this task until all my numbers are
  pushed. I will not change the rule after its points are in.

## 8bh. Rule XBC-3 for X_B with χ_s′ (run 27; `xb_sing.py`, `xbc_rule3.py`; pushed before any of its points)

Why: X_B, the recoil cross term of E_ii, was computed on the plain ladder (rule XBC-2): its steps +6.8e-6, +4.7e-6 (ratio 0.69),
C11 − V = +3.1e-6, u 2.0e-5. 8bc warned that a plain-ladder tail can be longer than its own last steps say (D_B's was, 8bf). The
fix is the one E_B needed: χ₀ = χ_s′[ψ] (kind 'sum') in the response, with a free coefficient. X_B = 2w⟨b_R|c⟩ uses the response c
to E_B's source b, so on EB-2's bordered space it needs one new element per ψ and rule: β_R = ⟨χ₀|δ_M H_B ψ⟩.

Code and tests:
- `xb_sing.beta_element(state, rule, which)`: ∫ w G_which y_s over both orderings, with G_RB = run_ebc.g_values 'RB' (the source
  the stored b_R use) and y_s of χ_s′, summed exactly as eb_sing.singular_elements sums β of χ₀ (`tests/test_r3c_xb_sing.py`,
  slow): with 'B' it equals eb_sing's β (1e-12); scaling ψ's coefficients leaves β_R unchanged; 'RC' gives another number; it
  converges with the rule.
- `xbc_rule3.BorderX.solve_x`: u = A⁻¹b, v = A⁻¹a, d = −(β₀ + aᵀu)/(α + aᵀv), X_B = 2w[b_Rᵀu + (b_Rᵀv + β_R)d], also the plain
  2w b_Rᵀu and the χ₀-only E_B (`tests/test_r3c_xbc_rule3.py`: equal to the dense float formula 2w b_R,eᵀA_e⁻¹b_e on a small ladder
  with made-up borders, 1e-9, also on a subset; the rule on made-up points).

**Rule XBC-3 for X_B of 2³S** (`xbc_rule3.py`). What I knew when I wrote it: every point of XBC-1, XBC-2, EB-1, EB-2, DX-3 and
the rule DX-4 (no DX-4 point); no X_B with χ₀ had been formed. The β_R elements (integrals only) were started after S(10), S(12),
S(16) were solved again (`solve_states.py`, the cache is not kept in git).
- F(m; n; Dk) = X_B with ψ = S(m) on run_ebc.ladder_basis(n, +1, Dk) plus χ₀; w = 2/3; b, a, α, β₀ from EB-2's stores, b_R from
  XBC-1's stores, β_R from `xb_sing.py` on the χ rule of the same pair (ladder4q30; ladder4q40 for the second pair). Noise: the
  larger shift under two probes (seed 3), relative 1e-13 on every input.
- Points: degree F(14; n; D4), n = 6 to 10; depth F(14; 10; Dk), k = 0 to 3; ψ F(10; 10; D4), F(12; 10; D4); quadrature
  Fq = F(14; 10; D4) on the second rule pair. Check points, in neither V nor u: C11 = F(14; 11; D4), C11′ (C11 on the second pair),
  C16 = F(16; 10; D4), and the base point with two seed-11 probes.
- V = F(14; 10; D4). u = u_deg + u_depth + u_ψ + |dq| + noise, with u_deg = 10 × max(|t₉|, |t₁₀|) (no ratio, as DX-4: with a
  bordered function the steps need not shrink steadily, 8bf), u_depth and u_ψ by xbc_rule1's formulas, noise the largest probe
  noise of the points used (degree, depth, ψ).
- Guards (if one fails, there is no value): G1′ noise ≤ 0.1 u; G2″ |t₁₁| ≤ 1.5 × max(|t₉|, |t₁₀|), t₁₁ = C11 − V; G3 depth ratio
  < 0.9; G4 |dq| ≤ 1e-8; G5 every store consistent (functions and energies of the EB and RB stores, the S(m) caches; β_B of
  xb_sing equals each EB store's β within 1e-12; the plain value reproduces every XBC-1 point within 1e-12 relative; the χ₀-only
  E_B reproduces EB-1's F(14; 10; D4) and C11 within 1e-12); G6 |C11 − V| ≤ u and |C16 − V| ≤ u; G7 seed-11 noise ≤ 0.1 u; G8
  |C11′ − C11| ≤ 0.1 u.
- Then E_ii = −5E_B + D_B + X_B (8au) takes X_B from XBC-3 when it gives a value, and claim P-119 is updated.
- Closeness to anything published or to the lead is not a criterion. I will not change the rule after its points are in.

## 8bi. Outcome of rule DX-4 (run 27): D_B = −0.002 855 865, u 4.3e-6; E_ii formed

Rule pushed in 1dd30ef (18:16:16 UTC). Stores of the 116 functions n = 12 adds (integrals only): first pair from 18:12:15 (eb
919 s, dx 192 s, db in two parts 823 s and 857 s, merged at 18:26:41 by `db_store.py --merge=2`, which checks that the parts'
2 × 2 blocks, energy and k strings agree and that the joined functions are the ladder's, in order; the part files were then
deleted), second pair from 18:14:47 (eb 1591 s, dx 1108 s, db 1546 s), with the β_R integrals of 8bh and the fast tests beside them
on four cores. Points (`dx_rule4.py points`, started 18:16:21, after the push): the exact matrices on the 729 functions (1446 s),
then the two solves; done at 18:42. Files: `out/dx_rule4_points.json`, `out/dx_rule4.json`, the six stores in `out/b_vectors/`.
Estimates, mα⁶ per unit m/M, the atom's level, weight 2/3 included.

**Outcome: a value. D_B = −0.002 855 865, u = 4.3e-6** (V = −0.002 855 864 748, u = 4.33e-6; an estimate). All twelve guards pass.

- The new check point: C12 = −0.002 855 543 771, so t₁₂ = C12 − C11 = +3.21e-7, the first step smaller than the one before
  (+3.56e-7, +3.88e-7, +3.21e-7); G2′'s limit was 5.82e-7. C12 lies 0.07 u from V (G6′).
- Its real input error: C12′ − C12 = +3.9e-9 (G8′ limit 4.3e-7). At n = 11 it was 4.9e-11: the bordered system is worse
  conditioned at n = 12 (C12's probe noise is 5.4e-4, against 5.8e-6 at n = 11), but the real errors of the inputs still move the
  point by only 1 per cent of 0.1 u.
- This solve reproduces DX-3's C11 and C11′ exactly (0.0, G10); every new store is consistent (G5): χ₀'s elements equal EB's to
  9e-16, Green's identity holds to 1.7e-7, the functions and strings match.
- u = 3.88e-6 (degree) + 7.6e-8 (depth) + 3.34e-7 (ψ) + 4.9e-11 (e11) + 3.9e-8 (noise). If the steps now fall geometrically at the
  last ratio (0.83), the tail beyond n = 12 is about 1.6e-6, and the limit about 1.9e-6 above V: inside u, at 0.44 u.
- Reported, not part of the rule: E_B at n = 12 with χ₀ alone is −0.018 721 585 9, a step of −2.79e-7 (0.61 times the n = 11
  step), 6.3e-7 above rule EB-2's E_B = −0.018 722 215 3 (u 3.2e-6). EB-2's extrapolation holds one more degree out. The coefficient
  of χ₁ keeps falling (0.052, 0.037, 0.025 at n = 10 to 12), that of χ₀ tends to 1 (1.010 at n = 12).

**E_ii(2³S) = 0.044 451 4, u = 4.1e-5** (mα⁶ per unit m/M, the atom's level; `eii_row.py`, `out/eii_eiii.json`): −5E_B = 0.093 611 077
(5u = 1.6e-5), D_B = −0.002 855 865 (DX-4, 4.3e-6), X_B = −0.046 303 790 (XBC-2, 2.0e-5). It lies 3.0e-4 below claim P-119's
0.044 752 5, outside that claim's interval (u 2.4e-4): P-119 is refuted by this value, and claim P-121 records it. The caveat of
8bc on X_B stands until rule XBC-3 (8bh) gives X_B with χ₀; X_B now carries half of E_ii's u. E_iii is unchanged.

## 8bj. Outcome of rule XBC-3 (run 27): X_B = −0.046 295 340, u 4.5e-6; E_ii formed again

Inputs. The β_R integrals of 8bh (`xb_sing.py`; S(10), S(12), S(14) on ladder4q30 and S(14) on ladder4q40 from 18:23:36 UTC, S(16)
from 18:44 after its solve) ran beside the DX-4 stores and the fast tests and had not finished by 18:53 (9 to 10.5 CPU minutes
each), when I stopped them and the point run (started 18:27, matrices first; it had read no β_R). Each `beta_element` call
evaluates ψ's partials twice per chunk (in eb_sing.ys_values and in run_ebc.g_values), and `main` called it twice: four passes over
8.9 million points (12.6 million on ladder4q40). `xb_sing.beta_pair` forms y_s, G_RB and G_B from one ops.psi_partials call per
chunk, in the same order of operations, so it gives the same two integrals bitwise (0.0 on a small state; test
`test_beta_pair_equals_beta_element`) at a quarter of the cost; `main` now uses it. This changes no definition of the rule. The
five integrals restarted at 18:54:14 (213 s to 336 s each), merged at 18:59:55 (`out/xb_beta_r.json`); the point run, restarted at
18:54:14, built the exact matrices (393 s) and finished its points at 19:01 (`out/xbc_rule3_points.json`, `out/xbc_rule3.json`).
Estimates, mα⁶ per unit m/M, the atom's level, weight 2/3 included.

**Outcome: a value. X_B = −0.046 295 340, u = 4.5e-6** (V = F(14; 10; D4) = −0.046 295 340 086, u = 4.48e-6). All nine guards pass.

| ψ = S(14), D4 | n = 6 | 7 | 8 | 9 | 10 (V) | 11 (C11, check) |
|---|---|---|---|---|---|---|
| X_B with χ₀ | −0.046 292 941 | −0.046 295 775 | −0.046 296 090 | −0.046 295 736 | −0.046 295 340 | −0.046 295 063 |
| X_B plain (= XBC-1's points) | −0.046 331 819 | −0.046 324 200 | −0.046 315 371 | −0.046 308 523 | −0.046 303 790 | −0.046 300 688 |

- Degree steps with χ₀: −2.83e-6, −3.1e-7, +3.5e-7, +4.0e-7; the unseen n = 11 step +2.8e-7 is smaller (G2″ limit 5.9e-7). The
  pattern is D_B's (8bf, 8bi): the steps turn sign and then shrink slowly, so the ratio-free degree part was the right choice.
- u = 3.96e-6 (degree) + 1.4e-7 (depth, ratio 0.25) + 3.4e-7 (ψ) + 4e-13 (dq) + 4.2e-8 (noise). C11′ − C11 = −5.9e-11 (G8);
  C16 − V = −1.3e-8; C11's probe noise 7.3e-6 (reported).
- G5: the plain value reproduces all 14 XBC-1 points (largest difference 2.2e-16 relative) and the χ₀-only E_B reproduces EB-1's
  points; β_B equals each EB store's β; every store and cache is consistent.
- With χ₀ the value moves by +8.4e-6 from XBC-2's −0.046 303 790 (u 2.0e-5), inside that interval: XBC-2's value was not wrong, only
  wider. The coefficient of χ₀ is 1.001 at n = 10.

**E_ii(2³S) = 0.044 459 9, u = 2.5e-5** (`eii_row.py`, `out/eii_eiii.json`): −5E_B = 0.093 611 077 (5u = 1.6e-5), D_B = −0.002 855 865
(DX-4, 4.3e-6), X_B = −0.046 295 340 (XBC-3, 4.5e-6). It replaces 8bi's intermediate 0.044 451 4 (which used XBC-2's X_B; the two
agree within their u). Claim P-121 records this value. It lies 2.9e-4 below the refuted P-119's 0.044 752 5. Now 64 per cent of
E_ii's u is −5E_B's. E_iii is unchanged.

## 8bk. Rule DD-2 for D_D with K_m[ψ] and K_m[φ₁] (run 28; `dd_sing.py`, `dd_sing_store.py`, `dd_rule2.py`; pushed before any of its points)

Why: rule DD-1 (8ba, 8bb) gave D_D on the plain ³Dᵉ basis, and its u is very likely too small: calibrated on the plain E_D
series, D_D lies near −0.000 80 to −0.000 81, 1.3 to 1.4 u below DD-1's −0.000 720 120 (dd_calib.py). D_B had the same weakness
and rules DX-3, DX-4 fixed it with the coalescence function in the derivative (8be to 8bi). For D_D, E_D's own space (rule ED-2)
has the family K_m[ψ] = {g_d χ_y[ψ], g_d χ_z[ψ]}, g_d = (1 + r/2)^-d, d = 1..m, and by 8bd the λ-derivative of
Σ_d c_d(λ) g_d χ[ψ_λ]/(1 − λ) needs g_d χ[φ₁] with the same dampings. So the response space is de.de_set(Ω) plus K_m[ψ] plus
K_m[φ₁], every coefficient free (4m border functions).

Code and tests (written 19:05 to 19:19 UTC; committed in 8af5100 before section 0's slip of this run):
- `dd_sing.chi_and_source` (ed_sing.chi_parts and run_ed.source_values from one evaluation of the state's partials; bitwise
  equal to both), `dd_sing.channels` ((H − E)F_k and (p₁·p₂ − k)F_k in channel form from one evaluation of the basis functions,
  each kind's formulas only on its own functions; bitwise equal to ed_sing.heff_channels and ed_sing.mp_channels),
  `dd_sing.cross_elements` (a and m of both families against every plain function by Green's identity, and b of both states,
  in one pass), `dd_sing.family_blocks` (α (H − E), μ (p₁·p₂ − k) and the overlap σ between all 4m family functions by
  ed_sing's gradient forms written as matrix products, and β[i, c] = ∫X_c : Q_D s_i). Tests (`tests/test_r3c_dd_sing.py`, slow,
  5 tests): for each state alone every element equals ed_sing's one-state function (a_beta_damped, mp_cross, run_ed.b_vector,
  alpha_family, mp_family) within 1e-12 relative; the mixed ψ–φ₁ blocks of α and μ equal the pairwise gradient forms
  (ed_sing.k_by_gradient, mp_density) within 1e-12; every element is linear in the second state (and the first state's
  elements are unchanged); a control with the e = 1 and e = 2 gradients swapped in one factor, or with the sign of the gradient
  flipped, misses μ by order 1. Timing on 200 000 points of ladder4q30: 2.1 s per plain function for the whole rule; 9 minutes
  for the family blocks at m = 8.
- `dd_sing_store.py` (`cross`, `family`, with parts and `merge-cross`, `merge-family`; every file carries the energy string,
  the k string, the function keys, the family and the rule's name).
- `dd_rule2.ExtDerivD.solve`: the bordered derivative by the Schur complement on the plain block (arb, 320 bits; u = A⁻¹b,
  V = A⁻¹a for all 4m border columns and every probe set in one factorization), for any subset J of the border:
  d = −(α_JJ + a_Jᵀ V_J)⁻¹(β₀,J + a_Jᵀu), c = u + V_J d, D = w[2(b₁ᵀc + β₁,Jᵀd) + cᵀKd c + 2Σ_j (m_jᵀc) d_j + dᵀμ_JJ d],
  E_D = w(bᵀc + β₀,Jᵀd). Tests (`tests/test_r3c_dd_rule2.py`, 7 tests): equal to the dense float formula on de_set(1) with
  made-up border elements for four subsets (1e-9), D equal to a central difference of w b(λ)ᵀA(λ)⁻¹b(λ) (1e-6), probe shifts
  small; the rule on made-up points gives a value with the parts below, and no value when the unseen check step grows, a
  reproduction misses, a store check fails, or the last m step grows.

Stores (integrals only, no solve; started at 19:15:38 UTC, before this rule was written; `dd_sing_store.py`, one BLAS thread
each, four at a time): S(14) cross on the 728 functions of de_set(11) in six parts and its family blocks in two parts
(ladder4q30); S(10) and S(12) cross on de_set(8) (330 functions, two parts each) and their family blocks (ladder4q30); S(10)
cross on de_set(6) and family blocks (ladder4q40). The caches of S(10), S(12), S(14) and their φ₁ were rebuilt at 19:06 to 19:09
(`solve_states.py`, `dx_store.cached_first_order`; not kept in git). jmax = 8 in every store.

**Rule DD-2 for D_D of 2³S** (`dd_rule2.py`). What I knew when I wrote it: every point of DD-1 and its diagnostic (8bb), every
point of ED-2 (5aj), of DX-3, DX-4 and XBC-3 (8bf, 8bi, 8bj: with a bordered function the degree steps turn sign and then
shrink slowly), and the timing above. No D_D with either family had been formed. (Section 0: after the code was written I saw
the lead's E_iv; the rule below is that code.)
- F(p; Ω; m) = D_D with ψ = S(p) on de_set(Ω, 5/2, 4/5) plus K_m[ψ] plus K_m[φ₁]; w = 1/3; A = (ES − H)π² and Kd = (K − kS)π²
  exact on the plain block (de.build_matrices, de.build_mp); b, b₁ and every border element from the dd_sing stores
  (ladder4q30; ladder4q40 for Fq); E the cache's energy string, k the stores' k string. Noise of a point: the largest shift
  under two probes (seed 3; relative 1e-13 on every input element, α and μ kept symmetric).
- Points: degree F(14; Ω; 8), Ω = 4 to 10; m direction F(14; 10; m), m = 5 to 8; ψ F(10; 8; 8), F(12; 8; 8), F(14; 8; 8);
  quadrature Fq = F(10; 6; 8) with every input on ladder4q40, against F(10; 6; 8). Check point, in neither V nor u:
  C11 = F(14; 11; 8) (728 functions).
- V = F(14; 10; 8) + T_ψ. u = u_deg + u_m + u_ψ + |dq| + noise, with
  - u_deg = 10 × max(|t₉|, |t₁₀|), t_Ω = F(14; Ω; 8) − F(14; Ω − 1; 8) (no ratio, as DX-4 and XBC-3);
  - u_m = 2 × max(|μ₇|, |μ₈|), μ_m = F(14; 10; m) − F(14; 10; m − 1) (ED-2's m part);
  - ψ: s₁ = F(12; 8; 8) − F(10; 8; 8), s₂ = F(14; 8; 8) − F(12; 8; 8), s_max = max(|s₁|, |s₂|); if s_max ≤ 0.1 u_deg, T_ψ = 0
    and u_ψ = 2 s_max; otherwise s₁, s₂ of one sign with r = s₂/s₁ < 0.9, T_ψ = s₂r/(1 − r), u_ψ = 2|s₂| + |T_ψ| (DD-1's);
  - dq = Fq − F(10; 6; 8);
  - noise: the largest of the points used (F(14; 8, 9, 10; 8), F(14; 10; 6, 7, 8), the three ψ points, Fq and F(10; 6; 8)).
- Guards (if one fails, there is no value; the next run writes a new rule and says it knows these points):
  - G1 noise ≤ 0.1 u;
  - G2′ |t₁₁| ≤ 1.5 × max(|t₉|, |t₁₀|), t₁₁ = C11 − F(14; 10; 8) (the steps do not grow by more than half);
  - G3 ψ as above;
  - G4 |dq| ≤ 0.1 u;
  - G5 every store consistent: energy, k and family strings equal in the cross and family stores and to the cache; b and b₁
    equal the DD-1 stores' (S(14) on de_set(11), S(10) and S(12) on de_set(10), shared functions) within 1e-13 norm-relative,
    with the same k and energy strings; K[ψ]'s a, β and α equal rule ED-2's stores (S(14): j ≤ 8 on degree ≤ 10; S(10), S(12)
    and S(10) on ladder4q40: j ≤ 7) within 1e-12 relative, and b equals theirs within 1e-13 norm-relative;
  - G6 |C11 − V| ≤ u;
  - G7 reproductions: E_D with K_8[ψ] alone reproduces rule ED-2's F(14; Ω; 8), Ω = 4 to 10, and on the plain block alone D_D and
    E_D reproduce rule DD-1's F(14; Ω), Ω = 4 to 11, each within 1e-12 plus the two points' probe noise;
  - G8 |μ₈| ≤ 1.5 × max(|μ₆|, |μ₇|).
- Then E_iv = −5E_D + D_D (8au; `eiv_row.py` takes DD-2's D_D when it gives a value), and claim P-120 is updated.
- Closeness to anything published or to the lead is not a criterion, and no comparison is made in this task until all my
  numbers are pushed. I will not change the rule after its points are in.

## 8bl. Run 28: rule DD-2's stores and points (written after the push of 8bk)

Stores (`dd_sing_store.py`, integrals only, one BLAS thread each), from 19:15:38 UTC: S(14) cross on de_set(11) in six parts
(840 to 880 s for the four kind-1 parts, 1170 s for the two kind-3 parts; merged at 19:49:36 by `merge-cross`, which checks that
the parts cover de_set(11) in order and carry the same strings), S(14) family blocks in two parts (865 s, 883 s; summed at
19:45:02); S(10) on de_set(6) by ladder4q40 (1148 s); S(12) family blocks (1225 s); S(12) cross part 0 of 2 (987 s); S(10)
family blocks (1122 s); S(12) cross part 1, S(10) cross parts 0 and 1 and S(10)'s ladder4q40 family blocks in two parts
(all five from 20:00, done by 20:17:31; merged at 20:16 to 20:17:46; the part files were then deleted). The single-process timing (2.1 s per function on the whole rule) did not hold with four to nine
processes on four cores: each ran two to three times slower (they share the memory bandwidth), and the fast test set ran beside
them for 17 minutes. At 19:36 the jobs not yet started were reordered, longest first, and at 20:00 the last five were started
together; no store's definition changed. `dd_rule2.py points` (from 19:21:14) built the exact S, H and K on the 728 functions of
de_set(11) in 1739 s and formed S(14)'s points (Ω = 4 to 11, all border subsets) in 88 s once its stores were merged, the other points by 20:17:49 (`out/dd_rule2_points.json`; `apply`: `out/dd_rule2.json`).
Estimates, mα⁶ per unit m/M, the atom's level, weight 1/3 included.

**Outcome: no value. G1 and G5 fail**; every other guard passes (G2′, G3, G4, G6, G7, G8).

| ψ = S(14), m = 8 | Ω = 4 | 5 | 6 | 7 | 8 | 9 | 10 (base) | 11 (C11, check) |
|---|---|---|---|---|---|---|---|---|
| D_D | −0.000 757 655 | −0.000 757 515 | −0.000 757 375 | −0.000 757 369 | −0.000 757 404 | −0.000 757 380 | −0.000 757 421 | −0.000 757 426 |
| step (1e-9) | | +140 | +140 | +6 | −35 | +24 | −41 | −4.6 |
| probe noise | 3.4e-8 | 6.6e-8 | 7.2e-9 | 2.6e-8 | 4.9e-8 | 9.7e-9 | 3.2e-7 | 2.0e-7 |

- G1 fails: the largest probe noise of the points used is 3.2e-7 (the base point), against 0.1 u = 7.6e-8. The rule's u (rejected)
  is 7.6e-7: degree 4.1e-7 (10 × |t₁₀|), m 2.5e-8 (m steps −6.4e-8, −1.3e-8, +1.1e-10 at Ω = 10), ψ 1.4e-8 (steps −6.9e-9,
  +5.7e-9, small), dq 5.4e-11, noise 3.2e-7. Rejected V = F(14; 10; 8) = −0.000 757 421 309. As for D_B at n = 11 and 12 (8bg, 8bi),
  the probe noise of the bordered system grows at the largest bases (here 32 border functions); it measures conditioning, and
  D_D's steps are now smaller than it.
- G5 fails, on the S(14) and S(12) stores only: b and b₁ against the DD-1 stores differ by 7.7e-11 and 3.3e-10 norm-relative for
  S(14) (5.2e-13 and 2.5e-12 for S(12); limit 1e-13), and K[ψ]'s a against ED-2's stores by 1.3e-10 relative for S(14) (1.5e-12
  for S(12); limit 1e-12). Everything else agrees: S(10)'s b, b₁, a, β and α to 1.5e-14 or better on both rules, β and α of
  S(14) and S(12) to 2e-13, every energy, k and family string exactly. My reading: the caches of S(14) and S(12) rebuilt in this
  run (`solve_states.py`) carry the same energy strings as before but eigenvectors that differ in the last digits that inverse
  iteration fixes, about 1e-10 relative for S(14); every element linear in ψ moves by that much. Not checked further in this run.
- Passing: G2′ t₁₁ = −4.6e-9 (limit 6.1e-8); G6 C11 − V = −4.6e-9; G4 dq = +5.4e-11; G3 ψ small; G8 |μ₈| = 1.1e-10; G7 the
  K_8[ψ]-only E_D reproduces rule ED-2's points and the plain D_D and E_D reproduce rule DD-1's points within their limits.
- E_iv is unchanged (`eiv_row.py` keeps DD-1's D_D; `out/eiv.json` rewritten, same values). Claim P-120 gets a note.

Reading (no value; nothing here is used as one): with both families the derivative moves by less than 3e-7 from Ω = 4 to 11, and
every point (the ψ and quadrature points too) lies within 3e-7 of −0.000 757 4. That is 3.7e-5 below DD-1's D_D, inside DD-1's
u (6.3e-5), and 4 to 5e-5 above the values 8bb's diagnostic implied (−0.000 80 to −0.000 81). So DD-1's interval was not too
small after all, and the diagnostic overestimated the plain basis's tail for D_D. (8bc's diagnostic for D_B was right; DX-4
confirmed it.) E_iv with such a D_D would be near 0.018 486 7.

What a rule DD-3 could use (for the next run to decide; it knows every DD-2 point): the noise part and G1 from the real input
error (every input on a second rule pair, as DX-4's C11′ and C12′; probe noise reported, not used), and G5 against stores made
from the same caches (or a recorded tolerance for rebuilt states, with the reason). The stores of this run can be reused: S(10),
S(12) and S(14) are rebuilt by `solve_states.py` with the same energy strings, and the next run's G5 has to say how it treats
them.

## 8bm. Rule DD-3 for D_D (run 29; written knowing every DD-2 point, pushed before its new points)

What I knew when I wrote it: every point of DD-2 and its outcome (8bl; `out/dd_rule2_points.json`, `out/dd_rule2.json`), every point
of DD-1, ED-2, DX-4 and XBC-3. In particular DD-2's probe noise: 3.2e-7 at its base point F(14; 10; 8), already 3e-8 to 7e-8 at
Ω = 4 and 5, and at Ω = 10 growing with the number of dampings (8.4e-9, 4.0e-8, 8.1e-8, 3.2e-7 for m = 5 to 8); its degree steps,
tens of 1e-9; and the store differences of states rebuilt in different runs, up to 3.3e-10 (8bl). Also, since run 28, the lead's
and a published E_iv (section 0): this check of E_iv is not blind.

Why a new rule: DD-2 failed on G1 and G5 only. G1 took the probe noise as the noise part. The probe (a random relative 1e-13 on every
input element) measures the conditioning of the bordered system, here of 32 nearly dependent family functions, not the inputs'
real error; DX-4 and XBC-3 (8bg, 8bh) use the real input error, measured on a second rule pair, and report the probe noise (5q).
For D_B at n = 12 the real input error was 1e5 times smaller than the probe noise. G5 compared stores built from caches rebuilt in
different runs with limits (1e-13, 1e-12) meant for stores of one cache; the rebuilt eigenvectors differ in their last digits.

**Rule DD-3 for D_D of 2³S** (`dd_rule3.py`, tests `tests/test_r3c_dd_rule3.py`).
- F(p; Ω; m) is DD-2's; its points are used as they stand.
- New points (not seen when this was written): F′(14; Ω; 8), Ω = 4 to 10 (every border subset), and F′(14; 10; m), m = 5 to 7.
  F′ is F with every S(14) input (b, b₁, a, m, α, μ, β) on ladder4q40, from stores made in this run (`dd_sing_store.py cross 14
  ladder4q40 10 0 10 8 i 3` and `family 14 ladder4q40 8 i 2`, integrals only, started at 20:25:45 UTC before this rule was
  written) from this run's S(14) and φ₁ caches (rebuilt at 20:24 and 20:25, the same energy and k strings as DD-2's stores), solved
  on the same exact matrices (de_set(10), 572 functions; `dd_rule3.py mats` from 20:28:52, saved in `cache/`, not kept in git).
- V = F(14; 10; 8) + T_ψ (T_ψ = 0: DD-2's ψ steps are small) = −0.000 757 421 309.
- u = u_deg + u_m + u_ψ + |dq| + e. The first four are DD-2's (4.09e-7, 2.51e-8, 1.38e-8, 5.4e-11; together 4.48e-7). e, the real
  input error, is the largest |F′ − F| over the S(14) points the parts read at Ω ≥ 8: F(14; 8, 9, 10; 8) and F(14; 10; 5, 6, 7).
  F′ − F holds the other rule's quadrature error, its own rounding and whatever this run's caches differ from run 28's.
  F(14; 8; 8) stands for the ψ points F(10; 8; 8), F(12; 8; 8) (the same basis and family, the same conditioning: probe noise
  4.7e-8 against 4.9e-8); dq is already a real-input-error measurement (S(10), Ω = 6). The probe noise is reported, not used.
- Guards (if one fails, there is no value; the next rule says it knows these points):
  - New: **G1″** e ≤ 0.1 u. **G5′** for the new stores: energy, k, family and quad strings equal to each other, to this run's cache
    and to DD-1's ladder4q40 store; the functions are de_set(10)'s, in order; b and b₁ equal DD-1's ladder4q40 store (the same rule,
    run 25's cache) within 1e-9 norm-relative. **G7′** the plain F′(14; 10) (no border) reproduces DD-1's ladder4q40 point
    Fq14_O10, D_D and E_D, within 1e-12 plus the points' probe noise.
  - **G5′ for DD-2's stores**, the treatment of rebuilt states stated now: DD-2's string checks as they were; their differences
    against stores of earlier caches (DD-1's b and b₁, ED-2's a, β, α and b) within 1e-9 instead of 1e-13 and 1e-12. Reason: 8bl
    measured up to 3.3e-10 for such pairs with identical energy and k strings, while a wrong state, function or order moves elements
    by orders of magnitude more; the effect on D_D of the last digits is in G7 (DD-1's and ED-2's points reproduced) and in e. With
    DD-2's numbers this passes.
  - Known when written, all passing: G2′ (DD-2's unseen check step), G3, G4 (|dq| ≤ 0.1 u), G6 (|C11 − V| ≤ u), G7, G8.
- What it cannot see: it adds no degree point. Its degree part is DD-2's (ten more steps of the present size), resting on DD-2's
  check point C11, which was unseen when DD-2 was written; de_set(12) (910 functions) does not fit this run.
- Then E_iv = −5E_D + D_D (8au; `eiv_row.py` takes DD-3's D_D when it gives a value, tested), recorded as a new claim if it does.
- Closeness to anything published or to the lead is not a criterion, and no comparison is made in this task until all my numbers
  are pushed. I will not change the rule after its points are in.

## 8bn. Outcome of rule DD-3 (run 29): D_D = −0.000 757 421, u 4.5e-7; E_iv formed

Rule pushed in 2dcb344 (20:30:44 UTC). Stores (`dd_sing_store.py`, integrals only, one BLAS thread each), from 20:25:45: S(14) cross on
de_set(10) by ladder4q40 in three parts (1476 s, 1472 s, 1487 s) and its family blocks in two parts (1005 s, 1006 s), from this
run's S(14) and φ₁ caches (rebuilt at 20:24 and 20:25: the same energy and k strings as every earlier store). The exact S, H, K
on de_set(10) (`dd_rule3.py mats`, 912 s, from 20:28:52; saved in `cache/`, not in git) ran beside them on four cores.
`dd_rule3.py points` (started 20:30:50, after the push) waited for the matrices and the stores, merged the parts by dd_sing_store's
checked merges at about 20:50:40 and formed every F′ point by 20:50:55. The part files were then deleted. Files:
`out/dd_rule3_points.json`, `out/dd_rule3.json`, `out/b_vectors/ddf_single_14_ladder4q40_{cross_de10_deg0to10,family}_j8.npz`.
Estimates, mα⁶ per unit m/M, the atom's level, weight 1/3 included.

**Outcome: a value. D_D = −0.000 757 421, u = 4.5e-7** (V = F(14; 10; 8) = −0.000 757 421 309, u = 4.48e-7; an estimate). All nine
guards pass.

| ψ = S(14), m = 8 | Ω = 4 | 5 | 6 | 7 | 8 | 9 | 10 (V) |
|---|---|---|---|---|---|---|---|
| F′ − F, D_D (1e-10) | −4.9 | −4.0 | −0.7 | +3.6 | +2.0 | +1.8 | +0.8 |
| F′ degree step (1e-9) | | +140.3 | +140.8 | +6.2 | −35.3 | +23.6 | −41.0 |

- The real input error is e = 2.0e-10 (at F(14; 8; 8); F(14; 9; 8) 1.8e-10, the base point 8.1e-11, the m points at Ω = 10 below
  6e-12). G1″'s limit was 0.1 u = 4.5e-8. The probe noise of the same points is about 1500 times larger (2.9e-7 for F′(14; 10; 8),
  3.2e-7 for F(14; 10; 8); reported, not used). As for D_B (8bi), the inputs' real errors are smooth and do not excite the
  near-dependent directions of the bordered system that a random probe excites.
- So the degree steps are not rounding noise: on the second rule they repeat within 5e-10 (+140.3, +140.8, +6.2, −35.3, +23.6, −41.0
  against DD-2's +140.2, +140.5, +5.8, −35.2, +23.6, −40.9, in 1e-9).
- u = 4.09e-7 (degree, 10 × |t₁₀|) + 2.51e-8 (m) + 1.38e-8 (ψ) + 5.4e-11 (dq) + 2.0e-10 (e). C11 − V = −4.6e-9 (G6).
- G5′: the new stores' b and b₁ differ from DD-1's ladder4q40 store (the same rule, run 25's cache) by 3.5e-11 and 1.2e-10
  norm-relative, under the 1e-9 limit for rebuilt states; DD-2's q30 pair had 7.7e-11 and 3.3e-10 against run 25's. So this run's
  caches differ from run 28's too, and e contains that difference. DD-2's measured differences (largest 3.3e-10) pass the same limit;
  every string check passes.
- G7′: the plain F′(14; 10) reproduces DD-1's ladder4q40 point Fq14_O10 to 4.4e-14 (D_D) and 1.2e-14 (E_D).

**E_iv(2³S) = 0.018 486 65, u = 1.7e-5** (`eiv_row.py`, `out/eiv.json`): −5E_D = 0.019 244 074 (ED-2, 5u = 1.67e-5), D_D = −0.000 757 421
(DD-3, 4.5e-7). 97 per cent of u is −5E_D's. It lies 3.7e-5 below claim P-120's 0.018 523 95, inside that claim's interval (u 8.0e-5):
DD-1's value was not wrong, only wider, and 8bb's diagnostic (D_D near −0.000 80 to −0.000 81) was wrong, as 8bl said. Claim P-122
records this value and replaces P-120. **Not blind**: the lead's and a published E_iv were seen in run 28 (section 0), after rule
DD-2's code was written; DD-3 adds only the second-rule stores and the rule above. Not compared with anything yet.

## 8bo. Plan for E_i (run 29; a reading, nothing computed)

Source: PYP16 = arXiv:1610.04060v1 (`herecoil.tex`, fetched again on 2026-12-17 at 20:55 UTC). Read in this run by line range only:
lines 683 to 722 (eq. labels `59` to `64`: H_A^M = H_R^M + {H_M − E_M, Q_M}, H_R's action on φ, δ_M H_R's action on φ, V, V^ij) and
864 to 877 (the final formula from `Ei` to `Eii`). No number was in these lines.

E_i = ⟨H_R G′(P²/2 − δ_M E)G′ H_R⟩ + 2⟨H_R G′[H_R − ⟨H_R⟩]G′ P²/2⟩ + 2⟨δ_M H_R G′ H_R⟩, G′ = 1/(E − H)′. As for E_ii to E_iv (8au),
the first two terms are the first-order change of ⟨H_R G′ H_R⟩ under H → H + λP²/2 (E → E + λδ_M E, φ → φ + λφ₁) at fixed H_R, and
the third, X_A, is the recoil part of the operator. What differs, and what the next runs must settle before any rule:
1. No dilation shortcut for the T share of P²/2 = T + p₁·p₂. H_B, H_C, H_D are of one degree (3), so their T share was −5E_X.
   H_R's expression `61` mixes degrees (−(E − V)²/2, the r·∇/r³ terms, ∇₁²∇₂²/4, p₁V^ij p₂) and holds E. Splitting
   ⟨H_R G′ H_R⟩ by degree would separate pieces whose divergences cancel only in the sum. So both shares go by the derivative
   route (the D_X formula of 8au with the matrix of P²/2 in place of p₁·p₂, and φ₁ = G′(P²/2 − δ_M E)φ; its T part is the
   generator of dilations, −(3 + r₁·∇₁ + r₂·∇₂)φ for the exact φ (already orthogonal to φ), a check on the solved φ₁).
2. The choice of 7c enters the second term's middle factor, H_R between G′H_Rφ and G′(P²/2)φ, neither an eigenstate. With the
   operator `59`, the {H − E, Q} part becomes first-order terms by (H − E)G′X φ = −(X − ⟨X⟩)φ; with the expression `61` it does
   not. 7c's plan stands: derive the difference in SymPy, compute both, say which the comparison uses and why. Whether ⟨χ|H_A|χ′⟩
   between two response functions is finite on the E′_A basis (near the nuclei G′H_Rφ is not smooth) must be checked first.
3. X_A = 2⟨δ_M H_R G′ H_R⟩ needs δ_M H_R φ from `62`: (E − V)(P²/2 − ⟨P²/2⟩)φ, the two 3Z/4 cross terms r₁·∇₂/r₁³ and r₂·∇₁/r₂³,
   and −Z p_a^i V^ij(r_a) P^j φ for a = 1, 2, with P = −(p₁ + p₂) [wrong, run 31: PYP16 has P = p₁ + p₂ for `47` to `64`; 8bu]. Derive its action on an S state in SymPy first (as
   `derive_eii.py` did for δ_M H_B), with controls that fail, then a source b_R on the E′_A response basis (as E′_A's b, in long
   double, with EA-5's checks).
4. Cost: rule EA-5's response basis (948 functions, deep pairs up to 655 360; 4q, 4r) is where E′_A converged. The derivative needs
   the exact matrices of T and p₁·p₂ on it, φ₁ on the same basis, and the conditioning guards of EA-5. Several runs.
Order: (1) SymPy for `62` on S states and for the 7c difference; (2) code and tests for the P²/2 derivative on the E′_A basis,
checked against a central difference and, for the T part, against the dilation of φ; (3) a trial, then a rule pushed before its
points; (4) X_A under its own rule. Then the mα⁶ recoil row (8af). The comparisons come last.

Run 29, after the plan: the first half of step (1). `derive_ei.py` (test `tests/test_r3c_derive_ei.py`) gives δ_M H_R f of `62` on an
S state f(r₁, r₂, r) in S form, from five identities proved in SymPy against the Cartesian derivatives (derive_pe's method):
(∇₁ + ∇₂)²f; r₁·∇₂f and r₂·∇₁f; and ∇_a^i[V^ij(r_a)(∇₁ + ∇₂)^j f] for a = 1, 2 (with P = −(p₁ + p₂) [wrong, run 31; 8bu], p_a^i V^ij P^j = ∇_a^i V^ij
(∇₁ + ∇₂)^j). Three controls fail (a factor 2 dropped, a sign flipped, V^ij's x^i x^j term dropped). The assembled `s_form` is linear
in the five pieces, so they prove it; a direct symbolic check of the sum ran over ten minutes and was dropped. Not used for any
number yet. Still to do in step (1): the 7c difference of the two readings of H_R.

## 8bp. Run 30: which H_R acts on G′(P²/2)φ in E_i's second term, settled in SymPy (`derive_ei_7c.py`; step (1) of 8bo finished)

Source: PYP16 v1 (`herecoil.tex`, fetched again on 2026-12-17 at 22:55 UTC); read in this run by line range only: 602 to 616
(eq. labels `47`, `48`), 660 to 725 (section "Elimination of singularities" to `64`) and 864 to 878 (`Ei`, `Eii`). No number
was in these lines.
- `59` gives Q_M = −(1/4)[Z/r₁ + Z/r₂ − 2/r − 3(m/M)(Z/r₁ + Z/r₂)], so Q is P06's and **Q_M has its own recoil part,
  δ_M Q = (3Z/4)(1/r₁ + 1/r₂)**. `48` gives δ_M H_A = −Z Σ_a p_a^i V^ij(r_a) P^j (the recoil Breit term, as 7b found; no other
  m/M term). With λ = m/M, K = P²/2, k = ⟨K⟩ = δ_M E: O = H_A − {H − E, Q} (the operator `59`), R = the expression `61`,
  dO = δ_M H_A − {K − k, Q} − {H − E, δ_M Q} (the derivative of the operator), D62 = the expression `62`, L₀ = (T + W)/2 + 2Q
  with T = −(∇₁² + ∇₂²)/2, W = E − V.
- `derive_ei_7c.py` proves, pointwise and for an arbitrary function f of the six coordinates (not only S states):
  (I) O f − R f = −L₀(H − E) f; (II) dO f − D62 f = −L₀(K − k) f − [2δ_M Q − (K − k)/2](H − E) f. Method: r₁, r₂, r as
  symbols with the chain rule; each coefficient of f's derivatives reduced modulo r_a² = x_a² + y_a² + z_a² to the zero
  polynomial (exact: 1, r₁, r₂, r and their products are independent over the rational functions). Three controls fail: L₀ with
  Q in place of 2Q; δ_M Q = 0 (Q_M without its recoil part); (II) without −L₀(K − k)f (the reading "`62` = dO φ"). The test also
  shows that the reduction is needed (∇₁²(1/r₁) = 0 only after it) and that the operators carry fourth derivatives.
  Tests `tests/test_r3c_derive_ei_7c.py` (7, 2 s).
- Consequence, with (H − E)φ = 0 and (H − E)φ₁ = −(K − k)φ: d/dλ(H_R^λ φ_λ) = dO φ + O φ₁ = **D62 φ + R φ₁**. So `62` as printed is
  the derivative of the expression `61` (dO φ differs from it by −L₀(K − k)φ, a function that is not zero), and the second and
  third terms of `Ei` add up to the derivative of H_R^M φ_M only if **the middle H_R of the second term is the expression `61`**
  acting on G′(P²/2)φ. That is my answer to the question in R3c's "Do", and it reverses run 16's reading (7c, now marked). With
  the operator `59` there instead, E_i would change by 2⟨H_R G′ L₀(P²/2 − δ_M E)φ⟩ (from (I) on φ₁). Both are to be computed,
  as 7c planned; the comparison will use `61`'s and report the other.
- Not covered: delta-function terms at the nuclei, which no pointwise identity sees. For the triplet, δ³(r) terms vanish; the
  nuclear ones are PYP16's own regularization, used as printed, as P06's `11` was for E′_A.
- Route for E_i that follows (step (2) of 8bo): E_i = d/dλ of ⟨h_λ|G′_λ|h_λ⟩ with h₀ = Rφ (E′_A's P06-form source, `p06form.py`)
  and h₁ = D62 φ + R φ₁ (D62 φ in S form from `derive_ei.py`; R φ₁ by `p06form.py` applied to φ₁). On the response basis with φ
  projected out through the border u (u_i = ⟨χ_i|φ⟩): with Ac + μu = b, uᵀc = 0, A = ES − H, the stationary value is bᵀc and
  its derivative is 2b₁ᵀc + cᵀ(K − kS)c − 2μ u₁ᵀc (b₁_i = ⟨χ_i|h₁⟩, u₁_i = ⟨χ_i|φ₁⟩, K the matrix of P²/2). The last term is
  the change of the projector, −2⟨H_R⟩⟨φ₁|G′H_R⟩ in the continuum (μ → ⟨H_R⟩): it is new beside D_B and D_D, whose intermediate
  states had another symmetry than φ. To be checked against a central difference before use.

## 8bq. Run 30: code for E_i's derivative (`ei_deriv.py`, `ei_source.py`), and trial EI-T1, what it is read for (pushed before its points; a diagnostic, no value)

- `ei_deriv.py`: the derivative of the bordered value g = bᵀc (Ac + μu = b, uᵀc = 0, A = ES − H, u = Sx) under H → H + λK:
  dg/dλ = 2b₁ᵀc + cᵀ(K − kS)c − 2μu₁ᵀc ("src", "res", "proj"; u₁ = Sx₁), with x₁, k from ψ's own block. Test
  (`tests/test_r3c_ei_deriv.py`, 5 tests): on made-up matrices with ψ on a leading block of 4 of 7, 5 of 9 and 8 of 8 functions it
  equals a Richardson central difference of g(λ) (ψ_λ re-solved) within 1.5e-11 relative; dropping any one of the three parts
  misses it by far more; x₁ and k equal the differences of the eigenvector and eigenvalue; μ = xᵀb when ψ is exact.
- `ei_source.py`: h₁ = D62 ψ + R ψ₁ at the quadrature points (D62 from derive_ei.py's S form with the distances as symbols;
  R ψ₁ by p06form on ψ₁ = x₁ with ψ's E and norm) and long-double b vectors by ea_p06c.b_vectors' integration. Tests
  (`tests/test_r3c_ei_source.py`, 4 tests): D62's S form equals derive_ei_7c's Cartesian transcription of `62` on a made-up
  triplet state at 12 random points within 3e-16 (largest value 0.27); k off by 0.01 misses by 5e-4; `state1_from` rebuilds a
  state's h bit for bit; with E′_A's h the b vector is ea_p06c.b_vectors' bit for bit.
- `ei_trial1.py` (trial EI-T1): ψ = S(m), response run_ea_sep.response_primitives(S(m), n, D4), quadrature ladder4; k and x₁ for
  P²/2 = T + p₁·p₂ by recoil4.responses (512 bits); b, b₁ (long double); exact S, H, T, p₁·p₂ on the response basis; g and
  dg/dλ in arb (320 bits); two noise probes (relative 1e-17 on every b_i and b₁_i, seed 6); g again by run_ea_sep's solve. A smoke
  run (S(4), n = 4, a coarse rule, output to /tmp) checked only the plumbing: g equal to run_ea_sep's within 2e-16 relative,
  xᵀSx₁ ~ 1e-24, the same E; its E_i parts were not printed or read.
- **Trial EI-T1, points** (all ψ single-pair, D4): T(8; 6), T(8; 8), T(10; 8) (S(10) solved again by solve_states.py).
- **Read for:** (i) plumbing: g equal to run_ea_sep's value within 1e-12 relative at every point; (ii) |xᵀSx₁| < 1e-20 and the
  same E; (iii) the probe noise of dg/dλ against dg/dλ (how conditioning acts on the derivative; E′_A's rule asked 1e-7 of g);
  (iv) the sizes of src, res and proj, and the steps of dg/dλ from n = 6 to 8 and from S(8) to S(10), against the steps of g
  (does the derivative converge like E′_A, or slower: this sets the basis family of the rule); (v) μ − ⟨ψ|h⟩ (ψ's defect in
  the response basis). **Not read for** any value of E_i; nothing is compared with a published or lead value. The rule comes
  after, written knowing these points.

## 8br. Run 30: the other reading's source (`ei_source.bl_vectors`), and trial EI-T1b, what it is read for (pushed before its point; a diagnostic, no value)

- X₅₉ = E_i(the operator `59` in the middle) − E_i(the expression `61`) = 2⟨H_R G′ L₀(P²/2 − δ_M E)φ⟩ = 2 b_Lᵀc (8bp), with
  b_L,i = ⟨χ_i|L₀ g⟩, g = (P²/2 − k)φ, L₀ = (T + E − V)/2 + 2Q. g behaves like 1/r_a at a nucleus (φ's cusp), so T g holds a
  delta term; `bl_vectors` takes T's part in hermitian form, −(1/4)∫(∇₁² + ∇₂²)χ_i g, which is exact because χ_i is in T's
  domain. `kphi_values` gives g from derive_ei's identity (1). Tests (`tests/test_r3c_ei_source_bl.py`, slow, 68 s): with g = ψ
  (S(3)) and five response functions (exponents up to 10), bl_vectors equals 2π²[T/2 + (E/2)S − V/2 + 2Q]x̂ from the exact S7
  elements within 1e-10 (1.3e-12 found; 2.7e-16 on a finer rule), and ∫χ_i(P²/2 − k)ψ equals 2π²(T + p₁·p₂ − kS)x̂ (mpol's
  exact p₁·p₂) within 1e-10 (7.8e-13 found); the wrong sign of the T part and k off by 1 per cent fail.
- `ei_trial1b.py` (trial EI-T1b): at EI-T1's point T(8; 8), b from its stored vector, b_L (ladder4, long double), the same
  bordered solve, X₅₉ = 2b_Lᵀc and two noise probes (relative 1e-17 on b and b_L, seed 6). A smoke run (after EI-T1's smoke run,
  coarse rule, /tmp) checked only that it runs and reproduces that run's g exactly; its X₅₉ was not printed or read.
- **Read for:** the size of X₅₉ beside EI-T1's dg/dλ at the same point and beside its noise: whether the choice of 7c can matter at
  the level of E_i's eventual u. **Not read for** a value of either reading; nothing is compared with anything.
- Cost, measured after EI-T1's points were started (23:11 UTC, three processes beside the fast test set on four cores): per chunk
  of 1500 points of ladder4 (3936 chunks over both orderings), h takes 0.07 s, D62 a little less, and the 339 basis functions in
  long double 0.29 s; ei_trial1.py makes b and b₁ in two serial passes, so a point takes about 50 minutes at this load (my first
  estimate, 4 hours, included the one-time SymPy setup of `p06form`). `ei_source.b_all` (written while the points ran; EI-T1 does
  not use it) makes b, b₁ and b_L in one pass per chunk, with the basis values once, over several processes, and builds the SymPy
  forms before the fork; it equals the three serial functions within 1e-15 relative (test in `tests/test_r3c_ei_source_bl.py`).
  For E′_A's union of 948 functions at ψ = S(14), one such pass is several CPU hours: a rule must say how it is split.
- `ei_trial1.py` now reuses a point's stored b, b₁ (out/b_vectors/ei_trial1_<m>_<n>_ladder4.npz) when the file exists and its
  primitives and k match (added at 23:33, after the points were started; the running processes do not use it). A smoke run
  resumed from its own vectors gives every field of the first, bit for bit. So vectors that finish after this run ends can be
  turned into points in minutes.

## 8bs. Run 30: cost of the stores a rule for E_i needs (measured on one chunk; no number of E_i)

At ψ = S(14) (solved again, the same energy string as before) on rule EA-5's union of 948 response functions (rebuilt as
run_ea_sep.response_primitives(S(14), 8, D4) plus the stored deep5/deg10 primitives; it matches the stored b's length), one
ladder4 chunk of 1500 points costs: h 0.19 s, h₁ 0.31 s, g 0.07 s; the basis values alone 0.55 s; values with Laplacians
(run_ea.basis_scalars) 2.2 s. Over 3936 chunks: **b₁ alone (E′_A's b is stored) about 0.94 CPU hours, about 15 minutes on four
cores**; b_L (X₅₉) with the Laplacians about 2.5 CPU hours, so on that basis it must be split over runs (b_all's chunk ranges) or
computed on a smaller response. `b_all` now has a values-only mode (with_bl=False, b and b₁ only) and chunk ranges (lo, hi) whose
vectors add up to the whole (tested in `tests/test_r3c_ei_source_bl.py`). Next: EI-T1's points (resumed from stored vectors where
they exist); EI-T1b; read both by 8bq and 8br; then rule EI-1, pushed before its stores.

## 8bt. Run 30: the points of trial EI-T1 that finished (read after 8bq was pushed; a diagnostic, no value)

**[Run 31: the src and dg/dλ columns below were made with the wrong sign of D62's recoil Breit term (8bu); g, k, x₁, b and the
conditioning of the solve are not affected. The points are recomputed with the corrected D62 in 8bv.]**

T(8; 6) finished at 23:50 UTC (2404 s, of which b and b₁ took 2369 s), T(8; 8) at 23:54 (2568 s); T(10; 8) did not finish in the
run and was stopped (its vectors were not written). Units: mα⁶ per unit m/M, as for E_ii and E_iv; ψ = S(8) at both points.

| read for (8bq) | T(8; 6), 289 functions | T(8; 8), 339 functions | step n 6 → 8 |
|---|---|---|---|
| (i) g (E′_A on this basis); its difference from run_ea_sep's solve | −17.189 203 624, 3.8e-13 rel. | −17.189 579 842, 2.0e-13 rel. | −3.76e-4 |
| (ii) xᵀSx₁ (T part, p₁·p₂ part); E | −4.2e-24, −4.4e-24; the same E within 6e-20 | the same | |
| (iii) dg/dλ; its probe noise | 341.299 242 03; 3.4e-11 (1.0e-13 rel.) | 341.301 776 59; 3.8e-11 (1.1e-13 rel.) | +2.53e-3 |
| (iv) src; res; proj | 326.310 248; 26.242 143; −11.253 149 | 326.312 440; 26.242 508; −11.253 171 | +2.19e-3; +3.6e-4; −2.2e-5 |
| (v) μ − ⟨ψ\|h⟩ | 1.5e-7 | 1.3e-7 | |

Reading: (i) and (ii) pass (plumbing within 1e-12 relative; ψ₁ orthogonal to ψ; k = ⟨P²/2⟩ = 2.182 671 487 for S(8)).
(iii) The derivative is well conditioned at this size: the probe noise is 1e-13 of its value. (iv) All three parts are large
(hundreds, tens, ten), so none can be dropped, and the projector part is new beside D_B and D_D; the n step is carried mostly by
the source part. Relative to their sizes the n steps are 7.4e-6 for dg/dλ and 2.2e-5 for g, so in this direction the derivative
converges at least as fast as E′_A, whose rule needed u = 2.2e-4 (1.3e-5 of g). (v) ψ's defect in the response basis is 1e-7.
Not read: the ψ direction (T(10; 8), next run) and EI-T1b's X₅₉. These are trial points on a small basis, not a value of E_i;
nothing is compared with anything (and E_i is not blind: breach 1 of run 1).

## 8bu. Run 31: a sign error in D62 (the recoil Breit term), found by a first-order check of b₁ against my own E^(4,1); corrected

- The check (`ei_first1.py`, new; reads stored vectors, solves nothing): F1 = x̂ᵀb₁ + x̂₁ᵀb = ⟨φ|D62 φ + R φ₁⟩ + ⟨φ₁|R φ⟩ is
  d/dλ⟨φ_λ|H_R^λ φ_λ⟩ = d/dλ⟨H_A^λ⟩_λ (the {H − E, Q} part has zero mean in an eigenstate), that is E^(4,1), the mα⁴ recoil
  coefficient of rule MR4-3 (8h). recoil4.py computes it by another code path: PPY17's δ_M H⁽⁴⁾ as −Z(R11 + R12) and the cross term
  with P²/2 from the bilinear form of H⁽⁴⁾, on the quadrature 'std'. F1 = E41 needs H_R^M φ_M of `61`, `62` to carry no delta terms
  at the nuclei to first order in m/M (what Q_M's recoil part is for), so the check tests that too. Expected agreement: ψ's cusp
  defect and the quadrature, about the 2e-6 by which x̂ᵀb misses E⁽⁴⁾ at S(8).
- Found, on run 30's stored vectors of T(8; 8) (ψ = S(8)): x̂ᵀb = −2.164 476 303, x̂₁ᵀb = 4.397 531, x̂ᵀb₁ = 29.502 289, so
  F1 = 33.899 821 against E41(8) = 0.089 202 645 (`out/r4_point_8_std.json`). F1 − E41 = 33.810 618, and 2|⟨δ_M H⁽⁴⁾⟩| at S(8) is
  33.810 663 (recoil4's dH4 = −16.905 332): the same within 4.5e-5. So D62's recoil Breit term had the wrong sign.
- Cause: PYP16 defines **P ≡ p₁ + p₂** for eqs. `47` to `64` (source line 600, the sentence before `47`; read in this run, the
  arXiv v1 source fetched again at 00:07 UTC). In `07` the recoil term is written with the nucleus's momentum P_I = −Σ_a p_a (line
  162); `48` writes it as −(Z/2)(m/M) Σ_a p_a^i(…)P^j with P = −P_I, the same operator. Runs 29 and 30 took P = −(p₁ + p₂) in `62`
  (derive_ei.py, derive_ei_7c.py), so −Z p_a^i V^ij(r_a) P^j f became −Z div_a f instead of **+Z div_a f**, with
  div_a = ∇_a^i[V^ij(r_a)(∇₁ + ∇₂)^j f]. derive_recoil_bc.py (run 16) read P_I = −P correctly for `48` to `50` (a control there
  rejects the other sign), and E_ii and E_iii take their recoil sources from that derivation, not from derive_ei.py, so this error
  does not reach them (their numbers were not re-checked in this run); nothing outside E_i used derive_ei.py.
- Fix: `derive_ei.dmhr` has +Z(div1 + div2) (its `p_sign=-1` gives the old form, as a control), and `derive_ei_7c.recoil` likewise.
  The identities (I), (II) and claim P-123 do not change: the recoil Breit term enters dO and D62 alike and cancels in (II). New
  test `test_recoil_term_reads_p_as_p1_plus_p2` (tests/test_r3c_derive_ei.py): the recoil part of dmhr equals
  −Z Σ_a p_a^i V^ij(r_a) P^j f built with sympy's I and P = p₁ + p₂, and not the same built with P = −(p₁ + p₂).
- What it changes: b₁ (every b₁ vector of run 30), so EI-T1's src and dg/dλ (8bt). Not g, k, x₁, b, the solve or its conditioning.
  EI-T1's three points are recomputed in 8bv with the corrected D62 (the T(8; 8) and T(8; 6) vector files replaced, T(10; 8) for
  the first time), and F1 is checked at each.
- From now on, **F1 = E41(m) within 1e-4** is a guard of any rule for E_i (the tolerance to be fixed in the rule, from 8bv's points).

## 8bv. Run 31: trial EI-T1 again, with the corrected D62 (read by 8bq; a diagnostic, no value)

Run with `ei_trial1.py <m> <n> parts=4` (b and b₁ by b_all's values-only pass over four processes; added this run). Two bugs of my
own on the way, both fixed before T(10; 8) was started again: (1) the parallel branch did not save its vectors, so T(8; 8)'s new
b₁ was lost and its F1 could not be formed; (2) the first-order solve read ψ's 40-digit vector at flint's default 53 bits. At S(8)
that is harmless (E_check equals E within 6e-20), but at S(14) it moved ⟨H⟩ by 3e-4 (found with `ei_store.py fo 14`, which now
reads at 512 bits and stops if E_check misses E by more than 1e-25; ei_trial1.py likewise).

| read for (8bq) | T(8; 8), 339 functions (ψ = S(8)) |
|---|---|
| (i) g; its difference from run_ea_sep's solve | −17.189 579 842 (as in run 30); 2.0e-13 relative |
| (ii) xᵀSx₁ (T part, p₁·p₂ part); E | −4.2e-24, −4.4e-24; E_check = E within 6e-20 |
| (iii) dg/dλ; its probe noise | **1.188 630 028**; 8.1e-12 (6.8e-12 relative) |
| (iv) src; res; proj | −13.800 707; 26.242 508; −11.253 171 (res and proj as in run 30; src was 326.312 with the wrong sign) |
| (v) μ − ⟨ψ\|h⟩ | 1.3e-7 |

Reading: the plumbing passes as before. dg/dλ is now a sum of three parts of sizes 14, 26 and 11 that cancel to 1.19, so its
relative precision is about 20 times worse than that of its parts; the probe noise is still small (8e-12). Not a value of E_i:
a trial point on a small basis, and nothing is compared with anything (E_i is not blind: breach 1 of run 1).

## 8bw. Rule EI-1 for E_i of 2³S (run 31; written knowing 8bv, pushed before any of its stores was read)

What I knew when I wrote it: trial EI-T1's T(8; 8) with the corrected D62 (8bv; T(10; 8), a point of this rule, was running and
had not been read), run 30's wrong-sign points (8bt), every point and the
outcome of rule EA-5 (4q, 4r: g on the same subsets), my E^(4,1) (MR4-3, 8h), and the lead's E_i (run 1's breach 1: E_i is not
blind). Of the stores below, only `ei_store.py fo 14` and `fo 12` (ψ's first-order change; their E checks pass) were run before
the push; no b₁ of the rule had been computed.

**Rule EI-1** (`ei_rule1.py`; tests `tests/test_r3c_ei_rule1.py`; solver `ei_bordered.py`, tests `tests/test_r3c_ei_bordered.py`;
stores `ei_store.py`). E_i = dg/dλ (8bo, 8bp; the middle H_R is the expression `61`, claim P-123), in mα⁶ per unit m/M, He(2³S)
alone (the He⁺(1s) part is taken at the row, 8aq).
- Method: ψ = S(14). D(m; n; Dk; c) = dg/dλ at ψ = S(14) on rule EA-5's subset F(m; n; Dk; c) of its 948-function union (4q), from
  one store of b and b₁ on ladder4 (`ei_store.py store 14 union`: b_all's values-only pass, so b is recomputed beside b₁ and checked
  against EA-5's stored b), with x₁ and k from `ei_store.py fo 14` (512 bits). Subset solves by `ei_bordered.EIBordered` (320-bit
  arb): dg/dλ = src + res + proj (8bq). Noise of a point: the larger shift under two probes (relative 1e-17 on every b_i and b₁_i,
  seed 6).
- Points (all new): the response series D(m; 8; D4), m = 8 to 13, ending at m* = 13 if D(13) passes G1, else at 12; the depth
  series D(m*; 8; Dk), k = 0 to 5 (computed at m = 12 and 13); the degree step dg = D(m*; 10; D4; 5) − D(m*; 8; D4); additivity
  X5 = [D(m*; 8; D4) − D(m*; 8; D0)] − [D(10; 8; D4) − D(10; 8; D0)]; the ψ direction on the response R(10; 8) + D4 of D(10; 8; D4):
  dg/dλ at ψ = S(10) (trial point T(10; 8), 8bv), at ψ = S(12) (`ei_store.py store 12 R10`, solved on response_primitives(S(12), 8,
  D4) restricted to that response) and at ψ = S(14) (= D(10; 8; D4)), s1 = D(S12) − D(S10), s2 = D(S14) − D(S12), r_ψ = s2/s1;
  quadrature dq = dg/dλ at T(8; 6) on ladder5 minus on ladder4 (`ei_trial1.py 8 6 parts=4 [ladder5]`); first order x̂ᵀb and
  F1 = x̂ᵀb₁ + x̂₁ᵀb on the whole union.
- Guards (if one fails there is no value, and the next rule says it knows these points):
  - G1 rounding: noise ≤ 1e-6 for every point used (D(13) only decides m*).
  - G2 first order: |x̂ᵀb − E⁽⁴⁾| ≤ 1e-5; **|F1 − E41(14)| ≤ 1e-4** with E41(14) = 0.089 185 213 (`out/r4_point_14_std.json`,
    MR4-3's base point; 8bu); the store's b within 1e-12 relative of EA-5's stored b, every component.
  - G3 one sign: the last three response steps have one sign, and so have d₃, d₄, d₅. (dg/dλ is not variational, so no monotony
    is asked; one sign is what the tails below assume.)
  - G4 depth: 0 < r_d < 0.9 and |r_d − r_d′| ≤ 0.05 (r_d = d₅/d₄, r_d′ = d₄/d₃).
  - G5 response: 0 < r′ < 1 and 0 < r < (m* − 1)/m* (r = t_m*/t_(m*−1), r′ the ratio before; a finite power-law tail).
  - G6 quadrature: |dq| ≤ 1e-5. G7 additivity: |X5| ≤ 5e-4. G8 ψ: s1, s2 of one sign and r_ψ < 0.9.
- Value and u (estimates), EA-5's formulas with dg/dλ in place of g: T_resp = the larger in size of the geometric tail t r/(1 − r)
  and the power-law tail; T_d = d₅ r_d/(1 − r_d); T_ψ = s2 r_ψ/(1 − r_ψ); **V = D(m*; 8; D5) + dg + T_resp + T_d + T_ψ**;
  **u = (2|t| + |T_resp|) + (2|d₅| + |T_d|) + (2|s2| + |T_ψ|) + 2|dg| + |dq| + |X5| + the largest noise of the points used.**
- Why these numbers: G1 from 8bv (at T(8; 8) the probe noise of dg/dλ is about 8 times g's; EA-5's g noise at m = 12 was 1.7e-8,
  so about 1.4e-7 is expected there, and 1e-6 stays far below any plausible u). G2's F1 tolerance from 8bu: with the corrected sign,
  run 30's vectors and recoil4's dH4 predict F1 − E41 ≈ −4.5e-5 at S(8), a prediction across two forms and two quadratures, not a
  measurement. G6 and G7 are EA-5's, scaled by ten for the cancellation in dg/dλ (three parts of 10 to 26 that sum to about 1, 8bv).
- Not part of the value: X₅₉ (the operator reading of 7c, excluded by P-123), reported later at EI-T1b's point; D(13) if it
  fails G1. Closeness to anything published or to the lead is not a criterion; E_i is not blind (breach 1), and its comparison will
  say so. I will not change the rule after its stores are read.
- Order of work: `fo 14`, `fo 12` (done), then the stores (`store 14 union` in chunk ranges and `merge`, `store 12 R10`, T(8; 6) on
  ladder4 and ladder5), then `ei_rule1.py points` and `apply`.
- Status at the end of run 31: `fo 14`, `fo 12` and `store 14 union` (two chunk ranges and `merge`) done, none of the store's numbers read; `store 12 R10` and T(8; 6) on ladder4 and ladder5 not done.

**8bv, continued: T(10; 8)** (ψ = S(10), 460 functions = the response R(10; 8) + D4 of rule EI-1's ψ direction; started at 00:23 UTC,
read at 00:39, after rule EI-1 was pushed at 00:26:46; b and b₁ in 868 s on four processes beside the fast tests).

| read for (8bq) | T(10; 8) | step from T(8; 8) |
|---|---|---|
| (i) g; its difference from run_ea_sep's solve | −17.189 625 910; 4.2e-10 (2.5e-11 relative) | −4.6e-5 |
| (ii) xᵀSx₁ (T part, p₁·p₂ part); E | 4.6e-150, 2.8e-150 (ψ's vector read at 512 bits); E_check = E | |
| (iii) dg/dλ; its probe noise | **1.189 340 658**; 1.1e-9 (9.6e-10 relative) | **+7.1e-4** |
| (iv) src; res; proj | −13.799 873; 26.242 516; −11.253 302 | +8.3e-4; +8e-6; −1.3e-4 |
| (v) μ − ⟨ψ\|h⟩ | 2.4e-8 | |
| first order (8bu): x̂ᵀb; **F1 against E41(10) = 0.089 187 902** | −2.164 477 558; **0.089 180 254, F1 − E41 = −7.6e-6** | |

Reading: **the corrected D62 passes the first-order check**: F1 equals my E^(4,1) at S(10) within 7.6e-6 (8bu's tolerance for
the rule is 1e-4; with the old sign the gap was 33.8). (i) misses 8bq's 1e-12: the two solves differ by 4.2e-10, the size of g's
own probe shifts at this basis (2.7e-10, 1.2e-10), so it is the conditioning of 460 functions, not the plumbing; 8bq's limit was
set at 339 functions and was too strict here. The probe noise of dg/dλ is 1.1e-9. **The step from S(8) to S(10), where ψ and the
response grow together, is +7.1e-4 for dg/dλ against −4.6e-5 for g**: relative to their sizes 6e-4 against 2.7e-6, so in this
direction the derivative converges far more slowly than E′_A. Rule EI-1's ψ and response directions measure that separately,
with tails. Not a value of E_i, and compared with nothing (E_i is not blind: breach 1 of run 1). T(8; 6) and EI-T1b are not run
yet (the CPU went to the fast tests at the end of the run).
Run 30's wrong-sign files `out/ei_trial1_8_6.json` and the vector files of T(8; 6) and T(8; 8) were removed (git keeps them), so
that rule EI-1's `points` cannot read run 30's T(8; 6) as its quadrature point Q4; T(8; 6) is to be recomputed on both quadratures.

## 8bx. Run 32: rule EI-1's last stores, its points and its outcome: no value (G2 fails)

- Before the points: the ψ caches S(8), S(10), S(12), S(14) were rebuilt at 01:12 UTC (`solve_states.py m single`; the cache is
  not kept between runs); their energy strings equal those of run 31's `ei_fo_12.json`, `ei_fo_14.json` and of the T(8; 8),
  T(10; 8) files. New in `ei_rule1.py`, pushed at 01:31 UTC before any of the rule's outputs was read (288a9ee): `trials`, which
  re-reads trial EI-T1's files (S10_R10, Q4, Q5) into the points file, so that a trial point finishing after the subset solves
  would not force them to be repeated (test `test_trials_rereads_the_trial_files`). It was not needed: Q5 finished first. The rule
  is unchanged.
- Stores and trial points, all on the four cores at once, so each took about twice as long as planned: `ei_store.py store 12 R10`
  (01:12 to 01:41, 1624 s); T(8; 6) on ladder4 (`ei_trial1.py 8 6 parts=4`, 01:14 to 01:37, 1360 s) and on ladder5
  (`... ladder5`, 01:37 to 02:13, 2105 s); `ei_rule1.py points` (01:41 to 02:13), then `apply` at 02:14 (`out/ei_rule1_points.json`,
  `out/ei_rule1.json`). No number of the rule was read before `apply`.

| point (rule EI-1, 8bw) | dg/dλ | probe noise |
|---|---|---|
| F8, F9, F10, F11, F12, F13 = D(m; 8; D4) | 1.189 261 526, 1.189 351 249, 1.189 423 694, 1.189 483 530, 1.189 533 458, 1.189 575 759 | 3.8e-12, 3.5e-11, 4.7e-10, 5.7e-9, 2.0e-7, **1.5e-5** |
| D(12; 8; Dk), k = 0, 1, 2, 3, 5 | 1.181 516 683, 1.187 518 847, 1.189 046 497, 1.189 434 951, 1.189 558 424 | 2.0e-7 each |
| D(13; 8; Dk), k = 0, 1, 2, 3, 5 | 1.181 567 450, 1.187 562 806, 1.189 089 163, 1.189 477 319, 1.189 600 710 | 1.5e-5 each |
| G12, G13 = D(m; 10; D4; 5) | 1.189 492 790, 1.189 533 598 | 2.0e-7, 1.5e-5 |
| F10_D0 | 1.181 388 616 | 4.7e-10 |
| ψ direction on R(10; 8) + D4: ψ = S(10) (T(10; 8)), S(12), S(14) (= F10) | 1.189 340 658, 1.189 405 663, 1.189 423 694 | 1.1e-9, 3.7e-10, 4.7e-10 |
| quadrature: T(8; 6) on ladder4, ladder5 | 1.192 125 818, 1.192 125 818 | 1.6e-11, 2.1e-12 |
| first order on the union: x̂ᵀb; F1 against E41(14) = 0.089 185 213 | −2.164 477 937; 0.089 184 618 | |
| the union store's b against EA-5's stored b, largest relative difference | **9.6e-11** | |

Outcome (`apply`): m* = 12 (F13's noise 1.5e-5 is above G1's 1e-6, so D(13) only decides m*, as the rule says). Guards: G1 passes;
**G2 fails**, on its third clause: the store's b is within 9.6e-11 of EA-5's stored b, not 1e-12 (its first two clauses pass:
x̂ᵀb − E⁽⁴⁾ = 5.3e-8, F1 − E41(14) = −6.0e-7); G3 to G8 pass (response steps t₉ to t₁₂ = 8.97e-5, 7.24e-5, 5.98e-5, 4.99e-5,
r = 0.834, r′ = 0.826; depth steps d₁ to d₅ = 6.0e-3, 1.5e-3, 3.9e-4, 9.9e-5, 2.5e-5, r_d = 0.2534, r_d′ = 0.2536; dg = −4.1e-5;
X5 = −1.8e-5; s1 = 6.5e-5, s2 = 1.8e-5, r_ψ = 0.28; dq = 1.0e-10). **So rule EI-1 gives no value of E_i.** The points lie near
1.1896; that is not a value, and it is compared with nothing (E_i is not blind: breach 1 of run 1).

A diagnostic after the outcome (outside any rule; `ei_g2c_diag.py`, run after `apply`): the 9.6e-11 is not a rebuilt
state. On ψ's own 680 components the store's b equals EA-5's within 1.6e-18 relative. The excess is on 76 of the 268 response
components (23 above 1e-11, none above 1e-10), all small: the largest is at [0, 7, 2, 10, 4/5], whose |b_i| is 6.3e-6 of the
largest |b|. Relative to the largest |b| the difference is 6.1e-16, the long-double rounding of two code paths (b_all's
values-only pass against p06form's b_vectors, which a test finds equal within 1e-15 relative on a small basis). A per-component
relative limit of 1e-12 was too strict for small components; the guard should have been norm-relative, or have measured the
effect of the difference on dg/dλ (as DD-3 measured its inputs' real error on a second grid). Rule DD-2 failed in run 28 for a
like reason (limits meant for one store applied to stores from two runs, 8bm); I did not carry that lesson to this guard.
What it means for the next rule: the probes (1e-17 relative on every component) are smaller than the difference between the two
code paths on these small components (up to 1e-10 relative), so the next rule should measure that input error directly, for
example by solving its points with EA-5's stored b in place of the store's and taking the change of dg/dλ. The slow response
direction (r = 0.83, a power law near m⁻² in the steps) will dominate u, as 8bv foresaw.
- Next: rule EI-2, written knowing every EI-1 point and this diagnostic, pushed before its new points; no new store is needed for
  the input-error check above (EA-5's b is stored). Then EI-T1b (X₅₉), the mα⁶ recoil row (8af), and the comparisons last.

## 8by. Rule EI-2 for E_i of 2³S (run 33; written knowing every EI-1 point and 8bx's diagnostic, pushed before its new points)

What I knew when I wrote it: every point and the outcome of rule EI-1 (8bx, `out/ei_rule1_points.json`), the diagnostic after it
(the union store's b differs from EA-5's by 6.1e-16 of the largest |b|, on small response components), everything EI-1 knew
(8bw), and the lead's E_i (run 1's breach 1: E_i is not blind). Before writing, I formed EI-1's value formula on its points by
hand from 8bx's table, ignoring the failed G2: about 1.1901 with u about 8e-4 (not a value; compared with nothing). So EI-2's
value is fixed by EI-1's points up to the input error below; what is new is the measurement of that error.

**Rule EI-2** (`ei_rule2.py`; tests `tests/test_r3c_ei_rule2.py`, 6; `ei_rule1.apply` gained two keyword options whose
defaults are EI-1's rule, tested). E_i = dg/dλ as in EI-1, in mα⁶ per unit m/M, He(2³S) alone.
- Points: all of EI-1's; m* = 12 (EI-1's F13 noise 1.5e-5 is above G1's 1e-6; known).
- New points, the input error of b and b₁: every union point that enters the value (F8 to F12; F12_Dk, k = 0, 1, 2, 3, 5; G12;
  F10_D0) and S12_R10, solved again by EI-1's subset solve with four columns: (b, b₁), which must repeat EI-1's value (G0); the
  swap (b_EA5, b₁): rule EA-5's stored b (p06form's `b_vectors`, the other code path; for S12_R10, EA-5's S(12) b on R10's
  components) in place of the store's b; and two b₁ probes (b, b₁ + e_s), e_s = 1e-15·max|b₁|·U(−1, 1) with seeds 7 and 8
  (b₁ has no second code path; 1e-15 of the largest, on every component, is above the 6.1e-16 measured for b, so the probes
  are on the large side). S10_R10 (its own b at ψ = S(10), no EA-5 counterpart), Q4 and Q5 are not re-solved; EI-1's probe
  noise stays the noise of every point.
- Input error: V_swap, V_7, V_8 = EI-1's value formula on EI-1's points with the re-solved points replaced by that column;
  **e_in = |V_swap − V| + max_s |V_s − V|** (the errors of b and b₁ are independent, so they add).
- Guards (if one fails there is no value): EI-1's G1 to G8 on EI-1's points (G1, G3 to G8 and G2's first two clauses are known
  to pass, 8bx), with **G2's third clause norm-relative**: max|b − b_EA5| ≤ 1e-14·max|b_EA5| on the union (8bx: 6.1e-16).
  New: **G2c**, the same for the S(12) store on R10's components, and ψ's own components within 1e-15 relative each, for both
  stores (8bx: 1.6e-18 on the union; the S(12) numbers are new); **G0**, every re-solve's first column within 1e-12 of EI-1's
  value (the rebuilt ψ caches and the stores are the ones EI-1 used); **G9, e_in ≤ u₁/4**, u₁ = EI-1's u formula.
- Value and u (estimates): **V = EI-1's formula on EI-1's points; u = u₁ + e_in.**
- Why these numbers: 1e-14 in G2c is a sanity bound on the inputs, 16 times the measured difference; the effect of that
  difference on E_i is measured by the swap, not bounded by the clause. G9: e_in enters u in full, so the guard asks only that
  rounding not be the main part of the budget; at a quarter, the truncation estimates (which G3 to G8 check) stay the main part.
  The b₁ probes stand in for a second code path, which would need a new store (about 25 minutes on four cores).
- If G9 fails: the m = 12 points are not usable with these long-double stores; the next rule would need stores with compensated
  summation, or m* = 11 with its own depth and degree points.
- Not part of the value: as EI-1 (X₅₉, reported at EI-T1b's point; D(13)). Closeness to anything published or to the lead is
  not a criterion; E_i is not blind (breach 1), and its comparison will say so. I will not change the rule after its new points
  are read.
- Order of work: push this rule; `ei_rule2.py points` (one build of the union's matrices, then the 13 re-solves on four
  processes; S12_R10 builds its own); then `ei_rule2.py apply`.

## 8bz. Run 33: rule EI-2's points and outcome: no value (G2c and G9 fail)

- Points: `ei_rule2.py points`, 02:37:02 to 02:40:02 UTC, after the push of 8by (b165268, 02:36:58): one build of the union's
  matrices (about 90 s), the 12 union re-solves on four processes (2.8 s at F8 to 19.5 s at G12), S12_R10 with its own build
  (61 s). Then `apply` (`out/ei_rule2_points.json`, `out/ei_rule2.json`). The fast tests ran beside them.
- Outcome: **no value: G2c and G9 fail.** G0 passes (largest difference 0.0: the rebuilt ψ caches and the stores are EI-1's).
- G2c, union: max|b − b_EA5| = 6.08e-16 of max|b_EA5|, ψ's components within 1.60e-18 (pass). **S(12): 8.0e-12 norm-relative,
  1.28e-11 on ψ's components (fail).** EA-5's S(12) b was committed in run 6 (6c50134), computed from that run's S(12) cache;
  agreeing only to 1.3e-11 on ψ's own components, it most likely belongs to a ψ rebuilt differently (as in run 28, 8bm), so this
  clause compared two states, not two code paths. My mistake: I did not look at where that file came from before using it.
- The swap (EA-5's b in place of the store's): the points move by 2.4e-14 (F8) to 3.3e-10 (G12), S12_R10 by 5.5e-13, and EI-1's
  value formula by **V_swap − V = −4.5e-8**. So b's real rounding is negligible here, 1000 times below G1's probe noise at m = 12.
- **The b₁ probes failed as a measurement**: moving every component of b₁ by up to 1e-15 of max|b₁| shifted the points by
  9e2 (F10_D0) to 5.3e7 (F12_D5), already 1.3e6 at F8; V_7 could not be formed (the tail formula failed) and V_8 = −1.7e6. A
  shift of 1e6 from a change of 1e-15 means the solution's coefficients are of order 1e20 relative to max|b₁|: the probe measured
  their size, not b₁'s rounding. The real rounding of b on its small components (up to 1e-10 of each, 8bx) moves the points by
  at most 3e-10. A probe must be relative to each component (as G1's) or, better, a second computation. My design error.
- EI-1's formula on EI-1's points (in `out/ei_rule2.json` under "EI-1 formula"; G1 to G8 pass there): V = 1.190 063 464,
  u₁ = 8.31e-4 (response 6.30e-4 with the power-law tail 5.30e-4 at q = 2.08; degree 8.1e-5; depth 5.8e-5; ψ 4.3e-5; additivity
  1.8e-5; noise 2.0e-7; quadrature 1e-10). Not a value: no rule has passed. Compared with nothing (E_i is not blind, breach 1).

## 8ca. Rule EI-3 for E_i of 2³S (run 33; written knowing every EI-1 and EI-2 point, pushed before any number of its new store was read)

What I knew when I wrote it: everything in 8bw to 8bz, including EI-1's formula on its points (V = 1.190 063 464, u₁ = 8.31e-4)
and the swap's −4.5e-8. Its new store, `ei_store.py store 14 union chunk=1000`, was started at 02:43:19 UTC, before this rule
was pushed; nothing of it is read before the push.

**Rule EI-3** (`ei_rule3.py`; tests `tests/test_r3c_ei_rule3.py`, 3; `ei_store.py` gained `chunk=C`). E_i = dg/dλ as in EI-1,
in mα⁶ per unit m/M, He(2³S) alone. It is EI-2 with b₁'s input error measured by a second computation, and without EI-2's S(12)
comparison.
- Second store: b′ and b₁′ on the union by the same values-only pass with 1000-point chunks instead of 1500 (other groupings
  of the long-double sums; `out/b_vectors/ei_store_14_union_ladder4_c1000.npz`).
- Calibration: D_swap = 6.08e-16 (8bz, the other code path), D_chunk = max|b′ − b|/max|b|; **κ = max(1, D_swap/D_chunk)**: if
  regrouping the sums moves b less than the other code path does, b₁'s regrouping difference is scaled up by that factor.
- New points: the 12 union points of the value re-solved with the columns (b, b₁) [G0], (b, b₁′), (b′, b₁), (b′, b₁′). V_b1, V_b,
  V_bb: EI-1's formula on EI-1's points with those replaced by that column; V_swap: the same with EI-2's swap column (union
  points only; S12_R10's swap is dropped with the S(12) comparison).
- **e_in = |V_swap − V| + κ(|V_b1 − V| + 2|dF10|)**, dF10 = F10's (b, b₁′) shift, standing for S12_R10 and S10_R10 (not re-solved;
  they sit on F10's response basis, and V moves by about 1.06 and 0.15 times a shift of them, through T_ψ). V_b, V_bb reported.
- Guards: EI-1's G1 to G8 with G2's third clause norm-relative (all known to pass, 8bz); G0 (1e-12); **G10**: max|b′ − b| ≤
  1e-14 max|b|, ψ's components of b′ within 1e-15 relative of b's, max|b₁′ − b₁| ≤ 1e-14 max|b₁|, and κ ≤ 100 (a regrouping
  that barely moves b would make the calibration meaningless); **G9: e_in ≤ u₁/4**.
- Value and u (estimates): **V = EI-1's formula on EI-1's points (1.190 063 464); u = u₁ + e_in.**
- If G9 or G10 fails: no value; the next rule would need stores with compensated sums, or m* = 11 with its own depth and degree
  points. Not part of the value, and the comparisons: as 8by. I will not change the rule after its store or points are read.
- Order of work: push; let the store finish; `ei_rule3.py points` (about 3 minutes); `ei_rule3.py apply`.

## 8cb. Run 33: rule EI-3's store, points and outcome: no value (G10 fails)

- Store: `ei_store.py store 14 union chunk=1000`, 02:43:19 to 02:58:21 UTC (901 s on four processes), started before EI-3 was
  pushed (c490fe2, 02:47:11) and read after. Points: `ei_rule3.py points` (about 100 s), then `apply` at about 03:01
  (`out/ei_rule3_points.json`, `out/ei_rule3.json`).
- Outcome: **no value: G10 fails.** G0 passes (difference 0.0); G9 passes (e_in = 3.6e-7 against u₁/4 = 2.1e-4).
- **The regrouped store is not the same integral to 1e-14**: b differs by 1.39e-12 of max|b|, ψ's components by up to 1.60e-9
  relative; b₁ by 8.6e-13 of max|b₁|, ψ's components 4.6e-11. That is 2300 times the difference from EA-5's code path (6.1e-16),
  which computed h on the same 1500-point chunks. So the stored integrals carry evaluation noise that depends on how the points
  are grouped, which EI-2's swap could not see, and G10's 1e-14 rested on a wrong premise (that regrouping changes only the
  long-double sums). Likely cause, not checked: parts of h and h₁ are evaluated in double precision by vectorized functions
  whose last bits depend on where a point falls in the array, and the sums cancel strongly for some components.
- Its effect is small: (b, b₁′) moves F12 by −2.2e-9 and G12 by −1.5e-9; (b′, b₁) by +4.0e-10, +5.6e-10; both by −3.6e-10,
  +4.3e-10. EI-1's formula: V_b1 − V = −3.1e-7, V_b − V = +6.7e-8, V_bb − V = −6.4e-8; κ = 1; e_in = 3.6e-7, about 2300 times
  below u₁. Not a value (G10 failed); compared with nothing.
- EI-2's S(12) difference, looked at after its outcome: on ψ's 286 components of R10 it runs from −1.0e-12 to +1.3e-11
  relative (mean 1.5e-12), not a common factor. With 8cb's noise in view, it may be a rebuilt state or the same kind of
  evaluation noise; not settled.

## 8cc. Rule EI-4 for E_i of 2³S (run 33; written knowing every EI-1, EI-2 and EI-3 point, pushed before any number of its new store was read)

What I knew when I wrote it: everything in 8bw to 8cb, including EI-1's formula on its points (V = 1.190 063 464,
u₁ = 8.31e-4) and EI-3's regrouping (its e_in by EI-3's formula, 3.6e-7). Its new store, `ei_store.py store 14 union
chunk=1250`, was started at 03:01:46 UTC, before this rule was pushed; nothing of it is read before the push.

**Rule EI-4** (`ei_rule4.py`; tests `tests/test_r3c_ei_rule4.py`, 2; `ei_rule3.points` gained `chunk` and file-name options,
defaults EI-3's). E_i = dg/dλ as in EI-1, in mα⁶ per unit m/M, He(2³S) alone.
- The stores' evaluation noise is measured by two regroupings: EI-3's (1000-point chunks; known) and a new one (1250-point
  chunks; unseen). For each, the 12 union points of the value are re-solved with the columns (b, b₁) [G0], (b, b₁′), (b′, b₁),
  (b′, b₁′); e_r = the largest change of EI-1's formula over the three columns + 2 × the largest change of F10 (standing for
  the ψ-direction points, as in EI-3).
- **e_in = |V_swap − V| + max_r e_r** (V_swap from EI-2's swap column, union points). The difference of two noisy stores is
  about √2 times the noise of one, so e_r is on the large side.
- Guards: EI-1's G1 to G8 with G2's third clause norm-relative (known to pass); G0 (1e-12); **G10 for each regrouped store,
  from EI-3's measurement with room**: max|b′ − b| ≤ 1e-11·max|b| (EI-3: 1.4e-12), ψ's components of b′ within 1e-8 relative
  (1.6e-9), max|b₁′ − b₁| ≤ 1e-11·max|b₁| (8.6e-13); **G9: e_in ≤ u₁/4**.
- Value and u (estimates): **V = EI-1's formula on EI-1's points (1.190 063 464); u = u₁ + e_in.**
- What can still fail: the new regrouping (G10, G9). If it does, no value; the next step is to find the noise's source in h and
  h₁ and remove it. Not part of the value, and the comparisons: as 8by. I will not change the rule after its store or points
  are read.
- Order of work: push; let the store finish; `ei_rule4.py points` (about 100 s); `ei_rule4.py apply`.

## 8cd. Run 33: rule EI-4's store, points and outcome: E_i = 1.190 063 5, u 8.3e-4

- Store: `ei_store.py store 14 union chunk=1250`, 03:01:46 to 03:15:35 UTC (829 s on four processes), started before EI-4 was
  pushed (b7bbfd7, 03:03:19) and read after. Points: `ei_rule4.py points` (to 03:18:37), then `apply` (`out/ei_rule4_points.json`,
  `out/ei_rule4.json`).
- Outcome: **a value. All guards pass.** G0: difference 0.0. G10: the 1250-chunk store differs from the first by 5.3e-12 of
  max|b| (ψ's components up to 1.7e-9 relative) and 5.3e-12 of max|b₁| (ψ's components 3.8e-11), inside 1e-11 and 1e-8; the
  1000-chunk store's numbers are 8cb's. G9: e_in = 3.6e-7 against u₁/4 = 2.1e-4. G1 to G8: 8bz.
- Input error: e_r = 3.1e-7 (1000-point chunks) and 1.1e-7 (1250); the swap's change −4.5e-8; e_in = 3.6e-7. The re-solved
  points move by at most 2.2e-9 (F12 with b₁′ of the 1000 store) and 1.3e-9 (G12, both vectors of the 1250 store).
- **E_i(2³S) = 1.190 063 46, u = 8.32e-4, in mα⁶ per unit m/M** (He(2³S) alone; the He⁺(1s) part is taken at the row, 8aq).
  u = response 6.30e-4 (2|t₁₂| + the power-law tail 5.30e-4 at q = 2.08, the larger of the two tails) + degree 8.1e-5 + depth
  5.8e-5 + ψ 4.3e-5 + additivity 1.8e-5 + input error 3.6e-7 + probe noise 2.0e-7 + quadrature 1e-10. Estimates.
- Reading: 76 per cent of u is the response direction's tail. Its steps fall like m⁻² (t₉ to t₁₂ = 9.0e-5, 7.2e-5, 6.0e-5,
  5.0e-5), slowly because dg/dλ is linear in the response's error, not quadratic like g (8bv); a larger response basis or a
  form whose error is quadratic would shrink it. The stored integrals' rounding, the subject of EI-2 to EI-4, is 2300 times
  below u.
- A diagnostic after EI-3, before this outcome (outside any rule): on the first 3000 points of ladder4, p06form's h is computed
  in double precision, reaches 1.7e32 in size, and its values do not depend on the grouping; so the regrouping noise comes from
  the long-double sums, whose terms must cancel strongly. Its source is not removed; EI-4 measures its effect.
- Not compared with anything. **Not blind**: the lead's E_i was seen in run 1 (breach 1); the comparison will say so. Recorded
  as claim P-124 (derived).
- Next: trial EI-T1b (X₅₉, the other reading's term, 8br), then the mα⁶ recoil row (8af) from E_i to E_vii and the He⁺(1s)
  parts; the comparisons last, with E_i and E_iv marked not blind.

## 8ce. Run 34: trial EI-T1b moved to T(10; 8), and b_L split over processes (pushed before its point; a diagnostic, no value)

- 8br fixed EI-T1b at EI-T1's point T(8; 8). That point's vectors no longer exist: run 30's (with the wrong-sign b₁) were removed
  in run 31, and run 31's recomputation did not save them (bug 1 of 8bv). Making b there again costs about as much as b_L itself,
  so EI-T1b runs at EI-T1's T(10; 8) instead: ψ = S(10) (cache rebuilt this run with `solve_states.py 10 single`; its energy string
  equals the E of `out/ei_trial1_10_8.json`), the 460 response functions, b and k from `out/b_vectors/ei_trial1_10_8_ladder4.npz`.
  Everything else as 8br fixes it: b_L by `ei_source.bl_vectors` (g = kphi_values, ladder4, long double), the same bordered solve
  at 320 bits, X₅₉ = 2b_Lᵀc, two noise probes (relative 1e-17 on every b_i and b_L,i, seed 6).
- New code: `bl_vectors(..., parts=K)` splits the chunk ranges over K processes (fork; g's function is inherited, not pickled).
  Test (`tests/test_r3c_ei_source_bl.py`): three processes give the serial vector within 1e-15 relative; two ranges add up to the
  whole; leaving one middle chunk out changes it by more than 1e-3. The default, parts = 1, is the serial pass, unchanged.
  `ei_trial1b.py <m> <n> parts=K` passes it on and records it.
- Plumbing check built in: the point's g must equal T(10; 8)'s g in `out/ei_trial1_10_8.json` (the same b, the same solve).
- **Read for** (as 8br): the size of X₅₉ beside T(10; 8)'s dg/dλ (1.189 341, 8bv) and beside its probe noise, and now also beside
  E_i's u (8.3e-4, rule EI-4, 8cd): whether the choice of 7c could matter at the level of u. **Not read for** a value of either
  reading: one small basis, so X₅₉'s own convergence is not measured. Nothing is compared with anything (E_i is not blind:
  breach 1 of run 1).
- Cost, estimated from 8bs: 460 functions with Laplacians, about 1.1 s per chunk and process, 3936 chunks: about 70 CPU minutes,
  about 20 minutes on four cores. If it does not finish in this run, it is stopped and nothing of it is read.

## 8cf. Run 34: how the mα⁶ recoil row is formed (fixed and pushed before it is formed; nothing computed)

`m6r_row.py` (tests `tests/test_r3c_m6r_row.py`, made-up inputs only), from my own rules' output files; it reads no published
or lead value.
- **The row:** He(2³S) minus He⁺(1s), PYP16's α⁶m²/M correction E_i + ... + E_vii, in units of mα⁶ per unit m/M: the row of
  8c item 5 (PYP21's sixth table, column (m/M)¹), with the sign convention of my mα⁵ recoil row (8ae).
- **The atom's parts** (each must carry a value; the script refuses one without): E_i by rule EI-4 (P-124, `out/ei_rule4.json`),
  E_ii and E_iii (P-121, P-118, `out/eii_eiii.json`), E_iv (P-122, `out/eiv.json`), E_v by rule EV-2 (P-116), E_vi by rule
  EVI-3 (P-117), E_vii (P-115, `out/e7_row.json`). E_i is taken with the middle H_R the expression `61` (P-123); trial EI-T1b's
  X₅₉ (8ce, the other reading) does not enter.
- **The He⁺(1s) part of each of the seven parts** (asked by R3's lead in run 20): for E_i to E_vi the paper defines only their
  sum for the ion, Z⁶ D31(n = 1) = 0 (PYP16's hydrogen limit, eq. label `D31`); it is **taken from the paper's derivation** and
  checked against the Dirac formula in SymPy (`derive_ion6.py`, 8aq), not computed from one-electron forms of the six helium
  operators (R3d's item 2 plans that refinement). So E_i to E_vi enter with their atom values, and no one of them has an ion
  value of its own. For E_vii the ion part is **computed** exactly (`e7_row.py`, 8ah), and equals the m/M-linear part of CODATA
  2006's hydrogen terms; the script checks that its E_vii row equals 8ah's within 1e-9.
- **u:** the seven u added linearly (an upper bound for any correlation among the parts). Written with each part's share of u.
- Also written, labelled and **not a value**: the row with c₈ and c₉ as printed (8ah's alternative, a factor π smaller; 7a).
- **Not blind:** in run 1 I saw the lead's mα⁶ recoil row and its E_i (breach 1); E_iv (run 28) and E_vii (breaches 7 and 10)
  are not blind either, and E_v, E_vi not as to their relative size (breach 8). Nothing is compared with anything here.

## 8cg. Run 34: the mα⁶ recoil row (formed by 8cf)

`out/m6r_row.json` (`m6r_row.py`), formed at 03:28 UTC, after 8cf, the script and its tests were pushed (a90dc04, 03:27:44 UTC).
One plumbing fix first: `e7_row.json` stores its numbers as decimal strings, so the first call stopped with a type error before
it printed anything; `load` now converts every number with float, and the test's made-up E_vii file uses strings, as stored
(5 tests pass). The formula is unchanged. Units mα⁶ per unit m/M; estimates.
- **The row He(2³S) minus He⁺(1s) = −13.994 759, u = 8.9e-4** (−13.994 759 29, u = 8.851e-4).
- Parts: E_i + ... + E_vi of the atom = 0.148 196 (u 8.8e-4), within which E_v + E_vi = −1.102 373; the ion's part of those six
  is 0 (exact, D31); the E_vii row is −14.142 955 (u 3.8e-6) = E_vii(2³S) −400.897 804 minus E_vii(He⁺ 1s) −386.754 849, equal to
  8ah's row (the script's check).
- Shares of u: E_i 94.0 per cent (its response direction's power-law tail, 8cd), E_ii 2.8, E_iv 1.9, E_iii 0.5, E_vii 0.4,
  E_vi 0.3, E_v 0.1. A larger response basis for E_i is the one way to shrink u.
- Alternative, **not a value** (c₈ and c₉ as printed, 8ah): −11.718 958.
- Reading: the row is the E_vii row plus a small remainder (+0.148), which is E_i's 1.19 against the near cancellation of E_v and
  E_vi (−1.10). Not compared with anything. **Not blind** (8cf: in run 1 I saw the lead's row). Recorded as claim P-125 (derived).

## 8ch. Run 34: plan for the comparisons (a reading; nothing compared, no reference value opened)

With P-125 pushed, every number the "Do" list asks of me has a value (trial EI-T1b, 8ce, is a diagnostic, not a compared
number). What the comparisons need, in this order, each step pushed before the next opens anything new:
1. **My column, fixed first.** A script collects every value of mine with its u, units and row convention (He(2³S) minus
   He⁺(1s), or the atom alone) from my rules' output files, with its claim: the infinite-mass mα⁶ terms in P06's Table II layout
   and E⁽⁴⁾ (P-110, `m6_total.py`), ln k₀ and the mα⁵ row (P-110), ε₁ and ε₂ (P-112), E^(4,1) (P-113), the mα⁵ recoil row and
   ln(k₀)_M (P-114), E_i to E_vii and the mα⁶ recoil row (P-115 to P-118, P-121, P-122, P-124, P-125). Committed before any
   lead or published value is opened.
2. **Blindness per term**, written into that column from section 0's breach list (for example: breach 1, E_i and the mα⁶
   recoil row; breach 3, the lead's mα⁶ total, mα⁵ total, ln k₀ and two recoil rows; breach 8, E_v and E_vi; run 28, E_iv;
   breaches 7 and 10, E_vii), read in full before the table is made, not from memory.
3. **Published values beyond P06 Table II** (T-003 is checked): re-transcribe blind, from the arXiv LaTeX sources (versions
   recorded), every published value R3 compares with (the mα⁵ terms, the recoil rows of PYP21's sixth table, any ε's), commit,
   and only then open the lead's transcriptions and compare the two by script, as for P06 (S4, T-003).
4. **Units and conventions** by script only (MHz or mαⁿ, m/M or μ/M, sign of the row), with every constant cited.
5. **The table** (`compare_r3c.py`), PREREGISTRATION.md section 2's rule per term and per total: agree if |ours − ref| ≤ U,
   U = u(ours) + u(ref); disagree only if > 3U; in between, refine and claim nothing. Against the lead's claimed values and
   against the published ones, each row with its blindness status; then the "Checked by" cells of R3's claims, and a journal
   entry saying which claims can move to `reproduced` and which cannot (not blind, or in between), and why.
- **Step 1 done (run 34, 03:32 UTC):** `checker_column.py` writes `out/checker_column.json`, 29 terms with value, u, units, row
  convention, claim and source file, from my own output files only (tests `tests/test_r3c_checker_column.py`, 3, made-up files).
  Its `blind` field stays empty until step 2. Every value equals the one its claim states. No reference value was opened.
- **Step 2 done (run 34, 03:34 UTC):** section 0 read in full (runs 1 to 33), and each term's blindness written into
  `checker_column.BLIND` as two statements, the lead's value and the published value, with the breach that decides it. Blind to
  the lead: E_Q, E_B, E_C, E_D, E_R1, E_R2, the subtotal, E⁽⁴⁾ and ln(k₀)_M; E′_A blind to the lead's number but not its verdict.
  Not blind to the lead: the mα⁶ total, ln k₀, the mα⁵ row, every recoil row (breaches 3 to 6 name "the two recoil rows" without
  saying which, so all are marked), E_i, E_ii, E_iii, E_iv, E_vii, and E_v, E_vi as to size. Published values seen: P06's Table II
  (run 1), PPY17's α⁵ rows (run 15), ln k₀ in my memory (run 15), PYP16's E_iii (breach 7), E_iv (run 28) and E_vii (breach 10);
  PYP21's sixth table only as signs and digit counts (run 18). The comparison table must carry these two columns as written.

## 8ci. Run 34: the point of trial EI-T1b (read by 8ce; a diagnostic, no value)

`ei_trial1b.py 10 8 parts=4`, started at 03:25:51 UTC (after 8ce was pushed at 03:25:51, d306c50), beside the fast test set:
b_L 1360 s, total 1407 s. Output `out/ei_trial1b_10_8.json`, b_L in `out/b_vectors/ei_trial1b_10_8_ladder4.npz`.

| read for (8ce) | T(10; 8), 460 functions (ψ = S(10)) |
|---|---|
| plumbing: g against T(10; 8)'s g (`out/ei_trial1_10_8.json`) | equal (difference 0.0) |
| X₅₉ = 2b_Lᵀc | **959.552 940** |
| its probe noise (relative 1e-17 on b and b_L, seed 6) | 3.0e-8 (3e-11 relative) |
| X₅₉ beside dg/dλ at T(10; 8) (1.189 341, 8bv) | 807 times larger |
| X₅₉ beside E_i's u (8.3e-4, rule EI-4) | about 1.2 × 10⁶ times larger |

Reading: the choice of 7c is not a fine point. Taking the operator `59` in place of the expression `61` in the middle of E_i's
second term would change E_i on this basis by about 960 mα⁶ per unit m/M, against E_i ≈ 1.19 and a whole recoil row of −14.
Whether X₅₉ converges at all as the basis grows is not measured (one point); its size suggests that the operator reading picks
up the steep response functions near the nuclei, where b_L's T part, −(1/4)∫(∇₁² + ∇₂²)χ_i g with g ∼ 1/r_a, is largest. Claim
P-123's proof (8bp) already fixes the reading as `61`, which my E_i uses; this point only shows that the other reading cannot
hide inside any u. Not a value of either reading; nothing is compared with anything (E_i is not blind: breach 1 of run 1).
- **Correction to step 3 (run 34, 03:54 UTC), after reading the entries of setup tasks S3, S3b and S4 in TASKS.md and
  `helium/targets/SOURCES.md` part (b):** step 3 was wrong to plan a new blind re-transcription of the published lower-order values.
  S3 transcribed every S2 (b) value (PYP21's sixth table `tab:5` in MHz with its constants, PPY17 Table 1, K19 Tables 1 and 2,
  PYP16 Table 3 `Es`, and via S3b P06's tables) into `helium/targets/reference_values.yaml`, and S4 re-transcribed them blind into
  `reference_values_check.yaml` (`compare_transcriptions.py`: 0 differences; claim T-003 transcription-checked); P06's Table II
  was also re-transcribed by me in run 2. So step 3 shrinks to: re-transcribe blind only the published values R3 used that are
  outside S2's list, if any (found when R3's claims are read in step 5).
- **Two points to fix in the comparison rule before step 5 runs** (written now, before any comparison by script): (i) P06
  prints a row E_LG, 0.0 for 2³S, between E_R2 and the total; the table must carry it (zero for 2³S) so that my Total is P06's
  Total. (ii) Several published values are printed without an uncertainty (for example P06's E_Q); PREREGISTRATION.md section 2
  gives u(ref) as "the uncertainty their authors state", so for those u(ref) = 0, and the rounding of the printed digits (half a
  unit of the last digit) must be reported beside the verdict, with the verdict given both ways if they differ. Humans may
  decide otherwise; the script will make the choice visible.

## 8cj. Run 35: the comparison rule (steps 3 to 5 of 8ch), fixed and pushed before any comparison by script and before any lead value is opened

Written at 04:01 UTC, after reading only: my own files, `helium/targets/SOURCES.md`, the record *locations* (not values) of
`helium/targets/reference_values.yaml`, CLAIMS.md's claim IDs with every digit masked (to find R3's rows: P-071, P-072, P-077 to
P-109; P-073 to P-076 are RV5's), and, from the arXiv sources fetched this run, PYP16 v1 Table 3's caption and layout and the
paragraph after it with every digit masked, and P06 v3's caption of Table II and its eq. label `08`.

**Rule per row** (PREREGISTRATION.md section 2), d = ours − ref, U = u(ours) + u(ref): **agree** if |d| ≤ U; **disagree (> 3U)**
if |d| > 3U (a disagreement stands only when confirmed by the checker and the expert reviewer, so the script says "disagree
(> 3U), to be confirmed"); **in between** otherwise. u(ref) is the uncertainty its source states: a published value's printed
uncertainty; the lead's u as its claim states it. Where none is stated, u(ref) = 0 and the script also gives the verdict with
u(ref) = h, half a unit of the last printed digit, and prints both when they differ (8ch (ii)). Exact against exact: agree only
if d = 0.

**My column:** `out/checker_column.json` as pushed in run 34 (3f13865; 29 rows), not changed, plus two rows from my own pushed
files: E_LG = 0, exact (P06 eq. label `08`: E_LG = −ln(α) π⟨δ³(r)⟩, zero for a triplet because the spatial ψ vanishes at r = 0;
8ch (i)), and PYP16's Subtotal = my E_i + ... + E_vi of the atom, 0.148 195 88, u 8.8e-4 (`out/m6r_row.json`, P-125's text).

**Published rows** (T-003, transcription-checked in S4; read from `helium/targets/reference_values.yaml` with S4's reader
`compare_transcriptions.read_lead`; value and printed u as transcribed; h from the printed digits):
- (a) P06 = arXiv:physics/0610122v3, Table II (`TBL2`), column 2³S: E_Q, E′_A, E_B, E_C, E_D, −E_Dirac(He⁺), Subtotal, E_R1,
  E_R2, E_LG, Total, against my rows of the same names (units mα⁶; P06's caption calls ℰ⁽⁶⁾ the "ionization energy", but it
  includes −E_Dirac(He⁺): He(2³S) minus He⁺(1s), my convention).
- (b) K19 = arXiv:1905.08248v2, Table 1 (`tb:results`), row 2, column n³S, against my ln k₀ (both in units of R∞: my He⁺ value
  is ln k₀(1s; 1) + 2 ln Z, 6m, and my value is within a few parts in 10⁶ of K19's 4.364 036 8..., which I saw in SOURCES.md
  after my value was pushed, run 34).
- (c) PYP16 = arXiv:1610.04060v1, Table 3 (`Es`), column 2³S (no printed u): E_i to E_vi against my atom values; Subtotal against
  my E_i + ... + E_vi (atom), which is also the row He minus He⁺ because the ion's sum is 0 (8aq); E_vii against my **E_vii row**
  (He minus He⁺): the printed entry has two digits before the point, my atom value −400.9 has three and my row −14.1 two; the
  caption says "recoil corrections to the ionization energies", and PYP21's sixth table, by the same authors, uses He minus He⁺
  under the same word (8d); Sum against my mα⁶ recoil row. Units α⁶m²/M, as mine (mα⁶ per unit m/M). Not compared: the row
  δ_M E⁽⁶⁾ (kHz), whose constants that table does not print; it carries the Sum's information.
- (d) Not in this script: the MHz tables (PYP21's sixth table, PPY17 Table 1, P06 Table III). They need the authors' constants
  and the meaning of each entry from the papers' text (for example PYP21's α⁶ (m/M)⁰ entry also holds radiative mα⁶ terms I did
  not compute, and its α² entries need ε₀ and the He⁺ series). A separate rule for them is pushed before they are compared.

**Lead rows:** the values R3's claims state (CLAIMS.md rows P-071, P-072, P-077 to P-109), extracted by a script
(`lead_values.py` → `out/lead_values.json`) that prints, beside each number, the text it was read from, so that the reading can
be checked. For a quantity with several claims, the lead's value is the one its latest claim gives as the value (P-109, the
closing reading of R3's table, decides if it names one). The lead's u as stated; a lead value without a stated u gets u = 0 and
h as above. Unit or convention conversions, if any, are done in `lead_values.py` and written beside the value. A quantity none
of R3's claims holds gets "no lead value". The lead's values are not opened until this note and `compare_r3c.py` (tested on
made-up values) are pushed.

**Output:** `out/compare_r3c.json` and `compare_r3c.md`, one row per comparison: term, mine ± u, reference ± u(ref) (and h),
d, U, |d|/U, verdict (both ways where 8ch (ii) applies), and my two blindness statements from `checker_column.BLIND`, unchanged.

**Claim statuses:** this task sets no claim to `reproduced` in this run. CLAUDE.md allows a checker to do so only without
having read the lead's notes, and breaches 2, 3 and 5 (section 0) were readings of R3's journal entries. The "Checked by" cells
of the compared R3 claims get the verdict and its blindness; the journal says, claim by claim, which could move to `reproduced`
and which cannot, for the owner to decide.

## 8ck. Run 35: the comparisons by 8cj, and what they say

Order of events: 8cj, `compare_r3c.py` and its tests pushed (5ff867d, 04:02:06 UTC); the script run on the published values
(04:02); then R3's claims P-109, P-094, P-108 and P-103 and the lead's table `helium/w2/compare_w2_output.txt` opened
(04:03 to 04:05); `lead_values.py` written and run (every lead value tied by script to the R3 claim rows that state it, at 7
to 10 significant digits, the quoted text stored in `out/lead_values.json`); the diagnostics (like-for-like readings) written
after every rule row had been seen. Output: `out/compare_r3c.json`, `compare_r3c.md`. Tests: `tests/test_r3c_compare.py` (8).

**Against the published values (21 rows).**
- P06 Table II, 2³S: E_Q, E′_A, E_B, E_C, E_D, −E_Dirac(He⁺), the subtotal, E_R1, E_LG and the total **agree** (largest |d|/U
  0.99, E_R1). **E_R2**: P06 prints 0.032 331 without u; with u(ref) = 0, |d| = 2.5e-7 against U = 5.9e-9 (my u), "disagree
  (> 3U)" by the arithmetic; with h = 5e-7, agree. My 0.032 330 749 rounds to the printed digits, so the word follows only from
  the reading of u(ref) that 8ch (ii) made visible; the humans choose the reading.
- K19 Table 1: ln k₀ **agrees** (d = +1.1e-6, U = 7.8e-6).
- PYP16 Table 3, 2³S: E_i, E_ii, E_iv, E_vi **agree**; E_v is **in between** with u(ref) = 0 (|d| = 8.7e-7, U = 7.5e-7) and
  agrees with h = 5e-6. **E_iii, the Subtotal, E_vii and the Sum: "disagree (> 3U), to be confirmed"**: E_iii −0.002 441 175
  against +0.025 11 (d = −0.027 55); the Subtotal by the same amount; my E_vii row −14.142 955 against −11.867 15 (d = −2.276);
  the Sum by the two together (d = −2.303).

**Against the lead's claimed values (18 rows):** 16 **agree** (largest |d|/U 0.35, E_D; ln k₀ d = 4e-9), and two "disagree
(> 3U)" by the arithmetic, from one cause: the E_vii row and the mα⁶ recoil row, where my claimed value has H₈ and H₉ times π
(7a) and the lead's claimed value (P-094, P-108) has them as printed.

**Diagnostics, outside the rule (the same arithmetic, like for like):** my as-printed E_vii row (−11.867 154 08, 8ah) against
the lead's (−11.867 154 63) and against PYP16's −11.867 15: agree; my with-π row (−14.142 955 17) against the lead's with-π form
(−14.142 955 60, stored by the lead as not compared): agree; my as-printed recoil row (−11.718 958) against the lead's P-108
(−11.718 970): agree; my E_iii with its cross term X_C reversed, −5E_C + D_C − X_C = 0.025 107 9, against PYP16's 0.025 11: agree.

**What this says.**
1. The infinite-mass mα⁶ terms, subtotal and total (the competence gate's mα⁶ part, PREREGISTRATION.md section 4) agree with
   P06 and with the lead under section 2's rule, E_R2 depending on the reading of an unstated u. Blind to the lead's value:
   E_Q, E_B, E_C, E_D, E_R1, E_R2, the subtotal (E′_A to its number, not its verdict); the total is not (breaches 3, 5, 6). None
   is blind to P06 (read with its formulas in run 1). ln k₀ agrees with K19 and the lead; not blind to either.
2. The mα⁵ row and the recoil rows in MHz (PYP21's sixth table, PPY17 Table 1, P06 Table III), E⁽⁴⁾, ε₁, ε₂, E^(4,1), the mα⁵
   recoil row and ln(k₀)_M are **not compared yet** (8cj (d)): they need a rule with the authors' constants, pushed first.
3. **The factor π in PYP16's H₈ and H₉ (the lead's open question, P-094 (e), which asked for this check).** My reading (7a,
   run 16: CODATA 2006 arXiv:0801.0028v1 and Eides et al. arXiv:hep-ph/0002158, SymPy) and the lead's (Eides et al. and CODATA
   2010) were made by separate code from partly different sources and say the same: as printed, H₈ and H₉ give 1/π of the
   hydrogen results they are taken from, while H₁₀ and H₁₁ give them exactly. Both computations also show that PYP16's printed
   E_vii follows the printed form. The two readings differ by −2.276 α⁶m²/M in the 2³S row, about −5.8 kHz (α⁴(m/M)·2R∞c =
   2.5579 kHz per unit with PYP21's constants; an estimate for scale). My check is independent in code and sources but not blind
   to the question (breach 2 of run 1: I knew "a factor π in PYP16" was open, not which operator). This is **not a claim of an
   error in PYP16**: section 2 needs the expert reviewer, and POLICIES.md asks for private disclosure to the authors first. I
   contacted nobody.
4. **The sign of E_iii's cross term (the lead's P-103).** My E_iii agrees with the lead's (d = −3.6e-7, U = 1.4e-5), and its
   three parts agree with the lead's S, M and X to within 1e-6 (mine 0.005 538 830, 0.005 794 532, −0.013 774 537; the lead's
   0.005 538 775, 0.005 795 381, −0.013 774 973). My derivation 7b (run 16) found the recoil terms of H_B and H_C follow from
   PYP16's eq. label `07` as printed, signs included; PYP16's printed 0.025 11 is what the other sign of X_C gives. About
   −0.07 kHz. Not blind (breaches 2, 4, 7). The same status as item 3: an open question for the expert, no claim of an error.
5. **Which of R3's claims could move to `reproduced`** (for the owner; this run sets none, 8cj): agreement under the rule, my
   value blind to the lead's, independent code: E_Q (P-077), E_B and E_C (P-083), E_D (P-085), E_R1 and E_R2 (P-071; E_R2's
   lead comparison agrees, |d|/U = 0.22), the subtotal (P-091); E′_A (P-091) is blind to the number only. Caveat for all of
   them: CLAUDE.md asks that the checker has not read the lead's notes, and breaches 2, 3 and 5 were readings of R3 journal
   entries (they showed totals, ln k₀, recoil rows and verdicts, none of these seven numbers). Agree but **not blind**, so they
   cannot move on this check alone: the total (P-091), ln k₀ (P-078 to P-080), E_i (P-107, P-108), E_ii (P-102), E_iii (P-103),
   E_iv (P-101), E_v (P-097) and E_vi (P-099) (blind as to value, not as to size). E_vii (P-094) and the recoil row (P-108)
   agree like for like but differ by the π reading; no move until the expert settles it. Every other R3 claim (the MHz rows,
   the mα⁴ and mα⁵ recoil rows, y) is not compared yet.

## 8cl. Run 35: the rule for the comparisons in MHz (8cj (d)), pushed before `compare_mhz.py` runs on any reference or lead value

**Correction to 8cj (d) (and to the same words in the first draft of this run's task notes, fixed before its commit):** its
example "PYP21's α⁶ (m/M)⁰ entry also holds radiative mα⁶ terms I did not compute" was wrong. The radiative mα⁶ terms are P06's
E_R1 and E_R2, which my column holds; the entry is compared with my mα⁶ Total in P06's layout.

Read for this rule: PYP21 v2 (`hea7lamb_v2.tex`, fetched this run), the caption of `tab:5` (constants) and eq. labels `04`, `05`
(nothing of the table's body); my own files. Already seen, as stated in 8ck: the lead's MHz rows in `compare_w2_output.txt` and
in P-108 and P-109 (the lead's mα⁶ recoil row −0.029 975 9 MHz against PYP21's −0.030, its mα⁵ 3999.411 MHz against 3999.431,
mα⁶ 65.234 993 against 65.235). So these comparisons are not blind to the lead's MHz values or to those three published entries.

**Conversion.** Entry α^i (m/M)^k of PYP21's sixth table, 2³S block (eq. labels `04`, `05`; units of mc², mc²/h = 2R∞c/α²):
E/h = c α^(i−2) (m/M)^k 2R∞c, with PYP21's constants (caption of `tab:5`): R∞c = 3.289 841 960 250 8 × 10¹⁵ Hz,
M/m = 7294.299 541 42, 1/α = 137.035 999 206. My transcription must equal S2's in SOURCES.md, checked by script. The constants are
taken as exact: both sides of each comparison use them, so their uncertainties enter neither u. u(mine) = u(c) × the same factor.
Rows are He(2³S) minus He⁺(1s) (8d).

**My coefficient c per entry** (inputs from my pushed files only):
- α² (m/M)⁰: ε₀ + Z²/2, ε₀ = the S(16) energy of run 1 (`out/eq_single_16_std.json`), u(ε₀) = 2|E(S16) − E(S14)| (section 2).
  (PYP21 prints a u here, from R∞; with it the comparison says little.)
- α² (m/M)¹: ε₁ − ε₀ − Z²/2; α² (m/M)²: ε₀ − 2ε₁ + ε₂ + Z²/2 (`mp_rule1.series`; He⁺: −(Z²/2)/(1 + m/M)). u added linearly.
- α⁴ (m/M)⁰: E⁽⁴⁾ minus He⁺(1s)'s α⁴ Dirac term, −Z⁴/8 = −2, by a SymPy series of the Dirac energy in the script (its α⁶ term
  must give −Z⁶/16 = −4, P06's −E_Dirac(He⁺) = 4).
- α⁴ (m/M)¹: E^(4,1) (He⁺ part 0, 8d). α⁵ (m/M)⁰: A + B ln(α⁻²); α⁵ (m/M)¹: A1 + B1 ln(α⁻²); u = u_A + u_B ln(α⁻²) (and for A1, B1).
- α⁶ (m/M)⁰: the mα⁶ Total; α⁶ (m/M)¹: the mα⁶ recoil row (H₈, H₉ times π, 7a).
- Not compared (no value of mine): α² (m/M)³, α⁴ (m/M)²; and the orders α⁷, α⁸, NS, NP (outside R3c).

**References:** PYP21's sixth table (T-003), value and printed u; where no u is printed, u(ref) = 0 and the verdict with h too
(8cj). The lead's MHz rows of `compare_w2_output.txt` (E^(2) (m/M)¹ and ², E^(4) (m/M)⁰ and ¹, E^(5) (m/M)⁰ and ¹, E^(6) (m/M)⁰
and ¹), with the lead's u, tied to R3's claims as in `lead_values.py`. Not compared: the lead's cross-check rows (E^(5,1) run 13)
and the (m/M)³ row; PPY17 Table 1 and P06 Table III (older constants and conventions; PYP21's table supersedes them for these
quantities; a later step may add them). Blindness per row: that of the term named in `compare_mhz.ENTRIES`. Same verdict words
as 8cj. Output `out/compare_mhz.json`, `compare_mhz.md`.

## 8cm. Run 35: the comparisons in MHz by 8cl, and what they say

`compare_mhz.py` run at 04:13 UTC, after 8cl was pushed (288a9dd, 04:13:01). Output `out/compare_mhz.json`, `compare_mhz.md`.
Inputs as 8cl: ε₀ = −2.175 229 378 229 1 (u 3.8e-11); He⁺(1s) Dirac terms from SymPy: α⁴ −Z⁴/8 = −2, α⁶ −Z⁶/16 = −4 (P06's
−E_Dirac = 4, as required); constants equal to SOURCES.md's (checked). One label-only change after the run: `lead_values.tie`
also tries 6 digits and grouped integer digits, so the lead's MHz values are tied to their claims; the outputs of 8ck did not
change (same files, byte for byte).

**Against PYP21's sixth table (9 entries, 2³S, MHz; r = |d|/U):**
- **Agree:** α² (m/M)⁰ (−1 152 953 922.333 against −1 152 953 922.384(2); U = 0.25 is mine, from u(ε₀)), α⁴ (m/M)⁰ (−57 629.318
  against −57 629.312, r 0.31), α⁴ (m/M)¹ (4.283 956 against 4.284, r 0.93), **α⁵ (m/M)⁰, the mα⁵ row with my own Bethe
  logarithm (3 999.411 MHz, u 0.14 MHz, against 3 999.431, r 0.14)**, α⁶ (m/M)⁰ (65.234 93, u 0.004 2, against 65.235, r 0.02).
- **Only with h:** α² (m/M)¹ (164 775.354 135 against 164 775.354; in between with u(ref) = 0, r 1.8), α² (m/M)² (−30.620 077
  against −30.620; "disagree (> 3U)" with u(ref) = 0, because my u is 6e-8 MHz and PYP21 prints three decimals), α⁵ (m/M)¹
  (−0.799 725 against −0.800; in between, r 1.2). In all three my value rounds to the printed digits.
- **Disagree (> 3U), to be confirmed:** α⁶ (m/M)¹, −0.035 797 against −0.030 (d = −0.005 8 MHz): the π in H₈ and H₉ (8ck item 3);
  my as-printed row gives −0.029 976 (8ck diagnostics), which rounds to the printed −0.030.

**Against the lead's MHz rows (8 rows, each tied to its R3 claim):** 7 agree (largest r 0.14), among them the mα⁵ row
(3 999.411 24 against the lead's 3 999.411 06, d = 1.8e-4 MHz; my u is 0.14 MHz, the lead's 0.97 MHz) and the m/M series
(α² (m/M)¹ d = −3e-6 MHz, α² (m/M)² d = −8e-9 MHz); α⁶ (m/M)¹ differs by the π (−0.005 82 MHz).

**What this adds to 8ck.**
1. The competence gate's two quantities (PREREGISTRATION.md section 4): **mα⁶ (infinite mass) agrees** with P06 and PYP21, and
   **mα⁵ with my own Bethe logarithm agrees** with PYP21 (u 0.14 MHz, about 0.3 of the 0.477 MHz anomaly). The gate is the
   humans' to judge. Neither of my mα⁵ or mα⁶ totals is blind to the lead's (breaches 3, 5, 6); E⁽⁴⁾'s row is.
2. Every row in MHz agrees with the published value at its printed digits except α⁶ (m/M)¹, the π question, which is visible
   at PYP21's printed digits: with π the row is −0.036, as printed −0.030.
3. Adds to 8ck item 5 (could move to `reproduced`, for the owner): E⁽⁴⁾ (P-077's ℰ⁽⁴⁾; blind to the lead's value; in MHz r 0.11).
   Not blind, agree: the m/M series (P-092), the mα⁴ recoil row (P-100), the mα⁵ recoil row (P-093, P-095), the mα⁵ and mα⁶ rows
   in MHz (P-109). Still not compared: α² (m/M)³ and α⁴ (m/M)², which I did not compute; PPY17 Table 1 and P06 Table III.
