#!/usr/bin/env python3
"""W5's per-term table (task W5, "Done when"): every value W5 compares with PYP21, in one table made by one
script, under PREREGISTRATION.md section 2.

    python helium/w5/table_w5.py                    # the committed table: table_w5.json, table_w5_output.txt
    python helium/w5/table_w5.py --h2=VALUE --outdir DIR   # the same, with E_2's coefficient h2 set to VALUE
                                                           # (write --h2=VALUE, with '=', for a negative VALUE)

What it reads (nothing is recomputed; every value was pushed by its own rule before any comparison existed):
- the four radiative terms: rule S5 (s5_values.json: E_VP, E_rad2, E_rad3), rule S6 (s6_values.json: E_SE),
  rule S7 (s7_values.json: their total, with the joint u of the shared inputs); for 2^3P, E_VP, E_SE and the total
  were rule S8's from W5 run 25 (s8_values.json: rules S5 to S7 with Q57 of 2^3P from rule QP1, on bases up to
  Omega = 16) and are rule S10's from W5 run 30 (s10_values.json: rules S5 to S9 with Q57 of 2^3P from rule QP2, at
  quadrature order 12). From W5 run 45, 2^3P's E_SE and total were rule S11's (s11_values.json: rules S5 to S10
  with the 3P^o and 1P^o spin rows of 2^3P from rule PT1 in S_spin), with its E_VP still rule S10's (S11 does not
  change it). From W5 run 49, 2^3P's E_VP, E_SE and total are rule S12's (s12_values.json: rules S5 to S11 with
  S_HR of 2^3P from rule SP5 in place of rule SP3's). The rows of S5 to S7 that S8 replaced, S8's rows that S10
  replaced, S10's rows that S11 replaced and the rows that S12 replaces (S11's E_SE and total, S10's E_VP) stay in
  the output and the JSON ("replaced_by_S8", "replaced_by_S10", "replaced_by_S11", "replaced_by_S12"). For 2^3S,
  E_VP, E_SE and the total were rule S9's (s9_values.json, W5 run 29: rules S5 to S8 with Q57 of 2^3S from rule
  QS1, at quadrature order 12); the rows S9 replaces stay too ("replaced_by_S9"). From W5 run 51, E_VP, E_SE and
  the total of both helium states are rule S13's (s13_values.json: rule S12 for 2^3P and rule S9 for 2^3S, each
  with S_HR from rule SQ1 in place of SP5's and SH2's), and the rows S13 replaces (S12's for 2^3P, S9's for 2^3S)
  stay on record ("replaced_by_S13"). From W5 run 53, 2^3P's E_VP, E_SE and total are rule S14's (s14_values.json:
  rule S13 for 2^3P with S_HR from rule SP7 in place of SQ1's), and S13's 2^3P rows stay on record
  ("replaced_by_S14"); 2^3S's stay rule S13's. From W5 run 65, 2^3P's E_SE and total were rule S15's
  (s15_values.json: rule S14 for 2^3P with rule PS3's 3F^o (Q_D) spin row in place of PS2's in S_spin), with its
  E_VP still rule S14's (S15 does not change it), and S14's 2^3P E_SE and total stay on record ("replaced_by_S15").
  From W5 run 66, 2^3P's E_SE and total were rule S16's (s16_values.json: rule S15 for 2^3P with rule PS5's 3F^o
  (Q_D) spin row in place of PS3's in S_spin), its E_VP still rule S14's, and S15's 2^3P E_SE and total stay on
  record ("replaced_by_S16"). From W5 run 67, 2^3P's E_SE and total were rule S17's (s17_values.json: rule S16 for
  2^3P with rule PS6's 3F^o (Q_D) spin row in place of PS5's in S_spin), its E_VP still rule S14's, and S16's 2^3P
  E_SE and total stay on record ("replaced_by_S17"). From W5 run 73, 2^3P's E_SE and total were rule S18's
  (s18_values.json: rule S17 for 2^3P with rule PS7's 3D^o (Q_B) spin row in place of PS1's in S_spin, PS6's 3F^o
  row kept), its E_VP still rule S14's, and S17's 2^3P E_SE and total stay on record ("replaced_by_S18"). From W5
  run 77, 2^3P's E_SE and total were rule S19's (s19_values.json: rule S18 for 2^3P with rule PT10's 3P^o (Q_B) and
  1P^o (Q_C) spin rows in place of PT1's in S_spin, PS7's 3D^o and PS6's 3F^o rows kept), its E_VP still rule
  S14's, and S18's 2^3P E_SE and total stay on record ("replaced_by_S19"). From W5 run 80, 2^3P's E_SE and total
  were rule S20's (s20_values.json: rule S19 for 2^3P with rule PQ1's 3P^o (Q_D) spin row in place of PS2's in
  S_spin, still counted twice; PT10's, PS7's and PS6's rows kept), its E_VP still rule S14's, and S19's 2^3P E_SE
  and total stay on record ("replaced_by_S20"). From W5 run 83, 2^3P's E_SE and total were rule S21's
  (s21_values.json: rule S20 for 2^3P with rule PQ2's 3F^o (Q_D) spin row in place of PS6's in S_spin, still
  counted twice; PT10's, PS7's and PQ1's rows kept), its E_VP still rule S14's, and S20's 2^3P E_SE and total stay
  on record ("replaced_by_S21"). From W5 run 85, 2^3P's E_VP, E_SE and total were rule S22's (s22_values.json: rule
  S21 for 2^3P with rule EP1's E4 in place of W3's rule D1P input; E4 enters E_SE and E_VP), and S21's 2^3P E_SE
  and total and S14's 2^3P E_VP stay on record ("replaced_by_S22"). E4 is an input, not a row of Tables 2, 3 or 5,
  so the table has no row for it. From W5 run 89, 2^3P's E_SE and total were rule S23's (s23_values.json: rule S22
  for 2^3P with rule PD1's 3D^o (Q_B) and 1D^o (Q_C) spin rows in place of PS7's and PS1's in S_spin, each counted
  once; PT10's, PQ1's and PQ2's rows and EP1's E4 kept), its E_VP still rule S22's (S23 does not change it), and
  S22's 2^3P E_SE and total stay on record ("replaced_by_S23"). From W5 run 92, 2^3P's E_SE and total are rule
  S24's (s24_values.json: rule S23 for 2^3P with rule PQ3's 3F^o (Q_D) spin row in place of PQ2's in S_spin, still
  counted twice; PT10's, PD1's and PQ1's rows and EP1's E4 kept), its E_VP still rule S22's (S24 does not change
  it), and S23's 2^3P E_SE and total stay on record ("replaced_by_S24");
- the second-order sums: rule SH2 (sh2_value.json, S_HR of 2^3S), rule SP3 (sp3_value.json, S_HR of 2^3P),
  rule SO1 (so1_value.json, the three spin rows of 2^3S), rules PS1 and PS2 (ps1_value.json, ps2_value.json, the
  seven spin rows of 2^3P); from W5 run 45, 2^3P's 3P^o (Q_B) and 1P^o (Q_C) rows were rule PT1's (pt1_value.json,
  a transformed sum, W5 run 44; the rows rules S11 to S18 used), and PS1's two rows stay on record
  ("replaced_by_PT1");
  from W5 run 49, 2^3P's S_HR row was rule SP5's (sp5_value.json, W5 run 48; the value rule S12 uses), first
  compared with Table 3 by this script, and SP3's row stays on record ("replaced_by_SP5"); from W5 run 51, the S_HR
  rows of both states are rule SQ1's (sq1_value.json, W5 run 50: SP5's and SH2's values carried to quadrature order
  14; the values rule S13 uses), first compared with Tables 2 and 3 by this script, and SP5's and SH2's rows stay on
  record ("replaced_by_SQ1"); from W5 run 53, 2^3P's S_HR row is rule SP7's (sp7_value.json, W5 run 52: SQ1's
  value row with the basis-function sums in long double; the value rules S14 to S24 use), first compared with Table 3 by
  this script, and SQ1's 2^3P row stays on record ("replaced_by_SP7"); from W5 run 65, 2^3P's 3F^o (Q_D) row was
  rule PS3's (ps3_value.json, W5 run 64: PS2's code path on 3F^o bases up to Omega_F = 8; the row rule S15 used),
  first compared with Table 3 by this script, and PS2's 3F^o row stays on record ("replaced_by_PS3"); from W5 run
  66, it was rule PS5's (ps5_value.json, W5 run 65: the same code at Omega_F = 10; the row rule S16 used), first
  compared with Table 3 by this script, and PS3's row stays on record ("replaced_by_PS5"); from W5 run 67, it was
  rule PS6's (ps6_value.json, W5 run 66: the same code at Omega_F = 11; the row rules S17 to S20 used), first
  compared with Table 3 by this script, and PS5's row stays on record ("replaced_by_PS6"); from W5 run 73, 2^3P's
  3D^o (Q_B) row was rule PS7's (ps7_value.json, W5 run 72: PS1's 3D^o code path at Omega_D = 12; the row rules S18 to S22 used), first
  compared with Table 3 by this script (with twice the printed value too, M3, as PS1's row), and PS1's 3D^o row
  stays on record ("replaced_by_PS7"); from W5 run 77, 2^3P's 3P^o (Q_B) and 1P^o (Q_C) rows are rule PT10's
  (pt10_value.json, W5 run 76: PT1's transformed sum at (Omega, order) = (12, 10), check D's test vector PT9's Y1;
  the rows rules S19 to S24 use), first compared with Table 3 by this script (with twice the printed values too,
  M3, as PT1's rows), and PT1's two rows stay on record ("replaced_by_PT10"); from W5 run 80, 2^3P's 3P^o (Q_D)
  row is rule PQ1's (pq1_value.json, W5 run 79: PT1's transformed sum with stage D12's u = T1(u_D) at (Omega,
  order) = (10, 8); the row rules S20 to S24 use, counted twice), first compared with Table 3 by this script
  (against the printed value, as PS2's row; no M3 comparison, as for every Q_D row), and PS2's 3P^o (Q_D) row stays
  on record ("replaced_by_PQ1"); from W5 run 83, 2^3P's 3F^o (Q_D) row was rule PQ2's (pq2_value.json, W5 run 82:
  PT1's transformed sum with stage D12's u = T3(u_D) at (Omega, Omega_F, order) = (10, 6, 8); the row rules S21 to
  S23 used, counted twice), first compared with Table 3 by this script (against the printed value, as PS6's row; no
  M3 comparison, as for every Q_D row), and PS6's 3F^o (Q_D) row stays on record ("replaced_by_PQ2"); from W5 run
  89, 2^3P's 3D^o (Q_B) and 1D^o (Q_C) rows are rule PD1's (pd1_value.json, W5 run 88: PT1's transformed sum by run
  87's tool at (Omega, Omega_D, order) = (10, 6, 8); the rows rules S23 and S24 use, each counted once), first
  compared with Table 3 by this script (with twice the printed values too, M3, as PS7's and PS1's rows), and PS7's
  3D^o row and PS1's 1D^o row stay on record ("replaced_by_PD1"); from W5 run 92, 2^3P's 3F^o (Q_D) row is rule
  PQ3's (pq3_value.json, W5 run 91: PQ2's row code with its quadrature split into parts by fo_split_p.py, at
  (Omega, Omega_F, order) = (10, 8, 8); the row rule S24 uses, counted twice), first compared with Table 3 by this
  script (against the printed value, as PQ2's row; no M3 comparison, as for every Q_D row), and PQ2's 3F^o (Q_D)
  row stays on record ("replaced_by_PQ3");
- the printed values: PYP21 = arXiv:2103.01037v2, Tables 2, 3 and 5, from helium/targets/reference_values.yaml
  (task S3's transcription, checked blind by S4; claim T-002), with C0's reader, records named by `location`.

The rule (section 2, as compare_s5.py and compare_so1.py apply it): U = u(ours) + u(reference), combined
linearly; u(reference) = the authors' stated uncertainty where the table prints one (here only Table 3's S_HR of
2^3P, "(3)"), otherwise half a unit of the printed last digit;
agree if |ours - printed| <= U; "disagree" if > 3U, which section 2 confirms only with the checker W5c and the
expert, so it is written "more than 3U apart (unconfirmed)"; in between otherwise. The total of the four terms has
no row in Table 5: its reference is the sum of the four printed entries, with the sum of their four u.
Two readings found earlier are shown beside the plain verdict, never in place of it:
- C0's M4 (helium/checks/c0/REPORT.md): Table 5's E_VP(2^3S), E_rad2(2^3S) and E_rad2(He+) look truncated, not
  rounded; read that way the printed value's centre is half a unit further from zero, with half a unit as u.
- M3 (NOTES 11d, 15d): Tables 2 and 3 print the Q_B and Q_C rows at half the sums their labels state; ours are the
  labelled sums, so they are also compared with twice the printed value (u(reference) doubled).
The summary also names, for 2^3P's S_HR row while it is rule SP7's, the reading of rules SP10 and SP11 (NOTES 67d,
68e): its basis steps do not fall over Omega = 10 to 14, so SP7's u, from one basis step, is not shown to be safe
(from W5 run 92; before that the summary said "no reading found earlier" for this row, which was wrong from W5 run
58, when SP10's row was read).
E_rad2's u_B50 (PYP21's B50, the same input on both sides) is listed but not put in U, as in compare_s5.py.

E_2. Rules S6 and S7 keep E_2's coefficient h2 (H_2 = pi alpha^3 h2 q) as a symbol, so the helium E_SE and the
helium totals are A + B h2. Without --h2 (the committed run) those four rows are written that way and marked
"pending": which value of h2 they use is the owner's decision (NOTES 21g), and this script takes no value of h2
from any file, ours or the paper's. With --h2=VALUE (an exact rational such as 3/8, or a decimal) those rows are
compared at h2 = VALUE, with U = u_num(A) + |h2| u(B) + u(reference), and the output goes to --outdir, never into
helium/w5. The committed table never uses --h2. W5 run 24, which wrote this script, ran that path only on made-up
printed values, to test its arithmetic (tests/test_w5_table.py), never against Table 5.

Status column (PREREGISTRATION.md section 0; my reading, for the humans to confirm):
- helium totals: preregistered (section 0 names "the total of each of W3, W4 and W5 as computed by our own
  derivation");
- helium E_SE, E_VP, E_rad2, E_rad3: exploratory, by section 0's row "Radiative inputs (H5)": H5's first
  assemble_h5.json, already in the registration commit 1b96474, set its re-assembly of these four Table 5 entries
  (printed formulas, our Q values) beside the printed ones; its reviewed version followed on 2026-12-18;
- He+: outside H1, which asks about 2^3S and 2^3P; a check of the one-electron limit (C0 re-assembled these entries
  from the printed formulas, and C8 checked the hydrogenic formulas against other authors, before registration);
- second-order sums: not seen at the registration commit (H5 took them from the paper; nobody had computed them),
  so section 0's rule counts them as confirmatory; they are inputs of E_SE and E_VP, not contributions themselves,
  and W5 compared them under rules pushed first but not blind.

Guards (any failure: the script stops before writing): every rule's own guards or checks pass and every row has a
value; S7's terms equal S5's and S6's stored values; the rows that compare_s5.py and compare_s6.py already compared
are reproduced from their JSON (verdicts exactly; differences to within 1e-8, which covers the rounding of their
stored strings), on the values of rules S5 to S7 as stored; S8's guards pass, the values S8 says it replaces are
S5's, S6's and S7's stored ones, and S8 changes no row but 2^3P's E_VP, E_SE and total; the same for S9 and 2^3S
(S9's changes are checked against the table with S8 alone); for S10 and 2^3P, whose replaced values are S8's
stored ones (S10's changes are checked against the table with S8 and S9); for S11 and 2^3P, whose replaced values
are S10's stored ones and which changes nothing but 2^3P's E_SE and total (checked against the table with S8 to
S10); PT1's checks pass, its two rows are the ones S11 put in S_spin, and they change no second-order row but
2^3P's 3P^o (Q_B) and 1P^o (Q_C); for S12 and 2^3P, whose replaced values are S11's stored E_SE and total and
S10's stored E_VP, and which changes nothing but 2^3P's E_VP, E_SE and total (checked against the table with S8 to
S11); and SP5's six checks pass, its S_HR row is the value and u that S12 used, and it changes no second-order row
but 2^3P's S_HR; for S13, whose replaced values are S12's stored 2^3P ones and S9's stored 2^3S ones, which
replaced S_HR in both states and changes nothing but both states' E_VP, E_SE and total (checked against the table
with S8 to S12); and SQ1's guards pass, its two S_HR rows are the values and u that S13 used (not widened), and they
change no second-order row but the two S_HR rows; for S14, which replaced S_HR of 2^3P and left 2^3S unchanged, whose
replaced values are S13's stored 2^3P ones, and which changes nothing but 2^3P's E_VP, E_SE and total (checked
against the table with S8 to S13); and SP7's nine checks pass, its S_HR row is the value and u that S14 used (not
widened), and it changes no second-order row but 2^3P's S_HR; for S15, which left 2^3S unchanged, whose replaced
values are S14's stored 2^3P E_SE and total, whose E_VP is S14's unchanged, and which changes nothing but 2^3P's
E_SE and total (checked against the table with S8 to S14); and PS3's seven checks pass, its 3F^o (Q_D) row is the
value and u that S15 put in S_spin (counted twice), and it changes no second-order row but 2^3P's 3F^o (Q_D); for
S16, the same with S15's stored 2^3P E_SE and total as the replaced values (checked against the table with S8 to
S15), and PS5's seven checks, PS5's row in S16's S_spin and PS5's change of 2^3P's 3F^o (Q_D) row alone (against
the section with PS3's row); for S17, the same with S16's stored 2^3P E_SE and total as the replaced values (checked
against the table with S8 to S16), and PS6's seven checks, PS6's row in S17's S_spin and PS6's change of 2^3P's 3F^o
(Q_D) row alone (against the section with PS5's row); for S18, the same with S17's stored 2^3P E_SE and total as the
replaced values (checked against the table with S8 to S17), and PS7's seven checks, PS7's row in S18's S_spin
(counted once) and PS7's change of 2^3P's 3D^o (Q_B) row alone (against the section with PS6's 3F^o row and PS1's
3D^o row); for S19, the same with S18's stored 2^3P E_SE and total as the replaced values (checked against the table
with S8 to S18), and PT10's eleven checks and two values, PT10's two rows in S19's S_spin (each counted once), S19's
other five spin parts S18's, and PT10's change of 2^3P's 3P^o (Q_B) and 1P^o (Q_C) rows alone (against the section
with PS7's 3D^o row and PT1's rows); for S20, the same with S19's stored 2^3P E_SE and total as the replaced values
(checked against the table with S8 to S19), and PQ1's nine checks and value, PQ1's row in S20's S_spin (counted
twice), S20's other six spin parts S19's, and PQ1's change of 2^3P's 3P^o (Q_D) row alone (against the section
with PT10's rows and PS2's 3P^o (Q_D) row); for S21, the same with S20's stored 2^3P E_SE and total as the replaced
values (checked against the table with S8 to S20), and PQ2's nine checks, value and use clause (its u below PS6's,
with its record of PS6's row PS6's stored one), PQ2's row in S21's S_spin (counted twice), S21's other six spin
parts S20's, and PQ2's change of 2^3P's 3F^o (Q_D) row alone (against the section with PQ1's 3P^o (Q_D) row and
PS6's 3F^o (Q_D) row); for S22, which left 2^3S unchanged, whose replaced values are S21's stored 2^3P E_VP (S14's),
E_SE and total, whose E_rad2 and E_rad3 are S5's, whose S_spin, S_HR and Q57 are S21's, and which changes nothing
but 2^3P's E_VP, E_SE and total (checked against the table with S8 to S21); and EP1's eight checks, value and use
clause (its u below W3's, with its record of W3's E4 W3's stored one), the E4 S22 used EP1's value and u, and the E4
it replaced EP1's record of W3's (E4 is not a second-order row, so the second-order section is S21's); for S23, which
left 2^3S unchanged, whose replaced values are S22's stored 2^3P E_SE and total, whose E_VP, E_rad2 and E_rad3 are
S22's unchanged, whose E4, S_HR and Q57 are S22's, and which changes nothing but 2^3P's E_SE and total (checked
against the table with S8 to S22); and PD1's eleven checks, values and use clauses (each row's u below the u of the
row in use, with its record of that row the row's stored one), PD1's two rows in S23's S_spin (each counted once),
S23's other five spin parts S22's, and PD1's change of 2^3P's 3D^o (Q_B) and 1D^o (Q_C) rows alone (against the
section with PQ2's 3F^o (Q_D) row, PS7's 3D^o row and PS1's 1D^o row); for S24, which left 2^3S unchanged, whose
replaced values are S23's stored 2^3P E_SE and total, whose E_VP, E_rad2 and E_rad3 are S23's unchanged, whose E4,
S_HR and Q57 are S23's, and which changes nothing but 2^3P's E_SE and total (checked against the table with S8 to
S23); and PQ3's ten checks, value and use clause (its u below PQ2's or its test 'fails', with its record of PQ2's
row PQ2's stored one), PQ3's row in S24's S_spin (counted twice), S24's other six spin parts S23's, and PQ3's change
of 2^3P's 3F^o (Q_D) row alone (against the section with PD1's rows and PQ2's 3F^o (Q_D) row).
"""

import argparse
import copy
import json
import sys
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c0_reassemble as c0  # noqa: E402

STATES = ("2^3S", "2^3P", "He+(1S)")
T5_ROW = {"E_SE": "$E^{(7)}_{\\rm SE}$", "E_VP": "$E^{(7)}_{\\rm VP}$", "E_rad2": "$E^{(7)}_{\\rm rad2}$",
          "E_rad3": "$E^{(7)}_{\\rm rad3}$"}
TERMS = ("E_SE", "E_VP", "E_rad2", "E_rad3")
M4 = {("E_VP", "2^3S"), ("E_rad2", "2^3S"), ("E_rad2", "He+(1S)")}  # C0 REPORT.md, M4 (terms of W5 only)
FIRST = {"E_SE": "compare_s6.py (He+); helium pending", "E_VP": "compare_s5.py", "E_rad2": "compare_s5.py",
         "E_rad3": "compare_s5.py", "total": "this script"}
STATUS = {"total": "preregistered (section 0: W5's total by our own derivation)",
          "term": "exploratory (section 0, H5's row: H5 set this entry beside its re-assembly before registration)",
          "He+": "outside H1 (He+); a check of the one-electron limit",
          "second": "not seen at registration: confirmatory by section 0's rule (an input of E_SE, E_VP)"}
# second-order rows: (state, our label, rule, our key, fragment of the record's quantity, M3 row?, first compared by)
SECOND = [
    ("2^3S", "S_HR", "SH2", None, "H_R' \\big|", False, "compare_sh1.py (SH2's row)"),
    ("2^3S", "3Pe (Q_B)", "SO1", "3Pe row", "Q^{\\prime i}_B", True, "compare_so1.py"),
    ("2^3S", "1Pe (Q_C)", "SO1", "1Pe row", "Q^{\\prime i}_C", True, "compare_so1.py"),
    ("2^3S", "3De (Q_D)", "SO1", "3De row", "Q^{ij}_D", False, "compare_so1.py"),
    ("2^3P", "S_HR", "SP3", None, "H_R' \\big|", False, "compare_sp2.py (SP3's row)"),
    ("2^3P", "3Po (Q_B)", "PS1", "3Po", "i\\epsilon^{ijk}Q^{\\prime j}_B\\big|n^3\\!P^k", True, "compare_ps1.py"),
    ("2^3P", "3Do (Q_B)", "PS1", "3Do", "Q^{\\prime j}_B\\big|n^3\\!D^{ij}", True, "compare_ps1.py"),
    ("2^3P", "1Po (Q_C)", "PS1", "1Po", "Q^{\\prime j}_C\\big|n^1\\!P^k", True, "compare_ps1.py"),
    ("2^3P", "1Do (Q_C)", "PS1", "1Do", "Q^{\\prime j}_C\\big|n^1\\!D^{ij}", True, "compare_ps1.py"),
    ("2^3P", "3Po (Q_D)", "PS2", "3Po", "Q^{ik}_D\\big|^3\\!P^k", False, "compare_ps2.py"),
    ("2^3P", "3Do (Q_D)", "PS2", "3Do", "i\\epsilon^{ikl} Q^{jk}_D", False, "compare_ps2.py"),
    ("2^3P", "3Fo (Q_D)", "PS2", "3Fo", "n^3\\!F^{ijk} \\big|Q^{ij}_D", False, "compare_ps2.py"),
]


S8_STATE = "2^3P"
S8_ROWS = ("E_VP", "E_SE", "total of the four")
S9_STATE = "2^3S"  # rule S9 (W5 run 29): the same rows of 2^3S, with Q57 of 2^3S from rule QS1
S10_STATE = "2^3P"  # rule S10 (W5 run 30): 2^3P's rows again, with Q57 of 2^3P from rule QP2 in place of QP1's
S11_STATE = "2^3P"  # rule S11 (W5 run 45): 2^3P's E_SE and total, with PT1's 3P^o and 1P^o spin rows in S_spin
S11_ROWS = ("E_SE", "total of the four")  # S11 does not change E_VP (it does not contain S_spin)
# second-order rows that rule PT1 (W5 run 44) supplies from run 45 on: (state, label) -> (rule, key, first compared by)
PT1_SECOND = {("2^3P", "3Po (Q_B)"): ("PT1", "3Po", "compare_pt1.py"),
              ("2^3P", "1Po (Q_C)"): ("PT1", "1Po", "compare_pt1.py")}
S12_STATE = "2^3P"  # rule S12 (W5 run 49): 2^3P's E_VP, E_SE and total, with rule SP5's S_HR in place of SP3's
# the second-order row that rule SP5 (W5 run 48) supplies from run 49 on; no script compared it with Table 3 before
SP5_SECOND = {("2^3P", "S_HR"): ("SP5", None, "this script (SP5's row; SP3's row: compare_sp2.py)")}
S13_STATES = ("2^3S", "2^3P")  # rule S13 (W5 run 51): both states' E_VP, E_SE and total, with rule SQ1's S_HR
# the second-order rows that rule SQ1 (W5 run 50) supplies from run 51 on; no script compared them with Tables 2, 3
SQ1_SECOND = {("2^3S", "S_HR"): ("SQ1", "2^3S", "this script (SQ1's row; SH2's row: compare_sh1.py)"),
              ("2^3P", "S_HR"): ("SQ1", "2^3P", "this script (SQ1's row; SP5's row: this script; "
                                               "SP3's row: compare_sp2.py)")}
S14_STATE = "2^3P"  # rule S14 (W5 run 53): 2^3P's E_VP, E_SE and total, with rule SP7's S_HR in place of SQ1's
# the second-order row that rule SP7 (W5 run 52) supplies from run 53 on; no script compared it with Table 3 before
SP7_SECOND = {("2^3P", "S_HR"): ("SP7", None, "this script (SP7's row; SQ1's and SP5's rows: this script; "
                                              "SP3's row: compare_sp2.py)")}
S15_STATE = "2^3P"  # rule S15 (W5 run 65): 2^3P's E_SE and total, with rule PS3's 3F^o (Q_D) row in S_spin
S15_ROWS = ("E_SE", "total of the four")  # S15 does not change E_VP (it does not contain S_spin)
S15_NEW = "S15 (rule PS3's 3Fo row)"  # the key of the S_spin that rule S15 used
# the second-order row that rule PS3 (W5 run 64) supplies from run 65 on; no script compared it with Table 3 before
PS3_SECOND = {("2^3P", "3Fo (Q_D)"): ("PS3", None, "this script (PS3's row; PS2's row: compare_ps2.py)")}
S16_STATE = "2^3P"  # rule S16 (W5 run 66): 2^3P's E_SE and total, with rule PS5's 3F^o (Q_D) row in S_spin
S16_ROWS = ("E_SE", "total of the four")  # S16 does not change E_VP (it does not contain S_spin)
S16_NEW = "S16 (rule PS5's 3Fo row)"  # the key of the S_spin that rule S16 used
# the second-order row that rule PS5 (W5 run 65) supplies from run 66 on; no script compared it with Table 3 before
PS5_SECOND = {("2^3P", "3Fo (Q_D)"): ("PS5", None, "this script (PS5's row; PS3's row: this script; PS2's row: "
                                                   "compare_ps2.py)")}
S17_STATE = "2^3P"  # rule S17 (W5 run 67): 2^3P's E_SE and total, with rule PS6's 3F^o (Q_D) row in S_spin
S17_ROWS = ("E_SE", "total of the four")  # S17 does not change E_VP (it does not contain S_spin)
S17_NEW = "S17 (rule PS6's 3Fo row)"  # the key of the S_spin that rule S17 used
# the second-order row that rule PS6 (W5 run 66) supplies from run 67 on; no script compared it with Table 3 before
PS6_SECOND = {("2^3P", "3Fo (Q_D)"): ("PS6", None, "this script (PS6's row; PS5's and PS3's rows: this script; "
                                                   "PS2's row: compare_ps2.py)")}
S18_STATE = "2^3P"  # rule S18 (W5 run 73): 2^3P's E_SE and total, with rule PS7's 3D^o (Q_B) row in S_spin
S18_ROWS = ("E_SE", "total of the four")  # S18 does not change E_VP (it does not contain S_spin)
S18_NEW = "S18 (rule PS7's 3Do row)"  # the key of the S_spin that rule S18 used
# the second-order row that rule PS7 (W5 run 72) supplies from run 73 on; no script compared it with Table 3 before
PS7_SECOND = {("2^3P", "3Do (Q_B)"): ("PS7", None, "this script (PS7's row; PS1's row: compare_ps1.py)")}
S19_STATE = "2^3P"  # rule S19 (W5 run 77): 2^3P's E_SE and total, with rule PT10's 3P^o and 1P^o rows in S_spin
S19_ROWS = ("E_SE", "total of the four")  # S19 does not change E_VP (it does not contain S_spin)
S19_NEW = "S19 (rule PT10's 3Po and 1Po rows)"  # the key of the S_spin that rule S19 used
# the second-order rows that rule PT10 (W5 run 76) supplies from run 77 on; no script compared them with Table 3 before
PT10_SECOND = {("2^3P", "3Po (Q_B)"): ("PT10", "3Po", "this script (PT10's row; PT1's row: compare_pt1.py)"),
               ("2^3P", "1Po (Q_C)"): ("PT10", "1Po", "this script (PT10's row; PT1's row: compare_pt1.py)")}
PT10_CHECKS = 11  # rule PT10's checks (1) to (5) and (6a) to (6f)
S20_STATE = "2^3P"  # rule S20 (W5 run 80): 2^3P's E_SE and total, with rule PQ1's 3P^o (Q_D) row in S_spin
S20_ROWS = ("E_SE", "total of the four")  # S20 does not change E_VP (it does not contain S_spin)
S20_NEW = "S20 (rule PQ1's 3Po (Q_D) row)"  # the key of the S_spin that rule S20 used
# the second-order row that rule PQ1 (W5 run 79) supplies from run 80 on; no script compared it with Table 3 before
PQ1_SECOND = {("2^3P", "3Po (Q_D)"): ("PQ1", None, "this script (PQ1's row; PS2's row: compare_ps2.py)")}
PQ1_CHECKS = 9  # rule PQ1's checks (1) to (9)
S21_STATE = "2^3P"  # rule S21 (W5 run 83): 2^3P's E_SE and total, with rule PQ2's 3F^o (Q_D) row in S_spin
S21_ROWS = ("E_SE", "total of the four")  # S21 does not change E_VP (it does not contain S_spin)
S21_NEW = "S21 (rule PQ2's 3Fo (Q_D) row)"  # the key of the S_spin that rule S21 used
# the second-order row that rule PQ2 (W5 run 82) supplies from run 83 on; no script compared it with Table 3 before
PQ2_SECOND = {("2^3P", "3Fo (Q_D)"): ("PQ2", None, "this script (PQ2's row; PS6's, PS5's and PS3's rows: this "
                                                   "script; PS2's row: compare_ps2.py)")}
PQ2_CHECKS = 9  # rule PQ2's checks (1) to (9)
S22_STATE = "2^3P"  # rule S22 (W5 run 85): 2^3P's E_VP, E_SE and total, with rule EP1's E4 in place of W3's D1P E4
S22_ROWS = S8_ROWS  # S22 changes E_VP too (E4 enters E_SE and E_VP)
S22_E4 = "S22 (rule EP1's E4)"  # the key of the E4 that rule S22 used
S22_E4_REPLACED = "W3's rule D1P (as S5 to S21)"  # the key of the E4 that rule S22 replaced
EP1_CHECKS = 8  # rule EP1's checks (1) to (8)
S23_STATE = "2^3P"  # rule S23 (W5 run 89): 2^3P's E_SE and total, with rule PD1's 3D^o and 1D^o rows in S_spin
S23_ROWS = ("E_SE", "total of the four")  # S23 does not change E_VP (it does not contain S_spin)
S23_NEW = "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"  # the key of the S_spin that rule S23 used
# the second-order rows that rule PD1 (W5 run 88) supplies from run 89 on; no script compared them with Table 3 before
PD1_SECOND = {("2^3P", "3Do (Q_B)"): ("PD1", "3Do", "this script (PD1's row; PS7's row: this script; PS1's row: "
                                                    "compare_ps1.py)"),
              ("2^3P", "1Do (Q_C)"): ("PD1", "1Do", "this script (PD1's row; PS1's row: compare_ps1.py)")}
PD1_CHECKS = 11  # rule PD1's checks (0) to (6), and (7) and (8) for each row
PD1_IN_USE = {"3Do": "PS7", "1Do": "PS1"}  # the rows PD1's replace, as PD1 names them
S24_STATE = "2^3P"  # rule S24 (W5 run 92): 2^3P's E_SE and total, with rule PQ3's 3F^o (Q_D) row in S_spin
S24_ROWS = ("E_SE", "total of the four")  # S24 does not change E_VP (it does not contain S_spin)
S24_NEW = "S24 (rule PQ3's 3Fo (Q_D) row)"  # the key of the S_spin that rule S24 used
# the second-order row that rule PQ3 (W5 run 91) supplies from run 92 on; no script compared it with Table 3 before
PQ3_SECOND = {("2^3P", "3Fo (Q_D)"): ("PQ3", None, "this script (PQ3's row; PQ2's, PS6's, PS5's and PS3's rows: "
                                                   "this script; PS2's row: compare_ps2.py)")}
PQ3_CHECKS = 10  # rule PQ3's checks (0) to (9)


def overlay_rule(s5, s6, s7, sx, state):
    """Copies of rules S5, S6 and S7's values with one state's E_VP, E_SE (A, u_num_A) and total (A_T, its joint
    u_num, its terms) replaced by rule sx's (S8 for 2^3P, S9 for 2^3S). Nothing else changes (E_rad2, E_rad3, B
    and u(B) do not depend on Q57)."""
    s5c, s6c, s7c = copy.deepcopy(s5), copy.deepcopy(s6), copy.deepcopy(s7)
    v = sx["values"][state]
    s5c["values"][state]["E_VP"].update(value=v["terms"]["E_VP"]["value"], u_num=v["terms"]["E_VP"]["u_num"])
    s6c["values"][state].update(A=v["E_SE"]["A"], u_num_A=v["E_SE"]["u_num_A"])
    s7c["values"][state].update(A_T=v["total"]["A_T"], u_num_A_T_joint=v["total"]["u_num_A_T_joint"],
                                terms={t: {"value": v["terms"][t]["value"], "u_num": v["terms"][t]["u_num"]}
                                       for t in TERMS})
    return s5c, s6c, s7c


def overlay_s8(s5, s6, s7, s8):
    return overlay_rule(s5, s6, s7, s8, S8_STATE)


def overlay_s9(s5, s6, s7, s9):
    return overlay_rule(s5, s6, s7, s9, S9_STATE)


def overlay_s10(s5, s6, s7, s10):
    return overlay_rule(s5, s6, s7, s10, S10_STATE)


def overlay_s11(s5, s6, s7, s11):
    """As overlay_rule, with rule S11's 2^3P values; its E_VP is S10's unchanged (s11_guards checks that)."""
    return overlay_rule(s5, s6, s7, s11, S11_STATE)


def overlay_s12(s5, s6, s7, s12):
    """As overlay_rule, with rule S12's 2^3P values (E_VP, E_SE and total all change with S_HR)."""
    return overlay_rule(s5, s6, s7, s12, S12_STATE)


def overlay_s13(s5, s6, s7, s13):
    """As overlay_rule, with rule S13's values of both helium states (E_VP, E_SE and total change with S_HR). A state
    S13 left unchanged (a string, not values) is skipped here; s13_guards then stops the script."""
    o = (s5, s6, s7)
    for st in S13_STATES:
        if isinstance(s13["values"][st], dict):
            o = overlay_rule(*o, s13, st)
    return o


def overlay_s14(s5, s6, s7, s14):
    """As overlay_rule, with rule S14's 2^3P values (E_VP, E_SE and total change with S_HR). If S14 left 2^3P
    unchanged (a string, not values), nothing is overlaid; s14_guards then stops the script."""
    if isinstance(s14["values"][S14_STATE], dict):
        return overlay_rule(s5, s6, s7, s14, S14_STATE)
    return s5, s6, s7


def overlay_s15(s5, s6, s7, s15):
    """As overlay_rule, with rule S15's 2^3P values; its E_VP is S14's unchanged (s15_guards checks that). If S15 left
    2^3P unchanged (a string, not values), nothing is overlaid; s15_guards then stops the script."""
    if isinstance(s15["values"][S15_STATE], dict):
        return overlay_rule(s5, s6, s7, s15, S15_STATE)
    return s5, s6, s7


def overlay_s16(s5, s6, s7, s16):
    """As overlay_rule, with rule S16's 2^3P values; its E_VP is S14's unchanged (s16_guards checks that). If S16 left
    2^3P unchanged (a string, not values), nothing is overlaid; s16_guards then stops the script."""
    if isinstance(s16["values"][S16_STATE], dict):
        return overlay_rule(s5, s6, s7, s16, S16_STATE)
    return s5, s6, s7


def overlay_s17(s5, s6, s7, s17):
    """As overlay_rule, with rule S17's 2^3P values; its E_VP is S14's unchanged (s17_guards checks that). If S17 left
    2^3P unchanged (a string, not values), nothing is overlaid; s17_guards then stops the script."""
    if isinstance(s17["values"][S17_STATE], dict):
        return overlay_rule(s5, s6, s7, s17, S17_STATE)
    return s5, s6, s7


def overlay_s18(s5, s6, s7, s18):
    """As overlay_rule, with rule S18's 2^3P values; its E_VP is S14's unchanged (s18_guards checks that). If S18 left
    2^3P unchanged (a string, not values), nothing is overlaid; s18_guards then stops the script."""
    if isinstance(s18["values"][S18_STATE], dict):
        return overlay_rule(s5, s6, s7, s18, S18_STATE)
    return s5, s6, s7


def overlay_s19(s5, s6, s7, s19):
    """As overlay_rule, with rule S19's 2^3P values; its E_VP is S14's unchanged (s19_guards checks that). If S19 left
    2^3P unchanged (a string, not values), nothing is overlaid; s19_guards then stops the script."""
    if isinstance(s19["values"][S19_STATE], dict):
        return overlay_rule(s5, s6, s7, s19, S19_STATE)
    return s5, s6, s7


def overlay_s20(s5, s6, s7, s20):
    """As overlay_rule, with rule S20's 2^3P values; its E_VP is S14's unchanged (s20_guards checks that). If S20 left
    2^3P unchanged (a string, not values), nothing is overlaid; s20_guards then stops the script."""
    if isinstance(s20["values"][S20_STATE], dict):
        return overlay_rule(s5, s6, s7, s20, S20_STATE)
    return s5, s6, s7


def overlay_s21(s5, s6, s7, s21):
    """As overlay_rule, with rule S21's 2^3P values; its E_VP is S14's unchanged (s21_guards checks that). If S21 left
    2^3P unchanged (a string, not values), nothing is overlaid; s21_guards then stops the script."""
    if isinstance(s21["values"][S21_STATE], dict):
        return overlay_rule(s5, s6, s7, s21, S21_STATE)
    return s5, s6, s7


def overlay_s22(s5, s6, s7, s22):
    """As overlay_rule, with rule S22's 2^3P values (E_VP, E_SE and total change with E4). If S22 left 2^3P unchanged
    (a string, not values), nothing is overlaid; s22_guards then stops the script."""
    if isinstance(s22["values"][S22_STATE], dict):
        return overlay_rule(s5, s6, s7, s22, S22_STATE)
    return s5, s6, s7


def overlay_s23(s5, s6, s7, s23):
    """As overlay_rule, with rule S23's 2^3P values; its E_VP is S22's unchanged (s23_guards checks that). If S23 left
    2^3P unchanged (a string, not values), nothing is overlaid; s23_guards then stops the script."""
    if isinstance(s23["values"][S23_STATE], dict):
        return overlay_rule(s5, s6, s7, s23, S23_STATE)
    return s5, s6, s7


def overlay_s24(s5, s6, s7, s24):
    """As overlay_rule, with rule S24's 2^3P values; its E_VP is S23's (and S22's) unchanged (s24_guards checks
    that). If S24 left 2^3P unchanged (a string, not values), nothing is overlaid; s24_guards then stops the script."""
    if isinstance(s24["values"][S24_STATE], dict):
        return overlay_rule(s5, s6, s7, s24, S24_STATE)
    return s5, s6, s7


def mark_rule(rows, state, rule):
    """Label the rows of one state that take rule S8's or S9's values."""
    for r in rows:
        if r["state"] == state and r["row"] in S8_ROWS:
            r["rule"] = rule
            if r.get("first_compared_by") == FIRST["E_VP"]:
                r["first_compared_by"] = f"this script ({rule}'s value; S5's value: compare_s5.py)"
    return rows


def mark_s8(rows):
    return mark_rule(rows, S8_STATE, "S8")


def mark_s9(rows):
    return mark_rule(rows, S9_STATE, "S9")


def mark_s10(rows):
    """Label 2^3P's rows that take rule S10's values (after mark_s8, whose labels they replace)."""
    for r in rows:
        if r["state"] == S10_STATE and r["row"] in S8_ROWS:
            r["rule"] = "S10"
            if r.get("first_compared_by", "").startswith("this script (S8's value"):
                r["first_compared_by"] = "this script (S10's value; S8's value: this script; S5's value: compare_s5.py)"
    return rows


def mark_s11(rows):
    """Label 2^3P's E_SE and total rows that take rule S11's values (after mark_s10, whose labels they replace)."""
    for r in rows:
        if r["state"] == S11_STATE and r["row"] in S11_ROWS:
            r["rule"] = "S11"
    return rows


def mark_s12(rows):
    """Label 2^3P's E_VP, E_SE and total rows that take rule S12's values (after mark_s11, whose labels they replace)."""
    for r in rows:
        if r["state"] == S12_STATE and r["row"] in S8_ROWS:
            r["rule"] = "S12"
            if r.get("first_compared_by", "").startswith("this script (S10's value"):
                r["first_compared_by"] = ("this script (S12's value; S10's and S8's values: this script; "
                                          "S5's value: compare_s5.py)")
    return rows


def mark_s13(rows):
    """Label both states' E_VP, E_SE and total rows that take rule S13's values (after mark_s9 and mark_s12)."""
    for r in rows:
        if r["state"] in S13_STATES and r["row"] in S8_ROWS:
            r["rule"] = "S13"
            first = r.get("first_compared_by", "")
            if first.startswith("this script (S12's value"):
                r["first_compared_by"] = ("this script (S13's value; S12's, S10's and S8's values: this script; "
                                          "S5's value: compare_s5.py)")
            elif first.startswith("this script (S9's value"):
                r["first_compared_by"] = "this script (S13's value; S9's value: this script; S5's value: compare_s5.py)"
    return rows


def mark_s14(rows):
    """Label 2^3P's E_VP, E_SE and total rows that take rule S14's values (after mark_s13, whose labels they replace)."""
    for r in rows:
        if r["state"] == S14_STATE and r["row"] in S8_ROWS:
            r["rule"] = "S14"
            if r.get("first_compared_by", "").startswith("this script (S13's value"):
                r["first_compared_by"] = ("this script (S14's value; S13's, S12's, S10's and S8's values: this "
                                          "script; S5's value: compare_s5.py)")
    return rows


def mark_s15(rows):
    """Label 2^3P's E_SE and total rows that take rule S15's values (after mark_s14, whose labels they replace)."""
    for r in rows:
        if r["state"] == S15_STATE and r["row"] in S15_ROWS:
            r["rule"] = "S15"
    return rows


def mark_s16(rows):
    """Label 2^3P's E_SE and total rows that take rule S16's values (after mark_s15, whose labels they replace)."""
    for r in rows:
        if r["state"] == S16_STATE and r["row"] in S16_ROWS:
            r["rule"] = "S16"
    return rows


def mark_s17(rows):
    """Label 2^3P's E_SE and total rows that take rule S17's values (after mark_s16, whose labels they replace)."""
    for r in rows:
        if r["state"] == S17_STATE and r["row"] in S17_ROWS:
            r["rule"] = "S17"
    return rows


def mark_s18(rows):
    """Label 2^3P's E_SE and total rows that take rule S18's values (after mark_s17, whose labels they replace)."""
    for r in rows:
        if r["state"] == S18_STATE and r["row"] in S18_ROWS:
            r["rule"] = "S18"
    return rows


def mark_s19(rows):
    """Label 2^3P's E_SE and total rows that take rule S19's values (after mark_s18, whose labels they replace)."""
    for r in rows:
        if r["state"] == S19_STATE and r["row"] in S19_ROWS:
            r["rule"] = "S19"
    return rows


def mark_s20(rows):
    """Label 2^3P's E_SE and total rows that take rule S20's values (after mark_s19, whose labels they replace)."""
    for r in rows:
        if r["state"] == S20_STATE and r["row"] in S20_ROWS:
            r["rule"] = "S20"
    return rows


def mark_s21(rows):
    """Label 2^3P's E_SE and total rows that take rule S21's values (after mark_s20, whose labels they replace)."""
    for r in rows:
        if r["state"] == S21_STATE and r["row"] in S21_ROWS:
            r["rule"] = "S21"
    return rows


def mark_s22(rows):
    """Label 2^3P's E_VP, E_SE and total rows that take rule S22's values (after mark_s21 and mark_s14, whose labels
    they replace)."""
    for r in rows:
        if r["state"] == S22_STATE and r["row"] in S22_ROWS:
            r["rule"] = "S22"
            if r.get("first_compared_by", "").startswith("this script (S14's value"):
                r["first_compared_by"] = ("this script (S22's value; S14's, S13's, S12's, S10's and S8's values: this "
                                          "script; S5's value: compare_s5.py)")
    return rows


def mark_s23(rows):
    """Label 2^3P's E_SE and total rows that take rule S23's values (after mark_s22, whose labels they replace); the
    E_VP row keeps S22's."""
    for r in rows:
        if r["state"] == S23_STATE and r["row"] in S23_ROWS:
            r["rule"] = "S23"
    return rows


def mark_s24(rows):
    """Label 2^3P's E_SE and total rows that take rule S24's values (after mark_s23, whose labels they replace); the
    E_VP row keeps S22's."""
    for r in rows:
        if r["state"] == S24_STATE and r["row"] in S24_ROWS:
            r["rule"] = "S24"
    return rows


def rule_guards(sx, rule, state, s5, s6, s7, trows, trows0, pending, pending0):
    """The rule's guards pass; the values it says it replaces are S5's, S6's and S7's stored ones; it changes
    nothing but the state's E_VP, E_SE and total (trows0, pending0: the table without this rule)."""
    v = sx["values"][state]
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    rep = close(v["terms"]["E_VP"]["replaces"], s5["values"][state]["E_VP"]["value"])
    rep = rep and close(v["terms"]["E_SE"]["replaces"], s6["values"][state]["A"])
    rep = rep and close(v["total"]["replaces_A_T"], s7["values"][state]["A_T"])
    rep = rep and all(close(v["terms"][t]["value"], s5["values"][state][t]["value"]) for t in ("E_rad2", "E_rad3"))
    rep = rep and close(v["E_SE"]["B"], s6["values"][state]["B"]) and v["E_SE"]["u_B"] == s6["values"][state]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows0) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending0) if a["A"] != b["A"])
    allowed = {f"{r} {state}" for r in S8_ROWS} | {f"{r} {state} (pending)" for r in S8_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows0]
    return {f"{rule} guards": sx["all_guards_pass"] is True and sx["rule"] == rule,
            f"{rule} replaces S5's, S6's and S7's stored {state} values": bool(rep),
            f"{rule} changes only {state}'s E_VP, E_SE and total": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def s8_guards(s8, s5, s6, s7, trows, trows0, pending, pending0):
    return rule_guards(s8, "S8", S8_STATE, s5, s6, s7, trows, trows0, pending, pending0)


def s9_guards(s9, s5, s6, s7, trows, trows8, pending, pending8):
    return rule_guards(s9, "S9", S9_STATE, s5, s6, s7, trows, trows8, pending, pending8)


def s10_guards(s10, s8, s5, s6, trows, trows89, pending, pending89):
    """Rule S10's guards pass; the values it says it replaces are rule S8's stored 2^3P ones (E_rad2, E_rad3, B and
    u(B) are S5's and S6's); it changes nothing but 2^3P's E_VP, E_SE and total (trows89, pending89: the table with
    rules S8 and S9)."""
    st = S10_STATE
    v, v8 = s10["values"][st], s8["values"][st]
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    rep = close(v["terms"]["E_VP"]["replaces"], v8["terms"]["E_VP"]["value"])
    rep = rep and close(v["terms"]["E_SE"]["replaces"], v8["E_SE"]["A"])
    rep = rep and close(v["total"]["replaces_A_T"], v8["total"]["A_T"])
    rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
    rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows89) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending89) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S8_ROWS} | {f"{r} {st} (pending)" for r in S8_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows89]
    return {"S10 guards": s10["all_guards_pass"] is True and s10["rule"] == "S10",
            f"S10 replaces S8's stored {st} values": bool(rep),
            f"S10 changes only {st}'s E_VP, E_SE and total": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def s11_guards(s11, s10, s5, s6, trows, trows10, pending, pending10):
    """Rule S11's guards pass; the values it says it replaces are rule S10's stored 2^3P ones, its E_VP is S10's
    unchanged (E_rad2, E_rad3, B and u(B) are S5's and S6's); it changes nothing but 2^3P's E_SE and total
    (trows10, pending10: the table with rules S8 to S10)."""
    st = S11_STATE
    v, v10 = s11["values"][st], s10["values"][st]
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    rep = close(v["terms"]["E_SE"]["replaces"], v10["E_SE"]["A"])
    rep = rep and close(v["total"]["replaces_A_T"], v10["total"]["A_T"])
    rep = rep and v["terms"]["E_VP"]["value"] == v10["terms"]["E_VP"]["value"]
    rep = rep and v["terms"]["E_VP"]["u_num"] == v10["terms"]["E_VP"]["u_num"]
    rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
    rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows10) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending10) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S11_ROWS} | {f"{r} {st} (pending)" for r in S11_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows10]
    return {"S11 guards": s11["all_guards_pass"] is True and s11["rule"] == "S11",
            f"S11 replaces S10's stored {st} values and keeps its E_VP": bool(rep),
            f"S11 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pt1_guards(pt1, s11, srows, srows0):
    """PT1's checks pass; the two rows the table takes from PT1 are the ones rule S11 put in S_spin; only those two
    second-order rows change (srows0: the section with PS1's rows)."""
    ok = pt1["rule"] == "PT1" and len(pt1["checks"]) == 6 and all(c[0] is True for c in pt1["checks"].values())
    ok = ok and all(pt1["rows"][key]["check9"] is True for _, key, _ in PT1_SECOND.values())
    parts = {p["row"]: p for p in s11["values"][S11_STATE]["S_spin"]["S11"]["parts"]}
    same = all(parts[label]["rule"] == "PT1" and parts[label]["value"] == pt1["rows"][key]["value"]
               and parts[label]["u"] == pt1["rows"][key]["u"] for (_, label), (_, key, _) in PT1_SECOND.items())
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows0) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows0]
    return {"PT1 checks and values": bool(ok),
            "PT1's two rows in the table are the ones S11 used": bool(same),
            "PT1 changes only 2^3P's 3Po (Q_B) and 1Po (Q_C) rows": same_rows and changed == set(PT1_SECOND)}


def s12_guards(s12, s11, s10, s5, s6, trows, trows11, pending, pending11):
    """Rule S12's guards pass; the values it says it replaces are rule S11's stored E_SE and total and rule S10's
    stored E_VP (which S11 kept); E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but 2^3P's E_VP,
    E_SE and total (trows11, pending11: the table with rules S8 to S11)."""
    st = S12_STATE
    v, v11, v10 = s12["values"][st], s11["values"][st], s10["values"][st]
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    rep = close(v["terms"]["E_SE"]["replaces"], v11["E_SE"]["A"])
    rep = rep and close(v["total"]["replaces_A_T"], v11["total"]["A_T"])
    rep = rep and v["total"]["replaces_u_num_joint"] == v11["total"]["u_num_A_T_joint"]
    rep = rep and close(v["terms"]["E_VP"]["replaces"], v10["terms"]["E_VP"]["value"])
    rep = rep and v11["terms"]["E_VP"]["value"] == v10["terms"]["E_VP"]["value"]
    rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
    rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows11) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending11) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S8_ROWS} | {f"{r} {st} (pending)" for r in S8_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows11]
    return {"S12 guards": s12["all_guards_pass"] is True and s12["rule"] == "S12",
            f"S12 replaces S11's stored {st} E_SE and total and S10's E_VP": bool(rep),
            f"S12 changes only {st}'s E_VP, E_SE and total": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def sp5_guards(sp5, s12, srows, srows_prev):
    """SP5's six checks pass and it has a value; the S_HR row the table takes from SP5 is the value and u rule S12
    used (S12 did not widen it); only that second-order row changes (srows_prev: the section with SP3's row)."""
    checks = sp5.get("checks", {})
    ok = (sp5["rule"] == "SP5" and len(checks) == 6 and all(c is True for c in checks.values())
          and sp5.get("value") is not None and sp5.get("u") is not None)
    used = s12["values"][S12_STATE]["S_HR"]
    same = (used["S12 (rule SP5)"]["value"] == sp5["value"] and used["S12 (rule SP5)"]["u"] == sp5["u"]
            and used["use rule"]["widened"] is False)
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"SP5 checks and value": bool(ok),
            "SP5's S_HR row in the table is the value and u S12 used": bool(same),
            "SP5 changes only 2^3P's S_HR row": same_rows and changed == set(SP5_SECOND)}


def s13_guards(s13, s12, s9, s5, s6, trows, trows12, pending, pending12):
    """Rule S13's guards pass; it replaced S_HR in both states; the values it says it replaces are rule S12's stored
    2^3P ones and rule S9's stored 2^3S ones; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but
    both states' E_VP, E_SE and total (trows12, pending12: the table with rules S8 to S12)."""
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    both = all(isinstance(s13["values"][st], dict) for st in S13_STATES)
    rep = both
    for st, prev in (("2^3P", s12), ("2^3S", s9)):
        if not rep:
            break
        v, vp = s13["values"][st], prev["values"][st]
        rep = rep and v.get("replaces_rule") == prev["rule"]
        rep = rep and close(v["terms"]["E_VP"]["replaces"], vp["terms"]["E_VP"]["value"])
        rep = rep and close(v["terms"]["E_SE"]["replaces"], vp["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], vp["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == vp["total"]["u_num_A_T_joint"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows12) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending12) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S8_ROWS for st in S13_STATES} | {
        f"{r} {st} (pending)" for r in S8_ROWS for st in S13_STATES}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows12]
    return {"S13 guards": s13["all_guards_pass"] is True and s13["rule"] == "S13",
            "S13 replaced S_HR in both states": bool(both),
            "S13 replaces S12's stored 2^3P values and S9's stored 2^3S values": bool(rep),
            "S13 changes only the E_VP, E_SE and total of 2^3S and 2^3P": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def sq1_guards(sq1, s13, srows, srows_prev):
    """SQ1's guards pass and it has both values; the two S_HR rows the table takes from SQ1 are the values and u rule
    S13 used (S13 did not widen them); only those two second-order rows change (srows_prev: the section with SP5's
    and SH2's rows)."""
    ok = sq1["rule"] == "SQ1" and sq1["all_guards_pass"] is True and all(
        sq1["states"][st]["errors"] == [] and sq1["states"][st].get("value") is not None
        and sq1["states"][st].get("u") is not None for st in S13_STATES)
    same = True
    for st in S13_STATES:
        used = s13["values"][st]["S_HR"] if isinstance(s13["values"][st], dict) else None
        same = same and used is not None and used["S13 (rule SQ1)"] == {
            "value": sq1["states"][st]["value"], "u": sq1["states"][st]["u"]} and used["use rule"]["widened"] is False
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"SQ1 guards and values": bool(ok),
            "SQ1's two S_HR rows in the table are the values and u S13 used": bool(same),
            "SQ1 changes only the S_HR rows of 2^3S and 2^3P": same_rows and changed == set(SQ1_SECOND)}


def s14_guards(s14, s13, s5, s6, trows, trows13, pending, pending13):
    """Rule S14's guards pass; it replaced S_HR of 2^3P and left 2^3S unchanged; the values it says it replaces are
    rule S13's stored 2^3P ones; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but 2^3P's E_VP,
    E_SE and total (trows13, pending13: the table with rules S8 to S13)."""
    st = S14_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, other = s14["values"][st], s14["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done
    if rep:
        vp = s13["values"][st]
        rep = v.get("replaces_rule") == "S13"
        rep = rep and close(v["terms"]["E_VP"]["replaces"], vp["terms"]["E_VP"]["value"])
        rep = rep and close(v["terms"]["E_SE"]["replaces"], vp["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], vp["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == vp["total"]["u_num_A_T_joint"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows13) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending13) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S8_ROWS} | {f"{r} {st} (pending)" for r in S8_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows13]
    return {"S14 guards": s14["all_guards_pass"] is True and s14["rule"] == "S14",
            "S14 replaced S_HR of 2^3P and left 2^3S unchanged": bool(done),
            "S14 replaces S13's stored 2^3P values": bool(rep),
            f"S14 changes only {st}'s E_VP, E_SE and total": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def sp7_guards(sp7, s14, srows, srows_prev):
    """SP7's nine checks pass and it has a value; the S_HR row the table takes from SP7 is the value and u rule S14
    used (S14 did not widen it); only that second-order row changes (srows_prev: the section with SQ1's rows)."""
    checks = sp7.get("checks", {})
    ok = (sp7["rule"] == "SP7" and len(checks) == 9 and all(c is True for c in checks.values())
          and sp7.get("value") is not None and sp7.get("u") is not None)
    v = s14["values"][S14_STATE]
    used = v["S_HR"] if isinstance(v, dict) else None
    same = (used is not None and used["S14 (rule SP7)"] == {"value": sp7["value"], "u": sp7["u"]}
            and used["use rule"]["widened"] is False)
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"SP7 checks and value": bool(ok),
            "SP7's S_HR row in the table is the value and u S14 used": bool(same),
            "SP7 changes only 2^3P's S_HR row": same_rows and changed == set(SP7_SECOND)}


def s15_guards(s15, s14, s5, s6, trows, trows14, pending, pending14):
    """Rule S15's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S14's stored 2^3P E_SE
    and total, and its E_VP is S14's unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but
    2^3P's E_SE and total (trows14, pending14: the table with rules S8 to S14)."""
    st = S15_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v14, other = s15["values"][st], s14["values"][st], s15["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v14, dict)
    if rep:
        rep = v.get("replaces_rule") == "S14"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v14["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v14["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v14["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v14["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v14["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows14) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending14) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S15_ROWS} | {f"{r} {st} (pending)" for r in S15_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows14]
    return {"S15 guards": s15["all_guards_pass"] is True and s15["rule"] == "S15",
            "S15 changed 2^3P and left 2^3S unchanged": bool(done),
            "S15 replaces S14's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S15 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def ps3_guards(ps3, s15, srows, srows_prev):
    """PS3's seven checks pass and it has a value; the 3F^o (Q_D) row the table takes from PS3 is the value and u rule
    S15 put in S_spin (counted twice); only that second-order row changes (srows_prev: the section with PS2's row)."""
    checks = ps3.get("checks", {})
    ok = (ps3["rule"] == "PS3" and len(checks) == 7 and all(c is True for c in checks.values())
          and ps3.get("has_value") is True and ps3.get("value") is not None and ps3.get("u") is not None)
    v = s15["values"][S15_STATE]
    parts = v["S_spin"][S15_NEW]["parts"] if isinstance(v, dict) else []
    hit = [p for p in parts if p["row"] == "3Fo (Q_D)"]
    same = hit == [{"row": "3Fo (Q_D)", "rule": "PS3", "factor": 2, "value": ps3["value"], "u": ps3["u"]}]
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PS3 checks and value": bool(ok),
            "PS3's 3Fo (Q_D) row in the table is the value and u S15 used": bool(same),
            "PS3 changes only 2^3P's 3Fo (Q_D) row": same_rows and changed == set(PS3_SECOND)}


def s16_guards(s16, s15, s5, s6, trows, trows15, pending, pending15):
    """Rule S16's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S15's stored 2^3P E_SE
    and total, and its E_VP is S15's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows15, pending15: the table with rules S8 to S15)."""
    st = S16_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v15, other = s16["values"][st], s15["values"][st], s16["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v15, dict)
    if rep:
        rep = v.get("replaces_rule") == "S15"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v15["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v15["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v15["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v15["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v15["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows15) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending15) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S16_ROWS} | {f"{r} {st} (pending)" for r in S16_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows15]
    return {"S16 guards": s16["all_guards_pass"] is True and s16["rule"] == "S16",
            "S16 changed 2^3P and left 2^3S unchanged": bool(done),
            "S16 replaces S15's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S16 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def ps5_guards(ps5, s16, srows, srows_prev):
    """PS5's seven checks pass and it has a value; the 3F^o (Q_D) row the table takes from PS5 is the value and u rule
    S16 put in S_spin (counted twice); only that second-order row changes (srows_prev: the section with PS3's row)."""
    checks = ps5.get("checks", {})
    ok = (ps5["rule"] == "PS5" and len(checks) == 7 and all(c is True for c in checks.values())
          and ps5.get("has_value") is True and ps5.get("value") is not None and ps5.get("u") is not None)
    v = s16["values"][S16_STATE]
    parts = v["S_spin"][S16_NEW]["parts"] if isinstance(v, dict) else []
    hit = [p for p in parts if p["row"] == "3Fo (Q_D)"]
    same = hit == [{"row": "3Fo (Q_D)", "rule": "PS5", "factor": 2, "value": ps5["value"], "u": ps5["u"]}]
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PS5 checks and value": bool(ok),
            "PS5's 3Fo (Q_D) row in the table is the value and u S16 used": bool(same),
            "PS5 changes only 2^3P's 3Fo (Q_D) row": same_rows and changed == set(PS5_SECOND)}


def s17_guards(s17, s16, s5, s6, trows, trows16, pending, pending16):
    """Rule S17's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S16's stored 2^3P E_SE
    and total, and its E_VP is S16's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows16, pending16: the table with rules S8 to S16)."""
    st = S17_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v16, other = s17["values"][st], s16["values"][st], s17["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v16, dict)
    if rep:
        rep = v.get("replaces_rule") == "S16"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v16["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v16["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v16["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v16["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v16["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows16) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending16) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S17_ROWS} | {f"{r} {st} (pending)" for r in S17_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows16]
    return {"S17 guards": s17["all_guards_pass"] is True and s17["rule"] == "S17",
            "S17 changed 2^3P and left 2^3S unchanged": bool(done),
            "S17 replaces S16's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S17 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def ps6_guards(ps6, s17, srows, srows_prev):
    """PS6's seven checks pass and it has a value; the 3F^o (Q_D) row the table takes from PS6 is the value and u rule
    S17 put in S_spin (counted twice); only that second-order row changes (srows_prev: the section with PS5's row)."""
    checks = ps6.get("checks", {})
    ok = (ps6["rule"] == "PS6" and len(checks) == 7 and all(c is True for c in checks.values())
          and ps6.get("has_value") is True and ps6.get("value") is not None and ps6.get("u") is not None)
    v = s17["values"][S17_STATE]
    parts = v["S_spin"][S17_NEW]["parts"] if isinstance(v, dict) else []
    hit = [p for p in parts if p["row"] == "3Fo (Q_D)"]
    same = hit == [{"row": "3Fo (Q_D)", "rule": "PS6", "factor": 2, "value": ps6["value"], "u": ps6["u"]}]
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PS6 checks and value": bool(ok),
            "PS6's 3Fo (Q_D) row in the table is the value and u S17 used": bool(same),
            "PS6 changes only 2^3P's 3Fo (Q_D) row": same_rows and changed == set(PS6_SECOND)}


def s18_guards(s18, s17, s5, s6, trows, trows17, pending, pending17):
    """Rule S18's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S17's stored 2^3P E_SE
    and total, and its E_VP is S17's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows17, pending17: the table with rules S8 to S17)."""
    st = S18_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v17, other = s18["values"][st], s17["values"][st], s18["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v17, dict)
    if rep:
        rep = v.get("replaces_rule") == "S17"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v17["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v17["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v17["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v17["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v17["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows17) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending17) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S18_ROWS} | {f"{r} {st} (pending)" for r in S18_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows17]
    return {"S18 guards": s18["all_guards_pass"] is True and s18["rule"] == "S18",
            "S18 changed 2^3P and left 2^3S unchanged": bool(done),
            "S18 replaces S17's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S18 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def ps7_guards(ps7, s18, s17, srows, srows_prev):
    """PS7's seven checks pass and it has a value; the 3D^o (Q_B) row the table takes from PS7 is the value and u rule
    S18 put in S_spin (counted once), and S18's other six parts are S17's stored ones (so the table's other 2^3P spin
    rows, PS6's 3F^o among them, are the ones S18 used); only that second-order row changes (srows_prev: the section
    with PS6's 3F^o row and PS1's 3D^o row)."""
    checks = ps7.get("checks", {})
    ok = (ps7["rule"] == "PS7" and len(checks) == 7 and all(c is True for c in checks.values())
          and ps7.get("has_value") is True and ps7.get("value") is not None and ps7.get("u") is not None)
    v, v17 = s18["values"][S18_STATE], s17["values"][S17_STATE]
    parts = v["S_spin"][S18_NEW]["parts"] if isinstance(v, dict) else []
    parts17 = v17["S_spin"][S17_NEW]["parts"] if isinstance(v17, dict) else []
    hit = [p for p in parts if p["row"] == "3Do (Q_B)"]
    same = hit == [{"row": "3Do (Q_B)", "rule": "PS7", "factor": 1, "value": ps7["value"], "u": ps7["u"]}]
    rest = (len(parts) == len(parts17) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts17]
            and [p for p in parts if p["row"] != "3Do (Q_B)"] == [p for p in parts17 if p["row"] != "3Do (Q_B)"])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PS7 checks and value": bool(ok),
            "PS7's 3Do (Q_B) row in the table is the value and u S18 used": bool(same),
            "S18's other six spin parts are S17's": bool(rest),
            "PS7 changes only 2^3P's 3Do (Q_B) row": same_rows and changed == set(PS7_SECOND)}


def s19_guards(s19, s18, s5, s6, trows, trows18, pending, pending18):
    """Rule S19's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S18's stored 2^3P E_SE
    and total, and its E_VP is S18's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows18, pending18: the table with rules S8 to S18)."""
    st = S19_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v18, other = s19["values"][st], s18["values"][st], s19["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v18, dict)
    if rep:
        rep = v.get("replaces_rule") == "S18"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v18["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v18["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v18["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v18["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v18["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows18) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending18) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S19_ROWS} | {f"{r} {st} (pending)" for r in S19_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows18]
    return {"S19 guards": s19["all_guards_pass"] is True and s19["rule"] == "S19",
            "S19 changed 2^3P and left 2^3S unchanged": bool(done),
            "S19 replaces S18's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S19 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pt10_guards(pt10, s19, s18, srows, srows_prev):
    """PT10's eleven checks pass and both its rows have a value with check (9) passing; the 3P^o (Q_B) and 1P^o (Q_C)
    rows the table takes from PT10 are the values and u rule S19 put in S_spin (each counted once), and S19's other
    five parts are S18's stored ones (so the table's other 2^3P spin rows, PS7's 3D^o and PS6's 3F^o among them, are
    the ones S19 used); only those two second-order rows change (srows_prev: the section with PS7's 3D^o row and
    PT1's two rows)."""
    checks = pt10.get("checks", {})
    ok = (pt10.get("rule") == "PT10" and len(checks) == PT10_CHECKS
          and all(isinstance(c, list) and c[0] is True for c in checks.values()))
    ok = ok and all(pt10["rows"][key]["value"] is not None and pt10["rows"][key]["u"] is not None
                    and pt10["rows"][key]["check9"] is True for _, key, _ in PT10_SECOND.values())
    v, v18 = s19["values"][S19_STATE], s18["values"][S18_STATE]
    parts = v["S_spin"][S19_NEW]["parts"] if isinstance(v, dict) else []
    parts18 = v18["S_spin"][S18_NEW]["parts"] if isinstance(v18, dict) else []
    labels = [label for _, label in PT10_SECOND]
    hit = [p for p in parts if p["row"] in labels]
    same = hit == [{"row": label, "rule": "PT10", "factor": 1, "value": pt10["rows"][key]["value"],
                    "u": pt10["rows"][key]["u"]} for (_, label), (_, key, _) in PT10_SECOND.items()]
    rest = (len(parts) == len(parts18) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts18]
            and [p for p in parts if p["row"] not in labels] == [p for p in parts18 if p["row"] not in labels])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PT10 checks and values": bool(ok),
            "PT10's two rows in the table are the values and u S19 used": bool(same),
            "S19's other five spin parts are S18's": bool(rest),
            "PT10 changes only 2^3P's 3Po (Q_B) and 1Po (Q_C) rows": same_rows and changed == set(PT10_SECOND)}


def s20_guards(s20, s19, s5, s6, trows, trows19, pending, pending19):
    """Rule S20's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S19's stored 2^3P E_SE
    and total, and its E_VP is S19's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows19, pending19: the table with rules S8 to S19)."""
    st = S20_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v19, other = s20["values"][st], s19["values"][st], s20["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v19, dict)
    if rep:
        rep = v.get("replaces_rule") == "S19"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v19["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v19["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v19["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v19["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v19["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows19) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending19) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S20_ROWS} | {f"{r} {st} (pending)" for r in S20_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows19]
    return {"S20 guards": s20["all_guards_pass"] is True and s20["rule"] == "S20",
            "S20 changed 2^3P and left 2^3S unchanged": bool(done),
            "S20 replaces S19's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S20 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pq1_guards(pq1, s20, s19, srows, srows_prev):
    """PQ1's nine checks pass and it has a value; the 3P^o (Q_D) row the table takes from PQ1 is the value and u rule
    S20 put in S_spin (counted twice), and S20's other six parts are S19's stored ones (so the table's other 2^3P
    spin rows, PT10's two among them, are the ones S20 used); only that second-order row changes (srows_prev: the
    section with PT10's rows and PS2's 3P^o (Q_D) row)."""
    checks = pq1.get("checks", {})
    res = pq1.get("result", {})
    ok = (pq1.get("rule") == "PQ1" and pq1.get("row") == "3Po (Q_D)" and len(checks) == PQ1_CHECKS
          and all(isinstance(c, list) and c[0] is True for c in checks.values())
          and res.get("value") is not None and res.get("u") is not None)
    v, v19 = s20["values"][S20_STATE], s19["values"][S19_STATE]
    parts = v["S_spin"][S20_NEW]["parts"] if isinstance(v, dict) else []
    parts19 = v19["S_spin"][S19_NEW]["parts"] if isinstance(v19, dict) else []
    hit = [p for p in parts if p["row"] == "3Po (Q_D)"]
    same = hit == [{"row": "3Po (Q_D)", "rule": "PQ1", "factor": 2, "value": res.get("value"), "u": res.get("u")}]
    rest = (len(parts) == len(parts19) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts19]
            and [p for p in parts if p["row"] != "3Po (Q_D)"] == [p for p in parts19 if p["row"] != "3Po (Q_D)"])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PQ1 checks and value": bool(ok),
            "PQ1's 3Po (Q_D) row in the table is the value and u S20 used": bool(same),
            "S20's other six spin parts are S19's": bool(rest),
            "PQ1 changes only 2^3P's 3Po (Q_D) row": same_rows and changed == set(PQ1_SECOND)}


def s21_guards(s21, s20, s5, s6, trows, trows20, pending, pending20):
    """Rule S21's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S20's stored 2^3P E_SE
    and total, and its E_VP is S20's (S14's) unchanged; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes
    nothing but 2^3P's E_SE and total (trows20, pending20: the table with rules S8 to S20)."""
    st = S21_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v20, other = s21["values"][st], s20["values"][st], s21["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v20, dict)
    if rep:
        rep = v.get("replaces_rule") == "S20"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v20["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v20["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v20["total"]["u_num_A_T_joint"]
        rep = rep and v["terms"]["E_VP"]["value"] == v20["terms"]["E_VP"]["value"]
        rep = rep and v["terms"]["E_VP"]["u_num"] == v20["terms"]["E_VP"]["u_num"]
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows20) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending20) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S21_ROWS} | {f"{r} {st} (pending)" for r in S21_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows20]
    return {"S21 guards": s21["all_guards_pass"] is True and s21["rule"] == "S21",
            "S21 changed 2^3P and left 2^3S unchanged": bool(done),
            "S21 replaces S20's stored 2^3P E_SE and total and keeps its E_VP": bool(rep),
            f"S21 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pq2_guards(pq2, ps6, s21, s20, srows, srows_prev):
    """PQ2's nine checks pass, it has a value, and its use clause is met: its u is below PS6's, and its record of
    PS6's row is PS6's stored value and u; the 3F^o (Q_D) row the table takes from PQ2 is the value and u rule S21 put
    in S_spin (counted twice), and S21's other six parts are S20's stored ones (so the table's other 2^3P spin rows,
    PQ1's among them, are the ones S21 used); only that second-order row changes (srows_prev: the section with PQ1's
    3P^o (Q_D) row and PS6's 3F^o (Q_D) row)."""
    checks = pq2.get("checks", {})
    res = pq2.get("result", {})
    ok = (pq2.get("rule") == "PQ2" and pq2.get("row") == "3Fo (Q_D)" and len(checks) == PQ2_CHECKS
          and all(isinstance(c, list) and c[0] is True for c in checks.values())
          and res.get("value") is not None and res.get("u") is not None)
    u, u6 = res.get("u"), res.get("ps6_u")
    use = (isinstance(u, float) and isinstance(u6, float) and u < u6 and res.get("u_below_ps6") is True
           and res.get("ps6_value") == ps6.get("value") and u6 == ps6.get("u"))
    v, v20 = s21["values"][S21_STATE], s20["values"][S20_STATE]
    parts = v["S_spin"][S21_NEW]["parts"] if isinstance(v, dict) else []
    parts20 = v20["S_spin"][S20_NEW]["parts"] if isinstance(v20, dict) else []
    hit = [p for p in parts if p["row"] == "3Fo (Q_D)"]
    same = hit == [{"row": "3Fo (Q_D)", "rule": "PQ2", "factor": 2, "value": res.get("value"), "u": res.get("u")}]
    rest = (len(parts) == len(parts20) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts20]
            and [p for p in parts if p["row"] != "3Fo (Q_D)"] == [p for p in parts20 if p["row"] != "3Fo (Q_D)"])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PQ2 checks and value": bool(ok),
            "PQ2's use clause: its u below PS6's and its record of PS6's row PS6's stored one": bool(use),
            "PQ2's 3Fo (Q_D) row in the table is the value and u S21 used": bool(same),
            "S21's other six spin parts are S20's": bool(rest),
            "PQ2 changes only 2^3P's 3Fo (Q_D) row": same_rows and changed == set(PQ2_SECOND)}


def s22_guards(s22, s21, s5, s6, trows, trows21, pending, pending21):
    """Rule S22's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S21's stored 2^3P E_VP
    (S14's), E_SE and total; its E_rad2 and E_rad3 are S21's and S5's, B and u(B) S6's; its S_spin, S_HR and Q57 are
    the entries S21 stored; it changes nothing but 2^3P's E_VP, E_SE and total (trows21, pending21: the table with
    rules S8 to S21)."""
    st = S22_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v21, other = s22["values"][st], s21["values"][st], s22["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v21, dict)
    if rep:
        rep = v.get("replaces_rule") == "S21"
        rep = rep and close(v["terms"]["E_VP"]["replaces"], v21["terms"]["E_VP"]["value"])
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v21["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v21["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v21["total"]["u_num_A_T_joint"]
        rep = rep and all(v["terms"][t]["value"] == v21["terms"][t]["value"]
                          and v["terms"][t]["u_num"] == v21["terms"][t]["u_num"] for t in ("E_rad2", "E_rad3"))
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    same_in = (rep and v["S_spin"] == {S21_NEW: v21["S_spin"][S21_NEW]} and v["S_HR"] == v21["S_HR"]
               and v["Q57"] == v21["Q57"])
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows21) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending21) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S22_ROWS} | {f"{r} {st} (pending)" for r in S22_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows21]
    return {"S22 guards": s22["all_guards_pass"] is True and s22["rule"] == "S22",
            "S22 changed 2^3P and left 2^3S unchanged": bool(done),
            "S22 replaces S21's stored 2^3P E_VP, E_SE and total; E_rad2, E_rad3 and B unchanged": bool(rep),
            "S22's S_spin, S_HR and Q57 are the entries S21 stored": bool(same_in),
            f"S22 changes only {st}'s E_VP, E_SE and total": same_rows and set(changed) <= allowed
            and len(changed) >= 1}


def ep1_guards(ep1, s22, w3):
    """EP1's eight checks pass, it has a value, and its use clause is met: its u is below W3's, and its record of
    W3's D1P E4 is W3's stored one (w3: el1_d1_23P.json's rule.inputs.E4); the E4 rule S22 used is EP1's value and
    u, and the E4 it replaced is EP1's record of W3's."""
    checks = ep1.get("checks", {})
    ok = (ep1.get("rule") == "EP1" and ep1.get("state") == S22_STATE and len(checks) == EP1_CHECKS
          and all(isinstance(c, dict) and c.get("pass") is True for c in checks.values())
          and ep1.get("all_checks_pass") is True and ep1.get("value") is not None and ep1.get("u") is not None)
    rec = ep1.get("w3_D1P_E4", {})
    u, uw = ep1.get("u"), rec.get("u")
    use = (isinstance(u, float) and isinstance(uw, float) and u < uw and ep1.get("u_below_w3") is True
           and rec == {"value": w3["value"], "u": w3["u"]})
    v = s22["values"][S22_STATE]
    e4 = v.get("E4", {}) if isinstance(v, dict) else {}
    used = (e4.get(S22_E4) == {"value": ep1.get("value"), "u": ep1.get("u")}
            and e4.get(S22_E4_REPLACED) == rec)
    return {"EP1 checks and value": bool(ok),
            "EP1's use clause: its u below W3's and its record of W3's E4 W3's stored one": bool(use),
            "the E4 S22 used is EP1's value and u, and the E4 it replaced EP1's record of W3's": bool(used)}


def s23_guards(s23, s22, s5, s6, trows, trows22, pending, pending22):
    """Rule S23's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S22's stored 2^3P E_SE
    and total, and its E_VP, E_rad2 and E_rad3 are S22's unchanged (E_rad2 and E_rad3 S5's), B and u(B) S6's; its E4,
    S_HR and Q57 are the entries S22 stored and the S_spin it replaces is S22's; it changes nothing but 2^3P's E_SE
    and total (trows22, pending22: the table with rules S8 to S22)."""
    st = S23_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v22, other = s23["values"][st], s22["values"][st], s23["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v22, dict)
    if rep:
        rep = v.get("replaces_rule") == "S22"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v22["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v22["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v22["total"]["u_num_A_T_joint"]
        rep = rep and all(v["terms"][t]["value"] == v22["terms"][t]["value"]
                          and v["terms"][t]["u_num"] == v22["terms"][t]["u_num"] for t in ("E_VP", "E_rad2", "E_rad3"))
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    same_in = (rep and v["S_spin"].get(S21_NEW) == v22["S_spin"][S21_NEW]
               and v["E4"] == {S22_E4: v22["E4"][S22_E4]} and v["S_HR"] == v22["S_HR"] and v["Q57"] == v22["Q57"])
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows22) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending22) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S23_ROWS} | {f"{r} {st} (pending)" for r in S23_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows22]
    return {"S23 guards": s23["all_guards_pass"] is True and s23["rule"] == "S23",
            "S23 changed 2^3P and left 2^3S unchanged": bool(done),
            "S23 replaces S22's stored 2^3P E_SE and total and keeps its E_VP; E_rad2, E_rad3 and B unchanged": bool(rep),
            "S23's E4, S_HR and Q57 are the entries S22 stored, and the S_spin it replaces S22's": bool(same_in),
            f"S23 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pd1_guards(pd1, ps7, ps1, s23, s22, srows, srows_prev):
    """PD1's eleven checks pass, both its rows have a value, and both its use clauses are met: each row's u is below
    the u of the row in use, and its record of that row is the row's stored value and u (PS7's 3D^o, PS1's 1D^o);
    the 3D^o (Q_B) and 1D^o (Q_C) rows the table takes from PD1 are the values and u rule S23 put in S_spin (each
    counted once), and S23's other five parts are S22's stored ones (so the table's other 2^3P spin rows, PT10's,
    PQ1's and PQ2's among them, are the ones S23 used); only those two second-order rows change (srows_prev: the
    section with PQ2's 3F^o (Q_D) row, PS7's 3D^o row and PS1's 1D^o row)."""
    checks = pd1.get("checks", {})
    res = pd1.get("result", {}) if isinstance(pd1.get("result"), dict) else {}
    keys = [key for _, key, _ in PD1_SECOND.values()]
    ok = (pd1.get("rule") == "PD1" and pd1.get("rows_label") == "3Do (Q_B), 1Do (Q_C)" and len(checks) == PD1_CHECKS
          and all(isinstance(c, list) and c[0] is True for c in checks.values())
          and all(isinstance(res.get(k), dict) and res[k].get("value") is not None and res[k].get("u") is not None
                  for k in keys))
    r1 = ps1.get("rows", {}).get("1Do", {})
    ref = {"3Do": (ps7.get("value"), ps7.get("u")), "1Do": (r1.get("value"), r1.get("u"))}
    use = ok
    for k in keys:
        r = res.get(k, {}) if isinstance(res.get(k), dict) else {}
        u, ur = r.get("u"), r.get("in_use_u")
        use = use and (isinstance(u, float) and isinstance(ur, float) and u < ur and r.get("u_below_in_use") is True
                       and r.get("in_use_rule") == PD1_IN_USE[k] and (r.get("in_use_value"), ur) == ref[k])
    v, v22 = s23["values"][S23_STATE], s22["values"][S22_STATE]
    parts = v["S_spin"][S23_NEW]["parts"] if isinstance(v, dict) else []
    parts22 = v22["S_spin"][S21_NEW]["parts"] if isinstance(v22, dict) else []
    labels = [label for _, label in PD1_SECOND]
    hit = [p for p in parts if p["row"] in labels]
    same = ok and hit == [{"row": label, "rule": "PD1", "factor": 1, "value": res[key]["value"], "u": res[key]["u"]}
                          for (_, label), (_, key, _) in PD1_SECOND.items()]
    rest = (len(parts) == len(parts22) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts22]
            and [p for p in parts if p["row"] not in labels] == [p for p in parts22 if p["row"] not in labels])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PD1 checks and values": bool(ok),
            "PD1's use clauses: each row's u below the u of the row in use, and its record of that row the stored one":
                bool(use),
            "PD1's two rows in the table are the values and u S23 used": bool(same),
            "S23's other five spin parts are S22's": bool(rest),
            "PD1 changes only 2^3P's 3Do (Q_B) and 1Do (Q_C) rows": same_rows and changed == set(PD1_SECOND)}


def s24_guards(s24, s23, s5, s6, trows, trows23, pending, pending23):
    """Rule S24's guards pass; it left 2^3S unchanged; the values it says it replaces are rule S23's stored 2^3P E_SE
    and total, and its E_VP, E_rad2 and E_rad3 are S23's unchanged (E_rad2 and E_rad3 S5's), B and u(B) S6's; its E4,
    S_HR and Q57 are the entries S23 stored and the S_spin it replaces is S23's; it changes nothing but 2^3P's E_SE
    and total (trows23, pending23: the table with rules S8 to S23)."""
    st = S24_STATE
    tol = Decimal("1e-12")

    def close(a, b):
        return (Decimal(a) - Decimal(b)).copy_abs() <= tol * max(Decimal(a).copy_abs(), Decimal(1))

    v, v23, other = s24["values"][st], s23["values"][st], s24["values"]["2^3S"]
    done = isinstance(v, dict) and isinstance(other, str) and other.startswith("unchanged")
    rep = done and isinstance(v23, dict)
    if rep:
        rep = v.get("replaces_rule") == "S23"
        rep = rep and close(v["terms"]["E_SE"]["replaces"], v23["E_SE"]["A"])
        rep = rep and close(v["total"]["replaces_A_T"], v23["total"]["A_T"])
        rep = rep and v["total"]["replaces_u_num_joint"] == v23["total"]["u_num_A_T_joint"]
        rep = rep and all(v["terms"][t]["value"] == v23["terms"][t]["value"]
                          and v["terms"][t]["u_num"] == v23["terms"][t]["u_num"] for t in ("E_VP", "E_rad2", "E_rad3"))
        rep = rep and all(close(v["terms"][t]["value"], s5["values"][st][t]["value"]) for t in ("E_rad2", "E_rad3"))
        rep = rep and close(v["E_SE"]["B"], s6["values"][st]["B"]) and v["E_SE"]["u_B"] == s6["values"][st]["u_B"]
    same_in = (rep and v["S_spin"].get(S23_NEW) == v23["S_spin"][S23_NEW]
               and v["E4"] == {S22_E4: v23["E4"][S22_E4]} and v["S_HR"] == v23["S_HR"] and v["Q57"] == v23["Q57"])
    changed = sorted(f"{a['row']} {a['state']}" for a, b in zip(trows, trows23) if a["ours"] != b["ours"] or a["u"] != b["u"])
    changed += sorted(f"{a['row']} {a['state']} (pending)" for a, b in zip(pending, pending23) if a["A"] != b["A"])
    allowed = {f"{r} {st}" for r in S24_ROWS} | {f"{r} {st} (pending)" for r in S24_ROWS}
    same_rows = [(a["row"], a["state"]) for a in trows] == [(b["row"], b["state"]) for b in trows23]
    return {"S24 guards": s24["all_guards_pass"] is True and s24["rule"] == "S24",
            "S24 changed 2^3P and left 2^3S unchanged": bool(done),
            "S24 replaces S23's stored 2^3P E_SE and total and keeps its E_VP; E_rad2, E_rad3 and B unchanged": bool(rep),
            "S24's E4, S_HR and Q57 are the entries S23 stored, and the S_spin it replaces S23's": bool(same_in),
            f"S24 changes only {st}'s E_SE and total": same_rows and set(changed) <= allowed and len(changed) >= 1}


def pq3_guards(pq3, pq2, s24, s23, srows, srows_prev):
    """PQ3's ten checks pass, it has a value, and its use clause is met: its u is below PQ2's or its test reads
    'fails', PQ3 records the use as allowed, and its record of PQ2's row is PQ2's stored value and u; the 3F^o (Q_D)
    row the table takes from PQ3 is the value and u rule S24 put in S_spin (counted twice), and S24's other six parts
    are S23's stored ones (so the table's other 2^3P spin rows, PT10's, PD1's and PQ1's among them, are the ones S24
    used); only that second-order row changes (srows_prev: the section with PD1's rows and PQ2's 3F^o (Q_D) row)."""
    checks = pq3.get("checks", {})
    res = pq3.get("result", {}) if isinstance(pq3.get("result"), dict) else {}
    ok = (pq3.get("rule") == "PQ3" and pq3.get("row") == "3Fo (Q_D)" and len(checks) == PQ3_CHECKS
          and all(isinstance(c, list) and c[0] is True for c in checks.values())
          and res.get("value") is not None and res.get("u") is not None)
    r2 = pq2.get("result", {}) if isinstance(pq2.get("result"), dict) else {}
    u, u2 = res.get("u"), res.get("pq2_u")
    use = (isinstance(u, float) and isinstance(u2, float) and res.get("test") in ("holds", "fails")
           and (u < u2 or res.get("test") == "fails") and res.get("use_allowed") is True
           and res.get("u_below_pq2") is (u < u2)
           and res.get("pq2_value") == r2.get("value") and u2 == r2.get("u"))
    v, v23 = s24["values"][S24_STATE], s23["values"][S23_STATE]
    parts = v["S_spin"][S24_NEW]["parts"] if isinstance(v, dict) else []
    parts23 = v23["S_spin"][S23_NEW]["parts"] if isinstance(v23, dict) else []
    hit = [p for p in parts if p["row"] == "3Fo (Q_D)"]
    same = hit == [{"row": "3Fo (Q_D)", "rule": "PQ3", "factor": 2, "value": res.get("value"), "u": res.get("u")}]
    rest = (len(parts) == len(parts23) == 7 and [p["row"] for p in parts] == [p["row"] for p in parts23]
            and [p for p in parts if p["row"] != "3Fo (Q_D)"] == [p for p in parts23 if p["row"] != "3Fo (Q_D)"])
    changed = {(a["state"], a["row"]) for a, b in zip(srows, srows_prev) if a != b}
    same_rows = [(a["row"], a["state"]) for a in srows] == [(b["row"], b["state"]) for b in srows_prev]
    return {"PQ3 checks and value": bool(ok),
            "PQ3's use clause: its u below PQ2's or its test 'fails', the use allowed, and its record of PQ2's row "
            "PQ2's stored one": bool(use),
            "PQ3's 3Fo (Q_D) row in the table is the value and u S24 used": bool(same),
            "S24's other six spin parts are S23's": bool(rest),
            "PQ3 changes only 2^3P's 3Fo (Q_D) row": same_rows and changed == set(PQ3_SECOND)}


def verdict(diff, U):
    """PREREGISTRATION.md section 2 (a 'disagree' needs W5c and the expert, so it is written unconfirmed)."""
    if abs(diff) <= U:
        return "agree"
    if abs(diff) > 3 * U:
        return "more than 3U apart (unconfirmed)"
    return "in between"


def parse_h2(text):
    """An exact rational (such as -1/4) or a decimal string, as a Decimal for the arithmetic."""
    if text is None:
        return None
    f = Fraction(text)
    return Decimal(f.numerator) / Decimal(f.denominator)


def ref_u(rec):
    """u(reference): the authors' stated uncertainty if the record has one, else half a unit of the last digit."""
    return Decimal(rec["uncertainty"]) if rec.get("uncertainty") else c0.half_ulp(rec["value"])


def load(name):
    return json.loads((HERE / name).read_text())


def row(label, state, ours, u, printed, uref, status, first, extra=None):
    """One compared row, all in Decimal arithmetic on the stored strings."""
    ours, u, printed, uref = Decimal(str(ours)), Decimal(str(u)), Decimal(str(printed)), Decimal(str(uref))
    d, U = ours - printed, u + uref
    r = {"row": label, "state": state, "ours": str(ours), "u": f"{u:.2e}" if u else "0 (exact)", "printed": str(printed),
         "u_ref": f"{uref:.1e}", "diff": str(d), "U": str(U), "ratio": f"{abs(d) / U:.2f}",
         "u_exact": str(u), "verdict": verdict(d, U), "status": status, "first_compared_by": first}
    if extra:
        r.update(extra)
    return r


def term_rows(t5, s5, s6, s7, h2):
    rows, pending = [], []
    for term in TERMS:
        for st in STATES:
            rec = t5[(T5_ROW[term], st)]
            printed, uref = rec["value"], ref_u(rec)
            status = STATUS["He+"] if st == "He+(1S)" else STATUS["term"]
            if term == "E_SE" and st != "He+(1S)":
                v = s6["values"][st]
                A, uA, B, uB = (Decimal(v[k]) for k in ("A", "u_num_A", "B", "u_B"))
                if h2 is None:
                    pending.append({"row": term, "state": st, "A": str(A), "u_num_A": f"{uA:.2e}", "B": str(B),
                                    "u_B": f"{uB:.2e}", "printed": printed, "u_ref": f"{uref:.1e}",
                                    "status": status, "rule": "S6"})
                    continue
                ours, u = A + B * h2, uA + abs(h2) * uB
                rows.append(row(term, st, ours, u, printed, uref, status, "this script (--h2)",
                                {"h2": str(h2), "rule": "S6"}))
                continue
            if term == "E_SE":
                ours, u = s6["values"][st]["value"], "0"
                rule = "S6"
            else:
                ours, u = s5["values"][st][term]["value"], s5["values"][st][term]["u_num"]
                rule = "S5"
            extra = {"rule": rule}
            if term == "E_rad2":
                extra["u_B50_not_in_U"] = s5["values"][st][term]["u_B50"]
            r = row(term, st, ours, u, printed, uref, status, FIRST[term], extra)
            if (term, st) in M4:
                p = Decimal(printed)
                centre = p - uref if p < 0 else p + uref
                d2 = Decimal(r["ours"]) - centre
                U2 = Decimal(str(u)) + uref
                r["M4_truncation_reading"] = {"centre": str(centre), "diff": str(d2), "U": str(U2),
                                              "verdict": verdict(d2, U2)}
            rows.append(r)
    # the total of the four terms (rule S7); reference: the sum of the four printed entries
    for st in STATES:
        recs = [t5[(T5_ROW[t], st)] for t in TERMS]
        printed = sum(Decimal(r["value"]) for r in recs)
        uref = sum(ref_u(r) for r in recs)
        v = s7["values"][st]
        if st == "He+(1S)":
            r = row("total of the four", st, v["total"], v["u_num"], printed, uref,
                    STATUS["He+"], FIRST["total"],
                    {"rule": "S7", "u_B50_not_in_U": v["u_B50"]})
            # M4: E_rad2(He+) read as truncated moves the reference sum half a unit further out
            centre = printed - ref_u(t5[(T5_ROW["E_rad2"], st)])
            d2 = Decimal(r["ours"]) - centre
            U2 = Decimal(v["u_num"]) + uref
            r["M4_truncation_reading"] = {"centre": str(centre), "diff": str(d2), "U": str(U2),
                                          "verdict": verdict(d2, U2)}
            rows.append(r)
            continue
        A, uA, B, uB = (Decimal(v[k]) for k in ("A_T", "u_num_A_T_joint", "B", "u_B"))
        status = STATUS["total"]
        if h2 is None:
            pending.append({"row": "total of the four", "state": st, "A": str(A), "u_num_A": f"{uA:.2e}",
                            "B": str(B), "u_B": f"{uB:.2e}", "printed": str(printed), "u_ref": f"{uref:.1e}",
                            "status": status, "rule": "S7", "u_B50_not_in_U": v["u_B50"]})
            continue
        rows.append(row("total of the four", st, A + B * h2, uA + abs(h2) * uB, printed, uref, status,
                        "this script (--h2)", {"h2": str(h2), "rule": "S7", "u_B50_not_in_U": v["u_B50"]}))
    return rows, pending


def second_rows(records, values, override=None):
    """The second-order rows; override: {(state, label): (rule, key, first compared by)} in place of SECOND's."""
    override = override or {}
    rows = []
    tables = {"2^3S": [r for r in c0.pyp21(records, 2) if r["state"] == "2^3S"],
              "2^3P": [r for r in c0.pyp21(records, 3) if r["state"] == "2^3P"]}
    for st, label, rule, key, frag, m3, first in SECOND:
        rule, key, first = override.get((st, label), (rule, key, first))
        rec = [r for r in tables[st] if frag in r["quantity"]]
        assert len(rec) == 1, (st, label, len(rec))
        printed, uref = rec[0]["value"], ref_u(rec[0])
        v = values[rule]
        if rule in ("SH2", "SP3"):
            ours, u = v["S_HR"], v["u"]
        elif rule in ("SP5", "SP7", "PS3", "PS5", "PS6", "PS7"):
            ours, u = v["value"], v["u"]
        elif rule == "SQ1":
            ours, u = v["states"][key]["value"], v["states"][key]["u"]
        elif rule == "SO1":
            ours, u = v["results"][key]["value"], v["results"][key]["u"]
        elif rule in ("PQ1", "PQ2", "PQ3"):
            ours, u = v["result"]["value"], v["result"]["u"]
        elif rule == "PD1":
            ours, u = v["result"][key]["value"], v["result"][key]["u"]
        else:
            ours, u = v["rows"][key]["value"], v["rows"][key]["u"]
        r = row(label, st, repr(float(ours)) if not isinstance(ours, str) else ours,
                repr(float(u)) if not isinstance(u, str) else u, printed, uref,
                STATUS["second"], first, {"rule": rule, "location": rec[0]["location"]})
        if m3:
            p2, u2 = 2 * Decimal(printed), 2 * uref
            d2 = Decimal(r["ours"]) - p2
            U2 = Decimal(r["u_exact"]) + u2
            r["M3_twice_printed"] = {"printed_x2": str(p2), "diff": str(d2), "U": str(U2),
                                     "verdict": verdict(d2, U2)}
        rows.append(r)
    return rows


def guards(values, s5, s6, s7, term_rows_list, h2):
    g = {
        "S5 guards": s5["all_guards_pass"] is True,
        "S6 guards": s6["all_guards_pass"] is True,
        "S7 guards": s7["all_guards_pass"] is True,
        "SH2 checks": values["SH2"]["all_checks_pass"] is True,
        "SP3 checks": values["SP3"]["all_checks_pass"] is True,
        "SO1 checks": all(c.rstrip().endswith("ok") or "not tested" in c for c in values["SO1"]["checks"]),
        "PS1 checks and values": all(values["PS1"]["checks"].values())
        and all(r["has_value"] is True for r in values["PS1"]["rows"].values()),
        "PS2 checks and values": all(values["PS2"]["checks"].values())
        and all(r["has_value"] is True for r in values["PS2"]["rows"].values()),
    }
    for st in ("2^3S", "2^3P"):
        terms = s7["values"][st]["terms"]
        g[f"{st}: S7's terms equal S5's and S6's stored values"] = (
            Decimal(terms["E_SE"]["value"]) == Decimal(s6["values"][st]["A"])
            and all(Decimal(terms[t]["value"]) == Decimal(s5["values"][st][t]["value"]) for t in TERMS[1:]))
    cs5, cs6 = load("compare_s5.json"), load("compare_s6.json")
    same = True
    for r in term_rows_list:
        key = f"{r['row']} {r['state']}"
        if key in cs5:
            c = cs5[key]
            same &= (Decimal(c["diff"]) - Decimal(r["diff"])).copy_abs() < Decimal("1e-8")
            want = c["verdict"].replace("disagree (unconfirmed)", "more than 3U apart (unconfirmed)")
            same &= want == r["verdict"]
            if "verdict_truncation" in c:
                same &= c["verdict_truncation"].replace("disagree (unconfirmed)",
                                                        "more than 3U apart (unconfirmed)") == \
                    r["M4_truncation_reading"]["verdict"]
        if r["row"] == "E_SE" and r["state"] == "He+(1S)":
            c = cs6["He+(1S)"]
            same &= (Decimal(c["diff"]) - Decimal(r["diff"])).copy_abs() < Decimal("1e-8") and c["verdict"] == r["verdict"]
    g["rows compared before reproduce compare_s5.json and compare_s6.json"] = bool(same)
    if h2 is None:
        g["no value of h2 used"] = all("h2" not in r for r in term_rows_list)
    return g


def e(x, n=3):
    return f"{Decimal(x):.{n}e}"


def fmt_row(r):
    return (f"  {r['row']:<18} {r['state']:<8} {r['ours']:>20} {r['u']:>9} {r['printed']:>12} {r['u_ref']:>8} "
            f"{e(r['diff']):>11} {e(r['U'], 2):>9} {r['ratio']:>6}  {r['verdict']}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--h2", default=None, help="E_2's coefficient h2 (the owner's decision, NOTES 21g)")
    ap.add_argument("--outdir", default=str(HERE))
    args = ap.parse_args(argv)
    h2 = parse_h2(args.h2)
    outdir = Path(args.outdir)
    if h2 is not None and outdir.resolve() == HERE.resolve():
        sys.exit("--h2 writes elsewhere: give --outdir (the committed table is the run without --h2)")
    s5, s6, s7 = load("s5_values.json"), load("s6_values.json"), load("s7_values.json")
    values = {"SH2": load("sh2_value.json"), "SP3": load("sp3_value.json"), "SO1": load("so1_value.json"),
              "PS1": load("ps1_value.json"), "PS2": load("ps2_value.json")}
    records = c0.load_records()
    _, t5, _ = c0.load_inputs(records)
    s8, s9, s10, s11 = load("s8_values.json"), load("s9_values.json"), load("s10_values.json"), load("s11_values.json")
    s12, s13, s14 = load("s12_values.json"), load("s13_values.json"), load("s14_values.json")
    s15, s16, s17 = load("s15_values.json"), load("s16_values.json"), load("s17_values.json")
    s18, s19, s20 = load("s18_values.json"), load("s19_values.json"), load("s20_values.json")
    s21, s22, s23 = load("s21_values.json"), load("s22_values.json"), load("s23_values.json")
    s24 = load("s24_values.json")
    w3e4 = json.loads((ROOT / "helium" / "w3" / "el1_d1_23P.json").read_text())["rule"]["inputs"]["E4"]
    values["PT1"] = load("pt1_value.json")
    values["SP5"] = load("sp5_value.json")
    values["SQ1"] = load("sq1_value.json")
    values["SP7"] = load("sp7_value.json")
    values["PS3"] = load("ps3_value.json")
    values["PS5"] = load("ps5_value.json")
    values["PS6"] = load("ps6_value.json")
    values["PS7"] = load("ps7_value.json")
    values["PT10"] = load("pt10_value.json")
    values["PQ1"] = load("pq1_value.json")
    values["PQ2"] = load("pq2_value.json")
    values["EP1"] = load("ep1_value.json")
    values["PD1"] = load("pd1_value.json")
    values["PQ3"] = load("pq3_value.json")
    trows0, pending0 = term_rows(t5, s5, s6, s7, h2)  # rules S5 to S7 as stored: the guards and the record
    o8 = overlay_s8(s5, s6, s7, s8)
    trows8, pending8 = term_rows(t5, *o8, h2)  # with rule S8 (2^3P) alone: S8's guards, and S9's reference
    mark_s8(trows8)
    mark_s8(pending8)
    o9 = overlay_s9(*o8, s9)
    trows89, pending89 = term_rows(t5, *o9, h2)  # with rules S8 (2^3P) and S9 (2^3S): S9's guards, S10's reference
    for rr in (trows89, pending89):
        mark_s8(rr)
        mark_s9(rr)
    o10 = overlay_s10(*o9, s10)
    trows10, pending10 = term_rows(t5, *o10, h2)  # with rules S10 (2^3P) and S9 (2^3S): S11's reference
    for rr in (trows10, pending10):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
    o11 = overlay_s11(*o10, s11)
    trows11, pending11 = term_rows(t5, *o11, h2)  # with rules S11 and S10 (2^3P) and S9 (2^3S): S12's reference
    for rr in (trows11, pending11):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
    o12 = overlay_s12(*o11, s12)
    trows12, pending12 = term_rows(t5, *o12, h2)  # with rule S12 (2^3P) and S9 (2^3S): S13's reference
    for rr in (trows12, pending12):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
    o13 = overlay_s13(*o12, s13)
    trows13, pending13 = term_rows(t5, *o13, h2)  # with rule S13 (2^3S and 2^3P): S14's reference
    for rr in (trows13, pending13):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
    o14 = overlay_s14(*o13, s14)
    trows14, pending14 = term_rows(t5, *o14, h2)  # with rule S14 (2^3P) and S13 (2^3S): S15's reference
    for rr in (trows14, pending14):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
    o15 = overlay_s15(*o14, s15)
    trows15, pending15 = term_rows(t5, *o15, h2)  # with rules S15 and S14 (2^3P) and S13 (2^3S): S16's reference
    for rr in (trows15, pending15):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
    o16 = overlay_s16(*o15, s16)
    trows16, pending16 = term_rows(t5, *o16, h2)  # with rules S16 and S14 (2^3P) and S13 (2^3S): S17's reference
    for rr in (trows16, pending16):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
    o17 = overlay_s17(*o16, s17)
    trows17, pending17 = term_rows(t5, *o17, h2)  # with rules S17 and S14 (2^3P) and S13 (2^3S): S18's reference
    for rr in (trows17, pending17):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
    o18 = overlay_s18(*o17, s18)
    trows18, pending18 = term_rows(t5, *o18, h2)  # with rules S18 and S14 (2^3P) and S13 (2^3S): S19's reference
    for rr in (trows18, pending18):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
    o19 = overlay_s19(*o18, s19)
    trows19, pending19 = term_rows(t5, *o19, h2)  # with rules S19 and S14 (2^3P) and S13 (2^3S): S20's reference
    for rr in (trows19, pending19):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
    o20 = overlay_s20(*o19, s20)
    trows20, pending20 = term_rows(t5, *o20, h2)  # with rules S20 and S14 (2^3P) and S13 (2^3S): S21's reference
    for rr in (trows20, pending20):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
        mark_s20(rr)
    o21 = overlay_s21(*o20, s21)
    trows21, pending21 = term_rows(t5, *o21, h2)  # with rules S21 and S14 (2^3P) and S13 (2^3S): S22's reference
    for rr in (trows21, pending21):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
        mark_s20(rr)
        mark_s21(rr)
    o22 = overlay_s22(*o21, s22)
    trows22, pending22 = term_rows(t5, *o22, h2)  # with rule S22 (2^3P) and S13 (2^3S): S23's reference
    for rr in (trows22, pending22):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
        mark_s20(rr)
        mark_s21(rr)
        mark_s22(rr)
    o23 = overlay_s23(*o22, s23)
    trows23, pending23 = term_rows(t5, *o23, h2)  # with rules S23 and S22 (2^3P) and S13 (2^3S): S24's reference
    for rr in (trows23, pending23):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
        mark_s20(rr)
        mark_s21(rr)
        mark_s22(rr)
        mark_s23(rr)
    trows, pending = term_rows(t5, *overlay_s24(*o23, s24), h2)  # with rules S24, S22 (2^3P) and S13 (2^3S)
    for rr in (trows, pending):
        mark_s8(rr)
        mark_s9(rr)
        mark_s10(rr)
        mark_s11(rr)
        mark_s12(rr)
        mark_s13(rr)
        mark_s14(rr)
        mark_s15(rr)
        mark_s16(rr)
        mark_s17(rr)
        mark_s18(rr)
        mark_s19(rr)
        mark_s20(rr)
        mark_s21(rr)
        mark_s22(rr)
        mark_s23(rr)
        mark_s24(rr)
    srows0 = second_rows(records, values)  # PS1's rows for 2^3P's 3Po (Q_B) and 1Po (Q_C): kept on record
    srows_pt1 = second_rows(records, values, PT1_SECOND)  # with SP3's S_HR of 2^3P: kept on record
    srows_sp5 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND})  # with SP5's and SH2's S_HR: on record
    srows_sq1 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND})  # SQ1's rows: on record
    srows_sp7 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND})  # on record
    srows_ps3 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS3_SECOND})
    srows_ps5 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS5_SECOND})
    srows_ps6 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND})
    srows_ps7 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                              **PS7_SECOND})  # with PT1's 3Po (Q_B) and 1Po (Q_C) rows: on record
    srows_pt10 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                               **PS7_SECOND, **PT10_SECOND})  # with PS2's 3Po (Q_D) row: on record
    srows_pq1 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                              **PS7_SECOND, **PT10_SECOND, **PQ1_SECOND})  # with PS6's 3Fo: on record
    srows_pq2 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                              **PS7_SECOND, **PT10_SECOND, **PQ1_SECOND, **PQ2_SECOND})  # PS7's, PS1's
    srows_pd1 = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                              **PS7_SECOND, **PT10_SECOND, **PQ1_SECOND, **PQ2_SECOND,
                                              **PD1_SECOND})  # with PQ2's 3Fo (Q_D) row: on record
    srows = second_rows(records, values, {**PT1_SECOND, **SP5_SECOND, **SQ1_SECOND, **SP7_SECOND, **PS6_SECOND,
                                          **PS7_SECOND, **PT10_SECOND, **PQ1_SECOND, **PQ2_SECOND, **PD1_SECOND,
                                          **PQ3_SECOND})
    g = guards(values, s5, s6, s7, trows0, h2)
    g.update(s8_guards(s8, s5, s6, s7, trows8, trows0, pending8, pending0))
    g.update(s9_guards(s9, s5, s6, s7, trows89, trows8, pending89, pending8))
    g.update(s10_guards(s10, s8, s5, s6, trows10, trows89, pending10, pending89))
    g.update(s11_guards(s11, s10, s5, s6, trows11, trows10, pending11, pending10))
    g.update(pt1_guards(values["PT1"], s11, srows_pt1, srows0))
    g.update(s12_guards(s12, s11, s10, s5, s6, trows12, trows11, pending12, pending11))
    g.update(sp5_guards(values["SP5"], s12, srows_sp5, srows_pt1))
    g.update(s13_guards(s13, s12, s9, s5, s6, trows13, trows12, pending13, pending12))
    g.update(sq1_guards(values["SQ1"], s13, srows_sq1, srows_sp5))
    g.update(s14_guards(s14, s13, s5, s6, trows14, trows13, pending14, pending13))
    g.update(sp7_guards(values["SP7"], s14, srows_sp7, srows_sq1))
    g.update(s15_guards(s15, s14, s5, s6, trows15, trows14, pending15, pending14))
    g.update(ps3_guards(values["PS3"], s15, srows_ps3, srows_sp7))
    g.update(s16_guards(s16, s15, s5, s6, trows16, trows15, pending16, pending15))
    g.update(ps5_guards(values["PS5"], s16, srows_ps5, srows_ps3))
    g.update(s17_guards(s17, s16, s5, s6, trows17, trows16, pending17, pending16))
    g.update(ps6_guards(values["PS6"], s17, srows_ps6, srows_ps5))
    g.update(s18_guards(s18, s17, s5, s6, trows18, trows17, pending18, pending17))
    g.update(ps7_guards(values["PS7"], s18, s17, srows_ps7, srows_ps6))
    g.update(s19_guards(s19, s18, s5, s6, trows19, trows18, pending19, pending18))
    g.update(pt10_guards(values["PT10"], s19, s18, srows_pt10, srows_ps7))
    g.update(s20_guards(s20, s19, s5, s6, trows20, trows19, pending20, pending19))
    g.update(pq1_guards(values["PQ1"], s20, s19, srows_pq1, srows_pt10))
    g.update(s21_guards(s21, s20, s5, s6, trows21, trows20, pending21, pending20))
    g.update(pq2_guards(values["PQ2"], values["PS6"], s21, s20, srows_pq2, srows_pq1))
    g.update(s22_guards(s22, s21, s5, s6, trows22, trows21, pending22, pending21))
    g.update(ep1_guards(values["EP1"], s22, w3e4))
    g.update(s23_guards(s23, s22, s5, s6, trows23, trows22, pending23, pending22))
    g.update(pd1_guards(values["PD1"], values["PS7"], values["PS1"], s23, s22, srows_pd1, srows_pq2))
    g.update(s24_guards(s24, s23, s5, s6, trows, trows23, pending, pending23))
    g.update(pq3_guards(values["PQ3"], values["PQ2"], s24, s23, srows, srows_pd1))
    if h2 is None:
        g["no value of h2 used"] = g["no value of h2 used"] and all("h2" not in r for r in trows)
    replaced = {"rows": [r for r in trows0 if r["state"] == S8_STATE and r["row"] in S8_ROWS],
                "pending": [p for p in pending0 if p["state"] == S8_STATE and p["row"] in S8_ROWS]}
    replaced9 = {"rows": [r for r in trows0 if r["state"] == S9_STATE and r["row"] in S8_ROWS],
                 "pending": [p for p in pending0 if p["state"] == S9_STATE and p["row"] in S8_ROWS]}
    replaced10 = {"rows": [r for r in trows89 if r["state"] == S10_STATE and r["row"] in S8_ROWS],
                  "pending": [p for p in pending89 if p["state"] == S10_STATE and p["row"] in S8_ROWS]}
    replaced11 = {"rows": [r for r in trows10 if r["state"] == S11_STATE and r["row"] in S11_ROWS],
                  "pending": [p for p in pending10 if p["state"] == S11_STATE and p["row"] in S11_ROWS]}
    replaced12 = {"rows": [r for r in trows11 if r["state"] == S12_STATE and r["row"] in S8_ROWS],
                  "pending": [p for p in pending11 if p["state"] == S12_STATE and p["row"] in S8_ROWS]}
    replaced13 = {"rows": [r for r in trows12 if r["state"] in S13_STATES and r["row"] in S8_ROWS],
                  "pending": [p for p in pending12 if p["state"] in S13_STATES and p["row"] in S8_ROWS]}
    replaced14 = {"rows": [r for r in trows13 if r["state"] == S14_STATE and r["row"] in S8_ROWS],
                  "pending": [p for p in pending13 if p["state"] == S14_STATE and p["row"] in S8_ROWS]}
    replaced15 = {"rows": [r for r in trows14 if r["state"] == S15_STATE and r["row"] in S15_ROWS],
                  "pending": [p for p in pending14 if p["state"] == S15_STATE and p["row"] in S15_ROWS]}
    replaced16 = {"rows": [r for r in trows15 if r["state"] == S16_STATE and r["row"] in S16_ROWS],
                  "pending": [p for p in pending15 if p["state"] == S16_STATE and p["row"] in S16_ROWS]}
    replaced17 = {"rows": [r for r in trows16 if r["state"] == S17_STATE and r["row"] in S17_ROWS],
                  "pending": [p for p in pending16 if p["state"] == S17_STATE and p["row"] in S17_ROWS]}
    replaced18 = {"rows": [r for r in trows17 if r["state"] == S18_STATE and r["row"] in S18_ROWS],
                  "pending": [p for p in pending17 if p["state"] == S18_STATE and p["row"] in S18_ROWS]}
    replaced19 = {"rows": [r for r in trows18 if r["state"] == S19_STATE and r["row"] in S19_ROWS],
                  "pending": [p for p in pending18 if p["state"] == S19_STATE and p["row"] in S19_ROWS]}
    replaced20 = {"rows": [r for r in trows19 if r["state"] == S20_STATE and r["row"] in S20_ROWS],
                  "pending": [p for p in pending19 if p["state"] == S20_STATE and p["row"] in S20_ROWS]}
    replaced_pt1 = [r for r in srows0 if (r["state"], r["row"]) in PT1_SECOND]
    replaced_sp5 = [r for r in srows_pt1 if (r["state"], r["row"]) in SP5_SECOND]
    replaced_sq1 = [r for r in srows_sp5 if (r["state"], r["row"]) in SQ1_SECOND]
    replaced_sp7 = [r for r in srows_sq1 if (r["state"], r["row"]) in SP7_SECOND]
    replaced_ps3 = [r for r in srows_sp7 if (r["state"], r["row"]) in PS3_SECOND]
    replaced_ps5 = [r for r in srows_ps3 if (r["state"], r["row"]) in PS5_SECOND]
    replaced_ps6 = [r for r in srows_ps5 if (r["state"], r["row"]) in PS6_SECOND]
    replaced_ps7 = [r for r in srows_ps6 if (r["state"], r["row"]) in PS7_SECOND]
    replaced_pt10 = [r for r in srows_ps7 if (r["state"], r["row"]) in PT10_SECOND]
    replaced_pq1 = [r for r in srows_pt10 if (r["state"], r["row"]) in PQ1_SECOND]
    replaced21 = {"rows": [r for r in trows20 if r["state"] == S21_STATE and r["row"] in S21_ROWS],
                  "pending": [p for p in pending20 if p["state"] == S21_STATE and p["row"] in S21_ROWS]}
    replaced_pq2 = [r for r in srows_pq1 if (r["state"], r["row"]) in PQ2_SECOND]
    replaced22 = {"rows": [r for r in trows21 if r["state"] == S22_STATE and r["row"] in S22_ROWS],
                  "pending": [p for p in pending21 if p["state"] == S22_STATE and p["row"] in S22_ROWS]}
    replaced23 = {"rows": [r for r in trows22 if r["state"] == S23_STATE and r["row"] in S23_ROWS],
                  "pending": [p for p in pending22 if p["state"] == S23_STATE and p["row"] in S23_ROWS]}
    replaced_pd1 = [r for r in srows_pq2 if (r["state"], r["row"]) in PD1_SECOND]
    replaced24 = {"rows": [r for r in trows23 if r["state"] == S24_STATE and r["row"] in S24_ROWS],
                  "pending": [p for p in pending23 if p["state"] == S24_STATE and p["row"] in S24_ROWS]}
    replaced_pq3 = [r for r in srows_pd1 if (r["state"], r["row"]) in PQ3_SECOND]
    ok = all(g.values())
    lines = []
    w = lines.append
    w("W5's per-term table: our values against PYP21 (arXiv:2103.01037v2) Tables 2, 3 and 5, under the section 2 rule")
    w("Units alpha^7 m. Ours: estimates from rules S5 to S24, SQ1 (on SH2's and SP5's rows), SP7, SO1, PS1, PS2, PS3,")
    w("PS5, PS6, PS7, PT1, PT10, PQ1, PQ2, PQ3, PD1, EP1 (He+ exact); printed")
    w("values from helium/targets/reference_values.yaml. U = u(ours) + u(ref); u(ref) = the printed uncertainty where")
    w("one is stated (Table 3's S_HR of 2^3P), otherwise half a unit of the printed last digit; for a total, the sum")
    w("of its four.")
    w("Verdicts: agree |d| <= U; in between; 'more than 3U apart (unconfirmed)' (section 2's 'disagree' needs W5c")
    w("and the expert). h2 = E_2's coefficient (NOTES 21g): " +
      ("not set; the four rows that contain it are pending." if h2 is None else f"set to {args.h2} by --h2."))
    w("Guards: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in g.items()))
    if not ok:
        print("\n".join(lines))
        print("A guard failed: nothing written.")
        return 1
    head = (f"  {'row':<18} {'state':<8} {'ours':>20} {'u':>9} {'printed':>12} {'u(ref)':>8} {'ours-printed':>11} "
            f"{'U':>9} {'|d|/U':>6}  verdict")
    w("")
    w("1. The four radiative terms and their total (Table 5)")
    w(head)
    for r in trows:
        w(fmt_row(r))
        if "M4_truncation_reading" in r:
            m = r["M4_truncation_reading"]
            w(f"  {'':<27} M4, printed read as truncated (centre {m['centre']}): d = {e(m['diff'])}, U = {e(m['U'], 2)}: "
              f"{m['verdict']}")
    if pending:
        w("")
        w("   Pending (they contain h2; which value to use is the owner's decision, NOTES 21g):")
        for p in pending:
            w(f"  {p['row']:<18} {p['state']:<8} ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}, "
              f"u(B) {p['u_B']}; printed {p['printed']} (u {p['u_ref']}) [{p['status']}]")
    w("")
    w("   The E_SE and total of 2^3P are rule S24's: rule S23 with the 3Fo (Q_D) spin row of rule PQ3 (W5 run 91: PQ2's")
    w("   row code with its quadrature split into parts, at (Omega, Omega_F, order) = (10, 8, 8)) in place of PQ2's in")
    w("   S_spin, still counted twice; its E_VP is rule S22's (S23 and S24 do not change it).")
    w("   What S24 replaces, kept on record (rule S23's 2^3P E_SE and total):")
    for p in replaced24["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced24["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S24, the E_SE and total of 2^3P were rule S23's: rule S22 with the 3Do (Q_B) and 1Do (Q_C) spin rows")
    w("   of rule PD1 (W5 run 88: PT1's transformed sum by run 87's tool at (Omega, Omega_D, order) = (10, 6, 8)) in")
    w("   place of PS7's and PS1's in S_spin, each counted once.")
    w("   What S23 replaces, kept on record (rule S22's 2^3P E_SE and total):")
    for p in replaced23["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced23["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   2^3P's E_VP is rule S22's, as its E_SE and total were before S23: rule S21 with E4 of rule EP1 (W5 run 84:")
    w("   R3's regularized formula on H3's and H5's operators with R3's orbit-orbit quadrature, value at Omega = 14) in")
    w("   place of W3's rule D1P input; E4 enters E_SE and E_VP. E4 is an input, not a row of Tables 2, 3 or 5.")
    w("   What S22 replaces, kept on record (rule S21's 2^3P E_SE and total, and rule S14's 2^3P E_VP):")
    for p in replaced22["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced22["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S22, the E_SE and total of 2^3P were rule S21's: rule S20 with the 3Fo (Q_D) spin row of rule PQ2 (W5")
    w("   run 82: PT1's transformed sum with stage D12's u = T3(u_D) at (Omega, Omega_F, order) = (10, 6, 8)) in place")
    w("   of PS6's in S_spin, still counted twice; its E_VP was rule S14's (S15 to S21 do not change it).")
    w("   What S21 replaces, kept on record (rule S20's 2^3P E_SE and total):")
    for p in replaced21["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced21["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S21, the E_SE and total of 2^3P were rule S20's: rule S19 with the 3Po (Q_D) spin row of rule PQ1 (W5")
    w("   run 79: PT1's transformed sum with stage D12's u = T1(u_D) at (Omega, order) = (10, 8)) in place of PS2's in")
    w("   S_spin, still counted twice.")
    w("   What S20 replaces, kept on record (rule S19's 2^3P E_SE and total):")
    for p in replaced20["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced20["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S20, the E_SE and total of 2^3P were rule S19's: rule S18 with the 3Po (Q_B) and 1Po (Q_C) spin rows of")
    w("   rule PT10 (W5 run 76: PT1's transformed sum at (Omega, order) = (12, 10), check D with PT9's Y1) in place of")
    w("   PT1's in S_spin.")
    w("   What S19 replaces, kept on record (rule S18's 2^3P E_SE and total):")
    for p in replaced19["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced19["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S19, the E_SE and total of 2^3P were rule S18's: rule S17 with the 3Do (Q_B) spin row of rule PS7 (W5")
    w("   run 72: PS1's 3D^o code at Omega_D = 12) in place of PS1's in S_spin.")
    w("   What S18 replaces, kept on record (rule S17's 2^3P E_SE and total):")
    for p in replaced18["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced18["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S18, the E_SE and total of 2^3P were rule S17's: rule S16 with the 3Fo (Q_D) spin row of rule PS6 (W5")
    w("   run 66: PS3's code at Omega_F = 11) in place of PS5's in S_spin.")
    w("   What S17 replaces, kept on record (rule S16's 2^3P E_SE and total):")
    for p in replaced17["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced17["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S17, the E_SE and total of 2^3P were rule S16's: rule S15 with the 3Fo (Q_D) spin row of rule PS5 (W5")
    w("   run 65: PS3's code at Omega_F = 10) in place of PS3's in S_spin.")
    w("   What S16 replaces, kept on record (rule S15's 2^3P E_SE and total):")
    for p in replaced16["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced16["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before S16, the E_SE and total of 2^3P were rule S15's: rule S14 with the 3Fo (Q_D) spin row of rule PS3 (W5")
    w("   run 64: PS2's code path on 3F^o bases up to Omega_F = 8) in place of PS2's in S_spin.")
    w("   What S15 replaces, kept on record (rule S14's 2^3P E_SE and total):")
    for p in replaced15["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    for r in replaced15["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   2^3P's E_VP is rule S14's, as its E_SE and total were before S15: rule S13 with S_HR of 2^3P from rule SP7 (W5")
    w("   run 52: SQ1's value row with the basis-function sums in long double) in place of SQ1's.")
    w("   What S14 replaces, kept on record (rule S13's 2^3P rows):")
    for r in replaced14["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    for p in replaced14["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   The E_VP, E_SE and total of 2^3S are rule S13's (and 2^3P's were, before S14): rule S9 (2^3S) and rule S12")
    w("   (2^3P) with S_HR from rule SQ1 (W5 run 50: SH2's and SP5's values carried to quadrature order 14) in place of")
    w("   SH2's and SP5's.")
    w("   What S13 replaces, kept on record (rule S9's 2^3S rows, rule S12's 2^3P rows):")
    for r in replaced13["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
        if "M4_truncation_reading" in r:
            m = r["M4_truncation_reading"]
            w(f"  {'':<27} M4, printed read as truncated (centre {m['centre']}): d = {e(m['diff'])}, U = {e(m['U'], 2)}: "
              f"{m['verdict']}")
    for p in replaced13["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   Before S13, 2^3P's E_VP, E_SE and total were rule S12's: rules S5 to S11 with S_HR of 2^3P from rule SP5 (W5")
    w("   run 48) in place of rule SP3's. Before it, rule S11 put the 3Po (Q_B) and 1Po (Q_C) spin rows of rule PT1 (a transformed")
    w("   sum) in S_spin (E_SE and total), and rule S10 took Q57 of 2^3P from rule QP2 (Omega = 16, quadrature order 12).")
    w("   What S12 replaces, kept on record (rule S11's E_SE and total, rule S10's E_VP; with SP3's S_HR):")
    for r in replaced12["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    for p in replaced12["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   What S11 replaces, kept on record (rule S10: the spin rows of rules PS1 and PS2, as rule S6):")
    for r in replaced11["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    for p in replaced11["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   What S10 replaces, kept on record (rule S8: rules S5 to S7 with Q57 of 2^3P from rule QP1, Omega = 16, order 10):")
    for r in replaced10["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    for p in replaced10["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   What S8 replaced, kept on record (rules S5 to S7, Q57 from H5 at Omega = 12):")
    for r in replaced["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    for p in replaced["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("   Before S13, 2^3S's E_VP, E_SE and total were rule S9's: rules S5 to S8 with Q57 of 2^3S from rule QS1")
    w("   (quadrature order 12).")
    w("   What S9 replaces, kept on record (rules S5 to S7, Q57 from H5 at Omega = 12, order 10):")
    for r in replaced9["rows"]:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
        if "M4_truncation_reading" in r:
            m = r["M4_truncation_reading"]
            w(f"  {'':<27} M4, printed read as truncated (centre {m['centre']}): d = {e(m['diff'])}, U = {e(m['U'], 2)}: "
              f"{m['verdict']}")
    for p in replaced9["pending"]:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']}: ours = {p['A']} + ({p['B']}) h2, u_num(A) {p['u_num_A']}")
    w("")
    w("2. The second-order sums (Tables 2 and 3); Q_B and Q_C rows also against twice the printed value (M3)")
    w(head)
    for r in srows:
        w(fmt_row(r))
        if "M3_twice_printed" in r:
            m = r["M3_twice_printed"]
            w(f"  {'':<27} M3, against 2 x printed = {m['printed_x2']}: d = {e(m['diff'])}, U = {e(m['U'], 2)}: "
              f"{m['verdict']}")
    w("   2^3P's 3Po (Q_B) and 1Po (Q_C) rows are rule PT10's (PT1's transformed sum at (Omega, order) = (12, 10), W5")
    w("   run 76), the rows rules S19 to S24 use (each counted once in S_spin).")
    w("   What PT10 replaces, kept on record (rule PT1, a transformed sum at (10, 8), W5 run 44; the rows rules S11 to")
    w("   S18 used):")
    for r in replaced_pt10:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']}; M3, against 2 x printed: d = {e(r['M3_twice_printed']['diff'])}, "
          f"U = {e(r['M3_twice_printed']['U'], 2)}: {r['M3_twice_printed']['verdict']} (first compared by "
          f"{r['first_compared_by']})")
    w("   What PT1 replaced, kept on record (rule PS1, plain sums):")
    for r in replaced_pt1:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']}; M3, against 2 x printed: d = {e(r['M3_twice_printed']['diff'])}, "
          f"U = {e(r['M3_twice_printed']['U'], 2)}: {r['M3_twice_printed']['verdict']} (first compared by "
          f"{r['first_compared_by']})")
    w("   2^3P's 3Do (Q_B) and 1Do (Q_C) rows are rule PD1's (PT1's transformed sum by run 87's tool at (Omega,")
    w("   Omega_D, order) = (10, 6, 8), W5 run 88), the rows rules S23 and S24 use (each counted once in S_spin).")
    w("   What PD1 replaces, kept on record (rule PS7's 3Do (Q_B) row, PS1's 3D^o code at Omega_D = 12, W5 run 72, the")
    w("   row rules S18 to S22 used; rule PS1's 1Do (Q_C) row, a plain sum at Omega_D = 8, W5 run 6, the row rules S6 to")
    w("   S22 used):")
    for r in replaced_pd1:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']}; M3, against 2 x printed: d = {e(r['M3_twice_printed']['diff'])}, "
          f"U = {e(r['M3_twice_printed']['U'], 2)}: {r['M3_twice_printed']['verdict']} (first compared by "
          f"{r['first_compared_by']})")
    w("   What PS7 replaced, kept on record (rule PS1, plain sums, Omega_D = 8, W5 run 6; the row rules S6 to S17 used):")
    for r in replaced_ps7:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']}; M3, against 2 x printed: d = {e(r['M3_twice_printed']['diff'])}, "
          f"U = {e(r['M3_twice_printed']['U'], 2)}: {r['M3_twice_printed']['verdict']} (first compared by "
          f"{r['first_compared_by']})")
    w("   2^3P's 3Po (Q_D) row is rule PQ1's (PT1's transformed sum with stage D12's u = T1(u_D) at (Omega, order) =")
    w("   (10, 8), W5 run 79), the row rules S20 to S24 use (counted twice in S_spin).")
    w("   What PQ1 replaces, kept on record (rule PS2, a plain sum at (10, 8), W5 run 6; the row rules S6 to S19 used):")
    for r in replaced_pq1:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   2^3P's 3Fo (Q_D) row is rule PQ3's (PQ2's row code with its quadrature split into parts, at (Omega, Omega_F,")
    w("   order) = (10, 8, 8), W5 run 91), the row rule S24 uses (counted twice in S_spin).")
    w("   What PQ3 replaces, kept on record (rule PQ2, PT1's transformed sum with stage D12's u = T3(u_D) at (Omega,")
    w("   Omega_F, order) = (10, 6, 8), W5 run 82; the row rules S21 to S23 used):")
    for r in replaced_pq3:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   What PQ2 replaced, kept on record (rule PS6, PS3's plain sum at Omega_F = 11, W5 run 66; the row rules S17 to")
    w("   S20 used):")
    for r in replaced_pq2:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   What PS6 replaced, kept on record (rule PS5, Omega_F = 10, W5 run 65; the row rule S16 used):")
    for r in replaced_ps6:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   What PS5 replaced, kept on record (rule PS3, 3F^o bases up to Omega_F = 8, W5 run 64; the row rule S15 used):")
    for r in replaced_ps5:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   What PS3 replaced, kept on record (rule PS2, 3F^o bases up to Omega_F = 4):")
    for r in replaced_ps3:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   2^3P's S_HR row is rule SP7's (SQ1's value row with the basis-function sums in long double, W5 run 52), the")
    w("   value rules S14 to S24 use.")
    w("   What SP7 replaces, kept on record (rule SQ1's 2^3P row):")
    for r in replaced_sp7:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   The S_HR row of 2^3S is rule SQ1's (and 2^3P's was, before SP7): SH2's and SP5's values carried to quadrature")
    w("   order 14, W5 run 50, the values rule S13 uses.")
    w("   What SQ1 replaces, kept on record (rules SH2 and SP5):")
    for r in replaced_sq1:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Before SQ1, 2^3P's S_HR row was rule SP5's (run 47's form on new rows, W5 run 48), the value rule S12 used.")
    w("   What SP5 replaced, kept on record (rule SP3):")
    for r in replaced_sp5:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']}: ours {r['ours']} (u {r['u']}), d = {e(r['diff'])}, "
          f"U = {e(r['U'], 2)}: {r['verdict']} (first compared by {r['first_compared_by']})")
    w("   Not W5's: the S_EX rows (H_exch^(5)) of Tables 2 and 3 belong to W4.")
    w("")
    w("3. Status of each row (PREREGISTRATION.md section 0) and the script that first compared it")
    for r in trows + srows:
        w(f"  {r['row']:<18} {r['state']:<8} rule {r['rule']:<4} {r['status']}; first: {r['first_compared_by']}")
    for p in pending:
        w(f"  {p['row']:<18} {p['state']:<8} rule {p['rule']:<4} {p['status']}; pending")
    count = {}
    for r in trows + srows:
        count[r["verdict"]] = count.get(r["verdict"], 0) + 1
    w("")
    w("4. Summary")
    w("  Plain verdicts: " + ", ".join(f"{k}: {v}" for k, v in sorted(count.items())) +
      f"; pending: {len(pending)}")
    w("  Every row whose plain verdict is not 'agree', with the reading or explanation found earlier:")
    cs5 = load("compare_s5.json")
    for r in trows + srows:
        if r["verdict"] == "agree":
            continue
        why = []
        if "M3_twice_printed" in r:
            why.append(f"M3: against twice the printed value, {r['M3_twice_printed']['verdict']}")
        if "M4_truncation_reading" in r:
            why.append(f"M4: printed read as truncated, {r['M4_truncation_reading']['verdict']}")
        if (r["row"], r["state"], r.get("rule")) == ("S_HR", "2^3P", "SP7"):
            why.append("SP10 and SP11 (NOTES 67d, 68e): its basis steps do not fall over Omega = 10 to 14, so SP7's u, "
                       "from one basis step, is not shown to be safe; how this row's u is set is the owner's decision "
                       "(NOTES 72h item 2)")
        if r["row"] == "E_VP" and cs5.get(f"E_VP {r['state']}", {}).get("explained") is True:
            c = cs5[f"E_VP {r['state']}"]
            why.append(f"VP3: ours minus the printed formula at our inputs is {c['ours_minus_formula']}, exactly "
                       f"VP3's (13/126 - 13/63) Q6T/pi (compare_s5.json, at rule S5's inputs)")
        w(f"    {r['row']} {r['state']}: {r['verdict']}; " + ("; ".join(why) if why else "no reading found earlier"))
    w("  VP3 (NOTES 10b, 19, 29, 30): our E_VP electron-electron coefficient is 26/63, the printed one 52/63; the")
    w("  two E_VP rows above that are more than 3U apart differ from the printed formula at our inputs by exactly")
    w("  that (compare_s5.py). A suspected error in a published formula, not confirmed by W5c or an expert.")
    w("  M3 (NOTES 11d, 15d): every Q_B and Q_C row agrees with twice its printed value, the Q_D rows with the")
    w("  printed value; Table 5 counts every row twice, which is what the derived formula needs.")
    res = {"script": "table_w5.py", "h2": None if h2 is None else args.h2, "guards": g, "terms": trows,
           "pending": pending, "second_order": srows, "verdict_counts": count, "replaced_by_S8": replaced,
           "replaced_by_S9": replaced9, "replaced_by_S10": replaced10, "replaced_by_S11": replaced11,
           "replaced_by_PT1": replaced_pt1, "replaced_by_S12": replaced12, "replaced_by_SP5": replaced_sp5,
           "replaced_by_S13": replaced13, "replaced_by_SQ1": replaced_sq1, "replaced_by_S14": replaced14,
           "replaced_by_SP7": replaced_sp7, "replaced_by_S15": replaced15, "replaced_by_PS3": replaced_ps3,
           "replaced_by_S16": replaced16, "replaced_by_PS5": replaced_ps5, "replaced_by_S17": replaced17,
           "replaced_by_PS6": replaced_ps6, "replaced_by_S18": replaced18, "replaced_by_PS7": replaced_ps7,
           "replaced_by_S19": replaced19, "replaced_by_PT10": replaced_pt10,
           "replaced_by_S20": replaced20, "replaced_by_PQ1": replaced_pq1,
           "replaced_by_S21": replaced21, "replaced_by_PQ2": replaced_pq2, "replaced_by_S22": replaced22,
           "replaced_by_S23": replaced23, "replaced_by_PD1": replaced_pd1,
           "replaced_by_S24": replaced24, "replaced_by_PQ3": replaced_pq3}
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "table_w5.json").write_text(json.dumps(res, indent=1) + "\n")
    (outdir / "table_w5_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
