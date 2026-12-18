# R3c: per-term comparison (NOTES.md 8cj; made by `compare_r3c.py`)

Rule: PREREGISTRATION.md section 2. U = u(mine) + u(ref); agree if |d| <= U, disagree if |d| > 3U (to be confirmed), in between otherwise. Where the reference states no u, u(ref) = 0 and the verdict with u(ref) = h (half a unit of its last printed digit) is also given. Mine are estimates except -E_Dirac and E_LG. The blindness column says what I had seen of the reference before computing my value (NOTES.md section 0).

## Against the published values

| term | mine (u) | reference (u; h) | source | d | U | verdict | verdict with h | my blindness |
|---|---|---|---|---|---|---|---|---|
| E_Q | 13.0521090942 (3.2e-07) | 13.052109 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_Q$', column '2^3S' | 9.42e-08 | 3.2e-07 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E'_A | -17.1898173643 (0.00022) | -17.189809(10) (1e-05; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E'_A$', column '2^3S' | -8.36e-06 | 0.000227 | agree | (u stated) | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_B | -0.0187222153022 (3.2e-06) | -0.018722 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_B$', column '2^3S' | -2.15e-07 | 3.17e-06 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_C | -0.00110776605142 (6.9e-07) | -0.001108 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_C$', column '2^3S' | 2.34e-07 | 6.91e-07 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_D | -0.00384881486803 (3.3e-06) | -0.003848 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_D$', column '2^3S' | -8.15e-07 | 3.33e-06 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph); its row again in run 10 |
| -E_Dirac(He+) | 4 (0) | 4.000000 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$-E_{\rm Dirac}({\rm He}^+)$', column '2^3S' | 0 | 0 | agree | agree | exact |
| m alpha^6 Subtotal | -0.161387066347 (0.00022) | -0.161377(10) (1e-05; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row 'Subtotal', column '2^3S' | -1.01e-05 | 0.000235 | agree | (u stated) | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_R1 | 3.62539765447 (6.6e-07) | 3.625397 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_{R1}$', column '2^3S' | 6.54e-07 | 6.61e-07 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_R2 | 0.0323307489243 (5.9e-09) | 0.032331 (none stated; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_{R2}$', column '2^3S' | -2.51e-07 | 5.89e-09 | disagree (> 3U), to be confirmed | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| E_LG | 0 (0) | 0.0 (none stated; h 0.05) | P06 (physics/0610122v3) Table 2 (TBL2), row '$E_{LG}$', column '2^3S' | 0 | 0 | agree | agree | exact |
| m alpha^6 Total | 3.49634133705 (0.00023) | 3.496351(10) (1e-05; h 5e-07) | P06 (physics/0610122v3) Table 2 (TBL2), row 'Total', column '2^3S' | -9.66e-06 | 0.000236 | agree | (u stated) | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| ln k0 | 4.364037957 (7.8e-06) | 4.364036820476(1) (1e-12; h 5e-13) | K19 (1905.08248v2) Table 1 (tb:results), row '2', column 'n^3S' | 1.14e-06 | 7.81e-06 | agree | (u stated) | not strictly blind: my training memory holds it to about four digits (run 15) |
| E_i | 1.19006346397 (0.00083) | 1.19005 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{i}$', column '2^3S' | 1.35e-05 | 0.000832 | agree | agree | blind |
| E_ii | 0.0444598716765 (2.5e-05) | 0.04446 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{ii}$', column '2^3S' | -1.28e-07 | 2.47e-05 | agree | agree | blind |
| E_iii | -0.00244117499204 (4.5e-06) | 0.02511 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{iii}$', column '2^3S' | -0.0276 | 4.48e-06 | disagree (> 3U), to be confirmed | disagree (> 3U), to be confirmed | not blind: PYP16's printed value (breach 7) |
| E_iv | 0.0184866530311 (1.7e-05) | 0.01848 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{iv}$', column '2^3S' | 6.65e-06 | 1.71e-05 | agree | agree | not blind: the published value and u (run 28) |
| E_v | -58.0480608718 (7.5e-07) | -58.04806 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{v}$', column '2^3S' | -8.72e-07 | 7.52e-07 | in between | agree | blind |
| E_vi | 56.9456879403 (2.5e-06) | 56.94569 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{vi}$', column '2^3S' | -2.06e-06 | 2.54e-06 | agree | agree | blind |
| E_i + ... + E_vi | 0.148195882193 (0.00088) | 0.17572 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row 'Subtotal', column '2^3S' | -0.0275 | 0.000881 | disagree (> 3U), to be confirmed | disagree (> 3U), to be confirmed | blind |
| E_vii row | -14.142955173 (3.8e-06) | -11.86715 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row '$E_\textrm{vii}$', column '2^3S' | -2.28 | 3.8e-06 | disagree (> 3U), to be confirmed | disagree (> 3U), to be confirmed | not blind: PYP16's E_vii row (breach 10) |
| m alpha^6 recoil row | -13.9947592908 (0.00089) | -11.69145 (none stated; h 5e-06) | PYP16 (1610.04060v1) Table 3 (Es), row 'Sum', column '2^3S' | -2.3 | 0.000885 | disagree (> 3U), to be confirmed | disagree (> 3U), to be confirmed | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |

## Against the lead's claimed values (R3)

| term | mine (u) | reference (u; h) | source | d | U | verdict | verdict with h | my blindness |
|---|---|---|---|---|---|---|---|---|
| ln k0 | 4.364037957 (7.8e-06) | 4.364037952995140 (5.4e-05; h 5e-16) | lead, P-078, P-079, P-080 | 4e-09 | 6.18e-05 | agree | (u stated) | not blind: the lead's value and u (breaches 3 to 6), its method (breach 7) |
| E_Q | 13.0521090942 (3.2e-07) | 13.052109146916568 (1.7e-07; h 5e-16) | lead, P-077 | -5.27e-08 | 4.9e-07 | agree | (u stated) | blind |
| E'_A | -17.1898173643 (0.00022) | -17.189815033000000 (1.4e-06; h 5e-16) | lead, P-087, P-088, P-089, P-091, P-107 | -2.33e-06 | 0.000219 | agree | (u stated) | no number; the lead's verdicts seen ('agrees'; an older row 'in between', breaches 4, 7) |
| E_B | -0.0187222153022 (3.2e-06) | -0.018722076127000 (4.5e-07; h 5e-16) | lead, P-083 | -1.39e-07 | 3.62e-06 | agree | (u stated) | blind |
| E_C | -0.00110776605142 (6.9e-07) | -0.001107754974000 (3.5e-08; h 5e-16) | lead, P-083 | -1.11e-08 | 7.26e-07 | agree | (u stated) | blind |
| E_D | -0.00384881486803 (3.3e-06) | -0.003847561693000 (2.5e-07; h 5e-16) | lead, P-085 | -1.25e-06 | 3.58e-06 | agree | (u stated) | blind |
| m alpha^6 Subtotal | -0.161387066347 (0.00022) | -0.161383279000000 (2.3e-06; h 5e-16) | lead, P-091 | -3.79e-06 | 0.000227 | agree | (u stated) | blind |
| E_R1 | 3.62539765447 (6.6e-07) | 3.625397493559193 (7.9e-08; h 5e-16) | lead, P-071 | 1.61e-07 | 7.4e-07 | agree | (u stated) | blind |
| E_R2 | 0.0323307489243 (5.9e-09) | 0.032330747489344 (7e-10; h 5e-16) | lead, P-071 | 1.43e-09 | 6.59e-09 | agree | (u stated) | blind |
| m alpha^6 Total | 3.49634133705 (0.00023) | 3.496344962000000 (2.4e-06; h 5e-16) | lead, P-091 | -3.62e-06 | 0.000228 | agree | (u stated) | not blind: the lead's m alpha^6 total with u (breaches 3, 5, 6) |
| E_i | 1.19006346397 (0.00083) | 1.190058176700000 (0.00041; h 5e-16) | lead, P-108 | 5.29e-06 | 0.00124 | agree | (u stated) | not blind: the lead's value (breach 1), its u, U and difference (breaches 4, 5) |
| E_ii | 0.0444598716765 (2.5e-05) | 0.044462054117500 (2.4e-05; h 5e-16) | lead, P-102, P-108 | -2.18e-06 | 4.87e-05 | agree | (u stated) | not blind: two trial numbers of the lead (breach 4) |
| E_iii | -0.00244117499204 (4.5e-06) | -0.002440816875260 (9.9e-06; h 5e-16) | lead, P-103, P-108 | -3.58e-07 | 1.44e-05 | agree | (u stated) | not blind: the lead's value, u and verdict 'disagree' (breaches 2, 4, 7) |
| E_iv | 0.0184866530311 (1.7e-05) | 0.018480338050500 (1.6e-06; h 5e-16) | lead, P-101, P-108 | 6.31e-06 | 1.87e-05 | agree | (u stated) | not blind: the lead's value, u and verdict (run 28) |
| E_v | -58.0480608718 (7.5e-07) | -58.048062116781870 (4.5e-06; h 5e-16) | lead, P-097 | 1.24e-06 | 5.25e-06 | agree | (u stated) | not blind as to size: E_v and E_vi cancel to about two per cent (breach 8); sizes of the six smaller parts (breach 4) |
| E_vi | 56.9456879403 (2.5e-06) | 56.945687469119630 (1.3e-06; h 5e-16) | lead, P-099 | 4.71e-07 | 3.84e-06 | agree | (u stated) | not blind as to size: E_v and E_vi cancel to about two per cent (breach 8); sizes of the six smaller parts (breach 4) |
| E_vii row | -14.142955173 (3.8e-06) | -11.867154628200000 (5.5e-05; h 5e-16) | lead, P-094 | -2.28 | 5.88e-05 | disagree (> 3U), to be confirmed | (u stated) | not blind: the lead's E_vii (breach 7) |
| m alpha^6 recoil row | -13.9947592908 (0.00089) | -11.7189695 (0.00051; h 5e-08) | lead, P-108 | -2.28 | 0.0014 | disagree (> 3U), to be confirmed | (u stated) | not blind: the lead's row (breach 1) |


## Diagnostics, outside the rule: like-for-like readings (written after the rows above were seen)

Not verdicts. The same arithmetic, for the two places where my claimed value and the lead's differ by a choice of reading: the factor π in PYP16's H₈ and H₉ (NOTES.md 7a; the lead's P-094) and the sign of E_iii's cross term (7b; the lead's P-103).

| reading | mine (u) | other (u) | other source | d | U | same arithmetic |
|---|---|---|---|---|---|---|
| E_vii row, H8 and H9 as printed | -11.8671540786 (3.4e-06) | -11.8671546282 (5.5e-05) | lead (P-094, e6_recoil_vii_23S.json 'values') | 5.5e-07 | 5.85e-05 | agree |
| E_vii row, H8 and H9 as printed | -11.8671540786 (3.4e-06) | -11.86715 (5e-06) | PYP16 Table 3, printed -11.86715 (u none; h 5e-6) | -4.08e-06 | 8.38e-06 | agree |
| E_vii row, H8 and H9 times pi (my claimed value) | -14.142955173 (3.8e-06) | -14.1429555975 (5e-11) | lead (P-094, 'with_pi_in_H8_H9_NOT_COMPARED'; u none stated, h 5e-11) | 4.24e-07 | 3.8e-06 | agree |
| m alpha^6 recoil row, H8 and H9 as printed | -11.7189581958 (0.00088) | -11.7189695 (0.00051) | lead (P-108: -11.718 969 5, u 5.1e-4) | 1.13e-05 | 0.00139 | agree |
| E_iii with its cross term X_C reversed (S + M - X) | 0.0251078988002 (4.5e-06) | 0.02511 (5e-06) | PYP16 Table 3, printed 0.02511 (u none; h 5e-6) | -2.1e-06 | 9.48e-06 | agree |
