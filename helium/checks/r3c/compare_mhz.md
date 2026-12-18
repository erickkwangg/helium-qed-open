# R3c: comparisons in MHz (NOTES.md 8cl; made by `compare_mhz.py`)

Rule: PREREGISTRATION.md section 2. U = u(mine) + u(ref); agree if |d| <= U, disagree if |d| > 3U (to be confirmed), in between otherwise. Where the reference states no u, u(ref) = 0 and the verdict with u(ref) = h (half a unit of its last printed digit) is also given. Mine are estimates except -E_Dirac and E_LG. The blindness column says what I had seen of the reference before computing my value (NOTES.md section 0).

## Against the published values

| term | mine (u) | reference (u; h) | source | d | U | verdict | verdict with h | my blindness |
|---|---|---|---|---|---|---|---|---|
| alpha^2 (m/M)^0 | -1152953922.33 (0.25) | -1152953922.384(2) (0.002; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^2$' in the 2^3S block, column '(m/M)^0' | 0.0506 | 0.253 | agree | (u stated) | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |
| alpha^2 (m/M)^1 | 164775.354135 (7.3e-05) | 164775.354 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^2$' in the 2^3S block, column '(m/M)^1' | 0.000135 | 7.31e-05 | in between | agree | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |
| alpha^2 (m/M)^2 | -30.6200765619 (5.8e-08) | -30.620 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^2$' in the 2^3S block, column '(m/M)^2' | -7.66e-05 | 5.8e-08 | disagree (> 3U), to be confirmed | agree | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |
| alpha^4 (m/M)^0 | -57629.3179703 (0.019) | -57629.312 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^4$' in the 2^3S block, column '(m/M)^0' | -0.00597 | 0.0191 | agree | agree | P06 read in full in run 1; whether it prints E^(4) is not recorded |
| alpha^4 (m/M)^1 | 4.28395550176 (4.8e-05) | 4.284 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^4$' in the 2^3S block, column '(m/M)^1' | -4.45e-05 | 4.81e-05 | agree | agree | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |
| alpha^5 (m/M)^0 | 3999.4112398 (0.14) | 3999.431 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^5$' in the 2^3S block, column '(m/M)^0' | -0.0198 | 0.142 | agree | agree | not blind: eight alpha^5 rows of PPY17's tables printed by a grep (run 15) |
| alpha^5 (m/M)^1 | -0.799724858864 (0.00023) | -0.800 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^5$' in the 2^3S block, column '(m/M)^1' | 0.000275 | 0.000232 | in between | agree | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |
| alpha^6 (m/M)^0 | 65.2349257982 (0.0042) | 65.235 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^6$' in the 2^3S block, column '(m/M)^0' | -7.42e-05 | 0.00421 | agree | agree | not blind: P06's Table II was read with its formulas in run 1 (section 0, first paragraph) |
| alpha^6 (m/M)^1 | -0.0357971282095 (2.3e-06) | -0.030 (none stated; h 0.0005) | PYP21 (2103.01037v2) Table 6 (tab:5), row '$\alpha^6$' in the 2^3S block, column '(m/M)^1' | -0.0058 | 2.26e-06 | disagree (> 3U), to be confirmed | disagree (> 3U), to be confirmed | signs and digit counts only: PYP21's sixth table printed with every digit masked (run 18) |

## Against the lead's claimed values (R3)

| term | mine (u) | reference (u; h) | source | d | U | verdict | verdict with h | my blindness |
|---|---|---|---|---|---|---|---|---|
| alpha^2 (m/M)^1 | 164775.354135 (7.3e-05) | 164775.354137812876172 (4.9e-07; h 5e-16) | lead, P-092 | -3.22e-06 | 7.36e-05 | agree | (u stated) | not blind: the lead's 'two recoil rows' with u (breaches 3 to 6); which two is not recorded, so every recoil row is marked |
| alpha^2 (m/M)^2 | -30.6200765619 (5.8e-08) | -30.620076553517660 (1e-09; h 5e-16) | lead, P-092 | -8.36e-09 | 5.9e-08 | agree | (u stated) | not blind: the lead's 'two recoil rows' with u (breaches 3 to 6); which two is not recorded, so every recoil row is marked |
| alpha^4 (m/M)^0 | -57629.3179703 (0.019) | -57629.322664637200000 (0.022; h 5e-16) | lead, P-077 | 0.00469 | 0.0411 | agree | (u stated) | blind |
| alpha^4 (m/M)^1 | 4.28395550176 (4.8e-05) | 4.283953183135200 (5.8e-05; h 5e-16) | lead, P-100 | 2.32e-06 | 0.000106 | agree | (u stated) | not blind: the lead's 'two recoil rows' with u (breaches 3 to 6); which two is not recorded, so every recoil row is marked |
| alpha^5 (m/M)^0 | 3999.4112398 (0.14) | 3999.411063976987765 (0.97; h 5e-16) | lead, P-109 | 0.000176 | 1.11 | agree | (u stated) | not blind: the lead's m alpha^5 total (breaches 3, 5, 6) |
| alpha^5 (m/M)^1 | -0.799724858864 (0.00023) | -0.799704315249000 (0.00049; h 5e-16) | lead, P-093, P-095, P-109 | -2.05e-05 | 0.000722 | agree | (u stated) | not blind: the lead's 'two recoil rows' with u (breaches 3 to 6); which two is not recorded, so every recoil row is marked |
| alpha^6 (m/M)^0 | 65.2349257982 (0.0042) | 65.234993000000000 (4.4e-05; h 5e-16) | lead, P-091, P-109 | -6.72e-05 | 0.00425 | agree | (u stated) | not blind: the lead's m alpha^6 total with u (breaches 3, 5, 6) |
| alpha^6 (m/M)^1 | -0.0357971282095 (2.3e-06) | -0.029975896000000 (1.3e-06; h 5e-16) | lead, P-108, P-109 | -0.00582 | 3.56e-06 | disagree (> 3U), to be confirmed | (u stated) | not blind: the lead's row (breach 1) |

