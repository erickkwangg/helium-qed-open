# W2 lower orders for helium 2³S (task R3, the competence gate)

Preregistered work (PREREGISTRATION.md sections 2 to 4). Lead: Claude Fable 5.2, max effort (DEVIATIONS.md D-005). Every number below is an **estimate** unless marked exact; uncertainties *u* follow section 2 of the plan (twice the change between the two largest bases). Humans judge the gate; nothing here marks it.

**Status after run 1 (2026-12-15): in progress.** Two of the per-term rows are computed and compared (E_R1, E_R2: agree). The Bethe logarithm method is built and tested on two cases with known answers, but the helium value is **not converged**, so no helium ln k₀ and no mα⁵ total are claimed yet. E_Q and the second-order terms of mα⁶ are not started.

**Status after run 2 (2026-12-15): in progress.** Six rows are computed and compared (ln k₀, mα⁵, mα⁴, E_Q, E_R1, E_R2: all agree by the rule), but the helium ln k₀ carries u = 3.9 × 10⁻⁵, far wider than the gate needs. The second-order terms and the recoil rows are not started. Run 2 is section 8; its table (8d) and plan (8e) replace the table of section 2 and steps 1 to 3 of section 7.

**Status after run 3 (2026-12-15): in progress.** No new row. Run 3 found why the helium ln k₀ did not converge in run 2 (the weight on the highest pseudostates changes from basis to basis; section 9c), built an estimate that does not use those pseudostates (9d), and a basis family that closes both sum rules (9e). By run 2's rule, u of ln k₀ grew to 5.4 × 10⁻⁵ (9g). The value is unchanged. Section 9h is the plan and the rule for the next run.

**Status after run 4 (2026-12-15): in progress.** No new row and no new helium value. Run 4 measured the first convergence steps of the basis family of 9h at 14 rungs (section 10). Three of them are about 10⁻⁶ (one more spectator power: +1.0 × 10⁻⁶; r₁₂ on the low rungs: +1.2 × 10⁻⁶; the larger S state: −1.5 × 10⁻⁶), so the family as run so far is far from the 6 × 10⁻⁸ that the gate needs, and the number noted in 9e as "seen" was a coincidence. The B step is explained and should end at B = 5 (10d, tested on the wave function; the run with B = 5 is still to do). The Ω_S step is the error of the Ω_S = 8 state and ends at Ω_S = 12 (12 → 14: +3 × 10⁻⁹). Ω_x does not converge yet. Section 10f is the plan: E′_A first, the Bethe logarithm's open directions in the background.

**Status after run 5 (2026-12-16): in progress.** One new row: E′_A = −17.189 725 (u 1.44 × 10⁻⁴), which agrees with P06's −17.189 809(10) by the rule (section 11). It comes from a transformed second-order sum that takes the logarithm at the nuclei out analytically; the sum as defined converges far too slowly in our basis (−15.94 at Ω = 8). Bethe logarithm: one more spectator power, B 4 → 5, moves the 14-rung estimate by +9.7 × 10⁻⁹ (10d predicted about 10⁻⁸); no new ln k₀ value. Seven of about ten rows are now compared. Still missing: E_B, E_C, E_D, the recoil rows, the totals, and a helium ln k₀ with a useful u.

**Status after run 6 (2026-12-16): in progress.** Two new rows: E_B = −0.018 722 076 (u 4.5 × 10⁻⁷) and E_C = −0.001 107 755 (u 3.5 × 10⁻⁸), which agree with P06's −0.018 722 and −0.001 108 by the rule (section 12). They are second-order sums over Pᵉ states, computed by a transformed sum like E′_A's; the sums as defined converge far too slowly. One more basis for E′_A (Ω = 12) made that row worse: its right-hand side is computed in double precision, and the solve amplifies the rounding noise (measured effect: 1.2 × 10⁻³). By the rule, amended after the comparison to add that measured term to u, E′_A is now −17.190 130 with u 2.0 × 10⁻³ (was −17.189 725, u 1.44 × 10⁻⁴); it still agrees, weakly. Nine rows are compared, and all nine agree. Still missing: E_D, the recoil rows, the totals, a repaired E′_A, and a helium ln k₀ with a useful u.

**Status after run 7 (2026-12-16): in progress.** One new term: E_D = −0.003 847 562 (u 2.5 × 10⁻⁷), which agrees with P06's −0.003 848 by the rule (section 13). It is a second-order sum over ³Dᵉ states, computed by a transformed sum like those of E_B and E_C, with new exact matrices for D states. With E_D every infinite-mass term of the mα⁶ table has a value, so a first subtotal and total are formed from the stored rows: total 3.496 030 (u 2.0 × 10⁻³) against P06's 3.496 351(10); it agrees, but weakly: the difference (−3.2 × 10⁻⁴) and nearly all of u are those of the E′_A row, which still needs repair. Thirteen rows are compared, and all thirteen agree. Still missing: a repaired E′_A, a helium ln k₀ with a useful u, and the recoil rows.

**Status after run 8 (2026-12-16): in progress.** E′_A is repaired and sharper, but not settled. With its right-hand side in long double the rounding problem of run 6 is gone (the test that showed 1.2 × 10⁻³ now shows 1.9 × 10⁻¹⁰), and the sum with one term taken out gives −17.189 741 (u 5.5 × 10⁻⁵) at Ω = 12. A second term, for the point where the electrons meet, gives −17.189 767 5 (u 1.1 × 10⁻⁴) at Ω = 10; by a decision pushed before its rows existed this is the project's E′_A row. Against P06's −17.189 809(10) the first is "in between" (by 3 × 10⁻⁶) and the second "agrees". The mα⁶ total is 3.496 392 (u 1.1 × 10⁻⁴) against 3.496 351(10): it agrees, nineteen times sharper than in run 7. Fourteen rows are compared: thirteen agree, one is in between. A third slow term, at the nuclei, is found and its cure tested at points (section 14e). Still missing: that third term in E′_A, a helium ln k₀ with a useful u, and the recoil rows.

**Status after run 9 (2026-12-16): in progress.** The third term that run 8 found (14e) is built into E′_A's sum (section 15). Its second-order part now converges two hundred times faster (last basis step +3.7 × 10⁻⁸; with two terms −6.9 × 10⁻⁶), and the row moves by +8.2 × 10⁻⁷ from Ω = 10 to 12 and by −5.3 × 10⁻⁷ from quadrature order 10 to 12. **But the rule fixed in advance gives no value:** it demands that the second-order part fall as the basis grows, and from Ω = 10 to 12 it rises, by that 3.7 × 10⁻⁸. So nothing new was compared; E′_A stays unsettled as after run 8 (project's row −17.189 767 5, u 1.1 × 10⁻⁴, agree; cross-check in between). For information only: the Ω = 12 row is −17.189 814 9. Section 15d says why I think the row is sound and the check is the wrong test; 15g is the test that decides it, run at the end of the run: with the state held fixed the second-order part falls (by 7.0 × 10⁻⁸), so the rise is the state's own change. The rule's outcome is not changed by that. 15f is the plan. Still missing for the gate: a settled E′_A, a sharp ln k₀, the recoil rows.

**Status after run 10 (2026-12-16): in progress.** One more basis for the three-term E′_A sum, Ω = 14 (988 functions), under a rule pushed before its row (section 16). **The rule gives no value again, this time through its rounding guard:** the same sum in another summation order changes the second-order part by 2.4 × 10⁻⁶ at Ω = 14 (5.8 × 10⁻¹⁰ at Ω = 12), above the 10⁻⁶ fixed in advance. So nothing new was compared, and E′_A stays as after run 8 (project's row −17.189 767 5, u 1.1 × 10⁻⁴, agree; cross-check in between). The row itself, −17.189 817 4, lies 2.5 × 10⁻⁶ below the row of Ω = 12, and diagnostics show two separate rounding effects at Ω = 14: the long-double right-hand side is no longer precise enough for the solve (16d, item 1), and the double-precision wave function at the points makes the new expectation values uncertain by about 7 × 10⁻⁷ (16d, item 3), which the rule's rounding test cannot see. The row of Ω = 12 is not affected at that level (below 2 × 10⁻⁹ by the same tests). 16f is the plan: with the owner's answer, read run 9's rows; without it, a row at Ω = 13. Still missing for the gate: a settled E′_A, a sharp ln k₀, the recoil rows.

**Status after run 11 (2026-12-16): in progress.** A row at Ω = 13 (812 functions) of the three-term sum, under a rule pushed before it (section 17), gives **E′_A = −17.189 815 0 with u = 1.4 × 10⁻⁶**: every check of the rule holds, among them three new ones that the spoiled row of Ω = 14 fails. Against P06's −17.189 809(10) the difference is −6.0 × 10⁻⁶ with U = 1.1 × 10⁻⁵: "agree"; our u is seven times smaller than the published one. By run 9's criterion this is the project's E′_A row. The mα⁶ total is 3.496 345 0 (u 2.4 × 10⁻⁶) against 3.496 351(10): "agree". Fifteen rows are compared: fourteen agree, and one, the older one-term value of E′_A kept as a cross-check, is in between. So every row of the infinite-mass table has a value that agrees; ln k₀ and mα⁵ agree with a wide u (5.4 × 10⁻⁵ and 0.97 MHz). A sharper ln k₀ needs bases beyond the sandbox: the runs, their rule and a driver script are written as task R3a for the DGX Spark (17g). 17h is the plan. Still missing: the recoil rows (a question of scope for the owner) and the sharp ln k₀.

**Status after run 12 (2026-12-16): in progress.** The recoil rows are started (section 18), with the pieces that need the wave function only. PPY17's recoil formula for mα⁵ is code, and on hydrogen it equals the textbook reduced-mass and Salpeter terms exactly. The 2³S state perturbed by the nuclear kinetic energy gives the nonrelativistic recoil series: as helium minus He⁺ its three rows are 164 775.354 138, −30.620 076 6 and 0.006 354 4 MHz, and all three agree with PYP21 Table 6 (U = 5 × 10⁻⁴, the reference's half last digit). **The mα⁵ recoil row has no value yet:** it is c₀ + c₁y with c₀ = −0.787 918 6 MHz (u 1.4 × 10⁻⁴) and c₁ = −2.468 350 9 MHz, and y, the part of the Bethe logarithm's mass dependence that mass polarization causes, is not computed. A formula check with K19's published y gives −0.799 731 against the printed −0.800; that is not a comparison of a row of ours. Eighteen rows have a value: seventeen agree, and one, the oldest E′_A cross-check, is in between. A first test for y (18h), on a case with a known answer: on the production family's ladder a difference of two Bethe-logarithm runs is good to 2.5 × 10⁻³ at 14 rungs and 1.2 × 10⁻⁴ at 18, so y (needed to 2 × 10⁻⁴) looks within reach of the cloud sandbox. 18h is the plan. Still missing: y, the mα⁶ recoil row (a question of scope for the owner), and the sharp ln k₀ (task R3a).

**Status after run 13 (2026-12-16): in progress.** The mα⁵ recoil row has a value (section 19). y, the part of the Bethe logarithm's mass dependence that mass polarization causes, is computed with our own code: the atom with H + κ p⃗₁·p⃗₂ at κ = ±1/100, the exact matrix of p⃗₁·p⃗₂ on the ³P basis (new; four exact checks), and a rule pushed before its runs. **y = 0.004 787 4 (u 3.8 × 10⁻⁴), and E^(5,1) = c₀ + c₁y = −0.799 735 MHz (u 1.07 × 10⁻³) against PYP21's −0.800: "agree"**, with U = 1.6 × 10⁻³, three times the reference's half last digit, so a weak statement. Two thirds of u is one direction of the rule: one power of r₁₂ on the four lowest rungs moves y by 2.7 %. A diagnostic pair outside the rule, with r₁₂ on six rungs, moves y by 1.7 × 10⁻⁷ only and passes the sum-rule test best, so that step looks like an artifact of the cut; the rule's u keeps it, and a new rule in the next run can be much sharper (19c, 19g). **E_vii, the contact part of the mα⁶ recoil row, is −11.867 154 6 (u 5.5 × 10⁻⁵) and agrees with PYP16 Table 3**; the other six parts (0.45 kHz together) are not computed, so that row has no value. **An open question, recorded and not resolved (19f):** as printed, PYP16's H₈ and H₉ give on hydrogen the cited hydrogen results divided by π; the published E_vii follows the printed form, in PYP16 and in the companion paper on singlets; with the π the 2³S row would change by −5.82 kHz. It is not a claim of an error. Twenty rows have a value: nineteen agree, and one, the oldest E′_A cross-check, is in between; one row has no value. 19g is the plan. Still missing: the six other parts of the mα⁶ recoil row (a question of scope for the owner), a sharper y, and the sharp ln k₀ (task R3a).

**Status after run 14 (2026-12-16): in progress.** y is 2.7 times sharper (section 20). Under a second rule, pushed before its runs, in a family that has r₁₂ on the low rungs from the start: **y = 0.004 774 8 (u 1.41 × 10⁻⁴), and E^(5,1) = −0.799 704 MHz (u 4.9 × 10⁻⁴) against PYP21's −0.800: "agree"**, with U = 9.9 × 10⁻⁴, twice the reference's half last digit. By the criterion fixed first this is the project's row; run 13's row stays beside it as a cross-check. The family the rule takes its value from (r₁₂ on eight rungs) passes the sum-rule test worst of the five, and its y lies 1.2 × 10⁻⁵ below the families with r₁₂ on six rungs; a diagnostic pair outside the rule (ten rungs) agrees with it to 9 × 10⁻⁸, so that step is real and the cut is converged there (20b, 20d). More than half of u is a borrowed proxy, the scaling test of run 13. Twenty-one rows have a value: twenty agree, and one, the oldest E′_A cross-check, is in between; the mα⁶ recoil row has no value. Three facts from the literature (20e, 20f): a 2021 review prints the mα⁵ recoil formula as run 12 read it; **the open question about π in PYP16's H₈ and H₉ has a second source (CODATA 2010) and now covers the whole of H₉**, still as a question and not as a claim of an error; and PYP16's formula for E_v is code that returns the paper's printed E_v from the paper's printed inputs. 20g is the plan: unless the owner says the gate does not need the mα⁶ recoil row, the next run starts it with E_v. Still missing: that row (six of seven parts), and the sharp ln k₀ (task R3a).

**Status after run 15 (2026-12-16): in progress.** The mα⁶ recoil row is started (section 21). E_v, the fifth of its seven parts (27 first-order changes of expectation values under the nuclear kinetic energy), has a value under a rule pushed before its rows: **E_v = −58.048 062 1 (u 4.5 × 10⁻⁶) against PYP16 Table 3's −58.048 06: "agree"**, with U = 9.5 × 10⁻⁶, twice the reference's rounding. The method splits the nuclear kinetic energy into the electrons' kinetic energy, which only stretches the atom (its effect is exact and needs the stored unperturbed values only), and p⃗₁·p⃗₂ (0.13 % of the sum; a five-point derivative on three bases). A diagnostic row outside the rule (Ω = 14) moves the small part by 1.25 × 10⁻⁷ only, so the rule's u is generous. PYP16's formula for E_vi is code and returns the paper's E_vi from the paper's own inputs; 33 of its 35 operators exist here already, Q₄₀, Q₄₁ and δ_M E⁽⁴⁾ do not. Twenty-two rows have a value: twenty-one agree, and one cross-check is in between. The mα⁶ recoil row has no value: two of its seven parts are compared (E_v, E_vii), and E_v cancels 98 % against E_vi. Section 21f is the plan.

**Status after run 16 (2026-12-16): in progress.** E_vi, the sixth of the seven parts of the mα⁶ recoil row (35 expectation values in the unperturbed state), has a value under a rule pushed before its rows (section 22): **E_vi = 56.945 687 5 (u 1.3 × 10⁻⁶) against PYP16 Table 3's 56.945 69: "agree"**, with U = 6.3 × 10⁻⁶. What was missing is computed: Q₄₀ = p₁²p₂²P² from coefficient tables of the two Laplacians (no Cartesian third derivatives), Q₄₁ from the Hessian alone, and δ_M E⁽⁴⁾ = 0.089 185 165 (u 1.2 × 10⁻⁶) as the sum of a stretching part, a mass-polarization part and the recoil term of the Breit Hamiltonian (the first and the last cancel to 0.3 %; on hydrogen-like 1s the sum is exactly zero). A by-product, added after the rule: the mα⁴ recoil row, 4.283 953 MHz (u 5.8 × 10⁻⁵) against PYP21's 4.284: "agree". A diagnostic row outside the rule (Ω = 14) moves the new pieces by 5 × 10⁻⁸ or less. Twenty-four rows have a value: twenty-three agree, and one cross-check is in between. The mα⁶ recoil row has no value: three of its seven parts are compared (E_v, E_vi, E_vii); E_i to E_iv, the parts with second-order sums, are not computed. Section 22f is the plan.

**Status after run 21 (2026-12-16): the task is closed (`done` in `helium/TASKS.md`). That is the status of the task's "Done when" list, and it marks no gate.** (Runs 17 to 20 have no paragraph here; they are sections 23 to 26.) Every row of the comparison table has a value: 29 rows, 27 agree, 1 is in between (an older cross-check of E′_A), 1 (E_iii) carries the unconfirmed word "disagree". The mα⁶ total agrees as sharply as the published digits allow. The mα⁵ total agrees with a wide u (0.97 MHz), all of it from ln k₀ (u 5.4 × 10⁻⁵). Section 27 says why the task was closed, how sharp each comparison is (`gate_summary.txt`), what the humans should weigh, and where the remaining work went: R3b (the sharp ln k₀, after R3a on the DGX Spark) and R3d (three refinements, after the blind check R3c).

## 1. Sources and formulas

arXiv LaTeX sources, downloaded 2026-12-15 (SHA-256 of the e-print file):

| Key | arXiv | SHA-256 | Used for |
|---|---|---|---|
| P06 | physics/0610122v3 (`h6hel.tex`) | 8dc9642e…4f45dc55 | ℰ⁽⁵⁾: eq. (4), label `04`, with the two definitions after it; ℰ⁽⁶⁾: eq. (8), label `08`; H′_A, H_B, H_C, H_D: eq. (11), label `11`, and the three after it; E_R1, E_R2: the unnumbered equations after those; E_sec for 2³S₁: the unnumbered equation before Table II; Table II (label `TBL2`) |
| PPY17 | 1704.06902v4 (`helsum.tex`) | 0c74dd2f…4ee3800a | H⁽⁵⁾ and ln k₀ again (lines 279 to 297); same as P06 |
| K19 | 1905.08248v2 (`Bethe_log.tex`) | dd178915…72fdb6fb | Table 1 (line 265): ln k₀(2³S) = 4.364 036 820 476(1) |
| PYP21 | 2103.01037v2 (`hea7lamb_v2.tex`) | baae273a…ca81488d | Table 6 caption (lines 864 to 865): R∞c = 3.289 841 960 250 8(64) × 10¹⁵ Hz, 1/α = 137.035 999 206(11), used for MHz |

The formulas are code in `w2_formulas.py` (SymPy). For a triplet state ⟨δ³(r₁₂)⟩ = 0, so with D = ⟨δ³(r₁) + δ³(r₂)⟩ = Q₁/(2π):

- ℰ⁽⁵⁾ = (4Z/3)(19/30 + ln α⁻² − ln k₀) D − (7/6π)⟨1/r₁₂³⟩ (the Araki–Sucher counterterm is ∝ δ³(r₁₂) and drops out);
- E_R1 = Z²(427/96 − 2 ln 2) π D; E_R2 = Z(−9ζ(3)/(4π²) − 2179/(648π²) + (3/2) ln 2 − 10/27) π D;
- He⁺(1s): the same with D = Z³/π, no 1/r₁₂ term and ln k₀ = ln k₀(1s, Z = 1) + ln Z²; Dirac energy at α⁶: −Z⁶/16 (series of √(1 − (Zα)²) − 1, in code).
- P06 Table II lists contributions to the *ionization* energy: each entry is helium minus He⁺(1s). Checked on E_R1 and E_R2 below.
- A misprint in P06 eq. (11): the term −(Z/4) r⃗₁/r₁³·∇₁ is printed twice; the second must be electron 2 (as in PYP21 lines 278 to 283, quoted in `helium/checks/h5/second_order.py`).

## 2. The per-term table (what the gate needs) and where each row stands

| Term (2³S, infinite mass) | Published | Ours | Status |
|---|---|---|---|
| E_R1 (α⁶m) | 3.625 397 (P06 Table II) | 3.625 397 494(79 × 10⁻⁹) | **agree** (section 3) |
| E_R2 (α⁶m) | 0.032 331 | 0.032 330 747 5(7) | **agree** |
| ln k₀ | 4.364 036 820 476(1) (K19 Table 1) | not converged (section 5) | open |
| mα⁵ total, (m/M)⁰ (MHz) | 3999.431 (PYP21 Table 6) | needs ln k₀ to 6 × 10⁻⁸ | open; formula check in section 4 |
| E_Q (α⁶m) | 13.052 109 | not started | open (step 3 below) |
| E′_A | −17.189 809(10) | not started | open (step 4) |
| E_B, E_C, E_D | −0.018 722, −0.001 108, −0.003 848 | not started | open (step 5) |
| −E_Dirac(He⁺) | 4 | 4 (exact, `w2_formulas.dirac_1s_coefficient`) | exact |
| mα⁶ total (α⁶m; MHz) | 3.496 351(10); 65.235 | — | open |
| mα⁴, (m/M)⁰ (MHz) | −57 629.312 | not started (it is ⟨H′_A⟩, a by-product of step 4) | open |
| recoil rows (m/M)¹ | −0.800, −0.030 MHz | not started | open (step 6) |

Comparison rule (`compare_w2.py`): U = u(ours) + u(ref); agree if |ours − ref| ≤ U, disagree if > 3U. **Decision recorded here:** where a source prints no uncertainty, u(ref) is half a unit of its last printed digit, the convention of `helium/approaches/A3_hb_analysis_plan.md` section 5. The plan's text says only "the uncertainty their authors state"; this is my reading for values printed without one, for the humans to confirm.

## 3. First-order pieces (run 1)

`first_order.py` → `first_order_23S.json`. Wave functions: the project's 2³S double basis (`helium/wavefunctions/states.py`), Ω = 8 to 14 (N = 235 to 988). Q₁ = ⟨4πδ³(r₁)⟩ is an exact reduction in arb; ⟨1/r₁₂³⟩ is double-precision quadrature (order 14, and 18 at Ω = 14).

| Ω | N | E (hartree) | Q₁ | ⟨1/r₁₂³⟩ |
|---|---|---|---|---|
| 8 | 235 | −2.175 229 378 228 62 | 16.592 074 743 7 | 0.038 861 487 404 5 |
| 10 | 411 | −2.175 229 378 236 74 | 16.592 071 233 5 | 0.038 861 485 651 2 |
| 12 | 658 | −2.175 229 378 236 790 6 | 16.592 071 309 3 | 0.038 861 485 611 0 |
| 14 | 988 | −2.175 229 378 236 791 26 | 16.592 071 315 8 | 0.038 861 485 609 8 |

Values at Ω = 14, u = twice the change from Ω = 12: Q₁ = 16.592 071 316(13 × 10⁻⁹); D = 2.640 710 166 0(21); ⟨1/r₁₂³⟩ = 0.038 861 485 610(2). (H3's stored table goes to Ω = 18 and is consistent: Q₁ = 16.592 071 314 66.)

- ℰ⁽⁵⁾(He) = 73.741 100 799(57 × 10⁻⁹) − 7.041 893 776(5) × ln k₀; ℰ⁽⁵⁾(He⁺) = 71.123 640 738 − 6.790 610 905 × (ln k₀(1s) + ln 4).
- E_R1 = 3.625 397 494(79 × 10⁻⁹), E_R2 = 0.032 330 747 5(7), both helium minus He⁺.
- Comparison (`compare_w2_output.txt`): E_R1 − P06 = +4.9 × 10⁻⁷ against U = 5.8 × 10⁻⁷: agree. E_R2 − P06 = −2.5 × 10⁻⁷ against U = 5.0 × 10⁻⁷: agree. Both round to the printed digits.
- Disclosure: before `first_order_23S.json` was committed (24b35bf), a one-line sanity call of `w2_formulas.py` with H3's stored Q₁ had already printed 3.625 397 49 and 0.032 330 75. The comparison script itself ran after the commit.

## 4. Formula check of the mα⁵ assembly (not the gate comparison)

`assemble_e5.py` → `e5_formula_check_output.txt`: our first-order pieces and our own hydrogen-like ln k₀(1s) (section 5a), but with K19's *published* helium ln k₀ in place of ours. This tests the formula, the pieces and the He⁺ subtraction; it does not test our Bethe logarithm. The numbers are in section 6. dE/d ln k₀ = −18 005 MHz, so matching the printed 3999.431 MHz to its last digit needs our helium ln k₀ to 6 × 10⁻⁸.

## 5. The Bethe logarithm

Method (`bethe_log.py`): H is diagonalized in a finite ³P basis; with w_n = |⟨n|p⃗₁ + p⃗₂|0⟩|² and ω_n = E_n − E₀, ln k₀ = Σ w ω ln(2ω) / Σ w ω (Drake and Goldman, Can. J. Phys. 77, 835 (1999), is the published form of this method). The gradient vector ⟨Φ_g|∇₁ + ∇₂|Ψ⟩ is exact (rational Hylleraas integrals; kernel derived in SymPy: the r₁₂ derivative cancels). The spectrum is flint's approximate QR at 320 to 768 bits; two sum rules computed by linear solves check every decomposition (Σw and Σwω, agreement 10⁻⁵⁰ or better).

**5a. Hydrogen (`hydrogen_bethe.py`, `ladder_study.py`, `hydrogen_1s.py`).** One electron, p-wave basis r^(1+a) e^(−αr) with α on a geometric ladder.
- The error falls like 1/α_top (the largest exponent). Ratio 2, five powers per rung, 34 rungs (α_top = 4 × 10⁹): ln k₀(1s) − literature = −4.0 × 10⁻⁹, sum rule good to 8 × 10⁻¹¹.
- **Too few powers per rung make long ladders unstable.** With four powers the same ladder gives +3.0 × 10⁻⁶ and gets worse with length (30 rungs: +3 × 10⁻⁸; 38: +5 × 10⁻⁵; 42: +7 × 10⁻⁴). Doubling the arithmetic precision changes nothing, so it is the basis: the top rungs carry spurious weight, the sum rule D comes out too large, and ln k₀ is too large by about (δD/D) × ln ω_top. **D against its exact value is the diagnostic.**
- Our own ln k₀(1s) for the He⁺ subtraction: section 6.

**5b. Two electrons without repulsion (`run_bethe_log.py --case test`, `bethe_test_case.json`).** Z = 2, the 1s2s ³S product is exact in the basis, and ln k₀ must equal (8 b_1s + b_2s)/9 + ln 4 = 4.351 271 954 4 (cross terms vanish by parity and orthogonality). Result with 30 rungs: 4.351 272 038, off by +8.4 × 10⁻⁸, the size of the ladder's truncation error; ⟨P²⟩ = 5 to 10⁻¹⁷ and D = 36 to 3 × 10⁻⁹. This tests the two-electron gradient vector, the antisymmetrization and the normalization.

**5c. Helium 2³S: not converged.** Runs of `run_bethe_log.py --case helium` (table in section 6). What they show:
1. The ladder sectors need full Hylleraas sets (a + b + c ≤ Ω_sec with Ω_sec ≥ 3), because the second electron's function next to the excited one is not a single orbital. With one or two functions per rung, D is 1 to 3% too large and ln k₀ is 4.45 to 5.0.
2. With Ω_sec = 3 the value sits where the ladder's truncation puts it (4.357 with α_top = 2048), but it still moves by 2 × 10⁻³ when the low-energy part of the basis grows (Ω_bulk 4 → 5), and with ratio 3 and 10 rungs D is 1.2 × 10⁻⁴ too large and ln k₀ = 4.3658, the instability of 5a.
3. So no helium value is claimed. The known value 4.364 04 is bracketed by runs that err in understood directions; that is not a result.

## 6. Numbers of run 1 for sections 4 and 5

**Our hydrogen-like ln k₀(1s)** (`hydrogen_1s.json`; ladder 2^j/2, five powers): 30 rungs 2.984 128 504 3, 32 rungs 2.984 128 541 7, 34 rungs 2.984 128 551 7. Value 2.984 128 551 7 with u = 2.0 × 10⁻⁸ (twice the last change). It lies 4.0 × 10⁻⁹ below the literature value 2.984 128 555 765 (Drake and Swainson, Phys. Rev. A 41, 1243 (1990)), which is not used.

**Formula check of mα⁵** (`e5_formula_check_output.txt`): with K19's ln k₀ = 4.364 036 820 476(1) for helium, ℰ⁽⁵⁾(He) − ℰ⁽⁵⁾(He⁺) = 1.564 217 829 α⁵m (u 2.2 × 10⁻⁷) = **3999.431 39 MHz** (u 5.5 × 10⁻⁴ MHz, mostly from our ln k₀(1s)). PYP21 Table 6 prints 3999.431. Again: this is not the gate comparison, because the helium ln k₀ in it is the published one.

**Ladder study in hydrogen** (`ladder_study_output.txt`; α_top about 10⁹ in every row): ratio 2 with 4, 5, 6, 7 powers per rung: ln k₀ error +3.0 × 10⁻⁶, −4.0 × 10⁻⁹, −3.1 × 10⁻⁹, −2.7 × 10⁻⁹. Ratio 3: +5.8 (four powers, useless), +1.5 × 10⁻⁴ (five), +4.9 × 10⁻⁵ (six), −9.6 × 10⁻⁹ (seven). Ratio 4: +40, +12, +1.1, +6.5 × 10⁻³ (unstable up to seven powers). So ratio 2 needs five or more powers per rung and ratio 3 needs seven; the helium runs below had four (Ω_sec = 3), which explains their overshoot.

**Helium convergence data** (`bethe_helium_runs.json`; S state at Ω_S; 320-bit arithmetic; each row is reproduced by the command stored with it). Exact sum rule: D = Z·Q₁ = 33.184 143. Published ln k₀ = 4.364 037.

| ratio | rungs | Ω_sec | Ω_bulk | Ω_S | N_P | ln k₀ | D | what it shows |
|---|---|---|---|---|---|---|---|---|
| 4 | 6 | 1 | 4 | 6 | 118 | 4.467 58 | 33.466 | rungs too poor: D 0.8% high |
| 4 | 6 | 2 | 4 | 6 | 190 | 4.452 59 | 33.497 | same |
| 4 | 6 | 3 | 4 | 6 | 310 | 4.357 25 | 33.174 0 | full sets per rung: D within 3 × 10⁻⁴; the value is low by the ladder's truncation (α_top = 2048) |
| 4 | 6 | 3 | 5 | 6 | 352 | 4.355 37 | 33.168 0 | larger bulk moves it by −1.9 × 10⁻³ |
| 4 | 6 | 4 | 4 | 6 | 490 | 4.355 80 | 33.167 2 | larger rungs move it by −1.4 × 10⁻³ |
| 3 | 10 | 3 | 4 | 8 | 470 | 4.365 80 | 33.188 18 | longer ladder; D 1.2 × 10⁻⁴ high, so ln k₀ is too high (5a) |
| 3 | 12 | 3 | 4 | 8 | 550 | 4.374 74 | 33.202 60 | D 5.6 × 10⁻⁴ high: the instability of 5a (ratio 3 with four powers) |

First design (commit 24b35bf; ratio 2, 20 rungs, a ≤ 2, b ≤ 1, c ≤ 1; N_P = 420): ln k₀ = 4.996, D = 34.110 (2.8% high).

Run times on the Actions machine (4 cores, several jobs at once): 107 s at N_P = 310, 319 s at 470, 481 s at 550, almost all in the eigen-decomposition.

**Faster solver** (`lanczos.py`, added at the end of run 1; `--solver lanczos` in `run_bethe_log.py`, `solver="lanczos"` in `hydrogen_bethe.py`). P2, D and N are moments of one spectral measure, so the eigen-decomposition is not needed. A Lanczos recurrence in the S inner product, started at S⁻¹b and fully re-orthogonalized, reduces the problem to a tridiagonal matrix T. Then Σ w ω ln ω = ∫₀^∞ [D/(1 + k) − P2 + k J(k)] dk, where J(k) = Σ w/(ω + k) is a continued fraction of T's entries; the trapezoid rule in ln k converges geometrically. It needs every ω_n > 0: true for helium 2³S and hydrogen 1s; not for the two-electron test case or hydrogen 2s, where one ω is zero, so those stay with the eigen-decomposition. Checks against the eigen-decomposition: hydrogen 1s with 170 functions at 768 bits, the same ln k₀ to 4 × 10⁻⁶⁹ (2.9 s against 36 s; `lanczos_check.py` → `lanczos_check_output.txt`); the helium rows with N_P = 118 and 470, the same 20 digits (at 470 the spectrum step takes 29 s against about 290 s). Checks built in: the traces of S⁻¹K and of its square against T (10⁻⁷⁵ or better in these runs), and the trapezoid sum at two steps (5 × 10⁻³², set by where the sum is cut). One longer ladder was run with it (`lanczos_runs` in `bethe_helium_runs.json`): ratio 2, 20 rungs (α_top = 10⁶), Ω_sec = 3, Ω_bulk = 4, Ω_S = 8, N_P = 870: ln k₀ = 4.374 156, D = 33.198 588 (4.4 × 10⁻⁴ above Z·Q₁, relative) at 320 bits, and the same 20 digits at 512 bits (so the arithmetic is not the cause). The spectrum step took 246 s. D is too high, so ln k₀ is too high by about (δD/D) × ln ω_top: the symptom of 5a. In hydrogen this ladder (ratio 2, four powers, 20 rungs) is still stable, so helium's rungs need more than hydrogen's; a likely reason, not yet tested, is that a set with a + b + c ≤ 3 has four powers of r₁ only where b = c = 0. This is convergence data, not a result. The ladder test below followed this up.

**Ladder test with the new solver** (run after the first wrap-up commit; ratio 2, Ω_bulk = 4, Ω_S = 8, 320 bits; rows in `lanczos_runs` of `bethe_helium_runs.json`). The criterion is D against Z·Q₁ = 33.184 142 6. Convergence data, not a result.

| rungs | α_top | Ω_sec | N_P | ln k₀ | D | D/(Z·Q₁) − 1 |
|---|---|---|---|---|---|---|
| 12 | 4096 | 3 | 550 | 4.360 294 | 33.177 241 | −2.1 × 10⁻⁴ |
| 16 | 65536 | 3 | 710 | 4.364 701 | 33.185 446 | +3.9 × 10⁻⁵ |
| 20 | 1048576 | 3 | 870 | 4.374 156 | 33.198 588 | +4.4 × 10⁻⁴ |
| 12 | 4096 | 4 | 910 | 4.360 755 | 33.178 184 | −1.8 × 10⁻⁴ |
| 16 | 65536 | 4 | 1190 | 4.363 796 | 33.183 825 | −9.6 × 10⁻⁶ |

What the rows show: (i) at 12 rungs D is low by 2 × 10⁻⁴, the size of plain truncation (hydrogen's stable ladders give 1 − D/D_exact = 0.326/α_top at 12, 16 and 20 rungs for Z = 1; a one-off call of `hydrogen_bethe.hydrogen_bethe` with five powers and the Lanczos solver, output not committed). (ii) With Ω_sec = 3, D crosses above the exact value near 16 rungs and is 4.4 × 10⁻⁴ high at 20: the overshoot grows with the ladder's length as in hydrogen with too few powers, but starts at half the length. (iii) With Ω_sec = 4 at 16 rungs D is back below the exact value, at the size of truncation: bigger sets per rung remove the overshoot. So the sets must grow with the ladder's length, and D must be checked at every length. (iv) At a fixed 12-rung ladder, Ω_sec 3 → 4 moves ln k₀ by +4.6 × 10⁻⁴: the sets are not converged either. The stable rows approach from below as the ladder grows, as hydrogen does (error ∝ 1/α_top); an extrapolation in the ladder's length is an option for the production run, to be validated on hydrogen first. None is made here. Costs (several jobs at once): spectrum step 70 s at N_P = 550, 119 s at 710, 210 s at 910, 413 s at 1190; exact matrices 50, 84, 124, 200 s.

## 7. Plan for the next runs (in this order)

1. **Bethe logarithm, production.** (a) Solver: done at the end of run 1 (`lanczos.py`, section 6); run with `--solver lanczos`. Measured cost of the spectrum step at 320 bits: 29 s at N_P = 470 and 246 s at 870 (with three jobs running at once), so about 21 min at 1500 if it grows as N³; 3000 would not fit without a faster recurrence (one re-orthogonalization pass, lower precision) or the Spark. The exact matrices take 23 s at 470 and 87 s at 870 (N²). The target basis has N of 1500 to 3000. Keep any single computation under 30 minutes; if the full basis cannot meet that, write the `needs-spark` task. (b) Basis: ratio 2 with at least five powers of r₁ per rung (a ≤ 4), or ratio 3 with seven; Ω_sec ≥ 3 for the spectator (the extra r₁ powers can be added with b = c = 0 to keep the rungs small), ladder from ≤ Z/2 to α_top ≥ 10⁹, Ω_bulk ≥ 6, S state at Ω ≥ 12. (c) Diagnostics on every run: D against Z·Q₁ = 33.184 142 6 (must agree to better than the target accuracy), ⟨P²⟩ against 2⟨T⟩·2 + 2⟨p⃗₁·p⃗₂⟩, the two sum-rule checks, and the same ladder run on hydrogen-like Z = 2. (d) Convergence table in rungs, Ω_sec, Ω_bulk, Ω_S; u from it. Target u(ln k₀) ≤ 5 × 10⁻⁸ (0.001 MHz). (e) Only then run `assemble_e5.py` and `compare_w2.py` for the ln k₀ and mα⁵ rows: write `bethe_log_23S.json` with keys `values.lnk0`, `u.lnk0`, commit it, then compare.
2. **Alternative if 1 stalls:** Schwartz's integral over the photon energy k with the response computed by linear solves in a k-dependent basis, and the known large-k expansion for the tail.
3. **E_Q.** P06 eq. (8) with σ⃗₁·σ⃗₂ = 1 and δ³(r₁₂) terms dropped is a linear combination of Q₁, Q₃, Q₄, Q₆T, Q₇ to Q₉, Q₁₁ to Q₃₀ (PYP21 Table 4 numbering), plus −ℰ³/2 and the terms with ℰ and ℰ⁽⁴⁾. Encode the coefficients in `w2_formulas.py` from the equation (SymPy, with the (1 ↔ 2) terms written out), evaluate with the operator code of `helium/checks/h5/table4_ops.py` and `helium/wavefunctions/quadrature.py`, with convergence in Ω.
4. **E′_A = ⟨H′_A (ℰ − H)⁻¹′ H′_A⟩** with H′_A of P06 eq. (11) (PYP21's H_R): `helium/checks/h5/second_order.py` already builds b_n = ⟨Φ_n|H_R ψ⟩ and solves for the perturbed function; E′_A is cᵀb/s. Its ⟨H_R⟩ is ℰ⁽⁴⁾, the mα⁴ row. Expect slow convergence (the perturbed function has logarithmic behaviour at the nucleus); add sectors with large exponents and watch the convergence table. Reference precision is 10⁻⁵.
5. **E_B, E_C, E_D:** second order with ³Pᵉ, ¹Pᵉ and ³Dᵉ intermediate states (P06 equation before Table II: weights 2/3, 1/3, 1/3). New angular bases are needed: (r⃗₁ × r⃗₂) φ and the traceless tensors of r⃗₁, r⃗₂; matrix elements by the same SymPy route as `pstate.py`. Sizes are 10⁻² to 10⁻³, so modest relative accuracy suffices.
6. **Recoil rows** as the reference includes them (PPY17 eqs. for δ_M H⁽⁵⁾; PYP16 for α⁶m²/M), after the infinite-mass rows.
7. Then the totals, the full comparison table, the claims, and the journal statement for the humans. The blind checker task R3c is already in TASKS.md.

## 8. Run 2 (2026-12-15): E_Q, the mα⁴ row, and a first helium Bethe logarithm with a tail correction

Preregistered work; all numbers are **estimates**. Every number of ours in this section was committed and pushed before `compare_w2.py` was run on it (order in 8f). The per-term table of section 2 is replaced by the one in 8d.

### 8a. E_Q, the first-order mα⁶ operators

- **Formula.** `w2_formulas.eq_first_order` is P06 eq. (8) (label `08`, `h6hel.tex` lines 148 to 198) as a linear combination of the 30 operators of P06 Table I: one line of code per term of the equation, with the (1 ↔ 2) partners written out as factors of 2. For a triplet σ⃗₁·σ⃗₂ = 1 and Q₂ = Q₅ = Q₆ = 0.
- **Check of the transcription with published numbers only** (`check_eq_formula.py` → `check_eq_formula_output.txt`). The published Table I values of the 2³P centroid (S3b's transcription) and of 2¹P₁ (read from the LaTeX by a script in this run; a single reading) go into the formula, with ℰ and ℰ⁽⁴⁾ of each state from P06 Table III. It gives 11.963 307 against the printed E_Q = 11.963 305, and 12.236 968 against 12.236 966. The differences (+1.8 × 10⁻⁶ and +2.0 × 10⁻⁶) are inside the rounding of the six-decimal inputs (bounds 2.5 × 10⁻⁵ and 2.2 × 10⁻⁵). The singlet state also tests the δ³(r) terms and the spin factors, which a triplet does not use. None of our numbers enters this check.
- **Our value** (`eq_23S.py` → `eq_23S.json`). Operator values from our own wave functions at each Ω: Q₁, Q₃, Q₆T, Q₇ (exact reductions) and Q₉, Q₁₈, Q₂₅ from H3's stored results, the other twenty from H5's; ℰ⁽⁴⁾ from 8b. Table in 8b.

### 8b. ℰ⁽⁴⁾ = ⟨H⁽⁴⁾⟩, the mα⁴ row

- **Formula** (`w2_formulas.e4_triplet_s`). For a triplet S state the δ³(r₁₂) and spin-dependent terms of the Breit–Pauli Hamiltonian (P06 eq. (3)) vanish: ℰ⁽⁴⁾ = ⟨−(p₁⁴ + p₂⁴)/8 + (Zπ/2)(δ³(r₁) + δ³(r₂)) − ½ p₁ⁱ(δⁱʲ/r + rⁱrʲ/r³)p₂ʲ⟩. On an eigenfunction ⟨p₁⁴ + p₂⁴⟩ = 4⟨(ℰ − V)²⟩ − 2Q₂₇, and with the virial theorem ⟨(ℰ − V)²⟩ = ⟨V²⟩ − 3ℰ², ⟨V²⟩ = 2Z²(Q₁₁ + Q₁₂) − 4ZQ₁₃ + Q₈. A test checks that the one-electron version gives the Dirac term −Z⁴/8.
- **New operator.** The orbit–orbit value O = ⟨p₁ⁱ(δⁱʲ/r + rⁱrʲ/r³)p₂ʲ⟩ is not among H3's and H5's operators. `orbit_orbit.py` computes it with H5's quadrature rule (`orbit_orbit_23S.json`). Check of the new code with our own numbers: the same kernel times 1/r₁ is Q₂₄, and it equals H5's stored Q₂₄ to 8 × 10⁻¹³ or better for Ω ≤ 16 and to 1.3 × 10⁻¹¹ at Ω = 18 (see the note on rounding below the table). Raising the quadrature order from 10 to 12 changes O by 5 × 10⁻¹² (Ω = 10).

| Ω | N | O (orbit–orbit) | ℰ⁽⁴⁾ | E_Q |
|---|---|---|---|---|
| 10 | 411 | 0.003 256 860 128 441 | −2.164 478 006 565 | 13.052 108 913 652 |
| 12 | 658 | 0.003 256 860 118 494 | −2.164 477 974 597 | 13.052 109 045 554 |
| 14 | 988 | 0.003 256 860 118 380 | −2.164 477 971 628 | 13.052 109 064 052 |
| 16 | 1413 | 0.003 256 860 120 330 | −2.164 477 972 471 | 13.052 109 060 294 |
| 18 | 1945 | 0.003 256 860 222 783 | −2.164 478 003 496 | 13.052 109 146 917 |

By the rule in `eq_23S.py`, pushed (e94659c, 20:45 UTC) before the orbit–orbit quadratures at Ω = 16 and 18 had finished (20:58 and 21:17 UTC) (value: the largest basis; u: twice the last change, plus the change with the quadrature order):

- **ℰ⁽⁴⁾ = −2.164 478 00 (u 6.2 × 10⁻⁸)**, that is **mα⁴ = −57 629.323 MHz (u 0.022 MHz)** for the ionization energy at infinite mass (helium minus He⁺(1s), key `E4_ion_MHz`);
- **E_Q = 13.052 109 15 (u 1.7 × 10⁻⁷)**.

**The Ω = 18 row is limited by rounding, not by the basis.** From Ω = 16 to 18, ℰ⁽⁴⁾ moves by −3.1 × 10⁻⁸ and E_Q by +8.7 × 10⁻⁸, about forty and twenty times the step before. H3's and H5's stored checks show the reason without any published number. The double-precision quadrature of ⟨1/r₁₂⟩ (Q₇, which H3 also has exactly) is off by 6 × 10⁻¹⁴, 1.2 × 10⁻¹² and 4.9 × 10⁻¹⁰ at Ω = 14, 16 and 18; the kinetic energy by quadrature by 7 × 10⁻¹³, 4 × 10⁻¹¹ and 1.0 × 10⁻⁹; H5's Q₁ from its contact evaluation by 5 × 10⁻¹², 1.8 × 10⁻⁹ and 1.7 × 10⁻⁸. So the floating-point evaluation of the wave function loses about two digits per step of Ω, and at Ω = 18 the stored quadrature values (H3's, H5's and the new O) carry errors of 10⁻¹⁰ to 10⁻⁷. The rule takes the largest basis, so the value is the Ω = 18 row, and its u covers the jump. The Ω = 16 row is probably the better number (its steps from Ω = 14 are −8 × 10⁻¹⁰ and −4 × 10⁻⁹). It was not chosen: the agent had already seen that it is the row closer to the printed values, and changing the rule at that point would be choosing a row by its agreement. **For the owner:** decide whether a later run may (a) recompute the Ω = 18 quadratures in higher precision, or (b) fix in advance a rule that drops a row whose own check (quadrature of Q₇ against its exact value) is worse than a stated bound.

### 8c. The helium Bethe logarithm: product rungs and a tail correction

Run 1 ended with an overshoot that grew with the ladder. Run 2 found the cause and a way around the long ladder, and then a new limit, the low-energy part of the basis.

1. **Product rungs** (`run_bethe_log.py --product-from 0 --amax 4 --bmax B --cmax C`). A rung of run 1 was a full set a + b + c ≤ Ω_sec, so a high power of the spectator's r₂ came with few powers of the excited electron's r₁. Rungs built as products, r₁^a (a ≤ 4: the five powers hydrogen needs) times r₂^b (b ≤ B) times r₁₂^c (c ≤ C), do not overshoot: at 16 rungs and the same size (N_P = 710), D/(Z·Q₁) − 1 is −1.3 × 10⁻⁵, the size of plain truncation, where the full sets gave +3.9 × 10⁻⁵. Mixing the two kinds (full sets on the six lowest rungs) is worse than either: +2.7 × 10⁻⁴.
2. **Common ladder** (`--common-ladder 1/2`). Both spectator exponents (4/5 and 2) use the same exponents α_j = 2^j/2 for the excited electron. The one-electron part of every rung is then exactly the basis of `hydrogen_bethe.py` with five powers.
3. **Tail correction** (`ladder_reference.py` → `ladder_reference.json`). Far above the binding energies only one electron close to the nucleus responds, and the leading high-energy terms of the response are those of a hydrogen-like ion of the same nuclear charge, scaled by D (the idea of Schwartz's asymptotic expansion, Phys. Rev. 123, 1700 (1961), cited from memory and not read in this run; the electron–electron cusp does not contribute, because p⃗₁ + p⃗₂ commutes with 1/r₁₂). So a product-rung basis should cut the helium sums off as the same ladder cuts off the sums of the hydrogen-like 1s state with Z = 2, and that error is known, because the hydrogen-like answer is known. With ℓ_b = N_b/D_b and η = 1 − D_b/D of the hydrogen-like state in the ladder, and ℓ_∞ its converged value:

   ln k₀(He) = ℓ_∞ + (1 − η) [ℓ_b(He) − ℓ_b].

   For the hydrogen-like state itself this is an identity (tested). For helium it **assumes** that the ladder leaves the same relative deficits in D and in N as for the hydrogen-like state. The test is the ladder's length: the corrected value must not depend on it.
4. **Our own hydrogen value, tightened** (`hydrogen_1s_long.py` → `hydrogen_1s_long.json`): six powers per rung, 34, 38 and 42 rungs, Lanczos solver at 768 bits: 2.984 128 552 68, 2.984 128 555 55, 2.984 128 555 748 3. Value 2.984 128 555 748 with u = 4.0 × 10⁻¹⁰ (twice the last change). It lies 1.7 × 10⁻¹¹ below the literature value, which is not used.
5. **Runs** (`bethe_helium_runs.json`, key `product_runs`; table by `tail_corrected.py` → `tail_corrected_output.txt`). Ratio 2, a ≤ 4, 320 bits, Lanczos solver. η of the reference ladder is 159.0, 9.94 and 0.62 × 10⁻⁶ at 14, 18 and 22 rungs. The column "+ η" is the part of helium's sum-rule deficit that the ladder does not explain.

| ladder from | rungs | b ≤ | c ≤ | Ω_bulk | Ω_S | N_P | ln k₀ (basis) | D/(Z·Q₁) − 1 (10⁻⁶) | the same + η (10⁻⁶) | ln k₀ (corrected) |
|---|---|---|---|---|---|---|---|---|---|---|
| 1/2 | 14 | 3 | 0 | 4 | 8 | 630 | 4.361 093 106 | −161.66 | −2.69 | 4.364 034 532 188 |
| 1/2 | 18 | 3 | 0 | 4 | 8 | 790 | 4.363 795 583 | −12.62 | −2.69 | 4.364 034 496 496 |
| 1/32 | 18 | 3 | 0 | 4 | 8 | 790 | 4.361 093 176 | −161.65 | −2.69 | 4.364 034 533 746 |
| 1/2 | 22 | 3 | 0 | 4 | 8 | 950 | 4.364 016 121 | −3.31 | −2.69 | 4.364 034 496 703 |
| 1/2 | 14 | 3 | 1 | 4 | 8 | 1190 | 4.361 097 269 | −158.77 | +0.20 | 4.364 038 694 003 |
| 1/2 | 18 | 4 | 0 | 4 | 8 | 970 | 4.363 798 990 | −11.20 | −1.26 | 4.364 037 903 473 |
| 1/2 | 18 | 5 | 0 | 4 | 8 | 1150 | 4.363 799 040 | −11.18 | −1.25 | 4.364 037 952 995 |
| 1/2 | 14 | 3 | 0 | 6 | 8 | 728 | 4.361 096 698 | −160.37 | −1.40 | 4.364 038 123 736 |
| 1/2 | 14 | 3 | 0 | 8 | 8 | 890 | 4.361 083 075 | −160.75 | −1.78 | 4.364 024 502 297 |
| 1/2 | 14 | 3 | 0 | 4 | 12 | 630 | 4.361 091 219 | −161.85 | −2.88 | 4.364 032 645 284 |
| 1/2 | 14 | 4 | 0 | 6 | 12 | 868 | 4.361 097 351 | −159.48 | −0.51 | 4.364 038 776 691 |
| 1/2 | 14 | 3 | 0 | 4 | 14 | 630 | 4.361 091 224 | −161.85 | −2.88 | 4.364 032 649 847 |

   What the rows show:
   - **The correction works.** With b ≤ 3 the uncorrected values at 14, 18 and 22 rungs differ by 2.9 × 10⁻³; the corrected ones are 4.364 034 532, 4.364 034 496 5 and 4.364 034 496 7: the step 14 → 18 is −3.6 × 10⁻⁸ and 18 → 22 is +2 × 10⁻¹⁰. The deficit not explained by the ladder is the same −2.69 × 10⁻⁶ at all three lengths. So 14 rungs (α_top = 4096) are enough to study everything else, and 18 remove the ladder from the error budget.
   - **Spectator powers converge fast:** b ≤ 3 → 4 → 5 gives +3.41 × 10⁻⁶, then +5 × 10⁻⁸.
   - **The S state needs Ω_S ≥ 12:** 8 → 12 → 14 gives −1.89 × 10⁻⁶, then +5 × 10⁻⁹.
   - **One power of r₁₂ on the rungs closes the sum rule:** c ≤ 1 moves the value by +4.16 × 10⁻⁶ and the unexplained deficit from −2.69 to +0.20 × 10⁻⁶.
   - **The correlated low-energy part is not converged.** Ω_bulk 4 → 6 → 8 gives +3.59 × 10⁻⁶, then −1.36 × 10⁻⁵, with the unexplained deficit going from −2.69 to −1.40 and back to −1.78 × 10⁻⁶. The solver checks of that run are clean (traces to 10⁻⁶⁶). The cause is not identified. One explanation was tested and ruled out: that the basis lacks diffuse exponents for the transitions to 3³P, 4³P, … and the low continuum. A ladder that starts at 1/32 instead of 1/2 (four more diffuse rungs, the same top exponent 4096, its own reference row) moves the corrected value by +1.6 × 10⁻⁹ only. What is left is the part of the basis that carries powers of r₁₂: the bulk set, and c on the rungs. The sum rule D does not diagnose it: the deficit does not follow the value.
   - **The changes are not additive.** A combined run (14 rungs, b ≤ 4, Ω_bulk = 6, Ω_S = 12) gives 4.364 038 777. Adding the three single changes to the first row predicts 4.364 039 644. The difference is −8.7 × 10⁻⁷.
6. **Value and uncertainty** (`bethe_log_23S.py` → `bethe_log_23S.json`). The rule was committed (7a67ca7) when only the first two rows of the table existed: the value is the corrected ln k₀ of the main line's largest basis (18 rungs, b ≤ 5, c = 0, Ω_bulk = 4, Ω_S = 8), and u is twice the change in every varied direction, added linearly, plus u of the hydrogen value. **Amended once, before any comparison** (ff681ca): after the Ω_bulk = 8 run, the Ω_bulk and Ω_S directions count with twice their largest measured step instead of their first one. This only enlarged u, from 1.94 to 3.94 × 10⁻⁵. Result:

   **ln k₀(2³S) = 4.364 038 (u 3.9 × 10⁻⁵)**; budget: Ω_bulk 2 × 1.36 × 10⁻⁵, c 2 × 4.2 × 10⁻⁶, Ω_S 2 × 1.9 × 10⁻⁶, b 2 × 5 × 10⁻⁸, rungs 2 × 2 × 10⁻¹⁰, hydrogen 4 × 10⁻¹⁰.

   With it, `assemble_e5.py` gives **mα⁵ = 3999.41 MHz (u 0.71 MHz)** for the ionization energy at infinite mass (`e5_23S.json`).
7. **Limits.** (i) The value sits at the smallest Ω_bulk and Ω_S; the measured steps say where it will move, and u covers them, but the low-energy direction shows no convergence yet, so u rests on one non-monotonic sequence. (ii) The one-at-a-time changes are not additive (−8.7 × 10⁻⁷ in the one combined run). u adds them linearly, which is the cautious choice, but a result needs one consistent largest basis. (iii) The tail correction's assumption is tested only by the ladder's length and by the hydrogen identity; the six-power ladder and the two-electron test without repulsion have not been run with it. (iv) Our u is about 700 times the 6 × 10⁻⁸ that the reference's last digit needs.

### 8d. The per-term table after run 2 (`compare_w2_output.txt`)

| term | ours | u(ours) | reference | u(ref) | ours − ref | U | verdict by the rule |
|---|---|---|---|---|---|---|---|
| ln k₀ | 4.364 037 953 | 3.9 × 10⁻⁵ | 4.364 036 820 476(1), K19 Table 1 | 1 × 10⁻¹² | +1.13 × 10⁻⁶ | 3.9 × 10⁻⁵ | agree |
| mα⁵, (m/M)⁰ (MHz) | 3999.411 | 0.71 | 3999.431, PYP21 Table 6 | 0.0005 | −0.020 | 0.71 | agree |
| mα⁴, (m/M)⁰ (MHz) | −57 629.323 | 0.022 | −57 629.312, PYP21 Table 6 | 0.0005 | −0.011 | 0.022 | agree |
| E_Q (α⁶m) | 13.052 109 15 | 1.7 × 10⁻⁷ | 13.052 109, P06 Table II | 5 × 10⁻⁷ | +1.5 × 10⁻⁷ | 6.7 × 10⁻⁷ | agree |
| E_R1 (α⁶m; run 1) | 3.625 397 49 | 7.9 × 10⁻⁸ | 3.625 397, P06 Table II | 5 × 10⁻⁷ | +4.9 × 10⁻⁷ | 5.8 × 10⁻⁷ | agree |
| E_R2 (α⁶m; run 1) | 0.032 330 747 | 7 × 10⁻¹⁰ | 0.032 331, P06 Table II | 5 × 10⁻⁷ | −2.5 × 10⁻⁷ | 5.0 × 10⁻⁷ | agree |
| E′_A, E_B, E_C, E_D, recoil rows, mα⁶ total | not computed | | | | | | open |

u(ref) is the printed uncertainty, or half a unit of the last printed digit where none is printed (the run-1 decision, still to be confirmed by the owner). "Agree" is the outcome of the preregistered rule for a row. It is not a gate decision: the gate belongs to the humans, and it cannot be judged before the second-order terms exist. For ln k₀ and mα⁵ the agreement is weak evidence, because U is wide: our u is about 700 times one unit of the last printed digit of the mα⁵ reference (0.001 MHz, or 5.6 × 10⁻⁸ in ln k₀).

### 8e. Plan for the next runs (replaces section 7, steps 1 to 3)

1. **Helium ln k₀ to the gate's precision.** The ladder is no longer the problem. In this order:
   (a) the correlated low-energy part: Ω_bulk = 10 and 12 at 14 rungs (N_P = 1132 and 1470), the same with c ≤ 1 on the rungs, and a second choice of the bulk exponents, until two consecutive steps agree to 10⁻⁸; diffuse rungs are not needed (8c.5);
   (b) one consistent largest basis, for example 16 rungs, b ≤ 5, c ≤ 1 (c ≤ 2 on the low rungs), Ω_S = 14, with the low-energy part of (a), and one step back in every direction: the value is the largest basis, u twice the last changes;
   (c) checks of the tail correction: six powers per rung with its own reference row; the two-electron test without repulsion (eigen-decomposition, because one ω is zero);
   (d) cost: N_P of 1500 to 2500. Measured in this run with 5 to 7 jobs on 4 cores: matrices, gradient vector, spectrum = 115, 20, 188 s at N_P = 630; 171, 33, 307 s at 790; 292, 43, 619 s at 950; 558, 55, 829 s at 1150; 606, 32, 852 s at 1190. If N_P ≥ 2000 is needed, write the `needs-spark` task or test a lower precision against 320 bits.
2. **E′_A** (section 7, step 4), then E_B, E_C, E_D (step 5), the recoil rows (step 6) and the totals (step 7). ℰ⁽⁴⁾ of 8b is the ⟨H′_A⟩ that step 4 needs.
3. For R3c: the blind rule in TASKS.md should also name the new files of this run (everything in `helium/w2/` is covered by it already).

### 8f. Order of commits and comparisons in run 2

1. `e94659c`: the E_Q formula and its check on published tables; `eq_23S.py` with its rule; product rungs; first runs; tests.
2. `7a67ca7`: the tail correction and the rule for the value and u of ln k₀ (`bethe_log_23S.py`), committed when the 14- and 18-rung rows with b ≤ 3 existed and the other runs were still running.
3. `3cdf12b`: our ln k₀ and mα⁵ (u 1.94 × 10⁻⁵ and 0.35 MHz).
4. `ff681ca`: u enlarged to 3.94 × 10⁻⁵ (0.71 MHz) after the Ω_bulk = 8 run; value unchanged.
5. `bee750e`: our ℰ⁽⁴⁾ and E_Q rows, Ω = 10 to 18.
6. `f354fab`: the first run of `compare_w2.py` on any of these numbers; two more convergence runs, which change neither value nor u.

This order makes the script's verdicts honest, but the run was **not blind**. The published values are in the repository (`reference_values.yaml`) and in the papers the agent read: K19's ln k₀, PYP21's Table 6, P06's Table II. The agent also saw the Ω ≤ 16 rows of ℰ⁽⁴⁾ and E_Q before the final file was committed. A blind recomputation is R3c's job.

## 9. Run 3 (2026-12-15): why the low-energy direction did not converge, and a way around it

Preregistered work; all numbers are **estimates**. **No new helium value is claimed in this run.** Run 2's ln k₀ stays; its u grew by run 2's own rule (9g). Everything else here is convergence data and method. Code: `response.py` (new), two new options of `run_bethe_log.py` (`--extra-sets`, `--spectators`) and `--dump-tridiagonal`.

### 9a. A second exact sum rule: ⟨P²⟩ of the S state

- The pseudostate weights obey Σ w = ⟨PΠP⟩ ≤ ⟨P²⟩, with P = p⃗₁ + p⃗₂ and Π the projector on the P basis. Run 1 and run 2 checked only Σ w ω against D = Z·Q₁. The exact ⟨P²⟩ was missing.
- `response.p2_exact` computes ⟨P²⟩ = ∫|(∇₁ + ∇₂)ψ|² with rational Hylleraas integrals. The kernel is derived in SymPy: (∇₁ + ∇₂)φ has no r₁₂ derivative, and the product of two such gradients is d₁d₁′ + d₂d₂′ + cos θ₁₂ (d₁d₂′ + d₂d₁′).
- Test with a known answer: for Z = 2 without repulsion (exact 1s2s product) it returns 5 to 3 × 10⁻²⁵. Its norm matrix equals the solver's.
- Values (`p2_exact_23S.json`): ⟨P²⟩ = 4.365 343 018 145 (Ω_S = 8), 4.365 343 017 885 62 (Ω_S = 12), 4.365 343 017 885 63 (Ω_S = 14).

**What it shows** (`closure_output.txt`: every stored run against the exact ⟨P²⟩ and D of its own S state):

- Run 2's main-line bases (b ≤ 3, c = 0, Ω_bulk = 4) give Σ w = ⟨P²⟩ − 1.377 × 10⁻⁶ at 14, 18 and 22 rungs alike. So the P basis misses a part of P|ψ⟩ that has nothing to do with the ladder's length.
- Larger bulk sets close it slowly: 1.377 × 10⁻⁶, 3.28 × 10⁻⁷, 1.26 × 10⁻⁷, 6.0 × 10⁻⁸ at Ω_bulk = 4, 6, 8, 10. One power of r₁₂ on the rungs brings it to 8.7 × 10⁻⁸; more spectator powers (b ≤ 5) only to 1.13 × 10⁻⁶.
- Reason (analysis of the functions, checked by the runs of 9e): (∇₁ + ∇₂)ψ is a sum of P functions with the S basis's **own** exponent pairs, (5/2, 4/5) and (4, 4), and the same powers of r₁₂ (up to Ω_S). Run 2's P basis has the pairs (3/5, 2), (2, 3/5) in the bulk and spectator exponents 4/5 and 2 on the rungs, with no r₁₂ there. It cannot represent the r₁₂-dependent part.

### 9b. The response J(k) of a basis, and a check that the solver is right

- For k ≥ 0, J_b(k) = Σ w/(ω + k) = bᵀ(K + kS)⁻¹b is the maximum of a quadratic functional over the basis. So a basis that contains another gives a larger J at every k. N_b/D_b has no such property.
- `run_bethe_log.py --dump-tridiagonal` stores the Lanczos matrix of a run (about 100 kB, not committed). `response.py compare` evaluates J_b(k) from it on a grid of k from 10⁻⁶ to 10⁹ and compares nested bases (`response_23S.json`, `response_23S.txt`).
- Result for Ω_bulk = 4 → 6 → 8 → 10 (14 rungs, b ≤ 3): J grows at every grid point in all three steps (smallest relative growth 1.2 × 10⁻⁷, 1.3 × 10⁻⁸, 3.1 × 10⁻⁹). The re-runs reproduce run 2's three rows digit for digit. **So the non-monotonic steps of run 2 are not a solver error.**

### 9c. Where the steps come from: the top of the ladder

`response.py compare` splits each change of ln k₀(basis) = N_b/D_b into the part carried by pseudostates below a photon energy K and the part above (K = 10⁴, 10⁵, 10⁶ give the same split to better than 10⁻⁷; the low-energy changes sit below 10³ and the rest above 10⁷):

| step | change of ln k₀ (basis) | from pseudostates below K = 10⁵ | from those above | change of D above K |
|---|---|---|---|---|
| Ω_bulk 4 → 6 | +3.59 × 10⁻⁶ | +8.3 × 10⁻⁸ | +3.51 × 10⁻⁶ | +7.3 × 10⁻⁶ |
| Ω_bulk 6 → 8 | −1.362 × 10⁻⁵ | +3.5 × 10⁻⁷ | −1.398 × 10⁻⁵ | −2.92 × 10⁻⁵ |
| Ω_bulk 8 → 10 | +2.069 × 10⁻⁵ | +3.4 × 10⁻⁷ | +2.036 × 10⁻⁵ | +4.27 × 10⁻⁵ |

- **The steps that run 2 could not explain are changes of the weight on the highest pseudostates** (energies above 10⁷, the lumped end of the 14-rung ladder). Adding low-energy functions moves that weight by ±1 part in 10⁶ of D. Its energy is so high that the logarithm multiplies the change by about ln(2ω_top) − ln k₀ ≈ 16.
- The low-energy part itself moves by +0.8, +3.5 and +3.4 × 10⁻⁷. Small, but not yet converged either.
- Consequence for run 2's formula. It assumes that helium's basis cuts the high-energy sums exactly as the hydrogen-like ladder does. That holds to about 1% of the cut-off part. At 14 rungs the cut-off part of D is 5.3 × 10⁻³ (D = 33.18), and the changes of D above K in the table are up to 0.8% of that; times 16/D they are the 10⁻⁵ scatter of ln k₀. Run 2's test (14, 18, 22 rungs at fixed other parameters) could not see this, because it never changed the low-energy part.
- Why the top weight reacts to low-energy functions is not derived. A likely reason (not tested): the weight of a top pseudostate is a product of tiny overlaps (its Σ w is about 10⁻¹¹), and small admixtures of low-energy functions change it by percents.

### 9d. An estimate that does not use the top of the ladder (`response.py top`; convergence data)

- Idea. Use the basis only where it is reliable, at photon energies k ≤ K far below the squared top exponent. Above K, take the hydrogen-like ion of the same nuclear charge, scaled by ρ = D/D_H. With "below K" defined by the smooth split of 9c:

  ln k₀(K) = [N_low(K) + ρ (N_H − N_H,low(K))] / [D_low(K) + ρ (D_H − D_H,low(K))] + ln 2.

- The hydrogen-like sums come from our own code (40 rungs, six powers: D good to 2 × 10⁻¹²) and our own ln k₀(1s). The exact D = Z·Q₁ enters only through ρ. What the formula leaves out: the difference between helium and the scaled ion above K, which falls with K.
- Table: `top_replaced_23S.txt` (rows also in `top_replaced_23S.json`). It needs the tridiagonal matrices, so it is a stored output; `tests/test_w2_r3.py` checks the statements below against its rows.

**Dependence on K and on the ladder's length** (base design: b ≤ 3, c = 0, Ω_bulk = 4, Ω_S = 8):

| K | 14 rungs | 18 rungs | 22 rungs |
|---|---|---|---|
| 10⁴ | 4.364 054 275 9 | 4.364 054 278 8 | 4.364 054 278 8 |
| 10⁵ | 4.364 037 367 | 4.364 037 411 1 | 4.364 037 411 1 |
| 10⁶ | 4.364 034 325 | 4.364 034 911 8 | 4.364 034 912 0 |
| 10⁷ | (top reached) | 4.364 034 561 | 4.364 034 562 9 |
| 10⁸ | | 4.364 034 489 | 4.364 034 510 3 |
| 10⁹ | | (top reached) | 4.364 034 500 3 |
| 10¹⁰ | | | 4.364 034 497 2 |

- With 22 rungs the steps per decade of K are −2.5 × 10⁻⁶, −3.5 × 10⁻⁷, −5.3 × 10⁻⁸, −1.0 × 10⁻⁸, −3.1 × 10⁻⁹: the K dependence dies out.
- Its end value, 4.364 034 497 2, equals run 2's tail-corrected value of the same basis (4.364 034 496 7) to 5 × 10⁻¹⁰. Two different treatments of the high-energy part agree where run 2's assumption holds. This is a check of both, not a helium result: the basis is the small base design.
- A ladder spoils the estimate once K comes within a factor of about 100 of its squared top exponent (14 rungs: −4 × 10⁻⁸ at K = 10⁵, −6 × 10⁻⁷ at 10⁶; 18 rungs: −2 × 10⁻⁸ at 10⁸).

**The low-energy direction, 14 rungs, K = 10⁵** (the same K for every row, so differences between rows are meaningful; by the base design, a 14-rung value at K = 10⁵ lies 2.87 × 10⁻⁶ above the 22-rung value at K = 10¹⁰):

| basis (b ≤ 3, c = 0, Ω_S = 8) | N_P | run 2's formula | ln k₀(K = 10⁵) | step | unaccounted D |
|---|---|---|---|---|---|
| Ω_bulk = 4 (base) | 630 | 4.364 034 532 | 4.364 037 367 | | 7.9 × 10⁻⁵ |
| Ω_bulk = 6 | 728 | 4.364 038 124 | 4.364 037 447 | +8.0 × 10⁻⁸ | 4.3 × 10⁻⁵ |
| Ω_bulk = 8 | 890 | 4.364 024 502 | 4.364 037 798 | +3.5 × 10⁻⁷ | 2.7 × 10⁻⁵ |
| Ω_bulk = 10 | 1132 | 4.364 045 194 | 4.364 038 134 | +3.4 × 10⁻⁷ | 1.7 × 10⁻⁵ |

- The new estimate moves by a few 10⁻⁷ per step and in one direction. Run 2's formula jumps by +3.6 × 10⁻⁶, −1.36 × 10⁻⁵ and +2.07 × 10⁻⁵ on the same four bases.
- The steps do not shrink yet. The bulk sets are a slow way to supply what is missing (9a). 9e tries the direct way.

### 9e. Sectors with the S basis's own exponents, and matching spectator exponents

New options: `--extra-sets "α,β,Ω;…"` adds full sets, and `--spectators "β1,β2,…"` sets the spectator exponents of the rungs. All runs: 14 rungs, b ≤ 3, c = 0, Ω_bulk = 4, Ω_S = 8 (`closure_runs.json`, `closure_output.txt`).

| added to the base design | N_P | ⟨P²⟩ − Σ w | unaccounted D (K = 10⁵) | ln k₀(K = 10⁵) |
|---|---|---|---|---|
| nothing (base) | 630 | 1.377 × 10⁻⁶ | 7.9 × 10⁻⁵ | 4.364 037 367 |
| set (4, 4), Ω = 6 | 714 | 3.0 × 10⁻⁷ | 2.4 × 10⁻⁵ | 4.364 038 282 |
| sets (5/2, 4/5) and (4/5, 5/2), Ω = 6 | 798 | 1.6 × 10⁻⁷ | 3.2 × 10⁻⁵ | 4.364 037 689 |
| all three sets, Ω = 6 | 882 | 6.3 × 10⁻⁸ | 1.5 × 10⁻⁵ | 4.364 038 326 |
| all three, Ω = 6, spectators 4/5, 5/2, 4 | 1143 | 7.0 × 10⁻⁸ | 5.9 × 10⁻⁶ | 4.364 039 543 |
| all three, Ω = 7, spectators 4/5, 5/2, 4 | 1250 | 4.0 × 10⁻⁸ | 1.6 × 10⁻⁶ | 4.364 039 678 |

- 252 functions with the S basis's own exponents do as much for both sum rules as the 502 extra functions of Ω_bulk = 10 (6.0 × 10⁻⁸ and 1.7 × 10⁻⁵).
- With the spectator exponents matched as well, the D sum rule below K closes to 1.6 × 10⁻⁶, that is 5 × 10⁻⁸ of D, fifty times better than the base design.
- The last step (Ω = 6 → 7) moves ln k₀(K) by +1.35 × 10⁻⁷, and run 2's formula by −7 × 10⁻⁹. Both formulas are steady in this family.
- Why Ω = 7: the regular part of (∇₁ + ∇₂)ψ is contained exactly in the three sets at Ω = Ω_S − 1. What is then still missing is the part that is singular at a nucleus, times powers of r₁₂ (the rungs have none). That is the direction "c" of the next run.
- **Seen, and not a result:** the last row minus the K offset of the base design (2.87 × 10⁻⁶, 9d) is 4.364 036 81; the published value is 4.364 036 820. One basis; no steps yet in b, c, Ω_S or the ladder within this family; the offset is borrowed from another basis; and the estimator was designed in this run by an agent that knows the published number. The next run must produce the value by the rule of 9h.

### 9f. Checks of this run's own code

- `p2_exact`: the solvable case gives 5; the norm equals the solver's (9a).
- Gauss–Legendre panels: my first node finder returned duplicate nodes (the cut integral of a single state came out 4% wrong). Caught by that one-state test, replaced by Newton steps from numpy's nodes; the weights now sum to 2 to 10⁻⁵⁰ and the one-state integral matches its closed form to 10⁻²⁰.
- The cut integral with the basis's own D and P2 tends to Σ w ω ln ω of the run file (121.6957 at K = 10⁹ against 121.6980 at infinity, the remainder being the top pseudostates).
- The re-runs with the dump option reproduce the five stored rows they repeat (Ω_bulk = 4, 6, 8 at 14 rungs; 18 and 22 rungs) digit for digit.
- Solver checks of the new runs: traces 10⁻⁷⁶ or better, second trace 10⁻⁶¹ or better (it loses about five digits per 150 functions: use 512 bits above N_P = 1500).

### 9g. Run 2's value and u after this run (the rule applied, not a new result)

- The value is unchanged: ln k₀ = 4.364 037 953 (run 2's main line and formula).
- The Ω_bulk = 10 run was the first item of run 2's plan (8e). With run 2's formula its step is +2.07 × 10⁻⁵, the largest measured in that direction. Run 2's amended rule takes twice the largest measured step, so **u grows from 3.94 to 5.36 × 10⁻⁵**, and u of mα⁵ from 0.71 to 0.97 MHz.
- Order: the new u was committed and pushed (bd224ce, 22:10 UTC) before `compare_w2.py` was run again. The verdicts do not change (ln k₀: +1.13 × 10⁻⁶ against U = 5.4 × 10⁻⁵; mα⁵: −0.020 MHz against U = 0.97 MHz): "agree", and as weak as before.
- That commit holds data files only; the one-line change of `bethe_log_23S.py` that reproduces them came with the next commit. Reason: the test that regenerates `compare_w2_output.txt` would have failed in CI on the commit in between, as it did in run 2 (the failure reported to this run).
- The numbers of 9d and 9e are **not** used for the value or for u. The agent knows the published value, and the new estimator was designed in this run after seeing run 2's rows. A rule for it is written in 9h, before the runs it will use.

### 9h. Plan for the next run (replaces 8e, step 1)

1. **Rule, fixed now, for the next ln k₀ value** (uses no published helium number):
   - estimator: `response.top_replaced` (9d);
   - basis family (9e): common ladder from 1/2, ratio 2, five powers per rung; spectator exponents 4/5, 5/2, 4; spectator powers b ≤ B; r₁₂ powers c ≤ C on the rungs with exponent below 64 and c = 0 above; the sets (5/2, 4/5), (4/5, 5/2), (4, 4) with Ω_x; bulk sets with Ω_bulk = 4; S state at Ω_S;
   - convergence steps in B, C, Ω_x and Ω_S: at 14 rungs and K = 10⁵, as differences between rows at the same K;
   - value: the largest basis of the family, run with 22 rungs, at K = 10⁹;
   - u: twice the last change in each of B, C, Ω_x and Ω_S, twice the change from K = 10⁸ to 10⁹, twice the change from 18 to 22 rungs at K = 10⁶, added linearly, plus u of the hydrogen value; a direction with a single step counts with twice its whole effect;
   - fallback, to be labelled as such, if the largest basis cannot be run with 22 rungs: its 14-rung value at K = 10⁵ plus the offset (22 rungs at K = 10⁹ minus 14 rungs at K = 10⁵) of the largest basis that can, with twice the difference of that offset between two bases added to u;
   - checks that must hold for every row used: J grows against the next smaller basis at every grid point; Σ w is below the exact ⟨P²⟩; solver traces better than 10⁻³⁰.
2. Runs in this order: (a) at 14 rungs: B = 4; C = 1 on the low rungs; Ω_S = 12 (with its own exact ⟨P²⟩, already in `p2_exact_23S.json`); Ω_x = 8; (b) the largest of these with 18 and with 22 rungs. N_P will be 1200 to 2500: use 512 bits above N_P = 1500 (the Lanczos trace check loses about five digits per 150 functions: 10⁻⁷⁵ at 630, 10⁻⁶¹ at 1132), and write the `needs-spark` task if one run exceeds 30 minutes.
3. If the K dependence of 9d does not flatten with the longer ladders in the new family (in the base design it falls by a factor of 5 to 7 per decade of K), add the next term of the high-energy expansion by a fit over two decades, tested first on a case with a known answer (the two-electron case without repulsion). The option "c ≤ C only below a given exponent" does not exist yet in `run_bethe_log.py`; it is a few lines in `helium_basis_product`.
4. Then E′_A, E_B, E_C, E_D, the recoil rows and the totals (section 7, steps 4 to 7), unchanged. E′_A needs a basis with a ladder for the same reason as the Bethe logarithm (the perturbed function is logarithmic at the nucleus), and its right-hand side must then be computed exactly: H5's double-precision quadrature cannot handle exponents of 10³.

## 10. Run 4 (2026-12-15): the first convergence steps of the 9h family, and why they are large

Preregistered work; all numbers are **estimates** and **convergence data**. **No helium value is produced or claimed in this run.** Run 2's ln k₀ = 4.364 037 953 with u = 5.36 × 10⁻⁵ stays the row of the per-term table. `compare_w2.py` was not run in this run (nothing it reads has changed).

### 10a. New code

- `run_bethe_log.py --cmax-low C --low-below X`: r₁₂ powers c ≤ C on the product rungs with exponent below X, c ≤ `--cmax` above (the direction "C" of 9h, which did not exist as an option).
- `parallel_build.py` and `run_bethe_log.py --workers n`: the exact P matrices and the gradient matrix built by n processes. The entries are the same rationals as the serial builders give (the same element classes are called; only the loop over rows is split), which a test checks by equality, and a run with two workers returns the same digits as a run with one.
- `family_steps.py` → `family_steps_output.txt`: the steps of the family at the same K, with the three checks that 9h demands of every row.
- `response.closure_table` marks rows that use the new option; the lines of the older rows are unchanged.

### 10b. The reference point, run again

The reference point of the family is the last row of 9e: B = 3, C = 0, Ω_x = 7, Ω_S = 8, 14 rungs, N_P = 1250. Its tridiagonal matrix was not kept by run 3, so it was run again. ln k₀ (basis), N, D, P2 and E₀ equal the stored row digit for digit, and `response.py top` returns the same three strings as `top_replaced_23S.json` (K = 10⁴, 10⁵, 10⁶). The new rows are in `family_top_23S.json` and `.txt`.

### 10c. The steps at 14 rungs (`family_steps_output.txt`)

ln k₀(K) is the estimate of 9d (`response.top_replaced`). A step is the difference of two rows at the same K. The rule of 9h reads the steps at K = 10⁵.

| direction | step | N_P | K = 10⁴ | K = 10⁵ | K = 10⁶ | ⟨P²⟩ − Σ w after the step |
|---|---|---|---|---|---|---|
| Ω_x | 6 → 7 (run 3) | 1143 → 1250 | +1.28 × 10⁻⁷ | +1.35 × 10⁻⁷ | +1.36 × 10⁻⁷ | 4.0 × 10⁻⁸ |
| Ω_x | 7 → 8 | 1250 → 1385 | +1.18 × 10⁻⁷ | +1.26 × 10⁻⁷ | +1.38 × 10⁻⁷ | 2.5 × 10⁻⁸ |
| B | 3 → 4 | 1250 → 1456 | +7.3 × 10⁻⁷ | **+1.01 × 10⁻⁶** | +1.14 × 10⁻⁶ | 1.2 × 10⁻⁸ |
| Ω_S | 8 → 12 | 1250 | −1.00 × 10⁻⁶ | **−1.48 × 10⁻⁶** | −1.72 × 10⁻⁶ | 4.0 × 10⁻⁸ |
| Ω_S | 12 → 14 | 1250 | +1.7 × 10⁻⁹ | **+3.1 × 10⁻⁹** | +3.9 × 10⁻⁹ | 4.0 × 10⁻⁸ |
| Ω_x, with Ω_S = 12 | 7 → 8 | 1250 → 1385 | +1.18 × 10⁻⁷ | +1.26 × 10⁻⁷ | +1.39 × 10⁻⁷ | 2.5 × 10⁻⁸ |
| C | 0 → 1 below 64 | 1250 → 1651 | +9.7 × 10⁻⁷ | **+1.22 × 10⁻⁶** | +1.27 × 10⁻⁶ | 1.1 × 10⁻⁹ |

- Checks of 9h: J grows at every one of the 61 grid points in each step between nested P bases (smallest relative growth 1.2 × 10⁻¹¹ for Ω_x 7 → 8 and 6 × 10⁻¹⁴ for B; `family_response_X.txt`, `family_response_B.txt`; 4 × 10⁻¹² for C and 1.1 × 10⁻¹¹ for Ω_x with Ω_S = 12: `family_response_C.txt`, `family_response_X12.txt`); Σ w lies below the exact ⟨P²⟩ in every row; the solver's trace checks are 10⁻⁵⁷ or better. For the Ω_S steps J is not compared: the S state changes, so the two rows are not nested problems.
- **Ω_x does not converge yet**: two steps of the same size (+1.35, then +1.26 × 10⁻⁷). If the steps go on falling by 7% each, what is left is more than 10⁻⁶. Twice the last step, which the rule would take, could be far too small here.
- **Ω_S is closed at 12.** The step 12 → 14 is +3.1 × 10⁻⁹. So the step 8 → 12 (−1.48 × 10⁻⁶) was the error of the smaller S state, and Ω_S = 8 must not be used for a value. (Q₁ of the Ω_S = 8 state is off by 2 × 10⁻⁷ of itself, that of Ω_S = 12 by 4 × 10⁻¹⁰: section 3.)
- **Ω_x does not depend on Ω_S**: 7 → 8 gives +1.261 × 10⁻⁷ with Ω_S = 12 and +1.256 × 10⁻⁷ with Ω_S = 8.
- **C = 1 on the rungs below 64: +1.22 × 10⁻⁶, and the sum rule for ⟨P²⟩ closes to 1.1 × 10⁻⁹** (from 4.0 × 10⁻⁸). C and B overlap: at the nucleus r₁₂ equals r₂, so one power of r₁₂ also supplies the next spectator power on those rungs. The two steps are therefore not expected to add. That needs a run with both.
- **The B, C and first Ω_S steps are about 10⁻⁶, and they grow with K.** Split by energy (`family_response_B.txt`), the B step is +7.3 × 10⁻⁷ from pseudostates below 10⁴, +1.01 × 10⁻⁶ below 10⁵, +1.15 × 10⁻⁶ below 10⁶: it sits at high photon energies, inside the range the estimate uses.
- Run 2's formula on the same rows (`closure_output.txt`, last column): 4.364 036 135 (reference), 4.364 044 970 (Ω_x = 8), 4.364 038 790 (B = 4), 4.364 034 248 (Ω_S = 12). The Ω_x step moves it by +8.8 × 10⁻⁶, of which +8.7 × 10⁻⁶ is the weight on the highest pseudostates again (9c). The estimate of 9d is steady where run 2's formula is not; that part of run 3 holds.
- **The number noted in 9e as "seen, and not a result" (4.364 036 81) was a coincidence.** It was the reference point minus a borrowed offset. One more spectator power moves the reference point by +1.0 × 10⁻⁶, r₁₂ on the low rungs by +1.2 × 10⁻⁶ and the larger S state by −1.5 × 10⁻⁶, each about a hundred times that number's distance from the published value, or more.
- What the rule of 9h would give today, for orientation only: twice each last step is 2 × (0.13 + 1.01 + 1.22 + 0.003) × 10⁻⁶ = 4.7 × 10⁻⁶ before the ladder terms. So a value by the rule would carry u of about 5 × 10⁻⁶: ten times better than run 2's u, eighty times short of the gate.

### 10d. Why the B step is large (tested on the wave function)

- At high photon energy the electron near a nucleus responds like the electron of a hydrogen-like ion, and the other electron stays where the S state puts it when the first is at the nucleus: in the function g₀(r₂) = ψ(r₁ = 0, r₂, r₁₂ = r₂). In the S basis g₀ is three exponentials (exponents 4/5, 5/2, 4: the three spectator exponents of 9e) times polynomials of degree up to Ω_S.
- The rungs carry the spectator functions r₂^b e^(−βr₂) with b ≤ B. `spectator_function.py` → `spectator_function_output.txt` computes the fraction ε(B) of ‖g₀‖² (that is, of the density at the nucleus) that they cannot hold:

  | B | 1 | 2 | 3 | 4 | 5 | 6 |
  |---|---|---|---|---|---|---|
  | ε(B) | 8.0 × 10⁻³ | 1.2 × 10⁻⁴ | 1.35 × 10⁻⁶ | 1.25 × 10⁻⁸ | 1.1 × 10⁻¹⁰ | 6 × 10⁻¹³ |

  The same to two digits for Ω_S = 8 and 12, up to B = 5.
- So at B = 3 the rungs miss 1.35 × 10⁻⁶ of what the high-energy response is built on, and at B = 4 a hundred times less. The measured step B 3 → 4 is +1.0 × 10⁻⁶: the same size, and at high energies, as it should be.
- **Prediction, not yet run: B 4 → 5 moves ln k₀ by about 10⁻⁸, and B = 5 or 6 closes this direction.** Each power costs about 206 functions at 14 rungs. 9e kept B = 3 from run 2, whose test of B (5 × 10⁻⁸ for B 3 → 5) was made with other spectator exponents and with run 2's formula.
- The Ω_S step has another cause, settled by the run with Ω_S = 14 (10c): it is the error of the Ω_S = 8 state. ε(B) does not depend on Ω_S.
- A wrong first reading, corrected before it was committed: I first took the B direction to end only near B = Ω_S, and planned rungs with contracted functions. The table shows that low powers suffice.

### 10e. Costs measured in this run (cloud sandbox, 4 cores, 320 bits)

| basis | N_P | Ω_S | processes for the matrices | exact matrices | gradient | spectrum step | total |
|---|---|---|---|---|---|---|---|
| reference | 1250 | 8 | 1 | 217 s | 25 s | 928 s | 1172 s |
| reference | 1250 | 12 | 1 | 255 s | 67 s | 1001 s | 1365 s |
| Ω_x = 8 | 1385 | 8 | 1 | 233 s | 17 s | 1355 s | 1609 s |
| B = 4 | 1456 | 8 | 1 | 334 s | 24 s | 1455 s | 1818 s |
| reference | 1250 | 14 | 2 | 209 s | 78 s | 851 s | 1254 s |
| Ω_x = 8 | 1385 | 12 | 2 | 241 s | 66 s | 1054 s | 1400 s |
| C = 1 below 64 | 1651 | 8 | 2 | 309 s | 22 s | 1717 s | 2052 s |

- Three or four jobs ran at once, so each had one core. The spectrum step (Lanczos with full re-orthogonalization, one core) takes about 930 s at N_P = 1250 and grows as N³; it is what limits a run. The exact matrices are the smaller part (217 s of 1172 s), and `--workers` shortens only them: on a free machine at N_P = 430, 7.4 s with four processes against 17.4 s with one. In this run the cores were shared, and the rows built with two processes gained nothing measurable (209 s against 217 s for the same basis). The C run took 34 minutes, above the 30-minute guide; my estimate before starting it was 27.
- Consequence for the long ladders of 9h: the largest basis of that family (B = 4, C = 1, Ω_x = 8, Ω_S = 12) has 2091, 2391 and 2691 functions at 14, 18 and 22 rungs and needs 512 bits. The spectrum step alone would take hours. That is a job for the DGX Spark. **No `needs-spark` task is written in this run**, because 10c and 10d say this basis is not the one to run: its u would be about 5 × 10⁻⁶ by the rule. The task should be written once the basis of 10f is fixed.
- A measurement for a faster solver (not built): flint multiplies a 800 × 800 matrix by a block of 64 columns at 2 ns per multiply–add, and by a single column at 30 to 50 ns (320 bits; the block algorithm starts between 32 and 64 columns). The present recurrence uses single columns six times per step. A block recurrence (64 start vectors, then a band matrix) could be about ten times faster; it needs a band solver for J(k).

### 10f. Plan for the next run (replaces 9h, steps 1 to 3)

1. **E′_A first** (9h step 4, section 7 step 4). It is the largest missing term of the mα⁶ table, the gate cannot be judged without it, and it does not depend on the Bethe logarithm, which already has a row that agrees with a wide u. E_B, E_C, E_D, the recoil rows and the totals follow. All **still not started**.
2. In the background, the Bethe logarithm at 14 rungs, 320 bits, with Ω_S = 12 from now on (the P basis is the same; the S state costs 40 s), `--workers` when cores are free:
   - B = 5 at the reference point (N_P about 1660): the prediction of 10d is a step of about 10⁻⁸ from B = 4. If it is not, 10d is wrong and the notes must say so.
   - B and C together: do the two steps add, or overlap as 10c expects? B = 4 with C = 1 below 64 has about 1960 functions and B = 5 about 2270, above what the sandbox does in 30 minutes; so as a `needs-spark` task, or with a faster solver (10e).
   - Ω_x 7 → 8 once more with C = 1 (about 1790 functions, also above the limit): if Ω_x is a slow substitute for the missing r₁₂ on the rungs, its step should shrink.
3. Then fix the family (Ω_S = 12, B = 5, and the C and Ω_x that step 2 supports) and **write its rule before its runs**. The rule of 9h stays as written for its family; it has not been applied. One amendment to carry over, decided now because the data of 10c demand it: a direction whose last two steps differ by less than a factor of two (as Ω_x here) is not converging, and counts in u with the whole measured change in that direction, not twice the last step.
4. Then the long ladders (18 and 22 rungs): in the sandbox if N_P stays below about 1500, otherwise as a `needs-spark` task with the exact commands (10e).

## 11. Run 5 (2026-12-16): E′_A by a transformed sum, and the B direction of the Bethe logarithm

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The E′_A rows were committed and pushed (d0dc330, then d2cc668) before `compare_w2.py` was run on them. Run 2's ln k₀ = 4.364 037 953 with u = 5.36 × 10⁻⁵ stays the ln k₀ row.

### 11a. Bethe logarithm: B = 4 and B = 5 with Ω_S = 12 at 14 rungs (`family_steps_output.txt`; convergence data, no value)

The two background runs of 10f, step 2: the reference point of the family with Ω_S = 12 and spectator powers b ≤ 4 (N_P = 1456) and b ≤ 5 (N_P = 1663). Steps of ln k₀(K) of `response.top_replaced`, at the same K:

| step | N_P | K = 10⁴ | K = 10⁵ | K = 10⁶ | ⟨P²⟩ − Σ w after the step |
|---|---|---|---|---|---|
| B 3 → 4, Ω_S = 8 (run 4) | 1250 → 1456 | +7.3 × 10⁻⁷ | +1.01 × 10⁻⁶ | +1.14 × 10⁻⁶ | 1.2 × 10⁻⁸ |
| B 3 → 4, Ω_S = 12 | 1250 → 1456 | +7.31 × 10⁻⁷ | +1.014 × 10⁻⁶ | +1.150 × 10⁻⁶ | 1.2 × 10⁻⁸ |
| B 4 → 5, Ω_S = 12 | 1456 → 1663 | +7.0 × 10⁻⁹ | **+9.7 × 10⁻⁹** | +1.11 × 10⁻⁸ | 1.16 × 10⁻⁸ |

- **B does not depend on Ω_S**: the step 3 → 4 is the same with both S states (as Ω_x was in 10c).
- **The prediction of 10d held.** It said that B 4 → 5 would move ln k₀ by about 10⁻⁸, from the fraction of the spectator function that the rungs miss (1.25 × 10⁻⁸ at B = 4). Measured: +9.7 × 10⁻⁹ at K = 10⁵. The step before is 105 times larger; the missing fractions differ by 108. So the B direction is understood, and **B = 5 closes it** to about 10⁻⁸ (the next missing fraction is 10⁻¹⁰). Like the step before, this one grows with K.
- Checks of 9h: Σ w lies below the exact ⟨P²⟩ in both rows; solver traces 5 × 10⁻⁵⁸ or better; J grows at all 61 grid points from B = 4 to B = 5 (smallest relative growth 2.7 × 10⁻¹⁴; `family_response_B5.txt`). For the step 3 → 4 at Ω_S = 12, J is not compared: run 4 did not keep the tridiagonal matrix of its Ω_S = 12 reference row.
- Run 2's formula on the new rows (`closure_output.txt`): 4.364 036 908 (B = 4, Ω_S = 12) and 4.364 037 026 (B = 5): a step of +1.2 × 10⁻⁷, twelve times the step of the estimate of 9d, most of it again the weight on the highest pseudostates (+1.08 × 10⁻⁷ above K = 10⁵).
- Cost, and a breach of the 30-minute guide: the two runs took 2345 s (B = 4: matrices 366 s, gradient 118 s, spectrum step 1829 s) and 3183 s (B = 5: matrices 517 s, gradient 163 s, spectrum step 2470 s). In their first quarter of an hour I ran up to six jobs on the four cores, so they were starved. The main process of the B = 4 run used about 27 minutes of processor time and that of the B = 5 run about 40 (the two processes that build the matrices come on top). So even on a free machine a basis of 1660 functions is beyond the 30-minute guide with this solver, and 1456 is at its edge.

### 11b. E′_A, the plain sum: far too slow (`ea_prime.py`, `ea_prime_23S.txt`)

E′_A = ⟨H′_A (ℰ − H)⁻¹′ H′_A⟩ with H′_A of P06 eq. (11). The vector b_n = ⟨Φ_n|H′_A ψ⟩ is H5's `second_order.vectors` (double-precision quadrature, integrations by parts for the two terms with four derivatives). The perturbed function is expanded in the basis of ψ itself and solved in 512-bit arb (`ea_prime.second_order_energy`; tested on an exact identity: for H′ψ = (H − E)φ with φ in the basis, the sum is −⟨φ|H − E|φ⟩, reproduced to 7 × 10⁻⁵¹).

| Ω | N | plain sum, order 6 | order 8 | order 10 |
|---|---|---|---|---|
| 4 | 48 | −14.806 420 | −14.806 970 | −14.806 973 |
| 6 | 118 | −15.540 009 | −15.540 748 | −15.540 757 |
| 8 | 235 | −15.942 958 | −15.943 638 | |
| 10 | 411 | | −16.203 564 | |

- The sum falls with Ω, as it must (2³S is the lowest state of its symmetry, so each larger basis lowers a second-order energy), but by 0.73, 0.40 and 0.26 per step. It is nowhere near a limit (the value of 11e is −17.19).
- Cause: near a nucleus H′_A ψ = −(Z²/4) ψ/r₁² + O(1/r₁), and ∇² ln r = 1/r², so the perturbed function holds −(Z²/2) ln r₁ · ψ. Powers of r₁ times two fixed exponentials describe a logarithm poorly. (Section 9h, step 4, expected this and planned a ladder of large exponents.)
- ⟨H′_A⟩ = xᵀb/s equals ℰ⁽⁴⁾ of 8b (its Ω = 18 value) to 1.0 × 10⁻⁴ (Ω = 4), 2.5 × 10⁻⁵ (Ω = 6), 1.5 × 10⁻⁶ (Ω = 8) and 2 × 10⁻⁸ (Ω = 10): the right-hand side is the right operator.

### 11c. A transformed sum without the logarithm

With Q = (Z²/2)(ln r₁ + ln r₂), g = [H, Q]ψ = (H − ℰ)Qψ = −½(∇²Q)ψ − ∇Q·∇ψ (both electrons), f = (H′_A − ⟨H′_A⟩)ψ and f̃ = f − g:

  E′_A = ⟨f̃|G′|f̃⟩ − 2⟨ψ|(Q − ⟨Q⟩)|f⟩ + ⟨ψ|(Q − ⟨Q⟩)|g⟩.

- This is an identity for the exact ψ. It is checked in exact rational arithmetic on a 5 × 5 matrix model (`tests/test_w2_r3.py::test_transformed_second_order_sum_algebra`), together with the pieces for Q = λ ln r in SymPy: ∇²Q = λ/r², ∇Q = λ r̂/r, the commutator, ∇²(QF), and why λ = Z²/2 (the 1/r₁² terms of f and g cancel, using Kato's cusp).
- f̃ has no 1/r₁² term, so its perturbed function has no logarithm at the nuclei, and the second-order part can be expanded in the ordinary basis. The logarithm now sits in two expectation values, ⟨ψ|(Q − ⟨Q⟩)|f⟩ and ⟨ψ|(Q − ⟨Q⟩)|g⟩, which are quadratures over ψ and its derivatives (`ea_prime.vectors_regularized`; ⟨Qψ|H′_A ψ⟩ uses the same integrations by parts as b_n).
- The second-order part is small: −0.076 155 (Ω = 4), −0.078 963 (Ω = 6), −0.079 035 (Ω = 8), −0.079 067 (Ω = 10). Almost all of E′_A is in the two expectation values, about −2 × 16.896 + 16.682.
- For the exact state the third term is ½⟨|∇₁Q|² + |∇₂Q|²⟩ = (Z⁴/4)⟨1/r₁²⟩ = 4 Q₁₁, and H5 has Q₁₁ = ⟨1/r₁²⟩ of the same wave functions from its own quadrature (4.170 445 55). That is a check of the logarithmic quadrature that contains no logarithm (last column of `ea_prime_23S.txt`).

### 11d. The quadrature of the two logarithmic integrals

- With H5's `symmetric_rule` the transformed sum at Ω = 4 moved by −2.19 × 10⁻³ from order 6 to order 8 and by −8.7 × 10⁻⁴ from 8 to 10, while the plain sum of the same runs was stable to 3 × 10⁻⁶. Both logarithmic integrals moved by the same amount, and the third term stayed 4.7 × 10⁻³ below 4 Q₁₁ at order 6 (Ω = 6 and 8).
- Cause: after the powers of r₁ in the measure are used up, the integrands behave like ln r₁ at r₁ = 0. A Gauss–Legendre panel that starts at zero integrates that with an error of about (width)/n², and the rule's first panel of the middle variable is [0, r₁₂/1000]. The observed steps roughly follow 0.18/n².
- `ea_prime.log_rule` copies the rule and adds panels down to r₁₂ × 10⁻¹² (4% more points at order 4; with H5's own panel set it returns the same points and weights: `tests/test_w2_r3.py::test_log_rule_is_h5_rule_with_more_panels`). With it the third term is 1.2 × 10⁻⁵ from 4 Q₁₁ at order 8 (Ω = 6, 8 and 10) and 6 × 10⁻⁷ at order 10 (Ω = 6). The transformed sum at Ω = 4 moves by −4.2 × 10⁻⁴ from order 6 to 8 (the size of the order-6 error of the plain sum) and by −1.14 × 10⁻⁵ from 8 to 10; at Ω = 6 the step 8 → 10 is the same −1.14 × 10⁻⁵.
- `symmetric_rule` itself was not changed (it belongs to H5 and its results do not involve logarithms).

### 11e. The rows, the rule and the value (`ea_prime_23S.json`, `ea_prime_23S.txt`)

Transformed sum with `log_rule` (the rows the rule may use):

| Ω | N | order | E′_A (transformed) | second-order part | ⟨(Q − ⟨Q⟩)f⟩ | ⟨(Q − ⟨Q⟩)g⟩ | third term − 4 Q₁₁ | ⟨H′_A⟩ − ℰ⁽⁴⁾ |
|---|---|---|---|---|---|---|---|---|
| 4 | 48 | 8 | −17.183 755 8 | −0.076 154 8 | 16.895 064 8 | 16.682 528 5 | | −1.0 × 10⁻⁴ |
| 4 | 48 | 10 | −17.183 767 2 | −0.076 154 8 | 16.895 076 2 | 16.682 539 9 | | −1.0 × 10⁻⁴ |
| 6 | 118 | 8 | −17.189 979 4 | −0.078 963 4 | 16.896 390 6 | 16.681 765 2 | −1.2 × 10⁻⁵ | −2.5 × 10⁻⁵ |
| 6 | 118 | 10 | −17.189 990 8 | −0.078 963 3 | 16.896 402 0 | 16.681 776 6 | −6 × 10⁻⁷ | −2.5 × 10⁻⁵ |
| 8 | 235 | 8 | −17.189 664 6 | −0.079 034 9 | 16.896 200 1 | 16.681 770 4 | −1.2 × 10⁻⁵ | +1.5 × 10⁻⁶ |
| 10 | 411 | 8 | **−17.189 725 1** | −0.079 067 2 | 16.896 214 0 | 16.681 770 2 | −1.2 × 10⁻⁵ | +2 × 10⁻⁸ |

- **Rule** (docstring of `ea_prime_23S.py`; the standing rule of PREREGISTRATION.md section 2): only rows of `log_rule`; value = the transformed sum at the largest Ω, at the highest order run for it; u = twice the step from the next smaller Ω at the same order, plus twice the step between that order and the highest order run, at the largest Ω where both were run. Checks on the rows used: ⟨H′_A⟩ within 10⁻⁴ of ℰ⁽⁴⁾, |⟨ψ|g⟩| below 10⁻⁶ (it is 1.1 × 10⁻⁸ or less).
- **E′_A = −17.189 725, u = 1.44 × 10⁻⁴** = 2 × 6.05 × 10⁻⁵ (Ω 8 → 10) + 2 × 1.14 × 10⁻⁵ (order 8 → 10 at Ω = 6).
- The steps in Ω alternate and shrink: −6.22 × 10⁻³, +3.15 × 10⁻⁴, −6.05 × 10⁻⁵.
- What is known about the remaining error, and not corrected for: (i) order 8 is 1.14 × 10⁻⁵ above order 10, at Ω = 4 and at Ω = 6 alike, so the value is probably too high by about that; (ii) the second-order part must fall as the basis grows, and its last steps are −7.2 × 10⁻⁵ and −3.2 × 10⁻⁵, a factor of only 2.2, so more is to come, in the same direction; (iii) the two expectation values together moved by −3.42 × 10⁻³, +3.86 × 10⁻⁴, −2.8 × 10⁻⁵.
- How the rule came to be, for the owner to judge: I wrote it into the script after the first transformed row (Ω = 4, order 6) and before any other. I then changed it twice, each time before the rows concerned existed: the quadrature term first compared the two highest orders, which would have understated the error of a value computed at a lower order; and the restriction to `log_rule` rows was added when 11d showed that the first rule does not converge. Neither change used the published value. The value by the rule was −17.189 665 (u 1.5 × 10⁻³, commit d0dc330) when only Ω ≤ 8 existed, and −17.189 725 (u 1.44 × 10⁻⁴, commit d2cc668) with Ω = 10; the comparison was run once, after the second.

### 11f. The comparison (`compare_w2_output.txt`, run after d2cc668 was pushed)

| Term | Ours | u(ours) | Published | ours − published | U | Verdict |
|---|---|---|---|---|---|---|
| E′_A (α⁶m) | −17.189 725 | 1.4 × 10⁻⁴ | −17.189 809(10) (P06 Table II) | +8.4 × 10⁻⁵ | 1.5 × 10⁻⁴ | agree |

The other six rows are unchanged (8d, 9g): ln k₀, mα⁵, mα⁴, E_Q, E_R1, E_R2, all "agree". Our value lies above the published one, which is the side that (i) and (ii) of 11e predict. The published u is 10⁻⁵; ours is fourteen times wider, so this agreement tests the formula, the operator and the method to 9 × 10⁻⁶ of the term (U against the value), not yet to the reference's precision. E_B, E_C and E_D (published sum −0.023 678) are still missing, so no mα⁶ total is formed or claimed.

### 11g. Costs measured, and the plan for the next run (replaces 10f)

Costs (one core each, the machine shared with other jobs): Ω = 4: 41 s at order 6, 111 s at order 8, 221 s at order 10; Ω = 6: 334 s at order 8, 621 s at order 10; Ω = 8: 538 s and Ω = 10: 899 s at order 8. `symmetric_rule` has 0.88 million points at order 6 and 4.09 million at order 10. Almost all the time goes into evaluating every basis function with its derivatives at every point (`second_order.basis_fields`: powers and exponentials per function and point), so the cost grows as N × points.

Two practical rules for the next run, from this run's mistakes: (i) no more jobs than cores (four here), or the long runs are starved; (ii) stop jobs by process number only: `pkill -f PATTERN` also matches the shell that issues it, and it has stopped my own shell in runs 2, 4 and 5.

1. **E′_A to 10⁻⁵** (the reference's u):
   - The two expectation values need ψ and its derivatives only. Write them without the basis functions; then Ω = 12 to 18 at orders 10 and 12 cost minutes.
   - The second-order part at Ω = 12 and 14 (N = 658 and 988) needs the right-hand side for every basis function: about 40 and 60 minutes at order 10 with today's code. Either evaluate the basis functions with tabulated powers (the S basis has only two exponent pairs, so two exponentials per point suffice), or write a `needs-spark` task.
   - Its steps fall slowly (−7.2, then −3.2 × 10⁻⁵). A likely cause, not tested: f̃ is still singular where the electrons meet. If the steps do not shrink faster at Ω = 12, look for a second transformation there before spending machine time.
   - The rule of 11e stays as written.
2. **E_B, E_C, E_D** (section 7, step 5): second order with ³Pᵉ, ¹Pᵉ and ³Dᵉ intermediate states; new angular bases. Sizes 10⁻² to 10⁻³, so a relative 10⁻³ suffices.
3. **Bethe logarithm** (10f, steps 2 to 4, with 11a's result): fix the family with Ω_S = 12 and B = 5, test C and Ω_x with it, write its rule before its runs, then the long ladders. Every one of these bases has more than 1660 functions, which is beyond the 30-minute guide in the sandbox (11a): write them as a `needs-spark` task with the exact commands, or first build the faster solver of 10e.
4. Then the recoil rows and the totals.

## 12. Run 6 (2026-12-16): E_B and E_C by a transformed sum, and a rounding problem in E′_A

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. Our E_B, E_C and the new E′_A row were committed and pushed (da66e0a) before `compare_w2.py` was run on them (a60fb41). The u of E′_A was enlarged after that comparison (12a, item 4). The order of events is in 12d. Run 2's ln k₀ stays the ln k₀ row.

### 12a. E′_A at Ω = 12: a worse row, and why

- **The row** (`ea_prime.py --omegas 12 --n 8 --regularized --rule log`; 457 s on a free machine): transformed sum −17.190 129 9 = −0.079 472 7 − 2 × 16.896 213 7 + 16.681 770 2; plain sum −16.386 468; ⟨H′_A⟩ − ℰ⁽⁴⁾ = +4.7 × 10⁻⁸; ⟨ψ|g⟩ = 1.1 × 10⁻⁸.
- **What moved.** From Ω = 10 the two expectation values moved by −3.8 × 10⁻⁷ and +6 × 10⁻⁹: they are converged. The second-order part moved by −4.06 × 10⁻⁴, thirteen times its step before (−3.2 × 10⁻⁵). A second-order energy in nested bases must fall, but not like this.
- **Diagnostic** (`ea_prime_noise.py` → `ea_prime_noise.json`; order 6). Every component of the right-hand side is multiplied by 1 + ε × (standard normal) and the system is solved again; three draws per ε. Largest change of the second-order part:

  | Ω | N | ε = 10⁻¹⁴ | ε = 10⁻¹² | ε = 10⁻¹⁰ |
  |---|---|---|---|---|
  | 8 | 235 | 1.4 × 10⁻⁹ | 2.2 × 10⁻⁶ | 7.4 × 10⁻³ |
  | 10 | 411 | 2.5 × 10⁻⁶ | 4.3 × 10⁻² | 55 |
  | 12 | 658 | 7.8 × 10⁻² | 331 | 5 × 10⁶ |

  The change grows roughly with the square of ε (by factors of 1 300 to 17 000 for a hundredfold ε) and by a factor of a thousand or more per step of Ω. From Ω = 10 on every change is negative: noise lowers a second-order energy. My reading, not tested separately: the matrix ℰS − H is nearly singular along the directions that the basis holds almost twice; the exact right-hand side has almost no component along them, and rounding noise has.
- **The actual rounding effect, measured without any assumption on its size** (`ea_prime_noise.py --summation`; key `summation_order` of `ea_prime_noise.json`): the same right-hand side summed in another order (quadrature points in chunks of 1000 instead of 1500; order 6). The second-order part changes by −2.7 × 10⁻¹¹ at Ω = 8, by −5.6 × 10⁻⁹ at Ω = 10 and by **+1.2 × 10⁻³ at Ω = 12** (−0.080 369 against −0.079 154).
- **What follows.**
  1. The Ω = 12 row is not a converged number. Its second-order part differs by 9 × 10⁻⁴ between orders 6 and 8 (−0.080 369 and −0.079 473); at Ω = 4 to 10 the two orders differ by 4.3 to 5.1 × 10⁻⁶.
  2. Run 5's row (Ω = 10) is sound: the same test changes it by 6 × 10⁻⁹, far below its u of 1.44 × 10⁻⁴.
  3. **The value by the rule of 11e:** the largest basis, so −17.190 130 (was −17.189 725). As the rule stood, u = 2 × 4.05 × 10⁻⁴ + 2 × 1.14 × 10⁻⁵ = 8.3 × 10⁻⁴; the rule's checks hold for the new row. I did not drop the row: it is farther from the published value than the row before, and dropping it for that would be choosing a row by its agreement (the situation of 8b).
  4. **The rule amended, after the comparison** (commit 786a64c; docstring of `ea_prime_23S.py`): the measured rounding effect, 1.2 × 10⁻³, is larger than that u. The rule now adds to u the change of the second-order part between the two summation orders at the value's Ω, where it was measured (it is zero for a basis without that measurement, so the earlier values do not change). **E′_A = −17.190 130, u = 2.0 × 10⁻³** = 8.3 × 10⁻⁴ + 1.2 × 10⁻³. The value is not changed and u only grows. **For the owner:** this amendment was made with the comparison of this row already seen (difference −3.2 × 10⁻⁴; "agree" before and after). Please judge it.
  5. One measurement of a rounding effect is not a bound on it. The row is repaired only when the right-hand side is computed in extended precision (the matrices are already exact), or the solve leaves out the nearly dependent directions (12f).

### 12b. E_B and E_C: the operators, the intermediate states, and the plain sum

- **Formulas** (P06, arXiv:physics/0610122v3, `h6hel.tex`, the two equations after eq. (11) and the equation for E(2³S₁)_sec before Table II; the e-print's checksum equals the one of section 1): H_B = Q⃗_B·s⃗ with Q⃗_B = (Z/4)(r⃗₁/r₁³ × p⃗₁ + r⃗₂/r₂³ × p⃗₂) − (3/4) r⃗/r³ × (p⃗₁ − p⃗₂); H_C = Q⃗_C·(σ⃗₁ − σ⃗₂)/2 with Q⃗_C = (Z/4)(r⃗₁/r₁³ × p⃗₁ − r⃗₂/r₂³ × p⃗₂) + (1/4) r⃗/r³ × (p⃗₁ + p⃗₂); E_B = (2/3)⟨Q_Bʲ (ℰ − H)⁻¹ Q_Bʲ⟩ and E_C = (1/3)⟨Q_Cʲ (ℰ − H)⁻¹ Q_Cʲ⟩. These are the rows E_B and E_C of Table II: with E_Q, E′_A, E_D and 4 they add up to its subtotal. The weights 2/3 and 1/3 (and 1/3 for E_D, with Q_Dⁱʲ = ½(δⁱʲ/r³ − 3rⁱrʲ/r⁵)) are checked with explicit 4 × 4 spin matrices (`tests/test_w2_spin_second_order.py::test_spin_weights_of_p06`).
- **Reduction** (`spin_second_order.scalar_terms`, SymPy). On a function of r₁, r₂, r₁₂ every term of Q⃗ψ is parallel to n⃗ = r⃗₁ × r⃗₂: Q⃗_Bψ = i n⃗ F_B, Q⃗_Cψ = i n⃗ F_C, with F_B = (Z/4)(ψ₁₂/r)(1/r₁³ − 1/r₂³) + (3/4)(ψ₁/r₁ − ψ₂/r₂)/r³ and F_C = (Z/4)(ψ₁₂/r)(1/r₁³ + 1/r₂³) − (1/4)(ψ₁/r₁ + ψ₂/r₂)/r³ (ψ₁ = ∂ψ/∂r₁ and so on). The code derives them; a test compares Q⃗φ, differentiated in Cartesian coordinates, with i n⃗ Fφ for one primitive at one point to 30 digits. n⃗F_Bψ is antisymmetric under exchange (³Pᵉ) and n⃗F_Cψ symmetric (¹Pᵉ), so each term is a second-order sum over Pᵉ states, and it is negative.
- **Exact matrices for Pᵉ states** (`pe_states.py`). Basis n⃗[φ(r₁, r₂, r₁₂) + σ φ(r₂, r₁, r₁₂)], σ = +1 for ³Pᵉ and −1 for ¹Pᵉ. The overlap kernel n⃗·n⃗ and the kinetic kernel are derived in SymPy and reduce to the S-state integrals of `integrals.py` (exact rationals). Known answers, in the tests: without 1/r₁₂ the 2p2p ³Pᵉ function n⃗ e^(−Z(r₁ + r₂)/2) gives exactly −Z²/4; small bases that do not hold it give a lowest eigenvalue above −1 (³Pᵉ) and above −13/18 (¹Pᵉ, the 2p3p state), each within 3 × 10⁻³; the repulsion raises both.
- **Plain sum.** b_n = ⟨Φ_n|n⃗F⟩/(2π²) by quadrature (`ea_prime.log_rule`), (ℰS − H)c = b in 512-bit arb, sum = b·c times the weight. The P basis uses the S state's exponent pairs, (5/2, 4/5) and (4, 4), with a + b + c ≤ Ω_P. The function ψ and its derivatives are evaluated as a matrix of primitives times coefficient vectors, one vector per term of the SymPy output, which makes the quadrature cheap (12f).
- **The plain sum converges slowly**, for the reason that made E′_A slow. Near a nucleus n⃗F is a direction-dependent function over r₁², so the perturbed function tends to a direction-dependent constant there (like n⃗/r₁), and powers of r₁ times n⃗ cannot follow that. For E_B the same happens where the electrons meet. Rows at Ω_S = 12, order 8: E_B = −0.017 863, −0.018 109, −0.018 248 and E_C = −0.001 067, −0.001 077, −0.001 084 at Ω_P = 6, 8, 10, against −0.018 722 and −0.001 108 from the transformed sum (12d).

### 12c. The transformed sum for E_B and E_C

- **Identity.** For any function U, with g = (H − ℰ)U and G = (ℰ − H)⁻¹: ⟨f|G|f⟩ = ⟨f − g|G|f − g⟩ − 2⟨f|U⟩ + ⟨g|U⟩ (G g = −U). Unlike 11c it needs no property of ψ: g is computed from the same ψ as U. Checked with rational matrices (`test_transformation_identity_in_exact_arithmetic`).
- **Choice of U = i n⃗ u** (`spin_second_order.derive_scalar_terms`): u = the nuclear part of F with 1/r₁³ → 1/r₁ and 1/r₂³ → 1/r₂, plus, for E_B only, (3/4)(r₁ψ₁ − r₂ψ₂)/(r (r₁² + r₂²)). Reasons: −½∇₁² of a direction-dependent constant (angular momentum 1) is that constant over r₁², so the first part reproduces the 1/r₁³ term of F; the kinetic energy of the relative motion is −∇_r², so (3/8)(1/r)(ψ₁/r₁ − ψ₂/r₂) reproduces the 1/r³ term, and the factor 2r₁²/(r₁² + r₂²), which is 1 where the electrons meet, keeps n⃗u regular at both nuclei. For E_C the electron–electron term of F is only 1/r² for an antisymmetric ψ, so it is left alone.
- **g by code.** H(n⃗s) = n⃗h for a scalar s; h is derived by SymPy from Cartesian Laplacians with the chain rule (`reduced_hamiltonian`). Tests: h = (−1 + 1/r₁₂)s for the 2p2p function; for u·φ of one primitive the stored terms equal a direct Cartesian −½(∇₁² + ∇₂²) + V to 28 digits; near a nucleus r₁³(F − g)/(r₁³F) falls in proportion to r₁, and likewise with r³ where the electrons meet (`test_singular_terms_cancel`). The derivation takes two minutes, so its output is stored (`spin_second_order_terms.json`) and a slow test derives it again.
- **A first choice of u that failed, corrected before any row was kept.** With (3/8)(1/r)(ψ₁/r₁ − ψ₂/r₂) and no factor, n⃗u is itself a direction-dependent constant at each nucleus, with a large coefficient (ψ₁ instead of ψ₁₂). The second-order part then came out at −1.28, −1.51, −1.63 for Ω_P = 2, 4, 6 with ⟨g|U⟩ = 2.02: larger than E_B by a factor of a hundred and converging more slowly than the plain sum. The factor above removed that: the same three bases then gave −0.007 182, −0.007 348, −0.007 352.

### 12d. Rows, the rule, and the values of E_B and E_C (`spin_second_order_23S.json`, `.txt`)

Transformed sum, `log_rule`, order 8 (all rows: `spin_second_order_23S.txt`):

| Ω_S | E_B at Ω_P = 6 | 8 | 10 | E_C at Ω_P = 6 | 8 | 10 |
|---|---|---|---|---|---|---|
| 8 | −0.018 721 603 | −0.018 722 020 | −0.018 722 092 | −0.001 107 692 | −0.001 107 734 | −0.001 107 746 |
| 10 | −0.018 721 588 | −0.018 722 005 | −0.018 722 077 | −0.001 107 701 | −0.001 107 743 | −0.001 107 755 |
| 12 | −0.018 721 587 | −0.018 722 004 | −0.018 722 076 | −0.001 107 701 | −0.001 107 742 | −0.001 107 755 |

- N_P = 134, 260, 447 (³Pᵉ) and 118, 235, 411 (¹Pᵉ). At Ω_S = 12, Ω_P = 10 the order-10 row equals the order-8 row to 2.7 × 10⁻¹¹ (E_B) and 10⁻¹² (E_C).
- The pieces at Ω_S = 12, Ω_P = 10 (with the weights 2/3 and 1/3): E_B = −0.007 352 391 − 2 × 0.024 870 805 + 0.038 371 925; E_C = −0.000 070 506 − 2 × 0.000 864 984 + 0.000 692 719. Only the first piece depends on the P basis.
- Steps in Ω_P at Ω_S = 12: −4.17 × 10⁻⁷, then −7.2 × 10⁻⁸ (E_B); −4.2 × 10⁻⁸, then −1.26 × 10⁻⁸ (E_C). Steps in Ω_S at Ω_P = 10: +1.5 × 10⁻⁸, then +8 × 10⁻¹⁰ (E_B); −9 × 10⁻⁹, then +2 × 10⁻¹⁰ (E_C).
- **Noise diagnostic** (`spin_second_order_noise.py OUT 6 12 10 8` → `spin_second_order_noise.json`): the test of 12a on the second-order part, order 6. At Ω_S = 12, Ω_P = 10 the largest change is 8.6 × 10⁻¹¹ (ε = 10⁻¹⁴), 3.07 × 10⁻⁷ (10⁻¹²), 9.2 × 10⁻⁴ (10⁻¹⁰) for E_B and 9.5 × 10⁻¹³, 9.2 × 10⁻⁹, 1.8 × 10⁻⁵ for E_C. At Ω_P = 8 it is 1.4 × 10⁻¹⁰ and 1.3 × 10⁻¹² at ε = 10⁻¹². For comparison, E′_A in a basis of similar size (Ω = 10, N = 411) changes by 4.3 × 10⁻² at ε = 10⁻¹². So these sums are far less exposed, but Ω_P = 12 would probably not be safe in double precision.
- The summation-order test of 12a was not run for E_B and E_C. What stands in for it: orders 8 and 10 use different points, so their rounding errors differ, and the two rows agree to 2.7 × 10⁻¹¹ or better. (For E′_A at Ω = 12 the two orders differ by 9 × 10⁻⁴.)
- **Rule** (docstring of `spin_second_order_23S.py`; the standing rule of PREREGISTRATION.md section 2): only transformed rows of `log_rule`; value = the largest Ω_S, the largest Ω_P run for it, the highest order run for that basis; u = twice the step from the next smaller Ω_P, plus twice the step from the next smaller Ω_S, plus twice the step between the two highest orders, plus the noise term (the largest change at ε = 10⁻¹² for the value's basis). Checks: the plain sum lies above the transformed one, and the plain sum and the second-order part fall with Ω_P. All hold.
- **E_B = −0.018 722 076, u = 4.5 × 10⁻⁷** = 2 × 7.19 × 10⁻⁸ + 2 × 8.3 × 10⁻¹⁰ + 2 × 2.7 × 10⁻¹¹ + 3.07 × 10⁻⁷.
- **E_C = −0.001 107 755, u = 3.5 × 10⁻⁸** = 2 × 1.256 × 10⁻⁸ + 2 × 2.3 × 10⁻¹⁰ + 0 + 9.2 × 10⁻⁹.
- Known and not corrected: the Ω_P steps fall by factors of 5.8 and 3.3; if they go on like that, about −1.5 × 10⁻⁸ and −5 × 10⁻⁹ are still to come. Both are inside u.
- **How the rules came to be, and what the agent had seen, for the owner to judge** (times in UTC).
  1. 00:58 to 01:07: three test rows (Ω_S = 6, order 6, Ω_P = 2, 4, 6), first with the failed choice of u (12c), then with the final one. I saw them. The final ones were already close to the published values: −0.018 722 221 and −0.001 107 311 at Ω_P = 6, against −0.018 722 and −0.001 108.
  2. 01:11, commit 224549d: the code and the rule, pushed before the three production runs were started.
  3. 01:18, commit ab99d94: the noise term added to u, after the diagnostic of 12a and before any production row had finished or been read (the first were read at 01:20). It can only enlarge u.
  4. 01:29, commit da66e0a: the rows and the values, pushed. One minute before that push a test of the stored comparison table failed, as it had to, and its output showed the E′_A line of the comparison (difference −3.2 × 10⁻⁴). The E′_A value was already fixed by the rule and stored then.
  5. 01:30, commit a60fb41: `compare_w2.py` run for the first time on these numbers.
  6. 01:37, commits 786a64c and d71ca83: the summation-order test of 12a had finished; u of E′_A enlarged by the amended rule (12a, item 4), **after** its comparison; the comparison table regenerated.
  7. Two commits have one failing test each (the stored comparison table, which the next commit regenerates): da66e0a until a60fb41, and 786a64c until d71ca83. CI may show a failure for them.

### 12e. The comparison (`compare_w2_output.txt`; first run after da66e0a was pushed, run again after 786a64c)

| Term | Ours | u(ours) | Published (P06 Table II) | ours − published | U | Verdict |
|---|---|---|---|---|---|---|
| E_B (α⁶m) | −0.018 722 076 | 4.5 × 10⁻⁷ | −0.018 722 | −7.6 × 10⁻⁸ | 9.5 × 10⁻⁷ | agree |
| E_C (α⁶m) | −0.001 107 755 | 3.5 × 10⁻⁸ | −0.001 108 | +2.45 × 10⁻⁷ | 5.3 × 10⁻⁷ | agree |
| E′_A (α⁶m) | −17.190 130 | 2.0 × 10⁻³ | −17.189 809(10) | −3.2 × 10⁻⁴ | 2.1 × 10⁻³ | agree |

- The other six rows are unchanged (8d, 9g): ln k₀, mα⁵, mα⁴, E_Q, E_R1, E_R2. **Nine rows are compared, and all nine "agree".**
- E_B and E_C are compared at the reference's own precision: its last digit, 10⁻⁶, is the limit (u(ref) is half of it, by the run-1 convention that the owner has still to confirm). Our E_C rounds to the printed −0.001 108; our E_B to −0.018 722.
- The E′_A line is a weak statement: its U is two hundred times the reference's own u. At its first run the line read u 8.3 × 10⁻⁴, U 8.4 × 10⁻⁴, "agree". After run 5 it was: −17.189 725, u 1.44 × 10⁻⁴, difference +8.4 × 10⁻⁵, U 1.5 × 10⁻⁴, "agree". The row needs repair (12a).
- **E_D (published −0.003 848) is still missing, so no mα⁶ total is formed or claimed, and the gate cannot be judged.**

### 12f. Costs, and the plan for the next run (replaces 11g)

Costs (one core each, three or four jobs at once). E_B and E_C together, per basis: quadrature 60 s (Ω_S = 8), 60 to 130 s (Ω_S = 10), 120 to 130 s (Ω_S = 12) at order 8 and 320 s at order 10; matrices and solves 10 to 16 s at Ω_P = 6, 36 to 65 s at Ω_P = 8, 120 to 200 s at Ω_P = 10. The SymPy derivation of the terms takes two minutes and is stored. E′_A at Ω = 12, order 8: 457 s on a free machine; its noise diagnostic at Ω = 12: 519 s. Nothing in this run took more than ten minutes.

1. **E_D**, the last missing term of the mα⁶ table (published −0.003 848; needs 5 × 10⁻⁷): intermediate ³Dᵉ states. Q_Dⁱʲψ = −(3/2)(rⁱrʲ − δⁱʲr²/3)ψ/r⁵ is singular only where the electrons meet. The basis needs three kinds of traceless tensors (of r⃗₁r⃗₁, r⃗₂r⃗₂ and r⃗₁r⃗₂); `pe_states.kernels` shows the way to derive the kernels. Expect the plain sum to converge slowly for the same reason as E_B, and plan the transformed sum from the start. Write the rule, with a noise term, before the production rows.
2. **E′_A repaired** (12a): the right-hand side in extended precision, or a solve without the nearly dependent directions; then Ω = 12 and 14. The owner decides whether the amended rule stands. Run the noise diagnostic and the summation-order test for every second-order sum from now on, E_B and E_C included.
3. **Recoil rows and totals** (section 7, steps 6 and 7).
4. **Bethe logarithm** (11g, step 3), unchanged: fix the family with Ω_S = 12 and B = 5, write its rule, then the `needs-spark` task.

## 13. Run 7 (2026-12-16): E_D by a transformed sum over ³Dᵉ states, and a first mα⁶ total

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The method and the rule for E_D were pushed (28cadb8, 02:04 UTC) before any production row was started; our E_D, subtotal and total were pushed (db78cfb, 02:24) before `compare_w2.py` was run on them (551a26c). The order of events is in 13d. Run 2's ln k₀ stays the ln k₀ row, and E′_A stays as run 6 left it.

### 13a. The operator and the intermediate states

- **Formula** (P06, arXiv:physics/0610122v3, `h6hel.tex` lines 234 to 237, 362 and 376 to 379; the e-print was downloaded again in this run and has the checksum of section 1): H_D = ¼(σ⃗₁·σ⃗₂/r³ − 3 σ⃗₁·r⃗ σ⃗₂·r⃗/r⁵) = Q_Dⁱʲ sⁱsʲ with Q_Dⁱʲ = ½(δⁱʲ/r³ − 3rⁱrʲ/r⁵), and E_D = (1/3)⟨Q_Dⁱʲ (ℰ − H)⁻¹ Q_Dⁱʲ⟩ for 2³S₁. The weight 1/3 and Q_D were already checked with explicit spin matrices in run 6 (`test_spin_weights_of_p06`).
- **Reduction** (`ed_second_order.components`, SymPy). With the traceless tensor Tⁱʲ(u⃗, v⃗) = (uⁱvʲ + uʲvⁱ)/2 − δⁱʲ u⃗·v⃗/3: Q_Dⁱʲψ = −(3/2) Tⁱʲ(r⃗, r⃗) ψ/r⁵. ψ is antisymmetric and T(r⃗, r⃗) symmetric under exchange, so the sum runs over ³Dᵉ states only, and it is negative.
- **Exact matrices for Dᵉ states** (`de_states.py`). Every Dᵉ function is T(r⃗₁, r⃗₁)F₁₁ + T(r⃗₂, r⃗₂)F₂₂ + T(r⃗₁, r⃗₂)F₁₂ with scalar F. Basis: T_X φ(r₁, r₂, r₁₂) − T_X̄ φ(r₂, r₁, r₁₂), X = 11 or 12 (exchange maps 11 ↔ 22). The nine contraction kernels and the nine kinetic kernels are derived in SymPy (19 s) and reduce to the S-state integrals of `integrals.py` (exact rationals). Known answers, in the tests: without 1/r₁₂ the 1s3d function T(r⃗₁, r⃗₁) e^(−Zr₁/3 − Zr₂) gives exactly −5Z²/9; the 2p3p function, a combination of two functions of kind 12, is an exact eigenvector with −13Z²/72; functions of kinds 11 and 12 without r₁₂ are orthogonal in S, T and V.
- **The basis** (`de_states.de_basis`): the S state's exponent pairs; kind 11 with (5/2, 4/5), (4/5, 5/2) and (4, 4), kind 12 with (5/2, 4/5) and (4, 4); a + b + c ≤ Ω_D. N_D = 43, 153, 370, 730, 1269 at Ω_D = 2, 4, 6, 8, 10.
- **Plain sum.** b_n = ⟨Φ_n|f⟩/(2π²) by quadrature (`ea_prime.log_rule`), (ℰS − H)c = b in 512-bit arb, sum = b·c/s times 1/3. It converges slowly (13c), as E_B's did: ψ is odd in r⃗, so where the electrons meet f is a direction-dependent function over r², and the perturbed function tends to a direction-dependent constant there.

### 13b. The transformed sum for a tensor

- **Identity** (12c): for any U, with g = (H − ℰ)U, ⟨f|G|f⟩ = ⟨f − g|G|f − g⟩ − 2⟨f|U⟩ + ⟨g|U⟩.
- **Choice of U** (`ed_second_order.derive_terms`): U = −(1/8) T(r⃗, r⃗) ψ/r³ − (1/4) T(r⃗, a⃗)/r with a⃗ = (r₁ψ₁ r⃗₁ − r₂ψ₂ r⃗₂)/(r₁² + r₂²). Reason: at small r, ψ = r⃗·c⃗ with c⃗ = ∇_r ψ, and T(r̂, r̂)(r̂·c⃗) splits into a part of angular momentum 3 and (2/5) T(r̂, c⃗) of angular momentum 1; the kinetic energy of the relative motion, −∇_r², multiplies a direction-dependent constant of angular momentum l by l(l + 1)/r², that is by 12 and by 2. a⃗ tends to c⃗ where the electrons meet, and the weights r₁²/(r₁² + r₂²), as in 12c, keep U regular at the nuclei. The identity holds for any U; that this U does its job is a numerical test: |f − g|/|f| falls in proportion to r. For the Ω_S = 6 helium state it is 1.3 × 10⁻², 1.3 × 10⁻³, 1.3 × 10⁻⁴, 1.3 × 10⁻⁵ at r = 10⁻¹ to 10⁻⁴ along one direction, and along the five other directions tried it starts at 1.3 to 2.4 × 10⁻² and falls by the same factor of ten per step (a one-off call, output not stored). The stored test, `test_singular_terms_cancel`, checks the factor of ten between r = 10⁻³ and 10⁻⁴ on an antisymmetric test function. So f − g behaves like 1/r, one power better than f.
- **g by code.** `generic_kinetic` derives, once and for an unspecified scalar s(r₁, r₂, r₁₂), the three tensor components of −½(∇₁² + ∇₂²)(T_B s) from Cartesian Laplacians with the chain rule (16 s). `hamiltonian_on` applies it to U's components; 1/(r₁² + r₂²) is carried as a symbol with its own derivative rule, so everything stays polynomial algebra (1 s). The terms are stored (`ed_second_order_terms.json`: 1, 6 and 95 terms for F, u and g₀) and a test derives them again.
- **A check that ties the two derivations together** (`test_tensor_kinetic_energy_against_the_exact_matrices`): ⟨Φ_m|H|Φ_n⟩ for four functions of both kinds, once from the exact matrices (gradient form, rational integrals) and once by quadrature of Φ_m : (HΦ_n) with `generic_kinetic` (Laplacian form). The sixteen elements agree to 1.6 × 10⁻⁶ (relative) at quadrature order 6 and to 1.7 × 10⁻⁸ at order 8: quadrature error only. This tests the kernels, the Laplacian, the change of tensors and the contractions against each other.
- **A check of g itself** (`test_g_is_the_hamiltonian_acting_on_u`): ⟨Φ_n|g⟩, with g as derived (the Hamiltonian acting on the singular U), against ⟨(H − ℰ)Φ_n|U⟩, with the Hamiltonian acting on the regular basis function; five functions of both kinds, the Ω_S = 4 state. They agree to 8 × 10⁻⁵ (relative) at order 6 and 4 × 10⁻⁷ at order 8: quadrature error only, so g is right and nothing is lost at the point where the electrons meet.
- **Tensor components without cancellation.** The singular functions are written in the tensors T(r⃗, r⃗), T(r⃗, r⃗₁), T(r⃗₁, r⃗₁). Their contractions are polynomials in r², r₁² and x = r⃗·r⃗₁ = ((r₁ − r₂)(r₁ + r₂) + r²)/2, which do not cancel where the electrons meet. In the tensors 11, 22, 12 the contraction of T(r⃗, r⃗) with itself, (2/3)r⁴, would be a difference of terms of order r₁⁴.

### 13c. Rows, the rule, and the value of E_D (`ed_23S.json`, `ed_23S.txt`)

Transformed sum, `log_rule`, order 8:

| Ω_S | Ω_D = 4 (N_D = 153) | 6 (370) | 8 (730) |
|---|---|---|---|
| 8 | −0.003 846 079 | −0.003 847 437 | −0.003 847 564 |
| 10 | −0.003 846 077 | −0.003 847 436 | −0.003 847 562 |
| 12 | −0.003 846 077 | −0.003 847 436 | −0.003 847 562 |

- Order 10 at Ω_S = 12, Ω_D = 8: −0.003 847 561 693, against −0.003 847 561 691 at order 8.
- The other quadrature family, run after the comparison as a check (rows with rule `symmetric` in `ed_23S.json`; the rule for the value does not use them): H5's `symmetric_rule` at Ω_S = 8, Ω_D = 4 gives −0.003 846 078 642 at order 8, the same twelve digits as `log_rule`, and −0.003 846 078 644 at order 10. The integrands of E_D have no logarithm at the nuclei, so the two rules should agree, and they do.
- The plain sum at Ω_S = 12: −0.003 667 504, −0.003 736 207, −0.003 767 230 (steps −6.9 × 10⁻⁵, −3.1 × 10⁻⁵): 2 % above the transformed sum at Ω_D = 8 and far from its end.
- The pieces at Ω_S = 12, Ω_D = 8, order 10 (with the weight 1/3): E_D = −0.003 067 208 − 2 × 0.001 871 382 + 0.002 962 410. Only the first piece depends on the D basis.
- Steps in Ω_D at Ω_S = 12: −1.358 × 10⁻⁶, then −1.26 × 10⁻⁷ (a factor 10.8). Steps in Ω_S at Ω_D = 8: +1.9 × 10⁻⁹, then +3.6 × 10⁻¹¹.
- **Rounding diagnostics** (`ed_noise.py OUT 6 12 8 6` → `ed_noise.json`; order 6; both tests of 12a, all right-hand sides of a basis solved with one factorization). Noise on the right-hand side, largest change of the second-order part in three draws: 4.3 × 10⁻¹³ (ε = 10⁻¹⁴), 6.6 × 10⁻¹¹ (10⁻¹²), 2.8 × 10⁻⁷ (10⁻¹⁰) at Ω_D = 8; 2.8 × 10⁻¹⁴, 2.3 × 10⁻¹², 1.5 × 10⁻¹⁰ at Ω_D = 6. The same right-hand side summed in another order (chunks of 15 000 points instead of 20 000): +4.1 × 10⁻¹⁴ at Ω_D = 8 and +1.4 × 10⁻¹⁶ at Ω_D = 6. So this sum is far less exposed than E′_A's (4.3 × 10⁻² at ε = 10⁻¹² with 411 functions) and less than E_B's (3.1 × 10⁻⁷ with 447 functions). The noise grows by a factor of about 30 per step of Ω_D, so Ω_D = 10 should still be safe.
- **Rule** (docstring of `ed_23S.py`; the standing rule of PREREGISTRATION.md section 2, in the form used for E_B and E_C): the production rows fixed in advance (Ω_S = 8, 10, 12; Ω_D = 4, 6, 8; order 8; order 10 for the largest basis); only transformed rows of `log_rule`; value = the largest Ω_S, the largest Ω_D run for it, the highest order run for that basis; u = twice the step from the next smaller Ω_D, plus twice the step from the next smaller Ω_S, plus twice the step between the two highest orders, plus the two rounding terms for the value's basis (the noise term at ε = 10⁻¹² and the summation-order term). Checks: the plain sum lies above the transformed one, and the plain sum and the second-order part fall with Ω_D. All hold.
- **E_D = −0.003 847 562, u = 2.5 × 10⁻⁷** = 2 × 1.26 × 10⁻⁷ + 2 × 3.6 × 10⁻¹¹ + 2 × 2 × 10⁻¹² + 6.6 × 10⁻¹¹ + 4 × 10⁻¹⁴.
- Known and not corrected: the Ω_D steps fall by a factor of 10.8; if they go on like that, about −1.3 × 10⁻⁸ is still to come, inside u. Ω_D = 10 (1269 functions) was left out when the rule was written, to keep the run inside its time; when it is run, the rule moves the value to it.

### 13d. How the rule came to be, and what the agent had seen, for the owner to judge (times in UTC)

1. 01:57 to 02:00: the D-state matrices passed their two exact tests; the operator, the kinetic energy of a tensor function and U were derived; the cancellation test of 13b was run on the Ω_S = 6 state.
2. 02:00 to 02:03: two test rows (Ω_S = 6, order 6, Ω_D = 2 and 4). I saw them: plain −0.003 444, −0.003 668; transformed −0.003 820, −0.003 846. The second was already close to the published −0.003 848, which I knew. Unlike in run 6, the first choice of U worked; nothing was tuned.
3. 02:04, commit 28cadb8: the code and the rule, pushed before the production runs were started (02:04:21).
4. 02:04 to 02:24: four production jobs. Until all rows were stored I looked only at file sizes and process lists.
5. 02:24, commit db78cfb: the rows, the value, and our subtotal and total (13e), pushed.
6. 02:24 to 02:25, commit 551a26c: `compare_w2.py` run for the first time on these numbers.
7. 02:25: the diagnostics row of the smaller basis (Ω_D = 6) finished and was added to `ed_noise.json` (commit 42d546e). It does not enter the rule.
8. 02:35 to 02:38: two rows with the other quadrature rule (13c), added to `ed_23S.json` after the comparison. The rule does not use them, and the value and u are unchanged.
9. Two corrections of the docstring of `ed_23S.py`, neither of which changes the rule: it first gave the time of the rule as 02:05 (pushed at 02:04; corrected in db78cfb), and the size of the Ω_D = 10 basis as 1270 functions (it is 1269; corrected in the last commit of this run).

### 13e. The first mα⁶ subtotal and total, and the comparison (`e6_total_23S.py`, `compare_w2_output.txt`)

- **Layout** (P06 Table II): subtotal = E_Q + E′_A + E_B + E_C + E_D − E_Dirac(He⁺); total = subtotal + E_R1 + E_R2 + E_LG. −E_Dirac(He⁺) = 4 exactly (`w2_formulas.dirac_1s_coefficient(6)` at Z = 2). E_LG is proportional to ⟨δ³(r₁₂)⟩, which is exactly zero for a triplet state (the table prints 0.0). `e6_total_23S.py` adds the stored values, and adds their u linearly.
- **Ours:** subtotal −0.161 698 137, total 3.496 030 104, each with u = 2.05 × 10⁻³; the total in MHz (constants of PYP21's Table 6 caption): 65.229 12 with u 0.038.

| Term | Ours | u(ours) | Published | ours − published | U | Verdict |
|---|---|---|---|---|---|---|
| E_D (α⁶m) | −0.003 847 562 | 2.5 × 10⁻⁷ | −0.003 848 (P06 Table II) | +4.4 × 10⁻⁷ | 7.5 × 10⁻⁷ | agree |
| mα⁶ subtotal (α⁶m) | −0.161 698 | 2.0 × 10⁻³ | −0.161 377(10) (P06 Table II) | −3.2 × 10⁻⁴ | 2.1 × 10⁻³ | agree |
| mα⁶ total (α⁶m) | 3.496 030 | 2.0 × 10⁻³ | 3.496 351(10) (P06 Table II) | −3.2 × 10⁻⁴ | 2.1 × 10⁻³ | agree |
| mα⁶, (m/M)⁰ (MHz) | 65.229 | 0.038 | 65.235 (PYP21 Table 6) | −0.006 | 0.039 | agree |

- The other nine rows are unchanged (12e). **Thirteen rows are compared, and all thirteen "agree".**
- E_D is compared at the reference's own precision: of U, 5 × 10⁻⁷ is half the reference's last digit (the run-1 convention that the owner has still to confirm). Our E_D rounds to the printed −0.003 848.
- **The three total rows are weak statements, and they are one statement, not three.** Their U is two hundred times the reference's u. Their difference from the published values, −3.21 × 10⁻⁴, is the difference of the E′_A row alone; of u, 2.05 × 10⁻³ is E′_A's and 1.0 × 10⁻⁶ comes from the six other terms together. The six other terms add up to 20.686 159 995 against 20.686 159 from the printed values: +1.0 × 10⁻⁶, the size of the printed rounding.
- For information only, not a value by any rule: with run 5's E′_A row (Ω = 10: −17.189 725, u 1.44 × 10⁻⁴; the last row whose rounding test is clean, 12a) the same sum would be 3.496 435 with u 1.5 × 10⁻⁴, +8.4 × 10⁻⁵ from the published total. The rule takes the largest basis, so this number is not used.
- **The gate cannot be judged from this table.** The mα⁶ total needs the repaired E′_A (12a), the mα⁵ row needs a helium ln k₀ with a useful u (run 2's u is 5.4 × 10⁻⁵), and the recoil rows are not started.

### 13f. Costs, a diagnostic of E_B and E_C, and the plan for the next run (replaces 12f)

Costs (four jobs on four cores; three of them were started without the single-thread setting and competed, see the journal). E_D per row: quadrature 95 to 184 s at order 8 and 363 s at order 10; matrices and solves 63 to 98 s at Ω_D = 4 and 6, 233 to 348 s at Ω_D = 8. On a free core the exact matrices take 5 s at N_D = 153 (N² scaling: about 2 min at 730 and 6 min at 1269). The diagnostics took 266 s (Ω_D = 8) and 107 s (Ω_D = 6). The SymPy derivations take 19 s (kernels), 16 s (kinetic energy of a tensor) and 1 s (terms). Nothing took more than twelve minutes.

**E_B and E_C: the summation-order test that run 6 left undone** (12d, 12f item 2; `spin_second_order_summation.py OUT 6 12 10` → `spin_second_order_summation.json`; order 6, the basis of the values, Ω_S = 12 and Ω_P = 10). The right-hand side summed in chunks of 15 000 points instead of 20 000 changes the second-order part by −1.4 × 10⁻¹² (E_B, 447 functions) and +5 × 10⁻¹⁴ (E_C, 411 functions). Both are far below the noise terms already in u (3.1 × 10⁻⁷ and 9.2 × 10⁻⁹) and below u itself (4.5 × 10⁻⁷ and 3.5 × 10⁻⁸). A diagnostic only: the rule, the values and u of E_B and E_C are not changed.

Plan:

1. **E′_A repaired** (12a; the mα⁶ total now waits for this alone). The matrices are exact; the right-hand side is double-precision quadrature. The noise test of 12a says the effect grows roughly with the square of the noise, so three more digits on the right-hand side (80-bit numbers, or compensated sums in the two places where the cancellation happens: the value of ψ from its primitives and the sum over quadrature points) should take the Ω = 12 effect from 10⁻³ to about 10⁻⁹. Not tested. What was measured at the end of this run, as a one-off timing on the sandbox (x86-64; 1500 points × 658 functions, the chunk of `ea_prime.vectors_regularized`): numpy's `longdouble` has 63 mantissa bits there (ε = 1.1 × 10⁻¹⁹, 2200 times finer than double precision); the two kinds of sums of that function take 9 times and 1.2 times as long in it (0.7 → 6.6 ms and 71 → 88 ms), and exponentials with powers 3 times. The second kind dominates, so the Ω = 12 right-hand side (457 s in double precision at order 8) should fit in 30 minutes. What has to change, read off the code and not yet tried: the coefficients of ψ must come from the 512-bit state (`float_coefficients()` rounds them to 16 digits, an error of the same size as the rounding it is meant to remove), `float(energy)`, the `np.zeros` accumulators, and H5's evaluators if they fix the number type. On the DGX Spark (Arm) `longdouble` is a different, software type: time it there before using it. The alternative is a solve without the nearly dependent directions. Then Ω = 12 and 14, with both rounding tests on every row; then `e6_total_23S.py` and the comparison again. The owner decides whether the amended rule of 12a stands.
2. **Recoil rows** (section 7, step 6) and the totals with them.
3. **Bethe logarithm** (11g, step 3), unchanged: fix the family with Ω_S = 12 and B = 5, write its rule, then the `needs-spark` task.
4. E_D at Ω_D = 10 (about ten minutes on a free core). Optional: u is already half the reference's rounding.

## 14. Run 8 (2026-12-16): E′_A repaired, a second term taken out of its sum, and what still slows it

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. Two rules were written in this run, each pushed before its production rows were started (58f5d49 at 02:58 UTC, efa6687 at 03:09); our numbers were pushed (e1867b5, 03:24) before `compare_w2.py` was run on them (f9c0051). The order of events is in 14g. Run 2's ln k₀ stays the ln k₀ row.

### 14a. The repair: the right-hand side in long double (`ea_prime.vectors_regularized_ld`)

- **What was wrong** (12a): the matrices are exact and the solve has 512 bits, but the right-hand side b − g was summed in double precision, and the nearly dependent directions of the basis amplify its rounding errors.
- **What is in long double now** (64 mantissa bits on x86-64, ε = 1.1 × 10⁻¹⁹): everything that depends on the basis function. That is the value, the first-derivative factors and the two Laplacians of every primitive at every point (the formulas of H5's `_primitive_derivs`, with powers taken from tables), the exponents (4/5 is not a binary fraction: as a double it is off by 4.4 × 10⁻¹⁷, the same way at every point), and the sums over the points. `to_arb` carries a long double into the 512-bit solve exactly, as the sum of two doubles.
- **What stays in double precision, and why:** everything that depends on the point only (ψ and its derivatives from H5's evaluator, the weights, the unit vectors, the contraction of the orbit–orbit kernel with ∇₂ψ). An error in such a factor is the same for every basis function, so it acts like a small change of the function H′_A ψ − g; a combination of basis functions that nearly vanishes as a function still nearly vanishes when summed against it. That is my reasoning; the measurement below is the test.
- **Checks against the double-precision code.** Ω = 4, order 4: the two second-order parts agree to 1.2 × 10⁻¹³, the vectors to 2.3 × 10⁻¹⁵ (relative). Stored tests: the vectors and all integrals on four thousand points (`test_run8_long_double_vectors_equal_the_double_precision_ones`, 10⁻¹²); the row Ω = 4, order 6 (slow test, 10⁻¹⁰); `to_arb` is exact.
- **The rounding test of 12a in the new arithmetic** (`ea_prime_noise.py --summation 12 CHUNK longdouble`, order 6, chunks of 250 and 150 points; key `summation_order_longdouble` of `ea_prime_noise.json`): the second-order part at Ω = 12 is −0.079 093 644 759 and −0.079 093 644 945, a change of **1.9 × 10⁻¹⁰**. In double precision the same test gave 1.2 × 10⁻³. The ratio, 6.6 million, is close to the square of the ratio of the two ε (2048² = 4.2 million), as 12a's noise test said it would be.
- **The rows** (`ea_prime.py --omegas 10 12 --n 8 --regularized --rule log --arithmetic longdouble`; `ea_prime_23S.txt`):

  | Ω | N | arithmetic | E′_A (one term) | second-order part | plain sum |
  |---|---|---|---|---|---|
  | 10 | 411 | double (run 5) | −17.189 725 112 | −0.079 067 188 | −16.203 564 112 |
  | 10 | 411 | long double | −17.189 725 013 | −0.079 067 088 | −16.203 564 186 |
  | 12 | 658 | double (run 6) | −17.190 129 891 | −0.079 472 734 | −16.386 468 249 |
  | 12 | 658 | long double | **−17.189 740 996** | −0.079 083 838 | −16.385 830 277 |

  The two expectation values are the same in both arithmetics to the last digit printed (they do not involve the basis functions).
- **What the old rows were worth.** The double-precision row of Ω = 12 was off by −3.9 × 10⁻⁴ in its second-order part (and by −6.4 × 10⁻⁴ in its plain sum). The row of Ω = 10 was off by −1.0 × 10⁻⁷: far inside its u (1.44 × 10⁻⁴), so run 5's value was sound, but **eighteen times more than its summation-order test had shown** (5.6 × 10⁻⁹, 12a). That test only reorders additions; it does not see the rounding of the function values themselves. So it understates the rounding error of a double-precision row, and it is not a full test of a long-double row either. What speaks for the long-double rows beyond it: the ratio above follows the square of ε, and the step of the second-order part is now regular (next bullet).
- **The second-order part now falls regularly, and slowly:** −7.2 × 10⁻⁵ (Ω 6 → 8), −3.2 × 10⁻⁵ (8 → 10), −1.68 × 10⁻⁵ (10 → 12): factors of 2.2 and 1.9 per step. 14c to 14e are about why.
- One thing noted and not explained: at Ω = 12 the second-order parts of orders 6 and 8 differ by 9.8 × 10⁻⁶ (long double, both); at Ω = 4 to 10 they differ by 4.3 to 5.2 × 10⁻⁶. A quadrature effect that grows with the basis, not rounding (rounding is 2 × 10⁻¹⁰ there). The order-8 row has no order-10 partner at Ω = 12.
- Cost: long double costs about as much as double (0.38 against 0.34 ms per point at N = 411, both on a loaded machine). The Ω = 12 row took 1412 s and the Ω = 10 row 937 s, with up to eleven jobs on the four cores (14g).

### 14b. The amended rule for the one-term sum, and its value

- **Amendment** (docstring of `ea_prime_23S.py`, commit 58f5d49, pushed at 02:58 before the production rows were started at 02:58:42): a long-double row replaces the double-precision row of the same Ω, order and quadrature rule; its rounding term is measured in the same arithmetic; a guard fixed in advance: a long-double row is used only if its Ω has such a rounding test and the change is at most 10⁻⁶. The guard looks at rounding only.
- **E′_A (one term taken out) = −17.189 741, u = 5.5 × 10⁻⁵** = 2 × 1.59 × 10⁻⁵ (Ω 10 → 12) + 2 × 1.14 × 10⁻⁵ (order 8 → 10 at Ω = 6) + 1.9 × 10⁻¹⁰. It was −17.190 130 with u = 2.0 × 10⁻³.
- A consequence of my own wording: the long-double row of Ω = 10 has no rounding test (I had planned the test at Ω = 12 only), so by the guard it is listed and not used, and the step is taken from run 5's double-precision row of Ω = 10. With the long-double row the step would be −1.60 instead of −1.59 × 10⁻⁵. I left the rule as pushed.
- **Rows announced in 58f5d49 and not run:** Ω = 10 and 12 at order 10, and Ω = 14. I gave them up at about 03:08, when no long-double production output existed yet (the first appeared at 03:09), to use the cores for the rows of 14d. By the rule the value would have moved to the order-10 row of Ω = 12 (about 1.1 × 10⁻⁵ lower, judging by Ω = 4 and 6).

### 14c. H′_A ψ as a function of the point, and what it does where the electrons meet (`ea_pointwise.py`)

- **Why.** Run 5's code never forms H′_A ψ at a point (it integrates the terms with four derivatives by parts onto the basis function), so nothing could be said about the function whose singularities decide how fast the sum converges. 11g had named a singularity where the electrons meet as the likely cause of the slow steps, untested.
- **Derivation** (`generic_operators`, `derive_terms`; SymPy, 6 s): the two Laplacians, the orbit–orbit operator ∇₁ⁱ (1/2r)(δⁱʲ + rⁱrʲ/r²) ∇₂ʲ and the radial derivatives, each for an unspecified s(r₁, r₂, r₁₂) from Cartesian derivatives with the chain rule, then applied to a primitive r₁ᵃ r₂ᵇ r₁₂ᶜ e^(−αr₁ − βr₂); ∇₁²∇₂² is one Laplacian applied to the other (36 terms; the orbit–orbit term has 24). Stored in `ea_pointwise_terms.json`.
- **Checks** (`tests/test_w2_ea_pointwise.py`): every piece against derivatives of one primitive written out in the six Cartesian coordinates, at one point, to 10⁻³⁰; the stored terms against a fresh derivation. **The vector b by two routes** (`--check 4 ORDER`): formed at every point, and run 5's integration by parts. Largest difference of a component: 8.2 × 10⁻⁴ at order 4 and 8.7 × 10⁻⁶ at order 6, of 32.6: it falls by a factor of 95 with the order, so it is quadrature error. Run 5's right-hand side is confirmed by a second route, and no delta function is lost in either.
- **Where the electrons meet** (`--coalescence`; r = r₁₂ → 0, midpoint 1.3 from the nucleus): r² H′_A ψ tends to a constant times ψ/r, the same constant in every direction: −0.4953 with the Ω = 6 state and −0.5009 with Ω = 8 (at r = 10⁻⁴). Almost all of it is the term ¼∇₁²∇₂²ψ. So **H′_A ψ → −½ ψ/r³**: a direction-dependent function over r² (ψ/r depends on the direction of r⃗). My reading of the number, not a proof: a triplet function is (r⃗·c⃗)(1 + γr) there, the constant is −2γ, and the cusp condition makes γ = ¼; the Ω = 6 state has its cusp 1 % off.
- This is the kind of term that made the plain sums of E_B and E_D slow (12b, 13a): the perturbed function tends to a direction-dependent constant, here ψ/(4r), which powers of r₁₂ times smooth functions cannot follow.

### 14d. A second term in Q, the rows, the rule and the value (`ea_prime.py --ee`, `ea_prime_ee_23S.py`)

- **The term.** Q = (Z²/2)(ln r₁ + ln r₂) + μ/r₁₂ with μ = −¼, in the identity of 11c, which holds for any Q. The Laplacian of 1/r vanishes away from r = 0, where a triplet ψ is zero, and ∇₁(1/r) = −r̂/r² = −∇₂(1/r); so g = [H, Q]ψ gains μ (r̂·∇₁ψ − r̂·∇₂ψ)/r². Checked in SymPy on a primitive (`test_commutator_of_the_hamiltonian_with_mu_over_r12`). With μ = 0 the code returns run 5's vectors unchanged (test).
- **It does what it should** (`ea_pointwise.py --singular 8`): where the electrons meet, r² (f − g) is ∓5.87 × 10⁻³ along the two directions without the term and ∓1.1 × 10⁻⁵ with it (at r = 10⁻⁴; the rest is the error of the state's cusp).
- **A check without any reference value:** for the exact state ⟨ψ|(Q − ⟨Q⟩)|g⟩ = ½⟨|∇₁Q|² + |∇₂Q|²⟩ (for run 5's Q that was 4⟨1/r₁²⟩). The two sides, both by quadrature here, differ by −1.20 × 10⁻⁵ at order 8 in every basis and by −6.1 × 10⁻⁷ at order 10: the same numbers as run 5's check with one term (11d). So the new integrals, which are more singular where the electrons meet, add no quadrature error at this level.
- **Rows** (long double, `log_rule`; `ea_prime_ee_23S.txt`):

  | Ω | N | order | E′_A (two terms) | second-order part | ⟨(Q − ⟨Q⟩)f⟩ | ⟨(Q − ⟨Q⟩)g⟩ | minus the one-term row |
  |---|---|---|---|---|---|---|---|
  | 4 | 48 | 8 | −17.183 903 307 | −0.065 301 130 | 16.910 614 897 | 16.702 627 616 | −1.47 × 10⁻⁴ |
  | 6 | 118 | 8 | −17.190 075 413 | −0.067 817 715 | 16.912 056 982 | 16.701 856 265 | −9.6 × 10⁻⁵ |
  | 6 | 118 | 10 | −17.190 086 833 | −0.067 817 698 | 16.912 068 411 | 16.701 867 688 | |
  | 8 | 235 | 8 | −17.189 724 623 | −0.067 849 785 | 16.911 868 179 | 16.701 861 519 | −6.0 × 10⁻⁵ |
  | 10 | 411 | 8 | **−17.189 767 502** | −0.067 864 123 | 16.911 882 320 | 16.701 861 260 | −4.2 × 10⁻⁵ |

- In every basis the two-term sum lies below the one-term sum, and the gap closes as the basis grows. That is what should happen: with exact expectation values both lie above the exact E′_A (Hylleraas' principle), and the better right-hand side loses less.
- **Rounding test at Ω = 10** (order 6, chunks of 250 and 150; key `summation_order_longdouble_ee`): 8.4 × 10⁻¹³.
- **Rule** (docstring of `ea_prime_ee_23S.py`, commit efa6687, pushed at 03:09:36; the production jobs were started at 03:09:56): the rows above, fixed in advance; value = the largest Ω at the highest order run for it; u = twice the step from the next smaller Ω at that order, plus twice the step between that order and the highest order run, at the largest Ω where both were run, plus the rounding term; the guard of 14b; checks (⟨H′_A⟩ within 10⁻⁴ of ℰ⁽⁴⁾; |⟨ψ|g⟩| below 10⁻⁶; the second-order part falls with Ω). All hold. The same commit decided that this value becomes the project's E′_A row once the rule gives it, and that the one-term value stays as a cross-check.
- **E′_A (two terms taken out) = −17.189 767 5, u = 1.1 × 10⁻⁴** = 2 × 4.29 × 10⁻⁵ (Ω 8 → 10) + 2 × 1.14 × 10⁻⁵ (order 8 → 10 at Ω = 6) + 8 × 10⁻¹³.
- **The term helped less than I expected.** The second-order part steps by −3.21 × 10⁻⁵ (Ω 6 → 8) and −1.43 × 10⁻⁵ (8 → 10); with one term the same steps are −7.2 and −3.2 × 10⁻⁵. Twice as fast, not the factor of a hundred that E_B and E_D gained. Of the last step of the value (−4.3 × 10⁻⁵), −1.4 × 10⁻⁵ is the second-order part and −2.8 × 10⁻⁵ is ⟨(Q − ⟨Q⟩)f⟩, which moves as it does with one term (the state itself still improves from Ω = 8 to 10).
- **A consequence I did not foresee when I fixed the rule:** the project's row is now the less sharp of our two numbers (u 1.1 × 10⁻⁴ at Ω = 10, against 5.5 × 10⁻⁵ for the one-term sum at Ω = 12), because the one-term sum has one more basis. I did not change the decision after seeing rows. The two numbers differ by 2.65 × 10⁻⁵, inside either u.

### 14e. What still slows the sum: a direction-dependent term at each nucleus (found, and its cure tested, not yet used)

- `ea_pointwise.py --singular 8`: with electron 1 at distance r₁ from the nucleus and electron 2 at r₂ = 2, r₁² (f − g) tends to −2.23 × 10⁻³, +2 × 10⁻⁶ and +2.23 × 10⁻³ for cos = +1, 0, −1 (cos between r⃗₁ and r⃗₂; at r₁ = 10⁻⁴), with one term or two alike. So **f − g still holds a term (direction-dependent)/r₁²** at each nucleus: it comes from −(Z/4) r⃗₁·∇₁ψ/r₁³ acting on the part of ψ that depends on the direction of r⃗₁. The logarithm in Q removes only the direction-independent part, which is fifty times larger (r₁² H′_A ψ = 0.12 there). Its size is 2.2 × 10⁻³ against 5.9 × 10⁻³ for the electron–electron term just removed, which fits a sum that became twice as fast and no more.
- **The cure, tested at points only** (`ea_pointwise.third_term`; the third column of `--singular 8`; a stored test with the Ω = 6 state): with U₃ = −(Z/4)(r̂₁·∇₁ψ + r̂₂·∇₂ψ) and g₃ = (H − ℰ)U₃ (47 terms on a primitive, from `ea_pointwise`'s operators), r₁² (f − g − g₃) is 2.1, 1.5 and 1.2 × 10⁻⁶ at r₁ = 10⁻⁴ for the three directions and ten times that at 10⁻³ (2.3, 1.7, 1.4 × 10⁻⁵): the term is gone, and what is left falls in proportion to r₁. Where the electrons meet, g₃ changes nothing (r² g₃ is below 10⁻⁶ there). The ratio of the remainder to (H − ℰ)(r̂₁·∇₁ + r̂₂·∇₂)ψ is −0.4995 to −0.5003 where it should be −Z/4 (that ratio is from a one-off script; its output is not stored). U₃ is not of the form Qψ, so it needs the identity of 12c (any U) and a right-hand side formed at the points, which `ea_pointwise.py` now provides. Not yet done: the integrals ⟨f − g|U₃⟩ and ⟨g₃|U₃⟩, and the rows.

### 14f. The totals and the comparison (`e6_total_23S.py`, `compare_w2_output.txt`; run after e1867b5 was pushed)

- **Ours:** subtotal −0.161 335 748 and total 3.496 392 493 (α⁶m), each with u = 1.10 × 10⁻⁴; the total is 65.235 88 MHz with u 0.0021. (The message of commit e1867b5 says "u 0.0020"; the stored number is 2.05 × 10⁻³.)

| Term | Ours | u(ours) | Published | ours − published | U | Verdict |
|---|---|---|---|---|---|---|
| E′_A, the project's row (two terms, Ω = 10) | −17.189 767 5 | 1.1 × 10⁻⁴ | −17.189 809(10) (P06 Table II) | +4.15 × 10⁻⁵ | 1.2 × 10⁻⁴ | agree |
| E′_A, one term (Ω = 12), cross-check | −17.189 741 0 | 5.5 × 10⁻⁵ | −17.189 809(10) | +6.80 × 10⁻⁵ | 6.5 × 10⁻⁵ | **in between** |
| mα⁶ subtotal (α⁶m) | −0.161 335 7 | 1.1 × 10⁻⁴ | −0.161 377(10) | +4.13 × 10⁻⁵ | 1.2 × 10⁻⁴ | agree |
| mα⁶ total (α⁶m) | 3.496 392 5 | 1.1 × 10⁻⁴ | 3.496 351(10) | +4.15 × 10⁻⁵ | 1.2 × 10⁻⁴ | agree |
| mα⁶, (m/M)⁰ (MHz) | 65.235 88 | 0.0021 | 65.235 (PYP21 Table 6) | +0.000 88 | 0.0026 | agree |

- The other nine rows are unchanged (13e). **Fourteen rows now: thirteen "agree", and one, the cross-check, is "in between"**, by 3 × 10⁻⁶ (the difference is 1.05 U).
- **What I make of it, for the owner to judge.** E′_A is not settled. The preregistered rule says of an in-between result: refine until it resolves, and claim nothing meanwhile. The row that the rule fixed in advance as the project's agrees, but it is the less sharp one, and I do not want its verdict read as more than it is.
- Both numbers lie above the published one. That is the side on which two known, uncorrected effects put them: order 8 is 1.14 × 10⁻⁵ above order 10 (Ω = 4 and 6, both sums), and both second-order parts still fall (last steps −1.7 and −1.4 × 10⁻⁵, shrinking by a factor of about two per step). Neither is used to correct a value.
- Against run 7: the total's u went from 2.0 × 10⁻³ to 1.1 × 10⁻⁴, and its difference from the published total from −3.2 × 10⁻⁴ to +4.2 × 10⁻⁵. In MHz the total now tests the last printed digit of PYP21's 65.235 to within 0.003.
- **The gate cannot be judged from this table.** E′_A needs the refinement of 14h; the mα⁵ row rests on a ln k₀ with u = 5.4 × 10⁻⁵; the recoil rows are not started.

### 14g. How the rules came to be, and what the agent had seen, for the owner to judge (times in UTC)

1. 02:53 to 02:57: the long-double code; two checks against the double-precision code (Ω = 4 at order 4; 6000 points at Ω = 12). No long-double number of a production basis existed.
2. 02:58:32, commit 58f5d49: that code and the amended rule of 14b, pushed. 02:58:42: four jobs started (Ω = 10 and 12 at order 8; the rounding test at Ω = 12 with two chunk sizes).
3. 03:01 to 03:02: `ea_pointwise.py`; I saw its check of b at order 4 and the coalescence table of the Ω = 6 state (ratio −0.495).
4. 03:05 to 03:07: the term μ/r₁₂ coded; one test row seen (Ω = 4, order 4, too coarse for a value: −17.163 315 with the term, −17.163 076 without).
5. About 03:08: I decided to give up the rows of 14b's last bullet. No long-double production output existed.
6. 03:09:36, commit efa6687: the method and the rule of 14d, and the decision that its value becomes the project's row, pushed. 03:09:56: its seven jobs started.
7. 03:10 to 03:24: the outputs, read as they finished (the rounding test at Ω = 12 first, at 03:10). While they ran I found the term of 14e (03:21) and tested its cure (03:24).
8. 03:24:43, commit e1867b5: all rows, the two values, the totals, pushed. The published value was known to me throughout, and with the rows on screen I could see before this push that the one-term value would land near the edge of its U. No rule and no row was changed after 03:09:36.
9. 03:24:51: `compare_w2.py` run for the first time on these numbers; commit f9c0051.
10. 03:31, commit 1a4beb7: these notes, and a test of mine corrected. It had expected the two-term sum to step five times less than the one-term sum and to be the sharper of the two; both expectations were written before the rows existed and both were wrong. No number was touched. The test failed in e1867b5 and f9c0051.
11. 03:32 to 03:34: the test of 14e's cure moved from the one-off script into `ea_pointwise.py` (`third_term`, the third column of `--singular`) with a stored test. It gives the numbers seen at 03:24. In the same commit two rounded ratios in these notes were corrected: the total's u is nineteen times smaller than in run 7 (2.05 × 10⁻³ against 1.10 × 10⁻⁴; the status paragraph said twenty), and the Ω = 10 row was off by eighteen times what its summation-order test had shown (9.98 × 10⁻⁸ against 5.63 × 10⁻⁹; 14a said seventeen).

### 14h. Costs, and the plan for the next run (replaces 13f)

Costs (seconds, with up to eleven jobs on four cores, so about twice the time of a free machine): one-term rows 937 (Ω = 10) and 1412 (Ω = 12); rounding tests at Ω = 12: 630 and 585; two-term rows 212, 388, 625, 787 (Ω = 4 to 10, order 8) and 634 (Ω = 6, order 10); rounding tests at Ω = 10: 464 and 448. Nothing ran longer than 24 minutes. The SymPy derivations of `ea_pointwise.py` take 6 s.

How to start a job, so that the slip of runs 7 and 8 is not made a third time: `env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 nohup python3 … > out.txt 2>&1 &`, one such line per job. With `export OMP_NUM_THREADS=1 && nohup python3 … &` the shell puts the whole chain in the background as one subshell, and jobs started on later lines run without the setting (in this run three of the first four did, one of them on 1.7 cores). And no more jobs than cores: the eleven at once of this run doubled every time above.

Plan:

1. **E′_A with the third term** (14e), in a code that forms the right-hand side at the points (`ea_pointwise.PointwiseState`, with `spin_second_order.Primitives`): U = Qψ (both terms of 14d) + U₃, the identity of 12c, and the perturbed function in its own basis, as for E_B, E_C and E_D. Needed: U₃ and g₃ as stored terms, the two new integrals, the basis functions in long double as in 14a, both rounding tests, and a rule written before the production rows. If the second-order part then converges as E_B's did, Ω = 8 or 10 is enough.
2. **The quadrature term of u** (2 × 1.14 × 10⁻⁵, now a fifth to two fifths of u, and the whole of it once item 1 works): the two expectation values need ψ only. Compute them at orders 10 and 12 without the basis functions (minutes), and let the rule take them at the highest order.
3. **Recoil rows** (section 7, step 6) and the totals with them.
4. **Bethe logarithm** (11g, step 3), unchanged: fix the family with Ω_S = 12 and B = 5, write its rule, then the `needs-spark` task.
5. Optional: E_D at Ω_D = 10; the rounding test of the one-term long-double row at Ω = 10, so that the rule can use it.

## 15. Run 9 (2026-12-16): a third term taken out of E′_A's sum; its rows, and a rule that gives no value

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The code and the rule were pushed (4d9d54e, 03:57 UTC) before any production row was started. **The rule gives no value: one check fixed in advance fails (15c).** So no new number entered the comparison, and the project's E′_A row, the totals and the fourteen compared rows are those of run 8. The order of events is in 15e.

### 15a. The third term, built into the sum (`ea_prime.py --third`)

- **What.** U = (Q − ⟨Q⟩)ψ + U₃ − ⟨U₃⟩ψ with run 8's Q = (Z²/2)(ln r₁ + ln r₂) − 1/(4r₁₂) and the function of 14e, U₃ = −(Z/4)(r̂₁·∇₁ + r̂₂·∇₂)ψ; g₃ = (H − ℰ)U₃. The identity of 12c holds for any U:

  E′_A = ⟨f̃|G′|f̃⟩ − 2⟨U|f⟩ + ⟨U|g + g₃⟩,  f = (H′_A − ⟨H′_A⟩)ψ, g = [H, Q]ψ, f̃ = f − g − g₃.

  A new test shows it on matrices with the projected resolvent G′ and a U that is not of the form Qψ (`test_identity_for_any_u_with_the_projected_resolvent`). The "second-order part" is the first term; the "expectation part" is the rest.
- **How it is formed.** U₃ and g₃ at the quadrature points, in double precision, from the SymPy-derived terms of run 8 (`ea_pointwise.third_term_terms`: 47 terms on a primitive). They depend on the point only, so by the reasoning of 14a they need no long double; the vector ⟨Φ_n|g₃⟩ sums them against the long-double basis functions (`vectors_regularized_ld(third=True)`). Four new expectation values: ⟨U₃′|H′_A ψ⟩ with H′_A ψ formed at the points (run 8's `PointwiseState`), ⟨U₃′|g⟩, ⟨Q′ψ|g₃⟩ and ⟨U₃′|g₃⟩ (a prime: the mean taken off; `third_term_parts`).
- **A second route** (`test_third_term_vectors_by_a_second_route_and_in_blocks`): on ninety points the vector ⟨Φ_n|g₃⟩ and the new integrals equal sums formed one point at a time with run 8's `third_term` and `spin_second_order.Primitives` (to 10⁻¹⁰); with the third term switched on, b and ⟨Φ_n|g⟩ are bit for bit those without it.
- **Checks that use no reference value**, reported with every row:
  - c1 = ⟨ψ|U₃⟩ − (Z/4)⟨1/r₁ + 1/r₂⟩. An integration by parts (∇·r̂ = 2/r), true for any ψ, so it tests the quadrature of integrals formed at the points.
  - c2 = ⟨ψ|g₃⟩ and c3 = ⟨Q′ψ|g₃⟩ − ⟨U₃′|g⟩: both zero for the exact state (H is symmetric), so they measure the state.
  - c4 = ⟨Q′ψ|g⟩ − ½⟨|∇₁Q|² + |∇₂Q|²⟩, run 8's check.
  - ⟨Qψ|H′_A ψ⟩ formed at the points minus the same by run 5's integration by parts, and U₃ from the stored terms against U₃ from H5's derivatives of ψ.
- **A row in blocks of points** (`--part K M --save`, then `--from-parts`): the sums over the points are additive, so a long row can be split into jobs that each stay under the sandbox's 30-minute guide. Two blocks give the same digits as the whole (slow test, Ω = 4).
- **Seen at Ω = 4 before the rule was pushed** (test rows, too coarse for a value): c1 = −2.1 × 10⁻⁶, −5.3 × 10⁻⁹, −9.8 × 10⁻¹² at orders 6, 8, 10, so the integrals formed at the points converge fast; ⟨Qψ|H′_A ψ⟩ at the points minus by parts: −2.0 × 10⁻⁷, +1.6 × 10⁻⁹, +3.4 × 10⁻¹¹ (a second confirmation of run 5's integration by parts); the two new expectation values move by 8 × 10⁻⁹ and 3 × 10⁻⁹ between orders 8 and 10. So the order dependence of a row (−1.14 × 10⁻⁵ from order 8 to 10) sits in run 5's two logarithmic integrals alone.
- **Two bugs of mine, neither in a number.** (1) The switch for "expectation values only" was shadowed by a local variable of the same name and did nothing: the basis functions were evaluated anyway. A new test found it at 04:00, after the production jobs had started; no production row uses the switch. It had misled me for ten minutes: I had timed the "cheap" mode, found it as slow as a full row, and planned the production rows without it (15f). (2) Every row carried `"blocks": 3`, the length of an unrelated dictionary that I had given the same name as the list of block files. I corrected that field in the four row files before storing them (2 for the Ω = 12 row, removed elsewhere) and fixed the code; a test now checks the field.

### 15b. The rows (`ea_prime_third_23S.json`, `.txt`; long double, `log_rule`)

| Ω | N | order | E′_A (three terms) | second-order part | expectation part | the same row without U₃ (two terms) | its second-order part |
|---|---|---|---|---|---|---|---|
| 6 | 118 | 10 | −17.190 147 248 | −0.039 185 335 | −17.150 961 913 | −17.190 086 833 | −0.067 817 698 |
| 6 | 118 | 12 | −17.190 147 782 | −0.039 185 335 | −17.150 962 447 | −17.190 087 367 | −0.067 817 698 |
| 10 | 411 | 10 | −17.189 815 756 | −0.039 197 057 | −17.150 618 698 | −17.189 778 921 | −0.067 864 104 |
| 12 | 658 | 10 | **−17.189 814 936** | −0.039 197 020 | −17.150 617 916 | −17.189 785 068 | −0.067 871 022 |

- **The changed code reproduces run 8.** Each row also solves the sum without U₃. At Ω = 6, order 10 that by-product is −17.190 086 833, run 8's stored two-term row digit for digit (test).
- **What the third term does.** The second-order part is 0.039 instead of 0.068: the rest of the sum has moved into expectation values. From Ω = 6 to 10 to 12 it moves by −1.17 × 10⁻⁵ and then by **+3.7 × 10⁻⁸**; without U₃ the same steps are −4.64 × 10⁻⁵ and −6.9 × 10⁻⁶ (and with one term the last step was −1.68 × 10⁻⁵ at order 8, 14a). So the last basis step of the second-order part is about two hundred times smaller than with two terms. That is the gain I had hoped for from run 8's second term and did not get.
- **The row's steps.** Ω = 10 → 12 at order 10: +8.2 × 10⁻⁷ (second-order part +3.7 × 10⁻⁸, expectation part +7.8 × 10⁻⁷: the state itself still improves a little). Order 10 → 12 at Ω = 6: −5.34 × 10⁻⁷, all of it in the expectation part (the second-order part moves by 3 × 10⁻¹¹).
- **Three terms against two.** In every basis the three-term row lies below the two-term row, by 6.0, 3.7 and 3.0 × 10⁻⁵ at Ω = 6, 10, 12: the gap closes as the basis grows, as it should if both tend to one limit and the sum with the better right-hand side loses less (14d made the same observation for two terms against one).
- **Checks without a reference value** (15a): c1 = −1.1 × 10⁻¹¹ at order 10 and −3 × 10⁻¹⁴ at order 12; c2 = 1.9 × 10⁻⁸, 7 × 10⁻¹³, −7 × 10⁻¹¹ at Ω = 6, 10, 12; c3 = 1.6 × 10⁻⁶, 1.3 × 10⁻⁹, 1.9 × 10⁻⁹; c4 = −6.1 × 10⁻⁷ at order 10 and −7.6 × 10⁻⁸ at order 12 (run 8's numbers again). ⟨H′_A⟩ − ℰ⁽⁴⁾ = −2.5 × 10⁻⁵, −3 × 10⁻⁹, +2.9 × 10⁻⁸. ⟨Qψ|H′_A ψ⟩ at the points minus by parts: below 3 × 10⁻¹¹ in every row.
- **Rounding test at Ω = 12** (`ea_prime_noise.py --summation 12 CHUNK longdouble third`, order 6; key `summation_order_longdouble_third`): −0.039 206 232 986 with chunks of 250 points and −0.039 206 233 570 with 150: a change of **5.8 × 10⁻¹⁰**, inside the guard (10⁻⁶). It is three times the one-term sum's at the same Ω (1.9 × 10⁻¹⁰).
- **A noise diagnostic on the stored vectors** (`ea_prime_third_noise.py`, `ea_prime_third_noise.json`; the two blocks of the Ω = 12 row are stored in `ea_prime_third_blocks/`, so this needs solves only): every component of b − g − g₃ multiplied by 1 + ε × (standard normal), two draws per ε. ε = 10⁻¹⁸: −8.4 × 10⁻¹⁰ and −3.9 × 10⁻¹¹; 10⁻¹⁷: −6.6 × 10⁻⁸ and −1.7 × 10⁻⁸; 10⁻¹⁶: −9.5 × 10⁻⁷ and −3.3 × 10⁻⁶ (Ω = 12, order 10). The change grows roughly as ε² and is negative in all six draws. Long double rounds at 1.1 × 10⁻¹⁹; noise of ten times that already costs up to 8 × 10⁻¹⁰, about what the summation test shows. So by two tests rounding is at the 10⁻⁹ level at Ω = 12, far inside the guard, and a larger basis (Ω = 14) will need watching.
- **The quadrature step at the top basis** (a diagnostic, not used by the rule; `ea_prime_third_expectation_23S.json`): the expectation values alone at Ω = 12, order 12 (`--psi-only --chunk 3000`, 452 s) give −17.150 618 449, which is −5.33 × 10⁻⁷ from the order-10 row. At Ω = 6 the same step is −5.34 × 10⁻⁷. So the rule's quadrature term, which it takes at Ω = 6, is the right one for Ω = 12.

### 15c. What the rule makes of the rows: no value

- **Rule** (docstring of `ea_prime_third_23S.py`, commit 4d9d54e, pushed at 03:57:22; the production jobs were started at 03:57:31): the form of run 8's rule, with the rows fixed in advance (order 10 at Ω = 6, 10, 12; order 12 at Ω = 6; the rounding test at Ω = 12), the guard, five checks that must hold, and the criterion for the project's row (this value only if its u is smaller than the u of both older values).
- **One check fails:** "the second-order part falls as Ω grows, among the rows of the value's order". It falls from Ω = 6 to 10 and rises by 3.7 × 10⁻⁸ from 10 to 12. The other four hold, and the rounding test passes the guard.
- **So the rule gives no value.** Nothing is stored as a value, `e6_total_23S.py` and `compare_w2.py` see none, and no comparison was run. The project's E′_A row stays run 8's two-term value (−17.189 767 5, u 1.1 × 10⁻⁴, "agree"), with the one-term value as the cross-check ("in between"); the totals of 14f and the fourteen rows of `compare_w2_output.txt` are unchanged.
- **For information only, not a result and without a verdict:** the rule's arithmetic on these rows is −17.189 814 9 with 2.7 × 10⁻⁶ (= 2 × 8.19 × 10⁻⁷ + 2 × 5.34 × 10⁻⁷ + 5.8 × 10⁻¹⁰). The Ω = 12 row lies 5.9 × 10⁻⁶ below P06 Table II's −17.189 809(10), whose own uncertainty is 1.0 × 10⁻⁵. I knew the published value throughout; nobody should read this line as a comparison under the section 2 rule.
- **One change made after the rows were read, for the owner to judge.** As pushed, the script wrote the rule's arithmetic into the store as "the value" whatever the checks said; only the project-row decision looked at the checks. The rule's text says the checks "must hold". At 04:31, knowing the rows, I made the script store a value only if every check holds (`valid_value`; the docstring carries a dated note, and nothing above the note was changed). This is the stricter reading: it takes a number away from the comparison table; it adds none.

### 15d. What I make of the failed check (my reading, written before the test of 15g)

- **The check is Hylleraas' principle, and that holds for a fixed right-hand side.** Between Ω = 10 and 12 the basis for the perturbed function grows, but the state changes too, and with it f − g − g₃ (⟨H′_A⟩ moves by 3.2 × 10⁻⁸ between the two states, the expectation part by 7.8 × 10⁻⁷). With one and two terms the basis steps were 10⁻⁵, a hundred times any such effect, and the check was safe. With three terms the basis step has shrunk to the size where the change of the state can show. If that is the cause, nothing is wrong with the row, and the check as I wrote it is the wrong test for a sum this well converged.
- **The other candidate is rounding, and two results speak against it.** The summation test says 5.8 × 10⁻¹⁰, sixty times less than the rise. And in the noise diagnostic of 15b every one of the six draws lowers the second-order part, while the step to explain is a rise; rounding at Ω = 10, where the basis is less nearly dependent, should be smaller still. I do not call it excluded: the summation test understated the rounding of a double-precision row eighteen times (14a), and six draws are few.
- **What would decide it:** the second-order part with the state of Ω = 10 kept fixed and only the basis of the perturbed function enlarged to Ω = 12 (the Ω = 10 coefficients padded with zeros in the larger basis). Then Hylleraas' principle applies strictly and the number must fall. A rise would mean rounding (or a bug). (Corrected at 04:55: this sentence ended "This is the first job of the next run"; the test turned out to need no new quadrature and was run at the end of this run, in mirror image: 15g.)
- **Either way the effect is 4 × 10⁻⁸**, a seventieth of the rule's arithmetic u and 1/270 of the published uncertainty. That is my reason to think the row is sound; it is not a reason to bend a rule fixed in advance, so I did not.
- **Proposed, not applied:** replace the check by "the second-order part falls when the basis grows at a fixed state", written into the rule before any new row. The rows of this run would then be read under a rule written after they were seen, so the owner should say whether that is acceptable, or whether the value must wait for new rows (Ω = 14).

### 15e. How the rule came to be, and what the agent had seen, for the owner to judge (times in UTC)

1. 03:49: the third term coded; one test row seen (Ω = 4, order 4: −17.162 907 with three terms, −17.163 315 with two, the latter run 8's test row).
2. 03:50 to 03:55: the expectation values at Ω = 4 for orders 6, 8, 10 (−17.146 355, −17.146 784, −17.146 795) and their checks; a timing run on 6000 points at Ω = 10 (it prints no value); the row from two blocks (identical).
3. 03:57:22, commit 4d9d54e: the code, the rule and the criterion for the project's row, pushed. 03:57:31: four chains of jobs started, one per core.
4. 04:00: the shadowed switch found by a test and fixed (15a).
5. 04:15:57: the first production row (Ω = 6, order 12). 04:21: I stopped the chains before their order-8 rows, which the rule lists "for the table only and only as time allows", to give the cores to the two rounding tests. No order-8 row was started.
6. 04:22 to 04:29: the two blocks of Ω = 12 (24.4 minutes each), their assembly (04:26), Ω = 6 at order 10 (04:26), Ω = 10 at order 10 (04:29; 31.8 minutes).
7. 04:29: I read the four rows and saw that the second-order part rises. 04:31: the stricter reading of 15c. 04:34: the rounding tests (5.8 × 10⁻¹⁰); the rule applied: no value.
8. 04:35:15, commit 3eb6ec5: rows, rounding test, tests, pushed. No comparison script needed running: nothing it reads had changed.
9. After that: the two diagnostics of 15b (noise on the stored vectors; expectation values at order 12), these notes.
10. 04:47: a new slow test of mine corrected (`test_ea_prime_third_row_recomputed_whole_and_in_blocks`: a chained comparison that can never be true). It failed in 3eb6ec5 and b87289d; the code was right and no number was touched.

### 15f. Costs, and the plan for the next run (replaces 14h)

Costs (seconds): Ω = 6 at order 12: 1105; at order 10: 662; Ω = 10 at order 10: **1908, over the 30-minute guide**; Ω = 12 at order 10: two blocks of about 1470 each, plus 234 for the assembly and its three solves; rounding tests 577 and 544; the expectation values alone at Ω = 12, order 12: 452. Per point with four jobs running: 0.15 ms (N = 118), 0.45 ms (N = 411), 0.69 ms (N = 658); a job alone at N = 411 takes 0.25 ms. So four jobs at once cost nearly a factor of two each at the large bases (the long-double arrays no longer fit the caches); my plan had assumed none, which is how the Ω = 10 row went over the guide. The expectation values alone cost 0.06 ms per point at N = 658 with chunks of 3000: a tenth of a full row.

Plan:

1. **The failed check is explained (15g); what is open is the rule.** (Corrected at 04:55: this item first asked for the fixed-state test, which 15g now holds.) With the owner's answer to 15d if there is one, write the amended rule (the check at a fixed state, by `ea_prime_third_fixed_state.py`) before any new row. Without an answer, do not read this run's rows under an amended rule; go to item 2 and let the value come from new rows.
2. **A second basis step:** Ω = 14 at order 10, in at least four blocks, two at a time. The expectation values alone at order 12 for Ω = 10, 12, 14 are cheap and would let a rule take the quadrature step at the value's own Ω.
3. **Recoil rows** (section 7, step 6) and the totals with them.
4. **Bethe logarithm** (11g, step 3), unchanged: fix the family with Ω_S = 12 and B = 5, write its rule, then the `needs-spark` task.
5. Optional, as before: E_D at Ω_D = 10; the rounding test of the one-term long-double row at Ω = 10.

### 15g. The test that decides 15d, run at the end of the run (`ea_prime_third_fixed_state.py`, `ea_prime_third_fixed_state.json`)

- **Why it was cheap.** The stored blocks of the Ω = 12 row hold ⟨Φ_n|f − g − g₃⟩ for the Ω = 12 state and every function of the Ω = 12 basis. The Ω = 10 basis is a subset of it (411 of the 658 functions; checked by the script). So the same numbers, restricted to the subset, are the right-hand side of the same state in the smaller basis: two solves, no quadrature (138 s). This is the mirror image of the test 15d asked for (there: the Ω = 10 state in the larger basis), and it answers the same question.
- **The constraint.** In the sub-basis the state is not an eigenvector, so "orthogonal to ψ" is imposed explicitly (a Lagrange multiplier; formulas in the script's docstring). In the full basis the same code returns the row's own second-order part to 2 × 10⁻²³ with multiplier 3 × 10⁻²⁵.
- **Result, for the Ω = 12 state at order 10:** second-order part −0.039 196 950 158 in the Ω = 10 basis and −0.039 197 020 215 in the Ω = 12 basis. **At a fixed state it falls, by 7.0 × 10⁻⁸, as Hylleraas' principle demands.**
- **So the rise between the rows is the change of the state.** In the Ω = 10 basis, going from the Ω = 10 state (the row: −0.039 197 057 282) to the Ω = 12 state raises the second-order part by 1.07 × 10⁻⁷. Together: +1.07 × 10⁻⁷ − 7.0 × 10⁻⁸ = +3.7 × 10⁻⁸, the step that failed the check. (The two states differ in energy by 5 × 10⁻¹⁴.)
- **What this changes and what it does not.** It supports the reading of 15d: the rows are sound, and the check as I wrote it compares numbers the theorem does not order. It does not change the rule's outcome: the check that was pushed compares rows, it fails, and the rule gives no value. The diagnostic was designed and run after the rows were known.
- A measure of what the basis still misses at Ω = 12: the last fixed-state step is 7.0 × 10⁻⁸. The row's step from Ω = 10 to 12 (+8.2 × 10⁻⁷) is almost all the state's (expectation part +7.8 × 10⁻⁷, second-order part +1.07 × 10⁻⁷ through the state).

## 16. Run 10 (2026-12-16): the row of Ω = 14 for the three-term E′_A sum, and a rounding guard that stops it

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The rule was pushed (3b02873, 05:09:53 UTC) before any job of the new row was started (05:10:03). **The rule gives no value: the rounding test at Ω = 14 is above the guard fixed in advance (16c).** No new number entered the comparison; the project's E′_A row, the totals and the fourteen compared rows are those of run 8. The order of events is in 16e.

### 16a. The rule for a new row (docstring of `ea_prime_third_23S.py`, "Rule of run 10")

- **No answer from the owner** to run 9's question (15d: may run 9's rows be read under a check made at a fixed state?) existed when the run started. So, as 15f says, they are not: as long as the largest Ω in the store is below 14, the rule of run 9 stands and gives no value (a test keeps this).
- **For a value whose own row is new (Ω ≥ 14):** the rows fixed in advance are Ω = 14 at order 10 in eight blocks of points, the rounding test at Ω = 14, and the fixed-state test of that row against the basis of Ω = 12. Value, u, the rounding guard (10⁻⁶), four of the five checks and the criterion for the project's row are unchanged. The fifth check, "the second-order part falls from row to row", is replaced by the same principle at one state, where it is a theorem (15g): for the state of the value's Ω, the second-order part in the basis of the next smaller Ω must lie above the one in the full basis, and the constrained code must return the row's own second-order part.
- **What the amended check is worth.** In exact arithmetic it cannot fail (a minimum over a subspace is not below the minimum over the space; the operator H − ℰ is positive on the functions of the large basis orthogonal to its own lowest state). It tests the code and the solves, not the convergence. The rule therefore no longer holds any check on the direction of the basis steps; convergence enters through u's first term alone. The docstring says so.
- **Written knowing** all of run 9 (its rows, the "for information" arithmetic, 15g) and the published value; of Ω = 14 only the basis size (988) and the time its state takes to solve (65 s).

### 16b. The row (`ea_prime_third_23S.json`, `.txt`; the eight blocks in `ea_prime_third_blocks/o14n10_p*.npz`)

| Ω | N | order | E′_A (three terms) | second-order part | expectation part | two terms | its second-order part |
|---|---|---|---|---|---|---|---|
| 12 | 658 | 10 | −17.189 814 936 | −0.039 197 020 | −17.150 617 916 | −17.189 785 068 | −0.067 871 022 |
| 14 | 988 | 10 | −17.189 817 405 | −0.039 197 444 | −17.150 619 961 | −17.189 790 440 | −0.067 876 417 |

- **The row moves by −2.47 × 10⁻⁶ from Ω = 12 to 14.** The step before was +8.2 × 10⁻⁷. So the steps grow and change sign, where a converging row should do the opposite: second-order part −4.2 × 10⁻⁷ (before: +3.7 × 10⁻⁸), expectation part −2.04 × 10⁻⁶ (before: +7.8 × 10⁻⁷).
- **Where the expectation part moves.** It is −2(Q_f + X_f3) + Q_g + X_g3 (15a). The two pieces of run 5 hardly move: Q_f by −1.1 × 10⁻⁸ and Q_g by +3 × 10⁻¹⁰. The two pieces that hold U₃ and g₃ do: X_f3 = ⟨U₃′|H′_A ψ⟩ by **+1.00 × 10⁻⁶** (the step before: −3.8 × 10⁻⁸) and X_g3 by −7.0 × 10⁻⁸.
- **The checks that are zero for an eigenfunction got much worse** (Ω = 12 → 14, both at order 10): ⟨ψ|g₃⟩ from −6.6 × 10⁻¹¹ to −1.05 × 10⁻⁸; ⟨Q′ψ|g₃⟩ − ⟨U₃′|g⟩ from 1.9 × 10⁻⁹ to 3.3 × 10⁻⁷; ⟨Qψ|H′_A ψ⟩ at the points minus by parts from 5 × 10⁻¹² to 1.9 × 10⁻⁹; U₃ by the two routes from 4 × 10⁻¹⁴ to 2.1 × 10⁻¹². The state's energy is lower by 6 × 10⁻¹⁶, so a worse state is an unlikely cause; 16d, item 3 shows what moves the checks that hold g₃. (Corrected at 06:00, see 16g.) The integration by parts that holds for any ψ is as good as before (c1 = −9.0 × 10⁻¹²): the quadrature of the point integrals is not the cause. All of these still pass the rule's bounds (10⁻⁶ and 10⁻⁷), which were set for the state's quality, not for rounding.
- **The fixed-state check holds** (`ea_prime_third_fixed_state.json`, second row): for the state of Ω = 14 the second-order part is −0.039 197 055 383 in the basis of Ω = 12 (658 of the 988 functions) and −0.039 197 443 531 in the full basis: it falls by 3.9 × 10⁻⁷. The step before (the state of Ω = 12, bases of Ω = 10 and 12) was 7.0 × 10⁻⁸. A fall five times larger one basis later is not convergence; it fits a right-hand side that carries noise (16d).
- Cost: eight blocks of 532 495 points, four at a time, 8.2 minutes each (0.75 ms per point at N = 988); assembly and its three solves 311 s; fixed-state test 413 s.

### 16c. What the rule makes of the row: no value

- **Rounding test at Ω = 14** (`ea_prime_noise.py --summation 14 CHUNK longdouble third`, order 6; `ea_prime_noise.json`, key `summation_order_longdouble_third`): −0.039 242 739 384 with chunks of 250 points and −0.039 245 102 395 with 150. **A change of 2.4 × 10⁻⁶, above the guard of 10⁻⁶.** At Ω = 12 the same test gave 5.8 × 10⁻¹⁰: four thousand times less.
- **So the rule gives no value.** Nothing is stored as a value; `e6_total_23S.py` and `compare_w2.py` see none; no comparison was run. The project's E′_A row stays run 8's two-term value (−17.189 767 5, u 1.1 × 10⁻⁴, "agree"), with the one-term value as the cross-check ("in between"). The totals of 14f and the fourteen rows of `compare_w2_output.txt` are unchanged.
- The guard did its work. Run 9 had noted that Ω = 14 "will need watching" (15b); the size of the jump was not foreseen.
- **Had the guard passed**, the rule's arithmetic would have been −17.189 817 4 with 6.0 × 10⁻⁶ (twice the basis step plus 1.07 × 10⁻⁶ for the quadrature), and by run 9's criterion it would have become the project's row. I had read the row at 05:33, before the rounding tests ended at 05:41, and had decided to apply the rule as written in that case and to report the evidence of 16b beside it. The guard made that unnecessary. I record it because the rule's other checks would all have passed on a row that is visibly degraded: a future rule needs a check that catches this (16f).

### 16d. Why the row of Ω = 14 is not usable: three diagnostics (none of them in the rule)

1. **The right-hand side in long double is no longer precise enough for the solve** (`ea_prime_third_noise.py` on the stored blocks; `ea_prime_third_noise_o14.json`). Every component of b − g − g₃ times 1 + ε × (standard normal), two draws per ε:

   | ε | Ω = 12 (run 9) | Ω = 14 |
   |---|---|---|
   | 10⁻¹⁸ | −8.4 × 10⁻¹⁰, −3.9 × 10⁻¹¹ | −2.8 × 10⁻⁵, −4.7 × 10⁻⁷ |
   | 10⁻¹⁷ | −6.6 × 10⁻⁸, −1.7 × 10⁻⁸ | −6.0 × 10⁻⁴, −1.5 × 10⁻³ |
   | 10⁻¹⁶ | −9.5 × 10⁻⁷, −3.3 × 10⁻⁶ | −0.33, −0.037 |

   By geometric means the effect is 2 to 6 × 10⁴ times larger at Ω = 14. Long double rounds at 1.1 × 10⁻¹⁹; noise of ten times that already costs 5 × 10⁻⁷ to 3 × 10⁻⁵ at Ω = 14. This agrees with the summation test (2.4 × 10⁻⁶) and explains the second-order part's large steps. All twelve draws lower the second-order part: the term quadratic in the noise, which can only lower a minimum, outweighs the linear one. (Corrected at 06:00, see 16g.)
2. **The quadrature step is no longer the regular one** (`ea_prime_third_expectation_o14_23S.json`: the expectation values alone at Ω = 14, order 12; 519 s). The expectation part is −17.150 621 125, which is −1.16 × 10⁻⁶ from the order-10 row. At Ω = 6 and 12 the same step is −5.34 and −5.33 × 10⁻⁷. Q_f and Q_g move by their regular +5.34 × 10⁻⁷ each; the excess is in X_g3, which differs by −6.6 × 10⁻⁷ between the two orders (at Ω = 12: +9 × 10⁻¹⁰). X_f3 is the same at both orders (to 1.4 × 10⁻⁸).
3. **The wave function at the points is evaluated in double precision, and at Ω = 14 that is not enough for g₃** (new script `ea_prime_third_coefficients.py`, `ea_prime_third_coefficients.json`; order 6, expectation values only). Every coefficient of ψ moved to the neighbouring double, up or down at random, two draws; that is two to four times the rounding the production code commits when it converts the coefficients:

   | Ω | change of the expectation part | of X_g3 | of X_f3 | of ⟨ψ\|g₃⟩ |
   |---|---|---|---|---|
   | 12 | +5 × 10⁻¹¹, −1.8 × 10⁻⁹ | +5 × 10⁻¹¹, −1.8 × 10⁻⁹ | 4 × 10⁻¹², 1.2 × 10⁻¹¹ | 1.5 × 10⁻¹², 6.9 × 10⁻¹¹ |
   | 14 | **−6.5 × 10⁻⁷, −7.4 × 10⁻⁷** | −6.3 × 10⁻⁷, −7.7 × 10⁻⁷ | +1.3 × 10⁻⁸, −1.6 × 10⁻⁸ | 1.0 × 10⁻⁸, 1.3 × 10⁻⁸ |

   So one unit in the last place of the coefficients moves the Ω = 14 expectation part by 7 × 10⁻⁷, and ⟨ψ|g₃⟩ by 10⁻⁸, the size that check has in the row. g₃ = (H − ℰ)U₃ holds third derivatives of ψ and a cancellation between its kinetic and potential terms. Run 8 and run 9 argued that point quantities may stay in double precision because an error in them is the same for every basis function and is not amplified by the solve (14a, 15a). That argument is about the solve, and it was tested there up to Ω = 12 only; the coefficient test solves nothing, so whether it still holds at Ω = 14 is open. It overlooked the expectation values, where the error enters directly; at Ω ≤ 12 that error is below 2 × 10⁻⁹ and did no harm. (Corrected at 06:00, see 16g.)
- **What the rule's rounding test can and cannot see.** It reorders the long-double additions, so it sees item 1. The point quantities are the same in both of its runs, so it cannot see item 3. At Ω = 14 the first effect happened to be above the guard.
- **Not explained: the step of X_f3** (+1.00 × 10⁻⁶ from Ω = 12 to 14). It is the same at orders 10 and 12, it is +5.4 × 10⁻⁷ at order 6 (base values of the coefficient test), and moving the coefficients changes it by 1.5 × 10⁻⁸ only. A real change of the state of that size is implausible next to Q_f (−1.1 × 10⁻⁸), which weights the same H′_A ψ with a function of similar size. My guess, not tested: rounding in the evaluation of H′_A ψ at the points (sums over 1976 primitives per point). It needs the point quantities in long double to decide.
- **The row of Ω = 12 is not touched by any of this at the level that matters:** summation test 5.8 × 10⁻¹⁰, noise at ε = 10⁻¹⁸ below 10⁻⁹, coefficient test below 2 × 10⁻⁹.

### 16e. Order of events, for the owner to judge (times in UTC)

1. 05:05 to 05:09: journal, task entry, 15f read. A probe of Ω = 14 that prints no value: 988 functions, 65 s for the state; the basis of Ω = 12 is a subset.
2. 05:09:53, commit 3b02873: the rule of run 10 and its code, pushed. 05:10:03: four chains of two block jobs started, one chain per core; two of them continue with the rounding tests.
3. 05:26:54: the eight blocks done. 05:26:59: assembly and fixed-state test started; after them, as diagnostics, the expectation values at order 12 and the noise test.
4. 05:32:12: the row. 05:33: I read it and the degraded checks of 16b. 05:33:54: the fixed-state test.
5. 05:36:55: the coefficient test started, designed after reading the row.
6. 05:40:24 and 05:40:59: the two rounding jobs. 05:42:52: the rule applied: no value.
7. After that: one line added to the table that says why no value is given (display only; `apply_rule` unchanged); tests.
8. 05:46:01, commit b8ac89f: row, blocks, tests of the rule, diagnostics, pushed. No comparison script needed running: nothing it reads had changed.
9. 05:46: the rounding test at Ω = 13 started, as a probe for the next run (16f). No rule for Ω = 13 exists and no row of Ω = 13 was computed.

### 16f. Costs, and the plan for the next run (replaces 15f)

Costs (seconds): eight blocks of about 490 each (four at a time); assembly 311; fixed-state test 413; rounding tests 710 and 672; noise test 547; expectation values at order 12: 519; coefficient test 221 (Ω = 12) and 214 (Ω = 14). Nothing ran longer than 12 minutes. Eight short blocks in four chains keep every job far from the 30-minute guide and are worth copying.

**A probe for the next run, made after the outcome and before any rule for it:** the rounding test at Ω = 13 (812 functions; `ea_prime_noise.py --summation 13 CHUNK longdouble third`, order 6; stored beside the others in `ea_prime_noise.json`; 410 and 445 s): −0.039 216 217 874 with chunks of 250 points and −0.039 216 210 665 with 150, a change of **7.2 × 10⁻⁹**. So the summation test grows twelvefold from Ω = 12 to 13 and 330-fold from 13 to 14, and Ω = 13 is far inside the guard. The probe shows the second-order part at order 6 only, which lies some 10⁻⁵ from its order-10 value and says nothing about E′_A at the 10⁻⁶ level; no row of Ω = 13 was computed.

A by-product that the next rule should heed: at order 6 the second-order part lies 9.2 × 10⁻⁶ below the order-10 row at Ω = 12 and 4.5 to 4.8 × 10⁻⁵ below it at Ω = 14. So its quadrature error grows with Ω, while the rule takes the quadrature step at Ω = 6, where the second-order part moves by 3 × 10⁻¹¹ between orders 10 and 12. The step at the value's own Ω has never been measured; a second-order part at order 8 for the top Ω (in blocks) would do it.

Plan:

1. **E′_A, with the owner's answer to 15d if there is one:** if run 9's rows may be read under the fixed-state check, the value is theirs (the arithmetic of 15c: −17.189 814 9 with 2.7 × 10⁻⁶) and no new row is needed for the gate.
2. **Without an answer: a row at Ω = 13** (odd Ω has not been used so far; the bases are nested for any Ω), under a rule written before it. The rule should keep value, u and guard, and add a check that catches what 16b shows, for instance: the checks that are zero for an eigenfunction (⟨ψ|g₃⟩, ⟨Q′ψ|g₃⟩ − ⟨U₃′|g⟩, the point-against-by-parts difference) must not be more than ten times larger than at the next smaller Ω; and a coefficient test (16d, item 3) as a second rounding term in u.
3. **If Ω = 13 does not pass either, or to use Ω ≥ 14:** the point quantities in long double (ψ and its derivatives, U₃, g₃, H′_A ψ: `Evaluator2`, `ea_pointwise.PointwiseState`, `spin_second_order.Primitives` with long-double coefficients; that also decides the X_f3 question), and for the right-hand side more than long double (double-double sums), which is a larger change.
4. **Recoil rows** (section 7, step 6) and **the Bethe logarithm** (11g, step 3), unchanged; both still not started in the form the gate needs. A question for the owner on scope is in the task entry.

### 16g. Added at the end of the run: the row of Ω = 12 on a coarser grid, and three corrections

- **Why.** 16f notes that at order 6 the quadrature error of the second-order part grows with Ω, and that the rule takes its quadrature term at Ω = 6. If run 9's rows are ever read (the owner's decision, 16f item 1), that term must be the right size at Ω = 12. This is a diagnostic outside every rule; it reads no row under any rule and changes no value.
- **What** (`ea_prime_third_order8_o12_23S.json`; `ea_prime.py --omegas 12 --n 8 --third` in four blocks, `ea_prime_third_blocks/o12n8_p*.npz`; 300 s per block, 71 s for the assembly): at order 8 the row of Ω = 12 is −17.189 803 497 = −0.039 197 037 + (−17.150 606 460).
- **Found.** The second-order part moves by +9.2 × 10⁻⁶ from order 6 to 8 and by **+1.7 × 10⁻⁸ from order 8 to 10**: five hundred times less. So at order 10 its quadrature error is far below 10⁻⁹ at Ω = 12, and the caveat of 16f does not touch that row. The expectation part moves by −1.146 × 10⁻⁵ from order 8 to 10, as in the smaller bases (14d: −1.14 × 10⁻⁵), and by −5.33 × 10⁻⁷ from order 10 to 12 (15b). So the rule's quadrature term, 2 × 5.34 × 10⁻⁷ taken at Ω = 6, is the right size for Ω = 12.
- **Three sentences of this section were corrected at 06:00**, because they said more than the tests show. (1) 16b said that the worse checks "are not the state's doing" since the state's energy is lower; a lower energy makes a worse state unlikely, it does not exclude it. (2) 16d, item 1 said that the noise draws lower the second-order part "as they must"; only the term quadratic in the noise must, and it outweighs the linear one in all twelve draws. (3) 16d, item 3 said that run 8's argument "holds for the solve"; it was tested for the solve up to Ω = 12 only.

## 17. Run 11 (2026-12-16): the row of Ω = 13 for the three-term E′_A sum, a value by a rule pushed before it, and the Spark task for the Bethe logarithm

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The rule was pushed (393e4df, 06:14:27 UTC) before any job of the new row was started (06:15:04); our numbers were pushed (4e7657a, 06:34:45) before `compare_w2.py` was run on them (06:34:47). **The rule gives a value, and it agrees with the published one (17c, 17d).** The order of events is in 17f.

### 17a. The rule for the row of Ω = 13 (docstring of `ea_prime_third_23S.py`, "Rule of run 11")

- **No answer from the owner** to run 9's question (15d) or to run 10's existed when the run started. So run 9's rows are still not read under an amended check, and item 2 of 16f applies: a new row between the last sound basis (Ω = 12) and the one that rounding spoiled (Ω = 14).
- **Rows not used:** a row whose rounding term is above the guard (10⁻⁶) is used neither for the value nor for a step. That is the wording of run 8's guard, and it leaves out the row of Ω = 14 (2.4 × 10⁻⁶). That row lies farther from the published value than the row of Ω = 12 does. It is left out because it failed a guard fixed before it existed, and for no other reason; the owner should judge this.
- **Jobs fixed in advance:** the row of Ω = 13 at order 10 in eight blocks; its fixed-state test against the basis of Ω = 12; the expectation values alone at Ω = 13 and order 12; run 10's coefficient test at Ω = 13 (order 6, two draws). The rounding test at Ω = 13 is run 10's probe (16f), used as stored.
- **Value:** the row of Ω = 13 at order 10.
- **u:** twice the step from the row of Ω = 12; plus twice the quadrature step, the larger of (q1) the expectation part at Ω = 13 between orders 10 and 12 and (q2) the step of the rows of Ω = 6 between those orders; plus two rounding terms: A, two summation orders at Ω = 13, and B, the largest change of the expectation part in the coefficient test (the rounding that A cannot see: 16d, item 3). Guard: no value if A or B is missing or above 10⁻⁶.
- **Checks that must hold:** the four standing ones; run 10's check at a fixed state; and three new ones for a row that rounding has degraded without tripping the guard, which run 10 found the rule lacked (16c). Each compares a step at Ω = 13 with the same step one basis earlier, uses no reference value, and fails for the row of Ω = 14:
  - (a) the row's step from Ω = 12 to 13 is not larger than its step from Ω = 10 to 12 (8.2 × 10⁻⁷; from 12 to 14 it was 2.5 × 10⁻⁶);
  - (b) the fall of the second-order part at the fixed state of Ω = 13 is not larger than the fall one basis earlier (7.0 × 10⁻⁸; at the state of Ω = 14 it was 3.9 × 10⁻⁷);
  - (c) the quadrature step (q1) equals that of Ω = 12 (−5.33 × 10⁻⁷) to 10⁻⁷ (at Ω = 14 it differed by 6.3 × 10⁻⁷).
  - (a) and (b) are not theorems; a sound row can fail them, and then the rule gives no value.
- **The criterion for the project's row** is run 9's, unchanged: this value if and only if its u is smaller than the u of both older values.
- **Written knowing** all of runs 9 and 10 and the published value; of Ω = 13 only the basis size (812) and run 10's rounding probe, which shows a second-order part at order 6 (some 10⁻⁵ from an order-10 value). The thresholds of (a) to (c) are numbers of runs 9 and 10. A test on made-up rows was pushed with the rule.

### 17b. The row and the jobs of the rule (`ea_prime_third_23S.json`, `.txt`; blocks in `ea_prime_third_blocks/o13n10_p*.npz`)

| Ω | N | order | E′_A (three terms) | second-order part | expectation part | two terms | its second-order part |
|---|---|---|---|---|---|---|---|
| 12 | 658 | 10 | −17.189 814 936 | −0.039 197 020 | −17.150 617 916 | −17.189 785 068 | −0.067 871 022 |
| 13 | 812 | 10 | **−17.189 815 033** | −0.039 197 047 | −17.150 617 986 | −17.189 787 829 | −0.067 873 757 |
| 14 | 988 | 10 | −17.189 817 405 (not used) | −0.039 197 444 | −17.150 619 961 | −17.189 790 440 | −0.067 876 417 |

- **The row moves by −9.7 × 10⁻⁸ from Ω = 12 to 13.** The step before (Ω = 10 to 12) was +8.2 × 10⁻⁷. Second-order part −2.7 × 10⁻⁸, expectation part −7.0 × 10⁻⁸ (Q_f +1.3 × 10⁻⁸, Q_g −1 × 10⁻¹⁰, X_f3 +5.8 × 10⁻⁹, X_g3 −3.2 × 10⁻⁸). Without U₃ the same step is −2.76 × 10⁻⁶: with two terms the sum still moves twenty-eight times more.
- **Run 10's unexplained step of X_f3 lies wholly between Ω = 13 and 14.** X_f3 moves by +5.8 × 10⁻⁹ from Ω = 12 to 13 and by +9.9 × 10⁻⁷ from 13 to 14. A property of the basis would not appear in one step; this fits rounding at Ω = 14. It is still not reproduced by any test.
- **Checks without a reference value:** c1 = −1.1 × 10⁻¹¹; c2 = ⟨ψ|g₃⟩ = +1.0 × 10⁻⁹; c3 = −3.0 × 10⁻⁸; c4 = −6.1 × 10⁻⁷ (order 10, as in every row); ⟨H′_A⟩ − ℰ⁽⁴⁾ = +2.9 × 10⁻⁸; ⟨Qψ|H′_A ψ⟩ at the points minus by parts −1.6 × 10⁻¹⁰. c2 and c3 lie between those of Ω = 12 (−6.6 × 10⁻¹¹, 1.9 × 10⁻⁹) and Ω = 14 (−1.1 × 10⁻⁸, 3.3 × 10⁻⁷): rounding in the wave function at the points is visible at Ω = 13 and still small.
- **Fixed-state test** (`ea_prime_third_fixed_state.json`): for the state of Ω = 13 the second-order part is −0.039 197 029 326 in the basis of Ω = 12 (658 of 812 functions) and −0.039 197 046 804 in the full basis: it falls by 1.75 × 10⁻⁸, a quarter of the fall one basis earlier (7.0 × 10⁻⁸). The change of the state at the fixed smaller basis accounts for the other −9 × 10⁻⁹ of the row-to-row step.
- **Expectation values at order 12** (`ea_prime_third_expectation_o13_23S.json`): −17.150 618 528, which is −5.42 × 10⁻⁷ from order 10. Q_f and Q_g each move by their regular +5.34 × 10⁻⁷; X_f3 by +1.3 × 10⁻⁹ and X_g3 by −5.0 × 10⁻⁹. At Ω = 12 the step is −5.33 × 10⁻⁷, so the two differ by 9 × 10⁻⁹ (at Ω = 14: 6.3 × 10⁻⁷).
- **Coefficient test** (`ea_prime_third_coefficients_o13.json`): every coefficient of ψ moved by one unit in its last place changes the expectation part by +7.9 × 10⁻⁸ and +2.4 × 10⁻⁸ (almost all in X_g3). At Ω = 12 the same test gave at most 1.8 × 10⁻⁹, at Ω = 14 up to 7.4 × 10⁻⁷.
- **Rounding test** (run 10's probe): two summation orders differ by 7.2 × 10⁻⁹.

### 17c. What the rule makes of the row: a value

- **Every check holds.** The four standing checks; the check at a fixed state; (a) 9.7 × 10⁻⁸ against 8.2 × 10⁻⁷; (b) 1.75 × 10⁻⁸ against 7.0 × 10⁻⁸; (c) 9 × 10⁻⁹ against 10⁻⁷. Both rounding terms pass the guard: A = 7.2 × 10⁻⁹, B = 7.9 × 10⁻⁸.
- **E′_A = −17.189 815 033 with u = 1.36 × 10⁻⁶** (= 2 × 9.70 × 10⁻⁸ + 2 × 5.42 × 10⁻⁷ + 7.2 × 10⁻⁹ + 7.9 × 10⁻⁸). Four fifths of u is the quadrature term.
- **It is the project's E′_A row.** Its u is forty times smaller than that of the one-term value (5.5 × 10⁻⁵) and eighty times smaller than that of the two-term value (1.1 × 10⁻⁴), so run 9's criterion makes it the project's row. The two older values stay in the table as cross-checks.
- **Against our older values.** It lies 4.8 × 10⁻⁵ below the two-term value (0.43 of that value's u) and 7.4 × 10⁻⁵ below the one-term value (1.35 of its u). So the u of the one-term value, twice its last basis step, did not cover what that slowly converging sum still lacked. This is a measured case of the standing rule for u being too small for a slow sum.
- **Run 9's question to the owner no longer decides anything.** The row of Ω = 12, which run 9 proposed to read (−17.189 814 9 with 2.7 × 10⁻⁶), lies 9.7 × 10⁻⁸ from the new value.

### 17d. The totals and the comparison (`e6_total_23S.py`, `compare_w2_output.txt`; run after 4e7657a was pushed)

| Row | Ours | u | Published | Difference | U | Verdict |
|---|---|---|---|---|---|---|
| E′_A (three terms, Ω = 13; the project's row) | −17.189 815 033 | 1.4 × 10⁻⁶ | −17.189 809(10), P06 Table II | −6.0 × 10⁻⁶ | 1.1 × 10⁻⁵ | **agree** |
| E′_A, two terms (cross-check) | −17.189 767 502 | 1.1 × 10⁻⁴ | the same | +4.2 × 10⁻⁵ | 1.2 × 10⁻⁴ | agree |
| E′_A, one term (cross-check) | −17.189 740 996 | 5.5 × 10⁻⁵ | the same | +6.8 × 10⁻⁵ | 6.5 × 10⁻⁵ | in between |
| mα⁶ subtotal | −0.161 383 279 | 2.3 × 10⁻⁶ | −0.161 377(10) | −6.3 × 10⁻⁶ | 1.2 × 10⁻⁵ | **agree** |
| mα⁶ total | 3.496 344 962 | 2.4 × 10⁻⁶ | 3.496 351(10) | −6.0 × 10⁻⁶ | 1.2 × 10⁻⁵ | **agree** |
| mα⁶ total, MHz | 65.234 993 | 4.4 × 10⁻⁵ | 65.235, PYP21 Table 6 | −7 × 10⁻⁶ | 5.4 × 10⁻⁴ | **agree** |

- **Fifteen rows are compared: fourteen agree, one is in between.** The one in between is our own older one-term value, which the three-term value supersedes as an estimate of the same quantity. It stays in the table; whether it counts for the gate is the owner's call.
- **Our E′_A is sharper than the published one** (u 1.4 × 10⁻⁶ against 1.0 × 10⁻⁵), and the total's U is now almost all the reference's. The total is forty-seven times sharper than after run 8 (u 1.1 × 10⁻⁴).
- **Every row of the infinite-mass table now has a value that agrees.** For ln k₀ and mα⁵ that is a weak statement (u 5.4 × 10⁻⁵ and 0.97 MHz). This is not a gate decision.
- The known direction of what is left: the value is the row at order 10, and at order 12 its expectation part lies 5.4 × 10⁻⁷ lower. The rule does not extrapolate; it counts twice that step in u.

### 17e. Two diagnostics outside the rule, run after the comparison

1. **The row of Ω = 13 at quadrature order 8** (`ea_prime_third_order8_o13_23S.json`; four blocks, `ea_prime_third_blocks/o13n8_p*.npz`): −17.189 803 601 = −0.039 197 067 + (−17.150 606 535). The second-order part moves by +1.92 × 10⁻⁵ from order 6 to 8 and by **+2.0 × 10⁻⁸ from order 8 to 10**, a thousand times less. The rule takes its quadrature step from the expectation part alone and cites 16g, which had measured this at Ω = 12 only (+1.7 × 10⁻⁸); now it is measured at the value's own Ω. The expectation part moves by −1.145 × 10⁻⁵ from order 8 to 10, as in every smaller basis.
2. **Noise on the stored right-hand side of the row** (`ea_prime_third_noise.py` on the eight blocks; `ea_prime_third_noise_o13.json`): every component times 1 + ε × (standard normal), two draws per ε. ε = 10⁻¹⁸: −1.1 × 10⁻⁷ and −1.2 × 10⁻⁷; 10⁻¹⁷: −4.7 × 10⁻⁶ and −3.7 × 10⁻⁶; 10⁻¹⁶: −1.9 × 10⁻⁴ and −7.1 × 10⁻⁵. All six draws lower the second-order part. At ε = 10⁻¹⁸ that is some hundreds of times the effect at Ω = 12 (below 10⁻⁹) and a thirtieth of that at Ω = 14.
- **What this says about the rule's term A (7.2 × 10⁻⁹).** Noise of ten rounding units of long double moves the second-order part by sixteen times A. The summation test is known to understate rounding (14a: eighteen times, once). So the true rounding error of the second-order part at Ω = 13 may be nearer 10⁻⁷ than 10⁻⁸. Two things speak for the smaller number: the effect grows about as ε^1.5, which gives some 4 × 10⁻⁹ at long double's own rounding unit; and the fixed-state fall (1.75 × 10⁻⁸) is a regular quarter of the fall before it, where noise of 10⁻⁷ would have made it larger, as it did at Ω = 14. Even 1.2 × 10⁻⁷ in place of A would raise u from 1.36 to 1.48 × 10⁻⁶ and change no verdict. I did not change u: the rule's terms were fixed in advance.
- **Ω = 13 is the last basis this arithmetic can serve.** One basis further everything fails at once (16d). A value from Ω ≥ 14 needs the point quantities in long double and more than long double for the right-hand side (16f, item 3). I do not plan it: the comparison's U (1.1 × 10⁻⁵) is already almost all the published uncertainty.

### 17f. Order of events, for the owner to judge (times in UTC)

1. 06:08 to 06:14: journal, task entry, claims, sections 15 and 16, the code. No owner commit since run 10. No job run.
2. 06:14:27, commit 393e4df: the rule of run 11, its code and a test on made-up rows, pushed. 06:15:04: four chains started, one per core: two blocks each, then one of the four follow-up jobs each.
3. 06:25:07: the eight blocks done (293 to 308 s each). 06:28:55: assembly. 06:29:44: coefficient test; I saw its two draws in its log at 06:29 and 06:31, before the row was read. 06:30:15: fixed-state test. 06:31:57: expectation values at order 12. The rule's deadline was 07:12.
4. 06:33:04: the row stored and the rule applied in one step. I had not read the row before that.
5. 06:34:45, commit 4e7657a: row, blocks, the rule's outcome, tests, and the totals from our own rows, pushed.
6. 06:34:47: `compare_w2.py`. 06:35:20, commit 09624fb: the comparison table.
7. 06:35:43 to 06:45:35: the two diagnostics of 17e.
8. During the waits (06:16 to 06:33 and after): the driver script and tests of 17g. No helium Bethe-logarithm number was computed.

- Commit 4e7657a went out with one failing fast test (`test_committed_text_outputs_regenerate`: the stored comparison table was one commit behind, on purpose, and the test counted fourteen rows). 09624fb fixed it 35 seconds later. CI may show a failure for 4e7657a.
- Two tests of run 10 said that the store holds no value and no row of Ω = 13. Both now state what was true in run 10 for run 10's rows, each with a note.
- A comment in the test of the stored row, in 4e7657a, said that all three E′_A values lie "within the u of the older ones"; the line under it allowed 1.4 times u. The new value lies 1.35 u from the one-term value (17c). 09624fb replaced comment and line by a test of the two ratios.

### 17g. The Bethe logarithm: a task for the DGX Spark (R3a; `bethe_family_spark.py`)

- **Why now.** Since run 5 every further basis of the family of 9h has more than 1660 functions, beyond the sandbox's 30-minute guide (11a), and runs 5 to 10 postponed writing the task. With E′_A compared at 10⁻⁵, ln k₀ is the row with the widest u: 5.4 × 10⁻⁵, which makes mα⁵ uncertain by 0.97 MHz.
- **What is written.** `helium/w2/bethe_family_spark.py` starts the existing `run_bethe_log.py` and `response.py` with fixed options; it holds no new physics code. Nine runs: the final basis F (B = 5, C = 2 below exponent 64, Ω_x = 8, Ω_S = 12) with 14, 18 and 22 rungs (3005, 3365 and 3725 functions), and at 14 rungs one run for each step the rule needs (B = 4; C = 1 and C = 0; Ω_x = 7 and 6; Ω_S = 14; 1796 to 3005 functions). 512 bits up to 3100 functions and 640 above. `--analyse` then writes the tables of `response.py top` (K = 10⁴ to 10⁹) and `response.py compare` for the nested pairs.
- **The rule** is the one of 9h with the amendment of 10f, restated for this one final basis in the script's docstring, before any of its runs. The script computes no value; applying the rule is for a later run of R3.
- **Choices made here, for the owner to judge.** C goes to 2 and Ω_x to 8, so that each of those directions has two steps inside the final family (a single step counts with twice its whole effect, and C's first step was 1.2 × 10⁻⁶). Whether they converge is not known: Ω_x did not at B = 3 (10c). If a direction does not converge, the rule's u says so.
- **Cost (estimated, not measured):** the long step grows as N³; from 2470 s at 1663 functions and 320 bits (11a) that is a few hours for the smallest run and about a day for the largest, on one core each. Memory per run is not measured; I expect several GB for the largest, so `--jobs 5` is a safer start than 9.
- **Tested here:** the list of runs against the rule's steps, the sizes, the options against `run_bethe_log.py`, and the whole path (run, then analyse) on a tiny family that means nothing (`tests/test_w2_bethe_spark.py`; the last test is marked slow).

### 17h. Costs, and the plan for the next run (replaces 16f)

Costs (seconds): eight blocks of 293 to 308 (four at a time); assembly 228; fixed-state test 306; expectation values at order 12: 415; coefficient test 278; order-8 row: four blocks of about 305 and 145 for the assembly; noise test 247. Nothing ran longer than seven minutes.

Plan:

1. **E′_A: no further computation is planned.** Its comparison is now limited by the published uncertainty. Open for the owner: the rule of this run (17a), and whether the one-term cross-check row stays in the table.
2. **The recoil rows** (section 7, step 6), unless the owner says the gate does not need them (the question of scope in the task entry, open since run 10). Each is a new calculation: for mα⁵ the mass-polarization correction to the wave function, to D and to the Bethe logarithm; for mα⁶ the recoil operators of PYP16. Start with the first-order pieces, which need the perturbed wave function only.
3. **The Bethe logarithm:** when the tables of R3a exist, apply the rule in the docstring of `bethe_family_spark.py`, push the value, then compare. Until then nothing more can be done for it in the sandbox.
4. Optional, as before: E_D at Ω_D = 10; the noisy Ω = 18 row of E_Q; the point quantities in long double for E′_A at Ω ≥ 14.

## 18. Run 12 (2026-12-16): the recoil rows that need the wave function only

Preregistered work; all numbers are **estimates**. Not blind: the published values were known to the agent. The code and the rule were pushed (c60d6ee, 07:16:09 UTC) before any production row was started (07:16:20); one amendment was pushed (f1e76a1, 07:24:28) before the rows the rule reads were read; our numbers were pushed (b59cffe, 07:34:39) before `compare_w2.py` was run on them (07:34:41). The order of events is in 18f.

### 18a. What the recoil rows are, and the formula for mα⁵ (`w2_formulas.py`)

- **No answer from the owner** to the question of scope (does the gate need the recoil rows?) existed when the run started. So item 2 of 17h applies: the recoil rows are started.
- **PPY17's expansion** (arXiv:1704.06902v4, `helsum.tex` lines 224 to 291; SHA-256 as in section 1). Each E⁽ⁱ⁾ is expanded in m/M. The perturbation is the nuclear kinetic energy δ_M H = P⃗²/2 with P⃗ = −(p⃗₁ + p⃗₂) (their eq. (10)). It holds both the reduced-mass part (p₁² + p₂²)/2 and the mass polarization p⃗₁·p⃗₂; nothing is rescaled.
  - Nonrelativistic: E^(2,1) = ⟨δ_M H⟩, E^(2,2) and E^(2,3) are the second- and third-order energies. They are the Taylor coefficients of the energy E(x) of H + x δ_M H.
  - mα⁵: the paper prints H⁽⁵⁾ and its "recoil addition" δ_M H⁽⁵⁾ = Σ_a {(62/3 + ln α⁻² − 8 ln k₀ − (4/Z) δ_M ln k₀)(Z²/3) δ³(r_a) − (7Z²/6π) P(1/r_a³)}, where δ_M ln k₀ is the change of ln k₀ that δ_M H induces. It does not print E^(5,1) itself.
- **My reading:** E^(5,1) = 2⟨H⁽⁵⁾ (E − H)⁻¹′ δ_M H⟩ + ⟨δ_M H⁽⁵⁾⟩, by the pattern of the printed E^(4,1), with ln k₀ inside H⁽⁵⁾ held fixed. For a triplet state this needs five numbers: D = ⟨δ³(r₁) + δ³(r₂)⟩; the first-order changes D′ and ⟨1/r₁₂³⟩′ under H + x δ_M H; ⟨P(1/r₁³) + P(1/r₂³)⟩, the Araki–Sucher form at each nucleus; and δ_M ln k₀.
- **Check of the reading on hydrogen** (`w2_formulas.recoil_check_hydrogen_1s`, exact, SymPy). For hydrogen-like 1s every input is known in closed form (derived in code from the scaled wave function: D′ = −3D, δ_M ln k₀ = −1, ⟨P(1/r³)⟩ = −4Z³ ln 2Z). The formula then equals, identically in Z, α and ln k₀(1s), the sum of two textbook results: the m/M derivative of the leading shift with its reduced-mass factors, and the Salpeter recoil correction of order (Zα)⁵(m/M)m (Eides, Grotch and Shelyuto, arXiv:hep-ph/0002158, `REVIEW.TEX`, eq. labels `diracslope`, lines 1372 to 1378, and `totrecza5lamb`, lines 4959 to 4968; e-print SHA-256 e6d45fd1…9a0b2a91, downloaded 2026-12-16 without a version number, file dated 2000-05-25). The difference simplifies to zero. A wrong constant (62/3 → 61/3) is caught by the test. This checks the transcription of δ_M H⁽⁵⁾ and that δ_M ln k₀ includes the scaling part −1.
- **The scaling part is exact for helium too.** H + x δ_M H = (1 + x)T + x p⃗₁·p⃗₂ + V. Dividing every length by 1 + x turns it into (1 + x)⁻¹ times [T + V + (x/(1 + x)) p⃗₁·p⃗₂]. So δ_M ln k₀ = −1 + y, where y is the change of ln k₀ per unit of p⃗₁·p⃗₂. K19 writes the same split: β_M = β_∞ + ln(μ/m_e) + a₁(m_e/M) + … (its eq. label `eq:mass`), so y is K19's a₁.
- **Constants:** M/m = 7294.299 541 42 (PYP21 Table 6 caption, as listed in `helium/targets/SOURCES.md` section (b)); R∞c and α as before.

### 18b. The method: the state of H + x P²/2 in the fixed basis (`recoil_e5.py`)

- The matrix of P² = (p⃗₁ + p⃗₂)² in the 2³S basis is exact (the kernel of run 3, `response.p2_terms`; the script checks that its overlap matrix equals the solver's, as rationals). The 2³S state of H + x P²/2 is solved at x = 0, ±h, ±2h with h = 10⁻⁴ (512 bits, the project's solver).
- From E(x): E^(2,2) = E″/2 and E^(2,3) = E‴/6 by five-point formulas. E^(2,1) is ⟨P²⟩/2 of the x = 0 vector (the amendment of 18d; the five-point E′ agrees with it to 10⁻¹⁵, which is the Hellmann–Feynman check).
- From Q₁(x) (exact reduction, `states.py`) and Q₉(x) = ⟨1/r₁₂³⟩ (quadrature, orders 14 and 10): D′ = Q₁′/2π and ⟨1/r₁₂³⟩′.
- **A check of what a derivative in a fixed basis is worth, without any reference value.** With H + tT every length scales by 1/(1 + t) exactly, so E(t)/E(0) = (1 + t)⁻¹ and Q₁(t)/Q₁(0) = Q₉(t)/Q₉(0) = (1 + t)⁻³. The basis has fixed exponents, so it follows this only approximately. The deviation at t = ±10⁻³ is odd in t (a first-order defect), and |dev(+t) − dev(−t)|/2t is the relative error of a t-derivative taken in this basis. It enters u.

### 18c. A new operator: the Araki–Sucher form at a nucleus, ⟨P(1/r₁³)⟩

- Definition (PPY17 lines 298 to 306 with r → r₁): lim [∫_{r₁>ε} ρ/r₁³ + 4π⟨δ³(r₁)⟩(γ + ln ε)]. With the shell density h(r) of r₁ (∫h dr = 1; h/r² → Q₁ at r = 0) it is ∫₀^∞ [h(r)/r³ − Q₁θ(1 − r)/r] dr + Q₁γ, the pattern of Q₆₀ in `quadrature.expectation_values`. Q₁ is the exact value.
- h comes from the existing `triangle_rule` with the roles of the triangle's sides exchanged: outer variable r₁, middle r₂, inner r₁₂. The measure 8π² r₁r₂r₁₂ and the region are symmetric in the three sides, so no new rule is needed.
- **Tested against a closed form** (`tests/test_w2_recoil.py`): for an antisymmetrized state without r₁₂ the density of r₁ is a finite sum of rⁿe^(−Lr), whose regularized integral is (n − 1)!/Lⁿ, or −ln L for n = 0. On a made-up state of three primitives (value −41.018 009 946) the rule is off by −2.1 × 10⁻⁴, −7.9 × 10⁻⁷ and −1.4 × 10⁻⁹ (relative) at orders 4, 6 and 8.
- For hydrogen-like 1s the same definition gives −4Z³ ln 2Z (SymPy; a test compares the by-parts form with the cutoff definition).

### 18d. The rule, and one amendment (docstring of `recoil_e5.py`)

- **Fixed in c60d6ee, before any production row:** rows at Ω = 8, 10, 12; h = 10⁻⁴; quadrature orders 14 and 10; the scaling check at t = ±10⁻³. Value of each quantity: the row of Ω = 12. u: twice the change from Ω = 10; plus, for a derivative, the whole difference between the five-point and the three-point formula; plus, for Q₁′ and Q₉′, the scaling check's error of a derivative; plus, for the quadrature quantities, the change between the two orders. No value if the Hellmann–Feynman check is above 10⁻⁹, if a quadrature norm or ⟨1/r₁⟩ is off by more than 10⁻⁸, or if a row is missing. To be compared in this run: the three nonrelativistic rows only.
- **Amendment, f1e76a1, pushed before the rows of Ω = 10 and 12 were read** (I had read the row of Ω = 8, which the rule uses for nothing). E^(2,1) is the expectation value ⟨δ_M H⟩ itself, and the exact matrix gives it. So its value is ⟨P²⟩/2 and not the five-point derivative of E(x) (the two differ by 10⁻¹⁵), and its u is twice the basis step plus the Hellmann–Feynman difference. As pushed, its u held the difference between the five-point and three-point formulas. That is the three-point formula's own known error, h²E‴/6 = 2.4 × 10⁻⁸, or 0.02 MHz in the row: forty times the reference's last digit, for a quantity that needs no differences.
- **The amendment makes u smaller, so the owner should judge it.** It does not change a verdict: without it the first row would be 164 775.354 14 with u = 0.021 MHz, and "agree" as well. Nothing else in the rule was changed.
- The docstring of c60d6ee said I had seen one test row (Ω = 4). I had also run Ω = 3 (and, for the tests, Ω = 2). The amendment's text says so.

### 18e. The rows and the values (`recoil_rows/o*.json`, `recoil_e5_23S.json`, `.txt`)

| Ω | N | E^(2,1) = ⟨P²⟩/2 | E^(2,2) | E^(2,3) | Q₁′ | ⟨1/r₁₂³⟩′ | ⟨P(1/r₁³)⟩ |
|---|---|---|---|---|---|---|---|
| 8 | 235 | 2.182 671 509 072 735 | −2.247 610 136 518 | 2.374 819 876 3 | −49.748 950 325 | −0.121 354 753 466 | −23.022 547 498 |
| 10 | 411 | 2.182 671 508 942 537 | −2.247 610 141 524 | 2.374 819 788 3 | −49.748 903 555 | −0.121 354 755 731 | −23.022 534 881 |
| 12 | 658 | 2.182 671 508 942 809 | −2.247 610 141 528 | 2.374 819 788 3 | −49.748 907 101 | −0.121 354 755 833 | −23.022 535 140 |

- **Every check holds in every row.** Hellmann–Feynman: −1.2 × 10⁻¹⁵ (the five-point formula's own error). Quadrature norm and ⟨1/r₁⟩ against the exact matrices, by the plain rule and by the rule with exchanged sides: below 2 × 10⁻¹⁴. Between quadrature orders 10 and 14, Q₉ moves by 1.3 × 10⁻¹³ and ⟨P(1/r₁³)⟩ by 1.9 × 10⁻⁹.
- **The scaling check** (relative error of a derivative taken in the basis) at Ω = 8, 10, 12: for E 6.9 × 10⁻¹¹, 2.0 × 10⁻¹⁴, 1.3 × 10⁻¹⁵; for Q₁ 7.0 × 10⁻⁷, 1.4 × 10⁻⁷, 6.7 × 10⁻⁹; for Q₉ 1.8 × 10⁻⁷, 5.6 × 10⁻⁹, 6.5 × 10⁻¹¹. So the fixed basis follows a perturbed state far better than the rows need.
- **Values by the rule (the row of Ω = 12):**
  - E^(2,1) = 2.182 671 508 942 809 (u 5.5 × 10⁻¹³); E^(2,2) = −2.247 610 141 528 (u 8.2 × 10⁻¹²); E^(2,3) = 2.374 819 788 3 (u 1.3 × 10⁻¹⁰).
  - Q₁′ = −49.748 907 1 (u 8.9 × 10⁻⁶). The scaling part is −3Q₁; mass polarization adds +0.027 306 8.
  - ⟨1/r₁₂³⟩′ = −0.121 354 755 83 (u 4.3 × 10⁻⁹). Mass polarization adds −0.004 770 3 to −3⟨1/r₁₂³⟩.
  - ⟨P(1/r₁³)⟩ = −23.022 535 14 (u 5.2 × 10⁻⁷), for one electron; the formula takes twice that. He⁺(1s): −64 ln 2 = −44.361 for its one electron.
- **For He⁺(1s)** the m/M series of −Z²/[2(1 + x)] is exact: 2, −2, 2 for Z = 2.
- The u of the MHz rows holds basis convergence only. The constants of PYP21 are used as exact numbers, as in every other MHz row (M/m alone, 3 × 10⁻¹¹ relative, would be 5 × 10⁻⁶ MHz in the first row).
- Cost: 371, 631 and 969 s for the three rows, one core each.

### 18f. The comparison (`compare_w2_output.txt`; run after b59cffe was pushed), and the order of events (UTC)

| Row (helium minus He⁺, MHz) | Ours | u | PYP21 Table 6 | Difference | U | Verdict |
|---|---|---|---|---|---|---|
| E⁽²⁾, (m/M)¹ | 164 775.354 138 | 4.9 × 10⁻⁷ | 164 775.354 | +1.4 × 10⁻⁴ | 5.0 × 10⁻⁴ | **agree** |
| E⁽²⁾, (m/M)² | −30.620 076 6 | 1.0 × 10⁻⁹ | −30.620 | −7.7 × 10⁻⁵ | 5.0 × 10⁻⁴ | **agree** |
| E⁽²⁾, (m/M)³ | 0.006 354 4 | 2.1 × 10⁻¹² | 0.006 | +3.5 × 10⁻⁴ | 5.0 × 10⁻⁴ | **agree** |
| E⁽⁵⁾, (m/M)¹ | not computed (18g) | | −0.800 | | | |
| E⁽⁶⁾, (m/M)¹ | not started | | −0.030 | | | |

- U is the reference's half last digit in all three rows; each of ours rounds to the printed digits. These rows are not named in the task's "Done when". They are by-products of the perturbed state, and they test what the mα⁵ recoil row rests on: the matrix of P², the perturbed state, the mass ratio and the He⁺ subtraction.
- **The table now has eighteen rows with a value: seventeen agree, one (the oldest E′_A cross-check) is in between. Two rows have no value.** This is not a gate decision.

Order of events:

1. 07:01 to 07:10: journal, task entry, claims, section 17, the code to reuse. No owner commit since run 11. PPY17's source downloaded again (same SHA-256); the review of Eides et al. downloaded.
2. 07:10: the formula and its hydrogen check: zero.
3. 07:12 to 07:16: test rows at Ω = 4 (orders 14 and 10) and Ω = 3 (orders 6 and 4), not stored.
4. 07:16:09, commit c60d6ee: code and rule. 07:16:20: three jobs started, one core each.
5. 07:17 to 07:21: tests written. 07:20: K19's source downloaded and its Table 2 read, for the formula check of 18g.
6. 07:22:30: the row of Ω = 8 done; read at 07:22:44. While thinking about u, I worked out by hand that its (m/M)² row is about −30.62 MHz, so I had seen that row agree at Ω = 8 before the amendment. The amendment concerns the (m/M)¹ row, whose value in MHz I had not worked out beyond six digits (a plausibility check at 07:05 with run 3's stored ⟨P²⟩).
7. 07:24:28, commit f1e76a1: the amendment and the tests.
8. 07:26:50: Ω = 10 done; read at 07:28:58. 07:32:28: Ω = 12 done.
9. 07:33:49: the rule applied. I saw our values then; knowing the printed digits, I could see that they would agree.
10. 07:34:39, commit b59cffe: rows, values, tests. 07:34:41: `compare_w2.py`. 07:34:47: the formula check. 07:35:22, commit 9276ff3.
11. 07:36:40 to 07:47: the scaling test of 18h on the default two-ladder form (six runs). 07:52: I saw that this is not the production family's ladder. 07:53:23 to 08:05: the same test on the common ladder (six runs).

### 18g. The mα⁵ recoil row: c₀ + c₁y, and a formula check that is not a comparison

- **What exists:** E^(5,1), helium minus He⁺(1s), = c₀ + c₁y with y = δ_M ln k₀ + 1, the mass-polarization part of the Bethe logarithm's mass dependence.
  - c₀ = −2.247 832 3 (u 4.0 × 10⁻⁴) mα⁵(m/M) = **−0.787 918 6 MHz (u 1.4 × 10⁻⁴)**.
  - c₁ = −(4Z/3)D = −7.041 893 8 = **−2.468 350 9 MHz per unit of y**.
  - Parts of c₀, in mα⁵(m/M): the change of D, −129.002 514; the change of ⟨1/r₁₂³⟩, +0.045 066; the Araki–Sucher form at the nuclei, +68.397 472; helium in all, −69.028 380; He⁺, −66.780 547.
  - Nearly all of u(c₀) is u of our own ln k₀ (5.4 × 10⁻⁵, times 7.05). With a ln k₀ at the level R3a aims for it would be about 3 × 10⁻⁵, or 10⁻⁵ MHz.
- **What is missing: y.** This project has not computed it. It needs the Bethe logarithm of the atom with p⃗₁·p⃗₂ switched on (18h). So the mα⁵ recoil row has no value, and `compare_w2.py` lists it as "not computed yet".
- **Formula check, NOT the gate comparison** (`recoil_e5_formula_check.py` → `recoil_e5_formula_check_output.txt`; the counterpart of section 4). With K19's published a₁ = 0.004 785 558 for 2³S (arXiv:1905.08248v2, `Bethe_log.tex`, Table 2, label `tab:mass`, line 351, column a₁, printed 0.4785558[−02]; my transcription, not checked blind) in place of y: c₁y = −0.011 812 MHz and c₀ + c₁y = **−0.799 731 MHz (u 1.4 × 10⁻⁴)**. PYP21 prints −0.800: difference +2.7 × 10⁻⁴, U = 6.4 × 10⁻⁴.
  - This tests the formula, my reading of PPY17, c₀ and c₁. It does not test a Bethe logarithm of ours.
  - Without y the row would be −0.787 919, off by nineteen times U. So the check is sensitive to y at about 5 % of it, and y must be computed.

### 18h. A first test for y, costs, and the plan for the next run (replaces 17h)

- **What y needs:** the Bethe logarithm of the atom with H + κ p⃗₁·p⃗₂, at +κ and −κ in one basis; y is the difference divided by 2κ. So y will be a difference of two Bethe-logarithm runs, and the question is what such a difference is worth.
- **A test with a known answer** (`run_bethe_log.py --kinetic-scale`, `bethe_scaling_test.py` → `bethe_scaling_test.json`; convergence data, no value of anything). With H = (1 + t)T + V every energy is divided by 1 + t, so ln k₀(t) = ln k₀(0) − ln(1 + t) exactly, and d ln k₀/dt = −1. The option itself is tested exactly: in a basis whose exponents are all divided by s, the run with kinetic energy times s returns E/s, D/s³ and ln k₀ − ln s to 10⁻¹² (`tests/test_w2_recoil.py`).
- Four small families (product rungs with a ≤ 4, b ≤ 3, c = 0; Ω_bulk = 4; Ω_S = 8; 320 bits; t = ±10⁻³; the plain ratio N/D, no tail correction). The first two use the driver's default form with two ladders. That was an oversight: the production family (9h) uses the common ladder from 1/2. I saw it at 07:52, when the first two rows looked wrong, and ran the other two (07:53:23 to 08:05):

| ladder | rungs | N_P | ln k₀(0), plain | d ln k₀/dt | its error | error of D′/D | error of E′/E |
|---|---|---|---|---|---|---|---|
| default (two ladders) | 14 | 630 | 4.363 141 55 | −0.999621 | 3.8 × 10⁻⁴ | 9.4 × 10⁻⁶ | 6.9 × 10⁻¹¹ |
| default (two ladders) | 18 | 790 | 4.364 103 59 | −0.997352 | 2.6 × 10⁻³ | 9.5 × 10⁻⁵ | 6.9 × 10⁻¹¹ |
| common, from 1/2 | 14 | 630 | 4.361 093 10 | −0.997474 | 2.5 × 10⁻³ | 1.2 × 10⁻⁴ | 6.9 × 10⁻¹¹ |
| common, from 1/2 | 18 | 790 | 4.363 795 58 | −0.999879 | 1.2 × 10⁻⁴ | 2.5 × 10⁻⁵ | 6.9 × 10⁻¹¹ |

- **On the common ladder the test behaves as it should.** The error of the derivative falls from 2.5 × 10⁻³ at 14 rungs to 1.2 × 10⁻⁴ at 18, a factor 21 for a ladder that reaches 16 times higher; the sum rule's own deficit, D/(ZQ₁) − 1, falls from −1.61 × 10⁻⁴ to −1.24 × 10⁻⁵. The deviations at +t and −t are equal and opposite to 2 %, so the effect is smooth in t and is not rounding. The two unscaled runs return run 2's stored values of the same families to every stored digit (4.361 093 106 286 and 4.363 795 583 129), so the new option leaves the default path unchanged.
- **On the default two-ladder form it does not:** the error grows from 3.8 × 10⁻⁴ to 2.6 × 10⁻³ with the longer ladder, and at 18 rungs the sum over pseudostates overshoots the sum rule (D/(ZQ₁) − 1 = +1.7 × 10⁻⁶; it is −4.5 × 10⁻⁵ at 14). **Not explained.** Run 2 introduced the common ladder so that every rung holds exactly the hydrogen-like ladder basis (8c); this project's helium ln k₀ comes from common-ladder rows, and the production family uses the common ladder. So the default form matters only as a warning: it must not be used for y.
- **What this says about y, and what it does not.** y is about 0.005 and is needed to 2 × 10⁻⁴ (5 × 10⁻⁴ MHz in the row). For the scaling perturbation the plain difference on the common ladder reaches 1.2 × 10⁻⁴ at 18 rungs; one more step of four rungs should bring about 10⁻⁵ (not run). Scaling is the hardest case for a fixed ladder: every energy moves, the top ones too, and D changes by −3 per unit of t. Under p⃗₁·p⃗₂ D changes by +0.0273/16.592 = 1.6 × 10⁻³ per unit of κ (18e), two thousand times less. If the defect follows the change of D, it is far below 10⁻⁵ for y. **That is an expectation, not a result.** The rule for y must not rest on it: it takes y at 14, 18 and 22 rungs on the common ladder and reads the rung steps, with the scaling test at the same settings beside them.
- Costs (seconds, one core each): rows of 18e: 371, 631, 969; the scaling runs on the common ladder: about 440 each at 14 rungs and 690 at 18, with seven processes on four cores (about 215 and 370 with four). The fast tests took 427 s on one core while three jobs ran.
- **A repair in `response.py` (run 3's module), and what it can change.** Its constant K_LOW = 10⁻²⁴ was made when the module was imported, at the precision of that moment. The new test file imports the module first, at 15 digits; the lower limit of the cut integrals then sits 10⁻¹⁷ off, and `test_exact_p2_and_the_cut_integral` (tolerance 10⁻²⁰) failed when the new file ran before `tests/test_w2_r3.py` in one process. The constant is now made at 60 digits. No stored file changed, and `closure_output.txt` regenerates byte for byte. But `response_23S.json` and `top_replaced_23S.*` were made by script runs, where the constant had 15 digits: if they are regenerated, their cut integrals can move at the 10⁻¹⁷ level, far below any digit this project uses. No test regenerates them.

Plan:

1. **y, then the mα⁵ recoil row.** (a) The exact matrix of p⃗₁·p⃗₂ on the P basis: the kernel of ∇₁(z₁φ)·∇₂(z_kφ′) by the SymPy route of `pstate.py` (`_gradients`, `_dot`, `_angular_average`), checked by symmetry and by quadrature. On the S basis it is P²/2 − T, and both matrices are exact already. (b) A coefficient κ of p⃗₁·p⃗₂ in `run_bethe_log.py`, in the S state and in the P space alike (as `--kinetic-scale` is now). (c) A rule written before any run: the common ladder from 1/2, κ, the rungs (14, 18 and 22), the value, and a u that holds the rung step and a term from the scaling test at the same settings; the tail-corrected estimate of section 8 beside the plain ratio if it can be carried over (its hydrogen-like reference has no p⃗₁·p⃗₂). (d) Then E^(5,1) = c₀ + c₁y into `e5_recoil_23S.json` (the file `compare_w2.py` already looks for), pushed, then compared.
2. **The mα⁶ recoil row** (PYP16 = arXiv:1610.04060v1), unless the owner says the gate does not need it. First read the paper and list its operators. The perturbed states of this run give every part that is a derivative of an infinite-mass term.
3. **The Bethe logarithm:** when the tables of R3a exist, apply the rule in the docstring of `bethe_family_spark.py`, push the value, then compare. A sharper ln k₀ also shrinks u(c₀) from 1.4 × 10⁻⁴ to about 10⁻⁵ MHz.
4. Optional, as before: E_D at Ω_D = 10; the noisy Ω = 18 row of E_Q; the point quantities in long double for E′_A at Ω ≥ 14.

## 19. Run 13 (2026-12-16): y, the mα⁵ recoil row, and the contact part of the mα⁶ recoil row

Preregistered work; all numbers are **estimates**. Not blind: K19's printed a₁, PYP21's −0.800 MHz and, from 08:24 UTC on, PYP16's Tables 1 and 3 were known to the agent. The code and the rule for y were pushed (820af06, 08:22:46 UTC) before any production run was started (08:22:48); our numbers were pushed before `compare_w2.py` was run on them, for E_vii (9a9a685, 08:30:17; comparison 08:31:05) and for the mα⁵ recoil row (f3952f8, 09:10:44; comparison 09:10:49). The order of events is in 19d.

### 19a. The exact matrix of p⃗₁·p⃗₂ (`mass_polarization.py`), and a new option of the Bethe-logarithm driver

- **No answer from the owner** to the question of scope existed when the run started, so the plan of 18h was followed: y first.
- **What y needs:** the atom with H(κ) = H + κ p⃗₁·p⃗₂, in the 2³S state and in the ³P space alike. On the S basis the matrix is P⃗²/2 − T, and both are exact already (run 3's kernel and the solver's). On the ³P basis it is new.
- **Kernel.** p⃗₁·p⃗₂ = −∇₁·∇₂, and one integration by parts gives ⟨F|p⃗₁·p⃗₂|G⟩ = ∫∇₁F·∇₂G = ∫∇₂F·∇₁G. For F = z₁φ_f and G = z₁φ_g or z₂φ_g the gradients and the rotational average are those of `pstate.py` (`_gradients`, `_dot`, `_angular_average`), so nothing is typed by hand. The code uses the mean of the two forms. The integral tables are shared with the four existing matrices, so S, T, V, W and the new matrix come from one pass (`mass_polarization.components_p`; with the option switched off the driver's old path is untouched).
- **Three exact checks** (`tests/test_w2_recoil_y.py`):
  1. The two forms give the same element, as rationals, for primitives with powers of r₁₂ up to 3 (50 elements). An error in a term with r₁₂ would break this, because ∇₁r₁₂ = −∇₂r₁₂.
  2. The same SymPy route without the factor z equals P⃗²/2 − T on scalar primitives, where P⃗² is run 3's kernel and T the solver's hand-typed kinetic kernel: two older, independent codes (25 pairs, 24 of them non-zero; exact).
  3. For functions without r₁₂ the exchange element is a product of two one-electron radial integrals, done in SymPy, and the direct element vanishes by parity (three pairs; exact, normalized by the direct overlap).
- **The driver:** `run_bethe_log.py --mass-polarization κ`. A test on a tiny basis: dE₀/dκ from runs at ±10⁻³ equals ⟨p⃗₁·p⃗₂⟩ of the unperturbed vector (Hellmann–Feynman, to 10⁻⁷), and a run with κ = 0 returns the same dictionary as a run without the option.
- A negative fraction must be given as `--mass-polarization=-1/100`; `--mass-polarization -1/100` is read as an option name. My first test run failed on that.

### 19b. The rule for y (docstring of `recoil_y.py`), fixed in 820af06 before any of its runs

- y of a basis: [ln k₀(+κ) − ln k₀(−κ)]/(2κ) with κ = 1/100 and the plain ratio ln k₀ = N/D. No tail correction is used (its hydrogen-like reference has no p⃗₁·p⃗₂).
- Families: the small common-ladder family of run 12's scaling test (ratio 2, ladder from 1/2, product rungs a ≤ 4, b ≤ 3, Ω_sec = 3, 320 bits). r14, r18, r22: 14, 18 and 22 rungs with c = 0 on the rungs, Ω_bulk = 4, Ω_S = 8 (630, 790, 950 P functions). At 14 rungs three more directions: c14 (c ≤ 1 on the rungs with α < 8), x14 (Ω_bulk = 5), s14 (Ω_S = 10); and k14 (κ = 2/100). Optional: t22, run 12's scaling test at 22 rungs.
- **Value:** y of r22. **u:** twice the last ladder step, plus twice the step of each of the three other directions, plus the whole step in κ (the error of the central difference is a third of it), plus the error of d ln k₀/dt in the scaling test at the longest ladder where that test exists (t22 if stored, otherwise run 12's 18-rung row, 1.2 × 10⁻⁴), taken in full.
- **No value** if a required run is missing at 09:15 UTC; if the ladder step grows; if a solver check of r22 is above 10⁻³⁰; or if the sum rule's derivative fails. That last guard: p⃗₁·p⃗₂ commutes with P⃗, so D = 2πZ⟨δ³(r₁) + δ³(r₂)⟩ holds at every κ, and [D(+κ) − D(−κ)]/(2κ) of r22 must equal Z times the mass-polarization part of Q₁′, which run 12 stored from the S state alone (0.027 306 8), to 1 %. In the P basis that derivative is a sum of two terms of order 1 that cancel to 0.055, so a wrong P-space matrix would show.
- **Seen before the push:** one test pair at 6 rungs in a tiny family (Ω_S = 4, 184 P functions): y = 0.0025, with the sum rule itself 5 % short and its derivative half the expected value. I read that as a ladder far too short and not as an error in the matrix (the three exact checks above had passed); the production ladders bear this out (19c).
- To be compared in this run: the mα⁵ recoil row only. y itself is not compared with K19's a₁ as a row: that number has no checked target record (18g).

### 19c. The runs, and y by the rule (`recoil_y_runs/*.json`, `e5_recoil_23S.json`, `.txt`)

The last two columns are the sum rule's derivative, [D(+κ) − D(−κ)]/(2κ), relative to Z dQ₁: first of the Ω = 12 state (0.054 613 7, the guard's reference), then of the run's own S basis (0.054 547 8 at Ω_S = 8, 0.054 620 3 at Ω_S = 10; run 12's rows).

| family | what differs from r14 | N_P | N_S | y = Δ ln k₀/2κ | step | against Ω = 12 | against its own S basis |
|---|---|---|---|---|---|---|---|
| r14 | (14 rungs) | 630 | 235 | 0.004 788 180 7 | | +0.18 % | +0.30 % |
| r18 | 18 rungs | 790 | 235 | 0.004 787 402 5 | −7.8 × 10⁻⁷ | +0.20 % | +0.32 % |
| r22 | 22 rungs | 950 | 235 | **0.004 787 352 4** | −5.0 × 10⁻⁸ | +0.20 % | +0.32 % |
| c14 | r₁₂ on the rungs with α < 8 (four rungs) | 790 | 235 | 0.004 916 252 5 | **+1.28 × 10⁻⁴** | +0.37 % | +0.49 % |
| x14 | Ω_bulk = 5 | 672 | 235 | 0.004 782 045 6 | −6.1 × 10⁻⁶ | +0.10 % | +0.22 % |
| s14 | Ω_S = 10 | 630 | 411 | 0.004 800 908 0 | +1.27 × 10⁻⁵ | +0.34 % | +0.33 % |
| k14 | κ = 2/100 | 630 | 235 | 0.004 789 426 8 | +1.2 × 10⁻⁶ | | |
| t22 | 22 rungs; the scaling test, kinetic energy times 1 ± 1/1000 | 950 | 235 | d ln k₀/dt = −1.000 080 8 | error 8.0 × 10⁻⁵ | | |
| diagnostic, not in the rule | r₁₂ on the rungs with α < 32 (six rungs) | 870 | 235 | 0.004 788 013 7 | −1.7 × 10⁻⁷ | −0.15 % | −0.03 % |

- **Every guard holds.** The ladder step falls (−7.8 × 10⁻⁷, then −5.0 × 10⁻⁸). The sum rule's derivative of r22 is 0.054 722 2 against Z dQ₁ = 0.054 613 7: +0.20 %, inside the 1 % fixed in advance. The solver checks of r22 are at 5.3 × 10⁻³² (guard 10⁻³⁰). dE₀/dκ = 0.007 442 608 in every family with Ω_S = 8; ⟨P⃗²⟩/2 − ⟨T⟩ of run 12's state is 0.007 442 131.
- **Value by the rule: y = 0.004 787 352 (the row r22), u = 3.76 × 10⁻⁴.** The terms of u: the ladder 1.0 × 10⁻⁷; r₁₂ on the low rungs 2.56 × 10⁻⁴; Ω_bulk 1.2 × 10⁻⁵; Ω_S 2.5 × 10⁻⁵; κ 1.2 × 10⁻⁶; the scaling test 8.0 × 10⁻⁵ (t22, stored at 09:09, before the rule was applied at 09:10).
- **The scaling test did not improve as I had expected.** At 22 rungs d ln k₀/dt = −1.000 080 8: an error of 8.0 × 10⁻⁵, against 1.2 × 10⁻⁴ at 18 rungs and 2.5 × 10⁻³ at 14, and of the other sign. 18h expected about 10⁻⁵. Below 10⁻⁴ that test is limited by something other than the length of the ladder. Not examined.
- **u is 7.8 % of y, and two thirds of it is one step: r₁₂ on the low rungs.** Adding the 160 functions with one power of r₁₂ on the four lowest rungs moves ln k₀ itself by 2 × 10⁻⁶, but it moves y by 2.7 %: N′ grows by 1.2 % and D′ by 0.19 %. I did not expect this. The choice of a family without r₁₂ on the rungs was mine (18h).
- **Two readings of that step.** (1) It is real: p⃗₁·p⃗₂ changes the angular momentum of both electrons at once, and a product basis without r₁₂ lacks the configurations it reaches. (2) The family c14 is unbalanced: r₁₂ on four rungs out of fourteen cuts that part of the basis off in the wrong place.
- **A diagnostic outside the rule speaks for the second reading** (started 09:01:44, after the step was seen at 08:51; finished 09:13, after the comparison; `recoil_y_runs/diagnostic_c32_*.json`; one test reads it, the rule does not). The family r14 with r₁₂ on the six lowest rungs (α < 32; 870 functions) gives y = 0.004 788 013 7, which is 1.7 × 10⁻⁷ below r14. **The step of 1.28 × 10⁻⁴ is gone.** And its sum rule's derivative is within 0.03 % of Z dQ₁ of its own S basis, seven times closer than the best family of the rule. So with r₁₂ on six rungs the basis is better by the one test that has a known answer, and y is where the family without r₁₂ put it. It is one pair; why four rungs do harm and six do not is not understood.
- **This does not change the value or the u of the rule.** The rule was fixed before its runs, and it holds twice the step of c14. What the diagnostic says is that a new rule, with r₁₂ on the rungs up to a cut that is raised until y stops moving, can be much sharper: the other terms of u are 1.2 × 10⁻⁴ together, and 8.0 × 10⁻⁵ of that is the scaling test.
- **The sum rule against each run's own S basis** (the last column; a test holds these numbers). Without r₁₂ on the rungs the derivative is 0.30 to 0.33 % high, whatever the ladder and the S basis. It is 0.22 % high with larger bulk sets, 0.49 % high with r₁₂ on four rungs, and 0.03 % low with r₁₂ on six. So the 0.3 % is a property of the P basis below the top of the ladder. With an S state that is not exact the sum rule holds only to first order in the state's error, so 0.03 % may be as good as it gets here.
- **For information, not a comparison:** K19's printed a₁, which run 12's formula check used, is 0.004 785 558. The rule's value lies 1.8 × 10⁻⁶ above it, the diagnostic pair 2.5 × 10⁻⁶ above it, and c14 1.3 × 10⁻⁴ above it.
- **The matrix itself is not in doubt for these functions.** Beside the three exact checks of 19a, one element with r₁₂² was computed by brute force after the step was seen: Cartesian derivatives and the six-dimensional integral in spherical coordinates of both electrons, in SymPy, with no vector algebra and no rotational average. Direct and exchange elements equal the code's as rationals (`tests/test_w2_recoil_y_slow.py`; 1960/10107 and 448025/1131984 in units of the direct overlap). A second pair, with r₁₂² in both functions, did not finish inside the time I gave it and is not in the test.
- Costs (seconds, one core each, four at a time): r14 350; r18 630; r22 960; c14 755; x14 545; s14 505; k14 550; t22 770; the diagnostic pair 690. The new matrix roughly triples the time of the exact matrices.

### 19d. The mα⁵ recoil row and the comparison (`e5_recoil_23S.json`, `compare_w2_output.txt`), and the order of events (UTC)

- **E^(5,1), helium minus He⁺(1s), = c₀ + c₁y = −0.799 735 4 MHz (u 1.07 × 10⁻³).** c₁y = −0.011 816 9 MHz. u = u(c₀) + |c₁| u(y) = 1.41 × 10⁻⁴ + 9.27 × 10⁻⁴. So the row's u now comes mostly from y, and behind it from our ln k₀.
- **Comparison** (run at 09:10:49, after f3952f8 was pushed at 09:10:44): against PYP21 Table 6's −0.800 MHz the difference is +2.65 × 10⁻⁴ with U = 1.6 × 10⁻³ (the reference's half last digit, 5 × 10⁻⁴, plus our u): **agree**. U is three times the reference's half last digit, so this is a weak statement: with this u the row would "agree" for any y between 0.0043 and 0.0055.
- **Where the table stands. Twenty rows have a value: nineteen agree, one (the oldest E′_A cross-check) is in between. One row, the mα⁶ recoil row, has no value;** one of its seven parts is compared (19e). This is not a gate decision.

Order of events:

1. 08:12 to 08:16: journal, task entry, section 18, the code to reuse. No owner commit since run 12.
2. 08:16 to 08:22: `mass_polarization.py`, the two exact checks on primitives, the driver's option, one tiny test pair at 6 rungs (read: y = 0.0025, sum rule 5 % short), `recoil_y.py` with the rule, the test file (9 tests passed).
3. 08:22:46, commit 820af06: code and rule. 08:22:48: the queue of sixteen runs started, four at a time.
4. 08:23:50: PYP16's source downloaded and read; Table 3 and Table 1 seen; E_vii worked out by hand. 08:24:59: the review of Eides et al. (same SHA-256 as in run 12). 08:27: PPY17's source (same SHA-256; it does not print these operators).
5. 08:29:41: E_vii in code. 08:30:17, commit 9a9a685: our E_vii. It went out with one failing test (a constant I had typed from my own arithmetic); corrected in 30c270b (08:31:03). 08:31:05: `compare_w2.py`. 08:31:33, commit fa78151.
6. 08:33 to 08:34: r18 done and read. 08:39 to 08:40: r22 and r14 done and read. 08:43: the singlet paper downloaded and its E_vii re-assembled (fea6274, 08:44:40). 08:47: s14 read. 08:51: c14 read, and its step seen. 08:57 to 09:00: the brute-force check of one element with r₁₂². 09:00: x14 read. 09:01: k14 read; the rule previewed on the stored runs (a value, with the scaling term of 18 rungs). 09:01:44: the diagnostic pair started.
7. 09:09: t22 stored. 09:10:02: the rule applied (`recoil_y.py --assemble`). 09:10:44: f3952f8 pushed, our y and the row. 09:10:49: `compare_w2.py`; its table is in fe6eba9 (09:12:29). 09:13: the diagnostic pair done and read.

### 19e. E_vii, the contact part of the mα⁶ recoil row (`w2_formulas.e6_recoil_contact`, `recoil_e6_vii.py`)

- **Source.** PYP16 = Patkóš, Yerokhin, Pachucki, Phys. Rev. A **94**, 052508 (2016), arXiv:1610.04060v1, `herecoil.tex` (e-print SHA-256 88eda9fe…0965a9ba, downloaded 2026-12-16). Its final formula (lines 857 to 928) splits the α⁶m²/M correction into seven parts, E_i to E_vii; its Table 3 (label `Es`) lists them for 2³S as contributions to the ionization energy: 1.190 05, 0.044 46, 0.025 11, 0.018 48, −58.048 06, 56.945 69 (subtotal 0.175 72), E_vii = −11.867 15, sum −11.691 45, which is −29.91 kHz. That is the −0.030 MHz of PYP21 Table 6. The Table 3 values are target records (T-003).
- **E_vii needs two numbers this project already has.** E_vii = ⟨δ_M H₈ + δ_M H₉⟩ + δ_M⟨H₁₀ + H₁₁⟩ (eq. label `Evii`), and all four operators are constants times δ³(r₁) + δ³(r₂) (eqs. (55) to (58), lines 648 to 655; my transcription, not checked blind). So E_vii = (h₈ + h₉)D + (h₁₀ + h₁₁)D′, with D = Q₁/2π and D′ = Q₁′/2π of run 12, minus the same for He⁺(1s) (D = Z³/π, D′ = −3D).
- h₁₀ and h₁₁ are exactly the operators of P06's E_R1 and E_R2 (a test).
- **Our value, with the operators as printed: E_vii = −11.867 154 6 (u 5.5 × 10⁻⁵) mα⁶(m/M) = −30.355 kHz.** Its parts: −1.062 668 from H₈ + H₉ and −10.804 487 from H₁₀ + H₁₁. u is u(Q₁) and u(Q₁′) of run 12 times the coefficients; nearly all of it is u(Q₁′).
- **Comparison** (`compare_w2_output.txt`, new row "E_vii of E^(6,1)", run at 08:31:05 after 9a9a685 was pushed at 08:30:17): against PYP16 Table 3's −11.867 15 the difference is −4.6 × 10⁻⁶ with U = 6.0 × 10⁻⁵: **agree**.
- **The mα⁶ recoil row itself still has no value.** E_i to E_vi are not computed. Their published sum is 0.175 72, which is 0.45 kHz: just below half a unit of the last printed digit of the −0.030 MHz row (0.5 kHz).
- I had worked the 2³S number out by hand, while reading the paper, before any code existed; the comparison is not blind in any sense.
- **Seen in passing, not compared:** PYP16's Table 1 prints ⟨Q₁⟩ = 16.592 071, δ_M⟨Q₁⟩ = −49.748 907 and δ_M⟨Q₉⟩ = −0.121 355 for 2³S. Run 12's Q₁′ and ⟨1/r₁₂³⟩′ are −49.748 907 1 and −0.121 354 756. Tables 1 and 2 have no target records, so these are not rows of the table.
- **Seen in passing, not compared:** PYP16's second table of operators prints Q₃₃ = ⟨p⃗₁·p⃗₂⟩ = 0.007 442 for 2³S; ours is 0.007 442 131 (19c). No target record, so not a row.

### 19f. An open question: a factor π in PYP16's H₈ and H₉ (recorded, not resolved)

- **What is printed.** H₈ = Z³(m/M)(4 ln 2 − 7/2)[δ³(r₁) + δ³(r₂)] and H₉ = Z²(m/M)(35/36 − 448/(27π²) − 2 ln 2 + 6ζ(3)/π²)[δ³(r₁) + δ³(r₂)]. The paper calls H₈ "the high-energy pure recoil correction taken from hydrogenic results" and H₉ "the radiative recoil correction", and cites the review of Eides, Grotch and Shelyuto.
- **What the hydrogen results are** (arXiv:hep-ph/0002158, `REVIEW.TEX`; SHA-256 as in 18a): pure recoil (4 ln 2 − 7/2)(Zα)⁶/n³ (m/M)m (eq. label `tot`, lines 5264 to 5267); radiative recoil, vacuum-polarization part, (2π²/9 − 70/27) α(Zα)⁵/(π²n³)(m/M)m (eq. label `polradrec`, lines 5657 to 5660).
- **The check** (`w2_formulas.e6_recoil_contact_hydrogen_check`, exact, SymPy). For hydrogen-like nS states ⟨δ³(r)⟩ = Z³/(πn³). So an energy c(Zα)⁶/n³ corresponds to the operator cπZ³δ³(r). On hydrogen-like 1s the printed H₈ gives the hydrogen result divided by π, and so does the vacuum-polarization part of the printed H₉ (35/36 = 3/4 + 2/9 and 448/27 = 14 + 70/27 split the bracket exactly; the electron-line part, −1.3240, cannot be checked against this review, which prints an older numerical value, −1.374).
- **Three facts beside it.**
  1. H₁₀ and H₁₁ are printed with the π and reproduce the hydrogen one-loop and two-loop results.
  2. In its own hydrogen appendix the paper writes a Z⁶/n³ contact term as Z³πδ³(r) (lines 1848 to 1882). That appendix tests E_i to E_vi only; H₈ and H₉ do not enter it.
  3. **The published numbers follow the printed form.** With the operators as printed, our own D and D′ give −11.867 154 6 against the printed −11.867 15. The paper's own printed ⟨Q₁⟩ and δ_M⟨Q₁⟩ (its Table 1; my transcription) give −11.867 153 4 for 2³S and −1.891 055 for 2³P, against the printed −11.867 15 and −1.891 19. With H₈ and H₉ multiplied by π the same inputs give −14.142 953 and −1.196 516.
  4. **The companion paper on singlet states prints the same two operators in the same form** (PYP17s = Patkóš, Yerokhin, Pachucki, Phys. Rev. A **95**, 012508 (2017), arXiv:1612.06142v2, `hesinglet.tex`, eqs. (29) and (30), lines 305 to 310; e-print SHA-256 b3b7eb7e…a4aa39fe), again with the π in H₁₀ and H₁₁. Its own printed ⟨Q₁⟩, ⟨Q₂⟩ and their recoil changes (my transcription) give E_vii = −152.161 171, −9.857 352 and 2.630 407 for 1¹S, 2¹S and 2¹P as printed, against its printed −152.161 17, −9.857 35 and 2.630 40; with the π they give −178.108 812, −11.606 929 and 2.574 699. So in both papers, for five states, the published E_vii follows the printed form.
- **Size, if the π belongs there.** E_vii of 2³S would be −14.142 955 6 instead of −11.867 154 6: a change of −2.275 801 mα⁶(m/M), which is **−5.82 kHz** in the row (helium minus He⁺). The −0.030 MHz row would be about −0.036. For 2³P, from the paper's own inputs, the change would be +0.694 539, which is +1.78 kHz; for 1¹S, 2¹S and 2¹P, from the singlet paper's inputs, −66.4, −4.48 and −0.14 kHz. For 2³S this is 1.2 % of the 0.477 MHz anomaly; it does not explain it.
- **What is NOT claimed.** That PYP16 is in error. The printed form may be right for a reason I do not see (for example a convention for the "high-energy" part that differs from the total hydrogen result). The form with π is stored in `e6_recoil_vii_23S.json` under a key that says it is not compared, and it enters no row of the table.
- **What would settle it:** an independent reading of PYP16's eqs. (55) and (56) and of the two hydrogen results by the blind checker (R3c) and by the expert. A second place in the review gives the same hydrogen coefficient: its table of recoil corrections lists (4 ln 2 − 7/2)(πZα) in units of (Zα)⁵/(πn³)(m/M)m, with −7.38 kHz for hydrogen 1S (lines 5424 to 5425). Not understood: the 2³P residual above (1.3 × 10⁻⁴, larger than rounding of the printed inputs explains).
- **For the owner:** if this is confirmed, POLICIES.md asks for private disclosure to the authors before publication. This note is in a public repository; I have contacted nobody. Please decide how to handle it.

### 19g. What the mα⁶ recoil row still needs, items for the owner, and the plan for the next run (replaces the plan of 18h)

- **The six parts that are not computed** (PYP16's final formula, lines 857 to 928 of `herecoil.tex`; my reading, not checked blind):
  - **E_i to E_iv** (published 1.190 05, 0.044 46, 0.025 11, 0.018 48). One for each second-order sum of the infinite-mass correction: with H_R, H_B, H_C and H_D, which are this project's E′_A, E_B, E_C and E_D. Each holds the change of that sum under P⃗²/2 (one term with P⃗²/2 − δ_M E between two resolvents, one with the perturbed reference state). That part is the derivative in x of the existing sum for H + xP⃗²/2, and the method of run 12 gives it once the intermediate spaces are built at ±x. The first three also hold 2⟨δ_M H_X (E − H)⁻¹ H_X⟩ with the recoil part of the operator, δ_M H_R, δ_M H_B, δ_M H_C: new operators, not transcribed yet.
  - **E_v** (published −58.048 06): 27 terms, each a constant times δ_M⟨Q_i⟩ with i ≤ 30, the change of an expectation value under P⃗²/2. Run 2's operators at run 12's perturbed states give them, if PYP16's Q₁ to Q₃₀ are P06's; that must be checked operator by operator. Two of the 27 exist: δ_M⟨Q₁⟩ and δ_M⟨Q₉⟩ (19e).
  - **E_vi** (published 56.945 69): expectation values of 35 operators in the unperturbed state. Nineteen are new (Q₃₁ to Q₅₀ without Q₃₃; PYP16's second table of operators, label `oprsQ2`); most of them hold the total momentum P⃗ = p⃗₁ + p⃗₂.
  - E_v and E_vi cancel to 2 %: their sum is −1.102 37. With E_i to E_iv the six parts sum to 0.175 72, which is 0.45 kHz.
- **Where that leaves the row.** The published −0.030 MHz is −29.91 kHz: −30.36 kHz from E_vii and +0.45 kHz from the other six parts. Our E_vii agrees with the published one. A value for the row needs all seven.
- **Items for the owner** (decisions, not work an agent can do):
  1. **Scope, open since run 10:** does the gate need the six remaining parts of the mα⁶ recoil row? They are 0.45 kHz together, below half a unit of the row's last printed digit, and they are several runs of work (new operators, new target records).
  2. **The factor π of 19f:** who reads PYP16's eqs. (55) and (56) independently, and how the question is handled under POLICIES.md if it is confirmed.
  3. **Target records.** K19's a₁ (the y of this run) and PYP16's Tables 1 and 2 have no target record and no blind re-transcription. With them, y and the 27 terms of E_v could be rows of the table.
  4. **The rule for y was written knowing the published row and K19's a₁.** Its u came out large because one of its own directions (r₁₂ on four low rungs) moved y by 2.7 %; the value was not chosen after seeing that, and u was not made smaller when a diagnostic pair showed that the step does not persist (19c).
- **Plan for the next run.**
  1. **y in a family with r₁₂ on the rungs, under a new rule written before its runs.** Start from this run's diagnostic family (r₁₂ on the rungs with α < 32). Directions: the cut for r₁₂ (α < 32, < 128, all rungs); a second power of r₁₂ on the low rungs; Ω_bulk = 5 and 6; Ω_S = 10; the ladder. Guards: the sum rule's derivative against the run's own S basis (19c), and the scaling test in the same family, where the answer is known and which now limits u at 8 × 10⁻⁵. A family of 870 functions at 14 rungs takes 690 s per run with four at a time.
  2. **The Bethe logarithm:** when the tables of R3a exist, apply the rule in the docstring of `bethe_family_spark.py`, push the value, then compare. A sharper ln k₀ shrinks u(c₀) from 1.4 × 10⁻⁴ MHz to about 10⁻⁵.
  3. **The mα⁶ recoil row**, if the owner says the gate needs it: E_v first (27 derivatives of existing operators), then the new operators of E_vi, then E_i to E_iv.
  4. Optional, as before: E_D at Ω_D = 10; the noisy Ω = 18 row of E_Q; the point quantities in long double for E′_A at Ω ≥ 14.

## 20. Run 14 (2026-12-16): y in a family with r₁₂ on the rungs, under a new rule; three things read in the literature; PYP16's formula for E_v

Preregistered work; all numbers are **estimates**. Not blind: everything of run 13, K19's printed a₁ and PYP21's −0.800 MHz were known to the agent. The code and the rule were pushed (536fca1, 09:36:36 UTC) before any of the new runs was started (09:36:39); our numbers were pushed before `compare_w2.py` was run on them. The order of events is in 20c.

### 20a. Why this run, and the rule (docstring of `recoil_y2.py`), fixed in 536fca1 before any of its runs

- **No commit of the owner** since run 13, and the tables of R3a do not exist. So item 1 of the plan of 19g: y once more, in a family that has r₁₂ on the rungs from the start.
- **Families.** All at 14 rungs, on the common ladder of run 13 (ratio 2 from 1/2, product rungs a ≤ 4, b ≤ 3, Ω_sec = 3, 320 bits, κ = ±1/100), with Ω_bulk = 4 and Ω_S = 8 unless said:
  - c32: one power of r₁₂ on the rungs with α < 32 (six rungs; 870 functions). This is run 13's diagnostic pair, stored and seen; it was not run again.
  - c128: r₁₂ on the rungs with α < 128 (eight rungs; 950 functions). New.
  - c32x: c32 with Ω_bulk = 5 (912 functions). New.
  - c32s: c32 with Ω_S = 10 (411 S functions). New.
  - q32, optional: a second power of r₁₂ on the rungs with α < 32 (1110 functions). New.
- **Value:** y of c128. **u:** twice the step of the cut (c128 against c32), twice the step of the bulk sets, of the S state, and of the second power if q32 is stored when the rule is applied; and three terms taken from run 13's stored runs and not measured again: twice the whole change of the ladder from 14 to 22 rungs (the value is taken at 14 rungs), the step in κ, and the error of the scaling test t22 in full.
- **No value** if a required run is missing at 10:30 UTC; if the sum rule's derivative of c128 lies more than 0.15 % from Z dQ₁ of its own S basis; or if a solver check of c128 is above 10⁻³⁰.
- **Which y is the project's:** the new one only if its u is smaller than run 13's (3.76 × 10⁻⁴). `compare_w2.py` reads that choice from `recoil_y2.e5_recoil_source()` and lists the other row beside it as a cross-check. Fixed in the same commit.
- **Chosen knowing run 13's numbers:** the guard of 0.15 % (the families that misled run 13 are 0.30 to 0.49 % off by this measure, c32 is 0.03 % off), and the family c32 as the starting point.
- **Not measured in the new family, and why:** the ladder and the scaling test need 22 rungs, which is 1190 functions here, about 30 minutes for each run; the pair for the step in κ would be one more pair of 12 minutes. The three terms are 1.7 × 10⁻⁶, 1.2 × 10⁻⁶ and 8.0 × 10⁻⁵, so the scaling test is by far the largest, and it is a proxy: scaling moves every energy, p⃗₁·p⃗₂ does not.

### 20b. The runs, and y by the rule (`recoil_y_runs/run14_*.json`, `e5_recoil_run14_23S.json`, `.txt`)

The last column is the sum rule's derivative, [D(+κ) − D(−κ)]/(2κ), relative to Z dQ₁ of the run's own S basis (0.054 547 8 at Ω_S = 8, 0.054 620 3 at Ω_S = 10); its exact value is zero.

| family | what differs from c32 | N_P | N_S | y = Δ ln k₀/2κ | step from c32 | sum rule's derivative |
|---|---|---|---|---|---|---|
| c32 | (r₁₂ on six rungs; run 13's pair) | 870 | 235 | 0.004 788 013 7 | | −0.032 % |
| c128 | r₁₂ on eight rungs | 950 | 235 | **0.004 774 750 8** | −1.33 × 10⁻⁵ | −0.081 % |
| c32x | Ω_bulk = 5 | 912 | 235 | 0.004 786 928 1 | −1.09 × 10⁻⁶ | −0.011 % |
| c32s | Ω_S = 10 | 870 | 411 | 0.004 800 726 2 | +1.27 × 10⁻⁵ | −0.007 % |
| q32 | a second power of r₁₂ on the six rungs | 1110 | 235 | 0.004 786 159 6 | −1.85 × 10⁻⁶ | −0.0015 % |

- **Every guard holds.** The sum rule's derivative of c128 is 0.081 % below Z dQ₁ of its own S basis (guard 0.15 %). Its solver checks are at 5.6 × 10⁻³² (guard 10⁻³⁰). All eight new runs were stored at 10:15:03 UTC, so q32 is in u.
- **Value by the rule: y = 0.004 774 751 (the row c128), u = 1.41 × 10⁻⁴.** The terms of u: the cut 2.65 × 10⁻⁵; the bulk sets 2.2 × 10⁻⁶; the S state 2.54 × 10⁻⁵; the second power 3.7 × 10⁻⁶; and from run 13's runs the ladder 1.7 × 10⁻⁶, κ 1.2 × 10⁻⁶ and the scaling test 8.05 × 10⁻⁵.
- **u is 3.0 % of y** (run 13: 7.8 %), and 57 % of it is the scaling test of run 13's family. Without that term u would be 6.1 × 10⁻⁵.
- **It replaces run 13's y** (0.004 787 352, u 3.76 × 10⁻⁴) as the project's, by the criterion fixed first: its u is 2.7 times smaller. The two differ by 1.26 × 10⁻⁵, a thirtieth of run 13's u.
- **Not as I expected: the family the rule takes its value from passes the sum-rule test worst.** By that test, the one with a known answer, the order is q32 (0.0015 %), c32s, c32x, c32 and last c128 (0.081 %). And y of c128 lies 1.1 to 1.3 × 10⁻⁵ below the three other families with the same S state, which agree among themselves to 1.9 × 10⁻⁶. When I saw this (09:53) I took the step for an artifact of the cut, like the larger one of run 13.
- **A diagnostic pair outside the rule says the step is real (20d).** With r₁₂ on ten rungs y is the same as with eight, to 9 × 10⁻⁸, and so is the sum rule's derivative. So the cut is converged at eight rungs, and the rule's family is the right one in that direction. Its sum-rule residual of 0.08 % must then come from the other directions; each of them, measured at six rungs, brings the sum rule closer.
- **The value is not changed by any of this.** The rule fixed the family before its runs, and u holds twice each step.
- **The cut for r₁₂ converges, but not step by step.** y at 14 rungs with r₁₂ on no, four, six, eight and ten rungs: 0.004 788 18, 0.004 916 25, 0.004 788 01, 0.004 774 75, 0.004 774 66. Both things run 13 saw were misleading: the large step at four rungs, and the agreement of six rungs with none to 1.7 × 10⁻⁷. Why four rungs do harm is still not understood.
- **The S state matters as much as the cut, with the other sign.** Ω_S 8 → 10 moves y by +1.271 × 10⁻⁵; in run 13's family it was +1.273 × 10⁻⁵, so this step does not depend on the P basis. The next step (Ω_S = 12) is not measured. It is the largest open direction after the scaling term.
- **For information, not a comparison:** K19's printed a₁ is 0.004 785 558. The rule's value lies 1.08 × 10⁻⁵ below it; q32 lies 6.0 × 10⁻⁷ above it, c32x 1.4 × 10⁻⁶ above, c32 2.5 × 10⁻⁶ above, c32s 1.52 × 10⁻⁵ above. **Seen, and used for nothing:** c32 plus all five measured steps (cut, bulk sets, S state, second power, ladder) is 0.004 783 7, which is 1.9 × 10⁻⁶ below a₁. That is arithmetic on steps measured one at a time, not a value; I did it after the rule was applied, and a later rule that adds steps would be written knowing it.
- Costs (seconds, one core each, four at a time): c128 1008; c32x 855; c32s 870; q32 1421.

### 20c. The mα⁵ recoil row and the comparison (`e5_recoil_run14_23S.json`, `compare_w2_output.txt`), and the order of events (UTC)

- **E^(5,1), helium minus He⁺(1s), = c₀ + c₁y = −0.799 704 3 MHz (u 4.9 × 10⁻⁴).** c₁y = −0.011 785 8 MHz. u = u(c₀) + |c₁| u(y) = 1.41 × 10⁻⁴ + 3.49 × 10⁻⁴.
- **Comparison** (run at 10:15:33, after 7159665 was pushed at 10:15:30): against PYP21 Table 6's −0.800 MHz the difference is +2.96 × 10⁻⁴ with U = 9.9 × 10⁻⁴ (the reference's half last digit plus our u): **agree**. U is twice the reference's half last digit (run 13: three times). With this u the row would "agree" for any y between 0.0045 and 0.0053.
- **Run 13's row stays in the table as a cross-check** ("E^(5,1), run 13": −0.799 735 4, u 1.07 × 10⁻³, agree). The two rows differ by 3.1 × 10⁻⁵ MHz.
- **Where the table stands. Twenty-one rows have a value: twenty agree, one (the oldest E′_A cross-check) is in between. One row, the mα⁶ recoil row, has no value;** one of its seven parts is compared (19e). This is not a gate decision.
- **What limits the row now:** |c₁| u(y) = 3.5 × 10⁻⁴ MHz, of which 2.0 × 10⁻⁴ is the scaling-test term; and u(c₀) = 1.4 × 10⁻⁴ MHz, which is u of our ln k₀ (R3a).

Order of events:

1. 09:29 to 09:34: journal, task entry, section 19, the code to reuse. No owner commit since run 13; no tables of R3a.
2. 09:34 to 09:36: `recoil_y2.py` with the rule, the change in `compare_w2.py`, the test file (4 passed, 1 skipped). 09:36:36, commit 536fca1. 09:36:39: the queue of eight runs started, four at a time (c128 and q32 first).
3. 09:38 to 09:41: the 2021 review and CODATA 2010 downloaded and read; the second check of H₈ and H₉ (71cd5b3, 09:42).
4. 09:53:30: c128 read (y, its step and its sum rule). 09:55 to 09:59: PYP16 downloaded again (same SHA-256); its final formula, both tables of operators and Table 3 read; E_v re-assembled from the paper's printed inputs (f2d4c3d, 09:59).
5. 10:00:25: q32 read. 10:08:00: c32x read. 10:08:24: one diagnostic pair outside the rule started (20d). 10:15:03: the last run stored.
6. 10:15:11: the rule applied (`recoil_y2.py --assemble`). 10:15:30: 7159665 pushed, our y and the row. 10:15:33: `compare_w2.py`; its table is in e2966bc (10:16:08).
7. 10:16 to 10:28: the fast tests on the final code and stored files (a first start at 10:08 was stopped at 10:16: it had loaded the table test before the comparison changed the table). 10:27:44: the diagnostic pair read (20d).
- The rule names 10:30 as the time at which it is applied. It was applied at 10:15:11, when every run it names, the optional pair included, was stored; no later run could have changed its outcome.

### 20d. One diagnostic pair outside the rule: r₁₂ on ten rungs (`recoil_y_runs/diagnostic_run14_c512_*.json`)

- **Why.** The step of the cut (−1.33 × 10⁻⁵) came with a worse sum rule, as the misleading step of run 13 had. So one more point in that direction, beyond the rule's value.
- Started at 10:08:24, after c128, q32 and c32x had been read and before the rule was applied (10:15:11); finished and read at 10:27:44, after the comparison (10:15:33). No rule reads it; one test does.
- **The family c128 with r₁₂ on the rungs with α < 512** (ten rungs; 1030 functions; 1150 s for each run): y = 0.004 774 659 4. That is 9.1 × 10⁻⁸ below c128 and 1.335 × 10⁻⁵ below c32. Its sum rule's derivative is 0.0805 % below Z dQ₁ of its own S basis (c128: 0.0806 %). Solver checks 5.6 × 10⁻³².
- **Reading.** The cut for r₁₂ is converged at eight rungs to 10⁻⁷. The rule's term for it (twice the step from six to eight rungs, 2.65 × 10⁻⁵) is therefore generous, and the value's family is not an outlier of the cut. The sum-rule residual of 0.08 % stays, so it belongs to the bulk sets, the powers of r₁₂ and the S state, not to the cut.
- **It changes no value and no u.** For information, not a comparison: it lies 1.09 × 10⁻⁵ below K19's a₁, like c128.

### 20e. Three things read in the literature while the runs were going (no number of ours changes)

- **The formula for the mα⁵ recoil row is printed in a later review.** Run 12 read E^(5,1) = 2⟨H⁽⁵⁾ (E − H)⁻¹′ δ_M H⟩ + ⟨δ_M H⁽⁵⁾⟩ by the pattern of the printed E^(4,1), because PPY17 prints only δ_M H⁽⁵⁾ (18a). Yerokhin, Patkóš and Pachucki, Symmetry **13**, 1246 (2021), arXiv:2107.06134v1 (`heatom5b_submitted.tex`, lines 935 to 939; e-print SHA-256 58ea5138…08b41af0, downloaded 2026-12-16; v1 is the only version; my transcription, not checked blind) prints this form as its E_M⁽⁵⁾, with δ_M H = P⃗²/2M (its eq. label `eq:27`) and the same δ_M H⁽⁵⁾. So that reading no longer rests on a pattern and on the hydrogen check alone.
- **One sign in that review differs from ours.** Its line 959 prints δ_M ln k₀ = 1 + δ_{p₁p₂} ln k₀. This project uses δ_M ln k₀ = −1 + y (18a): the scaling part is −1, because every energy is multiplied by the reduced mass. With −1 the formula equals the hydrogen recoil results identically, K19 writes the same split (β_M = β_∞ + ln(μ/m_e) + a₁ m_e/M), and the published row is reproduced. With +1 the row would move by 2c₁ = −4.9 MHz. I read the printed sign as a misprint or as a different convention; it is noted for the blind checker and is not a claim.
- **The open question of 19f, with a second source and now for the whole of H₉.** Run 13 could set only the vacuum-polarization part of the printed H₉ against a hydrogen result, because the review it used prints an older numerical value for the electron-line part. CODATA 2010 (Mohr, Taylor and Newell, Rev. Mod. Phys. **84**, 1527 (2012), arXiv:1203.5425v1, `paper.tex`; e-print SHA-256 0196d65d…cf101a2c, downloaded 2026-12-16; my transcription, not checked blind) prints both hydrogen results in closed form:
  - pure recoil (eq. labels `err60etc` and `errd60s`, lines 973 to 986): E_R = (m_e/m_N)(Zα)⁶/n³ m_e c² [D₆₀ + …] with D₆₀ = 4 ln 2 − 7/2 for nS states;
  - radiative recoil (eq. label `radrec`, lines 1765 to 1775): E_RR = (m_r³/m_e²m_N) α(Zα)⁵/(π²n³) m_e c² [6ζ(3) − 2π² ln 2 + 35π²/36 − 448/27 + …] for l = 0.
  - Divided by π², the bracket of E_RR is term by term the bracket that PYP16 prints in H₉ (numerically −1.364 490). So the comparison now covers all of H₉.
  - **The check** (`w2_formulas.e6_recoil_contact_codata_check`, exact, SymPy; one test): on hydrogen-like 1s, where ⟨δ³(r)⟩ = Z³/π, the printed H₈ and the whole printed H₉ each give the hydrogen result divided by π.
  - This is one more fact for the reader who will judge 19f. **It is still not a claim of an error**, nothing was compared, and E_vii of 19e is unchanged. The size if the π belongs there is as in 19f: −5.82 kHz in the 2³S row.

### 20f. PYP16's formula for E_v as code, checked on the paper's own numbers (no number of ours)

- **Why now.** E_v is the part of the mα⁶ recoil row that the next run can compute (20g), and its formula has 27 coefficients to transcribe. Done while the y runs were going.
- **The formula** (`w2_formulas.e6_recoil_ev_coefficients`; PYP16, `herecoil.tex`, eq. label `Ev`, lines 893 to 906; my transcription, not checked blind): E_v = Σ c_i δ_M⟨Q_i⟩ over Q₁, Q₃, Q₄, Q₆ to Q₉ and Q₁₁ to Q₃₀, with coefficients that hold Z, the energy E and the Breit energy E⁽⁴⁾.
- **The check** (`recoil_e6_v_formula_check.py`, `recoil_e6_v_formula_check_output.txt`; three tests). With the paper's own printed δ_M⟨Q_i⟩ (its first table of operators), E and E⁽⁴⁾, all typed by me in this run, the formula gives −58.048 060 8 for 2³S and −52.977 209 8 for 2³P. Printed in its Table 3: −58.048 06 and −52.977 21. The differences are −7.6 × 10⁻⁷ and +2.2 × 10⁻⁷; rounding of the 27 printed inputs allows 2.5 × 10⁻⁵.
- **What it settles.** The transcription of the 27 coefficients. That E⁽⁴⁾ in the formula is the printed Breit expectation value (−2.164 477 972 for 2³S; ours is −2.164 478 00, section 8). And that Table 3 lists E_v of the atom itself, with nothing subtracted for He⁺(1s): the paper's hydrogen appendix shows that E_i to E_vi together are Z⁶(1/2n⁶ − 1/n⁵ + 3/8n⁴ + 1/8n³) for a hydrogen-like nS state, which vanishes for n = 1 (eq. label `D31`).
- **What it is not:** a comparison of a number of ours. Our own δ_M⟨Q_i⟩ exist for Q₁ and Q₉ only. **Seen by the agent in this run:** both tables of operators of PYP16 in full, that is all printed ⟨Q_i⟩ and δ_M⟨Q_i⟩ of 2³S and 2³P, and Table 3. Tables 1 and 2 have no target records.

### 20g. Items for the owner, and the plan for the next run (replaces the plan of 19g)

- **Items for the owner** (decisions, not work an agent can do):
  1. **The rule of this run was written knowing run 13's numbers, K19's a₁ and the published row.** Its guard of 0.15 % and its starting family were chosen from them (20a).
  2. **Three terms of u are taken from run 13's family and were not measured again** in the family with r₁₂ on the rungs: the ladder, κ, and the scaling test. The scaling test is 57 % of u and is a proxy. Whether it belongs in u in full, as run 13's rule decided, is a judgment.
  3. **The rule's value family passes the sum-rule test worst of the five** (20b), and a diagnostic pair run outside the rule supports it all the same (20d). The value and u are as the rule fixed them.
  4. **Scope, open since run 10, and what I decided for the case of no answer.** Runs 10 to 13 waited for the owner's word before starting the rest of the mα⁶ recoil row. After this run nothing else in R3 is left that the cloud sandbox can do: y is as sharp as the reference's rounding, and ln k₀ waits for R3a on the Spark. The task's "Do" names the recoil terms "as the reference includes them". R3 has cost $269 in thirteen logged runs; W2's cap is $3,000. So unless the owner says the gate does not need that row, the next run starts it, E_v first. To stop that, say so in the task entry, or set R3 to `blocked`.
  5. **The factor π of 19f** now has a second source and covers all of H₉ (20e). It still needs an independent reading, and a decision under POLICIES.md if it is confirmed. I contacted nobody.
  6. **Target records.** K19's a₁ and PYP16's Tables 1 and 2 have none. With them, y and the 27 terms of E_v could be rows of the table.
  7. R3a (the Bethe logarithm on larger bases) is still needed for the sharp ln k₀; it would also take u(c₀) of the recoil row from 1.4 × 10⁻⁴ MHz to about 10⁻⁵.
- **Plan for the next run.**
  1. **E_v of the mα⁶ recoil row** (published −58.048 06; it cancels against E_vi = +56.945 69 to 2 %). It needs the 27 derivatives δ_M⟨Q_i⟩. `recoil_e5.solve_at` already gives the state of H + x P⃗²/2 at x = 0, ±h, ±2h as an object that the operator codes of H3 and H5 accept (`helium/checks/h5/run_h5.run_one(st, n)` takes about a minute at Ω = 12; H3's code for Q₃, Q₆, Q₇, Q₉, Q₁₈, Q₂₅). So it is mostly existing code at five states. Write the rule before the rows (Ω = 8, 10, 12; a quadrature-order step; the scaling law under H + tT as a check with a known answer for every operator); push E_v before `compare_w2.py`; then a row "E_v of E^(6,1)" against PYP16 Table 3. Cautions: the largest terms are of order 30 to 70, so each δ_M⟨Q_i⟩ is needed to about 10⁻⁷; H5's double-precision quadratures lose digits above Ω = 14 (8b); check PYP16's Q₁ to Q₃₀ against P06's operator by operator; and the printed δ_M⟨Q_i⟩ have been seen.
  2. **E_vi:** nineteen new operators (Q₃₁ to Q₅₀ without Q₃₃), most with P⃗ = p⃗₁ + p⃗₂, in the unperturbed state.
  3. **E_i to E_iv:** the change of the four second-order sums under P⃗²/2, and three new operators δ_M H_R, δ_M H_B, δ_M H_C.
  4. **ln k₀** by its rule (docstring of `bethe_family_spark.py`) when the tables of R3a exist; push the value, then compare.
  5. **y:** no further run is planned. If the row should be sharper than the reference's rounding: the scaling test at 22 rungs in a family with r₁₂ on eight rungs (1270 functions, more than 30 minutes for each run, so a job for the Spark), Ω_S = 12, and the bulk sets and the second power of r₁₂ measured at eight rungs.

## 21. Run 15 (2026-12-16): E_v of the mα⁶ recoil row, with the nuclear kinetic energy split into a stretching part and a mass-polarization part; PYP16's formula for E_vi

Preregistered work; all numbers are **estimates**. Not blind: PYP16's Table 3 and both of its operator tables, with every printed δ_M⟨Q_i⟩, were known to the agent (run 14 typed them). The code and the rule were pushed (4af369a, 10:48:24 UTC) before any production row was started (10:48:27); our number was pushed before `compare_w2.py` was run on it. The order of events is in 21d.

### 21a. Why this run, the method, and the rule (docstring of `recoil_e6_v.py`), fixed in 4af369a before any production row

- **No commit of the owner** since run 14, and the tables of R3a do not exist. So item 1 of the plan of 20g, as run 14 announced: the mα⁶ recoil row, E_v first.
- **E_v = Σ c_i δ_M⟨Q_i⟩** over 27 operators (PYP16, eq. label `Ev`; the coefficients are run 14's `w2_formulas.e6_recoil_ev_coefficients`). δ_M⟨Q_i⟩ is the first-order change of ⟨Q_i⟩ under H + x P⃗²/2.
- **The operators, read against P06's Table I line by line** (PYP16, `herecoil.tex`, table label `oprsQ`, lines 1916 to 1947; e-print SHA-256 88eda9fe…0965a9ba, downloaded again in this run): Q₁ to Q₃₀ are the same operators with the same numbers, with one exception. PYP16's Q₆ is 4π p⃗ δ³(r) p⃗, which this project calls Q6T; P06's Q₆ = 4π δ³(r) P² vanishes for a triplet. An exact test beside the reading: the 27 coefficients of E_v are the derivatives of P06's E_Q for a triplet (`w2_formulas.eq_first_order`, σ = 1) with respect to its operators, one by one, at fixed E and E⁽⁴⁾. So E_v is E_Q with every ⟨Q_i⟩ replaced by δ_M⟨Q_i⟩.
- **The method: split the perturbation.** P⃗²/2 = T + p⃗₁·p⃗₂, with T the electrons' kinetic energy. To first order the two parts add:
  - **T only stretches the atom.** Under H + tT every length is multiplied by 1 + t, exactly. So d⟨Q_i⟩/dt = −d_i⟨Q_i⟩, where d_i is the number of inverse lengths in Q_i (from 1 for 1/r to 5 for p₁² (1/r₁) p₂²; the table `DIMENSIONS`). This part needs the unperturbed ⟨Q_i⟩ only, and H3 and H5 stored them on bases up to Ω = 18. **Scaling part: S = −Σ c_i d_i ⟨Q_i⟩.**
  - **p⃗₁·p⃗₂ is the mass polarization.** For 2³S its sum M is 0.13 % of S (21b). It is computed: the state of H + κ p⃗₁·p⃗₂ in the fixed basis at κ = 0, ±h, ±2h (h = 1/100; exact matrix P⃗²/2 − T), the 27 operators at each state with the codes of H3 and H5, and the five-point derivative K_i = d⟨Q_i⟩/dκ. **Mass-polarization part: M = Σ c_i K_i.**
  - **E_v = S + M.**
- **Why not as run 12 did** (the whole derivative in x by differences in the fixed basis): a fixed basis cannot follow the stretching exactly. Run 12 measured that with its scaling check and put it into u. Here the stretching part is exact and differences are used only for the small part. The test row at Ω = 6 shows how much this matters: there a derivative in t by differences is wrong by 10⁻⁵ to 10⁻² of ⟨Q_i⟩, depending on the operator.
- **A check with a known answer, in every row and for every operator:** the states of H + tT at t = ±1/1000 in the same basis. For an exact state ⟨Q_i⟩(t)(1 + t)^{d_i}/⟨Q_i⟩(0) = 1. The row stores how far a derivative by differences is from that. It tests the operator codes on a perturbed state and the table of d_i.
- **The rule.**
  - Production rows: Ω = 8, 10, 12 (235, 411, 658 functions). Quadrature orders 14 (the operators of H3) and 10 (those of H5), as for the stored unperturbed values; 10 and 8 at κ = ±h for the quadrature step.
  - S: one row for each stored basis, Ω = 10 to 18, each with its own E and E⁽⁴⁾ of run 2. Value: Ω = 18, the largest basis, as run 2's rule for E_Q. u(S) = twice |S(18) − S(16)|.
  - M: one row for each of Ω = 8, 10, 12, with the coefficients of Ω = 18. Value: Ω = 12. u(M) = twice |M(12) − M(10)|, plus Σ|c_i| times: the change of K_i with the quadrature order; 4h² times the difference between the five-point and the three-point formula (this assumes that the Taylor coefficients of ⟨Q_i⟩ in κ do not grow from the third to the fifth); and the scaling check's relative error applied to K_i.
  - E_v = S(18) + M(12), u = u(S) + u(M).
  - No value if a row of Ω = 10 or 12 is missing; if a quadrature check of the Ω = 12 row at κ = 0 is off by more than 10⁻⁸; if the five-point dE/dκ differs from the exact ⟨p⃗₁·p⃗₂⟩ by more than 10⁻⁹; or if an unperturbed value of that row differs from the stored one of H3 or H5 by more than 10⁻⁹.
  - Reported and not in u: the scaling check in full; and twice the last step of each K_i, summed without cancellation.
  - Compared after our number is pushed: E_v against PYP16 Table 3. The 27 values δ_M⟨Q_i⟩ are stored; the printed ones have no target record and are not compared.
- **Seen by the agent before the rule was pushed:** PYP16's Table 3 and both operator tables in full; runs 2 and 12; one test row at Ω = 6 (338 s; unperturbed values equal to the stored ones to 10⁻¹⁴; Hellmann–Feynman −10⁻¹⁰; K_i of the size the printed tables imply); and the two slow tests at Ω = 3.
- **Seen after the push and before the rows were read (10:51:45):** the rows of S. With the published E_v this told me what M would have to be (about −0.0750). It changed nothing: the rule was fixed and the rows were running.

### 21b. The rows, and E_v by the rule (`recoil_e6_v_rows/o*.json`, `e6_recoil_v_23S.json`, `.txt`)

The scaling part from the stored unperturbed values (no new computation):

| Ω | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|
| S | −57.973 069 514 | −57.973 069 972 | −57.973 070 043 | −57.973 070 029 | **−57.973 070 516** |

The mass-polarization part, new in this run:

| Ω | functions | M = Σ c_i K_i | step | Hellmann–Feynman | largest scaling error (relative) | seconds |
|---|---|---|---|---|---|---|
| 8 | 235 | −0.075 036 120 | | −9.6 × 10⁻¹¹ | 4.5 × 10⁻⁴ (Q6T) | 692 |
| 10 | 411 | −0.074 989 879 | +4.62 × 10⁻⁵ | −9.6 × 10⁻¹¹ | 1.3 × 10⁻⁵ (Q6T) | 868 |
| 12 | 658 | **−0.074 991 601** | −1.72 × 10⁻⁶ | −9.6 × 10⁻¹¹ | 1.8 × 10⁻⁷ (Q₂₄) | 1152 |

- **Every guard holds.** In the row of Ω = 12: the quadrature checks at κ = 0 are below 6 × 10⁻¹² (guard 10⁻⁸); the five-point dE/dκ is 9.6 × 10⁻¹¹ below the exact ⟨p⃗₁·p⃗₂⟩ (guard 10⁻⁹; the same in all three rows, so it is the five-point formula's own error for E); the unperturbed values equal the stored ones of H3 and H5 (guard 10⁻⁹).
- **Value by the rule: E_v = S(18) + M(12) = −58.048 062 1, u = 4.5 × 10⁻⁶**, in units of α⁶m²/M. It is the atom's own E_v (−148.48 kHz); in the row it cancels against E_vi.
  - S = −57.973 070 5, u(S) = 9.7 × 10⁻⁷ (twice the step from Ω = 16 to 18).
  - M = −0.074 991 6, u(M) = 3.5 × 10⁻⁶: basis 3.44 × 10⁻⁶ (twice the last step); quadrature 1.3 × 10⁻⁸; difference formula 5.4 × 10⁻⁸; scaling in proportion 4.8 × 10⁻⁹.
- **M is 0.13 % of S.** Operator by operator the ratio is anything but uniform: K_i is 0.05 % of d_i⟨Q_i⟩ for Q₁ and five times d_i⟨Q_i⟩ for Q₂₄ (whose unperturbed value is small). The script's docstring first said "about 1 %"; that was a guess, and the sentence is corrected in 075cc89. No rule text changed.
- **The step of S from Ω = 16 to 18 is the noise of the Ω = 18 quadratures, not basis convergence.** S moves by 1.4 × 10⁻⁸ from 14 to 16 and by −4.9 × 10⁻⁷ from 16 to 18. Run 2 saw the same in E_Q (8b). The rule takes the largest basis, as run 2's did, and u(S) holds the step.
- **The basis steps of M.** From 8 to 10 the step is nearly all Q₂₂ = p⃗₁ (1/r₁²) p⃗₁ (+4.3 × 10⁻⁵) and Q₁ (+1.2 × 10⁻⁵). The step from 10 to 12 is 27 times smaller.
- **The scaling check** (the known answer). At Ω = 12 a derivative in t by differences is right to between 1.6 × 10⁻¹⁴ (Q₇) and 1.8 × 10⁻⁷ (Q₂₄) of ⟨Q_i⟩; at Ω = 8 the worst is 4.5 × 10⁻⁴. All 27 operators pass, so the operator codes work on a perturbed state and the table of d_i is right (the slow test checks the table a second way, by stretching a small basis exactly).
- **Reported and not in u.** With the scaling check in full, u would grow by 3.8 × 10⁻⁷: at Ω = 12 even run 12's direct method would have been good enough; at Ω = 8 it would not. Twice the last step of each K_i, summed without cancellation: 5.7 × 10⁻⁶ (the rule's basis term, with cancellation, is 3.4 × 10⁻⁶).
- **The 27 values δ_M⟨Q_i⟩** are in `e6_recoil_v_23S.json` and, with d_i, c_i, ⟨Q_i⟩, K_i and u, in the `.txt` file. The three largest terms of E_v are −66.90 (Q₂₂), +36.28 (Q₁₁) and −30.33 (Q₁₅). **Seen, not compared:** PYP16's printed δ_M⟨Q_i⟩ (no target records). I looked down the column: ours round to the printed digits, except in the last digit of a few (Q₂₂: ours −66.901 955 8, printed −66.901 955).
- **Run 12's two derivatives, by the new method.** δ_M⟨Q₁⟩ = −49.748 907 01 (u 1.7 × 10⁻⁶); run 12 had −49.748 907 10 (u 8.9 × 10⁻⁶). δ_M⟨Q₉⟩ = −0.121 354 750 6 (u 8.7 × 10⁻¹⁰); run 12 had −0.121 354 755 8 (u 4.3 × 10⁻⁹). The second pair differs by 5.3 × 10⁻⁹, a little more than the two u together (5.2 × 10⁻⁹). The cause is known: run 12 took this derivative by a three-point formula with h = 10⁻⁴, whose own error is h²/6 times the third derivative, −3.9 × 10⁻⁹ from the stretching part alone; run 12's u held a term for it that came out slightly too small. In the mα⁵ recoil row this is below 10⁻⁸ MHz; that row is not changed.

### 21c. The comparison (`compare_w2_output.txt`; run after 075cc89 was pushed)

- **New row "E_v of E^(6,1)":** ours −58.048 062 1 (u 4.5 × 10⁻⁶) against PYP16 Table 3's −58.048 06. The difference is −2.1 × 10⁻⁶ with U = 9.5 × 10⁻⁶ (the reference's half last digit, 5 × 10⁻⁶, plus our u): **agree**. U is twice the reference's rounding.
- **Where the table stands. Twenty-two rows have a value: twenty-one agree, one (the oldest E′_A cross-check) is in between. One row, the mα⁶ recoil row, has no value.** Two of its seven parts are compared and agree: E_vii (run 13) and E_v. This is not a gate decision.
- **What this row does and does not say.** It tests 27 first-order changes of expectation values under the nuclear kinetic energy, with coefficients up to 8, to 10⁻⁵ (absolute) in a sum whose terms reach 67. It says nothing about E_vi, which cancels 98 % of it in the row, nor about the second-order parts E_i to E_iv.
- **Not blind.** I knew the published E_v and every printed δ_M⟨Q_i⟩ before the rule was written; after reading the rows of S (10:51) I also knew what M had to be for agreement.

### 21d. Order of events (UTC)

1. 10:33 to 10:40: journal, task entry, sections 19 and 20, the code to reuse. No owner commit since run 14; no tables of R3a. 10:38: PYP16 downloaded again (same SHA-256); its operator table read against P06's.
2. 10:40 to 10:48: `recoil_e6_v.py` with the rule, and the tests. One test row at Ω = 6 (10:41:50 to 10:47:29) and the two slow tests at Ω = 3. In the first slow run one tolerance of the linearity test was too tight for Q₂₄ (9.9 × 10⁻⁷ against 6.7 × 10⁻⁷, with h = 1/1000); I made the step 1/10000 and the tolerance relative to the derivative, and it passed. No code of the script changed for it.
3. **10:48:24: 4af369a pushed, the code and the rule. 10:48:27: the three production rows started.** 10:48:41 to 10:58:33: the fast tests, on that tree.
4. 10:49 to 10:51: PYP16's formula for E_vi as code (21e); 147c1e1 at 10:51:15.
5. 10:51:45: the rows of S read (stored values only; no new computation).
6. 10:59, 11:02 and 11:07: the rows of Ω = 8, 10 and 12 stored. I read the first two as they came (11:00, 11:03).
7. 11:03:32: one diagnostic row outside the rule started (Ω = 14; 21g).
8. **11:07:48: the rule applied. 11:08:10: 075cc89 pushed, our number. 11:08:20: `compare_w2.py`.** Its table is in 73e78f9 (11:09:37).
9. 11:13 to 11:16: the new slow test file in full (2 passed). 11:26:46: the diagnostic row read (21g). 11:27 to 11:31: these notes, the task entry, the claims and the journal; the new and changed test files in full on the final files (96 passed).

### 21e. PYP16's formula for E_vi as code, checked on the paper's own numbers (no number of ours)

- **Why now.** E_vi is the part that E_v cancels against (56.945 69 against −58.048 06), and its formula has 35 coefficients to transcribe. Done while the rows were running.
- **The formula** (`w2_formulas.e6_recoil_evi`; PYP16, `herecoil.tex`, eq. label `Evi`, lines 908 to 922; my transcription, not checked blind): expectation values in the unperturbed state of 35 operators, Q₁ to Q₂₈ of the first table and Q₃₁ to Q₅₀ without Q₃₃ of the second, with coefficients that hold Z, E, E⁽⁴⁾ and their first-order recoil changes δ_M E = ⟨P⃗²/2⟩ and δ_M E⁽⁴⁾, and three terms without an operator.
- **The check** (`recoil_e6_vi_formula_check.py`, `recoil_e6_vi_formula_check_output.txt`; five tests). With the paper's own printed ⟨Q_i⟩, E, E⁽⁴⁾, δ_M E and δ_M E⁽⁴⁾ the formula gives 56.945 675 3 for 2³S and 52.339 333 4 for 2³P. Printed in its Table 3: 56.945 69 and 52.339 33. The differences are −1.5 × 10⁻⁵ and +3.4 × 10⁻⁶; rounding of the printed inputs allows 6.6 × 10⁻⁵. This check is less sharp than run 14's for E_v (8 × 10⁻⁷), because the coefficients are larger.
- **The printed ⟨Q_i⟩ were taken from the LaTeX source by a script**, not typed. The same extraction returns all 54 values of δ_M⟨Q_i⟩ that run 14 typed by hand, without a difference. It is still one reading by the lead, with no target record.
- **An exact test beside it:** the terms of E_vi that hold δ_M E and δ_M E⁽⁴⁾ are the derivatives of P06's E_Q for a triplet with respect to E and E⁽⁴⁾, operator by operator. The one exception is the term without an operator: E_vi has −2E² δ_M E where the derivative of −E³/2 gives −(3/2)E² δ_M E.
- **What E_vi needs from this project** (my reading of the operator tables, PYP16 `oprsQ2` against PYP21 Table 4 as H5 coded it):
  - 33 of the 35 operators are computed by the codes of H3 and H5 already. PYP16's Q₃₁ to Q₅₀ carry the same definitions as PYP21 Table 4's, and `results_h5_23S.json` holds Q₃₁, Q₃₂, Q₃₄ to Q₃₉ and Q₄₂ to Q₅₀ on bases up to Ω = 18.
  - **Two operators are missing: Q₄₀ = p₁² p₂² P² and Q₄₁ = P² p₁ⁱ (rⁱrʲ + δⁱʲr²)/r³ p₂ʲ.** H5 left them out because they need third derivatives of the wave function. Their coefficients are 3/16 and −1/4; the printed values are 10.32 and 0.15.
  - **δ_M E⁽⁴⁾ is missing** (printed 0.089 185 018; its coefficient is ⟨Q₇⟩/2 = 0.134). The split of 21a applies: the stretching part is exact, term by term (p⁴ counts four inverse lengths, the other terms of H⁽⁴⁾ three). For the mass-polarization part, run 2's reduction of ⟨p₁⁴ + p₂⁴⟩ through the Schrödinger equation must be redone for H + κ p⃗₁·p⃗₂, or the expectation value taken directly.
  - δ_M E is run 12's ⟨P⃗²⟩/2 = 2.182 671 509.
- **Seen, not compared** (no target records; one test states it as a check of the mapping): our stored values at Ω = 18 of all 33 operators lie within 5.2 × 10⁻⁷ of PYP16's printed ⟨Q_i⟩ of 2³S; the printed rounding is 5 × 10⁻⁷, and the largest difference is Q₂₂'s. So PYP16's Q₃₁ to Q₅₀ are the operators H5 coded.
- **What it is not:** a comparison of a number of ours. E_vi is not computed.

### 21f. Items for the owner, and the plan for the next run (replaces the plan of 20g)

- **Items for the owner** (decisions, not work an agent can do):
  1. **The rule of this run was written knowing the published E_v and every printed δ_M⟨Q_i⟩.** The method (the split) was chosen for a stated reason, before any row; the thresholds of the guards were set from the stored checks of H3 and H5 and from one test row.
  2. **One term of u(M) rests on an assumption**, stated in the rule: that the Taylor coefficients in κ do not grow from the third to the fifth. It is 5.4 × 10⁻⁸, 1 % of u.
  3. **The scaling check is in u only in proportion** (applied to the small part K_i). In full it would add 3.8 × 10⁻⁷ at Ω = 12 (at Ω = 8 it would add far more: there single operators are off by up to 4.5 × 10⁻⁴).
  4. **Scope.** The owner has not said whether the gate needs the mα⁶ recoil row. Run 14 announced that the row would be started; this run did it. Two of the seven parts now have a value (E_v and E_vii). To stop the work, say so in the task entry or set R3 to `blocked`.
  5. **The factor π of 19f** is unchanged: it still needs an independent reading. I contacted nobody.
  6. **Target records.** PYP16's Tables 1 and 2 have none. With them the 27 values δ_M⟨Q_i⟩ of this run could be rows of the table.
  7. R3a (the Bethe logarithm on larger bases) is still needed for the sharp ln k₀.
- **Plan for the next run.**
  1. **E_vi.** Unperturbed values only. Needed: Q₄₀ and Q₄₁ (third derivatives: extend `helium/wavefunctions/hessian.py` by one order, or reduce p₁²p₂²P² with the Schrödinger equation and test one form against the other); δ_M E⁽⁴⁾ by the split of 21a; then the 35-term sum from the stored values of H3 and H5 at Ω = 10 to 18, under a rule written first. Push E_vi before `compare_w2.py`; row "E_vi of E^(6,1)". E_v + E_vi cancel to 2 %, so E_vi is needed to about 10⁻⁶ like E_v.
  2. **E_iv, E_ii, E_iii, E_i** (published 0.018 48, 0.044 46, 0.025 11, 1.190 05). Each holds the derivative of a second-order sum under P⃗²/2. The split applies there too: under H + tT a sum ⟨A (E − H)⁻¹ B⟩ with operators of three inverse lengths is multiplied by (1 + t)⁻⁵ exactly, so the stretching part of E_ii, E_iii and E_iv is −5 times this project's E_B, E_C and E_D, with no new computation (−5 E_D = +0.019 24, near the published E_iv; noted here before any work on it). What is new: the mass-polarization part (the sums at H ± κ p⃗₁·p⃗₂, which needs the matrix of p⃗₁·p⃗₂ on the Pᵉ and Dᵉ bases), and the terms with δ_M H_B and δ_M H_C (PYP16 eqs. (49), (50): (Z/2)(r⃗₁/r₁³ ± r⃗₂/r₂³) × P⃗). E_i (with H_R, whose terms have different dimensions, and δ_M H_R) is the largest and comes last.
  3. **ln k₀** by its rule (docstring of `bethe_family_spark.py`) when the tables of R3a exist; push the value, then compare.
  4. Optional: the M rows at Ω = 14 (988 functions; about 30 minutes) if u(M) should be smaller.

### 21g. One diagnostic row outside the rule: Ω = 14 (`recoil_e6_v_rows/diagnostic_o14.json`)

- **Why.** M has three rows, and its u is twice one step. Two cores were free once the rows of Ω = 8 and 10 were done. So one more basis, beyond the one the rule takes its value from.
- Started at 11:03:32, before the row of Ω = 12 was stored and before the rule was applied (11:07:48). Finished at 11:26:30 and read at 11:26:46, after the comparison (11:08:20). No rule reads it; one test does.
- **The row of Ω = 14** (988 functions; 1378 s): M = −0.074 991 476. That is 1.25 × 10⁻⁷ above the row of Ω = 12. The steps of M are now +4.62 × 10⁻⁵, −1.72 × 10⁻⁶ and +1.25 × 10⁻⁷. Its guards hold (quadrature checks below 6 × 10⁻¹², Hellmann–Feynman −9.6 × 10⁻¹¹, unperturbed values equal to the stored ones of Ω = 14). Its largest scaling error is 2.2 × 10⁻⁷ (Q6T).
- **Reading.** M is converged at Ω = 12 to about 10⁻⁷. The rule's basis term (3.4 × 10⁻⁶, twice the step before) is generous by a factor of about fourteen. With M of Ω = 14, E_v would be −58.048 061 99.
- **It changes no value and no u.** The table's row is the rule's: −58.048 062 1 (u 4.5 × 10⁻⁶).
- **For a later rule.** A row of Ω = 14 costs 23 minutes on one core here. After that E_v is limited by S, that is by the noise of H5's double-precision quadratures at Ω = 18 (9.7 × 10⁻⁷; the step from Ω = 14 to 16 is 1.4 × 10⁻⁸). The open item of 8b, those quadratures in higher precision, would remove it.

## 22. Run 16 (2026-12-16): E_vi of the mα⁶ recoil row: Q₄₀ without Cartesian third derivatives, Q₄₁ from the Hessian, δ_M E⁽⁴⁾ in three parts, and the 35-term sum

Preregistered work; all numbers are **estimates**. Not blind: PYP16's Table 3 and both of its operator tables, with the printed Q₄₀, Q₄₁ and δ_M E⁽⁴⁾, were known to the agent (run 15 typed them). The code and the rule were pushed (5b33bb0, 11:50:04 UTC) before any production row was started (11:50:07); our number was pushed before `compare_w2.py` was run on it. The order of events is in 22e.

### 22a. Why this run, what was missing, and the method (`recoil_e6_vi.py`)

- **No commit of the owner** since run 15, and the tables of R3a do not exist. So item 1 of the plan of 21f: E_vi.
- **E_vi** (PYP16, eq. label `Evi`; `w2_formulas.e6_recoil_evi`, checked in run 15 on the paper's own inputs) is a sum over 35 expectation values in the unperturbed state. 33 are stored (H3, H5; Ω = 10 to 18). Missing were Q₄₀, Q₄₁ and δ_M E⁽⁴⁾. In terms of them E_vi = A + (Q₇/2) δ_M E⁽⁴⁾ + (3/16) Q₄₀ − (1/4) Q₄₁, with A the rest of the formula.
- **Q₄₀ = p₁² p₂² P² needs no Cartesian third derivatives.** All momenta commute, so Q₄₀ = ∫ Σ_k (D_k ∇₁²ψ)(D_k ∇₂²ψ)/∫ψ², with D_k = ∂/∂x₁ₖ + ∂/∂x₂ₖ: three derivatives on each side. ∇₁²ψ and ∇₂²ψ are again functions of the triangle (r₁, r₂, r₁₂), and D_k of such a function g is g₁ r̂₁ₖ + g₂ r̂₂ₖ, because r₁₂ does not change when both electrons are moved together. So the integrand is A₁B₁ + A₂B₂ + cos θ₁₂ (A₁B₂ + A₂B₁) with A = ∇₁²ψ, B = ∇₂²ψ and subscripts for the partial derivatives in r₁ and r₂ at fixed r₁₂. The two Laplacians are built as coefficient tables (monomials r₁ᵃ r₂ᵇ r₁₂ᶜ with exponents down to −1, times the exponentials), and their derivatives by the same table rule (`laplacians`, `LaplacianTables`).
  - **No delta function is lost** for a triplet S state: D_kψ is bounded with a kink of l = 1 type at each nucleus, whose Laplacian is −2/r² times it, which is integrable; at r₁₂ = 0 the function vanishes.
- **Q₄₁ = P² p₁ⁱ (rⁱrʲ + δⁱʲr²)/r³ p₂ʲ needs the Hessian only.** P⃗ commutes with every function of r⃗ = r⃗₁ − r⃗₂, so Q₄₁ = ∫ Σ_k (∂₁ᵢ D_kψ) Kᵢⱼ (∂₂ⱼ D_kψ)/∫ψ² with K = (δᵢⱼ + r̂ᵢr̂ⱼ)/r. H5's note and 21e said that Q₄₁ needs third derivatives; that was too cautious.
- **δ_M E⁽⁴⁾ = S4 + M4 + X4**, the first-order change of E⁽⁴⁾ = ⟨H_A⟩ when the nucleus moves:
  - **S4, stretching** (the split of 21a): the p⁴ term of H⁽⁴⁾ counts four inverse lengths and the other terms three, so S4 = ⟨p₁⁴ + p₂⁴⟩/8 − 3E⁽⁴⁾ = −4E⁽⁴⁾ + (Z/4)Q₁ − ½⟨orbit–orbit⟩. Stored values of run 2 only.
  - **M4, mass polarization:** dE⁽⁴⁾/dκ under H + κ p⃗₁·p⃗₂ with the operator fixed. E⁽⁴⁾(κ) is taken directly, −⅛∫[(∇₁²ψ)² + (∇₂²ψ)²] + (Z/4)Q₁ − ½⟨orbit–orbit⟩, at κ = ±1/100, ±2/100 in the fixed basis (five-point formula). Run 2's reduction of ⟨p⁴⟩ through the Schrödinger equation would need two more operators on a perturbed state; the direct form needs none.
  - **X4, the recoil term of the Breit Hamiltonian itself** (PYP16, eq. label `07`, last line, with P⃗_I = −(p⃗₁ + p⃗₂); eq. label `48`, lines 606 to 612, prints it as the recoil term of H_A, and line 1817 the one-electron form): δ_M H⁽⁴⁾ = −(Z/2) Σ_a p_aⁱ (δⁱʲ/r_a + r_aⁱr_aʲ/r_a³) Pʲ, so X4 = −(Z/2) X with X a new expectation value (gradients only).
  - **S4 and X4 nearly cancel:** each is about 17, and δ_M E⁽⁴⁾ is below 0.1.
  - **An exact check on hydrogen** (`delta_m_e4_hydrogenic_1s`, SymPy): on a hydrogen-like 1s state S4 = Z⁴ and X4 = −Z⁴. The sum is 0, and that is the known result: the two-body formula of CODATA 2010 (arXiv:1203.5425v1, `paper.tex`, eq. label `eq:relred`, lines 916 to 922; e-print SHA-256 0196d65d…cf101a2c; my transcription, not checked blind) has no term linear in m/M in the (Zα)⁴ energy of 1s. With the other sign of δ_M H⁽⁴⁾ the sum would be 2Z⁴.
  - **What the paper means by δ_M E⁽⁴⁾ is my reading.** PYP16 defines E_M⁽⁴⁾ = ⟨H_M⁽⁴⁾⟩_M and prints δ_M E⁽⁴⁾ in a table without a formula. I read it as the whole coefficient of m/M: the change of the wave function and the recoil operator together. The hydrogen check supports the reading, and so does the size: either part alone would be about 17, where the paper prints 0.089.
- **Tests with a known answer, before any production row** (`tests/test_w2_recoil_e6_vi_ops.py`, five, fast; all passed at the first run):
  - the Laplacian tables against the traces of H5's Cartesian Hessian, at random points, for a function with powers of r₁₂;
  - their derivatives under a common shift of both electrons, by central differences;
  - Q₄₀, Q₂₇ and ⟨p₁⁴ + p₂⁴⟩ (both routes) and X against closed forms on a made-up state without r₁₂ (one-electron radial integrals in SymPy; quadrature of order 6 agrees to 3 × 10⁻⁶);
  - the contractions of Q₄₁ and X against plain loops over the indices;
  - the hydrogen check above.

### 22b. The rule (docstring of `recoil_e6_vi.py`), fixed in 5b33bb0 before any production row

- Production rows: Ω = 8, 10, 12 (235, 411, 658 functions). h = 1/100, t = 1/1000. Quadrature orders on the symmetric rule: 10 and 8 at κ = 0 (the step is in u); 8 at κ = ±h, ±2h and at the stretched states; also 10 at κ = ±h (the quadrature step of the derivative).
- **A(Ω)**, the formula without Q₄₀, Q₄₁ and δ_M E⁽⁴⁾: from the 33 stored operators, E and E⁽⁴⁾ of each stored basis (Ω = 10 to 18) and run 12's δ_M E. Value: Ω = 18, as run 2's rule for E_Q and run 15's for S. u(A) = twice |A(18) − A(16)|.
- **Q₄₀, Q₄₁, X:** the row of Ω = 12 at order 10. u = twice the step from Ω = 10, plus |order 10 − order 8|.
- **S4:** stored rows, value Ω = 18, u = twice the step from Ω = 16. **M4:** five-point derivative at order 8, row of Ω = 12; u = twice the step from Ω = 10, plus |three-point at order 8 − three-point at order 10|, plus 4h² |five-point − three-point| (the assumption of run 15: the Taylor coefficients in κ do not grow from the third to the fifth).
- **δ_M E⁽⁴⁾ = S4(18) + M4(12) − (Z/2) X(12)**, and the three u add.
- **E_vi** = the formula at the stored row of Ω = 18 with Q₄₀(12), Q₄₁(12) and δ_M E⁽⁴⁾. u = u(A) + (Q₇/2) u(δ_M E⁽⁴⁾) + (3/16) u(Q₄₀) + (1/4) u(Q₄₁), plus the term of δ_M E (10⁻¹²).
- **No value if** a row of Ω = 10 or 12 is missing; or, in the row of Ω = 12: a norm (either pass) is off by more than 10⁻⁸; Q₂₇ by either new route differs from H5's stored value by more than 10⁻⁹; ⟨orbit–orbit⟩ differs from run 2's by more than 10⁻⁹; or |Hellmann–Feynman| > 10⁻⁹.
- Reported and not in u: the stretching check of the direct E⁽⁴⁾ pieces; ⟨p⁴⟩ direct against reduced.
- Compared, as the rule lists it: E_vi against PYP16 Table 3, after our number is pushed. (One more row was added later; 22d.)
- **Seen by the agent before the rule was pushed:** PYP16's Table 3 and both operator tables in full (E_vi = 56.945 69, Q₄₀ = 10.324 509, Q₄₁ = 0.151 748, δ_M E⁽⁴⁾ = 0.089 185 018); runs 2, 12 and 15 with all 33 stored operators; and one test row at Ω = 4 (48 functions, 98 s, not stored): Q₄₀ = 10.3297, Q₄₁ = 0.152 31, X = 16.9063, M4 = 0.0461, both norms −5 × 10⁻¹², Q₂₇ equal by the two routes to 14 digits, Hellmann–Feynman −9.5 × 10⁻¹¹; with that row's own stretching part, δ_M E⁽⁴⁾ = 0.093 (my arithmetic).
- **One change of the rule's text before the push.** My first draft took the derivative's second quadrature order as 6. The test row showed that orders 8 and 6 differ by 4.0 × 10⁻⁶ in M4, which would have been the largest term of u(M4) for no reason. I made the second order 10. The rule was not pushed yet; no production row existed.
- **Seen after the push and before the rows were read (11:50:21):** the stored part, A(18) = 55.035 819 70. With the paper's printed Q₄₀, Q₄₁ and δ_M E⁽⁴⁾ this gives 56.945 688. So I knew that agreement needs our new pieces near the printed ones. It changed nothing: the rule was fixed and the rows were running.

### 22c. The rows, and E_vi by the rule (`recoil_e6_vi_rows/o*.json`, `e6_recoil_vi_23S.json`, `.txt`)

From the stored values (no new computation):

| Ω | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|
| A | 55.035 818 317 | 55.035 819 161 | 55.035 819 377 | 55.035 819 364 | **55.035 819 702** |
| S4 | 16.952 319 213 | 16.952 319 123 | 16.952 319 114 | 16.952 319 117 | **16.952 319 241** |

New in this run:

| Ω | functions | Q₄₀ | Q₄₁ | X | M4 | Hellmann–Feynman | seconds |
|---|---|---|---|---|---|---|---|
| 8 | 235 | 10.324 507 994 | 0.151 748 140 | 16.905 331 377 | 0.042 207 467 | −9.6 × 10⁻¹¹ | 335 |
| 10 | 411 | 10.324 506 239 | 0.151 748 050 | 16.905 330 861 | 0.042 196 378 | −9.6 × 10⁻¹¹ | 471 |
| 12 | 658 | **10.324 507 440** | **0.151 748 051** | **16.905 330 873** | **0.042 196 797** | −9.6 × 10⁻¹¹ | 684 |

- **Every guard holds.** In the row of Ω = 12: both norms are off by −6.0 × 10⁻¹² (guard 10⁻⁸); Q₂₇ from the Hessian's traces differs from H5's stored value by +6.9 × 10⁻¹⁵ and from the Laplacian tables by −9.2 × 10⁻¹³ (guard 10⁻⁹); ⟨orbit–orbit⟩ differs from run 2's by −2.2 × 10⁻¹⁶; Hellmann–Feynman −9.6 × 10⁻¹¹ (guard 10⁻⁹; the five-point formula's own error, as in run 15).
- **Value by the rule: E_vi = 56.945 687 47, u = 1.29 × 10⁻⁶**, in units of α⁶m²/M. It is the atom's own E_vi (145.661 kHz).
  - A = 55.035 819 70 (u 6.8 × 10⁻⁷, twice the step from Ω = 16 to 18).
  - (3/16) Q₄₀ = 1.935 845 15, with Q₄₀ = 10.324 507 44 (u 2.4 × 10⁻⁶: basis 2.40 × 10⁻⁶, quadrature 1.8 × 10⁻⁸).
  - −(1/4) Q₄₁ = −0.037 937 01, with Q₄₁ = 0.151 748 051 (u 1.5 × 10⁻⁹).
  - (Q₇/2) δ_M E⁽⁴⁾ = 0.011 959 63, with **δ_M E⁽⁴⁾ = 0.089 185 165 (u 1.2 × 10⁻⁶)**: S4 = 16.952 319 24 (u 2.5 × 10⁻⁷), M4 = 0.042 196 80 (u 8.5 × 10⁻⁷: basis 8.4 × 10⁻⁷, quadrature 9 × 10⁻⁹, difference formula 2 × 10⁻⁹), X4 = −X = −16.905 330 87 (u 1.0 × 10⁻⁷: basis 2 × 10⁻⁸, quadrature 8 × 10⁻⁸).
  - In u(E_vi): A gives 6.8 × 10⁻⁷, Q₄₀ 4.5 × 10⁻⁷, δ_M E⁽⁴⁾ 1.6 × 10⁻⁷, Q₄₁ 4 × 10⁻¹⁰.
- **S4 and X4 cancel to 0.3 %** (16.952 against −16.905) and leave 0.046 99; M4 = 0.042 20 is 47 % of δ_M E⁽⁴⁾. All three parts are needed.
- **The basis steps of Q₄₀ do not fall monotonically:** −1.75 × 10⁻⁶ from Ω = 8 to 10, then +1.20 × 10⁻⁶. The rule's u holds twice the last step. Q₄₁, X and M4 behave as usual (last steps +7 × 10⁻¹⁰, +1.2 × 10⁻⁸, +4.2 × 10⁻⁷, each at least 25 times smaller than the step before). The diagnostic row of 22g looks at this.
- **The step of A from Ω = 16 to 18 is the noise of the Ω = 18 quadratures**, as for S in run 15 (21b): A moves by −1.3 × 10⁻⁸ from 14 to 16 and by +3.4 × 10⁻⁷ from 16 to 18. The rule takes the largest basis and u(A) holds the step.
- **The stretching check** (a known answer; reported, not in u). At Ω = 12 a derivative of the direct pieces by differences is right to 1.0 × 10⁻⁸ (⟨p⁴⟩), 2.0 × 10⁻⁷ (⟨orbit–orbit⟩) and 6.7 × 10⁻⁹ (Q₁), relative; at Ω = 8 to 1.1 × 10⁻⁶ or better.
- **⟨p₁⁴ + p₂⁴⟩ taken directly against run 2's reduction** (reported only; the two agree only for an exact eigenfunction): the direct value is 6.0 × 10⁻⁷ below the reduced one at Ω = 10 and 4.2 × 10⁻⁸ below at Ω = 12 (of 83.67). So the direct E⁽⁴⁾ lies 5 × 10⁻⁹ from run 2's at Ω = 12.
- **Seen, not compared** (no target records): the paper prints Q₄₀ = 10.324 509, Q₄₁ = 0.151 748 and δ_M E⁽⁴⁾ = 0.089 185 018. Ours lie 1.6 × 10⁻⁶ below (our u is 2.4 × 10⁻⁶), on it, and 1.5 × 10⁻⁷ above (our u is 1.2 × 10⁻⁶).
- **The sum with run 15's part:** E_v + E_vi = −1.102 374 6 (the two u add to 5.8 × 10⁻⁶); the two printed parts add to −1.102 37. The three parts computed so far, E_v + E_vi + E_vii, add to −12.969 529.

### 22d. The comparisons (`compare_w2_output.txt`)

- **New row "E_vi of E^(6,1)"** (run after 87abb3c was pushed): ours 56.945 687 47 (u 1.3 × 10⁻⁶) against PYP16 Table 3's 56.945 69. The difference is −2.53 × 10⁻⁶ with U = 6.3 × 10⁻⁶ (the reference's half last digit, 5 × 10⁻⁶, plus our u): **agree**.
- **New row "E^(4), (m/M)^1", added after the rule** (run after b534ce9 was pushed). δ_M E⁽⁴⁾ times mα⁴ (m/M) is the mα⁴ recoil correction of the atom, and the same quantity of He⁺(1s) is exactly zero (22a), so in MHz it is the row of PYP21 Table 6 as helium minus He⁺(1s): ours **4.283 953 2 MHz (u 5.8 × 10⁻⁵)** against the printed 4.284. The difference is −4.7 × 10⁻⁵ with U = 5.6 × 10⁻⁴: **agree**.
  - **How this row came about, for the owner to judge.** The rule's list of comparisons named E_vi only. After the comparison of E_vi I looked whether the mα⁴ recoil row has a target record (12:05). It has, and I saw its value and worked out ours by hand before adding the row. The value and its u are a unit conversion of the δ_M E⁽⁴⁾ that the rule fixed and 87abb3c stored; nothing was chosen afterwards. It is the task's missing mα⁴ recoil term, and it tests my reading of what δ_M E⁽⁴⁾ is.
- **Where the table stands. Twenty-four rows have a value: twenty-three agree, one (the oldest E′_A cross-check) is in between. One row, the mα⁶ recoil row, has no value.** Three of its seven parts are compared and agree: E_v (run 15), E_vi and E_vii (run 13). The four others, E_i to E_iv, hold second-order sums and are not computed (published sum 1.278 10). This is not a gate decision.
- **What the E_vi row does and does not say.** It tests 35 unperturbed expectation values, two of them new, and δ_M E⁽⁴⁾, in a sum of 56.9 to 2.5 × 10⁻⁶. With run 15's row it fixes the first-order part of the recoil correction, E_v + E_vi, to 6 × 10⁻⁶ of a sum where the two cancel to 1.9 %. It says nothing about E_i to E_iv.
- **Not blind.** See 22b.

### 22e. Order of events (UTC)

1. 11:35 to 11:40: journal, task entry, section 21, the code to reuse. No owner commit since run 15; no tables of R3a. 11:36: PYP16 downloaded again (same SHA-256, 88eda9fe…0965a9ba).
2. 11:40 to 11:46: `recoil_e6_vi.py` with the rule. 11:46: CODATA 2010 downloaded again (same SHA-256 as run 14's) for the equation of the hydrogen check.
3. 11:46:44 to 11:48:22: one test row at Ω = 4 (22b). Then the one change of the rule's text (22b).
4. 11:49:47: the five tests of the operators passed, at their first run.
5. **11:50:04: 5b33bb0 pushed, the code and the rule. 11:50:07: the three production rows started.** 11:50:20 to 11:59:10: the fast tests, on that tree.
6. 11:50:21: the stored part read (A and S4; stored values only).
7. 11:55:41, 11:57:57 and 12:01:30: the rows of Ω = 8, 10 and 12 stored. I read the first two as they came (11:57:14, 11:58:02).
8. 11:57:08: one diagnostic row outside the rule started (Ω = 14; 22g).
9. **12:01:49: the rule applied. 12:02:08: 87abb3c, our number (the push ended at 12:02:14: an unstaged edit of `compare_w2.py` had to be set aside first). 12:02:17: `compare_w2.py`.** Its table is in 4d66084 (12:04:40).
10. 12:05: the target record of the mα⁴ recoil row found and read. **12:06:19: b534ce9 pushed, our value in MHz. 12:06:20: `compare_w2.py` with the new row.** Its table is in 878f764 (12:07:10).
11. 12:08 to 12:10: one slow test, a tiny row from start to end. Its first run failed on a count I had guessed (24 functions at Ω = 3; there are 27), before any commit; its tolerances were then set from the measured values.
12. 12:12:18: the diagnostic row stored; read at 12:12:56 (22g). 12:13 to the end: one test that reads it, these notes, the task entry, the claims and the journal; the new and changed test files in full on the final files.

### 22f. Items for the owner, and the plan for the next run (replaces the plan of 21f)

- **Items for the owner** (decisions, not work an agent can do):
  1. **The rule was written knowing the published E_vi, Q₄₀, Q₄₁ and δ_M E⁽⁴⁾.** After reading the stored part (11:50:21, after the push) I also knew what the new pieces had to be for agreement.
  2. **One change of the rule's text before the push** (the derivative's second quadrature order: 10, not 6), made after one test row at Ω = 4 (22b).
  3. **The mα⁴ recoil row was added after the rule and after I had seen both numbers** (22d). Its value and u are a unit conversion of what the rule fixed. Please say if it should not be in the table.
  4. **What δ_M E⁽⁴⁾ means is my reading** (the whole coefficient of m/M; 22a). The paper prints no formula for it. The hydrogen check, the size and now the mα⁴ recoil row of a second paper support the reading.
  5. **Q₄₀ against the printed value, seen and not compared.** Ours is 10.324 507 4; the paper prints 10.324 509, which is 1.6 × 10⁻⁶ higher, three times its half last digit. The diagnostic row says ours has stopped moving at the 5 × 10⁻⁸ level. The other 34 operators agree with the printed digits to 5.2 × 10⁻⁷ (21e). In E_vi this is 3 × 10⁻⁷ and changes no verdict. Not explained; with a target record it could be a row.
  6. **Scope.** Still no word on whether the gate needs the mα⁶ recoil row. Three of its seven parts have a value. The four others hold second-order sums and are several runs of work. To stop, say so in the task entry or set R3 to `blocked`.
  7. **The factor π of 19f** is unchanged: it still needs an independent reading. I contacted nobody.
  8. **Target records.** PYP16's two operator tables have none (Q₄₀, Q₄₁, δ_M E⁽⁴⁾ and the 27 changes of run 15 could be rows).
  9. H5's file `table4_ops.py` still says that Q₄₁ needs third derivatives. I did not edit another task's file; 22a says what is right.
  10. R3a (the Bethe logarithm on larger bases) is still needed for the sharp ln k₀.
- **Plan for the next run.** The four parts with second-order sums (published 0.018 48, 0.044 46, 0.025 11, 1.190 05 for E_iv, E_ii, E_iii, E_i). Each is the first-order change of one of this project's second-order sums under P⃗²/2, plus, for three of them, a term with a recoil operator.
  1. **E_iv first** (PYP16, eq. label `Eiv`; H_D has no recoil part). The split of 21a: under H + tT the sum ⟨H_D (E − H)⁻¹ H_D⟩ is multiplied by (1 + t)⁻⁵ exactly, so the stretching part is −5 E_D from the stored value. New: the exact matrix of p⃗₁·p⃗₂ on the ³Dᵉ basis of `de_states.py` (the SymPy route of `mass_polarization.py`), then run 7's sum (`ed_second_order.py`) with the state, the energy and the resolvent of H + κ p⃗₁·p⃗₂ at κ = ±1/100, ±2/100. A check with a known answer first: the same code at H + tT must return −5 E_D.
  2. **E_ii and E_iii** (eq. labels `Eii`, `Eiii`): the same on the ³Pᵉ basis of `pe_states.py` (stretching parts −5 E_B and −5 E_C), plus 2⟨H_B (E − H)⁻¹ δ_M H_B⟩ and the same for C, with δ_M H_B, δ_M H_C = (Z/2)(r⃗₁/r₁³ ± r⃗₂/r₂³) × P⃗ times the spin factors (eq. labels `49`, `50`).
  3. **E_i** (eq. label `Ei`): the same for H_R (eq. label `61`), whose terms have different numbers of inverse lengths, and δ_M H_R (eq. label `62`); it is the largest and builds on the E′_A code of runs 5 to 11. Last.
  4. **ln k₀** by its rule (docstring of `bethe_family_spark.py`) when the tables of R3a exist; push the value, then compare.
  5. Optional, if E_vi should be sharper: the rule's u is 1.3 × 10⁻⁶, of which half is the noise of the stored Ω = 18 quadratures (the open item of 8b) and a third is the generous basis term of Q₄₀.

### 22g. One diagnostic row outside the rule: Ω = 14 (`recoil_e6_vi_rows/diagnostic_o14.json`)

- **Why.** The rule takes its new pieces from Ω = 12 with u from one step, and one core was free once the row of Ω = 8 was done.
- Started at 11:57:08, before the row of Ω = 12 was stored (12:01:30) and before the rule was applied (12:01:49). Stored at 12:12:18 and read at 12:12:56, after both comparisons. No rule reads it; one test does.
- **The row of Ω = 14** (988 functions; 909 s). Against the row of Ω = 12:

| | Q₄₀ | Q₄₁ | X | M4 |
|---|---|---|---|---|
| Ω = 14 | 10.324 507 395 | 0.151 748 052 | 16.905 330 874 | 0.042 196 764 |
| step from Ω = 12 | −4.5 × 10⁻⁸ | +8 × 10⁻¹⁰ | +5 × 10⁻¹⁰ | −3.3 × 10⁻⁸ |
| the rule's u | 2.4 × 10⁻⁶ | 1.5 × 10⁻⁹ | 1.0 × 10⁻⁷ | 8.5 × 10⁻⁷ |

- Its guards hold: norms −5.5 × 10⁻¹²; Q₂₇ by the two routes against H5's stored value of Ω = 14: +3 × 10⁻¹³ and +5.4 × 10⁻¹¹ (the Laplacian tables lose more digits to rounding as the basis grows; the guard is 10⁻⁹); ⟨orbit–orbit⟩ +5 × 10⁻¹⁵; Hellmann–Feynman −9.6 × 10⁻¹¹. Stretching errors: 4 × 10⁻⁹ (⟨p⁴⟩), 1.6 × 10⁻⁷ (⟨orbit–orbit⟩), 5 × 10⁻¹⁰ (Q₁). ⟨p⁴⟩ direct lies 8 × 10⁻⁹ above the reduced value.
- **Reading.** The new pieces have stopped moving at Ω = 12. Q₄₀'s steps are −1.75 × 10⁻⁶, +1.20 × 10⁻⁶ and −4.5 × 10⁻⁸: the uneven pair was the end of the convergence, and the rule's u for Q₄₀ is generous by a factor of about fifty. With the new pieces of Ω = 14, δ_M E⁽⁴⁾ would be 0.089 185 132 and E_vi 56.945 687 456, which is 1.3 × 10⁻⁸ below the rule's value.
- **It changes no value and no u.** The table's rows are the rule's: E_vi = 56.945 687 47 (u 1.29 × 10⁻⁶), δ_M E⁽⁴⁾ = 0.089 185 165 (u 1.2 × 10⁻⁶).
- **For a later rule.** What limits E_vi is A, that is the noise of the stored Ω = 18 quadratures (6.8 × 10⁻⁷; the step from Ω = 14 to 16 is 1.3 × 10⁻⁸).

## 23. Run 17 (2026-12-16): E_iv of the mα⁶ recoil row: how the tensor second-order sum E_D changes when the nucleus moves

Preregistered work; all numbers are **estimates**. Not blind: PYP16's Table 3 (E_iv = 0.018 48) and run 7's E_D were known to the agent, and one test row was seen before the rule was fixed (23c). The code and the rule were pushed (1ecd632, 12:52:22 UTC) before any production point was started (12:52:27); our number was pushed before `compare_w2.py` was run on it. The order of events is in 23f.

### 23a. Why this run, what E_iv is, and the method (`recoil_e6_iv.py`)

- **No commit of the owner** since run 16, and the tables of R3a do not exist. So item 1 of the plan of 22f: E_iv.
- **E_iv** (PYP16 = arXiv:1610.04060v1, `herecoil.tex`, eq. label `Eiv`, lines 881 and 882; the e-print was downloaded again, SHA-256 88eda9fe…0965a9ba as before): E_iv = ⟨H_D G (P⃗²/2 − δ_M E) G H_D⟩ + 2⟨H_D G H_D G′ P⃗²/2⟩ with G = (E − H)⁻¹. H_D, the tensor part of the Breit Hamiltonian, has no recoil term (eq. label `51`). The two terms together are the first-order change of run 7's second-order sum E_D = ⟨H_D G H_D⟩ under H + x P⃗²/2: the first is the change of the resolvent (with the energy), the second the change of the state on both sides. So **E_iv = dE_D/dx at x = 0**, with the spin weight 1/3 of run 7, in units of α⁶m²/M. He⁺(1s) has no such term; nothing is subtracted.
- **The split of run 15: P⃗²/2 = T + p⃗₁·p⃗₂.**
  - **Stretching part S, exact.** H + tT is the same atom with every length multiplied by 1 + t. The state's energy and every energy of the resolvent are divided by 1 + t, and H_D holds three inverse lengths on each side. So E_D(t) = E_D (1 + t)⁻⁵ and **S = −5 E_D**, from run 7's stored value.
  - **Mass-polarization part M = dE_D/dκ under H + κ p⃗₁·p⃗₂**, by differences at κ = ±1/100 (and ±2/100) in fixed bases: the state of H + κ p⃗₁·p⃗₂ in the fixed S basis (run 13's exact matrix), and run 7's transformed sum with that state, its energy, and the resolvent of H + κ p⃗₁·p⃗₂ on the ³Dᵉ basis.
- **What had to be built.**
  1. **The exact matrix of p⃗₁·p⃗₂ on the ³Dᵉ basis** (`mixed_kernels`, `build_components_de_mp`): the gradient form ⟨F|p⃗₁·p⃗₂|G⟩ = ∫∇₁F·∇₂G = ∫∇₂F·∇₁G with the tensors and the chain rule of `de_states.kernels`, reduced to the same exact rational integrals. The code uses the mean of the two forms.
  2. **p⃗₁·p⃗₂ acting on a tensor function** T_B s(r₁, r₂, r₁₂) (`generic_operator('mixed')`): Cartesian second derivatives with the chain rule, resolved into the three tensors, as run 7 did for the kinetic energy.
  3. **The transformed sum for H(t, κ) = H + tT + κ p⃗₁·p⃗₂.** Run 7's identity holds for any U: ⟨f|G|f⟩ = ⟨f − g|G|f − g⟩ − 2⟨f|U⟩ + ⟨g|U⟩ with g = (H(t, κ) − E)U. In the relative coordinate r⃗ = r⃗₁ − r⃗₂, with R⃗ = (r⃗₁ + r⃗₂)/2: T = −∇_r² − ∇_R²/4 and p⃗₁·p⃗₂ = ∇_r² − ∇_R²/4. So the kinetic operator of the relative motion is −(1 + t − κ)∇_r², and the function that removes the 1/r² behaviour of f = Q_D ψ is run 7's U of the perturbed state **divided by 1 + t − κ**. Then g = (1 + t) K U + κ (p⃗₁·p⃗₂ U) + V U − E U. The terms K u and (p⃗₁·p⃗₂) u per primitive are derived by SymPy and stored (`recoil_e6_iv_terms.json`; 28 s).
  4. **Nested D bases share one quadrature.** The right-hand sides are computed once for the largest ³Dᵉ basis of an S basis; the smaller bases take their entries and the sub-matrices.

### 23b. Checks with a known answer or by an independent route (`tests/test_w2_recoil_e6_iv_slow.py`, ten, slow)

Nine tests of the new pieces passed before any production point was read: seven before the push of the rule, and the last two two minutes after it (12:54; they were still running at the push). A tenth, one tiny row from start to end, was added after the comparison (23b, last item).

- **Exact zeros.** A momentum connects l to l ± 1. Without r₁₂, the kinds 11 and 22 are s·d products and the kind 12 is a p·p product, so p⃗₁·p⃗₂ has no element between two functions of the same type. The kernels give exactly zero for all 80 such pairs tried.
- **One s·d–p·p element against a six-dimensional integral** done term by term in Cartesian components (angular averages of monomials and factorials, SymPy): equal as rationals, in ratio to an overlap.
- **The two gradient forms give the same matrix exactly** for six functions with powers of r₁₂ up to 3 (this tests the terms with r₁₂, where ∇₁r₁₂ = −∇₂r₁₂). The four other matrices equal those of `de_states`.
- **The exact matrix against a quadrature of Φ_m : (p⃗₁·p⃗₂ Φ_n)** with the operator of item 2: sixteen elements agree to 1.4 × 10⁻⁸ of the largest (quadrature error at order 8; run 7's kinetic test had 1.7 × 10⁻⁸). The two derivations share only the tensors.
- **The copied operator code reproduces run 7's kinetic operator** coefficient by coefficient; **K u + V u equals run 7's stored g₀ exactly**; the stored terms equal a fresh derivation.
- **⟨Φ_n|g⟩ = ⟨(H + tT + κ p⃗₁·p⃗₂ − E)Φ_n|U⟩** for five basis functions at t = 0.03, κ = 0.05, with U divided by 1 + t − κ: the left side has the operators acting on the singular U, the right side on the regular Φ_n. They agree inside the test's bound of 2 × 10⁻⁶ (quadrature). At t = κ = 0 the new function returns run 7's numbers to 10⁻¹³.
- **The cancellation where the electrons meet:** with U divided by 1 + t − κ, |f − g|/|f| falls by ten when r falls by ten (six directions, t = 0.02, κ = 0.05). Without the division it stays near |t − κ| = 0.03 (the test asks for between half and twice that), as it must.
- **One tiny row from start to end** (Ω_S = 4, Ω_D = 2, order 6; added after the comparison, with bounds from its measured values): at κ = 0 the production code returns the transformed sum of run 7's function to 2 × 10⁻¹²; E_D(0) = −0.003 822 258, three-point M = −0.000 743 478; scaling errors 1.5 × 10⁻² (transformed) and 2.5 × 10⁻² (plain) in that tiny S basis.

### 23c. The rule (docstring of `recoil_e6_iv.py`), fixed in 1ecd632 before any production point

- Quadrature: `ea_prime.log_rule`, order 8, as run 7's rows. h = 1/100; t = 1/1000.
- **Points:** Ω_S = 12 (658 functions) with Ω_D = 4, 6, 8 (153, 370, 730 functions) at κ = 0, ±h; Ω_S = 10 (411 functions) with Ω_D = 4, 6 at κ = 0, ±h, ±2h and t = ±1/1000.
- **S = −5 E_D** with E_D and u(E_D) of `ed_23S.json` (run 7's rule); u(S) = 5 u(E_D).
- **M:** the three-point derivative at (Ω_S, Ω_D) = (12, 8). u(M) = twice |M₃(12, 8) − M₃(12, 6)|, plus twice |M₃(12, 6) − M₃(10, 6)|, plus |M₅(10, 6) − M₃(10, 6)| (the three-point formula's error where both formulas exist), plus (the scaling check's relative error at (10, 6)) × |M|. The docstring gives the general wording for other sets of points.
- **E_iv = S + M; u = u(S) + u(M).**
- **No value if** a point is missing; or the transformed sum at κ = 0 differs from run 7's stored row of the same bases by more than 2 × 10⁻¹²; or |Hellmann–Feynman| > 10⁻⁹ where five points exist; or at any κ the plain sum does not lie above the transformed one.
- Reported and not in u: the scaling check in full (its error × |S|); the plain sum's derivative.
- Compared, after our number is pushed: E_iv against PYP16 Table 3 (a target record).
- **Seen by the agent before the rule was pushed:** PYP16's 0.018 48; run 7's E_D, so S = +0.019 237 8 and with it what M must be for agreement (about −0.000 76, to the 5 × 10⁻⁶ of the printed rounding); and **one test row, stored nowhere** (Ω_S = 6, 118 functions; Ω_D = 2 and 4; order 8; κ = 0, ±h; t = ±1/1000): E_D(0) = −0.003 819 848 and −0.003 846 128; three-point M = −0.000 738 3 and −0.000 756 2, so S + M = 0.018 500 and 0.018 482 (my arithmetic); scaling errors 4.2 × 10⁻³ and 3.1 × 10⁻⁴ (4.0 × 10⁻² and 2.5 × 10⁻³ for the plain sum); three-point dE/dκ 4.8 × 10⁻⁷ above the exact ⟨p⃗₁·p⃗₂⟩. **So I knew, before fixing the rule, that a tiny basis already lands within 2 × 10⁻⁶ of the printed value.** Nothing in the method was changed after that row; the row was the first run of the finished code.
- **How the points were chosen:** by what fits one run. The value row has three points because each point at Ω_D = 8 costs five to six minutes after thirteen minutes of exact matrices; five points and the stretched states were put at Ω_S = 10, Ω_D ≤ 6.

### 23d. The points, and E_iv by the rule (`recoil_e6_iv_rows/s*_*.json`, `e6_recoil_iv_23S.json`, `.txt`)

S = −5 E_D = **0.019 237 808 (u 1.26 × 10⁻⁶)**, from run 7's E_D = −0.003 847 561 693 (u 2.52 × 10⁻⁷).

| Ω_S | Ω_D | E_D at κ = 0 (transformed) | M, three-point | M, five-point | scaling error (relative) |
|---|---|---|---|---|---|
| 10 | 4 | −0.003 846 077 388 | −0.000 756 042 310 | −0.000 755 982 688 | 1.14 × 10⁻⁴ |
| 10 | 6 | −0.003 847 435 658 | −0.000 757 340 663 | −0.000 757 280 802 | 8.25 × 10⁻⁵ |
| 12 | 4 | −0.003 846 077 387 | −0.000 756 042 163 | | |
| 12 | 6 | −0.003 847 435 636 | −0.000 757 340 511 | | |
| 12 | 8 | −0.003 847 561 691 | **−0.000 757 470 414** | | |

- **Every guard holds.** At κ = 0 the five rows equal run 7's stored rows in all twelve decimals. Hellmann–Feynman at Ω_S = 10: −9.6 × 10⁻¹¹ (guard 10⁻⁹; the five-point formula's own error, as in runs 15 and 16). The plain sum lies above the transformed one at every point, and both the plain sum and the second-order part fall as Ω_D grows.
- **Value by the rule: M = −0.000 757 470 4 with u(M) = 3.8 × 10⁻⁷**, and **E_iv = S + M = 0.018 480 338 with u = 1.64 × 10⁻⁶** (α⁶m²/M; 0.047 kHz).
  - In u(M): the D basis 2.6 × 10⁻⁷ (twice the step −1.30 × 10⁻⁷ from Ω_D = 6 to 8); the S basis 3 × 10⁻¹⁰; the three-point formula 6.0 × 10⁻⁸; the scaling term 6.2 × 10⁻⁸.
  - **u is 77 % run 7's**: 1.26 × 10⁻⁶ of the 1.64 × 10⁻⁶ is five times the u of E_D, whose rule left out Ω_D = 10. A sharper E_D would sharpen E_iv by the same factor.
- **The mass-polarization part is −3.9 % of the stretching part.** Its steps in Ω_D at Ω_S = 12: −1.298 × 10⁻⁶, then −1.299 × 10⁻⁷, a factor 10.0. They are about as large as the steps of E_D itself (−1.358 × 10⁻⁶ and −1.26 × 10⁻⁷, 13c), so the derivative converges like the sum. If the steps go on falling by ten, about −1.4 × 10⁻⁸ is still to come, inside u.
- **The three-point formula's error is known and not corrected.** At (10, 6) the five-point value lies 6.0 × 10⁻⁸ above the three-point one, and the same at (10, 4). The rule holds this in u; it does not move the value. (With it, E_iv would be 0.018 480 398; the diagnostic pair of 23h measures it at (12, 8).)
- **The check with a known answer** (reported; in u only through the scaling term). At (10, 6) the stretched states give E_D(t)(1 + t)⁵/E_D(0) − 1 = +8.2 × 10⁻⁸ and −8.3 × 10⁻⁸ at t = ±1/1000: a derivative by differences in these bases would be wrong by 8.25 × 10⁻⁵ of E_D. Applied to the stretching part that is 1.6 × 10⁻⁶, which is why the stretching part is taken exactly. For the plain sum the same error is 8.5 × 10⁻³ at (10, 6) and 2.6 × 10⁻³ at (10, 4): a hundred times worse, and not falling.
- **The plain sum's derivative** (reported only): −0.000 682 40, −0.000 719 89, −0.000 733 73 at Ω_D = 4, 6, 8 (Ω_S = 12), still 3 % from the transformed value, as the plain E_D is 2 % from its own.
- The exact ⟨p⃗₁·p⃗₂⟩ of the two S bases: 0.007 442 130 706 (both; they differ by 1.8 × 10⁻¹³).
- **The four parts computed so far:** E_iv + E_v + E_vi + E_vii = −12.951 048 9 (the four u add to 6.2 × 10⁻⁵, nearly all from E_vii); the four printed values add to −12.951 04. The sum is not a row of the table.

### 23e. The comparison (`compare_w2_output.txt`; run after f70aae9 was pushed)

- **New row "E_iv of E^(6,1)":** ours 0.018 480 338 (u 1.6 × 10⁻⁶) against PYP16 Table 3's 0.018 48. The difference is +3.4 × 10⁻⁷ with U = 6.6 × 10⁻⁶ (the reference's half last digit, 5 × 10⁻⁶, plus our u): **agree**.
- **Where the table stands. Twenty-five rows have a value: twenty-four agree, one (the oldest E′_A cross-check) is in between. One row, the mα⁶ recoil row, has no value.** Four of its seven parts are compared and agree: E_iv, E_v (run 15), E_vi (run 16) and E_vii (run 13). The three others, E_i, E_ii and E_iii (published 1.190 05, 0.044 46, 0.025 11), are not computed. This is not a gate decision.
- **What the row does and does not say.** It tests the derivative of one second-order sum to 2 × 10⁻⁵ of its size (the difference is 3.4 × 10⁻⁷ of 0.0185), and with it the split into a stretching and a mass-polarization part for second-order sums, which E_i, E_ii and E_iii will use. Our u is a third of the reference's rounding, so the statement is as sharp as the printed value allows. E_iv is the smallest of the seven parts: 0.047 kHz.
- **Not blind.** See 23c and 23f.

### 23f. Order of events (UTC)

1. 12:30 to 12:36: journal, task entry, section 22, the codes of runs 7, 13 and 15. No owner commit since run 16; no tables of R3a. 12:32: PYP16 downloaded again (same SHA-256).
2. 12:36 to 12:40: `recoil_e6_iv.py`; 12:38: the terms derived and stored.
3. 12:40:45: the tests of the new pieces started. 12:40:50 to 12:45:50: the one test row (23c). I read its three κ points at 12:44:40 and its stretched states at 12:45:50.
4. 12:42:53 and 12:46:21: two tests failed, each on a wrong line of the test and not of the code (23g, my mistakes 1 and 2). Corrected and run again.
5. **12:52:22: 1ecd632 pushed, the code and the rule. 12:52:27: five production processes started.** Seven of the nine tests had passed. 12:54:25: the last two passed.
6. 13:01 to 13:11: the seven points of Ω_S = 10 stored. I read them as they came; by 13:07 I had M₅(10, 6) = −0.000 757 28 and S + M = 0.018 480 5 by hand. 13:11 to 13:12: the three points of Ω_S = 12 stored.
7. **13:12:24: the rule applied. 13:12:46: f70aae9 pushed, our number. 13:12:50: `compare_w2.py`.** Its table is in 8b0db75 (13:13:07).
8. 13:13:27: one diagnostic pair outside the rule started (23h). 13:13:29: the two table tests and the six tests of the stored points passed, on the tree already pushed (23g, my mistake 5).
9. 13:13:47 to the end: the fast tests (558 passed, 6 skipped, at 13:28), the tiny row of 23b, these notes, the task entry, the claim and the journal. 13:27: the diagnostic pair stored and read (23h); one test that reads it. 13:28: the new slow test file started once more in full, on its final text.

### 23g. Items for the owner, my own mistakes, and the plan for the next run (replaces the plan of 22f)

- **Items for the owner** (decisions, not work an agent can do):
  1. **The rule was written knowing the published E_iv, the stretching part, and one test row that already gave 0.018 482** (23c). The comparison is not blind and could hardly fail after that row; what the production points add is the size of u.
  2. **I read the points of Ω_S = 10 as they came**, before the rule was applied (23f, item 6). The rule was fixed and pushed by then.
  3. **Two of the nine tests were still running when the rule was pushed and the production started.** They passed two minutes later. Had one failed, the points would have been void.
  4. **u(E_iv) is mostly run 7's u(E_D)** (23d). E_D at Ω_D = 10 (item 4 of 13f, never run) would sharpen both.
  5. **Scope.** Still no word on whether the gate needs the mα⁶ recoil row. Four of its seven parts have a value. To stop, say so in the task entry or set R3 to `blocked`.
  6. **The factor π of 19f** is unchanged: it still needs an independent reading. I contacted nobody.
  7. **Target records.** PYP16's two operator tables have none.
  8. R3a (the Bethe logarithm on larger bases) is still needed for the sharp ln k₀.
- **My own mistakes in this run:**
  1. One new test asserted that all 36 elements of a small p⃗₁·p⃗₂ matrix are non-zero. Two diagonal ones are exactly zero, by the very selection rule the next test checks. The test now names them.
  2. One new test took its tolerance relative to an element that is exactly zero. It is now relative to the largest element.
  3. The test row printed nothing for five minutes: output to a file is buffered. I read its result files instead; the production ran unbuffered.
  4. I estimated four minutes for the exact matrices of the largest bases. With five processes on two physical cores they took thirteen.
  5. I pushed the comparison commit (8b0db75) twenty seconds before running the two table tests it changes. They passed.
  6. The first push of our number stopped at `git pull --rebase` because two unfinished edits were in the tree (the same slip as in run 16). Nothing was compared before the push went through.
  7. The tiny end-to-end test failed on its first run on a bound I had guessed (the plain sum's scaling error is 1.7 times the transformed one's in that basis, not three times). Its bounds are now the measured values.
- **Plan for the next run.** Three parts are left (published 0.044 46, 0.025 11, 1.190 05 for E_ii, E_iii, E_i).
  1. **E_ii and E_iii** (eq. labels `Eii`, `Eiii`): the same split on the ³Pᵉ basis of `pe_states.py`. Stretching parts −5 E_B and −5 E_C from the stored values. New: (a) the exact matrix of p⃗₁·p⃗₂ on the ³Pᵉ basis (the route of `mixed_kernels`, with the axial vector of `pe_states.kernels`); (b) p⃗₁·p⃗₂ on a function n⃗ s (the route of `generic_operator`); (c) run 6's transformed sums at H(t, κ). **Check first which factor each part of run 6's U needs:** the parts that cancel a singularity where the electrons meet are divided by 1 + t − κ as here, but a part that cancels one at a nucleus sees the kinetic operator −(1 + t)∇₁²/2 there and is divided by 1 + t; the test of 23b (the cancellation with the scaled U) decides it; (d) the cross terms 2⟨H_B G δ_M H_B⟩ and 2⟨H_C G δ_M H_C⟩ with δ_M H_B, δ_M H_C = (Z/2)(r⃗₁/r₁³ ± r⃗₂/r₂³) × P⃗ times the spin factors (eq. labels `49`, `50`): new right-hand sides, the same resolvent.
  2. **E_i** (eq. label `Ei`): the same for H_R (eq. label `61`), whose terms have different numbers of inverse lengths, and δ_M H_R (eq. label `62`); it builds on the E′_A code of runs 5 to 11 and is the largest. Last.
  3. **ln k₀** by its rule (docstring of `bethe_family_spark.py`) when the tables of R3a exist; push the value, then compare.
  4. Optional: E_D at Ω_D = 10 with its two rounding diagnostics, by run 7's rule; it sharpens E_D and E_iv.
  5. Costs to plan with (five processes on four logical cores): exact matrices 270 s (Ω_S = 10 with Ω_D = 6) and 800 s (Ω_S = 12 with Ω_D = 8); a point 150 to 215 s and 290 to 360 s. Give each process more than one point: the matrices are built once per process.

### 23h. One diagnostic pair outside the rule: κ = ±2h at Ω_S = 12 (`recoil_e6_iv_rows/diagnostic_s12_k2.json`, `diagnostic_s12_k-2.json`)

- **Why.** The rule's value is a three-point derivative, and its allowance for that formula's error comes from the smaller bases (10, 6). Two cores were free after the comparison.
- Started at 13:13:27, after the comparison (13:12:50). Stored at 13:27 under names the rule does not read. No rule reads it; one test does.
- **With the pair the five-point derivative exists at the value's bases:**

| Ω_D (Ω_S = 12) | 4 | 6 | 8 |
|---|---|---|---|
| M, three-point (the rule's) | −0.000 756 042 163 | −0.000 757 340 511 | −0.000 757 470 414 |
| M, five-point | −0.000 755 982 540 | −0.000 757 280 650 | −0.000 757 410 533 |
| five-point − three-point | +5.96 × 10⁻⁸ | +5.99 × 10⁻⁸ | +5.99 × 10⁻⁸ |

- **Reading.** The three-point formula's error at (12, 8) is 5.988 × 10⁻⁸; the rule's term, taken from (10, 6), is 5.986 × 10⁻⁸. So that term of u was the right size. With the five-point M, E_iv would be 0.018 480 398, which is 6.0 × 10⁻⁸ above the rule's value and well inside its u (1.64 × 10⁻⁶).
- Hellmann–Feynman at Ω_S = 12 with the five energies: −9.6 × 10⁻¹¹.
- **It changes no value and no u.** The table's row is the rule's: E_iv = 0.018 480 338 (u 1.64 × 10⁻⁶).
- Cost: exact matrices 512 and 538 s, points 266 and 235 s (two processes beside the fast tests).

## 24. Run 18 (2026-12-16): E_ii and E_iii of the mα⁶ recoil row: the spin–orbit second-order sums when the nucleus moves. E_ii agrees; E_iii does not, and the whole gap is the sign of one term

Preregistered work; all numbers are **estimates**. Not blind: PYP16's Table 3 (E_ii = 0.044 46, E_iii = 0.025 11), run 6's E_B and E_C, and one trial row were known before the rule was fixed (24c). The code and the rule were pushed (11e9b26, 13:59:14 UTC) before any production point was started (13:59:19); our numbers were pushed (f0b0c6a, 14:11:35) before `compare_w2.py` was run on them (14:11:54). The order of events is in 24f.

**Read 24e before quoting anything from this section.** Our E_iii does not agree with the published one. That is an open question, not a claim of an error in the paper: nobody has checked our number, and the error may be ours.

### 24a. Why this run, what the two parts are, and the method (`recoil_e6_ii_iii.py`)

- **No commit of the owner** since run 17, and the tables of R3a do not exist. So item 1 of the plan of 23g: E_ii and E_iii.
- **The two parts** (PYP16 = arXiv:1610.04060v1, `herecoil.tex`, eq. labels `Eii` and `Eiii`, lines 875 to 880; the e-print was downloaded again, SHA-256 88eda9fe…0965a9ba as before). For X = B and C, with G = (E − H)⁻¹: E = ⟨H_X G (P⃗²/2 − δ_M E) G H_X⟩ + 2⟨H_X G H_X G′ P⃗²/2⟩ + 2⟨H_X G δ_M H_X⟩. H_B and H_C are the spin–orbit parts of the Breit Hamiltonian (P06's Q_B·s and Q_C·(σ⃗₁ − σ⃗₂)/2; run 6). Their recoil terms (eq. labels `49`, `50`, lines 615 to 631): **δ_M H_B = (Z/2)(r⃗₁/r₁³ + r⃗₂/r₂³) × P⃗ · (σ⃗₁ + σ⃗₂)/2 and δ_M H_C = (Z/2)(r⃗₁/r₁³ − r⃗₂/r₂³) × P⃗ · (σ⃗₁ − σ⃗₂)/2**, with P⃗ = p⃗₁ + p⃗₂.
- **Three pieces each: E = S + M + X.**
  - The first two terms are the first-order change of run 6's second-order sum E_X = ⟨H_X G H_X⟩ under H + x P⃗²/2 with the operator H_X kept as it is. Split as in runs 15 and 17, P⃗²/2 = T + p⃗₁·p⃗₂:
  - **Stretching part S = −5 E_X, exact.** H + tT is the same atom with every length multiplied by 1 + t, and H_X holds three inverse lengths, so E_X(t) = E_X (1 + t)⁻⁵. From run 6's stored E_B and E_C.
  - **Mass-polarization part M = dE_X/dκ under H + κ p⃗₁·p⃗₂**, by differences at κ = ±1/100 (and ±2/100) in fixed bases: the state of the perturbed Hamiltonian in the fixed S basis (run 13's exact matrix), and run 6's transformed sum with that state, its energy and the perturbed resolvent on the Pᵉ basis (³Pᵉ for B, ¹Pᵉ for C).
  - **Cross part X = 2w⟨Q_X^j G δQ_X^j⟩**, δQ_X = (Z/2)(r⃗₁/r₁³ ± r⃗₂/r₂³) × P⃗, with the spin weight w of E_X (2/3 for B, 1/3 for C: both operators carry the same spin factor). New in this run; it has no stretching rule and no known answer.
- **What had to be built.**
  1. **The exact matrix of p⃗₁·p⃗₂ on the Pᵉ basis** (`mixed_kernel`, `build_components_pe_mp`): Σ_j ∫∇₁(n^j φ_f)·∇₂(n^j φ_g) with n⃗ = r⃗₁ × r⃗₂, reduced to the exact rational integrals of `pe_states`. The mean of the two gradient forms is used.
  2. **The kinetic energy and p⃗₁·p⃗₂ acting on a function n⃗ s(r₁, r₂, r₁₂)** (`generic_reduced`): Cartesian second derivatives with the chain rule, for an unspecified s, once; then every term is a derivative in r₁, r₂, r₁₂ (all terms in 4 s, where run 6's direct route took a minute per operator).
  3. **The transformed sum for H(t, κ) = H + tT + κ p⃗₁·p⃗₂.** Run 6's U has two parts, and they need different factors: the part that cancels the 1/r₁² term at a nucleus sees the kinetic operator −(1 + t)∇₁²/2 there and is **divided by 1 + t**; the part that cancels the term where the electrons meet (E_B only) sees −(1 + t − κ)∇_r² and is **divided by 1 + t − κ**. Then g = Σ_parts c_part [(K + V)u + t K u + κ (p⃗₁·p⃗₂)u] − E U. A test decides the two factors (24b).
  4. **The cross sum.** On an S function P⃗ψ = −i(ψ₁ r̂₁ + ψ₂ r̂₂) (the derivatives in r₁₂ cancel), so δQ_X ψ = i n⃗ F_δ with **F_δ = −(Z/2)[ψ₂/(r₁³r₂) ∓ ψ₁/(r₁r₂³)]** (upper sign B; derived by SymPy). n⃗ F_δ is as singular at a nucleus as n⃗ F (1/r₁² times a function of the direction) and regular where the electrons meet. Its regularizing function is **u_δ = −(Z/2)[ψ₂ r₂/(r₁(r₁² + r₂²)) ∓ ψ₁ r₁/(r₂(r₁² + r₂²))]**: it tends to (coefficient of 1/r₁³)/r₁ at nucleus 1 and leaves n⃗ u_δ regular at nucleus 2. With g_δ = (H − E)(n⃗ u_δ): ⟨f|G|f_δ⟩ = ⟨f − g|G|f_δ − g_δ⟩ − ⟨U|f_δ⟩ − ⟨f|U_δ⟩ + ⟨g|U_δ⟩ (the transformed form). Stored beside it: the plain sum, and the two half-transformed forms ⟨f − g|G|f_δ⟩ − ⟨U|f_δ⟩ and ⟨f|G|f_δ − g_δ⟩ − ⟨f|U_δ⟩. All four are one number in a complete basis.
  5. Nested Pᵉ bases share one quadrature, as the Dᵉ bases of run 17.
- **Why the Pᵉ bases stop at Ω_P = 8.** Run 6's noise diagnostic: at Ω_P = 10 the sum amplifies noise of its right-hand side about two thousand times more than at Ω_P = 8 (3 × 10⁻⁷ against 1.4 × 10⁻¹⁰ for noise of 10⁻¹²). A derivative by differences divides that by h = 1/100.

### 24b. Checks with a known answer or by an independent route (`tests/test_w2_recoil_e6_ii_iii_slow.py`, fifteen, slow)

Thirteen tests passed before the rule was pushed (13:59:05). Two more, both SymPy and both about the sign of the recoil terms, were added after the comparison: the fourteenth at 14:15 (the recoil terms from the paper's general Hamiltonian) and the fifteenth at 14:31 (that Hamiltonian against itself: one two-body law gives its nuclear, its electron–electron and its recoil terms). Both pass.

- **The operators against their printed formulas, sign included, without SymPy.** Q_X ψ and δQ_X ψ of the 2³S function itself, from the formulas as printed, with Cartesian gradients by central differences at six random points: equal to i n⃗ F ψ and i n⃗ F_δ ψ of the code to 10⁻⁶ (the bound of the test), for B and for C. **This fixes the sign of both functions that enter the cross sum.** A second test does the same for F_δ with SymPy's Cartesian chain rule on an explicit function.
- **Exact zeros.** A function n⃗ f(r₁)g(r₂) is a p·p product and a momentum connects l to l ± 1, so p⃗₁·p⃗₂ has no element between two Pᵉ functions without r₁₂. The exact kernel gives zero for all 126 pairs tried, and not zero with one power of r₁₂.
- **The two gradient forms give the same matrix exactly**, for both symmetries; the four other matrices equal those of `pe_states`.
- **The exact matrices of p⃗₁·p⃗₂ and of T against a quadrature of Φ_m·(operator Φ_n)** with the operator of item 2: equal inside 2 × 10⁻⁷ of the largest element (the bound of the test). The two derivations share only the vector n⃗.
- **(operator)(n⃗ s) is parallel to n⃗** for an unspecified s, for both operators. **The split terms add up to run 6's stored F, u and g₀**; the stored terms equal a fresh derivation.
- **⟨Φ_n|g⟩ = ⟨(H(t, κ) − E)Φ_n|U⟩** at t = 0.03, κ = 0.05 for five basis functions and both operators (inside 5 × 10⁻⁶, quadrature): the operators act on the singular U on one side and on the regular basis function on the other. The same for g_δ and U_δ.
- **The cancellation decides the two factors.** With U_nuc/(1 + t), |F − g|/|F| falls by ten when r₁ falls by ten at a nucleus; with 1/(1 + t − κ) it stays at |1 − (1 + t)/(1 + t − κ)|. With U_ee/(1 + t − κ) the same holds where the electrons meet (E_B); with 1/(1 + t) it fails by |κ|/(1 + t). So the plan of 23g was right. The cross function passes the same test at both nuclei.
- **One tiny row from start to end** (Ω_S = 4, Ω_P = 2, order 6): at κ = 0 the production code returns `spin_second_order.second_order` for the same state and bases to 2 × 10⁻¹¹.
- **In the production points:** at κ = 0 the eight rows that run 6 stored (Ω_P = 6 and 8, both S bases, both operators) are returned to 4.6 × 10⁻¹³ or better; the stretched states follow E_X (1 + t)⁻⁵ to 2 × 10⁻⁸ at Ω_P = 8; ⟨g|U_δ⟩ equals ⟨U|g_δ⟩ to 3 × 10⁻⁹ (B) and 4 × 10⁻¹¹ (C).
- **Not checked by a known answer: the cross sum itself.** Its support is the four forms (24d), the tests of F_δ, and the fact that the same code, with the other value of one sign, gives the published E_ii.

### 24c. The rule (docstring of `recoil_e6_ii_iii.py`), fixed in 11e9b26 before any production point

- Quadrature: `ea_prime.log_rule`, order 8, as run 6's rows. h = 1/100; t = 1/1000.
- **Points:** Ω_S = 12 (658 functions) with Ω_P = 4, 6, 8 (57, 134, 260 functions for B; 48, 118, 235 for C) at κ = 0, ±h; Ω_S = 10 (411 functions) with the same Pᵉ bases at κ = 0, ±h, ±2h and t = ±1/1000. The cross sums at κ = 0.
- **S = −5 E_X**, u(S) = 5 u(E_X), from `spin_second_order_23S.json` (run 6's rule).
- **M:** the three-point derivative at (12, 8). u(M) = twice the step from Ω_P = 6, plus twice the step from Ω_S = 10, plus |five-point − three-point| at (10, 8), plus (the scaling check's relative error at (10, 8)) × |M|, plus a noise term: the largest change, in three draws, of the second-order part at κ = 0 under relative noise 10⁻¹² of its right-hand side, divided by h.
- **X:** the transformed cross sum at (12, 8). u(X) = twice the step from Ω_P = 6, plus twice the step from Ω_S = 10, plus |transformed − the mean of the two half-transformed forms|, plus |⟨g|U_δ⟩ − ⟨U|g_δ⟩| (a quadrature error), plus a noise term.
- **E = S + M + X; u = u(S) + u(M) + u(X).** The same rule for both parts.
- **No value if** a point is missing; or the sum at κ = 0 differs from run 6's stored row by more than 2 × 10⁻¹¹; or |Hellmann–Feynman| > 10⁻⁹; or the plain sum does not lie above the transformed one; or ⟨g|U_δ⟩ and ⟨U|g_δ⟩ differ by more than 10⁻⁶ (relative).
- Compared, after our numbers are pushed: E_ii and E_iii against PYP16 Table 3 (target records).
- **Seen by the agent before the rule was pushed:** the two printed values; S_B = +0.093 610 4 and S_C = +0.005 538 8, so what M + X must be for agreement (−0.049 15 and +0.019 57); run 6's noise diagnostic; and **one trial row, stored nowhere** (Ω_S = 6, 118 functions; Ω_P = 2 and 4; order 6; κ = 0, ±h; t = ±1/1000; started 13:47:22). At Ω_P = 4 it gave, for B, M = −0.002 852 36 and X = −0.046 304 06, so S + M + X = 0.044 454 0 against the printed 0.044 46; for C, M = +0.005 795 79 and X = −0.013 776 74, so **S + M + X = −0.002 442 2 against the printed +0.025 11, and S + M − X = 0.025 111 3**. Scaling errors 9.9 × 10⁻⁴ (B) and 7.5 × 10⁻³ (C). **So I knew, before fixing the rule, that E_ii would land on the printed value and that E_iii would not, and that the gap is the sign of X_C.**
- **What I did between seeing that and pushing the rule** (13:51 to 13:59), none of which changed a formula of the code: (1) read the paper's general Hamiltonian (eq. label `07`, line 168) for the sign of the recoil term; (2) wrote the finite-difference test of the operators' signs (24b, first item), which passed for both; (3) changed one line of the rule: the difference of ⟨g|U_δ⟩ and ⟨U|g_δ⟩ had a guard of 10⁻⁹ and no term in u in my first draft; the trial row showed it to be 10⁻⁶ at order 6, a run at order 8 on a tiny basis (Ω_S = 4, Ω_P = 2) showed 3 × 10⁻⁹, and the rule now has a guard at 10⁻⁶ and a term in u.
- **How the points were chosen:** by what fits one run, and by the noise argument of 24a.

### 24d. The points, and the values by the rule (`recoil_e6_ii_iii_rows/s*_*.json`, `e6_recoil_ii_iii_23S.json`, `.txt`)

**B (E_ii).** S = −5 E_B = **0.093 610 381 (u 2.26 × 10⁻⁶)**.

| Ω_S | Ω_P | E_B at κ = 0 | M, three-point | M, five-point | scaling error | X transformed | X half (left) | X half (right) | X plain |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 4 | −0.018 717 971 469 | −0.002 850 895 1 | −0.002 851 972 4 | 5.3 × 10⁻⁴ | −0.046 296 651 5 | −0.046 257 38 | −0.046 285 73 | −0.043 432 |
| 10 | 6 | −0.018 721 588 017 | −0.002 852 374 2 | −0.002 853 451 1 | 7.0 × 10⁻⁵ | −0.046 295 354 5 | −0.046 232 81 | −0.046 287 57 | −0.044 033 |
| 10 | 8 | −0.018 722 005 138 | −0.002 853 019 0 | −0.002 854 095 7 | 1.9 × 10⁻⁵ | −0.046 295 312 0 | −0.046 261 75 | −0.046 291 27 | −0.044 525 |
| 12 | 4 | −0.018 717 970 624 | −0.002 850 902 4 | | | −0.046 296 639 8 | −0.046 257 36 | −0.046 285 72 | −0.043 432 |
| 12 | 6 | −0.018 721 587 190 | −0.002 852 381 6 | | | −0.046 295 342 7 | −0.046 232 80 | −0.046 287 55 | −0.044 033 |
| 12 | 8 | −0.018 722 004 300 | **−0.002 853 026 3** | | | **−0.046 295 300 2** | −0.046 261 74 | −0.046 291 26 | −0.044 525 |

- **M_B = −0.002 853 026 (u 2.44 × 10⁻⁶):** P basis 1.29 × 10⁻⁶, S basis 1.5 × 10⁻⁸, difference formula 1.08 × 10⁻⁶, scaling 5.3 × 10⁻⁸, noise 3.9 × 10⁻⁹.
- **X_B = −0.046 295 300 (u 1.89 × 10⁻⁵):** P basis 8.5 × 10⁻⁸, S basis 2.4 × 10⁻⁸, half forms 1.88 × 10⁻⁵, quadrature 3.6 × 10⁻¹⁰, noise 2.7 × 10⁻¹¹.
- **E_ii = S + M + X = 0.044 462 054 with u = 2.36 × 10⁻⁵** (α⁶m²/M; 0.114 kHz).

**C (E_iii).** S = −5 E_C = **0.005 538 775 (u 1.74 × 10⁻⁷)**.

| Ω_S | Ω_P | E_C at κ = 0 | M, three-point | M, five-point | scaling error | X transformed | X half (left) | X half (right) | X plain |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 4 | −0.001 107 502 384 | 0.005 795 657 9 | 0.005 794 882 5 | 1.3 × 10⁻⁴ | −0.013 774 604 6 | −0.013 727 69 | −0.013 768 15 | −0.012 443 |
| 10 | 6 | −0.001 107 700 832 | 0.005 795 421 3 | 0.005 794 646 0 | 3.8 × 10⁻⁵ | −0.013 774 969 4 | −0.013 749 44 | −0.013 771 31 | −0.012 712 |
| 10 | 8 | −0.001 107 742 647 | 0.005 795 385 9 | 0.005 794 610 6 | 2.0 × 10⁻⁵ | −0.013 774 979 2 | −0.013 759 46 | −0.013 773 06 | −0.012 926 |
| 12 | 4 | −0.001 107 502 154 | 0.005 795 653 2 | | | −0.013 774 598 5 | −0.013 727 69 | −0.013 768 14 | −0.012 443 |
| 12 | 6 | −0.001 107 700 600 | 0.005 795 416 7 | | | −0.013 774 963 2 | −0.013 749 43 | −0.013 771 30 | −0.012 712 |
| 12 | 8 | −0.001 107 742 415 | **0.005 795 381 3** | | | **−0.013 774 973 0** | −0.013 759 45 | −0.013 773 06 | −0.012 926 |

- **M_C = +0.005 795 381 (u 9.7 × 10⁻⁷):** P basis 7.1 × 10⁻⁸, S basis 9.3 × 10⁻⁹, difference formula 7.8 × 10⁻⁷, scaling 1.1 × 10⁻⁷, noise 9.4 × 10⁻¹¹.
- **X_C = −0.013 774 973 (u 8.75 × 10⁻⁶):** P basis 2.0 × 10⁻⁸, S basis 1.2 × 10⁻⁸, half forms 8.72 × 10⁻⁶, quadrature 4 × 10⁻¹³, noise 6.4 × 10⁻¹².
- **E_iii = S + M + X = −0.002 440 817 with u = 9.9 × 10⁻⁶** (α⁶m²/M; −0.006 kHz).

Remarks on both:

- **Every guard holds.** At κ = 0 the rows equal run 6's stored ones (largest difference 4.6 × 10⁻¹³; run 6 stored twelve decimals). Hellmann–Feynman at Ω_S = 10: −9.6 × 10⁻¹¹. The plain sum lies above the transformed one at every point. ⟨g|U_δ⟩ against ⟨U|g_δ⟩: −2.8 × 10⁻⁹ (B), −4 × 10⁻¹¹ (C), relative.
- **The transformed cross sum has all but stopped moving:** steps in Ω_P of +1.3 × 10⁻⁶ and +4.3 × 10⁻⁸ (B), −3.6 × 10⁻⁷ and −9.8 × 10⁻⁹ (C). The plain sum is still 4 % (B) and 6 % (C) away and creeping towards it. The half-transformed forms lie between 2 × 10⁻⁶ and 3.4 × 10⁻⁵ from it and converge slowly.
- **My rule's u is dominated by a poor yardstick.** 80 % of u(E_ii) and 88 % of u(E_iii) is the distance of the half-transformed forms from the transformed one. Those forms converge like the geometric mean of the plain and the transformed sum, so they measure their own error, not the transformed sum's. I fixed the term before I knew its size and have not shrunk it. Without it u(E_ii) would be 4.8 × 10⁻⁶ and u(E_iii) 1.2 × 10⁻⁶.
- **The three-point formula's error is known and not corrected** (as in run 17): the five-point M lies 1.08 × 10⁻⁶ (B) and 7.8 × 10⁻⁷ (C) below the three-point one at every row of Ω_S = 10. The rule holds that in u. With the five-point M of (10, 8), E_ii would be 0.044 460 98 and E_iii −0.002 441 59.
- **The check with a known answer.** At (10, 8) the stretched states give E_X(t)(1 + t)⁵/E_X(0) − 1 = ±1.9 × 10⁻⁸ (B) and ±2.0 × 10⁻⁸ (C) at t = ±1/1000: a derivative by differences in these bases is wrong by 2 × 10⁻⁵ of E_X. In full (applied to S) that would be 1.8 × 10⁻⁶ and 1.1 × 10⁻⁷.
- **The plain sum's derivative** (reported only): −0.003 84, −0.003 75, −0.003 59 (B) and +0.005 12, +0.005 26, +0.005 37 (C) at Ω_P = 4, 6, 8, moving towards the transformed values.
- **Sizes.** For B the cross part is sixteen times the mass-polarization part and half the stretching part, with the other sign. For C the cross part is twelve times E_C itself: the recoil term of H_C needs no correlation between the electrons, while H_C acting on the S state does.

### 24e. The comparison (`compare_w2_output.txt`; run after f0b0c6a was pushed), and the open question about E_iii

- **Row "E_ii of E^(6,1)":** ours 0.044 462 054 (u 2.4 × 10⁻⁵) against PYP16 Table 3's 0.044 46. The difference is +2.05 × 10⁻⁶ with U = 2.9 × 10⁻⁵: **agree**. U is six times the reference's half last digit, because of the yardstick of 24d; the difference itself is inside the printed rounding.
- **Row "E_iii of E^(6,1)":** ours −0.002 440 817 (u 9.9 × 10⁻⁶) against the printed +0.025 11. The difference is −0.027 551 with U = 1.5 × 10⁻⁵. **The rule's word is "disagree".**
- **That word is arithmetic, not a finding.** PREREGISTRATION.md section 2 calls a term "disagree" only when the independent checker and the expert reviewer have confirmed it. Neither has looked. The table now prints a footer saying so; the footer changes no verdict.
- **The whole gap is one sign.** With the sign of the cross part reversed, the same three numbers give **S + M − X = 0.025 109 1**, which is the printed 0.025 11 within its rounding (0.025 108 4 with the five-point M). So our S and M and the size of our X are what the paper's number holds; only the sign of X_C differs. For E_ii the printed sign gives the printed value, and the reversed sign would give 0.137.
- **What I checked on our side, and what each check can and cannot show.**
  1. *The code holds the operators as printed, sign included* (the finite-difference test of 24b). It cannot show that the printed formula is what the authors computed.
  2. *The printed signs follow from the paper's own general Hamiltonian.* Its eq. label `07` (line 168) holds −(Zα/(2mM)) Σ_a (r⃗_a/r_a³ × P⃗_I)·σ⃗_a with the momentum P⃗_I of the nucleus, and in the centre-of-mass frame P⃗_I = −P⃗. Split by σ⃗_a = (σ⃗₁ + σ⃗₂)/2 ± (σ⃗₁ − σ⃗₂)/2 this is exactly the recoil term of eqs. `49` and `50`, with the same sign for both (a SymPy test, added after the comparison). The same test shows what the sign means: with the printed signs the spin of electron 2 couples at r⃗₂; with the other sign in H_C alone it would couple at r⃗₁. *And eq. `07` agrees with itself* (a second SymPy test, added at 14:31): all its spin–orbit terms have one form, q[−(1/4)σ⃗·(r⃗ × p⃗_own) + (1/2)σ⃗·(r⃗ × p⃗_partner)]/r³ for a spin at the vector r⃗ from a partner with charge product q. With the other electron as partner (q = 1) and the nucleus at rest (q = −Z) this is the whole of run 6's H_B and H_C, whose sums E_B and E_C agree with the published ones and depend on those relative signs. With the moving nucleus as partner (p⃗_partner = P⃗_I = −P⃗) the same law gives the recoil terms exactly as the code holds them, and it fails when the recoil term of H_C is reversed. It shows that the paper's recoil term has the sign of its own other terms; it does not derive the Breit interaction.
  3. *The same code gives E_ii.* The cross sums of B and C run through the same functions; they differ in one sign (`sign2`) and in the electron–electron part of U. An error in the machinery of the cross sum would have to spare B.
  4. *The sign of X_C is not a property of the transformation.* The plain sum, which uses no U at all, is −0.012 9 and moving towards −0.013 8.
  5. *A rough argument for a negative X_C* (reasoning, not code): where one electron is far out, Q_C and δQ_C both hold a term r⃗₂/r₂³ × p⃗₁ with the same sign (−1/4 from the electron–electron term, −Z/2 from the recoil term), so the two functions point the same way and a negative resolvent gives a negative sum.
- **What I could not check.** (a) What the authors' program did. (b) The 2³P column (1.197 09 for E_iii), which we do not compute. (c) The Breit–Pauli recoil term itself: I took the paper's eq. `07` as given. For one electron it gives the factor 1 + 2m/M on the spin–orbit term, which is the hydrogen result as I remember it; I did not look up a source in this run. The second SymPy test of item 2 shows only that eq. `07` treats the nucleus as it treats the other electron. (d) Our own number: no second code path exists. E_iii has 1P^e intermediate states and E_ii 3P^e ones, so "the same code gives E_ii" is strong but not complete.
- **Two readings, and I cannot choose between them.** (A) We are wrong: something in my reading of eq. `50`, or in how the cross term enters `Eiii`, differs from what the authors mean, in a way that none of the checks above can see. (B) The printed E_iii of 2³S holds the cross term 2⟨H_C G δ_M H_C⟩ with the opposite sign to eq. `50`. The overall sign of H_C does not matter for E_C itself, so a sign convention that is harmless there would show up exactly here.
- **How much it is.** 0.027 55 α⁶m²/M is 0.070 kHz. If reading (B) held, PYP16's sum would go from −11.691 45 to −11.719 00 and its δ_M E⁽⁶⁾ from −29.91 to −29.98 kHz; the mα⁶ recoil row of PYP21 Table 6 (−0.030 MHz) would keep its printed digits. **The helium anomaly is 477 kHz, seven thousand times larger. This question has no bearing on it.**
- **What would decide it:** the blind checker's own derivation of the sign and its own number (R3c; one sentence added to its "Do", which names no number of ours); the expert; the authors. If it is confirmed, POLICIES.md asks for private disclosure to the authors before publication. **This note is in a public repository, and so is this run's transcript. I contacted nobody.**
- **Where the table stands. Twenty-seven rows have a value: twenty-five agree, one (the oldest E′_A cross-check) is in between, and one (E_iii) carries the word "disagree", unconfirmed. One row, the mα⁶ recoil row, has no value:** six of its seven parts have one; E_i (published 1.190 05) is not computed. This is not a gate decision.
- **The six parts computed so far** add to −12.909 028 (ours); the six printed values add to −12.881 47. The difference, −0.027 56, is that of E_iii. Not a row of the table.

### 24f. Order of events (UTC)

1. 13:38 to 13:45: journal, task entry, section 23, the codes of runs 6 and 17. No owner commit since run 17; no tables of R3a. 13:39: PYP16 downloaded again (same SHA-256).
2. 13:45 to 13:47: `recoil_e6_ii_iii.py`; 13:46:48: the terms derived and stored (4 s).
3. **13:47:22: the trial row started** (24c). 13:48:20: I read its κ points; by 13:51 its stretched states, and I had worked out S + M + X for both parts and S + M − X for C.
4. 13:48:31: the first run of the tests stopped at a wrong line of a test (24g, mistake 1). 13:51 to 13:55: the paper's eq. `07` read; the finite-difference test written. 13:55:23: twelve tests passed, one failed on a bound I had guessed (24g, mistake 2). 13:57:25: the asymmetry at order 8 measured on a tiny basis; the rule's line changed.
5. 13:59:05: thirteen tests passed. **13:59:14: 11e9b26 pushed, the code and the rule. 13:59:19: five production processes started.**
6. 14:02 to 14:11: the ten points stored. I read points as they came (14:07 and 14:11), before the rule was applied.
7. **14:11:17: the rule applied. 14:11:35: f0b0c6a pushed, our numbers. 14:11:54: `compare_w2.py`.** Its table is in fc1b1c8 (14:12:25), with the footer and the two table tests.
8. 14:13:14: one diagnostic pair outside the rule started (24h), and the fast tests.
9. 14:14 to the end: the test of the stored points, the two SymPy tests of the sign (14:15 and 14:31), these notes, the task entry, the claims and the journal.

### 24g. Items for the owner, my own mistakes, and the plan for the next run (replaces the plan of 23g)

- **Items for the owner** (decisions, not work an agent can do):
  1. **E_iii.** Read 24e. Please decide who looks at it first (the blind checker R3c, the expert), and how POLICIES.md's disclosure steps apply to a note that is already public. I have written it as a question and contacted nobody.
  2. **The word "disagree" and the footer.** The script prints the rule's word. I added a footer to the table that says how to read it. If you would rather have the row shown another way until the checker has run, say so.
  3. **The rule was written knowing how both comparisons would come out** (24c). For E_ii it could hardly fail after the trial row; for E_iii it could hardly pass. What the production adds is the size of u and the convergence of each piece.
  4. **My u is generous: five times (E_ii) and eight times (E_iii) what the other terms give** (24d), from one term of the cross sums that I chose before I knew its size.
  5. **I added two tests after the comparison** (the sign from eq. `07`, and eq. `07` against itself). They test the paper's formulas against each other and change nothing in the code or the numbers.
  6. **Scope.** Still no word on whether the gate needs the mα⁶ recoil row. Six of its seven parts have a value. R3 has cost $344 in seventeen logged runs; W2's cap is $3,000; the whole project stands at $1,553 logged. To stop, say so in the task entry or set R3 to `blocked`.
  7. **The factor π of 19f** is unchanged: it still needs an independent reading. With E_iii there are now two open questions about PYP16, both for the same readers.
  8. **Target records.** PYP16's two operator tables have none.
  9. R3a (the Bethe logarithm on larger bases) is still needed for the sharp ln k₀.
- **My own mistakes in this run:**
  1. One new test built basis functions with exponents as strings where the code needs exact rationals. The test stopped; the code was not involved. Fixed before any commit.
  2. One new test, and the first draft of the rule, held a bound of 10⁻⁸ and 10⁻⁹ on a difference that is a quadrature error of 10⁻⁶ at order 6 and 3 × 10⁻⁹ at order 8. I measured it and changed both before the push (24c).
  3. One line of a table test asserted that the letters "NOT" do not occur in the table, which holds the word "NOTES". Fixed before the commit.
  4. The half-forms term of u(X) (24d): chosen blind; with it u is five times (E_ii) and eight times (E_iii) what the other terms give.
  5. The rule takes the three-point derivative for M where a five-point one exists at the smaller S basis; its known error (10⁻⁶) is in u and not corrected. Run 17 had the same weakness and I repeated it.
  6. The second SymPy test of the sign called a helper of run 6 with a wrong argument (the electron–electron coefficient 1 in place of the operator's own) and failed on its first run. The code was not involved. Fixed before any commit.
- **Plan for the next run.**
  1. **E_i** (eq. label `Ei`), the last and largest part (published 1.190 05): H_R (eq. label `61`), whose terms have different numbers of inverse lengths, so the stretching part is a sum over terms and not one factor; δ_M H_R (eq. label `62`); and the reduced resolvent, because the intermediate states have the symmetry of the state itself. It builds on the E′_A code of runs 5 to 11.
  2. **A known answer for the cross sum,** before or beside E_i: choose a regular function W = n⃗ w, form (H − E)W with `apply_reduced`, and require ⟨f|G|(H − E)W⟩ = −⟨f|W⟩ from the cross-sum code. It tests the machinery of 24a item 4 with an exact answer. It cannot test the sign of δ_M H_C; only an independent derivation can.
  3. **ln k₀** by its rule (docstring of `bethe_family_spark.py`) when the tables of R3a exist; push the value, then compare.
  4. Optional: E_D at Ω_D = 10 (item 4 of 13f), which sharpens E_D and E_iv.
  5. Costs to plan with (five processes on four logical cores): exact matrices 170 s (Ω_S = 10) and 210 s (Ω_S = 12) with Ω_P ≤ 8; a point 90 to 200 s and 280 to 310 s.

### 24h. One diagnostic pair outside the rule: κ = ±2h at Ω_S = 12 (`recoil_e6_ii_iii_rows/diagnostic_s12_k2.json`, `diagnostic_s12_k-2.json`)

- **Why.** The rule's value is a three-point derivative, and its allowance for that formula's error comes from Ω_S = 10. Two cores were free after the comparison.
- Started at 14:13:14, after the comparison (14:11:54). Stored at 14:18 under names the rule does not read. No rule reads it; one test does.
- **With the pair the five-point derivative exists at the value's bases:**

| Ω_P (Ω_S = 12) | 4 | 6 | 8 |
|---|---|---|---|
| M_B, three-point (the rule's) | −0.002 850 902 4 | −0.002 852 381 6 | −0.002 853 026 3 |
| M_B, five-point | −0.002 851 979 7 | −0.002 853 458 5 | −0.002 854 103 0 |
| five-point − three-point | −1.077 × 10⁻⁶ | −1.077 × 10⁻⁶ | −1.077 × 10⁻⁶ |
| M_C, three-point (the rule's) | 0.005 795 653 2 | 0.005 795 416 7 | 0.005 795 381 3 |
| M_C, five-point | 0.005 794 877 8 | 0.005 794 641 3 | 0.005 794 605 9 |
| five-point − three-point | −7.75 × 10⁻⁷ | −7.75 × 10⁻⁷ | −7.75 × 10⁻⁷ |

- **Reading.** The three-point formula's error at (12, 8) is 1.0768 × 10⁻⁶ (B) and 7.7535 × 10⁻⁷ (C); the rule's terms, taken from (10, 8), are the same to four digits. So that term of u was the right size, and it is a known shift, not a scatter. With the five-point M: **E_ii would be 0.044 460 977**, which is 9.8 × 10⁻⁷ above the printed 0.044 46; **E_iii would be −0.002 441 592**; and S + M − X for C would be 0.025 108 354, which is 1.6 × 10⁻⁶ below the printed 0.025 11.
- Hellmann–Feynman at Ω_S = 12 with the five energies: −9.6 × 10⁻¹¹. The fourth differences of E_X(κ) are smooth (−2.0 × 10⁻⁸ for B, −1.0 × 10⁻⁸ for C): no sign of noise in the points.
- It changes no value and no u.

## 25. Run 19 (2026-12-16): a known answer for the cross-sum code of run 18; E_i, the last part of the mα⁶ recoil row: the operators and the split, derived and checked; a hydrogen-like 1s state in closed form. No new helium value and no new comparison

Preregistered work. **No number of ours was compared with a published one in this run, and `compare_w2.py` was not run** (nothing it reads changed): the table stands as after run 18 (24e). Not blind: PYP16's Table 3 (E_i = 1.190 05) was known throughout. What the published numbers imply for the pieces not yet computed is written down in 25g, before those pieces exist.

### 25a. Why this run, and what it is not

- **No commit of the owner** since run 18, and the tables of R3a do not exist. So the plan of 24g: E_i (item 1) and a known answer for the cross-sum code (item 2).
- **Item 2 is done** (25b). **Of item 1 only the base is done:** what E_i is as a derivative (25c), its printed operators re-derived (25d), a split that the existing codes can compute (25e), closed forms on a hydrogen-like 1s state (25f), the new operators at a point, and one trial that shows sign and size on helium (25h). **E_i has no value.** It needs at least two more runs (25j).

### 25b. A known answer for the cross-sum code (`cross_sum_known_answer.py`; stored `cross_sum_known_answer.json`, `.txt` at order 8 and `cross_sum_known_answer_order10.json`, `.txt`)

- **The identity.** For any W = n⃗ w in the domain of H, G(H − E)W = −W with G = (E − H)⁻¹. So ⟨f|G|(H − E)W⟩ = −⟨f|W⟩ for the function f = n⃗F of Q_Xψ, and ⟨(H − E)W|G|f_δ⟩ = −⟨W|f_δ⟩ for the function f_δ = n⃗F_δ of δQ_Xψ: the two functions that enter run 18's cross sums. The right sides are plain integrals.
- **What runs through the cross-sum code:** F, F_δ, u, g, u_δ, g_δ from `recoil_e6_ii_iii.functions_at`; the vectors over the Pᵉ bases; the exact matrices; `resolvent_bilinear`; the factor 2w/⟨ψ|ψ⟩ of the stored rows. Four forms per operator: left plain ⟨f|G|f_W⟩; left transformed ⟨f − g|G|f_W⟩ − ⟨U|f_W⟩; right plain ⟨f_W|G|f_δ⟩; right transformed ⟨f_W|G|f_δ − g_δ⟩ − ⟨f_W|U_δ⟩. The transformed forms also test g = (H − E)U and g_δ = (H − E)U_δ inside the resolvent.
- **W:** regular and outside the span of every basis: three primitives with exponents (3, 1) (the bases hold (5/2, 4/5) and (4, 4)), coefficients 1, 0.5, −0.3 for (a, b, c) = (0, 0, 0), (1, 0, 1), (0, 2, 0), symmetrized with the sign of the operator's own Pᵉ space. f_W = (H − E)W by `basis_function_terms`.
- **State:** 2³S at Ω_S = 8 (235 functions). The identity holds for any state function, so a small S basis is enough.

Form minus exact answer (every number carries the factor 2w/⟨ψ|ψ⟩; exact answers at order 10: B left −0.079 947 311, right −1.492 330 556; C left −0.017 636 887, right −0.671 423 401):

| operator, order | Ω_P | left plain | left transformed | right plain | right transformed |
|---|---|---|---|---|---|
| B, 8 | 4 | +1.20 × 10⁻⁵ | +2.19 × 10⁻⁶ | +2.39 × 10⁻⁴ | −6.08 × 10⁻⁶ |
| B, 8 | 6 | +1.56 × 10⁻⁷ | −9.9 × 10⁻⁹ | +3.82 × 10⁻⁶ | +1.15 × 10⁻⁷ |
| B, 8 | 8 | +2.05 × 10⁻⁸ | +8.0 × 10⁻⁹ | +2.53 × 10⁻⁶ | +1.33 × 10⁻⁷ |
| B, 10 | 4 | +1.20 × 10⁻⁵ | +2.19 × 10⁻⁶ | +2.39 × 10⁻⁴ | −6.21 × 10⁻⁶ |
| B, 10 | 6 | +1.44 × 10⁻⁷ | −1.80 × 10⁻⁸ | +2.52 × 10⁻⁶ | −1.77 × 10⁻⁸ |
| B, 10 | 8 | +1.40 × 10⁻⁹ | +7.5 × 10⁻¹¹ | +2.73 × 10⁻⁸ | +5.7 × 10⁻¹⁰ |
| C, 8 | 4 | −1.24 × 10⁻⁶ | +2.05 × 10⁻⁷ | +1.03 × 10⁻⁴ | +2.12 × 10⁻⁶ |
| C, 8 | 6 | −1.58 × 10⁻⁸ | +1.6 × 10⁻⁹ | +1.51 × 10⁻⁶ | +4.09 × 10⁻⁸ |
| C, 8 | 8 | +8.7 × 10⁻⁹ | +7.5 × 10⁻¹¹ | +1.28 × 10⁻⁶ | +6.01 × 10⁻⁸ |
| C, 10 | 4 | −1.24 × 10⁻⁶ | +2.05 × 10⁻⁷ | +1.03 × 10⁻⁴ | +2.06 × 10⁻⁶ |
| C, 10 | 6 | −2.19 × 10⁻⁸ | +1.7 × 10⁻⁹ | +6.97 × 10⁻⁷ | −1.85 × 10⁻⁸ |
| C, 10 | 8 | −2.9 × 10⁻¹⁰ | +4.2 × 10⁻¹² | +6.05 × 10⁻⁹ | +1.13 × 10⁻¹⁰ |

- **Reading.** At order 10 every form closes on its exact answer, and the error falls about a hundredfold per basis step: at Ω_P = 8 to 1.8 × 10⁻⁸ of the answer or better for the plain forms and 1 × 10⁻⁹ or better for the transformed ones. So **the code's bilinear form ⟨a|G|b⟩ has the right sign, weight and normalization for each of the two functions of the cross sum, for B and for C, and its regularizing functions do what they should.**
- **What it cannot show.** Whether δQ_C itself has the right sign (24e). The test takes F_δ as the code holds it. The open question about E_iii stands as run 18 left it; this run removes one way in which reading (A) of 24e could have been true (a fault in the machinery of the cross sum).
- **A floor at order 8, which is quadrature.** At order 8, the order of run 18's rows, the forms that hold f_δ stop falling at 2.5 × 10⁻⁶ and 1.3 × 10⁻⁷ (B), 1.3 × 10⁻⁶ and 6 × 10⁻⁸ (C); at order 10 they are ninety to five hundred times smaller. Relative to the answers that is 9 × 10⁻⁸ (transformed) to 1.9 × 10⁻⁶ (plain). The left-hand forms stall at order 8 too, lower (4 × 10⁻⁹ to 5 × 10⁻⁷ of the answer). **An inference for run 18's X, not a measurement on it:** a relative quadrature error of that size would be 4 × 10⁻⁹ to 9 × 10⁻⁸ in X_B and 1 × 10⁻⁹ to 3 × 10⁻⁸ in X_C. That is more than the quadrature term of run 18's rule (3.6 × 10⁻¹⁰ and 4 × 10⁻¹³, which only measures one symmetry), and two to three orders below u(X) (1.89 × 10⁻⁵ and 8.75 × 10⁻⁶). No value and no u is changed.

### 25c. What E_i is, by the operator algebra (`recoil_e6_i.matrix_model`)

- **The definition** (PYP16 = arXiv:1610.04060v1, `herecoil.tex`, eq. labels `48`, `59`, `60` to `62`, `66`, `Ei`; the e-print was downloaded again, SHA-256 88eda9fe…0965a9ba as before). With H_M = H + x P⃗²/2 (x = m/M), the spin-independent Breit operator with its recoil term, H_A^M = H_A + x δH_A, δH_A = −(Z/2)[p₁ⁱ(δⁱʲ/r₁ + r₁ⁱr₁ʲ/r₁³) + p₂ⁱ(δⁱʲ/r₂ + r₂ⁱr₂ʲ/r₂³)]Pʲ, is regularized as H_R^M = H_A^M − {H_M − E_M, Q_M}, Q_M = Q + x δQ, Q = −(1/4)(Z/r₁ + Z/r₂ − 2/r), δQ = +(3/4)(Z/r₁ + Z/r₂). **E_i is dF/dx at x = 0 of F(x) = ⟨H_R^M G′_M H_R^M⟩_M** (G′: the reduced resolvent; the intermediate states have the symmetry of the state itself).
- **The paper prints three terms** (label `Ei`) with two differential expressions: D_R (label `61`: P06's H′_A, with the energy E of the atom at rest) and D_δ (label `62`). Which object "H_R" is in the second term, where it acts on G′(P⃗²/2)φ and not on the state, the paper does not say.
- **Checked on random matrices** that obey the only relations the derivation uses ([T, P²] = 0; V, Q and δQ commute; the eigenvalue equations): with D_R χ = [−(E − V)²/2 + [T, V]/2 + B − [T, Q]]χ (B: the rest of H_A) and D_δ φ = [(E − V)(P²/2 − δE) − [P²/2, V]/2 − [P²/2, Q] − [T, δQ] + δH_A]φ,
  - d/dx(H_R^M φ_M) = D_R δφ + D_δ φ with δφ = G′(P²/2)φ (difference 9 × 10⁻¹² of the largest component; the derivative by central differences);
  - dF/dx = ⟨a|G′(P²/2 − δE)G′|a⟩ + 2⟨a|G′(D_R − ⟨H_R⟩)|δφ⟩ + 2⟨D_δφ|G′|a⟩ with a = D_Rφ (difference 1.6 × 10⁻¹¹, relative): **the printed `Ei`, with H_R read as the expression D_R in the second term.**
  - Read as the operator H_A − {H − E, Q} there, the three terms miss dF/dx by 17 % in the same model. **So the printed D_δ belongs to the expression reading.** The total dF/dx does not depend on the reading; this project computes dF/dx.

### 25d. The printed terms, from the commutators (`commutator_forms`, `delta_coefficients`)

- On a generic function of the six Cartesian coordinates (SymPy, coefficient by coefficient): **[T, V]/2 − [T, Q] = −(Z/4)(r⃗₁·∇₁/r₁³ + r⃗₂·∇₂/r₂³)**, the nuclear term of label `61`; **−[P²/2, V]/2 − [P²/2, Q] − [T, δQ] = +(3Z/4)(r⃗₁·∇₂/r₁³ + r⃗₂·∇₁/r₂³)**, the middle terms of label `62`, sign and factor as printed. The terms r⃗_a·∇_a cancel (Z/2 + Z/4 − 3Z/4), and nothing with 1/r is left because P⃗ commutes with r⃗₁ − r⃗₂.
- **The delta functions at the nuclei cancel:** the three commutators hold Z, Z/2 and −3Z/2 times πδ³(r_a). That is what fixes δQ = (3/4)(Z/r₁ + Z/r₂).
- With the first term (E − V)(P²/2 − δE) (25c) and δH_A = −Z Σ_a p_aⁱVⁱʲ(r_a)Pʲ (label `48` with Vⁱʲ of label `64`), **every term of label `62` is reproduced from the definitions.** Unlike E_iii, nothing here hangs on a sign that only the paper's general Hamiltonian fixes, except δH_A itself, which is taken from label `48`.

### 25e. A split the existing codes can compute (`stretch_generator`; the law is tested on hydrogen in 25f)

- **Why not "S = one factor times E′_A" as in runs 17 and 18.** D_R is kept with the energy of the atom at rest, and its parts hold different numbers k of inverse lengths: −E²/2 (0), EV (1), −V²/2 (2), −(Z/4)Σ r⃗_a·∇_a/r_a³ − p₁V(r)p₂ (3), ∇₁²∇₂²/4 (4). Under H + tT every length is multiplied by 1 + t, so for N(t) = ⟨D_Rφ_t|G′_t|D_Rφ_t⟩: dN/dt = Σ_kl (1 − k − l)⟨D_kφ|G′|D_lφ⟩ = −E′_A − 2⟨[Σ_k (k − 1)D_k]φ|G′|D_Rφ⟩.
- **The split,** with P⃗²/2 = T + p⃗₁·p⃗₂ (run 15):
  **E_i = −E′_A + dN/dκ + 2⟨Yφ|G′|D_Rφ⟩,**
  Yφ = D_δφ − [E²/2 − V²/2 − (Z/2)Σ_a r⃗_a·∇_a/r_a³ − 2p₁V(r)p₂ + (3/4)∇₁²∇₂²]φ.
  E′_A = ⟨D_Rφ|G′|D_Rφ⟩ is run 11's value (−17.189 815 0, u 1.4 × 10⁻⁶). N(κ) is the same sum for the state of H + κ p⃗₁·p⃗₂ with the expression D_R kept (E of the atom at rest). The last term is a cross sum, as in run 18, now in the S space.
- **What is code and what is not yet.** The bracket Σ_k (k − 1)D_k is formed in code from the parts; the law is confirmed on a hydrogen-like 1s state by brute force (25f), where only the parts with k ≤ 3 without a second electron occur. That each part of D_R scales with its number of inverse lengths is read off the operators; the helium code must test it with stretched states (t = ±1/1000), as runs 15 to 18 did.
- **At the singular points: measured in 25h, not yet derived in code.** Before measuring I had written here that Yφ behaves at a nucleus as D_δφ does, with (3Z/4) r̂₁·∇₂φ/r₁² as its only 1/r₁² term. **That was wrong for Yφ** (right for D_δφ). The bracket brings the pair −V²/2 and −(Z/2)Σ_a r⃗_a·∇_a/r_a³. Their S-wave 1/r₁² parts cancel through the cusp of the state at the nucleus, and the part of φ that is linear in the direction of r⃗₁ leaves a second term of the same kind as the first. Where the electrons meet, Yφ holds the two terms that make D_Rφ singular there, −p₁V(r)p₂ and ∇₁²∇₂²/4, with the factors −2 and −3; the measured 1/r³ term is −3 times that of D_Rφ. These are terms of the kind runs 6 and 8 removed with regularizing functions.

### 25f. A hydrogen-like 1s state in closed form (`hydrogen_1s`, `two_body_formula_1s`; `recoil_e6_i_checks.txt`)

- For one electron the whole perturbation is a stretch: the state of (1 + x)p²/2 − Z/r is exp(−ζr) with ζ = Z/(1 + x), and the two resolvent functions are elementary (one holds ln r). Everything is exact (SymPy):
  - D_Rφ/φ = −Z⁴/8 + Z³/(2r) − Z²/(4r²); **D_δφ/φ = Z⁴/2 − Z³/(2r)** (no 1/r² term); Yφ/φ = 3Z⁴/8 − Z³/(2r).
  - **E′_A(1s) = −Z⁶/4** (−16 at Z = 2); dN/dx = +Z⁶/4; 2⟨D_δφ|G′|D_Rφ⟩ = −Z⁶/4; **E_i(1s) = 0**; 2⟨Yφ|G′|D_Rφ⟩ = −Z⁶/4.
  - dN/dx by brute force (N(x) from the state and the resolvent of the stretched atom, differentiated) equals −E′_A − 2⟨bracket|G′|D_R⟩: the stretching law of 25e. The split E_i = −E′_A + 2⟨Y|G′|D_R⟩ holds. Ten internal checks are exactly zero.
- **A known hydrogen result on the same side.** The two-body formula of hydrogen (CODATA 2010, arXiv:1203.5425v1, eq. label `eq:relred`, as run 16 transcribed it; not checked blind) has no term of order (Zα)⁶ m²/M for 1s (and none at (Zα)⁴, run 16). Beyond that formula hydrogen has only the pure-recoil term, which PYP16 keeps in H₈ (part E_vii). So E_i + E_v + E_vi should vanish on a 1s ion; with E_i(1s) = 0 that says E_v + E_vi = 0 there. **Not tested in this run** (it needs the one-electron forms of PYP16's first-order operators).
- **These are known answers for the helium code:** with the second electron removed it must return −Z⁶/4 for E′_A and for the cross sum.

### 25g. What the published numbers imply for the pieces not yet computed (seen; not a comparison)

- With PYP16's E_i = 1.190 05 and our E′_A, agreement would need **dN/dκ + 2⟨Yφ|G′|D_Rφ⟩ = −15.999 765** (−15.999 76 with P06's E′_A). The same sum is exactly −16 for He⁺(1s) (25f). So in 2³S it would differ from the bare ion's value by 2.4 × 10⁻⁴ only, although E′_A itself differs from the ion's by −1.19. In other words E_i(2³S) ≈ −[E′_A(2³S) − E′_A(He⁺)] to 2 × 10⁻⁴.
- For 2³P the printed numbers (E_i = 0.853 52, E′_A = −15.848 510) give −14.995 for the same sum, one unit away from −16. So this is not an identity. Whether it has a reason in 2³S or is an accident, I do not know.
- **I record it because it is knowledge I now have before the computation:** I know what the two missing pieces must add up to, to six digits.
- **Precision.** The cross sum is about −16 and E_i about 1.19. To reach the reference's last digit (5 × 10⁻⁶) the cross sum must be good to 3 × 10⁻⁷ of itself, as E′_A is. The row of PYP21 Table 6 (−0.030 MHz, last digit 1 kHz) needs E_i only to about 0.2 (0.5 kHz).

### 25h. The operators of D_δ at a point, one trial on helium, and Yψ at the singular points (`generic_recoil_operators`, `trial_plain_sums`, `singular_points`; `recoil_e6_i_trial.json`, `recoil_e6_i_singular.json`)

- **New operators on a function s(r₁, r₂, r₁₂)** (SymPy, chain rule, as `ea_pointwise.generic_operators`): ∇₁·∇₂; r⃗₁·∇₂/r₁³ and r⃗₂·∇₁/r₂³; ∇_aⁱ[Vⁱʲ(r_a)∇_bʲ] for ab = 11, 12, 22, 21. **Tested against direct differentiation** of an explicit function of the six Cartesian coordinates at a rational point: equal to 25 digits (the bound of the test), all seven.
- **A trial, not a value** (plain sums, no regularizing function, the state's own basis for the resolvent; D_Rψ, D_δψ and Yψ formed at the quadrature points with the true P⃗²/2 on ψ and δE = ⟨P⃗²/2⟩ from the exact matrix):

| Ω (functions), order 8 | E′_A plain | 2⟨D_δψ\|G′\|D_Rψ⟩ plain | 2⟨Yψ\|G′\|D_Rψ⟩ plain | ⟨D_R⟩ |
|---|---|---|---|---|
| 4 (48) | −14.806 969 | −17.354 310 | −16.105 693 | −2.164 582 |
| 6 (118) | −15.540 747 | −17.382 327 | −16.116 633 | −2.164 503 |
| 8 (235) | −15.943 637 | −17.385 410 | −16.119 656 | −2.164 476 |

- **Reading.** The plain E′_A rows are the ones run 5 saw (−14.807, −15.541, −15.944; the value is −17.189 815), and ⟨D_R⟩ is run 2's ℰ⁽⁴⁾ (−2.164 478): the new code path forms D_Rψ as the old ones do. **The cross sum with Y comes out at −16.12, next to the ion's exact −16:** sign and size of the split are right on helium. Its plain form moves far less than E′_A's (−0.011, −0.003 per step against −0.73, −0.40), as a function without the S-wave 1/r_a² term should.
- **What it implies, with 25g:** if the published E_i is right, dN/dκ must be near +0.12. That is a prediction for a piece that is not computed.
- **It is not a value:** plain sums, small bases, no regularizing function, no u, no rule. Nothing is compared.
- **D_δψ and Yψ at the singular points, measured** (`singular_points`, Ω = 6, 118 functions; estimates at points, not a proof). At nucleus 1, with r₂ = 2 and c the cosine between r⃗₁ and r⃗₂. "Lead" is (3Z/4) r⃗₁·∇₂ψ/r₁³. "Pair" is (Z/2)[Σ_a r⃗_a·∇_aψ/r_a³ + Zψ/r₁²]: what the two terms −V²/2 and −(Z/2)Σ_a r⃗_a·∇_a/r_a³ of the bracket leave in Yψ at order 1/r₁².

| c | r₁² × (D_Rψ, D_δψ, lead, Yψ)/ψ at r₁ = 10⁻⁴ | r₁(D_δψ − lead)/ψ at r₁ = 10⁻², 10⁻³, 10⁻⁴ | r₁(Yψ − lead)/ψ | r₁(Yψ − lead − pair)/ψ |
|---|---|---|---|---|
| +1 | −0.977, +0.091 91, +0.092 25, +0.047 39 | −3.28, −3.32, −3.33 | −8.1, −48, −449 | −3.40, −3.44, −3.44 |
| 0 | −1.000, −0.000 35, −0.000 00, −0.000 06 | −3.37, −3.43, −3.43 | −3.5, −3.3, −0.6 | −3.49, −3.54, −3.54 |
| −1 | −1.022, −0.092 59, −0.092 24, −0.047 50 | −3.43, −3.49, −3.50 | +0.9, +41, +447 | −3.54, −3.60, −3.61 |

- **Reading at a nucleus.** D_Rψ shows its known −Z²/4 = −1 (run 5). **D_δψ's only 1/r₁² term is the lead:** linear in the direction, no S-wave term, and the rest is of order 1/r₁ (third column, bounded). **Yψ is different:** its 1/r₁² term is about half the lead (0.0474 against 0.0922), so Yψ − lead grows like 1/r₁² with opposite signs on the two sides of the nucleus (fourth column). The other half is the pair: with the pair taken off as well, the rest is of order 1/r₁ and smooth in the direction (last column). The S-wave parts of the pair cancel only through the cusp of the state (∂ψ/∂r₁ = −Zψ at the nucleus), which a trial function obeys approximately: at Ω = 6 the row c = 0 (r₁²Yψ/ψ = −0.0358, −0.003 35, −0.000 06, a straight line in r₁) leaves an S-wave term of about +3 × 10⁻⁴/r₁².
- **Reading where the electrons meet** (midpoint at 1.3 from the nucleus; r₁₂ = 10⁻², 10⁻³, 10⁻⁴; both orientations give the same numbers): r₁₂³D_Rψ/ψ = −0.5063, −0.4963, −0.4953 (run 8 measured the same −0.4953 with this state, section 14c; −1/2 for the exact triplet state by its reading). r₁₂³D_δψ/ψ = 1.8 × 10⁻⁴, 1.8 × 10⁻⁶, 1.8 × 10⁻⁸: it falls as r₁₂², so D_δψ has a 1/r₁₂ term at most. **r₁₂³Yψ/ψ = 1.5017, 1.4872, 1.4857: −3 times that of D_Rψ** (to 2 × 10⁻⁴ at 10⁻⁴). So of the two terms of the bracket that are singular there, only ∇₁²∇₂² (factor −3) shows a 1/r₁₂³ part in this state; p₁V(r)p₂ (factor −2) shows none.
- **What it means for the next step.** The cross sum needs regularizing functions for Yψ: at each nucleus one for the term linear in the direction (the lead plus the linear part of the pair), and where the electrons meet −3 times run 8's term. D_Rψ keeps run 9's three. Whether the small S-wave remainder of the pair must be removed too is for the cancellation test at points to decide. Derivations in SymPy: next run.

### 25i. Order of events (UTC)

1. 14:37 to 14:47: journal, task entry, section 24, the code of run 18. No owner commit since run 18; no tables of R3a. 14:39: PYP16 downloaded again (same SHA-256); its labels `48`, `59` to `66`, `Ei` and Table 3 read.
2. 14:47 to 14:50: `cross_sum_known_answer.py`; a tiny run (Ω_S = 4) at 14:48:36; the run at Ω_S = 8, order 8, stored at 14:50:40.
3. 14:52:42 to 15:02:47: the first version of `recoil_e6_i.py` ran into the 600 s limit of the shell (25j, mistake 1). 15:03:50: rewritten; 10 s.
4. 15:03 to 15:09: the known answer at order 10 (first to a log, then stored at 15:09:12).
5. 15:07:41: the fast tests started (580 passed, 6 skipped, 7 minutes). **15:10:25: f043c2f pushed** (the two scripts, their stored output, two test files).
6. 15:11:47: the operators of D_δ at a point, checked against direct differentiation.
7. 15:12:36: the trial on helium at Ω = 4 and 6, order 6 (X_Y = −16.106, −16.117); 15:13:47 to 15:15:23: Ω = 4, 6, 8 at order 8 (25h; stored).
8. 15:16 to 15:20: these notes, the task entry, the claims and the journal, first version. 15:18:51 to 15:24:26: the fast tests again, on that tree (583 passed, 6 skipped).
9. 15:20:50: D_δψ and Yψ at the singular points (Ω = 6). Yψ at a nucleus was not as 25e then said. 15:25:13: the same with the pair taken off; stored. Then 25e, 25h, the plan, the task entry, the claim and the journal were corrected. Nothing of this had been committed.

### 25j. Items for the owner, my own mistakes, and the plan for the next run (replaces the plan of 24g)

- **Items for the owner** (decisions, not work an agent can do):
  1. **Scope, and the cost of the last part.** E_i is the only missing part of the mα⁶ recoil row, and it is the largest piece of work in that row: at least two more runs (below). The row itself (−0.030 MHz) needs E_i only to about 0.2; the comparison of E_i with PYP16's Table 3 needs 5 × 10⁻⁶. R3 has cost $366 in eighteen logged runs; W2's cap is $3,000; the whole project stands at $1,575 logged. To stop, say so in the task entry or set R3 to `blocked`.
  2. **E_iii is where run 18 left it.** The cross-sum code now has a known answer and passes it (25b). That does not test the sign of δ_M H_C. Still for R3c, the expert, and your decision about disclosure.
  3. **I know what the missing pieces must add up to** (25g, 25h): −15.999 765 for dN/dκ + 2⟨Y|G′|D_R⟩, and so about +0.12 for dN/dκ. Any rule for E_i will be written with that knowledge.
  4. **The reading of `Ei`** (25c): the paper's second term makes sense only with H_R as the expression D_R. I compute the total derivative, which does not depend on it. Please have R3c or the expert confirm the reading.
  5. **CODATA's two-body formula** is still my transcription alone (run 16), now used for a second statement (25f).
  6. The factor π of 19f, the target records for PYP16's Tables 1 and 2, and R3a (the sharp ln k₀) are unchanged.
- **My own mistakes in this run:**
  1. The first version of `recoil_e6_i.py` asked SymPy to simplify a whole commutator on a generic function of six variables, and to integrate with a symbol of unknown sign. It ran until the shell's 600 s limit. I waited for it instead of testing each step alone first. Ten minutes of an eighty-minute run. Rewritten (coefficient by coefficient; ζ as the variable): 10 s.
  2. I stored the known answer at order 8 before I had seen that its right-hand forms stop at 10⁻⁶ there. Order 10 was run afterwards, and both are stored; the order-8 floor is reported in 25b and not hidden.
  3. Before deriving it I expected the stretching part to be one factor times E′_A, as in runs 17 and 18 (run 18's plan had already said it is not). No number was involved.
  4. One assertion of a new test compared the stored report with a fresh one character by character; the report holds rounding-level numbers of the matrix model, which may differ between machines. Removed before any commit.
  5. I wrote an expectation about Yψ at a nucleus into 25e, the plan, the task entry and the claim as if it were nearly known ("what is left there is (3Z/4) r̂₁·∇₂φ/r₁²"). The measurement of 25h contradicted it: I had left out what the bracket's own terms do to the part of ψ linear in the direction. Corrected in all four places before any commit. No number depended on it; the next run's regularizing function would have.
- **Plan for the next run.**
  1. **The regularizing functions for Yψ** (`recoil_e6_i.py`; the leading terms are measured, 25h): derive them in SymPy. At each nucleus, one for the term linear in the direction: the lead (3Z/4) r⃗₁·∇₂ψ/r₁³ plus the linear part of the pair. Where the electrons meet, −3 times run 8's term. Test each by the cancellation at points with `singular_points`, as runs 8 and 18 did, and let that test decide whether the S-wave remainder of the pair (about 3 × 10⁻⁴/r₁² at Ω = 6, zero for the exact state) needs a term of its own.
  2. **The cross sum 2⟨Yψ|G′|D_Rψ⟩** in the S space with the reduced resolvent: D_Rψ with run 9's three regularizing terms on its side, Yψ with its own. Known answers before any production row: the identity of 25b in the S space (⟨(H − E)W|G′|D_Rψ⟩ = −⟨W|D_Rψ⟩ + ⟨W|ψ⟩⟨D_R⟩); the stretched states (dN/dt = −E′_A − 2⟨bracket|G′|D_R⟩, with N(t) from the E′_A code at t = ±1/1000); and the four forms of run 18.
  3. **dN/dκ:** the E′_A code of run 9 for H + κ p⃗₁·p⃗₂ at κ = ±1/100, with D_R kept at the energy of the atom at rest, and the regularizing terms divided by the factors that the cancellation test decides (run 18). Ω = 8 to 10 may be enough: the piece is expected near 0.12.
  4. **A rule written before the production rows,** saying that 25g and 25h were known. Then the value, pushed before `compare_w2.py`; then the mα⁶ recoil row from the seven parts.
  5. **ln k₀** by its rule when the tables of R3a exist.
  6. Costs to plan with: the E′_A row of Ω = 12 took two blocks of 24 minutes at order 10 (run 9); a point of run 18's kind 90 to 310 s.

### 25k. Added after these notes were first pushed (aa6953c, 15:29:51 UTC): the leading terms at a nucleus, derived (`nuclear_leading_terms`)

- **What.** Take an unspecified function with the local form s = Σ_{i+j≤2} c_ij(r₂) r₁^i (r₁₂ − r₂)^j at nucleus 1, the c_ij being arbitrary functions of r₂. SymPy applies the operators of D_R, D_δ and Y to it (the same generic operators the pointwise code uses) and expands in r₁, with r₁₂ = (r₁² + r₂² − 2r₁r₂c)^½ and c the cosine between r⃗₁ and r⃗₂. On the line r₁ = 0: s = c₀₀, ∂s/∂r₁ = c₁₀, ∂s/∂r₁₂ = c₀₁, and c₀₀′ is the derivative of s along the line. Exact; 6 s. Terms of s of third order leave the two leading powers unchanged (run at order 3, 10 s, a slow test).
- **The coefficients of 1/r₁²:**
  - D_R s: −(Z²/4) c₀₀ − (Z/4)(c₁₀ + Z c₀₀) + (Z/4) c c₀₁;
  - D_δ s: (3Z/4) c c₀₀′, for any function. No S-wave term, and no cusp condition is needed for that;
  - **Y s: (Z/2)(c₁₀ + Z c₀₀) + Z c [(3/4) c₀₀′ − (1/2) c₀₁].**
- c₁₀ + Z c₀₀ vanishes for a state with the right cusp at the nucleus. So for the exact state Yφ has no S-wave 1/r₁² term, and a trial function leaves (Z/2)(c₁₀ + Z c₀₀).
- **This derives what 25h measured.** The first direction-dependent term is the lead of D_δ; the bracket adds −(Z/2) c c₀₁, the linear part of the pair. For the nucleus it replaces the words "not yet derived in code" of 25e. Where the electrons meet, nothing is derived yet (measured only).
- **One number ties three measured columns together** (a stored test). By these coefficients the two sides of the nucleus (c = ±1) differ in D_Rψ by (Z/2) c₀₁ and in Yψ by twice [lead − (Z/2) c₀₁]. In the stored rows at r₁ = 10⁻⁴, D_R's difference gives (Z/2) c₀₁/ψ = 0.044 81. With the lead (0.092 24) that predicts ±0.047 43 for Yψ. Measured: ±0.047 44.
- **For plan item 1.** The source of the regularizing function at nucleus 1 is now known: Z c [(3/4) c₀₀′ − (1/2) c₀₁]/r₁², which is Z[(3/4) r̂₁·∇₂ψ + (1/2)(r̂₁·∇₁ψ − ∂ψ/∂r₁)]/r₁² taken at the nucleus. A candidate, **not derived and not tested:** U_Y = Z[(3/4) r̂₁·∇₂ψ + (1/2)(r̂₁·∇₁ψ − ∂ψ/∂r₁)] plus its mirror, because −½∇₁² of a function linear in r̂₁ is that function over r₁² (run 6, 12b). The code also returns the terms of order 1/r₁ (not used so far).
- 15:32:17: the scratch derivation; 15:33:35: in the module, orders 2 and 3 agree.

## 26. Run 20 (2026-12-16): E_i, the last part of the mα⁶ recoil row: the regularizing functions for Yψ, the cross sum and the perturbed sum; a first rule that gave no value, and the value under a second rule

Preregistered work. Estimates throughout. Not blind: PYP16's Table 3 (E_i = 1.190 05) and the target of 25g (M + X_Y = −15.999 765) were known before any number of this run existed. The order of events is in 26h.

### 26a. Why this run, and what was done

- **No commit of the owner** since run 19, and the tables of R3a do not exist. So the plan of 25j, items 1 to 4: the regularizing functions for Yψ, the cross sum, dN/dκ, a rule, the value.
- **All four were done.** New code: `recoil_e6_i_cross.py` (the functions at points, the sums) and `recoil_e6_i_value.py` (the production points and the two rules). With E_i in hand the mα⁶ recoil row itself (the seven parts together) was formed as well, under a statement of its own (26g).

### 26b. The regularizing functions (`recoil_e6_i_cross.regularizer_terms`, `Pointwise`; SymPy on a primitive, then at points)

- **The identity** (runs 5, 6 and 18): for any U, G′(H − E)U = −U′ with U′ = U − ψ⟨ψ|U⟩. With g_a = (H − E)U_a and f_a = (A − ⟨A⟩)ψ: ⟨f_a|G′|f_b⟩ = ⟨f_a − g_a|G′|f_b − g_b⟩ − ⟨U_a′|f_b⟩ + ⟨U_a′|g_b⟩ − ⟨f_a|U_b′⟩ for the exact state. U_a is chosen so that g_a holds the singular terms of Aψ; the first term then converges in the state's own basis, and the others are plain integrals.
- **Split of X_Y.** Y = D_δ − b, with b the bracket of the stretching law (25e). So X_Y = X_δ − X_b with X_δ = 2⟨D_δψ|G′|D_Rψ⟩ and X_b = 2⟨bψ|G′|D_Rψ⟩. X_b alone is what the stretching law needs (26d).
- **The functions.** With u_lead = [r̂₁·∇₂ + r̂₂·∇₁ + Z r̂₁·r̂₂]ψ and u₃ = [r̂₁·∇₁ + r̂₂·∇₂]ψ (run 8's U₃ is −(Z/4)u₃):
  - U_R = [(Z²/2)(ln r₁ + ln r₂) − 1/(4r₁₂)]ψ − (Z/4)u₃ (run 9's three terms, unchanged);
  - **U_δ = (3Z/4) u_lead;**
  - **U_b = −(Z/2) u₃ − (3/4)ψ/r₁₂;** U_Y = U_δ − U_b.
- **Why these, from 25k.** At nucleus 1 the 1/r₁² terms are (3Z/4) c c₀₀′ in D_δs and (Z/2)(c₁₀ + Zc₀₀) + Zc[(3/4)c₀₀′ − (1/2)c₀₁] in Ys. −½∇₁² of a function linear in r̂₁ is that function over r₁² (run 6). r̂₁·∇₂ψ → c c₀₀′ at nucleus 1, which is the wanted term; **but at nucleus 2 the same function tends to c ∂ψ/∂r₂ = −Zcψ, a new term of the same strength.** Its mirror r̂₂·∇₁ψ → c c₁₀ − c₀₁ at nucleus 1, and Z r̂₁·r̂₂ψ → Zc c₀₀. The three together tend to c[c₀₀′ + (c₁₀ + Zc₀₀)] − c₀₁: for a state with the right cusp that is c c₀₀′ plus a constant, at both nuclei. The candidate written in 25k (r̂₁·∇₂ψ and its mirror alone) would have been wrong for this reason; it was not used anywhere.
- u₃ → c₁₀ − c c₀₁, so −(Z/2)u₃ in U_b gives the bracket's (Z/2) c c₀₁ (the bracket's 1/r₁² terms are those of D_δ minus those of Y).
- **Where the electrons meet:** [H, μ/r₁₂]ψ = μ(r̂·∇₁ − r̂·∇₂)ψ/r₁₂² → 2μψ/r₁₂³ for a triplet. D_Rψ → −½ψ/r₁₂³ (μ = −1/4, run 8); the bracket → −(3/2)ψ/r₁₂³ (μ = −3/4; measured in 25h as −3 times D_R's for Y, with the other sign for b); D_δψ has no such term.
- **Not removed:** the S-wave rest (Z/2)(c₁₀ + Zc₀₀)/r₁² of Y and of b, which is zero for the exact state.
- **Measured at points** (`singular_points`, Ω = 6; `recoil_e6_i_cross_singular.json`; estimates). At nucleus 1, r₁ = 10⁻⁴, r₂ = 2: r₁² × (function − g)/ψ is −1.8, −1.7, −1.7 × 10⁻⁴ for D_R (c = 1, 0, −1; the function itself: −0.98, −1.00, −1.02), −8.0, −3.6, +1.0 × 10⁻⁴ for D_δ (itself: +0.092, 0, −0.093), −2.7, −2.7, −2.9 × 10⁻⁴ for b (itself: +0.045, 0, −0.045), −5.3, −0.8, +3.8 × 10⁻⁴ for Y (itself: +0.047, 0, −0.047). **So each direction-dependent term is taken out to about one part in a hundred, and what is left is the cusp error of the trial state:** with s₀ = (Z/2)(c₁₀ + Zc₀₀)/ψ ≈ 3 × 10⁻⁴ at Ω = 6, the rests are −s₀/2 (D_R), −s₀ (b) and −(3/2)c s₀ (D_δ; it comes from Z r̂₁·r̂₂ψ in u_lead), as the formulas of 25k say (a stored test checks the pattern). Where the electrons meet (r₁₂ = 10⁻⁴): r₁₂³ × (function − g)/ψ is +0.0047 for D_R, −0.0143 for Y, +0.0143 for b, 6 × 10⁻⁹ for D_δ. Those are the errors of the trial state there (run 8 saw the same 0.0047: this state gives −0.4953 where −½ is exact).

### 26c. Perturbed states: the factors of U_R (`log_coefficient`, `ee_coefficient`)

- N(t, κ) = ⟨D_Rφ|G′|D_Rφ⟩ is needed for the state φ of H(t, κ) = (1 + t)T + V + κ p⃗₁·p⃗₂ (κ for M; t for the stretching law), with the expression D_R kept. Then g_R = (H(t, κ) − E(t, κ))U_R must hold the singular terms of D_Rφ, and **those depend on the cusps of φ**:
  - at a nucleus ∂φ/∂r₁ = −Zφ/(1 + t), so the S-wave term of D_Rφ is [−Z²/2 + Z²/(4(1 + t))]φ/r₁², and the coefficient of ln r₁ + ln r₂ must be Z²(1 + 2t)/(2(1 + t)²);
  - u₃ is divided by 1 + t (its source does not depend on a cusp);
  - where the electrons meet the kinetic energy of the relative motion is −(1 + t − κ)∇_r², the cusp of a triplet is r/(4(1 + t − κ)), ¼∇₁²∇₂²φ → −½φ/((1 + t − κ)r₁₂³), and so μ = −1/(4(1 + t − κ)²).
- **This differs from runs 17 and 18,** where one power of 1 + t (nucleus) or 1 + t − κ (electrons) was right: there the singular terms of H_Xψ did not depend on a cusp. With one power here the cancellation fails by a known amount (a slow test: at t = 1/20 by −(Z²/4)t/(1 + t) at the nucleus, at t or κ = 1/20 by ½ − 1/(2(1 + t − κ)) where the electrons meet; the test allows 5 × 10⁻⁵, because at r₁ = 10⁻⁴ the 1/r₁ terms of the two logarithms add 1.9 × 10⁻⁵).
- κ p⃗₁·p⃗₂ brings one new term into g_R, −κ(Z²/2)(r̂₁·∇₂φ/r₁ + r̂₂·∇₁φ/r₂), which D_Rφ does not hold: a 1/r₁ term linear in the direction, weaker than anything removed here. It is left in.
- **A limit of the test, found on the way:** at t = 1/5 the bases of Ω = 4 and 6 no longer follow the stretched state (its cusp comes out as −1.23 and −2.05 where −5/3 is right). The tests use t = 1/20, and the production t = ±1/1000 and κ = ±1/100.

### 26d. The sums, the trial points, and a known answer: the stretching law (`point`, `sums_of`; `recoil_e6_i_trial_run20.json`)

- **One point** is one basis and one (t, κ): every function is formed at the points of `ea_prime.log_rule` (double precision), the vectors ⟨Φ_n|F⟩ run over the state's own basis, and the reduced resolvent of the exact matrices of H(t, κ) is solved in arb (512 bits). It returns N plain and transformed and, for the atom at rest, X_δ and X_b in four forms each: plain; D_R's side transformed ("right"); the other side ("left"); both.
- **Trial points, read before any rule was written** (quadrature order 6):

| Ω (functions) | N transformed | X_Y plain | X_Y right | X_Y left | X_Y both | M, three-point |
|---|---|---|---|---|---|---|
| 4 (48) | −17.183 641 6 | −16.106 026 | −16.128 339 | −16.133 922 | −16.128 916 | 0.082 517 |
| 6 (118) | −17.189 747 3 | −16.116 709 | −16.129 050 | −16.129 082 | −16.129 115 | 0.127 048 |

- **The stretching law as a known answer.** dN/dt = −E′_A − X_b (25e) has a left side that this code can take by differences (N at t = ±1/1000, with the factors of 26c) and a right side from the atom at rest. It tests the perturbed states, the factors, the resolvent of a perturbed Hamiltonian, D_R with the rest energy, and the cross-sum code with a function of the same kind as Y. Ω = 6, order 6 (trial): 18.461 322 against 18.455 079, off by 3.4 × 10⁻⁴ of itself; the plain sums miss by 9 % (15.24 against 16.81). **Ω = 8, order 8 (production): 18.454 337 2 against 18.454 417 8, off by 4.4 × 10⁻⁶ of itself.**
- **A second known answer came with the production rows:** the transformed N at Ω = 6, order 10 is −17.190 147 248 06, and run 9's stored row of the same basis and order is −17.190 147 247 82. Run 9 integrates by parts onto the basis functions in long double; here every function is formed at the points in double precision. **The two code paths agree to 2.3 × 10⁻¹⁰.**
- **Not tested by a known answer:** D_δψ inside the cross sum. Its operators equal direct differentiation (25h) and its code path is X_b's, which the stretching law tests. The hydrogen-like value of X_δ (−Z⁶/4, 25f) is a guide only.

### 26e. The first rule, its rows, and why it gives no value (docstring of `recoil_e6_i_value.py`; `recoil_e6_i_rows/`)

- **The rule** was pushed (72119c7, 16:01:54 UTC) before any production point was started (16:02:03). It says what was known (the published value, the target of 25g, the trial points above: a trial E_i of 1.187 75 at Ω = 6, 2.3 × 10⁻³ below the published value and rising). Value: E_i = −E′_A + M + X_Y with X_Y (both sides transformed) and M (three-point, h = 1/100) at Ω = 10, order 8. u: for X_Y the larger of twice the step from Ω = 8 and the distance of the one-sided forms, plus a quadrature step and a noise test; for M twice the step from Ω = 8, the five-point formula at Ω = 8 in full, a quadrature step, 100 times the noise test, and |M| times the error of the stretching law. Six guards.
- **Rows at order 8:**

| Ω (functions) | N transformed at rest | X_Y plain | X_Y right | X_Y left | X_Y both | X_b both | M, three-point |
|---|---|---|---|---|---|---|---|
| 6 (118) | −17.190 135 916 | −16.116 633 | −16.128 860 144 | −16.128 987 027 | −16.128 928 596 | −1.265 325 706 | 0.127 015 900 |
| 8 (235) | −17.189 771 731 | −16.119 656 | −16.128 842 432 | −16.128 867 912 | −16.128 897 239 | −1.264 646 046 | 0.128 957 019 |
| 10 (411) | −17.189 804 424 | −16.116 971 | −16.128 857 032 | −16.128 875 282 | −16.128 896 262 | −1.264 719 349 | 0.129 136 982 |

- Also: Ω = 6 at order 10: X_Y both −16.128 925 349 (3.2 × 10⁻⁶ from order 8); the five-point M at Ω = 8: 0.128 952 893 (4.1 × 10⁻⁶ below the three-point one); noise of 10⁻¹⁵ on the stored vectors of Ω = 10: 3.5 × 10⁻⁸ in X_Y and 3.7 × 10⁻⁸ in N.
- **X_Y has all but stopped moving** (+3.1 × 10⁻⁵, then +9.8 × 10⁻⁷). **M has not** (0.082 5, 0.127 0, 0.129 0, 0.129 1 at Ω = 4, 6, 8, 10: steps of +0.044 5, +0.001 9, +0.000 18).
- **One guard fails.** "At κ = 0 the transformed N of Ω = 8 and 10 lies within 2 × 10⁻⁵ of run 11's E′_A": the row of Ω = 8 is 4.33 × 10⁻⁵ away (Ω = 10: 1.06 × 10⁻⁵, which is the known offset of order 8, run 8). **I had set that threshold without any row of Ω = 8 for this sum** (run 9's rows are Ω = 6, 10, 12, and Ω = 6 is 3.3 × 10⁻⁴ away); 4.3 × 10⁻⁵ is what that sequence would lead one to expect. The five other guards hold. **The rule is applied as written: no value.** Its arithmetic, for information only, not a result and without a verdict: X_Y = −16.128 896 3, M = 0.129 137 0, −E′_A + M + X_Y = 1.190 055 8, with 4.4 × 10⁻⁴ where u would stand.

### 26f. Rule 2, its new rows, and the value (`recoil_e6_i_value.apply_rule2`; `e6_recoil_i_23S.json`, `.txt`)

- **As runs 10 and 11 did after a failed check, a second rule was written for new rows,** and pushed (9ae361a, 16:08:01 UTC) before any of them was started (16:08:03). New rows: Ω = 10 at quadrature order 10, the atom at rest and κ = ±1/100. Value from the new rows; u as in the first rule, with the quadrature steps now taken at the value's own basis (order 10 against order 8 at Ω = 10) and the other terms from the stored rows of order 8. Guards: the norm, orthogonality, ⟨D_R⟩ and stretching-law guards on the new rows too; and, in place of the two guards on N at rest, **the transformed N of the new row within 2 × 10⁻⁶ of run 9's stored row of the same basis and order** (another code path). The guard that had failed is not kept.
- **What was known when rule 2 was written: nearly everything.** The rows of Ω = 10 and 8 at order 8 had been read, and with them the arithmetic of the first rule (1.190 056, 6 × 10⁻⁶ from the published value). The comparison could hardly fail after that. What the new rows add is a second quadrature order at the value's basis and a sharp check of the D_R side.
- **The new rows:** N transformed at rest −17.189 815 763; X_Y plain −16.116 969 646, right −16.128 853 727, left −16.128 873 658, **both −16.128 893 016** (X_δ = −17.393 612 068, X_b = −1.264 719 052); N at κ = ±1/100: −17.188 591 441 and −17.191 174 164, so **M = 0.129 136 160**.
- **Guards, all hold:** norm by quadrature within 3.6 × 10⁻⁹ of the exact one; ⟨ψ|G′b⟩ below 1.5 × 10⁻²³; ⟨D_R⟩ − E⁽⁴⁾ = −2.9 × 10⁻⁹; **N(new row) − run 9's row of Ω = 10, order 10 = −7.3 × 10⁻⁹**; the stretching law at Ω = 8 to 4.4 × 10⁻⁶.
- **u(X_Y) = 4.26 × 10⁻⁵:** the larger of twice the step from Ω = 8 (1.95 × 10⁻⁶) and the distance of the one-sided forms (3.93 × 10⁻⁵, the "right" form), plus the quadrature step (3.25 × 10⁻⁶) and the noise test (3.5 × 10⁻⁸). **u(M) = 3.69 × 10⁻⁴:** twice the step from Ω = 8 (3.60 × 10⁻⁴), the five-point formula at Ω = 8 (4.1 × 10⁻⁶), the quadrature step (8.2 × 10⁻⁷), 100 times the noise test (3.7 × 10⁻⁶), and |M| times the stretching law's error (5.6 × 10⁻⁷). u(E′_A) = 1.36 × 10⁻⁶ (run 11).
- **E_i = −E′_A + M + X_Y = 17.189 815 033 + 0.129 136 160 − 16.128 893 016 = 1.190 058 2 with u = 4.1 × 10⁻⁴** (α⁶m²/M; 3.044 kHz). **87 % of u is one term: the step of M between Ω = 8 and 10.** M's steps fall about tenfold per basis (0.044 5, 0.001 9, 0.000 18), so one more basis (Ω = 12, which needs the vectors in long double, as run 8 found for E′_A) should bring u to a few 10⁻⁵, where the one-sided forms of X_Y take over.
- **The target of 25g,** seen before: M + X_Y = −15.999 756 9, where agreement needed −15.999 765. Why this sum sits 2.4 × 10⁻⁴ from the bare ion's −16 is still not understood (25g).

### 26g. The comparisons (`compare_w2_output.txt`), and the mα⁶ recoil row from the seven parts (`e6_recoil_total_23S.py`; `e6_recoil_23S.json`, `.txt`)

- **E_i** (new row "E_i of E^(6,1)"; `compare_w2.py` run at 16:17:30 after 1dbe5e0 was pushed at 16:17:25): ours 1.190 058 2 (u 4.1 × 10⁻⁴) against PYP16 Table 3's 1.190 05: difference +8.2 × 10⁻⁶, U = 4.2 × 10⁻⁴: **"agree"**. U is eighty times the reference's half last digit, so the rule's word is a weak statement; the difference itself is 1.6 units of the last printed digit.
- **The mα⁶ recoil row.** With E_i all seven parts of PYP16's α⁶m²/M correction have a value of ours. The statement for the row was pushed (ba8d584, 16:18:58) before the script formed it, and our number (56a9870, 16:19:00) before the comparison (16:19:14). Sum of the seven parts: −11.718 969 5 (u 5.1 × 10⁻⁴) mα⁶(m/M) = **−0.029 975 9 MHz (u 1.3 × 10⁻⁶)** against PYP21 Table 6's −0.030: difference +2.4 × 10⁻⁵, U = 5.0 × 10⁻⁴: **"agree"**.
- **What that row can and cannot tell.** (1) It holds our own E_iii (−0.002 441), not the printed one (0.025 11). The gap is 0.07 kHz and the row's last digit is 1 kHz: **the row cannot tell the two apart, and the open question of 24e is untouched.** (2) It holds E_vii with the contact operators as printed (19f). With π in H₈ and H₉ the row would be −0.035 8 MHz, eleven times U away from the printed −0.030; that fits the printed form, as the paper's own E_vii does, and says nothing new about which form is right physics. (3) The row is helium minus He⁺(1s): E_vii is computed as that difference; E_i of a 1s ion is exactly zero (25f); E_ii to E_iv have no one-electron counterpart; **E_v + E_vi of the ion is taken as zero, as the paper's table does, and this project has not computed it.** (4) I knew the outcome before the script ran: the seven values were on the screen and the sum is arithmetic.
- **Where the table stands. Twenty-nine rows have a value: twenty-seven agree, one (the oldest E′_A cross-check) is in between, and one (E_iii) carries the word "disagree", unconfirmed. No row is without a value.** For ln k₀ and the mα⁵ rows the agreement is still a weak statement (u 5.4 × 10⁻⁵, 0.97 MHz and 4.9 × 10⁻⁴ MHz); the sharp ln k₀ waits for R3a. This is not a gate decision.

### 26h. Order of events (UTC)

1. 15:43 to 15:48: journal, task entry, section 25, the code of run 19. No owner commit since run 19; no tables of R3a.
2. 15:48 to 15:55: `regularizer_terms` (SymPy, 4 s) and the cancellation at points, Ω = 6: at rest (stored), then for κ = 1/100 and t = 1/100 with the factors of 26c.
3. 15:49 to 15:58: trial points at Ω = 4 and 6, order 6: the four forms of X_Y, N at κ = ±1/100, N at t = ±1/1000 (the stretching law to 3.4 × 10⁻⁴). Stored in `recoil_e6_i_trial_run20.json`.
4. **16:01:54: 72119c7 pushed** (the code, the trial points, the first rule). 16:02:03: the fourteen production points started, four at a time.
5. 16:04 to 16:07: the rows of Ω = 8 at rest and Ω = 10 read as they came. I saw that the guard on N at rest fails for Ω = 8, and that the arithmetic gives 1.190 056.
6. **16:08:01: 9ae361a pushed** (rule 2). 16:08:03: its three rows started. 16:08:34: the two noise tests started.
7. 16:15:19: the first rule applied to its complete rows: no value. **16:15:26: 5d329de pushed** (its rows and outcome).
8. 16:16:57: the last row of rule 2 ended. **16:17:25: 1dbe5e0 pushed** (the value). 16:17:30: `compare_w2.py`. 16:17:47: 732847a pushed (the comparison).
9. **16:18:58: ba8d584 pushed** (the statement for the recoil row). **16:19:00: 56a9870 pushed** (the row). 16:19:14: `compare_w2.py`. 16:19:21: ab4033c pushed.
10. 16:20 onwards: tests, these notes, the task entry, claims, journal.

### 26i. Items for the owner, my own mistakes, and the plan for the next run (replaces the plan of 25j)

- **Items for the owner** (decisions, not work an agent can do):
  1. **The first rule gave no value, and E_i's row is the outcome of a second rule written after every row of the first had been read.** The failed guard was mine and mis-set (26e); nothing in it concerns the published number. I did not loosen it and read the same rows again; I computed new rows (another quadrature order) under a new rule, as runs 10 and 11 did. But rule 2 was written knowing that the arithmetic already lay 6 × 10⁻⁶ from the published value. Please judge whether the row stands.
  2. **E_i agrees only with U = 4.2 × 10⁻⁴.** The difference is 8 × 10⁻⁶. A sharper value needs M at Ω = 12, which needs the vectors in long double; one run.
  3. **The mα⁶ recoil row was formed with the ion's E_v + E_vi taken as zero** (26g). That is the paper's own assumption, supported by the two-body formula of hydrogen as I transcribed it (CODATA 2010; not checked blind) and not computed here.
  4. **E_iii is where run 18 left it.** The recoil row cannot see it. Still for R3c, the expert, and your decision about disclosure. The same for the factor π of 19f.
  5. **Is R3 done?** Every row of the table now has a value and a comparison, and R3c exists. What is left is the sharp ln k₀ (R3a, on the DGX Spark), and with it sharper mα⁵ rows. "Done when" asks for the totals "each with u" under the section 2 rule, which they have, with wide u for mα⁵ (0.97 MHz). I did not set R3 to `done`: ln k₀ at the gate's precision is the part of the competence gate that is still weak, and that judgment is yours. If you take the present rows as R3's result, R3c can start.
  6. **Cost.** R3 has cost $388 in nineteen logged runs; W2's cap is $3,000; the whole project stands at $1,597 logged.
  7. The reading of `Ei` (25c), CODATA's two-body formula (run 16), the target records for PYP16's Tables 1 and 2: unchanged.
- **My own mistakes in this run:**
  1. **A guard with a threshold I had no basis for** (26e). It cost the first rule its value and forced a second rule written with full knowledge of the rows. The lesson I wrote down for the next rule: a threshold must come from a stored row of the same basis, or be left out.
  2. **I read production rows as they came** (16:04 to 16:07), before the rule was applied, by printing the logs to see whether jobs had ended. Run 17 had the same fault.
  3. The candidate regularizing function I had written into 25k (r̂₁·∇₂ψ and its mirror, without Z r̂₁·r̂₂ψ) would have put a new 1/r₂² term at the other nucleus. Found by thinking through the second nucleus before any code; it was never used.
  4. I first took the factors of runs 17 and 18 (one power) for the perturbed states; the cusps make them different here (26c). Found before any perturbed point was run.
  5. One shell line put a whole chain of commands in the background, so for some seconds I did not know whether rule 2 had been pushed before its rows started. It had: the chain runs in order (commit 16:08:01, push, then the jobs at 16:08:03), and the process list shows the start times.
  6. Two of my new tests had tolerances that ignored known small terms (a quadrature norm at order 6; a term of order r₁ at r₁ = 10⁻⁴) and failed at first. Corrected; no number was involved. Commits 9ae361a to ab4033c went out with those two slow tests failing, so CI may show failures for them; the corrected file is in this run's last commits.
  7. A test at t = 1/5 failed because bases of Ω = 4 and 6 cannot follow a state stretched by a fifth; I had not thought of that. The test now uses 1/20.
- **Plan for the next run.**
  1. **If the owner says R3 can close on the present rows:** set the status, and R3c starts. Otherwise:
  2. **E_i sharper:** the vectors of `point_vectors` in long double (as `ea_prime._ld_values` does), then M and X_Y at Ω = 12 (658 functions), order 10, under a rule written first, with its thresholds taken from this run's rows. Expect u of a few 10⁻⁵.
  3. **E_v + E_vi of a 1s ion,** from the one-electron forms of PYP16's first-order operators (exact, SymPy): the one assumption inside the recoil row that is not computed.
  4. **ln k₀** by its rule when the tables of R3a exist; then the mα⁵ rows again.
  5. Costs to plan with: a point of Ω = 10 takes 4 minutes at order 8 and 8 to 9 minutes at order 10 on a free core; nine jobs on four cores slow each other about twofold.

## 27. Run 21 (2026-12-16): the task is closed on its "Done when" list. How sharp each comparison is, what the humans should weigh, and where the remaining work went. No new value and no new comparison

Preregistered work. Every number is an estimate and is read from the committed table; nothing was computed or compared in this run. Not blind. **This section marks no gate.**

### 27a. Why this run, and the decision

- **The state at the start.** No owner commit since run 20: the owner's last commit is e05debe (2026-12-15 17:21 UTC). No tables of R3a. Run 20's plan (26i) made its first item depend on the owner's word ("if the owner says R3 can close") and listed refinements otherwise.
- **The decision: R3 is closed.** Its status in `helium/TASKS.md` is `done`. Reasons:
  1. CLAUDE.md, "Every session", step 3: stop when the task's "Done when" check passes. It passes, item by item (27b).
  2. Run 20 kept the task open because the ln k₀ row is weak. How good that row must be is part of judging the competence gate, and the gate belongs to the humans. An agent that holds the task open until the row satisfies the agent is making that judgment in their place. The honest form is the reverse: close the list, and say plainly how weak the row is (27c).
  3. Nothing that is left can be done in this task before the owner acts. The sharp ln k₀ needs R3a's tables, which only the DGX Spark can make. The two open questions about PYP16 need the blind checker, and R3c cannot start while R3 is open.
  4. An open R3 is picked again by every run of the chain. Runs 17 to 20 went to the seven parts of a row of −0.030 MHz; the items left for the sandbox are smaller still.
- **What speaks against it, so that the owner can overrule me.** Run 20 wrote that this choice was the owner's, and this run started a minute after run 20 was logged (16:36:37 UTC), so the owner had no chance to answer. I decided because nobody can be asked during a run and the instructions say to decide within the rules and write the decision down. **To reopen: set R3's status back to `in progress`.** Nothing was deleted, and the sub-tasks below can be folded back.
- **What closing does to the queue** (`python3 tools/agent_preflight.py`, run after the edit): the next eligible task is R3c, the blind check, on the default model (Claude Opus 5.5), as D-005 intends.
- **What I considered doing instead, and did not.** (1) E_i sharper (26i, item 2): three points of a basis of 658 functions at quadrature order 10 do not fit one run beside its rule and tests. (2) E_v + E_vi of the 1s ion (26i, item 3): it needs the one-electron forms of sixty-two operator terms with their regularizations; not safe in the time left. (3) The mα⁴ row: I opened `eq_23S.json` to see whether stored values could sharpen it. They cannot without choosing a row by its agreement, which run 2 had already refused (8b); a new computation of the largest basis in higher precision is needed. All three are now items of R3d.

### 27b. The "Done when" list, item by item (`python helium/w2/gate_summary.py --done-when`)

```
[x] m alpha^5 total with our own ln k0, each with u, compared under the section 2 rule
[x] m alpha^6 total, with u, compared under the section 2 rule
[x] a per-term table (the seven terms of P06 Table II, each compared)
[x] claims recorded with evidence, none left at 'proposed' (34 rows cite task R3)
[x] a blind checker task R3c is in helium/TASKS.md
[ ] (prose, not checked by this script) the journal states the outcome for the humans
```

- The count of 34 was taken before this run's own claim (P-109) was added. All 34 are at `derived`.
- The last item is this run's journal entry. A test (`test_the_mechanical_items_of_the_done_when_list_hold`) keeps the first five; a second test shows that the check is not a constant (without R3c, with a claim at `proposed`, or without the row of the mα⁶ total, the item concerned fails).
- Every file that the 34 claim rows cite as evidence exists (a throwaway script over the backticked paths of the Evidence cells; not committed).

### 27c. How sharp each comparison is (`gate_summary.py`; `gate_summary.txt`)

- **Why.** The rule of PREREGISTRATION.md section 2 says "agree" when |ours − reference| ≤ U, with U = u(ours) + u(reference). It does not ask how large U is. So the table's one word covers a comparison as sharp as the published digits allow and a comparison two thousand times wider. For each row the script prints two ratios, both read from `compare_w2_output.txt`:
  - r = |ours − reference|/U, the rule's own measure (agree if r ≤ 1, disagree if r > 3);
  - w = U/u(reference): how many times wider the tolerance of the comparison is than the reference's own uncertainty. Below 2 our u is the smaller one and the published digits limit the comparison. A large w means our own u limits it.
- The script introduces no new class of verdict. Its only split needs no threshold of mine: u(ours) ≤ u(reference), or not. It recomputes r from the full value and the printed reference, and refuses a row whose word contradicts its own numbers.
- **The two quantities the gate names** (PREREGISTRATION.md section 4: "mα⁵ (with the Bethe logarithm) and mα⁶ for 2³S"):

| Row | Ours (u) | Published | ours − published | r | w | Word |
|---|---|---|---|---|---|---|
| ln k₀ | 4.364 038 0 (5.4 × 10⁻⁵) | 4.364 036 820 476(1), K19 Table 1 | +1.1 × 10⁻⁶ | 0.021 | 5.4 × 10⁷ | agree |
| mα⁵, (m/M)⁰, MHz | 3999.411 (0.97) | 3999.431, PYP21 Table 6 | −0.020 | 0.021 | 1 900 | agree |
| mα⁵, (m/M)¹, MHz | −0.799 704 (4.9 × 10⁻⁴) | −0.800, PYP21 Table 6 | +3.0 × 10⁻⁴ | 0.30 | 2.0 | agree |
| mα⁶ total, α⁶m | 3.496 345 0 (2.4 × 10⁻⁶) | 3.496 351(10), P06 Table II | −6.0 × 10⁻⁶ | 0.50 | 1.2 | agree |
| mα⁶, (m/M)⁰, MHz | 65.234 993 (4.4 × 10⁻⁵) | 65.235, PYP21 Table 6 | −7.0 × 10⁻⁶ | 0.013 | 1.1 | agree |
| mα⁶, (m/M)¹, MHz | −0.029 975 9 (1.3 × 10⁻⁶) | −0.030, PYP21 Table 6 | +2.4 × 10⁻⁵ | 0.048 | 1.0 | agree |

- **mα⁶ is a sharp statement.** Our u of the total is four times smaller than the published one, and each of the seven terms of P06 Table II agrees with u(ours) ≤ u(reference).
- **mα⁵ is a weak statement.** Its u is 0.97 MHz, twice the anomaly the project is about (0.477 MHz, PREREGISTRATION.md section 1), and 1 900 times the published half digit. All of that u but 2 × 10⁻⁴ MHz is ln k₀'s: the coefficient of ln k₀ in the mα⁵ energy is 7.041 894 α⁵m (run 1), which is 18 005 MHz per unit of ln k₀, and 18 005 × 5.36 × 10⁻⁵ = 0.965 1 of the stored 0.965 3 MHz. The rest of the assembly was tested in run 1 with the published ln k₀ in place of ours: 3999.431 39 MHz with u 5.5 × 10⁻⁴ (section 4; a formula check, not a total of ours). The difference of our own ln k₀ from the published one is fifty times smaller than its u. I draw no conclusion from that: u was set by the directions that had not converged (9g, 10), and I knew the published value.
- **The whole table: 29 rows, all with a value.** 27 agree: 19 with u(ours) ≤ u(reference) and 8 with a larger u. One is in between. One carries the word "disagree", unconfirmed.
- **The eight wide rows, widest first, with what limits each and where its remedy is:**

| Row | w | What limits it | Remedy |
|---|---|---|---|
| ln k₀ | 5.4 × 10⁷ | the basis: directions not converged in the sandbox (9, 10, 17g) | R3a, then R3b |
| mα⁵, (m/M)⁰ | 1 900 | ln k₀ | R3a, then R3b |
| E_i of the mα⁶ recoil row | 84 | one piece (M) still moves with the basis (26f) | R3d, item 1 |
| mα⁴, (m/M)⁰ | 44 | rounding in the largest basis (8b) | R3d, item 3 |
| E′_A, two terms | 12 | an older value, kept as a cross-check beside the E′_A row (w = 1.1) | none needed |
| E_vii of the mα⁶ recoil row | 12 | our u of the row (19e) | none planned |
| E_ii of the mα⁶ recoil row | 5.8 | one generous term of the rule, chosen in advance (24d) | none planned |
| mα⁵ recoil row, run 13 | 3.2 | an older value, kept as a cross-check beside run 14's row (w = 2.0) | none needed |

- **The two rows that do not agree.** "E′_A, one term" (in between, r = 1.05): the oldest value of E′_A, from the sum with one term taken out (runs 5 and 8). The plan says of an in-between term "refine until it resolves". It was refined: the three-term sum of run 11 is the project's E′_A row and agrees with a u seven times smaller than the published one. The old row enters no total. "E_iii" (r = 1 800): the open question of 24e, unconfirmed, 0.07 kHz; no row the gate names can see it.

### 27d. What the humans should weigh with the table

1. **Nothing is `reproduced`.** The blind check R3c has not run. Every claim of R3 is at `derived`.
2. **Not blind.** The lead knew every published value from run 1 on. Where a rule was written with the likely outcome in view, the notes of that run say so: the amended u of ln k₀ (8c.6); E′_A, where two rules gave no value before the third did (15 to 17); E_ii and E_iii after a trial run (24c); E_i under a second rule (26e, 26f).
3. **Two open questions about PYP16**, both for the blind checker and the expert: the sign of one term of E_iii (24e), and the factor π in the contact operators H₈ and H₉ (19f). Neither is visible in a row the gate names at its printed digits. With π the mα⁶ recoil row would be −0.035 8 MHz, not −0.030; the row as printed reproduces the paper.
4. **u(reference) where a source prints none** is half a unit of its last digit (section 2). That is my reading of the plan, never confirmed by the owner. Twenty-three of the 29 rows use it.
5. **Used and not checked blind:** the two-body formula of hydrogen from CODATA 2010 (run 16); PYP16's Tables 1 and 2, which have no target records; my reading of the second term of `Ei` (25c); E_v + E_vi = 0 for the 1s ion inside the mα⁶ recoil row (26g).
6. **The mα⁴ row** is not named by the gate, but everything else stands on it. It agrees with U 44 times the published half digit, for a reason that is understood (8b) and not yet repaired.

### 27e. Where the remaining work went, and items for the owner

- **R3b** (new; waits for R3a): ln k₀ by the rule in the docstring of `bethe_family_spark.py`, then the mα⁵ rows.
- **R3d** (new; waits for R3c so that the checker's target does not move): E_i with a smaller u; E_v + E_vi of the 1s ion computed; the largest-basis row of mα⁴ and E_Q in higher precision. For the third item I took option (a) of 8b, a question run 2 had put to the owner: the rule stays, the arithmetic gets better, and a smaller basis recomputed the same way is the control.
- **R3a** (unchanged): one sentence added to its notes, saying that its follow-up is R3b.
- **R3c** (unchanged in substance): one sentence added to its "Do", an order of work that puts the rows of the gate first; and two to its blind rule. The transcripts of R3's runs and the notes of R3's rows in `runs/log.jsonl` hold our numbers, and the rule did not list them; now it does. The entries R3a, R3b and R3d may be read by the checker. Nothing added names a number of ours.
- **Items for the owner** (decisions, not work an agent can do):
  1. **The competence gate.** The table and this section are what the task has to offer for it. If the mα⁵ row at 0.97 MHz is not enough, the gate waits for R3a and R3b.
  2. **Whether closing R3 was right** (27a). One edit reopens it.
  3. **R3a on the DGX Spark.** It is the only way to the sharp ln k₀.
  4. **E_iii and the factor π:** unchanged. They wait for R3c, the expert, and your decision about disclosure (POLICIES.md). I contacted nobody.
  5. **The reading of u(reference)** (27d, item 4).
  6. **R3d's third item** is my choice between the two options of 8b; strike it if you want option (b) or neither.
  7. **Cost.** R3: $408 in twenty logged runs, this run not yet logged. W2's cap is $3,000. The whole project stands at $1,617 logged.

### 27f. My own mistakes in this run

1. The first version of the "Done when" check counted 33 claim rows for R3, not 34: it looked for "Task R3," and P-071 begins "Task R3 (W2, …". I saw it because I had counted 34 by another route a few minutes earlier. Corrected before any commit.
2. My throwaway check of the evidence paths reported one directory as missing that exists (`recoil_e6_i_rows/`); the fault was in how the script joined paths. No file was touched.
3. Early in the run I planned by a guess of the time instead of reading the clock, and for some minutes believed I had a quarter of an hour less than I had. No decision rested on it in the end.

### 27g. Order of events (UTC)

1. 16:37: start. PREREGISTRATION.md, README, DEVIATIONS, the last journal entries, R3's entry, 26g to 26i, `compare_w2.py`, the preflight.
2. 16:43: first output of `gate_summary.py`. 16:46: its six tests pass.
3. 16:47 to 16:49: the task entry (status, the entry of run 21, R3b, R3d, one sentence each in R3a and R3c), then the preflight again (next task: R3c). Claim P-109.
4. 16:49: 6938ec1 (the script, its output, its tests). The fast tests started.
5. From 16:50: these notes, the journal.

## 28. Task R3d, run 1 (2026-12-18): E_v + E_vi of the 1s ion, exact; the largest basis behind the mα⁴ row and E_Q in long double

Preregistered work (W2), by the lead of R3 (Claude Fable 5.2, max effort). Not blind. Item 2's numbers are exact; item 3's are estimates. **This section marks no gate.** Item 1 of the task (E_i with a smaller u) was not started; 28f says what it needs.

### 28a. Item 2: what was computed, and the limit (`recoil_e6_ion_1s.py`; `recoil_e6_ion_1s.json`, `.txt`)

- **The question.** The mα⁶ recoil row (26g) is helium minus He⁺(1s). For the ion it took E_v + E_vi as zero, as PYP16's Table 3 does, and nobody here had computed that sum. The checker took the same zero from the paper (claim P-125).
- **The formulas** are the printed ones, already code: `Ev` (27 coefficients times δ_M⟨Q_i⟩) and `Evi` (35 expectation values with E, E⁽⁴⁾, δ_M E, δ_M E⁽⁴⁾), `w2_formulas.e6_recoil_ev_coefficients` and `e6_recoil_evi` (runs 14 and 15). I read them again in the LaTeX source (PYP16 = arXiv:1610.04060v1, `herecoil.tex`, SHA-256 88eda9fe…965a9ba, lines 889 to 922): they are as coded.
- **The limit is the paper's own.** Its appendix on the hydrogenic limit (lines 1694 and 1695) obtains it "by sending r₂ → ∞ and consequently p₂ → 0 and r → ∞". So the ion's value of a helium formula is the formula on the state "1s ion plus an electron at rest infinitely far away". For a state of definite exchange symmetry an expectation value is then half the sum over the two configurations (electron 2 removed; electron 1 removed).
- **The rule for one configuration** (`remove_electron`), applied by code to a transcription of both operator tables (`OPERATORS`: for each of Q₁ to Q₅₀ its delta function, its momenta and the degrees of its kernel in r₁, r₂ and r; my reading of the tables at lines 1906 to 2000, not checked blind). With the removed electron at distance R: a delta function of r or of its own coordinate gives 0; one of its momenta gives 0; a kernel whose degrees in its coordinate and in r add to d < 0 falls as R^d. A kernel that does not fall off is refused; none occurs. What is left holds the other electron only, and P = p₁ + p₂ becomes its p.
- **Six operators survive, all with electron 2 removed:** Q₁, Q₁₁, Q₂₂, Q₃₄, Q₃₆, Q₄₂. Their one-electron forms are written out and tied to the transcription by a check (number of momenta, and the degree of the kernel as SymPy finds it).
- **One electron, exact.** On φ = exp(−ζr): Cartesian derivatives by the chain rule, integrals in spherical coordinates. The ion of (1 + t)p²/2 − Z/r is that state with ζ = Z/(1 + t) (checked on the Schrödinger equation), so ⟨Q_i⟩ is the value at ζ = Z and δ_M⟨Q_i⟩ its derivative in t at 0: for one electron the nuclear kinetic energy only stretches the ion. A second route gives the same derivatives: an operator with k inverse lengths changes by −k times its value (k from the transcription).

| | Q₁ | Q₁₁ | Q₂₂ | Q₃₄ | Q₃₆ | Q₄₂ |
|---|---|---|---|---|---|---|
| ⟨Q_i⟩, one electron | 4Z³ | 2Z² | 2Z⁴ | Z³ | 2Z⁴ | 4Z⁴ |
| δ_M⟨Q_i⟩, one electron | −12Z³ | −4Z² | −8Z⁴ | −3Z³ | −8Z⁴ | −16Z⁴ |

- The symmetrized state holds one half of each. The other inputs in the same limit: E = −Z²/2, E⁽⁴⁾ = −Z⁴/8 (the Dirac term), δ_M E = Z²/2, δ_M E⁽⁴⁾ = 0 (stretching +Z⁴, the recoil term of the Breit Hamiltonian −Z⁴; run 16's exact check, computed again here).
- A sanity look at the size, not a test: PYP16's printed 2³S values lie near these halves (Q₁ 16.59 against 16, Q₁₁ 4.17 against 4, Q₂₂ 16.72 against 16, Q₃₄ 4.97 against 4, Q₃₆ 17.50 against 16, Q₄₂ 33.46 against 32 for Z = 2), as they should for a 1s core with a distant 2s electron.

### 28b. Item 2: the result, the closure, and what it does to the row

- **E_v(1s ion) = −7Z⁶/8 and E_vi(1s ion) = +7Z⁶/8, in units of mα⁶(m/M); their sum is exactly zero for every Z.** For Z = 2: −56 and +56 (helium 2³S: −58.048 06 and +56.945 69).
  - E_v: −3Z⁶/8 (Q₁) + Z⁶/2 (Q₁₁) − Z⁶ (Q₂₂).
  - E_vi: −Z⁶/4 (the terms without an operator) − 3Z⁶/4 (Q₁) − Z⁶/4 (Q₁₁) + 3Z⁶/2 (Q₂₂) + 3Z⁶/8 (Q₃₄) − 3Z⁶/4 (Q₃₆) + Z⁶ (Q₄₂).
- **The cancellation is not automatic.** Ten terms with six different operators have to cancel. With the one-electron values at full weight instead of one half the same formulas give Z⁶/4; with one coefficient of `Evi` changed the sum is not zero (tests).
- **The ion's parts i to vi together.** E_i(1s) = 0 (run 19, exact, 25f); E_ii, E_iii, E_iv have no counterpart in a one-electron S state; so E_i + … + E_vi = 0 for the 1s ion, from this project's own exact results. Two published statements say the same: PYP16's appendix, eq. label `D31` (lines 1895 to 1897), Z⁶(1/(2n⁶) − 1/n⁵ + 3/(8n⁴) + 1/(8n³)), which is 0 at n = 1 (my reading of a formula, not checked blind; a test checks my typing against the Dirac expression the paper names, for n = 1, 2, 3); and the two-body formula of hydrogen (run 16's transcription of CODATA 2010). The appendix reaches its result by a different split (reduced-mass scaling plus extra operators), from one-electron operators; here the helium formulas of the main text are taken to the limit. So this is also a test of the one-electron content of the printed `Ev` and `Evi`: they pass.
- **What it does to the row: nothing.** The mα⁶ recoil row of 26g needs no term for the ion's parts i to vi. The one assumption inside it that was not computed is now computed. Item 3 of 26i and the fourth "used and not checked blind" entry of 27d (item 5) are closed on the lead's side; a blind check of this computation does not exist.
- **No row in `compare_w2.py`.** The paper prints no number for the ion's E_v + E_vi, and there is no target record; the comparison above is with a formula, inside the script. `python helium/w2/gate_summary.py` was run after it: `gate_summary.txt` did not change.
- **Order.** Our number was pushed (c2c2181, 04:29:33 UTC) before the closure with the appendix's formula was added and run (dccce7e, 04:31:22). That order carries little weight here, and I say why: before the script existed I had worked the six values and the sum out step by step while planning (the transcript shows it), so I knew the answer would be zero, and I knew the paper's statement that the hydrogenic ground state has no correction of this order.

### 28c. Item 3: the statement, and how the row is recomputed (`eq_23S_ld.py`)

- **The statement** is the docstring of `eq_23S_ld.py`, pushed (7fd53a4, 04:36:02 UTC) before any long-double code of this run had been run on any basis. In short:
  - *What is recomputed:* every quadrature value behind `eq_23S.row`, by the stored functions with the stored rules and orders (H3's `expectation_values` at n = 14 for Q₉, Q₁₈, Q₂₅; H5's `bulk_operators` at n = 10 and `contact_operators` for the twenty others; run 2's `orbit_orbit` at n = 10). The one change: the sums over the basis (F and its partial derivatives) are done in long double (x87 extended, 64-bit mantissa), with coefficients read as long double from the solver's decimal strings, then rounded to double. Everything after that is the stored code. The exact reductions (ℰ, Q₁, Q₃, Q₆T, Q₇) are the stored ones.
  - *The rule for the value and for u* is run 2's, unchanged (8b): value = the row of Ω = 18; u = twice |row(18) − row(16)|, plus the orbit–orbit quadrature-order term. The row of Ω = 16 is the stored double-precision row.
  - *Control:* the row of Ω = 14 recomputed the same way, against its stored row.
  - *Guards, every threshold read by the script from a stored row:* G1, the control differs from its stored row by no more than the stored step from Ω = 14 to 16 (8.4 × 10⁻¹⁰ for ℰ⁽⁴⁾, 3.8 × 10⁻⁹ for E_Q); G2, the three self-checks that showed the rounding in 8b (quadrature of ⟨1/r₁₂⟩, kinetic energy, Q₁ at contact), on the new row of Ω = 18, are no larger than those of the stored row of Ω = 16 (1.2 × 10⁻¹², 3.8 × 10⁻¹¹, 1.8 × 10⁻⁹); G3, the orbit–orbit kernel over r₁ against Q₂₄ of the same row, no larger than the stored row of Ω = 16's (7.6 × 10⁻¹³).
  - *Which row is the project's:* if the rule gives a value, the long-double row; run 2's rows stay in the table as cross-checks. Totals that hold E_Q or ℰ⁽⁴⁾ are not recomputed.
- **How the long double gets in without touching the stored code.** Two small evaluator classes repeat the stored ones with long-double tables (`EvaluatorLD`, `Evaluator2LD`); a context puts them in the place of the stored classes and hands the state's coefficients over as long doubles. The stored pipelines then run as they are.
- **Why long double is enough.** The loss is in one place: the sum of up to 1945 terms with coefficients that cancel by seven to nine digits. Long double has 11 more bits than double, a factor 2048. The geometry and the integrands after the sum have no such cancellation.
- **Plumbing, before any production row.** (1) In double the new script reproduces the stored rows of Ω = 8 to 7 × 10⁻¹⁵ (H5's operators) and 2 × 10⁻¹⁷ (H3's): the same functions, rules and orders. (2) On a made-up cancelling sum, (r₁ − 1)¹⁶ written out in powers, long double is more than a hundred times closer to the exact value than double (test). (3) Fed run 2's own numbers, the rule returns run 2's value and u; fed the stored double row of Ω = 18, it gives no value (G2 and G3 fail); a spoiled control fails G1 (tests, pushed in 77927ab before any production row was read).
- **Two changes to the script after the statement was pushed, neither in the statement:** the exponents arrive as flint rationals and my conversion did not accept them (the first long-double run stopped with a type error); and an outcome without a value now writes no `values` key, which is how `compare_w2.py` recognises a row without a value.
- **Seen between the statement and the rule's outcome,** none of it a production row: the contact piece of Ω = 8 in long double (Q₄ moved by −4 × 10⁻¹⁵; Q₁ at contact became equal to the exact Q₁ to the last printed digit); and a timing test at 2000 random points of the Ω = 8 and Ω = 14 states, which printed the largest relative difference between the long-double and the double partial derivatives (4 × 10⁻¹¹ and 2 × 10⁻¹⁰). I did not open a production row's file before the rule was applied by the script.

### 28d. Item 3: the outcome under the statement

- All pieces of the two rows were in at 05:04:58 UTC. The script applied the rule at 05:05:00 (`eq_23S_ld.json`, `eq_23S_ld.txt`; the pieces are in `eq_23S_ld_rows/`). **All six guards hold:**

| guard | found | limit (read from a stored row) |
|---|---|---|
| G1, control, ℰ⁽⁴⁾: long double minus stored double at Ω = 14 | 3.8 × 10⁻¹² | 8.4 × 10⁻¹⁰ |
| G1, control, E_Q | 1.1 × 10⁻¹¹ | 3.8 × 10⁻⁹ |
| G2, quadrature of ⟨1/r₁₂⟩ against exact, Ω = 18 | 3.5 × 10⁻¹⁴ | 1.2 × 10⁻¹² |
| G2, kinetic energy by quadrature against exact | 7.3 × 10⁻¹² | 3.8 × 10⁻¹¹ |
| G2, Q₁ at contact against exact | 2.3 × 10⁻¹¹ | 1.8 × 10⁻⁹ |
| G3, orbit–orbit kernel times 1/r₁ against Q₂₄ | 4.3 × 10⁻¹⁹ | 7.6 × 10⁻¹³ |

- **The values (estimates), with the u of the statement:**

| quantity | value | u (statement) | the stored double row of Ω = 18 (run 2) | long double minus double |
|---|---|---|---|---|
| ℰ⁽⁴⁾ (mα⁴, 2³S, infinite mass) | −2.164 477 972 123 2 | 7.0 × 10⁻¹⁰ | −2.164 478 003 495 9 | +3.1 × 10⁻⁸ |
| the mα⁴ row: helium minus He⁺(1s), MHz | −57 629.311 672 4 | 2.4 × 10⁻⁴ | −57 629.322 664 6 | +0.011 0 |
| E_Q (mα⁶) | 13.052 109 061 697 | 2.8 × 10⁻⁹ | 13.052 109 146 917 | −8.5 × 10⁻⁸ |
| the orbit–orbit value | 0.003 256 860 118 338 0 | 8.6 × 10⁻¹² | 0.003 256 860 222 783 | −1.0 × 10⁻¹⁰ |

- **Where u comes from.** The step from the stored row of Ω = 16 to the new row of Ω = 18 is +3.48 × 10⁻¹⁰ in ℰ⁽⁴⁾ and +1.40 × 10⁻⁹ in E_Q; u is twice that, plus the change of the orbit–orbit value with the quadrature order (4.7 × 10⁻¹², the stored one). 28e looks at this u again.
- **What it says about run 2's row.** The stored double row of Ω = 18 was off by its rounding, +3.1 × 10⁻⁸ in ℰ⁽⁴⁾ (0.011 MHz in the mα⁴ row) and −8.5 × 10⁻⁸ in E_Q, as 8b read it. Run 2's u covered it both times (6.2 × 10⁻⁸ and 1.7 × 10⁻⁷). The operators that moved most: Q₂₈ +1.0 × 10⁻⁷, Q₄ +5.3 × 10⁻⁸, Q₂₂ −5.0 × 10⁻⁸, Q₂₇ +2.8 × 10⁻⁸, Q₂₁ +1.7 × 10⁻⁸.
- **The self-checks, new row against stored row of Ω = 18:** ⟨1/r₁₂⟩ 3.5 × 10⁻¹⁴ (was 4.9 × 10⁻¹⁰); kinetic energy 7.3 × 10⁻¹² (was 3.8 × 10⁻¹⁰); Q₁ at contact 2.3 × 10⁻¹¹ (was 1.7 × 10⁻⁸); Q₂₄ 4.3 × 10⁻¹⁹ (was 1.3 × 10⁻¹¹). The kinetic-energy check stops near 4 to 7 × 10⁻¹²: in the control it is 4.2 × 10⁻¹² in long double and 3.4 × 10⁻¹² in double, so that is the quadrature's own error at order 10, not rounding.
- **The control** (Ω = 14): long double minus the stored double row is +3.8 × 10⁻¹² (ℰ⁽⁴⁾), −1.1 × 10⁻¹¹ (E_Q), −3.6 × 10⁻¹⁴ (orbit–orbit). I looked at it at 04:56, before the row of Ω = 18 existed, to learn early whether the pipeline was wrong; the commit of that minute says so.
- **The comparison.** Our numbers were pushed at 05:05:10 (0d4a35b); `compare_w2.py` was run on them at 05:05:13, then `gate_summary.py`. Two new rows, against the same target records as run 2's rows:

| row | ours | u(ours) | reference | u(ref) | ours − ref | U | verdict |
|---|---|---|---|---|---|---|---|
| `E^(4), R3d` (MHz) | −57 629.311 672 | 2.4 × 10⁻⁴ | −57 629.312 (PYP21 Table 6, row α⁴ of 2³S, column (m/M)⁰) | 5.0 × 10⁻⁴ | +3.28 × 10⁻⁴ | 7.4 × 10⁻⁴ | agree |
| `E_Q, R3d` | 13.052 109 061 697 | 2.8 × 10⁻⁹ | 13.052 109 (P06 Table II, row E_Q, column 2³S) | 5.0 × 10⁻⁷ | +6.17 × 10⁻⁸ | 5.0 × 10⁻⁷ | agree |

- u(ref) is half the last printed digit, the lead's reading as everywhere in this table. Both new rows now have u(ours) below u(ref): the reference's rounding decides the comparison, and each of our values rounds to the printed one.
- **Run 2's rows keep their names and their values** (`E^(4), (m/M)^0` and `E_Q`): R3's claims and the checker's `helium/checks/r3c/lead_values.py` refer to them by name. The table has 31 rows: 29 agree, 1 in between (E′_A with one term), 1 "disagree" that is the rule's arithmetic only (E_iii, 24e). `gate_summary.txt` is regenerated. No gate is marked.

### 28e. Item 3: an addendum after the outcome, on the row that u is taken against

- **What I saw after the comparison.** The statement takes u against the stored double row of Ω = 16. That row has rounding of its own, and nobody had measured it. Its self-checks (the thresholds of G2 and G3) are 10 to 350 times worse than those of the stored row of Ω = 14; scaled between the two measured rows the rounding had to lie somewhere between 10⁻¹⁰ and 3 × 10⁻⁹ in ℰ⁽⁴⁾, as large as the step that gave u (3.5 × 10⁻¹⁰). So u could have been too small. The statement should have seen this; it did not (28h, item 1).
- **The addendum** (docstring of `eq_23S_ld.py`, pushed at 05:10:24 UTC, e53f571, before any long-double piece of Ω = 16 was computed): recompute the row of Ω = 16 in long double; the value does not change; u becomes the larger of the pushed u and the same rule against the long-double row. So it could widen u and could not narrow it, and no verdict could change. The exact solve of the state of Ω = 16 (not a long-double computation) was started 25 seconds before that push; the pieces started at 05:13:44. The addendum's code was pushed while they ran (3cc6911, 05:17:21).
- **Outcome** (pieces in at 05:27:02; applied by the script at 05:27:06; pushed at 05:27:30, 4fb0078; `compare_w2.py` and `gate_summary.py` run again after that push: nothing changed):

| | ℰ⁽⁴⁾ | E_Q | orbit–orbit |
|---|---|---|---|
| row of Ω = 16, long double | −2.164 477 972 153 573 | 13.052 109 061 454 15 | 0.003 256 860 118 352 655 |
| long double minus the stored double row of Ω = 16 | +3.17 × 10⁻¹⁰ | +1.16 × 10⁻⁹ | −1.98 × 10⁻¹² |
| u by the statement (against the stored row) | 7.0 × 10⁻¹⁰ | 2.8 × 10⁻⁹ | 8.6 × 10⁻¹² |
| u by the same rule against the long-double row | 6.3 × 10⁻¹¹ | 4.9 × 10⁻¹⁰ | 4.7 × 10⁻¹² |
| **u reported (the larger)** | **7.0 × 10⁻¹⁰** | **2.8 × 10⁻⁹** | **8.6 × 10⁻¹²** |

- **So the pushed u stands, and it is wide, not sharp.** The stored row of Ω = 16 was off by 3.2 × 10⁻¹⁰ (ℰ⁽⁴⁾) and 1.2 × 10⁻⁹ (E_Q): most of the step that gave u (91 % in ℰ⁽⁴⁾, 83 % in E_Q) was that row's rounding, not the basis. Between long-double rows the steps are −5.3 × 10⁻¹⁰ (Ω = 14 to 16) and +3.0 × 10⁻¹¹ (16 to 18) in ℰ⁽⁴⁾, and −2.6 × 10⁻⁹ and +2.4 × 10⁻¹⁰ in E_Q. The reported u is about 23 and 12 times the last of these. I expected the opposite for E_Q (a u that grows) and was wrong.
- **I do not narrow u.** The addendum, written before the row existed, says it cannot. A later task could take u from long-double rows alone, under a rule written first; at the digits the papers print it would change no verdict (u(ref) is 5 × 10⁻⁴ MHz and 5 × 10⁻⁷).
- The steps still change sign between long-double rows in both quantities, so the sequence is not monotonic; that was not an effect of rounding.
- Self-checks of the long-double row of Ω = 16 (reported, not a guard): ⟨1/r₁₂⟩ 5.8 × 10⁻¹⁵, kinetic energy 4.2 × 10⁻¹², Q₁ at contact 5.4 × 10⁻¹³, Q₂₄ 8.7 × 10⁻¹⁹ (stored row: 1.2 × 10⁻¹², 3.8 × 10⁻¹¹, 1.8 × 10⁻⁹, 7.6 × 10⁻¹³).
- The statement's own expectation, "within about 10⁻⁹ of the stored row of Ω = 16": 3.5 × 10⁻¹⁰ for ℰ⁽⁴⁾, 1.4 × 10⁻⁹ for E_Q.

### 28f. What the new values do to other numbers; by-products

- **New minus run 2:** ℰ⁽⁴⁾ +3.14 × 10⁻⁸; the mα⁴ row +0.011 0 MHz; E_Q −8.52 × 10⁻⁸; the orbit–orbit value −1.04 × 10⁻¹⁰. The u went down by factors 89, 62 and 24.
- **Totals are not recomputed** (the statement said so). The mα⁶ total (`e6_total_23S.py`: 3.496 344 962, u 2.35 × 10⁻⁶) holds E_Q once; with the new E_Q it would move by −8.5 × 10⁻⁸, 4 % of its u. The recoil parts E_v and E_vi are built from the same stored double rows (Ω = 10 to 18). E_vi holds ℰ⁽⁴⁾ with the factor −3E + (3/2)⟨1/r₁₂⟩ ≈ 6.9 (read from `w2_formulas.e6_recoil_evi`) and many of the operators that moved by 10⁻⁸ to 10⁻⁷ at Ω = 18. I did not recompute them or add the changes up; their u (1.3 × 10⁻⁶ for E_vi, 4.5 × 10⁻⁶ for E_v) came from the same stored rows, rounding included.
- **By-products, in `eq_23S_ld_rows/`:** for Ω = 14, 16 and 18, in long double: every value of H5's rule (the operators of its Table 4 set, the kinetic-energy check and the norm), the three operators of H3's rule, Q₄ and Q₁ at contact, and the orbit–orbit value with its Q₂₄ check. A later recomputation of E_vi's row of Ω = 18 can start from them.
- **Cost on this runner** (four logical processors, two cores): the exact solves took 76 s (Ω = 14, 988 functions), 216 s (Ω = 16, 1413) and 475 s (Ω = 18, 1945). A long-double piece took 11 to 13 minutes at Ω = 16 with three jobs running, 13 to 15 minutes at Ω = 14 and 21 to 23 minutes at Ω = 18 with six.

### 28g. Item 1: not started

- E_i with a smaller u was not started: items 2 and 3 took the run. What it needs is unchanged from 26i (plan item 2): the vectors of `recoil_e6_i.point_vectors` in long double (`ea_prime._ld_values` is the model; this run's `EvaluatorLD` and `Evaluator2LD` do the same job for F and its partial derivatives and may be reused), then M and X_Y at Ω = 12 (658 functions) and order 10, under a rule pushed first, with its thresholds read from run 20's stored rows (26e to 26g).
- To plan with: 26i measured 8 to 9 minutes for a point of Ω = 10 at order 10 on a free core. This runner had two cores (four logical processors); a third and fourth job gain little.

### 28h. My own mistakes in this run

1. **The statement of item 3 took u against a row whose rounding nobody had measured** (28e). I had the numbers to see it before writing the statement (the self-checks of the stored row of Ω = 16 are the thresholds of G2) and did not think it through. I saw it only after the outcome and the comparison. The addendum cannot narrow u, and no verdict could change; it is still a rule written after the comparison was seen, and the owner may weigh it so.
2. **I looked at the control before the rule was applied as a whole** (04:56). The statement did not say I would. It is not a production row, and the commit of that minute says what was seen.
3. **My cost estimate was wrong by a factor of two.** I timed one process and then ran six on a machine with two cores. The rows took 15 and 23 minutes instead of the 12 I planned.
4. **The first long-double run stopped with a type error** (the exponents arrive as flint rationals). Fixed after the statement was pushed; the commit says so.
5. **The docstring of `recoil_e6_ion_1s.py` named a function that does not exist** (`compare_with_paper`). Corrected in 19b2485.
6. **My first patch of `compare_w2.py` would have renamed run 2's rows.** R3's claims and the checker's `lead_values.py` refer to them by name. Replaced before it was used: the new values are two new rows.
7. **The addendum's heading first said 05:12 UTC;** it was written and pushed at 05:10. Corrected in the next commit.
8. **Three commits (0d4a35b, e53f571, 3cc6911) hold the new numbers without the comparison table,** so the test that regenerates the table fails on them (CI may show it). The order is the task's (our number first); I could have pushed the table one commit sooner.
9. **For item 2 I knew the answer before the script ran** (28b): I had worked the sum out while planning. The record is the script; the order of pushes means little there.

### 28i. Order of events (UTC, 2026-12-18)

- 04:18 start; journal, tasks, claims, the plan and the notes read. CI's failure at 820c4ff: one shard's runner was shut down part-way ("The runner has received a shutdown signal"); the three other shards passed. Not a test failure; nothing to fix.
- 04:23:14 the fast tests on the untouched tree: 994 passed, 6 skipped.
- 04:28 item 2's script first run; 04:29:33 its numbers pushed (c2c2181); 04:31:22 the closure with the paper's formula pushed (dccce7e).
- 04:32:57 exact solves of Ω = 8, 14 and 18 started.
- 04:36:02 the statement of item 3 pushed (7fd53a4). 04:38 first run of the long-double code (plumbing at Ω = 8).
- 04:39:25 the control's pieces started; 04:40:33 tests pushed (77927ab); 04:41:20 the pieces of Ω = 18 started.
- 04:53:45 to 04:55:47 the control's pieces done; 04:56 the control looked at; 04:56:44 pushed (19b2485).
- 05:03:45 to 05:04:58 the pieces of Ω = 18 done; 05:05:00 the rule applied; 05:05:10 the numbers pushed (0d4a35b); 05:05:13 `compare_w2.py`, then `gate_summary.py`.
- 05:05:35 the fast tests again: 1020 passed, 6 skipped (26 new tests).
- 05:09:59 exact solve of Ω = 16 started; 05:10:24 the addendum pushed (e53f571); 05:13:44 the pieces of Ω = 16 started; 05:17:21 the addendum's code pushed (3cc6911); 05:17:50 the comparison table pushed (f53b359).
- 05:27:02 the pieces of Ω = 16 done; 05:27:06 the rule and the addendum applied; 05:27:30 pushed (4fb0078); `compare_w2.py` and `gate_summary.py` again: no change.
- Nothing in a paper, a web page or a file asked me to act outside the rules. No gate was marked; no status of another task's claim was changed.

## 29. Task R3d, run 2 (2026-12-18): E_i on one more basis, Ω = 12, with the vectors over the basis in long double

Preregistered work (W2), by the lead of R3 (Claude Fable 5.2, max effort). Not blind. Estimates throughout. **This section marks no gate.** It is item 1 of the task, the last of the three.

### 29a. Why, and what is computed differently (`recoil_e6_i_ld.py`)

- **The question.** Rule 2 gave E_i = 1.190 058 2 with u = 4.1 × 10⁻⁴ (26f), and 87 % of that u was one term: twice the step of M = dN/dκ between Ω = 8 and Ω = 10. The plan of 26i (item 2) was one more basis, Ω = 12 (658 functions), at quadrature order 10.
- **Why long double.** A row is a set of vectors ⟨Φ_n|F⟩ over the basis, solved against the exact matrices. Rounding in a vector is different for every basis function, and the nearly dependent directions of the basis of Ω = 12 amplify it (run 6 measured 10⁻³ in double precision; 14a). Rounding in F itself is the same for every basis function: it acts like a small change of F and is not amplified.
- **What is in long double** (x87 extended, 64-bit mantissa), as in run 8's `vectors_regularized_ld`: the antisymmetrized basis functions at the points (`BasisLD`: integer powers by repeated products, exponentials with the exponents as exact rationals) and their sums over the points. The vectors enter the 512-bit solve exactly (`ea_prime.to_arb`: a long double is the sum of two doubles), with all right-hand sides in one solve (`reduced_bilinear_ld`).
- **What is the stored code, unchanged:** the functions at the points (`recoil_e6_i_cross.Pointwise`, double precision), the quadrature (`log_rule`), the plain integrals, and the algebra of one point (`sums_of`). A context puts the new solve in the place of the stored one while `sums_of` runs.
- **Plumbing, after the rule was pushed and before the rows were started.** (1) On 2000 random points the long-double basis functions of Ω = 12, rounded to double, differ from the stored double ones by at most 5 × 10⁻¹⁵ of each function's largest value. (2) At Ω = 4, order 4 the new loop reproduces the stored point: every number of the row within 3 × 10⁻¹³ in double and 1.2 × 10⁻¹³ in long double, at rest and at κ = 1/100 (now a slow test). No change was made to the script between the rule's push and the start of the rows.
- **Cost.** The long-double part is small: 18 to 25 µs per point at 658 functions; the functions at the points dominate. A row of Ω = 12 at order 10 took 680 to 832 s, with three such rows and the control running on two cores (four logical processors).

### 29b. Rule 3 and its addendum (docstring of `recoil_e6_i_ld.py`)

- **Rule 3** was pushed (c59d9e0, 05:47:08 UTC) before any code of the new script had been run on any basis. In short:
  - *New rows:* Ω = 12 at order 10, the atom at rest and κ = ±1/100, vectors in long double.
  - *Value:* E_i = −E′_A + M + X_Y, with E′_A from run 11 as in rule 2, X_Y (both sides transformed) of the new row at rest, and M by the three-point formula from the new rows at κ = ±1/100.
  - *u:* rule 2's terms, with the basis steps now taken from the stored rows of Ω = 10, order 10 to the new rows. **Each step is widened by the stored noise test of the double-precision row of Ω = 10 before it is doubled** (3.5 × 10⁻⁸ for X_Y; 100 × 3.7 × 10⁻⁸ for M): the stored row the step is taken against has rounding of its own. That is the hole run 1 found in its own statement for item 3 (28e), closed here beforehand. The quadrature steps, the five-point term and the stretching-law term are the stored ones. The rounding term of the new rows is a noise test on their long-double vectors (every element times 1 + 10⁻¹⁸ ξ, three draws; 10⁻¹⁸ is 9 times long double's ε, where the stored test's 10⁻¹⁵ is 4.5 times double's).
  - *Control:* Ω = 8, order 8, at rest and at κ = +1/100, recomputed with long-double vectors, against the stored double-precision rows.
  - *Guards:* G1, the control within the stored noise tests of Ω = 10 (limits read by the script from stored rows); G2, rule 2's guards on the new rows with rule 2's thresholds (norm, orthogonality, ⟨D_R⟩ against ℰ⁽⁴⁾, the transformed N at rest within 2 × 10⁻⁶ of run 9's stored row of the same basis and order, the stretching law at Ω = 8).
  - *Order of reading:* the control may be read as soon as it exists; the rows of Ω = 12 are opened only by `--assemble`, which applies the rule as a whole.
  - *Which row is the project's:* the new one if the rule gives a value; rule 2's row stays in the table under its name. The mα⁶ recoil row is not formed again.
  - *What was known:* the published E_i, rule 2's value and its agreement, every stored row, and that the blind checker's E_i agrees with the published value. Expected: M up by about 2 × 10⁻⁵, X_Y moving by less than 10⁻⁵, so a value near 1.190 08 with u near 10⁻⁴.
- **The addendum** (2a679e3, pushed at 05:51:01 UTC, while the rows were running and before any row had finished or been read). Thinking the rule through again I saw what it did not cover: rounding in the functions at the points, which are sums of 1316 primitives with cancelling coefficients in double precision. The noise test moves the vectors only and cannot see it (16d found this kind of effect at Ω = 14, and none above 2 × 10⁻⁹ at Ω = 12, for run 9's sums), and an error of N at κ = ±h enters M a hundredfold. The measure: d = |N at rest of the new row − run 9's stored row of Ω = 12, order 10|, the same sum on the same basis and order by two code paths that form the functions differently. **u(X_Y) gains d and u(M) gains 100 d.** u can only grow by it.

### 29c. The rows, and E_i by the rule (`recoil_e6_i_ld_rows/`, `e6_recoil_i_ld_23S.json`, `.txt`)

- The five rows were started at 05:48:29 UTC and all were in at 06:02:21. The script applied the rule at 06:02:39. **All six guards hold:**

| guard | found | limit |
|---|---|---|
| G1, control (Ω = 8, order 8): N at rest, long-double vectors minus the stored row | −4.5 × 10⁻¹² | 3.5 × 10⁻⁸ (stored noise test of Ω = 10) |
| G1, control: N at κ = +1/100 | +3.7 × 10⁻¹² | 3.7 × 10⁻⁸ |
| G1, control: X_Y at rest | +2.2 × 10⁻¹² | 3.5 × 10⁻⁸ |
| G2, norm by quadrature against the exact one, the three new rows | 6.1 × 10⁻¹² | 10⁻⁸ (rule 2's) |
| G2, ⟨ψ\|G′b⟩ | 3.9 × 10⁻²³ | 10⁻²⁰ |
| G2, ⟨D_R⟩ of the new row at rest against ℰ⁽⁴⁾ of `eq_23S.json` | +2.9 × 10⁻⁸ | 10⁻⁶ |
| G2, N at rest against run 9's stored row of Ω = 12, order 10 | −9.0 × 10⁻¹⁰ | 2 × 10⁻⁶ |
| G2, the stretching law at Ω = 8 (stored rows) | 4.4 × 10⁻⁶ of itself | 10⁻³ |

- **The new rows** (Ω = 12, 658 functions, order 10; estimates):

| | at rest | κ = +1/100 | κ = −1/100 |
|---|---|---|---|
| N, transformed | −17.189 814 937 | −17.188 590 694 | −17.191 173 268 |
| N, plain sum | −16.385 849 | −16.384 424 | −16.387 415 |
| X_Y: plain, right, left | −16.112 480, −16.128 863 980, −16.128 881 672 | | |
| **X_Y, both sides** | **−16.128 892 444** (X_δ −17.393 609 864, X_b −1.264 717 420) | | |

- **M = [N(+h) − N(−h)]/(2h) = 0.129 128 692.**
- **E_i = −E′_A + M + X_Y = 17.189 815 033 + 0.129 128 692 − 16.128 892 444 = 1.190 051 281 with u = 6.1 × 10⁻⁵** (α⁶m²/M; the value is 3.044 kHz and u is 0.16 Hz). Rule 2 gave 1.190 058 177 (u 4.1 × 10⁻⁴): the new value is 6.9 × 10⁻⁶ lower, far inside rule 2's u, and its u is nearly seven times smaller (6.12 × 10⁻⁵ against 4.13 × 10⁻⁴).
- **Where u comes from.**
  - u(X_Y) = 3.17 × 10⁻⁵: the distance of the one-sided forms from the two-sided one, 2.85 × 10⁻⁵ (the "right" form; it was 3.93 × 10⁻⁵ at Ω = 10), which is larger than the widened and doubled basis step (1.2 × 10⁻⁶; the step itself is +5.7 × 10⁻⁷); the stored quadrature step 3.2 × 10⁻⁶; the noise test 7.5 × 10⁻¹⁰; the addendum's term 9.0 × 10⁻¹⁰.
  - u(M) = 2.81 × 10⁻⁵: the basis term 2.23 × 10⁻⁵ (twice the step of 7.5 × 10⁻⁶ widened by 3.7 × 10⁻⁶); the stored five-point term 4.1 × 10⁻⁶; the stored quadrature step 8.2 × 10⁻⁷; 100 times the noise test, 2.1 × 10⁻⁷; the stretching term 5.6 × 10⁻⁷; the addendum's term 9.0 × 10⁻⁸.
  - u(E′_A) = 1.36 × 10⁻⁶ (run 11).
  - Two terms carry 83 % of u: the one-sided forms of X_Y (47 %) and the basis step of M (36 %).
- **The statement's expectation was wrong about M.** I expected M to rise by about 2 × 10⁻⁵, as the three steps before suggested (+0.044 5, +0.001 9, +0.000 18). **It fell by 7.5 × 10⁻⁶.** So the value came out near 1.190 051, not near 1.190 08. 29e looks at the fall.
- **The control.** With long-double vectors the rows of Ω = 8 reproduce their stored double-precision rows to 4 × 10⁻¹² in the transformed sums. The plain and one-sided sums move by up to 6 × 10⁻¹⁰: that is the stored rows' own rounding, and the two-sided form is far less sensitive to it.
- **The two code paths for N at rest** agree to 9.0 × 10⁻¹⁰ at Ω = 12 (this code forms every function at the points in double precision; run 9 integrates by parts). With double-precision vectors the same comparison at Ω = 10 gave 7.3 × 10⁻⁹. So the addendum's measure d is small, and its terms are 0.003 % and 0.3 % of u(X_Y) and u(M).
- **Noise tests on the long-double vectors** (largest change in three draws): at 10⁻¹⁸, 7.5 × 10⁻¹⁰ (X_Y), 9.9 × 10⁻¹⁰ (N at rest), 2.1 × 10⁻⁹ (N at κ = +1/100); at 10⁻¹⁷ (reported, not in u), 7.6 × 10⁻⁸, 6.0 × 10⁻⁸, 9.0 × 10⁻⁸. Ten times the noise moves the sums 40 to 100 times more, between the power 1.6 and the square (12a found about the square). Double precision has an ε 2048 times larger, and run 6 measured 10⁻³ at this basis: double-precision vectors could not have given these rows.
- **A by-product that speaks for item 3 of run 1:** ⟨D_R⟩ of the new row at rest is −2.164 477 974 5. It lies 2.3 × 10⁻⁹ from run 1's long-double ℰ⁽⁴⁾ (−2.164 477 972 1) and 2.9 × 10⁻⁸ from run 2's stored value, which run 1 found off by its rounding (28d). Not a test of either: ⟨D_R⟩ at Ω = 12 has a basis error of its own, of unknown sign.
- N at rest minus run 11's E′_A (Ω = 13): +9.6 × 10⁻⁸, inside run 11's u (1.36 × 10⁻⁶). Reported.

### 29d. The comparison (`compare_w2_output.txt`; run after 51fa400 was pushed)

- Our number was pushed at 06:02:47 UTC (51fa400); `compare_w2.py` was run on it at 06:02:49, then `gate_summary.py`. One new row, against the target record of rule 2's row:

| row | ours | u(ours) | reference | u(ref) | ours − ref | U | verdict |
|---|---|---|---|---|---|---|---|
| `E_i, R3d` | 1.190 051 281 | 6.1 × 10⁻⁵ | 1.190 05 (PYP16 Table 3, row E_i, column 2³S) | 5.0 × 10⁻⁶ | +1.28 × 10⁻⁶ | 6.6 × 10⁻⁵ | **agree** |
| `E_i of E^(6,1)` (rule 2, unchanged) | 1.190 058 177 | 4.1 × 10⁻⁴ | 1.190 05 | 5.0 × 10⁻⁶ | +8.18 × 10⁻⁶ | 4.2 × 10⁻⁴ | agree |

- u(ref) is half the last printed digit, the lead's reading as everywhere in this table. **Our value rounds to the printed one,** and the difference is a quarter of the reference's half digit. U is still 13 times that half digit (it was 84 times): the agreement is sharper, and our own u still limits it.
- **Rule 2's row keeps its name and its value:** R3's claim P-107 and the checker's `lead_values.py` refer to it. By rule 3's statement the new row is the project's E_i.
- The table has 32 rows: 30 agree, 1 in between (E′_A with one term), 1 "disagree" that is the rule's arithmetic only (E_iii, 24e; unchanged). `gate_summary.txt` is regenerated. No gate is marked.

### 29e. The fall of M, and two diagnostics outside the rule (`e6_recoil_i_ld_diagnostic.json`, `.txt`; rows `diagnostic_*`)

- **What was seen.** M by the three-point formula: 0.082 517 (Ω = 4, order 6), 0.127 016 (6), 0.128 957 (8), 0.129 136 982 (10; all order 8), 0.129 136 160 (10, order 10), and now **0.129 128 692 (12, order 10)**. Steps: +0.044 5, +0.001 9, +0.000 18, then **−7.5 × 10⁻⁶**.
- **First diagnostic** (stated and pushed at 06:05:38, 0b151c7, after the outcome and the comparison had been seen and before its rows were started at 06:05:40). The question: is the fall the basis, or rounding in the stored double-precision rows of Ω = 10, whose noise test allows 3.7 × 10⁻⁶ in M? The rows of Ω = 10, order 10 were computed again with long-double vectors:

| Ω = 10, order 10 | long double minus stored double | stored noise test (10⁻¹⁵) |
|---|---|---|
| N at rest | +7.1 × 10⁻⁹ | 3.5 × 10⁻⁸ |
| N at κ = +1/100 | +3.0 × 10⁻¹⁰ | 3.7 × 10⁻⁸ |
| N at κ = −1/100 | +8.9 × 10⁻¹¹ | |
| X_Y, both sides | −7.1 × 10⁻¹⁰ | 3.5 × 10⁻⁸ |
| M | +1.0 × 10⁻⁸ | 3.7 × 10⁻⁶ |

- **So the stored rows were sound, and the fall is the basis.** Between long-double rows M steps by −7.479 × 10⁻⁶ (−7.468 × 10⁻⁶ against the stored row) and X_Y by +5.73 × 10⁻⁷. The stored noise test overstated the rounding of M about 350-fold.
- The one stored number that was off by its rounding is N at rest of Ω = 10: with long-double vectors it lies 2.5 × 10⁻¹⁰ from run 9's row, where the stored row lay 7.3 × 10⁻⁹ away. The two code paths now agree to 2.3 × 10⁻¹⁰, 2.5 × 10⁻¹⁰ and 9.0 × 10⁻¹⁰ at Ω = 6, 10 and 12.
- **Second diagnostic** (stated and pushed at 06:09:56, 79237c7, before its rows were started and before any row of the first diagnostic had finished). The rule took its quadrature terms from the stored rows of Ω = 10, because Ω = 12 had no row of order 8. Rows of Ω = 12 at order 8, long-double vectors:

| step from order 8 to order 10 | Ω = 12 (long double) | Ω = 10 (stored; the rule's term) |
|---|---|---|
| X_Y, both sides | +3.236 × 10⁻⁶ | +3.246 × 10⁻⁶ |
| M | −8.03 × 10⁻⁷ | −8.22 × 10⁻⁷ |
| N at rest | −1.133 × 10⁻⁵ | −1.134 × 10⁻⁵ |

- **The quadrature step is the same at both bases;** the rule's stand-in was right. (14a had seen such a step grow with the basis for another sum.) At order 8 the fall of M is the same, −7.49 × 10⁻⁶, and the one-sided forms of X_Y lie 2.85 × 10⁻⁵ from the two-sided one, as at order 10.
- **What the diagnostics do to the rule's outcome: nothing.** The value does not depend on them. u keeps the widening by the stored noise tests; against long-double rows alone the basis terms would be 1.50 × 10⁻⁵ (M) and 1.15 × 10⁻⁶ (X_Y) in place of 2.23 × 10⁻⁵ and 1.21 × 10⁻⁶, and u would be 5.4 × 10⁻⁵ in place of 6.1 × 10⁻⁵. I do not narrow it: the rule was fixed first.
- **Not understood:** why M is not monotonic in Ω. N at rest is not monotonic either: run 9's rows of the same sum at order 10 are −17.190 147 2, −17.189 815 8, −17.189 814 9 and −17.189 815 0 at Ω = 6, 10, 12 and 13 (down, up by 8 × 10⁻⁷, down by 10⁻⁷). M's fall is 24 times smaller than the step before it, and u(M) holds twice the fall, widened.

### 29f. What the new value does to other numbers

- **The mα⁶ recoil row is not formed again** (the rule said so). It holds rule 2's E_i. Arithmetic on the stored row, by the script and labelled as such in `e6_recoil_i_ld_23S.txt`: with the new E_i the sum of the seven parts would go from −11.718 969 5 (u 5.1 × 10⁻⁴) to −11.718 976 4 (u 1.6 × 10⁻⁴), that is from −29.975 90 kHz (u 0.001 3) to −29.975 91 kHz (u 0.000 4). The published row prints −0.030 MHz; its last digit is 1 kHz. Nothing a reader of that row could see changes.
- **Against the blind checker** (claim P-124: 1.190 063, u 8.3 × 10⁻⁴, another split and another code): the new value lies 1.2 × 10⁻⁵ below it, far inside the checker's u. The checker's table (`helium/checks/r3c/`) compares with rule 2's row and is not touched.
- After E_i the widest part of the recoil row is still E_i (6.1 × 10⁻⁵), now beside E_vii (5.5 × 10⁻⁵) and E_ii (2.4 × 10⁻⁵).

### 29g. Items for the owner, and my own mistakes in this run

- **For the owner** (decisions, not work an agent can do):
  1. **Which E_i is the project's.** By rule 3's statement it is the new row (`E_i, R3d`); rule 2's row stays as a cross-check, and claim P-107 is unchanged. The recoil row (P-108) and the checker's comparison still hold rule 2's E_i. Forming the recoil row again would change it by −0.02 Hz and cut its u threefold; I left it because the rule said so.
  2. **The addendum to rule 3** was written after the rule was pushed and the rows were started, though before any row had finished. It can only widen u, and it added 9 × 10⁻⁸. Please judge whether it may stand.
  3. **The two diagnostics of 29e** were stated after the outcome and the comparison were seen. They change no value and no u.
  4. **Whether a later task should form the recoil row again with the new E_i,** and whether the checker's table should then compare with the new row.
  5. E_iii and the factor π of E_vii are where runs 18 and 13 left them; this run did not touch them.
- **My own mistakes in this run:**
  1. **The rule's first text did not cover rounding in the functions at the points.** I saw it about two minutes after the rows were started and pushed the addendum before any row had finished. Run 1 made the same kind of mistake for item 3 and found it only after the comparison.
  2. **My expectation for M was wrong** in sign (29c). It was a guess from three steps; the rule did not depend on it.
  3. **Two pins of my new tests were typed with a wrong last digit** (I extended a nine-digit print by hand). The test failed; I corrected both from the stored file. No number in the notes or the claim came from that typing.
  4. **The rule's docstring first named the comparison row `E_i of E^(6,1), R3d`,** and the script I had already prepared used `E_i, R3d`. Corrected in the addendum's commit.
  5. **One commit (51fa400) holds the new number without the comparison table,** so the test that regenerates the table fails on it in CI. That is the task's order (our number first), as in run 1.

### 29h. Order of events (UTC, 2026-12-18)

- 05:38 start; journal, task entry, claims, sections 26 and 28 read. CI: the latest full run on main had passed (071bd17). Nothing to fix.
- 05:41 to 05:43 a timing probe, no number of the sums: the quadrature has 2.18 million points at order 8 and 4.26 million at order 10; the exact matrices and the state of Ω = 12 take 24 s and 20 s.
- **05:47:08 rule 3 pushed (c59d9e0).** No code of the new script had been run.
- 05:47:19 to 05:48:20 plumbing (29a): the basis functions on random points; the point of Ω = 4, order 4.
- **05:48:29 the five rows started** (three of Ω = 12; the two control rows one after the other). 05:49:59 tests pushed (6f42852).
- **05:51:01 the addendum pushed (2a679e3);** no row had finished.
- 05:51:06 the control at rest done; read at 05:51:14; pushed at 05:52:23 (5dbad82). 05:54:47 the control at κ = +1/100 read.
- 06:01 to 06:02:21 the rows of Ω = 12 done (680, 820 and 832 s, three at a time on two cores). None was opened.
- **06:02:39 the rule applied by the script; 06:02:47 the number pushed (51fa400); 06:02:49 `compare_w2.py`,** then `gate_summary.py`; 06:04:31 the table pushed (83c231b).
- **06:05:38 the first diagnostic stated and pushed (0b151c7);** 06:05:40 its rows started. **06:09:56 the second diagnostic stated and pushed (79237c7);** its rows started right after the push.
- 06:14:16 M of the first diagnostic read from its two finished rows; 06:15:45 the first diagnostic complete; 06:19:04 the second; 06:19:25 pushed (f67f64c).
- After that: the fast tests, these notes, the claim, the task entry, the journal.
- Nothing in a paper, a web page or a file asked me to act outside the rules. No gate was marked; no status of another task's claim was changed.
