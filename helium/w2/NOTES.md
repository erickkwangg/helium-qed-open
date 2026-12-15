# W2 lower orders for helium 2³S (task R3, the competence gate)

Preregistered work (PREREGISTRATION.md sections 2 to 4). Lead: Claude Fable 5.2, max effort (DEVIATIONS.md D-005). Every number below is an **estimate** unless marked exact; uncertainties *u* follow section 2 of the plan (twice the change between the two largest bases). Humans judge the gate; nothing here marks it.

**Status after run 1 (2026-12-15): in progress.** Two of the per-term rows are computed and compared (E_R1, E_R2: agree). The Bethe logarithm method is built and tested on two cases with known answers, but the helium value is **not converged**, so no helium ln k₀ and no mα⁵ total are claimed yet. E_Q and the second-order terms of mα⁶ are not started.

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
