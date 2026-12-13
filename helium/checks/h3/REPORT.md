# H3 — E_exch and its expectation values from our own wave functions

Task H3 in [../../TASKS.md](../../TASKS.md) (`waived`). Lead run, 2026-12-13, local Mac, Claude Code subagent, model claude-opus-5-5. **Exploratory** (DEVIATIONS.md D-003).

Rigor: every number here is an **estimate**. Each comes either from a variational wave function of finite size or from double-precision quadrature. Values marked "exact" use exact rational matrices and a 512-bit eigenvector, but they still belong to a finite basis.

## In short

- **Our own wave functions.** We built wave functions for helium's 2³S and 2³P states. Both energies agree with the best published values (Aznabaev, Bekbaev & Korobov 2018) to 13 significant digits or better.
- **Recomputing E_exch.** We then recomputed all 13 expectation values in E_exch, the photon-exchange part of the α⁷m correction. A2 found that E_exch carries the two operators best placed to hide the 0.48 MHz anomaly.
- **Agreement with PYP21 Table 4.** 12 of the 13 agree with the published Table 4 to the 6 printed decimals. That includes the three that carry E_exch: Z Q₃, Q₅₂ and Q₁₈. The exceptions:
  - Three 2³P values are still converging with basis size. Their extrapolations land on Table 4.
  - **Q₆₃ disagrees clearly** in both states. Our values are −0.034594 (2³S) and −0.065732 (2³P); Table 4 prints −0.045609 and −0.045395.
- **The Q₆₃ discrepancy is real but small.**
  - A fresh helper agent confirmed our Q₆₃ with independent code.
  - Its coefficient in E_exch is small, so it moves E_exch by only +0.0009 α⁷m (2³S) and −0.0017 α⁷m (2³P). That is a few hundredths of a percent of the 3.5 α⁷m anomaly, with opposite signs for the two states.
- **E_exch reproduces Table 5.** We get −10.6382 against the printed −10.639, and −9.9526 against −9.950. The differences are at the level of Table 5's last printed digit.
- **No sign of the anomaly here.** If the anomaly is in E_exch, it is in the operator coefficients (which X1 checked) or in parts not recomputed here. It is not in the expectation values.

## 1. What was computed

**Wave functions.** Hylleraas expansions Σ x r₁ᵃ r₂ᵇ r₁₂ᶜ e^(−αr₁−βr₂), antisymmetrized, with all a + b + c ≤ Ω and two sets of exponents (a "double basis").
- **2³S** uses the existing S-state solver (`helium/wavefunctions/solver.py`), with exponent pairs (5/2, 4/5) and (4, 4).
- **2³P** uses the new solver `helium/wavefunctions/pstate.py`.
  - The basis functions are r₁ₘ φ(r₁, r₂, r₁₂) − r₂ₘ φ(r₂, r₁, r₁₂), m = x, y, z, with exponent pairs (3/5, 2) and (5/2, 5/2). The pairs were chosen by a small scan at Ω = 8.
  - The kinetic-energy matrix elements are derived by SymPy vector algebra.
  - All matrices are exact rationals. The eigenvector comes from 512-bit inverse iteration.

**Operators.** These are the operators of PYP21 Table 4 (arXiv:2103.01037v2, lines 760–835) that enter E_exch (lines 245–258) and E_exch^sec (lines 272–275). The definitions are exactly those of C4a's checklist (`../c4a/REPORT.md`, section 6).

| How | Operators | Code |
|---|---|---|
| δ functions reduced to 1D integrals; arb ("exact") | Q₁ = 4πδ³(r₁), Q₃ = 4πδ³(r₁)/r₂, Q₅₂ = 4πδ³(r₁)(ln r₂ + γ)/r₂, Q₆T = 4π p δ³(r) p | `states.py` |
| From the exact matrices | Q₇ = 1/r, Q₅₃ = 1/r₁, ⟨T⟩ | `states.solve_state` |
| Quadrature, plain | Q₉, Q₁₀, Q₁₈, Q₂₅, Q₅₈, Q₅₉, Q₆₁ | `quadrature.py` |
| Quadrature, spherical prescription at r₁ = 0 (angles first) | Q₆₂, Q₆₃ | `quadrature.py` |
| Quadrature with C4a's counterterm (γ included) | Q₅₅ = lim[∫_a h/r⁵ + (Q₆T/3)(γ + ln a)], Q₆₀ = lim[∫_a h_g/r³ + Q₆T(γ + ln a)] | `quadrature.py` |
| Quadrature, ln r endpoint subtracted | Q₅₄ | `quadrature.py` |

The quadrature is a tensor Gauss–Legendre rule over the triangle (r₁₂, r₁, r₂), with cell boundaries at every kink. The local values of Ψ and its gradients are built in an explicit Cartesian frame at each point. For 2³P they are averaged over m. p = (p₁ − p₂)/2 and P = p₁ + p₂.

**Assembly** (`assemble_h3.py`).
- E_exch uses PYP21's printed formula, as transcribed in `../c0/formulas.py`. C0 checked that transcription mechanically, X1 re-derived the main coefficient, and C4a re-derived the mapping to the Q's.
- 1/α = 137.035999206 and Z = 2.
- The second-order sum S_EX inside E_exch^sec is **not recomputed**. It is taken from PYP21 Tables 2–3 (−0.030546 and 0.000059). The rest of E_exch^sec (Q₇, Q₉, Q₁₀, Q₅₃, Q₅₉) is ours.

**Runs.**
- `python helium/checks/h3/run_h3.py --state 2^3S --omegas 6 8 10 12 14 16 18`, and the same with `--state 2^3P`. The largest P basis (N = 2660) took 32 min.
- Then `python helium/checks/h3/assemble_h3.py > helium/checks/h3/assemble_h3_output.txt`.
- Raw results: `results_23S.json`, `results_23P.json`. Comparison: `assemble_h3_output.txt`, `assemble_h3.json`.

## 2. Energies (validation)

Reference: Aznabaev, Bekbaev & Korobov, Phys. Rev. A 98, 012510 (2018), arXiv:1810.11288 (`p.tex` SHA-256 c5162a40…8c62), table `energies`:
- 2³S: −2.175 229 378 236 791 305 74, line 259
- 2³P: −2.133 164 190 779 283 205 15, line 265

| Ω | N (S) | E(2³S) | N (P) | E(2³P) |
|---|---|---|---|---|
| 6 | 118 | −2.1752293725819 | 168 | −2.1331641835836 |
| 8 | 235 | −2.1752293782286 | 330 | −2.1331641905092 |
| 10 | 411 | −2.1752293782367405 | 572 | −2.1331641907643 |
| 12 | 658 | −2.1752293782367906 | 910 | −2.1331641907777 |
| 14 | 988 | −2.17522937823679126 | 1360 | −2.13316419077898 |
| 16 | 1413 | −2.17522937823679130 | 1938 | −2.13316419077919 |
| 18 | 1945 | −2.175229378236791303 | 2660 | −2.133164190779251 |
| reference | | −2.175229378236791306 | | −2.133164190779283 |

Every energy lies above the reference (variational) and decreases with Ω. At Ω = 18 the differences are 2.4 × 10⁻¹⁸ (2³S) and 3.2 × 10⁻¹⁴ (2³P) hartree: 17 and 13 significant digits. Earlier S-state work (S8) reached 7.7 × 10⁻¹² with a single basis.

## 3. The three operators that carry E_exch

A2 section 4: the Z Q₃ terms are worth −15.6 and −14.6 α⁷m, and the Q₅₂ term +5.06 and +4.68 α⁷m.

| Ω | Q₃ (S) | Q₅₂ (S) | Q₁₈ (S) | Q₃ (P) | Q₅₂ (P) | Q₁₈ (P) |
|---|---|---|---|---|---|---|
| 6 | 4.648717598 | 8.125940587 | 0.011330619 | 4.349846528 | 7.514319975 | 0.030284411 |
| 8 | 4.648726385 | 8.125984019 | 0.011331117 | 4.349779111 | 7.514297965 | 0.030283680 |
| 10 | 4.648724359 | 8.125981556 | 0.011331123 | 4.349768079 | 7.514292710 | 0.030283589 |
| 12 | 4.648724408 | 8.125981647 | 0.011331123 | 4.349766305 | 7.514291015 | 0.030283559 |
| 14 | 4.648724406 | 8.125981647 | 0.011331123 | 4.349766119 | 7.514290595 | 0.030283547 |
| 16 | 4.648724406 | 8.125981646 | 0.011331123 | 4.349766159 | 7.514290437 | 0.030283540 |
| 18 | 4.648724406 | 8.125981646 | 0.011331123 | 4.349766208 | 7.514290370 | 0.030283537 |
| **Table 4** | 4.648724 | 8.125982 | 0.011331 | 4.349766 | 7.514290 | 0.030284 |

All six agree with Table 4 to every printed digit (7 significant digits for Q₃ and Q₅₂). The 2³P Q₃ moves by 9 × 10⁻⁸ between Ω = 14 and 18, which is far below Table 4's last digit.

## 4. All operators against Table 4 (Ω = 18)

u is an **estimate** of the basis-truncation error: the geometric tail of the last two changes with Ω, or 3 times the last change if the sequence is irregular (`assemble_h3.basis_uncertainty`). Quadrature error is below 10⁻⁹ for every operator. That was checked at Ω = 10 with 12, 14 and 18 points per cell: the values changed by ≤ 3 × 10⁻¹⁰ (Q₂₅ by 10⁻¹⁴ after the fix in section 6).

| Operator | 2³S ours | u | Table 4 | 2³P ours | u | Table 4 |
|---|---|---|---|---|---|---|
| Q₁ (exact) | 16.5920713147 | 7e-11 | 16.592071 | 15.8193089077 | 3e-8 | 15.819309 |
| Q₃ (exact) | 4.6487244067 | 1e-10 | 4.648724 | 4.3497662082 | 1e-7 | 4.349766 |
| Q₆T (exact) | 0.0280990750 | 2e-10 | 0.028099 | 0.0775252323 | 8e-7 | 0.077524 * |
| Q₇ (exact) | 0.2681978554 | — | 0.268198 | 0.2666413084 | — | 0.266641 |
| Q₉ | 0.0388614857 | 4e-10 | 0.038861 | 0.0479271062 | 3e-10 | 0.047927 |
| Q₁₀ | 0.0265667830 | 2e-10 | 0.026567 | 0.0433481593 | 1e-8 | 0.043348 |
| Q₁₈ | 0.0113311232 | 9e-11 | 0.011331 | 0.0302835370 | 4e-9 | 0.030284 |
| Q₂₅ | 0.0620314704 | 5e-10 | 0.062031 | −0.0604727175 | 4e-9 | −0.060473 |
| Q₅₂ (exact) | 8.1259816468 | 4e-11 | 8.125982 | 7.5142903702 | 7e-8 | 7.514290 |
| Q₅₃ (exact) | 1.1546641530 | — | 1.154664 | 1.1332424225 | — | 1.133242 |
| Q₅₄ | 0.0154805092 | 2e-10 | 0.015481 | 0.0094733664 | 3e-8 | 0.009473 |
| Q₅₅ | 0.0175804383 | 2e-7 | 0.017580 | 0.0272390992 | 5e-7 | 0.027240 * |
| Q₅₈ | 0.0265154229 | 2e-10 | 0.026515 | 0.0387952325 | 4e-9 | 0.038795 |
| Q₅₉ | 0.0519142032 | 5e-10 | 0.051914 | 0.0697285890 | 2e-9 | 0.069729 |
| Q₆₀ | 0.0728854240 | 6e-9 | 0.072885 | 0.0938727168 | 3e-6 | 0.093877 * |
| Q₆₁ | 0.2119901276 | 2e-9 | 0.211990 | 0.2262837281 | 2e-8 | 0.226284 |
| Q₆₂ | −0.0176879504 | 1e-8 | −0.017688 | −0.0516955924 | 2e-7 | −0.051696 |
| **Q₆₃** | **−0.0345937960** | 3e-8 | **−0.045609** | **−0.0657316316** | 6e-7 | **−0.045395** |

\* Still converging with Ω: these three 2³P operators are sensitive to the electron–electron coalescence. The successive changes shrink by a factor of about 0.55 per step, and their geometric extrapolations agree with Table 4:
- Q₆T → 0.0775244 (Table 4: 0.077524)
- Q₅₅ → 0.0272396 (Table 4: 0.027240)
- Q₆₀ → 0.0938755 (Table 4: 0.093877; 1.5 × 10⁻⁶ apart, below u)

The 2³S Q₅₅ at Ω = 18 is 5 × 10⁻⁸ below its Ω = 16 value. That is double-precision noise in the counterterm subtraction; u covers it.

**So: 17 of 18 rows agree with Table 4, for both states.** The exception is Q₆₃.

## 5. The Q₆₃ finding

Q₆₃ = rⁱrʲ(δⁱʲr₁² − 3r₁ⁱr₁ʲ)/(r₁⁵r³)(ln r + γ): Q₆₂'s kernel times (ln r + γ).

| | Ours | Table 4 | Ours − Table 4 | Effect on E_exch (coefficient (2/15)Z/π = 0.0849) |
|---|---|---|---|---|
| 2³S | −0.034594 | −0.045609 | +0.011015 | +0.00094 α⁷m (+0.13 kHz) |
| 2³P | −0.065732 | −0.045395 | −0.020337 | −0.00173 α⁷m (−0.24 kHz) |

Why we believe our value:
- It is stable to about 10⁻⁷ in Ω (from Ω = 8 on) and to 10⁻⁹ in quadrature order.
- It is identical to 10⁻⁹ in three coordinate orders. One of them integrates over the direction of r⃗₁ at fixed r⃗₂, which is literally C4a's spherical prescription. That check is in `tests/test_h3_operators.py`.
- Q₆₂, with the same kernel and the same prescription, matches Table 4 in both states. So does Q₅₈, the other (ln r + γ) operator.
- The reviewer's independent code (fixed r⃗₂, angles of r⃗₁ first, inner r₁₂ integrated analytically) agrees with ours to 3 × 10⁻¹¹.

What it is not:
- None of these alternative readings reproduces Table 4 in both states:
  - (ln r₁ + γ) or (ln r₂ + γ) instead of (ln r + γ)
  - no γ, or (ln r + γ)²
  - the e–e tensor instead of the nuclear one
  - a δ³(r₁) shift (a multiple of Q₅₂ or Q₃), or a multiple of Q₆₂
- The S and P discrepancies have opposite signs, so no single prescription constant fits both.

**Judgment:** either Table 4's Q₆₃ entries are wrong, or the authors used a definition that is stated nowhere. Our E_exch then differs from PYP21's in the third decimal. That changes Table 5's last digit but is 2000 to 4000 times too small, and of the wrong sign pattern, to matter for the 3.5 α⁷m anomaly. It needs a blind checker (or the authors) before anyone relies on it.

## 6. E_exch against Table 5

| | 2³S | 2³P |
|---|---|---|
| First order, ours | −10.577870 | −9.952603 |
| First order, from Table 4 | −10.578803 | −9.950878 |
| E_exch^sec, ours (S_EX from PYP21) | −0.060327 | +0.000021 |
| **E_exch, ours** | **−10.638197 ± 0.0000002** (est.) | **−9.952583 ± 0.000002** (est.) |
| E_exch, Table 4 assembled (as C0) | −10.639130 | −9.950857 |
| **PYP21 Table 5** | **−10.639** | **−9.950** |
| Ours − Table 5 | +0.00080 | −0.00258 |

- Ours minus Table-4-assembled is entirely Q₆₃: +0.00093 and −0.00173. Every other operator contributes less than 10⁻⁶ α⁷m.
- For 2³P, Table 5's −9.950 is itself 0.00086 from C0's re-assembly of Table 4 (−9.95086). C0 found this before and judged it consistent with truncation.
- **E_exch reproduces Table 5 to about 0.001–0.003 α⁷m (0.1–0.35 kHz; 1 α⁷m ≈ 0.137 MHz), and all of the difference is Q₆₃.** The two operators that carry E_exch reproduce to 7 significant digits. An error in their expectation values cannot be the anomaly: A2 found that a change of 26% in the ln(α⁻²/2) Z Q₃ piece would be needed.

## 7. Checks and tests

- `tests/test_h3_pstate.py` (5 tests):
  - the hydrogenic 1s2p state gives exactly −5/2, alone and inside a correlated basis;
  - exact symmetry of the matrix elements;
  - the 2³P energy at Ω = 6 is an upper bound within 10⁻⁸ of the reference.
- `tests/test_h3_operators.py` (12 tests, both states):
  - the δ restriction and the Q₆T reduction against finite differences of the Cartesian wave function;
  - the log moment against mpmath;
  - local gradients against finite differences;
  - norm, ⟨T⟩, Q₇ and Q₅₃ against the exact values (10⁻⁹);
  - the r → 0 limits of the shell densities against Q₆T/3 and Q₆T (C4a [D3]);
  - Q₅₅ and Q₆₀ against C4a's cutoff definitions extrapolated in a (5 × 10⁻⁸ and 2 × 10⁻⁷; Q₆₀'s cutoff error is not purely linear in a);
  - Q₁₈, Q₆₂ and Q₆₃ in two coordinate orders.
- `tests/test_h3_results.py` (3 tests): regression checks of the committed results.
- Existing `tests/test_integrals.py`, `test_solver.py` and `test_rayleigh.py` still pass.

## 8. Independent review

A fresh helper agent reviewed the code cold and wrote its own evaluation code, using the repository only to obtain the wave-function coefficients.

**What it confirmed:**
- At Ω = 8 it reproduced Q₃, Q₅₂, Q₆T, Q₁₈, Q₆₂, Q₆₃, Q₅₅ and Q₁₀ (2³S), and Q₃, Q₅₂, Q₆T, Q₁₈, Q₁₀, Q₆₂, Q₆₃ and Q₅₅ (2³P), to 10⁻¹⁰–10⁻¹³. Its methods:
  - mpmath 1D integrals for the δ operators;
  - analytic r₁₂ integration plus Gauss–Legendre for the rest;
  - a cutoff extrapolation for Q₅₅.
- It reproduced 12 ³P matrix elements (S, T, V, W for three primitive pairs) exactly as rationals. It did this from a Cartesian SymPy Laplacian, a different route from the gradient form the code uses.
- It confirmed Q₆₃'s disagreement with Table 4 and ruled out the same alternatives as section 5.
- It checked every E_exch coefficient against PYP21 lines 245–276.

**What it found, and what was done:**

| Finding | Action |
|---|---|
| A wrong test-file name in a docstring | Fixed |
| No test of any singular operator against an independent value | Cutoff and coordinate-order tests added |
| A stale `assemble_h3.json` | Regenerated |
| u = (last change) too small for slowly converging 2³P operators | Replaced by the tail estimate above |
| A wrong docstring | Fixed |

**Before the review, I also found and fixed two numerical problems:**
1. The frame angle computed as √(1 − cos²) lost precision at tiny r₁₂. It is now built from Heron's formula.
2. Missing cell boundaries near r₁ = r₁₂ made Q₂₅ converge slowly in quadrature order (10⁻⁷). After the fix the change is 10⁻¹⁴.

The first problem had corrupted the 2³P densities near r₁₂ → 0. Both were found by convergence checks and fixed before the production runs.

## 9. Limits

- **S_EX not recomputed.** The second-order sum S_EX (in E_exch^sec) is taken from PYP21. It is small: −0.061 and +0.000 α⁷m in total.
- **Double-precision quadrature.** The wave-function coefficients cancel by factors of 10⁵–10⁹, so the numerical operators are reliable to about 10⁻⁸–10⁻⁹. That is far below what matters here.
- **Q₆₃ needs a blind checker or the authors.** The reviewer's check of Q₆₃ is independent code, but it was given the same definition (C4a's), so a misreading of the operator would be shared. The kernel itself is printed unambiguously in Table 4 (line 830).
- **No new physics is tested.** The operator coefficients are PYP20's, checked by X1 and C4a. This task checks only the expectation values and the assembly.
