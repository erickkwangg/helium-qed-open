# H-0: certified upper bound on the critical nuclear charge (task R1)

**Result.** Z_c ≤ Z\* = 455 514 113 / 500 000 000 = 0.911 028 226 < 0.9111.

- **Certified.** At Z = Z\*, the Rayleigh quotient of a stored trial function lies below the one-electron threshold −Z\*²/2. This is computed in exact rational arithmetic.
- **Margin.** −Z\*²/2 − R(Z\*) = 1.806 325 986 85 × 10⁻¹⁰ hartree. It is an exact rational with a 650-digit numerator and a 659-digit denominator, stored in `certificate_margin_exact.txt`. The margin is 4.4 × 10⁻¹⁰ of the threshold.
- **Answer.** The preregistered question H-0 (PREREGISTRATION.md section 2) is answered **yes**.
- **Status.** Confirmatory: preregistered, and run after the OSF registration (DOI 10.17605/OSF.IO/FWQ37). Claim P-036 (derived). The blind re-check with independent integral code is task R1c.

**Scope.** As PREREGISTRATION.md section 3 says, H-0 validates the wavefunction and integral code of W1 (tasks S7–S9) only. It says nothing about QED; the competence gate is W2.

**Context only.** The numerical value Z_c = 0.911 028 224 077 255 73(4) (claim T-004) was not used anywhere in the search. Our Z\* lies 1.92 × 10⁻⁹ above it. The trial function's own binding threshold, Z_low = 0.911 028 225 263 (section 3), lies 1.19 × 10⁻⁹ above it. A valid upper bound must lie above the true value, so both are consistent with it. Source of the value: Burton, arXiv:2101.02445v1, `manuscript.tex` line 164 (the introduction), which quotes it from Estienne et al. (2014) and two other papers.

## 1. Question and definitions

- **Hamiltonian.** H(Z) = −½Δ₁ − ½Δ₂ − Z/r₁ − Z/r₂ + 1/r₁₂ on L²(R⁶). Hartree atomic units, infinitely heavy nucleus of charge Z > 0.
- **Bound state at Z.** An eigenvalue of H(Z) below inf σ_ess(H(Z)).
- **Critical charge.** Z_c = inf {Z > 0 : H(Z) has a bound state}.
  - Section 2.5 shows that a bound state at Z\* gives a bound state at every Z ≥ Z\*.
  - So Z_c ≤ Z\* also holds if Z_c is defined as the charge above which the atom binds.
- **Contract.** PREREGISTRATION.md section 3, "H-0 warm-up": certify Z_c < 0.9111 with a Rayleigh quotient computed in exact rational arithmetic. The value 9111/10000 is typed into `certify.py` and `check_certificate.py`. It is not read from the certificate file.

## 2. Why the certificate proves the bound

**Source.** G. Teschl, *Mathematical Methods in Quantum Mechanics, With Applications to Schrödinger Operators*, Graduate Studies in Mathematics 99, American Mathematical Society (2009), DOI 10.1090/gsm/099. We used the author's online edition, "Version: February 12, 2009", https://www.mat.univie.ac.at/~gerald/ftp/book-schroe/schroe.pdf. That PDF had SHA-256 8dc8de0b…55b82818 when downloaded on 2026-12-14. Theorem and equation numbers below refer to this edition.

Teschl writes the helium-like Hamiltonian as H⁽²⁾ = −Δ₁ − Δ₂ − γ_ne/|x₁| − γ_ne/|x₂| + γ_ee/|x₁ − x₂| (eqs. 11.6 and 11.7 with N = 2). Our H(Z) is ½ H⁽²⁾ with γ_ne = 2Z and γ_ee = 2. `argument_checks.py` check 1 verifies this, and all the unit conversions below, in SymPy.

### 2.1 The operator

H(Z) is self-adjoint on the domain H²(R⁶), and C₀^∞(R⁶) is a core. This is Kato's theorem (Teschl Theorem 11.1): each Coulomb term is bounded relative to −Δ with relative bound 0. H(Z) is also bounded below (Teschl Theorem 11.2), which the min-max theorem of section 2.3 needs.

### 2.2 The threshold

By the HVZ theorem (Teschl Theorem 11.2), in the helium-like form of eq. 11.19:

σ_ess(H⁽²⁾) = [−γ_ne²/4, ∞).

With γ_ne = 2Z, after halving: **σ_ess(H(Z)) = [−Z²/2, ∞)** (check 1). The value −Z²/2 is the ground-state energy of the one-electron ion (Teschl Theorem 10.9 with γ = 2Z, halved; check 1).

### 2.3 The variational principle

The min-max theorem is Teschl Theorem 4.10. The remark after it allows the form domain in place of D(A). Let E₁ be the lowest eigenvalue below σ_ess, or inf σ_ess if there is none. Then E₁ = inf ⟨ψ, Hψ⟩ over normalized ψ in the domain.

- Suppose one admissible ψ has R(Z) = ⟨ψ, H(Z)ψ⟩ / ⟨ψ, ψ⟩ < −Z²/2.
- Then E₁ < inf σ_ess, so E₁ is an eigenvalue below the essential spectrum.
- That eigenvalue is a bound state.

**Symmetry.** Our ψ is unchanged when the two electrons are exchanged. It depends only on r₁, r₂ and r₁₂, so it is also unchanged by rotations.

- H commutes with exchange and with rotations, so the subspace of exchange-symmetric, rotation-invariant functions reduces H.
- Restricted to that subspace, H has its essential spectrum inside σ_ess(H): a Weyl sequence in a reducing subspace is also a Weyl sequence for H.
- Min-max applied to the restricted operator therefore gives a bound state that is symmetric in space and has L = 0.
- Combined with the spin singlet, it is an allowed ¹S state of two electrons, as the task asks.

### 2.4 The trial function is admissible

ψ is a finite sum of terms φ = r₁^a r₂^b r₁₂^c e^(−αr₁−βr₂). Here a, b and c are non-negative integers and α, β > 0 are rationals; `check_certificate.py` rejects anything else. Each term is symmetrized as φ(r₁, r₂) + φ(r₂, r₁).

- **Decay.** Each φ decays exponentially, because r₁₂ ≤ r₁ + r₂.
- **Derivatives.** Away from r₁ = 0, r₂ = 0 and r₁₂ = 0, the first and second derivatives of φ are bounded by a polynomial times the same exponential. Near those sets, the second derivatives of r₁, r₂, e^(−αr₁), e^(−βr₂) and r₁₂ grow at most like 1/r₁, 1/r₂ or 1/r₁₂. Such functions are square-integrable in three dimensions.
- **Domain.** So φ ∈ H²(R⁶) = D(H), and ⟨ψ, Hψ⟩ is defined.
- **Kinetic term.** Green's identity turns the kinetic part into ½∫|∇ψ|², which is the form the code evaluates (`helium/wavefunctions/solver.py`, module docstring). The S8 test `test_kinetic_energy_matches_laplacian_form` checks this form against the Laplacian form.
- **Nonzero.** ⟨ψ|ψ⟩ > 0 is checked exactly, so ψ ≠ 0.

This regularity argument is written in words, not checked by a machine (a judgment). R1c re-examines it.

### 2.5 Every larger charge also binds

Define the scaled trial function ψ_λ(r₁, r₂) = ψ(λr₁, λr₂). Write t, v, w and s for ψ's kinetic, nuclear-attraction (1/r₁ + 1/r₂), repulsion (1/r₁₂) and overlap terms. Under scaling, t/s is multiplied by λ², while v/s and w/s are multiplied by λ.

Set λ = Z/Z\* and write m\* for the margin at Z\*. Then

−Z²/2 − R_Z(ψ_λ) = λ² m\* + λ(λ − 1) w/s.

For λ ≥ 1 this is positive whenever m\* > 0, because w > 0. So a bound state at Z\* gives one at every Z ≥ Z\*.

How this is checked:
- The identity is checked in SymPy (check 3).
- The scaling law is checked in exact arithmetic for the S7–S9 integrals as coded (check 4).
- `tests/test_h0_argument.py` also shows that deliberately wrong versions fail.

### 2.6 No rounding enters the inequality

- **Exact values.** Every matrix element is π² times an exact rational (`helium/wavefunctions/integrals.py`, task S7). The common factor cancels in the quotient.
- **Exact arithmetic.** t, v, w, s, the quotient and the margin are FLINT `fmpq` rationals, so the inequality is decided exactly.
- **Floating point.** It is used only to find ψ. The inequality is then checked exactly for whatever ψ the search returned. A poor search would give a smaller or negative margin, never a false certificate.

**Conclusion.** Z_c ≤ Z\* = 0.911 028 226 < 0.9111.

## 3. The computation (`certify.py`)

**Basis.** `certify.BASIS` has six exponent sets (α, β, Ω). Each set contributes all r₁^a r₂^b r₁₂^c e^(−αr₁−βr₂) with a + b + c ≤ Ω, symmetrized for a singlet. When α = β, only a ≤ b is kept. In total there are N = 355 functions.

| α | β | Ω | Functions | Role |
|---|---|---|---|---|
| 19/20 | 1/2 | 6 | 84 | inner electron, outer at range ~2 |
| 19/20 | 1/5 | 6 | 84 | outer at ~5 |
| 19/20 | 1/12 | 6 | 84 | outer at ~12 |
| 19/20 | 1/30 | 5 | 56 | outer at ~30 (the diffuse tail near threshold) |
| 2 | 2 | 5 | 34 | short-range correlation |
| 5 | 5 | 3 | 13 | very short range |

**Steps.** Each choice is fixed in the script before the run:

1. Build the exact matrices T, V, W and S (task S9, `rayleigh.build_components`).
2. Choose the optimization charge. Start at 0.9111 and iterate Z ← Z_low(ψ(Z)), rounded to 12 decimals. Here ψ(Z) is the basis's lowest eigenvector at Z, found by inverse iteration at 384 bits. Z_low(ψ) is the lower root of s Z² − 2vZ + 2(t + w) = 0 (check 2). This converges to the basis's own critical charge in three steps (0.9111 → 0.911028261 → 0.911028225263). It does not use T-004.
3. Round each coefficient to 40 significant decimal digits, giving exact rationals.
4. Compute t, v, w and s exactly. Z_low of this rational ψ is 0.911 028 225 263 292 6 (evaluated in 384-bit ball arithmetic from the exact t, v, w, s; not needed for the proof).
5. Round Z_low up to 9 decimals to get Z\* = 0.911 028 226. Compute the margin exactly; it is positive.

**Certificate** (`certificate.json`, SHA-256 03f5f825…5ef0cb4b):

- Z\*, the contract value, the six basis sets, the 355 functions [a, b, c, α, β] and the 355 coefficients (exact decimals).
- Decimal summaries: R(Z\*) = −0.414 986 214 464 986 136 685, −Z\*²/2 = −0.414 986 214 284 353 538, t/s = 0.414 986 212 057, v/s = 1.156 217 285 609, w/s = 0.223 374 156 057.
- The SHA-256 of the exact margin.

The file states its own format, so it can be re-checked without this repository's code.

**Runtimes.** GitHub-hosted runner, 2 cores, Python 3.12.16, python-flint 0.9.0:

| Step | Run | Exact matrices | Exact quotient | Total |
|---|---|---|---|---|
| `certify.py` | run 1 | 6.6 s | 0.7 s | 44.9 s (search 37.6 s) |
| `check_certificate.py` | run 1 | 6.6 s | 0.72 s | 7.5 s |
| `check_certificate.py` | run 2 | 13.4 s | 1.3 s | 15.0 s |

In run 2 the test suite was running on the same two cores. The certificate needs no long computation.

### 3.1 How the basis was chosen

Run 1 tried 22 bases in scratch scripts; they are in its transcript, `runs/transcripts/gha-49238844362.md`, steps 14–24. `explore_basis.py` repeats that exploration from the committed code; its output is `explore_basis_output.txt`. Its numbers are floating-point estimates (384 bits), not certificates. Run 2 re-ran it (8 minutes on the shared runner): all 22 rows agree with run 1's transcript to the printed digits, except one last digit of Z_low for a basis that does not bind at 0.9111.

What the exploration showed:
- **One outer length scale is not enough.**
  - One exponent set with Ω = 6 (84 functions) does not bind at 0.9111.
  - With Ω = 8 or 10 (165 or 286 functions) one set binds, but its Z_low stays between 0.91103 and 0.91109.
- **Several outer scales are needed.** Near threshold the outer electron is very diffuse, so the basis needs outer exponents spread over a wide range. Four sets with β from 1/2 to 1/30 give Z_low = 0.911 028 69 (308 functions); five sets from 3/5 to 1/60 give 0.911 028 42 (392 functions).
- **Short-range sets close most of the remaining gap.** Adding (2, 2, 5) and (5, 5, 3) to the four outer sets brings Z_low to 0.911 028 225 3 (355 functions), 1.2 × 10⁻⁹ above T-004's value.
- **Larger bases gain little.** Bases of 390 and 427 functions lower Z_low by at most 4 × 10⁻¹⁰. So the 355-function basis was kept.

The contract needs only Z\* < 0.9111. Even the one-set basis (19/20, 3/10, 8) with 165 functions certifies it: `certify.py --small` gives Z\* = 0.911 037 858, which a test re-runs. With the chosen basis, Z\* lies 7.2 × 10⁻⁵ below the contract value.

## 4. Checks

**Re-check from the stored file.** `check_certificate.py` re-checks the certificate from the stored rationals: Z\* < 9111/10000 with the contract value fixed in code, ⟨ψ|ψ⟩ > 0, the margin > 0, and the margin equal to the stored exact rational. Output: `check_certificate_output.txt`. This run repeated the check and got the same output apart from the timings.

**`tests/test_h0_certificate.py`** (13 tests):
- The stored certificate holds, and its decimal summaries match the exact values.
- The contract value comes from the code, not the file. A file that claims Z\* = 0.9111 fails even if it says the contract is 1.
- Altered certificates fail:
  - Z\* lowered by 2 × 10⁻⁹, below the trial function's own Z_low;
  - the largest coefficient's sign flipped;
  - one coefficient changed by 10⁻⁶;
  - the stored exact margin changed.
- Malformed input is rejected: a negative exponent, a negative or non-integer power, a float coefficient, or a coefficient count that does not match.
- The trial function binds at Z\*, 0.91103, 0.9111 and 1.
- The whole pipeline runs from scratch on the small basis and gives Z\* = 0.911 037 858.

**`argument_checks.py`.** Checks 1–4 of the algebra in section 2; output in `argument_checks_output.txt`. `tests/test_h0_argument.py` (8 tests) includes versions that must fail and do.

**Validation of the integral code** (tasks S7 and S8, `tests/test_integrals.py`, `tests/test_solver.py`, `tests/test_rayleigh.py`):
- The integrals agree with radial quadrature to 10⁻²².
- They agree with a full six-dimensional quadrature that does not use the angular formula.
- The kinetic-energy form agrees with the Laplacian form.
- The helium ground-state energies approach the Aznabaev–Bekbaev–Korobov reference from above (`helium/wavefunctions/convergence.md`).

**Independent recomputation by the RV1 review** (added late in run 2). The review task RV1 (run 4, Claude Fable 5.2, a different model) re-evaluated the 355-function quotient with the reviewer's own exact integral code: `reviews/RV1/G_wavefunctions/r1_independent_check.py`, output `r1_independent_check_output.txt`, findings in `FINDINGS.md` there. Its exact margin equals the stored 650/659-digit rational exactly, in 13 s. Its decimal printout of R(Z\*) and −Z\*²/2 differs from ours in the 17th digit, which is a printing artifact, since the exact margins are equal. This is strong evidence that the S7 integrals are right for every power and exponent the certificate uses. It is not the preregistered blind check: RV1 is a review, not a `checker` task, and changes no claim status. So P-036 stays `derived`, and R1c stays.

**Consistency with the literature** (context, not proof). Z_low and Z\* lie 1.19 × 10⁻⁹ and 1.92 × 10⁻⁹ above the numerical Z_c of T-004. An integral error that lowered the energies could have put them below it; they are not below it.

## 5. Limits and open points

- **Same code.** The certificate was built and re-checked with the same integral code (S7–S9). The RV1 reviewer's own code agrees exactly (section 4), but the preregistered blind check is R1c's job (tagged `checker` and `high`).
- **Cited theorems.** The argument relies on Kato's theorem, the HVZ theorem and the min-max principle as stated in a textbook. They are cited, not re-proved.
- **Regularity in words.** The regularity statement of section 2.4 is argued in words (a judgment).
- **Margin size.** The margin is small in relative terms (4 × 10⁻¹⁰), but it is exact. Its size does not matter for the proof.

## 6. How to re-check

```
python helium/h0/check_certificate.py             # about 10 s: exact re-check from certificate.json
python helium/h0/argument_checks.py               # 2 s: the algebra of section 2
python helium/h0/certify.py --small               # 7 s: the whole pipeline on a 165-function basis
python helium/h0/certify.py                       # 45 s: rebuilds certificate.json (same content, new timings)
python helium/h0/explore_basis.py                 # about 8 minutes: the basis exploration of section 3.1
python -m pytest tests/test_h0_certificate.py tests/test_h0_argument.py
```
