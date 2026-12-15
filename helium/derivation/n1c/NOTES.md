# N1c — blind check of the complete retardation potential and its averages (checker)

Exploratory (DEVIATIONS.md D-007). Task N1c in helium/TASKS.md, run 2026-12-15 by Claude Opus 5.5
(max effort) in GitHub Actions. Role: checker.

## 1. What I read, and what I did not

- Read, as CLAUDE.md requires: the last JOURNAL.md entries, helium/TASKS.md (N1c's entry and the
  retardation-lead header; not N1's entry), CLAIMS.md. The journal's N1 entries quote N1's headline
  numbers (−3.65 and −3.40 α⁷m, −0.866 α⁷m and −0.118 MHz for 3D), and the claim statements P-054 to
  P-057, which the task allows, print many more (for example T(0.0823)). So this check is blind to
  N1's code, notes and output files, not to its headline numbers.
- Also read (allowed by the task): the printed potential, arXiv:1007.1440v1 eq. `ION-ALL` and I(x)
  (LaTeX source fetched from arXiv), RV1 FINDINGS.md section 3.1, helium/wavefunctions/states.py, and
  claim P-051 (N3) for its printed class-T values.
- Not read: helium/derivation/n1/, tests/test_n1_*.py, N1's TASKS.md entry, helium/derivation/n3/,
  reviews/RV2/ code. The comparison script takes its reference numbers only from the claim texts.
- The project's 2³S and 2³P eigenvectors were regenerated with helium/checks/h5/solve_cache.py
  (H3's solver; Ω = 6, 8, 10), not taken from N1.

## 2. Code path (independent of N1 and N3)

- **Derivation** (`n1c_derivation.py`, part 1): time-ordered perturbation theory walked by code
  for the three classes T, SS and CT, the photon sums, and the Wick rotation done class by class.
  The result is an exact identity of integrands: T + SS + CT = −(1/(πR⁶))∫dξ α(iξ) ξ⁻²[e^{−2u}P(u) − 3],
  and the printed `ION-ALL`, rotated to imaginary k, gives the same integrand. See that script's
  output for each step and the numerical checks.
- **1s response** (`n1c_numerics.py`): from the exact hydrogen oscillator strengths (discrete
  1s→np and the continuum density), not from a closed form. Sum rules S(0), S(−1), S(−2), S(−3),
  S(1), S(2) come out exact to ≤ 6 × 10⁻⁴⁶; the 1s Bethe logarithm from the same strengths is
  ln k₀ = 2.984 128 555 765 497 6 (Rydberg units); the ξ^{−9/2} coefficient of α(iξ) tends to 8/3.
- **T(s)**: a trapezoid rule in ln η on a fixed grid (850 nodes), at 50 digits; class T (RV1's
  mechanism) from E_T = (1/(3πc⁴R²))∫dξ [1 − ξ²α(iξ)] K_T(ξR/c), K_T = 2e^{−2y} + (3/y² −
  e^{−y}(1 + 3/y + 3/y²))², which follows from the class split in part 1.
- **Averages**: T is evaluated at every radial node (no interpolation in s). The α⁷ truncation of
  the correlated states is computed exactly from states.py's Q₃ and Q₅₂.

## 3. Two slips in my own code, caught by the checks

- mpmath's default `nsum` (Richardson/Shanks) lost 4.7 × 10⁻¹⁰ of the TRK sum in the n > 200 tail
  of the discrete oscillator strengths. Euler–Maclaurin (`method="e"`, which agrees with `sumem`)
  fixes it; the sum rules then hold to 10⁻⁴⁶.
- The total's integrand is flat in η at small η, so cutting the ln η grid at η = e⁻⁴⁵ dropped
  (27π/8)η_lo/s³ from T(s): 0.3 at s = 10⁻⁶, 3 × 10⁻¹³ at s = 0.01. The omitted nodes are now added
  in closed form (a geometric series); two grids and two response variants then agree to ≤ 10⁻³⁶.
  The first full run had this error; its numbers were discarded before anything was compared.

## 4. Results

See n1c_numerics_output.txt, n1c_split_output.txt and n1c_compare_output.txt (filled in below
after the runs).
