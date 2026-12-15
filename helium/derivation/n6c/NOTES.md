# N6c — blind check of N6's overlap-region results: notes (checker)

Exploratory (DEVIATIONS.md D-010). Run 1: GitHub Actions, claude-opus-5-5, 2026-12-15. Steps 1 (with class CT) and 5 for step 1 are done; steps 2, 3 and 4 are open (section 6).

## 1. What I read, and what I did not

- Read: CLAUDE.md, PREREGISTRATION.md (outline and sections 2 and 6), DEVIATIONS.md, the N6c entry in helium/TASKS.md, CLAIMS.md rows P-054 to P-057 (N1's claims, allowed), the source of arXiv:1007.1440v1, and `helium/wavefunctions/states.py` with `helium/checks/h5/solve_cache.py` (to load the 2³S and 2³P states).
- Seen before my own numbers existed (limit): the last journal entries, which CLAUDE.md requires reading, including N6 run 2's summary (its low-energy correction +0.003 / −0.002, its α⁶ ratios, its result −3.63 / −3.39 ± 0.10, the hydrogen test value (1/3)(5/4 − 2 ln 2)); the task text (−193/165; the shares at 2, 10 and 172 Z² hartree); P-055's remainders −3.6465 and −3.4026 (N1's, reproduced by N1c).
- Not opened: `helium/derivation/n6/`, `tests/test_n6_*.py`, N6's run transcripts, N6's TASKS entry above N6c. Also not opened: N1's, N1c's and N3's code (my own transcription, response and quadrature).
- The N6 claim rows P-058, P-059, P-065, P-066 were read only after my step-1 numbers were committed and pushed (f30e071). Everything in `n6c_ct.py` and part D of `n6c_compare.py` was written after that, so it is an independent code path but not blind.

## 2. Step 1a — the per-excitation function from the printed potential (`n6c_kernel.py`)

Source: J. F. Babb, arXiv:1007.1440v1, LaTeX label `ION-ALL`: V(r) = (e²/π)ƛ_C lim_{μ→0}∫₀^∞dk e^{−μk}k⁴F(k)I(kr), F(k) = Σ_u f_u/[E_u0(E_u0 + E_k)], I(x) = sin 2x (x⁻² − 5x⁻⁴ + 3x⁻⁶) + cos 2x (2x⁻³ − 6x⁻⁵) (defined after label `CP-trig`). Atomic units: ƛ_C = α, E_k = k/α.

- Substituting k = wαt gives, for one excitation (w, f), V_w(R) = (f w³α⁶/π) J(x) hartree with x = wR/c and J(x) = Abel-lim ∫₀^∞dt t⁴I(xt)/(1+t) (SymPy).
- I(y) = (22/15)/y − (92/105)y + … (odd powers only). Its Mellin transform is Ĩ(s) = −4Γ(s−6)(s−3)(s−5)(s²−6s+16) sin(πs/2)/2^s.
- t⁴/(1+t) = t³ − t² + t − t/(1+t) splits J into regularized moments and an absolutely convergent L(x) whose Mellin transform is Ĩ(s)π/sin(π(2−s)). Residues give every expansion.
- **Exact results.** J = (π/2)/x⁴ − (7/6)/x³ + (π/2)/x² + [(22/15)(ln x + ln 2 + γ − 193/165)]/x + J_rem.
  - The α⁴ to α⁶ terms reproduce α²/(Z²R⁴), −(7/(6π))α³/R³ and Z²α⁴/(3R²) with S(−1) = 2/Z², S(0) = 1, S(1) = 2Z²/3.
  - With S(2) = 4Z⁴/3 the α⁷ term is (88Z⁴/(45πR))[ln(2αR) + γ − 193/165 + ln k₀]: **−193/165 reproduced.**
  - J_rem = −2π/3 + x[0.488 915 638 353 − (92/105) ln x] + …; the constant is an R-independent α⁸ energy −(2/3) f w³ α⁶.
  - Far zone: J → (11/4)/x⁵ − (3π/2)/x⁶ + (23/4)/x⁷, i.e. V_w → (11/(4π))αf/(w²R⁵) − (3/2)f/(w³R⁶) + (23/(4π)) f c/(w⁴R⁷). Ĩ(n) = 0 for even n ≥ 8, so the far-zone series has only odd powers after x⁻⁷.
- **Checks.**
  - Ĩ against direct quadrature at s = 1.5 and 2.25: agree to 15 digits.
  - The printed k-integral itself with the Abel factor e^{−μt} (μ = 0.08 to 0.01, extrapolated): 3.8 × 10⁻⁷ (x = 0.5) and 7 × 10⁻⁹ (x = 2) relative, the limit of the extrapolation.
  - The imaginary-frequency form of claim P-054(a): agree to 10⁻³⁸ at x = 0.01 to 3. At x = 30 the agreement is 2 × 10⁻²³, the truncation error of the far-zone series used there.
  - The small-x series against the far-zone series at x = 12, 15, 20: agree to 8 × 10⁻¹⁴, 10⁻¹⁶ and 4 × 10⁻²¹, the truncation error of the divergent far-zone series.
- Caught in my own work: my first far-zone summation stopped at the first exact zero (Ĩ(8) = 0) and kept three terms (a 3 × 10⁻⁴ mismatch at x = 12). Fixed by skipping zero terms; the mismatch went to 8 × 10⁻¹⁴.

## 3. Step 1b — the fold (`n6c_fold.py`)

- **Spectrum** (my own): discrete f_n = 2⁸n⁵(n−1)^{2n−4}/(3(n+1)^{2n+4}) for n ≤ 80, the rest lumped at its mean energy. Continuum df/dw = (16/(3Z²)) e^{−4 arctan(k)/k}/((1 − e^{−2π/k})(w/Z²)⁴), integrated in ln k (trapezoid). Checks: S(−2) … S(2) to ≤ 3.3 × 10⁻¹²; ln(k₀/Ry) = 2.984 128 555 766 against 2.984 128 555 765 (Drake & Swainson 1990).
- **Weights**: W(R), the radial density of ⟨4πδ³(r₁)δ(r₂ − R)⟩, from H3's states (Ω = 8, 10; cached with `helium/checks/h5/solve_cache.py`, 16 s and 75 s). The quadrature gives the exact Q1 and Q3 to 10⁻¹². E_rem = (1/(2Z³))∫W(R)T(R)dR with T(R) = Σ f w³ (α/π) J_rem(wαR), in α⁷m.
- **Hydrogenic test** (frozen 1s(Z = 2) core × charge-1 orbital): 2s −3.033 964, 2p −3.248 143, 3d −1.938 645, as P-055(b) and P-056(b).
- **Remainders beyond α⁷** (estimates; u = twice the Ω 8 → 10 change): **2³S −3.646 486 5 (u = 2.6 × 10⁻⁶), 2³P −3.402 550 0 (u = 1.1 × 10⁻⁵).**
- **Split by core excitation energy** (Gauss–Legendre pieces with exact cuts; they add up to the total to 10⁻¹³). Cumulative shares below 2, 10, 172 Z² hartree: 2³S 2.894%, 12.960%, 49.894%; 2³P 2.935%, 13.065%, 49.939%. Bound states alone: 0.30%.

## 4. Class CT (`n6c_ct.py`; written after reading the claims)

- G at imaginary frequency, G_L = its Coulomb part, G_T = G − G_L. Tr G² − Tr G_L² = (2/R⁶)[e^{−2u}P(u) − 3], with P the polynomial printed in arXiv:1007.1440v1 (label `CP`). The cross term 2 Tr G_L G_T gives b_CT(u) = e^{−u}(2u² + 6u + 6) − 6. Its shares of the u², u⁴, u⁵, u⁶ coefficients are 1, 1/4, 1/11, 1/32: these are P-054(c)'s class fractions (reproduced by N1c from the time orderings), so b_CT is class CT (SymPy).
- **Per excitation** (Mellin, exact): J_CT = (π/2)/x⁴ − (2/3)/x³ + (π/8)/x² + (2/15)[ln x + γ − 23/15]/x − π/48 + …. Far zone: x⁵J_CT → 4 (numerically 3.9953 at x = 2000).
- **Folded** (estimates): 2³S −0.220 625 0, 2³P −0.205 982 2 α⁷m (Ω 8 → 10: 1 × 10⁻⁷ and 3.3 × 10⁻⁷). That is 6.050% and 6.054% of the totals.
- For x ≥ 40 a two-term far zone (4/x⁵ + c₆/x⁶, c₆ fitted at x = 400) is used, good to 9 × 10⁻¹¹ at x = 40.
- **Split of CT by excitation energy** (exact cuts): below 2, 10, 100 Z² hartree 1.63%, 8.12%, 32.58% (2³S) and 1.66%, 8.22%, 32.72% (2³P). Below 10 Z²: −0.017 911 (2³S) and −0.016 931 (2³P) α⁷m.

## 5. Comparison (`n6c_compare.py`, output committed)

- **Agree** (36 of 50 rows):
  - every exact coefficient of P-058(a) and P-066(d);
  - the remainders and their Ω-dependence in P-058(b) and P-066(c);
  - the shares at 10 Z² and (within its precision) the half point at 172 Z²;
  - after the comparison, P-058(d)'s integral ∫x^{−3/2}ρ dx = πĨ(1/2) = −424π^{3/2}/231 = −10.220 654 0 exactly, hence a_c = −848√2π^{3/2}/231;
  - all of class CT in P-066(c): the series, the far zone, the two remainders and the 6.05%; its shares below 2 and 10 Z² hartree.
- **Differ**: P-058(c)'s cumulative shares by core excitation energy are off by up to 0.2 percentage points. Claim against mine (2³S), below w = 1, 2, 5, 50, 300, 1000, 10⁴ Z² hartree: 1.2/1.150, 2.8/2.894, 7.5/7.396, 32.7/32.489, 57.4/57.235, 70.9/70.824, 87.5/87.339%. Half is reached at 173.3 Z² hartree (2³P 172.7), against the claim's 172.
  - The same "2.8%" is quoted in P-059(f).
  - The 2³P−2³S difference at 10 Z² is 0.105 points against "within 0.1%".
  - Class CT's split in P-066(c) shows the same pattern: below 10 Z² hartree −0.017 95 and −0.016 97 against my −0.017 911 and −0.016 931 (0.2% apart, outside the printed digits); 32% below 100 Z² against my 32.58%.
  - My cuts are exact (Gauss–Legendre on each side of each cut, pieces summing to the total to 10⁻¹³), so I trust my shares to many digits. Every total agrees; only partial sums at energy cuts differ. A guess, not checked (I may not read N6's code): the size, 0.09 points at 2 Z², is what a cut placed about 0.025 off in ln k would give, for example a half-step binning offset on a grid with step 0.05.
  - Effect on the result: none. The shares are descriptive. The 2.8% enters P-059(f) only as the size of a budget entry, and 2.89% does not change that entry.

## 5b. Step 2 started (`n6c_quadrupole_kernel.py`; written after reading the claims)

- The outer electron acts as a fluctuating dipole; the core's quadrupole couples to the symmetric part S_ijk of the gradient of the dipole propagator at imaginary frequency. On the z axis, R⁸Σ S_ijk² = e^{−2u}(u⁶ + 6u⁵ + 27u⁴ + 84u³ + 162u² + 180u + 90), exactly P-059(a)'s polynomial (SymPy, from my own G_jk).
- The static (Coulomb) value is 90. With b_Q = e^{−2u}P_Q(u) − 90, ∫₀^∞ b_Q u⁻² du = −273/4 (exact), so the far zone is (91/(16π))αα_q/R⁷ if the prefactor is P-059(a)'s −1/(12πR⁸). The small-u series is −18u² + 3u⁴ − u⁶ + (18/35)u⁷.
- The antisymmetric (curl) part of the gradient, u⁴(1 + u)²e^{−2u}, belongs to the magnetic dipole and is left out, as in P-059(a).
- Not done: the prefactor (the quadrupole coupling convention, or a class-by-class derivation; P-059(a) says it has none either), my own 1s quadrupole response, the expansion coefficients, the remainder and the 2³S and 2³P averages.

## 6. Open (for the next run)

1. **Step 2, quadrupole**: the kernel is done (section 5b). Still needed: fix the prefactor from the coupling convention (static limit −α_q/(2R⁶)); build my own 1s quadrupole response (1s → d oscillator strengths, discrete and continuum, or a Sturmian solution; S_Q sum rules as checks); then the expansion, the first remainder term and the 2³S, 2³P averages with the contact weight.
2. **Step 3, D₃**: derive Σ f w³ = (2/3)⟨|∇₁V|²⟩ in code. Set up the regularized difference (true atom minus contact-weighted model) for 2³S and 2³P from the wave functions. Test it on a hydrogenic 2s orbital against 1s: the exact sum over both spectra, against the closed form. The 2s oscillator strengths are needed; my 1s code is the template.
3. **Step 4, α⁶ by distance**: transcribe labels `52`, `57`, `69` of arXiv:physics/0411168v1 myself. Write my own quadrature of the operators by the distance R of the farther electron, with ratios to N1's model at R = 1, 2, 4, 10. Reproduce Q9, Q19, Q20, Q23 (PYP21 Table 4, arXiv:2103.01037v2).
4. The lead (or the owner) may want to find why the splits by energy differ (section 5); the checker cannot read N6's code.
5. Then update the comparison and the "Checked by" column of P-059 and P-065. Set claims to `reproduced` only where everything in the claim is checked.

## 7. How to rerun

```
python3 helium/checks/h5/solve_cache.py --state 2^3S --omegas 8 10 --cache /tmp/n6c_cache
python3 helium/checks/h5/solve_cache.py --state 2^3P --omegas 8 10 --cache /tmp/n6c_cache
python3 helium/derivation/n6c/n6c_kernel.py                  # about 95 s
python3 helium/derivation/n6c/n6c_fold.py /tmp/n6c_cache     # about 7 s
python3 helium/derivation/n6c/n6c_ct.py /tmp/n6c_cache       # about 35 s
python3 helium/derivation/n6c/n6c_compare.py /tmp/n6c_cache  # about 25 s
```
Tests: `tests/test_n6c_kernel.py` (fast; checks the exact coefficients and the committed JSON files).
