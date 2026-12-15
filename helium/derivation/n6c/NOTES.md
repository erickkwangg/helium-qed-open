# N6c — blind check of N6's overlap-region results: notes (checker)

Exploratory (DEVIATIONS.md D-010). Run 1: GitHub Actions, claude-opus-5-5, 2026-12-15: step 1 (with class CT) and its comparison. Run 2 (same day and model): step 2 with its comparison, step 3's hydrogenic test, step 4's transcription and class T; not blind (section 8a). Run 3 (same day and model): the two-electron D₃, PYP21 Table 4 read by the checker, and step 6; not blind (section 10a). Section 9's open items are done in run 3; what was not checked is listed in section 10e.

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
# run 2
python3 helium/derivation/n6c/n6c_quadrupole.py /tmp/n6c_cache   # about 20 s
python3 helium/derivation/n6c/n6c_compare_q.py                   # about 30 s (reads /tmp/n6c_cache)
python3 helium/derivation/n6c/n6c_lowenergy_test.py              # about 15 s
python3 helium/derivation/n6c/n6c_compare_le.py                  # about 15 s
python3 helium/derivation/n6c/n6c_operators.py                   # about 10 s
python3 helium/derivation/n6c/n6c_alpha6_T.py /tmp/n6c_cache     # about 4 min
python3 helium/derivation/n6c/n6c_compare_T.py                   # instant
```
Tests: `tests/test_n6c_kernel.py`, and from run 2 `tests/test_n6c_quadrupole.py`, `test_n6c_lowenergy.py`, `test_n6c_operators.py`, `test_n6c_alpha6_T.py` (all fast; exact coefficients and the committed JSON files).

## 8. Run 2 (GitHub Actions, claude-opus-5-5, 2026-12-15)

### 8a. What I read, and a breach of the blind rule

- At the start I printed lines 363–453 of helium/TASKS.md to read N6c's entry. That range also holds N6's own entry (its notes for runs 1 to 4), which the task forbids reading. So before any run-2 number existed I had seen N6's quadrupole result (+0.0053, +0.0055; first remainder term (13/15)Z⁴α⁶/R²; far zone 91/(16π); κ = 1/10), its D₃ formula and two-electron values, its class-T and class-CT α⁶ values and ratios, and its α⁶ operator forms (the values not yet checked are deliberately not repeated here).
- So everything in run 2 is an independent code path but **not blind**. Under CLAUDE.md no claim may be set to `reproduced` from this run.
- Read after my numbers were committed and pushed, as the task allows: P-059 (after 8a6bf90), P-065 (after 2f027e4). P-065(e) was then also in view when I wrote `n6c_alpha6_T.py`.
- Also read: the LaTeX source of arXiv:physics/0411168v1 (fw.tex, 2004-11-18; labels `52`, `56`, `57`, `68`, `69`); `helium/wavefunctions/quadrature.py` and `states.py` (Evaluator, frame, contact weights).
- Not opened: `helium/derivation/n6/`, `tests/test_n6_*.py`, N6's transcripts.

### 8b. Step 2, the quadrupole term (`n6c_quadrupole.py`): done

- **Coupling and prefactor.** The core electron couples to the symmetric field gradient through A_ij = (r_ir_j − δ_ij r²/3)/2. For an S state χ = α₂/6, with α₂ Dalgarno's 2^l-pole polarizability (static term −α₂/(2R⁶), exact). The dipole's normalization, with αTr G² replaced by χΣS², gives δE_Q = −(1/(12πR⁸))∫dξ α₂(iξ)ξ⁻²b_Q(ξαR). Two-atom check: 90/(12π) = 15/(2π), the usual dipole–quadrupole dispersion factor.
- **Own 1s quadrupole spectrum.** Discrete g_n = 4096n⁷(n²−4)(n−1)^{2n−6}/(5(n+1)^{2n+6}), exact for n = 3..10 against direct integration. Continuum dg/dw = (4096/5)(1+4k²)e^{−4arctan(k)/k}/((1−e^{−2π/k})(1+k²)⁶), from the n → i/k rule.
  - Moments M(k) = Σgw^k from commutators on the 1s function (exact): 15/Z⁶, 9/Z⁴, 6/Z², 24/5, 28Z²/5, 104Z⁴/5 for k = −2..3.
  - The spectrum reproduces them to ≤ 3 × 10⁻¹². M(−3) = 0.104 492 187 5 for Z = 2 (= 107/(4Z⁸) numerically; not derived).
- **Per excitation** (Mellin, exact): J_Q = −9πx² + (45/4)x³ − (3π/2)x⁴ + (23/10)x⁵ − (π/2)x⁶ + O(x⁷ ln x). Far zone: −(273/4)x + 45π − (1593/8)/x + …. Series and direct quadrature agree to 10⁻⁵³ (x = 0.05 to 8); far zone and quadrature to 10⁻²¹ or better (x = 30 to 120).
- **Folded** (exact, hartree): (27/4)α²/(Z⁴R⁶) − (45/(8π))α³/(Z²R⁵) + (3/5)α⁴/R⁴ − (161/(150π))Z²α⁵/R³. The quadrupole term has no logarithm at α⁷.
  - **First term of the remainder beyond α⁷: +(13/15)Z⁴α⁶/R²** (from M(3)).
  - Far zone: −α_q/(2R⁶) + (91/(16π))αα_q/R⁷ − (15/4)M(−3)/R⁸ + …, α_q = 15/Z⁶.
- **Checks of the whole term.** A direct ξ-quadrature with the spectrum:
  - against the three-term far zone at R = 2000 and 20 000 a.u.: 1.2 × 10⁻⁵ and 1.2 × 10⁻⁹, the size of the next term;
  - against the α⁴–α⁸ terms at R = 0.05 and 0.2: 10⁻¹¹. This does not resolve the remainder there.
- **Remainder per unit outer density**, over its first term: 0.84, 0.71, 0.63, 0.55, 0.46, 0.33 at R = 0.1, 0.5, 1, 2, 4, 10 a.u.
- **Averages with the contact weight** (estimates): **2³S +0.005 271 7, 2³P +0.005 524 6 α⁷m**.
  - Ω 8 → 10 changes 5 × 10⁻⁹ and 8 × 10⁻⁸; doubling the steps changes 10⁻¹⁷.
  - First term alone: +0.0102 and +0.0103.
  - From core excitations below 10 Z² hartree: +0.0039 and +0.0041, i.e. 75%. Unlike the dipole remainder, the quadrupole remainder comes mostly from low excitations, where the contact-weight form is weakest. The term is small (0.005), so this is noted, not sized.
  - Hydrogenic test (frozen 1s(Z = 2) core times a charge-1 orbital): 2s +0.018 260, 2p +0.004 360.

### 8c. Comparison with P-059 (`n6c_compare_q.py`): 32 of 33 rows agree

- **Agree:**
  - the formula and its prefactor; S_Q(−2..3) and ∫α_q dξ = 9π/2;
  - all five expansion terms, −52π/5, and the far-zone coefficients 91/(16π) and −15/4;
  - the remainder per unit density at r₂ = 1, 2, 3, 4, 6, 10 a.u. (mine 0.064 24, 0.013 90, 0.005 58, 0.002 89, 0.001 13, 0.000 34), and its ratio to my dipole remainder (−0.81%, −0.018%);
  - the averages +0.0053 and +0.0055; hydrogenic 2p;
  - the quadrupole's α⁵ share −15/8 in P-059(e). The rest of (e), the diamagnetic −5/24 and the dipole operator's 55κ/6, is arithmetic only; I did not derive those two terms.
- **Differs:** the hydrogenic 2s test value. The claim has +0.0186, I get +0.018 26.
  - 70% of the 2s value comes from R < 0.5 a.u. (22% from R < 0.1). For 2³S and 2³P that region carries 0.4% and 3.4%: in the triplet, when one electron is at the nucleus the other is kept out of the core.
  - So the difference cannot reach the 2³S and 2³P numbers.
  - A guess, not checked (I may not read N6's code): a different treatment of R < 0.1. Replacing my remainder by its first term below R = 0.1 gives +0.018 76.
- **Not checked:** P-059(e)'s −5/24 and κ; the octupole; a class-by-class (T, SS, CT) derivation of the quadrupole formula (neither N6 nor I have one); the budget in (f).

### 8d. Step 3, part: the exact hydrogenic test (`n6c_lowenergy_test.py`)

- **Own 2s spectrum.** |⟨np|r|2s⟩|² = 2¹⁷n⁷(n²−1)(n−2)^{2n−6}/(n+2)^{2n+6}, exact for n = 3..8. Continuum by the same n → i/k rule, with ((n−2)/(n+2))^{2n} → e^{−4arctan(2k)/k}/(1−e^{−2π/k}).
  - Sum rules S(0) = 1, S(−1) = 10 (= (2/3)(42 − 27), without the zero-energy 2p), S(1) = S(2) = 1/6: all to ≤ 10⁻¹³.
- **D₃(2s vs 1s)** = Σ_2s fw³ − (1/8)Σ_1s fw³. From the two spectra, with the divergent tails cancelled per unit w (no extrapolation): −0.045 431 453 706 630 19. The closed form (1/3)(5/4 − 2 ln 2) is −0.045 431 453 706 630 21.
- Caught in my own work: my first 2s continuum prefactor was 2¹⁴/3 instead of 2¹⁵/3. The S(0) sum rule caught it (0.824 instead of 1) before any comparison.
- **Comparison with P-065(a) and (c)** (`n6c_compare_le.py`): 6 of 6 rows agree.
  - P-065 states 8 times my D₃ (per unit 1s contact density): −0.363 451 629 653.
  - Its partial sums at w = 10³ and 10⁷ (−0.3318, −0.3631) and the 1s sum alone at 10⁷ (7552) agree.
- Not done: the two-electron D₃ for 2³S and 2³P (P-065(b) and (d)).

### 8e. Step 4, started (`n6c_operators.py`, `n6c_alpha6_T.py`)

- **Transcription** (in the docstring of `n6c_operators.py`): labels `52`, `56`, `57`, `68`, `69` of fw.tex. Label `57` prints e²/(2m²) in front of 𝒜², while the coupling in `56` is (e²/(2m))A²; with m = 1 it makes no difference.
- **Exact (SymPy).** (δ + r̂r̂)² = δ + 3r̂r̂; both kernels are divergence-free; K·r/r³ = −2r/r².
  - Frozen 1s core with the other electron far away:
    - class T (core current): Z²/(4R²) + 1/(5R⁴) + …;
    - first term of δH_A: nuclear×pair piece Z²/(12R²) + 1/(40R⁴) + …; nuclear×nuclear 0 to the orders computed; nuclear(outer)×pair +Z/(4R³); pair×pair −1/(4R³).
  - The 1/R² limits add to Z²/(3R²), the α⁶ term of my run-1 kernel, split 3/4 : 1/4 as in `n6c_ct.py`.
  - For this unpolarized core the first term keeps a 1/R³ tail, (Z − 1)/(4R³). P-066 says it cancels with the real wave functions (zero mean force on the core electron); I have not checked that.
- **Class T by distance** (`n6c_alpha6_T.py`; my own quadrature with the farther electron's distance as outer variable, on H3's wave-function evaluator):
  - norm to 10⁻¹⁵; 12 → 16 nodes per piece changes ≤ 4 × 10⁻¹⁰.
  - ⟨O_T⟩, nearer + farther current: 2³S 0.109 884 + 0.015 377, 2³P 0.106 774 + 0.022 241. Model ⟨4πδ³(r₁)/r₂²⟩/(8Z): 0.100 933 and 0.102 173.
  - ⟨p₁r₁₂⁻²p₁⟩: 0.243 753 6 and 0.279 230 5 (Ω = 8), 0.279 229 9 (Ω = 10).
  - Nearer current over model at R = 1, 1.5, 2, 3, 4, 6, 10 a.u.: 2³S 1.3761, 1.1863, 1.0916, 1.0288, 1.0133, 1.0054, 1.0019; 2³P 1.0935, 1.0380, 1.0263, 1.0168, 1.0109, 1.0053, 1.0019.
  - The large-distance part matches the contact-weight model.
  - Caught in my own work: the first version had no breakpoints where r₁ → R and r₁₂ → 0. There the 1/r₁₂² kernel makes the integral logarithmic, and ⟨p₁r₁₂⁻²p₁⟩ came out 7 × 10⁻⁵ low (0.243 737). Geometric breaks fixed it. That was found after reading P-065(e), whose value I was aiming at.
- **Comparison with P-065(e)** (`n6c_compare_T.py`): 24 of 26 rows agree. Two marginal differences, both 2³P:
  - ⟨p₁r₁₂⁻²p₁⟩ at Ω = 8 against PYP21's 0.279 229 as P-065 quotes it: 1.5 × 10⁻⁶ apart at a tolerance of 1.5 × 10⁻⁶. At Ω = 10 it agrees (8.7 × 10⁻⁷). I added that row after seeing the first.
  - The ratio at R = 1: mine 1.093 47, printed 1.094, which is 3 × 10⁻⁵ below the rounding edge.
  - Neither matters for the result.

### 8f. Addendum: the first term of δH_A by distance (`n6c_alpha6_A.py`, `n6c_compare_A.py`)

- Same rule as `n6c_alpha6_T.py`; the operator is multiplicative, so only |Ψ|² is needed. Pieces (α⁴ hartree, Ω = 8):
  - 2³S: nuclear×pair +0.038 203 (nearer) and +0.016 432 (farther), nuclear×nuclear −0.013 541, pair×pair −0.009 715; whole **+0.031 378**.
  - 2³P: +0.053 226, +0.022 147, −0.045 191, −0.011 982; whole **+0.018 200**.
  - Ω 8 → 10 changes ≤ 4 × 10⁻⁷.
- The pieces give Q19, Q20, Q9 = 0.054 634 9, 0.027 082 4, 0.038 861 5 (2³S) and 0.075 372 7, 0.090 381 0, 0.047 927 1 (2³P). I have not read PYP21's table myself.
- Whole term over the model W(R)/(24ZR²) at R = 1, 1.5, 2, 3, 4, 6, 10 a.u.:
  - 2³S 0.6970, 0.8767, 0.9472, 0.9782, 0.9820, 0.9883, 0.9955;
  - 2³P −0.1954, 0.2372, 0.5621, 0.8599, 0.9489, 0.9872, 0.9964.
  - **The large-distance part matches N1's class-CT term.**
- Comparison with P-066(b) and P-065(g): 28 of 28 rows agree.
- So section 9's item 2 is done, apart from reading PYP21 Table 4 myself.

## 9. Open (for the next run), replacing section 6 items 1–3 and 5

1. **Step 3, two-electron D₃** for 2³S and 2³P. First derive in code which sum rule the two-electron atom needs. P-065(b) uses each electron's own dipole: Σ_a⟨|∇_aV|²⟩, which brings in the e–e force terms 2⟨r₁₂⁻⁴⟩ − 4Z⟨r̂₁·r̂₁₂/(r₁²r₁₂²)⟩; the total dipole would cancel them.
   - Then: the one-electron density n(r) near r = 0 (cusp) with the regularized ∫(n − n(0)e^{−2Zr})/r²; ⟨r₁₂⁻⁴⟩; the force cross term. `n6c_alpha6_T.py`'s gradients and rule can be reused.
   - Commit the numbers first, then compare with P-065(d) (its target values are deliberately not copied here).
2. **Step 4, the first term of δH_A by distance**, with the same rule: the Q19, Q20 and Q9 pieces and their ratios to the model Z²/(12R²) at R = 1, 2, 4, 10.
   - Commit the numbers first, then compare with P-066 (target values deliberately not copied here).
   - Read PYP21 Table 4 (arXiv:2103.01037v2) myself for Q9, Q19, Q20 and Q23. So far I compared Q23 only with the values P-065(e) quotes.
3. Then the "Checked by" cells of P-065 and P-066. Status stays `derived`: run 2 was not blind, and a later run of this task should keep that in mind (a fresh, blind checker would be needed for `reproduced`).
4. For the owner or the lead: the P-058(c) share mismatch (section 5) and P-059(d)'s hydrogenic 2s value (section 8c).

# run 3

## 10. Run 3 (GitHub Actions, claude-opus-5-5, 2026-12-15)

### 10a. What I read, and a second breach of the blind rule

- At the start I printed JOURNAL.md from N6 run 1's entry onward, to read the last entries as CLAUDE.md requires. That range holds N6's own journal entries (runs 1 and 2 and their addenda), which the blind rule forbids. They quote N6's leading-order low-excitation values for 2³S and 2³P to one digit. So run 3, like run 2, is an independent code path but **not blind**; no claim can become `reproduced` from it. A next checker should print only the entries after N6's (from the owner's entry of 17:15 UTC on).
- TASKS.md: only the N6c entry (lines 408–475), not N6's.
- PYP21's LaTeX source (arXiv:2103.01037v2, hea7lamb_v2.tex, Table 4, label `oprsQ1`): transcribed before I opened `helium/targets/reference_values.yaml`.
- P-065's claim text: only after the D₃ numbers were pushed (0feb8ba). P-066(f): after the comparison.
- Not opened: `helium/derivation/n6/`, `tests/test_n6_*.py`, N6's transcripts.

### 10b. Step 3, the two-electron D₃ (`n6c_lowenergy_D3.py`): done

- **Which sum rule.** Per excitation the remainder starts with −(2/3)αfw³ α⁷m (section 2). In the true atom the photon exchanged with the outer electron couples, at the core's end, to the dipole r_a of the electron in the core. The intermediate states are the atom's own. So f_n^(a) = (2/3)w_n|⟨n|r_a|0⟩|². SymPy: [H,[H,x_a]] = ∂V/∂x_a for the two-electron H with a generic ψ. Closure (with ⟨∇_aV⟩ = 0 for an eigenstate) then gives Σ_n f^(a)w³ = (2/3)⟨|∇_aV|²⟩, which includes the e–e force. This is "variant A". The total dipole r₁ + r₂ (variant B) cancels the e–e force (SymPy) and is reported for comparison only. The choice of A rests on which operator the photon couples to; it is my judgment, not derived from the diagrams.
- **Regularization.** D₃ = (4/3)Z²·4π∫[n̄(r) − n̄(0)e^{−2Zr}]r⁻²dr + (2/3)[2⟨r₁₂⁻⁴⟩ − 2Z⟨c₁/(r₁²r₁₂²) + c₂/(r₂²r₁₂²)⟩], with n̄ the density per electron. On the hydrogenic test the same r-space subtraction gives (1/3)(5/4 − 2 ln 2) exactly (SymPy, Frullani split), equal to run 2's sum over the two exact spectra. So subtracting in r and subtracting in w agree.
- **Cusp.** The variational density has n′(0) = −2Z′n̄(0) with Z′ ≠ Z: relative cusp error +1.3 × 10⁻⁶ and −2 × 10⁻⁸ (2³S, Ω = 8, 10), +8.4 × 10⁻⁶ and +2.1 × 10⁻⁶ (2³P). That leaves a κ/r term, i.e. a log divergence that the exact state does not have. I remove it (subtract κre^{−2Zr}/r²) and report the Ω dependence.
- **Results** (estimates; Ω = 10; NQ 12 → 16 changes ≤ 3 × 10⁻⁸ in D₃; Ω 8 → 10 in brackets):

| | 2³S | 2³P |
|---|---|---|
| 4π∫(n̄ − n̄(0)e^{−2Zr})/r² dr | −0.125 857 | +0.082 256 |
| ⟨r₁₂⁻⁴⟩ (PYP21 Q10) | 0.026 567 | 0.043 348 |
| ⟨c₁/(r₁²r₁₂²) + c₂/(r₂²r₁₂²)⟩ | 0.022 662 | 0.060 567 |
| D₃, variant A | −0.696 250 | +0.334 986 |
| **ΔE = −(2/3)αD₃ (α⁷m)** | **+0.003 387 (2.3 × 10⁻⁶)** | **−0.001 630 (1.0 × 10⁻⁵)** |
| nuclear part alone | +0.003 266 | −0.002 134 |
| variant B (total dipole) | +0.003 416 | −0.001 294 |

- Checks: norm to 10⁻¹⁵; virial ⟨V⟩ = 2E to 10⁻¹⁰; Q1, Q8, Q10, Q11 against PYP21 (section 10c).
- Caught in my own work, before any comparison: (1) a second-order difference for n′(0) at h = 10⁻³ was off by 3 × 10⁻⁵, as large as the cusp error, and left a stray 1/r term; now third order at h = 2 × 10⁻⁴. (2) The r₁₂-interval width was formed as a difference, (r + r₂) − |r − r₂|, which loses 10⁻¹⁶r₂/r: 10⁻¹⁰ at r = 10⁻⁶. The r⁻² weight turned that into an NQ-dependent 2 × 10⁻⁴ in the 2³S integral. (3) The same kind of loss in the P-state density, through the frame's z component; now the scalar form (1/3)[r₁²F² − 2(r₁·r₂)FG + r₂²G²]. The NQ 12 → 16 check found all three.
- Not included: the 2³P → 2³S (downward) term (fw³ ~ 10⁻⁵; its retardation function is the resonant one); orders beyond the leading one in wr/c; the scaling to the full effect.

### 10c. PYP21 Table 4 read by the checker (`n6c_pyp21_table4.json`, `n6c_compare_pyp21.py`)

- Rows Q1, Q8, Q9, Q10, Q11, Q19, Q20, Q23, both states. **16 of 16 agree** with the project's transcription (`helium/targets/reference_values.yaml`, string match).
- **16 of 16 agree with my own values**, within half a unit of the last printed digit plus my Ω 8 → 10 change: Q9, Q19, Q20 from run 2's δH_A pieces; Q23 from run 2's class T; Q8, Q10, Q11 from this run's quadrature; Q1 from H3's exact contact moment. The tightest is Q9 (2³S): 0.038 861 486 against 0.038 861 (4.9 × 10⁻⁷ at a tolerance of 5.0 × 10⁻⁷).

### 10d. Comparison with P-065(b), (d) (`n6c_compare_D3.py`): 10 of 15 rows agree

- **Agree:**
  - the formula of (b) and ΔE = −(2/3)αD₃ (my variant A);
  - all 2³S values: n(0) 2.640 710, core term −1.0068, e–e terms −0.0375, D₃ −0.6962, ΔE +0.003 39;
  - for 2³P: n(0) and the e–e terms (−0.1556); ΔE within the claim's own Ω 8 → 10 change (8.5 × 10⁻⁵).
- **Differ:**
  - the 2³P core term (+0.6581 against +0.6483), D₃ (+0.3350 against +0.3285) and ΔE at the printed digits (−0.001 630 against −0.001 60);
  - the Ω 8 → 10 changes of ΔE: mine +2.3 × 10⁻⁶ and +1.0 × 10⁻⁵, the claim's −1.8 × 10⁻⁵ and −8.5 × 10⁻⁵.
- **Likely cause** (a guess about N6's code, which I may not read, but tested on numbers): the cusp-error log term kept, not removed. With an effective log factor S fitted to the 2³P core term (S = 9.21, a cutoff near 1.4 × 10⁻⁵ a.u.), the same model predicts:
  - the 2³S core term: −1.006 76 (claim −1.0068);
  - both Ω changes: −1.82 × 10⁻⁵ and −8.57 × 10⁻⁵ (claim −1.8 × 10⁻⁵ and −8.5 × 10⁻⁵);
  - the 2³P ΔE: −0.001 598 (claim −0.001 60).
  So the claim's Ω dependence is mostly this artifact. With the term removed, my values move by only 2 × 10⁻⁶ and 10⁻⁵ from Ω = 8 to 10.
- Effect: 3 × 10⁻⁵ α⁷m, against the budget's low-excitation entry of 0.004 and the result's ±0.10. None.
- Not checked: the region split of the 2³S core term; (c)'s 2s stress-test ratios and the scaling to +0.0012 … +0.0020 and −0.0006 … −0.0010 (judgment); the cross term of the two electrons' currents (+0.000 03, +0.000 34); "two-electron form of class T"; CT's 1/32 with the same operator.

### 10e. Step 6: does anything contradict N6's result or its budget?

- **No.** Over runs 1 to 3 the checker found the following:
  - every total that enters P-066(f) agrees: −3.6465 and −3.4026 (step 1), the quadrupole +0.0053 and +0.0055 (step 2), the low-excitation leading order +0.0034 and −0.0016 (step 3);
  - the α⁶ classes T and CT match N1's potential at large distance (step 4).
- The differences found are all descriptive or below 10⁻⁴ α⁷m:
  - the shares by excitation energy (P-058(c), P-066(c));
  - the hydrogenic 2s test value (P-059(d));
  - two last-digit 2³P items (P-065(e));
  - the 2³P D₃ and its Ω dependence (this run).
- Not checked by the checker: P-059(e)'s −5/24 and κ = 1/10; the octupole; the three other terms of δH_A; the two 0.03 budget entries (sized, not computed, by N6 itself); the scaling judgment in P-065(d).

### 10f. Rerun

```
python3 helium/derivation/n6c/n6c_lowenergy_D3.py /tmp/n6c_cache   # about 6 min
python3 helium/derivation/n6c/n6c_compare_pyp21.py                 # instant
python3 helium/derivation/n6c/n6c_compare_D3.py                    # instant
```
Test: `tests/test_n6c_lowenergy_D3.py` (5 tests, 2 s).
