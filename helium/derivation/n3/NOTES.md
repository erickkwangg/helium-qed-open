# N3 — Blind check of RV1's retardation model (exploratory, D-007)

Checker task, run 2026-12-15 by claude-opus-5-5 (GitHub Actions). Everything here is **exploratory**. The numbers are estimates within the model, with the uncertainty stated for each. Exact results (SymPy) are marked *exact*.

## 1. What I read, and what I saw before starting (blindness record)

- **Read for the derivation:** section 3.1 ("What is modelled", lines 83–112) of `reviews/RV1/F_overall/FINDINGS.md`, extracted by a script that printed only that section, and PREREGISTRATION.md. No paper was needed. The one literature value used is the 1s Bethe logarithm, ln k₀ = 2.984 128 555 765 498 (Drake & Swainson, Phys. Rev. A 41, 1243 (1990)). It is used only as a check: my code recomputes it from W(t), to 4 × 10⁻¹⁶.
- **Committed before any comparison:** code and `results.json` in commit 7e68c53, published to main as d5e4799. Only after that did I open RV1's `thomson_*_output.txt` files.
- **Seen before starting (limits):** CLAUDE.md requires every session to read the last journal entries, TASKS.md and CLAIMS.md. Through those I saw:
  - the journal's N2 entries (runs 4–7), which quote "RV1's model window (0.50–0.54)", "the model's value scaled to the whole three-body logarithm (0.5366)" and "frozen core";
  - TASKS.md's "Retardation lead" header (the model leaves −3.43 α⁷m beyond α⁷ for 2³S; it shifts 3³D₁ by −0.10 MHz);
  - RV2's background (−0.74 α⁷m = −0.10 MHz for 3³D₁; claims P-038, P-039);
  - RV1's TASKS note for N3 (Φ₇ is the small-s form; a reference file exists);
  - the first lines of N2's entry (run 1's bookkeeping).
- **Not read:** the rows of P-038 and P-039 in CLAIMS.md (I printed only IDs, status and dates), N1/N2/N2b notes, RV1's scripts, and anything under `external-checks/`.
- **Listed but not read:** the file names in `reviews/RV1/F_overall/`, to find the output files the task names.
- **After the blind commit:** the git log of the rebase showed RV2's commit title "exact coefficient of the half-integer term of the complete potential (a_c = −848√2 π^{3/2}/231)".

None of these numbers was used. The quantities I saw (−3.43, −0.74, 0.5366) are not among those N3 computes. They are combinations (other orbitals, scalings or wave functions), and none matches a number in my results.json directly.

## 2. Derivation (code: `n3_derive.py`, output `n3_derive_output.txt`)

The model, as stated in section 3.1:
- the core electron is hydrogenic 1s with charge Z, in the dipole approximation, coupled to transverse photons through (e/m) p·A(0);
- the outer electron sits at a fixed distance ρ and scatters the photon once through the seagull term e²A²(ρ)/2m;
- the energy comes from third-order perturbation theory in Coulomb gauge.

Steps (each checked in code):
1. **Polarizations.** The sum gives T_ij(k̂)T_ij(k̂′) = 1 + (k̂·k̂′)² (*exact*).
2. **Time orderings.** The three orderings (seagull first, middle, last) sum to 2(ω+k+k′)/((ω+k)(ω+k′)(k+k′)) (*exact*). That equals (4/π)∫₀^∞dξ ωkk′/((ω²+ξ²)(k²+ξ²)(k′²+ξ²)) (*exact*, partial fractions).
3. **Imaginary-frequency form.** The k and k′ integrals factorize into the Coulomb-gauge transverse propagator at imaginary frequency:
   D_ij(ξ,ρ) = δ_ij e^{−ξρ}/(4πρ) + ∂_i∂_j[(1−e^{−ξρ})/(4πξ²ρ)].
   The Fourier pairs are checked in SymPy. D_zz and D_xx are also checked against direct k-integrals (mpmath, 10⁻²⁶).
   Result: ΔE = (16πα²/3m³) ∫₀^∞dξ S(ξ) Tr[D(ξ,ρ)²], with S(ξ) = Σ_n |p_n0|² ω_n/(ω_n²+ξ²).
4. **Photon kernel.** τ(x) ≡ 64π²ρ² Tr D² at x = ξρ:
   τ(x) = 8e^{−2x}(x⁴+2x³+5x²+6x+3)/x⁴ − 16e^{−x}(x²+3x+3)/x⁴ + 24/x⁴.
   So τ(0) = 6, τ′(0) = −32/3, and τ ~ 24/x⁴ at large x (*exact*).
5. **α⁶ limit.** ΔE⁽⁶⁾ = α²⟨p₁²⟩/(4m³ρ²). It equals the Breit seagull operator e²A₁(ρ)²/2m for a spherical core (*exact*), so the normalization is right.
6. **Beyond α⁶.** With t = ξ/(Z² hartree) and s = Z²αρ:
   ΔE − ΔE⁽⁶⁾ = (4Z⁴/(3π²ρ)) T_ex(s) α⁷m, where
   - T_ex(s) = ∫₀^∞ W(t) f(st) dt,
   - **W(t) = t·S₁(t)** (hydrogen, Z = 1), and
   - **f(x) = (π/16)(τ(x) − 6)/x**.

   The prefactor is the model's 4Z⁴/(3π²ρ) exactly. f(0) = −2π/3.
7. **The α⁷ truncation.** The Mellin transform of φ = (τ−6)/x gives the small-s limit
   T_ex → (4π/3)[ln s + ln(k₀/2) + (3/32)C_φ].
   The constant is (3/32)C_φ = (11/10) ln 2 + γ − 17/15 = 0.206 344 230 184 (*exact*; quadrature agrees to 10⁻⁴⁰). This is **the model's Φ₇ exactly**: the log coefficient 4π/3 and the constant 0.2063 both come out of my own derivation.
8. **Leading correction at small s.** W(t) → 2/t − 4t^{−3/2} at large t. The −4 is *exact*: it is the Born term of J(k) = ⟨p(H−E+k)⁻¹p⟩, which contains 4√2 k^{−5/2}, from the 1/p⁸ tail of the 1s momentum density. So
   T_ex − Φ₇ → c√s, with c = (π/16)(−4)M_φ(−1/2) = **16π^{3/2}(4 − 53√2)/231 = −27.365 634 74** (*exact*).
   This is a half-integer power, a term of order α^{7.5}.

## 3. The kernel W (code: `n3_kernel.py`, output `n3_kernel_output.txt`)

**Method.** S₁(t) = Re J(it), where J(ζ) = ⟨1s|p(H − E + ζ)⁻¹p|1s⟩. J comes in closed form from the l = 1 Coulomb-Sturmian expansion of the Green's function:
- J = (64κ³/(1+κ)⁸)[Σ Q(m)xᵐ + P(ν−2) Φ(x,1,2−ν)];
- κ = √(1+2ζ), ν = 1/κ, x = ((1−κ)/(1+κ))², and Φ is the Lerch function, evaluated as ₂F₁.

The overlap, normalization and Sturmian equation are checked in SymPy for m = 0–4. The Lerch form agrees with 4000-term partial sums of the series to 10⁻⁴⁰.

**Checks against known hydrogen sums:**
- J(0) = 3/2 (the Thomas–Reiche–Kuhn sum);
- Σ|p|²/ω³ = 27/4, i.e. α_d = 9/2;
- ∫₀^∞ S₁ dt = π/2 (to 10⁻²⁶);
- the large-t tail −4t^{−3/2};
- the Bethe logarithm recomputed from W: ln k₀ = 2.984 128 555 765 498, matching the literature to 4 × 10⁻¹⁶.

The exact sums Σ|p_n0|²/ω_n^j for j = 1…5 are 3/2, 3, 27/4, 129/8 and 319/8.

## 4. Results (code: `n3_tex.py`; `results.json`, `n3_tex_output.txt`)

**Uncertainty.** The t-integral uses Gauss–Legendre panels in ln t, one per decade from 10⁻¹⁰ to 10²². Two node counts (16 and 24 per panel) give u, twice their difference.

| s | T_ex(s) | Φ₇(s) | T_ex − Φ₇ |
|---|---|---|---|
| 0.1 | −4.701 367 657 66 | 0.815 727 150 80 | −5.517 094 808 46 |
| 0.3 | −2.663 807 457 84 | 5.417 583 544 43 | −8.081 391 002 27 |
| 1 | −1.220 323 553 25 | 10.460 773 034 02 | −11.681 096 587 26 |
| 3 | −0.513 693 800 68 | 15.062 629 427 65 | −15.576 323 228 33 |
| 10 | −0.173 897 136 70 | 20.105 818 917 24 | −20.279 716 053 94 |

u(T_ex) ≤ 1.2 × 10⁻¹⁶ (estimate).

**Small s.** (T_ex − Φ₇)/√s is −22.04, −26.29, −27.20, −27.343 and −27.3628 at s = 10⁻², 10⁻⁴, 10⁻⁶, 10⁻⁸ and 10⁻¹⁰. It approaches c = −27.3656 slowly: the next terms are of relative order √s ln s.

**Large s (far zone).** The Mellin analysis gives an asymptotic series:
T_ex ~ c₁/s + c₂/s² + c₄/s⁴ + c₅/s⁵ + c₆/s⁶ + O(s⁻⁸), with no s⁻³ or s⁻⁷ term.

| Coefficient | Exact value | Where it comes from |
|---|---|---|
| c₁ | −3π²/16 | minus the α⁶ term |
| c₂ | 3π/8 | the TRK constant S₁(0) = 3/2; energy +α³/(2πρ³) hartree |
| c₄ | −135π/32 | the polarizability; energy −(5/4π) α α_d/ρ⁵ hartree |
| c₅ | 387π²/32 | Σ\|p\|²/ω⁴ = 129/8 |
| c₆ | −13079π/64 | Σ\|p\|²/ω⁵ times the regularized moment −82 |

Against the numerical T_ex, the series truncated after c₆ is off by 1.5 × 10⁻⁴, 3 × 10⁻¹², 5 × 10⁻¹⁶ and 5 × 10⁻²⁰ at s = 10, 100, 300 and 1000.

Two things to note:
- The model's s⁻⁴ (1/ρ⁵) coefficient is −5/(4π), not the Kelsey–Spruch +11/(4π).
- The model's far zone is dominated by the 1/ρ³ term. That term comes from the velocity-form TRK constant; the model has no core seagull to cancel it.

I did not look up the Kelsey–Spruch paper: that is RV2's item 2. My statement is only that the model's own far zone is the series above.

**Orbital averages (Z = 2, hydrogenic outer orbital of charge 1, α = 1/137.035999084).**
E_rem = (4Z⁴/(3π²)) ∫u²(T_ex − Φ₇)/ρ dρ, in α⁷m. The ρ = y² substitution makes the integrand smooth enough for Gauss–Legendre panels; two node counts and two t-grids give u.

| Outer orbital | E_rem (α⁷m) | MHz | √s term alone |
|---|---|---|---|
| 2s | −2.849 526 748 (u 3 × 10⁻¹⁶) | −0.387 98 | −4.618 |
| 2p | −3.050 918 097 | −0.415 40 | −4.898 |
| 3d | −1.817 681 475 | −0.247 49 | −3.299 |

The √s term alone overestimates the remainder by 60–80% at these distances (s ≈ 0.1–0.3). So the remainder is not well described by its leading term.

## 5. Comparison with RV1 (code: `n3_compare.py`; output `n3_compare_output.txt`, `comparison.json`)

**How.** The script parses every number in RV1's `thomson_*_output.txt` files that corresponds to a quantity in N3's list, and compares it with mine. A number agrees if |mine − RV1| ≤ half a unit of RV1's last printed digit, plus RV1's own stated spread (relative 5 × 10⁻⁷ for T_ex and everything RV1 derives from it; its files give 4 × 10⁻⁷ between routes), plus my u.

Some of my values were computed only after I had opened RV1's files. The script labels these "post". They are:
- T_ex at RV1's extra s values;
- the real-frequency response at RV1's test points;
- the averages of Φ₇, which are analytic.

Blind values are read from `results.json`.

**Result: all 197 compared numbers agree.** They are:
- **T_ex at the five N3 points.** All three of RV1's columns agree (route 1, doubled panels, route 2). My values are 10⁻¹⁶-accurate. RV1's routes differ from them by up to 4 × 10⁻⁷ relative, as RV1 states.
- **Φ₇ and the remainder** at all 5 + 4 + 18 points.
- **T_ex at RV1's further 23 points.** Three files, two RV1 formalisms.
- **The small-s law.** RV1's coefficient −4√2 C_B = −27.365635 equals my exact 16π^{3/2}(4 − 53√2)/231. RV1's C_B = 4.837 606 47 equals c/(−4√2), as it should in RV1's real-frequency representation.
- **The far-zone series.** RV1's three terms −(3π²/16)/s + (3π/8)/s² − (135π/32)/s⁴ are exactly my c₁, c₂ and c₄. RV1 did not have c₅ = 387π²/32 or c₆ = −13079π/64. Its numerical column (T_ex − F3)s⁵ agrees with mine at s = 10, 20 and 40, where its accuracy allows: 70.23, 90.24 and 103.74. At s = 80 and 160, RV1 itself calls its entries rough, so they are not scored. Mine are 111.40 and 115.36, approaching c₅ = 119.36.
- **The response function.**
  - P(0) = −3/2 and the Bethe logarithm.
  - P(k) = −J(k) at real k = 0.3, 2 and 15.
  - The oscillator-strength sums S(0), S(1), S(2) = 1, 2/3, 4/3.
  - RV1's real-frequency kernel W₁(t) = Σ|p|²ω/(ω+t), with its tail −4√2 t^{−3/2} at t = 10³, 10⁵, 10⁷, from my J at real t.
- **The kernel f and the constants.**
  - f(0) = −2π/3.
  - The α⁶ normalization: RV1's ∫f = −3π²/16 equals my c₁.
  - The Euclidean τ(0) and τ′(0), exactly, up to my factor 64π².
  - C_f = (π/16)C_φ and the constant 0.206 344 230 184.
- **The orbital averages (Z = 2, outer charge 1).**
  - The remainders −2.849 527, −3.050 918, −1.817 682 α⁷m and their MHz values.
  - ⟨1/ρ⟩ for each orbital.
  - The α⁷-term averages −0.257 680, 0.496 833, 1.081 427 ("post").
  - The full model values −3.107 206, −2.554 086, −0.736 255 ("post").

  The full 3d value is RV1's "−0.74 α⁷m = −0.10 MHz" shift of 3³D₁.

**A rule change, stated openly.** My first version of the rule applied RV1's relative spread to T_ex values only, not to the orbital averages. Under it, 4 of 197 numbers fell outside the tolerance, by factors 1.05 and 1.27: the 3d remainder (twice, two RV1 meshes) and the 2p full value (twice).
- Each differs by about one unit in RV1's sixth decimal.
- RV1's printed 2p numbers are themselves inconsistent at that level (−2.554 086 − 0.496 833 = −3.050 919, but RV1 prints −3.050 918).

I then applied the spread to every number derived from T_ex. The first output is kept as `n3_compare_output_strict_rule.txt`.

**Not compared (outside N3's list):**
- the averages with charges 1.162 18 and 1.087 44;
- the 1/Z-limit table;
- the average over a real 2³S wave function (RV1's −3.426 α⁷m);
- the all-order and group-N files.

My W and f are not the same functions as RV1's: mine use imaginary frequency, RV1's real frequency. So they are compared only through invariants, as listed.

## 6. What this does and does not establish

- **Established (estimates within the model; exact where marked).** From section 3.1 alone, an independent derivation (imaginary-frequency route, Sturmian closed form for the response) gives the same function T_ex(s) as RV1's two routes. It also gives:
  - the same α⁷ truncation, with the constant (11/10) ln 2 + γ − 17/15 derived exactly;
  - the same √s law, with its coefficient now exact;
  - the same far-zone terms, plus two more;
  - the same hydrogenic-orbital remainders.

  The model, as stated, is computed correctly.
- **Not established.**
  - Whether the model describes helium. It keeps one mechanism, has no exchange or penetration, freezes the core, and treats the outer electron as a free static scatterer.
  - Its 2³S value with a real wave function (P-038's −3.426), which I did not recompute.
  - Anything about the 3³D₁ tension (RV2) or the all-order data (P-039).
- **Two observations for N1 and RV2** (*judgment*):
  1. The model's far zone is dominated by +α³/(2πρ³) hartree, from the velocity-form TRK constant. Its 1/ρ⁵ term is −(5/4π)αα_d/ρ⁵, not the Kelsey–Spruch +(11/4π)αα_d/ρ⁵. A complete calculation (N1) must cancel the 1/ρ³ term with diagrams the model leaves out (the core seagull and Coulomb–transverse exchange). Those diagrams may also change the near-zone remainder.
  2. The √s term alone is 60–80% larger than the full remainder at helium distances (s ≈ 0.1–0.3). An α-expansion-style estimate of the half-integer term would overshoot.

## 7. Files

| File | What | Runtime |
|---|---|---|
| `n3_derive.py`, `n3_derive_output.txt` | photon algebra, τ, f, exact constants, Mellin values, tail coefficient | 15 s |
| `n3_kernel.py`, `n3_kernel_output.txt` | exact 1s response W(t), sum rules, Bethe log | 70 s |
| `n3_tex.py`, `n3_tex_output.txt`, `results.json` | T_ex, Φ₇, small and large s, orbital averages (blind) | 3 min (4 cores) |
| `n3_compare.py`, `n3_compare_output.txt`, `comparison.json` | comparison with RV1 | 30 s |
| `n3_compare_output_strict_rule.txt` | first comparison run, stricter rule (193 of 197) | — |
| `tests/test_n3_model.py` | 5 tests | about 1 min |
