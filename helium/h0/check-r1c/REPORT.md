# R1c — blind re-check of the H-0 certificate

Task R1c (`checker`, `high`), GitHub Actions run 49359254265, model claude-opus-5-5, 2026-12-14. Preregistered (PREREGISTRATION.md sections 2 and 3, H-0; OSF DOI 10.17605/OSF.IO/FWQ37).

**Verdict.** The certificate holds.
- My own exact integral code gives the margin −Z\*²/2 − R(Z\*) = 1.806 325 986 850 679 434 7 × 10⁻¹⁰ hartree. That is a 650/659-digit rational, and it is **equal as a rational** to the stored one (exact difference 0).
- Z\* = 455514113/500000000 = 0.911 028 226 < 9111/10000.
- I checked the argument independently against the text of the source theorems and found no gap. One step, that the trial function is admissible, is argued in words. I also give it computational support.
- So the critical charge satisfies Z_c ≤ 0.911 028 226 < 0.9111, which answers H-0 yes.

## What I read, and what I saw before starting (limits on blindness)

- **Read:** `helium/h0/certificate.json` and `helium/h0/certificate_margin_exact.txt` (sha256 03f5f825…5ef0cb4b and e666595d…8d3409da); the Claim column of P-036; PREREGISTRATION.md; Teschl's book (below).
- **Not opened:** R1's notes, scripts and outputs in `helium/h0/`; `helium/wavefunctions/`; R1's tests; R1's run transcripts; the RV1 reviewer's scripts.
- **Seen before starting, as the task warned:**
  - The last journal entry, and the R1 entry in `helium/TASKS.md`, which my first command printed together with R1c's entry. They give the headline numbers: Z\*, the margin 1.8 × 10⁻¹⁰, and the 355 functions. They also give the outline of R1's argument: Kato, HVZ and min-max cited as Teschl Theorems 11.1, 11.2 (eq. 11.19) and 4.10, the exchange-symmetric subspace, and a scaling identity. They also say that RV1 found the identical margin.
  - The same outline is in P-036's Claim column, which the task allows me to read.
  - The certificate itself contains R1's decimal summary (`summary_decimal`).

  So I knew the target value of the margin before computing it. My code and its checks do not use it: the comparison with the stored rational is the last step. I did read the theorem texts myself (below), but the choice of theorems was not blind.

## Computation (exact rationals, python-flint `fmpq`)

**Code.**
- `r1c_integrals.py` holds the integrals and operators.
- `r1c_check.py` runs the check and writes `r1c_check_output.txt` (about 20–35 s).
- `r1c_derivations.py` checks the formulas in code and writes `r1c_derivations_output.txt` (about 7 s).
- `tests/test_r1c_check.py` holds the tests.

**Trial function.** ψ = Σ_k c_k [φ_k(r₁,r₂) + φ_k(r₂,r₁)], read exactly from the certificate:
- the coefficients are parsed as exact decimals;
- the exponents are parsed as exact rationals;
- the powers must be integers ≥ 0 and the exponents > 0, or the code stops.

After symmetrization, ψ is held as 692 distinct terms r₁^p r₂^q r₁₂^r e^(−αr₁−βr₂) in 10 exponent groups.

**Integral reduction.** This route is chosen to differ from the usual one-dimensional W(l,m,n) recursions. Every integral is
I(A,B,C;a,b) = ∫ r₁^A r₂^B r₁₂^C e^(−a r₁ − b r₂) d³r₁ d³r₂, with A, B, C ≥ −1. The common factor 8π² is dropped.
1. The angular integral is done in closed form: ∫₋₁¹ (r₁² + r₂² − 2r₁r₂x)^(C/2) dx = [(r₁+r₂)^(C+2) − |r₁−r₂|^(C+2)] / ((C+2) r₁r₂). Derivation D1 checks this in SymPy for C = −1…9.
2. The radial plane is split at r₁ = r₂. In r₁ < r₂, put r₂ = r₁ + t. The integrand becomes an integer polynomial in (r₁, t) times e^(−(a+b)r₁ − bt), and each monomial gives p! q! / ((a+b)^(p+1) b^(q+1)).

There is no recursion, no infinite series, and no cancellation between terms of different sign in the region formula. D2 checks the whole reduction against direct numerical quadrature: tensor Gauss–Laguerre and Gauss–Legendre rules in double precision, with the angular integral done numerically, not with the closed form. Nine cases, including C odd, C = −1, the negative powers A, B = −1 and the certificate's largest powers, agree to within 3 × 10⁻¹³ (the threshold is 10⁻¹⁰). These are floating-point consistency checks, not part of the proof; the proof uses only the exact rationals.

**Operators.**
- S = ⟨ψ|ψ⟩, V₁ = ⟨1/r₁⟩, V₂ = ⟨1/r₂⟩, W = ⟨1/r₁₂⟩.
- The kinetic energy **by two routes**:
  - T_lap = ⟨ψ, −½(Δ₁+Δ₂)ψ⟩, with the Laplacian applied term by term in (r₁, r₂, r₁₂) coordinates. D3 checks the rule against SymPy's Cartesian Laplacian: 48 comparisons at 50 digits.
  - T_grad = ½∫(|∇₁ψ|² + |∇₂ψ|²), the quadratic-form route. It uses the factor 2 r̂₁·∇₁r₁₂ = (r₁² − r₂² + r₁₂²)/(r₁r₁₂), which D3 also checks.

**Results** (`r1c_check_output.txt`; all exact; decimals for reading only):

| quantity | value per ⟨ψ\|ψ⟩ |
|---|---|
| t = T/S | 0.414 986 212 056 516 804 927 987 436 297 |
| v = (V₁+V₂)/S | 1.156 217 285 608 819 126 473 928 264 41 |
| w = W/S | 0.223 374 156 057 234 877 133 357 122 206 |
| R(Z\*) = t − Z\*v + w | −0.414 986 214 464 986 136 685 067 943 473 |
| −Z\*²/2 | −0.414 986 214 284 353 538 |
| **margin** | **1.806 325 986 850 679 434 732 772 × 10⁻¹⁰** (650/659 digits) |

Exact checks, all passed:
- S > 0;
- **T_lap = T_grad** exactly;
- the electron-1 and electron-2 halves of T are equal by both routes;
- V₁ = V₂;
- margin > 0;
- Z\* < 9111/10000, with the contract value typed into the script;
- t, v, w > 0;
- the stored margin text matches the SHA-256 stated in the certificate;
- **margin = stored rational** (exact difference 0).

The two kinetic routes agree exactly, and that matters for the argument. It means Green's identity ⟨ψ, −Δψ⟩ = ‖∇ψ‖² holds for this ψ with the pointwise Laplacian. A distributional term that the pointwise Laplacian misses, such as a δ-function at a coalescence, would break that equality.

**Tests of the code** (`tests/test_r1c_check.py`):
- the screened-hydrogenic energy E(ζ) = ζ² − 2Zζ + 5ζ/8 is exact at ζ = 27/16 (gives −(27/16)²);
- ∫e^(−2r₁−2r₂)/r₁₂ = 5π²/8;
- the factorised C = 0 case;
- the symmetry J(A,B,C;a,b) = J(B,A,C;b,a);
- out-of-range powers are rejected;
- the kinetic routes agree on a mixed test function;
- the full certificate check;
- the committed outputs report all checks passed.

## Argument (checked independently)

Units: hartree, infinitely heavy nucleus. H(Z) = −½Δ₁ − ½Δ₂ − Z/r₁ − Z/r₂ + 1/r₁₂ on L²(R⁶).

Source: G. Teschl, *Mathematical Methods in Quantum Mechanics*, GSM 99, AMS 2009. I used the author's online edition (version of February 12, 2009) and read the statements myself.

1. **Self-adjointness.**
   - Teschl's Theorem 11.1 (Kato) gives this: Coulomb potentials lie in L^∞ + L² of R³, so they are −Δ-bounded with bound 0. H(Z) is then self-adjoint on D = H²(R⁶).
   - Teschl writes H = −ΣΔ_j − Σγ_ne/|x_j| + γ_ee/|x₁−x₂| (eqs. 11.6–11.7). Our H(Z) is ½ times that, with γ_ne = 2Z and γ_ee = 2.
   - Original source: T. Kato, Trans. Amer. Math. Soc. 70, 195 (1951).
2. **Threshold.**
   - Teschl's Theorem 11.2 (HVZ; Zhislin, van Winter, Hunziker) gives σ_ess(H) = [λ₁, ∞), where λ₁ = min σ of the one-electron ion. Eq. 11.19 states it for N = 2: σ_ess = [−γ_ne²/4, ∞).
   - In our units this is σ_ess(H(Z)) = [−Z²/2, ∞). D5 checks the unit conversion and the hydrogen-like ground state −γ²/4 in SymPy.
3. **Variational step.**
   - Teschl's Theorem 4.12(i) with k = 1 (the min-max family, Theorem 4.10, section 4.3–4.4): if ψ ∈ Q(A) and ⟨ψ, Aψ⟩ < λ‖ψ‖², then the spectral projection P_A((−∞, λ)) is nonzero.
   - Take λ = −Z\*²/2. The interval (−∞, λ) does not meet σ_ess, so by the definition of σ_ess (Teschl eqs. 6.27–6.28) the spectrum there consists of eigenvalues of finite multiplicity.
   - So H(Z\*) has an L² eigenfunction with energy below −Z\*²/2: a bound state below the ionization threshold.
4. **Pauli principle.**
   - The exchange P (r₁ ↔ r₂) is a unitary involution that commutes with H. So L² = L²_sym ⊕ L²_anti reduces H, and the spectral projections split the same way.
   - By eq. 6.28, σ_ess(H|_sym) ⊆ σ_ess(H): an infinite-rank projection of H|_sym is an infinite-rank projection of H.
   - ψ is exchange-symmetric (it is symmetrized by construction), so step 3 applies to H|_sym. The bound state is a spatially symmetric, spin-singlet state, which the Pauli principle allows for two electrons.
5. **Admissibility of ψ** (argued in words; a judgment, supported by computation).
   - Each term is r₁^a r₂^b r₁₂^c e^(−αr₁−βr₂), with integers a, b, c ≥ 0 and α, β > 0 (checked).
   - It is locally Lipschitz, because r₁, r₂ and r₁₂ are Lipschitz.
   - It decays exponentially, since r₁₂ ≤ r₁ + r₂ and α, β > 0. So φ and ∇φ are in L², and ψ ∈ H¹(R⁶) = Q(H). Q(H) = H¹ by the KLMN theorem, Teschl Theorem 6.24, with Hardy's inequality.
   - Away from the codimension-3 sets r₁ = 0, r₂ = 0 and r₁₂ = 0, the function is smooth. There its second derivatives are bounded by polynomial × (1 + 1/r₁ + 1/r₂ + 1/r₁₂) × the exponential, which is in L² because 1/|x|² is locally integrable in R³. So ψ ∈ H²(R⁶) = D(H).
   - Computational support: T_lap = T_grad exactly, as above. T_grad is the form value ½‖∇ψ‖² that Theorem 4.12(i) needs when ψ is taken in Q(H), so the form route alone suffices for the bound.
6. **Every larger charge binds** (needed if Z_c is defined as the charge above which every Z binds; not needed if it is the infimum of binding charges).
   - For Z ≥ Z\*, take the dilated ψ_η(x) = ψ(ηx) with η = Z/Z\*. It is still admissible and exchange-symmetric.
   - Its quotient is R = η²t − Zηv + ηw, so −Z²/2 − R = (Z/Z\*)² [m\* + w(1 − Z\*/Z)], where m\* is the margin at Z\*.
   - This is positive, because m\* > 0, w > 0 and Z ≥ Z\*.
   - D4 checks the identity in SymPy, and checks the dilation laws S ∝ η⁻⁶, T ∝ η⁻⁴, V, W ∝ η⁻⁵ exactly with the integral code. Together with steps 1–5, H(Z) has a bound state below −Z²/2 for every Z ≥ Z\*. Hence **Z_c ≤ Z\* < 0.9111**.

**Gap?** None found. One step rests on words, not code: step 5's statement that ψ ∈ H² (or H¹). It is standard, and the exact Green's-identity check supports it.

One detail of my own working: my first version of the step-6 identity had a wrong factor (w Z\* in place of w). The SymPy check D4 caught it, and the corrected identity is the one above. The certificate is not affected.

**Independence.**
- This is a third code. I did not open R1's integral code or RV1's, so I cannot say whether they used the same reduction.
- The shared inputs are the certificate file, python-flint's rational arithmetic, and the textbook.
