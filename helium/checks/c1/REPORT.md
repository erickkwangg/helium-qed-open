# C1 — Divergence bookkeeping across the parts of E⁽⁷⁾ (part 1 of 2)

Task C1 in [../../TASKS.md](../../TASKS.md) (`setup`), following A2 section 7, row C1. Lead run, 2026-12-13, claude-opus-5-5 (effort max), GitHub Actions. **Status: in progress.** This part covers every cutoff (λ) divergence, the 1/ε poles of E_L's asymptotic coefficients, and the explicit 1/ε poles of the three photon-momentum regions of both E_SE (PYP21r) and E_exch (PYP20). The implicit poles, hidden in d-dimensional operators, are left for the next run (section 6).

**What this is.** A bookkeeping check of published formulas, in exact computer algebra (SymPy). Each paper builds its part of E⁽⁷⁾ as a remainder after dropping terms that diverge with the photon-momentum cutoff Λ = mα²λ or with the dimensional regulator ε (d = 3 − 2ε). The dropped terms must cancel between the parts. This check transcribes them from the three source papers and checks that they cancel. **It compares no finite value of E⁽⁷⁾ with any published number.** Every coefficient checked multiplies ln λ, ln²λ, a power of λ or 1/ε.

Script: [c1_lambda.py](c1_lambda.py). Output: [c1_lambda_output.txt](c1_lambda_output.txt). Tests: `tests/test_c1_lambda.py` (13 tests; one of them, the provenance test, runs only when the LaTeX sources are on disk). Runtime: about 5 seconds.

```
python helium/checks/c1/c1_lambda.py --sources DIR > helium/checks/c1/c1_lambda_output.txt
C1_SOURCES=DIR python -m pytest tests/test_c1_lambda.py
```

`DIR` holds the arXiv LaTeX sources in `ypp18/`, `pyp20/`, `pyp21r/` and `pyp21/`. They were downloaded from `https://arxiv.org/e-print/<id>` on 2026-12-13:

| Key | arXiv version | File | SHA-256 of the e-print (A2's values) | SHA-256 of the .tex |
|---|---|---|---|---|
| YPP18 (E_L) | 1808.00806v3 | `bethe_rel_v4.tex` | `970ec38b552e33b1…` | `9c93d826…943c` |
| PYP20 (E_exch) | 2004.12728v2 | `heliuma7v13.tex` | `e5d6fb59bac8f92b…` | `f3514c2e…4b04` |
| PYP21r (E_SE, E_VP) | 2012.00503v2 | `hela7rad_corrected2.tex` | `8d76171048e39e2f…` | `818a6e37…59d4` |
| PYP21 (assembly, He⁺) | 2103.01037v2 | `hea7lamb_v2.tex` | `baae273ad400cb3a…` | `df23ca82…f49e` |

The full hashes are in the output file. **Provenance:** every transcribed formula is tied to its source line by a `cite(source, line, fragment)` entry. With `--sources`, the script checks that each cited line contains its LaTeX fragment: 151 of 151 found.

## 1. Conventions

- **One cutoff normalization.** All three parts use Λ = mα²λ: PYP20 line 286 (as fixed by its erratum, A2 section 6), PYP21r eq. `eq:23` (line 393), PYP21 line 689 for He⁺. YPP18 measures k in atomic units (mα²), so ln Λ = ln λ there. PYP20 and PYP21r carry the cutoff of their k > Λ low-energy parts only through ln Λ_ε = 1/ε + 2 ln α⁻² − 2 ln(2λ) (PYP20 line 343, PYP21r line 432). So d/d ln λ of those parts is −2 times the coefficient of ln Λ_ε. In PYP20's momentum-space total (lines 1714–1736), every structure carries ln[α⁻²] and ln(2λ) with opposite coefficients, so λ enters only as −ln(2Λ/m) with Λ = mα²λ (8 structures, [12]); PYP21r's Eseco:tot does the same (line 649).
- **One subtraction point.** YPP18 subtracts the ln k/k and 1/k tails with θ(k − 1) (lines 239, 280, 334), so its dropped terms are in ln λ. PYP20 and PYP21r write ln(2λ). The ln 2 that separates the two is a finite constant of each part's own scheme. It does not change any ln λ coefficient and is not compared here (that would be a finite-value check, C3/C9).
- **Operators.** Expectation values are symbols. For an operator with an electron label, the symbol means X(1) + X(2), the papers' "+(1↔2)". A symmetric term written inside the papers' "{… + (1↔2)}" braces therefore counts twice. Atomic units; the overall α⁷m is dropped.
- **Momentum to coordinate space** (triplet states, d = 3), all done by the script:
  - q^m ↔ c(m)/r^{3+m}, with c(m) from the master formula (PYP20 line 1799). The tests check c(−2) = 1/(4π), c(1) = −1/π² and c(−4) = −1/(8π).
  - [((P₁ − P₂)·q)²/q²] is rewritten with the Schrödinger equation, as PYP20 lines 1704–1709 do. On eigenstates it equals −∇₁V·∇₁G − ∇₂V·∇₂G with G = c(−2)/r. Result: (Z r₁·r/(r₁³r³) + (1↔2) − 2/r⁴)/(4π).
  - [p₁ⁱ,[Z/r₁,p₁ʲ]](−4δⁱʲ + qⁱqʲ/q²)/q² + (1↔2) becomes (11/3) Z δ³(r₁)/r₂ + T/(8π), where T = Z(δⁱʲ/r₁³ − 3r₁ⁱr₁ʲ/r₁⁵)rⁱrʲ/r³. This uses the standard distributional identity ∂ᵢ∂ⱼ(1/r₁) = (3r₁ⁱr₁ʲ − δⁱʲr₁²)/r₁⁵ − (4π/3)δⁱʲδ³(r₁).
  - PYP20's [p₂ʲ, −Z/r₂]qʲ/q² + (1↔2) becomes −(1/(4π))·Z r₁·r/(r₁³r³) + (1↔2), with q = p₁′ − p₁ (PYP20 line 1744).
  - On a triplet state ⟨q²⟩ = −2⟨p δ³(r) p⟩ and ⟨(P₁ − P₂)²⟩ = 2⟨p δ³(r) p⟩, using (P₁ − P₂)² = q² + 4p·p′ (PYP20 line 1749).
  - Vector identities are checked exactly at three integer points where |r₁|, |r₂| and |r₁ − r₂| are all integers. Rational arithmetic, no square roots left. Each coefficient must come out the same at all three points.

## 2. Result: one row per divergent structure

| # | Divergent structure | Where it arises (source lines) | Where it cancels | Cancellation |
|---|---|---|---|---|
| 1 | λ³ (G₃Λ³/3) | E_L3: YPP18 eq. `eqL3` (lines 330–343) | The k > Λ parts of E_SE and E_exch. PYP20 and PYP21r print no power-law terms: no power or square root of λ or Λ appears in either source except the integration limits ∫_Λ^∞ (grep, 20 and 17 occurrences) | **Not checkable from the printed formulas.** It cancels by construction if both sides integrate the same large-k expansion. PYP21 line 191 lists the dropped terms as "λ², λ, ln λ, ln²λ", omitting λ³ and √λ, which YPP18 also drops (a description slip only) |
| 2 | λ² (F₃Λ²/2) | E_L3: YPP18 lines 330–343 | As row 1 | As row 1 |
| 3 | λ (A_iΛ) | E_L1, E_L2, E_L3: YPP18 lines 237–247, 278–287, 330–343 | As row 1 | As row 1 |
| 4 | √λ (2B_i√Λ) | E_L1, E_L2, E_L3: same lines | As row 1 | As row 1 |
| 5 | Subtraction bracket itself | YPP18 eqs. `eqL1`, `eqL2`, `eqL3`: ∫₀^Λ of G k² + F k + A + B/√k, plus ∫₁^Λ of (C ln k + D)/k | — | SymPy's integral equals YPP18's printed bracket GK³/3 + FK²/2 + AK + 2B√K + (C/2)ln²K + D ln K **exactly** ([1] in the output) |
| 6 | ln²λ | E_L: (1/3π)(C₁ + 2C₂ + C₃) = −(1/π) Z³⟨π[δ³(r₁) + δ³(r₂)]⟩. C_i from YPP18 lines 720, 834, 1088. A pure electron–nucleus δ term | The restored hydrogenic δ term of E_SE: F_H's +ln²Λ (PYP21r eq. `annals`, lines 1900–1907); PYP21 lines 679–685 for He⁺ | **Exact.** Hydrogenic 1S coefficient −Z⁶/π. With Λ = α²λ, E_L(He⁺) of PYP21 plus F_H of PYP21r is independent of λ for every Z (the ln Z ln λ terms cancel too). PYP21's own E_SE(He⁺) + E_L(He⁺) is independent of ln Λ ([3]) |
| 7 | ln λ, pure electron–nucleus δ (Z²·πZδ³(r_a)) | E_L: (2/3π)(D₁ + 2D₂ + D₃) gives Z²(−12/5 + (10/3) ln 2)/π per ⟨πZδ⟩ | The restored hydrogenic δ term of E_SE (matching to F_H, PYP21r section from line 1858) | **Exact** against PYP21r line 2726 (difference 0, [4]); the He⁺ total is λ-independent (row 6). Not yet done: evaluating PYP21r's hydrogenic E_Bethe^λ (lines 2720–2731) on the 1S state to reproduce its eq. F2 (needs hydrogenic matrix elements; section 6) |
| 8 | ln λ, all other operators (20 operators and 2 momentum-space structures, Table B) | E_L: YPP18's final D₁ (lines 738–752), D₂ (843–848), D₃ (1107–1117), times 2/(3π), 4/(3π), 2/(3π). E_SE: PYP21r LEtot2 (lines 1050–1075, through ln Λ_ε) and Eseco:tot (lines 644–670, through −(2/3)ln(2λ)). E_exch: PYP20's momentum-space total (lines 1714–1736, through ln(2λ)) | In the sum E_L + E_SE + E_exch, using PYP21r's identity Z²/r₁⁴ = −2Z³/r₁³ − 2Y₁ (− 12Z³πδ, dropped as a pure-δ term), PYP21r line 2697 | **Exact: every coefficient is 0** (Table B; [8] in the output). Each intermediate step of PYP21r's appendix `app:lambda` is also reproduced from the primary sources: its E_rad^λ (D1) from LEtot2 + Eseco:tot ([5]); its E_exch^λ from PYP20 ([6]); its E^λ = E_rad^λ + E_exch^λ ([7]); its E_Bethe^λ from YPP18's D₁, D₂, D₃ ([4]); and E^λ + E_Bethe^λ = 0 ([4]) |
| 9 | 1/ε in D₁ (E_L1) | Low-energy part: [Z/r₁]_ε(…)² and (1/4)[Z²/r₁⁴]_ε (YPP18 lines 685–687), through A11 (line 730) and [Z³/r₁³]_ε = ⟨Z³/r₁³⟩ + Z³πδ(1/ε + 2) (line 759): +½ Z³πδ(r_a)/ε | High-energy part D₁ᴴ (line 725): −½ | **Exact.** Also C₁ = −2 × (high-energy pole). **Interpretation:** this is what one expects when the poles cancel and the two-loop high-energy part scales as k^(−1−2ε) relative to the low-energy part; it holds for D₁ and D₂ as printed |
| 10 | 1/ε in D₂ (E_L2) | [Z/r₁]²_ε[Z/r₁]_ε in D₂ᴸ (line 800): +1 | D₂ᴴ (line 839): −1 | **Exact**; C₂ = −2 × (high-energy pole) |
| 11 | 1/ε in D₃ (E_L3) | D₃ᴸ (line 1070), equal to D₃ₐᴸ (line 953), since the T_m terms of D₃ᵦᴸ are finite: −4 Z³πδ(r_a)/ε | D₃ᴴ (lines 1092–1094): +8/3 | **Not as printed: −4/3 Z³πδ(r_a)/ε per electron is left over.** The leftover is a pure electron–nucleus δ, Z³δ³(r_a). It is traced to the printed D₃ᴴ (finding F1): with D₃ᴴ multiplied by 3/2, the poles cancel exactly, C₃ = −2 × (high-energy pole) holds as for D₁ and D₂, and the δ coefficient of YPP18's printed final D₃ (line 1115) is reproduced exactly. With D₃ᴴ as printed, the final D₃'s δ coefficient differs from that of D₃ᴸ + D₃ᴴ by −73/90 + (2/3) ln 2, in units of 4πZ³δ³(r_a) ([2]) |
| 12 | E_VP | — | — | **No cutoff terms**: PYP21r's vacuum-polarization sections (lines 2041–2330) contain no λ or Λ (checked by the script). VP has no low-energy photon region. Its 1/ε terms are part of section 6 |
| 13 | 1/ε inside E_SE: E_sec + E_L^Λ + E_M + E_H | Explicit poles: E_L^Λ through ln Λ_ε in LEtot2 (lines 1050–1075; ln Λ_ε = 1/ε + …, line 432); E_M, eq. `EM` (line 1204); E_H, eq. `EH` (lines 1736–1760). Implicit poles: d-dimensional operators such as [Z²/r₁⁴]_ε, into which PYP21r moves the second-order singularities (lines 527–545) | Among the three regions; PYP21r says all cancel (line 1780) | **Explicit poles: exact**, for all 10 structures ([10]: e.g. the q term −4/3 + 2/3 + 2/3, in units of π/ε). **Implicit poles: not yet checked** (section 6). Judgment, from reading: they sit in pure electron–nucleus δ terms, as for [Z³/r₁³]_ε in YPP18 |
| 14 | 1/ε inside E_exch: E_L^Λ + E_M + E_H | Explicit poles: H_L through ln Λ_ε (PYP20 lines 430–446; ln Λ_ε at line 343); H_M = H_M^2ph (eq. `2phM`, lines 1533–1545) + H_M^3ph (lines 1547–1555); H_H (lines 1689–1694; "no three-photon high-energy part", line 1696). Implicit poles: d-dimensional operators such as [Z/r₂]_ε in the nuclear terms | Among the three regions | **Explicit poles: exact**, for all 10 structures: 6 two-body, the q term and the nuclear b1, b2, b3 ([11]). Example: σ₁·σ₂q² gives −1/9 − 1/24 + 11/72 = 0. This needs H_M^3ph read as the sum of its pieces H_1 and H_4,3, which fixes two print slips (finding F5). X1 also derived the b1 and b2 poles independently (claim P-011, exploratory). **Implicit poles: not yet checked** (section 6) |

### Table B: ln λ coefficient of each operator, by part

Coordinate space, triplet rules, pure electron–nucleus δ terms dropped (rows 6–7 hold those). One-electron operators stand for X(1) + X(2); W = E₀ + Z/r₂ − 1/r. From [9] in the output.

| Operator | E_L (YPP18) | E_SE (PYP21r) | E_exch (PYP20) | Z²/r₁⁴ identity | Sum |
|---|---|---|---|---|---|
| ⟨H_R′ G′ H_R⟩ (second order) | 2/(3π) | −2/(3π) | 0 | 0 | 0 |
| E₀ E⁽⁴⁾ | −8/(3π) | 8/(3π) | 0 | 0 | 0 |
| E⁽⁴⁾ ⟨1/r⟩ | 4/(3π) | −4/(3π) | 0 | 0 | 0 |
| πZδ³(r₁) E₀ | −2/(15π) | 2/(15π) | 0 | 0 | 0 |
| πZδ³(r₁)/r₂ | −22Z/(15π) − 82/(45π) | 22Z/(15π) − 2/(15π) | **88/(45π)** | 0 | 0 |
| πZδ³(r₁) p₂² | 11/(15π) | −11/(15π) | 0 | 0 | 0 |
| πZδ³(r₁) ⟨1/r⟩ | 2/(3π) | −2/(3π) | 0 | 0 | 0 |
| p₁ πZδ³(r₁) p₁ | 11/(15π) | −11/(15π) | 0 | 0 | 0 |
| Z²/r₁⁴ | 0 | −1/(2π) | 0 | 1/(2π) | 0 |
| Z³/r₁³ | −1/π | 0 | 0 | 1/π | 0 |
| W² Z/r₁ | 2/(3π) | −2/(3π) | 0 | 0 | 0 |
| W Z²/r₁² | −1/(3π) | −2/(3π) | 0 | 1/π | 0 |
| p₂² Z²/r₁² | 5/(6π) | −1/(3π) | 0 | −1/(2π) | 0 |
| p₁ Z²/r₁² p₁ | 5/(6π) | −1/(3π) | 0 | −1/(2π) | 0 |
| p₁² (Z/r₁) p₂² | −1/(3π) | 1/(3π) | 0 | 0 | 0 |
| p₁ⁱ Z/(r₁r)(δⁱʲ + rⁱrʲ/r²) p₂ʲ | 2/(3π) | −2/(3π) | 0 | 0 | 0 |
| Z r₁·r/(r₁³r³) | −6/(5π) | 4/(3π) | −2/(15π) | 0 | 0 |
| T = Z(δⁱʲ/r₁³ − 3r₁ⁱr₁ʲ/r₁⁵)rⁱrʲ/r³ | −1/(15π) | 0 | 1/(15π) | 0 | 0 |
| p δ³(r) p | −8/5 | 32/15 | −8/15 | 0 | 0 |
| 1/r⁴ | 32/(15π) | −8/(3π) | 8/(15π) | 0 | 0 |
| [P₁·P₂] (momentum space) | 0 | −8/3 | 8/3 | 0 | 0 |
| [σ₁·σ₂ q²] (momentum space) | 0 | −2/9 | 2/9 | 0 | 0 |

No term of any part falls outside the table (checked by the script).

## 3. Findings

- **F1. YPP18's printed high-energy part of D₃ lacks a factor 3/2** (lines 1092–1094, Z³⟨4π[δ^(d)(r₁) + δ^(d)(r₂)]⟩(−73/45 + 2/(3ε) + (4/3) ln 2)). As printed, its pole does not cancel the low-energy pole (lines 953, 1070). Multiplied by 3/2, the prefactor that D₃ᴸ carries in eq. `L3a` (line 910), the poles cancel. Then three things hold exactly, as they do for D₁ and D₂: the poles cancel, C₃ (line 1088) equals −2 × (high-energy pole), and the printed final D₃ (line 1115, δ coefficient (1/5)(−83/4 + 10 ln 2)) equals D₃ᴸ + (3/2)D₃ᴴ.
  - **Interpretation:** a typo in an intermediate formula. The final D₃ that the numerics use, C₃, and PYP21r's hydrogenic ln λ coefficient (line 2726, reproduced in row 7) all match the corrected value.
  - So no published number is affected, as far as these formulas show. The term in question is a pure electron–nucleus δ, Z³δ³(r_a).
- **F2. PYP21r prints T with r₁³ where r₁⁵ is needed** (lines 2657 and 2685: (δⁱʲr₁² − 3r₁ⁱr₁ʲ)/r₁³ · rⁱrʲ/r³). As printed, that term has two fewer powers of inverse length than every other operator in the same bracket. The Fourier transform of E_exch's b1/b2 structure (section 1) and YPP18's D₂ and D₃ (lines 843–844, 1110–1111) give the r₁⁵ form, and only with it does E^λ + E_Bethe^λ cancel. A typo, with no effect on any number.
- **F3. The ln λ coefficient of E_exch's main operator is fixed by the cancellation, not its constant.** E_exch supplies exactly (88/45) Z δ³(r₁)/r₂ ln λ (Table B), which E_L and E_SE require. This is the ln(2λ) coefficient of PYP20's `eq:H7exch` term (88/45) Z δ³(r₁)/r (−193/165 + ln(2λ) + …), which X1 re-derived. The λ cancellation therefore protects 88/45 but says nothing about −193/165, as A2 noted (rows X6, X11).
- **F4. Description slip** (PYP21 line 191): the dropped terms are listed as "∼λ², λ, ln λ, and ln²λ", while YPP18's subtraction (row 5) also drops λ³ (G₃) and √λ (B_i). No formula is affected.
- **F5. Two print slips in PYP20's middle-energy totals.**
  - (a) Eq. `2phM` (line 1534) has the prefactor α²/m³. The same structures have α²/m⁴ in H_L, H_H, the scattering-amplitude form of the same H_M (line 1668) and the total (line 1714).
  - (b) H_M^3ph (lines 1547–1555) prints its q term without π and its nuclear terms without "+(1↔2)". Its pole coefficients are exactly the sums of those of H_1 (lines 672–680) and H_4,3 (lines 965–972) ([11]). Both of those carry π on the q term and "+(1↔2)" on the nuclear terms. Read that way, every explicit pole of E_exch cancels. Read as printed, the poles leave (3/5)(π − 1)·q/ε plus half of H_L's nuclear poles.
  - **Interpretation:** typos in intermediate formulas. The momentum-space total (lines 1714–1736) is written with α²/m⁴, π and "+(1↔2)", and X1 rebuilt its b1 and b2 coefficients from the diagrams (P-011). So the slips look confined to the intermediate print. This check compares no finite part.

## 4. What this check establishes, and what it cannot see

- **Establishes.** The three parts are joined with one cutoff normalization (Λ = mα²λ) and one consistent set of ln λ coefficients. Every ln λ and ln²λ term cancels exactly, operator by operator. So does every explicit 1/ε pole of the three photon-momentum regions of E_SE and of E_exch. This is the class of error that PYP20's erratum fixed (the cutoff normalization), and A2 ranked C1 for it. Under the same transcriptions, a normalization mismatch such as Λ = m(Zα)²λ in one part would leave ln Z times the ln λ coefficients. The tests show that changing one transcribed coefficient leaves a remainder (`test_end_to_end_zero_and_sensitive`).
- **Cannot see.**
  - Finite constants: the ln 2 from the different subtraction points (θ(k − 1) against ln(2λ)), −193/165, the 5/9 of Eseco:tot.
  - Any error that does not depend on λ or ε.
  - O(ε) factors multiplying poles (A2 row SE16).
  - Pure-δ helium terms, which PYP21r restores by hydrogenic matching (A2 row SE4).
  - The power-law terms (rows 1–4), because the high-energy side does not print them.

## 5. Limits

- Single reading by the lead. No blind checker has re-transcribed these formulas. The provenance check confirms that each cited line contains the quoted LaTeX, not that the reading of a multi-line formula is right. A wrong reading would most likely show up as a non-zero remainder, as the sensitivity tests show, but two compensating slips would not.
- Standard results used without re-derivation: the d = 3 Fourier master formula, the distributional identity for ∂ᵢ∂ⱼ(1/r₁), the triplet rules for ⟨q²⟩ and ⟨(P₁ − P₂)²⟩ (derived in the script on ψ ≈ (r·A) near r = 0), and δ^d(r)[1/r]_ε = 0 (PYP21r line 585), used to evaluate LEtot2's δ³(r₁)(E₀ − V − p₂²/2).
- YPP18's second-order term −2Z⟨H_A G′(r₁·∇₁/r₁³ + r₂·∇₂/r₂³)⟩ is identified with PYP21r's ⟨H_R′ G′ H_R⟩ by comparing the printed operators (YPP18 lines 368–372 against PYP21r lines 555–563). The identification is by reading, not computed.
- The vector identities are exact at three integer points. Each is an identity between rational functions of the coordinates, checked at finitely many points. The coefficients extracted (11/3, 1/(8π), −1/(4π)) are exact and agree at all three points.

## 6. Left for the next run (part 2)

1. **Implicit 1/ε inside E_SE (row 13).** The explicit poles are done ([10]). Still open: the poles hidden in d-dimensional operators ([Z²/r₁⁴]_ε, [Z r₁/r₁³]_ε·[r/r³]_ε, δ^d terms), using PYP21r's appendix on singular operators (from line 2744). Also the second-order part's poles, written as I_ε − 1/(6ε) at lines 479–538 and moved into first-order operators at lines 527–545. Also the VP poles (line 2175 and the section from line 2041).
   - **Reasoning, not computed (applies to items 1 and 2):** in both parts the explicit poles cancel separately for each d-dimensional operator ([10], [11]). In the printed formulas these poles multiply the same operator O_ε in every region, so their sum vanishes identically, with no finite remainder. (How the papers' own O(ε) factors entered their finite coefficients is A2's SE16, item 4.) What is left is (sum of the finite coefficients of each operator) × (the pole hidden in that operator), plus the second-order part's poles. Part 2 therefore needs only each operator's hidden pole and those sums.
2. **Implicit 1/ε inside E_exch (row 14).** The explicit poles are done ([11]). Still open: poles hidden in the d-dimensional nuclear operators ([Z/r₂]_ε). A further cross-check would rebuild H_M^2ph's poles from the individual H_i (lines 660–1525).
3. **Hydrogenic ln λ (row 7).** Evaluate PYP21r's hydrogenic E_Bethe^λ (lines 2720–2731) on the 1S state, to reproduce eq. F2 (5/3 + (22/3) ln 2). This needs hydrogenic matrix elements, including the second-order term. If done, label it a hydrogen-theory check.
4. **A2 extensions** (SE16, SE17, X10): list every place where an O(ε) factor meets a pole; make a table of which part holds each (operator, momentum region) pair; list the pieces set aside as "included in the second-order term".
