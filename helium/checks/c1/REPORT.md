# C1 — Divergence bookkeeping across the parts of E⁽⁷⁾

Task C1 in [../../TASKS.md](../../TASKS.md) (`setup`), following A2 section 7, row C1. Two lead runs, 2026-12-13, claude-opus-5-5 (effort max), GitHub Actions. **Status: done** (the "Done when" check passes; section 6 lists what was not done).
- **Part 1** ([c1_lambda.py](c1_lambda.py)): every cutoff (λ) divergence, the 1/ε poles of E_L's asymptotic coefficients, and the explicit 1/ε poles of the three photon-momentum regions of both E_SE (PYP21r) and E_exch (PYP20).
- **Part 2** ([c1_eps.py](c1_eps.py)): the 1/ε poles hidden inside d-dimensional operators, the regulator of the second-order term, the 1/ε² terms, and the vacuum-polarization poles (rows 12–18).

**What this is.** A bookkeeping check of published formulas, in exact computer algebra (SymPy). Each paper builds its part of E⁽⁷⁾ as a remainder after dropping terms that diverge with the photon-momentum cutoff Λ = mα²λ or with the dimensional regulator ε (d = 3 − 2ε). The dropped terms must cancel between the parts. This check transcribes them from the three source papers and checks that they cancel. **It compares no finite value of E⁽⁷⁾ with any published number.** Every coefficient checked multiplies ln λ, ln²λ, a power of λ, 1/ε or (part 2) the ln α paired with a pole, or is the coefficient of a d-dimensional operator whose pole is tracked.

Scripts: [c1_lambda.py](c1_lambda.py) (part 1) and [c1_eps.py](c1_eps.py) (part 2, which imports part 1). Outputs: [c1_lambda_output.txt](c1_lambda_output.txt), [c1_eps_output.txt](c1_eps_output.txt). Tests: `tests/test_c1_lambda.py` (13 tests) and `tests/test_c1_eps.py` (7 tests); in each file one test, on provenance, runs only when the LaTeX sources are on disk. Runtime: about 5 and 8 seconds.

```
python helium/checks/c1/c1_lambda.py --sources DIR > helium/checks/c1/c1_lambda_output.txt
python helium/checks/c1/c1_eps.py --sources DIR > helium/checks/c1/c1_eps_output.txt
C1_SOURCES=DIR python -m pytest tests/test_c1_lambda.py tests/test_c1_eps.py
```

`DIR` holds the arXiv LaTeX sources in `ypp18/`, `pyp20/`, `pyp21r/` and `pyp21/`. They were downloaded from `https://arxiv.org/e-print/<id>` on 2026-12-13:

| Key | arXiv version | File | SHA-256 of the e-print (A2's values) | SHA-256 of the .tex |
|---|---|---|---|---|
| YPP18 (E_L) | 1808.00806v3 | `bethe_rel_v4.tex` | `970ec38b552e33b1…` | `9c93d826…943c` |
| PYP20 (E_exch) | 2004.12728v2 | `heliuma7v13.tex` | `e5d6fb59bac8f92b…` | `f3514c2e…4b04` |
| PYP21r (E_SE, E_VP) | 2012.00503v2 | `hela7rad_corrected2.tex` | `8d76171048e39e2f…` | `818a6e37…59d4` |
| PYP21 (assembly, He⁺) | 2103.01037v2 | `hea7lamb_v2.tex` | `baae273ad400cb3a…` | `df23ca82…f49e` |

The full hashes are in the part-1 output file. The second run downloaded the same four e-prints again; their SHA-256 matched. **Provenance:** every transcribed formula is tied to its source line by a `cite(source, line, fragment)` entry. With `--sources`, each script checks that each cited line contains its LaTeX fragment: 151 of 151 found (part 1), 50 of 50 (part 2).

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
| 12 | E_VP: λ | — | — | **No cutoff terms**: PYP21r's vacuum-polarization sections (lines 2041–2330) contain no λ or Λ (checked by the script). VP has no low-energy photon region. Its 1/ε terms are row 18 |
| 13 | 1/ε inside E_SE: E_sec + E_L^Λ + E_M + E_H | Explicit poles: E_L^Λ through ln Λ_ε in LEtot2 (lines 1050–1075; ln Λ_ε = 1/ε + …, line 432); E_M, eq. `EM` (line 1204); E_H, eq. `EH` (lines 1736–1760). Implicit poles: d-dimensional operators such as [Z²/r₁⁴]_ε, into which PYP21r moves the second-order singularities (lines 527–545) | Among the three regions; PYP21r says all cancel (line 1780) | **Explicit poles: exact**, for all 10 structures ([10]: e.g. the q term −4/3 + 2/3 + 2/3, in units of π/ε). **Implicit poles (part 2): every one is a pure electron–nucleus δ.** Of the 18 distinct d-dimensional operators in PYP21r (63 occurrences, listed mechanically, [E5]), only [Z/r_a]³_ε and [Z²/r_a⁴]_ε carry a pole (rows 15–17). PYP21r drops all pure-δ terms and fixes their total coefficient δ by matching the hydrogenic limit (lines 1824, 1843–1855; line 1848 names [Z²/r₁⁴]_ε as a source). So their cancellation is **not visible in the printed helium formulas**; it rests on that matching |
| 14 | 1/ε inside E_exch: E_L^Λ + E_M + E_H | Explicit poles: H_L through ln Λ_ε (PYP20 lines 430–446; ln Λ_ε at line 343); H_M = H_M^2ph (eq. `2phM`, lines 1533–1545) + H_M^3ph (lines 1547–1555); H_H (lines 1689–1694; "no three-photon high-energy part", line 1696). Implicit poles: d-dimensional operators such as [Z/r₂]_ε in the nuclear terms | Among the three regions | **Explicit poles: exact**, for all 10 structures: 6 two-body, the q term and the nuclear b1, b2, b3 ([11]). Example: σ₁·σ₂q² gives −1/9 − 1/24 + 11/72 = 0. This needs H_M^3ph read as the sum of its pieces H_1 and H_4,3, which fixes two print slips (finding F5). X1 also derived the b1 and b2 poles independently (claim P-011, exploratory). **Implicit poles (part 2): none on triplet states.** PYP20's 7 distinct d-dimensional operators (28 occurrences, [E5]) are Coulomb potentials, the Breit operator and the nuclear commutators of [Z/r₂]_ε. ∇ⁱ∇ʲ[Z/r₂]_ε has trace −4πZδ^d(r₂) exactly in d dimensions, and its traceless part averages to zero over angles. Power counting, a judgment: no log divergence, so no pole |
| 15 | 1/ε of the second-order prefactor (I_ε − 1/(6ε)) | PYP21r: H′⁽⁵⁾_SE (line 479) and the second-order term (lines 538, 649); I_ε in closed form, line 426 | Inside the prefactor | **Exact** ([E1]). The Laurent expansion of line 426 in ε has pole 1/(6ε), and ln α, ln λ coefficients −2/3 and −1/3, equal to those of (1/6) ln Λ_ε (lines 428, 432). This holds with or without the factor (4π)^εΓ(1+ε) divided out. So I_ε − 1/(6ε) has no pole, and 2(I_ε − 1/(6ε)) has the ln α and ln λ coefficients of line 649. The ε⁰ constant is a finite value and is not compared |
| 16 | Hidden poles of [Z/r]³_ε and [Z²/r⁴]_ε = [∇(Z/r)]²_ε | E_L (YPP18 D₁, D₂), E_SE (second-order part; E_L^Λ, E_M, E_H), E_VP | Rows 13, 17, 18 | **Derived in d dimensions** ([E2]) from the d-dimensional Coulomb potential c_d r^(2−d) (PYP20's master formula, line 1799) and the d-dimensional cusp ψ = ψ₀(1 + a r^(4−d)), a = −Zc_d/(4 − d) (a = −Z at d = 3, Kato). Poles: **+1** and **−2**, in units of Z³π⟨δ^d(r_a)⟩/ε. +1 equals YPP18 line 759, which part 1 had taken as an input. −2 = −2 × (+1) is what PYP21r's identity (lines 635–641) and YPP18's A11 (lines 730–733) need, since their other terms have no pole. [Z/r]_ε and [Z/r]²_ε have no pole. Both poles are pure electron–nucleus δ terms. A plain r⁻³ in d dimensions would give −2, not +1 (test). So line 759's +1 confirms the reading of YPP18 lines 697–699: the operator is the cube of the d-dimensional Coulomb potential |
| 17 | 1/ε² and the second-order part of E_SE | First order: explicit region poles that multiply [Z²/r₁⁴]_ε (e.g. H₁₂ + H₁₃ has −1/(3ε), lines 1641–1642). Second order: X₂ + X₃ (lines 605, 612, 624–627) and the identity (lines 635–636) | Between regions; matching | **Exact** ([E3]). The explicit poles on [Z²/r₁⁴]_ε are 1/(3π), 0, −1/(3π) in the three regions, so the 1/ε² terms cancel. X₂ + X₃ leave −1/4 [Z²/r₁⁴]_ε per electron and no [Z/r₁]³_ε, as printed in Eseco:tot (line 661) and in the VP analogue (line 2124). The second-order part's hidden pole is therefore 2(I_ε − 1/(6ε)) × (1/2) Z³π⟨δ⟩/ε: a pure δ term, dropped and matched like those of row 13 |
| 18 | 1/ε in E_VP | E_sec^en: (Z²/(2ε))πZδ³(r₁) inside −2/(15π)(…) (lines 2117, 2122). E_H2: (1/(15ε))Z³δ³ (line 2175). E_H1 (line 2170) and H_L^en (line 2098) have none; the electron–electron and Wichmann–Kroll parts have no ε (the script finds ε only on lines 2122 and 2175 of the VP section) | E_sec^en against E_H2 | **Exact** ([E4]): −1/15 + 1/15 = 0, in units of Z³⟨δ³(r_a)⟩/ε. Unlike E_SE, the VP part keeps its pure-δ terms, so the cancellation is visible. The pole at line 2122 is exactly −1/4 (line 2124) × the hidden pole of [Z²/r₁⁴]_ε (row 16). The ln α next to it (line 2188, −2Z² ln α · πZδ) follows from rescaling the appendix definition of ⟨1/r⁴⟩ (lines 2759–2760) to atomic units, and is −4 × the pole, the same pairing as ln Λ_ε = 1/ε − 4 ln α + … |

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
- **F6. YPP18 line 758 prints ⟨1/r₁³⟩ where Z³⟨1/r₁³⟩ is needed** (by reading, part 2). The line defines ⟨[Z³/r₁³]_ε⟩ = ⟨1/r₁³⟩ + Z³⟨πδ^d(r₁)⟩(1/ε + 2), and line 760 defines ⟨1/r₁³⟩ without Z. The left side and the δ term scale as Z³, so the first term must too. Its pole (+1, row 16) is unaffected. The finite part is a definition, which task C4a re-derives.

## 4. What this check establishes, and what it cannot see

- **Establishes.** The three parts are joined with one cutoff normalization (Λ = mα²λ) and one consistent set of ln λ coefficients. Every ln λ and ln²λ term cancels exactly, operator by operator. So does every explicit 1/ε pole of the three photon-momentum regions of E_SE and of E_exch.
- **Establishes (part 2).** Every 1/ε pole hidden in a d-dimensional operator is a pure electron–nucleus δ term, Z³δ³(r_a). Only [Z/r_a]³_ε (pole +1) and [Z²/r_a⁴]_ε (pole −2) carry one, derived in d dimensions; YPP18's value +1, used in part 1, is now derived rather than taken from the paper. The second-order prefactor is pole-free, and the 1/ε² terms cancel. In E_VP the pure-δ poles are kept and cancel exactly, and the ln α beside them has the same 1/ε ↔ ln α pairing as ln Λ_ε. E_exch has no hidden pole on triplet states. So no pole can be hiding in an operator that the hydrogenic matching does not fix, such as δ³(r₁)/r₂ or δ³(r₁)p₂². This is the class of error that PYP20's erratum fixed (the cutoff normalization), and A2 ranked C1 for it. Under the same transcriptions, a normalization mismatch such as Λ = m(Zα)²λ in one part would leave ln Z times the ln λ coefficients. The tests show that changing one transcribed coefficient leaves a remainder (`test_end_to_end_zero_and_sensitive`).
- **Cannot see.**
  - Finite constants: the ln 2 from the different subtraction points (θ(k − 1) against ln(2λ)), −193/165, the 5/9 of Eseco:tot.
  - Any error that does not depend on λ or ε.
  - O(ε) factors multiplying poles (A2 row SE16).
  - Pure-δ helium terms, which PYP21r restores by hydrogenic matching (A2 row SE4). In particular, whether E_SE's pure-δ poles cancel among the dropped terms is not visible; the matching assumes it. The VP part, where they are kept, shows the pattern holds there.
  - The power-law terms (rows 1–4), because the high-energy side does not print them.

## 5. Limits

- Single reading by the lead. No blind checker has re-transcribed these formulas. The provenance check confirms that each cited line contains the quoted LaTeX, not that the reading of a multi-line formula is right. A wrong reading would most likely show up as a non-zero remainder, as the sensitivity tests show, but two compensating slips would not.
- Standard results used without re-derivation: the d = 3 Fourier master formula, the distributional identity for ∂ᵢ∂ⱼ(1/r₁), the triplet rules for ⟨q²⟩ and ⟨(P₁ − P₂)²⟩ (derived in the script on ψ ≈ (r·A) near r = 0), and δ^d(r)[1/r]_ε = 0 (PYP21r line 585), used to evaluate LEtot2's δ³(r₁)(E₀ − V − p₂²/2).
- YPP18's second-order term −2Z⟨H_A G′(r₁·∇₁/r₁³ + r₂·∇₂/r₂³)⟩ is identified with PYP21r's ⟨H_R′ G′ H_R⟩ by comparing the printed operators (YPP18 lines 368–372 against PYP21r lines 555–563). The identification is by reading, not computed.
- The vector identities are exact at three integer points. Each is an identity between rational functions of the coordinates, checked at finitely many points. The coefficients extracted (11/3, 1/(8π), −1/(4π)) are exact and agree at all three points.
- **Part 2.**
  - The hidden poles use the local expansion of the density at the nucleus: the cusp term and the terms that cannot give a pole (O(r²), the cusp squared, angular terms linear in r). The pole coefficients are exact. The expansion is standard, not proven here for d-dimensional helium eigenstates.
  - For the two-body, mixed ([Z r₁/r₁³]_ε·[r/r³]_ε) and nuclear-commutator operators, "no pole" rests on power counting stated in words in the script's classification table. That is a judgment, not a computation.
  - The inventory finds every `[…]_ε` bracket by a regular expression. One bracket opens a line earlier (PYP20 lines 228–229, the Breit operator) and is classified by reading. Products written without brackets, such as δ^d terms, are covered by the classification, not by the scan.
  - The 1/ε ↔ ln α pairing of row 18 holds for the leading pole only; O(ε) factors next to poles (A2 row SE16) are not listed.

## 6. Not done

The "Done when" check passes: every divergent structure has a row (1–18), and every leftover is traced to its operator (F1 for D₃; rows 13 and 17 for E_SE's pure-δ poles, which go into the matched coefficient δ). These items were not done; they go beyond that check:

1. **Hydrogenic ln λ (row 7).** PYP21r's hydrogenic E_Bethe^λ (lines 2720–2731), evaluated on 1S, should reproduce eq. F2 (5/3 + (22/3) ln 2). This needs hydrogenic matrix elements, including the second-order term. If done, label it a hydrogen-theory check.
2. **Cross-check of E_exch's middle region.** Rebuild H_M^2ph's poles from the individual H_i (PYP20 lines 660–1525), rather than from the printed total.
3. **A2's extension lists**, which concern finite parts rather than divergences:
   - SE16: every place where an O(ε) factor meets a pole.
   - SE17: a table of which part holds each (operator, momentum region) pair.
   - X10: every piece set aside as "included in the second-order term".

Proposal for the humans: a separate `setup` task for item 3, since it feeds C3 and C9 rather than C1.
