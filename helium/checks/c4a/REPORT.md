# C4a — Definitions of the regularized operators of PYP21 Table 4

Task C4a in [../../TASKS.md](../../TASKS.md) (`setup`), following A2 section 7, row C4 (the definitions half only). Lead run, 2026-12-13, claude-opus-5-5 (effort max), GitHub Actions run 49101763106. **Status: done.**

**What this is.** PYP21's Table 4 lists 64 expectation values Q_i. Several of the 14 new ones (Q₅₁–Q₆₄) are singular operators whose value depends on how the singularity is handled, and Table 4 states no definitions. The definitions are spread over the derivation papers. This check re-derives, in exact computer algebra (SymPy), the coordinate-space definition that each such operator gets from the d-dimensional (momentum-space) expression it comes from. It then checks that this is the definition the papers state, and that the formulas assume. **No expectation value is evaluated and nothing is compared with Table 4** (that is W2 work, after registration). The only numbers are exact constants inside definitions (such as the 2 in YPP18's 1/ε + 2) and operator coefficients of published formulas.

Script: [c4a_definitions.py](c4a_definitions.py); output: [c4a_definitions_output.txt](c4a_definitions_output.txt); tests: `tests/test_c4a_definitions.py` (12 tests, one of which, on provenance, runs only when the sources are on disk). Runtime about 25 s.

```
python helium/checks/c4a/c4a_definitions.py --sources DIR > helium/checks/c4a/c4a_definitions_output.txt
C4A_SOURCES=DIR python -m pytest tests/test_c4a_definitions.py
```

`DIR` holds the arXiv LaTeX sources in `ypp18/`, `pyp20/`, `pyp21r/`, `pyp21/`, downloaded from `https://arxiv.org/e-print/<id>` on 2026-12-13. The same files as A2 and C1:

| Key | arXiv version | File | SHA-256 of the e-print | SHA-256 of the .tex |
|---|---|---|---|---|
| YPP18 (E_L) | 1808.00806v3 | `bethe_rel_v4.tex` | `970ec38b552e33b1…` | `9c93d826…943c` |
| PYP20 (E_exch) | 2004.12728v2 | `heliuma7v13.tex` | `e5d6fb59bac8f92b…` | `f3514c2e…4b04` |
| PYP21r (E_SE, E_VP) | 2012.00503v2 | `hela7rad_corrected2.tex` | `8d76171048e39e2f…` | `818a6e37…59d4` |
| PYP21 (assembly, Table 4) | 2103.01037v2 | `hea7lamb_v2.tex` | `baae273ad400cb3a…` | `df23ca82…f49e` |

**Provenance.** Every source formula the script uses is tied to its line by a `cite(source, line, fragment)` entry; with `--sources` the script checks that each cited line contains its LaTeX fragment: **92 of 92 found**.

## 1. Method

- **[D1] Fourier transforms from the master formula.** PYP20 derives every coordinate-space operator from the d-dimensional transform of q^m (line 1799). The script re-derives each printed d = 3 transform (lines 1806–1822; repeated in PYP21r appendix G) for r ≠ 0. Terms with ln q come from differentiating the master formula in m; vectors and tensors come from gradients of the scalar transforms. Vector and tensor identities are checked exactly at three points with integer |r| (as C1 did); `tests` confirms the point check catches a wrong term.
- **[D2] Regularized distributions.** PYP20 defines (1/r³)_ε, (1/r⁴)_ε, (ln r/r⁴)_ε and (1/r⁵)_ε as a cutoff integral over r > ε plus δ-function counterterms (lines 1836–1905). The script computes each Fourier transform exactly: the cutoff integral is continued analytically in the power of r (a Mellin-type continuation with no approximation), the counterterms are added, and every ε-dependent term must cancel (asserted). PYP21r's appendix E (lines 2749–2767) states the same definitions for a general angular average f(r) = ∫dΩ φ*ψ. The script checks that each limit is finite for f = f₀ + f₁r + f₂r² + f₃r³.
- **[D3] Triplet states.** For the electron–electron operators, the spatial wave function is odd in r = r₁ − r₂ (PYP20 lines 1827–1829), so f(r) = f₂r² + f₃r³ + … The script finds which counterterms survive. It computes the sphere average of a general quadratic F, which gives f₂ = (2π/3)∇²F(0), and, for ψ ≈ r·(u + iw), f₂ = Q₆T/3.
- **[D4] Electron–nucleus operators in d = 3 − 2ε.** YPP18 and PYP21r work with powers of the d-dimensional Coulomb potential, [Z/r₁]³_ε and [Z²/r₁⁴]_ε = [∇(Z/r₁)]²_ε (YPP18 lines 697–699, PYP21r line 608). Ingredients: [1/r]_ε = c_d r^(2−d) from the master formula; the d-dimensional cusp ψ = ψ₀(1 + a r^(4−d)) with a = −Zc_d/(4 − d) (checked to remove the r^(2−d) term); Ω_d = 2π^(d/2)/Γ(d/2). In a small ball r₁ < R, the script integrates exactly each term of the angular-averaged density ρ₀(1 + 2a r^(4−d) + b₂r²) that can be singular or depend on R. It does the same with the 3D cutoff definitions (YPP18 lines 760–763 = PYP21r line 2755; PYP21r line 2760). The difference is P/ε + C (in units of Z³⟨πδ^d(r₁)⟩), and the script asserts that it does not depend on R.
- **[D5] Q₅₁.** The gradient of the d-dimensional s-wave cusp at the nucleus.
- **[D6] Bookkeeping.** Each "ln r + γ" operator of PYP20's eq:H7exch (lines 1914–1936) and PYP21r's eq:SE:coord (line 2029) maps onto its PYP21 coefficient (operator coefficients only, typed from the cited lines: a single transcription). The rules: PYP21's overall 1/π, "+(1↔2)" doubling for symmetric states, the 4π in Q's normalization, λ → 1, and ln α = −½[ln(α⁻²/2) + ln 2].

## 2. Result: one row per operator

ψ ≈ r·A means the triplet wave function near r = 0; f is the angular average of the density around the singular point; "app E" is PYP21r appendix E (lines 2744–2771).

| Operator (PYP21 Table 4) | Used in PYP21 | Comes from | Definition re-derived (this check) | Definition the papers state | Verdict |
|---|---|---|---|---|---|
| **Q₅₁** = 4π p₁δ³(r₁)p₁ (line 818) | E_SE: (779/3600)ZQ₅₁ and (11/30) ln(α⁻²/2) ZQ₅₁ (lines 313, 325); E_VP: −(13/210)ZQ₅₁ (line 395) | p₁ πZδ^d(r₁) p₁ in d dimensions (PYP21r; YPP18's D₃) | In d = 3 − 2ε the cusp part of ∇₁ψ is ψ₀a(4 − d) r₁^(3−d) r̂₁, with \|·\|² ∝ r₁^(4ε) → **0 at the nucleus** ([D5]). At d = 3 it would give Z²ψ₀². The cross term with the smooth p-wave part averages to zero over angles. So Q₅₁ = ⟨4π δ³(r₁)\|A₁\|²⟩, where A₁ is the angular average of ∇₁ψ at r₁ = 0: the cusp term −Zψ(0, r₂) r̂₁ is left out | YPP18 lines 1119–1122: "implicit projection into the L = 0 state between p₁ operators … comes from the dimensional regularization"; PYP21r line 2786: ⟨p πZδ^d(r) p⟩ = 0 on hydrogenic S states | **Match.** The L = 0 rule is the d → 3 limit of the d-dimensional operator. A naive 3D evaluation, with the cusp kept and angles averaged, would be larger by Z²Q₁. A2 (row SE18) judged the printed value consistent with the cusp left out; not recomputed here |
| **Q₅₂** = 4πδ³(r₁)(ln r₂ + γ)/r₂ (line 819) | E_exch: (44/45)ZQ₅₂ (line 253) | (88/45)Zδ³(r₁)(1/r)(−193/165 + ln(2λ) + ln α + γ + ln r) + (1↔2), PYP20 lines 1932–1935 | Image of 4π ln q/q²: −(γ + ln r)/r ([D1], line 1809). γ and ln r enter only as (γ + ln r), and with **no extra rational constant**, so −193/165 passes to coordinate space unchanged. δ³(r₁) sets r = r₂, so no regularization is needed | PYP21 lines 629–630 ("operators involving ln r + γ") | **Match**; coefficient 44/45 reproduced ([D6]) |
| **Q₅₄** = (ln r + γ)/r⁴ (line 821) | E_exch: (8/15)Q₅₄ (line 255); E_SE: −(4/3)Q₅₄ (line 313) | PYP20 lines 1924–1925, (8/(15πr⁴))(… + γ + ln r); PYP21r eq:SE:coord line 2029, (1/(3πr⁴))(… − 4γ − 4 ln r) | (ln r/r⁴)_ε + γ(1/r⁴)_ε. Their transforms π²(−3/2 + γ + ln q)q and −π²q are **reproduced exactly** from the cutoff integrals ([D2]), and match the master formula for r ≠ 0 ([D1]). On triplet states f(0) = f′(0) = 0, so **every counterterm vanishes** and Q₅₄ is the plain, convergent integral ∫₀^∞ f(ln r + γ)/r² dr ([D3]) | PYP20 lines 1873–1888; PYP21r app E eq. E3 (lines 2764–2766) and app G (lines 2836–2847, "valid for triplet states") | **Match**; coefficients 8/15 and −4/3 reproduced ([D6]) |
| **Q₅₅** = 1/r⁵ (line 822) | E_exch: −(33/10)Q₅₅ (line 255) | PYP20 eq:H7exch, −33/(10πr⁵) (line 1918), printed without the ε | PYP20's (1/r⁵)_ε (lines 1893–1896); its transform π(−11/9 + (2/3) ln q)q² is **reproduced exactly** ([D2]). On triplet states the −2πδ³(r)/ε² counterterm vanishes, but **(2/3)π∇²δ³(r)(γ + ln ε) survives**: Q₅₅ = lim_{a→0}[∫_a^∞ f(r)/r³ dr + f₂(γ + ln a)], with f₂ = f″(0)/2 = Q₆T/3 ([D3]). The plain integral diverges logarithmically. Leaving out the γ would change Q₅₅ by −(γ/3)Q₆T | Only in PYP20 (lines 1891–1905). PYP21 does not say that Q₅₅ is regularized | **Match, with a documented gap**: the −11/9, and with it the pδ³(r)p coefficient 15409/1350 of eq:H7exch, assume exactly this counterterm, γ included. Table 4 does not say which definition its 0.017580 used. That is for W2 to settle |
| **Q₅₆** = 1/r₁³ (line 823) | **No formula of PYP21** (grep: line 823 only). It enters E_L through YPP18's D coefficients | [Z/r₁]³_ε, the cube of the d-dimensional Coulomb potential (YPP18 lines 697–699) | ⟨[Z/r₁]³_ε⟩ = Z³⟨1/r₁³⟩ + Z³⟨πδ^d(r₁)⟩ (1/ε + 2 + 2(ln 4π − γ)), **exactly**, with ⟨1/r₁³⟩ the cutoff definition ([D4]). Pulling out [(4π)^εΓ(1+ε)]² gives **1/ε + 2**; pulling out one factor gives 1/ε + 2 + ln 4π − γ | YPP18 lines 757–763: (1/ε + 2), with ⟨1/r₁³⟩ = lim[⟨Θ(r₁ − a)/r₁³ + 4πδ³(r₁)(γ + ln a)⟩]; app E line 2755 (the same) | **Match**, if two factors are pulled out (G2). Confirms C1's F6: the first term must be Z³⟨1/r₁³⟩, not ⟨1/r₁³⟩ (line 758) |
| **Q₅₇** = 1/r₁⁴ (line 824) | E_SE: (163/120)Z²Q₅₇ and Z²Q₅₇ ln(α⁻²/2) (lines 315, 325); E_VP: (Z²/15)Q₅₇ (line 395) | [Z²/r₁⁴]_ε = [∇(Z/r₁)]²_ε (PYP21r line 608) | ⟨[Z²/r₁⁴]_ε⟩ = Z²⟨1/r₁⁴⟩ + Z³⟨πδ^d(r₁)⟩ (−2/ε + 8 − 4(ln 4π − γ)) exactly, with ⟨1/r₁⁴⟩ from app E (line 2760); this becomes (−2/ε + 8) with two factors pulled out ([D4]). Combined with the d-dimensional identity ⟨[Z²/r₁⁴]_ε⟩ = ⟨−2[Z/r₁]³_ε − 2Y₁⟩ (line 636), it gives **Z²/r₁⁴ = −2Z³/r₁³ − 2Y₁ − 12Z³πδ** in 3D, whatever the convention | App E line 2760: lim[∫_a^∞ f/r² dr − f(0)/a + f′(0)(γ + ln a)]; the 3D identity at PYP21r line 2697 prints −12 | **Match.** The −12 of line 2697 comes out exactly. That pins down the γ in app E's f′(0)(γ + ln a): without it the constant would be −12 + 8γ |
| **Q₅₈** = (r₁·r)/(r₁³r³)(ln r + γ) (line 825) | E_exch: −(4/15)ZQ₅₈ (line 256) | PYP20 lines 1926–1928 | Image of 4πq^i ln q/q²: i rⁱ/r³ (1 − γ − ln r) ([D1], line 1813). (γ + ln r) enters as a unit; the extra 1 belongs to the Q₁₈ coefficient. On triplet states the kernel is integrable at r → 0 (\|ψ\|² ∼ r²) and at r₁ → 0, so no regularization is needed | PYP21 lines 629–630 | **Match**; coefficient −4/15 reproduced ([D6]) |
| **Q₆₂** = rⁱrʲ(δⁱʲr₁² − 3r₁ⁱr₁ʲ)/(r₁⁵r³) (line 829) | E_exch: −(1/15) ln(α⁻²/2) ZQ₆₂ and (14/225 + (1/15) ln 2)ZQ₆₂ (lines 248, 257) | PYP20 lines 1929–1931: the traceless part of ∂ᵢ∂ⱼ(Z/r₁) (from the nuclear commutator) times the transform of qⁱqʲ/q⁴ | (δⁱʲr² − 3rⁱrʲ)/r⁵ is the exact transform of 4π(qⁱqʲ − δⁱʲq²/3)/q² **with no δ term**, if the singular point is integrated over spheres: the kernel averages to zero on every sphere ([D1]). The trace part of ∂ᵢ∂ⱼ(1/r₁) is exactly −(4π/3)δⁱʲδ³(r₁) (Gauss, [D1]); PYP20 puts it into the δ³(r₁) operators (Q₃, Q₅₂), as C1's Fourier step does. So Q₆₂ must be integrated at r₁ → 0 with a spherical cutoff (or angles first); with that, the limit exists | Not stated in PYP21 or PYP20 (implied by line 1815) | **Match**: this is the only definition consistent with the δ split; coefficients reproduced ([D6]) |
| **Q₆₃** = Q₆₂'s kernel × (ln r + γ) (line 830) | E_exch: (2/15)ZQ₆₃ (line 257) | PYP20 lines 1929–1931 | Image of 4πqⁱqʲ ln q/q⁴ = −∇ⁱ∇ʲ[(r/4)(−3 + 2γ + 2 ln r)]; lines 1818–1822, including the expanded form, are **reproduced exactly** ([D1]). (γ + ln r) enters as a unit. Same spherical prescription at r₁ = 0 as Q₆₂ | PYP21 lines 629–630 | **Match**; coefficient 2/15 reproduced ([D6]) |

**Extras (not in the task's list).**
- **Q₆₀** = p(1/r³)p is PYP20's (1/r³)_ε "sandwiched between two momenta operators" (lines 1841–1843). Its transform 4π(1 − ln q) is reproduced ([D2]). On triplet states \|∇ψ\|² ≠ 0 at r = 0, so the counterterm 4πδ³(r)(γ + ln a) survives. It equals app E's 1/r³ with f replaced by the angular average of ∇ψ*·∇ψ.
- **Q₆₄** and **Q₂₅** carry the same traceless kernel and need the same spherical prescription. The identity `ident` (PYP21 lines 262–267), which turns PYP20's p(…)p tensor term into Q₆T, Q₁₈ and Q₁₀, is not re-derived here.

## 3. Findings

- **G1. Every transform and regularized distribution that PYP20 prints is reproduced exactly.** That is 11 d = 3 transforms, derived from the d-dimensional master formula for r ≠ 0, and 4 regularized distributions, derived from the cutoff integral plus counterterms. In every ln q transform, γ and ln r enter only as (γ + ln r); that is why the ln r + γ forms of Table 4 are the natural coordinate-space images of ln q. The rational constants that come with them are now derived, not taken from the paper: 0 for Q₅₂, 1 for Q₅₈'s partner Q₁₈, −3/2 for Q₅₄, −11/9 for Q₅₅, and the (δⁱʲr² − 3rⁱrʲ)/(4r³) piece for Q₆₃.
- **G2. YPP18's "+2" (line 759) assumes two factors (4π)^εΓ(1+ε) pulled out.** The exact constant is 2 + 2(ln 4π − γ) ≈ 5.91. Pulling out [(4π)^εΓ(1+ε)]² gives exactly 2; pulling out one gives 2 + ln 4π − γ ≈ 3.95.
  - **Interpretation:** PYP21r states the convention as one factor "for each loop integration" (lines 341–342), and the cube of the Coulomb potential is a two-loop momentum integral. [Z²/r₁⁴]_ε on its own is a one-loop convolution, but the d-dimensional identity (PYP21r line 636) ties the two operators inside one matrix element, so they must share the factor. With two factors for both, the constants are 2 and 8. YPP18 states no convention near line 759.
  - The constant multiplies a pure electron–nucleus δ. In YPP18 it must combine with the high-energy parts D_iᴴ under the same convention. Whether they use the same one cannot be seen from the printed formulas. C1 found the printed final D₁, D₂ and (after F1) D₃ consistent with +2. A mismatch would show as a 1/k residual in E_L's large-k fit, which is check C5 (after registration).
- **G3. PYP21r's 3D identity Z²/r₁⁴ = −2Z³/r₁³ − 2Y₁ − 12Z³πδ (line 2697) is re-derived.** It follows from the d-dimensional identity (line 636) and the two relations of [D4], and it holds whatever factor is pulled out. So app E's definitions of ⟨1/r₁³⟩ and ⟨1/r₁⁴⟩ are the ones that fit the d-dimensional operators, γ included (without the γ the constant would be −12 + 8γ). Part 1 of C1 used this identity as an input; it is now derived.
- **G4. PYP20's counterterms for 1/r⁴ and ln r/r⁴ are complete only when f′(0) = 0.** That holds on triplet states for the electron–electron r, and for the plane wave used in the transforms, which are PYP20's only uses. For a general f the limit keeps f′(0) ln a or f′(0) ln²a/2. PYP21r's app E adds the f′(0) terms; its eq. E3 has the ln²a sign that makes the limit finite (A2 row SE14: the sign was corrected in v2). Not an error; a statement of scope.
- **G5. Table 4 gives no definitions, and four of its operators need one that is stated elsewhere or only implied.**
  - Q₅₅: the ∇²δ counterterm, with γ (PYP20 only).
  - Q₅₆ and Q₅₇: app E with γ. Lengths in atomic units, because ln a is not scale-free: PYP21r line 2199 attributes a ln α to rescaling (Zα)²/r₁⁴ into atomic units.
  - Q₅₁: the L = 0 rule.
  - Q₆₂ and Q₆₃: a spherical cutoff at r₁ = 0.
  - A W2 evaluation must implement each of these. The checklist is in section 6.
- **G6. Q₅₆ is listed in Table 4 but used by no formula of PYP21** (its E_SE uses the identity of G3 to express Z³/r₁³ through Z²/r₁⁴). It enters E_L through YPP18's asymptotic coefficients.
- **G7. C1's F6 is confirmed**: YPP18 line 758 needs Z³⟨1/r₁³⟩. The derived relation has Z³ on both terms.

## 4. Independent review

A fresh helper agent reviewed the script cold, with its own code, and changed nothing in the repository.
- It re-derived the constants of [D4] by a different route: whole-space model densities with the d-dimensional cusp, exact Gamma-function integrals, and the cutoff definitions checked by quadrature. It got P₃ = 1, C₃ = 2 + 2(ln 4π − γ), P₄ = −2, C₄ = 8 − 4(ln 4π − γ) and −2C₃ − C₄ = −12; numerics at ε = 10⁻³ to 10⁻⁶ converge to the same values.
- As a side check, outside this task's deliverable and not committed, it confirmed the identity's −12 on hydrogen 1s, 2s and 3s states with the appendix E definitions.
- It confirmed the four transforms of [D2] by brute-force quadrature at two values of q, and the Q₅₅ counterterm and f₂ = Q₆T/3 (including a momentum-space cross-check of Q₅₅'s γ).
- It found no error in the physics or the constants. It flagged three self-checks that were weak or tautological (the Q₅₄ counterterm test, the Q₅₅ counterterm test, and f₂ = Q₆T/3 stated but not computed), and the G2 wording. All four are fixed: the checks now compute what they claim, and G2 states why both operators share one factor.

## 5. Limits

- **Local expansions.** The relations of [D4] use the local expansion of the density at the nucleus: the d-dimensional cusp, plus a generic r² term that drops out, plus angular terms that average to zero. [D3] uses the expansion at r = 0 for triplet states (odd in r; the electron–electron cusp only adds f₃r³). These are standard, but not proven here for d-dimensional helium eigenstates. C1 used the same expansion.
- **The loop-factor reading in G2 is an interpretation.** The exact relations (unstripped) and the identity of G3 do not depend on it.
- **The finite constants of [D4] multiply pure electron–nucleus δ terms.** In E_SE these are dropped and fixed by matching to hydrogen. They affect no helium-specific coefficient, provided hydrogen and helium use the same definitions. PYP21r appendix F says its hydrogenic values of Z³/r³ and Z²/r⁴ were "calculated according to the definitions in Appendix E" (lines 2789–2790). The hydrogenic values themselves are not evaluated here, since the task allows no expectation values.
- **Not checked.** The integration formulas PYP21 uses to evaluate the ln r + γ operators (lines 629–657, including the Li₃ continuation) concern evaluation, not definitions: that is W2. The identity `ident` is not re-derived.
- **Single reading by the lead.** No blind checker has re-derived these definitions. The provenance check confirms that each cited line contains the quoted LaTeX, not that a multi-line formula was read correctly.
- **No expectation value is evaluated and nothing is compared with Table 4.** The ratio quoted for Q₅₁ is A2's, not recomputed.

## 6. Checklist for the W2 evaluation of Table 4 (after registration)

| Operator | What the evaluation must do |
|---|---|
| Q₅₁ | Drop the cusp term −Zψ(0, r₂)r̂₁ of ∇₁ψ at r₁ = 0 (keep the angular average of ∇₁ψ); equivalently, subtract Z²Q₁ from the angle-averaged naive value |
| Q₅₂, Q₅₈ | Plain integrals with (ln r + γ) |
| Q₅₄ | Plain integral; on triplet states every counterterm vanishes |
| Q₅₅ | lim_{a→0}[∫_a^∞ f/r³ dr + (Q₆T/3)(γ + ln a)], in atomic units |
| Q₅₆ | lim_{a→0}[∫_a^∞ f/r dr + f(0)(γ + ln a)] (app E, line 2755), f around the nucleus, a in bohr |
| Q₅₇ | lim_{a→0}[∫_a^∞ f/r² dr − f(0)/a + f′(0)(γ + ln a)] (app E, line 2760), a in bohr |
| Q₆₀ | As Q₅₆, with f replaced by the angular average of ∇ψ*·∇ψ around r = 0 |
| Q₆₂, Q₆₃ (and Q₂₅, Q₆₄) | Integrate the traceless kernel's singular point over spheres (angles first); no δ term |
