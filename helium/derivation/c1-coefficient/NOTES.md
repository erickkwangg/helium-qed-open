# H2 notes: an independent 1/Z¹ coefficient of the α⁷m correction (exploratory)

Task H2 in [../../TASKS.md](../../TASKS.md), tag `waived`. **Exploratory** under DEVIATIONS.md D-003 (run before the preregistration was posted). Every number here is either exact (SymPy) or labelled as an estimate with how its error was judged. Nothing is certified.

## 0. Status after run 1 (2026-12-14, GitHub Actions, lead)

- Done: the published c₁ values located and their origin read (a fit, section 1); YPP23's eq:3 for E⁽⁷,¹⁾ transcribed and checked two ways (section 2); power counting of every term of eq:3 (section 3); exact leading-order (hydrogenic) values of 13 operators for 1s2s ³S and 1s2p ³P, checked by independent routes (section 4); first exact pieces and one structural finding (sections 4–5).
- Not done: Q₂₄ at leading order; any first-order 1/Z correction (the Dalgarno–Lewis solver works for 1s but not yet for 2s; section 6); the second-order sum S_HR; the transcription of eq:4 (E⁽⁷,⁰⁾); β_L's 1/Z coefficient; the J-dependent terms for 2³P₀ and 2³P₂. So **no c₁ value is complete yet**, and nothing below is a comparison of a finished c₁ with YPP23.
- Next steps, in order: section 6.

## 1. What c₁ is, and where the published values come from

Source: YPP23 = Yerokhin, Patkóš & Pachucki, Phys. Rev. A 107, 012810 (2023), arXiv:2211.17062v1, `helike_ma7_4.tex` (SHA-256 of the .tex `961cd108…70b4`; e-print `7c735565…2df8`, the files R2c and H1 read; re-downloaded and re-hashed in this run).

- eq:1 (line 204): E⁽⁷⁾ = E⁽⁷,²⁾ ln²[(Zα)⁻²] + E⁽⁷,¹⁾ ln[(Zα)⁻²] + E⁽⁷,⁰⁾, where the E⁽⁷,ⁱ⁾ "do not contain any logarithms in their 1/Z expansion" (line 206).
- eq:18 (line 506): E⁽⁷,ⁱ⁾ = Z⁶ (c₀⁽⁷,ⁱ⁾ + c₁⁽⁷,ⁱ⁾/Z + c₂⁽⁷,ⁱ⁾/Z² + …).
- Table 2 (`tab:ma7`, line 627): c₁⁽⁷,²⁾ = 0.067 317 (2³S), 0.027 359 (2³P); c₁⁽⁷,¹⁾ = −0.482 89(4), −0.368 03(5) (2³P₀), −0.255 68(5) (2³P₂); c₁⁽⁷,⁰⁾ = 0.3211(4), −0.3888(4), −0.7262(10). Already transcribed and blind-checked in S5/S6 (`helium/allorder-crosscheck/data/YPP23_table2_malpha7_coefficients.csv`).
- **How they were obtained.** c₀ is analytic (eq:27, line 511). Lines 515–520 say the numerical E⁽⁷,ⁱ⁾ of Table 2 (Z = 2 … 12) were fitted to eq:18 and the fitted c₀ compared with eq:27. The text does not say in so many words that the printed c₁ and c₂ come from that fit; their quoted uncertainties (for example 0.3211(4)) suggest they do. *Judgment:* c₁ and c₂ are fit results. A direct perturbative c₁ is then an independent check of the numerical E⁽⁷⁾(Z) values and the fit, not of the formulas (H2 uses YPP23's own formulas).
- **Why it matters for R2 and H1.** The all-order comparison uses G_nlog(Z → 0) = c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop) (eq:ma7nlogNRQED, line 568), after subtracting c₁⁽⁷,²⁾ ln² and c₁⁽⁷,¹⁾ ln from the all-order data (eq:ma7nlog, lines 548–552). So c₁⁽⁷,¹⁾ enters R2's and H1's extrapolation directly (H1's CR2: releasing it moves D by about 0.4), and c₁⁽⁷,⁰⁾ is the target T.
- **Order of work chosen in run 1 (decision).** The task says to start with the two-photon and nonradiative part. But E⁽⁷,¹⁾ is the better first complete target: its formula (eq:3) has no relativistic Bethe logarithm, so c₁⁽⁷,¹⁾ can be finished with hydrogenic matrix elements, first-order 1/Z corrections and one second-order sum, and then compared with a printed number. Its two-photon part is H1's c₇₁,N. c₁⁽⁷,⁰⁾ additionally needs β_L's 1/Z coefficient, the hardest input, so it comes second.

## 2. Formulas

- **E⁽⁷,²⁾** (line 209): −Z³Q₁/(2π).
- **E⁽⁷,¹⁾** (eq:3, lines 213–232): hand transcription in [c1_parts.py](c1_parts.py). Checks:
  - a mechanical reading of the same lines with C0's LaTeX converter (`helium/checks/c0/check_formula_transcription.py`) gives the same expression (difference 0; output section 1a);
  - term by term against the ln(α⁻²/2) coefficients of PYP21's E_exch, E_SE and E_VP (C0's checked transcription, `helium/checks/c0/formulas.py`; PYP21 lines 245–258, 297–326, 332–334, 389–396): **26 of 27 monomials agree exactly**. The remaining one, Z³Q₁, differs by exactly ln 2·Z³Q₁/π, the cross term of PYP21's −½ ln²(α⁻²/2) Z³Q₁/π (line 326) when ln(α⁻²/2) = ln[(Zα)⁻²] + ln Z² − ln 2 (output section 1b). So eq:3 is PYP21's log coefficients rewritten, and the relativistic Bethe-log term E_L adds no single-log term outside Z³Q₁.
- **E⁽⁷,⁰⁾** (eq:4, lines 236–288; Q̃ definitions lines 298–307; E_sec lines 315–321; H_R and H_R′ lines 327–337): not transcribed yet.
- Operators Q_i: PYP21 Table 4 (`oprsQ1`, arXiv:2103.01037v2, `hea7lamb_v2.tex`), with p = (p₁ − p₂)/2, r = r₁ − r₂, P = p₁ + p₂; regularized ones as C4a found.

## 3. Power counting of E⁽⁷,¹⁾ (output section 2)

At leading order an expectation value scales as Z^k (lengths 1/Z, momenta Z, δ³ as Z³); E₀ ~ Z², E₄ ~ Z⁴, S_HR = ⟨H_R′ (E₀ − H₀)′⁻¹ H_R⟩ ~ Z⁶. Each term of eq:3 then scales as Z^p:

| p | Terms of 3π E⁽⁷,¹⁾ | What c₁⁽⁷,¹⁾ needs |
|---|---|---|
| 6 | (9/8 + 8 ln 2) Z³Q₁, 8Z³Q₁₅, 4E₀Z²Q₁₁, 8E₀Z²Q₁₂, −(11/5)Z²Q₃, 2Z²Q₂₁, 2Z²Q₂₂, 3Z²Q̃₅₇, 4E₀²ZQ₅₃, −(1/5)E₀ZQ₁, (11/10)ZQ₄, −2ZQ₂₈, (11/10)ZQ₅₁, −8E₀E₄, 2S_HR | the first-order 1/Z correction of every factor (first-order perturbation theory in 1/r₁₂, and for S_HR the first-order change of a second-order sum) |
| 5 | −8Z²Q₁₄, −4Z²Q₁₆, −8E₀ZQ₁₃, ZQ₁Q₇, −(19/15)ZQ₃, −(38/5)ZQ₁₈, 4ZQ₂₄, −(1/5)ZQ₆₂, 4E₄Q₇, −(39/10)Q₆T | leading-order (hydrogenic) values only |
| 4 | 4ZQ₁₇, (26/5)Q₁₀ | nothing (they feed c₂) |

E₀'s first-order correction is ⟨1/r₁₂⟩₀ (137/729, 1481/6561); E₄'s, Q₁'s and the rest need Dalgarno–Lewis functions or Sturmian sums.

**J dependence.** eq:3 is the J-centroid formula. Table 2 gives different c₁⁽⁷,¹⁾ for 2³P₀ and 2³P₂, so YPP23 adds J-dependent log terms elsewhere (not yet located). They are needed before the 2³P₀ and 2³P₂ values can be compared.

## 4. Results of run 1 (all exact unless labelled)

**Leading-order values** (Z-scaled, Z = 1; ⟨Q⟩(Z) = Z^k ⟨Q⟩₀ + O(Z^(k−1))), from [hydrogenic_lo.py](hydrogenic_lo.py) (output in [c1_parts_output.txt](c1_parts_output.txt), end):

| Q | k | 1s2s ³S | 1s2p ³P |
|---|---|---|---|
| Q₁ = 4πδ³(r₁) | 3 | 9/4 | 2 |
| Q₃ = 4πδ³(r₁)/r₂ | 4 | 49/108 | 1/2 |
| Q₆T = 4π p δ³(r) p | 5 | 1/162 | 13/486 |
| Q₇ = 1/r | 1 | 137/729 | 1481/6561 |
| Q₁₁ = 1/r₁² | 2 | 9/8 | 25/24 |
| Q₁₂ = 1/(r₁r₂) | 2 | 601/2916 | 1/4 |
| Q₁₃ = 1/(r₁r) | 2 | 721/5832 | 2675/17496 |
| Q₁₄ = 1/(r₁r₂r) | 3 | 23/486 | 109/1458 |
| Q₁₅ = 1/(r₁²r₂) | 3 | 473/1944 | 7/24 |
| Q₁₆ = 1/(r₁²r) | 3 | −1673/1944 + ln(9·3^(1/4)/4) = 0.224 986 580 564 | −835/1944 + ln(9·2^(601/729)/8) = 0.259 698 612 497 |
| Q₁₈ = (r₁·r)/(r₁³r³) | 4 | 176/81 + ln(16√3/243) = 0.001 672 929 406 | 308/243 + ln(16·2^(128/243)/81) = 0.010 743 843 747 |
| Q₅₃ = 1/r₁ | 1 | 5/8 | 5/8 |
| Q₆₂ = rⁱrʲ(δⁱʲr₁² − 3r₁ⁱr₁ʲ)/(r₁⁵r³) | 4 | 15319/162 + (5576/27) ln 2 − (1731/8) ln 3 = −0.002 776 720 973 | 28591/486 + (37960/243) ln 2 − (1217/8) ln 3 = −0.017 888 347 564 |
| E₄ (one-electron Dirac α⁴) | 4 | −21/128 | −55/384 (2p J-centroid) |

How they were checked:
- normalization 1 and ⟨1/r₁₂⟩ = 137/729, 1481/6561, the textbook J − K values, by two routes (Hylleraas coordinates; Laplace expansion with Slater integrals);
- Q₁, Q₁₁, Q₁₂, Q₅₃ against one-line closed forms; Q₁₃ and Q₁₄ by the Slater route (exact agreement); Q₆T by a separate radial formula (exact agreement);
- every multiplicative value against product Gauss–Legendre quadrature with no symbolic integration ([check_lo_numeric.py](check_lo_numeric.py), output [check_lo_numeric_output.txt](check_lo_numeric_output.txt)): largest difference 6 × 10⁻¹³ (Q₆₂, from cancellation near r₁ → 0), all others ≤ 2 × 10⁻¹⁵;
- plausibility against PYP21 Table 4 at Z = 2 (correlated values): ratios 0.09 (Q₆T, 2³P) to 0.99 (Q₁, 2³P), smaller for operators that weight the outer electron near the nucleus, as screening predicts. Not a precision test.
- Q₆₂ is computed with the angle between r₁ and r₂ integrated first, the spherical prescription C4a requires for its traceless kernel.

**Exact checks of conventions against YPP23 (output section 3a).** c₀⁽⁷,²⁾ = −Q₁,₀/(2π) = −9/(8π) = −0.358 099 and −1/π = −0.318 310, as printed. The Z⁵ part of E_rad2 = Z²B₅₀Q₁/(2π²) equals YPP23's c₁⁽⁷,⁰⁾(2loop) = (B₅₀/π²)(1 + δ_l0/n³) (line 537) exactly. Also: c₁⁽⁷,²⁾/c₀⁽⁷,²⁾ = −0.187 98 (2³S) and −0.085 95 (2³P) from Table 2 equal δ₁/δ₀ with Drake's δ₁ (YPP23 line 563) and δ₀ = 9/8, 1, so δ₁ is the 1/Z coefficient of ⟨δ³(r₁) + δ³(r₂)⟩ in units of Z³/π.

**The p = 5 part of c₁⁽⁷,¹⁾ (output section 3b; incomplete, Q₂₄ missing):** −0.103 113 (2³S), −0.144 938 (2³P). This is one piece of c₁⁽⁷,¹⁾ and cannot be compared with anything until the p = 6 corrections and Q₂₄ are in.

**E_exch's Z⁵ coefficient of ln(α⁻²/2) (output section 3c):** (1/π)[−(22/45)q₃ − (19/90)q₆T + (2/15)q₁₈ − (1/15)q₆₂] =
- 2³S: −90943/(14580π) − 1072 ln 2/(81π) + 553 ln 3/(40π) = **−0.070 889 420 484**;
- 2³P (centroid): −175093/(43740π) − 2384 ln 2/(243π) + 1153 ln 3/(120π) = **−0.078 770 995 402**.

Since eq:3's log coefficients are exactly PYP21's (section 2), this is the E_exch share of c₁⁽⁷,¹⁾, and under the convention "two-photon part = PYP21's E_exch" it is H1's c₇₁,N. H1's joint fit estimated c₇₁,N = −0.10 ± 0.06 (2³S; consistent), +0.15 ± 0.05 (2³P₀) and +0.14 ± 0.09 (2³P₂) (not consistent; H1 found these depend on the fit form). Read with section 5 before using it.

## 5. Is PYP21's E_exch the all-order "two-photon" part? (output section 3d)

H1 split the all-order data into radiative (R) and two-photon (N) groups, and its c₇₁,N is the ln[(Zα)⁻²] coefficient of the N group. The natural NRQED counterpart of N is PYP21's E_exch (the photon-exchange contribution, PYP20). *That identification is a judgment.* One computed fact bears on it:

- In E_exch, each logarithmic operator pairs with a ln(α⁻²/2) term: (Q₅₂ ↔ ZQ₃), (Q₅₄ ↔ Q₁₀), (Q₅₈ ↔ ZQ₁₈), (Q₆₃ ↔ ZQ₆₂), and the regularized Q₅₅, Q₆₀ ↔ Q₆T. With YPP23's split Q = Q̃ + (ln Z terms) (lines 298–307), the coefficients a (of ln α⁻²) and b (of ln Z) are: Q₃: a = −22/45, b = −44/45; Q₁₀: −4/15, −8/15; Q₁₈: 2/15, 4/15; Q₆₂: −1/15, −2/15; Q₆T: −19/90, 9/5.
- A ln[(Zα)⁻²] structure needs b = −2a. For Q₃, Q₁₀, Q₁₈ and Q₆₂ it is b = +2a, so E_exch's logarithms combine as ln(α⁻²Z²); for Q₆T neither.
- So **E_exch alone is not a ln(Zα)-consistent subset.** The total is (YPP23 lines 196–199, and our check 1b for the log coefficients), so the compensating ln Z terms must sit in other parts, most likely the low-energy (relativistic Bethe-log) part E_L, whose two-electron pieces (one electron emits the soft photon, the other absorbs it) are two-photon exchange in the all-order language. H1's reviewer raised the same point for the α⁵ Bethe logarithm.
- Consequence: the number in section 4 is the two-photon log coefficient only if the all-order N group corresponds to E_exch alone. Whether it does, and where the compensating ln Z terms and with them part of T_N belong, is not settled here. **It is not yet a determination of c₇₁,N**; it is the E_exch share of c₁⁽⁷,¹⁾, exact.

## 6. Next steps (for the next run)

1. **First-order 1/Z corrections.** [first_order_delta.py](first_order_delta.py) sets up first-order perturbation theory for one-body operators: A₁ = −2⟨f|1/r₁₂|ψ₀⟩, with f built from one-body Dalgarno–Lewis functions u_n, (h − ε_n)u_n = (a − ⟨a⟩_n)φ_n, u_n ⊥ φ_n, and four Slater integrals T1–T4 (formula in its docstring). For a = 2πδ³(r) the 1s function is solved and verified exactly in run 1: u₁ₛ(r) = e^(−r)[2/r − 4r − 4 ln r − 4 ln 2 + 10 − 4γ] (the ODE, the 1/r source term R(0)/r and orthogonality checked). The 2s function did not come out: the run-1 ansatz e^(−r/2)[R(0)/r + (b₀ + b₁r + b₂r²) ln r + polynomial] made SymPy too slow (stopped after 4 minutes, twice). Next: solve the radial equation by reduction of order (one homogeneous solution is r·R₂₀), or with a Sturmian (Laguerre) basis, then check δ₁ against Drake's −0.211 484 and −0.085 951 (YPP23 line 563), which also reproduces c₁⁽⁷,²⁾. The same machinery then gives the first-order corrections of E₄, Q₄, Q₁₁, Q₁₂, Q₁₅, Q₂₁, Q₂₂, Q₂₈, Q₅₁, Q₅₃, Q̃₅₇ (one-body or products of one-body operators; products need the two-electron f with both electrons' DL functions).
2. **Q₂₄** at leading order (gradient operator; for 2³S it reduces to a multiplicative kernel with radial derivatives; for 2³P the M-averaged vector algebra is needed).
3. **S_HR at leading order and its first-order correction**: the hydrogenic reduced Green's function (Sturmian sums), for H_R and H_R′ of YPP23 lines 327–337.
4. Then c₁⁽⁷,¹⁾ for 2³S and the centroid of 2³P, compared with Table 2. Locate YPP23's J-dependent log terms for 2³P₀ and 2³P₂.
5. Then E⁽⁷,⁰⁾: transcribe eq:4 (with a mechanical reading), its p = 5 operators (Q₂₅, Q₅₉, Q₆₁, Q̃₅₂, Q̃₅₅, Q̃₅₈, Q̃₆₀, Q̃₆₃, Q₉Q₅₃), E_sec, and β_L's 1/Z coefficient (relativistic Bethe log; a separate, large piece; consider a `needs-spark` task).

## 7. Files

| File | What it is |
|---|---|
| [hydrogenic_lo.py](hydrogenic_lo.py) | Exact leading-order expectation values (two routes for 1/r₁₂-type operators) |
| [check_lo_numeric.py](check_lo_numeric.py), [check_lo_numeric_output.txt](check_lo_numeric_output.txt) | Floating-point check by product quadrature (about 10 s) |
| [c1_parts.py](c1_parts.py), [c1_parts_output.txt](c1_parts_output.txt) | Transcription and checks of eq:3, power counting, exact pieces (about 10 s; `--source helike_ma7_4.tex` adds the mechanical reading) |
| [first_order_delta.py](first_order_delta.py) | Work in progress: Dalgarno–Lewis first-order corrections (1s solved; 2s not yet). Not run to completion; no output committed |
| [../../../tests/test_h2_c1.py](../../../tests/test_h2_c1.py) | Tests |

The arXiv sources are not stored in the repository: YPP23 2211.17062v1 (e-print SHA-256 7c735565…2df8), PYP21 2103.01037v2 (baae273a…), PYP20 2004.12728v2 (e5d6fb59…2cbe4c53), downloaded 2026-12-14 from https://arxiv.org/e-print/.
