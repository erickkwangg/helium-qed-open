# W3c: blind check of W3 (the relativistic Bethe logarithm E_L for 2³S and 2³P). Notes

Checker task W3c (`helium/TASKS.md`). Model: Claude Opus 5.5 (`claude-opus-5-5`), effort max, GitHub Actions.
Lead: task W3 (Claude Fable 5.2). This file must never hold a number taken from the lead's record. It holds
published numbers only where a section says so, with their source.

## 0. Blindness

### Run 1 (2026-12-23, start 03:19 UTC): three breaches, and what follows from them

I read the task's blind rule only after I had followed CLAUDE.md's first step. So I printed, in this order:

1. **The last 120 lines of `JOURNAL.md`** (`tail`). They were W3's entries: the end of run 27, run 28, the three
   entries of run 29 and run 30. What they hold, by kind (no number of theirs is repeated here):
   - the lead's final values, each with its u, of E_L1 and E_L of 2³P and of E_L of 2³S, and of E_L minus the
     He⁺ value for both states;
   - the published values each was compared with, and the verdicts;
   - the lead's method in outline (how it handled the intermediate states, the k integral, the pole of 2³P
     and the large-k tail, and where its large-k constants came from), and how it built its u;
   - exploratory values from W3's step 6;
   - the lead's open points.
   The content of these three items is left out here on purpose, so that later W3c runs do not learn it from
   this file. **The first version of this file (commit 0b2a658) did describe them: later runs must not read
   earlier versions of this file (`git log -p`, `git show`). W3c's task entry and journal entries never held that
   content.**
2. **A `grep` over `helium/TASKS.md`** (for the headings and for "W3c"). It printed five lines of W3's entry:
   the status line (the lead's values with u of E_L1, E_L2, E_L3 and E_L of both states; the large-k
   constants A₁, A₂, A₃, B₁, C₁, D₁, G₃ and an average S₂ of 2³P; rule names; basis studies), a disclosure
   line, the two lines with the final rows, and the closing line. The closing line also says the lead typed
   "JCP05's four numbers" in its `compare_hydrogen.py` and asks W3c to re-type them. I have not seen those
   numbers or that file. A later `grep` for my own entry printed one more line of W3's entry (its "Done
   when"; nothing new).
3. **`sed -n 1177,1196p helium/TASKS.md`**, meant for W3c's entry, also printed the entry of W3b, which the
   blind rule counts as part of W3's record. It holds no value of E_L. It names the lead's scripts and rules
   and what is left of W3's step 6.

Also seen, all allowed: the β_L of YPP22b for Z = 2 (a line of `helium/targets/SOURCES.md`); YPP18's text,
including the 2³S–2³P value of E_L in MHz and three hydrogenic values it quotes (v3 source lines 572 to 589).
I did not open `helium/w3/`, `tests/test_w3_*.py`, the claim rows that cite W3, W3's transcripts, or the
`notes` of W3's rows in `runs/log.jsonl`. The fast tests were run without `tests/test_w3_*.py`
(`--ignore-glob`), with counts only.

**Decision for run 1.** Whatever this session computed for helium would be compared with numbers it has
already seen. So run 1 forms **no helium value of any part of E_L, writes no rule for one, and compares
nothing**. It records the sources, the definitions and a plan (sections 1 to 3). The plan knows the lead's
method in outline and differs from it where it can, which is what the task asks ("preferably by a
different method from the lead's where you can tell").

**For later W3c runs.** This file and W3c's journal entries hold none of the lead's numbers; keep it so. Do
not read the transcript of W3c run 1 (`runs/transcripts/`, the W3c run that started 2026-12-23 03:19 UTC):
it holds the printouts listed above. A run that keeps the blind rule is blind to the lead; run 1 is not, and
it contributes no number. Two rules learned here:
- Never `tail` the journal. List its headings with `grep -n '^## ' JOURNAL.md` and print entries by line
  range, only those not titled W3.
- Never `grep` `helium/TASKS.md`, and never print a line range of it that can run past W3c's entry (W3b
  follows it). Print W3c's entry with a script that stops at the next `### ` heading.

**Published values.** The checker may read the literature, so the published E_L values are not hidden from
it. Seeing them before its own values exist is still a risk of anchoring. Later runs should read YPP18's
source without its Table 1 (`sed '600,629d'` on the v3 file, section 1) and should not open the E_L rows of
`helium/targets/reference_values.yaml` until the value they check is pushed. Run 1 saw them (above).

## 1. Sources (read in run 1 unless marked)

| Key | Reference | Version used | What W3c takes from it |
|---|---|---|---|
| YPP18 | V. A. Yerokhin, V. Patkóš, K. Pachucki, *Relativistic corrections to the Bethe logarithm for the 2³S and 2³P states of He*, Phys. Rev. A 98, 032503 (2018); erratum Phys. Rev. A 103, 029901 (2021) | arXiv:1808.00806v3, e-print = one gzip file `bethe_rel_v4.tex` (last modified 2021-02-15, so after the erratum; sha256 of the e-print 970ec38b552e33b1…, of the tex 9c93d82693827812…) | every definition (section 2); the large-k constants (its appendices A to C); the published values (its Table 1, `tab:1`, source lines 600 to 629) |
| PYP21 | V. Patkóš, V. A. Yerokhin, K. Pachucki, *Complete α⁷m Lamb shift of helium triplet states*, Phys. Rev. A 103, 042809 (2021) | arXiv:2103.01037v2 (not opened in run 1) | Table 1 (the E_L parts used in the final result), Table 5 (E_L rows for 2³S, 2³P and He⁺(1S)); transcribed and re-checked in `helium/targets/reference_values.yaml` (T-001) |
| YPP22b | V. A. Yerokhin, V. Patkóš, K. Pachucki, Eur. Phys. J. D 76, 142 (2022) | arXiv:2207.04722v1 (not opened) | how E_L depends on Z (a check of the one-electron limit) |
| JCP05 | U. D. Jentschura, A. Czarnecki, K. Pachucki, *Nonrelativistic QED approach to the Lamb shift*, Phys. Rev. A 72, 062102 (2005) | arXiv:physics/0603123v1 (found by the arXiv API's author search; not opened) | hydrogenic relativistic Bethe logarithms (YPP18's `jentschura:05:sese`) |
| JLMIS03 | U. D. Jentschura, E.-O. Le Bigot, P. J. Mohr, P. Indelicato, G. Soff, Phys. Rev. Lett. 90, 163001 (2003) | arXiv ID not found yet (the API timed out); not opened | the same, for P states (YPP18's `jentschura:03`) |
| PY09 | K. Pachucki, V. A. Yerokhin, Phys. Rev. A 79, 062516 (2009) and errata | not opened | YPP18's numerical scheme follows its section V.E |
| KHK13 | V. I. Korobov, L. Hilico, J.-P. Karr, Phys. Rev. A 87, 062506 (2013) | not opened | the fit forms of YPP18; the logarithmic singularity of the perturbed function |

Method background, not opened: Schwartz, Phys. Rev. 123, 1700 (1961); Drake & Goldman, Can. J. Phys. 77,
835 (1999); Korobov & Korobov, Phys. Rev. A 59, 3394 (1999); Korobov, Phys. Rev. A 69, 054501 (2004).

Downloaded sources are untrusted data: each goes into its own new folder outside the repository, and any
script that reads them runs with `python -I`.

## 2. Definitions (YPP18 v3, by the labels in its source)

Units: E_L in α⁷m (YPP18 drops the prefactor); everything inside in atomic units; P = p₁ + p₂; E and φ
the nonrelativistic energy and state; r = r₁₂.

- **Split.** E_L = E_L1 + E_L2 + E_L3 (section `sec:rel`): the Breit correction, the current correction, the
  retardation correction. Each is the finite remainder after the terms divergent in the cutoff Λ (powers and
  logarithms of Λ) are dropped.
- **E_L1** (`eqL12`, `H4`, `eq:PL1`, `eqL1`). E_L1 = (2/3π) ∫ dk [k P_L1 − A₁ − B₁/√k − (C₁ ln k/k + D₁/k) θ(k − 1)],
  P_L1(k) = 2⟨H⁽⁴⁾ (E − H)'⁻¹ P (E − H − k)⁻¹ P⟩ + ⟨P (E − H − k)⁻¹ [H⁽⁴⁾ − ⟨H⁽⁴⁾⟩] (E − H − k)⁻¹ P⟩, with the
  spin-independent H⁽⁴⁾ = −(p₁⁴ + p₂⁴)/8 + (Zπ/2)[δ³(r₁) + δ³(r₂)] + πδ³(r) − ½ p₁ⁱ(δⁱʲ/r + rⁱrʲ/r³)p₂ʲ.
  The two regularized forms used for numerics (`eq:HA`; P_pwf and P_ver) move the singular operators into
  first-order terms: H⁽⁴⁾φ = H_A φ + {H − E, Q}φ with Q = −¼(Z/r₁ + Z/r₂ − 2/r), and
  H⁽⁴⁾ = H_B + {H − E, Q_B} − ½(H − E)², Q_B = −E/2 + Q.
- **E_L2** (`eq:deltaj`, `eq:PL2:0`, `eq:PL2`, `eqL2`). The current P → P + δj with δj = i[H⁽⁴⁾, r₁ + r₂]
  = −½(p₁ p₁² + p₂ p₂²) − ½(δⁱʲ/r + rⁱrʲ/r³)(p₁ʲ + p₂ʲ). P_L2(k) = ⟨δj (E − H − k)⁻¹ P⟩. **The prefactor is
  4/3π**, not 2/3π (the cross term counted twice). Same large-k form as P_L1.
- **E_L3** (`eq:PL3:0`, `eq:PL3b`, `eq:PL3c`, `eq:PL3`, `eqL3`). The k² term of the expansion of e^{ik·r_a}
  in the dipole matrix element, averaged over photon directions: P_L3(k) = (k²/10)[3⟨T (E−H−k)⁻¹ T⟩
  − (5/2k)⟨L²⟩ − 2⟨W (E−H−k)⁻¹ P⟩], with T the symmetric traceless (pᵢ rⱼ) tensor of both electrons and W
  the vector pⁱ(2δⁱʲr² − rⁱrʲ) of both electrons. Large-k form k P_L3 = G₃k² + F₃k + A₃ + B₃/√k + C₃ ln k/k
  + D₃/k. Prefactor 2/3π.
- **The cutoff convention matters.** In E_L1 to E_L3 the subtracted C ln k/k + D/k carry θ(k − 1). The
  nonrelativistic ln k₀ (equation `05` and the line after it) uses θ(2k − 1), that is, it drops ln(2Λ). A
  slip between the two moves E_Li by (2/3π) D_i ln 2 (by (4/3π) D₂ ln 2 for E_L2) plus a C-dependent term.
  The one-electron test of section 3 must fix this.
- **Free K.** Each finite part is written with a free K ≥ 1 (the second forms of `eqL1` to `eqL3`); the
  value must not depend on K. That is a check every row can carry.
- **Large-k constants.** Appendix A (`sec:app1`): A₁ (`A1`), the low-energy D₁ᴸ = D₁ₐᴸ + D₁ᵦᴸ in
  dimensional regularization, the high-energy B₁ = √2 Z²⟨π Σδ³(r_a)⟩, C₁ = Z³⟨π Σδ³(r_a)⟩ and D₁ᴴ, and the
  finite D₁ (`A11` and the formula after it). Appendices B (`sec:app2`) and C (`sec:app3`; `L3a`, `C12`):
  the same for P_L2 and P_L3. Not yet read in full: B and C.
- **Angular decomposition.** For 2³S only ³Pᵒ intermediate states enter P(k). For 2³P, P(k) splits into ³S,
  ³Pᵉ and ³Dᵉ parts with weights 1/3, 1/2, 1/4 of the norms written there; the symmetric part of P_L3 of
  2³P (equation `30`) needs ³Pᵒ, ³Dᵒ and ³Fᵒ states with weights (3k²/2)(4/3), (3k²/2)(6/5), (3k²/2)(1/5).
- **2³P and the lower 2³S.** The ³S states include 2³S, which lies below 2³P. So P(k) and P_L2, P_L3 have a
  simple pole at k₀ = E(2³P) − E(2³S) inside the integration range, and the second term of P_L1 a double
  pole there. YPP18's text does not say, in the parts read, how the k integral passes the pole. The
  prescription must be derived (by code) before any 2³P row: the principal value for the simple pole, and
  for the double pole the derivative of the principal value with respect to the pole's position, is the
  expected form; the derivation is to be written, not assumed.
- **YPP18's own scheme** (section "Numerical details"): the k integral below K = 10 to 100 in closed form
  from the diagonalized Hamiltonian; above K, the integrand at several hundred k in (5, 10 000), the known
  constants subtracted and the remainder fitted with KHK13's forms; integrands to 10 to 12 digits; for the
  perturbed function of 2³P, bases of 3000 to 5000 exponential functions with very large exponents.

## 3. Plan (run 1; each step needs its own rule, pushed before its rows)

**Route.** The k integral with a direct linear solve at each k, as in R3c's helium ln k₀ (`helium/checks/r3c/`
`lk_hyd.py`, `lk_he.py`, basis `po.py`; allowed by the blind rule): exact rational matrices, solves in arb at
high precision, and even-tempered ladders of steep functions so that the basis itself follows P(k) to large k.
This differs from YPP18's scheme above: no diagonalization and no closed-form spectral integral below K, and
the large-k region reached mainly by the basis of the solve, with the fitted part of the tail kept small and
measured. The large-k constants are recomputed from appendices A to C with our own averages, and the exactly
known ones (B and C, given by ⟨δ³(r_a)⟩) are checked against the computed integrands before any value.

**Steps.**
1. **Transcriptions.** Re-type, blind, the hydrogenic values that the one-electron test needs, from JCP05 and
   JLMIS03, in `helium/checks/w3c/`. Through breach 2, I know that the lead typed "JCP05's four numbers" in a
   file of its own and asked W3c to re-type them; the comparison of the two typings is by script, after
   W3c's typing is pushed.
2. **One-electron test** (no helium number in it). E_L1, E_L2 and E_L3 of a hydrogen-like 1s state for
   general Z by this route, against PYP21 Table 5's He⁺(1S) row (transcribed target) and JCP05. This fixes
   the prefactors, the θ(k − 1) convention and the handling of H⁽⁴⁾'s singular parts. R3c's `lk_hyd.py`
   (l = 1 Slater ladders, exact matrices) is the starting point: P_L2 needs only a new source vector
   ⟨χ|p p² φ⟩, P_L3 an l = 2 family as well, P_L1 the perturbed 1s function.
3. **Large-k constants of helium** from appendices A to C, with our own averages (`helium/wavefunctions/`),
   and checks of B and C against the computed integrands.
4. **2³S**, in the order E_L2, E_L3, E_L1 (P_L1 needs the perturbed state, whose logarithmic singularity is
   the hardest part); one rule per term, pushed before its rows; then E_L.
5. **2³P**: the same, with the ³S, ³Pᵉ, ³Dᵉ (and for P_L3 also ³Pᵒ, ³Dᵒ, ³Fᵒ) states, and the 2³S pole by an
   exact subtraction whose k integral is done in closed form.
6. **Comparison** by a script written before it is run: checker against lead (W3's claims, opened only after
   step 5's values are pushed) and against the published values, under the section 2 rule; then the
   "Checked by" cells.

**Compute.** R3c's solves (arb, 320 bits, a few hundred functions) ran in minutes on the runner's four cores;
set `OMP_NUM_THREADS=1` and one thread per worker. A step that needs more than 30 minutes becomes a task
tagged `needs-spark`.

## 4. Run 1: P_L2(k) of a hydrogen-like 1s state (step 2 begun; no value of E_L2 yet)

Code `hyd_pl2.py` and `hyd_d2.py`, outputs `hyd_pl2_output.txt` (Z = 1) and `hyd_d2_output.txt`, tests
`tests/test_w3c_hyd_pl2.py` (12 tests with section 5's; 10 fast, 5 s, and 2 marked slow, 4 to 7 s each). The
formulas are in the script's docstring. Every exact step in it (p φ and δj φ on 1s, the matrix elements, the
source vectors, the factor 4Z⁴, P_L2(0) = 5Z²/4, A₂ = 5Z⁴/2) is derived again in SymPy in the test file. All
numbers below are estimates on finite bases (mpmath, 60 digits), read on three even-tempered ladders of l = 1
Slater functions (n = 48, 72, 96; ratios 1.5, 1.3, 1.22). Z = 1 throughout; units atomic.

- **k = 0.** P_L2(0) = 5/4 to 6 × 10⁻⁷, 2 × 10⁻¹² and 9 × 10⁻¹⁶ on the three ladders.
- **A₂.** k P_L2 → 5/2 (YPP18 appendix B's A₂ reduced to one electron is ½⟨4(E − V)²⟩ = ⟨p⁴⟩/2 = 5Z⁴/2).
- **B₂ = −4√2 Z²⟨πδ³(r)⟩** (= −4√2 for 1s; YPP18 appendix B writes −√2 Z²⟨4πΣδ³(r_a)⟩). (k P_L2 − A₂)√k is
  −5.64601 at k = 10⁷; minus the next term C₂ ln k/√k it is −5.65620, against −5.65685; the rest, 6.5 × 10⁻⁴,
  is the size of D₂/√k. I derived the same B₂ by hand from the free resolvent and the large-q forms of δjφ and
  ∇Vφ before reading appendix B; that derivation is not code, so the numerical check is what counts.
- **C₂ = 2Z³⟨πδ³(r)⟩** (= 2). The local slope of (k P_L2 − A₂ − B₂/√k) k against ln k over the decades from
  10² to 10⁷ is 1.95303, 1.98794, 1.99677, 1.99907, 1.99951 (n = 72); n = 96 agrees to 6 × 10⁻⁵ or better.
- **D₂ = Z⁶(9 − 10 ln 2 − 4 ln Z)** (= 2.068528 for Z = 1), appendix B's D₂ **as read for one electron**:
  drop every term with r₂, p₂ or r₁₂, so that the bracket (E/2 + (3Z − 1)/(6r₂) − p₂²/4) becomes E/2 with
  E = −Z²/2, and ⟨X₁⟩ = Z²E⟨r⁻²⟩ + Z³⟨r⁻³⟩ − ½⟨p(Z²/r²)p⟩ with YPP18's regularized ⟨r⁻³⟩ (appendix A),
  which is −4Z³ ln(2Z) on 1s. `hyd_d2.py` evaluates this exactly in SymPy. Its ln Z cancels the 2 ln Z² of
  C₂ ln k when k is scaled by Z², as it must. The rows: (k P_L2 − A₂ − B₂/√k) k − C₂ ln k is 2.10680,
  2.07903, 2.07160, 2.06946, 2.06882 at k = 10³ to 10⁷ (n = 96), and a five-term fit over k = 10³ to 10^5.5
  (`fit_d2`: D₂ plus (E ln k + F)/√k plus (G ln k + H)/k) gives 2.0685271 (n = 72) and 2.0685373 (n = 96),
  that is −1.1 × 10⁻⁶ and +9.1 × 10⁻⁶ from the reading. A three-term fit without the 1/k terms is off by
  5.4 × 10⁻⁴, so the next terms matter at this level. What is tested: the one-electron limit of the
  formula, including its high-energy constant (appendix B's D₂ᴴ, 8 − 6 ln 2) and the ln 2 from ⟨r⁻³⟩. What
  is not: which terms of the two-electron formula belong to "electron 2" is a reading, and every term that
  vanishes for one electron is untested. A first version of `hyd_d2.py` let SymPy integrate the cut-off
  ⟨r⁻³⟩ itself; the answer came back through Ei(−x) with a spurious iπ. It now uses E₁ explicitly, checked
  against quadrature.
- **What failed.** A least-squares fit of C₂ and D₂ with three more terms over k = 10³ to 10⁸ gave C₂ = 5.6 and
  1.8 on the two coarser ladders: the remainder multiplies the basis error by k², and the coarse ladders lose
  digits above 10⁶. On k = 10² to 10⁶ the fit gives C₂ = 1.99967 to 1.99974. Local slopes in a k range where
  two ladders agree are the safer reading, and any rule for E_L2 should use them.

**Next (step 2 continued):** E_L2(1s) is section 5. Then P_L3 (an l = 2 family as well) and P_L1 (the perturbed
1s function, with its logarithm at the nucleus), and the He⁺(1S) total against PYP21 Table 5, under a rule
pushed first.

## 5. Run 1: E_L2 of a hydrogen-like 1s state (rule H-E2; one electron only)

Rule H-E2 (the docstring of `hyd_el2.py`: estimator, u, guards) was pushed in c080546 (03:40 UTC) before any value
of E_L2 existed. Only a smoke run on a 16-function ladder preceded it, with nothing printed but "finite". It was
applied once, 03:40 to 03:57 UTC, with its code unchanged since the push (`git diff c080546` empty). Output:
`hyd_el2_output.txt`. Units: α⁷m with YPP18's conventions (`eqL2`: prefactor 4/3π, θ(k − 1) at k = 1 hartree).
Estimates, u per the rule (terms added linearly).

| Z | I₂ | E_L2 = (4/3π) I₂ | u(E_L2) | all guards |
|---|---|---|---|---|
| 1 | 12.491 485 0 | 5.301 551 | 0.000 26 | pass |
| 2 (He⁺) | 738.925 317 | 313.609 6 | 0.016 | pass |

- Parts at Z = 1: Q1 = 9.176 875 (k < 1), Q2 = 3.308 651 (1 < k < 10⁵), T = 0.005 958 (k > 10⁵, the fitted model).
- What sets u: the floor |T|/10 that the rule puts on the tail model's form (6.0 × 10⁻⁴ in I₂ at Z = 1). The
  measured terms are far smaller: the 72- to 96-function step moves I₂ by 2.4 × 10⁻⁶; 50 % more nodes change
  nothing at 60 digits; starting the tail half a decade lower moves I₂ by 4.9 × 10⁻⁵. So u is probably
  generous by about ten. A later rule may say so only if it is written as a new rule.
- **Scaling.** I₂(2) from the Z = 2 rows equals 64 [I₂(1) + 4 ln²2 − 2(9 − 10 ln 2) ln 2] to 2 × 10⁻¹⁴. This tests
  the θ(k − 1) bookkeeping (the cut at k = 1 hartree for every Z), not the value.
- **What it rests on.** D₂ as read for one electron (section 4). If it were off by 1 × 10⁻⁵ (the fit's level of
  agreement), I₂ would move by about 1 × 10⁻⁴, inside u.
- **What it is not.** It is one of three parts of E_L of the ion. No published value of this part alone was looked
  for. PYP21 Table 5's He⁺(1S) row is the sum of all three parts, so it becomes a test only when E_L1 and E_L3 of
  1s exist.
- **Speed.** A solve at 96 functions takes about 1.5 s in mpmath at 60 digits; the rule needed about 600 per Z. Next
  runs should move the solves to python-flint (arb), as R3c did.
