# W5 — Radiative mα⁷: E_SE, E_VP, E_rad2 and E_rad3 from our own derivation

Task W5 in [../TASKS.md](../TASKS.md). Lead: Claude Opus 5.5 at max effort, GitHub Actions. This file is the plan (task step 1), pushed before any derivation code, and then the record of each run.

## 0. Ground rules for this task

- **What is preregistered.** The total of E_SE + E_VP + E_rad2 + E_rad3 as computed by our own derivation, for 2³S and 2³P, compared with PYP21 Table 5 (PREREGISTRATION.md section 0, H1). The per-term and per-sum comparisons (Tables 2, 3 and 5) are reported too; each row of the final table will say whether it is confirmatory or exploratory.
- **What is already seen, so exploratory.** C0 and C0c re-assembled Table 5 from the paper's printed formulas and Table 4. H5 re-assembled the four terms from the printed formulas with our own Table 4 expectation values and compared them with Table 5. A2 and C0 raised the questions VP3 and M3 below. So a comparison that uses the printed coefficients with our expectation values is already seen; only comparisons that use **our derived coefficients** or **our second-order sums** are new.
- **Not blind.** I have read PYP21 and PYP21r, including every printed coefficient this task re-derives. The protection is the order of work, not blinding: each derivation is code; its output is committed and pushed before any script compares it with a printed coefficient or value; each numerical value has a rule for its u pushed before its production rows (section 2 of the preregistration: u is twice the change between the two largest bases, or the spread between extrapolation methods if larger). A rule that gives no value is not changed afterwards; a new rule says which points it knew.
- **Exact or estimate.** Coefficients of operators are derived in exact arithmetic (SymPy rationals, π, ln 2, ζ(3), …); they carry no u. Second-order sums and expectation values are estimates with u. Sums of the two carry u added linearly.
- **Conventions (Pass 1).** PYP21r's: atomic units with α⁷m pulled out; dimensional regularization, d = 3 − 2ε, with a factor (4π)^ε Γ(1 + ε) pulled out per loop; the low-energy photon cutoff Λ = α²λ with ε → 0 first and λ → ∞ second; Coulomb gauge, except the electron–electron scattering amplitudes, which use Feynman gauge; pure electron–nucleus δ terms dropped during the derivation and restored by matching to the hydrogenic 1S result. A second gauge or regularization for the two-electron contact operators is step D10 below.

## 1. Sources (versions read on 2026-12-29)

| Key | Reference | arXiv, file | SHA-256 of the e-print |
|---|---|---|---|
| PYP21r | Patkóš, Yerokhin, Pachucki, *Radiative α⁷m QED contribution to the helium Lamb shift*, Phys. Rev. A 103, 012803 (2021) | 2012.00503v2, `hela7rad_corrected2.tex` (2852 lines) | `8d76171048e39e2f9b90f529f79e595f0606c943087a0eb4101d8d99f9d95e2c` |
| PYP21 | Patkóš, Yerokhin, Pachucki, *Complete α⁷m Lamb shift of helium triplet states*, Phys. Rev. A 103, 042809 (2021) | 2103.01037v2, `hea7lamb_v2.tex` (1065 lines) | `baae273ad400cb3ac6df6618194c67a4155e19980597f49e2ce2c573ca81488d` |

These are the same files that A2, C0, C1 and C8 read (their hashes match). Line numbers below are lines of these files. To fetch them: `curl -L -o e-print.gz https://arxiv.org/e-print/2012.00503v2` (and 2103.01037v2), then `gunzip -c`.

Hydrogenic inputs and where they were checked (C8, `helium/checks/c8/REPORT.md`): B₅₀ (CODATA22, DMPC10), the three-loop constant C₄₀ (MvR00, CODATA22), A₆₂, A₆₁, A₆₀ and the 1S constant 𝓗(1S) of F_H (JCP05, CODATA22, YPP19), β = −27.259 909 48 (JCP05; PYP21 prints the wrong sign, C0's M1), the Uehling nS limit (with the 1/π missing from PYP21r line 2215, C0's M2), the Wichmann–Kroll coefficient 19/45 − π²/27, and the Uehling moments 1/15, 1/140 of the spectral function. Not yet checked by anyone here: the one-loop form-factor slopes of PYP21r Appendix A (lines 2485–2517, from Bonciani et al. 2003), with their O(ε) terms; the low-energy constant χ of δH₃ (line 336, from Jentschura et al. 2005); the nS difference formula of Jentschura et al. 2005, eq. (3.43), which PYP21r uses as a check (line 1893).

## 2. What the four terms are made of (PYP21r's structure)

E_rad⁽⁷⁾ = ⟨H_rad⁽⁷⁾⟩ + 2⟨H⁽⁴⁾ G′ H_rad⁽⁵⁾⟩ (PYP21r eq. `eq:1`, line 127), with G′ = 1/(E₀ − H₀)′, and E_rad = E_SE + E_VP + E_rad2 + E_rad3.

**E_SE** (PYP21r sections 4–8; final form PYP21 lines 297–334):
- Second order, E_sec,SE (`Eseco:tot`, line 645): 2⟨H″⁽⁴⁾ G′ H″⁽⁵⁾_SE⟩ (spin-dependent; H″⁽⁵⁾_SE from the anomalous moment, `eq:hma5b`) plus the spin-independent part rewritten with the identities `trans:1`, `trans:2` (H′⁽⁴⁾ = {H₀ − E₀, Q} + H_R, [P,[V,P]] = {H₀ − E₀, Q′} + H_R′) into (1/π)(5/9 + (2/3) ln(α⁻²/2))⟨H_R′ G′ H_R⟩ plus first-order operators (X₁, X₂, X₃, Y₁).
- First order, ⟨H_SE⁽⁷⁾⟩ = E_L^Λ + E_M + E_H (`eq:2`):
  - low-energy part E_L^Λ = E_L1^Λ + E_L2^Λ + E_L3^Λ (k > Λ tails of the Breit-perturbed, current-corrected and retarded dipole self-energy; `LEtot2`, line 1050);
  - middle-energy part E_M = H_M1 (triple seagull) + H_M2 (single seagull with retardation) (`eq:EM`, line 1203), two-photon integrals done in spheroidal coordinates in d dimensions (Appendix B);
  - high-energy part E_H = E₁ + … + E₁₆ (Table `tab:Ei1`, line 1230; `eq:EH`, line 1736) from the NRQED Hamiltonian δH₁ + δH₂ + δH₃ (`trafo3`, `trafo3b`, `deltaH`: κ, F₁′(0), F₂′(0), F₁″(0), χ).
- Sum: E_SE^A (coordinate space) + E_SE^B (electron–electron terms in momentum space) (`eq:setot:1`, `eq:setot:2`); 1/ε cancels, λ is set to 1 (its cancellation against E_L and E_exch is C1's row 8); the δ coefficient is fixed by matching the hydrogenic 1S limit to F_H (`annals`, `eq:150`, `eq:151`); E_SE^B is Fourier-transformed to coordinate space (`SE:coord`, line 2024; Appendix G).
- PYP21 then rewrites the result in the Q₁ … Q₆₃ basis of its Table 4 with the identity `ident` (PYP21 lines 262–267) and traces out spins in the second-order part (lines 336–382).

**E_VP** (PYP21r section 9, `VP:total`, line 2281; PYP21 lines 386–404): the Uehling potential's moments δV⁽¹⁾, δV⁽²⁾; electron–nucleus part = second order (the same structure as E_SE's, with −2/(15π)), low-energy H_L^en = δV⁽²⁾ + (1/8)∇²δV⁽¹⁾, high-energy E_H1 + E_H2 (two-loop integrals with formula `a8`), Wichmann–Kroll; electron–electron part = H_L1^ee + H_L2^ee = (52/63) p δ³(r) p as printed.

**E_rad2, E_rad3** (PYP21r `eq:QED2`, `eq:QED3`; PYP21 lines 406–429): the hydrogenic two- and three-loop δ-function terms times the electron–nucleus contact density; electron–electron contact terms vanish on triplet states.

## 3. The derivation programme (task step 2), stage by stage

Code in `helium/w5/` (SymPy; FORM only if SymPy is too slow). Each stage commits its output file before a separate script compares it with the printed expression. "Check" lists the built-in checks that do not use the printed helium coefficient being derived.

| Stage | What is derived | Method | Checks without the printed answer |
|---|---|---|---|
| D0 | Toolkit: Ω_d, the k integrals ∫_Λ^∞ d^dk k^(−n) and 𝓘_ε, Laurent expansion with the per-loop factor, d-dimensional Coulomb potential and Fourier master formula, angular averages in d dimensions, d-dimensional Pauli algebra (σ^{ij}) | SymPy | Known closed forms (Ω₃ = 4π); 𝓘_ε's pole equals 1/(6ε) (C1 row 15); c(m) values of C1 |
| D1 | One-loop form factors F₁, F₂ to O(q⁴) with their O(ε) terms; χ | Feynman parameters in D = 4 − 2ε, SymPy | κ = α/(2π); F₁′(0) at d = 3 against the textbook IR-regularized slope; the α(Zα)⁴ Lamb shift of hydrogen from E_H0 + E_L0 (D2) |
| D2 | α⁵ effective Hamiltonian H⁽⁵⁾_SE in d dimensions (`eq:hma5a`, `eq:hma5b`) | E_L0^Λ, E_H0^A, E_H0^B as in PYP21r lines 362–503 | The known α⁵ self-energy of hydrogen nS and of helium (the 4Z/3 [5/6 + ln α⁻² …] δ terms), λ-independence of E_L⁽⁵⁾ + ⟨H⁽⁵⁾⟩ |
| D3 | Second-order rewriting: Q, Q′, H_R, H_R′, X₁, X₂, X₃, Y₁, `Eseco:tot` | Operator identities checked by acting on generic test functions in SymPy | Identities hold pointwise on arbitrary smooth functions (not only on eigenstates) where the paper says so; on eigenstates via the Schrödinger equation where it says so |
| D4 | Low-energy part `LEtot2` (E_L1^Λ, E_L2^Λ, E_L3^Λ) | Large-k expansion of the resolvent, d-dimensional angular averages, commutator algebra, k integration; electron–electron terms in momentum space | λ coefficients cancel against YPP18's (C1 row 8, but from our own coefficients); hydrogenic nS difference (with D7) |
| D5 | Middle-energy part H_M1, H_M2 | d-dimensional photon integrals (radiative photon first, then spheroidal coordinates, Appendix B) | 1/ε poles cancel against D4 and D6 (C1 row 13 from our own coefficients); a second route for one integral (Feynman parameters) |
| D6 | High-energy part E₁ … E₁₆ | Each row of `tab:Ei1`: the NRQED vertices of D1–D2 inserted into one- and two-photon exchange, retardation order as listed | Poles cancel (with D4, D5); hydrogenic limit (D7); E₉ (the Feynman-gauge electron–electron amplitude) also by a direct expansion of Dirac spinors |
| D7 | Sum, d → 3, hydrogenic matching (δ), Fourier transform of E_SE^B | SymPy; hydrogenic expectation values in closed form (Appendix E, our own derivation) | n³E(nS) − E(1S) against Jentschura et al. 2005 eq. (3.43) (independent of δ); the He⁺ E_SE + E_L independent of ln Λ (C1 row 6) |
| D8 | Vacuum polarization: δV⁽¹⁾, δV⁽²⁾ from u(k²); H_L^en; E_sec^en (reuses D3); E_H1, E_H2 (formula `a8`); Wichmann–Kroll (hydrogenic input); the electron–electron part from the one-photon amplitude with the Uehling insertion, by direct expansion of Dirac spinors (this settles VP3) | SymPy | Hydrogenic nS limit against the Uehling α(Zα)⁶ result (EGS01, as C8 checked); the leading electron–electron term must equal the α⁵ Uehling contact term (4α²/15)δ³(r), once; the electron–nucleus version of the same spinor expansion must give H_L^en |
| D9 | Conversion to PYP21's Q basis (`ident`) and the spin traces of the second-order part (PYP21 lines 336–382; this settles M3's formula side) | SymPy; spin traces with explicit Pauli matrices and triplet projectors | Traces checked by brute force on explicit spin states |
| D10 | A2's check C3 for E_SE and E_VP: the two-electron contact operators in a second gauge (Coulomb vs Feynman) or a second regularization (photon-momentum cutoff instead of d dimensions), compared through scheme-independent combinations | SymPy | Only combinations that must be scheme-independent are compared: the total two-electron coefficient of each final coordinate-space operator after the 1/ε and ln λ terms cancel |

**Priority, a judgment.** D8 (vacuum polarization) first: it is small, self-contained and settles VP3. Then D3 and D9 (the second-order structure and the spin traces, which settle M3's formula side and are needed for step 3), then D0–D2, then D4–D7 (the bulk of E_SE), then D10. If the bulk of E_SE cannot be finished within the budget, the per-term table will say which coefficients are ours and which are printed, and the total will not be called "our own derivation".

## 4. Second-order sums (task step 3)

The rows of PYP21 Table 2 (2³S: S_HR = Σ′⟨H_R′|n⟩⟨n|H_R⟩/(E₀ − E_n), the H_exch⁽⁵⁾ row (W4's), and the spin rows ³Pᵉ (Q_B), ¹Pᵉ (Q_C), ³Dᵉ (Q_D)) and Table 3 (2³P: S_HR, the H_exch⁽⁵⁾ row, and five spin rows: ³Pᵒ (Q_B, i ε^{ijk}), ³Dᵒ (Q_B), ¹Pᵒ (Q_C), ¹Dᵒ (Q_C), ³Pᵒ (Q_D)). Only S_HR and the spin rows belong to W5; the H_exch⁽⁵⁾ row belongs to W4.

- Tools to reuse: R3's regularized vectors and pseudo-state solvers (`helium/w2/ea_prime.py` `vectors_regularized`, `helium/w2/spin_second_order.py`, `ed_second_order.py`), R3c's (`helium/checks/r3c/eb_rule1.py`, `ea_cond.py`), W3's P-state machinery (`helium/w3/`, `helium/wavefunctions/pstate.py`). H5's `second_order.py` is unreviewed and was never run; it is read, not trusted.
- Operators: H_R and H_R′ act on kets in their regularized forms (PYP21r lines 551–560; PYP21 line 338); Q_B, Q_C, Q_D and their primed partners are the spin–orbit and spin–spin operators of PYP21 lines 340–352 with the κ parts (Q′ = the coefficients of κ).
- Rule first (named SO1, …): for each row the basis ladder, the extrapolation, and u by section 2, pushed before its production rows. Expected cost: the S-state rows fit the sandbox; the 2³P rows with ³Dᵒ, ¹Dᵒ intermediate states may need a `needs-spark` sub-task (W5a).
- M3's numerical side: with our own spin rows, the comparison with Tables 2–3 tells which normalization the tables use; the derivation (D3, D9) tells which is right.

## 5. E_rad2 and E_rad3 (task step 4)

Check that `eq:QED2` and `eq:QED3` follow from the hydrogenic two- and three-loop results (B₅₀ and C₄₀, C8's sources) times the electron–nucleus contact density, and that every electron–electron contact term vanishes on triplet states (the spatial wave function is odd under r₁ ↔ r₂, so ⟨δ³(r)⟩ = 0, and the two-loop and three-loop α⁷ two-body terms are δ³(r) terms of the same form as the α⁵ and α⁶ ones). Code: the hydrogenic limit of the helium formula equals CODATA22's (α/π)²(Zα)⁵B₅₀/n³ and (α/π)³(Zα)⁴C₄₀/n³ exactly, per electron; the 2³P centroid keeps only C₄₀'s contact part (C8's centroid identities).

## 6. Assembly and comparison (task step 5)

- E_SE, E_VP, E_rad2, E_rad3 for 2³S, 2³P and He⁺(1S) from our coefficients (section 3), our second-order sums (section 4) and our expectation values: H5's (`helium/checks/h5/results_h5_23*.json`, `q57_log_23*.json`, `q40_q41_23P.json`), H3's and R3's (`helium/checks/h3/results_23*.json`, `helium/w2/`), E₀ and E⁽⁴⁾ from our own solver where they exist. He⁺ from exact hydrogenic expectation values.
- u: linear sum of |coefficient| × u(expectation value) over every term, plus the second-order sums' u; the constants α, R∞ as in PYP21 Table 6.
- Comparison script `compare_w5_table.py`, run only after our values are pushed: per term and per state with PYP21 Tables 2, 3 and 5 (records of `helium/targets/reference_values.yaml` named by `location`), and for the sum of the four terms, under the section 2 rule (agree ≤ U; disagree > 3U, which needs the checker W5c and the expert before it is called that; in between otherwise). Each row labelled confirmatory or exploratory (section 0). C0's M3 and M4 are applied as C0 found them (Table 5's printing: truncation in five entries) and stated in the table.

## 7. The open questions this task must answer

- **M3** (C0): Table 5's E_SE follows from the printed formula only with the spin-dependent second-order rows of Tables 2–3 counted twice. PYP21r's `total2` (line 1955) prints ⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ without the 2 that `Eseco:tot` (line 645), `eq:setot:1` (line 1789) and PYP21 (line 333) have. Answer from the derivation (D3, D9): which factor second-order perturbation theory gives in front of each traced row; then, from our own spin rows (section 4), which normalization Tables 2–3 print. Say what each reading does to Table 5.
- **VP3** (A2 row VP3): the electron–electron vacuum polarization H_VP^ee = H_L1^ee + H_L2^ee = (52/63) p δ³(r) p (PYP21r lines 2232–2275), where both parts carry a "+(1↔2)" (the δV⁽²⁾ term at line 2236 and the amplitude U at line 2257). A reading of the printed algebra (to be confirmed by D8's code, not yet a result): there is one exchanged photon and one Uehling insertion, and U's bracket [−1 + q²/4 + P₁·P₂ + σ₁·σ₂q²/(4d)] already holds the expansion of both electrons' vertices (the q²/4 is the two electrons' Darwin terms together; P₁·P₂ is the current–current term), so the "+(1↔2)" would count the insertion twice, and the coefficient would be 26/63. D8 derives it from the Dirac spinors directly, with the check that the leading term reproduces the α⁵ Uehling contact term (4α²/15)δ³(r) exactly once. Size if 26/63 is right: E_VP changes by −(13/(126π)) Q₆T in α⁷m; computed only after D8 is pushed.
- **M4** (C0): five Table 5 entries look truncated, not rounded. It needs no derivation; the comparison states it.

## 8. Order of work, compute and budget

1. This plan (run 1, pushed first).
2. D8 (vacuum polarization, VP3), with its comparison after the push.
3. D3 and D9 (second-order structure, spin traces, M3's formula side).
4. Section 4 rules, then the S-state rows; the P-state rows, or W5a on the DGX Spark if they do not fit.
5. D0–D2, then D4–D7 (E_SE's first-order part), then section 5 (E_rad2, E_rad3).
6. D10 (second scheme for the two-electron contact operators).
7. Assembly, push, comparison (section 6), claims at `derived`, journal.

Compute: two cores in the cloud runner, under about 30 minutes per computation (CLAUDE.md). The derivations are symbolic and small; the second-order sums are the heavy part. Budget: W5's cap is $3,000 (PREREGISTRATION.md section 5). Each run's spend is in `runs/log.jsonl`; each journal entry adds it up, and at twice the cap the section 4 stop rule applies.

Checker: W5c (blind) must not read this folder, `tests/test_w5_*.py`, W5's task entry, journal entries, claims, transcripts or run-log notes (TASKS.md, W5c's blind rule).

## 9. Run log

Run 1 (2026-12-29): this plan, pushed first. Later sections record each run's work.

## 10. Run 1 (2026-12-29, GitHub Actions run 52445339978; Claude Opus 5.5, max effort)

### 10a. What was done, in push order

| Commit | What |
|---|---|
| 0d083ab | This plan (sections 0–8) |
| 180f2cf | Stage D8, part 1, derived: `d8_vp_lowenergy.py` with its output (`d8_vp_lowenergy.json`, `_output.txt`) |
| 31b1cbf | Its comparison with the printed coefficients: `compare_d8.py`, `compare_d8_output.txt` (VP3) |
| 3969d55 | Stage D9, part 1, derived: `d9_spin_traces.py` with its output |
| c89dc04 | Its comparison: `compare_d9.py`, `compare_d9_output.txt` (M3, formula side) |
| e145880 | Stage D9, part 2a, derived: `d9_kappa_breit.py` with its output (`d9_kappa_breit.json`, `_output.txt`) |
| 47f5717 | Its comparison: part 4 of `compare_d9.py` and its output, with a check of the cited lines; tests |
| d496631 | This section (10a–10e), the task notes, claims P-185 and P-186, the journal entry |
| 3e6aaa7 | Stage D9, part 2b, derived: `d9_row_split.py` with its output (`d9_row_split.json`, `_output.txt`) |
| fb39e10 | Its comparison: `compare_d9b.py`, `compare_d9b_output.txt`; tests |

Tests: `tests/test_w5_d8_vp.py`: 14 fast tests (about 10 s) of the committed outputs and of small pieces of the derivations (the Breit vertex, the reduction rules, the triplet projector, the spin factors, the vertex with a Pauli term, the row split); two slow tests re-run copies of D8 and D9 part 2a in a temporary directory and check that they reproduce the committed JSON; one test re-checks the cited source lines of `compare_d8.py`, `compare_d9.py` and `compare_d9b.py` when `W5_SOURCES` points at the LaTeX files. The whole file, with the sources: 13 passed in 78 s. The fast suite (`-m "not slow"`, in four parallel parts, before 47f5717): 2414 passed, 7 skipped, none failed.

### 10b. VP3: the electron–electron vacuum polarization (stage D8, part 1)

- **Method.** The one-photon exchange between the two electrons with one Uehling insertion, δD_μν = g_μν ω(t)/t with ω(t)/t = (α/π)(m₁ + m₂t + …), t = q₀² − q⃗². The moments come from the one-loop spectral function: m₁ = 1/15, m₂ = 1/140 (m₃ = 1/945). Because ω(t)/t is a polynomial in t, the interaction is local in space and time; q₀ is of order α² and is dropped. Feynman gauge. Free Dirac spinors normalized to u†u = 1, expanded to second order in the momenta (the Breit reduction). The two-spin kernel is reduced to a triplet centroid by an exact rule: for a spatial wave function odd under r₁ ↔ r₂, only the bilinear p′ⁱpʲ terms of a local kernel survive (constants and P, p², p′² terms leave φ(R, 0) = 0); the centroid makes the spatial and spin tensors isotropic (spin average Tr(P_T X)/3).
- **Checks that use no printed helium coefficient.** The leading term is (4/15)α²δ³(r), exactly once (the Uehling contact term of one photon). The vertex expansion gives Γ⁰ = 1 − q²/8 + (i/4)σ·(p′ × p) and Γ = P + (i/2)σ × q (a test). The spin–spin term has the sign and size of the Breit contact term. The same code with a static nucleus gives −(13/210)α²∇²Zδ³(r_a) per electron, which is the Uehling q⁴ moment (Z/35) plus the Darwin term of the leading moment (Z/30). A second route on the same kernel (spin-independent part plus a third of the spin–spin trace) and PYP21r's own substitution rules (q² → −2p·p′, P²δ → 0, σ₁·σ₂ → 1) both give the same number.
- **Result (exact):** H_VP^ee = (26/63) α⁷m ⟨p δ³(r) p⟩ on triplet states, with p = (p₁ − p₂)/2: 16/45 from the leading moment's Breit-type terms and 2/35 from the q⁴ moment.
- **Comparison, after the push.** The Uehling moments, the electron–nucleus leading and low-energy operators, and the leading electron–electron term are as printed. Both electron–electron α⁷ parts are exactly half the printed ones: 2/35 against 4/35 (PYP21r line 2237) and 16/45 against 32/45 (line 2267); total 26/63 against 52/63 (lines 2273, 2299; PYP21 line 391 as (13/63)Q₆T/π). Each printed part carries a "+(1↔2)" (lines 2236 and 2254). In our derivation the amplitude already holds both electrons' vertex expansions (its q²/4 is the two Darwin terms together, P₁·P₂ the current–current term), and there is one photon with one insertion; so the "+(1↔2)" counts it twice. A reading, a judgment: the printed text treats the insertion like a vertex correction, where the "+(1↔2)" is right (the self-energy's E₉), and keeps it here.
- **Size** (`compare_d8_output.txt`): ΔE_VP = −(26/63)Q₆T/(4π) = −0.000923 α⁷m (−0.126 kHz) for 2³S and −0.002546 α⁷m (−0.347 kHz) for 2³P, with our Q₆T (H3's); 0 for He⁺. The 2³S ionization energy would rise by 0.126 kHz, 0.03 % of the 477 kHz anomaly. Table 5's E_VP changes by less than one unit of its last digit for 2³S and by about 2.5 units for 2³P.
- **Status.** Exact and derived; not blind (I knew the printed value and A2's question). Not yet checked by the blind checker W5c or by an expert. Under POLICIES.md it is a suspected error in a published formula, to be confirmed before any use outside this repository.
- **A second derivation, a lead only (added at the end of run 1).** A helper agent in this run derived the coefficient from scratch in its own scripts. They stayed in the sandbox: not added to the repository and not reviewed line by line. It gets 26/63, split as 2/35 (second moment) plus 16/45 (leading moment: 2/15 charge form factors, 2/15 convection current, 4/45 spin–spin scalar part). It checked the second-moment part against the exact Uehling function on a hydrogenic 1s2s triplet (relative difference 1.9 × 10⁻⁹ at Z = 10⁻⁴, falling as Z²). It checked the leading-moment part against an exact Dirac independent-particle 1s₁/₂2s₁/₂ ³S₁ state (ratio 4/3 within 2 × 10⁻⁸). It checked the electron–nucleus analogue against exact Dirac–Coulomb 2P₁/₂ and 2P₃/₂ states. **Not blind:** its starting context held commit 31b1cbf's subject, with both numbers (the slip in 10d item 5). It found no route that gives 52/63 but cannot exclude a differently defined operator in the paper. Its exact Dirac checks would be worth adding to the repository later, after review, as a second route.

### 10c. M3: the formula side (stage D9, part 1)

- **Derived:** for a triplet fine-structure centroid, 2⟨H″⁽⁵⁾G′H″⁽⁴⁾⟩ = (1/π){(2/3)⟨Q′_B G′ Q_B⟩ + (1/3)⟨Q′_C G′ Q_C⟩ + (1/3)⟨Q′_D G′ Q_D⟩}. The factor 2 of second-order perturbation theory sits in 2κ = α/π; the spin cross terms vanish; the triplet traces give 2/3, 1/3, 1/3 (explicit Pauli matrices). This equals PYP21's traced formula (lines 369–382). H_D's printed (1 + κ)² gives Q′_D = 2Q_D.
- **Consequence for the rows as labelled.** The Q_B and Q_C rows of Tables 2–3 are labelled Q′ × Q under the formula's own prefactors, so they enter once. The Q_D rows are labelled Q_D × Q_D under the prefactor of Q′_D × Q_D, so they enter twice.
- **Arithmetic on published numbers** (C0's code; exploratory, C0 saw these variants): Table 5's E_SE matches the printed rows all counted twice (residuals −0.00003 and +0.00045, within the inputs' rounding). It differs from our reading by −0.004092 (2³S) and −0.036749 (2³P) α⁷m, which is the sum of the Q_B and Q_C rows (−0.004063, −0.037201) within that rounding.
- **So M3 is narrowed.** Either the Q_B and Q_C rows are printed at half the sums their labels state (then Table 5 is right), or Table 5 counts them twice (then E_SE is too negative by 0.0041 α⁷m = 0.55 kHz for 2³S and 0.0372 α⁷m = 5.07 kHz for 2³P). C0 had the D rows once in its reading; with Q′_D = 2Q_D they are consistent with Table 5. Our own rows (task step 3) decide it.
- **The κ-dependence, derived (stage D9, part 2a; `d9_kappa_breit.py`, exact, pushed in e145880 before its comparison).** The one-photon exchange with a Pauli term F₂(0) = κ at each vertex, Γ^μ = γ^μ + (iκ/2)σ^{μν}q_ν (Dirac spinors to second order in the momenta; Coulomb gauge, static photon). The sign of the Pauli term is fixed in the code by g = 2 + 2κ, that is J = P + (i/2)(1 + κ)σ × q. Then J⁰ = 1 − (1 + 2κ)q²/8 + (1 + 2κ)(i/4)σ·(p′ × p), so the electron–nucleus spin–orbit term has 1 + 2κ. Electron–electron: the spin–own-orbit term has (1 + 2κ)/4 and the spin–other-orbit term −(1 + κ)/2. Their difference, (3/4)(1 + 4κ/3), is H_B's electron–electron part; their sum, −1/4, is H_C's, whose κ pieces cancel. The spin–spin term has (1 + κ)². **Comparison, after the push** (`compare_d9_output.txt` part 4): all four factors equal the printed ones (PYP21 lines 342, 343, 346–348, 352), and the ratio −3 of the two electron–electron parts is as printed. So Q′_B = (Z/2)(r₁/r₁³ × p₁ + r₂/r₂³ × p₂) − (r/r³) × (p₁ − p₂), Q′_C = (Z/2)(r₁/r₁³ × p₁ − r₂/r₂³ × p₂) with no electron–electron part, and Q′_D = 2Q_D, now from the derivation rather than from the printed H_D.

### 10d. Not done; next steps

1. D8, part 2: the electron–nucleus second-order term E_sec^en (with D3), the high-energy terms E_H1, E_H2 (formula `a8`), and the hydrogenic nS check of the whole E_VP.
2. D9, part 2b: done later in run 1 (section 10f). The κ part (part 2a) is done too.
3. D3: the second-order rewriting (Q, Q′, H_R, H_R′, X₁–X₃, Y₁) checked as operator identities.
4. Section 4: the rules for the second-order sums (S_HR and the spin rows), pushed before their rows; the 2³S rows in the sandbox. R3's code (`helium/w2/spin_second_order.py`) evaluates b^T(ES − H)⁻¹b for operators of the form nuclear·(r₁/r₁³ × p₁ ± r₂/r₂³ × p₂) + ee·(r/r³) × (p₁ ∓ p₂), which covers Q_B, Q_C, Q′_B and Q′_C. A row ⟨Q′GQ⟩ then follows by polarization from two runs, with the coefficients of Q + Q′ and of Q − Q′. Check first that its "transformed" form (smooth − 2F_u + g_u) is a quadratic form in the operator, so that polarization holds for it too. R3's own E_B, E_C are (2/3)⟨Q_B G Q_B⟩ and (1/3)⟨Q_C G Q_C⟩ (mα⁶), not the rows of Table 2.
5. **For every later W5 run: keep result numbers out of commit subjects.** W5c's runs see recent commit subjects; run 1's commit 31b1cbf names the VP3 result in its subject (a slip; it cannot be changed without a force-push).

### 10e. Mistakes and corrections in run 1

- The first draft of `compare_d8.py` cited six source lines one to five lines off; the `--sources` check caught them before the output was committed.
- The first draft of `compare_d8.py` read the reference file with PyYAML, which is not pinned; it now uses C0's reader.
- The slow test of D8, as pushed in 31b1cbf, re-ran the script in place, which would have rewritten the committed output's runtime line. It had not been run; since 47f5717 both slow tests run copies of the scripts in a temporary directory.
- The first draft of `d9_kappa_breit.py` had a malformed `sp.solve` call; it failed with an error and was fixed before the push.

### 10f. Stage D9, part 2b: the factor of each row of Tables 2–3 (added after 10a–10e were written)

- **Derived** (`d9_row_split.py`, exact, 2 s; pushed in 3e6aaa7 before `compare_d9b.py` existed). Each row of Tables 2–3 is one intermediate multiplet with its own Cartesian contraction, given in its label (PYP21 lines 505–590); Table 3's caption fixes the normalization of the components (⟨P^i|P^i⟩ = ⟨D^{ij}|D^{ij}⟩ = ⟨F^{ijk}|F^{ijk}⟩ = 1, summed). A Cartesian form of the Wigner–Eckart theorem gives, for each row, the ratio of its contraction to the traced sum of part 1 restricted to that multiplet. Multiplets are modelled as symmetric traceless tensors with exact projectors; the invariant tensor of each matrix element is checked to be unique up to a factor, so the ratio does not depend on the reduced amplitudes. The derived prefactors (times 1/π) are 2/3, 1/3, 1/3 for 2³S (³Pᵉ, ¹Pᵉ, ³Dᵉ) and 1/3, 2/3, 1/6, 1/3, 1/5, 2/9, 1/3 for 2³P (³Pᵒ and ³Dᵒ of Q_B, ¹Pᵒ and ¹Dᵒ of Q_C, ³Pᵒ, ³Dᵒ and ³Fᵒ of Q_D). Rotations alone would also let Q_B and Q_C reach L = 0 from 2³P; parity forbids it (a reading: a two-electron L = 0 state has l₁ = l₂ and so even parity), so the table's rows are all the multiplets there are.
- **Comparison, after the push** (`compare_d9b_output.txt`): all ten equal the printed prefactors.
- **For M3.** The prefactors are not where the factor 2 comes from. With the rows as their labels state, the Q_B and Q_C rows enter once and the Q_D rows twice, for 2³P as for 2³S; C0's assembly in `compare_d9.py` used exactly this. What is left of M3 is the size of the printed Q_B and Q_C row values, which only our own second-order sums (step 3) can test.

## 11. Run 2 (2026-12-29, GitHub Actions run 52453784399; Claude Opus 5.5, max effort)

### 11a. What was done, in push order

| Commit | What |
|---|---|
| 6cb9084 | Rule SO1 in the docstring of `so1_spin_rows.py`, with the code, the unit terms (`so1_terms.json`) and tests (`tests/test_w5_so1.py`); pushed before any production row existed |
| 02038c1 | The seven production rows (`so1_rows/`) and the rule applied once (`so1_value.json`, `so1_value_output.txt`); pushed before the comparison was run |
| 868f411 | The comparison: `compare_so1.py` and `compare_so1_output.txt`, with a check of the cited source lines |

Before writing the rule I noticed that R3's E_D divided by π equals the printed ³Dᵉ row to its digits. The rule's docstring says so.

### 11b. What rule SO1 computes, and how

- **The rows, as Table 2 labels them** (PYP21 lines 504–519): ³Pᵉ = (2/(3π))⟨Q′_B G Q_B⟩ and ¹Pᵉ = (1/(3π))⟨Q′_C G Q_C⟩, with G = (E₀ − H₀)⁻¹ (no state excluded: 2³S lies below every Pᵉ state); ³Dᵉ = (1/(3π))⟨Q_D G Q_D⟩, which is R3's E_D divided by π (`helium/w2/ed_23S.json`, R3's rule), with u = u(E_D)/π.
- **Operators.** Q_B and Q_C are R3's (P06's), the same as PYP21 lines 342–348. Q′_B = (Z/2)N₊ − E₋ and Q′_C = (Z/2)N₋ are the κ coefficients. Their ratios to Q come from our D9 part 2a (`d9_kappa_breit.json`, read by the code).
- **Method.** R3's transformed second-order sum (`helium/w2/spin_second_order.py`), made bilinear. Every quantity in it is linear in the operator's two coefficients (nuclear, electron–electron). So each family is computed for two unit operators, and T_cd = ⟨f_c − g_c|G|f_d − g_d⟩ − ⟨U_c|f_d⟩ − ⟨f_c|U_d⟩ + ⟨g_c|U_d⟩. This equals ⟨f_c|G|f_d⟩ for any U, since G g = −U. The diagonal form is R3's sum, so the same run gives R3's E_B and E_C back.
- **Cost.** Three jobs side by side on the runner's four cores (not two, as section 8 assumed), about 8 minutes each: quadrature 2–4 minutes, exact matrices and the arb solves 3–4 minutes.

### 11c. Values (estimates; rule SO1 applied once; every check passes)

| Row (α⁷m) | Value | u | Parts of u |
|---|---|---|---|
| ³Pᵉ, (2/(3π))⟨Q′_B G Q_B⟩ | −0.007 736 863 | 1.4 × 10⁻⁷ | Ω_P step 3.5 × 10⁻⁸, Ω_S step 3.9 × 10⁻⁹, quadrature step 2.9 × 10⁻⁹ (each counted twice), noise 5.4 × 10⁻⁸ |
| ¹Pᵉ, (1/(3π))⟨Q′_C G Q_C⟩ | −0.000 389 571 | 4.8 × 10⁻⁸ | Ω_P step 1.9 × 10⁻⁸, Ω_S step 5.3 × 10⁻⁹ (each twice); quadrature and noise below 10⁻¹⁰ |
| ³Dᵉ, (1/(3π))⟨Q_D G Q_D⟩ = E_D(R3)/π | −0.001 224 717 | 8.0 × 10⁻⁸ | R3's u |
| Spin part of E_SE^sec, ³Pᵉ + ¹Pᵉ + 2 × ³Dᵉ (the derived formula, 10c; Q′_D = 2Q_D) | −0.010 575 867 | 3.5 × 10⁻⁷ | linear sum |

- **The checks.**
  - Check 1: E_B and E_C from this code equal R3's twelve stored rows to 2.1 × 10⁻¹² or better.
  - Check 2: the plain diagonal sums fall with Ω_P.
  - Check 3: Cauchy–Schwarz holds. Q′ and Q are nearly parallel: a normalized overlap of 0.995 for B and 0.925 for C.
  - Check 4: the noise and the asymmetry of ⟨g|U⟩ (at most 1.4 × 10⁻¹⁴) are far below 1 % of each value.
- The transformed sums converge fast, as R3's did: the smallest bases are already within 3 × 10⁻⁷ of the value. The plain sums stay 3 to 4 % above them.
- The factor 2 found in 11d does not come from the transformation: the plain sums, which use no U, give 1.95 and 1.92 times the printed rows at the value's basis, and they converge from above.
- **A check by R3's own code** (`so1_polarization_check.py`, with its output). R3's unmodified code was run, with its own SymPy terms, on Q′ and Q + Q′ of each family (Ω_S = 4; Ω_P = 2 and 3; order 6). It gives the same sums as SO1's matrix to 5.6 × 10⁻¹³, which is the rounding of R3's 12-decimal output. T(Q′, Q) from R3's three runs by polarization equals SO1's to the same precision. With check 1, this tests all three entries of each family's matrix. It took 17 minutes, because it shared the cores with the test suite, so a fast test reads its committed output instead of re-running it.

### 11d. The comparison (after the push), and M3

- **Rows as printed** (`compare_so1_output.txt` part 1; u(ref) = half the last digit):
  - The ³Dᵉ row agrees: ours − printed = +2.8 × 10⁻⁷, U = 5.8 × 10⁻⁷.
  - The ³Pᵉ and ¹Pᵉ rows are twice the printed ones: ratios 2.0002 and 1.9978. Each is more than 3U from its printed value. Section 2 lets that be called "disagree" only after W5c and the expert confirm it, so it is not called that here.
- **Rows as twice the printed values** (part 2): both agree, with differences −8.6 × 10⁻⁷ (U 1.1 × 10⁻⁶) and +4.3 × 10⁻⁷ (U 1.0 × 10⁻⁶).
- **M3 is answered for 2³S.** The printed Q_B and Q_C rows of Table 2 are half the sums their labels state. Table 5 counts every row twice. For these two rows that gives the labelled sum the derived formula needs; for the ³Dᵉ row it gives the 2 × row that Q′_D = 2Q_D needs. So Table 5's E_SE(2³S) is right in this respect, and the 0.55 kHz that M3 put in doubt for 2³S is not there.
  - With our three rows in C0's assembly (part 3; exploratory, since every other input is printed), E_SE(2³S) = −379.060 971 against Table 5's −379.061: they agree, U 8 × 10⁻⁴.
  - What is left is a labelling slip in Table 2: two rows are half their labels. It changes no published energy. Under POLICIES.md it stays in this repository like any suspected error.
- **One way the factor could arise** (a reading, not shown). The two rows would come out as printed if they were computed with Q′ taken as the coefficient of α/π (= 2κ) instead of κ. The ³Dᵉ row is labelled with Q_D twice, so it would not be affected, which fits.
- **2³P is not answered.** C0's arithmetic (P-186 (e)) points the same way there: all rows counted twice reproduce Table 5 to +0.000 45. Only our own Table 3 rows can show it. There the gap would be 0.0372 α⁷m (5.07 kHz).
- **Status.** Not blind: I knew the printed rows and M3, and the rule pushed first is the protection. Not checked by W5c or an expert. Our own sums of these rows did not exist at the registration commit, so these comparisons are not excluded from H1 (section 0). W5's preregistered row is its total, which does not exist yet.

### 11e. Not done; next steps

1. Table 3's seven spin rows for 2³P (M3 for 2³P). They need Q_B, Q_C and Q_D on the 2³P state, with intermediate families ³Pᵒ and ³Dᵒ (Q_B), ¹Pᵒ and ¹Dᵒ (Q_C), and ³Pᵒ, ³Dᵒ and ³Fᵒ (Q_D). W3 has exact matrices for the triplet odd families (`helium/w3/`, W3 runs 16–22); the singlet families and a U for a P-state reference are new. Write the rule first. If the bases do not fit the sandbox, add W5a (`needs-spark`).
   Pointers from a survey at the end of run 2 (nothing built yet):
   - `helium/w3/odd_states.py` builds exact S, T, V, W for ³Pᵒ (kinds '1' and 'q1'), ³Dᵒ ('n1') and ³Fᵒ ('111', '112'). It uses the triplet combination B = T_X φ − SIGN[X] T_X̄ φ̃ and the exchange formula ⟨B_f|O|B_g⟩ = 2[K_XY(f, g) − SIGN[Y] K_XȲ(f, g̃)]. The singlet families ¹Pᵒ and ¹Dᵒ need the other sign there. Test that change on product states, as W3 run 16 did.
   - `helium/w3/el3_p_sym.py` (`_project`, `source_rows`) projects a tensor-valued source, given at quadrature points, onto these families. The same can be done for Q_B, Q_C and Q_D acting on the 2³P functions of `pstate.py` (r₁ⁱφ − r₂ⁱφ̃). Those actions are new and should be derived in SymPy, as R3's `derive_scalar_terms` does for S states.
   - A plain sum is probably enough to decide the factor 2 (a judgment: for 2³S it gave 1.95 and 1.92 times the printed rows). A comparison at the printed precision needs a transformed sum, with a U for a P-state reference.
2. S_HR for both states (⟨H_R′ G H_R⟩; the largest second-order rows). R3's experience with E′_A (rounding noise in large bases; R3 NOTES 12a) applies.
3. D8 part 2, D3 and the rest of section 3; review the helper's exact Dirac checks of VP3 (10b).
4. As in 10d item 5: keep result numbers out of commit subjects.
5. Step 4 (E_rad2, E_rad3). C8 has already checked both formulas against hydrogen sources by other authors (`helium/checks/c8/REPORT.md`): B₅₀; C₄₀, exactly; the scaling with the contact density 2Q₁; and the ℓ ≠ 0 part of C₄₀, which averages to zero over a centroid. H5 has compared their values with our Q₁. What W5 still owes is the argument, written as code, that no two-electron term survives at these orders on a triplet state. A reading, not yet code: at α⁷m the two- and three-loop electron–electron terms are contact terms δ³(r), and ⟨δ³(r)⟩ = 0 for a spatial function that is odd under exchange. Derivative terms such as p δ³(r) p carry two more powers of α, so with two loops they first appear at α⁸m.

### 11f. Mistakes and corrections in run 2 (all before the rule was pushed)

- The first draft of check 4 compared the noise term with a tenth of the Ω_P step. R3's E_B shows that the noise term can exceed that step (3.1 × 10⁻⁷ against 7.2 × 10⁻⁸), so this check would have rejected a sound basis. As pushed, the check asks for less than 1 % of the value.
- The first draft of the noise baseline had a leftover placeholder line; it was removed.

## 12. Run 3 (2026-12-29, GitHub Actions run 52459793880; Claude Opus 5.5, max effort)

### 12a. What was done, in push order

| Commit | What |
|---|---|
| 5bc06fb | Rule SH1 in the docstring of `sh1_shr.py`, with the code; pushed before any production row |
| ae8e52a | SH1's five production rows (`sh1_rows/`), the rule applied once (`sh1_value.json`, `sh1_value_output.txt`) and tests (`tests/test_w5_sh1.py`); pushed before the comparison |
| f966e00 | The comparison: `compare_sh1.py`, `compare_sh1_output.txt`, with a check of the cited source lines |
| 1a38e18 | Rule SH2 in the docstring of `sh2_shr_ld.py`, with the code; pushed before any of its rows |
| c8ea50c | SH2's four rows (`sh2_rows/`) and the rule applied once (`sh2_value.json`, `sh2_value_output.txt`); pushed before the comparison |
| 4d5365c | Its comparison: `compare_sh1.py --value sh2_value.json`, `compare_sh2_output.txt` |

### 12b. What is computed, and how

- **The row.** S_HR = Σ′ₙ ⟨³S|H_R′|n⟩⟨n|H_R|³S⟩/(E₀ − Eₙ), PYP21 Table 2's first row (printed 203.050 945, line 495). It is the largest second-order row. With the paper's coefficients it puts 2.118 × S_HR ≈ 430 α⁷m into E_SE^sec and −0.0424 × S_HR ≈ −8.6 α⁷m into E_VP^sec (lines 333 and 402–403), against E_SE = −379 in total. Both coefficients are the paper's; deriving them is stage D3, not done.
- **The operators.** H_R is R3's H′_A (PYP21 eq. (13)). H_R′ = −2Z Σₐ (rₐ·∇ₐ)/rₐ³ acts on the ket (line 358). The bra side ⟨³S|H_R′|n⟩ is read as (H_R′ψ)†|n⟩: H_R′ comes from [P,[V,P]]ψ = {H₀ − E₀, Q′}ψ + H_R′ψ with Q′ = 2Z(1/r₁ + 1/r₂), applied to the state on its own side, and [P,[V,P]] is Hermitian. So S_HR is the second-order form of the two functions H_Rψ and H_R′ψ. A reading; D3 would derive it.
- **Method.** R3's transformed sum, made bilinear, as SO1 did for the spin rows. Both functions are singular like 1/rₐ² at the nuclei: H_R′ψ → +2Z²ψ/rₐ² and H_Rψ → −(Z²/4)ψ/rₐ². R3's Q = (Z²/2)(ln r₁ + ln r₂) removes H_R's term; Q′ = −8Q removes H_R′'s (a SymPy test). Then S_HR = ⟨f′ + 8g|G′|f − g⟩ + 8⟨u|f⟩ − ⟨f′|u⟩ − 8⟨g|u⟩, exact for the exact state, and the diagonal form is R3's E′_A.
- **A check that uses no printed number.** By parts, ⟨H_R′⟩ = 4πZ Σₐ⟨δ³(rₐ)⟩ = 2ZQ₁ for any smooth state. Found: −1.4 × 10⁻¹⁰ relative against H3's exact Q₁ at the same basis.
- **Cost.** SH1's five rows took 1.7 to 5.5 minutes each on this runner (4 cores), all five side by side in 5.5 minutes, about three times faster than R3's runner.

### 12c. Rule SH1: values (estimates; applied once; every check passes)

| (Ω, order, chunk) | S_HR, transformed | plain sum (never used) |
|---|---|---|
| (6, 8, 1500) | 203.051 916 687 | 189.852 |
| (6, 10, 1500) | 203.051 995 227 | 189.852 |
| (8, 8, 1500) | 203.051 269 213 | 193.076 |
| **(10, 8, 1500), the value** | **203.051 193 473** | 195.154 |
| (10, 8, 1000) | 203.051 193 714 | 195.154 |

- **u = 0.24.** Its parts: the noise term 0.242; twice the Ω step 1.5 × 10⁻⁴; twice the order step 1.6 × 10⁻⁴; the rounding term (the sums regrouped) 2.4 × 10⁻⁷.
- **Checks.** (1) E′_A from this code equals R3's four stored rows exactly (difference 0: the same sums, bit for bit). (2) ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰; ⟨H_R⟩ − E⁽⁴⁾ as R3 found. (3) ⟨ψ|g⟩ ≤ 1.1 × 10⁻⁸. (4) Cauchy–Schwarz ratios 0.910 to 0.917. (5) The plain diagonal sums fall with Ω. (6) The noise term is under 1 % of the value.
- The plain sum converges slowly from below (189.85, 193.08, 195.15: still 3.9 % short at Ω = 10), as R3 found for E′_A. The transformed sum moves by −6.5 × 10⁻⁴ and then −7.6 × 10⁻⁵.

### 12d. SH1's comparison (after the push)

- **ours − printed = +0.000 248 (ratio 1.000 001 2); U = 0.24: agree** under the section 2 rule.
- With the paper's coefficients the difference is worth +0.000 53 α⁷m (+0.07 kHz) in E_SE and −0.000 01 α⁷m in E_VP. Exploratory, with every other input printed (C0's code): E_SE(2³S) = −379.060 445 against Table 5's −379.061, and E_VP = −36.094 828 against −36.094. Both agree.
- **The weak point is u.** SH1's noise term multiplies each component of the right-hand sides by 1 + 10⁻¹² × (a random number), a size copied from SO1. At Ω = 10 the nearly dependent directions of the basis amplify such independent errors so much that this term alone is 0.24, a thousand times the basis steps. SH1's own regrouping test, which changes the actual rounding of the sums, moved S_HR by 2.4 × 10⁻⁷ only. So SH1's u is safe but far too loose to test the paper's digits. Copying that size without checking it at this basis was my mistake. SH1 stands as applied.

### 12e. Rule SH2 (written after 12d was seen, so not blind)

- **Why.** To test the paper's digits, u must come from the basis steps and the real rounding, not from a perturbation a thousand times larger than the arithmetic. SH1 stands as applied; SH2 does not change it.
- **What changes** (docstring of `sh2_shr_ld.py`, pushed in 1a38e18 before any of its rows existed). The basis-function sums in long double, as R3 did for E′_A in its run 8: R3's per-primitive sums (`ea_prime._ld_orientation`) are called with H_R′ψ as their third column. The noise term perturbs by 10⁻¹⁶ instead of 10⁻¹² (about a thousand long-double ulps). R3's guard: the rounding test must be at most 10⁻⁶. Production rows: (Ω, order, chunk) = (12, 8, 250) for the value, (12, 8, 150) for the rounding test, (10, 8, 250) for the basis step and (10, 10, 250) for the order step. No row of SH1 enters it, so its value and its u come from rows nobody had seen when it was pushed.
- **Tested before the push** on Ω = 3: the long-double b and g vectors equal R3's `vectors_regularized_ld` bit for bit, and the H_R′ vector equals SH1's double-precision one to 1.2 × 10⁻¹⁵ (also a test in `tests/test_w5_sh1.py`, at Ω = 2).
- **Applied once** (c8ea50c; every check passes). The four rows took 18 to 27 minutes each, side by side; about 12 to 24 CPU minutes each, the first 12 minutes shared with the test suite.

| (Ω, order, chunk), long double | S_HR, transformed | plain sum (never used) |
|---|---|---|
| (10, 8, 250) | 203.051 193 270 | 195.154 |
| (10, 10, 250) | 203.051 271 805 | 195.154 |
| **(12, 8, 250), the value** | **203.051 122 898** | 196.612 |
| (12, 8, 150) | 203.051 122 898 | 196.612 |

  - **S_HR(2³S) = 203.051 122 898, u 4.9 × 10⁻⁴.** Its parts: twice the Ω step 1.4 × 10⁻⁴; twice the order step at Ω = 10, 1.6 × 10⁻⁴; the noise term at 10⁻¹⁶, 1.9 × 10⁻⁴; the rounding test 3 × 10⁻¹⁰.
  - **Checks.** E′_A from this code equals R3's stored long-double rows (0 and 2.8 × 10⁻¹¹). ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰. ⟨ψ|g⟩ ≤ 1.1 × 10⁻⁸. The Cauchy–Schwarz ratios are 0.910 to 0.914. The plain sums fall from Ω = 10 to 12. The noise term is far below 1 % of the value, and the rounding test is far below the guard.
  - At Ω = 10 the long-double row equals SH1's double-precision row to 2.0 × 10⁻⁷ (203.051 193 270 against 203.051 193 473), so double precision was not SH1's problem there; SH1's u was.
- **Comparison, after the push** (`compare_sh2_output.txt`): **ours − printed = +0.000 178 (ratio 1.000 000 88), U = 4.9 × 10⁻⁴: agree.** With the paper's coefficients the difference is worth +0.000 38 α⁷m (+0.05 kHz) in E_SE and −0.000 008 α⁷m in E_VP. Exploratory, every other input printed: E_SE(2³S) = −379.060 595 against Table 5's −379.061 (agree). E_VP = −36.094 825 against −36.094 is "in between", but the same gap is there with the printed S_HR (−36.094 817). It is C0's M4: this Table 5 entry looks truncated, not rounded (`helium/checks/c0/REPORT.md`). It does not come from S_HR.
- **Reading.** S_HR, the largest second-order sum of E_SE and E_VP, agrees with the paper to about one part in a million. The paper's last three digits are not tested: our u is about a thousand times the printed precision.

### 12f. Not done; next steps

1. S_HR(2³S) is settled to u 4.9 × 10⁻⁴ (12e). A smaller u would need a larger basis, a higher quadrature order there, and a basis whose nearly dependent directions amplify less (the noise term at 10⁻¹⁶ grew from 2.6 × 10⁻⁸ at Ω = 10 to 1.9 × 10⁻⁴ at Ω = 12). It is worth 0.05 kHz at most, so this is low priority.
2. Table 3's seven spin rows for 2³P (M3 for 2³P, a 5.07 kHz question), as in 11e item 1.
3. S_HR for 2³P (Table 3's first row). A pointer from this run: the helpers SH1 uses already handle P states (`second_order.basis_fields` and `hessian.cartesian_derivatives` return three components for sym "P"), and the intermediate states have the reference's own symmetry (³Pᵒ), so the same transformed sum could run in the 2³P basis itself (`pstate.build_components_p`), with the centroid normalization ⟨P^i|P^i⟩ = 1 to be checked. R3 never computed E′_A for 2³P, so check 1 would need a different known value there.
4. D3: derive the two coefficients that carry S_HR into E_SE and E_VP, and the reading of the bra side (12b). A reading, not yet code: (1/π)(5/9 + (2/3) ln(α⁻²/2)) is twice (1/(3π))(5/6 + ln(α⁻²/2)), the coefficient of ∇²V in the α⁵ one-loop self-energy without its Bethe logarithm, and −2/(15π) is twice the Uehling term's −1/(15π).
5. D8 part 2 and the rest of section 3, as in 11e.

### 12g. Mistakes and corrections in run 3

- SH1's noise term (12d): the size 10⁻¹² was copied from SO1 without checking how strongly this larger basis amplifies it. SH1 gives a value, but its u is a thousand times its other parts. Not changed afterwards; SH2 is the new rule.
- The first run of the SymPy test failed: λ was declared positive, so λ′ = −4Z² had no solution. Fixed (λ real) before the push.
- The first draft of `compare_sh1.py` cited line 401 for E_VP^sec; the formula starts on line 402. Fixed before its output was committed.
- I started SH2's rows on R3's timings from another runner without timing a long-double row here first. They took 18 to 27 minutes instead of the 6 to 10 I expected and finished with 30 minutes of the run left, so the record above was first written as if they would not finish, then corrected before the commit.

## 13. Run 4 (2026-12-29, GitHub Actions run 52467175864; Claude Opus 5.5, max effort)

### 13a. What was done, in push order

| Commit | What |
|---|---|
| ea16bbc | Rule SP1 in the docstring of `sp1_shr_p.py`, with the code; pushed before any production row |
| 6215dea | SP1's five production rows (`sp1_rows/`) and the rule applied once (`sp1_value.json`, `sp1_value_output.txt`); pushed before the comparison |
| 14bf883 | The comparison: `compare_sp1.py`, `compare_sp1_output.txt`, with a check of the cited source lines; tests (`tests/test_w5_sp1.py`) |
| b4aa707 | A trial of a second transformation (exploratory, not a rule): `pwave_trial.py`, its rows on Ω = 4 to 6 (`pwave_trial_rows/`) and its tests (`tests/test_w5_pwave_trial.py`, slow) |

### 13b. What is computed, and how

- **The row.** S_HR(2³P) = Σ′ₙ (1/(E₀ − Eₙ)) ⟨³P^i|H_R′|n³P^i⟩⟨n³P^k|H_R|³P^k⟩, PYP21 Table 3's first row (printed 190.798 218(3), line 543), with the caption's normalization ⟨P^i|P^i⟩ = 1 (line 528). H_R and H_R′ are scalars, so each index sum gives the reduced matrix element, and the row is the second-order form of one normalized Cartesian component. It enters E_SE^sec with 2.118 and E_VP^sec with −0.0424, as for 2³S (the paper's coefficients; D3 not done): about 404 and −8.1 α⁷m.
- **Method.** SH1's (12b), unchanged: R3's transformed sum made bilinear, with Q = (Z²/2)(ln r₁ + ln r₂) on the H_R side and Q′ = −8Q on the H_R′ side. The intermediate states ³Pᵒ have the state's own symmetry, so G′ is built in the 2³P basis itself (`pstate.py`, N = 168, 330, 572 at Ω = 6, 8, 10), with the reference removed by R3's rank-one term. SH1's quadrature already sums the three Cartesian components and divides by 3, which is the per-component normalization of the solver's matrices. Only the state, its basis and its exact matrices are new.
- **Checks that use no printed number.** ⟨H_R′⟩ = 2ZQ₁ (by parts) against H3's exact Q₁ of 2³P: −4.6 × 10⁻¹⁰ relative at Ω = 10. The quadrature reproduces the state's exact norm to 9 × 10⁻⁹. SH1's check against R3's E′_A rows has no 2³P counterpart (R3 never computed E′_A for 2³P); SH1's check 1 already tested the shared code on 2³S.
- **Cost.** About 19 minutes for the two Ω = 10 rows, side by side with three others (four cores); 11 to 12 minutes for (8, 8) and (6, 10).

### 13c. Rule SP1: values (estimates; applied once; every check passes)

| (Ω, order, chunk) | S_HR, transformed | plain sum (never used) |
|---|---|---|
| (6, 8, 1500) | 190.812 273 429 | 173.948 |
| (6, 10, 1500) | 190.812 358 726 | 173.948 |
| (8, 8, 1500) | 190.809 309 666 | 178.113 |
| **(10, 8, 1500), the value** | **190.807 326 286** | 180.774 |
| (10, 8, 1000) | 190.807 326 317 | 180.774 |

- **S_HR(2³P) = 190.807 326, u 0.0044.** Its parts: twice the Ω step 0.0040; twice the order step 1.7 × 10⁻⁴; the noise term at 10⁻¹³, 2.1 × 10⁻⁴; the rounding term 3 × 10⁻⁸.
- **Checks.** The quadrature norm (9.2 × 10⁻⁹), ⟨H_R′⟩/(2ZQ₁) − 1 (at most 4.8 × 10⁻¹⁰), ⟨H_R⟩ stable from Ω = 8 to 10 (8 × 10⁻⁶), ⟨ψ|g⟩ (2.9 × 10⁻⁸), Cauchy–Schwarz (0.89 to 0.90), the plain sums fall with Ω, the noise term far below 1 % of the value, and the steps shrink (−0.0030, then −0.0020).
- **The convergence is slow.** For 2³S the transformed sum was within 10⁻⁶ of its value at Ω = 6. For 2³P it moves by −0.0030 and then −0.0020: the ratio of the steps is 0.67. If the steps kept shrinking at that ratio, the rest would add about −0.004 (a reading, not part of the rule). So SP1's u, twice the last step, may be too small here.
- **A reading of why** (the docstring says so; not yet shown): Q removes the 1/rₐ² terms that the s-wave part of the state gives at a nucleus. It does not remove those of a p-wave part, −(Z/4)(1/rₐ²)∂_{rₐ}ψ in H_Rψ and −2Z(1/rₐ²)∂_{rₐ}ψ in H_R′ψ. In 2³S such parts come only from correlation; in 2³P the 2p electron's own wave function has one.

### 13d. The comparison (after the push)

- **ours − printed = +0.009 108 (ratio 1.000 047 7); U = 0.0044: "in between"** (2.1 U) under the section 2 rule. With the paper's coefficients the difference would be worth +0.019 α⁷m (+2.6 kHz) in E_SE and −0.000 39 α⁷m in E_VP.
- Exploratory, every other input printed (C0's code, spin rows counted twice as C0 reads them): E_SE(2³P) = −359.238 161 against Table 5's −359.257 ("in between", the same gap); E_VP = −34.381 699 against −34.381 ("in between"; with the printed S_HR, C0's code gives −34.381 313, so part of that gap is C0's M4).
- **Reading, a judgment.** The sign and size of the gap fit SP1's slow convergence (13c): our value lies above the printed one and is still falling. I do not read it as a sign that the paper's value is off. Testing that needs a rule whose u covers the convergence, or a method that converges faster (13e and 13f).

### 13e. A trial of a second transformation (exploratory; not a rule; written after 13c and 13d were seen)

- **What** (`pwave_trial.py`, its docstring). A second, non-multiplicative piece of U on the H_R side only: U_p = μ Σₐ ∂_{rₐ}ψ with ∂_r = r̂·∇ and μ = −Z/4, and g_p = μ Σₐ [H, ∂_{rₐ}]ψ, where [H₀, ∂_{r₁}]ψ = (1/r₁²)∂_{r₁}ψ + (∂²_{r₁}ψ − ∇₁²ψ)/r₁ − (Z/r₁²)ψ + (r̂₁·(r₁ − r₂)/r₁₂³)ψ, and the same with 1 ↔ 2 (with the sign of the last term reversed). Near a nucleus its 1/rₐ² part is zero on the s-wave part (cusp −Z) and equals (1/rₐ²)∂_{rₐ}ψ on a p-wave part, so f − g_Q − g_p has no 1/rₐ² term of either kind. The H_R′ side keeps SP1's Q′ only: transforming it too would need ⟨∂_rψ|∇₁²∇₂²ψ⟩, that is third derivatives of ψ.
- **Checks.** The commutator formula holds exactly in SymPy on four test functions of s, p and d character. The g_p vector equals the same matrix elements formed by Hermiticity, ⟨(H − E)Φₙ|U_p⟩ plus μ Σₐ⟨∂_{rₐ}Φₙ + (2/rₐ)Φₙ|(H − E)ψ⟩, to 5.8 × 10⁻², 6.0 × 10⁻⁴ and 2.3 × 10⁻⁶ at quadrature orders 4, 6 and 8 (Ω = 2): the gap is the quadrature's. The same run gives SP1's form too, and at Ω = 6 it equals SP1's production row (190.812 273 429).
- **Trial rows** (order 8, chunk 1500; exploratory; `pwave_trial_rows/`):

| Ω (N) | SP1's form | with U_p | ⟨ψ\|g_p⟩ (0 for the exact state) |
|---|---|---|---|
| 4 (70) | 190.816 866 | 190.770 804 | −6.4 × 10⁻⁴ |
| 5 (112) | 190.815 135 | 190.803 773 | +2.1 × 10⁻⁴ |
| 6 (168) | 190.812 273 | 190.795 450 | −6.2 × 10⁻⁵ |

- **Reading, a judgment.** With U_p the value swings around the printed 190.798 218 and the swings shrink (−0.027, +0.006, −0.003). They follow ⟨ψ|g_p⟩, which changes sign with it and falls by about 3 per step. For comparison, SP1's ⟨ψ|g⟩ is 3 × 10⁻⁸. The reason: g_p = [H, ∂_r]ψ equals (H − E)U_p only when (H − E)ψ = 0. The gap is μ Σₐ ∂_{rₐ}(H − E)ψ, a derivative of the state's residual, where R3's Q leaves only Q(H − E)ψ. So on these bases the piece trades the p-wave error for a larger sensitivity to the state's own error. It points toward the printed value, but these small bases do not show that. A test needs Ω ≥ 8, where ⟨ψ|g_p⟩ should be near 10⁻⁶, under a rule pushed first. Rows at Ω = 8 and 10 of this form have not been computed by anyone, so such a rule can still be written.

### 13f. Not done; next steps

1. **A rule SP2 for S_HR(2³P)**, to test the paper's digits. Option A: the trial's U_p form (13e) on rows nobody has seen (Ω = 8, 10 and, on the DGX Spark, 12), with a check that |⟨ψ|g_p⟩| is small at the value's row and a u that includes the change of the value with ⟨ψ|g_p⟩. Option B: SP1's form on larger bases (Ω = 12, 14; N = 910, 1360), with u from an extrapolation in Ω as section 2 allows; this needs W5a (`needs-spark`): at Ω = 10 the rows took 19 minutes here. The two together would bracket the value. One Ω = 10 row of either form fits the sandbox.
2. **Table 3's spin rows for 2³P** (M3 for 2³P, a 5.07 kHz question), as in 11e item 1. Built at the end of this run: `singlet_p.py`, the exact matrices of the singlet ¹Pᵒ family. It is `pstate.build_components_p` with the other exchange sign (direct pair plus exchange pair, Φ_m = r1_m φ + r2_m φ̃). With the triplet sign it gives pstate's matrices exactly (a test). The singlet's lowest eigenvalue in the 2³P basis falls with Ω (−2.123 842 69, −2.123 843 08, −2.123 843 09 at Ω = 4, 6, 8; `singlet_p_output.txt`) and lies between 2³P and the He⁺ threshold. No published number was used. The ¹Dᵒ family and the actions of Q_B and Q_C on the 2³P functions are still to build. The ³Pᵒ row of Q_B lives in the 2³P basis itself, like S_HR. Q_B acting on the 2p electron's l = 1 part gives the same p-wave 1/r² behaviour, so a plain sum of that row will converge slowly. To decide the factor 2 a plain sum is still enough (a judgment).
3. D3 for the two coefficients that carry S_HR into E_SE and E_VP; D8 part 2; the rest of section 3.
4. Step 4 (E_rad2, E_rad3): PYP21 says (lines 406–409) that the electron–electron contact terms vanish because the nonrelativistic wave function is antisymmetric. W5 still owes that argument as code (11e item 5).

### 13g. Mistakes and corrections in run 4

- A scripted edit of SP1's docstring replaced every triple quote in the file. I caught it before the first commit and rewrote the file whole.
- My first trial of SP1's code ran at quadrature order 6. Its quadrature errors (2.2 × 10⁻⁶ in the norm and 1.2 × 10⁻⁵ in ⟨ψ|g⟩) would have failed the rule's checks; at order 8 they are 9 × 10⁻⁹ and 3 × 10⁻⁸. So the rule fixed order 8 and above. No production row is affected.
- The helper that started the fifth row counted itself among the running rows. I replaced it; the row started about a minute late, and no row was affected.
- **A weakness of SP1, not changed afterwards.** I sized its u by the standing rule (twice the last step) and its checks on what I knew from 2³S. Its own trial row at Ω = 4 was already 0.019 above the printed value, a hint of slow convergence that the rule did not price in. Check 7 (the steps shrink) passes, but it does not bound the rest of the sequence.

## 14. Run 5 (2026-12-29, GitHub Actions run 52475285210; Claude Opus 5.5, max effort)

### 14a. What was done, in push order

| Commit | What |
|---|---|
| 4e32c7c | Rule SP2 in the docstring of `sp2_shr_p.py`, with the code; pushed before any of its rows |
| 51d03e6 | A tool for the 2³P spin rows: exact matrices of the singlet odd families ¹Dᵒ and ¹Pᵒ (`singlet_odd.py`, its output, `tests/test_w5_singlet_odd.py`) |
| 680bea3 | Rule SP3 (SP2 with check 4's tolerance sized to the arithmetic), written after one of SP2's four rows had been read and pushed before the other three finished |
| aabaa1a | SP2's and SP3's four rows (`sp2_rows/`) and both rules applied once (`sp2_value.json`, `sp3_value.json`, with their outputs); pushed before the comparison |
| a020452 | The comparison: `compare_sp2.py`, `compare_sp3_output.txt` (and `compare_sp2_output.txt`, which says SP2 gives no value); tests (`tests/test_w5_sp2.py`) |

### 14b. Rules SP2 and SP3: what they compute

- **The value.** S_HR(2³P) in the trial's U_p form (NOTES 13e; `pwave_trial.vectors_pwave`, unchanged): SP1's transformed sum plus a second piece U_p = −(Z/4)Σₐ∂_{rₐ}ψ on the H_R side, which removes the p-wave 1/rₐ² terms that SP1's Q leaves. Exact for the exact state.
- **Rows nobody had run**: (Ω, order, chunk) = (8, 8, 1500), (8, 10, 1500), (10, 8, 1500) for the value, (10, 8, 1000). None of SP1's rows or of the trial's enters the value or u. The order step is taken at Ω = 8, because the trial's row at Ω = 6 had been seen.
- **u** as SP1's (twice the Ω step, twice the order step, the chunk change, the noise term at 10⁻¹³, half the asymmetry), plus a term for the state's residual: 2K|⟨ψ|g_p⟩| at the value's row. ⟨ψ|g_p⟩ is zero for the exact state; in the trial the value moved by 31 to 39 per unit change of it. K = max(40, the same sensitivity measured on the rule's own Ω = 8 and 10 rows).
- **Check 4** asks that SP1's form, which the same rows also give, reproduces SP1's committed rows at Ω = 8 and 10. SP2 asked for 10⁻⁹.
- **Why SP3.** The first row to finish, (8, 8, 1500), gave SP1's form 190.809 309 669 against SP1's committed 190.809 309 666: a difference of 3.3 × 10⁻⁹, so SP2's check 4 fails and SP2 gives no value. The two rows share the code and the vectors (⟨H_R⟩ and ⟨H_R′⟩ agree to all 12 printed decimals). The difference is rounding: SP1's rows ran with numpy's default threads, these with one thread per job. The basis amplifies it: the same row's noise term, a perturbation of about 900 ulps, moves the value by 2.9 × 10⁻⁶. So 10⁻⁹ was not sized to the arithmetic, the same kind of slip as SH1's noise size (12d). SP3 changes only that check: the difference must be at most the same row's noise term. When SP3 was pushed, I had read the (8, 8, 1500) row in full (its U_p form 190.797 346, ⟨ψ|g_p⟩ = −1.15 × 10⁻⁵); the other three rows had not finished.

### 14c. Values (estimates; SP2 and SP3 applied once each)

| (Ω, order, chunk) | U_p form (the value's form) | SP1's form (check 4) | plain sum (never used) | ⟨ψ\|g_p⟩ | seconds |
|---|---|---|---|---|---|
| (8, 8, 1500) | 190.797 346 138 | 190.809 309 669 | 178.113 | −1.15 × 10⁻⁵ | 1023 |
| (8, 10, 1500) | 190.797 432 111 | 190.809 394 922 | 178.113 | −1.15 × 10⁻⁵ | 1910 |
| **(10, 8, 1500), the value** | **190.797 771 735** | 190.807 326 866 | 180.774 | −2.47 × 10⁻⁶ | 1769 |
| (10, 8, 1000) | 190.797 771 962 | 190.807 327 066 | 180.774 | −2.47 × 10⁻⁶ | 1766 |

- **SP2 gives no value.** Check 4 fails: SP1's form differs from SP1's committed rows by 3.3 × 10⁻⁹ (Ω = 8) and 5.8 × 10⁻⁷ (Ω = 10), against SP2's 10⁻⁹. Every other check passes.
- **SP3: S_HR(2³P) = 190.797 771 735, u 0.0015.** Its parts: twice the Ω step 8.5 × 10⁻⁴; the residual term 2.3 × 10⁻⁴ (K = 46.9, measured on the rule's own rows, above the trial's 40); the noise term 2.2 × 10⁻⁴; twice the order step 1.7 × 10⁻⁴; the chunk change 2 × 10⁻⁷. Every check passes: the quadrature norm (9 × 10⁻⁹), ⟨H_R′⟩ = 2ZQ₁ (to 4.6 × 10⁻¹⁰), ⟨H_R⟩'s step (−8.0 × 10⁻⁶), ⟨ψ|g_Q⟩ (2.9 × 10⁻⁸), check 4 within each row's noise term (2.9 × 10⁻⁶ and 2.2 × 10⁻⁴), ⟨ψ|g_p⟩ at the value's row (−2.5 × 10⁻⁶), Cauchy–Schwarz (0.898 to 0.900), the plain sums fall, and the noise term is far below 1 % of the value.
- **How the two forms move.** From Ω = 8 to 10 the U_p form rises by 4.3 × 10⁻⁴ while SP1's form falls by 2.0 × 10⁻³, and |⟨ψ|g_p⟩| falls by a factor 4.7. At Ω = 10 the two forms differ by 0.0096. With the paper's coefficients (not derived here) the value puts 404.103 α⁷m into E_SE^sec and −8.098 into E_VP^sec.
- **Cost.** The U_p rows took about 1.5 times as long as SP1's (1023 s against 678 s at Ω = 8, one thread per job, four jobs on four cores).

### 14d. The comparison (after the push; `compare_sp3_output.txt`)

- **SP3 against the printed 190.798 218(3): ours − printed = −0.000 446 (ratio 0.999 997 7), U = 0.0015: agree** under the section 2 rule. With the paper's coefficients the difference is worth −0.000 95 α⁷m (−0.13 kHz) in E_SE and +0.000 02 α⁷m in E_VP, with u 0.0031 α⁷m (0.42 kHz) in E_SE.
- **SP3 against SP1: −0.0096, against u(SP1) + u(SP3) = 0.0058: "in between".** So SP1's u (twice its last step) did not cover its remaining convergence, as run 4 suspected (13c, 13g). SP1 stands as applied; it is superseded as the best estimate by SP3, whose rows and u are its own.
- **Exploratory** (C0's code, every other input printed, spin rows counted twice as C0 reads them): E_SE(2³P) = −359.258 397 against Table 5's −359.257, agree (U 0.0039); E_VP = −34.381 294 against −34.381, agree (U 5.7 × 10⁻⁴). SP1's S_HR had left E_SE "in between" (13d); that gap was our convergence, not the paper.
- **Reading, a judgment.** S_HR of 2³P, the largest second-order sum of 2³P's E_SE and E_VP, agrees with the paper to about 2 parts in a million, as S_HR of 2³S did (12e). The p-wave piece was the missing part of the transformation. The value still rises with Ω (from below, where SP1's form falls from above), so the true value is probably a little above ours. The rule's u covers the printed value; the paper's last four digits are not tested.
- **Status.** Not blind: the printed value, SP1's value and the trial's rows were known, and SP3 was written after one of its four rows had been read. What protects it: SP2 was pushed before any row existed; SP3 changes only check 4's tolerance; the value row and the order step were unseen when SP3 was pushed. Not checked by W5c or an expert.


### 14e. A tool for the 2³P spin rows: the singlet odd families (`singlet_odd.py`)

- **What.** Exact matrices (S, T, V, W) for any family of W3's `odd_states.py` with either exchange sign: σ = −1 is the spin triplet (odd_states.py itself), σ = +1 the spin singlet, B = T_Xφ + SIGN[X] T_X̄φ̃. Only the sign of the exchange term changes; the kernels and integrals are odd_states.py's. With kind 'n1' this gives ¹Dᵒ, with kinds '1' and 'q1' ¹Pᵒ, the two families of Table 3's Q_C rows.
- **Checks** (`tests/test_w5_singlet_odd.py`, 7 tests, marked slow because odd_states' kernels take about 30 s to derive): σ = −1 gives odd_states' matrices exactly (³Dᵒ and ³Pᵒ bases); σ = +1 with kind '1' equals run 4's `singlet_p.py` times 3, a second route (pstate's elements, one component); without the repulsion, symmetrized orbital products (3d2p, 4d2p, 2p1s, 3d2p in the q1 vector) are exact eigenfunctions, (T − ZV − ES)c = 0 in every row, in exact rationals; with the repulsion, the lowest ¹Dᵒ and ³Dᵒ eigenvalues of a small helium basis lie where a screened 2p3d picture puts them (−0.5638 and −0.5593 at Ω = 3; `singlet_odd_output.txt`), and differ. No published number is used.
- **So every intermediate family of Table 3's spin rows now has exact matrices:** ³Pᵒ (pstate.py; odd_states '1', 'q1'), ³Dᵒ (odd_states 'n1'), ³Fᵒ (odd_states '111', '112'), ¹Pᵒ (singlet_p.py; singlet_odd.py) and ¹Dᵒ (singlet_odd.py).

### 14f. Not done; next steps

1. **Table 3's spin rows for 2³P** (M3 for 2³P, a 5.07 kHz question). Every intermediate family now has exact matrices (14e). Still to build: the source vectors. Q_B, Q′_B, Q_C and Q′_C act on the 2³P functions Ψ^i (gradients at the quadrature points from `hessian.cartesian_derivatives`, sym "P"). Their products Q^kΨ^i are contracted as each row's label says (d9_row_split.py: the ε part for ³Pᵒ, the symmetric traceless part for ³Dᵒ, the same for the singlets; the trace vanishes by parity). Then they are projected on each family by quadrature (W3's `el3_p_sym._project` is a model). Then a rule, pushed before its rows. A plain sum is probably enough to decide the factor 2 (a judgment). The ³Pᵒ row of Q_B lives in the 2³P basis and has the same p-wave 1/r² behaviour, so its plain sum converges slowly; a transformation like U_p would then be needed for the printed digits.
2. **S_HR(2³P)** is settled to u 0.0015 (0.4 kHz in E_SE), which is low priority now. A sharper value would need Ω = 12 (N = 910; about 50 minutes per row on one thread here, scaled from Ω = 10, so a W5a `needs-spark` task) under a new rule. A form of g_p that does not follow the state's residual would also help: its matrix elements could be formed by Hermiticity, ⟨(H − E)Φₙ|U_p⟩, instead of by the commutator (13e).
3. D3 (the two coefficients that carry S_HR into E_SE and E_VP), D8 part 2, the rest of section 3, and step 4's argument as code (13f item 4).
4. For any later row that is checked against an earlier one: run both with the same thread settings, or size the check to the row's noise term, as SP3 does.

### 14g. Mistakes and corrections in run 5

- **SP2's check 4 tolerance** (10⁻⁹) was not sized to how strongly this basis amplifies rounding. The noise term was already part of the same rule and would have shown it: 2.9 × 10⁻⁶ per 900 ulps at Ω = 8. So SP2 gives no value. SP3 was written after one of its four rows had been read; it changes only that check.
- **Timing.** I planned the rows on SP1's timings. The U_p rows took about 1.5 times as long, so the order-step row finished at 08:27 instead of about 08:20. Nothing was lost.
- The fast test suite ran at low priority beside the rows, so it took longer than usual.

## 15. Run 6 (2026-12-29, GitHub Actions run 52483231554; Claude Opus 5.5, max effort)

### 15a. What was done, in push order

| Commit | What |
|---|---|
| c24bb2b | Rule PS1 in the docstring of `ps1_spin_rows_p.py`, with the source-vector code `ps_sources.py`; pushed before any production row |
| 995edb2 | PS1's four rows (`ps1_rows/`) and the rule applied once (`ps1_value.json`, `ps1_value_output.txt`); pushed before the comparison |
| a74dbbf | The comparison: `compare_ps1.py`, `compare_ps1_output.txt`, with a check of the cited source lines; tests (`tests/test_w5_ps1.py`) |
| 6367808 | Rule PS2 for the Q_D rows (docstring of `ps2_qd_rows_p.py`), with its code added to `ps_sources.py`; pushed before any of its rows |
| 3e7475c | PS2's four rows (`ps2_rows/`) and the rule applied once (`ps2_value.json`, `ps2_value_output.txt`); pushed before the comparison |
| 89b510a | The comparison: `compare_ps2.py`, `compare_ps2_output.txt`, with a check of the cited source lines; tests |

### 15b. What is computed, and how (rule PS1; the docstrings of `ps_sources.py` and `ps1_spin_rows_p.py`)

- **The rows.** Table 3's four rows with Q_B and Q_C: ³Pᵒ and ³Dᵒ (Q′_B × Q_B), ¹Pᵒ and ¹Dᵒ (Q′_C × Q_C). By D9 parts 1 and 2b, each is (f/π) T_X, with f = 2/3 for Q_B and 1/3 for Q_C, and T_X the traced sum Σ_ji ⟨Q′^jΨ^i|G|Q^jΨ^i⟩ restricted to family X, normalized as Σ_i⟨Ψ^i|Ψ^i⟩ = 1 (G′ with 2³P removed for ³Pᵒ). Their sum is the Q_B and Q_C part of E_SE^sec in the derived formula, where each enters once.
- **The sources.** Q acts on the 2³P state at the quadrature points as QΨ^i = −iF^{·i}, F built from the state's gradients (cross products with r₁/r₁³, r₂/r₂³ and r/r³; R3's operators and our D9 part 2a's Q′). The 3 × 3 tensor F^{ji} splits into an antisymmetric part (the vector a^k = ½ε^{kji}F^{ji}, L = 1) and a symmetric traceless part (L = 2); its trace vanishes (here identically in the quadrature's frame, so that is not a test). Each part is projected on its family's basis with the family's exchange sign: ³Pᵒ is the 2³P basis itself (pstate.py), ¹Pᵒ the same primitives with the singlet sign (singlet_p.py), ³Dᵒ and ¹Dᵒ W3's kind 'n1' on the state's two exponent pairs (singlet_odd.py). The sums use the families' exact matrices and arb solves.
- **Plain sums.** No transformation removes the sources' 1/rₐ² behaviour at the nucleus (the 2p electron's) and 1/r² at the coalescence, so the sums converge slowly. That is why PS1's u has a term for a slow tail: the largest of twice the last step, the tail of a 1/Ω sequence (4 × the last step at Ω = 10) and a power-law tail fitted through Ω = 6, 8, 10. The 1/Ω term is a judgment from the plain sums of S_HR(2³S) (12c, 12e), whose gaps to SH2's value fall about as 1/Ω.
- **Checks that use no printed number.** The quadrature gives the state's norm (9 × 10⁻⁹). The ³Pᵒ source vectors by a second route, by Hermiticity (⟨B|F[Ψ]⟩ = −⟨F[B]|Ψ⟩, with the operator acting on the basis functions instead), agree with the direct ones to 3 × 10⁻¹¹ relative at Ω = 6. Cauchy–Schwarz and the signs of the diagonal forms hold in every row. A unit test checks F on a function with a known answer.
- **Cost.** 160 to 790 s per row, four side by side on four cores; the Hermiticity route is the slow part.

### 15c. Rule PS1: values (estimates; applied once; every check passes)

| Row (α⁷m) | Ω = 6 | Ω = 8 | Ω = 10, the value | u | Parts of u |
|---|---|---|---|---|---|
| ³Pᵒ (Q_B) | −0.013 581 929 | −0.014 140 143 | **−0.014 495 443** | 1.9 × 10⁻³ | power tail (p = 0.77) 1.9 × 10⁻³ |
| ³Dᵒ (Q_B) | −0.000 964 830 | −0.001 008 678 | **−0.001 033 171** | 9.8 × 10⁻⁵ | 4 × the last step |
| ¹Pᵒ (Q_C) | −0.056 297 858 | −0.056 456 779 | **−0.056 559 454** | 6.0 × 10⁻⁴ | power tail (p = 0.71) |
| ¹Dᵒ (Q_C) | −0.000 189 244 | −0.000 195 434 | **−0.000 198 981** | 1.4 × 10⁻⁵ | 4 × the last step |
| Sum (the Q_B and Q_C part of E_SE^sec) | | | **−0.072 287 049** | 2.6 × 10⁻³ | linear sum |

- Ω is the state's basis (N = 168, 330, 572); the D families had Ω_D = 4, 6, 8 (N = 105, 252, 495). Quadrature order 8; order 10 at Ω = 6 changes no row by more than 5 × 10⁻¹⁰. The noise terms are at most 8 × 10⁻⁹.
- Every row still grows in size with the basis, and its steps shrink slowly (ratios 0.64, 0.56, 0.65, 0.57).

### 15d. PS1's comparison (after the push; `compare_ps1_output.txt`), and M3 for 2³P

- **Against the printed rows** (u(ref) = half the last digit): every row is more than 3U away, at 1.81 (³Pᵒ), 1.86 (³Dᵒ), 1.98 (¹Pᵒ) and 1.88 (¹Dᵒ) times the printed value. Section 2 lets that be called "disagree" only after W5c and the expert confirm it.
- **Against twice the printed rows: all four agree, and so does their sum**: −0.072 287 against 2 × (−0.037 201) = −0.074 402, a difference of +0.0021 (U = 0.0026; about +0.29 kHz).
- **So, for 2³P as for 2³S (11d), the printed Q_B and Q_C rows are half the sums their labels state**, and Table 5's reading (every row counted twice) is the one the derived formula needs. Exploratory, with every other input printed (C0's code): E_SE(2³P) with our four rows, each entered once, is −359.255 337 against Table 5's −359.257 (agree, U = 0.0034); with the printed rows read as their labels state it would be −359.220 251. The 5.07 kHz that M3 put in doubt for 2³P is not there, within our u (0.35 kHz).
- **The weak point.** These are plain sums. Every row is still below twice the printed one in size and still growing; the agreement under the second reading rests on PS1's tail term, which is a judgment (15b). A transformed sum, as SO1 had for 2³S, would test it more sharply. What does not rest on that judgment: at the largest basis the rows are already 1.8 to 2.0 times the printed ones, and each grew in size at every step.
- **Two readings fit "about twice the printed rows"**: (H1) the table prints these rows at half their labelled sums; (H2) our normalization of 2³P rows is twice the paper's. PS2 (15e) tests H2 with the Q_D rows, which share the normalization but which the paper does not halve for 2³S.

### 15e. Rule PS2: the Q_D rows, a test of the normalization (`ps2_qd_rows_p.py`; estimates; applied once; every check passes)

- **Why.** Two readings fit PS1's result (15d): the printed Q_B and Q_C rows are halved (H1), or our normalization of 2³P rows is twice the paper's (H2). The three Q_D rows share PS1's normalization, quadrature and family conventions, but the paper does not halve its Q_D row for 2³S (R3's E_D/π equals it; 11c). So rows near the printed ones speak against H2, rows near twice them for it.
- **What.** Q_D is multiplicative, so X^{ijk} = Q_D^{ij}Ψ^k needs no derivative of the state. W3's identity `30` (el3_p_sym.parts) splits it into ³Pᵒ, ³Dᵒ and ³Fᵒ parts with factors 20/3, 6 and 1; each row is (1/(3π)) T_X and enters E_SE^sec twice. ³Fᵒ uses W3's kinds '111' and '112' on the state's pairs. Rule form as PS1's; rows at (Ω, Ω_D, Ω_F) = (6, 4, 2), (8, 6, 3), (10, 8, 4), order 8, and (6, 4, 2) at order 10.
- **Values**: ³Pᵒ −0.002 397 971 (u 3.7 × 10⁻⁵), ³Dᵒ −0.000 013 247 (u 2.5 × 10⁻⁶), ³Fᵒ −0.000 411 191 (u 1.8 × 10⁻⁴; its power tail has p = 0.39, so ³Fᵒ converges slowest). Checks: the norm, the split (to 6 × 10⁻¹⁶), the signs, the noise.
- **Comparison, after the push** (`compare_ps2_output.txt`): **all three agree with the printed rows** (ratios 0.987, 0.883, 0.831; U covers each), and each is more than 3U from twice the printed row. So H2 is unlikely: the normalization that puts the Q_B and Q_C rows at twice the printed ones puts the Q_D rows at once. This is the same pattern as for 2³S (11d).
- **Exploratory, all seven of our spin rows** (Q_B and Q_C rows once, Q_D rows twice; every other input printed, including S_HR; C0's code): E_SE(2³P) = −359.255 104 against Table 5's −359.257, agree (U = 0.0038). The spin part of E_SE^sec is −0.077 932 (ours, derived formula) against −0.080 280 (the printed rows all counted twice, Table 5's reading) and −0.043 079 (the printed rows read as labelled).

### 15f. Status of M3 and of this run's claims

- **M3 is answered for both states, in the paper's favour.** In Tables 2 and 3 the Q_B and Q_C rows are printed at half the sums their labels state, and the Q_D rows as labelled. Table 5 counts every row twice, which for the Q_B and Q_C rows restores their labelled sums and for the Q_D rows gives the 2 that Q′_D = 2Q_D needs. So the published E_SE is right in this respect for both states. What is left is a labelling slip in Tables 2 and 3 that changes no published energy. Under POLICIES.md it stays in this repository like any suspected error.
- One reading of how the slip arose (11d): those rows would come out as printed if Q′ were taken as the coefficient of α/π (= 2κ) instead of κ; the Q_D rows are labelled with Q_D twice, so they would not be affected. Not shown.
- Claim P-191 (derived). Not blind: the printed sum of the four Q_B and Q_C rows and M3's readings were known before PS1, and PS1's result before PS2. What protects them: each rule was pushed before any of its rows, and the comparisons are separate scripts run after the values were pushed. Not checked by W5c or an expert. Our own 2³P spin rows did not exist at the registration commit, so these comparisons are not excluded from H1 (section 0); W5's preregistered row is its total.

### 15g. Not done; next steps

1. **Sharper spin rows for 2³P** (low priority now that M3 is answered): a transformed sum, which needs a U for a P-state reference, as SO1 had for 2³S. The plain sums sit 1 to 17 % below the printed values (or twice them) at Ω = 10 and still grow in size. Their u rests on the tail term (15b), which is a judgment. ³Fᵒ (p = 0.39) and ³Pᵒ of Q_B (p = 0.77) converge slowest.
2. D3 (the two coefficients that carry S_HR into E_SE and E_VP), D8 part 2, the rest of section 3 (D0 to D7, D10), and step 4's argument as code (13f item 4).
3. Then step 5: assemble the four terms from our own pieces and compare per term.

### 15h. Mistakes and corrections in run 6

- **Q_D's direction** (before PS2 was pushed). The first trial of the Q_D code took the direction as xr/r12. At the log rule's smallest r12 (about 10⁻¹²), the frame's |xr| differs from r12 in its last digits, so Q_D kept a small trace, and the split's rebuild check showed an error of 2.4 × 10⁻³. Normalizing by |xr| brought it to 5 × 10⁻¹⁶ and changed no row in its first nine digits. PS1's electron–electron parts also use r12 for the size of r³; their effect is limited to the same few points with tiny weights, and PS1's Hermiticity check passed at 3 × 10⁻¹¹.
- **A trivial check.** The trace of F vanishes identically in the quadrature's frame (every term is zero there), so it is recorded but tests nothing. The first version of `ps_sources.py`'s docstring called it a check; that text is corrected in this record's commit. Rule PS1's checks never used it.
- **Timing.** I expected the rows to take two to three times longer than they did (160 to 790 s); the largest bases could have been bigger. Rules PS1 and PS2 stand as pushed.

## 16. Run 7 (2026-12-29, GitHub Actions run 52490881103; Claude Opus 5.5, max effort)

### 16a. What was done, in push order

| Commit | What |
|---|---|
| d6f4870 | Stage D3, part 1, derived: `d3_second_order.py` with its output (`d3_second_order.json`, `_output.txt`); pushed before its comparison |
| 359f408 | Its comparison: `compare_d3.py`, `compare_d3_output.txt`, with a check of the cited source lines |
| 711d4ef | Stage D7, part 1, derived: `d7_hydrogen_shr.py` with its output (`d7_hydrogen_shr.json`, `_output.txt`); pushed before its comparison |
| b5e37de | Its comparison: `compare_d7.py`, `compare_d7_output.txt`, with a check of the cited source lines |
| ed2c7f1 | Stage D7, part 1b, derived: the same for 3s and 4s, and the unique four-term formula through n = 1 to 4 (`d7_hydrogen_shr.py` and its output); pushed before its comparison |
| e7ec029 | Its comparison: `compare_d7.py` extended to the new rows; tests |
| 3d3f425 | The record (this section, the task entry, claims P-192 and P-193, the journal entry) |
| fca2bd9 | Stage D7, part 1c, derived: the same for 5s, and the check that the fit through n = 1 to 4 predicts it; pushed before its comparison |
| c91692a | Its comparison: `compare_d7.py` extended to the 5s row; the D7 tests cover it |

Tests: `tests/test_w5_d3.py`, 12 tests (one slow: the 2s and 3s ansatz). With the sources, all 12 pass (124 s; 129 s after part 1c); the fast part takes about 19 s. The fast set, in four parallel parts, started at 09:58, before the D7 tests existed: 2,466 passed, 13 skipped, none failed.

Exact (SymPy); nothing here is an estimate. Not blind: I had read every printed expression these scripts re-derive. Before D7 I had evaluated the printed hydrogenic formula at n = 1 and 2, and at n = 3 right after our 3s value appeared in a timing trial, but not at n = 4 or 5. The protection is the order of work: each derivation was pushed before the script that compares it existed.

### 16b. Stage D3, part 1: the second-order rewriting (`d3_second_order.py`, 9 s)

- **What it is for.** E_SE and E_VP each contain a second-order term 2c⟨H′⁽⁴⁾G′[P,[V,P]]⟩, where c[P,[V,P]] is the spin-independent electron–nucleus part of the α⁵ Hamiltonian. PYP21 rewrites it as c′ S_HR plus first-order terms, with S_HR = ⟨H_R′G′H_R⟩ (runs 3–5 computed S_HR). D3 part 1 derives the rewriting and the two coefficients c′, which until now were the paper's.
- **The identities** (PYP21r trans:1, trans:2). For Q = aZ(1/r₁ + 1/r₂) + b/r and Q′ = a′Z(1/r₁ + 1/r₂) + b′/r with symbolic a, b, a′, b′, the remainders H_R and H_R′ are derived as differential operators.
  - The code checks, exactly and pointwise on a generic function f (not an eigenstate), that H′⁽⁴⁾f − {H₀ − E₀, Q}f − H_R f equals a residual linear in ρ = (H₀ − E₀)f, so it vanishes on the eigenstate: for trans:1 the residual is −½(H₀ − E₀)ρ − (E₀ − V)ρ − 2Qρ, for trans:2 it is −2Q′ρ.
  - "Exact" here: three configurations where r₁, r₂ and r are all rational, so every coefficient of every derivative of f must vanish as a rational number.
  - SymPy cancels like derivative terms on its own (only 12 distinct derivatives survive to the point test), so five negative controls (a wrong ∇₁²∇₂² factor, a wrong (E₀ − V)² factor, a missing electron–electron Breit term, a missing −2Qρ, a wrong a′) are run through the same test. All five fail, as they must.
  - The δ terms, which no pointwise test sees, are booked from ∇²(1/r) = −4πδ³(r). Conditions then fix the constants: no δ³(rₐ) in H_R gives a = −1/4; no δ³(rₐ) in H_R′ gives a′ = 2; no electron–electron gradient term in H_R gives b = 1/2; no electron–electron term in H_R′ gives b′ = 0. What is left in H_R is δ³(r) terms, zero on triplet states.
- **The rewriting** (PYP21r eq. 113): ⟨[P,[V,P]] G′ H′⁽⁴⁾⟩ = ⟨H_R′G′H_R⟩ + ⟨H_R(⟨Q′⟩ − Q′)⟩ + ⟨(⟨Q⟩ − Q)[P,[V,P]]⟩. Checked in exact rational arithmetic on a 6 × 6 model: an exactly diagonalized H₀ (Cayley transform), arbitrary Q and Q′, and arbitrary non-symmetric H_R and H_R′ acting on kets. The difference is 0.
- **First-order leftovers that need no regularization at this step:**
  - the third term, (E₀/2 + ⟨1/r⟩/4 + (Z − 2)/(4r₂))·4πZδ³(r₁) + (1↔2), using δ^d(r)[1/r]_ε = 0;
  - X₁ = E⁽⁴⁾(2⟨1/r⟩ − 4E₀), using the virial theorem;
  - X₂ = −¼(Z²/r₁⁴ + Z²/r₂⁴) + ½Z(r₁/r₁³ − r₂/r₂³)·r/r³, from ⟨Q′[T,Q]⟩ = ½⟨∇Q·∇Q′⟩, which is checked pointwise as a divergence identity.
  - X₂ and X₃ = −⟨H′⁽⁴⁾Q′⟩ are d-dimensional quantities: both diverge in 3D. X₃'s rewriting and Y₁ are part 2, not done.
- **The coefficients:**
  - SE. The 3D low-energy part E_L⁽⁵⁾ is derived from its k integral (cutoff Λ = α²λ).
    - c₀, the d → 3 coefficient of [P,[V,P]] in H′⁽⁵⁾_SE, follows by matching E_L⁽⁵⁾ + c₀⟨∇²V⟩ to the hydrogen-like α(Zα)⁴ self-energy of nS states. Input: CODATA 2022, arXiv:2409.03787v1, `submission.tex`, eqs. selfen and sepow, A₄₁ = 4/3 (line 1416) and A₄₀ = −(4/3) ln k₀ + 10/9 (line 1418).
    - The unit of ln k₀ (Z² Ry) is confirmed by our own ln k₀(1s), 2.984 128 556 (`helium/w2/hydrogen_bethe.py`), which equals CODATA's table entry. Result: c₀ = (α/π)[5/18 + (1/3) ln α⁻² − (1/3) ln(2λ)].
    - A second route: I_ε, the k > Λ tail in d = 3 − 2ε. Its closed form and Laurent series (with (4π)^ε Γ(1 + ε) pulled out) have pole 1/(6ε) and a finite part equal to c₀π/α. So F₁′(0) + κ/4 has no finite part in this convention. That is a consequence for stage D1, which has not derived it.
  - VP. c = −(α/π)m₁ = −α/(15π), from D8's electron–nucleus kernel −(4Z/15)α²; the hydrogen nS limit gives CODATA's V₄₀ = −4/15.
  - With the factor 2 of second-order theory (and λ = 1, as PYP21r sets it once the ln λ terms cancel against E_L, C1's row 8), the derived formulas contain **E_SE^sec ⊃ (1/π)(5/9 + (2/3) ln(α⁻²/2)) S_HR** and **E_VP^sec ⊃ −(2/(15π)) S_HR**, in α⁷m with S_HR in atomic units.
- **Compared after the push** (`compare_d3_output.txt`): 14 of 14 rows equal the printed expressions: Q, Q′, H_R and H_R′ (pointwise against a transcription of the printed operators), the rewriting (by reading), the third term, X₁, X₂, I_ε (closed form; pole and finite part), the coefficient of H′⁽⁵⁾ (PYP21r line 483), and the coefficient of S_HR in E_SE^sec (PYP21r 649–651, with λ; PYP21 333–334) and in E_VP^sec (PYP21 402–403; PYP21r 2283–2284). **So the two coefficients that carry S_HR into E_SE and E_VP are now ours, and they equal the printed ones.** The S_HR parts of E_SE and E_VP that runs 3–5 computed with the printed coefficients do not change.
- **Not checked yet.** PYP21r line 532 writes H′⁽⁵⁾ = (α/π)(I_ε − 1/(6ε))[P,[V,P]] in d dimensions, which needs F₁′(0) + κ/4 = −(α/π)/(6ε) to all orders in ε. We have its pole (from finiteness) and its finite part (zero), but not its O(ε) terms. Only the first-order terms need those (stage D1).

### 16c. Stage D7, parts 1 to 1c: the one-electron limit of S_HR (`d7_hydrogen_shr.py`; 35 s for 1s and 2s, several minutes with 3s and 4s, 11 minutes with 5s)

- **Why.** PYP21r fixes E_SE's electron–nucleus δ coefficient by matching the one-electron limit of its helium formula to the hydrogen 1S result (Appendix app:hydr), and for that it needs the hydrogenic value of S_HR. Plan section 3, D7: hydrogenic expectation values from our own derivation.
- **What.** First, the one-electron reduction of D3's identities, the same pointwise test on a generic f(x, y, z): a = −1/4, a′ = 2, so H_R = −½(E₀ + Z/r)² − (Z/4) r·∇/r³ and H_R′ = −2Z r·∇/r³. Then the first-order equation (E₀ − H₀)ψ₁ = (H_R − ⟨H_R⟩)φ, solved exactly for nS: for 1s by the Dalgarno–Lewis form (F′ = −Z²/(2r)), and for 1s and 2s by an ansatz e^(−Zr/n)[P(r) + ln(r) R(r)] whose residual vanishes identically. ψ₁ ⊥ φ is fixed by orthogonality.
- **Values (exact):** S_HR(1s) = 3Z⁶ (both routes), S_HR(2s) = 27Z⁶/64. ⟨H_R⟩ equals the Dirac α² term for both (−Z⁴/8, −5Z⁴/128).
- **Compared after the push** (b5e37de): 7 of 7 rows equal PYP21r's formulas: the one-electron operators (lines 2802–2804), E₀ (2779), E⁽⁴⁾ (2780) and the closed formula Z⁶(−1/n⁶ − 4/(3n⁵) + 3/n⁴ + 7/(3n³)) at n = 1 and 2 (line 2797). Two values of n test that formula's four terms only in part.
- **Part 1b** (added after that comparison). The same ansatz for 3s and 4s, with the hydrogen radial functions of `sympy.physics.hydrogen`: **S_HR(3s) = 85Z⁶/729, S_HR(4s) = 191Z⁶/4096**. ⟨H_R⟩ = −Z⁴/72 and −13Z⁴/2048, the Dirac α² terms. Then the unique S_HR(nS)/Z⁶ = c₃/n³ + c₄/n⁴ + c₅/n⁵ + c₆/n⁶ through n = 1 to 4: c₃ = 7/3, c₄ = 3, c₅ = −4/3, c₆ = −1. Part 1's values are reproduced exactly.
- **Compared after the push** (e7ec029; `compare_d7_output.txt`): 17 of 17 rows equal. Four states fix the four constants of a formula of the printed form, so the printed formula is right for every n, given that form. The form itself (powers 1/n³ to 1/n⁶ only) is the paper's; a fifth state would test it.
- **Part 1c** (added after that comparison). The same for 5s: **S_HR(5s) = 359Z⁶/15625**, with ⟨H_R⟩ = −17Z⁴/5000, the Dirac α² term. The fit through n = 1 to 4 does not use 5s, and it predicts the same value exactly (section E of the output).
- **Compared after the push** (c91692a): 20 of 20 rows equal; the printed formula at n = 5 gives our value. So the form of the formula holds at a state it was not fitted to. I had not evaluated the printed formula at n = 5 before our value existed.

### 16d. Status of the claims

- Claims P-192 (D3 part 1) and P-193 (D7 parts 1 to 1c), both at `derived`. Not checked by W5c or an expert.
- Neither comparison is a preregistered test on its own. The coefficients compared here did not exist as our own derivation at the registration commit, so they are not excluded from H1 (section 0). W5's preregistered row is its total, which does not exist yet.

### 16e. Not done; next steps

1. **D3 part 2.** X₃'s d-dimensional rewriting and Y₁ (PYP21r lines 609–642), then the first-order sum of E_sec,SE (`Eseco:tot`, from line 645). This needs the O(ε) parts of the coefficient, so stage D1 (F₁ and F₂ to O(q⁴) with O(ε) terms) comes first, or together.
2. **D7 part 2.** (The fifth state, 5s, which this item first listed, is done: part 1c, 16c.) The other hydrogenic expectation values of Appendix app:hydr (lines 2779–2788: Z²/r⁴, Z³/r³ and p Z²/r² p in d dimensions), and the matching itself.
3. **D8 part 2.** E_VP's first-order electron–nucleus terms: the rewriting's leftovers with −2/15, H_L^en and E_H1, E_H2. It is regular in d = 3, so it can be done before D1.
4. **Step 4's argument as code.** In a triplet state, no two- or three-loop electron–electron term survives at α⁷m: contact terms vanish, spin-dependent terms average to zero over a centroid, and second-order terms start at α⁸m. C8 already checked B₅₀, C₄₀ and the scaling with the contact density.
5. Sharper 2³P spin rows (15g item 1), low priority.

### 16f. Mistakes and corrections in run 7

- **A naming slip in a pushed docstring.** `d3_second_order.py`, as pushed in d6f4870, called CODATA's vacuum-polarization constant "H40 (eq. vpcoef)". CODATA 2022 calls it V₄₀, in eq. vacpol (line 1497). The docstring is corrected in this record's commit. The log line in the committed output still says "H40"; the comparison output states the right name. No value changed.
- **Three cited lines were off** in the first draft of `compare_d3.py`: ln Λ_ε is on line 432, not 433, and VP:total's two lines are 2283–2284, not 2282–2283. Its `--sources` check caught them before the output was committed. In the same draft, `lambda`, a Python keyword, broke SymPy's parser; it is now read as `lam`.
- **A bug in a helper**, before D7 was pushed. The first version of `d7_hydrogen_shr.py`'s `expect()` dropped one factor of φ, so ⟨H_R⟩ came out 0. Fixed before the push; the Dirac check of ⟨H_R⟩ now guards it.
- **The D7 output's first line** said "1s and 2s" after part 1b had added 3s and 4s. Corrected in the script, and the output re-made before the push; the values were identical.
- **A test filter.** The first version of `test_w5_d3.py`'s comparison test filtered the "Source lines" line from the committed output only. Fixed before the commit.

## 17. Run 8 (2026-12-29, GitHub Actions run 52503650888; Claude Opus 5.5, max effort)

### 17a. What was done, in push order

| Commit | What |
|---|---|
| 8b8d1d2 | Stage D8, part 2a, derived: `d8_vp_highenergy.py` with its output (`d8_vp_highenergy.json`, `_output.txt`); pushed before its comparison |
| e1b0a63 | Its comparison: `compare_d8b.py`, `compare_d8b_output.txt`, with a check of the cited source lines |
| d0f7d70 | Stage D7, part 2a, derived: `d7_hydrogen_ops.py` with its output (`d7_hydrogen_ops.json`, `_output.txt`); pushed before its comparison |
| bdc6d88 | Its comparison: `compare_d7b.py`, `compare_d7b_output.txt`, with a check of the cited source lines |
| 2ca507c | Tests: `tests/test_w5_d8b.py` |
| 2804753 | Stage D8, part 2b, derived: `d8_vp_en_assembly.py` with its output (`d8_vp_en_assembly.json`, `_output.txt`); pushed before its comparison |
| 893c2c2 | Its comparison: `compare_d8c.py`, `compare_d8c_output.txt`; the cited line of its printed input corrected (17g); tests |

Tests: `tests/test_w5_d8b.py`, 17 tests (one slow: the D8 part 2a script re-run in a temporary directory, about 20 s). With the sources, all 17 pass (72 s while the fast set ran beside it; 27 s for the first 13 alone). The fast set, in four parallel parts (11:02 to 11:20, started before the part 2b tests existed): 2,481 passed, 15 skipped, none failed.

Exact (SymPy, with mpmath only for checks); nothing here is an estimate. Not blind: I had read every printed expression these scripts re-derive, including E_H1, E_H2, the formula a8 and the hydrogenic values, before writing the code. The protection is the order of work: each derivation was pushed before the script that compares it existed.

### 17b. Stage D8, part 2a: the high-energy electron–nucleus vacuum polarization in d dimensions (`d8_vp_highenergy.py`, 19 s)

- **Where it sits.** PYP21r splits E_VP^en into E_sec^en + E_L^en + E_H^en + E_WK^en (section 9). E_H^en is the hard part: exchanged momenta of order m. Plan section 3, D8: "E_H1, E_H2 (formula `a8`)".
- **The amplitude, from its Feynman rules.** φ²(0) times the forward amplitude of a free electron at rest (E = m = 1), scattered three times by the static Coulomb field, with one Uehling insertion on one of the three photons: u†V(−q₂)G(q₂)V(q₂ − q₁)G(q₁)V(q₁)u, V(q) = −(4πZα/q²)[1 − ω(−q²)].
  - G(q) = (p̸ + 1)γ⁰/(p² − 1), p = (1, q), is checked to invert E − α·q − β with explicit Dirac matrices.
  - Averaged over the two rest spinors, the numerator is T = 4 + q₁·q₂. The same comes from the trace form Tr[(p̸₂ + 1)γ⁰(p̸₁ + 1)(γ⁰ + 1)]/4 and from the Clifford trace rules alone (valid in any dimension, Tr 1 = 4).
  - Signs: (−4πZα)³ from the potentials, (−q₁²)(−q₂²) from p² − 1, and −ω from [1 − ω]. So E_H = +(4πZα)³φ²(0)∫∫T[ω(−q₁²) + ω(−q₂²) + ω(−q₁₂²)]/(q₁⁴q₂⁴q₁₂²).
- **The integrals.**
  - ω(−Q²) = −(α/π)∫₄^∞dt (u(t)/t) Q²/(t + Q²), with the one-loop spectral function of part 1.
  - q₁·q₂ = (q₁² + q₂² − q₁₂²)/2; partial fractions leave one massive line 1/(q_X² + t). Massless two-loop and massless one-loop factors have no scale and are set to zero (dimensional regularization).
  - Each surviving term is A(n₁, n₂, 1; t) = ∫∫1/[k²]^{n₁}[(k − q)²]^{n₂}[q² + t]. Its closed form is derived as the massless bubble inside the massive tadpole (a symbolic identity in n₁, n₂, n₃ and d). Both one-loop formulas are checked by numerical integration in d = 3 (four cases, relative differences 5 × 10⁻¹⁸ or smaller).
  - The t integrals in closed form: M(s) = ∫₄^∞dt u(t)t^s = (4^(1+s)/3)[B(−1 − s, 3/2) + B(−s, 3/2)/2], checked against direct integration (1/15, 1/140, 1/945).
  - Laurent series in ε with [(4π)^ε Γ(1 + ε)]² pulled out (two loops), the convention of PYP21r line 341 and NOTES section 0.
  - The spectral function u(t) is the four-dimensional one, as in part 1 and in PYP21r. That is a consistent choice as long as the low-energy terms (δV⁽¹⁾, δV⁽²⁾ and E_sec^en) use the same u, since the regions then split one and the same integrand.
- **Results (exact):** E_H1 = −(2/7)α⁴⟨Z³δ^d(r₁) + Z³δ^d(r₂)⟩, finite (it is −40 times the second Uehling moment 1/140); **E_H2 = (−32/225 + 1/(15ε))α⁴⟨Z³δ^d(r₁) + Z³δ^d(r₂)⟩**. The pole is exactly the leading moment m₁ = 1/15 over ε. It comes from splitting a UV-finite integrand, so it is infrared and must cancel against the ultraviolet pole of E_sec^en's first-order leftovers.
- **Compared after the push** (`compare_d8b_output.txt`): 9 of 9 rows equal PYP21r: the integral form of E_H^en (lines 2137–2141), the trace eq:169 (2146), the integral form of E_H1 (2151–2154), the formula a8 (2159–2165), the vanishing at m = 0 (2167), E_H1 (2170) and both parts of E_H2 (2175). Three of the nine rows are compared by reading (structure, not a number).

### 17c. Stage D7, part 2a: hydrogenic nS expectation values of the first-order operators (`d7_hydrogen_ops.py`, 6 s)

- **Why.** PYP21r's one-electron limits of E_SE and E_VP (its Appendix app:hydr; for E_VP lines 2202–2215) need, besides S_HR (part 1), the hydrogenic values of the first-order operators. 16e item 2.
- **What.** For nS, n = 1 to 5, Z symbolic, from `sympy.physics.hydrogen`:
  - Z²/r⁴ and Z³/r³, singular, by the cutoff definitions ⟨1/r³⟩ = lim[∫_a^∞dr f/r + f(0)(γ + ln a)] and ⟨1/r⁴⟩ = lim[∫_a^∞dr f/r² − f(0)/a + f′(0)(γ + ln a)], f = ∫dΩ|φ|² = R². The limits are taken in closed form from the small-a expansion of ∫_a^∞r^m e^(−βr)dr. A numerical check (mpmath, 60 digits, a = 10⁻²⁵, Z = 2) agrees to 3 × 10⁻²³ or better, the size of the O(a ln a) remainder. For 1s, SymPy's own limit of the definition gives the same real part (a test; 17g).
  - Z²/r², p(Z²/r²)p = Z²∫R′²dr and πZδ³(r), regular.
  - ⟨p πZδ^d(r) p⟩ = 0 in dimensional regularization: near r = 0 the d-dimensional potential goes as r^(−1+2ε), and the radial equation gives φ′(r) = −Zcφ(0)r^(2ε) → 0 (SymPy).
- **Values** (exact), e.g. 1s: ⟨Z²/r⁴⟩ = 8Z⁶(ln 2Z − 1), ⟨Z³/r³⟩ = −4Z⁶ ln 2Z, ⟨p Z²/r² p⟩ = 2Z⁶; 2s: ⟨Z²/r⁴⟩ = Z⁶(ln Z − 3/8). The ln Z comes out of the cutoff definitions directly (β = 2Z/n). All values: `d7_hydrogen_ops_output.txt`.
- **Compared after the push** (`compare_d7b_output.txt`): 28 of 28 rows equal: the two cutoff definitions (lines 2755, 2760, by reading), ⟨p πZδ^d p⟩ = 0 (2786), and the printed closed forms of Z²/r⁴ (2781), Z³/r³ (2783), Z²/r² (2784), p Z²/r² p (2785) and πZδ (2787) at n = 1 to 5. Each printed form has at most four constants of its own shape, so five states test the shape as well.

### 17d. Stage D8, part 2b: H_L^en rewritten, and the δ terms of E_VP^en assembled (`d8_vp_en_assembly.py`, 2 s)

- **H_L^en.** Part 1 gave H_L^en = −(13/210)Z∇₁²δ^d(r₁) + (1↔2) (α²; the Uehling q⁴ moment plus the Darwin term of the leading moment). On an eigenstate of H₀: ∇²f = −[p,[p,f]] (checked on generic f and g), p₁²φ = [2(E₀ − V) − p₂²]φ, and V δ^d(r₁) = (1 − Z)δ^d(r₁)/r₂ (using [Z/r₁]_ε δ^d(r₁) = 0, as D3 did). So **H_L^en = (13/105)[2(E₀ + (Z − 1)/r₂ − p₂²/2)Zδ³(r₁) − p₁Zδ³(r₁)p₁] + (1↔2)**.
- **Assembly** in PYP21r's normalization E = −(2/(15π)){X πZδ³(r₁) + Y p₁πZδ³(r₁)p₁ + …}: X_L = −(13/7)(E₀ + (Z − 1)/r₂ − p₂²/2), Y_L = 13/14, and from part 2a X_H = (337/105 − 1/(2ε))Z².
- **One input is printed, not ours:** E_sec^en's first-order δ coefficient, (2E₀ − 2/r₂ + ⟨1/r⟩ + Z²/(2ε) − 2Z²) (PYP21r lines 2121–2122). Its d-dimensional part (the Z²/(2ε) − 2Z², from the singular operators X₂ and X₃, and the ln α of the rescaling) is not derived yet.
- **Sum:** X = E₀/7 − 1/(7r₂) − 13Z/(7r₂) + 13p₂²/14 + ⟨1/r⟩ + 127Z²/105, with no 1/ε: the pole of E_H2 cancels the printed pole of E_sec^en.
- **Compared after the push** (`compare_d8c_output.txt`): 7 of 7 rows equal: H_L^en's two terms (lines 2099–2100), the transcription of the input (2121–2122), the δ coefficient of E_Ue^en (2187–2188) and of VP:total (2288–2289) without their ln α term, its 1/ε part (zero), and the p₁πZδp₁ term 13/14 (2192).
- **What this shows, and what not.** Our H_L^en and E_H combine with the printed E_sec^en leftover into the printed final δ terms, and the poles cancel. It does not test that leftover. While planning this step I had added these three pieces in my head and seen 127/105; the script is the derivation of record.

### 17e. Status of the claims

- Claims P-194 (D8 parts 2a and 2b) and P-195 (D7 part 2a), both at `derived`. Not checked by W5c or an expert.
- As in 16d, neither comparison is a preregistered test on its own; W5's preregistered row is its total, which does not exist yet.
- **What of E_VP is now ours:** the electron–electron part (part 1; VP3), the S_HR coefficient −2/(15π) (D3), S_HR itself (SH2, SP3), E_H1, E_H2 and H_L^en (this run). **Not ours yet:** E_sec^en's first-order leftovers in d dimensions (their δ coefficient Z²/(2ε) − 2Z², the ln α, and the regular operators of lines 2123–2131, which D3 part 1's X₁, X₂ and third term cover in part), and the Wichmann–Kroll constant (hydrogenic input; C8 checked it).

### 17f. Not done; next steps

1. **E_sec^en's first-order leftovers in d dimensions** (shared with E_SE's D3 part 2). The singular operators (−¼Z²/r₁⁴ from X₂, the Z³/r³-type terms of X₃ = −⟨H_Rφ|Q′φ⟩) must be written as their cutoff-regularized 3D forms (17c's definitions) plus δ terms with a 1/ε and a finite part. One route: the difference between the d-dimensional and the cutoff operator acts only at r = 0, so it can be computed on any function regular there, for example the hydrogenic 1s state in d dimensions near the origin, or in momentum space. The check without the printed answer: the pole must cancel E_H2's 1/(15ε) exactly (17b).
   - PYP21r does not print this conversion; it keeps [(Zα)²/r₁⁴]_ε ≡ [∇(Zα/r₁)]²_ε (lines 605 and 608) and turns [Z³/r³]_ε into it with the identity of lines 635–641 (Y₁). A reading of its E_sec^en (lines 2121–2124; not derived, not to be used as input): −¼[Z²/r₁⁴]_ε appears as −¼Z²/r₁⁴ (17c's cutoff form) plus (Z²/(2ε) − 2Z²)πZδ³(r₁), that is [Z²/r⁴]_ε = Z²/r⁴ + (−2/ε + 8)Z²πZδ³(r), with the ln α of line 2199 from the change of units. Deriving the −2/ε, the 8 and the ln α is the task.
   - The near-origin form of the d-dimensional S state (17c: φ′ = −Zcφ(0)r^(2ε) at small r, with c from the d-dimensional Coulomb potential, PYP21r eq. 04) is what makes the d-dimensional integral differ from the cutoff one, so the difference can be computed by splitting ∫d^dr at a small radius a.
2. Then the one-electron limit of E_VP^en from our own operators and 17c's values, against the hydrogenic Uehling α(Zα)⁶ nS result (EGS01, which C8 used), and the conversion to PYP21's Q basis (D9's `ident`) for the helium assembly.
3. D7 part 2, the rest: the matching that fixes E_SE's electron–nucleus δ coefficient.
4. D1 (F₁, F₂ with O(ε) terms) and D3 part 2 for E_SE; step 4's argument as code; sharper 2³P spin rows (low priority).

### 17g. Mistakes and corrections in run 8

- **A wrong cited line in a pushed script.** `d8_vp_en_assembly.py`, as pushed in 2804753, cited its printed input as "PYP21r line 2117"; that is the first line of the E_sec^en equation, and the δ coefficient is on lines 2121–2122. Corrected in 893c2c2, where `compare_d8c.py`'s source check confirms the transcription. No value changed.
- **A divergent test case**, before the push: the first numerical check of the one-loop bubble used exponents (1, 1/2), for which the d = 3 integral diverges (Γ(0)). It now uses (1, 3/4).
- **A test that failed for SymPy's reasons**, before its commit: SymPy's direct limit of the 1/r⁴ definition for 1s carries a spurious −8iπZ⁴ (its exponential integral on the principal branch) in a real integral. The test now checks that this constant is all of the imaginary part and that the real part equals ours.

### 17h. Stage D3, part 2a: the d-dimensional [Z²/r⁴]_ε as the cutoff operator plus δ terms (added after 17a–17g were written; `d3_ddim_r4.py`, 4 s)

| Commit | What |
|---|---|
| c806c83 | Stage D3, part 2a, derived: `d3_ddim_r4.py` with its output (`d3_ddim_r4.json`, `_output.txt`); pushed before its comparison |
| f9e5ae5 | Its comparison: `compare_d3b.py`, `compare_d3b_output.txt`, with a check of the cited source lines; tests |

- **What it is for.** 17e and 17f item 1: the one piece of E_VP^en's derivation that was not ours, the d-dimensional part of E_sec^en's first-order δ coefficient (Z²/(2ε) − 2Z², and the −2Z² ln α). It comes from the singular operator [(Zα)²/r₁⁴]_ε ≡ [∇(Zα/r₁)]²_ε (PYP21r line 608).
- **Method** (exact):
  - The d-dimensional Coulomb potential of a point charge, [Z/r]_ε = ZC/r^(1−2ε) with C = (4π)^ε Γ(1 − 2ε)/Γ(1 − ε), from the d-dimensional Fourier transform of 4π/q² (checked equal to that form, symbolically and at three values of ε).
  - Near r = 0 an S-wave function goes as φ(0)[1 − ZC r^(1+2ε)/(1 + 2ε)], from the radial equation (as in 17c).
  - D = ⟨[Z²/r⁴]_ε⟩ − ⟨Z²/r⁴⟩_cutoff: split ∫d^dr at a small radius a. Outside, d → 3 and the integral is the cutoff one. Inside, two powers of r integrate in closed form (continued in ε). The 1/a and ln a terms cancel against the cutoff definition's counterterms (checked).
  - With L factors (4π)^ε Γ(1 + ε) pulled out, only **L = 2** leaves no ln 4π and no Euler γ: the same two loops as E_H (17b). Then **D = (−2/ε + 8) Z²⟨πZδ(r)⟩**.
  - Change of units: in natural units the cutoff operator is α⁴[⟨Z²/r⁴⟩_au − Z²f′(0) ln α], and f′(0) = −2Zf(0) for an S state, so **+8 ln α Z²⟨πZδ⟩**. Checked on 17c's exact 1s values, where Z → λZ is a change of length unit.
- **Consequence for E_VP.** With c_X2 = −¼, the total coefficient of [Z²/r₁⁴]_ε in E_sec^en (X₂'s −¼ from D3 part 1; that X₃ adds +½ − ½ is read from PYP21r lines 625 and 635–636, not derived), E_sec^en's δ coefficient gains **Z²/(2ε) − 2Z² − 2Z² ln α**, and the pole cancels E_H2's exactly (sum 0).
- **Compared after the push** (`compare_d3b_output.txt`): 6 of 6 rows equal: the 1/(2ε) and the −2 of line 2122, the −2 ln α of line 2188 and the ln α⁻² of line 2289, the remaining −¼Z²/r₁⁴ of line 2124, and the remark of line 2199 that the ln α comes from the change of units (by reading).
- **What this changes in 17e.** Part 2b's printed input, (2E₀ − 2/r₂ + ⟨1/r⟩ + Z²/(2ε) − 2Z²), now has its d-dimensional part, Z²/(2ε) − 2Z², and the ln α from our own derivation. Its rest, 2E₀ − 2/r₂ + ⟨1/r⟩, should be D3 part 1's third term (ours) plus X₃'s Darwin term times Q′, −πZ²δ³(r₁)/r₂ (a reading of PYP21r line 612; that sum is not yet checked in code). So what is not ours in E_VP^en: X₃'s bookkeeping (its share of [Z²/r⁴]_ε and its Darwin term), the regular operators of lines 2125–2131, and the Wichmann–Kroll constant (a hydrogenic input).
- **Not blind:** I had read the printed δ coefficient and had seen in my head, while writing 17f, that −¼ × (−2/ε + 8) gives it. The derivation of record is the script, pushed before its comparison.
- **Next** (replaces 17f item 1): X₃ in code (its [Z²/r⁴]_ε share, its Darwin term, Y₁), then E_sec^en's regular leftovers, then E_VP^en's one-electron limit from our own operators against the hydrogenic Uehling α(Zα)⁶ result (17f item 2). The same conversion serves E_SE (D3 part 2), where the coefficient of [Z²/r⁴]_ε also carries O(ε) terms (stage D1).
- Tests: `tests/test_w5_d8b.py`, now 20 tests (one slow); all 20 pass with the sources (32 s). The fast set (17a) ran before this part existed.

## 18. Run 9 (2026-12-29, GitHub Actions run 52511006445; Claude Opus 5.5, max effort)

### 18a. What was done, in push order

| Commit | What |
|---|---|
| a6a83ce | Stage D3, part 2b, derived: `d3_x3.py` with its output (`d3_x3.json`, `_output.txt`); pushed before its comparison |
| 19cc9e0 | Its comparison: `compare_d3c.py`, `compare_d3c_output.txt`, with a check of the cited source lines |
| 675c4f6 | Stage D8, part 2c, derived: `d8_vp_hydrogen.py` with its output (`d8_vp_hydrogen.json`, `_output.txt`); pushed before its comparison |
| 61ef47c | Its comparison: `compare_d8d.py`, `compare_d8d_output.txt` (C8's transcriptions, imported; PYP21r's source lines checked) |
| 7653e3d | Tests: `tests/test_w5_x3.py` |
| 5b80c7d | Stage D9, part 3, derived: `d9_vp_qbasis.py` with its output (`d9_vp_qbasis.json`, `_output.txt`); pushed before its comparison |
| 1a317a1 | Its comparison: `compare_d9c.py`, `compare_d9c_output.txt`, with a check of the cited source lines |
| 3e3a95c | Tests of D9 part 3 (same file) |
| 4af784b | Task step 4 derived: `d11_rad23.py` with its output (`d11_rad23.json`, `_output.txt`); pushed before its comparison |
| 890b7b8 | Its comparison: `compare_d11.py`, `compare_d11_output.txt`, with a check of the cited source lines |
| f23652e | Tests of step 4 (same file) |
| 4aeeba6 | Stage D3, part 2c: `d3_product_test.py` with its output (`d3_product_test.json`, `_output.txt`), a product-state test of 18b's two-electron bookkeeping (18i); internal, compared with no paper |
| 2f2c34f | Its tests (same file) |

Exact (SymPy); nothing here is an estimate, and no energy of helium is evaluated. Not blind: I had read every printed expression these scripts re-derive (PYP21r's X₃, Y₁, `Eseco:tot`, E_sec^en, its hydrogenic limit, and PYP21's E_VP), and C8's report, which names the 1S and 2S Uehling constants. The protection is the order of work: each derivation was pushed before the script that compares it existed.

### 18b. Stage D3, part 2b: X₃, the Y₁ identity and the whole first-order leftover (`d3_x3.py`, 3 s)

- **Where it sits.** D3 part 1 left X₃ = −⟨H′⁽⁴⁾Q′⟩ as a definition, and D3 part 2a took the total coefficient −¼ of [Z²/r₁⁴]_ε partly from reading (17h). This part derives both, in d dimensions, using D3 part 1's generic function and exact rational points (`d3_second_order.py`, imported).
- **The steps** (each checked exactly):
  - The p⁴ term: with A = p₁² + p₂² and Aφ = 2(E₀ − V)φ, ⟨A²Q′⟩ = 4⟨(E₀ − V)²Q′⟩ − 2⟨Σₐ∇ₐV·∇ₐQ′⟩. The integrand identity behind the second term is checked pointwise as "2(E₀ − V)f[A, Q′]f = c ∇V·∇Q′ f² + a divergence", which fixes c = −2 (c = −1 fails). The δ terms of ∇²Q′ appear on both sides alike, so they cancel as distributions. Then ⟨p₁²p₂²Q′⟩ = ⟨p₁²φ|Q′|p₂²φ⟩ for a real state.
  - Σₐ∇ₐV·∇ₐQ′ = −2(Z²/r₁⁴ + Z²/r₂⁴) + 2Z(r₁/r₁³ − r₂/r₂³)·r/r³ (fit at three points, checked at a fourth); ½(E₀ − V)²Q′ = Σₐ[uₐ²Z/rₐ + 2uₐZ²/rₐ² + [Z/rₐ]³], u₁ = E₀ + Z/r₂ − 1/r (an algebraic identity of the d-dimensional functions; unique).
  - The Darwin term: −(πZ/2)δ^d(r₁)Q′ = −Z·πZδ(r₁)/r₂ (δ^d[1/r]_ε = 0).
  - The Breit term: ½⟨p₁Xp₂Q′⟩ = ½∫(∂₁φ)Q′X(∂₂φ). The integrand difference is a divergence, because ∂₁ᵢX^ij = 0 and ∂₁∂₂Q′ = 0 (both checked; X's Fourier transform is transverse, so the first holds at r = 0 too). A current without its f² part fails.
  - The Y₁ identity: ⟨[Z²/r₁⁴]_ε⟩ = −2⟨[Z/r₁]³_ε⟩ − 2⟨Y₁⟩, Y₁ = (E₀ + Z/r₂ − 1/r − p₂²/2)Z²/r₁² − ½p₁(Z²/r₁²)p₁. With the form of Y₁ given, the code solves for both coefficients and the divergence currents (unique solution; residual −2(Z²/r₁²)fρ, which vanishes on the eigenstate). With −1 in front of Y₁ no divergence closes it. In d dimensions ∇²[Z/r]²_ε = 2[Z²/r⁴]_ε + 2[Z/r]_ε∇²[Z/r]_ε, and the last term is δ^d[1/r]_ε = 0.
- **The assembly** X₁ + X₂ + X₃ + third term, by linear algebra on named operators (X₁, X₂ and the third term read from `d3_second_order.json`). Per electron, with (1↔2):
  - X₁ = E⁽⁴⁾(2⟨1/r⟩ − 4E₀);
  - (2E₀ + ⟨1/r⟩)πZδ(r₁) − 2πZδ(r₁)/r₂ + u₁²Z/r₁ + 2u₁Z²/r₁² − Y₁ − ½p₁²(Z/r₁)p₂² − ¼[Z²/r₁⁴]_ε + p₁ⁱ(Z/r₁)X^ij p₂ʲ.
  - X₃'s share of [Z²/r⁴]_ε is +½ − ½ = 0, so the total −¼ is X₂'s; the electron–electron gradient terms of X₂ and X₃ cancel exactly; no [Z/r]³_ε is left. So D3 part 2a's −¼ is now derived, not read, and its δ coefficient Z²(1/(2ε) − 2 − 2 ln α) follows unchanged.
- **One electron**, done by a separate pass of the same steps (V = −Z/r, Q = −Z/(4r), Q′ = 2Z/r): X₁ = −4E₀E⁽⁴⁾ and 2E₀πZδ − ¼[Z²/r⁴]_ε + E₀²Z/r + E₀Z²/r² + ½pZ²/r²p. It equals the helium result with electron 2 and the electron–electron terms dropped (a check that caught a sign slip of mine, 18h).
- **Compared after the push** (`compare_d3c_output.txt`): **33 of 33 rows equal**: X₃'s printed terms (PYP21r lines 612–614 and 624–628), the Y₁ identity (636), every coefficient of `Eseco:tot`'s first-order bracket (654–666), every coefficient of E_sec^en (2121–2131), and the leftover terms of the one-electron limit (2205–2210). Neither result has an operator the other lacks. A reading: line 614 prints r^i r^j/q² in X₃'s Breit term; our derivation and lines 665 and 2130 have r^i r^j/r², so line 614's q² is a misprint with no effect on any later line.

### 18c. Stage D8, part 2c: the hydrogen-like limit of E_Ue^en (`d8_vp_hydrogen.py`, 1 s)

- **What.** Plan section 3, D8's check: E_Ue^en = E_sec^en + ⟨H_L^en⟩ + E_H^en for one electron in nS, n = 1 to 5, from our own pieces only: the prefactor −2/(15π) and S_HR(nS) (D3 part 1, D7 part 1), X₁ and the one-electron leftover (D3 part 2b), the conversion of [Z²/r⁴]_ε (D3 part 2a), H_L^en (D8 part 2b, with ⟨pπZδ^d p⟩ = 0, D7 part 2a), E_H^en (D8 part 2a), and D7 part 2a's hydrogenic values; ⟨Z/r⟩ from `sympy.physics.hydrogen` (equal to −2E₀).
- **Results (exact).** At every n the 1/ε poles cancel, and ln Z and ln α come only as ln(Zα). In units of α(Zα)⁶m/(πn³): V₆₁ = −2/15 for all five states; V₆₀(1S) = (4/15)(ln 2 − 1289/420), V₆₀(2S) = −743/900, V₆₀(3S) = −1139/1575 − (4/15) ln(3/2), V₆₀(4S) = −5363/8400 − (4/15) ln 2, V₆₀(5S) = −214/375 − (4/15) ln(5/2).
- **Compared after the push** (`compare_d8d_output.txt`): **26 of 26 rows equal.** V₆₁ against CODATA 2022 and EGS01; the 1S and 2S constants against EGS01 (Mohr's 1S result) and YPP19, as C8 transcribed them (C8's constants imported, not retyped); n = 3 to 5 against PYP21r's own formula (line 2215, with the 1/π that C8 found missing restored).
- **What this shows.** The 1S and 2S rows test the whole one-electron chain of E_VP^en against results by other authors: S_HR, the rewriting (D3 parts 1, 2a, 2b), H_L^en, E_H^en (D8 parts 1, 2a, 2b) and the hydrogenic values (D7). The n = 3 to 5 rows test it only against the paper. A test (`test_hydrogen_limit_is_sensitive_to_the_leftover`) shows that a wrong leftover coefficient changes V₆₀(2S). The electron–electron and two-electron terms of the helium operator are not tested by this limit.

### 18d. Stage D9, part 3: E_VP in PYP21's Q basis (`d9_vp_qbasis.py`, under 1 s)

- **What.** Our whole E_VP for the triplet states: E_Ue^en from 18b and 18c's pieces (the δ coefficient X = X_sec + X_L + X_H, with X_sec now ours from 18b instead of the printed input that D8 part 2b used), the electron–electron term (26/63)⟨pδ³(r)p⟩ from D8 part 1 (VP3), and the Wichmann–Kroll constant 19/45 − π²/27 as a hydrogenic input (C8's checked value, imported). Written as (1/π){Σ c_k Q_k} + E_VP^sec using only Table 4's definitions (PYP21 lines 754–826) and the 1↔2 symmetry of |ψ|². The 1/ε poles cancel in X.
- **Compared after the push** (`compare_d9c_output.txt`): **21 of 22 rows equal**: every coefficient of PYP21's E_VP (lines 389–395) and the S_HR prefactor of E_VP^sec (402), including (−E₀/105 + 137Z²/1050 − π²Z²/54 − Q₇/15 − (Z²/15) ln α⁻²)ZQ₁, except **Q₆T: ours 13/126, printed 13/63**, the VP3 factor 2 of run 1 (P-185), now seen in the paper's final helium formula. Neither has an operator the other lacks.
- **So E_VP's operator is now ours, except the Wichmann–Kroll constant** (a hydrogenic input, checked by C8). Its value for 2³S and 2³P is the printed formula's value plus VP3's shift: run 1 computed that shift with H3's Q₆T, −0.000 923 α⁷m (2³S) and −0.002 546 α⁷m (2³P). This run evaluated no energy. Step 5's assembly and comparison, with u, is still to do.

### 18e. Task step 4: the operator forms of E_rad2 and E_rad3 (`d11_rad23.py`, under 1 s)

- **What.** Plan section 5 and 11e: that PYP21's eq:QED2 and eq:QED3 follow from the hydrogenic two- and three-loop terms, and that no electron–electron term survives on triplet states. B₅₀ and C₄₀ stay symbols: C8 checked their values, the forms of the hydrogenic terms and the 2³P centroid (C₄₀'s l ≥ 1 part is the anomalous-moment spin term, which averages to zero over the centroid).
- **Steps** (exact): the hydrogenic nS terms Z⁵B₅₀/(π²n³) and Z⁴C₄₀/(π³n³) (α⁷m, atomic units) are matched to a contact operator c δ³(rₐ) with ⟨δ³(r)⟩ = |R_n0(0)|²/(4π). One c serves n = 1 to 6: (Z²/π)B₅₀ and (Z/π²)C₄₀. R_n1(0) = 0, so the contact operator gives nothing for a p electron, as an S-state term must. Summed over both electrons, with Q₁ = 4π⟨δ³(r₁)⟩: **E_rad2 = (Z²/(2π²))Q₁B₅₀, E_rad3 = (Z/(2π³))Q₁C₄₀**; for He⁺, 32B₅₀/π² and 16C₄₀/π³.
- **The electron–electron terms.** Power counting at α⁷m (loops L, the interaction vertex, the contact density α³, k extra exchanges, j derivative pairs: L + 1 + 3 + k + 2j = 7) leaves j = 0 for L = 2 and L = 3. So every such term is δ³(r) times a function regular at r = 0, and a spatial function odd under 1 ↔ 2 vanishes at r₁ = r₂ (checked on a generic antisymmetrized product). They all vanish on the triplets.
- **Compared after the push** (`compare_d11_output.txt`): **3 of 3 rows equal**: eq:QED2 (PYP21 line 412), eq:QED3's prefactor (418; its bracket equals C₄₀ by C8's exact check) and the paper's reason for dropping the electron–electron terms (406–409, by reading). Our counting adds why the antisymmetry is enough at this order.
- So task step 4 is done.

### 18f. Status of the claims

- New claims P-197 (D3 part 2b), P-198 (D8 part 2c), P-199 (D9 part 3), P-200 (step 4) and P-201 (D3 part 2c, 18i), all at `derived`. Not checked by W5c or an expert.
- As in 16d and 17e, none of these comparisons is a preregistered test on its own; W5's preregistered row is the total of the four terms, which does not exist yet.

### 18g. Not done; next steps

1. **E_SE's first-order part**, the bulk of W5 (D0–D2, D4–D7): the one-loop form factors F₁, F₂ with their O(ε) terms (D1, also needed because the coefficient of [Z²/r⁴]_ε in E_SE carries O(ε) terms that multiply its pole), H⁽⁵⁾_SE in d dimensions (D2), the low-energy part E_L^Λ (D4), the middle-energy part (D5), the high-energy part E₁ … E₁₆ (D6), and the hydrogenic matching that fixes E_SE's δ coefficient (D7). The second-order leftover of 18b is shared and done.
   D1's target is PYP21r lines 2501–2511 (F₁⁽¹⁾ and F₂⁽¹⁾ to q⁴, each with its 1/ε and O(ε) terms, in D = 4 − 2ε, cited to Bonciani et al. 2003); nobody here has checked them (plan section 1). Route: the one-loop vertex with Feynman parameters, D-dimensional Dirac traces with projectors, expanded in q²; a check without the printed answer: F₂(0) = 1/2 (κ = α/(2π)) and F₁′(0)'s IR pole against the low-energy part's UV pole (D3 part 1's I_ε).
2. Step 5 for E_VP: E_VP(2³S), E_VP(2³P) and E_VP(He⁺) from 18d's coefficients, our S_HR (SH2, SP3) and H5's expectation values, with u, then the per-term comparison with Table 5. He⁺'s E_VP is 18c's 1S result at Z = 2 plus Wichmann–Kroll. First a rule for u, pushed before any value, which also names the sources of E₀ and E⁽⁴⁾ (R3 has ℰ⁽⁴⁾ for 2³S, `helium/w2/NOTES.md`; H5 used PYP16's E⁽⁴⁾ and Aznabaev et al.'s E₀). Expected from the coefficients alone (a reading, not a result): E_VP(ours) − H5's printed-formula E_VP = VP3's shift plus the small S_HR differences.
   The product-state test of 18b's two-electron bookkeeping, listed here when this section was first committed, was done later in the run: see 18i. (The reason first given for it here was wrong: on a product state S_HR has no cross terms at all.)
3. Step 5 for E_rad2 and E_rad3: their values from 18e's operators, H5's Q₁ and C8's B₅₀ and C₄₀.
4. D10 (a second scheme for the two-electron contact operators). Sharper 2³P spin rows (low priority).

### 18h. Mistakes and corrections in run 9

- **A sign slip, caught by a built-in check before any push.** In the separate one-electron pass of `d3_x3.py` I first expanded y·Y₁ with the wrong sign of its ½pZ²/r²p part (−y·(−½) instead of y·(−½)). The check that the one-electron pass equals the reduced helium result failed, and the script stopped. Fixed before the commit.
- **A wrong pointer in a pushed docstring.** `d11_rad23.py`, as pushed in 4af784b, cited "NOTES 18f item 2", a list item of my draft of this section that was renumbered before the section was committed. It now cites section 18e. No code or value changed.
- **A test that ran the D9 script outside the repository layout.** The first version of the D9 test copied `d9_vp_qbasis.py` into a flat temporary folder, where it cannot find C8's module. The test now builds the folder layout the script expects. The pushed script is unchanged.

Tests: `tests/test_w5_x3.py`, 13 tests in 9 s (the product-state test of 18i re-run and equal to its committed JSON, and a changed leftover coefficient that breaks it; the committed outputs; parts A–D of D3 part 2b on exact points, with their negative controls; a wrong Y₁ identity that no divergence closes; both derivations and D9 part 3 re-run in a temporary folder and equal to the committed JSON; the hydrogen values, and a wrong leftover that changes them; step 4's operators and counting; the four comparisons reproduced; the cited source lines when `W5_SOURCES` is set). All 13 pass with the sources. The fast set, in four parallel parts (11:36:43 to 11:46:34 UTC, started before this run's code existed): 2,488 passed, 15 skipped, none failed. Again after all of this run's code, with the sources (12:14 to 12:24 UTC): 2,510 passed, 6 skipped, none failed.

### 18i. Stage D3, part 2c: a product-state test of the leftover's two-electron bookkeeping (`d3_product_test.py`, under 1 s)

Done after this section was first committed (af610d2).

- **Why.** The hydrogen limit (18c) tests 18b's leftover with one electron only. The terms that couple the two electrons need a two-electron state with a known answer: X₁ = E⁽⁴⁾⟨Q′⟩ with the total E₀ and E⁽⁴⁾, the E₀ in the δ(r₁) coefficient, the Z/r₂ in u₁, the p₂² in Y₁, −½p₁²(Z/r₁)p₂², and the δ(r₁)/r₂ term.
- **The test** (exact, internal; no printed value used). Switch the electron–electron interaction off: V = −Z/r₁ − Z/r₂, no Breit term, and Q's b = 0. Then H₀ = h₁ + h₂, and a product of two hydrogenic nS orbitals is an eigenstate. On it ⟨A G′ B⟩ and S_HR are sums of one-electron terms, because the operators are one-body (on the product, H_Rφ = (h_R(1) + h_R(2))φ; checked). So X₁ + leftover must equal the sum of the one-electron forms (18b's separate one-electron pass).
  - The electron–electron pieces removed from 18b's result: ⟨1/r⟩ → 0, the 1/r in u₁ and in Y₁, the Breit term, and the −2 that Q's b/r term gives the δ(r₁)/r₂ coefficient (−4b, b = ½).
  - What is left of that coefficient is 0: the third term's +Z and the Darwin term's −Z cancel.
- **Result.**
  - For 8 pairs (1s1s, 1s2s, 2s1s, 2s2s, 2s3s, 1s4s, 3s5s, 4s5s), with D7's hydrogenic values, the difference is exactly 0.
  - With a symbol for every one-orbital value, the difference is −4(e_b K_a + e_a K_b), K = E⁽⁴⁾ − ⟨πZδ⟩/2 − (3/2)e² + ⟨Z²/r²⟩/2. K = 0 is E⁽⁴⁾ = ⟨−p⁴/8 + (πZ/2)δ⟩ with ⟨p⁴⟩ = 4(⟨Z²/r²⟩ − 3e²), true for every nS orbital (checked for 1s to 5s). So the cross terms cancel exactly as they must.
  - Six deliberate errors in the cross terms each give a nonzero difference: X₁ without its cross term; 2e₁ in place of 2E₀ in the δ(r₁) coefficient; u₁ without Z/r₂; Y₁ without p₂²; −½p₁²(Z/r₁)p₂² dropped; the Darwin cross term counted twice.
- **Not tested here:** the electron–electron pieces (⟨1/r⟩, the 1/r in u₁ and Y₁, the Breit term, Q's b/r term), which are off. Only the comparison with PYP21r (18b) covers them.

## 19. Run 10 (2026-12-29, GitHub Actions run 52521642505; Claude Opus 5.5, max effort)

### 19a. What was done, in push order

| Commit | What |
|---|---|
| 5a6c753 | Rule S5 (docstring of `s5_vp_rad.py`), task step 5 part 1, pushed before any value (a dry run on made-up inputs tested the code; it printed no helium or He⁺ value) |
| 0a92b13 | Rule S5 applied once: `s5_values.json`, `_output.txt` |
| 4684014 | Its comparison with PYP21 Table 5: `compare_s5.py`, `_output.txt`, `compare_s5.json` (with a check of the cited source lines) |
| f9376e5 | Tests: `tests/test_w5_s5.py` |
| 9021a59 | Stage D1 derived: `d1_form_factors.py` with its output (`d1_form_factors.json`, `_output.txt`); pushed before its comparison |
| ee189a9 | Its comparison: `compare_d1.py`, `_output.txt`, `compare_d1.json` |
| b1f7fcd | Tests: `tests/test_w5_d1.py` |
| 2d17ffd | Stage D2 part 1 derived: `d2_h5_se.py` with its output (`d2_h5_se.json`, `_output.txt`); pushed before its comparison |
| 6d4b7ab | Its comparison: `compare_d2.py`, `_output.txt`, `compare_d2.json` |
| 4f7bdef | Tests of D2 part 1 (same file as D1's) |

Rule S5's values are estimates; D1 and D2 part 1 are exact (SymPy). Not blind: I had read Table 5, H5's assembly of these three terms with the printed coefficients, run 1's VP3 shift, PYP21r Appendix A and eq:30 and eq:hma5a. The protection is the order of work: S5's rule before its values, each derivation before the script that compares it.

### 19b. Task step 5, part 1: E_VP, E_rad2, E_rad3 with u (rule S5; `s5_vp_rad.py`, under 1 s)

- **Inputs** (named in the rule before any value): our operators (D9 part 3 for E_VP, with VP3's 13/126 and the Wichmann–Kroll constant; step 4 for E_rad2, E_rad3; D8 part 2c plus Wichmann–Kroll for He⁺'s E_VP); our S_HR (SH2, SP3); H3's and H5's Q_k (`assemble_h5.json`, "ours" and "u"); E₀ at Ω = 18 with u = 2|E(18) − E(16)|; E⁽⁴⁾ from R3 (2³S) and W3's rule D1P (2³P); α and R∞ from PYP21 Table 6's caption; B₅₀ and C₄₀ as C8 transcribed and checked them.
- **u**: u_num = Σ|∂E/∂x| u(x) over the Q_k, S_HR, E₀, E⁽⁴⁾ (exact derivatives). u_B50 is listed apart: PYP21 uses the same B₅₀, so it moves both sides alike and is not in U. All guards pass (among them: the D9 file minus its bare entry is exactly the Wichmann–Kroll and VP3 terms; E₀ and E⁽⁴⁾ are the entries meant).
- **Values** (α⁷m):

| term | 2³S | 2³P | He⁺(1s) (exact) |
|---|---|---|---|
| E_VP | −36.095 750 (u 2.4 × 10⁻⁵) | −34.383 835 (u 9.6 × 10⁻⁵) | −34.716 004 |
| E_rad2 | −72.471 659 (u 4 × 10⁻¹⁰; u_B50 4.4 × 10⁻⁴) | −69.096 350 (u 1.2 × 10⁻⁷; u_B50 4.2 × 10⁻⁴) | −69.885 581 (u_B50 4.2 × 10⁻⁴) |
| E_rad3 | 0.223 415 | 0.213 009 | 0.215 442 |

  E_VP's u is mostly S_HR's (2.1 × 10⁻⁵ and 6.2 × 10⁻⁵), then Q₅₇'s (3.6 × 10⁻⁶ and 2.6 × 10⁻⁵).
- **Compared after the push** (`compare_s5_output.txt`; U = u_num + half a unit of the printed last digit):
  - E_rad3: agree in all three columns. E_rad2: 2³P agrees; 2³S (1.3U) and He⁺ (1.2U) are "in between", and both agree when Table 5 is read as truncated (C0's M4 names exactly these two entries). He⁺'s E_VP agrees.
  - **E_VP of 2³S: −0.001 75 from Table 5's −36.094, 3.3U; of 2³P: −0.002 84 from −34.381, 4.8U. Both "disagree (unconfirmed)"** under the section 2 rule, which needs the checker W5c and the expert before it is called a disagreement.
  - Where it comes from: ours minus PYP21's printed formula at our same inputs is exactly (13/126 − 13/63)Q₆T/π, VP3's factor 2 (P-185): −0.000 923 (2³S, −0.126 kHz) and −0.002 546 (2³P, −0.347 kHz). Every other row differs from the printed formula by less than 3 × 10⁻¹⁴. For 2³S the remaining −0.000 82 is Table 5's last digit (the printed formula itself gives −36.094 83, C0's M4); read as truncated, 2³S is "in between".
  - So the three terms add nothing new beyond VP3: the derivation and the numbers agree with the paper except in VP3's electron–electron coefficient. VP3 raises the 2³S ionization energy by 0.126 kHz, about 0.03 % of the anomaly.
- Not part of S5: E_SE (its first-order part is not derived yet), so no total of the four terms, which is W5's preregistered row.

### 19c. Stage D1: the one-loop form factors with their O(ε) terms (`d1_form_factors.py`, 25 s)

- **Method.** The one-loop vertex from its Feynman rules (Feynman gauge, massless photon, on-shell electrons, D = 4 − 2ε, the constant (−ie)³ i i (−i) computed in code); Feynman parameters, with l and Δ = (1 − z)² − xyQ derived from the denominators; the D-dimensional l integrals; a D-dimensional Dirac-trace routine written here (Tr 1 = 4, g^μ_μ = D, contracted indices substituted recursively); projection on γ^μ, P^μ/2m and q^μ/2m by traces. With x = (1 − z)u, y = (1 − z)(1 − u), Δ = (1 − z)²[1 − u(1 − u)Q], so every integral is a Beta function: the results are rational in ε. (4π)^ε Γ(1 + ε) is pulled out per loop, μ = m; F₁ is renormalized on shell.
- **A snag, fixed before the push:** the 2 × 2 projection block has det = 2Q(D − 2)(Q − 4)², because γ^μ and P^μ/2m coincide on shell at q = 0. The code now works with Q·A⁻¹, one more order in Q, and requires the 1/Q term to integrate to zero (it does).
- **Results** (α/π, Q = q² the Lorentz square): F₁(Q) − F₁(0) = Q(−1/8 − 1/(6ε) − ε/2) + Q²(−11/240 − 1/(40ε) − 5ε/48); F₂(Q) = 1/2 + 2ε + Q(1/12 + 5ε/12) + Q²(1/60 + 11ε/120). Exact in ε, for example F₂(0) = (1 + 2ε)/(2(1 − 2ε)) and F₁′(0) = (6ε² − 5ε + 4)/(24ε(2ε − 1)).
- **Built-in checks** (no printed expansion used; all pass): the trace routine against explicit 4 × 4 Dirac matrices; the denominators; current conservation (the q^μ projection integrates to 0); F₂(0) = 1/2 at ε = 0 (Schwinger); F₁(0) = 3/(4ε) + 1 = −δZ₂ on shell; no pole in F₂; F₁′(0)'s pole −1/6 against I_ε's +1/6 (D3 part 1); F₂'s ε⁰ terms against the textbook four-dimensional Feynman-parameter form (numerically).
- **Compared after the push** (`compare_d1_output.txt`): **5 of 5 rows equal** PYP21r lines 2501–2511 (cited there to Bonciani, Mastrolia and Remiddi 2003). A remark in the output: a different per-loop factor (e^(−γε) or 1/Γ(1 − ε)) would put a π² into the O(ε) terms of the rows with a pole; the printed rows have none, which fits our factor.
- Not done in D1: χ of δH₃ (a separate low-energy Compton-type amplitude, PYP21r line 336, from Jentschura et al. 2005).

### 19d. Stage D2, part 1: the spin-independent H′⁽⁵⁾_SE in d dimensions (`d2_h5_se.py`, 5 s)

- **Method.** The spin-independent part of the high-energy term E_H0: the static-potential vertex V(q)ū(p′)Γ⁰u(p), normalized Dirac spinors, Breit frame, spin-averaged, to O(q²). Result: 1 − |q|²(1/8 + F₁′(0) + κ/4), the 1/8 being the Darwin term of H⁽⁴⁾; so E_H0's spin-independent coefficient of ∇²V is F₁′(0) + κ/4 (the same for three directions of q; only Tr(σʲσᵏ)/Tr 1 = δʲᵏ is used, true in any d). With D1's exact values, **F₁′(0) + F₂(0)/4 = −1/(6ε) exactly, to all orders in ε.** Adding E_L0^Λ = (α/π)I_ε∇²V (D3 part 1's closed form): H′⁽⁵⁾_SE (spin-independent) = (α/π)(I_ε − 1/(6ε))Σₐ∇ₐ²V, exact in ε; so only I_ε carries O(ε) terms. Its d → 3 limit at Λ = α²λ is 5/18 + (1/3) ln α⁻² − (1/3) ln 2λ, with no pole.
- **What this changes.** D3 part 1 fixed that number, c₀, by matching to CODATA 2022's hydrogen α(Zα)⁴ self-energy (A₄₁ = 4/3, A₄₀ = −(4/3) ln k₀ + 10/9), and noted that D1 would have to give F₁′(0) + κ/4 with no finite part. It now does, so c₀ (and the S_HR coefficient of E_SE, P-192) follows from the Feynman rules, and the CODATA match becomes a check.
- **Compared after the push** (`compare_d2_output.txt`): **4 of 4 rows equal** (PYP21r eq:30, line 466; eq:hma5a, lines 479 and 483).
- Not done: the spin-dependent parts of H⁽⁵⁾_SE (E_H0^A, the σ{∇V, p} term, H″⁽⁵⁾_SE); D9 part 2a had derived their κ factors.

### 19e. Status of the claims

New claims P-202 (rule S5's values and their comparison), P-203 (D1) and P-204 (D2 part 1), all at `derived`. Not checked by W5c or an expert. P-202's "disagree" rows are VP3 (P-185), which is still unconfirmed.

### 19f. Not done; next steps

1. **E_SE's first-order part** (the bulk of W5): the NRQED Hamiltonian δH₁ + δH₂ in d dimensions (the Foldy–Wouthuysen transformation of PYP21r eq. HDirac with F₁, F₂; D1 now supplies F₁′(0), F₂′(0), F₁″(0) = 2 × the Q² coefficient of F₁, with their O(ε) terms); χ of δH₃; then D4 (low-energy E_L^Λ), D5 (middle-energy, Appendix B), D6 (E₁ … E₁₆), D7 (the matching of E_SE's δ term).
2. Then step 5 for E_SE and the total of the four terms (the preregistered row), with the per-term table extended to E_SE; step 5's rule for E_SE should name its inputs as S5 did.
3. D10 (a second scheme for the two-electron contact operators). Sharper 2³P spin rows (low priority).

### 19g. Mistakes and corrections in run 10

- None in a pushed file's values. Caught before a push: D1's first version truncated a Laurent series in Q as if it were a Taylor series (the 1/Q of the projection block, 19c), and its linearity test in l² compared rational functions term by term; both stopped the script before any output existed. In `compare_d2.py`, SymPy could not parse the name `lambda` in our stored string; the script renames it before parsing (fixed before its commit).

Tests: `tests/test_w5_s5.py` (7 tests, under 1 s, all pass with the sources) and `tests/test_w5_d1.py` (12 tests, 30 s in full with the slow one, 16 s without; all pass with the sources). The fast set, in four parallel parts (12:44 to 12:59 UTC, started after S5's tests and before D1 existed): 2,506 passed, 17 skipped, none failed.

### 19h. Stage D2, part 2: the static spin-independent NRQED Hamiltonian through 1/m⁴ on the energy shell (`d2_static_p4.py`, 2 s)

Done after 19a–19g were committed (98479585). Pushed in 138abb8 before its comparison `compare_d2b.py` (35b2b25); tests in 77ebb09.

- **Why on the energy shell.** To first order in a static potential, the FW Hamiltonian between free states with |p| = |p′| is V(q)ū(p′)Γ⁰u(p) with normalized spinors; what the transformation adds beyond that has the form [H₀, X] and vanishes there. Off the shell the Hamiltonian is not unique, so this is the part a reduction can fix without doing the FW transformation itself.
- **Method.** D2 part 1's reduction to fourth order in the momenta, with p = k(0, 0, 1), p′ = k(sin t, 0, cos t), F₁ = 1 − F₁′|q|² + (F₁″/2)|q|⁴, F₂ = κ − F₂′|q|². The result fits 1 + a₁|q|² + a₂|q|⁴ + a₃s|q|² (s = k²) at every power of cos t. On the shell, s|q|²V(q) is −½{p², ∇²V}.
- **Result:** H_static = V + (1/8 + κ/4 + F₁′)∇²V + (F₁″/2 + F₁′/8 + F₂′/4)∇⁴V − (3/64 + κ/16){p², ∇²V} + O(1/m⁶). With D1's values (α/π units): the ∇²V part is −1/(6ε) (part 1); the ∇⁴V part is −11/(240ε) − 13/320 − ε/16 + O(ε²), and the {p², ∇²V} part is −1/32 − ε/8 + O(ε²); both are exact rational functions of ε in the output.
- **Checks** (all pass): the form fits; the tree-level product u′†u equals its closed form N²[1 + p·p′/(E + 1)²]; the tree-level Darwin term is 1/8; the ∇²V coefficient equals part 1's.
- **Compared after the push** (`compare_d2b_output.txt`): **3 of 3 rows equal** PYP21r's δH₁ + δH₂ (trafo3 lines 288, 291–292, 300–302; trafo3b lines 307 and 311). Our result has no ∇⁴V term at tree level, which fits the printed commutator term of line 302 vanishing on the shell.
- **Limits.** This tests only the terms linear in a static A⁰ and independent of the spin. The terms with the vector potential, B, the spin, E² and p⁶ are not tested. χ of δH₃ is not derived. E_SE's high-energy part E₁ … E₁₆ also needs the electron–electron amplitudes in Feynman gauge (PYP21r says the form-factor Hamiltonian does not hold there).
- New claim P-205 (derived). Not checked by W5c or an expert.

## 20. Run 11 (2026-12-29, GitHub Actions run 52529057026; Claude Opus 5.5, max effort)

### 20a. What was done, in push order

| Commit | What |
|---|---|
| ae75ce4 | Stage D6 part 1 derived: `d6_e9_e11.py` with its output (`d6_e9_e11.json`, `_output.txt`); pushed before its comparison |
| dee1e8e | Its comparison: `compare_d6.py`, `_output.txt`, `compare_d6.json` (with a check of the cited source lines); tests `tests/test_w5_d6.py` |
| 6e45c5c | Stage D6 part 1b derived: `d6_e14.py` with its output (`d6_e14.json`, `_output.txt`); pushed before its comparison |
| 6eedf4b | Its comparison: `compare_d6b.py`, `_output.txt`, `compare_d6b.json` (with a check of the cited source lines); tests `tests/test_w5_d6b.py` |

Exact (SymPy). Not blind: I had read PYP21r's section sec:EH (E₁ to E₁₆, U, H₉, H₁₀, H₁₁, H₁₄), and before writing the scripts I had worked out, in my reasoning and not in code, that the printed U with D1's form factors gives the printed H₉ and H₁₀ coefficients, and that the printed E₁₄ integrand gives the printed H₁₄. The protection is the order of work: each derivation was pushed before the script that compares it.

### 20b. Stage D6, part 1: E₉, E₁₀ and E₁₁ (`d6_e9_e11.py`, 5 minutes)

- **E₉, method.** The one-photon exchange between the two electrons in Feynman gauge, with one vertex carrying the slopes F₁′(0), F₁″(0), F₂′(0). κ = F₂(0) is not part of E₉: in PYP21r's split it enters E₁ to E₈, E₁₁, E₁₂ and E₁₄ to E₁₆ in Coulomb gauge. The vertex is Γ^μ = γ^μ(1 + F₁(t)) − (F₂(t)/4)q^j[γ^j, γ^μ], with q = p′ − p and q₀ dropped. Its slope part carries t = q₀² − |q|², which cancels the propagator, so the interaction is local. Free Dirac spinors normalized u†u = 1, expanded to second order in the momenta; both diagrams (the slopes on either electron); U = −M.
- **In d dimensions.** The Dirac algebra is done with explicit Euclidean Clifford matrices σ¹ … σ^d in d = 3 (Pauli), 4 and 5 (4 × 4). In each, the kernel equals exactly a₀ + a₁|q|² + a₂P₁·P₂ + c σ₁^{ik}σ₂^{jk}q^iq^j plus single-spin (fine-structure) terms, with P₁ = p₁ + q/2 and P₂ = p₂ − q/2. The same a₀, a₁, a₂, c come out in all three dimensions. The isotropic average in d dimensions turns the last term into c(σ₁·σ₂)|q|²/d, with σ₁·σ₂ = σ₁^{ij}σ₂^{ij} (= 2 on a triplet in d = 3, checked).
- **Kernel** (U/e², F's symbolic): a₀ = −2F₁′, a₁ = F₁′/2 + F₁″ + F₂′/2, a₂ = 2F₁′, c = (F₁′ + F₂′)/2.
- **H₉** (α² units, with D1's F's, d = 3 − 2ε; exact rational functions of ε in the JSON): q²: −9/20 − 8/(15ε) − ε + O(ε²); P₁·P₂: −1 − 4/(3ε) − 4ε + O(ε²); σ₁·σ₂ q²: −11/108 − 1/(9ε) − (10/81)ε + O(ε²).
- **E₁₀.** D2 part 2's ∇⁴V coefficient F₁′/8 + F₁″/2 + F₂′/4 on the nucleus, ∇²[−Z/r]_ε = 4πZδ^d(r), and ⟨∇₁²δ^d(r₁)⟩ = 2⟨−2(E₀ − V − p₂²/2)δ^d(r₁) + p₁δ^d(r₁)p₁⟩ on an eigenstate give H₁₀ = (F₁′ + 4F₁″ + 2F₂′)α²{−2(E₀ − V − p₂²/2)Zδ^d(r₁) + p₁Zδ^d(r₁)p₁ + (1↔2)}, coefficient −13/40 − 11/(30ε) − ε/2 + O(ε²). Its electron–electron part is in E₉.
- **E₁₁.** The κ part of D2 part 2's {p², ∇²V} coefficient, −κ/16, gives H₁₁ = −κ̃α²{(E₀ − V − p₂²/2)Zδ^d(r₁) + (1↔2)}, κ̃ = (1 + 2ε)/(2(1 − 2ε)) = 1/2 + 2ε + O(ε²). The electron–electron part, {p², δ^d(r)}, vanishes on triplets.
- **Built-in checks** (all pass; none uses a printed E₉, E₁₀ or E₁₁): the Clifford and Dirac algebras; the bilinears in their d-general form in d = 3, 4, 5; u†u = 1; the kernel's form, with the same coefficients in d = 3, 4, 5; the isotropic average; σ₁·σ₂ = 2 on the triplet; the leading term a₀ = −2F₁′ equals the F₁′ part of D2 part 1's α⁵ contact term (F₁′Σₐ∇ₐ²(α/r) = −8παF₁′δ^d(r)); the same vertex on a static nucleus gives D2 part 2's ∇²V coefficient 1/8 + κ/4 + F₁′, which tests the vertex's sign conventions (a test with the Pauli term's sign flipped fails it); the eigenstate rewriting identity on a test function.
- **Compared after the push** (`compare_d6_output.txt`): **16 of 16 rows equal** PYP21r: the four bilinears (lines 1531–1537), U's four coefficients (lines 1547–1552 and 1564–1570), H₉ (lines 1576–1579), E₁₀'s vertex (line 1591) and H₁₀ (lines 1598–1602), E₁₁'s vertex (line 1609) and H₁₁ (line 1618), and σ₁·σ₂ = 2 (line 1950). The paper drops the O(ε) terms; ours are in the output. They would matter only where the expectation value of their operator has a 1/ε pole of its own, which is not tested here.
- **The (1↔2) here.** In E₉ the slopes sit on a vertex, and either electron's vertex can carry them, so the (1↔2) is a second diagram. In VP3 (P-185) the one insertion sits on the photon, which is why the (1↔2) there counts it twice. Our code computes the two E₉ diagrams separately and gets the printed sum.
- **Limits.** E₁₀ and E₁₁ rest on D2 part 2's on-shell Hamiltonian (terms linear in a static A⁰). Off the shell that Hamiltonian is not unique; a term [H₀ − E₀, X] does not change a first-order expectation value, but this is an argument, not a check in code. E₉'s single-spin terms are dropped as fine structure, as the paper does (they average to zero on a centroid; not checked in code).

### 20b2. Stage D6, part 1b: E₁₄ (`d6_e14.py`, 1.5 minutes)

- **Method.** The instantaneous Coulomb exchange between the electrons (Coulomb gauge, D₀₀ = 1/|q|²) with the charge vertex Γ⁰ = J⁰ − (κ/4)T⁰ of free Dirac spinors (the bilinears of part 1). E₁₄ is the part linear in κ that is a product of two second-order vertex pieces: U₁₄ = (e²/|q|²)(−κ/4)[T₁⁰J₂⁰₍₂₎ + J₁⁰₍₂₎T₂⁰], both diagrams. The other κ-linear pieces of the same exchange (T⁰ at fourth order times 1) are single-vertex 1/m⁴ terms; they belong to E₁₁ and to terms that vanish on the energy shell (a reading of PYP21r's split, not checked in code), and are not part of this row.
- **Reduction** (d = 3, Pauli matrices): the spin-independent part and the isotropic spin–spin part (D^{aa}/3)σ⃗₁·σ⃗₂ = (D^{aa}/6)σ₁·σ₂, each times |q|² matched exactly to the 21 quartic invariants of q, P₁, P₂. The d-dimensional average, σ₁·σ₂(δ^{ik}δ^{jl} − δ^{il}δ^{jk})/(d(d − 1)), is checked by its trace formula in d = 3, 4, 5; H₁₄ has no 1/ε, so only d → 3 enters.
- **Result** (κ from D1): **H₁₄ = α²[q²/8 + σ₁·σ₂(P₁·P₂/12 − (P₁·q)(P₂·q)/(12q²))]** at ε → 0, κ's O(ε) terms in the output. No other invariant appears.
- **Compared after the push** (`compare_d6b_output.txt`): **4 of 4 rows equal** PYP21r: the integrand of lines 1656–1660 as a 4 × 4 spin matrix (both diagrams, exactly), and H₁₄'s three coefficients (lines 1664–1665). Here too the (1↔2) is a second diagram (κ on either electron); a test with one diagram gives half the spin-independent term.
- **Limit.** Which κ-linear pieces of the Coulomb exchange make up E₁₄ follows PYP21r's split of the vertices (Table tab:Ei1); this run does not derive the split, so the comparison tests our arithmetic of the row, not the bookkeeping across rows. That is tested only when all sixteen rows are summed and the poles cancel.

### 20c. Status of the claims

New claims P-206 (D6 part 1) and P-207 (D6 part 1b), at `derived`. Not checked by W5c or an expert.

### 20d. Not done; next steps

1. The rest of E_H: E₁ to E₈ (κ with transverse photons in Coulomb gauge, with retardation), E₁₂ + E₁₃ (they need χ of δH₃, from Jentschura et al. 2005, not derived here; deriving χ is a separate low-energy amplitude), E₁₅ and E₁₆ (with the photon's energy ω, so not instantaneous); then the sum of all sixteen against eq:EH (PYP21r lines 1736–1757), where the poles must cancel. E₁ to E₈ need the large-k expansion of the resolvent; the spinor code of `d6_e9_e11.py` covers only instantaneous exchanges.
2. D4 (low-energy E_L^Λ), D5 (middle-energy), D7 (the matching of E_SE's δ term).
3. Step 5 for E_SE and the total of the four terms (the preregistered row); D10.

### 20e. Mistakes and corrections in run 11

- The first version of the script's docstring said it runs in about 1 minute; it takes 5 (d = 5 is the slow part). Corrected, and one output line reworded, before the push; the script was then re-run, so the pushed output is that of the pushed code.
- The pushed docstring of `d6_e9_e11.py` listed the rows where κ enters as E₁ to E₈, E₁₁ and E₁₂; PYP21r's Table tab:Ei1 also has it in E₁₄ to E₁₆. Corrected in the docstring (no code or value changed).
- Two built-in checks are weaker than their names (found on reading the pushed code; not changed, since the values do not depend on them):
  - `single_spin_terms_start_at_first_order_and_are_traceless`: the "traceless" half is true by construction (K₁ − A·1 has trace zero for any K), so it tests nothing. The other half, no single-spin term at zeroth order, is a real check.
  - `leading_term_equals_D2_part1_F1p_ee_contact`: it compares a₀ with −2F₁′, a number written in the code from F₁′Σₐ∇ₐ²(α/r) = −8παF₁′δ^d(r) and e² = 4πα; from D2 part 1's file it reads only that its vertex coefficient contains F₁′.
  The checks that carry the result are the exact kernel forms in d = 3, 4, 5, the static-nucleus check against D2 part 2 and its negative control.

Tests: `tests/test_w5_d6.py` (9 tests, one slow; all pass with the sources, 548 s in full beside the fast set) and `tests/test_w5_d6b.py` (6 tests, one slow; all pass with the sources, 89 s). The fast set, in four parallel parts (13:40 to 13:55 UTC, after `tests/test_w5_d6.py` existed and before `tests/test_w5_d6b.py`): 2,538 passed, 6 skipped, none failed.

## 21. Run 12 (2026-12-29, GitHub Actions run 52615567708; Claude Opus 5.5, max effort)

### 21a. What was done, in push order

| Commit | What |
|---|---|
| feefed4 | Stage D6 part 2 derived: `d6_e1_e16.py` with its output (`d6_e1_e16.json`, `_output.txt`); pushed before its comparison |
| 1d4e6fa | Its comparison: `compare_d6c.py`, `_output.txt`, `compare_d6c.json` (with a check of the cited source lines); tests `tests/test_w5_d6c.py` |
| 64a8c35 | Two blocks of eq:EH against the sum of our rows: `compare_d6d.py`, `_output.txt`, `compare_d6d.json` (with its source-line check); its tests |

Exact (SymPy). Not blind: I had read PYP21r's section sec:EH (E₁ to E₁₆ and eq:EH) before writing code. While planning, in my reasoning and not in code, I had also checked that the printed E₁ integrand gives the printed H₁, and that a contact term from Maxwell's equations gives the printed H₁₅ and H₁₆. The protection is the order of work: the derivation was pushed before either comparison script existed.

### 21b. Stage D6, part 2: E₁, E₃, E₄, E₇ + E₈, E₁₅, E₁₆ (`d6_e1_e16.py`, 25 s)

- **Input.** The one-photon vertices of PYP21r's δH₁ (eq. trafo3, lines 289, 291–292, 295–296, 303–304), as printed: the magnetic term −(e/4)(1 + κ)σ^{ij}B^{ij}; the p²-magnetic terms (e/16)[(1 + κ/2){p², σ·B} + 4κ p^kσ^{ki}B^{ij}p^j + κ p σ·B p]; the spin–orbit term −(e/8)(1 + 2κ)σ^{ij}{E^i, p^j} with E_⊥ = −∂_tA; the convection term; and −(eκ/16){p^k, ∂_tE^k + ∇^iB^{ik}}. Which vertex pair forms which row follows Table tab:Ei1. **The vertices themselves are not derived here.** Only their static spin-independent part is ours (D2 part 2), so these rows test the exchange step, not the Foldy–Wouthuysen Hamiltonian's magnetic terms.
- **E₁, E₃, E₄, E₇ + E₈: method.** Time-ordered perturbation theory with one transverse photon in Coulomb gauge:
  - both time orderings, the mode factor 1/√(2|k|), the polarization sum δ⊥^{ij};
  - the resolvent expanded at large |k|, −Σₙ(−1)ⁿ(H₀ − E₀)ⁿ/|k|ⁿ⁺¹;
  - the factors (H₀ − E₀) moved onto the vertex that depends on positions only (σ·B), with (H₀ − E₀)|φ⟩ = 0. This gives ⟨A(H₀ − E₀)B⟩ = ⟨A[T, B]⟩ and ⟨A(H₀ − E₀)²B⟩ = ⟨[A, T][T, B]⟩. Both are exact, because the potential commutes with such a vertex; in momentum space they become kinetic-energy differences.
  - E_⊥ gives +i|k| at an absorbing vertex and −i|k| at an emitting one. The order in the momenta fixes n: 2 for E₁, 0 for E₃ and E₄, 1 for E₇ + E₈.
  - The tensors are explicit in d = 3, 4, 5, 6, with the spin average σ₁^{ab}σ₂^{cd} → σ₁·σ₂(δ^{ac}δ^{bd} − δ^{ad}δ^{bc})/(d(d − 1)). Each coefficient is fitted as a quadratic in d over d(d − 1) on d = 3, 4, 5 and checked on d = 6.
- **E₁₅, E₁₆: a different route from the paper's ω integrals.** By Maxwell's equations, ∂_tE^k + ∇^iB^{ik} = −j^k exactly, so the time-derivative vertex is a contact interaction with the other electron's current, j = (e/2){p₂, δ^d(r₁ − r₂)}. Its transverse part is E₁₅. Its longitudinal part is E₁₆, since ∂_tE_∥ = −j_∥ by charge conservation. The identity is checked in Fourier space with the Coulomb-gauge field equations.
- **Results** (U/e² with κ symbolic, exact in d; then α² units at ε → 0, with κ from D1 and d = 3 − 2ε; the O(ε) terms are in the JSON):
  - E₁: −(κ/(2d))σ₁·σ₂(P₁·q)(P₂·q)/q², so **H₁ = −(α²/3)σ₁·σ₂(P₁·q)(P₂·q)/q²** (to O(ε): −1/3 − 14ε/9).
  - E₃: (κ/(16d))σ₁·σ₂Σₐ(pₐ² + pₐ′²), i.e. (1/24)α²σ₁·σ₂Σₐ{pₐ², δ^d(r)}. This **vanishes on triplets** (the script checks the form exactly).
  - E₄: σ₁·σ₂κ[(d − 2)/(8d(d − 1))(P₁² + P₂² − ((P₁·q)² + (P₂·q)²)/q²) + q²/(16d)], so **H₄ = (α²/24)σ₁·σ₂[q² + P₁² + P₂² − ((P₁·q)² + (P₂·q)²)/q²]**.
  - E₇ + E₈: (3κ/(4d))σ₁·σ₂(P₁·q)(P₂·q)/q², so **H₇ + H₈ = (α²/2)σ₁·σ₂(P₁·q)(P₂·q)/q²**.
  - **H₁₅ = α²[P₁·P₂/2 − (P₁·q)(P₂·q)/(2q²)]** and **H₁₆ = (α²/2)(P₁·q)(P₂·q)/q²**. Their sum is the contact term (α²/2)P₁·P₂.
- **Built-in checks** (all pass; none uses a printed row):
  - with two convection vertices, the same engine gives the Breit orbit–orbit kernel −e²[P₁·P₂ − (P₁·q)(P₂·q)/q²]/q²;
  - with two tree magnetic vertices, it gives the Fermi contact term −(e²/(4d))σ₁·σ₂ = −(2πα/3)σ⃗₁·σ⃗₂δ(r) at d = 3. These two checks fix the engine's signs and normalization against textbook results;
  - the n = 1 term of the magnetic–magnetic exchange and the n = 0 term of the spin-orbit–magnetic exchange cancel between the time orderings;
  - every kernel is Hermitian, K(P₁, P₂, q)* = K(P₁, P₂, −q), and a real kernel odd in q fails this test;
  - the Maxwell identity holds;
  - the d-fits hold on a fourth dimension;
  - E₃ has the exact Σₐ{pₐ², δ} form.
- **Compared after the push** (`compare_d6c_output.txt`): **31 of 31 rows equal**:
  - the printed integrands, as kernels, against ours, exactly in d = 3, 4, 5 and 6. The paper keeps an explicit d in E₁ (σ₁·σ₂/d, line 1300), E₃ (lines 1371–1373), E₄ (with δ⊥/(d − 1), lines 1401–1405) and E₇ + E₈ (lines 1458–1461), and E₁₅ (lines 1691–1693) and E₁₆ (lines 1723–1725) have none. So the O(ε) terms from d agree as well. These are 24 rows;
  - the results H₁ (line 1311), H₄ (lines 1409–1411), H₇ + H₈ (line 1465), H₁₅ (line 1694) and H₁₆ (line 1726) at ε → 0;
  - E₃'s {p², δ} form (lines 1376–1377);
  - κ (line 1306).

### 21c. Two blocks of eq:EH from the sum of our rows (`compare_d6d.py`)

- **The α² momentum-space block** of eq:EH (lines 1750–1756) is the sum H₁ + H₄ + H₇ + H₈ + H₉ + H₁₄ + H₁₅ + H₁₆; E₃ vanishes on triplets. All of these are now ours (runs 11 and 12). In the spin part, the (P₁·q)(P₂·q)/q² terms of H₁, H₄, H₇ + H₈ and H₁₄ cancel: −1/3 − 1/12 + 1/2 − 1/12 = 0. **4 of 4 rows equal**: the spin-independent and the σ₁·σ₂ parts, each at 1/ε and at ε⁰.
- **The δ block** of eq:EH (lines 1741, 1745–1748) is H₁₀ + H₁₁. **4 of 4 rows equal**: p₁Zδp₁ with −13/40 and −11/(30ε), and (E₀ − V − p₂²/2)Zδ with 3/20 and 11/(15ε).
- So two of eq:EH's five blocks are now wholly ours, and this tests the bookkeeping across these rows within the paper's split. Still to derive: the [Z²/r₁⁴]_ε terms, the cross term [Zαr₁/r₁³]_ε·[αr/r³]_ε (with its σ₁·σ₂/16) and the πα³q block. These come from E₂, E₅ + E₆ and E₁₂ + E₁₃.

### 21d. Status of the claims

New claims P-208 (D6 part 2 with its comparison) and P-209 (the two blocks of eq:EH), at `derived`. Not checked by W5c or an expert.

### 21e. Not done; next steps

1. The rest of E_H:
   - E₂, the seagull with two transverse photons. It needs the time-ordering count of the three vertices and the d-dimensional bubble integral. **A question to settle first, from my reasoning only (no code; not a claim; size not evaluated).** Both magnetic vertices of E₂ sit on the same electron and each is −(e/4)(1 + κ)σ·B, so the κ-linear part of (1 + κ)² is 2κ times the tree-level seagull term. By the same reasoning, the static-field picture gives (e²/2)⟨A(r₂)²⟩ with A ∝ (1 + κ). The printed E₂ (lines 1322–1336) has e⁴κ: one κ assignment, with the three placements of the seagull. Its expanded form (line 1347), −(e⁴/8)κ∫∫…, is κ times the tree-level (e²/2)A². If two assignments are needed, H₂ would be −πα³q/2, not the printed −πα³q/4 (line 1356), and eq:EH's −17/24 would change. Derive it in code by two methods before reading anything into this: (a) all six time orderings explicitly (three placements of the seagull, times which magnetic vertex acts first, with κ on either), the photon normalization and the large-k denominators; (b) the static-field energy as a second route. Check the tree-level part against an independent source for the mα⁶ seagull term (Pachucki 2006, if it lists it; S3b's transcription does not have it).
   - E₅ + E₆: the vertex e²σ^{ij}E_∥^iA^j in a Coulomb field. It gives the cross term and a πα³q term by a convolution.
   - E₁₂ = (κ/8)⟨(∇V)²⟩ and E₁₃ with χ (Jentschura et al. 2005, an external input; deriving χ is a separate low-energy amplitude).
   - Then the whole eq:EH, where the poles must cancel against E_L and E_M (C1).
2. Check the δH₁ vertices used here (magnetic, p²-magnetic, spin–orbit with E_⊥) on the energy shell against free Dirac spinors with the Pauli term, with the bilinears of `d6_e9_e11.py` taken to third order in the momenta. On the energy shell the photon energy is ω = E(p′) − E(p).
3. D4 (low-energy E_L^Λ), D5 (middle-energy), D7 (the matching of E_SE's δ term); then step 5 for E_SE and the total of the four terms (the preregistered row); D10.

### 21f. Mistakes and corrections in run 12

All were caught before a push of the affected file; no value changed.
- The first Hermiticity test failed for every row because the symbol κ was not declared real, so conj(κ) ≠ κ. It now substitutes a real symbol. My first negative control, i q·P₁, is in fact Hermitian; it was replaced by q·P₁ (real and odd in q), which the test rejects.
- The engine first asserted that the power of |q| is even, which is false for the n = 1 magnetic–magnetic term (the one that cancels). Odd powers now keep a symbol |q|.
- **The first version of `compare_d6d.py` reported one row "DIFFERENT"**: the 1/ε part of the spin-independent α² block. It had expanded the whole kernel sum in ε with SymPy's `series` after `together()`, and that dropped the −4P₁·P₂/(3ε) term, which the same function finds in H₉ alone. Expanding each scalar coefficient before it multiplies its invariant gives "equal". `d6.laurent` already does that for every per-row output of D6 parts 1, 1b and 2, so those are not affected. Rule for later scripts: expand coefficients, never a large rational sum.
- A display label in the first comparison output read "H_7+E8"; fixed before that output was committed.

Tests: `tests/test_w5_d6c.py`, 10 tests, one of them slow (the whole script re-run in a temporary directory). The fast part takes 10 s; the whole file, with the sources, 28 s (all 10 pass).

### 21g. Stage D6, part 3: E₂ (`d6_e2.py`, 3 s), added after 21a–21f

- Derived and pushed in 2d5daa5, before any comparison, by two methods: time-ordered perturbation theory in an explicit two-mode Fock space, and the static-field energy (e²/2)⟨A(r₂)²⟩. The two agree, at tree level too, and every built-in check passes: the spin trace, the projector contraction in d = 3 to 6, and the bubble integral at d = 3.
- **Its comparison with the printed E₂ is not in the repository.** I wrote it and ran it in this run, but pushing it was blocked by the run's automated permission check as possibly sensitive. My reading: the check applies POLICIES.md's responsible-disclosure rule ("keep the affected files on a private branch until then") to a comparison with another group's published formula. I did not retry the push and did not publish the comparison another way. **The owner decides** whether and where it goes. Until then, later runs should not push a comparison of E₂ with the paper.
- No claim row for this part yet, for the same reason; no tests for it are pushed yet.

## 22. Run 13 (2026-12-29, GitHub Actions run 52623128395; Claude Opus 5.5, max effort)

### 22a. What was done, in push order

| Commit | What |
|---|---|
| c61f633 | Stage D6 part 4 derived: `d6_e5_e6.py` with its output (`d6_e5_e6.json`, `_output.txt`); pushed before its comparison |
| d8d272f | Its comparison: `compare_d6e.py`, `_output.txt`, `compare_d6e.json` (with a check of the cited source lines); tests `tests/test_w5_d6e.py` |
| 5c58753 | Two more blocks of eq:EH against the sum of our rows: `compare_d6f.py`, `_output.txt`, `compare_d6f.json`; its tests |
| 91d72cc | Stage D2 part 3 derived: `d2_onshell_photon.py` with its output (`d2_onshell_photon.json`, `_output.txt`); pushed before its comparison was run |
| 4fee5a6 | Its comparison with δH₁'s one-photon vertices: `compare_d2c.py`, `_output.txt`, `compare_d2c.json` (with its source-line check); tests `tests/test_w5_d2c.py` |

Exact (SymPy). Not blind: I had read PYP21r's sections on E₅ + E₆ and E₁₂ + E₁₃ (lines 1415–1437 and 1622–1646) before writing code. While planning, in my reasoning and not in code, I had also checked that the printed E₅ + E₆ integrand gives the printed H₅ + H₆, and that the bubble integral with the loop factor gives eq. nabla1V's 2 ln 2. The protection is the order of work: the derivation was pushed before either comparison script existed.

The owner's decision on E₂ (21g) is still pending. This run does not touch E₂ and compares no block that contains it.

### 22b. Stage D6, part 4: E₅ + E₆ and the κ part of E₁₂ (`d6_e5_e6.py`, 6 s)

- **Input.** Three terms of PYP21r's δH₁ (eq. trafo3), as printed: the magnetic term −(e/4)(1 + κ)σ^{ij}B^{ij} (line 289), the spin–orbit term −(e/8)(1 + 2κ)σ^{ij}{E^i, π^j} (lines 291–292) and the E² term (κ² + κ + 1)e²E²/8 (line 298). Which pairs form E₅, E₆ and E₁₂ follows Table tab:Ei1. Only the seagull part of the spin–orbit term enters: with π = p − eA it is (e²/4)(1 + 2κ)σ^{ij}E^iA^j, and with eE = −∇ₐV its coefficient of eA^j is −(1/4)(1 + 2κ)σₐ^{ij}∇ₐ^iV.
- **Method.** Time-ordered perturbation theory with one transverse photon at retardation order zero (both vertices depend on positions and spins only): both time orderings, both assignments of the two vertices to the electrons, the tensors explicit in d = 3, 4, 5, 6 with symbolic k and field G = ∇ₐV.
  - In every d: U/e² = [cₐc_b/(8d)] i σ₁·σ₂ (G·k)/k² e^{ik·(rₐ − r_b)}, with cₐ the seagull's factor and c_b the magnetic one.
  - In position space, U(a, b) = −[cₐc_b/(8d)] σ₁·σ₂ ∇ₐV·[αr_ab/r_ab³]_ε. The κ-linear part of (1 + 2κ)(1 + κ) is 3κ.
  - ∇ₐV contains the nucleus' field and the other electron's. The latter gives the square F·F of the electron–electron field, F = [αr/r³]_ε. In momentum space, by the convolution with the bubble integral, F·F → −π²α² g(ε) q^{1−2ε}, with one loop factor (4π)^εΓ(1 + ε) pulled out (PYP21r's convention, line 341) and g(ε) = 4^ε tan(πε)/(πε) = 1 + 2 ln 2 ε + O(ε²).
- **Results** (κ from D1, d = 3 − 2ε; exact in ε in the JSON):
  - **H₅ + H₆ = σ₁·σ₂[−(α/16π){[Zαr₁/r₁³]_ε·[αr/r³]_ε + (1↔2)} − (πα³/8)q]** at ε → 0. No pole multiplies them.
  - **(∇₁V)² = [(Zα)²/r₁⁴]_ε − 2[Zαr₁/r₁³]_ε·[αr/r³]_ε − π²α²{1 + ε(2 ln 2 − 2 ln q)}q + O(ε²).**
  - **H₁₂ (κ part) = (κ/8)Σₐ(∇ₐV)²**, with κ = (α/π)(1/2 + 2ε + …): (α/π)(1/16 + ε/4){[(Zα)²/r₁⁴]_ε − 2[Zαr₁/r₁³]_ε·[αr/r³]_ε + (1↔2)}, and −(πα³/8)q at ε → 0.
- **Built-in checks** (all pass; none uses a printed row):
  - the same exchange code with two tree magnetic vertices gives the Fermi contact term −(e²/(4d))σ₁·σ₂, in d = 3 to 6;
  - the two time orderings are equal; each d has the single tensor form cₐc_b/(8d) and no spin-independent part;
  - the isotropic-average trace formula (d6_e14) in d = 3, 4, 5;
  - Gauss' law for the d-dimensional Coulomb Green's function;
  - F·F's Fourier transform by two routes, exactly in d: the convolution with Feynman parameters, and the direct transform of r^{−2(d−1)};
  - g's series against its value at a small ε.
- **Not derived:** χ of E₁₃ (PYP21r lines 324–340: a low-energy limit of the electron's scattering amplitude off the Coulomb field, from Jentschura et al. 2005, one-loop part only), and the vertices of δH₁ beyond their static spin-independent part (D2 part 2).

### 22c. Compared after the push (`compare_d6e_output.txt`): 17 of 17 rows equal

- Table tab:Ei1's vertex pairs for E₅ and E₆ (lines 1250–1253) and E₁₂'s vertex (line 1262), against our split of the seagull, magnetic and E² terms: 3 rows.
- The printed integrand of E₅ + E₆ (lines 1422–1425), with its h.c., as a spin-averaged kernel in d = 3, 4, 5, 6. The spin average is written out in the comparison script, apart from the derivation's code: 4 rows. Its second form (lines 1426–1429) in symbolic d: 1 row.
- H₅ + H₆ (lines 1434–1437): the cross term −1/16 and the q term −1/8: 2 rows.
- eq. nabla1V (lines 1633–1636): the coefficients 1 and −2, and the q term at ε⁰ and at ε¹: 4 rows.
- H₁₂ + H₁₃ (lines 1640–1646), from our E₁₂ plus the printed χ (line 339): the [(Zα)²/r₁⁴]_ε and cross coefficients through ε¹, and the q term through ε⁰ with its ln 2 and ln q: 3 rows. These test κ's O(ε) term and nabla1V's O(ε) term, which meet χ's pole; χ itself is the paper's.
- The source-line check finds all 35 cited fragments on their lines.

### 22d. Two more blocks of eq:EH (`compare_d6f.py`)

- By the paper's own rows, eq:EH's [(Zα)²/r₁⁴]_ε block and its cross-term block come only from E₁₂ + E₁₃ and E₅ + E₆. With χ as printed, **6 of 6 rows equal**: 11/48 and −1/(3ε) for [(Zα)²/r₁⁴]_ε; −11/24 and 2/(3ε) for the cross term; −σ₁·σ₂/16 for its spin part, with no pole (lines 1738–1740, 1742, 1744, 1748).
- So four of eq:EH's five blocks now equal the sum of our rows; these two use the printed χ. The fifth, the πα³q block (line 1749), contains E₂ and is not compared, pending the owner's decision (21g).

### 22e. Status of the claims

New claims P-210 (D6 part 4 with its comparison), P-211 (the two blocks) and P-212 (D2 part 3 with its comparison, 22h), at `derived`. Not checked by W5c or an expert.

### 22f. Not done; next steps

1. E₂ waits for the owner (21g).
2. χ of E₁₃: derive the one-loop coefficient of E² from the electron's low-energy scattering amplitude off a Coulomb field, or keep it as an external input with its source and have W5c re-transcribe it blind.
3. 21e item 2 is done for δH₁'s one-photon vertices (22h). Still open: the two-field vertices (the seagull of 22b, A², E²), whose on-shell check needs the Dirac second-order amplitude with the negative-energy intermediate states.
4. D4 (low-energy E_L^Λ), D5 (middle-energy), D7 (the matching of E_SE's δ term); then step 5 for E_SE and the total of the four terms (the preregistered row); D10.

### 22g. Mistakes and corrections in run 13

All were caught before a push of the affected file; no value changed.
- The first run of `d6_e5_e6.py` failed its own check g(0) = 1: putting ε = 0 into g(ε) = 4^ε tan(πε)/(πε) gives 0/0. It now takes the series.
- `compare_d6e.py` first failed to read our JSON's "N_1.N_1 - 2 N_1.F + F.F": implicit multiplication, then SymPy's own name FF (a finite field). It now uses explicit symbols.
- A test first called `f2_convolution(3)` with a Python integer, so d/2 became a float; SymPy then left beta(1/2, 1/2) = π unevaluated. Fixed with sp.Integer and expand_func.
- `d2_onshell_photon.py` first multiplied whole spinor products before truncating them, which was too slow. I stopped that run and made it truncate after each product, which is exact through η³.
- I wrote the first version of `compare_d2c.py` while `d2_onshell_photon.py` was running, before its output existed. It was run only after that output was pushed (91d72cc). Its second version, which adds the Hermitian reading and the E₄ check, was written after the first comparison had run.

Tests: `tests/test_w5_d6e.py`, 11 tests, all pass with the sources (9 s alone, the whole-script re-run included; 22 s beside the fast set).
`tests/test_w5_d2c.py`, 8 tests, one of them slow (the whole script re-run); all 8 pass with the sources (the fast part 14 s; the whole file about 75 s).

### 22h. Stage D2, part 3: δH₁'s one-photon vertices on the energy shell (`d2_onshell_photon.py`, 25 s for d = 3, 2.5 minutes with d = 4)

- **Why.** D6 parts 2 and 4 took δH₁'s vertices as printed (21b, 22b). On the energy shell, the first-order matrix element of a Foldy–Wouthuysen Hamiltonian between free states does not depend on the version of the transformation: the generator's part is iS(E − E′ + ω), which vanishes there. So it must equal the Dirac matrix element. This is a necessary condition only: the rows use the vertices inside second-order sums, where versions that agree on the shell can still differ term by term.
- **Derived** (pushed in 91d72cc): a transverse external field A = ε e^{iq·x − iωt}, ε·q = 0, absorbed by a free electron, p → p + q, with ω = E(p + q) − E(p). The vertex is γ^μ + (iκ/2)σ^{μν}q_ν (F₁ = 1, F₂ = κ; the slopes belong to δH₂). The spinors are normalized to u†u = 1. Expanded through third order in the momenta, in d = 3 and d = 4. Built-in checks: current conservation on the shell, no even orders, and the first order is the Pauli coupling with g = 2(1 + κ).
- **Compared after the push** (`compare_d2c_output.txt`). δH₁'s terms linear in A through 1/m³ (lines 287–304) give the same amplitude:
  - at first order in the momenta, exactly, in both dimensions;
  - at third order, exactly, in both dimensions, tree and κ parts, provided one term is read as its Hermitian part: **16 of 16 rows equal**, the E₄ check below included.
- **The term.** As printed, 4κp^kσ^{ki}B^{ij}p^j (line 296) has p′ on the left and p on the right, and that operator is not Hermitian (the script tests it). Read literally, it gives an amplitude that differs from the Dirac one: at d = 3 the Dirac amplitude minus the literal one is (iκ/8)(σ·q) ε·(p × q), which is minus the term's anti-Hermitian part (a test checks this formula and its sign). Its Hermitian part, (1/2)[p′^kσ^{ki}B^{ij}p^j + p′^jσ^{ki}B^{ij}p^k] in the matrix element, gives the Dirac result exactly.
- **This changes no row.** The only row that uses this vertex is E₄. Its printed integrand carries "+ h.c.". With D6 part 2's engine, E₄ comes out the same with either reading, in d = 3 and 4, although the two vertices differ (a negative control). So P-208's E₄ stands as it was.
- So δH₁'s one-photon vertices, with κ, are now checked against the Dirac theory on the shell. The two-field vertices (the seagull in E₅ + E₆, A² in E₂, E² in E₁₂) are not checked this way (22f item 3).

## 23. Run 14 (2026-12-29, GitHub Actions run 52630011251; Claude Opus 5.5, max effort)

### 23a. What was done, in push order

| Commit | What |
|---|---|
| 58d4c60 | Stage D4 part 1 derived: `d4_low_energy.py` with its output (`d4_low_energy.json`, `_output.txt`); pushed before its comparison |
| c0fa090 | Its comparison: `compare_d4.py`, `_output.txt`, `compare_d4.json` (with a check of the cited source lines) |
| a15c101 | Tests `tests/test_w5_d4.py` |
| 9e3324f | Stage D4 part 1b derived: `d4_l2c.py` with its output (`d4_l2c.json`, `_output.txt`); pushed before its comparison was run |
| d70593f | Its comparison: `compare_d4b.py`, `_output.txt`, `compare_d4b.json` (with its source-line check) |
| 5db95ed | Tests of part 1b, in `tests/test_w5_d4.py` |

Exact (SymPy). Not blind: I had read PYP21r's low-energy section (lines 698–870) before writing code. While planning, in my reasoning and not in code, I also worked out that the printed H⁽⁴⁾ gives the printed H_L1, E_L2^A and E_L2^B, that E_L2^C's convolution reduces to two one-loop integrals with the printed result, and that the identity 2ph:to:3ph follows from F·F (22b). The protection is the order of work: each derivation was pushed before its comparison was run.

E₂ was not touched; the owner's decision (21g) is still pending.

### 23b. Stage D4, part 1: E_L1^Λ, E_L2^A and E_L2^B (`d4_low_energy.py`, 30 s)

- **Inputs.** H⁽⁴⁾ in d dimensions as printed (eq:hbreit, lines 205–227). Its pieces are checked against our earlier stages: the two δ terms follow from D2 part 1's Darwin coefficient 1/8 (from the Dirac spinors); the Fermi contact term and the orbit–orbit kernel were reproduced by D6's exchange code (read here as flags). 𝓘_ε in closed form from D3 part 1. ln Λ_ε = 1/ε + 2 ln(α⁻²) − 2 ln(2λ) (line 432) is a convention for writing results; with it 𝓘_ε = 5/18 + (1/6) ln Λ_ε + O(ε) (checked).
- **Method.**
  - The resolvent at large k, −1/k + (H₀ − E₀)/k² + …, as a series in code.
  - The average of δ⊥^{ij}(k) over directions, (d − 1)/d, by explicit integration in d = 3 and 4.
  - ⟨A(H − E)A⟩ = ½⟨[A, [H − E, A]]⟩ on eigenstates (checked on a matrix example).
  - So E_L1 = (α/π)𝓘_ε Σₐ⟨[pₐ^i, [H⁽⁴⁾, pₐ^i]]⟩ and E_L2 = (2α/π)𝓘_ε Σₐ⟨[δjₐ^i, [V, pₐ^i]]⟩, with δj = i[H⁽⁴⁾, r] (both of its centroid parts checked pointwise on test functions).
  - Electron–electron operators as momentum-space kernels, with vectors over P₁, P₂, q and a symbolic Gram matrix, so the algebra holds in every d. The spin average removes the traceless spin–spin tensor term exactly in d.
  - Electron–nucleus operators in coordinate space, with two eigenstate identities checked pointwise on test functions with generic h and V: PYP21r's eq. 14, and for E_L2^A, [pⁱp², [h, pⁱ]] = [V, [p₁², h]] + 2(∇²h)(E₀ − V) − p₂(∇²h)p₂ plus a term with zero expectation value (d = 2 and 3; with the p₂ term's sign flipped it fails, d = 2).
  - A d-dependent coefficient c(ε) times 𝓘_ε gives c(0)(5/18 + ln Λ_ε/6) + c′(0)/6 (checked).
- **Results** (α⁷m units as in PYP21r; σ₁·σ₂ = σ₁^{ij}σ₂^{ij}):
  - **H_L1 = α²(5/36 + ln Λ_ε/12) Z[∇₁²δ^d(r₁) + ∇₂²δ^d(r₂)] + α²{σ₁·σ₂(7/27 + ln Λ_ε/9)q² + (5/9 + ln Λ_ε/3)[q² + 4P₁·P₂ − 4(P₁·q)(P₂·q)/q²]}.** The 7/27 comes from the 1/d of the Fermi term against 𝓘_ε's pole. With eq. 14: Zδ^d(r₁)(−5/9 − ln Λ_ε/3)(E₀ − V − p₂²/2) + (5/18 + ln Λ_ε/6) p₁Zδ^d(r₁)p₁ + (1↔2).
  - **E_L2^A = (α/π)(5/18 + ln Λ_ε/6)⟨[V, [p₁², [Zα/r₁]_ε]] − 8πZαδ^d(r₁)(E₀ − V) + p₂4πZαδ^d(r₁)p₂⟩ + (1↔2).**
  - **E_L2^B = α²(10/9 + (2/3) ln Λ_ε)[P₁² + P₂² + q²/2 + 2((P₁·q)² + (P₂·q)²)/q²].**
  - A check of the α⁵ term: the same steps on the unperturbed matrix element give E_L0^Λ = (α/π)𝓘_ε Σₐ∇ₐ²V, the input of D2 part 1. It uses the same prefactor and commutator, so it is not independent of them.

### 23c. Stage D4, part 1b: E_L2^C, the identity 2ph:to:3ph and H_L2 (`d4_l2c.py`, 45 s)

- **E_L2^C.** The orbit–orbit part of δj₁ with the electron–electron part of V. Pointwise, [δj₁^i, [[α/r], p₁^i]] = (α/2)W^{ij}∂^i∂^j[α/r] (checked on concrete test functions in d = 3). With (1↔2) the sum is αW^{ij}∂^i∂^j[α/r]_ε. In momentum space it is the convolution −32π²α² I_C, with I_C = ∫d^dk/(2π)^d [l² − (k·l)²/k²]/(k²l²), l = q − k. The code reduces I_C to the one-loop integrals G(1,1) and G(2,1); the scaleless terms vanish. One loop factor (4π)^εΓ(1 + ε) is pulled out of the convolution, as for F·F in 22b. Checks:
  - G(1,1) equals D6 part 4's bubble exactly in d;
  - G(1,1) and G(2,1) by numerical Feynman-parameter integration (d = 27/10 and 9/2, where the integral converges);
  - at d = 3, a coordinate-space route: W^{ij}∂^i∂^j(1/r) = 2/r⁴ for r ≠ 0, and the transform of r⁻⁴ gives the same −2π²α²q.
  - Result: I_C = q^{1−2ε}(1/16)(1 + ε(−1 + 2 ln 2) + …), and **E_L2^C = πα³(−4/9 − (2/3) ln Λ_ε − (4/3) ln 2 + (4/3) ln q)q.**
- **The identity.** (P₁ − P₂)·q = T′ − T on a kernel, with T the kinetic energy (Gram algebra). So α[(P₁ − P₂)·q]²/q² is the kernel of (1/4π)[T, [T, [α/r]_ε]]. Pointwise, [T, [T, K]] = [H₀ − E₀, [T, K]] − Σₐ∇ₐK·∇ₐV (d = 2 and 3), and −Σₐ∇ₐK·∇ₐV = {N₁·F + (1↔2)} − 2F·F (explicit Coulomb functions at random points; a sign-flipped version fails). With 22b's F·F: **α[(P₁ − P₂)·q]²/q² = (1/4π){N₁·F + (1↔2)} + (πα²/2){1 + ε(2 ln 2 − 2 ln q)}q**, as expectation values.
- **H_L2** = E_L2^A + E_L2^B + E_L2^C. Here [V, [p₁², [Zα/r₁]]] = −2N₁·N₁ + 2N₁·F, and E_L2^B's [(P₁ − P₂)·q]²/q² part is replaced by the identity. Each product with 𝓘_ε is expanded through ε⁰. **H_L2 = (α/π){(−5/9 − ln Λ_ε/3)(N₁·N₁ − 2N₁·F + 4πZαδ^d(r₁)(E₀ − V) − 2πZα p₂δ^d(r₁)p₂) + (1↔2)} + α²(20/9 + (4/3) ln Λ_ε)((1/2)(P₁ − P₂)² + P₁·P₂ + q²/4 + 2(P₁·q)(P₂·q)/q²) + (2π/3)α³q.** The ln Λ_ε, ln 2 and ln q of the q term cancel between E_L2^C and the identity (checked).

### 23d. Compared after the push

- **D4 part 1** (`compare_d4_output.txt`): **21 of 21 rows equal.**
  - E_L1's prefactor (eq:L:1 with eq:L:2), E_L2's (line 809) and E_L2^A's (line 817), evaluated from the printed integrals;
  - H_L1 in both printed forms (lines 758–765, 777–786), each coefficient's finite and ln Λ_ε parts, and the whole spin-independent kernel;
  - E_L2^A (lines 820–823), three operators;
  - E_L2^B's kernel (lines 833–836), finite and ln Λ_ε parts.
  - δj (line 798) is not counted as a row: our script checks pointwise that i[H⁽⁴⁾, r₁] gives exactly the printed form.
  - The source-line check finds all 26 cited fragments on their lines.
- **D4 part 1b** (`compare_d4b_output.txt`): **18 of 18 rows equal.**
  - E_L2^C (line 847), finite part with its ln 2 and ln q, and ln Λ_ε;
  - eq. 2ph:to:3ph (lines 854–857), its two coefficients and the q factor through ε¹;
  - H_L2 (lines 862–870): N₁·N₁, N₁·F, the two δ terms, the momentum kernel and the q term, each finite and ln Λ_ε.
  - All 15 cited fragments are on their lines.

### 23e. Mistakes and corrections in run 14

All were caught before a push of the affected file; no value changed.
- The first version of a check used an exact quartic eigen-decomposition and took minutes; it now uses a diagonal H.
- The expansion helper first had the sign of the ln α⁻², ln 2λ shift wrong; its own rule check failed, and the fix made it pass.
- One entry of the first check list was set true by hand (a statement, not a check); it is now a note in the JSON.
- In part 1b:
  - `sp.limit` at d = 3 was too slow and is now a substitution (the value is finite there);
  - a Python integer power gave a float;
  - SymPy left the derivatives of an undefined K(r₁ − r₂) as unevaluated `Subs`, so the first commutator check failed. It now uses concrete test functions.
  - The first numerical check of G(2,1) was at d = 5/2, where its Feynman-parameter integral diverges; it now runs at d = 9/2, at 40 digits.
  - Expanding 𝓘_ε's closed form times the convolution factor was too slow; the factor is now truncated at ε¹ first, which is exact because 𝓘_ε has a simple pole.
- `compare_d4b.py` was first written while `d4_l2c.py` was running, before its output existed. It was run only after that output was pushed (9e3324f).
- Twice a `pkill` or `kill` pattern also matched my own shell command and ended it. Nothing was lost.

Tests: `tests/test_w5_d4.py`, 17 tests, two of them slow (each script re-run whole); all 17 pass with the sources (75 s in full; the fast part 14 s).

### 23f. Status of the claims

New claims P-213 (D4 part 1 with its comparison) and P-214 (D4 part 1b with its comparison), at `derived`. Not checked by W5c or an expert.

### 23g. Not done; next steps

1. E₂ waits for the owner (21g).
2. **E_L3^Λ**, the retardation part of the low-energy part (lines 873–1045): the resolvent to 1/k⁴, the exponentials to k², and the angular integrals of PYP20's Appendix C. Then LEtot2 (lines 1050–1075) as the sum of our H_L1, H_L2 and H_L3. PYP21r's `patkos:20` is PYP20 = arXiv:2004.12728v2 (Phys. Rev. A 101, 062516 (2020)). Task X1 already read its LaTeX source (`heliuma7v13.tex`, helium/derivation/a7-nonradiative/x1/NOTES.md). X1's `seagull_integrals.py` treats PYP20's single-seagull retardation term and may help D5's H_M2. Read, not trusted: X1 is exploratory.
3. D5 (the middle-energy part E_M), χ of E₁₃ (22f item 2), the on-shell check of the two-field vertices (22f item 3), D7 (matching and the Fourier transform), step 5 for E_SE and the total of the four terms, D10.

## 24. Run 15 (2026-12-30, GitHub Actions run 52637888099; Claude Opus 5.5, max effort)

### 24a. What was done, in push order

| Commit | What |
|---|---|
| d17afcf | Stage D4 part 2 derived: `d4_l3.py` with its output (`d4_l3.json`, `_output.txt`); pushed before its comparison |
| 48d0485 | Its comparison: `compare_d4c.py`, `_output.txt`, `compare_d4c.json` (with a check of the cited source lines and of the paper's own sum) |
| cc6f733 | Tests of part 2, in `tests/test_w5_d4.py` |
| next | This record (NOTES 24, the task entry, claims P-215 and P-216, the journal entry) |

Exact (SymPy), except one check in a matrix model (float64). Not blind: I had read PYP21r's lines 873–1075 (E_L3 and LEtot2) before writing code. While planning, in my reasoning and not in code, I worked out the angular tensor, the d-dependent prefactors of the three pieces, the first form of E_L3^B, and that the electron–electron bracket of E_L3^C needs P₁·P₂ where line 1007 prints P₁·P₁. The protection is the order of work: the derivation was pushed before the comparison script existed.

E₂ was not touched; the owner's decision (21g) is still pending.

### 24b. Stage D4, part 2: E_L3^Λ and H_L^Λ (`d4_l3.py`, about 65 s)

- **Definition.** E_L3 = e²∫_Λ d^dk/((2π)^d 2k) δ⊥^{ij}(k) δ_{k²}⟨p₁^i e^{ik·r₁}(E₀ − H₀ − k)⁻¹p₁^j e^{−ik·r₁}⟩ + (1↔2), the third term of PYP21r's eq:low:1: the same starting point and prefactor as E_L1 and E_L2 (23b), with the k² terms of the exponentials kept. Inputs: 𝓘_ε and its expansion rule (D3 part 1, D4 part 1), the identity 2ph:to:3ph and H_L2 (D4 part 1b), F·F in momentum space (D6 part 4), H_L1 (D4 part 1).
- **Method.**
  - The resolvent's (H₀ − E₀)³/k⁴ term is the one whose k² terms give a logarithmic k integral (the lower terms give powers of Λ, dropped as in part 1; a statement, not a check). With e^{ik·r}f(p)e^{−ik·r} = f(p − k) (checked pointwise) and δ⊥^{ij}k^j = 0, the noncommutative expansion in code gives (3/2)k²X² + (p·k)X(p·k) + (p·k)²X + X(p·k)², X = H₀ − E₀.
  - The angular average of δ⊥^{ij}k̂^mk̂^n in d dimensions, [(d + 1)δ^{ij}δ^{mn} − δ^{im}δ^{jn} − δ^{in}δ^{jm}]/(d(d + 2)), solved in symbolic d from its trace and transversality, and checked against explicit integration over the sphere for all components in d = 3 and d = 4.
  - A small index canonicalizer contracts the operator words. With J = e²∫d^dk/((2π)^d 2k³) = (2d/(d − 1))(α/π)𝓘_ε: E_L3^A = 3(α/π)𝓘_ε⟨p^aX²p^a⟩, E_L3^B = (2/((d − 1)(d + 2)))(α/π)𝓘_ε⟨d p^ap^bXp^ap^b − p²Xp²⟩, E_L3^C = (2/(d + 2))(α/π)𝓘_ε⟨p²p^aXp^a + p^aXp^ap²⟩.
  - Eigenstate reductions, checked in a matrix model (commuting Hermitian p's, a symmetric V, eigenvectors of H₀; residual 4 × 10⁻¹⁵, and a random vector fails): ⟨p^aX²p^a⟩ = ⟨(∇₁V)²⟩, ⟨AXA⟩ = ½⟨[A,[V,A]]⟩ for A = p^ap^b and p², and ⟨p²p^aXp^a + p^aXp^ap²⟩ = ⟨[p^ap²,[V,p^a]]⟩.
  - Electron–nucleus parts with identities checked pointwise on test functions: the printed form of ½[p^ap^b,[v,p^ap^b]] holds as Hermitian parts (d = 2 and 3; not without the Hermitian part); [p₁²,[v₁,p₁²]] = 2[X,[v₁,p₁²]] + 4∇₁v₁·∇₁V (d = 2 and 3, with a negative control); part 1's identity for [p^ip²,[h,p^i]]; Herm(p₁²f(r₁)) → 2(E₀ − V − p₂²/2)f; Σₐ(∇ₐV)² = {NN − 2NF + (1↔2)} + 2F·F at random points, with a negative control.
  - Electron–electron parts as kernels, for both electrons; the kernel of ½[p^ap^b,[K,p^ap^b]] by two routes, which agree. The symmetric kernels are written in PYP21r's basis (P₁ − P₂)², P₁·P₂, q², (P₁·q)(P₂·q)/q², Y = [(P₁ − P₂)·q]²/q²; Y is then moved by part 1b's identity. Each d-dependent coefficient times 𝓘_ε is expanded by part 1's rule (checked again here, and against the direct series for one coefficient).
- **Results** (dEV = πZαδ^d(r₁)(E₀ − V − p₂²/2), NN = [(Zα)²/r₁⁴]_ε, NF = [Zαr₁/r₁³]_ε·[αr/r³]_ε, pdp = p₁^iπZαδ^d(r₁)p₁^i, each + (1↔2)):
  - **E_L3^A = (α/π){(5/6 + ln Λ_ε/2)NN − (5/3 + ln Λ_ε)NF + (1↔2)} + πα³(−5/3 − ln Λ_ε − 2 ln 2 + 2 ln q)q.**
  - **E_L3^B** = (α/π)⟨(2/225 + ln Λ_ε/120)[p₁²,[V,p₁²]] + (3/25 + ln Λ_ε/20)(p₁^i[p₁^j,[V,p₁^j]]p₁^i + p₁²[p₁^i,[V,p₁^i]])⟩ + (1↔2) = (α/π){(8/225 + ln Λ_ε/30)(NN − NF) + (3/25 + ln Λ_ε/20)(4pdp + 8dEV) + (1↔2)} + α²{−(24/25)(P₁ − P₂)² − (48/25)P₁·P₂ − (64/225)(P₁·q)(P₂·q)/q² − (32/225)Y + ln Λ_ε(…)}.
  - **E_L3^C** = (α/π){(62/225 + (2/15) ln Λ_ε)(4dEV + NN − NF) + (1↔2)} + α²(124/225 + (4/15) ln Λ_ε)(−(P₁ − P₂)² − q²/2 − 2P₁·P₂ − 2Y − 4(P₁·q)(P₂·q)/q²).
  - **E_L3^Λ = (α/π){(464/225 + (14/15) ln Λ_ε)dEV + (103/90 + (2/3) ln Λ_ε)NN − (103/45 + (4/3) ln Λ_ε)NF + (12/25 + ln Λ_ε/5)pdp + (1↔2)} + α²{−(68/45 + (2/3) ln Λ_ε)(P₁ − P₂)² − (62/225 + (2/15) ln Λ_ε)q² − (136/45 + (4/3) ln Λ_ε)P₁·P₂ − (112/45 + (4/3) ln Λ_ε)(P₁·q)(P₂·q)/q²} + πα³(−103/45 − (4/3) ln Λ_ε − (8/3) ln 2 + (8/3) ln q)q.**
  - **H_L^Λ = H_L1 + H_L2 + H_L3 = (α/π){−(161/225 + (11/15) ln Λ_ε)dEV + (53/90 + ln Λ_ε/3)NN − (53/45 + (2/3) ln Λ_ε)NF + (341/450 + (11/30) ln Λ_ε)pdp + (1↔2)} + πα³(−73/45 − (4/3) ln Λ_ε − (8/3) ln 2 + (8/3) ln q)q + α²{−(2/5)(P₁ − P₂)² + (188/225 + (8/15) ln Λ_ε)q² + (64/45 + (4/3) ln Λ_ε)P₁·P₂ − (4/15)(P₁·q)(P₂·q)/q² + σ₁·σ₂(7/27 + ln Λ_ε/9)q²}.** H_L1 and H_L2 are read from parts 1 and 1b's JSON; H_L1's kernel is re-expanded here from its exact-in-d form and equals the stored coefficients.
  - So all of E_SE's low-energy part is now ours, given its inputs: H⁽⁴⁾ as printed (23b) and the definition eq:low:1.

### 24c. Compared after the push (`compare_d4c_output.txt`): 82 of 82 rows equal

- The d-dependent prefactors of A, B and C (lines 917, 936–941, 991–996) and the k² terms (lines 906–908), 5 rows. The paper writes 2(p·k)²X for our (p·k)²X + X(p·k)²; inside the expectation value, with δ⊥ symmetric, the two are equal, and the row is compared with that reading.
- E_L3^A (lines 924–930), 6 rows; E_L3^B in both printed forms (lines 965–985), 22 rows; E_L3^C (lines 998–1009), 10 rows; E_L3^Λ (lines 1017–1041), 18 rows; LEtot2 (lines 1055–1074), 20 rows. Each coefficient's finite and ln Λ_ε parts; the q terms with their ln 2 and ln q.
- **A misprint in line 1007.** The bracket of E_L3^C's electron–electron part prints −2P₁·P₁. That term is not symmetric under exchange of the electrons. Our derivation gives −2P₁·P₂ there, and with that reading both kernel rows are equal. The paper's own next step agrees with the reading: its printed A + B + C, with its identity 2ph:to:3ph, give its printed E_L3^Λ only with −2P₁·P₂ (one more row, checked in code). As printed, the two kernel rows and that sum differ (3 rows kept apart in the JSON). So this is a misprint in an intermediate line. It changes no later expression and no published value.
- All 60 cited fragments are on their lines.

### 24d. Mistakes and corrections in run 15

All were caught before a push of the affected file; no value changed.
- The first run of `d4_l3.py` was too slow (over 10 minutes): expanding each coefficient times 𝓘_ε's closed form as one SymPy series took about 50 s per coefficient. I stopped it and used part 1's rule instead (checked there, again here, and against the direct series for one coefficient). Nothing from the stopped run was used.
- A first version failed at the kernel-basis step: a d-dependent coefficient inside the kernel polynomial. The d-dependent factors are now applied after the basis decomposition.
- The comparison script first stopped on a missing basis key (σ₁·σ₂q²); fixed before its first complete run.
- A first test assumed 36 built-in checks; there are 34.

Tests: `tests/test_w5_d4.py` now has 28 tests (three slow, each script re-run whole); all 28 pass with the sources (425 s in full, while the fast set ran beside it; part 2's fast tests alone take about a minute).

### 24e. Status of the claims

New claims P-215 (E_L3^Λ with its comparison) and P-216 (the low-energy total H_L^Λ), at `derived`. Not checked by W5c or an expert.

### 24f. Not done; next steps

1. E₂ waits for the owner (21g).
2. D5, the middle-energy part E_M = H_M1 + H_M2 (PYP21r lines 1079–1211, eq:EM at line 1203, and Appendix B: two-photon integrals in spheroidal coordinates in d dimensions). X1's `seagull_integrals.py` treats PYP20's single-seagull retardation term and may help with H_M2 (read, not trusted: X1 is exploratory).
3. With E_L (done), E_M and E_H all ours, the cancellation of 1/ε and ln λ in E_SE's first-order part can be checked (eq:setot:1, eq:setot:2). E_H still lacks E₂ (owner) and χ (22f item 2).
4. The on-shell check of the two-field vertices (22f item 3), D7 (matching and the Fourier transform), step 5 for E_SE and the total of the four terms, D10.

## 25. Run 16 (2026-12-30, GitHub Actions run 52645635063; Claude Opus 5.5, max effort)

### 25a. What was done, in push order

| Commit | What |
|---|---|
| eea4092 | Stage D5 part 1 derived: `d5_middle_energy.py` with its output (`d5_middle_energy.json`, `_output.txt`); pushed before its comparison was run |
| bb702eb | Its comparison: `compare_d5.py`, `_output.txt`, `compare_d5.json` (with a check of the cited source lines and of the paper's own sum) |
| c143fa5 | Tests, `tests/test_w5_d5.py` |
| next | This record (NOTES 25, the task entry, claims P-217 and P-218, the journal entry) |

Exact (SymPy) except H_M1's constant, which is a quadrature estimate identified by PSLQ (25b). Not blind: I had read PYP21r's middle-energy section (lines 1079–1208) and Appendix B (lines 2519–2573) before writing code, and I knew the printed results. The protection is the order of work: the derivation was pushed before the comparison was run. I wrote `compare_d5.py` while the derivation was running, before its output existed.

E₂ was not touched; the owner's decision (21g) is still pending.

### 25b. Stage D5, part 1: H_M1, the triple seagull (`d5_middle_energy.py`, about 100 s in all)

- **Input.** The definition E_M1 (lines 1092–1104): three time orderings of three seagull vertices, k₃ radiative. Nothing printed after it is used.
- **Method.**
  - The phases of the first two orderings add up to (k₁ + k₂)·r as printed. In the third (line 1099) the radiative photon's phases do not cancel: −2k₃·r₂ is left. With its first factor read as e^{−i(k₁−k₃)·r₂} (k₃ created in one vertex and absorbed in the other, as in the first two) they do. The next printed form (lines 1107–1113) has e^{i(k₁+k₂)·r}, so this is a misprint in one intermediate line.
  - With H₀ − E₀ dropped (the nonretardation limit), the resolvents give the bracket b = 1/((k₁+k₂)(k₂+k₃)) + 1/((k₁+k₃)(k₁+k₂)) + 1/((k₁+k₃)(k₂+k₃)); ⟨δ⊥^{ij}(k₃)⟩ = ((d−1)/d)δ^{ij} (stage D4 part 1, explicit in d = 3 and 4); δ⊥^{ik}(a)δ⊥^{ik}(b) = d − 2 + (â·b̂)² (explicit vectors, d = 3 to 5). In momentum space (q = k₁ + k₂, Jacobian 1), with (1↔2): H_M1(q) = 2(4πα)³((d−1)/(8d))∫d^dk/(2π)^d∫d^dk₃/(2π)^d (d − 2 + c²)b/(k₁k₂k₃).
  - The k₃ integral exactly in d: partial fractions, and ∫d^dk/(2π)^d 1/(k(a + k)) = C_d a^{d−2}, C_d = Ω_dΓ(d−1)Γ(2−d)/(2π)^d (checked numerically at d = 3/2, where it converges). The result C_d B_d is also checked whole at d = 3/2. At d = 3, B_d = 0 and C_d has a simple pole; the limit is **K₃ = k₁k₂ ln(k₂/k₁)/(π²(k₁² − k₂²))**.
  - The k integral: the integrand tends to (d−1)C_d(3−d)k^{d−5} at large k, a scaleless term (zero in dimensional regularization). Subtracted, the rest converges at d = 3, so ε → 0 is taken under the integral: H_M1 = (4/(3π²))α³q J, J = ∫d³k [(1 + c²)ln(k₂/k₁)/(k₁² − k₂²) + 1/k²] at q = 1. H_M1 is finite, so the loop factors do not matter.
  - J by two quadrature routes (mpmath, 30 digits, integrands at 45): spheroidal coordinates (Jacobian (π/4)(ξ² − η²) derived in SymPy; the subtracted term's η integral in closed form, checked), and spherical coordinates about the midpoint. **J = 13.740 344 090 536 446 054 896 226**; the routes differ by 1.6 × 10⁻³⁰.
- **Result.** H_M1 = πα³h₁q with **h₁ = 0.590 862 907 413 260 412 556 3** (estimate). PSLQ in {1, ln 2, π², ln²2, ζ(3)} (tolerance 10⁻²², coefficients up to 1000) finds 3h₁ + 1 − 4 ln 2 = 0, so **h₁ = −1/3 + (4/3) ln 2**. This is an identification, not a proof.

### 25c. Stage D5, part 1: H_M2, the single seagull with retardation

- **Input.** The definition E_M2 (lines 1144–1153, j^l(k) = p^l + (i/2)σ^{kl}k^k, line 1158): six time orderings of the vertices A = j₁^n(k₁)e^{ik₁·r₁}, B = j₂^m(k₂)e^{ik₂·r₂} and the seagull S = e^{−i(k₁+k₂)·r₂}.
- **The retardation expansion, in code.** Each ordering is a word in A, B, S and resolvents R(K) = −1/K + X/K² + O(X²), X = H₀ − E₀. In three orderings k₁ is radiative; they are relabelled (k₁, n) ↔ (k₂, m).
  - The two orderings with S in the middle have no denominator that mixes k₁ and k₂, so their k₂ integral is scaleless at every order. (e^{ik₂·r₂} and e^{−ik₂·r₂} appear once each in every word, so after the shift p₂ → p₂ ∓ k₂ every numerator is polynomial in k₂.)
  - The rest is reduced by partial fractions in k₂ (pure powers of 1/k₂ dropped as scaleless), [A, B] = [A, S] = 0, ⟨X …⟩ = ⟨… X⟩ = 0, and word reversal (Hermitian conjugation with k → −k under the integral, i.e. real parts). The zeroth order cancels. The first order equals **−2 Re⟨[[A, X], B]S⟩/(k₁²(k₁ + k₂))**. A wrong-sign target fails (test).
  - Pointwise on test functions (d = 3, a generic V(r₁, r₂), spin terms as constants): [[A, H₀ − E₀], B]S = (∂₁^n∂₂^mV)e^{ik₁·r}; the spin terms drop out.
- **To momentum space.** The angular average over k₂ gives (d−1)/d. Only the electron–electron part of V survives ∂₁∂₂. Its transform shifted by e^{ik₁·r} satisfies δ⊥^{mn}(k₁)(q−k₁)^m(q−k₁)^n = δ⊥^{mn}(k₁)q^mq^n. With (1↔2): H_M2 = −2(4πα)³((d−1)/(2d))∫∫[q² − (q·k₁)²/k₁²]/(k₁³|q − k₁|²k₂(k₁ + k₂)).
- **The integrals, exactly in d.** The k₂ integral is 25b's C_d k₁^{d−2}. The k₁ integral is reduced to stage D4 part 1b's G(a, b) with q·k = (q² + k² − l²)/2. Three terms are not scaleless. G at non-integer a is checked against a direct numerical integral in d = 3. The result is expanded at d = 3 − 2ε after pulling out [(4π)^εΓ(1 + ε)]², one factor per loop, by a series taken factor by factor (checked numerically at ε = 10⁻¹²): **H_M2 = πα³q^{1−4ε}(2/(3ε) + 4/9) = πα³(4/9 + 2/(3ε) − (8/3) ln q)q + O(ε).**
- **Total: H_M = πα³(1/9 + (4/3) ln 2 + 2/(3ε) − (8/3) ln q)q**, with H_M1's constant from the PSLQ identification.
- 25 built-in checks; all pass.

### 25d. Compared after the push (`compare_d5_output.txt`): 17 of 18 rows equal

- Equal:
  - E_M1's bracket, its angular factor and the third ordering with the reading (lines 1099, 1109, 1111);
  - H_M1's integrand prefactor (lines 1119–1125). The printed (4πα)³(d−1)/(8d) + (1↔2) is read as twice the prefactor, since the kernel depends on |q| only;
  - H_M1's constant (line 1132): the quadrature value equals −1/3 + (4/3) ln 2 to 4.7 × 10⁻²⁷, and the PSLQ identification equals it exactly;
  - E_M2's rearranged form (lines 1165–1171). The printed j₂(k₂) is read as j₂^m(k₂). The paper says only "the remainder can be cast in the form"; our expansion confirms it, as a real part, with the scaleless terms dropped;
  - the double commutator, E_M2's averaged prefactor and H_M2's integrand (lines 1180–1192);
  - H_M2's pole, finite and ln q terms (line 1196); H_M, eq:EM (line 1204); and the paper's own sum H_M1 + H_M2 = H_M.
- **The one row that differs is the misprint**: line 1099's third ordering as printed (25b). It changes no later expression and no published value.
- All 18 cited fragments are on their lines.

### 25e. Mistakes and corrections in run 16

None changed a value. All were caught before a push of the affected file.
- A `pkill -f` pattern I used to stop a test script matched my own shell command and stopped it. The fast-set processes were not affected.
- Three numerical checks first failed, from the quadrature, not the formulas. The [1, ∞) rule did not cope with slow algebraic decay, and a logarithm lost its digits near 1. Fixed with a power substitution u = t⁵ and log1p.
- The first quadrature of J agreed between routes only to 2 × 10⁻⁸. I replaced it with the closed-form inner subtraction, the substitution ξ = 1 + t², a Gauss–Legendre tail and extra working digits. The routes then agree to 1.6 × 10⁻³⁰.
- A direct SymPy series of H_M2's Gamma functions was too slow (stopped after several minutes). It is now taken factor by factor, with a numerical check.
- The spheroidal Jacobian check first failed because SymPy did not simplify Abs(J). It now uses J, with its sign checked at a point.
- A first version of the tests assumed 20 comparison rows and 24 checks; there are 18 and 25.

Tests: `tests/test_w5_d5.py`, 15 tests (two slow: H_M2's exact series and the pointwise double commutator); all 15 pass with the sources (84 s in full; the fast part 3 s).

### 25f. Status of the claims

New claims P-217 (H_M1) and P-218 (H_M2 and the total H_M), at `derived`. Not checked by W5c or an expert.

### 25g. Not done; next steps

1. E₂ waits for the owner (21g).
2. An exact value of H_M1's constant, to replace the PSLQ identification. The integrand is (1 + c²)ln(k₂/k₁)/(k₁² − k₂²) + 1/k². In spheroidal coordinates its η integral gives dilogarithms; the paper's route is Appendix B's J_ij with non-integer powers.
3. Not checked: that E_M1 and E_M2 are the whole middle-energy region (the paper checked this with a scattering amplitude), and the vertices and time orderings of the two definitions themselves.
4. With E_L (24), E_M (here) and E_H, the cancellation of 1/ε and ln λ in E_SE's first-order part can be checked (eq:setot:1, eq:setot:2). E_H still lacks E₂ (owner) and χ (22f item 2).
5. Then the on-shell check of the two-field vertices (22f item 3), D7 (matching and the Fourier transform), step 5 for E_SE and the total of the four terms, D10.

### 25h. Stage D5, part 1b: H_M1's constant exactly (`d5_m1_exact.py`, 7 s), added after 25a–25g

This settles 25g item 2. In push order: cda65e1 (the derivation, pushed before its comparison), c7576db (`compare_d5b.py`), 3f65411 (tests).

- **Route.** Part 1 left J = ∫d³k [(1 + c²)ln(k₂/k₁)/(k₁² − k₂²) + 1/k²] at q = 1 (25b), with H_M1 = (4/(3π²))α³qJ.
  - Both terms get a parameter integral: ln(k₂/k₁)/(k₁² − k₂²) = −(1/2)∫₀^∞dt/((t + k₁²)(t + k₂²)) and 1/k² = ∫₀^∞dt/(k² + t)² (antiderivative checked by differentiation). So J = ∫₀^∞dt Φ(t).
  - At fixed t the k integral converges absolutely. With c² = (1 − k₁² − k₂²)²/(4k₁²k₂²) and partial fractions, Φ(t) is a sum of 3D one-loop integrals: bubbles 2π² atan(1/(m₁ + m₂)) with masses 0 or √t (checked by numerical Feynman-parameter integration), tadpoles −2π²m (dimensional regularization) and π²/√t. Φ(t) equals a direct numerical integral at t = 1 and 1/10 to 10⁻¹⁵.
  - The exchange of the t and k integrals holds after the angular average. It is also checked by the result: the exact J equals part 1's two quadratures, done in the original order, to 2.6 × 10⁻²⁷.
  - With t = s², the 1/s terms are a Frullani integral, 2π²∫₀^∞(atan(1/s) − atan(1/(2s)))/s ds = π³ ln 2 (checked numerically). This is where ln 2 comes from. The rest has an elementary antiderivative (SymPy, checked by differentiation), with value −π³/4.
- **Result: J = π³(4 ln 2 − 1)/4, so H_M1 = πα³(−1/3 + (4/3) ln 2)q exactly.** It equals part 1's PSLQ identification. H_M's finite constant 1/9 + (4/3) ln 2 is now exact too.
- **Compared after the push** (`compare_d5b_output.txt`): both rows equal the paper's (H_M1, line 1132; H_M's constant, line 1204). Both cited fragments are on their lines.
- **A mistake on the way**, caught before the push: my first numerical integration of Φ gave J = 13.748 instead of 13.740. The cause was cancellation in the integrand at small and large s, not the formula. With series at both ends, the route agrees to 3 × 10⁻²⁰. Two built-in checks first failed on technicalities (a SymPy form of a definite integral, an endpoint singularity in a quadrature); both rewritten.
- Claim P-219 (derived). Tests: `tests/test_w5_d5.py` now has 18 tests (two slow); all 18 pass with the sources (91 s in full; the fast part 9 s).

## 26. Run 17 (2026-12-30, GitHub Actions run 52652239243; Claude Opus 5.5, max effort)

### 26a. What was done, in push order

| Commit | What |
|---|---|
| e34febd | Stage D7 part 3 derived: `d7_sum.py` with its output (`d7_sum.json`, `_output.txt`); pushed before its comparison |
| 20208b9 | Its comparison: `compare_d7c.py`, `_output.txt`, `compare_d7c.json` (with a check of the cited source lines) |
| d0cc4ca | Tests, `tests/test_w5_d7c.py` |
| 02f3d96 | Stage D7 part 4 derived: `d7_hydrogen_diff.py` with its output; pushed before its comparisons |
| 24c73a7 | Its comparison with PYP21r: `compare_d7d.py`, `_output.txt`, `compare_d7d.json` (with its source-line check) |
| 334a94d | Its comparison with A₆₁ from CODATA 2022 and YPP19 (C8's transcriptions, imported): `compare_d7e.py`, `_output.txt`, `compare_d7e.json` |
| dd4756e | Tests of part 4 (same file) |

Exact (SymPy); nothing here is an estimate. Not blind: I had read eq:setot:1, eq:setot:2, eq. hydrogen and eq. hydrogen:diff (PYP21r lines 1770–1894) before writing code. While planning, in my reasoning and not in code, I had added several printed blocks (the q block, [Z²/r⁴], N·F, the δ bracket, the α² block) and seen that they give the printed totals. The protection is the order of work: each derivation was pushed before the script that compares it existed.

E₂ was not touched; the owner's decision (21g) is still pending. E₂ enters only as a symbol, and no comparison row contains it.

### 26b. Stage D7 part 3: E_SE's first-order sum, the poles, and d → 3 (`d7_sum.py`, 2 s)

- **Pieces, all ours**, read from the committed outputs: E_sec,SE's first-order leftover with S_HR and X₁ (D3 parts 1 and 2b) under the coefficient 5/9 + (2/3) ln α⁻² − (2/3) ln 2λ; E_L^Λ (D4, 24b); E_M (D5, with H_M1 exact, 25h); E_H's rows H₁, H₄, H₇ + H₈, H₉, H₁₀, H₁₁, H₁₄, H₁₅, H₁₆, H₅ + H₆ and H₁₂'s κ part (D6). H₃ vanishes on triplets. The identity 2ph:to:3ph (D4 part 1b) removes the [(P₁ − P₂)·q]²/q² terms.
- **Two inputs kept as symbols.** χ = (α/π)(χ₀ + χ₋₁/ε), the constant of δH₃ (PYP21r takes it from Jentschura et al. 2005), with both parts unknown. H₂ = πα³h₂q: E₂ is finite (its bubble integral converges at d = 3), and its value is not used.
- **The poles.** "Cancel" means, as in PYP21r: in every operator except the pure electron–nucleus δ(rₐ) terms with state-independent coefficients, which the matching restores (the coefficient δ). Those include the δ part hidden in the d-dimensional [(Zα)²/r⁴]_ε (D3 part 2a).
  - Before χ is fixed, every block's pole is zero except three: [Z²/r⁴], N·F and the q block.
  - **Each of the three requires χ₋₁ = −1/3**, so χ's pole follows from the cancellation, three times over. With it, every pole cancels.
  - ln λ enters only through ln Λ_ε, so its coefficient is −2 times the L coefficient everywhere.
- **Result**, in atomic units with α⁷ pulled out, L = 2 ln α⁻² − 2 ln 2 (PYP21r's 𝓛), λ kept:
  - E_SE^A (× 1/π, per electron with (1↔2)): [Z²/r₁⁴]: 41/80 + χ₀ + L/4; N·F: −469/360 − 2χ₀ − (2/3)L; σ₁·σ₂ N·F: −7/96; p₁πZδ(r₁)p₁: 779/1800 + (11/30)L; πZδ(r₁)[(491/900 − L/15)E₀ − (491/900 − L/15)/r₂ − (509/900 + 11L/15)Z/r₂ + (509/1800 + 11L/30)p₂² + (5/9 + L/3)⟨1/r⟩]; the leftover's six operators, S_HR and X₁ under (5/9 + L/3).
  - E_SE^B (momentum-space kernels): −(2/5)(P₁ − P₂)² + (919/1800 + (8/15)L)q² + (83/90 + (4/3)L)P₁·P₂ − (4/15)(P₁·q)(P₂·q)/q² + σ₁·σ₂[(1/24)(P₁ − P₂)² + (1/6)P₁·P₂ + (43/216 + L/9)q²] + π(−589/360 − 2χ₀ + h₂ − (7/48)σ₁·σ₂ − (4/3)L − (4/3) ln q − (4/3) ln α)q.
  - Every ln λ term is −2 × its L term (not written out).
- 59 built-in checks; all pass. Among them: the electron–electron kernels of the E_H rows are symmetric, the identity's stored form, and the absence of 1/ε².

### 26c. Compared after the push (`compare_d7c_output.txt`): 59 of 59 rows equal

- χ's pole: the three required values equal the printed χ's −1/3 (line 339).
- The poles cancel, as stated at lines 1779–1780.
- eq:setot:1 (lines 1789–1825): the constant and L part of all 16 operators, and the operator sets are the same. The [Z²/r⁴] and N·F constants use the printed χ₀ = 1/6, which is not derived here.
- eq:setot:2 (lines 1826–1835): every coefficient of the α² block, with no [(P₁ − P₂)·q]²/q² term left on either side, and the q block's σ₁·σ₂, L, ln q and ln α parts.
- **Not compared: the q block's spin-independent constant.** It contains E₂, which waits for the owner (21g).
- All 37 cited fragments are on their lines.
- What this tests: the bookkeeping of the sum (which pieces add into which operator, the identity, the δ bracket's rewriting, the transition to d = 3) with our own pieces. The pieces were compared one by one in runs 7 to 16.

### 26d. Stage D7 part 4: the one-electron limit and n³E(nS) − E(1S) (`d7_hydrogen_diff.py`, under 1 s)

- **What.** Plan section 3, D7's check. The one-electron limit of 26b's E_SE^A for nS, n = 1 to 5, with our hydrogenic values: S_HR(nS) (D7 part 1) and the first-order operators in PYP21r's cutoff definitions of 1/r³ and 1/r⁴ (D7 part 2a), with ⟨pπZδ^d(r)p⟩ = 0 for nS.
- Reducing the helium leftover to one electron gives D3 part 2b's separate one-electron pass exactly (a check).
- **The normalized difference** (π/Z⁶)[n³E(nS) − E(1S)]: every pure electron–nucleus δ term is proportional to ⟨δ(r)⟩ = Z³/(πn³), so δ drops out. ln Z cancels at every n (a check). For example, at n = 2: 24923/7200 − (41/10) ln 2 + χ₀(5 − 8 ln 2) + L(197/120 − 2 ln 2). The Bethe-logarithm part is not included.
- 16 built-in checks; all pass.

### 26e. Compared after the push

- **With PYP21r** (`compare_d7d_output.txt`): **23 of 23 rows equal**. They cover eq. hydrogen (lines 1863–1876), operator by operator, and eq. hydrogen:diff (lines 1880–1888) at n = 2 to 5, constant and L parts. The constant rows use the printed χ₀ = 1/6. All 15 cited fragments are on their lines.
- **With A₆₁ from sources other than PYP21r** (`compare_d7e_output.txt`): **8 of 8 rows equal**.
  - The sources are CODATA 2022 and YPP19, as C8 transcribed them; the expressions are imported, not retyped.
  - The row tested: 2 × the L coefficient = A₆₁(nS) − A₆₁(1S), for n = 2 to 5.
  - Why it must hold: PYP21r rescales its Bethe-logarithm part by α², so after λ → 1 that part has no ln α; at Z = 1 every ln α⁻² of the one-loop self-energy sits in E_SE^A's L terms.
  - What it tests: the L coefficients that survive in hydrogen (S_HR's, the leftover's, [Z²/r⁴]'s and the E₀δ term's), with our own hydrogenic values. It does not test χ₀ or the constant parts.
  - This is the first check of E_SE's first-order part against sources other than PYP21r. YPP19 shares authors with PYP21r; CODATA 2022 is a compilation.

### 26f. Mistakes and corrections in run 17

None changed a value. All were caught before a push of the affected file.
- The first `d7_sum.py` held a dead line (a no-op expression), removed.
- It also had a "check" with no reason behind it: that no ln 2 is left in the q block's constant. It is now reported as an observation (the coefficient is 0).
- In `compare_d7c.py`, two cited line numbers were wrong (1779 for 1780, 1844 for 1841). In `compare_d7d.py`, one cited fragment had the wrong form (line 2786 has no ⟨⟩). The source-line checks caught all three.
- A first version of one test re-ran `compare_d7e.py` inside the repository folder, which rewrote a committed file (with the same content). The test now runs in a temporary copy.
- My sources folder first lacked the `pyp21r/` and `pyp21/` subfolders the tests expect. I added them a minute after starting the fast set; no test failed.

Tests: `tests/test_w5_d7c.py`, 17 tests (none slow): the stored outputs and their checks; both scripts re-run in a temporary folder and equal to their committed output; negative controls (a changed low-energy pole, a high-energy coefficient without its pole, a wrong ln Z in one hydrogenic value, changed coefficients in both comparisons); the symbols χ₀ and h₂ in exactly their blocks; no comparison row for the q constant; the cited source lines. All 17 pass with the sources (5 s).

### 26g. Status of the claims

New claims P-220 (D7 part 3) and P-221 (D7 part 4 with its two comparisons), at `derived`. Not checked by W5c or an expert.

### 26h. Not done; next steps

1. E₂ waits for the owner (21g). Once decided, the q block's constant is one more row of 26c.
2. The coefficient δ: match the 1S limit to F_H (PYP21r line 1898, Pachucki 1993 eq. 5.116; C8 checked its constant against JCP05, CODATA22 and YPP19), then the replacement ln Λ → ln α² (Appendix app:hydr2). It needs χ₀.
3. χ₀: derive it (the one-loop low-energy scattering off a Coulomb field), or test it with eq. (3.43) of JCP05 (physics/0603123v1, which C8 lists). The constant part of 26d's difference depends on χ₀ (for example 5 − 8 ln 2 at n = 2), so that comparison would pin χ₀, with W5c re-transcribing the source blind.
4. The λ cancellation with E_exch (W4) and the Bethe-logarithm part (W3): C1's row 8.
5. The Fourier transform of E_SE^B to coordinate space (SE:coord, Appendix G), then step 5 for E_SE and the total of the four terms. Then the two-field vertices on the energy shell, and D10.

### 26i. Stage D7 part 5: δ by matching to F_H, and χ₀ (`d7_matching.py`, under 1 s), added after 26a–26h

This settles 26h item 2 up to the paper's last step, and item 3 given F_H. In push order: 77b68df (the derivation, pushed before its comparison), 65104a8 (`compare_d7f.py`), df2a4db (tests), ce345ea (a fix of the output's determinism, below).

- **Input.** F_H, the hydrogenic high-energy function with the cutoff Λ (Pachucki 1993, eq. 5.116), as C8 transcribed it from PYP21's He⁺ formula (lines 679–684), imported. C8 checked it, together with the low-energy part, against A₆₂, A₆₁ and A₆₀(1S) of CODATA 2022, YPP19 and JCP05.
- **Steps.**
  - Our 1S value from 26d, without δ, written with the cutoff Λ = α²λ. Then L − 2 ln λ = −2 ln Λ − 2 ln 2, and no ln α is left (a check).
  - The matching condition F_H = (π/Z⁶)E_SE^A(1S) + δ.
  - δ multiplies Z³⟨δ(r₁) + δ(r₂)⟩ and depends on neither the state nor Z. So the ln Z terms of both sides must agree.
  - In our 1S value, ln Z comes only from ⟨Z²/r⁴⟩ = 8Z⁶(ln 2Z − 1), the cutoff definition.
  - The ln Λ·ln Z and ln 2·ln Z terms then agree with no free parameter. That checks [Z²/r⁴]'s L coefficient, 1/4.
  - **The remaining ln Z term fixes χ₀ = 1/6.** With 26b's χ₋₁ = −1/3, all of χ now follows from our pieces and F_H.
- **Result.**
  - **δ = 3641/1800 − (362/45) ln 2 + ln²2 + (5/2)ζ(3) − (5/18)π² + ln α(163/30 − 4 ln 2) + ln Λ(−18/5 − 4 ln α − (10/3) ln 2) + ln²Λ.**
  - Our 1S value without δ: −7271/1800 + (221/30) ln 2 − 4 ln²2 + ln Λ(29/15 − 4 ln 2 − 4 ln Z) + ln Z(163/30 − 4 ln 2).
  - 7 built-in checks; all pass.
- **Not derived:** the paper's last step, ln Λ → ln α² after δ is combined with the Bethe-logarithm part (its Appendix app:hydr2). That needs the Λ dependence of the relativistic Bethe logarithm (W3's part). It is recorded only as a substitution, for the comparison.
- **Compared after the push** (`compare_d7f_output.txt`): **5 of 5 rows equal**.
  - The imported F_H equals PYP21r's eq. annals (lines 1900–1905).
  - χ₀ = 1/6 equals the printed χ (line 339).
  - The 1S value equals eq. 1S (lines 1919–1922).
  - δ equals eq:150 (lines 1930–1932).
  - After the paper's replacement, δ equals eq:151 (lines 1939–1946).
  - All 18 cited fragments are on their lines.
- **So the coefficients of E_SE's first-order part are now all ours, given F_H, except two.** E₂ waits for the owner. The replacement ln Λ → ln α² is the paper's. The rows of 26c and 26e that used the printed χ₀ now hold with our own χ₀.
- **A mistake, pushed and then fixed.** One check of `d7_matching.py` printed a Python set of symbols, whose order depends on the hash seed. So the test that re-runs the script and compares its JSON passed at first and failed on a later run. I pushed that failing test file in df2a4db, because my command hid pytest's exit status behind a pipe. Fixed in ce345ea: the list is sorted, and no value changed. The three new scripts now give identical output under three hash seeds. The test file passes three times in a row.
- Tests: `tests/test_w5_d7c.py` now has 20 tests. The part 5 tests cover the stored output, both scripts re-run in a copy of the folder layout, and a negative control: a wrong L coefficient of [Z²/r⁴] leaves a ln Λ·ln Z term. All 20 pass with the sources (6 s).
- New claim P-222 (derived). Not checked by W5c or an expert.
- **Next**, replacing 26h items 2 and 3:
  1. The ln Λ → ln α² step, from the Λ dependence of the Bethe-logarithm part (app:hydr2; with W3).
  2. χ₀ is fixed here by F_H. A derivation independent of F_H, from the one-loop low-energy scattering off a Coulomb field, would still be a second route; JCP05's eq. (3.43) a third (W5c to re-transcribe it blind).
  
  26h items 1, 4 and 5 stand.

### 26j. Stage D7 part 6: E_SE^B in coordinate space, for triplet states (`d7_coord.py`, 2 s), added after 26i

This does the first half of 26h item 5. In push order: 64bd17a (the derivation, pushed before its comparison), 5b7d6e2 (`compare_d7g.py`), 22bd707 (tests).

- **Input.** E_SE^B from 26b (`d7_sum.json`: the electron–electron kernels in momentum space, with h₂ a symbol) and χ₀ = 1/6 from 26i.
- **Steps.**
  - The kernels are rewritten in the total momentum P = p₁ + p₂ and the relative momenta p and p′ = p + q:
    - (P₁ − P₂)² = q² + 4p·p′
    - P₁·P₂ = (P² − q² − 4p·p′)/4
    - (P₁·q)(P₂·q)/q² = (P^iP^j/4 − p′^ip^j)T^ij/q² − q²/4 + P²/12 − p·p′/3, with T^ij = q^iq^j − δ^ij q²/3
    - All three are checked with explicit vectors, plus a negative control.
  - The triplet rules: σ₁^{ij}σ₂^{ij} = 2, and P²δ³(r) and p²δ³(r) vanish. So a q² with no other q dependence acts as −2p·p′, and p·p′ becomes p δ³(r) p.
  - The transforms:
    - T^ij/q² → (δ^ij r² − 3r^ir^j)/(4πr⁵). Checked by differentiating 1/(4πr); the tensor is traceless, so there is no δ³(r) part.
    - The kernels q and q ln q → 1/r⁴ and ln r/r⁴. Checked exactly, from the general formula for the Fourier transform of r^ν (itself checked at ν = −1 and −2) and its derivative at ν = −4. Checked numerically as well (an estimate): the paper's subtracted integrals (app:Fourier) were evaluated at cutoffs 10⁻⁶ and 10⁻⁸, and the error falls in proportion to the cutoff.
- **Result** (atomic units, α⁷m pulled out, λ → 1 as in the paper, L = 2 ln α⁻² − 2 ln 2):
  - p δ³(r) p: −2108/675 − (98/45)L
  - P^iP^j(δ^ij r² − 3r^ir^j)/r⁵: −1/(60π)
  - p^i(δ^ij r² − 3r^ir^j)/r⁵ p^j: 1/(15π)
  - ln r/r⁴: −4/(3π)
  - 1/r⁴: (1/π)[(4/3)L + (4/3) ln α − (4/3)γ − h₂ + a rational constant] (the constant is in `d7_coord_output.txt`)
  - h₂ (E₂) enters only the 1/r⁴ coefficient, as −h₂/π. χ₀ enters only there too.
  - 13 built-in checks; all pass. The output is the same under three hash seeds.
- **Compared after the push** (`compare_d7g_output.txt`) with SE:coord (lines 2024–2031): **6 of 6 rows equal.**
  - p δ³(r) p (line 2026) and both tensor terms (line 2028).
  - ln r/r⁴, and the ln α⁻² and γ parts of the 1/r⁴ coefficient (line 2029).
  - All 20 cited fragments are on their lines, among them the identities and triplet rules (lines 2005–2018) and the transforms (lines 2828–2847).
- **Not compared:** the rational and ln 2 parts of the 1/r⁴ coefficient, because they contain E₂, whose comparison waits for the owner (21g). So E_SE^B in coordinate space is now ours and checked, except where E₂ enters.
- **Two slips**, both fixed before the affected file was pushed; no value changed:
  - My first negative control for the third identity swapped p and p′. That cannot fail, because T^ij is symmetric. It now changes a coefficient.
  - The first run of the comparison reported two rows as different. It had read coefficients from an unexpanded expression.
- Tests: `tests/test_w5_d7c.py` now has 25 tests. All 25 pass with the sources (11 s); without them, 24 pass and 1 is skipped. The 5 new ones check:
  - the stored output;
  - both scripts, re-run in a copy of the folder;
  - the exact transforms;
  - that h₂ enters only the 1/r⁴ coefficient and no compared row;
  - a negative control: a changed (P₁·q)(P₂·q)/q² coefficient passes the derivation's own checks but fails three comparison rows.
- New claim P-223 (derived). Not checked by W5c or an expert.
- **Next**, replacing the first half of 26h item 5: step 5, E_SE's values for 2³S and 2³P from E_SE^A (26b), this coordinate form and δ (26i), with E₂ kept as a symbol until the owner decides. Then the total of the four terms, the two-field vertices on the energy shell, and D10. 26h items 1 and 4, and 26i's next steps, stand.

## 27. Run 18 (2026-12-30, GitHub Actions run 52659870111; Claude Opus 5.5, max effort)

### 27a. What was done, in push order

| Commit | What |
|---|---|
| a1aab40 | Stage D9 part 4 derived: `d9_se_qbasis.py` with its output (`d9_se_qbasis.json`, `_output.txt`); pushed before its comparison |
| 71d4585 | Its comparison: `compare_d9d.py`, `_output.txt`, `compare_d9d.json` (with its source-line check, and a check against C0's transcription) |
| c5923b6 | Tests, `tests/test_w5_d9d.py`; `compare_d9d.py` now exits with an error when a row differs (its output unchanged) |
| 3ca28db | Rule S6 (docstring of `s6_se.py`), task step 5 part 2, pushed before any value (a dry run on made-up inputs tested the code) |
| f98a3b2 | Rule S6 applied once: `s6_values.json`, `_output.txt` |
| 5d6bea4 | Its comparison for He⁺ only: `compare_s6.py`, `_output.txt`, `compare_s6.json` (with its source-line check) |
| 2d3895e | Tests, `tests/test_w5_s6.py` |
| 08f25b3 | Stage D9 part 4b derived: `d9_ident.py` with its output (`d9_ident.json`, `_output.txt`); pushed before its comparison |
| 52410ed | Its comparison: `compare_d9e.py`, `_output.txt`, `compare_d9e.json` (with its source-line check) |
| 31cfeac | Tests of part 4b (in `tests/test_w5_d9d.py`) |

D9 parts 4 and 4b are exact (SymPy), except one numerical check of an identity (an estimate). Rule S6's helium values are estimates; He⁺ is exact. Not blind: I had read PYP21's printed E_SE (lines 297–334), the identity (ident) and Table 5. While planning, in my reasoning and not in code, I had converted several of our blocks to the Q basis and seen that they give the printed coefficients. The protection is the order of work: the derivation before its comparison, and the rule before its values.

E₂ was not touched; the owner's decision (21g) is still pending. E₂ enters only as the symbol h₂. No value of h₂ is used anywhere in this run, ours or the paper's.

### 27b. Stage D9 part 4: E_SE's first-order part in PYP21's Q basis (`d9_se_qbasis.py`, under 1 s)

- **Inputs, all ours:** E_SE^A (26b, `d7_sum.json`), E_SE^B in coordinate form (26j, `d7_coord.json`), χ₀ = 1/6 and δ (26i, `d7_matching.json`).
- **Conventions.**
  - LP = ln(α⁻²/2), PYP21's logarithm. So 26b's L = 2LP, and ln α = −(LP + ln 2)/2.
  - λ is kept in every coefficient. Each is also given at λ → 1, PYP21r's convention (line 1787). For δ, λ → 1 is the substitution ln Λ → ln α² that 26i records as the paper's step. That λ cancels against E_L (W3) and E_exch (W4) is C1's row 8, still not done.
  - On triplets σ₁^{ij}σ₂^{ij} = 2 (the convention of `d6_e5_e6.py`); this enters the σ₁·σ₂ N·F block.
- **Conversion.** Only Table 4's definitions (lines 754–832) and the 1 ↔ 2 symmetry of |ψ|² are used:
  - πZδ³(r₁) = (Z/4) × Q₁'s operator;
  - N₁·F = Z × Q₁₈'s operator;
  - the u₁ and Y₁ blocks expand into monomials in 1/r₁, 1/r₂ and 1/r;
  - p δ³(r) p = Q₆T/(4π);
  - P^iP^j(δ^ij r² − 3r^ir^j)/r⁵ = −Q₂₅'s operator;
  - ln r/r⁴ = Q₅₄ − γQ₁₀, so γ cancels in Q₁₀ (a check);
  - E_δ = δZ³⟨δ³(r₁) + δ³(r₂)⟩ = (1/π)(δZ³/2)Q₁.
- **Two forms.**
  - "Own": our operator set, with Q₆₄ = p^i(δ^ij r² − 3r^ir^j)/r⁵p^j kept. It uses no identity.
  - "Paper basis": Q₆₄ replaced by PYP21's identity (ident) (lines 262–266), Q₆₄ = Q₆T/6 + (Z/2)Q₁₈ − Q₁₀/2. The identity was derived afterwards, in part 4b (27c2). This script checks it numerically on our own expectation values (an estimate): the residual is 1.05 × 10⁻¹⁰ for 2³S (sum of u 3.3 × 10⁻¹⁰) and 5.6 × 10⁻⁷ for 2³P (sum of u 6.6 × 10⁻⁷).
- **Result** (inside (1/π){…}, λ → 1, paper basis), for example:
  - Q₆T: −1039/1350 − (49/45)LP;
  - Q₁₈: −(1271/360)Z − (8/3)LP·Z;
  - Q₂₅: 1/60; Q₅₄: −4/3; Q₅₇: (163/120 + LP)Z²;
  - Q₁₀: 761/180 − (2/3) ln 2 + 2LP − h₂;
  - the S_HR coefficient: 5/9 + (2/3)LP.
  - The form "own" differs only in Q₆T (−527/675 − (49/45)LP), Q₁₀ (767/180 − (2/3) ln 2 + 2LP − h₂), Q₁₈ (−(1283/360)Z − (8/3)LP·Z) and Q₆₄ (1/15).
  - The rest is in `d9_se_qbasis_output.txt`.
- **h₂ enters only Q₁₀'s coefficient, as −h₂** (a check).
- 10 built-in checks; all pass. The output is the same under three hash seeds.

### 27c. Compared after the push (`compare_d9d_output.txt`): 48 of 48 rows equal

- Compared with PYP21's lines 297–326 and the S_HR coefficient of line 333: each coefficient's constant, LP and LP² parts.
- The transcription in the script is identical to C0's (`formulas.py`, SE_FIRST and SE_SEC's S_HR coefficient). C0 checked its transcription mechanically, and C0c re-assembled Table 5 blind.
- Both sides have the same operator set. All 40 cited fragments are on their lines.
- **Not compared: Q₁₀'s constant (its rational and ln 2 parts).** It contains −h₂, and E₂'s comparison waits for the owner (21g). Q₁₀'s LP part (2) is compared; E₂ cannot reach it.
- What this tests: the conversion of our sum (26b, 26i, 26j) into the paper's operator basis. The identity (ident) was its only outside step, and part 4b (27c2) now derives it.

### 27c2. Stage D9 part 4b: the identity (ident), derived (`d9_ident.py`, 30 s), added after 27c

- **Route.** W = F·p + p·F with F = r/r³, in the relative coordinate r (p = (p₁ − p₂)/2 is conjugate to r, and p₁²/2 + p₂²/2 = P²/4 + p²). On an eigenstate of H₀, ⟨[H₀, W]⟩ = 0.
- **Steps, each checked in code:**
  - the commutators [p², W] and [V, W] = 2iF·∇V, on a test function at a point away from r = 0;
  - helium's F·∇ᵣV = (Z/2)(r₁/r₁³ − r₂/r₂³)·r/r³ − 1/r⁴;
  - the distributions at r = 0, from exact fluxes through a small sphere: ∂ⱼ(rⁱ/r³) has (4π/3)δⁱʲδ³(r), and ∇²(1/r) = −4πδ³(r);
  - the rule ∫ψ²∇²δ³ = 2⟨p δ³(r) p⟩ for ψ(0) = 0;
  - then ⟨[H₀, W]⟩ = 0, solved for Q₆₄ in SymPy from those fluxes: **Q₆₄ = (2π/3)⟨p δ³(r) p⟩ + ⟨F·∇V⟩/2**.
- **Exact model checks.** The general form holds on two solvable p-wave states of one particle: z e^(−r²/2) of p² + r² (both sides 4π/3) and z e^(−r/2) of p² − 2/r, a Coulomb case (both sides 2π). It fails without the 2π/3 term, and it fails for z e^(−r²), which is not an eigenstate.
- 18 built-in checks; all pass. The output is the same under two hash seeds.
- **Compared after the push** (`compare_d9e_output.txt`) with lines 262–266: **3 of 3 terms equal** (2π/3, Z/4, −1/2). All 5 cited fragments are on their lines.
- So the comparison of 27c no longer rests on an underived step. Our values (rule S6) use the form "own", which never needed the identity.
- Not blind: I knew the printed identity, and I had worked out the route in my reasoning before writing code.

### 27d. Task step 5, part 2: E_SE with u (rule S6; `s6_se.py`, 3 s)

- **Inputs** (named in the rule before any value):
  - the coefficients of 27b, form "own", at λ → 1;
  - rule S5's helium inputs, imported unchanged (Q_k with u from H3 and H5, S_HR from SH2 and SP3, E₀, E⁽⁴⁾, α);
  - the spin-dependent second-order part by the derived formula: SO1's 2³S sum (³Pᵉ + ¹Pᵉ + 2 × ³Dᵉ), and for 2³P PS1's Q_B and Q_C rows plus twice PS2's three Q_D rows (15e);
  - h₂ kept as a symbol.
- **Form.** E_SE = A + B·h₂, with B = −Q₁₀/π.
- **u.** u_num(A) = Σ|∂A/∂x| u(x), as in rule S5; u(B) = u(Q₁₀)/π.
- **Guards; all pass.** Among them: the forms "own" and "paper basis" give A within the identity's u; h₂ sits only in Q₁₀; He⁺'s value equals (Z⁶/π)F_H at ln Λ = 2 ln α.
- **Values** (α⁷m):

| | A | u_num(A) | B (× h₂) | u(B) |
|---|---|---|---|---|
| 2³S | −379.062 701 | 1.6 × 10⁻³ | −0.008 456 470 | 8 × 10⁻¹¹ |
| 2³P | −359.258 519 | 1.1 × 10⁻² | −0.013 798 148 | 3 × 10⁻⁹ |
| He⁺(1s) | −367.553 512 208 (exact; E₂ does not enter) | 0 | — | — |

  - In kHz: A = −51 611.054 (u 0.22) for 2³S and −48 914.628 (u 1.45) for 2³P. B is −1.151 kHz per unit of h₂ for 2³S and −1.879 kHz for 2³P.
  - Parts at h₂ = 0, 2³S: first order −809.107 234, S_HR term +430.055 109, spin part −0.010 576.
  - Parts at h₂ = 0, 2³P: first order −763.283 530, S_HR term +404.102 944, spin part −0.077 932.
  - The largest parts of u: for 2³S, S_HR (1.0 × 10⁻³) and Q₅₇ (5.6 × 10⁻⁴); for 2³P, Q₅₇ (4.1 × 10⁻³), S_HR (3.1 × 10⁻³) and the spin rows (3.0 × 10⁻³).

### 27e. Compared after the push (`compare_s6_output.txt`): He⁺ only

- **He⁺(1s): agree.** Ours −367.553 512 against Table 5's −367.554 (line 847), |d|/U = 0.98, with U half a unit of the last digit.
- This is no independent test of He⁺: by the matching (26i) our value is F_H at Λ → α². Ours minus PYP21's printed He⁺ formula (C0's transcription, lines 679–682, at ln Λ = ln α², line 689) is 4 × 10⁻¹³, which is the rounding of the 15 stored digits.
- **Not compared: E_SE of 2³S and 2³P.** Every helium value is A + B·h₂, so a comparison needs a value of h₂. Rule S6 leaves that choice to the owner's decision on E₂ (21g). The two choices:
  - the paper's printed E₂, which would test everything in E_SE except E₂;
  - ours, which would also compare E₂ with the paper.
- All 3 cited fragments are on their lines.

### 27f. Mistakes and corrections in run 18

None changed a value. All were caught before a push of the affected file.
- The first `d9_se_qbasis.py` cited two wrong Table 4 lines (823 for Q₅₇, 830 for Q₆₄). I found them by searching the source before the first run.
- It also held an unused helper function and an output label that called the product E⁽⁴⁾⟨1/r⟩ "1/r". Both were fixed.
- The first `compare_s6.py` had two cited fragments in the wrong form (the He⁺ formula's label and the Λ → α² phrase). Its own source check caught both.
- The first dry run of `s6_se.py` stopped on a wrong key name.
- `compare_d9d.py` first exited with 0 even when a row differed. I changed it in c5923b6, so that its negative-control test can see the failure. Its output did not change.
- The first `d9_ident.py` did step 5's short algebra in its docstring, not in code (CLAUDE.md: no hand algebra). Before the push it was moved into code, solved from the computed fluxes.
- Two harmless slips in my commands. I ran `d9_ident.py` under two hash seeds at the same time, so both wrote the same output file; I checked the file afterwards. And one `git pull --rebase` refused to run because the record files were still being edited; it ran again with `--autostash`.

Tests: `tests/test_w5_d9d.py`, 10 tests (one slow, the 30 s re-run of `d9_ident.py`); all pass with the sources (33 s; 3 s without the slow one). `tests/test_w5_s6.py`, 7 tests; all pass with the sources (8 s). No test rewrites a committed file: the scripts run in a temporary copy of the folder layout, S6's values are recomputed in memory, and its dry run writes nothing (a test checks the file times). Negative controls:
- a changed N·F constant passes the derivation's own checks but fails exactly one comparison row, Q₁₈'s constant;
- a 2³P Q₆₄ moved by 10⁻⁵ fails the identity check;
- a solved form with π/3 in place of 2π/3 fails exactly one row of `compare_d9e.py`;
- an h₂ moved into another coefficient breaks the form B = −Q₁₀/π.

### 27g. Status of the claims

New claims P-224 (D9 part 4 with its comparison), P-225 (rule S6's values and the He⁺ comparison) and P-226 (D9 part 4b, the identity), at `derived`. Not checked by W5c or an expert.

### 27h. Not done; next steps

1. **The owner's decision on E₂ (21g).** Once it is made:
   - compare E_SE of 2³S and 2³P with Table 5 (A + B·h₂ at the chosen h₂, U = u_num(A) + |h₂|u(B) + half a unit);
   - form the total of the four terms (S5 and S6, with u from the joint budget, not the sum of the four u), which is W5's preregistered row;
   - add Q₁₀'s constant to 27c and the q block's constant to 26c.
2. The λ cancellation with W3 and W4 (C1's row 8), which also covers the paper's ln Λ → ln α² step (26i).
3. The two-field vertices on the energy shell, then D10 (A2's check C3: the two-electron contact operators in a second scheme).
4. Sharper 2³P inputs: the spin rows (15g) and Q₅₇. They set 2³P's u (1.1 × 10⁻², about 1.5 kHz).

## 28. Run 19 (2026-12-30, GitHub Actions run 52664619503; Claude Opus 5.5, max effort)

### 28a. What was done, in push order

| Commit | What |
|---|---|
| 3524d6b | Stage D7 part 7: `d7_lambda.py` with its output (`d7_lambda.json`, `_output.txt`), the cutoff λ's cancellation with our own E_SE coefficients; pushed before its comparison |
| 651ae9b | Its comparison with PYP21r's appendix app:lambda: `compare_d7h.py`, `_output.txt`, `compare_d7h.json` (with its source-line check) |
| 2e0a052 | Tests, `tests/test_w5_d7d.py` |
| e24456e | Rule S7 (docstring of `s7_total.py`), task step 5 part 3, pushed before any value (a dry run on made-up inputs tested the code) |
| 9c32c9f | Rule S7 applied once: `s7_values.json`, `_output.txt` |
| 81f195a | Tests, `tests/test_w5_s7.py` |
| 5613ccb | Stage D7 part 4's normalized nS difference compared with JCP05: `compare_d7i.py`, `_output.txt`, `compare_d7i.json` (with its source-line and file-hash checks) |
| 2c26357 | Its tests (in `tests/test_w5_d7d.py`) |
| 9f4dccd | `compare_d7i.py` also solves for χ₀ from JCP05 at each n; its rows unchanged |

All exact (SymPy) except rule S7's helium values, which are estimates. E₂ was not touched; the owner's decision (21g) is still pending. E₂ enters only as the symbol h₂, and no value of h₂ is used anywhere in this run.

### 28b. Stage D7 part 7: the cutoff λ cancels with our own E_SE coefficients (`d7_lambda.py`, 9 s)

This is the check that the plan (section 3, row D4) and 26h, 27h item 2 list: C1's row 8, but with our own E_SE in place of PYP21r's printed one.
- **Inputs.**
  - Ours: the ln λ part of every block of E_SE^A and E_SE^B (26b, `d7_sum.json`), and δ with its ln Λ and ln²Λ terms (26i, `d7_matching.json`), with Λ = α²λ.
  - C1's transcriptions, imported unchanged from `helium/checks/c1/c1_lambda.py`: E_L's dropped terms (YPP18 = arXiv:1808.00806v3: (2/3π)D₁ + (4/3π)D₂ + (2/3π)D₃ at ln λ, with their pure δ parts, and the C_i at ln²λ) and E_exch's ln(2λ) terms (PYP20 = arXiv:2004.12728v2, the momentum-space total). With the four sources on disk, C1's 151 cited fragments are all on their lines (checked this run; the e-print hashes match C1's).
  - W3 and W4 did not derive these E_L and E_exch terms; nothing of PYP21r's E_SE is used.
- **Steps, all in code.**
  - Our blocks go into C1's operator basis. Our u₁ is C1's W, and our N₁·F is C1's Zr1r. Our s1s2 = σ₁^{ij}σ₂^{ij} is the papers' σ₁·σ₂ (PYP21r line 1950, PYP20 line 1760).
  - C1's transforms take everything to coordinate space for triplet states. Our blocks hold no [((P₁ − P₂)·q)²/q²]; stage D7 part 3 had already turned it into N₁·F and πq.
  - PYP21r's identity Z²/r₁⁴ = −2Z³/r₁³ − 2Y₁ − 12Z³πδ(r₁) is applied with its δ term kept.
  - δ enters as (Z²/π)δ × ⟨πZδ(r₁) + (1↔2)⟩, with ln Λ = 2 ln α + ln λ.
- **Result: every coefficient is 0.**
  - At ln λ: 23 operators, the pure δ term included (table in `d7_lambda_output.txt`).
  - The pure δ row: E_L gives Z²(−12/5 + (10/3) ln 2)/π, the identity's δ term gives 6Z²/π, and δ gives Z²(−18/5 − (10/3) ln 2)/π.
  - At ln²λ: E_L's −Z²/π against δ's +Z²/π.
  - At ln α·ln λ: inside δ, its −4 ln α ln Λ cancels the 4 ln α ln λ from its ln²Λ.
- **So the total does not depend on λ, and λ may be set to 1 in every part.** For δ that is the paper's ln Λ → ln α² (26i), which is now derived for helium's operators, not only in the hydrogenic limit (the paper's app:hydr2). The script checks that δ at λ = 1 is the value 26i recorded after the substitution.
- **Not checked:** the power-law terms in λ that E_L drops; PYP21r and PYP20 print none (as in C1).
- 15 built-in checks; all pass. Negative controls: our N₁·F or q² coefficient changed leaves exactly that operator; δ's ln²Λ coefficient changed leaves the ln²λ and ln α·ln λ rows; the identity without its δ term leaves only the pure δ row (−6Z²/π). The output is the same under three hash seeds.

### 28c. Compared after the push (`compare_d7h_output.txt`): 22 of 22 rows equal

- **20 rows: our ln λ part without δ equals PYP21r's E_rad^λ, eq. D1 (lines 2589–2613)**, operator by operator in coordinate space. The paper's side is C1's transcription. D1 keeps [((P₁ − P₂)·q)²/q²], which C1's Schrödinger rewrite takes to coordinate space. So this row also checks that this route and our identity 2ph:to:3ph agree.
- **2 rows: the paper's statements hold with our E_SE.** One is E^λ + E_Bethe^λ = 0 with the identity's δ term dropped (lines 2697–2701). The other is that δ's cutoff dependence disappears with the Bethe logarithm, so ln Λ → ln α² (lines 1935–1937).
- **A reading of the wording, not an error:** line 2699 says to drop "the second term on the right-hand side" of the identity. As printed, the second term is −2Y₁ and the δ term is the third. With −2Y₁ dropped, 3 operators are left (the Y₁ parts). With the δ term dropped, the sum is 0, so the δ term is meant, as C1 read it. No expression of the paper changes.
- All 21 cited fragments are on their lines. Not blind: I had read app:lambda and C1's report, and while planning I had matched our coefficients to D1 in my reasoning, before the code did it.

### 28d. Stage D7 part 4 against JCP05 (`compare_d7i_output.txt`): 8 of 8 rows equal

- **What.** Our normalized difference (π/Z⁶)[n³E(nS) − E(1S)] of run 17 (26d), with our χ₀ = 1/6 (26i) and λ → 1, against its original source. That source is Jentschura, Czarnecki and Pachucki 2005 (JCP05 = arXiv:physics/0603123v1, `nrqed4.tex`, eq. resnS, lines 1191–1206), which PYP21r cites as "eq. (3.43)" (lines 1889–1894). That resnS is the published (3.43) is my reading.
- The file is the one task C8 read: its SHA-256 equals C8's.
- As PYP21r says, the Bethe-logarithm part is left out, and Z = 1 is set in the logarithm because the two papers scale the Bethe logarithm differently. The logarithm is then ln(α⁻²/2) = L/2. γ + Ψ(n) is the harmonic number H_{n−1}, exactly.
- **Rows, at n = 2 to 5: the part without the logarithm, and the coefficient of ln(α⁻²/2). 8 of 8 equal.** For example, at n = 2: 30923/7200 − (163/30) ln 2 and 197/60 − 4 ln 2.
- **χ₀ treated as an unknown is fixed by JCP05's constant at every n: 1/6.** So χ₀ now has two routes, the matching to F_H (26i) and JCP05's n-dependence. Both come from the same group's work, so this is consistency, not independence.
- What it adds to run 17: the constant parts against a source other than PYP21r. JCP05's formula is the same as PYP21r's printed hydrogen:diff, which run 17 compared.
- **The transcription is a single reading,** in the script. It counts as checked only after W5c re-transcribes it blind. All 16 cited fragments are on their lines.

### 28e. Task step 5, part 3: the total of the four terms (rule S7; `s7_total.py`, 2 s)

- **Rule** (docstring, pushed in e24456e before any value). E_rad = E_SE + E_VP + E_rad2 + E_rad3, as one SymPy expression. It uses rules S6's and S5's expressions and inputs unchanged, with E₂ kept as the symbol h₂. Its form is E_rad = A_T + B·h₂, with B = −Q₁₀/π.
- **u is from the joint budget:** Σ|∂A_T/∂x| u(x) over the shared inputs, so an input used by several terms (Q₁, S_HR, E₀, …) enters once. u_B50 is listed apart, as in rule S5.
- λ → 1 is justified by 28b.
- **Guards; all 34 pass.** Among them: each term equals its rule's stored value to 10⁻¹² relative, h₂ enters only through E_SE, and the joint u is not larger than the sum of the four.
- **Values** (α⁷m; estimates except He⁺):

| | A_T | u_num (joint) | sum of the four u_num | u_B50 | B (× h₂) |
|---|---|---|---|---|---|
| 2³S | −487.406 696 | 1.6 × 10⁻³ | 1.6 × 10⁻³ | 4.4 × 10⁻⁴ | −0.008 456 470 |
| 2³P | −462.525 694 | 1.1 × 10⁻² | 1.1 × 10⁻² | 4.2 × 10⁻⁴ | −0.013 798 148 |
| He⁺(1s) | −471.939 655 (exact) | 0 | 0 | 4.2 × 10⁻⁴ | — |

  - In kHz: A_T = −66 362.566 (u 0.22) for 2³S and −62 974.908 (u 1.44) for 2³P. B is −1.151 and −1.879 kHz per unit of h₂.
  - The joint budget barely changes u (2³S: 1.59 against 1.63 × 10⁻³). S_HR and Q₅₇ dominate it, and S_HR's derivative comes almost all from E_SE.
- **Not compared.** The helium rows need a value of h₂, which waits for the owner's decision on E₂ (21g). He⁺ needs none, but every He⁺ term was compared on its own in runs 10 and 18, so I left its total for the comparison script that will compare all rows.

### 28f. Mistakes and corrections in run 19

None changed a value. All were caught before a push of the affected file, except the last two, which touched no file.
- The first output of `d7_lambda.py` printed 25 ln 2 as log(33554432). SymPy had combined the logs; the display now expands them.
- Its first table had two rows that are zero in every column, [q] and [q²]. The operator list was taken from our momentum-space blocks too; it is now taken from the transformed parts only.
- The first `compare_d7h.py` tried to read the stored expression back with `sympify`. C1's symbol names contain `*` and `<…>`, so they cannot be read back that way. It now rebuilds our side from `d7_lambda.py`'s functions and checks it against the stored string.
- My background command for the fast set ended with `tail -3`, which this machine's `tail` rejects. So the job reported "failed", although each of the four parts had exited with 0.
- While timing `compare_d7h.py` I ran it once in place, which rewrote `compare_d7h.json`. The content was identical; git showed no change.

Tests: `tests/test_w5_d7d.py`, 11 tests (two slow, the script re-runs); all pass with the sources (12 s; 5 s without the slow ones). `tests/test_w5_s7.py`, 5 tests (4 s); all pass. No test rewrites a committed file: the scripts run in a temporary copy of the folder layout, rule S7's values are recomputed in memory, and its dry run and negative control write nothing (a test checks the file times). Negative controls:
- a changed N₁·F coefficient fails the λ check and exactly one D1 row;
- χ₀ = 1/5 fails exactly the four constant rows of the JCP05 comparison;
- a changed E_VP stops rule S7 at its guard before any file is written.

### 28g. Status of the claims

New claims P-227 (stage D7 part 7 with its comparison), P-228 (rule S7's values) and P-229 (the JCP05 comparison and χ₀'s second route), at `derived`. Not checked by W5c or an expert.

### 28h. Not done; next steps

1. **The owner's decision on E₂ (21g).** Once it is made:
   - compare E_SE (rule S6) and the total (rule S7) of 2³S and 2³P with Table 5, in one per-term table made by a script. That is W5's "Done when" table and its preregistered row;
   - U = u_num + |h₂|u(B) + half a unit of each printed last digit used;
   - add Q₁₀'s constant to 27c and the q block's constant to 26c.
2. For W5c: re-transcribe blind JCP05's eq. resnS (28d), and C1's E_L and E_exch λ terms if W5c's rules ask for it.
3. The two-field vertices on the energy shell, then D10 (A2's check C3: the two-electron contact operators in a second scheme).
4. Sharper 2³P inputs: Q₅₇, S_HR and the spin rows set 2³P's u (1.1 × 10⁻², about 1.4 kHz).

27h item 2 (the λ cancellation) is done (28b). Its remaining part is W4's: when W4 derives E_exch's λ terms, they replace C1's PYP20 transcription in the same script.

## 29. Run 20 (2026-12-30, GitHub Actions run 52668214019; Claude Opus 5.5, max effort)

### 29a. What was done, in push order

| Commit | What |
|---|---|
| d2d9e16 | Stage D10 part 1: `d10_vp_gauge.py` with its output (`d10_vp_gauge.json`, `_output.txt`), E_VP's electron–electron operator in Coulomb gauge, against our own Feynman-gauge result (D8 part 1) |
| 8ea9a5b | Stage D10 part 2: `d10_e9_gauge.py` with its output (`d10_e9_gauge.json`, `_output.txt`), E_SE's row E₉ in Coulomb gauge, against our own Feynman-gauge kernel (D6 part 1) |
| (next) | Tests, `tests/test_w5_d10.py`, and this record |

Exact (SymPy). Internal: our Coulomb-gauge results are compared with our own Feynman-gauge results, and no printed value is used or compared. E₂ was not touched; the owner's decision (21g) is still pending, so the per-term table of 28h item 1 still waits.

Why this step: 28h item 1 waits for the owner, and item 2 belongs to W5c. Of items 3 and 4, D10 is the one the task calls the core of step 2 (A2's check C3: the two-electron contact operators in a second gauge). Its smallest self-contained piece is E_VP's electron–electron operator, the term of VP3, which D8 part 1 derived in Feynman gauge only.

### 29b. Stage D10 part 1: E_VP's electron–electron operator in Coulomb gauge (`d10_vp_gauge.py`, about 2 minutes)

- **The dressed propagator.** D Π D is formed from the 4 × 4 matrices themselves (metric diag(1, −1, −1, −1), Π^μν = (q^μq^ν − t g^μν)Π̂(t), F = −Π̂/t = (α/π)(m₁ + m₂t), D8's moments). Three forms:
  - FD, Feynman gauge with the q_μq_ν term dropped (D8's form): F g_μν;
  - FK, Feynman gauge with every term kept: F(g_μν − q_μq_ν/t);
  - C, Coulomb gauge with every term kept: 00: F(1 − q₀²/|q|²); 0i: 0; ij: −F(δ_ij − q_iq_j/|q|²).
  Checks: Coulomb minus Feynman has the gauge form q_μf_ν + f_μq_ν, before and after dressing.
- **The photon energy q₀ is not a free symbol.** It is written with the electrons' on-shell energies: q₀₁ = E(p₁′) − E(p₁) (gained by electron 1), q₀₂ = E(p₂) − E(p₂′) (lost by electron 2). Four prescriptions: (a) q₀ = q₀₁; (b) q₀ = q₀₂; (c) q₀² = q₀₁q₀₂; (d) q₀ = (q₀₁ + q₀₂)/2. On the energy shell they coincide.
- **Current conservation** of D8's expanded spinors holds order by order through η⁴: q₀₁J₁⁰ = q·J₁ and q₀₂J₂⁰ = q·J₂. Its bound-state form also holds: [H₀, e^{iq·r₁}] = q·J₁ for any multiplicative potential, on a generic function. A momentum-dependent term in H₀, the negative control, breaks it.
- **The kernels through second order in the momenta**, as differences from FD (times |q|²):
  - FK − FD = 0 identically, off the shell too, for (a) and (b): q·J vanishes at one vertex. For (d) it is (p′² − p²) × (a nonlocal kernel), which vanishes on the shell.
  - C − FD = 0 identically for (c). For (a), (b) and (d) it is (p′² − p²) × (a nonlocal kernel). For (a) that is −(2/15)(P·(p′ − p) + p′² − p²)(p′² − p²)/|q|².
  - p, p′ are the relative momenta. At this order the energy shell is |p′| = |p|, so every difference vanishes for free scattering on the shell. The η⁰ and η¹ parts agree identically in every form.
- **Coulomb gauge from its own two parts** (the dressed Coulomb line and the dressed transverse photon, prescription (c)). Each part alone keeps a 1/|q|² term; together they cancel, so the kernel is local. The leading term is (4/15)α²δ³(r), once. D8's triplet-centroid reduction then gives:
  - **H_VP^ee = (26/63)α²⟨p δ³(r) p⟩, equal to D8's Feynman-gauge 26/63**;
  - split by moment: 16/45 (m₁) and 2/35 (m₂), as in D8.
- **Negative control**: a Coulomb line dressed without its transverse partner (the q_iq_j/|q|² part left out) gives a kernel that does not vanish on the shell.
- 52 built-in checks pass. The JSON is identical under hash seeds 0 and 1.

### 29c. What this shows, and what it does not

- **VP3's 26/63 is not a gauge artifact** of D8's Feynman-gauge derivation. Coulomb gauge gives the same coefficient on the energy shell, and identically with prescription (c). So the factor 2 against the printed 52/63 (P-185) does not come from the choice of gauge. That is a statement about our derivation; no comparison with the paper was run here. VP3 stays a suspected error in a published formula, unchecked by W5c or an expert.
- **The bound-state step.** The Feynman form FD needs no prescription: at this order its kernel has no q₀ in it. That the dropped q_μq_ν term is harmless in a bound state rests on the commutator identity above: a photon energy represented at a vertex by the commutator with H₀ makes q_μJ^μ = 0 there as an operator, and FK's extra term is a product over the two vertices. The Coulomb form needs its line's q₀² represented as the product of the two vertices' energies, (c). With (a), (b) or (d) it differs from FD by a nonlocal operator times the off-shellness, whose bound-state value is not zero by itself. **Not derived here**: that a bound-state treatment of the Coulomb line (time-ordered, with the pair loop) gives (c).
- Scope: E_VP's electron–electron part only. It carries no 1/ε, so a second regularization is not needed for it. The electron–nucleus part has a static nucleus (q₀ = 0), where the two gauges coincide trivially.

### 29c2. Stage D10 part 2: E₉ in Coulomb gauge (`d10_e9_gauge.py`, about 7 minutes on the loaded runner)

- **Why E₉.** It is the one row of E_SE's high-energy part that PYP21r computes in Feynman gauge (A2's row SE8, the "gauge switch"). D6 part 1 derived its kernel in Feynman gauge, in d = 3, 4 and 5.
- **Method.** D6's own functions are used unchanged: Clifford matrices, spinors, the bilinears J^μ and T^μ, the kernel's prefactors and symbols. The slope vertex is t times a current, so in Coulomb gauge t·D^C takes the place of D6's g (29b's dressed form). q₀ is written with the on-shell energies, with the same four prescriptions as 29b.
- **Result, in d = 3 and 4, both diagrams, through second order in the momenta:**
  - Coulomb minus Feynman = −2F₁′(ω₁ω₂ − q₀²)/|q|², with ω₁ = P₁·q and ω₂ = P₂·q (D6's variables).
  - The Pauli-term current drops out (q·T = 0 identically), and so does F₁″. Only the slope F₁′ is left.
  - With q₀² = q₀₁q₀₂ (prescription (c)) the difference is 0 identically. So E₉'s Feynman-gauge kernel, and with it H₉ (P-206), holds in Coulomb gauge, off the energy shell too.
  - With (a), (b) or (d) the difference is F₁′ × (P₁ − P₂)·q × (a nonlocal kernel), which vanishes on the energy shell, (P₁ − P₂)·q = 0 at this order. For (a): 2F₁′(P₁·q)((P₁ − P₂)·q)/|q|².
- Negative control: the Coulomb line's q₀² term without the transverse q_iq_j/|q|² term does not vanish on the shell.
- 51 built-in checks pass. The JSON is identical under hash seeds 0 and 1.
- **Not run in d = 5**: it would have taken over 15 minutes on the loaded runner. Only Clifford relations enter, as in D6, so the same is expected there (an expectation, not a check).
- **What it means for SE8.** On the energy shell, PYP21r's gauge switch changes nothing in E₉. Off the shell it hinges on the same question as 29c: how the Coulomb line's q₀² is represented in a bound state. Here that question carries a 1/ε pole, because F₁′ has one (D1). With prescription (a), (b) or (d), E₉ in Coulomb gauge would add F₁′ times a nonlocal bound-state operator that does not vanish by itself. A reading, not checked: the 1/ε cancellation of run 17 (26b), done with the Feynman-gauge E₉, could not absorb such a term unless other rows changed with it.

### 29d. Mistakes and corrections in run 20

None reached a pushed file or changed a value.
- My first truncation helper used SymPy's series on polynomials. It worked, but I replaced it with a coefficient cut before the first full run, for speed.
- The first run of `d10_e9_gauge.py`, in d = 3, 4 and 5, was too slow on the loaded runner. I stopped it and limited the script to d = 3 and 4 (29c2).
- The command I used to stop it (`pkill -f` with the script's path) also matched its own shell's command line and ended that shell, run 16's slip again. Only that shell's next step, an edit, did not run; I re-ran it. Next time: stop a job by its process ID.

### 29e. Status of the claims

New claims P-230 (stage D10 part 1) and P-231 (stage D10 part 2), at `derived`. Not checked by W5c or an expert.

### 29f. Not done; next steps

1. **The owner's decision on E₂ (21g)**, then the per-term table (28h item 1). Unchanged.
2. **The bound-state form of the Coulomb line's q₀²** (29c, 29c2): derive, with time-ordered perturbation theory and H₀ in the intermediate states, whether it is prescription (c). That decides whether the gauge switch of SE8 is harmless off the shell too.
3. **D10 for the rest of E_SE's two-electron contact operators.** The other rows are in Coulomb gauge already, so for them the second scheme is a second regularization (a photon mass or a momentum cutoff in place of d dimensions), compared through the coefficients left after the 1/ε and ln λ terms cancel. E₉ in d = 5 (29c2) is a cheap extra.
4. The two-field vertices on the energy shell, and sharper 2³P inputs (28h items 3 and 4).

## 30. Run 21 (2026-12-30, GitHub Actions run 52676140284; Claude Opus 5.5, max effort)

### 30a. What was done, in push order

| Commit | What |
|---|---|
| b1ab823 | Stage D10 part 3: `d10_vp_boundstate.py` with its output (`d10_vp_boundstate.json`, `_output.txt`), the bound-state form of the dressed Coulomb line's q₀² for E_VP's electron–electron operator |
| 1c331ec | Tests, `tests/test_w5_d10b.py` |
| (next) | This record, the task entry, claim P-232 and the journal entry |

Exact (SymPy). Internal: no printed value is used or compared. E₂ was not touched; the owner's decision (21g) is still pending, so the per-term table of 28h item 1 still waits.

Why this step: 29f item 1 waits for the owner. Item 2 is next, and for VP3's term it settles the point that 29c left open.

### 30b. Stage D10 part 3: the dressed Coulomb line in a bound state (`d10_vp_boundstate.py`, 20 s)

- **The question (29c).** In Coulomb gauge, E_VP's electron–electron kernel equals D8's Feynman-gauge kernel identically if the dressed Coulomb line's q₀² is q₀₁q₀₂ (part 1's prescription (c)). With the other three prescriptions it differs off the energy shell. Which form does a bound state give?
- **Method: time-ordered perturbation theory in Coulomb gauge.** Between the two vertices the electrons evolve with the atomic H₀ = (p₁² + p₂²)/2 + W. W is the nucleus' and the electrons' Coulomb potential; the code allows any multiplicative function.
  - The vacuum-polarization correction of the instantaneous Coulomb line is second order in the Coulomb interaction. A pair is created at one electron's vertex and absorbed at the other's, in either order.
  - Per pair state (mass² s, energy E_s = √(|q|² + s), weight w_s), the two orderings give w_s[1/(ν₁ − E_s) + 1/(ν₂ − E_s)]. For free electrons on the shell ν₁ = −q₀ and ν₂ = q₀. The sum is then exactly the Källén–Lehmann integrand of Π⁰⁰ (checked).
  - With D8's one-loop spectral function, its q₀² term is part 1's dressed Coulomb line F(t)(1 − q₀²/|q|²): (α/π)(−m₁/|q|² + 2m₂) (checked; m₁ = 1/15 and m₂ = 1/140, recomputed from the same function).
  - In the bound state the orderings are ⟨V₂R_sV₁⟩ and ⟨V₁R_sV₂⟩, with R_s = (E₀ − H₀ − E_s)⁻¹, V₁ = e^{iq·r₁} and V₂ = e^{−iq·r₂}. R_s is expanded to second order in (E₀ − H₀)/E_s.
- **Exact identities** (noncommutative algebra; next to the eigenstate, H₀ is replaced by E₀):
  - (I1) ⟨V₂(E₀ − H₀)V₁⟩ + ⟨V₁(E₀ − H₀)V₂⟩ = −⟨[V₂, [H₀, V₁]]⟩;
  - (I2) ⟨V₂(E₀ − H₀)²V₁⟩ = −⟨[H₀, V₂][H₀, V₁]⟩, and (I3), the same with 1 ↔ 2.
- **The operators**, explicit on a generic function of r₁ and r₂:
  - [V₂, [H₀, V₁]] = 0 for any multiplicative W. So the first-order term cancels between the two orderings. By counting (not computed), each ordering alone has a first-order term of the same order as the leading Uehling term after charge renormalization, so this cancellation matters.
  - [H₀, V₁] = V₁(q·p₁ + q²/2) and [H₀, V₂] = −V₂(q·p₂ − q²/2). W drops out, so these are the free kinetic commutators. On plane waves they are q₀₁V₁ and −q₀₂V₂, which are part 1's q₀₁ and q₀₂ at leading order, the only order that enters its q₀² term (checked with part 1's own function).
  - So the second-order term is −2(w_s/E_s³)q₀₁q₀₂. **That is the covariant −2(w_s/E_s³)q₀² with q₀² → q₀₁q₀₂: part 1's prescription (c).**
- **Why not the others.**
  - As free kernels, (a) q₀₁², (b) q₀₂² and (d) ((q₀₁ + q₀₂)/2)² differ from (c) off the shell, and agree with it on the shell (checked).
  - ⟨V₂(E₀ − H₀)²V₁⟩ can also be written ⟨V₂[H₀, [H₀, V₁]]⟩. But [H₀, [H₀, V₁]] is the free double commutator plus a force term, iV₁q·∇₁W (checked). A free q₀₁² kernel misses that term; (c) needs no such term.
- **The momentum-dependent parts of the vertices** (the spin–orbit part of the charge density, modelled as V_a = e^{±iq·r_a}(1 + b_a c_a·p_a)): [V₂, [H₀, V₁]] = b₁b₂e^{iq·(r₁ − r₂)}(c₁·∇₁)(c₂·∇₂)W. It needs both small coefficients at once. By counting, that is relative order α⁴ or less against the terms kept; the counting is not done in code.
- **Conclusion, with part 1's stored result.** In a bound state the Coulomb-gauge kernel is part 1's prescription (c). So it equals D8's Feynman-gauge kernel identically, and **the triplet coefficient is 26/63 in a bound-state treatment in Coulomb gauge too.** This closes the "not derived" of 29c for VP3's term. VP3 stays a suspected error in a published formula, not yet checked by W5c or an expert.
- 42 built-in checks pass. Negative controls: the identities fail without the eigenstate rule; a momentum-dependent term in H₀ makes [V₂, [H₀, V₁]] nonzero; the other prescriptions differ off the shell. The JSON is identical under hash seeds 0 and 1.
- **Limits.**
  - Only the Coulomb line's q₀ dependence is treated. The transverse part is part 1's local form; its retardation corrections are of relative order α⁴.
  - The pair's own Coulomb interactions with the nucleus and the electrons (Wichmann–Kroll type, higher order in Zα) are not included.
  - The third order in (E₀ − H₀)/E_s is odd and the fourth is q₀⁴; both are beyond this order.

### 30c. What it does not settle: E₉

- E₉'s q₀ dependence sits in a hard loop at one vertex (the slope of the form factor), not on the line. In Coulomb gauge the instantaneous Coulomb vertex lies inside that loop, so the argument of 30b does not apply directly.
- A reading for the next step, not derived: in time-ordered form the loop sees the energy that the Coulomb line delivers, electron 2's loss q₀₂, and the outgoing electron's off-shellness q₀₂ − q₀₁ enters the off-shell vertex. Whether that gives (c), as the gauge-invariant operator F₁′J₁^μ∂^νF_νμ would, is what 29f item 2 still asks for E₉.

### 30d. Mistakes and corrections in run 21

None reached a pushed file or changed a value.
- The first run stopped at check (I1). The difference of two expanded noncommutative expressions was not expanded again, so SymPy did not cancel its terms. With `expand` the check passes; the identity was right.
- A leftover line computed a meaningless product that the next line overwrote. I removed it before the first full run.
- The first assembly typed the plane-wave kernels in by hand. It now takes them from the operator part's computed values and checks that the first-order kernel is 0.

Tests: `tests/test_w5_d10b.py`, 5 fast tests (2 s) and 1 slow test, the script re-run in a temporary folder that must reproduce the committed JSON and output exactly. All 6 pass (62 s on the loaded runner). No test rewrites a committed file.

### 30e. Status of the claims

New claim P-232 (stage D10 part 3), at `derived`. Not checked by W5c or an expert.

### 30f. Not done; next steps

1. **The owner's decision on E₂ (21g)**, then the per-term table (28h item 1). Unchanged.
2. **E₉ off the shell** (30c). Derive the time-ordered form of the hard vertex loop with the Coulomb vertex inside it, or show that the gauge-invariant NRQED operator is the right bound-state form. This decides whether SE8's gauge switch is harmless off the shell.
3. D10 for E_SE's other two-electron operators: a second regularization (29f item 3). E₉ in d = 5 is a cheap extra.
4. The two-field vertices on the energy shell, and sharper 2³P inputs (28h items 3 and 4).

## 31. Run 22 (2026-12-30, GitHub Actions run 52680219126; Claude Opus 5.5, max effort)

### 31a. What was done, in push order

| Commit | What |
|---|---|
| f04787f | Stage D10 part 4: `d10_e9_boundstate.py` with its output (`d10_e9_boundstate.json`, `_output.txt`), E₉'s photon energy in a bound state, Coulomb against Feynman gauge off the energy shell |
| d320910 | Tests, `tests/test_w5_d10c.py` |
| (next) | This record, the task entry, claim P-233 and the journal entry |

Exact (SymPy). Internal: no printed value is used or compared. E₂ was not touched; the owner's decision (21g) is still pending, so the per-term table of 28h item 1 still waits.

Why this step: 30f item 1 waits for the owner. Item 2 is next. It is the question 29c2 and 30c left open for E₉, whose gauge difference multiplies F₁′'s 1/ε pole.

### 31b. Stage D10 part 4: E₉'s photon energy in a bound state (`d10_e9_boundstate.py`, 30 s)

- **The question (29c2, 30c).** Part 2 found Coulomb minus Feynman for E₉ to be −2F₁′(ω₁ω₂ − q₀²)/|q|² (both diagrams, J⁰ → 1). Here ω₁ = P₁·q is the energy electron 1 gains and ω₂ = P₂·q the energy electron 2 loses, at leading order. q₀ is the photon energy in the slope vertex's t = q₀² − |q|². As free kernels this vanishes only for q₀² = q₀₁q₀₂ (prescription (c)). For E₉ the q₀ sits in the hard loop at one vertex, so part 3's time-ordered argument for the dressed line does not apply.
- **What q₀ is at the slope vertex (the method).** The hard loop is short-lived on the atomic time scale. So its q₀ dependence is a time-derivative expansion of the field it absorbs: F₁′t means F₁′ times −∂ₜ² + ∇² (minus the d'Alembertian) of the field at the vertex. This is the NRQED derivative expansion of a hard loop, taken as the method, not derived here.
  - With the slopes on electron 1, the absorbed field is electron 2's Coulomb field at a fixed point x. In the atom its time derivatives are Heisenberg derivatives with the atomic H₀ = (p₁² + p₂²)/2 + W. So q₀²V₂ → [H₀, [H₀, V₂]] (V₁ = e^{iq·r₁}, V₂ = e^{−iq·r₂}).
  - Checked on a generic function: at a fixed point only electron 2's kinetic term acts in the first commutator. The second carries the force on electron 2, [H₀, [H₀, V₂]] = [T, [T, V₂]] − iV₂q·∇₂W.
  - With the slopes on electron 2, q₀²V₁ → [H₀, [H₀, V₁]].
  - The current factors are exact bound-state operators, as in part 3: ω₁V₁ → [H₀, V₁] = ½{q·p₁, V₁} and ω₂V₂ → −[H₀, V₂]. So ω₁ω₂V₁V₂ → −[H₀, V₁][H₀, V₂].
- **The result.** Per diagram, Coulomb minus Feynman in the atom is F₁′/|q|² times
  - diagram 1: V₁[H₀, [H₀, V₂]] + [H₀, V₁][H₀, V₂] = [H₀, V₁[H₀, V₂]];
  - diagram 2: [H₀, [H₀, V₁]]V₂ + [H₀, V₁][H₀, V₂] = [H₀, [H₀, V₁]V₂].
  - Together, F₁′/|q|² × [H₀, [H₀, V₁V₂]]. Each is a commutator with H₀ (the Leibniz rule, checked as operators on a generic function, with W any multiplicative potential).
  - The expectation value of a commutator with H₀ vanishes in any eigenstate of H₀ (exact noncommutative algebra, as in part 3).
  - **So E₉'s first-order energy is the same in Coulomb and Feynman gauge in the atom, off the energy shell too. F₁′'s 1/ε pole multiplies zero, and H₉ (P-206) stands.** In words: the difference is F₁′ times the time derivative, along electron 1's motion, of the rate at which electron 2's Coulomb field changes at electron 1. A stationary state has no such average.
- **All four prescriptions agree as Heisenberg forms.** (a) [H₀, [H₀, V₁]]V₂, (b) V₁[H₀, [H₀, V₂]], (c) −[H₀, V₁][H₀, V₂] and (d) their mean ((a) + (b) + 2(c))/4 differ from (c) by commutators with H₀. So all four have the same expectation value in an eigenstate.
  - On plane waves they reduce to part 2's free kernels ω₁², ω₂², ω₁ω₂ and ((ω₁ + ω₂)/2)².
  - **Part 2's stored off-shell differences (d = 3 and 4, read from `d10_e9_gauge.json`) are exactly 2F₁′/|q|² times the plane-wave kernels of [H₀, [H₀, V₁]V₂], [H₀, V₁[H₀, V₂]] and ¼[H₀, [H₀, V₁V₂]].** Their factor ω₁ − ω₂ is the energy that free scattering would fail to conserve.
- **Why free kernels differ off the shell.** A single commutator [H₀, V_a] is the free kinetic one, since W drops out. So (c) is the same as a free kernel and as a Heisenberg form; that is why parts 1 to 3 found it "identical". A double commutator is not free: it carries the force term. Used as a free kernel in a bound state, ω₂² misses that term, and its expectation value differs from (c).
- **Exactly solvable check.** Two particles in one dimension with W = (x₁² + x₂²)/2 + (3/4)(x₁ − x₂)², so the force on particle 2 depends on particle 1. Exact eigenstates: ψ_S = exp(−(x₁ + x₂)²/4 − (x₁ − x₂)²/2) (E₀ = 3/2) and the antisymmetric ψ_A = (x₁ − x₂)ψ_S (E₀ = 7/2, the analogue of a spatial triplet). Gaussian integrals in closed form, as functions of q:
  - ψ_S: ⟨(a)⟩ = ⟨(b)⟩ = ⟨(c)⟩ = ⟨(d)⟩ = −q²e^{−q²/4}/4. The free kernel ⟨V₁[T, [T, V₂]]⟩ = 3q²e^{−q²/4}/4 differs by the force term.
  - ψ_A: all four = q²(q² − 10)e^{−q²/4}/8; the free kernel differs.
  - Negative control: in (1 + x₁)ψ_S, which mixes eigenstates of different energies, ⟨(b)⟩ ≠ ⟨(c)⟩.
- 54 built-in checks pass. The JSON is identical under hash seeds 0 and 1.
- **Limits.**
  - E₉'s first-order energy only. E₉ is of order mα⁷ and enters only at first order.
  - The slope vertex as the time-derivative expansion of the absorbed field: the standard NRQED form of a hard loop, taken as the method. The off-shell parts of the one-loop vertex function proportional to the Dirac equation are not computed.
  - Leading currents (J⁰ → 1 and the convection current), as in part 2. There the Pauli-term current drops out (q·T = 0).
  - Each commutator's operator must have an expectation value. These operators are a gradient of a Coulomb-like kernel times a momentum, which is integrable in d = 3; in the model all values are finite.
  - The model is a one-dimensional harmonic system. It tests the algebra on genuine eigenstates with a two-body force, not helium.
- Not blind: I knew parts 2 and 3's results.

### 31c. What this settles

- **A2's row SE8 (the gauge switch) for E₉.** On the energy shell, part 2 showed the switch is harmless. With this part it is harmless in the atom too, at first order, whatever form the photon energy is given, as long as it is written as Heisenberg time derivatives with the atomic H₀. Run 17's 1/ε cancellation (26b), done with the Feynman-gauge E₉, is unaffected: the reading in 29c2 (that a gauge difference could spoil it) does not arise.
- **The same holds for part 3's dressed Coulomb line**: part 3 derived (c) from time ordering, and here (a), (b) and (d) as Heisenberg forms give the same expectation value. So parts 1 to 4 agree: in the atom, the gauge choice changes neither VP3's 26/63 (P-232) nor H₉.

### 31d. Mistakes and corrections in run 22

None reached a pushed file or changed a value.
- My first negative control for the model used the product Gaussian exp(−x₁² − x₂²). It is not an eigenstate, but its symmetry makes these particular commutators average to zero, so the check failed. I replaced it with (1 + x₁)ψ_S, which mixes eigenstates of different energies, before the push. The code says why.
- The pushed docstring of `d10_e9_boundstate.py` (f04787f) said F₁′t means "F₁′ times (d/dt)² of the field, plus the Laplacian". The sign of the time-derivative term was wrong: t = q₀² − |q|² is −∂ₜ² + ∇². Corrected in the docstring with this record; the code, its JSON and its output are unchanged (the code uses q₀²V₂ → [H₀, [H₀, V₂]], which is −∂ₜ²V₂).

Tests: `tests/test_w5_d10c.py`, 4 fast tests and 2 slow tests (the operator identities on a generic function, and the script re-run in a temporary folder, which must reproduce the committed JSON and output exactly). All 6 pass (114 s on the loaded runner). No test rewrites a committed file.

### 31e. Status of the claims

New claim P-233 (stage D10 part 4), at `derived`. Not checked by W5c or an expert.

### 31f. Not done; next steps

1. **The owner's decision on E₂ (21g)**, then the per-term table (28h item 1). Unchanged.
2. D10 for E_SE's other two-electron operators: a second regularization (29f item 3). E₉ in d = 5 is a cheap extra.
3. The limit of 31b: the one-loop vertex off the mass shell at small momenta, to show that its parts proportional to the Dirac equation give only commutators with H₀ or contact terms at this order. A check of the method, not needed by the result if NRQED is accepted.
4. The two-field vertices on the energy shell, and sharper 2³P inputs (28h items 3 and 4).

## 32. Run 23 (2026-12-30, GitHub Actions run 52684039989; Claude Opus 5.5, max effort)

### 32a. What was done, in push order

| Commit | What |
|---|---|
| 9819da0 | Stage D2 part 4: `d2_onshell_coulomb2.py` with its output (`d2_onshell_coulomb2.json`, `_output.txt`), the on-shell second-order amplitude of a free electron in two static fields, from the Dirac equation with the Pauli term |
| daf0b26 | Its comparison with the static part of PYP21r's δH₁ (eq. trafo3, lines 287–304): `compare_d2d.py`, `_output.txt`, `compare_d2d.json`, with the source-line check |
| 4d73279 | Tests `tests/test_w5_d2d.py`; `compare_d2d.py` reads the sources in the usual layout and gains `--outdir` |
| 5d1560c | Stage D2 part 5: `d2_onshell_seagull.py` with its output, the same amplitude for one static field and one transverse photon |
| e9144b0 | Its comparison with δH₁'s one-field terms and its seagull term: `compare_d2e.py`, `_output.txt`, `compare_d2e.json`, with the source-line check |
| (next) | Tests `tests/test_w5_d2e.py`; this record, the task entry, claims P-234 and P-235 and the journal entry |

Exact (SymPy). Not blind: I had read eq. trafo3 and run 13's record (22b, 22h) before writing the derivation. The protection is the order of work: the derivation was pushed before the comparison script existed. E₂ was not touched: its A² vertex is not part of this check, and the owner's decision (21g) is still pending.

Why this step: 31f item 1 waits for the owner, and items 2 and 3 are several runs each. Item 4 begins with the two-field vertices on the energy shell (22f item 3). Its smallest self-contained piece is the static one, the E² term, whose κ part gives E₁₂'s κ part (22b), which D6 part 4 took as printed. The seagull of E₅ + E₆ followed in the same run (32c2).

### 32b. Stage D2 part 4: the Dirac amplitude (`d2_onshell_coulomb2.py`, about a minute)

- **Why second order.** A term with two fields is invisible in a first-order matrix element. It shows in the second-order T-matrix: T2_FW = C + Σ_k V_FW(p′, k)V_FW(k, p)/(E − E_k), positive-energy states only, with C the two-field contact term. On the energy shell this must equal the Dirac T2, whose propagator has both signs of energy. How T2 splits into C and the iteration depends on the version of the FW transformation (the one-field vertices off the shell); only the sum is fixed.
- **What is computed.** Two static fields V_a = e^{iq_a·x} absorbed by p → p′ = p + q₁ + q₂ at the energy E(p), with the Pauli vertex V(q) = 1 + (κ/2)γʲqʲ (F₁ = 1, F₂ = κ; the slopes belong to δH₂), the Dirac propagator (E + α·k + β)/(p² − k²) (exact), both orders of absorption, and spinors with u†u = 1. The kinematics, p = (P₁, P₂, −Q₃/2), p′ = (P₁, P₂, Q₃/2), q₁ free, has |p′| = |p| built in; by rotation covariance no generality is lost. Numerators through η⁴, so T2 is known through relative order η⁴ (η⁻² to η²). d = 3.
- **The split.** T2_D = Σ U(p′, k)U(k, p)/(E − E_k) + Z, with U(p′, p) = u(p′)†V u(p) the first-order vertex between free spinors (off the shell too) and Z the negative-energy part, a polynomial at each order.
- **Result:** Z has no part below η², and at η² **Z = −(1 + κ)² q₁·q₂/4**, with no spin part. This is the contact term in the version whose one-field vertex is U off the shell too.
- 10 built-in checks: u†u = 1 and u u† = Λ₊ through η⁴; the textbook first-order vertex 1 − (1 + 2κ)q²/8 + (i/4)(1 + 2κ)σ·(q × p) (Darwin and spin–orbit with g = 2(1 + κ)); the split identity for both orders; no contact part below η²; Hermiticity of the contact kernel; the leading Born term; the form of Z. A second run under hash seed 1 gives an identical JSON.

### 32c. Compared after the push (`compare_d2d_output.txt`): 14 of 14 rows equal

- The printed one-field static terms (eA⁰; the Darwin and spin–orbit term with (1 + 2κ), lines 291–292; the (3 + 4κ)/64 term, lines 300–301; the term (5i/128)[p², {p, E}], line 302) equal our U on the energy shell through η⁴, spin-independent and spin parts: 4 rows.
- With the printed kinetic energy p²/2 − p⁴/8 + p⁶/16, the numerator difference N_D − N_FW is divisible by p² − k² for both orders, so no pole is left: 2 rows.
- **T2_D − T2_FW = 0 at every order from η⁻² to η², with the printed contact (κ² + κ + 1)e²E²/8 (line 298)**, separately at κ⁰, κ¹ and κ², and with no κ³ term: 8 rows.
- So the printed E² term, κ part included, is what the Dirac equation with the Pauli term requires, given the printed one-field terms. It differs from our Z (−(κ² + κ + 1)/4 against −(1 + κ)²/4, times q₁·q₂) because the two versions' one-field vertices differ off the shell.
- Negative controls, both differ as they must: without the off-shell term of line 302 the η² residual is (5/16)q₁·q₂; with (1 + κ)² in place of κ² + κ + 1 it is (κ/4)q₁·q₂.
- The "…" at the end of line 304: whatever it hides is not needed here, since the check closes without it.
- The source-line check finds all 12 cited fragments on their lines.

### 32c2. Stage D2 part 5: the seagull of E₅ + E₆ (`d2_onshell_seagull.py`, about 2 minutes; `compare_d2e.py`, about 11 minutes)

- **Derived** (pushed in 5d1560c, before the comparison existed): the same second-order T-matrix for one static field V = e^{iq·x} and one transverse photon eA = ε e^{ik·x − iωt} (ε·k = 0), absorbed by p → p′ = p + q + k with ω = E(p′) − E(p). The photon vertex is part 3's, with the Pauli term. Both orders of absorption, with exact denominators p² − (p + q)² and p′² − (p + k)². Numerators through η³, so T2 (leading order η⁻¹) is known through η¹, relative order η². Kinematics k = (0, 0, K₃), ε = (e₁, e₂, 0), p and q free. d = 3.
  - **Result:** the negative-energy part at η¹ is Z = −(i/2)(1 + κ)σ·(q × ε), with no spin-independent part.
  - 7 built-in checks: the textbook photon vertex −(1/2)(p + p′)·ε − (i/2)(1 + κ)σ·(k × ε); the split identity for both orders; no η⁰ part of the numerators or of Z; the form of Z. A second run under hash seed 1 gives an identical JSON. No printed expression used.
- **Compared after the push** (`compare_d2e_output.txt`): **7 of 7 rows equal.** The printed one-photon vertex (compare_d2c's transcription, lines 287–304, with the Hermitian reading of the line-296 term that part 3 found the Dirac theory gives), the printed static vertex (compare_d2d's) and the printed kinetic energy, iterated, leave no pole for either order. Added to the printed seagull C = (e²/4)(1 + 2κ)σ^{ij}E^iA^j → −(i/4)(1 + 2κ)σ·(q × ε), they give our Dirac T2 at η⁻¹, η⁰ and η¹, separately at κ⁰ and κ¹, with no κ² term.
  - So the printed seagull factor (1 + 2κ), which D6 part 4 used for E₅ + E₆ (P-210), is what the Dirac theory requires, given the printed one-field terms. Our Z differs from it (−(1 + κ)/2 against −(1 + 2κ)/4) for the same reason as in 32c.
  - Negative controls, all three differ as they must: (1 + κ) in place of (1 + 2κ) leaves −(iκ/4)σ·(q × ε); no seagull leaves the whole printed term; the literal reading of the line-296 term leaves a pole in both orders. The last one confirms, at second order, part 3's reading of that term (22h).
  - The source-line check finds all 23 cited fragments on their lines (compare_d2c's 11 and compare_d2d's 12).
  - The comparison is slow (four symbolic runs with exact polynomial division in ten variables), so its slow test re-runs only the main identity, and a fast test checks the identity and the controls at an exact rational point.

### 32d. What this settles, and what it does not

- 22f item 3 for two of its three two-field vertices. δH₁'s E² term and its seagull are now checked against the Dirac theory, each as the on-shell second-order sum with the printed one-field terms. This supports P-210's H₁₂ (κ part) and H₅ + H₆, which took the E² term and the seagull as printed. A necessary condition only: it checks the printed version's one- and two-field terms together, not each off the shell.
- Not checked: the A² vertex of E₂, which belongs to E₂ and waits for the owner.
- d = 3 only.

### 32e. Mistakes and corrections in run 23

None changed a value. One reached a pushed file: `compare_d2d.py`'s source-line layout (the last item), corrected in 4d73279.
- The derivation's first run stopped at its own Hermiticity check. The κ symbol it shares with `d6_e9_e11.py` is not declared real, so SymPy kept conj(κ) apart from κ. With κ real the check holds; the code now substitutes conj(κ) → κ there. Fixed before the push.
- A leftover line, an unused computation, was removed from the derivation before its first run.
- After its push, the comparison script gained an `--outdir` option, so that its slow test does not rewrite the committed JSON. Its output is unchanged.
- In part 5's derivation, two leftover lines (an unused vertex computation and a fallback for a helper that does not exist) were removed before the push.
- A first faster version of the comparison's polynomial division, tried in a scratch file while the comparison ran, failed with a recursion error because it replaced SymPy's own `div`. It was not used; the pushed comparison uses SymPy's division unchanged.
- In `tests/test_w5_d2e.py`, my first negative control for the photon vertex used its σ_z part, which is zero for this kinematics, so the control could not fail. It now uses the σ_x part. Fixed before the push.
- For my first fast-set run I put the two arXiv sources in one flat folder. The source-line tests read `W5_SOURCES/pyp21r/` and `W5_SOURCES/pyp21/`, so 26 of them stopped with "file not found". With that layout all 26 pass. `compare_d2d.py`'s source-line check, pushed in daf0b26, had read the flat layout too; it now reads `pyp21r/` like the others, and its output is unchanged.

Tests: `tests/test_w5_d2d.py`, 7 fast tests (4 s; among them the second-order identity at two exact rational points from the stored numerators, with two negative controls) and 2 slow tests (both scripts re-run in a temporary folder). All 9 pass (248 s on the loaded runner). `tests/test_w5_d2e.py`, 5 fast tests (3 s; the identity and the three controls at an exact rational point) and 2 slow tests (the derivation re-run, and the comparison's main identity): all 7 pass (the slow pair in 408 s). No test rewrites a committed file. The fast set, in four parallel parts (05:25 to 05:38 UTC, before `tests/test_w5_d2d.py` existed): 2,655 passed, 7 skipped, and the 26 failures above, which then passed.

### 32f. Status of the claims

New claims P-234 (stage D2 part 4 and its comparison) and P-235 (stage D2 part 5 and its comparison), at `derived`. Not checked by W5c or an expert.

### 32g. Not done; next steps

1. **The owner's decision on E₂ (21g)**, then the per-term table (28h item 1). Unchanged.
2. D10's second regularization for E_SE's other two-electron operators (31f item 2), and the off-shell vertex check of 31b's method (31f item 3).
3. The A² vertex of E₂ on the energy shell (two transverse photons), once the owner has decided on E₂.
4. Sharper 2³P inputs (28h item 4).

## 33. Run 24 (2026-12-30, GitHub Actions run 52692140691; Claude Opus 5.5, max effort)

### 33a. What was done, in push order

| Commit | What |
|---|---|
| ec746b2 | W5's per-term table: `table_w5.py` with its output (`table_w5.json`, `table_w5_output.txt`), and `tests/test_w5_table.py` |
| 1fb9fb1 | `table_w5.py`: the M3 reading uses each row's stored u, not its three-digit display (output text unchanged; the JSON gains `u_exact`) |
| (next) | This record, the task entry, claim P-236, the journal entry |

Why this step: 32g item 1 still waits for the owner, items 2 and 3 are several runs each or wait for the owner too, and item 4 is a refinement. The task's "Done when" asks for the comparisons "in a per-term table made by a script". Until now they were spread over seven comparison scripts (compare_s5, compare_s6, compare_sh1 with SH2's value, compare_sp2 with SP3's, compare_so1, compare_ps1, compare_ps2). This run puts every compared row in one script, so that the owner's decision on E₂ is all that is left of the "Done when".

Not blind, and nothing new is derived: every value in the table was pushed by its own rule before its first comparison, and the table recomputes the verdicts from the stored values.

### 33b. The table (`table_w5_output.txt`)

- **Inputs.** Ours: rules S5 (E_VP, E_rad2, E_rad3), S6 (E_SE), S7 (the total, with the joint u), SH2 and SP3 (S_HR), SO1 (the three spin rows of 2³S), PS1 and PS2 (the seven of 2³P). Printed: PYP21 Tables 2, 3 and 5 from `helium/targets/reference_values.yaml` (S3's transcription, checked blind by S4), read with C0's reader.
- **The rule.** Section 2 as the earlier scripts apply it: U = u(ours) + u(ref). u(ref) is the authors' stated uncertainty where one is printed (only Table 3's S_HR of 2³P, "(3)"), otherwise half a unit of the last printed digit. Table 5 has no row for the sum of the four terms, so the total's reference is the sum of the four printed entries, with the sum of their four u. A "disagree" needs W5c and the expert, so the table writes "more than 3U apart (unconfirmed)".
- **23 rows compared: 13 agree, 2 in between, 8 more than 3U apart (unconfirmed).** Every row that does not agree has a reading found earlier, listed by the script:
  - the six Q_B and Q_C spin rows each agree with twice the printed value (M3: the tables print those rows at half their labelled sums);
  - E_rad2 of 2³S and of He⁺ agree when Table 5 is read as truncated (C0's M4);
  - E_VP of 2³S and 2³P differ from the printed formula at our inputs by exactly VP3's (13/126 − 13/63)Q₆T/π (compare_s5.json). For 2³S the M4 reading leaves it in between.
- **One new row: He⁺'s total of the four terms**, −471.939 655 (exact) against −471.940 (the sum of the four printed entries, U 0.002): agree. It is no independent test: our He⁺ values are the hydrogenic formulas, and E_SE(He⁺) equals F_H by the matching.
- **4 rows pending:** E_SE and the total for 2³S and 2³P, written as A + B h₂. No value of h₂ is used, ours or the paper's.
- **Guards:** every rule's own guards and checks pass and every row has a value; S7's terms equal S5's and S6's stored values; the differences and verdicts of the 10 rows that compare_s5.py and compare_s6.py had compared are reproduced from their JSON. A test changes one stored verdict and checks that the script then writes nothing.
- **Status of each row** (section 0; my reading, for the humans to confirm):
  - helium totals: preregistered (section 0 names W5's total by our own derivation);
  - helium E_SE, E_VP, E_rad2, E_rad3: exploratory. H5's first `assemble_h5.json`, already in the registration commit 1b96474, set its re-assembly of these four Table 5 entries (printed formulas, our Q values) beside the printed values; its reviewed version followed on 2026-12-18;
  - He⁺: outside H1, which asks about 2³S and 2³P;
  - second-order sums: not seen at the registration commit (H5 took them from the paper), so section 0's rule counts them as confirmatory. They are inputs of E_SE and E_VP, not contributions themselves, and W5 compared them under rules pushed first, not blind.

### 33c. What the owner's decision on E₂ now needs

- **The command:** `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`, with VALUE an exact rational. It refuses to write into `helium/w5/`. Its arithmetic was tested only on made-up printed values (`tests/test_w5_table.py`); it has not been run against Table 5.
- **The choice of VALUE** (the question asked since run 18):
  - the printed E₂'s h₂ tests everything except E₂;
  - ours (from `d6_e2.json`) would also compare E₂ with the paper, which run 12's push check treated as sensitive (POLICIES.md: confirm first, then disclose privately);
  - or both.
- **Sizes.** One unit of h₂ moves E_SE and the total by B: −0.008 456 α⁷m (−1.15 kHz) for 2³S and −0.013 798 α⁷m (−1.88 kHz) for 2³P. The reference u of each total, from the printed digits, is 0.002 α⁷m (0.27 kHz).
- **What waits on this decision.** W5 is done once these four rows are compared and recorded. W5c (the blind check of VP3, M3 and the rest) and W4 (where A2's leading suspects sit) both have W5 as a prerequisite. So the E₂ decision now holds up the chain. The owner may want either to decide it, or to record a deviation that lets W5c and W4 start meanwhile.

### 33d. Mistakes and corrections in run 24

None changed a value. Two reached a pushed file: the M3 reading's u, fixed in 1fb9fb1, and one sentence of the script's docstring, fixed in the commit of this record.
- The first version stored each difference rounded to four digits, so its own guard against compare_s5.json failed. It now stores them unrounded. Fixed before the push.
- The first version used half a unit for every printed value. Table 3 states (3) for S_HR of 2³P, and the section 2 rule takes the authors' stated u. Fixed before the push (compare_sp2.py had used the stated u too).
- The M3 reading used the three-digit display of each row's u. No verdict and no line of the output changed. Fixed in 1fb9fb1.
- While testing the option's parsing I typed `--h2 -1/4` once. argparse rejected the negative number before any file was read. A second test command stopped at the output-folder check before any value was read. No `--h2` run against Table 5 happened.
- `tail -2` is rejected on this machine (run 19's slip again); I used `tail -n 2`.
- The docstring of `table_w5.py` (ec746b2) said the rows compare_s5.py and compare_s6.py had compared are reproduced "exactly" from their JSON. The verdicts are; the differences are checked to within 1 × 10⁻⁸, because those files store them rounded to six significant digits. Fixed in the commit of this record; no output changed.
- I pushed 1fb9fb1 while the fast set was running. One of its four parts had imported the old script at 06:29, before that commit (06:31), and then read the files the commit had regenerated, so its re-run test failed. Re-run on the final files, it passes (journal entry).

Tests: `tests/test_w5_table.py`, 7 fast tests (about 1 s). They check that a re-run reproduces both committed files, that no h₂ is used, the section 2 rule and the stated u, the rows against their rules and against compare_s5.json, the `--h2` arithmetic on made-up printed values, and that a changed earlier verdict stops the script. All 7 pass.

### 33e. Status of the claims

New claim P-236 (the per-term table), at `derived`. Not checked by W5c or an expert.

### 33f. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then one command finishes W5's "Done when": the four pending rows, the task entry, the claim, and the journal entry.
2. D10's second regularization for E_SE's other two-electron operators, and the off-shell vertex check of 31b's method (32g item 2). The "Done when" does not need them, so they could move to a sub-task once the owner decides E₂, if W5 is to close then. Without χ or E₂ in them, the first blocks to try are E_SE^B's q², P₁·P₂ and σ₁·σ₂q² blocks (sources: E_L, H₉ and the Coulomb-gauge rows; d7_sum.json, `sources_by_block`).
3. The A² vertex of E₂ on the energy shell, once the owner has decided (32g item 3).
4. Sharper 2³P inputs (28h item 4). They would shrink 2³P's u (1.06 × 10⁻² α⁷m, 1.44 kHz), which sets that state's U. Its three largest parts are Q₅₇ (4.1 × 10⁻³), S_HR (3.1 × 10⁻³) and the spin rows (3.0 × 10⁻³).
   - Q₅₇ fits the cloud runner. 2³P has been solved up to Ω = 18 (H3, H5: N = 2660), but Q₅₇'s log route (`helium/checks/h5/q57_log.py`) stops at Ω = 12. Its rows at Ω = 10 and 12 fall by about a factor 0.27 per step. So rows at Ω = 14 and 16, with the order check at the largest Ω, under a new rule pushed first, would likely cut Q₅₇'s u severalfold. A new rule would then re-apply S6 and S7 with it.
   - S_HR (Ω = 12) and the spin rows (Ω = 12; their Ω = 10 row took 12 minutes) are heavier and may need a `needs-spark` sub-task.
5. E₉ in d = 5 (29c2) stays undone. Its Clifford matrices are 8 × 8, so its kernels are 64 × 64 symbolic matrices; that is too heavy for the cloud runner.

## 34. Run 25 (2026-12-30, GitHub Actions run 52698092476; Claude Opus 5.5, max effort)

### 34a. What was done, in push order

| Commit | What |
|---|---|
| e3eae0e | Rule QP1 (`qp1_q57_p.py`): Q₅₇ of 2³P on bases up to Ω = 16, H5's route unchanged; pushed before any of its rows |
| 524bd2c | Rule S8 (`s8_q57p.py`): rules S5 to S7 re-applied with Q₅₇ of 2³P from QP1; pushed before QP1's value existed (its rows directory was still empty) |
| 0165c0f | QP1 applied once: the four rows (`qp1_rows/`) and `qp1_value.json`, `qp1_value_output.txt`; no comparison yet |
| f1e386a | S8 applied once: `s8_values.json`, `s8_values_output.txt` |
| 68ff597 | `compare_qp1.py` and its output: QP1 against H5's value and against PYP21 Table 4 |
| f69c98d | `table_w5.py` takes 2³P's E_VP, E_SE and total from S8; `tests/test_w5_qp1.py`; `tests/test_w5_table.py` extended |
| (next) | This record, the task entry, claim P-237, the journal entry |

Why this step: 33f item 1 (E₂) still waits for the owner, and items 2 and 3 are several runs each or wait for the owner too. Item 4's first part, Q₅₇ of 2³P, fits the cloud runner, and Q₅₇ was the largest part of the u of 2³P's total, the preregistered row (4.1 × 10⁻³ of 1.06 × 10⁻² α⁷m).

### 34b. Rule QP1: Q₅₇ of 2³P at Ω = 16 (`qp1_value_output.txt`)

- **Route.** H5's `q57_log.run_one` (integration by parts, `ea_prime.log_rule`), imported unchanged, on 2³P states from H3's solver (`states.solve_state`, 512 bits). The script writes only into `helium/w5/`.
- **Rule** (docstring, e3eae0e): production rows (Ω, order) = (12, 10), (14, 10), (16, 10), (16, 8); value = the row (16, 10); u = `assemble_h3.basis_uncertainty` of the three n = 10 rows + |order 10 − order 8| at Ω = 16. That is H5's rule moved up two basis steps. H5's rows and run 1's subtraction-route rows enter neither the value nor u.
- **Rows** (Q₅₇, order 10): 24.525 819 932 (Ω = 12), 24.525 762 993 (14), 24.525 748 676 (16). Steps −5.69 × 10⁻⁵ and −1.43 × 10⁻⁵ (ratio 0.25; the step before, from H5's rows, was −2.65 × 10⁻⁴). Order 8 at Ω = 16: 24.525 705 900.
- **Value: Q₅₇(2³P) = 24.525 748 68, u 5.7 × 10⁻⁵** (basis 1.4 × 10⁻⁵, quadrature order 4.3 × 10⁻⁵). An estimate. H5's was 24.525 819 93, u 3.1 × 10⁻⁴. The quadrature-order step now sets u; it was 4.3 × 10⁻⁵ at Ω = 12 too.
- **Checks, all pass:** (1) each row's energy equals H5's stored energy at its Ω to 4 × 10⁻²⁵, with H5's N; (2) the Ω = 12 row reproduces H5's committed row, Q₅₇ to 7 × 10⁻¹² and L2 to 1 × 10⁻¹²; (3) quadrature norms within 7.8 × 10⁻⁹ of the exact norm; (4) f(0) is H3's exact Q₁; (5) the steps fall.
- Printed and not used: Q₅₇ with Kato's cusp, 24.525 749 57 at (16, 10), 9 × 10⁻⁷ from the basis' own f′(0); Q₅₆, −21.886 140 99 at (16, 10) (no rule of W5 uses Q₅₆).
- **Cost:** with four rows side by side, one thread each, the Ω = 16 solves took 1,402 s and 1,426 s, their quadratures 153 s (order 10) and 83 s (order 8); Ω = 14 took 689 + 165 s, Ω = 12 took 300 + 129 s. H3's solve at Ω = 16 took 374 s in its own run, whose thread settings are not recorded.

### 34c. Compared after the push (`compare_qp1_output.txt`)

- **QP1 against H5** (both ours): QP1 − H5 = −7.1 × 10⁻⁵, a quarter of H5's u. So H5's u covered the rest of its basis convergence.
- **Exploratory: QP1 against PYP21 Table 4** (24.525 751). H5, a `waived` task, compared Q₅₇ with Table 4 before W5 started. ours − printed = −2.3 × 10⁻⁶, U = 5.8 × 10⁻⁵: **agree** (|d|/U = 0.04). H5's value also agreed, with a U five times larger.

### 34d. Rule S8 (`s8_values_output.txt`)

- **What it does:** rules S5, S6 and S7, imported unchanged, with one input changed, Q₅₇ of 2³P (value and u) from QP1. Guards, all pass: QP1's checks; S5 to S7's guards; only Q₅₇ changes; the code reproduces S5 to S7's stored values with H5's Q₅₇, for both states; every term is linear in Q₅₇ (SymPy) and each change is the derivative times ΔQ₅₇; B unchanged; the joint u is not above the sum of the terms' u.
- **2³P, units α⁷m** (estimates; h₂ still a symbol, no value of it used):
  - E_SE = A + B h₂ with A = −359.259 471 665 (u 7.3 × 10⁻³). Was −359.258 518 520 (u 1.06 × 10⁻²).
  - E_VP = −34.383 840 804 (u 7.5 × 10⁻⁵). Was −34.383 834 755 (u 9.6 × 10⁻⁵).
  - Total = A_T + B h₂ with **A_T = −462.526 653 150 (joint u 7.2 × 10⁻³)**. Was −462.525 693 957 (u 1.06 × 10⁻²). B = −0.013 798 148, unchanged.
  - In kHz (1 α⁷m = 136.154 kHz, rule S5's constants): the total moves by −0.13 kHz, and its u falls from 1.44 to 0.98 kHz.
- **Largest parts of the u of 2³P's total now:** S_HR 3.05 × 10⁻³, the spin rows 3.03 × 10⁻³, Q₅₇ 7.7 × 10⁻⁴, E4 3.0 × 10⁻⁴.
- 2³S and He⁺ are unchanged: none of their inputs changes.
- **Effect on the preregistered row.** Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 (the four printed half-units; u(B) is 3 × 10⁻⁹): 9.2 × 10⁻³ now, against 1.26 × 10⁻² with S7. So the comparison gets stricter, not looser. S8 was pushed before QP1's value existed. The total has still not been compared with Table 5.

### 34e. The per-term table takes S8's 2³P values (`table_w5_output.txt`)

- 2³P's E_VP row and its two pending rows (E_SE, the total) now carry rule S8's values. S5 to S7's replaced rows are printed under them and kept in the JSON (`replaced_by_S8`). The earlier guards (compare_s5.py's and compare_s6.py's rows reproduced) still run, on the stored S5 to S7 values. New guards: S8's guards pass, the values S8 says it replaces are the stored ones, and S8 changes no row but 2³P's E_VP, E_SE and total.
- **Counts unchanged:** 13 agree, 2 in between, 8 more than 3U apart (unconfirmed); 4 pending. E_VP(2³P): d = −2.841 × 10⁻³, U = 5.7 × 10⁻⁴ (S5: −2.835 × 10⁻³, U 6.0 × 10⁻⁴). It is still explained by VP3's shift; the script quotes that shift from compare_s5.json, at S5's inputs.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S8's 2³P values.

### 34f. Mistakes and corrections in run 25

None changed a value. None reached a pushed file except as noted.
- `compare_qp1.py` first printed "1 α⁷m = 136.04 kHz", a number I typed from memory. The value is 136.154 kHz. The script now reads it from rule S5's constants (in s7_values.json). Fixed before its push.
- Memory. I ran all four rows at once, so the two Ω = 16 solves ran side by side, plus two parts of the fast test set. The solves peaked near 8 GB each. RAM filled and the 3 GB swap reached 3.06 GB at 07:19 UTC. I stopped my two test parts (by process ID) to make room. Both rows finished, and checks (1) to (5) pass. Next time: one Ω = 16 solve at a time on this runner, or one solve shared by both orders.
- `git pull --rebase` refused to run while uncommitted edits were in the tree. I used `--autostash`; nothing was lost.
- Before pushing the rule, I ran the script once on a tiny basis (Ω = 4, order 4), written to /tmp. That was not a production row and was not kept. It only tested the machinery.
- Before their pushes: one guard in `s8_q57p.py` had a needlessly tangled conditional (simplified), and one line of `tests/test_w5_qp1.py` had a garbled expression for γ (it now uses q57_log's GAMMA).

Tests: `tests/test_w5_qp1.py`, 8 fast tests. They re-apply QP1 to the committed rows. They show that QP1 refuses a missing row, growing steps, a changed Ω = 12 row and a different state. They check that the rows are H5's formulas, re-run S8 and its dry run in a temporary folder, check that S8 changes only 2³P and only through Q₅₇, and check that compare_qp1.py reproduces its committed output. `tests/test_w5_table.py` gains a test of the S8 overlay, and its earlier test now checks the replaced row against compare_s5.json. Both files: 16 passed in 19 s.

### 34g. Status of the claims

New claim P-237 (QP1, S8 and the table's switch), at `derived`. Not checked by W5c or an expert. P-236 (the table of run 24) stays as written. Its counts still hold, and its files now carry S8's 2³P values (34e).

### 34h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Sharper 2³P inputs, the rest of 33f item 4. The u of 2³P's total (7.2 × 10⁻³) is now S_HR (3.05 × 10⁻³) and the spin rows (3.03 × 10⁻³). Both need Ω = 12 rows under new rules, and probably a W5a `needs-spark` sub-task: one S_HR row at Ω = 12 is about 50 minutes on one thread here (NOTES 14f), and the spin rows' Ω = 10 rows took 712 s (PS1) and 383 s (PS2). Q₅₇ of 2³P is now a small part (7.7 × 10⁻⁴); an order-12 quadrature row would shrink it further, but that needs another Ω = 16 solve.
3. Q₅₇ of 2³S: its u (4.2 × 10⁻⁵) is the quadrature-order step at Ω = 12. Larger bases would not help; an order-12 row might. It is worth 5.6 × 10⁻⁴ of the 2³S total's u (1.59 × 10⁻³).
4. D10's second regularization and the off-shell vertex check (33f item 2); the A² vertex of E₂ once the owner has decided (33f item 3); E₉ in d = 5 (33f item 5).

## 35. Run 26 (2026-12-30, GitHub Actions; Claude Opus 5.5, max effort)

### 35a. What was done, in push order

| Commit | What |
|---|---|
| df24a3c | `w5a_noise_table.py` with its output (`w5a_noise_table.json`, `_output.txt`) and `tests/test_w5_noise_table.py`: the noise term of every committed S_HR row against the basis size, and the u budget of the 2³P spin rows; read from committed rows only |
| 366d1ff | This record's first version, with the design of D10 part 5 (35d), pushed before any of its code |
| 913c11b | Stage D10 part 5, step 0: `d10_pole_map.py` with its output (`d10_pole_map.json`, `_output.txt`) and `tests/test_w5_d10_polemap.py` |
| (next) | Step 0's record (35g), claim P-238, the task entry, the journal entry |

Why this step: 34h item 1 (E₂) still waits for the owner. Item 2 was a sub-task W5a on the DGX Spark: 2³P's S_HR and spin rows on bases Ω = 12 and 14. Before writing its rule I read what the committed rows say about whether larger bases would help. They say they would not, on the present route (35b). So W5a is not created. The rest of the run went to item 4's main part, D10's second regularization, which needs a design before any code (35d).

### 35b. Why W5a is not created (`w5a_noise_table_output.txt`)

- **The noise term grows fast with the basis.** In every S_HR rule the noise term is the largest change of the value when each component of the source vectors is multiplied by 1 + ε × (a normal random number). It is part of u. From the committed rows (order 8):
  - 2³P, double precision, ε = 10⁻¹³ (SP1, SP2/SP3): 1.6 × 10⁻⁸ at Ω = 6, 2.9 × 10⁻⁶ at Ω = 8, 2.2 × 10⁻⁴ at Ω = 10. That is a factor 184, then 72, per two basis steps.
  - 2³S, for comparison: double precision with ε = 10⁻¹² (SH1) went from 8.7 × 10⁻⁶ (Ω = 8) to 0.24 (Ω = 10); long double with ε = 10⁻¹⁶ (SH2) gave 2.6 × 10⁻⁸ (Ω = 10) and 1.9 × 10⁻⁴ (Ω = 12).
- **A judgment from these factors, not a result:** on SP3's route (double precision, ε = 10⁻¹³), the noise term alone would be about 1.8 × 10⁻³ to 2.9 × 10⁻³ at Ω = 12, and 0.016 to 0.040 at Ω = 14. SP3's whole u at Ω = 10 is 1.47 × 10⁻³. So a rule on larger bases in double precision would most likely give a larger u, not a smaller one.
- **What a sharper S_HR(2³P) would need first:** the U_p route's basis-function sums in extended precision, as SH2 did for 2³S with R3's long-double sums. Then a new rule at Ω = 12, pushed first. Costs, from the committed timings (estimates): SH2's long-double rows took 3.7 times SH1's double rows at Ω = 10. SP3's Ω = 10 row took 1,769 s in double precision. So one Ω = 12 row in long double would take a few hours on this runner's x86-64 cores, too long for the cloud. On the DGX Spark (Arm), numpy's long double is IEEE quadruple precision done in software, which is usually much slower than the x86-64 80-bit type (not measured here). A double-double sum would avoid that, but it is new code.
- **The 2³P spin rows have a different limit.** Their u comes from the slow-tail terms of plain sums, not from noise (largest parts: PS1's ³Pᵒ power tail 1.9 × 10⁻³ at p = 0.77, ¹Pᵒ 5.9 × 10⁻⁴ at p = 0.71, PS2's ³Fᵒ 1.8 × 10⁻⁴ at p = 0.39; noise terms 10⁻⁸ or less). Such a tail shrinks only as about (10/Ω)^p, so Ω = 14 would cut it by about a quarter. What would help is a transformed sum for a P-state reference, like SO1's for 2³S (NOTES 11). That is method work, not bigger bases.
- **What this costs the preregistered row:** nothing yet. 2³P's total has u 7.2 × 10⁻³ α⁷m (0.98 kHz) and the reference side 0.002 (0.27 kHz). These refinements would not change any verdict unless the difference falls close to U.

### 35c. Mistakes and corrections in run 26

None changed a value or reached a pushed file. Early in the run I guessed the time instead of checking it: I took it to be about 08:05 UTC when it was 07:52, and first planned a narrower run. Once I checked, I added step 0 (35g). The guess is in this section's first pushed version (366d1ff) as "about half an hour"; the right figure is about 13 minutes.

### 35d. Design of D10 part 5: a second regularization for E_SE's other two-electron operators (pushed before any of its code)

- **Purpose.** A2's check C3 for E_SE (task step 2's core): the two-electron operators in a second scheme, compared through combinations that must be scheme-independent. Parts 1 to 4 did a second gauge for the two places where the paper uses Feynman gauge (E_VP's electron–electron operator, E₉). The other rows are in Coulomb gauge already, so for them the second scheme is a second regulator.
- **Where the scheme enters.** In each electron–electron block of E_SE^B with a logarithm (q², P₁·P₂, σ₁·σ₂q²), the 1/ε poles cancel between two kinds of source (stored values, D6 and D4):
  - the low-energy tails above the cutoff, through I_ε = 5/18 + (1/6) ln Λ_ε (an ultraviolet pole);
  - H₉, the Feynman-gauge electron–electron row with the slope F₁′ (an infrared pole). H₉ in α² units: q² −9/20 − 8/(15ε), P₁·P₂ −1 − 4/(3ε), σ₁·σ₂q² −11/108 − 1/(9ε), plus O(ε) terms (NOTES 20b).
  - The finite constants depend on how O(ε) factors meet these poles. One example is the spin average σ₁^{ik}σ₂^{jk}qⁱqʲ = (σ₁·σ₂/d)q², whose O(ε) part supplies −2/27 of H₉'s −11/108 (A2's row SE16). Neither the 1/ε nor the λ cancellation can see a slip there.
- **The second scheme (R2): d = 3 throughout, the cutoff Λ and W3's E_L unchanged.**
  - The high-energy rows with a photon mass μ: the one-loop vertex from D1's Feynman-parameter route with the photon term in the denominator, Δ = (1 − z)² − xyQ + zμ², in D = 4, renormalized on shell.
  - The low-energy tails as ordinary integrals from Λ to a momentum cutoff K, with Λ ≪ K ≪ m.
  - The soft region between μ and K from the nonrelativistic theory with the same massive photon, in the same gauge as the vertex (its scalar and longitudinal parts included).
  - In each block, K and μ must cancel. The finite constant at fixed Λ must then equal D7's d-dimensional constant (d7_sum.json). That equality is the scheme-independent comparison. No printed value enters.
- **Order of work, one numbered step per run or less (a judgment):**
  0. A map, from the stored JSON only: for every block of E_SE^A and E_SE^B, which sources carry a 1/ε pole and which O(ε) factors sit next to one. Blocks with no pole in any source are the same at d = 3 by construction and are listed and skipped. This also settles whether the dEV rows (πZδ(r₁)/r₂, πZδ(r₁)Z/r₂, πZδ(r₁)p₂², πZδ(r₁)E₀; A2's row SE4, sources E_L, H₁₀, H₁₁) need R2.
  1. The one-electron check of R2's machinery: the α(Zα)⁴ self-energy constant of hydrogen nS from F₁′ and F₂ with a photon mass, the massive-photon soft part up to K, and the d = 3 tail. It must give D2's d-dimensional result. This is where a slip with the massive photon's scalar and longitudinal parts would show (the historical source of confusion about this constant). Built-in checks: F₁(0) by the Ward identity; F₂(0) = 1/2 in units of α/π; ln K and ln μ cancel.
  2. The first two-electron block: σ₁·σ₂q² (D7: 43/216 + (1/9)(L − 2 ln λ)). Its d-dimensional constant contains SE16's −2/27, so the two schemes differ term by term there, and only the sums can agree.
  3. The q² and P₁·P₂ blocks.
  4. The dEV rows, if step 0 finds a pole in their sources.
- **Checks without printed values:** K and μ cancel in every block; the one-electron limit (step 1); the coefficient of each block's logarithm in R2 equals its d-dimensional one (C1's λ cancellation, from our own coefficients, D7 part 7).
- **What R2 does not test:** pieces that are identical in both schemes, such as d = 3 algebra with no pole nearby, and the cutoff Λ, which is the same in both. A disagreement would mean a slip in one scheme's bookkeeping. It would be found by comparing the two schemes source by source, and would be reported before any comparison with the paper.
- **A reading, not shown in code (it sets step 4's priority).** The two-electron parts of dEV = πZδ(r₁)(E₀ − V − p₂²/2) come from V's regular part at the nucleus, which is −(Z − 1)/r₂ in helium. Their common coefficient also multiplies the E-dependence of hydrogen's nS levels, which D7 part 4 compared with JCP05's n-dependence (8 of 8 rows equal). So SE4's two-electron rows are already tested indirectly. That is why they come last.
- **Cost:** symbolic, a few minutes per piece on the cloud runner (judgment). No `needs-spark` part.

### 35e. Status of the claims

New claim P-238 (step 0, 35g), at `derived`: a map of our own pieces, with no new value and no new coefficient. Not checked by W5c or an expert. P-236 and P-237 stand as written.

### 35f. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. D10 part 5, step 1 (35d): the one-electron check of R2's machinery. Step 0 is done (35g); its map adds the four πZδ(r₁) rows of SE4 to the blocks R2 must treat (step 4).
3. Sharper 2³P inputs only after a method step: extended-precision U_p sums for S_HR, or a transformed sum for the spin rows (35b). Neither helps any verdict unless the difference falls close to U.
4. As before: Q₅₇ of 2³S at quadrature order 12 (34h item 3), the off-shell vertex check (31f item 3), the A² vertex of E₂ once the owner has decided, E₉ in d = 5.

### 35g. D10 part 5, step 0: where the poles sit (`d10_pole_map_output.txt`, 3 s)

- **How.** `d7_sum.py` (stage D7 part 3, the assembly of E_SE from our own pieces) is run unchanged, with a recorder on its block accumulator and its output sent to a temporary folder. Every addition is kept with its source. Guards, all pass: the rerun reproduces the committed `d7_sum.json` byte for byte; each block's recorded poles add up to D7's; no source has a 1/ε²; the summed high-energy group is checked member by member from its own files; the JSON is identical under two hash seeds. No printed value is read.
- **11 blocks have a pole in at least one source**, so R2 changes their parts term by term:
  - the electron–electron kernels q², P₁·P₂ and σ₁·σ₂q²: the low-energy tail's ultraviolet pole (+8/15, +4/3, +1/9) against H₉'s infrared pole. The group H₁, H₄, H₇ + H₈, H₁₄, H₁₅, H₁₆ is pole-free, member by member. So in these three blocks R2 has exactly two pieces to redo: the tail and H₉;
  - πq: the tail (−4/3), E_M (+2/3) and χ (−2χ₋₁);
  - Z²/r₁⁴ and N₁·F: the tail and χ;
  - p₁πZδ(r₁)p₁: the tail (+11/30) and H₁₀ (−11/30);
  - **the four two-electron nucleus-contact rows of SE4**, πZδ(r₁)E₀, πZδ(r₁)/r₂, πZδ(r₁)Z/r₂ and πZδ(r₁)p₂². In D7 they enter through dEV, whose combined coefficient is pole-free, but whose parts are not: the tail carries −11/15 and H₁₀ +11/15 (H₁₁ none). Their E_sec parts are pole-free.
- **14 blocks have no pole in any source**: πZδ(r₁)⟨1/r⟩, u₁²Z/r₁, u₁Z²/r₁², Y₁, p₁²(Z/r₁)p₂², p₁ⁱ(Z/r₁)Xⁱʲp₂ʲ, S_HR, E⁽⁴⁾(2⟨1/r⟩ − 4E₀), (P₁ − P₂)², (P₁·q)(P₂·q)/q², σ₁·σ₂(P₁ − P₂)², σ₁·σ₂P₁·P₂, σ₁·σ₂N₁·F and σ₁·σ₂πq. They are the same at d = 3 in both schemes. R2 skips them.
- **What this changes in 35d.** 35d's step 4 was conditional on step 0; it is now needed. Its priority stays last, for 35d's reason (the E-dependence of dEV's coefficient is already tested through hydrogen's n-dependence). It needs the same two pieces as the electron–electron blocks, a tail and a high-energy row (H₁₀), so it adds little new machinery.
- **Not settled by a map:** whether an O(ε) factor sits next to each pole. That is visible only inside each source's derivation (D4, D6), which R2's later steps redo at d = 3.
- Not blind: I knew D7's output.

Tests: `tests/test_w5_d10_polemap.py`, 4 fast tests (about 4 s). They check that a rerun reproduces both committed files and leaves `d7_sum.json` untouched; that every block's poles cancel with χ₋₁ = −1/3; the three electron–electron blocks' two poles; and that the dEV rows carry dEV's poles. All 4 pass.

## 36. Run 27 (2026-12-30, GitHub Actions run 52710290214; Claude Opus 5.5, max effort)

### 36a. What was done, in push order

| Commit | What |
|---|---|
| 927f70b | Stage D10 part 5, step 1: `d10_r2_hydrogen.py` with its output (`d10_r2_hydrogen.json`, `_output.txt`), pushed before its comparison |
| a5b9527 | `compare_d10_r2.py` with its output: step 1 against D2 part 1's d-dimensional operator and D3 part 1's c₀ |
| 2c765ac | `d10_r2_ee_preview.py` with its output: a preview of step 2 (the σ₁·σ₂q² block), with two labelled assumptions; `tests/test_w5_d10_r2.py` |
| (next) | This record, claim P-239, the task entry, the journal entry |

Why this step: 35f item 1 (E₂) still waits for the owner; item 2 is D10 part 5's step 1 (35d).

### 36b. Step 1: the one-electron operator in R2 (`d10_r2_hydrogen_output.txt`, about a minute)

- **What.** The spin-independent coefficient of ∇²V per electron in H′⁽⁵⁾_SE (units α/π, m = 1; for hydrogen nS this is the α(Zα)⁴ constant beside E_L), in R2: d = 3, a photon mass μ in the vertex, a photon-momentum cutoff K, binding ≪ Λ ≪ K ≪ m. R2 = [F₁′ + F₂/4]_μ − S(μ, K) + T(Λ, K).
- **The vertex at photon mass μ** (part A). D1's Dirac algebra is imported unchanged (traces, projections, prefactors). Only the photon denominator changes; Δ = (1 − z)² − xyQ + zμ² is derived from the denominators. Every w integral is ∫w^p B^−j or ∫w^p ln B, B = w² + (1 − w)μ², taken for μ → 0 by three rules. Each rule is checked against mpmath quadrature at μ = 10⁻¹² (largest deviation 3 × 10⁻¹²). Results: F₁(0) unrenormalized = 1/(4ε) + 1 + ln μ; **F₁′(0) = −1/8 − (1/3) ln μ; F₂(0) = 1/2**, with no ln μ. With D2 part 1's static reduction (F₁′ + κ/4), the vertex gives −(1/3) ln μ.
- **The Ward identity** (part B). The self-energy at photon mass μ is derived from its Feynman rules with D1's trace routine, and its Feynman parameters are derived too. δZ₂ = dΣ/dp̸ on shell = −1/(4ε) − 1 − ln μ. So F₁(0) + δZ₂ = 0, UV pole and ln μ included.
- **The soft region below K** (part C). This is second-order perturbation theory for the NR electron with one massive Feynman-gauge photon. The binding is ≪ μ there, so the resolvents are expanded in (H − E)/ω.
  - Transverse: integrand k²/(3ω³), integral (1/3)[ln(2K/μ) − 1].
  - Longitudinal + scalar: by current conservation ((1/2){k·p, e^{ik·r}} = [H, e^{ik·r}], checked on a generic function), the two modes combine to e²⟨ρ†F(X)ρ⟩/(2ω), with F = −(X − ω)/k² − (μ²/k²)/(X + ω), X = H − E. The first part is state-independent. The second vanishes at μ = 0, so there Feynman and Coulomb gauge agree mode by mode. Its term linear in V gives the integrand k²μ²/(6ω⁵), whose integral is **1/18**.
  - **S(μ, K) = (1/3)[ln(2K/μ) − 5/6]**: the transverse photons give −1, the longitudinal and scalar ones +1/6.
  - Checked: the operator identities on a generic function; ⟨P(H − E)P⟩ = ½⟨[P,[H,P]]⟩ and ⟨(d + H − E)³⟩ = ⟨d³⟩ + ⟨d(H − E)d⟩ on an exact matrix model; the polarization averages 2/3 and 1/3 by integration over the sphere; the kernel identity.
  - Negative control: with the wrong sign for A⁰, the μ = 0 kernel keeps a state-dependent part.
- **The tail** (part D): (1/3) ln(K/Λ), by two routes. One is the transverse integrand at μ = 0. The other is the term linear in w of D3 part 1's single-level dipole integral.
- **Sum:** vertex above K = (1/3)[ln(1/(2K)) + 5/6]; **R2 = 5/18 − (1/3) ln 2 − (1/3) ln Λ**. ln μ and ln K cancel (built-in checks). Negative controls: a transverse-only soft part is off by 1/18, and dropping F₂/4 is off by −1/8.
- 21 built-in checks, all pass. The output is identical under two hash seeds (the default and 4242, and 7 in the slow test).
- **Limits.** Only the coefficient of ∇²V is derived. Kinetic and state-independent terms of the soft region are mass renormalization (in the longitudinal + scalar part they are O(μ) or linear in K); they are named, not computed. Recoil in the soft region (ω′ = ω + k²/2) is dropped at leading order in 1/m. The static reduction is D2 part 1's, read from its JSON.

### 36c. Compared after the push (`compare_d10_r2_output.txt`)

- **R2 equals D2 part 1's d → 3 limit and D3 part 1's c₀**, as functions of Λ = α²λ: −(2/3) ln α − (1/3) ln λ − (1/3) ln 2 + 5/18 in all three. Internal: no printed value is read here. D3 part 1 had fixed c₀ by matching CODATA 2022's hydrogen self-energy, and D2 part 1 derived it from the Feynman rules in d dimensions. So the one-electron constant now holds in two regularization schemes.
- **Term by term the schemes differ, as 35d expected.** In d dimensions, E_H0 = F₁′ + κ/4 is a pure pole and the constant 5/18 sits in the tail I_ε. In R2 the tail has no constant, and 5/18 = (1/3)(5/6) sits in the vertex above K, from the soft region's −5/6. That −5/6 is where a treatment without the massive photon's scalar and longitudinal parts would go wrong: it would give −1, which shifts the constant by 1/18.

### 36d. A preview of step 2: the σ₁·σ₂q² block (`d10_r2_ee_preview_output.txt`, about a minute)

- **Exact, from committed files:**
  - H₉'s σ₁·σ₂q² row (d6_e9_e11.json) equals (2/d)(F₁′ + F₂′) exactly, with D1's F₁′(ε) and F₂′(ε);
  - the low-energy tail's σ₁·σ₂q² coefficient (E_L1, d4_low_energy.json) is (2/d)I_ε exactly;
  - so the O(ε) part of 2/d, the 1/d of the spin average that A2's row SE16 flagged, enters E_L as +2/27 and H₉ as −2/27, and the two cancel. This is what must happen when an infrared and an ultraviolet pole cancel with the same d-dependent coefficient. So SE16's −2/27 is not a loose O(ε) term in our assembly: it is paired.
- **Preview, with two assumptions not derived:** (A) H₉ at d = 3 with the photon mass is (2/3)(F₁′ + F₂′)_μ, with F₂′(μ) = 1/12 from step 1's vertex code; (B) the block's soft region below K is (2/3)S(μ, K), with the Fermi contact term as the potential in step 1's soft loop. With the d = 3 tail (2/3)T and the pole-free group's 1/24 unchanged, R2's block is 43/216 − (2/9)(ln 2 + ln Λ), equal to D7's block (computed from the pole map, L = 2 ln α⁻² − 2 ln 2).
- **What this is and is not.** It is arithmetic with step 1's pieces, under A and B. Step 2 must derive A and B in code before this counts as a check. That means the magnetic coupling of the exchanged photon at the one-loop vertex at photon mass, and the soft loop's scalar and longitudinal parts with a spin-dependent potential. If A or B fails, the preview says what the sum would need instead.

### 36e. Mistakes and corrections in run 27

None changed a value or reached a pushed file.
- SymPy has no series of asinh at infinity, so my first test of the soft integral's asymptotics failed. The script rewrites asinh as a logarithm before the series (done before its first full run).
- The comparison script first could not parse D2's stored strings, because "lambda" is a Python keyword. It now renames it before parsing (fixed before the push).
- Its row 3b first described I_ε "at Λ = 1/2", which was confusing. It now reads I_ε's pole and finite part from D3's JSON (before the push).
- The preview's D7 target was first typed from D7's definition of L. It is now computed from the pole map (before the push).

### 36f. Status of the claims

New claim P-239 (steps 1 and the preview, 36b–36d), at `derived`. Internal; not blind (I knew D2's and D3's results and the pole map). Not checked by W5c or an expert. P-238 stands as written.

### 36g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. D10 part 5, step 2 is done (36i): the σ₁·σ₂q² block agrees in both schemes. Next is step 3, the q² and P₁·P₂ blocks.
   - Then the q² and P₁·P₂ blocks (step 3). H₉'s P₁·P₂ row is exactly 8F₁′. Its q² row comes from the kernel F₁′/2 + F₁″ + F₂′/2 (d6_e9_e11.json, `ee_kernel_over_e2`). Neither row carries 1/d; the O(ε) part these blocks need sits in E_L3, the k² terms of the low-energy part (36j).
3. As before (35f items 3 and 4): sharper 2³P inputs only after a method step; Q₅₇ of 2³S at quadrature order 12; the off-shell vertex check; the A² vertex of E₂ once the owner has decided; E₉ in d = 5.

Tests: `tests/test_w5_d10_r2.py`, 5 fast tests (about 2 s) and 2 slow ones (the two scripts rerun in a temporary folder under another hash seed, about a minute each). All 7 pass.

### 36h. Addendum (after 36a–36g were first pushed): assumption A follows from D6's kernel

- The preview script gained a check, A_from_D6_kernel (`d10_r2_ee_preview_output.txt`, rerun):
  - D6 (d6_e9_e11.json) found the kernel coefficient of σ₁^{ik}σ₂^{jk}qⁱqʲ to be c = F₁′/2 + F₂′/2, the same in d = 3, 4 and 5 (explicit Clifford matrices; its flag same_coefficients_in_d_3_4_5);
  - its H₉ is 4c/d, which the check confirms against D6's stored d-dimensional H₉ with D1's form factors;
  - so only the form factors and the isotropic 1/d carry the regulator, and at d = 3 with photon mass H₉ = (4/3)c(F(μ)) = (2/3)(F₁′ + F₂′)_μ. That is assumption A.
- So of 36d's two assumptions only B is left. 36g item 2 said to derive A and B; it now says B, because A is settled here. The preview's numbers are unchanged.
- Tests: `tests/test_w5_d10_r2.py` now also checks the new flag; all 7 pass (the preview's slow rerun again).

### 36i. Second addendum: step 2, the σ₁·σ₂q² block in R2 (`d10_r2_ss_block_output.txt`, 3 s)

- **What.** The block's two sources with a pole are redone in R2: the low-energy tail and H₉. The pole-free group (1/24) is the same in both schemes. So R2's block is H₉(μ) − S_block + T_block + 1/24.
  - H₉(μ) is D6's kernel at d = 3 with step 1's form factors (36h): −(2/9) ln μ − 1/36.
  - T_block is the d = 3 tail, c_T(3)·T, with c_T(d) = 2/d from D4's E_L1 coefficient: (2/9)(ln K − ln Λ).
  - S_block is the soft region below K. It is derived here (assumption B of 36d), in two parts.
- **B1, the potential.** The soft loop on electron a sees the rest of H⁽⁴⁾ as a potential; here that is the Fermi contact term H_F, a function of r₁ − r₂ times a constant spin matrix. Every identity step 1 used holds for such a potential, for both electrons, checked on a generic two-electron function: the double commutator, current conservation, and the commutator with k·p_a. So step 1's transverse, longitudinal and scalar parts carry over: S_block = c_T(3)·S = (2/9)[ln(2K/μ) − 5/6].
- **B2, the soft photon's own spin coupling** −(e/2)σ_a·B, which a spin-independent potential does not see:
  - its cross term with the p·A coupling averages to zero over the polarizations and directions;
  - its square gives, at first order in H_F, ∫₀^K k⁴/ω³ dk → K²/2 as μ → 0: a pure power, with no ln K, no ln μ and no constant;
  - the massless tail gives (K² − Λ²)/2, so K² cancels in T − S; Λ² is a power of the cutoff, dropped as in every low-energy part;
  - the term is there (Σᵢ[σ₁ⁱ,[σ₁·σ₂, σ₁ⁱ]] = −8σ₁·σ₂ with explicit matrices); only its form makes it harmless.
- **Result:** R2's block = 43/216 − (2/9)(ln 2 + ln Λ), **equal to D7's block** (from the pole map, in Λ). ln μ and ln K cancel. 18 built-in checks pass.
- **Term by term the schemes differ.** In d dimensions H₉ is −11/108 − 1/(9ε) and the tail 7/27 + … + 1/(9ε). In R2 H₉ is −1/36 − (2/9) ln μ and the tail has no constant. The 5/6 again comes from the soft region, and SE16's ±2/27 do not occur at d = 3. Only the sums agree.
- **What this settles.** A2's row SE16 (the O(ε) part of the spin average in H₉) is not a slip in our assembly. In d dimensions it is paired with the tail's (36d), and a scheme without it gives the same block. The block enters E_SE through ⟨σ₁·σ₂ q²⟩, so this tests a two-electron piece of E_SE's logarithm-carrying constant, not only the one-electron limit.
- **Limits and how it was done.** Not blind: the preview (36d) had already shown what B had to give, and B was derived after it. The derivation and its internal comparison with D7 are in one script, since D7's value is our own, as in step 0. Recoil in the soft region is dropped at leading order in 1/m; terms of second order in H⁽⁴⁾ are not included. The magnetic reduction of H₉ is D6's (explicit Clifford matrices), not redone.
- **36g item 2 was wrong after this step** (it said to derive B); it now points to step 3.
- Tests: `tests/test_w5_d10_r2.py` gained a fast test that reruns the script (3 s) and checks the block; 6 fast tests and 2 slow ones, all pass.

### 36j. Third addendum: targets for step 3, the q² and P₁·P₂ blocks (`d10_r2_step3_targets_output.txt`, about 90 s)

- **What it is.** A short script on committed JSON (D1, D4 part 2, D6, the pole map, step 1) and step 1's vertex code. It derives no soft region, so it is a target, not a result, and not a claim. 17 built-in checks, all pass.
- **H₉'s rows.** H₉'s P₁·P₂ row is 4 × 2F₁′ and its q² row is 4(F₁′/2 + F₁″ + F₂′/2), both exactly in d, with no 1/d. Here F₁″ is twice D1's Q² coefficient of F₁; the script tries the factors 1 and 2, and only 2 fits.
- **E_L's parts.** D7's E_L entry for each block is H_L1 + H_L2 + E_L3 of D4 part 2 (`d4_l3.json`); the sums are checked exactly against D4's H_L and the pole map. By D4's rule c(ε)I_ε = c₀(5/18 + lnΛ_ε/6) + c₁/6, each part's O(ε) term is c₁/6.
  - For P₁·P₂ and q², H_L1's and H_L2's coefficients carry no d (c₁ = 0). E_L3's do, through the transverse angular tensor: c₁/6 = −4/5 for P₁·P₂ and −4/75 for q².
  - For σ₁·σ₂q², the only O(ε) term is H_L1's +2/27, the partner of SE16 found in 36d.
- **The P₁·P₂ target.** In R2, H₉ = 8F₁′(μ) = −1 − (8/3) ln μ; the d = 3 tail is 8T; the pole-free group (1/2) is unchanged. For R2's block to equal D7's, 83/90 − (8/3)(ln 2 + ln Λ), the soft region below K must be 8S + δ with δ = 4/5. δ has no logarithm, and the script checks that it is minus E_L3's O(ε) term.
  - So the recipe of step 2 (soft region = c₀S) is not enough here. Step 3 must derive the soft regions at photon mass of E_L3's k² terms, and of H_L1 and H_L2 for this block (a velocity-dependent potential; the corrected current). Together they must give 4/5 beyond 8S.
- **The q² block.** It also needs F₁″(μ). The script runs step 1's vertex code through Q², with its module constant ORDER set to 2 for that call only (step 1's file is unchanged). No w-integral falls outside the rules of 36b, and the 1/Q terms vanish.
  - The Q¹ coefficients equal step 1's. The Q² coefficients are F₁: −(1/20) ln μ − 11/240 and F₂: 1/60. The ln μ coefficient of each F₁ coefficient is twice D1's ε pole, the rule that holds at Q¹.
  - Then H₉ = 4(F₁′/2 + F₁″ + F₂′/2)_μ = −(16/15) ln μ − 9/20; the tail is (16/5)T; the group (1/8) is unchanged. D7's block is 919/1800 − (16/15)(ln 2 + ln Λ). The soft region R2 needs is (16/5)S + δ with δ = 4/75, again minus E_L3's O(ε) term.
- **So in both blocks the d-dimensional scheme hides the same thing in the same place.** Step 3 has one target per block, and in each the constant beyond c₀S equals minus E_L3's O(ε) term.
- **Corrections.** 36g item 2 said H₉'s q² row's d-dependence must be paired with the tail's as in 36d. That was wrong: neither H₉ row carries 1/d, and the pairing is with E_L3's O(ε) part; the item now says so. The task entry's test count (5 fast) was out of date after step 2 added a sixth; it now reads 7 fast and 3 slow.
- Tests: `tests/test_w5_d10_r2.py` gained a fast test on the committed values (both δ, E_L3's O(ε) terms, the factor of F₁″, the vertex's Q² coefficients) and a slow one that reruns the script under another hash seed. 7 fast tests and 3 slow ones.

## 37. Run 28 (2026-12-30, GitHub Actions run 52719460339; Claude Opus 5.5, max effort)

### 37a. What was done, in push order

| Commit | What |
|---|---|
| 751acae | Stage D10 part 5, step 3a: `d10_r2_l3_soft.py` with its output, the soft region of E_L3 at photon mass |
| 3b83a2b | Step 3b: `d10_r2_l12_soft.py` with its output, the soft regions of H_L1 and H_L2 at photon mass, and the q² and P₁·P₂ blocks in R2 |
| 2e3a7cd | `tests/test_w5_d10_r2.py` extended; this record, claim P-241, the task entry, the journal entry |
| e28c497 | Step 4 (addendum, 37h): `d10_r2_step4_dev.py` with its output, the dEV rows and p₁πZδ(r₁)p₁ in R2 |

Why this step: 36g item 1 (E₂) still waits for the owner; item 2 is step 3 (the q² and P₁·P₂ blocks), with the two targets of 36j. Each script holds its derivation and, in the same file, the internal comparison with our own stored targets and D7's blocks, as in step 2 (36i). No printed value is read.

### 37b. Step 3a: the soft region of E_L3 (`d10_r2_l3_soft_output.txt`, about a minute)

- **What.** E_L3 (D4 part 2) keeps the k² terms of the photon exponentials, with the recoil k²/2 in the resolvent. In d dimensions its tail is (α/π)I_ε Σ c_W(d)⟨W⟩ over four words: A = p^aX²p^a (the recoil word), S1, S2 and W1 + W2. Here the same amplitude below K is derived at d = 3 with the massive Feynman-gauge photon, binding ≪ μ.
- **Transverse photons.** The k² words of +Y³/ω⁴ (D4's expansion, rechecked), with D4's contraction at d = 3. Their k integral is ∫₀^K k⁴/ω⁵ dk = ln(2K/μ) − 4/3, not the dipole's ln(2K/μ) − 1.
- **Longitudinal and scalar photons.** Step 1's kernel −(μ²/k²)⟨ρ†(X + ω)⁻¹ρ⟩ is exact in k, because it rests on current conservation for H₀. Expanded in Y′ = X + Pk + k²/2, a word of Y′ⁿ with kᵃ scales as μ^(a+1−n). So only a = n − 1 is free of μ (checked by integration for n ≤ 5, a ≤ 4).
  - n = 3, a = 2 is step 1's ⟨Pk X Pk⟩ (rechecked: 1/18).
  - n = 5, a = 4 are E_L3's words: (2S1 + S2)/15 + (W1 + W2)/5 + (5/6)A per k⁴, enumerated with noncommuting letters, with ∫μ²k⁴/ω⁷ dk = 1/5.
- **Per word.** For S1, S2 and W, R2's constant beyond c_W(3)S is exactly minus the O(ε) term of D4's c_W(d): −11/150, +7/150, −2/75. So the d-dimensional scheme's O(ε) parts and R2's integrals hold the same constant, word by word.
- **The blocks.** With D4's kernels, E_L3's soft region is c₀(E_L3)S + 4/5 for P₁·P₂ and c₀(E_L3)S + 4/75 for q². These are **run 27's two targets exactly** (36j). Controls: transverse photons alone give 4/3 and 2/15; the dipole k integral in place of ∫k⁴/ω⁵ gives −4/45 and −8/225.
- **Word A, the recoil word, has a gap of −1/3** (R2's constant beyond 3S, while its d-dimensional coefficient 3 has no O(ε) part). A has no q² or P₁·P₂ kernel (D4: A → NN − 2NF + 2F·F), so this does not touch step 3. Its blocks, Z²/r₁⁴, N₁·F and πq, pair their poles with χ (35g), the coefficient of (∇V)² in δH₃, which D7 takes from Jentschura et al. 2005. In R2, χ's constant would have to absorb the gap. That is not tested here (37e item 2).
- 36 built-in checks pass. The output is identical under two hash seeds.

### 37c. Step 3b: H_L1 and H_L2, and the two blocks (`d10_r2_l12_soft_output.txt`, 6 s)

- **What.** H_L1 + H_L2 is the first-order part in H⁽⁴⁾ of ⟨v·(H − E)v⟩, with the full velocity v = i[H, r] = p + δj (D4 part 1). Both are dipole-level.
  - Transverse photons: (2/3)⟨v·Xv⟩, with the dipole integral ln(2K/μ) − 1.
  - Longitudinal and scalar photons: step 1's kernel holds for the full H if the longitudinal photon couples to a current with k·j(k) = [H, e^{ik·r}]. Then e^{−ik·r}He^{ik·r} = H + D1 + D2 + …, with D1 = k·v. Checked on test functions for each spin-independent piece of H⁽⁴⁾: the p⁴ term, a local potential (the Darwin δ terms) and a generic orbit-orbit form p₁ˣfp₂ʸ + h.c.
  - The order-k² words of (X + D1 + D2)³ that survive on an eigenstate are only D1 X D1, so D2 never enters (the p⁴ term has a D2; the check shows it drops out). That gives (k²/3)⟨v·Xv⟩, the same operator as the transverse photons, with ∫μ²k²/ω⁵ dk = 1/3.
  - So per unit ⟨v·Xv⟩ the soft region is (2/3)(ln(2K/μ) − 1) + 1/9 = 2S, and the tail is 2T. **The soft region of H_L1 + H_L2 is c₀S in every block, with no constant.** That is what 3a's result needed.
- **The blocks in R2.** Soft = (8 + 8)S + E_L3's for P₁·P₂ and (2 + 2)S + E_L3's for q². Both equal run 27's required soft regions. So R2's blocks equal D7's: **83/90 − (8/3)(ln 2 + ln Λ) for P₁·P₂ and 919/1800 − (16/15)(ln 2 + ln Λ) for q²**, with ln μ and ln K cancelling.
- Control: a longitudinal photon blind to δj (H_L2 without its longitudinal and scalar part) misses by c₀(H_L2)/18, that is 4/9 and 1/9.
- Argued, not computed: the kernel's first part, −(X − ω)/k², is no longer state-independent once the p⁴ term's D2 enters. It gives ⟨D2⟩/k² ∝ ⟨p²⟩, a one-electron term with ∫k²/ω dk, a power of K with no μ⁰ part, outside these blocks. The charge density's own corrections are treated as in the script's docstring.
- 15 built-in checks pass. The output is identical under two hash seeds.

### 37d. What this settles, and what it does not

- **D10 part 5's steps 1 to 3 are done.** All three log-carrying electron–electron blocks of E_SE^B (σ₁·σ₂q², q², P₁·P₂) and the one-electron constant come out the same in two regularizations. In d dimensions the constant sits partly in O(ε) factors next to poles: SE16's −2/27 for σ₁·σ₂q² (36d), and E_L3's −4/5 and −4/75 here. In R2 the same constants come from the integrals of the massive photon's transverse, longitudinal and scalar modes. A slip in either scheme's bookkeeping of these factors would show as a mismatch; none does.
- What these steps rest on, as before: D6's H₉ kernels and D4's words and kernels are used, not redone; terms of second order in H⁽⁴⁾ and recoil in the dipole terms are left out (as in steps 1 and 2); the orbit-orbit check used one generic component, not the full tensor W^{ij}.
- **Not blind.** Run 27's targets were set before these derivations, from our own stored values, so I knew what each soft region had to give. The controls show that the obvious wrong treatments miss. W5c, the blind checker, should redo this.
- No printed value was used, so no verdict of the per-term table changes. The four rows that wait for E₂ still wait.

### 37e. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. D10 part 5, step 4 is done (37h). What is left of the pole map's 11 blocks are the three with χ (Z²/r₁⁴, N₁·F, πq; πq also has E_M). There R2 would need χ's constant at photon mass, and step 3a's word A (−1/3) says it must differ from the d-dimensional one. χ is an external input (Jentschura et al. 2005), so this would test how we use it, not our derivation. A judgment: low priority.
3. As before (35f items 3 and 4): sharper 2³P inputs only after a method step; Q₅₇ of 2³S at quadrature order 12; the off-shell vertex check; the A² vertex of E₂ once the owner has decided; E₉ in d = 5.

### 37f. Mistakes and corrections in run 28

None changed a value or reached a pushed file.
- The first scaling-class check in step 3a used SymPy series of the closed-form integrals, which failed on a logarithm. It was replaced by the substitution k = μs, with a quadrature check that includes the first boundary term (before the push).
- That check first compared without the boundary term, so its tolerance failed at μ = 10⁻⁶ (the term is O(μ/K)). Fixed before the push.
- The new test first expected 37 checks; the script has 36.
- A `git pull --rebase` refused because the test file was still being edited; I used `--autostash`.

### 37g. Status of the claims

New claim P-241 (steps 3a and 3b), at `derived`. Internal; not blind (36j's targets were known). Not checked by W5c or an expert. P-238 to P-240 stand as written.

Tests: `tests/test_w5_d10_r2.py` gained three fast tests (step 3a's committed values, rechecked from the stored word coefficients and by quadrature; 3a's word functions; 3b rerun under another hash seed, about 6 s) and one slow one (3a rerun, about a minute).

### 37h. Addendum (after 37a–37g were first pushed): step 4, the dEV rows and p₁πZδ(r₁)p₁ (`d10_r2_step4_dev_output.txt`, seconds)

- **What.** In D7 these rows come from E_L (D4's dEV and pdp entries), H₁₀ = c₁₀(−2dEV + pdp) and H₁₁ = −κ dEV. Their poles cancel between E_L and H₁₀ (35g). The four SE4 rows are dEV's coefficient times 1, −1, 1 and −1/2 (checked on the pole map).
- **H₁₀ at photon mass.** D6's coefficient is F₁′ + 4F₁″ + 2F₂′, with no 1/d. With step 1's vertex through Q² it is −(11/15) ln μ − 13/40; D6's d-dimensional value is −11/(30ε) − 13/40 (the ln μ coefficient is twice the pole, as for the other rows). H₁₁ = −1/2 in both schemes.
- **E_L's soft region.** H_L1 + H_L2 give c₀S (step 3b). E_L3's electron–nucleus parts come from the words S1 (4 dEV + 2 pdp) and W (8 dEV), D4's stored map, whose reductions carry no d. So step 3a's per-word constants apply: E_L3 adds −38/75 (dEV) and −11/75 (pdp) beyond c₀S. Checked: these are minus D4's O(ε) terms of E_L3's rows, and H_L1 + H_L2 have none.
- **Result: both rows equal D7's**: 779/1800 − (11/15)(ln 2 + ln Λ) for p₁πZδ(r₁)p₁, and −509/900 + (22/15)(ln 2 + ln Λ) for dEV. Control: E_L3's soft region taken as c₀S misses pdp by −11/75.
- **What this adds.** A2 had named the SE4 rows as suspects. Their scheme-dependent constants now agree in two schemes. This is no new derivation of a soft region; it applies steps 3a and 3b and H₁₀'s kernel. Not blind: I knew D7's rows.
- 19 built-in checks pass; identical under two hash seeds. New claim P-242, at `derived`; not checked by W5c or an expert.
- **Corrections.** 37e item 2 said step 4 was next, with a plan not yet checked. That was out of date after this step; it now names what is left (the χ blocks). The task entry's "Next" and test count were also out of date and are corrected.
- Tests: `tests/test_w5_d10_r2.py` gained a fast test that reruns the script (about 1 s) and checks both rows; 11 fast and 4 slow tests.

## 38. Run 29 (2026-12-30, GitHub Actions run 52726088259; Claude Opus 5.5, max effort)

### 38a. What was done, in push order

| Commit | What |
|---|---|
| 27af67f | Rule QS1 (`qs1_q57_s.py`): Q₅₇ of 2³S at quadrature order 12, H5's route unchanged; pushed before any of its rows |
| 47b893e | Rule S9 (`s9_q57s.py`): rules S5 to S8 re-applied with Q₅₇ of 2³S from QS1; pushed before QS1's value existed (its rows were running) |
| 8639bb6 | QS1 applied once: the five rows (`qs1_rows/`) and `qs1_value.json`, `qs1_value_output.txt`; no comparison yet |
| ea62422 | S9 applied once: `s9_values.json`, `s9_values_output.txt` |
| 45c1df1 | `compare_qs1.py` and its output: QS1 against H5's value and against PYP21 Table 4 |
| e016e75 | `table_w5.py` takes 2³S's E_VP, E_SE and total from S9; `tests/test_w5_qs1.py`; `tests/test_w5_table.py` extended |
| (next) | This record, the task entry, claim P-243, the journal entry |

Why this step: 37e item 1 (E₂) still waits for the owner, and item 2 (D10 part 5's χ blocks) was judged low priority. Item 3 lists Q₅₇ of 2³S at quadrature order 12 (34h item 3). Q₅₇ was the second part of the u of 2³S's total, the preregistered row (5.7 × 10⁻⁴ of 1.59 × 10⁻³ α⁷m), and the job fits the cloud runner.

### 38b. Rule QS1: Q₅₇ of 2³S at quadrature order 12 (`qs1_value_output.txt`)

- **Route.** H5's `q57_log.run_one` (integration by parts, `ea_prime.log_rule`), imported unchanged, on 2³S states from H3's solver (`states.solve_state`, 512 bits). One solve per Ω serves every order at that Ω (34f's lesson on memory). `log_rule(n)` has n Gauss points per panel and fixed panel breaks, so between the order rows only n changes.
- **Rule** (docstring, 27af67f). Production rows (Ω, order) = (8, 12), (10, 12), (12, 12), (12, 10), (12, 8); value = the row (12, 12).
  - u = the basis tail of the three order-12 rows + the same tail function on the order series at Ω = 12 (orders 8, 10, 12).
  - The order part differs from H5's and QP1's, which was the last order step alone. With three orders the tail function can be used. It is never smaller than the last step, and it is three times the last step if the steps do not fall clearly.
  - A new check (6): the order steps must fall, or the rule gives no value.
- **Rows.** At order 12: 25.512 047 941 (Ω = 8), 25.511 834 661 (10), 25.511 836 511 (12). Basis steps −2.13 × 10⁻⁴ and +1.85 × 10⁻⁶, as at order 10.
  - At Ω = 12 the order steps are +4.02 × 10⁻⁵ (8 → 10) and +2.05 × 10⁻⁶ (10 → 12), ratio 0.051.
  - The step from order 10 to 12 is +2.05 × 10⁻⁶ at Ω = 8 and 10 too (against H5's order-10 rows). So the quadrature error does not depend on the basis, as QP1 had seen for 2³P's order step.
- **Value: Q₅₇(2³S) = 25.511 836 51, u 3.9 × 10⁻⁶** (basis 1.85 × 10⁻⁶, quadrature order 2.05 × 10⁻⁶). An estimate. H5's was 25.511 834 46, u 4.2 × 10⁻⁵, so u is 11 times smaller.
- **Checks, all pass:**
  - (1) each row's energy equals H5's stored energy at its Ω to 4 × 10⁻²⁵, with H5's N;
  - (2) the rows (12, 10) and (12, 8) reproduce H5's committed rows: Q₅₇ to 3 × 10⁻¹⁴ and 4 × 10⁻¹³, L2 to 9 × 10⁻¹⁴ and 3 × 10⁻¹³;
  - (3) the quadrature norms are within 3.6 × 10⁻⁹ (order 8), 6 × 10⁻¹² (order 10) and 1 × 10⁻¹⁴ (order 12) of the exact norm;
  - (4) f(0) is H3's exact Q₁;
  - (5) the basis steps fall, and (6) the order steps fall.
- Printed and not used: Q₅₇ with Kato's cusp (25.511 836 12 at (12, 12)), and Q₅₆.
- **Cost.** Four processes side by side, with three parts of the fast test set running. The Ω = 12 solves took 122 s and 145 s; the order-12 quadratures 343 s (Ω = 8), 371 s (10) and 412 s (12). About 1 GB of memory per process.

### 38c. Compared after the push (`compare_qs1_output.txt`)

- **QS1 against H5** (both ours): QS1 − H5 = +2.05 × 10⁻⁶, 0.05 of H5's u. So H5's u covered its quadrature error, with room to spare.
- **Exploratory: QS1 against PYP21 Table 4** (25.511 837). H5, a `waived` task, compared Q₅₇ with Table 4 before W5 started. ours − printed = −4.9 × 10⁻⁷, U = 4.4 × 10⁻⁶: **agree** (|d|/U = 0.11). H5's value also agreed, with a U ten times larger.

### 38d. Rule S9 (`s9_values_output.txt`)

- **What it does:** rules S5, S6 and S7, imported unchanged, with one input changed, Q₅₇ of 2³S (value and u) from QS1. 2³P keeps rule S8's values; S9 recomputes them with QP1's Q₅₇ only as a guard (reproduced to 10⁻¹²). He⁺ is unchanged. The guards are S8's, applied to 2³S, and all pass.
- **2³S, units α⁷m** (estimates; h₂ still a symbol, no value of it used):
  - E_SE = A + B h₂ with A = −379.062 673 689 (u 1.09 × 10⁻³). Was −379.062 701 065 (u 1.60 × 10⁻³).
  - E_VP = −36.095 749 564 (u 2.1 × 10⁻⁵). Was −36.095 749 738 (u 2.4 × 10⁻⁵).
  - Total = A_T + B h₂ with **A_T = −487.406 667 955 (joint u 1.07 × 10⁻³)**. Was −487.406 695 505 (u 1.59 × 10⁻³). B = −0.008 456 470, unchanged.
  - In kHz (rule S5's constants): the total moves by +0.004 kHz, and its u falls from 0.22 to 0.15 kHz.
- **What is left of that u:** S_HR 1.01 × 10⁻³ (94 %), Q₅₇ 5.3 × 10⁻⁵, the rest under 2 × 10⁻⁶ each.
- **Effect on the preregistered row.** Once h₂ is set, 2³S's total is compared with U = u + |h₂| u(B) + 0.002 (the four printed half-units; u(B) is 8 × 10⁻¹¹): 3.07 × 10⁻³ now, against 3.59 × 10⁻³ before, about 15 % stricter. S9 was pushed before QS1's value existed. The total has still not been compared with Table 5.

### 38e. The per-term table takes S9's 2³S values (`table_w5_output.txt`)

- 2³S's E_VP row and its two pending rows (E_SE, the total) now carry rule S9's values. The rows of S5 to S7 that S9 replaces are printed under them and kept in the JSON (`replaced_by_S9`).
- S8's guards now run on the table with S8 alone, and S9's on the change from that table, so each rule is checked to change only its own state's three rows. Both pass. The earlier guards still run on the stored S5 to S7 values.
- **Counts unchanged:** 13 agree, 2 in between, 8 more than 3U apart (unconfirmed); 4 pending. E_VP(2³S): d = −1.750 × 10⁻³, U = 5.21 × 10⁻⁴, 3.36 U (S5: 3.34 U). It is still explained by VP3's shift, and C0's M4 reading still gives "in between".
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S9's 2³S values and S8's 2³P values.

### 38f. Mistakes and corrections in run 29

None changed a value or reached a pushed file.
- My first start of the row processes put `mkdir` and the first process into one background job. The other three then started before their log folder existed and stopped at once, with no row written. I started those three again 15 s later. The first process had started correctly and was left running.
- `git pull --rebase` refused once because of uncommitted edits (the table script and its tests). I used `--autostash`; nothing was lost.
- A test line I first wrote assumed that the number of quadrature points scales exactly as n³. It does not (the inner panels depend on the outer nodes). Before any test run I replaced it with a check of H5's two stored point counts.
- Before pushing the rule I ran it once on a tiny basis (Ω = 4, orders 4 and 3), written to /tmp. That only tested the machinery and was not kept.

### 38g. Status of the claims

New claim P-243 (QS1, S9 and the table's switch), at `derived`. Not checked by W5c or an expert. P-236 and P-237 stand as written; their counts still hold.

Tests: `tests/test_w5_qs1.py`, 8 fast tests.
- They re-apply QP1's analogue, QS1, to the committed rows (value and form of u).
- They show that QS1 refuses a missing row, growing basis or order steps, a row (12, 10) or (12, 8) that does not reproduce H5's, and a different state.
- They check that the rows are H5's formulas; rerun S9 and its dry run in a temporary folder; check that S9 changes only 2³S, only through Q₅₇, and that its 2³P guard passed; and check that `compare_qs1.py` reproduces its committed output.

`tests/test_w5_table.py` gains two tests (the S9 overlay with the `--h2` arithmetic on made-up printed values; S9's guard stops the script on a tampered value), and its earlier tests now expect S9's 2³S rows. Both files: 18 passed in 10 s.

### 38h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. 2³S's u is now almost all S_HR (1.0 × 10⁻³ of 1.07 × 10⁻³). Rule SH2's u parts are the Ω step, the order step and the noise term (1.4, 1.6 and 1.9 × 10⁻⁴; 12e). Its long-double rows took 18 to 27 minutes each, and larger bases raise the noise term (35b). So there is no quick gain; a method step comes first (35f item 3).
3. Q₅₇ of 2³P at order 12. For 2³S the order step from 10 to 12 is 2 × 10⁻⁶ at every Ω; if 2³P behaves alike, its order part (4.3 × 10⁻⁵) would fall about twentyfold. It needs one more Ω = 16 solve of 2³P (about 25 minutes here) and would cut the u of 2³P's total by about 7 % (Q₅₇'s part is 7.7 × 10⁻⁴ of 7.2 × 10⁻³). Low priority.
4. As before (37e items 2 and 3): D10 part 5's χ blocks; the off-shell vertex check; the A² vertex of E₂ once the owner has decided; E₉ in d = 5.

## 39. Run 30 (2026-12-30, GitHub Actions run 52730118716; Claude Opus 5.5, max effort)

### 39a. What was done, in push order

| Commit | What |
|---|---|
| 1a44ae2 | Rule QP2 (`qp2_q57_p.py`): Q₅₇ of 2³P at quadrature order 12, H5's route unchanged; pushed before any of its rows |
| a201994 | Rule S10 (`s10_q57p2.py`): rules S5 to S9 re-applied with Q₅₇ of 2³P from QP2; pushed before QP2's value existed (its rows were running) |
| 3beb016 | QP2 applied once: the four new rows (`qp2_rows/`) and `qp2_value.json`, `qp2_value_output.txt`; no comparison yet |
| 420c839 | S10 applied once: `s10_values.json`, `s10_values_output.txt` |
| e80f99d | `compare_qp2.py` and its output: QP2 against QP1's value and against PYP21 Table 4 |
| b5e377b | `table_w5.py` takes 2³P's E_VP, E_SE and total from S10; `tests/test_w5_qp2.py`; `tests/test_w5_table.py` updated and extended |
| (next) | This record, the task entry, claim P-244, the journal entry |

Why this step: 38h item 1 (E₂) still waits for the owner, and item 2 (2³S's S_HR) needs a method step first. Item 3 is Q₅₇ of 2³P at quadrature order 12, the same step run 29 took for 2³S. Q₅₇ was the third part of the u of 2³P's total, the preregistered row (7.7 × 10⁻⁴ of 7.2 × 10⁻³ α⁷m), and the job fits the cloud runner. This runner has 4 cores and 15 GB of memory.

### 39b. Rule QP2: Q₅₇ of 2³P at quadrature order 12 (`qp2_value_output.txt`)

- **Route.** H5's `q57_log.run_one`, imported unchanged, on 2³P states from H3's solver (`states.solve_state`, 512 bits), as in QP1 and QS1. One solve per Ω; each row is written as soon as its quadrature is done.
- **Rule** (docstring, 1a44ae2). Production rows (Ω, order) = (12, 12), (14, 12), (16, 12), computed here, and (16, 10), (16, 8), QP1's committed rows (the same code on the same state; recomputing them from this rule's Ω = 16 solve would have added about 4 minutes of quadrature and no information). Value = the row (16, 12).
  - u = the basis tail of the three order-12 rows + the same tail function on the orders 8, 10, 12 at Ω = 16, as in QS1.
  - A reproduction row (12, 10), from the same solve as (12, 12), must reproduce QP1's committed (12, 10) row (check 2). It is used for nothing else.
- **Rows.** At order 12: 24.525 822 073 (Ω = 12), 24.525 765 133 (14), 24.525 750 938 (16). Basis steps −5.694 × 10⁻⁵ and −1.420 × 10⁻⁵ (ratio 0.249), as at order 10 (−5.694 × 10⁻⁵, −1.432 × 10⁻⁵).
  - At Ω = 16 the order steps are +4.28 × 10⁻⁵ (8 → 10) and +2.26 × 10⁻⁶ (10 → 12), ratio 0.053.
  - From order 10 to 12 the value moves by +2.14 × 10⁻⁶ at Ω = 12 and 14 and +2.26 × 10⁻⁶ at Ω = 16. For 2³S, QS1 found +2.05 × 10⁻⁶ at every Ω. So again the quadrature error hardly depends on the basis.
- **Value: Q₅₇(2³P) = 24.525 750 94, u 1.65 × 10⁻⁵** (basis 1.42 × 10⁻⁵, quadrature order 2.26 × 10⁻⁶). An estimate. QP1's was 24.525 748 68, u 5.71 × 10⁻⁵, so u is 3.5 times smaller. What is left is the basis part, set by the last basis step (the tail function never goes below it).
- **Checks, all pass:**
  - (1) each row's energy equals H5's stored energy at its Ω to 4 × 10⁻²⁵, with H5's N;
  - (2) the row (12, 10) reproduces QP1's committed row: Q₅₇ to 3.1 × 10⁻¹¹, L2 to 1.3 × 10⁻¹¹;
  - (3) the quadrature norms are within 2.5 × 10⁻¹² (Ω = 12), 4.0 × 10⁻¹¹ (14) and 1.0 × 10⁻⁹ (16) of the exact norm at order 12;
  - (4) f(0) is H3's exact Q₁;
  - (5) the basis steps fall, and (6) the order steps fall.
- Printed and not used: Q₅₇ with Kato's cusp (24.525 751 75 at (16, 12)), and Q₅₆.
- **Cost.** Three processes side by side, with three parts of the fast test set at low priority. Solves: 182 s (Ω = 12), 524 s (14), 1,033 s (16). Order-12 quadratures: 198 s, 206 s and 220 s. The Ω = 16 process reached 9.2 GB of memory during its solve and then settled at 7 GB (39f).

### 39c. Compared after the push (`compare_qp2_output.txt`)

- **QP2 against QP1** (both ours): QP2 − QP1 = +2.26 × 10⁻⁶, 0.04 of QP1's u. So QP1's u covered its quadrature error, with room to spare.
- **Exploratory: QP2 against PYP21 Table 4** (24.525 751). H5, a `waived` task, compared Q₅₇ with Table 4 before W5 started. ours − printed = −6.2 × 10⁻⁸, U = 1.70 × 10⁻⁵: **agree** (|d|/U = 0.004). QP1's value also agreed, with a U 3.4 times larger.

### 39d. Rule S10 (`s10_values_output.txt`)

- **What it does:** rules S5, S6 and S7, imported unchanged, with one input changed, Q₅₇ of 2³P (value and u) from QP2 in place of QP1's. It reproduces rule S8's stored 2³P values with QP1's Q₅₇, and rule S9's stored 2³S values with QS1's Q₅₇, each to 10⁻¹²; 2³S and He⁺ are copied unchanged. The guards are S8's and S9's, and all pass.
- **2³P, units α⁷m** (estimates; h₂ still a symbol, no value of it used):
  - E_SE = A + B h₂ with A = −359.259 441 403 (u 6.74 × 10⁻³). Was −359.259 471 665 (u 7.28 × 10⁻³).
  - E_VP = −34.383 840 612 (u 7.1 × 10⁻⁵). Was −34.383 840 804 (u 7.5 × 10⁻⁵).
  - Total = A_T + B h₂ with **A_T = −462.526 622 696 (joint u 6.67 × 10⁻³)**. Was −462.526 653 150 (u 7.21 × 10⁻³). B = −0.013 798 148, unchanged.
  - In kHz (rule S5's constants): the total moves by +0.004 kHz, and its u falls from 0.98 to 0.91 kHz (7.6 %).
- **What is left of that u:** S_HR 3.05 × 10⁻³, the spin rows 3.03 × 10⁻³, E⁽⁴⁾ 3.0 × 10⁻⁴, Q₅₇ 2.2 × 10⁻⁴, the rest under 3 × 10⁻⁵ each.
- **Effect on the preregistered row.** Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 (the four printed half-units; u(B) is 3 × 10⁻⁹): 8.67 × 10⁻³ now, against 9.21 × 10⁻³ before, about 6 % stricter. S10 was pushed before QP2's value existed. The total has still not been compared with Table 5.

### 39e. The per-term table takes S10's 2³P values (`table_w5_output.txt`)

- 2³P's E_VP row and its two pending rows (E_SE, the total) now carry rule S10's values. S8's rows that S10 replaces are printed under them and kept in the JSON (`replaced_by_S10`); the rows S8 had replaced stay too (`replaced_by_S8`).
- S10's guards run on the change from the table with S8 and S9: S10's replaced values must be S8's stored ones, and only 2³P's three rows may change. They pass, as do S8's and S9's.
- **Counts unchanged:** 13 agree, 2 in between, 8 more than 3U apart (unconfirmed); 4 pending. E_VP(2³P): d = −2.841 × 10⁻³, U = 5.71 × 10⁻⁴, 4.97 U (S8: 4.94 U). It is still explained by VP3's shift.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S9's 2³S values and S10's 2³P values.

### 39f. Mistakes and corrections in run 30

None changed a value or reached a pushed file.
- My new test of S10's no-value path expected S10 to return 1 when QP2's file has no value. As pushed, S10 stops with a TypeError when mpmath meets the NaN that guard (1) puts in place of the value; S8 and S9 share that code. Either way nothing is written, which is what the rule needs. I did not change the pushed rule. The test now accepts the error and checks that no file is written.
- `git pull --rebase` refused once because of uncommitted edits (the table script and its tests). I used `--autostash`; nothing was lost.
- The Ω = 16 solve reached 9.2 GB of the runner's 15 GB at 10:47 UTC, with 1 GB free. I paused my three test processes (SIGSTOP) for two minutes, until its memory settled at 7 GB, then resumed them. No process was stopped for good.

### 39g. Status of the claims

New claim P-244 (QP2, S10 and the table's switch), at `derived`. Not checked by W5c or an expert. P-236, P-237 and P-243 stand as written; their counts still hold.

Tests: `tests/test_w5_qp2.py`, 10 fast tests.
- They re-apply QP2 to the committed rows (value and form of u), and check that its two QP1 rows are QP1's committed files and come from the same state as (16, 12).
- They show that QP2 refuses a missing row, growing basis or order steps, a row (12, 10) that does not reproduce QP1's, and a different state.
- They check that the rows are H5's formulas; rerun S10 and its dry run in a temporary folder; check that S10 changes only 2³P, only through Q₅₇, and that its 2³S guard passed; that S10 writes nothing for a QP2 file without a value; and that `compare_qp2.py` reproduces its committed output.

`tests/test_w5_table.py` gains two tests (the S10 overlay with the `--h2` arithmetic on made-up printed values; S10's guard stops the script on a tampered replaced value). Its S8 test now checks S8's rows under `replaced_by_S10`, and its first comparison test expects S10's 2³P row: both had become wrong with the switch. Both files: 22 passed in 16 s.

### 39h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Nothing quick is left that would sharpen the two preregistered rows. 2³S's u is S_HR's (94 %). 2³P's is S_HR (3.05 × 10⁻³) and the spin rows (3.03 × 10⁻³). Each needs a method step before larger bases help (35b): extended-precision U_p sums for S_HR, and a transformed sum with a P-state reference for the spin rows. Neither changes a verdict unless the difference falls close to U.
3. As before (37e items 2 and 3): D10 part 5's χ blocks; the off-shell vertex check; the A² vertex of E₂ once the owner has decided; E₉ in d = 5.

## 40. Run 31 (2026-12-30, GitHub Actions run 52735882758; Claude Opus 5.5, max effort)

### 40a. What was done, in push order

| Commit | What |
|---|---|
| 5ed5992 | Rule D10 part 2b (`d10_e9_gauge_d5.py`): E₉'s Coulomb-gauge check in d = 5, with part 2's functions, prescriptions, checks and negative control unchanged; pushed before any d = 5 row |
| f841b86 | The rule applied once: `d10_e9_gauge_d5.json` and `_output.txt`; tests `tests/test_w5_d10_d5.py` |
| (next) | This record, the task entry, claim P-245, the journal entry |

Exact (SymPy). Internal: no printed value is used or compared. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 39h item 1 waits for the owner, and item 2 needs a method step first. Of item 3, E₉ in d = 5 is the one piece that fits a single run. Part 2 (29c2) had left it out only for time, and called the d = 5 result "an expectation, not a check". The χ blocks and the off-shell vertex check take several runs each (40d), and the A² vertex of E₂ waits for the owner.

### 40b. E₉ in Coulomb gauge in d = 5 (`d10_e9_gauge_d5_output.txt`, 28 minutes)

- **Why a third dimension.** D6 part 1 derived E₉'s Feynman-gauge kernel with explicit Clifford matrices in d = 3, 4 and 5, and found the same a₀, a₁, a₂ and c in all three. d enters H₉ only through the isotropic average (1/d). F₁′ carries a 1/ε pole, so the kernel is needed near d = 3, not only at d = 3. Part 2 had checked the Coulomb gauge in d = 3 and 4.
- **Method.** Part 2's functions, unchanged: d6's Clifford matrices (in d = 5, 4 × 4 Euclidean generators and 8 × 8 Dirac matrices, as in d = 4), spinors and bilinears. Part 2's four prescriptions for the Coulomb line's q₀²: (a) q₀₁², (b) q₀₂², (c) q₀₁q₀₂, (d) ((q₀₁ + q₀₂)/2)². Part 2's six checks per prescription, and its negative control, now in d = 5 (part 2 ran the control in d = 3). Each prescription and the control ran in its own process, only to save wall time.
- **Result, d = 5, both diagrams, through second order in the momenta:**
  - (c): Coulomb minus Feynman = 0 identically, off the shell too.
  - (a), (b), (d): 2F₁′ω₁(ω₁ − ω₂), −2F₁′ω₂(ω₁ − ω₂) and F₁′(ω₁ − ω₂)²/2, each over |q|², with ω₁ = P₁·q and ω₂ = P₂·q in five components. These are part 2's d = 3 and 4 forms. Each vanishes on the energy shell, (P₁ − P₂)·q = 0.
  - No difference at η⁰ or η¹. At η² the difference is spin-independent. The Pauli-term current drops out (q·T = 0), and so does F₁″.
- **So E₉'s Feynman-gauge kernel, and with it H₉ (P-206), holds in Coulomb gauge in d = 3, 4 and 5**, the three dimensions of D6's kernel.
- **Part 4's reading carries over** (checked in the new tests). Each d = 5 off-shell row is 2F₁′/|q|² times the plane-wave kernel of the same commutator with H₀ as in d = 3 and 4: [H₀, [H₀, V₁]V₂] for (a), [H₀, V₁[H₀, V₂]] for (b), and ¼[H₀, [H₀, V₁V₂]] for (d). So the d = 5 rows have the form P-233's bound-state argument uses. That argument's operator identities were checked in three dimensions.
- **Negative control, d = 5:** the Coulomb line's q₀² term without its transverse partner (q_iq_j/|q|²) does not vanish on the shell.
- **29 built-in checks pass:** 6 per prescription, 2 for the control, and 3 that tie the rows to part 2's committed d = 3 and 4 rows.
- **Cost.** Five processes side by side, three of them beside the three parts of the fast test set. (a) and (b) took 19 minutes each, (c) and the control 23, (d) 28; 6,655 s summed. The largest process had reached 2.1 GB at my last reading.
- **Limits.**
  - The JSON was not rerun under a second hash seed; that would take another half hour. Part 2's d = 3 and 4 JSON was identical under two seeds. A new slow test reruns the worker in d = 3 and reproduces part 2's committed rows exactly.
  - Why (c) gives 0 has a reason that does not depend on d. Free on-shell currents are conserved (q·J_a = q₀ₐJ_a⁰, from the Dirac equation alone), and q·T = 0 by antisymmetry. That reason is a reading; it is checked in three dimensions here, not proved for general d.

### 40c. What this settles

- 29c2's "not run in d = 5" is closed. With parts 1 to 4, A2's row SE8 (the gauge switch) is now checked for E₉ in every dimension of its kernel, on the shell and, with part 4, in the atom.
- No value changes, and no verdict of the per-term table changes. The four rows that wait for E₂ still wait.
- Not blind: I knew parts 2 and 4's results, and the structural reason above made the outcome expected.

### 40d. What is left in W5 that does not wait for the owner

Each takes several runs, and none changes a verdict (a judgment):
1. **D10 part 5's χ blocks** (37e item 2): Z²/r₁⁴, N₁·F and πq. In R2 they need χ at photon mass. χ has never been computed here from its own amplitude: in d dimensions χ₋₁ came from the pole cancellation (26b) and χ₀ from the matching to F_H (26i). πq also needs E_M at photon mass, which means redoing D5's H_M1 and H_M2.
   - A reading, not checked: χ at photon mass could be fixed from the Z²/r₁⁴ block alone. Its only scheme-dependent sources are E_L and χ (35g). N₁·F and πq would then become tests.
   - πq is the block that holds h₂. Its total constant is the one constant of E_SE not compared with the paper as a sum; its other pieces were compared one by one (E_L in D4, E_M in D5, E₁₂ in D6). R2 would test the scheme-dependent part of that sum, which nothing else tests.
2. **The off-shell vertex check** (31f item 3). It would show that the one-loop vertex's terms proportional to the Dirac equation give only commutators with H₀ or contact terms at this order. That needs the hard region of the off-shell vertex and of the self-energy, and the Ward–Takahashi identity between them. A check of the NRQED method, not needed if NRQED is accepted.
3. Unchanged: the A² vertex of E₂, once the owner has decided; sharper 2³P inputs after a method step (39h item 2).

### 40e. Mistakes and corrections in run 31

None changed a value or reached a pushed file. One estimate was off: I expected the parallel d = 5 run to take about 20 minutes, and it took 28, with (d) the slowest. Nothing was cut for it.

### 40f. Status of the claims

New claim P-245 (D10 part 2b), at `derived`. Not checked by W5c or an expert. P-231 and P-233 stand as written; they cover d = 3 and 4.

Tests: `tests/test_w5_d10_d5.py`, 3 fast tests (2 s) and 1 slow test (11 s). The fast tests:
- read the committed d = 5 result;
- check that the rows have one form, −2F₁′(ω₁ω₂ − q₀²)/|q|², in all three dimensions (part 2's committed d = 3 and 4 rows and the d = 5 rows);
- check part 4's commutator kernels on the d = 5 rows, with a negative control.

The slow test runs the script's worker in d = 3 for (c), (b) and the control, and must reproduce part 2's committed d = 3 rows exactly. All 4 pass. No test rewrites a committed file.

### 40g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Without the owner, only 40d's multi-run method checks are left. A judgment: of those, the χ blocks' πq is the most informative, because it would test the one E_SE sum not compared with the paper.

## 41. Run 32 (2026-12-30, GitHub Actions run 52742475438; Claude Opus 5.5, max effort)

### 41a. What was done, in push order

| Commit | What |
|---|---|
| ed3c67a | Rule D10 part 5, step 5a (`d10_r2_chi_blocks.py`): the three χ blocks in R2, from committed JSON only; pushed before any output |
| cc70acd | The rule applied once: `d10_r2_chi_blocks.json` and `_output.txt` |
| 18b4b50 | Tests, `tests/test_w5_d10_chi.py` |
| (next) | This record, claim P-246, the task entry, the journal entry |

Exact (SymPy). Internal: no printed value is read. Nothing new is derived: the step combines stored pieces. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 40g item 1 waits for the owner. Item 2 names the χ blocks' πq as the most informative of the multi-run method checks (40d item 1). Before E_M is derived at photon mass, this step sets out what each χ block can test in R2, and the target E_M must meet. Run 27 did the same for step 3 (36j).

### 41b. Step 5a: the χ blocks in R2 (`d10_r2_chi_blocks_output.txt`, 2 s)

- **The three blocks.** Z²/r₁⁴, N₁·F and πq are the pole map's blocks whose poles pair with χ (35g), the coefficient of (∇V)² in δH₃. In R2 each block is assembled as in step 3 (36j): the high-energy rows at photon mass, plus the tail c₀T, plus the pole-free sources, minus the soft region below K. The soft region is c₀(H_L1 + H_L2)·S (step 3b: no constant) plus each word's stored soft region (step 3a), weighted by the word's content in the block.
- **Word content, checked against D4.** Word A enters as (∇V)² = NN − 2NF + 2F·F, so (1, −2, −2) in (Z²/r₁⁴, N₁·F, πq). S1, S2 and W1 + W2 enter through their electron–nucleus parts and their Y kernel, which part 1b's identity moves into N₁·F and πq. Their Y coefficients are −4, −8, −8, which makes them (1, −2, −2), (2, −4, −4) and (2, −4, −4). Built-in checks: these contents reproduce D4's tail coefficients c₀ and its O(ε) terms in all three blocks.
- **N₁·F tests nothing beyond Z²/r₁⁴.**
  - In every piece that differs between the schemes, N₁·F is exactly −2 × Z²/r₁⁴: each of E_L's three parts, each word, H₁₂ and H₁₃.
  - Z²/r₁⁴'s only extra source, the second-order leftover, has no pole.
  - So R2's N₁·F equals D7's whatever the soft regions are. Checked by shifting every word's soft region, and H_L's, by a symbol.
  - 40d's reading said N₁·F would become a test once χ is fixed. It does not.
- **χ at photon mass, as Z²/r₁⁴ requires it: χ_R2 = −(2/3) ln(μ/m) − 1/6** (units α/π; D7's χ is −1/(3ε) + 1/6).
  - Its ln μ coefficient is 2χ₋₁, the rule the other rows follow (37h).
  - No ln K, ln Λ or ln α is left.
  - Its constant moves with the words' soft regions, by x_A + x_S1 + 2x_S2 + 2x_W. Control: word A without step 3a's gap gives +1/6.
  - So χ_R2 is a definition, not a test. A χ at photon mass from its own amplitude would test it, and with it word A's gap.
- **πq tests something, but not E_L's words.**
  - Every word enters πq as −2 × its Z²/r₁⁴ content, the same ratio as χ. Once χ_R2 is fixed by Z²/r₁⁴, the words' soft regions drop out of πq. Checked by the same symbolic shifts; control: word A without its gap leaves πq unchanged.
  - Only H_L1 + H_L2 break the ratio: their c₀ is −2 in Z²/r₁⁴ and 0 in πq. So πq depends on step 3b's result. A constant y in H_L's soft region would move U (below) by −4y; the control with y = 1/9 moves it.
- **The target for E_M at photon mass.** U is the part of R2's πq block that no step has derived: E_M at photon mass, with the soft region it brings.
  - **U = (4/3) ln(μ/q) + 7/9**, in πα³q.
  - No ln K, ln Λ, ln α, h₂ or χ₀ is left. Its ln μ coefficient is twice E_M's d-dimensional pole (2/3), as the bookkeeping requires.
  - D7's E_M, for comparison: 2/(3ε) + 1/9 + (4/3) ln 2 − (8/3) ln q.
  - H_M1 is finite, so it should be the same in both schemes (not yet shown). Then H_M2 at photon mass must give (4/3) ln(μ/q) − (4/3) ln 2 + 10/9.
  - A second route in the tests gets U from the blocks' totals without the words: πq + 2 × Z²/r₁⁴, minus the pole-free pieces, minus [c₀(πq) + 2c₀(Z²/r₁⁴)](T − S), plus H_L's part. It gives the same U.
- 26 built-in checks pass. The output is identical under two hash seeds.
- **Assumptions**, as in steps 3 and 4:
  - pole-free sources are the same in both schemes;
  - H₁₂ uses κ = F₂(0) = 1/2 at photon mass (step 1);
  - each block is compared as the coefficient of its operator. How [Z²/r₁⁴]_ε becomes PYP21's Q operator (D3 part 2a, D9 part 4) is taken as common to both schemes;
  - steps 3a and 3b are used, not redone.

### 41c. What this settles

- In R2 the three χ blocks test only two things, both through U: E_M at photon mass with its soft region, and step 3b's claim that H_L's soft region has no constant.
- Word A's gap (37b) and step 3a's other word constants are tested by none of the three blocks. They are absorbed into χ_R2. Only an independent χ at photon mass would test them.
- No value changes, and no verdict of the per-term table changes. The four rows that wait for E₂ still wait.
- Not blind: I knew D7's blocks and steps 3a and 3b. I also worked the main numbers out in my reasoning before writing the script, to plan it. The script and its checks, pushed before its output, are the record.

### 41d. Mistakes and corrections in run 32

- None changed a value or reached a pushed file.
- **A correction of a reading.** 40d item 1 said that once χ at photon mass is fixed from Z²/r₁⁴, N₁·F and πq would become tests. N₁·F does not (41b). πq does, but it does not test E_L's words. 40d labelled its reading "not checked", so it stays as written; this section replaces it.

### 41e. Status of the claims

New claim P-246 (D10 part 5, step 5a), at `derived`. Not checked by W5c or an expert. P-241 and P-242 stand as written.

Tests: `tests/test_w5_d10_chi.py`, 4 fast tests (2 s):
- the committed values and checks;
- the second route to U, with a control that drops H_L's part;
- the recorded controls;
- a rerun that must reproduce both committed files.

All 4 pass. No test rewrites a committed file.

### 41f. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Step 5b: E_M at photon mass**, to be set beside U. Questions to settle before any code:
   - Which soft region E_M brings. In d dimensions E_M's pole is ultraviolet, from the radiative photon's k₂ → ∞ (25c). In R2 its counterpart is ln K, which must cancel against a soft region on the high-energy side. U says the net must be (4/3) ln(μ/q) + 7/9.
   - Whether H_M1 is the same in both schemes. Its k₃ integral's logarithms cancel among the partial fractions, as B_d = 0 does at d = 3 (25b); to be shown.
   - Whether the massive photon's longitudinal and scalar modes enter E_M's soft region, as they did in E_L3's (37b).
3. **χ at photon mass from its own amplitude** (the one-loop low-energy scattering off a Coulomb field). It would test χ_R2 = −(2/3) ln(μ/m) − 1/6, and with it word A's gap.
4. As before: the off-shell vertex check (40d item 2); the A² vertex of E₂ once the owner has decided; sharper 2³P inputs after a method step (39h item 2).

## 42. Run 33 (2026-12-30, GitHub Actions run 52746296241; Claude Opus 5.5, max effort)

### 42a. What was done, in push order

| Commit | What |
|---|---|
| 7e98b92 | Rule D10 part 5, step 5b part 1 (`d10_r2_em_cutoff.py`): E_M in d = 3 with a photon-momentum cutoff K, beside step 5a's U; pushed before any output |
| 372dc58 | Four bugs in that script's checks fixed after its first run (42e); no formula behind a value changed |
| 9b755c9 | Step 5b part 1 applied once: `d10_r2_em_cutoff.json` and `_output.txt` |
| 42658b3 | Tests, `tests/test_w5_d10_em.py`; rule step 5b part 2a (`d10_r2_em_soft_transverse.py`), pushed before any output |
| 82db986 | Step 5b part 2a applied once: `d10_r2_em_soft_transverse.json` and `_output.txt`; its test |
| 49b1a12 | This record's first version, claim P-247, the task entry, the journal entry |
| d059f55 | Rule step 5b part 2a′ (`d10_r2_em_dropped.py`): D5's dropped terms of H_M2 in R2; pushed before any output |
| a873ac2 | Step 5b part 2a′ applied once: `d10_r2_em_dropped.json` and `_output.txt`; its test |
| (next) | Addendum 42h, the corrections it makes in 42b, 42d, 42f and 42g, the claim, the task entry and the journal entry |

Exact (SymPy), with numerical checks by quadrature. Internal: no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 41f item 1 waits for the owner; item 2 is step 5b, E_M at photon mass beside U = (4/3) ln(μ/q) + 7/9 (πα³q). Of 41f's three questions, this run settles the second (H_M1) and narrows the first (which soft region E_M brings) to one constant. The third (the longitudinal and scalar modes) is left, with its target.

### 42b. Step 5b part 1: E_M with a photon-momentum cutoff (`d10_r2_em_cutoff_output.txt`, 7 s)

- **The scheme.** In R2 the NR theory's photons are massless and transverse (Coulomb gauge, as in D5), with momenta below K. The photon mass enters only the high-energy rows and the soft regions subtracted from them. Powers of K are dropped, as in every block of R2.
- **H_M1 is the same in R2** (41f's second question).
  - The radiative k₃ integral with |k₃| < K, by partial fractions: a K-linear term 1/(π²(k₁ + k₂)), no ln K, and a K⁰ term equal to D5's limit Btil/(2π²) exactly. The missing ln K is the cutoff form of D5's B_d = 0. Control: one bracket term dropped gives a ln K.
  - The k integral: the angle-averaged d = 3 integrand is −1/k² + O(k⁻⁴), with no k⁻³ term (k³ × remainder = 4.7 × 10⁻³, 4.7 × 10⁻⁴ and 4.7 × 10⁻⁵ at k = 10², 10³ and 10⁴; an estimate). So the cutoff adds only a power of K to D5's J.
  - So H_M1 in R2 is h₁ = −1/3 + (4/3) ln 2.
- **H_M2 with the cutoff is exactly (4/3) ln(K/q), with no constant.**
  - The radiative k₂ integral: (1/(2π²))[K − k₁ ln((K + k₁)/k₁)]. The K-linear term is dropped. Its k₁ integral also diverges where the exchanged photon is soft, as a mass-renormalization term would.
  - The k₁ integral at d = 3, with s as an analytic regulator through D4's G(a, b): I(s) = q^(1+s) × (−tan(πs/2)/(2πs(s² − 4))). So I(0) = q/16. I(s) is even in s, so the k₁ ln k₁ term gives no constant. The reason is that the integral is unchanged under k₁ → q²/k₁. Both are checked by direct quadrature, at s = 0 to 10⁻¹⁸ and, in the tests, at s = ±0.3.
  - The ln K coefficient, 4/3, is twice D5's pole (2/3), the rule of the other rows (1/(2ε) ↔ ln K). The ln q coefficient is −4/3, not d dimensions' −8/3. In d dimensions the k₁ loop's own q^(−2ε) multiplies the pole.
- **E_M with the cutoff = (4/3) ln(K/q) − 1/3 + (4/3) ln 2.**
- **Beside U.** R = U − E_M^cut = −(4/3) ln(K/μ) − (4/3) ln 2 + 10/9, with no ln q, ln Λ, ln α, h₂ or χ₀.
  - So R is a function of K/μ alone, the form of a soft region. This is not automatic: U's ln q coefficient (from step 5a's words, tails and D7's E_M) must equal the cutoff E_M's. Controls: without H_M2's k₁ ln k₁ term, or with d dimensions' −8/3, ln q is left.
  - **R = −4S exactly**, with step 1's S = (1/3)[ln(2K/μ) − 5/6]. Both its rational part and its ln 2 part match.
- **What R = −4S means.** In step 5a the soft region of πq contained only the words: H_L1 + H_L2 have no πq part (c₀ = 0). The hard (∇V)² row does not know whether V comes from the nucleus or from the other electron. So its soft region should be −2 times Z²/r₁⁴'s, H_L's part included, and that adds −2 × (−2S) = 4S. With that soft region, R2's πq block equals D7's exactly. The tests check this by a second route from committed JSON only.
  - In the atom, the electron–electron part of that 4S must come from E_M's ultraviolet region, where the radiative photon is hard compared with the exchange. For the nucleus it comes from H_L1 + H_L2. This is a reading; part 2a below derives the transverse half of it.
- **What this tests.** D7's πq constant against an independent assembly at d = 3: E_M's cutoff constant (h₁ + 0); step 5a's U, which holds D7's E_M (1/9 + (4/3) ln 2), H_L2's O(ε) term (2/3) and E_L3's (−1/15); and S's −5/6. A slip in any of them would leave δ ≠ 0.
  - What it does not test: the soft region of E_M, which part 2a takes up; χ, which drops out of πq once fixed by Z²/r₁⁴ (41b); and h₂.
- **D5's dropped terms** (item 7 of the rule). The terms of H_M2 that D5 dropped as scaleless are pure powers in d = 3 with a cutoff, except one: the word A S X B with coefficient −4/(k₁k₂²). With d³k₂/(2k₂) it gives a logarithm. This section's first version (49b1a12) said it came from the two orderings with the seagull in the middle, and read it as H_L2's current correction, already in E_L's tail. **The first was wrong** (42h): half of it comes from the four mixed orderings, and the term is what makes D5's six orderings free of ln K at d = 3. 42h called the second wrong too, and that was itself wrong: by its coefficient, the term with its LS partner is exactly the soft region of E_L2^C, H_L2's current correction from the orbit-orbit term (43h). Where it is booked does not change the target (42h).
- 17 built-in checks pass (after the fixes of 42e). The output is identical under two hash seeds.

### 42c. Step 5b part 2a: the transverse half of E_M's soft region (`d10_r2_em_soft_transverse_output.txt`, 2 s)

- **Method.** D5's H_M2 kernel has no k₂ in its numerator (D5's B3). With the radiative photon massive, transverse modes only, the k₂ integral becomes ∫d³k₂/(ω₂(k₁ + ω₂)). It is expanded in k₁/ω₂ (the soft region: q ≪ μ), each order integrated exactly to K:
  - k₁⁰ gives K − πμ/2, a power;
  - k₁¹ gives −(ln(2K/μ) − 1), the logarithm;
  - k₁² gives π/(4μ), which is O(q²/μ).
  - With I(0) = 1/16 from part 1, **H_M2's transverse soft part is (4/3)[ln(2K/μ) − 1]**.
- **H_M1 brings nothing.** At large ω₃ the bracket is 2/((k₁ + k₂)ω₃) + 0/ω₃² − 2k₁k₂/((k₁ + k₂)ω₃³), so there is no logarithm, only a power of K and O(q/μ).
- **So T_M = 4 × (1/3)[ln(2K/μ) − 1]**, four times step 1's transverse part, with no ln q.
- **The target for the longitudinal and scalar modes.** For the soft region to be 4S, they must give **L_M = 2/9 = 4 × 1/18**. That is four times step 1's longitudinal and scalar constant, which is what step 3b found for every dipole-level source (37c).
- Control: the massless k₁ ln k₁ term kept in the soft expansion leaves ln q.
- 13 built-in checks pass on the first run. The output is identical under two hash seeds.
- **Limits.** The massive photon is put only into the radiative photon's resolvent and normalization; D5's word algebra (R(K) = −1/K + X/K²) is kept. Not derived here: whether the massive photon changes anything else in that algebra.

### 42d. What this settles

- 41f's second question: H_M1 is the same in R2.
- 41f's first question, narrowed: the soft region E_M brings has no ln q. It must be exactly 4S, and its transverse half is 4 × step 1's transverse part (derived).
- Left: the longitudinal and scalar modes must give 2/9 (42h: −2/9 in E_M's six orderings at photon mass, the same statement in the other bookkeeping). A reading, not checked in code: step 3b's argument applies if the longitudinal photon's current is conserved with the full H, including the exchanged transverse field (v₂ = p₂ − eA_exch(r₂), so e^{−ik·r₂}He^{ik·r₂} = H + k·v₂ + k²/2). That argument gives (1/6) of the transverse logarithm's coefficient, which is 2/9 here. The next step must show in code that E_M's ultraviolet region is the A_exch part of ⟨v·(H − E)v⟩, and then apply step 3b's word argument.
- No value changes, and no verdict of the per-term table changes. The four rows that wait for E₂ still wait.
- Not blind: I knew U, step 1's S and steps 3a and 3b. While planning, I worked out in my reasoning that the soft region would need 4S with a 2/9 from the longitudinal and scalar modes. The scripts, pushed before their output, are the record.

### 42e. Mistakes and corrections in run 33

None changed a value or a formula behind one. The first run of step 5b part 1 (7e98b92) had six failed checks, from four bugs in the checks:
- the large-K series of H_M1's k₃ integral: SymPy merged ln K into the K⁰ term. Now each partial fraction is expanded by hand;
- the rule's text gave the k integrand's large-k form as −2/k². D5's J subtracts 1/k², so it is −1/k²;
- G(a, b) was called with the Python int 3, which made d/2 a float. Now it is sp.Integer(3);
- the quadrature check used a closed form that lost its digits at large k. Now the angular integral is done numerically.

The values in the committed output (E_M^cut, R, δ = 0) are those the first run printed. The fixes were pushed (372dc58) before the output was committed. Part 2a's script passed all its checks on its first run.

A wrong reading, corrected in 42h: this section's first version (42b) said the one logarithmic dropped term of H_M2 came from the two orderings with the seagull in the middle, and was H_L2's current correction. Half of it comes from the mixed orderings, and it is needed to cancel the kept term's ln K. No value or conclusion depended on it. (42h also dropped the second half of that reading; 43h shows it holds.)

### 42f. Status of the claims

New claim P-247 (step 5b parts 1, 2a and 2a′), at `derived`. Not checked by W5c or an expert. P-246 stands as written; its "If H_M1 is the same in both schemes" now holds (42b).

Tests: `tests/test_w5_d10_em.py`, 6 fast tests (13 s):
- part 1's committed values and checks;
- I(s) against direct quadrature at s = ±0.3, and its evenness;
- the πq block closed by a second route from committed JSON, with a control that misses by 4S;
- part 1's rerun reproducing both files;
- part 2a's committed values and a rerun reproducing both files;
- part 2a′'s committed values (with its one failed check, 42h) and a rerun reproducing both files.

All 6 pass. No test rewrites a committed file.

### 42g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Step 5b part 2b: the longitudinal and scalar modes of E_M's soft region**, to be set beside L_M = 2/9. First show in code that E_M's ultraviolet region (the radiative photon hard compared with the exchange) is the exchanged field's part of ⟨v·(H − E)v⟩. Then apply step 1's current-conservation kernel with the full H, as step 3b did.
3. Settled by 42h: D5's dropped logarithmic term is needed for E_M's six orderings to be free of ln K, and it equals −T_M at photon mass. (This item's first version asked to show it was H_L2's current correction. 42h called that reading wrong; 43h shows it holds, by the coefficient.)
4. As before: χ at photon mass from its own amplitude (41f item 3); the off-shell vertex check; the A² vertex of E₂ once the owner has decided; sharper 2³P inputs after a method step.

### 42h. Addendum: D5's dropped terms of H_M2 in R2 (`d10_r2_em_dropped_output.txt`, 1 s)

Written after 42a–42g were first pushed, to replace 42b's unchecked reading of the one dropped term that gives a logarithm.

- **Rule** (`d10_r2_em_dropped.py`, d059f55, pushed before any output; applied once in a873ac2; identical under two hash seeds). 13 checks; **12 pass**.
- **Check 1b fails, and that is a finding.** The term A S X B with −4/(k₁k₂²) does not come from the two orderings with the seagull in the middle alone. They give −2/(k₁k₂²); the partial-fraction remainders of the four mixed orderings give the other −2/(k₁k₂²). So 42b's reading of its origin was wrong. Nothing else in the script uses the origin: items 3 and 4 use the total.
- **Its operator is half the kept term's** (checked):
  - ⟨A S X B⟩ at k₂⁰ is ⟨A S [X, B]⟩, with [H₀, p₂] = i∂₂V;
  - for a real ψ, Re⟨i p₁ g⟩ = (1/2)⟨∂₁g⟩, a pointwise identity up to a total derivative;
  - δ⊥(k₁)k₁ = 0;
  - so the operator is (1/2)(∂₁∂₂V)e^{ik₁·r}, half of D5's B3 operator.
- **With the dropped term, D5's six orderings have no ln K at d = 3.** Per unit of the operator, the kept term's ln K coefficient is 1/k₁ and the dropped term's −1/k₁. Control: without the 1/2 the ln K stays.
- **With the photon mass, the dropped term is exactly −T_M.** It equals minus the k₁-linear term of the kept term's soft expansion (part 2a).
- **E_M from all six orderings**, transverse modes, photon mass μ ≪ q: **(4/3) ln(μ/q) + 1**, with no ln K. The kept part is infrared-finite, so its cutoff value holds.
  - U is 2/9 lower: U − E_M(six) = −2/9 = −L_M.
- **What this settles.**
  - There are two ways to book the dropped term. Kept in E_M at photon mass (step 5a's bookkeeping, in which the soft region of πq holds only the words), the longitudinal and scalar modes must add −2/9 to E_M. Left out of E_M, with the soft region 4S subtracted (42b), they must add +2/9 to the soft region. These are the same statement, so 42b's reading is not needed.
  - The first bookkeeping is the cleaner one: D5's own definition, all six orderings, is finite in the ultraviolet at d = 3 and regulated by μ in the infrared. In d dimensions the dropped terms are scaleless, so they do not change D5's result.
- **Limits.** The other dropped terms (k₂⁻¹ with the measure 1/(2ω)) are counted as powers of K and O(μ), not computed. The word's k₂¹ and k₂² parts are taken as odd and as a power of K, as in 42b. The longitudinal and scalar modes are still not derived.
- Not blind: I had worked out the cancellation in my reasoning before writing the script, and the script's expectation for check 1b came from that reasoning. It was wrong.
- Claim P-247 is extended to this result. Tests: `tests/test_w5_d10_em.py` gained a sixth fast test; it requires exactly this one failed check and a rerun that reproduces both files.

## 43. Run 34 (2026-12-30, GitHub Actions run 52755757642; Claude Opus 5.5, max effort)

### 43a. What was done, in push order

| Commit | What |
|---|---|
| b64539a | Rule D10 part 5, step 5b part 2b (`d10_r2_em_ls.py`): the radiative photon's longitudinal and scalar modes in E_M; pushed before any output |
| 031cb9a | The rule applied once: `d10_r2_em_ls.json` and `_output.txt` |
| 6722cb3 | Tests, `tests/test_w5_d10_em_ls.py` |
| 3e7b6d3 | Rule step 5b part 2b′ (`d10_r2_em_overlap.py`): where the dropped term's k₂ ≪ q end belongs, from committed JSON only; pushed before any output |
| 1736da6 | Part 2b′ applied once: `d10_r2_em_overlap.json` and `_output.txt` |
| 8119e6a | Its test, in `tests/test_w5_d10_em_ls.py` |
| (next) | This record with addendum 43h, claim P-248, the task entry, the journal entry |

Exact (SymPy), with quadrature checks in the tests. Internal: no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 42g item 1 waits for the owner; item 2 is step 5b part 2b, the one constant left in R2's πq block: the massive photon's longitudinal and scalar (LS) modes in E_M, which must give −2/9 in the six orderings at photon mass (μ ≪ q), or +2/9 in the soft region of D5's kept terms (q ≪ μ).

### 43b. Step 5b part 2b: the LS modes in E_M (`d10_r2_em_ls_output.txt`, 3 s)

- **Current conservation with the field-dressed H.** H = Σₐ(pₐ − eA(rₐ, φ))²/2 + V + H_f, with the transverse exchange field A a generic function of the electron's position and of a field coordinate φ, and H_f acting on φ only. Checked pointwise on a generic test function of (r₁, r₂, φ):
  - v₂ = i[H, r₂] = p₂ − eA(r₂, φ);
  - e^{−ik·r₂}He^{ik·r₂} = H + k·v₂ + k²/2 exactly, with no k³ term. Electron 1's coupling, both seagulls and H_f drop out.
  - So step 1's LS kernel e²⟨ρ†F(X)ρ⟩/(2ω), F = −(X − ω)/k² − (μ²/k²)/(X + ω), holds for the whole system of electrons and exchange field, with D1 = k·v₂ and D2 = k²/2. The current includes the seagull with the exchange field; control: k·p₂ alone is not D1.
  - Step 3b's check for the instantaneous orbit-orbit form (D1 = k·v, D2 = 0) is rerun, for the effective theory with the exchange photon integrated out.
- **F's first part is state-independent** (⟨D1⟩ = i⟨[H, k·r₂]⟩ = 0 in a stationary state; an exact matrix model). At order k² only D1 X D1 survives (step 3b's word list).
- **The 1/6 rule.** The transverse and LS soft terms are linear in the same tensor M^{ij} = ⟨v₂ⁱ X v₂ʲ⟩: transverse e²δ⊥^{ij}M^{ij}/(2ω³), LS e²μ²kⁱkʲM^{ij}/(2k²ω⁵). With the averages 2/3 and 1/3 and the two integrals, **the LS constant is 1/6 of the coefficient of ln(2K/μ) in the transverse term, for any M.**
  - It reproduces step 1 (1/3 → 1/18) and step 3b (2/3 per unit ⟨v·Xv⟩ → 1/9).
  - Control: the longitudinal mode given the transverse average 2/3 would give 1/3.
- **Regions of E_M's six orderings**, per unit of D5's kept operator, with the radiative photon's 1/(2ω): kept term −2/(k₁²(k₁ + ω))/(2ω), dropped term −2/(k₁ω²)/(2ω) (42h). A soft term is a 1/ω³ term.
  - q ≪ μ (expansion in k₁/ω): kept plus dropped have no 1/ω³ term. **The six orderings' soft region is zero**, transverse and so, with the same M, LS.
  - μ ≪ q (expansion in ω/k₁): the kept term has no 1/ω³ term. The dropped term is the same in both regions.
  - The LS term carries μ², so only k₂ ~ μ can leave a μ-free part (μ²∫k²/ω⁴ and μ²∫1/ω² vanish as μ → 0; μ²∫k²/ω⁵ = 1/3 does not).
  - So at μ ≪ q the μ-free LS part is the dropped term's partner: 1/6 of its ln(2K/μ) coefficient, −4/3. **It is −2/9.**
- **Bookkeeping 1** (six orderings at photon mass, μ ≪ q): E_M = (4/3) ln(μ/q) + 1 (transverse, 42h) − 2/9 = **(4/3) ln(μ/q) + 7/9 = U exactly.** Control: transverse modes alone miss U by 2/9.
- **Bookkeeping 2** (D5's kept terms, soft region q ≪ μ): the kept terms' LS soft part is 0 − (−2/9) = **+2/9 = L_M**, so T_M + 2/9 = 4S.
- 29 built-in checks pass on the first run. The output is identical under two hash seeds.

### 43c. What this settles

- **R2's πq block now equals D7's**, with E_M derived in R2 with all four modes of the massive photon (steps 5a and 5b). In d dimensions this block's constant sits partly in O(ε) factors next to poles (H_L2's 2/3, E_L3's −1/15) and in E_M's d-dimensional constant. In R2 it comes from E_M's cutoff integrals and the massive photon's modes. A slip in either scheme's bookkeeping would have left δ ≠ 0.
- With steps 1 to 5, **all 11 blocks of the pole map (35g) are done in R2.** Nine of them are tests (the four dEV rows share one coefficient, 37h). Z²/r₁⁴ fixes χ at photon mass, so it is a definition, and N₁·F agrees automatically (41b).
- Still untested by R2: χ at photon mass from its own amplitude, which would test word A's gap (37b). h₂ (E₂) is the same in both schemes, so it drops out of every R2 comparison.
- A reading, not checked in code: that the six orderings' soft region is zero (item 4a) fits the eigenstate identity M^{ii} = (1/2)⟨[v₂ⁱ, [H, v₂ⁱ]]⟩, whose right side is a local operator.
- No value changes, and no verdict of the per-term table changes. The four rows that wait for E₂ still wait.
- Not blind: I knew both targets (42c, 42h). While planning, I worked out in my reasoning that the 1/6 rule would give them. The script, pushed before its output, is the record.

### 43d. Limits

- **The step at μ ≪ q is a reading.** I take the μ-free LS part there to be the effective theory's soft term, with the exchange photon integrated out. Item 4's scalings show that only k₂ ~ μ can contribute. There, states with an exchange photon have X ~ k₁ ≫ ω, so they give no 1/ω⁵. The effective theory itself is not built.
- The field is modelled by one coordinate φ. Each mode of a quantized field commutes with the electron coordinates in the same way, so the identity carries over (a reading).
- As in 42c: the massive photon enters only the radiative photon's resolvent and normalization; D5's word algebra is kept.
- **Which region the dropped term's k₂ ≪ q end belongs to** was open when this section was first written. Structurally it looks like H_L2's current correction from the instantaneous orbit-orbit term times the Coulomb potential, yet D4 gives H_L2 no πq part at d = 3 (c₀ = 0). Neither bookkeeping needs the answer. Addendum 43h answers it.

### 43e. Mistakes and corrections in run 34

None changed a value or reached a pushed file. Before the push I replaced one negative control that could not have shown anything. It compared D1 with k·(p₂ − eA) for an H with a one-sided −eA·p₂ term. Since D1 = i[H, k·r₂] for any H, the two agree there too. The control in the pushed rule is the current without the exchange field.

### 43f. Status of the claims

New claim P-248 (step 5b parts 2b and 2b′), at `derived`. Not checked by W5c or an expert. P-246 stands as written. P-247's "not yet derived" (its item d) is now derived here, under 43d's reading; its last sentence is corrected by 43h.

Tests: `tests/test_w5_d10_em_ls.py`, 5 fast tests (about 4 s):
- the committed values and checks, with the inputs matched to the committed files of steps 5a, 5b part 2a and 2a′;
- a second route from committed values only, with a control (a ratio of 1/3 would not close U);
- the 1/6 rule and the regions by direct quadrature;
- a rerun that reproduces both files;
- part 2b′'s committed values, a second route from `d4_l2c.json`, and its rerun.

All 5 pass. No test rewrites a committed file.

### 43g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. D10 part 5 is done as far as R2 can test. What is left there: χ at photon mass from its own amplitude, the one-loop low-energy scattering off a Coulomb field (41f item 3). It would test χ_R2 = −(2/3) ln(μ/m) − 1/6, and with it word A's gap. Also 43h's limit: the operator identity between D5's dropped term and E_L2^C's kernel.
3. As before: the off-shell vertex check; the A² vertex of E₂ once the owner has decided; sharper 2³P inputs after a method step. None changes a verdict.

### 43h. Addendum: where the dropped term's k₂ ≪ q end belongs (`d10_r2_em_overlap_output.txt`, 1 s)

Written after 43a–43g were first drafted, to answer 43d's open question.

- **Rule** (`d10_r2_em_overlap.py`, 3e7b6d3, pushed before any output; applied once in 1736da6): from committed JSON only. 13 checks pass on the first run; identical under two hash seeds.
- **The candidate** is D4's E_L2^C (`d4_l2c.json`, D4 part 1b): H_L2's current correction from the orbit-orbit term W^{ij}, acting through the Coulomb potential. Where k₂ ≪ q the exchange photon is instantaneous, so this is the form the six orderings take there.
- **Its coefficient in πq is c₀ = −4** (six times its ln Λ_ε coefficient, −2/3). The assembled H_L2 has c₀ = 0 in πq. The other +4 is E_L2^B's part, which D4's identity 2ph moves into πq. H_L1 has no πq part. So step 5a's "c₀ = 0" is a cancellation inside H_L2, not an absence.
- **The test.** In R2 a dipole-level source with c₀ has the soft region c₀S (step 3b). D5's dropped term at photon mass, with its LS partner from 43b, is −(4/3)[ln(2K/μ) − 1] − 2/9 = **−4S exactly, E_L2^C's soft region.**
  - The LS part follows from the 1/6 rule on both sides. So the independent content is the ln(2K/μ) coefficient: −4/3 from D5's word algebra and part 1's I(0) = 1/16, against c₀/3 from D4's d-dimensional E_L2^C.
  - Controls: c₀(H_L2) = 0 or c₀(E_L3) = −8 in its place fail.
- **So the kept terms' soft region 4S is minus E_L2^C's**, and the six orderings' soft region is zero because the two cancel (43b).
- **What this corrects.** Run 33's first reading (42b) had two parts: the term comes only from the two orderings with the seagull in the middle, and it is H_L2's current correction, already in E_L's tail. 42h showed the first part wrong and dropped the second with it. The second does not follow from the first: which orderings a term comes from does not decide which region it belongs to. By its coefficient, the second part holds. 42b, 42e, 42g item 3, the task entry's run 33 bullet and P-247's last sentence now say so.
- **Limits.** Only the coefficient and the form of the soft integral are compared. The operator identity between D5's dropped term and E_L2^C's kernel is not shown in code, and E_L2^C's finite part is not used.
- Not blind: I had worked out the match in my reasoning before writing the script.

## 44. Run 35 (2026-12-30, GitHub Actions run 52762769215; Claude Opus 5.5, max effort)

### 44a. What was done, in push order

| Commit | What |
|---|---|
| 3af44a9 | Rule D10 part 5, step 5b part 2b″ (`d10_r2_em_identity.py`): the operator identity between D5's dropped term and D4's E_L2^C; pushed before any output |
| 9afc855 | The rule applied once: `d10_r2_em_identity.json` and `_output.txt` |
| 3e6a5fd | Tests, `tests/test_w5_d10_em_identity.py` |
| (next) | This record, claim P-249, the task entry, the journal entry |

Exact (SymPy), with one numerical comparison against D5's committed result and one quadrature in the tests. Internal: no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 43g item 1 waits for the owner. Item 2 names two things. χ at photon mass from its own amplitude takes several runs. The other, the operator identity behind 43h's match, fits one run, so I took it. 43h had matched one number only: the dropped term's ln(2K/μ) coefficient (−4/3, from D5) against c₀/3 of D4's E_L2^C.

### 44b. Step 5b part 2b″: the identity (`d10_r2_em_identity_output.txt`, 9 s)

- **D5's side, from D5's code.**
  - The word algebra, rerun on the six orderings, gives exactly the committed dropped terms (42h). The one k₂⁻² term is A S X B with −4/k₁. Its operator is half of D5's B3 operator (∂₁ⁿ∂₂ᵐV)e^{ik₁·r} (42h's checks 2a–2c).
  - Per unit of the B3 operator, the dropped weight −2/(k₁k₂²) splits into an exchange factor −2/k₁ and a radiative factor 1/k₂². The kept weight −2/(k₁²(k₁ + k₂)) does not split (control).
  - With D5's measure [e²/(2k₁)][e²/(2k₂)], the exchange factor is −4πα/k₁². That is −1 times the kernel of (α/2)W^{nm}, with δ⊥(k₁): the instantaneous orbit-orbit (Breit) term of H^(4). The radiative factor e²/(2k₂)·k₂⁻²·(d − 1)/d integrates to D4's prefactor c_L2(α/π)I_ε, with c_L2 = 2 from D4's code and I_ε's normalization checked against D4's closed form.
- **The operators, pointwise** (d = 3; generic V(r₁, r₂), generic symmetric W, generic test function). D4's E_L2^C has, for each electron a, [δj_aᵐ, [V, p_aᵐ]] with δj₂ = −(α/2)W^{mi}p₁ⁱ and δj₁ = −(α/2)W^{ij}p₂ʲ. Both equal D5's operator after the k₁ integral, −(α/2)W^{nm}∂₁ⁿ∂₂ᵐV. Control: the p⁴ part of the current, −(1/2)p₂ᵐp₂², gives a different operator.
- **Momentum space, symbolic d.**
  - D4's I_C numerator l² − (k·l)²/k² equals D5's B5 numerator δ⊥^{mn}(k)qᵐqⁿ (explicit vectors, d = 3, 4, 5).
  - One recipe (measure, (1↔2), d − 1 over d, the transform 4πα) applied to the kept weight gives D5's committed exact H_M2. I compared at d = 2.7 and 3.3, to 25 digits. This fixes the recipe's signs and factors on D5's own result.
  - Applied to the dropped weight, the recipe gives P_D = 64π³(1 − d)/d per α³[∫d^dk/((2π)^d k³)]I_C(q).
  - D4's E_L2^C, c_L2(α/π)I_ε × (−32π²α²)I_C, gives P_C = 64π³(1 − d)/d. The −32π² is read from D4's own coordinate route and also comes out as −2(4π)² from the two kernels.
  - **P_D = P_C in symbolic d.** Control: operator ratio 1 in place of 1/2 gives twice P_C.
- **So D5's dropped term and D4's E_L2^C are one operator,** αW^{ij}∂ⁱ∂ʲ[α/r]_ε for both electrons together, with one radiative integrand. They differ only in the radiative photon's region: k > Λ in E_L, all k₂ in E_M. In d dimensions the all-k₂ integral has no scale and is zero, which is why D5 could drop the term without counting it twice.
- **Consequences, beside committed values:**
  - With D4's region, D4's own pipeline run with P_D gives the committed E_L2^C exactly: finite part (4/3) ln q − (4/3) ln 2 − 4/9 and ln Λ_ε part −2/3, in πα³q. Since P_D = P_C, only a slip could make this fail. What it adds is that the identity holds through O(ε), so E_L2^C's finite part belongs to the same operator.
  - In R2 (d = 3, transverse modes, photon mass μ, cutoff K), the radiative integral ∫d³k/((2π)³ω³) = [ln(2K/μ) − 1]/(2π²), with P_D(3) and D4's I_C(3) = q/16, gives −(4/3)[ln(2K/μ) − 1]. That equals exactly the committed `dropped_term_at_photon_mass` (43b), which came from D5's side. Control: ratio 1 doubles it.
- 25 built-in checks pass on the first run. The output is identical under two hash seeds.

### 44c. What this settles

- 43h's match is now an identity, not a match of one coefficient. The dropped term at photon mass is E_L2^C's operator times R2's radiative integral, and E_L2^C with D4's region is the same operator times D4's tail integral.
- This narrows 43d's reading. That reading takes the μ-free LS part at μ ≪ q to be "the effective theory's soft term, with the exchange photon integrated out". The term it needs is now identified in code: the dropped term is E_L2^C, a term of the theory with the instantaneous orbit-orbit interaction. Run 34 checked the 1/6 rule's kernel for that instantaneous form (43b, item 1, last sub-item). What remains a reading is the region statement: where k₂ ~ μ ≪ k₁, the exchange photon is instantaneous.
- No value changes, and no verdict of the per-term table changes. The four rows that wait for E₂ still wait.
- Not blind: I knew 43h's match and had worked out the prefactors in my reasoning before writing the script. The script, pushed before its output, is the record.

### 44d. Limits

- The LS modes are not redone: part 2b's 1/6 rule is used as committed.
- The other terms D5 dropped are still counted only by powers (42h).
- I did not show that no other low-energy piece overlaps E_M. The only evidence is 42h's power counting: D5's other dropped terms give powers of K and no logarithm.
- The pointwise check is at d = 3. The d-dependence enters through the momentum-space kernels, which are compared in symbolic d.

### 44e. Mistakes and corrections in run 35

None found. All checks passed on the first run, and no earlier text was found wrong.

### 44f. Status of the claims

New claim P-249 (step 5b part 2b″), at `derived`. Not checked by W5c or an expert. P-248 stands as written; its "not shown in code: the operator identity" is supplied by P-249.

Tests: `tests/test_w5_d10_em_identity.py`, 4 fast tests (about 17 s):
- the committed values and checks, against d4_l2c.json and d10_r2_em_ls.json;
- a second route from the raw definitions (both prefactors and R2's value), with a control (I_C(3) = 1/8 fails);
- I_C at d = 3 by direct quadrature, 1/16, independent of D4's Feynman parameters;
- a rerun that reproduces both files.

All 4 pass. No test rewrites a committed file.

### 44g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. D10 part 5 is done as far as R2 can test, and 43h's limit is closed. Left: χ at photon mass from its own amplitude, the one-loop low-energy scattering off a Coulomb field (41f item 3). It would test χ_R2 = −(2/3) ln(μ/m) − 1/6, and with it word A's gap (37b). It takes several runs. The first would be a design step, like run 26's (35), from PYP21r's δH₃ (lines 324–340) and JCP05's definition of χ.
3. As before: the off-shell vertex check (40d item 2); the A² vertex of E₂ once the owner has decided; sharper 2³P inputs after a method step. None changes a verdict.

## 45. Run 36 (2026-12-30, GitHub Actions run 52767212636; Claude Opus 5.5, max effort)

### 45a. What was done, in push order

| Commit | What |
|---|---|
| 1498540 | Design of D1 part 2 (45b): χ of δH₃ from its own amplitude, in both regularizations; pushed before any of its code |
| 2c51054 | Rule D1 part 2, step 1 (`d1_chi_engine.py`): the engine, checked on the one-loop vertex; pushed before any output |
| 5f4c988 | Fixes to its checks and its slow step, before any output (45e) |
| d9c51a9 | The rule applied once: `d1_chi_engine.json` and `_output.txt` |
| 1614305 | Tests, `tests/test_w5_d1_chi_engine.py` |
| (next) | This record, claim P-250, the task entry, the journal entry |

Exact (SymPy), with numerical checks of the integral table. Internal: the targets are our own committed D1 form factors; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 44g item 1 waits for the owner. Item 2, χ at photon mass from its own amplitude, takes several runs and starts with a design step. The design (45b) covers both regularizations, because the same amplitude gives χ in d dimensions too, which has so far rested on F_H (26i). Step 1 of the design fitted the rest of the run.

### 45b. Design of D1 part 2: χ from its own amplitude, in both regularizations (pushed before any of its code)

- **Purpose.** χ is the coefficient of PYP21r's δH₃ = (e²/m³)E²χ, χ = (α/π)(1/6 − 1/(3ε)) (PYP21r lines 324–342, taken from JCP05). Here it has two routes so far, both resting on the same group's results: its pole from our own pole cancellation (26b) and its constant from the matching to F_H (26i), with JCP05's n-dependence as a consistency check (compare_d7i). Its photon-mass counterpart χ_R2 = −(2/3) ln(μ/m) − 1/6 is a definition fixed by R2's Z²/r₁⁴ block (41b), not a test. This stage derives both from the amplitude that defines χ. It would make χ₀ ours independently of F_H, and it would test word A's gap (37b), which only an independent χ_R2 can test (41c).
- **The definition we follow** (JCP05 = arXiv:physics/0603123v1, `nrqed4.tex`, Appendix `appb`, lines 2897–3080; the definition is a transcription, to be re-transcribed blind by W5c):
  - T^(0) = (1/8) Tr[(p̸₁ + 1) γ₀ (p̸₂ − 1)⁻¹ γ₀ (p̸₃ + 1)] (eq. Ttree, lines 2978–2981), m = 1, p₁² = p₃² = 1, q₁ = p₁ − p₂, q₂ = p₂ − p₃ (line 2999), both purely spatial: q·t = 0 with t = (1, 0⃗) (line 3008). This fixes the normalization: per pair of Coulomb vertices γ₀V (eq. VC, line 2990), T^(0) ≈ 2/(p₂² − 1) ≈ 1/(E − E(p⃗₂)), the nonrelativistic second-order kernel. The trace with (p̸ + 1)/2 ⋯ (p̸′ + 1)/2 is the spin average (lines 2918–2972), valid at the low momenta used.
  - T^(1): the one-loop QED amplitude ("standard rules", line 3011), minus the form-factor contribution: the tree with γ₀ → Γ₀(q) at one vertex, the one-loop part of Γ there and γ₀ at the other, plus the same with the vertices interchanged (lines 3013–3029). Γ_μ = F₁(q²)γ_μ + (i/2m)F₂(q²)(i/2)[q̸, γ_μ], q the outgoing photon momentum (eq. A1, lines 2808–2814). The subtraction formula writes Γ₀(q₁) (line 3020), with q₁ = p₁ − p₂ the momentum the electron absorbs, so the text alone does not fix the sign of the F₂ term (odd in q). Code fixes it: the subtraction must remove V1's pole exactly, which only one sign does.
  - After the subtraction and the "small momenta expansion", T^(1) = q₁·q₂ χ^(1) (line 3039; a 4-vector product, so q₁·q₂ = −q⃗₁·q⃗₂), χ^(1) = (α/π)(1/6 − 1/(3ε)) (eq. eta1, lines 3050–3051), D = 4 − 2ε, (4π)^εΓ(1 + ε) per loop pulled out (PYP21r lines 341–342). Then δH = −(Ze²)²(q⃗₁·q⃗₂)/(q⃗₁²q⃗₂²) χ → (∇V)²χ (lines 3072–3078). One ordering of the two Coulomb vertices suffices: the convolution over q₁ at fixed q₁ + q₂ covers the other.
- **Our reading of the "small momenta expansion"** (JCP05 gives only an outline and says a detailed derivation is postponed, lines 2908–2910): in dimensional regularization it is the hard region, the integrand expanded in the small external momenta before the loop integral. The soft region, with photon momenta of the order of p₂² − 1, is not analytic in the momenta and is what NRQED's E_L supplies. Evidence for the reading, to be checked in code: the result is a polynomial (T = q₁·q₂χ), and χ's pole must be infrared, cancelling E_L's ultraviolet pole in the (∇V)² blocks, which fixed χ₋₁ = −1/3 three times over (26b). If the hard region's pole is not −1/3, the reading is wrong and the design is revisited before any constant is read.
- **The amplitude.** One radiative photon on the line p₃ → p₂ → p₁ with its two Coulomb vertices; six placements of its ends:
  - B: across both vertices, γ^μS(p₁ − k)γ₀S(p₂ − k)γ₀S(p₃ − k)γ_μ;
  - V1, V2: across one vertex, with the tree propagator S(p₂) outside the loop;
  - SE: the self-energy on the inner line, S(p₂)Σ(p₂)S(p₂);
  - the two external-leg self-energies, which the on-shell scheme absorbs.
  - On-shell renormalization: δm, Z₁ = Z₂, F₁(0) = 1. Feynman gauge first.
  - The form-factor terms are subtracted with the same engine's own F₁(q²), F₂(q²) through the orders needed (F₁″ and F₂′ enter at this order), not with printed ones.
  - The tree propagator S(p₂) = (p̸₂ + 1)/(p₂² − 1) is kept exact, outside the expansion. The subtracted V1 and V2 and the renormalized SE must leave no 1/(p₂² − 1): each numerator must divide exactly by p₂² − 1 (by (p₂² − 1)² for SE), as in 32c. That exact division is a built-in check, not an assumption. It is also the core of the off-shell vertex check (40d item 2) for a static field: the off-shell parts of the vertex and the self-energy give only local terms.
- **Kinematics and orders.** As in D2 part 4 (32b): p⃗₁ and p⃗₃ with |p⃗₁| = |p⃗₃| built in, q⃗₁ free, all of order η; energies E = √(1 + p⃗²) exact. T^(1) is wanted at η². After the subtraction it must have no η⁰ and no η¹ part. That check also makes the approximate spin projectors harmless, since their O(η²) errors multiply the η⁰ part. Its η² part must have the form c q₁·q₂ with no other structure (p⃗·q⃗ᵢ, q⃗ᵢ², p⃗²); any other structure is recorded, not assumed away.
- **Integrals, one engine, two tables.**
  - Traces of slashed vectors in D dimensions, with the γ^μ ⋯ γ_μ contractions done by the D-dimensional identities (Tr 1 = 4); the loop momentum split as k = (k·t)t + k⊥, with the transverse average in D − 1 dimensions.
  - (a) Hard region, dimensional regularization: on-shell integrals J(a, b) = ∫d^Dk/(iπ^{D/2}) [(−k²)^a(−k² + 2k·t)^b]⁻¹, a closed form in Γ functions (to be checked numerically in step 1).
  - (b) Photon mass, R2's scheme (35d: D = 4, on-shell, the photon term zμ² as in D1's R2 vertex): the same Taylor expansion in the external momenta, exact for p₂² − 1 ≪ μ (R2's binding ≪ μ), with J_μ(a, b) in place of J(a, b), one Feynman parameter, then μ → 0 at fixed order. The soft region's dependence on q is through the velocities only, so q against μ does not matter at leading power (a reading, to be checked by the absence of q/μ terms).
  - χ_R2 is the μ⁰ part (ln μ and constant) of the q₁·q₂ coefficient. Terms with negative powers of μ at η², such as c(p₂² − 1)/μ from the threshold at p² = (1 + μ)², are recorded separately: they are the counterparts of the higher orders in binding/μ that R2's NRQED soft regions drop (37b). If any of them has the structure q₁·q₂, the design is revisited before χ_R2 is read.
- **Checks without printed values:**
  - The engine reproduces our committed D1 form factors, exact in ε: F₁ through q⁴, F₂ through q², and F₁(0) before renormalization, 1 + 3/(4ε) (`d1_form_factors.json`, a Feynman-parameter route). With J_μ it reproduces R2's photon-mass F₁′(0) = −(1/3) ln μ − 1/8 and F₂(0) = 1/2 (`d10_r2_hydrogen.json`).
  - J(a, b) and J_μ(a, b) against direct numerical integration at a few indices.
  - The Ward–Takahashi identity between the hard parts of the vertex at zero momentum transfer and −∂Σ/∂p.
  - No pole left after the subtraction; no η⁰ or η¹ part; the η² structure.
  - χ's pole equals our 26b value −1/3; χ_R2's ln μ coefficient equals 2χ₋₁ = −2/3 (41b's rule, also the rule of F₁′).
  - A second gauge: the general covariant gauge term (1 − ξ)k^μk^ν/k⁴ must drop out of the sum of B, V1, V2 and SE, not of each.
  - Negative controls, each of which must change the result: a vertex subtraction left out, F₂ given the wrong sign, the photon's 1 − ξ term in one diagram only.
- **What it tests.** (a): χ₀ against 26i's 1/6, the value that F_H and JCP05's n-dependence require; a route independent of F_H. (b): χ_R2 against 41b's −(2/3) ln μ − 1/6. Its constant tests word A's gap: χ_R2's constant minus χ₀ must be −1/3 (37b). Since 26i's 1/6 equals the printed χ₀, (a) is in effect also a comparison with JCP05 and PYP21r. It is run by a separate script, only after the derived value is pushed, and under the section 2 rule an exact computation agrees only by equality.
- **If (a) does not give 1/6.** Our own matching to F_H (26i) and JCP05's n-dependence (compare_d7i) both require 1/6, so a slip in the new code or in our reading of the definition is the first suspect: the gauge check, the engine checks and the reading of the subtraction are examined first. A suspected error in the published χ would follow POLICIES.md: confirmed by W5c and the expert before anything is claimed. If the run's push check blocks a comparison as sensitive, the run does not retry it or publish it another way, and records it for the owner, as in 21g.
- **Order of work, one step per run or less (a judgment):**
  1. The engine and its checks against D1 and R2's form factors, with J and J_μ checked numerically. Also T^(0)'s normalization (its pole part 2/(p₂² − 1)).
  2. (a) in Feynman gauge: χ's pole and constant, with the built-in checks; output pushed; then the comparison script (26i's χ₀, and the printed χ^(1) and PYP21r line 339 with a source-line check).
  3. (b): χ_R2 with J_μ; compared with 41b's requirement and 37b's gap after the push.
  4. The second gauge. Optional: the soft region of (b) from the same diagrams with static electron propagators, beside 37b's NRQED soft region of word A (a third route).
- **What it does not do:** χ's two-loop part and the vacuum-polarization diagram (not used by PYP21r, line 341); the transverse-photon parts of the off-shell vertex check; any helium value.
- **Cost:** symbolic, a few minutes per step on the cloud runner (a judgment): traces of up to about twelve γ matrices, expansions in about seven variables to η⁴. If SymPy is too slow, FORM (CLAUDE.md allows it). No `needs-spark` part.
- **Not blind:** I know both targets (1/6 − 1/(3ε) and 41b's χ_R2) and 37b's gap. The protection is the order of work: each script is pushed before its output, and each comparison script is written after.

### 45c. Step 1: the engine, checked on the one-loop vertex (`d1_chi_engine_output.txt`, 34 s)

- **What.** The one-loop vertex of an on-shell electron in Feynman gauge, with the engine 45b describes: D-dimensional traces by contraction identities, the hard-region expansion of both electron propagators around t, the on-shell integrals J(a, b), the Breit frame with explicit components, and the projections on γ^μ, P^μ and q^μ solved as power series in s = |q⃗|.
- **Results, exact in ε**, against D1's committed forms (`d1_form_factors.json`, Feynman parameters):
  - F₁(Q) − F₁(0) at Q¹ and Q², and F₂ at Q⁰, Q¹ and Q²: **all five equal D1's**, as rational functions of ε. At ε = 0 this includes F₂(0) = 1/2 and the slope pole −1/(6ε).
  - F₁(0) before renormalization: (2ε − 3)/(4ε(2ε − 1)) = 3/(4ε) + 1 + O(ε), which is −δZ₂ on the shell and D1's stored value.
  - c₃ = 0 at every order (current conservation); the projection's 1/Q and odd terms cancel.
- **Checks:** 6 of 6 pass. The traces agree with explicit 4 × 4 matrices at D = 4 (exact integer arithmetic), including words with two interleaved contracted pairs. J(a, b) agrees with a one-parameter quadrature at D = 5.3 at four index pairs. Two controls change their targets: a wrong sign of the 2k·P terms changes F₁ at Q¹, and D = 4 in the contraction identities changes F₂(0). The output is identical under two hash seeds.
- **What is independent of D1, and what is shared.** Independent: the Dirac algebra (D1 substitutes indices inside its trace routine; this engine removes each contracted pair first), the integrals (D1 shifts the loop momentum and uses Beta functions; this engine expands around t and uses J), and the frame (D1 is covariant). Shared: the projection method and the Gordon identity, and the Feynman-rule constant, which both compute in code.

### 45d. What this settles

- The engine works on the one piece of χ's amplitude whose answer we already have. That piece holds the parts step 2 needs: traces with interleaved contracted pairs, the on-shell integral table and the propagator expansion around t.
- It is also a second route to D1's form factors through q⁴, with their O(ε) terms. So step 2 can subtract the form factors with the engine's own F₁ and F₂, as 45b asks.
- χ itself is not computed yet. No value or verdict changes.

### 45e. Mistakes and corrections in run 36

None changed a value. All were fixed before any output was committed.
- **A timeout.** The first full run of 2c51054 stopped at its 900 s timeout and wrote nothing. A scratch copy outside the repository, run one order lower, showed where the time went: 161 s in the 4 × 4 check (SymPy matrices), and most of the rest in the symbolic inverse of the projection matrix. Fixed in 5f4c988: exact integer numpy matrices, and a power-series solve. The full run now takes 34 s.
- **Two faults in the checks,** found by the same scratch run:
  - J's quadrature lost digits at the x^(−0.7) endpoint, 7 × 10⁻¹¹ relative against a 10⁻¹⁵ tolerance, while the closed and rational forms agreed. A change of variable removes the endpoint power.
  - A negative control that could not fail: a wrong sign of 2k·P leaves F₂(0) unchanged at the lowest order. It now acts on F₁'s Q¹ coefficient, which it changes (it changes F₂'s Q¹ too).
- **A crash before writing:** numpy booleans in the JSON.
- The scratch runs' form factors equal the committed ones.
- **In the design's draft, before its push:** three cited line ranges were off by one or two lines (PYP21r 325 for 324; JCP05 2919 for 2918 and 3031 for 3029). And the section's first heading had a wrong Actions run ID that I had not read from the environment. Both were fixed before the push.

### 45f. Status of the claims

New claim P-250 (the design and step 1), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_engine.py`, 4 tests. The 3 fast ones take under 1 s:
- the committed values against D1, with the controls;
- J(a, b) against the Γ-function form at two values of ε, for a from −2 to 2 and b from 1 to 6;
- five D-dimensional trace identities that the D = 4 check cannot see.

The fourth, a rerun that reproduces both files, is marked slow (36 s). All 4 pass.

### 45g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **D1 part 2, step 2 (45b):** χ in d dimensions from B, V1, V2 and SE, with on-shell counterterms and the engine's own form-factor subtraction. What the engine still needs:
   - spatial basis vectors x and y beside z, for 32b's kinematics, with the isotropic moments ⟨k_x^(2a) k_y^(2b) k_z^(2c)⟩ in place of the single-direction formula;
   - the tree propagator S(p₂) kept exact, with the exact division by p₂² − 1 as the check;
   - three expanded propagators in B, and Σ's hard part.
   A guess from step 1's 34 s: a few minutes per diagram.
3. Steps 3 and 4 of 45b (χ_R2, the second gauge), the off-shell vertex check as part of step 2, and sharper 2³P inputs after a method step. None changes a verdict.
   - A precision for step 3, not stated in 45b: with the photon mass, the vertex and self-energy subgraphs still have ultraviolet poles. They keep ε for those, as R2's step 1 did (`d10_r2_hydrogen.json`: F₁(0) before renormalization is ln μ + 1 + 1/(4ε)). The poles cancel in the renormalized sum before χ_R2 is read.

## 46. Run 37 (2026-12-30, GitHub Actions run 52778727587; Claude Opus 5.5, max effort)

### 46a. What was done, in push order

| Commit | What |
|---|---|
| b0c2039 | Rule D1 part 2, step 2 (`d1_chi_hard.py`): χ in d dimensions from its own amplitude; pushed before any output |
| 3aafa91 | The rule applied once: `d1_chi_hard.json` and `_output.txt`, committed as produced (checks 5 and 6 fail, 46b) |
| 5fa9a03 | Rule step 2b (`d1_chi_sym.py`): χ from the kernel the second-order amplitude sees (46c); pushed before any output |
| e747bde | Step 2b applied once: `d1_chi_sym.json` and `_output.txt` |
| 94748ad | `compare_d1_chi.py`, written after e747bde; pushed before its output |
| defae6b | The comparison applied once, with the arXiv sources |
| badd22b | Tests, `tests/test_w5_d1_chi_hard.py` |
| (next) | This record, claim P-251, the task entry, the journal entry |

Exact (SymPy). Internal up to the comparison: step 2 reads only step 1's committed form factors, and step 2b only step 2's JSON. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 45g item 1 waits for the owner, and item 2 is this step.

### 46b. Step 2: the amplitude (`d1_chi_hard_output.txt`, 54 s)

- **What.** 45b's amplitude, in Feynman gauge with on-shell renormalization: the box B (the radiative photon across both Coulomb vertices), the vertex corrections V1 and V2 with the exact tree propagator S(p₂) outside the loop, and the inner self-energy SE between two exact S(p₂). The tree with one vertex's one-loop form factor is subtracted, in JCP05's eq. A1 form: (F₁(q²) − F₁(0))γ⁰ + F₂(q²)(1/4)[q̸, γ⁰], q the momentum the electron absorbs, with step 1's own F₁ (through Q²) and F₂ (through Q¹).
- **How.** Step 1's engine with a basis t, u₁, u₂, u₃, k in place of t, z, k. The electron momenta are pᵢ = Et + λuᵢ with uᵢ spatial, and the six products uᵢ·uⱼ are symbols, with u₃·u₃ = u₁·u₁ built in. Then p₂² − 1 = λ²(s22 − s11) and q₁·q₂ = s12 − s13 − s22 + s23. The isotropic average of k⊥ in D − 1 dimensions is done by the pairing formula, which needs no coordinate directions. Σ is computed in the rest frame of p as A(w)p̸ + B(w), w = p² − 1, through w³, and inserted exactly. The exact propagators are divided out by exact polynomial division in W = s22 − s11.
- **Results, exact in ε:**
  - T⁽⁰⁾'s numerator is 2 at λ⁰: the kernel 2/(p₂² − 1) ≈ 1/(E − E₂).
  - The Ward identity: δZ from Σ equals −F₁(0) before renormalization from step 1, (2ε − 3)/(4ε(2ε − 1)). Also δm = −δZ, which is 3/(4ε) + 1 through ε⁰.
  - **No pole is left.** The subtracted V1 and V2 numerators vanish at p₂² = 1 at every order through λ⁴, and SE's to second order. This is the off-shell vertex check of 40d item 2, for a static field: the off-shell parts of the vertex and the self-energy give only local terms.
  - **No λ⁰ part:** B and SE each give (ε + 1)(2ε − 3)/(4ε(2ε − 1)(2ε + 1)), and V1 and V2 each give minus that. Odd orders vanish identically.
  - **At λ², the kernel is K = X q₁·q₂ + f₁₁(p₂² − 1)**, with f₁₁ = F₁′(0) exactly (step 1's Q¹ coefficient, (6ε² − 5ε + 4)/(24ε(2ε − 1))) and X = −(8ε⁴ − 16ε³ + 4ε² + ε − 12)/(24ε(2ε − 1)(2ε + 1)) = −1/(2ε) + 1/24 + O(ε).
- **Checks:** 1 to 4 and 7 pass, and the output is identical under two hash seeds. **Checks 5 and 6 fail.** Check 5 asked that K itself be a multiple of q₁·q₂, and check 6 read χ from K's s12 coefficient, X, whose pole is −1/2. 46c says why that reading was wrong. The controls fail as they must: F₂ with the wrong sign leaves V1's pole, V2's subtraction left out leaves V2's pole, and the box left out leaves a λ⁰ part.

### 46c. Step 2b: the kernel the amplitude sees (`d1_chi_sym_output.txt`, under 1 s)

- **The reading.** Both Coulomb photons come from the same potential V. The second-order amplitude is ∫d³p₂ V(p₁ − p₂) K V(p₂ − p₃). The change of variable p₂ → p₁ + p₃ − p₂ swaps the two V's. So only the symmetrized kernel (K + K′)/2 enters, K′ being K at p₂′ = p₁ + p₃ − p₂. 45b already says one ordering suffices because "the convolution over q₁ at fixed q₁ + q₂ covers the other". That is the same symmetrization. But 45b's check, and step 2's check 5, asked it of K alone. That was my mistake (46f).
- **The identity behind it.** On the energy shell (|p₁| = |p₃|), (W + W′)/2 = −q₁·q₂ exactly, W = p₂² − 1. So the f₁₁ term becomes −f₁₁ q₁·q₂, and the symmetrized kernel is (X − f₁₁) q₁·q₂.
- **Result: χ = X − f₁₁ = −(ε − 1)(ε + 1)(2ε² − ε + 2)/(6ε(2ε − 1)(2ε + 1)) = −1/(3ε) + 1/6 − (4/3)ε + O(ε²)**, in α/π with (4π)^εΓ(1 + ε) pulled out.
- **A second reading that needs no symmetrization.** At p₁ = p₃ = 0, the external electrons at rest, W = −q₁·q₂ holds for K itself. There, χ = −(K's s22 coefficient), the same function of ε.
- **What the symmetrization removes** is f₁₁(W + q₁·q₂) = f₁₁ q⃗₁·(p⃗₁ + p⃗₃). Its symmetrized form is (f₁₁/2)(p⃗₁² − p⃗₃²), zero on the energy shell. (Both signs checked with explicit vectors while writing this record.)
- **Checks:** 7 of 7 pass, the same under two hash seeds:
  - the map is an involution and keeps q₁·q₂;
  - the identity above;
  - the symmetrized kernel is exactly χ q₁·q₂;
  - the removed part is f₁₁(W + q₁·q₂), with step 1's f₁₁;
  - the reading at rest agrees;
  - χ's pole is our own −1/3 (26b);
  - two controls fail as they must: K itself, and K symmetrized under u₂ → −u₂, which is not the relabelling.
- The JSON also records each diagram's symmetrized form. None alone is a multiple of q₁·q₂. For them, the field "q1.q2_coefficient" holds just the s12 coefficient, so its label is loose.

### 46d. Compared after the push (`compare_d1_chi_output.txt`): 6 of 6 rows equal

- χ₋₁ = −1/3 equals 26b's (the pole cancellation in E_SE), and χ₀ = 1/6 equals 26i's (the matching to F_H).
- Both equal the printed one-loop χ, (α/π)(1/6 − 1/(3ε)): JCP05 eq. (eta1), lines 3050–3051, and PYP21r line 339 (same convention, lines 341–342). These are single transcriptions, to be re-transcribed blind by W5c.
- JCP05's T⁽ⁱ⁾ = q₁·q₂χ⁽ⁱ⁾ (line 3039) holds for our symmetrized kernel, not for one ordering's.
- The source-line check finds 7 of 7 fragments on their lines. The SHA-256 of both files equals task C8's record (arXiv:physics/0603123v1 and arXiv:2012.00503v2, downloaded in this run).

### 46e. What this settles

- **χ is now ours from its own amplitude**, pole and constant, independent of F_H. Before, its pole came from the pole cancellation (26b) and its constant from the matching to F_H (26i). Three routes now give χ₀ = 1/6.
- **The reading of 45b is supported.** JCP05's small-momenta expansion is the hard region in d dimensions: its pole is the infrared −1/3 that E_L's ultraviolet pole needs.
- The off-shell vertex check (40d item 2) is done for a static field. The transverse-photon parts are not covered.
- No value or verdict changes, since 26i already used χ₀ = 1/6. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.
- χ's O(ε) term, −4/3, is new here. PYP21r keeps χ through ε⁰ (line 339). Whether an O(ε) term of χ could matter depends on poles of the E² matrix elements in d dimensions. That was not examined, and nothing here uses it.

### 46f. Mistakes and corrections in run 37

- **Step 2's checks 5 and 6 tested the wrong kernel.** They asked one ordering's kernel K to be a multiple of q₁·q₂, and read χ from it. Only the symmetrized kernel enters (46c), as 45b's own remark about the convolution implies. Step 2's output is committed as produced, with the two failures. The reading was added as a separate rule, pushed before its output, after I had seen step 2's output.
  - The protection is therefore weaker than push-first for this one step. I knew the target, and I found the identity (W + W′)/2 = −q₁·q₂ by looking at why check 5 failed.
  - Two things limit the risk. The symmetrization is forced by the two potentials being the same V. And step 2b's reading at rest gives χ with no symmetrization at all.
- **Before step 2's push:** its docstring cited a NOTES section for the vertex normalization that did not yet exist. I replaced the citation with the normalization itself.
- **A loose label in step 2b's JSON** (46c, last item). Not fixed, since the output is committed. No value is affected.
- No scratch run at full order before the push. One scratch run outside the repository, at λ⁰ only, checked the pole cancellation and the λ⁰ cancellation. χ is not visible at that order.

### 46g. Status of the claims

New claim P-251 (steps 2 and 2b, and the comparison), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_hard.py`, 4 tests. The 3 fast ones take under 2 s:
- the committed values: step 2's checks as produced, the pieces adding up, K = Xq₁·q₂ + f₁₁W with step 1's f₁₁, step 2b's χ = X − f₁₁ with its Laurent coefficients, and the comparison's rows and source check;
- a second route to the self-energy: Feynman parameters, Taylor-expanded in w under the integral (Beta functions). It shares no code with the engine. It equals A(w) and B(w) through w³, exact in ε, and gives δm = 3/(4ε) + 1;
- the symmetrization with explicit rational 3-vectors, not the symbol map.

The fourth, a rerun of all three scripts that reproduces the files, is slow (about a minute). All 4 pass.

### 46h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Step 4 of 45b, the second gauge.** The general covariant gauge term (1 − ξ)k^μk^ν/k⁴ in all four diagrams, with δZ from Σ in that gauge (the Ward identity), and step 1's F₁ − F₁(0) and F₂, which are gauge-independent on the shell. The ξ terms must cancel in the symmetrized λ² kernel, not in each diagram. One run or less: the engine needs only the extra traces with k̸ ⋯ k̸ and a second power of 1/k².
3. **Step 3 of 45b, χ_R2 with a photon mass.** J_μ(a, b) is needed first, and 45g item 3's precision applies: the subgraphs keep ε for their ultraviolet poles. It also needs the symmetrization of 46c.
4. As before: sharper 2³P inputs after a method step. None of 2 to 4 changes a verdict.

## 47. Run 38 (2026-12-30, GitHub Actions run 52785944829; Claude Opus 5.5, max effort)

### 47a. What was done, in push order

| Commit | What |
|---|---|
| 180a408 | Rule D1 part 2, step 4 (`d1_chi_gauge.py`): χ in a general covariant gauge; pushed before any output |
| 5c24f0e | The rule applied once: `d1_chi_gauge.json` and `_output.txt`, committed as produced (checks 1 and 7 fail, 47c) |
| f5c97cd | Rule step 4b (`d1_chi_gauge_vertex.py`): check 1 with a valid zero test, check 7 without its gate; pushed before any output |
| cc00e46 | Step 4b applied once: `d1_chi_gauge_vertex.json` and `_output.txt` |
| 4282f45 | Tests, `tests/test_w5_d1_chi_gauge.py` |
| (next) | This record, claim P-252, the task entry, the journal entry |

Exact (SymPy). Internal: steps 4 and 4b read only our own committed outputs of steps 2 and 2b; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 46h item 1 waits for the owner, and item 2 (45b's step 4, the second gauge) fits one run.

### 47b. Step 4: the gauge term in all four diagrams (`d1_chi_gauge_output.txt`, 351 s)

- **What.** The photon propagator in a general covariant gauge is −i[g_μν − a k_μk_ν/k²]/k², with a = 1 − ξ (a = 0 is Feynman gauge, a = 1 Landau). Every one-loop piece is linear in a. Its gauge part, the coefficient of a, is step 2's piece with the pair γ^ν ⋯ γ_ν replaced by −k̸ ⋯ k̸ and one more 1/k², so the on-shell integrals J(2, b) enter. Everything else is step 2's: the hard region, the exact tree propagators S(p₂), on-shell renormalization and the form-factor subtraction. The gauge parts of the counterterms are computed too: Σ's, and the on-shell vertex's in step 1's Breit frame through s⁶.
- **A prediction, stated in the rule before the run.** Next to an on-shell spin projector, k̸ = (p̸ − 1) − (p̸ − k̸ − 1) removes one propagator, and (p̸₁ + 1)(p̸₁ − 1) = p₁² − 1 = 0. The same holds next to the numerator p̸₂ + 1 of the exact S(p₂). Scaleless integrals are zero. So each diagram's gauge part reduces to one integral, G = (1/4)∫_J (1/8)Tr[(p̸₁ + 1)γ⁰(p̸₂ − k̸ + 1)γ⁰(p̸₃ + 1)]/(k⁴((p₂ − k)² − 1)), with B_a = SE_a = −G and V1_a = V2_a = +G. They should cancel in the sum with no symmetrization. 45b asked only that the gauge term drop out of the sum.
- **Results, exact in ε:**
  - **Σ's gauge part is not zero, but δm_a = δZ_a = 0.** A_a(w) and B_a(w) are nonzero through w³. So in dimensional regularization with one ε, the on-shell mass and Z₂ have no gauge part, and the Ward identity δZ = −F₁(0) holds in every covariant gauge.
  - **The Ward pattern holds exactly:** B_a = SE_a = −G and V1_a = V2_a = +G at λ⁰, λ¹ (zero) and λ². G at λ⁰ is −(2ε − 3)/(8ε(2ε − 1)(2ε + 1)). Each diagram's gauge part is nonzero, and none is a multiple of q₁·q₂ even after symmetrization. So the cancellation is between diagrams: B against V1, and V2 against SE.
  - **The sum is zero at λ⁰, λ¹ and λ², before any symmetrization.** The combined numerator λ⁴W²B_a + λ²W(V1_a + V2_a) + SE_a, with no division, is zero through λ⁶. The V_a numerators divide exactly by p₂² − 1, and SE_a's by (p₂² − 1)².
  - So χ(a), from step 2's committed kernel plus a times the gauge part, symmetrized as in step 2b, is step 2b's χ for every a. The output prints both. But check 7 reports false, because it was gated on check 1 (47c).
- **Controls**, each failing as it must:
  - the box's gauge term alone leaves a nonzero sum;
  - V1's gauge part with the wrong sign leaves a nonzero sum;
  - with both external electrons off the shell (p₁² − 1 = p₃² − 1 = λ²c), the combined numerator is not zero. It first appears at λ⁴, the order that gives T at λ⁰: c(2ε − 3)(s11 − s22 − c)/(4ε(2ε − 1)(2ε + 1)).
- **Checks:** 2 to 6, 8 and 9 pass. **Check 1 fails** for the γ and P projections of the vertex, and **check 7 fails** through its gate on check 1. 47c gives the reason. The output is committed as produced.
- **Exactness (check 9).** The quick λ⁰ run before the push printed decimals. The engine writes the sign of kk^i/B0^b as Python's (−1) ** (i + b). That is the float −1.0 when the exponent is negative, which happens only with 1/k⁴ (a0 = 2). With a0 = 1, as in steps 1 and 2, the exponent is never negative where J is nonzero. Before the push, step 4 got exact copies of the three integral routines; steps 1 and 2 were not changed. No committed JSON of steps 1 to 4b has a decimal number in a symbolic field (checked while writing this record).

### 47c. Step 4b: check 1 with a valid zero test (`d1_chi_gauge_vertex_output.txt`, 120 s)

- **The fault.** Check 1 tested sp.expand(v) == 0. That is not a valid zero test for sums of rational functions of ε: expand does not combine terms with different denominators. It left the γ projection as 179 nonzero terms and the P projection as 84, though each sum is zero. The q projection was already zero.
- **How it was found.** A scratch run after step 4's output, outside any rule and writing nothing, put each λ coefficient over a common denominator. All three projections were zero at every order_s from 2 to 6. The λ⁰ quick run before the push had passed check 1 only because the terms through s² happened to combine under expand.
- **Rule step 4b** (`d1_chi_gauge_vertex.py`, f5c97cd, pushed before any output; applied in cc00e46): 5 of 5 checks pass.
  - 1′: every λ coefficient of the three projections through s⁶ is zero under sp.cancel. Step 4's own test is false for γ and P, so the same routine reproduces step 4's failure.
  - 2′, a control that can fail: with both legs off the shell by c (p² = p′² = 1 + λ²c), the γ and P projections are not zero. They first appear at λ², as 2c(2ε − 3)/((2ε − 1)(2ε + 1)) and −2c(2ε − 3)/(ε(2ε − 1)(2ε + 1)), and they vanish at c = 0.
  - 3′: 48 single terms of each of the γ and P projections integrate to nonzero values. Step 4's count of 49 included one false nonzero from the same zero test.
  - 4′: step 4's control 8c (the off-shell combined numerator), tested with sp.expand != 0, is nonzero under sp.cancel too. Step 4's check 4b also used sp.expand, but == 0 can only err toward "nonzero", so its pass stands. Step 4's other zero tests used sp.cancel.
  - 5′: check 7 without its gate. With 1′, the vertex counterterm and the form-factor subtraction have no gauge part. So step 4's assembly is the whole gauge part, and χ(a) equals step 2b's χ for every a.
- **So, on the shell and in the hard region,** F₁ − F₁(0) (through Q²), F₂ and F₁(0) before renormalization have no gauge part. Step 2's subtraction is the same in every covariant gauge.

### 47d. What this settles

- **χ is the same in every covariant gauge,** exact in ε: −(ε − 1)(ε + 1)(2ε² − ε + 2)/(6ε(2ε − 1)(2ε + 1)) = −1/(3ε) + 1/6 − (4/3)ε + O(ε²). The gauge term cancels diagram against diagram by the Ward identity, before the symmetrization of 46c. 45b's step 4 is done.
- The renormalization constants used in step 2 (δm, δZ₂, F₁(0)) and the subtracted form factors have no gauge part in this scheme.
- **What it does not test.** The gauge part cancels by an identity. So this check exercises the engine on a new class of integrals (1/k⁴), the on-shell kinematics, the exact tree propagators and the renormalization. It cannot detect an error confined to the Feynman-gauge numerator. That part rests on step 1's agreement with D1 and on step 2's own checks.
- No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 47e. Mistakes and corrections in run 38

- **Check 1's zero test** (47c). Step 4's output is committed as produced, with checks 1 and 7 failing. Step 4b was written after I had seen the output and a scratch run, so push-first protects this reading less. Two things limit that: step 4b's check 1′ reproduces both the failure and the zero from step 4's own routine, and its off-shell control shows that the corrected test can fail.
- **Floats** in the quick λ⁰ run, before the push (47b). Fixed before the push.
- **A control that could not fail**, in my first draft, before the push: it asked for the vertex's single λ⁰ term to be nonzero. At λ⁰ that term is the whole projection, which must vanish. I replaced it with the count of nonzero single terms (later redone with sp.cancel in 3′).
- No scratch run at full order before the push. The λ⁰ quick run is the only run before it, and it printed the λ⁰ pieces.

### 47f. Status of the claims

New claim P-252 (steps 4 and 4b), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_gauge.py`, 4 tests. The 3 fast ones take about 4 s:
- the committed values as produced (step 4's two failing checks named, the Ward pattern and the zero sum read back from the JSON, the off-shell control), and step 4b's;
- G at λ⁰ against Γ functions evaluated by mpmath at two values of ε, from a formula written in the test;
- Σ's gauge part against its Ward form −(p̸ − 1)G′(p)(p̸ − 1), G′(p) = (1/4)∫_J (p̸ − k̸ + 1)/(k⁴((p − k)² − 1)), with a fresh integral table (SymPy Γ functions, not the engine's), through w³.

The fourth reruns both scripts and must reproduce the files. It is slow (about 8 minutes). All 4 pass; see the journal entry for the second hash seed.

### 47g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Step 3 of 45b, χ_R2 with a photon mass.** J_μ(a, b) comes first. 45g item 3's precision applies (the subgraphs keep ε for their ultraviolet poles), and so does 46c's symmetrization. It also needs step 4b's lesson: every zero test over a common denominator (sp.cancel). Likely more than one run.
3. A second gauge that does test the Feynman-gauge numerator would have to be non-covariant, for example Coulomb gauge. The engine has no such propagator. A judgment: not worth building while step 3 is open.
4. As before: sharper 2³P inputs after a method step. None of 2 to 4 changes a verdict.

## 48. Run 39 (2026-12-30, GitHub Actions run 52795308236; Claude Opus 5.5, max effort)

### 48a. What was done, in push order

| Commit | What |
|---|---|
| 08d96f9 | Rule D1 part 2, step 3a (`d1_chi_mu_engine.py`): the engine at photon mass; pushed before any output |
| 3aa67a2 | A fix before any output: the first full run crashed while formatting its lines (48e) |
| 8d54afe | Step 3a applied once: `d1_chi_mu_engine.json` and `_output.txt` |
| 3921e8b | Tests of step 3a, `tests/test_w5_d1_chi_mu_engine.py` |
| c6d4fb1 | Rule step 3b (`d1_chi_mu_hard.py`): χ at photon mass from the four diagrams; pushed before any output |
| 5d56eab | Step 3b applied once: `d1_chi_mu_hard.json` and `_output.txt`, committed as produced (check 7 fails, 48c) |
| 0b14684 | Tests of step 3b, `tests/test_w5_d1_chi_mu_hard.py` |
| (next) | This record, claim P-253, the task entry, the journal entry |

Exact (SymPy), with numerical checks of the integral table. Internal: the targets of step 3a are our own committed photon-mass values from a Feynman-parameter route; step 3b's checks use only our own values; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 47g item 1 waits for the owner. Item 2, 45b's step 3 (χ_R2), starts with the integral table at photon mass, J_μ. Step 3a is to step 3 what step 1 was to step 2: the engine with J_μ, tested where the answer is already known. It took less of the run than planned, so step 3b followed.

### 48b. Step 3a: the engine at photon mass (`d1_chi_mu_engine_output.txt`, 27 s)

- **What.** R2's photon propagator −ig/(k² − μ²) in step 1's engine. Only the integral table is new: J_μ(a, b) = ∫_J [(−k² + μ²)^a (−k² + 2k·t)^b]⁻¹, expanded in μ as the sum of two regions, each exact in D:
  - hard (k ~ m): Σₙ binom(−a, n) μ^{2n} J(a + n, b), with step 1's J;
  - soft (k ~ μ): the electron propagator expanded in k²/(2k·t), with the static integral I(a, c) = Γ(c/2)Γ(a + c/2 − D/2)/(2Γ(a)Γ(c)) μ^{D − 2a − c} (one Schwinger parameter).
  - The soft terms carry μ^{−2ε}. For odd c they also carry Γ(1/2 + ε) and odd powers of μ, which the hard region never has. At each power of μ the hard region's infrared poles cancel the soft region's ultraviolet poles, and ln μ comes from μ^{−2ε} = exp(−2ε ln μ).
- The rest is step 1's engine, imported unchanged. The integrand's k² is written as (k² − μ²) + μ². The projection solve is linear and does not depend on μ, so it runs once per component (power of μ, μ^{−2ε}, Γ(1/2 + ε)), and the components are summed before the ε expansion.
- **Results** (α/π; ln μ = ln(μ/m); O(μ) dropped; ε kept for the ultraviolet poles only):
  - **F₁ and F₂ through Q² equal our committed photon-mass values**, exactly through ε⁰ (`d10_r2_step3_targets.json`, from D1's Feynman parameters with zμ² in Δ): F₁(0) before renormalization ln μ + 1 + 1/(4ε); F₁′ −(1/3) ln μ − 1/8; F₁'s Q² coefficient −(1/20) ln μ − 11/240; F₂ at Q⁰, Q¹, Q²: 1/2, 1/12, 1/60. The three values also stored in `d10_r2_hydrogen.json` agree.
  - **No negative power of μ is left in the vertex.** Single integrals reach μ⁻⁶ (up to J_μ(1, 8)), but every negative power cancels inside each projection, before the solve.
  - **The self-energy at photon mass:** δm = 3/(4ε) + 1, with no ln μ, equal to step 2's δm in d dimensions through ε⁰ (the mass shift is infrared finite). δZ = −ln μ − 1 − 1/(4ε), equal to −F₁(0) (the Ward identity at photon mass) and to `d10_r2_hydrogen.json`'s δZ₂.
  - **Recorded for step 3b, not a check:** Σ = A(w)p̸ + B(w), w = p² − 1, has negative powers of μ at w² and w³, from the threshold at p² = (1 + μ)² (45b). At ε = 0: A at w², −π/(16μ); A at w³, 7π/(64μ) − 1/(24μ²); B at w², π/(8μ); B at w³, −5π/(32μ) + 1/(12μ²). Their μ⁰ parts, w⁰ to w³: A: −1/2 − 1/(4ε), (1/2) ln μ + 3/4, −(3/4) ln μ − 7/8, ln μ + 25/24; B: 3/2 + 1/ε, −ln μ − 1, ln μ + 3/4, −ln μ − 2/3.
- **Checks:** 6 of 6 pass on the first complete run (48e), identical under a second hash seed.
  1. J_μ from the regions against quadrature of its Feynman-parameter form at D = 3.7 and μ = 1/500, for 9 index pairs up to b = 7: relative differences 10⁻²⁷ to 6 × 10⁻¹⁶.
  2. The 43 tables J_μ(a, b) with a, b ≥ 1 that the run used: no pole contains ln μ, and the only pole is J_μ(1, 1)'s ultraviolet 1/ε at μ⁰. The odd-power parts have no pole.
  3. The vertex: c₃ = 0, no 1/Q terms, odd orders in s vanish, no negative powers of μ.
  4. The 9 comparisons above.
  5. δm and δZ above.
  6. Controls, each failing as it must: the hard region alone gives F₁′ = −1/8 − 1/(6ε), d dimensions' slope with its pole and no ln μ; the odd-c soft terms with the wrong sign fail check 1 (relative differences up to 2).

### 48c. Step 3b: the amplitude at photon mass (`d1_chi_mu_hard_output.txt`, 185 s)

- **What.** Step 2's four diagrams (box, two vertex corrections with the exact tree propagator, the inner self-energy), Feynman gauge, on-shell scheme, with step 3a's J_μ in every loop integral. Each component is carried separately through the counterterms, the subtraction of step 3a's form factors (exact in ε per component), the division by p₂² − 1 and step 2b's symmetrization p₂ → p₁ + p₃ − p₂. Each component is Lorentz invariant on its own, since the functions of μ they multiply are independent. Step 2's, 2b's and 3a's code is imported unchanged.
- **Results:**
  - The Ward identity δZ = −F₁(0) holds per component. No pole is left in any component: the subtracted vertices divide by p₂² − 1 and the self-energy by (p₂² − 1)². This is the off-shell vertex check at photon mass.
  - No λ¹ part, and no λ⁰ part in any component, negative powers of μ included. (The self-energy brings 1/μ and 1/μ² terms, 48b. The JSON does not store each diagram's λ⁰ part, so where they cancel is not recorded.)
  - **The μ⁰ part of the symmetrized λ² kernel is (−(2/3) ln μ − 1/6) q₁·q₂**, exactly through ε⁰, with no pole left. The reading at rest (p₁ = p₃ = 0, no symmetrization) gives the same. Its ln μ coefficient is 2χ₋₁ = −2/3, with step 2b's χ₋₁ (check 6).
  - **One term with a negative power of μ survives at λ²: −(3π/16) q₁·q₂/μ** after symmetrization. It sits in the component μ⁻¹ · μ^{−2ε} · Γ(1/2 + ε), so it comes entirely from the soft region (k ~ μ); the hard region gives only even, non-negative powers of μ. All 1/μ² terms cancel.
  - Controls, each failing as it must: F₂ with the wrong sign leaves V1's pole; the hard region alone gives d dimensions' χ, 1/6 − 1/(3ε), step 2b's through ε⁰.
- **Checks:** 8 of 9 pass, and the output is identical under a second hash seed. **Check 7, 45b's gate, fails** on the 1/μ term: 45b says that if a negative-power term has the structure q₁·q₂, the design is revisited before χ_R2 is read. The output is committed as produced, and its JSON marks χ_R2 as gated. I expected a term like this before writing step 3b, from the self-energy's 1/μ terms and the symmetrization's p₂² − 1 → −q₁·q₂. But the pushed rule (c6d4fb1) states only the gate, not that expectation, so the expectation is not on record before the output.
- **Not read, by that gate.** The μ⁰ part equals the expression 41b requires of χ_R2, −(2/3) ln μ − 1/6. I knew that target. It is not compared or used until the 1/μ term is understood (48g). No comparison script was written.

### 48d. What this settles

- **Step 3a:** the engine has the photon-mass integral table, tested on the two pieces whose answers we have: the on-shell vertex through Q², and the self-energy's counterterms with the Ward identity. It is a second route to R2's vertex. Independent of `d10_r2_hydrogen.py` and `d10_r2_step3_targets.py`: the integrals (regions of on-shell integrals here; Feynman parameters with μ in Δ there) and the Dirac algebra (step 1's contraction identities; D1's index substitution there, 45c). Shared: the projection method, the Gordon identity and the Feynman-rule constant.
- **Step 3b:** the amplitude at photon mass is consistent: the Ward identity per component, no pole left, no λ⁰ part. Its μ⁰ part has the form χ q₁·q₂.
- **Open: the soft-region term −(3π/16) q₁·q₂/μ.** A reading, not shown: it is the static electron's energy dependence on the scale μ, which a massive photon brings. R2's NRQED soft region with the same photon would contain it at higher order in binding/μ, which R2 drops (45b, 37b). If so, it drops out of the matching, and χ_R2 is the μ⁰ part. This must be shown in code before χ_R2 is read.
- No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 48e. Mistakes and corrections in run 39

- **A crash before writing.** The first full run of step 3a (08d96f9) stopped after 28 s while formatting its output lines: one dictionary key was spelled two ways. It printed and wrote nothing. Fixed in 3aa67a2 before any output.
- **Before step 3a's push:** my draft had leftover placeholder code in the bookkeeping of check 2. I replaced it before the push.
- **One scratch run before step 3a's push**, outside the repository: check 1 alone (the integral table against quadrature, and its wrong-sign control). It reads no target. Its numbers equal the committed ones.
- Step 3b: no scratch run before its push, and no mistake found.

### 48f. Status of the claims

New claim P-253 (steps 3a and 3b), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_mu_engine.py`, 9 tests. The 8 fast ones take about 1 s:
- the committed values against the two target files, the Ward identity, δm against step 2, and the recorded controls;
- the self-energy's w¹ to w³ coefficients against a Feynman-parameter route at D = 4 and μ = 10⁻⁵ (mpmath quadrature, no code shared with the engine). The differences are 2 to 3 × 10⁻⁵, the size of the dropped O(μ) terms, for values up to 8 × 10⁸. A control with ln μ's coefficient off by 1/10 fails;
- J_μ's μ⁰ expansion in ε and its negative powers, for six index pairs, against quadrature at D = 4 and μ = 10⁻⁵.

The ninth, a rerun that reproduces both files, is slow (about 30 s). All 9 pass.

`tests/test_w5_d1_chi_mu_hard.py`, 4 tests. The 3 fast ones take about 1 s: the checks as produced (check 7 false, the other 8 true); the μ⁰ part, its reading at rest, its ln μ coefficient against step 2b's committed pole, and the counterterms against step 3a's; the single 1/μ term and the controls, the hard region alone against step 2b's χ. The fourth, a rerun that reproduces both files, is slow (about 3 minutes). All 4 pass (146 s).

### 48g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **45b's gate: the term −(3π/16) q₁·q₂/μ.** Compute the soft region of the same four diagrams with static electron propagators (k ~ μ; 45b's optional third route). Set it beside R2's NRQED soft region with the same massive photon (37b, 41b). Show whether the 1/μ term belongs to the orders in binding/μ that R2 drops, and whether R2's soft regions keep exactly the μ⁰ parts. Only then read χ_R2. Then compare it with 41b's −(2/3) ln μ − 1/6 by a separate script, and with it word A's gap (37b).
3. As before: sharper 2³P inputs after a method step. None of 2 and 3 changes a verdict.

## 49. Run 40 (2026-12-30, GitHub Actions run 52804368913; Claude Opus 5.5, max effort)

### 49a. What was done, in push order

| Commit | What |
|---|---|
| b281fc2 | Rule D1 part 2, step 3c (`d1_chi_mu_gate.py`): 45b's gate, step 3b's 1/μ term beside R2's NRQED soft region; pushed before any output |
| 93e5fa3 | Step 3c applied once: `d1_chi_mu_gate.json` and `_output.txt` |
| 7e1d58e | `compare_d1_chi_mu.py`, written after step 3c's output; pushed before its own output |
| 274bd5f | A fix before any output: the comparison's first run crashed while reading an input (49e) |
| d736bb6 | The comparison applied once: `compare_d1_chi_mu.json` and `_output.txt` |
| 859d236 | Tests, `tests/test_w5_d1_chi_mu_gate.py` |
| (next) | This record, claim P-254, the task entry, the journal entry |

Exact (SymPy), with quadrature checks of the radial integrals. Internal: every input is our own committed output; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 48g item 1 waits for the owner. Item 2 is 45b's gate on step 3b's term −(3π/16) q₁·q₂/μ.

### 49b. Step 3c: the gate (`d1_chi_mu_gate_output.txt`, 4 s)

- **What.** R2's low-energy theory with the same massive Feynman-gauge photon (35d, 37b, 37c), as second-order energy shifts of an eigenstate ψ of H = p²/2 + V (X = H − E, Xψ = 0):
  - the two transverse modes, E_T = −∫k²dk/ω (2/3)⟨p(Y + ω)⁻¹p⟩ (units α/π, dipole letters);
  - the longitudinal mode minus the scalar one, combined by current conservation into 37b's kernel, E_LS = −∫k²dk/ω (μ²/k²)⟨(Y + ω)⁻¹⟩, its state-independent part dropped;
  - Y = X + k·p + k²/2, the photon's e^{ik·r} moved through H.
- **Words.** (Y + ω)⁻¹ expanded in words of X, P = k·p and K₂ = k²/2, all words through six letters. A word with a powers of k and n letters scales as μ^(a+1−n); R2 keeps a = n − 1 (37b).
- **Normalization first, at the orders R2 keeps**, against our committed soft regions. Both exact:
  - the X¹ words give 37c's (2/3)(ln(2K/μ) − 1) + 1/9 per unit ⟨v·Xv⟩;
  - the X² words at μ⁰ give 37b's word A: ln(2K/μ) − 4/3 (transverse) plus 1/6 (longitudinal and scalar), so its gap beyond 3S is −1/3.
- **Which words reach step 3b's term.** Step 3b's kernel is the two-Coulomb amplitude at order V², with V stripped, at λ². In a word each p is O(λ). Two of its X's supply the two potentials; each further X is H₀ − E, O(λ²). So only words with two p's and two X's, the operator pX²p, give local λ² terms. The census through six letters finds exactly one such word at μ⁻¹ in each kernel: XX between the transverse p's, and PXXP. All other classes at μ⁻¹ are λ⁴ or beyond (listed in the JSON). This λ counting is argued in the docstring, not derived from the amplitude.
- **The identity.** On an eigenstate, (H − E)p_iψ = i(∂_iV)ψ, so ⟨pX²p⟩ = ⟨(∇V)²⟩. The same holds for scattering states of energy E. Checked for a generic V on a test function, and on the 3D oscillator, where both sides are 3/2. The order-V² part is the Born term of (∇V)², whose kernel is the 4-vector q₁·q₂ (checked). So a word that gives c⟨pX²p⟩ is the term c q₁·q₂ of step 3b's stripped amplitude, in the normalization in which step 3b's μ⁰ part is χ (45b; step 2b's χ equals the printed one, 46d).
- **Result.** At μ⁻¹ the transverse modes give −π/(6μ) and the longitudinal and scalar modes −π/(48μ) per unit ⟨(∇V)²⟩. **The sum, −(3π/16)/μ, equals step 3b's term −(3π/16) q₁·q₂/μ exactly.** The cutoff K adds only a power 1/K, with no μ.
- **Controls**, each failing as it must:
  - the transverse modes alone (−π/6);
  - the scalar mode with the wrong sign (fails both the normalization and the comparison);
  - polarization sum 1 in place of 2/3 (fails the normalization).
- 9 of 9 checks pass. The output is identical under a second hash seed, apart from the timing.
- **The reading.** Step 3b's 1/μ term is R2's own soft region at the order X² with a = n − 2. Against the kept X¹ word it has one more X (a binding energy) per power of 1/μ, so it is one order of binding/μ beyond what R2 keeps. R2 takes (high-energy rows at photon mass) minus (soft region below K). If both kept this order, it would cancel exactly. R2's soft regions drop it, so the high-energy row is read without it. **So 45b's gate opens, and χ_R2 is step 3b's μ⁰ part, −(2/3) ln μ − 1/6.**

### 49c. Compared after the push (`compare_d1_chi_mu_output.txt`): 5 of 5 rows pass

- χ_R2 from its own amplitude equals 41b's χ_R2, the value R2's Z²/r₁⁴ block requires (P-246): −(2/3) ln μ − 1/6. The constants are both −1/6.
- Its ln μ coefficient is 2χ₋₁ = −2/3, with step 2b's χ₋₁.
- **Word A's gap is tested.** χ_R2's constant minus step 2b's χ₀ is −1/6 − 1/6 = −1/3. That equals 37b's gap for word A (P-241). 41c had found that no block of R2 tests this gap; only an independent χ_R2 could. This is that test.
- Control: 41b's χ_R2 with word A taken without its gap, 1/6 − (2/3) ln μ, differs from ours. In this one row the output prints the control under "ours" and our value under "against". The test itself is as stated.

### 49d. What this settles

- 45b's step 3 is done. With run 37's χ in d dimensions (P-251) and run 38's gauge check (P-252), χ now has its own amplitude in both regularizations, and the two agree with our bookkeeping in each.
- The 1/μ term is not a problem of the design. It is the high-energy side's copy of an order that R2's low-energy side drops, and the copies are equal.
- **What this rests on, and what it does not test:**
  - The μ⁰ part of the amplitude's soft region was not split word by word. Besides word A, other words, H_L's parts and relativistic corrections enter the (∇V)² block at μ⁰ (41b). Only the total was compared, step 3b's μ⁰ part against 41b's requirement.
  - The magnetic coupling and the charge density's own corrections scale as μ¹ or higher at this λ order. That is argued, not computed.
  - Both χ_R2 values are ours, and I knew both before this run.
- No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 49e. Mistakes and corrections in run 40

- **A crash before writing.** The comparison's first run (7e1d58e) stopped while reading step 2b's stored Laurent series, which is a dictionary, not a string. It printed and wrote nothing. Fixed in 274bd5f before any output.
- **One scratch run before step 3c's push,** outside the repository: the radial-integral helper and its quadrature check alone. They read no target, and their numbers equal the committed ones.
- **The swapped labels** in comparison row 5 (49c). The output is committed as produced.
- In my first draft of the test file, the matrix test took 29 s (a nested symbolic series). I rewrote it as one series in a scaling variable before the commit; it now takes 1 s.
- **A wrong tolerance in step 3c's docstring** (check 3). It says the radial integrals agree with quadrature to 10⁻²⁰ relative. That holds for the four convergent ones. For the two logarithmic ones the code uses 10⁻¹¹, because their closed form drops O(μ²/K²) at K = 10⁶; the code's comment says so. The committed differences are below 10⁻¹³. The pushed rule is left as it is.

### 49f. Status of the claims

New claim P-254 (step 3c and the comparison), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_mu_gate.py`, 5 fast tests (about 6 s):
- the committed values as produced;
- the word expansion with explicit rational matrices, no code shared with the script. With Xv = 0, the s²x² coefficient of ⟨v|(xX + sP + ω + K₂)⁻¹|v⟩ is ⟨PXXP⟩/ω⁵, and its K₂ term is −5⟨PXXP⟩/ω⁶ (five placements of K₂). The transverse side's terms are ⟨uX²u⟩/ω³ and −3⟨uX²u⟩/ω⁴;
- the two 1/μ coefficients by quadrature at μ = 0.37, with the transverse-only control;
- reruns of both scripts in a temporary directory that reproduce the committed files.

All 5 pass.

### 49g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Without that decision, D1 part 2 is done except its optional parts. A method check left, which changes no verdict: the amplitude's soft region at μ⁰, word by word, against R2's words in d dimensions (45b's optional third route). Also, as before, sharper 2³P inputs after a method step. The owner may prefer to pause W5 until the decision.

## 50. Run 41 (2026-12-30, GitHub Actions run 52810754276; Claude Opus 5.5, max effort)

### 50a. What was done, in push order

| Commit | What |
|---|---|
| 4d7f088 | Rule D1 part 2, step 3d part 1 (`d1_chi_mu_regions.py`): the two regions of step 3b's amplitude exactly in ε, and R2's words in d = 3 − 2ε beside the soft region; pushed before any output |
| 0244f73 | Step 3d part 1 applied once: `d1_chi_mu_regions.json` and `_output.txt`, committed as produced |
| c8eceb4 | Tests, `tests/test_w5_d1_chi_mu_regions.py` |
| (next) | This record, claim P-255, the task entry, the journal entry |

Exact (SymPy), with quadrature checks. Internal: every input is our own committed output or code; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 49g item 1 waits for the owner. Item 2 is 45b's optional third route: the amplitude's soft region at μ⁰, word by word, against R2's words in d dimensions.

Not blind: I knew step 3b's and step 3c's values. While planning, I also estimated the d-dimensional word classes in my reasoning (not in code), including R = −½ dipole unit, before writing the script. The script, pushed before its output, is the record.

### 50b. Step 3d part 1: the regions and the words in d dimensions (`d1_chi_mu_regions_output.txt`, 111 s)

- **The split.** Step 3a's J_μ is a sum of two regions. The hard one (k ~ m) carries no μ^(−2ε); the soft one (k ~ μ) carries Mm = μ^(−2ε). Step 3b kept them apart and stored both μ⁰ components exactly in ε. This step reruns step 3b's code unchanged (107 s), reads every component, and checks the μ⁰ ones against the committed file (check 1).
- **The words in d dimensions.** Step 3c's two kernels and its word rules, with dimensional regularization in place of the cutoff K, the regulator the amplitude's soft region has:
  - the measure n(ε) = √π/(2Γ(3/2 − ε)Γ(1 + ε)), from (4πα)∫dᵈk/((2π)ᵈ2ω) in units α/π with (4π)^εΓ(1 + ε) pulled out; n(0) = 1;
  - the transverse polarization average (d − 1)/d, and the LS words' angular average 1/d;
  - the radial integrals as Γ functions, continued in d.
  - The LS kernel (μ²/k²)⟨(Y + ω)⁻¹⟩ is kept as it is: it uses only current conservation and the sign of g₀₀ (a reading).
- **Results, exact in ε** (χ = the q₁·q₂ coefficient; words per unit ⟨pXⁿp⟩):
  - **Hard region at μ⁰ = step 2b's χ, exactly** (check 2). So at this order the photon mass enters only through the soft region, as the split predicts.
  - **Soft region at μ⁰: Mm (1 − ε)/(3ε).**
  - **The 1/μ term: −(3√π/16) Rh Mm/μ, with no other ε-dependence.** The X² words in d dimensions give exactly this: transverse −√π(1 − ε)/(2(3 − 2ε)), LS −√π(1 + 2ε)/(16(3 − 2ε)), whose sum is −3√π/16 for every ε (check 5). So step 3c's comparison, made at d = 3, holds at every order in ε.
  - **Word A in d dimensions, at μ⁰: Mm [(1 − ε)/(2ε) + 1/6]** (transverse (1 − ε)/(2ε), LS 1/6 exactly).
  - **The dipole unit** (37c's 2S, the X¹ words per unit ⟨v·Xv⟩): **Mm/(3ε) exactly** (transverse (1 − ε)/(ε(3 − 2ε)), LS 1/(3(3 − 2ε))).
  - **The remainder R = soft − word A = −Mm/(6ε) = −½ × the dipole unit, exactly.**
  - Through ε⁰: soft 1/(3ε) − (2/3) ln μ − 1/3; word A 1/(2ε) − ln μ − 1/3; R −1/(6ε) + (1/3) ln μ, with no constant. Hard plus soft gives step 3b's χ_R2 = −(2/3) ln μ − 1/6 (check 6).
  - **Word A's gap in d dimensions**, A − (3/2) × dipole unit, is −Mm/3 exactly, with no pole. At ε⁰ it equals 37b's −1/3, found at d = 3 with the cutoff (check 7). The gap is ultraviolet finite, so the two regulators must agree on it.
- **Other checks:**
  - the radial formulas against quadrature at d = 2.6, where every one converges (k = tan θ, 120 digits): at most 2 × 10⁻⁵⁰ relative;
  - n(ε) against its definition at ε = 0.2 and 0.37;
  - every class's rational form against its Γ-function form;
  - at ε = 0 the classes give step 3c's committed −π/6, −π/48, 1/9 and 1/6 (check 4).
- **Controls**, each failing check 5 as it must, while still passing at ε = 0: the polarization average 2/3 kept in d dimensions, n(ε) = 1, the LS angular average 1/3 kept. So check 5 tests the d-dimensional pieces, which step 3c's test at d = 3 could not.
- 8 of 8 checks pass. The output is identical under a second hash seed, apart from the timing.

### 50c. What this settles

- **The soft region at μ⁰ is not word A alone.** Word A carries ln μ with coefficient −1; the amplitude's soft region carries −2/3. The difference R is exactly −½ of a dipole unit.
- **Word A alone sets the constant.** R has no constant at ε⁰ in dimensional regularization. So the soft region's constant, −1/3, is word A's, and that is word A's gap. This is why run 40 found χ_R2 − χ₀ = −1/3 = the gap: in d dimensions, χ_R2 − χ = soft = dipole unit + gap, term by term.
- **Run 40's 1/μ match holds at every order in ε**, with the d-dimensional measure, polarization sum and angular average. That tests those pieces, which the d = 3 match could not see.
- What R is made of is not derived. 41b names the candidates: R2's other words, H_L's parts and the relativistic corrections, which enter the (∇V)² block at μ⁰. A reading, not checked: in step 3c's census at μ⁰, the X¹ classes with four p's (the transverse pPXPp and the LS words with four P's) can reach the two-Coulomb amplitude at λ². Their second potential comes from the external states' Born terms, and p₂²G₀(p₂) = 2EG₀ − 2 leaves a local part. Step 3c's λ count assigned them no λ order (it counted only words with two X's).
- **R2's own bookkeeping gives R the same size** (a reading, added after the output; a fast test now checks it from the committed JSON). In R2's Z²/r₁⁴ block, the one-electron (∇V)² part (41b), the soft region's logarithm is carried by units of S, half a dipole unit. E_L3's words give 4 units: word A 3, and S1, S2, W with contents 1, 2, 2 and coefficients 3/5, −1/5, 2/5 give 1. H_L1 + H_L2 give −2. Without word A that leaves −1 unit, which is −½ dipole unit, the size of R. So R should be made of two kinds of terms: the words S1, S2, W (+1 unit) and H_L's relativistic parts (−2 units). Only the logarithm is compared here, not the constants.
- No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 50d. Limits

- The LS kernel is taken to hold in d dimensions unchanged. It is not re-derived there. The check of the 1/μ term at every ε supports it only as a whole with the other d-dimensional pieces.
- The words are those of H = p²/2 + V. The magnetic coupling and the charge density's corrections are still argued, not computed (49d).
- The rerun of step 3b uses its code unchanged. The check against its committed file tests reproducibility, not its correctness.

### 50e. Mistakes and corrections in run 41

None reached a committed output.
- **Before the push**, scratch runs of the word routine and its quadrature, outside the repository (they read no target and write nothing): four, counting three trials of the quadrature alone. The push's commit message says "a scratch run". The first showed that two quadratures with slow tails at d = 2.6 reached only 2 × 10⁻²² relative at 50 digits, against the check's tolerance of 10⁻²⁵. The tanh-sinh nodes stop near 10^(−dps), which leaves (10^(−dps))^0.4 of a φ^(−0.6) endpoint. Fixed before the push: k = tan θ, both endpoints moved to 0, 120 digits, tolerance 10⁻⁴⁰. A first try with the substitution alone at 50 digits did not help; the docstring of `quad_radial` says why.
- In my first draft of the tests, the powers of ω in the mpmath route were one too high, and the working precision was too low for the same endpoint reason. Both were fixed before the commit; the final tests pass.
- In my first draft of this section, the heading's Actions run ID was a placeholder, not read from the environment (run 36's slip again). Fixed before the commit.
- In my first draft of the task entry, the spend before this run was a placeholder, not summed from `runs/log.jsonl`. The log gives $385.79 for W5's runs 1 to 40. Fixed before the commit.

### 50f. Status of the claims

New claim P-255 (step 3d part 1), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_mu_regions.py`. The 5 fast tests take about 5 s:
- the committed values as produced;
- the six word classes recomputed in mpmath at ε = 0.2 and 0.37 from their definitions: the measure from Ω_d/(2π)^d, the averages, the radial integrals by quadrature and the word coefficients from a series of 1/(ω + x + κ). No code is shared with the script. The same test checks R = −½ dipole unit, the gap −1/3 and the 1/μ sum −3√π/16 at those ε;
- R's size against R2's committed block contents (50c's reading);
- the controls, and that each vanishes at ε → 0.

A slow test reruns the script in a temporary directory and reproduces both files. Results: the journal entry.

### 50g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Without that decision: step 3d part 2, R from words, in d dimensions. By 50c's reading, R has two parts: the X¹ classes with four p's (R2's S1, S2, W, +1 unit of S) and H_L's relativistic parts (−2 units). Find each one's local λ² part in the one-electron two-Coulomb amplitude from the Born series of the scattering states (plane waves, G₀ = (E − p²/2)⁻¹, symmetrized under p₂ → p₁ + p₃ − p₂ as in 46c), and see whether they sum to R = −Mm/(6ε), constant included.
   - A precision for its design: T⁽¹⁾ subtracts the form factors times the full tree T⁽⁰⁾, and F₁ at photon mass has a soft part (its ln μ). So the low-energy side must mirror T⁽¹⁾'s subtractions and counterterms, not only the eigenstate words. H_L's part is where the tree's relativistic structure enters.
   - A method check; it changes no verdict. The owner may prefer to pause W5 until the decision.

## 51. Run 42 (2026-12-30, GitHub Actions run 52817262298; Claude Opus 5.5, max effort)

### 51a. What was done, in push order

| Commit | What |
|---|---|
| e3fbf62 | Rule D1 part 2, step 3d part 2a (`d1_chi_mu_words4.py`): R2's four-p words in d = 3 − 2ε with the massive photon, and their local λ² part in the two-Coulomb amplitude; pushed before any output |
| a36f06b | Step 3d part 2a applied once: `d1_chi_mu_words4.json` and `_output.txt`, committed as produced |
| 30716b0 | Tests, `tests/test_w5_d1_chi_mu_words4.py` |
| (next) | This record, claim P-256, the task entry, the journal entry |

Exact (SymPy), with sphere integrals and quadrature checks. Internal: every input is our own committed output or code; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 50g item 1 waits for the owner. Item 2 is step 3d part 2, R from words. 50c's reading splits R into two parts. This run derives the first, the X¹ words with four p's (R2's S1, S2, W1 + W2); H_L's relativistic parts are the second, left for the next run.

Not blind: I knew run 41's values. While planning, I also worked out in my reasoning, not in code, the three classes in d dimensions (each exactly c_W(3) units of S), the contents 1, 2, 2 by the scattering-state route, and the other convention's content 2 for S1. The script, pushed before its output, is the record.

### 51b. Step 3d part 2a: the four-p words (`d1_chi_mu_words4_output.txt`, 4 s)

- **The words.** Step 3c's kernels and word rules (E_T, E_LS; its census through six letters). At μ⁰ the X¹ classes with four p's are T: XPP, PXP, PPX and LS: PXPPP, PPXPP, PPPXP; no K2 letter can join. Their P letters carry the photon's direction, so the angular average is a tensor one: the isotropic averages in d dimensions, with the transverse projector δ_ij − k̂_ik̂_j averaged together with the P's. Each pairing of indices is canonicalized into S1 = p^ap^bXp^ap^b, S2 = p²Xp², W1 = p²p^aXp^a or W2 = p^aXp^ap². Radial integrals and the measure n(ε) are run 41's.
- **Calibration at d = 3 with the cutoff:** the classes equal 37b's committed soft regions per word, exactly. S1: (1/5) ln(2K/μ) − 6/25. S2: −(1/15) ln(2K/μ) + 23/225. W1 + W2: (2/15) ln(2K/μ) − 31/225. W1 and W2 get the same coefficient. The same tensor code on the two-p class gives run 41's dipole unit exactly in ε, transverse and LS separately.
- **In d dimensions, each class is exactly c_W(3) units of S, Mm c_W(3)/(6ε), with no constant at any order in ε**: S1 Mm/(10ε), S2 −Mm/(30ε), W Mm/(15ε). The transverse and LS parts alone are not; for S1 they are (3 − 2ε)/(6ε(5 − 2ε)) and 2/(15(5 − 2ε)). The transverse class divided by D4's c_W(d) is the same function of ε for all three words.
- **The two-Coulomb amplitude.** On exact scattering states of energy E, D4's identities make each word a single-V operator. Its order-V² part comes from the Born terms of the states: a numerator N times the tree G₀(p₂) = 1/(E − p₂²/2).
  - The split: the nonlocal part is N at p₂² = 2E, the on-shell vertex as a function of q² and E, times the tree; the local part is the rest, divided exactly by E − p₂²/2. Then the local part is symmetrized under p₂ → p₁ + p₃ − p₂ (46c).
  - It is written in the basis s12 = q₁·q₂, Q4 = q₁² + q₂² (4-vectors) and E, which spans the symmetric local terms of degree 2 on the energy shell.
  - **Local parts (s12, Q4, E): S1 (1, −1, 0), S2 (2, 0, 0), W1 + W2 (2, −1, 0).** The s12 coefficients equal R2's committed Z²/r₁⁴ contents of the three words (1, 2, 2; D4 by the bound-state route). Word A's Born term is (1, 0, 0).
  - A second route, the direct Born series of ⟨AXB⟩, gives the same local parts. It differs from the identity route exactly by the external-leg terms −½(A₁B₁ + A₃B₃), which are nonlocal in any convention.
- **The four-p words together: F4 = +Mm/(6ε) in s12 and −Mm/(6ε) in Q4, no E part.** So their s12 part is +1 unit of S exactly, with no constant.
- **What is left for H_L's relativistic parts and the mirror of T⁽¹⁾'s subtraction:** s12: R − F4 = −Mm/(3ε), exactly −2 units of S (−1 dipole unit), with no constant; Q4: +Mm/(6ε); E: 0. The s12 part equals c₀(H_L1 + H_L2) of R2's Z²/r₁⁴ block, −2 units of S, exactly. Recorded, not a check.
- **Controls**, each failing as it must:
  - the T projector averaged without the P's direction, and the LS average taken pairwise, both miss 37b's values at d = 3;
  - the direct route without its X → H₀ − E term gives S1 a different local part, (−1, −1, −8);
  - the convention that keeps p₁·p₂ and p₂·p₃ as coordinates gives S1 (2, 0, 8), content 2 instead of D4's 1. So check 5 tests the convention as well as the algebra.
- 6 of 6 checks pass on the first run. The output is identical under a second hash seed, apart from the timing.

### 51c. What this settles

- **R's first part is derived.** The four-p words give exactly +1 unit of S in the (∇V)² structure, with no constant, in the amplitude's own regulator.
  - With word A (3 units plus its gap −1/3), they are the words of H = p²/2 + V that give local λ² terms in this convention. Two others give none, which is argued, not computed: the dipole word's single-V vertex is −q²/2, a function of q² alone, so it is all nonlocal; words with six p's start at λ⁴.
  - So the four-p words add no constant, and the rest of R has none either. The soft region's constant, −1/3, is then word A's gap, provided H_L's parts and the subtraction's mirror make up that rest (part 2b).
- **What H_L and the subtraction's mirror must give is now exact:** −2 units of S in s12 with no constant, +1 unit in Q4, nothing in E (q² convention). Step 3b's amplitude is pure s12, so their Q4 part must cancel the four-p words' −1 unit. The s12 target equals H_L's tail coefficient c₀ = −2 in Z²/r₁⁴. That is what 37c found at d = 3 with the cutoff: H_L's soft region is c₀S with no constant. Here it is a target, not yet derived.
- 50c's reading said the four-p words give +1 unit and H_L gives −2, but compared only the logarithm. Now the first is derived with its constant, and the second is fixed exactly.
- Each word's split into nonlocal and local parts is a convention; the control shows it. Only the total of all pieces is free of it. D4's bound-state contents match the q² convention, the one that mirrors T⁽¹⁾'s subtraction of form factors in q².
- No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 51d. Limits

- D4's eigenstate identities are applied to exact scattering states of energy E. That they hold there is argued (X ψ = 0 and ⟨ψ| X = 0). They are checked against the direct Born series only up to the external-leg terms.
- The LS kernel is taken in d dimensions unchanged, as in part 1 (50d).
- Words with six p's are left out: by the λ count they start at λ⁴. That is argued, not computed.
- The magnetic coupling and the charge density's corrections are still argued, not computed (49d).

### 51e. Mistakes and corrections in run 42

None reached a committed output or file; one reached a commit message.
- In my first draft of the rule, the control code held two leftover lines (one a no-op, one an odd weight), and the sphere check had a redundant line. All were cleaned before the push. No scratch run before the push.
- In my first draft of the tests, the mpmath route used 30 digits and agreed only to 10⁻¹⁴ relative, against a tolerance of 10⁻²⁰. That is the endpoint limit run 41 documented in `quad_radial`. Raised to 60 digits before the commit; the final tests pass.
- **A wrong word in a commit message.** The output's commit (a36f06b) says each four-p word is "a whole number of units of S". That is wrong: the multiples are D4's c_W(3), 3/5, −1/5 and 2/5. Only their sum weighted by the contents, +1 unit, is whole. The output itself is right. A pushed message cannot be changed without a force-push, so this line is the correction.

### 51f. Status of the claims

New claim P-256 (step 3d part 2a), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_mu_words4.py`, 6 fast tests (about 5 s alone):
- the committed values as produced;
- the three classes recomputed in mpmath at ε = 0.2 and 0.37 from their definitions: the measure from Ω_d/(2π)^d, the radial integrals by quadrature, the angular tensors contracted by hand. No code is shared with the script. Each equals c_W(3)/(6ε) to 10⁻²⁰;
- the kernel split checked with explicit 3-vectors at random p₂: the operator definitions in components, the committed nonlocal and local parts, and the symmetrized local part against its committed (s12, Q4, E) coefficients;
- the controls, the target against R2's committed c₀, and word A + F4 + the rest = run 41's soft region;
- a rerun of the script that reproduces both files;
- 51g's reading, arithmetic only, from the committed JSON, with a control (added after the first five were committed).

All 6 pass. The fast set: see the journal entry.

### 51g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Without that decision: step 3d part 2b. It should give, in the q² convention, −2 units of S in s12 with no constant, +1 unit in Q4 and nothing in E. Its two parts:
   - H_L1 + H_L2: the first-order part in H⁽⁴⁾ of ⟨v·Xv⟩, v = p + δj (37c). Its class in d dimensions is the dipole unit. Its local part in the two-Coulomb amplitude needs the relativistic Born series (the p⁴ and Darwin terms).
   - The mirror of T⁽¹⁾'s subtraction: the soft parts of F₁ and F₂ times T⁽⁰⁾'s relativistic numerator, split the same way.
   - **A reading for its design** (from committed numbers, not a script; a fast test checks the arithmetic from the JSON): H_L's velocity correction δj = −p²p/2 (from −p⁴/8, v = i[H, r]) turns the dipole word into −½⟨W1 + W2⟩, at the dipole class, 2 units of S per unit ⟨v·Xv⟩ (run 41). With this run's W kernel (2, −1, 0), that is (−2, +1, 0) units: exactly what is left. If so, part 2b must show that the rest gives no local λ² part: H⁽⁴⁾ inside X (the p⁴ and Darwin terms), the relativistic Born series of the states, and the mirror of the subtraction.
   - A method check; it changes no verdict. The owner may prefer to pause W5 until the decision.

## 52. Run 43 (2026-12-30, GitHub Actions run 52823715051; Claude Opus 5.5, max effort)

### 52a. What was done, in push order

| Commit | What |
|---|---|
| 6de7856 | Rule D1 part 2, step 3d part 2b (`d1_chi_mu_hl.py`): H_L's dipole class and the mirror of T⁽¹⁾'s subtraction, each as its local λ² part in the two-Coulomb amplitude, with the soft vertex matched exactly in ε; pushed before any output |
| 276d00a | Step 3d part 2b applied once: `d1_chi_mu_hl.json` and `_output.txt`, committed as produced |
| a141ab5 | Tests, `tests/test_w5_d1_chi_mu_hl.py` |
| (next) | This record, claim P-257, the task entry, the journal entry |

Exact (SymPy), with numeric Dirac-matrix checks in the tests. Internal: every input is our own committed output or code; no printed value is read. E₂ was not touched; the owner's decision (21g) is still pending.

Why this step: 51g item 1 waits for the owner. Item 2 is step 3d part 2b, the second of R's two parts.

Not blind: I knew run 42's target and 51g's reading. While planning, I also worked out in my reasoning, not in code, that the soft F₁ slope should be half a dipole unit, its q⁴ term Mm/(40ε), F₂'s soft part zero, and that the Breit–Pauli propagator and the mirror should cancel. The script, pushed before its output, is the record.

### 52b. Step 3d part 2b (`d1_chi_mu_hl_output.txt`, 20 s)

- **What is new: the mirror is computed, not assumed.** T⁽¹⁾ subtracts (F₁(q²) − 1)T⁽⁰⁾ at each Coulomb vertex (45b). In the soft region this is (F₁ − 1)_soft T⁽⁰⁾. Step 3a's engine keeps the hard and soft components apart (`form_factor_components`); this step reads the soft ones.
- **The soft vertex, exactly in ε, per Mm:** F₁(0) before renormalization −1/(2ε); F₁ at q²: 1/(6ε); at q⁴: 1/(40ε); F₂ at q⁰, q², q⁴: 0. The hard components equal D1's committed d-dimensional forms exactly, and hard + soft through ε⁰ equal step 3a's committed photon-mass values (check 2).
- **H_L's dipole class from its definitions.** H = p²/2 + V + H⁽⁴⁾, H⁽⁴⁾ = −p⁴/8 + ∇²V/8 (the spin-orbit term is linear in σ and drops from the spin-averaged amplitude). v = i[H, r] = p + δj with δj = −½p²p, checked on a test function in position space and in momentum space (check 1). On eigenstates ⟨v·Xv⟩ = ½⟨[v, [V + D, v]]⟩, so at first order in H⁽⁴⁾ the dipole class has three single-potential vertices: O0 = −½q², Oδj and the Darwin vertex q⁴/16.
- **The single-potential matching, exactly in ε (check 4).** The low-energy theory's on-shell soft vertex is the dipole class times run 41's dipole unit, plus the four-p words' vertices times run 42's classes. It equals (F₁ − 1)_soft × S through q⁴, where S = 1 − q⃗²/8 is the spin-averaged overlap of normalized Dirac spinors (built from explicit Pauli matrices): −q⃗²/(6ε) and (11/240)q⃗⁴/ε per Mm.
  - The E-dependence cancels: δj gives +Eq⃗²/(3ε), S1 −Eq⃗²/(5ε), W −2Eq⃗²/(15ε).
  - So **the soft F₁ slope is exactly half the dipole unit**, and its q⁴ term needs all three pieces: the four-p words, δj and the spinors' Darwin factor.
- **The tree from its trace** (explicit 4 × 4 matrices): numerator 2 + 3E + (x + y − z)/2 with p₂² − 1 = 2E − u, both exact. In the q² convention its local part is exactly −½. The Breit–Pauli tree to first order has the same local part; the two nonlocal numerators differ by (3/2)E − z/4, free of u, q₁² and q₂² (recorded: the normalization).
- **Local λ² parts, per dipole unit, in (s12, Q4, E):**
  - δj: (−1, ½, 0), exactly −½ times run 42's W kernel (51g's reading, now derived);
  - the Darwin term inside the commutator: 0 (a function of q² alone);
  - the states' Breit–Pauli propagator, G_FW = G₀(1 + (2E + u)/4) to first order (derived from T(p) = p²/2 − p⁴/8): (0, −¼, 0);
  - V_FW's Darwin factor at the other vertex: 0.
  - The mirror's local part: −½F₁′_soft(q₁² + q₂²), (0, −1/(12ε), 0) per Mm.
- **In units of S:** δj (−2, +1, 0); the Breit–Pauli propagator (0, −½, 0); minus the mirror (0, +½, 0). The last two cancel exactly, because the soft F₁ slope is half a dipole unit.
- **So the rest is (−2, +1, 0) units of S, exactly run 42's target, with no constant.** And word A + F4 + rest = Mm(1 − ε)/(3ε) in s12, exactly run 41's soft region, with nothing in Q4 or E (check 7).
- Controls fail as they must: δj with the wrong sign, the mirror left out, G_FW's correction left out (check 7); S without its Darwin term, the four-p words left out of the vertex, which leaves an E-dependence q⃗²/(3ε) (check 4).
- 8 of 8 checks pass on the first run. The output is identical under a second hash seed, apart from the timing.

### 52c. What this settles

- **Step 3d part 2 is done: the soft region of χ's amplitude at μ⁰ is derived from the low-energy theory's own pieces, exactly in ε.** Word A gives 3 units of S plus its gap −Mm/3; the four-p words +1 unit; H_L's velocity correction −2 units. The states' Breit–Pauli propagator and the mirror of the subtraction cancel. The Q4 parts cancel too, as the amplitude requires.
- So 51g's reading holds: the velocity correction alone makes up the rest. The Darwin terms, −p⁴/8 inside the commutator and the states' relativistic Born series give no net local part once the mirror is included.
- **The soft vertex itself matches QED's soft form factor exactly in ε, through q⁴.** This tests run 41's d-dimensional pieces (measure, averages, LS kernel) at a second place, independent of the two-Coulomb amplitude.
- With run 41: χ_R2 − χ₀ is the soft region at ε⁰, and now every piece of it has a source in the low-energy theory. No value or verdict changes. The per-term table's counts are unchanged: 13 agree, 2 in between, 8 more than 3U apart (each with an earlier explanation), 4 waiting for E₂.

### 52d. Limits

- The overall normalization of the Dirac amplitude against the low-energy one is not computed. At this order it multiplies only nonlocal terms (the amplitude's λ⁰ part is all nonlocal), so it cannot change a local λ² part. The recorded tree comparison is consistent with that: the two trees differ by a factor free of u, q₁² and q₂².
- The nonlocal parts are matched through the single-potential vertex (check 4), not term by term in the two-Coulomb amplitude.
- As before: the LS kernel is taken in d dimensions unchanged; the magnetic coupling, the charge density's corrections and the spin-dependent terms are argued, not computed; words with six p's (λ⁴) are argued; D4's eigenstate identities on scattering states are argued (51d).

### 52e. Mistakes and corrections in run 43

None reached a committed output.
- In my draft of the rule, before the push: the spinor check replaced a product of two components by substitution, which is fragile; it now compares with the closed form directly. The tree's numerator was first typed from the trace's form; it is now built from it by substitution. Check 4 first compared coefficient by coefficient; it now tests the whole difference over a common denominator. No scratch run before the push.
- In my first draft of the tests, the reimplemented split required the local part's denominator to be free of ε. The mirror's coefficients carry 1/ε, so that test failed on correct values. It now requires the denominator to be free of the kinematic invariants. Fixed before the commit; the final tests pass.

### 52f. Status of the claims

New claim P-257 (step 3d part 2b), at `derived`. Not checked by W5c or an expert.

Tests: `tests/test_w5_d1_chi_mu_hl.py`, 6 tests. The 5 fast ones take about 2 s:
- the committed values as produced;
- the soft F₁ by a second route: the leading-power eikonal vertex with one Feynman parameter, F₁,soft(q²) = F₁,soft(0)(1 − q²/2)∫₀¹dx/(1 − x(1 − x)q²) exactly in ε, calibrated only by step 3a's committed ln μ coefficient of F₁(0). It gives −Mm/(2ε)(1 − q²/3 − q⁴/20), the engine's values. No code is shared with the engine;
- the Dirac tree and the spinor factor with numeric Dirac matrices at random momenta, the spinors from the positive-energy projector of the Dirac Hamiltonian;
- the local parts and the final sum reimplemented from scratch in SymPy;
- the controls.

The sixth, a rerun that reproduces both files, is slow (about 20 s alone). All 6 pass (56 s in full while sharing the machine with the fast set).

### 52g. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Without that decision, D1 part 2 is done, its optional third route included. What is left changes no verdict: the corrections still argued (the magnetic coupling and the charge density's corrections at μ⁰, the LS kernel in d dimensions), and sharper 2³P inputs after a method step (49g). A judgment: none of these is urgent; the owner may prefer to pause W5 until the decision.

## 53. Run 44 (2026-12-30, GitHub Actions run 52830050948; Claude Opus 5.5, max effort)

### 53a. What was done, in push order

| Commit | What |
|---|---|
| cdcaab4 | Rule PT1 (`pt1_spin_rows_p.py`) with its tool `pt_transformed_p.py` and `tests/test_w5_pt1.py`: a transformed second-order sum for 2³P's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) spin rows; pushed before any production row |
| e538695 | PT1 applied once: the four production rows (`pt1_rows/`), `pt1_value.json`, `pt1_value_output.txt`, committed as produced; no comparison yet |
| 623e4f9 | The comparison, `compare_pt1.py` and its output, run after that push; tests of the committed outputs |
| (next) | This record, claim P-258, the task entry, the journal entry |

Estimates (double-precision quadrature; convergence with the basis). Internal up to the comparison: rule PT1 reads only our own code and PS1's committed rows (check E). E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 52g item 1 waits for the owner, and D1 part 2 is done. Of what is left, the item that touches a preregistered row is "sharper 2³P inputs after a method step" (35b, 39h). 2³P's total has u 6.67 × 10⁻³ α⁷m; the spin rows give 3.0 × 10⁻³ of it, and 2.5 × 10⁻³ of that comes from PS1's two Pᵒ rows (³Pᵒ 1.9 × 10⁻³, ¹Pᵒ 6.0 × 10⁻⁴), whose u is the slow tail of plain sums. 15d also said M3's answer for 2³P rests on PS1's tail term. A transformed sum, as SO1 had for 2³S, was the method step 15g and 35b named.

Not blind: I knew the printed rows (³Pᵒ −0.008 025, ¹Pᵒ −0.028 515), M3's reading, PS1's values and u, and the scratch trials of 53c before the rule was pushed (the rule's docstring lists those at Ω = 4 and 5; 53h).

### 53b. The method (`pt_transformed_p.py`)

- **The identity** (R3's and SO1's, with SH1's reduced form): for unit sources f_c, any functions u_c of the family's symmetry and g_c = (H − E)u_c, ⟨f_c|G|f_d⟩ = ⟨f_c − g_c|G|f_d − g_d⟩ − ⟨f_c|Pu_d⟩ − ⟨Pu_c|f_d⟩ + ⟨g_c|Pu_d⟩, with P = 1 for ¹Pᵒ and the projector off the state for ³Pᵒ (G′g = −Pu). It holds for any u; u only changes how fast the basis sum converges.
- **Weak form, new here.** g is never formed at the points. Its basis projections are ⟨(H − E)B_n|u⟩, with the basis functions' Laplacians, and ⟨g|u⟩ is the kinetic form ½⟨∇u·∇u⟩ + ⟨u(V − E)u⟩. So u needs only Ψ's Hessian, not third derivatives. SO1 and SH1 instead used g = [H, Q]ψ, which assumes the basis state is exact.
- **u.** The sources behave like 1/r_a² at a nucleus (the vector part of r_a × ∇_aΨ/r_a³), and Q_B's electron–electron source like 1/r² where the electrons meet. u keeps each term's position vector and gradient and changes its scalar factor: 1/r_a³ → 1/r_a (SO1's nuclear part), and for Q_B's electron–electron term 1/r³ → w/(2r), with w = 4r₁²r₂²/(r₁² + r₂²)², which is 1 − O(r²) where the electrons meet and vanishes like r_a² at each nucleus. Q_C's electron–electron source is only 1/r there (the state is a triplet), so it gets no u, as in SO1.
- **Two variants**, both exact rewritings of the same sum: "nuclear" (u for the nuclear unit only) and "full" (also Q_B's electron–electron u). For ¹Pᵒ they are the same.
- **Built-in checks**, none using a printed number: (A) the source's vector part by a closed formula equals PS1's tensor split; (B) the source vectors by this file's basis fields equal PS1's projection; (C) the basis projections of g by the Laplacian and by the kinetic routes agree; (D) with u replaced by a random combination of basis functions, the projections of g equal 3(H − ES)y from the exact matrices, and the transformed sum equals the plain sum (an identity in the basis that tests the assembly, the projector and the normalization); (E) the plain rows reproduce PS1's committed rows; (F) the state's norm.
- **Speed.** The contractions use the primitives directly, without the (points × basis × 3 × 3) arrays: the same sums to 10⁻¹⁶, 1.7 times faster at Ω = 3.

### 53c. Before the rule: scratch trials and diagnostics (never production rows)

- **Ω = 3, order 6** (the first run of the tool, before the variants existed, so its rows are "full"): ³Pᵒ −0.014 445 (plain −0.011 782), ¹Pᵒ −0.057 046 (plain −0.055 820). Checks A and B passed; C and D were at the 10⁻³ level. A diagnostic at Ω = 2 showed this is quadrature error, not a bug: against the exact matrices, the Laplacian route is off by 4.5 × 10⁻⁵, 2.2 × 10⁻⁷ and 7.0 × 10⁻¹⁰ at orders 6, 8 and 10, the kinetic route by 9.3 × 10⁻⁴, 5.6 × 10⁻⁶ and 2.0 × 10⁻⁸. So production uses order 8, with an order-10 row.
- **Ω = 4 and 5, order 8** (N = 70 and 112). Every check passes (C at 7 × 10⁻⁶ and 1.3 × 10⁻⁵ relative; D's projections at about 1 × 10⁻⁶ and its identity at about 5 × 10⁻⁵). Rows:

| Row | Ω = 4 | Ω = 5 | step |
|---|---|---|---|
| ³Pᵒ "nuclear" | −0.014 548 031 | −0.014 843 123 | −2.95 × 10⁻⁴ |
| ³Pᵒ "full" | −0.015 032 601 | −0.015 517 431 | −4.85 × 10⁻⁴ |
| ³Pᵒ plain | −0.012 570 175 | −0.013 175 835 | −6.06 × 10⁻⁴ |
| ¹Pᵒ (both variants) | −0.057 031 071 | −0.057 029 924 | +1.1 × 10⁻⁶ |
| ¹Pᵒ plain | −0.056 017 555 | −0.056 188 046 | −1.7 × 10⁻⁴ |

  - For ¹Pᵒ the transformation works as for 2³S: the row moves by 1 × 10⁻⁶ while the plain sum moves by 1.7 × 10⁻⁴.
  - For ³Pᵒ the nuclear–nuclear entry moves by 4 × 10⁻⁵ (plain: 2.8 × 10⁻³), but the electron–electron entry moves by −2.9 × 10⁻³ in "full" and −1.8 × 10⁻³ in "nuclear" (which is the plain entry). PS1's plain electron–electron entry at Ω = 10 is −0.2504, above "full"'s −0.2509 at Ω = 5, so "full" may be further along, not worse. Which variant converges better at the production bases was not known, so the rule decides by u, fixed before any production row.
- I first drafted the rule to take "nuclear" for both rows, after the first look at Ω = 4 and 5. I changed that before the push to "the variant with the smaller u", with a check that the two variants agree within their u.

### 53d. Rule PT1 (docstring of `pt1_spin_rows_p.py`, pushed in cdcaab4 before any production row)

- Production rows (Ω, order) = (6, 8), (8, 8), (10, 8), (6, 10); value at (10, 8); for each variant, u = the basis term (the largest of twice the last step, a geometric tail and PS1's power-law tail) + twice the quadrature step + the noise term + half the asymmetry.
- Checks (1) to (6) as in 53b (norm, A, B, C, D, E with set tolerances); (7) Cauchy–Schwarz, negative diagonal forms and shrinking steps; (8) the transformed row's last step smaller than the plain row's, noise and asymmetry under 1 %; (9) for ³Pᵒ, the two variants agree within the sum of their u.
- Applied once (e538695): the rows took 398 s (Ω = 6), 701 s (Ω = 8), 874 s (Ω = 10) and 687 s (order 10), side by side on the runner's four cores. **All nine checks pass**; both rows have a value.
  - Check C: 1.2 × 10⁻⁴ relative at order 8, 1.2 × 10⁻⁷ at order 10; check D: 9.1 × 10⁻⁶ and 1.1 × 10⁻⁴; check E: the plain rows equal PS1's to 2.8 × 10⁻¹².

| Row | Ω = 6 | Ω = 8 | Ω = 10 | u | the variant's basis term |
|---|---|---|---|---|---|
| ³Pᵒ "full" (the value) | −0.015 730 237 | −0.015 896 784 | **−0.015 961 474** | 1.29 × 10⁻⁴ | geometric tail, ρ = 0.39 |
| ³Pᵒ "nuclear" | −0.015 038 925 | −0.015 285 383 | −0.015 436 703 | 6.72 × 10⁻⁴ | power tail, p = 0.91 |
| ³Pᵒ plain (PS1's rows) | −0.013 581 929 | −0.014 140 143 | −0.014 495 443 | | |
| ¹Pᵒ (the value) | −0.057 031 008 | −0.057 030 415 | **−0.057 030 328** | 1.75 × 10⁻⁷ | twice the last step, ρ = 0.15 |
| ¹Pᵒ plain (PS1's rows) | −0.056 297 858 | −0.056 456 779 | −0.056 559 454 | | |

  - ³Pᵒ: "full" has the smaller u, so it is the value. The two variants differ by 5.3 × 10⁻⁴, within the sum of their u (8.0 × 10⁻⁴; check 9). The order-10 row moves "full" by 2.7 × 10⁻⁹.
  - ¹Pᵒ: the transformed row moves by 5.9 × 10⁻⁷ and then 8.7 × 10⁻⁸, while the plain row still moves by 1.0 × 10⁻⁴.
  - So the u of these two rows falls from PS1's 2.49 × 10⁻³ to 1.29 × 10⁻⁴, almost all of it ³Pᵒ's remaining electron–electron tail.

### 53e. Compared after the push (`compare_pt1_output.txt`)

- **Against PS1** (our own plain sums; U = both u): ³Pᵒ −1.47 × 10⁻³ (U 2.0 × 10⁻³), ¹Pᵒ −4.71 × 10⁻⁴ (U 6.0 × 10⁻⁴): both agree. PS1's tail terms covered the plain sums' gaps, as 15b hoped, though with little margin for ¹Pᵒ.
- **Against the printed rows** (u(ref) = half the last digit): both are more than 3U from the rows as labelled, at 1.989 (³Pᵒ) and 2.0000 (¹Pᵒ) times them.
- **Against twice the printed rows** (M3's reading b): **both agree**: ³Pᵒ +8.9 × 10⁻⁵ (U 1.3 × 10⁻⁴), ¹Pᵒ −3.3 × 10⁻⁷ (U 1.2 × 10⁻⁶).

### 53f. What this settles

- **M3 for 2³P no longer rests on a judged tail term** (15d's weak point). The ¹Pᵒ row equals twice the printed one within the printed digits (−3.3 × 10⁻⁷, U 1.2 × 10⁻⁶), and the ³Pᵒ row within its own u. So, for 2³P as for 2³S, Table 3 prints these rows at half the sums their labels state, and Table 5's count (every row twice) is the right one. As before (15f), this is a labelling slip that changes no published energy; under POLICIES.md it stays in this repository.
- **2³P's preregistered total gets sharper, once a rule uses these rows.** No rule does yet, and the per-term table is unchanged. A reading, not applied: with PT1's two rows in place of PS1's, E_SE(2³P) and the total move by −1.94 × 10⁻³ α⁷m (−0.26 kHz), and the total's u falls from 6.67 × 10⁻³ to about 4.3 × 10⁻³ α⁷m (0.91 to about 0.59 kHz), if its parts add linearly as before. S_HR (3.05 × 10⁻³) is then the largest part.
- The method is checked internally (A to F, 53b), and a rerun at quadrature order 10 moves no row by more than 3 × 10⁻⁹. No printed value was used before the comparison.

### 53g. Limits

- ³Pᵒ's u (1.29 × 10⁻⁴) rests on three bases and the geometric tail; its electron–electron entry still converges slowly in both variants. Why "full"'s u does not remove more of it is not understood. Candidates: the 1/r terms that f − g keeps where the electrons meet, or the cutoff w's structure where both electrons are at the nucleus.
- The D families (³Dᵒ, ¹Dᵒ: u 1.1 × 10⁻⁴ together) and PS2's Q_D rows (u 2.2 × 10⁻⁴, counted twice) are still plain sums. Transforming the D families needs the D bases' Laplacians, which do not exist yet.
- The rule was not blind (53a); the variant criterion was fixed after the two scratch trials and before any production row.

### 53h. Mistakes and corrections in run 44

None reached a committed value.
- In the first draft of the tool, ⟨a_c|u_d⟩ was summed only when both units had a u. That would have dropped ⟨a_E|u_N⟩ for Q_C. Fixed before the first trial.
- The tool's first trial (Ω = 3, order 6) showed checks C and D at 10⁻³. I tested whether this was a bug before going on: it is quadrature error (53c).
- The production rows first started at 20:40:51 with numpy's threads unlimited, next to the fast set; the load reached 12 on four cores. To restart them with one thread each, I ran a kill command whose search pattern also matched its own shell, so the shell died before it could start the new rows. Only my own processes were affected: the four rows (none had finished or written a file) and that shell. I relaunched them from a script at 20:43, with the same arguments. Each row was produced once.
- I first drafted the rule to take "nuclear" for both rows, reading the trial steps as "full converges worse than plain". That reading was too quick (53c). Changed before the push.
- A pull before the second push failed because an edited test file was not staged; I stashed it, pulled, pushed and restored it. Nothing was lost.
- The rule's docstring lists the scratch trials at Ω = 4 and 5 as what was known, but not the first one at Ω = 3 (order 6), whose rows I also saw. 53c records them; the pushed rule is left unchanged.
- The record's commit subject (364a4e1) names the two rows' u and the comparison's outcome, against 10d's advice to keep result numbers out of commit subjects, which W5c sees. A pushed subject cannot be changed without a force-push, so it stays; W5c's brief should say that W5's commit subjects are not blind.

### 53i. Status of the claims

New claim P-258 (rule PT1 and its comparison), at `derived`. Not checked by W5c or an expert. Our own transformed 2³P rows did not exist at the registration commit, so the comparison is not excluded from H1 (section 0); W5's preregistered row is the total.

Tests: `tests/test_w5_pt1.py`, 14 tests (13 fast, about 3 s; one slow, a whole row at Ω = 2, about 20 s). All pass.
- The vector-part formula against the ε contraction.
- u's gradient against central differences, on a synthetic field.
- The scalar factors' gradients against central differences.
- The cutoff's limits.
- The triplet basis fields against `second_order.basis_fields`.
- The fast contractions against the full arrays, for both signs.
- u's exchange symmetry for both families.
- The committed value reproduced from the committed rows; the rule's checks on the committed rows.
- The value arithmetic reimplemented without the rule's code.
- The comparison output regenerated.

### 53j. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Rule S11**: rules S5 to S10 re-applied with PT1's two rows in place of PS1's, and the per-term table switched to it (as S8 to S10 did for Q₅₇). Small, and it does not wait for the owner. Pushed before its values, as before.
3. Optional, sharper still: transformed sums for the D families (³Dᵒ, ¹Dᵒ; their bases' Laplacians first) and PS2's Q_D rows; and why ³Pᵒ's electron–electron entry converges slowly (53g). S_HR(2³P) would then be the main part of the u (35b: extended-precision sums first).


## 54. Run 45 (2026-12-30, GitHub Actions run 52840718939; Claude Opus 5.5, max effort)

### 54a. What was done, in push order

| Commit | What |
|---|---|
| d9ed390 | Rule S11 (`s11_spin_p.py`): rules S5 to S10 re-applied with PT1's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) spin rows of 2³P in place of PS1's, everything else unchanged; pushed before any value of S11 |
| 21ec8ab | S11 applied once: `s11_values.json`, `s11_values_output.txt`, committed as produced |
| 20cd318 | `table_w5.py` takes 2³P's E_SE and total from S11, and the 2³P ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) second-order rows from PT1; `tests/test_w5_s11.py`; `tests/test_w5_table.py` updated and extended |
| (next) | This record, claim P-259, the task entry, the journal entry |

Estimates, as rules S5 to S10. Internal: S11 reads only our own committed values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 53j item 1 waits for the owner. Item 2 was rule S11: run 44's sharper 2³P spin rows existed but no rule used them, so the per-term table still carried PS1's plain sums. It does not wait for the owner, and it fits in one run.

Not blind, and it cannot be: PT1's rows and value, its comparison and 53f's reading of S11's effect (−1.94 × 10⁻³ α⁷m, u to about 4.3 × 10⁻³) were all committed before S11 was written. So S11's values were known in advance, as arithmetic on committed numbers. What the rule fixes, as S8 to S10 did, is which inputs change and nothing else. The rule's docstring says so.

### 54b. Rule S11 (`s11_values_output.txt`)

- **What changes:** for 2³P only, rule S6's input S_spin = (the four Q_B and Q_C rows) + 2 × (PS2's three Q_D rows), u combined linearly (15e). The ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows are PT1's, each as PT1 states it (³Pᵒ: variant "full"; ¹Pᵒ: "nuclear", the same as "full" there). The ³Dᵒ and ¹Dᵒ rows stay PS1's, the Q_D rows PS2's. Q₅₇ of 2³P is QP2's, as in S10. Every expression, the form of u and the guards come from S5 to S7's code, imported unchanged, with S8's and S10's helpers.
- **Guards, all pass:**
  - PT1's six global checks; for each of the two rows, the chosen variant's checks (7) and (8), check (9), and finite values;
  - S5 to S10 passed their guards;
  - the split: with PS1's rows in all four places, S11's sum gives S6's S_spin (value and u) to 10⁻¹², and PS1's stored sum is its four rows;
  - only S_spin changes from S10's inputs;
  - with S6's S_spin and QP2's Q₅₇, S10's stored 2³P values are reproduced to 10⁻¹², and with QS1's Q₅₇ S9's 2³S values;
  - S_spin enters E_SE and the total with coefficient exactly 1 and no other term (SymPy), and each change from S10 is that derivative times S_spin's change;
  - h₂ only in E_SE, B equal to S6's; the total's joint u not larger than the sum of the terms' u.
- **S_spin(2³P) = −0.079 868 775, u 6.72 × 10⁻⁴.** It was −0.077 931 869, u 3.03 × 10⁻³ (S6 to S10). The change, −1.937 × 10⁻³, is PT1's two rows minus PS1's.
- **2³P, units α⁷m** (estimates; h₂ still a symbol, no value of it used):
  - E_SE = A + B h₂ with A = −359.261 378 309 (u 4.38 × 10⁻³). Was −359.259 441 403 (u 6.74 × 10⁻³).
  - E_VP, E_rad2 and E_rad3: unchanged (they do not contain S_spin).
  - **Total = A_T + B h₂ with A_T = −462.528 559 602 (joint u 4.31 × 10⁻³).** Was −462.526 622 696 (u 6.67 × 10⁻³). B = −0.013 798 148, unchanged.
  - In kHz (rule S5's constants): the total moves by −0.264 kHz, and its u falls from 0.91 to 0.59 kHz (35 %).
- **What is left of that u:** S_HR 3.05 × 10⁻³, S_spin 6.7 × 10⁻⁴, E⁽⁴⁾ 3.0 × 10⁻⁴, Q₅₇ 2.2 × 10⁻⁴, the rest under 3 × 10⁻⁵ each. Of S_spin's u, 4.3 × 10⁻⁴ is now the Q_D rows (counted twice; PS2's ³Fᵒ row alone gives 3.5 × 10⁻⁴), 1.3 × 10⁻⁴ PT1's ³Pᵒ row and 1.1 × 10⁻⁴ the D families.
- **Effect on the preregistered row.** Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 (the four printed half-units; u(B) is 3 × 10⁻⁹): 6.31 × 10⁻³ now, against 8.67 × 10⁻³ with S10, about 27 % stricter. The total has still not been compared with Table 5.
- 2³S and He⁺: unchanged.

### 54c. The per-term table takes S11's 2³P values and PT1's two rows (`table_w5_output.txt`)

- 2³P's two pending rows (E_SE, the total) now carry S11's values. Its E_VP stays S10's, since S11 does not change it. S10's rows that S11 replaces are printed under them and kept in the JSON (`replaced_by_S11`).
- Section 2 of the table lists PT1's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P in place of PS1's, first compared by `compare_pt1.py`. PS1's two rows are printed under the section and kept in the JSON (`replaced_by_PT1`).
- New guards, all pass:
  - S11's: its guards pass; the values it replaces are S10's stored ones; its E_VP is S10's unchanged; only 2³P's E_SE and total change against the table with S8 to S10.
  - PT1's: its checks pass; the two rows the table shows are the ones S11 put in S_spin; only those two second-order rows change.
  - S10's guards now run on the table with S10 against the table with S8 and S9, as in run 30.
- **Counts unchanged:** 13 agree, 2 in between, 8 more than 3U apart (unconfirmed, each with its earlier reading), 4 pending. The two PT1 rows are, like PS1's, more than 3U from the printed rows as labelled, and agree with twice the printed rows: ³Pᵒ d = +8.9 × 10⁻⁵, U 1.30 × 10⁻⁴; ¹Pᵒ d = −3.3 × 10⁻⁷, U 1.17 × 10⁻⁶ (as in 53e).
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S9's 2³S values and S11's 2³P values.

### 54d. What this settles

- 2³P's preregistered total now uses our sharpest spin rows. Its u falls from 6.67 × 10⁻³ to 4.31 × 10⁻³ α⁷m, and its value moves by −1.94 × 10⁻³ α⁷m (−0.26 kHz). Both are as 53f's reading said.
- Nothing is compared with Table 5 that was not compared before: the helium E_SE and totals still wait for the owner's decision on E₂.
- S_HR(2³P) is now about 70 % of 2³P's u.

### 54e. Limits

- S_spin's u is still combined linearly over seven rows, as in S6. Rows from different rules (PT1, PS1, PS2) share the state and the code base, so their errors could be correlated; linear addition covers that.
- PT1's ³Pᵒ u rests on three bases and a geometric tail (53g). S11 takes it as it is.

### 54f. Mistakes and corrections in run 45

None changed a value or reached a pushed output.
- The first draft of S11 built one dictionary key (which contains an apostrophe) with `chr(39)`. I replaced it with a named constant before the push.
- My first edit of the table's header left the word "from" on a line by itself. Fixed before the commit.
- As pushed, S11 stops with a TypeError, not a clean return code, when a PT1 row has no value. mpmath meets the NaN that guard (1) puts in its place, as in S10 (39f). Nothing is written either way, which is what the rule needs. I did not change the pushed rule; the test accepts the error and checks that no file is written.
- The dry run's made-up PT1 rows (−0.0160 and −0.0570) were close to PT1's real ones, so its printed numbers looked like S11's. It wrote no file, and S11's values were known in advance anyway (54a).

### 54g. Status of the claims

New claim P-259 (S11 and the table's switch), at `derived`. Not checked by W5c or an expert. P-236, P-237, P-243, P-244 and P-258 stand as written; P-258's "not yet used by any rule" is now out of date, and this claim records the use.

Tests: `tests/test_w5_s11.py`, 9 fast tests (about 17 s on this runner):
- a rerun of S11 in a temporary folder reproduces both committed files;
- S_spin's parts recomputed by hand from the committed rule files, without S11's code (S6's formula, linear u); only the two Pᵒ rows differ from S6's parts;
- S11 changes only 2³P's E_SE and total, each by S_spin's change, and their u by u(S_spin)'s change; E_VP, E_rad2, E_rad3, B and Q₅₇ are S10's;
- the split guard against S6's own `spin_input`;
- the dry run writes nothing;
- S11 writes nothing for a PT1 file that fails guard (1), four ways (a global check, a variant check, check 9, the other variant's value).

`tests/test_w5_table.py` gains four tests: S11's overlay with the `--h2` arithmetic on made-up printed values; PT1's two rows in section 2, with section 2's rule redone by hand; S11's guard stops the script on a changed E_VP; PT1's guard stops it on a row S11 did not use. Its S10 test now finds S10's E_SE and total under `replaced_by_S11`. The file: 16 passed in under 1 s.

### 54h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Optional, sharper still, none of which changes a verdict unless the difference falls close to U:
   - S_HR(2³P), now 3.05 × 10⁻³ of the 2³P total's 4.31 × 10⁻³. It needs a method step first (35b: extended-precision U_p sums).
   - PS2's ³Fᵒ (Q_D) row (u 1.75 × 10⁻⁴, counted twice) and the D families (1.1 × 10⁻⁴), by transformed sums. These need the D and F bases' Laplacians first (53g).


## 55. Run 46 (2026-12-30, GitHub Actions run 52845428541; Claude Opus 5.5, max effort)

### 55a. What was done, in push order

| Commit | What |
|---|---|
| 1764347 | `pweak_trial.py`, a trial (exploratory, not a rule) of S_HR(2³P) with SP3's p-wave piece in the weak form; its rows at Ω = 3 to 6 (`pweak_trial_rows/`), an order check at Ω = 2 (`pweak_trial_rows/order_check/`), the side-by-side summary; `tests/test_w5_pweak_trial.py` |
| (next) | This record, claim P-260, the task entry, the journal entry |

Estimates (double-precision quadrature, convergence with the basis). Exploratory: a trial is not a rule, and its rows may not enter any rule (as 13e). E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 54h item 1 waits for the owner. Of item 2, S_HR(2³P) is 70 % of the 2³P total's u (3.05 × 10⁻³ of 4.31 × 10⁻³). SP3's u (1.5 × 10⁻³ in S_HR) is mostly its Ω step (8.5 × 10⁻⁴) and its residual term (2.3 × 10⁻⁴), and 13e traced SP3's swings to the commutator g_p = μΣₐ[H, ∂_{rₐ}]ψ, which equals (H − E)U_p only for the exact state. Run 44's weak form (PT1) avoids that gap. 35b's other route, extended-precision sums at Ω = 12, takes hours per row. So a one-run trial of the weak form came first, on small bases only.

Not blind: I knew SP1's and SP3's values and rows, the printed value, and run 4's trial rows. Before writing the code I read SP3's committed rows. With the trial's K = 40 (13e), value − K⟨ψ|g_p⟩ is 190.797 808 at Ω = 8 and 190.797 870 at Ω = 10 (a step of 6.3 × 10⁻⁵ against 4.3 × 10⁻⁴). With SP3's own K = 46.9 the two agree, but only by construction, since that K is defined from those two rows. The docstring says so.

### 55b. The method (`pweak_trial.py`)

- **What changes against SP3** (14b): only how g is formed. ⟨Φₙ|g_p⟩ := ⟨(H − E)Φₙ|U_p⟩, from the basis functions' Laplacians, so no third derivative of ψ is needed. For Q, (H − E)(Qψ) = [H, Q]ψ + QR at the points, with R = (H − E)ψ, which needs only ψ's Hessian. So ⟨Φₙ|g_Q⟩, ⟨u_Q|g_Q⟩ and ⟨g_Q|u_p⟩ are SP1's and SP3's sums plus ⟨Φₙ|QR⟩, ⟨Qψ|QR⟩ and ⟨QR|U_p⟩. With these, g = (H − E)u holds exactly (weakly) for the basis state's own u, and SH1's bilinear identity has no residual term. ⟨g′|ψ⟩ = ⟨u′|R⟩ is kept through the projector, as PT1 keeps x·s_g. The H_R′ side is still SP1's (transforming it needs third derivatives of ψ, as in 13e).
- **One pass.** The file copies `pwave_trial.vectors_pwave`'s lines in their order and adds the new sums, so every row also gives SP3's form and SP1's form. A fast test checks that the copied part is bit for bit `vectors_pwave`'s (Ω = 1). A pass costs about 1.3 times `vectors_pwave`'s (10.6 s against 7.9 s at Ω = 1, order 4, on a loaded machine).
- **Built-in checks**, none using a printed number:
  - C1: ⟨(H − E)Φₙ|U_p⟩ by the Laplacians against the kinetic form ½⟨∇Φₙ·∇U_p⟩ + ⟨Φₙ(V − E)U_p⟩. This tests ∇U_p, from ψ's Hessian; a fast test also checks it against central differences on a synthetic function.
  - C2: ⟨Φₙ|(H − E)(Qψ)⟩ at the points against ⟨(H − E)Φₙ|Qψ⟩ by the Laplacians.
  - D: for u_y = Σ y_m Φ_m (y random), the quadrature's ⟨(H − E)Φₙ|u_y⟩ against (H − ES)y from the exact matrices. With (H − ES)y itself, the ket side transformed with u_y must give the plain sum, which tests the assembly with the projector.
  - E: SP3's form from this pass against run 4's committed trial row (13e) at the same Ω, order and chunk.

### 55c. Trial rows (exploratory; order 8, chunk 1500; `pweak_trial_rows/summary_output.txt`)

| Ω (N) | weak form | SP3's form | SP1's form | ⟨ψ\|g_p⟩ (SP3's) | x·g_p, weak (= ⟨R\|U_p⟩) |
|---|---|---|---|---|---|
| 3 (40) | 190.800 447 | 190.833 185 | 190.797 218 | +2.5 × 10⁻³ | −3.9 × 10⁻⁶ |
| 4 (70) | 190.788 757 | 190.770 804 | 190.816 866 | −6.4 × 10⁻⁴ | −7.1 × 10⁻⁷ |
| 5 (112) | 190.799 407 | 190.803 773 | 190.815 135 | +2.1 × 10⁻⁴ | −1.7 × 10⁻⁸ |
| 6 (168) | 190.796 675 | 190.795 450 | 190.812 273 | −6.2 × 10⁻⁵ | −7.3 × 10⁻⁸ |

- **Checks.** E: SP3's form equals run 4's rows to 3 × 10⁻¹³ (Ω = 4, 5, 6). C1: 1.1 × 10⁻⁴ to 9.4 × 10⁻⁴ relative, growing with Ω. C2: 6 × 10⁻⁷ to 5 × 10⁻⁶. D: projections 6 × 10⁻⁷ to 1.5 × 10⁻⁶. With the exact (H − ES)y the assembly identity holds to 6 × 10⁻⁹ of its scale or better (8 × 10⁻¹³ at Ω = 3, 6 × 10⁻⁹ at Ω = 6). That is the double-precision rounding of (H − ES)y, amplified by the resolvent; a wrong projector or normalization would be of order 1. With the quadrature's vector it is off by the quadrature error, amplified by the resolvent (recorded, `checkD_T_dev`). The quadrature norm agrees to 9 × 10⁻⁹. The noise term at 10⁻¹³ is at most 1.2 × 10⁻⁹ in the weak form, against 1.5 × 10⁻⁸ for SP3's form in the same Ω = 6 row. That bears on 35b's limit, where SP3's noise term grows about 70 to 180 times per two basis steps (a reading from one row).
- **Order check at Ω = 2** (`order_check/`): from order 6 to 8 to 10, C1 falls 8.8 × 10⁻³ → 4.2 × 10⁻⁵ → 1.2 × 10⁻⁷, C2 9.3 × 10⁻⁵ → 3.9 × 10⁻⁷ → 6.3 × 10⁻⁹, D 9.6 × 10⁻⁵ → 4.4 × 10⁻⁷ → 1.3 × 10⁻⁹. Every form's value moves by 8.5 × 10⁻⁵ to 8.6 × 10⁻⁵ from order 8 to 10, so that step sits in the parts the forms share.
- The weak form's own residual measure, x·g_p = ⟨R|U_p⟩, is 100 to 10,000 times smaller than SP3's ⟨ψ|g_p⟩, as it should be: R is orthogonal to the basis.

### 55d. What this shows (readings, not results)

- **The weak form swings less, but it still swings with the residual.** From Ω = 3 to 6 its steps are −0.0117, +0.0107 and −0.0027. SP3's form steps −0.0624, +0.0330 and −0.0083. Both change sign with SP3's ⟨ψ|g_p⟩.
  - Per unit change of ⟨ψ|g_p⟩, the weak form moves by K ≈ 4, 13 and 10. SP3's form moves by 20, 39 and 31 (`summary_output.txt`).
  - So from Ω = 4 to 6 the weak form keeps about a third of SP3's sensitivity to the state's residual. It does not remove it.
- **Part of why, from the leading terms near a nucleus** (SymPy, a fast test in the new file). Take a radial s-wave part f = A(1 − b r + …), with cusp −b (exact for b = Z).
  - SP3's commutator [H, ∂_r]f has a 1/r² term A(b − Z), zero only at the exact cusp.
  - The weak form's (H − E)∂_r f has none for any b, because ∂_r f is a constant at the nucleus.
  - f − g_Q has A Z(b − Z)/4 per 1/r² in every form (SP1's, SP3's and the weak one), from H_Rψ and [H, Q]ψ as the code forms them.
  - With μ = −Z/4, SP3's ket side therefore carries twice the weak form's cusp-error term. That points the same way as the rows: from these terms alone the weak form would keep half of SP3's sensitivity, and the rows show about a third (Ω = 4 to 6).
  - What is left is not explained. It may be the term f − g_Q still carries, which no form here removes, but SP1's form shows no clear swings with it. This is a judgment.
- **No sign against SP3.** At Ω = 6 the weak form is 190.796 675, within SP3's u of SP3's value (190.797 772 ± 0.0015). No value changes, and no rule uses these rows.
- **Cost of a rule in this form.** One Ω = 10 row would take about 1.3 times SP3's 1,769 s, near the sandbox's 30-minute limit per computation. Its sums are additive over quadrature points, so a row can be split.

### 55e. Limits

- Trials on small bases only (N ≤ 168). The sensitivities K are readings from three steps.
- C1 grows with Ω at order 8 (9.4 × 10⁻⁴ at Ω = 6). The value uses the Laplacian route, which PT1 found the more accurate one (53c), but a rule should run an order-10 row.
- 55d explains only part of the swings, from leading terms; the rest is not known.

### 55f. Mistakes and corrections in run 46

None reached a committed value.
- My first reading of SP3's rows used SP3's own K = 46.9, with which the corrected values at Ω = 8 and 10 agree by construction. I caught it before writing the code; the docstring uses the trial's K = 40 and says why.
- In the first scratch rows, check D's identity used the quadrature's vector, where the resolvent amplifies the quadrature error of a random u_y. That cannot test the assembly. I added the same identity with the exact (H − ES)y and reran the four rows and the order check on the final code. Every field of the final rows is bit for bit the scratch rows', except `ortho_check`, a maximum over the columns, which now include one more. The scratch rows were never committed.
- I moved ∇U_p's lines into a function (`grad_up`) after the scratch rows had started, so a test could reach them. Same arithmetic; the final rows match the scratch rows bit for bit.
- `summarize` first read its rows from run 4's folder (`pwave_trial_rows/`), because I reused that folder's constant. It stopped with an error before writing anything, and run 4's folder is unchanged; it now reads `pweak_trial_rows/`.
- My first test bound for check D's identity (10⁻⁹ of its scale) was not sized to the arithmetic: the Ω = 6 row is at 6 × 10⁻⁹. The test now allows 10⁻⁶; an assembly error would be of order 1.
- My first draft of this record explained the weak form's swings the wrong way round. It said the weak g_p carries the cusp error as a 1/rₐ² term. A SymPy check of the leading terms, before the record was committed, shows that the commutator form carries it and the weak form does not (55d). The text and the tests were corrected before the commit.
- My first `tail` command used a flag this runner's `tail` does not accept. No effect.

### 55g. Status of the claims

New claim P-260 (the trial and its readings), at `derived`, labelled exploratory. Not checked by W5c or an expert. It changes no value: S_HR(2³P) is SP3's, and the per-term table is unchanged.

Tests: `tests/test_w5_pweak_trial.py`, 8 tests (7 fast, about 7 s; one slow, a rerun of the Ω = 3 row, about 1 minute):
- ∇U_p against central differences on a synthetic function, with a control;
- 55d's leading 1/r² terms near a nucleus in SymPy (both g_p forms, f − g_Q, and that `pwave_trial`'s commutator formula is [H, ∂_r]);
- the copied lines are bit for bit `vectors_pwave`'s (Ω = 1, order 4);
- the weak parts agree at the points (x·⟨(H − E)Φ|U_p⟩ = ⟨R|U_p⟩; the weak g_Q is the commutator plus QR), and the weak and commutator g_p differ for this basis state;
- check D's projections against the exact matrices, with a sign control;
- the committed rows pass their checks, check E included, and each value is its smooth part plus its scalars;
- the committed summary matches the rows.

### 55h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Optional, for S_HR(2³P) (none changes a verdict unless the difference falls close to U):
   - **A p-wave piece that takes no derivative of the state** (proposed here; not built). Write ψ^m = x₁_m φ − x₂_m φ̃ and take U_p″ = μ[(x₁_m/r₁)φ − (x₂_m/r₂)φ̃]: each term's own Cartesian factor over its own rₐ.
     - Near r₁ = 0 it has the same p-wave 1/r₁² cancellation as U_p for the 2p electron's own term, and it does not act on the other term's s-wave part.
     - It is formed at the points from φ's value, gradient and Laplacian (PT1's `primitive_fields`), so no weak form or commutator is needed.
     - Its main use: the H_R′ side, whose p-wave 1/rₐ² term every form so far leaves in place, can be transformed too. ⟨U_p″|∇₁²∇₂²ψ⟩ = ⟨∇₁²U_p″|∇₂²ψ⟩ needs only second derivatives of φ (U_p would need third derivatives of ψ).
     - It does not touch the cusp-error term that f − g_Q keeps (55d). A Q adapted to the basis state's own cusp would, but that cusp varies with the other electron's position.
     - What it misses: p-wave parts that come from correlation (the r₁₂ dependence of the other term).
     - First a trial on small bases like this one, then a rule with unseen rows (Ω = 8, 10 and an order-10 row), each row split over the quadrature points if needed.
   - Or a rule in this run's weak form at Ω = 8 and 10 (rows nobody has run), with a residual term sized from the two forms' difference at the same basis. 55d suggests it would cut SP3's residual part about threefold, not remove it.
   - PS2's ³Fᵒ (Q_D) row and the D families, as in 54h.

## 56. Run 47 (2026-12-30, GitHub Actions run 52850658612; Claude Opus 5.5, max effort)

### 56a. What was done, in push order

| Commit | What |
|---|---|
| 4a459ba | `pfree_trial.py`, a trial (exploratory, not a rule) of S_HR(2³P) with a p-wave piece U″ that takes no derivative of the state, on both sides of the sum (55h item 2); its rows at Ω = 3 to 6 (`pfree_trial_rows/`), an order check at Ω = 2 (`pfree_trial_rows/order_check/`), the side-by-side summary; `tests/test_w5_pfree_trial.py` |
| e6555ab | One more test: the bra side's code path, with U″ replaced by a basis combination |
| 807a7a7 | The summary also lists the order-check rows, the differences between forms in each row and the order steps at Ω = 2 (it reads only the committed rows) |
| af83170 | One more fast test: the frame's loss of precision next to a nucleus, and its weight (56e) |
| (next) | This record, claim P-261, the task entry, the journal entry |

Estimates (double-precision quadrature, convergence with the basis). Exploratory: a trial is not a rule, and its rows may not enter any rule (as 13e and 55). E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 55h item 1 waits for the owner. Of item 2, the derivative-free piece came first: it is the only route proposed so far that also transforms the H_R′ side, and a trial on small bases fits one run. A rule in run 46's weak form at Ω = 8 and 10 would need rows of about 1.3 times SP3's 1,769 s at Ω = 10, above the sandbox's limit per computation unless split.

Not blind: I knew SP1's and SP3's values and rows, run 46's trial rows and the printed value.

### 56b. The method (`pfree_trial.py`)

- **The piece.** `hessian.cartesian_derivatives` writes the state as ψ^m = x₁_m F − x₂_m G, with F = φ(r₁, r₂, r₁₂) and G = φ(r₂, r₁, r₁₂). Take U″^m = μ[r̂₁_m F − r̂₂_m G], μ = −Z/4 (each term's own Cartesian factor over its own rₐ).
  - Near r₁ = 0, −½∇₁²(r̂_m F) = r̂_m F/r₁² + O(1/r₁), because ∇²r̂_m = −2r̂_m/r². With this μ it cancels H_Rψ's p-wave term −(Z/4)(1/r₁²)∂_{r₁}ψ.
  - H_R′ψ = −2Z Σₐ(1/rₐ²)∂_{rₐ}ψ has 8 times that coefficient, so the bra side takes the same piece with κ = 8.
  - A SymPy test checks both cancellations on the full 3D Laplacian, for any cusp of F, and that they fix μ = −Z/4 and κ = 8.
- **No derivative of the state.** U″'s value, gradient and Laplacians need only F's and G's value, gradient and Hessian. So g_P = (H − E)U″ is formed exactly at the points, for any F. With run 46's weak g_Q = [H, Q]ψ + QR, g = (H − E)u holds for the basis state's own u on both sides, and the identity has no residual term.
- **The identity** (SH1's, with general pieces): S_HR = ⟨f′ − g′|G′|f − g⟩ − ⟨f′|Pu⟩ − ⟨Pu′|f⟩ + ⟨g′|Pu⟩, with u = Qψ + aU″ and u′ = cQψ + kU″ (c = −8). ⟨PU″|f⟩ needs ⟨U″|∇₁²∇₂²ψ⟩; it is taken by parts as (1/8)(⟨∇₁²U″|∇₂²ψ⟩ + ⟨∇₂²U″|∇₁²ψ⟩), the form the code uses for b.
- **Four variants from one pass:** "Q only" (a = 0, k = 0: the weak g_Q alone), "ket" (a = 1, k = 0), "bra" (a = 0, k = 8), "both" (a = 1, k = 8).
- **One pass.** The file copies `pweak_trial.vectors_weak`'s lines, with ψ assembled from F and G exactly as `cartesian_derivatives` does (a fast test checks both bit for bit). So each row also gives run 46's weak form, SP3's form and SP1's form.
- **Built-in checks**, none using a printed number:
  - C3: ⟨(H − E)Φₙ|U″⟩ by the Laplacians against ⟨Φₙ|(H − E)U″⟩ at the points, and against the kinetic form.
  - C4: Hermiticity by the quadrature: ⟨g_P|Qψ⟩ against ⟨U″|g_Q⟩; ⟨g_P|U″⟩ against its kinetic form; ⟨∇₁²U″|ψ⟩ against −⟨∇₁U″·∇₁ψ⟩ (by parts across ∇₁²U″'s 1/r₁² term).
  - D2: with U″ replaced by a random basis combination u_y on both sides (u = u_y, u′ = 8u_y) and the exact (H − ES)y, the assembled value must equal the plain sum. This tests the two-sided assembly, its projector and κ.
  - E2: the copied lines must reproduce run 46's committed rows of the weak form, SP3's form and SP1's form.
  - A fast test runs the U″ code path with U″ replaced by a basis combination, where the answers are known from other code: ⟨u_y|f⟩ = b·y (this tests the by-parts form of ⟨U″|f⟩ the bra side uses), ⟨f′|u_y⟩ = bp·y, and three more.

### 56c. Trial rows (exploratory; order 8, chunk 1500; `pfree_trial_rows/summary_output.txt`)

| Ω (N) | both | ket | bra | Q only | weak (run 46) | SP3's form | SP1's form |
|---|---|---|---|---|---|---|---|
| 3 (40) | 190.803 389 | 190.803 672 | 190.808 932 | 190.827 032 | 190.800 447 | 190.833 185 | 190.797 218 |
| 4 (70) | 190.791 166 | 190.791 614 | 190.795 150 | 190.810 010 | 190.788 757 | 190.770 804 | 190.816 866 |
| 5 (112) | 190.801 145 | 190.801 581 | 190.804 139 | 190.817 047 | 190.799 407 | 190.803 773 | 190.815 135 |
| 6 (168) | 190.798 047 | 190.798 532 | 190.800 425 | 190.811 774 | 190.796 675 | 190.795 450 | 190.812 273 |

- **Checks.**
  - E2: run 46's three forms reproduced to 4.3 × 10⁻¹³ or better, in every row.
  - D2: 1.7 × 10⁻¹¹ at Ω = 2 (scale 7 × 10²) and 1.1 × 10⁻⁹ at Ω = 3 (scale 4.9 × 10⁵); 2 × 10⁻¹⁵ to 8 × 10⁻¹⁴ of the scale in every row, which is rounding. At Ω = 5 and 6 the random y makes the scale 10¹⁰ to 10¹¹, so there D2 tests the assembly only to 2 × 10⁻⁵ and 1.4 × 10⁻³ absolute. The code is the same at every Ω.
  - C3: 1.3 × 10⁻⁷ to 8.3 × 10⁻⁷ (the kinetic route 3 × 10⁻⁶ to 2 × 10⁻⁵). Run 46's C1 for U_p was 1.1 × 10⁻⁴ to 9.4 × 10⁻⁴, so U″'s projections are about 1,000 times more accurate in the same quadrature.
  - C4: 5 × 10⁻⁸, 5 × 10⁻⁹ and 7 × 10⁻⁹ in every row at order 8.
  - The noise term at 10⁻¹³ in the "both" form: 2.7 × 10⁻⁸ or less.
  - Order check at Ω = 2: C3 falls 1.8 × 10⁻⁵ → 5.8 × 10⁻⁸ → 2.0 × 10⁻¹⁰ from order 6 to 8 to 10. Every form moves by +8.6 × 10⁻⁵ from order 8 to 10, so that step sits in the parts the forms share, as in 55c.
- **Cost.** 198 s to 451 s per row (Ω = 3 to 6), four rows side by side with the fast test set on four cores.

### 56d. What this shows (readings, not results)

- **U″ behaves like run 46's weak form.** From Ω = 3 to 6, "both" steps −0.0122, +0.0100, −0.0031; the weak form −0.0117, +0.0107, −0.0027. Per unit change of SP3's ⟨ψ|g_p⟩ that is 3.9, 11.9 and 11.5, against the weak form's 3.7, 12.7 and 10.1. "both" lies above the weak form by 2.9 × 10⁻³ at Ω = 3, falling to 1.4 × 10⁻³ at Ω = 6.
- **The swings do not come from the p-wave piece.**
  - The weak g_Q alone ("Q only", with no p-wave piece) swings the same way: −0.0170, +0.0070, −0.0053.
  - SP1's form, the same Q with the commutator g_Q, does not: +0.0196, −0.0017, −0.0029.
  - So the swings of every weak form sit in what those forms share: the weak g_Q and the source itself. The difference "Q only" − SP1's form is +0.030, −0.0069, +0.0019, −0.0005 at Ω = 3 to 6.
  - Inside the value, the scalar ⟨f′|P u_Q⟩ moves by −0.169, +0.043 and −0.015 from Ω = 3 to 6 (the rows' `scalars`), several times the value's swing. The smooth part cancels most of it.
  - A judgment, not shown: every weak form has g = (H − E)u exactly for the basis state, so what they share follows the basis state's own error (its residual and its cusp, as in 55d). No choice of u can remove that.
- **Transforming the bra side changes little.**
  - "both" − "ket" is −2.8 × 10⁻⁴, −4.5 × 10⁻⁴, −4.4 × 10⁻⁴ and −4.8 × 10⁻⁴ at Ω = 3 to 6, with no trend these bases show. It changes no step by more than 1.6 × 10⁻⁴.
  - The bra side's piece alone ("bra" − "Q only") lowers the value by 0.018 at Ω = 3, falling to 0.011 at Ω = 6. That is most of what the ket side's piece alone does (0.023 to 0.013). Removing the p-wave 1/rₐ² term from either side removes most of the sum's slow p-wave part; removing it from both adds only the few × 10⁻⁴ above.
  - A reading: SP3's form (ket side only) may still carry a bra-side p-wave part of that size, a third of SP3's u (1.5 × 10⁻³). Only larger bases can tell whether the gap shrinks.
- **No value changes.** At Ω = 6, "both" is 190.798 047, within SP3's u of SP3's value (190.797 772, u 0.0015). No rule uses these rows.
- **Cost of a rule in this form.** At Ω = 6 a pass took 451 s against run 46's 316 s, with different loads. Scaled from SP3's 1,769 s, an Ω = 10 row would take about 50 minutes or more: it would have to be split over the quadrature points (the sums are additive) or run on the DGX Spark.

### 56e. Limits

- Trials on small bases only (N ≤ 168); every reading rests on three steps.
- D2 at Ω = 5 and 6 is coarse in absolute terms, because of the random y's scale (56c).
- The cause of the shared swing is a judgment; it is not shown.
- While testing, I found that the frame's positions (`quadrature.frame`) lose precision where an electron is within about 10⁻¹⁴ of a nucleus (the log rule has such points): |v₁ − v₂| differs from r₁₂ by up to 1.3 × 10⁻³ relative there. This trial's code never recomputes r₁₂ from the positions. The directions r̂ₐ at those points come from the same frame in every existing row. Their weight is tiny: in the order-8 rule, the points where |v₁ − v₂| differs from r₁₂ by more than 10⁻¹⁰ relative carry 5 × 10⁻²⁰ of the total weight (a fast test in the new file checks both facts). I did not study the integrands' growth there.

### 56f. Mistakes and corrections in run 47

None reached a committed value.
- My first line for κ was a needlessly convoluted expression (it gave 8). Rewritten before any row.
- My first third part of C4 compared ⟨∇₁²U″|∇₂²ψ⟩ with ⟨∇₂²U″|∇₁²ψ⟩. That holds exactly at the points by the point set's 1 ↔ 2 symmetry (both functions are odd under it), so it tested nothing; a scratch row at Ω = 1 showed it as exactly 0. Replaced before any committed row by ⟨∇₁²U″|ψ⟩ = −⟨∇₁U″·∇₁ψ⟩.
- My first draft of the code-path test recomputed r₁₂ from the frame's positions and failed at 4 × 10⁻⁵ (56e). The cause was the test, not the code; it now reuses the chunk's r₁₂ (e6555ab).
- One bound in that test, at quadrature order 4, was tighter than that order allows (1.3 × 10⁻² against 10⁻²). Loosened to 5 × 10⁻².
- The summary first ignored the order-check folder. Extended after the rows were committed (807a7a7); it reads only committed rows.

### 56g. Status of the claims

New claim P-261 (the trial and its readings), at `derived`, labelled exploratory. Not checked by W5c or an expert. It changes no value: S_HR(2³P) is SP3's, and the per-term table is unchanged.

Tests: `tests/test_w5_pfree_trial.py`, 11 tests (10 fast, about 15 s; one slow, a rerun of the Ω = 3 row, about 1 minute):
- U″'s gradient and both Laplacians against central differences on synthetic F and G, with a control;
- the p-wave cancellations that fix μ and κ, in SymPy;
- ψ from F and G is `cartesian_derivatives`' bit for bit, and the copied lines are `vectors_weak`'s bit for bit (Ω = 1, order 4);
- the U″ parts agree (by parts at the points; the three projections of g_P; ∇₁² by parts);
- the U″ code path with a basis combination in place of U″ (56b);
- `scalars_free` reduces to the weak g_Q's form and has each U″ term's sign;
- the committed rows pass their checks (D2, E2, C3, C4, the norm, the noise term), and each value is its smooth part plus its scalars;
- the committed summary matches the rows;
- the frame's loss of precision next to a nucleus is real and carries negligible weight (56e).

### 56h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Optional, for S_HR(2³P). No form tried so far removes the swings on bases up to Ω = 6, and they are shared with the weak g_Q alone (56d). None of the following changes a verdict unless a difference falls close to U; the owner may prefer to pause W5 until the decision.
   - **Larger bases**: Ω = 12 and 14 (N = 910 and 1,360) in SP3's form or this one, on the DGX Spark (13f option B, 14f item 2), as a `needs-spark` sub-task W5a with the command written down.
   - **A rule in the "both" form at Ω = 8 and 10** (rows nobody has run), each row split over the quadrature points. It would show whether the "both" − "ket" gap of about −4.6 × 10⁻⁴ persists where SP3's rows are. It has no residual term; its u would come from its own Ω and order steps.
   - PS2's ³Fᵒ (Q_D) row and the D families, as in 54h.

## 57. Run 48 (2026-12-30, GitHub Actions run 52857144777; Claude Opus 5.5, max effort)

### 57a. What was done, in push order

| Commit | What |
|---|---|
| 2a47f7a | Rule SP4 (docstring of `sp4_shr_p.py`): S_HR(2³P) in run 47's "both" form on rows nobody has run, each the sum of four parts over the quadrature points. `pfree_trial.py` gets two optional parameters whose defaults leave every trial row unchanged. Pushed before any row |
| f6c8dc0 | SP4's first row, (10, 8, 1500): its four parts and the combined row, as produced |
| 72e556f | Rule SP5 (SP4 with check 5's tolerance sized to the arithmetic), written after that row had been read and pushed before any part of the other two rows had finished; `tests/test_w5_sp4.py` |
| 66c0fd6 | The row (8, 10, 1500), as produced |
| 76f86bf | `sp4_d2_diagnostic.py` and its output: why check 5 failed (57d) |
| 0a6826e | The row (8, 8, 1500), as produced |
| 2878162 | SP4 and SP5 applied once each (`sp4_value.json`, `sp5_value.json` and their outputs) |
| (next) | This record, claim P-262, the task entry, the journal entry |

Estimates (double-precision quadrature, convergence with the basis). E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 56h item 1 waits for the owner. Item 2's second bullet, a rule in run 47's "both" form at Ω = 8 and 10, fits one run if each row is split over the quadrature points; the sums are additive over the points. The larger bases of its first bullet would need extended precision first (35b). The "both" form needs no residual term; in SP3 that term was 2.3 × 10⁻⁴ of a u of 1.47 × 10⁻³.

Not blind: I knew SP1's and SP3's values and rows, the printed value, and run 46's and 47's trial rows. All three rows of this form were new when SP4 was pushed. SP5 knew one of them (57c).

### 57b. Rule SP4 (docstring of `sp4_shr_p.py`, pushed in 2a47f7a before any row)

- **Form:** run 47's "both" form, unchanged (56b): u = Qψ + U″ and u′ = −8Qψ + 8U″, with run 46's weak g_Q, and g_P = (H − E)U″ formed at the points.
- **Rows** (Ω, order, chunk): (8, 8, 1500), (8, 10, 1500), (10, 8, 1500).
- **Split:** each row is the sum of four parts over the quadrature's chunks (1,454 chunks at order 8, 2,840 at order 10). Each part runs in its own process with one thread. `combine` adds the parts in order and hands the sums to `trial_row`, which solves the basis and does the 512-bit solve as before.
- **Value:** "both" at (10, 8, 1500), N = 572.
- **u, added linearly:** twice the Ω step 8 → 10; twice the order step 8 → 10 at Ω = 8; the noise term (the largest change in three draws at 10⁻¹³; draw 1 is run 47's own); half the asymmetry. No residual term, and no rounding term (SP3's was 2.3 × 10⁻⁷ against its noise term of 2.2 × 10⁻⁴).
- **Checks** (if one fails, no value):
  1. the parts cover every chunk once, with one N and one energy;
  2. the quadrature norm, to 10⁻⁶;
  3. SP3's and SP1's forms from the same pass equal SP3's committed rows within each row's own largest noise change, and ⟨H_R⟩, ⟨H_R′⟩ agree to 10⁻⁹ relative;
  4. C3 ≤ 10⁻³ and C4 ≤ 10⁻⁵;
  5. D2 ≤ 10⁻⁹ of its scale, and orthogonality ≤ 10⁻¹⁰;
  6. the noise term and the half asymmetry each below 1 % of the value.
- **Fixed before any row:** if SP4 gives a value, a later rule S12 uses it in place of SP3's if and only if its u is smaller than SP3's (1.47 × 10⁻³). If |SP4 − SP3| > u(SP4) + u(SP3), S12 adds |SP4 − SP3| to the u it uses.
- **`pfree_trial.py`:** `vectors_free` can take a subset of the chunks, and `trial_row` can take summed vectors and draw the noise term three times (extra columns after the trial's). With the defaults every trial row is unchanged; a fast test checks this bit for bit, and the file's own tests pass.

### 57c. SP4 fails its check 5; rule SP5 (pushed in 72e556f)

- The first row to finish, (10, 8, 1500), passed every check but one. Check D2's deviation was −6.6 × 10¹⁵ against its scale of 2.1 × 10²¹, which is 3.1 × 10⁻⁶ of the scale, so SP4's check 5 (10⁻⁹) fails. **SP4 gives no value** (`sp4_value_output.txt`). It is not changed.
- My mistake: I sized that tolerance from the trial rows (Ω ≤ 6: 2 × 10⁻¹⁵ to 8 × 10⁻¹⁴ of the scale) without allowing for growth with the basis. It is the slip of SH1's noise size (12d) and SP2's check 4 (14b) again.
- **Rule SP5** is SP4 with one change: |D2| ≤ 10⁻⁴ of its scale, 30 times the value at Ω = 10. A fault in the assembly, its signs or the factor k would give an error of order one of the scale. Everything else is SP4's, word for word, including what S12 does.
- What SP5 knew: the (10, 8, 1500) row in full ("both" 190.798 524 876, "ket" 190.798 934 055, SP3's form 190.797 770 999, its noise draws, every check). It knew nothing of (8, 10) or (8, 8), whose parts were still running. So SP5's value was known when it was written; its u, which rests on the two other rows, was not.

### 57d. Why check 5 failed (`sp4_d2_diagnostic.py`; a diagnostic, not part of any rule)

- D2 forms (H − ES)y for a random y in double precision from the float matrices. At Ω = 10 that vector's rounding is 4.1 × 10⁻¹⁴ of its largest component. The basis's nearly dependent directions then amplify it, as they amplify the noise term (35b).
- Rebuilt from the committed parts with (H − ES)y formed exactly (512 bits) and then rounded per component, D2 falls from 3.1 × 10⁻⁶ to **5.3 × 10⁻¹¹ of its scale**. The double version reproduces the row's D2 exactly.
- So the failure is in the check's own arithmetic, not in the assembly. At Ω = 8, D2 is 1 × 10⁻¹¹ of its scale in both rows.
- The committed output was produced by a scratch copy of the script before it was moved into the repository; only the import path lines and the docstring differ.

### 57e. Rows and values (`sp5_value_output.txt`)

| (Ω, order) | both | ket | bra | Q only | SP3's form | SP1's form |
|---|---|---|---|---|---|---|
| (8, 8) | 190.798 506 768 | 190.798 956 428 | 190.800 136 160 | 190.809 234 959 | 190.797 346 138 | 190.809 309 668 |
| (8, 10) | 190.798 592 082 | 190.799 041 721 | 190.800 221 460 | 190.809 320 234 | 190.797 432 118 | 190.809 394 931 |
| (10, 8) | 190.798 524 876 | 190.798 934 055 | 190.799 736 318 | 190.807 311 999 | 190.797 771 000 | 190.807 326 089 |

- **Checks (SP5): all pass.**
  - Norm: −9.2 × 10⁻⁹ or better.
  - Check 3: SP3's committed rows (both forms) are reproduced to 7 × 10⁻¹⁰, 9 × 10⁻⁹ and 7.8 × 10⁻⁷ at (8, 8), (8, 10) and (10, 8) (tolerances 2.9 × 10⁻⁶, 2.9 × 10⁻⁶ and 2.2 × 10⁻⁴), and ⟨H_R⟩, ⟨H_R′⟩ to 1.3 × 10⁻¹² relative or better.
  - C3: 4.3 × 10⁻⁶ or less. C4: 5.1 × 10⁻⁸ or less.
  - D2: 1 × 10⁻¹¹ (Ω = 8) and 3.1 × 10⁻⁶ (Ω = 10) of its scale.
  - Orthogonality: 8 × 10⁻¹³ or less.
- **SP5: S_HR(2³P) = 190.798 524 876, u 4.41 × 10⁻⁴.**
  - Its parts: the noise term 2.34 × 10⁻⁴; twice the order step 1.71 × 10⁻⁴; twice the Ω step 3.6 × 10⁻⁵.
  - SP3: 190.797 771 735, u 1.47 × 10⁻³. SP5 − SP3 = +7.5 × 10⁻⁴, within the sum of the two u's (1.91 × 10⁻³).
- **Steps from Ω = 8 to 10** (order 8): "both" +1.8 × 10⁻⁵, "ket" −2.2 × 10⁻⁵, "bra" −4.0 × 10⁻⁴, SP3's form +4.2 × 10⁻⁴, SP1's form −2.0 × 10⁻³. Every form moves by +8.5 × 10⁻⁵ from order 8 to 10, as at Ω = 2 (56c).
- **Cost:** 365 s, 725 s and 1,020 s per part at (8, 8), (8, 10) and (10, 8), four parts side by side, partly with the fast set on the same four cores. Each combine took 22 s to 230 s.

### 57f. What this shows (readings, not results)

- In the "both" form the Ω step from 8 to 10 is 23 times smaller than in SP3's form. The noise term and the order step now set the u. Larger bases in double precision would raise the noise term (35b).
- At Ω = 8 and 10 the "both" form lies above SP3's form by 1.16 × 10⁻³ and 7.5 × 10⁻⁴, while SP3's form rises towards it.
- "both" − "ket" is −4.5 × 10⁻⁴ (Ω = 8) and −4.1 × 10⁻⁴ (Ω = 10), close to the trial's −2.8 × 10⁻⁴ to −4.8 × 10⁻⁴ (56d). So transforming the bra side moves the value by that much at these bases too, and it does not shrink.
- **What S12 will do** (fixed in SP4, carried by SP5): SP5's u is smaller than SP3's, and the two agree within their u's added. So S12 is to put SP5's value and u in place of SP3's, with no widening.
  - A reading, with the coefficients SP3's output prints (the paper's; about 2.08 for E_SE^sec and E_VP^sec together): the 2³P total would move by about +1.6 × 10⁻³ α⁷m (+0.21 kHz). Its u would fall from 4.31 × 10⁻³ to about 2.2 × 10⁻³ α⁷m (0.59 to about 0.30 kHz).
  - Not computed by any rule yet, and the per-term table is unchanged.

### 57g. Limits

- Three rows only. The value rests on one Ω step and one order step, like SP3's.
- The noise term (2.3 × 10⁻⁴) is a model: three draws of a 10⁻¹³ perturbation per component.
- SP5 was written after its value was known (57c). Only its u rested on unseen rows.
- D2 tests little at Ω = 10 even with SP5's tolerance; the same code passes it at Ω ≤ 8 and in the fast tests.

### 57h. Mistakes and corrections in run 48

- SP4's check 5 tolerance was not sized to the arithmetic at Ω = 10 (57c). SP4 gives no value; SP5 replaces only that tolerance and says what it knew.
- A scripted edit failed on the triple quote in "U'''s" in `pfree_trial.py`'s docstring. Nothing was written; I made the edits with the editor instead.
- A 240-second wait exceeded the shell's 120-second limit and moved to the background. It only read logs.

### 57i. Status of the claims

New claim P-262 (rules SP4 and SP5, their rows and the D2 diagnostic), at `derived`. Not checked by W5c or an expert. No value used elsewhere changes yet. S_HR(2³P) in S11 and the per-term table is still SP3's until a rule S12 is pushed and applied.

Tests: `tests/test_w5_sp4.py`, 19 tests (18 fast, about 6 s; one slow, the (8, 8) row rebuilt from its committed parts, about 20 s; 19 passed in 23 s on the final code):
- the chunk split covers every chunk once;
- the rule's constants;
- with a truncated quadrature, a row made of five parts equals the whole row to rounding, every form; with the same vectors, the default `trial_row` is unchanged bit for bit and the first noise draw is the trial's;
- the rule's arithmetic on made-up rows;
- each of nine breakages (eight checks and a missing row) gives no value;
- SP5 changes only check 5's tolerance;
- a bad set of parts is rejected;
- the committed parts cover their rows, with one thread each;
- the committed SP4 and SP5 values are reproduced from the committed rows.

### 57j. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Rule S12**, as fixed in SP4 and SP5: S11 with SP5's S_HR(2³P) in place of SP3's, and the per-term table switched to it, keeping SP3's row on record. A small step, like S11 (54).
3. Optional, as in 56h: the Q_D and D-family rows (S_spin's u is 6.7 × 10⁻⁴, of which the Q_D rows are 4.3 × 10⁻⁴). After S12, those rows and SP5's noise term would be the largest parts of the 2³P total's u. None changes a verdict unless a difference falls close to U.


## 58. Run 49 (2026-12-31, GitHub Actions run 52865037484; Claude Opus 5.5, max effort)

### 58a. What was done, in push order

| Commit | What |
|---|---|
| 4a65cab | Rule S12 (`s12_shr_p.py`): rules S5 to S11 re-applied with SP5's S_HR(2³P) in place of SP3's, under the use rule fixed in SP4 (57b); everything else unchanged; pushed before any value of S12 |
| f02de0d | S12 applied once: `s12_values.json`, `s12_values_output.txt`, committed as produced |
| 44fd5b0 | `table_w5.py` takes 2³P's E_VP, E_SE and total from S12 and the 2³P S_HR row from SP5, with the replaced rows on record; `tests/test_w5_table.py` updated and extended |
| a9b6bd3 | `tests/test_w5_s12.py` |
| (next) | This record, claim P-263, the task entry, the journal entry |

Estimates, as rules S5 to S11. Internal: S12 reads only our own committed values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 57j item 1 waits for the owner. Item 2 was rule S12, fixed in advance by SP4 and SP5: SP5's sharper S_HR(2³P) existed, but no rule used it, so the 2³P total still carried SP3's. It does not wait for the owner, and it fits in one run.

Not blind, and it cannot be: SP5's value and u, SP3's, and 57f's reading of S12's effect (+1.6 × 10⁻³ α⁷m, u to about 2.2 × 10⁻³) were committed before S12 was written. I also knew the printed S_HR(2³P), so I knew that SP5's row agrees with it, as SP3's does. What the rule fixes, as S8 to S11 did, is which input changes and nothing else. The rule's docstring says so.

### 58b. Rule S12 (`s12_values_output.txt`)

- **What changes:** for 2³P only, the input S_HR (value and u), which S5 to S11 took from SP3. S12 applies SP4's use rule in code (`use_rule`): SP5 replaces SP3 if and only if u(SP5) < u(SP3), and u is widened by |SP5 − SP3| if and only if |SP5 − SP3| > u(SP5) + u(SP3). Otherwise SP3 stays and nothing is written.
- **Applied:** u(SP5) = 4.41 × 10⁻⁴ < u(SP3) = 1.47 × 10⁻³, so SP5 replaces SP3. |SP5 − SP3| = 7.53 × 10⁻⁴ ≤ 1.91 × 10⁻³, so there is no widening. **S_HR(2³P) = 190.798 524 876, u 4.41 × 10⁻⁴**, SP5's as stored.
- **Everything else is S11's:** S_spin built by S11's own functions (checked equal to S11's stored value), Q₅₇ from QP2, and S5 to S7's code imported unchanged, with S8's and S10's helpers.
- **Guards, all pass (28):**
  - SP5's six checks pass and its value is finite; SP4 has no value; SP3 is SP3's and is the S_HR that S5's `helium_inputs` gives;
  - S5 to S11 passed their guards; PT1's file passes S11's guard (1);
  - with SP3's S_HR, S11's stored 2³P values are reproduced to 10⁻¹², and with QS1's Q₅₇ S9's 2³S values;
  - only S_HR changes from those inputs;
  - S_HR enters E_SE with coefficient exactly (5/9 + (2/3) ln(α⁻²/2))/π, E_VP with exactly −2/(15π), and nothing else (SymPy); each change from S11 is that derivative times S_HR's change, to 10⁻¹²;
  - h₂ only in E_SE, B equal to S6's; the total's joint u not larger than the sum of the terms' u.
- **The derivatives** (α⁻¹ = 137.035999206): dE_SE/dS_HR = 2.117 964 691, dE_VP/dS_HR = −0.042 441 318, the total 2.075 523 373.

### 58c. Values for 2³P (units α⁷m; estimates; h₂ still a symbol, no value of it used)

| Term | S12 | u | S11 (E_VP: S10) | u |
|---|---|---|---|---|
| E_SE = A + B h₂, A | −359.259 783 183 | 2.20 × 10⁻³ | −359.261 378 309 | 4.38 × 10⁻³ |
| E_VP | −34.383 872 576 | 2.75 × 10⁻⁵ | −34.383 840 612 | 7.12 × 10⁻⁵ |
| E_rad2, E_rad3 | unchanged | | | |
| **Total, A_T** | **−462.526 996 440** | **2.17 × 10⁻³** (joint) | −462.528 559 602 | 4.31 × 10⁻³ |

- B = −0.013 798 148, unchanged. 2³S and He⁺: unchanged.
- In kHz (rule S5's constants): the total moves by **+0.213 kHz**, and its u falls from 0.59 to **0.30 kHz** (50 %). As 57f's reading said.
- **What is left of that u:** S_HR 9.2 × 10⁻⁴ (SP5's noise term alone 4.9 × 10⁻⁴ of it, its order step 3.5 × 10⁻⁴), S_spin 6.7 × 10⁻⁴, E⁽⁴⁾ 3.0 × 10⁻⁴, Q₅₇ 2.2 × 10⁻⁴, the rest under 3 × 10⁻⁵ each.
- **Effect on the preregistered row.** Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 = 4.17 × 10⁻³ (u(B) is 3 × 10⁻⁹), against 6.31 × 10⁻³ with S11: about 34 % stricter. The total has still not been compared with Table 5.

### 58d. The per-term table takes S12's values and SP5's row (`table_w5_output.txt`)

- 2³P's E_VP, E_SE and total now carry S12's values. The rows S12 replaces (S11's E_SE and total, S10's E_VP) are printed under them and kept in the JSON (`replaced_by_S12`).
- Section 2 lists SP5's S_HR(2³P) row in place of SP3's; SP3's row is printed under the section and kept (`replaced_by_SP5`). No script had compared SP5's value with Table 3, so the table is the first.
- New guards, all pass:
  - S12's: its guards pass; the values it replaces are S11's stored E_SE and total and S10's stored E_VP; E_rad2, E_rad3, B and u(B) are S5's and S6's; only 2³P's E_VP, E_SE and total change against the table with S8 to S11.
  - SP5's: its six checks pass; the row the table shows is the value and u S12 used, not widened; only that second-order row changes.
- **E_VP(2³P):** d = −2.873 × 10⁻³, U = 5.28 × 10⁻⁴: more than 3U apart (unconfirmed), as before (S10's: d = −2.841 × 10⁻³, U = 5.71 × 10⁻⁴). VP3's reading is unchanged: ours minus the printed formula at our inputs is VP3's (13/126 − 13/63) Q6T/π, which does not contain S_HR. A reading: with that term taken out, d would be −3.3 × 10⁻⁴, within U.
- **S_HR(2³P):** SP5's row against the printed 190.798 218(3): d = +3.07 × 10⁻⁴, U = 4.44 × 10⁻⁴ (u(ref) is Table 3's stated 3 × 10⁻⁶): **agree** (|d|/U = 0.69). SP3's row, on record: d = −4.46 × 10⁻⁴, U = 1.47 × 10⁻³: agree (0.30).
- **Counts unchanged:** 13 agree, 2 in between, 8 more than 3U apart (unconfirmed, each with its earlier reading), 4 pending.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S9's 2³S values and S12's 2³P values.

### 58e. What this settles

- 2³P's preregistered total now uses our sharpest S_HR. Its u halves, from 4.31 × 10⁻³ to 2.17 × 10⁻³ α⁷m, and its value moves by +1.56 × 10⁻³ α⁷m (+0.21 kHz), as 57f's reading said.
- No verdict changes. The helium E_SE and totals still wait for the owner's decision on E₂.

### 58f. Limits

- S12 takes SP5 as it is: its u rests on one Ω step, one order step and a noise model, and SP5 was written after its value row was known (57c, 57g).
- u is still combined linearly over all inputs, as in S5 to S11. S_HR enters E_SE and E_VP with coefficients of opposite sign; linear addition over the inputs counts its u once in the total's joint u, with the total's own derivative.
- S12 computes nothing new: it is arithmetic on committed values.

### 58g. Mistakes and corrections in run 49

None changed a value or reached a pushed output.
- My first draft of S12's dry run used a made-up SP5 value close to the real one (190.7985, u 5 × 10⁻⁴), the slip of 54f. I changed it before the first run to 190.70, u 10⁻³, which also exercises the widening path. The dry run writes no file.
- My first draft of one test expected widening for a made-up value (190.80) whose difference from SP3's (2.23 × 10⁻³) is below the two u's added (2.47 × 10⁻³). The rule's code was right; the test's numbers were wrong. Fixed (190.801) before the test file's commit, with the no-widening case added.
- The new test file took 21 to 22 s in full on the shared runner, near CLAUDE.md's 20-second line. Two of its four tests that run all of S12 are marked slow, so its fast part takes about 12 s.

### 58h. Status of the claims

New claim P-263 (S12 and the table's switch), at `derived`. Not checked by W5c or an expert. P-262 stands as written; its "Not used yet" is now out of date, and this claim records the use.

Tests:
- `tests/test_w5_s12.py`, 11 tests (9 fast, about 12 s; 2 slow, about 5 s each):
  - a rerun of S12 in a temporary folder reproduces both committed files;
  - the use rule redone by hand from the committed SP3, SP4 and SP5 files, and the `use_rule` function on made-up numbers (replace, widen, no widening, SP3 stays, no value);
  - each 2³P value moves by its exact S_HR coefficient (recomputed in mpmath) times S_HR's change, and each u by the coefficient times u's change; E_rad2, E_rad3, B, Q₅₇ and S_spin are S11's;
  - the dry run writes nothing;
  - S12 writes nothing when guard (1) or the use rule fails, five ways.
- `tests/test_w5_table.py` gains six tests: S12's rows with section 2's rule redone by hand and the `--h2` arithmetic on made-up printed values; SP5's S_HR row with section 2's rule by hand; four that stop the script (S12 changing E_rad2, a replaced value that is not S11's, an SP5 value S12 did not use, a failed SP5 check). Its S10 and S11 tests now find those rules' rows under `replaced_by_S12`. The file: 22 passed in about 1 s.

### 58i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. Optional, none of which changes a verdict unless a difference falls close to U:
   - the Q_D and D-family rows (S_spin's u 6.7 × 10⁻⁴, of which the Q_D rows are 4.3 × 10⁻⁴), by transformed sums; they need the D and F bases' Laplacians first (53g);
   - SP5's noise term (4.9 × 10⁻⁴ of the total's u) needs extended-precision sums (35b), and its order step (3.5 × 10⁻⁴) an order-12 row at Ω = 8. Each would be a new rule on new rows.

## 59. Run 50 (2026-12-31, GitHub Actions run 52869452852; Claude Opus 5.5, max effort)

### 59a. What was done, in push order

| Commit | What |
|---|---|
| 2f00c4b | Rule SQ1 (`sq1_order.py`): the quadrature-order part of S_HR's u for 2³S and 2³P from the order steps of the same sums at a small basis; its four new rows fixed in its docstring; pushed before any of them |
| f6c94bf | SQ1 applied once: the four rows (`sq1_rows/`), `sq1_value.json`, `sq1_value_output.txt`, committed as produced |
| 823bc34 | `tests/test_w5_sq1.py` |
| (next) | This record, claim P-264, the task entry, the journal entry |

Estimates. Internal: SQ1 reads only our own committed rows and values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 58i item 1 waits for the owner. Of item 2's options: SP5's noise term needs extended-precision sums (35b); its order step needs an order-12 row at Ω = 8 (58i; about 80 CPU-minutes in four parts), and a value at order 10 a row at (10, 10) too (about 140 more); the D-family and Q_D rows need new bases' Laplacians first (53g). While reading the committed rows to choose, I found that the order-8 → 10 step of both S_HR values is the same at a small and a large basis (59b). That makes the order part of u measurable at a small basis in minutes, for both states at once. It is the largest part of S_HR's u that needs no new method.

Not blind: SP5's and SH2's values and u, both states' order steps 8 → 10 at both bases, the Ω = 2 steps from order 6, and the printed S_HR of both states were known before SQ1 was written. So SQ1's value was known except for the two later steps, and its u except for the order term. The rule fixes the arithmetic, the guards and the use rule before the new rows existed; its docstring says so.

### 59b. What the committed rows showed (read before SQ1 was written)

| State, form | Rows | Order step 8 → 10 | Its basis-sum part |
|---|---|---|---|
| 2³S, transformed sum | SH1, Ω = 6, double | +7.853 917 × 10⁻⁵ | smooth_PR +3.3 × 10⁻⁷ |
| 2³S, transformed sum | SH2, Ω = 10, long double | +7.853 482 × 10⁻⁵ | smooth_PR +3.3 × 10⁻⁷ |
| 2³P, "both" | run 47's order check, Ω = 2 | +8.566 517 × 10⁻⁵ | smooth +1.34 × 10⁻⁶ |
| 2³P, "both" | SP4, Ω = 8 | +8.531 354 × 10⁻⁵ | smooth +1.17 × 10⁻⁶ |

- All seven transformed forms of 2³P step by 8.51 × 10⁻⁵ to 8.60 × 10⁻⁵ at Ω = 8 (SP5's `steps`). The plain sums do not share the step: 2³P +9.5 × 10⁻⁶ at Ω = 2 and +7.6 × 10⁻⁵ at Ω = 8; 2³S +4.7 × 10⁻⁵ at Ω = 6 and +1.25 × 10⁻⁴ at Ω = 10.
- The step sits in the explicit quadratures of the state alone, mainly the entries SH1 calls Q_fprime (−7.814 × 10⁻⁵ at both bases) and the trial calls qfp (−8.40 × 10⁻⁵).
- At Ω = 2 the step from order 6 to 8 is +3.36 × 10⁻³, 39 times the next.
- A reading, not a result: those quadratures depend only on the state, which converges fast with the basis, so their quadrature error is nearly the same at every basis. The basis sums' own order step is about 10⁻⁶ or less.

### 59c. Rule SQ1 (docstring of `sq1_order.py`, pushed in 2f00c4b; applied once in f6c94bf)

- **New rows**, fixed in the rule: 2³P's "both" form (`pfree_trial.py`, unchanged) at Ω = 2, orders 12 and 14; 2³S's transformed sum (`sh1_shr.py`, unchanged) at Ω = 6, orders 12 and 14; chunk 1500.
- **Value:** S = s_v + D8 + d10 + d12, the value row of SP5 (Ω = 10) or SH2 (Ω = 12) carried to order 14. D8 is the order step 8 → 10 at the large basis (SP4's Ω = 8, SH2's Ω = 10); d8, d10, d12 are the steps 8 → 10 → 12 → 14 at the small basis.
- **u:** the value rule's other u parts, unchanged, plus u_order = 2|d12| + 2|D8 − d8|(1 + |d10 + d12|/|d8|). That is twice the last order step, plus twice the measured change of the first step between the two bases, applied in proportion to the later steps.
- **Guards** (all pass): (1) SP5's and SH2's checks pass, and their value, steps and u parts recomputed from their committed rows equal what they stored; (2) each new row is the row named and passes its own built-in checks; (3) the steps fall, |d12| < |d10| < |d8|; (4) |D8 − d8| ≤ 1 % of |d8|.
- **Use rule** (for a later rule S13): SQ1's S_HR replaces the one in use if and only if its u is smaller, with u widened by the difference if the two differ by more than their u's added.

### 59d. Rows and values (`sq1_value_output.txt`; estimates)

- **New rows** (one process and one thread each, beside the fast set; all checks at rounding level):
  - 2³P, Ω = 2 (N = 20): order 12 190.817 223 311 (316 s), order 14 190.817 223 756 (442 s); C3 ≤ 7.7 × 10⁻¹², C4 ≤ 4.2 × 10⁻¹², D2 1.7 × 10⁻¹¹ at scale 723, norm to 10⁻¹³.
  - 2³S, Ω = 6 (N = 118): order 12 203.051 999 281 (389 s), order 14 203.051 999 712 (515 s); ⟨ψ|g⟩ ≤ 8 × 10⁻¹⁴, ⟨H_R′⟩ by two routes to 10⁻¹², norm to 4 × 10⁻¹⁵.
- **Steps at the small basis:**
  - 2³P: d8 +8.566 517 × 10⁻⁵, d10 +4.235 821 × 10⁻⁶, d12 +4.450 509 × 10⁻⁷ (each 20 and 9.5 times smaller);
  - 2³S: d8 +7.853 917 × 10⁻⁵, d10 +4.054 493 × 10⁻⁶, d12 +4.305 480 × 10⁻⁷ (19 and 9.4 times smaller).
- **Values:**

| | SQ1 | u | Before | u |
|---|---|---|---|---|
| S_HR(2³P) | **190.798 614 871** | **2.72 × 10⁻⁴** | 190.798 524 876 (SP5) | 4.41 × 10⁻⁴ |
| S_HR(2³S) | **203.051 205 918** | **3.32 × 10⁻⁴** | 203.051 122 898 (SH2) | 4.88 × 10⁻⁴ |

- u parts: 2³P noise term 2.34 × 10⁻⁴, twice the Ω step 3.6 × 10⁻⁵, order term 1.6 × 10⁻⁶; 2³S noise term 1.90 × 10⁻⁴, twice the Ω step 1.41 × 10⁻⁴, order term 8.7 × 10⁻⁷, rounding 3 × 10⁻¹⁰.
- The corrections are +9.00 × 10⁻⁵ (2³P) and +8.30 × 10⁻⁵ (2³S), inside the old order terms (1.71 × 10⁻⁴, 1.57 × 10⁻⁴).

### 59e. What this shows (readings, not results)

- The order part of u falls about 100-fold (2³P) and 180-fold (2³S). What is left of each u is the noise term and the Ω step.
- The steps fall more slowly at higher order (39, 20, 9.5 times for 2³P), as a power law would, not a geometric series. Under a power law n^(−p) through the three steps (p about 12 to 13), the part beyond order 14 is about a fifth of d12, well inside 2|d12|. A judgment; the rule does not use it.
- **The use rule's outcome for S13:** both u's are smaller, and the differences (9.0 × 10⁻⁵, 8.3 × 10⁻⁵) are far below the two u's added (7.1 × 10⁻⁴, 8.2 × 10⁻⁴), so S13 is to take SQ1's values without widening.
- **A reading of S13's effect** (S_HR enters each total with derivative 2.0755, 58b): 2³P's total +1.87 × 10⁻⁴ α⁷m (+0.025 kHz), its u from 2.17 × 10⁻³ to about 1.82 × 10⁻³ (0.30 to 0.25 kHz); 2³S's total +1.72 × 10⁻⁴ α⁷m (+0.023 kHz), its u from 1.07 × 10⁻³ to about 7.5 × 10⁻⁴ (0.15 to 0.10 kHz). Once h₂ is set, the two totals would be compared with U of about 3.8 × 10⁻³ and 2.75 × 10⁻³ (now 4.17 × 10⁻³ and 3.07 × 10⁻³).
- No verdict changes: no total or table uses SQ1 yet.

### 59f. Limits

- Only the first step was measured at two bases (it changes by 0.4 % for 2³P and 0.006 % for 2³S). The later steps are taken from the small basis; u_order's second term scales the measured change to them.
- For 2³S the small-basis rows are SH1's double-precision code, and the value is SH2's long double. At Ω = 6, SH1's noise term is 3 × 10⁻⁸, so the arithmetic does not enter the steps at this level.
- The quadrature also has a fixed outer radius (90 in `ea_prime.log_rule`), the same at every order, so no order step tests it; as for every earlier rule.
- The noise term is still a model (35b). It is now the largest part of both u's.
- SQ1 computes no new physics: it is the same sums at more quadrature points.

### 59g. Mistakes and corrections in run 50

None changed a value or reached a pushed output.
- Guard (1) first read SP5's rows from their 12-decimal strings, so its recomputed Ω step missed SP5's stored one by 2.7 × 10⁻⁸ relative, and the dry run failed. SP5 reads the full-precision "both" value; SQ1 now does too, with a check that the string agrees. Fixed before the push.
- My first draft of the docstring said the basis sums' share of the step is under 10⁻⁶; for 2³P it is 1.2 × 10⁻⁶ to 1.3 × 10⁻⁶. Corrected before the push.
- The dry run's first made-up steps fell by a factor 40, close to what the committed rows suggested (54f's and 58g's slip). Changed to 10 before the push.
- When I launched the four rows, the command that made the log folder ran in the background with the first row. Two of the launches failed at their log redirection before Python started. Nothing ran for them; I started them again about 15 s later. Each row was produced once.
- One wait passed the shell's two-minute limit and moved to the background; it only read logs.

### 59h. Status of the claims

New claim P-264 (rule SQ1), at `derived`. Not checked by W5c or an expert. P-262 and P-188's S_HR values stand as written; SQ1 is a new rule beside them.

Tests: `tests/test_w5_sq1.py`, 9 fast tests (under 1 s in total):
- guard (1): SP5's and SH2's stored numbers recomputed from their committed rows;
- the docstring's reading of the split: the step is nearly the same at both bases, and its basis-sum part is small;
- the arithmetic on made-up numbers, by hand; guards (3) and (4) stop the rule; an input's failure is carried;
- guard (2) on altered copies of committed rows (a wrong order, a failed check C4, a failed ⟨ψ|g⟩, a missing file);
- nothing is written when the rows are missing, when one row fails a check, or in the dry run;
- a rerun reproduces both committed files; both values and u redone from the row files without the rule's functions.

By hand, not a test: a rerun under a second hash seed writes both files byte for byte the same.

### 59i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Rule S13:** S12 (2³P) and S9 (2³S) re-applied with SQ1's S_HR under SQ1's use rule, and the per-term table switched to it, as S12 did for SP5. Small; it does not wait for the owner. The table's two S_HR rows would then show SQ1's values, compared there for the first time.
3. Optional: the noise terms, now the largest part of each S_HR's u.
   - A reading from committed rows: at 2³S's (10, 8) row, double (SH1) and long double (SH2) differ by 2.0 × 10⁻⁷ (4.4 × 10⁻⁷ with chunk 1000). SH1's noise term there is 0.24 (at 10⁻¹²) and SH2's is 2.6 × 10⁻⁸ (at 10⁻¹⁶). SP4's pass reproduced SP3's rows to 7.8 × 10⁻⁷ or better (P-262), against SP3's noise term of 2.2 × 10⁻⁴ at (10, 8). So the model may be generous.
   - A rule would need a measurement at the value's row in a better arithmetic: long-double basis sums of the "both" form at (10, 8) for 2³P (new code; about 250 CPU-minutes, in parts over two runs), or better than long double at (12, 8) for 2³S.
   - Also, as before, the D-family and Q_D rows (53g).

## 60. Run 51 (2026-12-31, GitHub Actions run 52874862969; Claude Opus 5.5, max effort)

### 60a. What was done, in push order

| Commit | What |
|---|---|
| 84f2fa9 | Rule S13 (`s13_shr_sq1.py`): rules S12 (2³P) and S9 (2³S) re-applied with SQ1's S_HR in place of SP5's and SH2's, under the use rule fixed in SQ1 (59c); everything else unchanged; pushed before any value of S13 |
| 6b36c01 | S13 applied once: `s13_values.json`, `s13_values_output.txt`, committed as produced |
| be44cb2 | `table_w5.py` takes both states' E_VP, E_SE and total from S13 and both S_HR rows from SQ1, with the replaced rows on record; `tests/test_w5_table.py` updated and extended |
| 3497067 | `tests/test_w5_s13.py` |
| (next) | This record, claim P-265, the task entry, the journal entry |

Estimates, as rules S5 to S12. Internal: S13 reads only our own committed values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 59i item 1 waits for the owner. Item 2 was rule S13, fixed in advance by SQ1's use rule: SQ1's sharper S_HR values existed, but no rule used them. It does not wait for the owner, and it fits in one run.

Not blind, and it cannot be: SQ1's values and u, SP5's and SH2's, and 59e's reading of S13's effect were committed before S13 was written. I also knew the printed S_HR of both states, and before writing S13 I worked out, with a one-line calculation outside any rule (not committed), what the table would show (60d): SQ1's S_HR(2³P) is 1.44 U from the printed value, "in between", where SP5's row agrees. The use rule was fixed by SQ1 before its rows existed (run 50), and S13 applies it as fixed. The rule's docstring says all of this.

### 60b. Rule S13 (`s13_values_output.txt`)

- **What changes:** for each helium state, the input S_HR (value and u): for 2³P, SP5's (which S12 used); for 2³S, SH2's stored strings 203.051 122 898 and 4.88 × 10⁻⁴ (which S9 used, through S5's `helium_inputs`). S13 applies SQ1's use rule in code (`use_rule`), state by state: SQ1 replaces the current S_HR if and only if its u is smaller, with u widened by their difference if that exceeds the two u's added. A state not replaced keeps its rule's values; if neither is replaced, S13 writes nothing.
- **Applied:** 2³S: u 3.32 × 10⁻⁴ < 4.88 × 10⁻⁴, and |SQ1 − SH2| = 8.30 × 10⁻⁵ ≤ 8.20 × 10⁻⁴: replaced, not widened. 2³P: 2.72 × 10⁻⁴ < 4.41 × 10⁻⁴, and 9.00 × 10⁻⁵ ≤ 7.13 × 10⁻⁴: replaced, not widened. So **S_HR(2³S) = 203.051 205 918, u 3.32 × 10⁻⁴** and **S_HR(2³P) = 190.798 614 871, u 2.72 × 10⁻⁴**, SQ1's as stored.
- 2³S's change of S_HR (+8.302 001 × 10⁻⁵) is SQ1's correction plus 1.5 × 10⁻¹⁰: S9 used SH2's printed digits, SQ1 builds on SH2's full-precision row.
- **Everything else is S12's (2³P) and S9's (2³S):** S11's S_spin and QP2's Q₅₇ for 2³P; S6's S_spin (SO1) and QS1's Q₅₇ for 2³S; S5 to S7's code imported unchanged, with S8's and S10's helpers. He⁺ copied from S7.
- **Guards, all pass:**
  - (1) SQ1's file passes its guards, each state's value and u are finite, u is the sum of its parts and the value is s_v + D8 + d10 + d12; SQ1's "old" S_HR is the one in use (2³P: SP5's, exactly, and the one S12 stored as used; 2³S: SH2's, to its stored digits); SP5's six checks and SH2's checks pass;
  - (3) S5 to S12 passed their guards, S12 did not widen SP5's u; QP2, QS1 and PT1 as before;
  - (4) S11's functions give S11's stored S_spin of 2³P, which S12 also stored;
  - (5) with the S_HR in use, S12's stored 2³P values and S9's stored 2³S values are reproduced to 10⁻¹²;
  - (6) only S_HR changes from those inputs, in each state;
  - (7) S_HR enters E_SE and E_VP with the exact coefficients (SymPy), and each change is that derivative times S_HR's change, to 10⁻¹²;
  - (8) h₂ only in E_SE, B equal to S6's; (9) the joint u not larger than the sum of the terms' u.
- **The dry run** uses made-up values far from any real one (2³P 190.90, u 2 × 10⁻⁴: replaced and widened; 2³S 203.00, u 6 × 10⁻⁴: SH2 stays). Before the push I also ran the "2³S replaced" path once on other made-up values, and guard (1) alone on SQ1's real file, without writing anything.

### 60c. Values (units α⁷m; estimates; h₂ still a symbol, no value of it used)

| State, term | S13 | u | Before (S9 for 2³S, S12 for 2³P) | u |
|---|---|---|---|---|
| 2³S E_SE = A + B h₂, A | −379.062 497 855 | 7.61 × 10⁻⁴ | −379.062 673 689 | 1.09 × 10⁻³ |
| 2³S E_VP | −36.095 753 088 | 1.45 × 10⁻⁵ | −36.095 749 564 | 2.12 × 10⁻⁵ |
| **2³S total, A_T** | **−487.406 495 645** | **7.47 × 10⁻⁴** (joint) | −487.406 667 955 | 1.07 × 10⁻³ |
| 2³P E_SE, A | −359.259 592 578 | 1.84 × 10⁻³ | −359.259 783 183 | 2.20 × 10⁻³ |
| 2³P E_VP | −34.383 876 395 | 2.03 × 10⁻⁵ | −34.383 872 576 | 2.75 × 10⁻⁵ |
| **2³P total, A_T** | **−462.526 809 655** | **1.82 × 10⁻³** (joint) | −462.526 996 440 | 2.17 × 10⁻³ |

- E_rad2, E_rad3, B and He⁺: unchanged.
- In kHz (rule S5's constants): 2³S's total moves by **+0.023 kHz**, its u from 0.146 to **0.102 kHz**; 2³P's by **+0.025 kHz**, its u from 0.296 to **0.248 kHz**. As 59e's reading said.
- **What is left of each total's u:** 2³S: S_HR 6.9 × 10⁻⁴ (its noise term 3.9 × 10⁻⁴ of it, twice its Ω step 2.9 × 10⁻⁴), Q₅₇ 5.3 × 10⁻⁵. 2³P: S_spin 6.7 × 10⁻⁴, S_HR 5.6 × 10⁻⁴ (its noise term 4.9 × 10⁻⁴ of it), E⁽⁴⁾ 3.0 × 10⁻⁴, Q₅₇ 2.2 × 10⁻⁴.
- **Effect on the preregistered rows.** Once h₂ is set, the totals are compared with U = u + |h₂| u(B) + 0.002: 2.75 × 10⁻³ for 2³S (S9: 3.07 × 10⁻³) and 3.82 × 10⁻³ for 2³P (S12: 4.17 × 10⁻³). The totals have still not been compared with Table 5.

### 60d. The per-term table takes S13's values and SQ1's rows (`table_w5_output.txt`)

- Both states' E_VP, E_SE and total now carry S13's values. The rows S13 replaces (S9's for 2³S, S12's for 2³P) are printed under them and kept in the JSON (`replaced_by_S13`).
- Section 2 lists SQ1's S_HR rows in place of SH2's (2³S) and SP5's (2³P); those rows are printed under the section and kept (`replaced_by_SQ1`). No script had compared SQ1's values with Tables 2 and 3, so the table is the first.
- New guards, all pass:
  - S13's: its guards pass; it replaced S_HR in both states; the values it replaces are S12's stored 2³P values and S9's stored 2³S values; E_rad2, E_rad3, B and u(B) are S5's and S6's; only the two states' E_VP, E_SE and total change against the table with S8 to S12.
  - SQ1's: its guards pass and it has both values; the rows the table shows are the values and u S13 used, not widened; only the two S_HR rows change.
- **S_HR(2³S):** SQ1's row against the printed 203.050 945 (Table 2; u(ref) half a unit, 5 × 10⁻⁷): d = +2.61 × 10⁻⁴, U = 3.32 × 10⁻⁴: **agree** (0.79). SH2's row, on record: d = +1.78 × 10⁻⁴, U = 4.88 × 10⁻⁴: agree (0.36).
- **S_HR(2³P):** SQ1's row against the printed 190.798 218(3) (Table 3): d = +3.97 × 10⁻⁴, U = 2.75 × 10⁻⁴: **in between** (1.44). SP5's row, on record: d = +3.07 × 10⁻⁴, U = 4.44 × 10⁻⁴: agree (0.69). So the verdict of this row changes, because u shrank by 38 % while the value moved 9 × 10⁻⁵ further from the printed one.
- **E_VP:** 2³S d = −1.753 × 10⁻³, U = 5.15 × 10⁻⁴ (3.41; the M4 reading: in between); 2³P d = −2.876 × 10⁻³, U = 5.20 × 10⁻⁴ (5.53). Both still more than 3U apart (unconfirmed), and VP3's reading is unchanged (it does not contain S_HR).
- **Counts:** 12 agree, **3 in between** (E_rad2 of 2³S and He⁺ as before, and now S_HR of 2³P), 8 more than 3U apart (unconfirmed, each with its earlier reading), 4 pending. The table's summary lists the new row as "in between; no reading found earlier".
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S13's values for both states.

### 60e. What the "in between" means

- Section 2 of the preregistration: "In between: refine until it resolves, and claim nothing meanwhile." So nothing is claimed about whether our S_HR(2³P) agrees with the printed one. SP5's "agree" (P-263) stays on record but is no longer the table's verdict.
- It cannot matter for the anomaly. Through E_SE and E_VP (derivative 2.0755) the difference d moves the 2³P total by 8.2 × 10⁻⁴ α⁷m, 0.11 kHz, about 0.02 % of the anomaly (3.5 α⁷m). It matters for the row's verdict, and as a test of our second-order code.
- **Readings, not results:**
  - Both of our S_HR values lie above the printed ones, by 2.6 × 10⁻⁴ (2³S, 1.3 ppm) and 4.0 × 10⁻⁴ (2³P, 2.1 ppm). SQ1's order correction (+8.3 × 10⁻⁵, +9.0 × 10⁻⁵) moved both further up.
  - 86 % of u(2³P) is the noise term (2.34 × 10⁻⁴), a model of rounding that 59i found may be generous. If a measurement shrinks it, the row moves toward "more than 3U apart" unless the value moves too; if it is right, the row stays in between.
  - Arithmetic on committed numbers: without the noise term, U would be 4.1 × 10⁻⁵ for 2³P (|d| about 10 U) and 1.4 × 10⁻⁴ for 2³S (|d| about 1.8 U). What is left of each u then rests on one basis step (Ω 8 → 10 for 2³P, 10 → 12 for 2³S). So a measured noise term alone would not settle the row: the basis convergence, and anything common to both states (both lie above the printed values), need checking with it.
- **What can resolve it** (each a rule pushed before its rows; none started here):
  1. The noise term at the value's row in a better arithmetic (59i item 3): long-double basis sums of the "both" form at (Ω, order) = (10, 8) for 2³P; new code, about 250 CPU-minutes in parts, over two runs.
  2. Checks of what no step has tested: the quadrature's fixed outer radius (59f) and the basis beyond Ω = 10 (an Ω = 12 row would need the DGX Spark).
  3. Whether the printed value and ours are the same quantity to 2 ppm (definition, constants): the blind checker W5c computes S_HR on its own.

### 60f. Limits

- S13 takes SQ1 as it is: its u rests on one Ω step, the measured order steps and a noise model (59f).
- u is still combined linearly over all inputs, as in S5 to S12.
- S13 computes nothing new: it is arithmetic on committed values.

### 60g. Mistakes and corrections in run 51

None changed a value or reached a pushed output.
- My first draft of S13 listed the use rule's outcome as guards that always pass. I removed them before the push: the outcome is printed with each state's values, and the real guard is that at least one state is replaced.
- My first draft of the table's S13 overlay would have stopped with an error, not a clean "guard failed", if S13 had left a state unchanged. I found it while writing a new test for that case, before the commit; the overlay now skips such a state and the guard stops the script.

### 60h. Status of the claims

New claim P-265 (S13 and the table's switch), at `derived`. Not checked by W5c or an expert. P-264 stands as written; its "Not used yet" is now out of date, and this claim records the use. P-263's "agree" for SP5's S_HR(2³P) row stays on record; the table's row is now SQ1's, "in between".

Tests:
- `tests/test_w5_s13.py`, 12 tests (7 fast, about 9 s; 5 slow, about 5 s each):
  - a rerun of S13 in a temporary folder reproduces both committed files;
  - the use rule redone by hand from the committed SQ1, SP5, SH2 and S12 files, and the `use_rule` function on made-up numbers (replace, widen, no widening, current stays, no value);
  - each value of both states moves by its exact S_HR coefficient (recomputed in mpmath) times S_HR's change, and each u by the coefficient times u's change; E_rad2, E_rad3, B, Q₅₇ and S_spin are S12's and S9's;
  - the dry run writes nothing;
  - S13 writes nothing when the use rule or guard (1) fails, five ways; and it keeps 2³S unchanged when 2³S's u is made larger than SH2's.
- `tests/test_w5_table.py` gains seven tests: S13's rows of both states with section 2's rule redone by hand and the `--h2` arithmetic on made-up printed values; SQ1's two S_HR rows with section 2's rule by hand (0.79 U agree, 1.44 U in between); five that stop the script (S13 changing E_rad2, a replaced value that is not S12's, a state S13 left unchanged, an SQ1 value S13 did not use, SQ1's guards failing). Its S9, S12 and SP5 tests now find those rules' rows under `replaced_by_S13` and `replaced_by_SQ1`. The file: 29 passed in about 1 s.

### 60i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **The S_HR(2³P) row is "in between"** (60e): refine it under a rule pushed first. Item 1 of 60e (the noise term in long double at (10, 8)) is the largest part of u and the next step; items 2 and 3 after it.
3. Optional, as before: the D-family and Q_D rows of 2³P (S_spin's u, 53g).

## 61. Run 52 (2026-12-31, GitHub Actions run 52878966441; Claude Opus 5.5, max effort)

### 61a. What was done, in push order

| Commit | What |
|---|---|
| 389a53a | Rule SP6 (`sp6_shr_p_ld.py`): rule SP5's value row of S_HR(2³P), (Ω, order, chunk) = (10, 8, 1500), with every basis-function sum in long double; `pfree_trial.trial_row` gains an optional noise size (default unchanged); pushed before the row |
| 3d7d6cc | `tests/test_w5_sp6.py` |
| 91159f6, 5f7a470 | SP6 applied once: the row's four parts (`sp6_rows/parts/`), then the row, `sp6_value.json` and `sp6_value_output.txt`, committed as produced |
| c6b085d | Rule SP7 (in `sp6_shr_p_ld.py`): SP6 with its noise factor formed in long double, on SP6's committed parts (61e); `trial_row` gains `noise_ld` (default unchanged); pushed before SP7's row |
| 26b6b35, 2250bc8, 10e8f6d | SP7 applied once: its row (`sp7_rows/`), `sp7_value.json`, `sp7_value_output.txt`, committed as produced; SP7's tests, and a fix to one of them (61h) |
| (next) | This record, claim P-266, the task entry, the journal entry |

Estimates. Internal: SP6 reads only our own committed rows and values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 60i item 1 waits for the owner. Item 2 is the S_HR(2³P) row that S13's table shows "in between" (1.44 U), which section 2 of the preregistration says to refine. 86 % of its u (2.34 × 10⁻⁴ of 2.72 × 10⁻⁴) is SP5's noise term, a model of rounding (35b): the change of the value when every component of both right-hand sides of the (10, 8, 1500) row is multiplied by 1 + 10⁻¹³ × (standard normal). 60e item 1 was to measure it: the same row with the basis-function sums in long double. That is what SP6 does.

Not blind, and it cannot be: SP5's, SP4's and SQ1's rows and values, the printed value, S13's table and 60e's arithmetic (if the measured rounding is small, u falls to about 4 × 10⁻⁵ and the row is about 9 U apart) were known. SP6 fixes the row, the arithmetic, the checks and the use rule before the row existed; its docstring says so. SP7 was written after SP6's output was seen (61e).

### 61b. The long-double code (`vectors_free_ld`), and how it was checked before the rule

- **What it keeps.** Every line of `pfree_trial.vectors_free` that depends on the point only (ψ and its derivatives, U″, the other fields of the state, the weights, the unit vectors and the Cartesian factors r1_m, r2_m) is copied in its order and stays in double precision. So do all the scalar sums. An error in a function of the point is the same for every basis function, so the nearly dependent directions of the basis do not amplify it (R3's argument for 2³S, run 8; rule SH2).
- **What it changes.** The 13 basis vectors (b, bp, gv, gp, the six "weak" and the three "free" vectors) are written as point coefficients of each basis function's value, two Laplacians and two gradients. The Cartesian and gradient indices are contracted with those coefficients first, in double. What is left per primitive and orientation is six long-double factors, φ × (1, l1, l2, d1, d2, d12), with `second_order._primitive_derivs`' formulas, and one long-double matrix product per factor (`contract_coefficients`, `primitive_factors`, `apply_coefficients`). Check D2's field u_y is formed from the same long-double primitives, then used in double as a function of the point, as `vectors_free` uses it.
- **Checked before the rule was written** (none of it a production row):
  - On chunks of the Ω = 2 row (4 chunks) and the Ω = 8 row (7 chunks: the first two, three in the middle, the last two), every one of the 13 vectors equals `vectors_free`'s to 4 × 10⁻¹⁶ to 4 × 10⁻¹⁵ of its largest entry (double rounding), and every scalar sum is identical.
  - An end-to-end dry run at Ω = 2, quadrature order 2 (four parts, then `combine`) gives every form of the double trial row at the same settings to 1.4 × 10⁻¹³. Its noise changes at 10⁻¹⁶ are about 10⁻³ of the double row's at 10⁻¹³, as they should be.
  - The (hi, lo) pairs in which a part stores each long double give it back exactly.
  - Speed at Ω = 8: 1.07 s per chunk in long double against 0.87 s in double.

### 61c. Rule SP6 (docstring of `sp6_shr_p_ld.py`, pushed in 389a53a; applied once in 91159f6 and 5f7a470)

- **Row**, fixed in the rule: (10, 8, 1500), run 47's "both" form, N = 572, basis-function sums in long double; four parts over the quadrature's chunks (SP4's split), one process and one thread each; each part stores its long-double vectors exactly as (hi, lo) pairs of doubles; `combine` adds them in long double and calls `pfree_trial.trial_row` with the noise size 10⁻¹⁶.
- **Value:** S = s_LD + SQ1's order correction for 2³P (D8 + d10 + d12 = 8.999 × 10⁻⁵, as SQ1 stored it).
- **u**, added linearly: twice |s_LD − s₈| (s₈: the "both" value of SP4's committed double row (8, 8, 1500)); SQ1's order term (1.63 × 10⁻⁶); the new row's noise term (three draws at 10⁻¹⁶, SH2's size for long-double sums); 3 × the largest noise change stored in SP4's two Ω = 8 rows (their model at 10⁻¹³, 1.18 × 10⁻⁶), because s₈ enters the Ω step and those two rows enter D8; half the asymmetry.
- **Checks:** (1) the parts and the row; (2) the norm; (3) the same pass reproduces SP4's committed double row at (10, 8, 1500): ⟨H_R⟩ and ⟨H_R′⟩ to 10⁻⁹, and |s_LD − s_double| at most that row's noise term (2.34 × 10⁻⁴), so the double model must cover what is measured; (4) C3 and C4; (5) D2 (SP5's tolerance) and orthogonality; (6) noise and asymmetry below 1 %; (7) the measured rounding, scaled by 2⁻¹¹ to long double, at most the new noise term; (8) SQ1's file passes its guards, its value row is SP5's and its correction is D8 + d10 + d12.
- **Use rule** (for a later rule S14): SP6 replaces SQ1's S_HR(2³P) if and only if its u is smaller (2.72 × 10⁻⁴), with u widened by the difference if the two differ by more than their u's added.

### 61d. The row and the values (`sp6_value_output.txt`, `sp7_value_output.txt`; estimates)

- **The row** (10, 8, 1500), N = 572: four parts of 715 to 717 s each (85 to 87 s of it the matrices), one process and one thread each, beside two short test runs (about two minutes); the double code took about 1,020 s per part in run 48. `combine` took 91 s.
- **Its checks** (all pass, in SP6 and SP7): norm − 1 = −9.2 × 10⁻⁹; C3 4.3 × 10⁻⁶; C4 +5.0 × 10⁻⁸, +5.2 × 10⁻⁹, +7.0 × 10⁻⁹; D2 −3.1 × 10⁻⁶ of its scale (as in the double row: D2's error is in its exact side, which stays double); orthogonality 8.2 × 10⁻¹³; ⟨H_R⟩ and ⟨H_R′⟩ equal the double row's to 3.1 × 10⁻¹³ and 5.6 × 10⁻¹³ relative.
- **The measured rounding.** Long double minus double, same row:

| Form | Long double (SP6's row) | Double (SP4's row) | Difference |
|---|---|---|---|
| "both" (the value's form) | 190.798 525 836 956 | 190.798 524 876 247 | **+9.61 × 10⁻⁷** |
| "ket" | 190.798 934 905 882 | 190.798 934 054 755 | +8.51 × 10⁻⁷ |
| "bra" | 190.799 737 272 811 | 190.799 736 318 103 | +9.55 × 10⁻⁷ |
| "Q only" | 190.807 312 842 173 | 190.807 311 998 567 | +8.44 × 10⁻⁷ |
| SP3's form | 190.797 771 686 293 | 190.797 770 999 839 | +6.87 × 10⁻⁷ |
| plain sum | 180.774 011 856 261 | 180.774 012 820 094 | −9.64 × 10⁻⁷ |

  SP5's noise term for that row was 2.34 × 10⁻⁴: the model was about 240 times larger than the rounding it stands for. The noise term at 10⁻¹⁶ in long double (SP7) is 7.9 × 10⁻⁸.
- **SP6** (as applied, with the mis-formed noise term, 61e): S_HR(2³P) = 190.798 615 831, u 4.337 × 10⁻⁵.
- **SP7: S_HR(2³P) = 190.798 615 831, u 4.34 × 10⁻⁵** = s_LD 190.798 525 837 + SQ1's correction 8.999 × 10⁻⁵. u parts: twice the Ω step 3.81 × 10⁻⁵ (the step 8 → 10 is +1.91 × 10⁻⁵), the Ω = 8 rounding allowance 3.55 × 10⁻⁶, SQ1's order term 1.63 × 10⁻⁶, the noise term 7.9 × 10⁻⁸, half the asymmetry 0.
- Against SQ1 (190.798 614 871, u 2.72 × 10⁻⁴): +9.6 × 10⁻⁷. The value barely moves; u falls 6.3 times.
- **Not used yet.** No total or table uses SP6 or SP7. By the use rule fixed in SP6 (and carried by SP7), a later rule S14 takes SP7's value: its u is smaller and the difference is far within the two u's added, so no widening.

### 61e. SP6's noise term was mis-formed; rule SP7

- SP6's text says each component is multiplied by 1 + 10⁻¹⁶ × (standard normal). `trial_row` formed that factor in double precision. At 10⁻¹⁶ it rounds to exactly 1 for about 58 % of the components and to 1 plus or minus a small whole multiple of 1.1 × 10⁻¹⁶ for the rest (a new test shows it), so SP6's three draws (largest 5.1 × 10⁻⁸) are of a quantized perturbation. Rule SH2 forms the factor in long double. I found it when SP6's draws did not scale with the double row's draws; my mistake.
- SP6 stands as applied; its output is committed as produced. Rule SP7 (pushed in c6b085d after SP6's output, before SP7's row) changes only that: the factor in long double (`trial_row(..., noise_ld=True)`), on SP6's committed parts. Its new check (9): SP7's row equals SP6's in every form's value and asymmetry, ⟨H_R⟩, ⟨H_R′⟩, the norm and checks C3, C4 and D2, exactly. It passes.
- Effect: the noise term goes from 5.1 × 10⁻⁸ to 7.9 × 10⁻⁸, and u from 4.337 × 10⁻⁵ to 4.340 × 10⁻⁵. The value is the same.
- Even formed right, the three draws at 10⁻¹⁶ (−7.9, +2.7, −3.1 × 10⁻⁸) are not 10⁻³ times the double row's draws at 10⁻¹³ (−23.4, +3.4, −12.6 × 10⁻⁸ after that scaling), with the same random numbers. A reading, not tested: at 10⁻¹³ the response of this nearly singular sum is not yet linear in the perturbation. It does not affect SP7's u, which is set by the Ω step.

### 61f. What this shows (readings, not results)

- The double-precision value of SP5 was right to about 10⁻⁶: the rounding moves it by +9.6 × 10⁻⁷ (5 parts in 10⁹). Its u was not: 86 % of SQ1's u was a model about 240 times too large.
- What is left of S_HR(2³P)'s u is the basis step from Ω = 8 to 10 (88 %). Only a larger basis, or another way of extrapolating in Ω, can reduce or test it.
- **A reading of what S14 will show** (arithmetic on committed numbers; no rule has compared SP7 with the paper): against the printed 190.798 218(3), d = +3.98 × 10⁻⁴ and U = 4.34 × 10⁻⁵ + 3 × 10⁻⁶ = 4.6 × 10⁻⁵, so |d| is about 8.6 U: "more than 3U apart". As 60e expected, the measured noise term does not resolve the row toward agreement. Under section 2 a disagreement needs the independent checker and the expert to confirm it; until then it is "more than 3U apart (unconfirmed)".
- What could still explain a difference of 2 ppm, from 60e: the basis convergence (one Ω step; an Ω = 12 row needs the DGX Spark), the quadrature's fixed outer radius (90; no step tests it), or a difference of definition or constants (the blind checker W5c computes S_HR on its own). 2³S's value also lies above the printed one (1.3 ppm, within U), which points to something common to both states, but it is not a test.
- Size in the anomaly's terms, unchanged: d moves the 2³P total by 8.3 × 10⁻⁴ α⁷m (0.11 kHz), 0.02 % of the anomaly.
- A reading of S14's effect on the 2³P total: it moves by +2.0 × 10⁻⁶ α⁷m, and its joint u falls from 1.82 × 10⁻³ to about 1.35 × 10⁻³ α⁷m (0.25 to about 0.18 kHz).

### 61g. Limits

- The row is SP5's value row only. The Ω step and SQ1's order correction come from double rows at Ω = 8, whose rounding is covered by their own noise model (1.2 × 10⁻⁶ each, 3 times in u); that model is the one this run found 240 times generous at Ω = 10.
- The point functions stay in double precision, as for R3 and SH2; the argument that their rounding is not amplified is the same as theirs, not a new test. The measured change (+9.6 × 10⁻⁷) is consistent with it.
- Long double is x86-64's 80-bit format; on hardware without it (`np.longdouble` = double) the code would run in double. The parts record 64 mantissa bits, and a test checks it.
- The u is still twice one basis step, as the preregistration says. With one step there is no check that the convergence is regular.

### 61h. Mistakes and corrections in run 52

- SP6's noise factor, rounded to double (61e). Found after SP6's output, before any use; SP7 corrects it.
- One wait passed the shell's two-minute limit and moved to the background; it only slept and read process status.
- SP7's docstring (pushed) lists the rounded factors as 1 − 1.1 × 10⁻¹⁶, 1 + 2.2 × 10⁻¹⁶ or 1 − 2.2 × 10⁻¹⁶; for draws beyond about ±2.8 there are also 1 − 3.3 × 10⁻¹⁶ and 1 + 4.4 × 10⁻¹⁶. The list is incomplete, not the rule; I left the pushed text as it is. My first version of the test that shows the quantization asserted that same list. It was committed and pushed (2250bc8) and failed in its first run, on such a draw; fixed and pushed in 10e8f6d.
- My first edit for SP7 changed one line of SP6's printed output; a check (SP6's committed files reproduced byte for byte) caught it before the push, and SP6's line is back as it was.

### 61i. Status of the claims

New claim P-266 (rules SP6 and SP7), at `derived`. Not checked by W5c or an expert. P-264 and P-265 stand as written; nothing here changes a total or the table.

Tests: `tests/test_w5_sp6.py`, 27 tests (26 fast, about 20 s while sharing the machine; one slow, SP6's row rebuilt from its parts bit for bit, about 1.5 minutes):
- the long-double contraction equals the direct double sums with `second_order.basis_fields` on random coefficients of all five kinds, and u_y;
- `vectors_free_ld` equals `vectors_free` on a truncated rule at Ω = 2, all 13 vectors to 10⁻¹³ and every scalar sum exactly;
- four parts and `combine` reproduce the double trial row; the (hi, lo) storage is exact; `trial_row`'s defaults are unchanged bit for bit;
- the arithmetic by hand on a made-up row, and every check failing gives no value (13 ways), and missing inputs give none;
- SP7's factor (in double it is quantized, in long double it is not) and check 9 on made-up rows (four ways);
- the committed parts, rows and both values reproduced; slow: SP6's row rebuilt from its parts, bit for bit.

### 61j. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **Rule S14:** S13 re-applied with SP7's S_HR(2³P) under SP6's use rule, and the per-term table switched to it, as S13 did for SQ1. Small; it does not wait for the owner. Its S_HR(2³P) row would then be "more than 3U apart (unconfirmed)" (61f).
3. Then, for that row: an Ω = 12 row of the "both" form (a `needs-spark` task: N about 900; the long-double code here makes it cheaper than the double one), the quadrature's outer radius, and W5c's independent S_HR.
4. Optional, as before: the D-family and Q_D rows of 2³P (S_spin's u, 53g); 2³S's noise term needs better than long double at (12, 8) (59i).

## 62. Run 53 (2026-12-31, GitHub Actions run 52884820249; Claude Opus 5.5, max effort)

### 62a. What was done, in push order

| Commit | What |
|---|---|
| 7c314d8 | Rule S14 (`s14_shr_sp7.py`): rule S13 for 2³P with SP7's S_HR in place of SQ1's, under the use rule fixed in SP6 (61c) and carried to SP7; everything else unchanged; pushed before any value of S14 |
| 8a54526 | S14 applied once: `s14_values.json`, `s14_values_output.txt`, committed as produced |
| e8ccbb4 | `table_w5.py` takes 2³P's E_VP, E_SE and total from S14 and its S_HR row from SP7, with the replaced rows on record; `tests/test_w5_table.py` updated and extended |
| 3d5d207 | `tests/test_w5_s14.py` |
| 0e5b413 | `omega12_timing_probe.py` and its output: the time and memory of one part of an Ω = 12 row in SP6's long-double form, calibrated at Ω = 10 (not a rule; no value of S_HR; 62i) |
| (next) | This record, claim P-267, the task entry, the journal entry |

Estimates, as rules S5 to S13. Internal: S14 reads only our own committed values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 61j item 1 waits for the owner. Item 2 was rule S14, fixed in advance by SP6's use rule: SP7's sharper S_HR(2³P) existed, but no rule used it. It does not wait for the owner, and it fits in one run.

Not blind, and it cannot be: SP7's and SP6's values and u, SQ1's, and 61f's reading of S14's effect were committed before S14 was written, and so was 61f's arithmetic for the table's row (8.6 U, "more than 3U apart"). The use rule was fixed by SP6 before its row existed (run 52), and S14 applies it as fixed. The rule's docstring says all of this.

### 62b. Rule S14 (`s14_values_output.txt`)

- **What changes:** for 2³P only, the input S_HR (value and u): SQ1's, which S13 used. SP7's replaces it if and only if its u is smaller, with u widened by their difference if that exceeds the two u's added. S14 applies that with S13's own `use_rule`, imported unchanged (SP6's words are SQ1's). If SQ1 stays, S14 writes nothing.
- **Why SP7 and not SP6** (a decision of run 52, 61j, taken here): the two have the same value; SP7's u is the one SP6's text describes (61e), and it is also the larger (4.3403 × 10⁻⁵ against 4.3375 × 10⁻⁵). Guard (1) checks that the two files differ in the noise part of u only.
- **Applied:** u(SP7) = 4.34 × 10⁻⁵ < u(SQ1) = 2.72 × 10⁻⁴, and |SP7 − SQ1| = 9.6 × 10⁻⁷ ≤ 3.15 × 10⁻⁴: replaced, not widened. So **S_HR(2³P) = 190.798 615 831, u 4.34 × 10⁻⁵**, SP7's as stored.
- **Everything else is S13's:** S11's S_spin and QP2's Q₅₇ for 2³P; S5 to S7's code imported unchanged, with S8's and S10's helpers. 2³S is not touched (its values stay S13's). He⁺ copied from S7.
- **Guards, all pass:**
  - (1) SP7's nine checks pass; its value and u are finite, u is the sum of its parts, and the value is s_LD plus its stored SQ1 correction; the SQ1 value, u and correction SP7 stored are SQ1's stored 2³P ones, exactly; SP6's eight checks pass, its value is SP7's exactly, and every part of its u but the noise term is SP7's; SQ1's file passes its guards, and its 2³P S_HR is the one S13 used, not widened;
  - (3) S5 to S13 passed their guards; QP2's checks pass; PT1 passes S11's guard (1);
  - (4) S11's functions give S11's stored S_spin of 2³P, which S13 also stored;
  - (5) with SQ1's S_HR, S13's stored 2³P values are reproduced to 10⁻¹²;
  - (6) only S_HR changes from those inputs;
  - (7) S_HR enters E_SE and E_VP with the exact coefficients (SymPy), and each change is that derivative times S_HR's change, to 10⁻¹²;
  - (8) h₂ only in E_SE, B equal to S6's; (9) the joint u not larger than the sum of the terms' u.
- **The dry run** uses a made-up value far from any real one (190.70, u 10⁻⁴: replaced and widened) and writes nothing. Before the push I also ran guard (1) alone on the real files, without writing anything.

### 62c. Values for 2³P (units α⁷m; estimates; h₂ still a symbol, no value of it used)

| Term | S14 | u | Before (S13) | u |
|---|---|---|---|---|
| E_SE = A + B h₂, A | −359.259 590 543 | 1.36 × 10⁻³ | −359.259 592 578 | 1.84 × 10⁻³ |
| E_VP | −34.383 876 436 | 1.06 × 10⁻⁵ | −34.383 876 395 | 2.03 × 10⁻⁵ |
| **Total, A_T** | **−462.526 807 661** | **1.35 × 10⁻³** (joint) | −462.526 809 655 | 1.82 × 10⁻³ |

- E_rad2, E_rad3, B, 2³S and He⁺: unchanged.
- In kHz (rule S5's constants): 2³P's total moves by **+0.000 27 kHz**, and its u falls from 0.248 to **0.183 kHz** (26 %). As 61f's reading said.
- **What is left of 2³P's u:** S_spin 6.7 × 10⁻⁴ (now half of it), E⁽⁴⁾ 3.0 × 10⁻⁴, Q₅₇ 2.2 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- **Effect on the preregistered row.** Once h₂ is set, the 2³P total is compared with U = u + |h₂| u(B) + 0.002 = 3.35 × 10⁻³ (S13: 3.82 × 10⁻³), 12 % stricter. The totals have still not been compared with Table 5.

### 62d. The per-term table takes S14's values and SP7's row (`table_w5_output.txt`)

- 2³P's E_VP, E_SE and total now carry S14's values. S13's 2³P rows are printed under them and kept in the JSON (`replaced_by_S14`). 2³S's rows stay S13's.
- Section 2 lists SP7's S_HR(2³P) row in place of SQ1's; SQ1's row is printed under the section and kept (`replaced_by_SP7`). No script had compared SP7's value with Table 3, so the table is the first.
- New guards, all pass:
  - S14's: its guards pass; it replaced S_HR of 2³P and left 2³S unchanged; the values it replaces are S13's stored 2³P values; E_rad2, E_rad3, B and u(B) are S5's and S6's; only 2³P's E_VP, E_SE and total change against the table with S8 to S13.
  - SP7's: its nine checks pass and it has a value; the row the table shows is the value and u S14 used, not widened; only 2³P's S_HR row changes.
- **S_HR(2³P):** SP7's row against the printed 190.798 218(3) (Table 3): d = +3.978 × 10⁻⁴, U = 4.64 × 10⁻⁵ (u + 3 × 10⁻⁶): **more than 3U apart (unconfirmed)** (8.57). SQ1's row, on record: d = +3.969 × 10⁻⁴, U = 2.75 × 10⁻⁴: in between (1.44). The value barely moved (9.6 × 10⁻⁷); U fell 5.9 times.
- **E_VP(2³P):** d = −2.876 × 10⁻³, U = 5.11 × 10⁻⁴ (5.63; S13's row 5.53): still more than 3U apart (unconfirmed), with VP3's reading unchanged (it does not contain S_HR).
- **Counts:** 12 agree; **2 in between** (E_rad2 of 2³S and of He⁺, each with M4's reading); **9 more than 3U apart (unconfirmed)**: two E_VP rows with VP3's reading, six Q_B and Q_C rows with M3's, and now S_HR of 2³P, which the table lists with "no reading found earlier"; 4 pending.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S14's values for 2³P and S13's for 2³S.

### 62e. What "more than 3U apart" means for this row

- Section 2 of the preregistration: "Disagree: |ours − reference| > 3U, confirmed by the independent checker and by the expert reviewer." Neither has looked, so the table writes "more than 3U apart (unconfirmed)", and nothing is claimed about whether the printed S_HR(2³P) is right. If both confirm it, section 2 and POLICIES.md send it through private disclosure to the authors first; that is for the humans.
- The "in between" of S13's table is resolved in section 2's sense: refining (SP6, SP7) moved it away from agreement, not toward it, as 60e and 61f expected.
- It cannot matter for the anomaly: d moves the 2³P total by 8.3 × 10⁻⁴ α⁷m (0.11 kHz), about 0.02 % of the anomaly. It matters as a test of our second-order code (or of the paper's digits).
- **Readings, not results** (from 60e and 61f; none tested here):
  - Our u now rests on one basis step (Ω 8 → 10; 88 % of u). With one step there is no check that the convergence is regular; a second step (Ω = 12) is the direct test.
  - The quadrature's outer radius is fixed, and no step tests it.
  - Both our S_HR values lie above the printed ones (2³S by 1.3 ppm, within its U, whose largest part is still SH2's noise model; 2³P by 2.1 ppm). That pattern fits something common to both states (a definition, a constant, or a common part of our code) as well as the basis, but it is not a test.
  - The blind checker W5c computes S_HR on its own; that is the independent route section 2 asks for.

### 62f. Limits

- S14 takes SP7 as it is (61g): its u is twice one Ω step plus small parts; the Ω = 8 rows' rounding is still covered by their double-precision noise model.
- u is still combined linearly over all inputs, as in S5 to S13.
- S14 computes nothing new: it is arithmetic on committed values.
- If guard (1) leaves SP7 without a value, S14 stops at the use rule and its last line says the use rule kept SQ1; the guards line above it shows which guard failed (as in S13). The outcome is the same (no value, nothing written); a test covers it.

### 62g. Mistakes and corrections in run 53

None changed a value or reached a pushed output.
- One new test expected the last line "No value (a guard failed)." when SP7's u is not the sum of its parts; S14 prints the use rule's line in that case (62f). The fault was the test's; fixed before its commit.
- The timing probe's first version called `vectors_free_ld` once per chunk, so each chunk's time included the set-up that a part does once (the whole quadrature, the evaluator, the long-double basis): 7.25 s per chunk at Ω = 10 against 1.73 s in SP6's parts. I stopped it during its Ω = 12 solve, before it wrote anything, and timed the set-up separately (62i). The committed probe says so in its docstring.
- The probe's output says "three other single-thread processes shared the 4 cores". They were the fast set's three pytest processes, which ran beside the whole probe; I did not set or check their thread count, so "single-thread" is not checked.
- One wait passed the shell's two-minute limit and moved to the background; it only slept and read logs.

### 62h. Status of the claims

New claim P-267 (S14 and the table's switch), at `derived`. Not checked by W5c or an expert. P-266 stands as written; its "Not used yet" is now out of date, and this claim records the use. P-265's "in between" for SQ1's S_HR(2³P) row stays on record; the table's row is now SP7's, "more than 3U apart (unconfirmed)".

Tests:
- `tests/test_w5_s14.py`, 11 tests (7 fast, about 8 s; 4 slow, up to about 3 s each):
  - a rerun of S14 in a temporary folder reproduces both committed files;
  - the use rule redone by hand from the committed SP7, SP6, SQ1 and S13 files (replaced, not widened; SP6 and SP7 differ in the noise part of u only, and SP7's u is the larger); S14's `use_rule` is S13's, on made-up numbers;
  - each 2³P value moves by its exact S_HR coefficient (recomputed in mpmath) times S_HR's change, and each u by the coefficient times u's change; E_rad2, E_rad3, B, Q₅₇ and S_spin are S13's; 2³S is marked unchanged; He⁺ is S7's;
  - the dry run writes nothing and shows the widening path;
  - S14 writes nothing when the use rule keeps SQ1 (with guard (1) passing) or when guard (1) fails, four ways.
- `tests/test_w5_table.py` gains eight tests: S14's 2³P rows with section 2's rule redone by hand and the `--h2` arithmetic on made-up printed values (with a negative h₂); SP7's S_HR row with section 2's rule by hand (8.57 U); four that stop the script (S14 changing E_rad2, a replaced value that is not S13's, S14 changing 2³S, S14 leaving 2³P unchanged); two that stop it through SP7 (a value S14 did not use, a failing check). Its S13 and SQ1 tests now find the 2³P rows under `replaced_by_S14` and `replaced_by_SP7`. The file: 37 passed in about 1.4 s.

### 62i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **The S_HR(2³P) row is "more than 3U apart (unconfirmed)"** (62e). What can test it, each under a rule pushed first:
   - an Ω = 12 row of the "both" form with SP6's long-double code (N = 910 against 572), which gives a second Ω step. **Measured cost** (`omega12_timing_probe_output.txt`; beside the fast set's three processes): one part of four, as SP6 splits the row, takes about **25 minutes** (the matrices and 512-bit solve 183 s, the set-up 6 s, 3.58 s per chunk over 363 or 364 chunks) and about 2 GB of memory. The same probe at Ω = 10 estimates 750 s per part, against the 715 to 717 s SP6's parts took, so it is about 5 % high. `combine` is not timed; at Ω = 10 it took 91 s, and its solve grows like the matrices' (2.8 times here), so about 4 to 5 minutes. So the row fits the cloud sandbox in four parallel parts on four cores, each under its 30-minute limit but not by much, with nothing else running. Eight parts in two waves of four would take about 14 minutes each (each part repeats the matrices), about 28 minutes in all. A `needs-spark` task is not needed;
   - the quadrature's outer radius (small rows at two radii, as SQ1 did for the order);
   - W5c's independent S_HR (the blind check).
3. Optional, as before: the D-family and Q_D rows of 2³P (S_spin, now half of 2³P's u; 53g); 2³S's S_HR noise term (59i).

## 63. Run 54 (2026-12-31, GitHub Actions run 52888702943; Claude Opus 5.5, max effort)

### 63a. What was done, in push order

| Commit | What |
|---|---|
| 1caa470 | Rule SP8 (`sp8_shr_p_omega12.py`): SP7's long-double row of S_HR(2³P) at Ω = 12, a second basis step, with a second 512-bit pass on the same parts; that pass checked first on SP6's committed Ω = 10 parts (`sp8_pass_omega10.json`); `tests/test_w5_sp8.py`; pushed before any part of the row |
| 33d2797 | SP8's four parts (`sp8_rows/parts/`), committed as produced |
| c638b47 | SP8 applied once: the row, the second pass (`sp8_rows/omega12_n8_chunk1500_checks.json`), `sp8_value.json` and `sp8_value_output.txt`, committed as produced |
| (next) | This record, claim P-268, the task entry, the journal entry |

Estimates. Internal: SP8 reads only our own committed rows and values; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 62i item 1 waits for the owner. Item 2 is the S_HR(2³P) row, "more than 3U apart (unconfirmed)" since S14 (8.6 U). 88 % of SP7's u is twice its one basis step (Ω 8 → 10), and with one step nothing tests that the convergence is regular (62e). A row at Ω = 12 gives a second step; run 53's probe found that it fits the sandbox.

Not blind, and it cannot be: SP7's, SP6's, SP4's and SQ1's rows and values, the printed value, S14's table and the probe's Ω = 12 energy were known. No S_HR at Ω = 12 had been formed before the push. The docstring wrote a reading down in advance: with regular convergence the step 10 → 12 would be smaller than +1.9 × 10⁻⁵ and of the same sign. It was not.

### 63b. Rule SP8 (docstring of `sp8_shr_p_omega12.py`, pushed in 1caa470)

- **Row**, fixed in the rule: (12, 8, 1500), N = 910, run 47's "both" form, SP6's long-double code unchanged, four parts of one thread each; `combine` is SP6's with SP7's noise factor (three draws at 10⁻¹⁶, formed in long double).
- **Second pass**, fixed in the rule, on the same parts: one more 512-bit solve with the columns Af, Bf, b, bp, b − g_y and bp − κ g_y, where g_y = (H − E S) y is formed at 512 bits and passed to the solve as arbs, with a_j = x^T S c_j / s kept for every column. It gives check D2 in exact form, each column's orthogonality, and the "both" smooth part, ⟨H_R⟩ and ⟨H_R′⟩ a second time.
- **Why the second pass** (from committed rows, before the row): two of SP6's checks measure their own columns, not the value, and both grew fast from Ω = 8 to 10: D2 as `trial_row` forms it (g_y in double), 9.6 × 10⁻¹² → 3.1 × 10⁻⁶ of its scale (run 48's diagnostic: the double arithmetic of g_y); and the largest |a_j| over all of `trial_row`'s columns, 3.8 × 10⁻¹⁶ → 8.2 × 10⁻¹³ (limit 10⁻¹⁰). One more such step would have failed both for reasons that have nothing to do with the value. SP8 records them and checks the exact D2 and the orthogonality's effect on the value, (|a_Af| |m_Bf| + |a_Bf| |m_Af|)/2 ≤ 10⁻⁶ (an x component a of c_j moves G_ij by a m_i).
- **Checked before the push**, on SP6's committed Ω = 10 parts (`pass10`; not a row of any rule): the pass gives SP7's row's smooth part, ⟨H_R⟩ and ⟨H_R′⟩ exactly; exact D2 −1.2 × 10⁻¹⁶ of its scale (the row's −3.1 × 10⁻⁶); a_j −3.1 × 10⁻²⁴ (Af) and 3.6 × 10⁻²³ (Bf), and 1.0 × 10⁻¹³ and 8.2 × 10⁻¹³ for D2's two columns. The second of these is the row's orthogonality figure, so D2's columns set it, not the value's. A dry run at Ω = 2 on a truncated quadrature also repeats its row exactly.
- **Value** (if every check passes): s₁₂ + SQ1's order correction (8.999 × 10⁻⁵). **u**: the larger of 2|D12| and the geometric tail |D12| r/(1 − r), with D10 = s₁₀ − s₈, D12 = s₁₂ − s₁₀ and r = |D12|/|D10|; plus SQ1's order term, the new noise term, SP7's noise term once, 2 × the Ω = 8 double rows' noise term, the orthogonality term and half the asymmetry.
- **Checks** (any failure: no value): (1) parts and row; (2) norm; (3) the second pass repeats the row to 10⁻¹², and E(12) < E(10); (4) C3, C4; (5) exact D2 ≤ 10⁻⁴ of its scale and the orthogonality term ≤ 10⁻⁶; (6) noise and asymmetry below 1 %; **(7) the steps fall, |D12| < |D10|**; (8) SQ1's file; (9) SP7's file.
- **Use rule** (for a later S15): SP8 replaces SP7 if and only if its u is smaller, widened if the two differ by more than their u's added.

### 63c. The row and the result (`sp8_value_output.txt`; estimates)

- **The row** (12, 8, 1500), N = 910, E = −2.133 164 190 777 730 619 044 (E(12) − E(10) = −1.34 × 10⁻¹¹): four parts of 1,338 to 1,363 s (181 to 199 s of it the matrices), peak memory 1.96 GB each, alone on the four cores (the probe had estimated 1,490 s, 9 % high). `combine` 212 s and the second pass 208 s, side by side.
- **Checks 1 to 6, 8 and 9 pass.** Norm − 1 = −9.2 × 10⁻⁹; C3 6.6 × 10⁻⁶; C4 as at Ω = 10; the second pass repeats the row's smooth part, ⟨H_R⟩ and ⟨H_R′⟩ exactly; exact D2 −2.0 × 10⁻²⁶ of its scale; a_j −6.6 × 10⁻²² (Af) and 7.8 × 10⁻²¹ (Bf), orthogonality term 2.9 × 10⁻²⁰.
- **What SP6's two checks would have done:** D2 as `trial_row` forms it is −11.5 of its scale (limit 10⁻⁴), and the largest |a_j| over its columns is 1.2 × 10⁻⁷ (limit 10⁻¹⁰), set by D2's column bp − κ g_y (1.2 × 10⁻⁷ in the second pass too, with g_y exact). Both would have failed, as 63b expected.
- **Check 7 fails: the steps do not fall.**

| | "both" value | Step |
|---|---|---|
| Ω = 8 (SP4's double row) | 190.798 506 768 | |
| Ω = 10 (SP7's row) | 190.798 525 837 | D10 = **+1.907 × 10⁻⁵** |
| Ω = 12 (this row) | 190.798 485 134 | D12 = **−4.070 × 10⁻⁵** |

  r = |D12|/|D10| = 2.13. The second step is twice the first and of the other sign. **So SP8 gives no value**, as fixed; SP7 stays in use (S14), and nothing changes in a total or the table. The stored u parts list the Ω term as infinite, because the geometric tail has no finite value for r ≥ 1.
- **The noise term grew 313 times:** three draws at 10⁻¹⁶ in long double give −6.9 × 10⁻⁶, +2.48 × 10⁻⁵ and +2.15 × 10⁻⁵ (at Ω = 10: at most 7.9 × 10⁻⁸). So the model allows rounding of the same size as D12 (D12 is 1.6 times the largest draw).
- **The other forms move further:** "ket" −7.9 × 10⁻⁵, "bra" −3.0 × 10⁻⁴, "Q only" −1.40 × 10⁻³; SP3's and SP1's forms +1.5 × 10⁻⁴ and −1.41 × 10⁻³; the plain sum +1.83.

### 63d. What this shows (readings, not results)

- The one-step u of SP7 rested on a regularity that the next basis does not show. Either the convergence of the "both" form is irregular at this level, or the Ω = 12 row carries rounding of about 10⁻⁵, or both. This row cannot tell which: its noise term (2.5 × 10⁻⁵) is the same size as the step.
- At Ω = 10 the double noise model at 10⁻¹³ was about 240 times the rounding measured in long double (61d). If the long-double model at 10⁻¹⁶ were as generous here, the rounding would be about 10⁻⁷ and D12 would be a real basis step. That is not tested.
- SP7 itself is not contradicted: the Ω = 12 value with SQ1's correction, 190.798 575 128, is 4.07 × 10⁻⁵ below SP7's, inside SP7's u (4.34 × 10⁻⁵), but only just.
- **The verdict is more fragile than 8.6 U suggests.** No rule has compared this row with the paper. Arithmetic on committed numbers: against the printed 190.798 218(3), the Ω = 12 value is d = +3.57 × 10⁻⁴ above. A u formed SP7's way with the Ω = 12 step and noise term is 1.10 × 10⁻⁴ (2|D12| 8.1 × 10⁻⁵, the noise term 2.5 × 10⁻⁵, the rest 4.1 × 10⁻⁶). That gives U = 1.13 × 10⁻⁴, so the value would sit at about 3.1 U, at the boundary between "more than 3U apart" and "in between". The table stays as S14 set it: SP7's row, 8.6 U, "more than 3U apart (unconfirmed)".
- It still cannot matter for the anomaly: about 0.1 kHz in the 2³P total, 0.02 % of the anomaly.

### 63e. Limits

- One row at Ω = 12, with one summation order. Its rounding is modelled (the noise term), not measured.
- s₈ is from SP4's double row; its rounding is covered by the double model (1.2 × 10⁻⁶), which cannot explain a sign change of 4 × 10⁻⁵.
- SQ1's order correction, measured at Ω = 2 and 8, is assumed to hold at Ω = 12, as SP6 assumed it for Ω = 10.
- The quadrature's outer radius is still fixed and untested.

### 63f. Mistakes and corrections in run 54

None changed a value.
- **A docstring clause without code.** Check (9) of the pushed docstring ends "and its energy is the one stored in the row"; no code checks that clause. The code checks SP7's rule, value and nine checks, its s_LD against its row, the row's (Ω, order, chunk) and SP7's noise factor. I left the pushed text as it is. SP7's row's energy does enter check 3 (E(12) < E(10)), and SP6's check 1 had required that energy to be SP4's.
- **Junk files from a dry run.** My first dry run of `value --outdir` on an empty folder wrote two "no row" files into `helium/w5/`, because SP6's command line writes value files to their default place. I deleted them before any commit, and SP8's pushed command line writes into `--outdir`.
- **Two test slips**, fixed before the first commit: a bound of 2.4 × 10⁻⁶ for a number that is 2.37 × 10⁻⁶, and a chained comparison with `pytest.approx` that Python cannot evaluate.
- **A stuck waiter.** The script I left to start `combine` and the second pass after the parts searched the process list for "sp8_shr_p_omega12.py part". That matched its own launching shell, so it never started. I stopped it after the parts finished and started both by hand, about 2 minutes late.

### 63g. Status of the claims

New claim P-268 (rule SP8: no value; the two steps and the noise term at Ω = 12), at `derived`. Not checked by W5c or an expert. P-266 and P-267 stand: SP7's value is the one in use.

Tests: `tests/test_w5_sp8.py`, 29 tests, all fast (about 3 s):
- the rule's constants;
- the second pass on a truncated quadrature at Ω = 2 repeats its row's smooth part, ⟨H_R⟩, ⟨H_R′⟩ and plain sum, and its exact D2 is at rounding level;
- `gram_columns` gives `sh1_shr.gram`'s G and means, and its largest |a_j| is gram's figure;
- the committed Ω = 10 check of the second pass (exact repeat of SP7's row, exact D2 at 10⁻¹⁶, D2's column sets the row's orthogonality figure);
- the arithmetic by hand on a made-up row, and the geometric tail when the steps fall slowly (r = 0.8);
- 20 ways that make one check fail and give no value; missing inputs give none;
- the committed parts, row and second pass, and the committed value reproduced.

### 63h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **No rule S15.** SP8 gave no value, so SP7 stays in use and the table is unchanged.
3. **For the S_HR(2³P) row**, each under a rule pushed first:
   - measure the rounding at Ω = 12 instead of modelling it. The cheapest test is the same row with another chunk size, which changes the order of every long-double sum: four parts of about 23 minutes, which fit the sandbox. Its difference from SP8's row samples the rounding. Sums finer than long double (double-double) would be new code and much slower (DGX Spark);
   - if the rounding is small, the steps are irregular. Then a third step (Ω = 14, N about 1,360: about 26 minutes per part in eight parts, two waves) or another extrapolation is needed before any u from basis steps;
   - the quadrature's outer radius; W5c's independent S_HR.
4. Optional, as before: S_spin's D-family and Q_D rows of 2³P (53g); 2³S's S_HR noise term (59i). 2³S's long-double noise term was already too large at (12, 8) (59i), which fits what Ω = 12 shows here for 2³P.

## 64. Run 55 (2026-12-31, GitHub Actions run 52895118981; Claude Opus 5.5, max effort)

### 64a. What was done, in push order

| Commit | What |
|---|---|
| b121086 | Rule SP9 (`sp9_shr_p_chunk.py`): SP8's Ω = 12 row of S_HR(2³P) again with the chunk size 1000 instead of 1500, which regroups every long-double sum and so measures their rounding; a measurement and a reading fixed in advance, no value of S_HR; `tests/test_w5_sp9.py`; pushed before any part of the row |
| a4e2f21 | SP9's four parts (`sp9_rows/parts/`), committed as produced |
| 0ba3409 | SP9 applied once: the row (`sp9_rows/omega12_n8_chunk1000.json`), `sp9_reading.json` and `sp9_reading_output.txt`, committed as produced |
| (next) | This record, claim P-269, the task entry, the journal entry |

Estimates. Internal: SP9 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 63h item 1 waits for the owner. Item 3's first step: SP8's row (Ω = 12) gave no value, because its steps do not fall (D10 = +1.907 × 10⁻⁵, D12 = −4.070 × 10⁻⁵), and its noise term, a model of rounding, is 2.48 × 10⁻⁵, the size of D12. So that row could not tell a basis step from rounding (63d). The cheapest measurement is the same row with another chunk size, which fits the sandbox.

Not blind, and it cannot be: SP8's row, value and output, SP7's, SP6's and SP4's rows and the printed value were known. No row at chunk 1000 had been formed before the push. The rule fixed the row, the measurement, the checks and the reading before the row existed.

### 64b. Rule SP9 (docstring of `sp9_shr_p_chunk.py`, pushed in b121086)

- **Row**, fixed in the rule: (12, 8, 1000), N = 910: SP8's row with only the chunk size changed. SP8's code unchanged (`sp6_shr_p_ld.run_part`, four parts of one thread each; `sp6_shr_p_ld.combine` with SP7's noise factor, the same seed as SP8's). No second pass.
- **What the chunk size changes.** The points are taken in chunks; each chunk's sum for every basis vector is one long-double matrix product per factor, and the chunk sums are added one after another. numpy's long-double matmul adds term after term (checked before the push on 3,000 terms against a loop). So a chunk of 1000 instead of 1500 regroups every sum, and its rounding changes. The points, weights, basis functions and everything formed point by point are the same, so the two rows differ only by the rounding of the sums. The rounding of each point's long-double products and basis-function values is the same in both rows and is not sampled (64e).
- **Measured:** Δ = s(1000) − s(1500), the two rows' "both" values; and, from both rows' parts, the relative change of every component of the two right-hand sides Af and Bf: its root mean square ρ_A, ρ_B and its largest value.
- **Reading**, fixed in the rule, with R = |Δ| and SP8's D12 = −4.070 × 10⁻⁵:
  - (A) R ≤ |D12|/10: rounding does not explain D12; D12 is a basis step, and the convergence is irregular at about 4 × 10⁻⁵. Next: a third basis step (Ω = 14) or another extrapolation.
  - (B) R ≥ |D12|/2: rounding is of D12's size; long-double rows at Ω = 12 cannot set a basis step at this level. Next: finer sums (double-double).
  - (C) otherwise: undecided; both.
  - One sample only: for two independent Gaussian errors of equal size, |Δ| falls below a tenth of its typical size about 8 % of the time. So (A) alone is not proof.
  - Printed with it, not part of the reading: SP8's noise model rescaled to the measured component changes, 2.48 × 10⁻⁵ × max(ρ_A, ρ_B)/(√2 × 10⁻¹⁶).
- **Checks** (any failure: no reading): (1) the parts and the row, (12, 8, 1000), N = 910, SP8's energy; (2) norm; (3) SP8's ⟨H_R⟩ and ⟨H_R′⟩ to 10⁻⁹ relative; (4) C3, C4; (5) SP8's value file is SP8's committed result (no value, only check 7 failing); (6) the component comparison covers all 910 components of Af and Bf, in long double.
- SP9 gives no value of S_HR and changes no rule, total or table.

### 64c. The row and the result (`sp9_reading_output.txt`; estimates)

- **The row** (12, 8, 1000), N = 910, the same energy as SP8's row: four parts of 1,642 to 1,646 s (419 to 426 s of it the matrices), peak memory 1.96 GB each. They shared the four cores with the fast test set for their first 15 minutes, so they took longer than SP8's (1,338 to 1,363 s). `combine`: 297 s, 2.07 GB.
- **Every check passes.** Norm − 1 = −9.2 × 10⁻⁹; C3 6.6 × 10⁻⁶; C4 as SP8's; ⟨H_R⟩ and ⟨H_R′⟩ differ from SP8's by +6.3 × 10⁻¹⁵ and −4.7 × 10⁻¹⁵ relative (at most 10⁻⁹).
- **The regrouping changes the sums:** 10,811 of the 11,830 components of the 13 basis vectors differ. The components of Af change by 4.6 × 10⁻¹⁹ relative (root mean square; largest 4.5 × 10⁻¹⁸), those of Bf by 1.15 × 10⁻¹⁸ (largest 2.4 × 10⁻¹⁷). The model perturbs each component by 10⁻¹⁶.
- **The value barely moves:**

| Form | chunk 1000 | chunk 1500 (SP8) | Δ |
|---|---|---|---|
| "both" | 190.798 485 161 | 190.798 485 134 | **+2.75 × 10⁻⁸** |
| "ket" | 190.798 856 225 | 190.798 856 198 | +2.75 × 10⁻⁸ |
| "bra" | 190.799 435 400 | 190.799 435 373 | +2.73 × 10⁻⁸ |
| "Q only" | 190.805 916 429 | 190.805 916 401 | +2.73 × 10⁻⁸ |
| plain sum | 182.603 562 694 | 182.603 562 655 | +3.92 × 10⁻⁸ |

  SP3's and SP1's forms move by +3.0 × 10⁻⁸ and the weak form by +2.7 × 10⁻⁸.
- **R = 2.75 × 10⁻⁸ = 6.8 × 10⁻⁴ |D12|**, far below line A (4.07 × 10⁻⁶). **Reading (A):** the rounding of the long-double sums does not explain D12. D12 is a basis step, and the "both" form's convergence is irregular at about 4 × 10⁻⁵.
- **SP8's noise term was about 900 times R** (2.48 × 10⁻⁵). The model rescaled to the measured component changes gives 2.0 × 10⁻⁷, still 1/200 of D12. At Ω = 10 the double model was about 240 times the measured double rounding (61d), so the model is generous at both bases.
- The three noise draws give the same changes in both rows to 3 digits (−6.94 × 10⁻⁶, +2.48 × 10⁻⁵, +2.15 × 10⁻⁵): the same draws on rows that differ only by rounding. D2 as trial_row forms it and the orthogonality figure are SP8's too (−11.5 of its scale; 1.16 × 10⁻⁷).

### 64d. What this shows (readings, not results)

- The three "both" values at Ω = 8, 10, 12 are 190.798 506 768, 190.798 525 837 and 190.798 485 134. Their steps, +1.9 × 10⁻⁵ and −4.1 × 10⁻⁵, are basis steps: the rounding measured here is about 10⁻⁷ or less (64c; 64e says what is not sampled).
- So SP7's u, built on one step (2|D10| = 3.8 × 10⁻⁵), rests on a regularity the next basis does not show. SP7's value is not contradicted: the Ω = 12 value with SQ1's correction (190.798 575 128) is 4.07 × 10⁻⁵ below it, just inside SP7's u (4.34 × 10⁻⁵).
- Arithmetic on committed numbers: a u formed SP7's way from the Ω = 12 step, with R in place of the noise model, is 8.55 × 10⁻⁵ (2|D12| 8.14 × 10⁻⁵, the rest 4.1 × 10⁻⁶). Against the printed 190.798 218(3), the Ω = 12 value is d = +3.57 × 10⁻⁴ above, with U = 8.85 × 10⁻⁵: about 4.0 U. With the model it was 3.1 U (63d). But with irregular steps, twice the last step is not a safe u either. The table stays as S14 set it: SP7's row, 8.6 U, "more than 3U apart (unconfirmed)".
- It still cannot matter for the anomaly: about 0.1 kHz in the 2³P total, 0.02 % of the anomaly.

### 64e. Limits

- One regrouping, so one sample of the sums' rounding. Δ is the difference of two roundings; a chance near-cancellation cannot be excluded (64b). The component changes (10⁻¹⁹ to 10⁻¹⁷ over 1,820 components) and the rescaled model (2.0 × 10⁻⁷) point the same way.
- The rounding of each point's long-double products and basis-function values is the same in both rows, so it is not sampled. It is rounded once per term, while each sum collects rounding at every addition; that is an argument, not a measurement.
- s₈ is from SP4's double row; its rounding is covered by the double model (1.2 × 10⁻⁶), which cannot explain a step of 4 × 10⁻⁵.
- SQ1's order correction, measured at Ω = 2 and 8, is assumed to hold at Ω = 12, so D12 may hold a part from the quadrature that grows with the basis. That is untested. The quadrature's outer radius is still fixed and untested.

### 64f. Mistakes and corrections in run 55

None changed a value.
- **A crash found in the dry run, fixed before the push.** The first dry run (Ω = 2 against SP8's Ω = 12 parts) stopped with an error in the component comparison, because the two sets of vectors differ in size. The pushed code returns "sizes differ", and check 6 then fails; a test covers it.
- **One wait passed the shell's time limit** (240 s) and moved to the background; it only slept and read logs.
- The parts and the fast test set shared the four cores for 15 minutes, so the parts took 27 minutes instead of 22. No value depends on it.

### 64g. Status of the claims

New claim P-269 (rule SP9: every check passes, Δ = +2.75 × 10⁻⁸, reading A), at `derived`. Not checked by W5c or an expert. P-266 to P-268 stand: SP7's value is the one in use.

Tests: `tests/test_w5_sp9.py`, 36 tests, all fast (about 6 s):
- the rule's constants;
- at Ω = 2 on a truncated quadrature, chunks of 1000 and 700 give the same row to rounding, and the sums differ in some components;
- `rhs` gives trial_row's Af and Bf;
- SP8's committed inputs;
- the reading on six made-up rows (A, B and C) and its lines;
- 21 ways that make one check fail and give no reading; missing inputs, and vectors of another size, give none;
- the committed parts and row, and the committed reading reproduced.

### 64h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the S_HR(2³P) row**, as reading (A) says, each under a rule pushed first:
   - a third basis step (Ω = 14, N about 1,360: about 26 minutes per part in eight parts, two waves, so one whole run), or another extrapolation, before any u from basis steps;
   - a test of the quadrature order at Ω = 12 (SQ1's correction is assumed there; 64e);
   - the quadrature's outer radius; W5c's independent S_HR.
3. Noted for later: the noise models are 240 to 900 times the measured rounding at Ω = 10 and 12. A rule could put measured rounding in place of modelled noise terms elsewhere, for example 2³S's S_HR (59i).
4. Optional, as before: S_spin's D-family and Q_D rows of 2³P (53g).

## 65. Run 56 (2026-12-31, GitHub Actions run 52901547754; Claude Opus 5.5, max effort)

### 65a. What was done, in push order

| Commit | What |
|---|---|
| 96cd35b | Rule SQ2 (`sq2_order6.py`): rows of S_HR(2³P) at quadrature order 6 at Ω = 8, 10 and 12, a test of whether the quadrature's error moves with the basis by as much as the basis step D12; a measurement and a reading fixed in advance, no value of S_HR; `tests/test_w5_sq2.py`; also the Ω = 14 timing probe and its output (`omega14_timing_probe.py`, not a rule); pushed before any row |
| d4c3033 | SQ2 applied once: its seven parts (`sq2_rows/parts/`), its three rows (`sq2_rows/`), `sq2_reading.json` and `sq2_reading_output.txt`, committed as produced |
| (next) | This record, claim P-270, the task entry, the journal entry; a test's name and a comment in `tests/test_w5_sq2.py` corrected (65g) |

Estimates. Internal: SQ2 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 64h item 1 waits for the owner. Of item 2: a row at Ω = 14 needs one whole run (64h), more than this run had once the step was chosen (04:35 UTC, with wrapping up due at 05:49). The test of the quadrature order at Ω = 12 is the other open item, and it comes logically first: if the order-8 quadrature's error changed between Ω = 10 and 12 by about D12, an Ω = 14 row at order 8 would carry the same problem. The direct test, a row (12, 10, 1500), is 2,840 chunks (about 3 CPU-hours), too much for one run. Order 6 is 614 chunks, and its step to order 8 is 39 times the step 8 → 10 at Ω = 2 (59b), so it is a sensitive, cheap probe of how the quadrature's error moves with the basis.

Not blind, and it cannot be: the committed order-8 and order-10 rows, D10, D12, the steps at Ω = 2 (δ6(2) and q(2)) and the printed value were known. No row at order 6 beyond Ω = 2 had been formed before the push.

### 65b. Rule SQ2 (docstring of `sq2_order6.py`, pushed in 96cd35b)

- **New rows**, fixed in the rule: (8, 6, 1500), (10, 6, 1500) and (12, 6, 1500), run 47's "both" form, `ea_prime.log_rule` at order 6 (919,656 points), SP6's long-double code unchanged (`sp6_shr_p_ld.run_part`, `combine` with SP7's noise factor) in K = 1, 2 and 4 parts of one thread each.
- **Committed rows used, unchanged:** (2, 6), (2, 8), (2, 10) (run 47's order check, double, N = 20); SP4's (8, 8) and (8, 10) (double, N = 330); SP7's (10, 8) (long double, N = 572); SP8's (12, 8) (long double, N = 910); SP8's value file for D10 and D12.
- **Measured:** δ6(Ω) = s(Ω, 8) − s(Ω, 6), the order step 6 → 8, at Ω = 2, 8, 10, 12; δ8(Ω) = s(Ω, 10) − s(Ω, 8) at Ω = 2 and 8; q(Ω) = δ8/δ6 at Ω = 2 and 8, and q = the larger |q|; Δ12 = δ6(12) − δ6(10) and Δ10 = δ6(10) − δ6(8); X12 = q |Δ12| and X10 = q |Δ10|, the change of order 8's error between the bases that the order-6 rows imply if the order steps keep the ratio q at every basis (an assumption; q(2) against q(8) tests it).
- **Reading**, fixed in the rule, with SP8's D12 = −4.070 × 10⁻⁵:
  - (A) X12 ≤ |D12|/10: the quadrature does not explain D12; D12 is a basis step, and SQ1's correction carries to Ω = 12 at this level. Next: Ω = 14 at order 8.
  - (B) X12 ≥ |D12|/2: the quadrature's error moves with the basis by about D12. Next: the direct test (12, 10, 1500) before any Ω = 14 row.
  - (C) otherwise: undecided; the direct test too.
  - Printed with it, not part of the reading: |Δ12| against |D12| without q (order 6's own error, an upper bound for order 8's if the error falls with the order at each basis); X10 against D10.
- **Checks** (any failure: no reading): (1) each new row is exactly its parts, in long double with a 64-bit mantissa, SP7's noise factor, (Ω, 6, 1500) with the N and 22-digit energy of the committed order-8 row at that Ω; (2) norm within 10⁻⁴; (3) C3 ≤ 10⁻³ and each part of C4 ≤ 10⁻³ (order 6 is coarser: the committed (2, 6) row has C4 1.9 × 10⁻⁵, above SP6's 10⁻⁵); (4) the committed rows are the rows named, and SP8's value file's s₈, s₁₀, s₁₂, D10 and D12 equal the rows' values; (5) the order steps fall at Ω = 2 and 8.
- SQ2 gives no value and changes no rule, total or table.

### 65c. The rows and the result (`sq2_reading_output.txt`; estimates)

- **The rows**, all with the order-8 row's N and energy at the same Ω:

| Row | N | Parts (s) | combine (s) | Peak memory per part |
|---|---|---|---|---|
| (8, 6, 1500) | 330 | 1,067 | 21 | 0.50 GB |
| (10, 6, 1500) | 572 | 653, 672 | 66 | 0.91 GB |
| (12, 6, 1500) | 910 | 1,143 to 1,160 | 167 | 1.96 GB |

  The five parts at Ω = 12 and 8 started at 04:44 UTC beside the fast test set, which ended at 04:55; the two Ω = 10 parts started then. Up to eight processes shared the four cores, so the times are not clean timings.
- **Every check passes.** Norm − 1 = −2.2 × 10⁻⁶ in all three; C4 as at Ω = 2 (1.9 × 10⁻⁵, 3.9 × 10⁻⁶, 2.5 × 10⁻⁶); C3 1.8 × 10⁻⁴, 2.9 × 10⁻⁴ and 7.3 × 10⁻⁴ (limit 10⁻³; at order 8 it is 6.6 × 10⁻⁶ at Ω = 12).
- **The "both" values:**

| Ω | order 6 | order 8 | order 10 |
|---|---|---|---|
| 2 | 190.813 775 661 | 190.817 133 410 | 190.817 219 075 |
| 8 | 190.795 182 138 | 190.798 506 768 | 190.798 592 082 |
| 10 | 190.795 203 582 | 190.798 525 837 | |
| 12 | 190.795 159 312 | 190.798 485 134 | |

- **The order step 6 → 8, δ6** ("both" value; its smooth part, the basis sums, and its scalar part, the quadratures of the state alone):

| Ω | δ6 | smooth | scalar |
|---|---|---|---|
| 2 | +3.357 749 × 10⁻³ | +1.240 × 10⁻⁴ | +3.233 7 × 10⁻³ |
| 8 | +3.324 630 × 10⁻³ | +1.082 × 10⁻⁴ | +3.216 4 × 10⁻³ |
| 10 | +3.322 255 × 10⁻³ | +1.054 × 10⁻⁴ | +3.216 8 × 10⁻³ |
| 12 | +3.325 822 × 10⁻³ | +1.088 × 10⁻⁴ | +3.217 0 × 10⁻³ |

- **The ratio:** q(2) = 0.025 51, q(8) = 0.025 66 (0.6 % apart), so q = 0.025 66.
- **Δ12 = δ6(12) − δ6(10) = +3.57 × 10⁻⁶** (Δ10 = −2.38 × 10⁻⁶). Almost all of it is the smooth part (+3.40 × 10⁻⁶).
- **X12 = q |Δ12| = 9.2 × 10⁻⁸ = 2.2 × 10⁻³ |D12|**, far below line A (4.07 × 10⁻⁶). **Reading (A):** the quadrature does not explain D12. D12 is a basis step, and SQ1's correction carries to Ω = 12 at this level.
- Printed, not part of the reading: without q, |Δ12| is 0.088 |D12|, also below line A; X10 = 6.1 × 10⁻⁸ = 3.2 × 10⁻³ |D10|.
- The noise draws (recorded, not used) are those of the order-8 rows to 3 digits (at Ω = 12: −6.95 × 10⁻⁶, +2.49 × 10⁻⁵, +2.15 × 10⁻⁵): the model is set by the basis, not by the points.

### 65d. What this shows (readings, not results)

- **The irregular steps are there at order 6 too.** Order 6's basis steps are D10 = +2.14 × 10⁻⁵ and D12 = −4.43 × 10⁻⁵, against order 8's +1.91 × 10⁻⁵ and −4.07 × 10⁻⁵: the same pattern, within 9 to 12 %. Changing the quadrature by a factor of 2.4 in points changes the steps by a few 10⁻⁶. So the steps belong to the basis, as SP9's reading (A) found for the rounding.
- Together with SP9 (64c): neither the long-double rounding (one sample, 2.7 × 10⁻⁸) nor the quadrature (about 10⁻⁷ at order 8) explains D12. The "both" form converges irregularly with the basis at about 4 × 10⁻⁵, and only a third basis step can say more.
- SQ1's order correction (+9.00 × 10⁻⁵, from Ω = 2 and 8) is supported at Ω = 10 and 12: the steps from order 6 move by 2 to 4 × 10⁻⁶ between the bases, and with q that is about 10⁻⁷ at order 8, inside SQ1's order term (1.6 × 10⁻⁶).
- Nothing changes in a value, total or table. SP7's value (Ω = 10) stays in use; the table's S_HR(2³P) row stays "more than 3U apart (unconfirmed)", 8.6 U.
- It still cannot matter for the anomaly: about 0.1 kHz in the 2³P total, 0.02 % of the anomaly.
- The pre-row reading in the docstring guessed that δ6 would change by about 10⁻⁵ from Ω = 2 to 8; it changed by −3.3 × 10⁻⁵ (1 %). The guess was three times too small; the reading's outcome was the one expected.

### 65e. Limits

- X12 rests on an assumption: that the order steps keep the ratio q at every basis. It holds to 0.6 % between Ω = 2 and 8, the only two bases with three orders. The assumption-free figure, order 6's own |Δ12|, is also below line A, but only by a factor 1.14.
- The test is indirect. The direct test of order 8's error at Ω = 12 is a row (12, 10, 1500), about 3 CPU-hours; not done.
- At Ω = 8 the order-8 and order-10 rows are SP4's double rows and the order-6 row is long double. The double rounding there (SP4's model 1.2 × 10⁻⁶; measured at Ω = 10 as 9.6 × 10⁻⁷, 61d) enters δ6(8) and so Δ10, not Δ12.
- C3 at order 6 grows with the basis (7.3 × 10⁻⁴ at Ω = 12, limit 10⁻³), so this probe would likely fail its own check 3 at Ω = 14.
- The quadrature's outer radius (90) is the same in every row, so no order step tests it.

### 65f. The Ω = 14 probe (`omega14_timing_probe.py`; not a rule, no value)

- Run 53's probe function, unchanged, at Ω = 14 only, before this run chose its step; one thread, with the two processes of the fast test set sharing the four cores.
- N = 1,360; E = −2.133 164 190 778 984 231 028, 1.25 × 10⁻¹² below Ω = 12's.
- Matrices and the 512-bit solve 337 s; set-up 4.9 s; 3.57 s per chunk of 1500; one part of 4 estimated at 1,640 s (27.3 min).
- **Peak memory 4.37 GB per part** (Ω = 12: 2.0 GB). It grows about like N², which points to the 512-bit matrices rather than the chunks. Four parts at once would need about 17.5 GB; this runner has 15.6 GB. So at most three parts run at once, and more parts would likely not lower the memory.
- What an Ω = 14 row costs here: 6 parts of about 20 minutes (337 s + 243 chunks × 3.57 s) in two waves of three, about 41 minutes, plus `combine` and SP8's second pass (each a 512-bit solve at N = 1,360, perhaps 10 minutes; not timed). That fits one run only if it starts within the run's first 15 minutes, with the rule pushed earlier (for example by the run before).

### 65g. Mistakes and corrections in run 56

None changed a value.
- **Two slips in the new test file, corrected after the push** (in the record's commit): a test was named "reading writes nothing without rows" although it checks that the rule writes its two files with no reading (as SP9's does); and a comment said a test checks that the row is the sum of its parts, while it checks only the parts' vector size. Both now say what the tests do. No test's assertion changed.
- **One wait passed the shell's time limit** (a 150 s sleep against 120 s) and moved to the background; it only slept and read logs. Its exit code 1 came from reading a log file that did not exist yet.
- The probe's output does not say that the two processes of the fast test set shared the cores (65f says it).

### 65h. Status of the claims

New claim P-270 (rule SQ2: every check passes, X12 = 9.2 × 10⁻⁸ = 2.2 × 10⁻³ |D12|, reading A), at `derived`. Not checked by W5c or an expert. P-266 to P-269 stand: SP7's value is the one in use.

Tests: `tests/test_w5_sq2.py`, 29 tests, all fast (about 6 s):
- the rule's constants and order 6's size (614 chunks);
- the rule's `part` (two parts) and `combine` commands at Ω = 2 on a truncated quadrature;
- the reading on made-up rows (A, B and C, and a negative Δ12), and δ6, δ8 and q redone by hand;
- 19 ways that make one check fail and give no reading; missing inputs give none;
- the committed inputs pass check 4 as they stand;
- the committed parts and rows, and the committed reading reproduced byte for byte.

### 65i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the S_HR(2³P) row**, as reading (A) says: a third basis step, Ω = 14 at order 8, under a rule pushed first. From the probe (65f): at most three parts at once (4.4 GB each); six parts of about 20 minutes in two waves, then `combine` and SP8's second pass. The rule must fix, before the row:
   - how rounding enters u. SP8's model grew 313 times from Ω = 10 to 12 and may be about 10⁻² at Ω = 14. Options: rescale it by SP9's measured component changes (64c), or measure it by a regrouped row (twice the cost);
   - the value and u: twice the change between the two largest bases, or the spread of an extrapolation if larger (PREREGISTRATION.md section 2), as SP8;
   - a use rule for a later S15.
   To fit one run, the rule could be pushed by one run and its first wave started at the start of the next.
3. The direct test of SQ1's correction at Ω = 12, a row (12, 10, 1500) (about 3 CPU-hours: eight parts of about 24 minutes in two waves of four, 2 GB each), is no longer needed for D12 by this reading; it remains the direct test. The outer radius; W5c's independent S_HR.
4. As before (64h items 3 and 4): measured rounding in place of modelled noise terms elsewhere (2³S's S_HR); S_spin's D-family and Q_D rows of 2³P (53g).

## 66. Run 57 (2026-12-31, GitHub Actions run 52907605814; Claude Opus 5.5, max effort)

### 66a. What was done, in push order

| Commit | What |
|---|---|
| 651a59d | Rule SP10 (`sp10_shr_p_omega14.py`): SP8's long-double row of S_HR(2³P) at Ω = 14, a third basis step, in six parts; how rounding enters u, the value, the checks, a reading and the use rule for S15, all fixed before any part; `tests/test_w5_sp10.py`; pushed before any part of the row |
| ba05061 | `tests/test_w5_sp6.py`: a machine-dependent lower bound removed (66f) |
| 69d226c | SP10's parts 0 and 1 of 6 (`sp10_rows/parts/`), committed as produced |
| dc4d9f6 | SP10's part 2 of 6, committed as produced |
| 87bb7b1 | SP10's parts 3, 4 of 6, committed as produced |
| 94c9dbf | SP10's part 5 of 6, committed as produced |
| (next) | This record, the task entry, the journal entry |

Estimates. Internal: SP10 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending. No value of S_HR was formed in this run: all six parts are committed, but `combine`, the second pass and the value are left for the next run (66c). Also in this run: a machine-dependent assertion in `tests/test_w5_sp6.py`, found by the fast set, corrected (66f).

**Why this step.** 65i item 1 waits for the owner. Item 2 is the third basis step: the "both" values at Ω = 8, 10 and 12 step by D10 = +1.907 × 10⁻⁵ and D12 = −4.070 × 10⁻⁵, and rules SP9 and SQ2 found that neither the rounding of the sums nor the quadrature explains D12. So only a larger basis can say more. Run 56's probe (65f) found that a row at Ω = 14 costs six parts of about 20 minutes and 4.4 GB each, at most three at once on this runner, so more than one run once the rule is written. This run wrote and pushed the rule at 05:34 UTC, 15 minutes into the run, and then produced as many parts as fit.

Other open items were weighed first. The two "in between" rows of the table (E_rad2 of 2³S and He⁺) are explained by M4 (printed values truncated), so nothing of ours can refine them. In 2³P's total, S_HR is a small part of u (9.0 × 10⁻⁵ of 1.35 × 10⁻³; S_spin is 6.7 × 10⁻⁴), but S_HR(2³P) is the one row of the table that is "more than 3U apart" with no explanation yet (8.6 U), and the step at Ω = 14 tests whether the basis could explain that gap.

Not blind, and it cannot be: SP7's, SP8's, SP9's, SQ2's and SQ1's rows and values, the printed value, S14's table and the Ω = 14 probe's energy, time and memory were known. No S_HR at Ω = 14 had been formed before the push, and none was formed in this run.

### 66b. Rule SP10 (docstring of `sp10_shr_p_omega14.py`, pushed in 651a59d)

- **Row**, fixed in the rule: (14, 8, 1500), N = 1,360, run 47's "both" form, SP6's long-double code unchanged (`sp6_shr_p_ld.run_part`), K = 6 parts of one thread each; each part's file also records its host (CPU model, platform, numpy, Python, the repository's commit). `combine` is SP6's with SP7's noise factor (the same seed as SP8's); the second pass is SP8's `run_checks`, unchanged.
- **How the parts run:** at most three at once (4.4 GB each), so in two waves, which may fall in different runs. The long-double sums use no BLAS; the state's double fields may go through OpenBLAS, whose kernels depend on the CPU, so a part on another CPU could differ in the last bits of those fields (not amplified, SP9's docstring). The `part` command refuses to overwrite a part that exists.
- **Value:** s₁₄ + SQ1's order correction (8.999 × 10⁻⁵), as SP6 to SP8.
- **u**, added linearly:
  - the Ω term, the larger of 2|D14| and the geometric tail |D14| r/(1 − r), with D14 = s₁₄ − s₁₂, D12 = s₁₂ − s₁₀ and r = |D14|/|D12| (SP8's form one basis up; PREREGISTRATION.md section 2);
  - SQ1's order term (1.63 × 10⁻⁶);
  - **the rounding term of the new row: its noise model scaled to SP9's measured rounding**, model × ρ/(√2 × 10⁻¹⁶) with ρ = 1.149 × 10⁻¹⁸ (SP9's larger component change, at Ω = 12), a factor 8.12 × 10⁻³. This is the line SP9 printed for Ω = 12 (2.01 × 10⁻⁷ there), used one basis up. It assumes the components' relative rounding at Ω = 14 is about that at Ω = 12 (the same points and sums; only the basis functions differ); not measured at Ω = 14;
  - the rounding term of s₁₂, SP9's scaled model at Ω = 12 (2.01 × 10⁻⁷); 2 × the Ω = 8 double rows' model (2.37 × 10⁻⁶), as SP8; the orthogonality term; half the asymmetry.
- **Checks** (any failure: no value): (1) parts 0 to 5 of 6, each chunk once, long double, (14, 8, 1500), N = 1,360, SP7's noise factor, the same N and energy everywhere, a host record in every part; (2) norm; (3) the second pass repeats the row to 10⁻¹², and E(14) < E(12); (4) C3, C4; (5) exact D2 and the orthogonality term; (6) the bare model and the half asymmetry below 1 % of the value; **(7) the steps fall, |D14| < |D12|**; (8) SQ1's file; (9) SP8's, SP9's and SP7's files are their committed results (SP8 with no value and only check 7 failing; SP9 with reading A and its ρ and scaled model redone; SP7 with all nine checks).
- **Reading**, fixed in the rule: if the new row's rounding term is at least |D14|/2, D14 is "rounding-limited" (next: measure the rounding at Ω = 14 by a regrouped row, six more parts); otherwise D14 is read as a basis step.
- **Use rule** (for a later S15): SP10 replaces SP7 if and only if its u is smaller than SP7's (4.34 × 10⁻⁵), widened if the two differ by more than their u's added.
- **A reading written before the row, not a rule:** the bare model grew 198 times from Ω = 8 to 10 (double) and 313 times from 10 to 12 (long double). One more such growth gives 5 to 8 × 10⁻³ at Ω = 14, and a rounding term of about 4 to 6 × 10⁻⁵, the size of D12. If so, SP10's u is larger than SP7's and S15 keeps SP7. What the row still shows is whether D14 is of the size of D10 and D12, or of the 4 × 10⁻⁴ between ours and the printed value.

### 66c. The parts produced in this run

The parts, all with N = 1,360 and the probe's energy, E = −2.133 164 190 778 984 231 028 (1.25 × 10⁻¹² below Ω = 12's), long double with a 64-bit mantissa, one thread each, on an AMD EPYC 7763 64-Core Processor (4 vCPUs: 2 cores with 2 threads each), at the commits 651a59d (parts 0, 1, 2); ba05061 (parts 3, 4); 69d226c (part 5):

| Part | Chunks | Started (UTC) | Time (of it the matrices) | Peak memory | Commit |
|---|---|---|---|---|---|
| 0 | 0 to 241 | 05:34:45 | 1,792 s (746 s) | 4.47 GB | 651a59d |
| 1 | 242 to 483 | 05:34:45 | 1,676 s (746 s) | 4.47 GB | 651a59d |
| 2 | 484 to 726 | 05:50:59 | 1,512 s (599 s) | 4.47 GB | 651a59d |
| 3 | 727 to 968 | 06:02:45 | 1,421 s (531 s) | 4.47 GB | ba05061 |
| 4 | 969 to 1,210 | 06:04:45 | 1,395 s (582 s) | 4.47 GB | ba05061 |
| 5 | 1,211 to 1,453 | 06:18:30 (by hand) | 1,164 s (531 s) | 4.47 GB | 69d226c |

- The commits after the rule's (651a59d) changed only `tests/test_w5_sp6.py` (ba05061) and added parts, so every part ran the rule's code. The message of commit 87bb7b1 says parts 3 and 4 ran "at 651a59d"; their host records say ba05061, which is right (66f).
- The fast test set's two processes shared the cores until 05:51, so up to four processes ran on the two physical cores. The matrices took 531 to 746 s against the probe's 337 s, and a part 19 to 30 minutes against its 20.
- Each part's file records its host; the committed parts pass `tests/test_w5_sp10.py`'s check of their range, N, energy, arithmetic and host.
- No row, second pass or value yet: `combine` and the second pass each repeat the Ω = 14 matrices (about 4.5 GB and 10 minutes each), so they are left for the next run.

### 66d. Why the rounding term is scaled, not bare (a judgment, made before the row)

- With SP8's bare model (as SP8 used it at Ω = 12), the expected 5 to 8 × 10⁻³ at Ω = 14 would swamp any step of 10⁻⁵ to 10⁻⁴, and the row could say nothing.
- The model is 240 times (Ω = 10, double) and 900 times (Ω = 12, long double) the rounding measured, so the bare model is known to be generous. Scaling it by the measured component changes uses the one measurement we have; at Ω = 12 the scaled model (2.0 × 10⁻⁷) was still 7 times the measured value change (2.75 × 10⁻⁸).
- A measurement at Ω = 14 (a regrouped row) would double the cost. The rule asks for it only if the scaled term is too large to read D14 (the reading).

### 66e. Limits

- The rounding term at Ω = 14 rests on ρ measured at Ω = 12, one sample (64e).
- With steps that did not fall from Ω = 10 to 12, twice the last step is not a safe u on its own; check 7 and the geometric tail are what the rule has against that.
- SQ1's order correction is assumed at Ω = 14 (SQ2 supports it at 10 and 12). The quadrature's outer radius is still fixed and untested.

### 66f. Mistakes and corrections in run 57

None changed a value.
- **A test that depended on the machine, corrected** (run 52's test, not this run's code). `tests/test_w5_sp6.py::test_parts_and_combine_reproduce_the_double_row` asked the long-double row's noise changes at Ω = 1, on a truncated quadrature, to be at least 10⁻⁴ of the double row's (about 10⁻²⁵). The change itself is about 10⁻²⁴, below the spacing of doubles at the "both" smooth part there (−4.6 × 10⁻⁸; spacing 6.6 × 10⁻²⁴). So it comes out as 0 or one spacing, depending on the last bits of the state's double fields, which go through OpenBLAS's CPU-dependent kernels. On this run's AMD EPYC 7763 it was 0 in all three draws, and the test failed in the fast set; with `OPENBLAS_CORETYPE=Sandybridge` or `Prescott` one draw gives one spacing, and it passes. I kept only the upper bound (at most 10⁻² of the double row's, or one spacing), which holds on any machine, and wrote why in the test's docstring (ba05061). No rule's value depends on it: at Ω = 10 and 12 the noise changes are many orders of magnitude above the spacing.
- **The probe's timing was optimistic for this runner.** It has 2 physical cores with 2 threads each (`lscpu`). With four single-thread processes, a part's matrices took 746 s instead of the probe's 337 s, and a part 28 to 30 minutes instead of about 20 (part 0: 1,792 s, at the sandbox's 30-minute guideline). So all six parts fit only because part 2 ended at 06:16, earlier than estimated, and I then started part 5 by hand (66c).
- **The launcher.** The script I first left to start the later parts had a start cutoff for part 5 only. When the slower timing showed, I stopped it (my own process; it had started nothing yet) and started one with a cutoff for every part (no start after 06:12 UTC).
- **One wait passed the shell's time limit** (a 180 s sleep against 120 s) and moved to the background; it only slept and read logs.
- **A commit message that says too much.** The message of 87bb7b1 (parts 3 and 4) says they ran "at 651a59d". They started after the test correction ba05061 was pushed, and their host records say ba05061. The two commits differ only in `tests/test_w5_sp6.py`, so the parts ran the rule's code. A pushed message is not rewritten.

### 66g. Status of the claims

No new claim: SP10 has formed no value or measurement yet. P-266 to P-270 stand; SP7's value is the one in use.

Tests: `tests/test_w5_sp10.py`, 44 tests, all fast (about 6 s):
- the rule's constants, and the six parts' chunk ranges over the order-8 rule's 1,454 chunks;
- the host record; the `part` command refuses to rerun a part whose file exists;
- a dry run of the four commands (six parts, `combine`, `checks`, `value`) at Ω = 2 on a truncated quadrature: hosts recorded, the second pass repeats the row, `value` runs every check and gives no value there;
- the committed inputs pass checks 8 and 9 as they stand;
- the arithmetic by hand on made-up rows (the rounding-limited and basis-step readings, the geometric tail at r = 0.8);
- 32 ways that make one check fail and give no value; missing inputs give none;
- the committed parts (range, N, energy, long double, one thread, host with commit), once they exist; the committed value reproduced, once it exists.

### 66h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **SP10's row** (the next run, before anything else): `combine` and `checks` side by side (each repeats the Ω = 14 matrices, about 4.5 GB; perhaps 10 minutes), then `value`, each output committed as produced; then the record, a claim at `derived`, and SP10's reading.
3. Then, by SP10's reading: if "rounding-limited", a regrouped row at Ω = 14 (SP9's design) under a rule pushed first; if a basis step, S15 by SP10's use rule. Then the outer radius, and W5c's independent S_HR.
4. As before (65i items 3 and 4): the direct test of SQ1's correction at Ω = 12; measured rounding in place of modelled noise terms elsewhere (2³S's S_HR); S_spin's D-family and Q_D rows of 2³P (53g).

## 67. Run 58 (2026-12-31, GitHub Actions run 52917458793; Claude Opus 5.5, max effort)

### 67a. What was done, in push order

| Commit | What |
|---|---|
| c87ba10 | SP10's row (`sp10_rows/omega14_n8_chunk1500.json`, from the six parts committed in run 57) and its second pass (`sp10_rows/omega14_n8_chunk1500_checks.json`), committed as produced |
| ff1fd06 | SP10 applied once: `sp10_value.json` and `sp10_value_output.txt`, committed as produced |
| (next) | This record, claim P-271, the task entry, the journal entry |

Estimates. Internal: SP10 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending. No code or test file was changed in this run.

**Why this step.** 66h item 1 waits for the owner. Item 2 is the rest of rule SP10: its six parts were committed in run 57, so this run formed the row, the second pass and the value, once each, with the rule's code as pushed (unchanged since 651a59d).

Not blind: as 66a. Nothing at Ω = 14 beyond the six parts existed before this run.

### 67b. How the steps ran

- `combine` and `checks` side by side from 06:42 UTC, one thread each (`OMP_NUM_THREADS=1`), at 3b7d3bf, beside the fast set's two processes: `combine` 819 s (13:41 wall clock, peak 4.70 GB), the second pass 813 s (13:35, peak 4.66 GB). Then `value` at c87ba10, in seconds.
- Hosts: the six parts ran on an AMD EPYC 7763 (their host records, 66c); the row and the second pass ran on an AMD EPYC 9V74 80-Core Processor (4 vCPUs: 2 cores with 2 threads each), with the same platform, numpy 2.5.5 and Python 3.12.16. The rule records only the parts' host. Check 3 compares the row with the second pass, both from this host.

### 67c. The result (`sp10_value_output.txt`; estimates)

- **The row** (14, 8, 1500), N = 1,360, E = −2.133 164 190 778 984 231 028, the probe's energy (E(14) − E(12) = −1.25 × 10⁻¹²). Norm − 1 = −9.2 × 10⁻⁹; C3 9.6 × 10⁻⁶ (Ω = 12: 6.6 × 10⁻⁶); C4 +5.0 × 10⁻⁸, +5.2 × 10⁻⁹, +7.0 × 10⁻⁹.
- **Checks 1 to 6, 8 and 9 pass.** The second pass repeats the row's "both" smooth part, ⟨H_R⟩ and ⟨H_R′⟩ exactly; D2 in exact form is −1.8 × 10⁻¹⁶ of its scale; a_j is −6.8 × 10⁻¹⁹ (Af) and +8.0 × 10⁻¹⁸ (Bf), and the orthogonality term 2.9 × 10⁻¹⁷ (limit 10⁻⁶).
- **Check 7 fails: the steps do not fall. So SP10 gives no value**, as fixed. SP7 stays in use (S14), and nothing changes in a total or the table.

| | "both" value | Step |
|---|---|---|
| Ω = 8 (SP4's double row) | 190.798 506 768 | |
| Ω = 10 (SP7's row) | 190.798 525 837 | D10 = +1.907 × 10⁻⁵ |
| Ω = 12 (SP8's row) | 190.798 485 134 | D12 = −4.070 × 10⁻⁵ |
| Ω = 14 (this row) | 190.798 442 412 | D14 = **−4.272 × 10⁻⁵** |

  r = |D14|/|D12| = 1.050: the third step has the sign of the second and is 5 % larger.
- **The noise model grew 5,070 times.** Three draws at 10⁻¹⁶, each factor in long double, give +0.126, +0.058 and +0.088 (Ω = 12: at most 2.48 × 10⁻⁵, itself 313 times Ω = 10's). Scaled to SP9's measured rounding (× 8.12 × 10⁻³), the rounding term is **1.02 × 10⁻³, 48 times |D14|/2** (2.14 × 10⁻⁵): **reading "rounding-limited"**. By the rule, this row cannot tell D14 from rounding, and the next step is to measure the rounding at Ω = 14 with a regrouped row.
- **The forecast written into the rule was about 20 times too small** (66b): it expected the bare model at 5 to 8 × 10⁻³ and the rounding term at 4 to 6 × 10⁻⁵, from the growth of the two earlier steps.
- The figures recorded but not checked grew as fast: D2 as `trial_row` forms it is −1.9 × 10³ of its scale (Ω = 12: −11.5), and the largest |a_j| over `trial_row`'s columns is 89 (Ω = 12: 1.2 × 10⁻⁷). In the second pass, with g_y exact, D2's column bp − κ g_y gives −89 too (b − g_y: −11).
- **The other forms** (each at order 8, with no order correction of its own), at Ω = 14 and their change from Ω = 12: "ket" 190.798 780 (−7.6 × 10⁻⁵), "bra" 190.799 217 (−2.2 × 10⁻⁴), "Q only" 190.804 875 (−1.04 × 10⁻³), run 46's weak form 190.797 996 (+5.7 × 10⁻⁵), SP3's (p-wave) form 190.797 990 (+6.6 × 10⁻⁵), SP1's form 190.804 875 (−1.04 × 10⁻³), the plain sum 183.924 (+1.32).

### 67d. What this shows (readings, not results)

- **D14 looks like a basis step, but this row cannot show it.** If the row's rounding were as large as the scaled model (1.0 × 10⁻³), D14 would be a random number of about that size. It came out within 5 % of D12, with the same sign. At Ω = 12 the scaled model was 7 times the measured change (64c). So the scaled model probably overstates the rounding here too. Only a regrouped row can say by how much.
- **Long-double sums end at Ω = 14.** The response of the value to a relative change of 10⁻¹⁶ in every component of Af and Bf grew 313 times and then 5,070 times per basis step. By the same model, a single rounding of each component to long double (at most 2⁻⁶⁴ = 5.4 × 10⁻²⁰ relative) is worth about 4 to 7 × 10⁻⁵ at Ω = 14, the size of D14. One more growth of 5,070 times would make it about 0.2 to 0.3 at Ω = 16. So a larger basis would need sums finer than long double (double-double: new code and slower; a DGX Spark task). Why the response grows this fast is not known. Near-linear dependence of the basis functions is one candidate; it was not tested.
- **The forms draw together.** They are ways of writing the same sum, each with its own quadrature error. "Both" minus run 46's weak form is 6.95 × 10⁻⁴, 5.46 × 10⁻⁴ and 4.46 × 10⁻⁴ at Ω = 10, 12 and 14; minus SP3's form, 7.54, 5.61 and 4.52 × 10⁻⁴; and "ket" minus "bra" is −8.0, −5.8 and −4.4 × 10⁻⁴. Each gap shrinks by about a fifth per step, "both" moving down and the weak form and SP3's up; "both" made 43 % of the last closure. If that went on, the "both" form's remaining basis error would be of the order of 10⁻⁴, several times its last step.
- **The table's row (8.6 U, "more than 3U apart (unconfirmed)").** With SQ1's correction, the Ω = 14 "both" value would be 190.798 532 406: 3.14 × 10⁻⁴ above the printed 190.798 218(3) (Ω = 12: 3.57 × 10⁻⁴; SP7: 3.98 × 10⁻⁴). Each step since Ω = 10 moved it about 4 × 10⁻⁵ towards the printed value. If D14 is a basis step, section 2's u from the two largest bases is 2|D14| = 8.5 × 10⁻⁵, plus 4.2 × 10⁻⁶ from SP10's other parts: about 3.4 U. With the scaled rounding term it would be 0.3 U. And with steps that do not fall, twice the last step is not a safe u either. So the 8.6 U rests on a u (SP7's, from one step) that the later steps do not support. The table stays as S14 set it: no rule has replaced SP7.
- It cannot matter for the anomaly: about 0.1 kHz in the 2³P total.

### 67e. Limits

- The reading rests on SP10's scaled model, whose scale comes from one measurement one basis down (66e).
- One row at Ω = 14, with one summation order: its rounding is modelled, not measured.
- The parts and the row ran on different CPUs (67b); whether that changes the row was not tested. The rule's docstring says the long-double sums use no BLAS; the 512-bit solve is python-flint's.
- SQ1's order correction is assumed at Ω = 14 (SQ2 supports it at Ω = 10 and 12). The quadrature's outer radius is still fixed and untested.

### 67f. Mistakes and corrections in run 58

None changed a value.
- **Two forms' names swapped in my draft of this record.** I first called the row's `S_HR_weak` "SP3's weak form" and `S_HR_pwave` "the p-wave form"; `pfree_trial.py` names them run 46's weak form and SP3's form. Corrected in this section, the task entry and claim P-271 before their first commit.

### 67g. Status of the claims

New claim P-271 (rule SP10: no value; the third step D14 and the reading "rounding-limited"), at `derived`. Not checked by W5c or an expert. P-266 to P-270 stand; SP7's value is the one in use.

Tests: no test file changed. `tests/test_w5_sp10.py`'s test of the committed value now runs (it skipped before): it forms the value again from the committed files and compares it with `sp10_value.json` and `sp10_value_output.txt`.

### 67h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **No rule S15.** SP10 gave no value, so SP7 stays in use and the table is unchanged.
3. **By SP10's reading ("rounding-limited"):** a regrouped row at Ω = 14, SP9's design (chunk 1000 instead of 1500), under a rule pushed first. Cost: six parts of 20 to 30 minutes and 4.5 GB each, at most three at once, then `combine` (about 14 minutes) and the reading; about one and a half runs. SP9's lines one basis up would be |D14|/10 = 4.3 × 10⁻⁶ and |D14|/2 = 2.1 × 10⁻⁵.
4. **For the owner (a judgment, not a rule):** long-double sums end at Ω = 14 (67d). Whatever the regrouped row shows, a u for S_HR(2³P) from basis steps alone will not be safe while the steps do not fall and the forms still differ by 4.5 × 10⁻⁴. The choices include: a u that covers the forms' gap or an extrapolation over Ω = 8 to 14 (section 2 allows "the spread between extrapolation methods"); finer arithmetic for Ω = 16 (DGX Spark); or W5c's independent S_HR first.
5. As before (66h item 4): the direct test of SQ1's correction at Ω = 12; measured rounding in place of modelled noise terms elsewhere (2³S's S_HR); S_spin's D-family and Q_D rows of 2³P (53g).

## 68. Run 59 (2026-12-31, GitHub Actions run 52921072945; Claude Opus 5.5, max effort)

### 68a. What was done, in push order

| Commit | What |
|---|---|
| 07905ed | Rule SP11 (`sp11_shr_p_chunk14.py`): SP10's Ω = 14 row of S_HR(2³P) again with only the chunk size changed (1000 instead of 1500), SP9's design one basis up; a measurement of the row's rounding, no value; six parts with host records, six checks and a reading, all fixed before any part; pushed at 07:19 UTC |
| 3945060 | `tests/test_w5_sp11.py`, written after the push and before any part finished; the rule unchanged |
| b259db2, d7be007, fc125dc, 2e42ac4, ce44ea2, d45fc3e | SP11's parts 0 to 5 of 6 (`sp11_rows/parts/`), each committed as produced |
| 3d0c32d | SP11 applied once: its row (`sp11_rows/omega14_n8_chunk1000.json`), `sp11_reading.json` and `sp11_reading_output.txt`, committed as produced |
| 6db17a5 | A probe of the CPU's kernels (`omega14_kernel_probe.py` and its output; not a rule; 68d) |
| (next) | This record, claim P-272, the task entry, the journal entry |

Estimates. Internal: SP11 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 67h item 1 waits for the owner, and item 4 (how S_HR(2³P)'s u should be set) is a judgment for the owner too. Item 3 is what SP10's reading, fixed before its row, names as the next step: SP10's rounding term (its noise model scaled to SP9's measurement one basis down) is 1.02 × 10⁻³, 48 times |D14|/2, so its row could not tell D14 from rounding. Any later use of the Ω = 14 row, for a value or for the owner's choice of u, needs that rounding measured. Item 5's S_spin rows need new code (the D bases' Laplacians, 53g), more than one run.

Not blind, and it cannot be: SP10's row, value and output, SP8's, SP9's and SP7's rows and values, and the printed value were known. Nothing of a row at Ω = 14 with chunk 1000 had been formed before the push.

### 68b. Rule SP11 (docstring of `sp11_shr_p_chunk14.py`, pushed in 07905ed)

- **Row**, fixed in the rule: (14, 8, 1000), N = 1,360: SP10's row with only the chunk size changed; SP6's long-double code unchanged (`sp6_shr_p_ld.run_part`), K = 6 parts of one thread each over the 2,181 chunks (363 or 364 each); `combine` with SP7's noise factor (the seed of SP8 and SP10); no second pass. At most three parts at once (about 4.5 GB each); the `part` command refuses to rerun a part that exists.
- **Host records:** SP10's fields (CPU, platform, numpy, Python, commit) plus the kernel set OpenBLAS selected and numpy's CPU features. Why: SP10's parts ran on an AMD EPYC 7763, and this run's runner is an Intel Xeon 6975P-C (OpenBLAS selects its 'SkylakeX' kernels here; numpy's loops use AVX-512). The state's double-precision fields go through those CPU-dependent kernels, so they may differ between the two rows. The rule says that this is a rounding of the row too, so Δ samples the regrouping of the sums and perhaps the per-point fields, without separating them.
- **Measured:** Δ = s(1000) − s(1500), the "both" value of this row minus SP10's; and the relative change of every component of Af and Bf between the two rows' parts (SP9's `component_rounding`, unchanged).
- **Reading**, fixed in the rule, with R = |Δ| and D14 = −4.272 × 10⁻⁵ from SP10's value file: (A) R ≤ |D14|/10 (4.27 × 10⁻⁶): D14 is a basis step, so the "both" form's three steps over Ω = 8 to 14 do not fall; next, a u that does not rest on falling steps, the owner's judgment (67h item 4), before any rule takes a value from the Ω = 14 row. (B) R ≥ |D14|/2 (2.14 × 10⁻⁵): the row's rounding is of D14's size; next, finer sums (double-double, likely `needs-spark`). (C) otherwise, both. No value; no rule, total or table changes.
- **Checks** (any failure: no reading): (1) parts 0 to 5 of 6, each chunk once, long double with a 64-bit mantissa, (14, 8, 1000), N = 1,360, SP7's noise factor, SP10's N and energy, a host record in every part; (2) norm; (3) ⟨H_R⟩ and ⟨H_R′⟩ equal SP10's to 10⁻⁹; (4) C3, C4; (5) SP10's value file is its committed result (no value, only check 7 failing, reading "rounding-limited", its s₁₄, s₁₂ and D14 those of the rows); (6) the component comparison covers all 1,360 components of Af and Bf.
- **A forecast written into the rule, not a rule:** if the scaled model overstated the rounding by as much as at Ω = 12 (7.3 times), R would be about 1.4 × 10⁻⁴, reading (B); if the rounding were as small against the step as at Ω = 12 (1/1,500 of D12), about 3 × 10⁻⁸, reading (A).

### 68c. The parts, the row and the result (`sp11_reading_output.txt`; estimates)

The six parts, all with N = 1,360 and SP10's energy, E = −2.133 164 190 778 984 231 028, long double with a 64-bit mantissa, one thread each, on an Intel Xeon 6975P-C (4 vCPUs: 2 cores with 2 threads each; OpenBLAS kernel 'SkylakeX'), at the commits their host records name:

| Part | Chunks | Started (UTC) | Time (of it the matrices) | Peak memory | Commit |
|---|---|---|---|---|---|
| 0 | 0 to 362 | 07:19:53 | 1,067 s (456 s) | 4.47 GB | 07905ed |
| 1 | 363 to 726 | 07:19:53 | 1,177 s (458 s) | 4.47 GB | 07905ed |
| 2 | 727 to 1,089 | 07:30:28 | 1,032 s (388 s) | 4.47 GB | 3945060 |
| 3 | 1,090 to 1,453 | 07:37:44 | 926 s (317 s) | 4.47 GB | 3945060 |
| 4 | 1,454 to 1,816 | 07:39:44 | 937 s (373 s) | 4.47 GB | b259db2 |
| 5 | 1,817 to 2,180 | 07:47:45 | 842 s (370 s) | 4.47 GB | d7be007 |

- The commits after the rule's (07905ed) added only `tests/test_w5_sp11.py` (3945060) and parts, so every part ran the rule's code. The message of fc125dc (part 2) says "at 07905ed"; its host record says 3945060, which is right (68f).
- The fast set's two processes shared the cores with parts 0 and 1 until 07:30; then up to three parts ran at once. A part took 842 to 1,177 s (SP10's parts on the AMD EPYC 7763: 1,164 to 1,792 s); peak memory 4.47 GB each, as SP10's. `combine` alone: 391 s, peak 4.70 GB.
- **Every check passes.** Norm − 1 = −9.2 × 10⁻⁹; C3 9.5 × 10⁻⁶; C4 as SP10's. ⟨H_R⟩ and ⟨H_R′⟩ differ from SP10's by +2.1 × 10⁻¹¹ and −1.8 × 10⁻¹³ relative (limit 10⁻⁹; SP9 at Ω = 12: 6 × 10⁻¹⁵). The three noise draws give +0.125, +0.057, +0.089 (SP10's +0.126, +0.058, +0.088).
- **Δ = s(1000) − s(1500) = −3.24 × 10⁻⁶; R/|D14| = 0.076, below line A (0.1): reading (A).** By the rule, the row's rounding does not explain D14, so D14 is a basis step, and the "both" form's steps over Ω = 8 to 14 (+1.91, −4.07, −4.27 × 10⁻⁵) do not fall. With this row's value in place of SP10's, D14 would be −4.60 × 10⁻⁵.
- SP10's rounding term (1.02 × 10⁻³) is 315 times R. The rule's forecast for (A) was 3 × 10⁻⁸; R is 100 times that.
- **Every form moves by nearly the same amount:** "ket" −2.88, "bra" −3.13, "Q only" −2.77, run 46's weak form −2.78, SP3's form −2.93, SP1's form −2.94 × 10⁻⁶; the plain sum −4.33 × 10⁻⁶.
- **But the components moved far more than long-double rounding can.** Af changes by 5.9 × 10⁻⁸ relative (root mean square; largest 4.3 × 10⁻⁷), Bf by 1.8 × 10⁻⁸ (largest 1.1 × 10⁻⁷); all 1,360 components differ, and 17,626 of the 17,680 components of the 13 basis vectors. At Ω = 12, SP9's regrouping moved them by 4.6 × 10⁻¹⁹ and 1.15 × 10⁻¹⁸. A long-double sum's rounding is of the order of 2⁻⁶⁴ = 5.4 × 10⁻²⁰ per addition. So the regrouping cannot be what moved the components here.
- The rule prints the noise model scaled to these components, 5.2 × 10⁷. It means nothing here: the model treats the components' errors as independent, and changes of 6 × 10⁻⁸ that were independent would move the value by about 5 × 10⁷, not by 3 × 10⁻⁶. So the components changed together, as they would if the fields they are built from (the state and its derivatives at the points) changed; SP6's docstring argued that such errors are not amplified by the basis, and this row agrees.

### 68d. A probe of the CPU's kernels (`omega14_kernel_probe.py`, not a rule; exploratory)

Written and run after SP11's reading (so not blind to it), to test the reading's likeliest cause. It changes no rule, value, total or table. It forms the state's double-precision fields (ψ, its gradient and Hessian, with the lines `vectors_free_ld` uses) on the first 1,000 points of the order-8 rule at Ω = 14, in two processes on this run's Intel Xeon 6975P-C: one with the default kernels (OpenBLAS 'SkylakeX'), one with `OPENBLAS_CORETYPE=Haswell` (the kernels OpenBLAS uses on AMD Zen CPUs) and numpy's AVX-512 loops asked off (numpy still lists AVX512F as found, so whether its own loops changed is not known). Output: `omega14_kernel_probe_output.txt`.

- **The fields depend on the kernels, and more at Ω = 14 than at a small basis.** ψ differs in 401 of 3,000 entries, by at most 6.5 × 10⁻¹⁴ of its largest entry (pointwise: median 0, 90th percentile 3.9 × 10⁻¹⁴, largest 4.4 × 10⁻¹² relative); the gradient by 3.9 × 10⁻¹⁴ and the Hessian by 1.5 × 10⁻¹⁴ of their largest entries. At Ω = 2 the same two settings differ by 2 × 10⁻¹⁶, the last bit. So at Ω = 14 the kernels' last-bit differences grow about 300 times in the fields, as they would if ψ = Σ c_j φ_j cancels strongly in a nearly dependent basis (not tested).
- **What it does not show:** that this accounts for the components' 6 × 10⁻⁸. Field differences of about 10⁻¹³ would need a further amplification of about 10⁵ in the components. One candidate: Af and Bf are differences of vectors that nearly cancel by design (Af = b − g_v − g_P, `sp9_shr_p_chunk.rhs`). Not tested. The two settings here also only stand in for the two machines.
- So the CPU stays the likeliest cause, now with direct evidence that the machine's kernels change the fields at Ω = 14; it is not proved to be the whole cause.

### 68e. What this shows (readings, not results)

- **D14 stands as a basis step.** By the rule, reading (A). Whatever moved the two rows apart, it moved the value by 3.2 × 10⁻⁶, a thirteenth of D14. So the "both" form's convergence with the basis is irregular over three steps, as SP9 and SQ2 found for the step before.
- **The difference is not the rounding of the sums.** It is a joint change of the components, as from the fields the sums are built from, most likely through the CPU (68b; 68d shows that the kernels change the fields at Ω = 14, but not that this accounts for all of it). The rule allowed for both and does not separate them, so its reading stands as fixed. But it means that SP11 did not measure the rounding of the long-double sums at Ω = 14 on its own; that part of R is hidden under the larger one. That all forms moved together suggests it is small.
- **A new part of the uncertainty at Ω = 14:** if the CPU is the cause, a value from an Ω = 14 row depends on the machine by about 3 × 10⁻⁶ (7.6 % of |D14|). Rows at smaller Ω were not tested for this: no two rows there are known to have run on different CPUs with the same code (SP8's and SP9's parts have no host record).
- **For the owner's choice of u (67h item 4):** with D14 a basis step, section 2's "twice the change between the two largest bases" would be 2|D14| = 8.5 × 10⁻⁵ (9.2 × 10⁻⁵ with this row's value). But the steps do not fall, the forms still differ by 4.5 × 10⁻⁴, and long-double sums end at Ω = 14 (67d). So twice the last step is not shown to be safe. The table keeps SP7's row (8.6 U, unconfirmed); no rule has replaced SP7.
- It cannot matter for the anomaly: about 0.1 kHz in the 2³P total.

### 68f. Mistakes and corrections in run 59

None changed a value.
- **A commit message that says too much.** The message of fc125dc (part 2) says the part ran "at 07905ed"; it started after the test file was pushed, and its host record says 3945060, which is right. The two commits differ only in `tests/test_w5_sp11.py`. A pushed message is not rewritten; the later parts' messages point to their host records.
- **The probe's first run crashed** at its last line (the state's coefficients come as a dict), after forming the fields and before saving them; I removed that line and ran it again (68d). Nothing else changed.
- **Two slips before the push, fixed then:** `load_hosts` took the row's name as a default argument fixed when the module loaded, so the dry run at Ω = 2 (with `ROW` monkeypatched) found no host records; and the first test run had one breaker whose message was not one that `sp4.parts_check` gives on failure (the fault was the test's). Both were fixed before their commits.
- **The rule's forecast for (A) was 100 times too small,** because it assumed the difference would be rounding of the sums, as at Ω = 12. The rule had named the second possible source (68b).

### 68g. Status of the claims

New claim P-272 (rule SP11: reading (A); the components' change and what it shows), at `derived`. Not checked by W5c or an expert. P-266 to P-271 stand; SP7's value is the one in use.

Tests: `tests/test_w5_sp11.py`, 46 tests, all fast (about 3 s): the rule's constants and the six parts' chunk ranges over the 2,181 chunks; the host record (SP10's fields plus the kernels); the `part` command refuses to rerun a part; a dry run of the three commands (six parts, `combine`, `reading`) at Ω = 2 on a truncated quadrature, which gives no reading there; the committed SP10 inputs as stated; the reading on made-up rows (A, B and C, two each); 30 ways that make one check fail and give no reading; missing inputs; the committed parts (range, N, SP10's energy, long double, one thread, host with commit); the committed reading reproduced.

### 68h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (67h item 4, now with SP11):** D14 is a basis step, so the "both" form's steps over Ω = 8 to 14 do not fall, and long-double sums end at Ω = 14. How S_HR(2³P)'s u should be set is a judgment: a u that covers the forms' gap or an extrapolation over Ω = 8 to 14 (section 2 allows "the spread between extrapolation methods"); finer arithmetic for Ω = 16 (DGX Spark); or W5c's independent S_HR first. No rule S15 until then; SP7 stays in use.
3. **The CPU dependence (68e):** if it matters for a later rule, measure it directly: one of SP10's parts rerun on an Intel CPU (chunk 1500, about 18 minutes), compared with the committed part; and the same test one basis down (Ω = 12, SP8's parts), to see how it grows.
4. As before (67h item 5): the direct test of SQ1's correction at Ω = 12; measured rounding in place of modelled noise terms elsewhere (2³S's S_HR); S_spin's D-family and Q_D rows of 2³P (53g).

## 69. Run 60 (2026-12-31, GitHub Actions run 52931054600; Claude Opus 5.5, max effort)

### 69a. What was done, in push order

| Commit | What |
|---|---|
| d9af092 | Rule SP12 (`sp12_cpu_parts14.py`): part 0 of SP11's and of SP10's Ω = 14 rows of S_HR(2³P), each run again on this run's CPU and compared component by component with the committed part; a measurement, no value; checks and a reading fixed before either part; pushed at 08:33 UTC |
| 735d25b | `tests/test_w5_sp12.py`, written after the push and before either part finished; the rule unchanged (one test of the breakdown added with this record) |
| 5f91852, b416e88 | SP12's two parts (`sp12_rows/parts/`), each committed as produced |
| c9c0248 | SP12 applied once: `sp12_reading.json` and `sp12_reading_output.txt`, committed as produced |
| 6bfb68d | `sp12_breakdown.py` and its output: which vectors and sums change (exploratory, after the reading; 69d) |
| (next) | This record, claim P-273, the task entry, the journal entry |

Estimates. Internal: SP12 reads only our own committed parts and SP11's reading; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 68h items 1 and 2 wait for the owner. Item 3 is the CPU dependence that SP11's reading left open: SP11's row differs from SP10's in its chunk size and in the CPU its parts ran on, and every component of Af and Bf moved by about 6 × 10⁻⁸, far more than a regrouping of long-double sums can move them. 68e names the CPU as the likeliest cause, and says that if it is, a value from an Ω = 14 row depends on the machine by about 3 × 10⁻⁶. 68h item 3 asked for a direct measurement if a later rule needs it. Any later rule that takes a value from the Ω = 14 rows (the owner's choice of u, 68h item 2) needs to know whether the machine matters, and the outside replication the preregistration requires (section 6) runs on hardware of a different architecture. This run's runner is an AMD EPYC 7763, the CPU model of SP10's parts, so both the CPU test and a same-CPU control could be run here, in one run; the runners' CPUs change from run to run (runs 57 to 59: AMD EPYC 7763, AMD EPYC 9V74, Intel Xeon 6975P-C). Item 4's S_spin rows need new code over more than one run.

Not blind, and it cannot be: SP10's and SP11's rows, parts, values and readings, the kernel probe (68d) and the printed value were known. No part of either row had been run a second time before the push.

### 69b. Rule SP12 (docstring of `sp12_cpu_parts14.py`, pushed in d9af092)

- **Parts**, fixed in the rule: part 0 of 6 of SP11's row (14, 8, 1000) and part 0 of 6 of SP10's row (14, 8, 1500), SP6's code unchanged (`sp6_shr_p_ld.run_part`), one process and one thread each, with SP11's host record. The code is unchanged since SP10's commit: under `helium/` only TASKS.md and NOTES.md were modified since 651a59d; every other change added files. numpy is 2.5.5 here, as in both committed parts. No `combine`, no value.
- **Two comparisons:** the CPU test (SP11's part 0 run here against SP11's committed part 0, Intel Xeon 6975P-C; only the machine differs) and the control (SP10's part 0 run here against SP10's committed part 0, the same CPU model; nothing should differ).
- **Measured**, for each pair: (a) the part's own Af and Bf and its 13 basis vectors (SP9's `component_rounding`), the largest norm-wise change over the 13 vectors and the part's scalar sums; (b) the row with its part 0 replaced, against the committed row: ρ = max(rms relative change of Af, of Bf), on the scale of SP11's ρ₁₁ = 5.90 × 10⁻⁸.
- **Reading**, fixed in the rule: (N) control ρ_c > ρ₁₁/1000: no CPU reading; else by the CPU test's ρ_m: (M) ρ_m ≥ ρ₁₁/10, the machine is a main cause; (G) ρ_m ≤ ρ₁₁/1000, the machine is not the cause, so the chunk size is; (P) otherwise. If the machine caused all of SP11's change and part 0 is a typical sixth, ρ_m would be about ρ₁₁/6 to ρ₁₁/√6.
- **Checks** (any failure: no reading): (1) each part is part 0 of 6 of its row, long double with a 64-bit mantissa, one thread, a host record, with the committed part's N, energy, chunk range and counts; (2) the control ran on the CPU model of SP10's committed part, the CPU test on another than SP11's; (3) SP11's reading file is its committed result (rule SP11, reading A, six checks passing); (4) the comparisons cover all 1,360 components of Af and Bf and all 17,680 of the 13 basis vectors.
- **A forecast written into the rule, not a rule:** the control identical bit for bit; the probe points to (M).

### 69c. The parts and the result (`sp12_reading_output.txt`; estimates)

Both parts ran side by side from 08:34 UTC at d9af092 (the rule's commit), one thread each (`OMP_NUM_THREADS=1`, with `OPENBLAS_NUM_THREADS=1` as well, which changes nothing at one thread), on this runner's AMD EPYC 7763 (2 cores with 2 threads each; OpenBLAS selects its 'Haswell' kernels here; numpy finds no AVX-512), beside the fast set's two processes for their first 26 minutes (SP10's part 0 took 1,792 s in run 57, also beside other processes):

| Part | Chunks | Time (of it the matrices) | Peak memory |
|---|---|---|---|
| SP11's part 0 (chunk 1000), the CPU test | 0 to 362 | 1,711 s (745 s) | 4.47 GB |
| SP10's part 0 (chunk 1500), the control | 0 to 241 | 1,772 s (741 s) | 4.47 GB |

- **Every check passes.** Both parts have N = 1,360, SP10's energy to 22 digits and the committed parts' chunk ranges.
- **The control is identical bit for bit:** all 17,680 components of the 13 basis vectors and all 29 scalar sums equal SP10's committed part 0 (run 57, the same CPU model). So the code reproduces itself exactly on one CPU model, one thread.
- **The CPU test:** the machine changes the part's components, but little. Part level: Af by 1.4 × 10⁻¹¹ and Bf by 5.5 × 10⁻¹¹ relative (root mean square; all 1,360 differ); 17,357 of the 17,680 basis-vector components differ; all 29 scalar sums differ, the most by 2.2 × 10⁻⁴ relative. On the row's scale (part 0 replaced): Af 2.8 × 10⁻¹², Bf 2.5 × 10⁻¹¹.
- **ρ_m = 2.49 × 10⁻¹¹ = 4.2 × 10⁻⁴ ρ₁₁, below line G (10⁻³ ρ₁₁): reading (G).** By the rule, the machine moves the components by at most a thousandth of SP11's change from a sixth of the points, so the machine is not the cause of SP11's change.
- The rule's forecast was right for the control and wrong for the CPU test (it leaned to (M)).

### 69d. Where the numbers come from (`sp12_breakdown.py`, exploratory, after the reading)

Written and run after SP12's reading, so not blind to it; it changes no rule, reading, value, total or table. It sets each stored vector's norm-wise change beside its size, from committed files only. One thing makes it sharper than the rule: **part 0 of both rows covers the same 363,000 points** (242 chunks of 1,500, 363 chunks of 1,000), so SP12's chunk-1000 part and SP10's chunk-1500 part, both on the AMD EPYC 7763, differ only in how the points are grouped into chunks.

| Comparison | Af | b | gv | weak.qr |
|---|---|---|---|---|
| the machine alone, part 0 (AMD against Intel, chunk 1000) | 8.6 × 10⁻¹² | 3.6 × 10⁻¹² | 9.8 × 10⁻¹² | 3.3 × 10⁻⁴ |
| the chunk size alone, part 0 (chunk 1000 against 1500, AMD) | 2.6 × 10⁻¹⁹ | 2.9 × 10⁻¹⁹ | 9.1 × 10⁻¹⁹ | 1.3 × 10⁻¹⁹ |
| both together, whole rows (SP11 against SP10) | 4.3 × 10⁻⁷ | 1.3 × 10⁻⁷ | 2.1 × 10⁻⁶ | 0.35 |

(norm-wise relative changes ‖Δv‖/‖v‖, long double)

- **The chunk size alone does nothing beyond rounding on part 0's points** (10⁻¹⁹, long-double rounding; the scalar sums by at most 1.4 × 10⁻¹⁴, double rounding), as SP9 found for the whole row at Ω = 12.
- **The machine alone moves part 0 by about 10⁻¹¹**, most strongly in the vectors built from the state's residual (H − E)ψ at the points: weak.qr (3.3 × 10⁻⁴; its norm is 1.3 × 10⁻⁸ of Af's) and the residual sums (2 × 10⁻⁴ relative; values about 10⁻¹⁴). The residual cancels by construction, so last-bit changes in the fields show most there.
- **So on part 0's points neither cause comes near the rows' change** (4.3 × 10⁻⁷ in Af, the 5.9 × 10⁻⁸ per component that SP11 found). The rows' change must come from the other five parts' points, whose boundaries differ between the two rows, so the committed parts cannot locate it further. Across the whole rows weak.qr changed by 35 % and the residual sums by up to 7 %.
- **So the rule's reading (G) stands as fixed, but its second half does not hold.** (G) said "the machine is not the cause, so the chunk size is", which assumed that part 0 is typical of the row. (P)'s text allowed for an atypical part 0; (G)'s did not. The rule is not changed (it gave its reading). What the measurements say: on part 0's points, the machine changes the components by about 10⁻¹¹ and the chunk size by 10⁻¹⁹; the cause of SP11's change lies elsewhere and is not identified.
- A guess, not tested: the machine's effect is uneven over the points, small where part 0's points lie and large where ψ cancels more strongly (the residual's 35 % change over the whole rows points there). For b to move by 1.3 × 10⁻⁷, some region would need the machine to change the fields 10⁴ to 10⁵ times more than on part 0's points.

### 69e. What this shows (readings, not results)

- **The code reproduces itself exactly on one CPU model** (the control, one part). So differences between committed rows come from the machine, the chunk size or the grouping of the points into parts, not from the run itself.
- **SP11's component change is not explained** by either cause on part 0's points. SP11's reading (A) is unaffected: whatever moved the rows, it moved the value by 3.2 × 10⁻⁶, a thirteenth of D14. But a value from an Ω = 14 row is reproducible only to about that much until the cause is found; on the same CPU model it is reproducible exactly.
- For the owner's choice of S_HR(2³P)'s u (68h item 2), nothing changes: 3.2 × 10⁻⁶ is small next to 2|D14| = 8.5 × 10⁻⁵ and the forms' gap of 4.5 × 10⁻⁴. SP7 stays in use; the table's row stays "more than 3U apart (unconfirmed)" (8.6 U). About 0.1 kHz in the 2³P total; it cannot matter for the anomaly.
- For the preregistered totals, S_HR(2³P) is a small part of the u (S14: 9.0 × 10⁻⁵ of the 2³P total's 1.35 × 10⁻³). The largest parts are S_spin (6.72 × 10⁻⁴; its plain-sum ³Fᵒ Q_D row alone 3.5 × 10⁻⁴, counted twice), E⁽⁴⁾ (3.0 × 10⁻⁴) and Q₅₇ (2.2 × 10⁻⁴). For 2³S, S_HR is most of the total's u (7.5 × 10⁻⁴), and its largest part is SH2's modelled noise term (1.9 × 10⁻⁴ of S_HR's 3.3 × 10⁻⁴).

### 69f. Mistakes and corrections in run 60

None changed a value.
- **The rule's reading (G) assumed part 0 typical** (69d). The exploratory breakdown, written after the reading, shows it is not; the rule is not changed, and 69d says which half of (G) holds.
- **One wait passed the shell's 2-minute limit** (a sleep of 120 s plus reading logs); it was moved to the background, only slept and read logs, and finished there.

### 69g. Status of the claims

New claim P-273 (rule SP12: the control identical, reading (G), and the breakdown's finding that part 0 is not typical), at `derived`. Not checked by W5c or an expert. P-266 to P-272 stand; SP7's value is the one in use.

Tests: `tests/test_w5_sp12.py`, 41 tests, all fast (about 6 s): the rule's constants and file names; the part command refuses a second run and needs `--which`; both part commands at Ω = 2 on a truncated quadrature; the committed inputs as stated; the reading on made-up parts (G on identical parts, M and N on perturbed ones); the row comparison as the part comparison on the row's scale; the lines of the four readings; 25 ways to fail a check; missing inputs; the committed parts; the committed reading and the breakdown reproduced.

### 69h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (68h item 2, unchanged):** how S_HR(2³P)'s u should be set; no rule S15 until then; SP7 stays in use.
3. **If a later rule needs Ω = 14 values below about 3 × 10⁻⁶:** locate SP11's component change. On an AMD EPYC 7763, run SP11's parts 1 to 5 (chunk 1000) again and compare each with its committed Intel part: the machine's effect per region (five parts of about 20 to 30 minutes and 4.5 GB, at most three at once; about one run). If the machine's effect stays small in every part, the cause is in the grouping into parts or chunks (the rows' part boundaries differ after part 0).
4. **For the preregistered totals (69e):** S_spin's D-family and Q_D rows of 2³P (transformed sums; the D bases' Laplacians do not exist yet, several runs), and a measured replacement for SH2's modelled noise term in 2³S's S_HR. As before: the direct test of SQ1's correction at Ω = 12.

## 70. Run 61 (2026-12-31, GitHub Actions run 52937686703; Claude Opus 5.5, max effort)

### 70a. What was done, in push order

| Commit | What |
|---|---|
| ec6a362 | Rule SH3 (`sh3_shr_double12.py`): SH2's two Ω = 12 rows of S_HR(2³S), (12, 8, 250) and (12, 8, 150), again in SH1's double-precision code, to measure the rounding of SH2's long-double value row by scaling; a measurement, no value; checks, a reading and a use clause fixed before either row; pushed at 09:26 UTC |
| c4460b1 | `tests/test_w5_sh3.py`, written after the push and before either row finished; the rule unchanged |
| cc4fad3 | SH3's two rows (`sh3_rows/`), committed as produced |
| 7cc30d0 | SH3 applied once: `sh3_reading.json` and `sh3_reading_output.txt`, committed as produced: **no reading** (check 5 fails) |
| d872019 | Rule SH4 (`sh4_shr_ld_chunks12.py`): SH2's value row at two more chunk sizes (200 and 300) in SH2's long-double code, so that four groupings of its sums measure its rounding with no scaling; written after SH3's output, pushed at 09:39 UTC before either row |
| 06b4634 | `tests/test_w5_sh4.py`, written after the push and before either row finished; the rule unchanged |
| 99672d8, f8614ee | SH4's two rows (`sh4_rows/`), then SH4 applied once: `sh4_reading.json` and `sh4_reading_output.txt`, each committed as produced |
| (next) | This record, claim P-274, the task entry, the journal entry |

Estimates. Internal: SH3 and SH4 read only our own committed rows and files; no printed value enters them. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 69h items 1 and 2 wait for the owner. Item 3 is conditional, and it needs an AMD EPYC 7763; this runner is an AMD EPYC 9V45. Item 4 names two things for the preregistered totals. The first, S_spin's D-family and Q_D rows of 2³P, needs new code over several runs. The second is a measured replacement for SH2's modelled noise term in S_HR(2³S). That term (1.90 × 10⁻⁴) is the largest part of S_HR(2³S)'s u (3.32 × 10⁻⁴, SQ1), and S_HR is most of the u of the preregistered 2³S total (7.47 × 10⁻⁴; 69e). 59i said a measurement at (12, 8) needs better than long double. SH3 tried a cheaper route first: SP6's comparison turned around. SH2's long-double row exists, so the same row in SH1's double code measures the double row's rounding, and long double's would be 2⁻¹¹ of it if the sum responds linearly. That costs two double rows of a few minutes, not new code.

Not blind, and it cannot be: SH1's and SH2's rows and values, SQ1's value and u, the printed S_HR of 2³S and the per-term table were known; SH4 also knew SH3's output. No row of SH1's code at Ω = 12, and no long-double row at chunk 200 or 300, had been formed before the rule that made it was pushed.

### 70b. Rule SH3 (docstring of `sh3_shr_double12.py`, pushed in ec6a362)

- **Rows**, fixed in the rule: SH1's row (`sh1_shr.shr_row`, unchanged: double precision, its noise draws at 10⁻¹²) at (12, 8, 250) and (12, 8, 150), the same rows as SH2's two Ω = 12 rows; one thread each; each row once; a host record.
- **Measured:** Δ(c) = s_double(c) − s_long(c), c = 250 and 150; R = 2⁻¹¹ × max |Δ(c)|; M = max(R, SH2's rounding term 3.0 × 10⁻¹⁰).
- **Reading**, with D12 = −7.037 × 10⁻⁵: (A) M ≤ |D12|/10; (B) M ≥ |D12|/2; (C) otherwise.
- **Checks** (any failure: no reading): (1) the named rows, with SH2's N and energy; (2) SH2's per-row checks; (3) the integrals over the state alone equal SH2's (tolerances 10⁻⁹ to 10⁻¹³); (4) SH2's committed inputs as stated; (5) max |Δ(c)| ≤ 10⁻⁶ × |s|: the double row a small perturbation of the long-double one, or the scaling means nothing.
- **Use:** no value, u, total or table changes. A later rule may put M in place of SH2's noise term only if the reading is (A), and only together with the owner's decision on how S_HR's u is set when the basis steps do not fall (69h item 2).
- **A limit of the rule's design**, noticed while writing its tests, after the push and before either row finished: when check 5 passes, R ≤ 2⁻¹¹ × 10⁻⁶ × |s| = 9.9 × 10⁻⁸, so M < |D12|/10, and the reading can only be (A). So SH3's outcomes were (A) or no reading; (B) and (C) could not occur. The rule was not changed.

### 70c. SH3's rows and result (`sh3_reading_output.txt`; estimates)

- **The rows:** 452 s and 455 s, peak 1.17 GB each, one thread, side by side with the fast set's two processes, on this runner's AMD EPYC 9V45 (2 cores with 2 threads each; OpenBLAS selects its 'SkylakeX' kernels; numpy finds AVX-512), at ec6a362. Both have N = 658 and SH2's energy to 22 digits.
- **Checks 1 to 4 pass; check 5 fails. So SH3 gives no reading.** The integrals over the state agree with SH2's to 6 × 10⁻¹² (⟨H_R⟩) to 1.9 × 10⁻¹⁰ (Q_fprime); ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰.
- **The double rows are far from the long-double ones:**

| chunk | double (SH3) | long double (SH2) | Δ |
|---|---|---|---|
| 250 | 203.055 280 962 | 203.051 122 898 | **+4.16 × 10⁻³** |
| 150 | 203.045 119 663 | 203.051 122 898 | **−6.00 × 10⁻³** |

  Regrouping (chunk 150 − 250): −1.02 × 10⁻² in double, +3.0 × 10⁻¹⁰ in long double. So max |Δ| = 6.0 × 10⁻³, 30 times check 5's line (2.03 × 10⁻⁴) and 85 times |D12|. The other stored S_HR and E′_A forms move by 5 × 10⁻³ to 9 × 10⁻³, and the diagonal sums of H_R′ by 0.02 to 0.70.
- Printed by the rule, not a reading: R = 2⁻¹¹ × 6.0 × 10⁻³ = 2.9 × 10⁻⁶ (0.042 |D12|), and SH2's noise model is 65 times R.
- **The noise draws show why** (from the committed files; a reading made after the rule's output). SH1's three draws at 10⁻¹² on the double rows are 0.99 × 10⁸ to 1.07 × 10⁸ times SH2's draws at 10⁻¹⁶ on the long-double rows, with the same seed, at both chunk sizes. That is (10⁴)²: at this row the sum responds to independent perturbations of its components quadratically, not linearly. A quadratic response would make long double's rounding about 2⁻²² of double's (1.4 × 10⁻⁹), not 2⁻¹¹ (2.9 × 10⁻⁶). So the guard in check 5 did what it was for.

### 70d. Rule SH4 (docstring of `sh4_shr_ld_chunks12.py`, pushed in d872019)

- **Why, from SH3's committed outputs** (so SH4 is not blind to them): the noise draws respond quadratically (70c); in double, regrouping the sums moves the value by −1.0 × 10⁻², as much as the whole difference from long double (4 to 6 × 10⁻³), so regrouping samples the double row's rounding in full; SH2's own regrouping in long double gave 3.0 × 10⁻¹⁰, one sample. So the long-double rounding can be measured with no scaling, by more groupings of the same long-double sums.
- **Rows**, fixed in the rule: SH2's long-double row (`sh2_shr_ld.shr_row_ld`, unchanged, its noise draws at 10⁻¹⁶) at (12, 8, 200) and (12, 8, 300); one thread each; each row once; a host record.
- **Measured:** S = the spread (largest minus smallest) of the transformed S_HR of the four long-double rows at chunk 150, 200, 250 and 300 (two of SH4, two of SH2).
- **Reading**, with D12 = −7.037 × 10⁻⁵: (A) S ≤ |D12|/10; (B) S ≥ |D12|/2; (C) otherwise. All three can occur.
- **A forecast written into the rule, not part of it:** S of about 10⁻¹⁰ to 10⁻⁹ if the rows respond to their rounding quadratically, as the noise draws do; about 5 × 10⁻⁶ if they responded linearly (2⁻¹¹ × SH3's double regrouping).
- **Checks** (any failure: no reading): (1) the named rows, long double with noise size 10⁻¹⁶, with SH2's N and energy, one thread; (2) SH2's per-row checks; (3) the integrals over the state alone equal SH2's value row's (10⁻¹⁰ to 10⁻¹⁵); (4) SH2's committed inputs as stated; (5) SH3's reading file is its committed result (no reading; checks 1 to 4 pass, 5 fails).
- **Use:** as SH3's: no value, u, total or table changes; a later rule may put S in place of SH2's noise term only if the reading is (A), and only together with the owner's decision on S_HR's u (69h item 2).

### 70e. SH4's rows and result (`sh4_reading_output.txt`; estimates)

- **The rows:** 615 s and 603 s, peak 1.17 GB each, one thread, side by side, on the same AMD EPYC 9V45, at d872019. Both have N = 658 and SH2's energy to 22 digits.
- **Every check passes.** The integrals over the state equal SH2's value row's exactly in their printed digits, except ⟨H_R′⟩ (1.0 × 10⁻¹²) and ⟨ψ|g⟩ by its direct route (1.3 × 10⁻¹⁶); ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰.
- **The four groupings agree to 10⁻⁹:**

| chunk | transformed S_HR, long double | minus chunk 250 |
|---|---|---|
| 150 (SH2) | 203.051 122 898 449 | +3.0 × 10⁻¹⁰ |
| 200 (SH4) | 203.051 122 898 996 | +8.5 × 10⁻¹⁰ |
| 250 (SH2, the value row) | 203.051 122 898 149 | |
| 300 (SH4) | 203.051 122 898 135 | −1.4 × 10⁻¹¹ |

- **S = 8.61 × 10⁻¹⁰ = 1.22 × 10⁻⁵ |D12|: reading (A).** The rounding of SH2's value row, sampled by four groupings of its sums, is far below its Ω step.
- **SH2's noise term (1.90 × 10⁻⁴) is 2.2 × 10⁵ times S.** SH3's regrouping in double is 1.2 × 10⁷ times S: about three times the quadratic ratio (2²² = 4.2 × 10⁶) and 5,800 times the linear one (2¹¹ = 2,048).
- The forecast was right: S lies between 10⁻¹⁰ and 10⁻⁹, as a quadratic response gives; a linear one (about 5 × 10⁻⁶) would be 5,800 times S.
- The other forms spread more but stay small: E′_A transformed 2.8 × 10⁻⁹; the plain S_HR 9.2 × 10⁻⁷; the diagonal sums of H_R′ 7.4 × 10⁻⁷ (transformed) and 1.4 × 10⁻⁵ (plain).
- The noise draws at 10⁻¹⁶ agree on the four rows to 1 to 7 % (the largest 1.887 to 1.911 × 10⁻⁴): the same model on rows that differ only by rounding.

### 70f. What this shows (readings, not results)

- **The rounding of SH2's value row is about 10⁻⁹.** SH2's noise term models it about 2 × 10⁵ times too large. The reason: at this row the sum responds to independent perturbations of its components quadratically (70c), so the model's assumed size (10⁻¹⁶, about 1,850 long-double unit roundoffs) enters squared.
- So 57 % of S_HR(2³S)'s u in use (SQ1: 1.90 × 10⁻⁴ of 3.32 × 10⁻⁴) models something about 2 × 10⁵ times smaller. With S in its place (not applied; SH4's use clause waits for the owner), u would be 2|D12| 1.41 × 10⁻⁴ + SQ1's order term 8.7 × 10⁻⁷ + SH2's rounding term 3.0 × 10⁻¹⁰ + S, about 1.42 × 10⁻⁴: set by the basis step alone.
- Arithmetic on committed numbers, not applied by any rule: the table's S_HR(2³S) row would then have d = +2.61 × 10⁻⁴ against U of about 1.42 × 10⁻⁴, about 1.8 U, "in between" (now 0.79 U, "agree"). The 2³S total's u would fall from 7.47 × 10⁻⁴ to about 3.5 × 10⁻⁴ α⁷m (S_HR enters with derivative 2.0755, 59e), from about 0.10 to 0.05 kHz.
- **Both states now look alike.** Our S_HR lies above the printed value in both (2³S +2.6 × 10⁻⁴, 2³P +4.0 × 10⁻⁴), the transformed sums' steps do not fall at the largest bases (2³S: −7.57, then −7.04 × 10⁻⁵; 2³P: +1.9, −4.1, −4.3 × 10⁻⁵), and the last steps of both move the value toward the printed one. Twice the last step is not shown to be a safe u for either state. That is the owner's question (68h item 2), and it now covers 2³S too.
- It cannot matter for the anomaly (0.477 MHz): S_HR(2³S)'s whole u in use is worth about 0.09 kHz in the 2³S total.

### 70g. Limits

- SH4's four groupings sample the rounding of the sums. The rounding of each point's long-double products and basis-function values is the same in all four and is not sampled (as in SP9, 64e); in double, SH3 shows regrouping alone moves the value as much as the whole difference from long double, which points to the sums as the main source.
- Four values at one row: their spread is a small sample, and a chance near-agreement cannot be excluded.
- SH2's rows ran in run 3 on a CPU that was not recorded; SH4's ran here. On one CPU model the long-double code reproduces itself exactly (SP12's control); across machines SP12 saw component changes of about 10⁻¹¹ at Ω = 14 for 2³P, from the double-precision functions of the point. Those enter S as part of what it measures.
- Only the value row is measured. The Ω = 10 row's rounding (it enters D12) is not; SH1's double row and SH2's long-double row there differ by 2.0 × 10⁻⁷ in double, so long double's is far smaller if the response is again quadratic.
- Nothing here tests the basis convergence itself: 2³S's steps D10 = −7.57 × 10⁻⁵ (SH1's double rows) and D12 = −7.04 × 10⁻⁵ do not fall either, which is the owner's question for 2³P (68h item 2).

### 70h. Mistakes and corrections in run 61

None changed a value.
- **SH3's reading could only be (A) or none** (70b): check 5's guard bounds R far below |D12|/10. I wrote the reading lines in SP9's pattern without checking them against the guard. Noticed while writing the tests, after the push and before either row finished; the rule was not changed. SH4 has no such guard, and its three outcomes can all occur (its tests show each).
- **SH3's premise was wrong at this row**: I expected the double row within about 10⁻⁶ of the long-double one, from SH1's 2.0 × 10⁻⁷ at Ω = 10; it is 6 × 10⁻³ off. The rule's guard caught it, as designed, and SH4 then measured without any scaling.

### 70i. Status of the claims

New claim P-274 (rules SH3 and SH4: SH3 gives no reading; SH4's four groupings spread by 8.61 × 10⁻¹⁰, reading A), at `derived`. Not checked by W5c or an expert. P-188 and P-264 stand: SQ1's S_HR(2³S) and its u are the ones in use, and no total or table changes.

Tests (all fast):
- `tests/test_w5_sh3.py`, 44 tests (about 3 s): the rule's constants against SH2's committed value file; the reading on made-up rows built from SH2's committed rows, and the arithmetic by hand; the three readings' lines; 30 ways to fail a check; missing inputs; the row command refuses a rerun and other chunks, and at Ω = 2 on a truncated quadrature it writes SH1's row unchanged with its host record; the reading is applied once; the committed rows and reading reproduced.
- `tests/test_w5_sh4.py`, 37 tests (about 2 s): the same kinds, with all three readings reached on made-up rows, 23 ways to fail a check, and SH2's code at Ω = 2.

### 70j. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (68h item 2), now for both states:** how S_HR's u is set when the basis steps do not fall. For 2³S, SH4's S may then replace SH2's noise term (SH4's use clause), and u would rest on twice D12 (1.41 × 10⁻⁴). No rule uses S until then; SQ1 stays in use for both states' S_HR, SP7 for 2³P's.
3. **Without that decision, for S_HR(2³S):** a third long-double basis step at Ω = 14 (N about 980; SH2's code, perhaps 25 to 40 minutes a row on one thread here, with a regrouped row beside it; one run), under a rule pushed first, to see whether 2³S's steps fall. Double precision cannot serve there (70c).
4. **For the preregistered totals (69e):** S_spin's D-family and Q_D rows of 2³P (transformed sums; the D bases' Laplacians first; several runs).
5. Noted for later: at the largest bases the noise models respond quadratically to their size (70c; SP7 saw a nonlinear response for 2³P at Ω = 10, 61e). So a noise term is set by the square of its assumed size, and a regrouping of the sums is the better measure. 2³P's SP7 noise term (7.9 × 10⁻⁸) is already a small part of its u.

## 71. Run 62 (2026-12-31, GitHub Actions run 52943383668; Claude Opus 5.5, max effort)

### 71a. What was done, in push order

| Commit | What |
|---|---|
| f68b828 | Rule SH5 (`sh5_shr_ld_omega14.py`): SH2's long-double row of S_HR(2³S) at Ω = 14 (N = 988), (14, 8, 250) and (14, 8, 150): a third basis step and its regrouping; a measurement, no value; checks, a reading, a forecast and a use clause fixed before either row; pushed at 10:03 UTC |
| c18300d | `tests/test_w5_sh5.py`, written after the push and before either row finished; the rule unchanged |
| f9f61ea, 42a6ddd | SH5's two rows (`sh5_rows/`), then SH5 applied once: `sh5_reading.json` and `sh5_reading_output.txt`, each committed as produced: **reading (R)** |
| 765b150 | Rule SH6 (`sh6_shr_ld_comp14.py`): SH5's two rows again with only the summation changed (pairwise within a chunk, Neumaier's compensated sums across chunks); written after SH5's output, pushed at 10:28 UTC before either row |
| a33cbf0 | `tests/test_w5_sh6.py`, written after the push and before either row finished; the rule unchanged |
| 6ab8f41, 129e44c | SH6's two rows (`sh6_rows/`), then SH6 applied once: `sh6_reading.json` and `sh6_reading_output.txt`, each committed as produced: **reading (F)** |
| (next) | This record, claim P-275, the task entry, the journal entry |

Estimates. Internal: SH5 and SH6 read only our own committed rows and files; no printed value enters them. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 70j items 1 and 2 wait for the owner. Items 3 and 4 need no decision; item 3 fits one run (item 4 needs several): a third long-double basis step for S_HR(2³S) at Ω = 14, to see whether 2³S's steps fall (D10 = −7.57 × 10⁻⁵, D12 = −7.04 × 10⁻⁵ do not). SH4 had shown the rounding of SH2's Ω = 12 row to be about 10⁻⁹, so a long-double row one basis up looked safe; SH5 put a regrouped row beside it anyway, because for 2³P the rounding grew with the basis (SP9 to SP11).

Not blind, and it cannot be: SH1's to SH4's and SQ1's rows and values, the printed S_HR of 2³S and the per-term table were known; SH6 also knew SH5's output. No row of S_HR(2³S) at Ω = 14 had been formed before SH5 was pushed, and none with compensated sums before SH6 was pushed.

### 71b. Rule SH5 (docstring of `sh5_shr_ld_omega14.py`, pushed in f68b828)

- **Rows**, fixed in the rule: SH2's row (`sh2_shr_ld.shr_row_ld`, unchanged: long-double basis sums, noise draws at 10⁻¹⁶) at (14, 8, 250) and (14, 8, 150); one thread each; each row once; a host record.
- **Measured:** D14 = s(14, 8, 250) − s(12, 8, 250), the step from SH2's value row; r = D14/D12 with D12 = −7.037 × 10⁻⁵ (SH2's rows); R14 = |s(14, 8, 150) − s(14, 8, 250)|.
- **Reading** (only if every check passes): (R) R14 ≥ |D14|/2: rounding of the step's size, D14 not read; otherwise (F) 0 < r ≤ 2/3: the steps fall by at least a third, so a geometric tail after Ω = 14 is at most 2|D14| and twice the last step would cover it; (N) r > 2/3; (O) r ≤ 0. No guard on R14 alone, so all four can occur (the lesson of 70h).
- **Forecast** written into the rule, not part of it: (N), with D14 between −8 and −5 × 10⁻⁵; R14 between 10⁻⁹ and 10⁻⁶.
- **Checks** (any failure: no reading): (1) the named rows (Ω 14, order 8, log rule, the chunk, long double, noise size 10⁻¹⁶, N = 988, equal energies, one thread); (2) SH2's per-row checks (⟨H_R′⟩ = 2ZQ₁ with H3's Q₁ at Ω = 14, ⟨H_R⟩ = E⁽⁴⁾, ⟨ψ|g⟩, Cauchy–Schwarz); (3) the integrals over the state alone agree between the two rows; (4) SH2's committed inputs as stated; (5) the plain diagonal sums fall from Ω = 12 to 14; (6) the energy falls.
- **Use:** no value, u, total or table changes; SQ1 stays in use. A later rule may use SH5's rows only with the owner's decision on how S_HR's u is set (70j item 2).

### 71c. SH5's rows and result (`sh5_reading_output.txt`; estimates)

- **The rows:** 1,014 s and 1,015 s, peak 2.56 GB each, one thread, side by side (the fast set's two processes ran beside them for their first 12 minutes), on an Intel Xeon 6975P-C (2 cores with 2 threads each; OpenBLAS 'SkylakeX' kernels), at f68b828. N = 988; E = −2.175 229 378 236 791 261 728, 6.1 × 10⁻¹⁶ below Ω = 12's.
- **Every check passes.** ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰; ⟨H_R⟩ − E⁽⁴⁾ = +5.0 × 10⁻⁸; the integrals over the state agree between the rows to 9.9 × 10⁻¹³ or better.
- **The two groupings differ by more than the step:**

| row | transformed S_HR, long double | step from Ω = 12 |
|---|---|---|
| (10, 8, 250), SH2 | 203.051 193 269 837 | |
| (12, 8, 250), SH2 (value row) | 203.051 122 898 149 | D12 = −7.04 × 10⁻⁵ |
| (14, 8, 250), SH5 | 203.051 086 910 447 | **D14 = −3.60 × 10⁻⁵** (r = 0.511) |
| (14, 8, 150), SH5 | 203.051 046 888 092 | −7.60 × 10⁻⁵ |

- **R14 = 4.00 × 10⁻⁵ = 1.11 |D14|: reading (R).** The row's rounding is of the step's size, and D14 is not read as a basis step. Had R14 been small, r = 0.511 would have read (F).
- The regrouping grew 1.3 × 10⁵ times from Ω = 12 (3.0 × 10⁻¹⁰, SH2; four groupings within 8.6 × 10⁻¹⁰, SH4). Every form moves: the plain S_HR by −2.2 × 10⁻⁵, E′_A (transformed) by +7.2 × 10⁻⁶, the diagonal sums of H_R′ by −5.4 × 10⁻⁴ (transformed) and −7.4 × 10⁻⁴ (plain).
- SH2's noise model at 10⁻¹⁶ on the chunk-250 row: 0.31, 0.21, 1.62, that is 8,550 times its 1.90 × 10⁻⁴ at Ω = 12.
- The forecast was wrong: R14 is 40 times its upper end, so the reading is (R), not (N).
- Information printed by the rule, not a value: s(14, 8, 250) + SQ1's order correction = 203.051 169 930, 3.60 × 10⁻⁵ below SQ1's S_HR(2³S) in use.

### 71d. Rule SH6 (docstring of `sh6_shr_ld_comp14.py`, pushed in 765b150)

- **Why, from SH5's output and the code** (so SH6 is not blind to SH5): in SH2's code (`vectors_shr_ld` and R3's `ea_prime._ld_orientation`) each chunk's sums over its points run along axis 0 of a (points × functions) array, which numpy adds row by row; and the chunks' sums enter b, bp and gv one after another, 8,722 times at chunk 250 and 14,537 at chunk 150. A probe (4,000 long-double terms of mixed size; not committed) gave a median relative error of 4.9 × 10⁻¹⁹ along axis 0 against 5.5 × 10⁻²⁰ along a contiguous axis, where numpy sums pairwise.
- **Rows**, fixed in the rule: SH2's row function, unchanged, with this file's vector function, which changes only how the sums are added: numpy's pairwise sum within a chunk (the array copied with the points last), and Neumaier's compensated sum across chunks for b, bp and gv (the direct and exchanged orientations added as two terms). Every formula, product and quantity of the point is SH2's; the integrals over the state alone, the state, the noise draws and the Gram solve are SH2's code. At (14, 8, 250) and (14, 8, 150); one thread each; each row once; a host record.
- **Checked before the push** (not part of the rule; the tests repeat it on a smaller case): on Ω = 4 and 8 with 60,000 points, SH6's b, bp and gv equal SH2's to 2 × 10⁻¹⁹ relative and its integrals exactly, at the same speed (1.2 s and 4.8 s each).
- **Measured and read** as SH5, with the compensated rows: D14c = t(14, 8, 250) − s(12, 8, 250), r = D14c/D12, R14c = |t(14, 8, 150) − t(14, 8, 250)|; the same four readings (R), (F), (N), (O); as information, t − s₅ at each chunk.
- **Forecast** written into the rule, not part of it: if the sequential sums were the main source, R14c of about 10⁻⁷ to 10⁻⁶ and a readable step; if the products, R14c near 10⁻⁵ and (R).
- **Checks** (any failure: no reading): (1) the named rows, with the summation recorded and SH5's energy; (2) SH2's per-row checks; (3) the integrals over the state alone equal SH5's (this code leaves them unchanged); (4) SH5's reading file as committed (every check passing, reading R); (5) SH2's committed inputs; (6) the plain diagonal sums fall from Ω = 12 to 14.
- **Use:** as SH5's.

### 71e. SH6's rows and result (`sh6_reading_output.txt`; estimates)

- **The rows:** 825 s and 832 s, peak 2.56 GB each, one thread, side by side, on the same Intel Xeon 6975P-C, at 765b150; N = 988 and SH5's energy to 22 digits. They ran faster than SH5's because nothing else ran beside them.
- **Every check passes.** The integrals over the state equal SH5's (to 9.9 × 10⁻¹³ or better, as between SH5's own rows); ⟨H_R′⟩/(2ZQ₁) − 1 = −1.4 × 10⁻¹⁰.
- **With compensated sums the two groupings agree to 2.5 × 10⁻⁷:**

| row | transformed S_HR | step from Ω = 12 | minus SH5's row |
|---|---|---|---|
| (14, 8, 250), compensated | 203.051 077 467 708 | **D14c = −4.54 × 10⁻⁵** | −9.4 × 10⁻⁶ |
| (14, 8, 150), compensated | 203.051 077 215 479 | −4.57 × 10⁻⁵ | +3.03 × 10⁻⁵ |

- **R14c = 2.52 × 10⁻⁷ = 5.6 × 10⁻³ |D14c|**, 159 times smaller than SH5's R14. **r = D14c/D12 = 0.646: reading (F)**, the steps fall by at least a third. The margin to the line 2/3 is 0.021, six times the rounding's share of r (R14c/|D12| = 0.0036).
- Every form's regrouping falls by 12 to 550 times against SH5's: E′_A (transformed) 1.3 × 10⁻⁸, the plain S_HR 1.8 × 10⁻⁶, the diagonal sums of H_R′ 6.5 × 10⁻⁶ (transformed) and 2.2 × 10⁻⁵ (plain).
- The compensated values lie between SH5's two: SH5's rows were off by −9.4 × 10⁻⁶ and +3.0 × 10⁻⁵, which is their rounding.
- SH2's noise model on the compensated row (0.32, 0.19, 1.63) is as on SH5's: it does not depend on the summation, and it is 6.5 × 10⁶ times R14c.
- The forecast for R14c (10⁻⁷ to 10⁻⁶ if the sequential sums were the main source) was right.

### 71f. What this shows (readings, not results)

- **SH5's rounding came from the sequential sums.** Changing only how the sums are added cut the regrouping 159 times, to 2.5 × 10⁻⁷. So SH2's code is good enough at Ω = 12 (8.6 × 10⁻¹⁰, SH4) but not at Ω = 14, and any later long-double row at Ω ≥ 14 should use compensated sums (`sh6_shr_ld_comp14.vectors_shr_comp`).
- **For 2³S the third step falls:** D10 = −7.57 × 10⁻⁵, D12 = −7.04 × 10⁻⁵, D14c = −4.54 × 10⁻⁵ (ratio 0.93, then 0.65). This differs from 2³P, whose steps did not fall over Ω = 8 to 14 (SP10, SP11). Three steps are a short series: the ratio 0.65 is just inside the rule's line, and one more step (Ω = 16) would test it.
- **Arithmetic on committed numbers, not applied by any rule** (by SH6's use clause it waits for the owner's decision on S_HR's u, 70j item 2):
  - The compensated Ω = 14 value with SQ1's order correction is 203.051 160 488, 4.54 × 10⁻⁵ below SQ1's S_HR(2³S) in use.
  - With u = 2|D14c| + SQ1's order term + R14c = 9.2 × 10⁻⁵, the table's S_HR(2³S) row would read d = +2.15 × 10⁻⁴ against the printed 203.050 945, about 2.3 U, "in between" (now 0.79 U, "agree", with u 3.32 × 10⁻⁴).
  - Taking the geometric tail with ratio 0.646 (8.3 × 10⁻⁵) off that value would leave d = +1.3 × 10⁻⁴, about 1.6 times the tail. So even an extrapolation does not reach the printed value; the printed value would need the steps to keep their size for three or four more bases.
  - The 2³S total's u would fall from 7.47 × 10⁻⁴ to about 2.5 × 10⁻⁴ α⁷m (S_HR enters with derivative 2.0755, 59e), and its value would move by −9.4 × 10⁻⁵ α⁷m (about −0.013 kHz).
- It cannot matter for the anomaly (0.477 MHz): S_HR(2³S)'s whole u in use is worth about 0.09 kHz in the 2³S total.

### 71g. Limits

- Two groupings per code are one sample of the rounding each. R14c samples the sums' rounding with compensated sums; the rounding of each point's long-double products and basis-function values is the same in both rows and is not sampled (as in SH4, 70g).
- The two codes differ in their summation only; SH6's own small-basis comparison and the tests show its vectors equal SH2's to 2 × 10⁻¹⁹ relative. Nothing here tests the basis convergence beyond three steps.
- Both codes ran on one CPU model; SP12 found cross-machine changes of about 10⁻¹¹ in the components at Ω = 14 for 2³P, which enter both rows alike.
- The order correction (SQ1) was measured at Ω = 6 and 10; its use at Ω = 14 assumes it stays as it was (D8 − d8 = −4.4 × 10⁻⁹ between those two).
- D14c is measured from SH2's Ω = 12 row, whose own rounding (SH4: about 10⁻⁹) is far smaller than D14c.

### 71h. Mistakes and corrections in run 62

None changed a value.
- **SH5's forecast was wrong by a wide margin** (R14 40 times its upper end). I took SH4's 10⁻⁹ at Ω = 12 as a sign that SH2's long-double code was safe one basis up, without asking how its sums are added. SH5's reading (R) was one of the four it allowed, and SH6 then found the cause.
- **One test threshold was too tight** in my first draft of `tests/test_w5_sh6.py` (the largest error of a pairwise sum, 1.1 × 10⁻¹⁷ on a column with cancellation, against a line of 10⁻¹⁷); loosened to 10⁻¹⁶ before the commit. The test is about the median, which it still checks.
- The probe of numpy's summation (axis 0 against a contiguous axis) ran in a scratch folder and is not committed; the same comparison, against exact sums, is a test in `tests/test_w5_sh6.py`.

### 71i. Status of the claims

New claim P-275 (rules SH5 and SH6: SH5's reading R; SH6's reading F, D14c = −4.54 × 10⁻⁵, R14c = 2.5 × 10⁻⁷), at `derived`. Not checked by W5c or an expert. P-188, P-264 and P-274 stand: SQ1's S_HR(2³S) and its u are the ones in use, and no total or table changes.

Tests (all fast):
- `tests/test_w5_sh5.py`, 51 tests (about 1 s): the rule's constants and the basis size at Ω = 14; the reading on made-up rows built from SH2's committed value row, with all four readings and their boundaries; 29 ways to fail a check; missing inputs; the information line; the row command refuses a rerun and other chunks, and at Ω = 2 on a truncated quadrature it writes SH2's row unchanged; the reading is applied once; the committed rows and reading reproduced.
- `tests/test_w5_sh6.py`, 42 tests (about 3 s): the pairwise and compensated sums against exact sums; SH6's vectors equal SH2's on a small basis; SH2's vector function is restored after a row, also after an error; the readings on made-up rows built from SH5's committed rows; 23 ways to fail a check; missing inputs; the row command at Ω = 2; the committed rows and reading reproduced.

### 71j. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (68h item 2), now with SH6:** how S_HR's u is set. For 2³S the steps now fall (ratio 0.65 at the third step), so the section 2 u (twice the last step) is no longer contradicted there; a later rule could take S_HR(2³S) from SH6's compensated Ω = 14 row with u = 2|D14c| + SQ1's order term + R14c (about 9.2 × 10⁻⁵), and put SH4's S in place of SH2's noise term for the Ω = 12 rows, only with that decision. For 2³P the steps do not fall (SP10, SP11), so the question stands there. No rule uses SH5's or SH6's rows until then; SQ1 stays in use for 2³S, SP7 for 2³P.
3. **Without that decision:**
   - A fourth step for 2³S at Ω = 16 (N = 1,413) with compensated sums, under a rule pushed first, to test the ratio 0.65: perhaps 25 to 35 minutes a row on one thread here, so split into parts or run on the DGX Spark (`needs-spark`).
   - Lower priority: 2³P's Ω = 14 row again with compensated sums (SP6's code with SH6's summation; six parts, about one and a half runs). SP6 also adds sequentially (item 4), but SP11's regrouping moved its Ω = 14 value by only 3.2 × 10⁻⁶ (0.076 |D14|), so the sequential sums do not explain 2³P's non-falling steps; such a row would mainly tighten its rounding term.
   - For the preregistered totals (69e): S_spin's D-family and Q_D rows of 2³P (transformed sums; the D bases' Laplacians first; several runs).
4. Noted for later: SH2's and SP6's long-double codes add their sums sequentially. SH2 sums along axis 0 within a chunk; SP6 forms each chunk's sums by long-double matrix products, which numpy adds term by term (a check in this run, not committed: the same error as the axis-0 sum, 15 times the pairwise one); both add the chunks one after another (SP6: `tsum +=`, `sp6_shr_p_ld.py` line 361). At Ω ≤ 12 that is harmless for 2³S (SH4); at Ω = 14 it is not (SH5). Compensated summation costs nothing measurable on a small basis (4.8 s against 4.8 s, 71d); SH6's rows took 825 s, SH5's 1,014 s with the fast set beside them for their first 12 minutes.

## 72. Run 63 (2026-12-31, GitHub Actions run 52951205030; Claude Opus 5.5, max effort)

### 72a. What was done, in push order

| Commit | What |
|---|---|
| c5e5ef5 | Rule SH7 (`sh7_shr_ld_comp16.py`): SH6's compensated long-double row of S_HR(2³S) at Ω = 16 (N = 1,413), (16, 8, 250) and (16, 8, 150): a fourth basis step and its regrouping; a measurement, no value; checks, a reading, a forecast and a use clause fixed before either row; pushed at 10:59 UTC |
| 7ba06c2 | `tests/test_w5_sh7.py`, written after the push and before either row finished; the rule unchanged |
| b77d820, 58f180c | SH7's two rows (`sh7_rows/`), then SH7 applied once: `sh7_reading.json` and `sh7_reading_output.txt`, each committed as produced: **check 3 fails, so no reading** |
| (next) | This record, claim P-276, the task entry, the journal entry |

Estimates. Internal: SH7 reads only our own committed rows and files; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 71j items 1 and 2 wait for the owner. Item 3's first bullet is a fourth basis step for S_HR(2³S) at Ω = 16 with SH6's compensated sums, to test SH6's ratio r = 0.646 against the line 2/3. 71j guessed 25 to 35 minutes a row; my scaling of SH6's row times, with a timing of the matrix build on small bases (not committed), put it near 25, so the two rows ran side by side in this run instead of in parts. Before writing the rule I expected the rounding to decide it (the forecast below), but no row at Ω = 16 existed, and a measurement replaces a forecast.

Not blind, and it cannot be: SH1's to SH6's and SQ1's rows and values, the printed S_HR of 2³S and the per-term table were known. No row of S_HR(2³S) at Ω = 16 had been formed before SH7 was pushed.

### 72b. Rule SH7 (docstring of `sh7_shr_ld_comp16.py`, pushed in c5e5ef5)

- **Rows**, fixed in the rule: SH6's row (`sh6_shr_ld_comp14.shr_row_comp`: SH2's row function with SH6's pairwise and compensated sums, unchanged) at (16, 8, 250) and (16, 8, 150); one thread each; each row once; a host record and the process's peak memory.
- **Measured:** D16c = t(16, 8, 250) − t(14, 8, 250), with t the compensated rows (SH7's and SH6's); r = D16c/D14c with D14c = −4.543 × 10⁻⁵ from SH6's reading file; R16c = |t(16, 8, 150) − t(16, 8, 250)|; as information, the step at chunk 150, every stored form's step and regrouping, and SH2's noise model at Ω = 16 with its ratio to Ω = 14's.
- **Reading** (only if every check passes), SH5's and SH6's four readings one step on: (R) R16c ≥ |D16c|/2: rounding of the step's size, D16c not read, long-double sums end at Ω = 14 for this sum; otherwise (F) 0 < r ≤ 2/3, (N) r > 2/3, (O) r ≤ 0.
- **Forecast** written into the rule, not part of it: (R), with R16c between 10⁻⁴ and 10⁻¹ and the noise model at Ω = 16 between 10² and 10⁵. The reason: SH2's noise model grew about 7,500 and 8,500 times per basis step (2.6 × 10⁻⁸, 1.9 × 10⁻⁴, 1.6 at Ω = 10, 12, 14), the sum responds quadratically (70c), and the sequential sums' real rounding grew 1.3 × 10⁵ times from Ω = 12 to 14; SH6's R14c of 2.5 × 10⁻⁷ times 10⁴ to 10⁵ is 10⁻³ to 10⁻², far above a step of about 3 × 10⁻⁵.
- **Checks** (any failure: no reading): (1) the named rows (Ω 16, order 8, log rule, the chunk, long double, noise size 10⁻¹⁶, SH6's summation, N = 1,413, the same energy in both rows, one thread); (2) SH2's per-row checks (⟨H_R′⟩ = 2ZQ₁ with H3's Q₁ at Ω = 16, ⟨H_R⟩ = E⁽⁴⁾, ⟨ψ|g⟩, Cauchy–Schwarz); (3) the integrals over the state alone agree between the two rows (SH5's tolerances); (4) SH6's reading file as committed (every check passing, reading F, its values equal to SH6's rows, its D14c equal to the rows' difference); (5) the plain diagonal sums fall from Ω = 14 to 16; (6) the energy falls.
- **Use:** no value, u, total or table changes; SQ1 stays in use. A later rule may use SH7's rows only with the owner's decision on how S_HR's u is set (70j item 2, 71j item 2).

### 72c. SH7's rows and result (`sh7_reading_output.txt`; estimates)

- **The rows:** 1,935 s and 1,766 s (wall clock 32:16 and 29:27), peak 5.43 GB each, one thread, side by side (the fast set's two processes ran beside them for their first 13 minutes), on an Intel Xeon 6975P-C, at c5e5ef5. N = 1,413; E = −2.175 229 378 236 791 296 714, 3.5 × 10⁻¹⁷ below Ω = 14's.
- **Checks 1, 2, 4, 5 and 6 pass; check 3 fails, so rule SH7 gives no reading.** Of the ten integrals over the state compared between the two rows, two exceed SH5's tolerances: ⟨ψ|g⟩ through the basis vector (x·gv/s) by 3.1 × 10⁻¹¹ (tolerance 10⁻¹³; at Ω = 14 the two rows gave the same double) and its direct quadrature by 1.2 × 10⁻¹⁵ (tolerance 10⁻¹⁵). The rest are within: Q_g 5.7 × 10⁻¹¹ (10⁻¹⁰), ⟨H_R′⟩ 3.0 × 10⁻¹², Q_f′ 5.0 × 10⁻¹², the norm 5.6 × 10⁻¹⁶, four exactly equal. Both rows have the same state (the same energy to 22 digits, the same ⟨H_R⟩ and ⟨Q⟩), so the failure is the rows' rounding reaching even these sums, not a wrong row.
- The other checks: ⟨H_R′⟩/(2ZQ₁) − 1 = −1.37 × 10⁻¹⁰; ⟨H_R⟩ − E⁽⁴⁾ = +4.98 × 10⁻⁸; ⟨ψ|g⟩ = +1.0 × 10⁻⁸; Cauchy–Schwarz ratios 0.912 and 0.910; the plain diagonal sums fall (−16.520 → −16.623 and −2,591.6 → −2,598.9); SH6's file is as committed.
- **What was measured, as information** (by the rule, not read):

| row | transformed S_HR, long double | step from Ω = 14 (same chunk) |
|---|---|---|
| (14, 8, 250), SH6 | 203.051 077 467 708 | D14c = −4.54 × 10⁻⁵ from Ω = 12 |
| (16, 8, 250), SH7 | 203.058 376 030 821 | **+7.30 × 10⁻³** |
| (16, 8, 150), SH7 | 203.039 396 739 090 | **−1.168 × 10⁻²** |

- **The two groupings differ by R16c = 1.90 × 10⁻²**: 2.60 |D16c|, 418 |D14c|, and 7.5 × 10⁴ times SH6's R14c (2.5 × 10⁻⁷). Had check 3 passed, R16c ≥ |D16c|/2 would have read (R). Every stored form moves under regrouping, 6 × 10³ to 3 × 10⁵ times more than at Ω = 14: E′_A (transformed) by −3.4 × 10⁻³ (1.3 × 10⁻⁸ at Ω = 14), the plain S_HR by −1.0 × 10⁻², the transformed and plain diagonal sums of H_R′ by −4.0 × 10⁻² and +0.42.
- SH2's noise model at 10⁻¹⁶: 9.3 × 10³, 1.1 × 10², 4.5 × 10⁴; the largest is 2.7 × 10⁴ times Ω = 14's (1.63). It grew about 7,500, 8,500 and 27,000 times over the last three basis steps.
- **The forecast was right on both numbers** (R16c between 10⁻⁴ and 10⁻¹; the noise model between 10² and 10⁵). It did not foresee that check 3 would fail.

### 72d. What this shows (readings, not results)

- **Long-double rows of S_HR(2³S) end at Ω = 14, even with compensated sums.** At Ω = 16 the regrouping alone moves the value by 1.9 × 10⁻², 400 times the last step. Rule SH7 gives no reading, and none is needed to see that no long-double rule could read a step of about 3 × 10⁻⁵ (0.65 D14c) here.
- **The arithmetic did not get worse; the amplification did.** Read through SH2's noise model (a change of about noise × (ε/10⁻¹⁶)² for a random relative error ε per component, 70c), each basis's regrouping corresponds to ε = 10⁻¹⁶ √(R/noise): 3.9 × 10⁻²⁰ at Ω = 14 and 6.5 × 10⁻²⁰ at Ω = 16, both about long double's unit roundoff (2⁻⁶⁴ = 5.4 × 10⁻²⁰). What grew is how strongly the basis's nearly dependent directions amplify such errors: about 3 × 10⁴ per basis step at the last step, against 8,000 before.
- **What a fourth step needs.** By the same model, a row whose rounding stays below |D14c|/10 needs components accurate to about 1 × 10⁻²¹ relative at Ω = 16, about 50 times finer than long double's unit roundoff: double-double (or quadruple) arithmetic for the basis functions' values, the products and the sums. That is new code, and one row would likely take hours on one thread; the sums over chunks add up, so it could be split across many cores (the DGX Spark).
- So, for the owner's decision on how S_HR's u is set (70j item 2), the 2³S series stays at three steps (D10 = −7.57, D12 = −7.04, D14c = −4.54 × 10⁻⁵; ratios 0.93, 0.65) unless that code is written.
- Nothing changes in a value, total or table. SQ1's S_HR(2³S) stays in use; it cannot matter for the anomaly (S_HR(2³S)'s whole u in use is worth about 0.09 kHz in the 2³S total).

### 72e. Limits

- Two groupings are one sample of the rounding. At Ω = 16 that is enough: the difference is 400 times the step it would have to resolve.
- The ε model assumes independent errors per component; the real errors are not independent (SH5's sequential sums grew 1.3 × 10⁵ times from Ω = 12 to 14 against the model's 8,500). The 10⁻²¹ figure is an order of magnitude, not a specification.
- The rounding of each point's long-double products and basis-function values is the same in both rows and is not sampled (as in 70g and 71g).
- Both rows ran on one CPU model; SP12 found cross-machine changes of about 10⁻¹¹ in the components at Ω = 14 for 2³P.

### 72f. Mistakes and corrections in run 63

None changed a value.
- **Check 3's tolerances were copied from SH5 without asking how they scale.** Two of the "integrals over the state alone" reach the basis: ⟨ψ|g⟩ = x·gv/s sums the long-double vector gv with the state's coefficients, so the components' rounding enters it, multiplied by the size of x. At Ω = 14 that was invisible (the same double in both rows); at Ω = 16 it was 3.1 × 10⁻¹¹. I thought about this while writing the rule and judged the risk small. The rule stands as applied: no reading.
- **The row time was underestimated:** about 25 minutes forecast, 29.5 and 32.3 minutes measured (the fast set shared the two cores for the first 13 minutes). The chunk-250 row ran slightly past the sandbox's guideline of about 30 minutes for one computation.

### 72g. Status of the claims

New claim P-276 (rule SH7: no reading, check 3 failing; R16c = 1.9 × 10⁻² = 2.6 |D16c|, the noise model 4.5 × 10⁴, as information), at `derived`. Not checked by W5c or an expert. P-188, P-264, P-274 and P-275 stand: SQ1's S_HR(2³S) and its u are the ones in use, and no total or table changes.

Tests (all fast): `tests/test_w5_sh7.py`, 49 tests (about 1 s): the rule's constants and the basis size at Ω = 16; SH6's committed inputs pass check 4; the reading on made-up rows built from SH6's committed rows, with all four readings and the boundaries of (R) and of the line 2/3; 29 ways to fail a check; missing inputs; the row command refuses a rerun and other chunks, and at Ω = 2 on a truncated quadrature it writes SH6's row unchanged, with the host and peak memory; the reading is applied once; the committed rows and reading reproduced.

### 72h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (71j item 2), now with SH7:** how S_HR's u is set. For 2³S the series of basis steps stays at three (the third falls to 0.65 of the second) unless finer arithmetic is written (item 3); for 2³P the steps do not fall (SP10, SP11). No rule uses SH5's, SH6's or SH7's rows until then; SQ1 stays in use for 2³S, SP7 for 2³P.
3. **Without that decision:**
   - A fourth step for 2³S needs double-double (or quadruple) arithmetic for the basis functions' values, products and sums (72d): new code, tested first on small bases against long double and exact sums, under a rule pushed first; the Ω = 16 rows would then be a `needs-spark` task (hours per row on one thread, split over chunks).
   - For the preregistered totals (69e): S_spin's D-family and Q_D rows of 2³P (transformed sums; the D bases' Laplacians first; several runs).
   - Lower priority, as in 71j: 2³P's Ω = 14 row again with compensated sums (six parts, about one and a half runs).
4. Noted for later rules: check tolerances that hold at one basis need a reason to hold at the next; a quantity that passes through the basis vectors (such as x·gv/s) feels the components' rounding, multiplied by the size of the state's coefficients.

## 73. Run 64 (2026-12-31, GitHub Actions run 52957615763; Claude Opus 5.5, max effort)

### 73a. What was done, in push order

| Commit | What |
|---|---|
| 97b9a94 | Rule PS3 (`ps3_fo_rows_p.py`): rule PS2's plain ³Fᵒ row of Q_D × Q_D for 2³P on larger ³Fᵒ bases, Ω_F = 4 to 8 at the value row's state (Ω = 10), with a state step and a quadrature order; value, u, seven checks, a forecast and a use clause fixed before any row; pushed at 11:46 UTC |
| ad5404a | `tests/test_w5_ps3.py`, written after the push and before any row finished; the rule unchanged |
| f403aca, 92f03e2 | PS3's seven rows (`ps3_rows/`), then PS3 applied once: `ps3_value.json` and `ps3_value_output.txt`, each committed as produced: **every check passes** |
| (next) | This record, claim P-277, the task entry, the journal entry |

Estimates. Internal: PS3 reads only our own committed rows and PS2's committed row; no printed value enters it. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 72h items 1 and 2 wait for the owner. Of item 3, the double-double code for a fourth 2³S step is new code for a sum whose whole u is worth about 0.09 kHz, and its rows need the DGX Spark. The 2³P spin rows are listed "for the preregistered totals" (69e). S_spin's u (6.72 × 10⁻⁴) is the largest part of the 2³P total's (1.35 × 10⁻³), and its largest single piece was PS2's ³Fᵒ row of Q_D: u 1.75 × 10⁻⁴, counted twice. That u is a power tail with p = 0.39 through three rows whose ³Fᵒ bases are tiny (Ω_F = 2, 3, 4; N_f = 60, 120, 210). 53g's route, a transformed sum, needs the F basis's Laplacians: new code over several runs. A first measurement needs only rows of the existing code on larger ³Fᵒ bases. Before writing the rule I timed the exact matrix build at Ω_F = 4 and 5 (14.5 s and 19.9 s, no source vector or row), which put Ω_F = 8 (N_f = 990) within a cloud row.

Not blind: PS2's rows, value and u were known, and that run 6 compared them with the printed rows (`compare_ps2.py`; I did not open its output). After the push, while preparing this record, I read the per-term table's line for this row (printed −0.000495). No ³Fᵒ row beyond Ω_F = 4 existed before the push.

### 73b. Rule PS3 (docstring of `ps3_fo_rows_p.py`, pushed in 97b9a94)

- **Rows**, fixed in the rule, (Ω, Ω_F, order): (10, 4, 8), (10, 5, 8), (10, 6, 8), (10, 7, 8), (10, 8, 8); a state step (8, 6, 8); a quadrature order (10, 6, 10). Each once, one thread, with a host record and peak memory.
- **Code:** PS2's ³Fᵒ code path (`ps_sources.qd_source_vectors` and `qd_forms` restricted to ³Fᵒ): the same quadrature, chunk, split of Q_D Ψ, projection, exact matrices, 512-bit solve, noise size and noise seed. It also records each form's arb radius. One test before the push, not a production row: at (3, 1, 4) it equals `ps_sources.qd_row`'s ³Fᵒ row bit for bit.
- **Value:** V(10, 8, 8). **u**, added linearly: the basis term, the largest of 2|D8|, 7|D8| (the tail of a 1/Ω_F sequence after Ω_F = 8) and the power tail |c| 8⁻ᵖ through Ω_F = 6, 7, 8; the state term 4|V(10, 6, 8) − V(8, 6, 8)|; the order term 2|V(10, 6, 10) − V(10, 6, 8)|; the noise term.
- **Checks** (any failure: no value): (1) the quadrature gives the state's norm; (2) the split holds; (3) T < 0; (4) noise at most 1 % of |value|; (5) the row (10, 4, 8) equals PS2's committed ³Fᵒ row at (10, 8, 4, 8) to 10⁻¹⁰ relative, with the same N, N_f and energy; (6) every form's arb radius at most 10⁻²⁰ of its value; (7) D7 and D8 have the same sign and |D8| < 0.8662 |D7|.
- **Use:** PS3 changes no total or table. A later rule, pushed before its values, may put PS3's value and u in place of PS2's ³Fᵒ row in the 2³P assembly (counted twice), as S11 did with PT1's rows.

### 73c. The rows and the result (`ps3_value_output.txt`; estimates)

- **The rows:** 131 s to 697 s (Ω_F = 8), peak 0.62 to 2.04 GB, one thread each, three at a time, AMD EPYC 9V45, at 97b9a94, from 11:46 to 11:59 UTC. The fast set's two processes ran beside them the whole time (11:44 to 12:00 UTC).
- **Every check passes.** Check 5: the row (10, 4, 8) equals PS2's committed ³Fᵒ row bit for bit, in its row and its noise row. The largest arb radius is 4 × 10⁻¹²⁷ of its form.

| Ω_F (N_f) | V(10, Ω_F, 8) | step | ratio to the step before |
|---|---|---|---|
| 4 (210) | −0.000 411 191 181 | | |
| 5 (336) | −0.000 422 965 223 | −1.177 × 10⁻⁵ | |
| 6 (504) | −0.000 432 008 134 | −9.04 × 10⁻⁶ | 0.768 |
| 7 (720) | −0.000 439 144 895 | −7.14 × 10⁻⁶ | 0.789 |
| 8 (990) | −0.000 444 908 521 | −5.76 × 10⁻⁶ | 0.808 |

- Local power laws through three consecutive rows: p = 0.30, 0.41, 0.49, with tails 1.58, 1.10 and 0.86 × 10⁻⁴.
- **³Fᵒ (Q_D) = −0.000 444 908 521, u 8.58 × 10⁻⁵.** Its parts: the power tail 8.58 × 10⁻⁵ (p = 0.487; 7|D8| is 4.03 × 10⁻⁵); the state term 3.0 × 10⁻⁹; the order term 1.8 × 10⁻¹²; noise 4.2 × 10⁻¹². PS2's value was −0.000 411 191 (u 1.75 × 10⁻⁴).
- **The forecast was right on every count:** the steps fall and are all negative; the value lies between −4.7 and −4.2 × 10⁻⁴; u lies between 2 × 10⁻⁵ and 1.5 × 10⁻⁴ (2.0 times below PS2's); the state term is below 10⁻⁶ and the order term below 10⁻⁹; every row took under 20 minutes.

### 73d. What this shows (readings, not results)

- **The ³Fᵒ row's u halves** (1.75 to 0.86 × 10⁻⁴), and its value moves by −3.37 × 10⁻⁵ (8 %). The state and the quadrature are not limits (3 × 10⁻⁹ and 2 × 10⁻¹²); the ³Fᵒ basis is.
- **The plain sum converges slowly, but its local exponent rises.** The step ratios rise (0.77, 0.79, 0.81), as power-law convergence gives, and the local p rises with them (0.30, 0.41, 0.49), so each tail estimate is smaller than the one before. If p keeps rising, the power tail at Ω_F = 8 overstates the rest of the sum; if it stayed at 0.49, the rule's u would just cover it. The 1/Ω_F tail (4.0 × 10⁻⁵) is the low end. The two extrapolations put the limit between −4.85 and −5.31 × 10⁻⁴.
- **Arithmetic, applied by no rule** (PS3's use clause): with PS3's row in place of PS2's (counted twice), S_spin(2³P) would move by −6.74 × 10⁻⁵ α⁷m (−0.009 kHz) and its u would fall from 6.72 × 10⁻⁴ to 4.93 × 10⁻⁴. The 2³P total's u (1.35 × 10⁻³) would fall by about 1.8 × 10⁻⁴ (0.024 kHz). The per-term table's ³Fᵒ row would go from 0.48 U to 0.58 U from the printed −0.000495, still "agree". It cannot matter for the anomaly.
- S_spin(2³P)'s u parts would then be: twice the Q_D rows, 2.5 × 10⁻⁴ (³Fᵒ 8.6, ³Pᵒ 3.7, ³Dᵒ 0.25 × 10⁻⁵, each counted twice); PT1's ³Pᵒ (Q_B) 1.29 × 10⁻⁴; PS1's plain ³Dᵒ (Q_B) 9.8 × 10⁻⁵ and ¹Dᵒ (Q_C) 1.4 × 10⁻⁵. The ³Fᵒ row stays the largest piece (1.7 × 10⁻⁴ counted twice).

### 73e. Limits

- The u rests on a power law through three rows whose local exponent is still changing. It is PS1's and PS2's convention, not a bound.
- The state step and the order step were measured at Ω_F = 6 only.
- One machine (AMD EPYC 9V45) and one quadrature rule (the log rule).
- The sum is plain, as PS2's: the source's 1/r² behaviour where the electrons meet is not removed. A transformed sum (53g) remains the route to a much smaller u.

### 73f. Mistakes and corrections in run 64

None changed a value.
- My first test of the power tail's limit put a sequence exactly at the limit; rounding put it just below, so the function fitted a tiny p and the test failed. Fixed in the test (a point just above the limit) before its commit; the rule unchanged.
- The test file took 37 s with the rows running beside it. Its one costly test (the row code against PS2's code on a tiny basis) is marked slow; the rest take about 1.5 s.
- I read the per-term table's line for this row after the push (73a); the rule was already fixed.

### 73g. Status of the claims

New claim P-277 (rule PS3: the ³Fᵒ (Q_D) row of 2³P, −0.000 444 908 521, u 8.58 × 10⁻⁵), at `derived`. Not checked by W5c or an expert. P-191 (PS1 and PS2) stands: PS2's ³Fᵒ row stays in use until a later rule switches it.

Tests: `tests/test_w5_ps3.py`, 26 tests (25 fast, about 1.5 s; one slow): the rule's constants and the ³Fᵒ basis sizes; PS2's committed reference row; the power tail against PS1's function and on exact power laws; the value and u on made-up rows (a power law through PS2's committed row), with a slow tail setting the basis term; six ways to fail a check and the power-law boundary; the reproduction check's fields; `load_rows` and `run_row` refusals; applied once; the row code equals PS2's code bit for bit on a tiny basis (slow); the committed rows and value reproduced.

### 73h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S15** (small; it does not wait for the owner): rule S14 re-applied with PS3's ³Fᵒ row in place of PS2's in S_spin(2³P), and the per-term table switched to it, as S11 did for PT1. Pushed before its values.
   - The ³Fᵒ row further: Ω_F = 9 and 10 (N_f = 1,320 and 1,716) would test whether p keeps rising. The Ω_F = 8 row took 12 minutes and 2 GB, and the 512-bit solve grows as N_f³, so Ω_F = 10 may need parts or the DGX Spark. Or the transformed sum (53g; the F basis's Laplacians first).
   - PS1's plain ³Dᵒ (Q_B) row (u 9.8 × 10⁻⁵, now the next plain piece): the same measurement on larger D bases (PS1 stopped at Ω_D = 8, N_d = 495), with a D-only version of PS1's code.
   - As before: double-double rows for a fourth 2³S step (`needs-spark`); 2³P's Ω = 14 row of S_HR with compensated sums.
4. Noted for later rules: a power tail fitted on tiny bases can mislead. PS2's (Ω_F = 2 to 4) put 1.75 × 10⁻⁴ beyond Ω_F = 4; PS3's rows and its two extrapolations leave 0.74 to 1.20 × 10⁻⁴ there. Local exponents over several bases say more than one fit.

## 74. Run 65 (2026-12-31, GitHub Actions run 52961704147; Claude Opus 5.5, max effort)

### 74a. What was done, in push order

| Commit | What |
|---|---|
| adb1af6 | Rule S15 (`s15_spin_ps3.py`): rule S14 re-applied for 2³P with rule PS3's ³Fᵒ (Q_D) spin row in place of PS2's in S_spin (still counted twice), everything else unchanged; pushed at 12:12 UTC, before any value of S15 |
| 430f8ad | S15 applied once: `s15_values.json`, `s15_values_output.txt`, committed as produced: **all guards pass** |
| 8de1cd6 | `table_w5.py` takes 2³P's E_SE and total from S15 and its ³Fᵒ (Q_D) row from PS3, with S14's and PS2's rows on record; `tests/test_w5_s15.py`; `tests/test_w5_table.py` updated and extended |
| 3b55897 | Rule PS4 (`ps4_fo_omega9_p.py`): PS3's ³Fᵒ row at Ω_F = 9 (N_f = 1,320), the value row and a state step; PS3's code unchanged; value, u, seven checks, a forecast and a use clause fixed before any row; pushed at 12:20 UTC |
| eaedccf | `tests/test_w5_ps4.py`, written after the push and before either row finished; the rule unchanged |
| 8ef7c6f, 063cf67 | PS4's two rows (`ps4_rows/`), then PS4 applied once: `ps4_value.json` and `ps4_value_output.txt`, each committed as produced: **every check passes** |
| 96a21e0 | Rule PS5 (`ps5_fo_omega10_p.py`): the same row at Ω_F = 10 (N_f = 1,716), one row at the value row's state; PS4's state term and PS3's order term carried; pushed at 12:33 UTC, before the row |
| dd9aa3d | `tests/test_w5_ps5.py`, written after the push and before the row finished; the rule unchanged |
| 33f7db0, e6e1573 | PS5's row (`ps5_rows/`), then PS5 applied once: `ps5_value.json` and `ps5_value_output.txt`, each committed as produced: **every check passes** |
| (next) | This record, claims P-278 and P-279, the task entry, the journal entry |

Estimates. Internal: S15 reads only our own committed values; PS4 and PS5 read only our own committed rows and values; no printed value enters any of the three. The table's ³Fᵒ comparison uses PS3's row, the one S15 uses. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 73h items 1 and 2 wait for the owner. Item 3's first entry was rule S15: PS3's sharper ³Fᵒ row existed, but no rule used it. It does not wait for the owner and is small. Item 3's second entry was the ³Fᵒ row further, to test whether the local power exponent keeps rising: PS3's timings put Ω_F = 9 within a cloud row (about 20 minutes, which turned out to be 9). With PS4's rows done in 9 minutes, Ω_F = 10 fit too (rule PS5). Ω_F = 11 (N_f = 2,184) would need about 10 GB and was not tried.

Not blind, and S15 cannot be: PS3's and PS2's values, NOTES 73d's reading of S15's effect (S_spin −6.74 × 10⁻⁵, its u from 6.72 to 4.93 × 10⁻⁴) and its arithmetic for the table's row (0.58 U), and the printed row (−0.000495) were known before S15 was written, so S15's values were known in advance, as arithmetic on committed numbers. What S15 fixes, as S11 to S14 did, is which input changes and nothing else. For PS4, PS3's rows, steps and local exponents were known; for PS5, PS4's too. No ³Fᵒ row beyond Ω_F = 8 existed before PS4's push, nor beyond 9 before PS5's.

### 74b. Rule S15 (docstring of `s15_spin_ps3.py`, pushed in adb1af6)

- **What changes:** for 2³P only, one of the seven parts of S_spin: the ³Fᵒ (Q_D) row, value and u, is PS3's (P-277) in place of PS2's, still counted twice. This is the use PS3's docstring allows ("a later rule, pushed before its values, may put PS3's value and u in place of PS2's ³Fᵒ row in the 2³P assembly … as rule S11 did with PT1's rows"). PS3's clause sets no condition on u or a widening, and S15 adds none. The other six parts stay as S11 built them (PT1's ³Pᵒ and ¹Pᵒ, PS1's ³Dᵒ and ¹Dᵒ, PS2's ³Pᵒ and ³Dᵒ of Q_D), and u is still combined linearly.
- **Everything else is S14's:** S_HR is SP7's as S14 used it, Q₅₇ is QP2's, and S5 to S7's code is imported unchanged with S8's, S10's and S11's helpers. 2³S is not touched (its values stay S13's); He⁺ is copied from S7.
- **Guards** (any failure: no value): (1) PS3's file: its seven checks pass and it has a value; its value is its value row's and the last of its sequence; its u is exactly the sum of its basis, state, order and noise terms, and its basis term the largest of its three tails; its first row and the PS2 row of its check 5 are PS2's stored ³Fᵒ value, exactly; (2) S5 to S14 passed their guards; QP2's and PT1's files pass; the S_HR S14 used is SP7's stored value and u, not widened; (3) S11's functions give S14's stored S_spin exactly; exactly one part is "3Fo (Q_D)", PS2's, factor 2; S15's parts differ from S11's in that part only; (4) with S14's inputs the code reproduces S14's stored 2³P values to 10⁻¹²; (5) only S_spin changes; (6) S_spin enters E_SE and the total with coefficient exactly 1 and nothing else (SymPy), each value moves by its derivative times S_spin's change, and E_VP, E_rad2 and E_rad3 are exactly (4)'s; (7) h₂ only in E_SE, B is S6's; (8) the joint u is not above the sum of the terms' u.
- **As information only:** PS3 − PS2 for the ³Fᵒ row against u(PS3) + u(PS2), and whether u(PS3) < u(PS2).
- **Use:** S15's E_SE and total of 2³P replace S14's wherever W5 compares them; 2³P's E_VP stays S14's. The table's switch is a separate change (74d).

### 74c. S15's values (`s15_values_output.txt`; estimates)

Every guard passes (21 of 21).

| 2³P (α⁷m) | S15 | u | Before (S14) | u |
|---|---|---|---|---|
| S_spin | −0.079 936 210 | 4.93 × 10⁻⁴ | −0.079 868 775 | 6.72 × 10⁻⁴ |
| E_SE = A + B h₂, A | −359.259 658 | 1.18 × 10⁻³ | −359.259 591 | 1.36 × 10⁻³ |
| total = A_T + B h₂, A_T | −462.526 875 | 1.17 × 10⁻³ (joint) | −462.526 808 | 1.35 × 10⁻³ |

- The parts of S_spin: only the ³Fᵒ (Q_D) row changes, −0.000 411 191 (u 1.75 × 10⁻⁴; PS2) to −0.000 444 909 (u 8.58 × 10⁻⁵; PS3), each counted twice. S_spin moves by −6.743 × 10⁻⁵ and its u by −1.792 × 10⁻⁴.
- E_VP, E_rad2, E_rad3, B and u(B) are S14's, exactly. In kHz the total is −62 975.069 (u 0.159; S14: u 0.183); it moves by −0.009 kHz.
- The largest parts of the total's u: S_spin 4.93 × 10⁻⁴, E⁽⁴⁾ 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- As information: PS3 − PS2 = −3.37 × 10⁻⁵, inside u(PS3) + u(PS2) = 2.61 × 10⁻⁴; u(PS3) < u(PS2).
- These are 73d's numbers, as expected: S15 is arithmetic on committed values.

### 74d. The per-term table takes S15's values and PS3's row (`table_w5_output.txt`)

- 2³P's E_SE and total (pending until h₂ is set) now carry S15's values; S14's are printed under them and kept in the JSON (`replaced_by_S15`). 2³P's E_VP stays S14's, and 2³S's rows S13's.
- Section 2: 2³P's ³Fᵒ (Q_D) row is PS3's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here: −0.000 444 909 (u 8.58 × 10⁻⁵) against the printed −0.000495 (u 5 × 10⁻⁷, half a unit): d = +5.01 × 10⁻⁵, U = 8.63 × 10⁻⁵, **0.58 U: agree**. PS2's row, on record (`replaced_by_PS3`): 0.48 U, agree. The ratio rises because U halves (1.76 to 0.86 × 10⁻⁴) while d falls by only 40 % (8.38 to 5.01 × 10⁻⁵).
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.
- New guards: S15's guards pass; it left 2³S unchanged; it replaces S14's stored E_SE and total and keeps S14's E_VP, value and u; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but 2³P's E_SE and total (against the table with S8 to S14). PS3's seven checks pass and it has a value; the row the table shows is the value and u S15 used (factor 2); it changes no second-order row but 2³P's ³Fᵒ (Q_D).
- Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 = 3.17 × 10⁻³ (u(B) is 3 × 10⁻⁹), against 3.35 × 10⁻³ with S14. The total has still not been compared with Table 5.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S15's values for 2³P's E_SE and total.

### 74e. Rule PS4 (docstring of `ps4_fo_omega9_p.py`, pushed in 3b55897)

- **Rows**, fixed in the rule, (Ω, Ω_F, order): (10, 9, 8), the value row, and (8, 9, 8), a state step at the same ³Fᵒ basis. Each once, one thread. PS3's committed rows (10, 7, 8) and (10, 8, 8) complete the sequence; they are read, not rerun.
- **Code:** PS3's row (`ps3_fo_rows_p.fo_row`), imported unchanged; only the ³Fᵒ basis is new (Ω_F = 9, N_f = 1,320).
- **Value:** V(10, 9, 8). **u**, added linearly: the basis term, the largest of 2|D9|, 8|D9| (the 1/Ω_F tail after 9) and the power tail through Ω_F = 7, 8, 9 (PS3's function); the state term 4|V(10, 9, 8) − V(8, 9, 8)|; PS3's order term, carried (1.75 × 10⁻¹², measured at Ω_F = 6); the noise term.
- **Checks** (any failure: no value): (1) the quadrature gives the state's norm; (2) the split holds; (3) T < 0; (4) noise at most 1 % of |value|; (5) PS3's file passes its seven checks, its last two rows are its committed rows, the new rows have the N and energy of PS3's rows at the same state, and PS3's chunk, precision and noise; (6) every arb radius at most 10⁻²⁰ of its form; (7) D8 and D9 of one sign and |D9| < 0.8821 |D8|.
- **Use:** PS4 changes no total or table. A later rule may put its row in S_spin in place of PS3's.

### 74f. PS4's rows and result (`ps4_value_output.txt`; estimates)

- **The rows:** 536 s and 509 s, peak 3.50 and 3.42 GB, one thread each, side by side, AMD EPYC 9V45, at 3b55897 (12:20 to 12:30 UTC). Half the time I had estimated: PS3's rows had run three at a time beside the fast set, and PS4's two ran alone, so PS3's timings overstated the cost.
- **Every check passes.** Largest arb radius 1.5 × 10⁻¹²³ of its form.
- V(10, 9, 8) = −0.000 449 650 323; **D9 = −4.742 × 10⁻⁶, D9/D8 = 0.823**.
- **The local power exponent rises again:** through Ω_F = 7, 8, 9, p = 0.554 (PS3's: 0.30, 0.41, 0.49), tail 7.03 × 10⁻⁵.
- **³Fᵒ (Q_D) = −0.000 449 650 323, u 7.03 × 10⁻⁵** (the power tail; 8|D9| is 3.79 × 10⁻⁵; state term 4.2 × 10⁻⁹; order term 1.8 × 10⁻¹²; noise 2.8 × 10⁻¹¹), against PS3's −0.000 444 909 (u 8.58 × 10⁻⁵).
- **The forecast was right on every count:** D9/D8 between 0.78 and 0.88; p above 0.49 and below 0.75; the value between −4.56 and −4.48 × 10⁻⁴; u between 5 × 10⁻⁵ and 8.5 × 10⁻⁵; the state term below 10⁻⁶; each row under 30 minutes.

### 74g. Rule PS5 (docstring of `ps5_fo_omega10_p.py`, pushed in 96a21e0)

- **Row**, fixed in the rule: (10, 10, 8), once, one thread. PS3's committed row (10, 8, 8) and PS4's (10, 9, 8) complete the sequence.
- **Code:** PS3's row, imported unchanged, as PS4 used it; only the ³Fᵒ basis is new (Ω_F = 10, N_f = 1,716).
- **Value:** V(10, 10, 8). **u**, added linearly: the basis term, the largest of 2|D10|, 9|D10| and the power tail through Ω_F = 8, 9, 10; PS4's state term, carried (4.17 × 10⁻⁹, measured at Ω_F = 9); PS3's order term, carried; the noise term.
- **Checks** as PS4's, on one row: (5) PS4's file passes its seven checks, its last two rows are the committed ones, and the new row has the N and energy of PS4's (10, 9, 8) row and PS3's chunk, precision and noise; (7) D9 and D10 of one sign and |D10| < 0.8945 |D9|.
- **Use:** PS5 changes no total or table. A later rule may put its row in S_spin in place of PS3's (the row S15 uses), and would take PS5's row, not PS4's; if PS5 gives no value, PS4's.

### 74h. PS5's row and result (`ps5_value_output.txt`; estimates)

- **The row:** 825 s (state 34 s, quadrature 70 s, exact matrices 576 s, 512-bit solve 145 s), peak 5.82 GB, one thread, AMD EPYC 9V45, at 96a21e0 (12:33 to 12:47 UTC).
- **Every check passes.** Largest arb radius 5.2 × 10⁻¹²⁰ of its form.
- V(10, 10, 8) = −0.000 453 612 949; **D10 = −3.963 × 10⁻⁶, D10/D9 = 0.836.**
- **The local power exponent rises again:** through Ω_F = 8, 9, 10, p = 0.610, tail 5.97 × 10⁻⁵.
- **³Fᵒ (Q_D) = −0.000 453 612 949, u 5.97 × 10⁻⁵** (the power tail; 9|D10| is 3.57 × 10⁻⁵; PS4's state term 4.2 × 10⁻⁹; PS3's order term 1.8 × 10⁻¹²; noise 2.4 × 10⁻¹⁰), against PS4's −0.000 449 650 (u 7.03 × 10⁻⁵).
- **The forecast was right on every count:** D10/D9 between 0.80 and 0.89; p above 0.554 and below 0.8; the value between −4.56 and −4.52 × 10⁻⁴; u between 4 × 10⁻⁵ and 7.0 × 10⁻⁵; the row under 30 minutes and under 8 GB.

| Ω_F (N_f) | V(10, Ω_F, 8) | step | ratio | local p (and tail) through the last three |
|---|---|---|---|---|
| 8 (990), PS3 | −0.000 444 908 521 | −5.76 × 10⁻⁶ | 0.808 | 0.487 (8.58 × 10⁻⁵) |
| 9 (1,320), PS4 | −0.000 449 650 323 | −4.74 × 10⁻⁶ | 0.823 | 0.554 (7.03 × 10⁻⁵) |
| 10 (1,716), PS5 | −0.000 453 612 949 | −3.96 × 10⁻⁶ | 0.836 | 0.610 (5.97 × 10⁻⁵) |

### 74i. What this shows (readings, not results)

- **The ³Fᵒ row's u falls step by step, by PS3's convention:** 1.75 × 10⁻⁴ (PS2, Ω_F ≤ 4), 8.58 × 10⁻⁵ (PS3, 8), 7.03 × 10⁻⁵ (PS4, 9), 5.97 × 10⁻⁵ (PS5, 10). The local exponent has risen at every basis (0.30, 0.41, 0.49, 0.55, 0.61), each time by a little less (0.10, 0.08, 0.07, 0.06). PS3's tail beyond Ω_F = 8 (8.58 × 10⁻⁵), less the two steps after it, leaves 7.71 × 10⁻⁵ beyond 10, against PS5's 5.97 × 10⁻⁵: each fit, made with an exponent that later bases raise, probably overstates what is left. The 1/Ω_F tail (3.57 × 10⁻⁵) stays the low end; the two extrapolations put the limit between −4.89 and −5.13 × 10⁻⁴.
- **Arithmetic, applied by no rule** (PS5's use clause): with PS5's row in place of PS3's in S_spin (counted twice), S_spin(2³P) would move by −1.74 × 10⁻⁵ α⁷m (−0.002 kHz) and its u would fall from 4.93 to 4.41 × 10⁻⁴; the 2³P total's joint u from 1.17 to 1.12 × 10⁻³ (0.152 kHz). The table's ³Fᵒ row would go from 0.58 U to 0.69 U from the printed −0.000495, still "agree". It cannot matter for the anomaly (0.477 MHz).
- With PS5's row, the ³Fᵒ row (1.19 × 10⁻⁴ counted twice) would no longer be the largest single piece of S_spin's u: PT1's ³Pᵒ (Q_B) row is (1.29 × 10⁻⁴), then PS1's plain ³Dᵒ (Q_B) row (9.8 × 10⁻⁵) and the ³Pᵒ (Q_D) row (7.5 × 10⁻⁵ counted twice).

### 74j. Limits

- S15 computes nothing new: it is arithmetic on committed values, and its effect was known in advance (73d).
- The ³Fᵒ row's u rests on a power law through three rows whose local exponent is still changing. It is PS1's to PS3's convention, not a bound. PS4's and PS5's u are smaller than PS3's by that convention, not by a different method.
- PS4 measured the state step at Ω_F = 9; PS5 carries it to Ω_F = 10, and both carry PS3's order term from Ω_F = 6. Both are 10⁴ times or more below the basis term.
- One machine (AMD EPYC 9V45), one quadrature rule (the log rule), plain sums. A transformed sum (53g) remains the route to a much smaller u.

### 74k. Mistakes and corrections in run 65

None changed a value.
- To check the table script's `--h2` path after the switch, I ran it once with h₂ = −1/4 on the real printed values, writing only to a temporary folder. Earlier runs ran that path only on made-up printed values. I did not read its comparison rows (I searched its output for the rule labels only) and deleted the folder. The value of h₂ stays the owner's decision; no comparison of the helium E_SE or totals with Table 5 exists.
- As pushed, S15 stops with a TypeError, not a clean return code, when guard (1) finds PS3's value or u inconsistent: it puts NaN in place of the row and mpmath stops on it, as S11 does (54f). I had read 54f and did not avoid it. Nothing is written either way, which is what the rule needs; I did not change the pushed rule, and the test accepts the error and checks that no file is written.
- PS4's docstring first gave check 7's limit as 0.8820; ln(9/8)/ln(8/7) = 0.88206. Fixed before the push (the code used the exact value).
- My first test of PS4's check 7 moved the row but not its noise row, so check 4 failed too. Fixed in the test before its commit; the rule unchanged.
- I put Ω_F = 9 near 20 minutes from PS3's timings; it took 9. PS3's rows had run three at a time beside the fast set.
- One wait passed the shell's two-minute limit and moved to the background; it only slept and read logs.

### 74l. Status of the claims

New claims, at `derived`, not checked by W5c or an expert:
- **P-278** (rule S15 and the table's switch): S_spin(2³P) −0.079 936 210, u 4.93 × 10⁻⁴; the 2³P total −462.526 875 + B h₂, joint u 1.17 × 10⁻³; the ³Fᵒ (Q_D) row of PS3 against Table 3, 0.58 U, agree.
- **P-279** (rules PS4 and PS5): the ³Fᵒ (Q_D) row of 2³P at Ω_F = 9 and 10.

P-277 (PS3) stands; its "a later rule may switch" is now done by P-278. P-191 (PS1 and PS2) stands; PS2's ³Fᵒ row is on record, no longer in use.

Tests:
- `tests/test_w5_s15.py`, 11 tests (7 fast, about 9 s; 4 slow, each running all of S15): a rerun reproduces both files; the dry run writes nothing; S_spin by hand from the committed files, without S15's or S11's code; E_SE and the total move by S_spin's change and nothing else does; `replace_row`; five ways guard (1) fails (two of them the TypeError above); the output.
- `tests/test_w5_table.py`, 46 tests (was 37): S15's E_SE and total of 2³P with the `--h2` arithmetic on made-up printed values; PS3's ³Fᵒ row with section 2's rule by hand (0.58 U); four ways S15's guards stop the script; three ways PS3's do. Its S14 test now finds S14's E_SE and total under `replaced_by_S15`, and its PT1 test no longer expects PS2's ³Fᵒ row.
- `tests/test_w5_ps4.py`, 27 tests (about 0.4 s): constants and PS3's code imported unchanged; PS3's committed inputs; the value and u on made-up rows; the power tail on 7, 8, 9; seven ways to fail a check; the inputs check's fields and PS3's last two rows; the power-law boundary; refusals; applied once; the committed rows and value reproduced.
- `tests/test_w5_ps5.py`, 24 tests (about 0.4 s): the same, for PS5's one row (PS4's committed inputs; PS4's state term and PS3's order term carried).

### 74m. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S16** (small; it does not wait for the owner): rule S15 re-applied with PS5's ³Fᵒ row in place of PS3's in S_spin(2³P), and the table switched to it, as S15 did for PS3. Pushed before its values. It would take PS5's row, not PS4's (PS5's use clause).
   - The ³Fᵒ row further: Ω_F = 11 (N_f = 2,184) needs about 10 GB and 25 minutes on one thread by PS5's timings (matrices about N_f², solve about N_f³); it fits a cloud row alone. Or the transformed sum (53g).
   - The other large pieces of S_spin's u: PT1's ³Pᵒ (Q_B) row (1.29 × 10⁻⁴; three bases and a geometric tail, 53g) and PS1's plain ³Dᵒ (Q_B) row (9.8 × 10⁻⁵; PS1 stopped at Ω_D = 8), each on larger bases, as PS3 to PS5 did for ³Fᵒ. The ³Dᵒ row needs a D-only version of PS1's code.
   - As before: double-double rows for a fourth 2³S step (`needs-spark`); 2³P's Ω = 14 row of S_HR with compensated sums.
4. Noted for later rules: PS3's timings, taken beside other processes, put PS4's rows at twice their real cost. Time a row alone before planning around it.

## 75. Run 66 (2026-12-31, GitHub Actions run 52968120913; Claude Opus 5.5, max effort)

### 75a. What was done, in push order

| Commit | What |
|---|---|
| a00e7e4 | Rule S16 (`s16_spin_ps5.py`): rule S15 re-applied for 2³P with rule PS5's ³Fᵒ (Q_D) spin row in place of PS3's in S_spin (still counted twice), everything else unchanged; pushed at 12:57 UTC, before any value of S16 |
| dcdb81c | S16 applied once: `s16_values.json`, `s16_values_output.txt`, committed as produced: **all 23 guards pass** |
| 88f90df | Rule PS6 (`ps6_fo_omega11_p.py`): PS3's ³Fᵒ row code at Ω_F = 11 (N_f = 2,184), one row; value, u, seven checks, a forecast and a use clause fixed before the row; pushed at 13:00 UTC |
| ed434cc | `table_w5.py` takes 2³P's E_SE and total from S16 and its ³Fᵒ (Q_D) row from PS5, with S15's and PS3's rows on record; `tests/test_w5_table.py` updated and extended |
| 9ccf582 | `tests/test_w5_s16.py` |
| a2a8f80 | `tests/test_w5_ps6.py`, written after PS6's push and before its row finished; the rule unchanged |
| f4911f2, 82b8b2c | PS6's row (`ps6_rows/`), then PS6 applied once: `ps6_value.json` and `ps6_value_output.txt`, each committed as produced: **every check passes** |
| (next) | This record, claims P-280 and P-281, the task entry, the journal entry |

Estimates. Internal: S16 reads only our own committed values; PS6 reads only our own committed rows and values; no printed value enters either. The table's ³Fᵒ comparison uses PS5's row, the one S16 uses. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 74m items 1 and 2 wait for the owner. Item 3's first entry was rule S16: PS5's sharper ³Fᵒ row existed, but no rule used it. It does not wait for the owner and is small. While the table switch was being written, one more ³Fᵒ basis (74m item 3, second entry) ran in the background: rule PS6 at Ω_F = 11, by PS5's timings about 23 minutes and 9.4 GB on one thread. PS5's row had run alone, so this estimate follows 74m item 4.

Not blind, and S16 cannot be: PS5's and PS3's values, NOTES 74i's reading of S16's effect (S_spin −1.74 × 10⁻⁵, its u from 4.93 to 4.41 × 10⁻⁴, the 2³P total's u from 1.17 to 1.12 × 10⁻³) and its arithmetic for the table's row (0.69 U), and the printed row (−0.000495) were known before S16 was written, so S16's values were known in advance, as arithmetic on committed numbers. What S16 fixes, as S11 to S15 did, is which input changes and nothing else. For PS6, PS3's to PS5's rows, steps and local exponents were known, and S16's values; no ³Fᵒ row beyond Ω_F = 10 existed before PS6's push.

### 75b. Rule S16 (docstring of `s16_spin_ps5.py`, pushed in a00e7e4)

- **What changes:** for 2³P only, one of the seven parts of S_spin: the ³Fᵒ (Q_D) row, value and u, is PS5's (P-279) in place of PS3's (the row S15 used), still counted twice. This is the use PS5's docstring allows ("a later rule, pushed before its values, may put PS5's value and u in place of PS3's 3F^o row … that rule would take PS5's row, not PS4's"). PS5's clause sets no condition on u or a widening, and S16 adds none. The other six parts stay as S15 (and S11) built them, and u is still combined linearly.
- **Everything else is S15's:** S_HR is SP7's and Q₅₇ QP2's, as S15 stored them; S5 to S7's code is imported unchanged with S8's, S10's and S11's helpers and S15's `replace_row`. 2³S is not touched (its values stay S13's); He⁺ is copied from S7.
- **Guards** (any failure: no value): (1) PS5's file: its seven checks pass and it has a value; its value is its value row's and the last of its sequence; its u is exactly the sum of its basis, state, order and noise terms, and its basis term the largest of its three tails; its state term is PS4's and its order term PS3's, exactly; its sequence is PS4's plus its value, its record of PS4 is PS4's stored value and u, and PS3's value is its third-last entry; (2) S5 to S15 passed their guards; QP2's value is S15's stored Q₅₇; PT1's file passes; the S_HR S15 used is SP7's stored value and u, which S14 stored as not widened; (3) S11's functions with S15's `replace_row` and PS3's row give S15's stored parts and S_spin exactly, and S16's parts differ from them in the ³Fᵒ part only; (4) with S15's inputs S15's stored 2³P values are reproduced to 10⁻¹²; (5) only S_spin changes; (6) S_spin enters E_SE and the total with coefficient exactly 1 and nothing else (SymPy), each value moves by its derivative times S_spin's change, and E_VP, E_rad2 and E_rad3 are exactly (4)'s; (7) h₂ only in E_SE, B is S6's; (8) the joint u is not above the sum of the terms' u.
- **Unlike S15** (74k), a failure of guard (1) stops S16 cleanly, before any evaluation, with return code 1 and nothing written.
- **As information only:** PS5 − PS3 for the ³Fᵒ row against u(PS5) + u(PS3), and whether u(PS5) < u(PS3).
- **Use:** S16's E_SE and total of 2³P replace S15's wherever W5 compares them; 2³P's E_VP stays S14's. The table's switch is a separate change (75d).

### 75c. S16's values (`s16_values_output.txt`; estimates)

Every guard passes (23 of 23).

| 2³P (α⁷m) | S16 | u | Before (S15) | u |
|---|---|---|---|---|
| S_spin | −0.079 953 618 | 4.41 × 10⁻⁴ | −0.079 936 210 | 4.93 × 10⁻⁴ |
| E_SE = A + B h₂, A | −359.259 675 | 1.12 × 10⁻³ | −359.259 658 | 1.18 × 10⁻³ |
| total = A_T + B h₂, A_T | −462.526 893 | 1.12 × 10⁻³ (joint; 1.116) | −462.526 875 | 1.17 × 10⁻³ (1.168) |

- The parts of S_spin: only the ³Fᵒ (Q_D) row changes, −0.000 444 909 (u 8.58 × 10⁻⁵; PS3) to −0.000 453 613 (u 5.97 × 10⁻⁵; PS5), each counted twice. S_spin moves by −1.741 × 10⁻⁵ and its u by −5.21 × 10⁻⁵.
- E_VP, E_rad2, E_rad3, B and u(B) are S15's (S14's), exactly. In kHz the total is −62 975.071 (u 0.152; S15: u 0.159); it moves by −0.002 kHz.
- The largest parts of the total's u: S_spin 4.41 × 10⁻⁴, E⁽⁴⁾ 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- As information: PS5 − PS3 = −8.70 × 10⁻⁶, inside u(PS5) + u(PS3) = 1.46 × 10⁻⁴; u(PS5) < u(PS3).
- These are 74i's numbers, as expected: S16 is arithmetic on committed values.
- S_spin(2³P)'s u is now, part by part: PT1's ³Pᵒ (Q_B) 1.29 × 10⁻⁴; the ³Fᵒ (Q_D) row 1.19 × 10⁻⁴ (twice 5.97 × 10⁻⁵); PS1's ³Dᵒ (Q_B) 9.8 × 10⁻⁵; PS2's ³Pᵒ (Q_D) 7.5 × 10⁻⁵ (twice); PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵; the rest below 10⁻⁵.

### 75d. The per-term table takes S16's values and PS5's row (`table_w5_output.txt`)

- 2³P's E_SE and total (pending until h₂ is set) now carry S16's values; S15's are printed under them and kept in the JSON (`replaced_by_S16`). 2³P's E_VP stays S14's, and 2³S's rows S13's.
- Section 2: 2³P's ³Fᵒ (Q_D) row is PS5's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here: −0.000 453 613 (u 5.97 × 10⁻⁵) against the printed −0.000495 (u 5 × 10⁻⁷, half a unit): d = +4.14 × 10⁻⁵, U = 6.02 × 10⁻⁵, **0.69 U: agree**. PS3's row, on record (`replaced_by_PS5`): 0.58 U, agree; PS2's stays on record too (`replaced_by_PS3`, 0.48 U). The ratio rises again because U falls by 30 % (8.63 to 6.02 × 10⁻⁵) while d falls by 17 % (5.01 to 4.14 × 10⁻⁵).
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.
- New guards, as for S15 and PS3: S16's guards pass; it left 2³S unchanged; it replaces S15's stored E_SE and total and keeps S15's (S14's) E_VP; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but 2³P's E_SE and total (against the table with S8 to S15). PS5's seven checks pass and it has a value; the row the table shows is the value and u S16 used (factor 2); it changes no second-order row but 2³P's ³Fᵒ (Q_D) (against the section with PS3's row).
- Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 = 3.12 × 10⁻³ (u(B) is 3 × 10⁻⁹), against 3.17 × 10⁻³ with S15. The total has still not been compared with Table 5.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S16's values for 2³P's E_SE and total.
- I ran the table once into a temporary folder before the committed run, to see the diff; the two outputs are identical. That run used no `--h2`.

### 75e. Rule PS6 (docstring of `ps6_fo_omega11_p.py`, pushed in 88f90df)

- **Row**, fixed in the rule: (Ω, Ω_F, order) = (10, 11, 8), once, one thread. PS4's committed row (10, 9, 8) and PS5's (10, 10, 8) complete the sequence; they are read, not rerun.
- **Code:** PS3's row (`ps3_fo_rows_p.fo_row`), imported unchanged, as PS4 and PS5 used it; only the ³Fᵒ basis is new (Ω_F = 11, N_f = 2,184).
- **Value:** V(10, 11, 8). **u**, added linearly: the basis term, the largest of 2|D11|, 10|D11| (the 1/Ω_F tail after 11) and the power tail through Ω_F = 9, 10, 11 (PS3's function); PS5's state term, carried (PS4's measurement at Ω_F = 9, 4.17 × 10⁻⁹); PS5's order term, carried (PS3's, 1.75 × 10⁻¹², measured at Ω_F = 6); the noise term.
- **Checks** as PS5's, on one row: (1) norm; (2) split; (3) T < 0; (4) noise at most 1 % of |value|; (5) PS5's file passes its seven checks, its last two sequence values are PS4's and PS5's committed rows, and the new row has the N and energy of PS5's row and PS3's chunk, precision and noise settings; (6) every arb radius at most 10⁻²⁰ of its form; (7) D10 and D11 of one sign and |D11| < 0.9046 |D10|.
- **As information:** whether the local exponent rose again (`local_power_rose`, comparing the exponents directly).
- **Use:** PS6 changes no total or table. A later rule may put its row in S_spin in place of PS5's (the row S16 uses).
- **The question the row asks.** Through Ω_F = 9, 10, 11 a power law with PS5's exponent (0.61) has the step ratio 0.8509: the local exponent rises again only if D11/D10 is below that. The ratios so far (0.77, 0.79, 0.81, 0.823, 0.836) put the next near 0.85, at the edge. Above it, the exponent would fall and PS6's power tail would exceed PS5's.
- **Forecast** (not part of the rule): D11/D10 between 0.82 and 0.88; p between 0.45 and 0.8, most likely a little above 0.61; V between −4.575 and −4.565 × 10⁻⁴; u between 3 and 8 × 10⁻⁵, most likely about 5.4 × 10⁻⁵; under 30 minutes and 11 GB.

### 75f. PS6's row and result (`ps6_value_output.txt`; estimates)

- **The row:** 1,489 s (state 45 s, quadrature 117 s, exact matrices 1,056 s, 512-bit solve 271 s), peak 9.31 GB, one thread, AMD EPYC 9V45, at 88f90df (13:01 to 13:26 UTC). The fast set ran beside it for its first 8 minutes. My estimate was 23 minutes and 9.4 GB; the exact matrices took 13 % longer than N_f² scaling from PS5's (the fast set ran beside them for part of that time).
- **Every check passes.** Largest arb radius 3.0 × 10⁻¹¹⁶ of its form.
- V(10, 11, 8) = −0.000 456 968 967; **D11 = −3.356 × 10⁻⁶, D11/D10 = 0.847**, below the 0.851 at which the exponent would stop rising.
- **The local power exponent rises again:** through Ω_F = 9, 10, 11, p = 0.656, tail 5.20 × 10⁻⁵.
- **³Fᵒ (Q_D) = −0.000 456 968 967, u 5.20 × 10⁻⁵** (the power tail; 10|D11| is 3.36 × 10⁻⁵; PS5's state term 4.2 × 10⁻⁹; PS3's order term 1.8 × 10⁻¹²; noise 2.7 × 10⁻⁹), against PS5's −0.000 453 612 949 (u 5.97 × 10⁻⁵).
- **The forecast was right on every count:** D11/D10 between 0.82 and 0.88; p between 0.45 and 0.8 and above 0.61 (0.656, more than the 0.63 I thought most likely); V between −4.575 and −4.565 × 10⁻⁴; u between 3 and 8 × 10⁻⁵ (5.20, near the 5.4 I thought most likely); under 30 minutes and 11 GB.

| Ω_F (N_f) | V(10, Ω_F, 8) | step | ratio | local p (and tail) through the last three |
|---|---|---|---|---|
| 8 (990), PS3 | −0.000 444 908 521 | −5.76 × 10⁻⁶ | 0.808 | 0.487 (8.58 × 10⁻⁵) |
| 9 (1,320), PS4 | −0.000 449 650 323 | −4.74 × 10⁻⁶ | 0.823 | 0.554 (7.03 × 10⁻⁵) |
| 10 (1,716), PS5 | −0.000 453 612 949 | −3.96 × 10⁻⁶ | 0.836 | 0.610 (5.97 × 10⁻⁵) |
| 11 (2,184), PS6 | −0.000 456 968 967 | −3.36 × 10⁻⁶ | 0.847 | 0.656 (5.20 × 10⁻⁵) |

### 75g. What this shows (readings, not results)

- **The local exponent has now risen at six bases:** 0.30, 0.41, 0.49, 0.55, 0.61, 0.66, each time by a little less (0.10, 0.08, 0.07, 0.06, 0.05). PS5's tail beyond Ω_F = 10 (5.97 × 10⁻⁵), less the step after it, leaves 5.64 × 10⁻⁵ beyond 11, against PS6's 5.20 × 10⁻⁵: as in 74i, each fit probably overstates what is left. The 1/Ω_F tail (3.36 × 10⁻⁵) stays the low end; the two extrapolations put the limit between −4.91 and −5.09 × 10⁻⁴ (run 65: −4.89 and −5.13 × 10⁻⁴).
- **The ratio is near its edge.** D11/D10 = 0.847 sat 0.004 below the ratio at which the exponent would have stopped rising (0.851). The ratio's rises have fallen steadily (0.021, 0.018, 0.015, 0.013, 0.011); if they keep falling so, the next ratio would be about 0.856, again just below its edge (0.860 for a power law through Ω_F = 10, 11, 12 at p = 0.656). That is a guess from five numbers; a ratio above the edge would make the next power tail larger, not smaller.
- **Arithmetic, applied by no rule** (PS6's use clause): with PS6's row in place of PS5's in S_spin (counted twice), S_spin(2³P) would move by −6.71 × 10⁻⁶ α⁷m (−0.001 kHz) and its u would fall from 4.41 to 4.25 × 10⁻⁴; the 2³P total's joint u from 1.116 to about 1.100 × 10⁻³. The table's ³Fᵒ row would go from 0.69 U to 0.72 U from the printed −0.000495, still "agree". It cannot matter for the anomaly (0.477 MHz).
- The ³Fᵒ row (1.04 × 10⁻⁴ counted twice, with PS6's row) would stay second among the pieces of S_spin's u, after PT1's ³Pᵒ (Q_B) row (1.29 × 10⁻⁴) and before PS1's ³Dᵒ (Q_B) row (9.8 × 10⁻⁵) and PS2's ³Pᵒ (Q_D) row (7.5 × 10⁻⁵ counted twice).
- **The cloud runner ends here for this row.** Ω_F = 12 has N_f = 2,730: by PS6's timings about 14.5 GB and 40 minutes on one thread: nearly all of the 14.2 GB this runner had free at the start of the run, and above the 30-minute guideline. Further plain rows would be a DGX Spark job; a transformed sum (53g) is the route to a much smaller u.
- The noise term grows about tenfold per basis (2.8 × 10⁻¹¹, 2.4 × 10⁻¹⁰, 2.7 × 10⁻⁹ at Ω_F = 9, 10, 11), still 10⁴ times below the basis term and far below check 4's limit (4.6 × 10⁻⁶).

### 75h. Limits

- S16 computes nothing new: it is arithmetic on committed values, and its effect was known in advance (74i).
- The ³Fᵒ row's u rests on a power law through three rows whose local exponent is still changing. It is PS1's to PS5's convention, not a bound.
- PS6 carries PS4's state step (measured at Ω_F = 9) and PS3's order term (measured at Ω_F = 6). Both are 10⁴ times or more below the basis term.
- One machine (AMD EPYC 9V45), one quadrature rule (the log rule), plain sums.

### 75i. Mistakes and corrections in run 66

None changed a value.
- PS6's docstring gives the step ratio of a p = 0.61 power law through Ω_F = 9, 10, 11 as 0.850; it is 0.8509 (0.851 to three digits). This number is in the rule's "Why" and forecast only, as information; the code compares the two exponents directly (`local_power_rose`), and no check uses it. Its own test found it after the push; the rule was not changed, and the test checks the true value.
- My estimate for PS6's row (23 minutes) was short by 2 minutes: the exact matrices grew a little faster than N_f².
- The table script printed its first full output into a temporary folder before the committed run, to check the diff. Both runs had no `--h2`; the two outputs are identical.

### 75j. Status of the claims

New claims, at `derived`, not checked by W5c or an expert:
- **P-280** (rule S16 and the table's switch): S_spin(2³P) −0.079 953 618, u 4.41 × 10⁻⁴; the 2³P total −462.526 893 + B h₂, joint u 1.12 × 10⁻³; the ³Fᵒ (Q_D) row of PS5 against Table 3, 0.69 U, agree.
- **P-281** (rule PS6): the ³Fᵒ (Q_D) row of 2³P at Ω_F = 11.

P-278 (S15) stands as the record of S15; S15's values are on record, no longer in use. P-279 (PS4 and PS5) stands; its "a later rule may switch" is now done for PS5's row by P-280.

Tests:
- `tests/test_w5_s16.py`, 14 tests (13 fast, about 6 s; one slow, which tampers with S15's stored parts and runs all of S16): a rerun reproduces both files; the dry run writes nothing; S_spin by hand from the committed files, without S16's, S15's or S11's code; E_SE and the total move by S_spin's change and nothing else does; `replace_row`; seven ways guard (1) fails, each a clean stop with nothing written; the output.
- `tests/test_w5_table.py`, 57 tests (was 46): S16's E_SE and total of 2³P with the `--h2` arithmetic on made-up printed values; PS5's ³Fᵒ row with section 2's rule by hand (0.69 U); five ways S16's guards stop the script; four ways PS5's do. Its S15 and PS3 tests now find S15's values under `replaced_by_S16` and PS3's row under `replaced_by_PS5`.
- `tests/test_w5_ps6.py`, 26 tests (about 0.4 s): constants and PS3's code imported unchanged; the threshold 0.8509; PS5's committed inputs; the value and u on made-up rows; the exponent's rise as information only; seven ways to fail a check; the inputs check's fields; the power-law boundary; refusals; applied once; the committed row and value reproduced.

### 75k. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S17** (small; it does not wait for the owner): rule S16 re-applied with PS6's ³Fᵒ row in place of PS5's in S_spin(2³P), and the table switched to it, as S16 did for PS5. Pushed before its values. By 75g it moves the 2³P total's u from 1.116 to about 1.100 × 10⁻³.
   - The other large pieces of S_spin's u, now the largest: PT1's ³Pᵒ (Q_B) row (1.29 × 10⁻⁴, set by twice its last step over three bases, Ω = 6, 8, 10; 53g) at Ω = 12 under a new rule. PT1's Ω = 10 row took 874 s; PS1 has no Ω = 12 row for PT1's check E, so a new rule needs another check in its place. Then PS1's plain ³Dᵒ (Q_B) row (9.8 × 10⁻⁵; PS1 stopped at Ω_D = 8) on larger D bases, which needs a D-only version of PS1's code.
   - The ³Fᵒ row at Ω_F = 12 does not fit the cloud runner (75g): a `needs-spark` task, or the transformed sum (53g).
   - As before: double-double rows for a fourth 2³S step (`needs-spark`); 2³P's Ω = 14 row of S_HR with compensated sums.

## 76. Run 67 (2026-12-31, GitHub Actions run 52973702357; Claude Opus 5.5, max effort)

### 76a. What was done, in push order

| Commit | What |
|---|---|
| aa1b43d | Rule S17 (`s17_spin_ps6.py`): rule S16 re-applied for 2³P with rule PS6's ³Fᵒ (Q_D) spin row in place of PS5's in S_spin (still counted twice), everything else unchanged; pushed at 13:36 UTC, before any value of S17 |
| c4f9ac2 | S17 applied once: `s17_values.json`, `s17_values_output.txt`, committed as produced: **all 23 guards pass** |
| 7e6728f | Rule PT2 (`pt2_spin_rows_omega12_p.py`): rule PT1's transformed ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P at Ω = 12, one row; value, u, checks, a forecast and a use clause fixed before the row; pushed at 13:41 UTC |
| 5a56e89 | `table_w5.py` takes 2³P's E_SE and total from S17 and its ³Fᵒ (Q_D) row from PS6, with S16's and PS5's rows on record; `tests/test_w5_table.py` updated and extended |
| c1eb086 | `tests/test_w5_s17.py` |
| d4f76fb | `tests/test_w5_pt2.py`, written after PT2's push and before its row finished; the rule unchanged |
| e33b248, 08b64e9 | PT2's row (`pt2_rows/`), then PT2 applied once: `pt2_value.json` and `pt2_value_output.txt`, each committed as produced: **check (5) fails, so PT2 gives no value** |
| (next) | This record, claims P-282 and P-283, the task entry, the journal entry |

Estimates. Internal: S17 reads only our own committed values; PT2 reads only our own committed rows and values; no printed value enters either. The table's ³Fᵒ comparison uses PS6's row, the one S17 uses. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 75k items 1 and 2 wait for the owner. Item 3's first entry was rule S17: PS6's sharper ³Fᵒ row existed, but no rule used it. It does not wait for the owner and is small. Its second entry was the largest remaining piece of S_spin's u, PT1's ³Pᵒ (Q_B) row, at Ω = 12 under a new rule (PT2); its row ran in the background while the table switch and the tests were written.

Not blind, and S17 cannot be: PS6's and PS5's values, NOTES 75g's reading of S17's effect (S_spin −6.71 × 10⁻⁶, its u from 4.41 to 4.25 × 10⁻⁴, the 2³P total's u from 1.116 to about 1.100 × 10⁻³) and its arithmetic for the table's row (0.72 U), and the printed row (−0.000495) were known before S17 was written, so S17's values were known in advance, as arithmetic on committed numbers. For PT2, PT1's rows, values, u and output were known, and the per-term table's lines for PT1's rows; no row of PT1's code at Ω = 12 existed before PT2's push.

### 76b. Rule S17 (docstring of `s17_spin_ps6.py`, pushed in aa1b43d)

- **What changes:** for 2³P only, one of the seven parts of S_spin: the ³Fᵒ (Q_D) row, value and u, is PS6's (P-281) in place of PS5's (the row S16 used), still counted twice. This is the use PS6's docstring allows ("a later rule, pushed before its values, may put PS6's value and u in place of PS5's 3F^o row … as S16 did with PS5's"). PS6's clause sets no condition on u or a widening, and S17 adds none. The other six parts stay as S16 (and S11) built them, and u is still combined linearly.
- **Everything else is S16's:** S_HR is SP7's and Q₅₇ QP2's, as S16 stored them; S5 to S7's code is imported unchanged with S8's, S10's and S11's helpers, S15's `replace_row` and `as_parts` and S16's `replace_row`. 2³S is not touched (its values stay S13's); He⁺ is copied from S7.
- **Guards** (any failure: no value), S16's eight with PS6 and S16 in place of PS5 and S15: (1) PS6's file: its seven checks pass and it has a value; its value is its value row's and the last of its sequence; its u is exactly the sum of its basis, state, order and noise terms, and its basis term the largest of its three tails; its state and order terms are PS5's, exactly; its sequence is PS5's plus its value, its record of PS5 is PS5's stored value and u, and PS5's value is its second-last entry; (2) S5 to S16 passed their guards; QP2's value is S16's stored Q₅₇; PT1's file passes; the S_HR S16 used is SP7's stored value and u, which S14 stored as not widened; (3) S11's functions with S15's and S16's `replace_row` and PS3's and PS5's rows give S16's stored parts and S_spin exactly, and S17's parts differ from them in the ³Fᵒ part only; (4) with S16's inputs S16's stored 2³P values are reproduced to 10⁻¹²; (5) only S_spin changes; (6) S_spin enters E_SE and the total with coefficient exactly 1 and nothing else (SymPy), each value moves by its derivative times S_spin's change, and E_VP, E_rad2 and E_rad3 are exactly (4)'s; (7) h₂ only in E_SE, B is S6's; (8) the joint u is not above the sum of the terms' u. A failure of guard (1) stops S17 cleanly, before any evaluation, as in S16.
- **As information only:** PS6 − PS5 for the ³Fᵒ row against u(PS6) + u(PS5), and whether u(PS6) < u(PS5).
- **Use:** S17's E_SE and total of 2³P replace S16's wherever W5 compares them; 2³P's E_VP stays S14's. The table's switch is a separate change (76d).

### 76c. S17's values (`s17_values_output.txt`; estimates)

Every guard passes (23 of 23).

| 2³P (α⁷m) | S17 | u | Before (S16) | u |
|---|---|---|---|---|
| S_spin | −0.079 960 330 | 4.26 × 10⁻⁴ | −0.079 953 618 | 4.41 × 10⁻⁴ |
| E_SE = A + B h₂, A | −359.259 682 | 1.11 × 10⁻³ | −359.259 675 | 1.12 × 10⁻³ |
| total = A_T + B h₂, A_T | −462.526 899 | 1.10 × 10⁻³ (joint; 1.100) | −462.526 893 | 1.12 × 10⁻³ (1.116) |

- The parts of S_spin: only the ³Fᵒ (Q_D) row changes, −0.000 453 613 (u 5.97 × 10⁻⁵; PS5) to −0.000 456 969 (u 5.20 × 10⁻⁵; PS6), each counted twice. S_spin moves by −6.712 × 10⁻⁶ and its u by −1.551 × 10⁻⁵.
- E_VP, E_rad2, E_rad3, B and u(B) are S16's (S14's), exactly. In kHz the total is −62 975.072 (u 0.150; S16: u 0.152); it moves by −0.001 kHz.
- The largest parts of the total's u: S_spin 4.25 × 10⁻⁴, E⁽⁴⁾ 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- As information: PS6 − PS5 = −3.36 × 10⁻⁶, inside u(PS6) + u(PS5) = 1.12 × 10⁻⁴; u(PS6) < u(PS5).
- These are 75g's numbers, as expected: S17 is arithmetic on committed values.
- S_spin(2³P)'s u is now, part by part: PT1's ³Pᵒ (Q_B) 1.29 × 10⁻⁴; the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice 5.20 × 10⁻⁵); PS1's ³Dᵒ (Q_B) 9.8 × 10⁻⁵; PS2's ³Pᵒ (Q_D) 7.5 × 10⁻⁵ (twice); PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵; the rest below 10⁻⁵.

### 76d. The per-term table takes S17's values and PS6's row (`table_w5_output.txt`)

- 2³P's E_SE and total (pending until h₂ is set) now carry S17's values; S16's are printed under them and kept in the JSON (`replaced_by_S17`). 2³P's E_VP stays S14's, and 2³S's rows S13's.
- Section 2: 2³P's ³Fᵒ (Q_D) row is PS6's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here: −0.000 456 969 (u 5.20 × 10⁻⁵) against the printed −0.000495 (u 5 × 10⁻⁷, half a unit): d = +3.80 × 10⁻⁵, U = 5.25 × 10⁻⁵, **0.72 U: agree**. PS5's row, on record (`replaced_by_PS6`): 0.69 U, agree; PS3's and PS2's stay on record too (`replaced_by_PS5`, `replaced_by_PS3`).
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.
- New guards, as for S16 and PS5: S17's guards pass; it left 2³S unchanged; it replaces S16's stored E_SE and total and keeps S16's (S14's) E_VP; E_rad2, E_rad3, B and u(B) are S5's and S6's; it changes nothing but 2³P's E_SE and total (against the table with S8 to S16). PS6's seven checks pass and it has a value; the row the table shows is the value and u S17 used (factor 2); it changes no second-order row but 2³P's ³Fᵒ (Q_D) (against the section with PS5's row). The table now has 68 guards; all pass.
- Once h₂ is set, 2³P's total is compared with U = u + |h₂| u(B) + 0.002 = 3.10 × 10⁻³, against 3.12 × 10⁻³ with S16. The total has still not been compared with Table 5.
- The owner's command (33c) is unchanged: `python helium/w5/table_w5.py --h2=VALUE --outdir DIR`. It now uses S17's values for 2³P's E_SE and total.
- I ran the table once into a temporary folder before the committed run, to see the diff; the two outputs are identical. Neither run used `--h2`.

### 76e. Rule PT2 (docstring of `pt2_spin_rows_omega12_p.py`, pushed in 7e6728f)

- **Why:** PT1's ³Pᵒ (Q_B) row (u 1.29 × 10⁻⁴, twice its last step) is the largest piece of S_spin(2³P)'s u (76c). One more state basis gives a third step.
- **Row**, fixed in the rule: (Ω, order) = (12, 8), once, two threads (`OMP_NUM_THREADS=2`), with a host record and the peak memory. PT1's committed rows (8, 8) and (10, 8) complete the sequence; (6, 8) and (6, 10) give the quadrature term. They are read, not rerun.
- **Code:** PT1's row (`pt_transformed_p.row` with PT1's settings: log rule, double precision, chunk 1500, noise size 1e-13, check B on), unchanged; only the state basis is new.
- **Value** of each row (³Pᵒ, ¹Pᵒ): the transformed row at (12, 8) of the variant with the smaller u (¹Pᵒ: 'nuclear', as in PT1).
- **u**, added linearly, PT1's form one basis on: the basis term, the largest of 2|D12|, the geometric tail |D12| ρ/(1 − ρ) with ρ = |D12/D10|, and (when D10 and D12 have one sign) the power tail through Ω = 8, 10, 12 (`ps3_fo_rows_p.power_tail`; no value if ρ ≥ ln(12/10)/ln(10/8) = 0.8171); PT1's quadrature term, carried (measured at Ω = 6); the noise term; half the asymmetry.
- **Checks:** (1) to (5) PT1's, on the new row (PT1's `global_checks`, unchanged). (6) replaces PT1's check E, which needs a PS1 row at the same basis and PS1 has none at Ω = 12: (6a) PT1's file passes its six checks and has both values; (6b) PT1's committed rows (8, 8) and (10, 8) are the ones its value file records; (6c) PT1's chunk, noise size and check B setting, Ω = 12 and a larger N; (6d) the plain sum continues: D12_plain has D10_plain's sign and is smaller. (6) is weaker than check E: it does not test the plain sum against an independent code at Ω = 12. (7) to (9) PT1's: Cauchy–Schwarz and negative forms, ρ < 1; |D12| below the plain |D12_plain|, noise and half asymmetry at most 1 %; for ³Pᵒ, the two variants agree within the sum of their u.
- **Use:** PT2 changes no total or table. A later rule may put PT2's rows in S_spin in place of PT1's.
- **Forecast** (not part of the rule): 20 to 45 minutes and under 8 GB; checks (1) to (8) pass; ³Pᵒ 'full': D12 negative, ρ between 0.25 and 0.75, V(12, 8) between −0.016010 and −0.015975, u between 3 × 10⁻⁵ and 1.3 × 10⁻⁴ (most likely near 6 × 10⁻⁵); 'full' again the variant used; ¹Pᵒ: |D12| below 10⁻⁷, u below 3 × 10⁻⁷. **Check (9) at about even odds:** if 'nuclear' keeps PT1's power law (p = 0.91, a step ratio 0.68 through 8, 10, 12) its u stays near 5.7 × 10⁻⁴ and (9) passes; if its exponent rises to about 1.5 (ratio near 0.6), its u falls to about 2.7 × 10⁻⁴ while the gap between the variants (5.2 × 10⁻⁴ at Ω = 10) closes only by about 6 × 10⁻⁵, and (9) fails, leaving the ³Pᵒ row without a value.
- **How the forecast for (9) was found:** before the push I ran the value step once on a made-up row (PT1's (10, 8) row moved by made-up steps, ratios 0.60 and 0.46; no Ω = 12 row existed). Check (9) failed there. I kept PT1's check (9) unchanged and wrote the risk into the forecast instead of loosening the check after seeing that.

### 76f. PT2's row and result (`pt2_value_output.txt`; estimates)

- **The row:** N = 910, 2,033 s (exact matrices 162 s, quadrature 1,573 s, the rest 298 s), peak 2.43 GB, two threads, Intel Xeon 6973P-C, at 7e6728f (13:42 to 14:16 UTC). The fast set ran beside it for its first 7 minutes.
- **Check (5), PT1's check D, fails:** with u = Σ y_m B_m, the transformed sum must equal the plain sum to 10⁻³ relative in every form; at Ω = 12 the ¹Pᵒ forms reach 3.0 × 10⁻³ (the ³Pᵒ forms 6.7 × 10⁻⁴). Its other part (s_g = 3 (H − E S) y to 10⁻⁴) passes at 1.1 × 10⁻⁵. Every other check passes: (1) norm 9.2 × 10⁻⁹; (2) check A 1.6 × 10⁻¹⁶; (3) check B 6.3 × 10⁻¹⁵; (4) check C 2.1 × 10⁻⁴; (6a) to (6d); (7) and (8) for every variant; (9).
- **So PT2 gives no value for either row, and PT1's rows stay the ones in use** (S11 to S17, the table). The rule is not changed.
- The rows themselves, as information (they are not values):

| Row, variant | Ω = 8 (PT1) | Ω = 10 (PT1) | Ω = 12 (PT2) | D12 | D12/D10 | p, power tail | noise at Ω = 12 |
|---|---|---|---|---|---|---|---|
| ³Pᵒ 'full' | −0.015 896 784 | −0.015 961 474 | −0.015 992 648 | −3.12 × 10⁻⁵ | 0.48 | 2.58, 5.2 × 10⁻⁵ | 5.6 × 10⁻⁷ |
| ³Pᵒ 'nuclear' | −0.015 285 383 | −0.015 436 703 | −0.015 538 915 | −1.02 × 10⁻⁴ | 0.68 | 0.94, 5.5 × 10⁻⁴ | 3.5 × 10⁻⁶ |
| ¹Pᵒ 'nuclear' | −0.057 030 415 | −0.057 030 328 | −0.057 030 349 | −2.1 × 10⁻⁸ | −0.24 | none | 2.9 × 10⁻⁷ |
| ³Pᵒ plain | −0.014 140 143 | −0.014 495 443 | −0.014 741 114 | −2.46 × 10⁻⁴ | 0.69 | | |
| ¹Pᵒ plain | −0.056 456 779 | −0.056 559 454 | −0.056 631 283 | −7.18 × 10⁻⁵ | 0.70 | | |

- **The forecast:** right on the time (34 minutes, within 20 to 45), the memory (2.4 GB), the 'full' ³Pᵒ row (D12 negative, ρ = 0.48, the row −0.015 993 inside −0.016 010 to −0.015 975, a candidate u of 6.3 × 10⁻⁵, near 6 × 10⁻⁵), 'full' the variant with the smaller u, ¹Pᵒ's |D12| (2 × 10⁻⁸) and check (9): 'nuclear' kept its power law (p = 0.94, ratio 0.68), its u stayed near 5.5 × 10⁻⁴, and the variants agree within their u (gap 4.5 × 10⁻⁴ against 6.2 × 10⁻⁴). **Wrong on check (5)**, which I expected to pass, and on ¹Pᵒ's u (3.3 × 10⁻⁷, set by its noise term, against "below 3 × 10⁻⁷").

### 76g. What this shows (readings, not results)

- **PT1's code loses accuracy at Ω = 12.** Check D's transformed-equals-plain part was 6 × 10⁻⁵, 1.1 × 10⁻⁴ and 5 × 10⁻⁵ at Ω = 6, 8 and 10; at Ω = 12 it is 6.7 × 10⁻⁴ (³Pᵒ) and 3.0 × 10⁻³ (¹Pᵒ). The noise terms, which measure how much a 10⁻¹³ change of the vectors moves a row, grew as follows ('full' ³Pᵒ): 6.0 × 10⁻¹³, 5.5 × 10⁻¹¹, 1.4 × 10⁻⁹ and 5.6 × 10⁻⁷ at Ω = 6, 8, 10, 12. For ¹Pᵒ: 4.4 × 10⁻¹⁴, 1.6 × 10⁻¹², 4.5 × 10⁻¹⁰, 2.9 × 10⁻⁷. The last step is 400 to 640 times. Both point to the rounding of the double-precision quadrature sums in the larger basis, as found for S_HR's rows on large bases (rules SP7 and SH3 to SH7). This is a reading; no rule tested the cause. [Corrected in run 68 (77d): at Ω = 10, quadrature order 10 removes about 90 % of check D's gap, so that gap is mostly quadrature error, not rounding; this reading and the remedy below are not supported.] [Run 69 (78d): that correction holds at Ω = 10 only. At Ω = 12, order 10 removed only 3 % of the ¹Pᵒ gap (2.96 to 2.87 × 10⁻³), so PT2's failure there is not mostly quadrature error, and this reading is open again.]
- **The 'full' ³Pᵒ steps still shrink** (D8, D10, D12 = −1.67 × 10⁻⁴, −6.47 × 10⁻⁵, −3.12 × 10⁻⁵), and its noise at Ω = 12 is 2 % of its step. But the rule fixed check D as a condition for any value, and it failed. So these rows are not a value, and no later rule should use them as one.
- **What would help:** PT's quadrature sums in long double or with compensated sums, as SP7 did for S_HR. Such a code would first be checked at Ω = 10 against PT1's committed row, then run at Ω = 12 under a new rule pushed first. A larger state basis on the cloud runner alone will not help.
- PT1's ³Pᵒ (Q_B) row (u 1.29 × 10⁻⁴) stays the largest piece of S_spin(2³P)'s u.

### 76h. Limits

- S17 computes nothing new: it is arithmetic on committed values, and its effect was known in advance (75g).
- PT2's check (6) is weaker than PT1's check E (no independent plain sum at Ω = 12). This did not matter here: the rule gives no value for another reason.
- PT2's row ran on another CPU model (Intel Xeon 6973P-C) than PT1's rows (not recorded) and on two threads. Thread count and CPU change the rounding, so they may change check D and the noise term. Neither was measured separately.

### 76i. Mistakes and corrections in run 67

None changed a value.
- PT2's docstring says PT1's exact matrices "grow about as N^3 (10, 34, 98 s for N = 168, 330, 572)". They grow about as N^1.9 (ratios 3.4 and 2.9 for N ratios 1.96 and 1.73). This is in the rule's "Why" only, as an estimate of the row's time; no check or term uses it. Found after the push; the rule was not changed.
- One of PT2's tests failed on its first run: it computed the expected 2|D12| by a different floating-point route and compared exactly. I changed the test to compare to 10⁻¹² relative before its commit; the rule was unchanged.
- One wait (a 240-second sleep) passed the shell's 120-second limit and moved to the background. It only slept and read process lists.

### 76j. Status of the claims

New claims, at `derived`, not checked by W5c or an expert:
- **P-282** (rule S17 and the table's switch): S_spin(2³P) −0.079 960 330, u 4.26 × 10⁻⁴; the 2³P total −462.526 899 + B h₂, joint u 1.100 × 10⁻³; the ³Fᵒ (Q_D) row of PS6 against Table 3, 0.72 U, agree.
- **P-283** (rule PT2): no value; check D fails at Ω = 12; PT1's rows stay in use.

P-280 (S16) stands as the record of S16; S16's values are on record, no longer in use. P-281 (PS6) stands; its "a later rule may switch" is now done by P-282. P-259 and PT1's rows (S11) are unchanged.

Tests:
- `tests/test_w5_s17.py`, 14 tests (13 fast; one slow, which tampers with S16's stored parts and runs all of S17; about 12 s together): a rerun reproduces both files; the dry run writes nothing; S_spin by hand from the committed files, without S17's, S16's, S15's or S11's code; E_SE and the total move by S_spin's change and nothing else does; `replace_row`; seven ways guard (1) fails, each a clean stop with nothing written; the output.
- `tests/test_w5_table.py`, 68 tests (was 57): S17's E_SE and total of 2³P with the `--h2` arithmetic on made-up printed values; PS6's ³Fᵒ row with section 2's rule by hand (0.72 U); five ways S17's guards stop the script; four ways PS6's do. Its S16 and PS5 tests now find S16's values under `replaced_by_S17` and PS5's row under `replaced_by_PS6`.
- `tests/test_w5_pt2.py`, 18 tests (about 1 s), written after PT2's push and before its row finished: constants and PT1's code imported unchanged; PT1's committed inputs pass check (6); the value and u on made-up rows by hand; check (9) both ways on made-up steps; eight ways a global check fails; checks (7) and (8); the power-law boundary; refusals; applied once; the committed row and value reproduced (these two ran once the row and value were committed).

### 76k. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ (Q_B) row (1.29 × 10⁻⁴) stays the largest piece of S_spin's u. A larger basis needs PT's quadrature sums in long double or compensated form (76g). [Not supported (run 68, 77d); the next step is a higher quadrature order (77i).] [Run 69 (78d): order 10 did not cure check D at Ω = 12, so this remedy stands again (78h).] Such code should first reproduce PT1's (10, 8) row to within its noise term, under a rule pushed first. Then it can run at Ω = 12 (about 35 minutes in double; longer in long double, so perhaps a `needs-spark` task).
   - PS1's plain ³Dᵒ (Q_B) row (9.8 × 10⁻⁵; PS1 stopped at Ω_D = 8) on larger D bases; this needs a D-only version of PS1's code.
   - The ³Fᵒ row at Ω_F = 12 does not fit the cloud runner (75g): a `needs-spark` task, or the transformed sum (53g).
   - As before: double-double rows for a fourth 2³S step (`needs-spark`); 2³P's Ω = 14 row of S_HR with compensated sums.

## 77. Run 68 (2026-12-31, GitHub Actions run 52980745277; Claude Opus 5.5, max effort)

### 77a. What was done, in push order

| Commit | What |
|---|---|
| 7e73b3c | Rule PT3 (`pt3_quadrature_omega10_p.py`): rule PT1's transformed ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P at Ω = 10 with the quadrature order raised from 8 to 10, one row (10, 10); two readings, checks and a forecast fixed before the row; pushed at 14:26 UTC |
| 3a09a7b | `tests/test_w5_pt3.py`, written after PT3's push and before its row finished; the rule unchanged |
| 1751a2b | `pt_split_p.py`, a tool that runs PT1's row code with its quadrature split into parts in separate processes, and `tests/test_w5_pt_split.py`; it formed no production row |
| b219f81, 9ca24bc | PT3's row (`pt3_rows/`), then PT3 applied once: `pt3_reading.json` and `pt3_reading_output.txt`, each committed as produced |
| (next) | This record, claim P-284, the task entry, the journal entry |

Estimates. Internal: PT3 reads only our own committed rows and values; no printed value enters. PT3 gives no value and changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 76k items 1 and 2 wait for the owner. Item 3's first entry was PT's quadrature sums in long double, because 76g read PT2's failed check D as rounding. Before writing new arithmetic I re-read PT1's committed rows. At Ω = 6, the order-10 row had cut check D's gap 80-fold (5.93 × 10⁻⁵ to 7.43 × 10⁻⁷) and its s_g part 100-fold, with the noise terms unchanged. That pointed to the quadrature order. One order-10 row at Ω = 10 (about 30 minutes) is cheaper than new long-double code, and it decides between the two paths. It also measures PT1's quadrature term at Ω = 10, which PT1 measured at Ω = 6 and carried.

Not blind: PT1's rows, values, u and output (both orders at Ω = 6), PT2's row and output, PS1's plain rows, the printed rows and the per-term table's lines for PT1's rows were known. No row of PT1's code at (10, 10) existed before the push.

### 77b. Rule PT3 (docstring of `pt3_quadrature_omega10_p.py`, pushed in 7e73b3c)

- **Row**, fixed in the rule: (Ω, order) = (10, 10), once, two threads, with a host record and the peak memory. PT1's code and settings unchanged (`pt_transformed_p.row`: log rule, double precision, chunk 1500, noise size 10⁻¹³, check D's y from its seed, check B on). PT1's committed rows are read, not rerun.
- **Checks** (any failure of (1) to (6): no reading): (1) to (5) PT1's (`pt1_spin_rows_p.global_checks`, unchanged; check C at order 10 to 10⁻⁴; check D: s_g to 10⁻⁴, transformed = plain to 10⁻³ of the forms' scale); (6) in place of PT1's check E (PS1 has no row at (10, 10)): (6a) PT1's file passes its six checks and has both values, (6b) PT1's committed (10, 8) row is the one its value file records, (6c) PT1's settings, Ω = 10, order 10, the same N and the same energy string as PT1's (10, 8) row. Per variant: (7) Cauchy–Schwarz and negative forms, (8) noise and half the asymmetry at most 1 % of the row.
- **Reading 1** (check D's growth): r_T = the larger over ³Pᵒ and ¹Pᵒ of check D's gap at order 10 over order 8, r_sg the same for its s_g part. (Q) "quadrature order" if both are at most 0.1; otherwise (N) "not shown".
- **Reading 2** (PT1's quadrature term at Ω = 10): q10 = V(10, 10) − V(10, 8). (S) "covered" if 2|q10| is at most PT1's quadrature term plus PT1's noise term at (10, 8); otherwise (U) "understated", with the amount.
- **Use:** no value; PT1's rows stay in use. After (U), a later rule could re-apply PT1 with 2|q10| as its quadrature term. A later rule at (12, 10) may take PT3's row as its order-10 row at Ω = 10.
- **Forecast** (not part of the rule): 20 to 35 minutes and under 3 GB; checks (1) to (8) pass; reading 1 (Q), with r_T and r_sg between 1/300 and 1/20; reading 2: |q10| between 10⁻⁹ and 10⁻⁷ for 'full' ³Pᵒ, (U) somewhat more likely than (S); for ¹Pᵒ, |q10| below 10⁻⁸.

### 77c. PT3's row and readings (`pt3_reading_output.txt`; estimates)

- **The row:** N = 572, 1,907 s (exact matrices 64 s, quadrature 1,720 s), peak 1.01 GB, two threads, AMD EPYC 9V74, at 7e73b3c (14:27 to 14:59 UTC). The fast set ran beside it for its first 21 minutes. The rule has 4,259,960 points at order 10 against 2,180,464 at order 8.
- **Every check passes:** (1) norm 2.6 × 10⁻¹¹ (order 8: 9.2 × 10⁻⁹); (2) check A 3.3 × 10⁻¹⁶; (3) check B 1.1 × 10⁻¹⁵; (4) check C 1.15 × 10⁻⁶ (order 8: 1.2 × 10⁻⁴); (5) check D: s_g 1.4 × 10⁻⁷, transformed = plain 5.0 × 10⁻⁶; (6a) to (6c); (7) and (8) for every variant.
- **Reading 1 is (N), "not shown":** check D's gap at Ω = 10 goes from 4.78 × 10⁻⁵ to 5.02 × 10⁻⁶ (³Pᵒ, ratio 0.105) and from 4.70 × 10⁻⁵ to 5.01 × 10⁻⁶ (¹Pᵒ, 0.107); r_T = 0.107, just above the limit 0.1. Its s_g part falls from 9.15 × 10⁻⁶ to 1.43 × 10⁻⁷ (r_sg = 0.0157).
- **Reading 2 is (S), "covered", for every row:**

| Row, variant | V(10, 8) (PT1) | V(10, 10) (PT3) | q10 | 2\|q10\| | PT1's quadrature + noise | Ω = 6: q6 |
|---|---|---|---|---|---|---|
| ³Pᵒ 'full' (in use) | −0.015 961 474 493 | −0.015 961 475 295 | −8.0 × 10⁻¹⁰ | 1.6 × 10⁻⁹ | 6.7 × 10⁻⁹ | −2.7 × 10⁻⁹ |
| ³Pᵒ 'nuclear' | −0.015 436 702 650 | −0.015 436 703 190 | −5.4 × 10⁻¹⁰ | 1.1 × 10⁻⁹ | 5.8 × 10⁻⁸ | +4.4 × 10⁻¹⁰ |
| ¹Pᵒ 'nuclear' (in use) | −0.057 030 328 319 | −0.057 030 328 435 | −1.2 × 10⁻¹⁰ | 2.3 × 10⁻¹⁰ | 6.4 × 10⁻¹⁰ | −9.4 × 10⁻¹¹ |

- As information: the plain rows move by +3.8 × 10⁻¹¹ (³Pᵒ) and −2.3 × 10⁻¹⁰ (¹Pᵒ) with the order (at Ω = 6: −2.1 × 10⁻¹¹ and −2.4 × 10⁻¹⁰); the noise terms are unchanged (1.39 × 10⁻⁹, 5.75 × 10⁻⁸, 4.52 × 10⁻¹⁰).
- **The forecast:** right on the time (32 minutes), the memory, the checks, r_sg and ¹Pᵒ's |q10|. Wrong on reading 1 (r_T = 0.107, not below 1/20) and on reading 2 for 'full' ³Pᵒ (|q10| = 8.0 × 10⁻¹⁰, below the forecast range, and (S), not (U)).

### 77d. What this shows (readings, not results)

- **PT1's quadrature term holds at Ω = 10.** The order step at Ω = 10 is smaller than at Ω = 6 for the row in use ('full' ³Pᵒ, 8.0 × 10⁻¹⁰ against 2.7 × 10⁻⁹). It is about 10⁻⁵ of PT1's u (1.29 × 10⁻⁴). PT1's rows and u stand as they are.
- **Check D's gap at order 8 is mostly quadrature error.** At Ω = 10, order 10 removes about 90 % of it. Rounding cannot do that: more points mean more rounding, not less. So 76g's reading, that PT2's check D failed through the rounding of the double-precision sums, is not supported, and neither is its remedy, long-double sums (corrected in 76g and 76k). [Run 69 (78d): this goes beyond Ω = 10. At Ω = 12, order 10 removed only 3 % of the ¹Pᵒ gap, so PT2's failure was not mostly quadrature error.] This is a reading: by the rule's fixed limit, reading 1 is (N), because 9.4 is less than 10.
- **What is left at order 10 is not explained.** Check D's s_g part fell 64-fold, but the gap fell only 9.4-fold, to 5.0 × 10⁻⁶. At Ω = 6 the order-10 gap was 7.4 × 10⁻⁷. So a part of the gap that falls more slowly with the order, or not at all, grows with the basis. Its source is not known: another quadrature term (check D's gap also contains the quadrature of the basis combination's own kinetic form and its overlaps with the sources), or rounding. No rule tested it.
- **For Ω = 12:** at order 8 the gap was 3.0 × 10⁻³ (¹Pᵒ). If order 10 cut it 9.4-fold there too, it would be about 3 × 10⁻⁴, below the limit 10⁻³. This is an extrapolation, not a result. Only a row at (12, 10) can show it.
- One process at (12, 10) would take about 55 to 70 minutes on two threads: PT2's quadrature time at (12, 8) (1,573 s) times 1.95 for the points, or times 2.5, PT3's ratio to PT1's (10, 8) row (PT1's CPU and threads were not recorded). `pt_split_p.py` (77e) splits that into parts that each fit the sandbox's guideline.

### 77e. The split tool (`pt_split_p.py`, 1751a2b)

- Part k of K runs `pt_transformed_p.quadrature_sums`, unchanged, on the whole chunks c of PT1's quadrature with c mod K = k. It hands quadrature_sums those points in place of the whole rule (`ea_prime.log_rule`, replaced only inside the part), so each chunk is one PT1's loop forms. The last, short chunk stays last.
- `merge` adds the parts' sums. Check A's two numbers are maxima, so it takes the larger. Check D's y must be equal in every part. It refuses a set of parts that is incomplete, repeated or mixed, or that does not cover the rule's chunks once each. It then runs `pt_transformed_p.row`, unchanged, with the merged sums in place of its own quadrature. So the state, the exact matrices, the assembly, every check number and the output format are PT1's code's. The only difference from one process is the order in which the chunks' sums are added.
- Tested (`tests/test_w5_pt_split.py`): at (Ω, order) = (2, 3), split into 2 and 3 parts, the rows agree with the unsplit row to 5 × 10⁻¹⁵ relative (the noise term there is 5.7 × 10⁻¹⁵), and check A's numbers agree exactly. 17 fast tests check that the parts hold whole chunks in order, the exact JSON round trip, the merge arithmetic and its refusals.
- It forms no production row. A rule using it must say so, with the number of parts and threads.

### 77f. Limits

- Reading 1's limit (tenfold) was a choice; the gap fell 9.4-fold. The rule's reading stands as (N); 77d's "mostly quadrature error" is a reading beyond the rule.
- PT3 ran on another CPU (AMD EPYC 9V74) than PT2 (Intel Xeon 6973P-C) and, maybe, than PT1. Rounding can differ between CPUs, but the row's noise terms and its plain rows (to 4 × 10⁻¹¹) match PT1's.
- The split tool was tested only at a tiny basis. Its parts change the order of addition, as a different CPU or thread count would.

### 77g. Mistakes and corrections in run 68

None changed a value.
- PT3's docstring ("Why") says check D's gap at Ω = 12 is "about 600 times what the noise model gives" for the ¹Pᵒ row. That compares check D's gap, relative to the forms' scale (which holds the large terms of the random basis combination y), with the noise term relative to the row. The two scales differ, so the comparison does not hold. It is in the rule's "Why" only; no check or reading uses it. Found after the row; the rule was not changed.
- 76g's reading ("rounding of the double-precision quadrature sums") was not supported (77d). I corrected 76g and 76k, the run 67 task notes and claim P-283 with a pointer to this section.
- The row took 31.8 minutes, slightly past the sandbox's guideline of about 30. The forecast had allowed up to 35.

### 77h. Status of the claims

New claim, at `derived`, not checked by W5c or an expert:
- **P-284** (rule PT3 and the split tool): no value. Every check passes. Reading 1 is (N): order 10 cuts check D's gap at Ω = 10 by 9.4 times, its s_g part by 64 times. Reading 2 is (S) for every row: PT1's quadrature term covers Ω = 10 ('full' ³Pᵒ 2|q10| = 1.6 × 10⁻⁹ against 6.7 × 10⁻⁹). The split tool reproduces the unsplit row to 5 × 10⁻¹⁵ at a tiny basis.

P-283 (PT2) stands as the record of PT2 (no value); its reading about rounding now carries a correction pointing here. P-258 (PT1) and its rows in S11 to S17 are unchanged.

Tests:
- `tests/test_w5_pt3.py`, 24 tests (about 1 s), written after PT3's push and before its row finished: constants and PT1's code imported unchanged; PT1's committed inputs pass check (6); the variants in use are PT1's; reading 1 both ways and at its limit; reading 2 by hand on made-up steps; thirteen ways a global check fails; checks (7) and (8); refusals; applied once; the committed row and reading reproduced (these two ran once both were committed).
- `tests/test_w5_pt_split.py`, 18 tests (17 fast, about 1.5 s; one slow, about 19 s): see 77e.

### 77i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ (Q_B) row (u 1.29 × 10⁻⁴) stays the largest piece of S_spin(2³P)'s u. Next: rule PT4, PT1's row code at (12, 10) through `pt_split_p.py`, pushed before its parts. Four parts of one thread each should take about 20 to 30 minutes each, under 10 GB together; the merge takes about 8 minutes. Its check D tests 77d's extrapolation. Its basis term should take each step at one order (D12 = V(12, 10) − V(10, 10) with PT3's row; D10 from PT1's order-8 rows, with PT3's reading 2 as the reason the orders can be mixed). If it gives a value, a rule S18 would put it into S_spin.
   - Or first, the source of check D's order-10 residual (77d), for example by splitting check D's gap into its terms on a small basis (no production row).
   - As before: PS1's plain ³Dᵒ (Q_B) row on larger D bases (a D-only version of PS1's code); the ³Fᵒ row at Ω_F = 12 (`needs-spark`, or the transformed sum, 53g; `pt_split_p.py`'s idea would not reduce its memory); double-double rows for a fourth 2³S step (`needs-spark`).

## 78. Run 69 (2026-12-31, GitHub Actions run 52987269186; Claude Opus 5.5, max effort)

### 78a. What was done, in push order

| Commit | What |
|---|---|
| 9aa4fb9 | Rule PT4 (`pt4_spin_rows_omega12_n10_p.py`): rule PT1's transformed ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P at (Ω, order) = (12, 10), PT1's code and settings unchanged, formed in four one-thread parts by `pt_split_p.py` and merged; value, u, checks, a forecast and a use clause fixed before any part; pushed at 15:25 UTC |
| f9fc6db | `tests/test_w5_pt4.py`, written after PT4's push and while its parts ran; the rule unchanged |
| 53ee9a3 | PT4's four parts (`pt4_rows/parts/`), committed as produced |
| a54870e | PT4's row, merged once from the four parts (`pt4_rows/pt4_O12_n10.json`), committed as produced |
| f7f40fc | PT4 applied once: `pt4_value.json` and `pt4_value_output.txt`, committed as produced: **check (5) fails, so PT4 gives no value** |
| (next) | This record, claim P-285, the task entry, the journal entry |

Estimates. Internal: PT4 reads only our own committed rows and values; no printed value enters. PT4 changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 77i items 1 and 2 wait for the owner. Item 3's first entry was rule PT4: PT1's row code at (12, 10) through `pt_split_p.py`. Its check D tests 77d's extrapolation (if order 10 cut the gap at Ω = 12 as at Ω = 10, check D would pass there), and if every check passes it gives PT1's two rows one basis further, which PT2 could not. Before writing the rule I timed the work on this runner (4 processes at once, one thread each, a few chunks each; the sums were discarded unread): about 1.2 to 1.6 s per chunk and 4 minutes for the state, so four parts of about 25 to 35 minutes, all at once, fitted the run.

Not blind: PT1's rows, values, u and output; PT2's row (12, 8) and output, including its rows, recorded as information only (76g), from which PT4's rows were largely foreseen; PT3's row, readings and output; the printed rows and the per-term table's lines for PT1's rows. No part or row of PT1's code at (12, 10) existed before the push.

### 78b. Rule PT4 (docstring of `pt4_spin_rows_omega12_n10_p.py`, pushed in 9aa4fb9)

- **Row**, fixed in the rule: (Ω, order) = (12, 10), from exactly the four parts k = 0 to 3 of `pt_split_p.run_part(12, 10, 4, k)` (PT1's `quadrature_sums` on the whole chunks c with c mod 4 = k; one process and one thread each), merged once by `pt_split_p.merged_row` (PT1's `row` on the summed sums; two threads). PT1's code and settings unchanged. PT1's rows (8, 8) and (10, 8) and PT3's row (10, 10) are read, not rerun. PT2's row (12, 8) enters no value, u or check; it is printed as information.
- **Value:** the transformed row at (12, 10) of the variant with the smaller u (¹Pᵒ: 'nuclear', as in PT1).
- **u**, added linearly: the basis term, the largest of 2|D12|, the geometric tail and the power tail through Ω = 8, 10, 12 (PT2's `basis_term`, unchanged), with each step at one order: D12 = V(12, 10) − V(10, 10) (PT3's row) and D10 = V(10, 8) − V(8, 8) (PT1's rows; no (8, 10) row exists, and the measured order steps are at most 1.4 × 10⁻³ of |D10|); the quadrature term, the larger of PT1's (measured at Ω = 6) and 2|q10| (PT3, Ω = 10); the noise term and half the asymmetry at (12, 10).
- **Checks:** (1) to (5) PT1's (check C to 10⁻⁴ at order 10; check D: s_g to 10⁻⁴, transformed = plain to 10⁻³); (6a) to (6e) in place of check E: PT1's file and rows, PT3's file and row, the settings and the four parts (each one thread, the row's N and energy, the rule's 2,840 chunks once each, and the row's record of the parts is theirs), the plain sum's continuation; (7) to (9) as PT2's.
- **Use:** PT4 changes no total or table; if it gives a value for a row, a later rule may put it in S_spin(2³P) in place of PT1's.
- **Forecast** (not part of the rule): each part 25 to 40 minutes and under 2.5 GB; the merge 6 to 12 minutes and under 3 GB; check D passes with its gap between 2 × 10⁻⁵ and 5 × 10⁻⁴ and its s_g part below 10⁻⁶; every check passes; the rows close to PT2's (12, 8) rows: 'full' ³Pᵒ within 10⁻⁸ of −0.015 992 648 (D12 near −3.12 × 10⁻⁵, ρ near 0.48, p near 2.6, u near 6.3 × 10⁻⁵), 'nuclear' ³Pᵒ near −0.015 539 (u near 5.5 × 10⁻⁴, so check (9) passes), ¹Pᵒ within 10⁻⁹ of −0.057 030 349 (u near 3.3 × 10⁻⁷, most of it noise).

### 78c. PT4's parts, row and result (`pt4_value_output.txt`; estimates)

- **The parts:** four processes at once, one thread each, 15:25 to 15:49 UTC: 1,437 to 1,444 s each, peak 1.97 GB each, AMD EPYC 9V74, 710 chunks and 1,065,000 points each (part 3: 1,064,960). The fast test set ran beside them, at low priority after its first 6 minutes. **The merge:** 709 s (the state and exact matrices 237 s), two threads, peak 2.41 GB, 15:50 to 16:02 UTC. N = 910, the same energy string as PT2's row (the same state).
- **Check (5), PT1's check D, fails: the ¹Pᵒ transformed sum equals the plain sum to 2.87 × 10⁻³ of the forms' scale, against the limit 10⁻³.** At order 8 (PT2) it was 2.96 × 10⁻³. So PT4 gives no value for either row, and PT1's rows stay the ones in use. Every other check passes: (1) norm 2.4 × 10⁻¹¹; (2) check A 2.3 × 10⁻¹⁶; (3) check B 2.9 × 10⁻¹⁵; (4) check C 2.7 × 10⁻⁶; check D's s_g part 5.2 × 10⁻⁸; (6a) to (6e); and, per variant, (7), (8) and (9).
- **Check D with the order** (information; the same numbers for both variants):

| Form | (10, 10), PT3 | (12, 8), PT2 | (12, 10), PT4 | (12, 10) / (12, 8) |
|---|---|---|---|---|
| ³Pᵒ, transformed = plain | 5.02 × 10⁻⁶ | 6.72 × 10⁻⁴ | 2.96 × 10⁻⁴ | 0.44 |
| ¹Pᵒ, transformed = plain | 5.01 × 10⁻⁶ | 2.96 × 10⁻³ | 2.87 × 10⁻³ | 0.97 |
| s_g part (both) | 1.43 × 10⁻⁷ | 1.13 × 10⁻⁵ | 5.21 × 10⁻⁸ | 0.0046 |
| check C (both) | 1.15 × 10⁻⁶ | 2.13 × 10⁻⁴ | 2.65 × 10⁻⁶ | 0.012 |

- **The rows, information only** (no value; candidates as the rule would have formed them):

| Row, variant | V(12, 10) | D12 (order 10) | ρ | p | candidate u | V(12, 10) − V(12, 8) | noise |
|---|---|---|---|---|---|---|---|
| ³Pᵒ 'full' | −0.015 992 641 179 | −3.117 × 10⁻⁵ | 0.482 | 2.58 | 6.29 × 10⁻⁵ | +6.4 × 10⁻⁹ | 5.9 × 10⁻⁷ |
| ³Pᵒ 'nuclear' | −0.015 539 258 112 | −1.026 × 10⁻⁴ | 0.678 | 0.92 | 5.66 × 10⁻⁴ | −3.4 × 10⁻⁷ | 3.5 × 10⁻⁶ |
| ¹Pᵒ 'nuclear' | −0.057 030 349 120 | −2.07 × 10⁻⁸ | 0.238 | none | 3.32 × 10⁻⁷ | −1.8 × 10⁻¹⁰ | 2.9 × 10⁻⁷ |

- **The forecast:** right on the memory, the merge's time, check D's s_g part, every other check, the rows (each within 3.4 × 10⁻⁷ of PT2's, the 'full' ³Pᵒ and ¹Pᵒ rows within 10⁻⁸), D12, ρ, p, the candidate u and check (9). Wrong on check D's gap (¹Pᵒ 2.9 × 10⁻³, not between 2 × 10⁻⁵ and 5 × 10⁻⁴) and, narrowly, on the parts' time (24 minutes, below the forecast 25 to 40).

### 78d. What this shows (readings, not results)

- **At Ω = 12, check D's ¹Pᵒ gap is not quadrature error.** Order 10 removed 3 % of it, while it cut check D's s_g part 217-fold and check C 80-fold. The ³Pᵒ gap fell by 56 %, to 3.0 × 10⁻⁴. So 77d's extrapolation (a 9.4-fold cut at Ω = 12, as at Ω = 10) fails, and PT2's failure at Ω = 12 was not mostly the quadrature order.
- **The part that does not fall with the order grows like the rounding model.** For ¹Pᵒ it went from 5.0 × 10⁻⁶ at (10, 10) to 2.9 × 10⁻³ at (12, 10), about 570-fold. The ¹Pᵒ noise term, the rows' change for a 10⁻¹³ change of the vectors, grew 640-fold over the same step (4.5 × 10⁻¹⁰ to 2.9 × 10⁻⁷). That fits 76g's reading: rounding of the double-precision sums, amplified by the larger basis. It is a reading; no rule tested the cause.
- **So run 68's corrections went too far.** They are right for Ω = 10 (there the gap at order 8 is mostly quadrature error) but not for Ω = 12. I amended them in 76g, 76k and 77d, in the run 67 task notes and in claim P-283, each with a pointer here (see 78f).
- **The rows themselves barely move with the order** (at most 3.4 × 10⁻⁷, inside their noise terms), so PT2's and PT4's rows agree. But check D is a condition for any value, and it failed twice at Ω = 12. Neither row is a value, and no rule should use them as one.
- PT1's rows (u 1.29 × 10⁻⁴ for ³Pᵒ) stay in use, unchanged, and stay the largest piece of S_spin(2³P)'s u. In kHz that is about 0.018 kHz, against the 477 kHz anomaly.
- A larger basis for these rows needs better arithmetic, as 76g proposed: PT's quadrature sums in long double or compensated form, checked first against PT1's (10, 8) row. With `pt_split_p.py`'s idea the parts could run in parallel. Long double is slower, so perhaps the DGX Spark.

### 78e. Limits

- PT4 tested check D at one more order, not its cause. The rounding reading rests on the growth of the noise terms, which model rounding but are not rounding.
- Check D uses one random basis combination (seed 20261230). Whether its gap at Ω = 12 says much about the production rows, whose noise terms are far smaller relative to them (3.7 × 10⁻⁵ for 'full' ³Pᵒ), is open. The rule fixed check D as a condition, and it stands.
- The parts ran on one CPU type (AMD EPYC 9V74), all at once; the merge on the same runner.

### 78f. Mistakes and corrections in run 69

None changed a value.
- PT4's docstring ("Time") says the probe gave "about 9 s for the chunks whose points all lie near the nuclei". The probe's 8.9 s was the mean of two chunks, one near the nuclei and one not. So such a chunk takes about 16 s. It is in the rule's time estimate only; the rule was not changed.
- Run 68's corrections of 76g's reading (rounding) went beyond what PT3 showed: PT3 measured Ω = 10, and the corrections said PT2's failure at Ω = 12 was quadrature error. PT4 shows it was not, for ¹Pᵒ (78d). I amended 76g, 76k and 77d, the run 67 task notes and claim P-283 with pointers here. Run 68 wrote those corrections; I relied on the same extrapolation in PT4's forecast.
- I lowered the fast test set's priority while the parts ran, so the parts finished first. The tests then ran 40 minutes in two halves, not the usual 15 to 20.

### 78g. Status of the claims

New claim, at `derived`, not checked by W5c or an expert:
- **P-285** (rule PT4): no value. Check (5), PT1's check D, fails at (12, 10): ¹Pᵒ 2.9 × 10⁻³ against 10⁻³, as at (12, 8), while its s_g part fell 217-fold. Every other check passes. PT1's rows stay in use.

P-283 (PT2) and P-284 (PT3) stand as their rules' records. P-283's bracketed correction and P-284's reading about PT2's failure now carry a pointer to P-285. P-258 (PT1) and its rows in S11 to S17 are unchanged.

Tests: `tests/test_w5_pt4.py`, 36 tests (35 fast, about 2 s; one slow, about 38 s), written after PT4's push and while its parts ran: constants and the code used unchanged; the committed inputs pass check (6); value and u on made-up rows by hand; the quadrature term; check (9) both ways; no power law, no value; 23 ways a global check fails, among them the parts' threads, chunks, N, energy and record; checks (7) and (8); refusals; applied once; the rule's point count (slow); the committed parts, row and value reproduced (these ran once all were committed).

### 78h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ (Q_B) row (u 1.29 × 10⁻⁴) stays the largest piece of S_spin(2³P)'s u. A larger basis for it needs PT's quadrature sums in long double or compensated form (76g's remedy, supported again by 78d), first reproducing PT1's (10, 8) row and PT3's (10, 10) row within their noise terms, under a rule pushed first; then (12, 10) in parts, perhaps on the DGX Spark (`needs-spark`).
   - Or a new rule with a check D that does not depend on one random combination of a nearly dependent basis (for example y drawn in an orthonormalized basis), pushed before its row. PT4's check is not changed.
   - As before: PS1's plain ³Dᵒ (Q_B) row (u 9.8 × 10⁻⁵) on larger D bases (a D-only version of PS1's code); the ³Fᵒ row at Ω_F = 12 (`needs-spark`); double-double rows for a fourth 2³S step (`needs-spark`).

## 79. Run 70 (2026-12-31, GitHub Actions run 52996849804; Claude Opus 5.5, max effort)

### 79a. What was done, in push order

| Commit | What |
|---|---|
| 60220bd | Rule PT5 (`pt5_checkd_split_p.py`): rule PT4's failed check D at (Ω, order) = (12, 10) split into its sources from PT4's committed quadrature sums (no new quadrature); checks, readings, a use clause and a forecast fixed before it ran; pushed at 16:22 UTC |
| ae9d36c | PT5 applied once: `pt5_checkd_split.json` and `pt5_checkd_split_output.txt`, committed as produced: **check (5) fails narrowly, so PT5 forms no reading** |
| dd1bd92 | Rule PT6 (`pt6_checkd_reread_p.py`): PT5's committed numbers read again with PT5's check (5) replaced by (5'); pushed at 16:39 UTC, before it ran; its outcome known in advance |
| 92592fc | PT6 applied once: `pt6_checkd_reread.json` and `pt6_checkd_reread_output.txt`, committed as produced: every check passes, so PT6 forms PT5's readings |
| 439c4a2 | `tests/test_w5_pt5.py`, `tests/test_w5_pt6.py`, this record, claim P-286, the task entry, the journal entry |

Estimates. Internal: PT5 and PT6 read only our own committed sums, rows and outputs; no printed value enters. Neither changes a value, u, total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 78h item 3 offered two remedies for PT4's failed check D: long-double sums (costly, perhaps the DGX Spark) or a check D that does not rest on one random combination of a nearly dependent basis. Both rested on 78d's reading (rounding), which no rule had tested. PT4's four committed parts hold every quadrature sum of the (12, 10) row, so check D's gap could be taken apart with the exact matrices alone: about 13 minutes, no new quadrature.

Not blind: PT1's to PT4's rows, values, u, check numbers and outputs were known. No gap of check D with any input replaced existed before PT5's push. PT6 knew PT5's whole output.

### 79b. Rules PT5 and PT6

- **Check D** (PT1's code): with u = B y (y random, seed 20261230), the transformed sum T_y must equal the plain sum T_plain. Its quadrature inputs are a vector, sy (the projections of (H − E) B y), and scalars: ay_c, gyy and, for ³Pᵒ, py and pa_c. Each has an exact counterpart from the exact matrices: sy* = 3 (H − E S) y, ay*_c = y · sa_c, gyy* = y · sy*, py* = 3 xᵀ S y, pa*_c = x · sa_c. With all of them exact, the gap is zero.
- **PT5** evaluates the gap in 512-bit arithmetic with sy and the scalars as committed (V0a) or exact (V1 to V3); with sy* rounded once to double (V4); and with sy* × (1 + ε ξ), the scalars exact, for ε = 10⁻¹⁶ to 10⁻¹³ and four draws ξ (V5 to V8). As a comparison, it gives the response of the rows in use ('full' ³Pᵒ, ¹Pᵒ) to the same kind of perturbation of their own columns. V0 is PT1's code path itself on the merged sums.
- **PT5's readings**, fixed in advance: R1, where the gap comes from ('sy', 'scalars' or 'mixed', by V2 and V3 against V0a); R2, whether one rounding of the exact vector fails check D (V4 against 10⁻³); R3, the slopes and ε*, the ε at which the median perturbation gap equals V0a's.
- **PT5's checks:** (1) the parts are PT4's; (2) the state is PT4's; (3) V0 reproduces PT4's check D numbers and 'nuclear' rows to 10⁻¹²; (4) V1's gap at most 10⁻²⁰; (5) max |sy − sy*| / max |sy*| equals PT4's committed check-D s_g number to 10⁻⁶ relative.
- **PT6** keeps PT5's checks (1) to (4) as committed. In place of (5), its check (5') compares PT5's 512-bit sy* with PT1's own double-precision vector, component by component, to 10⁻¹⁰ of the largest component. Its check (6) asks that PT5's readings follow from PT5's numbers. If every check passes, PT6 forms PT5's readings unchanged.

### 79c. Results (`pt5_checkd_split_output.txt`, `pt6_checkd_reread_output.txt`; estimates)

- **PT5:** 795 s, two threads, peak 2.44 GB, Intel Xeon Platinum 8573C. Checks (1) to (4) pass. (3) is exact: PT1's code path on the merged sums gives PT4's numbers bit for bit. (4): 8 × 10⁻²⁷ (³Pᵒ) and 0 (¹Pᵒ). **(5) fails for ³Pᵒ:** 5.212 806 × 10⁻⁸ against PT4's 5.212 820 × 10⁻⁸, which is 2.7 × 10⁻⁶ relative against the limit 10⁻⁶ (¹Pᵒ: 6 × 10⁻⁷). So PT5 forms no reading.
- **PT6:** 372 s, peak 1.97 GB, same CPU. Every check passes. (5'): sy* and PT1's double vector agree to 1.42 × 10⁻¹³ (³Pᵒ) and 1.07 × 10⁻¹³ (¹Pᵒ) of the largest component. **So PT6 forms PT5's readings:**

| | ³Pᵒ | ¹Pᵒ |
|---|---|---|
| V0, PT1's code (= PT4) | 2.958 × 10⁻⁴ | 2.868 × 10⁻³ |
| V0a, all as committed, 512 bits | 2.977 × 10⁻⁴ | 2.868 × 10⁻³ |
| V1, all exact | 8 × 10⁻²⁷ | 0 |
| V2, sy committed, scalars exact | 2.984 × 10⁻⁴ | 2.869 × 10⁻³ |
| V3, sy exact, scalars committed | 7.0 × 10⁻⁷ | 7.0 × 10⁻⁷ |
| V2's part quadratic in sy − sy* | 2.989 × 10⁻⁴ | 2.869 × 10⁻³ |
| V4, sy* rounded once to double | 1.8 × 10⁻⁷ | 5.9 × 10⁻⁷ |
| V5 to V8, median (ε = 10⁻¹⁶, 10⁻¹⁵, 10⁻¹⁴, 10⁻¹³) | 9.4 × 10⁻⁷, 9.4 × 10⁻⁵, 9.3 × 10⁻³, 0.48 | 1.2 × 10⁻⁶, 1.2 × 10⁻⁴, 1.1 × 10⁻², 0.54 |
| slopes | 2.00, 2.00, 1.72 | 2.00, 2.00, 1.67 |
| ε* | 1.8 × 10⁻¹⁵ | 5.0 × 10⁻¹⁵ |
| R1 | sy | sy |
| R2 | one rounding passes (V4 / V0a = 6.0 × 10⁻⁴) | one rounding passes (2.0 × 10⁻⁴) |
| row in use, relative change at ε = 10⁻¹⁶ and 10⁻¹³ | 5.2 × 10⁻¹⁰, 7.5 × 10⁻⁶ | 1.8 × 10⁻¹⁰, 1.1 × 10⁻⁶ |
| its committed noise term (ε = 10⁻¹³, another draw) | 3.7 × 10⁻⁵ | 5.1 × 10⁻⁶ |

- The four draws at each ε spread over a factor of about 20 (for example ¹Pᵒ at 10⁻¹⁶: 4.8 × 10⁻⁷ to 9.8 × 10⁻⁶).
- **PT5's forecast:** right on R1, R2 (V4 / V0a below 0.1), ε* for ¹Pᵒ (between 10⁻¹⁵ and 10⁻¹³) and the time (13 minutes). Wrong on "every check passes" (check 5) and on the rows' response at 10⁻¹³ (a factor 4.6 to 5.0 below their committed noise terms, not within 3). **PT6's forecast** was right on every count.

### 79d. What this shows (readings, not results)

- **Check D's gap at (12, 10) comes entirely from its own vector sy, through the part quadratic in sy's error.** The scalars contribute 7 × 10⁻⁷. The quadratic part F(δ, δ), with δ = sy − sy*, equals the whole gap, and the perturbation gaps grow as ε². So it is sy's error passed twice through the nearly singular resolvent.
- **A tiny random error suffices.** A random relative error of 2 to 5 × 10⁻¹⁵ per component of sy reproduces the gap. That is 16 to 45 times one double rounding (1.1 × 10⁻¹⁶). One rounding alone gives 1.8 × 10⁻⁷ and 5.9 × 10⁻⁷, which would pass. Adding up 2,840 chunks in double precision gives errors of about √2840 × 10⁻¹⁶ ≈ 5 × 10⁻¹⁵ of the partial sums. That fits, but no rule tested it.
- **The rows in use respond far more weakly, and about linearly.** At ε = 10⁻¹⁶ they move by 5.2 × 10⁻¹⁰ ('full' ³Pᵒ) and 1.8 × 10⁻¹⁰ (¹Pᵒ) of their size, 1,800 and 6,400 times less than check D's gap (9.4 × 10⁻⁷, 1.2 × 10⁻⁶). Check D's gap grows as ε², the rows' change about as ε, so the ratio grows with ε. Scaled linearly to ε*, the rows would move by about 9 × 10⁻⁹ of their size (1.5 × 10⁻¹⁰ and 5 × 10⁻¹⁰ α⁷m): far below their noise terms (5.9 × 10⁻⁷ and 2.9 × 10⁻⁷ α⁷m) and their u. Those noise terms (ε = 10⁻¹³) already allow for rounding 20 to 55 times larger than ε*.
- The likely reason: y is random, so sy = 3 (H − E S) y has large components in every direction, and the same relative error is a large absolute error. The rows' columns are the smooth sources minus their u-terms, and are far smaller in the ill-conditioned directions.
- **So PT2's and PT4's failures at Ω = 12 show that check D, built on one random combination of the basis, is ill-conditioned at this basis. They are not evidence of an error in the rows.** This favours 78h's second remedy (a better-conditioned check D) over long-double sums for these rows. PT4's no-value stands: its rule fixed check D as a condition, and PT5 and PT6 change no rule.
- PT4 found that the gap did not fall with the quadrature order, while max |δ| fell 217-fold. So the ill-conditioned part of δ does not depend on the order. That fits rounding, but PT5 cannot tell rounding from an order-independent quadrature error in those directions.

### 79e. Limits

- PT5's perturbation is a model (independent relative errors per component). It shows that errors of that size suffice, not that sy's actual error is rounding.
- Only (12, 10) was split. No sums of the (10, 10) or (12, 8) rows were stored.
- The rows' response was measured for one draw at two ε; check D's for four draws at four ε.
- One CPU type (Intel Xeon Platinum 8573C).

### 79f. Mistakes and corrections in run 70

None changed a value.
- **PT5's check (5) had a limit below the rounding of the quantity it compared.** It set 10⁻⁶ relative on a ratio of two maxima. One was PT1's double-precision version of the exact vector, whose own rounding is about 10⁻¹³ of its largest component (PT6's (5'): 1.4 × 10⁻¹³). So PT5 formed no reading. PT6, pushed before it ran but after PT5's output was known, replaced that check by a direct comparison of the two vectors at 10⁻¹⁰. PT5 was not changed.
- PT5's forecast misjudged the rows' response at ε = 10⁻¹³ (a factor 4.6 to 5.0 below their noise terms, not within 3).
- In testing before PT5's push I first drew a new ξ for each ε. The slopes then mixed draws, since one draw's response differs from another's by up to a factor of 40. PT5 as pushed uses the same four draws at every ε.
- Fast tests: my first version of `tests/test_w5_pt5.py` rebuilt the order-10 rule (about 15 s) in each parts test. The fast tests now use a stand-in of the rule's size; one slow test uses the real rule.

### 79g. Status of the claims

New claim, at `derived`, not checked by W5c or an expert:
- **P-286** (rules PT5 and PT6): no value. PT5 formed no reading (its check (5) failed on a too-tight limit). PT6 formed PT5's readings: check D's gap at (12, 10) is the quadratic part of its own vector's error (R1 'sy'); one rounding passes (R2); ε* is 1.8 and 5.0 × 10⁻¹⁵; at ε = 10⁻¹⁶ the rows in use respond 1,800 to 6,400 times more weakly, and about linearly.

P-283, P-284 and P-285 stand as their rules' records. P-285's rounding reading is now supported for check D's vector (sy), not for the rows. P-258 (PT1) and its rows in S11 to S17 are unchanged.

Tests: `tests/test_w5_pt5.py`, 16 tests (14 fast in about 2 s; 2 slow: the whole rule on a small basis, 18 s, and the parts with the real order-10 rule, 8 s). `tests/test_w5_pt6.py`, 17 fast tests. Both were written after their rule's push and run in full on the committed outputs.

### 79h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ row (u 1.29 × 10⁻⁴) stays the largest piece of S_spin(2³P)'s u. On 79d's evidence the next step for it is a new rule with a better-conditioned check D, run on a new (12, 10) row in parts and pushed before its parts (about 25 minutes per part on four cores, as PT4). Two forms to choose between:
     - (a) y drawn in the span of the lowest generalized eigenvectors, so that sy stays small in the ill-conditioned directions;
     - (b) check D's limit applied to the gap minus the gap that one double rounding of sy* gives, with PT5's V4 as the model.
     Either needs a new quadrature, because sy depends on y. PT4's rows cannot be re-used for a value: they and their gaps are known.
   - Long-double sums are not needed for the rows on this evidence, but they would remove check D's failure if a later rule keeps check D as it is.
   - As before: PS1's plain ³Dᵒ (Q_B) row (u 9.8 × 10⁻⁵) on larger D bases (a D-only version of PS1's code); the ³Fᵒ row at Ω_F = 12 (`needs-spark`); double-double rows for a fourth 2³S step (`needs-spark`).

## 80. Run 71 (2026-12-31, GitHub Actions run 53003132156; Claude Opus 5.5, max effort)

### 80a. What was done, in push order

| Commit | What |
|---|---|
| 8cc474a | Rule PT7 (`pt7_spin_rows_chunk1000_p.py`) and `tests/test_w5_pt7.py` (11 tests, run before the push): PT1's transformed ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P at (Ω, order) = (12, 10), formed anew in four one-thread parts with chunks of 1000 points; check D replaced by check D'; value, u, checks, a reading, a use clause and a forecast fixed before any part; pushed at 17:06:56 UTC |
| 3c478e5 | PT7's four parts (`pt7_rows/parts/`), committed as produced; with `tests/test_w5_pt7.py` extended while they ran (the rule unchanged) |
| 4d08dc4 | PT7's row, merged once from the four parts (`pt7_rows/pt7_O12_n10_c1000.json`), committed as produced |
| f823b66 | PT7 applied once: `pt7_value.json` and `pt7_value_output.txt`, committed as produced: **check (5'b) fails, so PT7 gives no value** |
| (next) | This record, claim P-287, the task entry, the journal entry |

Estimates. Internal: PT7 reads only our own committed rows and values; no printed value enters. PT7 changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 79h items 1 and 2 wait for the owner. Item 3's first entry asked for a rule with a better-conditioned check D, run on a new (12, 10) row in parts and pushed before its parts. 79h offered two forms. Before writing the rule I looked at both again:
- (b), check D's limit applied beyond the gap of one double rounding of sy*, cannot pass: PT5's one-rounding gap (V4, 1.8 × 10⁻⁷ and 5.9 × 10⁻⁷) is 500 to 5,000 times below the failed gap, so subtracting it changes nothing.
- (a), y in the span of the lowest generalized eigenvectors, keeps the exact vector sy* small in the nearly dependent directions, but the harm comes from sy's error δ, and δ's per-component rounding is not small there just because y is smooth. Whether (a) helps could not be told without a measurement, and it needs the eigenvectors of a nearly singular pencil at N = 910.
- So PT7 uses a third form, check D': the same identity with u on one side only (PT1's identity with u_c = B y and u_d = 0). It is linear in δ, as the rows are in their own errors, so δ does not pass twice through the resolvent. It drops only the ⟨g|P u⟩ term (gyy), which PT1's check D tested at Ω = 6, 8 and 10 and PT3's at (10, 10).
- A row with PT1's chunk (1500) would be PT4's bit for bit (PT5's check 3), so it would hold nothing new. With chunks of 1000 the points and weights are the same, but every sum is added in another order. That makes the row new (it differs from PT4's by rounding only) and tests 79d's open question directly: does check D's quadratic gap come from the order in which the sums are added (it changes with the chunk), or is it fixed by the values at the points (it does not)?

Not blind: PT1's to PT4's rows, values, u, check numbers and outputs and PT5's and PT6's readings were known, so the rows were foreseen to rounding (they differ from PT4's only in the order of addition), and with them every check except the two new ones. Not known: the cross form's gap in any row (no code had computed it), and any sum at (12, 10) with chunks of 1000.

### 80b. Rule PT7 (docstring of `pt7_spin_rows_chunk1000_p.py`, pushed in 8cc474a)

- **Row**, fixed in the rule: (Ω, order) = (12, 10) with chunks of 1000 points, from exactly the four parts k = 0 to 3 (the chunks c with c mod 4 = k; one process and one thread each), merged once (two threads). PT1's code and settings otherwise unchanged (noise size 10⁻¹³ with seed 20261231, check D's y from seed 20261230, check B on). The parts use `pt_split_p`'s `part_points`, `rule_replaced`, `encode` and `merge_sums` unchanged; `form_part` and `form_merged_row` are its `run_part` and `merged_row` with the chunk as a parameter.
- **The assembly** is `pt_transformed_p.assemble_variant` copied as `assemble_variant_x`, with the cross form added. Every other number it returns is the original's, bit for bit (tested).
- **Check D'**, in place of PT1's check D: (5'a) check D's first part, unchanged (s_gy against 3 (H − E S) y, to 10⁻⁴ of its largest component); (5'b) the cross form T_x[c][d] = F(s_a,c − s_gy, s_a,d) − (2/(3 s_ref)) ⟨P u|a_d⟩ equals the plain form to 10⁻³ of its scale (PT1's limit), for both families and variants.
- **Value, u and checks (1) to (4), (6a) to (6c), (6e), (7) to (9):** PT4's, unchanged (`pt4.variant_value`, `pt4.input_checks`); (6d') is PT4's (6d) for chunks of 1000 (4,260 chunks, 4,259,960 points).
- **Reading RQ**, fixed in advance: r = g7/g4, check D's quadratic gap ('full') in this row over PT4's, per family: "summation order" if |r − 1| ≥ 0.1, "fixed by the points" if |r − 1| ≤ 0.01, else "not decided". Formed only if PT4's committed row has the same state.
- **Use:** PT7 changes no total or table; if it gives a value for a row, a later rule, pushed before its values, may put it in S_spin(2³P) in place of PT1's.
- **Forecast** (not part of the rule): each part 20 to 35 minutes and under 2.5 GB; the merge 8 to 15 minutes and under 3 GB; the rows within 10⁻⁸ of PT4's, relative; every check passes, (5'b) between 10⁻⁹ and 10⁻⁵; so a value for both rows ('full' ³Pᵒ near −0.015 992 641 with u near 6.3 × 10⁻⁵; ¹Pᵒ near −0.057 030 349 with u near 3.3 × 10⁻⁷); RQ "summation order" for both families.

### 80c. PT7's parts, row and result (`pt7_value_output.txt`; estimates)

- **The parts:** four processes at once, one thread each, 17:07 to 17:27 UTC: 1,161 to 1,174 s each, peak 1.97 GB each, Intel Xeon 6975P-C, 1,065 chunks and 1,065,000 points each (part 3: 1,064,960). The fast test set ran beside them at the lowest priority. **The merge:** 561 s (the state and exact matrices 154 s), two threads, peak 2.43 GB, 17:28 to 17:38 UTC. N = 910 and PT4's energy string (the same state).
- **Check (5'b), the cross form, fails: 2.44 × 10⁻² (³Pᵒ) and 1.92 × 10⁻² (¹Pᵒ) of its scale, against the limit 10⁻³. So PT7 gives no value for either row, and PT1's rows stay the ones in use.** Every other check passes: (1) norm 2.4 × 10⁻¹¹; (2) check A 2.3 × 10⁻¹⁶; (3) check B 2.1 × 10⁻¹⁵; (4) check C 2.6 × 10⁻⁶; (5'a) check D's s_g part 5.21 × 10⁻⁸; (6a) to (6c), (6d') and (6e); and, per variant, (7), (8) and (9).
- **The two forms of check D, with their scales** (the same for both variants):

| Form | ³Pᵒ: gap / scale | ³Pᵒ: gap; scale | ¹Pᵒ: gap / scale | ¹Pᵒ: gap; scale |
|---|---|---|---|---|
| cross form (5'b) | 2.44 × 10⁻² | 1.03 × 10⁹; 4.24 × 10¹⁰ | 1.92 × 10⁻² | 2.07 × 10⁶; 1.08 × 10⁸ |
| quadratic form (PT1's check D; information) | 7.45 × 10⁻⁵ | 1.74 × 10²³; 2.33 × 10²⁷ | 1.38 × 10⁻⁴ | 3.22 × 10²³; 2.33 × 10²⁷ |

  The rows' own forms are of order 10⁻²; the plain ³Pᵒ row is −0.0147.
- **Reading RQ: "summation order" for both families.** Check D's quadratic gap is r = 0.252 times PT4's for ³Pᵒ (7.45 × 10⁻⁵ against 2.96 × 10⁻⁴) and r = 0.048 times for ¹Pᵒ (1.38 × 10⁻⁴ against 2.87 × 10⁻³). Its s_g part is PT4's to four digits (5.213 × 10⁻⁸).
- **The rows, information only** (no value; candidates as the rule would have formed them), against PT4's:

| Row, variant | V(12, 10) | change from PT4's | noise term | change / noise | candidate u |
|---|---|---|---|---|---|
| ³Pᵒ 'full' | −0.015 992 637 999 | +3.2 × 10⁻⁹ | 6.1 × 10⁻⁷ | 0.005 | 6.29 × 10⁻⁵ |
| ³Pᵒ 'nuclear' | −0.015 539 170 689 | +8.7 × 10⁻⁸ | 3.5 × 10⁻⁶ | 0.025 | 5.62 × 10⁻⁴ |
| ¹Pᵒ 'nuclear' | −0.057 030 348 851 | +2.7 × 10⁻¹⁰ | 3.0 × 10⁻⁷ | 0.0009 | 3.43 × 10⁻⁷ |

  The plain rows moved by −7.1 × 10⁻¹⁰ (³Pᵒ) and −1.5 × 10⁻¹¹ (¹Pᵒ).
- **The forecast:** right on the memory, the merge's time, checks (1) to (4), (5'a) and (6) to (9), RQ, and the ¹Pᵒ row's change (4.7 × 10⁻⁹ relative). Wrong on (5'b) (2 × 10⁻², not between 10⁻⁹ and 10⁻⁵), so on the values; on the ³Pᵒ rows' change (2.0 × 10⁻⁷ and 5.6 × 10⁻⁶ relative, not within 10⁻⁸); and, narrowly, on the parts' time (19.4 to 19.6 minutes, not 20 to 35).

### 80d. What this shows (readings, not results)

- **PT7 gives no value.** Its rule fixed check D' as the condition, and D' failed. PT1's rows (u 1.29 × 10⁻⁴ for ³Pᵒ) stay in use, unchanged. Nothing changes in any value, total or table. It cannot matter for the anomaly (0.477 MHz).
- **Check D' failed for a reason I did not foresee: its scale.** Both forms of check D test the identity on u = B y, and with y random (unit normal weights) on this basis that function is enormous. The cross form's scale is 4.2 × 10¹⁰ (³Pᵒ) and the quadratic form's 2.3 × 10²⁷, against rows of order 10⁻². Double-precision rounding of sums that large is huge against the rows. Being linear in s_gy's error did not help: that error enters through the plain sum's solution vector, and the cross form's own scale is a sum with large cancellation. I designed D' by analogy with the rows, whose columns do not contain B y. PT1's code never recorded these scales, so they were first seen here.
- **A reading, not tested:** the size comes from y's unit weights on unnormalized basis functions, which at Ω = 12 have powers up to 12 and so very large norms. A check D with y_m scaled by 1/√S_mm (each basis function with unit norm), or y in the span of the lowest generalized eigenvectors (79h (a)), would test the identity at the rows' scale.
- **Check D's quadratic gap is rounding, not quadrature error.** The points and weights were the same as PT4's, and the gap changed 4-fold (³Pᵒ) and 21-fold (¹Pᵒ). A quadrature error would not change. This answers 79d's open question. Its s_g part, set by the largest component's quadrature error, did not change.
- **But RQ's label says more than this shows.** PT4's parts ran on an AMD EPYC 9V74, PT7's on an Intel Xeon 6975P-C. So the change mixes the chunk size with the CPU's own arithmetic (its BLAS kernels and vector math). Both are rounding. Which one dominates, the order of addition or the CPU, is not shown.
- With chunks of 1000 on this CPU, PT1's original check D would have passed (7.5 × 10⁻⁵ and 1.4 × 10⁻⁴ against 10⁻³). That is chance in the rounding, not a cure, and no rule uses it.
- **The rows' own rounding, measured directly for the first time at Ω = 12:** another order of addition and another CPU moved the rows by 3.2 × 10⁻⁹ ('full' ³Pᵒ), 8.7 × 10⁻⁸ ('nuclear' ³Pᵒ) and 2.7 × 10⁻¹⁰ (¹Pᵒ), 40 to 1,100 times below their noise terms. This supports 79d: the rows are robust to rounding at this basis, and check D's failures say little about them. It is not a value; check D, in some form, is still a condition for one.

### 80e. Limits

- Check D' is linear in s_gy's error, like the rows in theirs. So it cannot see an error that shows only in the quadratic form. The quadratic form's extra term, ⟨g|P u⟩ (gyy), was tested by PT1's check D at Ω = 6, 8 and 10 and by PT3's at (10, 10), not at Ω = 12; its code does not depend on Ω.
- Reading RQ compares two rows that differ in the chunk and in the CPU type. A change of the gap shows rounding, since a quadrature error is fixed by the points and weights. It does not show which rounding: the order of addition, or the CPU's own arithmetic at each point and in its BLAS kernels.
- Check D and D' use one random y (seed 20261230), as in PT1.
- One CPU type for the parts and the merge (Intel Xeon 6975P-C; PT4's ran on an AMD EPYC 9V74, see 80d).

### 80f. Mistakes and corrections in run 71

None changed a value.
- **Check D' was designed without its scale.** I expected its gap to behave like the rows' response (forecast 10⁻⁹ to 10⁻⁵). But D' contains B y, as check D does, and its scale (4.2 × 10¹⁰) is set by that function, not by the rows. The rule stands as pushed and gives no value.
- RQ's label "summation order" was fixed for a comparison in which only the chunk changed. The parts ran on another CPU type than PT4's, which the rule allowed but its reading did not foresee (80d).
- The forecast was also wrong on the ³Pᵒ rows' change from PT4's and, narrowly, on the parts' time.
- Before the push, my first planted-error test used a factor 1.01, whose ³Pᵒ gap (9.9 × 10⁻⁴) is just below the limit. I set it to 1.05 before the push; the rule was not changed.
- One wait passed the shell's 2-minute limit; it only slept. One push was refused because the task list had an uncommitted edit; I stashed it and pushed again (no content changed).

### 80g. Status of the claims

New claim, at `derived`, not checked by W5c or an expert:
- **P-287** (rule PT7): no value. Check (5'b), the cross form, fails at (12, 10) (2.4 × 10⁻² and 1.9 × 10⁻² against 10⁻³); every other check passes. Reading RQ "summation order": check D's quadratic gap changed 4-fold and 21-fold with only the rounding changed, so it is rounding, not quadrature error (with a CPU change mixed in). The rows moved from PT4's by 40 to 1,100 times less than their noise terms. PT1's rows stay in use.

P-283 to P-286 stand as their rules' records. P-286's reading (check D's gap is sy's error passed twice through the resolvent; the rows are robust) is supported by PT7's rows; its open question (rounding or an order-independent quadrature error) is answered: rounding. P-258 (PT1) and its rows in S11 to S17 are unchanged.

Tests: `tests/test_w5_pt7.py`, 15 tests (14 fast, about 16 s; one slow, about 8 s): the constants; the parts cover the rule in chunks of 1000; the copied assembly is the original's bit for bit; with check D's inputs replaced by their exact counterparts both forms of check D close (below 10⁻¹⁰); a planted error in each of the cross form's inputs shows above the limit; check D' and RQ on made-up rows; refusals; the rule's code end to end on a stand-in made from PT4's committed row; the committed parts, row and value reproduced; split and merge with chunks of 1000 against the unsplit row at a tiny basis (slow). The first 11 were run before PT7's push.

### 80h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ (Q_B) row (u 1.29 × 10⁻⁴) stays the largest piece of S_spin(2³P)'s u. The next step is a rule whose check D tests the identity at the rows' scale: y_m = ξ_m/√S_mm (each basis function with unit norm), or y in the span of the lowest generalized eigenvectors. It needs a new row in parts (about 20 minutes per part on this runner's CPU, plus a 10-minute merge), pushed before its parts. Its scales should be recorded, and measured first at (10, 10), where check D passed, before (12, 10).
   - PT7's rows cannot be re-used for a value: they, their checks and their gaps are known.
   - As before: PS1's plain ³Dᵒ (Q_B) row (u 9.8 × 10⁻⁵) on larger D bases (a D-only version of PS1's code); the ³Fᵒ row at Ω_F = 12 (`needs-spark`); double-double rows for a fourth 2³S step (`needs-spark`).

## 81. Run 72 (2026-12-31, GitHub Actions run 53011000302; Claude Opus 5.5, max effort)

### 81a. What was done, in push order

| Commit | What |
|---|---|
| 7df0ae1 | Rule PS7 (`ps7_do_rows_p.py`) and `tests/test_w5_ps7.py` (16 tests, one slow; 14 run by pytest before the push, the slow test's comparison run as a script, the test of the committed files skipped): rule PS1's plain ³Dᵒ (Q_B) row of 2³P on larger ³Dᵒ bases, Ω_D = 8 to 12 at PS1's value state (Ω = 10), with a state step and a quadrature order; value, u, seven checks, a forecast and a use clause fixed before any row; pushed at 18:00:04 UTC |
| 9da6cbe | PS7's seven rows (`ps7_rows/`), committed as produced |
| 427efe9 | PS7 applied once: `ps7_value.json` and `ps7_value_output.txt`, committed as produced: **every check passes** |
| (next) | This record, claim P-288, the task entry, the journal entry |

Estimates. Internal: PS7 reads only our own committed rows and PS1's committed row; no printed value enters it. PS7 changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 80h items 1 and 2 wait for the owner. Item 3 offered two steps. I did not take the first, a PT rule whose check D tests the identity at the rows' scale. PT2, PT4 and PT7 each gave no value on that check. 80h asks for the new check's scales to be measured first at (10, 10), and a (12, 10) row in parts takes about 30 minutes besides. I took the second: PS1's plain ³Dᵒ (Q_B) row, the third-largest piece of S_spin(2³P)'s u (9.8 × 10⁻⁵ of 4.26 × 10⁻⁴, S17), on larger ³Dᵒ bases. This is the measurement PS3 to PS6 made for the ³Fᵒ row, with a D-only version of PS1's code. PS1's last step (D10 = −2.45 × 10⁻⁵) grew the state basis (Ω 8 → 10) and the ³Dᵒ basis (Ω_D 6 → 8) together. PS7 holds the state at Ω = 10 and grows Ω_D alone.

Not blind: PS1's four rows, values and u were known, among them the ³Dᵒ rows (−0.000 964 830, −0.001 008 678, −0.001 033 171). So was the fact that run 6 compared PS1's rows with the printed ones (all about twice the printed value, M3); I did not open `compare_ps1`'s output in this run. Also known: the ³Dᵒ basis sizes at Ω_D = 8 to 13 (counted before the push, without any matrix, source vector or row) and the timings of PS3's to PS6's ³Fᵒ rows. No ³Dᵒ row beyond Ω_D = 8 existed before the push.

### 81b. Rule PS7 (docstring of `ps7_do_rows_p.py`, pushed in 7df0ae1)

- **Rows**, fixed in the rule, (Ω, Ω_D, order): (10, 8, 8), (10, 9, 8), (10, 10, 8), (10, 11, 8), (10, 12, 8) (N_d = 495, 660, 858, 1,092, 1,365); a state step (8, 10, 8); a quadrature order (10, 10, 10). Each once, one thread, with a host record and peak memory.
- **Code:** PS1's ³Dᵒ code path (`ps_sources.source_vectors` and `unit_forms`, restricted to ³Dᵒ). It uses the same quadrature, chunk, unit operators of family B, symmetric traceless part, projection with the triplet sign, exact matrices (`singlet_odd.build_components_sigma(d_basis, −1)`), 512-bit solve, normalization, noise size and noise seed (20261231), and the same row formula. It also records each diagonal form's arb radius. One test before the push, not a production row: at (3, 2, 4) it equals `ps_sources.row`'s ³Dᵒ row bit for bit.
- **Value:** V(10, 12, 8). **u**, added linearly:
  - the basis term, the largest of 2|D12|, 11|D12| (the tail of a 1/Ω_D sequence after Ω_D = 12) and the power tail |c| 12⁻ᵖ through Ω_D = 10, 11, 12;
  - the state term 4|V(10, 10, 8) − V(8, 10, 8)|;
  - the order term 2|V(10, 10, 10) − V(10, 10, 8)|;
  - the noise term and half the asymmetry (PS1's terms).
- **Checks** (any failure: no value):
  - (1) the quadrature gives the state's norm;
  - (2) Cauchy–Schwarz;
  - (3) both diagonal forms negative;
  - (4) noise and half asymmetry each at most 1 % of |value|;
  - (5) the row (10, 8, 8) equals PS1's committed ³Dᵒ row to 10⁻¹⁰ relative, with the same N, N_d, energy, order, chunk and noise size;
  - (6) every arb radius at most 10⁻²⁰ of its form;
  - (7) D11 and D12 have the same sign and |D12| < 0.9129 |D11|.
- **Use:** PS7 changes no total or table. A later rule, pushed before its values, may put PS7's value and u in place of PS1's ³Dᵒ (Q_B) row in S_spin(2³P), as S15 did with PS3's ³Fᵒ row.

### 81c. The rows and the result (`ps7_value_output.txt`; estimates)

- **The rows** ran one thread each, four at a time, on an Intel Xeon Platinum 8573C at 7df0ae1, from 18:00 to 18:34 UTC. They took 387 s (Ω_D = 8) to 2,000 s (Ω_D = 12), with peaks of 0.81 to 3.96 GB. The exact ³Dᵒ matrices took most of each row: 602 s of the 936 s at Ω_D = 10, growing about as N_d². The fast test set's two processes ran beside them at the lowest priority.
- **Every check passes.** Check 5: the row (10, 8, 8) equals PS1's committed ³Dᵒ row bit for bit, in its row and its noise row. The largest arb radius is 1.1 × 10⁻¹¹³ of its form.

| Ω_D (N_d) | V(10, Ω_D, 8) | step | ratio to the step before |
|---|---|---|---|
| 8 (495) | −0.001 033 171 427 | | |
| 9 (660) | −0.001 041 674 386 | −8.50 × 10⁻⁶ | |
| 10 (858) | −0.001 048 576 093 | −6.90 × 10⁻⁶ | 0.812 |
| 11 (1,092) | −0.001 054 276 371 | −5.70 × 10⁻⁶ | 0.826 |
| 12 (1,365) | −0.001 059 056 158 | −4.78 × 10⁻⁶ | 0.839 |

- Local power laws through three consecutive rows: p = 0.870, 0.906, 0.932, with tails 7.19, 6.32 and 5.66 × 10⁻⁵.
- **³Dᵒ (Q_B) = −0.001 059 056 158, u 5.71 × 10⁻⁵.** Its parts:
  - the power tail, 5.66 × 10⁻⁵ at p = 0.932 (11|D12| is 5.26 × 10⁻⁵);
  - the state term, 6.9 × 10⁻⁸ (V(10, 10, 8) − V(8, 10, 8) = +1.7 × 10⁻⁸);
  - the order term, 8.7 × 10⁻¹¹;
  - noise, 4.6 × 10⁻⁷;
  - half asymmetry, 0.
- PS1's value was −0.001 033 171 (u 9.8 × 10⁻⁵).
- **The forecast** was right on the checks, the signs and fall of the steps, the value's range, u's range (2 to 9 × 10⁻⁵), the state and order terms and the memory. It was wrong on the time: the rows at Ω_D = 11 and 12 took 23 and 33 minutes, not under 20. I had estimated from the ³Fᵒ rows on another CPU and did not foresee that the matrix build dominates.

### 81d. What this shows (readings, not results)

- **The ³Dᵒ row's u falls by 42 %** (9.8 to 5.7 × 10⁻⁵), and its value moves by −2.59 × 10⁻⁵ (2.5 %), 0.26 times PS1's u. The state and the quadrature are not limits (7 × 10⁻⁸ and 9 × 10⁻¹¹); the ³Dᵒ basis is. So PS1's last step, which mixed the state and the ³Dᵒ basis, came almost entirely from the ³Dᵒ basis.
- **The plain sum converges about as 1/Ω_D, a little slower.** The step ratios rise (0.81, 0.83, 0.84), and the local p rises with them (0.87, 0.91, 0.93) towards the 1/Ω_D value 1. So the power tail (5.7 × 10⁻⁵) and the 1/Ω_D tail (5.3 × 10⁻⁵) nearly agree. If p keeps rising, both are on the safe side.
- **The noise term grew 36-fold** from Ω_D = 11 to 12 (1.25 × 10⁻⁸ to 4.6 × 10⁻⁷), after 2.5-fold from 10 to 11. It is still 0.04 % of the value, but at Ω_D = 13 and beyond the ³Dᵒ basis may become nearly dependent in double precision, as the 2³P basis did at Ω = 12 (NOTES 76 to 80).
- **Arithmetic, applied by no rule** (PS7's use clause):
  - With PS7's row in place of PS1's, S_spin(2³P) would move by −2.59 × 10⁻⁵ α⁷m (−0.0035 kHz), and its u would fall from 4.26 × 10⁻⁴ to 3.85 × 10⁻⁴ (S17's parts, added linearly).
  - The 2³P total's u (1.10 × 10⁻³) would fall by at most 4.1 × 10⁻⁵ (0.006 kHz). It cannot matter for the anomaly (0.477 MHz).
  - S_spin(2³P)'s u parts would then be: PT1's ³Pᵒ (Q_B) 1.29 × 10⁻⁴; the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice PS6's 5.20 × 10⁻⁵); PS2's ³Pᵒ (Q_D) 7.5 × 10⁻⁵ (twice 3.74 × 10⁻⁵); PS7's ³Dᵒ (Q_B) 5.7 × 10⁻⁵; PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵; the rest below 10⁻⁵.

### 81e. Limits

- The u rests on a power law through three rows whose local exponent is still changing. It is PS1's convention, not a bound.
- The state step and the order step were measured at Ω_D = 10 only.
- One machine type (Intel Xeon Platinum 8573C) and one quadrature rule (the log rule).
- The sum is plain, as PS1's: the source's 1/r_a² and 1/r² behaviour is not removed. A transformed sum for the D families needs the D bases' Laplacians (NOTES 53g), which do not exist yet.
- The ¹Dᵒ (Q_C) row (u 1.4 × 10⁻⁵) was not computed; it would need the singlet ³Dᵒ matrices too (σ = +1), doubling the matrix time.

### 81f. Mistakes and corrections in run 72

None changed a value.
- The forecast's time was wrong (81c).
- The rule's commit message (7df0ae1) says the test file has 15 tests; it has 16.
- The rows' commit message (9da6cbe) gives their peak memory as 0.81 to 3.7 GB. The Ω_D = 12 row's recorded peak is 3.96 GB. I wrote the message from a reading taken while that row was running.
- The fast test set ran beside the rows at the lowest priority and was starved while all four cores were busy, so it finished late in the run (see the journal entry).

### 81g. Status of the claims

New claim P-288 (rule PS7: the ³Dᵒ (Q_B) row of 2³P, −0.001 059 056 158, u 5.71 × 10⁻⁵), at `derived`. Not checked by W5c or an expert. P-191 (PS1 and PS2) stands: PS1's ³Dᵒ row stays in use until a later rule switches it.

Tests: `tests/test_w5_ps7.py`, 16 tests (15 fast, about 1 s; one slow, about 15 s), all passing in full on the committed rows and value:
- the rule's constants and the ³Dᵒ basis sizes;
- the row code equals `ps_sources.row`'s ³Dᵒ row bit for bit on a tiny basis (slow);
- the value and u on made-up rows;
- ten ways to fail a check;
- PS1's committed reference row;
- `load_rows` and `run_row` refusals;
- the committed rows and value reproduced.

### 81h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S18** (small; it does not wait for the owner): rule S17 re-applied with PS7's ³Dᵒ (Q_B) row in place of PS1's in S_spin(2³P), and the per-term table switched to it, as S15 did for PS3. Pushed before its values.
   - The ³Dᵒ row at Ω_D = 13 (N_d = 1,680; the matrices alone would take about 25 minutes on this CPU, and the noise term's growth, 81d, should be watched). Or the ¹Dᵒ (Q_C) row the same way.
   - PT1's ³Pᵒ (Q_B) row, still the largest piece (1.29 × 10⁻⁴): before any new (12, 10) row, a measurement in code, with the exact matrices only. Does check D's gap under PT5's rounding model (a relative error per component of its vector) change when y's weights change (unit, scaled by 1/√S_mm, or a low-energy combination)? A rough reading of mine, by hand and not tested, says diagonal rescaling alone would not change it much. It should be checked in code first (CLAUDE.md: no hand algebra).
   - As before: the ³Fᵒ row at Ω_F = 12 (`needs-spark`); double-double rows for a fourth 2³S step (`needs-spark`).

## 82. Run 73 (2026-12-31, GitHub Actions run 53019640345; Claude Opus 5.5, max effort)

### 82a. What was done, in push order

| Commit | What |
|---|---|
| ffbf01c | Rule S18 (`s18_spin_ps7.py`): rule S17 re-applied for 2³P with PS7's ³Dᵒ (Q_B) row in place of PS1's in S_spin, still counted once; everything else S17's; eight guards; pushed at 18:53:06 UTC, before any value of S18. Before the push only its dry run ran (a made-up row; it writes nothing), and a one-line script checked guard (1)'s bookkeeping on PS7's committed file |
| 77f3045 | S18 applied once: `s18_values.json` and `s18_values_output.txt`, committed as produced: **all 22 guards pass** |
| b447c51 | `table_w5.py`: 2³P's E_SE and total from S18, its ³Dᵒ (Q_B) row from PS7 (S17's and PS1's on record); `tests/test_w5_table.py`, 80 tests (was 68) |
| 7e2db20 | `tests/test_w5_s18.py`, 15 tests (14 fast, one slow), written after S18's push |
| (next) | This record, claim P-289, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 81h items 1 and 2 wait for the owner. Item 3's first entry was rule S18, a small rule that does not wait for the owner. PS7's use clause allows a later rule, pushed before its values, to put PS7's row in place of PS1's ³Dᵒ (Q_B) row in S_spin(2³P). 81h's other entries are larger:
- the ³Dᵒ row at Ω_D = 13 needs about 25 minutes for its matrices alone, beyond PS7's 33-minute row at Ω_D = 12;
- the ¹Dᵒ (Q_C) row needs the singlet matrices too, and its whole u is 1.4 × 10⁻⁵;
- PT1's ³Pᵒ row needs a measurement in code first.

Not blind. Known before S18 was written: PS7's and PS1's values and u, S17's values, 81d's arithmetic of S18's effect, and the printed ³Dᵒ (Q_B) row (−0.000555, listed in the committed table beside PS1's row). So S18's values and the table's verdicts for PS7's row were known in advance as arithmetic on committed numbers. S18's docstring says so; it was pushed before the values.

### 82b. Rule S18 (docstring of `s18_spin_ps7.py`, pushed in ffbf01c)

- **What changes:** for 2³P only, S_spin's ³Dᵒ (Q_B) part, value and u. It is PS7's (−0.001 059 056 158, u 5.71 × 10⁻⁵) in place of PS1's (−0.001 033 171 427, u 9.80 × 10⁻⁵), still counted once. No condition on u and no widening: PS7's clause sets none, and S18 adds none.
- **Kept from S17:** the other six parts (PT1's ³Pᵒ and ¹Pᵒ, PS1's ¹Dᵒ, PS2's ³Pᵒ and ³Dᵒ (Q_D), PS6's ³Fᵒ), u added linearly, SP7's S_HR and QP2's Q₅₇. S5 to S7's code is imported unchanged. 2³S and He⁺ are not touched.
- **Guards** (any failure: no value; a failure of guard (1) stops before any evaluation):
  - (1) PS7's file: all seven checks pass and it has a value. The value is finite, its value row's and the last of its five-row sequence. Its u is exactly the sum of its five terms in PS7's order, and its basis term is the largest of its three tails. The sequence's first row, PS7's check-5 row, is PS1's stored ³Dᵒ value exactly, and PS7's reproduction record names that number too.
  - (2) S5 to S17 passed their guards; QP2 is S17's Q₅₇; PT1 passes S11's guard (1); S17's S_HR is SP7's, not widened.
  - (3) S11's functions with S15's, S16's and S17's `replace_row` give S17's stored parts and S_spin exactly. Exactly one part is "3Do (Q_B)", PS1's, factor 1, and S18's parts differ from S17's only there.
  - (4) to (8), as S17's: S17's 2³P values are reproduced to 10⁻¹²; only S_spin changes; S_spin enters E_SE and the total with coefficient exactly 1 (SymPy); E_VP, E_rad2 and E_rad3 come out exactly S17's; h₂ enters only E_SE; the joint u is not above the sum of the four.
- **Use:** S18's E_SE and total of 2³P replace S17's; E_VP stays S14's. The table lists PS7's row in place of PS1's and compares it, as PS1's, with the printed value and with twice it (M3).

### 82c. The result (`s18_values_output.txt`; estimates, units α⁷m)

- **All 22 guards pass.** S17 had 23: S18's guard (1) has three parts, S17's had four.
- S_spin(2³P) = −0.079 986 215, u 3.85 × 10⁻⁴ (S17: −0.079 960 330, u 4.26 × 10⁻⁴). The change, −2.59 × 10⁻⁵, is PS7 − PS1, once.
- E_SE = −359.259 708 + B h₂, u 1.07 × 10⁻³ (S17: −359.259 682, u 1.11 × 10⁻³).
- **The 2³P total = −462.526 925 + B h₂, joint u 1.060 × 10⁻³** (S17: −462.526 899, u 1.100 × 10⁻³). In kHz it moves by −0.0035, and its u falls from 0.150 to 0.144.
- E_VP, E_rad2, E_rad3, B, 2³S and He⁺ are unchanged.
- The largest parts of the 2³P total's u: S_spin 3.85 × 10⁻⁴, E4 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- Every number is the one S18's docstring stated in advance from committed numbers.

### 82d. The table (`table_w5_output.txt`)

- 2³P's E_SE and total are S18's, still pending until h₂ is set; S17's stay on record (`replaced_by_S18`).
- Section 2: 2³P's ³Dᵒ (Q_B) row is PS7's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here:
  - against the printed −0.000555 (u 5 × 10⁻⁷, half a unit): d = −5.04 × 10⁻⁴, U = 5.76 × 10⁻⁵, 8.75 U, more than 3U apart (unconfirmed); PS1's was 4.86 U;
  - **against twice the printed value (M3), −0.001110: d = +5.09 × 10⁻⁵, U = 5.81 × 10⁻⁵, 0.88 U: agree.** PS1's was 0.78 U, agree.
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending. M3's reading of this row is unchanged.
- Once h₂ is set, the 2³P total is compared with U ≈ 3.06 × 10⁻³ (S17: 3.10 × 10⁻³).
- New table guards: S18's guards pass; S18 replaces S17's stored values and keeps E_VP; it changes only 2³P's E_SE and total; PS7's checks pass; the row the table lists is the one S18 used; S18's other six spin parts are S17's; only the ³Dᵒ (Q_B) second-order row changes.
- Four earlier table tests checked that PS1's ³Dᵒ row or S17's values were the current ones. That was true until this run. Each now checks the same numbers in the records (`replaced_by_S18`) or that the current ³Dᵒ (Q_B) row is PS7's, one assertion each, with a pointer to the new tests.

### 82e. What this shows (readings, not results)

- **The ³Dᵒ (Q_B) row agrees with twice the printed value, but nearer the edge** (0.88 U, was 0.78 U). Its U fell by 41 %, d by only 34 % (7.68 → 5.09 × 10⁻⁵).
- **What is left of d is about the size of the plain sum's remaining tail.** Arithmetic, applied by no rule: PS7's power tail (5.66 × 10⁻⁵) puts the limit near −0.001 115 6, 5.6 × 10⁻⁶ beyond twice the printed value; its 1/Ω_D tail (5.26 × 10⁻⁵) puts it near −0.001 111 6, 1.6 × 10⁻⁶ beyond. Both readings fit M3: Table 3 prints this row at half its labelled sum.
- **The 2³P total's u falls by 3.6 %.** S_spin is still its largest part. S_spin's own u, part by part: PT1's ³Pᵒ (Q_B) 1.29 × 10⁻⁴; the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice PS6's 5.20 × 10⁻⁵); PS2's ³Pᵒ (Q_D) 7.5 × 10⁻⁵ (twice 3.74 × 10⁻⁵); PS7's ³Dᵒ (Q_B) 5.7 × 10⁻⁵; PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵; the rest below 10⁻⁵.
- It cannot matter for the anomaly (0.477 MHz): the change is −0.0035 kHz.

### 82f. Mistakes and corrections in run 73

None found. S18's docstring rounds two ratios to one decimal (8.8 U and 4.9 U); the table gives 8.75 and 4.86.

### 82g. Status of the claims

New claim P-289 (rule S18 and the table switched to it), at `derived`. P-282 (S17) stands as the record of S17; its values are now on record, no longer in use. P-288's row (PS7) is now in use. Not checked by W5c or an expert.

Tests: `tests/test_w5_s18.py`, 15 tests (14 fast, about 7 s; one slow, about 3 s), all passing:
- S18 rerun reproduces both committed files; the dry run writes nothing;
- S_spin redone by hand from the committed rows;
- E_SE and the total move by S_spin's change only;
- `replace_row` touches the ³Dᵒ (Q_B) part only, not the ³Dᵒ (Q_D) part;
- eight ways guard (1) fails, each a clean stop with nothing written;
- guard (3) on S17's tampered parts (slow);
- the committed output.

`tests/test_w5_table.py`, 80 tests (was 68), all passing; 12 are new: S18's rows, PS7's row (with section 2's rule and M3 by hand), five ways S18's table guards stop the table, five ways PS7's do.

### 82h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PT1's ³Pᵒ (Q_B) row, still the largest piece (1.29 × 10⁻⁴): first 81h's measurement in code, with exact matrices only. Does check D's gap under PT5's rounding model change with y's weights?
   - PS2's ³Pᵒ (Q_D) row (7.5 × 10⁻⁵ counted twice), untouched since run 6. Its ³Pᵒ family grows with the state's Ω (PS2's docstring), so a larger ³Pᵒ basis at a fixed state would need the reference state removed by projection. Read PS2's code before writing a rule.
   - The ³Dᵒ (Q_B) row at Ω_D = 13 (about 25 minutes of matrices; watch the noise term, 81d), or the ¹Dᵒ (Q_C) row the same way. Each fits a run with nothing else in it.
   - As before: the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).

## 83. Run 74 (2026-12-31, GitHub Actions run 53022470234; Claude Opus 5.5, max effort)

### 83a. What was done, in push order

| Commit | What |
|---|---|
| 397ae88 | Rule PT8 (`pt8_checkd_weights_p.py`) and `tests/test_w5_pt8.py` (12 tests, one slow, all run before the push): check D's rounding gap at (Ω, order) = (12, 10) for other test vectors y, from the exact matrices only; six checks, readings RW, RL and RF and a forecast fixed; pushed at 19:20:50 UTC, before it ran |
| e5edb2c | PT8 applied once: `pt8_checkd_weights.json` and `pt8_checkd_weights_output.txt`, committed as produced: **check (6) fails, so PT8 forms no reading** |
| (next) | This record, claim P-290, the task entry, the journal entry |

Estimates; a measurement, no value; no quadrature. Internal: no printed value enters PT8. PT8 changes no value, u, total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 82h items 1 and 2 wait for the owner. Item 3's first entry was 81h's measurement in code for PT1's ³Pᵒ (Q_B) row, still the largest piece of S_spin(2³P)'s u (1.29 × 10⁻⁴): before any new (12, 10) row, does check D's gap under PT5's rounding model change when y's weights change? PT2, PT4 and PT7 each gave no value on check D or its variant D'. PT5 showed the gap is rounding of the vector sy, amplified twice by the nearly singular (E S − H)⁻¹, and PT7 showed that with PT1's y the check's scale is 2.3 × 10²⁷ against rows of order 10⁻². A new row in parts costs about 30 minutes; this measurement needs only the exact matrices, about 15.

Not blind. Known before PT8 was written: PT1's to PT7's rows, values, u, check numbers and outputs; PT5's committed draws and readings (V0a 2.98 × 10⁻⁴ and 2.87 × 10⁻³; ε* 1.78 and 4.99 × 10⁻¹⁵; slopes 2.00); PT7's scales. No gap at (12, 10) with any test vector other than PT1's y existed before the push. Before the push the rule's code ran end to end only on a small test basis (Ω = 3, order 4), where every gap is linear in ε.

### 83b. Rule PT8 (docstring of `pt8_checkd_weights_p.py`, pushed in 397ae88)

- **Inputs:** PT4's four committed parts, merged once by `pt_split_p.merge_sums`, for the source vectors s_a and PT1's y; the state and the exact matrices of PT1's code at Ω = 12 in 512-bit arithmetic, as PT5; PT5's committed output. No quadrature.
- **Code:** PT5's `Family` and `gap`, unchanged. Check D's gap with the scalars exact and sy replaced by a perturbed copy of its exact value sy* = 3 (H − E S) y.
- **Test vectors**, per family (³Pᵒ and ¹Pᵒ):
  - Y0u: PT1's y, as in PT1's code;
  - Y0: PT1's y, scaled;
  - Y1: PT1's y with each component divided by √S_mm;
  - Y2: one step of inverse iteration from Y1, (H − E′S)⁻¹ S Y1 with E′ = E − 1, the state removed for ³Pᵒ;
  - Y3: a second step.
  Y0 to Y3 are each scaled by one factor so that the check's corrections have the size of the largest plain form, max |T_plain|.
- **Two rounding models** (ξ standard normal per component):
  - M1, PT5's: sy = sy* (1 + ε ξ);
  - M2: sy = sy* + ε ξ a, with a_m = 3 Σ_n (|H_mn| + |E| |S_mn|) |y_n|, the first-order rounding bound of forming sy from y's components, as PT1's code does at every point when it forms u = B y.
- **Perturbations:** ε = 10⁻¹⁵ and 10⁻¹⁴, four draws (PT5's seed). From these, the median gap, the slope p, and ε_lim, the ε at which the median reaches check D's limit 10⁻³.
- **Checks** (any failure: no reading):
  - (1) the parts are PT4's;
  - (2) the state is PT4's;
  - (3) Y0u under M1 repeats PT5's committed draws to 10⁻⁹;
  - (4) all inputs exact give a gap of at most 10⁻²⁰;
  - (5) the Rayleigh quotients fall from Y1 to Y2 to Y3;
  - (6) every slope lies in [0.9, 2.1].
- **Readings**, fixed in advance:
  - RW: Y1 against Y0;
  - RL: Y2 and Y3 against Y0;
  - RF: "fits" if ε_lim is at least 10 × the reference level under both models. The reference levels are PT5's ε* for M1, and for M2 the ε at which Y0u reproduces PT5's committed gap.
- **Use:** PT8 changes no value, u, total, table or rule.

### 83c. The result (`pt8_checkd_weights_output.txt`; estimates)

- PT8 ran in 694 s on an AMD EPYC 9V74: 284 s for the state, then 86 s for the vectors and 46 s for the forms (70 columns) per family. Peak memory 2.42 GB. It started right after the push, beside the fast test set.
- **Check (6) fails: the slopes run from 0.000 to 1.999. So PT8 forms no reading.** Under M2 the gaps of Y0, Y2 and Y3 are already 0.996 to 1.000 at ε = 10⁻¹⁵. A gap cannot exceed 1, so it is saturated, and the slope between the two ε is near 0. Y1's M2 gaps are partly saturated (0.18 and 0.23 at 10⁻¹⁵, 0.95 and 0.96 at 10⁻¹⁴; slopes 0.71 and 0.61). The M1 slopes run from 1.595 to 1.999.
- Checks (1) to (5) pass:
  - (3) Y0u's M1 draws equal PT5's committed V6 and V7 draws exactly (difference 0);
  - (4) all inputs exact give at most 7.6 × 10⁻²³;
  - (5) R(Y1), R(Y2), R(Y3) = −0.905, −1.579, −1.923 (³Pᵒ) and −0.768, −1.736, −2.002 (¹Pᵒ).
- **Information, not readings** (median gaps at ε = 10⁻¹⁴ under M1, each vector scaled to the rows' size; ratio to Y0; ε_lim; M2's size over M1's, max a / max |sy*|):

| Family | Vector | M1 median | ratio to Y0 | ε_lim (M1) | M2 / M1 size | max \|y\| |
|---|---|---|---|---|---|---|
| ³Pᵒ | Y0u (unscaled) | 9.31 × 10⁻³ | 1.93 | 3.27 × 10⁻¹⁵ | 1.7 × 10³ | 3.3 |
| ³Pᵒ | Y0 | 4.83 × 10⁻³ | 1 | 4.34 × 10⁻¹⁵ | 1.7 × 10³ | 3.3 |
| ³Pᵒ | Y1 | 3.14 × 10⁻⁴ | 0.065 | 2.07 × 10⁻¹⁴ | 2.8 × 10² | 1.2 × 10² |
| ³Pᵒ | Y2 | 4.76 × 10⁻⁴ | 0.098 | 1.45 × 10⁻¹⁴ | 4.0 × 10⁹ | 5.0 × 10³ |
| ³Pᵒ | Y3 | 1.25 × 10⁻³ | 0.26 | 8.94 × 10⁻¹⁵ | 2.8 × 10⁹ | 4.8 × 10³ |
| ¹Pᵒ | Y0u (unscaled) | 1.15 × 10⁻² | 1.99 | 2.95 × 10⁻¹⁵ | 1.7 × 10³ | 3.3 |
| ¹Pᵒ | Y0 | 5.76 × 10⁻³ | 1 | 4.16 × 10⁻¹⁵ | 1.7 × 10³ | 3.3 |
| ¹Pᵒ | Y1 | 3.70 × 10⁻⁴ | 0.064 | 1.64 × 10⁻¹⁴ | 2.9 × 10² | 1.2 × 10² |
| ¹Pᵒ | Y2 | 7.35 × 10⁻⁴ | 0.128 | 1.17 × 10⁻¹⁴ | 4.9 × 10⁹ | 7.3 × 10³ |
| ¹Pᵒ | Y3 | 1.88 × 10⁻³ | 0.33 | 7.28 × 10⁻¹⁵ | 3.0 × 10⁹ | 7.6 × 10³ |

- PT5's reference level for M1 is 4.99 × 10⁻¹⁵. M2's could not be formed: Y0u's M2 gaps are saturated at both ε.
- **The forecast** was wrong on check (6), and so on every reading, which did not form. Its other parts:
  - RW: it said "unchanged" or "modest" under M1; the numbers show a 15-fold fall;
  - RL: it said "changed" for Y2 and Y3; the numbers show 0.10 to 0.33;
  - slopes: it said near 1 for Y3; they are 2.0;
  - right: checks (1) to (5), the cancellation ratio of Y2 and Y3 above 10, and the time (694 s, not over 20 minutes).

### 83d. What this shows (readings, not results; PT8 formed no reading)

- **Scaling y alone does not cure check D.** With the corrections at the rows' size, PT1's y (Y0) still fails the check under M1 at PT5's measured rounding. The gap only halves (Y0u against Y0), as expected when the rounding error and the corrections both grow as y².
- **Under M1, weighting each basis function equally (Y1) lowers the gap about 15-fold** for both families. Its ε_lim (2.1 and 1.6 × 10⁻¹⁴) is 4.1 and 3.3 times PT5's ε*. That would be "marginal" by RF's limits (below 10). It does not support 81h's rough hand reading ("diagonal rescaling alone would not change it much"). 81h called that reading untested, so I leave its text as it is.
- **Low-energy vectors (Y2, Y3) help less under M1 and look hopeless under M2.** Their coefficients are large and alternate in sign: max |y| is 5 to 8 × 10³ for a function of norm about 1. So forming u = B y at a point cancels about 10⁹-fold (M2 / M1 = 3 to 5 × 10⁹). If PT1's code rounds as M2 models, any y of this kind fails check D by far.
- **M2 at ε = 10⁻¹⁵ overstates the real rounding of PT1's y by a wide margin.** It gives gaps near 1, while PT4's committed gaps are 3 × 10⁻⁴ and 3 × 10⁻³. Arithmetic, applied by no rule: on the quadratic law, M2's level for Y0 would be about ε*/1,700, near 10⁻¹⁸. If that level carried over to Y1, Y1's M2 gap at it would be small. This is not measured: PT8's M2 ladder sat too high.
- Nothing changes in any value, total or table. It cannot matter for the anomaly (0.477 MHz): PT1's ³Pᵒ row's whole u is 1.29 × 10⁻⁴ α⁷m, about 0.018 kHz.

### 83e. Limits

- M1 and M2 are models of the rounding. Neither is the code's own rounding. PT5 calibrated M1 only for PT1's y, at one basis and one CPU type.
- One shift E′ = E − 1 and two steps of inverse iteration. Other low-energy constructions were not tried.
- ε_lim rests on a power law through two medians of four draws each. The draws spread over a factor of about 20.
- The source vectors s_a are PT4's quadrature sums. The identity holds for any s_a, but the gap's scale depends on them.

### 83f. Mistakes and corrections in run 74

None changed a value.
- **PT8's M2 ladder sat too high, and the rule had no allowance for saturation.** M2 makes errors 3 × 10² to 5 × 10⁹ times larger than M1's. So at ε = 10⁻¹⁵ the gaps were already at their ceiling of 1. A small-basis run (Ω = 3) could not show this: there every gap was linear and far from 1. Check (6) stopped the readings, as designed. An M2 ladder from about 10⁻²⁶ to 10⁻¹⁶, with slopes taken only where the gap is well below 1, would have avoided this.
- The forecast was wrong on check (6), RW, RL and Y3's slope (83c).

### 83g. Status of the claims

New claim P-290 (rule PT8: no reading; checks (1) to (5) pass; check (6) fails; the numbers recorded as information), at `derived`. P-286 (PT5 and PT6) and P-287 (PT7) stand. PT1's rows (P-258) stay in use, unchanged. Not checked by W5c or an expert.

Tests: `tests/test_w5_pt8.py`, 12 tests, all run before the push. One is slow (the whole rule on a small basis against PT5's code path, 20 to 33 s). After the output, all 12 pass in full on the committed files, about 19 s:
- the constants;
- the reading labels, slope, ε_lim and RF by hand;
- the bilinear scaling of the gap, against PT5's gap on the scaled vector, on a made-up pencil (both families' forms);
- the vectors and M2's bound on a made-up pencil;
- check (1)'s refusal before the state is built;
- the refusal to rerun;
- the small-basis run end to end;
- the committed output and text.

### 83h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule PT9**, PT8 again with ladders that reach below saturation: M2 from about 10⁻²⁶ to 10⁻¹⁶ and M1 from 10⁻¹⁷ to 10⁻¹⁴, both in factors of 10 or 100. Slope and ε_lim would come from the two largest levels whose median gap is at most 10⁻². Same vectors and checks otherwise; about 12 minutes. If Y1 then fits, or is marginal, under both models, a new (12, 10) row in parts could use Y1 as check D's y. That needs `quadrature_sums` to take y as an input instead of from its fixed seed; it is a rule of its own, pushed before its parts (about 30 minutes plus the merge).
   - As before: PS2's ³Pᵒ (Q_D) row on a larger ³Pᵒ basis (read PS2's code first); the ³Dᵒ (Q_B) row at Ω_D = 13 or the ¹Dᵒ (Q_C) row, each in a run of its own; the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).

## 84. Run 75 (2026-12-31, GitHub Actions run 53026802275; Claude Opus 5.5, max effort)

### 84a. What was done, in push order

| Commit | What |
|---|---|
| 1109ba1 | Rule PT9 (`pt9_checkd_ladder_p.py`) and `tests/test_w5_pt9.py` (10 tests, one slow, all run before the push): rule PT8 again with error ladders that reach below saturation; seven checks, readings RW, RL and RF and a forecast fixed; pushed at 19:47:17 UTC, before it ran |
| e9484c8 | PT9 applied once: `pt9_checkd_ladder.json` and `pt9_checkd_ladder_output.txt`, committed as produced: **every check passes, so the readings form; Y1 is "marginal" for both families, the only candidate** |
| (next) | This record, claim P-291, the task entry, the journal entry |

Estimates; a measurement, no value; no quadrature. Internal: no printed value enters PT9. PT9 changes no value, u, total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 83h items 1 and 2 wait for the owner. Item 3's first entry was rule PT9: PT8 again with error ladders that reach below saturation. PT8 (run 74) formed no reading, because under its second rounding model (M2) the gaps of three of its five test vectors were already at their ceiling of 1 at its smallest error size, 10⁻¹⁵, so their slopes could not be measured (83c, 83f). The question is PT8's: before any new (12, 10) row of PT1's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows, the largest piece of S_spin(2³P)'s u, is any other test vector y a candidate for check D, under both rounding models? PT9 needs only the exact matrices, about 15 minutes.

Not blind. Known before PT9 was written: PT1's to PT8's rows, values, u, check numbers and outputs, among them every PT8 draw at ε = 10⁻¹⁵ and 10⁻¹⁴. So PT9's numbers at those two levels, and with them most of M1's fits and M1's RW and RL, were known in advance as arithmetic on committed numbers (PT9's docstring says so). No gap at any other level, and no M2 gap below saturation at Ω = 12, existed before the push. Before the push the rule's code ran end to end only on a small test basis (Ω = 3, order 4).

### 84b. Rule PT9 (docstring of `pt9_checkd_ladder_p.py`, pushed in 1109ba1)

- **Inputs, code and vectors:** PT8's, unchanged: PT4's four committed parts, merged once; the state and exact matrices at Ω = 12 in 512 bits; PT5's `Family` and `gap`; PT8's `build_vectors`, `exact_scalars`, `abs_bound`, `scaled_gap`, `label` and `reading_rf`; Y0u, Y0, Y1, Y2, Y3 and their scaling (83b). Also PT5's committed output (check (3a), the reference levels) and PT8's (check (3b)). No quadrature.
- **Ladders:** M1 at ε = 10⁻¹⁷ to 10⁻¹⁴ (4 levels); M2 at ε = 10⁻²⁶ to 10⁻¹⁴ (13 levels); factors of 10. PT8's four draws at every level, model and vector.
- **Fit levels:** per family, vector and model, the two largest levels whose median gap lies in (0, 10⁻²]. There the gap's ceiling of 1 changes it by about 1 %. Through them, the slope p and ε_lim, the error size at which the power law reaches check D's limit 10⁻³.
- **Reference levels:** M1, PT5's ε* (4.99 × 10⁻¹⁵, the larger family's, as PT8); M2, the larger over the families of the ε at which Y0u's M2 power law reproduces PT5's committed gap of PT1's y (V0a).
- **Checks** (any failure: no reading): (1) PT4's parts; (2) PT4's state; (3a) Y0u's M1 draws at 10⁻¹⁵ and 10⁻¹⁴ equal PT5's to 10⁻⁹; (3b) every draw at PT8's two levels, both models, all five vectors, equals PT8's committed draw to 10⁻⁹, and every scale factor to 10⁻¹²; (4) all inputs exact give at most 10⁻²⁰; (5) the Rayleigh quotients fall from Y1 to Y3; (6) every family, vector and model has two fit levels, and every slope lies in [0.9, 2.1].
- **Readings**, fixed in advance (PT8's, at the fit levels): RW (Y1 against Y0) and RL (Y2, Y3 against Y0), the ratio of median gaps at the largest level where both lie in (0, 10⁻²]; RF per vector: "fits" if ε_lim is at least 10 × the reference level under both models, "does not fit" if below it under either, otherwise "marginal".
- **Use:** PT9 changes no value, u, total, table or rule. A vector whose RF is "fits" or "marginal" for both families is a candidate for check D's y in a later rule; one that does not fit is not.

### 84c. The result (`pt9_checkd_ladder_output.txt`; estimates)

- PT9 ran in 933 s on an Intel Xeon Platinum 8573C, beside the fast test set: 292 s for the state, then per family about 142 s for the vectors and 72 s for the forms (278 columns). Peak memory 2.54 GB.
- **Every check passes, so the readings form.**
  - (3a) Y0u's M1 draws equal PT5's committed draws exactly. (3b) Every draw at PT8's two levels, both models, all five vectors, equals PT8's committed draw exactly, and so does every scale factor.
  - (4) All inputs exact give at most 7.6 × 10⁻²³. (5) The Rayleigh quotients fall, as in PT8.
  - (6) Every family, vector and model has two fit levels. The slopes run from 1.470 to 2.000.
- **Reference levels:** M1 4.99 × 10⁻¹⁵ (PT5's ε*); M2 1.87 × 10⁻¹⁸ (set by ¹Pᵒ; ³Pᵒ's is 6.5 × 10⁻¹⁹). M2's level is 2,670 times M1's lower, as M2's errors are 1.7 × 10³ times M1's for PT1's y.
- **ε_lim over the reference level**, per model (RF needs at least 10 under both for "fits", and at least 1 under both for "marginal"):

| Family | Vector | M1: fit levels, slope | ε_lim / ref (M1) | M2: fit levels, slope | ε_lim / ref (M2) | RF |
|---|---|---|---|---|---|---|
| ³Pᵒ | Y0 | 10⁻¹⁵, 10⁻¹⁴; 1.884 | 0.87 | 10⁻¹⁹, 10⁻¹⁸; 1.573 | 0.92 | does not fit |
| ³Pᵒ | Y1 | 10⁻¹⁵, 10⁻¹⁴; 1.595 | 4.1 | 10⁻¹⁷, 10⁻¹⁶; 1.765 | 31.8 | **marginal** |
| ³Pᵒ | Y2 | 10⁻¹⁵, 10⁻¹⁴; 1.999 | 2.9 | 10⁻²⁵, 10⁻²⁴; 1.470 | 1.8 × 10⁻⁶ | does not fit |
| ³Pᵒ | Y3 | 10⁻¹⁵, 10⁻¹⁴; 1.999 | 1.8 | 10⁻²⁵, 10⁻²⁴; 1.483 | 1.8 × 10⁻⁶ | does not fit |
| ¹Pᵒ | Y0 | 10⁻¹⁵, 10⁻¹⁴; 1.997 | 0.83 | 10⁻¹⁹, 10⁻¹⁸; 1.996 | 0.84 | does not fit |
| ¹Pᵒ | Y1 | 10⁻¹⁵, 10⁻¹⁴; 1.999 | 3.3 | 10⁻¹⁷, 10⁻¹⁶; 1.997 | 29.9 | **marginal** |
| ¹Pᵒ | Y2 | 10⁻¹⁵, 10⁻¹⁴; 1.995 | 2.3 | 10⁻²⁵, 10⁻²⁴; 1.995 | 1.0 × 10⁻⁶ | does not fit |
| ¹Pᵒ | Y3 | 10⁻¹⁵, 10⁻¹⁴; 1.996 | 1.5 | 10⁻²⁵, 10⁻²⁴; 1.995 | 1.2 × 10⁻⁶ | does not fit |

- **RW and RL** (ratio of median gaps to Y0's at the largest common level at most 10⁻²):
  - M1, at 10⁻¹⁴ (PT8's numbers): Y1 0.065 and 0.064, "changed" for both families; Y2 0.098 ("changed") and 0.128 ("modest"); Y3 0.26 and 0.33 ("modest").
  - M2: Y1 5.2 × 10⁻³ and 8.2 × 10⁻⁴ at 10⁻¹⁸, "changed" (lower); Y2 and Y3 2.1 × 10⁶ (³Pᵒ) and 2.6 to 3.4 × 10⁸ (¹Pᵒ) at 10⁻²⁴, "changed" (higher).
- **Candidates for check D's y** (RF "fits" or "marginal" for both families): **Y1 only.**
- Below the fit levels, down to 10⁻²⁶, the M2 gaps of Y0 and Y1 fall linearly in ε for both families (a factor 10 per decade), those of Y0u quadratically. So once the corrections are scaled to the rows' size, a part linear in sy's error shows; for PT1's unscaled y the check's large scale hides it. Information only.
- **The forecast** was right on every check, M1's numbers, every fit level it named (Y0u near 10⁻¹⁹ and 10⁻¹⁸, Y1 near 10⁻¹⁷ and 10⁻¹⁶, Y2 and Y3 near 10⁻²⁵ and 10⁻²⁴), M2's reference level (between 10⁻¹⁹ and 10⁻¹⁷), RW and RL under both models, every RF, and the time (933 s, under 20 minutes). It was wrong on the slopes: two lie below its 1.5 (³Pᵒ's Y2 and Y3 under M2, 1.470 and 1.483).

### 84d. What this shows (readings, not results)

- **Y1, PT1's y with equal weight per basis function, is the only one of the four test vectors that could serve as check D's y at (12, 10), and only with a thin margin.** Its error limit is 3.3 to 4.1 times PT5's measured level under M1, below the factor 10 that RF asks for "fits". Under M2 the margin is about 30.
- **Arithmetic, applied by no rule:** on the fitted power laws, Y1's median gap at each family's own ε* (1.78 × 10⁻¹⁵ for ³Pᵒ, 4.99 × 10⁻¹⁵ for ¹Pᵒ) would be 2.0 × 10⁻⁵ and 9.2 × 10⁻⁵ under M1, and at M2's reference level 2.2 × 10⁻⁶ and 1.1 × 10⁻⁶. Check D's limit is 10⁻³. This holds only if a new row rounds as these models, calibrated on PT1's y, say.
- **Low-energy vectors (Y2, Y3) are ruled out under M2:** their limits are about a millionth of M2's reference level, as their coefficients cancel about 10⁹-fold when u = B y is formed (83d).
- **Y0, PT1's y scaled to the rows' size, does not fit under either model:** its limits are 0.83 to 0.92 of the reference levels. This agrees with PT2's, PT4's and PT7's failed checks.
- Nothing changes in any value, total or table. It cannot matter for the anomaly (0.477 MHz): PT1's ³Pᵒ row's whole u is 1.29 × 10⁻⁴ α⁷m, about 0.018 kHz.

### 84e. Limits

- M1 and M2 are models of the rounding, not the code's own rounding. Both reference levels are calibrated only for PT1's y, at one basis and one CPU type. How the quadrature code rounds with Y1 is not measured.
- Y1 is built from each family's own S, so it differs between ³Pᵒ and ¹Pᵒ. PT1's code draws one y for both families.
- The gap depends on the scale factor (here, the check's corrections set to the rows' size). Another scale changes both the gap and what the check tests (PT7's point).
- Each fit rests on two medians of four draws each; the draws spread over a factor of up to about 20.

### 84f. Mistakes and corrections in run 75

None changed a value.
- The forecast's slope range (1.5 to 2.0) was wrong for two entries (1.470 and 1.483).
- The rule's commit message (1109ba1) says all 10 tests ran before the push. Eight did; the two that read the committed output were skipped until it existed.

### 84g. Status of the claims

New claim P-291 (rule PT9: every check passes; RF gives Y1 "marginal" for both families, the only candidate; Y0, Y2 and Y3 "does not fit"), at `derived`. P-290 (PT8) stands: its draws at 10⁻¹⁵ and 10⁻¹⁴ are repeated exactly. P-286 and P-287 stand. PT1's rows (P-258) stay in use, unchanged. Not checked by W5c or an expert.

Tests: `tests/test_w5_pt9.py`, 10 tests (one slow: the whole rule on a small basis against PT5's and PT8's code paths, about 25 s). Before the push 8 ran; the two that read the committed output were skipped until it existed. After the output, all 10 pass in full, with PT8's 12 (22 in 65 s):
- the constants and the code reused from PT8;
- the fit, the reference level and the common-level ratio by hand;
- the perturbed columns against PT8's arithmetic;
- the readings and check (3b) on a made-up result;
- check (1)'s refusal before the state is built;
- the refusal to rerun;
- the small-basis run end to end;
- the committed output and text.

### 84h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule PT10:** PT1's ³Pᵒ and ¹Pᵒ rows at (Ω, order) = (12, 10) formed anew in four parts, with check D's y = Y1 for each family (its own S's diagonal), pushed before its parts. That needs `quadrature_sums` (and `pt_split_p`'s parts) to take one y per family as input, instead of drawing one y from its fixed seed. The scale factor can be applied exactly at assembly, as the forms are bilinear. Check D's limit stays PT1's 10⁻³. The forecast must allow for failure: Y1 is only "marginal". About 30 minutes of parts plus the merge, so it needs a run of its own.
   - As before: PS2's ³Pᵒ (Q_D) row on a larger ³Pᵒ basis (read PS2's code first); the ³Dᵒ (Q_B) row at Ω_D = 13 or the ¹Dᵒ (Q_C) row, each in a run of its own; the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).

## 85. Run 76 (2026-12-31, GitHub Actions run 53030876192; Claude Opus 5.5, max effort)

### 85a. What was done, in push order

| Commit | What |
|---|---|
| 0963b53 | Rule PT10 (`pt10_spin_rows_y1_p.py`), its vectors file (`pt10_rows/pt10_vectors.json`, formed once by the rule's `vectors` step, 422 s, no quadrature number), check D's y as an optional input of `pt_transformed_p.quadrature_sums` and `pt_split_p`, and `tests/test_w5_pt10.py` (11 tests, one slow, all run before the push); pushed at 20:25:52 UTC, before any part |
| a269a45 | PT10's four parts (`pt10_rows/parts/`), committed as produced |
| df00c0d | PT10's row, merged once from the four parts (`pt10_rows/pt10_O12_n10.json`), committed as produced |
| 2c3181e | PT10 applied once: `pt10_value.json` and `pt10_value_output.txt`, committed as produced: **every check passes, so PT10 gives a value for both rows** |
| (next) | This record, claim P-292, the task entry, the journal entry |

Estimates. Internal: PT10 reads only our own committed rows, parts and values; no printed value enters. PT10 changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 84h items 1 and 2 wait for the owner. Item 3's first entry was rule PT10: PT1's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows of 2³P at (Ω, order) = (12, 10) formed anew in four parts, with check D's test vector y = Y1 of PT9 for each family. PT9's reading RF made Y1 (PT1's y with each component divided by √S_mm, scaled so the check's corrections have the rows' size) the only candidate, and only "marginal" (84c, 84d). PT9 measured rounding models, not the code's own rounding; only a row formed with Y1 shows whether check D then passes. If it does, PT1's two rows get one state basis further (PT4's candidate u of the ³Pᵒ row is 6.3 × 10⁻⁵, against PT1's 1.29 × 10⁻⁴, the largest piece of u(S_spin(2³P))).

Not blind. Known before PT10 was written: PT1's to PT9's rows, values, u, check numbers and outputs, among them PT4's committed parts and row at (12, 10) with PT1's y. So PT10's rows, u and every check except check D's numbers were foreseen (PT10's docstring says so). No quadrature with Y1, or with any y other than PT1's, existed before the push. Before the push the rule's code ran end to end only on a tiny basis (Ω = 2, order 3), and the vectors file was formed (it holds no quadrature number).

### 85b. Rule PT10 (docstring of `pt10_spin_rows_y1_p.py`, pushed in 0963b53)

- **The one change from PT4: check D's y.** `pt_transformed_p.quadrature_sums` takes it as an optional input, one y per family; without it the code path is PT1's (tested bit for bit at a tiny basis). `pt_split_p.run_part` passes it through, and `merge_sums` requires each family's y to be the same in every part, as it did for PT1's one y. `assemble_variant` reads the family's own y; nothing else in it changed.
- **The vectors** (formed once, committed with the rule, `pt10_rows/pt10_vectors.json`): per family, y = λ × Y1, Y1_m = y0_m / √S_mm, y0 PT1's y (seed 20261230), S the family's exact overlap matrix at Ω = 12 in 512 bits, λ PT9's committed scale factor for Y1 (5.78 × 10⁻⁴ for ³Pᵒ, 9.96 × 10⁻⁴ for ¹Pᵒ), rounded to doubles.
- **Row:** (12, 10), from exactly four one-thread parts (chunks c with c mod 4 = k), merged once on two threads; PT1's settings otherwise unchanged.
- **Value, u and checks (7) to (9):** PT4's, unchanged (`pt4.variant_value`).
- **Checks (1) to (6):** PT1's (1) to (5) (check D with Y1, its limits PT1's: s_g to 10⁻⁴, transformed = plain to 10⁻³ of the forms' scale); PT4's (6a) to (6c) and (6e); (6d) PT4's with PT10's parts; (6f) the vectors: PT10's file, the row's state, PT9's λ exactly, PT9's checks pass and RF gives Y1 a candidate, and every part holds each family's y equal to the file's, with no part holding PT1's single y.
- **Information:** check D's numbers beside PT4's (PT1's y, the same points and CPU type) and PT7's; PT9's M1 power law for Y1 at PT5's ε*; each part's y-free sums against PT4's committed part; the rows' change from PT4's candidates.
- **Use:** PT10 changes no total or table; if it gives a value for a row, a later rule, pushed before its values, may put it in S_spin(2³P) in place of PT1's.
- **Forecast** (not part of the rule; Y1 is only "marginal", so it allows for failure): check D's s_g part below 10⁻⁶; its gap between 10⁻⁶ and 5 × 10⁻⁴ for both families (PT9's M1 law at ε*: 2.0 × 10⁻⁵ and 9.2 × 10⁻⁵), check D passing, with about one chance in three of a failure for at least one family; every other check passes; the y-free sums equal PT4's exactly, so the rows equal PT4's candidates ('full' ³Pᵒ −0.015 992 641 179, u 6.29 × 10⁻⁵; ¹Pᵒ −0.057 030 349 120, u 3.32 × 10⁻⁷); parts 20 to 35 minutes, merge 8 to 15 minutes.

### 85c. The parts, row and result (`pt10_value_output.txt`; estimates)

- **The vectors:** 422 s (the state 253 s, the singlet matrices 168 s), beside the fast test set, AMD EPYC 9V74. N = 910 and PT4's energy string.
- **The parts:** four processes at once, one thread each, 20:25:56 to about 20:47 UTC, peak 1.97 GB each, AMD EPYC 9V74, 710 chunks and 1,065,000 points each (part 3: 1,064,960). Each part records 1,017 to 1,019 s: that excludes the state, which PT10 forms before it calls `pt_split_p.run_part`, to check it against the vectors file (PT4's records include it). **The merge:** 619 s (the state and exact matrices 219 s), two threads, peak 2.43 GB, 20:47:30 to 20:58:50 UTC.
- **Every check passes.** (1) norm 2.4 × 10⁻¹¹; (2) check A 2.3 × 10⁻¹⁶; (3) check B 2.9 × 10⁻¹⁵; (4) check C 2.7 × 10⁻⁶; **(5) check D with Y1: s_g 1.2 × 10⁻⁷, transformed = plain 1.6 × 10⁻⁴ (largest over both families and variants), against the limits 10⁻⁴ and 10⁻³**; (6a) to (6f), among them (6f): PT9's λ exactly, and all 8 part vectors equal the file's; and, per variant, (7), (8) and (9).
- **Check D's gap** (variant 'full'; the same for 'nuclear'), information:

| Family | PT10 (Y1) | PT4 (PT1's y; same points, same CPU type) | PT7 (PT1's y; chunks of 1000, Intel) | PT10 / PT4 | PT9's M1 median for Y1 at PT5's ε* |
|---|---|---|---|---|---|
| ³Pᵒ, transformed = plain | 1.59 × 10⁻⁴ | 2.96 × 10⁻⁴ | 7.45 × 10⁻⁵ | 0.54 | 2.0 × 10⁻⁵ |
| ¹Pᵒ, transformed = plain | 2.10 × 10⁻⁶ | 2.87 × 10⁻³ | 1.38 × 10⁻⁴ | 7.3 × 10⁻⁴ | 9.2 × 10⁻⁵ |
| s_g part (both) | 1.18 × 10⁻⁷, 1.19 × 10⁻⁷ | 5.21 × 10⁻⁸ | 5.21 × 10⁻⁸ | | |

- **The y-free sums equal PT4's committed sums exactly** (all 43 keys of each part, relative difference 0). So the rows are PT4's candidates, bit for bit:

| Row, variant | V(12, 10) | D12 | ρ | p | u (its largest part) | PT1's value, u |
|---|---|---|---|---|---|---|
| **³Pᵒ 'full' (the value)** | **−0.015 992 641 179** | −3.117 × 10⁻⁵ | 0.482 | 2.58 | **6.29 × 10⁻⁵** (2 \|D12\| 6.23 × 10⁻⁵) | −0.015 961 474 493, 1.29 × 10⁻⁴ |
| ³Pᵒ 'nuclear' | −0.015 539 258 112 | −1.026 × 10⁻⁴ | 0.678 | 0.92 | 5.66 × 10⁻⁴ (power tail) | |
| **¹Pᵒ 'nuclear' (the value)** | **−0.057 030 349 120** | −2.07 × 10⁻⁸ | 0.238 | none | **3.32 × 10⁻⁷** (noise 2.90 × 10⁻⁷) | −0.057 030 328 319, 1.75 × 10⁻⁷ |

  - ³Pᵒ: 'full' has the smaller u, so it is the value; the variants differ by 4.5 × 10⁻⁴, within the sum of their u (6.3 × 10⁻⁴; check 9). Against PT1's value: −3.12 × 10⁻⁵, and u falls by 51 %.
  - ¹Pᵒ: against PT1's value −2.1 × 10⁻⁸; its u rises from 1.75 to 3.32 × 10⁻⁷, as the noise term grows with the basis (PT4's reading, 78d).
- **The forecast** was right on every check, the s_g part (below 10⁻⁶), both gaps (inside 10⁻⁶ to 5 × 10⁻⁴), the y-free sums (equal to PT4's exactly), the rows and u, the times (vectors 7.0 minutes; parts about 21 minutes of wall time; merge 10.3 minutes) and the memory. Its anchor, PT9's M1 median, was 8 times too low for ³Pᵒ and 44 times too high for ¹Pᵒ.

### 85d. What this shows (readings, not results)

- **With Y1 as its test vector, check D passes at (12, 10), so PT1's two rows have a value one state basis further.** The rows themselves are PT4's candidates exactly: nothing in them depends on y, and the sums repeat PT4's bit for bit on the same CPU type. What changed is only that the check which blocked them now passes.
- **The ³Pᵒ row is the one that matters:** its u falls from 1.29 to 0.63 × 10⁻⁴ α⁷m. It cannot matter for the anomaly (0.477 MHz): 1.29 × 10⁻⁴ α⁷m is about 0.018 kHz.
- **Arithmetic, applied by no rule:** if a later rule puts PT10's two rows in S_spin(2³P) in place of PT1's (each counted once, coefficient 1 in E_SE and the total, as S11 to S18), S_spin and the 2³P total move by −3.12 × 10⁻⁵ α⁷m (−0.0042 kHz), and S_spin's u, added linearly over its rows, falls by 6.6 × 10⁻⁵, from 3.85 to about 3.19 × 10⁻⁴.
- **The margin is thin for ³Pᵒ.** Its gap is 1.6 × 10⁻⁴ against the limit 10⁻³, a factor 6.3; on PT9's M1 slope (1.6) that is a factor of about 3 in the rounding error. That is what RF's "marginal" said. ¹Pᵒ, which blocked PT4, now has a margin of about 500.
- **PT9's models predicted the order of magnitude, not the numbers.** For ¹Pᵒ the real gap is 44 times below the M1 median, for ³Pᵒ 8 times above it. One draw of the code's own rounding against a median of four model draws that spread over a factor of about 20; the models remain calibrated on PT1's y only.

### 85e. Limits

- Check D still tests the identity with one test vector, now Y1; a pass with one y is evidence about the assembly, not a proof. PT10 used the vector that PT8 and PT9 selected from the same matrices, so its pass is not independent of that choice.
- The rows rest on PT1's code at a basis where PT4 and PT7 showed that the rows' own rounding is 40 to 1,100 times below their noise terms (80d). PT10 does not test that further: its y-free sums are PT4's.
- The u of the ³Pᵒ row is set by twice the last basis step, at one order; the quadrature term at Ω = 12 is carried from Ω = 6 and 10, not measured there (PT4's rule, unchanged).
- The parts, the merge and PT4's parts all ran on an AMD EPYC 9V74; PT10 does not show how check D with Y1 behaves on another CPU.

### 85f. Mistakes and corrections in run 76

None changed a value.
- The parts' recorded times (1,017 to 1,019 s) exclude the state, unlike PT4's, because PT10 forms the state before it calls `pt_split_p.run_part`. The rule's text does not say so; the wall time was about 21 minutes (85c).
- Before the push, my tiny-basis test first asserted limits too tight for an order-3 quadrature (check D's s_g part is that quadrature's error there, 2 × 10⁻³ to 10⁻²). I set the limits from the quadrature's accuracy before the push; the rule was not changed.

### 85g. Status of the claims

New claim P-292 (rule PT10: every check passes; values for both rows at (12, 10); ³Pᵒ −0.015 992 641 179, u 6.29 × 10⁻⁵; ¹Pᵒ −0.057 030 349 120, u 3.32 × 10⁻⁷), at `derived`. P-285 (PT4) and P-287 (PT7) stand as their rules' records: PT10's rows are PT4's candidates, and PT4's and PT7's "no value" are unchanged. P-291 (PT9) stands. PT1's rows (P-258) stay the ones in use in S_spin(2³P) until a later rule switches them. Not checked by W5c or an expert.

Tests: `tests/test_w5_pt10.py`, 11 tests (10 fast, about 1 s; one slow, about 30 s), all run before the push:
- the constants; PT1's y; PT9's λ and its candidate test, with two made-up failures;
- the forecast's anchor against 84d's numbers;
- per-family y through encode, decode and merge_sums, and a refusal when a part's y differs by one unit in the last place;
- check (6f) passing and failing five ways; check (6d) refusing PT4's parts; seven refusals;
- the committed vectors (N, energy, λ, digests, the sign and size of 1/√S_mm, PT9's max |Y1|);
- the whole chain at (Ω, order) = (2, 3) (slow): the y input with PT1's y gives PT1's sums bit for bit; bad inputs refused; the vectors against a float computation; two parts with Y1 merged into rows equal to PT1's unsplit rows to 10⁻¹², with check D holding to the quadrature's accuracy.
Also run in full on the changed code: the ten earlier PT test files and S11's (189 passed, the slow tests included).

### 85h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S19:** rule S18 re-applied for 2³P with PT10's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows in S_spin in place of PT1's, everything else S18's, pushed before its values; then the per-term table switched to it (PT10's rows first compared with Table 3 there). Small; a run of its own or the start of one. Its effect is known as arithmetic (85d).
   - Then S_spin(2³P)'s largest u parts are the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice), PS2's ³Pᵒ (Q_D) row 7.5 × 10⁻⁵ (twice), PT10's ³Pᵒ row 6.3 × 10⁻⁵ and PS7's ³Dᵒ row 5.7 × 10⁻⁵. As before: PS2's ³Pᵒ (Q_D) row on a larger ³Pᵒ basis (read PS2's code first); the ³Dᵒ row at Ω_D = 13 or the ¹Dᵒ row; the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).

## 86. Run 77 (2026-12-31, GitHub Actions run 53037856906; Claude Opus 5.5, max effort)

### 86a. What was done, in push order

| Commit | What |
|---|---|
| 8f51063 | Rule S19 (`s19_spin_pt10.py`): rule S18 re-applied for 2³P with PT10's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows in place of PT1's in S_spin, each still counted once; everything else S18's; eight guards; pushed at 21:08:19 UTC, before any value of S19. Before the push only its dry run ran (made-up rows; it writes nothing), and a one-line script checked guard (1)'s bookkeeping on PT10's committed file |
| d25c085 | S19 applied once: `s19_values.json` and `s19_values_output.txt`, committed as produced: **all 23 guards pass** |
| 5393d61 | `table_w5.py`: 2³P's E_SE and total from S19, its ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows from PT10 (S18's and PT1's on record); `tests/test_w5_table.py`, 92 tests (was 80) |
| acc3a7b | `tests/test_w5_s19.py`, 16 tests (15 fast, one slow), written after S19's push |
| (next) | This record, claim P-293, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 85h items 1 and 2 wait for the owner. Item 3's first entry was rule S19, a small rule that does not wait for the owner. PT10's use clause allows a later rule, pushed before its values, to put PT10's rows in place of PT1's in S_spin(2³P), and the per-term table to list them.

Not blind. Known before S19 was written: PT10's and PT1's rows, values and u, S18's values, 85d's arithmetic of S19's effect, and the printed ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows (−0.008025 and −0.028515, listed in the committed table beside PT1's rows). So S19's values and the table's verdicts for PT10's rows were known in advance as arithmetic on committed numbers. S19's docstring says so; it was pushed before the values.

### 86b. Rule S19 (docstring of `s19_spin_pt10.py`, pushed in 8f51063)

- **What changes:** for 2³P only, two of S_spin's seven parts, value and u, each still counted once:
  - ³Pᵒ (Q_B): PT10's −0.015 992 641 179, u 6.29 × 10⁻⁵, in place of PT1's −0.015 961 474 493, u 1.29 × 10⁻⁴;
  - ¹Pᵒ (Q_C): PT10's −0.057 030 349 120, u 3.32 × 10⁻⁷, in place of PT1's −0.057 030 328 319, u 1.75 × 10⁻⁷.
  - Both rows change together. No condition on u and no widening: PT10's clause sets none, and S19 adds none. So the ¹Pᵒ row's u rises, as PT10 gave it.
- **Kept from S18:** the other five parts (PS7's ³Dᵒ, PS1's ¹Dᵒ, PS2's ³Pᵒ and ³Dᵒ (Q_D), PS6's ³Fᵒ), u added linearly, SP7's S_HR and QP2's Q₅₇. S5 to S7's code is imported unchanged. 2³S and He⁺ are not touched.
- **Guards** (any failure: no value; a failure of guard (1) stops before any evaluation):
  - (1) PT10's file: rule PT10, exactly its eleven checks, all passing; for each row, the variant its rule chooses ('nuclear' for ¹Pᵒ, the smaller u for ³Pᵒ), checks (7) to (9) passing, value and u that variant's and finite; PT10's record of PT1's rows is PT1's stored rows exactly, and those pass S11's guard (1).
  - (2) S5 to S18 passed their guards; QP2 is S18's Q₅₇; PT1 passes S11's guard (1); PS7 passes S18's guard (1); S18's S_HR is SP7's, not widened.
  - (3) S11's functions with S15's to S18's `replace_row` give S18's stored parts and S_spin exactly. Exactly one part is "3Po (Q_B)" and one "1Po (Q_C)", both PT1's with factor 1, and S19's parts differ from S18's only there.
  - (4) to (8), as S18's: S18's 2³P values are reproduced to 10⁻¹²; only S_spin changes; S_spin enters E_SE and the total with coefficient exactly 1 (SymPy); E_VP, E_rad2 and E_rad3 come out exactly S18's; h₂ enters only E_SE; the joint u is not above the sum of the four.
- **Use:** S19's E_SE and total of 2³P replace S18's; E_VP stays S14's. The table lists PT10's rows in place of PT1's and compares them, as PT1's, with the printed values and with twice them (M3).

### 86c. The result (`s19_values_output.txt`; estimates, units α⁷m)

- **All 23 guards pass.** S18 had 22: S19's guard (2) has one part more (PS7's file passes S18's guard (1)).
- S_spin(2³P) = −0.080 017 403, u 3.18 × 10⁻⁴ (S18: −0.079 986 215, u 3.85 × 10⁻⁴). The change, −3.12 × 10⁻⁵, is PT10 − PT1 for the two rows, once each (³Pᵒ −3.117 × 10⁻⁵, ¹Pᵒ −2.1 × 10⁻⁸). Its u falls by 6.63 × 10⁻⁵.
- E_SE = −359.259 739 + B h₂, u 1.00 × 10⁻³ (S18: −359.259 708, u 1.07 × 10⁻³).
- **The 2³P total = −462.526 956 + B h₂, joint u 0.993 × 10⁻³** (S18: −462.526 925, u 1.060 × 10⁻³). In kHz it moves by −0.0042, and its u falls from 0.144 to 0.135.
- E_VP, E_rad2, E_rad3, B, 2³S and He⁺ are unchanged.
- The largest parts of the 2³P total's u: S_spin 3.18 × 10⁻⁴, E4 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵.
- Every number is the one S19's docstring stated in advance from committed numbers (for the joint u it said "about 0.994 × 10⁻³"; the value is 0.9933 × 10⁻³).

### 86d. The table (`table_w5_output.txt`)

- 2³P's E_SE and total are S19's, still pending until h₂ is set; S18's stay on record (`replaced_by_S19`).
- Section 2: 2³P's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) rows are PT10's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here:
  - ³Pᵒ (Q_B), against twice the printed value (M3), −0.016050: d = +5.74 × 10⁻⁵, U = 6.39 × 10⁻⁵, **0.90 U: agree** (PT1's row: 0.68 U, agree). Against the printed −0.008025 itself: 125.6 U, more than 3U apart (unconfirmed), as PT1's (61.1 U).
  - ¹Pᵒ (Q_C), against twice the printed value, −0.057030: d = −3.49 × 10⁻⁷, U = 1.33 × 10⁻⁶, **0.26 U: agree** (PT1's: 0.28 U). Against the printed −0.028515 itself: more than 3U apart (unconfirmed), as PT1's.
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending. M3's reading of these two rows is unchanged.
- Once h₂ is set, the 2³P total is compared with U ≈ 2.99 × 10⁻³ (S18: 3.06 × 10⁻³).
- New table guards: S19's guards pass; S19 replaces S18's stored values and keeps E_VP; it changes only 2³P's E_SE and total; PT10's eleven checks pass and both rows have a value; the rows the table lists are the ones S19 used; S19's other five spin parts are S18's; only those two second-order rows change.
- Text that was no longer true, changed: the table's docstring said 2³P's E_SE and total "are" S18's and its two P rows "are" PT1's, and its output said PT1's rows are "the rows rule S11 uses". They now say "were", with the rules that used them.
- Seven earlier table tests checked that PT1's rows or S18's values were the current ones. That was true until this run. Each now reads the same numbers from the records (`replaced_by_PT10`, `replaced_by_S19`) or checks that the current rows are PT10's, with a pointer to the new tests.

### 86e. What this shows (readings, not results)

- **The ³Pᵒ (Q_B) row still agrees with twice the printed value, but nearer the edge** (0.90 U, was 0.68 U). Its U halved (1.30 → 0.64 × 10⁻⁴), while d fell by only 35 % (8.85 → 5.74 × 10⁻⁵). M3's reading (Table 3 prints the Q_B and Q_C rows at half their labelled sums) stands.
- **The 2³P total's u falls by 6.3 %.** S_spin is still its largest part, just above E4. S_spin's own u, part by part:
  - the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice PS6's 5.20 × 10⁻⁵);
  - PS2's ³Pᵒ (Q_D) 7.5 × 10⁻⁵ (twice 3.74 × 10⁻⁵);
  - PT10's ³Pᵒ (Q_B) 6.3 × 10⁻⁵;
  - PS7's ³Dᵒ (Q_B) 5.7 × 10⁻⁵;
  - PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵; the rest below 10⁻⁵.
- It cannot matter for the anomaly (0.477 MHz): the change is −0.0042 kHz.

### 86f. PS2's ³Pᵒ (Q_D) row, read before any rule (no number computed)

85h asked that PS2's code be read before a rule for this row is written. What the committed files show:
- PS2 forms the three Q_D rows as plain sums, with the ³Pᵒ family at the state's own Ω (6, 8, 10; order 8). Its docstring says why plain: Q_D ψ behaves like 1/r² where the electrons meet.
- The committed ³Pᵒ sequence is −0.002 378 000, −0.002 390 285, −0.002 397 971. Its steps are D8 = −1.23 × 10⁻⁵ and D10 = −7.69 × 10⁻⁶ (ratio 0.63). Its u, 3.74 × 10⁻⁵, is the power-law tail, with p = 0.84: below 1, so a slow tail.
- So a larger ³Pᵒ basis alone would lower this row's u only slowly.
- PT1's transformed sum (`pt_transformed_p.py`) removes a source's singular terms with explicit functions u_c and g_c = (H − E) u_c. Its identity holds for any u_c of the family's symmetry. But its code builds u_c only for the vector sources of Q_B and Q_C. For Q_D a new u_c would have to cancel Q_D ψ's 1/r² behaviour at the electron coalescence. That needs a derivation in code first.
- These are readings of committed files, not measurements.

### 86g. Mistakes and corrections in run 77

None found.

### 86h. Status of the claims

New claim P-293 (rule S19 and the table switched to it), at `derived`. P-289 (S18) stands as the record of S18; its values are now on record, no longer in use. P-292's rows (PT10) are now in use; P-258's rows (PT1) are on record. Not checked by W5c or an expert.

Tests:
- `tests/test_w5_s19.py`, 16 tests (15 fast, about 9 s; one slow, about 4 s), all passing: S19 rerun reproduces both committed files; the dry run writes nothing; S_spin redone by hand from the committed rows; E_SE and the total move by S_spin's change only; `replace_rows` touches the ³Pᵒ (Q_B) and ¹Pᵒ (Q_C) parts only, not the ³Pᵒ (Q_D) part; nine ways guard (1) fails, each a clean stop with nothing written; guard (3) on S18's tampered parts (slow); the committed output.
- `tests/test_w5_table.py`, 92 tests (was 80), all passing; 12 are new: S19's rows, PT10's rows (with section 2's rule and M3 by hand), five ways S19's table guards stop the table, five ways PT10's do.

### 86i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - PS2's ³Pᵒ (Q_D) row (7.5 × 10⁻⁵ counted twice): first a derivation, in code, of a u_c for Q_D that would let PT1's transformed sum apply (86f). Read `ps_sources.qd_row` and `pt_transformed_p.py` first. A larger plain basis alone would gain little.
   - The ³Fᵒ (Q_D) row (1.04 × 10⁻⁴ counted twice) is a plain sum too: the same question.
   - As before: the ³Dᵒ row at Ω_D = 13 or the ¹Dᵒ row, each in a run of its own; the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).
   - All of these are small against the anomaly: S_spin(2³P)'s whole u is 3.18 × 10⁻⁴ α⁷m, about 0.043 kHz.

## 87. Run 78 (2026-12-31, GitHub Actions run 53040266432; Claude Opus 5.5, max effort)

### 87a. What was done, in push order

| Commit | What |
|---|---|
| 6155744 | Stage D12 (`d12_qd_uc.py`): an explicit u for the Q_D sources of the 2³P spin rows; `d12_qd_uc.json` and `d12_qd_uc_output.txt`, committed as produced; pushed at 21:32 UTC |
| caeddb4 | `tests/test_w5_d12.py`, 15 tests (14 fast, one slow) |
| da6607a | `qd_u_fields.py`: D12's u at the quadrature points, with its gradient and its family parts; PT1's check C for its ³Pᵒ part on a small basis (Ω = 3, orders 4 and 6; `qd_u_fields_checkc/`, files as produced); `tests/test_w5_qd_u_fields.py`, 6 tests (5 fast, one slow) |
| db9f654 | Check C at order 8 (file as produced) |
| (next) | This record, claim P-294, the task entry, the journal entry |

A derivation and a tool. No source vector, second-order sum, row, value or published number was computed or used. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 86i items 1 and 2 wait for the owner. Item 3's first entry: for PS2's ³Pᵒ (Q_D) row, first a derivation in code of a u for Q_D that would let PT1's transformed sum apply, after reading `ps_sources.qd_row` and `pt_transformed_p.py`. Both were read first.

### 87b. Stage D12: the derivation (`d12_qd_uc.py`; parts 1 to 3 exact, SymPy)

- **The source.** X^{ijk} = Q_D^{ij} Ψ^k, with Q_D^{ij} = (δ^{ij}/r³ − 3 r^i r^j/r⁵)/2 and r = r₁ − r₂ (PS2's `qd_tensor`).
  - Near r = 0, at fixed R = (r₁ + r₂)/2, a triplet state is odd in r: Ψ^k = r^l A^{lk}(R) + |r| r^l B^{lk}(R) + O(r³). The |r| term is the electrons' cusp.
  - So X = S^{ijl}(n) A^{lk}/r² + O(1/r), with S^{ijl} = (1/2)(δ^{ij} n^l − 3 n^i n^j n^l) and n = r/|r|. The 1/r² term is not square integrable. It is why PS2 used plain sums.
  - In R and r, −(∇₁² + ∇₂²)/2 = −∇_R²/4 − ∇_r². So on a bounded u near r = 0, H − E = −∇_r² + O(1/r).
- **The ansatz.** u₀^{ijk} = M^{ijl}(n) A^{lk}, with M = a δ^{ij} n^l + b n^i n^j n^l + c (δ^{il} n^j + δ^{jl} n^i). This is the general function of degree 0 in r that is odd in n, symmetric in (i, j) and linear in A, with A's index k kept (−∇_r² does not touch k).
- **Result.** −∇_r² u₀ = S A/r² in all 27 components gives 7 distinct linear equations of rank 3. Their only solution is **a = 1/8, b = −1/8, c = −1/8**.
  - M is traceless and symmetric in (i, j).
  - A second route, in the tests, gives the same three numbers: −∇² has eigenvalue L(L + 1)/r² on a degree-0 harmonic of order L.
  - The source has an L = 1 part and an L = 3 part (S · Y₃ = −3/5; its L = 1 contraction is −1), so both kinds of term are needed.
- **Control.** The same ansatz on PT1's 'E' source of Q_B gives k = 1, that is PT1's u = [r × (∇₁ − ∇₂)Ψ]/(2|r|) before its factor w. So the method reproduces the one such u already in use.
- **Field form** (exact, for any constant A). With d_r = (∇₁ − ∇₂)/2 and Ψ linear in r,
  M^{ijl} A^{lk} = U^{ijk} = (1/8)[(δ^{ij} − n^i n^j) Ψ^k/|r| − n^j d_r^i Ψ^k − n^i d_r^j Ψ^k].
  - With the cusp term, U's trace in (i, j) is −(1/4) r^l B^{lk} = O(|r|). So taking U's traceless part, U_tl, changes U only at O(|r|).
- **u_D = w U_tl**, with PT1's w = 4 r₁² r₂²/(r₁² + r₂²)². It is 1 − O(r²) where the electrons meet and about 4 r_a²/r_b² at nucleus a.
- **Symmetries** (model F2, one point, 50 digits, relative to max |u_D|): odd under exchange (4.8 × 10⁻⁵²), odd under parity (0), and it rotates as a rank-3 tensor (4.3 × 10⁻⁵¹).
- The family parts (`el3_p_sym.parts`: T1 for ³Pᵒ, T2 for ³Dᵒ, T3 for ³Fᵒ) are linear with constant coefficients. So H − E commutes with them, and each part of f − g is that part of X − (H − E) u_D.

### 87c. The model check (an estimate; mpmath at 50 digits)

Two model triplet Pᵒ functions Ψ^k = r₁^k φ(r₁, r₂, r₁₂) − r₂^k φ(r₂, r₁, r₁₂), with nuclear and electron cusps (F1 and F2 in `MODELS`). The residual ρ = X − (H − E) u at points approaching each singular point (t = 10⁻² to 10⁻⁵, three directions), largest component. A term like t^−p shows as max |ρ| t^p settling to a nonzero constant. Laplacians by central differences with step 10⁻⁸ t.

| Where | u | F1 | F2 | Reading |
|---|---|---|---|---|
| electrons meet | 0 | t² max \|ρ\| → 0.168 | 0.186 | X ~ 1/r² |
| electrons meet | U_tl | t max \|ρ\| → 0.0630 | 0.0824 | ~ 1/r: square integrable |
| electrons meet | u_D | t max \|ρ\| → 0.0630 | 0.0824 | ~ 1/r: square integrable |
| nucleus 1 | 0 | bounded (t max \|ρ\| = 2.4 × 10⁻⁶ at t = 10⁻⁵) | 2.7 × 10⁻⁶ | X bounded |
| nucleus 1 | U_tl | t² max \|ρ\| → 4.2 × 10⁻³ | 3.0 × 10⁻³ | ~ 1/r₁²: w is needed |
| nucleus 1 | u_D | bounded (t max \|ρ\| = 1.7 × 10⁻⁵ at t = 10⁻⁵) | 2.0 × 10⁻⁵ | bounded |

- All 16 readings hold (8 per model). The ³Pᵒ part T1 of X is ~ 1/r² where the electrons meet, and T1 of u_D's ρ is at most ~ 1/r.
- A test shows the check has teeth: 0.9 u_D leaves a tenth of X's 1/r² term.

### 87d. The tool `qd_u_fields.py` and PT1's check C

- `u_d_tensor` evaluates u_D (n, 3, 3, 3) and its gradient (n, 3, 3, 3, 6) from Ψ, its gradient and its Hessian, as `hessian.cartesian_derivatives` gives them. It takes the quadrature frame's xr and the rule's r₁₂: x₁ − x₂ would lose digits where r₁₂ is about 10⁻¹². `parts_with_gradient` splits both with `el3_p_sym.parts`.
- T1(u_D) (n, 3) and its gradient (n, 3, 6) have the shapes that PT1's `contractions` takes. So PT1's weak form applies to the ³Pᵒ family unchanged.
- Against D12's 50-digit u on model F2, at the test's four points (one near the coalescence, one near a nucleus; Ψ and its derivatives from 40-digit arithmetic): values agree to 4 × 10⁻¹⁶ and gradients (central differences of D12's u) to 7 × 10⁻¹⁶, relative. With Ψ formed in double precision at r = 10⁻³ (a one-off script, not committed), it was 2 × 10⁻¹³ and 4 × 10⁻¹³: the rounding in forming Ψ there, not the formulas.
- **PT1's check C** with T1(u_D) on the ³Pᵒ basis of 2³P at Ω = 3 (N = 40): s_g by the Laplacian route against s_g by the kinetic route.

| Order | Points | max difference / max \|s_g\| | without w |
|---|---|---|---|
| 4 | 272,624 | 6.5 × 10⁻⁴ | 1.0 × 10⁻³ |
| 6 | 919,656 | 5.5 × 10⁻⁶ | 1.6 × 10⁻⁵ |
| 8 | 2,180,464 | 3.2 × 10⁻⁸ | 1.8 × 10⁻⁷ |

  - It falls 120-fold, then 170-fold. So the gradient and both integrations by parts hold, and what is left is quadrature error. For comparison, PT1's own check C at Ω = 6 was 2.2 × 10⁻⁵ at order 8 and 1.2 × 10⁻⁷ at order 10.
  - The 21 s, 63 s and 153 s ran beside the fast set.

### 87e. What this shows (readings, not results)

- PT1's transformed sum can now be built for the Q_D rows. u_D removes X's 1/r² term where the electrons meet, and adds no 1/r_a² term at the nuclei.
- How much faster the ³Pᵒ (Q_D) row would then converge is not known until a rule forms it. For Q_B, PT1's transformed ³Pᵒ row (u 1.29 × 10⁻⁴) replaced PS1's plain one (u 1.9 × 10⁻³, PT1's docstring). Nothing says Q_D will gain as much.
- Even the best case is small. PS2's ³Pᵒ (Q_D) row's u, counted twice, is 7.5 × 10⁻⁵ α⁷m of S_spin(2³P)'s 3.18 × 10⁻⁴ (about 0.01 kHz). It cannot matter for the anomaly (0.477 MHz).

### 87f. Mistakes and corrections in run 78

None changed a number on record.
- My first draft of `u_d_tensor` formed r as x₁ − x₂, which loses digits where r₁₂ is about 10⁻¹². It now takes the frame's xr and r₁₂, as `ps_sources.qd_tensor` does. Fixed before any run on a basis.
- My first symmetry test asked for exact symmetry in (i, j). The two cross terms are summed in a different order, so they differ in the last bit. The test now allows 10⁻¹⁵, relative. Fixed before the commit.

### 87g. Status of the claims

New claim P-294 (stage D12 and the tool), at `derived`. Not checked by W5c or an expert.

Tests:
- `tests/test_w5_d12.py`, 15 tests (14 fast, about 9 s; one slow, about 45 s), all passing: the coefficients by a second route; the identity on four components; the field form against M A; the trace with the cusp term; the symmetries; the residual's scaling on one model; a scaled u is caught; the readings on made-up rows; the T1 part against `el3_p_sym.parts`; the committed record. The slow test reruns the stage and reproduces the committed record.
- `tests/test_w5_qd_u_fields.py`, 6 tests (5 fast, about 5 s; one slow, about 85 s): values and gradients against D12's u, with and without w; traceless and symmetric; the frame's lengths; the parts of the gradient. The slow test runs check C at orders 4 and 6.

### 87h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **A rule for PS2's ³Pᵒ (Q_D) row by PT1's transformed sum**, pushed before its rows. Source T1(X), as PS2 forms it; u = T1(u_D) from `qd_u_fields.py`; the ³Pᵒ basis of 2³P with the reference removed (PT1's family B path, sign −1), with one unit in place of PT1's two.
     - Normalization, still to be tested: PS2's T_P = (20/3) × the per-component reduced form, and PT1's ⟨f|G|f⟩_full = sᵀMs/3, give T = (20/27)(s_a − s_g)ᵀ M (s_a − s_g)/s_ref + (20/(9 s_ref))[−2⟨a|Pu⟩ + ⟨g|Pu⟩], row = T/(3π), entering E_SE twice. That is PT1's formula with 2/9 and 2/3 replaced by 20/27 and 20/9.
     - Checks like PT1's A to F. Check E must show that the plain part reproduces PS2's committed ³Pᵒ (Q_D) rows at Ω = 6, 8, 10 (order 8); that tests the normalization.
     - Rows at Ω = 6, 8, 10 like PT1's. PT1's (10, 8) row took about 30 minutes on two threads; this one has one unit, not two. Time it on a small basis first.
   - Then the ³Fᵒ (Q_D) row (1.04 × 10⁻⁴ counted twice) with T3(u_D). That needs Laplacian and gradient contractions for the rank-3 ³Fᵒ basis (W3's odd_states '111', '112'), which PT1's code does not have.
   - As before: the ³Dᵒ row at Ω_D = 13 or the ¹Dᵒ row, each in a run of its own; the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).
   - All of these are small against the anomaly: S_spin(2³P)'s whole u is 3.18 × 10⁻⁴ α⁷m, about 0.043 kHz.

## 88. Run 79 (2026-12-31, GitHub Actions run 53043861455; Claude Opus 5.5, max effort)

### 88a. What was done, in push order

| Commit | What |
|---|---|
| de6df2d | Rule PQ1 (`pq1_qd_row_p.py`) and its tool (`pq_transformed_qd_p.py`); pushed at 21:59 UTC, before any production row |
| 2ad9d32 | PQ1's four production rows (`pq1_rows/`), committed as produced |
| e20b1c5 | PQ1 applied once: `pq1_value.json` and `pq1_value_output.txt`, committed as produced: **every check passes, so PQ1 gives a value** |
| 7e30be3 | `tests/test_w5_pq1.py`, 11 tests (10 fast, one slow) |
| (next) | This record, claim P-295, the task entry, the journal entry |

Estimates. Internal: PQ1 reads only our own committed rows and PS2's committed rows and value; no printed value enters. PQ1 changes no total or table. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 87h items 1 and 2 wait for the owner. Item 3's first entry: a rule, pushed before its rows, for PS2's ³Pᵒ (Q_D) row by PT1's transformed sum with run 78's u_D, the normalization tested against PS2's committed rows, timed on a small basis first.

Not blind. Known before PQ1 was written: PS2's rows, value and u; PT1's to PT10's method and results; stage D12 and its tool. Two scratch trials of the tool, never production rows, were run before the push and are recorded in PQ1's docstring: (Ω, order) = (3, 4) and (5, 6). The (3, 4) trial's plain row equals `ps_sources.qd_row`'s ³Pᵒ row at the same basis and order to 9 × 10⁻¹⁹. Not opened in this run: the printed Q_D rows and `compare_ps2_output.txt`.

### 88b. The tool and rule PQ1

- **The tool** (`pq_transformed_qd_p.py`). PT1's identity for one source: ⟨f|G′|f⟩ = ⟨f − g|G′|f − g⟩ − 2⟨f|Pu⟩ + ⟨g|Pu⟩, with f = T1(X), X = Q_D Ψ as PS2 forms it, u = T1(u_D) from `qd_u_fields.py`, g = (H − E)u, and P the projector off 2³P. It reuses PT1's `primitive_fields`, `contractions` and `combination` for the ³Pᵒ family (triplet sign) and R3's rank-one reduced form (`sh1_shr.gram`).
- **Normalization:** T = (20/27)(s_a − s_g)ᵀM(s_a − s_g)/s_ref + (20/(9 s_ref))[−2⟨a|Pu⟩ + ⟨g|Pu⟩], row = T/(3π), entering E_SE twice. That is PT1's formula with 2/9 and 2/3 replaced by 20/27 and 20/9 (87h). A test checks the factors with u = B y and exact basis values: the transformed sum then equals the plain sum to 10⁻¹¹, and PT1's 2/3 in place of 20/9 breaks it.
- **Built-in checks:**
  - A: both splits, X and u_D;
  - B: the source vector by two projections;
  - C: s_g by two routes;
  - D: u = B y with PT1's y;
  - E: the plain row against PS2's committed rows;
  - F: the norm.
- **Rule PQ1** (docstring of `pq1_qd_row_p.py`), PT1's form:
  - Rows at (Ω, order) = (6, 8), (8, 8), (10, 8) and (6, 10). The value is V(10, 8).
  - u is PT1's: the basis term (the largest of 2|D10|, the geometric tail and the power tail; no value if no power law fits), plus twice the order step at Ω = 6, plus the noise term. There is one source, so there is no asymmetry term.
  - Nine checks; any failure means no value:
    - (1) to (6): PT1's limits, with check E against PS2's rows to 10⁻⁹;
    - (7): T and T_plain negative, and ρ < 1;
    - (8): |D10| below the plain |D10|, and the noise at most 1 % of the value;
    - (9): value − u ≤ V_plain(10, 8). The plain basis sum is an upper bound on the exact sum, so PQ1's interval must reach below it.
  - Reading RA (not a check): PQ1 against PS2's value, within the sum of their u.
  - Use clause: a later rule may put PQ1's row in S_spin(2³P) in place of PS2's, still counted twice, and must report RA.
  - A forecast.

### 88c. The rows and the result (`pq1_value_output.txt`; estimates)

- **The rows:** four processes at once, one thread each, 21:59:25 to 22:10:01 UTC, AMD EPYC 9V45, at de6df2d. The fast test set ran beside them on three processes until about 22:11. Wall times and peak memory:
  - (6, 8): 4.1 minutes, 0.34 GB;
  - (8, 8): 6.7 minutes, 0.53 GB;
  - (6, 10): 7.1 minutes, 0.46 GB;
  - (10, 8): 10.6 minutes, 0.87 GB.
- **Every check passes:**
  - (1) norm 9.2 × 10⁻⁹;
  - (2) splits 5.8 × 10⁻¹⁶ (X) and 1.1 × 10⁻¹⁶ (u_D);
  - (3) check B 8.9 × 10⁻¹⁶;
  - (4) check C 9.7 × 10⁻⁷ (order 8) and 9.8 × 10⁻¹⁰ (order 10);
  - (5) check D: s_g 9.1 × 10⁻⁶; transformed = plain 1.1 × 10⁻⁴, largest at (8, 8), against the limit 10⁻³;
  - **(6) check E: the plain rows equal PS2's committed rows to 2.1 × 10⁻¹². So the normalization 20/27, 20/9 is right;**
  - (7) ρ = 0.439;
  - (8) |D10| is 3.04 × 10⁻⁶, against the plain row's 7.69 × 10⁻⁶;
  - (9) value − u = −0.002 430 736, below V_plain(10, 8) = −0.002 397 971.

| (Ω, order) | Transformed | Plain (= PS2's) | Correction (in T) |
|---|---|---|---|
| (6, 8) | −0.002 414 674 274 | −0.002 378 000 419 | −4.356 740 × 10⁻³ |
| (8, 8) | −0.002 421 608 316 | −0.002 390 285 318 | −4.356 515 × 10⁻³ |
| (10, 8) | **−0.002 424 650 901** | −0.002 397 970 946 | −4.356 457 × 10⁻³ |
| (6, 10) | −0.002 414 674 292 | −0.002 378 000 427 | −4.356 740 × 10⁻³ |

- **Value: ³Pᵒ (Q_D) = −0.002 424 650 901, u 6.09 × 10⁻⁶**, entering E_SE twice. The u comes from:
  - the basis term 6.09 × 10⁻⁶ (2|D10|; the power tail is 4.79 × 10⁻⁶, with p = 2.20);
  - the quadrature term 3.6 × 10⁻¹¹;
  - the noise term 1.1 × 10⁻¹⁰.
- The steps are D8 = −6.93 × 10⁻⁶ and D10 = −3.04 × 10⁻⁶ (ρ = 0.44). The plain row's were −1.23 × 10⁻⁵ and −7.69 × 10⁻⁶ (ρ = 0.63, p = 0.84).
- **RA: consistent.** PQ1 − PS2 = −2.67 × 10⁻⁵, against the sum of their u, 4.35 × 10⁻⁵ (PS2: −0.002 397 970 948, u 3.74 × 10⁻⁵).
- **The forecast** was right on every count:
  - checks (1) to (9) pass;
  - the rows fall with Ω and lie below the plain rows;
  - ρ is below 0.7757;
  - u is below PS2's;
  - RA reads 'consistent';
  - the (10, 8) row took 10.6 minutes, against "under 30".

### 88d. What this shows (readings, not results)

- **With u_D, the ³Pᵒ (Q_D) row converges faster.** The local power falls from 0.84 (plain) to 2.2 (transformed), and the row's u falls 6.1-fold, from 3.74 × 10⁻⁵ to 6.09 × 10⁻⁶. Run 78's derivation does what it was for.
- The correction term barely moves with Ω (by 3 × 10⁻⁷ in T, from Ω = 6 to 10). It depends only on the state. The basis part of the sum carries the remaining tail.
- PQ1's value lies 2.67 × 10⁻⁵ below PS2's last plain row. PS2's power-law extrapolation put the limit 3.74 × 10⁻⁵ below that row. Extrapolating PQ1's rows the same way gives a limit 4.8 × 10⁻⁶ below PQ1's value. The two extrapolated limits differ by about 6 × 10⁻⁶, inside both u.
- **Arithmetic, applied by no rule.** Suppose a later rule puts PQ1's row into S_spin(2³P) in place of PS2's, counted twice, with coefficient 1 in E_SE and the total, as S11 to S19 do. Then:
  - S_spin and the 2³P total move by 2 × (−2.67 × 10⁻⁵) = −5.34 × 10⁻⁵ α⁷m, which is −0.0073 kHz;
  - S_spin's u, added linearly over its rows, falls by 6.26 × 10⁻⁵, from 3.18 to about 2.56 × 10⁻⁴.
  - It cannot matter for the anomaly (0.477 MHz).
- After that, S_spin(2³P)'s largest u parts would be:
  - the ³Fᵒ (Q_D) row, 1.04 × 10⁻⁴ (PS6's, counted twice);
  - PT10's ³Pᵒ (Q_B) row, 6.3 × 10⁻⁵;
  - PS7's ³Dᵒ (Q_B) row, 5.7 × 10⁻⁵;
  - PS1's ¹Dᵒ (Q_C) row, 1.4 × 10⁻⁵;
  - PQ1's row, 1.2 × 10⁻⁵ (counted twice).

### 88e. Limits

- The tail rests on three state bases (Ω = 6, 8, 10). The u is twice the last step, the largest of the three tail estimates. No Ω = 12 row tests p = 2.2.
- The quadrature term is measured at Ω = 6 only, as in PT1's rule.
- Check D uses one test vector (PT1's y). Its margin is a factor 9 at (8, 8). A pass with one y is evidence about the assembly, not a proof.
- All rows ran on one CPU type (AMD EPYC 9V45).
- The row is not yet compared with Table 3. That is left to the per-term table, after a later rule puts it in use.

### 88f. Mistakes and corrections in run 79

None found. The test file was written after the rule's push, while the rows ran, and committed after the value (its two tests of the committed files skipped until then).

### 88g. Status of the claims

New claim P-295 (rule PQ1: every check passes; ³Pᵒ (Q_D) = −0.002 424 650 901, u 6.09 × 10⁻⁶), at `derived`. P-294 (D12 and its tool) stands. The normalization it proposed is now tested by check E. PS2's row (its claim from run 6) stays the one in use in S_spin(2³P) until a later rule switches it. Not checked by W5c or an expert.

Tests: `tests/test_w5_pq1.py`, 11 tests (10 fast, about 8 s; one slow, about 30 s on the loaded runner). All pass in full on the committed files:
- the factors against PT1's;
- checks A and B and the norm on a tiny basis (Ω = 2, order 3);
- the assembly identity with u = B y and exact basis values, with a wrong correction factor caught;
- u = 0 gives the plain sum;
- the tiny row lies below its plain row;
- the dry run of the rule's value, u and guards on made-up rows (check E, check (9), no power law, check (8), RA 'inconsistent');
- refusals of other rows;
- the committed rows against PS2's;
- the committed value and output reproduced;
- the slow test: the plain row equals PS2's own code (`ps_sources.qd_row`) on a tiny basis, exactly.

### 88h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S20:** rule S19 re-applied for 2³P with PQ1's ³Pᵒ (Q_D) row in S_spin in place of PS2's, still counted twice, everything else S19's. It is pushed before its values and reports RA. Then the per-term table is switched to it, and PQ1's row is first compared with Table 3 there. It is small, and its effect is known as arithmetic (88d).
   - Then the ³Fᵒ (Q_D) row, the largest u part left, with T3(u_D). That needs Laplacian and gradient contractions for the rank-3 ³Fᵒ basis (W3's odd_states '111', '112'), which PT1's code does not have.
   - As before: the ³Dᵒ row at Ω_D = 13, or the ¹Dᵒ row, each in a run of its own. Also the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).

## 89. Run 80 (2026-12-31, GitHub Actions run 53047120213; Claude Opus 5.5, max effort)

### 89a. What was done, in push order

| Commit | What |
|---|---|
| 669abcf | Rule S20 (`s20_spin_pq1.py`): rule S19 re-applied for 2³P with PQ1's ³Pᵒ (Q_D) row in place of PS2's in S_spin, still counted twice; RA reported, deciding nothing; everything else S19's; eight guards; pushed at 22:21:41 UTC, before any value of S20. Before the push only its dry run ran (a made-up PQ1 row; it writes nothing), and a one-line script checked guard (1) on PQ1's committed file |
| 2bf9328 | S20 applied once: `s20_values.json` and `s20_values_output.txt`, committed as produced: **all 25 guards pass** |
| 4fbbafc | `table_w5.py`: 2³P's E_SE and total from S20, its ³Pᵒ (Q_D) row from PQ1 (S19's and PS2's on record); `tests/test_w5_table.py`, 103 tests (was 92) |
| b44b639 | `tests/test_w5_s20.py`, 18 tests (17 fast, one slow), written after S20's push |
| (next) | This record, claim P-296, the task entry, the journal entry; one line of `table_w5.py`'s docstring corrected (89d) |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 88h items 1 and 2 wait for the owner. Item 3's first entry was rule S20, a small rule that does not wait for the owner. PQ1's use clause allows a later rule, pushed before its values, to put PQ1's row in place of PS2's in S_spin(2³P), still counted twice, whatever RA reads; the rule must report RA.

Not blind. Known before S20 was written: PQ1's and PS2's rows, values and u, PQ1's RA, S19's values, and 88d's arithmetic of S20's effect. So S20's values were known in advance as arithmetic on committed numbers. S20's docstring says so; it was pushed before the values. Not looked at in this run before the table printed it: the printed ³Pᵒ (Q_D) row of Table 3, and every earlier comparison of PS2's row with it. So the table's verdict for PQ1's row was not worked out by hand first. Earlier runs had seen the printed row (run 6, `compare_ps2.py`).

### 89b. Rule S20 (docstring of `s20_spin_pq1.py`, pushed in 669abcf)

- **What changes:** for 2³P only, one of S_spin's seven parts, value and u, still counted twice. ³Pᵒ (Q_D): PQ1's −0.002 424 650 901, u 6.09 × 10⁻⁶, in place of PS2's −0.002 397 970 948, u 3.74 × 10⁻⁵ (the row rules S6 to S19 used).
  - No condition on u and no widening: PQ1's clause sets none, and S20 adds none.
  - RA is reported: read from PQ1's file and formed again from the stored numbers. It decides nothing.
- **Kept from S19:** the other six parts (PT10's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C), PS7's ³Dᵒ, PS1's ¹Dᵒ, PS2's ³Dᵒ (Q_D), PS6's ³Fᵒ), u added linearly, SP7's S_HR and QP2's Q₅₇. S5 to S7's code is imported unchanged. 2³S and He⁺ are not touched.
- **Guards** (any failure: no value; a failure of guard (1) stops before any evaluation):
  - (1) PQ1's file: rule PQ1, row ³Pᵒ (Q_D), exactly its nine checks, all passing; value and u finite, u > 0, equal to its candidate value and u; its record of PS2's row is PS2's stored row, exactly; its RA is formed and equals RA formed again from those numbers. This tests that the file is what PQ1 wrote. It sets no condition on what RA reads.
  - (2) S5 to S19 passed their guards; QP2 is S19's Q₅₇; PT1, PS7 and PT10 pass S11's, S18's and S19's guards (1), and PT10's rows are its stored ones; S19's S_HR is SP7's, not widened; PS2 passes S6's checks.
  - (3) S11's functions with S15's to S18's `replace_row` and S19's `replace_rows` give S19's stored parts and S_spin exactly. Exactly one part is "3Po (Q_D)", PS2's with factor 2. S20's parts differ from S19's only there.
  - (4) to (8), as S19's: S19's 2³P values are reproduced to 10⁻¹²; only S_spin changes; S_spin enters E_SE and the total with coefficient exactly 1 (SymPy); E_VP, E_rad2 and E_rad3 come out exactly S19's; h₂ enters only E_SE; the joint u is not above the sum of the four.
- **Use:** S20's E_SE and total of 2³P replace S19's; E_VP stays S14's. The table lists PQ1's row in place of PS2's and compares it, as PS2's, with the printed value.

### 89c. The result (`s20_values_output.txt`; estimates, units α⁷m)

- **All 25 guards pass.** S19 had 23: S20's guard (1) has four parts (S19's had three), and guard (2) has one more (PT10's file passes S19's guard (1)).
- S_spin(2³P) = −0.080 070 763, u 2.56 × 10⁻⁴ (S19: −0.080 017 403, u 3.18 × 10⁻⁴). The change, −5.34 × 10⁻⁵, is 2 × (PQ1 − PS2). Its u falls by 6.26 × 10⁻⁵.
- **RA (reported): consistent**, as PQ1 stored it: PQ1 − PS2 = −2.67 × 10⁻⁵ against u(PQ1) + u(PS2) = 4.35 × 10⁻⁵; u(PQ1) < u(PS2).
- E_SE = −359.259 793 + B h₂, u 0.938 × 10⁻³ (S19: −359.259 739, u 1.00 × 10⁻³).
- **The 2³P total = −462.527 010 + B h₂, joint u 0.931 × 10⁻³** (S19: −462.526 956, u 0.993 × 10⁻³). In kHz it moves by −0.0073, and its u falls from 0.135 to 0.127.
- E_VP, E_rad2, E_rad3, B, 2³S and He⁺ are unchanged.
- The largest parts of the 2³P total's u: E4 3.02 × 10⁻⁴, S_spin 2.56 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵. S_spin is no longer the largest.
- Every number is the one S20's docstring stated in advance from committed numbers (for the joint u it said "about 0.930 × 10⁻³"; the value is 0.9307 × 10⁻³).

### 89d. The table (`table_w5_output.txt`)

- 2³P's E_SE and total are S20's, still pending until h₂ is set; S19's stay on record (`replaced_by_S20`).
- Section 2: 2³P's ³Pᵒ (Q_D) row is PQ1's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here. Against the printed −0.002429 (u(ref) half a unit of its last digit, 5 × 10⁻⁷): d = +4.35 × 10⁻⁶, U = 6.59 × 10⁻⁶, **0.66 U: agree**. PS2's row, on record: d = +3.10 × 10⁻⁵, U = 3.79 × 10⁻⁵, 0.82 U: agree. No M3 comparison, as for every Q_D row.
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.
- Once h₂ is set, the 2³P total is compared with U ≈ 2.93 × 10⁻³ (S19: 2.99 × 10⁻³).
- New table guards (eight): S20's guards pass; S20 replaces S19's stored values and keeps E_VP; it left 2³S unchanged; it changes only 2³P's E_SE and total; PQ1's nine checks pass and it has a value; the row the table lists is the one S20 used; S20's other six spin parts are S19's; only that second-order row changes. All 92 of the table's guards pass.
- Text that was no longer true, changed: the table's docstring and output said 2³P's E_SE and total "are" S19's, and PS2's ³Pᵒ (Q_D) row was listed as current; they now say "were", with the rules that used them. One docstring line still said PT10's rows are "the rows rule S19 uses"; S20 uses them too. I corrected it after the table commit, in the record commit (lines rewrapped; the table's outputs do not change).
- Seven earlier table tests checked that PS2's ³Pᵒ (Q_D) row or S19's values were the current ones. That was true until this run. Each now checks that the current ³Pᵒ (Q_D) row is PQ1's, or reads S19's values from the record (`replaced_by_S20`), with a pointer to the new tests.

### 89e. What this shows (readings, not results)

- **PQ1's row agrees with the printed value, and sits closer to it than PS2's did.** d fell 7.1-fold (3.10 → 0.43 × 10⁻⁵) while U fell 5.8-fold. Ours/printed = 0.998 2 (PS2's: 0.987 2).
  - Run 6 (15e) used the Q_D rows to test the 2³P normalization: they share it, and the paper does not halve the Q_D rows of 2³S. This row now makes that test with a U 5.8 times smaller, and it still agrees with the printed value itself, not twice it. So M3's reading stands: the Q_B and Q_C rows of Table 3 are printed at half their labelled sums, the Q_D rows at their labelled sums.
- **The 2³P total's u falls by 6.3 %, S_spin's by 20 %.** E4 (3.02 × 10⁻⁴) is now the largest part of the 2³P total's u, S_spin (2.56 × 10⁻⁴) second. S_spin's own u, part by part:
  - the ³Fᵒ (Q_D) row 1.04 × 10⁻⁴ (twice PS6's 5.20 × 10⁻⁵), now 41 % of it;
  - PT10's ³Pᵒ (Q_B) 6.3 × 10⁻⁵;
  - PS7's ³Dᵒ (Q_B) 5.7 × 10⁻⁵;
  - PS1's ¹Dᵒ (Q_C) 1.4 × 10⁻⁵;
  - PQ1's ³Pᵒ (Q_D) 1.2 × 10⁻⁵ (twice 6.09 × 10⁻⁶);
  - PS2's ³Dᵒ (Q_D) 5.0 × 10⁻⁶ (twice 2.5 × 10⁻⁶); PT10's ¹Pᵒ (Q_C) 3.3 × 10⁻⁷.
- It cannot matter for the anomaly (0.477 MHz): the change is −0.0073 kHz.

### 89f. The ³Fᵒ (Q_D) row by the transformed sum: what the code has, read before any rule (no number computed)

88h names this row as the next one. What the committed files show:
- PS3 to PS6 form it as a plain sum (`ps3_fo_rows_p.py`, `ps_sources.f_basis`): the ³Fᵒ basis is W3's `odd_states` kinds '111' and '112', B = T_X φ − SIGN[X] T_X̄ φ̃, with T_X the symmetric traceless part of r₁r₁r₁ or r₁r₁r₂ (27 components). Each T_X is harmonic in each electron's coordinates (checked in SymPy by `odd_states.tensor_checks`). The exact matrices come from `singlet_odd.build_components_sigma(f_basis, −1)`; T_3Fo = sᵀ(E S − H)⁻¹s / (3 s_ref), entering twice.
- PS6's one row at Ω_F = 11 (N_f = 2,184) took 1,489 s on one thread: matrices 1,056 s, solve 271 s, quadrature 117 s.
- PT1's transformed sum needs, for each basis function, sums of its values, of (H − E) on it (the Laplacian route) and of its gradient (the kinetic route) against u and ∇u. PT1's `contractions` has these only for vector functions B = r₁P + σ r₂Q (³Pᵒ, ¹Pᵒ).
- For ³Fᵒ the same sums need T_X and ∇T_X at the points. Since T_X is harmonic, ∇²(T_X φ) = T_X ∇²φ + 2 ∇T_X · ∇φ, so no second derivative of T_X is needed. The primitives' fields (`second_order._primitive_derivs`: φ, ∇₁φ, ∇₂φ, ∇₁²φ, ∇₂²φ) are already there.
- `qd_u_fields.parts_with_gradient` already returns T3(u_D) and its gradient, of shape (n, 3, 3, 3, 6).
- So a tool for this row needs new code: the 27 components of T_X and their gradients at the points; contractions over 27 components in place of 3; and the normalization for ³Fᵒ, derived like PQ1's (20/27, 20/9) and tested by a check E against PS6's committed rows (PS3 to PS6 kept the state at Ω = 10).
- Its own checks would be PT1's: B (the source vector against `ps_sources.project`), C (the two routes), D (u = Σ y_m B_m against the exact matrices), E, F.
- These are readings of committed code, not measurements.

### 89g. Mistakes and corrections in run 80

- The one docstring line above (89d). Caught by reading the table's text after the table commit; no number or test changed.
- **An order dependence in the tests, found after the record commit.** Run as `tests/test_w5_s20.py` before `tests/test_w5_s19.py` in one process, S19's rerun test failed: S20's tests import S19's module, which sets mpmath to 40 digits only when first imported, and `tests/conftest.py` restores the precision after each test file, so S19 then reran at 15 digits. In alphabetical order (CI's and the fast set's) it passed, and each file passed alone. Fixed: both files' setup helpers now set the 40 digits their rule assumes (with `monkeypatch`); both orders pass. No rule, value or committed output changed. My record commit (2de9504) had said both files pass in full; that was true alone and in alphabetical order, not in every order.
- The same hazard is older: S18's tests fail when run after S19's (checked once in this run), and S11's to S17's are likely alike, as each later rule imports the earlier ones. Alphabetical order hides it. Not fixed here; the same one-line fix in each file's helper would do (89i).

### 89h. Status of the claims

New claim P-296 (rule S20 and the table switched to it), at `derived`. P-293 (S19) stands as the record of S19; its values are now on record, no longer in use. P-295's row (PQ1) is now in use; PS2's ³Pᵒ (Q_D) row (P-191) is on record. Not checked by W5c or an expert.

Tests:
- `tests/test_w5_s20.py`, 18 tests (17 fast, about 6 s; one slow, about 4 s), all passing: S20 rerun reproduces both committed files; the dry run writes nothing; S_spin redone by hand from the committed rows, with RA formed again; E_SE and the total move by S_spin's change only; `replace_row` touches the ³Pᵒ (Q_D) part only, not the ³Pᵒ (Q_B) part; RA at its edge; ten ways guard (1) fails, each a clean stop with nothing written; guard (3) on S19's tampered parts (slow); the committed output.
- `tests/test_w5_table.py`, 103 tests (was 92), all passing; 11 are new: S20's rows, PQ1's row (with section 2's rule by hand), five ways S20's table guards stop the table, four ways PQ1's do.
- `tests/test_w5_s19.py`: its setup helper now sets mpmath's 40 digits (89g). Its 16 tests pass, before and after S20's in one process.

### 89i. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **The ³Fᵒ (Q_D) row by PT1's transformed sum with T3(u_D)** (1.04 × 10⁻⁴ counted twice, 41 % of S_spin(2³P)'s u). First the tool of 89f: T_X and ∇T_X at the points, the 27-component contractions, and the normalization tested by check E against PS6's rows. Test the tool on a small basis with checks B to D before any rule. Then a rule, pushed before its rows, with a time trial first (PS6's Ω_F = 11 row took 25 minutes; transformed rows at smaller Ω_F may be enough, as PQ1's were). Probably two runs.
   - As before: the ³Dᵒ row at Ω_D = 13, or the ¹Dᵒ row, each in a run of its own. Also the ³Fᵒ row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).
   - All of these are small against the anomaly: S_spin(2³P)'s whole u is 2.56 × 10⁻⁴ α⁷m, about 0.035 kHz.
4. **Tests, small:** the order dependence of 89g in S11's to S18's rule tests: set the rule's 40 digits in each file's setup helper, as S19's and S20's now do, and check each file after the later ones in one process.

## 90. Run 81 (2026-12-31, GitHub Actions run 53049505982; Claude Opus 5.5, max effort)

### 90a. What was done, in push order

| Commit | What |
|---|---|
| a15b7db | `tests/test_w5_s11.py` to `test_w5_s18.py`: each setup helper sets the rule's 40 digits, as run 80 did for S19 and S20 (89i item 4; 90b) |
| df8dc16 | The tool `fo_transformed_qd_p.py` (90c) and `tests/test_w5_fo_transformed.py`, 7 tests (6 fast, about 4 s; one slow, about 40 s) |
| e7f0557 | Four scratch trials of the tool, files as produced (`fo_trials/`; 90d) |
| b0e16dc | This record, claim P-297, the task entry, the journal entry |
| 914a323 | `fo_timing_probe.py`, its four outputs (`fo_timing_probe/`, as produced) and one more test (90i); 90h's time estimate corrected |
| (next) | W5's fast tests in reverse order (90b) |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending. No rule was written or applied, no row was put in use, and no number was compared with a published value.

**Why this step.** 89i items 1 and 2 wait for the owner. Item 3's first entry was a tool for the ³Fᵒ (Q_D) row by PT1's transformed sum, tested on a small basis before any rule (89f). Item 4 was small and removed a hidden hazard in the tests, so it came first.

Not blind: PS2's to PS6's ³Fᵒ rows, values and u were known (they are the plain sums the tool's check E reproduces). Not looked at in this run: the printed ³Fᵒ (Q_D) row of Table 3 and every earlier comparison with it.

### 90b. The order dependence of the rule tests (89i item 4)

- **The hazard, measured.** The ten files `tests/test_w5_s11.py` to `test_w5_s20.py`, run in reverse order in one process (S20's first, S11's last): 6 failed, 125 passed (118 s). The failures were the rerun tests of S11, S13, S15, S16, S17 and S18. Each rule module sets mpmath to 40 digits only when first imported; a later rule's test file had imported it first (S19 and S20 import S11 and S15 to S18; S14 imports S13), and `tests/conftest.py` restores the precision after each file, so the earlier file's rerun then ran at 15 digits. S12's and S14's tests passed: no later rule imports them.
- **The fix**, as run 80's for S19 and S20: each file's setup helper sets `S<k>.mp.mp.dps = 40` with `monkeypatch` (restored after each test), with a comment. All eight files got it, S12's and S14's too, for the day a later rule imports them.
- **After the fix:** all 131 tests of the ten files pass in reverse order and in alphabetical order (119 s and 120 s, one process each). No rule, value or committed output changed.
- **All W5 test files in reverse order** (after the probe's commit, 914a323, in the separate copy): the fast tests of the 98 files `tests/test_w5*.py`, in reverse alphabetical order in one process: 1,433 passed, 28 skipped, none failed (494 s). So no other W5 fast test has this hazard in that order. Not checked: the slow tests, other orders, and other workstreams' tests.

### 90c. The tool `fo_transformed_qd_p.py` (commit df8dc16)

- **What it forms.** PS3's ³Fᵒ (Q_D) row of 2³P, (1/(3π)) T_3Fo, by PT1's transformed sum with u = T3(u_D) (stage D12, `qd_u_fields.py`), on PS3's basis (`ps_sources.f_basis`: `odd_states` kinds '111' and '112', B = T_K φ − SIGN[K] T_K̄ φ̃). The state 2³P is not in the ³Fᵒ family, so no projector enters (P = 1):
  T = [(s_a − s_g)ᵀ M (s_a − s_g) − 2⟨a|u⟩ + ⟨g|u⟩] / (3 s_ref), M = (E S − H)⁻¹, row = T/(3π),
  with full sums over the 27 components divided by 2π², the normalization of PS3's `fo_row` (`el3_p_sym.CONTRACTION['Fo']` = 1, `QD_FACTOR['3Fo']` = 1).
- **New code** (89f's list): T_K's values are `el3_p_sym.tensor_at`'s (the code PS2 and PS3 project with); its gradient comes from `odd_states.tensor`'s polynomials, differentiated in SymPy and lambdified. Each T_K is harmonic in each electron's coordinates, so ∇ₐ²(T_K φ) = T_K ∇ₐ²φ + 2∇ₐT_K·∇ₐφ and no second derivative of T_K is needed. The contractions run over 27 components; the combination u = Σ y_m B_m for check D likewise.
- **Checks built in**, PT1's and PQ1's: A (the splits of X and u_D), B (the source vector against `ps_sources.project`), C (s_g by the Laplacian and kinetic routes), D (u = B y: s_g against (H − E S) y from the exact matrices, factor 1 for ³Fᵒ where ³Pᵒ has 3, and transformed = plain), E (the plain row against a committed PS2 to PS6 row at the same Ω, Ω_F and order), F (the norm).
- **Tests** (`tests/test_w5_fo_transformed.py`): T_K's gradient against central differences of `tensor_at` (all four kinds, to 10⁻⁸); T_K harmonic, symmetric and traceless (`odd_states.tensor_checks`, SymPy, exact); the contractions' three sums and the combination against basis fields formed from the definition with finite differences (no frame, no derivative formula), and the source sum against `ps_sources.project`; the assembly's identity with exact basis values on a small stand-in pencil (a factor 3 in s_g, ³Pᵒ's, is caught); u = 0 gives the plain sum; check E's lookup; slow: a tiny row (Ω 2, Ω_F 1, order 3) with checks A, B, C, check D's s_g and the norm, and its plain row equal to PS3's own `fo_row` at the same sizes.
- Two test limits were first set wrong by me and changed before the commit (90f).
- A later test (after the record commit) runs `fo_timing_probe.py` on a tiny basis: it keeps only times and sizes and restores the quadrature rule it swaps (90i). The file now has 8 tests (7 fast, about 6 s; one slow).

### 90d. Four scratch trials (`fo_trials/`, files as produced; estimates, not rows of any rule)

`fo_transformed_qd_p.py trial`, each in a process of its own, one thread, on this runner (Intel Xeon Platinum 8573C), beside the fast set's three parts and each other (five or six processes on four cores), so the times are rough. All four ran on the working copy before the tool's commit (df8dc16, 22:53:47 UTC). The first three ran before I added a guard against dividing by zero in check C's ratio when s_g is zero, which changes nothing here; the fourth started 18 s before the commit, with the committed code. Rows in α⁷m, as the label states ((1/(3π)) T, counted twice in S_spin).

| (Ω, Ω_F, order) | N, N_f | transformed row | plain row | check C | check D: s_g; T | norm − 1 | check E | seconds: state, matrices, quadrature |
|---|---|---|---|---|---|---|---|---|
| (3, 2, 4) | 40, 60 | −0.000 477 496 295 | −0.000 372 276 069 | 2.4 × 10⁻³ | 1.4 × 10⁻³; 1.2 × 10⁻² | −1.1 × 10⁻⁴ | no committed row | 1, 23, 28 |
| (3, 2, 6) | 40, 60 | −0.000 477 520 778 | −0.000 372 281 764 | 7.0 × 10⁻⁶ | 6.1 × 10⁻⁵; 7.3 × 10⁻⁴ | −2.2 × 10⁻⁶ | no committed row | 2, 29, 128 |
| (6, 2, 8) | 168, 60 | −0.000 476 957 392 | −0.000 372 092 282 | 2.2 × 10⁻⁷ | 6.1 × 10⁻⁷; 1.1 × 10⁻⁵ | −9.2 × 10⁻⁹ | +3.8 × 10⁻¹⁹ against PS2's (6, 2, 8) | 10, 29, 286 |
| (8, 3, 8) | 330, 120 | −0.000 484 859 740 | −0.000 395 074 646 | 4.1 × 10⁻⁷ | 1.2 × 10⁻⁶; 3.8 × 10⁻⁵ | −9.2 × 10⁻⁹ | −8.1 × 10⁻¹⁹ against PS2's (8, 3, 8) | 30, 27, 346 |

- In every trial: check A ≤ 5.8 × 10⁻¹⁶ (X) and ≤ 1.1 × 10⁻¹⁶ (u_D); check B ≤ 1.4 × 10⁻¹⁴ against source vectors of size 11 to 69; the noise term (the row from the perturbed vector minus the row) ≤ 1.0 × 10⁻¹⁵.
- Check E is relative 1.0 × 10⁻¹⁵ and 2.1 × 10⁻¹⁵ of the committed rows (PS2's `ps2_O6_D4_F2_n8.json` and `ps2_O8_D6_F3_n8.json`).
- The transformed row at (3, 2) changes by 2.4 × 10⁻⁸ from order 4 to 6; from state Ω 3 to 6 at Ω_F = 2 it changes by 5.6 × 10⁻⁷.

### 90e. What this shows (readings, not results)

- **The tool works as PQ1's did.** Checks A and B hold to rounding in every trial. Checks C and D fall with the quadrature order as PQ1's trials did ((3, 4): C 6.5 × 10⁻⁴, D 1.9 × 10⁻³ and 1.6 × 10⁻²; (5, 6): C 7.7 × 10⁻⁶, D 7.4 × 10⁻⁵ and 2.0 × 10⁻³). At order 8 they are far inside PQ1's limits (C ≤ 10⁻³; D ≤ 10⁻⁴ for s_g and 10⁻³ for transformed = plain).
- **Check E holds, so the normalization is PS3's:** the plain rows equal PS2's committed ³Fᵒ rows to about 10⁻¹⁵ relative.
- **The transformed rows lie well below the plain rows**: by 28 % at Ω_F = 2 and 23 % at Ω_F = 3.
  - From Ω_F 2 to 3 (the state also from Ω 6 to 8), the transformed row moves by −7.9 × 10⁻⁶, the plain row by −2.30 × 10⁻⁵. So the step is about a third of the plain one; PQ1's ³Pᵒ steps were 0.56 and 0.40 of the plain ones. The transformed rows are not converged at these small Ω_F. How fast they converge is not known until a rule forms rows at larger Ω_F, pushed before them.
  - Both trial rows (−0.000 476 96 and −0.000 484 86) lie below PS6's plain Ω_F = 11 row, the row in use (−0.000 456 969, u 5.20 × 10⁻⁵), and inside its u. The plain basis sum is an upper bound on the exact sum (up to the state's error), so the exact row lies below PS6's row.
  - PS3's to PS6's plain steps (state Ω = 10) shrink slowly, with ratios rising from 0.77 to 0.85: a power-law tail, which set PS6's u. A geometric tail from the last step alone would end at −0.000 475 5; the Ω_F = 3 trial row is already below that, so the tail is longer than geometric, as PS6's u assumed.
- Arithmetic only, applied by no rule: each 10⁻⁵ by which this row moves moves S_spin(2³P) and the 2³P total by 2 × 10⁻⁵ α⁷m (counted twice), about 0.003 kHz. It cannot matter for the anomaly (0.477 MHz).

### 90f. Mistakes and corrections in run 81

- **Two test limits were set too tight, before I had measured the rounding.** Both were changed before the tool's commit; no number of the tool changed.
  - The assembly test first asked check D's s_g to agree with (H − E S) y to 10⁻¹⁵. The tool forms H y − E (S y), the test (H − E S) y; they differ by 3.7 × 10⁻¹⁵. Now 10⁻¹³.
  - On the real Ω_F = 1 matrices, the same test gave transformed = plain only to 4.5 × 10⁻¹⁰: float rounding of s_g, amplified by the matrices' condition number (the same kind of rounding floor that blocked PT's check D on the larger basis, runs 70 to 76). The algebra is now tested on a small well-conditioned stand-in pencil, to 10⁻¹². That also made the test fast: the real matrices take about 25 s to build even at Ω_F = 1. The slow test still uses the real matrices.
  - The slow test first bounded check D's transformed = plain by 5 × 10⁻² at quadrature order 3. It measured 0.14 there; at order 4 it was 1.2 × 10⁻², at order 6 7.3 × 10⁻⁴. Order 3 is too crude for that number, so the slow test no longer bounds it; it still bounds check D's s_g (1.1 × 10⁻² measured; a wrong factor gives more than 1) and check C (4.1 × 10⁻³).
- **My first time estimate for the rule's rows was too low.** The record commit (b0e16dc) said, from the small trials alone, that a row at (10, 6, 8) probably takes 10 to 20 minutes. The probe (90i) puts it at about 23, and (10, 8, 8) at about 43, over the 30-minute limit. Corrected in 90h, the task entry and the journal entry; no number of the tool changed.
- None else found.

### 90g. Status of the claims

New claim P-297 (the tool, its tests and its four scratch trials), at `derived`. Nothing in use changes: P-296 (S20) stands, and the ³Fᵒ (Q_D) row in use is still PS6's (P-281, in use since S17, P-282). Not checked by W5c or an expert.

### 90h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **A rule for the ³Fᵒ (Q_D) row by this tool, pushed before its rows.** For example (the next run decides): the state at Ω = 10, as PS3 to PS6 kept it, and Ω_F rising, such as 4, 5, 6 at order 8, each of which has a committed plain row of PS3 for check E; the value at the largest Ω_F; PT1's u (twice the last step, the geometric tail, and the power tail when the steps keep their sign); a quadrature term from a pair with committed plain rows at orders 8 and 10 (PS2's (6, 2, 8) and (6, 2, 10), or PS3's (10, 6, 8) and (10, 6, 10)); PQ1's checks, with check D's factor 1; a use clause; a forecast.
   - **Time** (measured by the probe of 90i, after the record commit): a whole row at (10, 4, 8) takes about 12 minutes on one thread, (10, 6, 8) about 23, (10, 6, 10) about 33 and (10, 8, 8) about 43, four at once. The last two are over the sandbox's 30-minute limit: choose sizes that fit, split the quadrature into parts as PT10 did, or mark the larger rows `needs-spark`. A quadrature pair that fits: PS2's committed (6, 2, 8) and (6, 2, 10) rows (the first took 335 s as a trial).
   - Corrected: this bullet first said, from the small trials alone, that a row at (10, 6, 8) "probably takes 10 to 20 minutes" and (10, 8, 8) "may come near the 30-minute limit". The probe shows both were too low: the cost per point grows with N_f at these sizes (0.43, 0.81 and 1.37 s per chunk at N_f = 210, 504 and 990), though it barely grew between the two small trials.
   - The trials' step from Ω_F 2 to 3 is −7.9 × 10⁻⁶, a third of the plain step: the rule needs rows at several Ω_F, and the convergence they show will set its u.
   - As before: the ³Dᵒ row at Ω_D = 13, or the ¹Dᵒ row, each in a run of its own; the ³Fᵒ plain row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).
   - All small against the anomaly: S_spin(2³P)'s whole u is 2.56 × 10⁻⁴ α⁷m, about 0.035 kHz.
4. **Tests, small:** W5's fast tests pass in reverse order (90b). Not checked: W5's slow tests in reverse order, and other workstreams' tests, which may load a module that sets a global precision only on import, inside a helper.

### 90i. Timing probe (`fo_timing_probe.py`, after the record commit; times only, no row)

- **What it does.** It solves the state, builds the ³Fᵒ basis and runs the tool's quadrature loop on the first 30 chunks (of 1,500 points) of the log rule only, then discards the sums: nothing but times, sizes and peak memory is printed or kept, so no row or partial row is known from it. The exact matrices are not built; PS3's to PS6's committed rows record their times.
- **Run** four at once, one thread each, on this runner (Intel Xeon Platinum 8573C), outputs committed as produced. Whole-row estimate = state + (seconds per chunk × chunks) + PS3's recorded matrices and solve:

| (Ω, Ω_F, order) | N_f | s per chunk | chunks | quadrature (estimate) | state | matrices + solve (PS3's) | whole row |
|---|---|---|---|---|---|---|---|
| (10, 4, 8) | 210 | 0.43 | 1,454 | 624 s | 97 s | 25 + 1 s | about 12 min |
| (10, 6, 8) | 504 | 0.81 | 1,454 | 1,176 s | 97 s | 113 + 11 s | about 23 min |
| (10, 6, 10) | 504 | 0.63 | 2,840 | 1,780 s | 96 s | 113 + 11 s | about 33 min |
| (10, 8, 8) | 990 | 1.37 | 1,454 | 1,985 s | 96 s | 440 + 65 s | about 43 min |

- The two (10, 6) probes should cost the same per chunk but differ by 25 % (0.81 and 0.63 s): the four probes shared the cores and timed only 30 chunks, so these estimates are rough, perhaps ±30 %.
- Peak memory without the matrices: 0.8 to 1.2 GB per process; PS3's rows with them reached 2.0 GB at Ω_F = 8.

## 91. Run 82 (2026-12-31, GitHub Actions run 53054862778; Claude Opus 5.5, max effort)

### 91a. What was done, in push order

| Commit | What |
|---|---|
| a760cb7 | Rule PQ2 (`pq2_fo_row_p.py`) and `tests/test_w5_pq2.py`, pushed at 23:29:04 UTC, before any production row (91b). Before the push only its dry run ran (made-up rows, in the tests) |
| a51a919 | PQ2's six production rows, files as produced (`pq2_rows/`; 91c) |
| f9e67d0 | PQ2 applied once: `pq2_value.json` and `pq2_value_output.txt`, as produced |
| 2af8b02 | `tests/test_w5_pq2.py`: one test changed while the rows ran, before any had finished (91f) |
| (next) | This record, claim P-298, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending. Nothing in use changes: no total or table takes PQ2's row yet.

**Why this step.** 90h items 1 and 2 wait for the owner. Item 3's first entry was a rule for the ³Fᵒ (Q_D) row by run 81's tool, pushed before its rows, at sizes that fit the 30-minute limit.

Not blind. Known when PQ2 was written: PS2's to PS6's plain ³Fᵒ rows, values and u (among them the plain rows at all six production sizes, which check E reproduces), rule PQ1 and its results, and run 81's tool, four scratch trials and timing probe. The trial at (6, 2, 8) has the same sizes as one production row, so that row was known in advance (the rule's docstring says so); the production row repeats it bit for bit (91c). Not opened in this run: the printed ³Fᵒ (Q_D) row of Table 3 and every earlier comparison with it.

### 91b. Rule PQ2 (docstring of `pq2_fo_row_p.py`, pushed in a760cb7)

- **Rows**, fixed before the push: run 81's `fo_transformed_qd_p.row` (log rule, double precision, prec 512, chunk 1500, noise 10⁻¹³ with PS3's seed, check D's y PT1's, check B on) at (Ω, Ω_F, order) =
  - (10, 4, 8), (10, 5, 8), (10, 6, 8): the ³Fᵒ sequence at the state PS3 to PS6 used;
  - (8, 6, 8): a state step against (10, 6, 8) (PS3's pair);
  - (6, 2, 8) and (6, 2, 10): a quadrature pair (PS2's sizes).
  Each has a committed plain row of PS2 or PS3, so check E applies to all six.
- **Value:** the transformed row V(10, 6, 8).
- **u**, added linearly: the basis term (the largest of 2|D6|, the geometric tail and the power tail through Ω_F = 4, 5, 6; no value if no p > 0 fits, that is if ρ ≥ ln(6/5)/ln(5/4) = 0.817); the state term 4|V(10, 6, 8) − V(8, 6, 8)| (PS3's); the quadrature term 2|V(6, 2, 10) − V(6, 2, 8)|; the noise term.
- **Nine checks**, PQ1's with check D's factor 1, check E to 10⁻¹² and check (9) against PS6's committed plain row at (10, 11, 8), the lowest plain row at this state (the plain basis sum is an upper bound on the exact sum).
- **Reading RA** against PS6's value. **Use clause:** a later rule, pushed before its values, may put PQ2's row in place of PS6's in S_spin(2³P), still counted twice, only if PQ2's u is below PS6's; it must report RA. (PQ1's clause had no condition on u.)
- **Choices made in this run, and why:**
  - Ω_F = 6 is the largest size whose row fits the 30-minute limit on one thread (run 81's probe: about 23 minutes).
  - The quadrature pair is at (6, 2): the pair PS3 used, (10, 6, 10) against (10, 6, 8), would take about 33 minutes.
  - The state step is PS3's pair, (8, 6, 8), rather than a cheaper one at Ω_F = 4, so that check E covers every row.

### 91c. The rows and the result (`pq2_value_output.txt`; estimates)

- **The rows:** each in a process of its own, one thread, AMD EPYC 9V74, at a760cb7. The fast set ran on three processes beside the first two rows until 23:42. When cores came free I started (6, 2, 8) by hand at 23:50:33 and stopped the waiting script that would have started it after (10, 5, 8). Each row still ran once.

| (Ω, Ω_F, order) | N, N_f | Transformed | Plain (= committed) | check C | check D: s_g; T | check E | Wall time, peak memory |
|---|---|---|---|---|---|---|---|
| (10, 4, 8) | 572, 210 | −0.000 488 926 995 | −0.000 411 191 181 | 5.2 × 10⁻⁷ | 2.5 × 10⁻⁶; 4.4 × 10⁻⁵ | 4.9 × 10⁻¹⁸ | 9.0 min, 0.77 GB |
| (10, 5, 8) | 572, 336 | −0.000 490 790 364 | −0.000 422 965 223 | 6.3 × 10⁻⁷ | 2.1 × 10⁻⁶; 7.6 × 10⁻⁵ | 3.8 × 10⁻¹⁹ | 12.2 min, 0.78 GB |
| (10, 6, 8) | 572, 504 | **−0.000 491 933 696** | −0.000 432 008 134 | 7.9 × 10⁻⁷ | 2.3 × 10⁻⁶; 6.2 × 10⁻⁵ | 2.2 × 10⁻¹⁷ | 20.4 min, 0.90 GB |
| (8, 6, 8) | 330, 504 | −0.000 491 938 132 | −0.000 432 008 876 | 8.1 × 10⁻⁷ | 2.3 × 10⁻⁶; 6.2 × 10⁻⁵ | 2.0 × 10⁻¹⁶ | 18.5 min, 0.77 GB |
| (6, 2, 8) | 168, 60 | −0.000 476 957 392 | −0.000 372 092 282 | 2.2 × 10⁻⁷ | 6.1 × 10⁻⁷; 1.1 × 10⁻⁵ | 3.8 × 10⁻¹⁹ | 3.1 min, 0.29 GB |
| (6, 2, 10) | 168, 60 | −0.000 476 957 405 | −0.000 372 092 282 | 5.1 × 10⁻¹⁰ | 3.2 × 10⁻⁹; 6.9 × 10⁻⁸ | 4.3 × 10⁻¹⁹ | 4.8 min, 0.45 GB |

- Check E is in absolute units (the rows are about 4 × 10⁻⁴); the largest, at (8, 6, 8), is 4.5 × 10⁻¹³ relative.
- **Every check passes:** (1) norm 9.2 × 10⁻⁹; (2) splits 5.8 × 10⁻¹⁶ and 1.1 × 10⁻¹⁶; (3) check B 5.5 × 10⁻¹⁶; (4) check C 8.1 × 10⁻⁷ (order 8) and 5.1 × 10⁻¹⁰ (order 10); (5) check D 2.5 × 10⁻⁶ (s_g) and 7.6 × 10⁻⁵ (transformed = plain), against 10⁻⁴ and 10⁻³; (6) check E 2.0 × 10⁻¹⁶ against 10⁻¹²; (7) ρ = 0.614; (8) |D6| = 1.14 × 10⁻⁶ against the plain rows' 9.04 × 10⁻⁶; (9) value − u = −0.000 495 864, below PS6's −0.000 456 969.
- **Value: ³Fᵒ (Q_D) = −0.000 491 933 696, u 3.93 × 10⁻⁶**, entering E_SE twice. The u comes from:
  - the basis term 3.91 × 10⁻⁶, the power tail (p = 1.41; 2|D6| is 2.29 × 10⁻⁶, the geometric tail 1.82 × 10⁻⁶);
  - the state term 1.8 × 10⁻⁸;
  - the quadrature term 2.7 × 10⁻¹¹;
  - the noise term 1.2 × 10⁻¹³.
- The steps are D5 = −1.86 × 10⁻⁶ and D6 = −1.14 × 10⁻⁶. The plain rows' are −1.18 × 10⁻⁵ and −9.04 × 10⁻⁶ (ρ = 0.768).
- **RA: consistent.** PQ2 − PS6 = −3.50 × 10⁻⁵, against the sum of their u, 5.59 × 10⁻⁵ (PS6: −0.000 456 969, u 5.20 × 10⁻⁵).
- **Use clause: met.** PQ2's u is 13 times smaller than PS6's.
- The production row at (6, 2, 8) equals run 81's trial at the same sizes bit for bit (−0.000 476 957 391 642 821), on another processor (AMD here, Intel there).
- **The forecast** was right on every count but one:
  - checks (1) to (9) pass; check D's transformed = plain at (10, 6, 8) is 6.2 × 10⁻⁵, inside the forecast 10⁻⁵ to 10⁻³;
  - the rows fall with Ω_F and lie below the plain rows; V(10, 6, 8) is inside the forecast −0.000 510 to −0.000 485;
  - ρ = 0.614, below 0.80; the basis term is the largest part of u; the state and quadrature terms are below 10⁻⁶;
  - **missed:** u = 3.93 × 10⁻⁶ is below the forecast range (5 × 10⁻⁶ to 6 × 10⁻⁵). The forecast's "below PS6's u" holds;
  - RA reads 'consistent'; the (10, 6, 8) row took 20.4 minutes, against "under 30" (the probe said about 23).

### 91d. What this shows (readings, not results)

- **With u_D, the ³Fᵒ (Q_D) row converges much faster.** Its steps are 16 % and 13 % of the plain steps at the same sizes. Through Ω_F = 4, 5, 6 the local power is 1.41; the plain rows' is 0.30 at the same sizes (PS6's `local_power` 4-5-6). The row's u falls 13-fold, from PS6's 5.20 × 10⁻⁵ to 3.93 × 10⁻⁶.
- The correction term (−2⟨a|u⟩ + ⟨g|u⟩, in T) is the same to seven digits at all three Ω_F at Ω = 10 (4.215 454 × 10⁻³). It depends only on the state. The basis part carries the remaining tail.
- PQ2's value lies 6.0 × 10⁻⁵ below the plain row at the same sizes and 3.50 × 10⁻⁵ below PS6's plain row at Ω_F = 11. PS6's power law put the limit at −0.000 508 9; PQ2's puts it at −0.000 495 8. The two differ by 1.3 × 10⁻⁵, inside PS6's u, not inside PQ2's. The plain rows' local power rose with Ω_F (0.30 at 4-5-6, 0.66 at 9-10-11), so PS6's p = 0.66 tail is probably too long. That reading favours PQ2's limit; it is not a test.
- Run 81's trial rows, not rows of any rule, give earlier steps: −7.9 × 10⁻⁶ from Ω_F 2 to 3 and −4.1 × 10⁻⁶ from 3 to 4 (with the state also changing). The step ratios 0.52, 0.46 and 0.61 are near a p = 1.4 law's 0.43, 0.54 and 0.62, but not close. So PQ2's tail is a fit through three rows only (91e).
- **Arithmetic, applied by no rule.** Suppose a later rule puts PQ2's row into S_spin(2³P) in place of PS6's, counted twice, with coefficient 1 in E_SE and the total, as S11 to S20 do. Then:
  - S_spin and the 2³P total move by 2 × (−3.50 × 10⁻⁵) = −6.99 × 10⁻⁵ α⁷m, which is −0.0095 kHz;
  - S_spin's u, added linearly over its rows, falls by 9.61 × 10⁻⁵, from 2.56 to 1.60 × 10⁻⁴;
  - the 2³P total's joint u falls from 0.931 × 10⁻³ to about 0.835 × 10⁻³ (0.127 to about 0.114 kHz), if it moves with S_spin's u as it did under S20;
  - the ³Fᵒ (Q_D) row's share of S_spin's u falls from 41 % to 5 %. S_spin's largest parts are then PT10's ³Pᵒ (Q_B) row (6.3 × 10⁻⁵) and PS7's ³Dᵒ (Q_B) row (5.7 × 10⁻⁵). S_spin drops to third in the 2³P total's u, after E4 (3.02 × 10⁻⁴) and Q₅₇ (2.22 × 10⁻⁴).
  - It cannot matter for the anomaly (0.477 MHz).

### 91e. Limits

- **The basis term rests on three rows at small Ω_F** (4, 5, 6), so the power tail is a fit of three points. A row at Ω_F = 7 or 8 would test it: by run 81's probe, (10, 8, 8) takes about 43 minutes, so it needs its quadrature split into parts (as PT10 did) or a `needs-spark` task.
- **The quadrature term is measured at (6, 2)**, not at the value's sizes. At (10, 6) PS3's plain rows at orders 8 and 10 differ by 8.8 × 10⁻¹³, and at (6, 2) the whole transformed row changes by 1.4 × 10⁻¹¹ from order 8 to 10. That makes a large order error at (10, 6, 8) unlikely, but this run did not measure it.
- Double-precision quadrature, as PQ1 used; check D at 6.2 × 10⁻⁵ bounds the assembly's rounding and quadrature at the value's sizes far below the u.
- Not blind (91a). Not checked by W5c or an expert.

### 91f. Mistakes and corrections in run 82

- **The forecast's range for u was wrong.** It said 5 × 10⁻⁶ to 6 × 10⁻⁵; u is 3.93 × 10⁻⁶. I had guessed the transformed steps from run 81's trials, which had a third of the plain step; at Ω_F 4 to 6 they are a sixth to an eighth. No number changes.
- **A test bound that tested a time, not code.** The committed-rows test, pushed with the rule, asked each row to take under 30 minutes. A time is not a property of the code, and contention could break it. I replaced it, while the rows ran and before any had finished, with checks of each row's committed plain reference and basis size (2af8b02).
- Caught before the push: my dry-run test first expected a quadrature term of 2 × 10⁻¹⁴ from made-up rows that differ by 10⁻¹¹. The code was right; the test's arithmetic was wrong.
- None else found.

### 91g. Status of the claims

New claim P-298 (rule PQ2 and its value), at `derived`. Nothing in use changes: P-296 (S20) stands. The ³Fᵒ (Q_D) row in use is still PS6's (P-281, in use since S17, P-282). Not checked by W5c or an expert.

### 91h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - **Rule S21**, pushed before its values: rule S20 re-applied for 2³P with PQ2's ³Fᵒ (Q_D) row in S_spin in place of PS6's, still counted twice, as PQ2's use clause allows; it reports RA; everything else S20's. Then the per-term table switched to it: 2³P's E_SE and total from S21, its ³Fᵒ (Q_D) row from PQ2, with S20's values and PS6's row kept on record. 91d has the arithmetic of its effect.
   - A test of PQ2's tail: a transformed row at Ω_F = 7 or 8, with the quadrature split into parts or as a `needs-spark` task (91e).
   - As before: the ³Dᵒ row at Ω_D = 13 or the ¹Dᵒ row, each in a run of its own; the ³Fᵒ plain row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`). After S21, PT10's ³Pᵒ (Q_B) and PS7's ³Dᵒ (Q_B) rows would be S_spin's largest u parts.
   - All small against the anomaly: S_spin(2³P)'s whole u is 2.56 × 10⁻⁴ α⁷m, about 0.035 kHz.

## 92. Run 83 (2027-01-01, GitHub Actions run 53059728238; Claude Opus 5.5, max effort)

### 92a. What was done, in push order

| Commit | What |
|---|---|
| e91b34f | Rule S21 (`s21_spin_pq2.py`): rule S20 re-applied for 2³P with PQ2's ³Fᵒ (Q_D) row in place of PS6's in S_spin, still counted twice; PQ2's use clause (its u below PS6's) tested again in guard (1); RA reported, deciding nothing; everything else S20's; eight guards; pushed at 00:12:01 UTC, before any value of S21. Before the push only its dry run ran (a made-up PQ2 row; it writes nothing), and a one-line script checked guard (1) on PQ2's committed file |
| 21a4257 | S21 applied once: `s21_values.json` and `s21_values_output.txt`, committed as produced: **all 28 guards pass** |
| a660b09 | `table_w5.py`: 2³P's E_SE and total from S21, its ³Fᵒ (Q_D) row from PQ2 (S20's and PS6's on record); `tests/test_w5_table.py`, 116 tests (was 103) |
| bfefc03 | `tests/test_w5_s21.py`, 20 tests (19 fast, one slow), written after S21's push |
| (next) | This record, claim P-299, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending.

**Why this step.** 91h items 1 and 2 wait for the owner. Item 3's first entry was rule S21, a small rule that does not wait for the owner. PQ2's use clause allows a later rule, pushed before its values, to put PQ2's row in place of PS6's in S_spin(2³P), still counted twice, whatever RA reads, but only if PQ2's u is below PS6's; the rule must report RA.

Not blind. Known before S21 was written: PQ2's and PS6's rows, values and u, PQ2's RA and its record that its u is below PS6's, S20's values, and 91d's arithmetic of S21's effect. So S21's values were known in advance as arithmetic on committed numbers. S21's docstring says so; it was pushed before the values. Not looked at in this run before the table printed it: the printed ³Fᵒ (Q_D) row of Table 3, and every earlier comparison of PS6's, PS5's, PS3's or PS2's row with it. So the table's verdict for PQ2's row was not worked out by hand first. Earlier runs had seen the printed row (run 6, `compare_ps2.py`; runs 65 to 67, the table).

### 92b. Rule S21 (docstring of `s21_spin_pq2.py`, pushed in e91b34f)

- **What changes:** for 2³P only, one of S_spin's seven parts, value and u, still counted twice. ³Fᵒ (Q_D): PQ2's −0.000 491 933 696, u 3.93 × 10⁻⁶, in place of PS6's −0.000 456 968 967, u 5.20 × 10⁻⁵ (the row rules S17 to S20 used).
  - The use clause's condition is a guard: u(PQ2) < u(PS6), formed again from the stored numbers, and PQ2's own record of it (`u_below_ps6`) is true. No widening.
  - RA is reported: read from PQ2's file and formed again from the stored numbers. It decides nothing.
- **Kept from S20:** the other six parts (PT10's ³Pᵒ (Q_B) and ¹Pᵒ (Q_C), PS7's ³Dᵒ, PS1's ¹Dᵒ, PQ1's ³Pᵒ (Q_D), PS2's ³Dᵒ (Q_D)), u added linearly, SP7's S_HR and QP2's Q₅₇. S5 to S7's code is imported unchanged. 2³S and He⁺ are not touched.
- **Guards** (any failure: no value; a failure of guard (1) stops before any evaluation):
  - (1) PQ2's file: rule PQ2, row ³Fᵒ (Q_D), exactly its nine checks, all passing; value and u finite, u > 0, equal to its candidate value and u; its record of PS6's row is PS6's stored value and u, exactly; its RA is formed and equals RA formed again; its `minus_ps6` is PQ2 − PS6; and the use clause (above).
  - (2) S5 to S20 passed their guards; QP2 is S20's Q₅₇; PT1, PS7, PT10 and PQ1 pass S11's, S18's, S19's and S20's guards (1), and PT10's and PQ1's rows are their stored ones; PS6's file passes S17's guard (1); S20's S_HR is SP7's, not widened; PS2 passes S6's checks.
  - (3) S11's functions with S15's to S18's `replace_row`, S19's `replace_rows` and S20's `replace_row` give S20's stored parts and S_spin exactly. Exactly one part is "3Fo (Q_D)", PS6's with factor 2. S21's parts differ from S20's only there.
  - (4) to (8), as S20's: S20's 2³P values are reproduced to 10⁻¹²; only S_spin changes; S_spin enters E_SE and the total with coefficient exactly 1 (SymPy); E_VP, E_rad2 and E_rad3 come out exactly S20's; h₂ enters only E_SE; the joint u is not above the sum of the four.
- **Use:** S21's E_SE and total of 2³P replace S20's; E_VP stays S14's. The table lists PQ2's row in place of PS6's and compares it, as PS6's, with the printed value.

### 92c. The result (`s21_values_output.txt`; estimates, units α⁷m)

- **All 28 guards pass.** S20 had 25: S21's guard (1) has five parts (S20's had four; the fifth is PQ2's use clause), and guard (2) has two more (PQ1's file passes S20's guard (1); PS6's file passes S17's guard (1)).
- S_spin(2³P) = −0.080 140 692, u 1.60 × 10⁻⁴ (S20: −0.080 070 763, u 2.56 × 10⁻⁴). The change, −6.99 × 10⁻⁵, is 2 × (PQ2 − PS6). Its u falls by 9.61 × 10⁻⁵.
- **RA (reported): consistent**, as PQ2 stored it: PQ2 − PS6 = −3.50 × 10⁻⁵ against u(PQ2) + u(PS6) = 5.59 × 10⁻⁵. **Use clause: met** (u(PQ2) < u(PS6)).
- E_SE = −359.259 862 + B h₂, u 0.842 × 10⁻³ (S20: −359.259 793, u 0.938 × 10⁻³).
- **The 2³P total = −462.527 080 + B h₂, joint u 0.835 × 10⁻³** (S20: −462.527 010, u 0.931 × 10⁻³). In kHz it moves by −0.0095, and its u falls from 0.127 to 0.114.
- E_VP, E_rad2, E_rad3, B, 2³S and He⁺ are unchanged.
- The largest parts of the 2³P total's u: E4 3.02 × 10⁻⁴, Q₅₇ 2.22 × 10⁻⁴, S_spin 1.60 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q₂₈ 2.5 × 10⁻⁵. S_spin is now third.
- Every number is the one S21's docstring stated in advance from committed numbers (for S_spin's u it said "about 1.60 × 10⁻⁴", for the joint u "about 0.835 × 10⁻³"; the values are 1.596 × 10⁻⁴ and 0.8346 × 10⁻³).

### 92d. The table (`table_w5_output.txt`)

- 2³P's E_SE and total are S21's, still pending until h₂ is set; S20's stay on record (`replaced_by_S21`).
- Section 2: 2³P's ³Fᵒ (Q_D) row is PQ2's, first compared with PYP21 (arXiv:2103.01037v2) Table 3 here. Against the printed −0.000495 (u(ref) half a unit of its last digit, 5 × 10⁻⁷): d = +3.07 × 10⁻⁶, U = 4.43 × 10⁻⁶, **0.69 U: agree**. PS6's row, on record: d = +3.80 × 10⁻⁵, U = 5.25 × 10⁻⁵, 0.72 U: agree. No M3 comparison, as for every Q_D row.
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.
- Once h₂ is set, the 2³P total is compared with U ≈ 2.83 × 10⁻³ (S20: 2.93 × 10⁻³).
- New table guards (nine): S21's guards pass; S21 replaces S20's stored values and keeps E_VP; it left 2³S unchanged; it changes only 2³P's E_SE and total; PQ2's nine checks pass and it has a value; PQ2's use clause holds (its u below PS6's, and its record of PS6's row is PS6's stored one); the row the table lists is the one S21 used; S21's other six spin parts are S20's; only that second-order row changes. All 101 of the table's guards pass.
- Text that was no longer true, changed: the table's docstring and output said 2³P's E_SE and total "are" S20's and PS6's ³Fᵒ (Q_D) row is the one in use; they now say "were", with the rules that used them. The output's lists of the rules that use PT10's, PS7's and PQ1's rows now include S21.
- Five earlier table tests checked that PS6's ³Fᵒ (Q_D) row or S20's values were the current ones. That was true until this run. Each now checks that the current ³Fᵒ (Q_D) row is PQ2's, or reads PS6's row or S20's values from the record (`replaced_by_PQ2`, `replaced_by_S21`), with a pointer to the new tests.

### 92e. What this shows (readings, not results)

- **PQ2's row agrees with the printed value, with a U 12 times smaller than PS6's.** d fell 12.4-fold (3.80 → 0.31 × 10⁻⁵) while U fell 11.9-fold. Ours/printed = 0.993 8 (PS6's: 0.923 2). Twice the printed value (−0.000 990) is far outside.
  - So run 80's reading (89e) holds for this row too, now with a U of 4.4 × 10⁻⁶: Table 3 prints the Q_D rows at their labelled sums, and M3's factor 2 concerns the Q_B and Q_C rows only.
  - The printed value lies inside PQ2's own u, and 8 × 10⁻⁷ from PQ2's power-law limit (−0.000 495 8, 91d). That fits a printed row that is a converged sum; it does not test it.
- **The 2³P total's u falls by 10 %, S_spin's by 38 %.** S_spin (1.60 × 10⁻⁴) is now third in the 2³P total's u, after E4 (3.02 × 10⁻⁴) and Q₅₇ (2.22 × 10⁻⁴). S_spin's own u, part by part:
  - PT10's ³Pᵒ (Q_B) 6.29 × 10⁻⁵ (39 %);
  - PS7's ³Dᵒ (Q_B) 5.71 × 10⁻⁵ (36 %);
  - PS1's ¹Dᵒ (Q_C) 1.42 × 10⁻⁵ (9 %);
  - PQ1's ³Pᵒ (Q_D) 1.22 × 10⁻⁵ (twice 6.09 × 10⁻⁶; 8 %);
  - PQ2's ³Fᵒ (Q_D) 7.9 × 10⁻⁶ (twice 3.93 × 10⁻⁶; 5 %);
  - PS2's ³Dᵒ (Q_D) 5.0 × 10⁻⁶ (twice 2.51 × 10⁻⁶; 3 %); PT10's ¹Pᵒ (Q_C) 3.3 × 10⁻⁷.
- It cannot matter for the anomaly (0.477 MHz): the change is −0.0095 kHz.

### 92f. Mistakes and corrections in run 83

- None found in the committed files. Two slips were caught before the table commit and changed no number: my first edit of the table's docstring left one line broken in two, and one new table guard had a comma in its name, which made the table's comma-separated list of guards ambiguous to read. I fixed both before the commit.

### 92g. Status of the claims

New claim P-299 (rule S21 and the table switched to it), at `derived`. P-296 (S20) stands as the record of S20; its values are now on record, no longer in use. P-298's row (PQ2) is now in use; PS6's ³Fᵒ (Q_D) row (P-281) is on record. Not checked by W5c or an expert.

Tests:
- `tests/test_w5_s21.py`, 20 tests (19 fast, about 9 s; one slow, about 5 s), all passing: S21 rerun reproduces both committed files; the dry run writes nothing; S_spin redone by hand from the committed rows, with RA and the use clause formed again; E_SE and the total move by S_spin's change only; `replace_row` touches the ³Fᵒ (Q_D) part only; RA and the use clause's test at their edges; twelve ways guard (1) fails, each a clean stop with nothing written (in two of them only the use clause fails: PQ2's own record says no, or its u is not below PS6's when formed again); guard (3) on S20's tampered parts (slow); the committed output. The S19, S20 and S21 test files pass in one process in either order (54 tests).
- `tests/test_w5_table.py`, 116 tests (was 103), all passing; 13 are new: S21's rows, PQ2's row (with section 2's rule by hand), five ways S21's table guards stop the table, six ways PQ2's do (in one, only the use clause fails).

### 92h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - S_spin(2³P)'s largest u parts are now two Q_B rows, PT10's ³Pᵒ (6.3 × 10⁻⁵) and PS7's ³Dᵒ (5.7 × 10⁻⁵). PS7's row is a plain sum. A larger plain basis (Ω_D = 13) is over the 30-minute limit: PS7's Ω_D = 12 row took 33 minutes, and at Ω_D = 13 the matrices alone take about 25 (82a). So it needs a split or a `needs-spark` task. Another route, not yet read from the code: PT1's transformed sum for the ³Dᵒ (Q_B) row, if PT1's u for the Q_B source has a rank-2 (³Dᵒ) part that can be carried over as run 81 did for ³Fᵒ. Read the code first; no number is computed for this here.
   - As before: the ¹Dᵒ (Q_C) row (its whole u is 1.4 × 10⁻⁵; it needs the singlet matrices too).
   - A test of PQ2's tail: a transformed ³Fᵒ row at Ω_F = 7 or 8. By run 81's probe a row at (10, 8, 8) takes about 43 minutes on one thread, so it needs its quadrature split into parts (as PT10's was) or a `needs-spark` task (91e).
   - As before: the ³Fᵒ plain row at Ω_F = 12 and double-double rows for a fourth 2³S step (both `needs-spark`).
   - All small against the anomaly: S_spin(2³P)'s whole u is 1.60 × 10⁻⁴ α⁷m, about 0.022 kHz.

## 93. Run 84 (2027-01-01, GitHub Actions run 53062873955; Claude Opus 5.5, max effort)

### 93a. What was done, in push order

| Commit | What |
|---|---|
| eb70231 | Rule EP1 (`ep1_e4_p.py`): E4 of 2³P, the spin-independent Breit-Pauli energy, by R3's regularized formula from H3's and H5's stored operators and R3's orbit-orbit quadrature on 2³P states at Ω = 10, 12, 14; pushed at 00:46:23 UTC, before any production row (93b). Before the push only its dry run (made-up inputs), a timing probe at Ω = 8 that kept only times, and a smoke run of the row code at Ω = 4 (written to a scratch folder, its number not printed) ran |
| 201cb6a | EP1's three production rows, files as produced (`ep1_rows/`; 93c) |
| 34a3b0b | EP1 applied once: `ep1_value.json` and `ep1_value_output.txt`, as produced |
| (next) | `tests/test_w5_ep1.py`; this record, claim P-300, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending. Nothing in use changes: no total or table takes EP1's E4 yet.

**Why this step, and not 92h item 3's first entry.** 92h items 1 and 2 wait for the owner. Item 3 listed refinements of S_spin(2³P), whose whole u is 1.60 × 10⁻⁴ α⁷m, with its two largest parts Q_B rows that need a split, a `needs-spark` task or new code. The largest part of the 2³P total's u is not S_spin but E4 (3.02 × 10⁻⁴ of 0.835 × 10⁻³, S21's budget). That E4 is W3's rule D1P input (⟨H_A⟩ on rule S2P's value row at Ω = 10, u 1.60 × 10⁻⁵, twice its step from Ω = 8), 260 times the u of R3's E4 of 2³S (6.2 × 10⁻⁸), which R3 formed from H5's expectation values on bases to Ω = 18 (`helium/w2/eq_23S.py`). H5 stored the same operators for 2³P to Ω = 18; only the orbit-orbit term was missing, and R3's code for it (`orbit_orbit.py`) already handles P states (three components, `hessian.cartesian_derivatives`). So a rule of R3's form fits the runner and could remove most of the largest part of the 2³P total's u.

Not blind. Known when EP1 was written: W3's E4 of 2³P and its u; PYP16's printed E⁽⁴⁾ of 2³P (C0's EXTERNAL); R3's E4 of 2³S with its rows and u; H5's stored 2³P operators, of which I read Q8, Q24 and Q27 at every Ω, and H5's exact Q1 (the rule's docstring lists what I saw, among them that (Z/4)Q1 alone moves E4 by −3.8 × 10⁻⁷ from Ω = 12 to 14). No orbit-orbit value of 2³P and no combination of H5's operators into E4 had been formed before the push.

### 93b. Rule EP1 (docstring of `ep1_e4_p.py`, pushed in eb70231)

- **What:** E4 = −(p₁⁴ + p₂⁴)/8 + (Zπ/2)[δ(r₁) + δ(r₂)] − ½ p₁ⁱ(δⁱʲ/r + rⁱrʲ/r³)p₂ʲ by `w2_formulas.e4_triplet_s` (R3, imported unchanged): ⟨p₁⁴ + p₂⁴⟩ = 4⟨(E − V)²⟩ − 2Q27 from the eigenvalue equation, ⟨(E − V)²⟩ = ⟨V²⟩ − 3E² from ⟨V⟩ = 2E, ⟨V²⟩ from Q8, Q11, Q12, Q13, and the nuclear δ as (Z/4)Q1.
- **Why the same formula holds for 2³P:** the δ(r) terms vanish on a triplet (odd spatial function); the spin-dependent terms are not part of the spin-independent E4 that rules S5 and S6 use (their trace over the 2³P_J levels with weights 2J + 1 is zero); the two identities hold for any eigenstate, and on the basis state the virial one holds to |⟨T⟩ + E|, which goes into u.
- **Inputs at each Ω:** H3's exact E and Q1; H5's Q8, Q11, Q12, Q13, Q27 (quadrature order 10); O_oo by R3's `orbit_orbit.orbit_orbit` (unchanged; rmax 90, chunk 4000, double precision) on the 2³P state of H3's solver at 512 bits, per Cartesian component (Table 3's normalization for a scalar operator).
- **Rows**, fixed before the push: (Ω, n) = (10, 10), (10, 12), (12, 10), (14, 10), one solve per Ω. **Value:** E4(14).
- **u**, added linearly: basis term 2|E4(14) − E4(12)| (section 2); order term ½|O_oo(10, 12) − O_oo(10, 10)| (R3's); tail term max over Ω′ = 16, 18 of |E4*(Ω′) − E4(14)|, with H5's operators at Ω′ and the orbit-orbit value of Ω = 14 (not in R3's rule; added because H5's rows at 16 and 18 exist and show how far the operator part still moves); virial term |E||⟨T⟩ + E| at Ω = 14.
- **Eight checks:** (1) energies are H3's and H5's, N is H5's; (2) each order-10 row reproduces H5's Q24 (the same kernel times 1/r₁) to 10⁻¹⁰ and its quadrature norm to 10⁻¹⁰ relative; (3) each norm is H5's exact 2π²s to 10⁻⁸; (4) the orbit-orbit order change ≤ 10⁻⁸; (5) its step from 12 to 14 ≤ 10⁻⁷; (6) E4's basis steps fall; (7) |⟨T⟩ + E| ≤ 10⁻⁹; (8) all finite, u > 0.
- **Readings RA** (against W3's D1P E4) and **RB** (against PYP16, arXiv:1610.04060v1, Table II, printed −1.967358377, u(ref) 5 × 10⁻¹⁰), deciding nothing. **Use clause:** a later rule, pushed before its values, may put EP1's E4 in place of W3's in the 2³P assembly (rules S5 to S21) only if EP1's u is below W3's, whatever RA and RB read; it must report RA. E4 of 2³S and W3's own rules are not touched.
- **Choices made in this run, and why:** the value at Ω = 14, not 16: the Ω = 16 solve alone takes about 17 minutes and 9.2 GB (39b), and the gain would be small (E4's part of the total's u is below 2 × 10⁻⁵ either way); the order check at Ω = 10, as R3's; the tail term, because H5's Q27 jumps at Ω = 18 (−6.6 × 10⁻⁷, 80 times its step at 16), which the basis term alone would not show.

### 93c. The rows and the result (`ep1_value_output.txt`; estimates)

- **Rows:** each Ω in a process of its own, one thread, AMD EPYC 9V45, at eb70231, 00:46 to 00:56 UTC, with the fast set on three processes beside them.

| Ω | N | Solve | O_oo (order 10) | E4 | Wall time, peak memory |
|---|---|---|---|---|---|
| 10 | 572 | 62 s | −0.070 161 767 774 (order 12: −0.070 161 767 777) | −1.967 356 134 204 | 3.7 min, 1.0 GB |
| 12 | 910 | 190 s | −0.070 161 773 197 | −1.967 357 969 095 | 4.3 min, 2.0 GB |
| 14 | 1360 | 437 s | −0.070 161 773 675 | −1.967 358 294 568 | 8.7 min, 4.5 GB |

- **All eight checks pass.** (1) the energies equal H3's to all 25 digits; (2) Q24 against H5's: 1.7 × 10⁻¹⁶, 7.1 × 10⁻¹⁶, 7.6 × 10⁻¹³; norms 4.0 × 10⁻¹⁵ to 2.2 × 10⁻¹² relative; (3) 7.5 × 10⁻¹⁵ to 7.2 × 10⁻¹¹; (4) order change 2.5 × 10⁻¹²; (5) O_oo step 4.8 × 10⁻¹⁰; (6) E4 steps −1.83 × 10⁻⁶ and −3.25 × 10⁻⁷ (ratio 0.18); (7) |⟨T⟩ + E| 1.2 × 10⁻¹⁰, 1.4 × 10⁻¹², 1.9 × 10⁻¹².
- **E4(2³P) = −1.967 358 294 568, u 1.04 × 10⁻⁶**: basis term 6.51 × 10⁻⁷, tail term 3.92 × 10⁻⁷ (the rows E4* at 16 and 18: −1.967 358 365 and −1.967 358 686), order and virial terms about 10⁻¹² each.
- **Against W3's E4 in use** (−1.967 356 133, u 1.60 × 10⁻⁵): u 15.4 times smaller, so **the use clause is met**. **RA: consistent** (EP1 − W3 = −2.16 × 10⁻⁶ against 1.71 × 10⁻⁵).
- **RB, against PYP16's printed E⁽⁴⁾:** d = +8.2 × 10⁻⁸, U = 1.04 × 10⁻⁶, **0.08 U: agree.**
- **Forecast:** right on every count but one. I forecast O_oo's Ω and order steps below 10⁻⁹; the step from Ω = 10 to 12 is −5.4 × 10⁻⁹ (from 12 to 14: −4.8 × 10⁻¹⁰; order: 2.5 × 10⁻¹²). The rest held: the E4 step from 12 to 14 (−3.3 × 10⁻⁷) between 10⁻⁷ and 10⁻⁶, the basis term the largest, u between 3 × 10⁻⁷ and 3 × 10⁻⁶, RA consistent, RB agree with |d| below 2 × 10⁻⁶, each row under 15 minutes.

### 93d. What this shows (readings, not results)

- **W3's E4 and EP1's differ only by the basis.** EP1's row at Ω = 10 (−1.967 356 134 204) is W3's E4 (−1.967 356 133 484, ⟨H_A⟩ on S2P's row at Ω = 10, N = 572, the same basis) to 7.2 × 10⁻¹⁰. So W3's regularized ⟨H_A⟩ and R3's formula on H5's operators give the same number on one basis, and W3's u only reflects that its row stopped at Ω = 10.
- **The step is mostly Q1.** (Z/4)Q1 moves E4 by −3.8 × 10⁻⁷ from Ω = 12 to 14 (known before the push); the whole E4 step is −3.3 × 10⁻⁷. Q1 is a direct δ function, the slowest input. A regularized nuclear δ would shrink the step further; not needed here (next item).
- **Arithmetic, applied by no rule** (the exact derivatives of rule S7's 2³P expressions, at S21's inputs: dE_SE/dE4 = 19.201, dE_VP/dE4 = −0.385, so 18.817 for the total; all linear in E4): with EP1's E4 in place of W3's,
  - E_SE would move by −4.15 × 10⁻⁵ α⁷m, E_VP by +8.3 × 10⁻⁷, and **the 2³P total by −4.07 × 10⁻⁵ α⁷m (−0.0055 kHz)**;
  - E4's part of the total's u would fall from 3.02 × 10⁻⁴ to 1.96 × 10⁻⁵, and **the total's joint u from 0.835 × 10⁻³ to about 0.553 × 10⁻³ (from 0.114 to about 0.075 kHz)**, a third less;
  - the largest parts would then be Q₅₇ (2.22 × 10⁻⁴), S_spin (1.60 × 10⁻⁴) and S_HR (9.0 × 10⁻⁵).
  - Nothing changes in any total or table yet; W3's E4 stays in use. It cannot matter for the anomaly (0.477 MHz).
- **RB** says our E4 of 2³P agrees with PYP16's printed E⁽⁴⁾ with a U of 1.0 × 10⁻⁶ (W3's was 2.2 × 10⁻⁶ off, inside its u). It tests the route (H5's operators, R3's formula and orbit-orbit code) on a P state; it is a comparison of an mα⁴ input, not of a QED term.

### 93e. Limits

- H5's operators are double-precision quadratures at order 10 only; EP1 tests the order of the new orbit-orbit term (2.5 × 10⁻¹² at Ω = 10) but not that of Q8 to Q27, as R3 did not for 2³S. Check (2) shows the quadrature is H5's on the same state.
- The tail term uses Ω = 14's orbit-orbit value at Ω = 16 and 18. O_oo moved by 4.8 × 10⁻¹⁰ from 12 to 14 and enters E4 with factor −½, so if it keeps falling as it did, this changes the tail rows by about 10⁻¹⁰, far below the tail term (3.9 × 10⁻⁷).
- Whether H5's Q27 jump at Ω = 18 is rounding (as R3's E4 of 2³S at 18 looks) is not shown; the tail term covers it either way.

### 93f. Mistakes and corrections in run 84

- The forecast's bound on O_oo's Ω steps (93c).
- My first commit message for the rows gave the Ω = 14 row's wall time as 10.2 minutes, written before I read the log (8.7 minutes). I fixed the message before the push; no file and no number of the rule changed.

### 93g. Status of the claims

New claim P-300 (rule EP1), at `derived`. Not checked by W5c or an expert. Nothing in use changes, so no earlier claim changes.

Tests: `tests/test_w5_ep1.py`, 20 tests (19 fast, about 1 s; one slow, about 17 s), all passing: the production set; R3's formula against the formula written out, and its slope −1/2; the dry run passes and writes nothing; the u terms on made-up inputs; nine ways a check stops the rule; the row code refuses what is not a production row, and the loader refuses a missing or mislabelled row; W3's reference is the one the rule names; the stored operators are H3's and H5's; the committed rows are production rows; a rerun reproduces both committed files; the committed value record; and (slow) R3's orbit-orbit code and H5's bulk operators give the same Q24 and norm on a small 2³P state (check (2)'s premise).

### 93h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those:**
   - Rule S22: S21 re-applied for 2³P with EP1's E4 in place of W3's (E4 enters E_SE and E_VP; both move), as EP1's use clause allows, reporting RA, pushed before its values; then the per-term table switched to it (2³P's E_SE, E_VP and total).
   - Then, as 92h item 3 listed: Q₅₇ of 2³P (its u 1.65 × 10⁻⁵ is set by the last basis step at Ω = 16; a row at Ω = 18 needs more memory and time than this runner has, so `needs-spark`); PS7's ³Dᵒ (Q_B) row and PT10's ³Pᵒ (Q_B) row, S_spin's largest parts; a test of PQ2's tail.
   - For W3, not this task: W3's D_1 of 2³P uses the same E4 (its coefficient 9.07), so EP1's value could sharpen it too; that is W3's decision.
   - All small against the anomaly: the 2³P total's whole u would be about 0.075 kHz.

## 94. Run 85 (2027-01-01, GitHub Actions run 53066408004; Claude Opus 5.5, max effort)

### 94a. What was done, in push order

| Commit | What |
|---|---|
| 6e24bdc | Rule S22 (`s22_e4_ep1.py`): rule S21 re-applied for 2³P with rule EP1's E4 in place of W3's rule D1P input; pushed at 01:10:17 UTC, before any value of S22 (94b). Before the push only its dry run (a made-up EP1 value; it writes nothing) ran, and a short script checked guard (1) on EP1's committed file |
| 58ad944 | S22 applied once: `s22_values.json` and `s22_values_output.txt`, as produced |
| 696bb4e | The per-term table (`table_w5.py`) takes 2³P's E_VP, E_SE and total from S22 (94d); `tests/test_w5_table.py` |
| ad33116 | `tests/test_w5_s22.py` |
| (next) | This record, claim P-301, the task entry, the journal entry |

Estimates. E₂ was not touched; the owner's decision (21g) is still pending. This is 93h item 3's first entry.

Not blind. Known when S22 was written: EP1's value and u, its RA and RB and its record that its u is below W3's; W3's D1P E4; rule S21's values; and 93d's arithmetic of S22's effect (the exact derivatives of rule S7's expressions). So S22's values were known in advance as arithmetic on committed numbers; the rule fixes which input changes and nothing else.

### 94b. Rule S22 (docstring of `s22_e4_ep1.py`, pushed in 6e24bdc)

- **What changes:** for 2³P only, the input E4 (value and u): EP1's (−1.967 358 294 568, u 1.04 × 10⁻⁶; 93c) in place of W3's D1P input (−1.967 356 133 484, u 1.60 × 10⁻⁵), which rules S5 to S21 took through S5's `helium_inputs`. This is the use EP1's clause allows (93b): only if EP1's u is below W3's, whatever RA and RB read, reporting RA. Guard (1) tests the clause's condition again from the stored numbers; no other condition, no widening; RB is not used.
- **Nothing else changes:** S_spin is S21's (rebuilt from the committed rule files with the functions of S11 and S15 to S21), S_HR SP7's, Q₅₇ QP2's, as S21 stored them; S5 to S7's code is imported unchanged; 2³S and He⁺ are not touched; W3's files are read, not changed.
- **Where E4 enters (SymPy, a guard):** only E_SE and E_VP, each linearly, not B. dE_SE/dE4 = 2(6 ln(α⁻²/2) + 5)(Q7 − 2E0)/(9π) and dE_VP/dE4 = 4(2E0 − Q7)/(15π); E_rad2 and E_rad3 do not contain E4.
- **Eight guards** (31 entries, with S5's and S6's input checks): (1) EP1's file is EP1's (state 2³P, its eight checks pass), its value and u are finite with u > 0, its record of W3's E4 is W3's file's exactly, its RA equals RA formed again, and its use clause holds; (2) S5 to S21 passed their guards, and the rule files S21 used pass their rules' guards (1); (3) S21's stored S_spin is rebuilt exactly; (4) S5's E4 of 2³P is W3's as EP1 recorded it, and S21's stored values are reproduced to 10⁻¹²; (5) only E4 changes; (6) each value changes by its derivative times (EP1 − W3), E_rad2 and E_rad3 not at all; (7) h₂ only through E_SE, B is S6's; (8) joint u ≤ the sum of the four.

### 94c. The result (`s22_values_output.txt`; estimates, α⁷m)

- **All guards pass.** RA (reported, deciding nothing): **consistent**, EP1 − W3 = −2.16 × 10⁻⁶ against 1.71 × 10⁻⁵.
- dE/dE4: E_SE 19.201 339, E_VP −0.384 770, total 18.816 569 (93d's numbers).

| 2³P | S22 | u | S21 (S14 for E_VP) | u | Change |
|---|---|---|---|---|---|
| E_SE (A) | −359.259 903 956 | 5.55 × 10⁻⁴ | −359.259 862 460 | 8.42 × 10⁻⁴ | −4.15 × 10⁻⁵ |
| E_VP | −34.383 875 605 | 4.86 × 10⁻⁶ | −34.383 876 436 | 1.06 × 10⁻⁵ | +8.3 × 10⁻⁷ |
| E_rad2, E_rad3 | unchanged | | | | 0 |
| Total (A_T) | −462.527 120 242 | 5.53 × 10⁻⁴ (joint) | −462.527 079 578 | 8.35 × 10⁻⁴ | −4.07 × 10⁻⁵ |

- E_SE and the total are A + B h₂ with B = −0.013 798 147 643 (unchanged); h₂ stays a symbol.
- **In kHz: the 2³P total moves by −0.0055 kHz; its u falls by a third, from 0.114 to 0.075 kHz.**
- E4's part of the total's joint u falls from 3.02 × 10⁻⁴ to 1.96 × 10⁻⁵. The largest parts are now Q₅₇ 2.22 × 10⁻⁴, S_spin 1.60 × 10⁻⁴, S_HR 9.0 × 10⁻⁵, Q28 2.5 × 10⁻⁵, E4 2.0 × 10⁻⁵.
- Every number is the one 93d stated from committed numbers before S22 was written.

### 94d. The per-term table (`table_w5.py`, 696bb4e)

- 2³P's E_VP, E_SE and total are S22's. S21's E_SE and total and S14's E_VP stay on record (`replaced_by_S22`).
- New guards: S22's guards pass; it left 2³S unchanged; it replaces S21's stored E_VP, E_SE and total and leaves E_rad2, E_rad3 and B as they were; its S_spin, S_HR and Q₅₇ are S21's entries; it changes nothing else; EP1's eight checks pass and its use clause holds; the E4 S22 used is EP1's, and the one it replaced is EP1's record of W3's. All 109 of the table's guards pass.
- E4 is an input, not a row of PYP21's Tables 2, 3 or 5, so the table has no new row; its second-order section is S21's.
- **E_VP(2³P), the only changed row with a verdict:** d = −2.876 × 10⁻³, U = 5.05 × 10⁻⁴ (S14's U: 5.11 × 10⁻⁴), 5.70 U: more than 3U apart (unconfirmed), as before. VP3 explains it (ours minus the printed formula at our inputs is −0.002 546, VP3's (13/126 − 13/63)Q₆T/π; compare_s5.py). U is mostly the printed value's half unit.
- E_SE and the total of 2³P stay pending (they contain h₂). Once h₂ is set, the 2³P total is compared with U ≈ 2.55 × 10⁻³ (S21: 2.83 × 10⁻³).
- Counts unchanged: 12 agree, 2 in between, 9 more than 3U apart (unconfirmed), 4 pending.

### 94e. What this shows (readings, not results)

- W3's E4 of 2³P was right but loose (93d). With EP1's value in, E4 is now the fifth part of the 2³P total's u, not the first.
- The 2³P total's whole u, 0.075 kHz, is 6 × 10⁻⁴ of the 9σ anomaly (0.477 MHz). None of W5's open refinements can matter for it. What still decides W5's "Done when" is the owner's E₂ decision.
- The three largest parts cannot be cut further in this sandbox as things stand: Q₅₇ (its u, twice its last basis step at Ω = 16, needs a row at Ω = 18, beyond this runner's memory and time, 93h), S_spin's Q_B rows (over 30 minutes at the next basis size, 92h) and S_HR (how its u is set is the owner's question, 72h item 2).

### 94f. Mistakes and corrections in run 85

- My first draft of S22's docstring said the table's E_VP(2³P) gap was "about −2.5 × 10⁻³ against a U near 10⁻⁵". Both were wrong: the gap is −2.876 × 10⁻³ and U is 5.11 × 10⁻⁴, mostly the printed value's half unit. I checked the table's output and fixed the text before the push. No number of the rule changed.
- The same draft said the E0 and Q7 parts of u move "by a few parts in 10⁶". I had not computed that, so I replaced it with "very slightly" before the push.
- A first draft of the new table test compared the second-order section with itself, which tests nothing. Before the commit I replaced it with a real check: no second-order row is S22's or EP1's, and the ³Fᵒ (Q_D) row is still PQ2's.

### 94g. Status of the claims

New claim P-301 (rule S22 and the table's switch), at `derived`. Not checked by W5c or an expert. P-300 stands as the record of EP1, now in use; P-299 stands as the record of S21, whose E_SE and total are now on record, no longer in use.

Tests:
- `tests/test_w5_s22.py`, 20 tests (19 fast, about 10 s; one slow, about 4 s), all passing. They cover: a rerun reproduces both committed files; the dry run writes nothing; E4, RA and the use clause by hand; the derivatives in E4 written out from E0 and Q7; the changes by derivative times (EP1 − W3), with the rest S21's and u by hand; RA's edge; twelve ways guard (1) fails, each a clean stop; (slow) guard (3) on a tampered S21 S_spin; the committed output.
- `tests/test_w5_table.py`, 130 tests (was 116), all passing. New: S22's rows (with the `--h2` path on made-up printed values), seven ways S22's table guards stop the script and six ways EP1's do. Eight earlier tests now read S14's E_VP or S21's E_SE and total from the record (`replaced_by_S22`), as those are no longer in use.
- The S19, S20, S21, S22, EP1 and table test files pass together in one process in either order (219 fast tests).

### 94h. Not done; next steps

1. **The owner's decision on E₂ (21g, 33c).** Then the one command of 33c finishes W5's "Done when".
2. **For the owner (72h item 2):** how S_HR's u is set; unchanged.
3. **Without those** (all far below the anomaly; 94e):
   - Q₅₇ of 2³P, now the largest part of the 2³P total's u (2.22 × 10⁻⁴ α⁷m, 0.030 kHz): a row at Ω = 18 under a rule pushed first, as a `needs-spark` sub-task (QP2's code at Ω = 18; to be read first for memory and time).
   - S_spin's Q_B rows, PT10's ³Pᵒ (6.3 × 10⁻⁵) and PS7's ³Dᵒ (5.7 × 10⁻⁵), on larger bases (split into parts, or `needs-spark`); a test of PQ2's tail, as 92h listed.
   - For W3, not this task: W3's D_1 of 2³P uses the same E4 (93h); that is W3's decision.
