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
