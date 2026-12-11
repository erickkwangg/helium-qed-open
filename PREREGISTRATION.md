# Preregistration (draft v0.1)

**Status:** draft, not yet registered (2026-12-11). Post this on OSF Registries before any milestone produces results. Setup and tool-building may start earlier. After registration, every change goes in [DEVIATIONS.md](DEVIATIONS.md) before it takes effect.

## Title

Verification-first computational physics with AI agents: (1) an independent, machine-checked recomputation of the mα⁷ QED correction behind helium's 9σ ionization-energy anomaly; (2) a computer-assisted attempt to prove that the spin-2 AKLT model on the square lattice is gapped.

## People

| Role | Name |
|---|---|
| Principal investigator, responsible author | [NAME, AFFILIATION, ORCID] |
| Expert collaborator, helium (precision QED) | [TBD] |
| Expert collaborator, AKLT (finite-size criteria) | [TBD] |

AI systems are tools, not authors. See [POLICIES.md](POLICIES.md).

## 1. Background

### Helium

- Clausen et al. (2025) measured the ionization energy of metastable helium (2³S₁). It differs from the most precise QED prediction by 0.477(52) MHz, a 9σ disagreement, and the theory uncertainty dominates. A 2026 Rydberg-state theory paper confirms the disagreement.
- The prediction rests on the first complete mα⁷ calculation for helium's triplet states (Patkóš, Yerokhin & Pachucki 2021). That calculation agrees with the measured 2³S–2³P transition (using the nuclear charge radius from muonic helium) but disagrees by more than 10σ for transitions to the 3D states.
- The singlet 2¹S₀ ionization energy agrees with theory (Clausen et al. 2021). The 2³S₁ offset is nearly the same in ³He and ⁴He, which points away from nuclear effects.
- Yerokhin, Patkóš & Pachucki (2022) found an inconsistency between Zα-expansion and all-order calculations of ionization energies of helium-like ions, which they suggest might be related to the helium discrepancy.
- Cong et al. (Phys. Rev. D, 2026) find a single new boson strongly disfavored as the explanation, except possibly a light scalar. A 2026 review names an unidentified problem in the mα⁷ theory as the likeliest cause.
- To our knowledge, no independent recomputation of the mα⁷ correction exists.

### AKLT

- Affleck, Kennedy, Lieb & Tasaki (1987–88) conjectured spectral gaps for their two-dimensional valence-bond-solid models.
- The spin-3/2 honeycomb model was proved gapped in 2019–20 (Lemm, Sandvik & Wang; Pomata & Wei) by combining a finite-size criterion with a certified gap for a finite cluster.
- Guo, Pomata & Wei (Phys. Rev. Research, 2021) proved gaps for two other uniformly spin-2 lattices and gave a conditional criterion for the square lattice, but the finite cluster it requires needed more memory than they had. The square, kagome and diamond cases remain open.
- Numerical evidence (tensor networks, 2013; boundary theory, 2020) indicates a gap. The problem is listed as open on Left to Solve, with no submissions as of 2026-12-11.

## 2. Questions and decision rules

These rules are fixed before any computation.

### Helium

- **H1 (primary).** Does an independent derivation reproduce the published mα⁷ contributions to the 2³S₁ and 2³P energies? Including 2³P tests whether errors cancel in the 2³S–2³P transition.
- **H2.** Where does the 2022 inconsistency between Zα-expansion and all-order calculations come from?
- **H3 (stretch).** How large are the leading mα⁸ terms compared with the uncertainty estimate used in the published theory?

Decision rule for H1, applied to each term and to the total:

- **Agree:** |ours − reference| ≤ 2 × combined numerical uncertainty.
- **Disagree:** > 3 × combined numerical uncertainty, confirmed by the independent checker and by a basis-convergence study.
- **In between:** refine the numerics and claim nothing until it resolves.
- Any disagreement goes through private disclosure to the reference authors before publication ([POLICIES.md](POLICIES.md)).

### AKLT

- **A1 (primary).** Can a certified finite-cluster gap be shown to exceed the threshold of a proved finite-size criterion, which would prove the infinite square-lattice model is gapped?
- **A2.** If not: what is the smallest cluster the best available criterion requires, and what certified gaps hold for clusters within reach?

A proof claim requires all three of:

1. The criterion's proof checked by the AKLT expert, with its key inequalities formalized in Lean 4 where practical.
2. The cluster-gap certificate reproduced by an independent implementation.
3. The certificate re-run on two different hardware architectures.

Anything less is reported as conditional or partial.

## 3. Methods

### Helium

**H-0, warm-up.** Certify an upper bound on the critical nuclear charge Z_c of two-electron atoms below 0.9111, per the Left to Solve contract. The Rayleigh quotient of a trial wavefunction, computed in exact rational arithmetic, is a rigorous upper bound on the energy. This builds and tests the two-electron toolkit. Z_c also governs the convergence of the 1/Z expansion that all-order methods use, which matters for H-B.

**H-A, main track: automated derivation.**

- Every derivation step is code under version control (FORM or SymPy), never hand algebra.
- **Pass 1** uses the reference calculation's conventions (gauge, regularization, operator basis), so each term can be compared with the published values.
- **Pass 2** changes the gauge and/or regularization scheme. Different schemes split the work differently, so only the total and scheme-independent subsets are compared.
- Expectation values use high-precision variational wavefunctions (Hylleraas-type or exponential bases) in extended-precision arithmetic (FLINT/Arb, mpmath). Every reported digit is backed by a basis-size convergence table.
- Built-in checks: divergent pieces must cancel exactly in the computer-algebra output; one-electron limits must reproduce known hydrogen-like results; lower orders (mα⁴, mα⁵ including the Bethe logarithm, mα⁶) must reproduce published values before mα⁷ is attempted.

**H-B, diagnostic: all-order cross-check.** Fit the nuclear-charge dependence of published all-order results for helium-like ions and test it against the Zα-expansion coefficients, to locate the 2022 inconsistency.

**H-C, stretch: leading mα⁸ terms,** built on the H-A pipeline.

### AKLT

- **A-0, gate.** Reproduce the honeycomb spin-3/2 gap proof with our own code and certified bounds.
- **A-1.** Sharpen the finite-size criterion for the square lattice to shrink the required cluster, starting from Knabe (1988), Gosset & Mozgunov (2016), Lemm & Mozgunov (2019) and Guo, Pomata & Wei (2021).
- **A-2.** Certify gaps of finite clusters: symmetry reduction (SU(2) and lattice symmetries), matrix-free Lanczos, and rigorous eigenvalue bounds (Temple or Lehmann type) with residuals evaluated in interval arithmetic. Development runs on the DGX Spark, with an estimated limit of about 10⁹ states.
- **A-3.** If A-2 shows the required cluster fits in a few terabytes, run it on a rented large-memory machine, reproduce the certificate independently, and submit to Left to Solve if the check fits their sandbox (Python, NumPy, mpmath; 10 minutes; 2 GB).

## 4. Milestones and stop rules

| Month | Helium | AKLT | Gate |
|---|---|---|---|
| 1 | H-0 warm-up; toolkit v0.1 | A-0 honeycomb reproduction | A-0 must pass for AKLT to continue |
| 2 | Lower orders through mα⁶ for 2³S, via the pipeline | A-1 criterion | **Helium gate:** mα⁵ and mα⁶ for 2³S reproduced to published precision |
| 3 | H-B cross-check; start Pass 1 at mα⁷ | A-2 cluster gaps and size estimate | **AKLT gate:** required cluster fits in a few terabytes |
| 4–5 | Pass 1 mα⁷, term by term, for 2³S and 2³P | A-3 deciding run, if the gate passed | — |
| 6 | Pass 2 total; outside replication; preprint | Outside replication; preprint | — |

- **Helium gate fails:** publish the toolkit and a negative report, and move helium's remaining budget to AKLT.
- **AKLT gate fails:** publish the sharpened criterion and certified cluster gaps as the result, and move AKLT's remaining budget to helium.
- **A milestone reaches twice its budget cap:** pause and re-plan in public (DEVIATIONS.md).
- The schedule may stretch. The stop rules do not.

## 5. Resources and budget caps

- **Anthropic API:** $3,000 a month. Claude Fable 5.2 at "high" effort by default, "max" only for steps marked hard. Routine coding and bookkeeping on Claude Opus 5.5 or Sonnet 5.5.
- **Cloud compute:** $2,000 a month, for AKLT large-memory runs, overflow and cross-hardware re-runs.
- **Local:** NVIDIA DGX Spark (20-core Arm CPU, 128 GB unified memory), for helium numerics, AKLT development, agent hosting, local open-weight models for low-stakes tasks, and outside replication.

API caps over six months ($18,000 total):

| Milestone | Cap |
|---|---|
| H-0 warm-up | $500 |
| Helium lower orders and gate | $3,300 |
| H-B all-order cross-check | $900 |
| H-A Pass 1 (mα⁷) | $4,300 |
| H-A Pass 2 | $1,800 |
| A-0 honeycomb reproduction | $1,000 |
| A-1 criterion | $2,500 |
| A-2 cluster gaps | $1,400 |
| A-3 deciding run | $500 |
| Independent checking, replication, write-up support | $1,800 |

Cloud caps over six months: A-3 at most $3,000; cross-hardware re-runs at most $1,000; the rest for overflow.

## 6. Verification and evidence

- **Claims ledger** ([CLAIMS.md](CLAIMS.md)): every claim carries evidence and a status (proposed, derived, reproduced, expert-checked). Only claims at "reproduced" or higher may appear in a paper.
- **Independent checkers** work from the literature and the claim statement, never from the lead agent's notes.
- **Numbers used as proof** are certified (exact or interval arithmetic) or formally checked (Lean 4). All others are labeled estimates.
- **Outside replication:** in month 6, a fresh agent gets only the public repository and must reproduce every number, on hardware of a different architecture from the original runs.

## 7. Open-research commitments

- Public repository. Code under MIT; data, text and figures under CC BY 4.0. Each milestone archived on Zenodo with a DOI.
- Open tools with pinned versions. Any proprietary step is cross-checked in an open tool.
- Every agent run is logged ([runs/README.md](runs/README.md)), and transcripts are released with secrets removed.
- Failed gates and negative results are published.
- Suspected errors in others' work are disclosed privately first ([POLICIES.md](POLICIES.md)).
- Preprints go on arXiv at submission, with a preference for venues that publish referee reports.

## 8. AI use

Planned uses: derivation, coding, numerics, literature checks and independent checking by Claude models through the Anthropic API, plus local open-weight models for low-stakes tasks. Humans choose the questions, approve each gate, review the evidence and write the papers. Disclosure wording is in [POLICIES.md](POLICIES.md).

## 9. References

### Helium

- Clausen et al., ionization energy of metastable triplet helium (2³S₁) (2025). arXiv:2501.02983
- Clausen et al., ionization energy of the metastable 2¹S₀ state of ⁴He from Rydberg-series extrapolation, Phys. Rev. Lett. (2021)
- Patkóš, Yerokhin & Pachucki, complete α⁷m Lamb shift of helium triplet states, Phys. Rev. A 103, 042809 (2021)
- Theory compared with the 2³S–2³P and 3D transitions (2021): arXiv:2103.01037, arXiv:2103.14365
- Yerokhin, Patkóš & Pachucki, QED mα⁷ effects for triplet states of helium-like ions (2022). arXiv:2211.17062
- Rydberg-state theory, n = 24: arXiv:2501.06096. Up to n = 102: arXiv:2606.00814
- Cong, Ficek, Abdullin, Kozlov & Budker, testing exotic electron–electron interactions with the helium ionization-energy anomaly, Phys. Rev. D (2026). arXiv:2602.09743
- Atomic spectroscopy probes of new physics (2026). arXiv:2602.20750
- Critical nuclear charge: Estienne, Busuttil, Moini & Drake, Phys. Rev. Lett. 112, 173001 (2014); arXiv:2101.02445; Left to Solve problem two-electron-atom-critical-nuclear-charge

### AKLT

- Affleck, Kennedy, Lieb & Tasaki (1987–88)
- Kennedy, Lieb & Tasaki (1988); Knabe (1988)
- Garcia-Saez, Murg & Wei (2013). arXiv:1308.3631
- Wei & Raussendorf, Phys. Rev. A 92, 012310 (2015)
- Gosset & Mozgunov (2016); Lemm & Mozgunov (2019)
- Pomata & Wei, decorated square lattices. arXiv:1905.01275
- Lemm, Sandvik & Wang. arXiv:1910.11810
- Pomata & Wei, honeycomb lattice. arXiv:1911.01410
- Martyn, Kato & Lucia. arXiv:1912.10327
- Guo, Pomata & Wei, Phys. Rev. Research 3, 013255 (2021). arXiv:2010.03137
- Left to Solve problem aklt-spin-two-square-lattice-spectral-gap
