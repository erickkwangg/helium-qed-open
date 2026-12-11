# Preregistration (draft v0.2)

**Status:** draft, not yet registered. Post this on OSF Registries before any milestone produces results. Setup and tool-building may start earlier. After registration, every change goes in [DEVIATIONS.md](DEVIATIONS.md) before it takes effect.

**Draft history**

- v0.1 (2026-12-11): two projects, helium and the spin-2 AKLT square-lattice gap.
- v0.2 (2026-12-11): the AKLT target is withdrawn after a claimed proof was posted on 18 November 2026 (section 1). Helium is now the single project. The all-order cross-check moves first, the mα⁷ work is split into separate workstreams, an expert must be recruited before major spending, and uncertainties are defined explicitly.

## Title

Verification-first computational physics with AI agents: an independent, machine-checked recomputation of the mα⁷ QED correction behind helium's 9σ ionization-energy anomaly.

## People

| Role | Name |
|---|---|
| Principal investigator, responsible author | [NAME, AFFILIATION, ORCID] |
| Expert collaborator (precision QED) | [TBD, required before month-2 spending; see section 4] |

AI systems are tools, not authors. See [POLICIES.md](POLICIES.md).

## 1. Background

### The helium anomaly

- Clausen et al. (2025) measured the ionization energy of metastable helium (2³S₁). It differs from the most precise QED prediction by 0.477(52) MHz, a 9σ disagreement, and the theory uncertainty dominates. A 2026 Rydberg-state theory paper confirms the disagreement.
- The prediction rests on the first complete mα⁷ calculation for helium's triplet states, published in parts: the nonradiative contributions (Patkóš, Yerokhin & Pachucki 2020) and the complete result (2021). That calculation agrees with the measured 2³S–2³P transition (using the nuclear charge radius from muonic helium) but disagrees by more than 10σ for transitions to the 3D states.
- The singlet 2¹S₀ ionization energy agrees with theory (Clausen et al. 2021). The 2³S₁ offset is nearly the same in ³He and ⁴He, which points away from nuclear effects.
- Yerokhin, Patkóš & Pachucki (2022) found an inconsistency between Zα-expansion and all-order calculations of ionization energies of helium-like ions, which they suggest might be related to the helium discrepancy.
- Cong et al. (Phys. Rev. D, 2026) find a single new boson strongly disfavored as the explanation, except possibly a light scalar. A 2026 review names an unidentified problem in the mα⁷ theory as the likeliest cause.
- To our knowledge, no independent recomputation of the mα⁷ correction exists.

### Why the AKLT project was withdrawn

- On 18 November 2026, Aronow & Lopatto posted *Uniform Spectral Gap for the AKLT Model on the Square Lattice* (Hexagon 2611.00580), claiming a proof of exactly the result v0.1 targeted. Their route differs from ours: a comparison with a classical block dynamics, a Martinelli–Olivieri–Schonmann coupling argument, and an expansion in bond-self-avoiding walks, with computer-assisted steps in exact integer and directed-rounding arithmetic.
- The repository labels that text as primarily AI-generated, with no parts claimed to be understood by a human. A follow-up (Zhong, Hexagon 2611.00644, 19 November 2026) extends the result to free boundaries and stability. Independent assessment is pending.
- A new attempt at the same theorem is no longer a good use of this budget. An independent audit of the claimed proof would be valuable, but it is not part of this registration. If started, it will be preregistered separately with its own budget cap.

## 2. Questions and decision rules

These rules are fixed before any computation.

### Questions

- **H1 (primary).** Does an independent derivation reproduce the published mα⁷ contributions to the 2³S₁ and 2³P energies? Including 2³P tests whether errors cancel in the 2³S–2³P transition.
- **H2.** Where does the 2022 inconsistency between Zα-expansion and all-order calculations come from, and which contributions does it implicate?
- **H3 (stretch).** How large are the leading mα⁸ terms compared with the uncertainty estimate used in the published theory?

### Uncertainties

- Every computed quantity carries a numerical uncertainty *u*, recorded with how it was obtained:
  - **Certified:** a guaranteed bound from exact or interval arithmetic.
  - **Estimated:** from convergence with basis size. *u* is twice the change between the two largest bases, or the spread between extrapolation methods if that is larger.
- Reference values carry the uncertainty their authors state, recorded with how the authors obtained it (bound or estimate).
- These are numerical error estimates, not statistical standard deviations, so they are combined linearly: *U* = *u*(ours) + *u*(reference).

### Decision rule for H1

Applied to each term and to the total:

- **Agree:** |ours − reference| ≤ *U*.
- **Disagree:** |ours − reference| > 3*U*, confirmed by the independent checker and by the expert reviewer.
- **In between:** refine until it resolves, and claim nothing meanwhile.
- Any disagreement goes through private disclosure to the reference authors before publication ([POLICIES.md](POLICIES.md)).

## 3. Methods

### Order of work

1. **H-B first: all-order cross-check, published data only.** Fit the nuclear-charge dependence of published all-order results for helium-like ions, test it against the Zα-expansion coefficients, and test the extrapolation assumptions. The output is a ranked list of the contributions most likely to be responsible, which sets the order of the recalculation in H-A.
2. **H-A: automated derivation, split into workstreams.** Each workstream produces testable intermediate results and has its own budget cap (section 5).

| Workstream | Responsibility | Checked against |
|---|---|---|
| W1 | High-precision two-electron wavefunctions (Hylleraas-type or exponential bases, extended precision) | Published nonrelativistic energies; the H-0 warm-up |
| W2 | Lower-order QED, mα⁴ to mα⁶, including the Bethe logarithm | Published values (claim T-003) |
| W3 | Relativistic correction to the Bethe logarithm | Published values |
| W4 | Nonradiative mα⁷ | arXiv:2004.12728; Phys. Rev. A 103, 042809 |
| W5 | Radiative mα⁷ | Phys. Rev. A 103, 042809 |
| W6 | Pass 2: the total in a different gauge or regularization scheme | The Pass 1 total |
| V | Independent mathematical and numerical verification of every workstream | — |

The order of W3 to W5 follows H-B's ranking.

- Every derivation step is code under version control (FORM or SymPy), never hand algebra.
- **Pass 1** (W2 to W5) uses the reference calculation's conventions (gauge, regularization, operator basis), so each term can be compared with the published values.
- **Pass 2** (W6) changes the gauge and/or regularization scheme. Different schemes split the work differently, so only the total and scheme-independent subsets are compared.
- Built-in checks: divergent pieces must cancel exactly in the computer-algebra output; one-electron limits must reproduce known hydrogen-like results; lower orders must reproduce published values before mα⁷ is attempted.

### H-0 warm-up

Certify an upper bound on the critical nuclear charge Z_c of two-electron atoms below 0.9111, per the Left to Solve contract, using a Rayleigh quotient computed in exact rational arithmetic. This validates W1's code only. It does not establish competence in higher-order QED; the competence gate is W2.

### H-C stretch: leading mα⁸ terms

Attempted only after W6. This may need new theoretical work, not only more computation.

## 4. Milestones and stop rules

The six months below are an evaluation and budget window, not a promised completion date.

| Month | Work | Gate |
|---|---|---|
| 1 | H-B cross-check; W1 and the H-0 warm-up; recruit the expert | **Expert gate:** a precision-QED theorist agrees to review the gates before more than $2,000 of API budget is spent |
| 2 | H-B report; W2 lower orders | **Competence gate:** mα⁵ (with the Bethe logarithm) and mα⁶ for 2³S agree with published values under the section 2 rule |
| 3–4 | W3, then the first of W4 and W5 in H-B's order | Each workstream's intermediate results pass V |
| 5–6 | The remaining mα⁷ workstream; totals for 2³S and 2³P | — |
| After month 6 | W6 Pass 2; H-C stretch; outside replication and expert review; preprint | — |

- **Expert gate not met by the end of month 2:** publish H-B and the toolkit, then pause until an expert is found.
- **Competence gate fails:** publish the toolkit, H-B and a negative report, and stop.
- **A workstream reaches twice its budget cap:** pause and re-plan in public (DEVIATIONS.md).
- The schedule may stretch. The stop rules do not.

## 5. Resources and budget caps

- **Anthropic API:** $3,000 a month. Claude Fable 5.2 at "high" effort by default, "max" only for steps marked hard. Routine coding and bookkeeping on Claude Opus 5.5 or Sonnet 5.5.
- **Local:** NVIDIA DGX Spark (20-core Arm CPU, 128 GB unified memory), the main machine for W1 to W5 numerics, agent hosting and local open-weight models for low-stakes tasks.
- **Cloud compute:** up to $2,000 a month, spent only as needed: overflow numerics and re-runs on a second hardware architecture.

API caps over the six-month window ($18,000 total):

| Item | Cap |
|---|---|
| H-B all-order cross-check | $1,500 |
| W1 wavefunctions and H-0 warm-up | $1,500 |
| W2 lower orders (competence gate) | $3,000 |
| W3 relativistic Bethe logarithm | $2,000 |
| W4 nonradiative mα⁷ | $3,000 |
| W5 radiative mα⁷ | $3,000 |
| W6 Pass 2 (likely after month 6) | $1,500 |
| V verification, expert-review support, write-up | $2,500 |

## 6. Verification and evidence

- **Claims ledger** ([CLAIMS.md](CLAIMS.md)): every claim carries evidence and a status (proposed, derived, reproduced, expert-checked). Only claims at "reproduced" or higher may appear in a paper.
- **Independent checkers** work from the literature and the claim statement, never from the lead agent's notes.
- **Numbers used as proof** are certified (exact or interval arithmetic) or formally checked (Lean 4). All others are labeled estimates.
- **Outside replication and human review:** before any submission, a fresh agent given only the public repository must reproduce every number on hardware of a different architecture, and a named expert who took no part in the work must review the derivations and code.

## 7. Open-research commitments

- Public repository. Code under MIT; data, text and figures under CC BY 4.0. Each milestone archived on Zenodo with a DOI.
- Open tools with pinned versions. Any proprietary step is cross-checked in an open tool.
- Every agent run is logged ([runs/README.md](runs/README.md)), and transcripts are released with secrets removed.
- Failed gates and negative results are released openly on Zenodo and arXiv. Journal publication of them is not assumed.
- Suspected errors in others' work are disclosed privately first ([POLICIES.md](POLICIES.md)).
- Preprints go on arXiv at submission, with a preference for venues that publish referee reports.

## 8. AI use

Planned uses: derivation, coding, numerics, literature checks and independent checking by Claude models through the Anthropic API, plus local open-weight models for low-stakes tasks. Humans choose the questions, approve each gate, review the evidence and write the papers. Disclosure wording is in [POLICIES.md](POLICIES.md).

## 9. References

### Helium

- Clausen et al., ionization energy of metastable triplet helium (2³S₁) (2025). arXiv:2501.02983
- Clausen et al., ionization energy of the metastable 2¹S₀ state of ⁴He from Rydberg-series extrapolation, Phys. Rev. Lett. (2021)
- Patkóš, Yerokhin & Pachucki, nonradiative α⁷m QED effects in the Lamb shift of helium triplet states (2020). arXiv:2004.12728
- Patkóš, Yerokhin & Pachucki, complete α⁷m Lamb shift of helium triplet states, Phys. Rev. A 103, 042809 (2021)
- Theory compared with the 2³S–2³P and 3D transitions (2021): arXiv:2103.01037, arXiv:2103.14365
- Yerokhin, Patkóš & Pachucki, QED mα⁷ effects for triplet states of helium-like ions (2022). arXiv:2211.17062
- Rydberg-state theory, n = 24: arXiv:2501.06096. Up to n = 102: arXiv:2606.00814
- Cong, Ficek, Abdullin, Kozlov & Budker, testing exotic electron–electron interactions with the helium ionization-energy anomaly, Phys. Rev. D (2026). arXiv:2602.09743
- Reviews: testing fundamental interactions on the helium atom (2017), arXiv:1704.06902; Yerokhin, atomic structure calculations of helium with correlated exponential functions (2021), arXiv:2107.06134; atomic spectroscopy probes of new physics (2026), arXiv:2602.20750
- Critical nuclear charge: Estienne, Busuttil, Moini & Drake, Phys. Rev. Lett. 112, 173001 (2014); arXiv:2101.02445; Left to Solve problem two-electron-atom-critical-nuclear-charge

### AKLT (withdrawal)

- Aronow & Lopatto, Uniform Spectral Gap for the AKLT Model on the Square Lattice, Hexagon 2611.00580 (18 November 2026)
- Zhong, Uniform Spectral Gap and Stability for the Spin-2 Square-Lattice AKLT Model with Free Boundaries, Hexagon 2611.00644 (19 November 2026)
- Guo, Pomata & Wei, Phys. Rev. Research 3, 013255 (2021). arXiv:2010.03137
