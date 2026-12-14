# Preregistration (v1.0, registered version)

**Status:** v1.0, the version submitted to OSF Registries on 2026-12-14; the DOI is recorded in README.md once issued. Some work this plan once reserved for after registration had already been done and its results seen; section 0 lists it. After registration, every change goes in [DEVIATIONS.md](DEVIATIONS.md) before it takes effect.

**Draft history**

- v0.1 (2026-12-11): two projects, helium and the spin-2 AKLT square-lattice gap.
- v0.2 (2026-12-11): the AKLT target is withdrawn after a claimed proof was posted on 18 November 2026 (section 1). Helium is now the single project. The all-order cross-check moves first, the mα⁷ work is split into separate workstreams, an expert must be recruited before major spending, and uncertainties are defined explicitly.
- v0.3 and v1.0 (2026-12-14): v0.3 written after exploratory work under deviations D-001 to D-004. New section 0 discloses everything done and seen before registration. H-B is no longer a preregistered test (its result is known). The question about the 2022 inconsistency becomes exploratory. H1 is restricted to comparisons not yet seen at registration. The order of W3 to W5 is fixed here instead of by H-B's ranking. Section 5 describes how agents actually run. The decision rules of section 2 are unchanged. v1.0 adds the principal investigator's details and is the registered text.

## 0. Work done before registration (read first)

This plan was first drafted on 2026-12-11, before any result existed. Before it was registered, the owner approved four deviations ([DEVIATIONS.md](DEVIATIONS.md), D-001 to D-004). They let agents run some work early, as **exploratory** work: R2 and X1 (D-001), R2's blind check (D-002), a hunt for the cause of the anomaly (D-003), and H5 plus an independent review (D-004). The authors have seen all of these results. None of them is a preregistered test, and none will be reported as one.

**What counts as seen.** The registration records a git commit hash of this repository. Every comparison between our own computation and a published value that appears in `CLAIMS.md` or `helium/TASKS.md` at that commit counts as seen, including work still in progress then. The summary below is as of 2026-12-14; where it and `CLAIMS.md` at the registration commit differ, the ledger is the complete list.

| Area | Seen before registration (all exploratory) | Effect on this plan |
|---|---|---|
| H-B, the all-order cross-check (R2, R2c, H1) | Fit of the published all-order data for 2³S, 2³P₀ and 2³P₂ against the Zα-expansion. R2 found a 1/Z¹ deviation of about −0.24 (in units of mα²(Zα)⁵), "in between" under its fixed rule; the blind re-run reproduced it. An independent review (RV1) found the value depends mainly on the assumed fit form, and that the same rules with a cubic fit would say "agree". | H-B is reported as exploratory only. It no longer ranks W3 to W5 (section 3). |
| Parts of W4, nonradiative mα⁷ (X1, H3, H4) | E_exch's three-body contact coefficient derived independently: it equals the published −193/165 exactly. E_exch's expectation values recomputed from our own wavefunctions: 12 of 13 agree with PYP21 Table 4; Q₆₃ does not, but it changes E_exch by at most 0.002 α⁷m. One possible omitted term (P-012 with its partner), worth under 0.4 kHz. | These comparisons are excluded from H1's confirmatory test. |
| Assembly of the published total (C0, C0c, C1, C4a, C8) | PYP21 Table 5 re-assembled from the paper's own printed formulas and Table 4 values. Two typos, and a factor-of-2 question worth about 0.1% of the anomaly. These checks use the paper's inputs, not our own computation. | Setup checks; not tests of H1. |
| Radiative inputs (H5, in progress) | Our own values of the remaining PYP21 Table 4 expectation values, and second-order sums. Comparison with the paper may be complete by registration. | Whatever H5 has compared by the registration commit is excluded from H1's confirmatory test. |
| 1/Z expansion of the mα⁷ correction (H2, in progress) | The 1/Z¹ coefficients of the logarithmic part for 2³S, 2³P₀ and 2³P₂ agree with YPP23 Table 2. The non-logarithmic 1/Z¹ coefficient for 2³S agrees if the published relativistic Bethe logarithm β_L is used. Our own β_L is being computed; that overlaps W3. | Exploratory. If our own β_L is compared with the published one before registration, that comparison is excluded from W3's confirmatory test. |
| Lower orders | H1 compared published lower-order coefficients with the all-order data. H2 computed the 1/Z¹ coefficient of the Breit energy (agrees with a 2010 paper). No mα⁵ or mα⁶ energy of 2³S or 2³P was computed. | The competence gate (W2) is untouched. |
| H-0, critical charge | The exact Rayleigh-quotient code (S9) exists. The bound itself has not been computed. | Untouched; preregistered. |
| Literature (H0) | Search of work from 2024-01-01 on: no published resolution; a 2025 remeasurement changes the 2³P comparison by about 0.06 MHz. | Background only. |

**Still preregistered:** the H-0 bound; the W2 competence gate; and H1 for every contribution whose own-computation-versus-published comparison had not been seen at the registration commit, which includes the total of each of W3, W4 and W5 as computed by our own derivation; and H3.

## Title

Verification-first computational physics with AI agents: an independent, machine-checked recomputation of the mα⁷ QED correction behind helium's 9σ ionization-energy anomaly.

## People

| Role | Name |
|---|---|
| Principal investigator, responsible author | Eric Wang, independent researcher, ORCID [0009-0008-5174-2166](https://orcid.org/0009-0008-5174-2166) |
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

These rules were fixed in v0.2, before any computation, and are unchanged. Section 0 says which questions they still apply to.

### Questions

- **H1 (primary).** Does an independent derivation reproduce the published mα⁷ contributions to the 2³S₁ and 2³P energies? Including 2³P tests whether errors cancel in the 2³S–2³P transition. Confirmatory only for comparisons not seen at the registration commit (section 0); the others are reported as exploratory.
- **H2 (exploratory).** Where does the 2022 inconsistency between Zα-expansion and all-order calculations come from, and which contributions does it implicate? Already worked on before registration (section 0); no confirmatory test.
- **H3 (stretch).** How large are the leading mα⁸ terms compared with the uncertainty estimate used in the published theory?
- **H-0.** Is the critical nuclear charge of two-electron atoms below 0.9111, by a certified bound (section 3)? This validates the wavefunction code only.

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

1. **H-B: all-order cross-check, published data only.** Done before registration as exploratory work (section 0). Its result depends mainly on the assumed fit form, so it does not set the order of H-A.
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

The order is W3, then W5, then W4. This is a judgment made from the exploratory work in section 0, not a test: W3 (the relativistic Bethe logarithm) is the largest input nobody has checked independently, and W4's key pieces were already checked in part.

- Every derivation step is code under version control (FORM or SymPy), never hand algebra.
- **Pass 1** (W2 to W5) uses the reference calculation's conventions (gauge, regularization, operator basis), so each term can be compared with the published values.
- **Pass 2** (W6) changes the gauge and/or regularization scheme. Different schemes split the work differently, so only the total and scheme-independent subsets are compared.
- Built-in checks: divergent pieces must cancel exactly in the computer-algebra output; one-electron limits must reproduce known hydrogen-like results; lower orders must reproduce published values before mα⁷ is attempted.

### H-0 warm-up

Certify an upper bound on the critical nuclear charge Z_c of two-electron atoms below 0.9111, per the Left to Solve contract, using a Rayleigh quotient computed in exact rational arithmetic. This validates W1's code only. It does not establish competence in higher-order QED; the competence gate is W2.

### H-C stretch: leading mα⁸ terms

Attempted only after W6. This may need new theoretical work, not only more computation.

## 4. Milestones and stop rules

The six months below are an evaluation and budget window, not a promised completion date. Month 1 starts on the registration date.

| Month | Work | Gate |
|---|---|---|
| 1 | W1 and the H-0 warm-up; recruit the expert (H-B was done before registration) | **Expert gate:** a precision-QED theorist agrees to review the gates before more than $2,000 of API budget is spent |
| 2 | W2 lower orders | **Competence gate:** mα⁵ (with the Bethe logarithm) and mα⁶ for 2³S agree with published values under the section 2 rule |
| 3–4 | W3, then W5 | Each workstream's intermediate results pass V |
| 5–6 | W4; totals for 2³S and 2³P | — |
| After month 6 | W6 Pass 2; H-C stretch; outside replication and expert review; preprint | — |

- **Expert gate not met by the end of month 2:** publish H-B and the toolkit, then pause until an expert is found.
- **Competence gate fails:** publish the toolkit, H-B and a negative report, and stop.
- **A workstream reaches twice its budget cap:** pause and re-plan in public (DEVIATIONS.md).
- The schedule may stretch. The stop rules do not.

## 5. Resources and budget caps

- **Claude models:** agents run unattended in GitHub Actions (and sometimes on a local machine) on the owner's Claude subscription. Research tasks use Claude Opus 5.5 at "max" effort; independent reviews use Claude Fable 5.2 at "max" effort. Spending is counted in API-equivalent dollars from each run's logged token use (`runs/log.jsonl`), and the caps below apply to that count; runs on a local machine are logged without token counts. About $400 was logged before registration, plus some unlogged runs, mostly the exploratory work of section 0. Budget: up to $3,000 a month in API-equivalent dollars.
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
