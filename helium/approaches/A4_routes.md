# A4 — Independent routes to α⁷ and α⁸

Task A4 in [../TASKS.md](../TASKS.md) (`setup`, `planning`). Written 2026-12-12 by the lead agent (claude-opus-5-5, effort max, GitHub Actions).

**What this is.** A planning document, written before the preregistration is posted. It compares ways this project could check the published α⁷ theory of the helium 2³S and 2³P levels, and the α⁸ estimate, independently, and recommends an order of work. It computes no QED correction and compares nothing of ours with a published value. Its numbers are arithmetic on published numbers, or design calculations in the style of A3 that use only the Z grid and the published *uncertainties* of the all-order tables, never their values. They come from [a4_route_numbers.py](a4_route_numbers.py) (output committed as [a4_route_numbers_output.txt](a4_route_numbers_output.txt); `tests/test_a4_route_numbers.py` garbles every all-order value and checks that the output does not change). Statements marked **Judgment** are opinions with their reasons. Costs and times are judgments unless a measured runtime is cited.

**Cost sizes** as in A2: **S** = days of agent work in the sandbox; **M** = one to four weeks, possibly with DGX Spark runs of hours; **L** = months, or new theory. API budget caps are those of PREREGISTRATION.md section 5.

## Sources

Keys as in [../targets/SOURCES.md](../targets/SOURCES.md) and A1–A3. I re-read PYP21's section "Estimation of α⁸m effects" (equations `eq:ma8a`, `eq:ma8b`, `eq:ma8c`) in its arXiv source (2103.01037v2, `hea7lamb_v2.tex`). New in this task, **abstracts only**, read through the arXiv API on 2026-12-12:

| Key | Reference | Used for |
|---|---|---|
| JFM21 | Jeszenszki, Ferenc, Mátyus, *Variational Dirac–Coulomb explicitly correlated computations for atoms and molecules*, arXiv:2110.06638v4 | Route (ii-a): the no-pair Dirac–Coulomb energy "converged to a parts-per-billion precision" |
| MM23 | Margócsy, Mátyus, *QED corrections to the correlated relativistic energy: one-photon processes*, arXiv:2312.13887v3 | Route (ii-a): "initial calculations and formal considerations" for pair, retardation and radiative corrections to correlated relativistic energies |
| I23 | Imgram et al., *Collinear laser spectroscopy of 2³S₁ → 2³P_J transitions in helium-like ¹²C⁴⁺*, arXiv:2311.15863v1 | Route (v): 1 ppb transition frequencies; deviations "within theoretical uncertainties", ascribed to mα⁸ and higher |
| F23 | Fang, Zhang, Zhang, Shi, *Application of the correlated B-spline basis functions to the leading relativistic and QED corrections of helium*, arXiv:2301.05442v1 | Route (vi): an independent code for α⁴ and α⁵ of S states |
| C26 | Chi, Fang, Zhang, Tang, *Ionization energies for Rydberg ⁴He (1snp ¹,³P) states using the correlated B-spline basis function method*, arXiv:2606.04768v2 | Route (vi): independent Rydberg theory; 2³S ionization energy from Rydberg data differs from the experimental extrapolation by 0.019(10) MHz |
| PC26 | Pérez-Ríos, Cassidy, *Precision positronium spectroscopy as a test of the helium ionization energy anomaly*, arXiv:2608.12747v1 | Route (vii): a positronium test of the scalar-boson reading of the anomaly |
| S26 | Steinebach et al., *Spectroscopy of ⁴He at 0.25 ppt uncertainty …*, arXiv:2601.19444v2 | Context: the anomaly "is not apparent in the isotope shift" |
| JMS99 | Jentschura, Mohr, Soff, *Calculation of the electron self energy for low nuclear charge*, Phys. Rev. Lett. 82, 53 (1999), arXiv:physics/0001068 | Route (ii-b): one-electron self-energy at Z = 1–5 needed special numerical methods |
| A05 | Artemyev, Shabaev, Yerokhin, Plunien, Soff, *QED calculation of the n = 1 and n = 2 energy levels in He-like ions*, Phys. Rev. A 71, 062104 (2005), arXiv:physics/0501079 | Route (iii-b): all-order two-electron QED for Z = 12–100 |

**Literature search.** arXiv API queries on 2026-12-12 (titles and abstracts): helium with QED and triplet; helium with Lamb shift; helium with ionization energy; helium with higher-order QED; Dirac–Coulomb–Breit with helium; no-pair with explicitly correlated; screened self-energy; helium-like with QED; Bethe–Salpeter with helium; positronium with QED; and the author listings of Pachucki (to 2026-12-04), Yerokhin (helium) and Patkóš. **Found:** no paper after PYP21 and YPP23 that recomputes the helium triplet α⁷ correction or computes its α⁸ correction. The newest helium-relevant papers of the reference group are on the isotope shift (arXiv:2512.04623) and on other systems. This search covers arXiv only and is not exhaustive.

## Summary

- **What a route must resolve.** The gap is 3.505 α⁷m = 480 α⁸m = 7.25 × 10⁻¹¹ hartree, a relative 3.3 × 10⁻¹¹ of the 2³S energy (script, section 1). A1 and A2 add a pattern: 2³S and 2³P both too high by about 3.5 α⁷m, no counterpart in He⁺, and the untested 1/Z² and higher part of E⁽⁷⁾ holds −8.3 α⁷m for 2³S. A3 sorts the candidate errors into (a) the 1/Z¹ part of the one-loop α⁷ terms, (b) the 1/Z² and higher parts of E⁽⁷⁾, (c) α⁸ and missing terms.
- **Route (i), an automated re-derivation of the NRQED α⁷ operators,** is the only feasible route that tests class (b) and the top suspect (the δ³(r₁)/r₂ terms of E_exch, A2), and the only one that can point to a specific term. It is also the costliest in theory work, and it needs the expert.
- **Route (ii), all-order QED directly at Z = 2,** splits in two. The full version (all orders in Zα *and* in electron correlation) needs a relative precision of about 7 × 10⁻¹², 150 times finer than the parts-per-billion that the best variational relativistic codes report (JFM21), and its radiative corrections are not yet developed (MM23). **Judgment: not feasible for this project.** The restricted version computes the one-loop 1/Z¹ functions of YPP22a at low Z. It would settle class (a) and give the one-loop 1/Z¹ part of α⁸, but it needs points at Z = 5–9 known to about 1.3 × 10⁻⁵ absolute in G_2elQED (about 1/24 of YPP22a's absolute uncertainty at Z = 10), or one point at Z = 2 known to about 2 × 10⁻⁶ (about 1/150). Low-Z points only as precise as YPP22a's Z = 10 point would not help at all, because under the linear rule imprecise points add to the uncertainty (script, section 2).
- **Route (iii), extrapolating high-Z all-order results,** is R2 as planned in A3. It is nearly free and preregistered, but A3's design says it will most likely end "unresolved" or "cannot tell" (O4, O6) under the linear error rule. It can only test class (a).
- **Route (iv), a better α⁸,** cannot remove the gap unless α⁸ is about −2 times its estimate (A1, O1 and O2). A complete α⁸ calculation is new theory (L, the preregistered stretch H-C). One piece is cheap: R2's fit slope fixes the one-loop 1/Z¹ α⁸ constant to about 19 kHz for 2³S (27 kHz for 2³P₀) under the linear rule, against the 52 kHz (16 kHz for 2³P) assigned to the whole α⁸ estimate (script, section 3).
- **Other routes found:** numerical re-evaluation of the published formulas (checks C0, C4, C7 of A2); the singlet α⁷; He-like-ion spectroscopy (I23); independent lower-order and Rydberg codes (F23, C26); positronium (PC26). None replaces route (i). C26's independent Rydberg theory, applied to the measured transitions, gives the experimental 2³S ionization energy to within 0.019(10) MHz (abstract), so the Rydberg-series side of the experiment holds.
- **Recommended order (Judgment; section 4):** (0) Before registration: S6, already queued; and, if the humans agree, the divergence bookkeeping C1 and the hydrogenic-constant check C8 (and C0, which compares with a published table). (1) R2, with one added secondary analysis (X8, the α⁸ slope). (2) W1 and the W2 competence gate, as preregistered. (3) Route (i), starting with a targeted re-derivation of the δ³(r₁)/r₂ family (check C3) in a different regularization, then W4 and W5. (4) Route (ii-b) only if R2 or W4 implicates the 1/Z¹ part, and only with an expert partner. (5) The α⁸ logarithms and H-C after W6. Not recommended: route (ii-a).

## 1. What any route must deliver

From the script, section 1 (inputs: C25 Table 4 and PYP21 Table 6, claims T-001 and T-003; the 2³S nonrelativistic energy of Aznabaev, Bekbaev & Korobov 2018, Table II):

| Quantity | Value |
|---|---|
| Gap, E_I(exp) − E_I(theory) | 0.4772 MHz |
| in α⁷m (1 α⁷m = 0.136 154 4 MHz) | 3.505 |
| in α⁸m (1 α⁸m = 0.993 57 kHz) | 480 |
| in hartree | 7.25 × 10⁻¹¹ |
| relative to \|E_NR(2³S)\| = 2.1752 hartree | 3.3 × 10⁻¹¹ |

To call a gap-sized error "disagree" under the preregistration's rule (|ours − reference| > 3U), a route needs U ≤ 1.17 α⁷m (0.16 MHz) on the quantity it tests; to show it with margin, U well below that. Each route below is judged by what it would establish about the three classes (a), (b), (c) of A3 section 6.5.

## 2. The routes

### Route (i): re-derive the NRQED α⁷ operators with automated algebra and a different regularization

**What it is.** Derive the α⁷ effective operators again, in computer algebra (FORM or SymPy, per CLAUDE.md), and evaluate them with our own wave functions. Three depths:

- (i-0) **Bookkeeping only** (A2 check C1): re-derive, in computer algebra, the cancellation of every divergent term (λ², λ, √λ, ln λ, ln² λ, 1/ε) across E_L, E_exch, E_SE and E_VP, with one cutoff normalization. No finite value is computed.
- (i-1) **Targeted** (A2 check C3): re-derive only the coefficients of the nucleus-contact two-electron operators, δ³(r₁)/r₂ and δ³(r₁)(ln r₂ + γ)/r₂, in E_exch, E_SE and E_VP, in a second gauge and a second regularization (photon mass, or dimensional regularization throughout without a cutoff).
- (i-2) **Complete**: W4 and W5 in Pass 1 (the reference conventions, term by term), then W6 in Pass 2 (another scheme, totals only), as preregistered.

**What it would establish.** It covers classes (a) and (b) at every order in 1/Z, because it works at Z = 2 directly, and the missing-term part of class (c) if the derivation is complete (i-2). In Pass 1 it compares term by term, so it can say which term is wrong. (i-1) tests the top suspect directly: an extra −1.18 · Z Q₃/π in E_exch would produce the gap with the right 2³S/2³P pattern (A2 section 4, claim P-002), and that term rests on a single derivation (A2, rows X6 and X11). (i-0) tests the class of step where both published errata were (A2 section 6). It does not test α⁸.

**Main technical risk.**
- *Theory depth.* The reference group needed four papers over 2018–2021 (YPP18, PYP20, PYP21r, PYP21) for this calculation, and the papers do not print every intermediate step (A2 sections 6 and 8 list typos and gaps). **Judgment:** a re-derivation by agents will contain its own errors, and without an expert it may not be possible to tell whose error a disagreement is. This is why the preregistration puts an expert gate before month 2.
- *Common mode.* A derivation that follows the published route closely may repeat a published mistake. A second regularization guards against that but loses the term-by-term comparison (only totals and scheme-independent subsets compare, PREREGISTRATION.md section 3).
- *Numerics.* The operators need expectation values of singular operators and second-order sums with singular operators (A2 checks C4 and C7). That needs W1 extended to triplet P states and to the operator set of PYP21 Table 4, in extended precision.

**Compute.** Algebra: sandbox or laptop. **Judgment:** each diagram class is minutes to hours in FORM; the work is in setting it up, not in running it. Numerics: our solver's whole convergence study, up to N = 969 basis functions for 2³S, regenerates in about 2 minutes on a laptop (S8, convergence.md); the reference calculations use bases of several thousand functions (YPP18 used N = 3000–5000, A2 section 2), which puts the second-order sums on the DGX Spark, hours to days per state. Agent budget: inside the W4 and W5 caps ($3,000 each).

**Time to a first result (Judgment).** (i-0): 2 to 6 weeks of agent work, possible before registration if the humans agree it is setup work (A2 says it compares no finite value). (i-1): 1 to 3 months after the competence gate. (i-2): the 6-month plan of the preregistration, and likely longer.

### Route (ii): all-order (in Zα) two-electron QED evaluated directly at Z = 2

Two different things go under this name.

**(ii-a) Fully nonperturbative.** Solve the relativistic two-electron problem with explicit correlation, to all orders in Zα and in 1/Z (the no-pair Dirac–Coulomb–Breit approach of JFM21), then add pair, retardation and radiative corrections (the program of MM23).

- *Would establish:* the helium levels without the α expansion, so an error anywhere in α⁴ to α⁸ that is not shared would show up. It would not say which term is wrong.
- *Main risk: precision, and missing theory.* Resolving one fifth of the gap needs a relative precision of 6.7 × 10⁻¹² of the total energy. JFM21's abstract reports convergence to parts per billion; 1 ppb of |E(2³S)| is 14.3 MHz, 30 times the gap, so the need is 150 times finer (script, section 1). The radiative corrections to correlated relativistic energies are at the stage of "initial calculations and formal considerations" (MM23 abstract).
- *Compute and time to a first result:* a multi-year research program of a specialist group (**Judgment**). Beyond this project's budget and skills.

**(ii-b) Restricted: the one-loop 1/Z¹ functions at low Z.** Evaluate YPP22a's three one-loop two-electron functions (screened self-energy, screened vacuum polarization, two-photon exchange; G_2elQED of YPP22a `eq3`) all-order in Zα, but at first order in 1/Z, at Z = 2 or at Z = 5–9, below the Z ≥ 10 range of the published data.

- *Would establish:* G_2elQED(Z = 2) is, by definition, the whole one-loop 1/Z¹ part of the helium level at all orders in Zα: α⁷, α⁸ and beyond. It would settle class (a) without an extrapolation, and fix the one-loop 1/Z¹ part of α⁸ as a by-product. It says nothing about class (b), the −8.3 α⁷m of 2³S at 1/Z² and beyond, or about two-loop terms.
- *Main risk: numerical precision.* A gap-sized shift of the 1/Z¹ remainder (D* ≈ −0.11 in G_nlog) is a shift of only 2.3 × 10⁻⁵ in G_2elQED at Z = 2, because G_nlog = (G_2elQED − lower orders)/(Zα)² (script, section 2). The design table of the script adds new points to A3's primary fit; the joint figures (mean over 2³S₁, 2³P₀, 2³P₂, as A3) are:

| New all-order points | u(G_nlog) per point | absolute u(G_2elQED) at the lowest new Z | as a fraction of YPP22a's absolute u at Z = 10 | mean U_min (A3 primary: 0.0474) | room left for u_model before a gap-sized deviation can no longer reach "disagree" |
|---|---|---|---|---|---|
| Z = 2 only | 0.01 | 2.1 × 10⁻⁶ | 1/150 | 0.025 | 0.012 |
| Z = 5–9 | 0.01 | 1.3 × 10⁻⁵ | 1/24 | 0.023 | 0.015 |
| Z = 5–9 | 0.03 | 4.0 × 10⁻⁵ | 1/8 | 0.046 | none |
| Z = 2–9 | 0.01 | 2.1 × 10⁻⁶ | 1/150 | 0.018 | 0.019 |
| Z = 2–9, at YPP22a's Z = 10 absolute precision | grows as 1/(Zα)² | 3 × 10⁻⁴ | 1 | 0.051 | none |

  The last row is the important negative: extending YPP22a's own absolute precision to lower Z makes the linear-rule uncertainty *worse* (0.046 → 0.051 without the coefficient roundings), because the linear sum Σ|cᵢ|uᵢ, unlike the quadrature sum that a weighted fit minimizes, can grow when imprecise points are added, and here it does. **Judgment:** the low-Z points are worth computing only if they reach about a tenth of YPP22a's absolute uncertainty or better, and the partial-wave expansions these calculations use converge more slowly at low Z, so that is a real research risk. Two further needs, from the script's last table: at Z = 2 the lower-order coefficients must be known to about 7 × 10⁻¹² (a20), 3 × 10⁻⁸ (a40), 2.5 × 10⁻⁷ (a51), 2 × 10⁻⁶ (a50) and 1.5 × 10⁻⁴ (a60); a20 and a40 are nonrelativistic and Breit-level 1/Z coefficients, while a51, a50 and a60 are α⁵ and α⁶ coefficients, so more digits for them is W2-level work. And the design assumes the primary fit form stays adequate down to Z = 2, with no u_model.
- *Compute.* A bound-state QED code (Dirac–Coulomb Green's function, mass and charge renormalization, partial-wave sums), written from scratch: I know of no open-source code for the screened self-energy (not checked). Validation would start with the one-electron self-energy at low Z, which needed dedicated methods even for one electron: Jentschura, Mohr & Soff (Phys. Rev. Lett. 82, 53 (1999), arXiv:physics/0001068, abstract) evaluated it nonperturbatively for Z = 1 to 5 with resummation and convergence-acceleration techniques that cut the computer time by about three orders of magnitude. Runs: DGX Spark, days to weeks per state (**Judgment**).
- *Time to a first result (Judgment):* 6 to 12 months for a validated first point, with an expert in bound-state QED. Cost: outside the current workstream caps; it would need a deviation and its own cap.

### Route (iii): extrapolate high-Z all-order results to Z = 2

**What it is.** R2, the H-B analysis fixed in A3: rebuild G_nlog from YPP22a Tables 1–3 and 5 at Z = 10–40, extrapolate to Z = 0, and compare with the α-expansion value c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop).

- *Would establish:* whether the 1/Z¹ part of the one-loop α⁷ terms (class (a)) agrees, for 2³S₁, 2³P₀ and 2³P₂. It cannot see class (b) or (c), and a nonzero deviation does not say which side is wrong (A3 section 1).
- *Main risk: precision of the extrapolation.* A3's design (section 8): with the linear rule, U_min = 0.0376 to 0.0531 against a gap-sized 0.11; a gap-sized deviation cannot reach "disagree" jointly, "agree and gap-excluded" (O5) is impossible, and the likely outcome is O4 or O6. The quadrature rule (X1) would make it about three times stronger; that choice is for the humans (A3 section 8).
- *Compute:* hours in the sandbox; well inside the H-B cap ($1,500).
- *Time to a first result (Judgment):* days after registration, one to three agent runs.
- *Variants.* (iii-b) Add other published all-order sets for He-like ions, for example Artemyev et al., Phys. Rev. A 71, 062104 (2005), arXiv:physics/0501079, whose abstract gives Z = 12–100, and YS19 (not read in this task). They start at higher Z than YPP22a, so **Judgment:** they would test YPP22a's numbers rather than shorten the extrapolation. (iii-c) Add new low-Z points: that is route (ii-b), with the precision table above. (iii-d) A small, cheap gain: A3's mean U_min falls from 0.0474 to 0.0460 if the lower-order coefficients a20–a60 carry no rounding (script, section 2). That is just below the 0.0464 at which O5 becomes possible, but only with u_model = 0, so it changes no conclusion of A3. I note it, and propose nothing.

### Route (iv): a better α⁸ estimate

**What it is now.** PYP21 estimates α⁸ by taking the hydrogenic 2s one- and two-loop results (`eq:ma8a`, `eq:ma8b`) and scaling them by the change in electron density at the nucleus (`eq:ma8c`), "pretending" that they are proportional to it. The uncertainty is set to one third of the value: 52 kHz for 2³S, 16 kHz for 2³P. The authors write that this "can be improved further once the α⁷m contribution is verified".

- *Would establish:* whether α⁸ is much larger than estimated (A1's hypotheses O1 and O2), and a sharper significance for the anomaly. It cannot remove the gap unless the 2³S α⁸ term is −0.319 MHz instead of +0.158(52): the opposite sign and twice the size (A1 section 1). A1 found the estimate's own shape (contact density) moves 2³P the wrong way (O1, disfavoured), so only a two-electron α⁸ term of a different shape could do it (O2, possible).
- *Sub-routes.*
  - (iv-a) **The one-loop 1/Z¹ α⁸ constant from R2's fit slope.** In A3's primary fit, G_nlog = b₀ + b₁x + b₂x², the slope b₁ carries the non-logarithmic one-loop 1/Z¹ α⁸ constant (the 1/Z¹ α⁸ logarithm is already subtracted in G_nlog, A3 section 1). It contributes 64 b₁ α⁸m to the Z = 2 level. The design (script, section 3) gives u(b₁) = 0.30 (2³S₁), 0.42 (2³P₀) and 0.40 (2³P₂) under the linear rule: 19, 27 and 26 kHz at Z = 2 (6, 8 and 8 kHz in quadrature). That is below the 52 kHz assigned to the whole 2³S α⁸ term, but above the 16 kHz for 2³P. It costs nothing beyond R2, but it carries the fit-form dependence that u_model measures for b₀, and b₁ absorbs part of the x² logarithms; it is an estimate, not a bound.
  - (iv-b) **The leading logarithms of the two-electron α⁸ terms.** The hydrogenic two-loop part has a ln³[(Zα)⁻²] term (−8/27 in `eq:ma8b`); the two-electron coefficients of the ln³, ln² and ln terms would need NRQED at α⁸ (as YPP23 did for the 1/Z¹ single logarithm c₁⁽⁸,¹⁾). **Judgment:** M–L, and it needs route (i)'s machinery first.
  - (iv-c) **A complete α⁸ calculation.** New theory that nobody has done for helium (literature search above). **Judgment:** years; this is the preregistered stretch H-C, after W6.
- *Main technical risk:* (iv-a) the slope depends on the fit form more than the intercept does (b₁ absorbs part of the x² logarithms), so it gives an estimate, not a bound. (iv-b) and (iv-c) need NRQED at α⁸ for a three-body system, which nobody has set up (**Judgment**). Any α⁸ value also rests on the α⁷ derivation it extends, which is why PYP21 ties a better estimate to verifying α⁷ first.
- *Compute:* (iv-a) none extra; (iv-b) sandbox algebra plus W1 numerics; (iv-c) open.
- *Time to a first result (Judgment):* (iv-a) with R2, days after registration; (iv-b) months, once route (i)'s machinery exists; (iv-c) years.

### Other routes found

| ID | Route | What it would establish | Main risk | Cost | Verdict (Judgment) |
|---|---|---|---|---|---|
| (v) | Use He-like-ion spectroscopy as a Z-dependent test: Li⁺, C⁴⁺ (I23: 2³S₁ → 2³P_J at 1 ppb, agreement within theory uncertainty, deviations ascribed to mα⁸) | The S−P difference of α⁷ as a function of Z | The anomaly is a shift common to 2³S and 2³P (A1); transitions cancel it. Experiments are outside this project | Reading only | Context, not a route for us |
| (vi) | Independent codes from another group: correlated B-splines for α⁴, α⁵ (F23) and partial α⁶ of Rydberg states (C26) | A second code for the lower orders; C26 already gives the 2³S ionization energy from its own Rydberg theory and the measured transitions, 0.019(10) MHz from the experimental extrapolation, so the Rydberg-series side of the experiment holds | They have not computed α⁶ or α⁷ for 2³S (abstracts) | Reading only | Supports A1's verdict that the experiment side is not the cause; possible comparison partner for W2 |
| (vii) | Positronium (PC26): a scalar boson large enough to explain helium would shift the positronium 1³S₁ → 2³S₁ interval by 0.25–0.85 MHz | Tests the new-physics reading, so a null result would favour a theory error | Experimental; outside this project | None | Track the literature |
| (viii) | Numerical re-evaluation of the published formulas: re-assemble PYP21 Table 5 from its printed formulas (C0), then the 64 operators (C4) and the second-order terms (C7) with our own basis | Catches assembly, transcription and numerical errors (the class of the YPP18 erratum) | Cannot see an error in a formula. C0 compares with a published table, so it needs a human decision before registration | S (C0); M (C4, C7) | Do C0 if the humans allow it; C4 and C7 come with W2 |
| (ix) | The singlet α⁷ (2¹S, 2¹P), only estimated today (±1.9 MHz for 2¹S, PPY17 Table 1) | Would make the 2¹S ionization energy (C21) a second test: is the anomaly triplet-specific? | New derivation; triplet simplifications do not apply (A2 section 1) | L | Later; after the triplet work |

## 3. Comparison

| Route | Classes it tests (A3) | Can it say which term? | Main risk | Compute | API budget | Time to a first result (Judgment) | Expert needed |
|---|---|---|---|---|---|---|---|
| (i-0) divergence bookkeeping | joins between parts (both errata were here) | yes, a leftover points to an operator | transcribing many intermediate formulas faithfully | sandbox | small, inside W4/W5 | 2–6 weeks | no, for the bookkeeping |
| (i-1) targeted δ³(r₁)/r₂ family, second scheme | (a) and (b) for the top suspect | yes | theory depth; adjudicating disagreements | sandbox + Spark hours | inside W4 | 1–3 months after the competence gate | yes |
| (i-2) complete W4, W5, W6 | (a), (b) | yes (Pass 1) | theory depth; common mode | Spark days per state | W4 + W5 + W6 caps | 6 months or more | yes |
| (ii-a) fully nonperturbative at Z = 2 | all, as one total | no | 150 times beyond reported precision; theory missing | far beyond Spark | not budgeted | years | yes, a specialist group |
| (ii-b) one-loop 1/Z¹ functions at low Z | (a), plus the 1/Z¹ part of α⁸ | which one-loop channel, yes | needs about 1/24 (Z = 5–9) to 1/150 (Z = 2) of YPP22a's absolute uncertainty | Spark days–weeks | not budgeted (deviation needed) | 6–12 months | yes |
| (iii) R2 (H-B) | (a) only | no (and not which side) | likely "unresolved" under the linear rule | sandbox, hours | H-B cap | days after registration | no |
| (iv-a) α⁸ slope from R2 | one-loop 1/Z¹ part of (c) | no | fit-form dependence | none extra | H-B cap | with R2 | no |
| (iv-b) two-electron α⁸ logarithms | part of (c) | partly | needs (i)'s machinery | sandbox + Spark | V or H-C | after W4 | yes |
| (iv-c) complete α⁸ | (c) | yes | new theory | open | H-C (not budgeted) | years | yes |
| (viii) numerical re-evaluation | numerics and assembly only | yes | blind to formula errors | sandbox (C0); Spark (C4, C7) | W2 | days (C0) | no |

## 4. Recommended order of work (Judgment)

1. **Before registration, if the humans agree:** (i-0) C1, the divergence bookkeeping, and A2's C8 (hydrogenic constants checked against an independent hydrogen reference), plus S6, which is already queued. Optionally C0 (route viii), which needs a human decision because it compares with a published table.
2. **First after registration: R2 (route iii), with one added secondary analysis.** Proposed X8: report the slope b₁ of the primary fit, with its linear and quadrature data uncertainty, as an estimate of the one-loop 1/Z¹ α⁸ constant (route iv-a). It changes no outcome of A3.
3. **W1 and W2, the competence gate,** as preregistered. They build the numerics that routes (i) and (viii) need, and W2 tests A1's α⁶ hypothesis (O3).
4. **Route (i): first (i-1), the targeted re-derivation of the δ³(r₁)/r₂ family in a second regularization, as the opening of W4; then the rest of W4 in Pass 1; then W5;** with W3 (the E_L numerics) running on the Spark in parallel. R2's outcome decides whether W4 starts at its 1/Z¹ coefficient (O1–O3) or at its higher orders (O5), as A3 section 6.5 fixes; under O4 or O6, W4 starts with the δ³(r₁)/r₂ family at every order.
5. **Route (ii-b), only on a trigger:** if R2 ends O1–O3, or if W4's own 1/Z¹ coefficient leaves the 1/Z¹ part as the leading candidate. It needs an expert in bound-state QED and its own budget line (a deviation). Its precision target is in the table of route (ii-b).
6. **Route (iv-b), then H-C,** after W6, as preregistered.
7. **Not recommended:** route (ii-a). Routes (v) and (vii) are experiments to follow, not work for this project. Route (ix) waits for the triplet results.

**Why this order and not another.**

- *Route (i) before routes (ii-b) and (iv) as the main line.* Of the feasible routes, it is the only one that tests class (b), where A2 found −8.3 α⁷m of 2³S that nothing checks (2.4 times the gap), and the only one that tests the top suspect, the δ³(r₁)/r₂ terms of E_exch, directly. (Route (ii-a) would cover class (b) too, but only inside one total, and it is not feasible.) Routes (ii-b) and (iii) test class (a), plus, for (ii-b), the one-loop 1/Z¹ piece of (c); route (iv) tests class (c) only. A3's default ranking puts class (b) before (a), because nothing checks (b) while YPP23's comparison at least looks at (a) (A3 section 6.5), so a plan that put (ii-b) first would spend its largest effort on the class that already has a check.
- *R2 first even though it will likely be unresolved.* It costs hours, it is preregistered, it is the only result the project can have in days, and A3 fixes in advance how its outcome moves W4's starting point. The α⁸ slope (X8) comes free with it.
- *The targeted (i-1) before the complete (i-2).* It costs a fraction of W4, it is decisive for one specific hypothesis (a coefficient change of −1.18 in one term, P-002), and it exercises the whole chain (derivation, second regularization, operator numerics) on one term before the expensive full pass. If the expert gate is not met, (i-1) is also the largest piece that might still be defensible to publish as a toolkit result.
- *(i-0) and C8 before registration.* Both errata were in how parts are joined (A2 section 6), and (i-0) is the cheapest test of that class. It produces the transcribed intermediate formulas that (i-1) and (i-2) need anyway.
- *Route (ii-b) deferred, not dropped.* It is the only way to make the 1/Z¹ test decisive under the linear rule. But its precision target (about a tenth of YPP22a's absolute uncertainty or better, at lower Z where the calculations are harder) and its need for a bound-state QED code make it a research project of its own. It should start only if the cheaper routes point at class (a).
- *Route (iv) mostly deferred.* A better α⁸ value closes the gap only if the true 2³S α⁸ term is about −2 times the estimate, and A1 found that an error of the estimate's own shape would move 2³P the wrong way (O1, disfavoured); only a two-electron α⁸ term of another shape could do it (O2, possible). Finding such a term means the complete α⁸, which is new theory. Its cheap piece (iv-a) runs with R2.
- *Route (ii-a) not taken.* The precision is two orders of magnitude beyond what the method reports today, and the radiative part is not developed (JFM21, MM23 abstracts).

**Budget check (Judgment).** Steps 1–4 fit the preregistered caps: R2 and X8 inside H-B ($1,500); W1 and W2 inside their caps; (i-0) and (i-1) inside W4 ($3,000). Logged spend so far is $59 (tools/agent_preflight.py, 2026-12-12). Route (ii-b) has no cap today; starting it needs a DEVIATIONS.md entry.

## 5. What would change this recommendation

- **R2 gives O1 or O3** (a hint or a disagreement at 1/Z¹, gap-compatible): W4 and W5 start at their 1/Z¹ coefficients (A3), and route (ii-b) at Z = 5–9 becomes worth an expert's opinion.
- **R2 gives O5** (possible only under the quadrature rule, or with u_model ≈ 0 and exact lower-order coefficients): class (a) is out; W4 starts at 1/Z² and beyond, and route (iv-b) moves up.
- **(i-0) leaves a finite remainder** in the cancellation of divergent terms: that operator goes to the top of W4 or W5 at once.
- **No expert by the end of month 2** (PREREGISTRATION.md section 4): route (i) stops after (i-0) and (i-1)'s toolkit; publish R2, H-0 and the toolkit.
- **Someone publishes an independent α⁷ or α⁸ for helium:** re-plan; the comparison becomes three-way.

## 6. Proposals for the humans

1. Decide whether C1 (route i-0) and C8 may run as `setup` tasks before registration, and whether C0 may (A2 already asks).
2. Add X8 (route iv-a) to the A3 plan as a secondary analysis that is reported only.
3. Record in the preregistration that route (ii-b) is not funded and would need a deviation with its own cap.
4. Step 4 runs W3 in parallel with the opening of W4, while the preregistration's milestone table puts W3 first in months 3–4. Decide whether to change the draft now, or to keep the preregistered order (then (i-1) waits for W3).
5. If agreed, turn the order of section 4 into task entries (I did not add tasks).

## 7. Limits of this analysis

- The new papers were read as abstracts only. Statements about their precision quote the abstracts; nothing in them was checked.
- The literature search covered arXiv titles and abstracts with the queries listed; papers not on arXiv, and wording I did not search for, would be missed.
- Costs and times are judgments, not measurements, except the cited S8 runtime. Nobody has benchmarked a bound-state QED code or an NRQED derivation in this project.
- The route (ii-b) table is a design calculation: the new-point uncertainty is an assumed input, not a feasibility statement. It assumes A3's primary fit form holds down to Z = 2, ignores u_model, and assumes the lower-order coefficients are known to the stated digits.
- No QED correction was computed and no number of ours was compared with a published value.
