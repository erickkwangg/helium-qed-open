# N5 — How Rydberg-helium theory treats retardation

Task N5 in [../TASKS.md](../TASKS.md) (`waived`, `planning`). **Exploratory** (DEVIATIONS.md D-007). Written 2026-12-15 by the lead agent (claude-opus-5-5, GitHub Actions). This is a literature task. The only computation is one SymPy script that checks printed formulas against each other. No helium energy is computed here. Every number quoted from RV2 is RV2's estimate, labelled as such in [../../CLAIMS.md](../../CLAIMS.md) (P-049, P-050). Sentences marked *judgment* are opinions with reasons.

Files:
- `n5_fetch_records.py` → `n5_fetch_records_output.json`: OpenAlex records (title, authors, volume, page, abstract) for 22 DOIs. The Phys. Rep. DOI of Feinberg, Sucher and Au 1989 returned 404. Statements below that rest on an abstract cite this file. After the rebase onto RV2's parallel work, four DOIs named in RV2 REPORT section 2.9 were added (AM90, SRH97, SL99, DR89); 21 of 22 were found.
- `n5_check_printed_kernel.py` → `n5_check_printed_kernel_output.txt`: exact (SymPy) checks of the printed kernel (section 4). Written without reading RV2's scripts.

## 0. Answers

1. **How the theory treats the retarded interaction without expanding in α.** Between 1978 and 1989 it was treated as an **effective potential V(r)** between the He⁺ core and a distant outer electron. The photon integral is kept whole, so V(r) is exact in α·r. The core enters only through its dynamic dipole response, the polarizabilities α_d(ω) and β(ω).
   - The far zone (r ≫ 137 a₀) was done first, by Kelsey and Spruch 1978: V → +(11/4π) α α_d/r⁵.
   - The complete form, valid for "r greater than several a₀", followed by two independent routes:
     - dispersion theory, Au, Feinberg and Sucher 1984;
     - Coulomb-gauge time-ordered perturbation theory, Babb and Spruch 1987, whose abstract says it is "identical to the main result" of the dispersion approach. Au 1986 rederived it from all Coulomb-gauge time-ordered diagrams; Au 1985 and 1988 added higher multipoles and finite-mass terms.
   - Babb and Spruch 1988 evaluated the shifts ΔE_ret(n, l) numerically, "not limited to the case of a Rydberg outer electron".
   - Modern helium theory (Pachucki, Yerokhin, Patkóš and co-workers) treats the same physics **only order by order in α**. Its nD papers do not mention retardation or Casimir at all (section 2.4).
2. **Is the near-zone expansion known to contain half-integer powers, or terms like RV1's model?**
   - **Terms like RV1's model: yes.** RV1's model is one diagram (one mechanism) of the same two-photon exchange. The literature potential contains all of the diagrams.
   - **Half-integer powers: not in anything I could read.** The printed small-r expansions run in integer powers of 1/r (α²/(Z²r⁴), then 3β/r⁶, …). Babb and Spruch 1988 give V as "an expansion in powers of 1/r", but I could see only the abstract.
   - The half-integer term exists in the printed formula (N3 found it for RV1's kernel; RV2 for the complete kernel, a_c = −848√2 π^{3/2}/231). I found no source that states it. Whether it is in the 1984–1989 originals stays open: they are paywalled and I did not read them.
3. **What the literature predicts for 3D states.**
   - I found **no published number for the retardation energy beyond α⁶ of a low-n D state**.
   - The tables of Babb and Spruch 1988 are the most likely place for one; not seen.
   - The only 3D number from the literature potential is RV2's: −0.866 α⁷m = −0.118 MHz for a hydrogenic 3d electron, an estimate under a frozen core.
   - The literature's validity claim ("r greater than several a₀") covers the 3d region (RV2: 93% of its value comes from ρ = 3–15 a.u.).
   - The experimental tests I found are on high-L Rydberg states, mainly n = 10, L ≥ 4, at larger distance (s ≈ 4 instead of 0.1–0.4). Their outcome was mixed:
     - confirmed to 10% in 1990, and to about 1% in 1999;
     - a 1995 measurement said "either the expected long-range Casimir effect is not present, or the presence of new long-range physics";
     - the 1999 paper found "systematic discrepancies" at the 1 kHz level "which cannot be accounted for by suggested additional retardation corrections".
     I found no later resolution (section 2.3).
4. **What this implies for RV1's 3³D₁ tension** (*judgment*, section 5):
   - The literature backs RV2's correction of RV1. The relevant function is the complete potential, which predicts a slightly *larger* 3D shift than RV1's model, so the tension does not go away on the theory side.
   - The literature adds two caveats:
     - I found no experimental test of the potential at 3D distances;
     - the n = 10 experiments confirmed the leading retardation terms, but they ended with unexplained discrepancies of about 1 kHz. That is the size of the part beyond those terms, so they never isolated it (section 2.3; RV2 REPORT section 2.9 reads the record the same way).
   - Neither caveat is evidence against the potential. Both mean the 3D comparison rests on a formula untested at those distances, as well as on contested data.

## 1. What I read

| Key | Reference | What I read | Version |
|---|---|---| --- |
| BAB10 | J. F. Babb, "Casimir effects in atomic, molecular, and optical physics", arXiv:1007.1440 | LaTeX source, sections on the electron–ion potential | v1 |
| BAB01 | J. F. Babb, "Casimir-Polder effects in Rydberg atoms" (historical note, https://lweb.cfa.harvard.edu/~babb/Bab01.pdf) | full text | PDF (hash in section 7) |
| SUC96 | J. Sucher, "Quantum field theory and the helium atom: 101 years later", arXiv:hep-ph/9612330 | LaTeX source, section on retarded van der Waals forces | v1 |
| W19 | Wienczek et al., arXiv:1904.02015 | LaTeX source, searched | v2 |
| Y20 | Yerokhin et al., arXiv:2006.05115 | LaTeX source, searched | v2 |
| PYP20 | Patkóš, Yerokhin, Pachucki, arXiv:2004.12728 | LaTeX source, searched | v2 |
| PYP21 | Patkóš, Yerokhin, Pachucki, arXiv:2103.01037 | LaTeX source, searched | v2 |
| WY17 | X.-F. Wang, Z.-C. Yan, arXiv:1701.06339 | LaTeX source, introduction | v1 |
| P05 | K. Pachucki, "Relativistic corrections to the long range interaction between closed shell atoms", arXiv:physics/0510277 | LaTeX source, searched | version not queried |
| DR25a | Bondy, Drake, McLeod, Petrimoulx, Qi, Zhong, arXiv:2501.06096 | LaTeX source, conclusion | v1 |
| DR25b | Drake, Bondy, Hallett, Najem, arXiv:2510.17495 | LaTeX source, section on QED corrections | v2 |
| abstracts | KS78a, KS78b, AFS84, AU85, AU86, BS87, BS88, AU88, AU89, BS89, HDAL90, DR90, HES92, DY92, SRH95, EWD09, PAC05 (DOIs in `n5_fetch_records.py`) | abstracts only (OpenAlex) | `n5_fetch_records_output.json` |

Full hashes are in section 7.

**Not read (paywalled, no open copy found):** Kelsey and Spruch 1978 (doi:10.1103/PhysRevA.18.15, 18.1055); Au, Feinberg and Sucher 1984 (doi:10.1103/PhysRevLett.53.1145); Au 1985, 1986, 1988, 1989; Babb and Spruch 1987, 1988, 1989; Feinberg, Sucher and Au, Phys. Rep. 180, 83 (1989); Drake's chapters (Long-Range Casimir Forces, Plenum 1993, pp. 107–217; Adv. At. Mol. Opt. Phys. 31, 1 (1993)); Drake and Yan 1992 (doi:10.1103/PhysRevA.46.2378): the open copy on core.ac.uk returned a bot-check page; Storry, Rothery and Hessels 1995 and its long paper (doi:10.1103/PhysRevA.55.967); Au and Mesa 1990 (doi:10.1103/PhysRevA.41.2848, identified from RV2 REPORT section 2.9 after the rebase; its abstract is in the records file). RV2, running in parallel, read Drake 1989 (doi:10.1088/0953-4075/22/23/001) and Drake and Yan 1992 from page images in the University of Windsor repository (REPORT section 2.9). I did not read them.

So **every equation number below is in BAB10 (arXiv:1007.1440v1)**, and only abstracts are used for the originals. RV2's task text asked N5 for the equation numbers inside the 1984 and 1987 originals. That part is **not done**: it needs library access.

Nothing in the sources asked me to act outside the rules.

## 2. The literature, by approach

### 2.1 Far zone: Kelsey and Spruch 1978

- KS78a (abstract): for a heliumlike ion with the outer electron in n > l ≫ 1, an analysis of "the time-ordered Feynman-like graphs that contain one or two instantaneous or transverse photons" gives a retardation correction 11e²ħα_d/(4πmcR⁵) to the −e²α_d/(2R⁴) polarization potential. The abstract prints the exponent as R² (a garbling also noted by RV2); the title says "R⁻⁵". Bernabéu and Tarrach found the identical term for a charged particle and a neutral system.
- KS78b (abstract): the nonadiabatic R⁻⁶ potential is cancelled by retardation at R ≫ a₀/α.
- BAB10 prints this as eq. `KSBT-EM`, V ~ (ƛ_C e²/(4πr⁵))[11α_e + 5α_m], and eq. `ION-LONG`, U = −½e²α_d r⁻⁴ + (11/4π) ƛ_C e² α_d r⁻⁵. The next far-zone term is eq. `ion-asymp`, +(23/4π)(e²ƛ_C/a₀²) γ(0)/r⁷ (Feinberg and Sucher 1983).
- In atomic units: **+(11/(4π)) α α_d/r⁵**, repulsive. Checked against the complete formula in section 4.

### 2.2 The complete potential, valid down to several a₀

- **AFS84** (abstract): energy shifts in helium Rydberg states "due to retardation corrections to the two-photon exchange potential", from a dispersion-relation analysis (BAB10 text before eq. `ION-ALL`). At n = 10 the shift of level spacings was "at the accuracy of existing measurements".
- **BS87** (abstract): extends the time-ordered-diagram calculation with nonrelativistic electrons and "obtain[s] an expression for V(r) valid for r greater than several a₀". It is "identical to the main result of a recent dispersion theoretic approach". The physical picture: each partner is characterized by α_d(ω) for r ≳ 137 a₀. Adding the nonadiabatic dipole polarizability β(ω) carries the result down to several a₀.
- **AU86** (abstract): all time-ordered two-photon-exchange diagrams in Coulomb gauge, Coulomb and transverse photons, recovering Feinberg and Sucher's covariant dispersion-theory potential; "terms up to the order of (ƛ_e/R)² … compared to the classical electric dipole polarization potential".
- **AU88** (abstract): multipole, nonadiabatic and finite-mass corrections of two-Coulomb-photon exchange, on an equal footing.
- **AU85** (abstract): higher multipoles of the retarded potential, expressible through the hydrogen dipole oscillator strengths for a hydrogenic core.
- **AU89** (abstract): "The Breit correction only accounts for part of the transverse photon exchange correction" in helium Rydberg states. The remaining leading corrections are given as effective potentials, with "relevance to the Casimir correction potential in various limits". *This is the closest match to N1's question*, and it is not open.
- **BAB10's printed form** (attributed to BS87): eq. `ION-ALL`, V(r) = (e²/π) ƛ_C lim_{μ→0} ∫₀^∞ dk e^{−μk} k⁴ F(k) I(kr), with F(k) = Σ_u f_u/[E_u0(E_u0 + E_k)] and I(x) from eq. `CP-trig`'s text. Eq. `KSBT-full` writes the same thing through α_d(k)α_out(k) and β(k) − β, with α_out(ω) = −e²/(mω²) (eq. `alpha-out`).
- **BS88** (abstract): ΔE_ret(n, l) numerically, in the dipole approximation, with pseudostates for He⁺, "for a range of values of n and l", "not limited to the case of a Rydberg outer electron". Also analytically with pseudostates, and V_ret(r) "as an expansion in powers of 1/r". It discusses the effects of exchange, higher multipoles and finite nuclear mass (the abstract is cut there).
- **BS89** (abstract): the same formalism for many-electron cores. It reports that the n = 10 helium experiments gave "a weak confirmation" of the Casimir shifts.

### 2.3 Rydberg-helium theory and experiment (Drake, Drachman, Hessels, Lundeen)

- Two pictures were compared:
  - "standard atomic theory" (SAT): variational wave functions with Breit–Pauli and α³ (Araki–Sucher) QED operators, that is, retardation order by order;
  - the "long-range interaction" picture (LRI): the polarization-potential expansion plus the retarded potential.
- **HDAL90** (abstract, n = 10, L = 4–7, sixteen intervals below 1 kHz): the data "confirm the predicted contributions from 'retardation' forces due to two-photon exchange to better than 10%".
- **DY92** (abstract): SAT and LRI "come into agreement, thereby resolving what appeared to be a discrepancy". An excerpt shown by a search engine (not the paper): if the "small residual Casimir-Polder modifications, denoted by Au and Mesa as ΔV″_ret, are added to SAT", SAT should agree with LRI at high L.
- **SRH95** (abstract): the n = 10 ⁺F₃–⁺G₄ interval (the authors' labels for singlet–triplet-mixed levels) to 200 ppb, 2017.3258(4) MHz. Against "recent high-precision variational calculations", "the comparison indicates either that the expected long-range Casimir effect is not present, or the presence of new long-range physics". The long paper (SRH97, doi:10.1103/PhysRevA.55.967, abstract) measured 2017.3254(4) MHz and reports "a disagreement between theory and experiment".
- **SL99** (Stevens and Lundeen, doi:10.1103/PhysRevA.60.4379, abstract; 7G–H, 7H–I, 9G–H, 9H–I, 10G–H): agreement "up to the level of about 1 kHz", which "confirms the importance of retardation to the intervals with about 1% precision". But "at the 1 kHz level, however, systematic discrepancies are seen which cannot be accounted for by suggested additional retardation corrections".
- **DR89** (Drake, J. Phys. B 22, L651, abstract): 10D–10H eigenvalues compared with the 10G–H and 10F–G measurements, "interpreted in terms of predicted long-range retardation corrections"; "small residual discrepancies persist".
- **AM90** (Au and Mesa, doi:10.1103/PhysRevA.41.2848, an addendum to AU89; abstract): numerical values of the correction potential "beyond the Coulomb-Breit and the Araki-Sucher interaction potentials". This is the ΔV″_ret that Drake and Yan 1992 add to standard theory.
- I found no source after 1999 that settles the discrepancies. Lundeen's review (Adv. At. Mol. Opt. Phys. 52, 161 (2005)) is the place to look; not read.
- **HES92** and BAB10 (section "An electron and an ion"):
  - Au 1985's dispersion theory gives the next relativistic term as (9/16)α²r⁻⁶. Hessels 1992's perturbation theory and Drake 1992 disagree with it.
  - BAB10 calls this "an unresolved discrepancy between the dispersion theoretic result and perturbation theoretic results at O(α² r⁻⁶) for small r" (as of 2010). It is a term of order mα⁴, beyond the dipole potential.
- **Modern Drake-group work** (DR25a, DR25b):
  - higher-order QED for np Rydberg states is estimated by 1/n³ scaling from n = 2;
  - at n = 24 long-range "Casimir-Polder effects may become significant" only once the theory reaches "well below 1 kHz" (DR25a, conclusion).
  - RV2's estimate for 24p is −0.33 kHz, consistent with that.

### 2.4 Modern NRQED (the theory the project tests)

- Retardation enters order by order. In PYP20 it is the "retardation order" of each diagram in the large-k expansion (PYP20 table of diagrams, and sections on E₁, E₃–E₆ and the low-energy retardation correction).
- No citation of the Casimir literature appears in W19, Y20, PYP20 or PYP21: a text search for "Casimir", "Polder", "Kelsey", "Spruch", "Feinberg", "Sucher" and "Babb" finds nothing.
- The **nD papers** (W19 v2, Y20 v2) contain no occurrence of "retard", "Casimir" or "long-range". Their α⁷ part for D states is the hydrogenic-scaled radiative estimate (RV2 REPORT section 1.4).
- So the two literatures do not cite each other. The modern n = 2 and n = 3 theory has the terms of the potential through α⁶ (and through α⁷ at n = 2) but not the sum (*judgment*, from the text searches).

## 3. The near zone: what is known about its expansion

- **Printed:** BAB10 eq. `KSBT-short`, for r of "a few a₀":
  U + V ~ −½e²α_d r⁻⁴ + 3β r⁻⁶ + (α²/Z²) r⁻⁴ + …, with β = 43/(8Z⁶).
  The atom–atom analogue (eq. `dip-dip`) is −C₆/r⁶ + α²W₄/r⁴ + O(α³/r³), where W₄ is traced to the Breit–Pauli orbit–orbit term (BAB10 eq. `W4`). AU89 (abstract) identifies the remaining transverse-photon terms beyond Breit; its formulas are not open.
- **Not printed anywhere I could read:**
  - the α⁵ term −7α³/(6πr³) of the electron–ion potential;
  - the α⁶ term Z²α⁴/(3r²);
  - the α⁷ logarithm with the constant −193/165;
  - any half-integer power.
  RV2 derived all four from eq. `ION-ALL` (P-049). N3 derived the analogues for RV1's kernel (P-051).
- **The half-integer term.**
  - At small s = Z²αr, both kernels give T − (α⁷ truncation) → a√s. That is an energy of order mα^{7.5} with a ρ^{−1/2} dependence:
    - RV1's kernel: a = 16π^{3/2}(4 − 53√2)/231 (N3, exact);
    - complete kernel: a = −848√2 π^{3/2}/231 (RV2, exact).
  - RV2 and N3 trace it to the ε^{−7/2} high-energy tail of the 1s oscillator strength.
  - BAB10's "small r" expansions are written in integer powers. BS88's "expansion in powers of 1/r" is the most likely place where this term would have shown up (or been missed); not seen.
- **Is a half-integer power plausible in NRQED?** (*judgment*, not computed)
  - The usual NRQED expansion of a bound-state energy runs in integer powers of α and powers of ln α.
  - The √s term comes from photons of energy k ~ c/ρ ~ mα (for ρ ~ 1 a.u.) absorbed by the core electron at excitation energy ε ~ k. That means core-electron momenta of order m α^{1/2}, which is not one of the standard NRQED scales (m, mα, mα²).
  - So either a complete NRQED treatment has a region that produces α^{7.5}, or the √s term is an artefact of the potential's assumptions (static outer electron, nonrelativistic core) at those energies.
  - I found no literature on this. **N1 should decide it in code**, for example by checking whether the √s term survives when the outer electron's recoil (its p·A coupling and kinetic energy) is kept.
  - It does not affect the 3D number, which is computed to all orders in s; it matters for how the remainder is labelled.

## 4. Checks of the printed formulas (exact, `n5_check_printed_kernel_output.txt`)

- **Moments of I(x).** With an e^{−μx} regulator (μ → 0, the limit in eq. `ION-ALL`), M(j) = ∫₀^∞ x^{j−1} I(x) dx gives:
  - M(2) = π/2, M(3) = 7/6, M(4) = π/2, M(5) = 11/4, all exact;
  - M(5)/π = **11/(4π)**: the far zone of eq. `ION-ALL` with F(0) = α_d reproduces Kelsey–Spruch (eq. `ION-LONG`) exactly;
  - all four agree with RV2 REPORT section 2.2;
  - small-x behaviour: I(x) → (22/15)/x, the residue behind the α⁷ logarithm (RV2: 22/15). This is a second derivation of these moments, by a different method (analytic continuation of Γ-function integrals), but not blind (I had read RV2's report).
- **A misprint in BAB10.**
  - The text after eq. `KSBT-full` prints F(k) = α_d(k) − 2(k/α)β(k) with β(k) = ½ Σ f_u/[E_u0(E_u0² + E_k²)].
  - This does **not** reproduce the F(k) printed after eq. `ION-ALL`, Σ f_u/[E_u0(E_u0 + E_k)], whether α_d(k) is read at real or imaginary frequency.
  - It does, exactly, if β(k) has E_u0² − E_k², with α_d at real frequency (BAB10's definition after eq. `CP`) and E_k = ħck.
  - Both signs give the same static limit, β(0) = ½S(−3) = 43/(8Z⁶) for a hydrogenic core (the value printed after eq. `KSBT-short`; S(−3) not recomputed here), so the static value cannot tell them apart. The difference matters only for k > 0.
  - RV2 used eq. `ION-ALL`'s F(k) directly, so **no RV2 number is affected**. N1 should not take β(k) from BAB10's printed line.
- The reading E_k = ħck (photon energy), which RV2 assumed because BAB10 does not define E_k, is the only reading under which the two printed forms of F(k) agree. It is therefore supported, though not proven.

## 5. What this means for RV1's 3³D₁ tension (*judgment*)

1. **The theory side.**
   - The literature's answer to "what is the retardation energy of a distant electron outside a 1s core, without the α expansion" is the AFS84/BS87 potential. Two groups derived it by different methods, it is claimed valid down to several a₀, and its limits check exactly (section 4; RV2 P-049).
   - Nothing I read suggests it fails at 4–13 a.u. or that it over-predicts there.
   - So the predicted 3D shift is RV2's −0.12 MHz, not RV1's −0.10. The literature supports RV2's conclusion that RV1's first escape ("the model over-predicts at 10 a.u.") is closed.
2. **Untested at 3D distances.**
   - The experimental tests I found are on high-L states, mainly n = 10, L ≥ 4 (hydrogenic ⟨r⟩ = (3n² − L(L+1))/2 = 122–140 a.u., s = Z²α⟨r⟩ ≈ 3.6–4.1 for L = 7 to 4: the intermediate-to-far zone).
   - The 3d value comes from s = 0.1–0.4, a zone where the n = 10 tests say nothing directly.
   - The α⁶ test of RV2 (the potential's Z²α⁴/(3r²) reproduces Y20's nD mα⁶ spin average to 1–2%) is the only check at 3D distances, and it is of one order, not of the sum.
3. **The 1995 n = 10 result.**
   - SRH95 reported that its F–G interval favoured "no Casimir effect, or new long-range physics".
   - If that had stood, it would be the one piece of published evidence on the side of the triplet route (Luo 2016), which says the 3D shift is absent.
   - L = 3 (F states) is a low angular momentum for the polarization picture, and a disagreement there could equally come from the nonrelativistic or relativistic theory of the F state.
   - The 1999 measurements (SL99) confirmed retardation to about 1% but left 1 kHz "systematic discrepancies" that the suggested extra retardation corrections did not explain. **I found no resolution after 1999.** The n = 10 record therefore neither supports nor refutes the part beyond the leading terms, which is what the lead needs (RV2 REPORT 2.9: 0.18–0.45 kHz at n = 10).
4. **The open O(α² r⁻⁶) discrepancy** (Au 1985 against Hessels 1992 and Drake 1992; BAB10):
   - It is an mα⁴ term. Y20 takes its mα⁴ from Breit–Pauli with full wave functions, so it does not enter the beyond-α⁶ shift.
   - It does show that the dispersion-theory potential beyond the dipole term was not settled as of 2010. RV2's "dipole approximation ≲ 1% at 3d" is an estimate, not a literature result.
5. **No published beyond-α⁶ number for 3D exists in what I read.** RV2's −0.118 MHz therefore cannot yet be checked against the literature; BS88's tables are the best candidate. Until then the 3D comparison rests on:
   - the contested data (RV2 section 1.7);
   - a literature formula that is well checked in its limits but untested at these distances.

   That is consistent with RV2's verdict "open". The literature adds no argument that rescues the lead at 3D and none that kills it.

## 6. For N1 and for the owner

- **N1:**
  - target function: the f_c kernel of eq. `ION-ALL` (as RV2 proposed);
  - take F(k) from eq. `ION-ALL`, not from BAB10's printed β(k) (section 4);
  - decide in code whether the √s term survives outer-electron recoil (section 3);
  - AU89 and BS88 are the papers to compare with if someone obtains them.
- **Library tasks** (proposed; no task entry added; a human or an agent with access would need to do them):
  1. Read AFS84, BS87, BS88 and AU89 for equation numbers, any half-integer term, and any table entry for n = 3, l = 2.
  2. Read SRH97 (doi:10.1103/PhysRevA.55.967), SL99 (doi:10.1103/PhysRevA.60.4379) and Lundeen 2005 for how the n = 10 discrepancies ended.
  3. Read Au and Mesa 1990 (doi:10.1103/PhysRevA.41.2848) for its ΔV″_ret formulas.
- **Transcriptions:** none of the formulas here has had a blind second transcription; they are used only for the exact consistency checks in section 4.

## 7. Source hashes (e-prints and files as served on 2026-12-15)

```
43f1df085a836e467fb15909fc51f5a49e6d419f51eb2f8a0157be6e4c64a2f3  arXiv:1007.1440 v1
83988fec20d1bc45620d0e44008d090eacffbf3143af40a773e6d18c4f76eb5e  arXiv:hep-ph/9612330 v1
7b5302b1ee1e2ad94ffaf434bb003f74bbf1e0d96fad9becd4109acbba94adef  arXiv:1904.02015 v2
fc1c72c9bf267c63f8851d32dec440a93af6fa92b594cf5fca7779195e656941  arXiv:2006.05115 v2
e5d6fb59bac8f92b9a4f36ae3f3de03010c6a75bf22a22ee84d446e92cbe4c53  arXiv:2004.12728 v2
baae273ad400cb3ac6df6618194c67a4155e19980597f49e2ce2c573ca81488d  arXiv:2103.01037 v2
9b32af02de54204f65cd408557d0e54243b9e3401fceee052d740e45e9886f27  arXiv:1701.06339 v1
14c95906453b307f319f13cd2a9ca093eff5546f7bc6c9ac08f285afbbedb2cb  arXiv:physics/0510277
f585f6b935e2c0b2edae9e21da08513c033571a84885e2de7924aeb5ed8375ce  arXiv:2501.06096 v1
7b4e4ed531ecb9f79e7521c4b62da1e7ae7fa8d2c552de2962ba422ee9ebf2ea  arXiv:2510.17495 v2
c525fdf0a5de4865e0b130b7435c64d0149ae23a746eef42197eb64f4a01ed21  Babb, Bab01.pdf (lweb.cfa.harvard.edu/~babb/Bab01.pdf)
```

The versions are those the arXiv API listed as current on 2026-12-15, except physics/0510277, whose version I did not query.

## 8. Reconciliation with RV2 REPORT section 2.9 (pushed in parallel during this run)

RV2's reviewer added section 2.9 and claim P-052 while this task ran. I read them after rebasing, after sections 0–7 above were written.

- **What RV2 adds:**
  - Drake 1989 and Drake–Yan 1992 print the short-range form (α²/Z²)x⁻⁴ − (7α³/(6π))x⁻³ + O(α⁴/x²): the first two terms of the near-zone expansion, both integer powers.
  - RV2's coding of eq. `ION-ALL` reproduces eight published n = 10 values (Babb–Spruch 1988 as quoted by Drake 1989; Au–Mesa as tabulated by Drake–Yan 1992, Table XXIII) to the last printed digit.
  - That includes the part of the n = 10 values that comes from ρ = 3–15 a.u., to about 1 part in 1000.
- **What changes in this note:**
  - Section 5, point 2 said the formula is "untested at 3D distances". That stays true *experimentally*.
  - As a *theory* check, the formula and its numerics now agree with the published evaluations of Babb–Spruch and Au–Mesa in the 3d window.
  - So the remaining doubt is about physics (does the potential describe helium at 3–15 a.u.?), not about transcription or numerics.
- **What does not change:**
  - no source states a half-integer term;
  - no published beyond-α⁶ number for n = 3 was found;
  - the misprint in BAB10's β(k);
  - the √s question for N1;
  - the judgment that the 3D test stays open.
- **RV2's framing agrees with section 2.4:** the shift under test is the standard Casimir–Polder correction of the Rydberg literature (ΔV″_ret beyond its α⁶ term), which the published 3D theory (Y20) does not include.
- **I did not check RV2's eight numbers.** I read neither Drake 1989 nor Drake–Yan 1992.
