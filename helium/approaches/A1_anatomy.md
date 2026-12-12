# A1 — Anatomy of the gap

Task A1 in [../TASKS.md](../TASKS.md) (`setup`, `planning`). Written 2026-12-12 by the lead agent (claude-opus-5-5, GitHub Actions run 48938258825).

**What this is.** A planning analysis written before the preregistration is posted. It computes no QED correction, and it compares nothing of ours with a published value. Every number below is either a published number or arithmetic on published numbers, done by [a1_gap_arithmetic.py](a1_gap_arithmetic.py) (run it from the repository root; its output is quoted here). Statements marked **Judgment** are opinions with their reasons. Verdicts are *favoured*, *possible* or *disfavoured*. The ranking in section 6 ranks hypotheses by judgment from published facts. It is not the H-B ranking, which task R2 produces after registration.

## Sources

Keys as in [../targets/SOURCES.md](../targets/SOURCES.md): PYP21 (arXiv:2103.01037v2), PYP20, PYP21r, YPP18, YPP22a, YPP22b, YPP23 (arXiv:2211.17062v1), PPY17 (arXiv:1704.06902v4), C25 (arXiv:2501.02983v1). New in this task (LaTeX sources read 2026-12-12):

| Key | Reference | Used for |
|---|---|---|
| B25 | Bondy, Drake, McLeod, Petrimoulx, Qi, Zhong, *Theory for the Rydberg states of helium: comparison with experiment for the 1s24p ¹P₁ state (n = 24)*, arXiv:2501.06096v1 | n = 24 singlet and triplet comparisons (abstract; discussion after its Table IV) |
| D26 | Drake, Bondy, *Theory for the Rydberg states of helium: quantum defect extensions and comparison with experiment up to n = 102*, arXiv:2606.00814v1 | 2³S₁ ionization energy from 28 transitions without series extrapolation (abstract) |
| CFA26 | Cong, Ficek, Abdullin, Kozlov, Budker, Phys. Rev. D (2026), arXiv:2602.09743v1 | ³He offset; new-boson analysis (Table 1, label `tab:DeltaE`; abstract; conclusion) |
| DKS26 | Delaunay, Karr, Soreq, review, arXiv:2602.20750v1 | Status of the field (section on helium, around line 905 of the source) |
| NR21 | *Analysis of nonresonant effects in the two-photon spectroscopy of helium*, arXiv:2103.14365v4 | Line-shape effects in 2³S–n³D experiments (abstract) |
| C21 | Clausen et al., Phys. Rev. Lett. 127, 093001 (2021) | 2¹S₀ ionization energy. Not on arXiv; **not read**; cited only through C25 and B25 |
| C25b | Clausen et al., Phys. Rev. Lett. 134, 223001 (2025) | ³He 2³S₁ ionization energy. Not on arXiv; **not read**; cited only through CFA26 Table 1 |

Numbers used here that are not yet in `../targets/reference_values.yaml` are single readings made in this task and have not been blind-checked. They are listed in section 8.

## 1. The gap in the paper's own units

Sign convention: PYP21 tabulates level energies relative to the He⁺ threshold (negative); C25 tabulates ionization energies (positive). Below, δ(X) = E(X, theory) − E(X, true) for a level X. A positive δ means the theory puts the level too high, that is, not bound enough.

| Quantity | Value | Source |
|---|---|---|
| E_I(2³S₁), experiment | 1 152 842 742.7082(55)stat(25)sys MHz | C25 Table 4 (T-001) |
| E_I(2³S₁), theory | 1 152 842 742.231(52) MHz | PYP21 Table 6 "Total" (T-003) |
| Gap E_I(exp) − E_I(theory) = δ(2³S) | **+0.4772 MHz**; u = 0.052 (theory) and 0.0060 (experiment); 0.0523 in quadrature, 0.0580 linear | arithmetic |
| 1 α⁷m in frequency units | 2R∞cα⁵ = 0.136 154 4 MHz (constants of PYP21 Table 6 caption). Ratio E⁽⁷⁾[MHz]/E⁽⁷⁾[α⁷m] in PYP21 Table 5: 0.136 154 1 | arithmetic |
| Gap in α⁷m | **3.505(384) α⁷m**: the theory must add −3.505 α⁷m to the 2³S level | arithmetic |
| Gap in α⁸m (1 α⁸m = 0.9936 kHz) | **480 α⁸m** | arithmetic |
| Gap / theory uncertainty | 9.2 | arithmetic |

C25 quotes the same difference as 476(54) kHz; D26 finds 0.474(52) MHz from 28 measured transitions to Rydberg states with n ≤ 102 and its own Rydberg-level theory.

### Gap as a fraction of each α⁷ term (PYP21 Table 5, units α⁷m)

The ionization energy contains E⁽⁷⁾(He 2³S) − E⁽⁷⁾(He⁺ 1s). So the table gives the gap both as a fraction of the helium value and as a fraction of the He − He⁺ difference, which is the term's actual contribution to the ionization energy.

| Term | He 2³S | He⁺ 1s | He − He⁺ | He − He⁺ (MHz) | gap / \|He\| | gap / \|He − He⁺\| |
|---|---|---|---|---|---|---|
| E_L (relativistic Bethe logarithm) | −804.306 | −785.107 | −19.199 | −2.614 | 0.44% | 18% |
| E_SE (one-loop self-energy, high-energy part) | −379.061 | −367.554 | −11.507 | −1.567 | 0.92% | 30% |
| E_VP (one-loop vacuum polarization) | −36.094 | −34.716 | −1.378 | −0.188 | 9.7% | 254% |
| E_rad2 (two-loop) | −72.471 | −69.885 | −2.586 | −0.352 | 4.8% | 136% |
| E_rad3 (three-loop) | 0.223 | 0.215 | 0.008 | 0.001 | 1572% | 43 811% |
| E_exch (nonradiative, PYP20) | −10.639 | 0 | −10.639 | −1.449 | 33% | 33% |
| E⁽⁷⁾ total | −1302.348 | −1257.046 | −45.302 | −6.168 | 0.27% | 7.7% |

The He − He⁺ column times 1 α⁷m reproduces the α⁷ entry of PYP21 Table 6 (−6.168 MHz). E_L is itself a sum of large, cancelling parts (PYP21 Table 1): E_L1 = −45.1291, E_L2 = 335.8675, E_L3 = −1095.0439. The gap is 0.32% of E_L3.

### Gap against the α⁸ estimate (PYP21 Table 6; equations `eq:ma8a` to `eq:ma8c`)

- The α⁸ entries are +0.158(52) MHz for 2³S and −0.048(16) MHz for 2³P. Their uncertainty is one third of the value, by the authors' choice ("We estimated the uncertainties to be 1/3 of the corresponding numerical values").
- The gap is 3.0 times the 2³S estimate and 9.2 times its uncertainty. To close the gap alone, the α⁸ term for 2³S would have to be −0.319 MHz: the opposite sign and twice the size.
- The estimate scales the hydrogenic 2s result by the change in electron density at the nucleus, ⟨δ³(r₁) + δ³(r₂)⟩ − Z³/π. From PYP21 Table 4 (Q₁) this is +0.094 for 2³S and −0.029 for 2³P: opposite signs. That is why the two α⁸ entries have opposite signs.

## 2. What the data already say

| # | Fact | Source |
|---|---|---|
| F1 | 2³S theory too high: δ(2³S) = +0.477(52) MHz. Confirmed without extrapolating the measured Rydberg series to its limit: +0.474(52) MHz from 28 measured transitions to n ≤ 102, each combined with Rydberg-level theory (D26); +0.468(55) MHz for the 2³S₁–24³P transition (B25); +0.409(61) MHz from the 2¹S₀ ionization energy plus the 2¹S₀–2³S₁ interval (C21, as quoted by C25 Table 4 and B25). | C25 Table 4; D26; B25; PYP21 Table 6 |
| F2 | 2³P theory too high by about the same amount: theory − experiment for the 2³P ionization energy is −0.497(17) MHz (29 σ with the published 2³P uncertainty). Here the experimental 2³P value is E_I(2³S) from C25 minus the 2³S–2³P frequency. From the 2³P₀–3³D₁ transition: δ(2³P₀) = +0.489(32) MHz if the 3³D₁ theory is right. | PYP21 Tables 6 and 7; C25 |
| F3 | The 2³S–2³P interval agrees: theory − experiment = +0.020(54) MHz (Zheng et al. 2017). CFA26 Table 1 gives 35(54) kHz for 2³S₁–2³P₀ with a 2025 measurement. So δ(2³P) − δ(2³S) is within about 0.13 MHz (2σ). | PYP21 Table 7; CFA26 Table 1 |
| F4 | The 3³D₁ level is right. Combining measured frequencies so that the 2³S and 2³P theory cancels exactly gives theory − experiment for the 3³D₁ ionization energy of −15(61) kHz (via 2³S–3³D₁) and −8(37) kHz (via 2³S–2³P and 2³P₀–3³D₁). The remaining uncertainty is the experiments plus 23 kHz of 3³D₁ theory. | PYP21 Table 7 and footnote a; C25; script section 6 |
| F5 | Rydberg levels are right: 24¹P₁ ionization energy, theory 5 704 980.348(1) MHz, experiment 5 704 980.312(95) and 5 704 980.352(40) MHz; the triplet n = 24 levels also agree. | B25 abstract and discussion |
| F6 | Same offset in ³He and ⁴He: experiment − theory for the level energy = −482(53) kHz (³He) and −477(52) kHz (⁴He). The difference, −5 kHz, has an experimental uncertainty of about 10 kHz; the theory uncertainty (α⁸) is common to both isotopes (**Judgment**). | CFA26 Table 1, citing C25b |
| F7 | 2¹S: the *measured* 2¹S₀ ionization energy is confirmed by the n = 24 singlet theory (F5; B25: "indicating that the ionization energy of the 1s2s ¹S₀ is correctly determined"). But the 2¹S *theory* is good only to ±1.9 MHz, because its α⁷ term is an estimate, −3.7(1.9) MHz (PPY17 Table 1). So "2¹S agrees with theory" constrains nothing at the 0.5 MHz level. An arXiv search (papers by Patkóš and Pachucki, 2016–2026) found no complete α⁷ calculation for singlet states. | PPY17 Table 1 (checker transcription S4, single); B25 |
| F8 | He-like ions: YPP23 compares its α-expansion with the all-order (in Zα) calculations of YPP22a at Z → 0. It finds "a small inconsistency", "only slightly larger than the estimated uncertainties of the fit", of "the same sign and of comparable magnitude" for 2³S, 2³P₀ and 2³P₂, which "largely cancels in the 2³S–2³P difference". Its size is shown only in Figure 1, not printed. | YPP23, text after equation `eq:ma7nlogNRQED` |
| F9 | YPP23 checked the 1/Z⁰ (hydrogenic, Z⁶) part of its α⁷ formulas analytically and numerically against the hydrogenic coefficients A₆ᵢ. Errors must therefore sit in the two-electron parts (1/Z¹ and beyond), unless that check was looser than the 0.3–1% needed (**Judgment**: unlikely; the precision of the check is not stated). | YPP23, text around equations `eq:18` and `eq:27` |
| F10 | The authors' own reading: "the most plausible explanation of the discrepancy would be some unknown theoretical contribution shifting the 2³S and 2³P states by approximately the same value" (PYP21, Discussion). DKS26: "likely caused by a yet unidentified problem in the theoretical calculation of the m_eα⁷ QED corrections". | PYP21; DKS26 |

**The fingerprint.** From F1 to F6: the theory places both n = 2 triplet levels too high by the same 0.48–0.50 MHz (3.5–3.65 α⁷m). The 3³D₁ level (to about 40 kHz) and the Rydberg levels (to about 40–95 kHz) are right. The offset is the same in both isotopes to about 10 kHz. The mechanism must therefore be **mass-independent, short-ranged** (it acts where the n = 2 electrons are close to the nucleus or to each other, not on a 3d or Rydberg electron), **nearly equal for 2s and 2p outer electrons**, and **real for transitions between helium levels**. F2 shows the latter: the He⁺ reference cancels in transitions such as 2³P₀–3³D₁, yet the offset appears there too.

## 3. What the shape of the published numbers implies

Section 5 of the script asks: if one α⁷ term carried the whole 2³S gap, what would 2³P do?

| Error model | Terms that pass F3 (2³S–2³P change within ~0.13 MHz) | Terms that fail |
|---|---|---|
| (B) a fixed fraction of the term's ionization-energy contribution, He − He⁺ | E_exch only (2³P moves −3.28 α⁷m; interval changes 0.031 MHz) | E_L, E_SE, E_VP, E_rad2, E_rad3 and E⁽⁷⁾ total: 2³P would move the *opposite* way, and the interval would change by 0.59–0.91 MHz. Their He − He⁺ values have opposite signs for 2³S and 2³P (for example E_L: −19.2 and +17.3). |
| (A) a fixed fraction of the term's full helium value | All terms (2³P/2³S ratios 0.93–0.96; interval changes 0.021–0.031 MHz) | none by F3. But for the radiative terms the full helium values are dominated by the hydrogenic 1/Z⁰ part, which F9 checked, and such an error would also have to be absent from the He⁺ value, which uses the same hydrogenic coefficients. (E_exch has no 1/Z⁰ part; for it, (A) and (B) coincide.) |
| (C) the α⁸ estimate's own shape, scaled | — | 2³P moves +0.145 MHz while 2³S moves −0.477 MHz; the interval changes by 0.62 MHz |
| (D) a fixed fraction of the whole two-electron part of E⁽⁷⁾ (E⁽⁷⁾ − Z⁶c₀, YPP23 Table 2; script section 8) | — | the two-electron part is +25.3 α⁷m for 2³S but −62.0 and −58.6 α⁷m for 2³P₀ and 2³P₂: opposite signs. The same holds for its 1/Z¹ part (+33.6 against −49.4 and −29.8). |

**Judgment.** The anomaly is not a percentage error in any large, state-dependent quantity. It looks like an **additive, nearly state-independent two-electron contribution** of about −3.5 α⁷m to each n = 2 triplet level. Published quantities with that S/P pattern include E_exch (−10.64 and −9.95 α⁷m) and ⟨1/r₁₂⟩ (PYP21 Table 4, Q₇: ratio 0.994). The contact-density change (+0.094 and −0.029) and the two-electron total have the wrong pattern. YPP23's He-like-ion deviation (F8) has the same character: the same sign and similar size for 2³S, 2³P₀ and 2³P₂, although their 1/Z¹ coefficients have opposite signs.

**Scale for the He-like-ion test.** YPP23 compares G_nlog⁽⁷⁺⁾(Z → 0) with c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop) (equation `eq:ma7nlogNRQED`). G is in units of mα²(Zα)⁵ = α⁷m·Z⁵, so at Z = 2 a shift ΔG of the 1/Z¹ coefficient moves the level by 32 ΔG α⁷m. If the 1/Z¹ part carried the whole gap, ΔG would be **−0.110** for 2³S and −0.112 for 2³P₀ (from F2). This is about one third of the published c₁⁽⁷,⁰⁾(2³S) = 0.3211(4) (YPP23 Table 2). Whether YPP23's deviation is this large is R2's question. It is not read off the figure here.

## 4. Hypotheses, predicted signatures and verdicts

Each entry gives the size needed and what it predicts for: the 2³P ionization energy; the 2¹S ionization energy; the 2³S–2³P interval; the ³He–⁴He isotope shift; and the Z-dependence in helium-like ions (YPP23). ✓ marks a prediction consistent with F1–F9, ✗ one in conflict, ○ no test possible now.

### Group T: an error in one published α⁷ term

All α⁷ terms are mass-independent (the (m/M)⁰ column of PYP21 Table 6). So every hypothesis in this group predicts the same offset in ³He and ⁴He ✓, and no effect on isotope shifts. The 2¹S prediction is ○ throughout: the singlet α⁷ terms were never computed with these formulas (F7). If the same formula error also exists in a future singlet calculation, it would shift 2¹S by a similar amount.

**T1. E_L, the relativistic Bethe logarithm** (YPP18 with erratum; PYP21 Table 1).
- Needs: 0.44% of E_L(He), or 0.32% of its largest part E_L3. As a fraction of its ionization-energy contribution it would need 18%, which fails F3.
- 2³P: ✓ only if the error is a nearly state-independent two-electron piece of E_L. A fraction of the full value also passes F3, but conflicts with F9 (see section 3).
- 2³S–2³P: ✓ under the same condition.
- He-like ions: the 1/Z¹ part of E_L is included in YPP22a's all-order screened self-energy. An error there would show in YPP23 Figure 1 as ΔG ≈ −0.11 at Z → 0 if it carried the whole gap, with the same sign for 2³S, 2³P₀ and 2³P₂, which matches F8 qualitatively. An error in the 1/Z² and higher parts would not show there. The Z-dependence of E_L is tabulated separately (YPP22b) and could be compared with the same 1/Z fit.
- Verdict: **possible.** For: the largest helium-specific numerical computation, with large cancelling parts and one published erratum. Against: a 0.3–0.4% error in a quantity quoted to 6×10⁻⁶ must be a formula error, not numerical noise, and it must have an S/P pattern unlike E_L itself. The split between E_L (low energy) and E_SE (high energy) depends on the regularization, so T1 and T2 should be tested as one sum.

**T2. E_SE, the high-energy one-loop self-energy** (PYP21r Table 1; PYP21 Sec. IV).
- Needs: 0.92% of E_SE(He); as a fraction of its ionization-energy contribution, 30%, which fails F3.
- 2³P, 2³S–2³P, He-like ions: as T1. Its 1/Z¹ part is covered by the all-order screened self-energy.
- Verdict: **possible**, together with T1, for the same reasons. It contains second-order terms with singular operators (PYP21 Tables 2 and 3) and many operator coefficients (PYP21 Table 4). That is A2's list to audit.

**T3. E_VP, one-loop vacuum polarization.**
- Needs: 9.7% of E_VP(He). As a fraction of its ionization-energy contribution, 254%, with opposite signs for 2³S and 2³P; fails F3.
- E_VP(He)/E_VP(He⁺) = 1.040 is close to the contact-density ratio, 1.037: it behaves like a hydrogenic coefficient times the density at the nucleus. An error in it would be of type (B) or (C).
- He-like ions: covered by the all-order screened vacuum polarization (YPP22a Table 2).
- Verdict: **disfavoured.** A 10% error in a short-range, essentially hydrogenic term is implausible, and its natural error shape fails F3.

**T4. E_rad2, two-loop.**
- Needs: 4.8% of E_rad2(He). E_rad2(He)/E_rad2(He⁺) = 1.037 equals the contact-density ratio to five digits, so (inferred) it is the hydrogenic two-loop result times ⟨Σδ³(rᵢ)⟩, so an error in the coefficient (for example B₅₀) cancels against He⁺ except for the density change, which has opposite signs for 2³S and 2³P; fails F3.
- He-like ions: the 1/Z¹ two-loop part is subtracted analytically in the YPP23 comparison, c₁⁽⁷,⁰⁾(2loop) = (B₅₀/π²)(1 + δ_l0/n³). An error in B₅₀ would make the S and P deviations differ by the factor 1 + 1/8 against 1.
- Verdict: **disfavoured.**

**T5. E_rad3, three-loop.** Needs 16 times its own value (0.223 α⁷m). Verdict: **disfavoured.**

**T6. E_exch, the nonradiative α⁷ term** (PYP20 with erratum; 17 middle-energy diagrams, PYP20 Table 1).
- Needs: 33% of E_exch, which is all of its ionization-energy contribution (no He⁺ counterpart).
- 2³P: ✓ even in model (B): 2³P moves −3.28 α⁷m against −3.505 for 2³S.
- 2³S–2³P: ✓ (changes by 0.031 MHz).
- He-like ions: the 1/Z¹ part of E_exch (two-photon exchange at α²(Zα)⁵) is covered by YPP22a's all-order two-photon exchange (Table 3). An error there carrying the whole gap gives ΔG ≈ −0.11 at Z → 0 for all three states, matching F8 qualitatively. An error in the 1/Z² and higher parts (three-photon exchange and beyond) is tested by nothing else: only a recomputation would find it.
- Verdict: **favoured** (relative to the alternatives, not likely in absolute terms). Its S/P pattern and its lack of a He⁺ counterpart match the fingerprint with no extra assumption. It is the term with the most delicate derivation (cancellation of divergences between low-, middle- and high-energy parts) and the least outside checking. Its derivation already needed one erratum.

### Group M: a missing α⁷ contribution

**M1. A missing mass-independent two-electron α⁷ contribution** (an omitted diagram, operator or second-order term; or a mismatch in how the regularized low-, middle- and high-energy parts are joined).
- Needs: about −3.5 α⁷m in each of 2³S and 2³P, within about 1 α⁷m of each other (0.13 MHz, the 2σ range of F3).
- 2³P, 2³S–2³P, isotopes: ✓ by construction, if the missing piece has the S ≈ P pattern of section 3.
- 2¹S: ○; a generic omission would also shift 2¹S, which a future singlet calculation would show.
- He-like ions: shows in YPP23 Figure 1 if the missing piece has a 1/Z¹ part that the all-order calculation contains (one-loop self-energy, vacuum polarization or two-photon exchange); otherwise invisible there.
- Verdict: **favoured**, on the same footing as T6. From the outside, "E_exch is wrong" and "a two-electron piece is missing" look the same; only an independent derivation (W4, W5) separates them. No independent recomputation of the α⁷ terms exists (preregistration, section 1).

**M2. A missing α⁷ recoil term** (order α⁷m²/M; PYP21 Table 6 has no (m/M)¹ entry at α⁷).
- Needs: 0.477 MHz. **Judgment** (order of magnitude): (m/M) times the α⁷ contribution to the ionization energy is 6.2 MHz/7294 ≈ 1 kHz; even with the full level value, 177 MHz/7294 ≈ 24 kHz. That is 20 to 500 times too small.
- Isotopes: ✗. An m/M effect is about 4/3 as large in ³He, so the two offsets would differ by about 160 kHz; observed −5(10) kHz (F6).
- Verdict: **disfavoured.**

### Group O: other orders

**O1. α⁸ larger than estimated, in the estimate's own form** (proportional to the change in contact density).
- Needs: −0.319 MHz instead of +0.158(52) for 2³S: opposite sign, 3.0 times the estimate, 9.2 times its uncertainty.
- 2³P: ✗. The same scaling moves 2³P by +0.145 MHz, the wrong way.
- 2³S–2³P: ✗, it would change by 0.62 MHz against +0.020(54).
- Isotopes: ✓. 2¹S: ○.
- He-like ions: α⁸ terms vanish in G_nlog as Z → 0. They would change the slope of G with Z, not its Z → 0 value, so they would not produce F8.
- Verdict: **disfavoured.**

**O2. An α⁸ two-electron contribution with a different shape** (not proportional to the contact density; equal for 2³S and 2³P).
- Needs: about 480 α⁸m in each state, which is 3 times the whole α⁸ estimate for 2³S (159 α⁸m).
- 2³P, 2³S–2³P, isotopes: ✓ by construction. 2¹S: ○.
- He-like ions: as O1, no Z → 0 offset; F8 would then be unrelated or a fit artefact.
- Verdict: **possible.** No complete α⁸ calculation exists for helium. **Judgment:** 480 α⁸m in the two-electron part is large compared with the corresponding α⁷ part (He − He⁺ = −45 α⁷m), though logarithms such as ln³[(Zα)⁻²] ≈ 604 at Z = 2 allow large coefficients. The estimate's structure also makes its stated uncertainty smallest exactly where the data are most significant: 2³P's α⁸ uncertainty is 16 kHz, and the 2³P offset is about 30 times that (F2).

**O3. An error in the lower orders, α⁴ to α⁶** (PYP21 Table 6: α⁴ −57 625.029, α⁵ 3998.632, α⁶ 65.205 MHz for 2³S).
- Needs: 0.0008% of the α⁴ contribution, 0.012% of the α⁵ contribution, or 0.73% of the α⁶ contribution to the 2³S ionization energy.
- 2³P: the α⁶ contribution has the opposite sign for 2³P (−21.835 MHz), so a proportional α⁶ error fails F3 ✗. A state-independent two-electron α⁶ piece would pass ✓.
- Isotopes: ✓ for the (m/M)⁰ parts. He-like ions: YP10 and YPP22a join the α⁶ results for He-like ions to all-order calculations through the coefficients a₆₁ and a₆₀ (SOURCES.md (c)). **Judgment:** this makes an error in the 1/Z¹ part of α⁶ less likely; A1 did not check how tight that matching is.
- Verdict: **possible, but less likely than T6 or M1.** α⁴ and α⁵, including the Bethe logarithm (K19, 13 digits), have been computed independently by several groups. The complete α⁶ energies of triplet states come from one group (P06, PPY17). The project's competence gate (W2) recomputes them, so this hypothesis is tested before W4 anyway.

### Group R: the reference values inside the theory

**R1. The He⁺(1s) reference.** An error in the hydrogenic α⁷ value would cancel in transitions between helium levels. But F2 shows the offset in such transitions (2³S–3³D₁, 2³P₀–3³D₁). The value is also standard hydrogenic theory (YPP23 equation `eq:27`; F9). Verdict: **disfavoured.**

**R2. The 3³D₁ theory** (Yerokhin, Patkóš and Pachucki 2020, arXiv:2006.05115). It could explain the 3D transitions but not the ionization energies (F1, D26), and F4 shows the 3³D₁ level is right. Verdict: **disfavoured.**

### Group E: experiment

**E1. Rydberg-series extrapolation or the quantum-defect model (C25).**
- Predicts: offsets only in extrapolated ionization energies, none in transitions between low levels; 2³S and 2³P would not both be off in transition data.
- Observed: the same offset in 2³S–3³D₁ and 2³P₀–3³D₁ (F2, F4); D26 and B25 reach the same result from Rydberg-level theory without extrapolating the measured series (F1); the singlet extrapolation agrees with n = 24 theory (F5).
- Verdict: **disfavoured.**

**E2. Stark shifts** (stray dc fields, blackbody ac Stark shift) in C25. C25's whole systematic budget is 2.5 kHz (blackbody 1.1 kHz). The gap is 80 times C25's total uncertainty, and independent experiments with different methods show it too (F2). Verdict: **disfavoured.**

**E3. Doppler shifts or frequency calibration** in C25. Same reasoning; C25's 5.5 kHz statistical uncertainty already includes the compensation of residual Doppler shifts and the series extrapolation, and its calibration is SI-traceable. Verdict: **disfavoured.**

**E4. Line-shape effects in the 3D experiments** (quantum interference in the 2³S–n³D two-photon measurements, NR21: "can reach tenths of a megahertz"; similar effects may matter for 2³P–3³D). These affect only the 3D corroborations (F2, F4), not C25 or D26. NR21 concludes they "could not completely eliminate the current imbalance". Verdict: **disfavoured** as the cause of the gap; noted as a caveat on F2 and F4.

### Group C: constants and the nucleus

**C1. Rydberg constant.** The gap is 4.1×10⁻¹⁰ of E_I; R∞ is known to 1.9×10⁻¹² (PYP21 Table 6 caption), so it would need a shift of 200 times its uncertainty. A scale error would also change 2³S–2³P by about 0.11 MHz. Verdict: **disfavoured.**

**C2. Fine-structure constant.** Through the α⁴ term (−57 629 MHz, scaling as α²), the gap needs δα/α ≈ 4×10⁻⁶; α is known to 8×10⁻¹¹ (PYP21 Table 6 caption). Verdict: **disfavoured.**

**C3. Electron-to-nucleus mass ratio.** Through the (m/M)¹ α² term (164 775 MHz), the gap needs a relative change of 3×10⁻⁶; M/m is known to 3×10⁻¹¹. It would also differ between isotopes. Verdict: **disfavoured.**

**C4. Nuclear charge radius.** The nuclear-size term is 2.616(3) MHz for R = 1.678 24(83) fm (muonic helium; PYP21 Table 6). Closing the gap needs R² smaller by 18%; this would also change 2³S–2³P by about 0.6 MHz (the 2³P nuclear-size term is −0.799 MHz with the opposite sign), and ³He, a different nucleus, would not show the same offset (F6). Verdict: **disfavoured.**

**C5. Nuclear polarizability and other nuclear structure.** The polarizability term is −0.001 MHz, 500 times too small; nuclear effects differ between ³He (spin 1/2, hyperfine mixing) and ⁴He (spin 0), yet the offsets agree to about 10 kHz (F6). Verdict: **disfavoured.**

### Group N: new physics

**N1. A new scalar boson coupled to electrons** (electron–electron Yukawa force).
- Sign: an attractive force lowers the levels, the observed direction ✓ (CFA26's sign analysis).
- 2³P, 2³S–2³P: ✓ for a long-range force, since ⟨1/r₁₂⟩ is nearly equal for 2³S and 2³P (ratio 0.994).
- 3³D and Rydberg levels: a long-range force would also shift 3³D₁. **Judgment** (hydrogenic estimate ⟨1/r₁₂⟩ ≈ 1/9 for 1s3d, against 0.268 for 2³S): about 0.2 MHz, which would make the 3D transition offsets about 0.28 MHz instead of the observed 0.46–0.49 MHz. F4: the 3³D₁ level agrees to 8(37) kHz. A shorter-range force suppresses this but then treats 2s and 2p differently, constrained by F3.
- 2¹S: predicts a shift of similar size ○. Isotopes: ✓ (a pure electron coupling is isotope-independent).
- He-like ions: ✗ as an explanation of F8. F8 compares two theories with no experiment involved, so new physics cannot cause it. If F8 is real and of the size in section 3, it points to theory.
- Verdict: **disfavoured.** CFA26: "only a narrowly constrained scalar-mediated interaction remains viable"; DKS26: the discrepancy "is widely believed to originate from limitations in the current theoretical calculations rather than from new physics".

**N2. Vector, pseudoscalar or axial-vector electron–electron bosons.** CFA26: vector and pseudoscalar couplings give shifts of the wrong sign; the axial-vector case is excluded with existing constraints. Verdict: **disfavoured.**

**N3. A boson coupled to electrons and nucleons.** It would shift He⁺ and hydrogen too, and with any neutron coupling it would differ between ³He and ⁴He (F6). Verdict: **disfavoured** (**Judgment**; constraints from hydrogen and muonic atoms are reviewed in DKS26).

## 5. Summary of verdicts

| ID | Hypothesis | Size needed | Verdict |
|---|---|---|---|
| T6 | E_exch wrong | 33% of E_exch | favoured |
| M1 | Missing two-electron α⁷ piece (S ≈ P) | −3.5 α⁷m per level | favoured |
| T1+T2 | Two-electron part of the one-loop self-energy (E_L + E_SE) | 0.30% of E_L + E_SE, as a state-independent piece | possible |
| O2 | Large α⁸ two-electron term (not contact-like) | 480 α⁸m per level | possible |
| O3 | Lower orders (mainly α⁶) | 0.73% of the 2³S α⁶ contribution, as a state-independent piece | possible (less likely) |
| N1 | Light scalar electron–electron boson | coupling in CFA26's narrow window | disfavoured |
| T3, T4, T5 | E_VP, E_rad2, E_rad3 | 10%, 5%, 1600% | disfavoured |
| M2 | Missing α⁷ recoil | 20–500× the expected size | disfavoured |
| O1 | α⁸ of the estimated form | −2.0× the estimate | disfavoured |
| R1, R2 | He⁺ reference; 3³D₁ theory | — | disfavoured |
| E1–E4 | Rydberg extrapolation; Stark; Doppler or calibration; 3D line shapes | 80× C25's uncertainty; contradicted by F1, F2, F4 | disfavoured |
| C1–C5 | R∞; α; M/m; nuclear radius; nuclear structure | 190× to 9×10⁴× the stated uncertainties | disfavoured |
| N2, N3 | Other bosons | — | disfavoured |

## 6. Ranked shortlist (Judgment)

1. **A two-electron, nearly state-independent error in the nonradiative α⁷ part: E_exch wrong (T6) or a nonradiative piece missing (M1).** It matches every fact in section 2 with no extra assumption, has no He⁺ counterpart to cancel against, and has the least outside checking.
2. **The same, but in the radiative part: the two-electron part of E_L + E_SE (T1, T2) or a missing radiative two-electron piece (M1).** It is as consistent with the data, but needs the error to have an S/P pattern quite unlike that of E_L and E_SE themselves.
3. **An unexpectedly large α⁸ two-electron term (O2).** It is consistent with the data but needs a coefficient about three times the current estimate's total, in the two-electron part.
4. **A lower-order (α⁶) two-electron error (O3).** W2 tests it anyway.

Everything else is disfavoured by at least one fact in section 2, usually by several.

Items 1 and 2 cannot be told apart from outside, except through the He-like-ion test. An error in the **1/Z¹** part (one-loop self-energy, vacuum polarization or two-photon exchange) must show up in YPP23's Z → 0 comparison, with ΔG ≈ −0.11 for each of 2³S, 2³P₀ and 2³P₂. An error in the **1/Z² and higher** parts, or in α⁸, gives ΔG ≈ 0 there.

## 7. The single most informative next calculation

**R2, the H-B reconstruction** (after registration; its plan is A3): rebuild G_2elQED⁽⁷⁺⁾(Z) from YPP22a Tables 1–3 and 5, remove the known logarithms (YPP23 equation `eq:ma7nlog`), extrapolate to Z = 0 for 2³S, 2³P₀ and 2³P₂, and compare with c₁⁽⁷,⁰⁾ − c₁⁽⁷,⁰⁾(2loop).

Why this one:
- It is the only test that splits the shortlist before any new QED is derived. ΔG(0) ≈ −0.11 for all three states puts the error in the 1/Z¹ part of the one-loop or two-photon-exchange α⁷ terms, and W3 to W5 should start there. ΔG(0) consistent with 0, with an uncertainty well below 0.11, puts it in the 1/Z² and higher parts of E_exch, in a missing two-electron piece, or in α⁸, and W4 (nonradiative) should come first. An intermediate value would split the gap between the two classes.
- It uses published data only, costs hours of computing, and needs no expert gate.
- It turns a qualitative published remark (F8) into a number with an uncertainty; no paper prints that number.

**Input for A3** (proposed, to be fixed there before R2 runs): state in advance the value that would account for the whole gap, ΔG = −0.110 (2³S), about −0.112 (2³P₀) and about −0.11 (2³P₂). Also state how the fit uncertainty is obtained, and what counts as "consistent with 0" and "consistent with −0.11". If the fit uncertainty cannot be brought well below 0.11, R2 cannot split the shortlist, and A3 should say so in advance.

Second most informative, after the competence gate: an independent derivation of the 1/Z expansion of E_exch, its coefficients c₁ and c₂, in a different regularization (W4). It tests the top hypothesis directly whatever R2 finds.

## 8. Numbers quoted here that are not yet transcription-checked

Single readings from the arXiv LaTeX sources, made in this task. They are entered in `QUOTED` in the script with their locations.

| Number | Source and location |
|---|---|
| R∞c = 3.289 841 960 250 8(64)×10¹⁵ Hz; 1/α = 137.035 999 206(11); R = 1.678 24(83) fm | PYP21 Table 6 caption |
| Transition comparisons: 2³S–3³D₁ −0.462(76); 2³P₀–3³D₁ −0.489(32); 2³P–2³S +0.020(54) MHz; experimental 2³P–2³S 276 736 495.600 0(14) MHz; experimental uncertainties 0.056 and 0.028 MHz; E(3³D₁) = 366 018 892.691(23) MHz | PYP21 Table 7 (label `tab:transition`) and its footnote a |
| ⁴He and ³He offsets −477(52) and −482(53) kHz; experimental uncertainties 6.0 and 8.1 kHz; 2³S₁–2³P₀ 35(54) kHz | CFA26 Table 1 (label `tab:DeltaE`) |
| 0.474(52) MHz; E_I(2³S₁) = 1 152 842 742.705(16) MHz | D26 abstract |
| 24¹P₁: 5 704 980.348(1), 5 704 980.312(95), 5 704 980.352(40) MHz; 0.468(55) and 0.409(61) MHz | B25 abstract and discussion |
| 2¹S α⁷ −3.7(1.9) MHz and total −960 332 038.0(1.9) MHz | PPY17 Table 1 (checker-only transcription from S4, not cross-checked) |

**Proposal:** a `checker` task that blind-transcribes PYP21 Table 7 and the CFA26, B25 and D26 values above, together with C25 Table 4 (claim T-001; S4 also asked for this). No verdict above depends on the last digit of any of them.

## 9. Limits of this analysis

- C21 and C25b (the 2¹S₀ and ³He measurements) are not on arXiv and were not read. Their numbers enter only as quoted by C25, B25 and CFA26.
- The precision of YPP23's 1/Z⁰ check (F9) is not stated. Section 3's rejection of model (A) relies on it.
- The ³He comparison (F6) relies on CFA26's assembly of ³He theory (PPY17, PYP21 and hyperfine theory). Its uncertainty for the isotope difference is a judgment.
- The new-physics verdicts rely on CFA26 and DKS26. The 3³D estimate in N1 is a hydrogenic order-of-magnitude estimate, not a calculation.
- No figure was read for numbers.
