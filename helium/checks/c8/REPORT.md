# C8 — PYP21's hydrogenic inputs, checked against independent hydrogen references

Task C8 in [../../TASKS.md](../../TASKS.md) (`setup`), following A2 section 7, row C8. Lead run, 2026-12-13, claude-opus-5-5 (effort max), GitHub Actions run 49106916281. **Status: done.**

**What this is.** PYP21 (Patkóš, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2) takes five inputs from the theory of hydrogen-like atoms:

1. B₅₀, the two-loop coefficient of order α²(Zα)⁵ (eq:QED2, line 414);
2. the three-loop constant in the bracket of eq:QED3 (lines 418–427);
3. the one-loop coefficients A₆₂, A₆₁, A₆₀ of order α(Zα)⁶ for the 1S self-energy, built into its He⁺ formulas;
4. the constant β = β₁ + β₂ + β₃ = 27.259 909 48 of the He⁺ E_L formula (line 686);
5. the He⁺ (1S) formulas: E_SE and E_L (lines 679–684), and E_VP, E_rad2, E_rad3, which PYP21 does not print.

This check finds each input in hydrogen-theory sources, ideally ones not written by PYP21's authors, and compares. Closed forms are compared exactly (SymPy). Printed decimals are compared in ball arithmetic (python-flint, 200 bits), each printed value taken as ± half a unit of its last digit unless an uncertainty is printed. **It computes no QED correction and compares nothing with a helium value or with PYP21's Table 5.**

Script: [c8_hydrogenic.py](c8_hydrogenic.py); output: [c8_hydrogenic_output.txt](c8_hydrogenic_output.txt); tests: `tests/test_c8_hydrogenic.py` (7 tests; one of them needs the sources on disk). Runtime about 3 s.

```
python -I helium/checks/c8/c8_hydrogenic.py SRC > helium/checks/c8/c8_hydrogenic_output.txt
C8_SOURCES=SRC python -m pytest tests/test_c8_hydrogenic.py
```

The script's docstring gives the download commands for SRC.

## Sources

All are arXiv LaTeX sources, read on 2026-12-13 (the latest version on that day). The script checks the SHA-256 of each file.

| Key | Reference | arXiv | Shares authors with PYP21? |
|---|---|---|---|
| PYP21 | Patkóš, Yerokhin, Pachucki, Phys. Rev. A 103, 042809 (2021) | 2103.01037v2 | — |
| PYP21r | Patkóš, Yerokhin, Pachucki, Phys. Rev. A 103, 012803 (2021) | 2012.00503v2 | — (same authors) |
| CODATA22 | Mohr, Newell, Taylor, Tiesinga, *CODATA recommended values … 2022*, Rev. Mod. Phys. 97, 025002 (2025) | 2409.03787v1 | no |
| DMPC10 | Dowling, Mondéjar, Piclum, Czarnecki, Phys. Rev. A 81, 022509 (2010): the B₅₀ calculation | 0911.4078v3 | no |
| MvR00 | Melnikov, van Ritbergen, Phys. Rev. Lett. 84, 1673 (2000): the C₄₀ calculation | hep-ph/9911277v2 | no |
| EGS01 | Eides, Grotch, Shelyuto, *Theory of light hydrogenic bound states*, Phys. Rep. 342, 63 (2001) | hep-ph/0002158v2 | no |
| JCP05 | Jentschura, Czarnecki, Pachucki, Phys. Rev. A 72, 062102 (2005): the A₆₀ breakdown PYP21 cites | physics/0603123v1 | yes (Pachucki) |
| YPP19 | Yerokhin, Pachucki, Patkóš, Ann. Phys. (Berlin) 531, 1800324 (2019): the hydrogen review PYP21 cites | 1809.00462v3 | yes (all three) |

The task named CODATA's hydrogen theory or YPP19 as references. YPP19 is the review PYP21 itself cites for B₅₀ and the three-loop term (PYP21 line 415). So for each input I looked for a source by other authors as well: CODATA22, the original calculations (DMPC10, MvR00), and the review EGS01.

## Result

Every hydrogenic input has a source in the hydrogen literature. For all of them except A₆₀ and β, that includes a source by authors other than PYP21's; A₆₀ and β trace back to Pachucki's own calculations (see "What this does not establish"). All agree, apart from two typos in the papers' text that C0 had already found (M1, M2). C8 confirms both from the original hydrogen sources. Neither changes a published number.

| Input | In PYP21 | Independent sources (line in the LaTeX source) | Outcome |
|---|---|---|---|
| B₅₀ | −21.554 47(13) (line 414) | CODATA22 line 1590: −21.554 47(13). DMPC10 eq. (total), line 279: −6.861 00(4) in units α²(Zα)⁵m/(πn³), so B₅₀ = π × (−6.861 00(4)) = −21.554 467 ± 0.000 126. Older, separate calculations (Pachucki 1994; Eides and Shelyuto 1995), as summarized in EGS01 line 2807: π × (−6.862(1)) = −21.557 6(31), 1.0 times its uncertainty away | **match** |
| Three-loop bracket | eq:QED3 (lines 418–427) | C₄₀ for S states: MvR00 lines 447–457 (the original), CODATA22 lines 1770–1782, YPP19 lines 647–653. EGS01 line 1899 prints its value, 0.417 504… | **match, exact**: each of the four readings minus the hand reading of CODATA22 is 0 in SymPy. C₄₀ = 0.417 503 769 580…, as EGS01 prints |
| How E_rad2, E_rad3 scale | Z²Q₁B₅₀/(2π²), ZQ₁C₄₀/(2π³), Q₁ = ⟨4πδ³(r₁)⟩ (lines 412, 418, 754) | CODATA22 eqs. total4 and total6 (lines 1563, 1753): (α/π)²(Zα)⁵B₅₀/n³ and (α/π)³(Zα)⁴C₄₀/n³ | **match**: with the contact density of one nS electron, 4Z³/n³, in place of 2Q₁, PYP21's formulas give exactly these. That rule is my algebra, so it is anchored in PYP21's own E_VP (line 389): its contact terms carry −π²/54 and −(1/15) ln α⁻² per Z³Q₁/π, exactly half of the hydrogenic Wichmann–Kroll −π²/27 and V₆₁ = −2/15, as the same rule requires |
| A₆₂ (1S) | −1, from E_SE + E_L of He⁺ | CODATA22 line 1425; YPP19 line 312 | **match** |
| A₆₁ (1S) | (28/3) ln 2 − 21/20, same | CODATA22 lines 1427–1430 at n = 1; YPP19 lines 314–316 (printed 5.419 373 685) | **match, exact** |
| A₆₀ (1S) | β + 𝓗, same | JCP05 line 1244: −30.924 149 46(1); EGS01 line 3206: −30.924 15(1) (from Pachucki 1993). YPP19 line 338 prints the same, but took it from JCP05 (lines 252–253), so it is not a separate source | **match**, with β = −27.259 909 48 |
| 𝓗(1S), the constant of E_SE(He⁺) | −121/60 + (5/2)ζ(3) − (5/18)π² − (61/90) ln 2 − 3 ln²2 = −3.664 239 984 (lines 680–681) | JCP05 line 1244: 𝓗(1S) = −3.664 239 98 | **match** |
| β | +27.259 909 48 (line 686) | JCP05 Table I, line 1244: 𝓛(1S) = β₁ + β₂ + β₃ = −27.259 909 48(1) | **same digits, opposite sign** (F1) |
| He⁺ E_VP | Not printed in PYP21. PYP21r line 2215 (Uehling, nS) and line 2224 (Wichmann–Kroll) | V₆₁ = −2/15: CODATA22 line 1501, YPP19 line 261, EGS01 line 3442. 1S constant (4/15)(ln 2 − 1289/420): YPP19 line 273, EGS01 lines 3461–3463 (Mohr's result). 2S constant −743/900: YPP19 line 274, EGS01 lines 3466–3468. Wichmann–Kroll 19/45 − π²/27: CODATA22 lines 1506–1507, YPP19 line 276, EGS01 lines 3530–3531 | **match, exact**, once the 1/π missing from line 2215 is restored (F2) |
| Uehling term at low momentum (A2 row VP1, used in PYP21r's E_VP) | PYP21r line 2066: ω(q²) = (α/15π)q² + (α/140π)q⁴; lines 2072–2073: δV⁽¹⁾ = −(4α²/15)Zδ³(r), δV⁽²⁾ = −(α²/35)∇²Zδ³(r) | The moments of PYP21r's own spectral function u(k²) (line 2061) are exactly 1/15, 1/140 (and 1/945 next). The static limit gives exactly δV⁽¹⁾ and δV⁽²⁾. δV⁽¹⁾ = −(4/15)α(Zα)/m² δ(r) also in EGS01 lines 981–982 | **match**. Only the leading term has a second printed source here; the 1/140 rests on the standard one-loop spectral function as PYP21r prints it |
| E_rad3 for the 2³P centroid | Only the contact (δ_l0) part of C₄₀ is used | CODATA22 lines 1784–1796: the other part of C₄₀, ∝ 1/(κ(2l+1)), has the bracket −1.181 241 456 587… = −A₁⁽⁶⁾, the three-loop electron g − 2 coefficient (CODATA22 line 2962). So it is the anomalous-magnetic-moment term | **consistent**: the moment's spin–orbit and spin–spin terms average to zero over a fine-structure centroid. Exactly: Σⱼ(2j+1)/κ = 0 in hydrogen; for helium 2³P, Σ_J(2J+1)⟨L·S⟩_J = 0 and Σ_J(2J+1)(−1)^(L+S+J){L S J; S L 2} = 0 |

Second readings:

- The C₄₀ bracket is read mechanically from all four sources: fixed text rules turn the LaTeX into SymPy, with no judgment per term. Each reading is compared with a separate hand reading.
- My transcription of PYP21's He⁺ E_SE and E_L, and of PYP21r's VP lines at n = 1, agrees exactly with C0's hand transcription (`helium/checks/c0/formulas.py`, which C0 checked mechanically against the same lines). This is not an independent reading: I had read C0's file before writing mine. The independent tests are the physics cross-checks in the table (A₆ᵢ, 𝓗, the VP constants).
- All 105 transcribed quotes, each with the digits used, were confirmed by script to be on the cited lines.

## Findings

**F1. The sign of β (confirms C0's M1 from the original source).** PYP21 line 686 prints β = 27.259 909 48. The paper it cites for the He⁺ formulas, JCP05, lists in its Table I (line 1244) 𝓛(1S) = β₁ + β₂ + β₃ = −27.259 909 48(1), with β₁ = −3.268 213 21(1), β₂ = −40.647 026 69(1), β₃ = 16.655 330 43(1). These three add to −27.259 909 5 within their rounding. The digits agree; the sign does not. The minus sign is right. With it, PYP21's He⁺ E_SE + E_L gives A₆₀(1S) = −30.924 149 5, as JCP05, YPP19 and EGS01 print. With the printed plus sign it would give +23.6. C0 had found that Table 5's He⁺ E_L needs −β. So this is a typo in the text, and no published number changes.

**F2. The 1/π in PYP21r line 2215 (confirms C0's M2).** As printed, the hydrogenic Uehling formula has no 1/π. It would then give the logarithm a coefficient −2π/15. The coefficient −2/15 is standard (CODATA22's V₆₁ = −2/15; EGS01 line 3442 derives it). With the 1/π restored, the formula reproduces the published constants exactly: Mohr's (4/15)(ln 2 − 1289/420) for 1S and −743/900 for 2S (YPP19, EGS01). The Wichmann–Kroll term (line 2224) needs no change.

**F3. A slip in a rounded decimal of the original C₄₀ paper (no effect).** MvR00 prints C₄₀ ≈ 0.417 508 (line 458). The closed form above it is identical to PYP21's bracket. That closed form evaluates to 0.417 503 77, which rounds to 0.417 504. EGS01 (line 1899) prints exactly that: 0.417 504…. So the 4.2 × 10⁻⁶ difference is in MvR00's decimal, not in its formula (why, the paper does not say). CODATA22, YPP19 and PYP21 print only the closed form. Even a C₄₀ off by that much would change E_rad3(He⁺) by about 2 × 10⁻⁶ α⁷m (Z⁴/π³ × 4.2 × 10⁻⁶).

**F4. B₅₀'s last digits.** PYP21 and CODATA22 print −21.554 47(13). That is DMPC10's rounded total, −6.861 00(4), times π, which gives −21.554 467. DMPC10's two printed parts, vacuum-polarization diagrams 0.862 814 22(3) and diagrams a–s −7.723 81(4), add up to −21.554 454 after multiplying by π. YPP19's three diagram classes (SESE −24.265 06(13), SEVP 1.305 370, VPVP 1.405 241) add up to −21.554 449. The class totals match DMPC10's parts. All these values differ by at most 2.1 × 10⁻⁵, a sixth of the quoted ±0.000 13. They are not separate calculations: CODATA22 and YPP19 take B₅₀ from DMPC10. The older calculations that DMPC10 confirmed and improved (Pachucki 1994; Eides and Shelyuto 1995) give −6.862(1), as quoted in EGS01 line 2807. That is −21.557 6(31), 1.0 times its uncertainty from the current value. *Remark on C0's M4:* C0 noted that all three E_rad2 entries of Table 5 would round as printed if B₅₀ lay in [−21.554 424, −21.554 204]. The unrounded sums above lie outside that window. So a more precise B₅₀ does not explain those last digits, and C0's truncation reading remains the simpler explanation. (This compares only literature values of B₅₀ with C0's window. No Table 5 entry was recomputed.)

**F5. The He⁺ column has all the α⁷m terms (reading).** For a hydrogen-like ion with a point nucleus and infinite nuclear mass, CODATA22's expansions (eqs. selfen/sepow, vacpol, total4ps, total6ps) give these terms at order α⁷m: A₆₂, A₆₁, A₆₀ (one-loop self-energy); V₆₁ and the Zα → 0 limits of G_VP⁽¹⁾ (Uehling) and G_VP⁽ᴿ⁾ (Wichmann–Kroll) (one-loop vacuum polarization); B₅₀ (two loops); C₄₀ (three loops). PYP21's He⁺ column has exactly these: E_L + E_SE, E_VP, E_rad2, E_rad3, with E_exch = 0. Each matches above. This is a reading of the expansion, not a computation.

## What this does not establish

- That the hydrogenic inputs are used correctly *in helium*. Two examples are the assumption that every two-loop and three-loop α⁷ term in helium is an electron–nucleus contact term (A2 row LP2(i)), and the 1/Z⁰ limit of the helium formulas (YPP23 eq:27). C8 checks the hydrogen side only.
- A fully independent value of A₆₀(1S) or β. Both trace back to Pachucki's calculations: Pachucki, Ann. Phys. 226, 1 (1993) and JCP05. EGS01 is an independent review, but it quotes the 1993 value. YPP19 copies JCP05's value. The split of A₆₀ into 𝓛 and 𝓗 is JCP05's convention; only the sum is physical. PYP21's He⁺ E_SE constant reproduces JCP05's 𝓗 exactly. The all-order numerical self-energy at low Z (Jentschura, Mohr and Soff, quoted in CODATA22 Table tab:gse as G_SE(α)) is an independent route to A₆₀. Comparing with it requires the higher-order terms A₇₁…, which this check does not do.
- A2 section 3 also marks rows SE2 (the one-loop form-factor constants, in d dimensions), VP1 (the low-momentum expansion of the Uehling term) and X8 (the triplet form of H⁽⁵⁾_exch) with "C8". They are inputs to the derivation papers, not the hydrogenic inputs listed in A2's section-7 row that this task follows. VP1 was cheap and is included above. SE2 and X8 were not checked (see TASKS.md notes).
- PYP21's α⁸ estimate also uses hydrogenic 2s results from YPP19 (PYP21 lines 435–470). That is not on C8's list.

## Limits

- **Single reading.** Every decimal value (B₅₀ and its parts, the JCP05 row, the A₆₀ values) and every closed form other than C₄₀ was transcribed once, by me. The script confirms that the quoted LaTeX, digits included, is on the cited line, so a wrong line number or a mistyped digit would be caught. A reading error that copies the right text into the wrong symbol would not. Under CLAUDE.md, these count as checked transcriptions only after a blind `checker` task.
- **Versions.** The latest arXiv versions on 2026-12-13 were used. The journal versions were not compared.
- **Review.** A fresh helper agent reviewed the script cold, with its own code; see "Review" below.

## Review

A fresh helper agent reviewed the script cold, with its own code (mpmath and SymPy, in its scratch directory; not in the repository, so it counts as a lead, not as an independent check under CLAUDE.md). It re-read every transcription against its cited line and found no mismatch. It confirmed the five conclusions: the 1/π is missing from PYP21r line 2215 (the expression it is the limit of, line 2203, has the prefactor −2/(15π)); the A₆ᵢ extraction; the B₅₀ conversion; the sign of β; the normalization. It recomputed C₄₀ = 0.417 503 769 580 3, A₆₁(1S) = 5.419 373 685 2, 𝓗 = −3.664 239 984 3, the Uehling constants (−0.633 573 450 3 for 1S, −743/900 for 2S), the Wichmann–Kroll value 0.056 681 318 5, and the Uehling moments 1/15, 1/140, 1/945 two ways (quadrature, and Feynman parameters). By reading, it found the He⁺ α⁷m column complete. Its points, and what I changed:

- *The normalization check was circular* (algebra on a rule I typed in). Added the anchor in PYP21's own E_VP, line 389 (table row "How E_rad2, E_rad3 scale").
- *Four printed comparisons fed no verdict* (the VPVP closed form, the A₆₁ and 𝓗 decimals, the MvR00 decimal). The first three now feed the B₅₀ and A₆ᵢ verdicts; the MvR00 decimal is reported as a documented difference (F3). *An error that keeps Λ from cancelling crashed the script* instead of reporting a difference; fixed. Its mutation test (20 single injected errors) had 16 caught; my rerun of the missed kinds, after the fixes, catches all of them.
- *The "second reading" against C0 is not independent.* Relabelled, here and in the output.
- *A₆₀ has two sources, not three* (YPP19 copied JCP05), and *every B₅₀ value traces to DMPC10*. Both now stated, and the older separate B₅₀ calculations added (EGS01 line 2807).
- *EGS01 line 1899 prints C₄₀ = 0.417 504…*, which documents F3. Added.
- *The centroid argument covered only L·S.* Added the spin–spin (rank-2) average, and the identification of the l ≠ 0 bracket as −A₁⁽⁶⁾.
- *Cosmetic:* a line number (a₄ is defined at CODATA22 line 1799) and the section order of the output. Fixed.
- *For the humans:* section 6 (VP1) computes the Uehling expansion coefficients and compares them with PYP21r's printed ones. See "For the humans", item 4.

## For the humans

1. **C0's M1 and M2 are now confirmed from the original hydrogen sources.** β must be −27.259 909 48 (JCP05 Table I), and PYP21r line 2215 needs a factor 1/π. Both are text typos. If anyone writes to the authors about C0's M3, these two can go in the same note.
2. **The hydrogenic inputs are not where the anomaly comes from.** All five agree with independent references, to every printed digit. This matches A2's low prior for C8.
3. **Blind checker (optional).** A `checker` task could re-transcribe the decimals and closed forms of the table above, blind, from the same sources. That would move claim P-019 toward `reproduced`.
4. **Two judgment calls on the preregistration boundary.** (a) Section 6 derives the low-momentum coefficients of the one-loop vacuum polarization (1/15, 1/140) from PYP21r's own spectral function and compares them with PYP21r's printed expansion. (b) Section 2 evaluates the published closed form of C₄₀ and compares it with the decimals MvR00 and EGS01 print. I treated both as checks of published formulas, the same kind as C1 and C4a, not as computing an α⁷ QED term of helium. Both are textbook hydrogen-theory quantities, and nothing touches a helium value. If you see either as milestone work, drop that section; nothing else depends on it.

## Files

- `c8_hydrogenic.py`: the transcriptions (each with its source and line), the source check, the mechanical C₄₀ reading and every comparison.
- `c8_hydrogenic_output.txt`: its output with the sources on disk.
- `tests/test_c8_hydrogenic.py`: the tests. They run the comparisons, check the committed output, and check that the mechanical reader catches a one-digit change. They also check that the sign of β and the 1/π decide the outcome. With `C8_SOURCES` set, they re-run the source check and compare the output with the committed file.
