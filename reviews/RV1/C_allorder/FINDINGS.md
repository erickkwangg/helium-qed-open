# RV1 area C — the all-order cross-check (A3, R2, R2c, H1, S5/S6)

Written by the RV1 area-C reviewer (claude-fable-5-2); saved to this file by the lead reviewer from
the area reviewer's final message, unchanged in substance. Everything is exploratory
(DEVIATIONS.md D-004). Every number is an estimate from weighted least squares on published
values. "u" is the published point uncertainty propagated through the fit, given as linear sum /
quadrature. D = extrapolated value − T, in units of mα²(Zα)⁵.

All seven items are covered. No formula, sign, unit or transcription error was found.

## 0. Bottom line

- **R2's numbers are right.** An independent parser and fit code reproduce D = −0.2509, −0.2421,
  −0.2307 and U = 0.236, 0.210, 0.219.
- **The label O3 is formally correct but not robust.** The extrapolated value is set by the assumed
  fit form, not by the data. With the cubic as primary fit, the plan's own rules give O6.
- **The deviation is one common-mode curve.** Differences between states agree with the
  α-expansion at about the 0.02 level; the three same-sign D are one observation, not three.
- **YPP23's own extrapolation is smaller than R2's.** Read from their Figure 1, it is −0.158(90),
  −0.140(97), −0.145(91): about the gap's size, and 1.4–1.8 of their own uncertainty.
- **H1's "disagree under ALT" should be dropped.** On a function with a known limit, the ALT rule
  under-covers the true error by a factor 2.2.

## 1. Findings by severity

### Critical
None.

### Major

**M1. The fit form, not the data, sets D.** (`helium/allorder-crosscheck/RESULT.md`:7–12, 66–67;
`CLAIMS.md`:44; A3 plan:118, 141, 149.)
- The degree sequence on Z = 10–40 does not converge. For 2³S, degrees 1–6 give D = −0.350,
  −0.251, −0.195, −0.124, −0.075, +0.072; the other states behave the same.
- Forms that all describe the points (χ² far below dof) give very different D:

| Form (3 or 4 parameters) | D(2³S) | D(2³P₀) | D(2³P₂) | χ² (2³S) |
|---|---|---|---|---|
| free α⁷ log: L + 1 + x | −0.73 | −0.62 | −0.63 | 0.09 |
| 1 + x + x² + 1/x | −0.38 | −0.38 | −0.33 | 0.03 |
| quadratic (plan's primary) | −0.251 | −0.242 | −0.231 | 2.7 |
| 1 + x + x²L³ | −0.215 | −0.209 | −0.201 | 0.42 |
| 1 + x + hydrogenic shape | −0.155 | −0.162 | −0.151 | 0.32 |
| 1 + √x + x | −0.017 | −0.051 | −0.037 | 0.23 |
| 1 + x + x² + x²L² | +0.105 | +0.127 | +0.040 | 0.53 |

- With the intercept fixed at T or at T + D*, both fit. For 2³S: quartic χ² 0.96 vs 0.066 (8 dof);
  √x form 0.44 vs 6.7 (10 dof). The quoted point errors are about 10 times the scatter, so all are
  "acceptable".
- The plan's own rules with the cubic as primary give |D|/U = 0.84, 0.59, 0.73: "agree", outcome
  O6. The quartic also gives O6.
- D is negative for every conventional form with a data error below about 0.06; it is not once √x
  or more freedom is allowed. "52 of 54 variants give D < 0" (`RESULT.md`:67) counts one family of
  forms.
- Checked in `rv1c_fits_output.txt` §2, 4, 6, 7, `rv1c_hydrogenic_shape_output.txt`,
  `rv1c_primary_degree_output.txt`.
- What it changes: read P-006 as "no power at the gap's size; D between about −0.3 and 0 for
  conventional forms". The work-order consequence has no evidential basis, as `RESULT.md` itself
  says.

**M2. The procedure has a one-sided bias of the observed sign; R2's model term covers it, H1's ALT
rule does not.** (`h1/PLAN.md`:50; `h1/REPORT.md`:11, 81–87; `CLAIMS.md`:59.)
- The same procedure was applied to the hydrogenic one-loop self-energy remainder, whose limit A₆₀
  is known (arXiv:1506.01885v1, Table "SE(pnt)"), on R2's Z grid and weights.
- Polynomial intercept minus truth for 1s, degrees 1–6: +0.889, +0.434, +0.236, +0.144, +0.096,
  +0.079. Always one side, shrinking only by 0.49–0.67 per degree.
- In D units for the δ₁-scaled toy, the quadratic's error is −0.033 (2³S), −0.013, −0.012 (2³P):
  the same sign as R2's D.
- R2's rule 2|F2 − F1| covers the true error with a factor 2.0–2.1 to spare. ALT's step |F3 − F2|
  is 2.1–2.2 times too small (2.5 with the cubic as primary).
- The same pattern shows on the real data where the limit is known: the α⁵ self-energy test for
  2³S gives −0.0129, −0.0049, −0.0018 for degrees 1–3, against a data error of 0.0002.
- Limit of this finding: the toy bias is only 13% (S) and 5% (P) of R2's D and scales with δ₁,
  while the observed curve is state-independent. A bias of hydrogenic size does not account for D.
- Checked in `rv1c_closure_hydrogen_output.txt`, `rv1c_h1_check_output.txt` (2), (3).
- What it changes: drop "disagree under ALT" and "δ₁-scaled pattern excluded under ALT". The sign
  of D alone is not evidence.

**M3. The deviation is common to the three states; the state-dependent part of the α-expansion is
confirmed.** (`RESULT.md`:8, 13, 54; `h1/REPORT.md`:105–111.)
- State differences minus T differences, degrees 1–5:
  - 2³S − 2³P₀: −0.034, −0.014, −0.018, −0.008, −0.029 (quadratic u 0.088/0.028)
  - 2³S − 2³P₂: −0.037, −0.020, −0.006, +0.009, −0.004 (0.085/0.027)
  - 2³P₀ − 2³P₂: −0.004, −0.007, +0.012, +0.018, +0.025 (0.10/0.032)
- Any single extra term comes out with nearly the same coefficient in all three states (L:
  0.072/0.075/0.055; hydrogenic shape: −0.22/−0.17/−0.18), not the 2.46 : 1 of δ₁.
- Checked in `rv1c_common_mode_output.txt`.
- What it changes: X5's "same sign in all three states" adds nothing. A gap-sized error confined
  to one state is disfavoured (0.11 against 0.028 quad / 0.088 lin). Whatever is off is common to
  2³S and 2³P, as the helium anomaly is.

**M4. YPP23's own extrapolation is about 40% smaller than R2's and not a quadratic.** (A3 plan:12,
60, 141; `RESULT.md`:13, 66.)
- Their Figure 1 is vector graphics; one device unit is 0.0012–0.0013.
- Their fitted Z = 0 values are 2.620(90), 1.656(97), 1.313(91). That gives D = −0.158(90),
  −0.140(97), −0.145(91), and D/D* = 1.4, 1.2, 1.3 (R2: 2.3, 2.1, 2.0).
- Taken at face value, that is a 0.69(39) MHz shift of the 2³S level, against R2's 1.09 MHz and
  the 0.48 MHz anomaly.
- Their plotted curve is a polynomial of degree 3 (2³S) or 4 (2³P) in Z; a quadratic misses it by
  11–15 device units.
- R2's reconstruction reproduces their plotted points: 30 of 36 within about one device unit. At
  Z = 10 the figure is lower by 0.006, 0.006, 0.003, which is 10–25% of those points' error bars.
- Checked in `rv1c_figure_output.txt`.
- What it changes: "This matches YPP23's own description" holds only for the sign and for |D|/U
  between 1 and 3. The plan's reason for the quadratic ("closest to YPP23's polynomial") is
  contradicted by the figure.

### Minor

- **m1. u_coef is too small for a₆₀** (plan:148). a₆₀ is YP10's fitted 1/Z² coefficient minus the
  two-loop part (verified to 3 × 10⁻⁵). Refits of YP10's table give it only to ±3 × 10⁻⁴,
  ±1.5 × 10⁻³, ±7 × 10⁻⁴, against the 5 × 10⁻⁵ assumed. With leverage 15, U grows by 0.005, 0.022,
  0.010; the joint |D|/U falls from 1.09 to 1.031. It cannot explain D, which would need a shift
  of −0.017. (`rv1c_a60_output.txt`)
- **m2. Fit family** (plan:118, 132–137). The leading expected term x²L³ is absent. The
  admissibility rule removes every form of degree 3 or more, which the small scatter shows are
  needed.
- **m3. H0's new 2³P₀ target.** 0.442 MHz gives D* = −0.1014 and a threshold of 0.0507. The primary
  fit then fails the plan's own admissibility test for 2³P₀ (0.0531). The plan keeps it as primary
  anyway, so D, U, every verdict and O3 are unchanged. H0 asked H1 to report this; H1 did not
  (`h1/REPORT.md`:153).
- **m4. H1's "the hint survives" was decided before H1 ran.** Its fixed-coefficient fit is R2's
  fit. ALT's verdict for the total follows from numbers the plan says its author already had (step
  0.056, σ 0.011, so U = 0.059). The joint fit equals R2's to 0.003 by construction. REPORT:9–11,
  86, the journal entry and P-021 (c) should say "H1 adds no constraint to R2's total".
- **m5. R2c checks the arithmetic, not the analysis.** Its code is independent (stdlib and mpmath
  only) and its blind commit 860d766 precedes the comparison commit, as the git log shows. It
  shares the plan and the CSVs and saw the label O3 beforehand, as it says itself. Its remark that
  |D|/U_min would be 6.7, 4.6, 4.5 without the model term (REPORT:111) invites the wrong reading.
- **m6. X2's log excess is the same curve, not a second anomaly.** On the control, which has no
  such term, the same fit returns a spurious +0.027 (S) and +0.010 (P). `RESULT.md`:81 reads it
  correctly. (`rv1c_x2_control_output.txt`)
- **m7. Point uncertainties.** The plan's values at Z = 10 are 0.057, 0.064, 0.059; the bars the
  authors draw are 0.023, 0.041, 0.023. Conservative, and not the limiting term.

### Notes

- **n1.** No CLAUDE.md rule break was found in this area. Sources are cited with lines, results
  are labelled exploratory, and P-006, P-015, P-021 are at `derived`. H1's new readings are
  declared single readings; the reviewer's reading of YP10's Bethe-log table gives the same four
  numbers (not blind).
- **n2.** H1's plan commit precedes the complete analysis commit by 8 minutes. "Before any
  per-contribution fit" cannot be verified from history; nothing contradicts it.
- **n3.** The agreement that only B₅₀ enters T at Z⁵α⁷ is a power-counting reading, not a code
  derivation.

## 2. Fit forms with √x (`rv1c_halfpower.py`, `rv1c_halfpower_output.txt`)

Requested by the lead reviewer. Range Z = 10–40, same points and weights. bh is the √x
coefficient.

| Form | State | D (u lin/quad) | χ² (dof) | bh (u lin/quad) |
|---|---|---|---|---|
| (a) b₀ + bh√x + b₁x | 2³S | −0.017 (0.116/0.037) | 0.231 (9) | −1.37 (0.48/0.15) |
| | 2³P₀ | −0.051 (0.175/0.054) | 0.272 (9) | −1.09 (0.71/0.22) |
| | 2³P₂ | −0.037 (0.159/0.050) | 0.082 (9) | −1.14 (0.66/0.21) |
| (b) + b₂x² | 2³S | +0.045 (0.57/0.18) | 0.113 (8) | −1.74 (3.3/1.1) |
| | 2³P₀ | +0.071 (0.84/0.27) | 0.051 (8) | −1.80 (4.8/1.5) |
| | 2³P₂ | −0.003 (0.79/0.26) | 0.065 (8) | −1.34 (4.6/1.5) |
| (c) + b_L x ln x | 2³S | +0.107 (1.05/0.34) | 0.098 (8) | −2.46 (9.3/3.0) |
| | 2³P₀ | +0.181 (1.51/0.48) | 0.039 (8) | −3.11 (13/4.2) |
| | 2³P₂ | +0.034 (1.46/0.48) | 0.060 (8) | −1.76 (13/4.2) |
| (d) linear | S / P₀ / P₂ | −0.350 / −0.321 / −0.314 | 84 / 25 / 31 (10) | |
| (d) quadratic | S / P₀ / P₂ | −0.251 / −0.242 / −0.231 | 2.7 / 1.4 / 0.84 (9) | |
| (d) cubic | S / P₀ / P₂ | −0.195 / −0.181 / −0.188 | 0.38 / 0.18 / 0.16 (8) | |
| (d) quartic | S / P₀ / P₂ | −0.124 / −0.113 / −0.129 | 0.053 / 0.041 / 0.042 (7) | |

With bh common to the three states:

| Form | bh (u lin/quad) | D (S, P₀, P₂) | u of D | χ² (dof) | separate-fit χ² (dof) |
|---|---|---|---|---|---|
| (a) | −1.24 (0.58/0.11) | −0.048, −0.014, −0.011 | 0.14/0.026 | 2.04 (29) | 0.58 (27) |
| (b) | −1.65 (4.0/0.76) | +0.031, +0.045, +0.051 | 0.69/0.13 | 0.29 (26) | 0.23 (24) |
| (c) | −2.45 (11/2.1) | +0.105, +0.104, +0.112 | 1.3/0.24 | 0.25 (26) | 0.20 (24) |

- **Intercept fixed, form (a):** at T the χ² is 0.44, 1.16, 0.62 (10 dof); at T + D* it is 6.7,
  1.6, 2.5.
- **Tolerate, not require.** The data tolerate a √x term. At equal parameter count it interpolates
  better than a polynomial and moves b₀ by +0.19 to +0.42, so D becomes compatible with 0.
- **Not required.** Other 3- and 4-parameter forms without √x fit as well or better (free log
  0.09; 1/x term 0.03) and give D = −0.7 and −0.4.
- **bh is poorly determined.** It is only pinned down when √x is the sole curvature term; once x²
  or x ln x is allowed, it is consistent with zero.
- **Control.** The hydrogenic remainder has no √x term. There, form (a) also beats the quadratic
  (χ² 0.19 against 30), returns a spurious bh = 6.2, and misses the known limit by −0.63 (the
  quadratic misses by +0.43). So this kind of preference is produced by ordinary logarithmic
  terms.
- **Plainly: 12 points at Z ≥ 10 cannot discriminate.**

What the papers assume about the remainder:
- YPP22a, `helike_new6.tex` 1005–1006: "we subtract all known logarithmic terms, apply a
  polynomial extrapolation, and then re-add the logarithmic terms back". Its `eq4b` (959–962)
  lists no term beyond (Zα)L a₈₁.
- YPP23, `helike_ma7_4.tex` 546–547: the new function "has a smooth behaviour in the region
  Z ≈ 0"; line 575: "The all-order data were fitted by a polynomial to yield results for the Z = 0
  limit."
- Neither gives a degree, range or weights. So they assume an analytic remainder with no
  half-integer powers and no higher-order logarithms.
- Their open dot at Z = 0 sits 0.007–0.012 below the end of their plotted curve, so the quoted
  value probably combines several fits (the area reviewer's inference).

## 3. Confirmed right

| Item | Reviewer | Project |
|---|---|---|
| T (formulas R1–R4 read independently from the papers) | 2.77801496, 1.79512441, 1.45772441 | 2.778015, 1.795124, 1.457724 |
| Table values and coefficients, own LaTeX parser vs S6-checked CSVs | 123 compared, 0 differences | — |
| G_nlog at all 36 points | e.g. 2.326716 … 1.704058 (2³S) | identical to printed digits |
| D, primary fit | −0.2509, −0.2421, −0.2307 | −0.251, −0.242, −0.231 |
| u_data / u_model | 0.0355, 0.0510, 0.0487 / 0.198, 0.157, 0.167 | same |
| U (uses the plan's u_coef and u_T, not recomputed) | 0.236, 0.210, 0.219 | 0.236, 0.210, 0.219 |
| X2 log excess | +0.0774, +0.0629, +0.0643 | +0.077, +0.063, +0.064 |
| H1 split of a₅₀ for 2³S (SE / VP / two-photon) | 0.178075 / 0.0179513 / −0.004879 | 0.1780750 / 0.0179513 / −0.00488 |
| H1 α⁵ tests for 2³S | −0.00491 / −0.000162 / +0.000119 | −0.00491 / −0.00016 / +0.00012 |
| H1 sensitivity to the unpublished log split | 1.28/0.80, 1.26/0.84, 1.29/0.81 | same magnitudes |
| S/P ratios | 1.036, 1.088 | 1.04, 1.09 |

Also confirmed: the Z = 20 gauge difference is 0; the plan's design thresholds (0.142, 0.0464,
0.0056) follow by arithmetic; S6's blind commit order (e06e154, aa85937, 7d39c72) holds in the
git log.

## 4. Verdict per task

- **S5/S6:** sound.
- **A3:** formulas, units, target and gates are correct, and it is honest about its lack of power.
  Weak points: the fit family, u_coef for fitted coefficients, the guess that the authors used a
  quadratic, and the admissibility rule.
- **R2:** correct, reproducible and candidly written. O3 is formally right but not robust. A fairer
  one-line summary is "below T by 0.15–0.28 for conventional forms, zero not excluded, no power at
  the gap's size".
- **R2c:** a valid implementation check. Marking P-006 `reproduced` would certify the arithmetic
  only.
- **H1:** the split below α⁷ is right where checked (2³S), and "location not determined" is right.
  ALT is unsound, "survives" adds nothing, and H0's request was not done.

## 5. Not covered

- Line-by-line reading of `a3_design.py`, `r2_analysis.py`, `r2c_check.py`, `h1_analysis.py`; their
  results were reproduced instead. No tests were run.
- H1's 2³P split (the J-centroid parts), its α⁶ tables, joint fit and decomposition table, beyond
  the sensitivities above. YPP19's A₄₀ readings.
- X4, X7 and the Wichmann–Kroll numbers. The S5 tables beyond the values H-B uses.
- Whether a √x term can arise physically. The area reviewer knows of no published Zα expansion
  with half-integer powers; that is not a derivation.

## 6. Suggestions

1. Record as new `derived` claims: the state-difference agreement (M3) and the authors' own Z = 0
   values with their uncertainty (M4). Add a note to P-006 and P-021 pointing to M1–M4.
2. For the preregistration: make state differences the tested quantity, and treat the common-mode
   part as untestable with these data. Calibrate the model term on a known-limit control and do
   not use ALT.
3. Give a₆₀ and other fitted coefficients their real uncertainty.
4. Only all-order points below Z = 10 would give this comparison power. On the control, points at
   Z = 2–9 with u = 0.01 cut the quadratic's model error from 0.033 to 0.017, and a Z = 2–20
   window cuts it to 0.006. The real curve is 3–8 times larger. This is a design estimate only
   (`rv1c_lowz_design_output.txt`).
5. H2's independent c₁⁽⁷,⁰⁾ is the only route that does not depend on extrapolation.

## Files and sources

All in `reviews/RV1/C_allorder/`, each run with `python -I`, each `.py` with a matching
`_output.txt`: `rv1c_reconstruct.py` (also writes `rv1c_reconstruct.json`), `rv1c_fits.py` (also
writes `rv1c_fits_summary.json`), `rv1c_a60.py`, `rv1c_common_mode.py`, `rv1c_closure_hydrogen.py`,
`rv1c_halfpower.py`, `rv1c_figure.py`, `rv1c_h1_check.py`, `rv1c_hydrogenic_shape.py`,
`rv1c_x2_control.py`, `rv1c_primary_degree.py`, `rv1c_lowz_design.py`.

Sources: the arXiv e-prints listed in `reviews/RV1/sources.sha256`, including arXiv:1506.01885v1
(hydrogenic self-energy tables used for the control).
