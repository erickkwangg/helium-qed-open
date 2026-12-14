# RV1 area D: X1 (derivation of E_exch's three-body contact term) and H4

Reviewer: area reviewer D (model claude-fable-5-2). Exploratory (DEVIATIONS.md D-004).
Version 2, 18:07 UTC 2026-12-14. Still being written; item 2 (own re-derivation) is done, the rest is preliminary.

## 0. Bottom line (preliminary)

- X1 is a careful re-computation, but its starting formulas are PYP20's. The low-energy parts
  E_L2 and E_L3, the middle-energy triple retardation H_1 and the seagull term H_4 all start from
  the same expressions that PYP20 writes (PYP20 = arXiv:2004.12728v2, lines 264-270, 351-366,
  385-397, 629-650, 823-836). X1 re-does the operator algebra and the loop integrals with its own
  code. That is a strong check of PYP20's algebra and integrals. It is not an independent check
  of the set-up: the list of diagrams, the split into low and middle photon momenta, and the
  matching to the Bethe-logarithm part E_L are all taken from the paper.
- The "second scheme" (claim P-013) uses the same integrands as scheme 1 (X1's own notes say so,
  NOTES.md section 5e, last paragraph). It tests the regularization only.
- So "E_exch is ruled out as the cause" is too strong. What is shown: one operator coefficient of
  the published formula is reproduced from the published starting formulas.

## 1. Findings by severity

(to be filled as items are verified)

## 2. Confirmed right

- **The 'Thomson chain' of the contact term (H_4 + E_L2 + its low-energy continuation): confirmed
  exactly by my own, different route.** Script `rv1d_thomson_euclid.py`, output
  `rv1d_thomson_euclid_output.txt`. Route: coordinate space, imaginary-frequency photon propagator,
  d = 3, no cutoff, no dimensional regularization, no split into low and middle photon momenta, no
  time orderings; an isotropic atom in the dipole approximation plus a static seagull scatterer at
  distance R. Result (exact, SymPy): the order-alpha^7 term is
  (alpha^2/(2 pi m^3 R)) sum_n |p_n|^2 a_n [ (16/9) ln(a_n R) - 272/135 + (16/9) gamma + (88/45) ln 2 ].
  PYP20's printed H_L2 (lines 374-376) and H_4,3 (lines 966-970), with the low-energy cutoff
  replaced by the exact resolvent, give the same expression. Difference: exactly 0.
  This chain carries 80/45 of the 88/45 logarithm and -272/135 + (8/45) ln 2 = -1.892 of the
  constant -1544/675 = -2.287 (83%).

## 3. Verdict per task

- X1: sound as an algebra-and-integral check; overclaimed as an "independent derivation".
- H4: not yet reviewed.

## 4. Not covered

Everything not listed above (this is version 1).
