# Helium

Independent, machine-checked recomputation of the mα⁷ QED correction to helium's 2³S₁ and 2³P energies. The full plan is in [PREREGISTRATION.md](../PREREGISTRATION.md).

## Order of work

1. **H-B, all-order cross-check** (published data only). Ranks which contributions to recompute first.
2. **W1, wavefunctions,** with the **H-0 warm-up** as a code check.
3. **W2, lower orders** through mα⁶. This is the competence gate.
4. **W3 to W5:** relativistic Bethe logarithm, nonradiative and radiative mα⁷, in the order H-B sets.
5. **W6, Pass 2:** the total in a different gauge or regularization scheme.
6. **H-C, stretch:** leading mα⁸ terms.

## Layout (created as each piece starts)

| Folder | Work | Contents |
|---|---|---|
| `targets/` | Before W2 | Transcribed reference values (claims T-001 to T-003), each checked by a second agent or person |
| `allorder-crosscheck/` | H-B | Nuclear-charge fits of published all-order results for helium-like ions, and the ranking |
| `h0/` | H-0 | Certified upper bound on the critical nuclear charge, in exact rational arithmetic (task R1; the certificate, its checker and NOTES.md) |
| `wavefunctions/` | W1 | Two-electron variational code in extended precision, with convergence tables |
| `derivation/lower-orders/` | W2 | mα⁴ to mα⁶ |
| `derivation/bethe-log-relativistic/` | W3 | Relativistic correction to the Bethe logarithm |
| `derivation/a7-nonradiative/` | W4 | Nonradiative mα⁷ |
| `derivation/a7-radiative/` | W5 | Radiative mα⁷ |
| `derivation/pass2/` | W6 | The same total in a different scheme |

## Current step

H-B and W1. Not started.
