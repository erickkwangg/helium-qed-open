# Convergence of the nonrelativistic energies (task S8)

Helium with an infinitely heavy nucleus, in hartree. Produced by `python helium/wavefunctions/run_convergence.py` on 2026-12-11 (Python 3.12.16, python-flint 0.9.0, 512-bit arithmetic).

These energies are numerical estimates. Each is a variational upper bound up to rounding in the eigenvalue solve. The convergence uncertainty is judged from the change between consecutive basis sizes.

Reference values: Aznabaev, Bekbaev and Korobov, *Nonrelativistic energy levels of helium atom*, Phys. Rev. A **98**, 012510 (2018), Table II, arXiv:1810.11288 (computed with up to 22 000 exponential basis functions):

- 1¹S: -2.90372437703411959831115924519440443
- 2³S: -2.17522937823679130573897827820681125

## 1¹S

Basis: double basis: exponent pairs (α, β) = (2, 2) and (6, 6), all a + b + c ≤ Ω, a ≤ b.

| Ω | N | Energy | Change from previous Ω | Minus reference |
|---|---|---|---|---|
| 2 | 14 | -2.903183932461187 |  | 5.404e-04 |
| 3 | 26 | -2.903682181254012 | -4.982e-04 | 4.220e-05 |
| 4 | 44 | -2.903722013152767 | -3.983e-05 | 2.364e-06 |
| 5 | 68 | -2.903724180806653 | -2.168e-06 | 1.962e-07 |
| 6 | 100 | -2.903724357827538 | -1.770e-07 | 1.921e-08 |
| 7 | 140 | -2.903724374846047 | -1.702e-08 | 2.188e-09 |
| 8 | 190 | -2.903724376748237 | -1.902e-09 | 2.859e-10 |
| 9 | 250 | -2.903724376988679 | -2.404e-10 | 4.544e-11 |
| 10 | 322 | -2.903724377023816 | -3.514e-11 | 1.030e-11 |
| 11 | 406 | -2.903724377030539 | -6.723e-12 | 3.581e-12 |
| 12 | 504 | -2.903724377032463 | -1.924e-12 | 1.657e-12 |

## 2³S

Basis: single basis: (α, β) = (5/2, 4/5), all a + b + c ≤ Ω.

| Ω | N | Energy | Change from previous Ω | Minus reference |
|---|---|---|---|---|
| 2 | 10 | -2.170484659751340 |  | 4.745e-03 |
| 3 | 20 | -2.174836453997579 | -4.352e-03 | 3.929e-04 |
| 4 | 35 | -2.175204306693791 | -3.679e-04 | 2.507e-05 |
| 5 | 56 | -2.175227995686597 | -2.369e-05 | 1.383e-06 |
| 6 | 84 | -2.175229317013039 | -1.321e-06 | 6.122e-08 |
| 7 | 120 | -2.175229367813810 | -5.080e-08 | 1.042e-08 |
| 8 | 165 | -2.175229375840289 | -8.026e-09 | 2.397e-09 |
| 9 | 220 | -2.175229377114613 | -1.274e-09 | 1.122e-09 |
| 10 | 286 | -2.175229377761489 | -6.469e-10 | 4.753e-10 |
| 11 | 364 | -2.175229378015804 | -2.543e-10 | 2.210e-10 |
| 12 | 455 | -2.175229378131479 | -1.157e-10 | 1.053e-10 |
| 13 | 560 | -2.175229378184567 | -5.309e-11 | 5.222e-11 |
| 14 | 680 | -2.175229378210027 | -2.546e-11 | 2.676e-11 |
| 15 | 816 | -2.175229378222634 | -1.261e-11 | 1.416e-11 |
| 16 | 969 | -2.175229378229081 | -6.448e-12 | 7.710e-12 |

## Result

- 1¹S: the largest basis differs from the reference by 1.7e-12 hartree; rounded to 12 significant digits the two values are identical.
- 2³S: the largest basis differs from the reference by 7.7e-12 hartree; rounded to 11 significant digits the two values are identical.
