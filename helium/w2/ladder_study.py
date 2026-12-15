#!/usr/bin/env python3
"""Task R3 (W2): which exponent ladders give a stable pseudostate Bethe logarithm (hydrogen 1s, Z = 1).

    python helium/w2/ladder_study.py > helium/w2/ladder_study_output.txt

Ladder alpha = alpha0 * ratio^j (j < steps) with `powers` radial powers per rung; the top exponent
is about 1e9 to 1e10 in every row. Columns: the error of ln k0 against the known value and the
relative error of the sum rule D. Estimates. Finding (run 1): too few powers per rung make the
top of the ladder carry spurious weight; D then exceeds its exact value and ln k0 is too large
by about (delta D / D) ln(omega_top). The sum rule is therefore the diagnostic to watch in helium.
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hydrogen_bethe as hb  # noqa: E402

ref = float(hb.REFERENCE["1s"])
print("hydrogen 1s, Z = 1, alpha0 = 1/2 (estimates)")
print("ratio steps powers   n   alpha_top    ln k0 - reference    1 - D/D_exact")
for ratio, steps in ((2, 34), (3, 21), (4, 17)):
    for powers in (4, 5, 6, 7):
        r = hb.hydrogen_bethe("1s", 1, (1, 2), (ratio, 1), steps, powers, prec=768)
        print(f"  {ratio}    {steps}     {powers}    {r['n']:3d}   {0.5 * ratio ** (steps - 1):.2e}   "
              f"{float(r['lnk0']) - ref:+.3e}          {1 - float(r['D'] / r['D_exact']):+.3e}", flush=True)
