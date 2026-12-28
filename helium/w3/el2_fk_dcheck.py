#!/usr/bin/env python3
"""W3b run 2 (2026-12-28; EXPLORATORY under D-007): a reading ADDED AFTER RULE FK WAS APPLIED. It forms no value
and changes no rule. Does the response of the matched pairs at low k support the STRENGTH of each small piece?

    python helium/w3/el2_fk_dcheck.py --text helium/w3/el2_fk_dcheck.txt

Why. The one-electron current's cross strength P3_D_cross has no sum check (NOTES.md 37f, 39b, 39e): the plain
sums of the one-electron current diverge. At a fixed k the pairs give S(k) = k [c(k) - A] (el2_p3cross.py), which
must tend to the piece's D. The K term's direct piece is the control: its D = Q_10 is known by two routes (38e).

What is printed, for both pieces on every pair, with S at k = 10 and 30 (where the pairs agree, 40d):
  1. the factor by which x D - S(k) falls from k = 10 to 30 for trial strengths x D, x = 0.90 ... 1.10
     (a pure k^(-1/2) approach gives sqrt(3) = 1.732);
  2. the x at which that factor is sqrt(3): what a pure k^(-1/2) law would make of the strength. For the control
     this misjudges a known D, which measures the method;
  3. for the one-electron cross piece, the x at which its factor equals the CONTROL's factor at x = 1 on the same
     pair: the strength the response supports IF the two pieces approach their D in the same way.
A WEAK check: item 3 rests on that if, which is an assumption, not a result.
"""
import argparse
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import el2_kdirect as kd  # noqa: E402
import el2_p3cross as pc  # noqa: E402

XS = (0.90, 0.95, 0.98, 1.00, 1.02, 1.05, 1.10)


def fall(s10, s30, d):
    """The factor by which d - S(k) falls from k = 10 to k = 30."""
    return (d - s10) / (d - s30)


def x_for_factor(s10, s30, d, factor):
    """The x with (x d - S(10)) = factor (x d - S(30))."""
    return (s10 - factor * s30) / (d * (1 - factor))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--text")
    args = ap.parse_args()
    names = [n for n in list(pc.FK_PAIRS) + list(kd.EXTRA) if kd.plus_path(n).exists()]
    L = ["W3b run 2, EXPLORATORY: a reading ADDED AFTER RULE FK WAS APPLIED (el2_fk_dcheck.py). It forms no value.",
         "The factor by which x D - S(k) falls from k = 10 to 30, S(k) = k [c(k) - A] of a matched pair, for trial strengths x D.",
         "A pure k^(-1/2) approach gives 1.732.", ""]
    got = {}
    for which in pc.PIECES:
        L += [f"{which}:", "   pair    S(10)        S(30)        D (state alone)   " + "".join(f"x = {x:4.2f}  " for x in XS)
              + " x for a pure k^(-1/2) law"]
        for n in names:
            pair = (kd.load_minus(n), kd.load_plus(n))
            lab = kd.label_strengths(pair[0]["omega_s"], 10)
            s10, s30 = (pc.piece_estimate(*pair, lab, which, K)["S"] for K in (10.0, 30.0))
            d = lab[pc.PIECES[which][3]]
            got[(which, n)] = (s10, s30, d)
            L.append(f"   {n:4s}   {s10:+.7f}   {s30:+.7f}   {d:+.7f}        " + "".join(f"{fall(s10, s30, x * d):8.3f}  " for x in XS)
                     + f"   {x_for_factor(s10, s30, d, math.sqrt(3)):.4f}")
        L.append("")
    L += ["the x at which the one-electron cross piece falls by the CONTROL's factor (the K term's direct piece at x = 1, same pair):"]
    for n in names:
        c = fall(*got[("K_direct", n)])
        x = x_for_factor(*got[("p3_cross", n)], c)
        L.append(f"   {n:4s}   the control's factor {c:.4f}   x = {x:.4f}   (P3_D_cross would be {x * got[('p3_cross', n)][2]:+.6f}; "
                 f"the quadrature has {got[('p3_cross', n)][2]:+.6f})")
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)


if __name__ == "__main__":
    main()
