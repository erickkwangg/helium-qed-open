#!/usr/bin/env python3
"""W3b run 2 (2026-12-28; EXPLORATORY under D-007): the label-CROSS piece of the one-electron current of E_L2 of
helium 2^3S (W3b item 2, second piece; NOTES.md 37f, 39e) on the matched pairs of rule KD. Every number from
this file is an **estimate**. Nothing here changes E_L2, E_L or a verdict of W3.

    python helium/w3/el2_p3cross.py study --text helium/w3/el2_p3cross_study.txt

WHAT THIS IS. The one-electron current is D_p3 = D_p3,1 + D_p3,2, D_p3,a = (1/2) d_a lap_a. Its label-cross
response, <D_p3,1 psi|G|d_2 psi> + (1 <-> 2), is half the difference of the two rows of a matched pair,
    c(k) = (1/2) [k P_p3,-(k) - k P_p3,+(k)],      k P_p3,sigma(k) = -(3/s) k sum_n (alpha_n - alpha_K,n) beta_n/(omega_n + k),
and from the state alone c(k) -> A_c + D_c/k + ... with A_c = P3_A_cross and D_c = P3_D_cross of
el2_split.label_row (37f: D_c has no sum check). Run 1 found that the PLAIN SUMS of this piece are useless
(39e): each row's sum of alpha beta omega diverges with the ladder, and half the difference of two diverging
sums is not D_c. At a FIXED k far below the top of the ladder that problem does not arise: a pseudostate far
above k adds its closure weight and nothing else.

`study` (the step NOTES.md 39h planned before any estimator): c(k) on every pair that exists, at fixed k, with
    k [c(k) - A_c]            (it must tend to D_c if the rows resolve the cross piece at that k),
    the same with the pair's own closure A_c,N in place of A_c (the row's own closure error times k drops out),
    the steps between pairs at each k (the state, Omega_P, the ladder's density): what the rows do NOT resolve,
and, as a control, the same reading of the K term's DIRECT piece, whose sums converge and whose strength
D_direct = Q_10 is known by two routes. NO integral over k and no logarithmic sum of this piece is formed by
`study`: it only says up to which k a difference of two rows can be read, and so what an estimator may use.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3",):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el2_kdirect as kd  # noqa: E402

KS = [0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
STEPS = (("the state", "W10", "W8"), ("Omega_P", "V10", "W10"), ("the ladder's density", "H8", "W8"),
         ("Omega_P at S8", "W8", "P5"))


def kp_part(row, ks, part):
    """k P(k) of one part of the source on one row: part 'p3' (the one-electron current) or 'K'."""
    om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    ks = np.atleast_1d(np.asarray(ks, float))
    return -3 * ks * np.sum(src * be / (om + ks[:, None]), axis=1) / row["s"]


def closure_part(row, part):
    om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    return -3 * float(np.sum(src * be)) / row["s"]


def cross_of_pair(minus, plus, ks, part="p3"):
    """c(k) = (1/2) [k P_-(k) - k P_+(k)] and the pair's own closure of it."""
    return (0.5 * (kp_part(minus, ks, part) - kp_part(plus, ks, part)),
            0.5 * (closure_part(minus, part) - closure_part(plus, part)))


def direct_of_pair(minus, plus, ks, part="K"):
    """(1/2) [k P_-(k) + k P_+(k)] and the pair's own closure of it."""
    return (0.5 * (kp_part(minus, ks, part) + kp_part(plus, ks, part)),
            0.5 * (closure_part(minus, part) + closure_part(plus, part)))


def study(args):
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    ks = np.array(KS)
    L = ["W3b run 2, EXPLORATORY: a study at fixed k of the label-cross piece of the one-electron current of E_L2 of 2^3S on",
         "the matched pairs of rule KD (el2_p3cross.py study). No integral over k and no logarithmic sum is formed.", ""]
    out = {}
    for title, fn, part, akey, dkey in (
            ("CONTROL: the K term's DIRECT piece, (1/2)[kP_K,- + kP_K,+]", direct_of_pair, "K", "A_direct", "D_direct"),
            ("the one-electron current's CROSS piece, c(k) = (1/2)[kP_p3,- - kP_p3,+]", cross_of_pair, "p3",
             "P3_A_cross", "P3_D_cross")):
        L += [title, "   k          " + "".join("%13g" % k for k in KS)]
        vals = {}
        for name, (minus, plus) in pairs.items():
            lab = kd.label_strengths(minus["omega_s"], 10)
            c, a_n = fn(minus, plus, ks, part)
            vals[name] = (c, a_n, lab[akey], lab[dkey])
            L += [f"   {name}: A (state alone) = {lab[akey]:+.9f}, the pair's own closure = {a_n:+.9f} (difference {a_n - lab[akey]:+.2e}); "
                  f"D (state alone) = {lab[dkey]:+.9f}",
                  "     k [c - A]    " + "".join("%+13.6f" % v for v in ks * (c - lab[akey])),
                  "     k [c - A_N]  " + "".join("%+13.6f" % v for v in ks * (c - a_n)),
                  "     sqrt(k) (k [c - A_N] - D)" + "".join("%+11.4f" % v for v in np.sqrt(ks) * (ks * (c - a_n) - lab[dkey]))]
        L += ["   steps between pairs, k times the difference of (c - A_N) (what the rows do not resolve; to be read against D):"]
        for what, hi, lo in STEPS:
            if hi in vals and lo in vals:
                d = ks * ((vals[hi][0] - vals[hi][1]) - (vals[lo][0] - vals[lo][1]))
                L.append(f"     {what:22s} {hi:>3s} - {lo:<3s}" + "".join("%+13.6f" % v for v in d))
        L.append("")
        out[part] = {n: {"c": [float(x) for x in v[0]], "closure": v[1], "A": v[2], "D": v[3]} for n, v in vals.items()}
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"k": KS, "study": out}, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("study")
    s.add_argument("--text")
    s.add_argument("--out")
    args = ap.parse_args()
    {"study": study}[args.cmd](args)


if __name__ == "__main__":
    main()
