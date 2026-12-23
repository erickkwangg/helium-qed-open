"""W3c run 12: run 11's helium finding about x1/r1 functions, posed in the one-electron model (no helium number).

Run 11 (NOTES.md section 19) added 12 x1/r1 functions (constant times r1-hat at nucleus 1, zeta = 3 and 6 for Z = 2)
to the helium 3Po ladders. On the ratio-2 ladder they cut the error at k <= 300 by 20 to 100 times, but from k = 100 on
the error grew about like k with the other sign (an overshoot), and the basis's own k -> infinity limit moved above the
exact one by about 12/kappa_max. On the ratio-sqrt(2) ladder the overshoot at 1e4 was about 100 times smaller. Run 11's
reading: the steep functions must cancel the new functions' constant between r ~ 1/sqrt(2k) and 1/zeta, which a coarse
ladder does poorly. Section 19 proposed a ladder of zeta for the new functions as the remedy.

Here the same question in the l = 1 channel of hyd_adjoint.py (exact closed-form matrix elements, 1s, Z = 1), where the
exact rows are known to far better than the effects in question: the reference is run 10's full 96-function ladder plus
four a = 0 functions (zeta = 0.5, 1, 2, 4; it holds p phi exactly). Its own error is not measured here; in run 10 the
truncated ladders with the same four functions agreed with each other to about 1e-19 at k = 100 and 1e-17 at 1e6, so rows
below that are not resolved.
Ladders, each with r^1 and r^2 per zeta (the one-electron form of the helium ladders' x1 r1^a, a = 0, 1), zeta from
1/8 to kappa_max = 4096: 'coarse' (ratio 2) and 'half' (ratio sqrt 2). Added a = 0 functions r^0 exp(-zeta r):
'two' (zeta = 1.5 and 3, the helium choice scaled to Z = 1; neither holds p phi exactly), and 'ladder' (zeta = 1.5 2^j
up to kappa_max). Printed: k P_N(k) - k P_ref(k) at k = 10 to 1e6, and the basis's own limit minus 5/2. Every number
is an estimate on a finite basis (mpmath, 80 digits); none is a helium number.

Run:  python helium/checks/w3c/hyd_coarse.py      (output: hyd_coarse_output.txt; about a minute)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hyd_adjoint as ha  # noqa: E402
import hyd_pl2  # noqa: E402

DPS = 80
Z = 1
KS = ("10", "100", "1000", "10000", "100000", "1000000")
KAPPA_MAX = 4096


def zetas(ratio):
    out, z = [], mp.mpf(1) / 8
    while z <= KAPPA_MAX * (1 + mp.mpf(10) ** -20):
        out.append(z)
        z *= ratio
    return out


def a0_sets():
    lad, z = [], mp.mpf("1.5")
    while z <= KAPPA_MAX:
        lad.append(z)
        z *= 2
    return {"none": [], "two": [mp.mpf("1.5"), mp.mpf(3)], "ladder": lad}


def reference():
    n, z0, g = hyd_pl2.LADDERS[2]
    funcs = [(1, z) for z in hyd_pl2.ladder(n, z0, g)] + [(0, mp.mpf(z)) for z in ("0.5", "1", "2", "4")]
    mats = ha.build(funcs, Z)
    return {k: ha.kp(mats, Z, k) for k in KS}


def table():
    rows = {}
    with mp.workdps(DPS):
        ref = reference()
        for lname, ratio in (("coarse", mp.mpf(2)), ("half", mp.sqrt(2))):
            base = [(a, z) for z in zetas(ratio) for a in (1, 2)]
            for sname, extra in a0_sets().items():
                mats = ha.build(base + [(0, z) for z in extra], Z)
                dev = {k: ha.kp(mats, Z, k) - ref[k] for k in KS}
                rows[(lname, sname)] = {"n": len(base) + len(extra), "dev": dev,
                                        "limit": ha.limit(mats, Z) - mp.mpf(5) / 2}
    return rows


def main():
    rows = table()
    lines = [__doc__.split("Run:")[0].strip(), ""]
    lines.append(f"{'ladder':>7} {'a = 0':>7} {'N':>4} {'limit - 5/2':>12}  " +
                 "  ".join(f"{'k = ' + k:>11}" for k in KS))
    for (lname, sname), r in rows.items():
        lines.append(f"{lname:>7} {sname:>7} {r['n']:>4} {mp.nstr(r['limit'], 3):>12}  " +
                     "  ".join(f"{mp.nstr(r['dev'][k], 3):>11}" for k in KS))
    lines.append("")
    lines.append("the same rows divided by sqrt(k):")
    for (lname, sname), r in rows.items():
        lines.append(f"{lname:>7} {sname:>7} {r['n']:>4} {'':>12}  " +
                     "  ".join(f"{mp.nstr(r['dev'][k] / mp.sqrt(mp.mpf(k)), 3):>11}" for k in KS))
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(HERE, "hyd_coarse_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    return rows


if __name__ == "__main__":
    main()
