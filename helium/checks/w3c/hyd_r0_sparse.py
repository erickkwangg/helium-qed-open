"""W3c run 13: how sparse a ladder of r^0 functions may be, in the one-electron model (no helium number).

Run 12 (hyd_coarse.py, NOTES.md section 20) found that a ladder of r^0 exp(-zeta r) functions (the one-electron
analogue of the helium x1/r1 functions), zeta = 1.5 2^j up to kappa_max (12 functions), removes the coarse ladder's
error at every k up to 1e6, where with two fixed ones it grows about like k from k ~ 1e3 and at 1e6 exceeds the error
without them. In helium each zeta costs six functions (b = 1, 2, 3 and two beta) and their matrix elements are the
slow ones, so the next helium step needs to know how few zeta will do. Here the same l = 1 channel (hyd_adjoint.py,
exact matrix elements, 1s, Z = 1) and the same reference and ladders as hyd_coarse.py ('coarse', ratio 2, and 'half',
ratio sqrt 2, r^1 and r^2 per zeta from 1/8 to kappa_max = 4096), with r^0 sets: ratio 2, 4 and 8 from zeta = 1.5 up
to kappa_max; ratio 2 stopped at kappa_max / 16 and at kappa_max / 256; two fixed ones plus one at the top. Printed:
k P_N(k) - k P_ref(k) at k = 10 to 1e6, and the basis's own limit minus 5/2. Every number is an estimate on a finite
basis (mpmath, 80 digits); none is a helium number.

Run:  python helium/checks/w3c/hyd_r0_sparse.py      (output: hyd_r0_sparse_output.txt; one to two minutes)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hyd_adjoint as ha  # noqa: E402
import hyd_coarse as hc  # noqa: E402


def geometric(z0, ratio, top):
    out, z = [], mp.mpf(z0)
    while z <= top * (1 + mp.mpf(10) ** -20):
        out.append(z)
        z *= ratio
    return out


def r0_sets():
    K = hc.KAPPA_MAX
    return {
        "x2": geometric("1.5", 2, K),
        "x4": geometric("1.5", 4, K),
        "x8": geometric("1.5", 8, K),
        "x2 to K/16": geometric("1.5", 2, K / 16),
        "x2 to K/256": geometric("1.5", 2, K / 256),
        "two + top": [mp.mpf("1.5"), mp.mpf(3), mp.mpf(K)],
    }


def table():
    rows = {}
    with mp.workdps(hc.DPS):
        ref = hc.reference()
        for lname, ratio in (("coarse", mp.mpf(2)), ("half", mp.sqrt(2))):
            base = [(a, z) for z in hc.zetas(ratio) for a in (1, 2)]
            for sname, extra in r0_sets().items():
                mats = ha.build(base + [(0, z) for z in extra], hc.Z)
                dev = {k: ha.kp(mats, hc.Z, k) - ref[k] for k in hc.KS}
                rows[(lname, sname)] = {"n": len(base) + len(extra), "m": len(extra), "dev": dev,
                                        "limit": ha.limit(mats, hc.Z) - mp.mpf(5) / 2}
    return rows


def main():
    rows = table()
    lines = [__doc__.split("Run:")[0].strip(), ""]
    lines.append(f"{'ladder':>7} {'r^0 set':>12} {'r^0':>4} {'N':>4} {'limit - 5/2':>12}  " +
                 "  ".join(f"{'k = ' + k:>11}" for k in hc.KS))
    for (lname, sname), r in rows.items():
        lines.append(f"{lname:>7} {sname:>12} {r['m']:>4} {r['n']:>4} {mp.nstr(r['limit'], 3):>12}  " +
                     "  ".join(f"{mp.nstr(r['dev'][k], 3):>11}" for k in hc.KS))
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(HERE, "hyd_r0_sparse_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    return rows


if __name__ == "__main__":
    main()
