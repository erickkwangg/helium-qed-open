"""W3c run 11: do x1/r1 functions remove the steep ladders' c0 sqrt(k)/kappa_max error? (helium 2³S, psi omega 5;
blind; pointwise rows only, no integral over k, no value of E_L2). NOTES.md section 19.

Input: he_x1r1_output.txt, four runs of he_x1r1.py at psi omega 5: the ladders 'dense' (kappa_max 5120) and 'ext'
(dense plus 10240), each alone ('none') and with the 12 functions r1^-1 r2^b exp(-zeta r1 - beta r2), zeta 3, 6,
beta 4/5, 5/2, b 1, 2, 3 ('new'); and a fifth, the 'half' ladder (ratio sqrt 2, kappa_max 5120) with them. Printed:

1. 'dense none' against run 7's 'dense' rows (he_pl2_ladder_output.txt), which it must reproduce.
2. The step ext - dense of k P_N, without and with the new functions, over sqrt(k). Without them run 10's law predicts
   Delta/sqrt(k) about c0 (1/5120 - 1/10240) at every k; if the new functions remove the error at its root, the step
   with them is much smaller.
3. The basis's own k -> infinity limit A2N = a^T S^-1 b / <psi|psi> minus psi's exact A2 (run 10: the deficit falls
   in proportion to 1/kappa_max on the ladders alone; in the one-electron model the r-hat function removes it).
4. k^1.5 delta, delta = kP - [A2 + B/sqrt k + (C ln k + D)/k] with psi's own constants (he_own_d_output.txt), for the
   four runs and for run 10's rows extrapolated in 1/kappa_max (halfx2 + (halfx2 - halfx)/3).
5. If the output also holds the 'half' ladder with the new functions (a fifth run): its k^1.5 delta against the half
   ladder alone (run 7) and run 10's extrapolated rows.
Estimates; nothing here is proved.

Run:  python helium/checks/w3c/he_x1r1_compare.py        (output: he_x1r1_compare_output.txt)
"""
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import he_tail_model  # noqa: E402

RUNS = (("dense", "none"), ("dense", "new"), ("ext", "none"), ("ext", "new"))      # the four runs of part 2 to 4


def runs(path=os.path.join(HERE, "he_x1r1_output.txt")):
    """{(ladder, 'none' or 'new'): (ks, kP, A2N)} from he_x1r1.py's printed blocks."""
    out = {}
    for block in open(path, encoding="utf-8").read().split("ladder ")[1:]:
        m = re.match(r"(\w+) .*?N (\d+) = (\d+) \+ (\d+) new", block)
        rows = re.findall(r"\nk +(\d+)  kP (\S+)", block)
        a2n = float(re.search(r"\nA2N (\S+)", block).group(1))
        out[(m.group(1), "new" if int(m.group(4)) else "none")] = (np.array([float(k) for k, _ in rows]),
                                                                   np.array([float(v) for _, v in rows]), a2n)
    return out


def run7_dense(om=5, path=os.path.join(HERE, "he_pl2_ladder_output.txt")):
    text = open(path, encoding="utf-8").read()
    block = text.split(f"ladder dense steep degree 4 max_a 1 max_c 1 xb -1: N 432; psi omega {om} ")[1]
    block = block.split("total seconds")[0]
    rows = re.findall(r"\nk +(\d+)  kP (\S+)", block)
    return np.array([float(k) for k, _ in rows]), np.array([float(v) for _, v in rows])


def main():
    r = runs()
    print(__doc__.split("\n\n")[0])
    ks, base, _ = r[("dense", "none")]
    k7, r7 = run7_dense()
    assert np.array_equal(ks, k7)
    print(f"\n1. 'dense none' minus run 7's 'dense' rows: largest |difference| {np.max(np.abs(base - r7)):.2e}")
    print("\n2. step ext - dense of k P_N (kappa_max 5120 -> 10240):")
    print(f"{'k':>9} {'none':>12} {'/sqrt k':>11} {'new':>12} {'/sqrt k':>11} {'none/new':>9}")
    d0 = r[("ext", "none")][1] - r[("dense", "none")][1]
    d1 = r[("ext", "new")][1] - r[("dense", "new")][1]
    for k, a, b in zip(ks, d0, d1):
        print(f"{k:9.0f} {a:12.4e} {a / np.sqrt(k):11.3e} {b:12.4e} {b / np.sqrt(k):11.3e} {a / b:9.1f}")
    c = he_tail_model.own_constants()[5]
    print(f"\n3. A2N - A2(psi), A2(psi) = {c[0]:.10f}:")
    for key in RUNS:
        print(f"   {key[0]:>5} {key[1]:>4}  {r[key][2] - c[0]: .4e}")
    print("\n4. k^1.5 delta with psi's own constants (omega 5):")
    kt, rt = he_tail_model.ladder_rows(5)
    ext10 = he_tail_model.extrapolated(rt)[0]
    names = [f"{a} {b}" for a, b in RUNS] + ["run 10 extrap."]
    print(f"{'k':>9} " + " ".join(f"{n:>14}" for n in names))
    cols = [he_tail_model.k15_delta(ks, r[key][1], c) for key in RUNS]
    e10 = dict(zip(kt, he_tail_model.k15_delta(kt, ext10, c)))
    for i, k in enumerate(ks):
        print(f"{k:9.0f} " + " ".join(f"{col[i]:14.3f}" for col in cols) + f" {e10.get(k, float('nan')):14.3f}")
    if ("half", "new") in r:
        kh, rh, a2h = r[("half", "new")]
        assert np.array_equal(kh, kt)
        print(f"\n5. The half ladder (ratio sqrt 2, kappa_max 5120) with the same 12 functions: A2N - A2(psi) {a2h - c[0]: .4e}"
              f" (alone, run 7: see he_pl2_ladder_output.txt). k^1.5 delta:")
        print(f"{'k':>9} {'half alone':>14} {'half new':>14} {'run 10 extrap.':>14} {'new - extrap.':>14}")
        alone = he_tail_model.k15_delta(kt, rt[0], c)
        withn = he_tail_model.k15_delta(kt, rh, c)
        for i, k in enumerate(kt):
            print(f"{k:9.0f} {alone[i]:14.3f} {withn[i]:14.3f} {e10[k]:14.3f} {withn[i] - e10[k]:14.3f}")


if __name__ == "__main__":
    main()
