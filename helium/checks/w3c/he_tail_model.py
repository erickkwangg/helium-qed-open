"""W3c run 10: what limits the steep half ladders near k = 10^5, and which large-k form the tail of P_L2 has (helium 2³S,
blind; pointwise rows only, no integral over k, no value of E_L2). NOTES.md section 18.

Input: the rows k P_N(k) of the three half ladders at psi omega 5 (he_pl2_ladder_output.txt: 'half', top exponent
kappa_max = 5120; 'halfx', 20480; 'halfx2', 81920; each step multiplies kappa_max by 4) and psi's own A2, B, C, D
(he_own_d_output.txt, run 9). No new quadrature or solve.

1. The ladder error. The step between two ladders, Delta(k) = kP(next) - kP(this), is printed against sqrt(k), and the
   ratio of the two steps. If each ladder's error is c0 sqrt(k)/kappa_max, Delta/sqrt(k) is the same at every k and
   the ratio is 4.
2. The rows extrapolated in 1/kappa_max: halfx2 + (halfx2 - halfx)/3, and with the measured ratio q instead of 4
   (halfx2 + (halfx2 - halfx)/(q - 1), Aitken). Printed as k^1.5 delta, delta = kP - [A2 + B/sqrt k + (C ln k + D)/k].
3. Least-squares fits of k^1.5 delta on the extrapolated rows, in windows of k, with five forms:
      EF       E + F ln k                       (run 9's form)
      EFG      E + F ln k + G/sqrt k            (run 9's second form)
      EGH      E + (G + H ln k)/sqrt k          (F = 0: the one-electron form, hyd_e32.py)
      EGHI     E + (G + H ln k)/sqrt k + I/k    (F = 0, one more order)
      EFGH     E + F ln k + (G + H ln k)/sqrt k (F free)
   and the tail each fit implies beyond K, Int_K^inf k^-1.5 [k^1.5 delta] dk
      = 2 (E + F (ln K + 2))/sqrt K + (G + H (ln K + 1))/K + 2 I/(3 K^1.5),
   at K = 10^4 and 3 x 10^4 (the k integral's part beyond K, before the factor 4/3 pi of E_L2), and each fit's value at
   k = 3 x 10^4 and 10^5 against the extrapolated row there.
Estimates; nothing here is proved.

Run:  python helium/checks/w3c/he_tail_model.py        (output: he_tail_model_output.txt)
"""
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import he_own_d  # noqa: E402

LADDERS = (("half", 5120), ("halfx", 20480), ("halfx2", 81920))
FORMS = ("EF", "EFG", "EGH", "EGHI", "EFGH")
WINDOWS = ((100, 3000), (300, 10000), (100, 10000), (300, 30000), (1000, 30000), (100, 30000))


def own_constants(path=os.path.join(HERE, "he_own_d_output.txt")):
    """A2(psi), B(psi), C(psi), D(psi) by omega_psi, as printed by he_own_d.py."""
    text = open(path, encoding="utf-8").read()
    pat = r"omega_psi (\d): A2\(psi\) (\S+)  B\(psi\) (\S+)  C\(psi\) (\S+)  D\(psi\) (\S+)"
    return {int(m.group(1)): tuple(float(x) for x in m.group(2, 3, 4, 5)) for m in re.finditer(pat, text)}


def ladder_rows(om=5):
    """k and the rows k P_N of the three ladders (arrays), same k for all."""
    rows = [he_own_d.half_rows(ladder=name)[om]["rows"] for name, _ in LADDERS]
    ks = np.array([k for k, _ in rows[0]])
    for r in rows[1:]:
        assert np.array_equal(ks, np.array([k for k, _ in r]))
    return ks, [np.array([v for _, v in r]) for r in rows]


def k15_delta(ks, kp, consts):
    A, B, C, D = consts
    return (kp - (A + B / np.sqrt(ks) + (C * np.log(ks) + D) / ks)) * ks ** 1.5


def steps(ks, rs):
    d1, d2 = rs[1] - rs[0], rs[2] - rs[1]
    return d1, d2, d1 / d2


def extrapolated(rs):
    """(Richardson with ratio 4, Aitken with the measured ratio) in 1/kappa_max."""
    d1, d2 = rs[1] - rs[0], rs[2] - rs[1]
    return rs[2] + d2 / 3, rs[2] + d2 / (d1 / d2 - 1)


def columns(form, k):
    one, lk, rs = np.ones_like(k), np.log(k), 1 / np.sqrt(k)
    return {"EF": [one, lk], "EFG": [one, lk, rs], "EGH": [one, rs, lk * rs], "EGHI": [one, rs, lk * rs, 1 / k],
            "EFGH": [one, lk, rs, lk * rs]}[form]


def fit(form, k, y):
    """(E, F, G, H, I) with the absent ones 0, and the rms."""
    X = np.vstack(columns(form, k)).T
    c = np.linalg.lstsq(X, y, rcond=None)[0]
    names = {"EF": "EF", "EFG": "EFG", "EGH": "EGH", "EGHI": "EGHI", "EFGH": "EFGH"}[form]
    full = dict.fromkeys("EFGHI", 0.0)
    full.update(zip(names, c))
    return tuple(full[x] for x in "EFGHI"), float(np.sqrt(np.mean((X @ c - y) ** 2)))


def tail(p, K):
    E, F, G, H, I = p
    return 2 * (E + F * (math.log(K) + 2)) / math.sqrt(K) + (G + H * (math.log(K) + 1)) / K + 2 * I / (3 * K ** 1.5)


def value(p, k):
    E, F, G, H, I = p
    return E + F * math.log(k) + (G + H * math.log(k)) / math.sqrt(k) + I / k


def main():
    print(__doc__.split("Run:")[0].strip())
    consts = own_constants()[5]
    ks, rs = ladder_rows(5)
    d1, d2, q = steps(ks, rs)
    print()
    print("1. ladder steps at psi omega 5 (rows k P_N):")
    print("         k   halfx - half   /sqrt k     halfx2 - halfx  /sqrt k     ratio")
    for i, k in enumerate(ks):
        print(f"  {k:9.0f}  {d1[i]: .4e}  {d1[i] / math.sqrt(k): .4e}  {d2[i]: .4e}  {d2[i] / math.sqrt(k): .4e}  {q[i]:6.3f}")
    rich, ait = extrapolated(rs)
    print()
    print("2. k^1.5 delta with psi's own A2, B, C, D (omega 5), on each ladder and extrapolated in 1/kappa_max:")
    print("         k       half      halfx     halfx2   extrap(4)  extrap(q)")
    y = {}
    for name, r in (("half", rs[0]), ("halfx", rs[1]), ("halfx2", rs[2]), ("rich", rich), ("ait", ait)):
        y[name] = k15_delta(ks, r, consts)
    for i, k in enumerate(ks):
        print(f"  {k:9.0f} " + " ".join(f"{y[n][i]:10.3f}" for n in ("half", "halfx", "halfx2", "rich", "ait")))
    i3, i5 = list(ks).index(30000.0), list(ks).index(100000.0)
    print()
    print("3. fits on the rows extrapolated with ratio 4; tails beyond K = 1e4 and 3e4 (k integral, before 4/3 pi), and each")
    print(f"   fit's value at k = 3e4 and 1e5 (extrapolated rows there: {y['rich'][i3]:.2f} and {y['rich'][i5]:.2f}):")
    for lo, hi in WINDOWS:
        m = (ks >= lo) & (ks <= hi)
        for form in FORMS:
            if len(columns(form, ks[m])) >= m.sum():
                continue
            p, rms = fit(form, ks[m], y["rich"][m])
            E, F, G, H, I = p
            print(f"  k {lo:5d}-{hi:5d} ({m.sum()} k) {form:5s} E {E:8.2f} F {F:7.2f} G {G:9.1f} H {H:8.1f} I {I:9.0f}"
                  f"  rms {rms:6.3f}  tail 1e4 {tail(p, 1e4):6.3f}  3e4 {tail(p, 3e4):6.3f}"
                  f"  at 3e4 {value(p, 3e4):7.2f}  1e5 {value(p, 1e5):7.2f}")


if __name__ == "__main__":
    main()
