#!/usr/bin/env python3
"""Task H5, Q63 investigation: are PYP21's printed integration formulas for the (ln r + γ)
operators correct? (exploratory, D-003)

PYP21 = arXiv:2103.01037v2 (hea7lamb_v2.tex). Each formula below is transcribed from the cited line
(a single reading) and compared with a direct numerical evaluation of the six-dimensional integral
(1/16π²) ∫d³r1 d³r2 e^(−α r1 − β r2 − δ r) K, done with the triangle quadrature of
helium/wavefunctions/quadrature.py (an estimate, accurate to about 1e-10 here). Both α > β and
α < β are tested; for α < β the last formula is used through the analytic continuation PYP21 prints
(lines 652-653), which mpmath's polylog performs automatically on the principal branch.

    python helium/checks/h5/check_pyp21_integrals.py > helium/checks/h5/check_pyp21_integrals_output.txt
"""

import math
import pathlib
import sys

import mpmath as mp
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "wavefunctions"))
import quadrature as qd  # noqa: E402

G = qd.EULER_GAMMA
L = mp.log


def F_eq38(a, b, d):          # line 607-608
    return 1 / ((a + b) * (b + d) * (d + a))


def F_r2(a, b, d):            # line 619
    return 1 / ((a + b) * (a - b)) * L((a + d) / (b + d))


def F_r1sq_r2(a, b, d):       # lines 621-624
    return 1 / (2 * b) * (mp.pi**2 / 6 + L((a + b) / (b + d)) ** 2 / 2
                          + mp.polylog(2, 1 - (a + d) / (a + b)) + mp.polylog(2, 1 - (a + d) / (b + d)))


def F_log_r(a, b, d):         # line 638-639
    return 1 / ((a - b) * (a + b)) * (L(a + d) / (a + d) - L(b + d) / (b + d))


def F_log_r2(a, b, d):        # line 640-641
    return 1 / (2 * (a - b) * (a + b)) * (L(b + d) ** 2 - L(a + d) ** 2)


def F_log_r1sq_r2(a, b, d):   # lines 642-646 (valid for a > b)
    return 1 / (2 * b) * (L((a - b) / (a + b)) / 2 * (L(a + d) ** 2 - L(b + d) ** 2)
                          + L(a + d) * (mp.polylog(2, (-b + d) / (a + d)) - mp.polylog(2, (b + d) / (a + d)))
                          + mp.polylog(3, (-b + d) / (a + d)) - mp.polylog(3, (b + d) / (a + d)))


CASES = [
    ("1/(r1 r2 r)", lambda r1, r2, r: 1 / (r1 * r2 * r), F_eq38, 607),
    ("1/(r1 r2 r²)", lambda r1, r2, r: 1 / (r1 * r2 * r**2), F_r2, 619),
    ("1/(r1² r2 r²)", lambda r1, r2, r: 1 / (r1**2 * r2 * r**2), F_r1sq_r2, 621),
    ("(ln r+γ)/(r1 r2 r)", lambda r1, r2, r: (np.log(r) + G) / (r1 * r2 * r), F_log_r, 638),
    ("(ln r+γ)/(r1 r2 r²)", lambda r1, r2, r: (np.log(r) + G) / (r1 * r2 * r**2), F_log_r2, 640),
    ("(ln r+γ)/(r1² r2 r²)", lambda r1, r2, r: (np.log(r) + G) / (r1**2 * r2 * r**2), F_log_r1sq_r2, 642),
]


_RULE = {}


def numeric(kernel, a, b, d, n=16):
    """The kernels here do not vanish at r → 0 (unlike a triplet density), so the outer grid is
    graded geometrically down to 1e-9 for this check."""
    if n not in _RULE:
        saved = qd.OUTER_BREAKS
        qd.OUTER_BREAKS = tuple(10.0**k for k in range(-9, -3)) + saved
        try:
            _RULE[n] = qd.triangle_rule(n, rmax=80.0)
        finally:
            qd.OUTER_BREAKS = saved
    r1, r2, r, w, *_ = _RULE[n]
    return float(np.sum(w * np.exp(-a * r1 - b * r2 - d * r) * kernel(r1, r2, r))) / (16 * math.pi**2)


def main():
    mp.mp.dps = 30
    print("PYP21 printed integral formulas versus direct quadrature (relative difference)")
    params = [(1.7, 0.9, 0.6), (0.9, 1.7, 0.6), (2.5, 0.5, 1.3)]
    worst = {}
    for name, kern, formula, line in CASES:
        for a, b, d in params:
            f = complex(formula(mp.mpf(a), mp.mpf(b), mp.mpf(d)))
            x = numeric(kern, a, b, d)
            rel = abs(f.real - x) / abs(x)
            worst[name] = max(worst.get(name, 0.0), rel)
            print(f"line {line:4d} {name:22s} α={a} β={b} δ={d}: formula {f.real:.12f}{'' if abs(f.imag) < 1e-25 else f' (imag {f.imag:.2e})'}  "
                  f"numeric {x:.12f}  rel {rel:.1e}")
    print()
    for name, rel in worst.items():
        print(f"{name:22s} worst relative difference {rel:.1e}")
    # A parameter-independent offset cannot come from an error in a formula that depends on the
    # parameters unless the error is a constant; it does come from the quadrature near the origin,
    # where the exponential is 1. Two tests: differences between parameter sets, and the n-dependence.
    print()
    p1, p2 = params[0], params[2]
    for name, kern, formula, line in CASES:
        fd = float(mp.re(formula(*map(mp.mpf, p1)) - formula(*map(mp.mpf, p2))))
        offs = []
        for n in (16, 22):
            nd = numeric(kern, *p1, n=n) - numeric(kern, *p2, n=n)
            offs.append(float(mp.re(formula(*map(mp.mpf, p1)))) - numeric(kern, *p1, n=n))
        print(f"line {line:4d} {name:22s} difference between parameter sets: formula − numeric = {fd - nd:+.1e}; "
              f"constant offset at n = 16, 22: {offs[0]:+.3e}, {offs[1]:+.3e}")
    # H5 run 2: the scaling test. r → r/λ shows exactly that, for a kernel of degree −k without a
    # logarithm, I(2p) = 2^(k−6) I(p); with the factor (ln r + γ), I(2p) = 2^(k−6) (I(p) − ln 2 · J(p)),
    # J the same kernel without the logarithm. The printed formulas obey this or not; a quadrature
    # error located at the origin (where the exponential is 1) does not scale and violates it.
    print()
    degree = {607: 3, 619: 4, 621: 5, 638: 3, 640: 4, 642: 5}
    partner = {638: 0, 640: 1, 642: 2}
    q = tuple(2 * x for x in p1)
    for name, kern, formula, line in CASES:
        k = degree[line]
        F = lambda pp, form=formula: float(mp.re(form(*map(mp.mpf, pp))))  # noqa: E731
        N = lambda pp, ker=kern: numeric(ker, *pp)  # noqa: E731
        if line in partner:
            _, pk, pf, _ = CASES[partner[line]]
            v_num = N(q) - 2.0 ** (k - 6) * (N(p1) - math.log(2) * numeric(pk, *p1))
            v_for = F(q) - 2.0 ** (k - 6) * (F(p1) - math.log(2) * float(mp.re(pf(*map(mp.mpf, p1)))))
        else:
            v_num = N(q) - 2.0 ** (k - 6) * N(p1)
            v_for = F(q) - 2.0 ** (k - 6) * F(p1)
        print(f"line {line:4d} {name:22s} scaling law at p = {p1} and 2p: violation by the quadrature "
              f"{v_num:+.3e}, by the printed formula {v_for:+.1e}")

if __name__ == "__main__":
    main()
