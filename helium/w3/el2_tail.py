#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L2), run 3: the part of the large-k tail that is known from one electron.
Every number is an **estimate**.

Idea (the "hydrogen-like tail" of R3's Bethe logarithm, helium/w2/ladder_reference.py, applied to E_L2). At large
photon energy the response comes from an electron close to the nucleus. YPP18's constants B_2 and C_2 are
multiples of <delta(r1) + delta(r2)>, so with
    rho = B_2(He) / B_2(He+, 1s) = <delta_1 + delta_2>_He / (Z^3/pi)
the difference k P_L2(He) - rho k P_L2(He+ 1s) has no 1/sqrt(k) and no ln k/k term. Write the remainders as
    w(k) = k P_L2 - A_2 - B_2/sqrt k - C_2 ln k/k - D_2/k        (helium; constants of run 2),
    w_H(k): the same for He+(1s) at Z = 2                        (run 1: hydrogen_el.kP and its exact constants),
    dw(k) = w(k) - rho w_H(k).
Then, for any K,
    E_L2 = (4/3 pi) [F(K) + rho T_H(K) + T_d(K)],     T_H(K) = int_K^oo w_H dk,   T_d(K) = int_K^oo dw dk,
with F(K) of el2_pl2.py. T_H is known to twelve digits: T_H(K) = F_H(oo) - F_H(K), F_H(oo) = (3 pi/4) E_L2(He+)
from run 1's rule H (hydrogen_el_Z2.json) and F_H(K) by Gauss-Legendre panels on run 1's response function.
T_d is what a basis must still supply. Whether dw is small is NOT assumed: trial D (NOTES.md section 11)
measures it. (It is not small: by rule E2a's fit its k^-3/2 coefficient is about 0.3 of the hydrogen-like one;
this line first said "about a quarter", a guess from the first trial rows.)

    python helium/w3/el2_tail.py            # prints rho, T_H(K) and a check against the stored tail expansion
"""
import json
import math
import pathlib
import sys
from functools import lru_cache

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogen_el as hyd  # noqa: E402

ZHE = 2
C2PREF = 4 / (3 * math.pi)
PANELS = [0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 1e4, 2e4, 5e4, 1e5]


@lru_cache(maxsize=None)
def hydrogen_constants():
    """A, B, C, D of P_L2 for He+(1s): run 1's exact constants at Z = 2, as floats."""
    return {k: float(v) for k, v in hyd.constants(ZHE)[2].items()}


@lru_cache(maxsize=None)
def _kp_h(k, prec=192):
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return float(hyd.kP(ZHE, flint.arb(k), 2).mid())
    finally:
        flint.ctx.prec = old


def w_hydrogen(k):
    """w_H(k) of the docstring. Loses digits to cancellation at very large k (below 1e-12 relative for k <= 1e5)."""
    c = hydrogen_constants()
    return _kp_h(float(k)) - (c["A"] + c["B"] / math.sqrt(k) + c["C"] * math.log(k) / k + c["D"] / k)


def el2_hydrogen():
    return json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L2"]["value"]


@lru_cache(maxsize=None)
def f_hydrogen(K, order=40):
    """F_H(K) = int_0^K k P_L2 dk - [A K + 2 B sqrt K + (C/2) ln^2 K + D ln K] for He+(1s)."""
    c = hydrogen_constants()
    x, w = np.polynomial.legendre.leggauss(order)
    edges = [e for e in PANELS if e < K] + [K]
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        total += sum(0.5 * (hi - lo) * wi * _kp_h(float(0.5 * (hi - lo) * xi + 0.5 * (hi + lo))) for xi, wi in zip(x, w))
    return total - (c["A"] * K + 2 * c["B"] * math.sqrt(K) + c["C"] / 2 * math.log(K) ** 2 + c["D"] * math.log(K))


def t_hydrogen(K, order=40):
    """T_H(K) = int_K^oo w_H dk."""
    return float(el2_hydrogen()) / C2PREF - f_hydrogen(float(K), order)


def rho(b2_helium):
    return b2_helium / hydrogen_constants()["B"]


def main():
    c = hydrogen_constants()
    print("He+(1s) constants of P_L2:", c)
    print("E_L2(He+ 1s), rule H:", el2_hydrogen())
    # the first two terms of the tail (run 1, hydrogen_tail_forms.py): w_H = c3 k^-3/2 + 512 ln(k/4)/k^2 + d0/k^2 + ...
    c3 = ZHE**7 * math.sqrt(2) * (math.pi**2 / 6 - 1)
    for K in (100.0, 1000.0, 1e4):
        t40, t32 = t_hydrogen(K, 40), t_hydrogen(K, 32)
        print(f"K = {K:g}: T_H = {t40:.10f} (order 32: {t32:.10f}); 2 c3/sqrt K = {2 * c3 / math.sqrt(K):.6f}; "
              f"sqrt(K) T_H / 2 = {math.sqrt(K) * t40 / 2:.4f} (tends to c3 = {c3:.4f})")


if __name__ == "__main__":
    main()
