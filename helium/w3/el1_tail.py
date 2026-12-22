#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L1), run 10: the part of the large-k tail of E_L1 that is known from one electron.
Every number is an **estimate**. This is el3_tail.py for the first part (the idea and its limits: el2_tail.py).
No helium number is used or formed here.

With YPP18's large-k constants A_1, B_1, C_1, D_1 (B_1 and C_1 multiples of <delta(r1) + delta(r2)>),
    rho = B_1(He)/B_1(He+, 1s) = <delta_1 + delta_2>_He / (Z^3/pi),
    w(k) = k P_L1 - A_1 - B_1/sqrt k - C_1 ln k/k - D_1/k   (helium),      w_H(k): the same for He+(1s) at Z = 2,
    E_L1 = (2/3 pi) [F(K) + rho T_H(K) + T_d(K)],   F(K) = int_0^K k P_L1 dk - [A_1 K + 2 B_1 sqrt K + (C_1/2) ln^2 K + D_1 ln K],
    T_H(K) = int_K^oo w_H dk = (3 pi/2) E_L1(He+) - F_H(K),         T_d(K) = int_K^oo (w - rho w_H) dk.
T_H comes from run 1's response function (hydrogen_el.kP, ball arithmetic) and run 1's E_L1(He+ 1s) (rule H,
hydrogen_el_Z2.json). T_d is what the bases must supply.

    python helium/w3/el1_tail.py            # prints the constants, T_H(K) and the quadrature step of F_H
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
PREF = 2 / (3 * math.pi)
PANELS = [0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 1e4, 2e4, 5e4, 1e5]


@lru_cache(maxsize=None)
def hydrogen_constants():
    """A, B, C, D of k P_L1 for He+(1s): run 1's exact constants at Z = 2, as floats (-32, 32 sqrt 2, 64, D)."""
    return {k: float(v) for k, v in hyd.constants(ZHE)[1].items()}


@lru_cache(maxsize=None)
def kp_h(k, prec=192):
    """k P_L1 of He+(1s) at k (a.u.), from run 1's Sturmian sums."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        return float(hyd.kP(ZHE, flint.arb(k), 1).mid())
    finally:
        flint.ctx.prec = old


def w_hydrogen(k):
    c = hydrogen_constants()
    return kp_h(float(k)) - (c["A"] + c["B"] / math.sqrt(k) + c["C"] * math.log(k) / k + c["D"] / k)


def el1_hydrogen():
    return float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L1"]["value"])


@lru_cache(maxsize=None)
def f_hydrogen(K, order=24):
    """F_H(K) = int_0^K k P_L1 dk - [A K + 2 B sqrt K + (C/2) ln^2 K + D ln K] for He+(1s)."""
    c = hydrogen_constants()
    x, w = np.polynomial.legendre.leggauss(order)
    edges = [e for e in PANELS if e < K] + [K]
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        total += sum(0.5 * (hi - lo) * wi * kp_h(float(0.5 * (hi - lo) * xi + 0.5 * (hi + lo))) for xi, wi in zip(x, w))
    return total - (c["A"] * K + 2 * c["B"] * math.sqrt(K) + c["C"] / 2 * math.log(K) ** 2 + c["D"] * math.log(K))


def t_hydrogen(K, order=24):
    """T_H(K) = int_K^oo w_H dk."""
    return el1_hydrogen() / PREF - f_hydrogen(float(K), order)


def rho(b1_helium):
    return b1_helium / hydrogen_constants()["B"]


def main():
    c = hydrogen_constants()
    print("He+(1s) constants of k P_L1:", c)
    print("E_L1(He+ 1s), rule H:", el1_hydrogen())
    for K in (100.0, 1000.0):
        t24, t16 = t_hydrogen(K, 24), t_hydrogen(K, 16)
        print(f"K = {K:g}: T_H = {t24:.10f} (order 16: {t16:.10f}); K^1.5 w_H(K) = {K**1.5 * w_hydrogen(K):.4f}")


if __name__ == "__main__":
    main()
