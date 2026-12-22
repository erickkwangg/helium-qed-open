#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L3), run 6: the part of the large-k tail of E_L3 that is known from one electron.
Every number is an **estimate**. This is el2_tail.py for the third part; the idea and its limits are written there.

With kPt(k) = k P_L3 - G_3 k^2 - F_3 k (el3_pl3.py), which tends to A_3, and YPP18's B_3, C_3 multiples of
<delta(r1) + delta(r2)>,
    rho = B_3(He)/B_3(He+, 1s) = <delta_1 + delta_2>_He / (Z^3/pi),
    w(k) = kPt - A_3 - B_3/sqrt k - C_3 ln k/k - D_3/k   (helium),      w_H(k): the same for He+(1s) at Z = 2,
    E_L3 = (2/3 pi) [F(K) + rho T_H(K) + T_d(K)],   F(K) = int_0^K kPt dk - [A_3 K + 2 B_3 sqrt K + (C_3/2) ln^2 K + D_3 ln K],
    T_H(K) = int_K^oo w_H dk = (3 pi/2) E_L3(He+) - F_H(K),         T_d(K) = int_K^oo (w - rho w_H) dk.
T_H comes from run 1's response function (hydrogen_el.kP, ball arithmetic, so the subtraction of F k costs no
digits) and run 1's E_L3(He+ 1s) (rule H, hydrogen_el_Z2.json). T_d is what the bases must supply; that
w - rho w_H is small is NOT assumed (for E_L2 it was not).

    python helium/w3/el3_tail.py            # prints rho's denominator, T_H(K) and a check of the leading tail term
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
C3PREF = 2 / (3 * math.pi)
PANELS = [0, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 1e4, 2e4, 5e4, 1e5]


@lru_cache(maxsize=None)
def hydrogen_constants():
    """G, F, A, B, C, D of P_L3 for He+(1s): run 1's exact constants at Z = 2, as floats (G = 0, F = Z^2/2)."""
    return {k: float(v) for k, v in hyd.constants(ZHE)[3].items()}


@lru_cache(maxsize=None)
def _kpt_h(k, prec=192):
    """kPt of He+(1s): k P_L3 - G k^2 - F k, subtracted in ball arithmetic."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        c = hyd.constants(ZHE)[3]
        ka = flint.arb(k)
        g, f = (flint.arb(int(c[n].p)) / int(c[n].q) for n in ("G", "F"))
        return float((hyd.kP(ZHE, ka, 3) - g * ka * ka - f * ka).mid())
    finally:
        flint.ctx.prec = old


def w_hydrogen(k):
    c = hydrogen_constants()
    return _kpt_h(float(k)) - (c["A"] + c["B"] / math.sqrt(k) + c["C"] * math.log(k) / k + c["D"] / k)


def el3_hydrogen():
    return json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L3"]["value"]


@lru_cache(maxsize=None)
def f_hydrogen(K, order=40):
    """F_H(K) = int_0^K kPt_H dk - [A K + 2 B sqrt K + (C/2) ln^2 K + D ln K] for He+(1s)."""
    c = hydrogen_constants()
    x, w = np.polynomial.legendre.leggauss(order)
    edges = [e for e in PANELS if e < K] + [K]
    total = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        total += sum(0.5 * (hi - lo) * wi * _kpt_h(float(0.5 * (hi - lo) * xi + 0.5 * (hi + lo))) for xi, wi in zip(x, w))
    return total - (c["A"] * K + 2 * c["B"] * math.sqrt(K) + c["C"] / 2 * math.log(K) ** 2 + c["D"] * math.log(K))


def t_hydrogen(K, order=40):
    """T_H(K) = int_K^oo w_H dk."""
    return float(el3_hydrogen()) / C3PREF - f_hydrogen(float(K), order)


def rho(b3_helium):
    return b3_helium / hydrogen_constants()["B"]


def main():
    c = hydrogen_constants()
    print("He+(1s) constants of P_L3:", c)
    print("E_L3(He+ 1s), rule H:", el3_hydrogen())
    for K in (100.0, 1000.0, 1e4):
        t40, t32 = t_hydrogen(K, 40), t_hydrogen(K, 32)
        print(f"K = {K:g}: T_H = {t40:.10f} (order 32: {t32:.10f}); sqrt(K) T_H / 2 = {math.sqrt(K) * t40 / 2:.4f}; "
              f"K^1.5 w_H(K) = {K**1.5 * w_hydrogen(K):.4f}")


if __name__ == "__main__":
    main()
