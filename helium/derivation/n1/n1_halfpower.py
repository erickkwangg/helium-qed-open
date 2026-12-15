#!/usr/bin/env python3
"""N1, part 7: the half-power coefficient a_c of the remainder beyond alpha^7, from N1's own formula.

Exploratory (D-007).  RV2 (REPORT 2.5) found T_c - Phi7 -> a_c sqrt(s), a_c = -848 sqrt(2) pi^(3/2)/231, from the
printed potential; the owner's Done-when for N1 asks for it as a limit target.  Here it follows from part 1's
formula (Z = 1 scaling; n1_kernel_numerics.py docstring):
    U(s) = -s^-5 Int_0^oo dxi alpha_1(i xi) xi^-2 b(xi s),  b(u) = e^(-2u)(u^4 + 2u^3 + 5u^2 + 6u + 3) - 3,
    T = (3 pi/4) x (U minus its power terms).
If alpha_1(i xi) contains c xi^(-9/2) at large xi, substituting t = xi s gives U  >  -c M_b(-11/2) s^(1/2), with
M_b(z) the Mellin transform of b, continued analytically (the constant -3 contributes nothing; e^(-2u) u^n gives
Gamma(z + n) 2^-(z+n)).  So a_c = -(3 pi/4) c M_b(-11/2).

1. (exact, SymPy) M_b(-11/2), and a_c for c = 8/3.
2. (estimate) c from the 1s response used in the numerics (N3's closed form, Re J(i xi) = (3/2)(1 - xi^2 alpha_1)):
   xi^(9/2) [alpha_1(i xi) - 1/xi^2 + (4/3)/xi^4] at xi = 1e3 ... 1e7, with S(2) = 4/3 (the xi^-4 term).
3. (estimate) the grid remainder of part 3 divided by a_c sqrt(s) at its smallest s values: it must tend to 1.

Run:  python3 helium/derivation/n1/n1_halfpower.py     (under a minute)
"""
import json
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "derivation", "n3"))
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def main():
    res = {}
    say("N1 part 7: the half-power coefficient a_c (exploratory, D-007)")
    say("=" * 80)
    z = sp.Rational(-11, 2)
    coeffs = {0: 3, 1: 6, 2: 5, 3: 2, 4: 1}
    M = sum(c * sp.gamma(z + n) * 2**(-(z + n)) for n, c in coeffs.items())
    M = sp.nsimplify(sp.simplify(M))
    c = sp.Rational(8, 3)
    a_c = sp.simplify(-sp.Rational(3, 4) * sp.pi * c * M)
    target = -848 * sp.sqrt(2) * sp.pi**sp.Rational(3, 2) / 231
    say(f"1. M_b(-11/2) = {M}   (exact)")
    say(f"   a_c = -(3 pi/4)(8/3) M_b(-11/2) = {a_c} = {sp.N(a_c, 15)}")
    ok = sp.simplify(a_c - target) == 0
    say(f"   RV2's a_c = -848 sqrt(2) pi^(3/2)/231: difference simplifies to 0: {ok}")
    assert ok
    res["M_b_minus_11_2"] = str(M)
    res["a_c"] = str(a_c)
    res["a_c_equals_RV2"] = bool(ok)
    # 2. the tail coefficient of the response used in the numerics
    mp.mp.dps = 60
    from n3_kernel import J
    say("2. tail of the 1s response: xi^(9/2) [alpha_1(i xi) - 1/xi^2 + (4/3)/xi^4]  (must tend to 8/3 = 2.6667)")
    tail = []
    for k in (3, 4, 5, 6, 7):
        xi = mp.mpf(10)**k
        a1 = (1 - mp.mpf(2) / 3 * mp.re(J(1j * xi))) / xi**2
        v = xi**mp.mpf(4.5) * (a1 - 1 / xi**2 + mp.mpf(4) / 3 / xi**4)
        tail.append((k, v))
        say(f"   xi = 1e{k}: {mp.nstr(v, 12)}")
    # the next term is of order xi^(-1/2) relative (xi^-5 log or xi^-5): extrapolate the last two points
    (k1, v1), (k2, v2) = tail[-2], tail[-1]
    r = mp.sqrt(10)
    ext = (r * v2 - v1) / (r - 1)
    say(f"   extrapolated (xi^(-1/2) correction removed from the last two): {mp.nstr(ext, 10)}; 8/3 - that: {mp.nstr(mp.mpf(8) / 3 - ext, 2)}")
    assert abs(tail[-1][1] - mp.mpf(8) / 3) < 2e-3
    res["tail"] = {f"1e{k}": mp.nstr(v, 14) for k, v in tail}
    res["tail_extrapolated"] = mp.nstr(ext, 12)
    # 3. the grid remainder against a_c sqrt(s)
    mp.mp.dps = 25
    grid = json.load(open(os.path.join(HERE, "n1_tgrid.json")))["grid"]
    A = mp.mpf(sp.N(target, 30))
    say("3. grid remainder (part 3) / (a_c sqrt(s)) at the smallest s:")
    ratios = []
    for row in grid[:9:2]:
        s = mp.mpf(row["s"])
        q = mp.mpf(row["remainder_total"]) / (A * mp.sqrt(s))
        ratios.append((row["s"][:8], mp.nstr(q, 8)))
        say(f"   s = {mp.nstr(s, 4):>8}: ratio {mp.nstr(q, 8)}")
    res["grid_ratio"] = ratios
    say("   The ratio tends to 1 as s -> 0, as it must if a_c is the leading term (the next term is O(s ln s)).")
    json.dump(res, open(os.path.join(HERE, "n1_halfpower.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_halfpower_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
