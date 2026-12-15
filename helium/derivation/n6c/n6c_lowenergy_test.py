#!/usr/bin/env python3
"""Task N6c, step 3 (part): the exact test of the low-excitation correction on a solvable case (checker's own code).

Written after this run had read N6's task notes and the claim texts (see NOTES.md section 8): an independent code
path, not blind. The two-electron D3 for 2^3S and 2^3P is NOT computed here (open for the next run).

Test case: a hydrogenic 2s "core" (Z = 1) against the contact-weighted 1s model. Per excitation the remainder
beyond alpha^7 starts with -(2/3) alpha f w^3 (n6c_kernel.py: J_rem -> -2 pi/3), so at leading order the model
error is set by sum f w^3. For one electron sum f w^3 = (2/3) <|grad V|^2> = (2/3) Z^2 <r^-4>, divergent for s states;
the contact-weighted difference
    D3(2s vs 1s) = sum_2s f w^3 - (|psi_2s(0)|^2 / |psi_1s(0)|^2) sum_1s f w^3
is finite. Closed form (SymPy): (2/3) * 4 pi int [|psi_2s|^2 - (1/8)|psi_1s|^2] r^-2 dr.
Check: the same difference from the two exact spectra, summed per unit excitation energy w so that the divergent
tails cancel point by point (mpmath, 40 digits; the tails are equal at leading order because both are fixed by the
contact density).
Spectra (Z = 1; own closed forms, checked by direct integration and by sum rules):
  1s -> np: f_n = 2^8 n^5 (n-1)^(2n-4) / (3 (n+1)^(2n+4)) (as n6c_fold.py), continuum by the n -> i/k rule;
  2s -> np (n >= 3): |<np|r|2s>|^2 = 2^17 n^7 (n^2-1)(n-2)^(2n-6)/(n+2)^(2n+6), f = (2/3) w |<np|r|2s>|^2,
            w = 1/8 - 1/(2 n^2), so n^3 f_n = (2^15/3) n^8 (n^2-1) ((n-2)/(n+2))^(2n) / (n^2-4)^5; continuum: n = i/k with
            ((n-2)/(n+2))^(2n) -> e^(-4 arctan(2k)/k) / (1 - e^(-2 pi/k)), w = 1/8 + k^2/2.
  The 2s -> 2p term has w = 0 and does not enter any sum with a positive power of w.
Usage: python3 helium/derivation/n6c/n6c_lowenergy_test.py   (about 1 min)
Outputs: n6c_lowenergy_test_output.txt, n6c_lowenergy_test.json. Exploratory (D-010).
"""

import json
import pathlib

import mpmath as mp
import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


RES = {}
r = sp.symbols("r", positive=True)
n = sp.symbols("n", positive=True, integer=True)

say("A. Exact parts (SymPy)")
R2 = 2**17 * n**7 * (n**2 - 1) * (n - 2) ** (2 * n - 6) / (n + 2) ** (2 * n + 6)
for nv in range(3, 9):
    I = sp.integrate(R_nl(nv, 1, r, 1) * R_nl(2, 0, r, 1) * r**3, (r, 0, sp.oo))
    assert sp.simplify(I**2 - R2.subs(n, nv)) == 0, nv
say("  |<np|r|2s>|^2 = 2^17 n^7 (n^2-1)(n-2)^(2n-6)/(n+2)^(2n+6): exact for n = 3..8")
I2p = sp.integrate(R_nl(2, 1, r, 1) * R_nl(2, 0, r, 1) * r**3, (r, 0, sp.oo))
r2_2s = sp.integrate(R_nl(2, 0, r, 1) ** 2 * r**4, (r, 0, sp.oo))
say(f"  |<2p|r|2s>|^2 = {sp.simplify(I2p**2)}, <2s|r^2|2s> = {r2_2s}: so S(-1) over n >= 3 and the continuum ="
    f" (2/3)({r2_2s} - {sp.simplify(I2p**2)}) = {sp.Rational(2, 3) * (r2_2s - I2p**2)}")
S_exact = {0: sp.Integer(1), -1: sp.Rational(2, 3) * (r2_2s - I2p**2), 1: sp.Rational(1, 6), 2: sp.Rational(1, 6)}
say("  other sum rules for 2s: S(0) = 1 (TRK), S(1) = (2/3)<p^2> = 1/6, S(2) = (4 pi/3)|psi(0)|^2 = 1/6")
D3 = sp.Rational(1, 3) * sp.integrate(sp.expand(((1 - r / 2) ** 2 * sp.exp(-r) - sp.exp(-2 * r)) / r**2), (r, 0, sp.oo))
D3 = sp.simplify(D3)
say(f"  D3(2s vs 1s) = (1/3) int [(1 - r/2)^2 e^-r - e^-2r] r^-2 dr = {D3} = {sp.N(D3, 16)}")
assert sp.simplify(D3 - sp.Rational(1, 3) * (sp.Rational(5, 4) - 2 * sp.log(2))) == 0
RES["D3_exact"] = str(D3)

say("B. The two exact spectra (mpmath, 40 digits)")
mp.mp.dps = 40


def f1(nv):
    nv = mp.mpf(nv)
    return mp.mpf(2) ** 8 * nv**5 * (nv - 1) ** (2 * nv - 4) / (3 * (nv + 1) ** (2 * nv + 4))


def w1(nv):
    return (1 - mp.mpf(1) / nv**2) / 2


def f2(nv):
    nv = mp.mpf(nv)
    return mp.mpf(2) / 3 * w2(nv) * mp.mpf(2) ** 17 * nv**7 * (nv * nv - 1) * (nv - 2) ** (2 * nv - 6) / (nv + 2) ** (2 * nv + 6)


def w2(nv):
    return mp.mpf(1) / 8 - mp.mpf(1) / (2 * nv**2)


def dfdw1(w):   # 1s continuum per unit w, w > 1/2
    k = mp.sqrt(2 * w - 1)
    return mp.mpf(256) / 3 * mp.e ** (-4 * mp.atan(k) / k) / ((1 - mp.e ** (-2 * mp.pi / k)) * (1 + k * k) ** 4)


def dfdw2(w):   # 2s continuum per unit w, w > 1/8
    k = mp.sqrt(2 * w - mp.mpf(1) / 4)
    return (mp.mpf(2) ** 15 / 3 * (1 + k * k) * mp.e ** (-4 * mp.atan(2 * k) / k)
            / ((1 - mp.e ** (-2 * mp.pi / k)) * (1 + 4 * k * k) ** 5))


NMAX = 4000


def disc_sum(fn, wn, nmin, p):
    """sum_{n >= nmin} f_n w_n^p: explicit to NMAX, then the n^-3 tail of f_n with w_n -> its limit."""
    tot = mp.fsum(fn(k) * wn(k) ** p for k in range(nmin, NMAX + 1))
    # tail: f_n ~ C/n^3 (1 + a/n^2 ...); estimate C from the last term and sum C/n^3 w^p by Euler-Maclaurin
    C = fn(NMAX) * mp.mpf(NMAX) ** 3
    winf = wn(mp.mpf(10) ** 30)   # the series limit of w_n
    tail = C * winf**p * (1 / (2 * mp.mpf(NMAX) ** 2) - 1 / (2 * mp.mpf(NMAX) ** 3))
    return tot + tail


def cont_int(dfdw, w0, p, w_lo=None):
    """int_{w_lo}^oo dfdw(w) w^p dw in y = ln(w - w0)."""
    lo = mp.log(w_lo - w0) if w_lo is not None else -mp.mpf(60)
    edges = [lo] + [mp.mpf(e) for e in (-20, -8, -3, -1, 0, 1, 3, 6, 10, 20, 35, 60, 90) if e > lo]
    return mp.quad(lambda y: dfdw(w0 + mp.e ** y) * (w0 + mp.e ** y) ** p * mp.e ** y, edges)


say("  sum rules of the 2s spectrum (n >= 3 and continuum):")
for p_, ex in S_exact.items():
    val = disc_sum(f2, w2, 3, p_) + cont_int(dfdw2, mp.mpf(1) / 8, p_)
    say(f"    S({p_:+d}) = {mp.nstr(val, 16)}   exact {ex}   diff {mp.nstr(val - mp.mpf(sp.N(ex, 40)), 3)}")
    assert abs(val - mp.mpf(sp.N(ex, 40))) < mp.mpf("1e-9")
say("  sum rules of the 1s spectrum: S(0) = 1, S(2) = 4/3:")
for p_, ex in ((0, mp.mpf(1)), (2, mp.mpf(4) / 3)):
    val = disc_sum(f1, w1, 2, p_) + cont_int(dfdw1, mp.mpf(1) / 2, p_)
    say(f"    S({p_:+d}) = {mp.nstr(val, 16)}   exact {mp.nstr(ex, 16)}   diff {mp.nstr(val - ex, 3)}")
    assert abs(val - ex) < mp.mpf("1e-9")

say("C. D3(2s vs 1s) from the spectra, the divergent tails cancelled per unit w")
d2 = disc_sum(f2, w2, 3, 3)
d1 = disc_sum(f1, w1, 2, 3)
c2_low = mp.quad(lambda y: dfdw2(mp.mpf(1) / 8 + mp.e ** y) * (mp.mpf(1) / 8 + mp.e ** y) ** 3 * mp.e ** y,
                 [-60, -20, -8, -3, mp.log(mp.mpf(3) / 8)])     # w from 1/8 to 1/2 (2s only)


def diff_density(y):
    w = mp.mpf(1) / 2 + mp.e ** y
    return (dfdw2(w) - dfdw1(w) / 8) * w**3 * mp.e ** y


c_hi = mp.quad(diff_density, [-60, -20, -8, -3, -1, 0, 1, 3, 6, 10, 20, 35, 60, 90])
D3_num = d2 - d1 / 8 + c2_low + c_hi
D3_ex = mp.mpf(sp.N(D3, 40))
say(f"  discrete: 2s {mp.nstr(d2, 15)}, (1/8) x 1s {mp.nstr(d1 / 8, 15)}; 2s continuum below w = 1/2: {mp.nstr(c2_low, 15)};"
    f" continuum difference above: {mp.nstr(c_hi, 15)}")
say(f"  D3 from the spectra {mp.nstr(D3_num, 16)}; closed form {mp.nstr(D3_ex, 16)}; diff {mp.nstr(D3_num - D3_ex, 3)}")
assert abs(D3_num - D3_ex) < mp.mpf("1e-9")
RES["D3_spectra"] = float(D3_num)
RES["D3_diff"] = float(D3_num - D3_ex)
RES["parts"] = {"disc_2s": float(d2), "disc_1s_over_8": float(d1 / 8), "cont_2s_below_half": float(c2_low),
                "cont_difference_above_half": float(c_hi)}
(HERE / "n6c_lowenergy_test.json").write_text(json.dumps(RES, indent=1))
(HERE / "n6c_lowenergy_test_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_lowenergy_test.json and n6c_lowenergy_test_output.txt")
