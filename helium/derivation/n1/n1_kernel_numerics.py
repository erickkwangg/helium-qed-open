#!/usr/bin/env python3
"""N1, part 2 (estimates): the derived potential as a function, by imaginary-frequency quadrature,
against RV2's real-frequency numbers for the printed potential and RV1's model.

Exploratory (DEVIATIONS.md D-007).  Lead task N1.

From n1_kernel_derivation.py (exact), for a hydrogenic 1s core (Z = 1 scaling; s = Z^2 alpha R):
    U(s) = -s^-5 Int_0^oo dxi rho(xi) xi^-2 b(xi s),     E = alpha^5 (Z^4/(pi R)) U(s) hartree,
    total:  rho = alpha_1(i xi),  b = e^(-2u)(u^4 + 2u^3 + 5u^2 + 6u + 3) - 3
    T+SS:   rho = alpha_1(i xi),  b = R^6 Tr G_T^2 / 2
    CT:     rho = alpha_1(i xi),  b = R^6 Tr G_T G_L
    SS:     U_SS = -1/(2 s^2) exactly;  T (RV1's mechanism) = (T+SS) - SS.
Everything beyond the alpha^6 term is written as in RV1 and RV2, U = (power terms) + (4/(3 pi)) T(s), with the
power terms of each class from part 1 (section H).
alpha_1(i xi), the dipole polarizability of H(1s) at imaginary frequency, comes from N3's closed-form velocity
response J(zeta) (helium/derivation/n3/n3_kernel.py; Lerch-function form, checked there against the Bethe
logarithm to 4e-16): Re J(i xi) = (3/2)(1 - xi^2 alpha_1(i xi)).  This is a different code path from RV2's
(real frequency, oscillator strengths, oscillatory I(x)), so agreement tests the numerics of both.

Run:  python3 helium/derivation/n1/n1_kernel_numerics.py     (a few minutes)
"""
import json
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "derivation", "n3"))
from n3_kernel import J  # noqa: E402

OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line)


mp.mp.dps = 40
u = sp.symbols("u", positive=True)
P4 = u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3
b_tot = sp.exp(-2 * u) * P4 - 3
b_CT = 2 * (u**2 + 3 * u - 3 * sp.exp(u) + 3) * sp.exp(-u)
b_TT = sp.simplify(b_tot - b_CT)
# subtract each class's u^2 term inside the integral (its alpha^4 part, done exactly: Int alpha_1 = pi):
#   CT and total have b = -u^2 + ...; T+SS starts at u^4.
B = {}
for name, b in (("total", b_tot), ("CT", b_CT), ("TT", b_TT)):
    c2 = sp.series(b, u, 0, 3).removeO().coeff(u, 2)
    bsub = sp.expand(b - c2 * u**2)
    ser = sp.series(bsub, u, 0, 30).removeO()
    B[name] = (sp.lambdify(u, bsub, "mpmath"), sp.lambdify(u, ser, "mpmath"), c2)


def bval(name, x):
    f_full, f_ser, _ = B[name]
    return f_ser(x) if x < mp.mpf("0.2") else f_full(x)


S_M4 = None


def alpha1(x):
    """alpha_1(i x) for H(1s), Z = 1, hartree units."""
    if x < mp.mpf("1e-6"):
        return mp.mpf(9) / 2 - S_M4 * x**2
    return (1 - mp.mpf(2) / 3 * mp.re(J(mp.mpc(0, x)))) / x**2


def U_sub(name, s):
    """U(s) minus the class's alpha^4 term:  -s^-5 Int alpha_1 xi^-2 [b - c2 u^2](xi s) dxi."""
    pts = sorted(set([mp.mpf(0), mp.mpf("0.25"), mp.mpf(1), mp.mpf(4), mp.mpf(16)]
                     + [mp.mpf(k) / s for k in ("0.05", "0.3", "1", "3", "10", "40")]))
    f = lambda x: alpha1(x) / x**2 * bval(name, x * s)
    return -mp.quad(f, pts + [mp.inf]) / s**5


def main():
    global S_M4
    say("N1 part 2: the derived potential, numerically (mpmath", mp.__version__, ", dps", mp.mp.dps, ")")
    say("=" * 100)
    # checks of alpha_1 from J: static limit 9/2, TRK tail 1/xi^2, and S(-4) from the slope
    a_small = (1 - mp.mpf(2) / 3 * mp.re(J(mp.mpc(0, mp.mpf("1e-5"))))) / mp.mpf("1e-10")
    a_big = alpha1(mp.mpf(10)**6) * mp.mpf(10)**12
    x1 = mp.mpf("1e-3")
    S_M4 = (mp.mpf(9) / 2 - alpha1(x1)) / x1**2
    say(f"alpha_1(i 1e-5) = {mp.nstr(a_small, 20)} (static: 9/2);  xi^2 alpha_1 at xi = 1e6: {mp.nstr(a_big, 15)} (TRK: 1)")
    say(f"S(-4) from the slope at xi = 1e-3: {mp.nstr(S_M4, 12)} (exact for H 1s: 319/12 = {mp.nstr(mp.mpf(319)/12, 12)})")
    assert abs(a_small - mp.mpf(9) / 2) < 1e-8 and abs(a_big - 1) < 1e-5 and abs(S_M4 - mp.mpf(319) / 12) < 1e-3
    S_M4 = mp.mpf(319) / 12
    # pi = Int_0^oo alpha_1 dxi (= (pi/2) S(-1)), used for the exact u^2 subtraction
    I0 = mp.quad(alpha1, [0, 0.25, 1, 4, 16, mp.inf])
    say(f"Int alpha_1 dxi = {mp.nstr(I0, 20)} (exact: pi)")
    assert abs(I0 - mp.pi) < 1e-25

    rv2 = json.load(open(os.path.join(ROOT, "reviews", "RV2", "rv2_complete_potential.json")))
    cols = rv2["T_table_columns"]
    say()
    say("T(s) beyond the alpha^6 term, this code (imaginary frequency) against RV2 (real frequency):")
    say(f"{'s':>7} | {'T_total (N1)':>16} {'RV2 T_complete':>16} {'rel diff':>9} | {'T_RV1mech (N1)':>16} {'RV2 T_model':>14} {'rel diff':>9} | {'T_CT (N1)':>13}")
    rows = {}
    worst = 0
    for skey in rv2["T_table"]:
        s = mp.mpf(skey)
        U_tot = U_sub("total", s) + mp.pi / s**3      # add back the alpha^4 term, exactly
        U_TT = U_sub("TT", s)                          # T+SS has no u^2 term
        U_CT = U_sub("CT", s) + mp.pi / s**3
        T_tot = 3 * mp.pi / 4 * (U_tot - mp.pi / s**3 + mp.mpf(7) / 6 / s**2 - mp.pi / 3 / s)
        T_T = 3 * mp.pi / 4 * (U_TT + 1 / (2 * s**2) - mp.pi / 4 / s)            # T = (T+SS) - SS
        T_CT = 3 * mp.pi / 4 * (U_CT - mp.pi / s**3 + mp.mpf(2) / 3 / s**2 - mp.pi / 12 / s)
        T_SS = 3 * mp.pi / 4 * (-1 / (2 * s**2) + 1 / (2 * s**2))                  # exactly 0 beyond its power term
        assert abs(T_T + T_CT + T_SS - T_tot) < mp.mpf(10)**-15
        ref = dict(zip(cols, rv2["T_table"][skey]))
        d_tot = abs(T_tot / ref["T_complete"] - 1)
        d_T = abs(T_T / ref["T_model"] - 1)
        worst = max(worst, d_tot, d_T)
        rows[skey] = {"T_total": mp.nstr(T_tot, 15), "T_RV1_mechanism": mp.nstr(T_T, 15), "T_CT": mp.nstr(T_CT, 15),
                      "RV2_T_complete": ref["T_complete"], "RV2_T_model": ref["T_model"]}
        say(f"{skey:>7} | {mp.nstr(T_tot, 12):>16} {ref['T_complete']:>16.10f} {mp.nstr(d_tot, 2):>9} | "
            f"{mp.nstr(T_T, 12):>16} {ref['T_model']:>14.8f} {mp.nstr(d_T, 2):>9} | {mp.nstr(T_CT, 10):>13}")
    say(f"largest relative difference from RV2: {mp.nstr(worst, 3)}; it grows with s (RV2's real-frequency quadrature;")
    say("  RV2's own two routes agree to 2e-7, RV1's to 4e-7).  Against N3's blind code (results.json, 20 digits):")
    assert worst < 2e-6
    n3 = json.load(open(os.path.join(ROOT, "helium", "derivation", "n3", "results.json")))
    n3pts = {k: mp.mpf(v["T_ex_20digits"]) for k, v in n3["T_ex_at_points"].items()}
    n3pts.update({"0.01": mp.mpf(n3["small_s"]["table"]["1e-2"]["T_ex"]), "0.001": mp.mpf(n3["small_s"]["table"]["1e-3"]["T_ex"])})
    worst3 = 0
    for skey, ref in sorted(n3pts.items(), key=lambda kv: float(kv[0])):
        s = mp.mpf(skey)
        T_T = rows[skey]["T_RV1_mechanism"] if skey in rows else None
        T_T = mp.mpf(T_T) if T_T is not None else 3 * mp.pi / 4 * (U_sub("TT", s) + 1 / (2 * s**2) - mp.pi / 4 / s)
        d3 = abs(T_T / ref - 1)
        worst3 = max(worst3, d3)
        say(f"    s = {skey:>6}: T_RV1mech (N1) {mp.nstr(T_T, 15):>20}   N3 T_ex {mp.nstr(ref, 15):>20}   rel diff {mp.nstr(d3, 2)}")
    say(f"  largest relative difference from N3: {mp.nstr(worst3, 3)}")
    assert worst3 < 1e-10
    say()
    say("Reading: the total is the printed (Au-Feinberg-Sucher) potential and the T column is RV1's model, each from")
    say("one formula derived in part 1; the Coulomb-transverse exchange CT is the difference, 11-23% of the total")
    say("beyond alpha^6 and of the same sign at every s.  SS contributes nothing beyond its own 1/R^3 term.")
    json.dump({"T_table": rows, "worst_rel_diff_vs_RV2": mp.nstr(worst, 5), "worst_rel_diff_vs_N3": mp.nstr(worst3, 5)}, open(os.path.join(HERE, "n1_kernel_numerics.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_kernel_numerics_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
