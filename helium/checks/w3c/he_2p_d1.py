"""W3c (blind checker), run 76: appendix A's printed D1 of P_L1 for helium 2³P, its first-order averages and its p delta p
term on the shared states (NOTES.md section 91). Blind to the lead (section 0). Every helium number here is an estimate
(double-precision finite-part quadrature on finite bases; the p delta p term and d0, d1, dp exact on each basis); nothing
is proved. No integral over k, no value of D1 or E_L1 (the second-order term and E4 = <H_A> on Phi are not here), no QED
number.

The formula is he_d1.py's transcription (YPP18 = arXiv:1808.00806v3, source lines 735 to 766) with the e-e coupling lam
of he_d1_product.parts_lam (lam = 1 is he_d1.d1_parts exactly; tests/test_w3c_d1_product.py). Every operator in its
first-order terms is a scalar, so for a P state each average is the component average, sum_m <Phi^m|O|Phi^m> over
sum_m <Phi^m|Phi^m> (he_2p_d2.py's reading for D_2), and since sum_m |Phi^m|^2 is symmetric under exchange the (1 <-> 2)
terms double, as he_d1 writes them. For Phi^m = r1^m V1 + r2^m V2 (he_2p_dj.state_functions' V):
    the multiplicative averages <r1^a r2^b r^c>, by he_own_d.fp_integral (closed angular average, Gauss-Legendre in
        (r1, r2), finite part at r1, r2 > eps), as he_2p_d2.x1_parts; <r1^-3>_reg, <|grad1 Phi|^2 r1^-2> and
        <|grad2 Phi|^2 r1^-2> are he_2p_d2.x1_parts' own (run 44);
    <lap1 Phi r1^-1 lap2 Phi> = sum_m Int lap1 Phi^m r1^-1 lap2 Phi^m (he_2p_own_d.vlap);
    <grad1 Phi . r1^-1 B . grad2 Phi> = sum_{i,k,m} Int d1i Phi^m r1^-1 B^ik d2k Phi^m, B^ik = d^ik/r + r^i r^k/r^3
        (he_2p_own_d.vgrad, breit, tdot);
    d0, d1, dp exactly from Phi at r1 = 0 (he_2p_d2.deltas).
Every singular coefficient of the finite parts must integrate to zero except <r1^-3>'s ln eps one, which must be d0
(he_2p_d2's check); both are printed. The p pi delta3 p term under section 12's reading (b), l1 = 0 (he_d1_product.py: the
reading that holds on the non-interacting product), and with no projection, exactly on each basis by `pdp_on_phi`.

Check (exact targets from he_d1_product.py): on the non-interacting 1s(Z) 2p(Z) determinant (he_2p_d2.noninteracting's
state; lam = 0) each doubled term must equal the product state's exact term, since every exchange term of these scalar
operators vanishes between 1s and 2p (<1s|f(r)|2p> = 0), so each average is the mean of the two orderings A(1) B(2) and
B(1) A(2), which is how he_d1_product.product_d1 forms its terms.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_d1.py [OMEGA ...]   (default 2 to 7; output he_2p_d1_output.txt)
"""
import math
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import he_2p_b2 as b2  # noqa: E402  (sets the paths to helium/wavefunctions and R3c's code)
import he_2p_d2 as d2  # noqa: E402
import he_2p_dj as dj  # noqa: E402
import he_2p_own_d as od  # noqa: E402
import he_d1_product as dprod  # noqa: E402
import he_own_d as OD  # noqa: E402

Q = b2.Q
MULT = {"r1m1": (-1, 0, 0), "rm1": (0, 0, -1), "r1m2": (-2, 0, 0), "r1m1_r2m1": (-1, -1, 0),
        "r1m1_rm1": (-1, 0, -1), "r1m1_r2m2": (-1, -2, 0), "r1m1_rm2": (-1, 0, -2), "r1m2_r2m1": (-2, -1, 0),
        "r1m2_rm1": (-2, 0, -1), "r1m1_r2m1_rm1": (-1, -1, -1)}


def averages(pb, x, V, E, Z=2, **kw):
    """The first-order averages of appendix A's D1 on Phi (floats, over N; d0, d1, dp exact), with the singular
    coefficients of every finite part (all must vanish but <r1^-3>'s, which must equal d0)."""
    fm = OD.fm
    rho = od.vdot(V, V)
    N = OD.fp_integral(rho, **kw)[0]
    av, sing = {"E": float(E)}, {}
    for key, (a, b, c) in MULT.items():
        v, c2, c1, _ = OD.fp_integral(fm(rho, a, b, c), **kw)
        av[key] = v / N
        sing[key] = (c2 / N, c1 / N)
    xp = d2.x1_parts(V, E, Z, ee=True, **kw)
    av["r1m3_reg"], av["g1_r1m2"], av["g2_r1m2"] = xp["r1^-3 reg"], xp["grad1^2 r1^-2"], xp["grad2^2 r1^-2"]
    assert abs(xp["r1^-2"] - av["r1m2"]) < 1e-12 * abs(av["r1m2"])
    sing["r1m3 (c2, K/N)"] = (xp["r1^-3 c2"], xp["K/N"])
    sing["grad1, grad2"] = (xp["grad1 c2"], xp["grad1 c1"], xp["grad2 c2"], xp["grad2 c1"])
    L1, L2 = od.vlap(V, 1), od.vlap(V, 2)
    v, c2, c1, _ = OD.fp_integral(fm(od.vdot(L1, L2), -1, 0, 0), **kw)
    av["lap1_r1m1_lap2"], sing["lap1_r1m1_lap2"] = v / N, (c2 / N, c1 / N)
    T1, T2 = od.vgrad(V, 1), od.vgrad(V, 2)
    v, c2, c1, _ = OD.fp_integral(fm(od.tdot(T1, od.breit(T2)), -1, 0, 0), **kw)
    av["grad1_r1m1_B_grad2"], sing["grad1_r1m1_B_grad2"] = v / N, (c2 / N, c1 / N)
    d0, d1, dp = d2.deltas(pb, x)
    av["d0"], av["d1"], av["dp"] = float(d0), float(d1), float(dp)
    return av, sing, xp["X1"]


def at_r1_zero(f, deriv=None):
    """{(n, B): c} for sum c r2^n e^(-B r2): f(0, r2, r2) (deriv None), d_r f (deriv "r") or d_r1 f (deriv "r1") at
    r1 = 0, r = r2, for a function dict {(fa, fb): {(p, q, s): v}} (v r1^p r2^q r^s e^(-fa r1 - fb r2)); exact."""
    out = {}
    for (fa, fb), m in f.items():
        for (p, q, s), v in m.items():
            if v == 0:
                continue
            if deriv is None:
                if p != 0:
                    continue
                n, c = q + s, v
            elif deriv == "r":
                if p != 0 or s == 0:
                    continue
                n, c = q + s - 1, v * s
            else:                                    # d/dr1 of r1^p e^(-fa r1) at 0: [p = 1] - fa [p = 0]
                if p == 1:
                    n, c = q + s, v
                elif p == 0:
                    n, c = q + s, -v * fa
                else:
                    continue
            out[(n, fb)] = out.get((n, fb), 0) + c
    return {k: v for k, v in out.items() if v != 0}


def pdp_on_phi(V, d0, Z=2):
    """(Z/8) <p1 . 4 pi delta3(r1) p1> + (1 <-> 2) on Phi^m = r1^m V1 + r2^m V2, exact (section 12's readings): near
    r1 = 0, d1i Phi^m = R_im + r2^m n1_i C with the regular (l1 = 0) part R_im = delta_im u + x2_m x2_i W/r2, u = V1(0,
    r2, r2), W = -d_r V2(0, r2, r2), and the cusp part's C = d_r1 V2(0, r2, r2); sum_im R^2 = 3u^2 + 2 r2 u W + r2^2 W^2.
    With d0 = 16 pi^2 m4(v, v)/N, v = V2(0, r2, r2) (Phi^m(0, r2) = r2^m v), the doubled term under (b) is
    (Z/4) d0 [3 m2(u, u) + 2 m3(u, W) + m4(W, W)]/m4(v, v); no projection adds (Z/4) d0 m4(C, C)/m4(v, v)."""
    u = at_r1_zero(V[1])
    W = {k: -c for k, c in at_r1_zero(V[2], "r").items()}
    C = at_r1_zero(V[2], "r1")
    v = at_r1_zero(V[2])
    m4v = d2._m(4, v, v)
    reg = d2._m(2, u, u) * 3 + d2._m(3, u, W) * 2 + d2._m(4, W, W)
    b = Q(Z, 4) * d0 * reg / m4v
    return {"(b) l1 = 0": b, "no projection": b + Q(Z, 4) * d0 * d2._m(4, C, C) / m4v, "m4(v, v)": m4v}


def first_order_terms(av, lam, Z=2):
    """The doubled first-order terms (he_d1's convention) and the factor (2 lam <1/r> - 4E) of E4."""
    once, doubled, X1 = dprod.parts_lam(av, 1.0, lam, float(Z), math.log(2))      # E4 = 1: once gives E4's factor
    return doubled, once["E4(<2/r> - 4E)"], X1


def determinant_check(Z):
    """The non-interacting 1s(Z) 2p(Z) determinant (lam = 0) against he_d1_product's exact product terms."""
    pb, x, V, _ = od.model_state((f"{Fraction(Z, 2)}:{Z}:1",))
    E = Fraction(-5 * Z * Z, 8)
    av, sing, X1 = averages(pb, x, V, E, Z)
    doubled, e4fac, _ = first_order_terms(av, 0, Z)
    exact = dprod.product_d1("1s", "2p", Z)["terms"]
    diffs = {k: doubled[k] - float(sp.N(exact[k], 20)) for k in dprod.DOUBLED}
    e4fac_exact = -4 * float(E)
    d0 = d2.deltas(pb, x)[0]
    pdp = pdp_on_phi(V, d0, Z)
    return dict(av=av, sing=sing, doubled=doubled, exact=exact, diffs=diffs, e4fac=e4fac, e4fac_exact=e4fac_exact,
                pdp=pdp, d0=d0)


def shared(omega):
    t0 = time.time()
    st, x = b2.state(omega)
    E = Fraction(st.energy.mid().str(60, radius=False))
    _, _, V = dj.state_functions(st.basis, x)
    av, sing, X1 = averages(st.basis, x, V, E, 2)
    doubled, e4fac, _ = first_order_terms(av, 1, 2)
    d0 = d2.deltas(st.basis, x)[0]
    pdp = pdp_on_phi(V, d0, 2)
    g, _ = b2.at_nucleus(st.basis, x)                   # he_2p_b2's g = phi~(0, r2, r2): m4(g, g) must be m4(v, v)
    return dict(omega=omega, N_P=len(st.basis), E=E, av=av, sing=sing, doubled=doubled, e4fac=e4fac, X1=X1,
                pdp=pdp, m4_check=pdp["m4(v, v)"] - d2._m(4, g, g), secs=time.time() - t0)


def main(omegas):
    print("W3c run 76: appendix A's printed D1 for 2³P, first-order averages and terms and the p delta p term (NOTES.md "
          "section 91). Estimates (double-precision quadrature) except d0, d1, dp and the p delta p term (exact on each "
          "basis); no second-order term and no E4 on Phi here.")
    for Z in (1, 2):
        res = determinant_check(Z)
        print(f"determinant 1s({Z}) 2p({Z}), lam = 0: doubled terms minus he_d1_product's exact product terms: "
              + ", ".join(f"{k} {v:.1e}" for k, v in res["diffs"].items())
              + f";  (2 lam <1/r> - 4E) {res['e4fac']:.15g} against {res['e4fac_exact']:.15g}")
        print(f"   p delta p term (exact): (b) {res['pdp']['(b) l1 = 0']} (Z^6/64 = {Q(Z ** 6, 64)}), no projection "
              f"{res['pdp']['no projection']} (Z^6/64 + Z^6/2 = {Q(Z ** 6, 64) + Q(Z ** 6, 2)})")
        print("   singular coefficients: " + ", ".join(f"{k} {tuple(f'{c:.1e}' for c in v)}"
                                                       for k, v in res["sing"].items()) + f";  d0 {res['av']['d0']:.15g}")
    for om in omegas:
        res = shared(om)
        av = res["av"]
        print(f"\nomega {om}: N_P {res['N_P']}, E = {float(res['E']):.15f}  ({res['secs']:.1f} s)")
        print("   " + ", ".join(f"<{k}> {av[k]:.12f}" for k in list(MULT) + ["r1m3_reg", "g1_r1m2", "g2_r1m2",
                                                                         "lap1_r1m1_lap2", "grad1_r1m1_B_grad2"]))
        print(f"   d0 {av['d0']:.15f}, d1 {av['d1']:.15f}, dp {av['dp']:.15f};  X1 {res['X1']:.12f}")
        print("   singular coefficients (must be 0, and K/N = d0): "
              + ", ".join(f"{k} {tuple(f'{c:.1e}' for c in v)}" for k, v in res["sing"].items()))
        print("   doubled terms: " + ", ".join(f"{k} {v:.10f}" for k, v in res["doubled"].items())
              + f";  sum {sum(res['doubled'].values()):.10f};  E4 factor (2<1/r> - 4E) {res['e4fac']:.12f}")
        pb_, pn_ = res["pdp"]["(b) l1 = 0"], res["pdp"]["no projection"]
        print(f"   p delta p term (exact on this basis): (b) l1 = 0 {float(pb_):.15f}, no projection {float(pn_):.15f};  "
              f"m4(v, v) - m4(g, g) (he_2p_b2.at_nucleus) = {res['m4_check']}", flush=True)


if __name__ == "__main__":
    mp.mp.dps = 30
    main([int(a) for a in sys.argv[1:]] or [2, 3, 4, 5, 6, 7])
