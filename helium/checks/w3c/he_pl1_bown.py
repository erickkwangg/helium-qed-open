"""W3c run 31: psi's own B_1 of P_L1 for 2³S in the one-nucleus model of NOTES.md section 40, with a free slope of psi
at the nucleus (NOTES.md section 42). Blind to the lead. A model, not a derivation of the full constant; no integral
over k, no value of E_L1.

Rule HE-E1's estimator multiplies an error in the subtracted B_1 by about -1 226 in I1 (hep_el1_tail.py), and psi's cusp
is not exact (he_d2.own_b_ratio, 1.06e-5 at omega_psi 7), so the rule needs psi's own B_1, not only the printed
B_1 = sqrt2 Z^2 <pi [d3(r1) + d3(r2)]> on psi. Section 40 found B_1 = 2 B_1 (T_Q) + 0 (T_A) - B_1 (P_ver) on the rows,
and its SymPy model got T_Q's 2 B_1 from Q's -Z/(4 r1) paired with Kato's slope -Z psi0. Here the slope is free:
psi ~ psi0 + psi1 r1 near r1 = 0 (psi1 = d psi/d r1 there, the s-wave slope; the p-wave part r1^.r2^ psi_r is analytic
in the vector r1 and gives no large-momentum tail), and P_ver's leading term is added: at large momentum H4 acts on the
intermediate state as -p^4/8 (its delta functions and the <H4> subtraction give 1/k terms, not 1/sqrt k), so

    k T_Q - A_Q ~ -2 Int d^3p/(2pi)^3 f_Q p^2 g (p^2/2) / (k + p^2/2),        f_Q = F[-(Z/4) psi0 / r],  g = F[psi1 r],
    k P_ver     ~  k Int d^3p/(2pi)^3 g^2 p^2 (-p^4/8) / (k + p^2/2)^2,

with the free propagator -1/(k + p^2/2). Per electron, with B_1 = sqrt2 Z^2 pi psi0^2 (appendix A),
    B_Q / B_1 = -2 psi1/(Z psi0),  B_ver / B_1 = -psi1^2/(Z psi0)^2,  so  B(psi)/B_1 = 1 - (psi1 + Z psi0)^2/(Z psi0)^2,
a cusp error enters only at second order. For two electrons psi0, psi1 depend on r2, and the averages are taken with
4 pi d3(r1) over r2:
    B_1(psi) = B_1 [1 - <4 pi d3(r1) (psi1 + Z psi)^2> / (Z^2 <4 pi d3(r1) psi^2>)]   (both electrons alike for 2³S),
computed here exactly from psi's coefficients (as he_d2.own_b_ratio does) for psi = S(5) to S(8).

C_1 (added later in run 31, `c_model`): T_Q's -C_1 follows the slope, -x C_1 with x = -psi1/(Z psi0) (hyd_pl1_trial.py's
fits on trial functions), and T_A's 2 C_1 goes as 2 x (2 - x), since he_ea's H_A puts -(Z^2/2) psi0 - (Z/4) psi1 on the
1/r1^2 of the source and so on delta psi_A's ln r1 (tested on trial functions: hyd_pl1_trial.py ta). So per electron
C(psi)/C_1 = 3x - 2x^2 and C_1(psi) = C_1 [3 c/Z - 2 (1 + rho)], c the cusp ratio and rho he_d2.own_b_ratio: first order.

Run:  python helium/checks/w3c/he_pl1_bown.py        (the model, then the averages on psi; about a minute)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def model():
    """SymPy: B_Q/B_1 and B_ver/B_1 per electron for a free slope psi1; checks Kato's point and the identity."""
    import sympy as sp
    p, k = sp.symbols("p k", positive=True)
    Z, psi0 = sp.symbols("Z psi0", positive=True)
    psi1 = sp.symbols("psi1", real=True)
    Finv, Fone = 4 * sp.pi / p ** 2, -8 * sp.pi / p ** 4          # F[1/r], F[r] (he_pl1_parts.model derives both)
    g = psi1 * Fone
    fQ = -(Z / 4) * psi0 * Finv
    meas = 4 * sp.pi * p ** 2 / (2 * sp.pi) ** 3
    iQ = sp.simplify(sp.integrate(-2 * meas * fQ * p ** 2 * g * (p ** 2 / 2) / (k + p ** 2 / 2), (p, 0, sp.oo)))
    iV = sp.simplify(sp.integrate(k * meas * g ** 2 * p ** 2 * (-p ** 4 / 8) / (k + p ** 2 / 2) ** 2, (p, 0, sp.oo)))
    B1 = sp.sqrt(2) * Z ** 2 * sp.pi * psi0 ** 2
    bq, bv = sp.simplify(iQ * sp.sqrt(k) / B1), sp.simplify(iV * sp.sqrt(k) / B1)
    kato = {psi1: -Z * psi0}
    assert sp.simplify(bq.subs(kato) - 2) == 0 and sp.simplify(bv.subs(kato) + 1) == 0
    assert sp.simplify(bq + bv - (1 - (psi1 + Z * psi0) ** 2 / (Z * psi0) ** 2)) == 0
    return iQ, iV, bq, bv


def c_model():
    """SymPy: psi's own C_1 per electron as a function of x = -psi1/(Z psi0). T_A: he_ea's H_A puts -(Z^2/2) psi0 - (Z/4) psi1
    on 1/r1^2 in H_A psi (from -(1/2)(Z/r1)^2 psi and -(Z/4)(r1/r1^3).grad1 psi); (E - H) acts on L psi0 ln r1 as
    (1/2) lap = L psi0/(2 r1^2) at leading order, so L = 2 s/psi0, and T_A's C, which section 40's model gives as 2 C_1 for
    L = -Z^2/2 and Kato's slope, scales as (L/(-Z^2/2)) x. T_Q's C = -x C_1 is taken from hyd_pl1_trial.py's fits (the model
    has no Coulomb-corrected propagator; P_ver has no C, section 40). Returns (C_A/C_1, C_Q/C_1, C/C_1) in x."""
    import sympy as sp
    Z, psi0, x = sp.symbols("Z psi0 x", positive=True)
    psi1 = -x * Z * psi0
    r = sp.symbols("r", positive=True)
    L = sp.symbols("L")
    s_coef = -Z ** 2 * psi0 / 2 - Z * psi1 / 4
    lap_ln = sp.simplify(sp.diff(r ** 2 * sp.diff(sp.log(r), r), r) / r ** 2)          # 3D Laplacian of ln r
    assert sp.simplify(lap_ln - 1 / r ** 2) == 0
    Lsol = sp.solve(sp.Eq(L * psi0 * lap_ln / 2, s_coef / r ** 2), L)[0]
    assert sp.simplify(Lsol.subs(x, 1) + Z ** 2 / 2) == 0                              # section 9: -(Z^2/2) ln r
    cA = sp.simplify(2 * (Lsol / (-Z ** 2 / 2)) * x)
    cQ = -x
    tot = sp.expand(cA + cQ)
    assert sp.simplify(cA - 2 * x * (2 - x)) == 0 and sp.simplify(tot - (3 * x - 2 * x ** 2)) == 0
    return cA, cQ, tot


def moments(omega_psi):
    """m00 = <d3(r1) psi^2>, m01 = <d3(r1) psi psi1>, m11 = <d3(r1) psi1^2> up to one common factor (exact sums of
    he_d2.own_b_ratio's kind), with psi1 = d psi/d r1 at r1 = 0, and psi's energy."""
    import he_d2
    P, Q = he_d2.P, he_d2.Q
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(omega_psi)
    psi, L1, u, w = P.psi_functions(basis, xs)
    g, gd = {}, {}
    for f, tgt in ((psi, g), (P.fd1(psi), gd)):
        for (fa, fb), m in f.items():
            for (pp, q, s_), v in m.items():
                if pp == 0 and v != 0:
                    tgt[(q + s_, fb)] = tgt.get((q + s_, fb), Q(0)) + v
                elif pp < 0 and v != 0:
                    raise ValueError("singular at r1 = 0")

    def mom(a, b):
        return mp.fsum(P._mpf(c1 * c2) * mp.factorial(n1 + n2 + 2) / (P._mpf(b1) + P._mpf(b2)) ** (n1 + n2 + 3)
                       for (n1, b1), c1 in a.items() for (n2, b2), c2 in b.items())
    return mom(g, g), mom(g, gd), mom(gd, gd), E


def main():
    iQ, iV, bq, bv = model()
    print("model (SymPy), per electron, psi ~ psi0 + psi1 r1 at the nucleus, free propagator:")
    print(f"  k T_Q - A_Q ~ {iQ};  k P_ver ~ {iV}")
    print(f"  B_Q/B_1 = {bq},  B_ver/B_1 = {bv};  Kato (psi1 = -Z psi0): 2 and -1 (section 40's split);")
    print("  B(psi)/B_1 = B_Q/B_1 + B_ver/B_1 = 1 - (psi1 + Z psi0)^2/(Z psi0)^2 (checked in SymPy): second order in the "
          "cusp error")
    import he_d2
    Z = he_d2.Z
    cA, cQ, ctot = c_model()
    print(f"C_1 (SymPy, x = -psi1/(Z psi0)): T_A {cA}, T_Q {cQ} (from hyd_pl1_trial.py's fits), P_ver 0; sum {ctot}, so per "
          "electron C(psi)/C_1 = 3x - 2x^2, first order in the cusp error; averaged with 4 pi d3(r1) over r2, "
          "C_1(psi)/C_1 = 3 c/Z - 2 (1 + rho)")
    print("\nhelium 2³S, psi = S(omega_psi) (he_pl2.solve_psi, R3c's pair (5/2, 4/5)); exact sums, printed to 6 digits:")
    for om in (5, 6, 7, 8):
        m00, m01, m11, E = moments(om)
        c = -m01 / m00                      # he_d2's cusp ratio (Z for the exact state)
        rho = m11 / (Z ** 2 * m00) - 1      # he_d2.own_b_ratio
        dev = (m11 + 2 * Z * m01 + Z ** 2 * m00) / (Z ** 2 * m00)
        print(f"  S({om}): cusp c/Z - 1 = {mp.nstr(c / Z - 1, 6)};  rho = <d psi1^2>/(Z^2 <d psi^2>) - 1 = "
              f"{mp.nstr(rho, 6)};  B_1(psi)/B_1 - 1 = -<d (psi1 + Z psi)^2>/(Z^2 <d psi^2>) = {mp.nstr(-dev, 6)}  "
              f"(if B_1 followed rho alone, as B_2 of P_L2 does: {mp.nstr(rho, 3)});  C_1(psi)/C_1 - 1 = 3 (c/Z - 1) - 2 rho = "
              f"{mp.nstr(3 * (c / Z - 1) - 2 * rho, 6)}")


if __name__ == "__main__":
    main()
