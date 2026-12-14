"""H2 run 5: first-order coefficient of the second-order term of eq. E7log, one-body spin-orbit part (exploratory, D-003).

Term D of arXiv:1001.5116v2 eq. E7log (fs_log_terms.py): (8Z/3) <H_fs^(4) (E0 - H0)'^-1 [delta^3(r1) + delta^3(r2)]>.
Z-scaled (lambda = 1/Z): (8Z/3) D = (8/3) Z^6 S_D(lambda), S_D(lambda) = <B phi | R_lambda | A(lambda) phi> with
  B = delta^3(r1) + delta^3(r2) (bra side; the matrix element is real, so the order of the two operators can be swapped),
  A(lambda) = (1/4) sum_a r_a^-3 L_a . sigma_a  +  lambda * (two-body part of H_fs^(4): spin-other-orbit, spin-spin).
In a pure triplet sigma_a -> S (Wigner-Eckart in spin space; delta, R and H0 are spin-independent, so only triplet
intermediate states occur and the 2^1P_1 level is never reached). The spatial operator is then a vector X, and between
L = 1 states every piece equals kappa <L.S>_J with kappa = <L=1, M_L=1| ... X_z ... |L=1, M_L=1> (projection
theorem). On the (l_s, l_p) = (0, 1) channel with M_L = 1, X_z = (1/4) r_p^-3 (L_z = 1 on the p electron, 0 on s).

S_D,0 = 0 (<v|w_SO> = 0 below). First order, from run 4's formula (checked in code by s1_formula_check.py; bra
operator h' -> B, ket operator h_R -> A):
  S_D,1 = T1 + T2 + T3 + T4a + T4b + T4c,
  T1 = <B psi1 | chi_A>, T2 = <chi_B | A0 psi1>, T3 = <chi_B | A1 psi0> (two-body part; NOT computed here),
  T4a = <chi_B | (V - E1) | chi_A>, T4b = -<B>_0 <psi1 | chi_A>, T4c = -<chi_B | psi1> <A0>_0,
  chi_A = R0 A0 psi0 = [u(s) w_SO(p)], chi_B = R0 B psi0 = [w_delta(s) v(p)] (F(r_s, r_p) convention of run 4).
w_SO: closed-form DL function of 2p for (1/4) r^-3 (s_hr_dl.solve_dl; residual identically zero; <v|w_SO> = 0).
w_delta: DL function of 1s for delta^3: c e^-r/r + w_reg - (projection on u), c = -u(0)/(2 pi) (the delta-function
part: lap(1/r) = -4 pi delta^3), w_reg from solve_dl; the equation (eps - h) w = (delta^3 - <delta^3>) u is checked for
r > 0, <delta^3>_1s = 1/pi follows from solvability, and <u|w_delta> = 0 is imposed and checked.
delta^3(r_s) in the radial convention: <F|delta^3(r_s)|G> = (1/(4 pi)) int F(0, r_p) G(0, r_p) r_p^2 dr_p;
delta^3(r_p) gives zero in every term used (the p-wave factors vanish at r_p = 0 in each product).
T1, T2, T4b, T4c use psi1 from pair_function.py (exact rational solve per basis; limits are ESTIMATES with
u = largest difference between the largest basis and the two next-largest). T4a is closed form (mpmath, 30 digits).

Output: kappa_1 (the one-body part of S_D,1 per unit <L.S>_J) and the intervals it gives; T3 is left for the next run.
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pair_function as pf  # noqa: E402
import s_hr_dl as dl  # noqa: E402
import s_hr_first_order as sf  # noqa: E402

STATE = "3P"


def w_so():
    """DL function of 2p for (1/4) r^-3 (z-component with L_z = 1)."""
    return dl.solve_dl("2p", lambda f: dl.scale(dl.mul_pow(f, -3), sp.Rational(1, 4)))


def w_delta():
    """DL function of 1s (u = e^-r) for delta^3(r): (eps - h) w = (delta^3 - <delta^3>) u, <u|w> = 0."""
    u = dl.ORB["1s"][0]
    c = -sp.Integer(1) / (2 * sp.pi)  # u(0) = 1
    sing = {(-1, 0, sp.Integer(1)): c}
    eps = dl.ORB["1s"][2]
    # (eps - h) acting on the singular part for r > 0, as a term dict
    lhs_sing = dl.add(dl.scale(sing, eps), dl.scale(dl.h_radial(sing, 0), -1))
    w_reg, mean = dl.solve_dl("1s", lambda f: dl.scale(lhs_sing, -1))
    w = dl.add(w_reg, sing)
    proj = dl.braket(u, w) / dl.braket(u, u)
    w = dl.add(w, dl.scale(u, -sp.nsimplify(proj)))
    w = {k_: sp.nsimplify(sp.simplify(v_)) for k_, v_ in w.items() if sp.simplify(v_) != 0}
    # checks: equation for r > 0, orthogonality, the 1/r coefficient
    res = dl.add(dl.scale(w, eps), dl.scale(dl.h_radial(w, 0), -1), dl.scale(u, mean))
    assert all(sp.simplify(v_) == 0 for v_ in res.values()), res
    assert sp.simplify(dl.braket(u, w)) == 0
    assert sp.simplify(w[(-1, 0, sp.Integer(1))] - c) == 0
    return w, mean


def at_origin_s(F):
    """F(0, r_p) as a one-electron dict for the p coordinate (terms with n_s = 0, no log; others vanish or fail)."""
    out = {}
    for (a, b), c in F.items():
        n, k, g = a
        if n == 0 and k == 0:
            out[b] = out.get(b, 0) + c
        elif n < 0 or (n == 0 and k > 0):
            raise ValueError("function singular at r_s = 0")
    return out


def delta_s_form(F, G):
    """<F| delta^3(r_s) |G> = (1/(4 pi)) int F(0, r_p) G(0, r_p) r_p^2 dr_p."""
    f0, g0 = at_origin_s(F), at_origin_s(G)
    tot = mp.mpf(0)
    for a, ca in f0.items():
        for b, cb in g0.items():
            tot += ca * cb * sf.I1(a[0] + b[0] + 2, a[1] + b[1], a[2] + b[2])
    return tot / (4 * mp.pi)


def closed_parts():
    u, v, conv = sf.orbitals(STATE)
    wso, mean_so = w_so()
    wd, mean_d = w_delta()
    psi0 = sf.prod(u, v)
    chiA = sf.prod(u, conv(wso))
    chiB = sf.prod(conv(wd), v)
    N0 = sf.ovl(psi0, psi0)
    E1 = sf.vform(psi0, psi0, STATE) / N0
    B0 = delta_s_form(psi0, psi0) / N0
    A0 = sf.ovl(psi0, sf.mulpow(psi0, 0, -3, mp.mpf(1) / 4)) / N0
    S0 = delta_s_form(psi0, chiA) / N0
    T4a = (sf.vform(chiB, chiA, STATE) - E1 * sf.ovl(chiB, chiA)) / N0
    return dict(u=u, v=v, wso=wso, wd=wd, mean_so=mean_so, mean_d=mean_d, psi0=psi0, chiA=chiA, chiB=chiB,
                N0=N0, E1=E1, B0=B0, A0=A0, S0=S0, T4a=T4a,
                orthA=sf.ovl(psi0, chiA) / N0, orthB=sf.ovl(psi0, chiB) / N0)


def psi1_parts(cp, n_in, n_out, n_extra=0):
    sol = pf.solve_first_order(STATE, n_in, n_out, n_extra)
    psi1 = sf.psi1_dict(sol)
    N0 = cp["N0"]
    T1 = delta_s_form(psi1, cp["chiA"]) / N0
    T2 = sf.ovl(cp["chiB"], sf.mulpow(psi1, 0, -3, mp.mpf(1) / 4)) / N0
    T4b = -cp["B0"] * sf.ovl(psi1, cp["chiA"]) / N0
    T4c = -sf.ovl(cp["chiB"], psi1) / N0 * cp["A0"]
    return dict(T1=T1, T2=T2, T4b=T4b, T4c=T4c, size=sol["size"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small bases only (for tests)")
    args = ap.parse_args()
    mp.mp.dps = 30
    t0 = time.time()
    print("H2 run 5: S_D,1 of eq. E7log's second-order term, one-body spin-orbit part, 1s2p 3P (M_L = 1, z-component).")
    print("Exploratory (D-003). Per unit <L.S>_J; Z-scaled.")
    cp = closed_parts()
    print("\n1. Closed-form pieces")
    print(f"  w_SO (2p, (1/4) r^-3): {dl.show(cp['wso']) if hasattr(dl, 'show') else cp['wso']}")
    print(f"     <(1/4) r^-3>_2p = {cp['mean_so']} (expected 1/96)")
    print(f"  w_delta (1s, delta^3): {dl.show(cp['wd']) if hasattr(dl, 'show') else cp['wd']}")
    print(f"     <delta^3>_1s = {cp['mean_d']} (expected 1/pi)")
    print(f"  N0 = {mp.nstr(cp['N0'], 15)}, E1 = {mp.nstr(cp['E1'], 15)} (1481/6561 = {1481 / 6561:.15f})")
    print(f"  <B>_0 = {mp.nstr(cp['B0'], 15)} (1/pi = {mp.nstr(1 / mp.pi, 15)}), <A0>_0 = {mp.nstr(cp['A0'], 15)} (1/96)")
    print(f"  <psi0|chi_A>, <psi0|chi_B> = {mp.nstr(cp['orthA'], 3)}, {mp.nstr(cp['orthB'], 3)} (must be 0)")
    print(f"  S_D,0 = <B psi0|chi_A> = {mp.nstr(cp['S0'], 3)} (must be 0: leading coefficient of term D vanishes)")
    print(f"  T4a = {mp.nstr(cp['T4a'], 15)} (closed form)")
    bases = [(4, 4, 2), (6, 6, 3), (8, 8, 4)] if args.quick else sf.BASES[STATE]
    rows = []
    for b in bases:
        p = psi1_parts(cp, *b)
        k1 = p["T1"] + p["T2"] + cp["T4a"] + p["T4b"] + p["T4c"]
        rows.append((p, k1))
        print(f"  basis {b} ({p['size']} functions): T1 {mp.nstr(p['T1'], 12)}, T2 {mp.nstr(p['T2'], 12)},"
              f" T4b {mp.nstr(p['T4b'], 12)}, T4c {mp.nstr(p['T4c'], 12)}; kappa_1 = {mp.nstr(k1, 12)}")
    print(f"[{time.time() - t0:.0f} s]", file=sys.stderr)
    best = rows[-1][1]
    u_ = max(abs(r[1] - best) for r in rows[-3:-1]) if len(rows) >= 3 else abs(rows[-1][1] - rows[-2][1])
    print(f"\n2. kappa_1 (one-body part of S_D,1 per unit <L.S>_J) = {mp.nstr(best, 10)} (u = {mp.nstr(u_, 2)}; estimate)")
    ls = {0: -2, 1: -1, 2: 1}
    print("   contribution (8/3) kappa_1 <L.S>_J to the Z^5 coefficient of E7_log/[Z^6 ln]:")
    for J in (0, 1, 2):
        print(f"     P_{J}: {mp.nstr(8 * best * ls[J] / 3, 10)}")
    print(f"   intervals: (0,1) {mp.nstr(8 * best * (ls[0] - ls[1]) / 3, 10)}, (0,2) {mp.nstr(8 * best * (ls[0] - ls[2]) / 3, 10)}")
    print("   Not included: T3, the two-body part of H_fs^(4) (spin-other-orbit and spin-spin) at leading order.")


if __name__ == "__main__":
    main()
