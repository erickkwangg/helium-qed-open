"""W3c run 22: the Q part of P_pwf for helium 2³S (YPP18 arXiv:1808.00806v3, source lines 371 to 376), pointwise in
its source vector only; no rows over k, no integral over k, no value of E_L1. Blind to the lead.

P_pwf(k) = 2 <H_A (E - H)'^-1 P G P> - 2 <(Q - <Q>) P G P>, G = (E - H - k)^-1, Q = -(Z/4)(1/r1 + 1/r2) + 1/(2 r).
The second term needs, on the 3P^o basis F_n = x1 phi_n - x2 phi~_n (R3c's po.py), the vector of P (Q - <Q>) psi.
For any f(r1, r2, r), (grad1 + grad2) f = x1 f_1/r1 + x2 f_2/r2 (the r-derivatives cancel), so with f = Q psi,
    P (Q psi) = -i v_Q,  v_Q = x1 U + x2 W,  U = (Q psi)_1/r1,  W = (Q psi)_2/r2,
and, as for R3c's b (po.py, identity (1)),  c_n = <F_n|v_Q> = 2 Int phi_n [r1^2 U + d W],  d = r1 . r2.
With b_n = <F_n|v> (v = (grad1 + grad2) psi) and N = <psi|psi>, in the convention of he_pl2.PL2,
    T_Q(k) = -2 <(Q - <Q>) P G P> / N = 2 c'^T [H - (E - k) S]^-1 b / N,   c' = c - <Q> b.
Checks (both exact in the integrals; only psi is approximate):
  * route: the same code with Q -> 1 gives R3c's exact b (po.b_vector);
  * k = 0: [H - E S]^-1 b = -rho with rho the coefficients of R psi (exact: the basis holds psi's primitives in both
    orders), so T_Q(0) = -2 c' . rho / N, which must equal the closed form 2 <(Q - <Q>) psi|R.grad psi> / N, with
    R.grad psi = r1^2 u + d (u + w) + r2^2 w (u = psi_1/r1, w = psi_2/r2); by parts, <v_Q'|R psi> =
    -<(Q - <Q>) psi|(6 + R.grad) psi> and the 6 drops out. This checks c by an integration by parts.
The large-k limit k T_Q -> 2 c' . S^-1 b / N on a basis that follows P G P; on the exact basis it is A1's Q term,
2 <(Q - <Q>) psi|P^2 psi> / N = 2 <v_Q'|v> / N (YPP18 `A1`), printed here from the same functions.

Integrals: he_d2.integrate (r1^-2 by the radial route, r1^-3 regularized monomial by monomial, which is right for the
pairs (r2^2 - r^2)/r1^3 that occur here: their delta coefficients cancel); monomials with r2^-3 are first mapped to r1^-3
by relabelling the electrons. Every number printed is an estimate on a finite basis.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_q.py OMEGA_PSI OMEGA   (the checks on psi's pair, both orders)
"""
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_d2 as D  # noqa: E402
from pe import mono  # noqa: E402

P = D.P
Qf = D.Q
Z = D.Z
QMON = {(-1, 0, 0): Qf(-Z, 4), (0, -1, 0): Qf(-Z, 4), (0, 0, -1): Qf(1, 2)}
DMON = {(2, 0, 0): Qf(1, 2), (0, 2, 0): Qf(1, 2), (0, 0, 2): Qf(-1, 2)}      # d = r1 . r2


def swap(f):
    """the same integral with the electrons relabelled: (A, B) -> (B, A), r1^p r2^q -> r1^q r2^p."""
    out = {}
    for (a, b), m in f.items():
        tgt = out.setdefault((b, a), {})
        for (p, q, s), v in m.items():
            tgt[(q, p, s)] = tgt.get((q, p, s), Qf(0)) + v
    return out


def integrate_any(f):
    """Int f / pi^2, with r2^-3 monomials relabelled to r1^-3 first (regularized radial route)."""
    hi, lo = {}, {}
    for key, m in f.items():
        for mon, v in m.items():
            if v == 0:
                continue
            tgt = (lo if mon[1] <= -3 else hi).setdefault(key, {})
            tgt[mon] = tgt.get(mon, Qf(0)) + v
    return D.integrate(hi, regularize=True) + D.integrate(swap(lo), regularize=True)


def source_function(f):
    """r1^2 U + d W for v_f = (grad1 + grad2) f = x1 U + x2 W."""
    U = P.fmulmono(P.fd1(f), mono(-1, 0, 0))
    W = P.fmulmono(P.fd2(f), mono(0, -1, 0))
    return P.clean(P.fadd(P.fmulmono(U, mono(2, 0, 0)), P.fmulmono(W, DMON)))


def vector(fbasis, g):
    """<F_n| x1 U + x2 W> / pi^2 = 2 Int phi_n g / pi^2 for g = r1^2 U + d W."""
    return [2 * integrate_any(D.fprod(P.prim_fn(prim), g)) for prim in fbasis]


def checks(omega_psi, omega):
    import po
    mp.mp.dps = P.DPS
    t0 = time.time()
    basis, xs, E = P.solve_psi(omega_psi)
    psi, _, u, w = P.psi_functions(basis, xs)
    psi2 = D.fprod(psi, psi)
    N = D.integrate(psi2)
    Qav = D.integrate(P.fmulmono(psi2, QMON)) / N
    fb = po.po_set(omega, "5/2", "4/5") + po.po_set(omega, "4/5", "5/2")
    b_exact = po.b_vector(fb, basis, xs)
    b_route = vector(fb, source_function(psi))
    route_err = max(abs(P._mpf(be) - br) for be, br in zip(b_exact, b_route))
    c = vector(fb, source_function(P.fmulmono(psi, QMON)))
    cp = [ci - Qav * P._mpf(bi) for ci, bi in zip(c, b_exact)]
    idx = {(f.a, f.b, f.c, f.alpha, f.beta): n for n, f in enumerate(fb)}
    rho = [mp.mpf(0)] * len(fb)
    for prim, xv in zip(basis, xs):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            rho[idx[(h.a, h.b, h.c, h.alpha, h.beta)]] += sgn * P._mpf(xv)
    TQ0_basis = -2 * sum(ci * ri for ci, ri in zip(cp, rho)) / N
    Rgrad = P.clean(P.fadd(P.fadd(P.fmulmono(u, mono(2, 0, 0)), P.fmulmono(P.fadd(u, w), DMON)),
                           P.fmulmono(w, mono(0, 2, 0))))
    qpsi = P.fmulmono(psi, QMON)
    TQ0_closed = 2 * (integrate_any(D.fprod(qpsi, Rgrad)) - Qav * integrate_any(D.fprod(psi, Rgrad))) / N
    # A1's Q term on psi: 2 <v_Q'|v> / N = 2 (<v_Q|v> - <Q> <v|v>) / N, with
    # <x1 U + x2 W|x1 u + x2 w> = Int (r1^2 U u + r2^2 W w + d (U w + W u))

    def dot(U, W):
        g = P.fadd(P.fadd(P.fmulmono(D.fprod(U, u), mono(2, 0, 0)), P.fmulmono(D.fprod(W, w), mono(0, 2, 0))),
                   P.fmulmono(P.fadd(D.fprod(U, w), D.fprod(W, u)), DMON))
        return integrate_any(P.clean(g))
    Uq = P.fmulmono(P.fd1(qpsi), mono(-1, 0, 0))
    Wq = P.fmulmono(P.fd2(qpsi), mono(0, -1, 0))
    A1Q = 2 * (dot(Uq, Wq) - Qav * dot(u, w)) / N
    return {"omega_psi": omega_psi, "omega": omega, "N_basis": len(fb), "E": E, "Qav": Qav, "route_err": route_err,
            "TQ0_basis": TQ0_basis, "TQ0_closed": TQ0_closed, "A1_Q": A1Q, "seconds": round(time.time() - t0, 1)}


def main():
    om_psi = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    om = int(sys.argv[2]) if len(sys.argv) > 2 else om_psi
    o = checks(om_psi, om)
    print(f"omega_psi {o['omega_psi']}  omega {o['omega']}  N {o['N_basis']}  ({o['seconds']} s)")
    for k in ("E", "Qav", "route_err", "TQ0_basis", "TQ0_closed", "A1_Q"):
        print(f"  {k:11s} {mp.nstr(o[k], 20)}")
    print(f"  TQ0_basis - TQ0_closed  {mp.nstr(o['TQ0_basis'] - o['TQ0_closed'], 3)}")


if __name__ == "__main__":
    main()
