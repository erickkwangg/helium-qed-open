"""W3c run 24: P_pwf for helium 2³S, pointwise, its delta psi_A part and its Q part (YPP18 arXiv:1808.00806v3, source
lines 371 to 376; NOTES.md sections 33 to 35). No integral over k and no value of E_L1 is formed here. Blind to the lead.

P_pwf(k) = 2 <H_A (E - H)'^-1 P G P> - 2 <(Q - <Q>) P G P>,  G = (E - H - k)^-1.  Its first term is

    T_A(k) = 2 <delta psi_A| P G P |psi> / N,    delta psi_A = (E - H)'^-1 (H_A - <H_A>) psi   (he_ea.py),

since <psi|H_A (E - H)'^-1 = <delta psi_A| (the reduced resolvent removes psi). On R3c's ³Pᵒ basis F_m (po.py, written
before W3 started), with P f = -i (grad1 + grad2) f and the convention of he_pl1_q.py,

    T_A,N(k) = -2 d^T [H - (E - k) S]^-1 b / N,   b_m = <F_m|grad psi> / pi^2,   d_m = <F_m|grad delta psi_A> / pi^2,

grad = grad1 + grad2, N = <psi|psi> / pi^2. b and d are both R3c's po.b_vector: d with delta psi_A's coefficients c on
its ³S response basis (he_ea.Bordered; arb at 640 bits), which is the same convention (phi = chi - chi~).

Checks, exact in the integrals for the given psi, c and lambda (only psi and delta psi_A are approximate):
  (1) by parts: with rho the coefficients of R psi on the ³Pᵒ basis (R = r1 + r2; exact, the basis holds psi's
      primitives in both orders), d . rho = <R psi|grad delta psi_A> / pi^2 = -<(6 + R.grad) psi|delta psi_A> / pi^2
      = -sum_i c_i t_i, t_i = <phi_i|R.grad psi> / pi^2 (the 6 drops out: <psi|delta psi_A> = s.c = 0 by the bordered
      solve). R.grad psi = r1^2 u + d (u + w) + r2^2 w, u = psi_1/r1, w = psi_2/r2, d = r1 . r2. This tests d.
  (2) the Galerkin identity: [H, R^2] psi = -6 psi - 2 R.grad psi, so if R^2 psi lies in the response span (S(m) with
      m >= omega_psi + 2 on psi's pair: R^2 psi = sum y_i phi_i exactly), the solve's rows contracted with y give
          <R.grad psi|delta psi_A> / pi^2 = (1/2) [y.b_A - lambda y.s + sum_i c_i r_i],   r_i = <phi_i|R^2 (H - E) psi> / pi^2,
      with b_A the source vector of he_ea.py, s_i = <phi_i|psi> / pi^2 and lambda the border's multiplier. This tests
      the solve (the solver's exact H on the response basis against (H - E) acting on R^2 psi as a function). Also
      <phi_j|(H - E) psi> = 0 on psi's own basis (psi is its eigenvector), to the eigensolver's accuracy (printed:
      8e-25 at omega_psi 3, 4e-20 at omega_psi 8).
Diagnostics (estimates on finite bases):
  (3) k = 0: for an exact eigenstate G(0) P psi = -i R psi, so T_A(0) = 2 d . rho / N = -2 <R.grad psi|delta psi_A> / N;
      on the basis the solve gives T_A,N(0), which differs from it by a term of psi's residual (H - E) psi.
  (4) the closed form for the exact pair: <delta psi_A|R.grad psi> = (1/2) <(H_A - <H_A>) psi|R^2 psi>; on the basis it
      differs from (2) by (lambda - <H_A>) y.s / 2 and the residual term, both of psi's residual.
  (5) large k: lim k T_A,N = -2 d^T S^-1 b / N on the basis; for the exact functions A1's delta psi_A part,
      -2 <grad delta psi_A|grad psi> / N = -2 sum_i c_i g_i / N, g_i = <grad phi_i|grad psi> / pi^2, computed directly.
      On a ³Pᵒ basis that follows P G P at large k the first approaches the second.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_a.py small OMEGA_PSI M OMEGA
          (psi = S(OMEGA_PSI), response S(M), b computed here; ³Pᵒ basis psi's pair in both orders, full to OMEGA)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_a.py qcheck   (the Q route against he_pl1_q.py's; 5 minutes)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_a.py a1q OMEGA_PSI ...   (A1's Q part on psi directly, by parts)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_a.py rows OMEGA_PSI MMAX LADDER [DEEP [q]]
          (response R(MMAX; 8) + D_DEEP (default 5) with the stored b of he_ea_rows/; ³Pᵒ basis
           he_pl2_ladder.basis(max(5, OMEGA_PSI), LADDER, 4, 1, 1), the bases of rule HE-E2; with q also the Q part)

The Q part (P_pwf's second term, T_Q(k) = 2 c'^T [H - (E - k) S]^-1 b / N, c' = c - <Q> b, he_pl1_q.py's convention):
c_n = <F_n|grad (Q psi)> / pi^2 by parts, -2 Int div(x1 phi_n) Q psi / pi^2 with div(x1 phi) = 3 phi + r1 phi_1 +
d phi_2 / r2, so every integral is finite term by term (r1^-2, r2^-2, r^-2 at worst; he_pl1_q.py's direct route needs
the divergent pairs (r1^2 - r^2)/r2^3 and is slow). Checked against he_pl1_q.py's route on small bases, and with
Q -> 1 against R3c's exact b on the production bases. A1's Q part on psi directly (`a1q`), by parts:
2 <grad((Q - <Q>) psi)|grad psi> / N = 2 [-<Q psi|(grad1 + grad2)^2 psi> - <Q> <grad psi|grad psi>] / N.
"""
import json
import os
import sys
import time
from fractions import Fraction

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_ea as ea  # noqa: E402

hp = ea.hp
import he_pl2_ladder as hl  # noqa: E402
import po  # noqa: E402
from pe import mono  # noqa: E402

Q = flint.fmpq
DMON = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}      # d = r1 . r2
R2MON = {(2, 0, 0): Q(2), (0, 2, 0): Q(2), (0, 0, 2): Q(-1)}           # R^2 = (r1 + r2)^2 = 2 r1^2 + 2 r2^2 - r^2
KS = ["0", "1", "10", "100", "1000", "10000"]


def psi_side(ps):
    """Register the psi-side functions this file needs (after he_ea's own)."""
    psi, L1, u, w = hp.psi_functions(ps.basis, ps.x)
    Ef = Q(Fraction(mp.nstr(ps.E, 58)).numerator, Fraction(mp.nstr(ps.E, 58)).denominator)
    res = hp.fscale(hp.fadd(L1, ps.fns["ea_L2"]), Q(-1, 2))
    res = hp.fadd(res, ps.fns["ea_W"], -1)                    # V psi = -W psi
    res = hp.clean(hp.fadd(res, hp.fscale(psi, Ef), -1))     # (H - E) psi
    rgrad = hp.clean(hp.fadd(hp.fadd(hp.fmulmono(u, mono(2, 0, 0)), hp.fmulmono(hp.fadd(u, w), DMON)),
                             hp.fmulmono(w, mono(0, 2, 0))))
    ps.register()
    hp.register("a_res", res)
    hp.register("a_R2res", hp.clean(hp.fmulmono(res, R2MON)))
    hp.register("a_Rgrad", rgrad)
    hp.register("a_u", hp.clean(u))
    hp.register("a_w", hp.clean(w))
    return psi


def grad_dot(phi):
    """<grad phi|grad psi> / pi^2 = Int (r1^2 U u + r2^2 W w + d (U w + W u)), U = phi_1/r1, W = phi_2/r2."""
    U = hp.clean(hp.fmulmono(hp.fd1(phi), mono(-1, 0, 0)))
    W = hp.clean(hp.fmulmono(hp.fd2(phi), mono(0, -1, 0)))
    fi = hp.fast_integral
    return (fi(U, "a_u", extra={(2, 0, 0): Q(1)}) + fi(W, "a_w", extra={(0, 2, 0): Q(1)})
            + fi(U, "a_w", extra=DMON) + fi(W, "a_u", extra=DMON))


def response_side(ps, prims, bA):
    """delta psi_A on prims (bordered solve, 640 bits) and the ³S-side sums of checks (1), (2), (4), (5)."""
    t0 = time.time()
    bs = ea.Bordered(prims, ps)
    n = bs.n
    rhs = flint.arb_mat(n + 1, 1)
    for i in range(n):
        rhs[i, 0] = flint.arb(mp.nstr(bA[i], ea.DPS))
    sol = bs.M.solve(rhs, nonstop=True)
    c = [sol[i, 0].mid() for i in range(n)]
    lam = sol[n, 0].mid()
    eA = sum((rhs[i, 0] * c[i] for i in range(n)), flint.arb(0)) / bs.norm
    t1 = time.time()
    psi_side(ps)
    fns = [ea.basis_fn(p) for p in prims]
    t = [hp.fast_integral(f, "a_Rgrad") for f in fns]
    r = [hp.fast_integral(f, "a_R2res") for f in fns]
    s = [hp.fast_integral(f, "ea_psi") for f in fns]
    g = [grad_dot(f) for f in fns]
    cm = [mp.mpf(ci.str(60, radius=False)) for ci in c]
    out = {"n": n, "c": c, "lam": mp.mpf(lam.str(60, radius=False)), "EA": eA,
           "s_dot_c": mp.fsum(si * ci for si, ci in zip(s, cm)),
           "Rgrad_dA": mp.fsum(ti * ci for ti, ci in zip(t, cm)),
           "R2res_dA": mp.fsum(ri * ci for ri, ci in zip(r, cm)),
           "grad_dA": mp.fsum(gi * ci for gi, ci in zip(g, cm)),
           "seconds": (round(t1 - t0), round(time.time() - t1))}
    # y: R^2 psi on the response primitives (psi's pair, same order), if it lies in the span
    idx = {ea.key(f): i for i, f in enumerate(prims)}
    y = {}
    inspan = True
    for prim, xv in zip(ps.basis, ps.x):
        for (p, q, sx), v in R2MON.items():
            kk = (prim.a + p, prim.b + q, prim.c + sx, str(prim.alpha), str(prim.beta))
            if kk not in idx:
                inspan = False
                continue
            y[idx[kk]] = y.get(idx[kk], Q(0)) + v * xv
    if inspan:
        yb = mp.fsum(hp._mpf(v) * bA[i] for i, v in y.items())
        ys = mp.fsum(hp._mpf(v) * s[i] for i, v in y.items())
        out.update({"y_b": yb, "y_s": ys})
    return out


def own_residual(ps):
    """max |<phi_j|(H - E) psi>| / pi^2 over psi's own basis (zero for the eigenvector, up to its 60 digits)."""
    return max(abs(hp.fast_integral(ea.basis_fn(p), "a_res")) for p in ps.basis)


def pwave_side(ps, fb, prims, c, ks=KS, prec=320, qpart=False):
    """b, d, H, S on the ³Pᵒ basis fb; rho; T_A,N(k) and the large-k limit."""
    t0 = time.time()
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(fb, ps.basis, ps.x)
    t1 = time.time()
    flint.ctx.prec = 640
    d = po.b_vector(fb, prims, c)
    t2 = time.time()
    idx = {(f.a, f.b, f.c, f.alpha, f.beta): n for n, f in enumerate(fb)}
    rho = [Q(0)] * len(fb)
    for prim, xv in zip(ps.basis, ps.x):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            rho[idx[(h.a, h.b, h.c, h.alpha, h.beta)]] += sgn * xv
    d_rho = sum((d[m] * rho[m] for m in range(len(fb)) if rho[m] != 0), flint.arb(0))
    flint.ctx.prec = prec
    n = len(fb)
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    da = flint.arb_mat([[d[i]] for i in range(n)])
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    Na = flint.arb(mp.nstr(ps.norm, ea.DPS))
    rows = {}
    for kk in ks:
        k = flint.arb(kk)
        M = Ha - (Ea - k) * Sa
        rows[kk] = -2 * (da.transpose() * M.solve(ba))[0, 0] / Na
    lim = -2 * (da.transpose() * Sa.solve(ba))[0, 0] / Na
    out = {"N": n, "rows": rows, "lim": lim, "d_rho": d_rho, "Na": Na,
           "seconds": (round(t1 - t0), round(t2 - t1), round(time.time() - t2))}
    if qpart:
        t3 = time.time()
        c, bq, Qav = q_side(ps, fb)
        out["q_route"] = max(abs(hp._mpf(e) - v) for e, v in zip(b, bq))
        cp = [ci - Qav * hp._mpf(bi) for ci, bi in zip(c, b)]
        ca = flint.arb_mat([[flint.arb(mp.nstr(cp[i], ea.DPS))] for i in range(n)])
        qrows = {}
        for kk in ks:
            k = flint.arb(kk)
            M = Ha - (Ea - k) * Sa
            qrows[kk] = 2 * (ca.transpose() * M.solve(ba))[0, 0] / Na
        out.update({"q_rows": qrows, "q_lim": 2 * (ca.transpose() * Sa.solve(ba))[0, 0] / Na, "Qav": Qav,
                    "q_rho": mp.fsum(cp[m] * hp._mpf(rho[m]) for m in range(n) if rho[m] != 0),
                    "q_seconds": round(time.time() - t3)})
    return out


# ---------------------------------------------------------------------------------------------------------------
# the Q part of P_pwf by parts (a faster route than he_pl1_q.py's)

QMON = {(-1, 0, 0): Q(-ea.Z, 4), (0, -1, 0): Q(-ea.Z, 4), (0, 0, -1): Q(1, 2)}   # Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r)


def div_x1(prim):
    """div (x1 phi) = 3 phi + r1 phi_1 + d phi_2 / r2 (grad = grad1 + grad2; the phi_r terms cancel)."""
    f = hp.prim_fn(prim)
    out = hp.fadd(hp.fscale(f, Q(3)), hp.fmulmono(hp.fd1(f), mono(1, 0, 0)))
    return hp.clean(hp.fadd(out, hp.fmulmono(hp.fmulmono(hp.fd2(f), mono(0, -1, 0)), DMON)))


def by_parts_vector(fb, name):
    """<F_n|grad g> / pi^2 = 2 <x1 phi_n|grad g> / pi^2 = -2 Int div(x1 phi_n) g / pi^2 for an antisymmetric g registered
    as `name` (F_n = x1 phi_n - x2 phi~_n; exchange maps the x2 part onto the x1 part). No surface terms: g ~ 1/r1, 1/r
    at worst, and F vanishes like r1 at the nucleus."""
    return [-2 * hp.fast_integral(div_x1(prim), name) for prim in fb]


def q_side(ps, fb):
    """c_n = <F_n|grad (Q psi)> / pi^2 by parts, <Q>, and the same route with Q -> 1 (b, to compare with po.b_vector)."""
    psi = ps.fns["ea_psi"]
    hp.register("q_psi", hp.clean(hp.fmulmono(psi, QMON)))
    hp.register("q_one", psi)
    Qav = hp.fast_integral(psi, "q_psi") / ps.norm
    return by_parts_vector(fb, "q_psi"), by_parts_vector(fb, "q_one"), Qav


def lap_P(f):
    """(grad1 + grad2)^2 f = div(x1 U) + div(x2 W) = 3 (U + W) + r1 U_1 + r2 W_2 + d (U_2 / r2 + W_1 / r1),
    U = f_1/r1, W = f_2/r2 (div(x1 g) as in div_x1, div(x2 g) by exchange)."""
    U = hp.fmulmono(hp.fd1(f), mono(-1, 0, 0))
    W = hp.fmulmono(hp.fd2(f), mono(0, -1, 0))
    out = hp.fscale(hp.fadd(U, W), Q(3))
    out = hp.fadd(out, hp.fmulmono(hp.fd1(U), mono(1, 0, 0)))
    out = hp.fadd(out, hp.fmulmono(hp.fd2(W), mono(0, 1, 0)))
    inner = hp.fadd(hp.fmulmono(hp.fd2(U), mono(0, -1, 0)), hp.fmulmono(hp.fd1(W), mono(-1, 0, 0)))
    return hp.clean(hp.fadd(out, hp.fmulmono(inner, DMON)))


def a1_q(omega_psi):
    """A1's Q part on psi directly, 2 <grad((Q - <Q>) psi)|grad psi> / N = 2 [-<Q psi|lap_P psi> - <Q> <grad psi|grad psi>] / N
    (by parts; no surface or delta terms: lap_P psi ~ 1/r1, Q psi ~ 1/r1 at the nucleus, so every integral is finite
    term by term). Check: <psi|lap_P psi> = -<grad psi|grad psi> (by parts again, exact in the integrals)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    psi_side(ps)
    psi = ps.fns["ea_psi"]
    hp.register("a_lapP", lap_P(psi))
    gg = grad_dot(psi)
    pl = hp.fast_integral(psi, "a_lapP")
    qpsi = hp.clean(hp.fmulmono(psi, QMON))
    Qav = hp.fast_integral(psi, "ea_psi", extra=QMON) / ps.norm
    qlap = hp.fast_integral(qpsi, "a_lapP")
    A1Q = 2 * (-qlap - Qav * gg) / ps.norm
    print(f"psi S({omega_psi}) N_psi {len(ps.basis)}  ({time.time() - t0:.0f} s)")
    print(f"  <grad psi|grad psi>/N = {mp.nstr(gg / ps.norm, 20)}   <psi|lap_P psi>/N + that = {mp.nstr((pl + gg) / ps.norm, 3)}")
    print(f"  <Q> = {mp.nstr(Qav, 16)}   A1's Q part 2 <grad((Q - <Q>) psi)|grad psi> / N = {mp.nstr(A1Q, 25)}", flush=True)
    return A1Q


def report(ps, rs, pw, label):
    N = ps.norm
    print(f"{label}")
    print(f"  psi S({ps.omega_psi}) N_psi {len(ps.basis)} E {mp.nstr(ps.E, 20)};  response N {rs['n']};"
          f"  ³Pᵒ N {pw['N']};  seconds: response {rs['seconds']}, ³Pᵒ {pw['seconds']}")
    print(f"  E'_A = {rs['EA'].str(15, radius=False)}   lambda = {mp.nstr(rs['lam'], 15)}   s.c = {mp.nstr(rs['s_dot_c'], 3)}")
    dr = mp.mpf(pw["d_rho"].str(50, radius=False))
    print(f"  (1) d.rho = {mp.nstr(dr, 25)}")
    print(f"      -sum c_i t_i = {mp.nstr(-rs['Rgrad_dA'], 25)}   difference {mp.nstr(dr + rs['Rgrad_dA'], 3)}")
    if "y_b" in rs:
        gal = (rs["y_b"] - rs["lam"] * rs["y_s"] + rs["R2res_dA"]) / 2
        closed = (rs["y_b"] - ps.e1 * rs["y_s"]) / 2
        print(f"  (2) Galerkin (1/2)[y.b - lambda y.s + sum c_i r_i] = {mp.nstr(gal, 25)}")
        print(f"      <R.grad psi|dA> = sum c_i t_i               = {mp.nstr(rs['Rgrad_dA'], 25)}"
              f"   difference {mp.nstr(gal - rs['Rgrad_dA'], 3)}")
        print(f"  (4) closed form (1/2)<(H_A - <H_A>) psi|R^2 psi> = {mp.nstr(closed, 16)}"
              f"   minus direct {mp.nstr(closed - rs['Rgrad_dA'], 3)}  (residual term (1/2) sum c_i r_i = "
              f"{mp.nstr(rs['R2res_dA'] / 2, 3)})")
    else:
        print("  (2), (4): R^2 psi is not in the response span (m < omega_psi + 2); not evaluated")
    t0 = pw["rows"]["0"]
    print(f"  (3) T_A,N(0) = {t0.str(16, radius=False)}   2 d.rho / N = {mp.nstr(2 * dr / N, 16)}"
          f"   difference {mp.nstr(mp.mpf(t0.str(30, radius=False)) - 2 * dr / N, 3)}")
    A1d = -2 * rs["grad_dA"] / N
    print(f"  (5) lim k T_A,N = -2 d^T S^-1 b / N = {pw['lim'].str(16, radius=False)}   direct -2 <grad dA|grad psi> / N"
          f" = {mp.nstr(A1d, 16)}")
    for kk in KS[1:]:
        v = pw["rows"][kk]
        print(f"      k {kk:>6s}  T_A,N = {v.str(16, radius=False)}   k T_A,N = {(flint.arb(kk) * v).str(16, radius=False)}")
    if "q_rows" in pw:
        q0 = pw["q_rows"]["0"]
        print(f"  Q part (c by parts, {pw['q_seconds']} s): route with Q -> 1 against po.b_vector, max difference"
              f" {mp.nstr(pw['q_route'], 3)};  <Q> = {mp.nstr(pw['Qav'], 16)}")
        print(f"      T_Q,N(0) = {q0.str(16, radius=False)}   -2 c'.rho / N = 2 <(Q - <Q>) psi|R.grad psi> / N ="
              f" {mp.nstr(-2 * pw['q_rho'] / N, 16)}")
        print(f"      lim k T_Q,N = 2 c'^T S^-1 b / N = {pw['q_lim'].str(16, radius=False)}")
        for kk in KS[1:]:
            v = pw["q_rows"][kk]
            print(f"      k {kk:>6s}  T_Q,N = {v.str(16, radius=False)}   k T_Q,N = {(flint.arb(kk) * v).str(16, radius=False)}")
        print(f"  P_pwf,N(0) = T_A,N(0) + T_Q,N(0) = {(t0 + q0).str(16, radius=False)}")
    sys.stdout.flush()


def small(omega_psi, m, omega):
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(omega_psi)
    prims = list(ea.hylleraas_set(m, "5/2", "4/5", triplet=True))
    bA = ea.b_vector(prims, ps)
    ps.e1 = mp.fsum(hp._mpf(x) * v for x, v in zip(ps.x, ea.b_vector(ps.basis, ps))) / ps.norm
    rs = response_side(ps, prims, bA)
    print(f"  own residual max |<phi_j|(H - E) psi>| = {mp.nstr(own_residual(ps), 3)}")
    fb = po.po_set(omega, "5/2", "4/5") + po.po_set(omega, "4/5", "5/2")
    pw = pwave_side(ps, fb, prims, rs["c"])
    report(ps, rs, pw, f"small: psi S({omega_psi}), response S({m}), ³Pᵒ psi's pair to omega {omega}")
    return ps, rs, pw


def rows(omega_psi, mmax, ladder, ndeep=5, qpart=False):
    mp.mp.dps = ea.DPS
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D5.json")
    with open(path) as fh:
        dd = json.load(fh)
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
    ps = ea.PsiSide(omega_psi)
    ps.e1 = mp.fsum(hp._mpf(x) * bmap[ea.key(f)] for x, f in zip(ps.x, ps.basis)) / ps.norm
    prims = ea.family(mmax, True, ea.DEEP[:ndeep])
    rs = response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
    print(f"  own residual max |<phi_j|(H - E) psi>| = {mp.nstr(own_residual(ps), 3)}", flush=True)
    fb = hl.basis(max(5, omega_psi), ladder, 4, 1, 1)
    pw = pwave_side(ps, fb, prims, rs["c"], qpart=qpart)
    report(ps, rs, pw, f"rows: psi S({omega_psi}), response R({mmax}; 8) + D{ndeep}, ³Pᵒ {ladder} at omega"
                       f" {max(5, omega_psi)}")
    return ps, rs, pw


def qcheck():
    """The Q-part vector by parts against he_pl1_q.py's direct route (psi = S(1), S(2) on psi's pair in both orders
    plus a steep pair), and with Q -> 1 against R3c's exact b."""
    import he_pl1_q as PQ
    for om_psi, om in [(1, 1), (2, 2)]:
        mp.mp.dps = ea.DPS
        t = time.time()
        ps = ea.PsiSide(om_psi)
        ps.register()
        fb = po.po_set(om, "5/2", "4/5") + po.po_set(om, "4/5", "5/2") + po.po_set(2, "640", "4/5", max_a=1, max_c=1)
        c, bq, Qav = q_side(ps, fb)
        bex = po.b_vector(fb, ps.basis, ps.x)
        t1 = time.time()
        mp.mp.dps = PQ.P.DPS
        c_slow = PQ.vector(fb, PQ.source_function(PQ.P.fmulmono(ps.fns["ea_psi"], PQ.QMON)))
        t2 = time.time()
        print(om_psi, om, len(fb), "b route err", mp.nstr(max(abs(hp._mpf(e) - v) for e, v in zip(bex, bq)), 3),
              "c fast - slow", mp.nstr(max(abs(a - b) for a, b in zip(c, c_slow)), 3),
              "max|c|", mp.nstr(max(abs(a) for a in c), 5), "Qav", mp.nstr(Qav, 15), f"fast {t1 - t:.1f}s slow {t2 - t1:.1f}s")


if __name__ == "__main__":
    if sys.argv[1] == "qcheck":
        qcheck()
    elif sys.argv[1] == "a1q":
        for om in sys.argv[2:]:
            a1_q(int(om))
    elif sys.argv[1] == "small":
        small(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif sys.argv[1] == "rows":
        rows(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], int(sys.argv[5]) if len(sys.argv) > 5 else 5,
             qpart="q" in sys.argv[6:])
