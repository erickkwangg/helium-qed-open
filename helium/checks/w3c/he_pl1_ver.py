"""W3c run 25: P_ver for helium 2³S, the second regularized part of E_L1's integrand (YPP18 arXiv:1808.00806v3, source
lines 383 to 401; NOTES.md sections 33, 35 and 36). Blind to the lead. No integral over k and no value of E_L1.

    P_ver(k) = <chi| H_B - 2 k Q_B - k^2/2 - <H_B> |chi> - 2 <P psi|Q_B|chi> - k <P psi|chi> - (1/2) <P^2>,
    chi = G P psi,  G = (E - H - k)^-1,  Q_B = -E/2 + Q,  Q = -(Z/4)(1/r1 + 1/r2) + 1/(2 r),
    H_B = -(1/2)(E - V)(E - 1/r) + (1/4) lap1 lap2 - (Z/4) sum_a p_a (1/r1 + 1/r2) p_a - (1/2) p1 B p2,
    B^ij = d^ij / r + r^i r^j / r^3   (he_pl1_ops.py checks identity (B) behind it in SymPy; hyd_pl1_ver.py the printed
    P_ver on hydrogen 1s at every k).

With chi = i X, X = sum_m x_m F_m on R3c's ³Pᵒ basis (po.py, F_m = x1 phi_m - x2 phi~_m) and [H - (E - k) S] x = b,
b_m = <F_m|grad psi> / pi^2 (grad = grad1 + grad2), this is

    P_ver,N(k) = [x^T (HB - 2 k QB - (k^2/2 + <H_B>) S) x + 2 q^T x + k b^T x] / N - (1/2) <P^2>,
    q_m = <F_m|Q_B|grad psi> / pi^2,  N = <psi|psi> / pi^2,

(<P psi|Q_B|chi> = -q^T x and <P psi|chi> = -b^T x, since P psi = -i grad psi). At k = 0, for an exact eigenstate,
G(0) P psi = -i R psi (R = r1 + r2), so the closed form is (NOTES.md section 33, item 4)

    P_ver(0) = [<R psi|H_B|R psi> - <H_B> <R psi|R psi> - 2 <R psi|Q_B|grad psi>] / N - (1/2) <P^2>.

Run 24 predicts it from P_L1(0) - P_pwf(0) (NOTES.md section 35): about +0.2484 on psi = S(7), +0.2487 on S(8).

The forms. A ³Pᵒ vector function is V^j = x1^j A + x2^j B (A, B scalar functions of r1, r2, r; he_pl2's function
dicts). Matrix elements are summed over the Cartesian component j, as in po.py. With r = x1 - x2, d = x1 . x2,
G_11 = r1^2, G_22 = r2^2, G_12 = d, rho_1 = r . x1 = r1^2 - d, rho_2 = r . x2 = d - r2^2, and for electron e the partials
g_e = dg/dr_e, g_r = dg/dr (Hylleraas coordinates):

    d_{e i} V^j = delta_ij S + sum_a x_a^j [x_e^i P_a / r_e + s_e r^i Z_a / r],
    S = A (e = 1) or B (e = 2),  P_a = d(V_a)/dr_e,  Z_a = d(V_a)/dr,  s_1 = +1, s_2 = -1  (V_1 = A, V_2 = B).

  * mult(V, V', M) = Int M [G_11 A A' + G_12 (A B' + B A') + G_22 B B'].
  * grad form, same derivative index: sum_ij Int w d_{e i} V^j d_{e' i} V'^j = Int w {3 S S'
      + S sum_c [G_{c e'} P'_c / r_e' + s_e' rho_c Z'_c / r] + S' sum_a [G_{a e} P_a / r_e + s_e rho_a Z_a / r]
      + sum_ac G_ac [G_{e e'} P_a P'_c / (r_e r_e') + s_e' rho_e P_a Z'_c / (r_e r) + s_e rho_e' Z_a P'_c / (r r_e')
                     + s_e s_e' Z_a Z'_c]}.
    The kinetic energy is (1/2) of the sum of e = e' = 1 and 2 (a check against po.py's H), the Q-like terms of H_B
    take w = 1/r1 + 1/r2, the first Breit part e = 1, e' = 2, w = 1/r.
  * the second Breit part, sum_j (r . grad1 V^j)(r . grad2 V'^j) / r^3. With r . grad_1 V^j = sum_a x_a^j Y_a,
    Y_a = sigma_a S + rho_1 P_a / r1 + r Z_a, and r . grad_2 V'^j = sum_c x_c^j Y'_c, Y'_c = sigma_c S' + rho_2 P'_c / r2
    - r Z'_c (sigma = (1, -1), from r^j = x1^j - x2^j), and sum_a sigma_a G_ac = rho_c, sum sigma sigma G = r^2:
        sum_ac G_ac Y_a Y'_c / r^3 = S S' / r + S sum_c [rho_c rho_2 P'_c / (r2 r^3) - rho_c Z'_c / r^2]
            + S' sum_a [rho_a rho_1 P_a / (r1 r^3) + rho_a Z_a / r^2]
            + sum_ac G_ac [rho_1 rho_2 P_a P'_c / (r1 r2 r^3) - rho_1 P_a Z'_c / (r1 r^2) + rho_2 Z_a P'_c / (r2 r^2) - Z_a Z'_c / r].
    Grouped this way no monomial has r^-3 except through rho_x rho_y / r^3 = Dl^2 / (4 r^3) + REM_xy (Dl = r1^2 - r2^2;
    REM_11 = Dl/(2r) + r/4, REM_12 = -r/4, REM_22 = -Dl/(2r) + r/4), and Dl^2 / r^3 is he_pl2's e = 2 kernel.
  * lap form (1/4) <lap1 V|lap2 V'> (by parts; no delta term, since lap2 V' has its 1/r part times a function that
    vanishes at r = 0 when V' is antisymmetric under exchange): lap1 V = x1 L_1 + x2 L_2, L_1 = lap1 A + 2 A_1 / r1
    + 2 A_r / r, L_2 = lap1 B - 2 A_r / r; lap2 V' = x1 L'_1 + x2 L'_2, L'_1 = lap2 A' - 2 B'_r / r,
    L'_2 = lap2 B' + 2 B'_2 / r2 + 2 B'_r / r; then Int [G_11 L_1 L'_1 + G_12 (L_1 L'_2 + L_2 L'_1) + G_22 L_2 L'_2].
Every integral then has r1^-2, r2^-2 or r^-2 at worst (he_pl2.integral with he_pl3_sub's closed forms), or the e = 2
kernel with r^-3. The scalar <psi|H_B|psi> uses the same pieces for a scalar (|grad1 psi|^2 = psi_1^2 + psi_r^2
+ 2 rho_1 psi_1 psi_r / (r1 r), and so on). Every number this file prints is an estimate on a finite basis, except
the checks, which compare two routes to the same exact quantity.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ver.py k0 OMEGA_PSI ...   (the closed form P_ver(0) on psi)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ver.py guard OMEGA_PSI ...   (T_A(0) + T_Q(0) + P_ver(0), all
          closed forms, against P_L1(0); needs the stored source vector he_ea_rows/b_psiOMEGA_PSI_R10_8_D5.json)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ver.py check OMEGA_PSI OMEGA   (the code checks on a small
          ³Pᵒ basis: kinetic part against po.py's H, overlap, the symmetry of each H_B part; then P_ver,N(k) there)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ver.py basis OMEGA_PSI OMEGA [WORKERS]   (P_ver,N(k) on psi's
          pair in both orders to OMEGA, matrices in parallel; then P_pwf,N(0) on the same basis with he_pl1_a.py and the
          k = 0 guard; the last part needs the stored source vector, as for guard)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_ver.py timing   (cost per matrix element on rule HE-E2's half basis)
"""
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
import po  # noqa: E402
from pe import mono, mul  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)
Z = ea.Z
ONE = {(0, 0, 0): Q(1)}
DMON = {(2, 0, 0): HALF, (0, 2, 0): HALF, (0, 0, 2): -HALF}                 # d = r1 . r2
G = {(1, 1): {(2, 0, 0): Q(1)}, (2, 2): {(0, 2, 0): Q(1)}, (1, 2): DMON, (2, 1): DMON}
RHO = {1: {(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): HALF},              # r . x1 = r1^2 - d
       2: {(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): -HALF}}             # r . x2 = d - r2^2
REM = {(1, 1): {(2, 0, -1): HALF, (0, 2, -1): -HALF, (0, 0, 1): Q(1, 4)},
       (1, 2): {(0, 0, 1): Q(-1, 4)},
       (2, 2): {(2, 0, -1): -HALF, (0, 2, -1): HALF, (0, 0, 1): Q(1, 4)}}
REM[(2, 1)] = REM[(1, 2)]
QUARTER = {(0, 0, 0): Q(1, 4)}
INV = {1: mono(-1, 0, 0), 2: mono(0, -1, 0)}
RM1, RP1, RM2 = mono(0, 0, -1), mono(0, 0, 1), mono(0, 0, -2)
F12 = {(-1, 0, 0): Q(1), (0, -1, 0): Q(1)}                                    # 1/r1 + 1/r2
SIGMA = {1: 1, 2: -1}


def fq(x, digits=58):
    fr = Fraction(mp.nstr(x, digits))
    return Q(fr.numerator, fr.denominator)


def mults(E):
    """(E - V)(E - 1/r) and Q_B as monomial dicts (E an fmpq)."""
    emv = {(0, 0, 0): E, (-1, 0, 0): Q(Z), (0, -1, 0): Q(Z), (0, 0, -1): Q(-1)}
    em1 = {(0, 0, 0): E, (0, 0, -1): Q(-1)}
    qb = {(0, 0, 0): -E / 2, (-1, 0, 0): Q(-Z, 4), (0, -1, 0): Q(-Z, 4), (0, 0, -1): HALF}
    return mul(emv, em1), qb


CTX = flint.fmpq_mpoly_ctx.get(("x", "y", "z"), "lex")
SH = 6                                     # exponent shift per factor (no monomial here has a power below -6)


def _poly(m):
    return CTX.from_dict({(p + SH, q + SH, s + SH): v for (p, q, s), v in m.items() if v != 0})


def integ(f, g, extra=None, e=0):
    """Int f g [extra] [Dl^2 / r^3 if e == 2] / pi^2, as he_pl2.pair_integral, with the monomial products done exactly
    by flint's polynomial multiplication (the same sums, much faster)."""
    if not f or not g:
        return mp.mpf(0)
    gp = {key: _poly(m) for key, m in g.items() if any(v != 0 for v in m.values())}
    pe = _poly(extra) if extra is not None else None
    sh = 3 * SH if extra is not None else 2 * SH
    tot = mp.mpf(0)
    for (fa, fb), fm in f.items():
        if not any(v != 0 for v in fm.values()):
            continue
        pf = _poly(fm)
        if pe is not None:
            pf = pf * pe
        for (ga, gb), pg in gp.items():
            A, B = str(fa + ga), str(fb + gb)
            for (i, j, k), v in (pf * pg).to_dict().items():
                if v == 0:
                    continue
                i, j, k = int(i) - sh, int(j) - sh, int(k) - sh
                tot += hp._mpf(v) * (hp.integral(i, j, k - 3, 2, A, B) if e == 2 else hp.integral(i, j, k, 0, A, B))
    return tot


def mm(*ds):
    out = ONE
    for d in ds:
        out = mul(out, d)
    return out


class Vec:
    """V^j = x1^j A + x2^j B with its partials."""

    def __init__(self, A, B):
        self.V = {1: hp.clean(A), 2: hp.clean(B)}
        self.d = {1: {a: hp.clean(hp.fd1(self.V[a])) for a in (1, 2)},
                  2: {a: hp.clean(hp.fd2(self.V[a])) for a in (1, 2)}}
        self.Zr = {a: hp.clean(hp.fdr(self.V[a])) for a in (1, 2)}

    def S(self, e):
        return self.V[e]


def mult(V, W, M):
    tot = mp.mpf(0)
    for a in (1, 2):
        for c in (1, 2):
            tot += integ(V.V[a], W.V[c], mul(M, G[(a, c)]))
    return tot


def grad_form(V, e, W, f, w):
    """sum_ij Int w d_{e i} V^j d_{f i} W^j (same derivative index i)."""
    se, sf = (1 if e == 1 else -1), (1 if f == 1 else -1)
    S, S2 = V.S(e), W.S(f)
    tot = 3 * integ(S, S2, w)
    for c in (1, 2):
        tot += integ(S, W.d[f][c], mm(w, G[(c, f)], INV[f]))
        tot += sf * integ(S, W.Zr[c], mm(w, RHO[c], RM1))
    for a in (1, 2):
        tot += integ(S2, V.d[e][a], mm(w, G[(a, e)], INV[e]))
        tot += se * integ(S2, V.Zr[a], mm(w, RHO[a], RM1))
    for a in (1, 2):
        for c in (1, 2):
            g = mul(w, G[(a, c)])
            tot += integ(V.d[e][a], W.d[f][c], mm(g, G[(e, f)], INV[e], INV[f]))
            tot += sf * integ(V.d[e][a], W.Zr[c], mm(g, RHO[e], INV[e], RM1))
            tot += se * integ(V.Zr[a], W.d[f][c], mm(g, RHO[f], INV[f], RM1))
            tot += se * sf * integ(V.Zr[a], W.Zr[c], g)
    return tot


def rho_rho(f, g, x, y, extra):
    """Int f g extra rho_x rho_y / r^3 = Int f g extra [Dl^2 / (4 r^3) + REM_xy]."""
    return integ(f, g, mul(extra, QUARTER), e=2) + integ(f, g, mul(extra, REM[(x, y)]))


def breit2(V, W):
    """sum_j Int (r . grad1 V^j)(r . grad2 W^j) / r^3 (grouped as in the docstring)."""
    S, S2 = V.S(1), W.S(2)
    tot = integ(S, S2, RM1)
    for c in (1, 2):
        tot += rho_rho(S, W.d[2][c], c, 2, INV[2])
        tot -= integ(S, W.Zr[c], mul(RHO[c], RM2))
    for a in (1, 2):
        tot += rho_rho(S2, V.d[1][a], a, 1, INV[1])
        tot += integ(S2, V.Zr[a], mul(RHO[a], RM2))
    for a in (1, 2):
        for c in (1, 2):
            g = G[(a, c)]
            tot += rho_rho(V.d[1][a], W.d[2][c], 1, 2, mm(g, INV[1], INV[2]))
            tot -= integ(V.d[1][a], W.Zr[c], mm(g, RHO[1], INV[1], RM2))
            tot += integ(V.Zr[a], W.d[2][c], mm(g, RHO[2], INV[2], RM2))
            tot -= integ(V.Zr[a], W.Zr[c], mul(g, RM1))
    return tot


def breit(V, W):
    """<grad1 V| B |grad2 W> = sum Int d_{1i} V^j B^ik d_{2k} W^j."""
    return grad_form(V, 1, W, 2, RM1) + breit2(V, W)


def lap_parts(V):
    """lap1 V = x1 L_1 + x2 L_2 and lap2 V = x1 L'_1 + x2 L'_2."""
    A, B = V.V[1], V.V[2]
    L1 = hp.fadd(hp.fadd(hp.lap1(A), hp.fmulmono(V.d[1][1], INV[1]), 2), hp.fmulmono(V.Zr[1], RM1), 2)
    L2 = hp.fadd(hp.lap1(B), hp.fmulmono(V.Zr[1], RM1), -2)
    M1 = hp.fadd(ea.lap2(A), hp.fmulmono(V.Zr[2], RM1), -2)
    M2 = hp.fadd(hp.fadd(ea.lap2(B), hp.fmulmono(V.d[2][2], INV[2]), 2), hp.fmulmono(V.Zr[2], RM1), 2)
    return (hp.clean(L1), hp.clean(L2)), (hp.clean(M1), hp.clean(M2))


def vec_dot(X, Y, extra=ONE):
    """Int [G_11 X1 Y1 + G_12 (X1 Y2 + X2 Y1) + G_22 X2 Y2] extra for pairs of scalar functions."""
    tot = mp.mpf(0)
    for a in (1, 2):
        for c in (1, 2):
            tot += integ(X[a - 1], Y[c - 1], mul(extra, G[(a, c)]))
    return tot


def lap_form(V, W):
    """<lap1 V|lap2 W>."""
    L, _ = lap_parts(V)
    _, M = lap_parts(W)
    return vec_dot(L, M)


def hb_form(V, W, E, parts=False):
    """<V|H_B|W> / pi^2."""
    MU, _ = mults(E)
    p = {"mult": -HALF_MP * mult(V, W, MU),
         "lap": lap_form(V, W) / 4,
         "pfp": -mp.mpf(Z) / 4 * (grad_form(V, 1, W, 1, F12) + grad_form(V, 2, W, 2, F12)),
         "breit": -breit(V, W) / 2}
    return p if parts else mp.fsum(p.values())


HALF_MP = mp.mpf(1) / 2


# ---------------------------------------------------------------------------------------------------------------
# scalar <psi|H_B|psi>

def hb_scalar(psi, E):
    MU, _ = mults(E)
    p1, p2, pr = hp.clean(hp.fd1(psi)), hp.clean(hp.fd2(psi)), hp.clean(hp.fdr(psi))
    mult_ = integ(psi, psi, MU)
    lap = integ(hp.clean(hp.lap1(psi)), hp.clean(ea.lap2(psi)))
    g11 = integ(p1, p1, F12) + integ(pr, pr, F12) + 2 * integ(p1, pr, mm(F12, RHO[1], INV[1], RM1))
    g22 = integ(p2, p2, F12) + integ(pr, pr, F12) - 2 * integ(p2, pr, mm(F12, RHO[2], INV[2], RM1))
    # grad1 psi . B . grad2 psi
    b1 = (integ(p1, p2, mm(DMON, INV[1], INV[2], RM1)) - integ(p1, pr, mm(RHO[1], INV[1], RM2))
          + integ(pr, p2, mm(RHO[2], INV[2], RM2)) - integ(pr, pr, RM1))
    b2 = (rho_rho(p1, p2, 1, 2, mm(INV[1], INV[2])) - integ(p1, pr, mm(RHO[1], INV[1], RM2))
          + integ(pr, p2, mm(RHO[2], INV[2], RM2)) - integ(pr, pr, RM1))
    parts = {"mult": -mult_ / 2, "lap": lap / 4, "pfp": -mp.mpf(Z) / 4 * (g11 + g22), "breit": -(b1 + b2) / 2,
             "g11_minus_g22": g11 - g22}
    return parts


# ---------------------------------------------------------------------------------------------------------------

def psi_vectors(ps):
    psi = ps.psi
    u = hp.clean(hp.fmulmono(hp.fd1(psi), mono(-1, 0, 0)))
    w = hp.clean(hp.fmulmono(hp.fd2(psi), mono(0, -1, 0)))
    return Vec(psi, psi), Vec(u, w)            # R psi = x1 psi + x2 psi;  grad psi = x1 u + x2 w


def k0(omega_psi):
    """The closed form P_ver(0) on psi = S(omega_psi), with its parts."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    E = fq(ps.E)
    N = ps.norm
    hs = hb_scalar(ps.psi, E)
    HB = mp.fsum(v for k, v in hs.items() if k != "g11_minus_g22") / N
    HA = None
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R10_8_D5.json")
    if os.path.exists(path):
        import json
        dd = json.load(open(path))
        bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
        HA = mp.fsum(hp._mpf(x) * bmap[ea.key(f)] for x, f in zip(ps.x, ps.basis)) / N
    t1 = time.time()
    Rv, Gv = psi_vectors(ps)
    _, QB = mults(E)
    nRR = mult(Rv, Rv, ONE)
    p2 = mult(Gv, Gv, ONE) / N
    qbR = mult(Rv, Gv, QB)
    hbp = hb_form(Rv, Rv, E, parts=True)
    hbRR = mp.fsum(hbp.values())
    t2 = time.time()
    ver0 = (hbRR - HB * nRR - 2 * qbR) / N - p2 / 2
    print(f"psi S({omega_psi}) N_psi {len(ps.basis)} E {mp.nstr(ps.E, 18)}  ({t1 - t0:.0f} s scalar, {t2 - t1:.0f} s vector)")
    print(f"  <H_B> = {mp.nstr(HB, 16)}   parts: " + ", ".join(f"{k} {mp.nstr(v / N, 12)}" for k, v in hs.items()))
    if HA is not None:
        print(f"  <H_A> (he_ea's source vector, stored) = {mp.nstr(HA, 16)}   <H_B> - <H_A> = {mp.nstr(HB - HA, 3)}")
    print(f"  <P^2> = {mp.nstr(p2, 16)}   <R psi|R psi>/N = {mp.nstr(nRR / N, 16)}   <R psi|Q_B|grad psi>/N = {mp.nstr(qbR / N, 16)}")
    print("  <R psi|H_B|R psi>/N = " + mp.nstr(hbRR / N, 16) + "   parts: "
          + ", ".join(f"{k} {mp.nstr(v / N, 12)}" for k, v in hbp.items()))
    print(f"  P_ver(0) closed form = {mp.nstr(ver0, 16)}", flush=True)
    return {"HB": HB, "p2": p2, "nRR": nRR / N, "qbR": qbR / N, "hbRR": hbRR / N, "ver0": ver0}


def basis_vec(prim):
    """F = x1 phi - x2 phi~ (R3c's ³Pᵒ function, sign = -1) as a Vec."""
    return Vec(hp.prim_fn(prim), hp.fscale(hp.prim_fn(prim.swapped()), -1))


KS = ["0", "1", "10", "100", "1000", "10000"]


def clear_value_caches():
    """Empty every cache of mpf (or arb) values that this file's integrals go through: he_pl2's integral, quad_I and
    contracted, he_pl3_sub's quad_exact_first, he_ea's J table, this file's Q_B matrices, and those of he_pl1_hb and
    he_pl1_fast if they are loaded. None of them is keyed by the working precision, so in one process values cached at
    he_pl2's DPS = 40 by another caller are reused here at ea.DPS = 50. W3c run 28: CI ran tests/test_w3c_he_pl2.py
    before tests/test_w3c_pl1_ver.py in one process, and the exact kinetic check below missed by 6.7e-40 instead of
    3e-46. The exact tables (he_pl2._tables, he_pl2._W) hold rationals and are kept."""
    for f in (hp.integral, hp.quad_I, hp.contracted, ea.hs.quad_exact_first, ea.hs._REAL_QUAD):
        if hasattr(f, "cache_clear"):
            f.cache_clear()
    ea._JC.clear()
    _QBM.clear()
    hb = sys.modules.get("he_pl1_hb")
    if hb is not None:
        hb.clear_caches()
    fast = sys.modules.get("he_pl1_fast")
    if fast is not None:
        fast._IC.clear()


def check(omega_psi, omega):
    """Code checks on psi's pair in both orders, full to omega (it holds R psi exactly), and P_ver,N(k) there. It starts
    from empty value caches (clear_value_caches), so that it compares at ea.DPS digits whatever ran before it."""
    clear_value_caches()
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    E = fq(ps.E)
    N = ps.norm
    fb = po.po_set(omega, "5/2", "4/5") + po.po_set(omega, "4/5", "5/2")
    n = len(fb)
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1)
    b = po.b_vector(fb, ps.basis, ps.x)
    vecs = [basis_vec(f) for f in fb]
    MU, QB = mults(E)
    VPOT = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1)}
    _, Gv = psi_vectors(ps)
    names = ("mult", "lap", "pfp", "breit")
    P = {k: mp.matrix(n, n) for k in names}
    errT = errS = mp.mpf(0)
    for i in range(n):
        for j in range(n):
            p = hb_form(vecs[i], vecs[j], E, parts=True)
            for k in names:
                P[k][i, j] = p[k]
            if j >= i:
                kin = (grad_form(vecs[i], 1, vecs[j], 1, ONE) + grad_form(vecs[i], 2, vecs[j], 2, ONE)) / 2
                errT = max(errT, abs(kin + mult(vecs[i], vecs[j], VPOT) - hp._mpf(H[i, j])))
                errS = max(errS, abs(mult(vecs[i], vecs[j], ONE) - hp._mpf(S[i, j])))
    t1 = time.time()
    print(f"check: psi S({omega_psi}) (N_psi {len(ps.basis)}), ³Pᵒ psi's pair in both orders to omega {omega}: N {n}"
          f"  ({t1 - t0:.0f} s)")
    print(f"  kinetic (1/2) sum_e <grad_e F|grad_e F'> + <F|V|F'> against po.py's exact H: max difference {mp.nstr(errT, 3)}")
    print(f"  overlap mult(F, F', 1) against po.py's exact S: max difference {mp.nstr(errS, 3)}")
    for k in names:
        m = P[k]
        asym = max(abs(m[i, j] - m[j, i]) for i in range(n) for j in range(n))
        print(f"  H_B part {k:6s}: max |M - M^T| = {mp.nstr(asym, 3)}   max |M| = {mp.nstr(max(abs(m[i, j]) for i in range(n) for j in range(n)), 5)}")
    HB = P["mult"] + P["lap"] + P["pfp"] + P["breit"]
    hs = hb_scalar(ps.psi, E)
    HBav = mp.fsum(v for k, v in hs.items() if k != "g11_minus_g22") / N
    q = [mult(v, Gv, QB) for v in vecs]
    p2 = mult(Gv, Gv, ONE) / N
    # R psi = sum rho_m F_m exactly
    idx = {(f.a, f.b, f.c, f.alpha, f.beta): m for m, f in enumerate(fb)}
    rho = [mp.mpf(0)] * n
    for prim, xv in zip(ps.basis, ps.x):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            rho[idx[(h.a, h.b, h.c, h.alpha, h.beta)]] += sgn * hp._mpf(xv)
    Sm = mp.matrix([[hp._mpf(S[i, j]) for j in range(n)] for i in range(n)])
    Hm = mp.matrix([[hp._mpf(H[i, j]) for j in range(n)] for i in range(n)])
    bm = mp.matrix([hp._mpf(x) for x in b])
    qm = mp.matrix(q)
    rv = mp.matrix(rho)
    quad = lambda M, x: (x.T * M * x)[0, 0]                       # noqa: E731
    closed_basis = (quad(HB, rv) - HBav * quad(Sm, rv) - 2 * (qm.T * rv)[0, 0]) / N - p2 / 2
    print(f"  <H_B> = {mp.nstr(HBav, 16)}   <P^2> = {mp.nstr(p2, 16)}   b^T S^-1 b / N = "
          f"{mp.nstr((bm.T * mp.lu_solve(Sm, bm))[0, 0] / N, 16)}")
    print(f"  closed form with R psi = sum rho_m F_m: {mp.nstr(closed_basis, 20)}")
    Ek = mp.mpf(ps.E)
    out = {"errT": errT, "errS": errS, "closed_basis": closed_basis, "p2": p2,
           "asym": {k: max(abs(P[k][i, j] - P[k][j, i]) for i in range(n) for j in range(n)) for k in names},
           "bSb": (bm.T * mp.lu_solve(Sm, bm))[0, 0] / N, "rows": {}}
    for kk in KS:
        k = mp.mpf(kk)
        x = mp.lu_solve(Hm - (Ek - k) * Sm, bm)
        M = HB - 2 * k * QBm(vecs, QB, n) - (k * k / 2 + HBav) * Sm
        val = (quad(M, x) + 2 * (qm.T * x)[0, 0] + k * (bm.T * x)[0, 0]) / N - p2 / 2
        out["rows"][kk] = val
        print(f"  k {kk:>6s}  P_ver,N = {mp.nstr(val, 16)}   k P_ver,N = {mp.nstr(k * val if k else val, 16)}"
              + (f"   x + rho max {mp.nstr(max(abs(x[m] + rho[m]) for m in range(n)), 3)}" if k == 0 else ""), flush=True)
    print(f"  total {time.time() - t0:.0f} s")
    return out


_QBM = {}


def QBm(vecs, QB, n):
    key = id(vecs)
    if key not in _QBM:
        m = mp.matrix(n, n)
        for i in range(n):
            for j in range(i, n):
                m[i, j] = m[j, i] = mult(vecs[i], vecs[j], QB)
        _QBM[key] = m
    return _QBM[key]


def guard(omega_psi):
    """All three k = 0 closed forms on one psi (estimates): T_A(0) = -2 <R.grad psi|delta psi_A> / N (he_pl1_a's
    response side, delta psi_A on R(10; 8) + D5 with the stored source vector), T_Q(0) = 2 <(Q - <Q>) psi|R.grad psi> / N,
    P_ver(0) (k0 above), against P_L1(0) = -(5/4) <p1^2 + p2^2> - 2 <1/r> = -(5/2)(E - <V>) - 2 <1/r> on the same psi."""
    import json
    import he_pl1_a as pa
    mp.mp.dps = ea.DPS
    t0 = time.time()
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R10_8_D5.json")
    dd = json.load(open(path))
    bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
    ps = ea.PsiSide(omega_psi)
    N = ps.norm
    ps.e1 = mp.fsum(hp._mpf(x) * bmap[ea.key(f)] for x, f in zip(ps.x, ps.basis)) / N
    prims = ea.family(10, True, ea.DEEP[:5])
    rs = pa.response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
    TA = -2 * rs["Rgrad_dA"] / N
    psi = ps.fns["ea_psi"]
    Qav = hp.fast_integral(psi, "ea_psi", extra=pa.QMON) / N
    TQ = 2 * (hp.fast_integral(hp.clean(hp.fmulmono(psi, pa.QMON)), "a_Rgrad") - Qav * hp.fast_integral(psi, "a_Rgrad")) / N
    VPOT = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1)}
    Vav = integ(ps.psi, ps.psi, VPOT) / N
    rm1 = integ(ps.psi, ps.psi, RM1) / N
    PL1 = -mp.mpf(5) / 2 * (ps.E - Vav) - 2 * rm1
    t1 = time.time()
    print(f"guard: psi S({omega_psi}); response R(10; 8) + D5 (N {rs['n']}), E'_A = {rs['EA'].str(13, radius=False)}  ({t1 - t0:.0f} s)")
    ver = k0(omega_psi)
    tot = TA + TQ + ver["ver0"]
    print(f"  T_A(0) = {mp.nstr(TA, 13)}   T_Q(0) = {mp.nstr(TQ, 13)}   P_ver(0) = {mp.nstr(ver['ver0'], 13)}")
    print(f"  sum = {mp.nstr(tot, 13)}   P_L1(0) = {mp.nstr(PL1, 15)}   sum - P_L1(0) = {mp.nstr(tot - PL1, 4)}", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# P_ver,N(k) on a ³Pᵒ basis, matrices built in parallel (fork; each worker takes every WORKERS-th row, j >= i)

_W = {}


def _row_worker(rows_idx):
    vecs, E, QB = _W["vecs"], _W["E"], _W["QB"]
    n = len(vecs)
    out = []
    for i in rows_idx:
        for j in range(i, n):
            out.append((i, j, mp.nstr(hb_form(vecs[i], vecs[j], E), ea.DPS + 5), mp.nstr(mult(vecs[i], vecs[j], QB), ea.DPS + 5)))
    return out


def on_basis(omega_psi, fb, label, workers=4, ks=KS, prec=320, pwf=True, matrices=None):
    """P_ver,N(k) at ks on the ³Pᵒ basis fb, and (pwf) P_pwf,N(0) on the same basis with he_pl1_a (delta psi_A on
    R(10; 8) + D5, stored source vector), so that the k = 0 rows can be tested against P_L1(0). `matrices`, if given,
    builds H_B and Q_B instead of the row workers below (run 26: he_pl1_hb.build, fb, vecs, E, QB, workers)."""
    import json
    import multiprocessing as mpc
    import he_pl1_a as pa
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    E = fq(ps.E)
    N = ps.norm
    n = len(fb)
    vecs = [basis_vec(f) for f in fb]
    _, QB = mults(E)
    if matrices is not None:
        HB, QBm_ = matrices(fb, vecs, E, QB, workers)
    else:
        _W.update({"vecs": vecs, "E": E, "QB": QB})
        HB = mp.matrix(n, n)
        QBm_ = mp.matrix(n, n)
        with mpc.get_context("fork").Pool(workers) as pool:
            for part in pool.imap_unordered(_row_worker, [list(range(w, n, workers)) for w in range(workers)]):
                for i, j, h, qv in part:
                    HB[i, j] = HB[j, i] = mp.mpf(h)
                    QBm_[i, j] = QBm_[j, i] = mp.mpf(qv)
    t1 = time.time()
    hs = hb_scalar(ps.psi, E)
    HBav = mp.fsum(v for k, v in hs.items() if k != "g11_minus_g22") / N
    _, Gv = psi_vectors(ps)
    q = [mult(v, Gv, QB) for v in vecs]
    p2 = mult(Gv, Gv, ONE) / N
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(fb, ps.basis, ps.x)
    t2 = time.time()
    flint.ctx.prec = prec
    arb = lambda x: flint.arb(mp.nstr(x, ea.DPS + 5))                      # noqa: E731
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    HBa = flint.arb_mat([[arb(HB[i, j]) for j in range(n)] for i in range(n)])
    QBa = flint.arb_mat([[arb(QBm_[i, j]) for j in range(n)] for i in range(n)])
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    qa = flint.arb_mat([[arb(q[i])] for i in range(n)])
    Na, HBava, p2a = arb(N), arb(HBav), arb(p2)
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    bSb = (ba.transpose() * Sa.solve(ba))[0, 0] / Na
    rows = {}
    for kk in ks:
        k = flint.arb(kk)
        x = (Ha - (Ea - k) * Sa).solve(ba)
        M = HBa - 2 * k * QBa - (k * k / 2 + HBava) * Sa
        quadv = (x.transpose() * M * x)[0, 0]
        rows[kk] = (quadv + 2 * (qa.transpose() * x)[0, 0] + k * (ba.transpose() * x)[0, 0]) / Na - p2a / 2
    t3 = time.time()
    print(f"{label}: psi S({omega_psi}) N_psi {len(ps.basis)}; ³Pᵒ N {n}; seconds: matrices {t1 - t0:.0f} ({workers} workers),"
          f" vectors and po {t2 - t1:.0f}, solves {t3 - t2:.0f}")
    print(f"  <H_B> = {mp.nstr(HBav, 16)}   <P^2> = {mp.nstr(p2, 16)}   b^T S^-1 b / N = {bSb.str(16, radius=False)}"
          f"   (1/2)(b^T S^-1 b / N - <P^2>) = {(bSb - p2a).str(5, radius=False)} / 2")
    for kk in ks:
        v = rows[kk]
        kv = v if kk == "0" else flint.arb(kk) * v
        print(f"  k {kk:>6s}  P_ver,N = {v.str(16, radius=False)}   k P_ver,N = {kv.str(16, radius=False)}", flush=True)
    out = {"rows": rows, "bSb": bSb, "p2": p2, "HB": HBav}
    if pwf:
        path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R10_8_D5.json")
        dd = json.load(open(path))
        bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(dd["keys"], dd["b"])}
        ps.e1 = mp.fsum(hp._mpf(x) * bmap[ea.key(f)] for x, f in zip(ps.x, ps.basis)) / N
        prims = ea.family(10, True, ea.DEEP[:5])
        rs = pa.response_side(ps, prims, [bmap[ea.key(f)] for f in prims])
        pw = pa.pwave_side(ps, fb, prims, rs["c"], ks=["0"], qpart=True)
        VPOT = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1)}
        PL1 = -mp.mpf(5) / 2 * (ps.E - integ(ps.psi, ps.psi, VPOT) / N) - 2 * integ(ps.psi, ps.psi, RM1) / N
        tA, tQ = pw["rows"]["0"], pw["q_rows"]["0"]
        tot = tA + tQ + rows["0"]
        print(f"  P_pwf,N(0) = T_A,N(0) + T_Q,N(0) = {tA.str(13, radius=False)} + {tQ.str(13, radius=False)}"
              f"   (delta psi_A on R(10; 8) + D5, N {rs['n']})")
        print(f"  P_pwf,N(0) + P_ver,N(0) = {tot.str(13, radius=False)}   P_L1(0) = {mp.nstr(PL1, 15)}"
              f"   difference {mp.nstr(mp.mpf(tot.str(30, radius=False)) - PL1, 4)}", flush=True)
    print(f"  total {time.time() - t0:.0f} s")
    return out


def timing(omega_psi=7, ladder="half", n=40, seed=25):
    """Cost per matrix element (hb_form plus the Q_B element) on rule HE-E2's basis, on random pairs of three kinds."""
    import random
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    ps = ea.PsiSide(omega_psi)
    E = fq(ps.E)
    fb = hl.basis(max(5, omega_psi), ladder, 4, 1, 1)
    npair = len(po.po_set(max(5, omega_psi), "5/2", "4/5")) * 2
    print(f"timing: psi S({omega_psi}); ³Pᵒ {ladder} at omega {max(5, omega_psi)}, N {len(fb)} ({npair} on psi's pair)")
    random.seed(seed)
    vecs = {}

    def vec(i):
        if i not in vecs:
            vecs[i] = basis_vec(fb[i])
        return vecs[i]
    _, QB = mults(E)
    kinds = (("psi's pair x psi's pair", lambda: (random.randrange(npair), random.randrange(npair))),
             ("steep x steep", lambda: (random.randrange(npair, len(fb)), random.randrange(npair, len(fb)))),
             ("psi's pair x steep", lambda: (random.randrange(npair), random.randrange(npair, len(fb)))))
    for label, pick in kinds:
        for rep in ("first pass", "again (new random pairs)"):
            t = time.time()
            m = n if rep == "first pass" else n // 2
            for _ in range(m):
                i, j = pick()
                hb_form(vec(i), vec(j), E)
                mult(vec(i), vec(j), QB)
            print(f"  {label:26s} {rep:26s} {1000 * (time.time() - t) / m:6.0f} ms per element", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "timing":
        timing()
    elif sys.argv[1] == "basis":
        om_psi, om = int(sys.argv[2]), int(sys.argv[3])
        fbx = po.po_set(om, "5/2", "4/5") + po.po_set(om, "4/5", "5/2")
        on_basis(om_psi, fbx, f"basis: psi's pair in both orders to omega {om}", workers=int(sys.argv[4]) if len(sys.argv) > 4 else 4)
    elif sys.argv[1] == "guard":
        for om in sys.argv[2:]:
            guard(int(om))
    elif sys.argv[1] == "k0":
        for om in sys.argv[2:]:
            k0(int(om))
    elif sys.argv[1] == "check":
        check(int(sys.argv[2]), int(sys.argv[3]))
