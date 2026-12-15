#!/usr/bin/env python3
"""Task N6c, run 1: class CT (Coulomb-transverse) of the per-excitation function, folded like n6c_fold.py.

POST-COMPARISON: written after this run read the claim texts P-058 to P-066 (which state the CT result);
an independent code path, but not blind. The step-1 numbers that were blind are in n6c_kernel/n6c_fold.

Route: the dipole field of the core at imaginary frequency xi (u = xi R/c, n = R/|R|, Gaussian a.u.),
    G = (e^-u/R^3) [(3nn - 1)(1 + u) - u^2 (1 - nn)],   Coulomb part G_L = (3nn - 1)/R^3,   G_T = G - G_L.
The kernel of P-054(a) is Tr G^2 - Tr G_L^2 = Tr G_T^2 + 2 Tr G_L G_T; class CT is the cross term (the
identification P-065(a) states; here checked against P-054(c)'s class fractions, which N1c reproduced from the
time orderings). Per excitation, E_CT = (f w^3 alpha^6/pi) J_CT(x), J_CT(x) = -x^-6 int_0^oo b_CT(xt)/(t^2(1+t^2)) dt
with b_CT(u) = R^6 Tr(G_L G_T) = e^-u (2u^2 + 6u + 6) - 6 (and the full b = e^-2u P(u) - 3 gives J of n6c_kernel).
Mellin: Btil(s) = 2 Gamma(s+2) + 6 Gamma(s+1) + 6 Gamma(s) (strip -2 < Re s < 0), and
int_0^oo t^(-s-2)/(1+t^2) dt = (pi/2)/sin(pi(-s-1)/2) (-3 < Re s < -1).
Output: n6c_ct_output.txt, n6c_ct.json. Exploratory (D-010); numbers from quadrature are estimates.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s_ = " ".join(str(x) for x in a)
    print(s_, flush=True)
    OUT.append(s_)


u, s, eps = sp.symbols("u s epsilon")
# R along z: nn = diag(0, 0, 1)
nn = sp.diag(0, 0, 1)
one = sp.eye(3)
G = sp.exp(-u) * ((3 * nn - one) * (1 + u) - u**2 * (one - nn))     # times R^-3
GL = 3 * nn - one
GT = G - GL
full = sp.simplify((G * G).trace() - (GL * GL).trace())
assert sp.simplify(full - 2 * (sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3)) == 0
cross = sp.simplify(2 * (GL * GT).trace())
bCT = sp.simplify(cross / 2)
assert sp.simplify(bCT - (sp.exp(-u) * (2 * u**2 + 6 * u + 6) - 6)) == 0
bfull = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3
say("Tr G^2 - Tr G_L^2 = (2/R^6)[e^-2u P(u) - 3] with the printed P (label CP) [SymPy]")
say("2 Tr G_L G_T = (2/R^6) b_CT(u), b_CT =", sp.simplify(bCT))
sf = sp.series(bfull, u, 0, 8).removeO()
sc = sp.series(bCT, u, 0, 8).removeO()
fr = {p: sp.nsimplify(sc.coeff(u, p) / sf.coeff(u, p)) for p in (2, 4, 5, 6)}
say("CT share of the u^2, u^4, u^5, u^6 coefficients:", fr, "(P-054(c): all, 1/4, 8/88; P-065(a): 1/32)")
assert fr == {2: 1, 4: sp.Rational(1, 4), 5: sp.Rational(1, 11), 6: sp.Rational(1, 32)}

Bt = 2 * sp.gamma(s + 2) + 6 * sp.gamma(s + 1) + 6 * sp.gamma(s)
Sfac = (sp.pi / 2) / sp.sin(sp.pi * (-s - 1) / 2)


def res_K(s0, xx):
    """Residue of x^-s Btil(s) Sfac(s) at s0 (symbolic in x)."""
    e = (xx ** (-(s0 + eps))) * Bt.subs(s, s0 + eps) * Sfac.subs(s, s0 + eps)
    srs = sp.series(e, eps, 0, 1).removeO()
    return sp.simplify(sp.expand(srs).coeff(eps, -1))


x = sp.symbols("x", positive=True)
near = 0
for s0 in (-2, -3, -4, -5):
    r = res_K(s0, x)
    near += -r / x**6
near = sp.expand(sp.simplify(near))
say("J_CT near zone (alpha^4 .. alpha^7):", near)
# alpha^7 constant in the form (2/15)[ln x + gamma + c]/x
c1 = sp.simplify(near.coeff(sp.log(x)) * x)
c0 = sp.simplify((near - near.coeff(sp.log(x)) * sp.log(x)).subs(x, 1) - (near.subs(sp.log(x), 0) - (near - near.coeff(sp.log(x)) * sp.log(x))).subs(x, 1))
k1 = sp.expand(near * x)
lead = {p: sp.simplify(sp.expand(near).coeff(x, p)) for p in (-4, -3, -2)}
say("  coefficients of x^-4, x^-3, x^-2:", lead, "; x^-1 ln x:", c1)
const_term = sp.simplify(sp.expand(near - lead[-4] * x**-4 - lead[-3] * x**-3 - lead[-2] * x**-2 - c1 * sp.log(x) / x) * x)
say("  x^-1 constant:", const_term, " = (2/15)(gamma + c) with c =", sp.nsimplify(sp.simplify(const_term / c1 - sp.EulerGamma)))
J_rem0 = sp.simplify(-res_K(-6, x) / x**6)
say("  leading beyond-alpha^7 term of J_CT (x^0):", J_rem0, "(the full J has -2 pi/3; CT 1/32 of it:",
    sp.simplify(J_rem0 / (-2 * sp.pi / 3)), ")")

# ---------------------------------------------------------------------------------------------
# numerics: J_CT_rem(x) by the residue series (small x) and by quadrature minus near zone (large x)
# ---------------------------------------------------------------------------------------------
mp.mp.dps = 50
near_f = sp.lambdify(x, near, "mpmath")


def Bt_mp(sv):
    return 2 * mp.gamma(sv + 2) + 6 * mp.gamma(sv + 1) + 6 * mp.gamma(sv)


def laurent_B(s0, h=mp.mpf("1e-40")):
    with mp.workdps(200):
        a, b = Bt_mp(mp.mpf(s0) + h), Bt_mp(mp.mpf(s0) - h)
        return (a - b) * h / 2, (a + b) / 2   # residue, finite part


NS = 90
COEF = []   # J_CT_rem = sum_m x^m (P_m + Q_m ln x), from s0 = -6 - m
for m in range(NS):
    s0 = -6 - m
    r, fin = laurent_B(s0)
    if s0 % 2 == 0:   # sin factor regular: value (pi/2)/sin(pi(-s0-1)/2), derivative 0
        sv = (mp.pi / 2) / mp.sin(mp.pi * (-s0 - 1) / 2)
        # Btil has a simple pole (residue r): Res = x^-s0 * r * sv
        COEF.append((-r * sv, mp.mpf(0)))
    else:             # sin factor has a simple pole: sigma/eps with sigma = -(-1)^j, j = (-s0-1)/2
        j = (-s0 - 1) // 2
        sig = -((-1) ** j)
        # Res = x^-s0 [sig*fin - sig*r ln x]; J_CT_rem gets -x^-6 times it
        COEF.append((-sig * fin, sig * r))


def Jct_rem_series(xv):
    xv = mp.mpf(xv)
    with mp.workdps(80):
        lx = mp.log(xv)
        tot, xp = mp.mpf(0), mp.mpf(1)
        for P_, Q_ in COEF:
            tot += xp * (P_ + Q_ * lx)
            xp *= xv
        return tot


TAYC = None


def bct_mp(uv):
    if uv < mp.mpf("0.02"):
        return sum(c * uv**k for k, c in enumerate(TAYC))
    return mp.exp(-uv) * (2 * uv * uv + 6 * uv + 6) - 6


def Jct_quad(xv):
    xv = mp.mpf(xv)
    g = mp.quad(lambda tt: bct_mp(xv * tt) / (tt**2 * (1 + tt**2)), [0, 0.02 / xv, 1 / xv, 1, 10 / xv, mp.inf])
    return -g / xv**6


with mp.workdps(50):
    TAYC = mp.taylor(lambda uu: mp.exp(-uu) * (2 * uu * uu + 6 * uu + 6) - 6, 0, 30)
    for xv in (mp.mpf("0.5"), mp.mpf(1), mp.mpf(2), mp.mpf(4)):
        a = Jct_rem_series(xv)
        b = Jct_quad(xv) - near_f(xv)
        say(f"check x = {xv}: series {mp.nstr(a, 18)}  quadrature-minus-near {mp.nstr(b, 18)}  diff {mp.nstr(a - b, 2)}")
        assert abs(a - b) < mp.mpf("1e-25")


def Jct_rem_mp(xv):
    xv = mp.mpf(xv)
    if xv <= 4:
        return Jct_rem_series(xv)
    with mp.workdps(40):
        return Jct_quad(xv) - near_f(xv)


# far zone of J_CT (numerical): x^5 J_CT at large x
with mp.workdps(40):
    for xv in (mp.mpf(200), mp.mpf(2000)):
        say(f"far zone: x^5 J_CT at x = {xv}: {mp.nstr(Jct_quad(xv) * xv**5, 12)}")

# Chebyshev table in ln x and float64 evaluation (as in n6c_fold.py)
U_LO, U_HI, SEG, NCH = math.log(1e-5), math.log(40.0), 0.5, 22
segs = []
u0 = U_LO
while u0 < U_HI - 1e-12:
    u1 = min(u0 + SEG, U_HI)
    nodes = np.cos(np.pi * (np.arange(NCH) + 0.5) / NCH)
    us = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * nodes
    vals = np.array([float(Jct_rem_mp(mp.e ** mp.mpf(float(v)))) for v in us])
    segs.append((u0, u1, np.polynomial.chebyshev.chebfit(nodes, vals, NCH - 1)))
    u0 = u1
SLO = np.array([q[0] for q in segs])
SHI = np.array([q[1] for q in segs])
CC = np.array([q[2] for q in segs])
Pf = np.array([float(c[0]) for c in COEF[:12]])
Qf = np.array([float(c[1]) for c in COEF[:12]])
near_np = sp.lambdify(x, near, "numpy")


def Jct_rem_np(xa):
    xa = np.asarray(xa, dtype=float)
    out = np.empty_like(xa)
    ua = np.log(xa)
    sm, bg = xa < 1e-5, xa >= 40.0
    md = ~(sm | bg)
    if sm.any():
        acc = np.zeros(sm.sum())
        for m in range(11, -1, -1):
            acc = acc * xa[sm] + (Pf[m] + Qf[m] * ua[sm])
        out[sm] = acc
    if md.any():
        um = ua[md]
        idx = np.clip(np.searchsorted(SHI, um), 0, len(segs) - 1)
        tl = (2 * um - (SLO[idx] + SHI[idx])) / (SHI[idx] - SLO[idx])
        b1 = np.zeros_like(um)
        b2 = np.zeros_like(um)
        for jj in range(NCH - 1, 0, -1):
            b1, b2 = 2 * tl * b1 - b2 + CC[idx, jj], b1
        out[md] = tl * b1 - b2 + CC[idx, 0]
    if bg.any():
        xb = xa[bg]
        # large x: J_CT ~ 4/x^5 + O(x^-6) is below 1e-8 of the near-zone terms here; use the far-zone value
        # from quadrature at x = 40 scaled? No: evaluate exactly by mpmath (few points).
        out[bg] = np.array([float(Jct_rem_mp(mp.mpf(float(v)))) for v in xb])
    return out


errs = [abs(Jct_rem_np(np.array([xv]))[0] - float(Jct_rem_mp(mp.mpf(float(xv)))))
        for xv in np.exp(np.linspace(math.log(2e-6), math.log(39.0), 41))]
say(f"float64 J_CT_rem against 50-digit values at 41 points: max abs error {max(errs):.1e}")
assert max(errs) < 1e-12

# ---------------------------------------------------------------------------------------------
# fold: reuse n6c_fold.py's spectrum and weights (its source executed without its file writes)
# ---------------------------------------------------------------------------------------------
src = (HERE / "n6c_fold.py").read_text()
cut = src.index('(HERE / "n6c_fold.json").write_text')
ns = {"__name__": "n6c_fold_lib", "__file__": str(HERE / "n6c_fold.py")}
argv_saved = sys.argv
sys.argv = [str(HERE / "n6c_fold.py"), sys.argv[1] if len(sys.argv) > 1 else "/tmp/n6c_cache"]
n_out = len(OUT)
import builtins  # noqa: E402

_print = builtins.print
builtins.print = lambda *a, **k: None
exec(compile(src[:cut], str(HERE / "n6c_fold.py"), "exec"), ns)
builtins.print = _print
sys.argv = argv_saved
W_ALL, F_ALL, Rn, Rw, ALPHA, Z = ns["W_ALL"], ns["F_ALL"], ns["Rn"], ns["Rw"], ns["ALPHA"], ns["Z"]

# large-x points of the fold: precompute J_CT_rem on the needed x > 40 values is costly; instead use the
# asymptotic form J_CT_rem = J_CT - near, with J_CT -> 4/x^5 + c6/x^6 + ... (checked above) and near exact.
c5 = 4.0
with mp.workdps(40):
    c6 = float((Jct_quad(mp.mpf(400)) - 4 / mp.mpf(400) ** 5) * mp.mpf(400) ** 6)
say(f"far-zone fit: J_CT ~ 4/x^5 + c6/x^6 with c6 ~ {c6:.4f} (from x = 400; used only for x >= 40)")


def Jct_rem_fast(xa):
    xa = np.asarray(xa, dtype=float)
    out = np.empty_like(xa)
    bg = xa >= 40.0
    if (~bg).any():
        out[~bg] = Jct_rem_np(xa[~bg])
    if bg.any():
        xb = xa[bg]
        out[bg] = 4.0 / xb**5 + c6 / xb**6 - near_np(xb)
    return out


with mp.workdps(40):
    for xv in (40.0, 100.0, 1000.0):
        say(f"check x = {xv}: fast {Jct_rem_fast(np.array([xv]))[0]:.15e}  quadrature {float(Jct_rem_mp(mp.mpf(xv))):.15e}")
        assert abs(Jct_rem_fast(np.array([xv]))[0] - float(Jct_rem_mp(mp.mpf(xv)))) < 1e-10

res = {}
for state in ("2^3S", "2^3P"):
    for om in (8, 10):
        st = ns["load_cached_state"](str(ns["CACHE"] / f"{state.replace('^', '')}_{om}.json"))
        Wr = ns["contact_weight"](st, Rn)
        T = np.array([np.dot(F_ALL * W_ALL**3, Jct_rem_fast(W_ALL * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
        E = float(np.dot(Wr * T, Rw)) / (2 * Z**3)
        # share from w < 10 Z^2 (bound states plus continuum below): mask on the trapezoid nodes is not exact;
        # use the k-split of n6c_fold (Gauss-Legendre) for the 10 Z^2 piece
        res[f"{state}_Omega{om}"] = E
        say(f"{state} Omega = {om}: class-CT remainder beyond alpha^7 = {E:.7f} alpha^7 m")
for state in ("2^3S", "2^3P"):
    tot = json.loads((HERE / "n6c_fold.json").read_text())[f"{state}_Omega10"]["E_rem"]
    say(f"{state}: CT share of the total remainder {100 * res[f'{state}_Omega10'] / tot:.3f}%")

# split of class CT by core excitation energy (Omega = 10), Gauss-Legendre pieces with exact cuts (as n6c_compare.py)
dfdk, w_of_k = ns["dfdk"], ns["w_of_k"]
disc_w = np.concatenate([np.array(ns["wd"]), [ns["w_tail"]]])
disc_f = np.concatenate([np.array(ns["fd"]), [ns["f_tail"]]])
xg, wg = np.polynomial.legendre.leggauss(160)


def k_nodes(ka, kb):
    if kb is None:
        ks, ws = [], []
        for a_, b_ in ((0, 2), (2, 6), (6, 14), (14, 30), (30, 52)):
            vv = 0.5 * (a_ + b_) + 0.5 * (b_ - a_) * xg
            ks.append(ka * np.exp(vv))
            ws.append(0.5 * (b_ - a_) * wg * ka * np.exp(vv))
        return np.concatenate(ks), np.concatenate(ws)
    la = math.log(ka) if ka > 0 else -16.0
    lb = math.log(kb)
    vv = 0.5 * (la + lb) + 0.5 * (lb - la) * xg
    return np.exp(vv), 0.5 * (lb - la) * wg * np.exp(vv)


def piece_ct(Wr, ka, kb):
    kk, ww = k_nodes(ka, kb)
    wv, fv = w_of_k(kk), dfdk(kk) * ww
    Tp = np.array([np.dot(fv * wv**3, Jct_rem_fast(wv * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
    return float(np.dot(Wr * Tp, Rw)) / (2 * Z**3)


split = {}
for state in ("2^3S", "2^3P"):
    st = ns["load_cached_state"](str(ns["CACHE"] / f"{state.replace('^', '')}_10.json"))
    Wr = ns["contact_weight"](st, Rn)
    Td = np.array([np.dot(disc_f * disc_w**3, Jct_rem_fast(disc_w * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
    acc = float(np.dot(Wr * Td, Rw)) / (2 * Z**3)
    cum, prev = {}, 0.0
    for e in (2, 10, 100):
        kc = math.sqrt(2 * e - 1)
        acc += piece_ct(Wr, prev, kc)
        cum[str(e)] = acc
        prev = kc
    total = acc + piece_ct(Wr, prev, None)
    say(f"{state}: class CT {total:.7f} (trapezoid {res[state + '_Omega10']:.7f}); below 2, 10, 100 Z^2 hartree: "
        + ", ".join(f"{cum[k]:.6f} ({100 * cum[k] / total:.2f}%)" for k in ("2", "10", "100")))
    assert abs(total - res[state + "_Omega10"]) < 1e-8
    split[state] = {"total": total, "below": cum}
res["split"] = split

json.dump({"near_zone": str(near), "J_CT_rem_0": str(J_rem0), "results": res, "c6_fit": c6},
          open(HERE / "n6c_ct.json", "w"), indent=1)
(HERE / "n6c_ct_output.txt").write_text("\n".join(OUT) + "\n")
