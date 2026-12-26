"""W3c (blind checker), run 69: the perturbed state delta psi of helium 2³P that E_L1's P_pwf needs, by YPP18's form (B),
and its second-order energy E'_A (NOTES.md section 83). Blind to the lead (section 0). Every number this file prints is
an estimate on a finite basis, except the checks, which compare two routes to the same exact quantity. No integral over
k, no value of E_L1, no QED number.

YPP18 (arXiv:1808.00806v3, e-print bethe_rel_v4.tex, source lines 352 to 404, `eq:HA`; NOTES.md sections 2 and 33)
regularizes the Breit correction to the state in two ways, (A) H4 phi = H_A phi + {H - E, Q} phi on an eigenstate and
(B) H4 = H_B + {H - E, Q_B} - (1/2)(H - E)^2 for any state, with Q_B = Q - E/2 (both checked in SymPy in run 22,
he_pl1_ops.py). On an eigenstate (B) gives H4 phi = H_B phi + (H - E) Q_B phi, so

    H_A phi - H_B phi = (H - E)(Q_B - Q) phi = -(E/2) (H - E) phi = 0:

delta psi_A = (E - H)'^-1 (H_A - <H_A>) phi equals delta psi_B = (E - H)'^-1 (H_B - <H_B>) phi, and E'_A = E'_B. For
2³S W3c built H_A's source (he_ea.py, run 23), since that response is ³S, where W3c has no H_B code. For 2³P the
response is ³Pᵒ, where run 27's H_B elements exist (he_pl1_fast.element: HB0, Qm and S for R3c's ³Pᵒ functions, checked
there against run 26's route and R3c's exact overlap). H_B is symmetric, so this source needs no r1^-3 kernel (he_ea's
J_exact). On a finite basis phi is not an exact eigenstate, and the two sources differ by terms in (H - E) phi; they
meet only in the limit, which `first` measures through the first order (below).

The source. b_i = <F_i|H_B(E)|Phi>/pi^2 - <H_B> s_i, s_i = <F_i|Phi>/pi^2, for R3c's ³Pᵒ functions
F_i = x1 phi_i - x2 phi~_i (po.py; the shared pstate.py functions, S_po = 6 S_pstate, NOTES.md section 48), with
Phi = sum_n x_n F_n the shared 2³P state (states.solve_state("2^3P", omega)) taken as one vector (its coefficients
rounded to 60 digits as exact fractions) and H_B(E) = HB0 - (E^2/2) S + 2 E Qm (he_pl1_fast.combine). On a ³Pᵒ response
basis {F_i} that holds Phi's basis, with po.py's exact S and H (pi^2 dropped, as for b), delta psi = sum c_i F_i solves

    [E S - H   s] [c     ]   [b]
    [s^T       0] [lambda] = [0]

in arb at 640 bits, so c is orthogonal to Phi, and E'_B = b^T c / N, N = x^T S x.

Checks (`check`): in SymPy, H_A f - H_B f = (Z/2)(1/r1 + 1/r2)(H - E) f for any f (`identity_check`, on run 22's
operators, he_pl1_ops.py, with two wrong versions as controls), so the step above is code; s_i from the H_B route against po.py's exact (S x)_i; <F_i|H_B|Phi> against <Phi|H_B|F_i> (H_B is
symmetric; the two orders run through different terms) on the steep and the shared functions; and x^T b_raw against
<Phi|H_B|Phi> computed as one element.

The first order (`first`). For the exact state <H_B> = <H4>, where (the Breit term is the same in both and is left out,
and pi delta(r) vanishes on a triplet) <H4> - Breit = -(1/8) <p1^4 + p2^4> + (Z pi/2) <delta(r1) + delta(r2)>, with
<p_a^4> = ||lap_a Phi||^2 (he_pl1_ver.lap_parts) and <delta(r1)> = <delta(r2)> from Phi at r1 = 0 in closed form. On a
finite basis the two differ by 2 <Q_B Phi|(H - E) Phi> - (1/2) ||(H - E) Phi||^2; the difference must shrink as omega
grows.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py check [OMEGA]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py first OMEGA ...
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py single OMEGA ...     (response = Phi's own basis)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py k0 OMEGA ...     (k = 0 closed forms: P_L1(0), P_pwf(0)
          in both forms, and the P_ver(0) they imply; `closed_k0`)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py pwf0 OMEGA ...   (P_pwf's delta psi part at k = 0, by
          the even channels' solves against the length form; `pwf_k0`)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_dpsi.py steep OMEGA_PHI OMEGA_RESP LADDER DEG [WORKERS [MAX_C]]
          (response = the shared basis at OMEGA_RESP + steep functions x1 r1^a r2^b r^c e^(-alpha r1 - kappa r2), alpha
          in {3/5, 5/2}, kappa on LADDER, a + b + c <= DEG, b <= 1, c <= MAX_C (default 0); rows for the first d rungs)
"""
import multiprocessing as mpc
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_pl1_fast as hf  # noqa: E402
from pstate import pstate_set  # noqa: E402
from states import STATE_SETUPS, solve_state  # noqa: E402

hv, hb, ea, hp, po = hf.hv, hf.hb, hf.ea, hf.hp, hf.po
Q = flint.fmpq
Z = hv.Z
PREC = 640
LADDERS = {"r4": ["8", "32", "128", "512", "2048", "8192", "32768"],
           "r4x": ["8", "32", "128", "512", "2048", "8192", "32768", "131072", "524288"],
           "r2": ["8", "16", "32", "64", "128", "256", "512", "1024", "2048", "4096", "8192", "16384", "32768"]}
ALPHAS = ("3/5", "5/2")


def qfrac(x, digits=60):
    s = x.str(digits, radius=False) if isinstance(x, flint.arb) else mp.nstr(mp.mpf(x), digits)
    fr = Fraction(s)
    return Q(fr.numerator, fr.denominator)


def phi_basis(omega):
    basis = []
    for al, be in STATE_SETUPS["2^3P"]["sets"]:
        basis += pstate_set(omega, al, be)
    return basis


def key(f):
    return (f.a, f.b, f.c, str(f.alpha), str(f.beta))


def steep_set(ladder, deg, alphas=ALPHAS, max_b=1, max_c=0):
    fs = []
    for kap in LADDERS[ladder]:
        for al in alphas:
            fs += [f for f in po.po_set(deg, al, kap, max_c=max_c) if f.b <= max_b]
    return fs


class State:
    """The shared 2³P state at omega as one ³Pᵒ Vec (po.py's sign and normalization)."""

    def __init__(self, omega, prec=320):
        st = solve_state("2^3P", omega, prec=prec)
        self.omega, self.basis = omega, list(st.basis)
        self.xq = [qfrac(x) for x in st.x]
        self.E = st.energy
        self.Eq = qfrac(st.energy, 70)
        A, B = {}, {}
        for xq, prim in zip(self.xq, self.basis):
            A = hp.fadd(A, hp.prim_fn(prim), xq)
            B = hp.fadd(B, hp.prim_fn(prim.swapped()), -xq)
        self.vec = hv.Vec(A, B)


_G = {}


def _worker(idx):
    mp.mp.dps = ea.DPS
    pvphi, fb = _G["pvphi"], _G["fb"]
    out = []
    for i in idx:
        h, q, s = hf.element(hf.PV(hv.basis_vec(fb[i])), pvphi)
        out.append((i, h.str(ea.DPS + 5, radius=False), q.str(ea.DPS + 5, radius=False),
                    s.str(ea.DPS + 5, radius=False)))
    return out


def raw_source(fb, state, workers=4):
    """(HB0, Qm, S) between every F_i of fb and Phi, as lists of arb."""
    mp.mp.dps = ea.DPS
    hb.install()
    _G.clear()
    _G["fb"] = fb
    _G["pvphi"] = hf.PV(state.vec)
    n = len(fb)
    chunks = [list(range(i, n, 4 * workers)) for i in range(4 * workers)]
    res = {}
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            for part in pool.imap_unordered(_worker, chunks):
                for i, h, q, s in part:
                    res[i] = (h, q, s)
    else:
        for part in map(_worker, chunks):
            for i, h, q, s in part:
                res[i] = (h, q, s)
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    try:
        out = [tuple(flint.arb(v) for v in res[i]) for i in range(n)]
    finally:
        flint.ctx.prec = old
    return out


def g_parts(state):
    """(H - E) Phi = x1 Y1 + x2 Y2 as two exact function dicts (he_pl1_ver.lap_parts for the Laplacians)."""
    A, B = state.vec.V[1], state.vec.V[2]
    (L1, L2), (M1, M2) = hv.lap_parts(state.vec)
    vme = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1), (0, 0, 0): -state.Eq}
    Y1 = hp.fadd(hp.fscale(hp.fadd(L1, M1), Q(-1, 2)), hp.fmulmono(A, vme))
    Y2 = hp.fadd(hp.fscale(hp.fadd(L2, M2), Q(-1, 2)), hp.fmulmono(B, vme))
    return hp.clean(Y1), hp.clean(Y2)


WRAD = {(-1, 0, 0): Q(1), (0, -1, 0): Q(1)}                       # 1/r1 + 1/r2


def _gworker(idx):
    mp.mp.dps = ea.DPS
    Y, fb = _G["Y"], _G["fb"]
    out = []
    for i in idx:
        V = hv.basis_vec(fb[i])
        X = (V.V[1], V.V[2])
        out.append((i, mp.nstr(hv.vec_dot(X, Y), ea.DPS + 5), mp.nstr(hv.vec_dot(X, Y, WRAD), ea.DPS + 5)))
    return out


def a_shift(fb, state, workers=4):
    """For every F_i: (<F_i|(H - E) Phi>, (Z/2) <F_i|(1/r1 + 1/r2)(H - E) Phi>) / pi^2, as arb. The first is zero on
    Phi's own basis (Galerkin), a check of (H - E) Phi; the second turns the B-form source into the A form, by
    identity_check: <F_i|H_A Phi> = <F_i|H_B Phi> + (Z/2) <F_i|(1/r1 + 1/r2)(H - E) Phi>."""
    mp.mp.dps = ea.DPS
    hb.install()
    _G.clear()
    _G["fb"] = fb
    _G["Y"] = g_parts(state)
    n = len(fb)
    chunks = [list(range(i, n, 4 * workers)) for i in range(4 * workers)]
    res = {}
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            for part in pool.imap_unordered(_gworker, chunks):
                for i, g0, gw in part:
                    res[i] = (g0, gw)
    else:
        for part in map(_gworker, chunks):
            for i, g0, gw in part:
                res[i] = (g0, gw)
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    try:
        return [(flint.arb(res[i][0]), flint.arb(res[i][1]) * Z / 2) for i in range(n)]
    finally:
        flint.ctx.prec = old


def pad(fb, state):
    pos = {key(f): i for i, f in enumerate(fb)}
    x = [Q(0)] * len(fb)
    for xq, prim in zip(state.xq, state.basis):
        x[pos[key(prim)]] = xq
    return x


def solve(fb, state, raw, shift=None):
    """The bordered solve: E'_B, <H_B>, the coefficients c and the source b (arb at PREC bits); with `shift` (a_shift's
    second entries) the A form instead: E'_A and <H_A>."""
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    try:
        H, S = po.build_matrices(fb, Z, sign=-1, lam=1)
        n = len(fb)
        x = pad(fb, state)
        xa = flint.arb_mat([[flint.arb(v)] for v in x])
        Sa = flint.arb_mat(S)
        sx = Sa * xa
        N = (xa.transpose() * sx)[0, 0]
        E = flint.arb(state.Eq)
        hbx = [hf.combine(h, q, s, E)[0] for (h, q, s) in raw]
        if shift is not None:
            hbx = [hbx[i] + shift[i] for i in range(n)]
        e1 = sum((hbx[i] * flint.arb(x[i]) for i in range(n)), flint.arb(0)) / N
        b = [hbx[i] - e1 * sx[i, 0] for i in range(n)]
        A = Sa * E - flint.arb_mat(H)
        M = flint.arb_mat(n + 1, n + 1)
        for i in range(n):
            for j in range(n):
                M[i, j] = A[i, j]
            M[i, n] = M[n, i] = sx[i, 0]
        rhs = flint.arb_mat(n + 1, 1)
        for i in range(n):
            rhs[i, 0] = b[i]
        sol = M.solve(rhs, nonstop=True)
        c = [sol[i, 0].mid() for i in range(n)]
        e2 = sum((b[i] * c[i] for i in range(n)), flint.arb(0)) / N
        sdiff = max(abs((raw[i][2] - sx[i, 0]).mid()) / max(abs(sx[i, 0].mid()), flint.arb(1e-30)) for i in range(n))
        res = (A * flint.arb_mat([[v] for v in c]))
        resid = max(abs((res[i, 0] + sx[i, 0] * sol[n, 0].mid() - b[i]).mid()) for i in range(n))
        return dict(n=n, N=N, E1=e1, E2=e2, c=c, b=b, x=x, sdiff=sdiff, resid=resid, lam=sol[n, 0].mid())
    finally:
        flint.ctx.prec = old


def fmt(v, d=16):
    return v.str(d, radius=False) if isinstance(v, flint.arb) else mp.nstr(v, d)


# ---------------------------------------------------------------------------------------------------------------
# checks

def identity_check(controls=True):
    """SymPy, on a generic f of the six coordinates (he_pl1_ops's symbols, operators and coefficient test; the Breit
    term, the same in H_A and H_B, left out): H_A f - H_B f = (Z/2)(1/r1 + 1/r2) g with g = (H - E) f, for any f.
    So H_A phi = H_B phi on an eigenstate, and on a basis vector Phi_N the two sources differ by
    (Z/2) <F_i|(1/r1 + 1/r2)(H - E) Phi_N>. (Subtracting identity (B) from (A) gives the same right side as
    -E g - (1/2)(H - E) g - L_A g, whose fourth derivatives of f cancel; this is the short form.) Returns the
    largest coefficient of the residual (must be 0) and, with controls, those of two wrong versions (Z/4 for Z/2;
    1/r2 dropped), which must not vanish."""
    import he_pl1_ops as ops
    f = ops.f
    g = ops.HmE(f)
    diff = ops.HA(f) - ops.HB(f)
    W = 1 / ops.R1 + 1 / ops.R2
    out = {"identity": ops.max_coefficient(diff - ops.Zs / 2 * W * g)[0]}
    if controls:
        out["control: Z/4 for Z/2"] = ops.max_coefficient(diff - ops.Zs / 4 * W * g)[0]
        out["control: 1/r2 dropped"] = ops.max_coefficient(diff - ops.Zs / 2 / ops.R1 * g)[0]
    for k, v in out.items():
        print(f"  {k}: largest coefficient {sp_str(v)}", flush=True)
    return out


def sp_str(v):
    return "0" if v == 0 else mp.nstr(mp.mpf(str(v)), 3)


def check(omega=2, n_steep=6, seed=69):
    """Overlap against po.py's exact S x, the symmetry of H_B between F_i and Phi, and x^T b_raw = <Phi|H_B|Phi>."""
    import random
    mp.mp.dps = ea.DPS
    flint.ctx.prec = PREC                          # E and the sums below at the solve's precision (not 53 bits)
    hb.install()
    st = State(omega)
    fb = phi_basis(omega) + steep_set("r4", 2)
    raw = raw_source(fb, st, workers=1)
    r = solve(fb, st, raw)
    rng = random.Random(seed)
    idx = rng.sample(range(len(phi_basis(omega))), 3) + rng.sample(range(len(phi_basis(omega)), len(fb)), 3)
    pvphi = hf.PV(st.vec)
    sym = []
    for i in idx:
        pvi = hf.PV(hv.basis_vec(fb[i]))
        a = hf.element(pvi, pvphi)
        bb = hf.element(pvphi, pvi)
        sym.append(max(abs((a[k] - bb[k]).mid()) / max(abs(a[k].mid()), flint.arb(1e-30)) for k in range(3)))
    h, q, s = hf.element(pvphi, pvphi)
    E = flint.arb(st.Eq)
    whole = hf.combine(h, q, s, E)[0] / r["N"]
    via_b = r["E1"]
    out = dict(omega=omega, n=len(fb), sdiff=r["sdiff"], sym=max(sym), first_diff=abs((whole - via_b).mid()),
               E1=via_b, E2=r["E2"], resid=r["resid"])
    print(f"check omega {omega}: N {out['n']}; max rel |s_HB - (S x)_po| {fmt(out['sdiff'], 3)}; "
          f"max rel H_B asymmetry on {len(idx)} pairs {fmt(out['sym'], 3)}; |x^T b_raw/N - <Phi|H_B|Phi>/N| "
          f"{fmt(out['first_diff'], 3)}; solve residual {fmt(out['resid'], 3)}", flush=True)
    return out


# ---------------------------------------------------------------------------------------------------------------
# the first order: <H_B> against <H4> on Phi

def delta_r1(state):
    """<Phi|delta^3(r1)|Phi>/pi^2 (summed over components): Phi^j at r1 = 0 is x2^j B(0, r2, r2), so it is
    (4 pi / pi^2) Int_0^inf r2^4 B(0, r2, r2)^2 dr2, in closed form (Gamma functions), at mp's precision."""
    B = state.vec.V[2]
    terms = []                                     # (coefficient, power of r2, exponent of r2) at r1 = 0
    for (al, be), m in B.items():
        for (i, j, k), v in m.items():
            if i == 0 and v != 0:                  # r1^i with i = 0 survives; r -> r2
                fb_ = Fraction(str(be))
                terms.append((mp.mpf(int(v.p)) / int(v.q), j + k, mp.mpf(fb_.numerator) / fb_.denominator))
    tot = mp.mpf(0)
    for c1, p1, e1 in terms:
        for c2, p2, e2 in terms:
            n = p1 + p2 + 4
            tot += c1 * c2 * mp.factorial(n) / (e1 + e2) ** (n + 1)
    return 4 / mp.pi * tot


def first(omega):
    mp.mp.dps = ea.DPS
    flint.ctx.prec = PREC
    hb.install()
    t0 = time.time()
    st = State(omega)
    pv = hf.PV(st.vec)
    parts = {}
    hf.hb0_terms(hf.Acc(), pv, pv, parts=parts)
    vals = {k: hf.evaluate(a) for k, a in parts.items()}
    aq, as_ = hf.Acc(), hf.Acc()
    hf.t_mult(aq, 1, pv, pv, hf.QQ)
    hf.t_mult(as_, 1, pv, pv, hf.ONE)
    qm, s = hf.evaluate(aq), hf.evaluate(as_)
    E = flint.arb(st.Eq)
    hb0 = sum(vals.values(), flint.arb(0))
    hbE = hf.combine(hb0, qm, s, E)[0] / s
    L, M = hv.lap_parts(st.vec)
    p1 = flint.arb(mp.nstr(hv.vec_dot(L, L), ea.DPS + 5))
    p2 = flint.arb(mp.nstr(hv.vec_dot(M, M), ea.DPS + 5))
    d1 = flint.arb(mp.nstr(delta_r1(st), ea.DPS + 5))
    h4 = (-(p1 + p2) / 8 + flint.arb(Z) * flint.arb.pi() * d1) / s     # (Z pi/2)(<d1> + <d2>), <d2> = <d1>
    nonbreit = hbE - vals["breit"] / s
    out = dict(omega=omega, N=len(st.basis), E=st.E, HB=hbE, breit=vals["breit"] / s, HB_nonbreit=nonbreit, H4_nonbreit=h4,
               diff=nonbreit - h4, p4=(p1 + p2) / s, d1=d1 / s, seconds=time.time() - t0)
    print(f"first omega {omega}: N {out['N']}  <H_B> {fmt(hbE)}  (Breit part {fmt(out['breit'])})  "
          f"<H_B> - Breit {fmt(nonbreit)}  <H4> - Breit {fmt(h4)}  difference {fmt(out['diff'], 4)}  "
          f"(<p1^4 + p2^4> {fmt(out['p4'], 12)}, <delta(r1)> {fmt(out['d1'], 12)}; {out['seconds']:.0f} s)", flush=True)
    return out


# ---------------------------------------------------------------------------------------------------------------

def single(omega, workers=4):
    t0 = time.time()
    st = State(omega)
    fb = phi_basis(omega)
    raw = raw_source(fb, st, workers)
    t1 = time.time()
    r = solve(fb, st, raw)
    print(f"single omega {omega}: N {r['n']}  E {fmt(st.E, 18)}  <H_B> {fmt(r['E1'])}  E'_B {fmt(r['E2'])}  "
          f"(s check {fmt(r['sdiff'], 3)}, residual {fmt(r['resid'], 3)}; source {t1 - t0:.0f} s, solve "
          f"{time.time() - t1:.0f} s)", flush=True)
    return r


def steep(omega_phi, omega_resp, ladder, deg, workers=4, depths=None, max_c=0):
    """E'_B on the shared basis at omega_resp plus the steep ladder, and on its first d rungs for d in depths."""
    t0 = time.time()
    st = State(omega_phi)
    base = phi_basis(omega_resp)
    kaps = LADDERS[ladder]
    fb = base + steep_set(ladder, deg, max_c=max_c)
    raw_all = raw_source(fb, st, workers)
    t1 = time.time()
    print(f"steep omega_phi {omega_phi}, omega_resp {omega_resp}, ladder {ladder}, deg {deg}, max_c {max_c}: N {len(fb)}, "
          f"source {t1 - t0:.0f} s", flush=True)
    rows = []
    depths = depths if depths is not None else range(len(kaps) + 1)
    for d in depths:
        keep = set(kaps[:d])
        idx = list(range(len(base))) + [i for i in range(len(base), len(fb)) if str(fb[i].beta) in keep]
        sub = [fb[i] for i in idx]
        raw = [raw_all[i] for i in idx]
        t2 = time.time()
        r = solve(sub, st, raw)
        rows.append((d, r))
        print(f"  rungs {d:2d} (kappa up to {kaps[d - 1] if d else '-'}): N {r['n']}  E'_B {fmt(r['E2'], 18)}  "
              f"(<H_B> {fmt(r['E1'], 14)}; s check {fmt(r['sdiff'], 3)}, residual {fmt(r['resid'], 3)}; "
              f"{time.time() - t2:.0f} s)", flush=True)
    return rows


def pwf_k0(omega_phi, ladder="r4", deg=3, max_c=1, extra=0, workers=2, prec=PREC):
    """P_pwf's delta psi part at k = 0, 2 <delta psi|P G(0) P|Phi> / N, summed over the even channels with run 36's
    weights and sources (he_2p_channels.source_matrix, exact; chan_for: channel bases that hold R Phi's length
    functions), in two ways: by the channel solves, 2 sum_L W_L b_L(dpsi)^T (E S_L - H_L)^-1 b_L(Phi) / N, and by the
    length form, 2 sum_L W_L b_L(dpsi)^T S_L^-1 l_L(Phi) / N = -2 <delta psi|R . grad Phi> / N (G(0) P Phi = -i R Phi
    for an exact state). The two differ through Phi's error only. delta psi on the shared basis at omega_phi plus the
    steep set, in forms (B) and (A)."""
    import he_2p_channels as C
    t0 = time.time()
    st = State(omega_phi)
    fb = phi_basis(omega_phi) + steep_set(ladder, deg, max_c=max_c)
    raw = raw_source(fb, st, workers)
    sh = a_shift(fb, st, workers)
    res = {"B": solve(fb, st, raw), "A": solve(fb, st, raw, [v[1] for v in sh])}
    chan = C.chan_for(omega_phi, STATE_SETUPS["2^3P"]["sets"], extra)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[flint.arb(v)] for v in pad(fb, st)])
        N, E = res["B"]["N"], flint.arb(st.Eq)
        ca = {k: flint.arb_mat([[v] for v in r["c"]]) for k, r in res.items()}
        out = {k: {"solve": flint.arb(0), "length": flint.arb(0), "E2": r["E2"]} for k, r in res.items()}
        sizes = {}
        for L, basis in chan.items():
            H, S = C.channel_matrices(L, basis)
            Bv = flint.arb_mat(C.source_matrix(L, basis, fb, "vel"))
            Bl = flint.arb_mat(C.source_matrix(L, basis, fb, "len"))
            Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
            y = (Sa * E - Ha).solve(Bv * xa)
            z = Sa.solve(Bl * xa)
            w = flint.arb(C.WEIGHTS[L].numerator) / C.WEIGHTS[L].denominator if hasattr(C.WEIGHTS[L], "numerator") \
                else flint.arb(C.WEIGHTS[L])
            for k in res:
                bd = Bv * ca[k]
                out[k]["solve"] += 2 * w * (bd.transpose() * y)[0, 0] / N
                out[k]["length"] += 2 * w * (bd.transpose() * z)[0, 0] / N
            sizes[L] = len(basis)
    finally:
        flint.ctx.prec = old
    for k in ("B", "A"):
        o = out[k]
        print(f"pwf0 omega {omega_phi} ({ladder}, deg {deg}, max_c {max_c}; N {len(fb)}; channels {sizes}), form {k}: "
              f"E' {fmt(o['E2'], 12)}  2<dpsi|PG(0)P|Phi>/N by solves {fmt(o['solve'], 14)}, by the length form "
              f"{fmt(o['length'], 14)}, difference {fmt(o['solve'] - o['length'], 4)}  ({time.time() - t0:.0f} s)",
              flush=True)
    return out


# ---------------------------------------------------------------------------------------------------------------
# k = 0 closed forms of P_pwf (section 33, item 4): R . grad Phi as a vector function

INV1, INV2 = {(-1, 0, 0): Q(1)}, {(0, -1, 0): Q(1)}
R1D = {(2, 0, 0): Q(3, 2), (0, 2, 0): Q(1, 2), (0, 0, 2): Q(-1, 2)}     # r1^2 + d, d = r1 . r2 = (r1^2 + r2^2 - r^2)/2
R2D = {(2, 0, 0): Q(1, 2), (0, 2, 0): Q(3, 2), (0, 0, 2): Q(-1, 2)}     # d + r2^2


def rgrad(vec):
    """(R . grad) V^j for V^j = x1^j A + x2^j B, R = r1 + r2, grad = grad1 + grad2: x1^j Y1 + x2^j Y2 with
    Y_a = (A + B) + (r1^2 + d) (d V_a/d r1) / r1 + (d + r2^2) (d V_a/d r2) / r2 (V_1 = A, V_2 = B), from
    he_pl1_ver's d_{e i} V^j; the r-derivative terms cancel between e = 1 and 2, since R . r_12 enters both with
    opposite signs. Check: <Phi|R . grad Phi> = -3 N by parts."""
    A, B = vec.V[1], vec.V[2]
    AB = hp.fadd(A, B)
    out = []
    for a in (1, 2):
        Y = hp.fadd(AB, hp.fmulmono(hp.fmulmono(vec.d[1][a], INV1), R1D))
        Y = hp.fadd(Y, hp.fmulmono(hp.fmulmono(vec.d[2][a], INV2), R2D))
        out.append(hp.clean(Y))
    return tuple(out)


def vec_of(fb, coef):
    """sum_i coef_i F_i as the pair (A, B) of exact function dicts (coefficients rounded to 60 digits)."""
    A, B = {}, {}
    for c, prim in zip(coef, fb):
        q = qfrac(c)
        if q == 0:
            continue
        A = hp.fadd(A, hp.prim_fn(prim), q)
        B = hp.fadd(B, hp.prim_fn(prim.swapped()), -q)
    return (hp.clean(A), hp.clean(B))


def closed_k0(omega, ladder="r4", deg=3, max_c=1, workers=3):
    """At k = 0 on the shared state at omega (section 33, item 4): P_L1(0) = -(5/4) <p1^2 + p2^2> - 2 <1/r> with
    <p1^2 + p2^2> = 2 (E - <V>); P_pwf(0) = -2 <dpsi|R . grad Phi>/N + 2 <(Q - <Q>) Phi|R . grad Phi>/N with delta psi
    on the shared basis at omega plus the steep set, in forms (B) and (A); and the P_ver(0) that the two imply,
    P_L1(0) - P_pwf(0) (a prediction for P_ver's own closed form, which needs H_B in the even channels)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    st = State(omega)
    Y = rgrad(st.vec)
    X = (st.vec.V[1], st.vec.V[2])
    N = hv.vec_dot(X, X)
    by_parts = hv.vec_dot(X, Y) / N
    print(f"omega {omega}: <Phi|R.grad Phi>/N = {mp.nstr(by_parts, 20)} (exactly -3 by parts)", flush=True)
    fb = phi_basis(omega) + steep_set(ladder, deg, max_c=max_c)
    raw = raw_source(fb, st, workers)
    sh = a_shift(fb, st, workers)
    res = {"B": solve(fb, st, raw), "A": solve(fb, st, raw, [v[1] for v in sh])}
    r1 = hv.vec_dot(X, X, {(-1, 0, 0): Q(1)}) / N
    r12 = hv.vec_dot(X, X, {(0, 0, -1): Q(1)}) / N
    E = mp.mpf(fmt(st.E, 40))
    vav = -Z * 2 * r1 + r12
    pl1 = -mp.mpf(5) / 4 * 2 * (E - vav) - 2 * r12
    qav = hv.vec_dot(X, X, hf.QQ) / N
    tq = 2 * (hv.vec_dot(X, Y, hf.QQ) / N + 3 * qav)
    print(f"omega {omega}: P_L1(0) = -(5/4)<p1^2 + p2^2> - 2<1/r> = {mp.nstr(pl1, 14)}  (<1/r1> {mp.nstr(r1, 12)}, "
          f"<1/r> {mp.nstr(r12, 12)}); Q part 2<(Q - <Q>)Phi|R.grad Phi>/N = {mp.nstr(tq, 14)}", flush=True)
    out = dict(by_parts=by_parts, pl1=pl1, tq=tq)
    for k in ("B", "A"):
        td = -2 * hv.vec_dot(vec_of(fb, res[k]["c"]), Y) / N
        out[k] = dict(E2=res[k]["E2"], td=td, pwf=td + tq, ver=pl1 - td - tq)
        print(f"  form {k}: E' {fmt(res[k]['E2'], 12)}  -2<dpsi|R.grad Phi>/N = {mp.nstr(td, 14)}  P_pwf(0) = "
              f"{mp.nstr(td + tq, 14)}  P_L1(0) - P_pwf(0) = {mp.nstr(pl1 - td - tq, 14)}  ({time.time() - t0:.0f} s)",
              flush=True)
    return out


if __name__ == "__main__":
    mp.mp.dps = ea.DPS
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        print("identity H_A f - H_B f = (Z/2)(1/r1 + 1/r2)(H - E) f (SymPy, Breit left out):", flush=True)
        identity_check()
        check(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    elif cmd == "first":
        for om in sys.argv[2:]:
            first(int(om))
    elif cmd == "single":
        for om in sys.argv[2:]:
            single(int(om))
    elif cmd == "k0":
        for om in sys.argv[2:]:
            closed_k0(int(om))
    elif cmd == "pwf0":
        for om in sys.argv[2:]:
            pwf_k0(int(om))
    elif cmd == "steep":
        a = sys.argv[2:]
        steep(int(a[0]), int(a[1]), a[2], int(a[3]), int(a[4]) if len(a) > 4 else 4,
              max_c=int(a[5]) if len(a) > 5 else 0)
    else:
        raise SystemExit(__doc__)
