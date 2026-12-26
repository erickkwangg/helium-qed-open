"""W3c (blind checker), run 77: the second-order term of YPP18 appendix A's printed D1 of P_L1 for helium 2³P,
-2 Z <H_A (E - H)'^-1 (K1 + K2)> with K_a = (r_a/r_a^3) . grad_a, and E4 = <H_A>, on the shared 2³P states with run 69's
delta psi; then appendix A's D1 under section 12's reading (b) with run 76's first-order terms (NOTES.md section 92).
Blind to the lead (section 0). Every helium number here is an estimate on finite bases; the checks compare two routes to
one exact quantity. No integral over k, no value of E_L1, no QED number.

The term. Every operator in it is a scalar, so for a P state it is the component average, and with
delta psi_A = (E - H)'^-1 (H_A - <H_A>) Phi = sum_i c_i F_i (run 69's bordered solve, he_2p_dpsi.solve, on R3c's ³Pᵒ
functions F_i; form (A) is the H_B source plus he_2p_dpsi.a_shift's (Z/2)(1/r1 + 1/r2)(H - E) Phi term, form (B) the
H_B source alone; they meet for an exact eigenstate),

    T2 = -2 Z <delta psi_A|(K1 + K2) Phi> / <Phi|Phi> = -4 Z sum_i c_i k_i / N,   k_i = <F_i|K1 Phi> / pi^2,

since F_i and Phi are both antisymmetric under exchange, so <F_i|K2 Phi> = <F_i|K1 Phi> (checked below, by the electron-2
form of the same code), and N = x^T S x = <Phi|Phi>/pi^2 (po.py's normalization, the same as he_pl1_ver's integrals).

k_i by an exact identity. With g = 1/r1, lap1(g f) = g lap1 f + 2 grad1 g . grad1 f + f lap1 g, and grad1 g = -r1/r1^3,
lap1 g = -4 pi delta3(r1), so K1 f = (1/2)[r1^-1 lap1 f - lap1(f/r1) - 4 pi delta3(r1) f]. Green's identity over
r1 > eps moves the second Laplacian onto F (F is continuous at r1 = 0, so lap1 F has no delta part; the surface term
gives the delta term back):

    <F|K1 Phi> = (1/2)[<F|r1^-1 lap1 Phi> - <lap1 F|r1^-1 Phi> - <F Phi 4 pi delta3(r1)>].

Every integrand has r1^-2 at worst, so he_pl1_ver.vec_dot (he_pl2's exact integrals with he_pl3_sub's closed-form r1^-2, at
50 digits) takes them as they are, with lap1 of a vector function from he_pl1_ver.lap_parts. The delta term, over
pi^2, is 16 m4(b, v), with v = V2(0, r2, r2) and b = B(0, r2, r2) for Phi = x1 V1 + x2 V2 and F = x1 A + x2 B
(sum_m x2^m x2^m = r2^2; m4(f, g) = Int r2^4 f g dr2, he_2p_d2._m). For electron 2 the same with r2^-1, lap2 and the
functions at r2 = 0.

The direct route (`k_direct`, a check of the identity and of the code): K1 Phi = x1 [V1/r1^3 + (d1 V1 + C1 dr V1)/r1^2]
+ x2 (d1 V2 + C1 dr V2)/r1^2 with C1 = (r1^2 - r2^2 + r^2)/(2 r1 r), dotted with F (he_own_d.dot) and integrated by
he_own_d.fp_integral (double precision, closed angular average, finite part at r1 > eps): its singular coefficients must
vanish, since the r1^-3 monomials cancel at r1 = 0. On F = Phi it must give <Phi|K1 Phi> = -(1/2) <|Phi|^2 4 pi delta3(r1)>
(by parts), which the identity route meets by construction, so there it tests the direct route only.

D1 under reading (b): run 76's doubled first-order terms and p delta p term (he_2p_d1_output.txt, by omega) plus
E4 (2 <1/r> - 4 E) with E4 = <H_A> of the same solve, plus T2 in form (A).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py check [OMEGA]            (the checks; small bases)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py ha [OMEGA]               (H_A's source from its parts
          against run 69's form (A) source; `ha_check`; output he_2p_t2_ha_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py rows WORKERS OMEGA ...      (response: the shared basis at
          OMEGA plus run 69's ladder r4, steep degree 3, c <= 1; T2 in both forms, by rungs at omega 5; rows stored in
          he_2p_t2_rows.json; output he_2p_t2_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py psteep WORKERS PLADDER PDEG [norungs] OMEGA ...   (run
          69's set plus `psteep_set(PLADDER, PDEG)`, steep functions on the p electron, with their rungs unless
          norungs; rows in he_2p_t2_ladder_rows.json, output he_2p_t2_psteep_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py td0 WORKERS OMEGA ...   (P_pwf's delta psi part at k = 0
          with and without psteep_set; `td0_check`; output he_2p_t2_td0_output.txt)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_t2.py ladder WORKERS LADDER DEG MAX_C OMEGA ...   (the same on
          another ladder of he_2p_dpsi.LADDERS or steep set, with its rungs; rows in he_2p_t2_ladder_rows.json, output
          he_2p_t2_ladder_output.txt)
"""
import json
import math
import multiprocessing as mpc
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_2p_dpsi as dp  # noqa: E402  (sets the paths to R3c's code and helium/wavefunctions)
import he_2p_d1 as hd1  # noqa: E402
import he_2p_d2 as d2  # noqa: E402
import he_own_d as OD  # noqa: E402

hv, hp, po, ea = dp.hv, dp.hp, dp.po, dp.ea
Q = flint.fmpq
Z = dp.Z
W_INV = {1: {(-1, 0, 0): Q(1)}, 2: {(0, -1, 0): Q(1)}}
C1R = {(-1, 0, -1): Q(1, 2), (-3, 2, -1): Q(-1, 2), (-3, 0, 1): Q(1, 2)}        # C1 / r1^2
LADDER, DEG, MAX_C = "r4", 3, 1                                                 # run 69's ladder
ROWS = os.path.join(HERE, "he_2p_t2_rows.json")
LADDER_ROWS = os.path.join(HERE, "he_2p_t2_ladder_rows.json")


def psteep_set(ladder, deg, betas=("2", "5/2"), max_a=1, max_c=1):
    """Steep functions on the p electron: x1 r1^a r2^b r^c e^(-kappa r1 - beta r2), kappa on he_2p_dpsi's LADDER, beta in
    BETAS, a + b + c <= DEG, a <= MAX_A, c <= MAX_C (po.po_set with the steep exponent on the x1 electron). Run 69's
    ladder puts kappa on the s electron only; a ladder of x1 e^(-kappa r1) follows delta psi_A's (Z/4)(x1/r1) behaviour
    at the p electron's nucleus (run 75's 2p delta phi_A has that term), which x1 r1^a, a >= 0, cannot."""
    fs = []
    for kap in dp.LADDERS[ladder]:
        for be in betas:
            fs += [f for f in po.po_set(deg, kap, be, max_c=max_c) if f.a <= max_a]
    return fs


def swap(f):
    return {(key[1], key[0]): {(q, p, s): v for (p, q, s), v in m.items()} for key, m in f.items()}


def at_zero(f, e):
    """f at r_e = 0 (r = the other r) as {(n, B): c}, exact."""
    return hd1.at_r1_zero(f if e == 1 else swap(f))


class PhiSide:
    """Phi = x1 V1 + x2 V2 with its two Laplacians and its values at each nucleus."""

    def __init__(self, vec):
        (L1, L2), (M1, M2) = hv.lap_parts(vec)
        self.vec = vec
        self.phi = (vec.V[1], vec.V[2])
        self.lap = {1: (L1, L2), 2: (M1, M2)}
        self.at0 = {1: at_zero(vec.V[2], 1), 2: at_zero(vec.V[1], 2)}


def k_entry(F, ps, e=1):
    """<F|K_e Phi>/pi^2 for a Vec F, by the identity (exact integrals at mp.mp.dps)."""
    X = (F.V[1], F.V[2])
    LF = hv.lap_parts(F)[e - 1]
    ta = hv.vec_dot(X, ps.lap[e], W_INV[e])
    tb = hv.vec_dot(LF, ps.phi, W_INV[e])
    b = at_zero(F.V[2] if e == 1 else F.V[1], e)
    dterm = d2._m(4, b, ps.at0[e])
    return (ta - tb) / 2 - 8 * hp._mpf(dterm)


def k_direct(F, vec, **kw):
    """<F|K1 Phi>/pi^2 by the direct finite-part quadrature, and the singular coefficients (over pi^2)."""
    V1, V2 = vec.V[1], vec.V[2]
    U1 = hp.fadd(hp.fadd(hp.fmulmono(V1, {(-3, 0, 0): Q(1)}), hp.fmulmono(hp.fd1(V1), {(-2, 0, 0): Q(1)})),
                 hp.fmulmono(hp.fdr(V1), C1R))
    U2 = hp.fadd(hp.fmulmono(hp.fd1(V2), {(-2, 0, 0): Q(1)}), hp.fmulmono(hp.fdr(V2), C1R))
    S = OD.dot((F.V[1], F.V[2]), (hp.clean(U1), hp.clean(U2)))
    v, c2, c1, _ = OD.fp_integral(S, **kw)
    return v / math.pi ** 2, c2 / math.pi ** 2, c1 / math.pi ** 2


_G = {}


def _kworker(idx):
    mp.mp.dps = ea.DPS
    fb, ps = _G["fb"], _G["ps"]
    return [(i, mp.nstr(k_entry(hv.basis_vec(fb[i]), ps, 1), ea.DPS + 5)) for i in idx]


def k_vector(fb, state, workers=2):
    """k_i = <F_i|K1 Phi>/pi^2 for every F_i of fb (mpf at ea.DPS)."""
    mp.mp.dps = ea.DPS
    dp.hb.install()
    _G.clear()
    _G["fb"] = fb
    _G["ps"] = PhiSide(state.vec)
    n = len(fb)
    chunks = [list(range(i, n, 4 * workers)) for i in range(4 * workers)]
    res = {}
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            for part in pool.imap_unordered(_kworker, chunks):
                res.update(dict(part))
    else:
        for part in map(_kworker, chunks):
            res.update(dict(part))
    return [mp.mpf(res[i]) for i in range(n)]


def t2_of(r, kk):
    """T2 = -4 Z sum c_i k_i / N from a he_2p_dpsi.solve result."""
    cm = [mp.mpf(ci.str(60, radius=False)) for ci in r["c"]]
    N = mp.mpf(r["N"].str(60, radius=False))
    return -4 * Z * mp.fsum(ci * ki for ci, ki in zip(cm, kk)) / N


def check(omega=2, n_sample=4, seed=77):
    """The identity route against the direct quadrature, electron 1 against electron 2, and <Phi|K1 Phi>."""
    import random
    mp.mp.dps = ea.DPS
    dp.hb.install()
    st = dp.State(omega)
    ps = PhiSide(st.vec)
    fb = dp.phi_basis(omega) + dp.steep_set(LADDER, DEG, max_c=MAX_C)
    rng = random.Random(seed)
    nphi = len(dp.phi_basis(omega))
    steep_lo = [i for i in range(nphi, len(fb)) if str(fb[i].beta) in ("8", "32")]
    idx = rng.sample(range(nphi), n_sample) + rng.sample(steep_lo, n_sample)
    out = {"omega": omega, "pairs": []}
    for i in idx:
        F = hv.basis_vec(fb[i])
        k1 = k_entry(F, ps, 1)
        k2 = k_entry(F, ps, 2)
        kd, c2, c1 = k_direct(F, st.vec)
        out["pairs"].append(dict(i=i, prim=dp.key(fb[i]), k1=k1, k2=k2, kd=kd, c2=c2, c1=c1))
    # <Phi|K1 Phi>/<Phi|Phi> = -d0/2 by parts; the direct route on Phi
    m4 = hp._mpf(d2._m(4, ps.at0[1], ps.at0[1]))
    N = hv.vec_dot(ps.phi, ps.phi)
    out["phi_k1_identity"] = k_entry(st.vec, ps, 1) / N
    out["minus_d0_half"] = -8 * m4 / N
    kd, c2, c1 = k_direct(st.vec, st.vec)
    out["phi_k1_direct"] = (kd / float(N), c2, c1)
    # T2 divides sum c_i k_i (he_pl1_ver's integrals) by N = x^T S x (po.py's exact S): the two norms must agree
    old = flint.ctx.prec
    flint.ctx.prec = dp.PREC
    try:
        _, S = po.build_matrices(st.basis, Z, sign=-1, lam=1)
        xa = flint.arb_mat([[flint.arb(v)] for v in st.xq])
        out["N_po"] = mp.mpf((xa.transpose() * flint.arb_mat(S) * xa)[0, 0].str(50, radius=False))
    finally:
        flint.ctx.prec = old
    out["N_vec"] = N
    return out


def ha_direct(F, ps, E):
    """<F|H_A Phi>/pi^2 from H_A's four parts (he_ea.py's H_A, Breit term included), with this file's K part:
    H_A = -(1/2)(E - V)^2 + (1/4) lap1 lap2 - (Z/4)(K1 + K2) - (1/2) p1 B p2, V = -Z/r1 - Z/r2 + 1/r; <F|lap1 lap2 Phi> =
    <lap1 F|lap2 Phi> (lap2 Phi has no 1/r1 term), <F|p1 B p2 Phi> = he_pl1_ver.breit(F, Phi). E an fmpq."""
    X = (F.V[1], F.V[2])
    W = {(0, 0, 0): E, (-1, 0, 0): Q(Z), (0, -1, 0): Q(Z), (0, 0, -1): Q(-1)}            # E - V
    mult = -hv.vec_dot(X, ps.phi, hv.mul(W, W)) / 2
    lap = hv.vec_dot(hv.lap_parts(F)[0], ps.lap[2]) / 4
    kk = -mp.mpf(Z) / 4 * (k_entry(F, ps, 1) + k_entry(F, ps, 2))
    br = -hv.breit(F, ps.vec) / 2
    return dict(mult=mult, lap=lap, K=kk, breit=br, total=mult + lap + kk + br)


def ha_check(omega=2, n_sample=3, seed=770):
    """H_A's source assembled from its parts here against run 69's form (A) source, the H_B elements
    (he_pl1_fast.element via he_2p_dpsi.raw_source) plus a_shift's (Z/2)<F|(1/r1 + 1/r2)(H - E) Phi>: by run 69's
    SymPy identity H_A f - H_B f = (Z/2)(1/r1 + 1/r2)(H - E) f for every f, they must agree on any Phi, not only on an
    eigenstate. This ties the K part's normalization, and its sign inside H_A, to two other codes."""
    import random
    mp.mp.dps = ea.DPS
    dp.hb.install()
    st = dp.State(omega)
    ps = PhiSide(st.vec)
    fb = dp.phi_basis(omega) + dp.steep_set(LADDER, DEG, max_c=MAX_C)
    nphi = len(dp.phi_basis(omega))
    rng = random.Random(seed)
    idx = rng.sample(range(nphi), n_sample) + rng.sample(range(nphi, len(fb)), n_sample)
    sub = [fb[i] for i in idx]
    raw = dp.raw_source(sub, st, workers=1)
    shift = dp.a_shift(sub, st, workers=1)
    old = flint.ctx.prec
    flint.ctx.prec = dp.PREC
    try:
        E = flint.arb(st.Eq)
        ref = [dp.hf.combine(h, q, s_, E)[0] + sh[1] for (h, q, s_), sh in zip(raw, shift)]
        ref = [mp.mpf(r.str(60, radius=False)) for r in ref]
    finally:
        flint.ctx.prec = old
    out = []
    for i, prim, r in zip(idx, sub, ref):
        d = ha_direct(hv.basis_vec(prim), ps, st.Eq)
        out.append(dict(i=i, prim=dp.key(prim), direct=d["total"], ref=r, parts=d))
    return out


def td0_check(om, workers=4, pladder="r4", pdeg=3):
    """P_pwf's delta psi part at k = 0 in run 69's length form, -2 <delta psi|R . grad Phi>/N (he_2p_dpsi.closed_k0's
    route: rgrad, vec_of), on run 69's response set and with psteep_set added, in both forms: how much the p electron's
    (Z/4)(x_a/r_a) behaviour moves the integrand's delta psi part (an estimate on finite bases)."""
    mp.mp.dps = ea.DPS
    dp.hb.install()
    st = dp.State(om)
    extra = psteep_set(pladder, pdeg)
    fb = dp.phi_basis(om) + dp.steep_set(LADDER, DEG, max_c=MAX_C) + extra
    raw = dp.raw_source(fb, st, workers)
    shift = dp.a_shift(fb, st, workers)
    Y = dp.rgrad(st.vec)
    X = (st.vec.V[1], st.vec.V[2])
    N = hv.vec_dot(X, X)
    out = {}
    for label, n in (("run 69's set", len(fb) - len(extra)), ("with p-steep", len(fb))):
        for form in ("B", "A"):
            sh = None if form == "B" else [v[1] for v in shift[:n]]
            r = dp.solve(fb[:n], st, raw[:n], sh)
            td = -2 * hv.vec_dot(dp.vec_of(fb[:n], r["c"]), Y) / N
            out[(label, form)] = (n, td, r["E2"])
            print(f"   omega {om}, {label} (N {n}), form ({form}): -2<dpsi|R.grad Phi>/N {mp.nstr(td, 13)}, "
                  f"E' {dp.fmt(r['E2'], 12)}", flush=True)
    return out


def run76_first_order(path=os.path.join(HERE, "he_2p_d1_output.txt")):
    """Run 76's doubled first-order sum, E4's factor and the p delta p term under (b), by omega (its stored output)."""
    out, om = {}, None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"omega (\d+):", line)
        if m:
            om = int(m.group(1))
            continue
        m = re.search(r";  sum (-?[\d.]+);  E4 factor \(2<1/r> - 4E\) (-?[\d.]+)", line)
        if m and om is not None:
            out.setdefault(om, {})["sum"] = mp.mpf(m.group(1))
            out[om]["e4fac"] = mp.mpf(m.group(2))
        m = re.search(r"\(b\) l1 = 0 (-?[\d.]+), no projection", line)
        if m and om is not None:
            out.setdefault(om, {})["pdp_b"] = mp.mpf(m.group(1))
    return out


def one_row(om, workers=2, first=None, rung_study=False, verbose=True, ladder=LADDER, deg=DEG, max_c=MAX_C,
            extra=(), extra_rungs=0):
    """T2 in both forms, <H_A>, <H_B>, E'_A, E'_B and (with run 76's terms) D1 under (b) on Phi(om) with run 69's
    response basis; a dict of strings (20 digits)."""
    mp.mp.dps = ea.DPS
    first = run76_first_order() if first is None else first
    t0 = time.time()
    dp.hb.install()
    st = dp.State(om)
    nphi = len(dp.phi_basis(om))
    fb = dp.phi_basis(om) + dp.steep_set(ladder, deg, max_c=max_c) + list(extra)
    raw = dp.raw_source(fb, st, workers)
    shift = dp.a_shift(fb, st, workers)
    t1 = time.time()
    kk = k_vector(fb, st, workers)
    t2 = time.time()
    res = {}
    for form, sh in (("B", None), ("A", [s[1] for s in shift])):
        r = dp.solve(fb, st, raw, sh)
        res[form] = dict(n=r["n"], E1=r["E1"], E2=r["E2"], T2=t2_of(r, kk), resid=r["resid"])
    t3 = time.time()
    if verbose:
        print(f"omega {om}, ladder {ladder}, steep degree {deg}, c <= {max_c}: N {len(fb)} (Phi's {nphi} + {len(fb) - nphi} steep, of them {len(extra)} p-steep), sources {t1 - t0:.0f} s, "
              f"k {t2 - t1:.0f} s, solves {t3 - t2:.0f} s", flush=True)
        for form in ("A", "B"):
            x = res[form]
            print(f"   form ({form}): <H_{form}> {dp.fmt(x['E1'], 13)}, E'_{form} {dp.fmt(x['E2'], 13)}, "
                  f"T2 {mp.nstr(x['T2'], 13)}, solve residual {dp.fmt(x['resid'], 2)}", flush=True)
    rec = {"N": len(fb), "N_phi": nphi, "ladder": ladder, "deg": deg, "max_c": max_c, "N_psteep": len(extra),
           **{f"{k}_{f}": dp.fmt(res[f][k], 20) if k != "T2" else mp.nstr(res[f][k], 20)
              for f in ("A", "B") for k in ("E1", "E2", "T2")}}
    fo = first.get(om)
    if fo:
        e4t = mp.mpf(res["A"]["E1"].str(30, radius=False)) * fo["e4fac"]
        d1b = fo["sum"] + e4t + fo["pdp_b"] + res["A"]["T2"]
        e4b = mp.mpf(res["B"]["E1"].str(30, radius=False)) * fo["e4fac"]
        d1b_B = fo["sum"] + e4b + fo["pdp_b"] + res["B"]["T2"]
        if verbose:
            print(f"   with run 76's first-order sum {mp.nstr(fo['sum'], 13)} and p delta p (b) "
                  f"{mp.nstr(fo['pdp_b'], 12)}: E4 term {mp.nstr(e4t, 12)}; D1 under (b), form (A): {mp.nstr(d1b, 12)} "
                  f"(form (B)'s E4 and T2: {mp.nstr(d1b_B, 12)})", flush=True)
        rec.update({"E4_term_A": mp.nstr(e4t, 20), "D1_b_A": mp.nstr(d1b, 20), "D1_b_B": mp.nstr(d1b_B, 20)})
    if extra_rungs:                          # the extra set's rungs (in order), on top of the whole s-steep ladder
        per = len(extra) // extra_rungs
        n0 = len(fb) - len(extra)
        rs = []
        for nr in range(extra_rungs):
            n = n0 + nr * per
            r = dp.solve(fb[:n], st, raw[:n], [s[1] for s in shift[:n]])
            rs.append((nr, n, t2_of(r, kk[:n]), r["E2"]))
        if verbose:
            print(f"   extra rungs (form (A); rung {extra_rungs} above): " + "; ".join(
                f"{nr}: N {n}, T2 {mp.nstr(t, 12)}, E'_A {dp.fmt(e2, 12)}" for nr, n, t, e2 in rs), flush=True)
        rec["extra_rungs_A"] = [[nr, n, mp.nstr(t, 20), dp.fmt(e2, 20)] for nr, n, t, e2 in rs]
    if rung_study:
        per = len(dp.steep_set(ladder, deg, max_c=max_c)) // len(dp.LADDERS[ladder])
        rs = []
        for nr in range(len(dp.LADDERS[ladder])):
            n = nphi + nr * per
            r = dp.solve(fb[:n], st, raw[:n], [s[1] for s in shift[:n]])
            rs.append((nr, n, t2_of(r, kk[:n]), r["E2"]))
        if verbose:
            print(f"   rungs (form (A); rung {len(dp.LADDERS[ladder])} above): " + "; ".join(
                f"{nr}: N {n}, T2 {mp.nstr(t, 12)}, E'_A {dp.fmt(e2, 12)}" for nr, n, t, e2 in rs), flush=True)
        rec["rungs_A"] = [[nr, n, mp.nstr(t, 20), dp.fmt(e2, 20)] for nr, n, t, e2 in rs]
    return rec


def rows(omegas, workers=2, rung_study=(), ladder=LADDER, path=ROWS, deg=DEG, max_c=MAX_C):
    first = run76_first_order()
    for om in omegas:
        name = str(om) if (ladder, deg, max_c) == (LADDER, DEG, MAX_C) else f"{om} {ladder} deg {deg} c {max_c}"
        rec = one_row(om, workers, first, om in rung_study, ladder=ladder, deg=deg, max_c=max_c)
        stored = json.load(open(path)) if os.path.exists(path) else {}       # read again: other runs may have written
        stored[name] = rec
        with open(path, "w") as fh:
            json.dump(stored, fh, indent=1)


def main(argv):
    if argv and argv[0] == "check":
        res = check(int(argv[1]) if len(argv) > 1 else 2)
        print(f"check omega {res['omega']}: <F|K1 Phi>/pi^2 by the identity (k1), by the electron-2 form (k2) and by the "
              f"direct finite-part quadrature (kd; singular coefficients c2, c1, over pi^2)")
        for p in res["pairs"]:
            print(f"   {p['prim']}: k1 {mp.nstr(p['k1'], 18)}, k2 - k1 {mp.nstr(p['k2'] - p['k1'], 3)}, "
                  f"kd/k1 - 1 {float(p['kd'] / p['k1'] - 1):.2e}, c2 {p['c2']:.1e}, c1 {p['c1']:.1e}")
        kd, c2, c1 = res["phi_k1_direct"]
        print(f"   <Phi|K1 Phi>/<Phi|Phi>: identity {mp.nstr(res['phi_k1_identity'], 18)}, -d0/2 "
              f"{mp.nstr(res['minus_d0_half'], 18)}, direct {kd:.15f} (c2 {c2:.1e}, c1 {c1:.1e})")
        print(f"   N: po.py's x^T S x {mp.nstr(res['N_po'], 20)}, he_pl1_ver.vec_dot {mp.nstr(res['N_vec'], 20)}, "
              f"relative gap {mp.nstr(res['N_vec'] / res['N_po'] - 1, 3)}")
    elif argv and argv[0] == "ha":
        res = ha_check(int(argv[1]) if len(argv) > 1 else 2)
        print("H_A's source <F|H_A Phi>/pi^2 from its parts (mult, lap, K by this file, Breit) against run 69's form (A) "
              "source (H_B elements plus a_shift), on Phi's basis and the ladder's functions:")
        for p in res:
            pp = p["parts"]
            print(f"   {p['prim']}: direct {mp.nstr(p['direct'], 20)}, relative gap {mp.nstr(p['direct'] / p['ref'] - 1, 3)}"
                  f"; parts mult {mp.nstr(pp['mult'], 8)}, lap {mp.nstr(pp['lap'], 8)}, K {mp.nstr(pp['K'], 8)}, "
                  f"Breit {mp.nstr(pp['breit'], 8)}")
    elif argv and argv[0] == "psteep":          # psteep WORKERS PLADDER PDEG OMEGA ...: run 69's set plus p-steep functions
        pl, pdeg = argv[2], int(argv[3])
        extra = psteep_set(pl, pdeg)
        print(f"W3c run 77: T2 with run 69's response set plus {len(extra)} p-steep functions (ladder {pl}, degree {pdeg}, "
              "a <= 1, c <= 1, beta 2 and 5/2; `psteep_set`), a basis check (NOTES.md section 92). Estimates on finite "
              "bases.", flush=True)
        first = run76_first_order()
        norungs = argv[4] == "norungs"                # psteep WORKERS PLADDER PDEG norungs OMEGA ...: no rung study
        for om in [int(a) for a in argv[5 if norungs else 4:]]:
            rec = one_row(om, int(argv[1]), first, False, extra=extra,
                          extra_rungs=0 if norungs else len(dp.LADDERS[pl]))
            stored = json.load(open(LADDER_ROWS)) if os.path.exists(LADDER_ROWS) else {}
            stored[f"{om} r4 deg 3 c 1 + psteep {pl} deg {pdeg}"] = rec
            with open(LADDER_ROWS, "w") as fh:
                json.dump(stored, fh, indent=1)
    elif argv and argv[0] == "td0":               # td0 WORKERS OMEGA ...: P_pwf's delta psi part at k = 0, +- p-steep
        print("W3c run 77: P_pwf's delta psi part at k = 0, -2<delta psi|R.grad Phi>/N (run 69's length form), on run 69's "
              "response set and with psteep_set(r4, 3) added (NOTES.md section 92). Estimates on finite bases.", flush=True)
        for om in [int(a) for a in argv[2:]]:
            td0_check(om, int(argv[1]))
    elif argv and argv[0] == "rows":
        workers = int(argv[1])
        oms = [int(a) for a in argv[2:]]
        print("W3c run 77: the second-order term T2 = -2Z<delta psi_A|(K1 + K2) Phi>/<Phi|Phi> of appendix A's printed D1 "
              "for 2³P, E4 = <H_A>, and D1 under reading (b) with run 76's first-order terms (NOTES.md section 92). "
              f"Response: Phi's shared basis plus ladder {LADDER}, steep degree {DEG}, c <= {MAX_C} (run 69's). "
              "Estimates on finite bases.", flush=True)
        rows(oms, workers, rung_study=(5,))
    elif argv and argv[0] == "ladder":       # ladder WORKERS LADDER DEG MAX_C OMEGA ...: another steep ladder or set
        deg, max_c = int(argv[3]), int(argv[4])
        print(f"W3c run 77: T2 on ladder {argv[2]} (steep degree {deg}, c <= {max_c}), a ladder check (NOTES.md "
              "section 92). Estimates on finite bases.", flush=True)
        rows([int(a) for a in argv[5:]], int(argv[1]), rung_study=tuple(int(a) for a in argv[5:]), ladder=argv[2],
             path=LADDER_ROWS, deg=deg, max_c=max_c)


if __name__ == "__main__":
    main(sys.argv[1:])
