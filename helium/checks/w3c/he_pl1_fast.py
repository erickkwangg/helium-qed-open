"""W3c run 27: the H_B and Q_B matrices of P_ver for helium 2³S, faster, and split so that one build serves every psi
(NOTES.md section 38). Blind to the lead. No integral over k and no value of E_L1.

Run 26 (he_pl1_hb.py, NOTES.md section 37) built H_B and Q_B on rule HE-E2's `half` basis (N 848) in 27 minutes on four
workers, 17.9 ms per element and worker. What was left was Python overhead: every element made about 120 calls of
he_pl1_ver.integ, each of which rebuilt its weight monomials (pe.mul), turned its two functions into flint polynomials,
expanded the product and summed it monomial by monomial in mpmath. This file changes no formula. It writes each form of
he_pl1_ver as a list of terms (coefficient, function of V, weight, function of W, kernel e), and per element:

  * the weights are flint polynomials built once at import; the functions of each basis vector once per vector (`PV`);
  * the products are accumulated exactly (fmpq coefficients) in one polynomial per exponent pair (A, B) and kernel e,
    so that every distinct integral is used once per element, not once per term;
  * the sum over monomials is done in arb (python-flint) at PREC bits, with each integral converted to arb once
    (from he_pl2.integral, run 26's fast integrals installed).

E enters H_B and Q_B only through (E - V)(E - 1/r) in H_B's first term and -E/2 in Q_B, so with
S = <F|F'>, Qm = <F|Q|F'> (Q = -(Z/4)(1/r1 + 1/r2) + 1/(2 r)) and HB0 = H_B at E = 0,

    H_B(E) = HB0 - (E^2/2) S + 2 E Qm,    Q_B(E) = Qm - (E/2) S

exactly (the E-linear part of -(1/2)(E - V)(E - 1/r) is (E/2)(V + 1/r) = E (-(Z/2)(1/r1 + 1/r2) + 1/r) = 2 E Q). So the
matrix M = H_B - 2 k Q_B - (k^2/2 + <H_B>) S of P_ver,N(k) is HB0 + 2 (E - k) Qm - [(E - k)^2/2 + <H_B>] S, and one build
of HB0 and Qm serves every psi. Every basis of rule HE-E2 lies inside `halfx2` at omega 7 (NOTES.md section 37), so
their matrices are sub-matrices of one build there (`sub`).

Checks (`check`): on random elements of `halfx2` at omega 7 (steep x steep, psi's pair x steep, psi's pair x psi's pair),
every H_B part and Q_B at psi = S(7)'s E against run 26's route (he_pl1_ver's forms with he_pl1_hb's fast integrals),
and S against R3c's exact overlap (po.py). `build` makes HB0, Qm and S by groups of exponent classes, as run 26's.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_fast.py check
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_fast.py timing
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_fast.py basis LADDER OMEGA WORKERS OMEGA_PSI [OMEGA_PSI ...]
          (HB0, Qm on he_pl2_ladder.basis(OMEGA, LADDER, 4, 1, 1), then P_ver,N(k) at he_pl1_ver.KS for each psi)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_fast.py solvecost LADDER OMEGA OMEGA_PSI
          (the cost and accuracy of the 320-bit solves against lower precisions and flint's approximate solve)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl1_fast.py family [WORKERS]
          (one build on halfx2 at omega 7, then P_ver,N(k) at he_pl1_ver.KS on every basis of rule HE-E2 as
          sub-matrices, psi = S(max(5, omega)); at omega 7 on half and halfx also the k = 0 guard with run 24's P_pwf,N(0))
Every number this file prints is an estimate on a finite basis, except the checks, which compare two routes to the same
exact quantity.
"""
import multiprocessing as mpc
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_hb as hb  # noqa: E402
import he_pl1_ver as hv  # noqa: E402

ea, hp, po = hv.ea, hv.hp, hv.po
Q = flint.fmpq
Z = hv.Z
SH3 = 3 * hv.SH                  # every term is (function of V) x (weight) x (function of W), so the shift is 3 SH
PREC = 240                       # bits for the sums over monomials (DPS 50 is 166 bits)
QQ = {(-1, 0, 0): Q(-Z, 4), (0, -1, 0): Q(-Z, 4), (0, 0, -1): Q(1, 2)}           # Q = Q_B + E/2
VR = {(-1, 0, -1): Q(-Z), (0, -1, -1): Q(-Z), (0, 0, -2): Q(1)}                    # V / r


def P(m):
    return hv._poly(m)


def field(f):
    """A function dict {(alpha, beta): monomials} as {(alpha, beta): flint polynomial}, zero parts dropped."""
    return {key: P(m) for key, m in f.items() if any(v != 0 for v in m.values())}


# ---------------------------------------------------------------------------------------------------------------
# weights, built once

_WC = {}


def W(*ds):
    """The flint polynomial of the product of monomial dicts ds (cached by their identities)."""
    key = tuple(sorted(id(d) for d in ds))
    w = _WC.get(key)
    if w is None:
        w = P(hv.mm(*ds))
        _WC[key] = (w, ds)              # keep ds alive so that their ids stay unique
        return w
    return w[0]


G, RHO, REM, INV, RM1, RM2, F12, ONE, QUARTER = hv.G, hv.RHO, hv.REM, hv.INV, hv.RM1, hv.RM2, hv.F12, hv.ONE, hv.QUARTER


class PV:
    """The functions of one ³Pᵒ basis vector V^j = x1^j A + x2^j B (he_pl1_ver.Vec) as flint polynomials."""

    def __init__(self, V):
        self.V = {a: field(V.V[a]) for a in (1, 2)}
        self.d = {e: {a: field(V.d[e][a]) for a in (1, 2)} for e in (1, 2)}
        self.Zr = {a: field(V.Zr[a]) for a in (1, 2)}
        L, M = hv.lap_parts(V)
        self.L = (field(L[0]), field(L[1]))
        self.M = (field(M[0]), field(M[1]))


class Acc:
    """Sum of c (f w g) over terms, kept exactly per (A, B, e)."""

    __slots__ = ("d",)

    def __init__(self):
        self.d = {}

    def add(self, c, F, w, Gf, e=0):
        d = self.d
        for (fa, fb), pf in F.items():
            pfw = pf * w
            if c != 1:
                pfw = pfw * c
            for (ga, gb), pg in Gf.items():
                k = (fa + ga, fb + gb, e)
                prod = pfw * pg
                cur = d.get(k)
                if cur is None:
                    d[k] = prod
                else:
                    cur.iadd(prod)                 # in place (Python's += would rebind cur only)


_IC = {}


def _iarb(i, j, k, e, A, B):
    key = (i, j, k, e, A, B)
    v = _IC.get(key)
    if v is None:
        x = hp.integral(i, j, k - 3, 2, A, B) if e == 2 else hp.integral(i, j, k, 0, A, B)
        v = flint.arb(mp.nstr(x, ea.DPS + 8))
        _IC[key] = v
    return v


def evaluate(acc):
    """Int of the accumulated sum / pi^2, as an arb at PREC bits."""
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    tot = flint.arb(0)
    try:
        for (A, B, e), p in acc.d.items():
            if p.is_zero():
                continue
            As, Bs = str(A), str(B)
            for (i, j, k), v in zip(p.monoms(), p.coeffs()):
                tot += flint.arb(v) * _iarb(int(i) - SH3, int(j) - SH3, int(k) - SH3, e, As, Bs)   # monoms are fmpz
    finally:
        flint.ctx.prec = old
    return tot


# ---------------------------------------------------------------------------------------------------------------
# the forms of he_pl1_ver, as terms

def t_mult(acc, c, V, Wv, M):
    for a in (1, 2):
        for cc in (1, 2):
            acc.add(c, V.V[a], W(M, G[(a, cc)]), Wv.V[cc])


def t_grad(acc, c, V, e, Wv, f, w):
    """c sum_ij Int w d_{e i} V^j d_{f i} W^j (he_pl1_ver.grad_form)."""
    se, sf = (1 if e == 1 else -1), (1 if f == 1 else -1)
    S, S2 = V.V[e], Wv.V[f]
    acc.add(3 * c, S, W(w), S2)
    for cc in (1, 2):
        acc.add(c, S, W(w, G[(cc, f)], INV[f]), Wv.d[f][cc])
        acc.add(sf * c, S, W(w, RHO[cc], RM1), Wv.Zr[cc])
    for a in (1, 2):
        acc.add(c, V.d[e][a], W(w, G[(a, e)], INV[e]), S2)
        acc.add(se * c, V.Zr[a], W(w, RHO[a], RM1), S2)
    for a in (1, 2):
        for cc in (1, 2):
            g = G[(a, cc)]
            acc.add(c, V.d[e][a], W(w, g, G[(e, f)], INV[e], INV[f]), Wv.d[f][cc])
            acc.add(sf * c, V.d[e][a], W(w, g, RHO[e], INV[e], RM1), Wv.Zr[cc])
            acc.add(se * c, V.Zr[a], W(w, g, RHO[f], INV[f], RM1), Wv.d[f][cc])
            acc.add(se * sf * c, V.Zr[a], W(w, g), Wv.Zr[cc])


def t_rho_rho(acc, c, F, Gf, x, y, *extra):
    acc.add(c, F, W(*extra, QUARTER), Gf, e=2)
    acc.add(c, F, W(*extra, REM[(x, y)]), Gf)


def t_breit2(acc, c, V, Wv):
    S, S2 = V.V[1], Wv.V[2]
    acc.add(c, S, W(RM1), S2)
    for cc in (1, 2):
        t_rho_rho(acc, c, S, Wv.d[2][cc], cc, 2, INV[2])
        acc.add(-c, S, W(RHO[cc], RM2), Wv.Zr[cc])
    for a in (1, 2):
        t_rho_rho(acc, c, V.d[1][a], S2, a, 1, INV[1])
        acc.add(c, V.Zr[a], W(RHO[a], RM2), S2)
    for a in (1, 2):
        for cc in (1, 2):
            g = G[(a, cc)]
            t_rho_rho(acc, c, V.d[1][a], Wv.d[2][cc], 1, 2, g, INV[1], INV[2])
            acc.add(-c, V.d[1][a], W(g, RHO[1], INV[1], RM2), Wv.Zr[cc])
            acc.add(c, V.Zr[a], W(g, RHO[2], INV[2], RM2), Wv.d[2][cc])
            acc.add(-c, V.Zr[a], W(g, RM1), Wv.Zr[cc])


def t_lap(acc, c, V, Wv):
    for a in (1, 2):
        for cc in (1, 2):
            acc.add(c, V.L[a - 1], W(G[(a, cc)]), Wv.M[cc - 1])


MHALF, QZ = Q(-1, 2), Q(-Z, 4)


def hb0_terms(acc, V, Wv, parts=None):
    """HB0 = H_B at E = 0: -(1/2) <V|V_pot/r|W> + (1/4) <lap1 V|lap2 W> - (Z/4) sum_e <grad_e V|F12|grad_e W>
    - (1/2) <grad1 V|B|grad2 W>; with `parts` (a dict) each part goes to its own accumulator."""
    def a_(name):
        if parts is None:
            return acc
        parts[name] = Acc()
        return parts[name]
    t_mult(a_("mult0"), MHALF, V, Wv, VR)
    t_lap(a_("lap"), Q(1, 4), V, Wv)
    pa = a_("pfp")
    t_grad(pa, QZ, V, 1, Wv, 1, F12)
    t_grad(pa, QZ, V, 2, Wv, 2, F12)
    ba = a_("breit")
    t_grad(ba, MHALF, V, 1, Wv, 2, RM1)
    t_breit2(ba, MHALF, V, Wv)


def element(V, Wv):
    """(HB0, Qm, S) for the pair (arb)."""
    a0, aq, as_ = Acc(), Acc(), Acc()
    hb0_terms(a0, V, Wv)
    t_mult(aq, 1, V, Wv, QQ)
    t_mult(as_, 1, V, Wv, ONE)
    return evaluate(a0), evaluate(aq), evaluate(as_)


def combine(hb0, qm, s, E):
    """H_B(E) and Q_B(E) from the E-independent parts (any numbers supporting + and *)."""
    return hb0 - E * E / 2 * s + 2 * E * qm, qm - E / 2 * s


# ---------------------------------------------------------------------------------------------------------------
# check against run 26's route

def check(seed=27, n_el=4, omega=7, ladder="halfx2"):
    import random
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    t0 = time.time()
    hb.install()
    ps = ea.PsiSide(7)
    E = hv.fq(ps.E)
    Emp = hp._mpf(E)
    _, QB = hv.mults(E)
    fb = hl.basis(omega, ladder, 4, 1, 1)
    npair = len(po.po_set(omega, "5/2", "4/5")) * 2
    random.seed(seed)
    kinds = (("steep x steep", lambda: (random.randrange(npair, len(fb)), random.randrange(npair, len(fb)))),
             ("psi's pair x steep", lambda: (random.randrange(npair), random.randrange(npair, len(fb)))),
             ("psi's pair x psi's pair", lambda: (random.randrange(npair), random.randrange(npair))))
    print(f"check: psi S(7) E = {mp.nstr(Emp, 20)}; ³Pᵒ {ladder} at omega {omega}, N {len(fb)} ({npair} on psi's pair)")
    worst = {}
    for label, pick in kinds:
        prs = [pick() for _ in range(n_el)]
        sel = sorted(set(i for p in prs for i in p))
        H, S = po.build_matrices([fb[i] for i in sel], 2, sign=-1, lam=1)
        pos = {i: m for m, i in enumerate(sel)}
        for i, j in prs:
            Vi, Vj = hv.basis_vec(fb[i]), hv.basis_vec(fb[j])
            ref = hv.hb_form(Vi, Vj, E, parts=True)
            ref_q = hv.mult(Vi, Vj, QB)
            pi, pj = PV(Vi), PV(Vj)
            parts = {}
            hb0_terms(None, pi, pj, parts)
            aq, as_ = Acc(), Acc()
            t_mult(aq, 1, pi, pj, QQ)
            t_mult(as_, 1, pi, pj, ONE)
            vals = {k: mp.mpf(evaluate(v).str(ea.DPS + 5, radius=False)) for k, v in parts.items()}
            qm = mp.mpf(evaluate(aq).str(ea.DPS + 5, radius=False))
            s = mp.mpf(evaluate(as_).str(ea.DPS + 5, radius=False))
            # run 26's parts: mult = -(1/2)<(E - V)(E - 1/r)>, so mult = mult0 - (E^2/2) s + 2 E qm
            new = {"mult": vals["mult0"] - Emp * Emp / 2 * s + 2 * Emp * qm, "lap": vals["lap"], "pfp": vals["pfp"],
                   "breit": vals["breit"]}
            new_q = qm - Emp / 2 * s
            d = {k: abs(new[k] - ref[k]) for k in ref}
            d["Q_B"] = abs(new_q - ref_q)
            d["S"] = abs(s - hp._mpf(S[pos[i], pos[j]]))
            big = max([abs(v) for v in ref.values()] + [abs(ref_q)])
            for k, v in d.items():
                worst[k] = max(worst.get(k, mp.mpf(0)), v / big)
            print(f"  {label:24s} ({i:4d}, {j:4d}): max |difference| / largest part {mp.nstr(max(d.values()) / big, 3)}"
                  f"   (largest part {mp.nstr(big, 5)})", flush=True)
    print("  worst relative difference by part: " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in worst.items()))
    print(f"  total {time.time() - t0:.0f} s")
    return worst


def timing(seed=28, n=40, omega=7, ladder="halfx2"):
    """Cost per element (HB0, Qm, S) by kind on `ladder` at omega, first pass and the same pairs again."""
    import random
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    hb.install()
    fb = hl.basis(omega, ladder, 4, 1, 1)
    npair = len(po.po_set(omega, "5/2", "4/5")) * 2
    print(f"timing: ³Pᵒ {ladder} at omega {omega}, N {len(fb)} ({npair} on psi's pair); per element HB0, Qm and S")
    random.seed(seed)
    pv = {}

    def vec(i):
        if i not in pv:
            pv[i] = PV(hv.basis_vec(fb[i]))
        return pv[i]
    kinds = (("psi's pair x psi's pair", lambda: (random.randrange(npair), random.randrange(npair))),
             ("steep x steep", lambda: (random.randrange(npair, len(fb)), random.randrange(npair, len(fb)))),
             ("psi's pair x steep", lambda: (random.randrange(npair), random.randrange(npair, len(fb)))))
    for label, pick in kinds:
        prs = [pick() for _ in range(n)]
        for i, j in prs:
            vec(i), vec(j)
        for rep in ("first pass", "same pairs again"):
            t = time.time()
            for i, j in prs:
                element(vec(i), vec(j))
            print(f"  {label:26s} {rep:18s} {1000 * (time.time() - t) / n:6.1f} ms per element", flush=True)


# ---------------------------------------------------------------------------------------------------------------
# the build, by groups of exponent classes (as he_pl1_hb.build)

_G = {}


def _group_worker(pairs):
    mp.mp.dps = ea.DPS
    fb, cache = _G["fb"], _G.setdefault("pv", {})

    def vec(i):
        v = cache.get(i)
        if v is None:
            v = cache[i] = PV(hv.basis_vec(fb[i]))
        return v
    out = []
    for i, j in pairs:
        h, q, s = element(vec(i), vec(j))
        out.append((i, j, h.str(ea.DPS + 5, radius=False), q.str(ea.DPS + 5, radius=False),
                    s.str(ea.DPS + 5, radius=False)))
    return out


def build(fb, workers=4, verbose=True):
    """HB0, Qm, S on fb (lists of rows of decimal strings), built in parallel by groups."""
    hb.install()
    _G.clear()
    _G["fb"] = fb
    n = len(fb)
    mats = {k: [[None] * n for _ in range(n)] for k in ("HB0", "Qm", "S")}
    tl, ngroups = hb.tasks(fb)
    total, done, t0, mark = n * (n + 1) // 2, 0, time.time(), 0.1
    if verbose:
        print(f"  build: N {n}, {total} elements in {ngroups} groups, {len(tl)} tasks, {workers} workers", flush=True)
    with mpc.get_context("fork").Pool(workers) as pool:
        for part in pool.imap_unordered(_group_worker, tl):
            for i, j, h, q, s in part:
                for key, v in (("HB0", h), ("Qm", q), ("S", s)):
                    mats[key][i][j] = mats[key][j][i] = v
            done += len(part)
            if verbose and done >= mark * total:
                print(f"    {done} of {total} elements, {time.time() - t0:.0f} s", flush=True)
                mark += 0.1
    return mats, time.time() - t0


def sub(mats, idx):
    """The sub-matrices on the basis functions idx (a list of indices into the build's basis)."""
    return {k: [[m[i][j] for j in idx] for i in idx] for k, m in mats.items()}


def rows_on(omega_psi, fb, mats, ks=hv.KS, prec=320, label=""):
    """P_ver,N(k) at ks on fb for psi = S(omega_psi), from the E-independent matrices (he_pl1_ver.on_basis's solves)."""
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    E = hv.fq(ps.E)
    N = ps.norm
    n = len(fb)
    vecs = [hv.basis_vec(f) for f in fb]
    _, QB = hv.mults(E)
    hs = hv.hb_scalar(ps.psi, E)
    HBav = mp.fsum(v for k, v in hs.items() if k != "g11_minus_g22") / N
    _, Gv = hv.psi_vectors(ps)
    q = [hv.mult(v, Gv, QB) for v in vecs]
    p2 = hv.mult(Gv, Gv, hv.ONE) / N
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(fb, ps.basis, ps.x)
    t1 = time.time()
    flint.ctx.prec = prec
    arb = lambda x: flint.arb(mp.nstr(x, ea.DPS + 5))                      # noqa: E731
    Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
    HB0a = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["HB0"]])
    Qma = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["Qm"]])
    Sb = flint.arb_mat([[flint.arb(x) for x in row] for row in mats["S"]])
    serr = max(abs(float((Sb[i, j] - Sa[i, j]).mid())) for i in range(n) for j in range(n))
    ba = flint.arb_mat([[b[i]] for i in range(n)])
    qa = flint.arb_mat([[arb(q[i])] for i in range(n)])
    Na, HBava, p2a = arb(N), arb(HBav), arb(p2)
    Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
    bSb = (ba.transpose() * Sa.solve(ba))[0, 0] / Na
    rows = {}
    for kk in ks:
        k = flint.arb(kk)
        x = (Ha - (Ea - k) * Sa).solve(ba)
        M = HB0a + 2 * (Ea - k) * Qma - ((Ea - k) * (Ea - k) / 2 + HBava) * Sa
        quadv = (x.transpose() * M * x)[0, 0]
        rows[kk] = (quadv + 2 * (qa.transpose() * x)[0, 0] + k * (ba.transpose() * x)[0, 0]) / Na - p2a / 2
    t2 = time.time()
    print(f"{label}: psi S({omega_psi}) N_psi {len(ps.basis)}; ³Pᵒ N {n}; seconds: vectors and po {t1 - t0:.0f},"
          f" solves {t2 - t1:.0f}; built S against po.py's exact S: max |difference| {serr:.1e}")
    print(f"  <H_B> = {mp.nstr(HBav, 16)}   <P^2> = {mp.nstr(p2, 16)}   b^T S^-1 b / N = {bSb.str(16, radius=False)}"
          f"   (1/2)(b^T S^-1 b / N - <P^2>) = {(bSb - p2a).str(5, radius=False)} / 2")
    for kk in ks:
        v = rows[kk]
        kv = v if kk == "0" else flint.arb(kk) * v
        print(f"  k {kk:>6s}  P_ver,N = {v.str(16, radius=False)}   k P_ver,N = {kv.str(16, radius=False)}", flush=True)
    return {"rows": rows, "bSb": bSb, "p2": p2, "HB": HBav, "serr": serr}


def basis_run(ladder, omega, workers, psis):
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    fb = hl.basis(omega, ladder, 4, 1, 1)
    print(f"basis: rule HE-E2's {ladder} ladder at omega {omega}, N {len(fb)}; HB0, Qm, S by groups ({workers} workers)",
          flush=True)
    mats, tb = build(fb, workers)
    print(f"  built in {tb:.0f} s ({1000 * tb * workers / (len(fb) * (len(fb) + 1) // 2):.1f} ms per element and worker)",
          flush=True)
    out = {}
    for om in psis:
        out[om] = rows_on(om, fb, mats, label=f"  rows ({ladder} at omega {omega})")
    return mats, out


def _pkey(f):
    return (f.a, f.b, f.c, str(f.alpha), str(f.beta))


_F = {}


def _family_job(job):
    """One (ladder, omega, omega_psi) of rule HE-E2's bases from the big build's sub-matrices; returns its printout."""
    import contextlib
    import io
    import he_pl2_ladder as hl
    ladder, omega, om_psi = job
    mp.mp.dps = ea.DPS
    fbig, pos, mats = _F["fb"], _F["pos"], _F["mats"]
    fb = hl.basis(omega, ladder, 4, 1, 1)
    idx = [pos[_pkey(f)] for f in fb]
    buf = io.StringIO()
    t0 = time.time()
    with contextlib.redirect_stdout(buf):
        out = rows_on(om_psi, fb, sub(mats, idx), label=f"{ladder} at omega {omega} (sub-matrix of the build)")
        if om_psi == 7 and omega == 7 and ladder in ("half", "halfx"):
            pwf0 = hb.stored_pwf0(7, ladder)
            ps = ea.PsiSide(7)
            VPOT = {(-1, 0, 0): Q(-Z), (0, -1, 0): Q(-Z), (0, 0, -1): Q(1)}
            N = ps.norm
            PL1 = -mp.mpf(5) / 2 * (ps.E - hv.integ(ps.psi, ps.psi, VPOT) / N) - 2 * hv.integ(ps.psi, ps.psi, hv.RM1) / N
            v0 = mp.mpf(out["rows"]["0"].str(30, radius=False))
            print(f"  P_pwf,N(0) on the same basis and psi (run 24, he_pl1_a_output.txt) = {mp.nstr(pwf0, 16)}")
            print(f"  P_pwf,N(0) + P_ver,N(0) = {mp.nstr(pwf0 + v0, 13)}   P_L1(0) = {mp.nstr(PL1, 13)}"
                  f"   difference {mp.nstr(pwf0 + v0 - PL1, 4)}")
        print(f"  ({time.time() - t0:.0f} s for this basis)")
    return job, buf.getvalue()


FAMILY = [("halfx2", 7, 7), ("halfx", 7, 7), ("half", 7, 7), ("half", 6, 6), ("halfx2", 5, 5), ("halfx", 5, 5),
          ("half", 5, 5)]


def family_run(workers=4, jobs=FAMILY):
    """One build of HB0, Qm, S on halfx2 at omega 7, then P_ver,N(k) on every basis of rule HE-E2 (sub-matrices), each
    with psi = S(max(5, omega)) as in rule HE-E2, the solves run side by side."""
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    fb = hl.basis(7, "halfx2", 4, 1, 1)
    pos = {_pkey(f): m for m, f in enumerate(fb)}
    assert len(pos) == len(fb)
    for ladder, omega, _ in jobs:
        missing = [f for f in hl.basis(omega, ladder, 4, 1, 1) if _pkey(f) not in pos]
        assert not missing, (ladder, omega, len(missing))
    print(f"family: one build on rule HE-E2's halfx2 ladder at omega 7, N {len(fb)}; every basis of the rule lies inside"
          f" it (checked on the primitives)", flush=True)
    mats, tb = build(fb, workers)
    print(f"  built in {tb:.0f} s ({1000 * tb * workers / (len(fb) * (len(fb) + 1) // 2):.1f} ms per element and worker)",
          flush=True)
    _F.update({"fb": fb, "pos": pos, "mats": mats})
    with mpc.get_context("fork").Pool(workers) as pool:
        res = dict(pool.imap_unordered(_family_job, jobs))
    for job in jobs:
        print(res[job], end="", flush=True)
    return mats


def solvecost(ladder, omega, omega_psi, ks=("1", "10000")):
    """Cost and accuracy of the solves x = [H - (E - k) S]^-1 b that every row of P_ver,N (and of P_pwf,N and P_L2,N)
    needs, on one basis: arb_mat.solve at 320 bits (as in he_pl1_ver.on_basis and he_pl2.PL2; certified), at 256, 192
    and 128 bits (certified), and with algorithm="approx" (no error bound) at 320 and 192 bits. Printed: seconds, the
    largest radius of x relative to its largest entry (certified), the largest difference from the 320-bit x relative to
    the same (approx and lower precision), and b^T x / N."""
    import he_pl2_ladder as hl
    mp.mp.dps = ea.DPS
    t0 = time.time()
    ps = ea.PsiSide(omega_psi)
    fb = hl.basis(omega, ladder, 4, 1, 1)
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    b = po.b_vector(fb, ps.basis, ps.x)
    n = len(fb)
    print(f"solvecost: {ladder} at omega {omega}, N {n}; psi S({omega_psi}); po.py's H, S and b in {time.time() - t0:.0f} s",
          flush=True)
    ref = {}
    for prec, alg in ((320, None), (320, "approx"), (256, None), (192, None), (192, "approx"), (128, None)):
        flint.ctx.prec = prec
        Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
        ba = flint.arb_mat([[b[i]] for i in range(n)])
        Ea = flint.arb(mp.nstr(ps.E, ea.DPS + 5))
        Na = flint.arb(mp.nstr(ps.norm, ea.DPS + 5))
        for kk in ks:
            k = flint.arb(kk)
            t = time.time()
            try:
                x = (Ha - (Ea - k) * Sa).solve(ba, algorithm=alg)
            except ZeroDivisionError:
                print(f"  {prec} bits {alg or 'default':8s} k {kk:>6s}: singular at this precision ({time.time() - t:.0f} s)",
                      flush=True)
                continue
            dt = time.time() - t
            mids = [mp.mpf(x[i, 0].mid().str(60, radius=False)) for i in range(n)]
            big = max(abs(v) for v in mids)
            rad = max(mp.mpf(x[i, 0].rad().str(5, radius=False)) for i in range(n)) / big
            v = (ba.transpose() * x)[0, 0] / Na
            if (prec, alg) == (320, None):
                ref[kk] = mids
                dif = "reference"
            else:
                dif = mp.nstr(max(abs(a - c) for a, c in zip(mids, ref[kk])) / big, 3) if kk in ref else "n/a"
            print(f"  {prec} bits {alg or 'default':8s} k {kk:>6s}: {dt:5.1f} s   radius {mp.nstr(rad, 3) if alg is None else '(none)':>9s}"
                  f"   difference {dif:>9s}   b^T x / N = {v.str(20, radius=False)}", flush=True)
    flint.ctx.prec = 320


if __name__ == "__main__":
    if sys.argv[1] == "solvecost":
        solvecost(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    elif sys.argv[1] == "family":
        family_run(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    elif sys.argv[1] == "check":
        check()
    elif sys.argv[1] == "timing":
        timing()
    elif sys.argv[1] == "basis":
        basis_run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), [int(x) for x in sys.argv[5:]] or [7])
