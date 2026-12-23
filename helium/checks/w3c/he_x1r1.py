"""W3c run 11: x1/r1 functions (a = -1) added to the steep 3Pᵒ basis of P_L2 for helium 2³S (blind; pointwise rows
only, no integral over k, no value of E_L2). NOTES.md section 19.

Run 10 (section 18) found that each steep ladder's rows k P_N(k) are off by about c0 sqrt(k)/kappa_max, and in the
one-electron model (hyd_adjoint.py) that one function which is a constant times r-hat at the nucleus removes that error.
The helium basis F = x1 phi - x2 phi~ (R3c's po.py) has only phi = r1^a ... with a >= 0, which vanish like r1 at the
nucleus. This file adds

    phi = r1^-1 r2^b exp(-zeta r1 - beta r2),   b >= 1, c = 0,

so that x1 phi = r1-hat r2^b exp(...) is finite and non-zero at r1 = 0. Why b >= 1: with b = 0 the exchange element
<x1 phi_f| H |x2 phi~_g> of two such functions has terms d r2^-3 (d = r1 . r2 written as (r1^2 + r2^2 - r^2)/2) that
diverge one by one at r2 = 0, although their sum is finite. With b >= 1 every term is finite on its own, and the source
that makes the adjoint go as r1-hat near nucleus 1 is psi(0, r2) times r1-hat / r1^2, and psi(0, r2) vanishes linearly
at r2 = 0 for a triplet, so partners r2^b with b >= 1 can follow it.

Matrix elements. S and H are po.py's formulas (H acting on the ket), with every Hylleraas integral taken by
he_pl2.integral: the exact table (task S7) when all indices are >= -1, else he_pl2's quadrature (indices down to -2,
80 digits). For a new bra f and an old ket g, H acts on g (regular); for two new functions both orders are computed
and must agree (a test of the new terms; the printed asymmetry). b (po.b_vector) needs no index below -1, so it stays
exact; a (he_pl2.a_vector) uses he_pl2.integral. Every number printed is an estimate on a finite basis.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_x1r1.py OMEGA_PSI LADDER [WORKERS [ZETAS [BS]]]
      (OMEGA 5, steep degree 4, max_a 1, max_c 1 as run 7's ladders; ZETAS like 3,6 and BS like 1,2,3; ZETAS 'none'
      gives the ladder alone, which must reproduce he_pl2_ladder.py's rows)
"""
import json
import multiprocessing as mpc
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))

import he_pl2  # noqa: E402
import he_pl2_ladder as hl  # noqa: E402
import po  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pe import mono, mul  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq
NDPS = 60                        # digits of the new rows of S and H
ZETAS = ("3", "6")
BETAS = ("4/5", "5/2")           # psi's pair
BS = (1, 2, 3)


def new_set(zetas=ZETAS, betas=BETAS, bs=BS):
    """phi = r1^-1 r2^b exp(-zeta r1 - beta r2) for each zeta, beta, b."""
    return [Primitive(-1, b, 0, to_fmpq(z), to_fmpq(be)) for z in zetas for be in betas for b in bs]


def I(bra, monos, ket):
    """Int bra * (monomials times ket's exponential) / pi^2, any indices he_pl2.integral takes (mpf)."""
    A, B = str(bra.alpha + ket.alpha), str(bra.beta + ket.beta)
    tot = mp.mpf(0)
    for (p, q, s), v in monos.items():
        if v != 0:
            tot += he_pl2._mpf(v) * he_pl2.integral(bra.a + p, bra.b + q, bra.c + s, 0, A, B)
    return tot


def ket_actions(g, Z=2, lam=1):
    """po.py's monomials for the ket g: r1^2 g, d g~, X1(g), X2(g~) (sign applied by the caller)."""
    Z, lam = to_fmpq(Z), to_fmpq(lam)
    gt = g.swapped()
    return (g, gt, mul(po.R1SQ, mono(g.a, g.b, g.c)), mul(po.DOT, mono(gt.a, gt.b, gt.c)),
            po.x1_action(g, Z, lam), po.x2_action(gt, Z, lam))


def pair_SH(f, act, sign=-1):
    """S_fg and H_fg / pi^2 with H acting on the ket g (act = ket_actions(g))."""
    g, gt, s_l, s_t, h_l, h_t = act
    return (2 * (I(f, s_l, g) + sign * I(f, s_t, gt)), 2 * (I(f, h_l, g) + sign * I(f, h_t, gt)))


def new_rows(old, new, Z=2, lam=1):
    """S and H rows of the new functions against old + new: {(r, j): (S, H)}; for two new functions both orders, and
    the largest |H_fg - H_gf| relative to |H_fg| + |H_gf|."""
    full = old + new
    acts = [ket_actions(g, Z, lam) for g in full]
    out, asym = {}, mp.mpf(0)
    with mp.workdps(NDPS):
        for r, f in enumerate(new):
            for j in range(len(full)):
                out[(r, j)] = pair_SH(f, acts[j])
        n0 = len(old)
        for r in range(len(new)):
            for t in range(r + 1, len(new)):
                h1, h2 = out[(r, n0 + t)][1], out[(t, n0 + r)][1]
                asym = max(asym, abs(h1 - h2) / (abs(h1) + abs(h2)))
    return out, asym


def fill_quad(run, workers=4):
    """Run `run` once with he_pl2.quad_I stubbed to collect its arguments, compute the missing ones in parallel into
    he_pl2_ladder's cache file, then point he_pl2.quad_I at the cache."""
    keys = set()
    real = he_pl2.quad_I

    def stub(i, j, k, e, A, B):
        keys.add((i, j, k, e, A, B))
        return mp.mpf(0)
    he_pl2.quad_I = stub
    run()
    he_pl2.quad_I = real
    he_pl2.integral.cache_clear()
    he_pl2.contracted.cache_clear()
    cache = json.load(open(hl.CACHE)) if os.path.exists(hl.CACHE) else {}
    todo = sorted(k for k in keys if hl._key(k) not in cache)
    if todo:
        chunks = [todo[i::workers * 8] for i in range(workers * 8)]
        with mpc.Pool(workers) as pool:
            for part in pool.imap_unordered(hl._work, chunks):
                cache.update(dict(part))
        tmp = hl.CACHE + ".tmp"
        json.dump(cache, open(tmp, "w"))
        os.replace(tmp, hl.CACHE)
    he_pl2.quad_I = lambda i, j, k, e, A, B: mp.mpf(cache[hl._key((i, j, k, e, A, B))])
    return len(keys), len(todo)


class PL2X:
    """P_L2,N(k) on old + new (old: exact H, S as he_pl2.PL2; new rows from new_rows; a, b as he_pl2.PL2)."""

    def __init__(self, om_psi, old, new, prec=320):
        mp.mp.dps = he_pl2.DPS
        self.basis_psi, self.x, self.E = he_pl2.solve_psi(om_psi)
        self.psi, L1, u, w = he_pl2.psi_functions(self.basis_psi, self.x)
        self.norm = he_pl2.psi_expect(self.psi, {(0, 0, 0): Q(1)})
        full = old + new
        n0, n = len(old), len(old) + len(new)
        H0, S0 = po.build_matrices(old, 2, sign=-1, lam=1, upper_only=True)
        b = po.b_vector(full, self.basis_psi, self.x)
        parts = he_pl2.a_vector(full, L1, u, w, parts=True)
        rows, self.asym = new_rows(old, new) if new else ({}, mp.mpf(0))
        flint.ctx.prec = prec
        Ha0, Sa0 = flint.arb_mat(H0), flint.arb_mat(S0)
        if new:
            Ha, Sa = flint.arb_mat(n, n), flint.arb_mat(n, n)
            for i in range(n0):
                for j in range(n0):
                    Ha[i, j], Sa[i, j] = Ha0[i, j], Sa0[i, j]
            for r in range(len(new)):
                for j in range(n):
                    s_, h_ = rows[(r, j)]
                    if j >= n0:                   # two new functions: the mean of both orders
                        t = j - n0
                        s_, h_ = (s_ + rows[(t, n0 + r)][0]) / 2, (h_ + rows[(t, n0 + r)][1]) / 2
                    sa, ha = flint.arb(mp.nstr(s_, NDPS)), flint.arb(mp.nstr(h_, NDPS))
                    Sa[n0 + r, j], Sa[j, n0 + r] = sa, sa
                    Ha[n0 + r, j], Ha[j, n0 + r] = ha, ha
        else:
            Ha, Sa = Ha0, Sa0
        self.n = n
        self.Ha, self.Sa = Ha, Sa
        self.ba = flint.arb_mat([[b[i]] for i in range(n)])
        self.aa = flint.arb_mat([[flint.arb(mp.nstr(parts[i][0] + parts[i][1], he_pl2.DPS))] for i in range(n)])
        self.Ea = flint.arb(mp.nstr(self.E, he_pl2.DPS + 5))
        self.norma = flint.arb(mp.nstr(self.norm, he_pl2.DPS))

    def P(self, k):
        k = flint.arb(k)
        M = self.Ha - (self.Ea - k) * self.Sa
        return (self.aa.transpose() * M.solve(self.ba))[0, 0] / self.norma

    def A2N(self):
        return (self.aa.transpose() * self.Sa.solve(self.ba))[0, 0] / self.norma


def main(om_psi, ladder, workers=4, zetas=ZETAS, bs=BS):
    t0 = time.time()
    mp.mp.dps = he_pl2.DPS
    old = hl.basis(5, ladder, 4, 1, 1)
    new = new_set(zetas, BETAS, bs) if zetas else []

    def run():
        bpsi, xs, _ = he_pl2.solve_psi(om_psi)
        _, L1, u, w = he_pl2.psi_functions(bpsi, xs)
        he_pl2.a_vector(old + new, L1, u, w)
        if new:
            new_rows(old, new)
    nk, nt = fill_quad(run, workers)
    t1 = time.time()
    s = PL2X(om_psi, old, new)
    print(f"ladder {ladder} (omega 5, steep degree 4, max_a 1, max_c 1): N {s.n} = {len(old)} + {len(new)} new "
          f"(zetas {','.join(zetas) if zetas else '-'}, betas {','.join(BETAS)}, b {','.join(map(str, bs))}); "
          f"psi omega {om_psi}; {nk} quadratures ({nt} new) in {round(t1 - t0, 1)} s; H asymmetry of the new block "
          f"{mp.nstr(s.asym, 3)}")
    print("A2N", s.A2N().str(15, radius=False))
    for kk in hl.KS:
        kp = flint.arb(kk) * s.P(kk)
        print(f"k {kk:>8}  kP {kp.str(18, radius=False)}  rad {kp.rad().str(2, radius=False)}")
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    a = sys.argv[1:]
    z = tuple(a[3].split(",")) if len(a) > 3 and a[3] != "none" else (() if len(a) > 3 else ZETAS)
    main(int(a[0]), a[1], int(a[2]) if len(a) > 2 else 4, z,
         tuple(int(x) for x in a[4].split(",")) if len(a) > 4 else BS)
