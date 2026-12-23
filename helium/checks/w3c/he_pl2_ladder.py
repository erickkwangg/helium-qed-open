"""W3c run 7: which steep ³Pᵒ basis follows P_L2(k) of helium 2³S past k = 10³? A pointwise diagnostic, no integral
over k and no value of E_L2.

Run 6 (NOTES.md section 14) found that on R3c's T1 (steep pairs (kappa, 4/5) and (kappa, 5/2), kappa = 10 to 2560 in
steps of 4, a <= 1, c <= 1, a + b + c <= omega - 1) the rows follow YPP18's large-k form only to k of about 10³ and then
bend toward the basis's own limit A_N = a^T S^-1 b / <psi|psi>, which lies 0.131 below the exact A2(psi). This script
builds variants of T1 and prints, at each k, the deficit

    delta(k) = k P_L2,N(k) - [A2(psi) + B2 / sqrt(k) + (C2 ln k + D2) / k]

with A2(psi), B2, C2 and D2 of the same psi (run 6, he_d2_output.txt), and delta_own, the same with psi's own B and C,
B(psi) = B2 (1 + rho), C(psi) = C2 (1 + rho), rho = he_d2.own_b_ratio (NOTES.md section 15: B follows psi's own slope at
the nucleus; that C scales the same way is run 6's one-electron finding, carried over). Then a fit on windows of k:
k P - A2(psi) - C ln k / k = B / sqrt(k) + D / k + E / k^(3/2) + F ln k / k^(3/2) through five k, once with C = C2
and once with C = C(psi); B against B2 and B(psi). Last, with A2(psi), B(psi) and C(psi) fixed,
k P - A2(psi) - B(psi)/sqrt(k) - C(psi) ln k / k = D / k + E / k^(3/2) + F ln k / k^(3/2) by least squares on five k:
psi's own D against appendix B's D2 on psi. The next terms of the large-k form are of order
k^-3/2 (ln k), so at k >= 10³ a basis that follows P_L2 gives |delta| of order 10^-3 or less; a deficit that grows with k
is the basis failing. B2 is appendix B's; psi's own B differs from it by 1.8e-4 (relative) at omega_psi = 5 (run 6),
which moves delta by 0.03 / sqrt(k), below 10^-3 for k >= 10³.

Variants (all with psi's pair (5/2, 4/5) in both orders, full to OMEGA):
    LADDER  std = R3c's STEEP (10 ... 2560, ratio 4), dense = STEEP_DENSE (10 ... 5120, ratio 2),
            ext = STEEP_EXT (dense plus 10240), half = STEEP_HALF (10 ... 5120, ratio about sqrt 2),
            halfx = half plus 7240, 10240, 14480, 20480 (run 9); halfx2 = halfx plus 28960 ... 81920 (run 9)
    DEG     total degree a + b + c of the steep pairs (T1 has OMEGA - 1)
    MAXA, MAXC   the largest a and c of the steep pairs (T1 has 1, 1)
    XB      if >= 0, also the steep pairs in the other order, (4/5, kappa) and (5/2, kappa), with the steep power b <= XB
            and c <= MAXC (R3c's 'x' pairs: the vector on the other electron, the steep electron in an s-like state)

The non-standard integrals (he_pl2.quad_I, 80 digits) are cached in a JSON file (W3C_QCACHE, default
/tmp/w3c_quad_cache.json; not part of the repository) so that variants share them.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl2_ladder.py OMEGA_PSI OMEGA LADDER DEG MAXA MAXC [WORKERS [XB]]
"""
import json
import multiprocessing as mpc
import os
import re
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))

import he_pl2  # noqa: E402
import lk_he  # noqa: E402
import po  # noqa: E402

KS = ["1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "10000", "30000", "100000", "300000", "1000000"]
FIT_WINDOWS = (("100", "200", "300", "500", "1000"), ("200", "300", "500", "1000", "2000"), ("300", "500", "1000", "2000", "3000"))
D_WINDOWS = (("300", "500", "1000", "2000", "3000"), ("1000", "2000", "3000", "10000", "30000"),
             ("2000", "3000", "10000", "30000", "100000"))
LADDERS = {"std": lk_he.STEEP, "dense": lk_he.STEEP_DENSE, "ext": lk_he.STEEP_EXT, "half": lk_he.STEEP_HALF,
           "halfx": lk_he.STEEP_HALF + ["7240", "10240", "14480", "20480"],   # run 9: the half ladder made steeper
           "halfx2": lk_he.STEEP_HALF + ["7240", "10240", "14480", "20480", "28960", "40960", "57920", "81920"]}
CACHE = os.environ.get("W3C_QCACHE", "/tmp/w3c_quad_cache.json")


def basis(om, ladder, deg, max_a, max_c, xb=-1):
    fs = po.po_set(om, "5/2", "4/5") + po.po_set(om, "4/5", "5/2")
    for kap in LADDERS[ladder]:
        for other in ("4/5", "5/2"):
            fs += po.po_set(deg, kap, other, max_a=max_a, max_c=max_c)
            if xb >= 0:
                fs += [f for f in po.po_set(deg, other, kap, max_c=max_c) if f.b <= xb]
    return fs


def constants(om_psi, path=os.path.join(HERE, "he_d2_output.txt")):
    """A2(psi), B2, C2, D2 of run 6 for this omega_psi (he_d2_output.txt)."""
    text = open(path, encoding="utf-8").read()
    block = text.split(f"omega_psi {om_psi} ")[1].split("omega_psi")[0]
    get = {name: mp.mpf(re.search(rf"\n  {name} +(\S+)", block).group(1)) for name in ("A2", "B2", "C2", "D2")}
    return get


def _key(t):
    return ",".join(str(x) for x in t)


def _work(chunk):
    mp.mp.dps = he_pl2.DPS
    return [(_key(key), mp.nstr(he_pl2.quad_I(*key), he_pl2.DPS + 5)) for key in chunk]


def main(om_psi, om, ladder, deg, max_a, max_c, workers=4, xb=-1):
    t0 = time.time()
    mp.mp.dps = he_pl2.DPS
    fb = basis(om, ladder, deg, max_a, max_c, xb)
    keys = set()
    real_quad = he_pl2.quad_I

    def stub(i, j, k, e, A, B):
        keys.add((i, j, k, e, A, B))
        return mp.mpf(0)
    he_pl2.quad_I = stub
    bpsi, xs, E = he_pl2.solve_psi(om_psi)
    _, L1, u, w = he_pl2.psi_functions(bpsi, xs)
    he_pl2.a_vector(fb, L1, u, w)
    he_pl2.quad_I = real_quad
    he_pl2.integral.cache_clear()
    he_pl2.contracted.cache_clear()
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    todo = sorted(k for k in keys if _key(k) not in cache)
    if todo:
        chunks = [todo[i::workers * 8] for i in range(workers * 8)]
        with mpc.Pool(workers) as pool:
            for part in pool.imap_unordered(_work, chunks):
                cache.update(dict(part))
        tmp = CACHE + ".tmp"
        json.dump(cache, open(tmp, "w"))
        os.replace(tmp, CACHE)
    t1 = time.time()
    he_pl2.quad_I = lambda i, j, k, e, A, B: mp.mpf(cache[_key((i, j, k, e, A, B))])
    s = he_pl2.PL2(om_psi, fb)
    he_pl2.quad_I = real_quad
    c = constants(om_psi)
    import he_d2
    rho = he_d2.own_b_ratio(om_psi)
    Bown, Cown = c["B2"] * (1 + rho), c["C2"] * (1 + rho)
    A2N = s.A2N()
    print(f"basis omega {om} ladder {ladder} steep degree {deg} max_a {max_a} max_c {max_c} xb {xb}: N {s.n}; psi omega {om_psi} "
          f"E {mp.nstr(s.E, 16)}; {len(keys)} non-standard integrals ({len(todo)} new) in {round(t1 - t0, 1)} s")
    print("A2(psi)", mp.nstr(c["A2"], 12), " A2N", A2N.str(12, radius=False), " A2N - A2(psi)",
          mp.nstr(mp.mpf(A2N.mid().str(30, radius=False)) - c["A2"], 6))
    an = [(name, (flint.arb_mat([[flint.arb(mp.nstr(x, he_pl2.DPS))] for x in vec]).transpose()
                  * s.Sa.solve(s.ba))[0, 0] / s.norma) for name, vec in (("kinetic", s.a_kin), ("Breit", s.a_br))]
    print("A2N parts: " + ", ".join(f"{name} {v.str(12, radius=False)}" for name, v in an))
    print("P(0): identity", mp.nstr(s.guards()["P0_exact"], 14), " basis", s.P(0).str(14, radius=False))
    print("rho = B(psi)/B2 - 1", mp.nstr(rho, 6), " B2", mp.nstr(c["B2"], 10), " B(psi)", mp.nstr(Bown, 10), " C2",
          mp.nstr(c["C2"], 10), " C(psi)", mp.nstr(Cown, 10), " D2", mp.nstr(c["D2"], 10))
    rows = {}
    for kk in KS:
        kp = flint.arb(kk) * s.P(kk)
        kpm = mp.mpf(kp.mid().str(30, radius=False))
        rows[kk] = kpm
        k = mp.mpf(kk)
        form = c["A2"] + c["B2"] / mp.sqrt(k) + (c["C2"] * mp.log(k) + c["D2"]) / k
        own = c["A2"] + Bown / mp.sqrt(k) + (Cown * mp.log(k) + c["D2"]) / k
        print(f"k {kk:>8}  kP {kp.str(16, radius=False)}  rad {kp.rad().str(2, radius=False)}  delta {mp.nstr(kpm - form, 6)}"
              f"  delta_own {mp.nstr(kpm - own, 6)}")
    for ks in FIT_WINDOWS:
        for name, C in (("C2", c["C2"]), ("C(psi)", Cown)):
            kv = [mp.mpf(x) for x in ks]
            M = mp.matrix([[1 / mp.sqrt(k), 1 / k, k ** -1.5, mp.log(k) * k ** -1.5] for k in kv])
            sol = mp.lu_solve(M, mp.matrix([rows[x] - c["A2"] - C * mp.log(mp.mpf(x)) / mp.mpf(x) for x in ks]))
            print(f"fit k {ks[0]}-{ks[-1]} with {name}: B {mp.nstr(sol[0], 8)}  B/B2 - 1 {mp.nstr(sol[0] / c['B2'] - 1, 4)}"
                  f"  B/B(psi) - 1 {mp.nstr(sol[0] / Bown - 1, 4)}  D {mp.nstr(sol[1], 6)}")
    for ks in D_WINDOWS:
        kv = [mp.mpf(x) for x in ks]
        M = mp.matrix([[1 / k, k ** -1.5, mp.log(k) * k ** -1.5] for k in kv])
        y = mp.matrix([rows[x] - c["A2"] - Bown / mp.sqrt(mp.mpf(x)) - Cown * mp.log(mp.mpf(x)) / mp.mpf(x) for x in ks])
        sol = mp.qr_solve(M, y)[0]
        print(f"D fit k {ks[0]}-{ks[-1]} with A2(psi), B(psi), C(psi): D {mp.nstr(sol[0], 7)}  D - D2 {mp.nstr(sol[0] - c['D2'], 5)}"
              f"  E {mp.nstr(sol[1], 5)}  F {mp.nstr(sol[2], 5)}")
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    a = sys.argv[1:]
    main(int(a[0]), int(a[1]), a[2], int(a[3]), int(a[4]), int(a[5]), int(a[6]) if len(a) > 6 else 4,
         int(a[7]) if len(a) > 7 else -1)
