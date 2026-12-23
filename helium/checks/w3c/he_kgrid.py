"""W3c run 14: the k grid for the integral of P_L2 over k below K (blind; NOTES.md section 22).

E_L2 = (4/3pi) I2,  I2 = int_0^inf dk [k P_L2 - A2 - B2/sqrt(k) - (C2 ln k + D2)/k theta(k - 1)]  (YPP18 `eqL2`).

Below K = 10^4 the rule for E_L2(2³S) will integrate the helium rows numerically. Each row on a steep helium ladder costs
one solve (25 to 40 s at N = 850 to 980), so the grid must be small. On any basis P_N(k) = sum_n w_n / (Delta_n + k), with
poles only at k = -Delta_n <= -Delta_1 < 0. For 2³S the nearest is Delta_1 = E(2³P) - E(2³S) = 0.042 (one electron, He⁺
1s: 3Z²/8 = 1.5). The grid proposed here, G(n), has three panels with n Gauss-Legendre nodes each:

    P0: k in [0, 1],         s = ln(k + d0), d0 = 1/25 (just below Delta_1),   int k P dk = int k P (k + d0) ds
    P1: k in [1, 10^2],      s = ln k,                                         int k P dk = int k P k ds
    P2: k in [10^2, 10^4],   s = ln k.

In s every pole goes to Im s = pi (k = -Delta: s = ln Delta + i pi on P1, P2; s = ln(Delta - d0) + i pi on P0 when
Delta > d0), so Gauss-Legendre converges geometrically in n, about rho^(-2n) with rho = c + sqrt(1 + c^2) and c = pi
over half the panel's length in s (rho ~ 4 on P0, ~ 3 on P1 and P2). The integrand's subtracted terms (A2, B2/sqrt k,
C2 ln k + D2 over k) are entire in s on P1 and P2 and are integrated in closed form on P0, so the quadrature error of
the rule's integral is that of int k P dk, which is what this script measures.

Tests (every number printed is a difference between two quadratures of the same rows; no integral of helium rows over k
is printed, and none is formed beyond what the differences need):
  1. He⁺ (Z = 2, exact one-electron rows on hyd_el2's ladder L96, 96 functions up to very steep exponents): G(n) for
     n = 6 to 16 against G(32), panel by panel, and G(12) on [0, 10^4] against rule H-E2's own grid there (40 nodes in
     k on [0, 1], 24 per decade of k/Z² in ln k).
  2. Helium 2³S (psi at omega 5) on two ³Pᵒ bases: 'base' (psi's pair in both orders, full to omega 5, N = 112; it holds
     2³P, 3³P and the low pseudo-continuum, which shape P0 and P1) and R3c's T1 'std' (base plus steep pairs, kappa = 10
     to 2560, N = 272; steep poles as in the rule's ladders). G(n) against G(24), and G(32) against G(24).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_kgrid.py [WORKERS [PARTS]]   (PARTS: any of hep,base,std; all by
      default; about 15 minutes on four cores. The stored output came from two calls, 'hep,base' and then 'std', because
      the first call stopped in part 'std' on a bug, fixed since: the second fill_quad took the first one's cache
      lookup for the real quadrature. Parts 'hep' and 'base' never reach that code.)
"""
import multiprocessing as mpc
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_el2  # noqa: E402

# d0 is the double nearest 1/25, fixed at 53 bits (W3c run 17). Until then this line was `mp.mpf(1) / 25` at whatever
# precision mpmath had when the module was imported: 53 bits when run as a script, as for every stored row, but more
# when an earlier test in the same pytest process had raised mp.dps, so the 12 P0 nodes no longer matched the stored
# rows' k strings (the CI failure of tests/test_w3c_el2_value.py at c2d6854). Any d0 is a valid substitution; this one
# is the grid every stored row and output already used.
with mp.workprec(53):
    D0 = mp.mpf(1) / 25
PANELS =(("P0", 0, 1), ("P1", 1, 100), ("P2", 100, 10000))
NS = (6, 8, 10, 12, 16)

_gl_cache = {}


def gl(n):
    if (n, mp.mp.dps) not in _gl_cache:
        _gl_cache[(n, mp.mp.dps)] = hyd_el2.gl(n)
    return _gl_cache[(n, mp.mp.dps)]


def nodes(panel, n):
    """[(k, weight)] with int_panel f(k) dk ~ sum weight f(k)."""
    name, a, b = panel
    a, b = mp.mpf(a), mp.mpf(b)
    if name == "P0":
        sa, sb = mp.log(a + D0), mp.log(b + D0)
        shift = D0
    else:
        sa, sb = mp.log(a), mp.log(b)
        shift = 0
    x, w = gl(n)
    out = []
    for xi, wi in zip(x, w):
        s = (sb - sa) / 2 * xi + (sa + sb) / 2
        es = mp.exp(s)
        out.append((es - shift, wi * (sb - sa) / 2 * es))
    return out


def h2e_grid(Z, logK):
    """Rule H-E2's grid on [0, K]: 40 nodes in k on [0, 1]; 24 per decade of k/Z² in ln k (hyd_el2.q1, q2)."""
    out = []
    x, w = gl(40)
    for xi, wi in zip(x, w):
        out.append(((xi + 1) / 2, wi / 2))
    Zm = mp.mpf(Z)
    edges = [mp.mpf(0)]
    if Zm > 1:
        edges.append(mp.log(Zm ** 2))
    base, j = mp.log(Zm ** 2), 1
    while base + j * mp.log(10) < logK - mp.mpf(10) ** -20:
        edges.append(base + j * mp.log(10))
        j += 1
    edges.append(logK)
    x, w = gl(24)
    for a, b in zip(edges[:-1], edges[1:]):
        for xi, wi in zip(x, w):
            u = (b - a) / 2 * xi + (a + b) / 2
            out.append((mp.exp(u), wi * (b - a) / 2 * mp.exp(u)))
    return out


# rows: a module-level evaluator set before the pool forks

_EVAL = None
_REAL_QUAD = [None]


def _kp(kstr):
    return kstr, _EVAL(kstr)


def evaluate(ks, workers):
    """k P(k) at each k (strings), in parallel (fork: the children share the built matrices)."""
    uniq = sorted(set(ks), key=lambda s: mp.mpf(s))
    ctx = mpc.get_context("fork")
    with ctx.Pool(workers) as pool:
        return dict(pool.map(_kp, uniq, chunksize=1))


def kstr(k):
    return mp.nstr(k, 45, strip_zeros=False)


def hep_eval(rows):
    def f(ks):
        with mp.workdps(60):
            return rows.kp(mp.mpf(ks))
    return f


def he_eval(s):
    def f(ks):
        v = flint.arb(ks) * s.P(ks)
        with mp.workdps(60):
            return mp.mpf(v.mid().str(50, radius=False)), mp.mpf(v.rad().str(5, radius=False))
    return f


def panel_sums(table, grids, get=lambda v: v):
    """{(panel, n): sum weight * kP}."""
    out = {}
    for key, pts in grids.items():
        out[key] = mp.fsum(wt * get(table[kstr(k)]) for k, wt in pts)
    return out


def hep_part(workers):
    global _EVAL
    mp.mp.dps = 60
    t0 = time.time()
    rows = hyd_el2.Rows(2, hyd_el2.L96)
    grids = {(p[0], n): nodes(p, n) for p in PANELS for n in NS + (24, 32)}
    logK = mp.log(mp.mpf(10000))
    grids[("H-E2", 0)] = h2e_grid(2, logK)
    ks = [kstr(k) for pts in grids.values() for k, _ in pts]
    _EVAL = hep_eval(rows)
    table = evaluate(ks, workers)
    sums = panel_sums(table, grids)
    print(f"1. He+ (Z = 2), exact rows on L96 (96 functions), 60 digits; {len(table)} rows in {round(time.time() - t0, 1)} s")
    print("   int_panel k P dk: G(n) - G(32)   [the integrals themselves are one-electron values; not printed]")
    print("   panel " + "".join(f"{'n = ' + str(n):>12}" for n in NS + (24,)))
    for p in PANELS:
        ref = sums[(p[0], 32)]
        print(f"   {p[0]:<5} " + "".join(f"{mp.nstr(sums[(p[0], n)] - ref, 3):>12}" for n in NS + (24,)))
    for n in (8, 10, 12, 16):
        tot = sum(sums[(p[0], n)] for p in PANELS)
        print(f"   [0, 1e4]: G({n}) - rule H-E2's grid (40 + 24 per decade): "
              f"{mp.nstr(tot - sums[('H-E2', 0)], 3)}")
    print(f"   G(32) - rule H-E2's grid: {mp.nstr(sum(sums[(p[0], 32)] for p in PANELS) - sums[('H-E2', 0)], 3)}")


def he_part(workers, which):
    global _EVAL
    import he_pl2
    import he_pl2_ladder as hl
    import he_x1r1
    import po
    t0 = time.time()
    mp.mp.dps = he_pl2.DPS
    if _REAL_QUAD[0] is None:
        _REAL_QUAD[0] = he_pl2.quad_I
    he_pl2.quad_I = _REAL_QUAD[0]            # fill_quad points quad_I at its cache; restore the real one first
    he_pl2.integral.cache_clear()
    he_pl2.contracted.cache_clear()
    if which == "base":
        fb = po.po_set(5, "5/2", "4/5") + po.po_set(5, "4/5", "5/2")
    else:
        fb = hl.basis(5, "std", 4, 1, 1)

    def run():
        bpsi, xs, _ = he_pl2.solve_psi(5)
        _, L1, u, w = he_pl2.psi_functions(bpsi, xs)
        he_pl2.a_vector(fb, L1, u, w)
    nq, nnew = he_x1r1.fill_quad(run, workers)
    s = he_pl2.PL2(5, fb)
    gap_note = ""
    t1 = time.time()
    grids = {(p[0], n): nodes(p, n) for p in PANELS for n in NS + (24, 32)}
    if which == "std":                       # the steep basis: fewer n (each solve is slower)
        grids = {key: v for key, v in grids.items() if key[1] in (8, 12, 16, 24, 32)}
    ks = [kstr(k) for pts in grids.values() for k, _ in pts]
    _EVAL = he_eval(s)
    table = evaluate(ks, workers)
    radmax = max(v[1] for v in table.values())
    sums = panel_sums(table, grids, get=lambda v: v[0])
    ns = sorted({key[1] for key in grids if key[1] not in (24,)})
    print(f"2. helium 2³S, psi omega 5, basis '{which}' N {s.n}: {nq} quadratures ({nnew} new) and setup in "
          f"{round(t1 - t0, 1)} s; {len(table)} rows in {round(time.time() - t1, 1)} s; largest arb radius of kP "
          f"{mp.nstr(radmax, 2)}{gap_note}")
    print("   int_panel k P dk: G(n) - G(24)   [differences only]")
    print("   panel " + "".join(f"{'n = ' + str(n):>12}" for n in ns))
    for p in PANELS:
        ref = sums[(p[0], 24)]
        print(f"   {p[0]:<5} " + "".join(f"{mp.nstr(sums[(p[0], n)] - ref, 3):>12}" for n in ns))


def lowest_gap():
    """E(2³P) - E(2³S) on the base basis (the lowest root of H - E S on the ³Pᵒ base minus psi's E), to place d0."""
    import he_pl2
    import po
    mp.mp.dps = he_pl2.DPS
    fb = po.po_set(5, "5/2", "4/5") + po.po_set(5, "4/5", "5/2")
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1)
    from solver import lowest_eigenvalue
    e3p, _ = lowest_eigenvalue(H, S, -2.1331, prec=256)
    _, _, E = he_pl2.solve_psi(5)
    return mp.mpf(e3p.str(30, radius=False)) - E


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    parts = sys.argv[2].split(",") if len(sys.argv) > 2 else ["hep", "base", "std"]
    t0 = time.time()
    if "hep" in parts:
        print(f"d0 = {mp.nstr(D0, 5)}; lowest gap on the base basis E(2³P) - E(2³S) = {mp.nstr(lowest_gap(), 12)}")
        hep_part(workers)
    for which in ("base", "std"):
        if which in parts:
            he_part(workers, which)
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
