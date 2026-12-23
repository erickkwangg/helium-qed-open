"""W3c run 14: the rows of rule HE-E2 (NOTES.md section 23), stored per basis. Pointwise rows only: k P_N(k) at the 36
nodes of the grid G(12) (he_kgrid.nodes) and P_N(0) for guard g1. No integral over k is formed here; the rule's value
is formed later from the stored rows only.

Bases (psi = 2³S on the pair (5/2, 4/5) at OMEGA_PSI, he_pl2.solve_psi):
    halfx, halfx2, half   he_pl2_ladder.basis(max(5, OMEGA_PSI), LADDER, 4, 1, 1), rows by he_pl2.PL2
    half_x1r1             run 11's half ladder at omega 5 with its 12 x1/r1 functions (zeta 3, 6; beta 4/5, 5/2; b = 1, 2, 3),
                          rows by he_x1r1.PL2X (OMEGA_PSI 5 only)

Output: he_el2_rows/<BASIS>_w<OMEGA_PSI>.json with the basis, N, E, the k = 0 identity of section 13 (P0_exact), P_N(0),
and for each node its panel, index, k (45 digits), and the midpoint and radius of k P_N(k) (arb, 320 bits).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el2_rows.py BASIS OMEGA_PSI [WORKERS]
      (one basis per process: he_x1r1.fill_quad may be called only once in a process). Run 14's quadratures (6 339, all
      those of halfx2 at OMEGA_PSI 5, which include halfx's and half's) are committed: first
      gunzip -c helium/checks/w3c/he_el2_rows/quad_cache.json.gz > /tmp/w3c_quad_cache.json   (or to $W3C_QCACHE)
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

import he_kgrid  # noqa: E402
import he_pl2  # noqa: E402
import he_pl2_ladder as hl  # noqa: E402
import he_x1r1  # noqa: E402

OUT = os.path.join(HERE, "he_el2_rows")
NODE_DPS = 50
N_GRID = 12


def grid():
    """[(panel, index, k string)] of G(12), computed at NODE_DPS digits (the same strings every time)."""
    with mp.workdps(NODE_DPS):
        return [(p[0], i, mp.nstr(k, 45, strip_zeros=False))
                for p in he_kgrid.PANELS for i, (k, _) in enumerate(he_kgrid.nodes(p, N_GRID))]


_S = None


def _row(kstr):
    """k P_N(k) at k = kstr; for kstr 'P0', P_N(0) itself (guard g1)."""
    v = _S.P("0") if kstr == "P0" else flint.arb(kstr) * _S.P(kstr)
    return kstr, v.mid().str(50, radius=False), v.rad().str(5, radius=False)


def build(basis, om_psi, workers):
    if basis == "half_x1r1":
        assert om_psi == 5
        old, new = hl.basis(5, "half", 4, 1, 1), he_x1r1.new_set(("3", "6"), he_x1r1.BETAS, (1, 2, 3))
    else:
        old, new = hl.basis(max(5, om_psi), basis, 4, 1, 1), []

    def run():
        bpsi, xs, _ = he_pl2.solve_psi(om_psi)
        _, L1, u, w = he_pl2.psi_functions(bpsi, xs)
        he_pl2.a_vector(old + new, L1, u, w)
        if new:
            he_x1r1.new_rows(old, new)
    nq, nnew = he_x1r1.fill_quad(run, workers)
    if new:
        s = he_x1r1.PL2X(om_psi, old, new)
    else:
        s = he_pl2.PL2(om_psi, old)
    return s, nq, nnew


def main(basis, om_psi, workers=4):
    global _S
    t0 = time.time()
    mp.mp.dps = he_pl2.DPS
    s, nq, nnew = build(basis, om_psi, workers)
    t1 = time.time()
    g = he_pl2.PL2.guards(s)                     # works for PL2X too (psi, norm, E)
    _S = s
    nodes = grid()
    ctx = mpc.get_context("fork")
    with ctx.Pool(workers) as pool:
        res = dict((k, (m, r)) for k, m, r in pool.map(_row, ["P0"] + [k for _, _, k in nodes], chunksize=1))
    rows = [{"panel": pn, "i": i, "k": k, "kP": res[k][0], "rad": res[k][1]} for pn, i, k in nodes]
    out = {"basis": basis, "omega_psi": om_psi, "N": s.n, "E": mp.nstr(s.E, 30), "P0_exact": mp.nstr(g["P0_exact"], 30),
           "P_N(0)": list(res["P0"]),
           "quadratures": [nq, nnew], "seconds": [round(t1 - t0, 1), round(time.time() - t1, 1)], "rows": rows}
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{basis}_w{om_psi}.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    radmax = max(float(r["rad"]) for r in rows)
    print(f"{basis} omega_psi {om_psi}: N {s.n}; {nq} quadratures ({nnew} new); setup {out['seconds'][0]} s, rows "
          f"{out['seconds'][1]} s; largest radius {radmax:.1e}; wrote {os.path.relpath(path, HERE)}")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], int(a[1]), int(a[2]) if len(a) > 2 else 4)
