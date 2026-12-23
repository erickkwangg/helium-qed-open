"""W3c run 21: the rows of rule HE-E3 (NOTES.md section 31), stored per basis. Pointwise rows only: k R_N(k)/10 of
P_L3 for 2³S at the 36 nodes of the grid G(12) (he_kgrid.nodes, the same strings as rule HE-E2's rows) and at k = 0
(R_N(0)/10, the plateau of section 27). No integral over k is formed here; the rule's value is formed later from the
stored rows only (he_el3.py).

Bases: he_pl3.PL3(OMEGA_PSI, OMEGA, OMEGA, ladder=LADDER) with he_pl3_sub.Sub (rows in the subtracted form, H acting on
the regular basis functions; r2^-2 integrals in closed form, he_pl3_sub.use_exact_rm2). LADDER one of he_pl3's
(std, dense, half), he_pl3_reach's (ext, densex), or halfx = half + 7680, 10240, 15360, 20480 (this run).

Output: he_el3_rows/<LADDER>_o<OMEGA>_w<OMEGA_PSI>.json with N_D, N_P, E, the basis limit A3_N, and for each node its
panel, index, k (45 digits), and the midpoint and radius of k R_N(k)/10 and of its T and W parts (arb, 320 bits).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el3_rows.py LADDER OMEGA OMEGA_PSI [WORKERS]
"""
import json
import multiprocessing as mpc
import os
import sys
import time

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2_rows  # noqa: E402
import he_pl3 as h3  # noqa: E402
import he_pl3_reach as hr  # noqa: E402
import he_pl3_sub as hs  # noqa: E402

OUT = os.path.join(HERE, "he_el3_rows")
h3.LADDERS.update(hr.LADDERS)
h3.LADDERS["halfx"] = h3.lk_he.STEEP_HALF + ["7680", "10240", "15360", "20480"]

_SUB = None


def _row(kstr):
    rt, rw = _SUB.R_parts(kstr)
    if kstr == "0":
        v, vt, vw = (rt + rw) / 10, rt / 10, rw / 10
    else:
        k = flint.arb(kstr)
        v, vt, vw = k * (rt + rw) / 10, k * rt / 10, k * rw / 10
    return kstr, [(x.mid().str(50, radius=False), x.rad().str(5, radius=False)) for x in (v, vt, vw)]


def main(ladder, omega, omega_psi, workers=4):
    global _SUB
    t0 = time.time()
    hs.use_exact_rm2()
    s = h3.PL3(omega_psi, omega, omega, ladder=ladder)
    _SUB = hs.Sub(s)
    a3, a3t, a3w = _SUB.A3_N()
    t1 = time.time()
    nodes = he_el2_rows.grid()
    with mpc.get_context("fork").Pool(workers) as pool:
        res = dict(pool.map(_row, ["0"] + [k for _, _, k in nodes], chunksize=1))
    rows = [{"panel": pn, "i": i, "k": k, "kR10": res[k][0][0], "rad": res[k][0][1], "T": res[k][1][0],
             "W": res[k][2][0]} for pn, i, k in nodes]
    out = {"ladder": ladder, "omega": omega, "omega_psi": omega_psi, "N_D": s.nd, "N_P": s.np, "E": str(s.E),
           "A3_N": a3.mid().str(30, radius=False), "R_N(0)/10": list(res["0"][0]),
           "seconds": [round(t1 - t0, 1), round(time.time() - t1, 1)], "rows": rows}
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{ladder}_o{omega}_w{omega_psi}.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    radmax = max(float(r["rad"]) for r in rows)
    print(f"{ladder} omega {omega} omega_psi {omega_psi}: N_D {s.nd} N_P {s.np}; setup {out['seconds'][0]} s, rows "
          f"{out['seconds'][1]} s; largest radius {radmax:.1e}; wrote {os.path.relpath(path, HERE)}")


if __name__ == "__main__":
    a = sys.argv[1:]
    main(a[0], int(a[1]), int(a[2]), int(a[3]) if len(a) > 3 else 4)
