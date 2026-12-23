"""W3c run 5: P_L2(k) of helium 2³S on one of R3c's steep bases (`lk_he.basis_lk`), with the non-standard integrals
of he_pl2.py computed first, in parallel. A diagnostic: pointwise P_L2(k) at large k against the large-k form of
YPP18 appendix B (A2 + B2/sqrt(k) + ...), no integral over k.

Steps: (1) a pass with the quadrature stubbed out lists the distinct non-standard integrals the vector a needs;
(2) a pool of WORKERS processes evaluates them (he_pl2.quad_I, 80 digits); (3) the vector a is built with them, and
P_L2,N(k) solved at the k below in arb.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl2_steep.py OMEGA_PSI OMEGA LABEL [WORKERS]
      python helium/checks/w3c/he_pl2_steep.py fit OUTPUT_FILE       (the B2 diagnostic of run 5 on stored rows)
"""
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
import lk_he  # noqa: E402

KS = ["0", "1", "10", "100", "1000", "3000", "10000", "30000", "100000", "300000", "1000000"]


def _work(chunk):
    mp.mp.dps = he_pl2.DPS
    return [(key, mp.nstr(he_pl2.quad_I(*key), he_pl2.DPS + 5)) for key in chunk]


def main(om_psi, om, label, workers=4):
    t0 = time.time()
    mp.mp.dps = he_pl2.DPS
    fb = lk_he.basis_lk(om, label)
    keys = set()
    real_quad = he_pl2.quad_I

    def stub(i, j, k, e, A, B):
        keys.add((i, j, k, e, A, B))
        return mp.mpf(0)
    he_pl2.quad_I = stub
    basis, xs, E = he_pl2.solve_psi(om_psi)
    _, L1, u, w = he_pl2.psi_functions(basis, xs)
    he_pl2.a_vector(fb, L1, u, w)
    he_pl2.quad_I = real_quad                  # the workers (forked) must see the real quadrature
    he_pl2.integral.cache_clear()
    he_pl2.contracted.cache_clear()
    keys = sorted(keys)
    chunks = [keys[i::workers * 8] for i in range(workers * 8)]
    with mpc.Pool(workers) as pool:
        done = pool.map(_work, chunks)
    table = {key: mp.mpf(v) for part in done for key, v in part}
    t1 = time.time()
    he_pl2.quad_I = lambda i, j, k, e, A, B: table[(i, j, k, e, A, B)]
    s = he_pl2.PL2(om_psi, fb)
    he_pl2.quad_I = real_quad
    g = s.guards()
    rad = he_pl2.delta_sum(s.basis_psi, s.x)
    d4 = 32 * rad / s.norm                     # 4 pi <delta(r1) + delta(r2)>
    B2 = -mp.sqrt(2) * 4 * d4                  # -sqrt(2) Z^2 4 pi <...>, Z = 2
    C2 = 4 * d4                                # (Z^3/2) 4 pi <...>
    A2N = s.A2N()
    print(f"basis {label} omega {om} N {s.n}; psi omega {om_psi} ({len(basis)} functions) E {mp.nstr(s.E, 16)}; "
          f"{len(keys)} non-standard integrals in {round(t1 - t0, 1)} s on {workers} workers")
    print("P(0): identity", mp.nstr(g["P0_exact"], 16), " basis", s.P(0).str(16, radius=False))
    print("4pi<d(r1)+d(r2)>", mp.nstr(d4, 16), " B2", mp.nstr(B2, 12), " C2", mp.nstr(C2, 12))
    print("A2N = lim kP", A2N.str(16, radius=False))
    for kk in KS[1:]:
        v = s.P(kk)
        kp = flint.arb(kk) * v
        rest = (kp - A2N) * flint.arb(kk).sqrt()
        print("k", kk, " kP", kp.str(16, radius=False), " (kP - A2N) sqrt(k)", rest.str(10, radius=False))
    print("total seconds", round(time.time() - t0, 1))




def fit_b2(path):
    """Run 5's diagnostic, from a stored output: k P = A + B / sqrt(k) + (C2 ln k + D)/k solved for A, B, D on three k of a
    window, with C2 fixed at YPP18 appendix B's value; B against appendix B's B2. Prints one line per window."""
    import re
    mp.mp.dps = 30
    t = open(path).read()
    kp = {mp.mpf(k): mp.mpf(v) for k, v in re.findall(r"k (\d+)\s+kP (\S+)", t)}
    B2 = mp.mpf(re.search(r"B2 (\S+)", t).group(1))
    C2 = mp.mpf(re.search(r"C2 (\S+)", t).group(1))
    for ks in ([100, 1000, 10000], [1000, 3000, 10000], [3000, 10000, 30000], [1000, 10000, 100000]):
        ks = [mp.mpf(k) for k in ks]
        M = mp.matrix([[1, 1 / mp.sqrt(k), 1 / k] for k in ks])
        A, B, D = mp.lu_solve(M, mp.matrix([kp[k] - C2 * mp.log(k) / k for k in ks]))
        print("fit k =", [int(k) for k in ks], " A", mp.nstr(A, 8), " B", mp.nstr(B, 8), " B/B2", mp.nstr(B / B2, 6),
              " D", mp.nstr(D, 5))


if __name__ == "__main__":
    if sys.argv[1] == "fit":
        fit_b2(sys.argv[2])
    else:
        main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 4)
