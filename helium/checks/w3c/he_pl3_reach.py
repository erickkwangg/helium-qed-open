"""W3c run 18: the subtracted rows of P_L3(k) for helium 2³S on steep ladders of longer reach, out to k = 2^20 (blind;
NOTES.md section 28). Pointwise only: no integral over k and no value of E_L3 is formed here. Every number printed is an
estimate on a finite basis.

he_pl3_sub.py (run 17) gives R_N(k) = -[3 sigma^T (H_D - (E - k) S_D)^-1 sigma - 2 eta^T (H_P - (E - k) S_P)^-1 zeta] / N
and its basis limit A3_N = lim k R_N(k)/10 = -(3 sigma^T S_D^-1 sigma - 2 eta^T S_P^-1 zeta) / (10 N). Run 17 varied the
ladder's density (std, dense, half) but not its reach: every ladder stopped at kappa_max = 5 120. This script adds two
ladders of longer reach, both containing `dense` (kappa 10 to 5 120, ratio 2):

    ext     dense + 10 240                (R3c's lk_he.STEEP_EXT; kappa_max 10 240)
    densex  dense + 10 240 + 20 480       (kappa_max 20 480)

and prints, at k = 0 and at k = 4^j up to 2^20, R_N(k)/10, the E_L3 integrand before its constants are subtracted,
k R_N(k)/10, its distance from the basis's own limit, k R_N(k)/10 - A3_N, and the T and W parts of R_N(k). At k = 0,
-R_N(0)/10 is run 17's plateau, the estimate of psi's own F3. Nothing of he_pl3.py or he_pl3_sub.py is changed: the two
ladders are added to he_pl3.LADDERS at run time. The direct form P_N(k) is not computed (it is not needed for k R_N/10).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_pl3_reach.py OMEGA OMEGA_PSI LADDER [fit]
      (OMEGA for both the ³Dᵉ and the ³Pᵒ set, as he_pl3_sub.py's OMEGA_D = OMEGA_P; LADDER one of std, dense, half,
      ext, densex; with `fit`, the k list KS_FIT, 21 values from 64 to 65 536 in steps of about sqrt 2, for the
      large-k fits of he_pl3_tail.py, in place of KS)
"""
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl3 as h3  # noqa: E402
import he_pl3_sub as hs  # noqa: E402

LADDERS = {"ext": h3.lk_he.STEEP_EXT, "densex": h3.lk_he.STEEP_DENSE + ["10240", "20480"]}
KS = ["0"] + [str(4 ** j) for j in range(11)]          # 0, 1, 4, ..., 4^10 = 2^20
KS_FIT = [str(round(2 ** (j / 2))) for j in range(12, 33)]      # 64, 91, 128, ..., 46341, 65536


def main(omega, omega_psi, ladder, ks=KS):
    t0 = time.time()
    h3.LADDERS.update(LADDERS)
    hs.use_exact_rm2()
    s = h3.PL3(omega_psi, omega, omega, ladder=ladder)
    sub = hs.Sub(s)
    a3, a3t, a3w = sub.A3_N()
    print(f"omega_psi {omega_psi}  omega_D {omega}  omega_P {omega}  ladder {ladder} "
          f"(kappa {h3.LADDERS[ladder][0]} to {h3.LADDERS[ladder][-1]}, {len(h3.LADDERS[ladder])} values)  "
          f"N_D {s.nd}  N_P {s.np}  (source vectors {sub.seconds} s, all {round(time.time() - t0, 1)} s)")
    print(f"  basis A3_N {a3.str(12, radius=False)}  (T part {a3t.str(10, radius=False)}, W part {a3w.str(10, radius=False)})")
    print("  k          R_N(k)/10                k R_N(k)/10          k R_N/10 - A3_N      R_N T part        R_N W part")
    rows = {}
    for kk in ks:
        rt, rw = sub.R_parts(kk)
        r = (rt + rw) / 10
        kr = r * flint.arb(kk)
        rows[kk] = (r, kr, rt, rw)
        print(f"  {kk:8s} {r.str(16, radius=False):>22s} {kr.str(16, radius=False):>22s} "
              f"{(kr - a3).str(10, radius=False):>18s} {rt.str(12, radius=False):>18s} {rw.str(12, radius=False):>18s}",
              flush=True)
    print(f"seconds {round(time.time() - t0, 1)}")
    return s, sub, (a3, a3t, a3w), rows


if __name__ == "__main__":
    mp.mp.dps = hs.hp.DPS
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3],
         KS_FIT if len(sys.argv) > 4 and sys.argv[4] == "fit" else KS)
