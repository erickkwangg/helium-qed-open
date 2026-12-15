#!/usr/bin/env python3
"""N1, part 3 (estimates): T(s) beyond the alpha^6 term on a grid in ln s, for the wave-function averages of
the next run.  Same code path as n1_kernel_numerics.py (validated there against N3 to 2e-15 and RV2 to 1e-6).

Columns: s; T_total (the complete potential = Au-Feinberg-Sucher); T_T (RV1's mechanism); T_CT = T_total - T_T;
Phi7_total(s) = (88/45)(3 pi/4)... in T units: the alpha^7 truncation of T_total,
    Phi7_total(s) = (22 pi/15) [ln s + ln(k0/2) + ln 2 + gamma - 193/165],
and the remainder T_total - Phi7_total.  (In T units U = (4/(3 pi)) T, so (88/45) in U is (22 pi/15) in T.)
ln k0 = 2.984 128 555 765 498 (1s Bethe logarithm in Ry; Drake & Swainson, Phys. Rev. A 41, 1243 (1990);
N3 recomputed it from the same response to 4e-16).

Grid: s = 10^(k/8), k = -32 ... 8 (1e-4 to 10), 41 points.  Exploratory (D-007).

Run:  python3 helium/derivation/n1/n1_tgrid.py     (about 10 minutes)
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import n1_kernel_numerics as nk  # noqa: E402


def main(k_lo=-32, k_hi=8, tag=""):
    t0 = time.time()
    mp.mp.dps = 40
    nk.S_M4 = mp.mpf(319) / 12
    lnk0 = mp.mpf("2.984128555765498")
    c_tot = mp.log(2) + mp.euler - mp.mpf(193) / 165
    rows = []
    out = ["N1 part 3: T(s) beyond alpha^6 on a grid (estimates; quadrature at 40 digits)",
           f"{'s':>12} {'T_total':>22} {'T_RV1mech':>22} {'T_CT':>18} {'Phi7_total':>18} {'T_total-Phi7':>18}"]
    for k in range(k_lo, k_hi + 1):
        s = mp.mpf(10) ** (mp.mpf(k) / 8)
        U_tot = nk.U_sub("total", s) + mp.pi / s**3
        U_TT = nk.U_sub("TT", s)
        T_tot = 3 * mp.pi / 4 * (U_tot - mp.pi / s**3 + mp.mpf(7) / 6 / s**2 - mp.pi / 3 / s)
        T_T = 3 * mp.pi / 4 * (U_TT + 1 / (2 * s**2) - mp.pi / 4 / s)
        phi7 = 22 * mp.pi / 15 * (mp.log(s) + lnk0 - mp.log(2) + c_tot)
        rows.append({"k": k, "s": mp.nstr(s, 20), "T_total": mp.nstr(T_tot, 16), "T_RV1_mechanism": mp.nstr(T_T, 16),
                     "T_CT": mp.nstr(T_tot - T_T, 16), "Phi7_total": mp.nstr(phi7, 16), "remainder_total": mp.nstr(T_tot - phi7, 16)})
        out.append(f"{mp.nstr(s, 6):>12} {mp.nstr(T_tot, 14):>22} {mp.nstr(T_T, 14):>22} {mp.nstr(T_tot - T_T, 10):>18}"
                   f" {mp.nstr(phi7, 10):>18} {mp.nstr(T_tot - phi7, 10):>18}")
        print(out[-1], flush=True)
    out.append(f"runtime {time.time() - t0:.0f} s")
    json.dump({"grid": rows, "lnk0": str(lnk0), "definition": __doc__.split("Columns:")[1].split("Grid:")[0].strip()},
              open(os.path.join(HERE, f"n1_tgrid{tag}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"n1_tgrid{tag}_output.txt"), "w").write("\n".join(out) + "\n")


def merge(tags):
    """Join the parts computed in parallel (python3 n1_tgrid.py --part LO HI TAG, then --merge TAG1 TAG2 ...)."""
    rows, outs = [], []
    for t in tags:
        rows += json.load(open(os.path.join(HERE, f"n1_tgrid{t}.json")))["grid"]
        outs += open(os.path.join(HERE, f"n1_tgrid{t}_output.txt")).read().splitlines()[2:]
    rows.sort(key=lambda r: r["k"])
    assert [r["k"] for r in rows] == list(range(-32, 9))
    head = ["N1 part 3: T(s) beyond alpha^6 on a grid (estimates; quadrature at 40 digits; computed in parts: "
            + ", ".join(tags) + ")",
            f"{'s':>12} {'T_total':>22} {'T_RV1mech':>22} {'T_CT':>18} {'Phi7_total':>18} {'T_total-Phi7':>18}"]
    body = sorted([o for o in outs if not o.startswith("runtime")], key=lambda o: float(o.split()[0]))
    json.dump({"grid": rows, "lnk0": "2.984128555765498", "definition": __doc__.split("Columns:")[1].split("Grid:")[0].strip()},
              open(os.path.join(HERE, "n1_tgrid.json"), "w"), indent=1)
    open(os.path.join(HERE, "n1_tgrid_output.txt"), "w").write("\n".join(head + body) + "\n")
    for t in tags:
        os.remove(os.path.join(HERE, f"n1_tgrid{t}.json"))
        os.remove(os.path.join(HERE, f"n1_tgrid{t}_output.txt"))


if __name__ == "__main__":
    if "--part" in sys.argv:
        i = sys.argv.index("--part")
        main(int(sys.argv[i + 1]), int(sys.argv[i + 2]), sys.argv[i + 3])
    elif "--merge" in sys.argv:
        merge(sys.argv[sys.argv.index("--merge") + 1:])
    else:
        main()
