"""Where the basis gap of P_pwf's delta psi part for 2³P comes from: channel ladders with and without delta psi's own
steep exponents (W3c run 81; NOTES.md section 97). Blind to the lead (section 0). Estimates on finite bases; nothing is
compared with the lead's or a published value. No integral over k, no value of E_L1, no QED number.

Run 70 (section 84) found the delta psi part's basis limit lim k T_d above A1's direct value by 3.1e-3 on the r4
channel ladder at omega 4, 2.2e-4 on r2, 9.3e-5 on `half`, falling with omega and not with the ladder's top (r4x, r2x
the same as r4, r2). Run 81 (he_2p_lnk_refit.py) found that the rows sit on that limit across the grid: the rows of
r2 and `half` at omega 4 differ by 0.71, 1.36, 1.06 and 0.97 times their gap difference at k = 10, 100, 10^3 and 10^4,
so the gap is an offset of k T_d from k ~ 10 on, worth about gap x K in I1 over [0, K]. A guess at its cause: delta
psi's steep functions (he_2p_dpsi.LADDERS["r4"], kappa 8 x 4^n) have exponents that no channel ladder holds (10 x 2^n),
so P delta psi is not in the channels' span at the scales kappa ~ 8 to 32 where the rows meet it first (k ~ kappa^2/2).
This tries channel ladders that hold delta psi's exponents: "d4" (exactly they, 8 to 32 768) against r4 (10 to 2 560)
and r4x (10 to 40 960), and "r2d" (r2 plus 8, 32, 128, 512, 2 048) against r2. Also "r2xx", r2x (ratio 2 up to
40 960) carried on to 655 360, on run 80's dense k grid, for the Q part's rows below 10^4, which move by about 1 in I1
from r2 to r2x (their gap sits mostly beyond the grid).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_gap.py LADDER [OMEGA [WORKERS [dense]]]
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402
import he_2p_pwf as pw  # noqa: E402

OUT = os.path.join(HERE, "he_2p_pwf_gap_rows.json")
KS = ("0", "1", "10", "100", "1000", "10000", "100000")
KS_DENSE = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000",
            "50000", "100000")      # he_2p_pwf_ps.KS_DENSE, as run 80's 'Q rows' in he_2p_xd_rows.json
EXTRA = {"d4": tuple(dp.LADDERS["r4"]),
         "r2d": tuple(sorted(set(pw.LADDERS["r2"]) | {"8", "32", "128", "512", "2048"}, key=lambda s: int(s))),
         "r2xx": tuple(pw.LADDERS["r2x"]) + ("81920", "163840", "327680", "655360")}


def install():
    for name, lad in EXTRA.items():
        pw.LADDERS.setdefault(name, lad)


def gaps(r):
    mp.mp.dps = 30
    return {k: mp.mpf(r["limit"][k]) - mp.mpf(r["A1 direct"][k]) for k in ("B", "A", "Q")}


def main(argv):
    lad = argv[0]
    om = int(argv[1]) if len(argv) > 1 else 4
    wk = int(argv[2]) if len(argv) > 2 else 2
    ks = KS_DENSE if len(argv) > 3 and argv[3] == "dense" else KS
    install()
    print(f"W3c run 81: P_pwf's parts of 2³P on channel ladder {lad} = {pw.LADDERS[lad]} at omega {om}, delta psi on run "
          "69's set (he_2p_dpsi.LADDERS['r4'] steep functions); the basis gap lim k T - A1 direct (NOTES.md section 97). "
          "Estimates.", flush=True)
    r = pw.rows(om, lad, wk, ks=ks)
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    allr[f"{om} {lad}"] = r
    tmp = OUT + ".tmp"
    with open(tmp, "w") as fh:
        json.dump(allr, fh, indent=1)
    os.replace(tmp, OUT)
    print(f"gap lim k T - A1 direct on {lad}, omega {om}: " + ", ".join(f"{k} {mp.nstr(v, 5)}" for k, v in gaps(r).items()),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
