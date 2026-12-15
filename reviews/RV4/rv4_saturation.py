#!/usr/bin/env python3
"""RV4 items 1 and 2: the intermodulated-fluorescence line at finite light power (all orders),
for LU16's line and pressures, from the density-matrix solver of rv4_gobe.py.

For each collision model and pressure it tabulates the local signal S_loc(D; g^2) on a grid of
detunings D and squared half Rabi frequencies g^2 (both beams equal, as behind a 50:50 splitter).
rv4_lu16.py turns the table into power series for a Gaussian beam and applies LU16's procedure.

Units: MHz for every frequency and rate (rates are divided by 2 pi).  Estimates (double precision).
The recoil frequency is scaled up by KAPPA to shorten the momentum grid; the centre displacement is
linear in delta to (delta/width)^2, which the script checks by repeating one case with KAPPA/2.

Usage:  python reviews/RV4/rv4_saturation.py        (about 10 minutes on 4 cores)
        RV4_KAPPA=2 python reviews/RV4/rv4_saturation.py   (convergence run in the recoil scaling; longer)
Output: rv4_saturation.json, rv4_saturation_output.txt  (with the suffix _kappa2 for the convergence run)
"""
import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import json  # noqa: E402
import math  # noqa: E402
import multiprocessing as mp  # noqa: E402
import pathlib  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rv4_gobe import Gobe, lorentz_fit  # noqa: E402

# ---- inputs (sources in rv4_lu16.py and REPORT.md section 2)
DELTA = 0.144290            # MHz, recoil frequency h nu^2 / (2 M c^2) of the 588 nm line
GA_RAD = 1e3 / (2 * math.pi * 98.0)     # MHz, 2 3P0, lifetime 98 ns
GB_RAD = 11.26              # MHz, 3 3D1 natural width
BETA = 5.0 / 9.0            # branching 3 3D1 -> 2 3P0 (LS coupling, exact)
BROAD = 48.2                # MHz/Torr, LU16's pressure broadening (FWHM)
W0 = 18.5                   # MHz, LU16's width at zero power and pressure (FWHM)
PRESSURES = (0.100, 0.150, 0.200)       # Torr
KAPPA = int(os.environ.get("RV4_KAPPA", "4"))   # recoil scaling used for the tables (4 by default; 2 for the convergence run)
SUFFIX = "" if KAPPA == 4 else f"_kappa{KAPPA}"
D_GRID = np.linspace(-60.0, 60.0, 25)   # MHz
G2_GRID = 512.0 / np.sqrt(2.0) ** np.arange(20)       # MHz^2, descending

# collision models: fraction eta of the population loss rate (= BROAD * P in total) in the lower level;
# width: "hom" = the measured width is homogeneous, gab = (W0 + BROAD P)/2;
#        "nat" = only natural + collisional width is homogeneous, gab = (GA_RAD + GB_RAD + BROAD P)/2
MODELS = {"eta0.50_hom": (0.50, "hom"), "eta0.25_hom": (0.25, "hom"), "eta0.25_nat": (0.25, "nat")}


def rates(eta, width, P):
    Ga = GA_RAD + eta * BROAD * P
    Gb = GB_RAD + (1 - eta) * BROAD * P
    gab = (W0 + BROAD * P) / 2 if width == "hom" else (GA_RAD + GB_RAD + BROAD * P) / 2
    return Ga, Gb, gab


def tau_eff(Ga, Gb):
    """Saturation time: local saturation parameter per beam S = (2 g^2 / gab) * tau_eff."""
    return (1 / Ga) * (1 - BETA * GB_RAD / Gb) + 1 / Gb


def one_row(args):
    name, P, g2, kappa = args
    eta, width = MODELS[name]
    Ga, Gb, gab = rates(eta, width, P)
    S = 2 * g2 / gab * tau_eff(Ga, Gb)
    delta = kappa * DELTA
    M = 6 if S <= 1.0 else (10 if S <= 4.0 else 14)
    N = int((D_GRID.max() + 14 * gab * math.sqrt(1 + 2 * S)) / (2 * delta)) + 1
    G = Gobe(N, M, delta, Ga, Gb, gab, BETA * GB_RAD)
    g = math.sqrt(g2)
    row = [G.cross(float(D), g, g) for D in D_GRID]
    return name, P, g2, kappa, S, M, N, row


def main():
    lines = []

    def out(s=""):
        lines.append(s); print(s, flush=True)

    t0 = time.time()
    jobs = [(name, P, float(g2), KAPPA) for name in MODELS for P in PRESSURES for g2 in G2_GRID]
    # the recoil-scaling check: one model and pressure again with half the scaling
    jobs += [("eta0.50_hom", 0.200, float(g2), KAPPA // 2) for g2 in G2_GRID[[2, 6, 10, 19]]]
    with mp.Pool(min(4, os.cpu_count() or 1)) as pool:
        results = pool.map(one_row, jobs, chunksize=1)
    tables = {}
    check = []
    for name, P, g2, kappa, S, M, N, row in results:
        if kappa != KAPPA:
            check.append((g2, S, row))
            continue
        t = tables.setdefault(name, {}).setdefault(f"{P:.3f}", {"g2": [], "S": [], "M": [], "N": [], "signal": []})
        t["g2"].append(g2); t["S"].append(S); t["M"].append(M); t["N"].append(N); t["signal"].append(row)

    out("RV4: intermodulated-fluorescence line at finite power, density-matrix solution (estimates)")
    out("=" * 96)
    out(f"recoil scaling kappa = {KAPPA} (delta' = {KAPPA * DELTA:.4f} MHz); detunings {D_GRID[0]:+.0f} .. {D_GRID[-1]:+.0f} MHz, "
        f"{len(D_GRID)} points; g^2 from {G2_GRID[-1]:.3f} to {G2_GRID[0]:.0f} MHz^2; wall time {time.time() - t0:.0f} s")
    out("local signal (no beam average): centre and width of one fitted Lorentzian against the saturation parameter")
    out("S = 2 g^2 tau_eff / gamma_ab per beam; b in units of the recoil frequency")
    for name in MODELS:
        eta, width = MODELS[name]
        for P in PRESSURES:
            t = tables[name][f"{P:.3f}"]
            Ga, Gb, gab = rates(eta, width, P)
            pert = (Gb - Ga) / (Ga + Gb - BETA * GB_RAD)
            out(f"  model {name}, {1e3 * P:.0f} mTorr: Gamma_a {Ga:.3f}, Gamma_b {Gb:.3f}, gamma_ab {gab:.3f} MHz; "
                f"fourth-order b/delta = {pert:+.4f}")
            for k in range(len(t["g2"]) - 1, -1, -3):
                c, w, a, o = lorentz_fit(D_GRID, np.array(t["signal"][k]))
                out(f"      g^2 = {t['g2'][k]:8.3f}  S = {t['S'][k]:6.3f}  (M = {t['M'][k]}, N = {t['N'][k]}):  "
                    f"b/delta = {c / (KAPPA * DELTA):+.4f}   FWHM = {w:6.2f} MHz")
    out("")
    out("recoil-scaling check (model eta0.50_hom, 200 mTorr): b/delta' with kappa and kappa/2")
    t = tables["eta0.50_hom"]["0.200"]
    worst = 0.0
    for g2, S, row in sorted(check):
        k = t["g2"].index(g2)
        c4 = lorentz_fit(D_GRID, np.array(t["signal"][k]))[0] / (KAPPA * DELTA)
        c2 = lorentz_fit(D_GRID, np.array(row))[0] / (KAPPA // 2 * DELTA)
        worst = max(worst, abs(c4 / c2 - 1))
        out(f"      S = {S:6.3f}:  kappa = {KAPPA}: {c4:+.5f}   kappa = {KAPPA // 2}: {c2:+.5f}   ratio - 1 = {c4 / c2 - 1:+.1e}")
    out(f"      largest relative difference {worst:.1e}: the displacement is proportional to delta at this level")
    res = {"delta": DELTA, "kappa": KAPPA, "D": list(map(float, D_GRID)), "pressures": list(PRESSURES),
           "models": {k: {"eta": v[0], "width": v[1]} for k, v in MODELS.items()},
           "tables": tables, "scaling_check_worst": worst}
    (HERE / f"rv4_saturation{SUFFIX}.json").write_text(json.dumps(res) + "\n")
    (HERE / f"rv4_saturation{SUFFIX}_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
