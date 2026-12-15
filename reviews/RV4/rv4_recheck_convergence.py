#!/usr/bin/env python3
"""RV4, second run: is the first run's density-matrix solver converged at high light power?

rv4_saturation.py truncates the coherences at an order M (6 for a saturation parameter up to 1, 10 up
to 4, 14 above) and the momentum ladder at N states.  This script repeats cases at the upper end of
each range with the M of the tables, with higher M and with the ladder 1.5 times longer, and prints
the fitted centre and width.

All numbers are estimates (double precision).

Usage:  python reviews/RV4/rv4_recheck_convergence.py        (about 5 minutes)
Output: rv4_recheck_convergence_output.txt, rv4_recheck_convergence.json
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rv4_gobe import Gobe, lorentz_fit  # noqa: E402

DELTA = 0.144290
GA_RAD = 1e3 / (2 * math.pi * 98.0)
GB_RAD = 11.26
BETA = 5 / 9
BROAD, W0 = 48.2, 18.5
D_GRID = np.linspace(-60.0, 60.0, 25)


def main():
    lines = []

    def out(s=""):
        lines.append(s)
        print(s, flush=True)

    kappa = 4
    delta = kappa * DELTA
    res = {}
    out("RV4 second run: convergence of the first run's solver in coherence order M and ladder length N (estimates)")
    out("=" * 108)
    out("rv4_saturation.py: M = 6 for a saturation parameter S <= 1, 10 for S <= 4, 14 above.  Each case below sits at the")
    out("upper end of one of these ranges, where the truncation is worst.  Recoil x 4, homogeneous width.")
    # (share, pressure, g^2, M of the tables, other M)
    cases = [(0.50, 0.200, 44.0, 6, (10, 14)),
             (0.50, 0.200, 178.0, 10, (14, 18)),
             (0.50, 0.200, 362.03867196751236, 14, (18,)),
             (0.25, 0.100, 362.03867196751236, 14, (20,))]
    worst = 0.0
    for eta, P, g2, m_used, m_other in cases:
        Ga = GA_RAD + eta * BROAD * P
        Gb = GB_RAD + (1 - eta) * BROAD * P
        gab = (W0 + BROAD * P) / 2
        tau_eff = (1 / Ga) * (1 - BETA * GB_RAD / Gb) + 1 / Gb
        S = 2 * g2 / gab * tau_eff
        N0 = int((D_GRID.max() + 14 * gab * math.sqrt(1 + 2 * S)) / (2 * delta)) + 1
        g = math.sqrt(g2)
        out(f"share {eta:.2f}, {1e3 * P:.0f} mTorr, g^2 = {g2:.1f} MHz^2, S = {S:.2f}")
        vals = {}
        for (M, N) in [(m_used, N0)] + [(m, N0) for m in m_other] + [(m_used, int(1.5 * N0))]:
            G = Gobe(N, M, delta, Ga, Gb, gab, BETA * GB_RAD)
            c, w, a, o = lorentz_fit(D_GRID, np.array([G.cross(float(D), g, g) for D in D_GRID]))
            vals[(M, N)] = c / delta
            res[f"{eta}|{P}|{g2:.1f}|{M}|{N}"] = [c / delta, w]
            tag = "  <- as in the tables" if (M, N) == (m_used, N0) else ""
            out(f"   M = {M:2d}, N = {N:4d}: b/delta' = {c / delta:+.6f}, FWHM = {w:.3f} MHz{tag}")
        ref = vals[(m_used, N0)]
        change = max(abs(v - ref) for k, v in vals.items() if k != (m_used, N0))
        worst = max(worst, change)
        out(f"   change from the tables' setting to a higher order or a longer ladder: at most {change:.1e}")
    out(f"largest change of b/delta': {worst:.1e}  (the finite-power effects themselves are 1e-2 to 1e-1)")
    res["worst_change"] = worst
    (HERE / "rv4_recheck_convergence.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_convergence_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
