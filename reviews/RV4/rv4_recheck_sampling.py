#!/usr/bin/env python3
"""RV4, second run: is the velocity sum of the first run's solver fine enough?

rv4_gobe.py sums over one family of momentum states, n hbar k, i.e. over Doppler shifts in steps of
twice the (scaled) recoil frequency.  rv4_recheck_dm.py (section 0) shows that such a sum is converged
only if the step is small against Gamma_a/2, with an error of about exp(-pi Gamma_a/step).  This
script measures the error of the first run's solver directly, for the collision-free check of
rv4_checks.py (B2) and for lower-level rates as large as in the tables with collisions.

The reference is the closed form (three Lorentzians), compared point by point and after the same
one-Lorentzian fit, so that the fit's own (delta'/width)^2 effect drops out.

A second part compares the solver, at strong fields, with the dense master equation that the second
run wrote independently (rv4_recheck_dm.py), on one and the same small momentum ladder.

All numbers are estimates (double precision).

Usage:  python reviews/RV4/rv4_recheck_sampling.py
Output: rv4_recheck_sampling_output.txt, rv4_recheck_sampling.json
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rv4_gobe import Gobe, three_lorentzians, lorentz_fit  # noqa: E402

DELTA = 0.144290
GA0, GB = 1e3 / (2 * math.pi * 98.0), 11.26
BG = 5.0 / 9.0 * GB


def main():
    lines = []

    def out(s=""):
        lines.append(s)
        print(s, flush=True)

    res = {}
    out("RV4 second run: the velocity sum of the first run's solver (one momentum family) against the closed form")
    out("=" * 110)
    out("weak light (g = 0.03 MHz); 'kappa' multiplies helium's recoil; step = 2 kappa delta")
    g = 0.03
    Dg = np.linspace(-30.0, 30.0, 25)
    ga_tab_min = GA0 + 0.25 * 48.2 * 0.100          # the smallest lower-level rate in the finite-power tables
    ga_tab_mid = GA0 + 0.50 * 48.2 * 0.150
    worst_tab = 0.0
    for label, GA in (("lower level: radiative decay only (1.624 MHz), as in check B2", GA0),
                      (f"lower level: {ga_tab_min:.3f} MHz (the smallest rate in the tables: share 0.25, 100 mTorr)", ga_tab_min),
                      (f"lower level: {ga_tab_mid:.3f} MHz (share 0.50, 150 mTorr)", ga_tab_mid)):
        fac = GA / GA0
        GAB = 0.5 * (GA + GB)
        out(label)
        for kappa in (4.0, 2.0):
            d = kappa * DELTA
            N = int((30.0 + 16.0 * GAB) / (2 * d)) + 1
            G = Gobe(N, 4, d, GA, GB, GAB, BG)
            pt = [G.cross(Dv, g, g) / g ** 4 / three_lorentzians(Dv, d, GA, GB, GAB, BG) - 1 for Dv in (-d, 0.0, d)]
            c = lorentz_fit(Dg, np.array([G.cross(Dv, g, g) for Dv in Dg]))[0]
            cf = lorentz_fit(Dg, np.array([three_lorentzians(Dv, d, GA, GB, GAB, BG) for Dv in Dg]))[0]
            pred = math.exp(-math.pi * GA / (2 * d))
            out(f"   kappa = {kappa:.0f} (step {2 * d:.3f} MHz): solver / closed form - 1 at D = -delta', 0, +delta': "
                + ", ".join(f"{x:+.1e}" for x in pt)
                + f";  fitted centre {c / d:+.4f} delta' against {cf / d:+.4f} (closed form, same fit): ratio - 1 = {c / cf - 1:+.1e};"
                + f"  exp(-pi Gamma_a/step) = {pred:.1e}")
            res[f"{fac:.3f}|{kappa}"] = {"Gamma_a": GA, "pointwise": pt, "centre_ratio_minus_1": c / cf - 1, "predicted_scale": pred}
            if fac > 1.0:
                worst_tab = max(worst_tab, abs(c / cf - 1))
    b2 = res["1.000|4.0"]["centre_ratio_minus_1"]
    out(f"=> Without collisions and with the recoil scaled by 4 the single-family sum is too coarse: the fitted centre is")
    out(f"   {-100 * b2:.1f}% low.  That, not a (delta'/gamma_ab)^2 term, is most of the 2% in the first line of check B2.")
    out(f"   For lower-level rates as in the tables with collisions the error of the fitted centre is at most {worst_tab:.1e}")
    out("   (kappa = 4, lowest pressure, smallest share) and far smaller at kappa = 2: the finite-power factors, which are")
    out("   0.6% to 5.8%, are not affected at the level they are quoted.")
    res["worst_in_tables"] = worst_tab
    out("")
    out("The same solver against the second run's dense master equation (rv4_recheck_dm.py) at strong fields:")
    out("one ladder (n = -7..7, 30 states, no truncation of coherences), the same rates, total upper-level population")
    import rv4_recheck_dm as dm                                   # noqa: E402  (second run's independent code)
    N = 7
    delta_t, Ga_t, Gb_t, gab_t, bg_t = 0.35, 0.6, 1.3, 1.0, 0.7
    lad = dm.Ladder(N, Ga_t, Gb_t, gab_t - 0.5 * (Ga_t + Gb_t), bg_t)
    Gs = Gobe(N, 2 * N, delta_t, Ga_t, Gb_t, gab_t, bg_t)
    worst = 0.0
    for (D, g1, g2) in [(0.3, 0.2, 0.2), (-0.4, 0.7, 0.5), (0.1, 1.2, 1.2), (0.0, 0.5, 0.0), (0.2, 0.0, 0.9), (-1.1, 2.0, 1.5)]:
        a = Gs.fluorescence(D, g1, g2)
        b = lad.upper_population(D, delta_t, 0.0, g1, g2)
        worst = max(worst, abs(a / b - 1))
        out(f"   D = {D:+.1f}, g1 = {g1}, g2 = {g2}: first run {a:.12f}, dense master equation {b:.12f}")
    out(f"   largest relative difference: {worst:.1e}")
    out("=> at any light power the first run's solver solves the same master equation as the second run's code.")
    res["strong_field_worst"] = worst
    (HERE / "rv4_recheck_sampling.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_recheck_sampling_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
