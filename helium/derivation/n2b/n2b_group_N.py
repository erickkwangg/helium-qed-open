#!/usr/bin/env python3
"""N2b, secondary (exploratory, D-007; estimates): RV1's group-N test (reviews/RV1/F_overall/FINDINGS.md 3.5,
thomson_group_N.py) redone with N1's complete function in place of RV1's model.

RV1 found that for 2^3S the two-photon-exchange group's remainder y_N(Z), minus 1.1 x its model, is flat in Z,
but for 2^3P_0 and 2^3P_2 it is not (0.90 -> 0.54 and 0.74 -> 0.54), and left the P states open: only the
centroid's alpha^7 log coefficient of the group was available, so J-dependent logs may be what is left.

Here: y_N(Z) from H1's split (helium/allorder-crosscheck/h1/h1_analysis.py, imported, convention "P-N", with
c71_N = E_exch's Z^5 log coefficient from H2 run 1, as RV1), minus lam * dG(Z alpha) from n2b_subtract.py
(N1's complete function at 1/Z^1, with exchange for 2^3S). Weighted fits (H1's linear per-point uncertainties;
chi^2 ranks forms only) of: constant; constant + x; constant + x + x^2; and the same with a free log b_L L.
Also the same test on the total (all three groups, R2's G_nlog with each state's own published log), which is
what R2 fits.

Run from the repository root:  python3 helium/derivation/n2b/n2b_group_N.py   (a few seconds)
Writes n2b_group_N_output.txt next to this file.
"""
import importlib.util
import pathlib

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


NS = load("n2b_subtract_for_groupN", HERE / "n2b_subtract.py")
H1 = load("h1_for_n2b", ROOT / "helium/allorder-crosscheck/h1/h1_analysis.py")
R2 = H1.R2
C71N = {"2^3S_1": -0.0708894205, "2^3P_0": -0.0787709954, "2^3P_2": -0.0787709954}   # as RV1 (H2 run 1, P-029(f))


def wls(A, y, u):
    Aw, yw = A / u[:, None], y / u
    c, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    return c, np.sqrt(np.diag(cov)), float(np.sum((Aw @ c - yw) ** 2))


def main():
    out = []
    w = out.append
    w("N2b secondary: RV1's group-N test with N1's complete function (exploratory, D-007; estimates)")
    w("=" * 100)
    mp.mp.dps = 30
    alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(R2.E_H_EV)
    for state in H1.STATES:
        key = NS.STATE_WEIGHT[state]
        pts, P = H1.params(state)
        rows, coefs, fs = H1.points(state, pts, P, alpha, eh, "P-N", 0)
        Zs = np.array([int(r["z"]) for r in rows])
        x = np.array([float(r["x"]) for r in rows])
        L = np.log(1 / x**2)
        dG = np.array([NS.dG(xi, key) for xi in x])
        for group in ("N", "TOT"):
            c = coefs[group]
            g7 = np.array([float(r["g7"][group]) for r in rows])
            u = np.array([float(r["U"][group] / r["x"]**2) for r in rows])
            c71 = C71N[state] if group == "N" else float(c["c71"])
            y = g7 - float(c["c72"]) * L**2 - c71 * L - float(c["c81"]) * x * L
            what = ("group N (two-photon exchange), c71_N = %+.5f (centroid's E_exch log, as RV1)" % c71 if group == "N"
                    else "total of the three groups (R2's G_nlog, own published log c71 = %+.5f)" % c71)
            w("\n=== %s, %s" % (state, what))
            w("   Z     x        y (u)               dG        y - dG     y - 1.1 dG")
            for i in range(len(x)):
                w("   %-4d %.5f  %+.4f (%.4f)   %+.4f   %+.4f    %+.4f" % (Zs[i], x[i], y[i], u[i], dG[i], y[i] - dG[i], y[i] - 1.1 * dG[i]))
            w("   change from Z = 10 to 40: y %+.4f, dG %+.4f, y - dG %+.4f" % (y[-1] - y[0], dG[-1] - dG[0], (y - dG)[-1] - (y - dG)[0]))
            for lam in (0.0, 1.0):
                yy = y - lam * dG
                for name, cols in (("const", [np.ones_like(x)]), ("const + x", [np.ones_like(x), x]),
                                   ("const + x + x^2", [np.ones_like(x), x, x**2]),
                                   ("const + L", [np.ones_like(x), L]), ("const + L + x", [np.ones_like(x), L, x])):
                    A = np.array(cols).T
                    cc, sg, chi2 = wls(A, yy, u)
                    extra = ""
                    if "L" in name:
                        extra = "   bL = %+.4f (%.4f)" % (cc[1], sg[1])
                    elif len(cc) > 1:
                        extra = "   b1 = %+.3f (%.3f)" % (cc[1], sg[1])
                    w("   lam = %.0f  %-16s b0 = %+.4f (%.4f)  chi2 %9.2f/%d%s" % (lam, name, cc[0], sg[0], chi2, len(x) - len(cc), extra))
            # lam free: y = b0 + lam dG (and + b1 x)
            for name, cols in (("b0 + lam dG", [np.ones_like(x), dG]), ("b0 + b1 x + lam dG", [np.ones_like(x), x, dG])):
                A = np.array(cols).T
                cc, sg, chi2 = wls(A, y, u)
                w("   free lam: %-20s b0 = %+.4f (%.4f), lam = %.3f (%.3f)  chi2 %9.2f/%d"
                  % (name, cc[0], sg[0], cc[-1], sg[-1], chi2, len(x) - len(cc)))
            if group == "N" and state == "2^3S_1":
                cc, sg, chi2 = wls(np.ones_like(x)[:, None], y - dG, u)
                w("   N2's alpha-expansion value T_N(2^3S) = 0.5424 (u 0.0013, claim P-047): data - dG, constant fit, gives"
                  " %+.4f; difference %+.4f" % (cc[0], cc[0] - 0.5424))
                dGd = np.array([NS.dG(xi, "S_direct") for xi in x])
                cc, sg, chi2 = wls(np.ones_like(x)[:, None], y - dGd, u)
                c2, s2, chi22 = wls(np.array([np.ones_like(x), x]).T, y - dGd, u)
                w("   the same with the direct term only (no electron exchange in psi(0, r2)): constant %+.4f (chi2 %.1f/11);"
                  " constant + x: %+.4f, b1 = %+.3f (%.3f), chi2 %.1f/10" % (cc[0], chi2, c2[0], c2[1], s2[1], chi22))
    w("\nReading (judgment). The total (R2's quantity) is what R2's rules test; the group-N split for 2^3P_J needs")
    w("the J-dependent alpha^7 log of the group, which is not published; with the centroid's value the J-dependent")
    w("part stays in y_N. See helium/derivation/n2b/NOTES.md.")
    (HERE / "n2b_group_N_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
