"""RV1 (run 4) reviewer's check, exploratory (D-004): the model against the two-photon-exchange
group alone.  A MODEL ESTIMATE compared with published numbers; nothing here is a result.

The model of thomson_model.py is a two-photon exchange between the electrons (the photon leaves
the core electron, is scattered by the outer electron and returns).  In the all-order data of
YPP22a it therefore belongs to the 'two-photon exchange' group (N), not to the screened
self-energy or vacuum polarization.  H1's reconstruction (helium/allorder-crosscheck/h1/
h1_analysis.py, imported read-only) gives the remainder of each group,
    y_N(Z) = (G_N - a51 L - a50 - x a60)/x^2 - c72 L^2 - c71_N L - c81 x L,    x = Z alpha, L = ln x^-2,
where c71_N is not published separately; as in halfpower_by_group.py the value used is E_exch's
Z^5 log coefficient from H2 run 1 (claim P-029 (f)).  The alpha-expansion's non-log coefficient
T_N of this group is not published either, so the test is about the Z-dependence:

   y_N(Z) = T_N + [ordinary higher-order terms: b1 x + ...] + lam * model_remainder(Z)

1. Table of y_N, the model remainder (2s for 2^3S, 2p for 2^3P), and y_N - lam * model.
2. Weighted fits of y_N - lam * model with a constant, constant + x, constant + x + x^2, for
   lam = 0, 1, 88/80; chi^2 and the constant.
   The same with a free single-log term bL * L (for 2^3P_J the J-dependent part of the log
   coefficient of this group is not known separately, so the fixed value is the centroid's).
3. The model's own alpha^7 coefficients at 1/Z^1 (no exchange, 80/88 of the logarithm):
   log coefficient -(8/(9 pi)) <1/rho'> and non-log (16/(9 pi)) <(ln rho' + ln(k0/2) + 3 C_f/(2 pi))/rho'>,
   next to the log coefficient used for the data and the constants found in 2.
Weights: H1's linear per-point uncertainties (published errors added linearly), so chi^2 values
are far below the number of points when a form describes the data; they rank forms only.
"""
import importlib.util
import pathlib
import sys

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


tr = load("thomson_remainder_rv1", HERE / "thomson_remainder.py")
tm = tr.tm
H1 = load("h1_for_rv1", ROOT / "helium/allorder-crosscheck/h1/h1_analysis.py")
R2 = H1.R2
C71N = {"2^3S_1": -0.0708894205, "2^3P_0": -0.0787709954, "2^3P_2": -0.0787709954}
ORB = {"2^3S_1": (2, 0), "2^3P_0": (2, 1), "2^3P_2": (2, 1)}


def wls(A, y, u):
    Aw, yw = A / u[:, None], y / u
    c, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    return c, np.sqrt(np.diag(cov)), float(np.sum((Aw @ c - yw) ** 2))


def main():
    out = []
    w = out.append
    w("RV1 reviewer's model against the two-photon-exchange group N (exploratory, D-004; estimates)")
    f = tr.make_f()
    W = tr.make_W()
    with mp.workdps(25):
        cf = float(tm.C_f())
    sgrid = np.exp(np.linspace(np.log(2e-5), np.log(60.0), 700))
    Tgrid = np.array([tr.T_exact(s, W, f, npanels=600) for s in sgrid])

    def Phi(s):
        return np.interp(np.log(s), np.log(sgrid), Tgrid) - tr.Phi7(s, cf)

    mp.mp.dps = 30
    alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(R2.E_H_EV)
    lnk = float(tm.LNK0_1S) - np.log(2.0)
    for state in H1.STATES:
        n, l = ORB[state]
        dens = tr.radial_density(n, l, 1.0)
        pts, P = H1.params(state)
        rows, coefs, fs = H1.points(state, pts, P, alpha, eh, "P-N", 0)
        Zs = np.array([int(r["z"]) for r in rows])
        x = np.array([float(r["x"]) for r in rows])
        L = np.log(1 / x**2)
        c = coefs["N"]
        g7 = np.array([float(r["g7"]["N"]) for r in rows])
        u = np.array([float(r["U"]["N"] / r["x"]**2) for r in rows])
        y = g7 - float(c["c72"]) * L**2 - C71N[state] * L - float(c["c81"]) * x * L
        model = np.array([4 / (3 * np.pi**2) * tr.radial_average(lambda r: Phi(xi * r) / r, dens) for xi in x])
        inv = tr.radial_average(lambda r: 1 / r, dens)
        lnr = tr.radial_average(lambda r: np.log(r) / r, dens)
        log7 = -(8 / (9 * np.pi)) * inv
        non7 = (16 / (9 * np.pi)) * (lnr + (lnk + 3 * cf / (2 * np.pi)) * inv)
        w("\n=== %s  (group N; model orbital %d%s; c72_N = %+.5f, c71_N used = %+.5f, c81_N = %+.5f)"
          % (state, n, "sp"[l], float(c["c72"]), C71N[state], float(c["c81"])))
        w("   Z     x        y_N (u)            model     y_N - model   y_N - 1.1 model")
        for i in range(len(x)):
            w("   %-4d %.5f  %+.4f (%.4f)   %+.4f    %+.4f       %+.4f"
              % (Zs[i], x[i], y[i], u[i], model[i], y[i] - model[i], y[i] - 1.1 * model[i]))
        w("   fits of y_N - lam * model:      constant b0 (formal sigma)   chi2/dof")
        for lam in (0.0, 1.0, 1.1):
            yy = y - lam * model
            for name, cols in (("const", [np.ones_like(x)]), ("const + x", [np.ones_like(x), x]),
                               ("const + x + x^2", [np.ones_like(x), x, x**2])):
                A = np.array(cols).T
                cc, sg, chi2 = wls(A, yy, u)
                extra = "" if len(cc) == 1 else "   b1 = %+.3f" % cc[1]
                w("   lam = %.1f  %-16s  b0 = %+.4f (%.4f)   %8.2f/%d%s"
                  % (lam, name, cc[0], sg[0], chi2, len(x) - len(cc), extra))
        w("   the same with the single-log coefficient of this group left free (a term bL * L added):")
        for lam in (0.0, 1.0, 1.1):
            yy = y - lam * model
            for name, cols in (("const + L", [np.ones_like(x), L]), ("const + L + x", [np.ones_like(x), L, x]),
                               ("const + L + x + x^2", [np.ones_like(x), L, x, x**2])):
                A = np.array(cols).T
                cc, sg, chi2 = wls(A, yy, u)
                w("   lam = %.1f  %-20s  b0 = %+.4f (%.4f)   %8.2f/%d   bL = %+.4f (%.4f)"
                  % (lam, name, cc[0], sg[0], chi2, len(x) - len(cc), cc[1], sg[1]))
        w("   model's own alpha^7 coefficients at 1/Z^1 (no exchange; 80/88 of the logarithm):")
        w("     log coefficient  %+.5f   (used for the data: %+.5f, E_exch's from H2 run 1)" % (log7, C71N[state]))
        w("     non-log constant %+.4f   (compare with b0 at lam = 1 above)" % non7)
    w("\nReading. If the model's remainder were the whole higher-order content of group N, then")
    w("y_N - model would be flat in Z and equal to the alpha-expansion's T_N.  A slope b1 x that")
    w("survives is an ordinary alpha^8 term.  The comparison of b0 with the model's own non-log")
    w("constant is indicative only: the true T_N contains exchange and the other operators of E_exch.")
    (HERE / "thomson_group_N_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
