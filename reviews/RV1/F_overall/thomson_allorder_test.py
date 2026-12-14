"""RV1 reviewer's model estimate, part 3 (exploratory, D-004): a test that could fail.

If the remainder of the 'Thomson' three-body mechanism (thomson_remainder.py) is real, then the
published all-order data for helium-like ions (YPP22a, Z = 10..40), after the same known terms
are removed as in R2 AND the model's remainder DeltaG(Z alpha) is subtracted, should extrapolate
to the alpha-expansion's coefficient T with ordinary low-degree polynomials: the intercept
D = b0 - T should move toward zero and depend less on the degree.  If the model were irrelevant
or had the wrong sign, D would not improve.

Inputs: the reviewer's reconstruction of G_nlog(Z) and T (reviews/RV1/C_allorder/
rv1c_reconstruct.json, which reproduces R2's numbers); the model's DeltaG(x) recomputed here
(1/Z limit: core 1s and outer 2s or 2p, both hydrogenic with charge Z; no exchange; only the
80/45 'Thomson' share of the logarithm).  The scale factor lam multiplies the model: lam = 1 is
the model as computed; lam = 1.1 mimics the missing 8/45 share (a guess, labelled as such).
The weights are 1/u_lin^2 with the published point uncertainties added linearly, as in R2.

Everything is an estimate.  The fit uncertainties quoted are the propagated point
uncertainties only (1 sigma of weighted least squares); they do not include the model's own
uncertainty.
"""
import importlib.util
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("thomson_remainder", HERE / "thomson_remainder.py")
tr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tr)
tm = tr.tm


def wls(x, y, u, cols):
    A = np.array([[c(xi) for c in cols] for xi in x])
    w = 1 / u**2
    N = A.T @ (A * w[:, None])
    cov = np.linalg.inv(N)
    beta = cov @ (A.T @ (w * y))
    chi2 = float(np.sum(w * (y - A @ beta)**2))
    return beta, np.sqrt(np.diag(cov)), chi2


def main():
    out = []
    w = out.append
    w("RV1 reviewer's model, part 3: the all-order data with the model's remainder subtracted (exploratory, D-004)\n")
    rec = json.loads((HERE.parent / "C_allorder" / "rv1c_reconstruct.json").read_text())
    f = tr.make_f(); W = tr.make_W()
    import mpmath as mp
    with mp.workdps(25):
        cf = float(tm.C_f())
    sgrid = np.exp(np.linspace(np.log(2e-5), np.log(60.0), 700))
    Tgrid = np.array([tr.T_exact(s, W, f, npanels=600) for s in sgrid])

    def PhiFun(s):
        return np.interp(np.log(s), np.log(sgrid), Tgrid) - tr.Phi7(s, cf)

    dens = {"2s": tr.radial_density(2, 0, 1.0), "2p": tr.radial_density(2, 1, 1.0)}

    def dG(x, orb):
        return 4 / (3 * np.pi**2) * tr.radial_average(lambda r: PhiFun(x * r) / r, dens[orb])

    forms = {
        "F1 (1, x)": [lambda x: 1.0, lambda x: x],
        "F2 (1, x, x^2)": [lambda x: 1.0, lambda x: x, lambda x: x**2],
        "F3 (.., x^3)": [lambda x: 1.0, lambda x: x, lambda x: x**2, lambda x: x**3],
        "F4 (.., x^4)": [lambda x: 1.0, lambda x: x, lambda x: x**2, lambda x: x**3, lambda x: x**4],
    }
    summary = {}
    for name, orb in (("2^3S_1", "2s"), ("2^3P_0", "2p"), ("2^3P_2", "2p")):
        st = rec["states"][name]
        T = float(st["T"])
        x = np.array([float(r["x"]) for r in st["rows"]])
        g = np.array([float(r["G_nlog"]) for r in st["rows"]])
        u = np.array([float(r["u_lin"]) for r in st["rows"]])
        model = np.array([dG(xi, orb) for xi in x])
        w("=== %s (T = %.6f; model orbital %s; 12 points Z = 10..40)" % (name, T, orb))
        w("   form              lam   D = b0 - T   sigma    chi2/dof     b1")
        for lam in (0.0, 1.0, 1.1, 1.25):
            y = g - T - lam * model
            for label, cols in forms.items():
                beta, sig, chi2 = wls(x, y, u, cols)
                w("   %-16s %5.2f  %9.4f  %7.4f  %7.2f/%-2d  %8.3f" % (label, lam, beta[0], sig[0], chi2, len(x) - len(cols), beta[1]))
                summary[(name, lam, label)] = beta[0]
        # one-parameter scan: which lam makes the linear and the quadratic intercepts both vanish?
        lams = np.linspace(0, 2.5, 251)
        best = {}
        for label in ("F1 (1, x)", "F2 (1, x, x^2)", "F3 (.., x^3)"):
            Ds = np.array([wls(x, g - T - L * model, u, forms[label])[0][0] for L in lams])
            i = int(np.argmin(abs(Ds)))
            best[label] = lams[i]
        w("   lam at which D = 0:  linear %.2f, quadratic %.2f, cubic %.2f" % (best["F1 (1, x)"], best["F2 (1, x, x^2)"], best["F3 (.., x^3)"]))
        # fit lam itself together with a polynomial, intercept fixed at T
        for label, deg in (("lam free, D fixed 0, + x", 1), ("lam free, D fixed 0, + x + x^2", 2)):
            cols = [None] * (deg + 1)
            A = np.column_stack([model] + [x**k for k in range(1, deg + 1)])
            wts = 1 / u**2
            N = A.T @ (A * wts[:, None]); cov = np.linalg.inv(N)
            beta = cov @ (A.T @ (wts * (g - T)))
            chi2 = float(np.sum(wts * (g - T - A @ beta)**2))
            w("   %-32s lam = %.3f +- %.3f   chi2/dof = %.2f/%d" % (label, beta[0], np.sqrt(cov[0, 0]), chi2, len(x) - deg - 1))
        w("")
    w("Reading: lam = 0 is R2's situation (the intercept depends on the degree: -0.35, -0.25, -0.20, -0.12 for 2^3S).")
    w("With the model subtracted (lam about 1), the question is whether D is closer to zero and steadier across degrees.")
    (HERE / "thomson_allorder_test_output.txt").write_text("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
