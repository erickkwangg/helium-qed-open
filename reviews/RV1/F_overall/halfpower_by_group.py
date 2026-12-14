"""RV1 (reviewer's own check, exploratory, D-004).

Which all-order contribution carries the non-polynomial behaviour seen in
halfpower_fits.py?  Per-group remainders (SE = screened self-energy, VP =
screened vacuum polarization, N = two-photon exchange) are taken from H1's own
reconstruction (helium/allorder-crosscheck/h1/h1_analysis.py, function
`points`, imported read-only), i.e. g7 = (G - a51 L - a50 - x a60)/x^2 per
group with H1's split of the lower-order coefficients (convention P-N).

The single-log coefficient of the alpha^7 term is known only for the total and
for VP.  For the two-photon group this script uses, as a labelled assumption,
c71_N = E_exch's Z^5 log coefficient computed in H2 run 1 (claim P-029 (f):
-0.0708894205 for 2^3S; the 2^3P centroid value -0.0787709954 is used for both
2^3P_0 and 2^3P_2, which ignores the J-dependent part).  Fits are also shown
with the log coefficient left free.  Weighted least squares with H1's linear
per-point uncertainties; 'sig' is formal.  All numbers are estimates.
"""
import importlib.util, pathlib, sys
import numpy as np
import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location("h1_for_rv1", ROOT / "helium/allorder-crosscheck/h1/h1_analysis.py")
H1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(H1)
R2 = H1.R2
mp.mp.dps = 30
alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"]); eh = mp.mpf(R2.E_H_EV)

C71N = {"2^3S_1": -0.0708894205, "2^3P_0": -0.0787709954, "2^3P_2": -0.0787709954}

def cols(x, form):
    L = np.log(1 / x**2)
    m = {"1": np.ones_like(x), "h": np.sqrt(x), "x": x, "x2": x**2, "x3": x**3, "L": L, "xL": x * L}
    return np.array([m[t] for t in form]).T

def wls(x, y, u, form):
    A = cols(x, form); W = 1 / u
    Aw, yw = A * W[:, None], y * W
    c, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    return c, np.sqrt(np.diag(cov)), float(np.sum((Aw @ c - yw) ** 2)), len(x) - len(form)

FORMS = {"F1": ["1", "x"], "F2": ["1", "x", "x2"], "F3": ["1", "x", "x2", "x3"],
         "H1": ["1", "h", "x"], "H2": ["1", "h", "x", "x2"]}
FORMS_FREE_L = {"F1+L": ["1", "L", "x"], "F2+L": ["1", "L", "x", "x2"], "H1+L": ["1", "L", "h", "x"]}

for state in H1.STATES:
    pts, P = H1.params(state)
    rows, coefs, fs = H1.points(state, pts, P, alpha, eh, "P-N", 0)
    x = np.array([float(r["x"]) for r in rows]); L = np.log(1 / x**2)
    print(f"\n=== {state}  (c71 total = {float(coefs['TOT']['c71']):+.5f}, VP part {float(coefs['VP']['c71']):+.5f},"
          f" assumed c71_N = {C71N[state]:+.5f})")
    for g in ("N", "SE", "VP", "TOT"):
        g7 = np.array([float(r["g7"][g]) for r in rows])
        u = np.array([float(r["U"][g] / r["x"]**2) for r in rows])
        c = coefs[g]
        if g == "N":
            c71 = C71N[state]
        elif g == "SE":
            c71 = float(coefs["TOT"]["c71"]) - float(coefs["VP"]["c71"]) - C71N[state]
        else:
            c71 = float(c["c71"])
        y = g7 - float(c["c72"]) * L**2 - c71 * L - float(c["c81"]) * x * L
        print(f"  group {g}: remainder after known/assumed logs, Z=10: {y[0]:+.4f} (u {u[0]:.4f}), Z=40: {y[-1]:+.4f} (u {u[-1]:.5f})")
        for name, form in FORMS.items():
            cf, sg, chi2, dof = wls(x, y, u, form)
            extra = "  ".join(f"{t}:{a:+.3f}+-{b:.3f}" for t, a, b in zip(form[1:], cf[1:], sg[1:]))
            print(f"     {name:5s} b0 = {cf[0]:+8.4f} +- {sg[0]:.4f}  chi2 {chi2:7.2f}/{dof}   {extra}")
        if g in ("N", "SE"):
            y2 = g7 - float(c["c72"]) * L**2 - float(c["c81"]) * x * L
            for name, form in FORMS_FREE_L.items():
                cf, sg, chi2, dof = wls(x, y2, u, form)
                extra = "  ".join(f"{t}:{a:+.3f}+-{b:.3f}" for t, a, b in zip(form[1:], cf[1:], sg[1:]))
                print(f"     {name:5s} b0 = {cf[0]:+8.4f} +- {sg[0]:.4f}  chi2 {chi2:7.2f}/{dof}   {extra}   (log free)")
