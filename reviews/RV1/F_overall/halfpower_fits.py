"""RV1 (reviewer's own check, exploratory, D-004).

Question: R2/H1 extrapolate the higher-order remainder G_nlog(Z) of the 1/Z^1
two-electron QED (all-order data, Z = 10..40) to Z -> 0 with polynomials in
x = Z*alpha.  What happens to the intercept b0 (and so to D = b0 - T) if the
remainder is allowed a non-analytic x^(1/2) term?

Input: the reconstructed points (Z, x, G_nlog, u) and targets T stored by R2 in
helium/allorder-crosscheck/analysis/r2_results.json (the lead's reconstruction,
re-derived blind by R2c; RV1 area C re-checks it independently).  This script
only refits those points.  Weighted least squares, weights 1/u^2 (u = R2's
per-point linear error sum).  'sig' is the formal 1-sigma of b0 from the weights
(it treats u as independent standard errors, which they are not: see REPORT).
All numbers are estimates.
"""
import json, sys, itertools
import numpy as np

path = sys.argv[1] if len(sys.argv) > 1 else "../../../helium/allorder-crosscheck/analysis/r2_results.json"
R = json.load(open(path))

def design(x, form):
    cols = []
    for t in form:
        if t == "1":      cols.append(np.ones_like(x))
        elif t == "h":    cols.append(np.sqrt(x))
        elif t == "x":    cols.append(x)
        elif t == "x2":   cols.append(x**2)
        elif t == "x3":   cols.append(x**3)
        elif t == "x4":   cols.append(x**4)
        elif t == "xL":   cols.append(x*np.log(x))
        elif t == "xL2":  cols.append(x*np.log(x)**2)
        elif t == "x32":  cols.append(x**1.5)
        else: raise ValueError(t)
    return np.array(cols).T

FORMS = {
    "F1  1,x":            ["1", "x"],
    "F2  1,x,x2":         ["1", "x", "x2"],
    "F3  1,x,x2,x3":      ["1", "x", "x2", "x3"],
    "F4  1,..,x4":        ["1", "x", "x2", "x3", "x4"],
    "H1  1,h,x":          ["1", "h", "x"],
    "H2  1,h,x,x2":       ["1", "h", "x", "x2"],
    "H3  1,h,x,x32":      ["1", "h", "x", "x32"],
    "L1  1,x,xL":         ["1", "x", "xL"],
    "L2  1,x,xL,xL2":     ["1", "x", "xL", "xL2"],
    "L3  1,x,xL,x2":      ["1", "x", "xL", "x2"],
    "HL  1,h,x,xL":       ["1", "h", "x", "xL"],
}

def wls(x, y, u, form):
    A = design(x, form)
    W = 1.0 / u
    Aw, yw = A * W[:, None], y * W
    coef, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    chi2 = float(np.sum((Aw @ coef - yw) ** 2))
    return coef, np.sqrt(np.diag(cov)), chi2, len(x) - len(form)

out = {}
for st, S in R["states"].items():
    T = float(S["T"])
    pts = S["points"]
    Zs = np.array([p["Z"] for p in pts], float)
    x = np.array([float(p["x"]) for p in pts])
    y = np.array([float(p["G_nlog"]) for p in pts])
    u = np.array([float(p["u"]) for p in pts])
    print(f"\n=== {st}: T = {T:.6f}; {len(pts)} points, Z = {int(Zs[0])}..{int(Zs[-1])};"
          f" D* (gap-sized) = {float(S['D_star']):+.4f}")
    print("  Z      x       G_nlog - T      u")
    for zz, xx, yy, uu in zip(Zs, x, y, u):
        print(f"  {int(zz):2d}  {xx:.5f}  {yy - T:+.5f}  {uu:.5f}")
    print(f"  {'form':18s} {'D=b0-T':>9s} {'sig':>7s} {'chi2':>8s} {'dof':>3s}   extra coefficients (value +- sig)")
    for name, form in FORMS.items():
        c, s, chi2, dof = wls(x, y, u, form)
        extra = "  ".join(f"{t}:{cv:+.3f}+-{sv:.3f}" for t, cv, sv in zip(form[1:], c[1:], s[1:]))
        print(f"  {name:18s} {c[0] - T:+9.4f} {s[0]:7.4f} {chi2:8.2f} {dof:3d}   {extra}")
        out[(st, name)] = (c[0] - T, s[0], chi2, dof)

# Polynomial-extrapolation bias for a pure sqrt(x) function on the same grid and weights
print("\n=== Bias of polynomial extrapolation when the true function is h*sqrt(x) (intercept 0)")
for st, S in R["states"].items():
    pts = S["points"]
    x = np.array([float(p["x"]) for p in pts]); u = np.array([float(p["u"]) for p in pts])
    row = []
    for name in ("F1  1,x", "F2  1,x,x2", "F3  1,x,x2,x3", "F4  1,..,x4"):
        c, s, chi2, dof = wls(x, np.sqrt(x), u, FORMS[name])
        row.append(c[0])
    d = [out[(st, n)][0] for n in ("F1  1,x", "F2  1,x,x2", "F3  1,x,x2,x3", "F4  1,..,x4")]
    print(f"  {st}: fitted b0 per unit h, degree 1..4: " + ", ".join(f"{v:+.4f}" for v in row))
    print(f"        observed D, degree 1..4:           " + ", ".join(f"{v:+.4f}" for v in d))
    print(f"        ratio observed/bias (= implied h): " + ", ".join(f"{a / b:+.2f}" for a, b in zip(d, row)))
