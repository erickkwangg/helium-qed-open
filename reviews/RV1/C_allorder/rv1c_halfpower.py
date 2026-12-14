"""RV1 area C: fit forms with a half-integer power of x = Z alpha (coordinator request).

Hypothesis under test (a reviewer hypothesis, NOT a result): the 1/Z^1 higher-order
remainder G_nlog(x) might contain a non-analytic term ~ x^(1/2); a polynomial
extrapolation to x = 0 would then be biased.

For each state, on the same reconstructed points and weights as the polynomial fits
(rv1c_reconstruct.json; u_i = linear sum of the three table uncertainties):
  (a) b0 + bh x^(1/2) + b1 x
  (b) b0 + bh x^(1/2) + b1 x + b2 x^2
  (c) b0 + bh x^(1/2) + b1 x + bL x ln x
  (d) plain polynomials F1..F4
plus a few forms with the same number of parameters for comparison, the same fits
with bh common to the three states, intercept-fixed fits (b0 = T and b0 = T + D*),
and a CONTROL: the same forms applied to the hydrogenic one-loop self-energy
remainder, which is known to contain NO x^(1/2) term and whose limit is known.

Everything is an estimate (weighted least squares on published values); u_data is the
linear (and quadrature) propagation of the published point uncertainties; chi2 uses the
linear-sum u_i and is descriptive only (the u_i overestimate the point scatter ~10x).
Exploratory (DEVIATIONS.md D-004).

Run: python -I rv1c_halfpower.py rv1c_reconstruct.json /tmp/rv1-src-c/1506.01885/x/Hlike8.tex
"""
import json
import sys
from mpmath import mp, mpf, log, sqrt, matrix, pi

sys.path.insert(0, ".")
import rv1c_fits as F
import rv1c_closure_hydrogen as H

mp.dps = 40
f = F.f
ST = F.STATES
F.BASIS["s"] = lambda x: sqrt(x)
F.BASIS["x32"] = lambda x: x ** mpf("1.5")
F.BASIS["xlnx"] = lambda x: x * log(x)
F.BASIS["x52"] = lambda x: x ** mpf("2.5")

ASKED = [
    ("(d) F1", ["1", "x"]),
    ("(d) F2", ["1", "x", "x2"]),
    ("(d) F3", ["1", "x", "x2", "x3"]),
    ("(d) F4", ["1", "x", "x2", "x3", "x4"]),
    ("(a) 1+s+x", ["1", "s", "x"]),
    ("(b) 1+s+x+x2", ["1", "s", "x", "x2"]),
    ("(c) 1+s+x+xlnx", ["1", "s", "x", "xlnx"]),
]
EXTRA = [
    ("1+s", ["1", "s"]),
    ("1+s+x+x2+x3", ["1", "s", "x", "x2", "x3"]),
    ("1+x+x32", ["1", "x", "x32"]),
    ("1+x+x32+x2", ["1", "x", "x32", "x2"]),
    ("1+x+xlnx", ["1", "x", "xlnx"]),
    ("1+x+x2L3", ["1", "x", "x2L3"]),
    ("1+x+x2+x2L3", ["1", "x", "x2", "x2L3"]),
    ("1+x+x2+1/x", ["1", "x", "x2", "1/x"]),
    ("1+x+L", ["1", "x", "L"]),
]


def one(xs, ys, us, names, fixed=None):
    r = F.fit(xs, ys, us, names, fixed=fixed)
    out = {"chi2": r["chi2"], "dof": r["dof"]}
    for j, nm in enumerate(r["names"]):
        ul, uq = F.lin_quad(r["c"][j], us)
        out[nm] = (r["coef"][j], ul, uq)
    return out


def lsq(A, y, u):
    """generic weighted LSQ; A: list of rows; returns coef list, list of (lin, quad) uncertainties, chi2"""
    n, p = len(A), len(A[0])
    Aw = matrix(n, p)
    for i in range(n):
        for j in range(p):
            Aw[i, j] = A[i][j] / u[i]
    b = matrix([y[i] / u[i] for i in range(n)])
    M = (Aw.T * Aw) ** -1 * Aw.T
    c = M * b
    res = Aw * c - b
    chi2 = sum(res[i] ** 2 for i in range(n))
    unc = []
    for j in range(p):
        w = [M[j, i] / u[i] for i in range(n)]
        unc.append(F.lin_quad(w, u))
    return [c[j] for j in range(p)], unc, chi2


def main():
    data = json.load(open(sys.argv[1]))
    rows = {s: data["states"][s]["rows"] for s in ST}
    T = {s: mpf(data["states"][s]["T"]) for s in ST}

    print("PART 1. Separate fits per state.  D = b0 - T; u = data uncertainty (linear / quadrature); chi2 (dof); bh (u lin / quad)")
    for rg, (z0, z1) in (("A: Z = 10..40, 12 points", (10, 40)), ("B: Z = 10..30, 9 points", (10, 30)), ("C: Z = 10..20, 6 points", (10, 20))):
        print("\n  range %s" % rg)
        for s in ST:
            _, xs, ys, us, uq = F.sel(rows[s], z0, z1)
            print("   state %s   T = %s" % (s, f(T[s], 7)))
            for lab, names in ASKED + ([("-- extras (same parameter counts, for comparison) --", None)] + EXTRA if z0 == 10 and z1 == 40 else []):
                if names is None:
                    print("     %s" % lab)
                    continue
                if len(xs) - len(names) < 1:
                    continue
                r = one(xs, ys, us, names)
                line = "     %-16s D = %8s (u %s / %s)  chi2 = %s (dof %d)" % (
                    lab, f(r["1"][0] - T[s], 4), f(r["1"][1], 3), f(r["1"][2], 3), f(r["chi2"], 3), r["dof"])
                if "s" in r:
                    line += "   bh = %s (u %s / %s)" % (f(r["s"][0], 4), f(r["s"][1], 3), f(r["s"][2], 3))
                if "xlnx" in r:
                    line += "   bL = %s (u %s / %s)" % (f(r["xlnx"][0], 4), f(r["xlnx"][1], 3), f(r["xlnx"][2], 3))
                if "x32" in r:
                    line += "   b(3/2) = %s (u %s / %s)" % (f(r["x32"][0], 4), f(r["x32"][1], 3), f(r["x32"][2], 3))
                print(line)

    print("\nPART 2. Joint fits of the three states with ONE common bh (range A; 36 points)")
    for lab, per_state in (("(a) b0_s + bh s + b1_s x", ["1", "x"]), ("(b) b0_s + bh s + b1_s x + b2_s x2", ["1", "x", "x2"]),
                           ("(c) b0_s + bh s + b1_s x + bL_s xlnx", ["1", "x", "xlnx"]),
                           ("(c') b0_s + bh s + b1_s x + bL xlnx, bL common too", ["1", "x"])):
        A, y, u = [], [], []
        k = len(per_state)
        common = ["s"] + (["xlnx"] if lab.startswith("(c')") else [])
        for si, s in enumerate(ST):
            _, xs, ys, us, _ = F.sel(rows[s], 10, 40)
            for xi, yi, ui in zip(xs, ys, us):
                row = [mpf(0)] * (3 * k + len(common))
                for j, nm in enumerate(per_state):
                    row[si * k + j] = F.BASIS[nm](xi)
                for j, nm in enumerate(common):
                    row[3 * k + j] = F.BASIS[nm](xi)
                A.append(row)
                y.append(yi)
                u.append(ui)
        c, unc, chi2 = lsq(A, y, u)
        # sum of the separate chi2 for the corresponding separate form
        sep_names = per_state[:1] + ["s"] + per_state[1:] + (["xlnx"] if lab.startswith("(c')") else [])
        sep = sum(one(*F.sel(rows[s], 10, 40)[1:4], sep_names)["chi2"] for s in ST)
        print("   %s" % lab)
        print("      D = %s ; u_data(lin) = %s ; u_data(quad) = %s" % (
            ", ".join(f(c[si * k] - T[s], 4) for si, s in enumerate(ST)),
            ", ".join(f(unc[si * k][0], 3) for si in range(3)), ", ".join(f(unc[si * k][1], 3) for si in range(3))))
        print("      common bh = %s (u %s / %s)%s ; chi2 = %s (dof %d) ; sum of separate-fit chi2 = %s (dof %d)" % (
            f(c[3 * k], 4), f(unc[3 * k][0], 3), f(unc[3 * k][1], 3),
            (" ; common bL = %s (u %s / %s)" % (f(c[3 * k + 1], 4), f(unc[3 * k + 1][0], 3), f(unc[3 * k + 1][1], 3))) if len(common) == 2 else "",
            f(chi2, 3), 36 - len(c), f(sep, 3), 36 - 3 * len(sep_names)))

    print("\nPART 3. Can the data discriminate?  (range A)")
    print("  3a. chi2 of forms with the same number of parameters (smaller = closer interpolation; all are far below dof,")
    print("      because the quoted u_i are about 10 times the point-to-point scatter)")
    for npar, group in ((3, [("F2", ["1", "x", "x2"]), ("1+s+x", ["1", "s", "x"]), ("1+x+x32", ["1", "x", "x32"]), ("1+x+xlnx", ["1", "x", "xlnx"]),
                             ("1+x+x2L3", ["1", "x", "x2L3"]), ("1+x+x2L2", ["1", "x", "x2L2"]), ("1+x+L", ["1", "x", "L"]), ("1+x+1/x", ["1", "x", "1/x"])]),
                        (4, [("F3", ["1", "x", "x2", "x3"]), ("1+s+x+x2", ["1", "s", "x", "x2"]), ("1+s+x+xlnx", ["1", "s", "x", "xlnx"]),
                             ("1+x+x32+x2", ["1", "x", "x32", "x2"]), ("1+x+x2+x2L3", ["1", "x", "x2", "x2L3"]), ("1+x+x2+L", ["1", "x", "x2", "L"]),
                             ("1+x+x2+1/x", ["1", "x", "x2", "1/x"]), ("1+x+x2L3+x2L2", ["1", "x", "x2L3", "x2L2"])]),
                        (5, [("F4", ["1", "x", "x2", "x3", "x4"]), ("1+s+x+x2+x3", ["1", "s", "x", "x2", "x3"]), ("1+s+x+x2+xlnx", ["1", "s", "x", "x2", "xlnx"]),
                             ("1+x+x2L3+x2L2+x2L", ["1", "x", "x2L3", "x2L2", "x2L"]), ("1+x+x2+x3+1/x", ["1", "x", "x2", "x3", "1/x"])])):
        print("      %d parameters:" % npar)
        for lab, names in group:
            line = "        %-20s" % lab
            for s in ST:
                _, xs, ys, us, _ = F.sel(rows[s], 10, 40)
                r = one(xs, ys, us, names)
                line += " | %s: chi2 %-8s D %-8s" % (s, f(r["chi2"], 3), f(r["1"][0] - T[s], 3))
            print(line)

    print("\n  3b. Exact response of the polynomial intercepts to a pure x^(1/2) term (b0 is linear in the data):")
    print("      bias of b0 per unit bh, and the bh that alone would produce the observed A-F2 deviation D")
    for s in ST:
        _, xs, ys, us, _ = F.sel(rows[s], 10, 40)
        line = "      %s: " % s
        for fm in ["F1", "F2", "F3", "F4"]:
            r = F.fit(xs, ys, us, F.FORMS[fm])
            bias = sum(ci * sqrt(xi) for ci, xi in zip(r["c"][0], xs))
            line += "%s bias/bh = %s (D = %s -> bh = %s)  " % (fm, f(bias, 4), f(r["coef"][0] - T[s], 3), f((r["coef"][0] - T[s]) / bias, 3))
        print(line)
    print("      If a single bh x^(1/2) term (plus a polynomial the form can absorb) were the whole story, the bh implied by")
    print("      F1, F2, F3, F4 would be the same number.  They are not (see above), unless they agree within the data errors.")

    print("\n  3c. Intercept fixed at the alpha-expansion value (b0 = T), at T + D* and at T + 2 D*: chi2 and bh")
    for lab, names in (("1+s+x", ["1", "s", "x"]), ("1+s+x+x2", ["1", "s", "x", "x2"]), ("1+s+x+xlnx", ["1", "s", "x", "xlnx"]),
                       ("F2", ["1", "x", "x2"]), ("F3", ["1", "x", "x2", "x3"]), ("F4", ["1", "x", "x2", "x3", "x4"])):
        for s in ST:
            _, xs, ys, us, _ = F.sel(rows[s], 10, 40)
            line = "      %-12s %s: " % (lab, s)
            for hl, val in (("free", None), ("b0=T", T[s]), ("b0=T+D*", T[s] + F.DSTAR[s]), ("b0=T+2D*", T[s] + 2 * F.DSTAR[s])):
                r = one(xs, ys, us, names, fixed={"1": val} if val is not None else None)
                line += "%s chi2 %s (dof %d)%s; " % (hl, f(r["chi2"], 3), r["dof"], (" bh %s" % f(r["s"][0], 3)) if "s" in r else "")
            print(line)

    print("\nPART 4. CONTROL on a function with NO x^(1/2) term and a known limit: hydrogenic one-loop self-energy remainder")
    print("        g(x) = G_SE(x) - A71 x L (arXiv:1506.01885v1, Table tab:lamb, SE(pnt)); same Z grid; weights of the 2^3S fit")
    tab = H.read_table(sys.argv[2])
    xs = [Z * H.ALPHA for Z in H.ZGRID]
    us = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rows["2^3S_1"]]

    def g_of(st):
        A41, A40, A50, A62, A61_, A71 = H.coeffs(st)
        out = []
        for Z, x in zip(H.ZGRID, xs):
            L = log(x ** -2)
            G = (tab[Z][st] - A41 * L - A40 - A50 * x - x ** 2 * (A62 * L ** 2 + A61_ * L)) / x ** 2
            out.append(G - A71 * x * L)
        return out

    forms = [("F1", ["1", "x"]), ("F2", ["1", "x", "x2"]), ("F3", ["1", "x", "x2", "x3"]), ("F4", ["1", "x", "x2", "x3", "x4"]),
             ("1+s+x", ["1", "s", "x"]), ("1+s+x+x2", ["1", "s", "x", "x2"]), ("1+s+x+xlnx", ["1", "s", "x", "xlnx"])]
    for st in ["1s", "2s", "2p1/2"]:
        ys = g_of(st)
        A60 = H.A60_REF[st]
        span = ys[-1] - ys[0]
        print("   %s: known limit A60 = %s ; g(Z=10) - A60 = %s ; g(Z=40) - g(Z=10) = %s" % (st, f(A60, 8), f(ys[0] - A60, 4), f(span, 4)))
        for lab, names in forms:
            r = one(xs, ys, us, names)
            line = "      %-12s intercept - A60 = %8s   chi2 = %s (dof %d)" % (lab, f(r["1"][0] - A60, 4), f(r["chi2"], 3), r["dof"])
            if "s" in r:
                line += "   fitted bh = %s  (true value 0); bh / [g(40) - g(10)] = %s" % (f(r["s"][0], 4), f(r["s"][0] / span, 3))
            print(line)
    print("   for comparison, the same ratio bh / [G_nlog(40) - G_nlog(10)] in the helium-like data:")
    for s in ST:
        _, xs_, ys_, us_, _ = F.sel(rows[s], 10, 40)
        span = ys_[-1] - ys_[0]
        line = "      %s (span %s): " % (s, f(span, 4))
        for lab, names in forms[4:]:
            r = one(xs_, ys_, us_, names)
            line += "%s: bh/span = %s ; " % (lab, f(r["s"][0] / span, 3))
        print(line)
    # toy two-electron control in the units of D
    print("   toy two-electron functions (delta1/pi)[g_1s + g_val/8] (units of D): error of the intercept and fitted bh (true 0)")
    d1 = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
    val = {"2^3S_1": "2s", "2^3P_0": "2p1/2", "2^3P_2": "2p3/2"}
    for s in ST:
        us_s = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rows[s]]
        ys = [d1[s] / pi * (a + b / 8) for a, b in zip(g_of("1s"), g_of(val[s]))]
        exact = d1[s] / pi * (H.A60_REF["1s"] + H.A60_REF[val[s]] / 8)
        line = "      %s: " % s
        for lab, names in forms:
            r = one(xs, ys, us_s, names)
            line += "%s: %s%s ; " % (lab, f(r["1"][0] - exact, 3), (" [bh %s]" % f(r["s"][0], 3)) if "s" in r else "")
        print(line)


if __name__ == "__main__":
    main()
