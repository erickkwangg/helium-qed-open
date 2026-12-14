"""RV1 area C: extrapolation with the HYDROGENIC all-order remainder as a basis function.

Idea (reviewer's alternative analysis, exploratory): instead of guessing which analytic terms
(x^2, x^3, x^2 L^3, x^(1/2), ...) describe the non-polynomial part of the two-electron remainder
G_nlog(x), use the shape that an actual all-order one-loop calculation has: the one-electron
self-energy remainder with the same logarithm subtracted,

    h_s(x) = G_SE,s(x) - A71 x L - A60(s),        h_s(0) = 0 exactly (A60 known),

tabulated at every Z by Yerokhin & Shabaev (arXiv:1506.01885v1, Table tab:lamb, "SE(pnt)").
The fit  G_nlog(x) = b0 + b1 x [+ b2 x^2] + k h(x)  then has an intercept b0 that is the
extrapolated value if the non-polynomial part of the two-electron remainder is proportional
to the hydrogenic one.  That premise is an ASSUMPTION (the two-photon-exchange part need not
follow it); the controls below show what happens when the shape is only approximately right.

Everything is an estimate; u_data = propagated published point uncertainties (linear / quadrature).
Run: python -I rv1c_hydrogenic_shape.py rv1c_reconstruct.json /tmp/rv1-src-c/1506.01885/x/Hlike8.tex
"""
import json
import sys
from mpmath import mp, mpf, log, pi

sys.path.insert(0, ".")
import rv1c_fits as F
import rv1c_closure_hydrogen as H

mp.dps = 40
f = F.f
ST = F.STATES


def main():
    rec = json.load(open(sys.argv[1]))
    tab = H.read_table(sys.argv[2])
    xg = [Z * H.ALPHA for Z in H.ZGRID]

    def h_of(st):
        A41, A40, A50, A62, A61_, A71 = H.coeffs(st)
        out = []
        for Z, x in zip(H.ZGRID, xg):
            L = log(x ** -2)
            out.append((tab[Z][st] - A41 * L - A40 - A50 * x - x ** 2 * (A62 * L ** 2 + A61_ * L)) / x ** 2 - A71 * x * L - H.A60_REF[st])
        return out

    h = {s: h_of(s) for s in ["1s", "2s", "2p1/2", "2p3/2"]}
    val = {"2^3S_1": "2s", "2^3P_0": "2p1/2", "2^3P_2": "2p3/2"}
    d1 = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
    print("basis functions h_s(x) = G_SE,s - A71 x L - A60 at Z = 10, 20, 40:  1s: %s, %s, %s ;  2s: %s, %s, %s ;  2p1/2: %s, %s, %s" % (
        f(h["1s"][0], 4), f(h["1s"][5], 4), f(h["1s"][11], 4), f(h["2s"][0], 4), f(h["2s"][5], 4), f(h["2s"][11], 4),
        f(h["2p1/2"][0], 4), f(h["2p1/2"][5], 4), f(h["2p1/2"][11], 4)))

    def lsq(cols, ys, us):
        """cols: list of lists (basis values at the 12 points); returns coef, weights c for each coef, chi2"""
        from mpmath import matrix
        n, p = len(ys), len(cols)
        A = matrix(n, p)
        for i in range(n):
            for j in range(p):
                A[i, j] = cols[j][i] / us[i]
        b = matrix([ys[i] / us[i] for i in range(n)])
        M = (A.T * A) ** -1 * A.T
        c = M * b
        res = A * c - b
        return [c[j] for j in range(p)], [[M[j, i] / us[i] for i in range(n)] for j in range(p)], sum(res[i] ** 2 for i in range(n))

    one = [mpf(1)] * 12
    X = xg
    X2 = [x ** 2 for x in xg]
    X3 = [x ** 3 for x in xg]

    print("\nPART 1. Helium-like data with the hydrogenic shape as a basis function (range A, plan weights)")
    print("        D = b0 - T ; u_data linear / quadrature ; chi2 (dof) ; k = fitted coefficient of h ; k / (delta1/pi) = size relative")
    print("        to the 'hydrogenic approximation' (delta1/pi) [h_1s + h_val/8] (value 1 would mean exactly that approximation)")
    for st in ST:
        rows = rec["states"][st]["rows"]
        T = mpf(rec["states"][st]["T"])
        _, xs, ys, us, uq = F.sel(rows, 10, 40)
        toy = [a + b / 8 for a, b in zip(h["1s"], h[val[st]])]
        forms = [
            ("1 + h_1s", [one, h["1s"]], 1),
            ("1 + x + h_1s", [one, X, h["1s"]], 2),
            ("1 + x + x2 + h_1s", [one, X, X2, h["1s"]], 3),
            ("1 + x + x2 + x3 + h_1s", [one, X, X2, X3, h["1s"]], 4),
            ("1 + x + h_toy", [one, X, toy], 2),
            ("1 + x + x2 + h_toy", [one, X, X2, toy], 3),
            ("1 + x + h_val", [one, X, h[val[st]]], 2),
            ("1 + x + h_1s + h_val", [one, X, h["1s"], h[val[st]]], 2),
        ]
        print("   state %s   T = %s   (for comparison: F2 D = %s, F3 D = %s)" % (
            st, f(T, 7), f(F.fit(xs, ys, us, F.FORMS["F2"])["coef"][0] - T, 4), f(F.fit(xs, ys, us, F.FORMS["F3"])["coef"][0] - T, 4)))
        for lab, cols, ik in forms:
            c, w, chi2 = lsq(cols, ys, us)
            ul, uqd = F.lin_quad(w[0], us)
            kl, kq = F.lin_quad(w[ik], us)
            print("     %-24s D = %8s (u %s / %s)  chi2 = %s (dof %d)   k = %s (u %s / %s)   k/(delta1/pi) = %s" % (
                lab, f(c[0] - T, 4), f(ul, 3), f(uqd, 3), f(chi2, 3), 12 - len(cols), f(c[ik], 4), f(kl, 3), f(kq, 3), f(c[ik] / (d1[st] / pi), 3)))

    print("\nPART 2. Controls: the same forms on one-electron remainders whose limit (0 for h) is known and whose shape differs from h_1s")
    print("        (intercept error in the units of h; for the scale: h(Z=10) and F2's error are given)")
    us = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rec["states"]["2^3S_1"]["rows"]]
    for target in ["2s", "2p1/2", "2p3/2"]:
        ys = h[target]
        eF2 = F.fit(xg, ys, us, F.FORMS["F2"])["coef"][0]
        eF3 = F.fit(xg, ys, us, F.FORMS["F3"])["coef"][0]
        line = "   target h_%s (h(Z=10) = %s; F2 error %s, F3 error %s): " % (target, f(ys[0], 4), f(eF2, 4), f(eF3, 4))
        for lab, cols in (("1 + x + h_1s", [one, X, h["1s"]]), ("1 + x + x2 + h_1s", [one, X, X2, h["1s"]])):
            c, w, chi2 = lsq(cols, ys, us)
            line += "%s: error %s (k = %s) ; " % (lab, f(c[0], 4), f(c[-1], 4))
        print(line)
    print("   the same in the units of D for the valence part of the toy, (delta1/pi) h_val / 8:")
    for st in ST:
        ys = [d1[st] / pi * b / 8 for b in h[val[st]]]
        us_s = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rec["states"][st]["rows"]]
        line = "   %s valence part: " % st
        for lab, cols in (("F2", [one, X, X2]), ("1 + x + h_1s", [one, X, h["1s"]]), ("1 + x + x2 + h_1s", [one, X, X2, h["1s"]])):
            c, w, chi2 = lsq(cols, ys, us_s)
            line += "%s: error %s ; " % (lab, f(c[0], 3))
        print(line)

    print("\nPART 3. Does ONE pair (D0, k) explain the intercepts of all the other fit forms?  Model: G_nlog = T + D0 + k h_1s + polynomial.")
    print("        (D0, k) taken from the fit '1 + x + h_1s' above; prediction for form F = D0 + k * [intercept of F applied to h_1s]")
    print("        CAUTION (reviewer): this is NOT independent evidence for the hydrogenic shape.  For any form F that contains 1 and x,")
    print("        observed - predicted = (intercept of F applied to the residuals of the reference fit), which is small whenever the")
    print("        reference fit describes the points well.  The same table built on the '1 + sqrt(x) + x' fit (D0 near 0) would")
    print("        match equally well.  The table only shows that the form dependence of D is one feature of the curve, not many.")
    extra = dict(F.FORMS)
    F.BASIS["s"] = lambda x: x ** mpf("0.5")
    extra["1+s+x"] = ["1", "s", "x"]
    extra["1+s+x+x2"] = ["1", "s", "x", "x2"]
    extra["L+1+x"] = ["1", "x", "L"]
    extra["1+x+x2+1/x"] = ["1", "x", "x2", "1/x"]
    for st in ST:
        rows = rec["states"][st]["rows"]
        T = mpf(rec["states"][st]["T"])
        _, xs, ys, us_s, uq = F.sel(rows, 10, 40)
        c, w, chi2 = lsq([one, X, h["1s"]], ys, us_s)
        D0, k = c[0] - T, c[2]
        print("   %s: D0 = %s, k = %s" % (st, f(D0, 4), f(k, 4)))
        line_o = "      observed D : "
        line_p = "      predicted D: "
        line_u = "      u_data quad: "
        for fm in ["F1", "F2", "F3", "F4", "F5", "G1", "G2", "H3", "H2p", "H321", "K1", "1+s+x", "1+s+x+x2", "L+1+x", "1+x+x2+1/x"]:
            r = F.fit(xs, ys, us_s, extra[fm])
            i1 = r["names"].index("1")
            rh = F.fit(xs, h["1s"], us_s, extra[fm])
            pred = D0 + k * rh["coef"][rh["names"].index("1")]
            uqd = F.lin_quad(r["c"][i1], us_s)[1]
            line_o += "%s %s | " % (fm, f(r["coef"][i1] - T, 3))
            line_p += "%s %s | " % (fm, f(pred, 3))
            line_u += "%s %s | " % (fm, f(uqd, 2))
        print(line_o)
        print(line_p)
        print(line_u)


if __name__ == "__main__":
    main()
