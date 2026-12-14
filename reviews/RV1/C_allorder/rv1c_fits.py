"""RV1 area C: the reviewer's own extrapolation study of G_nlog^(7+)(Z -> 0).

Input: rv1c_reconstruct.json (written by rv1c_reconstruct.py from the LaTeX tables).
Everything is an estimate (weighted least squares on published numerical values);
exploratory (DEVIATIONS.md D-004).

Sections of the output
 1. the plan's variants re-fitted with independent code (D, u_data, u_model, U)
 2. the degree sequence F1..F6 and its (non-)convergence
 3. sensitivity of the primary intercept to terms the fit forms do not contain
    (x^2 L^3, x^2 L^2, x^2 L, x L, 1/x, 1/x^2, 1/x^3): exact linear response
 4. forms that contain the expected non-analytic terms
 5. range dependence and leave-one-out
 6. hypothesis fits: intercept fixed at T (alpha expansion right) or at T + D* (gap in the 1/Z coefficient)
 7. free logarithm coefficients

Run:  python -I rv1c_fits.py rv1c_reconstruct.json
"""
import json
import sys
from mpmath import mp, mpf, log, matrix, lu_solve, sqrt, nstr

mp.dps = 40
ALPHA = 1 / mpf("137.035999084")
STATES = ["2^3S_1", "2^3P_0", "2^3P_2"]
RANGES = {"A": (10, 40), "B": (10, 30), "C": (10, 20)}
# gap-sized deviation D* (A3 section 6.3; arithmetic on published numbers) and the value with the 2025 2^3P_0 line (H0)
DSTAR = {"2^3S_1": mpf("-0.1095"), "2^3P_0": mpf("-0.1141"), "2^3P_2": mpf("-0.1141")}


def Lf(x):
    return log(x ** -2)


BASIS = {
    "1": lambda x: mpf(1),
    "x": lambda x: x,
    "x2": lambda x: x**2,
    "x3": lambda x: x**3,
    "x4": lambda x: x**4,
    "x5": lambda x: x**5,
    "x6": lambda x: x**6,
    "x2L": lambda x: x**2 * Lf(x),
    "x2L2": lambda x: x**2 * Lf(x) ** 2,
    "x2L3": lambda x: x**2 * Lf(x) ** 3,
    "xL": lambda x: x * Lf(x),
    "L": lambda x: Lf(x),
    "L2": lambda x: Lf(x) ** 2,
    "1/x": lambda x: 1 / x,
    "1/x2": lambda x: 1 / x**2,
    "1/x3": lambda x: 1 / x**3,
    "x3L": lambda x: x**3 * Lf(x),
    "x3L2": lambda x: x**3 * Lf(x) ** 2,
}

FORMS = {
    "F1": ["1", "x"], "F2": ["1", "x", "x2"], "F3": ["1", "x", "x2", "x3"],
    "F4": ["1", "x", "x2", "x3", "x4"], "F5": ["1", "x", "x2", "x3", "x4", "x5"],
    "F6": ["1", "x", "x2", "x3", "x4", "x5", "x6"],
    "G1": ["1", "x", "x2L"], "G2": ["1", "x", "x2L2"],
    # reviewer's forms with the expected structure a70 + a80 x + x^2 (a93 L^3 + a92 L^2 + a91 L + a90)
    "H3": ["1", "x", "x2L3"],
    "H32": ["1", "x", "x2L3", "x2L2"],
    "H3p": ["1", "x", "x2", "x2L3"],
    "H2p": ["1", "x", "x2", "x2L2"],
    "H1p": ["1", "x", "x2", "x2L"],
    "H321": ["1", "x", "x2L3", "x2L2", "x2L"],
    "Hfull": ["1", "x", "x2L3", "x2L2", "x2L", "x2"],
    # an alpha^8 single-log coefficient different from c81 (free x L term)
    "K1": ["1", "x", "xL"], "K2": ["1", "x", "x2", "xL"],
}


def fit(xs, ys, us, names, fixed=None):
    """Weighted linear least squares.  fixed: dict name -> value (term moved to the left side).
    Returns dict with coefficients, the weights c_i of the first free parameter, chi2, dof."""
    fixed = fixed or {}
    free = [n for n in names if n not in fixed]
    n, p = len(xs), len(free)
    yy = [ys[i] - sum(fixed[k] * BASIS[k](xs[i]) for k in fixed) for i in range(n)]
    A = matrix(n, p)
    for i in range(n):
        for j, nm in enumerate(free):
            A[i, j] = BASIS[nm](xs[i]) / us[i]
    b = matrix([yy[i] / us[i] for i in range(n)])
    N = A.T * A
    Ninv = N ** -1
    M = Ninv * A.T  # p x n ; coefficient_j = sum_i M[j,i] * y_i/u_i
    coef = M * b
    res = A * coef - b
    chi2 = sum(res[i] ** 2 for i in range(n))
    out = {"names": free, "coef": [coef[j] for j in range(p)], "chi2": chi2, "dof": n - p,
           "c": [[M[j, i] / us[i] for i in range(n)] for j in range(p)]}
    return out


def lin_quad(c, us):
    return sum(abs(ci) * ui for ci, ui in zip(c, us)), sqrt(sum((ci * ui) ** 2 for ci, ui in zip(c, us)))


def sel(rows, zmin, zmax, drop=()):
    r = [q for q in rows if zmin <= q["Z"] <= zmax and q["Z"] not in drop]
    xs = [mpf(q["x"]) for q in r]
    ys = [mpf(q["G_nlog"]) for q in r]
    # plan's u_i: linear sum of the three table uncertainties (no coefficient uncertainties)
    us = [mpf(q["u_se"]) + mpf(q["u_vp"]) + mpf(q["u_2ph"]) for q in r]
    uq = [sqrt(mpf(q["u_se"]) ** 2 + mpf(q["u_vp"]) ** 2 + mpf(q["u_2ph"]) ** 2) for q in r]
    return r, xs, ys, us, uq


def f(v, n=4):
    return nstr(v, n, min_fixed=-5, max_fixed=6)


def main():
    data = json.load(open(sys.argv[1]))
    summary = {}
    for st in STATES:
        S = data["states"][st]
        T = mpf(S["T"])
        rows = S["rows"]
        print("=" * 100)
        print("STATE %s   T = %s   D* = %s" % (st, f(T, 7), f(DSTAR[st])))
        print("=" * 100)

        # ---- 1. the plan's variants
        print("\n1. Plan variants (independent refit).  b0, D = b0 - T, u_data (linear / quadrature), chi2/dof")
        b0 = {}
        ud = {}
        for rg, (z0, z1) in RANGES.items():
            _, xs, ys, us, uq = sel(rows, z0, z1)
            for fm in ["F1", "F2", "F3", "F4", "G1", "G2"]:
                if len(xs) - len(FORMS[fm]) < 1:
                    continue
                r = fit(xs, ys, us, FORMS[fm])
                ul, uqd = lin_quad(r["c"][0], us)
                b0[rg + "-" + fm] = r["coef"][0]
                ud[rg + "-" + fm] = (ul, uqd)
                print("   %s-%s  b0 = %s  D = %s  u_data = %s / %s  chi2/dof = %s/%d" % (
                    rg, fm, f(r["coef"][0], 6), f(r["coef"][0] - T), f(ul, 3), f(uqd, 3), f(r["chi2"], 3), r["dof"]))
        V = ["A-F1", "A-F2", "A-G2", "B-F1"]
        umodel = max(2 * abs(b0["A-F2"] - b0["A-F1"]), max(b0[v] for v in V) - min(b0[v] for v in V))
        D = b0["A-F2"] - T
        print("   primary A-F2: D = %s ; u_model(plan rule) = %s ; u_data = %s ; U (without u_coef, u_T) = %s ; |D|/U = %s" % (
            f(D), f(umodel), f(ud["A-F2"][0]), f(umodel + ud["A-F2"][0]), f(abs(D) / (umodel + ud["A-F2"][0]))))
        summary[st] = {"D_A-F2": f(D, 6), "u_model_plan": f(umodel, 6), "u_data_lin": f(ud["A-F2"][0], 6)}

        # ---- 2. degree sequence
        print("\n2. Degree sequence on range A (all 12 points): D = b0 - T, step from previous degree, u_data lin/quad, chi2")
        _, xs, ys, us, uq = sel(rows, 10, 40)
        prev = None
        seq = []
        for fm in ["F1", "F2", "F3", "F4", "F5", "F6"]:
            r = fit(xs, ys, us, FORMS[fm])
            ul, uqd = lin_quad(r["c"][0], us)
            d = r["coef"][0] - T
            seq.append(d)
            print("   %s  D = %s  step = %s  u_data = %s / %s   chi2 = %s (dof %d)   sqrt(chi2/dof) = %s" % (
                fm, f(d), f(d - prev) if prev is not None else "-", f(ul, 3), f(uqd, 3), f(r["chi2"], 3), r["dof"],
                f(sqrt(r["chi2"] / r["dof"]), 3)))
            prev = d
        summary[st]["degree_sequence_D"] = [f(d, 5) for d in seq]

        # ---- 3. linear response of b0(A-F2) [and A-F1, A-F3] to unmodelled terms
        print("\n3. Bias of the intercept per unit coefficient of a term the form does not contain (range A)")
        print("   (exact: b0 is linear in the data; bias = sum_i c_i g(x_i); the true limit of each term at x = 0 is 0,")
        print("    except for the pole terms, which stand for an error in a60, a50, a40)")
        for fm in ["F1", "F2", "F3", "G2"]:
            r = fit(xs, ys, us, FORMS[fm])
            c = r["c"][0]
            line = "   %s: " % fm
            for g in ["x2L3", "x2L2", "x2L", "xL", "x3L2", "x3", "1/x", "1/x2", "1/x3"]:
                if g in FORMS[fm]:
                    continue
                bias = sum(ci * BASIS[g](xi) for ci, xi in zip(c, xs))
                line += "%s: %s   " % (g, f(bias, 4))
            print(line)

        # ---- 4. forms with the expected non-analytic terms
        print("\n4. Forms with the expected x^2 L^k terms (range A) and with a free x L term")
        for fm in ["H3", "H32", "H3p", "H2p", "H1p", "H321", "Hfull", "K1", "K2"]:
            r = fit(xs, ys, us, FORMS[fm])
            ul, uqd = lin_quad(r["c"][0], us)
            print("   %-6s %-28s D = %s  u_data = %s / %s  chi2 = %s (dof %d)   coef = %s" % (
                fm, "+".join(FORMS[fm]), f(r["coef"][0] - T), f(ul, 3), f(uqd, 3), f(r["chi2"], 3), r["dof"],
                ", ".join(f(q, 4) for q in r["coef"])))

        # ---- 5. range dependence and leave-one-out for F2 and F3
        print("\n5. Range dependence: D for F2 / F3 / G2 on Z in [zmin, zmax]")
        for (z0, z1) in [(10, 40), (12, 40), (14, 40), (16, 40), (20, 40), (10, 36), (10, 32), (10, 30), (10, 28), (10, 24), (10, 20)]:
            _, xs2, ys2, us2, _ = sel(rows, z0, z1)
            line = "   Z = %2d..%2d (%2d pts): " % (z0, z1, len(xs2))
            for fm in ["F2", "F3", "G2"]:
                if len(xs2) - len(FORMS[fm]) < 1:
                    continue
                r = fit(xs2, ys2, us2, FORMS[fm])
                ul, uqd = lin_quad(r["c"][0], us2)
                line += "%s D = %s (u %s/%s)   " % (fm, f(r["coef"][0] - T), f(ul, 2), f(uqd, 2))
            print(line)
        print("   leave-one-out, A-F2: " + ", ".join(
            "-%d: %s" % (q["Z"], f(fit(*sel(rows, 10, 40, drop=(q["Z"],))[1:4], FORMS["F2"])["coef"][0] - T, 3)) for q in rows))

        # ---- 6. hypothesis fits
        print("\n6. Intercept fixed: chi2 (linear-sum u_i as weights) and chi2 with quadrature u_i, for H0: b0 = T and Hgap: b0 = T + D*")
        print("   (a form 'fits' if chi2 <~ dof; the u_i are error estimates, so chi2 is descriptive only)")
        for fm in ["F2", "F3", "F4", "H3p", "H2p", "Hfull"]:
            line = "   %-6s " % fm
            for lab, val in (("free", None), ("b0=T", T), ("b0=T+D*", T + DSTAR[st]), ("b0=T+2D*", T + 2 * DSTAR[st])):
                fx = {"1": val} if val is not None else None
                r = fit(xs, ys, us, FORMS[fm], fixed=fx)
                rq = fit(xs, ys, uq, FORMS[fm], fixed=fx)
                line += "%s: chi2 = %s [quad %s] (dof %d);  " % (lab, f(r["chi2"], 3), f(rq["chi2"], 3), r["dof"])
            print(line)
        # coefficients when b0 = T is imposed (are they of natural size?)
        for fm in ["F3", "F4", "H3p", "H2p"]:
            r = fit(xs, ys, us, FORMS[fm], fixed={"1": T})
            print("   b0 = T imposed, %-4s coefficients %s = %s" % (fm, r["names"], ", ".join(f(q, 4) for q in r["coef"])))
            r = fit(xs, ys, us, FORMS[fm], fixed={"1": T + DSTAR[st]})
            print("   b0 = T + D* imposed, %-4s coefficients %s = %s" % (fm, r["names"], ", ".join(f(q, 4) for q in r["coef"])))

        # ---- 7. free logarithms (data = G_nlog, so a fitted L coefficient is the *excess* over c71, etc.)
        print("\n7. Free logarithm coefficients (excess over the subtracted ones); range A")
        for names in (["L", "1", "x"], ["L", "1", "x", "x2"], ["L", "1", "x", "x2", "x3"], ["xL", "1", "x", "x2"],
                      ["L2", "L", "1", "x"], ["L", "1", "x", "x2L3"]):
            r = fit(xs, ys, us, names)
            ul, uqd = lin_quad(r["c"][0], us)
            i1 = r["names"].index("1")
            ul1, uq1 = lin_quad(r["c"][i1], us)
            print("   %-22s  %s excess = %s (u_data %s / %s);  D = %s (u %s / %s);  chi2 = %s (dof %d)" % (
                "+".join(names), names[0], f(r["coef"][0]), f(ul, 3), f(uqd, 3), f(r["coef"][i1] - T), f(ul1, 3), f(uq1, 3),
                f(r["chi2"], 3), r["dof"]))
        print()
    json.dump(summary, open("rv1c_fits_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
