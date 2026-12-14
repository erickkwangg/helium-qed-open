"""RV1 area C: is the non-polynomial part of G_nlog common to the three states?

(1) one extra term g added to a quadratic: fitted coefficient of g per state, chi2
(2) polynomial fits of the state DIFFERENCES of G_nlog against the alpha-expansion differences of T
Estimates; exploratory (D-004).   Run: python -I rv1c_common_mode.py rv1c_reconstruct.json
"""
import json, sys
from mpmath import mp, mpf, sqrt
sys.path.insert(0, ".")
import rv1c_fits as F
mp.dps = 40
data = json.load(open(sys.argv[1]))
f = F.f
ST = F.STATES
rows = {s: data["states"][s]["rows"] for s in ST}
T = {s: mpf(data["states"][s]["T"]) for s in ST}
print("(1) fit 1 + x + x2 + c*g, range A: c, its u_data (linear/quadrature), D, chi2 [dof 8]; reference: F2 chi2, F3 chi2")
for g in ["L", "xL", "1/x", "1/x2", "1/x3", "x2L", "x2L2", "x2L3", "x3", "x3L", "x3L2"]:
    line = "   g = %-5s " % g
    for s in ST:
        _, xs, ys, us, uq = F.sel(rows[s], 10, 40)
        r = F.fit(xs, ys, us, [g, "1", "x", "x2"])
        ul, uqd = F.lin_quad(r["c"][0], us)
        line += "| %s: c = %s (%s/%s) D = %s chi2 = %s " % (s, f(r["coef"][0], 3), f(ul, 2), f(uqd, 2), f(r["coef"][1] - T[s], 3), f(r["chi2"], 2))
    print(line)
print("\n   same with 1 + x + c*g (dof 9)")
for g in ["L", "xL", "1/x", "1/x2", "x2", "x2L", "x2L2", "x2L3"]:
    line = "   g = %-5s " % g
    for s in ST:
        _, xs, ys, us, uq = F.sel(rows[s], 10, 40)
        r = F.fit(xs, ys, us, [g, "1", "x"])
        ul, uqd = F.lin_quad(r["c"][0], us)
        line += "| %s: c = %s (%s/%s) D = %s chi2 = %s " % (s, f(r["coef"][0], 3), f(ul, 2), f(uqd, 2), f(r["coef"][1] - T[s], 3), f(r["chi2"], 2))
    print(line)

print("\n(2) state differences y = G_nlog(a) - G_nlog(b); errors added linearly; intercept minus [T(a) - T(b)]")
for a, b in (("2^3S_1", "2^3P_0"), ("2^3S_1", "2^3P_2"), ("2^3P_0", "2^3P_2")):
    _, xs, ya, ua, _ = F.sel(rows[a], 10, 40)
    _, _, yb, ub, _ = F.sel(rows[b], 10, 40)
    ys = [p - q for p, q in zip(ya, yb)]
    us = [p + q for p, q in zip(ua, ub)]
    dT = T[a] - T[b]
    line = "   %s - %s (T difference %s): " % (a, b, f(dT, 6))
    for fm in ["F1", "F2", "F3", "F4", "F5"]:
        r = F.fit(xs, ys, us, F.FORMS[fm])
        ul, uqd = F.lin_quad(r["c"][0], us)
        line += "%s: %s (u %s/%s, chi2 %s)  " % (fm, f(r["coef"][0] - dT, 3), f(ul, 2), f(uqd, 2), f(r["chi2"], 2))
    print(line)
print("\n(3) mean over the three states (common mode) y = mean G_nlog - mean T")
_, xs, y1, u1, _ = F.sel(rows[ST[0]], 10, 40)
_, _, y2, u2, _ = F.sel(rows[ST[1]], 10, 40)
_, _, y3, u3, _ = F.sel(rows[ST[2]], 10, 40)
ys = [(a + b + c) / 3 - (T[ST[0]] + T[ST[1]] + T[ST[2]]) / 3 for a, b, c in zip(y1, y2, y3)]
us = [(a + b + c) / 3 for a, b, c in zip(u1, u2, u3)]
for i, x in enumerate(xs):
    print("   Z = %2d  x = %s  mean(G_nlog) - mean(T) = %s  (u %s)" % (rows[ST[0]][i]["Z"], f(x, 5), f(ys[i], 5), f(us[i], 2)))
