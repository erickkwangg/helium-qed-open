"""RV1 area C: control for R2's secondary analysis X2 (free single logarithm).

X2 fits b_L L + b0 + b1 x to G_nlog and finds b_L = +0.077, +0.063, +0.064 ("inconsistent" by the plan's rule).
Control: the same fit on functions that contain NO L term and whose limit is known: the hydrogenic toy
(delta1/pi)[g_1s + g_val/8] (see rv1c_closure_hydrogen.py).  A non-zero fitted b_L there is spurious by construction.
Estimates; exploratory (D-004).
Run: python -I rv1c_x2_control.py rv1c_reconstruct.json /tmp/rv1-src-c/1506.01885/x/Hlike8.tex
"""
import json, sys
from mpmath import mp, mpf, log, pi
sys.path.insert(0, ".")
import rv1c_fits as F
import rv1c_closure_hydrogen as H
mp.dps = 40
f = F.f
rec = json.load(open(sys.argv[1]))
tab = H.read_table(sys.argv[2])
xg = [Z * H.ALPHA for Z in H.ZGRID]

def g_of(st):
    A41, A40, A50, A62, A61_, A71 = H.coeffs(st)
    out = []
    for Z, x in zip(H.ZGRID, xg):
        L = log(x ** -2)
        out.append((tab[Z][st] - A41 * L - A40 - A50 * x - x ** 2 * (A62 * L ** 2 + A61_ * L)) / x ** 2 - A71 * x * L)
    return out

d1 = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
val = {"2^3S_1": "2s", "2^3P_0": "2p1/2", "2^3P_2": "2p3/2"}
print("form L + 1 + x (X2) and L + 1 + x + x2: fitted log coefficient b_L and intercept error")
for st in F.STATES:
    rows = rec["states"][st]["rows"]
    T = mpf(rec["states"][st]["T"])
    _, xs, ys, us, _ = F.sel(rows, 10, 40)
    toy = [d1[st] / pi * (a + b / 8) for a, b in zip(g_of("1s"), g_of(val[st]))]
    exact = d1[st] / pi * (H.A60_REF["1s"] + H.A60_REF[val[st]] / 8)
    for names in (["L", "1", "x"], ["L", "1", "x", "x2"]):
        r = F.fit(xs, ys, us, names)
        t = F.fit(xs, toy, us, names)
        print("  %s  %-12s  DATA: b_L = %s, D = %s, chi2 = %s  |  CONTROL (true b_L = 0): b_L = %s, intercept error = %s  |  ratio data/control of b_L = %s, of the F2 bias = %s" % (
            st, "+".join(names), f(r["coef"][0], 3), f(r["coef"][1] - T, 3), f(r["chi2"], 2), f(t["coef"][0], 3), f(t["coef"][1] - exact, 3),
            f(r["coef"][0] / t["coef"][0], 3),
            f((F.fit(xs, ys, us, F.FORMS["F2"])["coef"][0] - T) / (F.fit(xs, toy, us, F.FORMS["F2"])["coef"][0] - exact), 3)))
