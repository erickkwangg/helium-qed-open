"""RV1 area C: what would new all-order points at low Z buy in MODEL error?  (design; closure function only)

Claim P-004 (b) computed how new points at Z = 2..9 would lower the DATA part of the uncertainty of the quadratic fit.
The limiting term is the model error.  Here the closure function (hydrogenic toy (delta1/pi)[g_1s + g_2s/8], 2^3S weights
for the existing points, limit known) is extrapolated with extra points at low Z carrying u = 0.01 (P-004's design value):
true error of the intercept for F2, F3 and for the hydrogenic-shape form is not applicable (it is exact here), so only
polynomials and the x^2 L^3 form are shown.  Design estimate on a toy function; exploratory (D-004).
Run: python -I rv1c_lowz_design.py rv1c_reconstruct.json /tmp/rv1-src-c/1506.01885/x/Hlike8.tex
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

def g_at(st, Z):
    A41, A40, A50, A62, A61_, A71 = H.coeffs(st)
    x = Z * H.ALPHA
    L = log(x ** -2)
    return (tab[Z][st] - A41 * L - A40 - A50 * x - x ** 2 * (A62 * L ** 2 + A61_ * L)) / x ** 2 - A71 * x * L

d1 = mpf("-0.211484")
exact = d1 / pi * (H.A60_REF["1s"] + H.A60_REF["2s"] / 8)
u_old = dict(zip(H.ZGRID, [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rec["states"]["2^3S_1"]["rows"]]))
print("true error of the extrapolated toy value (units of D; gap-sized value 0.11); tabulated F_SE has 6 decimals, so the toy")
print("values at Z < 5 carry a rounding error of up to %s (Z = 2) and are used as they are" % f(abs(d1) / pi * mpf("5e-7") / (2 * H.ALPHA) ** 2, 2))
for lab, zs in (("existing grid Z = 10..40", H.ZGRID), ("+ Z = 5..9", [5, 6, 7, 8, 9] + H.ZGRID), ("+ Z = 2..9", list(range(2, 10)) + H.ZGRID),
                ("+ Z = 2 only", [2] + H.ZGRID), ("Z = 2..20 only", list(range(2, 10)) + [10, 12, 14, 16, 18, 20])):
    xs = [Z * H.ALPHA for Z in zs]
    ys = [d1 / pi * (g_at("1s", Z) + g_at("2s", Z) / 8) for Z in zs]
    us = [u_old.get(Z, mpf("0.01")) if Z >= 10 else mpf("0.01") for Z in zs]
    line = "   %-26s " % lab
    for fm in ["F1", "F2", "F3", "F4", "H3"]:
        r = F.fit(xs, ys, us, F.FORMS[fm])
        ul = F.lin_quad(r["c"][0], us)[0]
        line += "%s: %s (u_data %s)  " % (fm, f(r["coef"][0] - exact, 3), f(ul, 2))
    print(line)
