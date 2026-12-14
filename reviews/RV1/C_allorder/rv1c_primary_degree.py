"""RV1 area C: how the plan's outcome label depends on the degree chosen as the primary fit.

The plan (A3 section 5.3, line 141) fixed the quadratic A-F2 as primary, "the form closest to YPP23's 'fitted by a
polynomial'".  YPP23's plotted fit curve is a cubic or quartic (rv1c_figure.py).  Here the plan's own rules are applied
with degree p = 2, 3, 4 as primary:  u_model = 2 |b0(p) - b0(p-1)|, U = u_data(linear) + u_model + u_coef + u_T,
with u_coef + u_T taken from the plan's design table for A-F2 (0.0021, 0.0020, 0.0028; they grow with the degree,
so U for p = 3, 4 is slightly underestimated here, which can only move a verdict away from 'agree').
Verdict: agree if |D| <= U, disagree if |D| > 3U, else in between.  Gap test: compatible if |D - D*| <= U + u(D*).
Also shown: the realistic a60 uncertainty (rv1c_a60.py) added to U for the plan's own primary fit.
Estimates; exploratory (D-004).   Run: python -I rv1c_primary_degree.py rv1c_reconstruct.json
"""
import json, sys
from mpmath import mp, mpf
sys.path.insert(0, ".")
import rv1c_fits as F
mp.dps = 40
f = F.f
rec = json.load(open(sys.argv[1]))
extra = {"2^3S_1": mpf("0.0021"), "2^3P_0": mpf("0.0020"), "2^3P_2": mpf("0.0028")}
udst = {"2^3S_1": mpf("0.0120"), "2^3P_0": mpf("0.0039"), "2^3P_2": mpf("0.0039")}
a60u = {"2^3S_1": mpf("0.0003"), "2^3P_0": mpf("0.0015"), "2^3P_2": mpf("0.0007")}   # reviewer's estimate from refits of YP10's table
lev = {2: mpf("15.0"), 3: mpf("21.3")}

def verdict(D, U):
    return "agree" if abs(D) <= U else ("disagree" if abs(D) > 3 * U else "in between")

for p in (2, 3, 4):
    print("primary degree %d (range A):" % p)
    Ds, Us, dss = [], [], []
    for st in F.STATES:
        rows = rec["states"][st]["rows"]
        T = mpf(rec["states"][st]["T"])
        _, xs, ys, us, _ = F.sel(rows, 10, 40)
        r = F.fit(xs, ys, us, F.FORMS["F%d" % p])
        r0 = F.fit(xs, ys, us, F.FORMS["F%d" % (p - 1)])
        D = r["coef"][0] - T
        ud = F.lin_quad(r["c"][0], us)[0]
        um = 2 * abs(r["coef"][0] - r0["coef"][0])
        U = ud + um + extra[st]
        ds = F.DSTAR[st]
        gap = "gap-compatible" if abs(D - ds) <= U + udst[st] else ("gap-excluded" if abs(D - ds) > 3 * (U + udst[st]) else "gap in between")
        print("   %s: D = %s, u_data = %s, u_model = %s, U = %s, |D|/U = %s -> %s ; %s" % (st, f(D, 4), f(ud, 3), f(um, 3), f(U, 3), f(abs(D) / U, 3), verdict(D, U), gap))
        Ds.append(D); Us.append(U); dss.append(ds)
        if p == 2:
            U2 = U + lev[2] * a60u[st]
            print("        with a realistic a60 uncertainty (+%s x 15.0): U = %s, |D|/U = %s -> %s" % (f(a60u[st], 2), f(U2, 3), f(abs(D) / U2, 4), verdict(D, U2)))
    Dm, Um, dm = sum(Ds) / 3, sum(Us) / 3, sum(dss) / 3
    um_ = sum(udst.values()) / 3
    jv = verdict(Dm, Um)
    jg = "gap-compatible" if abs(Dm - dm) <= Um + um_ else "not compatible"
    print("   joint: D = %s, U = %s, |D|/U = %s -> %s ; %s   => plan outcome: %s" % (
        f(Dm, 4), f(Um, 3), f(abs(Dm) / Um, 3), jv, jg,
        {"in between": "O3 (a hint, no claim)", "agree": "O6 (the test cannot tell)", "disagree": "O1/O2"}[jv] if jg == "gap-compatible" else "other"))
    if p == 2:
        Um2 = Um + lev[2] * sum(a60u.values()) / 3
        print("   joint with the realistic a60 uncertainty: U = %s, |D|/U = %s -> %s (margin to 'agree': %s)" % (f(Um2, 4), f(abs(Dm) / Um2, 4), verdict(Dm, Um2), f(abs(Dm) - Um2, 3)))
print("\nthe authors' own extrapolation (read from YPP23 Figure 1, rv1c_figure_output.txt), with their error bar as U:")
auth = {"2^3S_1": (mpf("-0.158"), mpf("0.090")), "2^3P_0": (mpf("-0.140"), mpf("0.097")), "2^3P_2": (mpf("-0.145"), mpf("0.091"))}
for st in F.STATES:
    D, U = auth[st]
    ds = F.DSTAR[st]
    print("   %s: D = %s, U = %s, |D|/U = %s -> %s ; |D - D*| = %s (%s) ; D/D* = %s ; face-value shift of the helium level 32 |D| alpha^7 m = %s MHz +- %s" % (
        st, f(D, 3), f(U, 3), f(abs(D) / U, 3), verdict(D, U), f(abs(D - ds), 3), "gap-compatible" if abs(D - ds) <= U + udst[st] else "not", f(D / ds, 3),
        f(32 * abs(D) * mpf("0.136154"), 3), f(32 * U * mpf("0.136154"), 3)))
