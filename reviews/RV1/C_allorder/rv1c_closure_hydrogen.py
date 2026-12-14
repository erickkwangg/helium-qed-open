"""RV1 area C: closure test of the extrapolation procedure on a function whose
limit is known exactly.

The H-B analysis subtracts the known logarithms from the all-order remainder and
extrapolates what is left from Z = 10..40 to Z = 0 with a low-order polynomial in
x = Z alpha.  The one-electron self-energy offers an exact test of that procedure:
its all-order values F_SE(Z alpha) are tabulated for every Z (Yerokhin & Shabaev,
J. Phys. Chem. Ref. Data 44, 033103 (2015), arXiv:1506.01885v1, Table `tab:lamb`,
rows "SE(pnt)", six decimals), and the limit of its remainder is known
analytically/numerically to 9 digits:

    F_SE = L A41 + A40 + x A50 + x^2 [L^2 A62 + L A61 + G_SE(x)],   G_SE(0) = A60,
    G_SE(x) = A60 + x (A71 L + A70) + x^2 (A83 L^3 + ...) + ...

With A71 = pi (139/64 - ln 2) for S states (the same hydrogenic coefficient that
YPP22a/YPP23 use for a81 = c1^(8,1)), the exact analogue of G_nlog is

    g(x) = G_SE(x) - A71 x L          ->  A60   (x -> 0).

We fit g on the SAME Z grid and with the SAME forms and weights pattern as R2 and
compare the intercept with A60.  The published all-order errors of the helium-like
data are irrelevant here (the hydrogenic values are accurate to 5e-7 in F), so
this isolates the MODEL error of the extrapolation.

Then the toy two-electron functions of the hydrogenic approximation (YPP22a eq10
uses exactly this scaling)   (delta1/pi) [g_1s + g_2s/8]   (2^3S)   and
(delta1/pi) [g_1s + g_2pj/8]  (2^3P_J)  are extrapolated the same way.

Estimates; exploratory (D-004).
Run: python -I rv1c_closure_hydrogen.py /tmp/rv1-src-c/1506.01885/x/Hlike8.tex rv1c_reconstruct.json
"""
import json
import re
import sys
from mpmath import mp, mpf, log, pi, nstr

sys.path.insert(0, ".")
import rv1c_fits as F

mp.dps = 40
ALPHA = 1 / mpf("137.035999084")
ZGRID = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
f = F.f

LNK0 = {"1s": mpf("2.984128556"), "2s": mpf("2.811769893"), "2p": mpf("-0.030016709")}
A61 = {"1s": mpf("5.419373685"), "2s": mpf("5.930118296"), "2p1/2": mpf("0.572222222"), "2p3/2": mpf("0.322222222")}
# A60: 1s, 2s from Jentschura, Mohr, Soff; 2p from Jentschura & Pachucki (values as quoted in arXiv:1506.01885, read below)
A60_REF = {"1s": mpf("-30.92414946"), "2s": mpf("-31.84046509"), "2p1/2": mpf("-0.99890440"), "2p3/2": mpf("-0.50337370")}


def coeffs(state):
    s_state = state in ("1s", "2s")
    A41 = mpf(4) / 3 if s_state else mpf(0)
    if s_state:
        A40 = -mpf(4) / 3 * LNK0[state] + mpf(10) / 9
    else:
        kappa = 1 if state == "2p1/2" else -2
        A40 = -mpf(4) / 3 * LNK0["2p"] - mpf(1) / (2 * kappa * 3)
    A50 = (mpf(139) / 32 - 2 * log(2)) * pi if s_state else mpf(0)
    A62 = mpf(-1) if s_state else mpf(0)
    A71 = pi * (mpf(139) / 64 - log(2)) if s_state else mpf(0)
    return A41, A40, A50, A62, A61[state], A71


def read_table(path):
    txt = open(path, encoding="utf-8", errors="replace").read().split("\n")
    out = {}
    Z = None
    for l in txt:
        m = re.search(r"\$Z = (\d+),", l)
        if m:
            Z = int(m.group(1))
            continue
        if Z is not None and l.startswith("SE(pnt)"):
            cells = [c.strip() for c in re.sub(r"\\\\.*$", "", l).split("&")[1:5]]
            vals = []
            for c in cells:
                c = re.sub(r"\\,\(\d+\)", "", c).replace("\\,", "").replace(" ", "")
                c = c.replace("x", "")
                vals.append(mpf(c))
            out[Z] = dict(zip(["1s", "2s", "2p1/2", "2p3/2"], vals))
    return out


def main():
    tab = read_table(sys.argv[1])
    rec = json.load(open(sys.argv[2]))
    # sanity: Z = 1..5 remainder against the literature G_SE(1s) values I remember only roughly (not used);
    # the real check is that the low-Z values run smoothly into A60.
    print("G_SE(x) rebuilt from the tabulated F_SE (six decimals; rounding error 5e-7/x^2 shown)")
    print("   Z    G_SE(1s)     G_SE(2s)     G_SE(2p1/2)  G_SE(2p3/2)   rounding")
    G = {}
    for Z in sorted(tab):
        x = Z * ALPHA
        L = log(x**-2)
        G[Z] = {}
        for st in ["1s", "2s", "2p1/2", "2p3/2"]:
            A41, A40, A50, A62, A61_, A71 = coeffs(st)
            G[Z][st] = (tab[Z][st] - A41 * L - A40 - A50 * x - x**2 * (A62 * L**2 + A61_ * L)) / x**2
        if Z <= 5 or Z in ZGRID:
            print("  %3d  %s  %s  %s  %s   %s" % (Z, f(G[Z]["1s"], 8), f(G[Z]["2s"], 8), f(G[Z]["2p1/2"], 6), f(G[Z]["2p3/2"], 6),
                                               f(mpf("5e-7") / x**2, 2)))
    print("   reference limits A60: 1s %s, 2s %s, 2p1/2 %s, 2p3/2 %s" % tuple(f(A60_REF[s], 9) for s in ["1s", "2s", "2p1/2", "2p3/2"]))

    # weights: use the relative pattern of the helium-like u_i (2^3S) so that the fit operator is the one R2 used
    rows = rec["states"]["2^3S_1"]["rows"]
    us = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rows]
    xs = [Z * ALPHA for Z in ZGRID]

    def g_of(st):
        A71 = coeffs(st)[5]
        return [G[Z][st] - A71 * x * log(x**-2) for Z, x in zip(ZGRID, xs)]

    forms = ["F1", "F2", "F3", "F4", "F5", "F6", "G1", "G2", "H3", "H3p", "H2p", "H321"]
    print("\nClosure test A: one-electron remainders, g = G_SE - A71 x L, fitted on Z = 10..40 (R2's grid and weights)")
    print("   intercept minus the known A60 (the MODEL error of the extrapolation; data errors are negligible here)")
    bias = {}
    for st in ["1s", "2s", "2p1/2", "2p3/2"]:
        ys = g_of(st)
        line = "   %-6s " % st
        bias[st] = {}
        for fm in forms:
            r = F.fit(xs, ys, us, F.FORMS[fm])
            bias[st][fm] = r["coef"][0] - A60_REF[st]
            line += "%s: %s  " % (fm, f(bias[st][fm], 4))
        print(line)
    print("   (for scale: g(Z=10) - A60 and g(Z=40) - A60 are %s and %s for 1s)" % (
        f(g_of("1s")[0] - A60_REF["1s"], 4), f(g_of("1s")[-1] - A60_REF["1s"], 4)))

    print("\nClosure test B: toy two-electron functions of the hydrogenic approximation, (delta1/pi) [g_1s + g_val/8];")
    print("   intercept minus the exact limit, in the units of D (m alpha^2 (Z alpha)^5); compare R2's D = -0.251, -0.242, -0.231")
    d1 = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
    val = {"2^3S_1": "2s", "2^3P_0": "2p1/2", "2^3P_2": "2p3/2"}
    for st in F.STATES:
        rows = rec["states"][st]["rows"]
        us_s = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rows]
        ys = [d1[st] / pi * (a + b / 8) for a, b in zip(g_of("1s"), g_of(val[st]))]
        exact = d1[st] / pi * (A60_REF["1s"] + A60_REF[val[st]] / 8)
        line = "   %-7s exact limit %s; " % (st, f(exact, 5))
        for fm in forms:
            r = F.fit(xs, ys, us_s, F.FORMS[fm])
            line += "%s: %s  " % (fm, f(r["coef"][0] - exact, 3))
        print(line)
        # the plan's u_model evaluated on the toy function
        b = {fm: F.fit(xs, ys, us_s, F.FORMS[fm])["coef"][0] for fm in ["F1", "F2", "G2"]}
        xsB = xs[:9]
        bB = F.fit(xsB, ys[:9], us_s[:9], F.FORMS["F1"])["coef"][0]
        V = [b["F1"], b["F2"], b["G2"], bB]
        um = max(2 * abs(b["F2"] - b["F1"]), max(V) - min(V))
        print("            plan's u_model on the toy: %s ; true error of A-F2: %s ; covered: %s" % (
            f(um, 3), f(b["F2"] - exact, 3), abs(b["F2"] - exact) <= um))

    print("\nClosure test C: extrapolation from the low-Z end only (does a low-Z window help?)  1s, F2 and F3 on Z = 10..zmax")
    for zmax in (40, 30, 24, 20):
        idx = [i for i, Z in enumerate(ZGRID) if Z <= zmax]
        ys = g_of("1s")
        line = "   Z = 10..%d: " % zmax
        for fm in ["F1", "F2", "F3"]:
            if len(idx) - len(F.FORMS[fm]) < 1:
                continue
            r = F.fit([xs[i] for i in idx], [ys[i] for i in idx], [us[i] for i in idx], F.FORMS[fm])
            line += "%s: %s  " % (fm, f(r["coef"][0] - A60_REF["1s"], 4))
        print(line)


if __name__ == "__main__":
    main()
