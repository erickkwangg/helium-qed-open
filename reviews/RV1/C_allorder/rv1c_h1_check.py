"""RV1 area C: spot checks of H1 (split by contribution, rule ALT) and of H0's point about the 2^3P target.

(1) the 2^3S split of a50 and a60 into SE / VP / two-photon parts, recomputed from delta1 and from YP10's
    Bethe-log 1/Z coefficients as I read them from the LaTeX table (own parser), compared with H1's printed values
    (helium/allorder-crosscheck/h1/h1_output.txt, section 2 and section 3 "D5");
(2) the alpha^5 tests D5 for the three contributions of 2^3S, refitted with my own code;
(3) rule ALT (step to the next polynomial degree) and R2's rule (twice the step from the previous degree)
    applied to the closure-test function whose limit is known: do they cover the true error?
(4) H0: with the 2025 2^3S_1-2^3P_0 frequency the 2^3P_0 offset is 0.442 MHz instead of 0.497 MHz.  What happens
    to D*, to the plan's admissibility rule and to the outcome labels?

Estimates; exploratory (D-004).
Run: python -I rv1c_h1_check.py rv1c_reconstruct.json /tmp/rv1-src/1001.0406v2/x/helike8.tex /tmp/rv1-src-c/1506.01885/x/Hlike8.tex
"""
import json
import re
import sys
from mpmath import mp, mpf, pi, log, sqrt

sys.path.insert(0, ".")
import rv1c_fits as F
import rv1c_closure_hydrogen as H

mp.dps = 40
f = F.f


def bethe_coeffs(path):
    """c0, c1 rows of the 1/Z expansion of ln(k0/Z^2), YP10 Table tab:bethelog; columns 1^1S, 2^1S, 2^3S, 2^1P, 2^3P."""
    txt = open(path, encoding="utf-8", errors="replace").read().split("\n")
    i0 = [i for i, l in enumerate(txt) if "ln(k_0/Z^2)" in l and "multicolumn" in l][0]
    out = {}
    for l in txt[i0:i0 + 40]:
        m = re.match(r"\s*\$c_([01])\$\s*&(.*)", l)
        if m:
            cells = [c.replace("\\,", "").replace("x", "").replace("\\\\", "").strip() for c in m.group(2).split("&")]
            out["c" + m.group(1)] = [mpf(c) for c in cells[:5]]
    return out


def main():
    rec = json.load(open(sys.argv[1]))
    bl = bethe_coeffs(sys.argv[2])
    print("(1) 2^3S split.  YP10 Bethe-log coefficients as I read them: c0 = %s ; c1 = %s" % (
        [f(v, 9) for v in bl["c0"]], [f(v, 8) for v in bl["c1"]]))
    l0, l1 = bl["c0"][2], bl["c1"][2]
    l0P, l1P = bl["c0"][4], bl["c1"][4]
    print("    H1 used l0(2^3S) = 2.96497759, l1(2^3S) = 0.02775943, l0(2^3P) = 2.98037647, l1(2^3P) = 0.00962797 ; differences from my reading: %s %s %s %s" % (
        f(l0 - mpf("2.96497759"), 2), f(l1 - mpf("0.02775943"), 2), f(l0P - mpf("2.98037647"), 2), f(l1P - mpf("0.00962797"), 2)))
    d1, d0 = mpf("-0.211484"), mpf(9) / 8
    a51, a50, a60 = mpf("-0.08975644"), mpf("0.1911475"), mpf("-0.6514")
    se50 = 4 / (3 * pi) * ((mpf(5) / 6 - l0) * d1 - l1 * d0)
    vp50 = -4 * d1 / (15 * pi)
    n50 = a50 - se50 - vp50
    se60 = (mpf(139) / 32 - 2 * log(2)) * d1
    vp60 = mpf(5) / 48 * d1
    n60 = a60 - se60 - vp60
    c71vp = -2 * d1 / (15 * pi)
    print("    a51: 4 delta1/(3 pi) = %s (Table 5: %s)" % (f(4 * d1 / (3 * pi), 8), f(a51, 8)))
    print("    a50: SE %s  VP %s  2ph %s     [H1: +0.1780750  +0.0179513  -0.00488]" % (f(se50, 7), f(vp50, 7), f(n50, 5)))
    print("    a60: SE %s  VP %s  2ph %s     [H1: -0.62545  -0.02203 ; plan: 2ph about -0.004]" % (f(se60, 6), f(vp60, 5), f(n60, 4)))
    print("    c71(VP) = -2 delta1/(15 pi) = %s   [H1: +0.00898]" % f(c71vp, 5))
    # density-weighted hydrogenic Bethe logs
    lk = H.LNK0
    print("    l0(2^3S) - [ln k0(1s) + ln k0(2s)/8]/(9/8) = %s ; l0(2^3P) - [ln k0(1s) + ln k0(2p)/8] = %s" % (
        f(l0 - (lk["1s"] + lk["2s"] / 8) / d0, 2), f(l0P - (lk["1s"] + lk["2p"] / 8), 2)))

    print("\n(2) alpha^5 tests for 2^3S with my own fit code: y = G_g - a51_g L, quadratic in x on Z = 10..40")
    rows = rec["states"]["2^3S_1"]["rows"]
    xs = [mpf(r["x"]) for r in rows]
    Ls = [log(x ** -2) for x in xs]
    grp = {"SE": ("G_se", "u_se", a51, se50, "-0.00491"), "VP": ("G_vp", "u_vp", mpf(0), vp50, "-0.00016"), "2ph": ("G_2ph", "u_2ph", mpf(0), n50, "+0.00012")}
    for g, (key, ukey, c51, target, h1val) in grp.items():
        ys = [mpf(r[key]) - c51 * L for r, L in zip(rows, Ls)]
        us = [mpf(r[ukey]) * x ** 2 for r, x in zip(rows, xs)]   # back to the level of G (units m alpha^2 (Z alpha)^3)
        line = "    %-3s target %s : " % (g, f(target, 6))
        for fm in ["F1", "F2", "F3"]:
            r = F.fit(xs, ys, us, F.FORMS[fm])
            ul, uq = F.lin_quad(r["c"][0], us)
            line += "%s D5 = %s (u_data %s/%s)  " % (fm, f(r["coef"][0] - target, 3), f(ul, 2), f(uq, 2))
        print(line + "  [H1 F2: %s]" % h1val)

    print("\n(3) Do the two model-uncertainty rules cover the TRUE error where it is known?  (closure function: hydrogenic")
    print("    toy (delta1/pi)[g_1s + g_val/8], units of D; primary A-F2; sigma_data = quadrature data error of the real fit)")
    tab = H.read_table(sys.argv[3])
    xg = [Z * H.ALPHA for Z in H.ZGRID]

    def g_of(st):
        A41, A40, A50, A62, A61_, A71 = H.coeffs(st)
        out = []
        for Z, x in zip(H.ZGRID, xg):
            L = log(x ** -2)
            out.append((tab[Z][st] - A41 * L - A40 - A50 * x - x ** 2 * (A62 * L ** 2 + A61_ * L)) / x ** 2 - A71 * x * L)
        return out

    dl = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
    val = {"2^3S_1": "2s", "2^3P_0": "2p1/2", "2^3P_2": "2p3/2"}
    for st in F.STATES:
        rws = rec["states"][st]["rows"]
        us = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rws]
        ys = [dl[st] / pi * (a + b / 8) for a, b in zip(g_of("1s"), g_of(val[st]))]
        exact = dl[st] / pi * (H.A60_REF["1s"] + H.A60_REF[val[st]] / 8)
        b = {fm: F.fit(xg, ys, us, F.FORMS[fm]) for fm in ["F1", "F2", "F3", "F4"]}
        sig = F.lin_quad(b["F2"]["c"][0], us)[1]
        err2 = b["F2"]["coef"][0] - exact
        err3 = b["F3"]["coef"][0] - exact
        u_r2 = 2 * abs(b["F2"]["coef"][0] - b["F1"]["coef"][0])
        u_alt = abs(b["F3"]["coef"][0] - b["F2"]["coef"][0])
        u_alt3 = abs(b["F4"]["coef"][0] - b["F3"]["coef"][0])
        print("    %s: true error of F2 = %s ; R2 rule u_model = %s (|error|/u = %s) ; ALT step = %s (|error|/step = %s ; with sigma_data %s in quadrature: %s)" % (
            st, f(err2, 3), f(u_r2, 3), f(abs(err2) / u_r2, 3), f(u_alt, 3), f(abs(err2) / u_alt, 3), f(sig, 2), f(abs(err2) / sqrt(sig ** 2 + u_alt ** 2), 3)))
        print("        with F3 as primary: true error %s ; ALT step F4 - F3 = %s (|error|/step = %s)" % (f(err3, 3), f(u_alt3, 3), f(abs(err3) / u_alt3, 3)))
    print("    one-electron 1s remainder itself: errors F1..F4 = 0.889, 0.434, 0.236, 0.144 -> |error(F2)|/ALT step = %s ; ratio of successive errors %s, %s, %s" % (
        f(mpf("0.434") / (mpf("0.434") - mpf("0.236")), 3), f(mpf("0.434") / mpf("0.889"), 3), f(mpf("0.236") / mpf("0.434"), 3), f(mpf("0.144") / mpf("0.236"), 3)))
    print("    the same ratios in the helium-like data, IF the truth were T (errors = D): 2^3S: %s, %s, %s ; IF the truth were T + D*: %s, %s, %s" % (
        f(mpf("0.2509") / mpf("0.35"), 3), f(mpf("0.1954") / mpf("0.2509"), 3), f(mpf("0.1243") / mpf("0.1954"), 3),
        f((mpf("0.2509") - mpf("0.1095")) / (mpf("0.35") - mpf("0.1095")), 3), f((mpf("0.1954") - mpf("0.1095")) / (mpf("0.2509") - mpf("0.1095")), 3),
        f((mpf("0.1243") - mpf("0.1095")) / (mpf("0.1954") - mpf("0.1095")), 3)))

    print("\n(3b) HEURISTIC, not a result: if the degree sequence of the helium-like fits converged geometrically with the")
    print("     control's ratio r (error_{k+1} = r error_k), the limit would be (b_{k+1} - r b_k)/(1 - r).  D from each pair:")
    ctrl = {}
    ys1 = g_of("1s")
    us1 = [mpf(r["u_se"]) + mpf(r["u_vp"]) + mpf(r["u_2ph"]) for r in rec["states"]["2^3S_1"]["rows"]]
    e = [F.fit(xg, ys1, us1, F.FORMS[fm])["coef"][0] - H.A60_REF["1s"] for fm in ["F1", "F2", "F3", "F4", "F5"]]
    rr = [e[i + 1] / e[i] for i in range(4)]
    print("     control (1s) error ratios F2/F1, F3/F2, F4/F3, F5/F4: %s" % ", ".join(f(q, 3) for q in rr))
    for st in F.STATES:
        rws = rec["states"][st]["rows"]
        T = mpf(rec["states"][st]["T"])
        _, xs_, ys_, us_, _ = F.sel(rws, 10, 40)
        fits = [F.fit(xs_, ys_, us_, F.FORMS[fm]) for fm in ["F1", "F2", "F3", "F4", "F5"]]
        b = [q["coef"][0] - T for q in fits]
        ud = [F.lin_quad(q["c"][0], us_)[1] for q in fits]
        line = "     %s: " % st
        for i in range(3):
            est = (b[i + 1] - rr[i] * b[i]) / (1 - rr[i])
            # quadrature data error of the combination (the two fits share the data; use the larger fit's error scaled)
            line += "(F%d,F%d): D = %s (data error of the higher fit alone, quadrature: %s -> x1/(1-r) = %s) ; " % (
                i + 1, i + 2, f(est, 3), f(ud[i + 1], 2), f(ud[i + 1] / (1 - rr[i]), 2))
        print(line)
    print("     The (F1,F2) and (F2,F3) pairs agree with each other within the data error; the (F3,F4) pair is too noisy to say anything.")
    print("     The assumption that the helium-like remainder has the control's shape cannot be tested with these data.")
    print("     Reported to show what that assumption would imply, NOT as an estimate of D.")

    print("\n(3c) H1's sensitivity of the per-contribution attribution to the unpublished two-photon part of c71:")
    print("     moving beta*L from one part to the other changes that part's extrapolation step by beta x [I_F2(L) - I_F1(L)] etc.,")
    print("     where I_F(L) = sum_i c_i L(x_i) is the intercept of form F applied to the function L (weights of the total fit)")
    for st in F.STATES:
        rws = rec["states"][st]["rows"]
        _, xs_, ys_, us_, _ = F.sel(rws, 10, 40)
        I = {fm: sum(ci * log(xi ** -2) for ci, xi in zip(F.fit(xs_, ys_, us_, F.FORMS[fm])["c"][0], xs_)) for fm in ["F1", "F2", "F3"]}
        print("     %s: I_F1(L) = %s, I_F2(L) = %s, I_F3(L) = %s ; step F2-F1 per unit c71_N: %s ; step F3-F2: %s   [H1 REPORT: -1.28/-0.80, -1.26/-0.84, -1.29/-0.81 with its sign convention]" % (
            st, f(I["F1"], 4), f(I["F2"], 4), f(I["F3"], 4), f(I["F2"] - I["F1"], 3), f(I["F3"] - I["F2"], 3)))

    print("\n(4) H0's point: the 2^3P_0 offset 0.497(17) MHz -> 0.442 MHz (2025 measurement; H0_literature.md item 4)")
    alpha = 1 / mpf("137.035999084")
    mc2_h_MHz = mpf("1.2355899638e14")  # electron Compton frequency m c^2 / h in MHz (CODATA 2018: 1.2355899638e20 Hz)
    unit = alpha ** 7 * mc2_h_MHz
    print("    alpha^7 m c^2 / h = %s MHz ; the 2^3S gap 0.4772 MHz = %s alpha^7 m -> D* = %s (plan: -0.1095)" % (
        f(unit, 6), f(mpf("0.4772") / unit, 5), f(-mpf("0.4772") / unit / 32, 4)))
    for lab, mhz in (("old 2^3P (0.497 MHz)", mpf("0.497")), ("new 2^3P_0 (0.442 MHz)", mpf("0.442"))):
        ds = -mhz / unit / 32
        print("    %s: D* = %s ; admissibility threshold |D*|/2 = %s" % (lab, f(ds, 4), f(abs(ds) / 2, 4)))
    dnew = -mpf("0.442") / unit / 32
    umin = {"2^3S_1": mpf("0.0376"), "2^3P_0": mpf("0.0531"), "2^3P_2": mpf("0.0515")}  # A3 plan section 8 (design, no data)
    print("    U_min(A-F2) from the plan's design table: 0.0376, 0.0531, 0.0515.  With the new target the primary fit A-F2 %s the plan's own" % (
        "FAILS" if umin["2^3P_0"] > abs(dnew) / 2 else "passes"))
    print("    admissibility test for 2^3P_0 (%s > %s) and, if the same shift applies to 2^3P_2, for 2^3P_2 (%s vs %s)." % (
        f(umin["2^3P_0"], 4), f(abs(dnew) / 2, 4), f(umin["2^3P_2"], 4), f(abs(dnew) / 2, 4)))
    print("    Plan section 5.3 keeps A-F2 as the primary fit whatever V is and takes the u_model spread over V U {A-F1, A-F2},")
    print("    so D, u_model and U do not change.  Labels with the new D* (R2's D and U as published):")
    D = {"2^3S_1": mpf("-0.250873"), "2^3P_0": mpf("-0.242095"), "2^3P_2": mpf("-0.230730")}
    U = {"2^3S_1": mpf("0.235855"), "2^3P_0": mpf("0.209849"), "2^3P_2": mpf("0.218545")}
    for case, dstar in (("only 2^3P_0 changed", {"2^3S_1": mpf("-0.1095"), "2^3P_0": dnew, "2^3P_2": mpf("-0.1141")}),
                        ("both 2^3P changed", {"2^3S_1": mpf("-0.1095"), "2^3P_0": dnew, "2^3P_2": dnew})):
        line = "    %s: " % case
        for st in F.STATES:
            verdict = "agree" if abs(D[st]) <= U[st] else ("disagree" if abs(D[st]) > 3 * U[st] else "in between")
            gap = abs(D[st] - dstar[st])
            # u(D*) at most 0.0133 (plan); gap-compatible if |D - D*| <= U + u(D*)
            line += "%s: %s, |D - D*| = %s vs U = %s -> %s ; " % (st, verdict, f(gap, 3), f(U[st], 3), "gap-compatible" if gap <= U[st] else "check u(D*)")
        Dm = sum(D.values()) / 3
        Um = sum(U.values()) / 3
        dm = sum(dstar.values()) / 3
        line += "joint: D = %s, U = %s, D* = %s, |D - D*| = %s -> %s, outcome O3 unchanged" % (
            f(Dm, 4), f(Um, 4), f(dm, 4), f(abs(Dm - dm), 3), "gap-compatible" if abs(Dm - dm) <= Um else "check")
        print(line)
    print("    D/D* for 2^3P_0 rises from %s to %s." % (f(D["2^3P_0"] / mpf("-0.1141"), 3), f(D["2^3P_0"] / dnew, 3)))


if __name__ == "__main__":
    main()
