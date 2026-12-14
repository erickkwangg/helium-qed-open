"""RV1 area C: how well is a60 known?

YPP22a Table 5 prints a60 to four decimals with no uncertainty and says it was
"obtained in Ref. [yerokhin:10:helike]" (YP10, arXiv:1001.0406) and re-evaluated
"to exclude the two-loop contribution".  YP10 Table `tab:E6` prints the m alpha^6
correction E6(nlog)/Z^6 for Z = 2..12 and FITTED 1/Z-expansion coefficients
c1..c4 (c0 is analytic).  This script

 (a) checks a60 = c2(YP10) - [B40(1s) + B40(2l_j)/8]/pi^2  (the two-loop part),
 (b) refits YP10's own table with 1/Z polynomials of several lengths to see how
     stable the fitted c2 is (the truncation error of a fit is not its rounding),
 (c) propagates a shift of a60 to the intercept of the H-B fits:  G_nlog -> G_nlog + d/x,
     d = a60(true) - a60(printed), bias(b0) = d * sum_i c_i / x_i  (from rv1c_fits.py: 15.0 for A-F2).

Estimates only; exploratory (D-004).
Run:  python -I rv1c_a60.py /tmp/rv1-src/1001.0406v2/x/helike8.tex
"""
import re
import sys
from mpmath import mp, mpf, matrix, pi, zeta, log, nstr

mp.dps = 40


def parse_cell(c):
    c = c.replace("\\,", "").replace(" ", "").replace("x", "")
    m = re.fullmatch(r"(-?\d+\.\d+)(?:\((\d+)\))?", c)
    val = mpf(m.group(1))
    nd = len(m.group(1).split(".")[1])
    u = mpf(m.group(2)) * mpf(10) ** (-nd) if m.group(2) else mpf(5) * mpf(10) ** (-nd - 1)
    return val, u


def main():
    lines = open(sys.argv[1], encoding="utf-8", errors="replace").read().split("\n")
    i0 = next(i for i, l in enumerate(lines) if "\\label{tab:E6}" in l)
    i1 = next(i for i in range(i0, len(lines)) if "\\cE^{(6)}_{\\infty}({\\rm nlog})/Z^6" in lines[i])
    rows = {}
    coef = {}
    for l in lines[i1 + 1:]:
        s = l.strip()
        if "\\end{tabular}" in s:
            break
        cells = [c.strip() for c in re.sub(r"\\\\.*$", "", s).split("&")]
        if re.fullmatch(r"\d+", cells[0]):
            rows[int(cells[0])] = cells[1:]
        m = re.match(r"\$c_\{\s*(-?\d)\}\$", cells[0])
        if m:
            coef[int(m.group(1))] = cells[1:]
    # columns: 1^1S, 2^1S, 2^3S, 2^1P_1, 2^3P_0, 2^3P_1, 2^3P_2
    col = {"2^3S_1": 2, "2^3P_0": 4, "2^3P_2": 6}
    c0 = {"2^3S_1": mpf(-85) / 1024, "2^3P_0": mpf(-85) / 1024, "2^3P_2": mpf(-65) / 1024}
    a60_print = {"2^3S_1": mpf("-0.6514"), "2^3P_0": mpf("-0.6796"), "2^3P_2": mpf("-0.2117")}
    # two-loop hydrogenic B40: nS, and the anomalous-moment parts for P states
    # CODATA form: B40(nS) = 3 pi^2/2 ln2 - 10 pi^2/27 - 2179/648 - 9/4 zeta(3) = +0.538941
    B40_S = 3 * pi**2 / 2 * log(2) - 10 * pi**2 / 27 - mpf(2179) / 648 - mpf(9) / 4 * zeta(3)
    kappa2 = mpf(197) / 144 + pi**2 / 12 - pi**2 / 2 * log(2) + mpf(3) / 4 * zeta(3)  # (alpha/pi)^2 coefficient of a_e
    B40 = {"2^3S_1": B40_S * (1 + mpf(1) / 8), "2^3P_0": B40_S + (-kappa2 / 3) / 8, "2^3P_2": B40_S + (kappa2 / 6) / 8}
    print("B40(nS) = %s ; two-loop a_e coefficient = %s" % (nstr(B40_S, 10), nstr(kappa2, 10)))
    bias_per_unit = {"A-F1": mpf("8.652"), "A-F2": mpf("14.99"), "A-F3": mpf("21.34"), "A-G2": mpf("12.9")}  # 2^3S; see rv1c_fits_output.txt section 3
    for st in ["2^3S_1", "2^3P_0", "2^3P_2"]:
        j = col[st]
        c1p = parse_cell(coef[1][j])[0]
        c2p = parse_cell(coef[2][j])[0]
        c3p = parse_cell(coef[3][j])[0]
        c4p = parse_cell(coef[4][j])[0]
        twoloop = B40[st] / pi**2
        print("\n%s: YP10 printed c1 = %s, c2 = %s, c3 = %s, c4 = %s" % (st, nstr(c1p, 9), nstr(c2p, 5), nstr(c3p, 5), nstr(c4p, 5)))
        print("   (a) c2 - two-loop = %s ; YPP22a a60 = %s ; difference = %s" % (
            nstr(c2p - twoloop, 6), nstr(a60_print[st], 5), nstr(c2p - twoloop - a60_print[st], 3)))
        Zs = sorted(rows)
        data = [(Z,) + parse_cell(rows[Z][j]) for Z in Zs]
        # how well do the printed coefficients reproduce the table?
        worst = max(abs(c0[st] + c1p / Z + c2p / Z**2 + c3p / Z**3 + c4p / Z**4 - v) for Z, v, u in data)
        print("   printed c0..c4 reproduce the table to %s (table uncertainty %s)" % (nstr(worst, 3), nstr(data[0][2], 2)))
        # (b) refits: y = Z^2 [E/Z^6 - c0 - c1/Z] = c2 + c3/Z + ... ; c1 fixed at the printed value or free
        print("   (b) refits of YP10's table (unweighted and weighted agree to the digits shown; weights 1/u^2):")
        for zmin in (2, 3, 4):
            for c1free in (False, True):
                line = "      Z >= %d, c1 %s: " % (zmin, "free " if c1free else "fixed")
                for K in (3, 4, 5, 6, 7):  # highest power 1/Z^K
                    pts = [(Z, v, u) for Z, v, u in data if Z >= zmin]
                    powers = list(range(1 if c1free else 2, K + 1))
                    if len(pts) - len(powers) < 1:
                        continue
                    A = matrix(len(pts), len(powers))
                    b = matrix(len(pts), 1)
                    for i, (Z, v, u) in enumerate(pts):
                        rhs = v - c0[st] - (0 if c1free else c1p / Z)
                        for q, pw in enumerate(powers):
                            A[i, q] = mpf(Z) ** (-pw) / u
                        b[i] = rhs / u
                    sol = (A.T * A) ** -1 * (A.T * b)
                    c2 = sol[powers.index(2)]
                    chi2 = sum(((A * sol - b)[i]) ** 2 for i in range(len(pts)))
                    line += "K=%d: c2 = %s (chi2/dof %s/%d)  " % (K, nstr(c2, 5), nstr(chi2, 2), len(pts) - len(powers))
                print(line)
        print("   (c) bias of the H-B intercept for a shift d of a60: A-F1 %s d, A-F2 %s d, A-F3 %s d  (so d = -0.0167 gives -0.25 in A-F2)" % (
            nstr(bias_per_unit["A-F1"], 3), nstr(bias_per_unit["A-F2"], 3), nstr(bias_per_unit["A-F3"], 3)))


if __name__ == "__main__":
    main()
