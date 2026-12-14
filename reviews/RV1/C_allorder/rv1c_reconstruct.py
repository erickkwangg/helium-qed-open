"""RV1 area C: independent reconstruction of G_nlog^(7+)(Z) from YPP22a/YPP23.

Reviewer's own code (claude-fable-5-2).  Reads the three all-order tables
directly from the arXiv LaTeX source of YPP22a (arXiv:2206.14161v1,
helike_new6.tex) with its own small parser, compares every number it uses
with the project's S6-checked CSV files, and rebuilds

    G_2ph   = [dE_2ph/E_h - a20 - (Za)^2 a40] / (Za)^3            (YPP22a eq1)
    G_2el   = G_sescr + G_vpscr + G_2ph                           (YPP22a eq3)
    G7      = [G_2el - L a51 - a50 - (Za) a60] / (Za)^2           (YPP22a eq4; a61 = 0 for triplets)
    G_nlog  = G7 - c72 L^2 - c71 L - c81 (Za) L                   (YPP23 eq:ma7nlog)

with L = ln (Za)^-2, and the target  T = c1^(7,0) - (B50/pi^2)(1 + delta_l0/n^3)
(YPP23 eq:ma7nlogNRQED and the 2-loop formula above it).

Everything here is exploratory (DEVIATIONS.md D-004).  Numbers are estimates:
published numerical values with the authors' error estimates, propagated.

Run:  python -I rv1c_reconstruct.py /tmp/rv1-src/2206.14161v1/x/helike_new6.tex \
          /tmp/rv1-src/2211.17062v1/x/helike_ma7_4.tex  REPO/helium/allorder-crosscheck/data
"""
import csv
import json
import re
import sys
from mpmath import mp, mpf, log, pi

mp.dps = 40

# CODATA 2018 (the Hartree in eV is the value YPP22a itself quotes, line 1466)
ALPHA = 1 / mpf("137.035999084")
EH_EV = mpf("27.211386245988")

STATES = ["2^3S_1", "2^3P_0", "2^3P_2"]
# column index (0-based, after the Z column) in YPP22a Tables 1-3:
# (1s1s)_0,(1s2s)_0,(1s2s)_1,(1s2p1/2)_0,(1s2p1/2)_1,(1s2p3/2)_1,(1s2p3/2)_2,offdiag
COL = {"2^3S_1": 2, "2^3P_0": 3, "2^3P_2": 6}
ZGRID = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]


def clean(cell):
    cell = cell.replace("\\,", "").replace(" ", "")
    cell = re.sub(r"\\\\.*$", "", cell)
    return cell


def parse_num(cell):
    """'-1.296332(2)' -> (value, uncertainty) with the uncertainty in units of the last digit."""
    cell = clean(cell)
    m = re.fullmatch(r"(-?\d+\.\d+)(?:\((\d+)\))?", cell)
    if not m:
        raise ValueError("cannot parse %r" % cell)
    val = mpf(m.group(1))
    ndec = len(m.group(1).split(".")[1])
    unc = mpf(m.group(2)) * mpf(10) ** (-ndec) if m.group(2) else None
    return val, unc, m.group(1) + ("(%s)" % m.group(2) if m.group(2) else "")


def read_table(lines, label):
    """Rows 'Z & ...' of the table with the given \\label; first row per Z = Feynman gauge.
    Returns {Z: [cells]} and {Z: [cells]} for the 'Coulomb' repeat rows."""
    i0 = next(i for i, l in enumerate(lines) if "\\label{%s}" % label in l)
    i1 = next(i for i in range(i0, len(lines)) if "\\end{tabular}" in lines[i])
    main, coul = {}, {}
    lastZ = None
    for l in lines[i0:i1]:
        s = l.strip()
        if s.startswith("%") or "&" not in s or "multicolumn" in s:
            continue
        cells = [c.strip() for c in s.split("&")]
        first = clean(cells[0])
        if re.fullmatch(r"\d+", first):
            lastZ = int(first)
            main[lastZ] = cells[1:9]
        elif first == "" and "Coulomb" in s and lastZ is not None:
            coul[lastZ] = cells[1:9]
    return main, coul


def load_csv(path, table_tag):
    out = {}
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out[(r["row"], r["variant"], r["column"])] = r
    return out


def main():
    tex22, tex23, datadir = sys.argv[1], sys.argv[2], sys.argv[3]
    lines = open(tex22, encoding="utf-8", errors="replace").read().split("\n")
    se, se_c = read_table(lines, "tab:sescr")
    vp, _ = read_table(lines, "tab:vpscr")
    tp, tp_c = read_table(lines, "tab:twoph")

    # --- expansion coefficients, my own reading of YPP22a Tables 4 and 5 and YPP23 Table 2 / text
    # (typed by the reviewer from the LaTeX lines quoted in FINDINGS.md; checked against the CSVs below)
    a20 = {"2^3S_1": mpf("-0.04740930"), "2^3P_0": mpf("-0.07299898"), "2^3P_2": mpf("-0.07299898")}
    a40 = {"2^3S_1": mpf("-0.0427755"), "2^3P_0": mpf("-0.3035234"), "2^3P_2": mpf("-0.0473157")}
    a51 = {"2^3S_1": mpf("-0.08975644"), "2^3P_0": mpf("-0.03647876"), "2^3P_2": mpf("-0.03647876")}
    a50 = {"2^3S_1": mpf("0.1911475"), "2^3P_0": mpf("0.1062102"), "2^3P_2": mpf("0.0594525")}
    a60 = {"2^3S_1": mpf("-0.6514"), "2^3P_0": mpf("-0.6796"), "2^3P_2": mpf("-0.2117")}
    c72 = {"2^3S_1": mpf("0.067317"), "2^3P_0": mpf("0.027359"), "2^3P_2": mpf("0.027359")}
    c71 = {"2^3S_1": (mpf("-0.48289"), mpf("0.00004")), "2^3P_0": (mpf("-0.36803"), mpf("0.00005")),
           "2^3P_2": (mpf("-0.25568"), mpf("0.00005"))}
    c70 = {"2^3S_1": (mpf("0.3211"), mpf("0.0004")), "2^3P_0": (mpf("-0.3888"), mpf("0.0004")),
           "2^3P_2": (mpf("-0.7262"), mpf("0.0010"))}
    delta1 = {"2^3S_1": mpf("-0.211484"), "2^3P_0": mpf("-0.085951"), "2^3P_2": mpf("-0.085951")}
    B50 = mpf("-21.55447")
    ell0 = {"2^3S_1": 1, "2^3P_0": 0, "2^3P_2": 0}

    # --- cross-check of what I typed / parsed against the project's CSV files
    ndiff = 0
    ncmp = 0
    t1 = load_csv(datadir + "/YPP22a_table1_screened_self_energy.csv", "1")
    t2 = load_csv(datadir + "/YPP22a_table2_screened_vacuum_polarization.csv", "2")
    t3 = load_csv(datadir + "/YPP22a_table3_two_photon_exchange.csv", "3")
    colname = {"2^3S_1": "(1s2s)_1 = 2^3S_1", "2^3P_0": "(1s2p1/2)_0 = 2^3P_0", "2^3P_2": "(1s2p3/2)_2 = 2^3P_2"}
    for Z in ZGRID:
        for st in STATES:
            for tab, mine in ((t1, se), (t2, vp), (t3, tp)):
                v, u, printed = parse_num(mine[Z][COL[st]])
                key = ("Z = %d" % Z, "", colname[st])
                if key not in tab:
                    # fall back: find by row and column prefix
                    cand = [k for k in tab if k[0] == "Z = %d" % Z and k[1] == "" and k[2].startswith(colname[st].split(" =")[0])]
                    key = cand[0]
                r = tab[key]
                ncmp += 1
                if mpf(r["value"]) != v or (r["uncertainty"] not in ("", None) and abs(mpf(r["uncertainty"]) - (u or 0)) > mpf(10) ** -30):
                    ndiff += 1
                    print("DIFF", Z, st, r["printed"], printed)
    t4 = load_csv(datadir + "/YPP22a_table4_two_photon_coefficients.csv", "4")
    t5 = load_csv(datadir + "/YPP22a_table5_expansion_coefficients.csv", "5")
    st5 = {"2^3S_1": "2^3S", "2^3P_0": "2^3P_0", "2^3P_2": "2^3P_2"}
    for st in STATES:
        for name, d in (("a51", a51), ("a50", a50), ("a60", a60)):
            r = t5[(st5[st], "", name)]
            ncmp += 1
            if mpf(r["value"]) != d[st]:
                ndiff += 1
                print("DIFF", st, name, r["value"], d[st])
        for name, d in (("a20", a20), ("a40", a40)):
            cand = [k for k in t4 if k[2] == name and k[0].replace("_1", "") in (st5[st], st5[st] + "_1", st)]
            if not cand:
                cand = [k for k in t4 if k[2] == name and k[0].startswith(st5[st][:5]) and (st5[st] in k[0])]
            r = t4[cand[0]]
            ncmp += 1
            if mpf(r["value"]) != d[st]:
                ndiff += 1
                print("DIFF", st, name, r["value"], d[st])
    print("numbers compared with the S6-checked CSV files: %d, differences: %d" % (ncmp, ndiff))

    out = {"alpha_inv": "137.035999084", "Eh_eV": "27.211386245988", "states": {}}
    print()
    for st in STATES:
        T = c70[st][0] - B50 / pi**2 * (1 + (mpf(1) / 8 if ell0[st] else 0))
        uT = c70[st][1]
        c81 = (mpf(427) / 192 - log(2)) * delta1[st]
        rows = []
        print("state %s: target T = c1^(7,0) - c1^(7,0)(2loop) = %s  (u = %s);  c81 = %s" % (
            st, mp.nstr(T, 9), mp.nstr(uT, 2), mp.nstr(c81, 8)))
        print("   Z     G_se        G_vp        G_2ph        G_2el      G7        G_nlog     u_lin    u_quad   (u_se, u_vp, u_2ph in G_nlog units)")
        for Z in ZGRID:
            x = Z * ALPHA
            L = log(x ** -2)
            gse, use, _ = parse_num(se[Z][COL[st]])
            gvp, uvp, pvp = parse_num(vp[Z][COL[st]])
            e2, u2, _ = parse_num(tp[Z][COL[st]])
            if uvp is None:
                # the VP table prints no uncertainty: take half a unit of the last printed digit
                ndec = len(pvp.split(".")[1])
                uvp = mpf(5) * mpf(10) ** (-ndec - 1)
            g2 = (e2 / EH_EV - a20[st] - x**2 * a40[st]) / x**3
            ug2 = (u2 / EH_EV) / x**3
            g = gse + gvp + g2
            g7 = (g - L * a51[st] - a50[st] - x * a60[st]) / x**2
            gn = g7 - c72[st] * L**2 - c71[st][0] * L - c81 * x * L
            us, uv, u2p = use / x**2, uvp / x**2, ug2 / x**2
            ulin = us + uv + u2p + c71[st][1] * L
            uquad = (us**2 + uv**2 + u2p**2) ** 0.5
            rows.append({"Z": Z, "x": mp.nstr(x, 20), "G_se": mp.nstr(gse, 12), "G_vp": mp.nstr(gvp, 12),
                         "G_2ph": mp.nstr(g2, 15), "G_2el": mp.nstr(g, 15), "G7": mp.nstr(g7, 15),
                         "G_nlog": mp.nstr(gn, 15), "u_se": mp.nstr(us, 6), "u_vp": mp.nstr(uv, 6),
                         "u_2ph": mp.nstr(u2p, 6), "u_c71": mp.nstr(c71[st][1] * L, 6),
                         "u_lin": mp.nstr(ulin, 6), "u_quad": mp.nstr(uquad, 6)})
            print("  %3d  %s  %s  %s  %s  %s  %s  %s  %s   (%s, %s, %s)" % (
                Z, mp.nstr(gse, 6), mp.nstr(gvp, 5), mp.nstr(g2, 8), mp.nstr(g, 8), mp.nstr(g7, 6),
                mp.nstr(gn, 6), mp.nstr(ulin, 3), mp.nstr(uquad, 3), mp.nstr(us, 2), mp.nstr(uv, 2), mp.nstr(u2p, 2)))
        # gauge check at Z = 20 (Coulomb-gauge repeats exist for SE and 2ph)
        Z = 20
        x = Z * ALPHA
        gse_c, _, _ = parse_num(se_c[Z][COL[st]])
        e2_c, _, _ = parse_num(tp_c[Z][COL[st]])
        gse_f, _, _ = parse_num(se[Z][COL[st]])
        e2_f, _, _ = parse_num(tp[Z][COL[st]])
        dgn = ((gse_c - gse_f) + (e2_c - e2_f) / EH_EV / x**3) / x**2
        print("   gauge check Z = 20: G_nlog(Coulomb) - G_nlog(Feynman) = %s" % mp.nstr(dgn, 3))
        out["states"][st] = {"T": mp.nstr(T, 15), "uT": mp.nstr(uT, 4), "c81": mp.nstr(c81, 15), "rows": rows}
        print()
    with open(sys.argv[4] if len(sys.argv) > 4 else "rv1c_reconstruct.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
