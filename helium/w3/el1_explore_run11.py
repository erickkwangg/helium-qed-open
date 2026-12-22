#!/usr/bin/env python3
"""W3 run 11 (E_L1 of 2^3S): tables of the rows of rule E1a, made AFTER the rule was applied and its value compared.
Exploratory: nothing here changes the value or its u. Every number is an estimate.

    python helium/w3/el1_explore_run11.py        # writes helium/w3/el1_explore_run11.txt

1. E0(K) of every pair of the rule.   2. Every form of the rule (and a few more) on every pair.
3. The coefficients of the fits of the value's row (p, t of x ln K, q, m), from a least-squares fit typed here
   and checked against the rule's fit.   4. E0(K) - est: what the fit had to find.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_estimator_test as et  # noqa: E402
import el1_pwf  # noqa: E402
import el1_rule as R  # noqa: E402

FORMS = (("G9", "PW", "rule"), ("G10", "PW", "rule"), ("hi", "PW", "rule"), ("M", "PW", "rule"), ("G9", "LW", "rule"),
         ("G9", "QW", "rule"), ("G9", "P", "own"), ("G10", "P", "own"), ("G9", "L", "own"), ("G9", "N", "own"),
         ("G9", "NW", "rule"), ("G10", "LW", "rule"))


def coefficients(Ks, y, form):
    """The fit of et.fit with every coefficient named."""
    Ks, y = np.asarray(Ks, float), np.asarray(y, float)
    x = Ks ** -0.5
    cols, names = [np.ones_like(x), -x, -x**2], ["E", "p", "q"]
    if form[0] in "LN":
        cols.append(-x**2 * np.log(Ks)), names.append("s")
    if form[0] == "Q":
        cols.append(-x**3), names.append("r")
    if form.endswith("W"):
        cols.append(Ks / 1000.0), names.append("m")
    if form[0] in "PN":
        cols.append(-x * np.log(Ks)), names.append("t")
    coef = np.linalg.lstsq(np.stack(cols, axis=1), y, rcond=None)[0]
    assert abs(coef[0] - et.fit(Ks, y, form)[0]) < 1e-9
    return dict(zip(names, (float(v) for v in coef)))


def split_table(pwf, ver, c):
    """5. The 3P step 369 -> 772 taken apart, on exploratory rows made after the comparison (el1_explore_rows/;
    Omega_S = 6, S side at order 10): one of the three changes at a time, against the 369-function pair."""
    D = HERE / "el1_explore_rows"
    ref = R.make_pair(pwf["S6_P4_low_b4_so10"], ver["S6_P4_low_b4_o6_gl5"])
    cc = dict(c, A1=el1_pwf.own_a1(6))
    Ks = (300, 1000, 2000, 3000)
    L = ["", "5. The 3P step taken apart (exploratory rows at Omega_S = 6, S side at order 10; own A_1 in E0(K))",
         "%-34s %5s" % ("3P family", "N_P") + "".join("%12s" % ("E0(%g)" % K) for K in Ks) + "%12s%12s" % ("PW/G9", "P/G9*")]

    def line(name, pair):
        return ("%-34s %5d" % (name, pair[0]["N_P"]) + "".join("%12.5f" % R.e0(pair, K, cc) for K in Ks)
                + "%12.5f%12.5f" % (R.est(pair, c)[0], R.est(pair, c, "G9", "P", "own")[0]))
    L.append(line("369 functions (the reference)", ref))
    for tag, name in (("S6_P4_low_b4_x2", "ladder to 20480"), ("S6_P4_low_b6", "(4, 4) set to 6"), ("S6_P6_low_b4", "Omega_P = 6")):
        fp, fv = D / ("pwf_%s_so10.json" % tag), D / ("ver_%s_o6_gl5.json" % tag)
        if fp.exists() and fv.exists():
            L.append(line(name, R.make_pair(json.loads(fp.read_text()), json.loads(fv.read_text()))))
        else:
            L.append("%-34s (row not computed)" % name)
    return L


def main():
    pwf = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "el1_pwf_rows").glob("*.json"))}
    ver = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "el1_ver_rows").glob("*.json"))}
    c, _ = R.load_constants()
    P = {k: R.make_pair(pwf[a], ver[b]) for k, (a, b) in R.PAIRS.items()}
    Ks = [30, 50, 70] + R.GRIDS["G10"]
    L = ["W3 run 11: the rows of rule E1a, after its outcome and its comparison (exploratory; estimates; alpha^7 m)", "",
         "1. E0(K) with rule A1's A_1", "%-30s" % "pair" + "".join("%12g" % K for K in Ks)]
    for k, pair in P.items():
        L.append("%-30s" % k + "".join("%12.5f" % R.e0(pair, K, c) for K in Ks))
    L += ["", "   the same with the row's own A_1 (the slope of the S basis taken out)"]
    for k, pair in P.items():
        cc = dict(c, A1=el1_pwf.own_a1(pair[0]["omega_s"]))
        L.append("%-30s" % k + "".join("%12.5f" % R.e0(pair, K, cc) for K in Ks))
    L += ["", "2. The fitted E of each form on each pair ('own': the row's own A_1 in place of rule A1's)",
          "%-30s" % "pair" + "".join("%13s" % ("%s/%s%s" % (f, g, "*" if a == "own" else "")) for g, f, a in FORMS)]
    for k, pair in P.items():
        L.append("%-30s" % k + "".join("%13.5f" % R.est(pair, c, g, f, a)[0] for g, f, a in FORMS))
    L += ["   (* = own A_1)", "", "3. Coefficients of the fits on the value's row V"]
    for g, f, a in FORMS:
        cc = dict(c, A1=el1_pwf.own_a1(P["V"][0]["omega_s"])) if a == "own" else c
        co = coefficients(R.GRIDS[g], [R.e0(P["V"], K, cc) for K in R.GRIDS[g]], f)
        L.append("   %-12s " % ("%s on %s%s" % (f, g, "*" if a == "own" else "")) + "  ".join("%s = %+.5f" % kv for kv in co.items()))
    value = R.est(P["V"], c)[0]
    cc = dict(c, A1=el1_pwf.own_a1(P["V"][0]["omega_s"]))
    L += ["", "4. E0(K) - est(V) on the value's row with its own A_1 (what the fit has to find; 18e expected +0.19 at",
          "   K = 1000 and +0.11 at K = 3000 from the pointwise difference to the scaled He+ response)",
          "   " + "  ".join("K = %g: %+.4f" % (K, R.e0(P["V"], K, cc) - value) for K in (100, 300, 1000, 3000))]
    L += split_table(pwf, ver, c)
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el1_explore_run11.txt").write_text(text)


if __name__ == "__main__":
    main()
