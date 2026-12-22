#!/usr/bin/env python3
"""W3 run 15, AFTER rule E2P was applied (el2_23P.json) and compared (compare_el2_p_output.txt): where the rule's u
comes from, and rows computed afterwards. EXPLORATORY: nothing here is the rule's value or changes it, and the
lead knows the comparison. Every number is an **estimate**.

    python helium/w3/el2_p_explore_run15.py        # writes helium/w3/el2_p_explore_run15.txt

Rows computed afterwards (el2_p_pl2.py build; not rows of rule E2P):
    S8t_1_1_O5     --omega-s 8 --third 1 1 --omega 5     the three-pair state on the value's family
    S12_O5_cross   --omega-s 12 --omega 5 --cross        the value's state, the family with the other spectator
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_p_pl2 as m  # noqa: E402
import el2_p_rule as rule  # noqa: E402

AFTER = ("S8t_1_1_O5", "S12_O5_cross")
PLAIN = (("L on M", "L", "M"), ("Q on M", "Q", "M"), ("L on hi", "L", "hi"))


def all_forms(row, c):
    forms, dA = rule.variants(row, c)
    for name, form, grid in PLAIN:
        forms[name] = rule.est(row, c, form, grid)
    return forms, dA


def main():
    rows = rule.load_rows()
    c, cu = m.constants()
    stored = json.loads((HERE / "el2_23P.json").read_text())["rule"]
    L = ["W3 run 15, after rule E2P was applied and compared: EXPLORATORY tables (estimates; alpha^7 m)",
         f"rule E2P: value {stored['value']:.4f}, u {stored['u']:.4f}", ""]
    V = rows["S12_O5"]
    L.append("1. E0(K) of the value's row S12_O5 and what the fit LW on G9 leaves")
    fitE, coef, res = rule.fit_row(V, c)
    L.append("   K        " + "".join("%11g" % K for K in rule.GRIDS["G9"]))
    L.append("   E0(K)    " + "".join("%11.4f" % m.e0(V, K, c) for K in rule.GRIDS["G9"]))
    L.append("   residual " + "".join("%11.1e" % v for v in res))
    L.append("   E = %.4f, p = %.3f, q = %.3f, s = %.3f, m = %.5f per 1000" % tuple(coef))
    L += ["", "2. The estimates of each row: rule E2P's seven, then three forms without any shift (not part of u)"]
    names = None
    table = {}
    for name in ("S12_O5", "S12_O4", "S10_O4", "S8t_1_1_O4") + tuple(n for n in AFTER if n in rows):
        forms, dA = all_forms(rows[name], c)
        table[name] = forms
        if names is None:
            names = list(forms)
            L.append("   %-14s" % "row" + "".join("%11s" % n[:10] for n in names) + "   dA (A1), dA (A7), own A_2 - rule A2P's")
        L.append("   %-14s" % name + "".join("%11.4f" % forms[n] for n in names)
                 + "   %+.1e, %+.1e, %+.1e" % (dA["A alone free"], dA["joint fit"], rows[name]["A2_own"] - c["A2"]))
    L += ["", "3. Steps between rows, per form (the second row minus the first)"]
    pairs = [("S12_O4", "S12_O5", "the family, bulk and steep Omega 4 -> 5, at the state Omega = 12"),
             ("S10_O4", "S12_O4", "the state Omega 10 -> 12, on the bulk-4 family (the rule's first state term, halved)"),
             ("S12_O4", "S8t_1_1_O4", "the three-pair state against the standard one, bulk-4 family (the rule's second state term, halved)")]
    if "S8t_1_1_O5" in rows:
        pairs.append(("S12_O5", "S8t_1_1_O5", "the same on the value's family (afterwards)"))
    if "S12_O5_cross" in rows:
        pairs.append(("S12_O5", "S12_O5_cross", "the other spectator at the state Omega = 12 (afterwards; at Omega = 6 the rule has -0.0189)"))
    L.append("   %-28s" % "step" + "".join("%11s" % n[:10] for n in names))
    for a, b, text in pairs:
        L.append("   %-28s" % f"{a} -> {b}" + "".join("%+11.4f" % (table[b][n] - table[a][n]) for n in names) + "   " + text)
    for name in AFTER:
        if name in rows:
            r = rows[name]
            L.append(f"   {name}: {m.describe(r)}; checks 1, 2, 3: " + ", ".join("%.1e" % v for v in m.checks(r))
                     + "; state guards %.1e, %.1e; %.0f s" % (r["A2_own_guards"]["norm_rel"], r["A2_own_guards"]["T_minus_exact"],
                                                           r["seconds_total"]))
    L += ["", "4. The spread of rule E2P's seven estimates, and without A7, per row"]
    for name, forms in table.items():
        seven = [forms[n] for n in names[:7]]
        six = [forms[n] for n in names[:7] if n != "A7"]
        five = [forms[n] for n in names[:5]]
        L.append("   %-14s seven %.4f   without A7 %.4f   the five with the linear term %.4f" % (
            name, max(seven) - min(seven), max(six) - min(six), max(five) - min(five)))
    cal_rule = json.loads((HERE / "el2_estimator_test.json").read_text())
    after = HERE / "el2_estimator_test_after.json"
    L += ["", "5. Term (t) of the rule: the exactly known case, by the size of its remainder (the fitted p of LW on G9);",
          "   the value's row has p = %.2f" % coef[1],
          "   %-6s %10s %12s %10s %10s %10s" % ("lam", "p", "LW on G9", "L on M", "A1", "A7")]
    cal = dict(cal_rule, **(json.loads(after.read_text()) if after.exists() else {}))
    for lam in sorted(cal, key=float):
        r = cal[lam]
        L.append("   %-6s %+10.3f %+12.4f %+10.4f %+10.4f %+10.4f%s" % (
            lam, r["LW on G9 p"], r["LW on G9 minus exact"], r["L on M minus exact"], r["A1 minus exact"], r["A7 minus exact"],
            "   (read by the rule)" if lam in rule.CAL_LAMS else ("" if lam in cal_rule else "   (computed afterwards)")))
    text = "\n".join(L) + "\n"
    (HERE / "el2_p_explore_run15.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
