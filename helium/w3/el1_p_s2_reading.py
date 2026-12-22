#!/usr/bin/env python3
"""W3 run 25: a reading of rule S2P's rows and of rule D1P's comparison, MADE AFTER THE COMPARISON
(compare_el1_p_d1_output.txt). It forms no value, corrects none and changes no u: S_2 and D_1 of 2^3P stay
the rules' (el1_s2_23P.json, el1_d1_23P.json). It uses the published D_1 of both states through the
differences, so nothing here may enter a later rule as if unseen.

    python helium/w3/el1_p_s2_reading.py      # writes helium/w3/el1_p_s2_reading.txt and .json

What it prints:
1. the rows of rule S2P at order 10: S_2 by the three routes on the H_A side, the unit steps, the means of
   neighbouring rows (the unit steps alternate in sign);
2. D_1 of 2^3P and of 2^3S against YPP18 Table 1 (arXiv:1808.00806v3; read from
   helium/targets/reference_values.yaml by location), and the change of S_2 alone that would close each gap
   (D_1 = -2Z S_2 + ...);
3. <H_A> of the value row against the E4 of 2^3P that R3's check derived from P06 Table III
   (arXiv:physics/0610122v3; helium/w2/check_eq_formula_output.txt; published inputs only), and what the
   difference is worth in D_1;
4. the diagnostic rows of el1_p_s2_explore/ (other multipliers on the W side; computed after the comparison)
   against the rule's rows of the same size;
5. two exploratory rows on larger bases (el1_p_s2_explore/more_11.json and more_12.json; the rule's own
   multipliers; computed after the comparison, under no rule): which guards of rule S2P they pass, and, for a
   row that passes them all, the unit step and the mean with the row below.
"""
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import compare_w2  # noqa: E402

Z = 2
LIMITS = {"norm_rel": 1e-8, "vec_psi": 1e-7, "chi_psi": 3e-7, "chi_w_rel": 1e-6, "sym_g": 1e-6}     # rule S2P's (a test compares)
LOCATIONS = {"2^3P": "row '$D_1$', column '2^3P'", "2^3S": "row '$D_1$', column '2^3S'"}


def published_d1():
    targets = compare_w2.load_targets()
    return {st: float(compare_w2.find(targets, "YPP18", loc, state=st)["value"]) for st, loc in LOCATIONS.items()}


def e4_from_p06():
    """E4 of 2^3P as printed by helium/w2/check_eq_formula.py (from P06 Table III; published inputs only)."""
    for line in (ROOT / "helium" / "w2" / "check_eq_formula_output.txt").read_text().splitlines():
        if line.startswith("2^3P"):
            return float(line.split()[2])
    raise ValueError("no 2^3P line")


def reading():
    s2 = json.loads((HERE / "el1_s2_23P.json").read_text())
    d1p = json.loads((HERE / "el1_d1_23P.json").read_text())["rule"]
    d1s = json.loads((HERE / "el1_d1_23S.json").read_text())["rule"]
    by = {(r["omega"], r["order"], r["block"]): r for r in s2["rows"]}
    seq = [by[(om, 10, 20000)] for om in (6, 7, 8, 9, 10)]
    out = {"rows": [{"omega": r["omega"], "N": r["N"], "parts": r["S2"], "s": r["S2_s"], "plain": r["S2_plain"],
                     "H_A_mean": r["H_A_mean"], "W_mean": r["W_mean"]} for r in seq]}
    for key in ("parts", "s", "plain"):
        vals = [r[key] for r in out["rows"]]
        out["unit_steps_" + key] = [b - a for a, b in zip(vals, vals[1:])]
        out["pair_means_" + key] = [(a + b) / 2 for a, b in zip(vals, vals[1:])]
    pub = published_d1()
    out["d1"] = {}
    for st, rule in (("2^3P", d1p), ("2^3S", d1s)):
        gap = rule["value"] - pub[st]
        out["d1"][st] = {"ours": rule["value"], "u": rule["u"], "published": pub[st], "ours_minus_published": gap,
                         "S2_change_that_would_close_it": gap / (2 * Z), "S2": rule["inputs"]["S2"]["value"],
                         "u_S2": rule["inputs"]["S2"]["u"]}
    e4_pub = e4_from_p06()
    e4 = d1p["inputs"]["E4"]
    out["e4"] = {"ours": e4["value"], "u": e4["u"], "from_P06_Table_III": e4_pub, "ours_minus_that": e4["value"] - e4_pub,
                 "worth_in_D1": e4["coefficient"] * (e4["value"] - e4_pub)}
    out["explore"] = []
    out["larger"] = []
    for f in sorted((HERE / "el1_p_s2_explore").glob("more_*.json")):
        for r in json.loads(f.read_text())["rows"]:
            failed = sorted(k for k, lim in LIMITS.items() if not abs(r[k]) <= lim)
            row = {"file": f.name, "omega": r["omega"], "N": r["N"], "failed_guards": failed,
                   "guards": {k: r[k] for k in LIMITS}, "parts": r["S2"], "s_minus_parts": r["S2_s"] - r["S2"],
                   "plain_minus_parts": r["S2_plain"] - r["S2"], "H_A_mean": r["H_A_mean"]}
            below = by.get((r["omega"] - 1, 10, 20000)) or next((x for x in out["larger"] if x["omega"] == r["omega"] - 1), None)
            if not failed and below is not None:
                b = below["S2"] if "S2" in below else below["parts"]
                row.update(unit_step=r["S2"] - b, mean_with_the_row_below=(r["S2"] + b) / 2)
            out["larger"].append(row)
    for f in sorted((HERE / "el1_p_s2_explore").glob("w_*.json")):
        for r in json.loads(f.read_text())["rows"]:
            base = by[(r["omega"], r["order"], r["block"])]
            out["explore"].append({"file": f.name, "omega": r["omega"], "w_side": r["w_side"],
                                   "parts_minus_rule_row": r["S2"] - base["S2"], "s_minus_rule_row": r["S2_s"] - base["S2"],
                                   "plain_minus_rule_row": r["S2_plain"] - base["S2"],
                                   "guards": {k: r[k] for k in ("norm_rel", "vec_psi", "chi_psi", "chi_w_rel", "sym_g")}})
    return out


def text(out):
    lines = ["W3 run 25: rule S2P's rows and rule D1P's comparison, read AFTER the comparison (no value is formed or changed)",
             "", "1. S_2 of 2^3P at order 10, blocks of 20000 (three routes on the H_A side, the same chi_wt)",
             "Omega  N    parts            s                plain            <H_A>            <W>"]
    for r in out["rows"]:
        lines.append("%-6d %-4d %-16.9f %-16.9f %-16.9f %-16.9f %.9f" % (r["omega"], r["N"], r["parts"], r["s"], r["plain"],
                                                                        r["H_A_mean"], r["W_mean"]))
    for key in ("parts", "s", "plain"):
        lines.append("unit steps, %-6s: " % key + "  ".join("%+.3e" % v for v in out["unit_steps_" + key]))
    for key in ("parts", "s"):
        lines.append("means of neighbours, %-6s: " % key + "  ".join("%.9f" % v for v in out["pair_means_" + key]))
    lines += ["", "2. D_1 against YPP18 Table 1, and the change of S_2 alone that would close the gap"]
    for st, d in out["d1"].items():
        lines.append("%s: ours %.9f (u %.2e), published %.9f, ours - published %+.3e; S_2 %.9f (u %.1e) would have to "
                     "change by %+.3e" % (st, d["ours"], d["u"], d["published"], d["ours_minus_published"], d["S2"], d["u_S2"],
                                          d["S2_change_that_would_close_it"]))
    e = out["e4"]
    lines += ["", "3. <H_A> of the value row against E4 of 2^3P from P06 Table III (helium/w2/check_eq_formula_output.txt)",
              "ours %.9f (u %.1e), from P06 %.9f, ours - that %+.3e, worth %+.3e in D_1" % (
                  e["ours"], e["u"], e["from_P06_Table_III"], e["ours_minus_that"], e["worth_in_D1"]),
              "", "4. Diagnostic rows with another multiplier on the W side (after the comparison), minus the rule's row "
                  "(route parts) of the same size"]
    for x in out["explore"]:
        lines.append("%-14s Omega %-2d W side %-16s parts %+.3e   s %+.3e   plain %+.3e   guards %s" % (
            x["file"], x["omega"], x["w_side"], x["parts_minus_rule_row"], x["s_minus_rule_row"], x["plain_minus_rule_row"],
            {k: float("%.1e" % v) for k, v in x["guards"].items()}))
    lines += ["", "5. Exploratory rows on larger bases (after the comparison; under no rule; the rule's multipliers)"]
    for x in out["larger"]:
        if x["failed_guards"]:
            lines.append("Omega %-2d N %-4d fails %s (%s): not read" % (
                x["omega"], x["N"], ", ".join(x["failed_guards"]),
                ", ".join("%s %.1e" % (k, x["guards"][k]) for k in x["failed_guards"])))
        else:
            lines.append("Omega %-2d N %-4d all guards pass: parts %.9f, s - parts %+.3e, plain - parts %+.3e, unit step %+.3e, "
                         "mean with the row below %.9f, <H_A> %.9f" % (x["omega"], x["N"], x["parts"], x["s_minus_parts"],
                                                                        x["plain_minus_parts"], x["unit_step"],
                                                                        x["mean_with_the_row_below"], x["H_A_mean"]))
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    res = reading()
    (HERE / "el1_p_s2_reading.json").write_text(json.dumps(res, indent=1) + "\n")
    t = text(res)
    (HERE / "el1_p_s2_reading.txt").write_text(t)
    print(t)
