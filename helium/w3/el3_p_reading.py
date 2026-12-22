#!/usr/bin/env python3
"""W3 step 4 (2^3P): a READING of rule E3P's budget against its comparison. Run 24 (2026-12-22).
Every number is an **estimate**. This script runs AFTER the comparison (compare_el3_p_output.txt, run 23).

    python helium/w3/el3_p_reading.py        # writes el3_p_reading.json and el3_p_reading.txt

WHAT THIS IS NOT. It forms no value of E_L3, corrects none and changes no u. The value and u of E_L3 of 2^3P
are rule E3P's (el3_23P.json), as pushed. Everything here uses the published E_L3 of 2^3P (through the
difference of the comparison), so nothing here may enter a rule as if it were unseen: a sharper value needs
a new rule that says it knows this comparison and this reading.

WHAT IT READS
1. The comparison (PREREGISTRATION.md section 2): d = ours - published, with the published u. IF the
   published value is right within its u, our error (ours - true) lies in [d - u_ref, d + u_ref].
2. The budget by kind and by family, each term's share of u, and beside the linear sum (the rule's u) the
   root of the sum of squares of the single terms. The second is not a u of this project (rule R1 of
   NOTES.md adds linearly); it shows how much of the linear sum is the adding.
3. The signs the rule stored: the 32 direction steps (one step each, measured with the state at Omega = 6),
   their sum by family; the functions outside the caps; the one-sided tails of the second pair; the state's
   last step. "What the measured single steps point to" is their signed sum, with the tails between 0 and
   their full size, beside what the comparison allows for (true - ours). The steps are not additive facts:
   each is one step on a small state, most on other families than the value's, and cross effects are not
   measured.
4. The pointwise test G6, Delta(k) = k [kPt - large-k form - rho w_H] at k = 300, 1000, 3000, as a line
   a + b k through its three points: b is a constant left in kPt (an error of A_3 or missing weight; the
   linear term of the estimator removes it), a is what an error of D_3 would add (an error of C_3 would add
   dC ln k). This reading assumes that the remainder of helium is the scaled one of He+(1s).
5. Check C5 (the joint free fit, which assumes no remainder): fit - exact for A, B, C, D beside each
   constant and its u, and what the value would do if a constant were moved by that much (the rule's own
   estimator on the value's row; rho moves with B_3).
6. The weight of each constant in the value: the change of est(V) per unit of A_3, B_3, C_3, D_3.

Targets are read from helium/targets/reference_values.yaml by location, as compare_el3_p.py reads them:
YPP18 = arXiv:1808.00806v3 Table 1, row E_L3, column 2^3P.
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "w2"))

KINDS = ("(a)", "(b)", "(c)", "(d)", "(d')", "(e)", "(f)", "(g)", "(h)", "(n)", "(t)")
FAMILIES = ("Po", "Do", "Fo", "Se", "Pe", "De")


def kind_of(key):
    return key.split()[0]


def by_kind(budget):
    out = {k: 0.0 for k in KINDS}
    for key, v in budget.items():
        out[kind_of(key)] += v
    return out


def directions_by_family(res):
    """{family: (sum of twice the absolute steps, signed sum of the steps, number)} for the terms (b)."""
    out = {}
    for fam in FAMILIES:
        terms = [v for k, v in res["budget"].items() if k.startswith(f"(b) {fam}: ")]
        signed = [res["steps_signed"][k[4:]] for k in res["budget"] if k.startswith(f"(b) {fam}: ")]
        out[fam] = (sum(terms), sum(signed), len(terms))
    return out


def line_through(ks, deltas):
    """Least squares a + b k through the points of guard G6; returns (a, b, largest residual)."""
    M = np.stack([np.ones(len(ks)), np.asarray(ks, float)], axis=1)
    coef, *_ = np.linalg.lstsq(M, np.asarray(deltas, float), rcond=None)
    resid = np.asarray(deltas, float) - M @ coef
    return float(coef[0]), float(coef[1]), float(np.max(np.abs(resid)))


def reading(out, ref, uref):
    """The numbers of items 1 to 4 of the docstring from the rule's stored output (no row is read)."""
    res = out["rule"]
    d = res["value"] - ref
    b = res["budget"]
    fam = directions_by_family(res)
    signed_dirs = sum(v[1] for v in fam.values())
    caps = sum(res["outside_the_caps_signed"].values())
    tails = sum(v for k, v in b.items() if kind_of(k) == "(d)")
    a, slope, resid = line_through((300.0, 1000.0, 3000.0), res["G6_delta_at_300_1000_3000"])
    return {"ours": res["value"], "u": res["u"], "reference": ref, "u_reference": uref, "difference": d,
            "error_interval_if_reference_is_right": [d - uref, d + uref],
            "allowed_for_true_minus_ours": [-(d + uref), -(d - uref)],
            "u_over_largest_allowed_error": res["u"] / max(abs(d - uref), abs(d + uref)),
            "by_kind": by_kind(b), "linear_sum": sum(b.values()), "single_terms": len(b),
            "root_sum_of_squares": math.sqrt(sum(v * v for v in b.values())),
            "largest_terms": sorted(((v, k) for k, v in b.items()), reverse=True)[:6],
            "directions_by_family": {k: {"twice_abs": v[0], "signed": v[1], "rows": v[2]} for k, v in fam.items()},
            "signed": {"directions": signed_dirs, "outside_the_caps": caps, "tails_one_sided_up_to": tails,
                       "state_last_step_V_minus_W": res["steps_signed"]["V - W"],
                       "single_steps_point_to": [signed_dirs + caps, signed_dirs + caps + tails]},
            "G6_line": {"a": a, "b": slope, "largest_residual": resid,
                        "b_over_u_A3": slope / out["constants_u"]["A3"]},
            "C5": {name: {"fit_minus_exact": res["check_C5_joint_reported"][name]["fit_minus_exact"],
                          "six_terms": res["check_C5_joint_reported"][name]["six_terms"],
                          "constant": out["constants"][name + "3"], "u_constant": out["constants_u"][name + "3"]}
                   for name in "ABCD"}}


def weights(out):
    """Items 5 and 6: the rule's estimator on the value's row with one constant moved. Reads the three rows of V
    (about 20 s). Returns {constant: {"per_unit": d est/d constant, "moved_by_C5": change of est for C5's
    deviation, "moved_by_C5_six": the same for the six-term fit}}."""
    import el3_p_rule as rule
    names = [name for name, _ in rule.V_PARTS]
    rows = {n: json.loads((rule.ROWS / f"{n}.json").read_text()) for n in names}
    V = rule.assemble(rows, rule.V_PARTS)
    c = out["constants"]
    base = rule.est(V, c)
    if abs(base - out["rule"]["value"]) > 1e-9:
        raise ArithmeticError("the value's row does not give the stored value again")
    res = {}
    for name in "ABCD":
        key = name + "3"
        step = {"A": 1e-3, "B": 1e-3, "C": 1e-3, "D": 1e-3}[name]
        per_unit = (rule.est(V, rule.moved(c, key, step)) - rule.est(V, rule.moved(c, key, -step))) / (2 * step)
        dev = out["rule"]["check_C5_joint_reported"][name]
        res[name] = {"per_unit": per_unit,
                     "moved_by_C5": rule.est(V, rule.moved(c, key, dev["fit_minus_exact"])) - base,
                     "moved_by_C5_six": rule.est(V, rule.moved(c, key, dev["six_terms"])) - base}
    return res


def text(r, w):
    lo, hi = r["error_interval_if_reference_is_right"]
    L = ["W3 step 4 (2^3P): rule E3P's budget read against its comparison (el3_p_reading.py; run 24; estimates).",
         "A reading made AFTER the comparison. No value of E_L3 is formed, corrected or sharpened here.", "",
         "1. The comparison",
         "   ours %.6f (u %.4f), published %.3f (u %.3f): ours - published = %+.4f" % (
             r["ours"], r["u"], r["reference"], r["u_reference"], r["difference"]),
         "   if the published value is right within its u, ours - true lies in [%+.4f, %+.4f];" % (lo, hi),
         "   our u is %.1f times the largest error that allows." % r["u_over_largest_allowed_error"], "",
         "2. The budget by kind (each added linearly by the rule)",
         "   kind   term      share of u"]
    names = {"(a)": "the state, twice the step Omega 10 -> 12", "(b)": "32 directions, twice each step",
             "(c)": "quadrature order (Do, Fo)", "(d)": "tails of the second pair (one-sided)",
             "(d')": "outside the caps", "(e)": "even families' scatter", "(f)": "five forms and grids",
             "(g)": "constants", "(h)": "E_L3(He+)", "(n)": "noise of the source vectors",
             "(t)": "the exactly known case"}
    for k in KINDS:
        v = r["by_kind"][k]
        L.append("   %-5s  %.6f  %5.1f %%   %s" % (k, v, 100 * v / r["u"], names[k]))
    L += ["   linear sum (the rule's u) %.4f; root of the sum of squares of the %d single terms %.4f (not a u)" % (
        r["linear_sum"], r["single_terms"], r["root_sum_of_squares"]),
        "   the six largest single terms: " + "; ".join("%.4f %s" % (v, k) for v, k in r["largest_terms"]), "",
        "3. The signs (single steps at the state Omega = 6; not additive facts)",
        "   family  twice |steps|  signed sum  rows"]
    for fam in FAMILIES:
        f = r["directions_by_family"][fam]
        L.append("   %-6s  %.6f       %+.6f   %d" % (fam, f["twice_abs"], f["signed"], f["rows"]))
    s = r["signed"]
    a_lo, a_hi = r["allowed_for_true_minus_ours"]
    L += ["   all 32 directions, signed: %+.6f; outside the caps: %+.6f; tails: between 0 and %+.6f" % (
        s["directions"], s["outside_the_caps"], s["tails_one_sided_up_to"]),
        "   the state's last step (V - W): %+.6f (a further step of the state is not measured)" % s["state_last_step_V_minus_W"],
        "   the measured single steps point to a limit %+.4f to %+.4f from our value;" % tuple(s["single_steps_point_to"]),
        "   the comparison allows true - ours in [%+.4f, %+.4f]." % (a_lo, a_hi), "",
        "4. Guard G6 as a line: Delta(k) = a + b k through k = 300, 1000, 3000 (assumes the scaled He+ remainder)",
        "   a = %+.4f (what an error of D_3 would add), b = %+.3e (%.2f of u(A_3); a constant in kPt)," % (
            r["G6_line"]["a"], r["G6_line"]["b"], r["G6_line"]["b_over_u_A3"]),
        "   largest residual of the line %.4f" % r["G6_line"]["largest_residual"], "",
        "5. Check C5 (joint free fit; no remainder assumed) and 6. the weight of each constant in the value",
        "   constant  ours            u         fit - exact (7 terms, 6 terms)   in u    d est/d const  est moves by (7, 6)"]
    for name in "ABCD":
        c5 = r["C5"][name]
        ww = w[name]
        L.append("   %s_3       %-14.7f  %.1e   %+.3e  %+.3e          %-7.3g %+.4f        %+.4f  %+.4f" % (
            name, c5["constant"], c5["u_constant"], c5["fit_minus_exact"], c5["six_terms"],
            abs(c5["fit_minus_exact"]) / c5["u_constant"], ww["per_unit"], ww["moved_by_C5"], ww["moved_by_C5_six"]))
    L += ["   (A_3 does not enter the value: the estimator's linear term removes any constant in kPt.)"]
    return "\n".join(L) + "\n"


def main():
    import compare_w2
    out = json.loads((HERE / "el3_23P.json").read_text())
    rec = compare_w2.find(compare_w2.load_targets(), "YPP18", "row '$E_{L3}$', column '2^3P'", state="2^3P")
    uref, _ = compare_w2.reference_uncertainty(rec)
    r = reading(out, float(rec["value"]), float(uref))
    w = weights(out)
    (HERE / "el3_p_reading.json").write_text(json.dumps({"reading": r, "weights": w}, indent=1) + "\n")
    t = text(r, w)
    (HERE / "el3_p_reading.txt").write_text(t)
    print(t)


if __name__ == "__main__":
    main()
