#!/usr/bin/env python3
"""W5 task step 5, part 3: the total of the four radiative terms, E_rad = E_SE + E_VP + E_rad2 + E_rad3, of 2^3S, 2^3P
and He+(1s), from our own coefficients, sums and expectation values, with E_2 kept as a symbol. This total is W5's
preregistered row (PREREGISTRATION.md section 0: "the total of each of W3, W4 and W5 as computed by our own
derivation"). Rule S7 (below) was pushed in this file before any value of it existed.

    python helium/w5/s7_total.py            # applies rule S7 once: writes s7_values.json and s7_values_output.txt
    python helium/w5/s7_total.py --dry-run  # the same code on made-up inputs (a test of the machinery; no value)

Rule S7
-------
Expressions (exact; ours; Z = 2; units alpha^7 m), imported unchanged:
- E_SE = A + B h2 from rule S6 (s6_se.se_expression on d9_se_qbasis.json, form "own", lambda -> 1). Stage D7 part 7
  (d7_lambda.py) showed that the total does not depend on lambda, so lambda -> 1 is a choice, not an approximation.
- E_VP, E_rad2, E_rad3 from rule S5 (s5_vp_rad.vp_expression on d9_vp_qbasis.json, rad_expressions on
  d11_rad23.json).
- The total T = A_T + B h2 with A_T = A + E_VP + E_rad2 + E_rad3, one SymPy expression in the inputs. h2 (E_2's
  coefficient) stays a symbol: no value of it is used here, ours or the paper's (the owner's decision on E_2 is open,
  NOTES 21g). B = -Q10/pi, as in rule S6 (E_VP, E_rad2 and E_rad3 do not contain h2; a guard).
- He+(1s): rule S6's exact E_SE plus rule S5's exact E_VP, E_rad2, E_rad3, recomputed by the same functions. No u.
Inputs (helium states): rule S5's helium_inputs (Q_k, S_HR, E0, E4, with their u) and rule S6's spin_input (S_spin):
the same files and the same u as those rules.
u (estimates; PREREGISTRATION.md section 2, combined linearly):
- u_num(A_T) = sum over the inputs x of |dA_T/dx| u(x), with the exact partial derivatives of the summed expression
  at the input values (rule S5's evaluate). This is the joint budget: an input that several terms share (Q1, S_HR,
  E0, ...) enters once, with its total derivative. Also recorded, and not used: the sum of the four terms' own u_num,
  which is never smaller.
- u(B) = u(Q10)/pi, as rule S6.
- u_B50 = |dA_T/dB50| x 0.00013, listed apart as in rule S5 (PYP21 uses the same B50).
Guards (any failure: no value is written):
- s5_values.json and s6_values.json passed all their guards, and each of the four terms evaluated here equals the
  value stored by its rule, to 1e-12 relative (so the same expressions and inputs were used);
- h2 enters A_T + B h2 only through E_SE (B equals rule S6's B);
- d7_lambda.json passed all its checks (the lambda cancellation that justifies lambda -> 1);
- the joint u_num is not larger than the sum of the four u_num;
- He+: the four exact terms equal rule S5's and S6's stored He+ values to 1e-12 relative.
Output: s7_values.json and s7_values_output.txt: per state the four terms (value, own u_num), A_T, its joint u_num,
B, u(B), u_B50, the kHz values (1 alpha^7 m = 2 R_inf c alpha^5, the constants of rule S5), and the budget of A_T.
The comparison with PYP21 Table 5 (the sum of its rows E_SE, E_VP, E_rad2 and E_rad3; tab:ma7, lines 846-850) is a
separate script, written after these values are pushed. It needs a value of h2, so for the helium states it waits for
the owner's decision on E_2; He+ needs none.
What I knew when I wrote this rule: Table 5; rules S5's and S6's values and their comparisons (E_VP, E_rad2, E_rad3
agree with Table 5 or are "in between" through C0's M4 reading; He+ E_SE agrees). So I expect A_T + B h2 at the
printed h2 to be close to the sum of Table 5's four rows. The rule cannot be blind to that; what it fixes in advance is
the inputs, the form of u and the guards.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s5_vp_rad as s5  # noqa: E402  (rule S5: inputs, constants, evaluation, E_VP and E_rad expressions)
import s6_se as s6  # noqa: E402  (rule S6: E_SE's expression and the spin input)

mp.mp.dps = 40
STATES = ("2^3S", "2^3P")
TERMS = ("E_SE", "E_VP", "E_rad2", "E_rad3")
REL = mp.mpf("1e-12")


def rel_close(a, b):
    a, b = mp.mpf(a), mp.mpf(b)
    return abs(a - b) <= REL * max(abs(a), abs(b), mp.mpf(1))


def expressions():
    d9se = json.loads((HERE / "d9_se_qbasis.json").read_text())
    d9vp = json.loads((HERE / "d9_vp_qbasis.json").read_text())
    d11 = json.loads((HERE / "d11_rad23.json").read_text())
    A, B = s6.se_expression(d9se, "own_form")
    rad, rad_hep = s5.rad_expressions(d11)
    terms = {"E_SE": A, "E_VP": s5.vp_expression(d9vp), "E_rad2": rad["rad2"], "E_rad3": rad["rad3"]}
    return terms, B, rad_hep


def heplus_terms(const):
    """He+(1s): rule S6's exact E_SE and rule S5's exact E_VP, E_rad2, E_rad3, by the same functions as those rules."""
    match = json.loads((HERE / "d7_matching.json").read_text())
    d8h = json.loads((HERE / "d8_vp_hydrogen.json").read_text())
    d11 = json.loads((HERE / "d11_rad23.json").read_text())
    se, _, _ = s6.heplus(match, const)
    Z, al = s5.SYM["Z"], s5.SYM["alpha"]
    loc = {"Z": Z, "alpha": al, "pi": sp.pi, "log": sp.log}
    ue = sp.sympify(d8h["states"]["1s"]["E_Ue_en_alpha7m"], locals=loc)
    _, rad_hep = s5.rad_expressions(d11)
    out = {"E_SE": se}
    for name, expr in (("E_VP", ue + s5.c8.WK_CODATA22 * Z**6 / sp.pi), ("E_rad2", rad_hep["rad2"]),
                       ("E_rad3", rad_hep["rad3"])):
        v, _, ub, _ = s5.evaluate(expr, {}, const)
        out[name] = v
        out[name + "_uB50"] = ub
    return out


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = expressions()
    total = sp.expand(sum(terms.values()))
    guards = {"h2_not_in_any_term": all(s6.H2 not in e.free_symbols for e in terms.values()),
              "B_is_rule_S6s": sp.simplify(B + s5.q_symbol("Q10") / sp.pi) == 0}
    if not dry:
        s5v = json.loads((HERE / "s5_values.json").read_text())
        s6v = json.loads((HERE / "s6_values.json").read_text())
        d7l = json.loads((HERE / "d7_lambda.json").read_text())
        guards["S5_guards"] = s5v["all_guards_pass"] is True
        guards["S6_guards"] = s6v["all_guards_pass"] is True
        guards["d7_lambda_checks"] = d7l["all_checks_pass"] is True
    lines = []
    w = lines.append
    w("W5 task step 5, part 3 (rule S7, s7_total.py): E_rad = E_SE + E_VP + E_rad2 + E_rad3 from our own pieces")
    w("Units alpha^7 m. Estimates (u_num: numerical u of our inputs, combined linearly, joint budget); He+ exact.")
    w("E_rad = A_T + B h2, h2 = E_2's coefficient (a symbol; no value of it is used here, NOTES 21g); B = -Q10/pi.")
    w(f"alpha^-1 = {s5.INV_ALPHA}, R_inf c = {s5.RINF_C_HZ} Hz (PYP21 Table 6 caption); 1 alpha^7 m = "
      f"{mp.nstr(const['unit_MHz'], 10)} MHz; lambda -> 1 (d7_lambda.json: the total does not depend on lambda)")
    if dry:
        w("DRY RUN: made-up inputs, a test of the machinery; no value of rule S7.")
    results = {}
    for st in STATES:
        if dry:
            vals, g = s6.dry_inputs(), {"dry_run": True}
        else:
            vals, g = s5.helium_inputs(st)
        sv, sg = s6.spin_input(st, dry)
        vals["S_spin"] = sv
        guards.update({f"{st}: {k}": v for k, v in list(g.items()) + list(sg.items())})
        guards[f"{st}: finite"] = all(math.isfinite(v) and math.isfinite(u) for v, u in vals.values())
        per = {}
        for name, expr in terms.items():
            v, u, ub, _ = s5.evaluate(expr, vals, const)
            per[name] = {"value": v, "u_num": u, "u_B50": ub}
        aT, u_joint, ub_T, budget = s5.evaluate(total, vals, const)
        u_sum = sum(p["u_num"] for p in per.values())
        guards[f"{st}: total equals the sum of its terms"] = rel_close(aT, sum(p["value"] for p in per.values()))
        guards[f"{st}: joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
        if not dry:
            guards[f"{st}: E_SE equals rule S6's stored A"] = rel_close(per["E_SE"]["value"], s6v["values"][st]["A"])
            for name in ("E_VP", "E_rad2", "E_rad3"):
                guards[f"{st}: {name} equals rule S5's stored value"] = rel_close(per[name]["value"],
                                                                                 s5v["values"][st][name]["value"])
        q10, u10 = vals["Q10"]
        b = -mp.mpf(q10) / mp.pi
        mhz = const["unit_MHz"]
        results[st] = {
            "terms": {k: {"value": mp.nstr(p["value"], 15), "u_num": f"{p['u_num']:.2e}"} for k, p in per.items()},
            "A_T": mp.nstr(aT, 15), "u_num_A_T_joint": f"{u_joint:.2e}", "u_num_sum_of_terms": f"{u_sum:.2e}",
            "u_B50": f"{ub_T:.2e}", "B": mp.nstr(b, 15), "u_B": f"{u10 / math.pi:.2e}",
            "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.2e}",
            "B_kHz": mp.nstr(b * mhz * 1000, 10), "budget": budget}
    if not dry:
        hep = heplus_terms(const)
        hv = sum(hep[k] for k in TERMS)
        guards["He+: E_SE equals rule S6's stored value"] = rel_close(hep["E_SE"], s6v["values"]["He+(1S)"]["value"])
        for name in ("E_VP", "E_rad2", "E_rad3"):
            guards[f"He+: {name} equals rule S5's stored value"] = rel_close(hep[name],
                                                                            s5v["values"]["He+(1S)"][name]["value"])
        results["He+(1S)"] = {"terms": {k: {"value": mp.nstr(hep[k], 15), "u_num": "0"} for k in TERMS},
                              "total": mp.nstr(hv, 15), "u_num": "0",
                              "u_B50": f"{hep['E_rad2_uB50'] + hep['E_rad3_uB50']:.2e}",
                              "kHz": mp.nstr(hv * const["unit_MHz"] * 1000, 10),
                              "note": "exact hydrogenic values; E_2 does not enter"}
    ok = all(bool(v) for k, v in guards.items() if not k.endswith("dry_run"))
    w("Guards: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    w(f"All guards pass: {ok}")
    if not ok and not dry:
        w("No value (a guard failed).")
        print("\n".join(lines))
        return 1
    w("")
    for st in STATES:
        r = results[st]
        w(f"{st}: " + ", ".join(f"{k} {r['terms'][k]['value']} (u {r['terms'][k]['u_num']})" for k in TERMS))
        w(f"{st}: E_rad = A_T + B h2 with A_T = {r['A_T']} (joint u_num {r['u_num_A_T_joint']}; the four u_num add to "
          f"{r['u_num_sum_of_terms']}; u_B50 {r['u_B50']}), B = {r['B']} (u {r['u_B']})")
        w(f"{st}: in kHz: A_T = {r['A_T_kHz']} (u {r['u_num_A_T_kHz']}), B = {r['B_kHz']} per unit of h2")
        top = sorted(r["budget"].items(), key=lambda kv: -kv[1]["contribution"])[:4]
        w(f"{st}: largest u parts of A_T: " + ", ".join(f"{k} {b['contribution']:.1e}" for k, b in top))
    if not dry:
        r = results["He+(1S)"]
        w("He+(1S): " + ", ".join(f"{k} {r['terms'][k]['value']}" for k in TERMS)
          + f"; total {r['total']} ({r['kHz']} kHz), exact; u_B50 {r['u_B50']}")
    text = "\n".join(lines)
    print(text)
    if not dry:
        out = {"rule": "S7", "label": "estimates (our coefficients, our second-order sums, our expectation values); "
                                      "rule S7 applied once; E_rad = A_T + B h2 with h2 a symbol; He+ exact",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "constants": {"inv_alpha": s5.INV_ALPHA, "Rinf_c_Hz": s5.RINF_C_HZ,
                             "unit_MHz": mp.nstr(const["unit_MHz"], 15)},
               "values": results}
        (HERE / "s7_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s7_values_output.txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
