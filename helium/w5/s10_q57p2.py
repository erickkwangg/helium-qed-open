#!/usr/bin/env python3
"""W5 task step 5, part 6: rules S5 to S9 re-applied with one more input changed, Q57 of 2^3P from rule QP2.
Rule S10 (below) was pushed in this file before rule QP2's value existed, so before any value of S10 existed.

    python helium/w5/s10_q57p2.py              # applies rule S10 once: writes s10_values.json and s10_values_output.txt
    python helium/w5/s10_q57p2.py --dry-run    # the same code with a made-up Q57 of 2^3P (machinery only; no file)

Rule S10
--------
- What changes: for 2^3P only, the input Q57 (value and u) is rule QP2's (qp2_value.json: H5's route at Omega = 16
  with quadrature order 12) in place of rule QP1's (qp1_value.json, Omega = 16, order 10), which rule S8 used.
  Nothing else changes: every other input, every expression, the form of u and the guards are those of rules S5,
  S6 and S7, used by importing their code unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate,
  s6_se.spin_input, s7_total.expressions), as rules S8 and S9 did. 2^3S keeps rule S9's values: S10 recomputes
  them with QS1's Q57 only as a guard and copies them from s9_values.json. He+(1s) has no input that changes;
  S10 copies its exact values from s7_values.json.
- Values for 2^3P (units alpha^7 m): E_VP (rule S5's expression), E_SE = A + B h2 (rule S6's), E_rad2 and E_rad3
  (rule S5's; they do not contain Q57), and the total E_rad = A_T + B h2 (rule S7's). h2 (E_2's coefficient) stays
  a symbol; no value of it is used here, ours or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S9: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) qp2_value.json is rule QP2's, all its checks pass, and its value and u are finite;
  (2) s5_values.json to s9_values.json passed all their guards;
  (3) for 2^3P the inputs differ from rule S5's helium_inputs in Q57 only;
  (4) for 2^3P, with H5's Q57 the code reproduces the stored values of S5 (E_VP, E_rad2, E_rad3), S6 (A) and
      S7 (A_T), and with QP1's Q57 it reproduces rule S8's stored values (E_VP, E_rad2, E_rad3, A, A_T), each to
      1e-12 relative; for 2^3S, with QS1's Q57 it reproduces rule S9's stored values likewise;
  (5) every term and the total are linear in Q57 (second derivative 0, in SymPy), and each 2^3P value changes from
      rule S8's by its derivative times (QP2's Q57 - QP1's Q57), to 1e-12 relative;
  (6) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative, for both states;
  (7) the joint u_num of the 2^3P total is not larger than the sum of the four terms' u_num.
- Output: s10_values.json and s10_values_output.txt: the 2^3P values with u, the values they replace (rule S8's)
  and the changes, the kHz values (rule S5's constants), the largest parts of u; 2^3S as rule S9's; He+ as stored.
- Use: from S10's push on, S10's 2^3P values of E_VP, E_SE and the total replace those of S8 wherever W5 compares
  them (the per-term table, table_w5.py, needs a change for that; it is not made in this file). The rows of S5 to
  S8 stay on record. The comparison of E_SE and the total with PYP21 Table 5 still waits for the owner's decision
  on E_2; E_VP of 2^3P is compared by the table. If QP2 gives no value, S10 gives none, and the table keeps
  rule S8's 2^3P values.
What I knew when I wrote this rule: rule QP2 and QP1's rows, but no row and no value of QP2 (its rows were
running); the derivatives of E_SE, E_VP and the total in Q57 of 2^3P (13.376, 0.085, 13.461; s6_values.json,
s5_values.json, s7_values.json, as rule S8 states); Table 5 and every earlier comparison. So S10's change of each
2^3P value is known in advance as a derivative times QP2's change of Q57; the rule fixes which input changes and
nothing else.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s5_vp_rad as s5  # noqa: E402  (rule S5: inputs, constants, evaluation)
import s6_se as s6  # noqa: E402  (rule S6: the spin input)
import s7_total as s7  # noqa: E402  (rule S7: the four expressions and B)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)

mp.mp.dps = 40
STATES = ("2^3S", "2^3P")
TERMS = s7.TERMS
CHANGED = ("2^3P", "Q57")


def qp2_input(dry_run=False):
    """(value, u) of Q57 of 2^3P from rule QP2, and guard (1)."""
    if dry_run:
        return (24.52575, 1.0e-5), {"(1) QP2 value (made up: dry run)": True}
    d = json.loads((HERE / "qp2_value.json").read_text())
    v, u = d.get("value"), d.get("u")
    ok = (d.get("rule") == "QP2" and d.get("all_checks_pass") is True and v is not None and u is not None
          and math.isfinite(v) and math.isfinite(u))
    return (float(v), float(u)) if ok else (float("nan"), float("nan")), {"(1) QP2's value, all its checks pass": ok}


def stored_q57(name, rule):
    """(value, u) of a stored Q57 rule (qp1_value.json or qs1_value.json), as rules S8 and S9 used it."""
    d = json.loads((HERE / f"{name}_value.json").read_text())
    assert d["rule"] == rule and d["all_checks_pass"] is True
    return float(d["value"]), float(d["u"])


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in ("s5", "s6", "s7", "s8", "s9")}


def reproduces(per, a, sv_state):
    """per-term values and A_T against a stored S8 or S9 state record (the same keys in both files)."""
    rep = rel_close(per["E_SE"]["value"], sv_state["E_SE"]["A"]) and rel_close(a, sv_state["total"]["A_T"])
    return rep and all(rel_close(per[n]["value"], sv_state["terms"][n]["value"]) for n in TERMS)


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    q57 = s5.q_symbol("Q57")
    guards = {}
    new_q57, g1 = qp2_input(dry)
    guards.update(g1)
    sv = stored()
    guards["(2) S5 to S9 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    guards["(5) every term and the total are linear in Q57"] = all(
        sp.simplify(sp.diff(e, q57, 2)) == 0 for e in list(terms.values()) + [total])
    guards["(6) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    qp1 = stored_q57("qp1", "QP1")
    qs1 = stored_q57("qs1", "QS1")
    results = {}
    for st in STATES:
        vals, g = s5.helium_inputs(st)
        spin, sg = s6.spin_input(st)
        vals["S_spin"] = spin
        guards.update({f"{st}: {k}": v for k, v in list(g.items()) + list(sg.items())})
        s5v, s6v, s7v = sv["s5"]["values"][st], sv["s6"]["values"][st], sv["s7"]["values"][st]
        q10 = vals["Q10"]
        b = -mp.mpf(q10[0]) / mp.pi
        guards[f"(6) {st}: B is rule S6's stored B"] = rel_close(b, s6v["B"])
        per0, a0, _, _, _ = evaluate_state(terms, total, vals, const)
        rep = rel_close(per0["E_SE"]["value"], s6v["A"]) and rel_close(a0, s7v["A_T"])
        rep = rep and all(rel_close(per0[n]["value"], s5v[n]["value"]) for n in ("E_VP", "E_rad2", "E_rad3"))
        guards[f"(4) {st}: the stored S5, S6, S7 values are reproduced with H5's Q57"] = rep
        if st != CHANGED[0]:
            p9 = dict(vals)
            p9["Q57"] = qs1
            per9, a9, _, _, _ = evaluate_state(terms, total, p9, const)
            guards[f"(4) {st}: rule S9's stored values are reproduced with QS1's Q57"] = reproduces(
                per9, a9, sv["s9"]["values"][st])
            continue
        p8 = dict(vals)
        p8["Q57"] = qp1
        per8, a8, _, _, _ = evaluate_state(terms, total, p8, const)
        s8v = sv["s8"]["values"][st]
        guards[f"(4) {st}: rule S8's stored values are reproduced with QP1's Q57"] = reproduces(per8, a8, s8v)
        new = dict(vals)
        new["Q57"] = new_q57
        guards[f"(3) {st}: only Q57 changes"] = sorted(k for k in vals if new[k] != vals[k]) == ["Q57"]
        per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
        dq = mp.mpf(new_q57[0]) - mp.mpf(qp1[0])
        lin = True
        for name, expr in list(terms.items()) + [("total", total)]:
            v_new = per[name]["value"] if name != "total" else aT
            v_old = per8[name]["value"] if name != "total" else a8
            _, _, _, bud = s5.evaluate(expr, vals, const)
            d = mp.mpf(bud["Q57"]["dE_dx"]) if "Q57" in bud else mp.mpf(0)
            lin = lin and rel_close(v_new, v_old + d * dq)
        guards[f"(5) {st}: each change from rule S8 is the derivative times the change of Q57"] = lin
        u_sum = sum(p["u_num"] for p in per.values())
        guards[f"(7) {st}: joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
        mhz = const["unit_MHz"]
        results[st] = {
            "Q57": {"S10 (rule QP2)": {"value": new_q57[0], "u": new_q57[1]},
                    "S8 (rule QP1)": {"value": qp1[0], "u": qp1[1]}},
            "terms": {k: {"value": mp.nstr(p["value"], 15), "u_num": f"{p['u_num']:.3e}",
                          "replaces": mp.nstr(per8[k]["value"], 15),
                          "replaces_u_num": f"{per8[k]['u_num']:.3e}",
                          "change": mp.nstr(p["value"] - per8[k]["value"], 6)} for k, p in per.items()},
            "E_SE": {"A": mp.nstr(per["E_SE"]["value"], 15), "u_num_A": f"{per['E_SE']['u_num']:.3e}",
                     "B": mp.nstr(b, 15), "u_B": f"{q10[1] / math.pi:.2e}",
                     "A_kHz": mp.nstr(per["E_SE"]["value"] * mhz * 1000, 10),
                     "u_num_A_kHz": f"{per['E_SE']['u_num'] * float(mhz) * 1000:.3e}"},
            "total": {"A_T": mp.nstr(aT, 15), "u_num_A_T_joint": f"{u_joint:.3e}",
                      "u_num_sum_of_terms": f"{u_sum:.3e}", "u_B50": f"{ub_T:.2e}", "B": mp.nstr(b, 15),
                      "replaces_A_T": mp.nstr(a8, 15), "replaces_u_num_joint": s8v["total"]["u_num_A_T_joint"],
                      "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}"},
            "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                       sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        }
    ok = all(bool(v) for v in guards.values())
    lines = ["W5 task step 5, part 6 (rule S10, s10_q57p2.py): rules S5 to S9 with Q57 of 2^3P from rule QP2",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: a made-up Q57 of 2^3P; a test of the machinery; no value of rule S10.")
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        r = results["2^3P"]
        lines.append(f"Q57(2^3P): {r['Q57']['S10 (rule QP2)']['value']:.10f} (u {r['Q57']['S10 (rule QP2)']['u']:.2e}), "
                     f"replacing {r['Q57']['S8 (rule QP1)']['value']:.10f} (u {r['Q57']['S8 (rule QP1)']['u']:.2e})")
        for k in TERMS:
            t = r["terms"][k]
            lines.append(f"2^3P {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}); "
                         f"change {t['change']}")
        e = r["E_SE"]
        lines.append(f"2^3P E_SE = A + B h2: A = {e['A']} (u {e['u_num_A']}), B = {e['B']} (u {e['u_B']}); "
                     f"A = {e['A_kHz']} kHz (u {e['u_num_A_kHz']})")
        t = r["total"]
        lines.append(f"2^3P E_rad = A_T + B h2: A_T = {t['A_T']} (joint u {t['u_num_A_T_joint']}; was {t['replaces_A_T']}, "
                     f"u {t['replaces_u_num_joint']}); A_T = {t['A_T_kHz']} kHz (u {t['u_num_A_T_kHz']})")
        lines.append("2^3P largest u parts of A_T: " + ", ".join(f"{k} {v:.2e}" for k, v in r["largest_u_parts_of_A_T"].items()))
        lines.append("2^3S: unchanged from rule S9 (s9_values.json; reproduced with QS1's Q57). He+(1S): rules S5 to S7.")
    else:
        lines.append("No value (a guard failed).")
    text = "\n".join(lines)
    print(text)
    if not dry and ok:
        out = {"rule": "S10", "label": "estimates; rules S5 to S9 with Q57 of 2^3P from rule QP2; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {"2^3P": results["2^3P"],
                          "2^3S": "unchanged: rule S9 (s9_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s10_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s10_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
