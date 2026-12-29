#!/usr/bin/env python3
"""W5 task step 5, part 1: E_VP, E_rad2 and E_rad3 of 2^3S, 2^3P and He+(1s) from our own operator
coefficients, our own second-order sums and our own expectation values. Rule S5 (below) was pushed in
this file before any value of it existed.

    python helium/w5/s5_vp_rad.py            # applies rule S5 once: writes s5_values.json and _output.txt
    python helium/w5/s5_vp_rad.py --dry-run  # the same code on made-up inputs (a test of the machinery)

Rule S5
-------
Operators (exact; ours, Z = 2; units alpha^7 m):
- E_VP = (1/pi) sum_k c_k X_k - (2/(15 pi)) S_HR, with the coefficients c_k of d9_vp_qbasis.json (stage D9
  part 3: our electron-nucleus chain, VP3's 13/126 Q6T, and the Wichmann-Kroll constant 19/45 - pi^2/27,
  a hydrogenic input that C8 checked). A key "E0 E4" is the product of the two inputs; the Q1 coefficient
  holds E0, Q7 and ln alpha.
- E_rad2 = (Z^2/(2 pi^2)) Q1 B50, E_rad3 = (Z/(2 pi^3)) Q1 C40 (d11_rad23.json, task step 4).
- He+(1s): E_VP = the 1s E_Ue^en of d8_vp_hydrogen.json (stage D8 part 2c, ours) + (19/45 - pi^2/27) Z^6/pi
  (C8's WK_CODATA22 times the 1s contact density); E_rad2 = 32 B50/pi^2 and E_rad3 = 16 C40/pi^3
  (d11_rad23.json). Exact hydrogenic values, so no numerical u.
Inputs (helium states):
- Q_k: the column "ours" of helium/checks/h5/assemble_h5.json with its "u" (H3's and H5's values at the
  largest basis; u = basis tail + quadrature-order change; estimates). A stored u of 0 (converged beyond
  double precision: Q7 and Q53 of 2^3S) is replaced by 1e-10.
- S_HR: rule SH2 for 2^3S (sh2_value.json), rule SP3 for 2^3P (sp3_value.json), with their u.
- E0: our solver's energy at Omega = 18 (helium/checks/h5/results_h5_23*.json), u = 2 |E(18) - E(16)|.
- E4 (= <H'^(4)>, the spin-independent Breit-Pauli energy): R3's for 2^3S (helium/w2/eq_23S.json,
  values.E4 and u.E4); W3's rule D1P input for 2^3P (helium/w3/el1_d1_23P.json, rule.inputs.E4: <H_A> on
  rule S2P's value row, with its u).
- alpha^-1 = 137.035999206 and R_inf c = 3.2898419602508e15 Hz: PYP21 Table 6's caption (hea7lamb_v2.tex
  lines 864-865), the paper's own constants, so that they are no difference between the two sides.
- B50 = -21.55447(13) and C40 (the exact CODATA22 bracket, with a4 = Li_4(1/2)): C8's transcriptions
  (helium/checks/c8/c8_hydrogenic.py: B50_CODATA22, C40_CODATA22_HAND), which C8 compared with PYP21 and with
  DMPC10, MvR00 and EGS01.
u (estimates; PREREGISTRATION.md section 2, combined linearly):
- u_num = sum over the inputs x in {Q_k, S_HR, E0, E4} of |dE/dx| u(x), with the exact partial derivatives
  of the (polynomial) expressions at the input values. He+ has u_num = 0.
- u_B50 = |dE/dB50| x 0.00013 is listed apart: PYP21 uses the same B50, so it moves both sides alike and is
  not part of u_num, which the comparison uses; it is kept for the totals (task W4). alpha, R_inf and the
  exact constants carry no u here.
Guards (any failure: no value is written):
- every input is present and finite, and every rule that supplies one passed its checks (SH2, SP3);
- d9_vp_qbasis.json minus its "without_WK_and_ee" entry is exactly the Wichmann-Kroll term
  (19/90 - pi^2/54) Z^3 in Q1 and 13/126 in Q6T (a check that the file holds what stage D9 part 3 says);
- E0 is within 1e-10 of Aznabaev et al. 2018 and E4 within 1e-4 of PYP16 Table II (C0's EXTERNAL
  transcriptions): a check that the right entries of the input files were read, not a comparison;
- at He+ the helium E_rad2 and E_rad3 forms with Q1 -> 2 Z^3 give the He+ forms exactly.
Output: s5_values.json and s5_values_output.txt (values, u_num, u_B50, the input budget, the kHz values with
1 alpha^7 m = 2 R_inf c alpha^5). The comparison with PYP21 Table 5 is a separate script (compare_s5.py),
written after the values are pushed: U = u_num + half a unit of the printed last digit; agree if
|diff| <= U, disagree if > 3U (unconfirmed until the checker and the expert), otherwise in between; it also
gives C0's M4 reading (Table 5 truncated, not rounded) for the entries C0 named.
What I knew when I wrote this rule: the printed formulas and Table 5; H5's assembly of these three terms
with the printed coefficients and our expectation values (helium/checks/h5/REPORT.md section 1); run 1's
VP3 shift (-0.000923 and -0.002546 alpha^7 m); our S_HR values and their comparisons. So I expect E_VP(ours)
to be H5's E_VP plus VP3's shift plus -(2/(15 pi)) (S_HR(ours) - S_HR(printed)), and E_rad2 and E_rad3 to
be H5's. The rule cannot be blind to that; what it fixes in advance is the inputs and the form of u.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c8"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import c8_hydrogenic as c8  # noqa: E402

mp.mp.dps = 40
ZVAL = 2
INV_ALPHA = "137.035999206"      # PYP21 Table 6 caption, hea7lamb_v2.tex line 865
RINF_C_HZ = "3.2898419602508e15"  # same caption, line 864
B50_U = "0.00013"
STATES = ("2^3S", "2^3P")
TAG = {"2^3S": "23S", "2^3P": "23P"}
U_FLOOR = 1e-10
SYM = {name: sp.Symbol(name) for name in ("E0", "E4", "S_HR", "Z", "alpha", "B50", "C40")}


def q_symbol(name):
    return SYM.setdefault(name, sp.Symbol(name))


def vp_expression(d9):
    """E_VP of stage D9 part 3 as a SymPy expression in the input symbols (Z and alpha kept as symbols)."""
    loc = dict(SYM)
    loc.update({"pi": sp.pi, "log": sp.log})
    total = 0
    for key, coef in d9["coefficients"].items():
        c = sp.sympify(coef, locals=loc)
        prod = sp.Integer(1)
        for name in key.split():
            prod *= q_symbol(name)
        total += c * prod
    pref = sp.sympify(d9["pref_SHR_times_pi"])
    return total / sp.pi + pref / sp.pi * SYM["S_HR"]


def rad_expressions(d11):
    loc = dict(SYM)
    loc.update({"pi": sp.pi, "Q1": q_symbol("Q1")})
    helium = {k: sp.sympify(v, locals=loc) for k, v in d11["helium_operator"].items()}
    heplus = {k: sp.sympify(v, locals=loc) for k, v in d11["He+_1s"].items()}
    return helium, heplus


def guard_d9(d9):
    """d9 coefficients minus the 'without_WK_and_ee' entry: exactly WK in Q1 and 13/126 in Q6T."""
    loc = dict(SYM)
    loc.update({"pi": sp.pi, "log": sp.log, "Q7": q_symbol("Q7")})
    full = {k: sp.sympify(v, locals=loc) for k, v in d9["coefficients"].items()}
    bare = {k: sp.sympify(v, locals=loc) for k, v in d9["without_WK_and_ee"].items()}
    Z = SYM["Z"]
    expect = {"Q1": (sp.Rational(19, 90) - sp.pi**2 / 54) * Z**3, "Q6T": sp.Rational(13, 126)}
    keys = set(full) | set(bare)
    ok = True
    for k in keys:
        diff = sp.simplify(full.get(k, 0) - bare.get(k, 0) - expect.get(k, 0))
        ok = ok and diff == 0
    return ok


def constants():
    alpha = 1 / mp.mpf(INV_ALPHA)
    c40 = c8.C40_CODATA22_HAND.subs(c8.a4, sp.polylog(4, sp.Rational(1, 2)))
    return {"alpha": alpha, "Z": mp.mpf(ZVAL), "B50": mp.mpf(c8.B50_CODATA22[0]),
            "C40": mp.mpf(sp.N(c40, 45)), "unit_MHz": 2 * mp.mpf(RINF_C_HZ) * alpha**5 / mp.mpf(10)**6,
            "WK": mp.mpf(sp.N(c8.WK_CODATA22, 45))}


def helium_inputs(state, dry_run=False):
    """{name: (value, u)} and the guard results for one helium state."""
    if dry_run:  # made-up inputs: the machinery only
        vals = {"E0": (-2.0, 1e-9), "E4": (-2.0, 1e-6), "S_HR": (200.0, 1e-3)}
        for i, k in enumerate(("Q1", "Q3", "Q4", "Q6T", "Q7", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17",
                               "Q21", "Q22", "Q24", "Q28", "Q51", "Q53", "Q57")):
            vals[k] = (1.0 + 0.1 * i, 1e-8)
        return vals, {"dry_run": True}
    h5 = ROOT / "helium" / "checks" / "h5"
    ops = json.loads((h5 / "assemble_h5.json").read_text())[state]["operators"]
    vals = {}
    for k, r in ops.items():
        if r.get("ours") is None:
            continue
        vals[k] = (float(r["ours"]), max(float(r["u"]), U_FLOOR))
    runs = json.loads((h5 / f"results_h5_{TAG[state]}.json").read_text())["runs"]
    energies = {r["omega"]: mp.mpf(r["E"]) for r in runs}
    vals["E0"] = (float(energies[18]), float(2 * abs(energies[18] - energies[16])))
    guards = {}
    if state == "2^3S":
        eq = json.loads((ROOT / "helium" / "w2" / "eq_23S.json").read_text())
        vals["E4"] = (float(eq["values"]["E4"]), float(eq["u"]["E4"]))
        shr = json.loads((HERE / "sh2_value.json").read_text())
        guards["S_HR_rule"] = shr["rule"] == "SH2" and shr["all_checks_pass"] is True
    else:
        d1p = json.loads((ROOT / "helium" / "w3" / "el1_d1_23P.json").read_text())["rule"]
        vals["E4"] = (float(d1p["inputs"]["E4"]["value"]), float(d1p["inputs"]["E4"]["u"]))
        guards["E4_rule_guards"] = d1p["guards_pass"] is True
        shr = json.loads((HERE / "sp3_value.json").read_text())
        guards["S_HR_rule"] = shr["rule"] == "SP3" and shr["all_checks_pass"] is True
    vals["S_HR"] = (float(shr["S_HR"]), float(shr["u"]))
    import c0_reassemble as c0  # C0's transcriptions of E0 (Aznabaev 2018) and E4 (PYP16 Table II)
    guards["E0_vs_Aznabaev"] = abs(mp.mpf(c0.EXTERNAL["E0"][state][0]) - energies[18]) < mp.mpf("1e-10")
    guards["E4_vs_PYP16"] = abs(float(c0.EXTERNAL["E4"][state][0]) - vals["E4"][0]) < 1e-4
    return vals, guards


def evaluate(expr, vals, const):
    """Value, u_num, u_B50 and the budget of an expression at the inputs."""
    subs_c = {SYM["Z"]: sp.Integer(ZVAL), SYM["alpha"]: sp.Float(const["alpha"], 40),
              SYM["B50"]: sp.Float(const["B50"], 40), SYM["C40"]: sp.Float(const["C40"], 40)}
    e = expr.subs({SYM["Z"]: sp.Integer(ZVAL)})
    free = sorted((s for s in e.free_symbols if s.name not in ("alpha", "B50", "C40")), key=lambda s: s.name)
    missing = [s.name for s in free if s.name not in vals]
    if missing:
        raise KeyError(f"inputs missing: {missing}")
    point = {s: sp.Float(vals[s.name][0], 30) for s in free}
    point.update(subs_c)
    value = mp.mpf(sp.N(e.subs(point), 35))
    budget = {}
    for s in free:
        d = mp.mpf(sp.N(sp.diff(e, s).subs(point), 35))
        budget[s.name] = {"value": vals[s.name][0], "u": vals[s.name][1], "dE_dx": float(d),
                          "contribution": float(abs(d) * vals[s.name][1])}
    u_num = sum(b["contribution"] for b in budget.values())
    dB = mp.mpf(sp.N(sp.diff(e, SYM["B50"]).subs(point), 35)) if SYM["B50"] in e.free_symbols else mp.mpf(0)
    return value, u_num, float(abs(dB) * mp.mpf(B50_U)), budget


def main(argv):
    dry = "--dry-run" in argv
    d9 = json.loads((HERE / "d9_vp_qbasis.json").read_text())
    d11 = json.loads((HERE / "d11_rad23.json").read_text())
    d8h = json.loads((HERE / "d8_vp_hydrogen.json").read_text())
    const = constants()
    vp = vp_expression(d9)
    rad, rad_hep = rad_expressions(d11)
    guards = {"d9_minus_bare_is_WK_and_ee": guard_d9(d9)}
    Z = SYM["Z"]
    for k in ("rad2", "rad3"):
        guards[f"He+_{k}_from_helium_form"] = sp.simplify(
            rad[k].subs(q_symbol("Q1"), 2 * Z**3).subs(Z, ZVAL) - rad_hep[k]) == 0
    results, lines = {}, []
    w = lines.append
    w("W5 task step 5, part 1 (rule S5, s5_vp_rad.py): E_VP, E_rad2, E_rad3 from our own coefficients and values")
    w("Units alpha^7 m. Estimates (u_num: numerical u of our inputs, combined linearly); He+ exact.")
    w(f"alpha^-1 = {INV_ALPHA}, R_inf c = {RINF_C_HZ} Hz (PYP21 Table 6 caption); 1 alpha^7 m = "
      f"{mp.nstr(const['unit_MHz'], 10)} MHz")
    w(f"B50 = {c8.B50_CODATA22[0]}({B50_U[-2:]}), C40 = {mp.nstr(const['C40'], 12)} (C8)")
    if dry:
        w("DRY RUN: made-up inputs, a test of the machinery; no value of rule S5.")
    for st in STATES:
        vals, g = helium_inputs(st, dry)
        guards.update({f"{st}: {k}": v for k, v in g.items()})
        guards[f"{st}: finite"] = all(math.isfinite(v) and math.isfinite(u) for v, u in vals.values())
        res = {}
        for name, expr in (("E_VP", vp), ("E_rad2", rad["rad2"]), ("E_rad3", rad["rad3"])):
            v, u, ub, budget = evaluate(expr, vals, const)
            res[name] = {"value": mp.nstr(v, 15), "u_num": f"{u:.2e}", "u_B50": f"{ub:.2e}",
                         "kHz": mp.nstr(v * const["unit_MHz"] * 1000, 10),
                         "u_num_kHz": f"{u * float(const['unit_MHz']) * 1000:.2e}", "budget": budget}
        # the VP3 term and the S_HR term on their own, for the record
        res["E_VP_parts"] = {
            "Q6T_term": mp.nstr(mp.mpf(13) / 126 * vals["Q6T"][0] / mp.pi, 12),
            "S_HR_term": mp.nstr(-mp.mpf(2) / 15 * vals["S_HR"][0] / mp.pi, 12)}
        results[st] = res
    # He+(1s)
    loc = {"Z": Z, "alpha": SYM["alpha"], "pi": sp.pi, "log": sp.log}
    ue = sp.sympify(d8h["states"]["1s"]["E_Ue_en_alpha7m"], locals=loc)
    v61, v60 = (sp.sympify(d8h["states"]["1s"][k], locals=loc) for k in ("V61", "V60"))
    ue_check = Z**6 / sp.pi * (v61 * sp.log((Z * SYM["alpha"])**-2) + v60)  # n = 1
    pt = {Z: ZVAL, SYM["alpha"]: sp.Float(const["alpha"], 40)}
    guards["He+_Ue_equals_V61_V60_form"] = abs(sp.N((ue - ue_check).subs(pt), 30)) < 1e-25
    hep_vp = ue + c8.WK_CODATA22 * Z**6 / sp.pi
    hep = {}
    for name, expr in (("E_VP", hep_vp), ("E_rad2", rad_hep["rad2"]), ("E_rad3", rad_hep["rad3"])):
        v, u, ub, _ = evaluate(expr, {}, const)
        hep[name] = {"value": mp.nstr(v, 15), "u_num": "0", "u_B50": f"{ub:.2e}",
                     "kHz": mp.nstr(v * const["unit_MHz"] * 1000, 10), "exact_form": str(sp.simplify(expr.subs(Z, ZVAL)))}
    results["He+(1S)"] = hep
    ok = all(bool(v) for k, v in guards.items() if k != "2^3S: dry_run" and k != "2^3P: dry_run")
    w("Guards: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    w(f"All guards pass: {ok}")
    if not ok and not dry:
        w("No value (a guard failed).")
        print("\n".join(lines))
        return 1
    w("")
    w(f"{'term':7} {'state':8} {'value':>18} {'u_num':>9} {'u_B50':>9} {'kHz':>14}")
    for st in STATES + (() if dry else ("He+(1S)",)):
        for name in ("E_VP", "E_rad2", "E_rad3"):
            r = results[st][name]
            w(f"{name:7} {st:8} {r['value']:>18} {r['u_num']:>9} {r['u_B50']:>9} {r['kHz']:>14}")
    for st in STATES:
        w(f"{st}: E_VP's VP3 term (13/126) Q6T/pi = {results[st]['E_VP_parts']['Q6T_term']}, "
          f"S_HR term -(2/(15 pi)) S_HR = {results[st]['E_VP_parts']['S_HR_term']}")
        top = sorted(results[st]["E_VP"]["budget"].items(), key=lambda kv: -kv[1]["contribution"])[:4]
        w(f"{st}: E_VP's largest u parts: " + ", ".join(f"{k} {b['contribution']:.1e}" for k, b in top))
    text = "\n".join(lines)
    print(text)
    if not dry:
        out = {"rule": "S5", "label": "estimates (our coefficients, our S_HR, our expectation values); rule S5 "
                                      "applied once; He+ exact", "guards": {k: bool(v) for k, v in guards.items()},
               "all_guards_pass": ok, "constants": {"inv_alpha": INV_ALPHA, "Rinf_c_Hz": RINF_C_HZ,
                                                    "B50": c8.B50_CODATA22[0], "B50_u": B50_U,
                                                    "C40": mp.nstr(const["C40"], 20),
                                                    "unit_MHz": mp.nstr(const["unit_MHz"], 15)},
               "values": results}
        (HERE / "s5_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s5_values_output.txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
