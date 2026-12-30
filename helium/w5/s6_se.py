#!/usr/bin/env python3
"""W5 task step 5, part 2: E_SE of 2^3S, 2^3P and He+(1s) from our own operator coefficients, our own second-order
sums and our own expectation values, with E_2 kept as a symbol. Rule S6 (below) was pushed in this file before any
value of it existed.

    python helium/w5/s6_se.py            # applies rule S6 once: writes s6_values.json and s6_values_output.txt
    python helium/w5/s6_se.py --dry-run  # the same code on made-up inputs (a test of the machinery; no value)

Rule S6
-------
Operators (exact; ours; Z = 2; units alpha^7 m):
- E_SE = (1/pi){sum_k c_k Q_k + c[E0 E4] E0 E4 + c[E4 Q7] E4 Q7} + (1/pi) c_SHR S_HR + S_spin, with
  - c_k, c_SHR: d9_se_qbasis.json (stage D9 part 4), form "own" (our operator set, Q_64 kept, so PYP21's identity
    (ident) is not used) at lambda -> 1 (PYP21r line 1787); LP = ln(alpha^-2/2);
  - S_spin = 2<H''(5) G' H''(4)>, the spin-dependent second-order part by the derived formula: for 2^3S rule SO1's
    "spin part of E_SE^sec (derived formula)" (so1_value.json: 3Pe + 1Pe + 2 x 3De); for 2^3P rule PS1's sum of
    the Q_B and Q_C rows (ps1_value.json) plus twice the sum of rule PS2's three Q_D rows (ps2_value.json), as in
    NOTES 15e.
  - h2, E_2's coefficient (H_2 = pi alpha^3 h2 q), stays a symbol: d9_se_qbasis.json has it only in Q10's
    coefficient, as -h2. So each helium value is written as E_SE = A + B h2, with A the value at h2 = 0 and
    B = -Q10/pi. No value of h2 is used here, ours or the paper's (the owner's decision on E_2 is open, NOTES 21g).
- He+(1s): (Z^6/pi) [E_SE^A(1S) + delta] from d7_matching.json (stage D7 part 5) at lambda -> 1, i.e.
  ln(Lambda) -> 2 ln(alpha), the substitution that file records as the paper's step (not derived). By the matching
  this equals (Z^6/pi) F_H at ln(Lambda) = 2 ln(alpha) (a guard below). Exact; E_2 does not enter (one electron).
Inputs (helium states), as rule S5 (s5_vp_rad.helium_inputs, imported, so the same files and the same u):
- Q_k: the column "ours" of helium/checks/h5/assemble_h5.json with its "u" (floor 1e-10);
- S_HR: rule SH2 (2^3S), rule SP3 (2^3P); E0: Omega = 18, u = 2 |E(18) - E(16)|; E4: R3 (2^3S), W3's rule D1P
  input (2^3P); alpha^-1 = 137.035999206 (PYP21 Table 6 caption, line 865);
- S_spin with u = SO1's u (2^3S), PS1's sum u + 2 x the sum of PS2's three u (2^3P), combined linearly.
u (estimates; PREREGISTRATION.md section 2, combined linearly): u_num(A) = sum over the inputs x in {Q_k, S_HR, E0,
E4, S_spin} of |dA/dx| u(x), exact partial derivatives at the input values (as rule S5); u(B) = u(Q10)/pi.
He+ has no numerical u.
Guards (any failure: no value is written):
- every input is present and finite, and the rules that supply them passed their checks (S5's guards, SO1's checks
  list, PS1's and PS2's checks and has_value flags, d9_se_qbasis.json's all_checks_pass);
- the form "own" and the form "paper basis" of d9_se_qbasis.json give A values within (1/(15 pi)) x the identity
  check's u sum of each other (they differ only by c_64 times the identity's residual);
- d9_se_qbasis.json has h2 only in Q10, with coefficient -1 (so B = -Q10/pi);
- He+: our (Z^6/pi)(E1S + delta) equals (Z^6/pi) F_H, both at ln(Lambda) = 2 ln(alpha), to 1e-25.
Output: s6_values.json and s6_values_output.txt: A, u_num(A), B, u(B), the input budget, the kHz values with
1 alpha^7 m = 2 R_inf c alpha^5 (R_inf c from the same caption, line 864), and the parts (first-order, S_HR term,
S_spin). The comparison with PYP21 Table 5 is a separate script, written after these values are pushed; it needs a
value of h2, and what it may use waits for the owner's decision on E_2 (NOTES 21g).
What I knew when I wrote this rule: Table 5 and the printed E_SE formula; H5's assembly of E_SE with the printed
coefficients and our expectation values (helium/checks/h5/REPORT.md); C0's and run 6's exploratory E_SE with our
spin rows (NOTES 11d, 15d, 15e); compare_d9d's result (every compared coefficient equals the printed one). So I
expect A + B h2 at the printed h2 to be close to H5's E_SE with our S_HR and spin rows in place of the printed ones.
The rule cannot be blind to that; what it fixes in advance is the inputs, the form of u and the guards.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import s5_vp_rad as s5  # noqa: E402  (rule S5's inputs, constants and evaluation, unchanged)

mp.mp.dps = 40
STATES = ("2^3S", "2^3P")
ZVAL = 2
LOC = {"Z": s5.SYM["Z"], "E0": s5.SYM["E0"], "Q7": s5.q_symbol("Q7"), "LP": sp.Symbol("LP"), "h2": sp.Symbol("h2"),
       "pi": sp.pi, "log": sp.log, "zeta": sp.zeta}
H2 = LOC["h2"]


def se_expression(d9, form):
    """A (the value at h2 = 0) and B (the h2 coefficient) of E_SE as SymPy expressions in the input symbols."""
    coefs = d9[f"coefficients_{form}_lambda_to_1"]
    total = 0
    for key, coef in coefs.items():
        c = sp.sympify(coef, locals=LOC)
        prod = sp.Integer(1)
        for name in key.split():
            prod *= s5.q_symbol(name)
        total += c * prod
    c_shr = sp.sympify(d9["c_SHR_lambda_to_1"], locals=LOC)
    e = total / sp.pi + c_shr / sp.pi * s5.SYM["S_HR"] + s5.q_symbol("S_spin")
    e = e.subs(LOC["LP"], sp.log(s5.SYM["alpha"]**-2 / 2))
    e = sp.expand(e)
    return e.subs(H2, 0), sp.expand(e.coeff(H2))


def spin_input(state, dry_run=False):
    """(value, u) of S_spin, and the guards of the rules that supply it."""
    if dry_run:
        return (-0.01, 1e-4), {"dry_run": True}
    if state == "2^3S":
        d = json.loads((HERE / "so1_value.json").read_text())
        r = d["results"]["spin part of E_SE^sec (derived formula)"]
        ok = all(c.rstrip().endswith("ok") or "not tested" in c for c in d["checks"])
        return (float(r["value"]), float(r["u"])), {"SO1_checks": ok}
    p1 = json.loads((HERE / "ps1_value.json").read_text())
    p2 = json.loads((HERE / "ps2_value.json").read_text())
    rows2 = p2["rows"]
    v = float(p1["sum"]["value"]) + 2 * sum(float(r["value"]) for r in rows2.values())
    u = float(p1["sum"]["u"]) + 2 * sum(float(r["u"]) for r in rows2.values())
    g = {"PS1_checks": all(p1["checks"].values()) and p1["sum"]["has_value"] is True,
         "PS2_checks": all(p2["checks"].values()) and all(r["has_value"] is True for r in rows2.values()),
         "PS2_rows_are_3Po_3Do_3Fo": sorted(rows2) == ["3Do", "3Fo", "3Po"]}
    return (v, u), g


def dry_inputs():
    vals = {"E0": (-2.0, 1e-9), "E4": (-2.0, 1e-6), "S_HR": (200.0, 1e-3)}
    names = ("Q1", "Q3", "Q4", "Q6T", "Q7", "Q10", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16", "Q17", "Q18", "Q21",
             "Q22", "Q24", "Q25", "Q28", "Q51", "Q53", "Q54", "Q57", "Q64")
    for i, k in enumerate(names):
        vals[k] = (1.0 + 0.1 * i, 1e-8)
    # made-up values that satisfy the identity (ident), so that the form guard can pass on them
    vals["Q64"] = (vals["Q6T"][0] / 6 + vals["Q18"][0] - vals["Q10"][0] / 2, 1e-8)
    return vals


def heplus(match, const):
    """He+(1s): (Z^6/pi)(E1S + delta) at ln(Lambda) = 2 ln(alpha), and the guard against F_H."""
    lnLam, lna = sp.symbols("lnLambda lnalpha")
    Zs = sp.Symbol("Z", positive=True)
    loc = {"lnLambda": lnLam, "lnalpha": lna, "Z": Zs, "zeta": sp.zeta, "log": sp.log, "pi": sp.pi}
    e1s = sp.sympify(match["E1S_without_delta_cutoff_form"], locals=loc)
    dl = sp.sympify(match["delta"], locals=loc)
    fh = sp.sympify(match["F_H"], locals=loc)
    a = sp.Float(const["alpha"], 40)
    pt = {lnLam: 2 * sp.log(a), lna: sp.log(a), Zs: ZVAL}
    ours = (Zs**6 / sp.pi * (e1s + dl)).subs(pt)
    ref = (Zs**6 / sp.pi * fh).subs(pt)
    v = mp.mpf(sp.N(ours, 35))
    return v, abs(v - mp.mpf(sp.N(ref, 35))) < mp.mpf("1e-25"), str(sp.expand(Zs**6 / sp.pi * (e1s + dl)))


def main(argv):
    dry = "--dry-run" in argv
    d9 = json.loads((HERE / "d9_se_qbasis.json").read_text())
    match = json.loads((HERE / "d7_matching.json").read_text())
    const = s5.constants()
    A_own, B_own = se_expression(d9, "own_form")
    A_pap, B_pap = se_expression(d9, "paper_basis")
    guards = {"d9_se_qbasis_checks": d9["all_checks_pass"] is True,
              "h2_only_in_Q10_as_minus_h2": sp.simplify(B_own + s5.q_symbol("Q10") / sp.pi) == 0
              and sp.simplify(B_pap + s5.q_symbol("Q10") / sp.pi) == 0}
    lines = []
    w = lines.append
    w("W5 task step 5, part 2 (rule S6, s6_se.py): E_SE from our own coefficients, sums and expectation values")
    w("Units alpha^7 m. Estimates (u_num: numerical u of our inputs, combined linearly); He+ exact.")
    w("E_SE = A + B h2, h2 = E_2's coefficient (a symbol; no value of it is used here, NOTES 21g); B = -Q10/pi.")
    w(f"alpha^-1 = {s5.INV_ALPHA}, R_inf c = {s5.RINF_C_HZ} Hz (PYP21 Table 6 caption); 1 alpha^7 m = "
      f"{mp.nstr(const['unit_MHz'], 10)} MHz; lambda -> 1 (PYP21r line 1787)")
    if dry:
        w("DRY RUN: made-up inputs, a test of the machinery; no value of rule S6.")
    ident = d9["identity_ident"]["numerical_check_estimate"]
    results = {}
    for st in STATES:
        if dry:
            vals, g = dry_inputs(), {"dry_run": True}
        else:
            vals, g = s5.helium_inputs(st)
        sv, sg = spin_input(st, dry)
        vals["S_spin"] = sv
        guards.update({f"{st}: {k}": v for k, v in list(g.items()) + list(sg.items())})
        guards[f"{st}: finite"] = all(math.isfinite(v) and math.isfinite(u) for v, u in vals.values())
        a, u_a, _, budget = s5.evaluate(A_own, vals, const)
        a_p, _, _, _ = s5.evaluate(A_pap, vals, const)
        tol = (0.1 if dry else ident[st]["u_sum"]) / (15 * math.pi)
        guards[f"{st}: own and paper-basis forms agree within the identity's u"] = abs(float(a - a_p)) <= tol
        q10, u10 = vals["Q10"]
        b = -mp.mpf(q10) / mp.pi
        # parts, for the record
        c_shr = sp.sympify(d9["c_SHR_lambda_to_1"], locals=LOC).subs(LOC["LP"], sp.log(s5.SYM["alpha"]**-2 / 2))
        shr_term = mp.mpf(sp.N(c_shr.subs(s5.SYM["alpha"], sp.Float(const["alpha"], 40)), 35)) * mp.mpf(vals["S_HR"][0]) / mp.pi
        first = a - shr_term - mp.mpf(sv[0])
        results[st] = {"A": mp.nstr(a, 15), "u_num_A": f"{u_a:.2e}", "B": mp.nstr(b, 15), "u_B": f"{u10 / math.pi:.2e}",
                       "A_kHz": mp.nstr(a * const["unit_MHz"] * 1000, 10),
                       "u_num_A_kHz": f"{u_a * float(const['unit_MHz']) * 1000:.2e}",
                       "B_kHz": mp.nstr(b * const["unit_MHz"] * 1000, 10),
                       "A_paper_basis_form": mp.nstr(a_p, 15),
                       "parts": {"first_order_at_h2_0": mp.nstr(first, 15), "S_HR_term": mp.nstr(shr_term, 15),
                                 "S_spin": mp.nstr(mp.mpf(sv[0]), 15), "S_spin_u": f"{sv[1]:.2e}"},
                       "budget": budget}
    hv, hok, hform = heplus(match, const)
    guards["He+: (Z^6/pi)(E1S + delta) equals (Z^6/pi) F_H at ln(Lambda) = 2 ln(alpha)"] = hok
    results["He+(1S)"] = {"value": mp.nstr(hv, 15), "u_num": "0", "kHz": mp.nstr(hv * const["unit_MHz"] * 1000, 10),
                          "exact_form_lambda_kept": hform,
                          "note": "equals F_H by the matching (d7_matching.json); E_2 does not enter"}
    ok = all(bool(v) for k, v in guards.items() if not k.endswith("dry_run"))
    w("Guards: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    w(f"All guards pass: {ok}")
    if not ok and not dry:
        w("No value (a guard failed).")
        print("\n".join(lines))
        return 1
    w("")
    w(f"{'state':8} {'A':>20} {'u_num(A)':>9} {'B (x h2)':>18} {'u(B)':>9} {'A (kHz)':>16} {'B (kHz)':>14}")
    for st in STATES:
        r = results[st]
        w(f"{st:8} {r['A']:>20} {r['u_num_A']:>9} {r['B']:>18} {r['u_B']:>9} {r['A_kHz']:>16} {r['B_kHz']:>14}")
    if not dry:
        r = results["He+(1S)"]
        w(f"He+(1S): E_SE = {r['value']} ({r['kHz']} kHz), exact; equals F_H by the matching; E_2 does not enter")
    for st in STATES:
        p = results[st]["parts"]
        w(f"{st}: parts at h2 = 0: first-order {p['first_order_at_h2_0']}, S_HR term {p['S_HR_term']}, "
          f"S_spin {p['S_spin']} (u {p['S_spin_u']})")
        top = sorted(results[st]["budget"].items(), key=lambda kv: -kv[1]["contribution"])[:4]
        w(f"{st}: largest u parts of A: " + ", ".join(f"{k} {b['contribution']:.1e}" for k, b in top))
    text = "\n".join(lines)
    print(text)
    if not dry:
        out = {"rule": "S6", "label": "estimates (our coefficients, our S_HR and spin rows, our expectation values); "
                                      "rule S6 applied once; E_SE = A + B h2 with h2 a symbol; He+ exact",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "constants": {"inv_alpha": s5.INV_ALPHA, "Rinf_c_Hz": s5.RINF_C_HZ,
                             "unit_MHz": mp.nstr(const["unit_MHz"], 15)},
               "values": results}
        (HERE / "s6_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s6_values_output.txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
