#!/usr/bin/env python3
"""W3 step 3: RULE E2b for E_L2 of helium 2^3S. Run 4 (2026-12-21). Every number is an **estimate**.
Rule E2a (el2_rule.py) is not changed; this is a new rule, and it says what it knows.

    python helium/w3/el2_rule_b.py --rows helium/w3/el2_pl2_rows --out helium/w3/el2_23S_b.json

WHY A NEW RULE. Rule E2a measured two directions of the 3P basis (the powers a and the ladder density) at the base
S8/P5, which is not converged; they made up 0.31 of its u = 0.39. It did not vary the top of the ladder or the
powers of r12, and its steps in Omega_P and Omega_S were 6 -> 7 and 8 -> 10. Rule E2b measures each direction at a
base that is converged in the other directions (Omega_P = 6), and takes one more step in Omega_P and in Omega_S.

WHAT I KNEW WHEN THIS RULE WAS WRITTEN (it is NOT blind)
- The published value: YPP18 Table 1 and PYP21 Table 1 print E_L2(2^3S) = 335.8675(36), and run 3's comparison
  gave ours (rule E2a) = 335.849 with u 0.39, ours - published = -0.018.
- Every row of run 3 and its extrapolation (el2_pl2_survey.txt), form L on grid M:
      S8/P4 334.8605   S8/P5 335.7820   S8/P6 335.8535   S8/P7 335.8691   S10/P6 335.8338   S10/P7 335.8494
      S8/P5 a <= 2 335.8561   S8/P5 half 335.8623   S8/P5 c <= 2 335.7933   S8/P5 without the top rung 335.7391
  So I know: the step P6 -> P7 is +0.0156 at both Omega_S; the step S8 -> S10 is -0.0197 at P6; and each extension
  of S8/P5 moved the estimate up, by about as much as P5 -> P6 did (+0.0715).
- NOT known: any row of the list "new" below. None existed when this rule was pushed.
- Because the published value is known, this rule makes no new choice in the estimator: E0(K), the forms L and Q,
  the three grids, est(row) and the guards G2 and G3 are those of rule E2a, taken from el2_rule.py unchanged. The
  directions are those of run 3's hand-off list (NOTES.md 11i; written after run 3's comparison). Not in this
  rule, for lack of time on the runner: a spectator exponent, R3c's 'x' channel, a step at the low end of the
  ladder (see the list at the end).

ROWS (el2_pl2.py; dense ladder 10 ... 5120, a <= 1, c <= 1, order 8 unless said)
    new, computed after this rule is pushed:
        V     = S10/P8                      --omega-s 10 --omega-p 8
        S12   = S12/P6                      --omega-s 12 --omega-p 6
        a2    = S8/P6 with a <= 2           --omega-s 8 --omega-p 6 --amax 2
        c2    = S8/P6 with c <= 2           --omega-s 8 --omega-p 6 --cmax 2
        half  = S8/P6, half-step ladder     --omega-s 8 --omega-p 6 --ladder half
        top   = S8/P6, ladder to 20480      --omega-s 8 --omega-p 6 --extra 2
    seen (run 3):  W = S10/P7,  S10/P6,  B = S8/P6,  S8/P5,  S8/P5 at order 10
The direction rows are taken at Omega_S = 8 because they cost about a third less there, and the one step that
exists at both Omega_S (P6 -> P7) is the same at both to four decimals.

VALUE: est(V), the row with the largest Omega_P at Omega_S = 10.

u, added linearly (PREREGISTRATION.md section 2 and rule R1 of NOTES.md):
  (a) Omega_P:        2 |est(V) - est(W)|
  (b) Omega_S:        2 |est(S12) - est(S10/P6)|
  (c) quadrature:     |est(S8/P5 order 10) - est(S8/P5)|      (run 3's rows; 3e-7 there)
  (d) powers a:       2 |est(a2) - est(B)|                    (one step: twice its whole effect)
  (e) ladder density: 2 |est(half) - est(B)|                  (one step: twice its whole effect)
  (t) ladder top:     2 |est(top) - est(B)|                   (two more rungs as one step: twice its whole effect)
  (r) powers of r12:  2 |est(c2) - est(B)|                    (one step: twice its whole effect)
  (f) tail:           the spread (largest minus smallest) of {L on M, Q on M, L on lo, L on hi} for row V
  (g) constants:      sum over A_2, B_2, C_2, D_2 of |est(V) with the constant moved by its u - est(V)|
  (h) E_L2(He+ 1s):   rho times its u (rule H: 1e-12)
The value is NOT shifted by any of the steps (d) to (r): it is the row V as it stands, and each step enters u
whole and doubled. If the steps (d), (e), (t), (r) repair one and the same lack of the base, u counts it four times;
the rule accepts that.

GUARDS (any failure: no value)
  G1  every row used: check 1 (b by quadrature against the exact b) <= 1e-9; check 2 (J with the quadrature b)
      <= 1e-7; check 3 (spectrum against 512-bit solves) <= 1e-7. (E2a had 1e-9 for check 2. The half-step ladder
      gave 1e-10 at S8/P5 and is worse conditioned at P6; 1e-7 of the response is 3e-5 of E_L2, far below any
      term of u that matters here. Decided before the row exists.)
  G2  row V: every residual of form L on grid M is below 0.002 in absolute value.          (as E2a)
  G3  check C5 on row V, with W as the basis step, by el2_rule.c5 unchanged.                (as E2a)

APPLYING IT. The rule is applied once, when all six new rows exist. If this run ends before that, the missing rows
are computed by the next run with the commands above and the rule is applied then; until then no est() of a new
row is printed or looked at (the driver prints only its checks and sum rules). A new row that fails G1 means no
value; then a later rule must say so and say what it knows.

WHAT THIS RULE'S u DOES NOT COVER
  - directions no row varies: the spectator exponents (4/5 and 5/2 only), functions with the vector on the
    electron that is not steep (R3c's 'x' channel), the low end of the ladder (10), other exponent pairs for the
    bulk sets, a second step in each of (d) to (r);
  - cross effects: each direction is measured alone, at Omega_P = 6 and Omega_S = 8, not at the value's row;
  - the tail beyond the two fit forms (the k^-3/2 coefficient of helium's w is fitted, not derived);
  - the double-precision diagonalization (check 3 measures it on the dipole response only);
  - the no-repulsion test of NOTES.md section 5 (item 5): this value has NOT passed it.
So the result is still not W3's final E_L2. Whether it meets the second milestone (u <= 0.035) is read off after
the rule is applied; with (f) = 0.012 on row S10/P7, I do not expect it to.

THEN, and only after el2_23S_b.json with the value is pushed: compare_el2.py --rule b compares it with YPP18
Table 1 and PYP21 Table 1 under the section 2 rule (an intermediate row of the preregistered E_L, not the
confirmatory total; the published number was already known, see above).
"""
import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_rule as e2a  # noqa: E402  (the estimator, the fits and check C5 of rule E2a, unchanged)
import el2_tail  # noqa: E402

NEED = {"V": "S10_P8", "W": "S10_P7", "s10p6": "S10_P6", "S12": "S12_P6", "B": "S8_P6", "a2": "S8_P6_a2",
        "c2": "S8_P6_c2", "half": "S8_P6_half", "top": "S8_P6_r12", "p5": "S8_P5", "order": "S8_P5_n10"}
NEW = ("V", "S12", "a2", "c2", "half", "top")
EXPECT = {"V": {"omega_s": 10, "omega_p": 8, "amax": 1, "cmax": 1, "rungs": 10},
          "S12": {"omega_s": 12, "omega_p": 6, "amax": 1, "cmax": 1, "rungs": 10},
          "a2": {"omega_s": 8, "omega_p": 6, "amax": 2, "cmax": 1, "rungs": 10},
          "c2": {"omega_s": 8, "omega_p": 6, "amax": 1, "cmax": 2, "rungs": 10},
          "half": {"omega_s": 8, "omega_p": 6, "amax": 1, "cmax": 1, "rungs": 19},
          "top": {"omega_s": 8, "omega_p": 6, "amax": 1, "cmax": 1, "rungs": 12}}
G1_LIMITS = (1e-9, 1e-7, 1e-7)


def checks(row):
    return (max(row["check1_b_quadrature_error"].values()), max(abs(v) for v in row["check2_J_quadrature_b_relative"]),
            max(abs(v) for v in row["check3_J_spectrum_minus_solve_relative"]))


def apply_rule(rows, c, cu):
    """rows: {file stem: row}. Returns the rule's result (value None if it gives none)."""
    missing = [n for n in NEED.values() if n not in rows]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    R = {k: rows[n] for k, n in NEED.items()}
    why = {}
    for k, want in EXPECT.items():       # each new row is the basis the rule names
        r = R[k]
        got = {"omega_s": r["omega_s"], "omega_p": r["omega_p"], "amax": r["amax"], "cmax": r["cmax"],
               "rungs": len(r["ladder"])}
        if got != want or r["order"] != 8:
            why.setdefault("wrong row", []).append({NEED[k]: got})
    for k, r in R.items():
        g = checks(r)
        if not all(v <= lim for v, lim in zip(g, G1_LIMITS)):
            why.setdefault("G1", []).append({NEED[k]: g})
    value, coef, resid = e2a.fit(R["V"], c)
    if max(abs(v) for v in resid) >= 0.002:
        why["G2"] = resid
    jV, jV1, jW = e2a.c5(R["V"], c), e2a.c5(R["V"], c, drop_last=True), e2a.c5(R["W"], c)
    c5_rows = {}
    for name in "ABCD":
        tol = 10 * abs(jV[name] - jV1[name]) + 2 * abs(jV[name] - jW[name])
        c5_rows[name] = {"fit_minus_exact": jV[name], "J_step": jV[name] - jV1[name], "basis_step": jV[name] - jW[name],
                         "tolerance": tol, "reproduced": abs(jV[name]) <= tol}
    if not all(v["reproduced"] for v in c5_rows.values()):
        why["G3"] = [k for k, v in c5_rows.items() if not v["reproduced"]]
    single = {name: e2a.c5(R["V"], c, free=(i,))[name] for i, name in enumerate("ABCD")}
    forms = {"L on M": value, "Q on M": e2a.fit(R["V"], c, "M", "Q")[0], "L on lo": e2a.fit(R["V"], c, "lo")[0],
             "L on hi": e2a.fit(R["V"], c, "hi")[0]}
    est = {NEED[k]: e2a.est(r, c) for k, r in R.items()}
    base = est[NEED["B"]]
    steps = {"Omega_P 7 -> 8 (V - W)": value - est[NEED["W"]],
             "Omega_S 10 -> 12 at P6": est[NEED["S12"]] - est[NEED["s10p6"]],
             "a <= 2 at S8/P6": est[NEED["a2"]] - base,
             "half-step ladder at S8/P6": est[NEED["half"]] - base,
             "ladder to 20480 at S8/P6": est[NEED["top"]] - base,
             "c <= 2 at S8/P6": est[NEED["c2"]] - base}
    budget = {"(a) Omega_P": 2 * abs(steps["Omega_P 7 -> 8 (V - W)"]),
              "(b) Omega_S": 2 * abs(steps["Omega_S 10 -> 12 at P6"]),
              "(c) quadrature order": abs(est[NEED["order"]] - est[NEED["p5"]]),
              "(d) powers a": 2 * abs(steps["a <= 2 at S8/P6"]),
              "(e) ladder density": 2 * abs(steps["half-step ladder at S8/P6"]),
              "(t) ladder top": 2 * abs(steps["ladder to 20480 at S8/P6"]),
              "(r) powers of r12": 2 * abs(steps["c <= 2 at S8/P6"]),
              "(f) tail forms and grids": max(forms.values()) - min(forms.values()),
              "(g) constants": sum(abs(e2a.est(R["V"], e2a.moved(c, n, cu[n])) - value) for n in ("A2", "B2", "C2", "D2")),
              "(h) E_L2(He+)": el2_tail.rho(c["B2"]) * 1e-12}
    u = sum(budget.values())
    out = {"value": None if why else value, "u": None if why else u, "est_V": value, "sum_of_budget": u,
           "second_milestone_u_at_most_0.035": bool(u <= 0.035),
           "budget": budget, "steps_signed": steps, "forms": forms,
           "fit_L_on_M": {"coefficients E, p, q, s": coef, "residuals": resid}, "est": est,
           "checks_1_2_3": {NEED[k]: checks(r) for k, r in R.items()},
           "E0_of_V": {str(K): e2a.e0(R["V"], K, c) for K in sorted({k for g in e2a.GRIDS.values() for k in g})},
           "check_C5_joint": c5_rows, "check_C5_one_constant_free_fit_minus_exact": single,
           "label": "estimate; rule E2b of el2_rule_b.py (see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default=str(HERE / "el2_pl2_rows"))
    ap.add_argument("--out")
    args = ap.parse_args()
    rows = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.rows).glob("*.json"))}
    c, cu = e2a.load_constants()
    res = apply_rule(rows, c, cu)
    if res["value"] is None and "missing rows" in res.get("why", {}):
        print("rule E2b is not applied: rows missing:", res["why"]["missing rows"])
        return
    out = {"state": "2^3S", "quantity": "E_L2 (alpha^7 m; YPP18 label eqL2)", "rule": res,
           "constants": c, "constants_u": cu, "rho": el2_tail.rho(c["B2"]), "E_L2_He+": float(el2_tail.el2_hydrogen()),
           "rows": {n: {k: r[k] for k in ("omega_s", "omega_p", "amax", "cmax", "order", "N_P", "N_S", "trk", "closure")}
                    | {"rungs": len(r["ladder"])} for n, r in rows.items()}}
    print(json.dumps({k: v for k, v in res.items() if k not in ("E0_of_V",)}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
