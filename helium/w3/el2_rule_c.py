#!/usr/bin/env python3
"""W3 step 3: RULE E2c for E_L2 of helium 2^3S, on the repaired 3P family. Run 5 (2026-12-21). Every number is an
**estimate**. Rules E2a (el2_rule.py) and E2b (el2_rule_b.py) are not changed; this is a new rule, and it says
what it knows.

    python helium/w3/el2_rule_c.py --rows helium/w3/el2_pl2_rows --out helium/w3/el2_23S_c.json

WHY A NEW RULE. Rule E2b's u (0.159) has a known gap: it did not vary the low end of the ladder, the 'x' channel
or the spectator exponents, and run 4's exploratory rows showed that two of these matter (NOTES.md 12e). The same
rows showed why: the family had no exponent between the bulk functions (5/2) and the ladder's first rung (10).
With one rung at 5 every extension tested added 0.002 or less. Rule E2c takes its value on the family WITH that
rung and with the ladder to 20480, and measures every direction named so far on that family, at Omega_S = 10,
one step from a base that differs from the value's row only by one step in Omega_P.

WHAT I KNEW WHEN THIS RULE WAS WRITTEN (it is NOT blind)
- The published value: YPP18 Table 1 and PYP21 Table 1 print E_L2(2^3S) = 335.8675(36). Rule E2a gave 335.849
  (u 0.39; ours - published = -0.018), rule E2b 335.855 (u 0.159; -0.012). YPP22b Table 1's beta_L2 = 16.96335,
  which is E_L2 = 335.8650 with our constants.
- Every row of runs 3 and 4 and its extrapolation (el2_pl2_survey_run4.txt, el2_explore_run4.txt), among them the
  rows of the repaired family at Omega_S = 8, form L on grid M:
      S8/P6 with the rung at 5                  335.8781
      ... and a <= 2                            335.8800   (+0.0019)
      ... and rungs at 7/2 and 7                335.8798   (+0.0016)
      ... and the ladder to 20480               335.8794   (+0.0012)
      S8/P7 with the rung at 5                  335.8789   (+0.0008)
  and, WITHOUT the rung: the 'x' channel +0.0052, c <= 2 +0.0029, a third spectator exponent +0.0005 (at S8/P6);
  Omega_S 8 -> 10 -0.0197 and 10 -> 12 +0.0005 (at P6); the four forms on S10/P8 span 0.009, on the Omega_S = 8
  rows of the repaired family 0.028 (their 'L on hi' lies high).
- So I can predict this rule's outcome, and say so: est(V) near 335.860 (335.880 at Omega_S = 8 less 0.020), that
  is about 0.007 below the published value, and u between 0.03 and 0.05, with the tail forms and the 'x' channel
  as its largest terms. Every step seen so far is upward, so the value is more likely low than high.
- NOT known: any row of the list "new" below. None existed when this rule was pushed.
- Because the published value is known, this rule makes no new choice in the estimator: E0(K), the forms L and Q,
  the three grids, est(row) and the guards are those of rules E2a and E2b, imported unchanged. The value is NOT
  shifted by any step, although I expect every step to be upward. The directions are the list of run 4's hand-off
  (NOTES.md 12g, item 1), all of it.

ROWS (el2_pl2.py; order 8; "R" = the dense ladder with the rung at 5 and the rungs 10240 and 20480: 13 exponents
5, 10, 20, ..., 20480; a <= 1, c <= 1, spectators 4/5 and 5/2 unless said)
    new, computed after this rule is pushed (N_P in brackets):
        V     = S10/P7 on R            [864]   --omega-s 10 --omega-p 7 --low --extra 2
        W     = S10/P6 on R            [688]   --omega-s 10 --omega-p 6 --low --extra 2
        S12   = S12/P6 on R            [688]   --omega-s 12 --omega-p 6 --low --extra 2
        a2    = W with a <= 2          [870]   ... --amax 2
        c2    = W with c <= 2          [870]   ... --cmax 2
        half  = W, half-step ladder    [1048]  ... --ladder half        (22 exponents: 5, 10, 15, 20, 30, ..., 5120, 10240, 20480)
        low3  = W, rungs 7/2 and 7     [768]   ... --rung 7/2 --rung 7
        x     = W with the 'x' channel [1208]  ... --xchannel
        sp4   = W, spectator 4 as well [948]   ... --spectator 4
        notop = W without 10240, 20480 [608]   --omega-s 10 --omega-p 6 --low
    seen (run 3):  S8/P5 and S8/P5 at order 10 (the quadrature step, 3e-7)
File names: S10_P7_low_r12, S10_P6_low_r12, S12_P6_low_r12, S10_P6_low_r12_a2, _c2, _half, _x, _sp4,
S10_P6_low3_r12, S10_P6_low.

VALUE: est(V).

u, added linearly (PREREGISTRATION.md section 2 and rule R1 of NOTES.md); every step is taken whole and doubled:
  (a) Omega_P:          2 |est(V) - est(W)|
  (b) Omega_S:          2 |est(S12) - est(W)|
  (c) quadrature:       |est(S8/P5 order 10) - est(S8/P5)|       (run 3's rows)
  (d) powers a:         2 |est(a2) - est(W)|
  (e) ladder density:   2 |est(half) - est(W)|
  (l) low end:          2 |est(low3) - est(W)|
  (t) ladder top:       2 |est(W) - est(notop)|                  (the two top rungs as one step)
  (r) powers of r12:    2 |est(c2) - est(W)|
  (x) 'x' channel:      2 |est(x) - est(W)|
  (s) spectator:        2 |est(sp4) - est(W)|
  (f) tail:             the spread (largest minus smallest) of {L on M, Q on M, L on lo, L on hi} for row V
  (g) constants:        sum over A_2, B_2, C_2, D_2 of |est(V) with the constant moved by its u - est(V)|
  (h) E_L2(He+ 1s):     rho times its u (rule H: 1e-12)
If several steps repair one and the same lack of the base, u counts it several times; the rule accepts that.

GUARDS (any failure: no value)
  G1  every row used: check 1 (b by quadrature against the exact b) <= 1e-9; check 2 (J with the quadrature b)
      <= 1e-7; check 3 (spectrum against 512-bit solves) <= 1e-7.                           (rule E2b's limits)
  G2  row V: every residual of form L on grid M is below 0.002 in absolute value.          (as E2a)
  G3  check C5 on row V, with W as the basis step, by el2_rule.c5 unchanged.                (as E2a)
  G4  each new row is the basis this rule names (Omega_S, Omega_P, a, c, the ladder's exponents, the spectators,
      the 'x' channel, the order).

APPLYING IT. The rule is applied once, when all ten new rows exist. If this run ends before that, the missing rows
are computed by the next run with the commands above and the rule is applied then; until then no est() of a new
row is printed or looked at (the driver prints only its checks and sum rules). A new row that fails G1 means no
value; then a later rule must say so and say what it knows.

WHAT THIS RULE'S u DOES NOT COVER
  - a second step in each direction, and cross effects between directions (each is measured alone, one step from W);
  - a ladder beyond 20480 (run 4: its double-precision diagonalization fails check 3), other exponent pairs for
    the bulk sets, other spectator exponents than 4;
  - the tail beyond the two fit forms (the k^-3/2 coefficient of helium's w is fitted, not derived);
  - the double-precision diagonalization (check 3 measures it on the dipole response only);
  - the no-repulsion test of NOTES.md section 5 (item 5): this value has NOT passed it.
So the result is still not W3's final E_L2. Whether it meets the second milestone (u <= 0.035) is read off after
the rule is applied.

THEN, and only after el2_23S_c.json with the value is pushed: compare_el2.py --rule c compares it with YPP18
Table 1 and PYP21 Table 1 under the section 2 rule (an intermediate row of the preregistered E_L, not the
confirmatory total; the published number was already known, see above). beta_L2 follows by rule BL2
(el2_beta.py, unchanged, with this value as its input) and is pushed before compare_el2_beta.py --rule c is run.
"""
import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_rule as e2a  # noqa: E402  (the estimator, the fits and check C5 of rule E2a, unchanged)
import el2_rule_b as e2b  # noqa: E402  (the guard limits and the reading of a row's checks, unchanged)
import el2_tail  # noqa: E402

DENSE = ["10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]
TOP = ["10240", "20480"]
R = ["5"] + DENSE + TOP
HALF = ["5"] + sorted(DENSE + ["15", "30", "60", "120", "240", "480", "960", "1920", "3840"], key=float) + TOP
LOW3 = ["7/2", "5", "7"] + DENSE + TOP
SP = ["4/5", "5/2"]

NEED = {"V": "S10_P7_low_r12", "W": "S10_P6_low_r12", "S12": "S12_P6_low_r12", "a2": "S10_P6_low_r12_a2",
        "c2": "S10_P6_low_r12_c2", "half": "S10_P6_low_r12_half", "low3": "S10_P6_low3_r12",
        "x": "S10_P6_low_r12_x", "sp4": "S10_P6_low_r12_sp4", "notop": "S10_P6_low",
        "p5": "S8_P5", "order": "S8_P5_n10"}
NEW = ("V", "W", "S12", "a2", "c2", "half", "low3", "x", "sp4", "notop")


def _shape(omega_s, omega_p, ladder=R, amax=1, cmax=1, spectators=SP, xchannel=False):
    return {"omega_s": omega_s, "omega_p": omega_p, "amax": amax, "cmax": cmax, "ladder": list(ladder),
            "spectators": list(spectators), "xchannel": xchannel, "order": 8}


EXPECT = {"V": _shape(10, 7), "W": _shape(10, 6), "S12": _shape(12, 6), "a2": _shape(10, 6, amax=2),
          "c2": _shape(10, 6, cmax=2), "half": _shape(10, 6, ladder=HALF), "low3": _shape(10, 6, ladder=LOW3),
          "x": _shape(10, 6, xchannel=True), "sp4": _shape(10, 6, spectators=SP + ["4"]),
          "notop": _shape(10, 6, ladder=["5"] + DENSE)}
G1_LIMITS = e2b.G1_LIMITS
DIRECTIONS = (("(d) powers a", "a2", "a <= 2 at W"), ("(e) ladder density", "half", "half-step ladder at W"),
              ("(l) low end", "low3", "rungs 7/2 and 7 at W"), ("(r) powers of r12", "c2", "c <= 2 at W"),
              ("(x) 'x' channel", "x", "'x' channel at W"), ("(s) spectator", "sp4", "spectator 4 at W"))


def apply_rule(rows, c, cu):
    """rows: {file stem: row}. Returns the rule's result (value None if it gives none)."""
    missing = [n for n in NEED.values() if n not in rows]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    Rw = {k: rows[n] for k, n in NEED.items()}
    why = {}
    for k, want in EXPECT.items():       # G4: each new row is the basis the rule names
        r = Rw[k]
        got = {key: (list(r[key]) if isinstance(want[key], list) else r[key]) for key in want}
        if got != want:
            why.setdefault("wrong row", []).append({NEED[k]: got})
    for k, r in Rw.items():
        g = e2b.checks(r)
        if not all(v <= lim for v, lim in zip(g, G1_LIMITS)):
            why.setdefault("G1", []).append({NEED[k]: g})
    value, coef, resid = e2a.fit(Rw["V"], c)
    if max(abs(v) for v in resid) >= 0.002:
        why["G2"] = resid
    jV, jV1, jW = e2a.c5(Rw["V"], c), e2a.c5(Rw["V"], c, drop_last=True), e2a.c5(Rw["W"], c)
    c5_rows = {}
    for name in "ABCD":
        tol = 10 * abs(jV[name] - jV1[name]) + 2 * abs(jV[name] - jW[name])
        c5_rows[name] = {"fit_minus_exact": jV[name], "J_step": jV[name] - jV1[name], "basis_step": jV[name] - jW[name],
                         "tolerance": tol, "reproduced": abs(jV[name]) <= tol}
    if not all(v["reproduced"] for v in c5_rows.values()):
        why["G3"] = [k for k, v in c5_rows.items() if not v["reproduced"]]
    single = {name: e2a.c5(Rw["V"], c, free=(i,))[name] for i, name in enumerate("ABCD")}
    forms = {"L on M": value, "Q on M": e2a.fit(Rw["V"], c, "M", "Q")[0], "L on lo": e2a.fit(Rw["V"], c, "lo")[0],
             "L on hi": e2a.fit(Rw["V"], c, "hi")[0]}
    est = {NEED[k]: e2a.est(r, c) for k, r in Rw.items()}
    base = est[NEED["W"]]
    steps = {"Omega_P 6 -> 7 (V - W)": value - base,
             "Omega_S 10 -> 12 at W": est[NEED["S12"]] - base,
             "ladder top (W - notop)": base - est[NEED["notop"]]}
    for _, k, label in DIRECTIONS:
        steps[label] = est[NEED[k]] - base
    budget = {"(a) Omega_P": 2 * abs(steps["Omega_P 6 -> 7 (V - W)"]),
              "(b) Omega_S": 2 * abs(steps["Omega_S 10 -> 12 at W"]),
              "(c) quadrature order": abs(est[NEED["order"]] - est[NEED["p5"]]),
              "(t) ladder top": 2 * abs(steps["ladder top (W - notop)"])}
    for term, _, label in DIRECTIONS:
        budget[term] = 2 * abs(steps[label])
    budget["(f) tail forms and grids"] = max(forms.values()) - min(forms.values())
    budget["(g) constants"] = sum(abs(e2a.est(Rw["V"], e2a.moved(c, n, cu[n])) - value) for n in ("A2", "B2", "C2", "D2"))
    budget["(h) E_L2(He+)"] = el2_tail.rho(c["B2"]) * 1e-12
    u = sum(budget.values())
    out = {"value": None if why else value, "u": None if why else u, "est_V": value, "sum_of_budget": u,
           "second_milestone_u_at_most_0.035": bool(u <= 0.035),
           "budget": budget, "steps_signed": steps, "forms": forms,
           "fit_L_on_M": {"coefficients E, p, q, s": coef, "residuals": resid}, "est": est,
           "checks_1_2_3": {NEED[k]: e2b.checks(r) for k, r in Rw.items()},
           "E0_of_V": {str(K): e2a.e0(Rw["V"], K, c) for K in sorted({k for g in e2a.GRIDS.values() for k in g})},
           "check_C5_joint": c5_rows, "check_C5_one_constant_free_fit_minus_exact": single,
           "label": "estimate; rule E2c of el2_rule_c.py (see the rule's list of what its u does not cover)"}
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
        print("rule E2c is not applied: rows missing:", res["why"]["missing rows"])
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
