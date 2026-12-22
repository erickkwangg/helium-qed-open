#!/usr/bin/env python3
"""W3 step 4: RULE E2P for E_L2 of helium 2^3P, from rows of el2_p_pl2.py. Run 15 (2026-12-22).
Every number is an **estimate**. This file is pushed before the rows named "new" below exist and before any
E0(K), any fit of a row or any estimate of E_L2 of 2^3P has been formed.

    python helium/w3/el2_p_rule.py --smoke                      # runs the code on SEEN rows and prints NO number
    python helium/w3/el2_p_rule.py --out helium/w3/el2_23P.json # the rule, once, when the new rows exist

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (rule R0 of NOTES.md)
- Published numbers: THE LEAD IS NOT BLIND. Run 2 printed the published E_L2 of 2^3P (YPP18 Table 1), run 8 all of
  that table's 2^3P column. In this run (15) no published value of 2^3P was before me when this file was written;
  I did not open the targets file beyond the names of its records. That is why every choice is fixed here: the
  form, the grids, the rows, the terms of u, the limits.
- Our own rows of 2^3P: every stored row of el2_p_trial_rows/ and el2_p_pl2_rows/ (runs 12 to 14), their sum
  rules and checks, and DIFFERENCES between two rows only: the steps of NOTES.md 22d, 22e and 22i, among them the
  change of a fitted limit between two rows for the forms and grids used below. No E0(K), no fit of a single row
  and no estimate of E_L2 of 2^3P was formed in runs 12 to 14 or in this run before the push.
- So I know every term of u that is made of seen rows, and say so: the family terms (b) sum to 0.077 (LW on G9:
  -0.0017, -0.0127, -0.0189, -0.0030, -0.0002, -0.0022, each doubled), the state's step from Omega = 10 is
  +0.0116 (0.023 doubled), the quadrature term is 4e-9. Not known: the value; the forms' spread (f) on any row;
  the row T's step; the residuals and check C5 on any 2^3P row.
- In this run, before the push, on SEEN rows: the built-in checks 1 to 3, the guards on the state and the one
  negative omega of every stored row (the limits of G1 to G3 are set from them); the quantity Delta(k) of guard G5
  on S12_O4, S10_O4, S6_O4 (a check of the four constants against the response, not a fit: +1.31, +0.71, +0.09 at
  k = 300, 1000, 3000 on S12_O4); and el2_estimator_test.py, which uses no helium number.
- This file's own code before the push: tests/test_w3_el2_p_rule.py on made-up rows (a known limit is returned),
  and --smoke on seen rows in place of the new ones, which prints only that the code ran.
- What I expect: u between 0.12 and 0.2, with the family terms (0.077), the state (0.023 or more) and the forms'
  spread as its largest terms. That is E_L2's share of the first target (u(E_L) <= 0.35), not the second (0.035).

THE ESTIMATOR (el2_p_pl2.e0 and el2_p_pl2.fit, written and tested in run 14; rule E2a's estimator with the
principal value, on the form that rule E3b chose)
    E0(K) = (4/3 pi) [PV int_0^K k P_N dk - (A_2 K + 2 B_2 sqrt K + (C_2/2) ln^2 K + D_2 ln K) + rho T_H(K)],
            rho = B_2(2^3P)/B_2(He+ 1s) = 0.9887, T_H: the exact He+(1s) tail (el2_tail.t_hydrogen);
            the principal value in closed form from the row's pseudostates (el2_p_pl2.low_integral);
    form LW:  E0(K) = E - p x - x^2 (q + s ln K) + m K/1000,      x = K^-1/2, least squares, equal weights;
    est(row) = E of form LW on the grid G9: K = 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000.
Constants: A_2 of rule A2P (run 12), B_2, C_2, D_2 of rule D2 (run 2), read by el2_p_pl2.constants.
Why the linear term: a basis that lacks weight far below K, or a state whose own A_2 is not the true one, shifts
k P_N by a constant and E0(K) by a term linear in K (NOTES.md 15b, 22d, 22e). With the term m K any constant in
k P_N drops out of est, so A_2 does not enter the value.

ROWS (el2_p_pl2.py build; order 8; the ladder 5, 10, ..., 5120; a <= 1; check 3 at 512 bits)
  new, computed after this file is pushed:
    V = el2_p_pl2_rows/S12_O5.json        --omega-s 12 --omega 5
        the standard state at Omega = 12 (910 functions) on run 14's base family (525 + 266 + 598 functions)
    T = el2_p_pl2_rows/S8t_1_1_O4.json    --omega-s 8 --third 1 1 --omega 4
        the state with the third exponent pair (1, 1) at Omega = 8 (495 functions) on the family with bulk
        Omega = 4 (375 + 189 + 417 functions), the family of S12_O4
  seen:
    S12 = S12_O4, S10 = S10_O4 (the standard state at Omega = 12 and 10 on the family with bulk Omega = 4);
    with the state at Omega = 6: B = S6_O5_r11_xb (the base family), S6_O6_s5, S6_O6_r11_xb, S6_O5_r11_cross_xb,
    S6_O5_a2, S6_O5_c1, S6_O5_r13_xb, S6_O4, S6_O4_n10.

VALUE: est(V).

u, added linearly (PREREGISTRATION.md section 2, rule R1 of NOTES.md):
  (a) the state: the LARGER of
        2 |est(S12) - est(S10)|       the last step of the standard sequence (seen: 0.023), and
        2 |est(T) - est(S12)|         a state of another kind, whose own A_2 errs to the other side
                                      (-4.7e-6 against +2.6e-6; NOTES.md 22i). Both measure one lack, so the
                                      larger is taken, not the sum.
  (b) the family, one step from the base B in each direction, each 2 |est(step) - est(from)|, state at Omega = 6:
        bulk sets Omega 5 -> 6            S6_O6_s5 from B
        steep powers 5 -> 6               S6_O6_r11_xb from S6_O6_s5
        the other spectator               S6_O5_r11_cross_xb from B
        a <= 2 on the steep electron      S6_O5_a2 from B
        one more power of r12             S6_O5_c1 from B
        the ladder's top to 20480         S6_O5_r13_xb from B
  (c) quadrature order 8 -> 10:  |est(S6_O4_n10) - est(S6_O4)|
  (f) forms and grids: the spread (largest minus smallest) for V of seven estimates, rule E3b's seven:
        LW on G9 (the value), QW on G9, LW on M (200 ... 2000), LW on hi (300 ... 3000), LW on K = 300 ... 5000,
        and two that take the constant shift from check C5's fit instead of from the term m K: form L on M with
        A_2 replaced by A_2 + dA, dA from the fit with A alone free ("A1") and from the joint fit ("A7").
      The forms L and Q without any shift are reported and NOT part of u: I know from the steps of 22d and 22e
      that they are biased when weight is missing (one step of the family moves them by up to 0.07, and by 0.019
      at most with the linear term).
  (g) constants: sum over A_2, B_2, C_2, D_2 of |est(V) with the constant moved by its u - est(V)| (rho moves
      with B_2)
  (h) E_L2(He+ 1s): rho times its u (rule H)
  (t) the estimator on the exactly known case (el2_estimator_test.json, made before this push; a 1s ion of
      charge near 2 with He+ as its tail model; no weight is missing there, so it measures what the extra
      parameter costs): the largest |LW on G9 - exact| of lam = 0.98, 1.01 and 1.02.
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used: check 1 <= 1e-9 (seen: 1.7e-10 or better); check 2 <= 1e-7 (seen: 4.4e-10 or better; rule
      E2b's limits); check 3 <= 1e-7 on every row of el2_p_pl2.py (seen: 2.6e-9 or better), and V and T must
      have it. The four rows of el2_p_trial.py (B, S6_O6_r11_xb, S6_O5_r11_cross_xb, S6_O5_r13_xb) were made
      without check 3; they enter u only, never the value. THIS IS WEAKER than "check 3 on every row".
  G2  the state of V and of T on the row's quadrature: |norm - 1| <= 1e-7 and |<T> - exact| <= 1e-6 (seen on
      every stored row: 9.2e-9 and 5.1e-8; the state that broke down in run 14 had 8.3e-6 and 7.9e-5).
  G3  every row used has exactly one negative omega, in the 3S^e family, within 1e-6 of -0.042065 (the 2^3S
      state below 2^3P; seen: -0.0420652 on every row).
  G4  row V: the largest residual of form LW on G9 is below 2e-3 (rule E2a's limit; its size is not seen on any
      2^3P row).
  G5  row V, a test of the four constants against the response itself that is not a fit (rule E1a's G3): at
      k = 300, 1000, 3000,   Delta(k) = rest(k) - rho rest_H(k),
      rest = k (k P_N - A - B_2/sqrt k) - C_2 ln k - D_2 (A: the row's own A_2; rest_H: the same for the exact
      He+ response) must satisfy |Delta| <= 3. Seen on S12_O4: +1.31, +0.71, +0.09. C_2 ln k + D_2 is 824 at
      k = 1000, so this tests that sum to 0.4 per cent: gross errors only (a factor, a sign).
  G6  V and T are the bases this rule names (the state's Omega, size and exponent pairs, the family's options,
      the numbers of functions, the order).
  Reported, NOT a guard: check C5 as rules E2a and E3b made it (a joint free fit of A, B, C, D to k P_N minus the
      scaled He+ response on 24 points in [100, 2000], with seven and six terms). I have not seen this fit on any
      2^3P row and will not guess a limit for it: guessed limits cost rules E3a and S2 their values.

WHAT THIS RULE'S u DOES NOT COVER (known gaps)
  - more than one step in each direction of the family, and cross effects of two directions; every family step is
    measured with the state at Omega = 6 and the state's steps on the smaller family (bulk Omega = 4);
  - directions no row varies: half steps of the ladder, a rung below 5, a third spectator exponent, the bulk
    Omega of one family alone, other exponent pairs for the bulk sets;
  - if the remainder of 2^3P has terms that the forms lack, the spread (f) does not show them; the exactly known
    case of (t) is a 1s state, not a 2p one;
  - D_2 is YPP18's formula with our operator values (rule D2, run 2): if the formula were incomplete for a P
    state at the level G5 and C5 cannot see, our value and the published one would share the error;
  - the double-precision diagonalization beyond check 3, and check 3 itself on the four trial rows;
  - the no-repulsion test of NOTES.md section 5 (item 5): this value has NOT passed it.

THEN, and only after el2_23P.json with the value is pushed: compare_el2_p.py compares it with YPP18 Table 1 and
PYP21 Table 1 under the section 2 rule. E_L2 of 2^3P is an intermediate row of the preregistered E_L, not the
confirmatory total.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_p_pl2 as m  # noqa: E402
import el2_tail  # noqa: E402

GRIDS = dict(m.GRIDS, wide=[300, 500, 700, 1000, 1500, 2000, 3000, 5000])
NEED = {"V": "S12_O5", "T": "S8t_1_1_O4", "S12": "S12_O4", "S10": "S10_O4", "B": "S6_O5_r11_xb",
        "bulk": "S6_O6_s5", "steep": "S6_O6_r11_xb", "spectator": "S6_O5_r11_cross_xb", "a2": "S6_O5_a2",
        "c1": "S6_O5_c1", "top": "S6_O5_r13_xb", "q8": "S6_O4", "q10": "S6_O4_n10"}
NEW = ("V", "T")
TRIAL_ROWS = ("B", "steep", "spectator", "top")          # rows of el2_p_trial.py: no check 3
FAMILY_STEPS = (("(b) bulk sets Omega 5 -> 6", "bulk", "B"), ("(b) steep powers 5 -> 6", "steep", "bulk"),
                ("(b) the other spectator", "spectator", "B"), ("(b) a <= 2 on the steep electron", "a2", "B"),
                ("(b) one more power of r12", "c1", "B"), ("(b) the ladder's top to 20480", "top", "B"))
STANDARD_SETS = [["3/5", "2"], ["5/2", "5/2"]]
_COMMON = {"rungs": m.LADDER, "order": 8, "cross": False, "amax": 1, "cplus": 0, "spectators": [], "omega_family": {}}
EXPECT = {"V": dict(_COMMON, omega_s=12, N_state=910, state_sets=STANDARD_SETS, omega=5, steep_omega=5, N=[525, 266, 598]),
          "T": dict(_COMMON, omega_s=8, N_state=495, state_sets=STANDARD_SETS + [["1", "1"]], omega=4, steep_omega=4,
                    N=[375, 189, 417])}
LIMITS = {"check1": 1e-9, "check2": 1e-7, "check3": 1e-7, "state_norm": 1e-7, "state_T": 1e-6, "omega_2S": -0.042065,
          "omega_2S_window": 1e-6, "residual": 2e-3, "delta": 3.0}
# --smoke: SEEN rows in place of the new ones (a diagnostic of the code; prints no number; not the rule)
SMOKE = {"V": "S12_O4", "T": "S6t_1_1_O4"}
CAL_LAMS = ("0.98", "1.01", "1.02")
DELTA_KS = (300.0, 1000.0, 3000.0)


def moved(c, name, du):
    out = dict(c)
    out[name] = c[name] + du
    return out


def fit_row(row, c, form="LW", grid="G9"):
    """(E, coefficients, residuals) of the fit of the row's E0(K) on a grid."""
    Ks = GRIDS[grid]
    return m.fit(Ks, [m.e0(row, K, c) for K in Ks], form)


def est(row, c, form="LW", grid="G9"):
    return fit_row(row, c, form, grid)[0]


def c5(row, c, drop_last=False, free=(0, 1, 2, 3)):
    """el2_rule.c5 for a row of el2_p_pl2.py: a free fit of d(k) = k P_N - rho k P_H on 24 geometric points in
    [100, 2000]; returns fit - exact for the free constants among (A, B, C, D)."""
    ks = np.geomspace(100, 2000, 24)
    rho = el2_tail.rho(c["B2"])
    h = el2_tail.hydrogen_constants()
    d = m.kp(row, ks) - rho * np.array([el2_tail._kp_h(float(k)) for k in ks])
    exact = [c["A2"] - rho * h["A"], 0.0, 0.0, c["D2"] - rho * h["D"]]
    basis = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks]
    tail = [ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        tail = tail[:-1]
    rhs = d - sum(exact[i] * basis[i] for i in range(4) if i not in free)
    M = np.stack([basis[i] for i in free] + tail, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef, *_ = np.linalg.lstsq(M / scale, rhs, rcond=None)
    coef = coef / scale
    return {"ABCD"[i]: float(coef[n] - exact[i]) for n, i in enumerate(free)}


def est_c5(row, c, free):
    """Form L on grid M with A_2 + dA in place of A_2, dA from check C5's fit."""
    dA = c5(row, c, free=free)["A"]
    return est(row, moved(c, "A2", dA), "L", "M"), dA


def variants(row, c):
    out = {"LW on G9": est(row, c), "QW on G9": est(row, c, "QW", "G9"), "LW on M": est(row, c, "LW", "M"),
           "LW on hi": est(row, c, "LW", "hi"), "LW on 300...5000": est(row, c, "LW", "wide")}
    out["A1"], dA1 = est_c5(row, c, (0,))
    out["A7"], dA7 = est_c5(row, c, (0, 1, 2, 3))
    return out, {"A alone free": dA1, "joint fit": dA7}


def delta(row, c, ks=DELTA_KS):
    """Guard G5: rest(k) - rho rest_H(k) with the row's own A_2."""
    h = el2_tail.hydrogen_constants()
    rho = el2_tail.rho(c["B2"])
    out = []
    for k in ks:
        rest = k * (float(m.kp(row, [k])[0]) - row["A2_own"] - c["B2"] / math.sqrt(k)) - c["C2"] * math.log(k) - c["D2"]
        rest_h = k * (el2_tail._kp_h(float(k)) - h["A"] - h["B"] / math.sqrt(k)) - h["C"] * math.log(k) - h["D"]
        out.append(rest - rho * rest_h)
    return out


def negative_omegas(row):
    return {fam: [o for o in part["omegas"] if o < 0] for fam, part in row["families"].items()}


def shape(row):
    return {"rungs": row["rungs"], "order": row["order"], "cross": bool(row.get("cross")), "amax": row.get("amax", 1),
            "cplus": row.get("cplus", 0), "spectators": row.get("spectators", []), "omega_family": row.get("omega_family", {}),
            "omega_s": row["omega_s"], "N_state": row["N_state"], "state_sets": row.get("state_sets"), "omega": row["omega"],
            "steep_omega": row.get("steep_omega"), "N": [row["families"][f]["N"] for f in ("S", "Pe", "D")]}


def guards(R, c, new=NEW, expect=EXPECT, need=NEED):
    """{guard: what failed}; empty if all pass. Also returns the numbers looked at."""
    why, seen = {}, {"checks": {}, "negative_omega": {}}
    for k, r in R.items():
        c1, c2, c3 = m.checks(r)
        seen["checks"][need[k]] = [c1, c2, c3]
        ok = c1 is not None and c1 <= LIMITS["check1"] and c2 <= LIMITS["check2"]
        if c3 is not None:
            ok = ok and c3 <= LIMITS["check3"]
        elif k not in TRIAL_ROWS:                     # a row of el2_p_pl2.py must have check 3
            ok = False
        if not ok:
            why.setdefault("G1", []).append(need[k])
        neg = negative_omegas(r)
        seen["negative_omega"][need[k]] = neg
        if not (len(neg["S"]) == 1 and not neg["Pe"] and not neg["D"]
                and abs(neg["S"][0] - LIMITS["omega_2S"]) <= LIMITS["omega_2S_window"]):
            why.setdefault("G3", []).append(need[k])
    seen["state"] = {need[k]: R[k].get("A2_own_guards") for k in new}
    for k in new:
        g = R[k].get("A2_own_guards") or {}
        if not (abs(g.get("norm_rel", 1.0)) <= LIMITS["state_norm"] and abs(g.get("T_minus_exact", 1.0)) <= LIMITS["state_T"]):
            why.setdefault("G2", []).append(need[k])
        if expect is not None and shape(R[k]) != expect[k]:
            why.setdefault("G6", []).append({need[k]: shape(R[k])})
    return why, seen


def apply_rule(rows, c, cu, need=NEED, expect=EXPECT):
    missing = [n for n in need.values() if n not in rows]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    R = {k: rows[n] for k, n in need.items()}
    why, seen = guards(R, c, expect=expect, need=need)
    value, coef, resid = fit_row(R["V"], c)
    if max(abs(v) for v in resid) >= LIMITS["residual"]:
        why["G4"] = resid
    dl = delta(R["V"], c)
    if max(abs(v) for v in dl) > LIMITS["delta"]:
        why["G5"] = dl
    e = {k: est(r, c) for k, r in R.items()}
    forms, dA = variants(R["V"], c)
    cal = json.loads((HERE / "el2_estimator_test.json").read_text())
    he_u = float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L2"]["u"])
    rho = el2_tail.rho(c["B2"])
    state_terms = {"2 |est(S12) - est(S10)|": 2 * abs(e["S12"] - e["S10"]), "2 |est(T) - est(S12)|": 2 * abs(e["T"] - e["S12"])}
    budget = {"(a) the state": max(state_terms.values())}
    for name, row, base in FAMILY_STEPS:
        budget[name] = 2 * abs(e[row] - e[base])
    budget.update({
        "(c) quadrature order": abs(e["q10"] - e["q8"]),
        "(f) forms and grids": max(forms.values()) - min(forms.values()),
        "(g) constants": sum(abs(est(R["V"], moved(c, n, cu[n])) - value) for n in ("A2", "B2", "C2", "D2")),
        "(h) E_L2(He+)": rho * he_u,
        "(t) estimator on the exactly known case": max(abs(cal[k]["LW on G9 minus exact"]) for k in CAL_LAMS)})
    j7, j6 = c5(R["V"], c), c5(R["V"], c, drop_last=True)
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "sum_of_budget": sum(budget.values()), "budget": budget, "state_terms": state_terms, "forms": forms,
           "constant_shift_dA": dA,
           "reported_not_in_u": {"L on M": est(R["V"], c, "L", "M"), "Q on M": est(R["V"], c, "Q", "M"),
                                 "LW on G9 with the row's own A_2": est(R["V"], moved(c, "A2", R["V"]["A2_own"] - c["A2"]))},
           "fit_LW_on_G9": {"coefficients E, p, q, s, m": coef, "residuals": resid},
           "exact_case_p_of_LW_on_G9": {k: cal[k]["LW on G9 p"] for k in CAL_LAMS},
           "est": {need[k]: v for k, v in e.items()},
           "steps_signed": {"S12 - S10": e["S12"] - e["S10"], "T - S12": e["T"] - e["S12"],
                            **{name: e[row] - e[base] for name, row, base in FAMILY_STEPS}, "order 10 - order 8": e["q10"] - e["q8"]},
           "E0_of_V": {str(K): m.e0(R["V"], K, c) for K in sorted({k for g in GRIDS.values() for k in g})},
           "G5_delta_at_300_1000_3000": dl,
           "check_C5_joint_reported": {n: {"fit_minus_exact": j7[n], "six_terms": j6[n]} for n in "ABCD"},
           "guards_seen": seen,
           "label": "estimate; rule E2P of el2_p_rule.py (see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def load_rows():
    rows = {}
    for folder in ("el2_p_pl2_rows", "el2_p_trial_rows"):
        for p in sorted((HERE / folder).glob("*.json")):
            assert p.stem not in rows, p.stem
            rows[p.stem] = json.loads(p.read_text())
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--smoke", action="store_true", help="SEEN rows in place of V and T; prints no number")
    args = ap.parse_args()
    rows = load_rows()
    c, cu = m.constants()
    if args.smoke:
        res = apply_rule(rows, c, cu, need=dict(NEED, **SMOKE), expect=None)
        print("smoke run on seen rows: the code ran; fields:", sorted(k for k in res if k != "why"))
        return
    res = apply_rule(rows, c, cu)
    show = {k: v for k, v in res.items() if k not in ("E0_of_V", "guards_seen")}
    print(json.dumps(show, indent=1))
    if args.out:
        out = {"state": "2^3P", "quantity": "E_L2 (alpha^7 m; YPP18 label eqL2)", "rule": res, "rows_needed": NEED,
               "constants": c, "constants_u": cu, "rho": el2_tail.rho(c["B2"]), "E_L2_He+": float(el2_tail.el2_hydrogen()),
               "limits": LIMITS}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
