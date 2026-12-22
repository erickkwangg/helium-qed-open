#!/usr/bin/env python3
"""W3 step 3: RULE E1a for E_L1 of helium 2^3S, and RULE ELa for the total E_L of 2^3S. Run 11 (2026-12-22).
Every number is an **estimate**. Both rules are pushed before the rows named "new" below exist.

    python helium/w3/el1_rule.py --smoke                        # runs the code on SEEN rows and prints NO number
    python helium/w3/el1_rule.py --out helium/w3/el1_23S.json   # rule E1a; then rule ELa into helium/w3/el_23S.json

WHAT I HAD SEEN WHEN THESE RULES WERE WRITTEN (rule R0 of NOTES.md)
- Published numbers: YPP18 Table 1 in full since run 8 (by mistake, disclosed there), so E_L1 of 2^3S,
  -45.1291(35), and with it the sum of the three published parts, -804.3055. In this run a search of
  reference_values.yaml also printed PYP21 Table 5's row of E_L for 2^3S, -804.306(5), until now unopened. THE LEAD
  IS NOT BLIND: I know what value would "agree". That is why no estimate of E_L1 has been formed from any helium
  row before this file is pushed (runs 10 and 11; --smoke prints nothing but that the code ran), and why every
  choice below is fixed here: the form, the grids, the rows, the terms of u, the limits.
- Our own rows: every stored row of el1_pwf_rows/ and el1_ver_rows/ (runs 9 and 10: Omega_S = 6 and 8, 369 and 772
  3P functions), their tables, and the sum of the halves on common rows (NOTES.md 18e): after our four large-k
  constants, what is left of k P_L1 follows the scaled He+ remainder to 5e-4 at k = 1000, and the difference is
  about -14.5 k^(-3/2), so the tail above K = 1000 holds about -0.19 beyond the scaled He+ tail.
- The estimator on an exactly known one-electron case (el1_estimator_test.py, run 10): the forms of rules E2a and
  E3b (L, Q, LW, QW) are off by 0.03 to 0.14 there because that case has a term x ln K; forms with that term (P, N,
  PW) are off by 0.012 or less. Whether helium's remainder has that term is not known.
- The weights of the fits (el1_fit_weights.txt) and the split of the basis steps of F_ver (NOTES.md 18j): the 3P
  step 369 -> 772 of F_ver is not linear in K (+0.008 at K = 3000 in E_L1's units, the other half should cancel
  part of it).
- This file's own code, before it was pushed: tests/test_w3_el1_rule.py on the exact He+ response in place of a
  row (E0(K) = E_L1(He+) to 2e-6 at every K; no helium row), and --smoke on the seen pair S8, which prints only
  the names of the result's fields. From those names I know one thing about a helium row: S8 passes G1, G2 and
  G3 (there was no field "why"). A slip found by the test (the total of a rule without a value raised KeyError)
  was repaired before the push.
- What I expect: a value within about 0.05 of -45.13 if our response is right, and u between 0.03 and 0.2, with
  the 3P step (b) and the spread of the forms (f) as its largest terms. The second target (u <= 0.035) will
  probably NOT be reached by this rule; it is a first value.

THE ESTIMATOR
    k P_L1 = k P_pwf + k P_ver on the same S basis and the same 3P basis (a "row" is such a pair),
    F(K)  = F_pwf(K) + F_ver(K) - [A_1 K + 2 B_1 sqrt K + (C_1/2) ln^2 K + D_1 ln K],
            F_pwf(K) = int_0^K k P_pwf dk in closed form from the row's pseudostates (el1_ver.pwf_low_integral),
            F_ver(K) = int_0^K k P_ver dk by the row's Gauss-Legendre nodes (el1_ver.low_integrals; --gl 5),
    E0(K) = (2/3 pi) [F(K) + rho T_H(K)],     rho = B_1/B_1(He+ 1s),  T_H: the exact He+ tail (el1_tail.t_hydrogen),
    form PW:  E0(K) = E - x (p + t ln K) - q x^2 + m K/1000,      x = K^-1/2,  least squares, equal weights
              (el1_estimator_test.fit, the tested function),
    est(row) = E of form PW on the grid G9: K = 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000.
Constants: A_1 of rule A1 (el1_a1_23S.json), B_1, C_1 (the same file), D_1 of rule D1 (el1_d1_23S.json; its
verdict against the published D_1 is "in between"). With the term m K any constant in k P_L1 drops out, so A_1 and
the slope that an S basis leaves (its own A_1 is not the converged one) do not enter est. Why PW: it is the form
with the fewest parameters that has both the term x ln K (which the exact case needs) and the linear term.

ROWS
  new, computed after this file is pushed:
    V   = el1_pwf_rows/S10_P6_low_b6_x2.json           el1_pwf.py build --omega-s 10 --omega-p 6 --low --extra 2 --bulk44 6
          with el1_ver_rows/S10_P6_low_b6_x2_o6_gl5.json   el1_ver.py build (the same bases) --order 6 --gl 5
          (Omega_S = 10; 772 3P functions: the value's row)
    Q1  = el1_ver_rows/S6_P4_low_b4_o8_gl5.json        el1_ver.py build --omega-s 6 --omega-p 4 --low --bulk44 4 --order 8 --gl 5
    Q2  = el1_pwf_rows/S6_P4_low_b4_so10.json          el1_pwf.py build --omega-s 6 --omega-p 4 --low --bulk44 4 --s-order 10
  seen: S8 = (S8_P6_low_b6_x2, S8_P6_low_b6_x2_o6_gl5), S8/369 = (S8_P4_low_b4, S8_P4_low_b4_o6_gl5),
        S6/369 = (S6_P4_low_b4, S6_P4_low_b4_o6_gl5).

VALUE of rule E1a: est(V).

u, added linearly (PREREGISTRATION.md section 2, rule R1 of NOTES.md):
  (a) Omega_S:               2 |est(V) - est(S8)|
  (b) the 3P family:         2 |est(S8) - est(S8/369)|       (Omega_P 4 -> 6, (4, 4) set 4 -> 6, ladder 5120 -> 20480)
  (c) order of P_ver:        |est(S6_P4_low_b4, Q1) - est(S6/369)|                          (order 6 -> 8)
  (d) order on the S side:   |est(Q2, S6_P4_low_b4_o6_gl5) - est(S6/369)|                   (order 8 -> 10)
  (f) forms and grids:       the spread (largest minus smallest) for V of seven estimates:
        PW on G9 (the value), PW on G10 (K = 100 added), PW on hi (300 ... 3000), PW on M (200 ... 2000),
        LW on G9 and QW on G9 (rule E3b's forms: no term x ln K),
        P on G9 without the linear term, with the row's own A_1 (rule A1's row of the same S basis) in place of A_1.
      NW is left out: the sum of its weights is 1328 (el1_fit_weights.txt), so it mostly measures noise.
  (g) constants:             sum over B_1, C_1, D_1 of |est(V) with the constant moved by its u - est(V)|;
        u(D_1) is set to 1.0e-3 here, not rule D1's 2.4e-4: it has to cover the open gap to the published D_1
        (3.4e-4) and run 9's finding that S_2 is not converged. u(B_1), u(C_1) as stored. rho moves with B_1.
  (h) E_L1(He+ 1s):          rho times its u (rule H)
  (q) k quadrature of P_ver: sum_i |w_i| (2/3 pi) |F_ver(K_i)| g, w_i the weights of PW on G9 and g the larger of
        row V's two k-quadrature guards over the K of G9
  (t) the estimator on the exactly known case (el1_estimator_test.json): the larger |PW on G9 - exact| of
        lam = 0.98 and 1.01 (0.0117; lam = 0.98 has the sign of helium's remainder and about twice its size).
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used.  P_pwf rows: |b by quadrature - exact b| <= 1e-10 (seen: 2.6e-12); |TRK sum - 2| <= 2e-4
      (seen: 1.5e-4 with 369 functions, 6e-7 with 772); 0 < closure - own A_1 < 5e-3 (seen: 4.1e-3, 1.1e-3);
      |<psi|g>| <= 1e-6 and |norm ratio - 1| <= 1e-6 (seen: 1.1e-8, 3.6e-9; I have seen no Omega_S = 10 row, so
      these two limits are a hundred times what Omega_S = 6 and 8 give).
      P_ver rows: every pointwise sum against the exact matrices, at every k, and b: <= 1e-7 (seen: 7e-9); both
      k-quadrature guards at every K of G10: <= 1e-7 (seen: 1.5e-9).
  G2  row V: the largest residual of PW on G9 is below 1e-3 (its size is not seen on any row; S8 passes).
  G3  row V, a test of the four constants against the response itself that is not a fit: at the row's k nodes
      between 300 and 3000,   Delta(k) = rest(k) - rho rest_H(k),   rest = k (k P_L1 - A - B_1/sqrt k) - C_1 ln k - D_1
      (A: the row's own A_1; rest_H: the same for the exact He+ response) must satisfy |Delta| <= 2.
      Seen on S8 (NOTES.md 18e): Delta = -0.74 at k = 316, -0.47 at 1000, -0.26 at 3162. C_1 ln k + D_1 is 326 at
      k = 1000, so the guard tests that sum to 0.6 per cent: gross errors only (a factor, a sign).
  Reported, NOT a guard: check C5 as rules E2a and E3b made it (a joint free fit of A, B, C, D to k P_L1 minus the
      scaled He+ response, at the row's nodes between 100 and 2000, with seven and with six terms). I have not
      seen this fit on any row of E_L1 and will not guess a limit for it: guessed limits cost rules E3a and S2
      their values. G3 does its job.

RULE ELa: the total. E_L(2^3S) = E_L1 (rule E1a) + E_L2 (rule E2c, el2_23S_c.json: 335.8601, u 0.0234) + E_L3
(rule E3b, el3_23S_b.json: -1095.0552, u 0.0398); u = the sum of the three u (rule R2). No value if rule E1a gives
none. This is the preregistered, confirmatory row of W3 for 2^3S (PREREGISTRATION.md section 0), computed by a
lead who knows the published total. Also stored, not compared: E_L(2^3S) - E_L(He+ 1s) with rule H's He+ value
(step 5 of the task for this state).

WHAT THE u OF RULE E1a DOES NOT COVER (known gaps)
  - more than one step in each basis direction: there is no third 3P family and no Omega_S = 12 row; the 3P
    families differ in three things at once (Omega_P, the (4, 4) set, the ladder's top), so (b) is one step in a
    combined direction; a <= 2, c <= 2, the 'x' channel and a denser ladder are not varied for these sources;
  - if helium's remainder has terms that neither family of forms has, the spread (f) does not show them;
  - D_1: the estimate moves by about 2.2 per unit of D_1; u(D_1) = 1e-3 is my judgment of an open question;
  - the double-precision diagonalization beyond the rows' own checks;
  - the no-repulsion test of NOTES.md section 5: this value has NOT passed it.

THEN, and only after el1_23S.json and el_23S.json are pushed: compare_el1.py compares E_L1 with YPP18 Table 1 and
PYP21 Table 1, and E_L with PYP21 Table 5, under the section 2 rule.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_estimator_test as et  # noqa: E402
import el1_pwf  # noqa: E402
import el1_tail  # noqa: E402
import el1_ver  # noqa: E402

PREF = el1_tail.PREF
G9 = [150, 200, 300, 500, 700, 1000, 1500, 2000, 3000]
GRIDS = {"G9": G9, "G10": [100] + G9, "hi": [300, 500, 700, 1000, 1500, 2000, 3000],
         "M": [200, 300, 500, 700, 1000, 1500, 2000]}
# (grid, form, which A_1): the seven estimates of term (f); the first is the value
VARIANTS = (("G9", "PW", "rule"), ("G10", "PW", "rule"), ("hi", "PW", "rule"), ("M", "PW", "rule"),
            ("G9", "LW", "rule"), ("G9", "QW", "rule"), ("G9", "P", "own"))
PAIRS = {"V": ("S10_P6_low_b6_x2", "S10_P6_low_b6_x2_o6_gl5"),
         "S8": ("S8_P6_low_b6_x2", "S8_P6_low_b6_x2_o6_gl5"),
         "S8/369": ("S8_P4_low_b4", "S8_P4_low_b4_o6_gl5"),
         "S6/369": ("S6_P4_low_b4", "S6_P4_low_b4_o6_gl5"),
         "S6/369, P_ver at order 8": ("S6_P4_low_b4", "S6_P4_low_b4_o8_gl5"),
         "S6/369, S side at order 10": ("S6_P4_low_b4_so10", "S6_P4_low_b4_o6_gl5")}
# --smoke: SEEN rows in place of the new ones; prints no number (a test that the code runs; not the rule)
SMOKE = {"V": PAIRS["S8"], "S6/369, P_ver at order 8": PAIRS["S6/369"], "S6/369, S side at order 10": PAIRS["S6/369"]}
LIMITS = {"pwf_b": 1e-10, "pwf_trk": 2e-4, "pwf_closure_gap": 5e-3, "pwf_psi_g": 1e-6, "pwf_norm": 1e-6,
          "ver_checks": 1e-7, "ver_k_quadrature": 1e-7, "residual": 1e-3, "delta": 2.0}
D1_U = 1.0e-3
SAME = ("omega_s", "omega_p", "ladder", "bulk44", "N_P", "amax", "cmax")


def load_constants():
    a = json.loads((HERE / "el1_a1_23S.json").read_text())
    d = json.loads((HERE / "el1_d1_23S.json").read_text())["rule"]
    c = {"A1": float(a["rule"]["value"]), "B1": float(a["B1_C1"]["B1"]["value"]),
         "C1": float(a["B1_C1"]["C1"]["value"]), "D1": float(d["value"])}
    cu = {"B1": float(a["B1_C1"]["B1"]["u"]), "C1": float(a["B1_C1"]["C1"]["u"]), "D1": D1_U}
    return c, cu


def moved(c, name, du):
    out = dict(c)
    out[name] = c[name] + du
    return out


def make_pair(pw, ve):
    """(P_pwf row, P_ver row with its low integrals) on the same S and 3P bases."""
    for key in SAME:
        assert pw[key] == ve[key], key
    assert abs(pw["E"] - ve["E"]) < 1e-13 and abs(pw["s"] - ve["s"]) < 1e-13
    ve = dict(ve)
    ve["low_integrals"] = el1_ver.low_integrals(ve)
    return pw, ve


def f_low(pair, K):
    """F_pwf(K) + F_ver(K) = int_0^K k P_L1 dk of the row."""
    pw, ve = pair
    li = ve["low_integrals"]
    i = [float(k) for k in li["K"]].index(float(K))
    return el1_ver.pwf_low_integral(pw, float(K)) + li["F_ver"][i]


def e0(pair, K, c):
    F = f_low(pair, K) - (c["A1"] * K + 2 * c["B1"] * math.sqrt(K) + c["C1"] / 2 * math.log(K) ** 2 + c["D1"] * math.log(K))
    return PREF * (F + el1_tail.rho(c["B1"]) * el1_tail.t_hydrogen(float(K)))


def est(pair, c, grid="G9", form="PW", a1="rule"):
    """(E, the largest residual, m) of the fit of `form` to E0(K) on `grid`."""
    if a1 == "own":
        c = dict(c, A1=el1_pwf.own_a1(pair[0]["omega_s"]))
    Ks = GRIDS[grid]
    E, _p, m, resid = et.fit(Ks, [e0(pair, K, c) for K in Ks], form)
    return E, resid, m


def variants(pair, c):
    return {"%s on %s%s" % (form, grid, ", own A_1" if a1 == "own" else ""): est(pair, c, grid, form, a1)[0]
            for grid, form, a1 in VARIANTS}


def nodes(pair, lo, hi):
    pw, ve = pair
    ks, kv = np.array(ve["k"]), np.array(ve["k_P_ver"])
    sel = (ks >= lo) & (ks <= hi)
    return ks[sel], el1_pwf.kp_row(pw, ks[sel]) + kv[sel]


def delta(pair, c):
    """Guard G3: rest(k) - rho rest_H(k) at the row's nodes between 300 and 3000."""
    ks, kp = nodes(pair, 300, 3000)
    a1 = el1_pwf.own_a1(pair[0]["omega_s"])
    rest = ks * (kp - a1 - c["B1"] / np.sqrt(ks)) - c["C1"] * np.log(ks) - c["D1"]
    hrest = np.array([k * el1_tail.w_hydrogen(float(k)) for k in ks])
    d = rest - el1_tail.rho(c["B1"]) * hrest
    return {"k": [float(k) for k in ks], "Delta": [float(v) for v in d], "largest": float(np.max(np.abs(d)))}


def c5(pair, c, drop_last=False):
    """Check C5, reported only: the joint free fit of A, B, C, D to k P_L1 - rho k P_L1(He+) at the row's nodes in
    [100, 2000] (the fit of el3_rule.c5); returns fit - exact, where "exact" is the row's own A_1, our D_1, and
    zero for B and C (both scale with the density)."""
    ks, kp = nodes(pair, 100, 2000)
    rho, h = el1_tail.rho(c["B1"]), el1_tail.hydrogen_constants()
    d = kp - rho * np.array([el1_tail.kp_h(float(k)) for k in ks])
    exact = [el1_pwf.own_a1(pair[0]["omega_s"]) - rho * h["A"], 0.0, 0.0, c["D1"] - rho * h["D"]]
    cols = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks, ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        cols = cols[:-1]
    M = np.stack(cols, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef = np.linalg.lstsq(M / scale, d, rcond=None)[0] / scale
    return {"ABCD"[i]: float(coef[i] - exact[i]) for i in range(4)}


def guard1(pw, ve):
    """The built-in checks of one P_pwf row and one P_ver row, with the largest k-quadrature guard over G10."""
    li = ve["low_integrals"]
    idx = [[float(k) for k in li["K"]].index(float(K)) for K in GRIDS["G10"]]
    ch = ve["checks"]
    out = {"pwf_b": abs(pw["check1_b_quadrature_error"]), "pwf_trk": abs(pw["check4_trk"] - 2),
           "pwf_closure_gap": pw["check2_closure"] - pw["check2_own_A1"],
           "pwf_psi_g": abs(pw["check3"]["psi_g"]), "pwf_norm": abs(pw["check3"]["norm_ratio_minus_1"]),
           "ver_checks": max(float(np.max(np.abs(v))) for v in ch.values()),
           "ver_k_quadrature": max(max(abs(li[g][i]) for i in idx) for g in ("guard_square", "guard_uu"))}
    ok = all(out[k] <= LIMITS[k] for k in out if k != "pwf_closure_gap") and 0 < out["pwf_closure_gap"] < LIMITS["pwf_closure_gap"]
    return out, ok


def apply_rule(pwf_rows, ver_rows, c, cu, pairs=PAIRS):
    missing = sorted({a for a, _ in pairs.values() if a not in pwf_rows} | {b for _, b in pairs.values() if b not in ver_rows})
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    P = {k: make_pair(pwf_rows[a], ver_rows[b]) for k, (a, b) in pairs.items()}
    why, checks = {}, {}
    for k, pair in P.items():
        checks[k], ok = guard1(*pair)
        if not ok:
            why.setdefault("G1", []).append(k)
    value, resid, m = est(P["V"], c)
    if not resid < LIMITS["residual"]:
        why["G2"] = resid
    dl = delta(P["V"], c)
    if not dl["largest"] <= LIMITS["delta"]:
        why["G3"] = dl["largest"]
    forms = variants(P["V"], c)
    e = {k: est(pair, c)[0] for k, pair in P.items()}
    li = P["V"][1]["low_integrals"]
    idx = [[float(k) for k in li["K"]].index(float(K)) for K in G9]
    g = max(max(abs(li[name][i]) for i in idx) for name in ("guard_square", "guard_uu"))
    w = et.weights(np.array(G9, float), "PW")
    rho = el1_tail.rho(c["B1"])
    he_u = float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L1"]["u"])
    cal = json.loads((HERE / "el1_estimator_test.json").read_text())
    budget = {
        "(a) Omega_S 8 -> 10": 2 * abs(e["V"] - e["S8"]),
        "(b) 3P family 369 -> 772": 2 * abs(e["S8"] - e["S8/369"]),
        "(c) order of P_ver 6 -> 8": abs(e["S6/369, P_ver at order 8"] - e["S6/369"]),
        "(d) order on the S side 8 -> 10": abs(e["S6/369, S side at order 10"] - e["S6/369"]),
        "(f) forms and grids": max(forms.values()) - min(forms.values()),
        "(g) constants": sum(abs(est(P["V"], moved(c, n, cu[n]))[0] - value) for n in ("B1", "C1", "D1")),
        "(h) E_L1(He+)": rho * he_u,
        "(q) k quadrature of P_ver": float(sum(abs(wi) * PREF * abs(li["F_ver"][i]) * g for wi, i in zip(w, idx))),
        "(t) estimator on the exactly known case": max(abs(cal[k]["variants minus exact"]["PW on G9"]) for k in ("0.98", "1.01"))}
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "sum_of_budget": sum(budget.values()), "budget": budget, "forms": forms,
           "fit_PW_on_G9": {"largest_residual": resid, "m": m},
           "est": e, "steps_signed": {"Omega_S 8 -> 10": e["V"] - e["S8"], "3P family 369 -> 772": e["S8"] - e["S8/369"],
                                      "Omega_S 6 -> 8 at 369 (not a term of u)": e["S8/369"] - e["S6/369"],
                                      "order of P_ver 6 -> 8": e["S6/369, P_ver at order 8"] - e["S6/369"],
                                      "order on the S side 8 -> 10": e["S6/369, S side at order 10"] - e["S6/369"]},
           "E0_of_V": {str(K): e0(P["V"], K, c) for K in GRIDS["G10"]},
           "guard_G3_Delta": dl, "built_in_checks": checks,
           "check_C5_joint_reported_not_a_guard": {"seven terms": c5(P["V"], c), "six terms": c5(P["V"], c, drop_last=True)},
           "label": "estimate; rule E1a of el1_rule.py (see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def total(e1):
    """Rule ELa: E_L(2^3S) = E_L1 + E_L2 + E_L3, u added linearly; and E_L - E_L(He+ 1s)."""
    e2 = json.loads((HERE / "el2_23S_c.json").read_text())["rule"]
    e3 = json.loads((HERE / "el3_23S_b.json").read_text())["rule"]
    he = json.loads((HERE / "hydrogen_el_Z2.json").read_text())["E_L"]
    parts = {"E_L1 (rule E1a)": {"value": e1.get("value"), "u": e1.get("u")}, "E_L2 (rule E2c)": {"value": e2["value"], "u": e2["u"]},
             "E_L3 (rule E3b)": {"value": e3["value"], "u": e3["u"]}}
    if any(p["value"] is None for p in parts.values()):
        return {"value": None, "why": "a part has no value", "parts": parts}
    value, u = sum(p["value"] for p in parts.values()), sum(p["u"] for p in parts.values())
    return {"value": value, "u": u, "parts": parts,
            "minus_He+": {"value": value - float(he["value"]), "u": u + float(he["u"]), "E_L(He+ 1s), rule H": he["value"]},
            "label": "estimate; rule ELa of el1_rule.py: the sum of rules E1a, E2c and E3b, u added linearly"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pwf-rows", default=str(HERE / "el1_pwf_rows"))
    ap.add_argument("--ver-rows", default=str(HERE / "el1_ver_rows"))
    ap.add_argument("--out")
    ap.add_argument("--out-total", default=str(HERE / "el_23S.json"))
    ap.add_argument("--smoke", action="store_true", help="SEEN rows in place of the new ones; prints no number")
    args = ap.parse_args()
    pwf = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.pwf_rows).glob("*.json"))}
    ver = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.ver_rows).glob("*.json"))}
    c, cu = load_constants()
    if args.smoke:
        res = apply_rule(pwf, ver, c, cu, dict(PAIRS, **SMOKE))
        total(dict(res, value=res["est_V"], u=res["sum_of_budget"]))
        print("smoke run on seen rows: the code ran; keys:", sorted(res))
        return
    res = apply_rule(pwf, ver, c, cu)
    print(json.dumps({k: v for k, v in res.items() if k not in ("built_in_checks", "guard_G3_Delta")}, indent=1))
    if args.out:
        keys = SAME + ("N_S", "order", "s_order", "points")
        out = {"state": "2^3S", "quantity": "E_L1 (alpha^7 m; YPP18 label eqL12, first part)", "rule": res, "pairs": PAIRS,
               "constants": c, "constants_u": cu, "rho": el1_tail.rho(c["B1"]), "E_L1_He+": el1_tail.el1_hydrogen(),
               "rows": {"P_pwf": {n: {k: r.get(k) for k in keys} for n, r in pwf.items()},
                        "P_ver": {n: {k: r.get(k) for k in keys} for n, r in ver.items()}}}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        tot = total(res)
        print(json.dumps(tot, indent=1))
        pathlib.Path(args.out_total).write_text(json.dumps(
            {"state": "2^3S", "quantity": "E_L = E_L1 + E_L2 + E_L3 (alpha^7 m; PYP21 Table 5's row E_L)", "rule": tot}, indent=1) + "\n")


if __name__ == "__main__":
    main()
