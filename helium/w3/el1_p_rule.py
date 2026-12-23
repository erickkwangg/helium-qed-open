#!/usr/bin/env python3
"""W3 step 4: RULE E1P for E_L1 of helium 2^3P, and RULE ELP for the total E_L of 2^3P. Run 28 (2026-12-23).
Every number is an **estimate**. Both rules are pushed before the three rows named "new" below exist.

    python helium/w3/el1_p_rule.py --smoke                        # runs the code on SEEN rows and prints NO number
    python helium/w3/el1_p_rule.py --out helium/w3/el1_23P.json   # rule E1P; then rule ELP into helium/w3/el_23P.json

WHAT I HAD SEEN WHEN THESE RULES WERE WRITTEN (rule R0 of NOTES.md)
- Published numbers. Run 8 printed all of YPP18's Table 1, so THE LEAD IS NOT BLIND for E_L1 of 2^3P. In this run
  (28) the published E_L1 of 2^3P and PYP21 Table 5's row of E_L for 2^3P were not before me: they are not in the
  task's notes, and I read the targets file by its locations only. Before me were the published E_L2 and E_L3 of
  2^3P (319.1601(36), -1045.271(8)), E_L1 of 2^3S (-45.1291(35)) and our own values of all of these.
- No estimate of E_L1 of 2^3P was formed from any helium row before this file was pushed: no E0(K), no fit.
  --smoke prints nothing but that the code ran. Every choice is fixed here: the form, the grids, the rows, the
  terms of u, the limits.
- Our own rows of 2^3P: every stored row of el1_p_pwf_rows/ and el1_p_ver_rows/ (runs 26 and 27; states at
  Omega = 4 to 10, families with Omega_f = 3 to 5), their tables and the sum of the halves on common rows
  (NOTES.md 35f): after our four large-k constants, what is left of k P_L1 follows the scaled He+ remainder
  with Delta = -0.214, -0.083, +0.036 at k = 300, 1000, 3000 on the pair S10_O5 (so I know that row V passes
  guard G3 if its row on the nodes repeats run 27's). Of this run's two finished rows on Gauss-Legendre nodes
  (S4_O3_r160_gl5 and S6_O4_gl5) I read the built-in checks and the guards of the k quadrature only; I printed no
  F_ver(K). The row S6_O5_gl5 was being built when this file was pushed; nothing of it was seen.
- The estimator on the exactly known one-electron case (el1_estimator_test.txt, run 10) and rule E1a's outcome
  for 2^3S (run 11: its seven forms spread by 0.048; PW on G9 was the value; its fit had |p| near 9).
- This file's own code before the push: tests/test_w3_el1_p_rule.py on the exact He+ response in place of a row
  and on made-up rows, and --smoke with the seen pair S6/O4 in place of every pair that has a new row. The
  smoke run prints only the names of the result's fields. From those names I know one thing about a helium row:
  the pair S6/O4, put in V's place, passes G1, G2 and G3 (there was no field "why").
- What I expect: a value between -44 and -41 (the scaled He+ value is -40.86 and 2^3S lies 2.3 below its own),
  and u between 0.02 and 0.2 with the forms (f) and the state (a) as its largest terms (for E_L2 the 2^3P
  state at Omega = 6 was 0.3 from the one at 10, so D68 may be large). I have no sharper guess.

THE ESTIMATOR (rule E1a's, with the pieces a P state needs)
    k P_L1 = k P_pwf + k P_ver on the same state and the same three even families (a "row" is such a pair),
    F(K)  = F_pwf(K) + F_ver(K) - [A_1 K + 2 B_1 sqrt K + (C_1/2) ln^2 K + D_1 ln K],
            F_pwf(K) = P.V. int_0^K k P_pwf dk, in closed form from the row's pseudostates (el1_p_pwf.low_integral),
            F_ver(K) = f.p. int_0^K k P_ver dk (el1_p_ver.low_integrals; --gl 5): the row's Gauss-Legendre nodes
                       for the smooth parts; the simple and the double pole of the 2^3S level below 2^3P
                       (k0 = 0.042) in closed form: the principal value and Hadamard's finite part, which is
                       the derivative of the principal value with respect to the pole's position (NOTES.md 34g,
                       35d, 36),
    E0(K) = (2/3 pi) [F(K) + rho T_H(K)],     rho = B_1/B_1(He+ 1s),  T_H: the exact He+ tail (el1_tail.t_hydrogen),
    form PW:  E0(K) = E - x (p + t ln K) - q x^2 + m K/1000,      x = K^-1/2,  least squares, equal weights
              (el1_estimator_test.fit),
    est(row) = E of form PW on the grid G9: K = 150, 200, 300, 500, 700, 1000, 1500, 2000, 3000.
Constants: A_1 of rule A1P (el1_a1_23P.json), B_1, C_1 (el1_b1_c1_23P.json), D_1 of rule D1P (el1_d1_23P.json).
With the term m K a constant in k P_L1 drops out, so A_1 and the slope a finite state leaves do not enter est.

ROWS
  new (P_ver on the nodes, order 6): the first two are started after this file is pushed; the third was started
  before the push and finishes after it:
    el1_p_ver_rows/S10_O5_gl5.json      el1_p_ver.py build --omega-s 10 --omega 5 --gl 5
    el1_p_ver_rows/S8_O4_gl5.json       el1_p_ver.py build --omega-s 8 --omega 4 --gl 5
    el1_p_ver_rows/S6_O5_gl5.json       el1_p_ver.py build --omega-s 6 --omega 5 --gl 5
  seen before the push (checks, guards, pointwise values and closures only; no F(K) printed):
    el1_p_pwf_rows/S10_O5.json (run 26), which with the first new row is the value's pair V (state Omega = 10,
        572 functions; families Omega_f = 5, 525 + 266 + 598 functions);
    el1_p_pwf_rows/S8_O4.json (run 26), which with the second new row is the pair S8/O4;
    el1_p_pwf_rows/S6_O5.json (run 26), which with the third new row is the pair S6/O5;
    S6/O4 = (S6_O4, S6_O4_gl5), both seen;
    P_pwf rows S6_O4_o10 (q_N at order 10) and S6_O4_top20480 (the ladder to 20480), each paired with S6_O4_gl5;
    P_ver rows S6_O4 and S6_O4_o8 on run 27's 13 values of k (orders 6 and 8).

VALUE of rule E1P: est(V).

u, added linearly (PREREGISTRATION.md section 2, rule R1 of NOTES.md):
  (a) the state:             the larger of 2 |D810| and |D68|/2, with
                               D68  = est(S8/O4) - est(S6/O4)                (Omega 6 -> 8, families Omega_f = 4),
                               D810 = [est(V) - est(S6/O5)] - D68            (Omega 8 -> 10).
                             No pair at Omega = 8 has the families of V, so the last step is taken as the step
                             6 -> 10 on the Omega_f = 5 families minus the step 6 -> 8 on the Omega_f = 4 families,
                             which assumes that the state's step does not depend on the bulk sets. The second
                             entry guards that assumption: twice a quarter of the step before (for E_L2 of 2^3P
                             the state's steps fell by 5 and by 4 per two units of Omega, NOTES.md 22).
  (b) the bulk sets:         2 |est(S6/O5) - est(S6/O4)|   (Omega_f 4 -> 5, state Omega = 6)
  (c) order of P_ver:        a bound, not a difference of estimates (a row on the nodes at order 8 takes 40
                             minutes): sum_i |w_i| (2/3 pi) K_i d, with w_i the weights of PW on G9 and d the largest
                             |k P_ver(order 8) - k P_ver(order 6)| over the 13 k of rows S6_O4_o8 and S6_O4 (seen:
                             2.8e-9); it bounds the change of F_ver(K) if d holds between those k too
  (d) order of q_N in P_pwf: |est(S6_O4_o10, S6_O4_gl5) - est(S6/O4)|                       (order 8 -> 10)
  (e) the ladder's top, on the P_pwf half only: |est(S6_O4_top20480, S6_O4_gl5) - est(S6/O4)|   (5120 -> 20480)
  (f) forms and grids:       the spread (largest minus smallest) for V of rule E1a's seven estimates:
        PW on G9 (the value), PW on G10 (K = 100 added), PW on hi (300 ... 3000), PW on M (200 ... 2000),
        LW on G9 and QW on G9 (no term x ln K), P on G9 without the linear term, with the row's own A_1
        (rule A1P's row of the same state, Omega = 10 at order 10) in place of A_1.
  (g) constants:             sum over B_1, C_1, D_1 of |est(V) with the constant moved by its u - est(V)|; u as
        stored (u(D_1) = 1.18e-3 of rule D1P, which is three times its distance from the published D_1).
  (h) E_L1(He+ 1s):          rho times its u (rule H)
  (q) k quadrature of P_ver: sum_i |w_i| (2/3 pi) |F_ver(K_i)| g, g the largest of row V's four k-quadrature guards
        over the K of G9
  (t) the estimator on the exactly known case (el1_estimator_test.txt and .json, run 10): there the error of PW on
        G9 is proportional to the fitted p (|E - exact|/|p| = 1.10e-3 to 1.12e-3 at lam = 1.01, 1.02, 0.98, where
        |p| = 4.7, 9.0, 10.4). The term is the largest of those three ratios times max(|p| of V's fit, 4.68): read
        at the row's own p as rule E3P does, and never below the smallest tested case. If |p| of V is above 10.4
        the term is an extrapolation of that proportionality, and the result says so.
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used.
      P_pwf rows: per family |b by quadrature - exact b| <= 1e-9 (seen: 2.6e-11 or better); |TRK sum - 2| <= 1e-5
      (seen: 6e-7 or better on the rows named here); 0 < closure - A_1 from the H_A side < 5e-3 (seen: 1.4e-3 to
      4.2e-3); exactly one negative omega, in 3S^e.
      P_ver rows on the nodes: check 1 (b) <= 1e-7 (seen: 3.4e-9); check 2 (five pointwise sums against the exact
      matrices, every family, every node) <= 1e-7 (seen: 1e-8 on full rows at 13 k; on the nodes 3.2e-8 on the
      small row and 6.7e-9 on S6_O4_gl5); check 3 (the split of hb at the pole) <= 1e-9 (seen: 1e-12); check 4
      (<1|H4|1> against our own E4 of 2^3S) <= 1e-6 (seen: 1.4e-7 with Omega_f = 4, 6.5e-9 with 5); check 5 (the
      whole 3S^e part split at the pole against the direct one) <= 1e-9 (seen: 3e-13 and 5e-13); the four
      k-quadrature guards at every K of G10 <= 1e-7 (seen: 8e-12 there on both rows; 1.5e-9 at K = 0.01, their
      worst); exactly one negative omega, in 3S^e.
      A pair: the same state and families in both halves (E and s equal), except the declared mixed pair of
      term (e), whose halves differ in the ladder's top.
  G2  row V: the largest residual of PW on G9 is below 1e-3 (2^3S: 4e-5; the pair S6/O4 passes in the smoke run,
      its size not seen).
  G3  row V, a test of the four constants against the response itself that is not a fit: at the row's k nodes
      between 300 and 3000,   Delta(k) = rest(k) - rho rest_H(k),   rest = k (k P_L1 - A - B_1/sqrt k) - C_1 ln k - D_1
      (A: the row's own A_1; rest_H: the same for the exact He+ response) must satisfy |Delta| <= 2 (seen on run
      27's rows of the same bases: 0.21 at most in that range). Gross errors only (a factor, a sign).
  Reported, NOT a guard: check C5 as rule E1a made it (a joint free fit of A, B, C, D).

RULE ELP: the total. E_L(2^3P) = E_L1 (rule E1P) + E_L2 (rule E2P, el2_23P.json: 319.1713) + E_L3 (rule E3P,
el3_23P.json: -1045.2786, u 0.0862). u = u(E1P) + u2 + u(E3P), where u2 is NOT rule E2P's 0.2061 but that u with
its term (t), 0.0029, replaced by 0.034: run 15 found after the comparison that the term had been calibrated on
remainders ten times too small (NOTES.md 23e(i); el2_estimator_test_after.txt), which makes u2 = 0.2372. No value
if rule E1P gives none. This is the preregistered, confirmatory row of W3 for 2^3P (PREREGISTRATION.md section
0), computed by a lead who is not blind. Also stored, not compared: E_L(2^3P) - E_L(He+ 1s) with rule H's He+
value (step 5 of the task for this state).

WHAT THE u OF RULE E1P DOES NOT COVER (known gaps)
  - the state beyond Omega = 10 (rows at Omega = 12 lost digits in runs 9 and 25; the rounding of chi_ft there is
    not measured); the state's last step is a difference of two steps on different families (term (a)); no
    direction has more than one step;
  - for the P_ver half: the ladder's top, and for both halves: a <= 2, c + 1, the cross functions, other
    spectators, a denser ladder (none is varied for these sources; run 27 found P_ver to need the families
    several times less than P_pwf);
  - (c) is measured at 13 values of k on one row; the order of the S side (rule A1P: 2e-7 in A_1) is not varied;
  - if helium's remainder has terms that neither family of forms has, the spread (f) does not show them;
  - D_1: the estimate moves by about 2 per unit of D_1, and our D_1 is the paper's formula with our numbers; our
    response confirms it only to a few tenths (guard G3 and check C5); the term (Z/8) Q51 and the second-order
    term S_2 are ours (NOTES.md 33);
  - the formula of P_ver for a P state is tested (k = 0 against the state alone, the double pole's coefficient
    against our E4 of 2^3S, the large-k form), not derived by code, and no one-electron P state was run through it;
  - the finite-part treatment of the double pole is the derivative of the level's principal value with respect to
    its position; the code for it is tested on made-up pseudostates against a complex path (tests/test_w3_el1_p_ver.py);
  - the double-precision diagonalization beyond the rows' own checks; the no-repulsion test: NOT passed.

THEN, and only after el1_23P.json and el_23P.json are pushed: compare_el1_p.py compares E_L1 with YPP18 Table 1
and PYP21 Table 1, and E_L with PYP21 Table 5, under the section 2 rule.
"""
import argparse
import json
import math
import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_estimator_test as et  # noqa: E402
import el1_p_pwf  # noqa: E402
import el1_p_ver  # noqa: E402
import el1_tail  # noqa: E402
from el1_rule import G9, GRIDS, VARIANTS, moved  # noqa: E402   (rule E1a's grids and its seven variants, unchanged)

PREF = el1_tail.PREF
PAIRS = {"V": ("S10_O5", "S10_O5_gl5"),
         "S8/O4": ("S8_O4", "S8_O4_gl5"),
         "S6/O5": ("S6_O5", "S6_O5_gl5"),
         "S6/O4": ("S6_O4", "S6_O4_gl5"),
         "S6/O4, q_N at order 10": ("S6_O4_o10", "S6_O4_gl5"),
         "S6/O4, P_pwf with the ladder to 20480": ("S6_O4_top20480", "S6_O4_gl5")}
MIXED = {"S6/O4, P_pwf with the ladder to 20480": ("rungs",)}      # keys of SAME that may differ within a pair
ORDER_ROWS = ("S6_O4", "S6_O4_o8")                                  # P_ver on run 27's 13 k, orders 6 and 8
# --smoke: the SEEN pair S6/O4 in place of every pair with a new row; prints no number (a test that the code
# runs; not the rule)
SMOKE = {"V": PAIRS["S6/O4"], "S8/O4": PAIRS["S6/O4"], "S6/O5": PAIRS["S6/O4"]}
LIMITS = {"pwf_b": 1e-9, "pwf_trk": 1e-5, "pwf_closure_gap": 5e-3, "ver_check1": 1e-7, "ver_check2": 1e-7,
          "ver_check3": 1e-9, "ver_check4": 1e-6, "ver_check5": 1e-9, "ver_k_quadrature": 1e-7,
          "residual": 1e-3, "delta": 2.0}
SAME = ("omega_s", "omega", "steep_omega", "rungs", "cross", "amax", "cplus", "spectators")
T_P_MIN = 4.68                # the smallest |p| of the exactly known cases read by term (t)
E2P_T_AFTER = 0.034           # run 15, NOTES.md 23e(i): rule E2P's term (t) at the value's own p


def load_constants():
    a = json.loads((HERE / "el1_a1_23P.json").read_text())["rule"]
    b = json.loads((HERE / "el1_b1_c1_23P.json").read_text())
    d = json.loads((HERE / "el1_d1_23P.json").read_text())["rule"]
    c = {"A1": float(a["value"]), "B1": float(b["B1"]["value"]), "C1": float(b["C1"]["value"]), "D1": float(d["value"])}
    cu = {"B1": float(b["B1"]["u"]), "C1": float(b["C1"]["u"]), "D1": float(d["u"])}
    return c, cu


def make_pair(pw, ve, mixed=()):
    """(P_pwf row, P_ver row with its low integrals) on the same state and the same families."""
    for key in SAME:
        if key not in mixed:
            assert pw[key] == ve[key], key
    assert abs(pw["E"] - ve["E"]) < 1e-12 and abs(pw["s"] / ve["s"] - 1) < 1e-12
    ve = dict(ve)
    ve["low_integrals"] = el1_p_ver.low_integrals(ve)
    return pw, ve


def f_low(pair, K):
    """F_pwf(K) + F_ver(K): the principal value and the finite part of int_0^K k P_L1 dk of the row."""
    pw, ve = pair
    li = ve["low_integrals"]
    i = [float(k) for k in li["K"]].index(float(K))
    return el1_p_pwf.low_integral(pw, float(K)) + li["F_ver"][i]


def e0(pair, K, c):
    F = f_low(pair, K) - (c["A1"] * K + 2 * c["B1"] * math.sqrt(K) + c["C1"] / 2 * math.log(K) ** 2 + c["D1"] * math.log(K))
    return PREF * (F + el1_tail.rho(c["B1"]) * el1_tail.t_hydrogen(float(K)))


def own_a1(pair):
    a = el1_p_pwf.own_a1(pair[0]["omega_s"])
    assert a is not None, "no row of rule A1P at this Omega"
    return a


def est(pair, c, grid="G9", form="PW", a1="rule"):
    """(E, the largest residual, m, p) of the fit of `form` to E0(K) on `grid`."""
    if a1 == "own":
        c = dict(c, A1=own_a1(pair))
    Ks = GRIDS[grid]
    E, p, m, resid = et.fit(Ks, [e0(pair, K, c) for K in Ks], form)
    return E, resid, m, p


def variants(pair, c):
    return {"%s on %s%s" % (form, grid, ", own A_1" if a1 == "own" else ""): est(pair, c, grid, form, a1)[0]
            for grid, form, a1 in VARIANTS}


def nodes(pair, lo, hi):
    pw, ve = pair
    ks, kv = np.array(ve["k"]), np.array(ve["k_P_ver"])
    sel = (ks >= lo) & (ks <= hi)
    return ks[sel], el1_p_pwf.kp(pw, ks[sel]) + kv[sel]


def delta(pair, c):
    """Guard G3: rest(k) - rho rest_H(k) at the row's nodes between 300 and 3000."""
    ks, kp = nodes(pair, 300, 3000)
    rest = ks * (kp - own_a1(pair) - c["B1"] / np.sqrt(ks)) - c["C1"] * np.log(ks) - c["D1"]
    hrest = np.array([k * el1_tail.w_hydrogen(float(k)) for k in ks])
    d = rest - el1_tail.rho(c["B1"]) * hrest
    return {"k": [float(k) for k in ks], "Delta": [float(v) for v in d], "largest": float(np.max(np.abs(d)))}


def c5(pair, c, drop_last=False):
    """Check C5, reported only (el1_rule.c5 with this file's readers): the joint free fit of A, B, C, D to
    k P_L1 - rho k P_L1(He+) at the row's nodes in [100, 2000]; returns fit - exact."""
    ks, kp = nodes(pair, 100, 2000)
    rho, h = el1_tail.rho(c["B1"]), el1_tail.hydrogen_constants()
    d = kp - rho * np.array([el1_tail.kp_h(float(k)) for k in ks])
    exact = [own_a1(pair) - rho * h["A"], 0.0, 0.0, c["D1"] - rho * h["D"]]
    cols = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks, ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        cols = cols[:-1]
    M = np.stack(cols, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef = np.linalg.lstsq(M / scale, d, rcond=None)[0] / scale
    return {"ABCD"[i]: float(coef[i] - exact[i]) for i in range(4)}


def guard1(pw, ve):
    """The built-in checks of one P_pwf row and one P_ver row on the nodes, with the largest k-quadrature guard
    over G10. Returns (numbers, ok)."""
    li = ve["low_integrals"]
    idx = [[float(k) for k in li["K"]].index(float(K)) for K in GRIDS["G10"]]
    rc = el1_p_ver.row_checks(ve)
    neg = lambda row: {f: p["negative_omegas"] for f, p in row["families"].items()}        # noqa: E731
    out = {"pwf_b": max(abs(p["check1_b_quadrature_error"]) for p in pw["families"].values()),
           "pwf_trk": abs(pw["trk"] - 2), "pwf_closure_gap": pw["closure_minus_A1_HA_side"],
           "ver_check1": rc["check1"], "ver_check2": rc["check2"], "ver_check3": rc["check3"], "ver_check4": rc["check4"],
           "ver_check5": max(abs(x) for x in ve["families"]["S"]["pole"]["split"]["check5_split_rel"]),
           "ver_k_quadrature": max(max(abs(v[i]) for i in idx) for v in li["guards"].values())}
    ok = (all(out[k] <= LIMITS[k] for k in out if k != "pwf_closure_gap")
          and 0 < out["pwf_closure_gap"] < LIMITS["pwf_closure_gap"]
          and neg(pw) == {"S": 1, "Pe": 0, "D": 0} and neg(ve) == {"S": 1, "Pe": 0, "D": 0})
    return out, bool(ok)


def exact_case_ratio():
    """Term (t): the largest |PW on G9 - exact|/|p| of the exactly known case at lam = 1.01, 1.02, 0.98 (run 10's
    stored files: the error from the .json, p from the .txt), and the |p| read."""
    cal = json.loads((HERE / "el1_estimator_test.json").read_text())
    text = (HERE / "el1_estimator_test.txt").read_text()
    out = {}
    for lam in ("1.01", "1.02", "0.98"):
        block = text.split("lam = %s " % lam)[1].split("lam = ")[0]
        m = re.search(r"PW on G9\s+E - exact = ([-+0-9.]+)\s+p = ([-+0-9.]+)", block)
        err, p = cal[lam]["variants minus exact"]["PW on G9"], float(m.group(2))
        assert abs(err - float(m.group(1))) < 1e-6
        out[lam] = {"error": err, "p": p, "ratio": abs(err / p)}
    return max(v["ratio"] for v in out.values()), out


def order_bound(ver_rows):
    """Term (c): d = the largest |k P_ver(order 8) - k P_ver(order 6)| on ORDER_ROWS, and sum_i |w_i| PREF K_i d."""
    a, b = (ver_rows[n] for n in ORDER_ROWS)
    assert a["k"] == b["k"] and (a["order"], b["order"]) == (6, 8) and all(a[k] == b[k] for k in SAME)
    d = float(np.max(np.abs(np.array(a["k_P_ver"]) - np.array(b["k_P_ver"]))))
    w = et.weights(np.array(G9, float), "PW")
    return d, float(sum(abs(wi) * PREF * K * d for wi, K in zip(w, G9)))


def apply_rule(pwf_rows, ver_rows, c, cu, pairs=PAIRS):
    need_p = {a for a, _ in pairs.values()}
    need_v = {b for _, b in pairs.values()} | set(ORDER_ROWS)
    missing = sorted({a for a in need_p if a not in pwf_rows} | {b for b in need_v if b not in ver_rows})
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    P = {k: make_pair(pwf_rows[a], ver_rows[b], MIXED.get(k, ())) for k, (a, b) in pairs.items()}
    why, checks = {}, {}
    for k, pair in P.items():
        checks[k], ok = guard1(*pair)
        if not ok:
            why.setdefault("G1", []).append(k)
    value, resid, m, p = est(P["V"], c)
    if not resid < LIMITS["residual"]:
        why["G2"] = resid
    dl = delta(P["V"], c)
    if not dl["largest"] <= LIMITS["delta"]:
        why["G3"] = dl["largest"]
    forms = variants(P["V"], c)
    e = {k: est(pair, c)[0] for k, pair in P.items()}
    li = P["V"][1]["low_integrals"]
    idx = [[float(k) for k in li["K"]].index(float(K)) for K in G9]
    g = max(max(abs(v[i]) for i in idx) for v in li["guards"].values())
    w = et.weights(np.array(G9, float), "PW")
    rho = el1_tail.rho(c["B1"])
    he_u = float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L1"]["u"])
    ratio, cases = exact_case_ratio()
    d_order, c_term = order_bound(ver_rows)
    d68 = e["S8/O4"] - e["S6/O4"]
    d810 = (e["V"] - e["S6/O5"]) - d68
    budget = {
        "(a) the state": max(2 * abs(d810), abs(d68) / 2),
        "(b) the bulk sets, Omega_f 4 -> 5": 2 * abs(e["S6/O5"] - e["S6/O4"]),
        "(c) order of P_ver 6 -> 8 (a bound)": c_term,
        "(d) order of q_N in P_pwf 8 -> 10": abs(e["S6/O4, q_N at order 10"] - e["S6/O4"]),
        "(e) the ladder's top on the P_pwf half, 5120 -> 20480": abs(e["S6/O4, P_pwf with the ladder to 20480"] - e["S6/O4"]),
        "(f) forms and grids": max(forms.values()) - min(forms.values()),
        "(g) constants": sum(abs(est(P["V"], moved(c, n, cu[n]))[0] - value) for n in ("B1", "C1", "D1")),
        "(h) E_L1(He+)": rho * he_u,
        "(q) k quadrature of P_ver": float(sum(abs(wi) * PREF * abs(li["F_ver"][i]) * g for wi, i in zip(w, idx))),
        "(t) estimator on the exactly known case": ratio * max(abs(p), T_P_MIN)}
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "sum_of_budget": sum(budget.values()), "budget": budget, "forms": forms,
           "fit_PW_on_G9": {"largest_residual": resid, "m": m, "p": p,
                            "term_t": {"ratio": ratio, "cases": cases, "p_min": T_P_MIN,
                                       "extrapolated": bool(abs(p) > max(abs(v["p"]) for v in cases.values()))}},
           "est": e, "steps_signed": {"the state, Omega 6 -> 10 at Omega_f = 5": e["V"] - e["S6/O5"],
                                      "the state, Omega 6 -> 8 at Omega_f = 4 (D68)": d68,
                                      "the state, Omega 8 -> 10 as their difference (D810)": d810,
                                      "the bulk sets, Omega_f 4 -> 5": e["S6/O5"] - e["S6/O4"],
                                      "order of q_N 8 -> 10": e["S6/O4, q_N at order 10"] - e["S6/O4"],
                                      "the ladder's top on the P_pwf half": e["S6/O4, P_pwf with the ladder to 20480"] - e["S6/O4"]},
           "order_of_P_ver_largest_pointwise_difference": d_order,
           "E0_of_V": {str(K): e0(P["V"], K, c) for K in GRIDS["G10"]},
           "pole_terms_of_V": {key: P["V"][1]["low_integrals"]["pole_terms"][key] for key in ("omega_1", "beta_1", "L_pole")},
           "guard_G3_Delta": dl, "built_in_checks": checks,
           "check_C5_joint_reported_not_a_guard": {"seven terms": c5(P["V"], c), "six terms": c5(P["V"], c, drop_last=True)},
           "label": "estimate; rule E1P of el1_p_rule.py (see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def total(e1):
    """Rule ELP: E_L(2^3P) = E_L1 + E_L2 + E_L3, u added linearly with E_L2's term (t) replaced (the docstring);
    and E_L - E_L(He+ 1s)."""
    e2 = json.loads((HERE / "el2_23P.json").read_text())["rule"]
    e3 = json.loads((HERE / "el3_23P.json").read_text())["rule"]
    he = json.loads((HERE / "hydrogen_el_Z2.json").read_text())["E_L"]
    u2 = e2["u"] - e2["budget"]["(t) estimator on the exactly known case"] + E2P_T_AFTER
    parts = {"E_L1 (rule E1P)": {"value": e1.get("value"), "u": e1.get("u")},
             "E_L2 (rule E2P; u with its term (t) replaced by 0.034, run 15)": {"value": e2["value"], "u": u2, "u_of_rule_E2P": e2["u"]},
             "E_L3 (rule E3P)": {"value": e3["value"], "u": e3["u"]}}
    if any(p["value"] is None for p in parts.values()):
        return {"value": None, "why": "a part has no value", "parts": parts}
    value, u = sum(p["value"] for p in parts.values()), sum(p["u"] for p in parts.values())
    return {"value": value, "u": u, "parts": parts,
            "minus_He+": {"value": value - float(he["value"]), "u": u + float(he["u"]), "E_L(He+ 1s), rule H": he["value"]},
            "label": "estimate; rule ELP of el1_p_rule.py: the sum of rules E1P, E2P and E3P, u added linearly"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pwf-rows", default=str(HERE / "el1_p_pwf_rows"))
    ap.add_argument("--ver-rows", default=str(HERE / "el1_p_ver_rows"))
    ap.add_argument("--out")
    ap.add_argument("--out-total", default=str(HERE / "el_23P.json"))
    ap.add_argument("--smoke", action="store_true", help="a SEEN pair in place of V; prints no number")
    args = ap.parse_args()
    pwf = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.pwf_rows).glob("*.json"))}
    ver = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.ver_rows).glob("*.json"))}
    c, cu = load_constants()
    if args.smoke:
        res = apply_rule(pwf, ver, c, cu, dict(PAIRS, **SMOKE))
        if res.get("value") is None and "missing rows" in res.get("why", {}):
            print("smoke run: rows missing:", res["why"]["missing rows"])
            return
        total(dict(res, value=res["est_V"], u=res["sum_of_budget"]))
        print("smoke run on seen rows: the code ran; keys:", sorted(res))
        return
    res = apply_rule(pwf, ver, c, cu)
    print(json.dumps({k: v for k, v in res.items() if k not in ("built_in_checks", "guard_G3_Delta")}, indent=1))
    if args.out:
        keys = SAME + ("N_state", "order", "s_order", "points")
        out = {"state": "2^3P", "quantity": "E_L1 (alpha^7 m; YPP18 label eqL12, first part)", "rule": res, "pairs": PAIRS,
               "constants": c, "constants_u": cu, "rho": el1_tail.rho(c["B1"]), "E_L1_He+": el1_tail.el1_hydrogen(),
               "rows": {"P_pwf": {n: {k: r.get(k) for k in keys} for n, r in pwf.items()},
                        "P_ver": {n: {k: r.get(k) for k in keys} for n, r in ver.items()}},
               "label": "estimate; rule E1P of helium/w3/el1_p_rule.py, pushed before the rows S10_O5_gl5, S8_O4_gl5 and S6_O5_gl5 existed"}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        tot = total(res)
        pathlib.Path(args.out_total).write_text(json.dumps({
            "state": "2^3P", "quantity": "E_L = E_L1 + E_L2 + E_L3 (alpha^7 m; PYP21 Table 5, row E_L)", "rule": tot,
            "label": "estimate; rule ELP of helium/w3/el1_p_rule.py; the preregistered row of W3 for 2^3P"}, indent=1) + "\n")
        print(json.dumps(tot, indent=1))


if __name__ == "__main__":
    main()
