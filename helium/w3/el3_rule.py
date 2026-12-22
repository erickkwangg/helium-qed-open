#!/usr/bin/env python3
"""W3 step 3: RULE E3a for a first value of E_L3 of helium 2^3S, from rows of el3_pl3.py. Run 6 (2026-12-22).
Every number is an **estimate**.

    python helium/w3/el3_rule.py --rows helium/w3/el3_pl3_rows --survey          # tables of every stored row (no rule)
    python helium/w3/el3_rule.py --rows helium/w3/el3_pl3_rows --out helium/w3/el3_23S.json

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (rule R0 of NOTES.md: a rule says which rows it knows)
- Two trial rows of el3_pl3.py, both diagnostics: a debugging row (state at Omega_S = 6, Omega_P = Omega_D = 3, five
  rungs, order 6; only its checks and closures), and T = S8/P5/D5 (el3_pl3_rows/S8_P5_D5.json, order 8, N_P = 528,
  N_D = 584): its checks (check 1 at most 4.3e-11, check 2 8.0e-12, check 3 6.3e-10 and 3.7e-10), its closures
  (G_3 0.032570918, F_3 2.1212462, A_3 -49.76293 against our 0.032569625, 2.121589807, -49.768159), check 5 (the
  ratios are 1 within 1e-4 for most of the lowest states), and this file's survey of it:
      E0(K) at K = 200, 500, 1000, 2000, 5000:  -1095.3464, -1095.2319, -1095.1441, -1095.0336, -1094.7844
      L on M -1094.4705, Q on M -1094.5684, L on lo -1094.6159, L on hi -1094.1382; largest residual (L on M) 2.9e-3
      check C5, joint fit minus exact: A +3.3e-4, B +0.0020, C -0.064, D +0.49; one constant free: A +3.3e-4,
      B +0.018, C +0.15, D +1.5.
  So I know that this estimator gives about -1094.5 at S8/P5/D5, that its four variants spread over 0.48 there, and
  that E0(K) of that row still rises above K = 1000 (the basis does not follow the tail that far; E_L3's tail is
  about 35 times E_L2's: He+'s k^-3/2 coefficient is near -4000 against +117).
- Our own E_L3(He+ 1s) = -1057.388 and rho = 1.0370 (so rho E_L3(He+) = -1096.5).
- Published numbers: I have NOT seen the published E_L3 of 2^3S (YPP18 Table 1, PYP21 Table 1), in this run or,
  by the notes, in any earlier run of W3 (run 2's disclosure lists A_2, D_2 and E_L2 only); nor the published E_L1
  or E_L of helium. Table 1's A_3, D_3, F_3, G_3 of 2^3S I have seen (compared in runs 2, 5 and 6).

THE ESTIMATOR (rule E2a's, for the third part; el3_pl3.py and el3_tail.py define the pieces)
    E0(K) = (2/3 pi) [F_N(K) + rho T_H(K)],
    F_N(K) = int_0^K kPt_N dk - [A_3 K + 2 B_3 sqrt K + (C_3/2) ln^2 K + D_3 ln K]     (closed form from the rows),
    T_H(K) = int_K^oo w_H dk for He+(1s),   rho = B_3(He)/B_3(He+),
with our own constants (A_3 of rule A3, B_3, C_3, D_3 of rule D3). With x = K^-1/2,
    form L:   E0(K) = E - p x - x^2 (q + s ln K)          form Q:   E0(K) = E - p x - q x^2 - r x^3
are fitted by least squares with equal weights on rule E2a's grids
    M: K = 200, 300, 500, 700, 1000, 1500, 2000;   lo: 150 ... 1500;   hi: 300 ... 3000,
and est(row) = E of form L on grid M. A "row" is a pair (3P channel, 3D channel) of the same state.

ROWS (families of el3_pl3.py: the rung at 5, the dense ladder to 20480, a <= 1, c <= 1; order 8 unless said)
    new, computed after this rule is pushed:
      V  = S10/P7 with S10/D7     (the value's row; N_P = 864, N_D = 984)
      W  = S10/P6 with S10/D6     (N_P = 688, N_D = 772)
      W5 = S10/P5/D5
      O  = S8/P5/D5 at order 10
      B4 = T's 3P channel with S8/D4;   X4 = T's 3P channel with S8/D4 plus the other 3D channels (el3_pl3's
           --xchannel: the d wave on the electron that is not steep, and kind '12' on the rungs; N_D = 1041)
    seen: T = S8/P5/D5.

VALUE: est(V).

u, added linearly (PREREGISTRATION.md section 2 and rule R1 of NOTES.md):
  (a) Omega_P and Omega_D:  2 |est(V) - est(W)|
  (b) Omega_S:              2 |est(W5) - est(T)|
  (c) quadrature order:     |est(O) - est(T)|
  (x) other 3D channels:    2 |est(X4) - est(B4)|      (one step: twice its whole effect)
  (f) tail:                 the spread (largest minus smallest) of {L on M, Q on M, L on lo, L on hi} for V
  (g) constants:            sum over A_3, B_3, C_3, D_3 of |est(V) with the constant moved by its u - est(V)|
                            (B_3 also moves rho)
  (h) E_L3(He+ 1s):         rho times its u (rule H)
Reported, not in u: est(P7 with D6) - est(W) and est(P6 with D7) - est(W), which say which channel moves.
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used: check 1 (d by quadrature against the exact d) <= 1e-9; check 2 (J with the quadrature d)
      <= 1e-9; check 3 (each channel's spectrum against 512-bit solves) <= 1e-7.
  G2  row V: every residual of form L on grid M is below 0.02 in absolute value (T has 0.003; rule E2a's limit
      was 0.002 for a tail 35 times smaller).
  G3  check C5 (NOTES.md section 3), rule E2a's form: on 24 points k = 100 ... 2000 (geometric),
      d(k) = kPt_N(k) - rho kPt_H(k) is fitted with A, B, C, D free,
          d = A + B/sqrt k + C ln k/k + D/k + c3 k^-3/2 + (d1 ln k + d0) k^-2          (J = 7 terms; J - 1 drops d0),
      and compared with A_3 - rho A_H, 0, 0, D_3 - rho D_H. A constant is reproduced if
          |fit - exact| <= 10 |fit(J) - fit(J - 1)| + 2 |fit_V(J) - fit_W(J)| + 2 |fit_W(J) - fit_W5(J)|,
      that is: within the fit's own instability plus twice the change over the last two basis steps. (Rule E2a
      had one basis step. Two are taken here, decided before any of these rows exists, because T's deviation in A,
      3.3e-4, is far above the fit's own instability, 1e-5: for E_L3 the test rests on the deviation shrinking as
      the basis grows, and one step may be too short to show it.) All four must be reproduced on row V.
      Reported with it, not a guard: the four fits with ONE constant free and the other three exact.

WHAT THIS RULE'S u DOES NOT COVER (known gaps; the value is a first estimate, not W3's final E_L3)
  - directions that no row varies: the ladder's ends and density, the powers a and c on the rungs, the 'x'
    channel of the 3P family for these sources, the spectator exponents, other exponents for the bulk sets, and
    cross effects of two directions;
  - the tail beyond the two fit forms (E0(K) of T still rises above K = 1000);
  - the double-precision diagonalization beyond check 3;
  - the no-repulsion test of NOTES.md section 5 (item 5): this value has NOT passed it.

THEN, and only after el3_23S.json with the value is pushed: compare_el3.py compares it with YPP18 Table 1 and
PYP21 Table 1 under the section 2 rule (an intermediate row of the preregistered E_L, not the confirmatory total).
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_pl3  # noqa: E402
import el3_tail  # noqa: E402

GRIDS = {"M": [200, 300, 500, 700, 1000, 1500, 2000],
         "lo": [150, 200, 300, 500, 700, 1000, 1500],
         "hi": [300, 500, 700, 1000, 1500, 2000, 3000]}
PREF = el3_tail.C3PREF
# name -> (file of the 3P channel, file of the 3D channel)
PAIRS = {"V": ("S10_P7", "S10_D7"), "W": ("S10_P6", "S10_D6"), "W5": ("S10_P5_D5", "S10_P5_D5"),
         "T": ("S8_P5_D5", "S8_P5_D5"), "O": ("S8_P5_D5_n10", "S8_P5_D5_n10"),
         "B4": ("S8_P5_D5", "S8_D4"), "X4": ("S8_P5_D5", "S8_D4_x"),
         "P7 with D6": ("S10_P7", "S10_D6"), "P6 with D7": ("S10_P6", "S10_D7")}
LIMITS = {"check1": 1e-9, "check2": 1e-9, "check3": 1e-7, "residual": 0.02}


def load_constants():
    """A_3 (rule A3), B_3, C_3, D_3 (rule D3) of 2^3S with their u: our own values, all compared in runs 5 and 6."""
    a3 = json.loads((HERE / "el3_a3_23S.json").read_text())["rule"]
    d3 = json.loads((HERE / "el3_d3_23S.json").read_text())
    c = {"A3": a3["value"], "B3": d3["B3"]["value"], "C3": d3["C3"]["value"], "D3": d3["D3"]["value"]}
    cu = {"A3": a3["u"], "B3": d3["B3"]["u"], "C3": d3["C3"]["u"], "D3": d3["D3"]["u"]}
    return c, cu


def bracket(c, K):
    return c["A3"] * K + 2 * c["B3"] * math.sqrt(K) + c["C3"] / 2 * math.log(K) ** 2 + c["D3"] * math.log(K)


def e0(pair, K, c):
    """E0(K) = (2/3 pi) [F_N(K) + rho T_H(K)] for pair = (omega_n, W_n) of el3_pl3.weights."""
    om, W = pair
    return PREF * (el3_pl3.low_integral(om, W, K) - bracket(c, K) + el3_tail.rho(c["B3"]) * el3_tail.t_hydrogen(K))


def fit(pair, c, grid="M", form="L"):
    """(E, coefficients, residuals) of the least-squares fit of E0(K) on a grid (rule E2a's two forms)."""
    Ks = np.array(GRIDS[grid], float)
    y = np.array([e0(pair, K, c) for K in Ks])
    x = Ks ** -0.5
    M = np.stack([np.ones_like(x), -x, -x**2, -x**2 * np.log(Ks) if form == "L" else -x**3], axis=1)
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(coef[0]), [float(v) for v in coef], [float(v) for v in (M @ coef - y)]


def est(pair, c):
    return fit(pair, c)[0]


def c5(pair, c, drop_last=False, free=(0, 1, 2, 3)):
    """Check C5: free fit of d(k) = kPt_N - rho kPt_H on 24 geometric points in [100, 2000]; returns fit - exact
    for the free constants among (A, B, C, D) (rule E2a's check, for the third part)."""
    om, W = pair
    ks = np.geomspace(100, 2000, 24)
    rho = el3_tail.rho(c["B3"])
    h = el3_tail.hydrogen_constants()
    d = el3_pl3.kpt(om, W, ks) - rho * np.array([el3_tail._kpt_h(float(k)) for k in ks])
    exact = [c["A3"] - rho * h["A"], 0.0, 0.0, c["D3"] - rho * h["D"]]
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


def moved(c, name, du):
    out = dict(c)
    out[name] = c[name] + du
    return out


def guard1(row):
    """The largest of each built-in check of a row (None where the row has no such channel)."""
    g = {}
    if row.get("N_P"):
        g["check1"] = max(row["check1_d_quadrature_error"].values())
        g["check2"] = max(abs(v) for v in row["check2_J_quadrature_d_relative"])
        g["check3_P"] = max(abs(v) for v in row["check3_P_spectrum_minus_solve_relative"])
    if row.get("N_D"):
        g["check3_D"] = max(abs(v) for v in row["check3_D_spectrum_minus_solve_relative"])
    return g


def guard1_ok(g):
    return (g.get("check1", 0) <= LIMITS["check1"] and g.get("check2", 0) <= LIMITS["check2"]
            and g.get("check3_P", 0) <= LIMITS["check3"] and g.get("check3_D", 0) <= LIMITS["check3"])


def apply_rule(rows, c, cu):
    """rows: {file stem: row}. Returns the rule's result ('value' None if it gives none)."""
    need = sorted({n for pair in PAIRS.values() for n in pair})
    missing = [n for n in need if n not in rows]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    P = {k: el3_pl3.weights(rows[p], rows[d]) for k, (p, d) in PAIRS.items()}
    why = {}
    checks = {n: guard1(rows[n]) for n in need}
    bad = [n for n in need if not guard1_ok(checks[n])]
    if bad:
        why["G1"] = bad
    value, coef, resid = fit(P["V"], c)
    if max(abs(v) for v in resid) >= LIMITS["residual"]:
        why["G2"] = resid
    jV, jV1, jW, jW5 = c5(P["V"], c), c5(P["V"], c, drop_last=True), c5(P["W"], c), c5(P["W5"], c)
    c5_rows = {}
    for name in "ABCD":
        tol = 10 * abs(jV[name] - jV1[name]) + 2 * abs(jV[name] - jW[name]) + 2 * abs(jW[name] - jW5[name])
        c5_rows[name] = {"fit_minus_exact": jV[name], "J_step": jV[name] - jV1[name], "basis_step": jV[name] - jW[name],
                         "basis_step_before": jW[name] - jW5[name], "tolerance": tol, "reproduced": abs(jV[name]) <= tol}
    if not all(v["reproduced"] for v in c5_rows.values()):
        why["G3"] = [k for k, v in c5_rows.items() if not v["reproduced"]]
    single = {name: c5(P["V"], c, free=(i,))[name] for i, name in enumerate("ABCD")}
    forms = {"L on M": value, "Q on M": fit(P["V"], c, "M", "Q")[0], "L on lo": fit(P["V"], c, "lo")[0],
             "L on hi": fit(P["V"], c, "hi")[0]}
    e = {k: est(p, c) for k, p in P.items()}
    he_u = json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]["E_L3"]["u"]
    budget = {"(a) Omega_P and Omega_D": 2 * abs(e["V"] - e["W"]),
              "(b) Omega_S": 2 * abs(e["W5"] - e["T"]),
              "(c) quadrature order": abs(e["O"] - e["T"]),
              "(x) other 3D channels": 2 * abs(e["X4"] - e["B4"]),
              "(f) tail forms and grids": max(forms.values()) - min(forms.values()),
              "(g) constants": sum(abs(est(P["V"], moved(c, n, cu[n])) - value) for n in ("A3", "B3", "C3", "D3")),
              "(h) E_L3(He+)": el3_tail.rho(c["B3"]) * float(he_u)}
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "budget": budget, "forms": forms, "fit_L_on_M": {"coefficients E, p, q, s": coef, "residuals": resid},
           "est": e, "steps_signed": {"V - W": e["V"] - e["W"], "W - W5": e["W"] - e["W5"], "W5 - T": e["W5"] - e["T"],
                                      "O - T": e["O"] - e["T"], "X4 - B4": e["X4"] - e["B4"],
                                      "P7 with D6 - W": e["P7 with D6"] - e["W"], "P6 with D7 - W": e["P6 with D7"] - e["W"]},
           "E0_of_V": {str(K): e0(P["V"], K, c) for K in sorted({k for g in GRIDS.values() for k in g})},
           "check_C5_joint": c5_rows, "check_C5_one_constant_free_fit_minus_exact": single,
           "built_in_checks": checks,
           "label": "estimate; rule E3a of el3_rule.py (a first value; see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def survey(rows, c, out=None):
    """Tables for the notes (no rule is applied): the built-in checks and closures of every stored row, and
    E0(K) with the four fits for every row that holds both channels."""
    Ks = [50, 100, 200, 300, 500, 1000, 2000, 3000, 5000]
    L = ["W3 (E_L3 of 2^3S): every stored row of el3_pl3.py; estimates; convergence data, no rule is applied here", ""]
    for name, r in rows.items():
        g = guard1(r)
        L.append(f"{name}: N_P = {r['N_P']}, N_D = {r['N_D']}, {r['points']} points, seconds "
                 + ", ".join(f"{k} {v:.0f}" for k, v in r["seconds"].items()))
        L.append("   checks: " + ", ".join(f"{k} {v:.1e}" for k, v in g.items())
                 + (f"; TRK {r['trk']:.9f}" if "trk" in r else ""))
        if "closure_A3" in r:
            L.append(f"   closures: G_3 {r['closure_G3']:.9f}, F_3 {r['closure_F3']:.7f}, A_3 {r['closure_A3']:.5f}")
    both = {n: r for n, r in rows.items() if r["N_P"] and r["N_D"]}
    L += ["", "E0(K) = (2/3 pi) [F_N(K) + rho T_H(K)] and its extrapolations (rule E2a's forms)",
          "%-16s" % "row" + "".join("%11g" % K for K in Ks) + "    L on M     Q on M     L on lo    L on hi    resid"]
    pairs = {name: el3_pl3.weights(r) for name, r in both.items()}
    # added after the rule was pushed (the rule's text and functions are unchanged): the rule's pairs of files too
    pairs.update({"%s = %s + %s" % (k, a, b): el3_pl3.weights(rows[a], rows[b]) for k, (a, b) in PAIRS.items()
                  if a != b and a in rows and b in rows})
    for name, p in pairs.items():
        f = [fit(p, c, g, form)[0] for g, form in (("M", "L"), ("M", "Q"), ("lo", "L"), ("hi", "L"))]
        L.append("%-16s" % name + "".join("%11.4f" % e0(p, K, c) for K in Ks)
                 + "  %10.4f %10.4f %10.4f %10.4f  %.0e" % (*f, max(abs(v) for v in fit(p, c)[2])))
    ks = [10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
    L += ["", "k [kPt - A_3 - B_3/sqrt k - C_3 ln k/k]   (tends to D_3 = %.4f plus k w(k) where the bases follow the tail)" % c["D3"],
          "%-16s" % "row" + "".join("%11g" % k for k in ks)]
    for name, (om, W) in pairs.items():
        kk = np.array(ks, float)
        L.append("%-16s" % name + "".join("%11.3f" % v for v in kk * (el3_pl3.kpt(om, W, kk) - c["A3"] - c["B3"] / np.sqrt(kk)
                                                                      - c["C3"] * np.log(kk) / kk)))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default=str(HERE / "el3_pl3_rows"))
    ap.add_argument("--out")
    ap.add_argument("--survey", action="store_true")
    args = ap.parse_args()
    rows = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.rows).glob("*.json"))}
    c, cu = load_constants()
    if args.survey:
        return survey(rows, c, args.out)
    res = apply_rule(rows, c, cu)
    out = {"state": "2^3S", "quantity": "E_L3 (alpha^7 m; YPP18 label eqL3)", "rule": res,
           "constants": c, "constants_u": cu, "rho": el3_tail.rho(c["B3"]), "E_L3_He+": float(el3_tail.el3_hydrogen()),
           "rows": {n: {k: r.get(k) for k in ("omega_s", "omega_p", "omega_d", "amax", "cmax", "xchannel", "order", "N_P",
                                              "N_D", "closure_G3", "closure_F3", "closure_A3")} for n, r in rows.items()}}
    print(json.dumps({k: v for k, v in res.items() if k not in ("E0_of_V", "built_in_checks")}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
