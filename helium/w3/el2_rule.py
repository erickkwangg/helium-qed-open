#!/usr/bin/env python3
"""W3 step 3: RULE E2a for a first value of E_L2 of helium 2^3S (first precision milestone of NOTES.md section 5),
from rows of el2_pl2.py. Run 3 (2026-12-21). Every number is an **estimate**.

    python helium/w3/el2_rule.py --rows helium/w3/el2_pl2_rows --out helium/w3/el2_23S.json

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (rule R0 of NOTES.md: a rule says which rows it knows)
- Trial D (NOTES.md section 11): the rows S8/P4, S8/P5, S8/P6 and S8/P5 with a <= 2 of el2_pl2.py (state at
  Omega_S = 8, order 8), their tables of F_N(K) and E0(K), and this file's functions run on three of them:
      row            L on M     Q on M     L on lo    L on hi    largest residual (L on M)
      S8/P5          335.7820   335.7856   335.8020   335.7304   4.3e-4
      S8/P5 a <= 2   335.8561   335.8467   335.8545   335.8589   2.5e-5
      S8/P6          335.8535   335.8450   335.8540   335.8495   2.7e-5
  and check C5 on S8/P6: joint fit minus exact A -2.9e-5, B 6.5e-3, C -0.18, D 1.3 (each inside its tolerance, a
  weak test on this window); one constant free: A 2.4e-6, B 1.4e-4, C 1.3e-3, D 1.3e-2.
  So I know that the estimator gives about 335.85 at Omega_S = 8, and that S8/P5 lies 0.07 lower because that basis
  is not converged above K = 500. The rows S8/P7, S8/P5 at order 10, S10/P5 and S8/P5 with the half-step ladder
  were being computed or finished but not looked at.
- No row at Omega_S = 10 with Omega_P >= 6. The value below comes from such rows, computed after this rule is pushed.
- Published numbers: in THIS run I have not opened the published E_L2 (I did not read reference_values.yaml's
  rows for E_L2 or the paper's Table 1). Run 2's lead saw Table 1's line with E_L2 (NOTES.md section 10), so the
  task as a whole is not blind; this rule uses no published number.

THE ESTIMATOR (el2_tail.py and el2_pl2.py define the pieces)
    E0(K) = (4/3 pi) [F_N(K) + rho T_H(K)],
    F_N(K) = int_0^K k P_N dk - [A_2 K + 2 B_2 sqrt K + (C_2/2) ln^2 K + D_2 ln K]    (closed form from the row),
    T_H(K) = int_K^oo w_H dk for He+(1s),   rho = B_2(He)/B_2(He+),
with run 2's constants (A_2 of rule A2g, D_2 of rule D2, B_2 and C_2 from H3's Q1). E0(K) differs from E_L2 by
-(4/3 pi) int_K^oo dw dk, where dw = w - rho w_H starts at k^-3/2; its integral is expected to behave as
p K^-1/2 + (q + s ln K)/K (the state-dependent part of the next terms of the expansion; the logarithm appears
because the k^-2 term of such tails carries one, as hydrogen's does). So, with x = K^-1/2,
    form L:   E0(K) = E - p x - x^2 (q + s ln K)          (4 parameters)
    form Q:   E0(K) = E - p x - q x^2 - r x^3             (4 parameters, no logarithm)
are fitted by least squares with equal weights on
    grid M (main):  K = 200, 300, 500, 700, 1000, 1500, 2000
    grid lo:        K = 150, 200, 300, 500, 700, 1000, 1500
    grid hi:        K = 300, 500, 700, 1000, 1500, 2000, 3000
and est(row) = E of form L on grid M.

ROWS (family and options of el2_pl2.py; dense ladder 10 ... 5120, a <= 1, c <= 1, order 8 unless said)
    new, computed after this rule is pushed:   V = S10/P7,   W = S10/P6
    seen or being computed (trial D):          S8/P5, S8/P6, S8/P5 a <= 2, S8/P5 order 10, S8/P5 half ladder

VALUE: est(V).

u, added linearly (PREREGISTRATION.md section 2 and rule R1 of NOTES.md):
  (a) Omega_P:        2 |est(V) - est(W)|
  (b) Omega_S:        2 |est(W) - est(S8/P6)|
  (c) quadrature:     |est(S8/P5 order 10) - est(S8/P5)|
  (d) powers a:       2 |est(S8/P5 a <= 2) - est(S8/P5)|      (one step: twice its whole effect)
  (e) ladder density: 2 |est(S8/P5 half) - est(S8/P5)|        (one step: twice its whole effect)
  (f) tail:           the spread (largest minus smallest) of {L on M, Q on M, L on lo, L on hi} for row V
  (g) constants:      sum over A_2, B_2, C_2, D_2 of |est(V) with the constant moved by its u - est(V)|
                      (B_2 also moves rho); u(B_2), u(C_2) from Q1, u(A_2) of rule A2g, u(D_2) of rule D2
  (h) E_L2(He+ 1s):   rho times its u (rule H: 1e-12)
(c), (d), (e) are measured at S8/P5, the only size where those rows fit this run. That base is itself not converged
(see above), so (d) and (e) will mostly measure what S8/P5 lacks and overstate the effect at Omega_P = 7: u errs on
the large side. A later rule may measure them at a larger base; this one is not changed afterwards.
A row of (a) to (e) that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every row used: check 1 (b by quadrature against the exact b) <= 1e-9; check 2 (J with the quadrature b) <= 1e-9;
      check 3 (spectrum against 512-bit solves) <= 1e-7.
  G2  row V: every residual of form L on grid M is below 0.002 in absolute value.
  G3  check C5 (NOTES.md section 3), in the form that fits a helium row: on 24 points k = 100 ... 2000 (geometric),
      d(k) = k P_N(k) - rho k P_H(k) is fitted with A, B, C, D free,
          d = A + B/sqrt k + C ln k/k + D/k + c3 k^-3/2 + (d1 ln k + d0) k^-2          (J = 7 terms; J - 1 drops d0),
      and compared with A_2 - rho A_H, 0, 0, D_2 - rho D_H. A constant is reproduced if
          |fit - exact| <= 10 |fit(J) - fit(J - 1)| + 2 |fit_V(J) - fit_W(J)|
      (rule H's criterion plus the basis step). All four must be reproduced on row V.
      Reported with it, not a guard: the four fits with ONE constant free and the other three exact, which is the
      sharper test of a single wrong constant.

WHAT THIS RULE'S u DOES NOT COVER (known gaps; the value is a first-milestone estimate, not W3's final E_L2)
  - directions of the 3P basis that no row varies: powers of r12 on the rungs (c <= 1), the ends of the ladder
    (10 and 5120), the spectator exponents (4/5 and 5/2 only), functions with the vector on the electron that is
    not steep (R3c's 'x' channel), other exponent pairs for the bulk sets;
  - the tail beyond the two fit forms (higher terms, other logarithms);
  - the double-precision diagonalization (check 3 measures it on the dipole response only);
  - the no-repulsion test of NOTES.md section 5 (item 5) is still open: this value has NOT passed it.

THEN, and only after el2_23S.json with the value is pushed: compare_el2.py compares it with YPP18 Table 1 and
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
import el2_pl2  # noqa: E402
import el2_tail  # noqa: E402

GRIDS = {"M": [200, 300, 500, 700, 1000, 1500, 2000],
         "lo": [150, 200, 300, 500, 700, 1000, 1500],
         "hi": [300, 500, 700, 1000, 1500, 2000, 3000]}
NEED = {"V": "S10_P7", "W": "S10_P6", "base": "S8_P5", "s8p6": "S8_P6", "order": "S8_P5_n10",
        "a": "S8_P5_a2", "ladder": "S8_P5_half"}
PREF = el2_tail.C2PREF


def e0(row, K, c):
    return PREF * (el2_pl2.low_integral(row, K) - el2_pl2.bracket(c, K) + el2_tail.rho(c["B2"]) * el2_tail.t_hydrogen(K))


def fit(row, c, grid="M", form="L"):
    """(E, coefficients, residuals) of the least-squares fit of E0(K) on a grid."""
    Ks = np.array(GRIDS[grid], float)
    y = np.array([e0(row, K, c) for K in Ks])
    x = Ks ** -0.5
    cols = [np.ones_like(x), -x, -x**2, -x**2 * np.log(Ks) if form == "L" else -x**3]
    M = np.stack(cols, axis=1)
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(coef[0]), [float(v) for v in coef], [float(v) for v in (M @ coef - y)]


def est(row, c):
    return fit(row, c)[0]


def c5(row, c, drop_last=False, free=(0, 1, 2, 3)):
    """Free fit of d(k) = k P_N - rho k P_H on 24 geometric points in [100, 2000]; returns fit - exact for the
    free constants among (A, B, C, D)."""
    ks = np.geomspace(100, 2000, 24)
    rho = el2_tail.rho(c["B2"])
    h = el2_tail.hydrogen_constants()
    d = el2_pl2.kp(row, ks) - rho * np.array([el2_tail._kp_h(float(k)) for k in ks])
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


def moved(c, name, du):
    out = dict(c)
    out[name] = c[name] + du
    return out


def apply_rule(rows, c, cu):
    """rows: {name: row}. c: constants; cu: their u. Returns the rule's result (value None if it gives none)."""
    missing = [n for n in NEED.values() if n not in rows]
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    R = {k: rows[n] for k, n in NEED.items()}
    why = {}
    for k, r in R.items():
        g = (max(r["check1_b_quadrature_error"].values()), max(abs(v) for v in r["check2_J_quadrature_b_relative"]),
             max(abs(v) for v in r["check3_J_spectrum_minus_solve_relative"]))
        if not (g[0] <= 1e-9 and g[1] <= 1e-9 and g[2] <= 1e-7):
            why.setdefault("G1", []).append({NEED[k]: g})
    value, coef, resid = fit(R["V"], c)
    if max(abs(v) for v in resid) >= 0.002:
        why["G2"] = resid
    jV, jV1, jW = c5(R["V"], c), c5(R["V"], c, drop_last=True), c5(R["W"], c)
    c5_rows = {}
    for name in "ABCD":
        tol = 10 * abs(jV[name] - jV1[name]) + 2 * abs(jV[name] - jW[name])
        c5_rows[name] = {"fit_minus_exact": jV[name], "J_step": jV[name] - jV1[name], "basis_step": jV[name] - jW[name],
                         "tolerance": tol, "reproduced": abs(jV[name]) <= tol}
    if not all(v["reproduced"] for v in c5_rows.values()):
        why["G3"] = [k for k, v in c5_rows.items() if not v["reproduced"]]
    single = {name: c5(R["V"], c, free=(i,))[name] for i, name in enumerate("ABCD")}
    forms = {"L on M": value, "Q on M": fit(R["V"], c, "M", "Q")[0], "L on lo": fit(R["V"], c, "lo")[0],
             "L on hi": fit(R["V"], c, "hi")[0]}
    base = est(R["base"], c)
    budget = {"(a) Omega_P": 2 * abs(value - est(R["W"], c)),
              "(b) Omega_S": 2 * abs(est(R["W"], c) - est(R["s8p6"], c)),
              "(c) quadrature order": abs(est(R["order"], c) - base),
              "(d) powers a": 2 * abs(est(R["a"], c) - base),
              "(e) ladder density": 2 * abs(est(R["ladder"], c) - base),
              "(f) tail forms and grids": max(forms.values()) - min(forms.values()),
              "(g) constants": sum(abs(est(R["V"], moved(c, n, cu[n])) - value) for n in ("A2", "B2", "C2", "D2")),
              "(h) E_L2(He+)": el2_tail.rho(c["B2"]) * 1e-12}
    out = {"value": None if why else value, "u": None if why else sum(budget.values()), "est_V": value,
           "budget": budget, "forms": forms, "fit_L_on_M": {"coefficients E, p, q, s": coef, "residuals": resid},
           "est": {NEED[k]: est(r, c) for k, r in R.items()},
           "E0_of_V": {str(K): e0(R["V"], K, c) for K in sorted({k for g in GRIDS.values() for k in g})},
           "check_C5_joint": c5_rows, "check_C5_one_constant_free_fit_minus_exact": single,
           "label": "estimate; rule E2a of el2_rule.py (first milestone; see the rule's list of what its u does not cover)"}
    if why:
        out["why"] = why
    return out


def load_constants():
    c = el2_pl2.constants()
    a2 = json.loads((HERE / "el2_a2_global_23S.json").read_text())
    d2 = json.loads((HERE / "el2_d2_23S.json").read_text())
    cu = {"A2": a2["A2"]["u"], "B2": d2["B2"]["u"], "C2": d2["C2"]["u"], "D2": d2["D2"]["u"]}
    return c, cu


def survey(rows, c, out=None):
    """E0(K) and the four fits for every row present (a table for the notes; applies no rule)."""
    Ks = [50, 100, 200, 300, 500, 1000, 2000, 3000, 5000]
    L = ["E0(K) = (4/3 pi) [F_N(K) + rho T_H(K)] and its extrapolations (el2_rule.py), every stored row; estimates",
         "%-14s %5s" % ("row", "N_P") + "".join("%10g" % K for K in Ks) + "   L on M    Q on M    L on lo   L on hi   resid"]
    for name, r in rows.items():
        f = {k: fit(r, c, g, form)[0] for k, (g, form) in {"LM": ("M", "L"), "QM": ("M", "Q"), "Llo": ("lo", "L"),
                                                           "Lhi": ("hi", "L")}.items()}
        L.append("%-14s %5d" % (name, r["N_P"]) + "".join("%10.4f" % e0(r, K, c) for K in Ks)
                 + "  %9.4f %9.4f %9.4f %9.4f  %.0e" % (f["LM"], f["QM"], f["Llo"], f["Lhi"],
                                                       max(abs(v) for v in fit(r, c)[2])))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default=str(HERE / "el2_pl2_rows"))
    ap.add_argument("--out")
    ap.add_argument("--survey", action="store_true", help="only the table of E0(K) and fits of every row")
    args = ap.parse_args()
    rows = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.rows).glob("*.json"))}
    c, cu = load_constants()
    if args.survey:
        return survey(rows, c, args.out)
    res = apply_rule(rows, c, cu)
    out = {"state": "2^3S", "quantity": "E_L2 (alpha^7 m; YPP18 label eqL2)", "rule": res,
           "constants": c, "constants_u": cu, "rho": el2_tail.rho(c["B2"]), "E_L2_He+": float(el2_tail.el2_hydrogen()),
           "rows": {n: {k: r[k] for k in ("omega_s", "omega_p", "amax", "cmax", "order", "N_P", "trk", "closure")}
                    for n, r in rows.items()}}
    print(json.dumps({k: v for k, v in res.items() if k not in ("E0_of_V",)}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
