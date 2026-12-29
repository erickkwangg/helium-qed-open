#!/usr/bin/env python3
"""W3b item 1 (run 5, 2026-12-29, exploratory; deviation D-007): RULE FK4 for the finite part of the label-cross
part of E_L3 of helium 2^3S. Rule FK3 (el3_cross_rule.py) gave no value and is not changed; this is a new rule.
Every number is an **estimate**. Nothing here changes a value or a verdict of W3. NOTES.md section 43.

    python helium/w3/el3_cross_rule_b.py apply --out helium/w3/el3_cross_23S_b.json

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (it is NOT blind to our own rows)
- Rule FK3's outcome (no value: its guard G4) and every reading after it: el3_cross_23S.txt, el3_cross_diagnose.txt
  and a table of FK3's three forms on the triples V, W, T1 and U for six places of the rows' closure cut
  (`cuts` below reproduces it). What they showed:
  (1) FK3's form Q has no term for a constant left in the completed response, and such a constant is linear in K.
      The P rows with the (4, 4) set (S10_P5_pb5 and its partner; triples V and W) have unmatched weight: their
      cumulative closure jumps by 2e-4 between edges where T1's and U's move by 2e-5. With the cut on one side of
      a jump form Q gives 4.35 and a fitted D of -1.41, on the other 4.69 and -1.04.
  (2) Form QW (form Q with a term m K/1000) does not follow the cut: on the grid GK, T1 gives 4.452 to 4.460 and
      U 4.453 to 4.459 over the six cuts; V and W give 4.42 to 4.51. By grid, T1 and U both give 4.43 (lo),
      4.456 (GK) and 4.47 (hi).
  So I know that this rule will give a value near 4.46, that is E_L3,cross near 0.946, if the new rows behave
  as T1's and U's do.
- The rows S10_P7_plus and S10_D7_plus (the value's triple X below) were being built, outside the repository,
  while this was written; I have seen none of their numbers.
- I know N2's leading-order number 0.0292 Z^5 = 0.93 (P-045) and reviewer RV5's model number 0.967 for this part.
  No published number exists for it.

THE ESTIMATOR: rule FK3's steps 1 and 2 unchanged (the completion by channel with the rows' closure cut at 1e6;
F(K) = int_0^K kPt_cross dk - A_cross K - D_cross ln K, same constants), then
    form QW on GK:  F(K) = I - p x - q x^2 + m K/1000,   x = K^(-1/2),   GK = 100, 150, 200, 300, 500, 700, 1000.
est(triple) = I.

TRIPLES (P channel, D channel, M1 row)
    X  = (S10_P7,    S10_D7,    S10_O10)    W3's rule E3a value rows, no (4, 4) set; partners NEW: the value's triple
    U  = (S10_P6,    S10_D6,    S10_O10)    one step down in both families (seen)
    T1 = (S10_P5_D5, S10_P5_D5, S10_O10)    two steps down (seen)
    T8 = (S8_P5_D5,  S8_P5_D5,  S10_O10)    T1 with the state one step down (seen)
    X with S10_O8 in place of S10_O10        the M1 channel one step down
    V, W (the rows with the (4, 4) set): reported, not used.

VALUE: I = est(X);  E_L3,cross = (2/(3 pi)) I.

u, added linearly (all in units of I, then times 2/(3 pi)):
  (a) the bulk sets of both families:  2 |est(X) - est(U)|
  (b) the state:                       2 |est(T1) - est(T8)|
  (c) the M1 channel:                  2 |est(X) - est(X with S10_O8)|
  (d) forms and grids:                 the spread for X of form QW on GK, on lo and on hi, and form LW (x^2 ln K in
                                       place of x^2, with the term m K) on GK
  (e) the completion:                  half of |est(X) - est(X) without it| (the rows alone with their own closure,
                                       form QW on GK)
  (f) D_cross:                         |est(X) with D moved by u'(D) - est(X)|, u'(D) = u(D) + half of
                                       |D fitted by G5's fit on X - D_cross| (est moves by about -8 per unit of D)
  (g) the rows' closure cut:           the spread of est(X) over the cuts 1e4, 3e5, 1e6, 1e7, 1e8
  (h) the form on a known case:        |form QW on GK - exact| of the synthetic case of tests/test_w3b_el3_cross_rule.py
                                       (0.0859 at p = -62.1), times |p of X|/62.1
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every new row: FK3's G1 (el3_cross_rows.LIMITS, fixed before the first row).
  G2  every triple used, every channel: FK3's G2 (delta_ch has the sign of w_ch; omega_ch between 5 and 1e4).
  G3  X: every residual of form QW on GK below 0.01 in absolute value.
  G4  X: |m| of form QW on GK at most 0.1 (a constant above 1e-4 left in the response: unmatched weight, as in
      the rows with the (4, 4) set). Seen: -0.004 (U), +0.014 (T1); V and W: -0.074.
  G5  the task's sum check. X: a fit with five free numbers, F(K) + D_cross ln K = I - p x - q x^2 + m K/1000 +
      D ln K, on the eleven points of the three grids (50 to 2000), gives D within 0.08 of D_cross. Seen: -1.222
      (T1), -1.221 (U), -1.204 (V), -1.205 (W) beside D_cross = -1.2502, the same for five places of the closure
      cut to 0.01. On the synthetic case with a known constant this fit is off by -0.13 at p = -56, which scales
      to +0.02 at the p of 11 seen here; so the rows have the operators' constant to about 0.03, and the limit
      is twice the largest difference seen, rounded down. (My first G5, a fit to F with form QW's m taken out,
      was circular: it returns D_cross by construction. Found on the seen triples before this was pushed.)

WHAT THIS RULE'S u DOES NOT COVER: FK3's list (the unevaluated <p_1 T p_1> beyond its bracket and N2's reading of
T_5 to T_7; a ln k/k term of the label-cross part; the tails' terms after B/sqrt(k) beyond (e); two directions at
once; the quadrature order; the spectrum beyond check 3), and: the families with the (4, 4) set, whose unmatched
weight is not understood; the P and D families beyond Omega = 7.

THEN item 5 reads the value beside reviewer RV5's model number for this part.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_cross_rows as cr  # noqa: E402
import el3_cross_rule as fk3  # noqa: E402

PREF = fk3.PREF
GRIDS = fk3.GRIDS
TRIPLES = {"X": ("S10_P7", "S10_D7", "S10_O10"), "U": ("S10_P6", "S10_D6", "S10_O10"),
           "T1": ("S10_P5_D5", "S10_P5_D5", "S10_O10"), "T8": ("S8_P5_D5", "S8_P5_D5", "S10_O10"),
           "X, M1 one step down": ("S10_P7", "S10_D7", "S10_O8")}
REPORTED = {"V": ("S10_P5_pb5", "S10_D7_r5_b6", "S10_O10"), "W": ("S10_P5_pb5", "S10_D5_b5", "S10_O10")}
CUTS = [1e4, 3e5, 1e6, 1e7, 1e8]
LIMITS = {"residual": 0.01, "m": 0.1, "D": 0.08}
SYNTHETIC = {"QW on GK minus exact": 0.0859, "p": 62.1}        # a test recomputes both numbers


def fit(ch, c, grid="GK", form="QW", with_completion=True, top=fk3.TOP, D=None):
    """fk3.fit_form with the linear term; form LW: x^2 ln K in place of x^2."""
    D = c["D"] if D is None else D
    comp = fk3.completion(ch, c, top)
    Ks = np.array(GRIDS[grid], float)
    if with_completion:
        F = np.array([fk3.big_f(ch, comp, K, c["A_cross"], D) for K in Ks])
    else:
        a_rows = sum(v["A_rows"] for v in comp.values())
        F = np.array([fk3.big_f(ch, None, K, a_rows, D) for K in Ks])
    x = Ks ** -0.5
    M = np.stack([np.ones_like(x), -x, -x**2 * np.log(Ks) if form == "LW" else -x**2, Ks / 1000.0], axis=1)
    coef, *_ = np.linalg.lstsq(M, F, rcond=None)
    return float(coef[0]), [float(v) for v in coef], [float(v) for v in (M @ coef - F)]


ALL_K = sorted({k for g in GRIDS.values() for k in g})


def d_check(ch, c):
    """G5: D of the fit with five free numbers (I, p, q, m, D) on the eleven points of the three grids; F with D = 0."""
    comp = fk3.completion(ch, c)
    Ks = np.array(ALL_K, float)
    x = Ks ** -0.5
    F0 = np.array([fk3.big_f(ch, comp, K, c["A_cross"], 0.0) for K in Ks])
    M = np.stack([np.ones_like(x), -x, -x**2, Ks / 1000.0, np.log(Ks)], axis=1)
    coef, *_ = np.linalg.lstsq(M, F0, rcond=None)
    return float(coef[4])


def apply_rule():
    why, loaded, missing = {}, {}, []
    for name, names in TRIPLES.items():
        try:
            loaded[name] = fk3.load_triple(names)
        except FileNotFoundError as e:
            missing.append(f"{name}: {pathlib.Path(e.filename).name}")
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    cs = {name: fk3.constants(rows["whole P"]["omega_s"]) for name, (rows, _) in loaded.items()}
    g1 = {f"{name}, {part}": cr.guards(rows[part]) for name, (rows, _) in loaded.items() for part in ("plus P", "plus D")}
    bad = [k for k, g in g1.items() if not g["met"]]
    if bad:
        why["G1"] = bad
    comps = {name: fk3.completion(ch, cs[name]) for name, (_, ch) in loaded.items()}
    lo, hi = fk3.LIMITS["omega_ch"]
    bad = [f"{n}, {chn}" for n, comp in comps.items() for chn, v in comp.items() if not (lo <= v["omega_ch"] <= hi)]
    out = {"label": "estimate; rule FK4 of el3_cross_rule_b.py (see its list of what its u does not cover)",
           "constants": cs["X"], "completion": comps, "built_in_checks": g1}
    if bad:
        why["G2"] = bad
        out.update({"value": None, "why": why})
        return out
    e = {name: fit(ch, cs[name])[0] for name, (_, ch) in loaded.items()}
    chX, cX = loaded["X"][1], cs["X"]
    value, coef, resid = fit(chX, cX)
    if max(abs(r) for r in resid) >= LIMITS["residual"]:
        why["G3"] = resid
    if abs(coef[3]) > LIMITS["m"]:
        why["G4"] = coef[3]
    dfit = d_check(chX, cX)
    if abs(dfit - cX["D"]) > LIMITS["D"]:
        why["G5"] = dfit
    forms = {"QW on GK": value, "QW on lo": fit(chX, cX, "lo")[0], "QW on hi": fit(chX, cX, "hi")[0], "LW on GK": fit(chX, cX, form="LW")[0]}
    cuts = {f"{t:.0e}": fit(chX, cX, top=t)[0] for t in CUTS}
    nocomp = fit(chX, cX, with_completion=False)[0]
    budget = {"(a) the bulk sets of both families": 2 * abs(e["X"] - e["U"]), "(b) the state": 2 * abs(e["T1"] - e["T8"]),
              "(c) the M1 channel": 2 * abs(e["X"] - e["X, M1 one step down"]),
              "(d) forms and grids": max(forms.values()) - min(forms.values()),
              "(e) the completion": abs(value - nocomp) / 2,
              "(f) D_cross": abs(fit(chX, cX, D=cX["D"] + cX["u_D"] + abs(dfit - cX["D"]) / 2)[0] - value),
              "(g) the rows' closure cut": max(cuts.values()) - min(cuts.values()),
              "(h) the form on a known case": SYNTHETIC["QW on GK minus exact"] * abs(coef[1]) / SYNTHETIC["p"]}
    u = sum(budget.values())
    seen = {}
    for name, names in {**{k: TRIPLES[k] for k in ("U", "T1")}, **REPORTED}.items():
        _, ch = fk3.load_triple(names)
        f = fit(ch, cs["X"])
        seen[name] = {"est": f[0], "m": f[1][3], "D check": d_check(ch, cs["X"]), "max residual": max(abs(r) for r in f[2])}
    out.update({"I": None if why else value, "u_I": None if why else u, "value": None if why else PREF * value,
                "u": None if why else PREF * u, "est_X": value, "sum_of_budget_I": u, "budget_I": budget,
                "budget": {k: PREF * v for k, v in budget.items()}, "est": e, "forms": forms, "cuts": cuts,
                "without_completion": nocomp, "fit_QW_on_GK": {"coefficients I, p, q, m": coef, "residuals": resid},
                "D_check": dfit, "seen_and_reported_triples": seen})
    if why:
        out["why"] = why
    return out


def report(res):
    L = ["W3b item 1, RULE FK4: the finite part of the label-cross part of E_L3 of 2^3S (ESTIMATES; exploratory)", ""]
    if res.get("value") is None:
        L.append(f"  NO VALUE: {json.dumps(res.get('why'))[:600]}")
    c = res.get("constants")
    if c:
        L.append(f"  A_cross = {c['A_cross']:.9f};  D_cross = {c['D']:.6f} (u {c['u_D']:.4f});  B by channel: "
                 + ", ".join(f"{k} {v:+.7f}" for k, v in c["B"].items()))
    if "completion" in res:
        L.append("  omega_ch by triple: " + ";  ".join(f"{n}: " + ", ".join(f"{k} {v['omega_ch']:.1f}" for k, v in comp.items())
                                                       for n, comp in res["completion"].items()))
    if "est" in res:
        f = res["fit_QW_on_GK"]
        L += ["", "  est(triple) = I of form QW on GK:  " + ",  ".join(f"{k}: {v:.4f}" for k, v in res["est"].items()),
              "  forms and grids for X:  " + ",  ".join(f"{k}: {v:.4f}" for k, v in res["forms"].items()),
              "  the rows' closure cut for X:  " + ",  ".join(f"{k}: {v:.4f}" for k, v in res["cuts"].items()),
              f"  without the completion: {res['without_completion']:.4f}",
              f"  fit for X: I = {f['coefficients I, p, q, m'][0]:.4f}, p = {f['coefficients I, p, q, m'][1]:.3f}, q = {f['coefficients I, p, q, m'][2]:.2f}, "
              f"m = {f['coefficients I, p, q, m'][3]:+.4f} per 1000; residuals " + " ".join(f"{r:+.1e}" for r in f["residuals"]),
              f"  the sum check (G5): D fitted {res['D_check']:.4f} beside D_cross = {c['D']:.4f}",
              "  seen and reported triples (same form): " + ";  ".join(
                  f"{k}: est {v['est']:.4f}, m {v['m']:+.4f}, D check {v['D check']:.4f}" for k, v in res["seen_and_reported_triples"].items()),
              "", "  u, in units of I:"]
        L += [f"    {k:<36s} {v:.4f}" for k, v in res["budget_I"].items()]
        L += [f"    {'sum':<36s} {res['sum_of_budget_I']:.4f}", ""]
        if res.get("value") is not None:
            L += [f"  I = {res['I']:.4f}, u {res['u_I']:.4f}",
                  f"  E_L3,cross(2^3S) = (2/(3 pi)) I = {res['value']:.4f}, u {res['u']:.4f}   (alpha^7 m; an estimate; exploratory)"]
    return "\n".join(L)


def cuts_table():
    """The table seen before this rule was written: FK3's form Q, the fit with D free and form QW by closure cut."""
    c = fk3.constants(10)
    L = ["Rule FK3's forms on the seen triples by the place of the rows' closure cut (ESTIMATES; readings; no value)", ""]
    for name, names in {**REPORTED, "T1": TRIPLES["T1"], "U": TRIPLES["U"]}.items():
        _, ch = fk3.load_triple(names)
        for top in (1e4, 3e5, 1e6, 1e7, 1e8, 1e12):
            comp = fk3.completion(ch, c, top)
            cells = []
            for g in ("lo", "GK", "hi"):
                qd = fk3.fit_form(GRIDS[g], [fk3.big_f(ch, comp, K, c["A_cross"], 0.0) for K in GRIDS[g]], "QD")
                cells.append(f"{g}: Q {fk3.est(ch, c, grid=g, top=top)[0]:.4f}, D free {qd[1][3]:.4f}, QW {fit(ch, c, g, top=top)[0]:.4f}")
            L.append(f"  {name:>3s}  cut {top:7.0e}  omega_ch E1E3 {comp['E1E3']['omega_ch']:6.1f}, E2 {comp['E2']['omega_ch']:6.1f} | " + " | ".join(cells))
        L.append("")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("apply")
    a.add_argument("--out")
    t = sub.add_parser("cuts")
    t.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "cuts":
        text = cuts_table()
        print(text)
        if args.out:
            pathlib.Path(args.out).write_text(text + "\n")
        return 0
    res = apply_rule()
    text = report(res)
    print(text)
    if args.out:
        out = {"state": "2^3S", "quantity": "E_L3, label-cross part (alpha^7 m); exploratory", "rule": res, "triples": TRIPLES,
               "reported": REPORTED, "grids": GRIDS}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1, default=float) + "\n")
        pathlib.Path(args.out).with_suffix(".txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
