#!/usr/bin/env python3
"""W3b item 1 (run 5, 2026-12-29, exploratory; deviation D-007): RULE FK3 for the finite part of the label-cross
part of E_L3 of helium 2^3S, from matched rows (el3_pl3.py, el3_cross_rows.py, el3_m1_form.py).
Every number is an **estimate**. Nothing here changes a value or a verdict of W3. NOTES.md section 43.

    python helium/w3/el3_cross_rule.py apply --out helium/w3/el3_cross_23S.json

WHAT I HAD SEEN WHEN THIS RULE WAS WRITTEN (it is NOT blind to our own rows)
- The study of el3_cross_rows.py on the first matched triple (S10_P5_D5, its partner, S10_O10): kPt_cross at eight
  photon energies, its three readings (all as fixed beforehand), and the cumulative closure sums of the three
  channels by energy band (el3_cross_bands.txt). No integral over k of the label-cross response had been formed
  by anyone when this file was pushed; I worked out no number for the value. From the study's column
  y(k) = k [kPt_cross - A] I expect the value to be of the order of +1 (alpha^7 m): I knew N2's leading-order
  number 0.0292 Z^5 = 0.93 (P-045) and reviewer RV5's model number 0.967 (its 1/11).
- The rows S8_P5_D5_plus, S10_P5_pb5_plus, S10_D5_b5_plus and S10_D7_r5_b6_plus were being built while this was
  written; I had seen none of their numbers.
- No published number exists for this quantity, and none is read here.

THE QUANTITY (el3_m1_form.py, NOTES 42b)
    kPt_cross(k) = (1/2) [kPt_-(k) - kPt_+(k)] + kPt_M1(k)  ->  A_cross + D_cross/k + ...     (k -> oo),
    I = lim_K { int_0^K kPt_cross dk - A_cross K - D_cross ln K },      E_L3,cross = (2/(3 pi)) I.
No sqrt(K) term (42b: the three channels' B/sqrt(k) terms from where the electrons meet cancel) and no ln^2 K
term (N2's judgment, P-045: a ln k/k term was not supported at leading order in 1/Z; NOT derived for the atom).

CONSTANTS (the state alone)
- A by channel: el3_m1_labels.json, the row at the pair's Omega_S (cross E2, cross E1E3, cross M1).
- B by channel, from where the electrons meet (el3_tail_form.py's two densities for an S state, a parallel to b:
  -(6/10) c(s, s) = -(104 pi/75) a^2 b^2 and +(4/10) c(U, w) = +(184 pi/75) a^2 b^2; el3_m1_form.py):
      B_E2 = -(26/75) Q_6T(b^2),   B_E1E3 = +(46/75) Q_6T(b^2),   B_M1 = -(4/15) Q_6T(b^2)      (their sum is 0).
- D_cross = D_Z + D_free. D_Z = -(2/15) Z Q_3 + (4/5) Z Q_62 + (7/5) Z Q_18 (N2's P-043; el_cross_strengths.json).
  D_free = (1/5) Q_10 - (7/15) Q_6T + <p_1 T p_1>, T = delta/r^3 - 3 r r/r^5: the first term is the 1/r^4 part of
  (3/4)(T_2 + T_4) (n2_l3_cross_output.txt section 3: 4/(15 r^4) at its first check point; a test reads it), the
  other two are N2's reading of YPP18's T_5 to T_7 (P-045 (c); read by N2, not re-derived). **<p_1 T p_1> IS NOT
  EVALUATED for our state.** A bracket, a judgment: between 0 and its leading-order value in 1/Z, 32 x
  (Q_18,0 - 1/486) = -0.012 32 (P-045; the unscreened value overstates what happens near the other electron, as
  Q_6T shows: 0.028 against 32/162 = 0.198). Used: the midpoint, u = half the bracket.

THE ESTIMATOR
1. Completion of each channel where the electrons meet. A channel's rows resolve the pair's relative motion only
   up to some energy; above it the true weights fall like w omega^(-3/2), w = -B_ch/pi (41m's recipe). With
   delta_ch = A_ch(state) - A_ch(rows), the rows' closure taken over omega_n < 1e6 (the top of the ladder holds
   +-5e-5 of unmatched nuclear weight; el3_cross_bands.txt), the cut omega_ch = (2 w/delta_ch)^2 puts the missing
   closure into that tail, and
       kPt_cross(k) = rows(k) + sum_ch w_ch [2/sqrt(omega_ch) - (2/sqrt k) arctan(sqrt(k/omega_ch))].
   (Seen in the study: delta_ch has the sign of w_ch in all three channels, and omega_ch is 29, 25 and 300 for
   E2, E1E3 and M1 on the first triple. That is the first sign on rows of the cancellation of 42b.)
2. F(K) = int_0^K kPt_cross dk - A_cross K - D_cross ln K, in closed form for the rows and for the completion.
3. Form Q on the grid GK:  F(K) = I - p x - q x^2,  x = K^(-1/2),  GK = 100, 150, 200, 300, 500, 700, 1000;
   least squares with equal weights. est(triple) = I.     (The nuclei's part of the tail is not derived; the
   study has y(k) approaching D like 5/sqrt(k), so p is expected near 10.)

TRIPLES (P channel, D channel, M1 row; each P and D row with its partner of el3_cross_rows/)
    V  = (S10_P5_pb5, S10_D7_r5_b6, S10_O10)     W3's value rows of rule E3b: the value's triple
    W  = (S10_P5_pb5, S10_D5_b5,    S10_O10)     one step down in the D family
    T1 = (S10_P5_D5,  S10_P5_D5,    S10_O10)     the study's triple (no (4, 4) sets)
    T8 = (S8_P5_D5,   S8_P5_D5,     S10_O10)     the state one step down (the M1 row keeps Omega_S = 10: its
                                                  constants move by 3e-8 with the state, NOTES 42c)
    V with S10_O8 in place of S10_O10            the M1 channel one step down

VALUE: I = est(V);  E_L3,cross = (2/(3 pi)) I.

u, added linearly (PREREGISTRATION.md section 2; all in units of I, then times 2/(3 pi)):
  (a) the D family:           2 |est(V) - est(W)|
  (b) the (4, 4) sets:        |est(W) - est(T1)|        (both channels change at once; one step, not doubled)
  (c) the state:              2 |est(T1) - est(T8)|
  (d) the M1 channel:         2 |est(V) - est(V with S10_O8)|
  (e) forms and grids:        the spread (largest minus smallest) for V of form Q on GK, form L (x^2 ln K in
                              place of x^2) on GK, form Q on lo = 50 ... 500 and on hi = 200 ... 2000, and form QW
                              (form Q with a term m K/1000 for weight still missing) on GK
  (f) the completion:         half of |est(V) - est(V) without it| (without it: the rows alone, with the rows'
                              own closure in place of A_cross). The tail's form is derived to its first term only.
  (g) D_cross:                |est(V) with D moved by u(D) - est(V)|, u(D) = half the bracket of <p_1 T p_1> plus
                              the u of D_Z
  (h) the rows' closure cut:  |est(V) with the cut at 1e8 instead of 1e6 - est(V)|
A row that does not exist when the rule is applied makes the rule give NO value.

GUARDS (any failure: no value)
  G1  every new row: check 1 <= 1e-8, check 2 <= 1e-8, check 3 <= 1e-6, and its six closures within 1e-3 (G_3,
      F_3) and 2e-3 (A_3) of the state's (el3_cross_rows.LIMITS, as fixed before the first row).
  G2  every triple, every channel: delta_ch has the sign of w_ch, and omega_ch lies between 5 and 1e4.
  G3  triple V: every residual of form Q on GK is below 0.01 in absolute value.
  G4  triple V: form Q with D free (a term D ln K fitted) gives D within 0.15 of D_cross. (The study's y(k)
      is at -1.18 to -1.32 at k = 1000 to 3000 beside D_Z = -1.236; this guards against a gross error only.)

WHAT THIS RULE'S u DOES NOT COVER (known gaps)
  - <p_1 T p_1> beyond the bracket, and N2's reading of T_5 to T_7 (not re-derived);
  - a ln k/k term of the label-cross part, if there is one (not derived);
  - the terms of each channel's tail after B/sqrt(k) where the electrons meet, beyond (f);
  - bulk sets beyond those of the stored rows in the P and D families (their omega_ch is about 25 to 30);
  - two directions at once; the quadrature order (8 throughout); the double-precision spectrum beyond check 3.

THEN: item 5 of the task reads the value beside reviewer RV5's model number for this part (1/11 of its cross
part, with our own inputs: el_cross_strengths.json and el2_fk_item5.txt).

AFTER THE RULE WAS APPLIED (02:20 UTC; everything below was added then; the text above is as pushed in 2f46bda).
OUTCOME: NO VALUE. Guard G4 failed: on triple V the fit with D free gives -1.4065 where D_cross = -1.2502 (limit
0.15). The other guards pass. The unguarded numbers are stored as readings (el3_cross_23S.txt).
`diagnose` (readings; no value): y(k) by channel with the completion, and the fit with D free on three grids, for
V and T1. Seen with it at 02:22 UTC: on T1 the fitted D is steady (-1.215, -1.220, -1.207 on lo, GK, hi) and near
the operators' -1.250; on V it runs away with the grid (-1.30, -1.41, -1.59), which is what a constant of about
-7e-5 left in V's completed response would do (form QW's fitted m). The channel that differs is E1E3, whose rows
in V carry the (4, 4) set.
A CHECK WITH ITS READING FIXED BEFORE ITS ROWS (pushed while they were being built): the triple
    U = (S10_P6, S10_D6, S10_O10), W3's rule E3a rows one step above T1 in the bulk sets, with NO (4, 4) set.
If U's fitted D is within 0.05 of T1's on all three grids, the (4, 4)-set rows of the P family are what disturbs
V (their closure or their completion), and the next rule should not rest on them. If U's fitted D runs with the
grid by more than 0.1 between lo and hi, as V's does, the completion's form at higher resolution is the cause.
Anything in between: undecided.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_cross_rows as cr  # noqa: E402

PREF = 2 / (3 * math.pi)
GRIDS = {"GK": [100, 150, 200, 300, 500, 700, 1000], "lo": [50, 70, 100, 150, 200, 300, 500],
         "hi": [200, 300, 500, 700, 1000, 1500, 2000]}
TRIPLES = {"V": ("S10_P5_pb5", "S10_D7_r5_b6", "S10_O10"), "W": ("S10_P5_pb5", "S10_D5_b5", "S10_O10"),
           "T1": ("S10_P5_D5", "S10_P5_D5", "S10_O10"), "T8": ("S8_P5_D5", "S8_P5_D5", "S10_O10"),
           "V, M1 one step down": ("S10_P5_pb5", "S10_D7_r5_b6", "S10_O8")}
B_FACTORS = {"E2": -26 / 75, "E1E3": 46 / 75, "M1": -4 / 15}
TOP = 1e6
LIMITS = {"omega_ch": (5.0, 1e4), "residual": 0.01, "D_free_fit": 0.15}
PTP_LEADING = 32 * (1.672929e-03 - 1 / 486)        # 32 (Q_18,0 - 1/486): P-045 (c), n2_l3_cross_output.txt section 8


def constants(omega_s=10):
    """A and B by channel and D_cross with its u, from stored files of the state alone."""
    lab = {r["omega"]: r for r in json.loads((HERE / "el3_m1_labels.json").read_text())["rows"]}[omega_s]
    q6b = {r["omega"]: r["Q6T(b^2)"] for r in json.loads((HERE / "el3_tail_number.json").read_text())["rows"]}[omega_s]
    st = json.loads((HERE / "el_cross_strengths.json").read_text())["states"]["2^3S"]
    ops = json.loads((HERE / "el3_d3_23S.json").read_text())["inputs"]
    dz, udz = st["strengths"]["D_3_cross_Z"]["value"], st["strengths"]["D_3_cross_Z"]["u"]
    ptp, uptp = PTP_LEADING / 2, abs(PTP_LEADING) / 2
    dfree = ops["Q10"]["value"] / 5 - 7 * ops["Q6T"]["value"] / 15 + ptp
    A = {ch: lab["A3"][f"cross {ch}"] for ch in ("E2", "E1E3", "M1")}
    return {"A": A, "A_cross": sum(A.values()), "B": {ch: f * q6b for ch, f in B_FACTORS.items()},
            "D_Z": dz, "D_free": dfree, "D": dz + dfree, "u_D": udz + uptp,
            "D_free_terms": {"Q10/5": ops["Q10"]["value"] / 5, "-7 Q6T/15": -7 * ops["Q6T"]["value"] / 15,
                             "<p1 T p1> (bracket midpoint, NOT evaluated)": ptp}}


def load_triple(names):
    """The five rows of a triple and its three channels as lists of (omega, weight) with kPt = k sum w/(omega + k)."""
    p, d, m = names
    rows = {"whole P": json.loads((HERE / "el3_pl3_rows" / f"{p}.json").read_text()),
            "plus P": json.loads((HERE / "el3_cross_rows" / f"{p}_plus.json").read_text()),
            "whole D": json.loads((HERE / "el3_pl3_rows" / f"{d}.json").read_text()),
            "plus D": json.loads((HERE / "el3_cross_rows" / f"{d}_plus.json").read_text()),
            "m1": json.loads((HERE / "el3_m1_rows" / f"{m}.json").read_text())}
    if len({rows[k]["omega_s"] for k in ("whole P", "plus P", "whole D", "plus D")}) != 1:
        raise ValueError("the P and D rows of a triple must share the state")
    wp, pp = cr.channel_weights(rows["whole P"])["P"], cr.channel_weights(rows["plus P"])["P"]
    wd, pd = cr.channel_weights(rows["whole D"])["D"], cr.channel_weights(rows["plus D"])["D"]
    om1, mu = np.array(rows["m1"]["omegas"]), np.array(rows["m1"]["mu"])
    ch = {"E1E3": (np.concatenate([wp[0], pp[0]]), np.concatenate([wp[1] / 2, -pp[1] / 2])),
          "E2": (np.concatenate([wd[0], pd[0]]), np.concatenate([wd[1] / 2, -pd[1] / 2])),
          "M1": (om1, mu**2 / (2 * rows["m1"]["s"]))}
    return rows, ch


def completion(ch, c, top=TOP):
    """{channel: (w, omega_ch, delta, rows' closure)}: step 1 of the estimator."""
    out = {}
    for name, (om, w) in ch.items():
        a_rows = float(np.sum(w[om < top]))
        delta = c["A"][name] - a_rows
        wt = -c["B"][name] / math.pi
        out[name] = {"w": wt, "delta": delta, "A_rows": a_rows,
                     "omega_ch": (2 * wt / delta) ** 2 if delta * wt > 0 else float("nan")}
    return out


def comp_response(k, w, om0):
    k = np.asarray(k, float)
    return w * (2 / math.sqrt(om0) - (2 / np.sqrt(k)) * np.arctan(np.sqrt(k / om0)))


def comp_integral(K, w, om0):
    """int_0^K comp_response dk in closed form."""
    return w * (2 * K / math.sqrt(om0) - 4 * math.sqrt(K) * math.atan(math.sqrt(K / om0)) + 2 * math.sqrt(om0) * math.log1p(K / om0))


def response(ch, comp, ks):
    """kPt_cross at ks: the rows, and the rows with the completion."""
    ks = np.atleast_1d(np.asarray(ks, float))
    rows = sum(cr.kpt(om, w, ks) for om, w in ch.values())
    full = rows + sum(comp_response(ks, v["w"], v["omega_ch"]) for v in comp.values()) if comp else rows
    return rows, full


def big_f(ch, comp, K, A, D):
    """F(K) = int_0^K kPt_cross dk - A K - D ln K (closed forms)."""
    total = sum(float(np.sum(w * (K - om * np.log1p(K / om)))) for om, w in ch.values())
    if comp:
        total += sum(comp_integral(K, v["w"], v["omega_ch"]) for v in comp.values())
    return total - A * K - D * math.log(K)


def fit_form(Ks, F, form="Q"):
    """(I, coefficients, residuals): least squares of F(K) = I - p x - q x^2 (Q), - q x^2 ln K (L), with + m K/1000
    (QW), or with + D ln K fitted (QD)."""
    Ks, F = np.asarray(Ks, float), np.asarray(F, float)
    x = Ks ** -0.5
    cols = [np.ones_like(x), -x, -x**2 * np.log(Ks) if form == "L" else -x**2]
    if form == "QW":
        cols.append(Ks / 1000.0)
    if form == "QD":
        cols.append(np.log(Ks))
    M = np.stack(cols, axis=1)
    coef, *_ = np.linalg.lstsq(M, F, rcond=None)
    return float(coef[0]), [float(v) for v in coef], [float(v) for v in (M @ coef - F)]


def est(ch, c, grid="GK", form="Q", with_completion=True, top=TOP, D=None):
    D = c["D"] if D is None else D
    comp = completion(ch, c, top)
    if with_completion:
        return fit_form(GRIDS[grid], [big_f(ch, comp, K, c["A_cross"], D) for K in GRIDS[grid]], form)
    a_rows = sum(v["A_rows"] for v in comp.values())
    return fit_form(GRIDS[grid], [big_f(ch, None, K, a_rows, D) for K in GRIDS[grid]], form)


def apply_rule(triples=TRIPLES):
    why, loaded, missing = {}, {}, []
    for name, names in triples.items():
        try:
            loaded[name] = load_triple(names)
        except FileNotFoundError as e:
            missing.append(f"{name}: {pathlib.Path(e.filename).name}")
    if missing:
        return {"value": None, "why": {"missing rows": missing}}
    cs = {name: constants(rows["whole P"]["omega_s"]) for name, (rows, _) in loaded.items()}
    g1 = {}
    for name, (rows, _) in loaded.items():
        for part in ("plus P", "plus D"):
            g = cr.guards(rows[part])
            g1[f"{name}, {part}"] = g
    bad = [k for k, g in g1.items() if not g["met"]]
    if bad:
        why["G1"] = bad
    comps = {name: completion(ch, cs[name]) for name, (_, ch) in loaded.items()}
    lo, hi = LIMITS["omega_ch"]
    bad = [f"{n}, {chn}" for n, comp in comps.items() for chn, v in comp.items() if not (lo <= v["omega_ch"] <= hi)]
    if bad:
        why["G2"] = bad
    e = {name: est(ch, cs[name])[0] for name, (_, ch) in loaded.items()} if "G2" not in why else {}
    out = {"label": "estimate; rule FK3 of el3_cross_rule.py (see its list of what its u does not cover)",
           "constants": cs["V"], "completion": comps, "built_in_checks": g1}
    if "G2" in why:
        out.update({"value": None, "why": why})
        return out
    chV, cV = loaded["V"][1], cs["V"]
    value, coef, resid = est(chV, cV)
    if max(abs(r) for r in resid) >= LIMITS["residual"]:
        why["G3"] = resid
    dfit = est(chV, cV, form="QD", D=0.0)[1][3]
    if abs(dfit - cV["D"]) > LIMITS["D_free_fit"]:
        why["G4"] = dfit
    forms = {"Q on GK": value, "L on GK": est(chV, cV, form="L")[0], "Q on lo": est(chV, cV, grid="lo")[0],
             "Q on hi": est(chV, cV, grid="hi")[0], "QW on GK": est(chV, cV, form="QW")[0]}
    nocomp = est(chV, cV, with_completion=False)[0]
    budget = {"(a) the D family": 2 * abs(e["V"] - e["W"]), "(b) the (4, 4) sets": abs(e["W"] - e["T1"]),
              "(c) the state": 2 * abs(e["T1"] - e["T8"]), "(d) the M1 channel": 2 * abs(e["V"] - e["V, M1 one step down"]),
              "(e) forms and grids": max(forms.values()) - min(forms.values()),
              "(f) the completion": abs(value - nocomp) / 2,
              "(g) D_cross": abs(est(chV, cV, D=cV["D"] + cV["u_D"])[0] - value),
              "(h) the rows' closure cut": abs(est(chV, cV, top=1e8)[0] - value)}
    u = sum(budget.values())
    ks = cr.STUDY_K
    rows_k, full_k = response(chV, comps["V"], ks)
    out.update({"I": None if why else value, "u_I": None if why else u,
                "value": None if why else PREF * value, "u": None if why else PREF * u,
                "est_V": value, "sum_of_budget_I": u, "budget_I": budget, "budget": {k: PREF * v for k, v in budget.items()},
                "est": e, "forms": forms, "without_completion": nocomp,
                "fit_Q_on_GK": {"coefficients I, p, q": coef, "residuals": resid}, "D_fitted_form_QD": dfit,
                "F_of_V": {str(K): big_f(chV, comps["V"], K, cV["A_cross"], cV["D"]) for K in sorted({k for g in GRIDS.values() for k in g})},
                "y_of_V": {"k": ks, "rows": [float(k * (r - cV["A_cross"])) for k, r in zip(ks, rows_k)],
                           "completed": [float(k * (r - cV["A_cross"])) for k, r in zip(ks, full_k)]}})
    if why:
        out["why"] = why
    return out


def report(res):
    L = ["W3b item 1, RULE FK3: the finite part of the label-cross part of E_L3 of 2^3S (ESTIMATES; exploratory)", ""]
    if res.get("value") is None:
        L.append(f"  NO VALUE: {json.dumps(res.get('why'))[:600]}")
    c = res.get("constants")
    if c:
        L += [f"  A_cross = {c['A_cross']:.9f} (E2 {c['A']['E2']:.9f}, E1E3 {c['A']['E1E3']:.9f}, M1 {c['A']['M1']:.9f})",
              f"  B by channel: E2 {c['B']['E2']:+.7f}, E1E3 {c['B']['E1E3']:+.7f}, M1 {c['B']['M1']:+.7f} (sum {sum(c['B'].values()):+.1e})",
              f"  D_cross = D_Z + D_free = {c['D_Z']:.6f} + ({c['D_free']:+.6f}) = {c['D']:.6f}, u {c['u_D']:.4f}   "
              f"[{', '.join(f'{k}: {v:+.6f}' for k, v in c['D_free_terms'].items())}]", ""]
    if "completion" in res:
        L.append("  step 1, the completion by channel (delta = A(state) - A(rows below 1e6); omega_ch = (2 w/delta)^2):")
        L.append(f"    {'triple':>22s} {'channel':>6s} {'delta':>12s} {'w':>12s} {'omega_ch':>10s}")
        for name, comp in res["completion"].items():
            for chn, v in comp.items():
                L.append(f"    {name:>22s} {chn:>6s} {v['delta']:+12.6f} {v['w']:+12.6f} {v['omega_ch']:10.1f}")
        L.append("")
    if "est" in res and res["est"]:
        L.append("  est(triple) = I of form Q on GK:  " + ",  ".join(f"{k}: {v:.4f}" for k, v in res["est"].items()))
        L.append("  forms and grids for V:  " + ",  ".join(f"{k}: {v:.4f}" for k, v in res["forms"].items()))
        L.append(f"  without the completion (rows alone, their own closure): {res['without_completion']:.4f}")
        f = res["fit_Q_on_GK"]
        L.append(f"  fit of form Q on GK for V: I = {f['coefficients I, p, q'][0]:.4f}, p = {f['coefficients I, p, q'][1]:.3f}, "
                 f"q = {f['coefficients I, p, q'][2]:.2f}; residuals " + " ".join(f"{r:+.1e}" for r in f["residuals"]))
        L.append(f"  D fitted (form Q with D ln K free): {res['D_fitted_form_QD']:.4f}  beside D_cross = {c['D']:.4f}")
        y = res["y_of_V"]
        L.append("  y(k) = k [kPt_cross - A_cross] for V:  k: " + " ".join(f"{k:g}" for k in y["k"]))
        L.append("      rows alone:  " + " ".join(f"{v:+.4f}" for v in y["rows"]))
        L.append("      completed:   " + " ".join(f"{v:+.4f}" for v in y["completed"]))
        L += ["", "  u, in units of I:"]
        L += [f"    {k:<28s} {v:.4f}" for k, v in res["budget_I"].items()]
        L += [f"    {'sum':<28s} {res['sum_of_budget_I']:.4f}", ""]
        if res.get("value") is not None:
            L += [f"  I = {res['I']:.4f}, u {res['u_I']:.4f}",
                  f"  E_L3,cross(2^3S) = (2/(3 pi)) I = {res['value']:.4f}, u {res['u']:.4f}   (alpha^7 m; an estimate; exploratory)"]
    return "\n".join(L)


DIAG_TRIPLES = dict(TRIPLES, U=("S10_P6", "S10_D6", "S10_O10"))
DIAG_K = [10, 30, 100, 200, 300, 500, 700, 1000, 1500, 2000, 3000]


def diagnose(args):
    """Readings added after the rule was applied: y(k) by channel with the completion; the fit with D free (form QD)
    and form QW's linear term on three grids. No value."""
    ks = np.array(DIAG_K, float)
    L = ["W3b item 1, after rule FK3 gave no value: readings by triple (ESTIMATES; no value)", ""]
    store = {}
    for name in args.triples:
        try:
            rows, ch = load_triple(DIAG_TRIPLES[name])
        except FileNotFoundError as e:
            L.append(f"{name}: missing {pathlib.Path(e.filename).name}")
            continue
        c = constants(rows["whole P"]["omega_s"])
        comp = completion(ch, c)
        L += [f"{name} = {DIAG_TRIPLES[name]}:  omega_ch " + ", ".join(f"{k} {v['omega_ch']:.1f}" for k, v in comp.items()),
              "  y_ch(k) = k [kPt_ch - A_ch], completed; and less B_ch sqrt(k)", "       k " + " ".join(f"{k:9g}" for k in ks)]
        tot, store[name] = 0.0, {"omega_ch": {k: v["omega_ch"] for k, v in comp.items()}}
        for chn, (om, w) in ch.items():
            y = ks * (cr.kpt(om, w, ks) + comp_response(ks, comp[chn]["w"], comp[chn]["omega_ch"]) - c["A"][chn])
            tot = tot + y
            L.append(f"  {chn:>6s} " + " ".join(f"{v:9.4f}" for v in y))
            L.append(f"  {'':>6s} " + " ".join(f"{v:9.4f}" for v in y - c["B"][chn] * np.sqrt(ks)))
        L.append(f"  {'sum':>6s} " + " ".join(f"{v:9.4f}" for v in tot))
        store[name]["y"] = [float(v) for v in tot]
        # added at 02:28 UTC: where the rows' closure sits, as cumulative sums below an edge minus the state's share
        edges = [1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 1e7, 1e8, 1e10]
        L.append("  cumulative closure of the rows below an edge, minus the state's share, times 1e5:   edge " + " ".join(f"{e:7.0e}" for e in edges))
        store[name]["cumulative closure minus state (1e-5)"] = {}
        for chn in ("E1E3", "E2"):
            om, w = ch[chn]
            vals = [1e5 * (float(np.sum(w[om < e])) - c["A"][chn]) for e in edges]
            L.append(f"  {chn:>89s} " + " ".join(f"{v:7.2f}" for v in vals))
            store[name]["cumulative closure minus state (1e-5)"][chn] = vals
        for g in ("lo", "GK", "hi"):
            qd = fit_form(GRIDS[g], [big_f(ch, comp, K, c["A_cross"], 0.0) for K in GRIDS[g]], "QD")
            qw = est(ch, c, grid=g, form="QW")
            q = est(ch, c, grid=g)
            L.append(f"  grid {g:>2s}: form Q: I {q[0]:.4f} | D free: D {qd[1][3]:.4f} (I {qd[0]:.3f}) | form QW: I {qw[0]:.4f}, m {qw[1][3]:+.4f} per 1000")
            store[name][g] = {"Q": q[0], "D free": qd[1][3], "QW": qw[0], "m": qw[1][3]}
        L.append("")
    L.append(f"D_cross of the operators: {constants()['D']:.4f} (u {constants()['u_D']:.4f}; one term a bracket)")
    text = "\n".join(L)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(store, indent=1) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("apply")
    a.add_argument("--out")
    d = sub.add_parser("diagnose")
    d.add_argument("--triples", nargs="+", default=["V", "W", "T1", "T8"])
    d.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "diagnose":
        return diagnose(args)
    res = apply_rule()
    text = report(res)
    print(text)
    if args.out:
        out = {"state": "2^3S", "quantity": "E_L3, label-cross part (alpha^7 m); exploratory", "rule": res, "triples": TRIPLES,
               "grids": GRIDS}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1, default=float) + "\n")
        pathlib.Path(args.out).with_suffix(".txt").write_text(text + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
