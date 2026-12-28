#!/usr/bin/env python3
"""W3b run 2 (2026-12-28; EXPLORATORY under D-007): RULE KD. The finite value of the DIRECT label piece of the
two-electron (K) term of E_L2 of helium 2^3S (W3b item 2, first piece; NOTES.md 37a, 37f, 39e), from matched
pairs of rows. Every number from this file is an **estimate**. Nothing here changes E_L2, E_L or a verdict of W3.
No published number exists for this piece, and no row of this rule existed when this text was pushed.

    python helium/w3/el2_kdirect.py build --name W10 --workers 2      # the row on the symmetric functions
    python helium/w3/el2_kdirect.py read --out helium/w3/el2_kdirect_23S.json --text helium/w3/el2_kdirect_23S.txt

WHAT IS COMPUTED. The K term of the current, D_K = D_K,1 + D_K,2 with D_K,1 = -(1/2) K d_2 (what electron 2's
motion adds to electron 1's current), gives P_K(k) = sum_ab <D_K,a psi|G(k)|d_b psi>. By label (NOTES.md 37f)
    "cross"  = D_K,1 with d_2 and D_K,2 with d_1  (RV5's cross part: emitted by one electron, absorbed by the other),
    "direct" = D_K,1 with d_1 and D_K,2 with d_2.
A row on antisymmetric functions cannot tell the two apart (37a). With the row on the exchange-symmetric functions
built from the SAME primitives (sym_p.signed_row, sigma = +1: the sources D_K^- = +(1/2) K d^-, d^- = d_1 - d_2),
    direct = (1/2) [row(-) + row(+)],        cross = (1/2) [row(-) - row(+)].
Both rows are plain convergent sums for the K term (no B/sqrt(k), no C ln k/k: 37c), so with E_L2's convention
(the cut at 1 hartree) and t_n = (3/s) alpha_K,n beta_n,
    L_sigma = sum_n t_n omega_n ln omega_n,   D_sigma,N = sum_n t_n omega_n,   A_sigma,N = -sum_n t_n,   M_sigma = L_sigma/D_sigma,N,
    E_K,direct = -(4/3 pi) (1/2) [L_- + L_+],        E_K,cross = -(4/3 pi) (1/2) [L_- - L_+].
The strengths are known from the state alone (el2_split.label_row, stored in el2_split_labels.json; D_direct is
N2's Q_10, 38e):  D_- -> D_cross + D_direct (= D_K2),  D_+ -> D_direct - D_cross,  A_- -> A_cross + A_direct,
A_+ -> A_direct - A_cross.

ESTIMATOR AND u, FIXED HERE BEFORE ANY ROW ON THE SYMMETRIC FUNCTIONS OF THESE BASES EXISTS.
What I know as I write this: the label strengths of 2^3S (D_direct = +0.026 566 8, D_cross = -6.207 178 0); the
mean logarithm M_- of the K part on the five stored rows of el2_split_rows/ (3.668 4 on W10) and run 29's
E_L2,K = 9.6227 (u 0.0159); run 1's two small trial pairs (N = 120 and 286, state Omega = 4 and 6), of which only
the sums without a logarithm were formed (NOTES.md 39d, 39e); the planning size -(4/3 pi) D_direct M_- = -0.041.
I know no logarithmic sum of any row on the symmetric functions: none has been formed.
  pairs (the row on the antisymmetric functions is the stored one of el2_split_rows/; its partner is built here on
  the same primitives, the same state and the same quadrature rule, by sym_p.signed_row with sigma = +1):
      W10 = S10/P6 on the family R   (the value's pair)
      W8  = S8/P6 on R               (the state's step)
      H8  = S8/P6 on R, half-step ladder (the ladder's density)
      V10 = S10/P7 on R              (Omega_P)
      P5  = S8/P5 on R               (Omega_P, the fallback: built only if V10's partner has not finished by
                                      23:45 UTC of this run; then term (b) is 2 |est(W8) - est(P5)| and the
                                      record says so. A choice by the clock, made before any row.)
  est(pair) = -(4/3 pi) (1/2) [(D_cross + D_direct) M_- + (D_direct - D_cross) M_+]
            = -(4/3 pi) [D_direct (M_- + M_+)/2 + D_cross (M_- - M_+)/2]
      (the ratio form: each row's own mean logarithm with the exact strengths of the pair's state at order 10)
  VALUE = est(W10).
  u, added linearly, every step whole and doubled, every step a difference of matched pairs:
      (a) the state:          2 |est(W10) - est(W8)|
      (b) Omega_P:            2 |est(V10) - est(W10)|   (or the fallback above)
      (c) the ladder's density: 2 |est(H8) - est(W8)|
      (d) the estimator:      |est(W10) - pure(W10)|,  pure = -(4/3 pi) (1/2) [L_- + L_+]
      (e) missing weight:     (4/3 pi) (1/2) [|D_- - D_-,N| + |D_+ - D_+,N|] ln(largest omega of the pair), on W10
                              (each row's missing strength charged at the top of the ladder, with no credit for
                              the cancellation between the two rows)
      (f) the quadrature order of the strengths: |est(W10; strengths at order 10) - est(W10; strengths at order 8)|
  guards (a failure of any: NO VALUE), on every pair used:
      el2_pl2's checks 1, 2, 3 at rule E2c's limits (1e-9, 1e-7, 1e-7) on both rows (the row on the symmetric
        functions has the exact b of its sign, so its checks mean the same; on run 1's small pair at order 6 the
        two rows' check 1 were 3.0e-8 and 3.1e-8);
      the pair is matched: the same N, ladder, powers, spectators, quadrature order, number of points, state;
      every omega of both rows positive (no pole: the lowest symmetric level, 2^1P-like, lies above 2^3S);
      each row's own A_N within 1e-3 and D_N within 2e-2 of its target, relative (37b's limits);
      each row's Thomas-Reiche-Kuhn sum within 1e-4 of 2;
      the direct piece's own sums from the pair: (1/2)(A_-,N + A_+,N) within 5 % of A_direct and
        (1/2)(D_-,N + D_+,N) within 10 % of D_direct;
      the label rows' norm within 1e-8.
  NOT MEASURED (as for the K part in 37c): the powers a and c of the steep sets, the 'x' channel, a third
  spectator, the two ends of the ladder.
  READINGS, declared now, printed with the value, with no u (they form no value):
      R1  the K term's cross piece, E_L2,K (run 29's 9.6227, u 0.0159) minus VALUE, and est_cross(W10) =
          -(4/3 pi) (1/2) [(D_cross + D_direct) M_- - (D_direct - D_cross) M_+] from the pair alone;
      R2  the mean logarithm of the direct piece, VALUE/(-(4/3 pi) D_direct), and M_- - M_+ on every pair;
      R3  the split of the direct and of the cross piece by the energy of the intermediate state (the partial sums
          over omega_n >= w of both rows, each scaled by its D/D_N, at w = 10, 50, 172, 1000, 10 000 Z^2 hartree),
          on every pair, with RV5's model times 10/11 beside the cross column (37e's table, now by label).
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))

Z = 2
C2 = 4 / (3 * math.pi)
MINUS_ROWS = HERE / "el2_split_rows"
PLUS_ROWS = HERE / "el2_kdirect_rows"
NAMES = {"W10": "S10_P6_low_r12", "W8": "S8_P6_low_r12", "H8": "S8_P6_low_r12_half", "V10": "S10_P7_low_r12",
         "P5": "S8_P5_low_r12"}
# ADDED AFTER RULES KD AND FK WERE APPLIED (W3b run 2): pairs that no rule uses, for readings only. Both rows of
# such a pair live in el2_kdirect_rows/ (the row on the antisymmetric functions is built by el2_split.py build
# with --out there, so that W3's folder el2_split_rows/ is not touched).
#   C8 = S8/P6 on R with the powers c <= 2 of r_12 on the steep sets (the rules' pairs have c <= 1): a direction
#        the rules list under NOT MEASURED, and the one the electron-electron coalescence makes the most likely
#        to matter (el2_p3cross.py's docstring). Its partner in the rules is W8.
EXTRA = {"C8": "S8_P6_low_r12_c2"}
CUTS_Z2 = (10, 50, 172, 1000, 10000)
LIMITS = {"check1": 1e-9, "check2": 1e-7, "check3": 1e-7, "A_row": 1e-3, "D_row": 2e-2, "trk": 1e-4,
          "A_direct": 5e-2, "D_direct": 1e-1, "norm": 1e-8}
MATCH_KEYS = ("omega_s", "omega_p", "ladder", "amax", "cmax", "spectators", "order", "points", "reach")


# ------------------------------------------------------------------------------------------------
# inputs

def minus_path(name):
    return PLUS_ROWS / f"{EXTRA[name]}.json" if name in EXTRA else MINUS_ROWS / f"{NAMES[name]}.json"


def load_minus(name):
    return json.loads(minus_path(name).read_text())


def plus_path(name):
    return PLUS_ROWS / f"{EXTRA[name] if name in EXTRA else NAMES[name]}_plus.json"


def load_plus(name):
    return json.loads(plus_path(name).read_text())


def label_strengths(omega_s, order=10):
    """The label strengths of the 2^3S state alone (el2_split.label_row's stored rows)."""
    for r in json.loads((HERE / "el2_split_labels.json").read_text())["rows"]:
        if r["omega"] == omega_s and r["order"] == order:
            return r
    raise KeyError((omega_s, order))


def plus_basis(minus):
    """The primitives of a stored row of el2_split.py, rebuilt from its own fields (el2_split.build's call)."""
    import el2_pl2
    basis = el2_pl2.family_basis(minus["omega_p"], minus["ladder"], minus["amax"], minus["cmax"],
                                 tuple(minus["spectators"]), False)
    if len(basis) != minus["N_P"]:
        raise RuntimeError(f"the rebuilt family has {len(basis)} functions, the stored row {minus['N_P']}")
    return basis


def build_plus_row(minus, workers=2, state=None):
    """The partner of a row of el2_split.py on the exchange-symmetric functions of the same primitives: the same
    state, the same quadrature rule, sym_p.signed_row with sigma = +1 (exact matrices, the exact b of its sign,
    el2_pl2's checks 1 to 3). `minus`: the stored row (only its parameters are read)."""
    import el2_helium as el2
    import el2_pl2
    import sym_p
    from states import solve_state
    t0 = time.time()
    st = state if state is not None else solve_state("2^3S", minus["omega_s"])
    basis = plus_basis(minus)
    rule = el2.steep_rule(minus["order"], el2_pl2.steep_radii(minus["ladder"], minus["reach"]))
    row = sym_p.signed_row(st, basis, rule, 1, workers=workers)
    # the parameters the basis and the rule were built from; omega_s, points, N and s stay the row's own
    row.update({k: minus[k] for k in MATCH_KEYS if k not in ("points", "omega_s")})
    row["N_P"] = row["N"]
    row["seconds"] = time.time() - t0
    row["label"] = ("W3b run 2, exploratory (estimates): the partner on exchange-symmetric functions of a row of "
                    "el2_split.py, for rule KD (el2_kdirect.py)")
    return row


# ------------------------------------------------------------------------------------------------
# the sums of a row and of a pair

def sums(row):
    """A_N, D_N, L = sum t omega ln omega and M = L/D_N of the K part of one row (either sign); t = 3 alpha_K beta/s."""
    om, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha_K", "beta"))
    t = 3 * ak * be / row["s"]
    positive = bool(np.all(om > 0))
    num = float(np.sum(t * om * np.log(om))) if positive else float("nan")
    den = float(np.sum(t * om))
    return {"A": -float(np.sum(t)), "D": den, "L": num, "M": num / den, "omega_min": float(om.min()),
            "omega_max": float(om.max()), "positive": positive}


def partial(row, w):
    """sum of t omega ln omega over the pseudostates with omega_n >= w (hartree)."""
    om, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha_K", "beta"))
    m = om >= w
    return float(np.sum(3 * ak[m] * be[m] * om[m] * np.log(om[m])) / row["s"])


def targets(lab):
    """What the sums of the two rows tend to, from the label strengths of the state alone."""
    return {"D_minus": lab["D_cross"] + lab["D_direct"], "D_plus": lab["D_direct"] - lab["D_cross"],
            "A_minus": lab["A_cross"] + lab["A_direct"], "A_plus": lab["A_direct"] - lab["A_cross"]}


def pair_estimate(minus, plus, lab):
    """est, pure and the sums of a matched pair (the docstring's formulas)."""
    sm, sp, tg = sums(minus), sums(plus), targets(lab)
    est = -(C2 / 2) * (tg["D_minus"] * sm["M"] + tg["D_plus"] * sp["M"])
    cross = -(C2 / 2) * (tg["D_minus"] * sm["M"] - tg["D_plus"] * sp["M"])
    pure = -(C2 / 2) * (sm["L"] + sp["L"])
    top = max(sm["omega_max"], sp["omega_max"])
    return {"est": est, "pure": pure, "est_cross": cross, "pure_cross": -(C2 / 2) * (sm["L"] - sp["L"]),
            "M_minus": sm["M"], "M_plus": sp["M"], "M_difference": sm["M"] - sp["M"],
            "D_minus_N": sm["D"], "D_plus_N": sp["D"], "A_minus_N": sm["A"], "A_plus_N": sp["A"],
            "D_direct_N": 0.5 * (sm["D"] + sp["D"]), "D_cross_N": 0.5 * (sm["D"] - sp["D"]),
            "A_direct_N": 0.5 * (sm["A"] + sp["A"]), "A_cross_N": 0.5 * (sm["A"] - sp["A"]),
            "missing_weight": (C2 / 2) * (abs(tg["D_minus"] - sm["D"]) + abs(tg["D_plus"] - sp["D"])) * math.log(top),
            "omega_max": top, "omega_min_minus": sm["omega_min"], "omega_min_plus": sp["omega_min"],
            "positive": sm["positive"] and sp["positive"]}


def above_pair(minus, plus, lab, w):
    """(direct, cross) from the pseudostates of both rows with omega_n >= w, each row scaled by its D/D_N."""
    sm, sp, tg = sums(minus), sums(plus), targets(lab)
    pm = partial(minus, w) * tg["D_minus"] / sm["D"]
    pp = partial(plus, w) * tg["D_plus"] / sp["D"]
    return -(C2 / 2) * (pm + pp), -(C2 / 2) * (pm - pp)


def minus_checks(minus):
    return {"check1": max(minus["check1_b_quadrature_error"].values()),
            "check2": max(abs(x) for x in minus["check2_J_quadrature_b_relative"]),
            "check3": max(abs(x) for x in minus["check3_J_spectrum_minus_solve_relative"])}


def matched(minus, plus):
    """The pair is built from the same primitives, state and quadrature rule (stored fields only)."""
    same = all(minus[k] == plus[k] for k in MATCH_KEYS)
    return bool(same and minus["N_P"] == plus["N_P"] and abs(minus["s"] / plus["s"] - 1) <= 1e-12)


def guards(minus, plus, lab):
    """Every guard of the docstring for one pair, as {name: (measured, limit, passes)}."""
    e, tg = pair_estimate(minus, plus, lab), targets(lab)
    cm = minus_checks(minus)
    g = {}
    for k in ("check1", "check2", "check3"):
        g[f"{k} (-)"] = (cm[k], LIMITS[k], cm[k] <= LIMITS[k])
        g[f"{k} (+)"] = (plus[k], LIMITS[k], plus[k] <= LIMITS[k])
    g["matched"] = (float(matched(minus, plus)), 1.0, matched(minus, plus))
    g["all omega positive"] = (min(e["omega_min_minus"], e["omega_min_plus"]), 0.0, e["positive"])
    for sg, key in (("-", "minus"), ("+", "plus")):
        ra = e[f"A_{key}_N"] / tg[f"A_{key}"] - 1
        rd = e[f"D_{key}_N"] / tg[f"D_{key}"] - 1
        g[f"A_N/A - 1 ({sg})"] = (ra, LIMITS["A_row"], abs(ra) <= LIMITS["A_row"])
        g[f"D_N/D - 1 ({sg})"] = (rd, LIMITS["D_row"], abs(rd) <= LIMITS["D_row"])
    for sg, row in (("-", minus), ("+", plus)):
        g[f"TRK - 2 ({sg})"] = (row["trk"] - 2, LIMITS["trk"], abs(row["trk"] - 2) <= LIMITS["trk"])
    ra = e["A_direct_N"] / lab["A_direct"] - 1
    rd = e["D_direct_N"] / lab["D_direct"] - 1
    g["A_direct of the pair, relative"] = (ra, LIMITS["A_direct"], abs(ra) <= LIMITS["A_direct"])
    g["D_direct of the pair, relative"] = (rd, LIMITS["D_direct"], abs(rd) <= LIMITS["D_direct"])
    g["norm of the label row"] = (lab["norm_rel"], LIMITS["norm"], abs(lab["norm_rel"]) <= LIMITS["norm"])
    return g


def apply_rule(pairs, labels10, labels8_w10):
    """Rule KD on {name: (minus, plus)} with the label strengths {name: order-10 row} and W10's at order 8.
    Returns {"value", "u", "terms", "which_b"} or {"no_value": reason}."""
    need = ("W10", "W8", "H8")
    if any(k not in pairs for k in need):
        return {"no_value": f"pairs missing: {[k for k in need if k not in pairs]}"}
    if "V10" in pairs:
        used, which_b = need + ("V10",), "2 |est(V10) - est(W10)|"
    elif "P5" in pairs:
        used, which_b = need + ("P5",), "2 |est(W8) - est(P5)| (the fallback: V10's partner was not built)"
    else:
        return {"no_value": "term (b) has no pair (neither V10 nor P5)"}
    failed = {k: [n for n, (_, _, ok) in guards(*pairs[k], labels10[k]).items() if not ok] for k in used}
    failed = {k: v for k, v in failed.items() if v}
    if failed:
        return {"no_value": f"guards failed: {failed}"}
    e = {k: pair_estimate(*pairs[k], labels10[k]) for k in used}
    b = 2 * abs(e["V10"]["est"] - e["W10"]["est"]) if "V10" in used else 2 * abs(e["W8"]["est"] - e["P5"]["est"])
    terms = {"(a) the state, 2 |est(W10) - est(W8)|": 2 * abs(e["W10"]["est"] - e["W8"]["est"]),
             f"(b) Omega_P, {which_b}": b,
             "(c) the ladder's density, 2 |est(H8) - est(W8)|": 2 * abs(e["H8"]["est"] - e["W8"]["est"]),
             "(d) the estimator, |est(W10) - pure(W10)|": abs(e["W10"]["est"] - e["W10"]["pure"]),
             "(e) missing weight on W10": e["W10"]["missing_weight"],
             "(f) the strengths' quadrature order, 10 against 8": abs(
                 e["W10"]["est"] - pair_estimate(*pairs["W10"], labels8_w10)["est"])}
    return {"value": e["W10"]["est"], "u": sum(terms.values()), "terms": terms, "which_b": which_b, "used": list(used)}


# ------------------------------------------------------------------------------------------------
# commands

def build(args):
    minus = load_minus(args.name)
    out = plus_path(args.name)
    if out.exists() and not args.force:
        raise SystemExit(f"{out} exists")
    row = build_plus_row(minus, workers=args.workers)
    row["name"] = args.name
    row["minus_file"] = str(minus_path(args.name).relative_to(HERE))
    row["utc"] = time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())
    PLUS_ROWS.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(row) + "\n")
    # printed at build: the checks and the sums WITHOUT a logarithm (the logarithmic sums are formed by `read`)
    lab = label_strengths(minus["omega_s"], 10)
    tg = targets(lab)
    print(f"{args.name}+: N = {row['N']}, {row['points']} points, {row['seconds']:.0f} s on {args.workers} workers; "
          f"lowest omega {row['omega_min']:.6f}, highest {row['omega_max']:.3e}", flush=True)
    print(f"   checks 1, 2, 3: {row['check1']:.1e}, {row['check2']:.1e}, {row['check3']:.1e};  TRK - 2 = {row['trk'] - 2:+.1e};  "
          f"A_N/A - 1 = {row['closure_K'] / tg['A_plus'] - 1:+.1e};  D_N/D - 1 = {row['D_K'] / tg['D_plus'] - 1:+.1e}", flush=True)


def read(args):
    pairs, labels10 = {}, {}
    for name in NAMES:
        if plus_path(name).exists():
            pairs[name] = (load_minus(name), load_plus(name))
            labels10[name] = label_strengths(pairs[name][0]["omega_s"], 10)
    L = ["W3b run 2, EXPLORATORY (D-007): rule KD, the DIRECT label piece of the K term of E_L2 of helium 2^3S, from matched",
         "pairs of rows (antisymmetric and exchange-symmetric functions on the same primitives). Estimates. Nothing here",
         "changes E_L2, E_L or a verdict of W3. Units: alpha^7 m.", ""]
    out = {"label": "W3b run 2, exploratory (D-007); estimates; rule KD of el2_kdirect.py's docstring", "pairs": {},
           "limits": LIMITS}
    L += ["pairs (M: the K part's mean logarithm on each row; the sums of the pair by label against the state alone):",
          "   pair   N      M_-         M_+         M_- - M_+    D_direct,N/D_direct - 1   A_direct,N/A_direct - 1   pure       est (ratio form)"]
    for name, (minus, plus) in pairs.items():
        lab = labels10[name]
        e, g = pair_estimate(minus, plus, lab), guards(minus, plus, lab)
        ok = all(v[2] for v in g.values())
        out["pairs"][name] = {**e, "N": minus["N_P"], "guards": {k: [float(v[0]), v[1], bool(v[2])] for k, v in g.items()},
                              "guards_pass": ok, "seconds_plus": plus.get("seconds"),
                              "split": {str(cz): above_pair(minus, plus, lab, cz * Z * Z) for cz in (0,) + CUTS_Z2}}
        L.append(f"   {name:4s} {minus['N_P']:5d}   {e['M_minus']:.6f}    {e['M_plus']:.6f}    {e['M_difference']:+.6f}    "
                 f"{e['D_direct_N'] / lab['D_direct'] - 1:+.3e}                {e['A_direct_N'] / lab['A_direct'] - 1:+.3e}                "
                 f"{e['pure']:+.6f}  {e['est']:+.6f}" + ("" if ok else "   GUARDS FAIL"))
    L += ["", "guards (measured, limit):"]
    for name in pairs:
        g = out["pairs"][name]["guards"]
        L.append(f"   {name}: " + "; ".join(f"{k} {v[0]:+.1e} ({v[1]:g}){'' if v[2] else ' FAILS'}" for k, v in g.items()))
    if "W10" in pairs:
        res = apply_rule(pairs, labels10, label_strengths(10, 8))
    else:
        res = {"no_value": "the pair W10 is missing"}
    out["rule"] = res
    if "value" in res:
        lab = labels10["W10"]
        e = out["pairs"]["W10"]
        L += ["", f"E_L2,K,direct(2^3S) = {res['value']:+.5f}, u = {res['u']:.5f}   (rule KD; exploratory estimate; all guards pass)"]
        L += [f"   {k:66s} {v:.5f}" for k, v in res["terms"].items()]
        k_all = json.loads((HERE / "el2_split_23S.json").read_text())["value"]
        L += ["", "readings (no u; they form no value):",
              f"   R1  the K term's cross piece: E_L2,K (run 29: {k_all['E_L2_K']:.4f}, u {k_all['u']:.4f}) minus the direct piece = "
              f"{k_all['E_L2_K'] - res['value']:.4f};  from the pair W10 alone, est_cross = {e['est_cross']:.4f}",
              f"   R2  the direct piece's mean logarithm, VALUE/(-(4/3 pi) D_direct) = {res['value'] / (-C2 * lab['D_direct']):+.4f} "
              f"(the K part's own on W10: {e['M_minus']:.4f}); M_- - M_+ = {e['M_difference']:+.6f} on W10"]
        out["readings"] = {"K_cross_from_run29": k_all["E_L2_K"] - res["value"], "est_cross_W10": e["est_cross"],
                           "mean_log_direct": res["value"] / (-C2 * lab["D_direct"])}
    else:
        L += ["", f"NO VALUE: {res['no_value']}"]
    model = json.loads((ROOT / "reviews/RV5/rv5_overlap.json").read_text())["2^3S"]["EL_cross_by_w"]
    L += ["", "   R3  the split by the energy of the intermediate state, by label (both rows' pseudostates with omega_n >= w, each row",
          "       scaled by its D/D_N; w in Z^2 hartree). direct | cross for each pair; last column RV5's model x 10/11:",
          "       w        " + "".join(f"{k:>22s}" for k in pairs) + "     model x 10/11"]
    for cz in (0,) + CUTS_Z2:
        mab = sum(b["EL_cross"] for b in model if b["lo"] >= cz) * 10 / 11
        known = cz == 0 or any(b["lo"] == cz for b in model)
        L.append(f"       {cz:6g}   " + "".join("   %+8.4f | %8.4f" % tuple(out["pairs"][k]["split"][str(cz)]) for k in pairs)
                 + (f"     {mab:8.4f}" if known else "            -"))
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--name", choices=sorted(NAMES) + sorted(EXTRA), required=True)
    b.add_argument("--workers", type=int, default=2)
    b.add_argument("--force", action="store_true")
    r = sub.add_parser("read")
    r.add_argument("--out")
    r.add_argument("--text")
    args = ap.parse_args()
    {"build": build, "read": read}[args.cmd](args)


if __name__ == "__main__":
    main()
