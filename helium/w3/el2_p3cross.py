#!/usr/bin/env python3
"""W3b run 2 (2026-12-28; EXPLORATORY under D-007): the label-CROSS piece of the one-electron current of E_L2 of
helium 2^3S (W3b item 2, second piece; NOTES.md 37f, 39e) on the matched pairs of rule KD. Every number from
this file is an **estimate**. Nothing here changes E_L2, E_L or a verdict of W3.

    python helium/w3/el2_p3cross.py study --text helium/w3/el2_p3cross_study.txt --out helium/w3/el2_p3cross_study.json
    python helium/w3/el2_p3cross.py read --text helium/w3/el2_fk_23S.txt --out helium/w3/el2_fk_23S.json

WHAT THIS IS. The one-electron current is D_p3 = D_p3,1 + D_p3,2, D_p3,a = (1/2) d_a lap_a. Its label-cross
response, <D_p3,1 psi|G|d_2 psi> + (1 <-> 2), is half the difference of the two rows of a matched pair,
    c(k) = (1/2) [k P_p3,-(k) - k P_p3,+(k)],      k P_p3,sigma(k) = -(3/s) k sum_n (alpha_n - alpha_K,n) beta_n/(omega_n + k),
and from the state alone c(k) -> A_c + D_c/k + ... with A_c = P3_A_cross and D_c = P3_D_cross of
el2_split.label_row (37f: D_c has no sum check). Run 1 found that the PLAIN SUMS of this piece are useless
(39e): each row's sum of alpha beta omega diverges with the ladder, and half the difference of two diverging
sums is not D_c. At a FIXED k far below the top of the ladder that problem does not arise: a pseudostate far
above k adds its closure weight and nothing else.

`study` (the step NOTES.md 39h planned before any estimator): c(k) on every pair that exists, at fixed k, with
    k [c(k) - A_c]            (it must tend to D_c if the rows resolve the cross piece at that k),
    the same with the pair's own closure A_c,N in place of A_c (the row's own closure error times k drops out),
    the steps between pairs at each k (the state, Omega_P, the ladder's density): what the rows do NOT resolve,
and, as a control, the same reading of the K term's DIRECT piece, whose sums converge and whose strength
D_direct = Q_10 is known by two routes. NO integral over k and no logarithmic sum of this piece is formed by
`study`: it only says up to which k a difference of two rows can be read, and so what an estimator may use.

RULE FK (fixed k), WRITTEN AFTER THE STUDY AND AFTER RULE KD WAS APPLIED, PUSHED BEFORE ANY INTEGRAL OVER k OF
EITHER PIECE WAS FORMED. It is NOT blind to the rows: they are rule KD's (el2_kdirect_rows/, el2_split_rows/),
and I had read `study`'s printout (el2_p3cross_study.txt: c(k) of both pieces at twelve k on four pairs).
What the study showed, and what the rule is built on:
  - both pieces are resolved by the pairs only at low k. k [c - A] of the four pairs agrees to 0.05 % of D at
    k = 10, to 0.3-0.5 % at k = 30 and to 1-2 % at k = 100; above that the pairs part. For the K term's direct
    piece the rows deliver no more strength between k = 300 and 10^5 (k [c - A_N] stays at 0.0230 to 0.0235,
    where D_direct = 0.0266) and then put a different amount on every pair at the top of the ladder (the
    pair's own sum is +5 %, -1 %, -10 % of D_direct on W10, V10, H8). That is what rule KD's large u measured:
    its plain sums weigh that top weight with ln(10^9).
  - the rows' c(k) tends to the pair's own closure A_N, which differs from the state's A by 1.2e-5 to 2.3e-5.
  - below k = 30, sqrt(k) (k [c - A] - D) changes slowly (K direct: -0.040, -0.043 at k = 10, 30; one-electron
    cross: -0.0166, -0.0180), as a term E/k^(3/2) in c(k) would make it.
  pieces:  "K_direct" = (1/2) [k P_K,- + k P_K,+]   (A = A_direct, D = D_direct = Q_10; rule KD's piece again),
           "p3_cross" = (1/2) [k P_p3,- - k P_p3,+] (A = P3_A_cross, D = P3_D_cross; W3b item 2's second piece),
  with A and D of the state alone at order 10 (el2_split_labels.json). Neither piece has a B/sqrt(k) or a
  C ln k/k term (their strengths are finite), so in E_L2's convention E = (4/3 pi) lim_K [int_0^K c dk - A K - D ln K].
  For one pair and a cut K, with the integral exact for the rows' pseudostates,
      F(K) = int_0^K c(k) dk - A K - D ln K,          S(K) = K [c(K) - A],
      est(pair, K) = (4/3 pi) [F(K) + 2 (S(K) - D)]
  (the last term is the remainder int_K^inf (S(k) - D) dk/k for S - D = E/sqrt(k): the rows are used up to K only).
  VALUE = est(W10, K = 30).
  u, added linearly, steps whole and doubled:
      (a) the state:            2 |est(W10) - est(W8)|  at K = 30
      (b) Omega_P:              2 |est(V10) - est(W10)| at K = 30
      (c) the ladder's density: 2 |est(H8) - est(W8)|   at K = 30
      (d) the cut:              the larger of |est(W10, 10) - est(W10, 30)| and |est(W10, 100) - est(W10, 30)|
      (e) the tail's form:      half the remainder term, (4/3 pi) |S(30) - D| on W10
      (f) the closure offset:   (4/3 pi) 3 K |A_N - A| on W10 (the rows' c(k) charged with its whole large-k
                                offset over all of [0, K], in F and in the remainder term)
      (g) the quadrature order of A and D: |est(W10; order 10) - est(W10; order 8)|
  guards (a failure: NO VALUE): every guard of rule KD on the four pairs (el2_kdirect.guards).
  NOT MEASURED: as rule KD; and no pair has functions made for the electron-electron coalescence, although
  both pieces' strengths come from the r_12 term of grad V only (37f), so that is where I expect their
  large-k weight to come from (a judgment, not shown).
  READINGS, declared now, with no u of their own: each piece's mean logarithm est/(-(4/3 pi) D); F, S and est
  at K = 10, 30, 100 on every pair; rule KD's value for the K term's direct piece beside this rule's; and the
  finite part of the label-cross part of P_L2, E_L2,K (run 29) - K_direct + p3_cross, with the three u added.
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3",):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el2_kdirect as kd  # noqa: E402

KS = [0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
STEPS = (("the state", "W10", "W8"), ("Omega_P", "V10", "W10"), ("the ladder's density", "H8", "W8"),
         ("Omega_P at S8", "W8", "P5"))


def kp_part(row, ks, part):
    """k P(k) of one part of the source on one row: part 'p3' (the one-electron current) or 'K'."""
    om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    ks = np.atleast_1d(np.asarray(ks, float))
    return -3 * ks * np.sum(src * be / (om + ks[:, None]), axis=1) / row["s"]


def closure_part(row, part):
    om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    return -3 * float(np.sum(src * be)) / row["s"]


def cross_of_pair(minus, plus, ks, part="p3"):
    """c(k) = (1/2) [k P_-(k) - k P_+(k)] and the pair's own closure of it."""
    return (0.5 * (kp_part(minus, ks, part) - kp_part(plus, ks, part)),
            0.5 * (closure_part(minus, part) - closure_part(plus, part)))


def direct_of_pair(minus, plus, ks, part="K"):
    """(1/2) [k P_-(k) + k P_+(k)] and the pair's own closure of it."""
    return (0.5 * (kp_part(minus, ks, part) + kp_part(plus, ks, part)),
            0.5 * (closure_part(minus, part) + closure_part(plus, part)))


def study(args):
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    ks = np.array(KS)
    L = ["W3b run 2, EXPLORATORY: a study at fixed k of the label-cross piece of the one-electron current of E_L2 of 2^3S on",
         "the matched pairs of rule KD (el2_p3cross.py study). No integral over k and no logarithmic sum is formed.", ""]
    out = {}
    for title, fn, part, akey, dkey in (
            ("CONTROL: the K term's DIRECT piece, (1/2)[kP_K,- + kP_K,+]", direct_of_pair, "K", "A_direct", "D_direct"),
            ("the one-electron current's CROSS piece, c(k) = (1/2)[kP_p3,- - kP_p3,+]", cross_of_pair, "p3",
             "P3_A_cross", "P3_D_cross")):
        L += [title, "   k          " + "".join("%13g" % k for k in KS)]
        vals = {}
        for name, (minus, plus) in pairs.items():
            lab = kd.label_strengths(minus["omega_s"], 10)
            c, a_n = fn(minus, plus, ks, part)
            vals[name] = (c, a_n, lab[akey], lab[dkey])
            L += [f"   {name}: A (state alone) = {lab[akey]:+.9f}, the pair's own closure = {a_n:+.9f} (difference {a_n - lab[akey]:+.2e}); "
                  f"D (state alone) = {lab[dkey]:+.9f}",
                  "     k [c - A]    " + "".join("%+13.6f" % v for v in ks * (c - lab[akey])),
                  "     k [c - A_N]  " + "".join("%+13.6f" % v for v in ks * (c - a_n)),
                  "     sqrt(k) (k [c - A_N] - D)" + "".join("%+11.4f" % v for v in np.sqrt(ks) * (ks * (c - a_n) - lab[dkey]))]
        L += ["   steps between pairs, k times the difference of (c - A_N) (what the rows do not resolve; to be read against D):"]
        for what, hi, lo in STEPS:
            if hi in vals and lo in vals:
                d = ks * ((vals[hi][0] - vals[hi][1]) - (vals[lo][0] - vals[lo][1]))
                L.append(f"     {what:22s} {hi:>3s} - {lo:<3s}" + "".join("%+13.6f" % v for v in d))
        L.append("")
        out[part] = {n: {"c": [float(x) for x in v[0]], "closure": v[1], "A": v[2], "D": v[3]} for n, v in vals.items()}
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"k": KS, "study": out}, indent=1) + "\n")


C2 = kd.C2
PIECES = {"K_direct": ("K", 1.0, "A_direct", "D_direct"), "p3_cross": ("p3", -1.0, "P3_A_cross", "P3_D_cross")}
K_VALUE, K_STEPS = 30.0, (10.0, 100.0)
FK_PAIRS = ("W10", "W8", "H8", "V10")


def integral_part(row, K, part):
    """int_0^K k P(k) dk of one part of the source on one row: -(3/s) sum src beta [K - omega ln(1 + K/omega)]."""
    om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    return -3 * float(np.sum(src * be * (K - om * np.log1p(K / om)))) / row["s"]


def piece_estimate(minus, plus, lab, which, K):
    """Rule FK's est of one piece on one pair at the cut K, with its parts."""
    part, sign, akey, dkey = PIECES[which]
    A, D = lab[akey], lab[dkey]
    c = 0.5 * (kp_part(minus, [K], part)[0] + sign * kp_part(plus, [K], part)[0])
    integral = 0.5 * (integral_part(minus, K, part) + sign * integral_part(plus, K, part))
    a_n = 0.5 * (closure_part(minus, part) + sign * closure_part(plus, part))
    F = integral - A * K - D * math.log(K)
    S = K * (c - A)
    return {"K": K, "F": F, "S": float(S), "remainder": float(2 * (S - D)), "est": float(C2 * (F + 2 * (S - D))),
            "closure_offset": a_n - A, "A": A, "D": D}


def apply_fk(pairs, labels10, labels8_w10, which):
    """Rule FK for one piece on {name: (minus, plus)}. Returns {"value", "u", "terms"} or {"no_value": reason}."""
    missing = [k for k in FK_PAIRS if k not in pairs]
    if missing:
        return {"no_value": f"pairs missing: {missing}"}
    failed = {k: [n for n, (_, _, ok) in kd.guards(*pairs[k], labels10[k]).items() if not ok] for k in FK_PAIRS}
    failed = {k: v for k, v in failed.items() if v}
    if failed:
        return {"no_value": f"guards failed: {failed}"}
    e = {k: piece_estimate(*pairs[k], labels10[k], which, K_VALUE) for k in FK_PAIRS}
    w10 = e["W10"]
    cuts = [piece_estimate(*pairs["W10"], labels10["W10"], which, K)["est"] for K in K_STEPS]
    terms = {"(a) the state, 2 |est(W10) - est(W8)|": 2 * abs(w10["est"] - e["W8"]["est"]),
             "(b) Omega_P, 2 |est(V10) - est(W10)|": 2 * abs(e["V10"]["est"] - w10["est"]),
             "(c) the ladder's density, 2 |est(H8) - est(W8)|": 2 * abs(e["H8"]["est"] - e["W8"]["est"]),
             "(d) the cut, K = 10 and 100 against 30": max(abs(x - w10["est"]) for x in cuts),
             "(e) the tail's form, half the remainder term": C2 * abs(w10["S"] - w10["D"]),
             "(f) the closure offset, (4/3 pi) 3 K |A_N - A|": C2 * 3 * K_VALUE * abs(w10["closure_offset"]),
             "(g) the quadrature order of A and D, 10 against 8": abs(
                 w10["est"] - piece_estimate(*pairs["W10"], labels8_w10, which, K_VALUE)["est"])}
    return {"value": w10["est"], "u": sum(terms.values()), "terms": terms, "K": K_VALUE}


def read(args):
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in kd.NAMES if kd.plus_path(n).exists()}
    labels10 = {n: kd.label_strengths(p[0]["omega_s"], 10) for n, p in pairs.items()}
    L = ["W3b run 2, EXPLORATORY (D-007): rule FK, the two small label pieces of E_L2 of helium 2^3S from the matched pairs of",
         "rule KD, by the integral to a fixed k with a remainder term (el2_p3cross.py's docstring). Estimates. NOT blind to the",
         "rows: written after `study` and after rule KD. Nothing here changes E_L2, E_L or a verdict of W3. Units: alpha^7 m.", ""]
    out = {"label": "W3b run 2, exploratory (D-007); estimates; rule FK of el2_p3cross.py's docstring", "pieces": {}}
    for which in PIECES:
        res = apply_fk(pairs, labels10, kd.label_strengths(10, 8), which)
        table = {n: {str(int(K)): piece_estimate(*pairs[n], labels10[n], which, K) for K in (K_STEPS[0], K_VALUE, K_STEPS[1])}
                 for n in pairs}
        out["pieces"][which] = {"rule": res, "table": table}
        L += [f"{which}: A = {labels10['W10'][PIECES[which][2]]:+.9f}, D = {labels10['W10'][PIECES[which][3]]:+.9f} (the state alone, Omega = 10, order 10)",
              "   pair    K      F(K)          S(K)          remainder 2 (S - D)    est           closure offset A_N - A"]
        for n in pairs:
            for K, r in table[n].items():
                L.append(f"   {n:4s} {K:>5s}   {r['F']:+.7f}    {r['S']:+.7f}    {r['remainder']:+.7f}             {r['est']:+.6f}     {r['closure_offset']:+.2e}")
        if "value" in res:
            L += [f"   VALUE (rule FK, W10 at K = {int(K_VALUE)}): {res['value']:+.5f}, u = {res['u']:.5f}   (exploratory estimate; all guards pass)"]
            L += [f"      {k:58s} {v:.5f}" for k, v in res["terms"].items()]
            L += [f"      reading: the piece's mean logarithm, est/(-(4/3 pi) D) = {res['value'] / (-C2 * labels10['W10'][PIECES[which][3]]):+.4f}"]
        else:
            L += [f"   NO VALUE: {res['no_value']}"]
        L.append("")
    rk, rp = (out["pieces"][w]["rule"] for w in ("K_direct", "p3_cross"))
    if "value" in rk and "value" in rp:
        k_all = json.loads((HERE / "el2_split_23S.json").read_text())["value"]
        kd_rule = json.loads((HERE / "el2_kdirect_23S.json").read_text())["rule"]
        total = k_all["E_L2_K"] - rk["value"] + rp["value"]
        L += ["readings (no u of their own):",
              f"   the K term's direct piece by rule KD (plain sums of the same pairs): {kd_rule.get('value', float('nan')):+.5f}, u = {kd_rule.get('u', float('nan')):.5f}; "
              f"by rule FK: {rk['value']:+.5f}, u = {rk['u']:.5f}",
              f"   the finite part of the label-cross part of P_L2: E_L2,K (run 29: {k_all['E_L2_K']:.4f}, u {k_all['u']:.4f}) - K_direct + p3_cross = "
              f"{total:.4f}, the three u added: {k_all['u'] + rk['u'] + rp['u']:.4f}",
              f"   the two small pieces together move the K part by {-rk['value'] + rp['value']:+.4f}"]
        out["readings"] = {"P_L2_cross_finite_part": total, "u_added": k_all["u"] + rk["u"] + rp["u"],
                           "K_direct_rule_KD": kd_rule.get("value"), "small_pieces_shift": -rk["value"] + rp["value"]}
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# ADDED AFTER RULE FK WAS APPLIED (readings; they form no value and change no rule)

BANDS = (0.0, 40.0, 200.0, 688.0, 4e4, 1e7, float("inf"))          # hartree; 40, 200, 688 = 10, 50, 172 Z^2 hartree


def band_sums(minus, plus, which):
    """The piece's plain sums by band of the pseudostates' omega: [(lo, hi, sum of t omega, -(4/3 pi) sum of
    t omega ln omega)], with the half sum (K_direct) or the half difference (p3_cross) of the two rows."""
    part, sign, _, _ = PIECES[which]
    out = []
    for lo, hi in zip(BANDS[:-1], BANDS[1:]):
        d = e = 0.0
        for row, sg in ((minus, 1.0), (plus, sign)):
            om, a, ak, be = (np.array(row[k], float) for k in ("omegas", "alpha", "alpha_K", "beta"))
            src = ak if part == "K" else a - ak
            m = (om >= lo) & (om < hi)
            t = 3 * src[m] * be[m] / row["s"]
            d += 0.5 * sg * float(np.sum(t * om[m]))
            e += 0.5 * sg * float(np.sum(t * om[m] * np.log(om[m])))
        out.append((lo, hi, d, -C2 * e))
    return out


def bands(args):
    """Where each pair's plain sums put a piece's strength, band by band, beside rule FK's value."""
    pairs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in list(kd.NAMES) + list(kd.EXTRA) if kd.plus_path(n).exists()}
    fk = json.loads((HERE / "el2_fk_23S.json").read_text())["pieces"]
    L = ["W3b run 2, EXPLORATORY: readings ADDED AFTER RULE FK WAS APPLIED (el2_p3cross.py bands). They form no value.",
         "Each piece's plain sums over the pseudostates of a matched pair, by band of omega (hartree): the strength sum of",
         "t omega, and its part of the plain logarithmic sum, -(4/3 pi) sum of t omega ln omega (alpha^7 m).", ""]
    out = {}
    for which in PIECES:
        d_exact = kd.label_strengths(10, 10)[PIECES[which][3]]
        value = fk[which]["rule"].get("value")
        L += [f"{which}: D of the state alone = {d_exact:+.7f}; rule FK's value = {value:+.5f}",
              "   pair   " + "".join(f"{f'[{lo:g}, {hi:g})':>24s}" for lo, hi in zip(BANDS[:-1], BANDS[1:])) + "        all bands"]
        out[which] = {}
        for n, (minus, plus) in pairs.items():
            b = band_sums(minus, plus, which)
            out[which][n] = b
            L.append(f"   {n:4s} strength " + "".join(f"{x[2]:+24.6f}" for x in b) + f"   {sum(x[2] for x in b):+14.6f}")
            L.append("        log part " + "".join(f"{x[3]:+24.6f}" for x in b) + f"   {sum(x[3] for x in b):+14.6f}")
        below = {n: sum(x[3] for x in b if x[1] <= 688.0) for n, b in out[which].items()}
        L += ["   the plain sums below 688 hartree (172 Z^2): " + ", ".join(f"{n} {v:+.5f}" for n, v in below.items()),
              "   rule FK's value minus that (what the rule puts above 688 hartree): "
              + ", ".join(f"{n} {value - v:+.5f}" for n, v in below.items())]
        tab = fk[which]["table"]
        L.append("   rule FK's remainder term 2 (S - D) at K = 10, 30, 100 and its two ratios (a pure k^(-1/2) law gives 1.732 twice), "
                 "and sqrt(K) (S - D):")
        for n in tab:
            r = [tab[n][k]["remainder"] for k in ("10", "30", "100")]
            L.append(f"      {n:4s} {r[0]:+.7f} {r[1]:+.7f} {r[2]:+.7f}   ratios {r[0] / r[1]:.3f}, {r[1] / r[2]:.3f}   sqrt(K) (S - D): "
                     + ", ".join(f"{math.sqrt(K) * x / 2:+.5f}" for K, x in zip((10, 30, 100), r)))
        if which == "p3_cross":
            L += ["   (FOR THIS PIECE THE BAND SUMS MEAN NOTHING, and the two lines above with them: each row's own sums are far larger",
                  "    than the piece (the one-electron current's direct part, whose strength sum diverges with the ladder), and the two",
                  "    rows' pseudostates do not fall on the same side of a band's edge. This is run 1's finding (39e) band by band,",
                  "    and why this piece is read at fixed k.)"]
        L.append("")
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"bands": BANDS[:-1], "pieces": out}, indent=1) + "\n")


def extra(args):
    """Rule FK's est on the pairs that no rule uses (kd.EXTRA), beside the rule's pair they vary."""
    L = ["W3b run 2, EXPLORATORY: a reading ADDED AFTER RULES KD AND FK WERE APPLIED (el2_p3cross.py extra): rule FK's est on a",
         "pair that no rule uses, beside its partner among the rules' pairs. It forms no value and changes no u.", ""]
    out = {}
    partner = {"C8": "W8"}
    for name in kd.EXTRA:
        if not kd.plus_path(name).exists():
            continue
        prs = {n: (kd.load_minus(n), kd.load_plus(n)) for n in (name, partner[name])}
        labs = {n: kd.label_strengths(p[0]["omega_s"], 10) for n, p in prs.items()}
        g = kd.guards(*prs[name], labs[name])
        e_kd = {n: kd.pair_estimate(*prs[n], labs[n]) for n in prs}
        L += [f"{name} (N = {prs[name][0]['N_P']}; c <= {prs[name][0]['cmax']} on the steep sets) beside {partner[name]} (N = {prs[partner[name]][0]['N_P']}; c <= {prs[partner[name]][0]['cmax']}):",
              "   rule KD's guards on it: " + ("all pass" if all(v[2] for v in g.values()) else "FAIL: " + ", ".join(k for k, v in g.items() if not v[2])),
              "      " + "; ".join(f"{k} {v[0]:+.1e}" for k, v in g.items()),
              f"   rule KD's plain-sum est (ratio form): {name} {e_kd[name]['est']:+.6f}, {partner[name]} {e_kd[partner[name]]['est']:+.6f}; "
              f"D_direct,N/D_direct - 1: {e_kd[name]['D_direct_N'] / labs[name]['D_direct'] - 1:+.3e}, {e_kd[partner[name]]['D_direct_N'] / labs[partner[name]]['D_direct'] - 1:+.3e}"]
        out[name] = {"guards_pass": all(v[2] for v in g.values()), "kd_est": e_kd[name]["est"], "fk": {}}
        for which in PIECES:
            L.append(f"   {which}:   K     est({name})    est({partner[name]})    difference     S({name})      closure offset ({name})")
            out[name]["fk"][which] = {}
            for K in (K_STEPS[0], K_VALUE, K_STEPS[1]):
                a, b = (piece_estimate(*prs[n], labs[n], which, K) for n in (name, partner[name]))
                out[name]["fk"][which][str(int(K))] = {"est": a["est"], "partner": b["est"], "S": a["S"],
                                                       "closure_offset": a["closure_offset"]}
                L.append(f"            {int(K):5d}   {a['est']:+.6f}   {b['est']:+.6f}   {a['est'] - b['est']:+.6f}     {a['S']:+.7f}   {a['closure_offset']:+.2e}")
        L.append("")
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def item5(args):
    """ADDED AFTER RULE FK WAS APPLIED: stored numbers side by side for W3b's item 5 (no value is formed)."""
    fk = json.loads((HERE / "el2_fk_23S.json").read_text())
    k_all = json.loads((HERE / "el2_split_23S.json").read_text())
    bd = json.loads((HERE / "el2_fk_bands.json").read_text())["pieces"]["K_direct"]
    total, u = fk["readings"]["P_L2_cross_finite_part"], fk["readings"]["u_added"]
    frozen, kpart = k_all["value"]["frozen_core_formula"], k_all["value"]["E_L2_K"]
    kd_value = fk["pieces"]["K_direct"]["rule"]["value"]
    p3_value = fk["pieces"]["p3_cross"]["rule"]["value"]
    L = ["W3b run 2, EXPLORATORY: stored numbers side by side for item 5 (el2_p3cross.py item5; added after rule FK was applied).",
         "No value is formed. The model is RV5's, with our own inputs (reviews/RV5; el2_split.py); no published number is used.", "",
         f"the finite part of the label-cross part of P_L2 of 2^3S: {total:.4f} (the three u added: {u:.4f})",
         f"RV5's model for this part, 10/11 of its cross part (RV1's frozen-core formula with our inputs): {frozen:.4f}",
         f"   difference {total - frozen:+.4f} ({(total / frozen - 1) * 100:+.2f} %), {abs(total - frozen) / u:.1f} times the added u",
         f"   the K part alone (run 29): {kpart:.4f}, difference {kpart - frozen:+.4f} ({(kpart / frozen - 1) * 100:+.2f} %)", "",
         "by the energy of the intermediate state (Z^2 hartree): the K part on W10 and over run 29's five rows, the model x 10/11,",
         "and what the K term's direct piece holds above w by rule FK's value less the pairs' plain sums below w:",
         "   w      K part (W10)   five rows          model x 10/11   K direct above w (W10, H8, V10)"]
    for cz in ("10", "50", "172"):
        sp = k_all["split"][cz]
        rows = sp["rows"]
        above = [kd_value - sum(x[3] for x in bd[n] if x[1] <= 4 * float(cz)) for n in ("W10", "H8", "V10")]
        L.append(f"   {cz:>4s}   {rows['W10']:8.4f}       {min(rows.values()):.2f} to {max(rows.values()):.2f}       {sp['model_above_times_10_11']:8.4f}        "
                 + ", ".join(f"{v:+.4f}" for v in above))
    L += ["", f"the two small pieces in all: K direct {kd_value:+.4f}, one-electron cross {p3_value:+.4f}; the cross part is the K part",
          "minus the first plus the second. The second has no reading by intermediate-state energy (its band sums mean nothing)."]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("study")
    s.add_argument("--text")
    s.add_argument("--out")
    r = sub.add_parser("read")
    r.add_argument("--text")
    r.add_argument("--out")
    for name in ("bands", "extra", "item5"):
        x = sub.add_parser(name)
        x.add_argument("--text")
        x.add_argument("--out")
    args = ap.parse_args()
    {"study": study, "read": read, "bands": bands, "extra": extra, "item5": item5}[args.cmd](args)


if __name__ == "__main__":
    main()
