#!/usr/bin/env python3
"""W3 step 6 (run 30, 2026-12-23; EXPLORATORY under D-007): the two-electron (K) part of E_L2 of helium 2^3P,
reported apart, as el2_split.py did for 2^3S in run 29. Every number from this file is an **estimate**.
Nothing here changes E_L2, E_L or a verdict: rule E2P's value and rows are not touched.

    python helium/w3/el2_p_split.py direct --pairs 8:10 10:10 10:12 --out helium/w3/el2_p_split_direct.json
    python helium/w3/el2_p_split.py build --omega-s 10 --omega 4 --out helium/w3/el2_p_split_rows/S10_O4.json
    python helium/w3/el2_p_split.py read --out helium/w3/el2_p_split_23P.json --text helium/w3/el2_p_split_23P.txt

WHAT IS SPLIT (el2_split.py's docstring; YPP18 = arXiv:1808.00806v3, labels `eq:deltaj`, `eq:PL2:0`, `eqL2`).
    delta j^i = -i D^i,   D^i = (1/2) sum_a d_a^i lap_a  -  (1/2) K^ij (d_1 + d_2)^j,   K^ij = delta^ij/r + r^i r^j/r^3.
The second term, D_K = -(1/2) K d, is the two-electron part of the current (from the Breit orbit-orbit
interaction). P_L2 is linear in D, so E_L2 = E_L2,1e + E_L2,K. pfam.source_vectors already returns the two parts
of the source vector of every family (a_p3 and a_K); el2_p_pl2.build projects only their sum. `build` below IS
el2_p_pl2.build, called with two wrappers that project a_K as well (alpha_K per family); nothing else differs, and
the test file checks that a rebuilt row gives the stored row of the same basis back.

For the three components of the 3P^o state, with s the norm of one component and c_f = 3, 2, 1 for the 3S^e,
3P^e, 3D^e family (el2_p_pl2.py's docstring), t_fn = alpha_K,fn beta_fn/(3 s c_f):
    P_K,N(k) = - sum_f sum_n t_fn/(omega_fn + k),     A_K,N = - sum t,     D_K,N = sum t omega,
    k P_K = A_K + D_K2/k + w_K(k), w_K = O(k^-3/2): no B/sqrt(k) and no C ln k/k term (D_K psi is finite at the
    nuclei; CHECKED on the rows: `read` prints k [k P_K - A_K] against D_K2),
    E_L2,K = (4/3 pi) lim_K [PV int_0^K k P_K dk - A_K K - D_K2 ln K] = -(4/3 pi) sum_f sum_n t_fn omega_fn ln|omega_fn|.
The 3S^e family has one negative omega (2^3S lies below 2^3P); the energy shift is the principal value, and
PV int_0^K k dk/(omega + k) = K - omega ln|1 + K/omega| (el2_p_pl2.pv_kernel) gives ln|omega| for either sign
(the test file checks the closed form of E_L2,K against that kernel on made-up poles, one of them negative).
Direct values on the state alone (`direct`), summed over the three components psi_m, norm summed as well:
    A_K = (1/2) sum_m <d psi_m|K|d psi_m>          (el2_p_a2.row_p holds it as K/2: tested equal),
    D_K2 = (Z/2) sum_m <(K d psi_m) . (r_1/r_1^3 + r_2/r_2^3) psi_m>,     d = d_1 + d_2   ([H, d] = -(d V)).

ESTIMATOR AND u, FIXED HERE BEFORE ANY ROW OF THIS FILE EXISTS (exploratory; YPP18 prints no K part, so there
is no published number to be blind to). What I had seen when this was written: run 29's 2^3S result (9.6227,
u 0.0159; 0.53 % below the frozen-core formula; its u was almost all the half-step ladder's row, whose strength
overshot by 1e-4 and whose checks were the weakest); for 2^3P nothing of the K part: no alpha_K, no A_K, no D_K2
and not the state's Q_3. Before the push, to see that the code runs: a smoke row on a tiny basis (state Omega = 4,
bulk Omega = 2, rungs 5 and 40; 43 + 25 + 59 functions; not stored), which printed the K part's closure by family
(0.107, 0.200, 0.416: the A_K,N of a basis far too small); a direct row at Omega = 4, order 6, of which only the
sign of D_K2 (negative) and the norm guard (-2.2e-6: order 6 is too low, as rule A2P found) were printed; and the
reading code on that smoke row under all four names with made-up direct rows, printing no number.
Run 23's experience: a 3S^e family of a 2^3P row cannot take a ladder twice as dense in double precision. So the
ladder's term is taken from a ladder with its rungs SHIFTED by half a step (the rung at 5 kept), not doubled.
  rows (el2_p_pl2.py's families; order 8; a <= 1; check 3 at 512 bits; the state on its two standard pairs):
      W10 = state Omega 10, bulk Omega 4, ladder 5, 10, ..., 5120   (the value's row; the basis of S10_O4)
      W8  = state Omega 8,  the same families                        (the state's step)
      V8  = state Omega 8,  bulk Omega 5 (steep powers with it)      (the families' step)
      X8  = state Omega 8,  bulk Omega 4, ladder 5, 15/2, 15, 30, ..., 3840, 7680   (the rungs' positions)
  est(row) = -(4/3 pi) D_K2(direct, the row's state, order 10) * [sum t omega ln|omega| / sum t omega]
  VALUE = est(W10).
  u, added linearly, every step whole and doubled:
      (a) the state:            2 |est(W10) - est(W8)|
      (b) the families:         2 |est(V8) - est(W8)|
      (c) the rungs' positions: 2 |est(X8) - est(W8)|
      (d) the estimator:        |est(W10) - pure(W10)|,   pure(row) = -(4/3 pi) sum t omega ln|omega|
      (e) missing weight:       (4/3 pi) |D_K2(direct) - D_K,N(W10)| * ln(largest omega of W10)
      (f) quadrature:           (4/3 pi) |D_K2(Omega 10, order 12) - D_K2(Omega 10, order 10)| * |ratio(W10)|
  guards (a failure: no value): on every row, per family, el2_p_pl2's checks 1, 2, 3 at rule E2P's limits (1e-9,
      1e-7, 1e-7); |A_K,N/A_K(direct) - 1| <= 1e-3 and |D_K,N/D_K2(direct) - 1| <= 2e-2 on every row; the direct
      rows' norm guard 1e-8.
  NOT measured, and said in the record: the powers a and c of the steep sets, the cross channel, a third
  spectator, the ladder's two ends (rule E2P's budget has them for the whole E_L2).

BESIDE THE VALUE (readings; they form no value): the same sum above 10, 50, 172 Z^2 hartree; its parts by family;
RV1's frozen-core formula (8 Z/(9 pi)) Q_3 ln(Z^2 k_0/2) with this state's own Q_3 and our own ln k_0 (el2_split.py;
a formula with our inputs, not a run of this code on a product state).
"""
import argparse
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_p_pl2 as ep  # noqa: E402

Z = 2
C2 = 4 / (3 * math.pi)
ROWS = HERE / "el2_p_split_rows"
SHIFTED = ["5", "15/2", "15", "30", "60", "120", "240", "480", "960", "1920", "3840", "7680"]
NAMES = {"W10": "S10_O4", "W8": "S8_O4", "V8": "S8_O5", "X8": "S8_O4_shift"}
CUTS_Z2 = (10, 50, 172)
LIMITS = {"check1": 1e-9, "check2": 1e-7, "check3": 1e-7, "AK": 1e-3, "DK": 2e-2, "norm": 1e-8}


# ------------------------------------------------------------------------------------------------
# direct values on the state alone

def direct_row(state, n=10, chunk=20000):
    """A_K and D_K2 of the docstring by quadrature, summed over the three components of the P state."""
    import quadrature as qd
    from el2_helium import _k_apply
    from el2_p_a2 import psi_fields_p
    from hessian import Evaluator2
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "K", "DK"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, _, g, _, _, _ = psi_fields_p(ev, a1, a2, a12)
        v1, v2, _ = qd.frame(a1, a2, a12)
        sums["norm"] += float(np.sum(ww[:, None] * psi**2))
        for m in range(3):
            kg = _k_apply(g[:, m], a1, a2, a12)
            field = np.einsum("ni,ni->n", kg, v1) / a1**3 + np.einsum("ni,ni->n", kg, v2) / a2**3
            sums["K"] += float(np.sum(ww * np.einsum("ni,ni->n", g[:, m], kg)))
            sums["DK"] += float(np.sum(ww * field * psi[:, m]))
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "A_K": 0.5 * sums["K"] / norm, "D_K2": 0.5 * Z * sums["DK"] / norm,
            "norm_rel": norm / (3 * 2 * math.pi**2 * float(state.s.mid())) - 1,
            "Q3": float(state.Q3().mid()), "Q1": float(state.Q1().mid()), "E": float(state.energy.mid())}


def direct(args):
    from states import solve_state
    rows, states = [], {}
    for pair in args.pairs:
        omega, n = (int(x) for x in pair.split(":"))
        if omega not in states:
            states[omega] = solve_state("2^3P", omega)
        row = direct_row(states[omega], n)
        rows.append(row)
        print(json.dumps(row), flush=True)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"state": "2^3P", "label": "estimates (quadrature)", "rows": rows},
                                                     indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# a row: el2_p_pl2.build with the K part of the source projected as well

def build(args):
    import el2_pl2
    import pfam
    stash = {"vec": None, "alpha_K": []}
    sv, sp = pfam.source_vectors, el2_pl2.spectrum

    def source_vectors(*a, **k):
        stash["vec"] = sv(*a, **k)
        return stash["vec"]

    def spectrum(H, S, E, vectors):
        om, proj, info = sp(H, S, E, list(vectors) + [list(stash["vec"]["a_K"])])
        stash["alpha_K"].append(np.array(proj[-1], float))
        return om, tuple(proj[:-1]), info

    out, args.out = args.out, None
    pfam.source_vectors, el2_pl2.spectrum = source_vectors, spectrum
    try:
        row = ep.build(args)
    finally:
        pfam.source_vectors, el2_pl2.spectrum = sv, sp
    assert len(stash["alpha_K"]) == len(row["families"])
    for (fam, part), ak in zip(row["families"].items(), stash["alpha_K"]):
        part["alpha_K"] = [float(x) for x in ak]
        part["closure_K"] = -float(np.sum(ak * np.array(part["beta"]))) / (ep.CONTRACTION[fam] * 3 * row["s"])
    row["label"] = "W3 step 6, exploratory (estimates): a row of el2_p_pl2.py with the K part of the source apart"
    row["driver"] = "el2_p_split.py"
    print("closure of the K part by family: " + ", ".join(f"{k} {v['closure_K']:.9f}" for k, v in row["families"].items()),
          flush=True)
    if out:
        pathlib.Path(out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(out).write_text(json.dumps(row) + "\n")
    return row


# ------------------------------------------------------------------------------------------------
# reading a row

def k_terms(row, family=None):
    """(omega_n, t_n) of the K part over the families (or one family): P_K,N(k) = - sum t_n/(omega_n + k)."""
    om, t = [], []
    for fam, part in row["families"].items():
        if family is None or fam == family:
            c = ep.CONTRACTION[fam] * 3 * row["s"]
            om.append(np.array(part["omegas"], float))
            t.append(np.array(part["alpha_K"], float) * np.array(part["beta"], float) / c)
    return np.concatenate(om), np.concatenate(t)


def k_sums(row, family=None):
    """The K part's sums of a row: A_K,N, D_K,N, the pure sum, the ratio (the K part's logarithmic mean)."""
    om, t = k_terms(row, family)
    num = float(np.sum(t * om * np.log(np.abs(om))))
    den = float(np.sum(t * om))
    return {"A_K_N": -float(np.sum(t)), "D_K_N": den, "num": num, "ratio": num / den, "pure": -C2 * num,
            "omega_max": float(om.max()), "omega_min": float(om.min()), "negative": int(np.sum(om < 0))}


def kp_k(row, ks):
    """k P_K,N(k) of a row (away from the pole at k = -omega of the one negative omega)."""
    om, t = k_terms(row)
    ks = np.atleast_1d(np.asarray(ks, float))
    return -ks * np.sum(t / (om + ks[:, None]), axis=1)


def above(row, w, scale=1.0):
    """The part of the pure sum from pseudostates with omega_n >= w (hartree), times `scale`."""
    om, t = k_terms(row)
    m = om >= w
    return float(-C2 * np.sum(t[m] * om[m] * np.log(om[m])) * scale)


def checks(row):
    c1, c2, c3 = ep.checks(row)
    return {"check1": c1, "check2": c2, "check3": c3}


def apply_rule(rows, direct_rows):
    """The docstring's estimator, u and guards. rows: {'W10': row, ...}; direct_rows: rows of `direct_row`.
    Returns a dict whose 'value' is None when a row is missing or a guard fails."""
    dk = {(r["omega"], r["order"]): r for r in direct_rows}
    out = {"rows": {}, "guards": {}, "why": []}
    need_direct = [(8, 10), (10, 10), (10, 12)]
    for key in need_direct:
        if key not in dk:
            out["why"].append(f"direct row {key} missing")
        elif not abs(dk[key]["norm_rel"]) <= LIMITS["norm"]:
            out["why"].append(f"direct row {key}: norm guard {dk[key]['norm_rel']:.1e}")
    for key in NAMES:
        if key not in rows:
            out["why"].append(f"row {key} missing")
    if out["why"]:
        out["value"] = None
        return out
    est = {}
    for key in NAMES:
        row = rows[key]
        s, d = k_sums(row), dk[(row["omega_s"], 10)]
        est[key] = -C2 * d["D_K2"] * s["ratio"]
        g = checks(row)
        g["AK"] = abs(s["A_K_N"] / d["A_K"] - 1)
        g["DK"] = abs(s["D_K_N"] / d["D_K2"] - 1)
        out["guards"][key] = g
        for name, v in g.items():
            if v is None or not v <= LIMITS[name]:
                out["why"].append(f"row {key}: guard {name} = {v}")
        out["rows"][key] = dict(s, est=est[key], N=[p["N"] for p in row["families"].values()],
                                omega_s=row["omega_s"], omega=row["omega"], rungs=len(row["rungs"]))
    w10 = k_sums(rows["W10"])
    d10, d12 = dk[(10, 10)], dk[(10, 12)]
    u = {"a_state": 2 * abs(est["W10"] - est["W8"]),
         "b_families": 2 * abs(est["V8"] - est["W8"]),
         "c_rungs": 2 * abs(est["X8"] - est["W8"]),
         "d_estimator": abs(est["W10"] - w10["pure"]),
         "e_missing_weight": C2 * abs(d10["D_K2"] - w10["D_K_N"]) * math.log(w10["omega_max"]),
         "f_quadrature": C2 * abs(d12["D_K2"] - d10["D_K2"]) * abs(w10["ratio"])}
    out["u_terms"] = u
    out["u"] = sum(u.values())
    out["value"] = est["W10"] if not out["why"] else None
    out["value_if_guards_pass"] = est["W10"]
    return out


def frozen_core(q3):
    """RV1's formula (8 Z/(9 pi)) Q_3 ln(Z^2 k_0/2) with our own ln k_0 of hydrogen 1s (el2_split.own_lnk0)."""
    import el2_split
    lnk0, _ = el2_split.own_lnk0()
    log = math.log(Z * Z / 2) + lnk0
    return {"lnk0": lnk0, "log": log, "strength": -(2 * Z / 3) * q3, "value": (8 * Z / (9 * math.pi)) * q3 * log}


def model_split(state="2^3P"):
    """ADDED AFTER THE ROWS WERE STARTED (a reading; it forms no value): RV5's model of the cross part of E_L by
    intermediate-state energy, parsed from the review's own output (reviews/RV5/rv5_overlap_output.txt; the block
    'cross part of E_L in the model', the second one is 2^3P). {lower edge in Z^2 hartree: the part above it}."""
    lines = (ROOT / "reviews" / "RV5" / "rv5_overlap_output.txt").read_text().splitlines()
    starts = [i for i, line in enumerate(lines) if "cross part of E_L in the model" in line]
    i = starts[{"2^3S": 0, "2^3P": 1}[state]]
    out = {}
    for line in lines[i + 1:i + 9]:
        edge = float(line.split("..")[0])
        out[edge] = float(line.split("above this bin's lower edge:")[1])
    return out


def read(args):
    direct_rows = json.loads((HERE / "el2_p_split_direct.json").read_text())["rows"]
    rows = {k: json.loads((ROWS / f"{v}.json").read_text()) for k, v in NAMES.items() if (ROWS / f"{v}.json").exists()}
    res = apply_rule(rows, direct_rows)
    L = ["W3 step 6 (run 30), EXPLORATORY: the two-electron (K) part of E_L2 of helium 2^3P, apart. Estimates.",
         "Nothing here changes E_L2, E_L or a verdict. Units: alpha^7 m.", "",
         "direct values on the state alone (quadrature; summed over the three components):"]
    for r in direct_rows:
        L.append(f"   Omega {r['omega']:2d}, order {r['order']:2d}: A_K = {r['A_K']:.10f}   D_K2 = {r['D_K2']:.8f}   "
                 f"norm/exact - 1 = {r['norm_rel']:+.1e}   Q3 = {r['Q3']:.9f}")
    out = {"label": "W3 step 6, exploratory (D-007); estimates; see el2_p_split.py's docstring for the estimator and u",
           "direct": direct_rows, "rule": res}
    if res.get("rows"):
        L += ["", "rows (the K part's sums; the last two columns are the two estimators):",
              "   row   N (S, Pe, D)        checks 1, 2, 3              A_K,N/A_K - 1   D_K,N/D_K2 - 1     ratio       pure sum   ratio form"]
        for key, s in res["rows"].items():
            g = res["guards"][key]
            L.append(f"   {key:4s}  {str(s['N']):18s}  {g['check1']:.1e}, {g['check2']:.1e}, {g['check3']:.1e}   "
                     f"{g['AK']:.1e}        {g['DK']:.1e}      {s['ratio']:.6f}   {s['pure']:.6f}   {s['est']:.6f}")
        L += ["", "u terms: " + ", ".join(f"{k} {v:.4f}" for k, v in res["u_terms"].items()),
              f"guards: {'all pass' if not res['why'] else 'FAILED: ' + '; '.join(res['why'])}",
              f"E_L2,K(2^3P) = {res['value_if_guards_pass']:.4f}, u = {res['u']:.4f}"
              + ("" if res["value"] is not None else "   (NO VALUE: a guard failed)")]
        row = rows["W10"]
        d10 = {(r["omega"], r["order"]): r for r in direct_rows}[(10, 10)]
        s10 = res["rows"]["W10"]
        scale = d10["D_K2"] / s10["D_K_N"]
        fc = frozen_core(d10["Q3"])
        out["frozen_core"] = fc
        L += ["", f"beside it, RV1's frozen-core formula with this state's Q_3 = {d10['Q3']:.9f} and our ln k_0 = {fc['lnk0']:.9f}:",
              f"   (8Z/(9 pi)) Q_3 ln(Z^2 k_0/2) = {fc['value']:.4f};  ours - formula = {res['value_if_guards_pass'] - fc['value']:+.4f} "
              f"({(res['value_if_guards_pass'] / fc['value'] - 1) * 100:+.2f} %)",
              f"   strength: D_K2 = {d10['D_K2']:.6f} against -(2Z/3) Q_3 = {fc['strength']:.6f} ({(d10['D_K2'] / fc['strength'] - 1) * 100:+.3f} %);"
              f"  mean logarithm: {s10['ratio']:.6f} against {fc['log']:.6f} ({s10['ratio'] - fc['log']:+.4f})"]
        out["by_family"] = {}
        L += ["", "the K part by family of intermediate states (W10; strength share and pure sum):"]
        for fam in row["families"]:
            sf = k_sums(row, fam)
            out["by_family"][fam] = sf
            L.append(f"   {fam:3s} A_K,N {sf['A_K_N']:+.8f}   D_K,N {sf['D_K_N']:+.6f} ({sf['D_K_N'] / s10['D_K_N'] * 100:6.2f} %)   "
                     f"pure sum {sf['pure']:+.4f}   mean logarithm {sf['ratio']:.4f}   negative omegas: {sf['negative']}")
        out["above"] = {}
        model = model_split("2^3P")
        out["model_above"] = {str(int(k)): v for k, v in model.items()}
        L += ["", "the part from pseudostates above w (ratio form; Z^2 hartree), on each row; beside it RV5's model of the",
              "cross part for 2^3P (rv5_overlap_output.txt), whose K part is 10/11 of it for a frozen core:",
              "   w        " + "".join(f"{k:>10s}" for k in rows) + "    share (W10)    model: above w, share, above w x 10/11"]
        dk = {(x["omega"], x["order"]): x for x in direct_rows}
        for wz in (0,) + CUTS_Z2 + (1000, 10000):
            vals = {k: above(r, wz * Z * Z if wz else 1e-300, dk[(r["omega_s"], 10)]["D_K2"] / res["rows"][k]["D_K_N"])
                    for k, r in rows.items()}
            out["above"][str(wz)] = vals
            mv = model[float(wz)]
            L.append(f"   {wz:<8d} " + "".join(f"{v:10.4f}" for v in vals.values())
                     + f"    {vals['W10'] / res['value_if_guards_pass'] * 100:6.1f} %"
                     + f"        {mv:+9.4f}  {mv / model[0.0] * 100:5.1f} %  {mv * 10 / 11:+9.4f}")
        L.append("   (the row 'w = 0' leaves out the one negative omega of the 3S^e family, whose term is "
                 f"{-C2 * scale * sum(t * o * math.log(abs(o)) for o, t in zip(*k_terms(row)) if o < 0):+.6f})")
        ks = [10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
        kp = kp_k(row, ks)
        tail = [k * (v - d10["A_K"]) for k, v in zip(ks, kp)]
        out["large_k"] = {"k": ks, "k_times_kPK_minus_AK": tail}
        L += ["", f"the large-k form on W10: k [k P_K - A_K] (it must tend to D_K2 = {d10['D_K2']:.4f} with no B/sqrt(k) term):",
              "   " + "  ".join(f"{k:g}: {v:.3f}" for k, v in zip(ks, tail)),
              "   sqrt(k) times the distance from D_K2: " + "  ".join(f"{math.sqrt(k) * (v - d10['D_K2']):.1f}" for k, v in zip(ks, tail))]
        # ADDED AFTER THE ROWS WERE SEEN (a reading; it forms no value): the row's closure misses A_K by a few parts
        # in 1e6, and k times that takes over above k = 1e4; with the row's own A_K,N and D_K,N the same law is read
        # to the top of the table.
        own = [k * (v - s10["A_K_N"]) for k, v in zip(ks, kp)]
        out["large_k"]["own_sums"] = own
        L += ["   the same with the row's own A_K,N and D_K,N (the row's closure misses A_K by "
              f"{s10['A_K_N'] / d10['A_K'] - 1:+.1e}, and k times that takes over above 1e4):",
              "   sqrt(k) times the distance from D_K,N: " + "  ".join(f"{math.sqrt(k) * (v - s10['D_K_N']):.1f}" for k, v in zip(ks, own))]
    else:
        L += ["", "NO VALUE: " + "; ".join(res["why"])]
    text = "\n".join(L) + "\n"
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
    if args.text:
        pathlib.Path(args.text).write_text(text)
    return out


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("direct")
    d.add_argument("--pairs", nargs="+", default=["8:10", "10:10", "10:12"], help="Omega:order of each direct row")
    d.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6)
    b.add_argument("--omega", type=int, default=4)
    b.add_argument("--shift", action="store_true", help="the ladder with its rungs shifted by half a step (SHIFTED)")
    b.add_argument("--rungs", nargs="*", default=None)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--workers", type=int, default=2)
    b.add_argument("--check3-prec", type=int, default=512)
    b.add_argument("--out")
    r = sub.add_parser("read")
    r.add_argument("--out")
    r.add_argument("--text")
    args = ap.parse_args()
    if args.cmd == "direct":
        direct(args)
    elif args.cmd == "build":
        if args.rungs is None:
            args.rungs = SHIFTED if args.shift else ep.LADDER
        for k, v in dict(third=None, steep_omega=None, amax=1, cplus=0, cross=False, spectator=[], omega_family=[]).items():
            setattr(args, k, v)
        build(args)
    else:
        read(args)


if __name__ == "__main__":
    main()
