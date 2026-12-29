#!/usr/bin/env python3
"""W3b item 1 (run 5, 2026-12-29, exploratory; deviation D-007): the tensor and vector channels of E_L3 of 2^3S
with the DIFFERENCE sources on exchange-symmetric functions, as rows matched to stored rows of el3_pl3.py; and a
study, at fixed photon energies, of the label-cross part of E_L3's response from all three channels.
Every number from this file is an **estimate**. It forms NO integral over k, NO logarithmic sum and NO value of
E_L3's cross part, and compares nothing with a published number. NOTES.md section 43.

    python helium/w3/el3_cross_rows.py build --whole S10_P5_D5 --out helium/w3/el3_cross_rows/S10_P5_D5_plus.json
    python helium/w3/el3_cross_rows.py study --whole S10_P5_D5 --plus S10_P5_D5_plus --m1 S10_O10 --out helium/w3/el3_cross_study.txt

WHAT A ROW IS (NOTES 37a, 42b, 42f). el3_pl3.py's rows hold the sources summed over the electrons, f = f_1 + f_2
(f = S, t: tensors; u, v, w, d: vectors), on antisymmetric functions: the "whole". Here the same primitives carry
the other exchange sign (1P^o-like r1 phi + r2 phi~; 1D^e-like T_X phi + T_Xbar phi~) and the sources are the
differences f^- = f_1 - f_2. With the whole's prefactors,
    W_n = +(6/(10 s)) alpha^u_n alpha^v_n (P),  W_m = -(3/(10 s)) sigma_m^2 (D),   kPt(k) = k sum_n W_n/(omega_n + k),
    whole row:  kPt_- = direct + cross,      this row:  kPt_+ = direct - cross        (tensor + vector channels),
    kPt_cross(k) = (1/2) [kPt_-(k) - kPt_+(k)] + kPt_M1(k),     kPt_M1 = (k/2) <m_1|(X + k)^-1|m_1>  (el3_m1_form.py),
on a MATCHED pair (the same primitives, state and quadrature rule with both signs), so that what the nuclei put
into the direct part (A_3's -49.9, B_3, C_3, D_3) drops out of the difference row by row.
Exact matrices: sym_p.components_p_signed(., +1) and de_states' elements with the exchange term added (here on
several cores; a test compares with de_states.build_components_de(., +1)). Vectors: el3_sym_sources'
point fields by quadrature on el3_pl3's steep rule, on several cores (a test compares with the serial brick).

BUILT-IN CHECKS OF EVERY ROW (el3_pl3's, for the other sign)
 1. the d^- vector by the same quadrature against the exact one (sym_p.gradient_vector_signed);
 2. the dipole response of r_1 - r_2 with the quadrature d^- in place of the exact one, on the k grid;
 3. the double-precision spectrum against 512-bit solves at three k (both channels);
 4. the six closure sums by channel against the state alone, (direct share) - (cross share) of
    el3_m1_form.label_row (el3_m1_labels.json, the row (10, 12)): the test 42i asked for.

READING, FIXED BEFORE ANY ROW OF THIS FILE EXISTS (judgments; applied once, to the first matched pair; no value).
What I know when writing this: 42f's trial row without steep rungs (G_3 to 0.15 %, F_3 to 5 and 9 %, A_3 far
off); the stored whole rows and their closures (S10_P5_D5: G_3 to 4e-5, F_3 to 1.6e-4, A_3 to 1.1e-4 of the
whole's constants); the magnetic-dipole rows (42d); N2's P-045 at leading order in 1/Z (hydrogenic 1s2s, no
correlation): the cross part's 1/k constant there is the Z part plus 5.4 %, a ln k/k term was not supported, and
its finite part was 0.0292 Z^5. I have not seen any number of a row with the difference sources and steep rungs.
 (a) THE BRICK. "Met" if the row's G_3 and F_3 sums of both channels are within 1e-3 of their targets (relative)
     and its A_3 sums within 2e-3, with checks 1 and 2 at most 1e-8 and check 3 at most 1e-6. (42f's source
     vectors u, v, S are then tested near the nuclei, where 42f's trial could not.)
 (b) THE PAIR'S SUMS. From (whole, this row, M1 row): G_3,cross = (1/2)[G_- - G_+] + sum_ll/2 against the state's
     0.032 569 625, F_3,cross = (1/2)[F_- - F_+] - sum_lm/2 against -0.053 639 571, A_cross = (1/2)[A_- - A_+] +
     sum_mm/2 against +0.150 200 149. "In support" if G_3,cross is within 1 %, F_3,cross within 3 % and A_cross
     within 3 % (A_cross's integrand is singular like 1/r^2 where the electrons meet, so its sum converges
     slowly, from below in size; the M1 row alone misses 5 % of its own share, which is 0.17 % of A_cross).
 (c) THE TASK'S SUM CHECK (item 1: "its large-k constant against -(2/15) Z Q_3 + (4/5) Z Q_62 + (7/5) Z Q_18 plus
     YPP18's Z-free terms"). y(k) = k [kPt_cross(k) - A] with A the PAIR'S OWN closure (with the state's A_cross
     a shortfall dm of the pair's closure would add dm k). Prediction: y -> D_cross = D_Z + D_free, with
     D_Z = -1.236 233 (38e) and D_free not evaluated for our state (5.4 % of D_Z at leading order in 1/Z, so
     about -0.07; P-045). The approach is not derived for the label-cross part: the nuclei's part should come
     with corrections of relative order Z/sqrt(k) (0.2 at k = 100, 0.12 at k = 300), and where the electrons
     meet the rows resolve k <= 30 only (42d), which leaves errors of the order B_ee sqrt(k) = 0.07 at k = 100
     and 0.12 at k = 300 per channel in y. So: "in support" if y is negative and y/D_Z lies between 0.6 and 1.4
     at k = 100 and at k = 300. Outside that: "not in support", and the cause is to be found before any rule.
     Reported beside it, not part of the reading: y with the state's A_cross; y at every k of the grid; the
     three channels apart.
Whatever the outcome, the rule for the finite part (the integral to a cut K and a tail) is written AFTER this
study and will not be blind to these rows; it is pushed before any integral is formed.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import el2_helium as el2  # noqa: E402
import el2_pl2  # noqa: E402
import el3_m1_form as m1  # noqa: E402
import el3_pl3  # noqa: E402
import el3_sym_sources as src  # noqa: E402
import parallel_build  # noqa: E402
import sym_p  # noqa: E402
from hessian import Evaluator2  # noqa: E402

PVEC, DVEC = el3_pl3.PVEC, el3_pl3.DVEC
KGRID = el2_pl2.KGRID
STUDY_K = [1, 3, 10, 30, 100, 300, 1000, 3000]
LIMITS = {"G3": 1e-3, "F3": 1e-3, "A3": 2e-3, "check1": 1e-8, "check2": 1e-8, "check3": 1e-6,
          "pair G3": 0.01, "pair F3": 0.03, "pair A3": 0.03, "y low": 0.6, "y high": 1.4, "y at": (100.0, 300.0)}


# ------------------------------------------------------------------------------------------------
# the family of a stored whole row, primitive by primitive
def family_of(row):
    """(P primitives, D functions) of a row of el3_pl3.py, rebuilt from its stored options (either may be None)."""
    ladder = row["ladder"]
    pb = (el2_pl2.family_basis(row["omega_p"], ladder, row["amax"], row["cmax"], xchannel=row["xchannel"],
                               bulk44=row.get("bulk44_p")) if row["omega_p"] else None)
    db = (el3_pl3.d_family(row["omega_d"], ladder, row["amax"], row["cmax"], xchannel=row.get("xpart") or row["xchannel"],
                           rung_omega=row.get("rung_omega"), bulk44=row.get("bulk44"), xrungs=row.get("xrungs"),
                           spectators=("4/5", "5/2", "4") if row.get("spectator4") else ("4/5", "5/2"))
          if row["omega_d"] else None)
    if (len(pb) if pb else 0) != row["N_P"] or (len(db) if db else 0) != row["N_D"]:
        raise ValueError("the rebuilt family does not have the stored row's sizes")
    return pb, db


# ------------------------------------------------------------------------------------------------
# exact D matrices for either exchange sign, on several cores (el3_pl3.components_d with a sign)
_D = {}


def _rows_d(span):
    basis, el, sigma = _D["basis"], _D["el"], _D["sigma"]
    el.tables.clear()
    out = []
    for i in range(*span):
        X, f = basis[i]
        row = []
        for j in range(i, len(basis)):
            Y, g = basis[j]
            dd = el.pair(X, f, Y, g)
            ee = el.pair(X, f, de.SWAPPED[Y], g.swapped())
            row.append(tuple((int((x + sigma * y).p), int((x + sigma * y).q)) for x, y in zip(dd, ee)))
        out.append((i, row))
    return out


def components_d_signed(basis, sigma, workers=1):
    """(S, T, V, W) as fmpq_mat, equal to de_states.build_components_de(basis, sigma)."""
    if sigma not in (1, -1):
        raise ValueError("sigma must be +1 or -1")
    _D.clear()
    _D.update(basis=basis, el=de._DeElements(max(f.a + f.b + f.c for _, f in basis)), sigma=sigma)
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    spans, start = [], 0
    key = lambda e: (e[0], e[1].alpha, e[1].beta)                  # noqa: E731
    for i in range(1, n + 1):
        if i == n or key(basis[i]) != key(basis[start]) or i - start >= 24:
            spans.append((start, i))
            start = i
    try:
        for i, row in parallel_build._run(_rows_d, spans, workers):
            for offset, entry in enumerate(row):
                for M, (p, q) in zip(mats, entry):
                    M[i, i + offset] = M[i + offset, i] = flint.fmpq(p, q)
    finally:
        _D.clear()
    return mats


# ------------------------------------------------------------------------------------------------
# the source vectors for either pair of signs, on several cores (el3_sym_sources.source_vectors_signed)
_W = {}


def _worker(span):
    ev, pa, da, is11, rule, chunk, sigma, tau = (_W[k] for k in ("ev", "pa", "da", "is11", "rule", "chunk", "sigma", "tau"))
    r1, r2, r, w = rule
    outp = np.zeros((pa[0].size, len(PVEC))) if pa is not None else None
    outd = np.zeros((da[0].size, len(DVEC))) if da is not None else None
    for s in range(span[0], span[1], chunk):
        sl = slice(s, min(s + chunk, span[1]))
        p1, p2, c11, c22, c12 = src.point_fields_tau(ev, r1[sl], r2[sl], r[sl], tau)
        ww = w[sl][:, None]
        if pa is not None:
            P, Q = el3_pl3._phi(pa, r1[sl], r2[sl], r[sl])
            outp += P.T @ (ww * p1) + sigma * (Q.T @ (ww * p2))
        if da is not None:
            P, Q = el3_pl3._phi(da, r1[sl], r2[sl], r[sl])
            o11 = P.T @ (ww * c11) + sigma * (Q.T @ (ww * c22))
            o12 = (P + sigma * Q).T @ (ww * c12)
            outd += np.where(is11[:, None], o11, o12)
    return outp, outd


def source_vectors_signed(state, p_basis, d_basis, rule, sigma, tau, chunk=2000, workers=1):
    """el3_sym_sources.source_vectors_signed on `workers` cores (the same sums in the same normalisation)."""
    r1, r2, r, w = rule[:4]
    _W.update(ev=Evaluator2(state.float_coefficients()), rule=(r1, r2, r, w), chunk=chunk, sigma=sigma, tau=tau,
              pa=el3_pl3._arrays(p_basis) if p_basis else None,
              da=el3_pl3._arrays([f for _, f in d_basis]) if d_basis else None,
              is11=np.array([k == "11" for k, _ in d_basis]) if d_basis else None)
    n = r1.size
    try:
        if workers <= 1:
            parts = [_worker((0, n))]
        else:
            edges = np.linspace(0, n, 4 * workers + 1).astype(int)
            with multiprocessing.get_context("fork").Pool(workers) as pool:
                parts = pool.map(_worker, [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])])
    finally:
        _W.clear()
    out = {"points": int(n)}
    if p_basis:
        tot = sum(p for p, _ in parts) / (3 * 2 * math.pi**2)
        out.update({k: tot[:, i] for i, k in enumerate(PVEC)})
    if d_basis:
        tot = sum(q for _, q in parts) / (2 * math.pi**2)
        out.update({k: tot[:, i] for i, k in enumerate(DVEC)})
    return out


# ------------------------------------------------------------------------------------------------
# sums by channel, for a row of either sign
def channel_closures(row):
    """The six closure sums by channel (el3_pl3.closures' normalisation, the exact d projection where it exists)."""
    s, out = row["s"], {}
    if row.get("omegas_P"):
        au, av, aw, be = (np.array(row[k]) for k in ("alpha_u", "alpha_v", "alpha_w", "beta_d"))
        out.update({"G3 E1E3": float(6 * np.sum(aw * be) / (10 * s)), "F3 E1E3": float(-6 * np.sum(aw * av) / (10 * s)),
                    "A3 E1E3": float(6 * np.sum(au * av) / (10 * s))})
    if row.get("omegas_D"):
        sg, ta = np.array(row["sigma"]), np.array(row["tau"])
        out.update({"G3 E2": float(-3 * np.sum(ta**2) / (10 * s)), "F3 E2": float(3 * np.sum(ta * sg) / (10 * s)),
                    "A3 E2": float(-3 * np.sum(sg**2) / (10 * s))})
    return out


def label_targets(sign):
    """(direct share) + sign (cross share) by channel from the stored label row at (Omega, order) = (10, 12)."""
    lab = json.loads((HERE / "el3_m1_labels.json").read_text())["rows"][-1]
    if (lab["omega"], lab["order"]) != (10, 12):
        raise ValueError("el3_m1_labels.json: the last row is not (10, 12)")
    return {f"{key} {ch}": lab[key][f"direct {ch}"] + sign * lab[key][f"cross {ch}"]
            for key in ("G3", "F3", "A3") for ch in ("E2", "E1E3")}, lab


def channel_weights(row):
    """{'P': (omega, W), 'D': (omega, W)} with kPt(k) = k sum W/(omega + k), the whole's prefactors."""
    s, out = row["s"], {}
    if row.get("omegas_P"):
        out["P"] = (np.array(row["omegas_P"]), 6 * np.array(row["alpha_u"]) * np.array(row["alpha_v"]) / (10 * s))
    if row.get("omegas_D"):
        out["D"] = (np.array(row["omegas_D"]), -3 * np.array(row["sigma"])**2 / (10 * s))
    return out


def kpt(om, W, ks):
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(W / (om + ks[:, None]), axis=1)


# ------------------------------------------------------------------------------------------------
def build(args):
    from states import solve_state
    t0 = time.time()
    whole = json.loads((HERE / "el3_pl3_rows" / f"{args.whole}.json").read_text())
    pb, db = family_of(whole)
    st = solve_state("2^3S", whole["omega_s"])
    s = float(st.s.mid())
    ladder = whole["ladder"]
    print(f"partner of {args.whole}: 2^3S Omega_S = {whole['omega_s']}; exchange-symmetric functions, difference sources; "
          f"N_P = {len(pb) if pb else 0}, N_D = {len(db) if db else 0}; order {whole['order']}", flush=True)
    row = {"label": "convergence data (estimates); the difference sources on exchange-symmetric functions; no value of E_L3",
           "partner_of": args.whole, "exchange_sign": 1, "source_sign": -1,      # ("sigma", "tau" name the D vectors below)
           **{k: whole.get(k) for k in ("omega_s", "N_S", "E", "s", "omega_p", "omega_d", "ladder", "amax", "cmax", "xchannel", "xpart",
                                        "rung_omega", "bulk44", "bulk44_p", "xrungs", "spectator4", "order", "reach", "N_P", "N_D")},
           "kgrid": KGRID, "seconds": {}}
    if abs(row["s"] - s) > 1e-12 * abs(s):
        raise ValueError("the state of the stored row is not reproduced")
    rule = el2.steep_rule(whole["order"], el2_pl2.steep_radii(ladder, whole["reach"]))
    vec = source_vectors_signed(st, pb, db, rule, 1, -1, workers=args.workers)
    row["points"] = vec["points"]
    t1 = time.time()
    row["seconds"]["vectors"] = t1 - t0
    print(f"source vectors by quadrature ({vec['points']} points): {t1 - t0:.0f} s", flush=True)
    ks = np.array(KGRID)
    kcheck = [0.1, 100.0, 1e4]
    if pb:
        S, T, V, W = sym_p.components_p_signed(pb, 1, workers=args.workers)
        H = T - 2 * V + W
        bx = sym_p.gradient_vector_signed(pb, st.basis, st.x, -1, workers=args.workers)
        bx = [bx[i, 0] for i in range(len(pb))]
        bxf = np.array([float(x.mid()) for x in bx])
        b_err = {}
        for key in sorted({(str(f.alpha), str(f.beta)) for f in pb}, key=lambda t: (float(eval(t[0])), t[1])):
            idx = [i for i, f in enumerate(pb) if (str(f.alpha), str(f.beta)) == key]
            b_err[f"{key[0]}, {key[1]}"] = float(np.max(np.abs(vec["d"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx])))
        om, (au, av, aw, be, bq), info = el2_pl2.spectrum(H, S, st.energy, [list(vec["u"]), list(vec["v"]), list(vec["w"]), bx, list(vec["d"])])
        j_exact = 3 * np.sum(be**2 / (om + ks[:, None]), axis=1) / s
        j_quad = 3 * np.sum(bq**2 / (om + ks[:, None]), axis=1) / s
        j_direct = el2_pl2.direct_j(H, S, st.energy, bx, kcheck, st.s)
        j_spec = [float(3 * np.sum(be**2 / (om + k)) / s) for k in kcheck]
        n5 = min(5, om.size)
        row.update({"check1_d_quadrature_error": b_err,
                    "check2_J_quadrature_d_relative": [float(x) for x in (j_quad / j_exact - 1)],
                    "check3_P_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(j_spec, j_direct)],
                    "trk": (2 / 3) * float(np.sum(3 * be**2 / s / om)), "spectrum_info_P": info,
                    "check5_P": {"omega": [float(x) for x in om[:n5]],
                                 "alpha_u_over_omega_alpha_w": [float(au[i] / (om[i] * aw[i])) for i in range(n5)],
                                 "alpha_v_over_omega_beta_d": [float(av[i] / (om[i] * be[i])) for i in range(n5)]},
                    "omegas_P": [float(x) for x in om], "alpha_u": [float(x) for x in au], "alpha_v": [float(x) for x in av],
                    "alpha_w": [float(x) for x in aw], "beta_d": [float(x) for x in be]})
        t2 = time.time()
        row["seconds"]["P"] = t2 - t1
        print(f"P channel: {t2 - t1:.0f} s; lowest omega {om.min():.8f}, highest {om.max():.3e}", flush=True)
    t2 = time.time()
    if db:
        S, T, V, W = components_d_signed(db, 1, workers=args.workers)
        H = T - 2 * V + W
        om, (sg, ta), info = el2_pl2.spectrum(H, S, st.energy, [list(vec["S"]), list(vec["t"])])
        d_direct = el3_pl3.direct_form(H, S, st.energy, vec["S"], kcheck)
        d_spec = [float(np.sum(sg**2 / (om + k))) for k in kcheck]
        n5 = min(5, om.size)
        row.update({"check3_D_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(d_spec, d_direct)],
                    "spectrum_info_D": info,
                    "check5_D": {"omega": [float(x) for x in om[:n5]],
                                 "sigma_over_omega_tau": [float(sg[i] / (om[i] * ta[i])) for i in range(n5)]},
                    "omegas_D": [float(x) for x in om], "sigma": [float(x) for x in sg], "tau": [float(x) for x in ta]})
        t3 = time.time()
        row["seconds"]["D"] = t3 - t2
        print(f"D channel: {t3 - t2:.0f} s; lowest omega {om.min():.8f}, highest {om.max():.3e}", flush=True)
    row["closures"] = channel_closures(row)
    tgt, _ = label_targets(-1)
    row["closure_targets_direct_minus_cross"] = {k: tgt[k] for k in row["closures"]}
    row["closure_relative"] = {k: row["closures"][k] / tgt[k] - 1 for k in row["closures"]}
    for k in ("check1_d_quadrature_error", "check2_J_quadrature_d_relative", "check3_P_spectrum_minus_solve_relative",
              "check3_D_spectrum_minus_solve_relative", "trk", "closures", "closure_relative"):
        if k in row:
            print(f"  {k}: {row[k]}", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return 0


# ------------------------------------------------------------------------------------------------
def guards(plus):
    """Reading (a): the row's built-in checks and its closures against the limits fixed in the docstring."""
    c1 = max(plus["check1_d_quadrature_error"].values()) if "check1_d_quadrature_error" in plus else 0.0
    c2 = max(abs(x) for x in plus.get("check2_J_quadrature_d_relative", [0.0]))
    c3 = max([abs(x) for x in plus.get("check3_P_spectrum_minus_solve_relative", [0.0])]
             + [abs(x) for x in plus.get("check3_D_spectrum_minus_solve_relative", [0.0])])
    rel = plus["closure_relative"]
    worst = {key: max(abs(v) for k, v in rel.items() if k.startswith(key)) for key in ("G3", "F3", "A3")}
    ok = (c1 <= LIMITS["check1"] and c2 <= LIMITS["check2"] and c3 <= LIMITS["check3"]
          and all(worst[k] <= LIMITS[k] for k in worst))
    return {"check1": c1, "check2": c2, "check3": c3, "closures worst relative": worst, "met": bool(ok)}


def pair_sums(whole, plus, m1row):
    """Reading (b): the label-cross G_3, F_3, A_3 from the three rows, by channel, beside the state alone."""
    cw, cp = channel_closures(whole), channel_closures(plus)
    _, lab = label_targets(-1)
    s = m1row["s"]
    out = {}
    for key, m1sum in (("G3", m1row["sum_ll"] / 2), ("F3", -m1row["sum_lm"] / 2), ("A3", m1row["sum_mm"] / 2)):
        e2, e1 = (cw[f"{key} E2"] - cp[f"{key} E2"]) / 2, (cw[f"{key} E1E3"] - cp[f"{key} E1E3"]) / 2
        out[key] = {"cross E2": e2, "cross E1E3": e1, "cross M1": m1sum, "cross": e2 + e1 + m1sum,
                    "state": {k: lab[key][k] for k in ("cross E2", "cross E1E3", "cross M1", "cross")},
                    "direct": (cw[f"{key} E2"] + cp[f"{key} E2"]) / 2 + (cw[f"{key} E1E3"] + cp[f"{key} E1E3"]) / 2 - m1sum,
                    "state direct": lab[key]["direct"]}
        out[key]["relative"] = out[key]["cross"] / lab[key]["cross"] - 1
    out["in support"] = bool(abs(out["G3"]["relative"]) <= LIMITS["pair G3"] and abs(out["F3"]["relative"]) <= LIMITS["pair F3"]
                             and abs(out["A3"]["relative"]) <= LIMITS["pair A3"])
    del s
    return out


def cross_response(whole, plus, m1row, ks):
    """kPt_cross(k) and its three channels at the photon energies ks (no integral)."""
    ks = np.atleast_1d(np.asarray(ks, float))
    ww, wp = channel_weights(whole), channel_weights(plus)
    e1 = (kpt(*ww["P"], ks) - kpt(*wp["P"], ks)) / 2
    e2 = (kpt(*ww["D"], ks) - kpt(*wp["D"], ks)) / 2
    mm = m1.kpt_m1(m1row, ks)
    whole_all = kpt(*ww["P"], ks) + kpt(*ww["D"], ks)
    return {"k": ks, "E2": e2, "E1E3": e1, "M1": mm, "cross": e2 + e1 + mm, "whole": whole_all, "direct": whole_all - (e2 + e1 + mm)}


def study(args):
    whole = json.loads((HERE / "el3_pl3_rows" / f"{args.whole}.json").read_text())
    plus = json.loads((HERE / "el3_cross_rows" / f"{args.plus}.json").read_text())
    m1row = json.loads((HERE / "el3_m1_rows" / f"{args.m1}.json").read_text())
    if plus["partner_of"] != args.whole or plus["omega_s"] != whole["omega_s"] or m1row["omega_s"] != whole["omega_s"]:
        raise ValueError("the three rows do not belong together (partner, state)")
    dz = json.loads((HERE / "el_cross_strengths.json").read_text())["states"]["2^3S"]["strengths"]["D_3_cross_Z"]["value"]
    g = guards(plus)
    ps = pair_sums(whole, plus, m1row)
    r = cross_response(whole, plus, m1row, STUDY_K)
    a_state, a_pair = ps["A3"]["state"]["cross"], ps["A3"]["cross"]
    y_pair, y_state = r["k"] * (r["cross"] - a_pair), r["k"] * (r["cross"] - a_state)
    at = [float(y_pair[list(r["k"]).index(k)]) for k in LIMITS["y at"]]
    c_ok = all(v < 0 and LIMITS["y low"] <= v / dz <= LIMITS["y high"] for v in at)
    L = ["W3b item 1: the label-cross part of E_L3's response of 2^3S at fixed photon energies, from a matched pair of rows",
         "and a row of the magnetic-dipole channel (ESTIMATES; a study: no integral over k, no logarithmic sum, no value)", "",
         f"  whole: el3_pl3_rows/{args.whole} (N_P = {whole['N_P']}, N_D = {whole['N_D']});  difference sources on exchange-symmetric",
         f"  functions: el3_cross_rows/{args.plus};  magnetic dipole: el3_m1_rows/{args.m1} (N = {m1row['N']});  Omega_S = {whole['omega_s']}", "",
         "(a) the brick: the new row's built-in checks and its closures by channel against the state alone (direct - cross)",
         f"    check 1 {g['check1']:.1e} (limit {LIMITS['check1']:.0e}), check 2 {g['check2']:.1e} ({LIMITS['check2']:.0e}), "
         f"check 3 {g['check3']:.1e} ({LIMITS['check3']:.0e})",
         f"    {'closure':>10s} {'row':>18s} {'state alone':>18s} {'row/target - 1':>15s}"]
    for k, v in plus["closures"].items():
        L.append(f"    {k:>10s} {v:18.10f} {plus['closure_targets_direct_minus_cross'][k]:18.10f} {plus['closure_relative'][k]:+15.2e}")
    L += [f"    limits: G_3 and F_3 {LIMITS['G3']:.0e}, A_3 {LIMITS['A3']:.0e}.   READING (a): {'MET' if g['met'] else 'NOT MET'}", "",
          "(b) the label-cross sums of the three rows beside the state alone",
          f"    {'':>4s} {'E2':>14s} {'E1E3':>14s} {'M1':>14s} {'cross':>14s} {'state: cross':>14s} {'rows/state - 1':>15s}"]
    for key in ("G3", "F3", "A3"):
        p = ps[key]
        L.append(f"    {key:>4s} {p['cross E2']:14.9f} {p['cross E1E3']:14.9f} {p['cross M1']:14.9f} {p['cross']:14.9f} "
                 f"{p['state']['cross']:14.9f} {p['relative']:+15.2e}")
        L.append(f"    {'':>4s} {p['state']['cross E2']:14.9f} {p['state']['cross E1E3']:14.9f} {p['state']['cross M1']:14.9f}   (state alone, by channel)")
    L += [f"    limits: G_3 {LIMITS['pair G3']:.0%}, F_3 {LIMITS['pair F3']:.0%}, A_3 {LIMITS['pair A3']:.0%}.   "
          f"READING (b): {'IN SUPPORT' if ps['in support'] else 'NOT IN SUPPORT'}", "",
          "(c) kPt_cross(k) = (1/2)[kPt_- - kPt_+] + kPt_M1 at fixed k, and y(k) = k [kPt_cross(k) - A]",
          f"    A of the pair's own sums = {a_pair:.9f};  A_cross of the state alone = {a_state:.9f};  D_Z = {dz:.6f} (38e)",
          f"    {'k':>6s} {'E2':>13s} {'E1E3':>13s} {'M1':>13s} {'kPt_cross':>13s} {'y, pair A':>11s} {'y/D_Z':>8s} {'y, state A':>11s} {'kPt_direct':>14s}"]
    for i, k in enumerate(r["k"]):
        L.append(f"    {k:6g} {r['E2'][i]:13.9f} {r['E1E3'][i]:13.9f} {r['M1'][i]:13.9f} {r['cross'][i]:13.9f} {y_pair[i]:11.6f} "
                 f"{y_pair[i] / dz:8.4f} {y_state[i]:11.6f} {r['direct'][i]:14.8f}")
    L += [f"    limits: y negative and y/D_Z in [{LIMITS['y low']}, {LIMITS['y high']}] at k = 100 and 300 (the column with the pair's A).   "
          f"READING (c): {'IN SUPPORT' if c_ok else 'NOT IN SUPPORT'}", "",
          "No integral over k is formed here. The rule for the finite part is written after this study and is not blind to it."]
    text = "\n".join(L)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(
            {"label": "estimates; a study at fixed k; no integral, no value", "rows": {"whole": args.whole, "plus": args.plus, "m1": args.m1},
             "reading_a": g, "reading_b": ps, "D_Z": dz, "A_pair": a_pair, "A_state": a_state,
             "k": [float(x) for x in r["k"]], **{n: [float(x) for x in r[n]] for n in ("E2", "E1E3", "M1", "cross", "whole", "direct")},
             "y_pair": [float(x) for x in y_pair], "y_state": [float(x) for x in y_state],
             "reading_c": {"y at 100 and 300": at, "in support": bool(c_ok)}, "limits": {k: v for k, v in LIMITS.items()}}, indent=1) + "\n")
    return 0


BAND_EDGES = [1, 3, 10, 30, 100, 300, 1e3, 3e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e10]


def bands(args):
    """Added after the reading was applied (a reading; sums only): where in energy the closure sums of the three
    channels of the label-cross part sit, as cumulative sums over the pseudostates below an edge."""
    whole = json.loads((HERE / "el3_pl3_rows" / f"{args.whole}.json").read_text())
    plus = json.loads((HERE / "el3_cross_rows" / f"{args.plus}.json").read_text())
    m1row = json.loads((HERE / "el3_m1_rows" / f"{args.m1}.json").read_text())
    ww, wp = channel_weights(whole), channel_weights(plus)
    om1, mu = np.array(m1row["omegas"]), np.array(m1row["mu"])
    _, lab = label_targets(-1)
    cum = lambda omw, e: float(np.sum(omw[1][omw[0] < e]))                                 # noqa: E731
    L = ["W3b item 1: cumulative closure sums of the label-cross part by channel, over the pseudostates with omega below an edge",
         f"(ESTIMATES; sums only; added after the study's reading was applied)   rows: {args.whole}, {args.plus}, {args.m1}", "",
         f"  {'edge':>8s} {'E2 whole':>12s} {'E2 plus':>12s} {'E2 cross':>12s} {'E1E3 whole':>12s} {'E1E3 plus':>12s} {'E1E3 cross':>12s} {'M1':>10s} {'cross':>12s}"]
    table = []
    for e in BAND_EDGES:
        e2w, e2p, e1w, e1p = cum(ww["D"], e), cum(wp["D"], e), cum(ww["P"], e), cum(wp["P"], e)
        mm = float(np.sum(mu[om1 < e] ** 2) / (2 * m1row["s"]))
        table.append({"edge": e, "E2": (e2w - e2p) / 2, "E1E3": (e1w - e1p) / 2, "M1": mm})
        L.append(f"  {e:8.0e} {e2w:12.6f} {e2p:12.6f} {(e2w - e2p) / 2:12.6f} {e1w:12.6f} {e1p:12.6f} {(e1w - e1p) / 2:12.6f} {mm:10.6f} "
                 f"{(e2w - e2p) / 2 + (e1w - e1p) / 2 + mm:12.6f}")
    L += ["", f"  state alone: cross E2 {lab['A3']['cross E2']:.6f}, cross E1E3 {lab['A3']['cross E1E3']:.6f}, cross M1 {lab['A3']['cross M1']:.6f}, "
          f"cross {lab['A3']['cross']:.6f}",
          "  The sums settle below omega = 1e3 to 1e4 and then move by 5e-5 at most (unmatched nuclear weight at the top of the",
          "  ladder). E2 and M1 end below the state's shares and E1E3 above: the signs that weights falling like omega^(-3/2)",
          "  with w = -B_ch/pi would leave if the rows stop resolving where the electrons meet (B_E2 < 0, B_E1E3 > 0, B_M1 < 0)."]
    text = "\n".join(L)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps({"rows": [args.whole, args.plus, args.m1], "cumulative cross sums": table}, indent=1) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--whole", required=True, help="the stored row of el3_pl3_rows/ whose primitives, state and rule are used")
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--out")
    s = sub.add_parser("study")
    s.add_argument("--whole", required=True)
    s.add_argument("--plus", required=True)
    s.add_argument("--m1", required=True)
    s.add_argument("--out")
    d = sub.add_parser("bands")
    for name in ("--whole", "--plus", "--m1"):
        d.add_argument(name, required=True)
    d.add_argument("--out")
    args = ap.parse_args()
    return {"build": build, "study": study, "bands": bands}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
