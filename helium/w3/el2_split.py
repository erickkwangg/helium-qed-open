#!/usr/bin/env python3
"""W3 step 6 (run 29, 2026-12-23; EXPLORATORY under D-007): the two-electron part of E_L2 of helium 2^3S,
reported apart, and its split by the energy of the intermediate states. Every number from this file is an
**estimate**. Nothing here changes E_L2, E_L or a verdict: rule E2c's value and rows are not touched.

    python helium/w3/el2_split.py direct --omegas 8 10 --orders 8 10 --out helium/w3/el2_split_direct.json
    python helium/w3/el2_split.py build --omega-s 10 --omega-p 6 --low --extra 2 --out helium/w3/el2_split_rows/S10_P6_low_r12.json
    python helium/w3/el2_split.py read --out helium/w3/el2_split_23S.json --text helium/w3/el2_split_23S.txt

WHAT IS SPLIT (el2_helium.py's docstring; YPP18 = arXiv:1808.00806v3, labels `eq:deltaj`, `eq:PL2:0`, `eqL2`).
    delta j^i = -i D^i,   D^i = (1/2) sum_a d_a^i lap_a  -  (1/2) K^ij (d_1 + d_2)^j,   K^ij = delta^ij/r + r^i r^j/r^3.
The first term is the one-electron current correction (from -p^4/8); the second, D_K = -(1/2) K d, comes from the
Breit orbit-orbit interaction: it is the vector potential that one electron's motion makes at the other. Because
P_L2(k) = sum_i <D^i psi|G(k)|d^i psi> is linear in D, it splits with it: P_L2 = P_1e + P_K, and so does E_L2.
el2_lean.lean_source_vectors already returns the two parts of the source vector a_N (a_p3 and a_K); el2_pl2.py
projects only their sum. `build` below is el2_pl2.build with a_K projected as well (alpha_K); nothing else differs,
and the test file checks that a rebuilt row gives the stored row's sums back.

THE K PART NEEDS NO FITTED TAIL. D_K psi is finite at the nuclei (K does not see them), so
    k P_K(k) = A_K + D_K2/k + w_K(k),   w_K = O(k^-3/2):   no B/sqrt(k) and no C ln k/k term
(B_2 and C_2 are multiples of <delta^3(r_1) + delta^3(r_2)> with the one-electron coefficients, NOTES.md section 3;
that the K part has none is CHECKED on the rows below, not assumed: `read` prints k [k P_K - A_K] against D_K2).
With E_L2's convention (the terms A K and D ln K dropped, the cut at 1 a.u.), for one pseudostate basis
    P_K,N(k) = -(3/s) sum_n alpha_K,n beta_n/(omega_n + k),
    A_K,N = -(3/s) sum alpha_K beta,     D_K,N = (3/s) sum alpha_K beta omega,
    E_K = (4/3 pi) lim_K [int_0^K k P_K dk - A_K K - D_K2 ln K] = -(4/3 pi) (3/s) sum_n alpha_K,n beta_n omega_n ln omega_n,
a sum of the same kind as the ordinary Bethe logarithm (omega in hartree; for 2^3S every omega_n > 0).
Direct values, on the state alone (`direct`): A_K = (1/2) <d psi|K|d psi> (rule A2's rows already hold it) and
    D_K2 = sum_i <D_K^i psi|[V, d^i] psi> = (Z/2) <(K d psi) . (r_1/r_1^3 + r_2/r_2^3) psi>,
because [H, d] = [V, d] = -(d V) and d V = Z r_1/r_1^3 + Z r_2/r_2^3 (the 1/r terms cancel in d_1 + d_2).

ESTIMATOR AND u, FIXED HERE BEFORE ANY ROW OF THIS FILE EXISTS (exploratory; no published number exists for the
K part, so there is nothing to be blind to; what I know: RV1's frozen-core formula gives 9.67 with our Q_3)
  rows (el2_pl2's family "R": the dense ladder with the rung at 5 and the rungs 10240, 20480; a <= 1, c <= 1):
      W10 = S10/P6 on R    (the value's row)            --omega-s 10 --omega-p 6 --low --extra 2
      W8  = S8/P6 on R     (the state's step)           --omega-s 8  --omega-p 6 --low --extra 2
      H8  = S8/P6 on R, half-step ladder (density)      --omega-s 8  --omega-p 6 --low --extra 2 --ladder half
      V10 = S10/P7 on R    (Omega_P; only if time allows; without it term (b) is taken from P5 -> P6 at Omega_S = 8,
                            row P5 = S8/P5 on R, and the record says which)
  est(row) = -(4/3 pi) D_K2(direct, the row's state, order 10) * [sum alpha_K beta omega ln omega / sum alpha_K beta omega]
             (the ratio form: the row's own logarithmic mean with the exact strength, as for ln k_0)
  VALUE = est(W10).
  u, added linearly, every step whole and doubled:
      (a) the state:         2 |est(W10) - est(W8)|
      (b) Omega_P:           2 |est(V10) - est(W10)|, or 2 |est(W8) - est(P5)| if V10 is not built
      (c) ladder density:    2 |est(H8) - est(W8)|
      (d) the estimator:     |est(W10) - pure(W10)|, pure(row) = -(4/3 pi)(3/s) sum alpha_K beta omega ln omega
      (e) missing weight:    (4/3 pi) |D_K2(direct) - D_K,N(W10)| * ln(largest omega of W10)
      (f) quadrature:        (4/3 pi) |D_K2(order 10) - D_K2(order 8)| * |ratio(W10)|
  guards (a failure: no value): el2_pl2's checks 1, 2, 3 at rule E2c's limits (1e-9, 1e-7, 1e-7) on every row;
      |A_K,N/A_K(direct) - 1| <= 1e-3 and |D_K,N/D_K2(direct) - 1| <= 2e-2 on every row; the direct rows' norm guard 1e-8.

THE SPLIT BY THE ENERGY OF THE INTERMEDIATE STATE (RV5 section 5.3 asks for the shares above 10, 50 and 172
Z^2 hartree = 40, 200, 688 hartree). For a pseudostate row the part of E_K from states with omega_n >= w is the
partial sum of the same terms; it is a step function of w, so it is read on W10, W8 and H8 and their spread is
shown. NOT the whole of RV5's "cross part": see `read`'s note and NOTES.md section 37 (the label-resolved cross
part needs intermediate states of the other exchange symmetry, and P_L3's cross part is not in any stored row).

FROZEN-CORE NUMBER (RV1's proposal N4; a formula, not a run of this code on a product state): for a 1s core and a
distant outer electron P_K -> -(2/3) <1/r_2> <p G p>_core, hence E_K -> (8 Z/(9 pi)) Q_3 ln(Z^2 k_0/2) with
Q_3 = <4 pi delta^3(r_1)/r_2> (this state's own, exact) and ln k_0 of hydrogen 1s in Rydberg (our own, from
helium/w2/hydrogen_bethe.py). `read` prints it beside the value. The limit test itself is not done here.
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
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
import el2_lean  # noqa: E402
import el2_pl2  # noqa: E402
import parallel_build  # noqa: E402
import quadrature as qd  # noqa: E402
from bethe_log import gradient_vector  # noqa: E402
from hessian import Evaluator2  # noqa: E402
from states import solve_state  # noqa: E402

Z = 2
C2 = 4 / (3 * math.pi)
ROWS = HERE / "el2_split_rows"
CUTS_Z2 = (10, 50, 172)                    # RV5 section 5.3, in Z^2 hartree
LIMITS = {"check1": 1e-9, "check2": 1e-7, "check3": 1e-7, "AK": 1e-3, "DK": 2e-2, "norm": 1e-8}


# ------------------------------------------------------------------------------------------------
# direct values on the state alone

def direct_row(state, n=8, chunk=20000):
    """A_K = (1/2)<d psi|K|d psi> and D_K2 = (Z/2)<(K d psi).(r_1/r_1^3 + r_2/r_2^3) psi> by quadrature."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "K", "DK"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, g, _, _, _ = el2.psi_fields(ev, a1, a2, a12)
        kg = el2._k_apply(g, a1, a2, a12)
        v1, v2, _ = qd.frame(a1, a2, a12)
        field = np.einsum("ni,ni->n", kg, v1) / a1**3 + np.einsum("ni,ni->n", kg, v2) / a2**3
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["K"] += float(np.sum(ww * np.einsum("ni,ni->n", g, kg)))
        sums["DK"] += float(np.sum(ww * field * psi))
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size),
            "A_K": 0.5 * sums["K"] / norm, "D_K2": 0.5 * Z * sums["DK"] / norm,
            "norm_rel": norm / (2 * math.pi**2 * float(state.s.mid())) - 1,
            "Q3": float(state.Q3().mid()), "Q1": float(state.Q1().mid()), "E": float(state.energy.mid())}


def label_row(state, n=8, chunk=20000):
    """ADDED AFTER THE FIRST ROWS WERE SEEN (run 29; first-order values on the state alone; no value of E changes).
    The strengths of the K part by electron label. With D_K = D_K,1 + D_K,2, D_K,1 = -(1/2) K d_2 (what electron 2's
    motion adds to electron 1's current) and [H, d_b] = -(grad_b V), grad_1 V = Z r_1/r_1^3 - r/r^3, grad_2 V =
    Z r_2/r_2^3 + r/r^3 (r = r_1 - r_2; with labels the 1/r term does not cancel):
        "cross"  (RV5: emitted by one electron, absorbed by the other: D_K,1 with d_2 and D_K,2 with d_1)
            A = (1/2) sum_a <d_a psi|K|d_a psi>,          D = (1/2) sum_a <(K d_a psi).(grad_a V) psi>,
        "direct" (D_K,1 with d_1 and D_K,2 with d_2)
            A = <d_1 psi|K|d_2 psi>,                      D = (1/2) [<(K d_2 psi).(grad_1 V) psi> + <(K d_1 psi).(grad_2 V) psi>].
    The two A add up to A_K and the two D to D_K2 of `direct_row` (checked in `read` and in the tests). The sums
    over intermediate states behind these strengths run over both exchange symmetries."""
    from hessian import cartesian_derivatives
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    sums = dict.fromkeys(("norm", "A_cross", "A_direct", "D_cross", "D_direct", "D_cross_nuclear",
                          "P3_A_cross", "P3_D_cross", "P3_D_cross_nuclear", "zero_check"), 0.0)
    # The one-electron current by label (also added after the first rows; the same kind of value): D_p3,a = (1/2) d_a lap_a.
    # Its cross strength is -(1/2) <(d_1 lap_1 psi).(grad_2 V) psi> - (1 <-> 2); one integration by parts in r_1
    # (grad_1 . grad_2 V = 4 pi delta^3(r), which a triplet state does not see) gives
    #     P3_D_cross = (1/2) [<lap_1 psi (grad_2 V).d_1 psi> + <lap_2 psi (grad_1 V).d_2 psi>],
    # and the same step on A gives P3_A_cross = (1/2) <(lap_1 + lap_2) psi d_1.d_2 psi>, which is half the 'cross' of
    # el2_helium.a2_row (a check of the fields). zero_check = <psi (grad_2 V).d_1 psi> must vanish for the same reason
    # (it is -(1/2) <psi^2 grad_1.grad_2 V>): a test of this quadrature on the 1/r^2 singularity at r = 0.
    # The DIRECT strength of the one-electron current diverges at the nuclei (that is where B_2 and C_2 come from),
    # so there is no sum check for P3_D_cross: the formula rests on the two steps written here.

    def dot(x, y):
        return np.einsum("ni,ni->n", x, y)

    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a12, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, grad, hess = cartesian_derivatives(ev, "S", a1, a2, a12)
        psi, g1, g2, hess = psi[:, 0], grad[:, 0, :3], grad[:, 0, 3:], hess[:, 0]
        lap1, lap2 = np.einsum("nii->n", hess[:, :3, :3]), np.einsum("nii->n", hess[:, 3:, 3:])
        mixed = np.einsum("nii->n", hess[:, :3, 3:])
        k1, k2 = el2._k_apply(g1, a1, a2, a12), el2._k_apply(g2, a1, a2, a12)
        v1, v2, vr = qd.frame(a1, a2, a12)
        n1, n2, ee = Z * v1 / a1[:, None]**3, Z * v2 / a2[:, None]**3, vr / a12[:, None]**3
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["A_cross"] += float(np.sum(ww * 0.5 * (dot(g1, k1) + dot(g2, k2))))
        sums["A_direct"] += float(np.sum(ww * dot(g1, k2)))
        sums["D_cross"] += float(np.sum(ww * 0.5 * (dot(k1, n1 - ee) + dot(k2, n2 + ee)) * psi))
        sums["D_direct"] += float(np.sum(ww * 0.5 * (dot(k2, n1 - ee) + dot(k1, n2 + ee)) * psi))
        sums["D_cross_nuclear"] += float(np.sum(ww * 0.5 * (dot(k1, n1) + dot(k2, n2)) * psi))
        sums["P3_A_cross"] += float(np.sum(ww * 0.5 * (lap1 + lap2) * mixed))
        sums["P3_D_cross"] += float(np.sum(ww * 0.5 * (lap1 * dot(n2 + ee, g1) + lap2 * dot(n1 - ee, g2))))
        sums["P3_D_cross_nuclear"] += float(np.sum(ww * 0.5 * (lap1 * dot(n2, g1) + lap2 * dot(n1, g2))))
        sums["zero_check"] += float(np.sum(ww * psi * dot(n2 + ee, g1)))
    norm = sums["norm"]
    out = {k: v / norm for k, v in sums.items() if k != "norm"}
    out.update(omega=state.omega, order=n, points=int(r1.size),
               norm_rel=norm / (2 * math.pi**2 * float(state.s.mid())) - 1)
    return out


def labels(args):
    rows = []
    for omega in args.omegas:
        st = solve_state("2^3S", omega)
        for n in args.orders:
            row = label_row(st, n)
            rows.append(row)
            print(json.dumps(row), flush=True)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(
            {"state": "2^3S", "label": "estimates (quadrature); added after the first rows of el2_split.py were seen",
             "rows": rows}, indent=1) + "\n")


def direct(args):
    rows = []
    for omega in args.omegas:
        st = solve_state("2^3S", omega)
        for n in args.orders:
            row = direct_row(st, n)
            rows.append(row)
            print(json.dumps(row), flush=True)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "label": "estimates (quadrature)", "rows": rows},
                                                     indent=1) + "\n")


# ------------------------------------------------------------------------------------------------
# a row: el2_pl2.build with the K part of the source projected as well

def build(args):
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    ladder = (el2_pl2.LADDER_HALF if args.ladder == "half" else el2_pl2.LADDER)[:args.rungs]
    ladder = ladder + [str(5120 * 2 ** j) for j in range(1, args.extra + 1)]
    if args.low:
        ladder = ["5"] + ladder
    spectators = ("4/5", "5/2")
    pb = el2_pl2.family_basis(args.omega_p, ladder, args.amax, args.cmax, spectators, False)
    N = len(pb)
    print(f"2^3S Omega_S = {args.omega_s} (N = {len(st.basis)}), 3P basis Omega_P = {args.omega_p}, ladder {ladder[0]} to "
          f"{ladder[-1]} ({len(ladder)} rungs): N = {N}", flush=True)
    S, T, V, W = parallel_build.components_p(pb, workers=args.workers)
    H = T - 2 * V + W
    bx = gradient_vector(pb, st.basis, st.x)
    bx = [bx[i, 0] for i in range(N)]
    bxf = np.array([float(v.mid()) for v in bx])
    t1 = time.time()
    print(f"exact matrices and b: {t1 - t0:.0f} s", flush=True)
    radii = el2_pl2.steep_radii(ladder, args.reach)
    rule = el2.steep_rule(args.order, radii)
    vec = el2_lean.lean_source_vectors(st, pb, rule, workers=args.workers)
    t2 = time.time()
    print(f"a_N by quadrature (order {args.order}, {vec['points']} points): {t2 - t1:.0f} s", flush=True)
    b_err = {}
    for key in sorted({(str(f.alpha), str(f.beta)) for f in pb}, key=lambda t: (float(eval(t[0])), t[1])):
        idx = [i for i, f in enumerate(pb) if (str(f.alpha), str(f.beta)) == key]
        b_err[f"{key[0]}, {key[1]}"] = float(np.max(np.abs(vec["b"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx])))
    s = float(st.s.mid())
    omegas, (alpha, beta, beta_q, alpha_k), info = el2_pl2.spectrum(
        H, S, st.energy, [list(vec["a"]), bx, list(vec["b"]), list(vec["a_K"])])
    t3 = time.time()
    print(f"spectrum: {t3 - t2:.0f} s; lowest omega {omegas.min():.8f}, highest {omegas.max():.3e}", flush=True)
    ks = np.array(el2_pl2.KGRID)
    j_exact = 3 * np.sum(beta**2 / (omegas + ks[:, None]), axis=1) / s
    j_quad = 3 * np.sum(beta_q**2 / (omegas + ks[:, None]), axis=1) / s
    kcheck = [0.1, 100.0, 1e4]
    j_direct = el2_pl2.direct_j(H, S, st.energy, bx, kcheck, st.s)
    j_spec = [float(3 * np.sum(beta**2 / (omegas + k)) / s) for k in kcheck]
    wgt = 3 * beta**2 / s
    row = {"label": "W3 step 6, exploratory (estimates): a row of el2_pl2.py with the K part of the source apart",
           "omega_s": args.omega_s, "N_S": len(st.basis), "E": float(st.energy.mid()), "s": s,
           "omega_p": args.omega_p, "ladder": ladder, "amax": args.amax, "cmax": args.cmax, "N_P": N,
           "spectators": list(spectators), "order": args.order, "points": vec["points"], "reach": args.reach,
           "delta_sum_4pi": 2 * float(st.Q1().mid()), "Q3": float(st.Q3().mid()),
           "check1_b_quadrature_error": b_err,
           "check2_J_quadrature_b_relative": [float(x) for x in (j_quad / j_exact - 1)],
           "check3_J_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(j_spec, j_direct)],
           "trk": (2 / 3) * float(np.sum(wgt / omegas)), "sum_w": float(np.sum(wgt)),
           "closure": -3 * float(np.sum(alpha * beta)) / s,
           "closure_K": -3 * float(np.sum(alpha_k * beta)) / s,
           "spectrum_info": info,
           "seconds": {"matrices": t1 - t0, "vectors": t2 - t1, "spectrum": t3 - t2},
           "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha], "beta": [float(x) for x in beta],
           "alpha_K": [float(x) for x in alpha_k]}
    for k in ("trk", "closure", "closure_K"):
        print(f"  {k}: {row[k]}", flush=True)
    print(f"  checks 1, 2, 3: {max(b_err.values()):.1e}, {max(abs(x) for x in row['check2_J_quadrature_b_relative']):.1e}, "
          f"{max(abs(x) for x in row['check3_J_spectrum_minus_solve_relative']):.1e}", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")


# ------------------------------------------------------------------------------------------------
# reading a row

def k_sums(row):
    """The K part's sums of a row: A_K,N, D_K,N, the pure sum, the ratio (the K part's logarithmic mean)."""
    om, ak, be = (np.array(row[k]) for k in ("omegas", "alpha_K", "beta"))
    t = 3 * ak * be / row["s"]
    num = float(np.sum(t * om * np.log(om)))
    den = float(np.sum(t * om))
    return {"A_K_N": -float(np.sum(t)), "D_K_N": den, "ratio": num / den, "pure": -C2 * num,
            "omega_max": float(om.max()), "omega_min": float(om.min())}


def kp_k(row, ks):
    """k P_K,N(k) of a row."""
    om, ak, be = (np.array(row[k]) for k in ("omegas", "alpha_K", "beta"))
    ks = np.atleast_1d(np.asarray(ks, float))
    return -3 * ks * np.sum(ak * be / (om + ks[:, None]), axis=1) / row["s"]


def above(row, w, scale=1.0, part="K"):
    """The part of the pure sum from pseudostates with omega_n >= w (hartree); `scale` turns the row's own strength
    into the direct one (the ratio form). part "K": the K part; "1e": the one-electron part of the source."""
    om, a, ak, be = (np.array(row[k]) for k in ("omegas", "alpha", "alpha_K", "beta"))
    src = ak if part == "K" else a - ak
    m = om >= w
    return float(-C2 * 3 * np.sum(src[m] * be[m] * om[m] * np.log(om[m])) / row["s"] * scale)


def checks(row):
    return {"check1": max(row["check1_b_quadrature_error"].values()),
            "check2": max(abs(x) for x in row["check2_J_quadrature_b_relative"]),
            "check3": max(abs(x) for x in row["check3_J_spectrum_minus_solve_relative"])}


def own_lnk0():
    """ln k_0 of hydrogen 1s in Rydberg from our own pseudostate sum (helium/w2/hydrogen_bethe.py, its last ladder)."""
    from hydrogen_bethe import hydrogen_bethe
    r = hydrogen_bethe("1s", 1, (1, 2), (2, 1), 30, 4)
    return float(r["lnk0"].mid()), float((1 - r["D"] / r["D_exact"]).mid())


def read(args):
    direct_rows = json.loads((HERE / "el2_split_direct.json").read_text())["rows"]
    dk = {(r["omega"], r["order"]): r for r in direct_rows}
    names = {"W10": "S10_P6_low_r12", "W8": "S8_P6_low_r12", "H8": "S8_P6_low_r12_half", "V10": "S10_P7_low_r12",
             "P5": "S8_P5_low_r12"}
    rows = {k: json.loads((ROWS / f"{v}.json").read_text()) for k, v in names.items() if (ROWS / f"{v}.json").exists()}
    L = ["W3 step 6 (run 29), EXPLORATORY: the two-electron (K) part of E_L2 of helium 2^3S, apart, and its split by the",
         "energy of the intermediate states. Estimates. Nothing here changes E_L2, E_L or a verdict. Units: alpha^7 m.", ""]
    L.append("direct values on the state alone (quadrature; A_K = (1/2)<d psi|K|d psi>, D_K2 = (Z/2)<(K d psi).(d V/Z) psi>):")
    for r in direct_rows:
        L.append(f"   Omega {r['omega']:2d}, order {r['order']:2d}: A_K = {r['A_K']:.10f}   D_K2 = {r['D_K2']:.8f}   "
                 f"norm/exact - 1 = {r['norm_rel']:+.1e}")
    out = {"label": "W3 step 6, exploratory (D-007); estimates; see el2_split.py's docstring for the estimator and u",
           "rows": {}, "direct": direct_rows}
    guards = {}
    est = {}
    L += ["", "rows (the K part's sums; the last two columns are the two estimators):",
          "   row   N_P   checks 1, 2, 3              A_K,N/A_K - 1   D_K,N/D_K2 - 1     ratio       pure sum   ratio form"]
    for key, row in rows.items():
        s = k_sums(row)
        d = dk[(row["omega_s"], 10)]
        c = checks(row)
        e = -C2 * d["D_K2"] * s["ratio"]
        est[key] = e
        ra, rd = s["A_K_N"] / d["A_K"] - 1, s["D_K_N"] / d["D_K2"] - 1
        guards[key] = bool(c["check1"] <= LIMITS["check1"] and c["check2"] <= LIMITS["check2"] and c["check3"] <= LIMITS["check3"]
                           and abs(ra) <= LIMITS["AK"] and abs(rd) <= LIMITS["DK"]
                           and all(abs(r["norm_rel"]) <= LIMITS["norm"] for r in direct_rows))
        out["rows"][key] = {"file": names[key], "N_P": row["N_P"], **s, **c, "A_K_rel": ra, "D_K_rel": rd, "est": e,
                            "guards_pass": guards[key], "closure_total": row["closure"], "trk": row["trk"]}
        L.append(f"   {key:4s} {row['N_P']:5d}   {c['check1']:.1e} {c['check2']:.1e} {c['check3']:.1e}   {ra:+.3e}      {rd:+.3e}    "
                 f"{s['ratio']:.6f}   {s['pure']:.6f}   {e:.6f}")
    # the large-k form: no B/sqrt(k), no C ln k/k
    if "W10" in rows:
        row, d = rows["W10"], dk[(10, 10)]
        ks = [10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
        t = np.array(ks) * (kp_k(row, ks) - d["A_K"])
        L += ["", "the large-k form on W10: k [k P_K - A_K] must tend to D_K2 like k^-1/2 (no B/sqrt k: that would grow like sqrt k)",
              "   k        " + "".join("%12g" % k for k in ks),
              "   k[kP-A]  " + "".join("%12.5f" % v for v in t),
              "   sqrt(k) (k[kP-A] - D_K2)" + "".join("%10.4f" % v for v in (np.sqrt(ks) * (t - d["D_K2"])))]
        out["large_k"] = {"k": ks, "k_kP_minus_A": [float(v) for v in t], "D_K2": d["D_K2"]}
    # the value and u
    need = ("W10", "W8", "H8")
    if all(k in rows for k in need) and all(guards.values()):
        d10 = dk[(10, 10)]
        s10 = k_sums(rows["W10"])
        if "V10" in rows:
            ub, ub_how = 2 * abs(est["V10"] - est["W10"]), "2 |est(V10) - est(W10)|"
        elif "P5" in rows:
            ub, ub_how = 2 * abs(est["W8"] - est["P5"]), "2 |est(W8) - est(P5)| (V10 not built)"
        else:
            ub, ub_how = None, "missing"
        terms = {"(a) state, 2 |est(W10) - est(W8)|": 2 * abs(est["W10"] - est["W8"]),
                 f"(b) Omega_P, {ub_how}": ub,
                 "(c) ladder density, 2 |est(H8) - est(W8)|": 2 * abs(est["H8"] - est["W8"]),
                 "(d) estimator, |ratio form - pure sum| on W10": abs(est["W10"] - s10["pure"]),
                 "(e) missing weight, (4/3 pi) |D_K2 - D_K,N| ln(omega_max)": C2 * abs(d10["D_K2"] - s10["D_K_N"]) * math.log(s10["omega_max"]),
                 "(f) quadrature, (4/3 pi) |D_K2(10) - D_K2(8)| |ratio|": C2 * abs(d10["D_K2"] - dk[(10, 8)]["D_K2"]) * abs(s10["ratio"])}
        if ub is None:
            L += ["", "NO VALUE: term (b) has no row."]
        else:
            u = sum(terms.values())
            lnk0, dloss = own_lnk0()
            frozen = 8 * Z / (9 * math.pi) * d10["Q3"] * (lnk0 + math.log(Z * Z / 2))
            e1 = json.loads((HERE / "el2_23S_c.json").read_text())
            total = e1.get("value", e1.get("rule", {}).get("value") if isinstance(e1.get("rule"), dict) else None)
            L += ["", f"E_L2,K(2^3S) = {est['W10']:.4f}, u = {u:.4f}   (exploratory estimate; ratio form on W10; all guards pass)"]
            L += [f"   {k:62s} {v:.5f}" for k, v in terms.items()]
            L += [f"   the rest of E_L2 (one-electron current): rule E2c's E_L2 = {total} minus the K part = {total - est['W10']:.4f}"
                  if total is not None else "   rule E2c's E_L2: not read"]
            L += ["", "the frozen-core formula (RV1's N4; a formula with our own inputs, not a run of this code on a product state):",
                  f"   (8 Z/(9 pi)) Q_3 ln(Z^2 k_0/2) = {frozen:.4f}   with Q_3 = {d10['Q3']:.9f} (this state, exact) and our own "
                  f"ln k_0(1s) = {lnk0:.9f} Ry (1 - D/D_exact = {dloss:.1e})",
                  f"   E_L2,K minus the formula = {est['W10'] - frozen:+.4f}  ({(est['W10'] / frozen - 1) * 100:+.2f} %)"]
            # a reading added after the first rows were seen (it forms no value): the formula is -(4/3 pi) D ln with
            # D = -(2 Z/3) Q_3 and ln = ln(Z^2 k_0/2); ours is the same product with D_K2 and the row's ratio
            d_f, l_f = -(2 * Z / 3) * d10["Q3"], lnk0 + math.log(Z * Z / 2)
            L += [f"   in two factors: the strength D_K2 = {d10['D_K2']:.6f} against -(2 Z/3) Q_3 = {d_f:.6f} ({(d10['D_K2'] / d_f - 1) * 100:+.3f} %, "
                  f"worth {-C2 * (d10['D_K2'] - d_f) * l_f:+.4f});",
                  f"   the mean logarithm {s10['ratio']:.6f} against ln(Z^2 k_0/2) = {l_f:.6f} ({s10['ratio'] - l_f:+.6f}, "
                  f"worth {-C2 * d10['D_K2'] * (s10['ratio'] - l_f):+.4f})"]
            # a reading added after the rows were seen (no value formed): RV1's "non-contact" E_L from our own totals
            el = json.loads((HERE / "el_23S.json").read_text())["rule"]
            hep = float(json.loads((HERE / "hydrogen_el_Z2.json").read_text())["E_L"]["value"])
            rho = 2 * d10["Q1"] / 32                    # <delta> of 2^3S over that of He+(1s): 2 Q_1/(4 pi) over 8/pi
            nc = el["value"] - rho * hep
            L += ["", f"RV1's 'non-contact' E_L from our own totals: E_L(2^3S) - rho E_L(He+) = {el['value']:.4f} - {rho:.7f} x ({hep:.4f}) = {nc:+.4f}"
                  f" (u {el['u']:.4f}, rule ELa's);", f"   the K part of E_L2 is {est['W10']:.4f} of it; everything else non-contact sums to {nc - est['W10']:+.4f}"]
            # ADDENDUM (run 29, after the record was pushed; a reading of stored constants, no value formed): the same
            # subtraction on the coefficient of the logarithm, part by part. E_L's finite part holds -c_i D_i times a
            # logarithm; c_1 = c_3 = 2/3 pi, c_2 = 4/3 pi. D_1, D_3 are YPP18's formulas with our numbers (rules D1, D3).
            hp = json.loads((HERE / "hydrogen_el_Z2.json").read_text())["parts"]
            dhe = {i: float(hp[f"E_L{i}"]["constants"]["D"]) for i in (1, 2, 3)}
            dst = {1: json.loads((HERE / "el1_d1_23S.json").read_text())["rule"]["value"],
                   2: json.loads((HERE / "el2_d2_23S.json").read_text())["D2"]["value"],
                   3: json.loads((HERE / "el3_d3_23S.json").read_text())["D3"]["value"]}
            cc = {1: C2 / 2, 2: C2, 3: C2 / 2}
            ncl = {i: cc[i] * (dst[i] - rho * dhe[i]) for i in (1, 2, 3)}
            kl = C2 * d10["D_K2"]
            zq = Z * d10["Q3"] / (45 * math.pi)
            L += ["", "ADDENDUM: the non-contact coefficient of the logarithm, c_i [D_i(2^3S) - rho D_i(He+)], part by part (stored constants;",
                  "D_1 and D_3 are the paper's formulas with our numbers):",
                  f"   E_L1 {ncl[1]:+.4f}   E_L2 {ncl[2]:+.4f} (the K part {kl:+.4f}, the one-electron current {ncl[2] - kl:+.4f})   E_L3 {ncl[3]:+.4f}"
                  f"   sum {sum(ncl.values()):+.4f}",
                  f"   the K part is {kl / sum(ncl.values()):.3f} of the sum; the three other pieces sum to {sum(ncl.values()) - kl:+.4f}",
                  f"   for a frozen core: the K part's formula -(40/(45 pi)) Z Q_3 = {-40 * zq:+.4f}; RV5's model, -(44/(45 pi)) Z Q_3 = {-44 * zq:+.4f}"]
            out["value"] = {"E_L2_K": est["W10"], "u": u, "terms": terms, "frozen_core_formula": frozen, "lnk0_own": lnk0,
                            "Q3": d10["Q3"], "E_L2_rule_E2c": total, "non_contact_E_L": nc, "rho": rho,
                            "non_contact_log": {"E_L1": ncl[1], "E_L2": ncl[2], "E_L3": ncl[3], "K": kl,
                                                "sum": sum(ncl.values()), "frozen_K": -40 * zq, "model": -44 * zq}}
    else:
        L += ["", f"NO VALUE: rows present {sorted(rows)}, guards {guards}"]
    # the split
    model = json.loads((ROOT / "reviews/RV5/rv5_overlap.json").read_text())["2^3S"]["EL_cross_by_w"]
    mtot = sum(b["EL_cross"] for b in model)
    L += ["", "the split by the energy of the intermediate state (the part from pseudostates with omega_n >= w; ratio form:",
          "the row's partial sum times D_K2(direct)/D_K,N; w in Z^2 hartree, RV5 section 5.3's thresholds):",
          "   w (Z^2 hartree)      " + "".join(f"{k:>12s}" for k in rows) + "   share on W10   RV5's model: above w, share, above w x 10/11"]
    out["split"] = {}
    for cz in (0,) + CUTS_Z2 + (1000, 10000):
        vals = {}
        for key, row in rows.items():
            s = k_sums(row)
            vals[key] = above(row, cz * Z * Z, dk[(row["omega_s"], 10)]["D_K2"] / s["D_K_N"])
        mab = sum(b["EL_cross"] for b in model if b["lo"] >= cz)
        known = any(b["lo"] == cz for b in model)
        share = vals["W10"] / est["W10"] if "W10" in vals else float("nan")
        L.append(f"   {cz:8g}             " + "".join(f"{vals[k]:12.4f}" for k in rows) + f"   {share:8.1%}       "
                 + (f"{mab:+8.4f}  {mab / mtot:6.1%}  {mab * 10 / 11:+8.4f}" if known else "       -"))
        out["split"][str(cz)] = {"rows": vals, "share_W10": share, "model_above": mab if known else None,
                                 "model_share": mab / mtot if known else None,
                                 "model_above_times_10_11": mab * 10 / 11 if known else None}
    L += ["   (added after the rows were started, a reading only: RV5's model has the coefficient (44/(45 pi)) Z Q_3 for its cross part of",
          "    E_L; the frozen-core formula of the K part has (8/(9 pi)) Z Q_3 = (40/(45 pi)) Z Q_3. So in the model the K part of E_L2 is",
          f"    10/11 of the cross part: model total x 10/11 = {mtot * 10 / 11:.4f}, to be compared with the formula's number above.)"]
    out["model_total"] = mtot
    L += ["", "how many pseudostates carry it (W10): " + ", ".join(
        f"{int(np.sum((np.array(rows['W10']['omegas']) >= a * 4) & (np.array(rows['W10']['omegas']) < b * 4)))} in [{a}, {b})"
        for a, b in ((0, 10), (10, 50), (50, 172), (172, 1000), (1000, 1e4), (1e4, 1e99))) + " Z^2 hartree"] if "W10" in rows else []
    lab = HERE / "el2_split_labels.json"
    if lab.exists():
        lrows = json.loads(lab.read_text())["rows"]
        out["labels"] = lrows
        L += ["", "the K part's strengths by electron label (first-order values on the state alone; added after the first rows were seen;",
              "'cross' = emitted by one electron, absorbed by the other; sums over intermediate states of both exchange symmetries):",
              "   Omega order    A cross      A direct     sum - A_K     D cross       D direct     sum - D_K2    D cross/D_K2   norm"]
        for r in lrows:
            d = dk[(r["omega"], r["order"])]
            L.append(f"   {r['omega']:4d} {r['order']:4d}   {r['A_cross']:.8f}  {r['A_direct']:+.8f}  {r['A_cross'] + r['A_direct'] - d['A_K']:+.1e}   "
                     f"{r['D_cross']:.7f}  {r['D_direct']:+.7f}  {r['D_cross'] + r['D_direct'] - d['D_K2']:+.1e}   {r['D_cross'] / d['D_K2']:.6f}   {r['norm_rel']:+.1e}")
        if lrows and "P3_D_cross" in lrows[0]:
            L += ["", "the one-electron current's cross strength (same kind of value; the direct one diverges at the nuclei, so no sum check):",
                  "   Omega order   A cross (= rule A2's 'cross'/2)   D cross      of which nuclear   D cross/D_K2   zero check"]
            for r in lrows:
                d = dk[(r["omega"], r["order"])]
                L.append(f"   {r['omega']:4d} {r['order']:4d}   {r['P3_A_cross']:+.9f}                  {r['P3_D_cross']:+.7f}   {r['P3_D_cross_nuclear']:+.7f}       "
                         f"{r['P3_D_cross'] / d['D_K2']:+.6f}     {r['zero_check']:+.1e}")
    L += ["", "NOTE. This is the K part of E_L2 (RV1's 'two-electron part of E_L2'), all of it. RV5's 'cross part of E_L'",
          "(photon emitted by one electron, absorbed by the other) is a different split: with labels, D_1 = (1/2) d_1 lap_1 - (1/2) K d_2,",
          "and the cross part is <D_1 G d_2> + <D_2 G d_1>. On an antisymmetric state <Phi|d_1 psi> = <Phi|d_2 psi> for every",
          "antisymmetric Phi, so the stored rows cannot tell the two labels apart: the cross part needs G on the functions of the",
          "other exchange symmetry as well, and for P_L3 too. Not done (NOTES.md section 37). For a frozen 1s core and a distant,",
          "slow outer electron both splits tend to the same term, the formula above."]
    text = "\n".join(L) + "\n"
    print(text)
    if args.text:
        pathlib.Path(args.text).write_text(text)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("direct")
    d.add_argument("--omegas", type=int, nargs="+", default=[8, 10])
    d.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    d.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=8)
    b.add_argument("--omega-p", type=int, default=4)
    b.add_argument("--rungs", type=int, default=99)
    b.add_argument("--ladder", choices=("dense", "half"), default="dense")
    b.add_argument("--extra", type=int, default=0)
    b.add_argument("--low", action="store_true")
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cmax", type=int, default=1)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--reach", type=float, default=64.0)
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--out")
    lb = sub.add_parser("labels")
    lb.add_argument("--omegas", type=int, nargs="+", default=[8, 10])
    lb.add_argument("--orders", type=int, nargs="+", default=[8, 10])
    lb.add_argument("--out")
    r = sub.add_parser("read")
    r.add_argument("--out")
    r.add_argument("--text")
    args = ap.parse_args()
    {"direct": direct, "build": build, "read": read, "labels": labels}[args.cmd](args)


if __name__ == "__main__":
    main()
