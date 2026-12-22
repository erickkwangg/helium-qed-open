#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L3), run 6: the response of E_L3 from one 3P basis and one 3D basis.
Every number from this file is an **estimate**. `build` rows are convergence data: this script forms no value of
E_L3 (a rule in el3_rule.py does, from these rows) and compares nothing with a published number.

    python helium/w3/el3_pl3.py build --omega-s 8 --omega-p 4 --omega-d 4 --out helium/w3/el3_pl3_rows/S8_P4_D4.json

WHAT IS COMPUTED (NOTES.md 13e; el3_a3.py's docstring has the definitions and the SymPy check of the commutators).
With the real sources of P_L3 (YPP18 = arXiv:1808.00806v3, label `eq:PL3c`; L^2 psi = 0 for an S state)
    t^ij = [sum_a r_a^j d_a^i psi]^(2),   w^j = sum_a (2 r_a^2 d_a^j - r_a^j r_a.d_a) psi,   d^j = sum_a d_a^j psi,
    k P_L3(k) = (k^3/10) [3 <t|G|t> - 2 <w|G|d>],        G(k) = 1/(E - H - k),
and the operator identity G = -1/k + (H - E)/k^2 + (H - E) G (H - E)/k^2 (X = H - E: -1/(X + k) = -1/k + X/k^2
- X^2/(k^2 (X + k))), the commutators S = (H - E) t, u = (H - E) w, v = (H - E) d give
    k P_L3(k) = G_3 k^2 + F_3 k + kPt(k),     kPt(k) = (k/10) [3 <S|G|S> - 2 <u|G|v>]  ->  A_3  (k -> oo),
    E_L3 = (2/3 pi) lim_K { int_0^K kPt dk - [A_3 K + 2 B_3 sqrt K + (C_3/2) ln^2 K + D_3 ln K] }.
So E_L3 is computed like E_L2 (el2_pl2.py), with no subtraction of the k^2 and k terms: rule G3's u of 1.9e-8
would be multiplied by K^3/3.

TWO CHANNELS. S is a symmetric traceless tensor (3D^e intermediate states); u and v are vectors (3P^o).
- 3P: the family of el2_pl2.py (`family_basis`), exact matrices (parallel_build), the vectors
  a_f = (1/3) <Phi_N,i| f^i> / (2 pi^2) for f = u, v, w, d by quadrature, and the exact d vector (bethe_log):
      <u|G|v> = -(3/s) sum_n alpha^u_n alpha^v_n / (omega_n + k).
- 3D: functions Phi^ij = T_X^ij phi - T_Xbar^ij phi~ (de_states.py; kinds '11': T(r1, r1), '12': T(r1, r2)),
  exact matrices summed over all nine ij (de_states.build_components_de, here on several cores), the vectors
  s_N = sum_ij <Phi_N^ij| S^ij> / (2 pi^2) and the same for t, by quadrature: T(a, b):M = a.M.b for a symmetric
  traceless M, so  s_N = sum_points w [phi (r1.M.r1) - phi~ (r2.M.r2)]  (kind '11'),  [phi - phi~] (r1.M.r2)  ('12'):
      <S|G|S> = -(1/s) sum_m sigma_m^2 / (omega_m + k).
  The 3D family mirrors the 3P one: kinds '11' with (5/2, 4/5) and (4/5, 5/2) and kind '12' with (5/2, 4/5) to
  Omega_D; for each kappa of the ladder the kind '11' pairs (kappa, 4/5), (kappa, 5/2) with a <= 1, c <= 1 and
  a + b + c <= Omega_D - 1 (the d wave on the steep electron).
Stored per row: the pseudostate energies of both channels and the weights W_n with kPt(k) = k sum_n W_n/(omega_n + k):
    W_n = +(6/(10 s)) alpha^u_n alpha^v_n  (3P),      W_m = -(3/(10 s)) sigma_m^2  (3D).

BUILT-IN CHECKS OF EVERY ROW (printed, stored)
 1. the d vector by the same quadrature against the exact one (3P; the only vector with an exact value);
 2. noise: the dipole response J(k) with the quadrature d vector in place of the exact one, on the k grid (3P);
 3. the double-precision spectrum against 512-bit linear solves at three k: J(k) (3P), and s^T [H - E + k]^-1 s (3D);
 4. closures, which tend to this state's own constants (rules G3, F3, A3; el3_a3_23S.json has them per Omega):
      G_3 <- -(1/10) [(3/s) sum tau^2 - (6/s) sum alpha^w beta^d],   F_3 <- (1/10) [(3/s) sum tau sigma - (6/s) sum alpha^w alpha^v],
      A_3 <- -(1/10) [(3/s) sum sigma^2 - (6/s) sum alpha^u alpha^v]  (slowly: the weights fall like omega^-3/2).
    They test the normalization of both channels, the factors 3 and -2 and every sign at once;
 5. the identity S = (H - E) t state by state: sigma_m against omega_m tau_m, alpha^u_n against omega_n alpha^w_n and
    alpha^v_n against omega_n beta^d_n, for the lowest pseudostates (exact only for a complete basis and an exact
    psi), and the direct form (k^3/10)[3 <t|G|t> - 2 <w|G|d>] - G_3 k^2 - F_3 k against kPt at small k.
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
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import el2_helium as el2  # noqa: E402
import el2_pl2  # noqa: E402
import el3_a3  # noqa: E402
import parallel_build  # noqa: E402
import quadrature as qd  # noqa: E402
from bethe_log import gradient_vector  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from states import solve_state  # noqa: E402

KGRID = el2_pl2.KGRID
PVEC = ("u", "v", "w", "d")
DVEC = ("S", "t")


def d_family(omega_d, ladder, amax=1, cmax=1, spectators=("4/5", "5/2"), xchannel=False, rung_omega=None, bulk44=None,
             xrungs=None):
    """The 3D family of the docstring, a list of (kind, Primitive). xchannel: also the steep pairs in the other
    order (the d wave on the electron that is not steep) and kind '12' on the rungs (a p wave on each).
    rung_omega (exploratory, after rule E3a's outcome): the rungs as at this Omega_D, the bulk sets at omega_d.
    bulk44 (run 7): also the bulk sets of the state's second exponent pair, kinds '11' and '12' with (4, 4), to this
    Omega. The 2^3S state is a double basis, (5/2, 4/5) and (4, 4) (states.STATE_SETUPS), so the smooth part of the
    source S has terms with exp(-4 r1 - 4 r2), which the sets above reach only through high powers.
    xrungs (run 7): the other channels of `xchannel` only on the first `xrungs` rungs (the lowest exponents)."""
    fs = de.de_set(omega_d, "5/2", "4/5", "11") + de.de_set(omega_d, "4/5", "5/2", "11") + de.de_set(omega_d, "5/2", "4/5", "12")
    if bulk44 is not None:
        fs += de.de_set(bulk44, "4", "4", "11") + de.de_set(bulk44, "4", "4", "12")
    top = (rung_omega or omega_d) - 1
    for n, kap in enumerate(ladder):
        for other in spectators:
            fs += [(k, f) for k, f in de.de_set(top, kap, other, "11") if f.a <= amax and f.c <= cmax]
            if xrungs is not None and n >= xrungs:
                continue
            # after rule E3a's outcome (exploratory): xchannel may also be "11" or "12", one of the two parts alone
            if xchannel and xchannel != "12":
                fs += [(k, f) for k, f in de.de_set(top, other, kap, "11") if f.b <= amax and f.c <= cmax]
            if xchannel and xchannel != "11":
                fs += [(k, f) for k, f in de.de_set(top, kap, other, "12") if f.a <= amax and f.c <= cmax]
    return fs


# ------------------------------------------------------------------------------------------------
# exact 3D matrices on several cores (the entries are de_states.build_components_de's, sigma = -1)
_D = {}


def _rows_d(span):
    basis, el = _D["basis"], _D["el"]
    el.tables.clear()
    out = []
    for i in range(*span):
        X, f = basis[i]
        row = []
        for j in range(i, len(basis)):
            Y, g = basis[j]
            dd = el.pair(X, f, Y, g)
            ee = el.pair(X, f, de.SWAPPED[Y], g.swapped())
            row.append(tuple((int((x - y).p), int((x - y).q)) for x, y in zip(dd, ee)))
        out.append((i, row))
    return out


def components_d(basis, workers=1):
    """(S, T, V, W) as fmpq_mat, equal to de_states.build_components_de(basis, sigma=-1)."""
    _D.clear()
    _D.update(basis=basis, el=de._DeElements(max(f.a + f.b + f.c for _, f in basis)))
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
# the source vectors by quadrature
def point_fields(ev, r1, r2, r):
    """At the points: the six contractions of the vectors u, v, w, d with r1 and r2 (n, 4), (n, 4), and of the
    tensors S, t with (r1, r1), (r2, r2), (r1, r2): (n, 2) each. Fields of el3_a3.pieces (tested against SymPy)."""
    psi, grad, hess = cartesian_derivatives(ev, "S", r1, r2, r)
    psi, grad, hess = psi[:, 0], grad[:, 0], hess[:, 0]
    x1, x2, _ = qd.frame(r1, r2, r)
    t, S, w, u, d, v = el3_a3.pieces(psi, grad, hess, x1, x2, *el3_a3.potential_gradients(x1, x2))
    vecs = {"u": u, "v": v, "w": w, "d": d}
    p1 = np.stack([np.einsum("ni,ni->n", x1, vecs[k]) for k in PVEC], axis=1)
    p2 = np.stack([np.einsum("ni,ni->n", x2, vecs[k]) for k in PVEC], axis=1)
    tens = {"S": S, "t": t}
    c11 = np.stack([np.einsum("ni,nij,nj->n", x1, tens[k], x1) for k in DVEC], axis=1)
    c22 = np.stack([np.einsum("ni,nij,nj->n", x2, tens[k], x2) for k in DVEC], axis=1)
    c12 = np.stack([np.einsum("ni,nij,nj->n", x1, tens[k], x2) for k in DVEC], axis=1)
    return p1, p2, c11, c22, c12


def _arrays(prims):
    a = np.array([f.a for f in prims], float)
    b = np.array([f.b for f in prims], float)
    c = np.array([f.c for f in prims], float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in prims])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in prims])
    return a, b, c, al, be


def _phi(arrays, r1, r2, r):
    a, b, c, al, be = arrays
    l1, l2, lr = np.log(r1)[:, None], np.log(r2)[:, None], np.log(r)[:, None]
    R1, R2 = r1[:, None], r2[:, None]
    return (np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2),          # phi
            np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1))          # phi with the electrons swapped


_W = {}


def _worker(span):
    ev, pa, da, is11, rule, chunk = (_W[k] for k in ("ev", "pa", "da", "is11", "rule", "chunk"))
    r1, r2, r, w = rule
    outp = np.zeros((pa[0].size, len(PVEC))) if pa is not None else None
    outd = np.zeros((da[0].size, len(DVEC))) if da is not None else None
    for s in range(span[0], span[1], chunk):
        sl = slice(s, min(s + chunk, span[1]))
        p1, p2, c11, c22, c12 = point_fields(ev, r1[sl], r2[sl], r[sl])
        ww = w[sl][:, None]
        if pa is not None:
            P, Q = _phi(pa, r1[sl], r2[sl], r[sl])
            outp += P.T @ (ww * p1) - Q.T @ (ww * p2)
        if da is not None:
            P, Q = _phi(da, r1[sl], r2[sl], r[sl])
            o11 = P.T @ (ww * c11) - Q.T @ (ww * c22)
            o12 = (P - Q).T @ (ww * c12)
            outd += np.where(is11[:, None], o11, o12)
    return outp, outd


def source_vectors(state, p_basis, d_basis, rule, chunk=2000, workers=1):
    """{'u', 'v', 'w', 'd'}: (1/3) <Phi_N,i| f^i> / (2 pi^2) over the 3P functions; {'S', 't'}:
    sum_ij <Phi_N^ij| M^ij> / (2 pi^2) over the 3D functions. Either basis may be None."""
    r1, r2, r, w = rule[:4]
    _W.update(ev=Evaluator2(state.float_coefficients()), rule=(r1, r2, r, w), chunk=chunk,
              pa=_arrays(p_basis) if p_basis else None,
              da=_arrays([f for _, f in d_basis]) if d_basis else None,
              is11=np.array([k == "11" for k, _ in d_basis]) if d_basis else None)
    n = r1.size
    if workers <= 1:
        parts = [_worker((0, n))]
    else:
        edges = np.linspace(0, n, 4 * workers + 1).astype(int)
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])])
    out = {"points": int(n)}
    if p_basis:
        tot = sum(p for p, _ in parts) / (3 * 2 * math.pi**2)
        out.update({k: tot[:, i] for i, k in enumerate(PVEC)})
    if d_basis:
        tot = sum(q for _, q in parts) / (2 * math.pi**2)
        out.update({k: tot[:, i] for i, k in enumerate(DVEC)})
    return out


def direct_form(H, S, E, vec, ks, prec=512):
    """vec^T [H - (E - k) S]^-1 vec by a linear solve in arb (check 3 for the 3D channel)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa, Ha, bm = flint.arb_mat(S), flint.arb_mat(H), el2_pl2._col(list(vec))
        return [float((bm.transpose() * (Ha - Sa * (E - flint.arb(k))).solve(bm, algorithm="approx"))[0, 0].mid()) for k in ks]
    finally:
        flint.ctx.prec = old


def build(args):
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    ladder = el2_pl2.LADDER[:args.rungs] + [str(5120 * 2 ** j) for j in range(1, args.extra + 1)]
    if args.low:
        ladder = ["5"] + ladder
    if args.ladder == "half":
        ladder = sorted(set(ladder) | set(el2_pl2.LADDER_HALF), key=lambda k: float(eval(k)))
    pb = (el2_pl2.family_basis(args.omega_p, ladder, args.amax, args.cmax, xchannel=args.xchannel, bulk44=args.bulk44_p)
          if args.omega_p else None)
    db = (d_family(args.omega_d, ladder, args.amax, args.cmax, xchannel=args.xpart or args.xchannel, rung_omega=args.rung_omega,
                   bulk44=args.bulk44, xrungs=args.xrungs,
                   spectators=("4/5", "5/2", "4") if args.spectator4 else ("4/5", "5/2"))
          if args.omega_d else None)
    s = float(st.s.mid())
    print(f"2^3S Omega_S = {args.omega_s} (N = {len(st.basis)}); ladder {ladder[0]} to {ladder[-1]} ({len(ladder)} rungs), "
          f"a <= {args.amax}, c <= {args.cmax}; 3P Omega_P = {args.omega_p}: N = {len(pb) if pb else 0}; "
          f"3D Omega_D = {args.omega_d}: N = {len(db) if db else 0}", flush=True)
    row = {"label": "convergence data (estimates); no value of E_L3",
           "omega_s": args.omega_s, "N_S": len(st.basis), "E": float(st.energy.mid()), "s": s,
           "omega_p": args.omega_p, "omega_d": args.omega_d, "ladder": ladder, "amax": args.amax, "cmax": args.cmax,
           "xchannel": bool(args.xchannel), "xpart": args.xpart, "rung_omega": args.rung_omega, "bulk44": args.bulk44, "bulk44_p": args.bulk44_p, "xrungs": args.xrungs, "spectator4": bool(args.spectator4),
           "order": args.order, "reach": args.reach,
           "N_P": len(pb) if pb else 0, "N_D": len(db) if db else 0,
           "delta_sum_4pi": 2 * float(st.Q1().mid()), "kgrid": KGRID, "seconds": {}}
    rule = el2.steep_rule(args.order, el2_pl2.steep_radii(ladder, args.reach))
    vec = source_vectors(st, pb, db, rule, workers=args.workers)
    row["points"] = vec["points"]
    t1 = time.time()
    row["seconds"]["vectors"] = t1 - t0
    print(f"source vectors by quadrature (order {args.order}, {vec['points']} points): {t1 - t0:.0f} s", flush=True)
    ks = np.array(KGRID)
    kcheck = [0.1, 100.0, 1e4]
    low = {}
    if pb:
        S, T, V, W = parallel_build.components_p(pb, workers=args.workers)
        H = T - 2 * V + W
        bx = gradient_vector(pb, st.basis, st.x)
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
        low["P"] = {"omega": [float(x) for x in om[:n5]],
                    "alpha_u_over_omega_alpha_w": [float(au[i] / (om[i] * aw[i])) for i in range(n5)],
                    "alpha_v_over_omega_beta_d": [float(av[i] / (om[i] * be[i])) for i in range(n5)]}
        row.update({"check1_d_quadrature_error": b_err,
                    "check2_J_quadrature_d_relative": [float(x) for x in (j_quad / j_exact - 1)],
                    "check3_P_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(j_spec, j_direct)],
                    "trk": (2 / 3) * float(np.sum(3 * be**2 / s / om)), "spectrum_info_P": info,
                    "omegas_P": [float(x) for x in om], "alpha_u": [float(x) for x in au], "alpha_v": [float(x) for x in av],
                    "alpha_w": [float(x) for x in aw], "beta_d": [float(x) for x in be]})
        t2 = time.time()
        row["seconds"]["P"] = t2 - t1
        print(f"3P channel: {t2 - t1:.0f} s; lowest omega {om.min():.8f}, highest {om.max():.3e}", flush=True)
    t2 = time.time()
    if db:
        S, T, V, W = components_d(db, workers=args.workers)
        H = T - 2 * V + W
        om, (sg, ta), info = el2_pl2.spectrum(H, S, st.energy, [list(vec["S"]), list(vec["t"])])
        d_direct = direct_form(H, S, st.energy, vec["S"], kcheck)
        d_spec = [float(np.sum(sg**2 / (om + k))) for k in kcheck]
        n5 = min(5, om.size)
        low["D"] = {"omega": [float(x) for x in om[:n5]],
                    "sigma_over_omega_tau": [float(sg[i] / (om[i] * ta[i])) for i in range(n5)]}
        row.update({"check3_D_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(d_spec, d_direct)],
                    "spectrum_info_D": info,
                    "omegas_D": [float(x) for x in om], "sigma": [float(x) for x in sg], "tau": [float(x) for x in ta]})
        t3 = time.time()
        row["seconds"]["D"] = t3 - t2
        print(f"3D channel: {t3 - t2:.0f} s; lowest omega {om.min():.8f}, highest {om.max():.3e}", flush=True)
    row["check5_lowest_states"] = low
    if pb and db:
        row.update(closures(row))
    for k in ("check1_d_quadrature_error", "check2_J_quadrature_d_relative", "check3_P_spectrum_minus_solve_relative",
              "check3_D_spectrum_minus_solve_relative", "trk", "closure_G3", "closure_F3", "closure_A3", "check5_lowest_states"):
        if k in row:
            print(f"  {k}: {row[k]}", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")


def _arr(row, *keys):
    return (np.array(row[k]) for k in keys)


def closures(row):
    """Check 4: the three closures of a row that holds both channels."""
    s = row["s"]
    au, av, aw, be = _arr(row, "alpha_u", "alpha_v", "alpha_w", "beta_d")
    sg, ta = _arr(row, "sigma", "tau")
    return {"closure_G3": float(-(3 * np.sum(ta**2) - 6 * np.sum(aw * be)) / (10 * s)),
            "closure_F3": float((3 * np.sum(ta * sg) - 6 * np.sum(aw * av)) / (10 * s)),
            "closure_A3": float(-(3 * np.sum(sg**2) - 6 * np.sum(au * av)) / (10 * s))}


def weights(prow, drow=None):
    """(omega_n, W_n) with kPt(k) = k sum_n W_n/(omega_n + k), from the 3P channel of `prow` and the 3D channel of
    `drow` (default: the same row). The two rows must share the state (Omega_S)."""
    drow = prow if drow is None else drow
    if prow["omega_s"] != drow["omega_s"]:
        raise ValueError("the two channels belong to different states")
    s = prow["s"]
    omp, au, av = _arr(prow, "omegas_P", "alpha_u", "alpha_v")
    omd, sg = _arr(drow, "omegas_D", "sigma")
    return np.concatenate([omp, omd]), np.concatenate([6 * au * av, -3 * sg**2]) / (10 * s)


def kpt(om, W, ks):
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(W / (om + ks[:, None]), axis=1)


def low_integral(om, W, K):
    """int_0^K kPt dk in closed form."""
    return float(np.sum(W * (K - om * np.log1p(K / om))))


def direct_kpt(row, ks, g3, f3):
    """Check 5: (k^3/10) [3 <t|G|t> - 2 <w|G|d>] - G_3 k^2 - F_3 k from the same row (loses digits as k grows)."""
    s = row["s"]
    omp, aw, be = _arr(row, "omegas_P", "alpha_w", "beta_d")
    omd, ta = _arr(row, "omegas_D", "tau")
    ks = np.atleast_1d(np.asarray(ks, float))
    full = ks**3 * (-3 * np.sum(ta**2 / (omd + ks[:, None]), axis=1) + 6 * np.sum(aw * be / (omp + ks[:, None]), axis=1)) / (10 * s)
    return full - g3 * ks**2 - f3 * ks


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=8)
    b.add_argument("--omega-p", type=int, default=4, help="0: no 3P channel in this row")
    b.add_argument("--omega-d", type=int, default=4, help="0: no 3D channel in this row")
    b.add_argument("--rungs", type=int, default=99)
    b.add_argument("--extra", type=int, default=2, help="rungs above 5120, each twice the last (default: to 20480)")
    b.add_argument("--low", action="store_true", default=True, help="the rung at 5 (run 4's repair; default on)")
    b.add_argument("--no-low", dest="low", action="store_false")
    b.add_argument("--ladder", choices=("dense", "half"), default="dense")
    b.add_argument("--xchannel", action="store_true")
    b.add_argument("--xpart", choices=("11", "12"), help="3D family: only one part of --xchannel (exploratory, after rule E3a)")
    b.add_argument("--rung-omega", type=int, help="3D family: the rungs as at this Omega_D (exploratory, after rule E3a)")
    b.add_argument("--bulk44", type=int, help="3D family: also the bulk sets with the state's second exponent pair (4, 4), to this Omega (run 7)")
    b.add_argument("--spectator4", action="store_true", help="3D family: a third spectator exponent, 4, on the rungs (run 7)")
    b.add_argument("--xrungs", type=int, help="3D family: --xchannel only on the first XRUNGS rungs (run 7)")
    b.add_argument("--bulk44-p", type=int, help="3P family: also the bulk set with the pair (4, 4), to this Omega (run 7)")
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cmax", type=int, default=1)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--reach", type=float, default=64.0)
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--out")
    args = ap.parse_args()
    build(args)


if __name__ == "__main__":
    main()
