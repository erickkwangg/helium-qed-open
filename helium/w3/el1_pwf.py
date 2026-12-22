#!/usr/bin/env python3
"""W3 (E_L1), run 9 (2026-12-22): P_pwf(k), the perturbed-wave-function half of the response of E_L1, for
helium 2^3S, from one S basis and one 3P basis. Every number from this file is an **estimate**. Its rows are
TRIAL rows (diagnostics): no rule exists yet, this script forms NO value of E_L1 and compares nothing with a
published number. The other half, P_ver, is not here (NOTES.md section 17).

    python helium/w3/el1_pwf.py check                                    # the one-electron identity (SymPy)
    python helium/w3/el1_pwf.py build --omega-s 6 --omega-p 4 --out helium/w3/el1_pwf_rows/S6_P4.json

DEFINITIONS (YPP18 = arXiv:1808.00806v3, bethe_rel_v4.tex, lines 360-384). P_L1 = P_pwf + P_ver,
    P_pwf(k) = 2 <H_A G' P G(k) P> - 2 <(Q_Y - <Q_Y>) P G(k) P>,      G' = 1/(E - H)',  G(k) = 1/(E - H - k),
with H_A the regularized Breit operator of el1_a1.py (R3's H'_A) and Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r).
For a real state this is one mixed dipole response,
    P_pwf(k) = 2 <eta| P G(k) P |psi>,        eta = G' H_A psi - (Q_Y - <Q_Y>) psi.
The perturbed function G' H_A psi holds -(Z^2/2) ln r1 psi at a nucleus. As in R3's E'_A and in el1_a1.py, the
logarithm is taken off in closed form: with Q_L = (Z^2/2)(ln r1 + ln r2), g = (H - E) Q_L psi and
ft = (H_A - <H_A>) psi - g (no 1/r1^2 term),
    G' H_A psi = chi_ft - (Q_L - <Q_L>) psi,   chi_ft = G' ft   (smooth; expanded in the state's own basis),
    eta = chi_ft - (Q - <Q>) psi,              Q = Q_L + Q_Y.
`one_electron_eta` checks this exactly on the hydrogen-like 1s state (SymPy): there ft = 0, and
-2 <eta|P^2 psi> = -2 Z^4 = A_1 of 1s (run 1's exact value, P-133).

METHOD. S basis {Phi_n} (the state's own), 3P basis {Phi_N} (el2_pl2.family_basis, run 7's options).
- chi_ft: the vectors <Phi_n|H_A psi> and <Phi_n|g> by R3's `ea_prime.vectors_regularized` (double-precision
  quadrature on `ea_prime.log_rule`), then c = (E S - H)'^-1 (b - gv) in 512-bit arb (`el1_d1.solve_rhs`).
- The source vector over the 3P basis, a_N = (1/3) <Phi_N,i| d^i eta>/(2 pi^2), d = grad_1 + grad_2:
      a_N = [G c]_N  -  q_N  +  <Q> b_N,
  G the exact S-P gradient matrix (bethe_log.gradient_matrix; b = G x is the exact dipole vector), and
  q_N = (1/3) <Phi_N,i| d^i (Q psi)>/(2 pi^2) by quadrature on el2_helium.steep_rule (`q_source_vectors`), with
      d (Q psi) = Q d psi + psi [(Z^2/2)(r1/r1^2 + r2/r2^2) + (Z/4)(r1/r1^3 + r2/r2^3)]      (vectors r1, r2;
  the 1/r term of Q_Y has no gradient under d). <Q_L> from R3's sums, <Q_Y> from the exact matrices.
- Pseudostates of the 3P basis as in el2_pl2.py (`spectrum`):
      P_pwf(k) = -(6/s) sum_n alpha_n beta_n/(omega_n + k),      k P_pwf -> -(6/s) sum alpha beta  (closure).

BUILT-IN CHECKS of a row (printed, stored; none looks at a published number):
 1. b_N by the steep quadrature against the exact b_N (el2_pl2's check 1);
 2. the closure -(6/s) sum alpha beta against this state's own A_1 of rule A1's rows (el1_a1_23S.json; a
    complete 3P basis gives A_1 of the same S basis up to the quadrature). It tests eta, every sign and factor;
 3. <H_A> = x.b/s against R3's E^(4) (eq_23S.json), <psi|g> = 0, the quadrature norm, <chi_ft|psi> = 0;
 4. the Thomas-Reiche-Kuhn sum of the 3P basis, (2/3) sum w/omega = 2.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2.0
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]


def one_electron_eta(charge):
    """SymPy, exact, hydrogen-like 1s: (ft/psi, -2 <eta|P^2 psi>, <eta|psi>) with eta of the docstring.
    Must be (0, -2 Z^4, 0)."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    Zs = sp.Integer(charge)
    psi = sp.exp(-Zs * r)
    E, V = -Zs**2 / 2, -Zs / r
    lap = lambda f: sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r                     # noqa: E731
    integ = lambda f: sp.integrate(sp.expand(f) * 4 * sp.pi * r**2, (r, 0, sp.oo))    # noqa: E731
    norm = integ(psi**2)
    avg = lambda f: sp.simplify(integ(f) / norm)                                 # noqa: E731
    hA = -sp.Rational(1, 2) * (E - V)**2 * psi - (Zs / 4) * sp.diff(psi, r) / r**2
    QL = Zs**2 / 2 * sp.log(r)
    QY = -Zs / (4 * r)
    g = -lap(QL) * psi / 2 - sp.diff(QL, r) * sp.diff(psi, r)                    # (H - E) Q_L psi
    ft = sp.simplify((hA - avg(psi * hA) * psi - g) / psi)
    Q = QL + QY
    eta = -(Q - avg(Q * psi**2)) * psi                                            # chi_ft = 0 because ft = 0
    p2psi = -lap(psi)
    return ft, sp.simplify(-2 * avg(eta * p2psi)), sp.simplify(avg(eta * psi))


def q_point_fields(psi, g, r1, r2, r, v1, v2, charge=Z):
    """Q = Q_L + Q_Y and the two contractions r1 . d(Q psi), r2 . d(Q psi) at the points.
    psi (n,), g = (grad_1 + grad_2) psi (n, 3), v1, v2 the position vectors (n, 3)."""
    lam = charge**2 / 2
    t = (r1**2 + r2**2 - r**2) / 2                                               # r1 . r2
    Q = lam * (np.log(r1) + np.log(r2)) - (charge / 4) * (1 / r1 + 1 / r2) + 1 / (2 * r)
    e1 = lam * (1 + t / r2**2) + (charge / 4) * (1 / r1 + t / r2**3)             # r1 . dQ
    e2 = lam * (t / r1**2 + 1) + (charge / 4) * (t / r1**3 + 1 / r2)             # r2 . dQ
    return Q, Q * np.einsum("ni,ni->n", v1, g) + psi * e1, Q * np.einsum("ni,ni->n", v2, g) + psi * e2


_W = {}


def _worker(span):
    import el2_helium as el2
    import quadrature as qd
    ev, arrays, (r1, r2, r, w), chunk = _W["ev"], _W["arrays"], _W["rule"], _W["chunk"]
    a, b, c, al, be = arrays
    MP, MQ = np.zeros((a.size, 2)), np.zeros((a.size, 2))
    for s0 in range(span[0], span[1], chunk):
        sl = slice(s0, min(s0 + chunk, span[1]))
        x1, x2, x, ww = r1[sl], r2[sl], r[sl], w[sl]
        psi, g, _, _, _ = el2.psi_fields(ev, x1, x2, x)
        v1, v2, _ = qd.frame(x1, x2, x)
        _, f1, f2 = q_point_fields(psi, g, x1, x2, x, v1, v2)
        l1, l2, lr = np.log(x1)[:, None], np.log(x2)[:, None], np.log(x)[:, None]
        R1, R2 = x1[:, None], x2[:, None]
        P = np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2)                 # phi
        Q = np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1)                 # phi with the electrons swapped
        MP += P.T @ np.stack([ww * f1, ww * np.einsum("ni,ni->n", v1, g)], axis=1)
        MQ += Q.T @ np.stack([ww * f2, ww * np.einsum("ni,ni->n", v2, g)], axis=1)
    return MP, MQ


def q_source_vectors(state, p_basis, rule, chunk=2000, workers=1):
    """q_N = (1/3) <Phi_N,i| d^i (Q psi)>/(2 pi^2) and the quadrature b_N (for check 1), Phi_N = r1 phi - r2 phi~
    (el2_lean.py's conventions and its way of summing)."""
    import el2_lean
    from hessian import Evaluator2
    r1, r2, r, w = rule[:4]
    _W.update(ev=Evaluator2(state.float_coefficients()), arrays=el2_lean._basis_arrays(p_basis),
              rule=(r1, r2, r, w), chunk=chunk)
    n = r1.size
    if workers <= 1:
        MP, MQ = _worker((0, n))
    else:
        edges = np.linspace(0, n, 4 * workers + 1).astype(int)
        spans = [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, spans)
        MP, MQ = sum(p for p, _ in parts), sum(q for _, q in parts)
    scale = 1 / (3 * 2 * math.pi**2)
    return {"q": (MP[:, 0] - MQ[:, 0]) * scale, "b": (MP[:, 1] - MQ[:, 1]) * scale, "points": int(n)}


def own_a1(omega):
    """This S basis's own A_1 from rule A1's stored rows (order 10), or None."""
    rows = json.loads((HERE / "el1_a1_23S.json").read_text()).get("rows", [])
    hit = [r for r in rows if r.get("omega") == omega and r.get("order") == 10]
    for key in ("A1", "A1_transformed", "value"):
        if hit and key in hit[0]:
            return float(hit[0][key])
    return None


def build(args):
    import flint
    import ea_prime
    import el1_d1
    import el2_helium as el2
    import el2_pl2
    import parallel_build
    from bethe_log import gradient_matrix
    from rayleigh import build_components
    from states import solve_state
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    comp = build_components(st.basis, triplet=True)
    NS = len(st.basis)
    s = float(st.s.mid())
    # the S side: chi_ft
    cache = pathlib.Path(args.s_cache) if args.s_cache else None
    if cache and cache.exists():                  # the same vectors, stored by an earlier row of the same S basis
        z = np.load(cache)
        assert int(z["omega_s"]) == args.omega_s and int(z["s_order"]) == args.s_order
        b, gv, sums = z["b"], z["gv"], {k: float(z["sum_" + k]) for k in ("q", "norm")}
    else:
        b, gv, sums = ea_prime.vectors_regularized(st, st.energy.mid(), n=args.s_order, rule="log")
        if cache:
            cache.parent.mkdir(parents=True, exist_ok=True)
            np.savez(cache, b=b, gv=gv, omega_s=args.omega_s, s_order=args.s_order,
                     **{"sum_" + k: sums[k] for k in ("q", "norm")})
    xf = np.array([float(v.mid()) for v in st.x])
    c, mean = el1_d1.solve_rhs(comp.S, comp.hamiltonian(int(Z)), st.x, st.energy, b - gv)
    t1 = time.time()
    print(f"2^3S Omega_S = {args.omega_s} (N = {NS}); the vectors on the S basis (order {args.s_order}) and chi_ft: "
          f"{t1 - t0:.0f} s", flush=True)
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        xa = flint.arb_mat([[v] for v in st.x])
        mean_ne = float(((xa.transpose() * flint.arb_mat(comp.V) * xa)[0, 0] / st.s).mid())    # <1/r1 + 1/r2>
        mean_ee = float(((xa.transpose() * flint.arb_mat(comp.W) * xa)[0, 0] / st.s).mid())    # <1/r>
        Sx = flint.arb_mat(comp.S) * xa
        chi_psi = float(((flint.arb_mat([[v] for v in c]).transpose() * Sx)[0, 0] / st.s).mid())
    finally:
        flint.ctx.prec = old
    q_l = sums["q"] / sums["norm"]
    q_y = -(Z / 4) * mean_ne + mean_ee / 2
    q_mean = q_l + q_y
    # the 3P side
    ladder = el2_pl2.LADDER[:args.rungs] + [str(5120 * 2 ** j) for j in range(1, args.extra + 1)]
    if args.low:
        ladder = ["5"] + ladder
    pb = el2_pl2.family_basis(args.omega_p, ladder, args.amax, args.cmax, bulk44=args.bulk44)
    NP = len(pb)
    S, T, V, W = parallel_build.components_p(pb, workers=args.workers)
    H = T - 2 * V + W
    flint.ctx.prec = 512
    try:
        G = flint.arb_mat(gradient_matrix(pb, st.basis))
        bx = G * xa
        gc = G * flint.arb_mat([[v] for v in c])
    finally:
        flint.ctx.prec = old
    bx = [bx[i, 0] for i in range(NP)]
    bxf = np.array([float(v.mid()) for v in bx])
    gcf = np.array([float(gc[i, 0].mid()) for i in range(NP)])
    t2 = time.time()
    print(f"3P basis Omega_P = {args.omega_p}, ladder {ladder[0]} to {ladder[-1]}, bulk44 = {args.bulk44}: N = {NP}; "
          f"exact matrices, b and G c: {t2 - t1:.0f} s", flush=True)
    radii = el2_pl2.steep_radii(ladder, args.reach)
    vec = q_source_vectors(st, pb, el2.steep_rule(args.order, radii), workers=args.workers)
    t3 = time.time()
    print(f"q_N by quadrature (order {args.order}, {vec['points']} points): {t3 - t2:.0f} s", flush=True)
    a_pwf = gcf - vec["q"] + q_mean * bxf
    b_err = float(np.max(np.abs(vec["b"] - bxf)) / np.max(np.abs(bxf)))
    omegas, (alpha, beta, a_chi, a_q), info = el2_pl2.spectrum(H, S, st.energy, [list(a_pwf), bx, list(gcf), list(vec["q"])])
    t4 = time.time()
    ks = np.array(KGRID)
    kp = -6 * ks * np.sum(alpha * beta / (omegas + ks[:, None]), axis=1) / s
    w = 3 * beta**2 / s
    e4 = float(json.loads((ROOT / "helium" / "w2" / "eq_23S.json").read_text())["values"]["E4"])
    row = {"label": "TRIAL row (estimates, diagnostics); no value of E_L1; P_pwf only",
           "omega_s": args.omega_s, "N_S": NS, "s_order": args.s_order, "E": float(st.energy.mid()), "s": s,
           "omega_p": args.omega_p, "ladder": ladder, "amax": args.amax, "cmax": args.cmax, "bulk44": args.bulk44,
           "N_P": NP, "order": args.order, "points": vec["points"], "reach": args.reach,
           "Q_L_mean": q_l, "Q_Y_mean": q_y,
           "check1_b_quadrature_error": b_err,
           "check2_closure": -6 * float(np.sum(alpha * beta)) / s, "check2_own_A1": own_a1(args.omega_s),
           "closure_parts": {"chi_ft": -6 * float(np.sum(a_chi * beta)) / s,
                             "minus_Q_psi": 6 * float(np.sum(a_q * beta)) / s,
                             "Q_mean_term": float(-6 * q_mean * np.sum(beta * beta) / s)},
           "check3": {"H_A_mean_minus_E4": float(xf @ b) / s - e4, "psi_g": float(xf @ gv) / s,
                      "norm_ratio_minus_1": float(sums["norm"] / s - 1), "chi_ft_psi": chi_psi,
                      "ft_mean_from_vectors": mean},
           "check4_trk": (2 / 3) * float(np.sum(w / omegas)), "sum_w": float(np.sum(w)),
           "spectrum_info": info, "kgrid": KGRID, "k_P_pwf": [float(v) for v in kp],
           "seconds": {"S side": t1 - t0, "matrices": t2 - t1, "q vector": t3 - t2, "spectrum": t4 - t3},
           "omegas": [float(v) for v in omegas], "alpha": [float(v) for v in alpha], "beta": [float(v) for v in beta]}
    for key in ("check1_b_quadrature_error", "check2_closure", "check2_own_A1", "closure_parts", "check3", "check4_trk",
                "sum_w", "spectrum_info"):
        print(f"  {key}: {row[key]}", flush=True)
    print("  k:        " + "".join("%12g" % k for k in KGRID))
    print("  k P_pwf:  " + "".join("%12.5f" % v for v in kp), flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


def kp_row(row, ks):
    """k P_pwf(k) of a stored row."""
    om, al, be = (np.array(row[k]) for k in ("omegas", "alpha", "beta"))
    ks = np.atleast_1d(np.asarray(ks, float))
    return -6 * ks * np.sum(al * be / (om + ks[:, None]), axis=1) / row["s"]


def table(files, out=None):
    """The stored trial rows side by side, and next to them the exactly known P_pwf of He+(1s) (run 1's
    hydrogen_el.responses at Z = 2) scaled by the density at the nucleus, <delta(r1) + delta(r2)>/(Z^3/pi) =
    B_1/(sqrt(2) Z^5): the one-electron shape that the high-k part of helium's response should follow. A look,
    not a test and not a value."""
    import flint
    import hydrogen_el as hel
    rows = [json.loads(pathlib.Path(f).read_text()) for f in files]
    rows.sort(key=lambda r: (r["omega_s"], r["N_P"]))
    ks = [1, 10, 100, 1000, 1e4, 1e5]
    b1 = json.loads((HERE / "el1_a1_23S.json").read_text())["B1_C1"]
    b1 = float(b1["B1"]["value"] if isinstance(b1["B1"], dict) else b1["B1"])
    ratio = b1 / (math.sqrt(2) * Z**5)
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        hyd = [float((flint.arb(k) * hel.responses(2, k, parts=(1,))["pwf"]).mid()) for k in ks]
    finally:
        flint.ctx.prec = old
    L = ["W3 run 9: P_pwf(k) of helium 2^3S, the stored TRIAL rows of el1_pwf.py (estimates; diagnostics; no value of",
         "E_L1 is formed; P_ver is not included; nothing here is compared with a published number)", ""]
    for r in rows:
        c3 = r["check3"]
        L.append(f"S{r['omega_s']} (N_S = {r['N_S']}, order {r['s_order']}) / P{r['omega_p']} (N_P = {r['N_P']}, ladder "
                 f"{r['ladder'][0]} to {r['ladder'][-1]}, bulk44 = {r['bulk44']}, order {r['order']}): seconds "
                 + " + ".join(f"{v:.0f}" for v in r["seconds"].values()))
        L.append(f"   check 1, b by quadrature against the exact b: {r['check1_b_quadrature_error']:.1e}")
        own = r["check2_own_A1"]
        L.append(f"   check 2, closure -(6/s) sum alpha beta = {r['check2_closure']:.6f};  this S basis's own A_1 (rule A1's row) = "
                 f"{own:.6f};  closure - A_1 = {r['check2_closure'] - own:+.6f}")
        L.append("   closure by parts: chi_ft %.6f, -(Q psi) %.6f, <Q> term %.6f" % tuple(r["closure_parts"].values()))
        L.append(f"   check 3: <H_A> - E4 = {c3['H_A_mean_minus_E4']:.1e}, <psi|g> = {c3['psi_g']:.1e}, quadrature norm - 1 = "
                 f"{c3['norm_ratio_minus_1']:.1e}, <chi_ft|psi> = {c3['chi_ft_psi']:.1e}")
        L.append(f"   check 4, Thomas-Reiche-Kuhn: {r['check4_trk']:.9f} (2)")
    L += ["", "k P_pwf(k)", "%-34s" % "row" + "".join("%13g" % k for k in ks)]
    for r in rows:
        L.append("%-34s" % f"S{r['omega_s']}/P{r['omega_p']}, N_P = {r['N_P']}" + "".join("%13.6f" % v for v in kp_row(r, ks)))
    L.append("%-34s" % "He+(1s), exact (run 1)" + "".join("%13.6f" % v for v in hyd))
    L += ["", f"closure - k P_pwf(k)   (the part still to come above k; He+: -2 Z^4 - k P_pwf, times {ratio:.6f})",
          "%-34s" % "row" + "".join("%13g" % k for k in ks)]
    for r in rows:
        L.append("%-34s" % f"S{r['omega_s']}/P{r['omega_p']}, N_P = {r['N_P']}"
                 + "".join("%13.6f" % (r["check2_closure"] - v) for v in kp_row(r, ks)))
    L.append("%-34s" % "He+(1s), exact, scaled" + "".join("%13.6f" % (ratio * (-2 * Z**4 - v)) for v in hyd))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("check")
    t = sub.add_parser("table")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6)
    b.add_argument("--s-order", type=int, default=8, help="order of ea_prime.log_rule for the vectors on the S basis")
    b.add_argument("--omega-p", type=int, default=4)
    b.add_argument("--rungs", type=int, default=99)
    b.add_argument("--extra", type=int, default=0)
    b.add_argument("--low", action="store_true", help="a rung at 5 below the ladder (run 4's repair)")
    b.add_argument("--bulk44", type=int, help="the bulk set of the state's second exponent pair (4, 4), to this Omega")
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cmax", type=int, default=1)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--reach", type=float, default=64.0)
    b.add_argument("--workers", type=int, default=2)
    b.add_argument("--s-cache", help="an .npz file: store the vectors on the S basis, or load them if it exists")
    b.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "check":
        for z in (1, 2):
            print(f"hydrogen-like 1s, Z = {z}: (ft/psi, -2 <eta|P^2 psi>, <eta|psi>) =", one_electron_eta(z))
    elif args.cmd == "table":
        table(args.files, args.out)
    else:
        build(args)


if __name__ == "__main__":
    main()
