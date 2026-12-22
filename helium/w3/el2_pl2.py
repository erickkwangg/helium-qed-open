#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L2), run 3: the response P_L2(k) from one 3P basis, at production speed.
Every number from this file is an **estimate**. `build` rows are convergence data: this script forms no
value of E_L2 (rule E2a in el2_rule.py does, from these rows; NOTES.md section 11) and compares nothing with a
published number. (This paragraph first said that no rule existed; that was true when the file was written,
before el2_rule.py.)

    python helium/w3/el2_pl2.py build --omega-s 8 --omega-p 4 --out helium/w3/el2_pl2_rows/S8_P4.json
    python helium/w3/el2_pl2.py table helium/w3/el2_pl2_rows/*.json --out helium/w3/el2_pl2_trial_d.txt

Definitions (el2_helium.py; YPP18 = arXiv:1808.00806v3, labels `eq:PL2:0`, `eqL2`): for a real state psi
    P_L2(k) = sum_i <D^i psi| G(k) |d^i psi>,  G(k) = 1/(E - H - k),  d = d_1 + d_2,
    k P_L2 = A_2 + B_2/sqrt(k) + C_2 ln k/k + D_2/k + w(k),
    E_L2 = (4/3 pi) lim_K F(K),   F(K) = int_0^K k P_L2 dk - [A_2 K + 2 B_2 sqrt K + (C_2/2) ln^2 K + D_2 ln K].

One basis. 3P functions Phi_N (pstate.py), exact rational matrices S and H = T - 2 V + W (parallel_build),
the exact b_N = <Phi_N|d psi> (bethe_log.gradient_vector) and a_N = <Phi_N|D psi> by quadrature
(el2_lean.lean_source_vectors on el2_helium.steep_rule). With S = L L^T (Cholesky in 512-bit arb, `chol_inverse`),
the matrix L^-1 H L^-T and the vectors L^-1 a, L^-1 b are rounded to doubles and diagonalized (numpy eigh):
    P_N(k) = -(3/s) sum_n alpha_n beta_n/(omega_n + k),      omega_n = E_n - E,   s = x^T S x,
    int_0^K k P_N dk = -(3/s) sum_n alpha_n beta_n [K - omega_n ln(1 + K/omega_n)].

Basis family (R3c's design for the dipole response, helium/checks/r3c/lk_he.py `basis_lk` 'T1d', rebuilt here
from pstate.py's functions; chosen because its overlap matrix stays far better conditioned than R3's product
ladder with five powers per rung, and a_N is only known to double precision): the pairs (5/2, 4/5) and
(4/5, 5/2) to Omega_P; for each kappa of the ladder 10, 20, ..., 5120 the pairs (kappa, 4/5) and (kappa, 5/2)
with a <= 1, c <= 1 and a + b + c <= Omega_P - 1.

Built-in checks of every row (printed, stored):
 1. b_N by the same quadrature against the exact b_N (the only vector with an exact value);
 2. noise: the dipole response J(k) = (3/s) sum beta_n^2/(omega_n + k) with the quadrature b in place of the exact
    b, at every k of the grid. A double-precision vector in an ill-conditioned basis can lose all its digits;
    this measures the loss on the vector whose exact value we have;
 3. the double-precision spectrum against a 512-bit linear solve of J(k) at three k;
 4. sum rules: Thomas-Reiche-Kuhn (2/3) sum w/omega = 2, sum w = <P^2>_N, and the closure -3 sum alpha beta/s,
    which tends to this psi's own A_2 (rule A2's rows, el2_a2_23S.json) for a complete basis.
"""
import argparse
import json
import math
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
import el2_lean  # noqa: E402
import parallel_build  # noqa: E402
from bethe_log import gradient_vector  # noqa: E402
from pstate import pstate_set  # noqa: E402
from states import solve_state  # noqa: E402

LADDER = ["10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"]
# the same range with the midpoints 15 * 2^j (neighbouring ratios 3/2 and 4/3), R3c's STEEP_HALF
LADDER_HALF = sorted(LADDER + ["15", "30", "60", "120", "240", "480", "960", "1920", "3840"], key=float)
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]


def family_basis(omega_p, ladder=LADDER, amax=1, cmax=1, spectators=("4/5", "5/2"), xchannel=False, bulk44=None):
    """Run 4 added two options for exploratory rows; the defaults give the family of the docstring unchanged.
    spectators: the exponents of the electron that is not steep. xchannel: also the pairs in the other order,
    (other, kappa) with b <= amax, c <= cmax: the vector on the electron that is not steep (R3c's 'x' channel).
    bulk44 (W3 run 7): also the bulk set of the 2^3S state's second exponent pair, (4, 4), to this Omega."""
    fs = pstate_set(omega_p, "5/2", "4/5") + pstate_set(omega_p, "4/5", "5/2")
    if bulk44 is not None:
        fs += pstate_set(bulk44, "4", "4")
    for kap in ladder:
        for other in spectators:
            fs += [f for f in pstate_set(omega_p - 1, kap, other) if f.a <= amax and f.c <= cmax]
            if xchannel:
                fs += [f for f in pstate_set(omega_p - 1, other, kap) if f.b <= amax and f.c <= cmax]
    return fs


def steep_radii(ladder, reach=64.0):
    """Break points 2^j/(2 kappa_max) up to `reach` decay lengths of the least steep exponent (trial C2)."""
    ks = [float(eval(k)) for k in ladder]
    out, x = [], 0.5 / max(ks)
    while x <= reach / min(ks):
        out.append(x)
        x *= 2
    return out


def chol_inverse(S, leaf=24):
    """M with M S M^T = 1 (M = L^-1 for S = L L^T), in arb at the current precision, by recursive blocks.
    S: arb_mat, symmetric positive definite. Midpoints only (not certified)."""
    n = S.nrows()
    if n <= leaf:
        A = [[S[i, j].mid() for j in range(n)] for i in range(n)]
        L = [[flint.arb(0)] * n for _ in range(n)]
        for j in range(n):
            d = A[j][j] - sum((L[j][k] * L[j][k] for k in range(j)), flint.arb(0))
            L[j][j] = d.sqrt().mid()
            for i in range(j + 1, n):
                L[i][j] = ((A[i][j] - sum((L[i][k] * L[j][k] for k in range(j)), flint.arb(0))) / L[j][j]).mid()
        return flint.arb_mat(L).inv().mid()
    h = n // 2
    rows = S.tolist()
    A = flint.arb_mat([r[:h] for r in rows[:h]])
    B = flint.arb_mat([r[:h] for r in rows[h:]])
    C = flint.arb_mat([r[h:] for r in rows[h:]])
    M1 = chol_inverse(A, leaf)
    X = (B * M1.transpose()).mid()                       # L21
    M2 = chol_inverse((C - X * X.transpose()).mid(), leaf)
    low = (-(M2 * X * M1)).mid().tolist()
    m1, m2 = M1.tolist(), M2.tolist()
    zero = flint.arb(0)
    out = [m1[i] + [zero] * (n - h) for i in range(h)] + [low[i] + m2[i] for i in range(n - h)]
    return flint.arb_mat(out)


def _col(v):
    return flint.arb_mat([[t if isinstance(t, flint.arb) else flint.arb(float(t))] for t in v])


def spectrum(H, S, E, vectors, prec=512):
    """omega_n and the projections c_n^T v of each vector (c_n^T S c_n = 1): Cholesky in arb, eigh in doubles."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        M = chol_inverse(Sa)
        n = Sa.nrows()
        resid = (M * Sa * M.transpose()).mid()
        ortho = max(abs(float((resid[i, j] - (1 if i == j else 0)).mid())) for i in range(n) for j in range(n))
        Hp = (M * Ha * M.transpose()).mid()
        Hd = np.array([[float(Hp[i, j].mid()) for j in range(n)] for i in range(n)])
        Hd = 0.5 * (Hd + Hd.T)
        vals, Y = np.linalg.eigh(Hd)
        proj = []
        for v in vectors:
            mv = M * _col(v)
            proj.append(Y.T @ np.array([float(mv[i, 0].mid()) for i in range(n)]))
        return vals - float(E.mid()), proj, {"orthonormality": ortho, "H_norm": float(np.max(np.abs(vals)))}
    finally:
        flint.ctx.prec = old


def direct_j(H, S, E, b, ks, s, prec=512):
    """J(k) = 3 b^T [H - (E - k) S]^-1 b / s by a linear solve in arb (check 3)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Sa, Ha, bm = flint.arb_mat(S), flint.arb_mat(H), _col(b)
        out = []
        for k in ks:
            x = (Ha - Sa * (E - flint.arb(k))).solve(bm, algorithm="approx")
            out.append(float((3 * (bm.transpose() * x)[0, 0] / s).mid()))
        return out
    finally:
        flint.ctx.prec = old


def build(args):
    t0 = time.time()
    st = solve_state("2^3S", args.omega_s)
    ladder = (LADDER_HALF if args.ladder == "half" else LADDER)[:args.rungs]
    # run 4: rungs above 5120 by doubling (10240, 20480, ...); the extra radii of the quadrature follow the top
    ladder = ladder + [str(5120 * 2 ** j) for j in range(1, args.extra + 1)]
    if args.low:                      # run 4 (exploratory): a rung at 5, below the ladder's first exponent
        ladder = ["5"] + ladder
    if args.rung:                     # run 4 (exploratory): any further rungs, sorted into the ladder
        ladder = sorted(set(ladder) | set(args.rung), key=lambda k: float(eval(k)))
    spectators = ("4/5", "5/2") + tuple(args.spectator)
    pb = family_basis(args.omega_p, ladder, args.amax, args.cmax, spectators, args.xchannel, bulk44=args.bulk44)
    N = len(pb)
    print(f"2^3S Omega_S = {args.omega_s} (N = {len(st.basis)}), 3P basis Omega_P = {args.omega_p}, ladder to {ladder[-1]}, "
          f"a <= {args.amax}, c <= {args.cmax}: N = {N}", flush=True)
    S, T, V, W = parallel_build.components_p(pb, workers=args.workers)
    H = T - 2 * V + W
    bx = gradient_vector(pb, st.basis, st.x)
    bx = [bx[i, 0] for i in range(N)]
    bxf = np.array([float(v.mid()) for v in bx])
    t1 = time.time()
    print(f"exact matrices and b: {t1 - t0:.0f} s", flush=True)
    radii = steep_radii(ladder, args.reach)
    rule = el2.steep_rule(args.order, radii)
    vec = el2_lean.lean_source_vectors(st, pb, rule, workers=args.workers)
    t2 = time.time()
    print(f"a_N by quadrature (order {args.order}, {vec['points']} points, {len(radii)} extra radii): {t2 - t1:.0f} s", flush=True)
    # check 1
    b_err = {}
    for key in sorted({(str(f.alpha), str(f.beta)) for f in pb}, key=lambda t: (float(eval(t[0])), t[1])):
        idx = [i for i, f in enumerate(pb) if (str(f.alpha), str(f.beta)) == key]
        b_err[f"{key[0]}, {key[1]}"] = float(np.max(np.abs(vec["b"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx])))
    s = float(st.s.mid())
    omegas, (alpha, beta, beta_q), info = spectrum(H, S, st.energy, [list(vec["a"]), bx, list(vec["b"])])
    t3 = time.time()
    print(f"spectrum: {t3 - t2:.0f} s; orthonormality {info['orthonormality']:.1e}; lowest omega {omegas.min():.8f}, "
          f"highest {omegas.max():.3e}", flush=True)
    ks = np.array(KGRID)
    j_exact = 3 * np.sum(beta**2 / (omegas + ks[:, None]), axis=1) / s
    j_quad = 3 * np.sum(beta_q**2 / (omegas + ks[:, None]), axis=1) / s
    kcheck = [0.1, 100.0, 1e4]
    j_direct = direct_j(H, S, st.energy, bx, kcheck, st.s)
    j_spec = [float(3 * np.sum(beta**2 / (omegas + k)) / s) for k in kcheck]
    w = 3 * beta**2 / s
    row = {"label": "convergence data (estimates); no value of E_L2",
           "omega_s": args.omega_s, "N_S": len(st.basis), "E": float(st.energy.mid()), "s": s,
           "omega_p": args.omega_p, "ladder": ladder, "amax": args.amax, "cmax": args.cmax, "N_P": N,
           "spectators": list(spectators), "xchannel": bool(args.xchannel), "bulk44": args.bulk44,
           "order": args.order, "points": vec["points"], "reach": args.reach,
           "delta_sum_4pi": 2 * float(st.Q1().mid()),
           "check1_b_quadrature_error": b_err,
           "check2_J_quadrature_b_relative": [float(x) for x in (j_quad / j_exact - 1)],
           "check3_J_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(j_spec, j_direct)],
           "kgrid": KGRID,
           "trk": (2 / 3) * float(np.sum(w / omegas)), "sum_w": float(np.sum(w)),
           "closure": -3 * float(np.sum(alpha * beta)) / s,
           "closure_quadrature_b": -3 * float(np.sum(alpha * beta_q)) / s,
           "spectrum_info": info,
           "seconds": {"matrices": t1 - t0, "vectors": t2 - t1, "spectrum": t3 - t2},
           "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha], "beta": [float(x) for x in beta]}
    for k in ("check1_b_quadrature_error", "check2_J_quadrature_b_relative", "check3_J_spectrum_minus_solve_relative",
              "trk", "sum_w", "closure", "closure_quadrature_b"):
        print(f"  {k}: {row[k]}", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")


def kp(row, ks):
    """k P_N(k) of a stored row."""
    om, al, be = (np.array(row[k]) for k in ("omegas", "alpha", "beta"))
    ks = np.atleast_1d(np.asarray(ks, float))
    return -3 * ks * np.sum(al * be / (om + ks[:, None]), axis=1) / row["s"]


def low_integral(row, K):
    """int_0^K k P_N(k) dk of a stored row, in closed form."""
    om, al, be = (np.array(row[k]) for k in ("omegas", "alpha", "beta"))
    return float(-3 * np.sum(al * be * (K - om * np.log1p(K / om))) / row["s"])


def constants():
    """A_2, B_2, C_2, D_2 of 2^3S: run 2's values (rules A2g and D2; B_2, C_2 from H3's Q1), and the direct
    A_2 of each variational state (rule A2's rows at order 10), which is what a row's closure tends to."""
    a2 = json.loads((HERE / "el2_a2_global_23S.json").read_text())
    d2 = json.loads((HERE / "el2_d2_23S.json").read_text())
    own = {r["omega"]: r["A2"] for r in json.loads((HERE / "el2_a2_23S.json").read_text())["rows"] if r["order"] == 10}
    return {"A2": a2["A2"]["value"], "B2": d2["B2"]["value"], "C2": d2["C2"]["value"], "D2": d2["D2"]["value"],
            "A2_own": own}


def bracket(c, K):
    return c["A2"] * K + 2 * c["B2"] * math.sqrt(K) + c["C2"] / 2 * math.log(K) ** 2 + c["D2"] * math.log(K)


def tail_row(row, c, ks):
    """k [k P_N - A_2 - B_2/sqrt k - C_2 ln k/k], which tends to D_2 + k w(k) where the basis follows the tail."""
    ks = np.asarray(ks, float)
    return ks * (kp(row, ks) - c["A2"] - c["B2"] / np.sqrt(ks) - c["C2"] * np.log(ks) / ks)


def table(files, out=None):
    c = constants()
    rows = [json.loads(pathlib.Path(f).read_text()) for f in files]
    rows.sort(key=lambda r: (r["omega_s"], r["order"], r["amax"], r["cmax"], len(r["ladder"]), r["omega_p"]))
    ks = [10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
    Ks = [10, 30, 100, 300, 1000, 3000, 1e4]
    L = ["W3 run 3: P_L2(k) of 2^3S, every stored row of el2_pl2.py (trial D, rule E2a's rows S10/P6 and S10/P7, and two "
         "exploratory rows; convergence data, estimates; no value of E_L2 is formed here)",
         f"constants (run 2): A_2 = {c['A2']:.9f}, B_2 = {c['B2']:.6f}, C_2 = {c['C2']:.6f}, D_2 = {c['D2']:.6f}", ""]
    names = []
    for r in rows:
        name = f"S{r['omega_s']}/P{r['omega_p']}/a{r['amax']}c{r['cmax']}/r{len(r['ladder'])}/n{r['order']}"
        names.append(name)
        own = c["A2_own"].get(r["omega_s"])
        L.append(f"{name}: N_P = {r['N_P']}, {r['points']} points; seconds {r['seconds']['matrices']:.0f} + "
                 f"{r['seconds']['vectors']:.0f} + {r['seconds']['spectrum']:.0f}")
        L.append(f"   check 1, b by quadrature against exact b (largest per pair): {max(r['check1_b_quadrature_error'].values()):.1e}")
        L.append(f"   check 2, J(k) with the quadrature b, largest relative change on the k grid: "
                 f"{max(abs(x) for x in r['check2_J_quadrature_b_relative']):.1e}")
        L.append(f"   check 3, spectrum against 512-bit solves of J at k = 0.1, 100, 1e4: "
                 f"{max(abs(x) for x in r['check3_J_spectrum_minus_solve_relative']):.1e}")
        L.append(f"   Thomas-Reiche-Kuhn {r['trk']:.9f} (2);  closure {r['closure']:.6f}, with the quadrature b "
                 f"{r['closure_quadrature_b']:.6f};  this state's own A_2 {own if own is None else round(own, 6)}")
    L += ["", "k [k P_N - A_2 - B_2/sqrt k - C_2 ln k/k]   (tends to D_2 + k w(k) where the basis follows the tail)",
          "%-30s" % "row" + "".join("%12g" % k for k in ks)]
    for name, r in zip(names, rows):
        L.append("%-30s" % name + "".join("%12.4f" % v for v in tail_row(r, c, ks)))
    L += ["", "F_N(K) = int_0^K k P_N dk - [A_2 K + 2 B_2 sqrt K + (C_2/2) ln^2 K + D_2 ln K]   (E_L2 = (4/3 pi) lim F)",
          "%-30s" % "row" + "".join("%12g" % k for k in Ks)]
    for name, r in zip(names, rows):
        L.append("%-30s" % name + "".join("%12.4f" % (low_integral(r, K) - bracket(c, K)) for K in Ks))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=8)
    b.add_argument("--omega-p", type=int, default=4)
    b.add_argument("--rungs", type=int, default=99, help="keep the first so many exponents of the ladder")
    b.add_argument("--ladder", choices=("dense", "half"), default="dense")
    b.add_argument("--extra", type=int, default=0, help="so many more rungs above 5120, each twice the last (run 4)")
    b.add_argument("--low", action="store_true", help="one more rung at 5, below the ladder (run 4, exploratory)")
    b.add_argument("--rung", action="append", default=[], help="one more rung, e.g. 7/2 (run 4, exploratory)")
    b.add_argument("--spectator", action="append", default=[], help="one more spectator exponent (run 4, exploratory)")
    b.add_argument("--xchannel", action="store_true", help="the steep pairs in the other order too (run 4, exploratory)")
    b.add_argument("--bulk44", type=int, help="also the bulk set with the state's second exponent pair (4, 4), to this Omega "
                                              "(W3 run 7, exploratory)")
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cmax", type=int, default=1)
    b.add_argument("--order", type=int, default=8)
    b.add_argument("--reach", type=float, default=64.0)
    b.add_argument("--workers", type=int, default=4)
    b.add_argument("--out")
    t = sub.add_parser("table")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "build":
        build(args)
    else:
        table(args.files, args.out)


if __name__ == "__main__":
    main()
