#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), E_L1, run 27 (2026-12-22/23): P_ver(k), the vertex half of the response of E_L1,
for the 2^3P state, on the three even families of intermediate states (pfam.py). Every number from this file
is an **estimate**. Its rows are TRIAL rows (diagnostics): no rule exists yet, this script forms NO value of
E_L1 of 2^3P, no F(K), no fit, and compares nothing with a published number. The other half, P_pwf, is
el1_p_pwf.py (run 26; NOTES.md section 34); P_ver of 2^3S is el1_ver.py (run 10; section 18).

    python helium/w3/el1_p_ver.py build --omega-s 6 --omega 4 --workers 4 --out helium/w3/el1_p_ver_rows/S6_O4.json
    python helium/w3/el1_p_ver.py table helium/w3/el1_p_ver_rows/*.json --out helium/w3/el1_p_ver_trial.txt

DEFINITION (el1_ver.py's docstring; YPP18 = arXiv:1808.00806v3, bethe_rel_v4.tex, lines 385-402; the identity
H4 = H_B + {H - E, Q_B} - (1/2)(H - E)^2 is checked there in SymPy). With d = grad_1 + grad_2 and
u_im = G(k) d_i psi_m, G(k) = 1/(E - H - k), summed over i and m and divided by the norm summed over m (3 s):
    P_ver(k) = <u|H_B - <H_B> - 2 k Q_B|u> - 2 <Q_B d psi|u> - (1/2) ||k u + d psi||^2,
    Q_B = -E/2 + Q_Y,   Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r),   <H_B> = <H4> = E4 of the reference state.

THE THREE FAMILIES. u_im is an even tensor: u = sum over the families f = 3S^e, 3P^e, 3D^e of sum_N C_N B_N,im
with B_N,im = T_X,im phi_N + sigma T_Xbar,im phi~_N (pfam.py). H_B and Q_B are scalars, so every quadratic form
is a sum over the families. In a family's stored convention (matrices = full contraction / c_f, 2 pi^2
dropped; b'_N = sum_im <B_N,im|d_i psi_m>/(2 pi^2)), with its pseudostates (omega_n, y_n; beta_n = y_n.b'):
    u = (1/c_f) sum_n amp_n(k) y_n,   amp_n = -beta_n/(omega_n + k),
    P_ver(k) = sum_f [1/(3 s c_f)] { hb - E4 uu - 2 k qb + E bu - 2 qyu } - sum_f [1/(6 s c_f)] sum_n beta_n^2 omega_n^2/(omega_n + k)^2,
    uu = sum amp^2,  qb = -(E/2) uu - (Z/4) ne + ee/2,  bu = sum amp beta,  qyu = sum amp (y_n.qy'),
    hb = the H_B form of sum_n amp_n y_n: pointwise sum / (2 pi^2 c_f)     (el1_ver.u_sums' density, nine components),
with ne, ee the forms of 1/r1 + 1/r2 and 1/r from the exact matrices, and qy'_N = sum_im <B_N,im|Q_Y d_i psi_m>/(2 pi^2)
by quadrature. The last sum is (1/2)||k u + d psi||^2 in the basis's own form (el1_ver.py: <P^2> replaced by
the families' closure).

THE FIELDS OF A FAMILY'S FUNCTION (new; `tensor_derivative_fields`, `term_fields`). For a scalar
F = sum_N C_N f_N over primitives f = r1^a r2^b r^c exp(-al r1 - be r2) (el1_p_pwf.primitive_forms):
    grad_1 F = r1vec A1 + rvec CR,  grad_2 F = r2vec A2 - rvec CR,  lap_e F = L_e,
    A1 = sum C f u1,  A2 = sum C f u2,  CR = sum C f c/r^2,  L_e = sum C f (lap_e f / f),
and for a tensor T_im (a polynomial; its derivatives by SymPy, nothing typed):
    d_ej (T_im F) = (d_ej T_im) F + T_im d_ej F,    lap_e (T_im F) = (lap_e T_im) F + 2 (d_ej T_im)(d_ej F) + T_im lap_e F.
So the cost is six scalar sums per primitive kind, not nine components per basis function.

THE POLE. The 3S^e family holds 2^3S below 2^3P: omega_1 = -0.042. In P_ver the pole at k = -omega_1 is a
DOUBLE pole (amp_1^2). A row therefore also stores, for the 3S^e family, the pieces of
    hb(k) = hb_rr(k) + 2 amp_1 hb_r1(k) + amp_1^2 hb_11,
u_reg = sum_{n>1} amp_n y_n: hb_rr and hb_r1 are smooth in k across the pole, hb_11 is one number. They are
for the closed-form treatment of the pole terms by the rule to come (NOTES.md 34g, 35); run 27 integrates
nothing over k.

BUILT-IN CHECKS of a row (stored; none looks at a published number):
 1. b' by the same quadrature against the exact b' (pfam.dipole_matrix_exact), per family;
 2. per family and per k, the pointwise sums against the exact matrices: <u|u>, <u|1/r1 + 1/r2|u>, <u|1/r|u>,
    and <u|T|u> twice (from the gradients and from the Laplacians);
 3. the pole split: hb_rr + 2 amp_1 hb_r1 + amp_1^2 hb_11 against the direct hb(k);
 4. THE DOUBLE POLE'S COEFFICIENT: by the identity, <1|H_B|1> + 2 omega_1 <1|Q_B|1> - omega_1^2/2 = <1|H4|1>,
    which is E4 of 2^3S up to the family's quality: compared with R3's E4(2^3S) from exact matrices
    (helium/w2/eq_23S.json, our own number). It tests the typed density on the 3S^e family.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time
from functools import lru_cache

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2.0
CONTRACTION = {"S": 3, "Pe": 2, "D": 1}            # pfam.FAMILIES[...]["contraction"] (asserted in build)
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
NAMES = ("uu", "ne", "ee", "t_grad", "t_lap", "hb_pot", "hb_lap", "hb_pfp", "hb_oo")     # el1_ver.NAMES


# ------------------------------------------------------------------------------------------------
# The fields of the tensor basis functions
# ------------------------------------------------------------------------------------------------
@lru_cache(maxsize=None)
def tensor_derivative_functions(kind):
    """Lambdified, by SymPy from pfam.tensor_sympy: T_im (9; index 3 i + m), d_1j T_im (27), d_2j T_im (27),
    lap_1 T_im (9), lap_2 T_im (9)."""
    import pfam
    X = pfam._X
    T = pfam.tensor_sympy(kind)
    flat = [T[i, m] for i in range(3) for m in range(3)]
    d1 = [sp.diff(t, X[j]) for t in flat for j in range(3)]
    d2 = [sp.diff(t, X[3 + j]) for t in flat for j in range(3)]
    l1 = [sum(sp.diff(t, X[j], 2) for j in range(3)) for t in flat]
    l2 = [sum(sp.diff(t, X[3 + j], 2) for j in range(3)) for t in flat]
    return sp.lambdify(X, flat + d1 + d2 + l1 + l2, "numpy")


def tensor_derivative_fields(kind, v1, v2):
    """T (n, 9), d_1j T (n, 9, 3), d_2j T (n, 9, 3), lap_1 T (n, 9), lap_2 T (n, 9) at the points."""
    n = v1.shape[0]
    vals = tensor_derivative_functions(kind)(*v1.T, *v2.T)
    arr = np.stack([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals], axis=1)
    return arr[:, :9], arr[:, 9:36].reshape(n, 9, 3), arr[:, 36:63].reshape(n, 9, 3), arr[:, 63:72], arr[:, 72:81]


def scalar_sums(f, forms, cr2, C):
    """(F, A1, A2, CR, L1, L2), each (n, K), of the docstring for the primitives f (n, N) with their forms
    (u1, u2, lap1/f, lap2/f) and the coefficients C (N, K)."""
    u1, u2, lap1, lap2 = forms
    return f @ C, (f * u1) @ C, (f * u2) @ C, (f * cr2) @ C, (f * lap1) @ C, (f * lap2) @ C


def term_fields(tens, x1, x2, xr, sums):
    """Of T_im F: the value (n, 9, K), grad_1 and grad_2 (n, 9, 3, K), lap_1 and lap_2 (n, 9, K)."""
    T, D1, D2, LT1, LT2 = tens
    F, A1, A2, CR, L1, L2 = sums
    gF1 = x1[:, :, None] * A1[:, None, :] + xr[:, :, None] * CR[:, None, :]            # (n, 3, K)
    gF2 = x2[:, :, None] * A2[:, None, :] - xr[:, :, None] * CR[:, None, :]
    val = T[:, :, None] * F[:, None, :]
    g1 = D1[:, :, :, None] * F[:, None, None, :] + T[:, :, None, None] * gF1[:, None, :, :]
    g2 = D2[:, :, :, None] * F[:, None, None, :] + T[:, :, None, None] * gF2[:, None, :, :]
    l1 = LT1[:, :, None] * F[:, None, :] + 2 * np.einsum("ncj,njk->nck", D1, gF1) + T[:, :, None] * L1[:, None, :]
    l2 = LT2[:, :, None] * F[:, None, :] + 2 * np.einsum("ncj,njk->nck", D2, gF2) + T[:, :, None] * L2[:, None, :]
    return val, g1, g2, l1, l2


def family_fields(groups, sigma, x1, x2, xr, b1, b2, b, tens):
    """The fields of u = sum_N C_N B_N of one family at the points. groups: [(kind, arrays, C (N_kind, K))];
    tens: {kind: tensor_derivative_fields}. Returns (val, g1, g2, l1, l2) as `term_fields`."""
    import pfam
    from el1_p_pwf import primitive_forms
    out = None
    for kind, arrays, C in groups:
        P, Q, formsP, formsQ, cr2 = primitive_forms(arrays, b1, b2, b)
        a = term_fields(tens[kind], x1, x2, xr, scalar_sums(P, formsP, cr2, C))
        q = term_fields(tens[pfam.SWAPPED[kind]], x1, x2, xr, scalar_sums(Q, formsQ, cr2, C))
        part = [u + sigma * v for u, v in zip(a, q)]
        out = part if out is None else [u + v for u, v in zip(out, part)]
    return out


# ------------------------------------------------------------------------------------------------
# The pointwise pass
# ------------------------------------------------------------------------------------------------
_W = {}


def _worker(span):
    import pfam
    import quadrature as qd
    from el1_ver import u_sums
    from el2_p_a2 import psi_fields_p
    ev, fams, (r1, r2, r, wq), chunk, E0 = _W["ev"], _W["fams"], _W["rule"], _W["chunk"], _W["E0"]
    acc = {fam: {name: np.zeros(f["K"]) for name in NAMES} for fam, f in fams.items()}
    vec = {(fam, kind): [np.zeros((arr[0].size, 2)), np.zeros((arr[0].size, 2))]
           for fam, f in fams.items() for kind, arr, _ in f["groups"]}
    kinds = sorted({k for fam, f in fams.items() for kind, _, _ in f["groups"] for k in (kind, pfam.SWAPPED[kind])})
    for s0 in range(span[0], span[1], chunk):
        sl = slice(s0, min(s0 + chunk, span[1]))
        b1, b2, b, w = r1[sl], r2[sl], r[sl], wq[sl]
        x1, x2, xr = qd.frame(b1, b2, b)
        ur = xr / b[:, None]
        g = psi_fields_p(ev, b1, b2, b)[2]                                   # d_i psi_m as [n, m, i]
        QY = -0.25 * (Z / b1 + Z / b2 - 2 / b)
        tens = {k: tensor_derivative_fields(k, x1, x2) for k in kinds}
        sc = {k: w[:, None] * np.stack([np.einsum("nim,nmi->n", tens[k][0].reshape(-1, 3, 3), g),
                                        QY * np.einsum("nim,nmi->n", tens[k][0].reshape(-1, 3, 3), g)], axis=1)
              for k in kinds}
        for fam, f in fams.items():
            for kind, arr, _ in f["groups"]:
                P, Q = pfam._phi(arr, b1, b2, b)
                vec[(fam, kind)][0] += P.T @ sc[kind]
                vec[(fam, kind)][1] += Q.T @ sc[pfam.SWAPPED[kind]]
            fields = family_fields(f["groups"], f["sigma"], x1, x2, xr, b1, b2, b, tens)
            part = u_sums(*fields, b1, b2, b, ur, w, E0)
            for name in NAMES:
                acc[fam][name] += part[name]
    return acc, vec


def pointwise(state, bases, coeffs, rule, chunk=400, workers=1):
    """One pass over the points for all families. bases: {family: [(kind, Primitive)]}; coeffs: {family:
    C (N, K_f)}, the primitive coefficients of the columns M^T (Y amp) (no 1/c_f). Returns
    ({family: {name: (K_f,)}} divided by 2 pi^2 c_f, so that each is the form of the stored matrices;
     {family: {"b": b'_N, "qy": qy'_N}} by the same quadrature)."""
    import pfam
    from hessian import Evaluator2
    fams, index = {}, {}
    for fam, basis in bases.items():
        groups = []
        for kind in sorted({k for k, _ in basis}):
            idx = [i for i, (kk, _) in enumerate(basis) if kk == kind]
            index[(fam, kind)] = idx
            groups.append((kind, pfam._arrays([basis[i][1] for i in idx]), np.ascontiguousarray(coeffs[fam][idx])))
        fams[fam] = {"groups": groups, "sigma": pfam.FAMILIES[fam]["sigma"], "K": coeffs[fam].shape[1]}
    _W.update(ev=Evaluator2(state.float_coefficients()), fams=fams, rule=tuple(rule[:4]), chunk=chunk,
              E0=float(state.energy.mid()))
    n = rule[0].size
    if workers <= 1:
        parts = [_worker((0, n))]
    else:
        edges = np.linspace(0, n, 8 * workers + 1).astype(int)
        spans = [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, spans, chunksize=1)
    scale = 1 / (2 * math.pi**2)
    sums = {fam: {name: sum(p[0][fam][name] for p in parts) * scale / CONTRACTION[fam] for name in NAMES} for fam in bases}
    vecs = {fam: {"b": np.zeros(len(basis)), "qy": np.zeros(len(basis))} for fam, basis in bases.items()}
    for (fam, kind), idx in index.items():
        tot = sum(p[1][(fam, kind)][0] for p in parts) + fams[fam]["sigma"] * sum(p[1][(fam, kind)][1] for p in parts)
        vecs[fam]["b"][idx], vecs[fam]["qy"][idx] = tot[:, 0] * scale, tot[:, 1] * scale
    return sums, vecs, int(n)


# ------------------------------------------------------------------------------------------------
# One family's exact pieces on the k grid
# ------------------------------------------------------------------------------------------------
def exact_forms(ks, omegas, beta, Y, Vw, Ww, Tw):
    """amp (K, n), the whitened coefficients yc (n, K) and the exact forms uu, ne, ee, T, bu on the grid."""
    amp = -beta[None, :] / (omegas[None, :] + ks[:, None])
    yc = Y @ amp.T
    form = lambda A: np.einsum("ik,ij,jk->k", yc, A, yc)                       # noqa: E731
    return amp, yc, {"uu": np.sum(amp**2, axis=1), "ne": form(Vw), "ee": form(Ww), "T": form(Tw),
                     "bu": np.sum(amp * beta[None, :], axis=1)}


def assemble_family(ks, omegas, beta, ex, hb, qyu, cf3s, energy, e4, charge=Z):
    """The family's part of P_ver(k) and its parts (each already divided by 3 s c_f)."""
    qb = -energy / 2 * ex["uu"] - charge / 4 * ex["ne"] + ex["ee"] / 2
    parts = {"hb": hb / cf3s, "minus_E4_uu": -e4 * ex["uu"] / cf3s, "minus_2k_QB": -2 * ks * qb / cf3s,
             "minus_2_QB_dpsi_u": (energy * ex["bu"] - 2 * qyu) / cf3s,
             "minus_half_square": -0.5 * np.sum((beta[None, :] * omegas[None, :] / (omegas[None, :] + ks[:, None]))**2, axis=1) / cf3s}
    return sum(parts.values()), parts


def build(args):
    import flint
    import el1_ver
    import el2_helium as el2
    import el2_p_pl2
    import el2_pl2
    import pfam
    from states import solve_state
    assert {k: v["contraction"] for k, v in pfam.FAMILIES.items()} == CONTRACTION
    t0 = time.time()
    st = solve_state("2^3P", args.omega_s)
    s, energy = float(st.s.mid()), float(st.energy.mid())
    e4 = args.e4 if args.e4 is not None else float(json.loads((HERE / "el1_d1_23P.json").read_text())["rule"]["inputs"]["E4"]["value"])
    e4_s = float(json.loads((ROOT / "helium" / "w2" / "eq_23S.json").read_text())["values"]["E4"])
    bases = el2_p_pl2.families(args.omega, args.rungs, cross=args.cross, steep_omega=args.steep_omega, amax=args.amax,
                               cplus=args.cplus, spectators=tuple(args.spectator))
    ks = np.array(args.kgrid if args.kgrid else KGRID, float)
    gl = None
    if getattr(args, "gl", None):                      # run 28: nodes for the k integral (el1_ver.gl_grid)
        ks, wg, last = el1_ver.gl_grid(n=args.gl)
        gl = {"n": args.gl, "edges": [float(e) for e in el1_ver.EDGES], "last": [int(m) for m in last],
              "weights": [float(x) for x in wg]}
    K = ks.size
    old = flint.ctx.prec
    fam_data, coeffs = {}, {}
    for fam, basis in bases.items():
        t1 = time.time()
        S, T, V, W = pfam.exact_components(fam, basis, workers=args.workers)
        H = T - int(Z) * V + W
        bx = pfam.dipole_vector_exact(basis, st)
        M, (Hw, Vw, Ww, Tw), (bw,), ortho = el1_ver.whiten(S, [H, V, W, T], [bx])
        vals, Y = np.linalg.eigh(Hw)
        omegas, beta = vals - energy, Y.T @ bw
        amp, yc, ex = exact_forms(ks, omegas, beta, Y, Vw, Ww, Tw)
        cols = [yc]
        if fam == "S":                                    # the pole split: u_reg, u_reg + t |1>, |1>
            assert omegas[0] < 0 < omegas[1], "expected exactly one state below 2^3P in the 3S^e family"
            reg = Y[:, 1:] @ amp[:, 1:].T
            tk = np.sqrt(np.sum(amp[:, 1:]**2, axis=1))
            cols += [reg, reg + Y[:, :1] * tk[None, :], Y[:, :1]]
            if gl:                                        # the pole node k = -omega_1: u_reg and u_reg + t |1> there
                amp_p = -beta[1:] / (omegas[1:] - omegas[0])
                reg_p = (Y[:, 1:] @ amp_p)[:, None]
                cols += [reg_p, reg_p + Y[:, :1] * float(np.sqrt(np.sum(amp_p**2)))]
        C = el1_ver.primitive_coefficients(M, np.concatenate(cols, axis=1))
        coeffs[fam] = C
        fam_data[fam] = dict(M=M, Y=Y, omegas=omegas, beta=beta, amp=amp, yc=yc, ex=ex, ortho=ortho, bxf=np.array([float(v.mid()) for v in bx]),
                             Vw=Vw, Ww=Ww, N=len(basis), seconds=time.time() - t1)
        print(f"{fam}: N = {len(basis)}, omega from {omegas.min():+.6f} to {omegas.max():.3e}; orthonormality {ortho:.1e}; "
              f"max |C| {np.max(np.abs(C)):.1e}; exact matrices and pseudostates {time.time() - t1:.0f} s", flush=True)
    radii = el2_pl2.steep_radii(args.rungs + ["2"]) if args.rungs else []
    rule = el2.steep_rule(args.order, radii)
    t2 = time.time()
    sums, vecs, npts = pointwise(st, bases, coeffs, rule, chunk=args.chunk, workers=args.workers)
    t3 = time.time()
    print(f"pointwise sums (order {args.order}, {npts} points, {K} k): {t3 - t2:.0f} s", flush=True)
    row = {"label": "TRIAL row (estimates, diagnostics); no value of E_L1; P_ver only", "driver": "el1_p_ver.py",
           "omega_s": args.omega_s, "N_state": len(st.basis), "E": energy, "s": s, "E4": e4, "E4_23S_R3": e4_s,
           "omega": args.omega, "steep_omega": args.omega if args.steep_omega is None else args.steep_omega,
           "rungs": args.rungs, "order": args.order, "cross": bool(args.cross), "amax": args.amax, "cplus": args.cplus,
           "spectators": list(args.spectator), "points": npts, "k": [float(k) for k in ks], "families": {}}
    total = np.zeros(K)
    tot_parts = {}
    closure = 0.0
    rel = lambda a, b: [float(x / y - 1) for x, y in zip(a, b)]                   # noqa: E731
    for fam, d in fam_data.items():
        cf3s = CONTRACTION[fam] * 3 * s
        sm, ex = sums[fam], d["ex"]
        flint.ctx.prec = 512
        try:
            mq = d["M"] * el2_pl2._col(list(vecs[fam]["qy"]))
            qy_w = np.array([float(mq[i, 0].mid()) for i in range(d["N"])])
        finally:
            flint.ctx.prec = old
        qyp = d["Y"].T @ qy_w                                                     # y_n . qy'
        qyu = d["amp"] @ qyp
        hb_all = sm["hb_pot"] + sm["hb_lap"] + sm["hb_pfp"] + sm["hb_oo"]
        pver, parts = assemble_family(ks, d["omegas"], d["beta"], ex, hb_all[:K], qyu, cf3s, energy, e4)
        total += pver
        closure += float(np.sum(d["beta"]**2)) / cf3s
        for name, v in parts.items():
            tot_parts[name] = tot_parts.get(name, 0) + v
        part = {"N": d["N"], "lowest_omega": float(d["omegas"].min()), "highest_omega": float(d["omegas"].max()),
                "negative_omegas": int(np.sum(d["omegas"] < 0)), "orthonormality": d["ortho"],
                "max_abs_C": float(np.max(np.abs(coeffs[fam]))),
                "check1_b_quadrature_error": float(np.max(np.abs(vecs[fam]["b"] - d["bxf"])) / np.max(np.abs(d["bxf"]))),
                "checks": {"uu": rel(sm["uu"][:K], ex["uu"]), "ne": rel(sm["ne"][:K], ex["ne"]), "ee": rel(sm["ee"][:K], ex["ee"]),
                           "T_from_gradients": rel(sm["t_grad"][:K], ex["T"]), "T_from_laplacians": rel(sm["t_lap"][:K], ex["T"])},
                "P_ver": [float(v) for v in pver], "parts": {name: [float(x) for x in v] for name, v in parts.items()},
                "hb_sums": {name: [float(x) for x in sm[name][:K] / cf3s] for name in NAMES if name.startswith("hb")},
                "seconds": d["seconds"], "omegas": [float(x) for x in d["omegas"]], "beta": [float(x) for x in d["beta"]],
                "qy_proj": [float(x) for x in qyp]}
        if fam == "S":
            amp1 = d["amp"][:, 0]
            tk = np.sqrt(np.sum(d["amp"][:, 1:]**2, axis=1))
            hb_rr, hb_rt, hb_11 = hb_all[K:2 * K], hb_all[2 * K:3 * K], float(hb_all[3 * K])
            hb_r1 = (hb_rt - hb_rr - tk**2 * hb_11) / (2 * tk)
            y1 = d["Y"][:, 0]
            om1 = float(d["omegas"][0])
            qb11 = -energy / 2 - Z / 4 * float(y1 @ d["Vw"] @ y1) + float(y1 @ d["Ww"] @ y1) / 2
            part["pole"] = {"omega_1": om1, "beta_1": float(d["beta"][0]), "hb_11": hb_11, "QB_11": qb11,
                            "hb_rr": [float(x) for x in hb_rr], "hb_r1": [float(x) for x in hb_r1],
                            "check3_split_rel": [float(x) for x in (hb_rr + 2 * amp1 * hb_r1 + amp1**2 * hb_11) / hb_all[:K] - 1],
                            "norm_11_pointwise": float(sm["uu"][3 * K]),
                            "H4_of_state_1": hb_11 + 2 * om1 * qb11 - om1**2 / 2,
                            "check4_H4_of_state_1_minus_E4_23S": hb_11 + 2 * om1 * qb11 - om1**2 / 2 - e4_s,
                            "double_pole_coefficient": hb_11 + 2 * om1 * qb11 - om1**2 / 2 - e4}
            part["pole"]["split"] = pole_split(ks, d["omegas"], d["beta"], d["Y"], d["Vw"], d["Ww"], qyp, hb_rr, hb_r1,
                                               hb_11, energy, e4, pver * cf3s,
                                               hb_pole=(float(hb_all[3 * K + 1]), float(hb_all[3 * K + 2])) if gl else None)
        row["families"][fam] = part
    if gl:
        row["gl"] = gl
        row["label"] = "TRIAL row (estimates, diagnostics) on Gauss-Legendre nodes; no value of E_L1; P_ver only"
    row.update({"P_ver": [float(v) for v in total], "k_P_ver": [float(v) for v in ks * total],
                "parts": {name: [float(x) for x in v] for name, v in tot_parts.items()}, "closure_P2": closure,
                "seconds": {"exact": t2 - t0, "pointwise": t3 - t2}})
    worst = {fam: max(max(abs(x) for x in v) for v in p["checks"].values()) for fam, p in row["families"].items()}
    print("  check 1 (b by quadrature):", {fam: f"{p['check1_b_quadrature_error']:.1e}" for fam, p in row["families"].items()})
    print("  check 2 (pointwise against exact matrices, worst over k and the five forms):", {k: f"{v:.1e}" for k, v in worst.items()})
    pole = row["families"]["S"]["pole"]
    print(f"  check 3 (pole split against the direct sum): {max(abs(x) for x in pole['check3_split_rel']):.1e}")
    print(f"  check 4: <1|H4|1> = {pole['H4_of_state_1']:.8f} (omega_1 = {pole['omega_1']:+.6f}); R3's E4(2^3S) {e4_s:.8f}; "
          f"difference {pole['check4_H4_of_state_1_minus_E4_23S']:+.2e}; double-pole coefficient {pole['double_pole_coefficient']:+.6f}")
    print(f"  check 5 (the whole 3S^e part split at the pole against the direct one): "
          f"{max(abs(x) for x in pole['split']['check5_split_rel']):.1e}")
    if gl:
        li = low_integrals(row)
        row["low_integrals"] = li
        print("  guards of the k quadrature (worst over the edges K): " +
              ", ".join(f"{name} {max(abs(x) for x in v):.1e}" for name, v in li["guards"].items()), flush=True)
    else:
        print("  k:        " + "".join("%12g" % k for k in ks))
        print("  k P_ver:  " + "".join("%12.5f" % v for v in row["k_P_ver"]), flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


def pole_split(ks, omegas, beta, Y, Vw, Ww, qyp, hb_rr, hb_r1, hb_11, energy, e4, direct, hb_pole=None, charge=Z):
    """Run 28. The whole 3S^e part of P_ver split at the pole of its lowest pseudostate |1> (omega_1 < 0):
        c_f 3 s P_ver^S(k) = R(k) + amp_1 L(k) + amp_1^2 (Q0 + Q1 k),      amp_1 = -beta_1/(omega_1 + k),
    with u_reg = sum_{n>1} amp_n y_n and the forms of the docstring's formula taken apart:
        R  = hb_rr - E4 uu_rr - 2 k qb_rr + E bu_r - 2 qyu_r - (1/2) sum_{n>1} beta_n^2 omega_n^2/(omega_n + k)^2,
        L  = 2 hb_r1 - 4 k qb_r1 + E beta_1 - 2 (y_1.qy'),          qb_r1 = -(Z/4) <1|V|u_reg> + (1/2) <1|W|u_reg>,
        Q0 = hb_11 - E4 - omega_1^2/2,   Q1 = -2 <1|Q_B|1>
    (<1|u_reg> = 0, so the terms with E4 and with the constant of Q_B have no cross part). R and L are smooth
    in k across the pole. `direct` is c_f 3 s P_ver^S(k) as the row assembles it: check 5 is the sum against it.
    hb_pole = (hb of u_reg, hb of u_reg + t|1>) at k = -omega_1 gives L at the pole (rows on nodes only)."""
    om1, be1, y1 = float(omegas[0]), float(beta[0]), Y[:, 0]
    form = lambda A, c: np.einsum("ik,ij,jk->k", c, A, c)                         # noqa: E731
    amp = -beta[None, 1:] / (omegas[None, 1:] + ks[:, None])
    regc = Y[:, 1:] @ amp.T
    uu_r = np.sum(amp**2, axis=1)
    qb_rr = -energy / 2 * uu_r - charge / 4 * form(Vw, regc) + form(Ww, regc) / 2
    cross = lambda c: -charge / 4 * (y1 @ Vw @ c) + (y1 @ Ww @ c) / 2             # noqa: E731
    R = (hb_rr - e4 * uu_r - 2 * ks * qb_rr + energy * (amp @ beta[1:]) - 2 * (amp @ qyp[1:])
         - 0.5 * np.sum((beta[None, 1:] * omegas[None, 1:] / (omegas[None, 1:] + ks[:, None]))**2, axis=1))
    const = energy * be1 - 2 * float(qyp[0])
    L = 2 * hb_r1 - 4 * ks * cross(regc) + const
    qb11 = -energy / 2 - charge / 4 * float(y1 @ Vw @ y1) + float(y1 @ Ww @ y1) / 2
    Q0, Q1 = hb_11 - e4 - om1**2 / 2, -2 * qb11
    amp1 = -be1 / (om1 + ks)
    out = {"R": [float(x) for x in R], "L": [float(x) for x in L], "Q0": float(Q0), "Q1": float(Q1),
           "check5_split_rel": [float(x) for x in (R + amp1 * L + amp1**2 * (Q0 + Q1 * ks) - direct)
                                / (np.abs(R) + np.abs(amp1 * L) + np.abs(amp1**2 * (Q0 + Q1 * ks)))]}
    if hb_pole is not None:
        kp = -om1
        amp_p = -beta[1:] / (omegas[1:] + kp)
        tp = float(np.sqrt(np.sum(amp_p**2)))
        hb_r1_p = (hb_pole[1] - hb_pole[0] - tp**2 * hb_11) / (2 * tp)
        out.update(L_pole=float(2 * hb_r1_p - 4 * kp * cross(Y[:, 1:] @ amp_p) + const), hb_r1_pole=float(hb_r1_p),
                   hb_rr_pole=float(hb_pole[0]))
    return out


def low_integrals(row):
    """Run 28. F_ver(K) = f.p. int_0^K k P_ver(k) dk at the edges K of a row built with --gl.
    The families without a pole and the smooth part R of 3S^e: the row's Gauss-Legendre weights (nodes in ln k).
    The pole terms of 3S^e (omega_1 < 0, k0 = -omega_1; `pole_split`), with I1, I2, I3 = double_pole_kernels:
        int k amp_1 L dk            = -beta_1 [ sum_nodes w k (L(k) - L(k0))/(k - k0) + L(k0) I1(K) ]   (principal value),
        int k amp_1^2 (Q0 + Q1 k) dk = beta_1^2 [ Q0 I2(K) + Q1 I3(K) ]                                   (finite part).
    GUARDS (relative), the same node quadrature on pieces whose integral is known in closed form from the
    pseudostates: `square` and `uu` as el1_ver.low_integrals, over the pseudostates with omega > 0 of all
    families; `cross_1` and `cross_w`, the subtraction at the pole applied to L_t(k) = sum_{n>1} g_n/(omega_n + k)
    with g_n = beta_n^2 and beta_n^2 omega_n (the form L has), against
        P.V. int_0^K k L_t/(omega_1 + k) dk = sum_{n>1} g_n [omega_1 ln|1 + K/omega_1| - omega_n ln(1 + K/omega_n)]/(omega_1 - omega_n).
    Returns {"K", "F_ver", "families": {f: [...]}, "pole_terms": {...}, "guards": {name: [...]}}; all in the
    units of k P_ver (already divided by 3 s c_f)."""
    from el1_ver import _closed
    g = row["gl"]
    k, w = np.array(row["k"], float), np.array(g["weights"], float)
    edges, last = g["edges"], g["last"]
    s = row["s"]
    fam_F = {}
    sq_q, sq_c, uu_q, uu_c = (np.zeros(len(edges)) for _ in range(4))
    pole_terms, guards = {}, {}
    for fam, p in row["families"].items():
        cf3s = CONTRACTION[fam] * 3 * s
        om, be = np.array(p["omegas"], float), np.array(p["beta"], float)
        reg = om > 0
        sq = k * np.sum((be[None, reg] * om[None, reg] / (om[None, reg] + k[:, None]))**2, axis=1)
        uu = k * np.sum((be[None, reg] / (om[None, reg] + k[:, None]))**2, axis=1)
        for j, (K, m) in enumerate(zip(edges, last)):
            closed = _closed(K / om[reg])
            sq_q[j] += np.sum(w[:m] * sq[:m]) / cf3s
            sq_c[j] += np.sum(be[reg]**2 * om[reg]**2 * closed) / cf3s
            uu_q[j] += np.sum(w[:m] * uu[:m]) / cf3s
            uu_c[j] += np.sum(be[reg]**2 * closed) / cf3s
        if int(np.sum(~reg)) == 0:
            fam_F[fam] = [float(np.sum(w[:m] * k[:m] * np.array(p["P_ver"])[:m])) for m in last]
            continue
        assert int(np.sum(~reg)) == 1 and om[0] < 0, "one pseudostate below the reference state is expected"
        sp_ = p["pole"]["split"]
        om1, be1, k0 = float(om[0]), float(be[0]), -float(om[0])
        assert np.min(np.abs(k / k0 - 1)) > 1e-3, "a node sits on the pole"
        R, L, Lp = np.array(sp_["R"]), np.array(sp_["L"]), sp_["L_pole"]
        quot = (L - Lp) / (k - k0)
        tests = {"cross_1": be[1:]**2, "cross_w": be[1:]**2 * om[1:]}
        tq = {name: (np.sum(gn[None, :] / (om[None, 1:] + k[:, None]), axis=1) - np.sum(gn / (om[1:] + k0))) / (k - k0)
              for name, gn in tests.items()}
        smooth, cross, double = [], [], []
        guards.update({name: [] for name in tests})
        for K, m in zip(edges, last):
            i1, i2, i3 = (float(x) for x in double_pole_kernels(om1, K))
            smooth.append(float(np.sum(w[:m] * k[:m] * R[:m]) / cf3s))
            cross.append(float(-be1 * (np.sum(w[:m] * k[:m] * quot[:m]) + Lp * i1) / cf3s))
            double.append(float(be1**2 * (sp_["Q0"] * i2 + sp_["Q1"] * i3) / cf3s))
            lg1 = math.log(abs(1 + K / om1))
            for name, gn in tests.items():
                closed = np.sum(gn * (om1 * lg1 - om[1:] * np.log1p(K / om[1:])) / (om1 - om[1:]))
                quad = np.sum(w[:m] * k[:m] * tq[name][:m]) + np.sum(gn / (om[1:] + k0)) * i1
                guards[name].append(float(quad / closed - 1))
        pole_terms = {"smooth": smooth, "cross": cross, "double": double, "omega_1": om1, "beta_1": be1, "L_pole": Lp}
        fam_F[fam] = [a + b + c for a, b, c in zip(smooth, cross, double)]
    guards["square"] = [float(x) for x in sq_q / sq_c - 1]
    guards["uu"] = [float(x) for x in uu_q / uu_c - 1]
    return {"K": [float(e) for e in edges], "F_ver": [float(sum(fam_F[f][j] for f in fam_F)) for j in range(len(edges))],
            "families": fam_F, "pole_terms": pole_terms, "guards": guards}


def row_checks(row):
    """The worst of each built-in check of a stored row."""
    fams = row["families"]
    pole = fams["S"]["pole"]
    return {"check1": max(p["check1_b_quadrature_error"] for p in fams.values()),
            "check2": max(abs(x) for p in fams.values() for v in p["checks"].values() for x in v),
            "check3": max(abs(x) for x in pole["check3_split_rel"]),
            "check4": abs(pole["check4_H4_of_state_1_minus_E4_23S"]),
            "negative_omegas": {fam: p["negative_omegas"] for fam, p in fams.items()}}


def table(files, out=None):
    """The stored trial rows and, next to them, the exactly known P_ver of He+(1s) (run 1's
    hydrogen_el.responses at Z = 2) scaled by the density at the nucleus, B_1(2^3P)/(sqrt(2) Z^5). A pointwise
    look: no fit, no F(K), no value, nothing compared with a published number."""
    import flint
    import hydrogen_el as hel
    rows = [(pathlib.Path(f).stem, json.loads(pathlib.Path(f).read_text())) for f in files]
    rows = [t for t in rows if 0.0 not in t[1]["k"]]             # rows with k = 0 are read by `zero`
    rows.sort(key=lambda t: (t[1]["omega_s"], sum(p["N"] for p in t[1]["families"].values()), t[1]["order"]))
    b1 = json.loads((HERE / "el1_b1_c1_23P.json").read_text())["B1"]["value"]
    ratio = b1 / (math.sqrt(2) * Z**5)
    L = ["W3 run 27: P_ver(k) of helium 2^3P, the stored TRIAL rows of el1_p_ver.py (estimates; diagnostics; no value of",
         "E_L1 is formed; no F(K), no fit; nothing here is compared with a published number)", ""]
    for name, r in rows:
        ks = r["k"]
        old = flint.ctx.prec
        flint.ctx.prec = 256
        try:
            hyd = [float((flint.arb(k) * hel.responses(2, k, parts=(1,))["ver"]).mid()) for k in ks]
        finally:
            flint.ctx.prec = old
        fam, chk, pole = r["families"], row_checks(r), r["families"]["S"]["pole"]
        L.append(f"{name}: state Omega = {r['omega_s']} (N = {r['N_state']}); families Omega = {r['omega']}, rungs {r['rungs'][0]} to "
                 f"{r['rungs'][-1]}, N = " + " + ".join(str(p["N"]) for p in fam.values())
                 + f"; order {r['order']}, {r['points']} points; seconds " + " + ".join(f"{v:.0f}" for v in r["seconds"].values()))
        L.append("   check 1 (b by quadrature against the exact b): " + ", ".join(f"{k} {p['check1_b_quadrature_error']:.1e}" for k, p in fam.items())
                 + f";  closure of <P^2> {r['closure_P2']:.9f}")
        for k_, p in fam.items():
            L.append(f"   check 2, {k_:2s} (worst over k of pointwise/exact - 1): " + ", ".join(
                f"{key} {max(abs(x) for x in v):.1e}" for key, v in p["checks"].items()))
        L.append(f"   check 3 (pole split against the direct sum, worst over k): {chk['check3']:.1e}")
        L.append(f"   check 4: <1|H_B|1> + 2 omega_1 <1|Q_B|1> - omega_1^2/2 = {pole['H4_of_state_1']:.8f} (omega_1 = {pole['omega_1']:+.8f});"
                 f" R3's E4(2^3S) = {r['E4_23S_R3']:.8f}; difference {pole['check4_H4_of_state_1_minus_E4_23S']:+.2e}")
        n9 = CONTRACTION["S"] * 3 * r["s"]                      # 3 s c_f of the 3S^e family
        L.append(f"   the double pole: weight beta_1^2/(9 s) = {pole['beta_1']**2 / n9:.8f}, coefficient <1|H4|1> - E4(2^3P) = "
                 f"{pole['double_pole_coefficient']:+.6f} (E4(2^3P) = {r['E4']:.8f}); <1|H_B|1> = {pole['hb_11']:.8f}, <1|Q_B|1> = {pole['QB_11']:.8f}")
        L.append("   %-24s" % "k" + "".join("%12g" % k for k in ks))
        L.append("   %-24s" % "k P_ver" + "".join("%12.6f" % v for v in r["k_P_ver"]))
        for k_, p in fam.items():
            L.append("   %-24s" % f"  from {k_}" + "".join("%12.6f" % (k * v) for k, v in zip(ks, p["P_ver"])))
        L.append("   %-24s" % "He+(1s) exact, scaled" + "".join("%12.6f" % (ratio * v) for v in hyd))
        L.append("   %-24s" % "ratio to it" + "".join("%12.5f" % (v / (ratio * h)) for v, h in zip(r["k_P_ver"], hyd)))
        for pname, vals in r["parts"].items():
            L.append("   k * %-20s" % pname + "".join("%12.5f" % (k * v) for k, v in zip(ks, vals)))
        L.append("   %-24s" % "hb_rr/(9 s)" + "".join("%12.4e" % (v / n9) for v in pole["hb_rr"]))
        L.append("   %-24s" % "beta_1 hb_r1/(9 s)" + "".join("%12.4e" % (pole["beta_1"] * v / n9) for v in pole["hb_r1"]))
        L.append("   (the 3S^e family's H_B term is [hb_rr - 2 beta_1 hb_r1/(omega_1 + k) + beta_1^2 hb_11/(omega_1 + k)^2]/(9 s); the two lines"
                 " above are smooth in k across the pole at k = %.6f)" % -pole["omega_1"])
        L.append("")
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def sum_table(pwf_file, ver_file, out=None):
    """k P_L1 = k P_pwf + k P_ver of 2^3P from one stored row of el1_p_pwf.py and one of this file on the same
    state and families, next to the exact He+(1s) response (run 1) scaled by the density at the nucleus, and
    what is left after the four large-k terms with OUR constants: A_1 of the same state basis (the P_pwf row's
    A_1 from the H_A side), B_1, C_1 (el1_b1_c1_23P.json) and D_1 of rule D1P. The design of el1_ver.sum_table
    (run 10, NOTES.md 18e). A look at trial rows at single k: no F(K), no fit, no value of E_L1, and nothing is
    compared with a published number."""
    import flint
    import el1_p_pwf
    import hydrogen_el as hel
    pw, ve = json.loads(pathlib.Path(pwf_file).read_text()), json.loads(pathlib.Path(ver_file).read_text())
    for key in ("omega_s", "omega", "steep_omega", "rungs", "cross", "amax", "cplus", "spectators"):
        assert pw[key] == ve[key], key
    assert {f: p["N"] for f, p in pw["families"].items()} == {f: p["N"] for f, p in ve["families"].items()}
    ks = np.array(ve["k"])
    kpw, kve = el1_p_pwf.kp(pw, ks), np.array(ve["k_P_ver"])
    a1 = pw["s_side"]["A1_HA_side"]
    cst = json.loads((HERE / "el1_b1_c1_23P.json").read_text())
    b1, c1 = float(cst["B1"]["value"]), float(cst["C1"]["value"])
    d1 = float(json.loads((HERE / "el1_d1_23P.json").read_text())["rule"]["value"])
    ratio = b1 / (math.sqrt(2) * Z**5)
    hc = {k_: float(sp.N(v, 30)) for k_, v in hel.constants(2)[1].items()}
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        hy = [hel.responses(2, float(k), parts=(1,)) for k in ks]
        hpw = np.array([float((flint.arb(float(k)) * h["pwf"]).mid()) for k, h in zip(ks, hy)])
        hve = np.array([float((flint.arb(float(k)) * h["ver"]).mid()) for k, h in zip(ks, hy)])
    finally:
        flint.ctx.prec = old
    rest = ks * (kpw + kve - a1 - b1 / np.sqrt(ks)) - c1 * np.log(ks) - d1
    hrest = ks * (hpw + hve - hc["A"] - hc["B"] / np.sqrt(ks)) - hc["C"] * np.log(ks) - hc["D"]
    fmt = lambda v: "".join("%12.6f" % x for x in v)                              # noqa: E731
    L = ["W3 run 27: k P_L1 = k P_pwf + k P_ver of helium 2^3P on common TRIAL rows (estimates; diagnostics; no value of",
         "E_L1 is formed; no F(K), no fit; nothing here is compared with a published number)",
         f"rows: {pathlib.Path(pwf_file).name} (P_pwf, order {pw['order']}) and {pathlib.Path(ver_file).name} (P_ver, order "
         f"{ve['order']}); state Omega = {pw['omega_s']}, families N = " + " + ".join(str(p["N"]) for p in ve["families"].values()),
         f"our constants: A_1 = {a1:.9f} (this state basis, from the H_A side), B_1 = {b1:.9f}, C_1 = {c1:.9f}, D_1 = {d1:.7f} "
         f"(rule D1P); density ratio {ratio:.6f}", "",
         "%-34s" % "k" + "".join("%12g" % k for k in ks),
         "%-34s" % "k P_pwf" + fmt(kpw), "%-34s" % "k P_ver" + fmt(kve), "%-34s" % "k P_L1" + fmt(kpw + kve),
         "%-34s" % "k P_L1 - A_1" + fmt(kpw + kve - a1),
         "%-34s" % "He+: ratio (k P_L1 - A_1)" + fmt(ratio * (hpw + hve - hc["A"])),
         "%-34s" % "sqrt(k) (k P_L1 - A_1)   [B_1]" + fmt(np.sqrt(ks) * (kpw + kve - a1)),
         "%-34s" % "rest = k(kP_L1-A-B/sqrt k)-C ln k-D" + fmt(rest),
         "%-34s" % "He+: ratio * rest" + fmt(ratio * hrest),
         "%-34s" % "rest - ratio * rest(He+)" + fmt(rest - ratio * hrest), ""]
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def steps_table(pairs, out=None):
    """Differences of k P_ver between stored rows on the same k grid: [(base file, row file)]. Diagnostics."""
    L = ["W3 run 27: steps of k P_ver(k) of helium 2^3P between TRIAL rows of el1_p_ver.py (differences of rows; estimates;",
         "no value of E_L1; nothing compared with a published number)", ""]
    for base_file, row_file in pairs:
        base, row = (json.loads(pathlib.Path(f).read_text()) for f in (base_file, row_file))
        assert base["k"] == row["k"]
        if len(L) == 3:
            L.append("%-44s" % "k" + "".join("%11g" % k for k in base["k"]))
        name = f"{pathlib.Path(row_file).stem} - {pathlib.Path(base_file).stem}"
        L.append("%-44s" % name + "".join("%11.2e" % (a - b) for a, b in zip(row["k_P_ver"], base["k_P_ver"])))
        for fam in row["families"]:
            d = [k * (a - b) for k, a, b in zip(row["k"], row["families"][fam]["P_ver"], base["families"][fam]["P_ver"])]
            L.append("%-44s" % f"   from {fam}" + "".join("%11.2e" % v for v in d))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def zero_k_identity(omega_s, order=8, chunk=4000):
    """THE RESPONSE AT k = 0 FROM THE STATE ALONE. [H, R_i] = -d_i for R = r1vec + r2vec, so for an eigenfunction
    (E - H) R_i psi_m = d_i psi_m:  u_im(k = 0) = R_i psi_m exactly. Hence the pieces of P_ver(0) that a row takes
    from its three families are plain averages on the state (sums over i and m, divided by the norm summed
    over m):
        uu = <R psi|R psi>,   hb = <R psi|H_B|R psi>,   bu = <d psi|R psi> (= -3, Thomas-Reiche-Kuhn),
        qy = <Q_Y d psi|R psi>,
    here by quadrature (quadrature.symmetric_rule) with el1_ver.u_sums on the nine components R_i psi_m:
        d_ej (R_i psi_m) = delta_ij psi_m + R_i d_ej psi_m,     lap_e (R_i psi_m) = 2 d_ei psi_m + R_i lap_e psi_m.
    A row built with k = 0 in its grid must give these back up to the size of (H - E) psi of its state and what
    its families lack: a test of the whole assembly (all three families with their factors, the density of
    H_B on every tensor, the vector qy') that uses no published number. Returns the four averages, the parts of
    hb and the quadrature norm over the exact norm minus 1."""
    import quadrature as qd
    from el1_ver import u_sums
    from el2_p_a2 import psi_fields_p
    from hessian import Evaluator2
    from states import solve_state
    st = solve_state("2^3P", omega_s)
    ev = Evaluator2(st.float_coefficients())
    E0 = float(st.energy.mid())
    r1, r2, r, w, *_ = qd.symmetric_rule(order)
    acc = dict.fromkeys(NAMES + ("bu", "qy", "norm"), 0.0)
    eye = np.eye(3)
    for s0 in range(0, r1.size, chunk):
        sl = slice(s0, s0 + chunk)
        b1, b2, b, ww = r1[sl], r2[sl], r[sl], w[sl]
        x1, x2, xr = qd.frame(b1, b2, b)
        psi, grad, g, lap1, lap2, _ = psi_fields_p(ev, b1, b2, b)
        R = x1 + x2
        n = b1.size
        val = np.einsum("ni,nm->nim", R, psi).reshape(n, 9, 1)
        g1 = (np.einsum("ij,nm->nimj", eye, psi) + np.einsum("ni,nmj->nimj", R, grad[:, :, :3])).reshape(n, 9, 3, 1)
        g2 = (np.einsum("ij,nm->nimj", eye, psi) + np.einsum("ni,nmj->nimj", R, grad[:, :, 3:])).reshape(n, 9, 3, 1)
        l1 = (2 * np.einsum("nmi->nim", grad[:, :, :3]) + np.einsum("ni,nm->nim", R, lap1)).reshape(n, 9, 1)
        l2 = (2 * np.einsum("nmi->nim", grad[:, :, 3:]) + np.einsum("ni,nm->nim", R, lap2)).reshape(n, 9, 1)
        part = u_sums(val, g1, g2, l1, l2, b1, b2, b, xr / b[:, None], ww, E0)
        for name in NAMES:
            acc[name] += float(part[name][0])
        dR = np.einsum("nmi,ni,nm->n", g, R, psi)                               # sum_im d_i psi_m R_i psi_m
        acc["bu"] += float(np.sum(ww * dR))
        acc["qy"] += float(np.sum(ww * -0.25 * (Z / b1 + Z / b2 - 2 / b) * dR))
        acc["norm"] += float(np.sum(ww[:, None] * psi**2))
    norm = acc["norm"]
    parts = {name: acc[name] / norm for name in NAMES if name.startswith("hb")}
    return {"omega_s": omega_s, "order": order, "points": int(r1.size), "E": E0,
            "uu": acc["uu"] / norm, "hb": sum(parts.values()), "hb_parts": parts, "bu": acc["bu"] / norm, "qy": acc["qy"] / norm,
            "T_from_gradients": acc["t_grad"] / norm, "T_from_laplacians": acc["t_lap"] / norm,
            "norm_rel": norm / (3 * 2 * math.pi**2 * float(st.s.mid())) - 1}


def zero_k_check(row, ident):
    """A row with k = 0 in its grid against `zero_k_identity` of its state: the families' uu, hb, bu and qyu at
    k = 0 (each summed over the families with 1/(3 s c_f)) and the state's averages. Returns
    {name: (families, state, difference)}."""
    j = row["k"].index(0.0)
    energy, e4 = row["E"], row["E4"]
    fam = {"uu": -row["parts"]["minus_E4_uu"][j] / e4, "hb": row["parts"]["hb"][j]}
    q = row["parts"]["minus_2_QB_dpsi_u"][j]                                    # = E bu - 2 qyu
    bu = sum(float(np.sum(-np.array(p["beta"])**2 / np.array(p["omegas"]))) / (CONTRACTION[f] * 3 * row["s"])
             for f, p in row["families"].items())
    fam.update(bu=bu, qy=(energy * bu - q) / 2)
    return {name: (fam[name], ident[name], fam[name] - ident[name]) for name in ("uu", "hb", "bu", "qy")}


def double_pole_kernels(omega, K):
    """The k integrals of the three pole terms of k P_ver over (0, K) for a pseudostate at omega (any sign;
    for omega < 0 the pole k0 = -omega lies inside the range when K > k0):
        I1 = P.V. int_0^K k/(omega + k) dk        = K - omega ln|1 + K/omega|                      (el2_p_pl2.pv_kernel),
        I2 = f.p. int_0^K k/(omega + k)^2 dk      = ln|1 + K/omega| - K/(omega + K)               (= -d I1/d omega),
        I3 = f.p. int_0^K k^2/(omega + k)^2 dk    = K - 2 omega ln|1 + K/omega| + omega K/(omega + K).
    I2 and I3 are Hadamard finite parts: the derivative of the principal value with respect to the pole's
    position, which is what a first-order shift of the pole by H4 means (NOTES.md 34g). For omega > 0 they are
    the ordinary integrals. Run 27 applies them to no helium row (tested on made-up poles only)."""
    om = np.asarray(omega, float)
    lg = np.log(np.abs(1 + K / om))
    return K - om * lg, lg - K / (om + K), K - 2 * om * lg + om * K / (om + K)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    t = sub.add_parser("sum")
    t.add_argument("pwf")
    t.add_argument("ver")
    t.add_argument("--out")
    t = sub.add_parser("steps", help="differences of rows: pairs BASE ROW BASE ROW ...")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    t = sub.add_parser("zero", help="a row with k = 0 in its grid against the averages on its state alone")
    t.add_argument("row")
    t.add_argument("--order", type=int, nargs="*", default=[6, 8])
    t.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6, help="Omega of the 2^3P state")
    b.add_argument("--omega", type=int, default=3, help="Omega of the families' bulk sets (el2_p_pl2.families)")
    b.add_argument("--rungs", nargs="*", default=["5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"])
    b.add_argument("--steep-omega", type=int)
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cplus", type=int, default=0)
    b.add_argument("--cross", action="store_true")
    b.add_argument("--spectator", nargs="*", default=[])
    b.add_argument("--order", type=int, default=6, help="order of el2_helium.steep_rule")
    b.add_argument("--kgrid", nargs="*", type=float)
    b.add_argument("--gl", type=int, help="Gauss-Legendre nodes per panel of el1_ver.EDGES in place of a k grid (run 28); "
                   "stores the row's low integrals F_ver(K) with the pole terms in closed form")
    b.add_argument("--e4", type=float, help="<H4> of 2^3P (default: the E4 of rule D1P, el1_d1_23P.json)")
    b.add_argument("--chunk", type=int, default=400)
    b.add_argument("--workers", type=int, default=1)
    b.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "table":
        table(args.files, args.out)
    elif args.cmd == "sum":
        sum_table(args.pwf, args.ver, args.out)
    elif args.cmd == "steps":
        steps_table(list(zip(args.files[::2], args.files[1::2])), args.out)
    elif args.cmd == "zero":
        row = json.loads(pathlib.Path(args.row).read_text())
        out = {"label": "TRIAL diagnostics (estimates): the families' pieces of P_ver at k = 0 against averages on the state "
                        "alone (u = R psi); no value of E_L1; nothing compared with a published number",
               "row": pathlib.Path(args.row).name, "orders": {}}
        for order in args.order:
            ident = zero_k_identity(row["omega_s"], order=order)
            cmp_ = zero_k_check(row, ident)
            out["orders"][str(order)] = {"identity": ident, "families_state_difference": cmp_}
            print(f"order {order} ({ident['points']} points; norm {ident['norm_rel']:+.1e}; <u|T|u> from gradients and from "
                  f"Laplacians {ident['T_from_gradients']:.8f}, {ident['T_from_laplacians']:.8f}):")
            for name, (a, b, d) in cmp_.items():
                print(f"   {name:3s} families {a:+.9f}   state {b:+.9f}   difference {d:+.2e}   relative {d / b:+.1e}")
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
    else:
        build(args)


if __name__ == "__main__":
    main()
