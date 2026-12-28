#!/usr/bin/env python3
"""W3b run 1 (2026-12-28; EXPLORATORY under D-007): exact matrices on exchange-SYMMETRIC odd P functions, the
first brick of W3b's items 1 and 2 (NOTES.md 37a, 37g). No value of E_L is formed here.

Why. The label-resolved "cross" part of P_L2 and P_L3 of a triplet state needs the resolvent G_+ on functions
of the other exchange symmetry (NOTES.md 37a):
    cross = (1/2) <D psi|G_-|d psi> - (1/2) <D^- psi|G_+|d^- psi>,     D^- = D_1 - D_2,  d^- = d_1 - d_2.
For 2^3S the functions that d^- psi lives on are 1P^o-like,
    Phi+_m = r1_m phi(r1, r2, r12) + r2_m phi(r2, r1, r12),     phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2),
the functions of pstate.py with the sign of the exchange term turned. For an exchange-symmetric operator O
    <Phi+_f|O|Phi+_g> = 2 [<z1 phi_f|O|z1 phi_g> + <z1 phi_f|O|z2 phi_g'>]      (g' = g with the electrons swapped),
so every entry is pstate._PElements' "direct" element PLUS its "exchange" element, where pstate.build_components_p
and parallel_build._rows_p take the difference. Nothing else differs: the same element classes are called, the
same common factor is dropped (the norm of one component of Psi = sum x_f Phi+_f is 2 pi^2 x^T S x), and
H = T - Z V + W.

    S, T, V, W = sym_p.components_p_plus(basis, workers=4)

Tests (tests/test_w3b_sym_p.py; no published number in them): the overlap and the two potentials against a
quadrature of the Cartesian functions; the serial and the parallel builders agree entry by entry; with the sign
-1 the builder is pstate.build_components_p; the lowest eigenvalue of H on a small basis falls as the basis
grows, lies above our own E(2^3P) and below the He+(1s) threshold -2.

Added later in the same run (below; NOTES.md section 39d, 39e): the source vectors <Phi+|d^- psi> and
<Phi+|D^- psi> by quadrature (el2_lean's sums with two signs), a row on the symmetric functions read through
its sum rules (`trial`), and the two rows on the same primitives read through the label-resolved sums (`pair`).
NOT here: any logarithmic sum, any estimator, any production row.

    python helium/w3/sym_p.py trial --omega-s 6 --omega-p 4 --rungs 8 --out helium/w3/sym_p_trial_rows/S6_P4_r8.json
    python helium/w3/sym_p.py pair --omega-s 6 --omega-p 4 --rungs 8 --out helium/w3/sym_p_trial_rows/pair_S6_P4_r8.json
"""
import pathlib
import sys

import flint

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import parallel_build  # noqa: E402
from pstate import _PElements  # noqa: E402

_SIGN = {"value": 1}


def _rows(span):
    """parallel_build._rows_p with the exchange element added with the sign _SIGN (+1: symmetric functions)."""
    basis, el = parallel_build._STATE["p"], parallel_build._STATE["pel"]
    sign = _SIGN["value"]
    el.tables.clear()
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            d = el.pair(f, g, "direct")
            e = el.pair(f, g.swapped(), "exchange")
            row.append(tuple(parallel_build._pq(x + sign * y) for x, y in zip(d, e)))
        out.append((i, row))
    return out


def components_p_signed(basis, sign, workers=1):
    """(S, T, V, W) as fmpq_mat on Phi_m = r1_m phi + sign r2_m phi~ (sign = -1: pstate.build_components_p)."""
    if sign not in (1, -1):
        raise ValueError("sign must be +1 or -1")
    state = parallel_build._STATE
    state.clear()
    state.update({"p": basis, "pel": _PElements(max(f.a + f.b + f.c for f in basis))})
    _SIGN["value"] = sign
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    try:
        for i, row in parallel_build._run(_rows, parallel_build.row_groups(basis), workers):
            for offset, entry in enumerate(row):
                j = i + offset
                for M, (p, q) in zip(mats, entry):
                    M[i, j] = M[j, i] = flint.fmpq(p, q)
    finally:
        state.clear()
        _SIGN["value"] = 1
    return mats


def components_p_plus(basis, workers=1):
    """(S, T, V, W) on the exchange-symmetric functions Phi+ of the docstring."""
    return components_p_signed(basis, 1, workers)


# ------------------------------------------------------------------------------------------------
# the source vectors of P_L2 on either kind of function, for either sign between the two electrons' terms

def chunk_sums_signed(ev, arrays, r1, r2, r, w, tau):
    """el2_lean._chunk_sums with the second electron's terms weighted by tau (+1: el2_lean's own sums):
    the point vectors are built from g = (d_1 + tau d_2) psi, K g, lap_1 psi and tau lap_2 psi."""
    import numpy as np
    import quadrature as qd
    from el2_helium import _k_apply
    from hessian import cartesian_derivatives
    a, b, c, al, be = arrays
    _, grad, hess = cartesian_derivatives(ev, "S", r1, r2, r)
    grad, hess = grad[:, 0], hess[:, 0]
    lap1 = np.einsum("nii->n", hess[:, :3, :3])
    lap2 = np.einsum("nii->n", hess[:, 3:, 3:])
    g = grad[:, :3] + tau * grad[:, 3:]
    kg = _k_apply(g, r1, r2, r)
    v1, v2, _ = qd.frame(r1, r2, r)
    s1 = (r1**2 + (r - r2) * (r + r2)) / (2 * r)
    s2 = ((r1 - r2) * (r1 + r2) - r**2) / (2 * r)
    t = (r1**2 + r2**2 - r**2) / 2
    l1, l2, lr = np.log(r1)[:, None], np.log(r2)[:, None], np.log(r)[:, None]
    R1, R2 = r1[:, None], r2[:, None]
    P = np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2)          # phi
    Q = np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1)          # phi with the electrons swapped
    w1, w2 = w * lap1, tau * w * lap2
    FP = np.stack([w1, w1 * r1, w1 * s1 / r, w2 * t / r2**2, w2 * t / r2, w2 * s1 / r,
                   w * np.einsum("ni,ni->n", v1, g), w * np.einsum("ni,ni->n", v1, kg)], axis=1)
    FQ = np.stack([w1 * t / r1**2, w1 * t / r1, w1 * s2 / r, w2, w2 * r2, w2 * s2 / r,
                   w * np.einsum("ni,ni->n", v2, g), w * np.einsum("ni,ni->n", v2, kg)], axis=1)
    return P.T @ FP, Q.T @ FQ


def combine_signed(MP, MQ, arrays, sigma, tau):
    """a_p3, a_K, b (before the factors 1/3 and 1/(2 pi^2)) on Phi^sigma = r1 phi + sigma r2 phi~ for the sources
        d^tau = d_1 + tau d_2,   D_p3^tau = (1/2) (d_1 lap_1 + tau d_2 lap_2),
        D_K^tau = D_K,1 + tau D_K,2 = -(1/2) K d_2 - (tau/2) K d_1 = -(tau/2) K d^tau.
    The divergences of Phi^sigma are el2_lean's with the phi~ terms multiplied by -sigma (el2_lean has sigma = -1);
    `divergence_forms_signed` derives them in SymPy."""
    a, b, c, al, be = arrays
    p_part = (3 + a) * MP[:, 0] - al * MP[:, 1] + c * MP[:, 2] + b * MP[:, 3] - be * MP[:, 4] - c * MP[:, 5]
    q_part = b * MQ[:, 0] - be * MQ[:, 1] + c * MQ[:, 2] + (3 + a) * MQ[:, 3] - al * MQ[:, 4] - c * MQ[:, 5]
    a_p3 = -0.5 * (p_part + sigma * q_part)
    a_k = -0.5 * tau * (MP[:, 7] + sigma * MQ[:, 7])
    bq = MP[:, 6] + sigma * MQ[:, 6]
    return a_p3, a_k, bq


_W = {}


def _signed_worker(span):
    import numpy as np
    ev, arrays, (r1, r2, r, w), chunk, tau = (_W[k] for k in ("ev", "arrays", "rule", "chunk", "tau"))
    N = arrays[0].size
    MP, MQ = np.zeros((N, 8)), np.zeros((N, 8))
    for s in range(span[0], span[1], chunk):
        sl = slice(s, min(s + chunk, span[1]))
        p, q = chunk_sums_signed(ev, arrays, r1[sl], r2[sl], r[sl], w[sl], tau)
        MP += p
        MQ += q
    return MP, MQ


def source_vectors_signed(state, basis, rule, sigma, tau, chunk=2000, workers=1):
    """{"a", "b", "a_p3", "a_K"} of el2_lean.lean_source_vectors, generalised: <Phi^sigma_N|D^tau psi> and
    <Phi^sigma_N|d^tau psi> for an S state, each divided by 3 and by 2 pi^2. (sigma, tau) = (-1, +1) is
    el2_lean's case (the triplet rows); (+1, -1) is the case of the exchange-symmetric functions. For an
    antisymmetric psi the cases (+1, +1) and (-1, -1) vanish on a rule that is symmetric in the electrons.
    workers > 1: el2_lean's pool of forked workers over contiguous spans of the points (the result then
    differs from the serial one by the order of the additions only)."""
    import math
    import multiprocessing
    import numpy as np
    from el2_lean import _basis_arrays
    from hessian import Evaluator2
    if sigma not in (1, -1) or tau not in (1, -1):
        raise ValueError("sigma and tau must be +1 or -1")
    r1, r2, r, w = rule[:4]
    arrays = _basis_arrays(basis)
    _W.update(ev=Evaluator2(state.float_coefficients()), arrays=arrays, rule=(r1, r2, r, w), chunk=chunk, tau=tau)
    n = r1.size
    try:
        if workers <= 1:
            MP, MQ = _signed_worker((0, n))
        else:
            edges = np.linspace(0, n, 4 * workers + 1).astype(int)
            spans = [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]
            with multiprocessing.get_context("fork").Pool(workers) as pool:
                parts = pool.map(_signed_worker, spans)
            MP = sum(p for p, _ in parts)
            MQ = sum(q for _, q in parts)
    finally:
        _W.clear()
    a_p3, a_k, bq = combine_signed(MP, MQ, arrays, sigma, tau)
    scale = 1 / (3 * 2 * math.pi**2)
    return {"a": (a_p3 + a_k) * scale, "b": bq * scale, "a_p3": a_p3 * scale, "a_K": a_k * scale,
            "points": int(r1.size)}


def divergence_forms_signed():
    """SymPy: div_1 and div_2 of Phi^sigma = r1 phi(r1, r2, r) + sigma r2 phi(r2, r1, r), minus the forms that
    `combine_signed` uses. Returns the two residuals (each must simplify to 0 for a symbolic sigma)."""
    import sympy as sp
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    a, b, c = sp.symbols("a b c", integer=True, nonnegative=True)
    al, be = sp.symbols("alpha beta", positive=True)
    sg = sp.Symbol("sigma", real=True)
    r1 = sp.sqrt(x1**2 + y1**2 + z1**2)
    r2 = sp.sqrt(x2**2 + y2**2 + z2**2)
    r = sp.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
    phi = r1**a * r2**b * r**c * sp.exp(-al * r1 - be * r2)
    phit = r2**a * r1**b * r**c * sp.exp(-al * r2 - be * r1)
    c1, c2 = (x1, y1, z1), (x2, y2, z2)
    Phi = [c1[i] * phi + sg * c2[i] * phit for i in range(3)]
    div1 = sum(sp.diff(Phi[i], c1[i]) for i in range(3))
    div2 = sum(sp.diff(Phi[i], c2[i]) for i in range(3))
    s1 = (r1**2 + r**2 - r2**2) / (2 * r)
    s2 = (r1**2 - r2**2 - r**2) / (2 * r)
    t = (r1**2 + r2**2 - r**2) / 2
    f1 = phi * (3 + a - al * r1 + c * s1 / r) + sg * phit * ((b / r1 - be) * t / r1 + c * s2 / r)
    f2 = phi * ((b / r2 - be) * t / r2 - c * s1 / r) + sg * phit * (3 + a - al * r2 - c * s2 / r)
    return div1 - f1, div2 - f2


# ------------------------------------------------------------------------------------------------
# the exact vector b = <Phi^sigma|(d_1 + tau d_2) psi> (sigma = -tau), for check 1 and check 2 of a row

_GRAD_TERMS = {}


def gradient_terms_signed(tau):
    """bethe_log.gradient_terms with the second electron's gradient multiplied by tau: the rotational average of
    z1 [(grad_1 + tau grad_2) phi_f]_z / phi_f as [(coefficient, p, q, s)]. tau = +1 is bethe_log's own kernel
    (tested equal); for tau = -1 the r12 terms of the two gradients add where they cancelled, so the kernel has
    terms in r12^-2, each with the factor c of phi_f."""
    if tau not in _GRAD_TERMS:
        import sympy as sp
        from pstate import _SYM, _add, _angular_average, _dot, _monomial_terms, _r1, _r2, _r12, _scale, _z1
        _, _, _, _, _, ap, bp, cp, alp, bep = _SYM
        d1 = ap / _r1 - alp
        d2 = bp / _r2 - bep
        d12 = cp / _r12
        rel = {"R1": sp.Integer(1), "R2": sp.Integer(-1)}
        grad1 = _add(_scale(d1 / _r1, {"R1": 1}), _scale(d12 / _r12, rel))
        grad2 = _add(_scale(d2 / _r2, {"R2": 1}), _scale(-d12 / _r12, rel))
        total = _add(grad1, _scale(sp.Integer(tau), grad2))
        z_component = _dot(total, {"Z": sp.Integer(1)})
        _GRAD_TERMS[tau] = tuple(_monomial_terms(_angular_average(_z1 * z_component)))
    return _GRAD_TERMS[tau]


def gradient_matrix_signed(p_basis, s_basis, tau, workers=1):
    """Exact G[g, f] = <Phi^sigma_g,z|(d/dz1 + tau d/dz2)|phi_f - phi_f(swapped)> / (2 pi^2) with sigma = -tau, as
    fmpq_mat. By exchange symmetry <Phi^sigma_g|d^tau|psi_f> = (1 - sigma tau) [kappa(g, f) - kappa(g, f~)] with
    kappa(g, f) = <z1 phi_g|(d/dz1 + tau d/dz2)|phi_f> (it vanishes for sigma = tau), so the entries are
    bethe_log.gradient_matrix's with the signed kernel; parallel_build's row function is used as it is.
    tau = +1: parallel_build.gradient_matrix (tested equal)."""
    from bethe_log import _GradElements
    from pstate import _exactify
    if tau not in (1, -1):
        raise ValueError("tau must be +1 or -1")
    top = max(f.a + f.b + f.c for f in p_basis) + max(f.a + f.b + f.c for f in s_basis)
    el = _GradElements(top + 10)
    el.terms = [(_exactify(coeff), p, q, s) for coeff, p, q, s in gradient_terms_signed(tau)]
    state = parallel_build._STATE
    state.clear()
    state.update({"p": p_basis, "s": s_basis, "gel": el})
    G = flint.fmpq_mat(len(p_basis), len(s_basis))
    try:
        for i, row in parallel_build._run(parallel_build._rows_g, parallel_build.row_groups(p_basis), workers):
            for j, (p, q) in enumerate(row):
                G[i, j] = flint.fmpq(p, q)
    finally:
        state.clear()
    return G


def gradient_vector_signed(p_basis, s_basis, x, tau, prec=512, workers=1):
    """b = G x as an arb column (x: the S state's coefficients): the exact <Phi^sigma|d^tau psi>, sigma = -tau."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        G = flint.arb_mat(gradient_matrix_signed(p_basis, s_basis, tau, workers))
        return G * flint.arb_mat([[v] for v in x])
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------
# a trial row on the exchange-symmetric functions, read through its sum rules only (no value is formed)

def minus_targets(state, n=8, chunk=20000):
    """What the sums of a row on the symmetric functions must tend to, from the state alone (quadrature):
        sum_w      -> <d^- psi . d^- psi>,   d^- = d_1 - d_2,
        closure_K  -> -(1/2) <d^- psi|K|d^- psi> = -(A_cross - A_direct)      (el2_split.label_row's two A),
        D_K        -> -(D_cross - D_direct)                                    (el2_split.label_row's two D),
        trk        -> 2  (Thomas-Reiche-Kuhn for r_1 - r_2: [H, r_1 - r_2] = -d^-, the same double commutator).
    The signs: D_K^- = D_K,1 - D_K,2 = +(1/2) K d^-, and the cross part is (1/2) [<D G_- d> - <D^- G_+ d^->]."""
    import numpy as np
    import quadrature as qd
    from el2_split import label_row
    from hessian import Evaluator2, cartesian_derivatives
    lab = label_row(state, n)
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    norm = dd = 0.0
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, _ = cartesian_derivatives(ev, "S", r1[sl], r2[sl], r[sl])
        g = grad[:, 0, :3] - grad[:, 0, 3:]
        norm += float(np.sum(w[sl] * psi[:, 0]**2))
        dd += float(np.sum(w[sl] * np.einsum("ni,ni->n", g, g)))
    return {"sum_w": dd / norm, "closure_K": -(lab["A_cross"] - lab["A_direct"]),
            "D_K": -(lab["D_cross"] - lab["D_direct"]), "trk": 2.0, "order": n, "omega": state.omega}


def minus_row(state, basis, rule, workers=1):
    """A row of <D^- psi|G_+|d^- psi> on the exchange-symmetric functions of `basis`: the spectrum of
    H = T - 2 V + W on Phi+ and the projections of b = <Phi+|d^- psi>, a = <Phi+|D^- psi> and a_K. Returns the
    row with its four sums (el2_pl2's and el2_split's definitions, with these vectors)."""
    return signed_row(state, basis, rule, 1, workers)


def signed_row(state, basis, rule, sigma, workers=1):
    """The row on Phi^sigma with the sources of the matching sign tau = -sigma (sigma = -1: the triplet row of
    el2_pl2.py, <D psi|G_-|d psi>; sigma = +1: <D^- psi|G_+|d^- psi>). As in el2_pl2.py, beta is the projection
    of the EXACT b of that sign, the a vectors are by quadrature, and the row carries checks 1, 2 and 3."""
    import numpy as np
    import el2_pl2
    S, T, V, W = components_p_signed(basis, sigma, workers=workers)
    H = T - 2 * V + W
    vec = source_vectors_signed(state, basis, rule, sigma, -sigma, workers=workers)
    s = float(state.s.mid())
    # the exact b (el2_pl2's checks 1 and 2: the only vector with an exact value, here for either sign)
    bx = gradient_vector_signed(basis, state.basis, state.x, -sigma, workers=workers)
    bx = [bx[i, 0] for i in range(len(basis))]
    bxf = np.array([float(v.mid()) for v in bx])
    b_err = {}
    for key in sorted({(str(f.alpha), str(f.beta)) for f in basis}, key=lambda t: (float(eval(t[0])), t[1])):
        idx = [i for i, f in enumerate(basis) if (str(f.alpha), str(f.beta)) == key]
        b_err[f"{key[0]}, {key[1]}"] = float(np.max(np.abs(vec["b"][idx] - bxf[idx])) / np.max(np.abs(bxf[idx])))
    omegas, (alpha, beta, beta_q, alpha_k), info = el2_pl2.spectrum(
        H, S, state.energy, [list(vec["a"]), bx, list(vec["b"]), list(vec["a_K"])])
    ks = np.array(el2_pl2.KGRID)
    j_exact = 3 * np.sum(beta**2 / (omegas + ks[:, None]), axis=1) / s
    j_quad = 3 * np.sum(beta_q**2 / (omegas + ks[:, None]), axis=1) / s
    kcheck = [0.1, 100.0, 1e4]
    j_direct = el2_pl2.direct_j(H, S, state.energy, bx, kcheck, state.s)       # check 3: a 512-bit solve
    j_spec = [float(3 * np.sum(beta**2 / (omegas + k)) / s) for k in kcheck]
    wgt = 3 * beta**2 / s
    return {"N": len(basis), "s": s, "omega_s": state.omega, "points": vec["points"],
            "check1_b_quadrature_error": b_err, "check1": max(b_err.values()),
            "check2": float(np.max(np.abs(j_quad / j_exact - 1))),
            "check3": max(abs(x / y - 1) for x, y in zip(j_spec, j_direct)),
            "trk": (2 / 3) * float(np.sum(wgt / omegas)), "sum_w": float(np.sum(wgt)),
            "closure": -3 * float(np.sum(alpha * beta)) / s,
            "closure_K": -3 * float(np.sum(alpha_k * beta)) / s,
            "D_K": 3 * float(np.sum(alpha_k * beta * omegas)) / s,
            "closure_p3": -3 * float(np.sum((alpha - alpha_k) * beta)) / s,
            "D_p3": 3 * float(np.sum((alpha - alpha_k) * beta * omegas)) / s, "sigma": sigma,
            "omega_min": float(omegas.min()), "omega_max": float(omegas.max()), "spectrum_info": info,
            "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha],
            "beta": [float(x) for x in beta], "alpha_K": [float(x) for x in alpha_k]}


def trial(args):
    import json
    import time
    import el2_helium as el2
    import el2_pl2
    from states import solve_state
    st = solve_state("2^3S", args.omega_s)
    ladder = ["5"] + el2_pl2.LADDER[:args.rungs]
    basis = el2_pl2.family_basis(args.omega_p, ladder, 1, 1, ("4/5", "5/2"), False)
    rule = el2.steep_rule(args.order, el2_pl2.steep_radii(ladder, 64.0))
    t0 = time.time()
    row = minus_row(st, basis, rule, workers=args.workers)
    tgt = minus_targets(st, args.target_order)
    row["seconds"] = time.time() - t0
    row["targets"] = tgt
    row["label"] = ("W3b run 1, exploratory TRIAL row on exchange-symmetric functions: read through its sum rules "
                    "only; no logarithmic sum, no value")
    print(f"2^3S Omega_S = {args.omega_s}, symmetric family Omega_P = {args.omega_p}, ladder {ladder[0]} to {ladder[-1]}: "
          f"N = {row['N']}, {row['points']} points, {row['seconds']:.0f} s; lowest omega {row['omega_min']:.6f}")
    for k in ("trk", "sum_w", "closure_K", "D_K"):
        print(f"   {k:10s} row {row[k]:+.9f}   target {tgt[k]:+.9f}   row/target - 1 = {row[k] / tgt[k] - 1:+.2e}")
    print(f"   checks 1, 2, 3 (el2_pl2.py's, with the exact b): {row['check1']:.1e}, {row['check2']:.1e}, {row['check3']:.1e}")
    if args.out:
        # scalars only: no array of the response is stored before an estimator for it is pushed
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps({k: v for k, v in row.items() if not isinstance(v, list)},
                                                     indent=1) + "\n")


def label_sums_of_a_pair(minus, plus):
    """The label-resolved sums from the two rows on the SAME primitives (sigma = -1 and sigma = +1), with
    cross = (1/2) [row(-) - row(+)] and direct = (1/2) [row(-) + row(+)] (NOTES.md 37a):
        K term:               A_direct, D_direct (targets: el2_split.label_row's A_direct, D_direct = Q10),
                              A_cross,  D_cross,
        one-electron current: A_cross (target P3_A_cross), D_cross (target P3_D_cross, which has no other sum
                              check: each row's own D_p3 grows with the basis like the square root of its top
                              energy, and only the difference of the two rows can converge).
    No logarithmic sum is formed here."""
    return {"K_A_direct": 0.5 * (minus["closure_K"] + plus["closure_K"]),
            "K_D_direct": 0.5 * (minus["D_K"] + plus["D_K"]),
            "K_A_cross": 0.5 * (minus["closure_K"] - plus["closure_K"]),
            "K_D_cross": 0.5 * (minus["D_K"] - plus["D_K"]),
            "P3_A_cross": 0.5 * (minus["closure_p3"] - plus["closure_p3"]),
            "P3_D_cross": 0.5 * (minus["D_p3"] - plus["D_p3"]),
            "D_p3_minus_row": minus["D_p3"], "D_p3_plus_row": plus["D_p3"]}


def pair(args):
    """Both rows on the same primitives, read through the label-resolved sum rules only (no value is formed)."""
    import json
    import time
    import el2_helium as el2
    import el2_pl2
    from el2_split import label_row
    from states import solve_state
    st = solve_state("2^3S", args.omega_s)
    ladder = ["5"] + el2_pl2.LADDER[:args.rungs]
    basis = el2_pl2.family_basis(args.omega_p, ladder, 1, 1, ("4/5", "5/2"), False)
    rule = el2.steep_rule(args.order, el2_pl2.steep_radii(ladder, 64.0))
    t0 = time.time()
    rows = {sg: signed_row(st, basis, rule, sg, workers=args.workers) for sg in (-1, 1)}
    lab = label_row(st, args.target_order)
    sums = label_sums_of_a_pair(rows[-1], rows[1])
    tgt = {"K_A_direct": lab["A_direct"], "K_D_direct": lab["D_direct"], "K_A_cross": lab["A_cross"],
           "K_D_cross": lab["D_cross"], "P3_A_cross": lab["P3_A_cross"], "P3_D_cross": lab["P3_D_cross"]}
    out = {"label": "W3b run 1, exploratory TRIAL: the two rows on the same primitives, read through the "
                    "label-resolved sum rules only; no logarithmic sum, no value",
           "omega_s": args.omega_s, "omega_p": args.omega_p, "ladder": ladder, "order": args.order, "N": len(basis),
           "seconds": time.time() - t0, "sums": sums, "targets": tgt,
           "rows": {"minus": {k: v for k, v in rows[-1].items() if not isinstance(v, list)},
                    "plus": {k: v for k, v in rows[1].items() if not isinstance(v, list)}}}
    print(f"2^3S Omega_S = {args.omega_s}, family Omega_P = {args.omega_p}, ladder {ladder[0]} to {ladder[-1]}: "
          f"N = {len(basis)}, {rows[1]['points']} points, {out['seconds']:.0f} s; top energy {rows[1]['omega_max']:.3e}")
    for k, t in tgt.items():
        print(f"   {k:11s} pair of rows {sums[k]:+.9f}   state alone {t:+.9f}   difference {sums[k] - t:+.2e}")
    for name, sg in (("antisymmetric", -1), ("symmetric", 1)):
        print(f"   checks 1, 2, 3 of the {name} row (el2_pl2.py's, with the exact b of its sign): "
              f"{rows[sg]['check1']:.1e}, {rows[sg]['check2']:.1e}, {rows[sg]['check3']:.1e}")
    print(f"   each row's own D_p3: {sums['D_p3_minus_row']:+.6f} (antisymmetric), {sums['D_p3_plus_row']:+.6f} (symmetric)")
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("trial", "pair"):
        t = sub.add_parser(name)
        t.add_argument("--omega-s", type=int, default=6)
        t.add_argument("--omega-p", type=int, default=4)
        t.add_argument("--rungs", type=int, default=6)
        t.add_argument("--order", type=int, default=8)
        t.add_argument("--target-order", type=int, default=8)
        t.add_argument("--workers", type=int, default=2)
        t.add_argument("--out")
    args = ap.parse_args()
    {"trial": trial, "pair": pair}[args.cmd](args)
