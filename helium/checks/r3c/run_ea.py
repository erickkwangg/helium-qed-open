"""R3c (blind checker): E'_A of P06 for helium 2³S, the second-order term with H'_A, own route.

P06 (arXiv:physics/0610122v3) writes E'_A = < H'_A (E - H)'^{-1} H'_A > with H'_A given in its
eq. label `11`. I do not use that explicit form. H'_A comes from H_A (the spin-independent part of
H^(4), eq. label `03`) by a transformation that leaves the sum of first- and second-order terms
unchanged: H'_A psi = H_A psi - (H - E) Q psi. I derived (by hand-free reasoning written in
helium/checks/r3c/NOTES.md and checked by the SymPy script derive_ha.py) that
Q = -(Z/4)(1/r1 + 1/r2) + 1/(2 r) reproduces eq. label `11` term by term. For a basis function
phi_i, the matrix element is computed in the hermitian form

  b_i = <phi_i|H'_A|psi> = <phi_i|H_A|psi> - <(H - E) phi_i | Q psi>,
  <phi_i|H_A|psi> = -(1/8) sum_a <lap_a phi_i | lap_a psi> + (pi Z/2) sum_a <phi_i|delta(r_a)|psi>
                    - (1/2) <phi_i| p1^i (delta^ij/r + r^i r^j/r^3) p2^j |psi>   (+ pi delta(r): 0),

which needs no derivative of a singular function. Then E'_A = b^T (E S - H)'^{-1} b over the
same triplet-S basis (bordered linear system that projects out psi), in arb arithmetic.

Run:  python helium/checks/r3c/run_ea.py helium/checks/r3c/cache/2S3_single_10.json [quad] [--save]
(--save, run 2: also writes out/ea_<kind>_<omega>_<quad>.json)
Estimates (double-precision quadrature for b; 256-bit linear algebra).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402

Z = 2.0
P06 = False       # b from P06's explicit H'_A psi (quadrature names ending in '_p06')
DT = np.float64   # set to np.longdouble by the quadrature names ending in '_ld' (80-bit on x86-64)


def prim_arrays(prims):
    """Antisymmetrized basis as 2N signed primitives."""
    A = []
    for i, (a, b, c, al, be) in enumerate(prims):
        A.append((i, 1.0, a, b, c, al, be))
        A.append((i, -1.0, b, a, c, be, al))
    idx = np.array([t[0] for t in A])
    sg = np.array([t[1] for t in A], dtype=DT)
    a = np.array([t[2] for t in A], dtype=DT)
    b = np.array([t[3] for t in A], dtype=DT)
    c = np.array([t[4] for t in A], dtype=DT)
    # exponents are rationals p/q: form them in the working precision
    al = np.array([DT(int(str(t[5]).split("/")[0])) / DT(int(str(t[5]).split("/")[1])) if "/" in str(t[5])
                   else DT(t[5]) for t in A], dtype=DT)
    be = np.array([DT(int(str(t[6]).split("/")[0])) / DT(int(str(t[6]).split("/")[1])) if "/" in str(t[6])
                   else DT(t[6]) for t in A], dtype=DT)
    return idx, sg, a, b, c, al, be


def basis_scalars(P, N, r1, r2, r):
    """For every basis function: value, phi_1, phi_2, phi_r, lap1, lap2 at the points, (N, M)."""
    idx, sg, a, b, c, al, be = P
    l1, l2, l3 = np.log(r1), np.log(r2), np.log(r)
    f = sg[:, None] * np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3
                             - al[:, None] * r1 - be[:, None] * r2)
    L1 = a[:, None] / r1 - al[:, None]
    L2 = b[:, None] / r2 - be[:, None]
    Lr = c[:, None] / r
    c1r = (r1 * r1 - r2 * r2 + r * r) / (2 * r1 * r)
    c2r = (r1 * r1 - r2 * r2 - r * r) / (2 * r2 * r)
    f1, f2, fr = L1 * f, L2 * f, Lr * f
    f11 = (L1 * L1 - a[:, None] / r1 ** 2) * f
    f22 = (L2 * L2 - b[:, None] / r2 ** 2) * f
    frr = (Lr * Lr - c[:, None] / r ** 2) * f
    lap1 = f11 + frr + 2 * c1r * L1 * Lr * f + 2 * f1 / r1 + 2 * fr / r
    lap2 = f22 + frr - 2 * c2r * L2 * Lr * f + 2 * f2 / r2 + 2 * fr / r
    # prim_arrays lists the two signed primitives of basis function i at rows 2i and 2i + 1
    # (run 2: this pair sum replaces a slower np.add.at; same numbers up to the order of two terms)
    assert np.array_equal(idx[0::2], np.arange(N)) and np.array_equal(idx[1::2], np.arange(N))
    return [arr[0::2] + arr[1::2] for arr in (f, f1, f2, fr, lap1, lap2)]


def b_vector(state, prims, quad, chunk=1500):
    N = len(prims)
    P = prim_arrays(prims)
    x = np.array([DT(v) for v in state["x_str"]], dtype=DT) / np.sqrt(DT(state["norm"]))
    E = DT(state["E_str"])
    r1q, r2q, rq, wq = (np.asarray(v, dtype=DT) for v in quad)
    b = np.zeros(N, dtype=DT)
    parts = {k: np.zeros(N, dtype=DT) for k in ("p4", "breit", "Q", "delta", "d")}
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            f, f1, f2, fr, lap1, lap2 = basis_scalars(P, N, r1, r2, r)
            p, p1, p2, pr, pl1, pl2 = (x @ f, x @ f1, x @ f2, x @ fr, x @ lap1, x @ lap2)
            c1r = (r1 * r1 - r2 * r2 + r * r) / (2 * r1 * r)
            c2r = (r1 * r1 - r2 * r2 - r * r) / (2 * r2 * r)
            c12 = (r1 * r1 + r2 * r2 - r * r) / (2 * r1 * r2)
            # p^4 part
            parts["p4"] += (-(1 / 8) * (lap1 * pl1 + lap2 * pl2)) @ w
            # Breit (orbit-orbit): -(1/4)[grad1 phi.O.grad2 psi + grad2 phi.O.grad1 psi], O v = (v + n(n.v))/r
            d12 = f1 * p2 * c12 - f1 * pr * c1r + fr * p2 * c2r - fr * pr       # grad1 phi . grad2 psi
            d21 = p1 * f2 * c12 - p1 * fr * c1r + pr * f2 * c2r - pr * fr       # grad1 psi . grad2 phi
            n1f = f1 * c1r + fr
            n2p = p2 * c2r - pr
            n1p = p1 * c1r + pr
            n2f = f2 * c2r - fr
            breit = (d12 + n1f * n2p + d21 + n1p * n2f) / r
            parts["breit"] += (-0.25 * breit) @ w
            # -<(H - E) phi | Q psi>, Q = -(Z/4)(1/r1 + 1/r2) + 1/(2r)
            V = -Z / r1 - Z / r2 + 1 / r
            HEf = -0.5 * (lap1 + lap2) + (V - E) * f
            Qpsi = (-(Z / 4) * (1 / r1 + 1 / r2) + 0.5 / r) * p
            parts["Q"] += (-HEf * Qpsi) @ w
            # run 3: the term the hermitian form leaves out, d_i = -<phi_i|Q (H - E) psi>; zero for an
            # exact psi. Kept apart: b (the sum of the four parts above and 'delta') is unchanged.
            HEpsi = -0.5 * (pl1 + pl2) + (V - E) * p
            parts["d"] += (-f * ((-(Z / 4) * (1 / r1 + 1 / r2) + 0.5 / r) * HEpsi)) @ w
    # (pi Z / 2) sum_a <phi|delta(r_a)|psi> = pi Z <phi|delta(r1)|psi> (both antisymmetric)
    xr, wr = (np.asarray(v, dtype=DT) for v in ops._composite(ops.R_BREAKS, 48))
    idx, sg, a, bb, c, al, be = P
    keep = a == 0                      # phi(r1 = 0, r2 = rho, r = rho): only primitives with a = 0
    vals = sg[keep, None] * xr[None, :] ** (bb[keep, None] + c[keep, None]) * np.exp(-be[keep, None] * xr[None, :])
    f0 = np.zeros((N, len(xr)), dtype=DT)
    np.add.at(f0, idx[keep], vals)
    psi0 = x @ f0
    PI = DT("3.14159265358979323846264338327950288")
    parts["delta"] = PI * Z * 4 * PI * (f0 * psi0) @ (wr * xr * xr)
    for k in ("p4", "breit", "Q", "delta"):
        b += parts[k]
    return b, parts


def b_vector_p06(state, prims, quad, chunk=2000):
    """b_i = integral of phi_i times h = H'_A psi in P06's explicit form (p06form.py)."""
    import p06form
    N = len(prims)
    P = prim_arrays(prims)
    r1q, r2q, rq, wq = quad
    b = np.zeros(N)
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            h = p06form.h_values(state, r1, r2, r)
            f = basis_scalars(P, N, r1, r2, r)[0]
            b += f @ (w * h)
    return b


def b_vector_p06_ld(state, prims, quad, chunk=1500):
    """Run 3: b_i = Int phi_i h with h = H'_A psi in P06's explicit form (p06form.py) computed in double
    at each point, and phi_i, the products and the sums in long double. Errors of h at a point are the
    same for every basis function, so the near-null directions of S do not amplify them; only the
    per-function rounding of the sums (long double here) is amplified (NOTES.md section 4d)."""
    import p06form
    N = len(prims)
    P = prim_arrays(prims)
    idx, sg, a, bb, c, al, be = P
    r1q, r2q, rq, wq = quad
    b = np.zeros(N, dtype=DT)
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            h = p06form.h_values(state, r1, r2, r)                  # double
            x1, x2, x3 = (np.asarray(v, dtype=DT) for v in (r1, r2, r))
            f = sg[:, None] * np.exp(a[:, None] * np.log(x1) + bb[:, None] * np.log(x2) + c[:, None] * np.log(x3)
                                     - al[:, None] * x1 - be[:, None] * x2)
            f = f[0::2] + f[1::2]
            b += f @ (np.asarray(w, dtype=DT) * np.asarray(h, dtype=DT))
    return b


def second_order(state_path, b):
    """E'_A for one b vector (kept for the run-1 calls); see second_order_many."""
    vals, proj = second_order_many(state_path, [b])
    return vals[0], proj


def second_order_many(state_path, bs):
    """E'_A = b^T (E S - H)'^{-1} b for several b vectors with one bordered solve (run 2)."""
    import flint
    from solver import Primitive, build_matrices
    from integrals import to_fmpq
    with open(state_path) as fh:
        d = json.load(fh)
    basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in d["primitives"]]
    H, S = build_matrices(basis, 2, triplet=True)
    flint.ctx.prec = 320
    N = len(basis)
    E = flint.arb(d["energy"])
    xa = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
    xSx = (xa.transpose() * Sa * xa)[0, 0]
    two_pi2 = 2 * flint.arb.pi() ** 2
    xhat = xa * (1 / (two_pi2 * xSx).sqrt())       # true-normalized coefficients
    Sx = Sa * xhat * two_pi2                           # true S times xhat
    M = flint.arb_mat(N + 1, N + 1)
    A = (Sa * E - Ha) * two_pi2
    for i in range(N):
        for j in range(N):
            M[i, j] = A[i, j]
        M[i, N] = Sx[i, 0]
        M[N, i] = Sx[i, 0]
    K = len(bs)
    rhs = flint.arb_mat(N + 1, K)
    bas, projs = [], []
    for k, b in enumerate(bs):
        ba = flint.arb_mat([[flint.arb(np.format_float_positional(v, precision=30, unique=False))]
                            for v in b])
        proj = (xhat.transpose() * ba)[0, 0]
        bp = ba - Sx * proj
        for i in range(N):
            rhs[i, k] = bp[i, 0]
        bas.append(ba)
        projs.append(proj)
    sol = M.solve(rhs, nonstop=True)
    vals = []
    for k in range(K):
        y = flint.arb_mat([[sol[i, k].mid()] for i in range(N)])
        vals.append(float((bas[k].transpose() * y)[0, 0].mid()))
    return vals, float(projs[0].mid())


def first_order(state_path, v):
    """<psi|v> for a vector v_i = <phi_i|g> (true-normalized psi), in arb (run 3)."""
    import flint
    with open(state_path) as fh:
        d = json.load(fh)
    flint.ctx.prec = 320
    from solver import Primitive, build_matrices
    from integrals import to_fmpq
    basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in d["primitives"]]
    S = build_matrices(basis, 2, triplet=True)[1]
    xa = flint.arb_mat([[flint.arb(s)] for s in d["x"]])
    xSx = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
    xhat = xa * (1 / (2 * flint.arb.pi() ** 2 * xSx).sqrt())
    va = flint.arb_mat([[flint.arb(np.format_float_positional(t, precision=30, unique=False))] for t in v])
    return float((xhat.transpose() * va)[0, 0].mid())


T0 = time.time()


def main():
    path = sys.argv[1]
    quad = sys.argv[2] if len(sys.argv) > 2 else "std"
    global DT
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    global P06
    P06LD = quad.endswith("_p06ld")          # run 3: P06's form, h in double, b in long double
    if P06LD:
        quad = quad[:-6]
        DT = np.longdouble
    P06 = quad.endswith("_p06")
    if P06:
        quad = quad[:-4]
    if quad.endswith("_ld"):
        DT = np.longdouble
        quad = quad[:-3]
    if quad == "std":
        q = ops.rule(nR=16, nq=16, nr=32)
    elif quad == "fine":
        q = ops.rule(nR=22, nq=22, nr=44, q_levels=16)
    elif quad == "ladder":
        q = ops.rule(nR=10, nq=10, nr=20, graded0=11)
    elif quad == "ladderfine":
        q = ops.rule(nR=14, nq=14, nr=28, graded0=13)
    elif quad == "ladder2":            # run 2: grading to 2^-14, for the exponent 2560 of L5
        q = ops.rule(nR=10, nq=10, nr=20, graded0=14)
    elif quad == "ladder2fine":        # run 2: the quadrature check of the E'_A rule
        q = ops.rule(nR=14, nq=14, nr=28, graded0=16)
    else:
        q = ops.rule(nR=10, nq=10, nr=20)
    tag = quad + ("_p06ld" if P06LD else ("_ld" if DT is np.longdouble else "") + ("_p06" if P06 else ""))
    bpath = os.path.join(HERE, "cache", os.path.basename(path).replace(".json", f"_{tag}_b.npz"))
    if os.path.exists(bpath):
        b = np.load(bpath)["b"]
    elif P06LD:
        b = b_vector_p06_ld(state, state["prims"], q)
        np.savez(bpath, b=b)
    elif P06:
        b = b_vector_p06(state, state["prims"], q)
        np.savez(bpath, b=b)
    else:
        b, parts = b_vector(state, state["prims"], q)
        np.savez(bpath, b=b, **parts)
    # sensitivity to rounding-level noise in b (relative 1e-13 in double, 1e-17 in long double;
    # two draws), solved together with b itself (run 2)
    rng = np.random.default_rng(1)
    eps = 1e-17 if DT is np.longdouble else 1e-13
    bs = [b] + [b * (DT(1) + (eps * rng.standard_normal(len(b))).astype(DT)) for _ in range(2)]
    with_d = "--with-d" in sys.argv          # run 3: also b + d (d = the left-out term, see b_vector)
    if with_d:
        d = np.load(bpath)["d"]
        bd = b + d
        rng2 = np.random.default_rng(2)
        bs += [bd] + [bd * (DT(1) + (eps * rng2.standard_normal(len(bd))).astype(DT)) for _ in range(2)]
    vals, first = second_order_many(path, bs)
    EA, noisy = vals[0], vals[1:3]
    res = {"file": os.path.basename(path), "N": state["N"], "quad": tag, "noise": eps,
           "E'_A": EA, "<H'_A> (first order)": first,
           "E'_A with b * (1 + noise), two draws": noisy}
    if with_d:
        res["E'_A with b + d"] = vals[3]
        res["E'_A with (b + d) * (1 + noise), two draws"] = vals[4:6]
        res["<psi|d> (first order of d)"] = first_order(path, d)
    res["seconds"] = round(time.time() - T0, 1)
    print(json.dumps(res, indent=1))
    if "--save" in sys.argv[3:]:
        name = "ea_" + os.path.basename(path)[4:].replace(".json", "") + "_" + tag + ("_d" if with_d else "") + ".json"
        with open(os.path.join(HERE, "out", name), "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
