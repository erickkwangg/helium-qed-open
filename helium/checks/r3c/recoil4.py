"""R3c (blind checker), run 18: rule MR4-1 (NOTES.md 8d), the m alpha^4 recoil row of helium 2³S, own code.

Definitions from PPY17 (arXiv:1704.06902v4, `helsum.tex`, the display after eq. labels `e23` and `10`), the expansion of
PYP21 (arXiv:2103.01037v2, eq. labels `04`, `05`; its sixth table, source label `tab:5`, column (m/M)^1):

    E^(4,1) = 2 <H4 (E - H)'^-1 dH> + <dH4>,   dH = P^2/2 = T + p1.p2,   P = -p1 - p2,
    H4  = -(p1^4 + p2^4)/8 + (Z pi/2)[delta(r1) + delta(r2)] + pi delta(r) - (1/2) p1^i (d^ij/r + r^i r^j/r^3) p2^j,
    dH4 = (Z/2) sum_a p_a^i O_a^ij P^j,   O_a^ij = d^ij/r_a + r_a^i r_a^j/r_a^3.

For a triplet, pi delta(r) drops out. O_a is transverse, so for real psi <dH4> = -Z (R11 + R12) with
R11 = Int grad1 psi . O_1 . grad1 psi and R12 = Int grad1 psi . O_1 . grad2 psi (normalized). The cross term splits into
N (from T) and M (from p1.p2). N by scaling: N_s = <p1^4> - (3Z/4) Q1 + (3/2) <OO>; N and M also by response vectors
x'_A = -(H - E S)^+ (A - <A> S) x from a bordered system in arb, and the bilinear form of H4 on run 1's quadrature (ops.py).
Every number is an estimate (double-precision quadrature on variational wave functions).

    python helium/checks/r3c/recoil4.py point OMEGA [std|fine]   (one point -> out/r4_point_OMEGA_QUAD.json)
    python helium/checks/r3c/recoil4.py probe OMEGA SEED          (rule MR4-2's rounding probe -> out/r4_probe_OMEGA_SEED.json)
    python helium/checks/r3c/recoil4.py apply                    (rules MR4-1, MR4-2, MR4-3 -> out/r4_rule{1,2,3}.json)
"""
import json
import math
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import mpol  # noqa: E402
import ops  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive, _Elements  # noqa: E402

Z = 2
PREC = 512
OMEGAS = (8, 10, 12, 14, 16)
G2_TOL, G2_OV_TOL, G3_TOL, G4_TOL = 1e-12, 1e-10, 1e-10, 1e-10


# --------------------------------------------------------------------------------------------
# exact matrices and response vectors


def build_HST(prims, Zv=2, triplet=True, repulsion=True):
    """Exact H, S and T = (p1^2 + p2^2)/2 (fmpq_mat) in the S8 solver's convention (its element routine)."""
    Zq = to_fmpq(Zv)
    sign = -1 if triplet else 1
    el = _Elements(max(f.a + f.b + f.c for f in prims))
    n = len(prims)
    H, S, T = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i, f in enumerate(prims):
        for j in range(i, n):
            g = prims[j]
            s1, t1, v1, w1 = el.pair(f, g)
            s2, t2, v2, w2 = el.pair(f, g.swapped())
            s, t, v, w = s1 + sign * s2, t1 + sign * t2, v1 + sign * v2, w1 + sign * w2
            h = t - Zq * v + (w if repulsion else 0)
            S[i, j] = S[j, i] = s
            T[i, j] = T[j, i] = t
            H[i, j] = H[j, i] = h
    return H, S, T


def responses(H, S, ops_exact, x, prec=PREC):
    """For each exact operator matrix A: x'_A = -(H - E S)^+ (A - a S) x with x^T S x'_A = 0, by the bordered system
    [[H - E S, S x], [x^T S, 0]] in arb; E = x^T H x / x^T S x, a = x^T A x / x^T S x. Returns (E, [(a, x', e2)]) with
    e2 = x^T (A - a S) x' / x^T S x, the second-order energy of the perturbation A."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n = H.nrows()
        Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
        xs = Sa * x
        xSx = (x.transpose() * xs)[0, 0]
        E = (x.transpose() * (Ha * x))[0, 0] / xSx
        K = Ha - Sa * E
        M = flint.arb_mat(n + 1, n + 1)
        for i in range(n):
            for j in range(n):
                M[i, j] = K[i, j]
            M[i, n] = xs[i, 0]
            M[n, i] = xs[i, 0]
        R = flint.arb_mat(n + 1, len(ops_exact))
        avals = []
        for k, A in enumerate(ops_exact):
            Aa = flint.arb_mat(A)
            Ax = Aa * x
            a = (x.transpose() * Ax)[0, 0] / xSx
            avals.append(a)
            for i in range(n):
                R[i, k] = -(Ax[i, 0] - a * xs[i, 0])
        Y = M.solve(R, algorithm="approx").mid()
        out = []
        for k, A in enumerate(ops_exact):
            xp = flint.arb_mat([[Y[i, k]] for i in range(n)])
            Aa = flint.arb_mat(A)
            e2 = (x.transpose() * (Aa * xp - (Sa * xp) * avals[k]))[0, 0] / xSx
            border = (x.transpose() * (Sa * xp))[0, 0]
            out.append((avals[k], xp, e2, border))
        return E, out
    finally:
        flint.ctx.prec = old


# --------------------------------------------------------------------------------------------
# quadrature


def make_state(prims, vec, omega):
    """ops-style state (groups of coefficient tensors) for the function with coefficients vec on the primitives."""
    groups = {}
    for (a, b, c, al, be), v in zip(prims, vec):
        key = (str(al), str(be))
        if key not in groups:
            groups[key] = np.zeros((omega + 1, omega + 1, omega + 1))
        groups[key][a, b, c] += float(v)
    return {"groups": [(ops._frac(al), ops._frac(be), C) for (al, be), C in groups.items()]}


def _dot(a, b):
    return np.einsum("mi,mi->m", a, b)


def recoil_partials(p, r1, r2, r):
    """R11 and R12 integrands from the partials in (r1, r2, r) with the direction cosines
    K1 = n1.n2, K2 = n1.n, K3 = n.n2 (n = (r1_vec - r2_vec)/r), the form checked in SymPy by derive_recoil4.py:
    grad1 = psi_1 n1 + psi_r n, grad2 = psi_2 n2 - psi_r n, O_1 = (I + n1 n1^T)/r1."""
    K1 = (r1 * r1 + r2 * r2 - r * r) / (2 * r1 * r2)
    K2 = (r1 * r1 - r2 * r2 + r * r) / (2 * r1 * r)
    K3 = (r1 * r1 - r2 * r2 - r * r) / (2 * r2 * r)
    f1, f2, fr = p["1"], p["2"], p["r"]
    g1n1 = f1 + fr * K2
    g1g1 = f1 * f1 + fr * fr + 2 * f1 * fr * K2
    g2n1 = f2 * K1 - fr * K2
    g1g2 = f1 * f2 * K1 - f1 * fr * K2 + fr * f2 * K3 - fr * fr
    return (g1g1 + g1n1 * g1n1) / r1, (g1g2 + g1n1 * g2n1) / r1


KEYS1 = ["norm", "p1^4", "OO", "R11c", "R12c", "R11p", "R12p"]
KEYS2 = ["ov", "p1^4", "OO"]


def quad_pass(states, quad, chunk=20000):
    """Unnormalized integrals: psi alone (KEYS1) and the bilinear forms of psi with each further state (KEYS2)."""
    r1, r2, r, w = quad
    acc1 = {k: 0.0 for k in KEYS1}
    acc2 = [{k: 0.0 for k in KEYS2} for _ in states[1:]]
    for order in (0, 1):
        a, b = (r1, r2) if order == 0 else (r2, r1)
        for s in range(0, len(w), chunk):
            sl = slice(s, s + chunk)
            A, B, R, W = a[sl], b[sl], r[sl], w[sl]
            parts = [ops.psi_partials(st, A, B, R) for st in states]
            carts = [ops.cartesian(p, A, B, R) for p in parts]
            psi, g, Hs, v1, v2, vr = carts[0]
            n = vr / R[:, None]
            n1 = v1 / A[:, None]
            g1, g2 = g[:, 0:3], g[:, 3:6]
            lap1 = np.trace(Hs[:, 0:3, 0:3], axis1=1, axis2=2)
            g1n, g2n, g1n1, g2n1 = _dot(g1, n), _dot(g2, n), _dot(g1, n1), _dot(g2, n1)
            r11p, r12p = recoil_partials(parts[0], A, B, R)
            vals = {"norm": psi * psi, "p1^4": lap1 * lap1, "OO": (_dot(g1, g2) + g1n * g2n) / R,
                    "R11c": (_dot(g1, g1) + g1n1 * g1n1) / A, "R12c": (_dot(g1, g2) + g1n1 * g2n1) / A,
                    "R11p": r11p, "R12p": r12p}
            for k in KEYS1:
                acc1[k] += float(np.dot(W, vals[k]))
            for j, (phi, h, Hh, _, _, _) in enumerate(carts[1:]):
                h1, h2 = h[:, 0:3], h[:, 3:6]
                lap1h = np.trace(Hh[:, 0:3, 0:3], axis1=1, axis2=2)
                oo = 0.5 * ((_dot(g1, h2) + g1n * _dot(h2, n)) + (_dot(h1, g2) + _dot(h1, n) * g2n)) / R
                bv = {"ov": psi * phi, "p1^4": lap1 * lap1h, "OO": oo}
                for k in KEYS2:
                    acc2[j][k] += float(np.dot(W, bv[k]))
    return acc1, acc2


def delta_bilinear(sa, sb, n=48):
    """16 pi^2 Int rho^2 g0_a g0_b drho, g0 = Psi(r1 = 0, r2 = rho, r = rho): <a|4 pi delta(r1)|b>, unnormalized
    (the one-dimensional rule of ops.delta_terms)."""
    x, w = ops._composite(ops.R_BREAKS, n)
    z = np.zeros_like(x)

    def g0(st):
        A = ops.F_partials(st, z, x, x)
        B = ops.F_partials(st, x, z, x)
        return A["0"] - B["0"]
    return 16 * math.pi ** 2 * float(np.dot(w, x * x * g0(sa) * g0(sb)))


def quad_rule(name):
    if name == "std":
        return ops.rule(nR=16, nq=16, nr=32)
    if name == "fine":
        return ops.rule(nR=22, nq=22, nr=44, q_levels=16)
    return ops.rule(nR=10, nq=10, nr=20)


def assemble_point(acc1, acc2, d_psi, d_bil, norm_exact, Zv=2):
    """Normalized values (3D integrals over the quadrature norm, delta terms over the exact norm, as run 1)."""
    nq = acc1["norm"]
    ev = {k: acc1[k] / nq for k in KEYS1 if k != "norm"}
    Q1 = d_psi / norm_exact
    H4 = -0.25 * ev["p1^4"] + Zv / 4 * Q1 - 0.5 * ev["OO"]
    out = {"E4": H4, "p1^4": ev["p1^4"], "Q1": Q1, "OO": ev["OO"],
           "N_s": ev["p1^4"] - 3 * Zv / 4 * Q1 + 1.5 * ev["OO"],
           "R11c": ev["R11c"], "R12c": ev["R12c"], "R11p": ev["R11p"], "R12p": ev["R12p"],
           "dH4": -Zv * (ev["R11c"] + ev["R12c"]), "norm_quad_over_exact": nq / norm_exact}
    der = []
    for b, db in zip(acc2, d_bil):
        B = -0.25 * b["p1^4"] / nq + Zv / 4 * db / norm_exact - 0.5 * b["OO"] / nq
        ov = b["ov"] / nq
        der.append({"dE4": 2 * (B - H4 * ov), "ov": ov})
    out["derivs"] = der
    return out


def point(omega, quad="std", probe_seed=None, probe_rel=1e-15):
    """One point of rule MR4-1; with probe_seed, rule MR4-2's rounding probe: every double coefficient of x, x'_T and x'_P
    multiplied by (1 + eta), eta Gaussian with standard deviation probe_rel (file out/r4_probe_OMEGA_SEED.json)."""
    prims_q, d = mpol.load_psi(omega)
    t0 = time.time()
    H, S, T = build_HST(prims_q)
    P = mpol.build_P(prims_q, triplet=True)
    t1 = time.time()
    flint.ctx.prec = PREC
    x = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    E, res = responses(H, S, [T, P], x)
    t2 = time.time()
    prims = d["primitives"]
    cx = np.array([float(v) for v in d["x"]])
    cT = np.array([float(res[0][1][i, 0].mid()) for i in range(len(prims))])
    cP = np.array([float(res[1][1][i, 0].mid()) for i in range(len(prims))])
    if probe_seed is not None:
        rng = np.random.default_rng(probe_seed)
        cx, cT, cP = (c * (1 + probe_rel * rng.standard_normal(len(c))) for c in (cx, cT, cP))
    st_psi = make_state(prims, cx, omega)
    st_T = make_state(prims, cT, omega)
    st_P = make_state(prims, cP, omega)
    q = quad_rule(quad)
    acc1, acc2 = quad_pass([st_psi, st_T, st_P], q)
    d_psi = delta_bilinear(st_psi, st_psi)
    d_bil = [delta_bilinear(st_psi, st_T), delta_bilinear(st_psi, st_P)]
    norm_exact = 2 * math.pi ** 2 * float(d["xSx"])
    a = assemble_point(acc1, acc2, d_psi, d_bil, norm_exact)
    t3 = time.time()
    a["N_r"], a["ov_T"] = a["derivs"][0]["dE4"], a["derivs"][0]["ov"]
    a["M_r"], a["ov_P"] = a["derivs"][1]["dE4"], a["derivs"][1]["ov"]
    del a["derivs"]
    a["E41"] = a["N_s"] + a["M_r"] + a["dH4"]
    flint.ctx.prec = PREC
    out = {"omega": omega, "N": len(prims), "quad": quad, "npoints": int(len(q[3])),
           "E_rayleigh": E.str(40, radius=False), "E_cache": d["energy"],
           "T_mean": res[0][0].str(30, radius=False), "e2_T": res[0][2].str(30, radius=False),
           "P_mean": res[1][0].str(30, radius=False), "e2_P": res[1][2].str(30, radius=False),
           "border_T": res[0][3].str(5, radius=False), "border_P": res[1][3].str(5, radius=False),
           "values": a, "seconds": [round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1)]}
    name = f"r4_point_{omega}_{quad}.json" if probe_seed is None else f"r4_probe_{omega}_{probe_seed}.json"
    if probe_seed is not None:
        out["probe"] = {"seed": probe_seed, "rel": probe_rel}
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))
    return out


# --------------------------------------------------------------------------------------------
# the rule


def load_points():
    P = {}
    for om in OMEGAS:
        p = os.path.join(OUT, f"r4_point_{om}_std.json")
        if os.path.exists(p):
            with open(p) as fh:
                P[om] = json.load(fh)
    p = os.path.join(OUT, "r4_point_12_fine.json")
    if os.path.exists(p):
        with open(p) as fh:
            P["12_fine"] = json.load(fh)
    return P


def load_refs():
    """Run 17's e2(Omega) (out/mp_points_Omega.json) and run 1's E4(Omega) (out/eq_single_Omega_std.json)."""
    e2, e4 = {}, {}
    for om in OMEGAS:
        with open(os.path.join(OUT, f"mp_points_{om}.json")) as fh:
            e2[om] = json.load(fh)["e2"]
        with open(os.path.join(OUT, f"eq_single_{om}_std.json")) as fh:
            e4[om] = json.load(fh)["E4"]
    return e2, e4


def apply(P, e2ref, e4ref):
    import mpmath as mp
    mp.mp.dps = 40
    need = list(OMEGAS) + ["12_fine"]
    out = {"rule": "MR4-1 (NOTES.md 8d)", "missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {om: P[om]["values"] for om in OMEGAS}
    E41 = {om: v[om]["E41"] for om in OMEGAS}
    step = {om: E41[om] - E41[om - 2] for om in OMEGAS[1:]}
    spread = {om: v[om]["N_r"] - v[om]["N_s"] for om in OMEGAS}
    g = {}
    g["G1"] = bool(abs(step[12]) > abs(step[14]) > abs(step[16]))
    g2a = {om: float(mp.mpf(P[om]["e2_P"]) - mp.mpf(e2ref[om])) for om in OMEGAS}
    g2b = {om: max(abs(v[om]["ov_T"]), abs(v[om]["ov_P"])) for om in OMEGAS}
    g["G2"] = bool(all(abs(g2a[om]) <= G2_TOL and g2b[om] <= G2_OV_TOL for om in OMEGAS))
    g3 = {om: max(abs(v[om]["R11c"] - v[om]["R11p"]), abs(v[om]["R12c"] - v[om]["R12p"])) for om in OMEGAS}
    g["G3"] = bool(all(g3[om] <= G3_TOL for om in OMEGAS))
    g4 = {om: v[om]["E4"] - e4ref[om] for om in OMEGAS}
    g["G4"] = bool(all(abs(g4[om]) <= G4_TOL for om in OMEGAS))
    g["G5"] = bool(abs(spread[12]) > abs(spread[14]) > abs(spread[16]))
    dq = P["12_fine"]["values"]["E41"] - E41[12]
    u_basis = 2 * abs(step[16])
    u_paths = abs(spread[16])
    u = max(u_basis, u_paths) + abs(dq)
    passed = all(g.values())
    out.update({
        "guards": g, "outcome": "value" if passed else "no value: " + ", ".join(k for k, x in g.items() if not x) + " failed",
        "E41": E41[16] if passed else None, "u": u if passed else None,
        "u_parts": {"2|step16|": u_basis, "|N_r - N_s|(16)": u_paths, "|fine - std|(12)": abs(dq)},
        "E41_by_omega": E41, "steps": step, "N_r_minus_N_s": spread,
        "parts_16": {k: v[16][k] for k in ("N_s", "N_r", "M_r", "dH4", "R11c", "R12c", "E4", "p1^4", "Q1", "OO")},
        "G2_e2_diff": g2a, "G2_overlaps": g2b, "G3_max_diff": g3, "G4_E4_diff": g4,
        "e2_T_by_omega": {om: P[om]["e2_T"] for om in OMEGAS},
        "how": "E41 = N_s + M_r - Z (R11 + R12), m alpha^4 units, coefficient of m/M; He+(1s) part 0 (NOTES.md 8d)",
    })
    return out


PROBE_SEEDS = (1, 2)
G2_PROBE_TOL = 1e-8


def load_probes(omega=16):
    out = {}
    for sd in PROBE_SEEDS:
        p = os.path.join(OUT, f"r4_probe_{omega}_{sd}.json")
        if os.path.exists(p):
            with open(p) as fh:
                out[sd] = json.load(fh)
    return out


def apply2(P, probes, e2ref, e4ref):
    """Rule MR4-2 (NOTES.md 8f): MR4-1 with G2's overlap clause limited to Omega <= 14 and a rounding probe at Omega 16."""
    base = apply(P, e2ref, e4ref)
    out = {"rule": "MR4-2 (NOTES.md 8f)", "missing": list(base["missing"]) + [f"probe {sd}" for sd in PROBE_SEEDS
                                                                         if sd not in probes]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    g = dict(base["guards"])
    e2ok = all(abs(base["G2_e2_diff"][om]) <= G2_TOL for om in OMEGAS)
    ovok = all(base["G2_overlaps"][om] <= G2_OV_TOL for om in OMEGAS if om <= 14)
    shifts = {sd: probes[sd]["values"]["E41"] - P[16]["values"]["E41"] for sd in PROBE_SEEDS}
    prok = all(abs(v) <= G2_PROBE_TOL for v in shifts.values())
    g["G2"] = bool(e2ok and ovok and prok)
    u_probe = max(abs(v) for v in shifts.values())
    u = base["u_parts"]["2|step16|"]
    u = max(u, base["u_parts"]["|N_r - N_s|(16)"]) + base["u_parts"]["|fine - std|(12)"] + u_probe
    passed = all(g.values())
    out.update({k: base[k] for k in ("E41_by_omega", "steps", "N_r_minus_N_s", "parts_16", "G2_e2_diff", "G2_overlaps",
                                     "G3_max_diff", "G4_E4_diff", "e2_T_by_omega", "how")})
    out.update({"guards": g, "G2_clauses": {"e2": e2ok, "overlaps_omega_le_14": ovok, "probe": prok},
                "probe_shifts": shifts,
                "outcome": "value" if passed else "no value: " + ", ".join(k for k, x in g.items() if not x) + " failed",
                "E41": P[16]["values"]["E41"] if passed else None, "u": u if passed else None,
                "u_parts": dict(base["u_parts"], **{"max probe shift": u_probe})})
    return out


def apply3(P, probes14, e2ref, e4ref):
    """Rule MR4-3 (NOTES.md 8h): base Omega 14, rounding probes at Omega 14, Omega 16 as a check point."""
    base = apply(P, e2ref, e4ref)
    out = {"rule": "MR4-3 (NOTES.md 8h)", "missing": list(base["missing"]) + [f"probe14 {sd}" for sd in PROBE_SEEDS
                                                                         if sd not in probes14]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {om: P[om]["values"] for om in OMEGAS}
    E41 = base["E41_by_omega"]
    step = base["steps"]
    spread = base["N_r_minus_N_s"]
    dq = base["u_parts"]["|fine - std|(12)"]
    shifts = {sd: probes14[sd]["values"]["E41"] - v[14]["E41"] for sd in PROBE_SEEDS}
    u0 = max(2 * abs(step[14]), abs(spread[14])) + dq
    u_probe = max(abs(x) for x in shifts.values())
    u = u0 + u_probe
    V = E41[14]
    g = {}
    g["G1"] = bool(abs(step[10]) > abs(step[12]) > abs(step[14]))
    e2ok = all(abs(base["G2_e2_diff"][om]) <= G2_TOL for om in OMEGAS)
    ovok = all(base["G2_overlaps"][om] <= G2_OV_TOL for om in OMEGAS if om <= 14)
    prok = all(abs(x) <= 0.1 * u0 for x in shifts.values())
    g["G2"] = bool(e2ok and ovok and prok)
    g["G3"] = base["guards"]["G3"]
    g["G4"] = base["guards"]["G4"]
    g["G5"] = bool(abs(spread[10]) > abs(spread[12]) > abs(spread[14]))
    g["G6"] = bool(abs(E41[16] - V) <= u)
    passed = all(g.values())
    out.update({k: base[k] for k in ("E41_by_omega", "steps", "N_r_minus_N_s", "G2_e2_diff", "G2_overlaps", "G3_max_diff",
                                     "G4_E4_diff", "e2_T_by_omega")})
    out.update({"guards": g, "G2_clauses": {"e2": e2ok, "overlaps_omega_le_14": ovok, "probe14": prok},
                "probe14_shifts": shifts, "check_point_16_minus_V": E41[16] - V,
                "parts_14": {k: v[14][k] for k in ("N_s", "N_r", "M_r", "dH4", "R11c", "R12c", "E4", "p1^4", "Q1", "OO")},
                "outcome": "value" if passed else "no value: " + ", ".join(k for k, x in g.items() if not x) + " failed",
                "E41": V if passed else None, "u": u if passed else None,
                "u_parts": {"2|step14|": 2 * abs(step[14]), "|N_r - N_s|(14)": abs(spread[14]), "|fine - std|(12)": dq,
                            "max probe14 shift": u_probe},
                "how": "E41 = N_s + M_r - Z (R11 + R12) at Omega 14, m alpha^4 units, coefficient of m/M; He+(1s) part 0"})
    return out


def load_probes14():
    out = {}
    for sd in PROBE_SEEDS:
        p = os.path.join(OUT, f"r4_probe_14_{sd}.json")
        if os.path.exists(p):
            with open(p) as fh:
                out[sd] = json.load(fh)
    return out


def main():
    if sys.argv[1] == "point":
        point(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "std")
    elif sys.argv[1] == "probe":
        point(int(sys.argv[2]), "std", probe_seed=int(sys.argv[3]))
    else:
        e2, e4 = load_refs()
        pts = load_points()
        out = apply(pts, e2, e4)
        with open(os.path.join(OUT, "r4_rule1.json"), "w") as fh:
            json.dump(out, fh, indent=1, default=str)
        out2 = apply2(pts, load_probes(), e2, e4)
        with open(os.path.join(OUT, "r4_rule2.json"), "w") as fh:
            json.dump(out2, fh, indent=1, default=str)
        out3 = apply3(pts, load_probes14(), e2, e4)
        with open(os.path.join(OUT, "r4_rule3.json"), "w") as fh:
            json.dump(out3, fh, indent=1, default=str)
        print(json.dumps({"MR4-1": {k: out.get(k) for k in ("outcome", "guards")},
                          "MR4-2": {k: out2.get(k) for k in ("outcome", "guards", "probe_shifts")}, "MR4-3": out3},
                         indent=1, default=str))


if __name__ == "__main__":
    main()
