"""R3c (blind checker), run 19: the parts of the m alpha^5 recoil row of helium 2³S that are expectation values or first-order
changes under p1.p2 (NOTES.md 8l, rule MR5-1), own code.

YP10 = arXiv:1001.0406v2 (`helike8.tex`): for a triplet, per unit m/M (eq. labels `E51`, `E511`, the next display, `Q`, `rcube`),
    E^(5,1) = E_1 + E_2 + E_3,
    E_1 = -3 E5inf + (4Z/3) D,                          D = sum_a <delta(r_a)>,
    E_2 = Z^2 [-(2/3) ln(Z alpha) + 62/9 - (8/3) ln(k0/Z^2)] D - (14 Z^2/3) sum_a Qt_a,   Qt_a = <1/(4 pi r_a^3)> + ln Z <delta(r_a)>,
    E_3 = (4Z/3)(19/30 + ln alpha^-2 - ln k0) dD - (7/(6 pi)) dR3 - (4Z/3) D lkM,
with dD = 2 <sum_a delta(r_a) (E - H)'^-1 p1.p2>, dR3 = 2 <r^-3 (E - H)'^-1 p1.p2> (r = r12; finite for a triplet) and lkM YP10's
ln(k0)_M per unit m/M (appendix `be4`; not computed here). The T part of P^2/2 is in E_1 by derive_dilation.py.

This module computes on psi = S(Omega): A = sum_a <1/r_a^3> regularized as YP10's `rcube`, D, R3 = <r^-3>, dD and dR3.
<1/r1^3> by a subtracted integrand (my construction): with g0(r2) = Psi(r1 = 0, r2, r = r2) and any lam > 0,
    <1/r1^3> = [Int (Psi^2 - g0(r2)^2 exp(-lam r1)) / r1^3 d^3r1 d^3r2] / <Psi|Psi> - 4 pi ln(lam) <delta(r1)>,
because Int_a^inf exp(-lam r)/r dr + gamma + ln a -> -ln lam (a -> 0); the bracket is O(r1) near r1 = 0, so the integrand is
bounded there. Two values of lam must agree (a quadrature check). Every number is an estimate (double-precision quadrature on
variational wave functions).

    python helium/checks/r3c/m5rec.py point OMEGA [std|fine]   (-> out/m5r_point_OMEGA_QUAD.json)
    python helium/checks/r3c/m5rec.py probe OMEGA SEED          (relative 1e-15 noise on x and x'_P -> out/m5r_probe_OMEGA_SEED.json)
    python helium/checks/r3c/m5rec.py apply                    (rules MR5-1 and MR5-2 -> out/m5r_rule{1,2}.json)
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

import mpol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402

Z = 2
PREC = 512
LAMS = (4.0, 2.0)          # lam = 2Z (the 1s density's decay) and a second value as a check
OMEGAS = (8, 10, 12, 14)
PROBE_SEEDS = (1, 2)


def g0_values(state, rho):
    """Psi(r1 = 0, r2 = rho, r = rho) (ops.delta_terms' g0)."""
    z = np.zeros_like(rho)
    return ops.F_partials(state, z, rho, rho)["0"] - ops.F_partials(state, rho, z, rho)["0"]


def quad_pass(st_psi, st_phi, quad, lams=LAMS, chunk=20000):
    """Unnormalized integrals over all space: norm, the subtracted 1/r1^3 integrand for each lam, rho/r^3, and with phi:
    psi phi (overlap) and psi phi / r^3."""
    r1, r2, r, w = quad
    acc = {"norm": 0.0, "r^-3": 0.0, "ov": 0.0, "bil r^-3": 0.0}
    for lam in lams:
        acc[f"sub r1^-3 lam={lam}"] = 0.0
    for order in (0, 1):
        a, b = (r1, r2) if order == 0 else (r2, r1)
        for s in range(0, len(w), chunk):
            sl = slice(s, s + chunk)
            A, B, R, W = a[sl], b[sl], r[sl], w[sl]
            psi = ops.psi_partials(st_psi, A, B, R)["0"]
            g0 = g0_values(st_psi, B)
            rho = psi * psi
            acc["norm"] += float(np.dot(W, rho))
            acc["r^-3"] += float(np.dot(W, rho / R ** 3))
            for lam in lams:
                acc[f"sub r1^-3 lam={lam}"] += float(np.dot(W, (rho - g0 * g0 * np.exp(-lam * A)) / A ** 3))
            if st_phi is not None:
                phi = ops.psi_partials(st_phi, A, B, R)["0"]
                acc["ov"] += float(np.dot(W, psi * phi))
                acc["bil r^-3"] += float(np.dot(W, psi * phi / R ** 3))
    return acc


def assemble(acc, d_psi, d_bil, norm_exact, lams=LAMS):
    """Normalized parts: 3D integrals over the quadrature norm, delta terms over the exact norm (as run 1 and recoil4)."""
    nq = acc["norm"]
    delta1 = d_psi / norm_exact / (4 * math.pi)          # <delta(r1)>
    out = {"D": 2 * delta1, "R3": acc["r^-3"] / nq, "norm_quad_over_exact": nq / norm_exact}
    for lam in lams:
        a1 = acc[f"sub r1^-3 lam={lam}"] / nq - 4 * math.pi * math.log(lam) * delta1
        out[f"A lam={lam}"] = 2 * a1                     # sum over both electrons (|Psi|^2 is symmetric)
    if d_bil is not None:
        ov = acc["ov"] / nq
        out["ov_P"] = ov
        out["dD"] = 2 * (2 * (d_bil / norm_exact / (4 * math.pi)) - out["D"] * ov)
        out["dR3"] = 2 * (acc["bil r^-3"] / nq - out["R3"] * ov)
    return out


def point(omega, quad="std", probe_seed=None, probe_rel=1e-15):
    """One point of rule MR5-1 (NOTES.md 8l); with probe_seed, relative noise on every double coefficient of x and x'_P."""
    prims_q, d = mpol.load_psi(omega)
    t0 = time.time()
    H, S, _ = recoil4.build_HST(prims_q)
    P = mpol.build_P(prims_q, triplet=True)
    t1 = time.time()
    flint.ctx.prec = PREC
    x = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    E, res = recoil4.responses(H, S, [P], x)
    t2 = time.time()
    prims = d["primitives"]
    cx = np.array([float(v) for v in d["x"]])
    cP = np.array([float(res[0][1][i, 0].mid()) for i in range(len(prims))])
    if probe_seed is not None:
        rng = np.random.default_rng(probe_seed)
        cx, cP = (c * (1 + probe_rel * rng.standard_normal(len(c))) for c in (cx, cP))
    st_psi = recoil4.make_state(prims, cx, omega)
    st_P = recoil4.make_state(prims, cP, omega)
    q = recoil4.quad_rule(quad)
    acc = quad_pass(st_psi, st_P, q)
    d_psi = recoil4.delta_bilinear(st_psi, st_psi)
    d_bil = recoil4.delta_bilinear(st_psi, st_P)
    norm_exact = 2 * math.pi ** 2 * float(d["xSx"])
    vals = assemble(acc, d_psi, d_bil, norm_exact)
    t3 = time.time()
    flint.ctx.prec = PREC
    out = {"omega": omega, "N": len(prims), "quad": quad, "npoints": int(len(q[3])),
           "E_rayleigh": E.str(40, radius=False), "E_cache": d["energy"],
           "P_mean": res[0][0].str(30, radius=False), "e2_P": res[0][2].str(30, radius=False),
           "border_P": res[0][3].str(5, radius=False), "values": vals,
           "seconds": [round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1)]}
    name = f"m5r_point_{omega}_{quad}.json" if probe_seed is None else f"m5r_probe_{omega}_{probe_seed}.json"
    if probe_seed is not None:
        out["probe"] = {"seed": probe_seed, "rel": probe_rel}
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out, indent=1))
    return out


# --------------------------------------------------------------------------------------------
# rule MR5-1 (NOTES.md 8l)

PARTS = ("A", "dD", "dR3")
G2_TOL, G2_OV_TOL, G3_TOL, G4_TOL = 1e-12, 1e-10, 1e-9, 1e-10


def load_all():
    P = {}
    for om in OMEGAS:
        p = os.path.join(OUT, f"m5r_point_{om}_std.json")
        if os.path.exists(p):
            with open(p) as fh:
                P[om] = json.load(fh)
    p = os.path.join(OUT, "m5r_point_12_fine.json")
    if os.path.exists(p):
        with open(p) as fh:
            P["12_fine"] = json.load(fh)
    probes = {}
    for sd in PROBE_SEEDS:
        p = os.path.join(OUT, f"m5r_probe_14_{sd}.json")
        if os.path.exists(p):
            with open(p) as fh:
                probes[sd] = json.load(fh)
    return P, probes


def load_refs():
    """Run 17's e2(Omega) (out/mp_points_Omega.json); run 1's <r^-3> (out/eq_single_Omega_std.json) and Q1 (same file)."""
    e2, r3, q1 = {}, {}, {}
    for om in OMEGAS:
        with open(os.path.join(OUT, f"mp_points_{om}.json")) as fh:
            e2[om] = json.load(fh)["e2"]
        with open(os.path.join(OUT, f"eq_single_{om}_std.json")) as fh:
            d = json.load(fh)
        r3[om] = d["values"]["1/r^3"]
        q1[om] = d["delta"]["Q1"]
    return e2, r3, q1


def part_value(v, name):
    return v[f"A lam={LAMS[0]}"] if name == "A" else v[name]


def apply(P, probes, e2ref, r3ref, q1ref):
    import mpmath as mp
    mp.mp.dps = 40
    need = list(OMEGAS) + ["12_fine"]
    out = {"rule": "MR5-1 (NOTES.md 8l)",
           "missing": [k for k in need if k not in P] + [f"probe {sd}" for sd in PROBE_SEEDS if sd not in probes]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    v = {om: P[om]["values"] for om in OMEGAS}
    g = {}
    X = {n: {om: part_value(v[om], n) for om in OMEGAS} for n in PARTS}
    step = {n: {om: X[n][om] - X[n][om - 2] for om in OMEGAS[1:]} for n in PARTS}
    g["G1"] = bool(all(abs(step[n][10]) > abs(step[n][12]) > abs(step[n][14]) for n in PARTS))
    g2a = {om: float(mp.mpf(P[om]["e2_P"]) - mp.mpf(e2ref[om])) for om in OMEGAS}
    g2b = {om: abs(v[om]["ov_P"]) for om in OMEGAS}
    g["G2"] = bool(all(abs(g2a[om]) <= G2_TOL and g2b[om] <= G2_OV_TOL for om in OMEGAS))
    g3 = {om: abs(v[om][f"A lam={LAMS[0]}"] - v[om][f"A lam={LAMS[1]}"]) for om in OMEGAS}
    g["G3"] = bool(all(g3[om] <= G3_TOL for om in OMEGAS))
    g4 = {}
    for om in OMEGAS:
        dr3 = v[om]["R3"] - r3ref[om]
        dq1 = (v[om]["D"] - q1ref[om] / (2 * math.pi)) if q1ref[om] is not None else 0.0
        g4[om] = max(abs(dr3), abs(dq1))
    g["G4"] = bool(all(g4[om] <= G4_TOL for om in OMEGAS))
    fine = P["12_fine"]["values"]
    dq = {n: abs(part_value(fine, n) - X[n][12]) for n in PARTS}
    shifts = {n: {sd: part_value(probes[sd]["values"], n) - X[n][14] for sd in PROBE_SEEDS} for n in PARTS}
    u0 = {n: 2 * abs(step[n][14]) + dq[n] for n in PARTS}
    uprobe = {n: max(abs(s) for s in shifts[n].values()) for n in PARTS}
    g["G5"] = bool(all(uprobe[n] <= 0.1 * u0[n] for n in PARTS))
    passed = all(g.values())
    out.update({
        "guards": g, "outcome": "value" if passed else "no value: " + ", ".join(k for k, x in g.items() if not x) + " failed",
        "values": {n: (X[n][14] if passed else None) for n in PARTS},
        "u": {n: (u0[n] + uprobe[n] if passed else None) for n in PARTS},
        "u_parts": {n: {"2|step14|": 2 * abs(step[n][14]), "|fine - std|(12)": dq[n], "max probe shift": uprobe[n]}
                    for n in PARTS},
        "by_omega": X, "steps": step, "G2_e2_diff": g2a, "G2_overlaps": g2b, "G3_lam_diff": g3, "G4_diff": g4,
        "D_14": v[14]["D"], "R3_14": v[14]["R3"],
        "how": "A = sum_a <1/r_a^3> (YP10 rcube), dD = 2<sum_a delta(r_a)(E-H)'^-1 p1.p2>, dR3 = 2<r^-3 (E-H)'^-1 p1.p2>; "
               "Omega 14, infinite-mass atomic units (m alpha^2 units of the wave function); NOTES.md 8l"})
    return out



# --------------------------------------------------------------------------------------------
# rule MR5-2 (NOTES.md 8m): MR5-1 with dR3's G1 replaced by a wider u and an unseen check point at Omega 16


def load_16():
    out = {}
    for name in ("m5r_point_16_std", "m5r_probe_16_1"):
        p = os.path.join(OUT, name + ".json")
        if os.path.exists(p):
            with open(p) as fh:
                out[name] = json.load(fh)
    return out


def apply2(P, probes, e2ref, r3ref, q1ref, p16):
    base = apply(P, probes, e2ref, r3ref, q1ref)
    out = {"rule": "MR5-2 (NOTES.md 8m)",
           "missing": list(base["missing"]) + [k for k in ("m5r_point_16_std", "m5r_probe_16_1") if k not in p16]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    X, step = base["by_omega"], base["steps"]
    g = {}
    g["G1"] = bool(all(abs(step[n][10]) > abs(step[n][12]) > abs(step[n][14]) for n in ("A", "dD")))
    g["G2"], g["G3"], g["G4"] = base["guards"]["G2"], base["guards"]["G3"], base["guards"]["G4"]
    up = base["u_parts"]
    u0 = {n: 2 * abs(step[n][14]) + up[n]["|fine - std|(12)"] for n in ("A", "dD")}
    u0["dR3"] = 2 * (abs(step["dR3"][12]) + abs(step["dR3"][14])) + up["dR3"]["|fine - std|(12)"]
    uprobe = {n: up[n]["max probe shift"] for n in PARTS}
    g["G5"] = bool(all(uprobe[n] <= 0.1 * u0[n] for n in PARTS))
    u = {n: u0[n] + uprobe[n] for n in PARTS}
    d16 = p16["m5r_point_16_std"]["values"]["dR3"] - X["dR3"][14]
    pr16 = p16["m5r_probe_16_1"]["values"]["dR3"] - p16["m5r_point_16_std"]["values"]["dR3"]
    g["G6"] = bool(abs(d16) <= u["dR3"] / 2)
    g["G7"] = bool(abs(pr16) <= u["dR3"] / 10)
    passed = all(g.values())
    out.update({"guards": g,
                "outcome": "value" if passed else "no value: " + ", ".join(k for k, x in g.items() if not x) + " failed",
                "values": {n: (X[n][14] if passed else None) for n in PARTS},
                "u": {n: (u[n] if passed else None) for n in PARTS},
                "u_parts": {n: dict(up[n], **{"u0": u0[n]}) for n in PARTS},
                "check_16_minus_14_dR3": d16, "probe16_shift_dR3": pr16,
                "diagnostic_16_minus_14": {n: part_value(p16["m5r_point_16_std"]["values"], n) - X[n][14] for n in PARTS},
                "diagnostic_probe16": {n: part_value(p16["m5r_probe_16_1"]["values"], n)
                                       - part_value(p16["m5r_point_16_std"]["values"], n) for n in PARTS},
                "by_omega": X, "steps": step, "mr5_1_outcome": base["outcome"],
                "how": "as MR5-1; dR3: u = 2(|step12| + |step14|) + |fine - std| + probe, check point Omega 16 (NOTES.md 8m)"})
    return out


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "point":
        point(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "std")
    elif cmd == "probe":
        point(int(sys.argv[2]), "std", probe_seed=int(sys.argv[3]))
    elif cmd == "apply":
        P, probes = load_all()
        e2, r3, q1 = load_refs()
        res = apply(P, probes, e2, r3, q1)
        with open(os.path.join(OUT, "m5r_rule1.json"), "w") as fh:
            json.dump(res, fh, indent=1)
        res2 = apply2(P, probes, e2, r3, q1, load_16())
        with open(os.path.join(OUT, "m5r_rule2.json"), "w") as fh:
            json.dump(res2, fh, indent=1)
        print(json.dumps({"MR5-1": res, "MR5-2": res2}, indent=1))
