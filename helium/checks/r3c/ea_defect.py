"""R3c (blind checker), run 3: the cusp-defect term of the hermitian b of E'_A, and E'_A without it.

Why (NOTES.md section 4d). run_ea.py forms b_i = <phi_i|H_A|psi> - <(H - E) phi_i|Q psi> in hermitian
form, which is the distributional <phi_i|[H_A - (H - E) Q] psi>. Near nucleus 1 three delta functions
sit in it: -(1/8) p1^4 psi gives  pi (d psi/d r1)(0) delta(r1),  the Darwin term  (pi Z/2) psi(0) delta(r1),
and -(H - E) Q psi with Q = -(Z/4)/r1 + ... gives  (pi Z/2) psi(0) delta(r1)  (from lap(1/r1) = -4 pi delta).
Their sum is  pi [Z psi + d psi/d r1](r1 = 0) delta(r1): zero by the cusp condition for an exact psi,
not for a variational one. P06's explicit H'_A psi (eq. label `11`) has no delta function, so applied
point by point it leaves this defect out. Per basis function, summed over the two nuclei (phi and psi
antisymmetric, so both give the same):

    D_i = 2 pi <phi_i| delta(r1) (Z + d/d r1) psi> = 8 pi^2 Int_0^inf rho^2 phi_i(0, rho, rho) g0(rho) d rho,
    g0(rho) = [Z psi + d psi/d r1](r1 = 0, r2 = rho, r = rho),

where d/d r1 is the partial at fixed r2 and r: the term in d r/d r1 = -cos(theta) at r1 = 0 averages to
zero over the direction of r1, and only the spherical average of psi near r1 = 0 feeds a delta function.
For a steep phi_i (exponent kappa) D_i grows like kappa^(3/2) when phi_i is normalized, while the true
b_i falls like kappa^(-1/2): the defect can dominate the steep functions' b_i.

This script also recomputes run_ea.py's 'delta' part (pi Z <phi|delta(r1)|psi> times 4 pi) on a graded
one-dimensional rule (run_ea.py uses 48 Gauss points per panel of ops.R_BREAKS, whose first panel is
[0, 1/8], too coarse for the swapped primitives exp(-kappa rho) with kappa up to 2560).

Run:  python helium/checks/r3c/ea_defect.py <state json> <b npz> [--save]
  b npz: a run_ea.py b file (b, its parts, and d if made with --with-d). Prints E'_A for b, b - D,
  b + d - D, and b with the delta part replaced by the graded one, each with a 1e-17 noise probe.
Estimates (long-double quadrature, arb solve); nothing here is compared with any published or lead value.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402

DT = np.longdouble
Z = DT(2)
PI = DT("3.14159265358979323846264338327950288")


def graded_rule(n=48, levels=24):
    """Gauss-Legendre on [2^-levels * 1/8, ..., 1/8] (geometric panels), [0, 2^-levels/8], then R_BREAKS."""
    breaks = [0.0] + [0.125 * 2.0 ** (-k) for k in range(levels, 0, -1)] + list(ops.R_BREAKS[1:])
    x, w = ops._composite(breaks, n)
    return np.asarray(x, dtype=DT), np.asarray(w, dtype=DT)


def _rat(s):
    s = str(s)
    if "/" in s:
        p, q = s.split("/")
        return DT(int(p)) / DT(int(q))
    return DT(s)


def at_nucleus(prims, rho):
    """phi_k(0, rho, rho) and (d phi_k / d r1)(0, rho, rho) for every antisymmetrized basis function."""
    N = len(prims)
    v = np.zeros((N, len(rho)), dtype=DT)
    d1 = np.zeros((N, len(rho)), dtype=DT)
    for k, (a, b, c, al, be) in enumerate(prims):
        al, be = _rat(al), _rat(be)
        # + r1^a r2^b r^c exp(-al r1 - be r2) at r1 = 0, r2 = r = rho
        g = rho ** (b + c) * np.exp(-be * rho)
        if a == 0:
            v[k] += g
            d1[k] += -al * g
        elif a == 1:
            d1[k] += g
        # - r1^b r2^a r^c exp(-be r1 - al r2)
        g = rho ** (a + c) * np.exp(-al * rho)
        if b == 0:
            v[k] -= g
            d1[k] -= -be * g
        elif b == 1:
            d1[k] -= g
    return v, d1


def defect(state_path, n=48, levels=24):
    with open(state_path) as fh:
        d = json.load(fh)
    st = ops.load_state(state_path)
    x = np.array([DT(s) for s in d["x"]], dtype=DT) / np.sqrt(DT(st["norm"]))
    rho, w = graded_rule(n, levels)
    v, d1 = at_nucleus(d["primitives"], rho)
    psi0, psi1 = x @ v, x @ d1
    g0 = Z * psi0 + psi1
    D = 8 * PI * PI * (v * g0) @ (w * rho * rho)
    delta = PI * Z * 4 * PI * (v * psi0) @ (w * rho * rho)
    # the cusp ratio  -(d psi/d r1)/psi  at r1 = 0, at a few rho (Z for an exact psi)
    probe = {}
    for r0 in (0.5, 1.0, 2.0, 4.0):
        vv, dd = at_nucleus(d["primitives"], np.array([r0], dtype=DT))
        probe[str(r0)] = float(-(x @ dd)[0] / (x @ vv)[0])
    return D, delta, probe


def main():
    import run_ea
    t0 = time.time()
    state_path, bpath = sys.argv[1], sys.argv[2]
    D, delta_g, probe = defect(state_path)
    z = np.load(bpath)
    b = z["b"].astype(DT)
    out = {"state": os.path.basename(state_path), "b file": os.path.basename(bpath), "N": len(b),
           "cusp ratio -psi_1/psi at r1 = 0 (Z = 2 if exact)": probe,
           "max |delta part (graded) - delta part (run_ea)| / max |b|":
               float(np.max(np.abs(delta_g - z["delta"].astype(DT))) / np.max(np.abs(b))),
           "max |D| / max |b|": float(np.max(np.abs(D)) / np.max(np.abs(b)))}
    vecs = {"b": b, "b - D": b - D, "b (delta graded)": b - z["delta"].astype(DT) + delta_g}
    if "d" in z.files:
        vecs["b + d - D"] = b + z["d"].astype(DT) - D
        vecs["b + d"] = b + z["d"].astype(DT)
    rng = np.random.default_rng(5)
    names, bs = [], []
    for k, vec in vecs.items():
        names.append(k)
        bs.append(vec)
        for j in range(2):
            names.append(k + f" noise{j}")
            bs.append(vec * (DT(1) + (DT(1e-17) * rng.standard_normal(len(vec))).astype(DT)))
    vals, _ = run_ea.second_order_many(state_path, bs)
    out["E'_A"] = dict(zip(names, vals))
    out["<psi|D>"] = run_ea.first_order(state_path, D)
    out["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(out, indent=1))
    if "--save" in sys.argv:
        name = "eadef_" + os.path.basename(bpath).replace("2S3_", "").replace("_b.npz", "") + ".json"
        with open(os.path.join(HERE, "out", name), "w") as fh:
            json.dump(out, fh, indent=1)
        np.savez(os.path.join(HERE, "cache", "D_" + os.path.basename(bpath)), D=D, delta_graded=delta_g)


if __name__ == "__main__":
    main()
