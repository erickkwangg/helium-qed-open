"""R3c (blind checker), run 17: rule MP-1 (NOTES.md 8a) for the mass-polarization coefficients of helium 2³S, in units of the
reduced mass: eps(lambda) = lowest triplet S level of h(lambda) = p1^2/2 + p2^2/2 + V + lambda p1.p2, lambda = mu/M, and
E = (mu/m) eps(mu/M) in units of m alpha^2. eps1 = d eps/d lambda = <p1.p2>, eps2 = (1/2) d^2 eps/d lambda^2 at lambda = 0.

    python helium/checks/r3c/mp_rule1.py points OMEGA [LAMBDA_EXP]   (one point -> out/mp_points_OMEGA[_lamEXP].json)
    python helium/checks/r3c/mp_rule1.py apply                       (the rule -> out/mp_rule1.json)

series() expands E = (mu/m) eps(mu/M) in m/M with SymPy. Every number is an estimate; it reads no published or lead value.
"""
import json
import os
import sys
import time
from fractions import Fraction

import flint
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import mpol  # noqa: E402
from solver import build_matrices, lowest_eigenvalue  # noqa: E402

OMEGAS = (8, 10, 12, 14, 16)
SHIFT = Fraction("-2.1752")
PREC = 512
G2_TOL = 1e-12
G4_TOL = 1e-9
G5_TOL = 1e-35


def points(omega, lam_exp=8):
    prims, d = mpol.load_psi(omega)
    t0 = time.time()
    H, S = build_matrices(prims, 2, triplet=True)
    P = mpol.build_P(prims, triplet=True)
    t1 = time.time()
    flint.ctx.prec = PREC
    x = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    e1 = (x.transpose() * flint.arb_mat(P) * x)[0, 0] / (x.transpose() * flint.arb_mat(S) * x)[0, 0]
    lam = flint.fmpq(1, 10 ** lam_exp)
    E0, _ = lowest_eigenvalue(H, S, SHIFT, prec=PREC)
    Ep, _ = lowest_eigenvalue(H + lam * P, S, SHIFT, prec=PREC)
    Em, _ = lowest_eigenvalue(H - lam * P, S, SHIFT, prec=PREC)
    flint.ctx.prec = PREC
    la = flint.arb(lam)
    d1 = (Ep - Em) / (2 * la)
    e2 = (Ep - 2 * E0 + Em) / (2 * la * la)
    out = {"omega": omega, "N": len(prims), "lambda": f"1e-{lam_exp}", "e1": e1.str(30, radius=False),
           "d1": d1.str(30, radius=False), "e2": e2.str(25, radius=False), "E0": E0.str(45, radius=False),
           "E0_cache": d["energy"], "seconds": [round(t1 - t0, 1), round(time.time() - t1, 1)]}
    tag = "" if lam_exp == 8 else f"_lam{lam_exp}"
    with open(os.path.join(OUT, f"mp_points_{omega}{tag}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out))


def series(order=3):
    """E = (mu/m) [eps0 + (mu/M) eps1 + (mu/M)^2 eps2], mu/m = 1/(1 + x), mu/M = x/(1 + x), x = m/M: the coefficients of x^k."""
    x, e0, e1, e2 = sp.symbols("x eps0 eps1 eps2")
    lam = x / (1 + x)
    E = (1 / (1 + x)) * (e0 + lam * e1 + lam ** 2 * e2)
    ser = sp.series(E, x, 0, order).removeO()
    return [sp.expand(ser.coeff(x, k)) for k in range(order)], (x, e0, e1, e2)


def load():
    P = {}
    for om in OMEGAS:
        p = os.path.join(OUT, f"mp_points_{om}.json")
        if os.path.exists(p):
            with open(p) as fh:
                P[om] = json.load(fh)
    p = os.path.join(OUT, "mp_points_12_lam7.json")
    if os.path.exists(p):
        with open(p) as fh:
            P["12_lam7"] = json.load(fh)
    return P


def apply(P):
    """P: omega -> point dict (and '12_lam7'). Returns the rule's outcome."""
    import mpmath as mp
    mp.mp.dps = 40
    need = list(OMEGAS) + ["12_lam7"]
    out = {"missing": [k for k in need if k not in P]}
    if out["missing"]:
        out["outcome"] = "no value: a point is missing"
        return out
    e1 = {om: mp.mpf(P[om]["e1"]) for om in OMEGAS}
    e2 = {om: mp.mpf(P[om]["e2"]) for om in OMEGAS}
    s1 = {om: e1[om] - e1[om - 2] for om in OMEGAS[1:]}
    s2 = {om: e2[om] - e2[om - 2] for om in OMEGAS[1:]}
    g = {}
    g["G1"] = bool(abs(s1[16]) < abs(s1[14]) < abs(s1[12]) and abs(s2[16]) < abs(s2[14]) < abs(s2[12]))
    g["G2"] = bool(all(abs(mp.mpf(P[om]["d1"]) - e1[om]) <= G2_TOL for om in OMEGAS))
    g["G3"] = bool(all(e2[om] < 0 for om in OMEGAS))
    g["G4"] = bool(abs(mp.mpf(P["12_lam7"]["e2"]) - e2[12]) <= G4_TOL)
    g["G5"] = bool(all(abs(mp.mpf(P[om]["E0"]) - mp.mpf(P[om]["E0_cache"])) <= G5_TOL for om in OMEGAS))
    passed = all(g.values())
    V1, u1 = e1[16], 2 * abs(s1[16])
    V2, u2 = e2[16], 2 * abs(s2[16])
    nf = lambda v: mp.nstr(v, 12)  # noqa: E731
    out.update({"guards": g, "outcome": "value" if passed else
                "no value: " + ", ".join(k for k, v in g.items() if not v) + " failed",
                "eps1": nf(V1) if passed else None, "u_eps1": nf(u1) if passed else None,
                "eps2": nf(V2) if passed else None, "u_eps2": nf(u2) if passed else None,
                "e1": {str(k): nf(v) for k, v in e1.items()}, "e2": {str(k): nf(v) for k, v in e2.items()},
                "steps_e1": {str(k): nf(v) for k, v in s1.items()}, "steps_e2": {str(k): nf(v) for k, v in s2.items()},
                "two_paths_e1": {str(om): nf(mp.mpf(P[om]["d1"]) - e1[om]) for om in OMEGAS},
                "lambda_check": nf(mp.mpf(P["12_lam7"]["e2"]) - e2[12])})
    if passed:
        e0 = mp.mpf(P[16]["E0"])
        coefs, (x, s0, s1_, s2_) = series()
        sub = {s0: sp.Float(mp.nstr(e0, 30), 30), s1_: sp.Float(mp.nstr(V1, 30), 30), s2_: sp.Float(mp.nstr(V2, 30), 30)}
        out["series_m_over_M"] = {"how": "E(2³S) = sum_k c_k (m/M)^k, m alpha^2 units; c0 = eps0 (S(16) energy, seen in run 1)",
                                  "formulas": [str(c) for c in coefs],
                                  "c": [str(sp.N(c.subs(sub), 15)) for c in coefs]}
    return out


def main():
    if sys.argv[1] == "points":
        points(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 8)
    else:
        out = apply(load())
        with open(os.path.join(OUT, "mp_rule1.json"), "w") as fh:
            json.dump(out, fh, indent=1)
        print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
