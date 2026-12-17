"""R3c (blind checker), run 2: E_B and E_C of P06 for helium 2³S (second order, P-even intermediate states).

P06 (arXiv:physics/0610122v3), for 2³S₁: E_B = (2/3) <Q_B^j (E - H)^{-1} Q_B^j>,
E_C = (1/3) <Q_C^j (E - H)^{-1} Q_C^j> (summed over j). With p = -i grad and derive_pe.py's
identities (2) and (3), on the S state psi(r1, r2, r):

  Q_B psi = -i (r1 x r2) G_B,  G_B = (Z/4)(psi_r/r)(1/r2^3 - 1/r1^3) - (3/4)(psi_1/r1 - psi_2/r2)/r^3,
  Q_C psi = -i (r1 x r2) G_C,  G_C = -(Z/4)(psi_r/r)(1/r1^3 + 1/r2^3) + (1/4)(psi_1/r1 + psi_2/r2)/r^3.

For a triplet psi, G_B is symmetric under exchange, so Q_B psi is 3P-even (basis sign +1 in pe.py);
G_C is antisymmetric, so Q_C psi is 1P-even (sign -1). The lowest P-even levels lie far above E(2³S)
(about -0.71 for 3P-even, test_r3c_pe), so E - H is negative definite on these spaces: no projection.
With b_k = Int |r1 x r2|^2 f_k G (summed over j, so the full weight), E_X = weight b^T (E S - H)^{-1} b,
S and H exact (pe.py, times pi^2), b by my quadrature (ops.rule), the solve in 320-bit arb.

Run:  python helium/checks/r3c/run_ebc.py <2S3 state json> <B|C> <omega> <pairs> [quad] [--deep=k1,..]
          [--deepcap=K] [--save]
  pairs: a name in PAIRS below; 'P' (run 5) is the pruned ladder of ladder_basis, the only one that takes --deep. Estimates; nothing here is compared with any published or lead value.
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
import pe  # noqa: E402

Z = 2.0
PAIRS = {
    # (alpha, beta, cap): my choice, not tuned. The response to Q_B psi tends to a constant times an
    # l = 1 harmonic of r1-hat at r1 = 0, which (r1 x r2) r1^a (a >= 0) cannot represent; a ladder of
    # inner exponents approaches it (see NOTES.md section 5).
    "single": [("5/2", "4/5", 99)],
    "L": [("5/2", "4/5", 99), ("10", "4/5", -1), ("40", "4/5", -2), ("160", "4/5", -3), ("640", "4/5", -4)],
    "L5": [("5/2", "4/5", 99), ("10", "4/5", -1), ("40", "4/5", -2), ("160", "4/5", -3), ("640", "4/5", -4),
           ("2560", "4/5", -5)],
}


# run 5 (NOTES.md 5b): the pruned ladder of rule EA-3's response, for the P-even spaces. 'P' takes the pairs of L5;
# the steep pairs keep only low powers of r1 and r (as solve_states.PRUNE['P']); deep pairs as in run_ea_sep.py.
PAIRS["P"] = PAIRS["L5"]
PRUNE_P = [None, (2, 2), (1, 1), (1, 1), (1, 1), (1, 1)]


def ladder_basis(omega, sign, deep=(), deepcap=3):
    """P-even basis: the smooth pair (5/2, 4/5) with a + b + c <= omega, the steep pairs of L5 with caps
    omega - 1 .. omega - 5 pruned by PRUNE_P, and for each kappa in deep the pair (kappa, 4/5) with
    a + b + c <= deepcap and a, c <= 1. Each primitive once; a larger omega, deep set or deepcap gives a
    superset, so for a fixed psi the second-order value can only fall."""
    out, seen = [], set()

    def add(fs, lim):
        for f in fs:
            if lim is not None and (f.a > lim[0] or f.c > lim[1]):
                continue
            t = (f.a, f.b, f.c, str(f.alpha), str(f.beta))
            if t not in seen:
                seen.add(t)
                out.append(f)
    for k, (al, be, cap) in enumerate(PAIRS["P"]):
        om = omega if cap == 99 else omega + cap
        if om >= 0:
            add(pe.pe_set(om, al, be, sign), PRUNE_P[k])
    for kappa in deep:
        add(pe.pe_set(deepcap, str(kappa), "4/5", sign), (1, 1))
    return out


def basis_for(omega, pairs, sign, deep=(), deepcap=3):
    if pairs == "P":
        return ladder_basis(omega, sign, deep, deepcap)
    out = []
    for al, be, cap in PAIRS[pairs]:
        om = omega if cap == 99 else omega + cap
        if om >= 0:
            out += pe.pe_set(om, al, be, sign)
    return out


def g_values(state, r1, r2, r, which):
    p = ops.psi_partials(state, r1, r2, r)
    nrm = 1.0 / math.sqrt(state["norm"])
    pr, p1, p2 = p["r"], p["1"], p["2"]
    if which == "B":
        G = (Z / 4) * pr / r * (1 / r2 ** 3 - 1 / r1 ** 3) - 0.75 * (p1 / r1 - p2 / r2) / r ** 3
    elif which == "C":
        G = -(Z / 4) * pr / r * (1 / r1 ** 3 + 1 / r2 ** 3) + 0.25 * (p1 / r1 + p2 / r2) / r ** 3
    elif which == "RB":     # run 24: spatial d_M H_B = (Z/2)(r1/r1^3 + r2/r2^3) x P (PYP16 `49`), derive_eii.py (4)
        G = (Z / 2) * (p2 / (r1 ** 3 * r2) - p1 / (r1 * r2 ** 3))
    elif which == "RC":     # run 24: spatial d_M H_C = (Z/2)(r1/r1^3 - r2/r2^3) x P (PYP16 `50`), derive_eii.py (5)
        G = (Z / 2) * (p2 / (r1 ** 3 * r2) + p1 / (r1 * r2 ** 3))
    else:
        raise ValueError(which)
    return G * nrm


def b_vector(state, basis, sign, quad, which, chunk=20000):
    a = np.array([f.a for f in basis], dtype=float)
    b = np.array([f.b for f in basis], dtype=float)
    c = np.array([f.c for f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in basis])
    r1q, r2q, rq, wq = quad
    out = np.zeros(len(basis))
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, w = A1[sl], A2[sl], rq[sl], wq[sl]
            wt = w * (x1 ** 2 * x2 ** 2 - (x1 ** 2 + x2 ** 2 - x ** 2) ** 2 / 4) * g_values(state, x1, x2, x, which)
            l1, l2, l3 = np.log(x1), np.log(x2), np.log(x)
            f = np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3 - al[:, None] * x1 - be[:, None] * x2)
            f += sign * np.exp(b[:, None] * l1 + a[:, None] * l2 + c[:, None] * l3 - be[:, None] * x1
                               - al[:, None] * x2)
            out += f @ wt
    return out


def second_order(basis, sign, E, bs, prec=320):
    import flint
    H, S = pe.build_matrices(basis, 2, sign)
    flint.ctx.prec = prec
    pi2 = flint.arb.pi() ** 2
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * pi2
    n = len(basis)
    rhs = flint.arb_mat(n, len(bs))
    for k, bv in enumerate(bs):
        for i in range(n):
            rhs[i, k] = flint.arb(repr(float(bv[i])))
    sol = A.solve(rhs, nonstop=True)
    vals = []
    for k, bv in enumerate(bs):
        tot = flint.arb(0)
        for i in range(n):
            tot += flint.arb(repr(float(bv[i]))) * sol[i, k]
        vals.append(float(tot.mid()))
    return vals


WEIGHT = {"B": 2.0 / 3.0, "C": 1.0 / 3.0, "RB": 2.0 / 3.0, "RC": 1.0 / 3.0}
SIGN = {"B": +1, "C": -1, "RB": +1, "RC": -1}    # RB, RC (run 24): the recoil sources share the spin factor of B, C


def run(state_path, which, omega, pairs, quad="std", deep=(), deepcap=3):
    t0 = time.time()
    state = ops.load_state(state_path)
    sign = SIGN[which]
    basis = basis_for(omega, pairs, sign, deep, deepcap)
    q = {"std": lambda: ops.rule(nR=16, nq=16, nr=32),
         "ladder2": lambda: ops.rule(nR=10, nq=10, nr=20, graded0=14),
         "ladder2fine": lambda: ops.rule(nR=14, nq=14, nr=28, graded0=16),
         "ladder3": lambda: ops.rule(nR=10, nq=10, nr=20, graded0=20),      # run 5: as run_ea_sep.py
         "ladder4": lambda: ops.rule(nR=10, nq=10, nr=20, graded0=24),
         "ladder5": lambda: ops.rule(nR=12, nq=12, nr=24, graded0=28)}[quad]()
    b = b_vector(state, basis, sign, q, which)
    rng = np.random.default_rng(3)
    noisy = [b * (1 + 1e-13 * rng.standard_normal(len(b))) for _ in range(2)]
    vals = second_order(basis, sign, state["E"], [b] + noisy)
    w = WEIGHT[which]
    return {"file": os.path.basename(state_path), "term": "E_" + which, "omega": omega, "pairs": pairs,
            "deep": list(deep), "deepcap": deepcap, "N": len(basis), "quad": quad, "E": w * vals[0], "noise 1e-13, two draws": [w * v for v in vals[1:]],
            "seconds": round(time.time() - t0, 1)}


def main():
    path, which, omega, pairs = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    quad = sys.argv[5] if len(sys.argv) > 5 and not sys.argv[5].startswith("--") else "std"
    deep, deepcap = (), 3
    for a in sys.argv:
        if a.startswith("--deep="):
            deep = tuple(int(v) for v in a[7:].split(","))
        if a.startswith("--deepcap="):
            deepcap = int(a[10:])
    res = run(path, which, omega, pairs, quad, deep, deepcap)
    print(json.dumps(res, indent=1))
    if "--save" in sys.argv:
        tag = ("_deep" + "_".join(str(k) for k in deep) if deep else "") + (f"_dc{deepcap}" if deepcap != 3 else "")
        name = f"e{which.lower()}_{os.path.basename(path)[4:-5]}_{pairs}_{omega}{tag}_{quad}.json"
        with open(os.path.join(HERE, "out", name), "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
