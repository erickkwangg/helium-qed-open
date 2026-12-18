"""R3c (blind checker), run 30: trial EI-T1 for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`): what it is read for is fixed in
NOTES.md 8bq, pushed before its points. A diagnostic on a small basis, no value.

psi = S(m) (cache/2S3_single_m.json, solve_states.py), response = run_ea_sep.response_primitives(psi, n, D4) (psi's primitives
first), quadrature ladder4 (as E'_A's stored b). Computed:
  k = <P^2/2> and x1 = psi's first-order change under P^2/2 = T + p1.p2 (recoil4.responses for T and p1.p2, 512 bits);
  b (E'_A's source h, p06form) and b1 (h1 = D62 psi + R psi1, ei_source) on the response basis, long double;
  exact S, H, T, p1.p2 on the response basis (recoil4.build_HST, mpol.build_P), K = T + p1.p2;
  the bordered value g (E'_A on this basis) and dg/dlambda = src + res + proj (ei_deriv's formula), 320 bits;
  g again by run_ea_sep's solve (the plumbing); noise: relative 1e-17 on every b_i and b1_i, two probes, seed 6.
Writes out/ei_trial1_<m>_<n>.json (and the b, b1 vectors to out/b_vectors/).

Run from the repository root:  python helium/checks/r3c/ei_trial1.py <m> <n> [smoke | parts=P] [ladder5]
(smoke: a coarse rule and output to /tmp only, to check that the script runs; not a trial point. parts=P, run 31: b and b1 by
ei_source.b_all's values-only pass over P processes instead of two serial passes, the same numbers within 1e-15 relative;
ladder5, run 31: the finer quadrature of rule EA-3's check, ops.rule(nR=12, nq=12, nr=24, graded0=28), files tagged _ladder5)
"""
import json
import math
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ei_deriv  # noqa: E402
import ei_source  # noqa: E402
import mpol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
import run_ea_sep  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

D4 = (10240, 40960, 163840, 655360)


def arb_col(vals):
    return flint.arb_mat([[flint.arb(v) if isinstance(v, str) else
                           flint.arb(np.format_float_positional(float(v), precision=30, unique=False))] for v in vals])


def main():
    t0 = time.time()
    m, n = int(sys.argv[1]), int(sys.argv[2])
    path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    prims = run_ea_sep.response_primitives(dd["primitives"], n, D4)
    npsi, N = len(dd["primitives"]), len(prims)
    basis = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in prims]
    # first-order change of psi on its own basis
    Hq, Sq, Tq = recoil4.build_HST(basis[:npsi])
    Pq = mpol.build_P(basis[:npsi], True)
    flint.ctx.prec = 512      # run 31: parse x at full precision (at 53 bits <H> moves by 3e-4 at S(14); at S(8) it was within 6e-20)
    xa = arb_col(dd["x"])
    E_chk, outs = recoil4.responses(Hq, Sq, [Tq, Pq], xa, prec=512)
    flint.ctx.prec = 53
    (tval, xT, _, bT), (pval, xP, _, bP) = outs
    k = tval + pval
    x1 = xT + xP
    t_fo = time.time() - t0
    # sources
    flags = sys.argv[3:]
    smoke = "smoke" in flags
    parts = ([int(f[len("parts="):]) for f in flags if f.startswith("parts=")] or [1])[0]
    quad = "ladder5" if "ladder5" in flags else "ladder4"       # run 31: ladder5 for rule EI-1's quadrature check (8bw)
    qtag = "_ladder5" if quad == "ladder5" else ""
    q = (ops.rule(nR=4, nq=4, nr=6, graded0=6) if smoke else ops.rule(nR=12, nq=12, nr=24, graded0=28) if quad == "ladder5"
         else ops.rule(nR=10, nq=10, nr=20, graded0=24))
    outdir = "/tmp" if smoke else os.path.join(HERE, "out")
    x1f = [float(x1[i, 0].mid()) for i in range(npsi)]
    state1 = ei_source.state1_from(state, x1f)
    vec_path = (os.path.join(outdir, f"ei_trial1_{m}_{n}_smoke.npz") if smoke
                else os.path.join(HERE, "out", "b_vectors", f"ei_trial1_{m}_{n}_{quad}.npz"))
    resumed = os.path.exists(vec_path)
    if resumed:          # added in run 30 after the points were started: reuse a stored b, b1 (same psi, rule, basis)
        z = np.load(vec_path)
        if json.loads(str(z["prims"])) != prims or str(z["k"]) != str(k.mid()):
            raise SystemExit("stored vectors do not match this point")
        b, b1 = z["b"], z["b1"]
    else:
        if parts > 1:    # added in run 31: the same vectors by b_all's values-only pass over `parts` processes (equal to the
            b, b1, _ = ei_source.b_all(state, state1, prims, q, float(k.mid()), parts=parts, with_bl=False)  # serial within 1e-15)
        else:
            b = ei_source.b_vectors(state, prims, q, which="h")
            b1 = ei_source.b_vectors(state, prims, q, which="h1", state1=state1, k=float(k.mid()))
        np.savez(vec_path, b=b, b1=b1, prims=np.array(json.dumps(prims)), k=np.array(str(k.mid())),
                 x1=np.array(json.dumps([str(x1[i, 0].mid()) for i in range(npsi)])))
    t_b = time.time() - t0
    # exact matrices on the response basis, and the derivative
    H, S, T = recoil4.build_HST(basis)
    P = mpol.build_P(basis, True)
    flint.ctx.prec = 320
    two_pi2 = 2 * flint.arb.pi() ** 2
    Sa, Ha, Ka = flint.arb_mat(S), flint.arb_mat(H), flint.arb_mat(T) + flint.arb_mat(P)
    E = flint.arb(dd["energy"])
    xp = arb_col(list(dd["x"]) + ["0"] * (N - npsi))
    x1p = flint.arb_mat([[x1[i, 0]] for i in range(npsi)] + [[flint.arb(0)]] * (N - npsi))
    xSx = (xp.transpose() * Sa * xp)[0, 0]
    scale = 1 / (two_pi2 * xSx).sqrt()
    xh, x1h = xp * scale, x1p * scale
    A = (Sa * E - Ha) * two_pi2
    u, u1 = Sa * xh * two_pi2, Sa * x1h * two_pi2
    Kd = (Ka - Sa * k) * two_pi2
    t_mat = time.time() - t0

    def point(bv, b1v):
        ba, b1a = arb_col(bv), arb_col(b1v)
        c, mu, g = ei_deriv.bordered(A, u, ba)
        src = 2 * (b1a.transpose() * c)[0, 0]
        res = (c.transpose() * Kd * c)[0, 0]
        proj = -2 * mu * (u1.transpose() * c)[0, 0]
        f = lambda z: float(z.mid())  # noqa: E731
        return {"g": f(g), "mu": f(mu), "src": f(src), "res": f(res), "proj": f(proj), "d": f(src + res + proj),
                "first": f((xh.transpose() * ba)[0, 0])}

    main_pt = point(b, b1)
    rng = np.random.default_rng(6)
    probes = []
    for _ in range(2):
        nb = b * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=N), dtype=np.longdouble))
        nb1 = b1 * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=N), dtype=np.longdouble))
        probes.append(point(nb, nb1))
    g_sep, first_sep = run_ea_sep.second_order_sep(prims, list(dd["x"]) + ["0"] * (N - npsi), dd["energy"], [b])
    out = {"trial": "EI-T1", "m": m, "n": n, "quad": quad, "parts": parts, "resumed_vectors": resumed, "N_psi": npsi, "N": N, "E": dd["energy"], "E_check": str(E_chk.mid()),
           "k": str(k.mid()), "t": str(tval.mid()), "p1p2": str(pval.mid()),
           "x1_border": [str(bT.mid()), str(bP.mid())], "point": main_pt, "probes": probes,
           "noise_d": max(abs(p["d"] - main_pt["d"]) for p in probes),
           "g_run_ea_sep": g_sep[0], "first_run_ea_sep": first_sep,
           "seconds": {"first_order": round(t_fo, 1), "b": round(t_b - t_fo, 1), "matrices": round(t_mat - t_b, 1),
                       "total": round(time.time() - t0, 1)}}
    with open(os.path.join(outdir, f"ei_trial1_{m}_{n}{qtag}{'_smoke' if smoke else ''}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out["seconds"]))


if __name__ == "__main__":
    main()
