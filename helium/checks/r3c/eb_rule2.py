"""R3c (blind checker), run 10: rule EB-2 for E_B (NOTES.md 5q). The rule was fixed and pushed before any solve on its new
stores; `apply` applies it as written and reads no published or lead value.

EB-2 is rule EB-1 (eb_rule1.py, NOTES.md 5o), applied unchanged by eb_rule1.apply to EB-1's stored points, except for the
last clause of G10 and one added guard, G12 (5q says why):
- G10: the degree check point C11 = F(14; 11; D4) keeps EB-1's first two clauses (-|t_10| <= t_next <= 1e-12 and
  C11 >= V - u). The third, "probe noise <= 0.1 u", becomes "real input error <= 0.1 u": e11 = C11' - C11, where C11' is
  the same point with every input on G6's second rule pair (b by ladder5, chi_s' by ladder4q40) at psi S(14). C11's probe
  noise is reported, not tested. (If n* < 10, G10 stays EB-1's, which reads a point of the series, not C11.)
- G12: the same rule change at the value's base point, e10 = F'(14; 10; D4) - F(14; 10; D4), has |e10| <= 1e-8; the
  second-pair stores are consistent (the same primitives, in the same order, as the first pair's; the same alpha and beta in
  their n = 10 and n = 11 stores, relative 1e-14; S(14)'s energy string); and the first-pair values of this joined solve
  reproduce EB-1's C11 and F(14; 10; D4) within 1e-13.
- V is EB-1's V; u is EB-1's u plus |e10|.

Run from the repository root, after the stores of NOTES.md 5q (eb_store.py) exist:
    python helium/checks/r3c/eb_rule2.py points     # -> out/eb_rule2_points.json
    python helium/checks/r3c/eb_rule2.py apply      # -> out/eb_rule2.json
Every number is an estimate (double-precision quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_rule1 as r  # noqa: E402

E10_MAX = 1e-8        # G12: |e10|, G6's bound
REPRO_MAX = 1e-13     # G12: the first-pair values of the joined solve against EB-1's stored C11 and F(14; 10; D4)
REL_ALBE = 1e-14      # G12: alpha and beta of the n = 10 and n = 11 stores of one rule pair
RULE2 = ("ladder5", "ladder4q40")


def joined(n10_path, extra_path):
    """The n = 10 store joined with the store of the functions the n = 11 ladder adds; (prims, b, a_k, alpha, beta, energy,
    ok), ok = 1.0 if the two stores have the same alpha, beta (relative REL_ALBE), energy, kind 'sum' and no common
    function."""
    p, b, a, al, be, e, k = r.load_store(n10_path)
    px, bx, ax, alx, bex, ex, kx = r.load_store(extra_path)
    ok = (abs(alx - al) <= REL_ALBE * abs(al) and abs(bex - be) <= REL_ALBE * abs(be) and ex == e and k == kx == "sum"
          and not set(map(tuple, px)) & set(map(tuple, p)))
    return p + px, np.concatenate([b, bx]), np.concatenate([a, ax]), al, be, e, 1.0 if ok else 0.0


def solve_pair(first, second, n_lo, n_hi, deep):
    """first, second: (n10_path, extra_path) of the two rule pairs. One matrix (same basis, same E) serves both pairs and
    EB-1's two probes of the first. Returns name -> [F, noise, plain, coefficient] for the first pair ('_r1') and the
    second ('_r2') at n_lo and n_hi, and 'consistent2' (1.0 or 0.0)."""
    import run_ebc
    p1, b1, a1, al1, be1, e1, ok1 = joined(*first)
    p2, b2, a2, al2, be2, e2, ok2 = joined(*second)
    same = 1.0 if (ok1 and ok2 and p1 == p2 and e1 == e2) else 0.0
    bo = r.Bordered(p1, e1)
    where = {tuple(q): i for i, q in enumerate(p1)}
    sets = r.probe_sets(b1, a1, al1, be1) + [(b2, a2, float(al2), float(be2))]
    rows = {}
    for n in (n_lo, n_hi):
        idx = sorted(where[k] for k in r.keyed(run_ebc.ladder_basis(n, +1, deep)))
        res = bo.solve(idx, sets)
        F = res[0][0]
        noise = max(abs(x[0] - F) for x in res[1:3])
        rows[f"n{n}_r1"] = [F, noise, res[0][1], res[0][2]]
        rows[f"n{n}_r2"] = [res[3][0], None, res[3][1], res[3][2]]
        print(json.dumps({"n": n, "N": len(idx) + 1}), flush=True)       # values are read only after the run
    rows["consistent2"] = [same, 0.0, None, None]
    return rows, e1


def points():
    t0 = time.time()
    first = (r.store_path(14), r.store_path(14, extra="_extra_n10", n=11))
    second = (r.store_path(14, *RULE2), r.store_path(14, *RULE2, extra="_extra_n10", n=11))
    rows, energy = solve_pair(first, second, 10, 11, r.DEEP)
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        if json.load(fh)["energy"] != energy:
            rows["consistent2"][0] = 0.0
    res = {"rule": "EB-2 (NOTES.md 5q)", "psi": "S(14)", "points": rows, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "eb_rule2_points.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def apply(P1, P2):
    """Rule EB-2. P1: EB-1's points (name -> (F, noise, plain, coefficient)); P2: this rule's joined solve (solve_pair's
    rows for n = 10, 11)."""
    res1 = r.apply(P1)
    out = {"EB-1 outcome": res1["outcome"], "n*": res1.get("n*")}
    if "V" not in res1 and "rejected V" not in res1:
        out["outcome"] = "no value: EB-1's guards before the check points fail (" + res1["outcome"] + ")"
        out["EB-1"] = res1
        return out
    g = dict(res1["guards"])
    V = res1.get("V", res1.get("rejected V"))
    u1 = res1.get("u", res1.get("rejected u"))
    ns = res1["n*"]
    need = ["n10_r1", "n10_r2", "n11_r1", "n11_r2", "consistent2"]
    if any(k not in P2 for k in need):
        out["outcome"] = "no value: a point is missing"
        out["missing"] = [k for k in need if k not in P2]
        return out
    e10 = P2["n10_r2"][0] - P2["n10_r1"][0]
    e11 = P2["n11_r2"][0] - P2["n11_r1"][0]
    u = u1 + abs(e10)
    repro = max(abs(P2["n11_r1"][0] - P1["C11"][0]), abs(P2["n10_r1"][0] - P1["F14_n10"][0]))
    ch = res1["checks"]
    t_n = P1[f"F14_n{ns}"][0] - P1[f"F14_n{ns - 1}"][0]
    if ns == 10:
        band = -abs(t_n) <= ch["t_next"] <= r.G3_TOL and ch["next point"] >= V - u
        g["G10 degree check"] = bool(band and abs(e11) <= r.CHECK_NOISE * u)
    g["G12 rule change at S(14)"] = bool(abs(e10) <= E10_MAX and P2["consistent2"][0] == 1.0 and repro <= REPRO_MAX)
    out.update({"base F(14; n*; D4)": res1["base F(14; n*; D4)"], "T_deg": res1["T_deg"], "T_d": res1["T_d"],
                "T_psi": res1["T_psi"], "u parts": {**res1["u parts"], "rule change at S(14), |e10|": abs(e10)},
                "checks": {**ch, "e11 (real input error of C11)": e11, "e10": e10, "0.1 u": r.CHECK_NOISE * u,
                           "probe noise of C11 (reported, not tested)": P2["n11_r1"][1],
                           "reproduction of EB-1's points": repro}, "guards": g})
    if all(g.values()):
        out.update({"outcome": "value", "V": V, "u": u})
    else:
        out.update({"outcome": "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed",
                    "rejected V": V, "rejected u": u})
    return out


def load_eb1_points():
    P = {}
    for m in ("10", "12", "14", "14c11", "16"):
        f = os.path.join(OUT, f"eb_rule1_points_{m}.json")
        if m == "14c11" and not os.path.exists(f):
            continue
        with open(f) as fh:
            P.update({k: tuple(x) for k, x in json.load(fh)["points"].items()})
    return P


def main():
    if sys.argv[1] == "points":
        points()
        return
    P1 = load_eb1_points()
    with open(os.path.join(OUT, "eb_rule2_points.json")) as fh:
        P2 = {k: tuple(x) for k, x in json.load(fh)["points"].items()}
    res = apply(P1, P2)
    res = {"rule": "EB-2 (NOTES.md 5q)", "points": {k: list(x) for k, x in P2.items()}, **res}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "eb_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
