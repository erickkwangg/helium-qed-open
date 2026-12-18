"""R3c (blind checker), run 31: stores for a rule for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`; NOTES.md 8bu to 8bw).
Integrals only: no response system is solved here and no value of E_i is formed.

  fo M          psi = S(M) (cache/2S3_single_M.json, solve_states.py): k = <P^2/2> and x1, psi's first-order change under
                P^2/2 = T + p1.p2 (recoil4.responses on psi's own basis, 512 bits), exactly as ei_trial1.py does;
                written to out/ei_fo_M.json (x1 to 40 digits, k to 30).
  merge M KIND  add the chunk-range files of a store into the whole file (they must tile [0, H) with H >= 1968, ladder4's chunks).
  store M KIND [LO HI]
                b (E'_A's source h, p06form) and b1 (h1 = D62 psi + R psi1, ei_source with the corrected D62 of 8bu) on the
                primitives of KIND, by ei_source.b_all's values-only pass over 4 processes, quadrature ladder4, chunks [LO, HI)
                of 1500 points of one ordering (ladder4 has 1968; b_all does both orderings of each chunk, 3936 chunk passes in
                all), default all; written to out/b_vectors/ei_store_M_KIND_ladder4[_LO_HI].npz. Ranges past 1968 are empty.
                KIND = union: rule EA-5's 948 functions (response_primitives(S(14), 8, D4) + the stored deep5/deg10 extras;
                       M must be 14), the basis of every E'_A point of EA-5;
                KIND = R10: response_primitives(S(10), 8, D4), the 460 functions of "R(10; 8) + D4" (EA-5's psi direction).
                chunk=C (run 33, rule EI-3): C points per chunk instead of 1500 (file tag _cC), the second computation of
                b and b1 that rule EI-3 reads (NOTES.md 8ca).

Run from the repository root:  python helium/checks/r3c/ei_store.py fo 14
                                python helium/checks/r3c/ei_store.py store 14 union
"""
import json
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ei_source  # noqa: E402
import mpol  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
import run_ea_sep  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

D4 = (10240, 40960, 163840, 655360)
TAG = "_R8_deep10240_40960_163840_655360_ladder4"


def load_psi(m):
    path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    return state, dd


def fo(m):
    t0 = time.time()
    state, dd = load_psi(m)
    prims = dd["primitives"]
    basis = [Primitive(a, b, c, to_fmpq(al), to_fmpq(be)) for a, b, c, al, be in prims]
    Hq, Sq, Tq = recoil4.build_HST(basis)
    Pq = mpol.build_P(basis, True)
    flint.ctx.prec = 512          # parse x at full precision: at S(14), x rounded to 53 bits moves <H> by 3e-4 (found in run 31)
    xa = flint.arb_mat([[flint.arb(v)] for v in dd["x"]])
    E_chk, outs = recoil4.responses(Hq, Sq, [Tq, Pq], xa, prec=512)
    if abs(float((E_chk - flint.arb(dd["energy"])).mid())) > 1e-25:
        raise SystemExit(f"E check failed: {E_chk.mid()} against {dd['energy']}")
    (tval, xT, _, bT), (pval, xP, _, bP) = outs
    k = tval + pval
    x1 = xT + xP
    out = {"m": m, "E": dd["energy"], "E_check": E_chk.mid().str(40, radius=False), "k": k.mid().str(30, radius=False),
           "t": tval.mid().str(30, radius=False), "p1p2": pval.mid().str(30, radius=False),
           "x1_border": [str(bT.mid()), str(bP.mid())],
           "x1": [x1[i, 0].mid().str(40, radius=False) for i in range(len(prims))], "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"ei_fo_{m}.json"), "w") as fh:
        json.dump(out, fh, indent=0)
    print(json.dumps({"m": m, "seconds": out["seconds"]}))


def kind_prims(m, kind):
    if kind == "union":
        if m != 14:
            raise SystemExit("the union is EA-5's, at psi = S(14)")
        _, dd = load_psi(14)
        prims = run_ea_sep.response_primitives(dd["primitives"], 8, D4)
        z = np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{TAG}_extra_deep5_deg10_b.npz"))
        return prims + json.loads(str(z["prims"]))
    if kind == "R10":
        _, d10 = load_psi(10)
        return run_ea_sep.response_primitives(d10["primitives"], 8, D4)
    raise SystemExit(f"unknown kind {kind}")


def store(m, kind, lo=0, hi=None, chunk=1500):
    """chunk (run 33, rule EI-3): the points per chunk of b_all's pass; another value regroups the long-double sums, a second
    computation of b and b1 with other rounding (file tag _c<chunk>); lo, hi count chunks of that size."""
    t0 = time.time()
    state, dd = load_psi(m)
    with open(os.path.join(OUT, f"ei_fo_{m}.json")) as fh:
        f = json.load(fh)
    if f["E"] != dd["energy"] or len(f["x1"]) != len(dd["primitives"]):
        raise SystemExit("ei_fo file does not match the cached psi")
    prims = kind_prims(m, kind)
    q = ops.rule(nR=10, nq=10, nr=20, graded0=24)          # ladder4, as E'_A's stored b and trial EI-T1
    state1 = ei_source.state1_from(state, [float(v) for v in f["x1"]])
    k = float(f["k"])
    b, b1, _ = ei_source.b_all(state, state1, prims, q, k, parts=4, chunk=chunk, with_bl=False, lo=lo, hi=hi)
    tag = ("" if chunk == 1500 else f"_c{chunk}") + ("" if (lo == 0 and hi is None) else f"_{lo}_{hi}")
    np.savez(os.path.join(OUT, "b_vectors", f"ei_store_{m}_{kind}_ladder4{tag}.npz"), b=b, b1=b1,
             prims=np.array(json.dumps(prims)), k=np.array(f["k"]), E=np.array(dd["energy"]), lo=lo,
             hi=-1 if hi is None else hi)
    print(json.dumps({"m": m, "kind": kind, "N": len(prims), "chunks": [lo, hi], "chunk": chunk,
                      "seconds": round(time.time() - t0, 1)}))


def merge(m, kind, nch=1968):
    """Add the chunk-range files of one store into the whole: they must tile [0, H) without gap or overlap, with H >= nch (the
    number of 1500-point chunks of one ordering of ladder4; ranges past it are empty), and share the basis, k and E."""
    import glob
    parts = []
    for f in glob.glob(os.path.join(OUT, "b_vectors", f"ei_store_{m}_{kind}_ladder4_*_*.npz")):
        z = np.load(f)
        parts.append((int(z["lo"]), int(z["hi"]), z))
    parts.sort(key=lambda t: t[0])
    edges = [(lo, hi) for lo, hi, _ in parts]
    if not parts or parts[0][0] != 0 or parts[-1][1] < nch or any(edges[i][1] != edges[i + 1][0] for i in range(len(edges) - 1)):
        raise SystemExit(f"the parts do not tile [0, H >= {nch}): {edges}")
    z0 = parts[0][2]
    for _, _, z in parts:
        if str(z["prims"]) != str(z0["prims"]) or str(z["k"]) != str(z0["k"]) or str(z["E"]) != str(z0["E"]):
            raise SystemExit("the parts are not of one store")
    b = sum((z["b"] for _, _, z in parts), np.zeros(len(z0["b"]), dtype=np.longdouble))
    b1 = sum((z["b1"] for _, _, z in parts), np.zeros(len(z0["b1"]), dtype=np.longdouble))
    np.savez(os.path.join(OUT, "b_vectors", f"ei_store_{m}_{kind}_ladder4.npz"), b=b, b1=b1, prims=z0["prims"], k=z0["k"],
             E=z0["E"], lo=0, hi=-1, parts=np.array(json.dumps(edges)))
    print(json.dumps({"merged": edges}))


def main():
    if sys.argv[1] == "merge":
        merge(int(sys.argv[2]), sys.argv[3])
        return
    if sys.argv[1] == "fo":
        fo(int(sys.argv[2]))
    elif sys.argv[1] == "store":
        chunk = 1500
        args = []
        for a in sys.argv[4:]:
            if a.startswith("chunk="):
                chunk = int(a[6:])
            else:
                args.append(a)
        lo = int(args[0]) if len(args) > 0 else 0
        hi = int(args[1]) if len(args) > 1 else None
        store(int(sys.argv[2]), sys.argv[3], lo, hi, chunk)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
