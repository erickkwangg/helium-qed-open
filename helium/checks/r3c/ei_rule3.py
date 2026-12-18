"""R3c (blind checker), run 33: rule EI-3 for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`) for helium 2³S (NOTES.md 8ca),
written knowing every point of rules EI-1 and EI-2 (8bx, 8bz), pushed before any number of its new store was read.

EI-3 is EI-2 with its input error of b1 measured by a second computation instead of random probes (EI-2's b1 probes, 1e-15 of
max|b1| on every component, moved the points by up to 1e7: they measure the size of the solution coefficients, not rounding),
and without EI-2's S(12) comparison (EA-5's S(12) b was computed in run 6 from a psi 1.3e-11 away from today's S(12)):
- second store: `ei_store.py store 14 union chunk=1000`, b' and b1' by the same values-only pass with 1000-point chunks instead
  of 1500 (other groupings of the long-double sums); G10: it is the same integral: max|b' - b| <= 1e-14 max|b|, psi's
  components of b' within 1e-15 relative of b's, max|b1' - b1| <= 1e-14 max|b1|, and kappa <= 100 (below).
- calibration: D_swap = max|b - b_EA5| / max|b_EA5| (EI-2: the other code path), D_chunk = max|b' - b| / max|b|,
  kappa = max(1, D_swap / D_chunk): if regrouping the sums moves b less than the other code path does, b1's regrouping
  difference is scaled up by that factor.
- new points: every union point of the value (ei_rule2.RESOLVE) solved again with the columns (b, b1) [G0], (b, b1'),
  (b', b1), (b', b1'). V_b1, V_b, V_bb: EI-1's value formula on EI-1's points with those replaced by that column; V_swap the
  same with EI-2's swap column (union points only).
- e_in = |V_swap - V| + kappa (|V_b1 - V| + 2 |dF10|), dF10 = F10's (b, b1') shift, standing for the psi-direction points
  S12_R10 and S10_R10 (the same response basis as F10, not re-solved; V moves by about 1.2 times a common shift of them);
  u = u(EI-1's formula) + e_in; G9: e_in <= u(EI-1's formula)/4. V_b and V_bb are reported, not used.

  python helium/checks/r3c/ei_rule3.py points   # the re-solves -> out/ei_rule3_points.json (values are not printed)
  python helium/checks/r3c/ei_rule3.py apply    # the rule -> out/ei_rule3.json

Every number is an estimate (long-double quadrature on variational wave functions, solved in 320-bit arb).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import ei_rule1 as R1  # noqa: E402
import ei_rule2 as R2  # noqa: E402

COLS = ("same", "b1 chunk", "b chunk", "both chunk")
CHUNK = 1000
G10_NORM = 1e-14
G10_PSI = 1e-15
KAPPA_MAX = 100.0
G9_FRAC = 0.25


def _formula_v(base, rows, col, e41):
    try:
        return R1.apply(R2.variant(base, rows, col), e41, g2c_max=R2.G2C_NORM, force=True)["V"]
    except (KeyError, ValueError, ZeroDivisionError, OverflowError):
        return None


def apply(P1, rows2, checks2, rows3, checks3, e41):
    """Rule EI-3 (NOTES.md 8ca). P1: EI-1's points; rows2, checks2: EI-2's re-solves and b checks (its swap column and
    D_swap = checks2["union"][0]); rows3: name -> {"d": [one value per COLS]} for ei_rule2.RESOLVE; checks3: {"b": [norm, psi],
    "b1": [norm, psi]} of the second store against the first (ei_rule2.b_checks)."""
    out = {"missing": [k for k in R2.RESOLVE if k not in rows3 or k not in rows2]}
    if out["missing"] or "b" not in checks3 or "b1" not in checks3 or "union" not in checks2:
        out["outcome"] = "no value: a point or a check is missing"
        return out
    g = {}
    g0 = max(abs(rows3[k]["d"][0] - P1[k][0]) for k in R2.RESOLVE)
    g["G0 re-solve"] = g0 <= R2.G0_MAX
    d_swap, d_chunk = checks2["union"][0], checks3["b"][0]
    kappa = max(1.0, d_swap / d_chunk) if d_chunk > 0 else float("inf")
    g["G10 second store"] = (d_chunk <= G10_NORM and checks3["b"][1] <= G10_PSI and checks3["b1"][0] <= G10_NORM
                             and kappa <= KAPPA_MAX)
    base = dict(P1)
    base["store b rel"] = (d_swap, 0.0)
    res = R1.apply(base, e41, g2c_max=R2.G2C_NORM)
    out.update({"G0 largest difference": g0, "D_swap": d_swap, "D_chunk": d_chunk, "kappa": kappa, "checks": checks3,
                "EI-1 formula": res})
    if res.get("outcome") != "value":
        out["guards"] = g
        out["outcome"] = "no value: EI-1's formula on its points: " + res.get("outcome", "")
        return out
    V, u1 = res["V"], res["u"]
    swap_rows = {k: rows2[k] for k in R2.RESOLVE}
    Vx = {"swap": _formula_v(base, swap_rows, 1, e41)}
    for col in range(1, len(COLS)):
        Vx[COLS[col]] = _formula_v(base, {k: rows3[k] for k in R2.RESOLVE}, col, e41)
    dF10 = rows3["F10"]["d"][1] - rows3["F10"]["d"][0]
    if Vx["swap"] is None or Vx["b1 chunk"] is None or not np.isfinite(kappa):
        e_in = float("inf")
    else:
        e_in = abs(Vx["swap"] - V) + kappa * (abs(Vx["b1 chunk"] - V) + 2 * abs(dF10))
    g["G9 input error"] = e_in <= G9_FRAC * u1
    shifts = {k: [rows3[k]["d"][c] - rows3[k]["d"][0] for c in range(1, len(COLS))] for k in R2.RESOLVE}
    out.update({"V variants": Vx, "dF10": dF10, "e_in": e_in, "shifts (b1 chunk, b chunk, both chunk)": shifts,
                "guards": g, "m*": res["m*"]})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    out.update({"V": V, "u": u1 + e_in, "u parts": {**res["u parts"], "input error e_in": e_in}, "outcome": "value"})
    return out


def points(workers=4, chunk=CHUNK, out_name="ei_rule3_points.json", rule="EI-3 (NOTES.md 8ca)"):
    """The re-solves against the store with `chunk`-point chunks (run 33: rule EI-4 calls this with chunk=1250 and its own
    file name; the defaults are EI-3's)."""
    import multiprocessing as mp
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import ei_bordered
    import run_ea_sep
    from ea_split import single_prims
    t0 = time.time()
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        dd = json.load(fh)
    with open(os.path.join(OUT, "ei_fo_14.json")) as fh:
        fo = json.load(fh)
    z = np.load(os.path.join(OUT, "b_vectors", "ei_store_14_union_ladder4.npz"))
    z2 = np.load(os.path.join(OUT, "b_vectors", f"ei_store_14_union_ladder4_c{chunk}.npz"))
    for key in ("prims", "k", "E"):
        if str(z[key]) != str(z2[key]):
            raise SystemExit(f"the second store's {key} differs from the first's")
    prims = [list(p) for p in json.loads(str(z["prims"]))]
    b, b1, b2, b12 = z["b"], z["b1"], z2["b"], z2["b1"]
    npsi = len(dd["primitives"])
    checks = {"b": R2.b_checks(b2, b, npsi), "b1": R2.b_checks(b12, b1, npsi)}
    where = {tuple(p): i for i, p in enumerate(prims)}

    def resp(m, n=8, deep=R1.DEEP5[:4], cap=3):
        return run_ea_sep.response_primitives(single_prims(m), n, deep, cap)

    want = {f"F{m}": resp(m) for m in (8, 9, 10, 11, 12)}
    for k in (0, 1, 2, 3, 5):
        want[f"F12_D{k}"] = resp(12, deep=R1.DEEP5[:k])
    want["G12"] = resp(12, n=10, cap=5)
    want["F10_D0"] = resp(10, deep=())
    assert set(want) == set(R2.RESOLVE)
    items = sorted(((name, sorted(where[tuple(p)] for p in sub)) for name, sub in want.items()), key=lambda it: -len(it[1]))
    R2._EB = ei_bordered.EIBordered(prims, dd["x"], fo["x1"], dd["energy"], fo["k"])
    R2._COLS = [(b, b1), (b, b12), (b2, b1), (b2, b12)]
    t_build = time.time() - t0
    rows = {}
    with mp.get_context("fork").Pool(workers) as pool:
        for name, row in pool.imap_unordered(R2._work, items):
            rows[name] = row
            print(json.dumps({"point": name, "N": row["N"], "seconds": row["seconds"]}), flush=True)
    res = {"rule": rule, "columns": COLS, "chunk": chunk, "checks": checks, "rows": rows,
           "seconds build": round(t_build, 1), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, out_name), "w") as fh:
        json.dump(res, fh, indent=1)
    return res


def main():
    if sys.argv[1:] == ["points"]:
        points()
        return
    with open(os.path.join(OUT, "ei_rule1_points.json")) as fh:
        P1 = {k: tuple(v) for k, v in json.load(fh)["points"].items()}
    with open(os.path.join(OUT, "ei_rule2_points.json")) as fh:
        p2 = json.load(fh)
    with open(os.path.join(OUT, "ei_rule3_points.json")) as fh:
        p3 = json.load(fh)
    res = apply(P1, p2["rows"], p2["checks"], p3["rows"], p3["checks"], R1.load_e41())
    res = {"rule": "EI-3 (NOTES.md 8ca)", **res}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "ei_rule3.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
