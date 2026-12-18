"""R3c (blind checker), run 33: rule EI-2 for E_i of PYP16 (arXiv:1610.04060v1, eq. label `Ei`) for helium 2³S (NOTES.md 8by),
written knowing every point of rule EI-1 and the diagnostic of NOTES.md 8bx, pushed before its new points.

EI-2 keeps rule EI-1's points, value formula and guards (ei_rule1.apply; m* = 12, decided by EI-1's F13 noise) with two changes:
- G2's third clause is norm-relative: max|b - b_EA5| <= 1e-14 max|b_EA5| over the union, and psi's own components within
  1e-15 relative each (8bx measured 6.1e-16 and 1.6e-18); the same two for the S(12) store (R10) against EA-5's S(12) b.
- the input error of b and b1 is measured. New points: every union point that enters the value (RESOLVE) and S12_R10, solved
  again by the same subset solve with four columns: (b, b1), which must give EI-1's value (G0, plumbing); (b_EA5, b1), the
  swap: rule EA-5's stored b (p06form's b_vectors, the other code path) in place of the store's b; and (b, b1 + e_s),
  s = 7, 8, the b1 probes: e_s = 1e-15 max|b1| U(-1, 1) with seed s (b1 has no second code path; 1e-15 is above b's measured
  6.1e-16). V_swap, V_7, V_8 = EI-1's value formula on EI-1's points with the re-solved ones replaced by that column;
  e_in = |V_swap - V| + max_s |V_s - V|; u = u(EI-1's formula) + e_in; G9: e_in <= u(EI-1's formula)/4.

  python helium/checks/r3c/ei_rule2.py points   # the re-solves -> out/ei_rule2_points.json (values are not printed)
  python helium/checks/r3c/ei_rule2.py apply    # the rule -> out/ei_rule2.json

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

RESOLVE = ("F8", "F9", "F10", "F11", "F12", "F12_D0", "F12_D1", "F12_D2", "F12_D3", "F12_D5", "G12", "F10_D0")
COLS = ("same", "swap", "b1 probe 7", "b1 probe 8")
EPS1 = 1e-15                # b1 probes: every component moved by up to EPS1 max|b1|
SEEDS = (7, 8)
G0_MAX = 1e-12              # the re-solve's first column against EI-1's value
G2C_NORM = 1e-14            # max|b - b_EA5| / max|b_EA5|
G2C_PSI = 1e-15             # psi's own components, relative each
G9_FRAC = 0.25              # e_in <= G9_FRAC u(EI-1's formula)


def columns(b, b_ea5, b1, seeds=SEEDS, eps=EPS1):
    """The four (b, b1) columns of a re-solve (COLS order)."""
    out = [(b, b1), (b_ea5, b1)]
    scale = np.max(np.abs(b1))
    for s in seeds:
        rng = np.random.default_rng(s)
        out.append((b, b1 + np.asarray(rng.uniform(-1.0, 1.0, size=len(b1)), dtype=np.longdouble) * (eps * scale)))
    return out


def b_checks(b, old, npsi):
    """[max|b - old| / max|old|, largest relative difference on the first npsi (psi's own) components]."""
    b, old = np.asarray(b, dtype=np.longdouble), np.asarray(old, dtype=np.longdouble)
    norm = float(np.max(np.abs(b - old)) / np.max(np.abs(old)))
    psi = float(np.max(np.abs((b[:npsi] - old[:npsi]) / old[:npsi]))) if npsi else 0.0
    return [norm, psi]


def variant(P1, rows, col):
    """EI-1's points with every re-solved point replaced by column col of its re-solve (its EI-1 noise kept)."""
    P = dict(P1)
    for name, r in rows.items():
        P[name] = (r["d"][col], P1[name][1])
    return P


def apply(P1, rows, checks, e41):
    """Rule EI-2 (NOTES.md 8by). P1: EI-1's points (name -> (value, noise)); rows: name -> {"d": [one value per COLS]} for
    RESOLVE and S12_R10; checks: {"union": [norm, psi], "S12": [norm, psi]} (b_checks against EA-5's stored b)."""
    out = {"missing": [k for k in list(RESOLVE) + ["S12_R10"] if k not in rows]}
    if out["missing"] or "union" not in checks or "S12" not in checks:
        out["outcome"] = "no value: a point or a check is missing"
        return out
    g = {}
    g0 = max(abs(rows[k]["d"][0] - P1[k][0]) for k in rows)
    g["G0 re-solve"] = g0 <= G0_MAX
    g["G2c norm-relative b"] = all(checks[k][0] <= G2C_NORM and checks[k][1] <= G2C_PSI for k in ("union", "S12"))
    base = dict(P1)
    base["store b rel"] = (checks["union"][0], 0.0)          # EI-1's third G2 clause, now norm-relative (limit G2C_NORM)
    res = R1.apply(base, e41, g2c_max=G2C_NORM)
    out.update({"G0 largest difference": g0, "b checks": checks, "EI-1 formula": res})
    if res.get("outcome") != "value":
        out["guards"] = g
        out["outcome"] = "no value: EI-1's formula on its points: " + res.get("outcome", "")
        return out
    V, u1 = res["V"], res["u"]
    Vx = {}
    for col in range(1, len(COLS)):
        try:
            Vx[COLS[col]] = R1.apply(variant(base, rows, col), e41, g2c_max=G2C_NORM, force=True)["V"]
        except (KeyError, ValueError, ZeroDivisionError, OverflowError):
            Vx[COLS[col]] = None
    if any(x is None for x in Vx.values()):
        e_in = float("inf")
    else:
        e_in = abs(Vx["swap"] - V) + max(abs(Vx[c] - V) for c in COLS[2:])
    g["G9 input error"] = e_in <= G9_FRAC * u1
    shifts = {k: [rows[k]["d"][c] - rows[k]["d"][0] for c in range(1, len(COLS))] for k in rows}
    out.update({"V variants": Vx, "e_in": e_in, "shifts (swap, b1 probe 7, b1 probe 8)": shifts, "guards": g,
                "m*": res["m*"]})
    if not all(g.values()):
        out["outcome"] = "no value: " + ", ".join(k for k, ok in g.items() if not ok) + " failed"
        return out
    out.update({"V": V, "u": u1 + e_in, "u parts": {**res["u parts"], "input error e_in": e_in}, "outcome": "value"})
    return out


_EB, _COLS = None, None


def _work(item):
    name, idx = item
    t = time.time()
    if name == "S12_R10":
        d = _s12_resolve()
    else:
        d = [w["d"] for w in _EB.solve(idx, _COLS)]
    return name, {"N": len(idx) if idx is not None else None, "d": d, "seconds": round(time.time() - t, 1)}


def _s12_resolve():
    """S12_R10 as EI-1's points() solves it (psi = S(12) on R10, its own store), with EA-5's S(12) b as the swap."""
    import ei_bordered
    import run_ea_sep
    with open(os.path.join(HERE, "cache", "2S3_single_12.json")) as fh:
        d12 = json.load(fh)
    with open(os.path.join(OUT, "ei_fo_12.json")) as fh:
        fo12 = json.load(fh)
    z12 = np.load(os.path.join(OUT, "b_vectors", "ei_store_12_R10_ladder4.npz"))
    p12 = run_ea_sep.response_primitives(d12["primitives"], 8, R1.DEEP5[:4])
    old12 = np.load(os.path.join(OUT, "b_vectors", f"sep_single_12{R1.TAG}_b.npz"))["b"]
    eb12 = ei_bordered.EIBordered(p12, d12["x"], fo12["x1"], d12["energy"], fo12["k"])
    w12 = {tuple(p): i for i, p in enumerate(p12)}
    r10 = [list(p) for p in json.loads(str(z12["prims"]))]
    idx12 = [w12[tuple(p)] for p in r10]
    full_b, full_b1 = np.zeros(len(p12), dtype=np.longdouble), np.zeros(len(p12), dtype=np.longdouble)
    full_b[idx12], full_b1[idx12] = z12["b"], z12["b1"]
    full_old = np.zeros(len(p12), dtype=np.longdouble)
    full_old[idx12] = old12[idx12]
    return [w["d"] for w in eb12.solve(sorted(idx12), columns(full_b, full_old, full_b1))]


def s12_checks():
    """b_checks of the S(12) store against EA-5's S(12) b on R10's components (psi's: those among S(12)'s primitives)."""
    import run_ea_sep
    with open(os.path.join(HERE, "cache", "2S3_single_12.json")) as fh:
        d12 = json.load(fh)
    z12 = np.load(os.path.join(OUT, "b_vectors", "ei_store_12_R10_ladder4.npz"))
    p12 = run_ea_sep.response_primitives(d12["primitives"], 8, R1.DEEP5[:4])
    old12 = np.load(os.path.join(OUT, "b_vectors", f"sep_single_12{R1.TAG}_b.npz"))["b"]
    if len(old12) != len(p12):
        raise SystemExit(f"EA-5's S(12) b has {len(old12)} components, the response {len(p12)}")
    w12 = {tuple(p): i for i, p in enumerate(p12)}
    idx12 = [w12[tuple(p)] for p in json.loads(str(z12["prims"]))]
    npsi = len(d12["primitives"])
    order = sorted(range(len(idx12)), key=lambda j: idx12[j])        # psi's components (index < npsi) first
    b = np.asarray(z12["b"])[order]
    old = old12[[idx12[j] for j in order]]
    return b_checks(b, old, sum(1 for i in idx12 if i < npsi))


def points(workers=4):
    import multiprocessing as mp
    sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))
    import ei_bordered
    import run_ea_sep
    from ea_split import single_prims
    global _EB, _COLS
    t0 = time.time()
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        dd = json.load(fh)
    with open(os.path.join(OUT, "ei_fo_14.json")) as fh:
        fo = json.load(fh)
    z = np.load(os.path.join(OUT, "b_vectors", "ei_store_14_union_ladder4.npz"))
    prims = [list(p) for p in json.loads(str(z["prims"]))]
    b, b1 = z["b"], z["b1"]
    old = np.concatenate([np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{R1.TAG}_b.npz"))["b"],
                          np.load(os.path.join(OUT, "b_vectors", f"sep_single_14{R1.TAG}_extra_deep5_deg10_b.npz"))["b"]])
    checks = {"union": b_checks(b, old, len(dd["primitives"])), "S12": s12_checks()}
    where = {tuple(p): i for i, p in enumerate(prims)}

    def resp(m, n=8, deep=R1.DEEP5[:4], cap=3):
        return run_ea_sep.response_primitives(single_prims(m), n, deep, cap)

    want = {f"F{m}": resp(m) for m in (8, 9, 10, 11, 12)}
    for k in (0, 1, 2, 3, 5):
        want[f"F12_D{k}"] = resp(12, deep=R1.DEEP5[:k])
    want["G12"] = resp(12, n=10, cap=5)
    want["F10_D0"] = resp(10, deep=())
    assert set(want) == set(RESOLVE)
    items = sorted(((name, sorted(where[tuple(p)] for p in sub)) for name, sub in want.items()), key=lambda it: -len(it[1]))
    items.insert(0, ("S12_R10", None))
    _EB = ei_bordered.EIBordered(prims, dd["x"], fo["x1"], dd["energy"], fo["k"])
    _COLS = columns(b, old, b1)
    t_build = time.time() - t0
    rows = {}
    with mp.get_context("fork").Pool(workers) as pool:
        for name, row in pool.imap_unordered(_work, items):
            rows[name] = row
            print(json.dumps({"point": name, "N": row["N"], "seconds": row["seconds"]}), flush=True)
    res = {"rule": "EI-2 (NOTES.md 8by)", "columns": COLS, "eps1": EPS1, "seeds": SEEDS, "checks": checks, "rows": rows,
           "seconds build": round(t_build, 1), "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ei_rule2_points.json"), "w") as fh:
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
    res = apply(P1, p2["rows"], p2["checks"], R1.load_e41())
    res = {"rule": "EI-2 (NOTES.md 8by)", **res}
    print(json.dumps(res, indent=1, default=str))
    with open(os.path.join(OUT, "ei_rule2.json"), "w") as fh:
        json.dump(res, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
