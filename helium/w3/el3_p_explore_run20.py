#!/usr/bin/env python3
"""W3 run 20 (helium 2^3P, E_L3): the two 3P^o selections together, the three odd families enlarged on one
whole row with the state at Omega = 10, and the offset of run 18 read on it (NOTES.md section 28).
Every number is an **estimate**. Pointwise quantities and differences of two rows only: this script forms no
E0(K), fits no row, gives no value or estimate of E_L3, and compares nothing with a published number. The
one-electron remainder w_H is our own exact response of He+(1s) (run 1; el3_tail.w_hydrogen).

    python helium/w3/el3_p_explore_run20.py            # writes helium/w3/el3_p_explore_run20.txt

Part 1: steps of one family between two partial rows, read as in run 19 (el3_p_explore_run19.bulk_steps).
Part 2: the offset kPt - (large-k form with our constants) - rho w_H on whole rows put together by
el3_p_pl3.merge, and its size against rule A3P's u for A_3.
The nested selections of the 3F^o family (el3_p_chain.py) have their own table, el3_p_chain_rows/*.txt.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_pl3 as drv  # noqa: E402
import el3_p_explore_run19 as ex  # noqa: E402

PAIRS = [
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6"),            # run 19: (5/2, 5/2), powers 4 to 6
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b1s6"),             # run 19: (3/5, 2), the outer p wave, powers 4 to 6
    ("Po", "S6_Po_dp35_T4", "S6_Po_dp35_T4_b55_6_b1s6"),       # run 20: both together
    ("Po", "S6_Po_dp35_T4", "S6_Po_bulk5_dp35_T4"),            # run 19: the bulk sets raised as a whole
    ("Po", "S10_PoDoFo_dp35", "S10_PoDo_dp35_b55_6_b1s6"),     # run 20: both together, the state at Omega = 10
    ("Do", "S6_Do_dp35_T2", "S6_Do_dp35_T2_b55_6"),            # run 19
    ("Do", "S10_PoDoFo_dp35", "S10_PoDo_dp35_b55_6_b1s6"),     # run 20: the same with the state at Omega = 10
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_8"),         # run 19 (addendum)
    ("Fo", "S10_PoDoFo_dp35", "S10_Fo_dp35_T4_b55_10"),        # run 20: the pair to power 10, if the row is there
]

WHOLES = [
    ("state Omega = 10, run 18's selected families", "S10_O3_sel_merged", []),
    ("with (5/2, 5/2) to 8 in 3F^o (run 19)", "S10_O3_sel_merged", ["S10_Fo_dp35_T4_b55_8"]),
    ("with that and the enlarged 3P^o and 3D^o (one row)", "S10_O3_sel_merged",
     ["S10_Fo_dp35_T4_b55_8", "S10_PoDo_dp35_b55_6_b1s6"]),
    ("the same with (5/2, 5/2) to 10 in 3F^o", "S10_O3_sel_merged",
     ["S10_Fo_dp35_T4_b55_10", "S10_PoDo_dp35_b55_6_b1s6"]),
]


_TAIL = {}


def offset(row):
    """run 19's reading, el3_p_explore_run19.offset, with the one-electron remainder computed once."""
    import numpy as np
    if not _TAIL:
        import el3_tail
        c, _ = drv.constants()
        _TAIL["rho_wh"] = el3_tail.rho(c["B3"]) * np.array([el3_tail.w_hydrogen(float(k)) for k in ex.KOFF])
    return drv.remainder(row, ex.KOFF) - _TAIL["rho_wh"]


def offsets():
    out = []
    for label, base, parts in WHOLES:
        if not all((ex.B / f"{n}.json").exists() for n in [base] + parts):
            continue
        row = ex.merged(base, parts)
        out.append({"label": label, "N": {f: p["N"] for f, p in row["families"].items()},
                    "offset": [float(v) for v in offset(row)], "checks": drv.checks(row),
                    "closure_A3": row["closure"]["A3"], "moment_A3": row["moments"]["A3"]})
    return out


CHAINS = HERE / "el3_p_chain_rows"


def chain(name, text):
    import json
    path = CHAINS / f"{name}.json"
    if not path.exists():
        return None
    return next((c for c in json.loads(path.read_text())["chains"] if c["chain"] == text), None)


def tails(steps, powers):
    """Two guesses of what the powers beyond the last one would add to a quantity whose steps per power are
    `steps` (the last four are used): steps that keep their mean ratio (a geometric series), and steps that fall
    like a power of the total power (fitted to the first and the last of the four; summed by an integral).
    Guesses from differences of rows, not measurements; no value."""
    import math
    s4, p4 = steps[-4:], powers[-4:]
    r = (s4[-1] / s4[0]) ** (1 / 3)
    geometric = s4[-1] * r / (1 - r)
    q = math.log(s4[0] / s4[-1]) / math.log(p4[-1] / p4[0])
    power_law = s4[-1] * p4[-1] ** q * (p4[-1] + 0.5) ** (1 - q) / (q - 1) if q > 1 else float("inf")
    return {"ratio": r, "geometric": geometric, "exponent": q, "power_law": power_law}


def chain_summary():
    """Part 3: the nested selections of the 3F^o family (el3_p_chain.py), read cut against cut."""
    L, out = [], {}
    for name, text, label in (("S6_Fo_b55_T10", "t", "every function of the pair, total power 4 to 10"),
                              ("S6_Fo_b55_T14a2", "t", "power of electron 1 at most 2, total power 4 to 14"),
                              ("S6_Fo_b55_T14a2", "t:a<=1", "power of electron 1 at most 1, total power 4 to 14"),
                              ("S6_Fo_b55_T14a2_o10", "t", "the same as the second, at quadrature order 10")):
        c = chain(name, text)
        if c is None:
            continue
        powers = [x["value"] for x in c["cuts"]]
        w = [x["dkPt"][-1] for x in c["cuts"]]
        f = [x["fitted_LW_G9"] for x in c["cuts"]]
        dw = [w[0]] + [b - a for a, b in zip(w, w[1:])]
        df = [f[0]] + [b - a for a, b in zip(f, f[1:])]
        tw, tf = tails(dw, powers), tails(df, powers)
        out[(name, text)] = {"powers": powers, "weight": w, "fitted": f, "weight_steps": dw, "fitted_steps": df,
                             "tail_weight": tw, "tail_fitted": tf}
        L += [f"{name}, chain {text}: {label}",
              "   power:                      " + "".join("%9d" % v for v in powers),
              "   kPt at 1e5 (1e-4), step:    " + "".join("%9.3f" % (v * 1e4) for v in dw),
              "   fitted limit (LW on G9), step:" + "".join("%9.4f" % v for v in df)[2:],
              f"   last four steps: mean ratio {tw['ratio']:.2f} (weight), {tf['ratio']:.2f} (fitted limit); if the steps kept it, the powers",
              f"   beyond {powers[-1]} would add {tw['geometric'] * 1e4:+.2f}e-4 and {tf['geometric']:+.4f}; if they fell like the power -{tw['exponent']:.2f} and",
              f"   -{tf['exponent']:.2f} of the total power, {tw['power_law'] * 1e4:+.2f}e-4 and {tf['power_law']:+.4f}. Guesses, not measurements."]
    a, b = chain("S6_Fo_b55_T14a2", "t"), chain("S6_Fo_b55_T14a2_o10", "t")
    if a and b:
        dk = max(abs(x - y) for ca, cb in zip(a["cuts"], b["cuts"]) for x, y in zip(ca["dkPt"], cb["dkPt"]))
        dfit = max(abs(ca["fitted_LW_G9"] - cb["fitted_LW_G9"]) for ca, cb in zip(a["cuts"], b["cuts"]))
        de0 = max(abs(ca["dE0_3000"] - cb["dE0_3000"]) for ca, cb in zip(a["cuts"], b["cuts"]))
        out["order"] = {"dkPt": dk, "fitted": dfit, "dE0_3000": de0}
        L += ["", f"Quadrature order 8 against 10 on the 11 cuts with the cap 2 (the same exact matrices): the steps of kPt agree to",
              f"   {dk:.1e}, of the low integral at K = 3000 to {de0:.1e}, of the fitted limit to {dfit:.1e}."]
    # the chains to total power 24 with caps on both electrons: where the two quadrature orders stop agreeing
    for text, label in (("t", "powers of both electrons at most 2"), ("t:a<=1,b<=1", "powers of both electrons at most 1")):
        a, b = chain("S6_Fo_b55_T24a2b2", text), chain("S6_Fo_b55_T24a2b2_o10", text)
        if not (a and b):
            continue
        powers = [x["value"] for x in a["cuts"]]
        f8, f10 = ([x["fitted_LW_G9"] for x in c["cuts"]] for c in (a, b))
        w8, w10 = ([x["dkPt"][-1] for x in c["cuts"]] for c in (a, b))
        n = [x["N"] - a["base"]["N"] for x in a["cuts"]]
        step = [f8[0]] + [y - x for x, y in zip(f8, f8[1:])]
        gap = [abs(x - y) for x, y in zip(f8, f10)]
        # the cuts are read only as far as the two orders agree on the fitted limit to 5 % of the step of that power
        clean = next((i for i, (g, st) in enumerate(zip(gap, step)) if g > 0.05 * abs(st)), len(powers))
        tf = tails(step[:clean], powers[:clean])
        tw = tails([w8[0]] + [y - x for x, y in zip(w8, w8[1:])][:clean - 1], powers[:clean])
        out[("S6_Fo_b55_T24a2b2", text)] = {
            "powers": powers, "functions": n, "fitted_8": f8, "fitted_10": f10, "weight_8": w8, "weight_10": w10,
            "gap": gap, "clean_to": powers[clean - 1], "tail_fitted": tf, "tail_weight": tw}
        L += ["", f"S6_Fo_b55_T24a2b2, chain {text}: {label}, total power 4 to 24, at quadrature orders 8 and 10",
              "   power  functions  kPt at 1e5 (1e-4)   fitted limit, order 8   order 10   difference   step (order 8)"]
        L += ["   %5d %9d %15.4f %19.6f %14.6f %12.1e %12.6f%s" % (
            t, m, w * 1e4, x, y, g, st, "" if i < clean else "   not read")
            for i, (t, m, w, x, y, g, st) in enumerate(zip(powers, n, w8, f8, f10, gap, step))]
        L += [f"   The two orders agree to 5 % of the step up to power {powers[clean - 1]}; beyond it the difference grows by a factor of 4 to 5",
              f"   per power and the cuts are not read. Last four steps read: mean ratio {tf['ratio']:.2f}; if the steps kept it, the powers",
              f"   beyond {powers[clean - 1]} would add {tf['geometric']:+.4f} to the fitted limit ({tw['geometric'] * 1e4:+.2f}e-4 to the weight); if they fell like the power",
              f"   -{tf['exponent']:.2f} of the total power, {tf['power_law']:+.4f} ({tw['power_law'] * 1e4:+.2f}e-4). Guesses, not measurements."]
    a, b = chain("S6_Fo_b55_T24a2b2", "t"), chain("S6_Fo_b55_T24a2b2_p512", "t")
    if a and b:
        d = max(abs(x - y) for ca, cb in zip(a["cuts"], b["cuts"]) for x, y in zip(ca["dkPt"] + [ca["fitted_LW_G9"]], cb["dkPt"] + [cb["fitted_LW_G9"]]))
        out["precision"] = d
        L += ["", f"The same order-8 chain with the exact part at 512 bits in place of 256: every cut's readings change by at most {d:.1e}",
              "   (the jump at the highest powers is not in the exact matrices or the Cholesky factor; it is in the source vectors,",
              "   which are quadratures in doubles)."]
    # the third spectator 5/2 on the rungs against the pair's powers
    import json
    x_path, base_path = ex.B / "S6_Fo_dp35_T4_sp52.json", ex.B / "S6_Fo_dp35_T4.json"
    on_x, alone = chain("S6_Fo_sp52_b55_T10a2", "t"), chain("S6_Fo_b55_T14a2", "t")
    if x_path.exists() and on_x and alone:
        x, base = json.loads(x_path.read_text()), json.loads(base_path.read_text())
        xs = {"dkPt": float((ex.family_kpt(x, "Fo", 1e5) - ex.family_kpt(base, "Fo", 1e5))[0]),
              "fitted": float(drv.fitted_step(x, base, "LW", "G9", family="Fo")), "k_half": ex.k_half(x, base, "Fo")}
        pair = next(c for c in alone["cuts"] if c["value"] == 10)
        both = on_x["cuts"][-1]
        out["spectator"] = {"alone": xs, "pair": {"dkPt": pair["dkPt"][-1], "fitted": pair["fitted_LW_G9"]},
                            "pair_on_spectator": {"dkPt": both["dkPt"][-1], "fitted": both["fitted_LW_G9"]}}
        L += ["", "A third spectator exponent 5/2 on the 3F^o rungs (176 functions) against the pair's powers (cap 2, to power 10):",
              f"   the spectator alone: kPt at 1e5 {xs['dkPt']:+.3e}, fitted limit {xs['fitted']:+.4f}, k_half {xs['k_half']:.0f}",
              f"   the pair alone:      {pair['dkPt'][-1]:+.3e}, {pair['fitted_LW_G9']:+.4f}",
              f"   the pair on top of the spectator: {both['dkPt'][-1]:+.3e}, {both['fitted_LW_G9']:+.4f}",
              f"   so both together {xs['dkPt'] + both['dkPt'][-1]:+.3e}, {xs['fitted'] + both['fitted_LW_G9']:+.4f}: what the spectator adds to the pair is "
              f"{xs['dkPt'] + both['dkPt'][-1] - pair['dkPt'][-1]:+.1e} and {xs['fitted'] + both['fitted_LW_G9'] - pair['fitted_LW_G9']:+.4f}."]
    return L, out


def main():
    L = ["W3 run 20: the enlarged odd families together (el3_p_explore_run20.py). Estimates; pointwise quantities and",
         "differences of two rows only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a published number.", "",
         "Part 1. Change of one family's part of kPt between two partial rows. k_half: the k where half of the change at",
         "k = 1e5 is reached.", ""]
    steps = ex.bulk_steps(PAIRS)
    for s in steps:
        L.append(f"{s['family']}: {s['base']} -> {s['row']} ({s['N'][0]} -> {s['N'][1]} functions; "
                 + (f"bulk Omega {s['omega'][0]} -> {s['omega'][1]}" if s["omega"][0] != s["omega"][1] else f"bulk selection {s['bulk_spec']}") + ")")
        L.append("   k:            " + "".join("%11g" % k for k in ex.KS))
        L.append("   change of kPt:" + "".join("%11.2e" % v for v in s["dkPt"])
                 + ("" if s["k_half"] is None else f"    k_half = {s['k_half']:.3g}"))
        L.append(f"   lowest omega {s['lowest_omega'][0]:+.3e} -> {s['lowest_omega'][1]:+.3e}; low integral at K = 3000 {s['dE0_3000']:+.5f}; "
                 f"fitted limit {s['fitted_LW_G9']:+.5f} (LW on G9), {s['fitted_L_M']:+.5f} (L on M); check 3 {s['check3']:.1e}; "
                 f"negative omegas {s['negative_omegas']}; {s['seconds']:.0f} s")
    _, cu = drv.constants()
    L += ["", "Part 2. The offset on whole rows, state at Omega = 10: kPt - (large-k form with our constants) - rho w_H",
          f"(pointwise; no fit). Rule A3P's u for A_3 is {cu['A3']:.3e}.",
          "%-56s" % "row" + "".join("%11g" % k for k in ex.KOFF)]
    offs = offsets()
    for o in offs:
        L.append("%-56s" % o["label"] + "".join("%11.2e" % v for v in o["offset"]))
        L.append("    functions " + ", ".join(f"{f} {n}" for f, n in o["N"].items())
                 + f"; check 3 {o['checks']['check3']:.1e}; Thomas-Reiche-Kuhn {o['checks']['trk']:.6f}; "
                 f"closure of A_3 {o['closure_A3']:.5f} of the state's moment {o['moment_A3']:.5f}")
    L += ["", "Part 3. The nested selections of the 3F^o family on the pair (5/2, 5/2) (el3_p_chain_rows/; state at Omega = 6;",
          "changes against the family without added functions).", ""]
    L3, summary = chain_summary()
    L += L3 + vector_summary() + [""]
    text = "\n".join(L)
    print(text)
    (HERE / "el3_p_explore_run20.txt").write_text(text)
    return steps, offs, summary


VECTORS = HERE / "el3_p_explore_run20_vectors.json"


def vector_orders(path8, path10):
    """The source vectors of one superset at two quadrature orders (el3_p_chain.py superset, --order 8 and
    --order 10 with --matrices-from; those files are outside the repository), compared entry by entry: the
    largest and the median relative difference among the added functions of each total power, and among the
    base's functions. Writes el3_p_explore_run20_vectors.json. A check of the quadrature; no value.

        python helium/w3/el3_p_explore_run20.py vectors SUPERSET_ORDER_8.pkl SUPERSET_ORDER_10.pkl
    """
    import json
    import pickle
    import numpy as np
    a, b = (pickle.load(open(q, "rb")) for q in (path8, path10))
    assert a["basis"] == b["basis"] and a["n0"] == b["n0"]
    n0, basis = a["n0"], a["basis"]
    power = np.array([e[1] + e[2] + e[3] for e in basis])
    out = {"label": "relative differences of source vectors at two quadrature orders; a check, no value",
           "supersets": [pathlib.Path(q).name for q in (path8, path10)],
           "orders": [a["header"]["order"], b["header"]["order"]], "points": [a["header"]["points"], b["header"]["points"]],
           "norm_check": [a["header"]["norm_check"], b["header"]["norm_check"]],
           "family": a["family"], "pair": a["pair"], "rule": a.get("rule"), "base_N": n0, "superset_N": len(basis), "vectors": {}}
    for key in a["vectors"]:
        v, w = (np.asarray(x["vectors"][key], dtype=float) for x in (a, b))
        rel = np.abs(v - w) / np.maximum(np.abs(v), 1e-300)
        added = {}
        for t in sorted(set(power[n0:].tolist())):
            idx = [i for i in range(n0, len(basis)) if power[i] == t]
            added[str(t)] = {"functions": len(idx), "largest": float(rel[idx].max()), "median": float(np.median(rel[idx]))}
        out["vectors"][key] = {"base": {"functions": n0, "largest": float(rel[:n0].max()), "median": float(np.median(rel[:n0]))},
                               "added": added}
    VECTORS.write_text(json.dumps(out, indent=1) + "\n")
    return out


def vector_summary():
    """The stored comparison of vector_orders, as lines of the table (nothing if it was not made)."""
    import json
    if not VECTORS.exists():
        return []
    d = json.loads(VECTORS.read_text())
    keys = list(d["vectors"])
    L = ["", f"The source vectors of the superset to power 24 at quadrature orders {d['orders'][0]} and {d['orders'][1]}, entry by entry: the relative",
         "difference among the functions of one total power (rounding in doubles would be 1e-16):",
         "   total power  functions" + "".join(f"   vector {k}: largest    median" for k in keys)]
    first = d["vectors"][keys[0]]
    for t in first["added"]:
        L.append("   %11s %10d" % (t, first["added"][t]["functions"])
                 + "".join("   %19.1e %9.1e" % (d["vectors"][k]["added"][t]["largest"], d["vectors"][k]["added"][t]["median"]) for k in keys))
    L.append("   %11s %10d" % ("base", first["base"]["functions"])
             + "".join("   %19.1e %9.1e" % (d["vectors"][k]["base"]["largest"], d["vectors"][k]["base"]["median"]) for k in keys))
    L += ["   The vectors of the two orders differ by 1e-11 to 4e-9 of their size, more at higher powers: the error is the",
          "   quadrature rule's, seven orders of magnitude above rounding, and the higher order does not remove it."]
    return L


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "vectors":
        vector_orders(sys.argv[2], sys.argv[3])
    else:
        main()
