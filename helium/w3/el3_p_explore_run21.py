#!/usr/bin/env python3
"""W3 run 21 (helium 2^3P, E_L3): what limits the cuts at high powers of r12, measured with the guard of
el3_p_chain.py (NOTES.md section 29). Every number is an **estimate**: differences of partial rows at the state
Omega = 6, and differences between two source vectors of the same functions. This script forms no E0(K), fits
no row, gives no value or estimate of E_L3, and compares nothing with a published number.

    python helium/w3/el3_p_explore_run21.py                      # writes helium/w3/el3_p_explore_run21.txt
    python helium/w3/el3_p_explore_run21.py vectors NAME=SUPERSET.pkl NAME=SUPERSET.pkl ...
                                                                 # writes el3_p_explore_run21_vectors.json

The superset is run 20's: 3F^o with the pair (5/2, 5/2) to total power 24, the powers of both electrons at most
2 (982 functions). Its source vector was computed five times (the files are outside the repository):
    o8      quadrature order 8, summed in 12 slices on three workers (run 20's build, made again: the same bits)
    o8b     order 8, summed in one pass in chunks of 7000 points (the same points; another order of summation)
    o10     order 10 in one pass in chunks of 10000
    o10b    order 10 in 12 slices on three workers (as run 20's order-10 build)
The chains (el3_p_chain_rows/S6_Fo_b55_T24a2b2_guard*.json) hold for every cut the change of each reading
with a second vector in place of the first (`gap`), and the same under model errors of the vector (`noise`).
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_p_chain as chn  # noqa: E402

CHAINS = HERE / "el3_p_chain_rows"
OUT = HERE / "el3_p_explore_run21.txt"
VECTORS = HERE / "el3_p_explore_run21_vectors.json"

# (key, file, what the gap is, what the noise is)
FILES = [
    ("order", "S6_Fo_b55_T24a2b2_guard", "order 10 (one pass) in place of order 8", "independent errors of 1e-10 of each entry"),
    ("order_sizes", "S6_Fo_b55_T24a2b2_guard_sizes", "the same", "independent errors of the size of each entry's difference between the orders"),
    ("sum8", "S6_Fo_b55_T24a2b2_guard_sum8", "order 8 summed in another order", "independent errors of the size of each entry's difference between the two summations"),
    ("sum10", "S6_Fo_b55_T24a2b2_guard_sum10", "order 10 summed in another order", "the same, at order 10"),
    ("order_b", "S6_Fo_b55_T24a2b2_guard_o10b", "order 10 (12 slices) in place of order 8", "independent errors of 5e-16 of each entry (the guard's default)"),
]


def chain(name, text):
    path = CHAINS / f"{name}.json"
    if not path.exists():
        return None
    return next((c for c in json.loads(path.read_text())["chains"] if c["chain"] == text), None)


def summary(text="t"):
    """{key: {"powers", "fitted", "step", "gap", "noise", "bias", "read_to", "read_to_noise", "read_to_gap"}} for
    the chain `text` of each stored guard file (those that exist)."""
    out = {}
    for key, name, _, _ in FILES:
        c = chain(name, text)
        if c is None:
            continue
        cuts = c["cuts"]
        fitted = [x["fitted_LW_G9"] for x in cuts]
        out[key] = {"powers": [x["value"] for x in cuts], "fitted": fitted,
                    "step": [b - a for a, b in zip([0.0] + fitted, fitted)],
                    "gap": [x["gap"]["fitted_LW_G9"] for x in cuts],
                    "gap_kPt": [x["gap"]["kPt"][-1] for x in cuts],
                    "noise": [x["noise"]["rms"]["fitted_LW_G9"] for x in cuts],
                    "bias": [x["noise"]["bias"]["fitted_LW_G9"] for x in cuts],
                    "read_to": chn.mark_read(cuts, mark=False),
                    "read_to_noise": chn.mark_read(cuts, use=("noise",), mark=False),
                    "read_to_gap": chn.mark_read(cuts, use=("gap",), mark=False),
                    "eps": c["noise"]["eps"], "draws": c["noise"]["draws"]}
    return out


def run20_gap(text="t"):
    """Order 10 minus order 8 from run 20's two stored chains (built separately), for comparison."""
    a, b = chain("S6_Fo_b55_T24a2b2", text), chain("S6_Fo_b55_T24a2b2_o10", text)
    return [y["fitted_LW_G9"] - x["fitted_LW_G9"] for x, y in zip(a["cuts"], b["cuts"])]


def vector_differences(named):
    """named: {name: superset pickle}. For each pair the relative difference of the source vectors of S entry
    by entry: the largest and the median among the base's functions and among the added functions of each total
    power. A check of the quadrature and of its summation; no value."""
    import pickle
    sets = {k: pickle.load(open(v, "rb")) for k, v in named.items()}
    first = next(iter(sets.values()))
    n0, basis = first["n0"], first["basis"]
    assert all(s["basis"] == basis and s["n0"] == n0 for s in sets.values())
    power = np.array([e[1] + e[2] + e[3] for e in basis])
    out = {"label": "relative differences of source vectors of the same functions; a check, no value",
           "family": first["family"], "pair": first["pair"], "rule": first.get("rule"), "base_N": n0,
           "superset_N": len(basis), "supersets": {k: {"order": s["header"]["order"], "points": s["header"]["points"],
                                                       "norm_check": s["header"]["norm_check"]} for k, s in sets.items()},
           "pairs": {}}
    names = list(sets)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            v, w = (np.asarray(sets[x]["vectors"]["S"], float) * sets[x]["unit"] for x in (a, b))
            rel = np.abs(v - w) / np.maximum(np.abs(v), 1e-300)
            added = {}
            for t in sorted(set(power[n0:].tolist())):
                idx = [j for j in range(n0, len(basis)) if power[j] == t]
                added[str(t)] = {"functions": len(idx), "largest": float(rel[idx].max()), "median": float(np.median(rel[idx]))}
            out["pairs"][f"{a}:{b}"] = {"base": {"largest": float(rel[:n0].max()), "median": float(np.median(rel[:n0]))},
                                        "added": added, "same_bits": bool(np.array_equal(v, w))}
    VECTORS.write_text(json.dumps(out, indent=1) + "\n")
    return out


def main():
    L = ["W3 run 21 (2^3P, E_L3): the guard for nearly dependent families, on run 20's chain of 3F^o's second pair to",
         "total power 24 (982 functions; state at Omega = 6). Estimates; differences of partial rows and of source",
         "vectors only: no E0(K), no fit of a row, no value of E_L3, nothing compared with a published number.",
         "All columns are changes of the fitted limit with the linear term (LW on G9) of the cut against the base.", ""]
    for text in ("t", "t:a<=1,b<=1"):
        s = summary(text)
        if not s:
            continue
        first = next(iter(s.values()))
        L.append(f"chain {text}")
        for key, name, gap, noise in FILES:
            if key in s:
                L.append(f"  {key:12s} {name}: gap = {gap}; noise = {noise} ({s[key]['draws']} draws)")
        L.append("  read to (noise and gap at most 5 % of the step; by the gap alone; by the noise alone): "
                 + "; ".join(f"{k} {v['read_to']}, {v['read_to_gap']}, {v['read_to_noise']}" for k, v in s.items()))
        r20 = run20_gap(text)
        L.append("  %5s %10s %9s %10s" % ("power", "fitted", "step", "run 20 gap")
                 + "".join("  | %-31s" % f"{k}: gap, noise, bias" for k in s))
        for i, p in enumerate(first["powers"]):
            L.append("  %5d %+10.6f %9.2e %+10.1e" % (p, first["fitted"][i], first["step"][i], r20[i])
                     + "".join("  | %+9.1e %9.1e %+9.1e  " % (v["gap"][i], v["noise"][i], v["bias"][i]) for v in s.values()))
        L.append("")
    if VECTORS.exists():
        d = json.loads(VECTORS.read_text())
        L.append("The source vectors of S entry by entry: the median (largest) relative difference between two of them,")
        L.append("among the added functions of one total power and among the base's 604 functions:")
        pairs = list(d["pairs"])
        L.append("  %5s" % "power" + "".join("  %-22s" % p for p in pairs))
        for t in list(d["pairs"][pairs[0]]["added"]) + ["base"]:
            row = [d["pairs"][p]["base"] if t == "base" else d["pairs"][p]["added"][t] for p in pairs]
            L.append("  %5s" % t + "".join("  %8.1e (%8.1e)   " % (r["median"], r["largest"]) for r in row))
        L.append("")
    text = "\n".join(L)
    print(text)
    OUT.write_text(text + "\n")
    return text


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "vectors":
        print(json.dumps(vector_differences(dict(a.split("=", 1) for a in sys.argv[2:]))["pairs"], indent=1)[:3000])
    else:
        main()
