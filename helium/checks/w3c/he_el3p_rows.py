"""W3c run 68: the rows of rule HE2P-E3 (NOTES.md section 81; he_el3p.py), stored per set and channel group.
Pointwise rows only: k R_N(k)/10 of P_L3 for the shared 2³P state and its smooth part at the 36 nodes of the rule's
grid (he_el3p.grid: P0 = [0, 1], P1 = [1, 1e2], P2 = [1e2, 1e4], 12 nodes each), the k = 0 value, the two poles and the
guards. No integral over k is formed here; the rule's value is formed later from the stored rows only (he_el3p.py).

The rows are he_2p_sub_rows' fast route (run 61, NOTES.md section 74), unchanged: SubRows(OMEGA, LADDER, 384, CHANNELS,
fast_build=True, fprec=384), then at each node SubRows.fast(L, k) (deflated in 3Po and 3S) for every channel of the group:
    Q_L(k) = A_L/(k_L - k) + Q_L,smooth(k),   k R_N/10 = -k sum_L Q_L,   k S/10 = -k sum_L Q_L,smooth.
Stored at each node: k (45 digits), kR and kS (midpoints, 45 digits) and est (the largest first-order indicator of the
fast route). Per file: the bases, A3_N's part, the poles A_L and k_L (3Po in the odd group, 3S in the even group), the
k = 0 value Q_N(0) (the plateau -R_N(0)/10), and the timings. Guards, at nodes named by panel, index and k
(he_el3p.flagged):
    (a) at node 6 of each panel (k ~ 0.126, 7.495, 749.5): k sum_L (deflated - plain), both by the fast route;
    (e) at node 0 of P2 (k ~ 9 584.3): k R_N/10 by certified (ball) solves (SubRows.plain, and SubRows.pole + smooth in
        3Po and 3S) minus the fast row, and the certified row's radius.

Sets (he_el3p.SETS): r2_w5, r2_w6, r2_w7 (ladder R2 at omega 5, 6, 7), half_w6 (HALF at omega 6), ext_w5 (R2 + 81 920
+ 163 840 at omega 5); and t_w2 (omega 2, rungs 5 and 40), a smoke test of this script only, never a basis of the rule
(its rows are never integrated).

Output: he_el3p_rows/<SET>_<GROUP>[_<PANELS>].json; `merge SET` sums the two groups (and joins panel files) into
he_el3p_rows/<SET>.json, which he_el3p.load reads.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_el3p_rows.py SET GROUP [WORKERS [PANELS]]
      (GROUP odd or even; PANELS a comma list of P0, P1, P2, default all; k = 0 goes with P0)
      python helium/checks/w3c/he_el3p_rows.py merge SET
"""
import json
import multiprocessing as mpc
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402

import he_2p_a3_fit as af  # noqa: E402
import he_el3p  # noqa: E402

LADDERS = {"R2": af.R2, "HALF": af.HALF, "EXT": af.R2 + ("81920", "163840"), "t": ("5", "40")}
SETS = {"r2_w5": (5, "R2"), "r2_w6": (6, "R2"), "r2_w7": (7, "R2"), "half_w6": (6, "HALF"), "ext_w5": (5, "EXT"),
        "t_w2": (2, "t")}
OUT = he_el3p.ROWS
PREC = 384

_W = {}


def build(name, group):
    import he_2p_sub_rows as R
    omega, ladder = SETS[name]
    chans = R.ODD if group == "odd" else R.EVEN
    t0 = time.time()
    sr = R.SubRows(omega, LADDERS[ladder], PREC, chans, None, fast_build=True, fprec=PREC)
    _W.update(sr=sr, R=R, seconds=time.time() - t0)
    return sr


def _s(x, n=45):
    return x.mid().str(n, radius=False)


def _row(job):
    panel, i, ks, flags = job
    sr, R = _W["sr"], _W["R"]
    t = time.time()
    with sr._ctx():
        k = flint.arb(ks)
        tot, sm, est = flint.arb(0), flint.arb(0), flint.arb(0)
        for L in sr.data:
            q, e = sr.fast(L, k)
            tot += q
            sm += q - (sr.pole(L, k) if L in R.POLE_SHIFT else 0)
            est = e if e.mid() > est.mid() else est
        out = {"panel": panel, "i": i, "k": ks, "kR": _s(-k * tot), "kS": _s(-k * sm), "est": est.str(3, radius=False)}
        if "a" in flags:
            plain = sum((sr.fast(L, k, deflated=False)[0] for L in sr.data), flint.arb(0))
            out["(a)"] = (-k * (tot - plain)).mid().str(5, radius=False)
        if "e" in flags:
            cert = flint.arb(0)
            for L in sr.data:
                cert += (sr.pole(L, k) + sr.smooth(L, k)) if L in R.POLE_SHIFT else sr.plain(L, k)
            out["(e)"] = (-k * (cert - tot)).mid().str(5, radius=False)
            out["(e) radius"] = (k * cert).rad().str(5, radius=False)
    out["seconds"] = round(time.time() - t, 1)
    return out


def jobs(panels=("P0", "P1", "P2")):
    a, e = he_el3p.flagged()
    fa, fe = {(p, i) for p, i, _ in a}, {(p, i) for p, i, _ in e}
    out = []
    for panel, i, ks, _ in he_el3p.grid():
        if panel in panels:
            out.append((panel, i, ks, ("a" if (panel, i) in fa else "") + ("e" if (panel, i) in fe else "")))
    return out


def main(name, group, workers=1, panels=("P0", "P1", "P2")):
    t0 = time.time()
    sr = build(name, group)
    R = _W["R"]
    omega, ladder = SETS[name]
    info = {"rule": "HE2P-E3 (NOTES.md section 81)", "made_by": f"he_el3p_rows.py {name} {group} (W3c)", "set": name,
            "group": group, "omega": omega, "ladder": ladder, "steep": list(LADDERS[ladder]), "prec": PREC,
            "route": "fast (SubRows fast_build, SubRows.fast; fprec 384)", "panels": list(panels),
            "bases": {L: d["n"] for L, d in sr.data.items()}, "E": _s(sr.E, 60), "N": _s(sr.N, 60)}
    with sr._ctx():
        info["A3_N part"] = _s(sum((d["A3"] for d in sr.data.values()), flint.arb(0)))
        info["poles"] = {L: {"A": _s(sr.data[L]["A"]), "k": _s(sr.data[L]["kpole"])} for L in sr.data if L in R.POLE_SHIFT}
        if "P0" in panels:
            q0 = sum((sr.fast(L, flint.arb(0))[0] for L in sr.data), flint.arb(0))
            info["Q_N(0) part"] = _s(q0)
    js = jobs(panels)
    if workers > 1:
        with mpc.get_context("fork").Pool(workers) as pool:
            rows = pool.map(_row, js, chunksize=1)
    else:
        rows = [_row(j) for j in js]
    info["rows"] = rows
    info["seconds"] = {"build": round(_W["seconds"], 1), "total": round(time.time() - t0, 1)}
    os.makedirs(OUT, exist_ok=True)
    fname = f"{name}_{group}" + ("" if tuple(panels) == ("P0", "P1", "P2") else "_" + "".join(panels))
    with open(os.path.join(OUT, f"{fname}.json"), "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1)
    print(f"{fname}: bases {info['bases']}, {len(rows)} rows, largest est "
          f"{max((float(r['est']) for r in rows), default=0):.1e}, {info['seconds']}", flush=True)
    return info


def merge(name):
    """Sum the odd and even groups (joining panel files) into he_el3p_rows/<name>.json."""
    mp.mp.dps = 50
    parts = {"odd": [], "even": []}
    for f in sorted(os.listdir(OUT)):
        for g in parts:
            if f == f"{name}_{g}.json" or (f.startswith(f"{name}_{g}_") and f.endswith(".json")):
                parts[g].append(json.load(open(os.path.join(OUT, f), encoding="utf-8")))
    G = he_el3p.grid()
    byk = {}
    for g, ds in parts.items():
        assert ds, f"no {g} rows for {name}"
        seen = [r["k"] for d in ds for r in d["rows"]]
        assert sorted(seen) == sorted(ks for _, _, ks, _ in G), f"{g}: rows do not cover the grid once"
        for d in ds:
            for r in d["rows"]:
                byk.setdefault(r["k"], []).append(r)
    rows = []
    for panel, i, ks, _ in G:
        a, b = byk[ks]
        r = {"panel": panel, "i": i, "k": ks, "kR": mp.nstr(mp.mpf(a["kR"]) + mp.mpf(b["kR"]), 45),
             "kS": mp.nstr(mp.mpf(a["kS"]) + mp.mpf(b["kS"]), 45), "est": max(a["est"], b["est"], key=float)}
        for key in ("(a)", "(e)"):
            if key in a:
                r[key] = mp.nstr(abs(mp.mpf(a[key])) + abs(mp.mpf(b[key])), 5)
        rows.append(r)
    d0 = {g: next(d for d in ds if "Q_N(0) part" in d) for g, ds in parts.items()}
    out = {"rule": "HE2P-E3 (NOTES.md section 81)", "set": name, "omega": d0["odd"]["omega"],
           "ladder": d0["odd"]["ladder"], "bases": {**d0["odd"]["bases"], **d0["even"]["bases"]},
           "poles": {**d0["odd"]["poles"], **d0["even"]["poles"]},
           "A3_N": mp.nstr(mp.mpf(d0["odd"]["A3_N part"]) + mp.mpf(d0["even"]["A3_N part"]), 40),
           "Q_N(0)": mp.nstr(mp.mpf(d0["odd"]["Q_N(0) part"]) + mp.mpf(d0["even"]["Q_N(0) part"]), 40),
           "parts": [d["made_by"] + " " + ",".join(d["panels"]) for ds in parts.values() for d in ds], "rows": rows}
    with open(os.path.join(OUT, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "merge":
        merge(a[1])
    else:
        main(a[0], a[1], int(a[2]) if len(a) > 2 else 1, tuple(a[3].split(",")) if len(a) > 3 else ("P0", "P1", "P2"))
