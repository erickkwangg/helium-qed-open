"""Where the basis gap of P_pwf's delta psi part for 2³P comes from: channel ladders with and without delta psi's own
steep exponents (W3c run 81; NOTES.md section 97). Blind to the lead (section 0). Estimates on finite bases; nothing is
compared with the lead's or a published value. No integral over k, no value of E_L1, no QED number.

Run 70 (section 84) found the delta psi part's basis limit lim k T_d above A1's direct value by 3.1e-3 on the r4
channel ladder at omega 4, 2.2e-4 on r2, 9.3e-5 on `half`, falling with omega and not with the ladder's top (r4x, r2x
the same as r4, r2). Run 81 (he_2p_lnk_refit.py) found that the rows sit on that limit across the grid: the rows of
r2 and `half` at omega 4 differ by 0.71, 1.36, 1.06 and 0.97 times their gap difference at k = 10, 100, 10^3 and 10^4,
so the gap is an offset of k T_d from k ~ 10 on, worth about gap x K in I1 over [0, K]. A guess at its cause: delta
psi's steep functions (he_2p_dpsi.LADDERS["r4"], kappa 8 x 4^n) have exponents that no channel ladder holds (10 x 2^n),
so P delta psi is not in the channels' span at the scales kappa ~ 8 to 32 where the rows meet it first (k ~ kappa^2/2).
This tries channel ladders that hold delta psi's exponents: "d4" (exactly they, 8 to 32 768) against r4 (10 to 2 560)
and r4x (10 to 40 960), and "r2d" (r2 plus 8, 32, 128, 512, 2 048) against r2. Also "r2xx", r2x (ratio 2 up to
40 960) carried on to 655 360, on run 80's dense k grid, for the Q part's rows below 10^4, which move by about 1 in I1
from r2 to r2x (their gap sits mostly beyond the grid).

Run 84 (section 100) adds ladders that hold only some of `half`'s half-steps, to see whether the delta psi gap's fall
from r2 to `half` (2.2e-4 to 9.3e-5) sits at the steep ladder's bottom, as P_ver's density step does (section 99):
"r2a" (r2 plus 15, 30, 60), "r2lo" (r2 plus 15 to 480) and "r2xa" (r2x plus 15, 30, 60, he_2p_ver_pe's r2xa); `bottom`
prints each one's gaps and its rows against r2 (or r2x) and `half` (he_2p_lnk_refit.offset_pair).

Run 85 (section 101): the word `approx` after WORKERS builds with he_2p_pk_approx.Channels (the 2³S vector refined by
approximate solves) and approximate solves in check (a), for r2xq, on which he_2p_pk.Channels' ball solve fails.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_gap.py LADDER [OMEGA [WORKERS [dense | gap] [approx]]]
      python helium/checks/w3c/he_2p_pwf_gap.py bottom
      python helium/checks/w3c/he_2p_pwf_gap.py second
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_dpsi as dp  # noqa: E402
import he_2p_pwf as pw  # noqa: E402

OUT = os.path.join(HERE, "he_2p_pwf_gap_rows.json")
KS = ("0", "1", "10", "100", "1000", "10000", "100000")
KS_DENSE = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000",
            "50000", "100000")      # he_2p_pwf_ps.KS_DENSE, as run 80's 'Q rows' in he_2p_xd_rows.json
KS_GAP = ("0", "10000")
EXTRA = {"d4": tuple(dp.LADDERS["r4"]),
         "r2d": tuple(sorted(set(pw.LADDERS["r2"]) | {"8", "32", "128", "512", "2048"}, key=lambda s: int(s))),
         "r2xx": tuple(pw.LADDERS["r2x"]) + ("81920", "163840", "327680", "655360"),
         # run 84 (section 100): r2 (and r2x) plus some of `half`'s half-steps only, as section 99's bands for P_ver:
         # r2a and r2xa take 15, 30 and 60 (he_2p_ver_pe's r2xa), r2lo 15 to 480 (all of `half` but 960 and 1920)
         "r2a": tuple(sorted(set(pw.LADDERS["r2"]) | {"15", "30", "60"}, key=int)),
         "r2lo": tuple(sorted(set(pw.LADDERS["r2"]) | {"15", "30", "60", "120", "240", "480"}, key=int)),
         "r2xa": tuple(sorted(set(pw.LADDERS["r2x"]) | {"15", "30", "60"}, key=int)),
         # and a second density step there, r2xa plus 12, 18, 25, 35, 50, 70 (he_2p_ver_pe's r2xq)
         "r2xq": tuple(sorted(set(pw.LADDERS["r2x"]) | {"12", "15", "18", "25", "30", "35", "50", "60", "70"}, key=int)),
         # run 85 (section 101): a top step on the dense bottom, r2xx plus 15, 30, 60 (he_2p_ver_pe's r2xxa)
         "r2xxa": tuple(sorted(set(pw.LADDERS["r2x"]) | {"15", "30", "60", "81920", "163840", "327680", "655360"},
                               key=int))}


def install():
    for name, lad in EXTRA.items():
        pw.LADDERS.setdefault(name, lad)


def store(key, r):
    """Add one record to OUT under a lock (run 84: several builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_pwf_gap_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def gaps(r):
    mp.mp.dps = 30
    return {k: mp.mpf(r["limit"][k]) - mp.mpf(r["A1 direct"][k]) for k in ("B", "A", "Q")}


def view(r, key, src):
    """One part of a stored record under the key `key` (src: its stored key, as run 78's 'B0'), for offset_pair."""
    return {"limit": {key: r["limit"][src]}, "A1 direct": {key: r["A1 direct"][src]},
            "rows": [{"k": e["k"], key: e[src]} for e in r["rows"]]}


def records():
    """The omega 4 records of P_pwf's parts that `bottom` reads: r2, r2x (run 80's dense rows in he_2p_xd_rows.json),
    `half` (run 70's nine nodes; run 78's dense delta psi rows, as 'half dense'), r2xx and run 84's ladders (OUT)."""
    import he_2p_lnk_refit as lr
    import he_2p_pwf_ps_fit as pf
    q = json.load(open(lr.ROWS))
    g = json.load(open(OUT))
    recs = {"r2": q["Q rows 4 r2"], "r2x": q["Q rows 4 r2x"],
            "half": json.load(open(os.path.join(HERE, "he_2p_pwf_rows", "half_w4.json"))), "r2xx": g["4 r2xx"]}
    for name in ("r2a", "r2lo", "r2xa", "r2xq", "r2xxa"):
        if f"4 {name}" in g:
            recs[name] = g[f"4 {name}"]
    return recs, pf.load("half_w4_dense")


def bottom(kmax=10000):
    """Run 84 (section 100): which share of the r2 -> `half` step of P_pwf's basis gaps (lim k T - A1 direct) and rows
    at omega 4 the ladders r2a and r2lo take (r2xa against r2x, whose delta psi gap is r2's to 5 %), part by part.
    For the delta psi part (form B) also the rows' share k(T_base - T_X)/k(T_r2 - T_half) at each dense node, the
    trapezoid integral of k(T_X - T_base) over [0, kmax], and section 97's onset ratio, the integral of k(T_X - T_half)
    over (gap difference x kmax). For the Q part, the integral of k(T_X - T_base) over [0, kmax] on the dense nodes."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    recs, halfd = records()
    gp = {name: gaps(r) for name, r in recs.items()}
    hb = view(halfd, "B", "B0")
    rb = view(recs["r2"], "B", "B")
    full = lr.offset_pair(rb, hb, "B", kmax)          # r2 - half: section 97's 1.254
    fullk = {k: y for k, y in full["points"]}
    qfull = lr.offset_pair(view(recs["r2"], "Q", "Q"), view(recs["half"], "Q", "Q"), "Q", kmax)   # half's 9 nodes only
    qfullk = {k: y for k, y in qfull["points"]}
    out = {"gaps": gp, "channels": {n: r["channels"] for n, r in recs.items()}, "r2 - half (B)": full,
           "Q r2 - half": qfull, "ladders": {}}
    for name, base in (("r2a", "r2"), ("r2lo", "r2"), ("r2xa", "r2x"), ("r2xq", "r2xa")):
        if name not in recs:
            continue
        x = recs[name]
        share = {key: (gp[base][key] - gp[name][key]) / (gp["r2"][key] - gp["half"][key]) for key in ("B", "A", "Q")}
        step = lr.offset_pair(view(x, "B", "B"), view(recs[base], "B", "B"), "B", kmax)
        node_share = [(k, -y / fullk[k]) for k, y in step["points"] if k > 0 and k in fullk]
        onset = lr.offset_pair(view(x, "B", "B"), hb, "B", kmax)
        qstep = lr.offset_pair(view(x, "Q", "Q"), view(recs[base], "Q", "Q"), "Q", kmax)
        q_share = [(k, -y / qfullk[k]) for k, y in qstep["points"] if k > 0 and k in qfullk]
        out["ladders"][name] = {"base": base, "gap share": share, "B step": step, "B node share": node_share,
                                "B onset": onset, "B onset ratio": onset["integral"] / (onset["gap difference"] * kmax),
                                "Q step": qstep, "Q node share": q_share}
    out["top steps"] = {}
    for a, b_ in (("r2x", "r2"), ("r2xa", "r2a"), ("r2xx", "r2x"), ("r2xxa", "r2xa")):    # top steps (2 560 -> 40 960, or on)
        if a in recs and b_ in recs:
            out["top steps"][f"{a} - {b_}"] = {key: lr.offset_pair(view(recs[a], key, key), view(recs[b_], key, key),
                                                                   key, kmax) for key in ("B", "Q")}
    return out


def print_bottom():
    print("W3c run 84: P_pwf's basis gaps lim k T - A1 direct of 2³P at omega 4 on r2 plus some of `half`'s half-steps "
          "(r2a: 15, 30, 60; r2lo: 15 to 480; r2xa: r2x plus 15, 30, 60), against r2, `half`, r2x and r2xx, and the "
          "rows' differences (NOTES.md section 100). Estimates on finite bases.", flush=True)
    b = bottom()
    for name, gp in b["gaps"].items():
        print(f"  gap on {name:5} {b['channels'][name]}: " + ", ".join(f"{k} {mp.nstr(v, 6)}" for k, v in gp.items()))
    f = b["r2 - half (B)"]
    print(f"  delta psi (B) r2 - half: gap difference {mp.nstr(f['gap difference'], 5)}, int_0^1e4 k dT dk "
          f"{mp.nstr(f['integral'], 5)}")
    print("  Q r2 - half at half's nodes: k dT at k = " + ", ".join(
        f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in b["Q r2 - half"]["points"] if k > 0), flush=True)
    for name, v in b["ladders"].items():
        sh = v["gap share"]
        print(f"  {name} against {v['base']}: share of the gap step r2 -> half: " + ", ".join(
            f"{k} {mp.nstr(x, 4)}" for k, x in sh.items()))
        if len(v["B step"]["points"]) < len(KS_DENSE):       # a `gap` build (KS_GAP): no integral over k
            print(f"    rows at k = 1e4 only: delta psi (B) k (T_{name} - T_{v['base']}) "
                  f"{mp.nstr(dict(v['B step']['points'])[10000], 4)} (gap difference "
                  f"{mp.nstr(v['B step']['gap difference'], 4)}), Q {mp.nstr(dict(v['Q step']['points'])[10000], 4)} "
                  f"(gap difference {mp.nstr(v['Q step']['gap difference'], 4)})", flush=True)
            continue
        print(f"    delta psi (B): int_0^1e4 k (T_{name} - T_{v['base']}) dk {mp.nstr(v['B step']['integral'], 5)} "
              f"(r2 -> half: {mp.nstr(-f['integral'], 5)}); share of r2 - half at k = "
              + ", ".join(f"{mp.nstr(k, 6)}: {mp.nstr(x, 4)}" for k, x in v["B node share"]))
        print(f"    delta psi (B) against half: gap difference {mp.nstr(v['B onset']['gap difference'], 5)}, int_0^1e4 "
              f"{mp.nstr(v['B onset']['integral'], 5)}, onset ratio {mp.nstr(v['B onset ratio'], 4)}")
        print(f"    Q: int_0^1e4 k (T_{name} - T_{v['base']}) dk {mp.nstr(v['Q step']['integral'], 5)} (gap difference "
              f"{mp.nstr(v['Q step']['gap difference'], 5)}); k dT at k = " + ", ".join(
                  f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)}" for k, y in v["Q step"]["points"] if k in (100, 1000, 10000, 100000)),
              flush=True)
        print(f"    Q: share of r2 - half (half's nodes) at k = " + ", ".join(
            f"{mp.nstr(k, 6)}: {mp.nstr(x, 4)}" for k, x in v["Q node share"]), flush=True)
    for name, v in b["top steps"].items():
        print(f"  top step {name}: " + "; ".join(
            f"{key} gap difference {mp.nstr(w['gap difference'], 5)}, int_0^1e4 k dT dk {mp.nstr(w['integral'], 5)}"
            for key, w in v.items()), flush=True)


def second(kmax=10000):
    """Run 85 (section 101): a second density step at the ladder's bottom for P_pwf at omega 4, as he_2p_ver_pe.second
    for P_ver: the first step r2x -> r2xa (run 84) and the second r2xa -> r2xq (r2xa plus 12, 18, 25, 35, 50, 70),
    part by part (delta psi form B, Q): each step's gap difference (lim k T - A1 direct), k dT at each common dense node
    and the ratio second/first there (k >= 10), and both trapezoid integrals over [0, kmax]."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    recs, _ = records()
    out = {"gaps": {n: gaps(recs[n]) for n in ("r2x", "r2xa", "r2xq")},
           "channels": {n: recs[n]["channels"] for n in ("r2x", "r2xa", "r2xq")}}
    for key in ("B", "Q"):
        s1 = lr.offset_pair(view(recs["r2xa"], key, key), view(recs["r2x"], key, key), key, kmax)
        s2 = lr.offset_pair(view(recs["r2xq"], key, key), view(recs["r2xa"], key, key), key, kmax)
        d1 = {k: y for k, y in s1["points"]}
        tab = [(k, d1[k], y, y / d1[k] if d1[k] else None) for k, y in s2["points"] if k in d1 and k >= 10]
        out[key] = {"first": s1, "second": s2, "nodes": tab}
    return out


def print_second():
    b = second()
    print("W3c run 85: a second density step at the bottom of P_pwf's channel ladder for 2³P at omega 4, r2x -> r2xa "
          "(run 84) and r2xa -> r2xq (plus 12, 18, 25, 35, 50, 70; built with he_2p_pk_approx.Channels), by part "
          "(NOTES.md section 101). Estimates on finite bases.", flush=True)
    for name, gp in b["gaps"].items():
        print(f"  gap on {name:5} {b['channels'][name]}: " + ", ".join(f"{k} {mp.nstr(v, 6)}" for k, v in gp.items()))
    for key, label in (("B", "delta psi (B)"), ("Q", "Q")):
        v = b[key]
        print(f"  {label}: gap difference r2x -> r2xa {mp.nstr(v['first']['gap difference'], 5)}, r2xa -> r2xq "
              f"{mp.nstr(v['second']['gap difference'], 5)}; int_0^1e4 k dT dk: first {mp.nstr(v['first']['integral'], 5)}, "
              f"second {mp.nstr(v['second']['integral'], 5)}, ratio "
              f"{mp.nstr(v['second']['integral'] / v['first']['integral'], 4)}")
        for k, a, s, q in v["nodes"]:
            print(f"    k {mp.nstr(k, 6):>7}: r2xa - r2x {mp.nstr(a, 4):>11}, r2xq - r2xa {mp.nstr(s, 4):>11}, ratio "
                  f"{mp.nstr(q, 4) if q is not None else '-'}")


def main(argv):
    if argv and argv[0] == "bottom":
        print_bottom()
        return
    if argv and argv[0] == "second":
        print_second()
        return
    lad = argv[0]
    om = int(argv[1]) if len(argv) > 1 else 4
    wk = int(argv[2]) if len(argv) > 2 else 2
    words = argv[3:]
    ks = KS_DENSE if "dense" in words else KS
    if "gap" in words:      # run 84: the gaps, with two rows only (no check (a))
        ks = KS_GAP
    approx = "approx" in words      # run 85: he_2p_pk_approx.Channels and approximate check (a) solves
    install()
    print(f"W3c run 81: P_pwf's parts of 2³P on channel ladder {lad} = {pw.LADDERS[lad]} at omega {om}, delta psi on run "
          "69's set (he_2p_dpsi.LADDERS['r4'] steep functions); the basis gap lim k T - A1 direct (NOTES.md section 97). "
          "Estimates.", flush=True)
    r = pw.rows(om, lad, wk, ks=ks, approx=approx)
    store(f"{om} {lad}", r)
    print(f"gap lim k T - A1 direct on {lad}, omega {om}: " + ", ".join(f"{k} {mp.nstr(v, 5)}" for k, v in gaps(r).items()),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
