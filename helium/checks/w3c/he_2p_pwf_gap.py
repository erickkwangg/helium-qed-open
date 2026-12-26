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

Run 87 (section 103): ladders "r2xq5" (r2xq plus 5) and "r2xql" (r2xq plus 5/4, 5/2 and 5), steps below the ladders'
bottom 10 (run 86's one-electron proposal, section 102); `low` reads them beside run 85's second bottom step. The word
`extraN` builds the channels with N more powers on Phi's own exponent sets (he_2p_pwf.rows' extra), at the same Phi.

Run 89 (section 105): `overlap` asks whether a bottom density step (r2x -> r2xa, or r2xa -> r2xq) and the extra step
(extraN) fix the same error of P_pwf, part by part, as he_2p_ver_pe's `overlap` does for P_ver (run 88); `series` reads
the steps extra(N-1) -> extraN on one ladder and their ratios.

Run 90 (section 106): `overlap` also gives the density step at extraN per node and each step's integral over its k dT
at k = 1e4; `tail` predicts gaps-only extra steps from the last dense step's factor and puts two tail models (geometric,
power law) after the last step; `extrastep` prints run 87's extra_gaps for any ladders; `lowextra` reads the step below
10 (r2xq -> r2xql) at extra 0 and at extraN.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_gap.py LADDER [OMEGA [WORKERS [dense | gap] [approx] [extraN]]]
      python helium/checks/w3c/he_2p_pwf_gap.py bottom
      python helium/checks/w3c/he_2p_pwf_gap.py second
      python helium/checks/w3c/he_2p_pwf_gap.py low
      python helium/checks/w3c/he_2p_pwf_gap.py overlap [SPARSE [DENSE [N]]]          (default r2x r2xa 1)
      python helium/checks/w3c/he_2p_pwf_gap.py series [LADDER [TOP]]                  (default r2xa 3)
      python helium/checks/w3c/he_2p_pwf_gap.py tail [LADDER [TOP]]                    (default r2xa 4)
      python helium/checks/w3c/he_2p_pwf_gap.py extrastep [N [LADDER ...]]             (default 1 r2xa)
      python helium/checks/w3c/he_2p_pwf_gap.py lowextra [N]                           (default 1)
"""
import json
import os
import sys
from fractions import Fraction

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
# run 87 (section 103): steep pairs below the ladders' bottom 10, run 86's one-electron proposal (section 102): r2xq
# plus 5 ("r2xq5"), and r2xq plus 5/4, 5/2 and 5 ("r2xql"; hyd_pl1_ladder's 1.25, 2.5, 5 as exact rationals, the form
# the basis code parses)
EXTRA["r2xq5"] = tuple(sorted(set(EXTRA["r2xq"]) | {"5"}, key=Fraction))
EXTRA["r2xql"] = tuple(sorted(set(EXTRA["r2xq"]) | {"5/4", "5/2", "5"}, key=Fraction))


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


LOW = ("r2xa", "r2xq", "r2xq5", "r2xql")
LOW_STEPS = (("r2xa", "r2xq"), ("r2xq", "r2xq5"), ("r2xq", "r2xql"), ("r2xq5", "r2xql"))


def low(kmax=10000, kmin_band=10):
    """Run 87 (section 103): steps below the ladders' bottom 10 for P_pwf at omega 4, r2xq -> r2xq5 (plus 5) and
    r2xq -> r2xql (plus 5/4, 5/2 and 5), beside run 85's second bottom step r2xa -> r2xq, part by part (delta psi in
    forms B and A, Q). Per ladder: the gaps (lim k T - A1 direct) and check (a). Per step: the gap difference, k dT at
    each common dense node, its ratio to the gap difference there for k >= kmin_band (section 97's offset pattern: 1 if
    the rows move by their limit's move), and the trapezoid integrals of k dT over [0, kmax] and [kmin_band, kmax], the
    first also over (gap difference x kmax) and over the delta psi guard gap(r2xq) x kmax of section 101."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    recs = {n: allr[f"4 {n}"] for n in LOW if f"4 {n}" in allr}
    out = {"gaps": {n: gaps(r) for n, r in recs.items()}, "channels": {n: r["channels"] for n, r in recs.items()},
           "check (a)": {n: [e["(a)"] for e in r["rows"] if "(a)" in e] for n, r in recs.items()}, "steps": {}}
    guard = out["gaps"]["r2xq"]["B"] * kmax if "r2xq" in recs else None
    out["guard B r2xq"] = guard
    for a, b in LOW_STEPS:
        if a not in recs or b not in recs:
            continue
        st = {}
        for key in ("B", "A", "Q"):
            p = lr.offset_pair(view(recs[b], key, key), view(recs[a], key, key), key, kmax)
            band = lr.trapezoid([(k, y) for k, y in p["points"] if kmin_band <= k <= kmax])
            g = p["gap difference"]
            st[key] = {"gap difference": g, "points": p["points"], "integral": p["integral"], "band integral": band,
                       "node ratio": [(k, y / g if g else None) for k, y in p["points"] if k >= kmin_band],
                       "integral / (gap difference x kmax)": p["integral"] / (g * kmax) if g else None,
                       "integral / guard": p["integral"] / guard if guard else None}
        out["steps"][f"{a} -> {b}"] = st
    return out


def extra_gaps(names=("r2xa",), extra=1):
    """Run 87 (section 103): the gaps (lim k T - A1 direct) on a ladder with `extra` more powers on Phi's own exponent
    sets in every channel ("4 LADDER extraN"), against the same ladder without them, at the same Phi and delta psi; and
    the rows' change k dT at the nodes both have."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    out = {}
    for name in names:
        key = f"4 {name} extra{extra}"
        if key not in allr or f"4 {name}" not in allr:
            continue
        x, b = allr[key], allr[f"4 {name}"]
        assert x["A1 direct"] == b["A1 direct"] and x["E2"] == b["E2"], "another Phi or delta psi"
        gx, gb = gaps(x), gaps(b)
        pairs = {k: lr.offset_pair(view(x, k, k), view(b, k, k), k) for k in ("B", "A", "Q")}
        out[name] = {"channels": (b["channels"], x["channels"]), "gaps": (gb, gx),
                     "ratio": {k: gx[k] / gb[k] for k in gx}, "rows": {k: p["points"] for k, p in pairs.items()}}
        if tuple(e["k"] for e in x["rows"]) == KS_DENSE:       # a dense build: the step's Delta I1 over [0, 1e4]
            out[name]["integral"] = {k: p["integral"] for k, p in pairs.items()}
    return out


def print_low():
    by = {ex: extra_gaps(extra=ex) for ex in (1, 2)}
    for ex, recs in by.items():
        for name, v in recs.items():
            _print_extra(name, v, ex)
    for name in by[2]:
        if name in by[1]:
            g1, g2 = by[1][name]["gaps"][1], by[2][name]["gaps"][1]
            print(f"  {name}: gap ratio extra2/extra1 " + ", ".join(f"{k} {mp.nstr(g2[k] / g1[k], 4)}" for k in g1),
                  flush=True)
    _print_low_steps()


def _print_extra(name, v, ex):
    print(f"W3c run 87: {name} with {ex} more power(s) on Phi's own exponent sets in every channel (extra{ex}; "
          f"channels {v['channels'][0]} -> {v['channels'][1]}), same Phi and delta psi:", flush=True)
    for k in ("B", "A", "Q"):
        print(f"  gap {k}: {mp.nstr(v['gaps'][0][k], 6)} -> {mp.nstr(v['gaps'][1][k], 6)} (ratio "
              f"{mp.nstr(v['ratio'][k], 4)})" + (f"; int_0^1e4 k dT dk {mp.nstr(v['integral'][k], 5)}"
                                                if "integral" in v else "") + "; k dT at k = " + ", ".join(
                  f"{mp.nstr(kk, 6)}: {mp.nstr(y, 4)}" for kk, y in v["rows"][k]), flush=True)


def _print_low_steps():
    b = low()
    print("W3c run 87: steps below the ladders' bottom 10 for P_pwf of 2³P at omega 4: r2xq -> r2xq5 (plus 5) and "
          "r2xq -> r2xql (plus 5/4, 5/2, 5), beside the second bottom step r2xa -> r2xq (run 85), by part; built with "
          "he_2p_pk_approx.Channels (NOTES.md section 103). Estimates on finite bases.", flush=True)
    for name, gp in b["gaps"].items():
        print(f"  gap on {name:6} {b['channels'][name]}: " + ", ".join(f"{k} {mp.nstr(v, 6)}" for k, v in gp.items())
              + f"; check (a) {b['check (a)'][name]}")
    if b["guard B r2xq"] is not None:
        print(f"  delta psi (B) guard gap(r2xq) x 1e4 = {mp.nstr(b['guard B r2xq'], 5)}")
    for name, st in b["steps"].items():
        print(f"  step {name}:")
        for key, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            v = st[key]
            print(f"    {label}: gap difference {mp.nstr(v['gap difference'], 5)}; int_0^1e4 k dT dk "
                  f"{mp.nstr(v['integral'], 5)} (over [10, 1e4] {mp.nstr(v['band integral'], 5)}); over (gap difference "
                  f"x 1e4) {mp.nstr(v['integral / (gap difference x kmax)'], 4)}; over the guard "
                  f"{mp.nstr(v['integral / guard'], 4)}")
            print("      k dT (and its ratio to the gap difference) at k = " + ", ".join(
                f"{mp.nstr(k, 6)}: {mp.nstr(y, 4)} ({mp.nstr(q, 3) if q is not None else '-'})"
                for (k, y), (_, q) in zip([p for p in v["points"] if p[0] >= 10], v["node ratio"])), flush=True)


def overlap(sparse="r2x", dense="r2xa", n=1, kmax=10000):
    """Run 89 (section 105): whether P_pwf's bottom density step sparse -> dense and the extra step LADDER -> "LADDER
    extraN" (N more powers on Phi's own exponent sets in every channel) fix the same error, part by part (delta psi in
    forms B and A, Q), as he_2p_ver_pe.overlap does for P_ver (run 88). The four records are the omega 4 builds of
    sparse, dense, "sparse extraN" and "dense extraN" (r2x is run 80's dense rows, "Q rows 4 r2x" in he_2p_xd_rows.json,
    via records(); the others are in OUT), all on the dense k nodes and at the same Phi and delta psi (A1's direct parts
    and E2 asserted equal). Per part, the trapezoid integrals of k dT over [0, kmax] (he_2p_lnk_refit.offset_pair) of the
    density step at extra 0 (d0) and at extra N (d1), of the extra step on sparse (e0) and on dense (e1), and of both
    (sparse -> "dense extraN", equal to d0 + e1 = e0 + d1 up to rounding); d0 - d1 = e0 - e1 is their overlap. Also each
    record's gaps (lim k T - A1 direct), and per node k >= 10 the k dT of d0, e0 and e1."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    recs, _ = records()
    allr = json.load(open(OUT))
    xs, xd = f"{sparse} extra{n}", f"{dense} extra{n}"
    r = {name: (allr[f"4 {name}"] if f"4 {name}" in allr else recs[name]) for name in (sparse, dense, xs, xd)}
    for name, x in r.items():
        assert x["A1 direct"] == r[sparse]["A1 direct"] and x["E2"] == r[sparse]["E2"], f"another Phi or delta psi: {name}"
        assert tuple(e["k"] for e in x["rows"]) == KS_DENSE, f"not a dense build: {name}"
    assert r[xs].get("extra") == n and r[xd].get("extra") == n and not r[sparse].get("extra") and not r[dense].get("extra")
    steps = (("d0", dense, sparse), ("d1", xd, xs), ("e0", xs, sparse), ("e1", xd, dense), ("both", xd, sparse))
    out = {"channels": {name: x["channels"] for name, x in r.items()}, "gaps": {name: gaps(x) for name, x in r.items()},
           "parts": {}}
    for key in ("B", "A", "Q"):
        p = {lab: lr.offset_pair(view(r[a], key, key), view(r[b], key, key), key, kmax) for lab, a, b in steps}
        i = {lab: v["integral"] for lab, v in p.items()}
        pd0, pe0, pe1, pd1 = (dict(p[lab]["points"]) for lab in ("d0", "e0", "e1", "d1"))
        out["parts"][key] = {"integral": i, "gap difference": {lab: v["gap difference"] for lab, v in p.items()},
                             "overlap": i["d0"] - i["d1"], "overlap / d0": (i["d0"] - i["d1"]) / i["d0"],
                             "closure": i["both"] - i["d0"] - i["e1"],
                             "nodes": [(k, pd0[k], pe0[k], pe1[k]) for k in pd0 if k >= 10],
                             # run 90 (section 106): the density step at extra N per node, and each step's k dT at
                             # k = 1e4, whose ratio to the step's integral says whether a gaps-only build would do
                             "nodes d1": [(k, pd1[k]) for k in pd1 if k >= 10],
                             "k dT at 1e4": {lab: [y for k, y in v["points"] if k == 10000][0] for lab, v in p.items()}}
    return out


def print_overlap(sparse="r2x", dense="r2xa", n=1):
    v = overlap(sparse, dense, n)
    print(f"W3c run 89: P_pwf of 2³P at omega 4: the density step {sparse} -> {dense} and the extra step (extra{n}, {n} "
          "more power(s) on Phi's own exponent sets in every channel, at the same Phi and delta psi) taken alone and "
          "together, by part (NOTES.md section 105). Estimates on finite bases.", flush=True)
    for name, gp in v["gaps"].items():
        print(f"  gap on {name:12} {v['channels'][name]}: " + ", ".join(f"{k} {mp.nstr(x, 6)}" for k, x in gp.items()))
    for key, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
        w = v["parts"][key]
        i = w["integral"]
        print(f"  {label}: int_0^1e4 k dT dk: density step at extra 0 {mp.nstr(i['d0'], 5)}, at extra{n} "
              f"{mp.nstr(i['d1'], 5)}; extra step on {sparse} {mp.nstr(i['e0'], 5)}, on {dense} {mp.nstr(i['e1'], 5)}; "
              f"both {mp.nstr(i['both'], 5)} (sum of the single steps {mp.nstr(i['d0'] + i['e0'], 5)}; overlap "
              f"{mp.nstr(w['overlap'], 5)}, {mp.nstr(w['overlap / d0'], 3)} of the density step; closure "
              f"{mp.nstr(w['closure'], 3)})")
        print(f"    gap differences: " + ", ".join(f"{lab} {mp.nstr(g, 5)}" for lab, g in w["gap difference"].items()))
        print("    k dT at k = " + "; ".join(
            f"{mp.nstr(k, 6)}: density {mp.nstr(d, 4)}, extra on {sparse} {mp.nstr(e, 4)}, on {dense} {mp.nstr(e1, 4)}"
            for k, d, e, e1 in w["nodes"]), flush=True)
        print(f"    run 90: the density step at extra{n}, k dT at k = " + "; ".join(
            f"{mp.nstr(k, 6)}: {mp.nstr(d, 4)}" for k, d in w["nodes d1"]), flush=True)
        print("    run 90: each step's integral over its k dT at k = 1e4: " + ", ".join(
            f"{lab} {mp.nstr(i[lab] / y, 5)}" for lab, y in w["k dT at 1e4"].items()), flush=True)


def extra_series(name="r2xa", top=3, kmax=10000):
    """Run 89 (section 105): P_pwf's extra steps on one ladder at omega 4, "LADDER extra(N-1)" -> "LADDER extraN" for
    N = 1 to top (those stored; extra 0 is "4 LADDER"), part by part (delta psi in forms B and A, Q), at the same Phi and
    delta psi (asserted): each record's gaps (lim k T - A1 direct), each step's gap difference and its ratio to the step
    before, its k dT at k = 1e4, and, where both records are dense builds, its trapezoid integral of k dT over [0, kmax]
    and that integral's ratio to the step before."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    recs = {0: allr[f"4 {name}"]}
    recs.update({n: allr[f"4 {name} extra{n}"] for n in range(1, top + 1) if f"4 {name} extra{n}" in allr})
    for n, x in recs.items():
        assert x["A1 direct"] == recs[0]["A1 direct"] and x["E2"] == recs[0]["E2"], f"another Phi or delta psi: {n}"
        assert (x.get("extra") or 0) == n
    out = {"channels": {n: x["channels"] for n, x in recs.items()}, "gaps": {n: gaps(x) for n, x in recs.items()},
           "dense": {n: tuple(e["k"] for e in x["rows"]) == KS_DENSE for n, x in recs.items()}, "steps": {}}
    for n in range(1, top + 1):
        if n not in recs or n - 1 not in recs:
            continue
        both_dense = out["dense"][n] and out["dense"][n - 1]
        st = {}
        for key in ("B", "A", "Q"):
            p = lr.offset_pair(view(recs[n], key, key), view(recs[n - 1], key, key), key, kmax)
            (y4,) = [y for k, y in p["points"] if k == 10000]
            st[key] = {"gap difference": p["gap difference"], "k dT at 1e4": y4,
                       "integral": p["integral"] if both_dense else None}
            prev = out["steps"].get(n - 1, {}).get(key)
            if prev is not None:
                st[key]["gap ratio"] = p["gap difference"] / prev["gap difference"]
                if st[key]["integral"] is not None and prev["integral"] is not None:
                    st[key]["integral ratio"] = st[key]["integral"] / prev["integral"]
        out["steps"][n] = st
    return out


def print_series(name="r2xa", top=3):
    v = extra_series(name, top)
    print(f"W3c run 89: P_pwf of 2³P at omega 4 on {name}: the steps extra(N-1) -> extraN, one more power on Phi's own "
          "exponent sets in every channel each, at the same Phi and delta psi, by part (NOTES.md section 105). "
          "Estimates on finite bases.", flush=True)
    for n, gp in v["gaps"].items():
        print(f"  extra{n} {v['channels'][n]} ({'dense' if v['dense'][n] else 'k = 0 and 1e4 only'}): gaps "
              + ", ".join(f"{k} {mp.nstr(x, 6)}" for k, x in gp.items()))
    for n, st in v["steps"].items():
        print(f"  step extra{n - 1} -> extra{n}:")
        for key, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            w = st[key]
            print(f"    {label}: gap difference {mp.nstr(w['gap difference'], 5)}"
                  + (f" (ratio to the step before {mp.nstr(w['gap ratio'], 4)})" if "gap ratio" in w else "")
                  + f"; k dT at k = 1e4 {mp.nstr(w['k dT at 1e4'], 5)}"
                  + (f"; int_0^1e4 k dT dk {mp.nstr(w['integral'], 5)}" if w["integral"] is not None else "")
                  + (f" (ratio to the step before {mp.nstr(w['integral ratio'], 4)})" if "integral ratio" in w else ""),
                  flush=True)


def extra_tail(name="r2xa", top=4, kmax=10000):
    """Run 90 (section 106): P_pwf's extra steps on one ladder (extra_series), per part (delta psi (B), Q) and for their
    sum, each step's I1 over [0, kmax]: the trapezoid integral where both records are dense builds, otherwise a
    prediction, the step's k dT at k = 1e4 times the factor I1 / (k dT at 1e4) of the last dense step (and the range the
    dense steps' factors give); each step's ratio to the one before; and a geometric tail after the last step,
    last x r / (1 - r) with r the largest ratio seen, and a power law C n^-p through the last two steps with its next
    ratio and its tail. Beside it the delta psi (B) part's gap x kmax on the last record (run 85's guard). Estimates:
    the factor, the ratio and both tail models are read from the steps, not derived."""
    v = extra_series(name, top, kmax)
    mp.mp.dps = 30
    ns = sorted(v["steps"])
    out = {"parts": {}, "last": ns[-1], "dense": v["dense"], "guard B": v["gaps"][ns[-1]]["B"] * kmax}
    for key in ("B", "Q"):
        st = {n: v["steps"][n][key] for n in ns}
        fac = {n: s["integral"] / s["k dT at 1e4"] for n, s in st.items() if s["integral"] is not None}
        f_last = fac[max(fac)]
        steps = {}
        for n, s in st.items():
            if s["integral"] is not None:
                steps[n] = {"I1": s["integral"], "measured": True}
            else:
                ends = sorted(f * s["k dT at 1e4"] for f in fac.values())
                steps[n] = {"I1": f_last * s["k dT at 1e4"], "measured": False, "range": (ends[0], ends[-1])}
        out["parts"][key] = {"factors": fac, "steps": steps}
    out["parts"]["sum"] = {"steps": {n: {"I1": out["parts"]["B"]["steps"][n]["I1"] + out["parts"]["Q"]["steps"][n]["I1"],
                                         "measured": out["parts"]["B"]["steps"][n]["measured"]} for n in ns}}
    for w in out["parts"].values():
        s = w["steps"]
        w["ratios"] = {n: s[n]["I1"] / s[n - 1]["I1"] for n in ns if n - 1 in s}
        r = max(w["ratios"].values())
        w["r max"] = r
        w["tail"] = s[ns[-1]]["I1"] * r / (1 - r)
        w["total"] = sum(x["I1"] for x in s.values())
        # a second tail model for the ratios that still grow: a power law s_n = C n^-p through the last two steps,
        # its next ratio (N/(N+1))^p and its tail s_N N^p zeta(p, N + 1) (Hurwitz zeta; p > 1 needed)
        n = ns[-1]
        if n - 1 in s:
            p = mp.log(s[n - 1]["I1"] / s[n]["I1"]) / mp.log(mp.mpf(n) / (n - 1))
            w["power p"] = p
            w["power next ratio"] = (mp.mpf(n) / (n + 1)) ** p
            w["power tail"] = s[n]["I1"] * mp.mpf(n) ** p * mp.zeta(p, n + 1) if p > 1 else None
    return out


def print_tail(name="r2xa", top=4):
    v = extra_tail(name, top)
    print(f"W3c run 90: P_pwf of 2³P at omega 4 on {name}: the extra steps' I1 over [0, 1e4] (dense steps measured, "
          "gaps-only steps predicted by the last dense step's factor I1 / (k dT at 1e4)), their ratios and a geometric "
          "tail after the last step at the largest ratio seen (NOTES.md section 106). Estimates on finite bases.",
          flush=True)
    for key, label in (("B", "delta psi (B)"), ("Q", "Q"), ("sum", "delta psi (B) + Q")):
        w = v["parts"][key]
        if "factors" in w:
            print(f"  {label}: dense steps' factors I1 / (k dT at 1e4): "
                  + ", ".join(f"extra{n} {mp.nstr(f, 5)}" for n, f in w["factors"].items()))
        print(f"  {label}: " + "; ".join(
            f"extra{n - 1} -> {n} {mp.nstr(s['I1'], 5)}" + ("" if s["measured"] else " (predicted"
                                                            + (f", range {mp.nstr(s['range'][0], 5)} to "
                                                               f"{mp.nstr(s['range'][1], 5)}" if "range" in s else "")
                                                            + ")")
            + (f" (ratio {mp.nstr(w['ratios'][n], 4)})" if n in w["ratios"] else "")
            for n, s in w["steps"].items()))
        print(f"    sum of the steps {mp.nstr(w['total'], 5)}; largest ratio {mp.nstr(w['r max'], 4)}; tail after "
              f"extra{v['last']} at that ratio {mp.nstr(w['tail'], 4)}", flush=True)
        if "power p" in w:
            print(f"    run 90: a power law C n^-p through the last two steps: p {mp.nstr(w['power p'], 4)}, next ratio "
                  f"{mp.nstr(w['power next ratio'], 4)}, tail after extra{v['last']} "
                  + (mp.nstr(w["power tail"], 4) if w["power tail"] is not None else "none (p <= 1)"), flush=True)
    print(f"  delta psi (B) gap x 1e4 on extra{v['last']}: {mp.nstr(v['guard B'], 4)}", flush=True)


def low_extra(n=1, kmax=10000):
    """Run 90 (section 106): the step below the ladders' bottom 10, r2xq -> r2xql (plus 5/4, 5/2, 5), at extra 0 (both
    dense builds, run 87) and at extraN (r2xq extraN dense, r2xql extraN a gaps-only build), part by part, at the same
    Phi and delta psi (asserted): each step's gap difference and k dT at k = 1e4, the extra 0 step's integral over
    [0, kmax] and its factor integral / (k dT at 1e4), and the extraN step's integral predicted by that factor."""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    names = ("r2xq", "r2xql", f"r2xq extra{n}", f"r2xql extra{n}")
    r = {name: allr[f"4 {name}"] for name in names}
    for name, x in r.items():
        assert x["A1 direct"] == r["r2xq"]["A1 direct"] and x["E2"] == r["r2xq"]["E2"], f"another Phi or delta psi: {name}"
    assert tuple(e["k"] for e in r["r2xq"]["rows"]) == KS_DENSE and tuple(e["k"] for e in r["r2xql"]["rows"]) == KS_DENSE
    out = {"gaps": {name: gaps(x) for name, x in r.items()}, "channels": {name: x["channels"] for name, x in r.items()},
           "parts": {}}
    for key in ("B", "A", "Q"):
        p0 = lr.offset_pair(view(r["r2xql"], key, key), view(r["r2xq"], key, key), key, kmax)
        p1 = lr.offset_pair(view(r[f"r2xql extra{n}"], key, key), view(r[f"r2xq extra{n}"], key, key), key, kmax)
        y0 = [y for k, y in p0["points"] if k == 10000][0]
        y1 = [y for k, y in p1["points"] if k == 10000][0]
        out["parts"][key] = {"d0": p0["integral"], "k dT d0": y0, "factor d0": p0["integral"] / y0, "k dT d1": y1,
                             "d1 predicted": p0["integral"] / y0 * y1,
                             "gap difference": (p0["gap difference"], p1["gap difference"])}
    return out


def print_low_extra(n=1):
    v = low_extra(n)
    print(f"W3c run 90: P_pwf of 2³P at omega 4: the step below the ladders' bottom 10, r2xq -> r2xql (plus 5/4, 5/2, 5), "
          f"at extra 0 (dense) and at extra{n} (r2xql extra{n} k = 0 and 1e4 only; its integral predicted by the extra 0 "
          "step's factor), by part (NOTES.md section 106). Estimates on finite bases.", flush=True)
    for name, gp in v["gaps"].items():
        print(f"  gap on {name:12} {v['channels'][name]}: " + ", ".join(f"{k} {mp.nstr(x, 6)}" for k, x in gp.items()))
    for key, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
        w = v["parts"][key]
        print(f"  {label}: at extra 0 int_0^1e4 k dT dk {mp.nstr(w['d0'], 5)}, k dT at 1e4 {mp.nstr(w['k dT d0'], 5)} "
              f"(factor {mp.nstr(w['factor d0'], 5)}), gap difference {mp.nstr(w['gap difference'][0], 5)}; at extra{n} "
              f"k dT at 1e4 {mp.nstr(w['k dT d1'], 5)} (ratio {mp.nstr(w['k dT d1'] / w['k dT d0'], 4)}), gap difference "
              f"{mp.nstr(w['gap difference'][1], 5)}, int_0^1e4 predicted {mp.nstr(w['d1 predicted'], 5)}", flush=True)


FACTORS = ("9630", "9905")     # I1 over [0, 1e4] / (k dT at 1e4) of every dense step so far (sections 103 to 107)


def _at(points, k):
    return next(y for kk, y in points if kk == mp.mpf(k))


def others_step(ladder="r2xa", others=("3/5", "2", "5/2"), top=1, k="10000"):
    """Run 92 (section 108): the channels' steep pairs (kappa, o) with more exponents o for the other electron
    (he_2p_pwf.rows' others; chan_for's default 3/5 and 2, while Phi's own sets are (3/5, 2) and (5/2, 5/2)). For each
    extraN (N <= top) with both "4 LADDER[ extraN]" and "4 LADDER[ extraN] others O" stored, at the same Phi and delta
    psi (asserted): the others step's gap difference and k dT at k, per part; and the extra step extra(N-1) -> extraN at
    k on both bases, with the ratio new / old. The question: do the slow extra steps shrink once the steep pairs hold
    Phi's 5/2?"""
    import he_2p_lnk_refit as lr
    mp.mp.dps = 30
    allr = json.load(open(OUT))
    tag = " others " + ",".join(others)
    rec = {}
    for n in range(top + 1):
        base = f"4 {ladder}" + (f" extra{n}" if n else "")
        if base in allr and base + tag in allr:
            rec[n] = (allr[base], allr[base + tag])
    ref = allr[f"4 {ladder}"]
    out = {"channels": {}, "others": {}, "extra": {}}
    for n, (b, x) in rec.items():
        for r in (b, x):
            assert r["A1 direct"] == ref["A1 direct"] and r["E2"] == ref["E2"], f"another Phi or delta psi: {n}"
        assert tuple(x["others"]) == tuple(others) and tuple(b["others"]) == ("3/5", "2"), n
        assert (x.get("extra") or 0) == n and (b.get("extra") or 0) == n, n
        gb, gx = gaps(b), gaps(x)
        out["channels"][n] = (b["channels"], x["channels"])
        out["others"][n] = {p: {"gap difference": gx[p] - gb[p],
                                "k dT": _at(lr.offset_pair(view(x, p, p), view(b, p, p), p)["points"], k)}
                            for p in ("B", "A", "Q")}
    for n in rec:
        if n - 1 in rec:
            st = {}
            for p in ("B", "A", "Q"):
                old = _at(lr.offset_pair(view(rec[n][0], p, p), view(rec[n - 1][0], p, p), p)["points"], k)
                new = _at(lr.offset_pair(view(rec[n][1], p, p), view(rec[n - 1][1], p, p), p)["points"], k)
                st[p] = {"old": old, "new": new, "ratio": new / old}
            out["extra"][n] = st
    return out


def print_others_step(ladder="r2xa", others=("3/5", "2", "5/2"), top=1):
    v = others_step(ladder, others, top)
    f0, f1 = (mp.mpf(f) for f in FACTORS)
    print(f"W3c run 92: P_pwf of 2³P at omega 4 on {ladder}: the steep pairs' other electron with exponents {others} "
          f"(chan_for's default 3/5, 2; Phi's sets (3/5, 2) and (5/2, 5/2)), with zero to {top} extra powers, same Phi and "
          "delta psi (NOTES.md section 108). k dT at k = 1e4; Delta I1 over [0, 1e4] estimated as k dT x "
          f"{FACTORS[0]} to {FACTORS[1]} (the dense steps' factors so far). Estimates on finite bases.", flush=True)
    for n, w in v["others"].items():
        print(f"  others step at extra{n} (channels {v['channels'][n][0]} -> {v['channels'][n][1]}):", flush=True)
        for p, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            y = w[p]["k dT"]
            print(f"    {label}: k dT {mp.nstr(y, 5)}, gap difference {mp.nstr(w[p]['gap difference'], 5)}, Delta I1 "
                  f"about {mp.nstr(y * f0, 4)} to {mp.nstr(y * f1, 4)}", flush=True)
    for n, st in v["extra"].items():
        print(f"  extra step extra{n - 1} -> extra{n}, k dT at 1e4, old steep pairs -> with {others}:", flush=True)
        for p, label in (("B", "delta psi (B)"), ("A", "delta psi (A)"), ("Q", "Q")):
            print(f"    {label}: {mp.nstr(st[p]['old'], 5)} -> {mp.nstr(st[p]['new'], 5)} (ratio "
                  f"{mp.nstr(st[p]['ratio'], 4)})", flush=True)


def main(argv):
    if argv and argv[0] == "otherstep":      # run 92: otherstep [LADDER [O1,O2,... [TOP]]]
        print_others_step(argv[1] if len(argv) > 1 else "r2xa",
                          tuple(argv[2].split(",")) if len(argv) > 2 else ("3/5", "2", "5/2"),
                          int(argv[3]) if len(argv) > 3 else 1)
        return
    if argv and argv[0] == "bottom":
        print_bottom()
        return
    if argv and argv[0] == "lowextra":
        print_low_extra(int(argv[1]) if len(argv) > 1 else 1)
        return
    if argv and argv[0] == "tail":
        print_tail(argv[1] if len(argv) > 1 else "r2xa", int(argv[2]) if len(argv) > 2 else 4)
        return
    if argv and argv[0] == "extrastep":      # run 90: the step LADDER -> LADDER extraN on each named ladder
        ex = int(argv[1]) if len(argv) > 1 else 1
        for name, v in extra_gaps(tuple(argv[2:]) or ("r2xa",), ex).items():
            _print_extra(name, v, ex)
        return
    if argv and argv[0] == "series":
        print_series(argv[1] if len(argv) > 1 else "r2xa", int(argv[2]) if len(argv) > 2 else 3)
        return
    if argv and argv[0] == "overlap":
        print_overlap(argv[1] if len(argv) > 1 else "r2x", argv[2] if len(argv) > 2 else "r2xa",
                      int(argv[3]) if len(argv) > 3 else 1)
        return
    if argv and argv[0] == "second":
        print_second()
        return
    if argv and argv[0] == "low":
        print_low()
        return
    lad = argv[0]
    om = int(argv[1]) if len(argv) > 1 else 4
    wk = int(argv[2]) if len(argv) > 2 else 2
    words = argv[3:]
    ks = KS_DENSE if "dense" in words else KS
    if "gap" in words:      # run 84: the gaps, with two rows only (no check (a))
        ks = KS_GAP
    approx = "approx" in words      # run 85: he_2p_pk_approx.Channels and approximate check (a) solves
    # run 87: the word extraN builds the channels with N more powers on Phi's own exponent sets (he_2p_pwf.rows' extra),
    # stored under "OMEGA LADDER extraN"
    extra = next((int(w[5:]) for w in words if w.startswith("extra")), 0)
    # run 92 (section 108): the word others=O1,O2,... pairs the channels' steep electron with these exponents of the
    # other electron (he_2p_pwf.rows' others; chan_for's default is 3/5 and 2), stored under "... others O1,O2,..."
    others = next((tuple(w[7:].split(",")) for w in words if w.startswith("others=")), None)
    install()
    print(f"W3c run 81: P_pwf's parts of 2³P on channel ladder {lad} = {pw.LADDERS[lad]} at omega {om}, delta psi on run "
          "69's set (he_2p_dpsi.LADDERS['r4'] steep functions); the basis gap lim k T - A1 direct (NOTES.md section 97). "
          "Estimates." + (f" Run 87: {extra} more powers on Phi's own exponent sets in every channel." if extra else "")
          + (f" Run 92: steep pairs (kappa, o) with o in {others}." if others else ""), flush=True)
    r = pw.rows(om, lad, wk, ks=ks, approx=approx, extra=extra, others=others)
    store(f"{om} {lad}" + (f" extra{extra}" if extra else "") + (f" others {','.join(others)}" if others else ""), r)
    print(f"gap lim k T - A1 direct on {lad}, omega {om}: " + ", ".join(f"{k} {mp.nstr(v, 5)}" for k, v in gaps(r).items()),
          flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
