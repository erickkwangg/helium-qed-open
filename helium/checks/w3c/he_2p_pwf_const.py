"""W3c run 105: run 104's proposal 2 (NOTES.md section 120) on 2³P's stored P_pwf records: each part's constant read
from its rows above rule HE-E1's tail window, against the window-only reading and the record's own gap (NOTES.md
section 121). Blind to the lead (section 0). Every number is an estimate on a finite basis; nothing is compared with
the lead's or a published value. No integral over k for a value, no value of E_L1, no QED number.

Why. Run 104 found on 2³S (rule HE-E1's rows) that the offset d0 that a fit on the window (300, 1e4) alone finds is not
all in the rows: of x8's 2.76e-6 only 0.5 to 0.85e-6 is a constant of T_Q's rows up to 1e6, the rest the fit taking up
shape. Its proposal 2 for rule HE2P-E1 (2³P, not yet written): read each part's constant from rows above the window,
with B's and C's shares free. Run 103 (section 119) found that P_pwf's delta psi gap for 2³P is an offset on the window
(steps' d0/Delta gap 0.94 to 1.02), its Q gap mostly beyond. Here, on single records (not steps):

  single  per record and part (B = T_d in form B, the delta psi part; Q = T_Q; B+Q = P_pwf), the remainder
          R = k T - A1_X - b_X B1/sqrt k - c_X C1 ln k/k (A1_X the part's direct value on Phi, B1 and C1 appendix A's on
          Phi(4) by he_2p_lnk_refit.constants, shares (b_X, c_X) B (0, 2), Q (2, -1), B+Q (2, 1) as in he_2p_lnk_refit
          and section 40), y = k^1.5 R fitted with each part's D free, with and without the offset term d0 k^1.5, and
          with B's and C's shares freed, on the window (100, 1e4) alone (9 of the 16 nodes; (300, 1e4) has 7, too few
          for a form with D and d0) and on the window plus the stored rows above it (100 or 300 to 1e5); d0 against the
          record's own gap lim k T - A1_X.
  shape   per record and part, EFGHI+D+d's fitted D and E-to-I tail beyond K on each window: the same on every record
          means the exact rows' shape, not the basis; and the tail of a unit offset with D free against D fixed.
  dfix    part B with D held fixed at the values `shape` finds and two farther ones: how the tail and d0 follow D.
  steps   per stored step a -> b (he_2p_pwf_shift.STEPS) and part: d0/Delta gap and the step's total per Delta gap
          (below 1e4 plus the fitted tail) with EFGHI+d fitted on the window alone (run 103's "fitted") and on the
          window plus the rows above it, against EFGHI with A1 on Phi (run 103's "exact").
  qchain  along r2xa's extra series, the Q part's single-record d0 difference against the sum of its steps' d0.
  g12     (after the first push) the same single readings on run 103's two omega 2 builds (Phi(2)), on G(12)'s 8 window
          nodes and on all 15, each alone and with the 4 proxy nodes above 1e4.
  build   (after the first push) P_pwf at omega 4 on r2xa extra1 at the 16 nodes and G(12)'s 8 window nodes, in this
          file's own rows file he_2p_pwf_const_rows.json; reader w4: its rows against the stored record, then g12's
          readings on Phi(4).

Data: he_2p_pwf_shift.he_records (the 14 dense omega 4 records of he_2p_pwf_gap_rows.json with B and Q, W3c runs 81 to
90, at k = 0, 1, 10, 100, 200, 300, 500, 1e3, 2e3, 3e3, 5e3, 1e4, 2e4, 3e4, 5e4, 1e5). No build. Nothing imports this
file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  python helium/checks/w3c/he_2p_pwf_const.py [single | shape | dfix | steps | qchain | g12 | w4 | all]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_const.py build [LADDER OMEGA WORKERS EXTRA]   (run 105: r2xa 4 4 1)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import hep_el1_tail as ht  # noqa: E402
import he_2p_lnk_refit as lr  # noqa: E402
import he_2p_pwf_shift as sh  # noqa: E402

K = ht.K
SHARES = {"B": (0, 2), "Q": (2, -1), "B+Q": (2, 1)}
SINGLE_FORMS = {"EFGHI+D": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s],
                "EFGHI+D+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k * s],
                "EFGHI+D+B+C": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L],
                "EFGHI+D+B+C+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L, k * s]}
SINGLE_WINDOWS = ((100, 10000), (100, 100000), (300, 100000))
STEP_WINDOWS = ((300, 10000), (300, 30000), (300, 100000), (100, 100000))
RECORDS = ("4 r2a", "4 r2lo", "4 r2xa", "4 r2xxa", "4 r2xq", "4 r2xq5", "4 r2xql", "4 r2xq extra1", "4 r2xx",
           "4 r2x extra1", "4 r2xa extra1", "4 r2xa extra2", "4 r2xa extra3", "4 r2xa extra4")


def lsq(pts, f):
    M = mp.matrix([f(k, mp.sqrt(k), mp.log(k)) for k, _ in pts])
    sol, r = mp.qr_solve(M, mp.matrix([v for _, v in pts]))
    return list(sol), r / mp.sqrt(len(pts))


def part_points(rec, part, c1, b1):
    """[(k, y = k^1.5 R)] at the 15 nodes k >= 1, and the record's own gap lim k T - A1_X."""
    a1 = mp.fsum(mp.mpf(rec["a1"][p]) for p in part.split("+"))
    bx, cx = SHARES[part]
    pts = []
    for ks in sh.KS16[1:]:
        k = mp.mpf(ks)
        R = rec["Y"][part][ks] - a1 - bx * b1 / mp.sqrt(k) - cx * c1 * mp.log(k) / k
        pts.append((k, k ** mp.mpf("1.5") * R))
    return pts, rec["lim"][part] - a1


def single(records=RECORDS, parts=("B", "Q", "B+Q"), show=True):
    """{(record, part): {"gap": g, (form, window): {"d0", "rms", "n"}}}."""
    mp.mp.dps = 40
    recs = sh.he_records()
    c1, b1 = lr.constants()
    mp.mp.dps = 40
    out = {}
    for name in records:
        for part in parts:
            pts, gap = part_points(recs[name], part, c1, b1)
            res = {"gap": gap}
            for w in SINGLE_WINDOWS:
                sel = [q for q in pts if w[0] <= q[0] <= w[1]]
                for fname, f in SINGLE_FORMS.items():
                    if len(sel) <= len(f(mp.mpf(2), mp.sqrt(2), mp.log(2))):
                        continue
                    sol, rms = lsq(sel, f)
                    res[(fname, w)] = {"d0": sol[-1] if fname.endswith("+d") else None, "rms": rms, "n": len(sel),
                                       "D": sol[5]}
            out[(name, part)] = res
    if show:
        print("single: each record's part, y = k^1.5 [k T - A1_X - b_X B1/sqrt k - c_X C1 ln k/k] with D free; d0/gap "
              "(gap = lim k T - A1_X) and, in brackets, rms(form)/rms(form without d0) on each window")
        for (name, part), res in out.items():
            cells = []
            for w in SINGLE_WINDOWS:
                for fname in ("EFGHI+D+d", "EFGHI+D+B+C+d"):
                    r = res.get((fname, w))
                    if r is None:
                        continue
                    base = res.get((fname[:-2], w))
                    ratio = r["rms"] / base["rms"] if base and base["rms"] != 0 else mp.nan
                    cells.append(f"{fname[6:]} {w}: {mp.nstr(r['d0'] / res['gap'], 4)} ({mp.nstr(ratio, 2)})")
            print(f"  {name:14s} {part:4s} gap {mp.nstr(res['gap'], 4):10s} " + "; ".join(cells))
    return out


def tail_e_to_i(sol):
    """The tail beyond K of the E to I terms (the first five coefficients of every form here); D's term and the freed
    B and C shares are left out, as the subtracted large-k form is."""
    return ht.t_beyond("EFGHI", sol[:5], K)


SHAPE_WINDOWS = ((100, 10000), (100, 100000), (300, 100000))


def unit_tail(form, window):
    """The E-to-I tail beyond K of a fit of a unit offset of k T (y = k^1.5) on the 16 nodes in `window`."""
    f = SINGLE_FORMS[form] if form in SINGLE_FORMS else ht.FORMS[form]
    pts = [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5")) for ks in sh.KS16[1:] if window[0] <= mp.mpf(ks) <= window[1]]
    return tail_e_to_i(lsq(pts, f)[0])


def shape(records=RECORDS, parts=("B", "Q"), show=True):
    """Per record and part, EFGHI+D+d on each window: the fitted D, the E-to-I tail beyond K and the rms in y. If D and
    the tail are the same on every record, they belong to the exact rows' shape (Phi's), not to the basis. Also the
    tail of a unit offset with D free and no offset term (EFGHI+D) against D fixed (EFGHI), on the rule's window."""
    mp.mp.dps = 40
    recs = sh.he_records()
    c1, b1 = lr.constants()
    mp.mp.dps = 40
    f = SINGLE_FORMS["EFGHI+D+d"]
    out = {"T1": {fm: unit_tail(fm, (300, 10000)) for fm in ("EFGHI", "EFGHI+D")}}
    for name in records:
        for part in parts:
            pts, gap = part_points(recs[name], part, c1, b1)
            res = {}
            for w in SHAPE_WINDOWS:
                sol, rms = lsq([q for q in pts if w[0] <= q[0] <= w[1]], f)
                res[w] = {"D": sol[5], "T": tail_e_to_i(sol), "rms": rms, "d0": sol[-1]}
            out[(name, part)] = res
    if show:
        print("shape: the tail of a unit offset on (300, 1e4) (16 nodes): EFGHI (D fixed) "
              f"{mp.nstr(out['T1']['EFGHI'], 6)}, EFGHI+D (D free, no offset term) {mp.nstr(out['T1']['EFGHI+D'], 6)}")
        print("shape: EFGHI+D+d per record and part on each window: D, the E-to-I tail beyond K (in I1) and rms in y")
        for key, res in out.items():
            if key == "T1":
                continue
            print(f"  {key[0]:14s} {key[1]:2s} " + " | ".join(
                f"{w}: D {mp.nstr(r['D'], 7)} T {mp.nstr(r['T'], 5)} rms {mp.nstr(r['rms'], 2)}" for w, r in res.items()))
    return out


DFIX_VALUES = ("-320", "-324.16", "-325.53", "-326.25", "-330")
DFIX_WINDOWS = ((300, 10000), (100, 10000), (100, 100000), (300, 100000), (300, 30000))


def dfix(records=("4 r2xa", "4 r2xa extra4"), part="B", show=True):
    """Part B with D held fixed (its term moved to the data) and EFGHI+d fitted: the E-to-I tail beyond K, d0/gap and
    the rms in y per window, for D at the values `shape` finds (-324.16 on the window alone, -325.53 and -326.25 with
    the rows to 1e5) and two farther ones; and the slopes dT/dD and dd0/dD between the first two found values."""
    mp.mp.dps = 40
    recs = sh.he_records()
    c1, b1 = lr.constants()
    mp.mp.dps = 40

    def fd(k, s, L):
        return [1, L, 1 / s, L / s, 1 / k, k * s]
    out = {}
    for name in records:
        pts, gap = part_points(recs[name], part, c1, b1)
        for Dst in DFIX_VALUES:
            D = mp.mpf(Dst)
            for w in DFIX_WINDOWS:
                sel = [(k, y - D * mp.sqrt(k)) for k, y in pts if w[0] <= k <= w[1]]
                sol, rms = lsq(sel, fd)
                out[(name, Dst, w)] = {"T": tail_e_to_i(sol), "d0/gap": sol[-1] / gap, "rms": rms}
        for w in DFIX_WINDOWS:
            dD = mp.mpf("-325.53") - mp.mpf("-324.16")
            out[(name, "dT/dD", w)] = (out[(name, "-325.53", w)]["T"] - out[(name, "-324.16", w)]["T"]) / dD
            out[(name, "dd0/dD", w)] = gap * (out[(name, "-325.53", w)]["d0/gap"] - out[(name, "-324.16", w)]["d0/gap"]) / dD
    if show:
        print(f"dfix: part {part} with D fixed, EFGHI+d: the E-to-I tail beyond K (in I1), d0/gap, rms in y")
        for name in records:
            for Dst in DFIX_VALUES:
                print(f"  {name:14s} D {Dst:8s} " + " | ".join(
                    f"{w}: T {mp.nstr(out[(name, Dst, w)]['T'], 5)} d0/gap {mp.nstr(out[(name, Dst, w)]['d0/gap'], 4)} "
                    f"rms {mp.nstr(out[(name, Dst, w)]['rms'], 2)}" for w in DFIX_WINDOWS))
            print(f"  {name:14s} dT/dD " + " | ".join(f"{w}: {mp.nstr(out[(name, 'dT/dD', w)], 4)}" for w in DFIX_WINDOWS))
            print(f"  {name:14s} dd0/dD " + " | ".join(f"{w}: {mp.nstr(out[(name, 'dd0/dD', w)], 4)}" for w in DFIX_WINDOWS))
    return out


EXTRA_CHAIN = ("4 r2xa", "4 r2xa extra1", "4 r2xa extra2", "4 r2xa extra3", "4 r2xa extra4")


def qchain(part="Q", show=True):
    """Along r2xa's extra series: the single records' d0 difference (r2xa extra4 minus r2xa, EFGHI+D+d with D free)
    against the sum of the four steps' d0 (EFGHI+d on the step's Delta Y), on matching windows."""
    mp.mp.dps = 40
    sg = single(records=EXTRA_CHAIN, parts=(part,), show=False)
    recs = sh.he_records()
    out = {}
    for ws, wt in (((100, 100000), (100, 100000)), ((300, 100000), (300, 100000)), ((100, 10000), (300, 10000))):
        d_single = sg[(EXTRA_CHAIN[-1], part)][("EFGHI+D+d", ws)]["d0"] - sg[(EXTRA_CHAIN[0], part)][("EFGHI+D+d", ws)]["d0"]
        d_steps = mp.fsum(step(recs[a], recs[b], part)[("EFGHI+d", wt)]["d0/dg"] * (recs[b]["lim"][part] - recs[a]["lim"][part])
                          for a, b in zip(EXTRA_CHAIN, EXTRA_CHAIN[1:]))
        out[(ws, wt)] = (d_single, d_steps)
    if show:
        print(f"qchain: part {part} along r2xa's extra series, d0(extra4) - d0(r2xa) by single records against the sum of "
              "the steps' d0: " + "; ".join(f"single {ws} {mp.nstr(a, 4)}, steps {wt} {mp.nstr(b, 4)}"
                                             for (ws, wt), (a, b) in out.items()))
    return out


BUILD_ROWS = os.path.join(HERE, "he_2p_pwf_const_rows.json")


def build(ladder="r2xa", omega=4, workers=4, extra=1):
    """(after the first push) P_pwf of 2³P at the 16 stored nodes and G(12)'s 8 P2 nodes, by he_2p_pwf_shift.build's
    recipe (he_2p_pwf.rows with he_2p_pwf_gap's approximate 2³S vector), stored in this file's own BUILD_ROWS under
    "he OMEGA LADDER[ extraN] P2" (run 103's rows file is left as it is)."""
    import json
    import he_2p_pwf as pw
    import he_2p_pwf_gap as pg
    import hyd_ver_gap as vg
    pg.install()
    ks = tuple(sh.KS16) + tuple(vg.p2_nodes())
    r = pw.rows(omega, ladder, workers, ks=ks, approx=True, extra=extra)
    key = f"he {omega} {ladder}" + (f" extra{extra}" if extra else "") + " P2"
    store = json.load(open(BUILD_ROWS)) if os.path.exists(BUILD_ROWS) else {}
    store[key] = r
    tmp = f"{BUILD_ROWS}.{os.getpid()}.tmp"
    with open(tmp, "w") as fh:
        json.dump(store, fh, indent=0)
    os.replace(tmp, BUILD_ROWS)
    return key


G12_RECORDS = ("he 2 r2xa P2", "he 2 r2xa extra1 P2")      # run 103's omega 2 builds (he_2p_pwf_shift `build`)
G12_SETS = ("G(12)", "G(12) + above", "all", "all + above")


def _records_from(js, names):
    out = {}
    for name in names:
        r = js[name]
        a1 = {p: mp.mpf(r["A1 direct"][p]) for p in ("B", "Q")}
        lim = {p: mp.mpf(r["limit"][p]) for p in ("B", "Q")}
        Y = {p: {e["k"]: mp.mpf(e["k"]) * mp.mpf(e[p]) for e in r["rows"]} for p in ("B", "Q")}
        Y["B+Q"] = {k: Y["B"][k] + Y["Q"][k] for k in Y["B"]}
        a1["B+Q"], lim["B+Q"] = a1["B"] + a1["Q"], lim["B"] + lim["Q"]
        out[name] = {"a1": a1, "lim": lim, "Y": Y, "omega": r["omega"], "dpsi": r["dpsi"], "raw": r}
    return out


def g12_records():
    """Run 103's two omega 2 P_pwf builds on Phi(2) (one delta psi), rows at the 16 proxy nodes and G(12)'s 8 P2 nodes:
    {name: {"a1", "lim", "Y": {part: {k string: k T}}}}, and (C1, B1) on Phi(2) from he_2p_xd.delta_sum(2)."""
    import json
    import he_2p_xd as xd
    mp.mp.dps = 40
    out = _records_from(json.load(open(sh.ROWS)), G12_RECORDS)
    d = xd.delta_sum(2)[0]
    mp.mp.dps = 40
    return out, (Z_ ** 3 * mp.pi * d, mp.sqrt(2) * Z_ ** 2 * mp.pi * d)


Z_ = 2


def g12_points(rec, part, c1, b1, which):
    """(k, y) of one record's part on a node set: G(12)'s 8 window nodes, or all 15 window nodes (with the proxy's 7),
    each alone or with the 4 proxy nodes above 1e4."""
    bx, cx = SHARES[part]
    proxy = set(sh.KS16)
    pts = []
    for ks, Yv in rec["Y"][part].items():
        k = mp.mpf(ks)
        in_window = 300 <= k <= 10000
        above = k > 10000
        g12 = ks not in proxy
        keep = ((which == "G(12)" and g12 and in_window) or (which == "G(12) + above" and ((g12 and in_window) or above))
                or (which == "all" and in_window) or (which == "all + above" and (in_window or above)))
        if keep:
            R = Yv - rec["a1"][part] - bx * b1 / mp.sqrt(k) - cx * c1 * mp.log(k) / k
            pts.append((k, k ** mp.mpf("1.5") * R))
    return sorted(pts)


def g12_fits(recs, c1, b1):
    out = {}
    for name, rec in recs.items():
        for part in ("B", "Q", "B+Q"):
            gap = rec["lim"][part] - rec["a1"][part]
            for which in G12_SETS:
                pts = g12_points(rec, part, c1, b1, which)
                res = {"n": len(pts), "gap": gap}
                for fname in ("EFGHI+D", "EFGHI+D+d", "EFGHI+D+B+C+d"):
                    f = SINGLE_FORMS[fname]
                    if len(pts) <= len(f(mp.mpf(2), mp.sqrt(2), mp.log(2))):
                        continue
                    sol, rms = lsq(pts, f)
                    res[fname] = {"d0": sol[-1] if fname.endswith("+d") else None, "D": sol[5], "T": tail_e_to_i(sol),
                                  "rms": rms}
                out[(name, part, which)] = res
    return out


def print_g12(out, title):
    print(title)
    for (name, part, which), r in out.items():
        a = r.get("EFGHI+D+d")
        b = r.get("EFGHI+D+B+C+d")
        ratio = a["rms"] / r["EFGHI+D"]["rms"] if a and r.get("EFGHI+D") else mp.nan
        print(f"  {name:20s} {part:4s} {which:14s} n {r['n']:2d} gap {mp.nstr(r['gap'], 5):11s}"
              + (f" d0/gap {mp.nstr(a['d0'] / r['gap'], 5)} D {mp.nstr(a['D'], 7)} T {mp.nstr(a['T'], 5)} "
                 f"rms {mp.nstr(a['rms'], 2)} ({mp.nstr(ratio, 2)})" if a else "")
              + (f"; +B+C d0/gap {mp.nstr(b['d0'] / r['gap'], 4)}" if b else ""))


def g12(show=True):
    """Per omega 2 record and part, on each node set: d0/gap, D, the E-to-I tail and rms by EFGHI+D+d (and d0/gap by
    EFGHI+D+B+C+d where the nodes allow), and rms(EFGHI+D+d)/rms(EFGHI+D)."""
    recs, (c1, b1) = g12_records()
    mp.mp.dps = 40
    out = g12_fits(recs, c1, b1)
    if show:
        print_g12(out, f"g12: run 103's omega 2 builds (Phi(2); C1 {mp.nstr(c1, 9)}, B1 {mp.nstr(b1, 9)}), EFGHI+D+d per "
                  "node set: d0/gap, D, E-to-I tail beyond K, rms in y, rms ratio to EFGHI+D; d0/gap by EFGHI+D+B+C+d")
    return out


W4_RECORDS = ("he 4 r2xa extra1 P2",)
W4_STORED = {"he 4 r2xa extra1 P2": "4 r2xa extra1"}


def w4(show=True):
    """(after the first push) this run's omega 4 build (BUILD_ROWS) on Phi(4): its rows at the 16 nodes against the
    stored dense record of the same basis (he_2p_pwf_gap_rows.json), then g12's readings on its node sets."""
    import json
    mp.mp.dps = 40
    recs = _records_from(json.load(open(BUILD_ROWS)), W4_RECORDS)
    stored = sh.he_records()
    c1, b1 = lr.constants()
    mp.mp.dps = 40
    same = {}
    for name, rec in recs.items():
        st = stored[W4_STORED[name]]
        assert {p: str(v) for p, v in rec["raw"]["A1 direct"].items() if p in st["a1"]} == {
            p: str(v) for p, v in st["a1"].items() if p in rec["raw"]["A1 direct"]}, "another Phi or delta psi"
        same[name] = max(abs(rec["Y"][p][ks] - st["Y"][p][ks]) for p in ("B", "Q") for ks in sh.KS16)
    out = g12_fits(recs, c1, b1)
    out["same"] = same
    if show:
        for name, d in same.items():
            print(f"w4: {name} against the stored '{W4_STORED[name]}' at the 16 nodes: largest |difference| in k T {mp.nstr(d, 3)}")
        print_g12({k: v for k, v in out.items() if k != "same"}, "w4: this run's omega 4 build on Phi(4), EFGHI+D+d per node "
                  "set: d0/gap, D, E-to-I tail beyond K, rms in y, rms ratio to EFGHI+D; d0/gap by EFGHI+D+B+C+d")
    return out


def step(ra, rb, part):
    """One stored step's d0/Delta gap and its total per Delta gap with EFGHI (A1 on Phi) and EFGHI+d on each window."""
    dg = rb["lim"][part] - ra["lim"][part]
    pts = [(mp.mpf(ks), rb["Y"][part][ks] - ra["Y"][part][ks]) for ks in sh.KS16[1:]]
    dI = sh.trapezoid([(mp.mpf(0), mp.mpf(0))] + [(k, y) for k, y in pts if k <= K])
    out = {"dg": dg, "dI/dg": dI / dg}
    for w in STEP_WINDOWS:
        sel = [(k, k ** mp.mpf("1.5") * y) for k, y in pts if w[0] <= k <= w[1]]
        for f in ("EFGHI", "EFGHI+d"):
            sol, _ = ht.fit(sel, f)
            T = ht.t_beyond(f, sol, K)
            d0 = sol[-1] if f.endswith("+d") else mp.mpf(0)
            out[(f, w)] = {"d0/dg": d0 / dg, "total/dg": (dI - d0 * (K - 1) + T) / dg}
    return out


def steps(parts=("B", "Q"), show=True):
    mp.mp.dps = 40
    recs = sh.he_records()
    out = {}
    for a, b, what in sh.STEPS:
        for part in parts:
            if part not in recs[a]["Y"] or part not in recs[b]["Y"]:
                continue
            out[(a, b, part)] = step(recs[a], recs[b], part)
    if show:
        print("steps: d0/Delta gap and the step's total per Delta gap (below 1e4 plus the fitted tail; EFGHI's with A1 "
              "on Phi, EFGHI+d's with d0 removed from k >= 1) on the window alone and with the rows above it")
        for (a, b, part), r in out.items():
            cells = [f"EFGHI {STEP_WINDOWS[0]} {mp.nstr(r[('EFGHI', STEP_WINDOWS[0])]['total/dg'], 5)}"]
            cells += [f"+d {w}: d0/dg {mp.nstr(r[('EFGHI+d', w)]['d0/dg'], 4)} total/dg "
                      f"{mp.nstr(r[('EFGHI+d', w)]['total/dg'], 4)}" for w in STEP_WINDOWS]
            print(f"  {a} -> {b} {part} (Delta gap {mp.nstr(r['dg'], 3)}): " + "; ".join(cells))
    return out


def main(argv):
    what = argv[1] if len(argv) > 1 else "all"
    if what in ("single", "all"):
        single()
    if what in ("shape", "all"):
        shape()
    if what in ("dfix", "all"):
        dfix()
    if what in ("steps", "all"):
        steps()
    if what in ("qchain", "all"):
        qchain()
    if what in ("g12", "all"):
        g12()
    if what in ("w4", "all") and os.path.exists(BUILD_ROWS):
        w4()
    if what == "build":
        print(build(argv[2], int(argv[3]), int(argv[4]), int(argv[5])) if len(argv) > 5 else build())


if __name__ == "__main__":
    main(sys.argv)
