"""W3c (blind checker), run 99: run 98's tail finding tested in helium. P_ver's 3Pe part of 2³P on rule HE-E1's k grid
(NOTES.md section 115). Blind to the lead (section 0). Estimates on finite bases; nothing is compared with the lead's or
a published value. No integral over k for a value, no value of E_L1, no QED number.

Why. Run 97 (section 113) found that every slow basis step of P_ver's 3Pe part moves I1 below 1e4 by K x (the step's
change of the source gap), K = 1.21 to 1.39e6, and proposed a basis term K_max x gap for rule HE2P-E1. Run 98
(section 114) found on the one-electron model He+(1s) that the same missing piece moves the rows above 1e4 about 25
times more on [1e4, 1e5] than below 1e4, and that through W3c's own tail estimator (rule HE-E1's: y = k^1.5 R fitted on
the P2 nodes of G(12) with k >= 300, integrated beyond K = 1e4; hep_el1_tail.fit and t_beyond) the fitted tail moves 7
to 38 times more than the part below 1e4. It left the helium test to a blind run: "K_total in helium from two 3Pe builds
on the rule's grid". The stored helium records have only 16 nodes (he_2p_ver_lnk.KS), 7 of them in the tail window, and
not G(12)'s.

This file:
  build LADDER OMEGA WORKERS VARIANT   P_ver's 3Pe part alone (he_2p_ver_pe.rows_one with L = "Pe", on
        he_2p_ver_pe_v's variant of chan_for's 3Pe basis) at the 16 stored nodes and the 36 nodes of G(12) (he_el2.weights,
        the strings of every W3c rule's rows); records in he_2p_ver_pe_tail_rows.json under "Pe OMEGA LADDER VARIANT G12".
        At omega 2 a build takes minutes, so the steps of run 97 can be pushed through the tail estimator in helium.
  steps OMEGA      each stored step a -> b on its common nodes: Delta g = c_b - c_a (the gap's fall), Delta Y = Y_b - Y_a
        with Y = k [p_Pe - c_Pe] and each record's own c_Pe (section 113's Y_Pe), and per Delta g: K below 1e4 by G(12)
        (sum of w Delta Y) and by the trapezoid on the 16 nodes (section 113's estimator); K on [1e4, 1e5] by the
        trapezoid on 1e4, 2e4, 3e4, 5e4, 1e5; Delta Y's growth exponent from 1e4 to 1e5; and the fitted tail's change
        Delta T (fit of k^1.5 Delta Y; the estimator is linear in the rows and a step leaves the large-k constants alone)
        with the forms EFGHI, EGHI, EFGH on the windows (300, 1e4), (700, 1e4), (300, 8100) of G(12)'s P2 nodes, and the
        same fit on the 16 nodes in the window ("proxy", which the stored omega 4 records allow).
  model            the same table on run 98's model (hyd_ver_gap.VRows: He+(1s) on helium-shaped bases), whose rows are
        computed here at the same nodes: tests whether the proxy reproduces the estimator on G(12) where both can be had.
  stored           the proxy table (no G(12)) for the stored omega 4 steps of he_2p_ver_lnk_rows.json and
        he_2p_ver_pe_v_rows.json.
  shape            per stored node, helium's omega 4 bottom steps' Delta Y/Delta g over the model's bottom piece's.
  channels         the same step in the ³Pᵉ and ³Dᵉ parts at omega 2 (stored 16-node records and this file's).
  projde LADDER OMEGA VARIANT ...   c_De, the ³Dᵉ source's projection on chan_for's ³Dᵉ basis plus a variant's sets (S and
        b only, no H_B: minutes at omega 4), for the ³Dᵉ gap c_De(Phi) - c_De (he_2p_ver_pe_v.exact_c gives c_De(Phi)).
  build_de LADDER OMEGA WORKERS VARIANT   P_ver's ³Dᵉ part alone on such a basis (OnlyDe swaps chan_for for one
        he_2p_ver_pe.rows_one call with L = "De", as he_2p_ver_pe_v.OnlyPe does for ³Pᵉ), at the same 52 nodes; record
        "De OMEGA LADDER VARIANT G12". At omega 4 this is a DGX Spark job (task W3c3).

Nothing imports this file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe_tail.py build LADDER OMEGA WORKERS VARIANT
      python helium/checks/w3c/he_2p_ver_pe_tail.py steps [OMEGA]
      python helium/checks/w3c/he_2p_ver_pe_tail.py model
      python helium/checks/w3c/he_2p_ver_pe_tail.py stored
      python helium/checks/w3c/he_2p_ver_pe_tail.py shape
      python helium/checks/w3c/he_2p_ver_pe_tail.py channels    (one step in ³Pᵉ and ³Dᵉ at omega 2)
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe_tail.py projde LADDER OMEGA VARIANT [VARIANT ...]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_ver_pe_tail.py build_de LADDER OMEGA WORKERS VARIANT
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_2p_ver_lnk as vl  # noqa: E402  (imports he_2p_verk, which sets the paths)

OUT = os.path.join(HERE, "he_2p_ver_pe_tail_rows.json")
KMAX = 10000
ABOVE = ("10000", "20000", "30000", "50000", "100000")
FORMS = ("EFGHI", "EGHI", "EFGH")
WINDOWS = ((300, 10000), (700, 10000), (300, 8100))
# the steps read by `steps` at omega 2 (a -> b, by variant on r2x and r2xa); others are read if both records exist
STEPS2 = (("r2x base", "r2xa base"), ("r2xa base", "r2xa extra1"), ("r2xa base", "r2xa set:5,3/5@2"),
          ("r2xa extra1", "r2xa extra1+set:5,3/5@2"), ("r2xa set:5,3/5@2", "r2xa extra1+set:5,3/5@2"),
          ("r2xa base", "r2xq base"), ("r2x base", "r2x extra1"), ("r2x base", "r2x set:5,3/5@2"))


def g12():
    """{k string: (panel, weight)} of G(12) (he_el2.weights: the 45-digit strings of every W3c rule's rows)."""
    import he_el2
    return he_el2.weights()


def nodes_all():
    """The 16 stored nodes and G(12)'s 36, as strings, in increasing k."""
    ks = set(vl.KS) | set(g12())
    with mp.workdps(50):
        return sorted(ks, key=mp.mpf)


def key_of(omega, ladder, variant):
    return f"Pe {omega} {ladder} {variant} G12"


def store(key, r):
    """Add one record to OUT under a lock (builds may finish together)."""
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_ver_pe_tail_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
        allr[key] = r
        tmp = f"{OUT}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(allr, fh, indent=1)
        os.replace(tmp, OUT)


def build(ladder, omega, workers, variant, ks=None):
    import he_2p_channels as C
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_v as vpv
    extra, adds = vpv.parse(variant)
    vpe.install()
    ks = nodes_all() if ks is None else ks
    print(f"W3c run 99: P_ver's ³Pᵉ part of 2³P on channel ladder {ladder} at omega {omega}, variant {variant} of "
          f"chan_for's ³Pᵉ basis, at {len(ks)} nodes (the 16 stored and G(12)'s 36; NOTES.md section 115). Estimates.",
          flush=True)
    with vpv.OnlyPe(adds):
        r = vpe.rows_one(omega, ladder, workers, "Pe", ks, extra=extra)
    assert C.chan_for is vpv.ORIGINAL
    r.update({"variant": variant, "chan": "Pe", "grid": "KS+G12"})
    store(key_of(omega, ladder, variant), r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


# ---------------------------------------------------------------- the step table, for any rows {k string: Y}

def trapezoid(pts):
    return mp.fsum((k1 - k0) * (y0 + y1) / 2 for (k0, y0), (k1, y1) in zip(pts, pts[1:]))


def step_table(dy, dg, have_g12=True, forms=FORMS, windows=WINDOWS):
    """dy: {k string: Delta Y} on (at least) the 16 nodes, and on G(12) if have_g12; dg: the gap's fall. Returns a dict
    of the step's integrals and their ratios to dg (K's)."""
    import hep_el1_tail as ht
    out = {"dg": dg}
    pts16 = [(mp.mpf(0), mp.mpf(0))] + [(mp.mpf(k), dy[k]) for k in vl.KS[1:]]
    out["trap16"] = trapezoid([(k, y) for k, y in pts16 if k <= KMAX])
    out["above"] = trapezoid([(mp.mpf(k), dy[k]) for k in ABOVE])
    out["growth"] = mp.log(dy["100000"] / dy["10000"]) / mp.log(10) if dy["10000"] * dy["100000"] > 0 else None
    out["dY 1e4/dg"], out["dY 1e5/dg"] = dy["10000"] / dg, dy["100000"] / dg
    K = mp.mpf(KMAX)
    if have_g12:
        W = g12()
        out["g12"] = mp.fsum(w * dy[k] for k, (_, w) in W.items())
        p2 = sorted((mp.mpf(k), k) for k, (panel, _) in W.items() if panel == "P2")
    for win in windows:
        for form in forms:
            sel16 = [(k, k ** mp.mpf("1.5") * dy[s]) for k, s in ((mp.mpf(s), s) for s in vl.KS)
                     if win[0] <= k <= win[1]]
            if len(sel16) >= len(ht.NAMES[form]):
                sol, _ = ht.fit(sel16, form)
                out[("proxy", win, form)] = ht.t_beyond(form, sol, K)
            if have_g12:
                sel = [(k, k ** mp.mpf("1.5") * dy[s]) for k, s in p2 if win[0] <= k <= win[1]]
                sol, _ = ht.fit(sel, form)
                out[("g12", win, form)] = ht.t_beyond(form, sol, K)
    return out


def _nstr(x, n=4):
    return "-" if x is None else mp.nstr(x, n)


def print_step(name, t, have_g12=True):
    dg = t["dg"]
    head = (f"  {name}: Delta g {_nstr(dg, 5)}; K below 1e4 "
            + (f"G(12) {_nstr(t['g12'] / dg)}, " if have_g12 else "")
            + f"trapezoid {_nstr(t['trap16'] / dg)}; K on [1e4, 1e5] {_nstr(t['above'] / dg)} "
            f"({_nstr(t['above'] / (t['g12'] if have_g12 else t['trap16']), 3)} x below); Delta Y/Delta g at 1e4 "
            f"{_nstr(t['dY 1e4/dg'])}, at 1e5 {_nstr(t['dY 1e5/dg'])}, growth k^{_nstr(t['growth'], 3)}")
    print(head, flush=True)
    below = t["g12"] if have_g12 else t["trap16"]
    for win in WINDOWS:
        line = f"    window {win}:"
        for form in FORMS:
            parts = []
            if have_g12:
                dT = t[("g12", win, form)]
                parts.append(f"tail {_nstr(dT / dg)} total {_nstr((below + dT) / dg)}")
            if ("proxy", win, form) in t:
                dP = t[("proxy", win, form)]
                parts.append(f"proxy tail {_nstr(dP / dg)}")
            line += f"  {form}: " + ", ".join(parts)
        print(line, flush=True)


# ---------------------------------------------------------------- helium records

def _Y(r, L="Pe"):
    c = mp.mpf(r["c_L"][L])
    return {e["k"]: mp.mpf(e["k"]) * (mp.mpf(e[L]) - c) for e in r["rows"] if L in e}


def _dy(ra, rb, L="Pe"):
    assert ra["E"] == rb["E"] and ra["<P^2>"] == rb["<P^2>"] and ra["<H_B>"] == rb["<H_B>"], "another Phi"
    ya, yb = _Y(ra, L), _Y(rb, L)
    return {k: yb[k] - ya[k] for k in ya if k in yb}, mp.mpf(rb["c_L"][L]) - mp.mpf(ra["c_L"][L])


# run 99: the same step in both channels at omega 2 (record keys of OUT or of he_2p_ver_lnk_rows.json, channel)
CHANNEL_STEPS2 = (("2 r2x", "Pe 2 r2x set:5,3/5@2 G12", "Pe"), ("2 r2x", "De 2 r2x set:5,3/5@2 G12", "De"),
                  ("2 r2x", "2 r2x extra1", "Pe"), ("2 r2x", "2 r2x extra1", "De"))


def channel_steps(wanted=CHANNEL_STEPS2):
    """Each (a, b, L) whose two records exist: step_table of channel L's Delta Y on their common nodes (G(12) parts
    only if both have G(12)'s nodes)."""
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    plain = json.load(open(vl.OUT))
    out = {}
    for a, b, L in wanted:
        ra, rb = (allr.get(x) or plain.get(x) for x in (a, b))
        if ra is None or rb is None or L not in ra["c_L"] or L not in rb["c_L"]:
            continue
        dy, dg = _dy(ra, rb, L)
        out[(a, b, L)] = step_table(dy, dg, set(g12()) <= set(dy))
    return out


def print_channel_steps():
    print("W3c run 99: one basis step in the ³Pᵉ and ³Dᵉ parts of P_ver at omega 2 (NOTES.md section 115); per Delta g "
          "of each channel; Y_L = k [p_L - c_L] with each record's own c_L. Estimates on finite bases.", flush=True)
    for (a, b, L), t in channel_steps().items():
        print_step(f"{L}: {a} -> {b}", t, have_g12=("g12" in t))


def steps(omega=2, wanted=STEPS2):
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    out = {}
    for a, b in wanted:
        ka, kb = f"Pe {omega} {a} G12", f"Pe {omega} {b} G12"
        if ka in allr and kb in allr:
            dy, dg = _dy(allr[ka], allr[kb])
            out[(a, b)] = step_table(dy, dg, True)
    return out


def check_against_stored(omega=2):
    """Each G12 record against the stored 16-node record of the same basis (he_2p_ver_lnk_rows.json or
    he_2p_ver_pe_v_rows.json), where one exists: c_Pe and the largest change of Y_Pe on the 16 nodes."""
    mp.mp.dps = 40
    allr = json.load(open(OUT)) if os.path.exists(OUT) else {}
    plain = json.load(open(vl.OUT))
    import he_2p_ver_pe_v as vpv
    mine = json.load(open(vpv.OUT)) if os.path.exists(vpv.OUT) else {}
    out = {}
    for key, r in allr.items():
        if r.get("chan") != "Pe" or r["omega"] != omega:
            continue
        _, om, lad, var, _ = key.split(" ")
        n, adds = vpv.parse(var)
        pk = f"{om} {lad}" + (f" extra{n}" if n else "") if not adds else None
        other = plain.get(pk) if pk else mine.get(f"Pe {om} {lad} {var}")
        if other is None or "Pe" not in other.get("c_L", {}):
            continue
        dy, dg = _dy(other, r)
        out[key] = (dg, max(abs(v) for v in dy.values()))
    return out


def print_steps(omega=2):
    print(f"W3c run 99: P_ver's ³Pᵉ part of 2³P at omega {omega}, basis steps on the 16 stored nodes and G(12)'s 36 "
          "(NOTES.md section 115); Y_Pe = k [p_Pe - c_Pe] with each record's own c_Pe; per Delta g (the gap's fall): K "
          "below 1e4, K on [1e4, 1e5], and W3c's tail estimator's change (hep_el1_tail: fit of k^1.5 Delta Y on the "
          "window's P2 nodes, integrated beyond 1e4) and the total's K; 'proxy' is the same fit on the 16 nodes. "
          "Estimates on finite bases.", flush=True)
    for key, (dg, mx) in check_against_stored(omega).items():
        print(f"  check: {key} against the stored 16-node record of its basis: c_Pe differs by {_nstr(dg, 3)}, Y_Pe by "
              f"at most {_nstr(mx, 3)} on the 16 nodes", flush=True)
    for (a, b), t in steps(omega).items():
        print_step(f"{a} -> {b}", t)


# ---------------------------------------------------------------- the one-electron model (run 98)

MODEL_SPECS = {"r2x": ("r2x",), "r2xa": ("r2xa",), "r2xa core7": ("r2xa", 7), "r2xa +5@5": ("r2xa", 6, (("5", 5),)),
               "L240": ("L240",)}
MODEL_STEPS = (("r2x", "r2xa"), ("r2xa", "r2xa core7"), ("r2xa", "r2xa +5@5"), ("r2xa", "L240"), ("r2xa +5@5", "L240"))


def model():
    """Run 98's model at the 16 nodes and G(12)'s: per step, the same table (Delta g = the model's gap's fall)."""
    import hyd_ver_gap as hv
    mp.mp.dps = 40
    ks = nodes_all()
    ys, gaps = {}, {}
    for nm, sp_ in MODEL_SPECS.items():
        R = hv.VRows(hv.basis(*sp_))
        ys[nm] = {k: mp.mpf(R.y(k).mid().str(40, radius=False)) if k != "0" else mp.mpf(0) for k in ks}
        gaps[nm] = mp.mpf(R.gap.mid().str(40, radius=False))
    out = {}
    for a, b in MODEL_STEPS:
        dy = {k: ys[b][k] - ys[a][k] for k in ks}
        out[(a, b)] = step_table(dy, gaps[a] - gaps[b], True)
    return out


def print_model():
    print("W3c run 99: run 98's model He+(1s) (hyd_ver_gap.VRows) at the 16 stored nodes and G(12)'s 36: the same table "
          "as `steps` (NOTES.md section 115). One electron only. Estimates on finite bases.", flush=True)
    for (a, b), t in model().items():
        print_step(f"{a} -> {b}", t)


# ---------------------------------------------------------------- the stored omega 4 records (16 nodes only)

STORED4 = (("4 r2x", "4 r2xa"), ("4 r2xa", "4 r2xq"), ("4 r2xa", "4 r2xa extra1"), ("4 r2x", "4 r2x extra1"),
           ("4 r2xa", "Pe 4 r2xa top:3/5,2"), ("4 r2xa", "Pe 4 r2xa set:5,3/5@4"),
           ("4 r2xa extra1", "Pe 4 r2xa extra1+set:5,3/5@4"), ("Pe 4 r2xa set:5,3/5@4", "Pe 4 r2xa extra1+set:5,3/5@4"),
           ("2 r2x", "2 r2xa"), ("2 r2xa", "2 r2xa extra1"), ("2 r2xa", "2 r2xq"),
           ("4 r2x", "4 r2xx"), ("4 r2xa", "4 r2xxa"), ("4 r2xa", "4 r2xlo"), ("4 r2x", "4 halfx"))


def stored(wanted=STORED4):
    import he_2p_ver_pe_v as vpv
    mp.mp.dps = 40
    plain = json.load(open(vl.OUT))
    mine = json.load(open(vpv.OUT)) if os.path.exists(vpv.OUT) else {}
    out = {}
    for a, b in wanted:
        ra, rb = (mine[x] if x in mine else plain.get(x) for x in (a, b))
        if ra is None or rb is None or "Pe" not in ra["c_L"] or "Pe" not in rb["c_L"]:
            continue
        dy, dg = _dy(ra, rb)
        out[(a, b)] = step_table(dy, dg, False)
    return out


def print_stored():
    print("W3c run 99: the stored records of P_ver's ³Pᵉ part (he_2p_ver_lnk_rows.json, he_2p_ver_pe_v_rows.json; 16 "
          "nodes): per Delta g, K below 1e4 (trapezoid), K on [1e4, 1e5], Delta Y's growth, and the proxy tail (the "
          "estimator's fit on the 16 nodes in the window; NOTES.md section 115). Estimates on finite bases.", flush=True)
    for (a, b), t in stored().items():
        print_step(f"{a} -> {b}", t, have_g12=False)


def shape(wanted=STORED4[:7]):
    """Per node k >= 1 of the 16: helium's Delta Y/Delta g for the stored omega 4 bottom steps over the model's for its
    bottom piece (r2xa -> r2xa +5@5, run 98), and the same ratio for K below 1e4 (trapezoid)."""
    import hyd_ver_gap as hv
    mp.mp.dps = 40
    ys, gaps = {}, {}
    for nm in ("r2xa", "r2xa +5@5"):
        R = hv.VRows(hv.basis(*MODEL_SPECS[nm]))
        ys[nm] = {k: mp.mpf(R.y(k).mid().str(40, radius=False)) if k != "0" else mp.mpf(0) for k in vl.KS}
        gaps[nm] = mp.mpf(R.gap.mid().str(40, radius=False))
    dgm = gaps["r2xa"] - gaps["r2xa +5@5"]
    mdy = {k: (ys["r2xa +5@5"][k] - ys["r2xa"][k]) / dgm for k in vl.KS}
    mtrap = trapezoid([(mp.mpf(k), mdy[k]) for k in vl.KS if mp.mpf(k) <= KMAX])
    import he_2p_ver_pe_v as vpv
    plain = json.load(open(vl.OUT))
    mine = json.load(open(vpv.OUT)) if os.path.exists(vpv.OUT) else {}
    out = {}
    for a, b in wanted:
        ra, rb = (mine[x] if x in mine else plain.get(x) for x in (a, b))
        dy, dg = _dy(ra, rb)
        trap = trapezoid([(mp.mpf(k), dy[k] / dg) for k in vl.KS if mp.mpf(k) <= KMAX])
        out[(a, b)] = {"K ratio": trap / mtrap, "nodes": [(k, dy[k] / dg / mdy[k]) for k in vl.KS[1:]]}
    return out


def print_shape():
    print("W3c run 99: shape of helium's omega 4 bottom steps of P_ver's ³Pᵉ part against run 98's model: per node, "
          "(Delta Y/Delta g in helium) / (Delta Y/Delta g of the model's bottom piece r2xa -> r2xa +5@5), and the same "
          "ratio of K below 1e4 (trapezoid on the 16 nodes). Estimates on finite bases.", flush=True)
    for (a, b), d in shape().items():
        print(f"  {a} -> {b}: K ratio {_nstr(d['K ratio'])}; per node " + "; ".join(
            f"{mp.nstr(mp.mpf(k), 6)}: {_nstr(q, 4)}" for k, q in d["nodes"]), flush=True)


def de_basis(p_omega, sets, extra, steep, adds, others=("3/5", "2")):
    """chan_for's ³Dᵉ basis (the original function's, function by function) plus the variant's sets (set:A,B@D only),
    in order."""
    import he_2p_channels as C
    import he_2p_ver_pe_v as vpv
    basis = list(vpv.ORIGINAL(p_omega, sets, extra, steep=steep, others=tuple(others))["De"])
    for kind, arg in adds:
        if kind != "set":
            raise SystemExit("³Dᵉ variants: base, extraN, set:A,B@D")
        pair, deg = arg
        basis += C.channel_basis("De", p_omega + extra if deg is None else deg, [pair])
    return basis


class OnlyDe:
    """Within the block he_2p_channels.chan_for returns {"De": de_basis(...)} for this variant's sets (he_2p_ver_pe_v's
    OnlyPe for the ³Dᵉ channel); the original is put back afterwards, also on an error."""

    def __init__(self, adds):
        self.adds = adds

    def __enter__(self):
        import he_2p_channels as C
        adds = self.adds

        def chan_for_de(p_omega, sets, extra=0, steep=(), others=("3/5", "2")):
            return {"De": de_basis(p_omega, sets, extra, steep, adds, others)}
        C.chan_for = chan_for_de
        return self

    def __exit__(self, *exc):
        import he_2p_channels as C
        import he_2p_ver_pe_v as vpv
        C.chan_for = vpv.ORIGINAL
        return False


def build_de(ladder, omega, workers, variant, ks=None):
    """P_ver's ³Dᵉ part alone (he_2p_ver_pe.rows_one with L = "De", as `he_2p_ver_pe.py drows`) on chan_for's ³Dᵉ basis
    plus the variant's sets, at the 16 stored nodes and G(12)'s 36; record "De OMEGA LADDER VARIANT G12" in OUT. For the
    DGX Spark (task W3c3): at omega 4 the ³Dᵉ part needs hours of H_B elements."""
    import he_2p_channels as C
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_v as vpv
    extra, adds = vpv.parse(variant)
    vpe.install()
    ks = nodes_all() if ks is None else ks
    print(f"W3c run 99: P_ver's ³Dᵉ part of 2³P on channel ladder {ladder} at omega {omega}, variant {variant} of "
          f"chan_for's ³Dᵉ basis, at {len(ks)} nodes (NOTES.md section 115). Estimates.", flush=True)
    with OnlyDe(adds):
        r = vpe.rows_one(omega, ladder, workers, "De", ks, extra=extra)
    assert C.chan_for is vpv.ORIGINAL
    r.update({"variant": variant, "chan": "De", "grid": "KS+G12" if len(ks) == 52 else f"{len(ks)} nodes"})
    store(f"De {omega} {ladder} {variant} G12" if len(ks) == 52 else f"De {omega} {ladder} {variant}", r)
    print({k: v for k, v in r.items() if k != "rows"}, flush=True)
    return r


def proj_de(ladder, omega, variants, prec=None):
    """c_De = W_De b^T S^-1 b/(2N), the projection of the ³Dᵉ velocity source on chan_for's ³Dᵉ basis (variants base,
    extraN, set:A,B@D, joined by '+'), from the exact S and b alone (he_2p_channels.channel_matrices and source_matrix, as
    he_2p_verk.channel_data builds them for P_ver) and an approximate solve at he_2p_verk.PREC bits, as rows_one; no
    H_B. he_2p_ver_pe_v.proj's route for ³Pᵉ, run 97. Returns {variant: (size, c_De, seconds)}."""
    import time
    import flint
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_v as vpv
    vpe.install()
    vk = vl.vk
    prec = vk.PREC if prec is None else prec
    mp.mp.dps = vk.ea.DPS
    st = vk.dp.State(omega)
    X = (st.vec.V[1], st.vec.V[2])
    N = vk.hv.vec_dot(X, X)
    xq = flint.fmpq_mat([[x] for x in st.xq])
    steep = pw.LADDERS[ladder]
    out = {}
    for variant in variants:
        t0 = time.time()
        extra, adds = vpv.parse(variant)
        basis = de_basis(omega, vk.ver.SETS, extra, steep, adds)
        _, S = C.channel_matrices("De", basis)
        b = C.source_matrix("De", basis, st.basis, "vel") * xq
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            ba = flint.arb_mat(b)
            z = flint.arb_mat(S).solve(ba, algorithm="approx")
            c = flint.arb(C.WEIGHTS["De"]) * (ba.transpose() * z)[0, 0] / (2 * vk._a(N))
            out[variant] = (len(basis), mp.mpf(c.mid().str(30, radius=False)), round(time.time() - t0))
        finally:
            flint.ctx.prec = old
        print(f"  ³Dᵉ {omega} {ladder} {variant}: {out[variant][0]} functions, c_De {mp.nstr(out[variant][1], 22)} "
              f"({out[variant][2]} s)", flush=True)
    return out


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    cmd = argv[0]
    if cmd == "build":
        build(argv[1], int(argv[2]), int(argv[3]), argv[4])
    elif cmd == "steps":
        print_steps(int(argv[1]) if len(argv) > 1 else 2)
    elif cmd == "model":
        print_model()
    elif cmd == "stored":
        print_stored()
    elif cmd == "shape":
        print_shape()
    elif cmd == "channels":
        print_channel_steps()
    elif cmd == "build_de":
        build_de(argv[1], int(argv[2]), int(argv[3]), argv[4])
    elif cmd == "projde":
        print(f"W3c run 99: the ³Dᵉ source's projection c_De on chan_for's ³Dᵉ basis at omega {argv[2]} on {argv[1]} "
              "(no H_B; NOTES.md section 115). Exact S and b, approximate solve. Estimates on finite bases.", flush=True)
        proj_de(argv[1], int(argv[2]), argv[3:])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
