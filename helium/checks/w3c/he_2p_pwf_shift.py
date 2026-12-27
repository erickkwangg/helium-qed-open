"""W3c (blind checker), run 103: is P_pwf's basis gap for 2³P an offset of the rows on rule HE-E1's tail window?
(helium/checks/w3c/NOTES.md section 119). Blind to the lead (section 0). Every number is an estimate on a finite basis;
nothing is compared with the lead's or a published value. No integral over k for a value, no value of E_L1, no QED
number.

Why. Run 102 (section 118) found on run 86's one-electron ladder model that an offset g of P_pwf's rows on the tail
window moves rule HE-E1's estimate (y = k^1.5 R fitted on G(12)'s P2 nodes in (300, 1e4), A1 computed on Phi) by
16.5 g K with EFGHI, as an error -g in A1 does, and that rule HE-E3's fitted offset (EFGHI+d: y = ... + d0 k^1.5,
d0 removed below K from k >= 1 and left out of the tail) removes it; whether a gap sits on the window was set by the
electron whose part is missing (the model's diffuse 2p from k ~ 30 on, its compact 1s beyond k ~ 1e9). Its proposal 3:
test in helium first, by d0 of an EFGHI+d fit of a stored P_pwf step's Delta Y against the step's Delta gap (model 1.00
on the window, under 0.03 beyond).

Data. The stored dense omega 4 records of P_pwf for 2³P (he_2p_pwf_gap_rows.json, W3c runs 81 to 90: T_d in forms (B)
and (A) and T_Q, P_pwf = T_d + T_Q, the full rows with the 2³S pole; and he_2p_pwf_ps_rows' r2 and half, run 80, T_d
only, with the same Phi and delta psi: their 'A1 direct' agree) hold 16 nodes, 0, 1, 10, 100, 200, 300, 500, 1e3, 2e3,
3e3, 5e3, 1e4, 2e4, 3e4, 5e4, 1e5: 7 of them in the window (300, 1e4), and not G(12)'s P2 nodes. Y = k T; each
record's 'limit' is the basis's lim k T, so a step's Delta gap is the change of that limit (A1 on Phi cancels).

  model   the 16-node proxy tested where both can be had: run 102's model (hyd_pl1_ladder.GRows' dphi part) at the
          16-node points of the windows, its steps' d0 / Delta gap and fitted tails by the proxy (the same fits on those
          points) against G(12)'s 8 P2 nodes (hyd_pwf_tail.State.step, stored rows); model rows stored in ROWS.
  steps   helium: each stored step a -> b, per part (B, A, Q and P_pwf = B + Q): Delta gap; Delta Y / Delta gap at the
          nodes; K_off = Delta I below 1e4 (trapezoid on the 16 nodes, as section 113's estimator) / Delta gap; d0 /
          Delta gap by EFGHI+d and EFGH+d on the window's 7 points; and the step's total (below 1e4 plus the fitted
          tail) per Delta gap three ways: A1 on Phi with EFGHI ("exact"), the basis's own limit with EFGHI ("own"), and
          the fitted offset with EFGHI+d ("fitted").

Nothing imports this file but its test, so it is not in rule HE2P-E3's import closure; no existing file changes.

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_shift.py [all | model [WORKERS] | steps | ver | s2 | g12]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_2p_pwf_shift.py build LADDER OMEGA WORKERS [extraN]
  ver     P_ver's stored G(12) steps (runs 99 to 101) under the fitted offset: A = total/below with EFGHI and EFGHI+d.
  s2      2³S: rule HE-E1's basis steps (run 33's stored rows on G(12)) by part, with d0 and both forms.
  build   after the first push: P_pwf at the 16 nodes and G(12)'s 8 P2 nodes (he_2p_pwf.rows), stored in ROWS;
  g12     the proxy against G(12) in helium on those builds (omega 2, r2xa at extra 0 and 1).
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import hep_el1_tail as ht  # noqa: E402

ROWS = os.path.join(HERE, "he_2p_pwf_shift_rows.json")
GAP = os.path.join(HERE, "he_2p_pwf_gap_rows.json")
PS = os.path.join(HERE, "he_2p_pwf_ps_rows")
K = ht.K
KS16 = ("0", "1", "10", "100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000", "30000",
        "50000", "100000")
# proxy windows on the 16 nodes: rule HE-E1's (300, 1e4) has 7 points; the wider ones reach below rule HE-E1's 300
PROXY_WINDOWS = ((300, 10000), (200, 10000), (100, 10000))
G12_WINDOW = (300, 10000)
MODEL_KS = ("100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000")
PARTS = ("B", "A", "Q", "B+Q")
# helium steps a -> b (record names; "4 r2" and "4 half" are he_2p_pwf_ps_rows' dense records, T_d only)
STEPS = (("4 r2", "4 half", "density everywhere"),
         ("4 r2", "4 r2a", "bottom half-steps 15, 30, 60"),
         ("4 r2a", "4 r2lo", "bottom half-steps 120, 240, 480"),
         ("4 r2a", "4 r2xa", "top 5120 to 40960"),
         ("4 r2xa", "4 r2xq", "second bottom step 12 to 70"),
         ("4 r2xq", "4 r2xq5", "below the bottom: 5"),
         ("4 r2xq", "4 r2xql", "below the bottom: 5/4, 5/2, 5"),
         ("4 r2xa", "4 r2xxa", "top 81920 to 655360"),
         ("4 r2xx", "4 r2xxa", "bottom half-steps on the long ladder"),
         ("4 r2xa", "4 r2xa extra1", "extra power 0 -> 1"),
         ("4 r2xa extra1", "4 r2xa extra2", "extra 1 -> 2"),
         ("4 r2xa extra2", "4 r2xa extra3", "extra 2 -> 3"),
         ("4 r2xa extra3", "4 r2xa extra4", "extra 3 -> 4"),
         ("4 r2xq", "4 r2xq extra1", "extra 0 -> 1 on r2xq"))


# ------------------------------------------------------------------------------------------------- the estimator parts

def trapezoid(pts):
    return mp.fsum((k1 - k0) * (y0 + y1) / 2 for (k0, y0), (k1, y1) in zip(pts, pts[1:]))


def fits(pts, windows):
    """pts: [(k, Delta Y)]. {(form, window): (tail beyond K, d0)} with rule HE-E1's fit of y = k^1.5 Delta Y on the
    window's points (hep_el1_tail.fit and t_beyond; a +d form's offset is not tail)."""
    out = {}
    for w in windows:
        sel = [(k, k ** mp.mpf("1.5") * y) for k, y in pts if w[0] <= k <= w[1]]
        for f in ("EFGHI", "EGHI", "EFGH", "EFGHI+d", "EFGH+d"):
            if len(sel) <= len(ht.FORMS[f](mp.mpf(2), mp.sqrt(2), mp.log(2))):
                continue        # no fit with fewer points than terms plus one
            sol, _ = ht.fit(sel, f)
            out[(f, w)] = (ht.t_beyond(f, sol, K), sol[-1] if f.endswith("+d") else mp.mpf(0))
    return out


def unit_tails(ks, windows):
    """T1 per (form, window): the fitted tail of a unit offset of k P (y = k^1.5) on these nodes."""
    return {fw: v[0] for fw, v in fits([(mp.mpf(k), mp.mpf(1)) for k in ks], windows).items()}


def totals(dI, dg, ft, T1, form="EFGHI"):
    """The step's total per Delta gap three ways, on each window that has the fits (see the docstring)."""
    out = {}
    for (f, w), (T, _) in ft.items():
        if f != form:
            continue
        out[("exact", w)] = (dI + T) / dg
        out[("own", w)] = (dI - dg * K + T - dg * T1[(f, w)]) / dg
        if (form + "+d", w) in ft:
            Td, d0 = ft[(form + "+d", w)]
            out[("fitted", w)] = (dI - d0 * (K - 1) + Td) / dg
    return out


# ------------------------------------------------------------------------------------------------------------ helium

def he_records():
    """{name: {"a1": {...}, "lim": {part: mpf}, "Y": {part: {k: mpf}}, "functions": ...}} for the dense omega 4
    records on one Phi and one delta psi."""
    mp.mp.dps = 40
    out = {}
    for key, r in json.load(open(GAP)).items():
        if [e["k"] for e in r["rows"]] != list(KS16):
            continue
        out[key] = {"a1": {p: r["A1 direct"][p] for p in ("P2", "Q", "<Q>", "B", "A")},
                    "lim": {p: mp.mpf(v) for p, v in r["limit"].items()},
                    "Y": {p: {e["k"]: mp.mpf(e["k"]) * mp.mpf(e[p]) for e in r["rows"]} for p in ("B", "A", "Q")},
                    "functions": r["channels"]}
    for fn, key in (("r2_w4_dense.json", "4 r2"), ("half_w4_dense.json", "4 half")):
        r = json.load(open(os.path.join(PS, fn)))
        assert [e["k"] for e in r["rows"]] == list(KS16) and r["omega"] == 4
        a = r["A1 direct"]
        out[key] = {"a1": {"P2": a["P2"], "Q": a["Q"], "<Q>": a["<Q>"], "B": a["B0"], "A": a["A0"]},
                    "lim": {"B": mp.mpf(r["limit"]["B0"]), "A": mp.mpf(r["limit"]["A0"])},
                    "Y": {p: {e["k"]: mp.mpf(e["k"]) * mp.mpf(e[p + "0"]) for e in r["rows"]} for p in ("B", "A")},
                    "functions": r["channels"]}
    for rec in out.values():
        if "Q" in rec["Y"]:
            rec["lim"]["B+Q"] = rec["lim"]["B"] + rec["lim"]["Q"]
            rec["Y"]["B+Q"] = {k: rec["Y"]["B"][k] + rec["Y"]["Q"][k] for k in KS16}
    return out


def he_step(ra, rb, part, windows=PROXY_WINDOWS):
    """One helium step's numbers for one part, or None if a record lacks the part."""
    assert ra["a1"] == rb["a1"], "another Phi or delta psi"
    if part not in ra["Y"] or part not in rb["Y"]:
        return None
    dg = rb["lim"][part] - ra["lim"][part]
    dY = {k: rb["Y"][part][k] - ra["Y"][part][k] for k in KS16}
    pts = [(mp.mpf(k), dY[k]) for k in KS16[1:]]
    dI = trapezoid([(mp.mpf(0), mp.mpf(0))] + [(k, y) for k, y in pts if k <= K])
    ft = fits(pts, windows)
    T1 = unit_tails(KS16[1:], windows)
    return {"dg": dg, "dY": dY, "dI": dI, "fits": ft, "totals": totals(dI, dg, ft, T1), "T1": T1}


def print_steps():
    with mp.workdps(40):
        recs = he_records()
        T1 = unit_tails(KS16[1:], PROXY_WINDOWS)
        print("## Helium 2³P, P_pwf at omega 4 on the stored dense records (16 nodes; estimates on finite bases)")
        print("Proxy: rule HE-E1's fits on the 16 nodes in a window; (300, 1e4) has 7 points: "
              + ", ".join(k for k in KS16 if 300 <= int(k) <= 10000))
        print("Unit offset y = k^1.5 by the proxy, its fitted tail T1 beyond 1e4 (EFGHI, EGHI, EFGH): "
              + "; ".join(f"{w}: " + ", ".join(mp.nstr(T1[(f, w)], 6) for f in ("EFGHI", "EGHI", "EFGH"))
                          for w in PROXY_WINDOWS))
        print("Records (channel sizes S, Pe, De; lim k T - A1 on Phi by part, the gap):")
        for name in sorted(recs, key=lambda s: (len(s), s)):
            r = recs[name]
            a1 = {p: mp.mpf(r["a1"][p]) for p in ("B", "A", "Q")}
            gaps = ", ".join(f"{p} {mp.nstr(r['lim'][p] - a1[p], 4)}" for p in ("B", "A", "Q") if p in r["lim"])
            fn = r["functions"]
            print(f"  {name:16s} {fn.get('S', fn.get('0', ''))!s:>5}/{fn.get('Pe', '')!s:>4}/{fn.get('De', fn.get('p', ''))!s:>5}"
                  f"  gap {gaps}")
        print("\nSteps a -> b, per part: Delta gap; Delta Y/Delta gap at k = 10, 100, 1e3, 1e4, 1e5; K_off = Delta I below "
              "1e4 (trapezoid) / Delta gap; d0/Delta gap by EFGHI+d and EFGH+d on (300, 1e4) [(200, 1e4), (100, 1e4)]; "
              "the total per Delta gap with EFGHI on (300, 1e4): A1 on Phi, own limit, fitted offset (EFGHI+d)")
        out = {}
        for a, b, what in STEPS:
            print(f"  {a} -> {b} ({what}):")
            for part in PARTS:
                s = he_step(recs[a], recs[b], part)
                if s is None:
                    continue
                out[(a, b, part)] = s
                dg, ft, tot = s["dg"], s["fits"], s["totals"]
                shp = " ".join(mp.nstr(s["dY"][k] / dg, 3) for k in ("10", "100", "1000", "10000", "100000"))
                w0 = PROXY_WINDOWS[0]
                d0s = ", ".join(mp.nstr(ft[(f, w0)][1] / dg, 4) for f in ("EFGHI+d", "EFGH+d"))
                d0w = ", ".join(mp.nstr(ft[("EFGHI+d", w)][1] / dg, 3) for w in PROXY_WINDOWS[1:])
                print(f"    {part:4s} Delta gap {mp.nstr(dg, 4):>11s}  shape {shp:40s}  K_off {mp.nstr(s['dI'] / dg, 5):>9s}"
                      f"  d0/Delta gap {d0s} [{d0w}]  total/Delta gap: exact {mp.nstr(tot[('exact', w0)], 4)}, own "
                      f"{mp.nstr(tot[('own', w0)], 4)}, fitted {mp.nstr(tot[('fitted', w0)], 4)}")
        return out


# ------------------------------------------------------------------------------------------- the model: proxy tested

_JOB = None


def _job(k):
    d, _ = _JOB.parts(k)
    return [d.mid().str(50, radius=False), float(d.rad())]


def model_rows(key, workers=2):
    """The model's dphi part of k P_L1 at MODEL_KS for a stored hyd_pl1_ladder key; stored in ROWS."""
    import multiprocessing as mpc
    import hyd_pl1_ladder as hl
    import hyd_pwf_tail as pt
    global _JOB
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    if key in store:
        return store[key]
    name, Z, lab, steep_n, core_n, extra = pt.spec_of(key)
    _JOB = hl.GRows(name, Z, hl.funcs_of(lab, Z, core_n, steep_n, name, extra))
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_job, list(MODEL_KS), chunksize=1)
    lim, _ = _JOB.limits()
    rec = {"functions": _JOB.n, "lim_d": lim.mid().str(50, radius=False), "rows": dict(zip(MODEL_KS, vals))}
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    store[key] = rec
    with open(ROWS, "w") as fh:
        json.dump(store, fh, indent=0)
    return rec


def model(workers=2):
    """{(name, Z, a, b): {...}}: each run 102 step's d0 / Delta gap and fitted tails, by the proxy (the 16-node points
    of the windows) and by G(12)'s P2 nodes."""
    import hyd_pwf_tail as pt
    out = {}
    with mp.workdps(40):
        T1p = unit_tails(MODEL_KS, PROXY_WINDOWS)
        for name, Z, dmin in pt.STATES:
            st = pt.State(name, Z, dmin, workers)
            steps = list(pt.STEPS) + (list(pt.CORE_STEPS) if (name, Z) == ("2p", 1) else [])
            for a, b in steps:
                ra, rb = st.get(a), st.get(b)
                dg, dI, shape, tot = st.step(ra, rb)
                if dg == 0:
                    continue
                ma, mb = (model_rows(pt.key_of(name, Z, s), workers) for s in (a, b))
                for m, r in ((ma, ra), (mb, rb)):     # the proxy rows' basis is the stored one (same limit)
                    assert abs(mp.mpf(m["lim_d"]) - r["gap"] - st.A1) < mp.mpf(10) ** -35
                pts = [(mp.mpf(k), mp.mpf(mb["rows"][k][0]) - mp.mpf(ma["rows"][k][0])) for k in MODEL_KS]
                ft = fits(pts, PROXY_WINDOWS)
                g = {f: tot[(f, G12_WINDOW)] for f in ("EFGHI", "EFGHI+d", "EFGH+d")}
                gT = {f: pt.fit_tail_d(st.diff_pts(ra, rb), f, G12_WINDOW)[0] for f in ("EFGHI", "EFGHI+d", "EFGH+d")}
                out[(name, Z, a, b)] = {"dg": dg, "dI": dI, "proxy": ft, "g12_d0": {f: g[f][1] for f in g if "+d" in f},
                                        "g12_T": gT, "g12_totals": {"exact": g["EFGHI"][0], "fitted": g["EFGHI+d"][0]},
                                        "proxy_totals": totals(dI, dg, ft, T1p)}
    return out


def print_model(workers=2):
    with mp.workdps(40):
        res = model(workers)
        print("## The 16-node proxy tested on run 102's one-electron model (hyd_pl1_ladder.GRows' dphi part; estimates)")
        print("Per step: d0/Delta gap by EFGHI+d on G(12)'s 8 P2 nodes in (300, 1e4) and by the proxy on (300, 1e4) "
              "[(200, 1e4), (100, 1e4)]; EFGH+d the same; the fitted tail per Delta gap by EFGHI and EFGHI+d, G(12) and "
              "proxy (300, 1e4); the total per Delta gap with the fitted offset, G(12) and proxy")
        for (name, Z, a, b), v in res.items():
            dg, p = v["dg"], v["proxy"]
            w0 = PROXY_WINDOWS[0]
            d0p = ", ".join(mp.nstr(p[("EFGHI+d", w)][1] / dg, 3) for w in PROXY_WINDOWS[1:])
            print(f"  {name} Z{Z} {a:11s} -> {b:11s} d0/Dg EFGHI+d G12 {mp.nstr(v['g12_d0']['EFGHI+d'] / dg, 4):>8s} "
                  f"proxy {mp.nstr(p[('EFGHI+d', w0)][1] / dg, 4):>8s} [{d0p}]; EFGH+d G12 "
                  f"{mp.nstr(v['g12_d0']['EFGH+d'] / dg, 4):>8s} proxy {mp.nstr(p[('EFGH+d', w0)][1] / dg, 4):>8s} | "
                  f"tail/Dg EFGHI G12 {mp.nstr(v['g12_T']['EFGHI'] / dg, 4):>10s} proxy "
                  f"{mp.nstr(p[('EFGHI', w0)][0] / dg, 4):>10s}; EFGHI+d G12 {mp.nstr(v['g12_T']['EFGHI+d'] / dg, 4):>9s} "
                  f"proxy {mp.nstr(p[('EFGHI+d', w0)][0] / dg, 4):>9s} | fitted total/Dg G12 "
                  f"{mp.nstr(v['g12_totals']['fitted'] / dg, 4):>9s} proxy {mp.nstr(v['proxy_totals'][('fitted', w0)], 4):>9s}")
        return res


# ------------------------------------------------------------- P_ver's stored G(12) steps under the fitted offset

# (label, record a, record b, channel): W3c's P_ver records on G(12)'s 36 nodes (he_2p_ver_pe_tail_rows.json, runs 99
# and 100; he_2p_ver_s_tail_rows.json, run 101); Y = k [p_L - c_L] with each record's own c_L, Delta g the source gap's
# fall (he_2p_ver_pe_tail._dy)
VER_STEPS = (
    ("3Pe omega 2 bottom density r2x -> r2xa", "Pe 2 r2x base G12", "Pe 2 r2xa base G12", "Pe"),
    ("3Pe omega 2 extra 0 -> 1 on r2xa", "Pe 2 r2xa base G12", "Pe 2 r2xa extra1 G12", "Pe"),
    ("3Pe omega 2 set (5, 3/5) on r2xa", "Pe 2 r2xa base G12", "Pe 2 r2xa set:5,3/5@2 G12", "Pe"),
    ("3Pe omega 2 set (5, 3/5) on r2x", "Pe 2 r2x base G12", "Pe 2 r2x set:5,3/5@2 G12", "Pe"),
    ("3Pe omega 2 extra 0 -> 1 on the set basis", "Pe 2 r2xa set:5,3/5@2 G12", "Pe 2 r2xa extra1+set:5,3/5@2 G12", "Pe"),
    ("3Pe omega 4 set (5/4, 2) on the two-set basis", "Pe 4 r2xa set:5,3/5@4+set:5,2@4 G12",
     "Pe 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4 G12", "Pe"),
    ("3De omega 2 set (5/4, 2) on the set basis", "De 2 r2x set:5,3/5@2 G12", "De 2 r2x set:5,3/5@2+set:5/4,2@2 G12",
     "De"),
    ("3De omega 2 sets (5, 2) and (5/2, 2)", "De 2 r2x set:5,3/5@2+set:5/4,2@2 G12",
     "De 2 r2x set:5,3/5@2+set:5,2@2+set:5/4,2@2+set:5/2,2@2 G12", "De"),
    ("3S omega 2 extra 0 -> 1 on r2xa", "S 2 r2xa cap+0 G12", "S 2 r2xa extra1 cap+0 G12", "S"),
    ("3S omega 2 c <= 2 and the cap", "S 2 r2xa cap+0 G12", "S 2 r2xa cap+1 cmax2 G12", "S"),
    ("3S omega 2 extra 0 -> 1 on section 111's basis", "S 2 r2xa cap+1 cmax2 G12", "S 2 r2xa extra1 cap+1 cmax2 G12",
     "S"),
    ("3S omega 4 extra 0 -> 1 on section 111's basis", "S 4 r2xa cap+1 cmax2 G12", "S 4 r2xa extra1 cap+1 cmax2 G12",
     "S"),
    ("3S omega 4 extra 1 -> 2 on section 111's basis", "S 4 r2xa extra1 cap+1 cmax2 G12",
     "S 4 r2xa extra2 cap+1 cmax2 G12", "S"))


def ver(wanted=VER_STEPS, window=G12_WINDOW):
    """{label: {...}}: each stored P_ver step on G(12): below 1e4 (G(12)'s weights), and with EFGHI and with the
    fitted offset (EFGHI+d, EFGH+d) on G(12)'s P2 nodes in the window: d0, the total, A = total / below."""
    import he_2p_ver_pe_tail as pt
    out = {}
    with mp.workdps(40):
        allr = {}
        for fn in (pt.OUT, os.path.join(HERE, "he_2p_ver_s_tail_rows.json")):
            allr.update(json.load(open(fn)))
        W = pt.g12()
        for label, a, b, L in wanted:
            dy, dg = pt._dy(allr[a], allr[b], L)
            below = mp.fsum(w * dy[k] for k, (_, w) in W.items())
            pts = sorted((mp.mpf(k), dy[k]) for k, (panel, _) in W.items() if panel == "P2")
            ft = fits(pts, (window,))
            r = {"dg": dg, "below": below, "dY 1e4": dy[[k for k in W if abs(mp.mpf(k) - 9584) < 1][0]]
                 if any(abs(mp.mpf(k) - 9584) < 1 for k in W) else None}
            r["EFGHI"] = below + ft[("EFGHI", window)][0]
            for f in ("EFGHI+d", "EFGH+d"):
                T, d0 = ft[(f, window)]
                r[f] = below - d0 * (K - 1) + T
                r[f + " d0"] = d0
            out[label] = r
    return out


def print_ver():
    with mp.workdps(40):
        res = ver()
        print("## P_ver's stored G(12) steps (W3c runs 99 to 101) under rule HE-E3's fitted offset (estimates)")
        print("Per step: Delta g; below 1e4 per Delta g (K, G(12)); A = total / below with EFGHI, EFGHI+d and EFGH+d on "
              "G(12)'s P2 nodes in (300, 1e4); the fitted offset d0 over the step's Delta Y at the last P2 node (k 9584)")
        for label, r in res.items():
            b = r["below"]
            d0r = (", ".join(mp.nstr(r[f + " d0"] / r["dY 1e4"], 3) for f in ("EFGHI+d", "EFGH+d"))
                   if r["dY 1e4"] else "-")
            print(f"  {label:48s} Delta g {mp.nstr(r['dg'], 4):>10s}  K {mp.nstr(b / r['dg'], 4):>10s}  A: EFGHI "
                  f"{mp.nstr(r['EFGHI'] / b, 4):>7s}, EFGHI+d {mp.nstr(r['EFGHI+d'] / b, 4):>7s}, EFGH+d "
                  f"{mp.nstr(r['EFGH+d'] / b, 4):>7s}  d0/Delta Y(9584) {d0r}")
        return res


# ----------------------------------------------- 2³S: rule HE-E1's basis steps on G(12) (W3c run 33's stored rows)

S2_STEPS = (("h7s7", "x7", "ladder half -> halfx at omega 7"), ("x7", "x8", "omega 7 -> 8 on halfx"))
S2_PARTS = ("kTA", "kTQ", "kPver_N")


def s2(wanted=S2_STEPS, window=G12_WINDOW):
    """Rule HE-E1's two basis steps on psi = S(7) (he_el1_rows/el1_*.json, run 33; one psi, so A1 on psi cancels), per
    part of k P_L1 (T_A, T_Q, P_ver on the basis): below 1e4 by G(12)'s weights, Delta Y at the P2 nodes, the fitted
    offset d0 of EFGHI+d on (300, 1e4), and EFGHI's tail. The records hold no basis limit, so no Delta gap."""
    import he_el2
    out = {}
    with mp.workdps(40):
        W = he_el2.weights()
        recs = {s: json.load(open(os.path.join(HERE, "he_el1_rows", f"el1_{s}.json"))) for p in wanted for s in p[:2]}
        for a, b, _ in wanted:
            ra, rb = recs[a], recs[b]
            assert ra["E"] == rb["E"] and ra["a1a"] == rb["a1a"] and ra["a1q"] == rb["a1q"], "another psi"
            for part in S2_PARTS:
                dy = {k: mp.mpf(rb["rows"][k][part]) - mp.mpf(ra["rows"][k][part]) for k in W}
                below = mp.fsum(w * dy[k] for k, (_, w) in W.items())
                pts = sorted((mp.mpf(k), dy[k]) for k, (panel, _) in W.items() if panel == "P2")
                ft = fits(pts, (window,))
                T, d0 = ft[("EFGHI+d", window)]
                out[(a, b, part)] = {"below": below, "pts": pts, "d0": d0, "EFGHI": below + ft[("EFGHI", window)][0],
                                     "EFGHI+d": below - d0 * (K - 1) + T}
    return out


def print_s2():
    with mp.workdps(40):
        res = s2()
        print("## 2³S: rule HE-E1's basis steps on psi = S(7) (W3c run 33's stored rows on G(12); estimates)")
        print("Per step and part: below 1e4 (G(12)); Delta Y at P2 nodes k 104, 429, 1334, 3866, 9584; d0 of EFGHI+d on "
              "(300, 1e4) and d0/Delta Y(9584); the step's total with EFGHI and with EFGHI+d")
        for (a, b, part), r in res.items():
            ys = {round(float(k)): y for k, y in r["pts"]}
            shp = " ".join(mp.nstr(ys[k], 4) for k in (104, 429, 1334, 3866, 9584))
            print(f"  {a:5s} -> {b:3s} {part:8s} below {mp.nstr(r['below'], 5):>11s}  Delta Y {shp}  d0 "
                  f"{mp.nstr(r['d0'], 4):>10s} ({mp.nstr(r['d0'] / ys[9584], 3)})  total EFGHI {mp.nstr(r['EFGHI'], 5):>11s}"
                  f", EFGHI+d {mp.nstr(r['EFGHI+d'], 5):>11s}")
        return res


# ------------------------------------- after the first push: the proxy in helium, on small builds with both node sets

HE_STEPS2 = (("he 2 r2xa P2", "he 2 r2xa extra1 P2", "extra power 0 -> 1 at omega 2"),)


def build(ladder, omega, workers, extra=0):
    """P_pwf of 2³P (he_2p_pwf.rows, approximate 2³S vector as he_2p_pwf_gap's `approx`) at the 16 stored nodes and
    G(12)'s 8 P2 nodes with k >= 300 (hyd_ver_gap.p2_nodes), stored in ROWS under "he OMEGA LADDER[ extraN] P2"."""
    import he_2p_pwf as pw
    import he_2p_pwf_gap as pg
    import hyd_ver_gap as vg
    pg.install()
    ks = tuple(KS16) + tuple(vg.p2_nodes())
    r = pw.rows(omega, ladder, workers, ks=ks, approx=True, extra=extra)
    key = f"he {omega} {ladder}" + (f" extra{extra}" if extra else "") + " P2"
    import fcntl
    import tempfile
    with open(os.path.join(tempfile.gettempdir(), "he_2p_pwf_shift_rows.lock"), "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        store[key] = r
        tmp = f"{ROWS}.{os.getpid()}.tmp"
        with open(tmp, "w") as fh:
            json.dump(store, fh, indent=0)
        os.replace(tmp, ROWS)
    return key


def g12_steps(wanted=HE_STEPS2):
    """Per built step and part: d0/Delta gap and the EFGHI tail per Delta gap by the proxy (the 16 nodes' 7 points in
    (300, 1e4)) and by G(12)'s 8 P2 nodes."""
    import hyd_ver_gap as vg
    store = json.load(open(ROWS))
    out = {}
    with mp.workdps(40):
        p2 = vg.p2_nodes()
        for a, b, _ in wanted:
            if a not in store or b not in store:
                continue
            ra, rb = store[a], store[b]
            assert ra["A1 direct"] == rb["A1 direct"]
            for part in ("B", "A", "Q"):
                dg = mp.mpf(rb["limit"][part]) - mp.mpf(ra["limit"][part])
                ya = {e["k"]: mp.mpf(e["k"]) * mp.mpf(e[part]) for e in ra["rows"]}
                yb = {e["k"]: mp.mpf(e["k"]) * mp.mpf(e[part]) for e in rb["rows"]}
                pr = fits([(mp.mpf(k), yb[k] - ya[k]) for k in KS16[1:]], (G12_WINDOW,))
                gg = fits([(mp.mpf(k), yb[k] - ya[k]) for k in p2], (G12_WINDOW,))
                out[(a, b, part)] = {"dg": dg, "proxy_d0": pr[("EFGHI+d", G12_WINDOW)][1] / dg,
                                     "g12_d0": gg[("EFGHI+d", G12_WINDOW)][1] / dg,
                                     "proxy_T": pr[("EFGHI", G12_WINDOW)][0] / dg, "g12_T": gg[("EFGHI", G12_WINDOW)][0] / dg,
                                     "dY 1e4": (yb["10000"] - ya["10000"]) / dg}
    return out


def print_g12():
    with mp.workdps(40):
        res = g12_steps()
        print("## Helium P_pwf on both node sets (small builds after the first push; estimates)")
        for (a, b, part), v in res.items():
            print(f"  {a} -> {b} {part}: Delta gap {mp.nstr(v['dg'], 4)}, Delta Y(1e4)/Delta gap {mp.nstr(v['dY 1e4'], 4)}; "
                  f"d0/Delta gap G(12) {mp.nstr(v['g12_d0'], 5)} proxy {mp.nstr(v['proxy_d0'], 5)}; EFGHI tail/Delta gap "
                  f"G(12) {mp.nstr(v['g12_T'], 5)} proxy {mp.nstr(v['proxy_T'], 5)} (ratio {mp.nstr(v['proxy_T'] / v['g12_T'], 4)})")
        return res


def main(argv):
    if len(argv) > 1 and argv[1] == "build":     # build LADDER OMEGA WORKERS [extraN]
        extra = next((int(w[5:]) for w in argv[5:] if w.startswith("extra")), 0)
        print(build(argv[2], int(argv[3]), int(argv[4]), extra), flush=True)
        return
    if len(argv) > 1 and argv[1] == "g12":
        print_g12()
        return
    what = argv[1] if len(argv) > 1 else "all"
    workers = int(argv[2]) if len(argv) > 2 else 2
    print("W3c run 103: is P_pwf's basis gap for 2³P an offset of the rows on rule HE-E1's tail window? (blind; "
          "estimates on finite bases; no integral over k for a value, no value of E_L1, no QED number)\n")
    if what in ("model", "all"):
        print_model(workers)
        print()
    if what in ("steps", "all"):
        print_steps()
        print()
    if what in ("ver", "all"):
        print_ver()
        print()
    if what in ("s2", "all"):
        print_s2()
        print()
    if what == "all":
        print_g12()


if __name__ == "__main__":
    main(sys.argv)
