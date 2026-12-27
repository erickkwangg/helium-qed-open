"""W3c run 102: the dphi part of the one-electron ladder model (hyd_pl1_ladder.GRows, run 86, NOTES.md section 102;
the analogue of helium's P_pwf) through rule HE-E1's tail estimator, with the exact A1 subtracted and with the basis's
own large-k limit subtracted (helium/checks/w3c/NOTES.md section 118). One electron only: section 0's record of run
102 rules out helium numbers this run. No value of E_L1, no QED number.

Why. Runs 98 to 101 (sections 114 to 117) found that a basis step of P_ver moves rule HE-E1's fitted tail 8 to 50 times
more than the part below K = 1e4 (the factor A), and run 101 left "P_pwf's parts through the tail" open. Run 86
(section 102) found, on this model, that a diffuse electron's dphi gap (the basis's lim k (dphi part) minus the exact
A1) is an offset of the rows on the grid: the basis's rows sit on their own limit from k ~ 100 on. Section 97 found the
same pattern for helium's delta-psi part. An offset is not of the form the estimator fits (y = k^1.5 R with
R = O(k^-1.5)), so the estimator extrapolates it: this measures by how much, on rows that are known.

What is computed (every number an estimate on a finite basis, measured against the model's near-exact reference L240;
FLINT balls at 400 bits; nothing compared with the lead's or a published value):
  - the dphi part of k P_L1 (GRows.parts' first element) at the 8 P2 nodes of G(12) with k >= 300, rule HE-E1's tail
    window (hyd_ver_gap.p2_nodes), for every basis stored by hyd_pl1_ladder (section 102's 55 records); stored in
    ROWS. The part below K is hyd_pl1_ladder.integral of the stored rows, over [0, K] for 1s and [10, K] for 2p
    (whose rows have the 1s and 2s poles at k <= 3 Z^2/8), as in section 102.
  - rule HE-E1's estimator (hep_el1_tail.fit, t_beyond; y = k^1.5 R fitted with equal weights on the window's P2
    nodes, its integral beyond K): it is linear in the rows and the exact large-k constants cancel in a difference, so
    a basis's error of the fitted tail is the fit of k^1.5 (Y_basis - Y_ref), Y the dphi part.
  - two ways to subtract A1: "exact" (A1 of the state, hyd_2p_pl1_tail.exact_constants; what a rule does with A1
    computed on Phi) and "own" (the basis's own limit lim_d = A1 + gap; the offset then leaves the rows over [0, oo)):
        left_exact(b) = [I(ref) - I(b)] + T[k^1.5 (Y_ref - Y_b)],
        left_own(b)   = left_exact(b) + gap_b (K - lo) + gap_b T1,
    with T1 = T[k^1.5], the estimator's tail for a unit offset, and lo = 0 (1s) or 10 (2p). T1 + K is minus the
    estimator's dI1/dA1 (hep_el1_tail_output.txt, run 31: EFGHI -165 383, EGHI -58 390.7, EFGH -103 172; the test
    checks it): an offset of the rows on the window acts as an error in A1.
  - a third way: the fitted offset of rule HE-E3 (hep_el1_tail's EFGHI+d and EFGH+d: y = ... + d0 k^1.5 fitted, d0
    removed from k >= max(1, lo) below K and left out of the tail), which needs no limit of the basis:
        left_d(b) = [I(ref) - I(b)] - d0[diff] (K - max(1, lo)) + T[diff],   diff = k^1.5 (Y_ref - Y_b).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_pwf_tail.py [WORKERS]   (stored rows are read)
      OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_pwf_tail.py turn        (after the first push: where a piece of
                                                                              the gap shows on the grid)
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import hep_el1_tail as ht  # noqa: E402
import hyd_2p_pl1_tail as t  # noqa: E402
import hyd_pl1_ladder as hl  # noqa: E402
import hyd_ver_gap as vg  # noqa: E402

ROWS = os.path.join(HERE, "hyd_pwf_tail_rows.json")
K = hl.K
FORMS = ("EFGHI", "EGHI", "EFGH")
D_FORMS = ("EFGHI+d", "EFGH+d")
WINDOWS = ((300, 10000), (700, 10000), (300, 8100))
STATES = (("1s", 2, 0), ("2p", 1, 1), ("2p", 2, 1))
REF = hl.REF
# section 102's steps and the diffuse 2p's core steps (hyd_pl1_ladder.core_scan and core2), as stored keys' tails
STEPS = (("r2x", "r2xa"), ("r2xa", "r2xq"), ("r2", "r2a"), ("r2", "half"), ("r2xa", "r2xxa"), ("r2xq", "r2xql"),
         ("r2xql", "r2xqll"), ("r2xa", "r2xa deg3"), ("r2xq", "r2xq deg3"))
CORE_STEPS = (("r2 core4", "r2 core5"), ("r2 core5", "r2"), ("r2", "r2 core7"), ("r2 core7", "r2 core8"),
              ("r2xq core4", "r2xq core5"), ("r2xq core5", "r2xq"), ("r2xq", "r2xq core7"), ("r2xq core7", "r2xq core8"),
              ("r2xq", "r2xq +2.5"), ("r2xq", "r2xq5"), ("r2xq5", "r2xq5 +2.5"), ("r2xa", "r2xa +2.5"))


def key_of(name, Z, short):
    """hyd_pl1_ladder's stored key from a short label: "L240", "r2xq", "r2xq deg3", "r2 core4", "r2xq +2.5"."""
    if short in (hl.REF, hl.REF_CHECK):
        return f"{name} Z{Z} {short}"
    words = short.split()
    lab, core_n, steep_n, extra = words[0], hl.CORE_N, hl.STEEP_N, ()
    for w in words[1:]:
        if w == "deg3":
            steep_n = 3
        elif w.startswith("core"):
            core_n = int(w[4:])
        elif w.startswith("+"):
            extra = tuple(w[1:].split("+"))
    key = f"{name} Z{Z} {lab} core{core_n} steep{steep_n}"
    if extra:
        key += " core+" + "+".join(extra)
    return key


def spec_of(key):
    """(name, Z, lab, steep_n, core_n, extra_core) of a stored key."""
    w = key.split()
    name, Z, lab = w[0], int(w[1][1:]), w[2]
    if lab not in hl.LADDERS:
        return name, Z, lab, hl.STEEP_N, hl.CORE_N, ()
    extra = tuple(w[5][5:].split("+")) if len(w) > 5 else ()
    return name, Z, lab, int(w[4][5:]), int(w[3][4:]), extra


def ks():
    return vg.p2_nodes()


_JOB = None


def _job(k):
    d, _ = _JOB.parts(k)
    return [d.mid().str(50, radius=False), float(d.rad())]


def p2rows(key, workers=2):
    """{"functions", "lim_d", "rows": {k: [dphi part, radius]}} at the P2 nodes; stored in ROWS. Its lim_d must equal
    the stored hyd_pl1_ladder record's (the same basis), which `check_store` tests."""
    import multiprocessing as mpc
    global _JOB
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    if key in store:
        return store[key]
    name, Z, lab, steep_n, core_n, extra = spec_of(key)
    _JOB = hl.GRows(name, Z, hl.funcs_of(lab, Z, core_n, steep_n, name, extra))
    nodes = ks()
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_job, nodes, chunksize=1)
    lim, _ = _JOB.limits()
    rec = {"functions": _JOB.n, "lim_d": lim.mid().str(50, radius=False), "rows": dict(zip(nodes, vals))}
    store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
    store[key] = rec
    with open(ROWS, "w") as fh:
        json.dump(store, fh, indent=0)
    return rec


def fit_tail(pts, form, win):
    """Rule HE-E1's estimator on [(k, y)] restricted to the window: the fitted y's integral of k^-1.5 y beyond K."""
    return fit_tail_d(pts, form, win)[0]


def fit_tail_d(pts, form, win):
    """(tail beyond K, d0): d0 the fitted offset of a +d form (0 otherwise), whose term hep_el1_tail leaves out of
    the tail."""
    sel = [(k, y) for k, y in pts if win[0] <= k <= win[1]]
    sol, _ = ht.fit(sel, form)
    return ht.t_beyond(form, sol, ht.K), (sol[-1] if form.endswith("+d") else mp.mpf(0))


def unit_offset():
    """T1 per (form, window): the estimator's tail beyond K for a unit offset of k P (y = k^1.5)."""
    with mp.workdps(40):
        pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5")) for k in ks()]
        return {(f, w): fit_tail(pts, f, w) for f in FORMS for w in WINDOWS}


def a1_of(name, Z):
    return mp.mpf(sp.N(t.exact_constants(name, Z)["A1"], 50))


class State:
    """A state's stored records (below K from hyd_pl1_ladder, the P2 rows from here) and the two subtractions."""

    def __init__(self, name, Z, dmin, workers=2):
        self.name, self.Z, self.dmin = name, Z, dmin
        self.lo = 0 if dmin == 0 else 10 ** dmin
        self.A1 = a1_of(name, Z)
        self.low = json.load(open(hl.ROWS))
        self.workers = workers
        self.ref = self.get(REF)
        self.T1 = unit_offset()

    def get(self, short):
        key = key_of(self.name, self.Z, short)
        rec = self.low[key]
        p2 = p2rows(key, self.workers)
        return {"key": key, "functions": rec["functions"], "I": hl.integral(rec, self.dmin)[0],
                "gap": mp.mpf(rec["lim_d"]) - self.A1, "lim_p2": mp.mpf(p2["lim_d"]),
                "y": [(mp.mpf(k), mp.mpf(p2["rows"][k][0])) for k in ks()]}

    def diff_pts(self, a, b):
        """[(k, k^1.5 (Y_b - Y_a))]."""
        return [(k, k ** mp.mpf("1.5") * (yb - ya)) for (k, ya), (_, yb) in zip(a["y"], b["y"])]

    def left(self, b):
        """{(form, window): (left_exact, left_own)} and the part below K of each."""
        below = self.ref["I"] - b["I"]
        pts = self.diff_pts(b, self.ref)
        out = {}
        for f in FORMS:
            for w in WINDOWS:
                le = below + fit_tail(pts, f, w)
                lo_ = le + b["gap"] * (K - self.lo) + b["gap"] * self.T1[(f, w)]
                out[(f, w)] = (le, lo_)
        for f in D_FORMS:
            for w in WINDOWS:
                T, d0 = fit_tail_d(pts, f, w)
                out[(f, w)] = (below - d0 * (K - max(1, self.lo)) + T, d0)
        return below, below + b["gap"] * (K - self.lo), out

    def step(self, a, b):
        """A step a -> b: Delta gap, Delta I below K, the shape Delta Y / Delta gap at the P2 nodes, and per (form,
        window) the total change with the exact A1 and with the own limit."""
        dg = b["gap"] - a["gap"]
        dI = b["I"] - a["I"]
        pts = self.diff_pts(a, b)
        shape = [(k, y / k ** mp.mpf("1.5") / dg) for k, y in pts] if dg != 0 else []
        tot = {}
        for f in FORMS:
            for w in WINDOWS:
                dT = fit_tail(pts, f, w)
                tot[(f, w)] = (dI + dT, dI - dg * (K - self.lo) + dT - dg * self.T1[(f, w)])
        for f in D_FORMS:
            for w in WINDOWS:
                dT, d0 = fit_tail_d(pts, f, w)
                tot[(f, w)] = (dI - d0 * (K - max(1, self.lo)) + dT, d0)
        return dg, dI, shape, tot


def table(workers=2):
    """The tables, printed and returned, at 40 digits (mpmath's precision is restored afterwards)."""
    with mp.workdps(40):
        return _table(workers)


def _table(workers):
    out = {}
    T1 = unit_offset()
    print("W3c run 102: the dphi part of the one-electron ladder model (helium's P_pwf analogue) through rule HE-E1's "
          "tail estimator (one electron only; estimates on finite bases against the reference L240; no helium number)")
    print("P2 nodes of G(12) with k >= 300: " + ", ".join(mp.nstr(mp.mpf(k), 6) for k in ks()))
    print("\nT1 = the estimator's tail beyond K = 1e4 for a unit offset of k P (y = k^1.5), by form and window, against "
          "the offset's own part below K (K - lo); T1 + K is minus the estimator's dI1/dA1:")
    for w in WINDOWS:
        print(f"  window {w}: " + "  ".join(f"{f} {mp.nstr(T1[(f, w)], 6)}" for f in FORMS))
    with mp.workdps(40):
        pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5")) for k in ks()]
        for f in D_FORMS:
            T, d0 = fit_tail_d(pts, f, (300, 10000))
            print(f"  {f} on (300, 1e4): tail {mp.nstr(T, 6)}, fitted offset {mp.nstr(d0, 12)} (the offset is held)")
    out["T1"] = T1
    for name, Z, dmin in STATES:
        st = State(name, Z, dmin, workers)
        lo = st.lo
        print(f"\n## {name}, Z = {Z}: exact A1 = {mp.nstr(st.A1, 12)}; I1's part over [{lo}, {K}]; reference {REF}: "
              f"its gap {mp.nstr(st.ref['gap'], 3)}, lim_d here minus stored {mp.nstr(st.ref['lim_p2'] - st.A1 - st.ref['gap'], 3)}")
        print("bases: gap = lim_d - A1; what each leaves against the reference (reference minus basis), below K and with "
              "the fitted tail, EFGHI on (300, 1e4) [EGHI, EFGH; EFGHI on (700, 1e4) and (300, 8100)], with the exact "
              "A1 and with the basis's own limit")
        shorts = [s for s in ("r2", "half", "r2a", "r2x", "r2xa", "r2xq", "r2xxa", "r2xql", "r2xqll", "r2x deg3",
                              "r2xa deg3", "r2xq deg3")]
        if (name, Z) == ("2p", 1):
            shorts += ["r2 core4", "r2 core5", "r2 core7", "r2 core8", "r2xq core4", "r2xq core5", "r2xq core7",
                       "r2xq core8", "r2xq +2.5", "r2xq5", "r2xq5 +2.5", "r2xa +2.5", "r2xxa +2.5"]
        recs = {s: st.get(s) for s in shorts}
        lefts = {}
        for s, b in recs.items():
            be, bo, lt = st.left(b)
            lefts[s] = (be, bo, lt)
            m = lt[("EFGHI", (300, 10000))]
            alt = ", ".join(mp.nstr(lt[(f, w)][0], 3) for f, w in (("EGHI", (300, 10000)), ("EFGH", (300, 10000)),
                                                                  ("EFGHI", (700, 10000)), ("EFGHI", (300, 8100))))
            alto = ", ".join(mp.nstr(lt[(f, w)][1], 3) for f, w in (("EGHI", (300, 10000)), ("EFGH", (300, 10000)),
                                                                   ("EFGHI", (700, 10000)), ("EFGHI", (300, 8100))))
            print(f"  {s:11s} {b['functions']:3d}  gap {mp.nstr(b['gap'], 4):>11s} | exact A1: below {mp.nstr(be, 4):>11s}"
                  f"  with tail {mp.nstr(m[0], 4):>11s} [{alt}] | own: below {mp.nstr(bo, 4):>11s}  with tail "
                  f"{mp.nstr(m[1], 4):>11s} [{alto}]")
            dd = lt[("EFGHI+d", (300, 10000))]
            print(f"  {'':11s} {'':3s}  fitted offset: EFGHI+d (300, 1e4) {mp.nstr(dd[0], 4):>11s} (d0/gap "
                  f"{mp.nstr(dd[1] / b['gap'], 4) if b['gap'] != 0 else '-'}) [EFGHI+d (700, 1e4) "
                  f"{mp.nstr(lt[('EFGHI+d', (700, 10000))][0], 3)}, (300, 8100) "
                  f"{mp.nstr(lt[('EFGHI+d', (300, 8100))][0], 3)}; EFGH+d (300, 1e4) "
                  f"{mp.nstr(lt[('EFGH+d', (300, 10000))][0], 3)}]")
        print("steps a -> b: Delta gap; Delta I below K and K_off = Delta I / Delta gap; Delta Y / Delta gap at the P2 "
              "nodes (k 429 and 9584); the total (below + fitted tail) over Delta gap with EFGHI on (300, 1e4), exact A1 "
              "[EGHI, EFGH] and own limit [EGHI, EFGH]")
        steps = list(STEPS) + (list(CORE_STEPS) if (name, Z) == ("2p", 1) else [])
        res = {}
        for a, b in steps:
            ra = recs.get(a) or st.get(a)
            rb = recs.get(b) or st.get(b)
            dg, dI, shape, tot = st.step(ra, rb)
            res[(a, b)] = (dg, dI, shape, tot)
            if dg == 0:
                print(f"  {a:11s} -> {b:11s}  Delta gap 0, Delta I {mp.nstr(dI, 4)}")
                continue
            e = tot[("EFGHI", (300, 10000))]
            print(f"  {a:11s} -> {b:11s}  Delta gap {mp.nstr(dg, 4):>11s}  Delta I {mp.nstr(dI, 4):>11s}  K_off "
                  f"{mp.nstr(dI / dg, 4):>10s}  shape {mp.nstr(shape[-1][1], 3)} .. {mp.nstr(shape[0][1], 3)}  exact "
                  f"{mp.nstr(e[0] / dg, 4):>10s} [{mp.nstr(tot[('EGHI', (300, 10000))][0] / dg, 3)}, "
                  f"{mp.nstr(tot[('EFGH', (300, 10000))][0] / dg, 3)}]  own {mp.nstr(e[1] / dg, 4):>10s} "
                  f"[{mp.nstr(tot[('EGHI', (300, 10000))][1] / dg, 3)}, {mp.nstr(tot[('EFGH', (300, 10000))][1] / dg, 3)}]"
                  f"  fitted offset {mp.nstr(tot[('EFGHI+d', (300, 10000))][0] / dg, 4):>10s} "
                  f"[EFGHI+d (700, 1e4) {mp.nstr(tot[('EFGHI+d', (700, 10000))][0] / dg, 3)}, EFGH+d "
                  f"{mp.nstr(tot[('EFGH+d', (300, 10000))][0] / dg, 3)}]")
        out[(name, Z)] = {"recs": recs, "lefts": lefts, "steps": res, "A1": st.A1}
    return out


def intrinsic_2p(forms=("EFGHI", "EFGH", "EFGHI+d", "EFGH+d"), windows=WINDOWS):
    """The estimator's own error on the exact rows of 2p (hyd_2p_pl1_tail's section 5: L240's stored rows, its true
    tail beyond K, rule HE-E1's P2 nodes), with the +d forms' offset removed from k >= 1 as rule HE-E3 does:
    error = T - d0 (K - 1) - T_true. {(Z, form, window): (error, d0)}. Run 31's He+ (1s, Z = 2) errors are in
    hep_el1_tail_output.txt (EFGHI on (300, 1e4) -0.0872, EFGHI+d -0.175)."""
    out = {}
    with mp.workdps(40):
        for Z in (2, 1):
            c = t.consts_mp("2p", Z)
            R, _ = t.rows_of("2p", Z, t.MAIN)
            T_true = t.truth(R, c)[0]
            pts = t.p2_points(R, c)
            for f in forms:
                for w in windows:
                    T, sol, _, _ = t.estimate(pts, f, w)
                    d0 = sol[-1] if f.endswith("+d") else mp.mpf(0)
                    out[(Z, f, w)] = (T - d0 * (K - 1) - T_true, d0)
    return out


VER_SPECS = {"r2x": ("r2x",), "r2xa": ("r2xa",), "r2xa core7": ("r2xa", 7), "r2xa +5@5": ("r2xa", 6, (("5", 5),)),
             vg.REF: (vg.REF,)}
VER_STEPS = (("r2x", "r2xa"), ("r2xa", "r2xa core7"), ("r2xa", "r2xa +5@5"), ("r2xa +5@5", vg.REF))


def ver_offset(forms=("EFGHI", "EGHI", "EFGH", "EFGHI+d", "EFGH+d"), windows=WINDOWS):
    """Run 98's P_ver model (hyd_ver_gap.VRows, He+(1s), Y = k [P_ver + g]) at the P2 nodes: each step's total over
    Delta g, below K plus the fitted tail, with the +d forms' offset removed from k >= 1. {(a, b): (dg, dI, {(form,
    window): (total, d0)})}. The rows at the P2 nodes are stored in ROWS under "ver ..." keys."""
    out = {}
    with mp.workdps(40):
        nodes = ks()
        store = json.load(open(ROWS)) if os.path.exists(ROWS) else {}
        ys, gaps, i1s = {}, {}, {}
        for nm, sp_ in VER_SPECS.items():
            key = "ver " + vg.key_of(*sp_)
            if key not in store:
                Rv = vg.VRows(vg.basis(*sp_))
                store[key] = {"functions": Rv.n, "gap": Rv.gap.mid().str(50, radius=False),
                              "rows": {k: Rv.y(k).mid().str(50, radius=False) for k in nodes}}
                with open(ROWS, "w") as fh:
                    json.dump(store, fh, indent=0)
            rec = store[key]
            ys[nm] = [mp.mpf(rec["rows"][k]) for k in nodes]
            gaps[nm] = mp.mpf(rec["gap"])
            low = vg.rows(*sp_)
            assert mp.almosteq(mp.mpf(low["gap"]), gaps[nm], rel_eps=mp.mpf(10) ** -30), nm
            i1s[nm] = vg.i1(low)
        for a, b in VER_STEPS:
            dg = gaps[a] - gaps[b]
            dI = i1s[b] - i1s[a]
            pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5") * (yb - ya)) for k, ya, yb in zip(nodes, ys[a], ys[b])]
            res = {}
            for f in forms:
                for w in windows:
                    T, d0 = fit_tail_d(pts, f, w)
                    res[(f, w)] = (dI - d0 * (K - 1) + T, d0)
            out[(a, b)] = (dg, dI, res)
    return out


LOW_KS_NT = 12


def low_part(name="2p", Z=1, steps=None):
    """For 2p the tables' integral starts at k = 10, as section 102's; rule HE-E3's convention removes d0 from k >= 1.
    What [1, 10] adds to a step's total with the fitted offset, int_1^10 (Delta Y - Delta gap) dk over Delta gap, by
    LOW_KS_NT Gauss-Legendre nodes in ln k (2p at Z = 1 has its 1s pole at k = 3/8, below 1). Rows computed here, not
    stored (24 to 64 functions, about a second per basis). {(a, b): value}."""
    if steps is None:
        steps = [s_ for s_ in list(STEPS) + list(CORE_STEPS) if s_ not in (("r2xa", "r2xxa"), ("r2xql", "r2xqll"))]
    out = {}
    with mp.workdps(40):
        xs, ws = hl._gl(LOW_KS_NT)
        nodes = []
        for x, w in zip(xs, ws):
            u = (x + 1) / 2                                     # log10 k on [0, 1]
            k = mp.mpf(10) ** u
            nodes.append((k, w / 2 * mp.log(10) * k))
        cache = {}

        def ys(short):
            if short not in cache:
                key = key_of(name, Z, short)
                nm, Zk, lab, steep_n, core_n, extra = spec_of(key)
                R = hl.GRows(nm, Zk, hl.funcs_of(lab, Zk, core_n, steep_n, nm, extra))
                lim, _ = R.limits()
                cache[short] = (mp.mpf(lim.mid().str(45, radius=False)),
                                [mp.mpf(R.parts(mp.nstr(k, 45))[0].mid().str(45, radius=False)) for k, _ in nodes])
            return cache[short]

        for a, b in steps:
            (la, ya), (lb, yb) = ys(a), ys(b)
            dg = lb - la
            out[(a, b)] = mp.fsum(w * ((vb - va) - dg) for (k, w), va, vb in zip(nodes, ya, yb)) / dg
    return out


TURN = {("2p", 1): ("r2", ("0.25", "1", "2.5", "5", "7", "14", "28", "56"), [10 ** (m / 2) for m in range(0, 11)]),
        ("1s", 2): ("r2xa", ("1", "5", "28", "56", "81920", "327680", "1310720"), [10 ** m for m in range(1, 13)])}


def turn_on(cases=TURN):
    """Run 102, after the first push: where a piece of the dphi gap shows on the grid. One pair (n < 2) at kappa added
    to a ladder basis; the step's Delta Y / Delta gap against k, and the k where it first reaches 1/2 (log-linear
    between the scan's points) over kappa^2. {(name, Z, kappa): (Delta gap, [(k, ratio)], k_half / kappa^2 or None)}.
    Rows computed here, not stored (about a second per basis)."""
    out = {}
    with mp.workdps(40):
        for (name, Z), (lab, kappas, kgrid) in cases.items():
            base = hl.funcs_of(lab, Z, hl.CORE_N, hl.STEEP_N, name)
            R0 = hl.GRows(name, Z, base)
            l0 = mp.mpf(R0.limits()[0].mid().str(45, radius=False))
            y0 = [mp.mpf(R0.parts(mp.nstr(mp.mpf(k), 30))[0].mid().str(45, radius=False)) for k in kgrid]
            for kap in kappas:
                R1 = hl.GRows(name, Z, base + [(n, kap) for n in range(hl.STEEP_N)])
                dg = mp.mpf(R1.limits()[0].mid().str(45, radius=False)) - l0
                y1 = [mp.mpf(R1.parts(mp.nstr(mp.mpf(k), 30))[0].mid().str(45, radius=False)) for k in kgrid]
                ratio = [(mp.mpf(k), (b - a) / dg) for k, a, b in zip(kgrid, y0, y1)]
                half = None
                for (ka, ra), (kb, rb) in zip(ratio, ratio[1:]):
                    if ra < mp.mpf("0.5") <= rb:
                        u = mp.log(ka) + (mp.mpf("0.5") - ra) / (rb - ra) * (mp.log(kb) - mp.log(ka))
                        half = mp.exp(u) / mp.mpf(kap) ** 2
                        break
                out[(name, Z, kap)] = (dg, ratio, half)
    return out


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "turn":
        print("Run 102, after the first push: where a piece of the dphi gap shows on the grid. One pair (n < 2) at kappa "
              "added to a ladder basis: Delta gap, Delta Y / Delta gap at k, and the first k where it reaches 1/2, over "
              "kappa^2")
        res = turn_on()
        for (name, Z, kap), (dg, ratio, half) in res.items():
            print(f"  {name} Z {Z} + pair at kappa {kap:>8s}: Delta gap {mp.nstr(dg, 4):>11s}  k_half/kappa^2 "
                  f"{mp.nstr(half, 3) if half is not None else '-':>7s}  ratio at k = " +
                  ", ".join(f"{mp.nstr(k, 2)}: {mp.nstr(r, 3)}" for k, r in ratio))
        return
    out = table(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
    print("\nThe estimator's own error on the exact 2p rows (T - d0 (K - 1) - true; hyd_2p_pl1_tail's L240 rows), against "
          "He+'s of run 31 (EFGHI (300, 1e4) -0.0872, EFGHI+d -0.175):")
    intr = intrinsic_2p()
    for Z in (2, 1):
        print(f"  2p, Z = {Z}: " + "; ".join(f"{f} {w} {mp.nstr(intr[(Z, f, w)][0], 3)}" for f in ("EFGHI", "EFGH", "EFGHI+d",
                                                                                                    "EFGH+d")
                                              for w in WINDOWS))
    print("\nRun 98's P_ver model (He+(1s), Y = k [P_ver + g]) at the P2 nodes: each step's total (below K + fitted tail, "
          "the +d forms' offset removed from k >= 1) over Delta g; K below K first:")
    vo = ver_offset()
    for (a, b), (dg, dI, res) in vo.items():
        print(f"  {a:10s} -> {b:10s}  Delta g {mp.nstr(dg, 4):>10s}  K below {mp.nstr(dI / dg, 4):>10s}  " +
              "  ".join(f"{f} {mp.nstr(res[(f, (300, 10000))][0] / dg, 4)}" for f in ("EFGHI", "EGHI", "EFGH", "EFGHI+d",
                                                                                     "EFGH+d")) +
              f"  [EFGHI+d (700, 1e4) {mp.nstr(res[('EFGHI+d', (700, 10000))][0] / dg, 4)}, (300, 8100) "
              f"{mp.nstr(res[('EFGHI+d', (300, 8100))][0] / dg, 4)}; d0/dg {mp.nstr(res[('EFGHI+d', (300, 10000))][1] / dg, 4)}]")
    print("\nThe diffuse 2p (Z = 1) on [1, 10], which the tables' integral leaves out: int_1^10 (Delta Y - Delta gap) dk "
          "over Delta gap per offset step (what rule HE-E3's removal of d0 from k >= 1 adds to its total there):")
    lp = low_part()
    print("  " + "; ".join(f"{a} -> {b} {mp.nstr(v, 3)}" for (a, b), v in lp.items()))
    out["intrinsic_2p"] = intr
    out["ver"] = vo
    out["low"] = lp
    return out


if __name__ == "__main__":
    main()
