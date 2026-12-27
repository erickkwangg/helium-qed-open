"""W3c run 104: is the offset d0 that rule HE-E3's fitted term finds in rule HE-E1's 2³S rows (run 33: d0 = 2.8 to
3.0 x 10^-6 on x8, x7 and h7s7; NOTES.md sections 45 and 119) in the rows, or only in the fit?

Blind to the lead (NOTES.md section 0). Stored records only, no new build: rule HE-E1's rows on G(12) (he_el1_rows/
el1_<set>.json, run 33), and the rows of the same basis and psi above the window that runs 28 and 29 stored before the
rule existed: T_A,N and T_Q,N on `half` at omega 7, psi = S(7), at k = 10^2 to 10^6 (he_pl1_parts_rows/half.json, run 29,
30 digits) and P_ver,N there at k = 10^2, 10^3, 10^4, 10^5, 10^6 (he_pl1_cn_output.txt, run 28, 16 digits, with the exact
<P^2>; converted here to <P^2>_N, rule HE-E1's choice, with h7s7's stored b^T S^-1 b / N and <P^2>). That is set h7s7's
basis and psi exactly (`same` checks it at k = 0 and on the window).

Why it decides. On the window (300, 10^4) the remainder R = k P_L1,N - A1 - B1/sqrt k - (C1 ln k + D1)/k is fitted as
y = k^1.5 R by EFGHI (the rule) or EFGHI+d (one more term d0 k^1.5, a constant d0 in R). Run 103 (section 119) found that a
basis gap of the diffuse kind is such a constant on the window and stays the same above it (P_pwf of 2³P, ΔY/Δgap 0.94 to
1.01 at 10^5), while the rows of an exact state carry no constant: R falls as k^-1.5 (ln k). So:
  - if d0 is in the rows (a gap on the window, or an error in the A1 used), the rows' R above 10^4 keeps it, and they
    follow EFGHI+d's extrapolation (its tail plus d0), not EFGHI's;
  - if d0 is only the fit taking up shape on the window, the rows above 10^4 follow EFGHI's extrapolation (or neither),
    and EFGHI+d's misses them by about d0.
At k = 10^5 and 10^6 the two extrapolations differ by about 3 x 10^-6 in R; the stored rows move between bases by far less
in T_A and T_Q (half -> halfx under 2 x 10^-8 up to 10^6, section 40), but P_ver's omega steps there are of that size
(1.1 x 10^-6 at 10^5 and 2.3 x 10^-6 at 10^6 for S(6), omega 6 -> 7, section 39), so P_ver is read part by part too.

Readers:
  same      the stored large-k rows against h7s7's at k = 0 and the window fits through both (a consistency check)
  extrap    EFGHI and EFGHI+d (and EFGH, EFGH+d) fitted on h7s7's window, against the rows at 10^3 to 10^6, in R
  wide      the forms fitted on the window plus the rows above it (10^5, 10^6): does d0 survive a fit that sees 10^6?
  parts     the same test part by part (T_A, T_Q, P_ver), each with its own share of B1 and C1 (section 40) and D fitted
  total_D   the total with D fitted too, on the window and with the rows at 10^5 and 10^6
  variants  each part on the window plus its stored rows above it, by forms with B's and C's shares freed, with and
            without the offset
  window_parts  each part of h7s7, x7 and x8 on the window alone, with and without the offset
  build     one build of `half` at omega 7 and rule HE-E1's row job (unchanged) for psi S(7) on its omega 5, 6 and 7
            sub-bases, at the window's 8 nodes and 13 nodes from 2 x 10^4 to 10^24 (the last two read own limits)
  built     the build's rows: bsame (against run 33's h7s7), blimits (own limits), bsteps (omega steps at each k),
            bwide (each set and part on the window plus the build's rows to 10^7 and to 10^6), bwindow (the window
            alone), bratio (the omega steps' ratios on the window and what a geometric series would leave)
  build_x8  (after the first push) the same row job on rule HE-E1's value set x8 (`halfx` omega 8), rows in
            he_el1_offset_x8_rows.json; reader x8
Every number is an estimate on a finite basis; no value of E_L1 is formed or changed, nothing is compared with the lead's
or a published value.

Run:  python helium/checks/w3c/he_el1_offset.py [same|extrap|wide|parts|total_D|variants|window_parts|all]
      OMP_NUM_THREADS=1 python helium/checks/w3c/he_el1_offset.py build [WORKERS BUILD_WORKERS]   (run 104: 2 3;
          about 15 minutes for the build beside the fast tests, then about 10 for the three sets)
      python helium/checks/w3c/he_el1_offset.py built
"""
import json
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hep_el1_tail as ht  # noqa: E402
import he_el1  # noqa: E402

WINDOW = he_el1.WINDOW                      # (300, 10^4), rule HE-E1's
HIGH = ("100000", "1000000")                # the stored k above the window with all three parts
CN_OUT = os.path.join(HERE, "he_pl1_cn_output.txt")
PARTS_HALF = os.path.join(HERE, "he_pl1_parts_rows", "half.json")
FORMS = ("EFGHI", "EFGHI+d", "EFGH", "EFGH+d")


def cn_rows(block="half at omega 7 (sub-matrix): psi S(7)"):
    """P_ver,N (exact <P^2>) of run 28's S(7) on half at omega 7: {k string: k P_ver,N}, from its printed block."""
    lines = open(CN_OUT, encoding="utf-8").read().split("\n")
    s = next(i for i, ln in enumerate(lines) if ln.startswith(block))
    out = {}
    for ln in lines[s + 1:]:
        m = re.match(r"\s+k\s+(\d+)\s+P_ver,N = (\S+)\s+k P_ver,N = (\S+)$", ln)
        if not m:
            if out:
                break
            continue
        out[m.group(1)] = mp.mpf(m.group(3))
    return out


def high_rows():
    """k T_A, k T_Q, k P_ver (with <P^2>_N) on half at omega 7, psi S(7), at the stored k (strings), from runs 28, 29."""
    mp.mp.dps = 30
    st, _ = he_el1.load("h7s7")
    c_n = (mp.mpf(st["bSb"]) - mp.mpf(st["p2"])) / 2          # P_ver with <P^2>_N = P_ver exact - c_N
    pv = cn_rows()
    pa = json.load(open(PARTS_HALF))
    out = {}
    for ks in pa["kTA"]:
        row = {"kTA": mp.mpf(pa["kTA"][ks]), "kTQ": mp.mpf(pa["kTQ"][ks])}
        if ks in pv:
            row["kPver_N"] = pv[ks] - c_n * mp.mpf(ks)
        out[ks] = row
    return out, pa, pv, c_n


def h7s7():
    mp.mp.dps = 30
    st, R = he_el1.load("h7s7")
    c = he_el1.psi_constants(7, st)
    parts = {kk: {p: mp.mpf(v) for p, v in row.items()} for kk, row in st["rows"].items()}
    return st, R, c, parts


def predict(form, sol, k):
    """R at k from a fit of y = k^1.5 R (the offset d0, if fitted, included: R -> d0 at large k)."""
    k = mp.mpf(k)
    return mp.fsum(s * b for s, b in zip(sol, ht.FORMS[form](k, mp.sqrt(k), mp.log(k)))) / k ** mp.mpf("1.5")


def window_fits(R, c, forms=FORMS, window=WINDOW):
    return {f: he_el1.estimate(R, c, window, f) for f in forms}


def same():
    """The stored large-k rows are h7s7's basis and psi: the parts at k = 0 (run 28's P_ver, run 33's) and A1's parts."""
    st, R, c, parts = h7s7()
    hr, pa, pv, c_n = high_rows()
    k0 = st["k0"]
    print("same: run 28/29's stored rows on half at omega 7, psi S(7), against rule HE-E1's set h7s7 (run 33)")
    print(f"  P_ver,N(0) with the exact <P^2>: run 28 {mp.nstr(pv['0'], 16)}, h7s7 {mp.nstr(mp.mpf(k0['Pver_exact']), 16)}"
          f"  (difference {mp.nstr(pv['0'] - mp.mpf(k0['Pver_exact']), 3)})")
    print(f"  c_N = (b^T S^-1 b / N - <P^2>) / 2 = {mp.nstr(c_n, 8)} (h7s7's stored strings)")
    print(f"  A_A: run 29 {pa['a1a'][:22]}, h7s7 {st['a1a'][:22]};  own limits (run 29): lim k T_A,N - A_A = "
          f"{mp.nstr(mp.mpf(pa['lim_a']) - mp.mpf(pa['a1a']), 4)},  lim k T_Q,N - A_Q = "
          f"{mp.nstr(mp.mpf(pa['lim_q']) - mp.mpf(st['a1q']), 4)}")
    return hr


def extrap(show=True):
    """The window fits of h7s7 against the stored rows at 10^2 to 10^6, in R (all three parts)."""
    st, R, c, parts = h7s7()
    hr, _, _, _ = high_rows()
    fits = window_fits(R, c)
    out = {}
    if show:
        print("extrap: h7s7 (half omega 7, psi S(7)); window fits of y = k^1.5 R on the 8 P2 nodes with k >= 300; "
              "R_rows - R_fit at the stored k (in R = k P_L1,N - A1 - B1/sqrt k - (C1 ln k + D1)/k)")
        for f, e in fits.items():
            print(f"  {f:8s} rms {mp.nstr(e['rms'], 3):9s} d0 {mp.nstr(e['d0'], 5):12s} I1 {mp.nstr(e['I1'], 10)}")
    for ks, row in hr.items():
        if "kPver_N" not in row:
            continue
        k = mp.mpf(ks)
        rr = ht.R_of(k, row["kTA"] + row["kTQ"] + row["kPver_N"], c)
        out[ks] = {"R": rr}
        for f, e in fits.items():
            out[ks][f] = rr - predict(f, e["sol"], k)
        if show:
            print(f"  k {ks:>8s}: R_rows {mp.nstr(rr, 8):16s}" +
                  "".join(f"  {f} {mp.nstr(out[ks][f], 4):11s}" for f in fits))
    return fits, out


def wide(extra=HIGH, show=True):
    """Each form fitted on the window's 8 nodes plus the stored rows at `extra` (all three parts)."""
    st, R, c, parts = h7s7()
    hr, _, _, _ = high_rows()
    _, _, pts = ht.grid_parts(R, c)
    sel = [p for p in pts if WINDOW[0] <= p[0] <= WINDOW[1]]
    add = []
    for ks in extra:
        k = mp.mpf(ks)
        row = hr[ks]
        add.append((k, k ** mp.mpf("1.5") * ht.R_of(k, row["kTA"] + row["kTQ"] + row["kPver_N"], c)))
    res = {}
    for f in FORMS:
        sol, rms = ht.fit(sel + add, f)
        res[f] = {"sol": sol, "rms": rms, "d0": sol[-1] if f.endswith("+d") else mp.mpf(0),
                  "resid": [(k, y - predict(f, sol, k) * k ** mp.mpf("1.5")) for k, y in sel + add]}
    if show:
        print(f"wide: the forms fitted on the window's 8 nodes plus the rows at k = {', '.join(extra)} "
              "(y = k^1.5 R; residuals in y at the added k)")
        for f, r in res.items():
            print(f"  {f:8s} rms {mp.nstr(r['rms'], 3):9s} d0 {mp.nstr(r['d0'], 5):12s} residuals at the added k: " +
                  ", ".join(mp.nstr(v, 4) for k, v in r["resid"][len(sel):]))
    return res


# The split of B1 and C1 among the parts (section 40; one electron exactly, helium to 2e-4 in B and 1 % in C).
SPLIT = {"kTA": (0, 2), "kTQ": (2, -1), "kPver_N": (-1, 0)}
PART_FORMS = {"EFGHI+D": ("EFGHI", lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s]),
              "EFGHI+D+d": ("EFGHI", lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k * s])}


def parts(show=True):
    """Each part's remainder R_X = k X - A_X - b_X B1/sqrt k - c_X C1 ln k/k, its D_X fitted (a sqrt k term in y),
    with and without the offset; fitted on the window, read at 10^5 and 10^6 (P_ver) and at 3 x 10^4 to 10^6 (T_A, T_Q)."""
    st, R, c, prt = h7s7()
    hr, _, _, _ = high_rows()
    A = {"kTA": mp.mpf(st["a1a"]), "kTQ": mp.mpf(st["a1q"]), "kPver_N": mp.mpf(0)}
    W = he_el1.he_el2.weights()
    out = {}
    for p, (bx, cx) in SPLIT.items():
        def Rx(k, v):
            return v - A[p] - bx * c["B1"] / mp.sqrt(k) - cx * c["C1"] * mp.log(k) / k
        pts = sorted((mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * Rx(mp.mpf(ks), prt[ks][p]))
                     for ks, (panel, _) in W.items() if panel == "P2")
        sel = [q for q in pts if WINDOW[0] <= q[0] <= WINDOW[1]]
        res = {}
        for name, (_, f) in PART_FORMS.items():
            M = mp.matrix([f(k, mp.sqrt(k), mp.log(k)) for k, _ in sel])
            sol, r = mp.qr_solve(M, mp.matrix([v for _, v in sel]))
            sol = list(sol)
            pred = {}
            for ks, row in hr.items():
                if p not in row or mp.mpf(ks) <= WINDOW[1]:
                    continue
                k = mp.mpf(ks)
                fit_y = mp.fsum(s * b for s, b in zip(sol, f(k, mp.sqrt(k), mp.log(k))))
                pred[ks] = Rx(k, row[p]) - fit_y / k ** mp.mpf("1.5")
            res[name] = {"sol": sol, "rms": r / mp.sqrt(len(sel)), "d0": sol[-1] if name.endswith("+d") else 0,
                         "D": sol[5], "miss": pred}
        out[p] = res
        if show:
            print(f"parts: {p}, B share {bx} B1, C share {cx} C1, D fitted; window fit, then R_rows - R_fit above 10^4")
            for name, r in res.items():
                print(f"  {name:10s} rms {mp.nstr(r['rms'], 3):9s} D {mp.nstr(r['D'], 7):12s} d0 {mp.nstr(r['d0'], 4):11s}"
                      + "".join(f"  k {ks}: {mp.nstr(v, 4)}" for ks, v in r["miss"].items()))
    return out


def part_points(p, c, st, prt, hr, high=True):
    """(k, y = k^1.5 R_X) of part p on the window's P2 nodes and, if high, at the stored k above 10^4 that have p."""
    bx, cx = SPLIT[p]
    A = {"kTA": mp.mpf(st["a1a"]), "kTQ": mp.mpf(st["a1q"]), "kPver_N": mp.mpf(0)}[p]

    def y(k, v):
        return k ** mp.mpf("1.5") * (v - A - bx * c["B1"] / mp.sqrt(k) - cx * c["C1"] * mp.log(k) / k)
    W = he_el1.he_el2.weights()
    pts = sorted((mp.mpf(ks), y(mp.mpf(ks), prt[ks][p])) for ks, (panel, _) in W.items() if panel == "P2" and ks in prt)
    pts = [q for q in pts if WINDOW[0] <= q[0] <= WINDOW[1]]
    if high:
        pts += sorted((mp.mpf(ks), y(mp.mpf(ks), row[p])) for ks, row in hr.items()
                      if p in row and mp.mpf(ks) > WINDOW[1])
    return pts


def lsq(pts, f):
    M = mp.matrix([f(k, mp.sqrt(k), mp.log(k)) for k, _ in pts])
    sol, r = mp.qr_solve(M, mp.matrix([v for _, v in pts]))
    sol = list(sol)
    res = [v - mp.fsum(s * b for s, b in zip(sol, f(k, mp.sqrt(k), mp.log(k)))) for k, v in pts]
    return sol, r / mp.sqrt(len(pts)), res


VARIANTS = {"EFGHI+D": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s],
            "EFGHI+D+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k * s],
            "EFGHI+D+B+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, k * s],
            "EFGHI+D+C+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, s * L, k * s],
            "EFGHIJ+D+d": lambda k, s, L: [1, L, L * L, 1 / s, L / s, 1 / k, s, k * s],
            "EFGHI+D+B+C": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L],
            "EFGHI+D+B+C+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L, k * s]}


def variants(show=True):
    """Each part of h7s7 on the window plus the stored rows above it, by forms with B's and C's share freed (a k and a
    sqrt k ln k term in y), a ln^2 k term (J), with and without the offset: d0 and the rms in y."""
    st, R, c, prt = h7s7()
    hr, _, _, _ = high_rows()
    out = {}
    for p in SPLIT:
        pts = part_points(p, c, st, prt, hr)
        out[p] = {}
        for name, f in VARIANTS.items():
            sol, rms, _ = lsq(pts, f)
            out[p][name] = {"rms": rms, "d0": sol[-1] if name.endswith("+d") else None}
        if show:
            print(f"variants: h7s7 {p}, window plus {len(pts) - 8} stored rows above 10^4: " + "   ".join(
                f"{n} rms {mp.nstr(r['rms'], 3)}" + (f" d0 {mp.nstr(r['d0'], 4)}" if r["d0"] is not None else "")
                for n, r in out[p].items()))
    return out


def window_parts(labels=("h7s7", "x7", "x8"), show=True):
    """Each part of rule HE-E1's sets on the window alone (8 nodes), EFGHI+D with and without the offset: d0."""
    mp.mp.dps = 30
    out = {}
    for lab in labels:
        st, _ = he_el1.load(lab)
        c = he_el1.psi_constants(7, st)
        prt = {kk: {p: mp.mpf(v) for p, v in row.items()} for kk, row in st["rows"].items()}
        out[lab] = {}
        for p in SPLIT:
            pts = part_points(p, c, st, prt, {}, high=False)
            r0 = lsq(pts, VARIANTS["EFGHI+D"])
            r1 = lsq(pts, VARIANTS["EFGHI+D+d"])
            out[lab][p] = {"d0": r1[0][-1], "rms_d": r1[1], "rms": r0[1]}
        if show:
            print(f"window_parts: {lab}: " + "   ".join(
                f"{p} d0 {mp.nstr(v['d0'], 4)} (rms {mp.nstr(v['rms'], 2)} -> {mp.nstr(v['rms_d'], 2)})"
                for p, v in out[lab].items()))
    return out


def total_D(show=True):
    """The total (rule's B1 and C1; D1 not subtracted, so the sqrt k term of y is D1 itself), D fitted, with and without
    the offset, on the window alone and with the rows at 10^5 and 10^6: the fitted D - the rule's D1, and d0."""
    st, R, c, prt = h7s7()
    hr, _, _, _ = high_rows()
    pts_w, pts_h = [], []
    for p in SPLIT:
        a = part_points(p, c, st, prt, hr)
        for i, (k, v) in enumerate(a):
            if k <= WINDOW[1] or str(int(k)) in HIGH:
                (pts_w if k <= WINDOW[1] else pts_h).append((i, k, v))
    def summed(lst):
        acc = {}
        for _, k, v in lst:
            acc.setdefault(k, []).append(v)
        return sorted((k, mp.fsum(vs)) for k, vs in acc.items() if len(vs) == 3)
    win, high = summed(pts_w), summed(pts_h)
    out = {}
    for label, pts in (("window", win), ("window + 1e5, 1e6", win + high)):
        out[label] = {}
        for name, (_, f) in PART_FORMS.items():
            sol, rms, res = lsq(pts, f)
            out[label][name] = {"dD": sol[5] - c["D1"], "d0": sol[6] if len(sol) > 6 else mp.mpf(0), "rms": rms,
                                "res_high": [r / k ** mp.mpf("1.5") for (k, _), r in zip(pts, res) if k > WINDOW[1]]}
            if show:
                r = out[label][name]
                print(f"total_D: {label:18s} {name:10s} rms {mp.nstr(rms, 3):9s} D - D1(rule) {mp.nstr(r['dD'], 5):10s} "
                      f"d0 {mp.nstr(r['d0'], 4):11s}" + (" residuals in R at 1e5, 1e6: " +
                                                        ", ".join(mp.nstr(v, 3) for v in r["res_high"]) if r["res_high"] else ""))
    return out


# --- after the stored records: one build of `half` at omega 7 (run 104), psi S(7) on its omega 5, 6 and 7 sub-bases ---
BUILD_SETS = {"h7s7": ("half", 7, 7), "h6s7": ("half", 6, 7), "h5s7": ("half", 5, 7)}
HIGH_KS = ("20000", "30000", "50000", "100000", "200000", "300000", "500000", "1000000", "2000000", "5000000",
           "10000000", "1" + "0" * 20, "1" + "0" * 24)          # the last two read each basis's own limits
BUILD_ROWS = os.path.join(HERE, "he_el1_offset_rows.json")
BUILD_TMP = "/tmp/w3c_el1_offset_rows"
BUILD_PKL = "/tmp/w3c_el1_offset_mats.pkl"
X8_ROWS = os.path.join(HERE, "he_el1_offset_x8_rows.json")
X8_PKL = "/tmp/w3c_el1_offset_x8_mats.pkl"


def build_grid():
    """The window's 8 P2 strings of G(12) (k >= 300) and HIGH_KS; the certified check at P2's top node."""
    W = he_el1.he_el2.weights()
    win = [ks for ks, (panel, _) in W.items() if panel == "P2" and mp.mpf(ks) >= WINDOW[0]]
    top = max(win, key=lambda s: mp.mpf(s))
    return win + list(HIGH_KS), top


def build(workers=2, build_workers=3, which="half7"):
    """HB0, Qm, S on `half` at omega 7 (he_pl1_fast.build, N 848) and po.py's exact H and S once; then rule HE-E1's row
    job (he_el1_rows._set_job, unchanged) for each set of BUILD_SETS on build_grid()'s k; rows into BUILD_ROWS.
    which="x8" (run 104, after the first push): the same on rule HE-E1's value basis, `halfx` at omega 8 (N 1 066),
    set x8 only, rows into X8_ROWS."""
    import multiprocessing as mpc
    import pickle
    import time
    import he_el1_rows as er
    import he_pl1_a as pa
    import he_pl2_ladder as hl
    F, po = er.F, pa.po
    mp.mp.dps = er.ea.DPS
    t0 = time.time()
    sets, big, rows_path, pkl = BUILD_SETS, ("half", 7), BUILD_ROWS, BUILD_PKL
    if which == "x8":
        sets, big, rows_path, pkl = {"x8": ("halfx", 8, 7)}, ("halfx", 8), X8_ROWS, X8_PKL
    fb = hl.basis(big[1], big[0], 4, 1, 1)
    pos = {F._pkey(f): m for m, f in enumerate(fb)}
    for label, (ladder, omega, _) in sets.items():
        assert not [f for f in hl.basis(omega, ladder, 4, 1, 1) if F._pkey(f) not in pos], label
    print(f"he_el1_offset build: {big[0]} at omega {big[1]}, N {len(fb)}; sets {sets}", flush=True)
    if os.path.exists(pkl):
        mats = pickle.load(open(pkl, "rb"))
        print(f"  HB0, Qm, S read from {pkl}", flush=True)
    else:
        mats, tb = F.build(fb, build_workers)
        print(f"  build of HB0, Qm, S in {tb:.0f} s", flush=True)
        pickle.dump(mats, open(pkl, "wb"))
    t1 = time.time()
    H, S = po.build_matrices(fb, 2, sign=-1, lam=1, upper_only=True)
    print(f"  po.py's H and S in {time.time() - t1:.0f} s", flush=True)
    er._G.update({"fb": fb, "pos": pos, "mats": mats, "H": H, "S": S})
    er.SETS, er.ROWS, er.grid = sets, BUILD_TMP, build_grid
    order = sorted(sets, key=lambda s: -sets[s][1])
    with mpc.get_context("fork").Pool(workers, maxtasksperchild=1) as pool:
        for label, txt, _ in pool.imap_unordered(er._set_job, order):
            print(txt, end="", flush=True)
    out = {label: json.load(open(os.path.join(BUILD_TMP, f"el1_{label}.json"))) for label in sets}
    json.dump(out, open(rows_path, "w"), indent=0)
    print(f"total {time.time() - t0:.0f} s; rows in {os.path.basename(rows_path)}", flush=True)


PARTS = ("kTA", "kTQ", "kPver_N")
LIMIT_KS = HIGH_KS[-2:]
FIT_HIGH = HIGH_KS[:-2]                     # 2 x 10^4 to 10^7: the rows above the window that the fits may use
WIDE_FORMS = {"EFGHI+D": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s],
              "EFGHI+D+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k * s],
              "EFGHI+D+B+C": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L],
              "EFGHI+D+B+C+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s, k, s * L, k * s]}


def built():
    """The build's rows: {set: {k string: {part: k X}}} and the stored json."""
    mp.mp.dps = 30
    js = json.load(open(BUILD_ROWS))
    return {s: {kk: {p: mp.mpf(v) for p, v in row.items()} for kk, row in js[s]["rows"].items()} for s in js}, js


def bsame():
    """The build's h7s7 against run 33's stored h7s7 at the window's 8 nodes, and its k = 0 parts."""
    rows, js = built()
    st, _ = he_el1.load("h7s7")
    d = max(abs(rows["h7s7"][kk][p] - mp.mpf(st["rows"][kk][p])) for kk in rows["h7s7"] if kk in st["rows"]
            for p in PARTS)
    d0 = max(abs(mp.mpf(js["h7s7"]["k0"][p]) - mp.mpf(st["k0"][p])) for p in ("TA", "TQ", "Pver_N"))
    print(f"bsame: the build's h7s7 against run 33's at the 8 window nodes: largest |difference| in k X {mp.nstr(d, 3)}; "
          f"at k = 0 {mp.nstr(d0, 3)}")
    return d, d0


def blimits():
    """Each basis's own limits: k X at k = 10^20 and 10^24 minus psi's A_X (A_A, A_Q; 0 for P_ver)."""
    rows, js = built()
    st, _ = he_el1.load("h7s7")
    A = {"kTA": mp.mpf(st["a1a"]), "kTQ": mp.mpf(st["a1q"]), "kPver_N": mp.mpf(0)}
    out = {}
    print("blimits: each basis's own limit lim k X_N - A_X (read at k = 1e24; in brackets the change from 1e20)")
    for s in BUILD_SETS:
        out[s] = {p: rows[s][LIMIT_KS[1]][p] - A[p] for p in PARTS}
        print(f"  {s}: " + "   ".join(f"{p} {mp.nstr(out[s][p], 6)} ({mp.nstr(rows[s][LIMIT_KS[1]][p] - rows[s][LIMIT_KS[0]][p], 2)})"
                                    for p in PARTS))
    return out


def bsteps(show=True):
    """The omega steps 5 -> 6 and 6 -> 7 (psi S(7) fixed) of each part at every k of the build, in k X."""
    rows, _ = built()
    ks = sorted((kk for kk in rows["h7s7"] if kk not in LIMIT_KS), key=lambda s: mp.mpf(s))
    out = {}
    if show:
        print("bsteps: Delta(k X) of the omega steps on half, psi S(7): 5 -> 6 | 6 -> 7, at each k")
    for kk in ks:
        out[kk] = {p: (rows["h6s7"][kk][p] - rows["h5s7"][kk][p], rows["h7s7"][kk][p] - rows["h6s7"][kk][p]) for p in PARTS}
        if show:
            print(f"  k {mp.nstr(mp.mpf(kk), 6):>9s}: " + "   ".join(
                f"{p} {mp.nstr(out[kk][p][0], 3):>10s} | {mp.nstr(out[kk][p][1], 3):>10s}" for p in PARTS))
    return out


def bwide(show=True, top=FIT_HIGH[-1]):
    """Per set and part: the forms fitted on the window's 8 nodes plus the build's rows from 2 x 10^4 to `top`."""
    rows, js = built()
    st, R = he_el1.load("h7s7")
    c = he_el1.psi_constants(7, st)
    hi = [kk for kk in FIT_HIGH if mp.mpf(kk) <= mp.mpf(top)]
    out = {}
    for s in BUILD_SETS:
        prt = rows[s]
        hr = {kk: prt[kk] for kk in hi}
        out[s] = {}
        for p in PARTS:
            win = {kk: v for kk, v in prt.items() if kk not in HIGH_KS}
            pts = part_points(p, c, st, win, hr)
            out[s][p] = {}
            for name, f in WIDE_FORMS.items():
                sol, rms, res = lsq(pts, f)
                out[s][p][name] = {"rms": rms, "d0": sol[-1] if name.endswith("+d") else None, "n": len(pts),
                                   "res": [(k, r / k ** mp.mpf("1.5")) for (k, _), r in zip(pts, res)]}
            if show:
                print(f"bwide {s} {p} (window + {len(hi)} rows to {mp.nstr(mp.mpf(top), 3)}): " + "   ".join(
                    f"{n} rms {mp.nstr(r['rms'], 3)}" + (f" d0 {mp.nstr(r['d0'], 4)}" if r["d0"] is not None else "")
                    for n, r in out[s][p].items()))
    return out


def stored_parts(label):
    st, _ = he_el1.load(label)
    return st, {kk: {p: mp.mpf(v) for p, v in row.items()} for kk, row in st["rows"].items()}


def part_step_I1(a="x7", b="x8", form="EFGHI"):
    """The change of rule HE-E1's estimate (form on the window, the rule's constants on psi S(7)) when one part's rows
    go from set a to set b on all of G(12) and the other two stay a's (section 119's `s2` split)."""
    mp.mp.dps = 30
    sa, pa_ = stored_parts(a)
    _, pb_ = stored_parts(b)
    c = he_el1.psi_constants(7, sa)
    base = he_el1.estimate({kk: (mp.fsum(pa_[kk][p] for p in PARTS),) for kk in pa_}, c, form=form)["I1"]
    out = {}
    for q in PARTS:
        R = {kk: (mp.fsum((pb_ if p == q else pa_)[kk][p] for p in PARTS),) for kk in pa_}
        out[q] = he_el1.estimate(R, c, form=form)["I1"] - base
    return out


def bratio(show=True):
    """The omega steps on the window by part: 5 -> 6 and 6 -> 7 on half (the build) and 7 -> 8 on halfx (run 33's x7, x8;
    the ladder step half -> halfx moves the window by under 10^-8), their ratios node by node, and what a geometric
    series with each ratio leaves beyond omega 8 in rule HE-E1's estimate: dI1(7 -> 8) r / (1 - r), dI1(7 -> 8) by part
    from part_step_I1 (EFGHI, the rule's form)."""
    rows, _ = built()
    _, p7 = stored_parts("x7")
    _, p8 = stored_parts("x8")
    win = sorted((kk for kk in rows["h7s7"] if kk not in HIGH_KS), key=lambda s: mp.mpf(s))
    dI = part_step_I1()
    out = {}
    for p in PARTS:
        s56 = [rows["h6s7"][kk][p] - rows["h5s7"][kk][p] for kk in win]
        s67 = [rows["h7s7"][kk][p] - rows["h6s7"][kk][p] for kk in win]
        s78 = [p8[kk][p] - p7[kk][p] for kk in win]
        r1 = [b / a for a, b in zip(s56, s67)]
        r2 = [b / a for a, b in zip(s67, s78)]
        rem = {name: dI[p] * r / (1 - r) for name, r in (("r(6,7)/(5,6) at 9584", r1[-1]), ("r(7,8)/(6,7) at 9584", r2[-1]),
                                                       ("r(7,8)/(6,7) at 429", r2[0]))}
        out[p] = {"s56": s56, "s67": s67, "s78": s78, "r1": r1, "r2": r2, "dI78": dI[p], "rem": rem}
        if show:
            print(f"bratio {p}: steps on the window (k 429 .. 9584) 5->6 {mp.nstr(s56[0], 3)} .. {mp.nstr(s56[-1], 3)}, "
                  f"6->7 {mp.nstr(s67[0], 3)} .. {mp.nstr(s67[-1], 3)}, 7->8 {mp.nstr(s78[0], 3)} .. {mp.nstr(s78[-1], 3)}; "
                  f"ratios 6->7 / 5->6 {mp.nstr(min(r1), 3)} .. {mp.nstr(max(r1), 3)}, 7->8 / 6->7 {mp.nstr(min(r2), 3)} .. "
                  f"{mp.nstr(max(r2), 3)}; dI1(7->8) {mp.nstr(dI[p], 4)}; left beyond omega 8: " +
                  ", ".join(f"{n} {mp.nstr(v, 3)}" for n, v in rem.items()))
    if show:
        for n in next(iter(out.values()))["rem"]:
            print(f"  sum of the parts left beyond omega 8 ({n}): {mp.nstr(mp.fsum(out[p]['rem'][n] for p in PARTS), 3)}")
    return out


def bwindow(show=True):
    """Each part of the build's three sets on the window alone (as window_parts on the stored sets): d0 of EFGHI+D+d."""
    rows, _ = built()
    st, _ = he_el1.load("h7s7")
    c = he_el1.psi_constants(7, st)
    out = {}
    for s in BUILD_SETS:
        win = {kk: v for kk, v in rows[s].items() if kk not in HIGH_KS}
        out[s] = {}
        for p in PARTS:
            pts = part_points(p, c, st, win, {}, high=False)
            r0, r1 = lsq(pts, VARIANTS["EFGHI+D"]), lsq(pts, VARIANTS["EFGHI+D+d"])
            out[s][p] = {"d0": r1[0][-1], "rms": r0[1], "rms_d": r1[1]}
        if show:
            print(f"bwindow {s}: " + "   ".join(f"{p} d0 {mp.nstr(v['d0'], 4)} (rms {mp.nstr(v['rms'], 2)} -> "
                                              f"{mp.nstr(v['rms_d'], 2)})" for p, v in out[s].items()))
    return out


def x8(show=True):
    """Rule HE-E1's value set x8 (`halfx` omega 8; build_x8): its rows against run 33's at the window's 8 nodes, its own
    limits, its step from x7 above the window (T_A, T_Q: run 29's stored halfx rows at 3 x 10^4 to 10^6), and each part on
    the window plus its rows to 10^6 and to 10^7 (d0 by form, as bwide)."""
    mp.mp.dps = 30
    js = json.load(open(X8_ROWS))["x8"]
    rows = {kk: {p: mp.mpf(v) for p, v in row.items()} for kk, row in js["rows"].items()}
    st, _ = he_el1.load("x8")
    c = he_el1.psi_constants(7, st)
    d = max(abs(rows[kk][p] - mp.mpf(st["rows"][kk][p])) for kk in rows if kk in st["rows"] for p in PARTS)
    A = {"kTA": mp.mpf(st["a1a"]), "kTQ": mp.mpf(st["a1q"]), "kPver_N": mp.mpf(0)}
    lim = {p: rows[LIMIT_KS[1]][p] - A[p] for p in PARTS}
    pa = json.load(open(os.path.join(HERE, "he_pl1_parts_rows", "halfx.json")))
    step = {ks: {p: rows[ks][p] - mp.mpf(pa[p][ks]) for p in ("kTA", "kTQ")} for ks in ("30000", "100000", "300000", "1000000")}
    out = {"same": d, "lim": lim, "step": step, "fits": {}}
    win = {kk: v for kk, v in rows.items() if kk not in HIGH_KS}
    for top in ("1000000", "10000000"):
        hr = {kk: rows[kk] for kk in FIT_HIGH if mp.mpf(kk) <= mp.mpf(top)}
        for p in PARTS:
            pts = part_points(p, c, st, win, hr)
            for name, f in WIDE_FORMS.items():
                sol, rms, _ = lsq(pts, f)
                out["fits"][(top, p, name)] = {"rms": rms, "d0": sol[-1] if name.endswith("+d") else None}
    if show:
        print(f"x8: rows against run 33's x8 at the window's 8 nodes: largest |difference| {mp.nstr(d, 3)}")
        print("  own limits lim k X_N - A_X: " + "   ".join(f"{p} {mp.nstr(v, 6)}" for p, v in lim.items()))
        print("  step x7 -> x8 above the window (x7: run 29's halfx rows): " + "   ".join(
            f"k {ks}: T_A {mp.nstr(v['kTA'], 3)}, T_Q {mp.nstr(v['kTQ'], 3)}" for ks, v in step.items()))
        for top in ("1000000", "10000000"):
            for p in PARTS:
                print(f"  x8 {p} (window + rows to {mp.nstr(mp.mpf(top), 2)}): " + "   ".join(
                    f"{n} rms {mp.nstr(r['rms'], 3)}" + (f" d0 {mp.nstr(r['d0'], 4)}" if r["d0"] is not None else "")
                    for (t, q, n), r in out["fits"].items() if t == top and q == p))
    return out


def main(argv):
    mode = argv[1] if len(argv) > 1 else "all"
    if mode in ("bratio", "built"):
        bratio()
    if mode == "build":
        build(*(int(a) for a in argv[2:4]))
        return
    if mode == "x8":
        x8()
        return
    if mode == "build_x8":
        build(1, int(argv[2]) if len(argv) > 2 else 4, which="x8")
        return
    if mode in ("bsame", "built"):
        bsame()
    if mode in ("blimits", "built"):
        blimits()
    if mode in ("bsteps", "built"):
        bsteps()
    if mode in ("bwindow", "built"):
        bwindow()
    if mode in ("bwide", "built"):
        bwide()
        bwide(top="1000000")
    if mode == "built":
        return
    if mode in ("same", "all"):
        same()
    if mode in ("extrap", "all"):
        extrap()
    if mode in ("wide", "all"):
        wide()
    if mode in ("parts", "all"):
        parts()
    if mode in ("variants", "all"):
        variants()
    if mode in ("window_parts", "all"):
        window_parts()
    if mode in ("total_D", "all"):
        total_D()


if __name__ == "__main__":
    main(sys.argv)
