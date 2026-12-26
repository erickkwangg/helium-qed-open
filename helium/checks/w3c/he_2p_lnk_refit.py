"""The ln k / k^2 coefficient of P_pwf's parts for 2³P, refitted on run 80's stored rows (W3c run 81; NOTES.md section 97).

Run 80 (section 96) read c, the coefficient of ln k in W(k) = k [k T(k) - A1] (that is, of ln k / k^2 in T), from its
dense rows of P_pwf's delta psi part (form B) and Q part on the r2x channel ladder at omega 4 (`he_2p_xd.py qrows 4 r2x 4`,
stored as 'Q rows 4 r2x' in `he_2p_xd_rows.json`), by one form, a k + b sqrt k + c ln k + d + (e + f ln k)/sqrt k: the Q
part read -1.009 to -0.973 C1 and the delta psi part 2.10 to 2.28 C1, so their sum 1.13 to 1.27 C1, where the whole P_L1
must carry C1 (appendix A) and one electron splits as (delta psi, Q, P_ver) = (2, -1, 0) C1 (run 3's exact rows,
`hyd_pl1_lnk.py`; and run 29's 2³S rows, section 40, where T_A read 2.02 to 2.14 C1 without a ln k / k^1.5 term and
2.004 C1 with it, on k = 10^3 to 10^6).

This reads the same stored rows by several forms, to tell whether the delta psi part's excess over 2 C1 belongs to the
rows or to the fit:
  - which terms the rows need (residuals with and without each term),
  - b fixed at its one-electron value (0 for the delta psi part, 2 B1 for the Q part; run 29 and run 80),
  - a (the basis's offset of the large-k limit) free or fixed at the stored gap A1,N - A1,
  - c fixed at its one-electron value, and how much worse that fits.
No new row is made: the rows are run 80's. Every number is an estimate on a finite basis (a fit of rows on windows of
k); nothing is compared with the lead's or a published value. C1 and B1 are appendix A's on Phi(4), from run 80's stored
<delta3(r1) + delta3(r2)> = 2.51796449507 (he_2p_xd_output.txt, `he_2p_xd.delta_sum(4)`).

Run:  python3 helium/checks/w3c/he_2p_lnk_refit.py            (run 80's Q rows on r2x and r2)
      python3 helium/checks/w3c/he_2p_lnk_refit.py dpsi       (run 78's delta psi rows at omega 4 to 6)
      python3 helium/checks/w3c/he_2p_lnk_refit.py offset     (rows on two channel ladders: the basis offset)
      python3 helium/checks/w3c/he_2p_lnk_refit.py onset      (the delta psi offset's onset on five ladders)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = os.path.join(HERE, "he_2p_xd_rows.json")
Z = 2
DSUM4 = "2.51796449507"          # <delta3(r1) + delta3(r2)> on Phi(4), run 80 (he_2p_xd_output.txt line 83)
WINDOWS = ((100, 10000), (200, 30000), (100, 100000), (300, 100000), (1000, 100000))

TERMS = {
    "k": lambda k: k,
    "sqrt k": lambda k: mp.sqrt(k),
    "ln k": lambda k: mp.log(k),
    "1": lambda k: mp.mpf(1),
    "1/sqrt k": lambda k: 1 / mp.sqrt(k),
    "ln k/sqrt k": lambda k: mp.log(k) / mp.sqrt(k),
    "1/k": lambda k: 1 / k,
    "ln k/k": lambda k: mp.log(k) / k,
    "k^2": lambda k: k * k,          # run 81, for he_2p_ver_lnk: a constant offset of the part itself
}


def constants():
    mp.mp.dps = 30
    d = mp.mpf(DSUM4)
    return Z ** 3 * mp.pi * d, mp.sqrt(2) * Z ** 2 * mp.pi * d


def load(name="Q rows 4 r2x"):
    return json.load(open(ROWS))[name]


def points(r, key, kmin=100):
    """W(k) = k [k T - A1] of part `key` ('B', 'A', 'Q' or 'Q+B'), with A1 the part's direct value on Phi, and the
    stored basis offset a_N = A1,N - A1 (the rows' large-k limit minus the direct value)."""
    mp.mp.dps = 30
    if key == "Q+B":
        a1 = mp.mpf(r["A1 direct"]["Q"]) + mp.mpf(r["A1 direct"]["B"])
        lim = mp.mpf(r["limit"]["Q"]) + mp.mpf(r["limit"]["B"])

        def val(e):
            return mp.mpf(e["Q"]) + mp.mpf(e["B"])
    else:
        a1 = mp.mpf(r["A1 direct"][key])
        lim = mp.mpf(r["limit"][key])

        def val(e):
            return mp.mpf(e[key])
    pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["k"]) * val(e) - a1)) for e in r["rows"]
           if mp.mpf(e["k"]) >= kmin]
    return pts, lim - a1


def fit(pts, names, fixed=None):
    """Least squares W - sum(fixed) = sum_j c_j g_j(k) over the free terms `names` (normal equations at 30 digits);
    returns the coefficients by name (fixed ones included) and the largest residual."""
    fixed = fixed or {}
    y = mp.matrix([w - sum(v * TERMS[t](k) for t, v in fixed.items()) for k, w in pts])
    A = mp.matrix([[TERMS[t](k) for t in names] for k, _ in pts])
    c = mp.lu_solve(A.T * A, A.T * y)
    co = {t: c[j] for j, t in enumerate(names)}
    co.update(fixed)
    res = max(abs(sum(co[t] * TERMS[t](k) for t in co) - w) for k, w in pts)
    return co, res


def forms_for(key, c1, b1, gap):
    """The forms tried on part `key`: (label, free terms, fixed terms)."""
    b_one = {"B": 0, "A": 0, "Q": 2 * b1, "Q+B": 2 * b1}[key]
    c_one = {"B": 2 * c1, "A": 2 * c1, "Q": -c1, "Q+B": c1}[key]
    tail = ["1/sqrt k", "ln k/sqrt k"]
    return [
        ("run 80's: a, b, c, d, e, f free", ["k", "sqrt k", "ln k", "1"] + tail, {}),
        ("b fixed (one electron's)", ["k", "ln k", "1"] + tail, {"sqrt k": b_one}),
        ("b fixed, a fixed at the stored gap", ["ln k", "1"] + tail, {"sqrt k": b_one, "k": gap}),
        ("b fixed, no ln k/sqrt k", ["k", "ln k", "1", "1/sqrt k"], {"sqrt k": b_one}),
        ("b fixed, + 1/k", ["k", "ln k", "1"] + tail + ["1/k"], {"sqrt k": b_one}),
        ("b fixed, + (g + h ln k)/k", ["k", "ln k", "1"] + tail + ["1/k", "ln k/k"], {"sqrt k": b_one}),
        ("b and c fixed (one electron's)", ["k", "1"] + tail, {"sqrt k": b_one, "ln k": c_one}),
    ]


def table(name="Q rows 4 r2x", keys=("B", "Q", "Q+B"), windows=WINDOWS):
    c1, b1 = constants()
    r = load(name)
    out = {}
    for key in keys:
        pts, gap = points(r, key)
        for label, names, fixed in forms_for(key, c1, b1, gap):
            for lo, hi in windows:
                sel = [(k, w) for k, w in pts if lo <= k <= hi]
                if len(sel) <= len(names):
                    continue
                co, res = fit(sel, names, fixed)
                out[(key, label, lo, hi)] = {"c/C1": co["ln k"] / c1, "b/B1": co["sqrt k"] / b1, "a": co["k"],
                                              "gap": gap, "res": res, "n": len(sel)}
    return out


DSUM = {4: DSUM4, 5: "2.51764592149", 6: "2.51774369932"}   # run 80's he_2p_xd_output.txt, lines 83 to 85
DPSI_ROWS = (("r2_w4_dense", 4), ("half_w4_dense", 4), ("r2_w5_dense", 5), ("r2_w6_dense", 6))
DPSI_FORMS = (("b = 0 (run 80's lnk form)", ["k", "ln k", "1"] + ["1/sqrt k", "ln k/sqrt k"]),
              ("b = 0, + 1/k", ["k", "ln k", "1", "1/sqrt k", "ln k/sqrt k", "1/k"]),
              ("b = 0, + (g + h ln k)/k", ["k", "ln k", "1", "1/sqrt k", "ln k/sqrt k", "1/k", "ln k/k"]))


def dpsi_table(rows=DPSI_ROWS, keys=("B0", "Bp", "A0", "Ap"), windows=WINDOWS):
    """Run 78's stored rows of P_pwf's delta psi part itself (he_2p_pwf_ps_rows; run 69's delta psi set '0' and with
    psteep_set 'p', forms B and A) at omega 4 to 6, W = k [k T_d - A1] with b = 0 (run 80's `lnk` form, which has no
    sqrt k term) and with the 1/k terms added; c in units of appendix A's C1 on Phi(omega)."""
    import he_2p_pwf_ps_fit as pf
    mp.mp.dps = 30
    out = {}
    for name, om in rows:
        c1 = Z ** 3 * mp.pi * mp.mpf(DSUM[om])
        r = pf.load(name)
        for key in keys:
            a1 = mp.mpf(r["A1 direct"][key])
            pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e["k"]) * mp.mpf(e[key]) - a1)) for e in r["rows"]
                   if mp.mpf(e["k"]) >= 100]
            for label, names in DPSI_FORMS:
                for lo, hi in windows:
                    sel = [(k, w) for k, w in pts if lo <= k <= hi]
                    if len(sel) <= len(names):
                        continue
                    co, res = fit(sel, names)
                    out[(name, key, label, lo, hi)] = {"c/C1": co["ln k"] / c1, "res": res}
    return out


def trapezoid(pts):
    return sum((k1 - k0) * (y0 + y1) / 2 for (k0, y0), (k1, y1) in zip(pts, pts[1:]))


def _rows_by_k(r):
    return {e["k"]: e for e in r["rows"]}


def offset_pair(ra, rb, key, kmax=10000):
    """Rows of one part on two channel ladders: k (T_a - T_b) at each common k, its ratio to the two bases' gap
    difference (lim k T - A1 direct), and its trapezoid integral over [0, kmax] on the common nodes (the change of I1's
    rows; the integrand of I1 is k P)."""
    mp.mp.dps = 30
    gap = (mp.mpf(ra["limit"][key]) - mp.mpf(ra["A1 direct"][key])) - (mp.mpf(rb["limit"][key]) - mp.mpf(rb["A1 direct"][key]))
    bk = _rows_by_k(rb)
    pts = [(mp.mpf(e["k"]), mp.mpf(e["k"]) * (mp.mpf(e[key]) - mp.mpf(bk[e["k"]][key]))) for e in ra["rows"] if e["k"] in bk]
    return {"gap difference": gap, "points": pts, "integral": trapezoid([(k, y) for k, y in pts if k <= kmax])}


def offsets():
    """The pairs of section 97: the delta psi part (run 69's set, form B) on r2 and `half` at omega 4 (run 78's rows),
    and the Q part and delta psi part on r2 and r2x at omega 4 (run 80's rows); r2x against r2xx (run 81's
    he_2p_pwf_gap rows) when they exist."""
    import he_2p_pwf_ps_fit as pf
    out = {"dpsi r2 - half (B0)": offset_pair(pf.load("r2_w4_dense"), pf.load("half_w4_dense"), "B0")}
    q = json.load(open(ROWS))
    for key in ("Q", "B"):
        out[f"{key} r2 - r2x"] = offset_pair(q["Q rows 4 r2"], q["Q rows 4 r2x"], key)
    gp = os.path.join(HERE, "he_2p_pwf_gap_rows.json")
    if os.path.exists(gp) and "4 r2xx" in json.load(open(gp)):
        g = json.load(open(gp))["4 r2xx"]
        for key in ("Q", "B"):
            out[f"{key} r2x - r2xx"] = offset_pair(q["Q rows 4 r2x"], g, key)
    return out


def onset_pairs():
    """The delta psi part (run 69's set, form B) on each channel ladder at omega 4 against `half`: k (T_X - T_half) over
    the gap difference at each common k, and the integral over [0, 1e4] over (gap difference x 1e4), the ratio a
    correction of I1 by gap x K would leave (section 97)."""
    import he_2p_pwf_ps_fit as pf
    half = pf.load("half_w4_dense")
    q = json.load(open(ROWS))
    gp = os.path.join(HERE, "he_2p_pwf_gap_rows.json")
    g = json.load(open(gp)) if os.path.exists(gp) else {}
    sets = {"r2": (pf.load("r2_w4_dense"), "B0"), "r2x": (q["Q rows 4 r2x"], "B"), "r4x": (q["Q rows 4 r4x"], "B")}
    for name in ("r2xx", "d4"):
        if f"4 {name}" in g:
            sets[name] = (g[f"4 {name}"], "B")
    hb = {"limit": {"B": half["limit"]["B0"]}, "A1 direct": {"B": half["A1 direct"]["B0"]},
          "rows": [{"k": e["k"], "B": e["B0"]} for e in half["rows"]]}
    out = {}
    for name, (r, key) in sets.items():
        ra = {"limit": {"B": r["limit"][key]}, "A1 direct": {"B": r["A1 direct"][key]},
              "rows": [{"k": e["k"], "B": e[key]} for e in r["rows"]]}
        v = offset_pair(ra, hb, "B")
        v["nodes"] = len([k for k, _ in v["points"] if k <= 10000])
        out[name] = v
    return out


def main(argv):
    if argv and argv[0] == "onset":
        print("W3c run 81: the delta psi part's rows on each channel ladder against `half` at omega 4: k (T_X - T_half) "
              "over the gap difference, and the integral over [0, 1e4] over (gap difference x 1e4) (NOTES.md section 97). "
              "Estimates.", flush=True)
        for name, v in onset_pairs().items():
            g = v["gap difference"]
            print(f"  {name}: gap difference {mp.nstr(g, 5)}; integral / (gap difference x 1e4) "
                  f"{mp.nstr(v['integral'] / (g * 10000), 4)} ({v['nodes']} nodes to 1e4); ratio at k = "
                  + ", ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y / g, 4)}" for k, y in v["points"] if k > 0), flush=True)
        return
    if argv and argv[0] == "offset":
        print("W3c run 81: the rows of P_pwf's parts on two channel ladders at omega 4: k (T_a - T_b), over the bases' gap "
              "difference, and its integral over [0, 1e4] (NOTES.md section 97). Estimates.", flush=True)
        for name, v in offsets().items():
            print(f"  {name}: gap difference {mp.nstr(v['gap difference'], 5)}; int_0^1e4 k dT dk {mp.nstr(v['integral'], 5)}"
                  f" (gap difference x 1e4: {mp.nstr(v['gap difference'] * 10000, 5)}); k dT / gap difference at k = "
                  + ", ".join(f"{mp.nstr(k, 6)}: {mp.nstr(y / v['gap difference'], 4)}" for k, y in v["points"] if k > 0),
                  flush=True)
        return
    if argv and argv[0] == "dpsi":
        print("W3c run 81: run 78's stored rows of P_pwf's delta psi part itself (he_2p_pwf_ps_rows), W = k [k T_d - A1] "
              "with b = 0, without and with 1/k terms; c over appendix A's C1 on Phi(omega) (NOTES.md section 97). "
              "Estimates.", flush=True)
        tab = dpsi_table()
        for name, _ in DPSI_ROWS:
            for key in ("B0", "Bp", "A0", "Ap"):
                for label, _ in DPSI_FORMS:
                    cells = [f"({lo}, {hi}) {mp.nstr(v['c/C1'], 5)} (res {mp.nstr(v['res'], 2)})"
                             for (nm, ky, lb, lo, hi), v in tab.items() if nm == name and ky == key and lb == label]
                    print(f"  {name} {key}, {label}: " + "; ".join(cells), flush=True)
        return
    names = argv or ["Q rows 4 r2x", "Q rows 4 r2"]
    c1, b1 = constants()
    print("W3c run 81: the ln k / k^2 coefficient c of P_pwf's parts for 2³P on run 80's stored rows (he_2p_xd_rows.json), "
          "W(k) = k [k T - A1] fitted by several forms; appendix A's C1 = "
          f"{mp.nstr(c1, 8)}, B1 = {mp.nstr(b1, 8)} on Phi(4) (NOTES.md section 97). Estimates (fits of rows on finite "
          "bases).", flush=True)
    for name in names:
        r = load(name)
        print(f"{name}: channels {r['channels']}, delta psi {r['dpsi']} ({r['N_dpsi']} functions)", flush=True)
        tab = table(name)
        for key in ("B", "Q", "Q+B"):
            _, gap = points(r, key)
            print(f"  {key} (stored gap a_N = A1,N - A1 = {mp.nstr(gap, 6)}):", flush=True)
            for label, _, _ in forms_for(key, c1, b1, gap):
                cells = []
                for lo, hi in WINDOWS:
                    v = tab.get((key, label, lo, hi))
                    if v is None:
                        continue
                    cells.append(f"({lo}, {hi}) c {mp.nstr(v['c/C1'], 5)} C1, b {mp.nstr(v['b/B1'], 4)} B1, "
                                 f"a {mp.nstr(v['a'], 3)}, res {mp.nstr(v['res'], 2)}")
                print(f"    {label}: " + "; ".join(cells), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
