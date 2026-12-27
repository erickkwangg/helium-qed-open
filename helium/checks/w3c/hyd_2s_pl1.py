"""W3c run 123: a one-electron test of section 138's scaled subtraction (its item 4): hydrogen-like 2s at Z = 2 against
1s/8 (NOTES.md section 139). One electron only: no helium state, no value of E_L1, no QED number.

Why. Section 43's direct check of appendix A's printed D1 subtracts a fit bias measured on He+(1s). Section 138 asked
whether that bias scales with the state's density at the nucleus, lambda; on section 43's 2³S rows (he_d1_scale.py)
the crude forms follow lambda and section 43's main form does not tell. Hydrogenic 2s at Z = 2 has 1s's local Z,
1/8 of its density at the nucleus and another energy (-Z^2/8 against -Z^2/2). If the bias scaled with the density,
the fits of W(2s) would move across the windows as 1s's bias/8; the line fit D_fit(W(2s))_w = c + mu' b_w (b_w He+'s
bias) would give mu' = 1/8. No exact D1 of 2s is needed: c takes it.

Definition and radial reduction: hyd_2p_pl1_tail.py's (YPP18 = arXiv:1808.00806v3, `eqL12` and `H4`, one electron;
P_L1(k) = (1/N)[2 <grad dphi|G|grad phi> + <G grad phi|(H4 - E4)|G grad phi>], G = (E - H - k)^-1, H4 = -p^4/8 +
(Z pi/2) delta^3(r)); for an s state grad phi and grad dphi live in l = 1 (as 1s), so its Rows class serves 2s
unchanged once the state's data exist. The 2s data, derived here in SymPy (no hand algebra):
    phi = (1 - beta r) e^(-beta r), beta = Z/2, E = -Z^2/8,
    E4 = -<p^4>/8 + (Z pi/2)|phi(0)|^2 (per norm) = -|p^2 phi|^2/(8N) + Z phi(0)^2/(8N) (radial norm N),
    dphi = e^(-beta r) [a/r + (b0 + b1 r) ln r + c0 + c1 r + c2 r^2 + c3 r^3], solving (E - H) dphi = (H4 - E4) phi
pointwise (r > 0) identically, with c0 fixed by <phi|dphi> = 0 (phi itself is the free homogeneous part).
The delta terms of H4 and of p^4 on an s state need a/r with a = Z phi(0)/4 (as for 1s: hyd_2p_pl1_tail.c0_1s); the
pointwise solution must give that a (checked). Constants: A1 = -2 <grad dphi|grad phi>/N exact; B1 = sqrt2 Z^5/8 and
C1 = Z^6/8, 1s's (hyd_2p_pl1_tail.exact_constants("1s")) times the density ratio |phi_2s(0)|^2/|phi_1s(0)|^2 = 1/8
(checked on the rows: a wrong B1 or C1 makes W run like sqrt k or ln k).

Rows: hyd_2p_pl1_tail.Rows on L240 (main; 2p's) and L200 (check), FLINT balls at 400 bits, at section 43's 15 k
(he_d1_gap.KS); record hyd_2s_pl1_rows.json. Fits: he_el1p_formula.fits (he_d1_gap's FORMS and WINDOWS, lsq at 30
digits) against section 43's He+ bias (he_el1p_formula.part_bias(None), hyd_el1's L96 rows).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_2s_pl1.py rows [WORKERS]   (the 2s rows, stored)
      OMP_NUM_THREADS=1 python helium/checks/w3c/hyd_2s_pl1.py high [WORKERS]   (2s and 1s on L240 at 16 k from 1e4 to
          1e10 for 2s's own D1, hyd_2s_pl1_high_rows.json)
      python helium/checks/w3c/hyd_2s_pl1.py fit      (output hyd_2s_pl1_output.txt; with the high rows, `direct`'s
          lines at its end: D1(2s) by a fit to 1e10, calibrated on 1s, and 2s's bias window by window)
Every number this file prints is an estimate in the sense of PREREGISTRATION.md section 2 (finite one-electron bases,
least-squares fits), except the exact constants.
"""
import functools
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402
import sympy as sp  # noqa: E402

import hyd_2p_pl1_tail as t  # noqa: E402
import he_el1p_formula as fm  # noqa: E402

r = t.r
ROWS = os.path.join(HERE, "hyd_2s_pl1_rows.json")
OUTPUT = os.path.join(HERE, "hyd_2s_pl1_output.txt")
Z_TEST = 2
LADDERS = ("L240", "L200")
KS = fm.KS


def lap0(h):
    """The radial Laplacian on an s-wave h(r): h'' + 2 h'/r."""
    return sp.diff(h, r, 2) + 2 * sp.diff(h, r) / r


@functools.lru_cache(maxsize=None)
def dphi_2s(Z):
    """(phi, E, E4, N, h = dphi, residual, overlap, a): the 2s perturbed function by the ansatz of the docstring."""
    Z = sp.Integer(Z)
    beta = Z / 2
    f = (1 - beta * r) * sp.exp(-beta * r)
    E = -Z ** 2 / 8
    sf = t.split(f, beta)
    N = t.pair(sf, sf, 0, 2 * beta)
    lf = t.split(lap0(f), beta)
    p4 = t.pair(lf, lf, 0, 2 * beta)
    E4 = sp.nsimplify(-p4 / (8 * N) + Z * f.subs(r, 0) ** 2 / (8 * N))
    a, b0, b1, c0, c1, c2, c3 = sp.symbols("a b0 b1 c0 c1 c2 c3")
    P = a / r + (b0 + b1 * r) * sp.log(r) + c0 + c1 * r + c2 * r ** 2 + c3 * r ** 3
    h = P * sp.exp(-beta * r)
    src = -lap0(lap0(f)) / 8 - E4 * f
    res = t.split(t.h2.a_op(h, 0, Z, E) - src, beta)
    sol = sp.solve(list(res.values()), [a, b0, b1, c1, c2, c3], dict=True)
    assert len(sol) == 1, sol
    h = h.subs(sol[0])
    ov = t.pair(t.split(h, beta), sf, 0, 2 * beta)
    cval = sp.solve(ov, c0)
    assert len(cval) == 1, cval
    h = sp.expand(h.subs(c0, cval[0]))
    residual = t.split(t.h2.a_op(h, 0, Z, E) - src, beta)
    overlap = sp.simplify(t.pair(t.split(h, beta), sf, 0, 2 * beta))
    return f, E, E4, sp.nsimplify(N), h, residual, overlap, sp.nsimplify(sol[0][a])


@functools.lru_cache(maxsize=None)
def state_2s(Z):
    """hyd_2p_pl1_tail.state's data for 2s: E, E4, N, beta and the l = 1 channel (W_1, u(grad phi), u(grad dphi))."""
    Zs = sp.Integer(Z)
    f, E, E4, N, h, _, _, _ = dphi_2s(Z)
    beta = Zs / 2
    W = t.h2.weights()
    uf, ud = sp.expand(sp.diff(f, r) / r), sp.expand(sp.diff(h, r) / r)
    ch = {1: (W["V1"], t.split(uf, beta), t.split(ud, beta), uf)}
    return {"name": "2s", "Z": Zs, "E": E, "E4": E4, "N": N, "beta": beta, "ch": ch, "g": None}


@functools.lru_cache(maxsize=None)
def exact_constants_2s(Z):
    """A1 = -2 <grad dphi|grad phi>/N exact (as hyd_2p_pl1_tail.exact_constants); B1, C1 = 1s's / 8; D1 unknown."""
    st = state_2s(Z)
    beta = st["beta"]
    A = sum(-2 * w * t.pair(dd, df, l, 2 * beta) for l, (w, df, dd, _) in st["ch"].items())
    p2 = sum(w * t.pair(df, df, l, 2 * beta) for l, (w, df, dd, _) in st["ch"].items())
    c1s = t.exact_constants("1s", Z)
    # W_1 multiplies both N's channel sums; the radial N of an s state carries W_1 = 1 (as 1s: N = mom(2, 2 beta))
    return {"A1": sp.nsimplify(sp.expand(A / st["N"])), "p2": sp.nsimplify(p2 / st["N"]),
            "B1": c1s["B1"] / 8, "C1": c1s["C1"] / 8}


class Rows2s(t.Rows):
    """hyd_2p_pl1_tail.Rows on the 2s state's data (its _build reads the module's `state`, routed here for '2s')."""

    def _build(self, ladder):
        orig = t.state
        t.state = lambda name, Z: state_2s(Z) if name == "2s" else orig(name, Z)
        try:
            super()._build(ladder)
        finally:
            t.state = orig


_JOB = None


def _kp_job(ks):
    v = _JOB.kp(ks)
    return ks, v.mid().str(60, radius=False), float(v.rad())


def rows_build(workers=2, path=ROWS):
    import multiprocessing as mpc
    global _JOB
    st = json.load(open(path)) if os.path.exists(path) else {
        "what": "k P_L1(k) of hydrogen-like 2s at Z = 2 at he_d1_gap.KS (section 43's 15 k), hyd_2p_pl1_tail.Rows on "
                "hyd_2s_pl1's 2s data (radial reduction, FLINT arb at 400 bits): [midpoint, ball radius] (W3c run 123)",
        "rows": {}, "seconds": {}}
    for lab in LADDERS:
        key = f"2s Z{Z_TEST} {lab}"
        if key in st["rows"]:
            continue
        t0 = time.time()
        _JOB = Rows2s("2s", Z_TEST, t.LADDERS[lab])
        tb = time.time() - t0
        with mpc.get_context("fork").Pool(workers) as pool:
            vals = pool.map(_kp_job, KS, chunksize=1)
        st["rows"][key] = {k: [a, rad] for k, a, rad in vals}
        st["seconds"][key] = {"build": round(tb, 1), "rows": round(time.time() - t0 - tb, 1)}
        print(f"{key}: build {tb:.0f} s, rows {time.time() - t0 - tb:.0f} s; max radius "
              f"{max(rad for _, _, rad in vals):.1e}", flush=True)
        with open(path, "w") as fh:
            json.dump(st, fh, indent=0)
    return st


def rows_2s(lab="L240", path=ROWS):
    d = json.load(open(path))["rows"][f"2s Z{Z_TEST} {lab}"]
    return {k: mp.mpf(d[k][0]) for k in KS}


def consts_2s_mp(Z=Z_TEST):
    c = exact_constants_2s(Z)
    with mp.workdps(60):
        return {n: mp.mpf(sp.N(c[n], 60)) for n in ("A1", "B1", "C1")}


def line_fit(bs, ys):
    import he_d1_gap as dg
    coef, rms = dg.lsq(bs, ys, [lambda b: 1, lambda b: b])
    return coef[0], coef[1], rms


def fit(path=ROWS, show=True, write=True):
    mp.mp.dps = 30
    lines = []

    def p(s=""):
        if show:
            print(s, flush=True)
        lines.append(s)

    f, E, E4, N, h, res, ov, a = dphi_2s(Z_TEST)
    p(f"hyd_2s_pl1 (W3c run 123): hydrogen-like 2s at Z = {Z_TEST} against 1s/8 (section 138's item 4)")
    p(f"  2s: phi = {f}, E = {E}, E4 = {E4} (-5 Z^4/128 = {sp.Rational(-5, 128) * Z_TEST ** 4}), N = {N}")
    p(f"  dphi = {h}")
    p(f"  residual of (E - H) dphi - (H4 - E4) phi: {res if res else 0}; <phi|dphi> = {ov}; 1/r coefficient a = {a} "
      f"(Z phi(0)/4 = {sp.Rational(Z_TEST, 4)})")
    c = consts_2s_mp()
    ce = exact_constants_2s(Z_TEST)
    p(f"  constants: A1 = {ce['A1']} = {mp.nstr(c['A1'], 15)}; B1 = sqrt2 Z^5/8 = {mp.nstr(c['B1'], 12)}; C1 = Z^6/8 = "
      f"{mp.nstr(c['C1'], 12)}; <p^2> = {ce['p2']} (Z^2/4 = {sp.Rational(Z_TEST ** 2, 4)})")
    F = rows_2s("L240", path)
    F2 = rows_2s("L200", path)
    W = fm.w_of(F, c)
    W2 = fm.w_of(F2, c)
    F1 = fm.one_rows("1s", fm.Z_IN, "L96")
    c1 = fm.one_constants("1s", fm.Z_IN)
    W1 = fm.w_of(F1, c1)
    p("\n  k        W(2s) L240          W(2s) L200 - L240   W(1s)/8 (He+ rows)   dW = W(2s) - W(1s)/8")
    for k in KS:
        p(f"  {k:>8s} {mp.nstr(W[k], 12):>18s} {mp.nstr(W2[k] - W[k], 3):>18s} {mp.nstr(W1[k] / 8, 12):>18s} "
          f"{mp.nstr(W[k] - W1[k] / 8, 10):>18s}")
    b1 = fm.part_bias(None)
    g = fm.fits(W, 0)
    g2 = fm.fits(W2, 0)
    dW = {k: W[k] - W1[k] / 8 for k in KS}
    gd = fm.fits(dW, 0)
    out = {}
    p("\n  per form: D_fit(W(2s)) on each window, its spread, the line fit D_fit = c + mu' b (b: He+'s bias, same form "
      "and window; density scaling gives mu' = 1/8), and the fits of dW (flat if the bias scales with the density)")
    for form in fm.FORMS:
        for tag, wins in (("to 1e4", [w for w in fm.WINDOWS if mp.mpf(w[1]) <= 10000]),
                          ("to 1e5", [w for w in fm.WINDOWS if mp.mpf(w[1]) <= 100000]), ("all", list(fm.WINDOWS))):
            ws = [w for w in wins if (form, w) in g]
            if len(ws) < 3:
                continue
            ds = [g[(form, w)][0] for w in ws]
            bs = [b1[(form, w)] for w in ws]
            cc, mu, rms = line_fit(bs, ds)
            dd = [gd[(form, w)][0] for w in ws]
            r8 = [ds[i] - bs[i] / 8 for i in range(len(ws))]
            lad = max(abs(g2[(form, w)][0] - g[(form, w)][0]) for w in ws)
            out[(form, tag)] = {"D": ds, "b": bs, "c": cc, "mu": mu, "rms": rms, "dW": dd, "r8": r8, "ladder": lad}
            p(f"  {form:42s} {tag} ({len(ws)} windows): D_fit {mp.nstr(min(ds), 5)} to {mp.nstr(max(ds), 5)} "
              f"(spread {mp.nstr(max(ds) - min(ds), 3)}); mu' = {mp.nstr(mu, 4)}, c = {mp.nstr(cc, 6)}, rms "
              f"{mp.nstr(rms, 2)}; D_fit - b/8 spread {mp.nstr(max(r8) - min(r8), 3)}; dW fits {mp.nstr(min(dd), 5)} "
              f"to {mp.nstr(max(dd), 5)}; L200 - L240 at most {mp.nstr(lad, 2)}")
    main = "D + a k + (E + F ln k)/sqrt(k) + G/k"
    p(f"\n  {main}, window by window (to 1e5): b (He+), D_fit(W(2s)), D_fit - b/8, D_fit - b")
    for w in [w for w in fm.WINDOWS if mp.mpf(w[1]) <= 100000]:
        d = g[(main, w)][0]
        p(f"    ({w[0]:>4s}, {w[1]:>6s}): {mp.nstr(b1[(main, w)], 6):>10s} {mp.nstr(d, 8):>14s} "
          f"{mp.nstr(d - b1[(main, w)] / 8, 8):>14s} {mp.nstr(d - b1[(main, w)], 8):>14s}")
    p("\n  B1 and C1 tested on the rows: the offset form plus free b sqrt(k) and c ln k (errors in B1 and C1) on all 15 k "
      "(100 to 1e6), for 2s and for He+ (whose B1 and C1 are exact; its b and c are the fit's own bias)")
    import he_d1_gap as dg
    cols = list(dg.FORMS[main]) + [lambda k: mp.sqrt(k), lambda k: mp.log(k)]
    xs = [mp.mpf(k) for k in KS]
    free = {}
    for name, Wx, cx in (("2s", W, c), ("He+ (1s)", W1, c1)):
        coef, rms = dg.lsq(xs, [Wx[k] for k in KS], cols)
        free[name] = (coef[-2], coef[-1])
        p(f"    {name:9s}: b = {mp.nstr(coef[-2], 3):>10s} ({mp.nstr(coef[-2] / cx['B1'], 2)} of B1), c = "
          f"{mp.nstr(coef[-1], 3):>10s} ({mp.nstr(coef[-1] / cx['C1'], 2)} of C1), rms {mp.nstr(rms, 2)}")
    out["free"] = free
    if write:
        with open(OUTPUT, "w", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    return out


# --- the direct D1 of 2s: rows to 1e10 ----------------------------------------------------------------------------------

HIGH_KS = ("10000", "20000", "50000", "100000", "200000", "500000", "1000000", "2000000", "5000000", "10000000",
           "30000000", "100000000", "300000000", "1000000000", "3000000000", "10000000000")
HIGH = os.path.join(HERE, "hyd_2s_pl1_high_rows.json")
D1_FORM = [lambda k: 1, lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / mp.sqrt(k), lambda k: 1 / k,
           lambda k: mp.log(k) / k, lambda k: 1 / k ** mp.mpf(1.5), lambda k: mp.log(k) / k ** mp.mpf(1.5)]
D1_FORM_NAME = "D + (E + F ln k)/sqrt(k) + (G + H ln k)/k + (I + J ln k)/k^1.5"


def high_build(workers=2, path=HIGH):
    """k P_L1 of 2s and 1s at Z = 2 on L240 at HIGH_KS (1e4 to 1e10), stored like rows_build's."""
    import multiprocessing as mpc
    global _JOB
    st = json.load(open(path)) if os.path.exists(path) else {
        "what": "k P_L1(k) of hydrogen-like 2s and 1s at Z = 2 on L240 at 16 k from 1e4 to 1e10, hyd_2p_pl1_tail.Rows "
                "(FLINT arb at 400 bits): [midpoint, ball radius] (W3c run 123, hyd_2s_pl1.py)", "rows": {}, "seconds": {}}
    for name in ("2s", "1s"):
        key = f"{name} Z{Z_TEST} L240"
        if key in st["rows"]:
            continue
        t0 = time.time()
        _JOB = (Rows2s if name == "2s" else t.Rows)(name, Z_TEST, t.LADDERS["L240"])
        with mpc.get_context("fork").Pool(workers) as pool:
            vals = pool.map(_kp_job, HIGH_KS, chunksize=1)
        st["rows"][key] = {k: [a, rad] for k, a, rad in vals}
        st["seconds"][key] = round(time.time() - t0, 1)
        print(f"{key}: {time.time() - t0:.0f} s; max radius {max(rad for _, _, rad in vals):.1e}", flush=True)
        with open(path, "w") as fh:
            json.dump(st, fh, indent=0)
    return st


def direct_d1(path=HIGH, lo="10000", hi="10000000000"):
    """D of D1_FORM fitted to W on (lo, hi) for 1s (exact D1 known: the fit's own error) and 2s: {name: (D, rms)}."""
    import he_d1_gap as dg
    d = json.load(open(path))["rows"]
    out = {}
    with mp.workdps(40):
        for name, c in (("1s", {n: mp.mpf(v) for n, v in fm.one_constants("1s", Z_TEST).items()}),
                        ("2s", consts_2s_mp())):
            ks = [k for k in HIGH_KS if mp.mpf(lo) <= mp.mpf(k) <= mp.mpf(hi)]
            F = {k: mp.mpf(d[f"{name} Z{Z_TEST} L240"][k][0]) for k in ks}
            W = fm.w_of(F, c, ks)
            coef, rms = dg.lsq([mp.mpf(k) for k in ks], [W[k] for k in ks], D1_FORM)
            out[name] = (coef[0], rms)
    return out


def direct(show=True, write=True):
    """The 2s fit bias on section 43's forms and windows with D1(2s) from direct_d1, against He+'s/8."""
    mp.mp.dps = 30
    lines = []

    def p(s=""):
        if show:
            print(s, flush=True)
        lines.append(s)

    c1 = fm.one_constants("1s", Z_TEST)
    res = {win: direct_d1(lo=win[0], hi=win[1]) for win in (("10000", "10000000000"), ("100000", "10000000000"),
                                                          ("10000", "1000000000"))}
    p(f"\ndirect D1 of 2s (rows of 1s and 2s at Z = 2 on L240 at 16 k from 1e4 to 1e10; {D1_FORM_NAME}):")
    for win, v in res.items():
        p(f"  window ({win[0]}, {win[1]}): 1s D_fit - exact D1 = {mp.nstr(v['1s'][0] - c1['D1'], 3)} (rms "
          f"{mp.nstr(v['1s'][1], 2)});  2s D_fit = {mp.nstr(v['2s'][0], 8)} (rms {mp.nstr(v['2s'][1], 2)})")
    d1 = res[("10000", "10000000000")]["2s"][0]
    spread = max(abs(v["2s"][0] - d1) for v in res.values())
    err1 = max(abs(v["1s"][0] - c1["D1"]) for v in res.values())
    p(f"  so D1(2s) = {mp.nstr(d1, 7)} +- {mp.nstr(max(spread, err1), 2)} (the larger of the windows' spread and 1s's "
      f"error; an estimate)")
    c = consts_2s_mp()
    W = fm.w_of(rows_2s("L240"), c)
    g = fm.fits(W, d1)
    b1 = fm.part_bias(None)
    out = {"D1": d1, "u": max(spread, err1), "bias": {}}
    p("  the 2s bias D_fit - D1(2s) on section 43's two forms with G/k, against He+'s bias / 8 (density scaling)")
    for form in (S_MAIN, S_SHORT):
        for w in fm.WINDOWS:
            if (form, w) not in g:
                continue
            out["bias"][(form, w)] = g[(form, w)][0]
            p(f"    {form:38s} ({w[0]:>4s}, {w[1]:>7s}): 2s bias {mp.nstr(g[(form, w)][0], 4):>10s}   He+ bias / 8 "
              f"{mp.nstr(b1[(form, w)] / 8, 4):>10s}   ratio {mp.nstr(g[(form, w)][0] / (b1[(form, w)] / 8), 3)}")
    if write:
        with open(OUTPUT, "a", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    return out


# --- appendix A's printed D1 reduced to one electron on an s state (section 9's reading) ------------------------------

def _s_state(name, Z):
    """(f, h = dphi, beta, E, E4, N) of hydrogen-like 1s or 2s, exact (1s: hyd_2p_pl1_tail.state's data)."""
    Zs = sp.Integer(Z)
    if name == "2s":
        f, E, E4, N, h, _, _, _ = dphi_2s(Z)
        return f, h, Zs / 2, E, E4, N
    st = t.state("1s", Z)
    f = sp.exp(-Zs * r)
    return f, sp.expand(st["g"] * f), Zs, st["E"], st["E4"], st["N"]


@functools.lru_cache(maxsize=None)
def printed_d1_s(name, Z):
    """Appendix A's final D1 (he_d1.py's transcription of YPP18 v3, source lines 735 to 766) read for one electron as
    section 9 read it for 1s: every term with electron 2 or r12 dropped, E4(<2/r> - 4E) -> -4 E E4, on an s state:
        T1 = -2 Z <dphi_A|K phi>/N, dphi_A = dphi + (Q - <Q>) phi, Q = -Z/(4r), K phi = f'/r^2 (r/r^3 . grad on s);
        T2 = -4 E E4;   T3 = <(Z/r)(E - V)^2> = Z [E^2 <1/r> + 2 E Z <1/r^2> + Z^2 <1/r^3>_reg];
        T4 = -<X>/2, <X> = Z^2 E <1/r^2> + Z^3 <1/r^3>_reg - (Z^2/2) <|grad phi|^2/r^2>;
        T5 = [E + Z^2 (-7 + 9 ln 2)] Z <pi delta3(r)>  (the delta bracket);
        Tp = (Z/2) <p pi delta3(r) p> = (Z/2) pi |grad phi(0)|^2 / (4 pi N): kept in the plain reading, 0 in the
             projected one (L = 0 between the p's; grad phi is a p wave);
    <1/r^3>_reg = lim_a <theta(r - a)/r^3 + 4 pi delta3(r)(gamma + ln a)> = [-q0 ln(2 beta) + sum_p>=1 q_p (p-1)!/
    (2 beta)^p]/N for f^2 = e^(-2 beta r) sum_p q_p r^p. Exact (SymPy)."""
    Zs = sp.Integer(Z)
    f, h, beta, E, E4, N = _s_state(name, Z)
    sf = t.split(f, beta)
    avg = lambda g: t.pair(t.split(g, beta), sf, 0, 2 * beta) / N          # <phi|g/f ... > for g = (function) * f
    inv_r = avg(f / r)
    inv_r2 = avg(f / r ** 2)
    q = t.split(sp.expand(f ** 2 * sp.exp(beta * r)), beta)                # f^2 = e^(-2 beta r) sum q_p r^p
    reg3 = 0
    for (pp, j), qq in q.items():
        assert j == 0
        reg3 += -qq * sp.log(2 * beta) if pp == 0 else qq * sp.factorial(pp - 1) / (2 * beta) ** pp
    reg3 = reg3 / N
    fp = sp.diff(f, r)
    grad2_r2 = t.pair(t.split(fp / r, beta), t.split(fp / r, beta), 0, 2 * beta) / N
    hA = sp.expand(h - Zs / (4 * r) * f + Zs / 4 * inv_r * f)
    T1 = -2 * Zs * t.pair(t.split(hA, beta), t.split(fp / r ** 2, beta), 0, 2 * beta) / N
    T2 = -4 * E * E4
    T3 = Zs * (E ** 2 * inv_r + 2 * E * Zs * inv_r2 + Zs ** 2 * reg3)
    T4 = -(Zs ** 2 * E * inv_r2 + Zs ** 3 * reg3 - Zs ** 2 / 2 * grad2_r2) / 2
    pi_delta = f.subs(r, 0) ** 2 / (4 * N)                                   # <pi delta3(r)> (radial N, 4 pi out)
    T5 = (E + Zs ** 2 * (-7 + 9 * sp.log(2))) * Zs * pi_delta
    Tp = Zs / 2 * fp.subs(r, 0) ** 2 / (4 * N)
    terms = {k: sp.nsimplify(sp.expand(v)) if v.is_Rational else sp.expand(v)
             for k, v in (("T1", T1), ("T2", T2), ("T3", T3), ("T4", T4), ("T5", T5), ("Tp", Tp))}
    terms["projected"] = sp.expand(T1 + T2 + T3 + T4 + T5)
    terms["plain"] = sp.expand(terms["projected"] + Tp)
    return terms


def formula_check(show=True, write=True):
    """The printed D1 (both readings) on 1s against section 9's closed form, and on 2s against direct_d1's D1(2s)."""
    lines = []

    def p(s=""):
        if show:
            print(s, flush=True)
        lines.append(s)

    p("\nappendix A's printed D1 read for one electron (section 9's reading), on 1s and 2s at Z = 2:")
    Zs = sp.Integer(Z_TEST)
    sec9 = Zs ** 6 * (-sp.Rational(11, 2) + 7 * sp.log(2) - 2 * sp.log(Zs))
    out = {}
    for name in ("1s", "2s"):
        d = printed_d1_s(name, Z_TEST)
        out[name] = d
        p(f"  {name}: " + ", ".join(f"{k} {sp.N(d[k], 12)}" for k in ("T1", "T2", "T3", "T4", "T5", "Tp")))
        p(f"      projected reading {sp.expand_log(sp.simplify(d['projected']), force=True)} = {sp.N(d['projected'], 15)}; plain "
          f"{sp.N(d['plain'], 15)}")
    p(f"  1s: projected minus section 9's Z^6 (-11/2 + 7 ln 2 - 2 ln Z): {sp.simplify(out['1s']['projected'] - sec9)}")
    dd = direct(show=False, write=False)
    with mp.workdps(30):
        pr = mp.mpf(str(sp.N(out["2s"]["projected"], 40)))
        pl = mp.mpf(str(sp.N(out["2s"]["plain"], 40)))
        p(f"  2s: the rows' D1(2s) = {mp.nstr(dd['D1'], 9)} +- {mp.nstr(dd['u'], 2)} (direct_d1); minus the projected "
          f"reading {mp.nstr(dd['D1'] - pr, 3)}; minus the plain reading {mp.nstr(dd['D1'] - pl, 4)}")
        out["rows_minus_projected"] = dd["D1"] - pr
    if write:
        with open(OUTPUT, "a", encoding="utf-8") as fh:
            fh.write("\n".join(lines) + "\n")
    return out


S_MAIN = "D + a k + (E + F ln k)/sqrt(k) + G/k"
S_SHORT = "D + (E + F ln k)/sqrt(k) + G/k"


if __name__ == "__main__":
    if sys.argv[1] == "rows":
        rows_build(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    elif sys.argv[1] == "fit":
        fit()
        if os.path.exists(HIGH):
            direct()
            formula_check()
    elif sys.argv[1] == "high":
        high_build(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    elif sys.argv[1] == "derive":
        f, E, E4, N, h, res, ov, a = dphi_2s(Z_TEST)
        print(E4, N, h, res, ov, a, exact_constants_2s(Z_TEST))
