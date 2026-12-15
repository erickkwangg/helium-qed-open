#!/usr/bin/env python3
"""Task N6c, run 1: compare the checker's committed numbers (commit f30e071, pushed before this script was
written) with the claim texts P-058 and P-066 (CLAIMS.md as of e2fff44), as far as step 1 of N6c goes.

Normalization: P-058 writes the per-excitation function as g(x) = x J(x), where J is this checker's function
(V_w = (f w^3 alpha^6/pi) J(x)); so a coefficient of x^-n in J is the claim's coefficient of x^-(n-1) in g.

Part B (marked POST-COMPARISON) computes three numbers only after reading the claims, to locate a mismatch:
the cumulative shares at all the claim's energies, the energy where half is reached, and the integral of
P-058(d) by an exact Mellin route. They are diagnostics, not blind numbers.
Output: n6c_compare_output.txt, n6c_compare.json.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []
ROWS = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def row(claim, item, theirs, mine, tol, note=""):
    ok = abs(mine - theirs) <= tol
    ROWS.append({"claim": claim, "item": item, "claim_value": theirs, "checker_value": mine, "tol": tol,
                 "agree": bool(ok), "note": note})
    say(f"  {claim:6s} {item:58s} claim {theirs:+.10g}  checker {mine:+.10g}  |diff| {abs(mine - theirs):.1e}"
        f"  tol {tol:.1e}  {'AGREE' if ok else 'DIFFER'} {note}")


ker = json.loads((HERE / "n6c_kernel.json").read_text())
fold = json.loads((HERE / "n6c_fold.json").read_text())

say("N6c run 1: comparison of the checker's step-1 numbers with the claim texts (typed in by the checker)")
say("A. Per-excitation function, exact coefficients (claim's g = x J)")
pi = math.pi
P1 = float(ker["J_rem_series_P"][1])
Q1 = float(ker["J_rem_series_Q"][1])
gam, ln2 = 0.5772156649015329, math.log(2)
row("P-058", "g: coefficient of 1/x^3 (pi/2)", pi / 2, pi / 2 if ker["J_near_exact"]["x^-4"] == "pi/2" else 0, 0)
row("P-058", "g: coefficient of 1/x^2 (-7/6)", -7 / 6, -7 / 6 if ker["J_near_exact"]["x^-3"] == "-7/6" else 0, 0)
row("P-058", "g: coefficient of 1/x (pi/2)", pi / 2, pi / 2 if ker["J_near_exact"]["x^-2"] == "pi/2" else 0, 0)
row("P-058", "g: alpha^7 constant minus ln2 - gamma (-193/165)", -193 / 165,
    float(sp.Rational(ker["c7_minus_ln2_minus_gamma"])), 0)
row("P-058", "rho: coefficient of x (-2 pi/3)", -2 * pi / 3, float(ker["J_rem_series_P"][0]), 1e-15)
row("P-058", "rho: coefficient of x^2 ln x (-92/105)", -92 / 105, Q1, 1e-15)
row("P-058", "rho: x^2 constant -(92/105)(ln2+gamma) + 17662/11025", -(92 / 105) * (ln2 + gam) + 17662 / 11025, P1,
    1e-14)
row("P-066", "far zone g: 1/x^4 (11/4)", 11 / 4, 11 / 4 if ker["far_zone_exact"]["x^-5"] == "11/4" else 0, 0)
row("P-066", "far zone g: 1/x^5 (-3 pi/2)", -3 * pi / 2, -3 * pi / 2 if ker["far_zone_exact"]["x^-6"] == "-3*pi/2" else 0, 0)
row("P-066", "far zone g: 1/x^6 (23/4)", 23 / 4, 23 / 4 if ker["far_zone_exact"]["x^-7"] == "23/4" else 0, 0)

say("B. Remainders beyond alpha^7 (alpha^7 m); tolerance = half a unit of the printed digit + the claim's u")
s10, s8 = fold["2^3S_Omega10"]["E_rem"], fold["2^3S_Omega8"]["E_rem"]
p10, p8 = fold["2^3P_Omega10"]["E_rem"], fold["2^3P_Omega8"]["E_rem"]
row("P-058", "2^3S remainder (Omega = 10)", -3.646486, s10, 0.5e-6 + 2.6e-6)
row("P-058", "2^3P remainder (Omega = 10)", -3.402550, p10, 0.5e-6 + 1.1e-5)
row("P-058", "2^3S Omega 8 -> 10 change (1.3e-6)", 1.3e-6, abs(s10 - s8), 0.05e-6)
row("P-058", "2^3P Omega 8 -> 10 change (5.6e-6)", 5.6e-6, abs(p10 - p8), 0.05e-6)
row("P-066", "2^3S total remainder in (c)", -3.646486, s10, 0.5e-6 + 2.6e-6)
row("P-066", "2^3P total remainder in (c)", -3.402550, p10, 0.5e-6 + 1.1e-5)

say("C. Shares of the remainder by core excitation energy (2^3S; claim: 2^3P within 0.1%)")
sh = fold["2^3S_split"]["shares"]
shp = fold["2^3P_split"]["shares"]
row("P-058", "2^3S share below 2 Z^2 hartree (2.8%)", 2.8, 100 * sh["below_2Z2"], 0.05)
row("P-058", "2^3S share below 10 Z^2 hartree (13.0%)", 13.0, 100 * sh["below_10Z2"], 0.05)
row("P-059", "share below 2 Z^2 hartree quoted in (f) (2.8%)", 2.8, 100 * sh["below_2Z2"], 0.05)
row("P-058", "2^3S share below 172 Z^2 ('half is reached at')", 50.0, 100 * sh["below_172Z2"], 0.2,
    "(the claim gives the energy, not a share; see part D)")
for key in ("below_2Z2", "below_10Z2", "below_172Z2"):
    row("P-058", f"2^3P share {key} minus 2^3S share (within 0.1%)", 0.0, 100 * (shp[key] - sh[key]), 0.1)

# ---------------------------------------------------------------------------------------------
# D. POST-COMPARISON diagnostics (computed after reading the claims)
# ---------------------------------------------------------------------------------------------
say("")
say("D. POST-COMPARISON diagnostics (computed after reading the claims; not blind)")
src = (HERE / "n6c_fold.py").read_text()
cut = src.index('(HERE / "n6c_fold.json").write_text')
ns = {"__name__": "n6c_fold_lib", "__file__": str(HERE / "n6c_fold.py")}
argv_saved = sys.argv
sys.argv = [str(HERE / "n6c_fold.py"), sys.argv[1] if len(sys.argv) > 1 else "/tmp/n6c_cache"]
OUT_saved = list(OUT)
exec(compile(src[:cut], str(HERE / "n6c_fold.py"), "exec"), ns)   # re-runs the fold (same numbers), no file writes
sys.argv = argv_saved
J_rem_np, dfdk, w_of_k = ns["J_rem_np"], ns["dfdk"], ns["w_of_k"]
Rn, Rw, ALPHA, Z = ns["Rn"], ns["Rw"], ns["ALPHA"], ns["Z"]
disc_w = np.concatenate([np.array(ns["wd"]), [ns["w_tail"]]])
disc_f = np.concatenate([np.array(ns["fd"]), [ns["f_tail"]]])
xg, wg = np.polynomial.legendre.leggauss(160)


def k_nodes(ka, kb):
    """Gauss-Legendre nodes and weights for k in [ka, kb] (kb = None: infinity), in v = ln k."""
    if kb is None:
        ks, ws = [], []
        for a_, b_ in ((0, 2), (2, 6), (6, 14), (14, 30), (30, 52)):
            vv = 0.5 * (a_ + b_) + 0.5 * (b_ - a_) * xg
            ks.append(ka * np.exp(vv))
            ws.append(0.5 * (b_ - a_) * wg * ka * np.exp(vv))
        return np.concatenate(ks), np.concatenate(ws)
    la = math.log(ka) if ka > 0 else -16.0
    lb = math.log(kb)
    vv = 0.5 * (la + lb) + 0.5 * (lb - la) * xg
    return np.exp(vv), 0.5 * (lb - la) * wg * np.exp(vv)


def piece(Wr, ka, kb):
    kk, ww = k_nodes(ka, kb)
    wv, fv = w_of_k(kk), dfdk(kk) * ww
    Tp = np.array([np.dot(fv * wv**3, J_rem_np(wv * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
    return float(np.dot(Wr * Tp, Rw)) / (2 * Z**3)


diag = {}
for state in ("2^3S", "2^3P"):
    st = ns["load_cached_state"](str(ns["CACHE"] / f"{state.replace('^', '')}_10.json"))
    Wr = ns["contact_weight"](st, Rn)
    Td = np.array([np.dot(disc_f * disc_w**3, J_rem_np(disc_w * ALPHA * Rv)) * ALPHA / math.pi for Rv in Rn])
    E_disc = float(np.dot(Wr * Td, Rw)) / (2 * Z**3)
    edges = [0.5, 1, 2, 5, 10, 50, 300, 1000, 1e4]
    cum, prev_k, acc = [], 0.0, E_disc
    for e in edges[1:]:
        kc = math.sqrt(2 * e - 1)
        acc += piece(Wr, prev_k, kc)
        cum.append(acc)
        prev_k = kc
    total = acc + piece(Wr, prev_k, None)
    shares = [E_disc / total] + [c / total for c in cum]
    say(f"  {state}: total {total:.7f}; cumulative shares below w = " +
        ", ".join(f"{e:g}: {100 * s_:.3f}%" for e, s_ in zip(edges, shares)) + " Z^2 hartree")
    # half point: bisection in e
    lo, hi = 100.0, 300.0
    E_low = E_disc + piece(Wr, 0.0, math.sqrt(2 * lo - 1))
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        Em = E_disc + piece(Wr, 0.0, math.sqrt(2 * mid - 1))
        if Em / total < 0.5:
            lo = mid
        else:
            hi = mid
    say(f"  {state}: half of the remainder from w below {0.5 * (lo + hi):.2f} Z^2 hartree")
    diag[state] = {"shares": dict(zip([str(e) for e in edges], shares)), "half_point_Z2": 0.5 * (lo + hi),
                   "total": total}

claimed = [0.3, 1.2, 2.8, 7.5, 13.0, 32.7, 57.4, 70.9, 87.5]
for e, c in zip([0.5, 1, 2, 5, 10, 50, 300, 1000, 1e4], claimed):
    row("P-058", f"POST: 2^3S cumulative share below {e:g} Z^2 hartree", c, 100 * diag["2^3S"]["shares"][str(e)],
        0.05, "(post-comparison)")
row("P-058", "POST: 2^3S energy where half is reached (172 Z^2)", 172, diag["2^3S"]["half_point_Z2"], 0.5,
    "(post-comparison)")

# P-058(d): int_0^oo x^-3/2 rho(x) dx = int x^-1/2 J_rem dx = pi * Itil(1/2) (Mellin; strip 0 < Re s < 1)
s_ = sp.Rational(1, 2)
Itil_half = -4 * sp.gamma(s_ - 6) * (s_ - 3) * (s_ - 5) * (s_**2 - 6 * s_ + 16) * sp.sin(sp.pi * s_ / 2) / 2**s_
integral = sp.nsimplify(sp.simplify(sp.pi * Itil_half))
a_c = sp.simplify(sp.Rational(3, 4) * sp.pi * 2 ** sp.Rational(7, 2) / (3 * sp.pi) * integral)
say(f"  P-058(d) integral by the Mellin route: pi*Itil(1/2) = {integral} = {sp.N(integral, 15)};"
    f" a_c = (3 pi/4) C (integral) = {sp.simplify(a_c)} = {sp.N(a_c, 15)}")
assert sp.simplify(a_c + 848 * sp.sqrt(2) * sp.pi ** sp.Rational(3, 2) / 231) == 0
# numerical check of the Mellin route with the checker's J_rem
with mp.workdps(20):
    num = mp.quad(lambda xx: xx ** -0.5 * float(J_rem_np(np.array([float(xx)]))[0]), [0, 1e-6, 1e-3, 1, 40, mp.inf])
say(f"  numerical int x^-1/2 J_rem dx with the checker's float64 J_rem: {mp.nstr(num, 12)}")
row("P-058", "POST: int x^-3/2 rho dx (-10.220654)", -10.220654, float(sp.N(integral, 20)), 0.5e-6, "(post-comparison)")
row("P-058", "POST: a_c (-28.908374965; exact -848 sqrt2 pi^3/2/231)", -28.908374965, float(sp.N(a_c, 20)), 0.5e-9,
    "(post-comparison)")

ct_path = HERE / "n6c_ct.json"
if ct_path.exists():
    ct = json.loads(ct_path.read_text())
    say("E. Class CT (n6c_ct.py, written after reading the claims: POST-COMPARISON, independent code path)")
    nz = sp.sympify(ct["near_zone"])
    xs = sp.Symbol("x", positive=True)
    nz = nz.subs(sp.Symbol("x"), xs)
    row("P-066", "POST: g_CT 1/x^3 (pi/2)", pi / 2, float(sp.expand(nz).coeff(xs, -4)), 1e-15, "(post-comparison)")
    row("P-066", "POST: g_CT 1/x^2 (-2/3)", -2 / 3, float(sp.expand(nz).coeff(xs, -3)), 1e-15, "(post-comparison)")
    row("P-066", "POST: g_CT 1/x (pi/8)", pi / 8, float(sp.expand(nz).coeff(xs, -2)), 1e-15, "(post-comparison)")
    row("P-066", "POST: g_CT ln x coefficient (2/15)", 2 / 15, float(sp.expand(nz * xs).coeff(sp.log(xs))), 1e-15,
        "(post-comparison)")
    row("P-066", "POST: g_CT x coefficient (-pi/48)", -pi / 48, float(sp.sympify(ct["J_CT_rem_0"])), 1e-15,
        "(post-comparison)")
    cs10, cs8 = ct["results"]["2^3S_Omega10"], ct["results"]["2^3S_Omega8"]
    cp10, cp8 = ct["results"]["2^3P_Omega10"], ct["results"]["2^3P_Omega8"]
    row("P-066", "POST: class-CT remainder 2^3S (-0.220625)", -0.220625, cs10, 0.5e-6 + 4e-7, "(post-comparison)")
    row("P-066", "POST: class-CT remainder 2^3P (-0.205982)", -0.205982, cp10, 0.5e-6 + 4e-7, "(post-comparison)")
    row("P-066", "POST: CT Omega 8 -> 10 change (< 4e-7), 2^3P", 0.0, abs(cp10 - cp8), 4e-7, "(post-comparison)")
    row("P-066", "POST: CT share of the total, 2^3S (6.05%)", 6.05, 100 * cs10 / s10, 0.005, "(post-comparison)")
    row("P-066", "POST: CT share of the total, 2^3P (6.05%)", 6.05, 100 * cp10 / p10, 0.005, "(post-comparison)")
    spl = ct["results"]["split"]
    for e, c, tol in (("2", 1.6, 0.05), ("10", 8.1, 0.05), ("100", 32.0, 0.5)):
        row("P-066", f"POST: CT share below {e} Z^2 hartree, 2^3S ({c}%)", c,
            100 * spl["2^3S"]["below"][e] / spl["2^3S"]["total"], tol, "(post-comparison)")
    row("P-066", "POST: CT below 10 Z^2 hartree, 2^3S (-0.01795)", -0.01795, spl["2^3S"]["below"]["10"], 0.5e-5 + 4e-7,
        "(post-comparison)")
    row("P-066", "POST: CT below 10 Z^2 hartree, 2^3P (-0.01697)", -0.01697, spl["2^3P"]["below"]["10"], 0.5e-5 + 4e-7,
        "(post-comparison)")

OUT[:] = OUT_saved +[l for l in OUT[len(OUT_saved):] if not l.startswith(("float64 J_rem", "discrete:", "sum rules",
                                                                           "  S(", "  Bethe", "T(R) on", "Test:",
                                                                           "  2s:", "  2p:", "  3d:", "2^3", "  split",
                                                                           "  cumulative"))]
n_ag = sum(r["agree"] for r in ROWS)
say("")
say(f"Summary: {n_ag} of {len(ROWS)} comparisons agree; differ: " +
    "; ".join(f"{r['claim']} {r['item']}" for r in ROWS if not r["agree"]))
(HERE / "n6c_compare.json").write_text(json.dumps({"rows": ROWS, "diagnostics": diag}, indent=1))
(HERE / "n6c_compare_output.txt").write_text("\n".join(OUT) + "\n")
