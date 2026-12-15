#!/usr/bin/env python3
"""N2b (lead, exploratory, DEVIATIONS.md D-007): N1's complete retardation function at 1/Z^1, subtracted
from the all-order data, and R2's analysis redone with R2's own code paths.

Estimates throughout (PREREGISTRATION.md section 2). Nothing here is certified.

1. The function. N1 (claims P-054, P-055) gives the complete two-photon exchange between a polarizable 1s core
   and a static outer electron (classes T + SS + CT, equal to the Au-Feinberg-Sucher potential) as
       E = (2Z/(3 pi^2)) <4 pi delta^3(r1) F(Z^2 alpha r2)/r2>  alpha^7 m,
   with F = T (everything beyond alpha^6), Phi7 (the alpha^7 truncation: log + constant) or R = T - Phi7
   (the remainder beyond alpha^7). n1_tgrid.json holds T and R on 41 points s = 1e-4 ... 10.
2. At 1/Z^1 the wave function is the antisymmetrized product of hydrogenic orbitals of charge Z; nothing is
   fitted. With x = Z r2 and xa = Z alpha (so s = xa * x), in units of m alpha^2 (Z alpha)^5 (R2's unit):
       2^3S (1s2s triplet):  dG(xa) = (2/(3 pi^2)) Int x [(1 - x/2) e^{-x/2} - e^{-x}]^2 R(xa x) dx
                             (the e^{-x} term is electron exchange: psi(0, r2) contains phi_2s(0) phi_1s(r2));
       2^3S, direct only:    dG(xa) = (2/(3 pi^2)) Int x (1 - x/2)^2 e^{-x} R(xa x) dx;
       2^3P (any J):         dG(xa) = (1/(18 pi^2)) Int x^3 e^{-x} R(xa x) dx   (phi_2p(0) = 0: no exchange term).
   The potential is spin-independent, so 2^3P_0 and 2^3P_2 get the same dG.
3. R2's fits (helium/allorder-crosscheck/analysis/r2_analysis.py, imported, not changed): G_nlog(Z) from R2's
   reconstruct(), minus lam * dG(Z alpha); then R2's fit_variant, admissible, primary and classify (plan
   helium/approaches/A3_hb_analysis_plan.md as committed in 6c36296). lam = 1 is the parameter-free case.
   Everything beyond R2's rules (lam scans, the subtraction's own uncertainty) is labelled as such.

Interpolation of R in ln s: local 6-point Lagrange, as N1's n1_averages.py (4-point printed as an error
estimate); below the grid the matched sqrt(s) tail, above it the far-zone 1/s law of T (weight there < 1e-10).
Quadrature: Gauss-Legendre on every grid interval (double precision; the interpolant is one polynomial there).

Run from the repository root:   python3 helium/derivation/n2b/n2b_subtract.py      (about 1 minute)
Writes n2b_subtract_output.txt and n2b_subtract.json next to this file.
"""
import importlib.util
import json
import pathlib
import sys
import time

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


R2 = load("r2_analysis_for_n2b", ROOT / "helium/allorder-crosscheck/analysis/r2_analysis.py")
GRID = json.load(open(ROOT / "helium/derivation/n1/n1_tgrid.json"))
G = GRID["grid"]
LNK0 = float(GRID["lnk0"]) if "lnk0" in GRID else 2.984128555765498
LS = np.array([np.log(float(r["s"])) for r in G])
S = np.exp(LS)
HSTEP = LS[1] - LS[0]
EULER = float(mp.euler)
A_C = float(-848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231)      # half-power coefficient of R (RV2, N1; exact)


def phi7_total(s):
    """alpha^7 truncation of the complete T (N1, n1_tgrid.py): (22 pi/15)[ln s + ln(k0/2) + ln 2 + gamma - 193/165]."""
    return 22 * np.pi / 15 * (np.log(s) + LNK0 - np.log(2) + np.log(2) + EULER - 193 / 165)


def phi7_rv1(s):
    """alpha^7 truncation of RV1's mechanism (RV1 FINDINGS 3.1): (4 pi/3)[ln s + ln(k0/2) + (11/10) ln 2 + gamma - 17/15]."""
    return 4 * np.pi / 3 * (np.log(s) + LNK0 - np.log(2) + 1.1 * np.log(2) + EULER - 17 / 15)


REM = {"total": np.array([float(r["remainder_total"]) for r in G]),
       "rv1": np.array([float(r["T_RV1_mechanism"]) for r in G]) - phi7_rv1(S)}
T_LAST = {"total": float(G[-1]["T_total"]), "rv1": float(G[-1]["T_RV1_mechanism"])}
PHI7 = {"total": phi7_total, "rv1": phi7_rv1}


def rem(s, which="total", npts=6):
    """Remainder beyond alpha^7, R(s), interpolated in ln s (vectorized; as n1_averages.interp/rem_total)."""
    s = np.atleast_1d(np.asarray(s, dtype=float))
    out = np.empty_like(s)
    vals = REM[which]
    x = np.log(s)
    lo_mask, hi_mask = x < LS[0], x > LS[-1]
    mid = ~(lo_mask | hi_mask)
    out[lo_mask] = vals[0] * np.sqrt(s[lo_mask] / S[0])                     # matched sqrt tail
    out[hi_mask] = T_LAST[which] * S[-1] / s[hi_mask] - PHI7[which](s[hi_mask])   # far-zone 1/s law of T
    xm = x[mid]
    j = np.floor((xm - LS[0]) / HSTEP).astype(int)
    lo = np.clip(j - npts // 2 + 1, 0, len(LS) - npts)
    tot = np.zeros_like(xm)
    for a in range(npts):
        w = np.ones_like(xm)
        for b in range(npts):
            if b != a:
                w *= (xm - LS[lo + b]) / (LS[lo + a] - LS[lo + b])
        tot += w * vals[lo + a]
    out[mid] = tot
    return out


GLX, GLW = np.polynomial.legendre.leggauss(40)


def integrate(f, xa, xmax=250.0):
    """Int_0^xmax f(x) dx with breakpoints at the grid nodes x_k = s_k/xa (and a few beyond)."""
    nodes = [0.0, S[0] / xa / 4] + [sk / xa for sk in S] + [S[-1] / xa * 2, S[-1] / xa * 4]
    nodes = sorted(set([n for n in nodes if n < xmax] + [1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, xmax]))
    tot = 0.0
    for a, b in zip(nodes[:-1], nodes[1:]):
        xs = 0.5 * (b - a) * GLX + 0.5 * (b + a)
        tot += 0.5 * (b - a) * np.sum(GLW * f(xs))
    return tot


WEIGHTS = {   # 1/Z^1 weights w(x) with dG = Int w(x) R(xa x) dx (module docstring, item 2)
    "S_antisym": lambda x: 2 / (3 * np.pi**2) * x * ((1 - x / 2) * np.exp(-x / 2) - np.exp(-x))**2,
    "S_direct": lambda x: 2 / (3 * np.pi**2) * x * (1 - x / 2)**2 * np.exp(-x),
    "P": lambda x: 1 / (18 * np.pi**2) * x**3 * np.exp(-x),
}
STATE_WEIGHT = {"2^3S_1": "S_antisym", "2^3P_0": "P", "2^3P_2": "P"}


def dG(xa, weight, which="total", npts=6):
    w = WEIGHTS[weight]
    return integrate(lambda x: w(x) * rem(xa * x, which, npts), xa)


def part1_checks():
    say("Part 1. Checks of the interpolation and of the normalization")
    say("-" * 100)
    # (a) the interpolant against N1's own (mpmath) interpolation at a few points
    n1a = load("n1_averages_for_n2b", ROOT / "helium/derivation/n1/n1_averages.py")
    worst = 0.0
    for s in (3e-5, 1.234e-3, 0.0823, 0.5, 3.3, 9.9, 25.0):
        mine, theirs = rem(s)[0], float(n1a.rem_total(mp.mpf(s)))
        worst = max(worst, abs(mine - theirs))
    say(f"  (a) R(s) here against N1's n1_averages.rem_total at 7 points (3e-5 ... 25): max |difference| {worst:.1e}")
    assert worst < 1e-12
    # (b) N1's hydrogenic averages (charge-1 outer orbital, Z = 2 core): P-055(b) remainders 2s -3.0340, 2p -3.2481
    alpha = 1 / 137.035999084
    out = {}
    for nm, u2, ref in (("2s", lambda r: 0.5 * r**2 * (1 - r / 2)**2 * np.exp(-r), -3.0340),
                        ("2p", lambda r: r**4 * np.exp(-r) / 24, -3.2481),
                        ("3d", lambda r: (4 / (81 * np.sqrt(30)))**2 * r**6 * np.exp(-2 * r / 3), -1.9386)):
        v = 4 * 2**4 / (3 * np.pi**2) * integrate(lambda r: u2(r) * rem(4 * alpha * r) / r, 4 * alpha, 400.0)
        out[nm] = v
        say(f"  (b) helium, hydrogenic {nm} outer orbital (charge 1): remainder {v:+.5f} alpha^7 m   [P-055(b)/P-056(b): {ref:+.4f}]")
        assert abs(v - ref) < 1e-4
    # (c) RV1's own 1/Z^1 model numbers (FINDINGS 3.5: RV1's mechanism alone, direct term, 2s and 2p)
    rv1 = {10: (-0.244, -0.262), 20: (-0.305, -0.326), 40: (-0.373, -0.400)}
    say("  (c) RV1's mechanism alone at 1/Z^1, direct term only (RV1 FINDINGS 3.5 table), in m alpha^2 (Z alpha)^5:")
    for z, (r2s, r2p) in rv1.items():
        xa = z * alpha
        a, b = dG(xa, "S_direct", "rv1"), dG(xa, "P", "rv1")
        say(f"      Z = {z}: 2s {a:+.4f} [RV1 {r2s:+.3f}],  2p {b:+.4f} [RV1 {r2p:+.3f}]")
        assert abs(a - r2s) < 1.5e-3 and abs(b - r2p) < 1.5e-3
    for xa, nm in ((2 * alpha, "Z = 2"),):
        say(f"      {nm}: 2s {dG(xa, 'S_direct', 'rv1'):+.4f} [RV1 -0.138],  2p {dG(xa, 'P', 'rv1'):+.4f} [RV1 -0.147]")
    # (d) normalization of the 1/Z^1 weights: with F/r2 -> 1/r2, <4 pi delta^3(x1)/x2>_0 = (3 pi^2/2) Int w dx
    q_s = 1.5 * np.pi**2 * integrate(WEIGHTS["S_antisym"], 1.0)
    q_d = 1.5 * np.pi**2 * integrate(WEIGHTS["S_direct"], 1.0)
    q_p = 1.5 * np.pi**2 * integrate(WEIGHTS["P"], 1.0)
    say(f"  (d) 1/Z^1 weights with F/r2 -> 1/r2: <4 pi delta^3(r1)/r2>/Z^4 = {q_s:.12f} (2^3S; exact 3/4 - 8/27 = {0.75 - 8 / 27:.12f}),"
        f" direct part {q_d:.12f} (exact 1/2), 2^3P {q_p:.12f} (exact 2 <1/x>_2p = 1/2)")
    assert abs(q_s - (0.75 - 8 / 27)) < 1e-12 and abs(q_d - 0.5) < 1e-12 and abs(q_p - 0.5) < 1e-12
    say()
    return out


def part2_function():
    alpha = 1 / 137.035999084
    say("Part 2. N1's complete function at 1/Z^1: remainder beyond alpha^7, dG(Z alpha), in m alpha^2 (Z alpha)^5")
    say("-" * 100)
    say("  Z    x = Z alpha   2^3S (with exchange)   2^3S direct only   exchange share   2^3P (J = 0, 2)   "
        "4-pt - 6-pt (S, P)   RV1 mechanism S, P   CT share S, P")
    tab = {}
    for z in R2.Z_ALL + [2]:
        xa = z * alpha
        s_ex, s_di, p = dG(xa, "S_antisym"), dG(xa, "S_direct"), dG(xa, "P")
        s4, p4 = dG(xa, "S_antisym", npts=4), dG(xa, "P", npts=4)
        s_rv1, p_rv1 = dG(xa, "S_antisym", "rv1"), dG(xa, "P", "rv1")
        tab[z] = dict(x=xa, S=s_ex, S_direct=s_di, P=p, S_4pt=s4, P_4pt=p4, S_rv1=s_rv1, P_rv1=p_rv1)
        say(f"  {z:<4d} {xa:.6f}     {s_ex:+.6f}            {s_di:+.6f}          {(s_ex - s_di) / s_di:+.3f}"
            f"           {p:+.6f}          {s4 - s_ex:+.1e}, {p4 - p:+.1e}    {s_rv1:+.4f}, {p_rv1:+.4f}"
            f"     {1 - s_rv1 / s_ex:.3f}, {1 - p_rv1 / p:.3f}")
    say("  Numerical uncertainty: the 4-point/6-point difference above (<= 1e-6); the grid itself is good to 1e-11 (N1).")
    say("  At Z = 2 the same weights give 32 dG = "
        f"{32 * tab[2]['S']:+.3f} (2^3S) and {32 * tab[2]['P']:+.3f} (2^3P) alpha^7 m with unscreened hydrogenic orbitals;")
    say("  with the real helium wave functions N1 found -3.6465 and -3.4026 (P-055), so the 1/Z^1 term is not the whole")
    say("  helium value (screening enters at 1/Z^2 and beyond); only the 1/Z^1 term enters R2's test.")
    # where the interpolant is not used: s < 1e-4 (matched sqrt tail) and s > 10 (1/s law); shares of dG
    for z in (10, 40):
        xa = z * alpha
        for weight in ("S_antisym", "P"):
            w = WEIGHTS[weight]
            lo = integrate(lambda x: np.where(xa * x < S[0], w(x) * rem(xa * x), 0.0), xa)
            hi = integrate(lambda x: np.where(xa * x > S[-1], w(x) * rem(xa * x), 0.0), xa)
            tot = dG(xa, weight)
            say(f"  Z = {z}, {weight}: share of dG from s < 1e-4 {lo / tot:.1e}, from s > 10 {hi / tot:.1e}")
    # leading small-s behaviour, for orientation only: dG -> a_c <sqrt(x)> sqrt(Z alpha)
    for weight in ("S_antisym", "P"):
        lead = A_C * integrate(lambda x: WEIGHTS[weight](x) * np.sqrt(x), 1.0)
        say(f"  leading term as Z alpha -> 0 ({weight}): a_c <sqrt x> sqrt(Z alpha) = {lead:+.4f} sqrt(Z alpha); at Z = 10 it is "
            f"{lead * np.sqrt(10 * alpha):+.4f} against dG = {tab[10]['S' if weight == 'S_antisym' else 'P']:+.4f}")
    say()
    return tab


def r2_rerun(tab, lam, weight_S="S", dps=50):
    """R2's analyse() with G_nlog -> G_nlog - lam * dG, through R2's own functions (sections 3-6 of the plan)."""
    with mp.workdps(dps):
        alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
        eh = mp.mpf(R2.E_H_EV)
        res = {}
        for s, st in R2.STATES.items():
            pts, coef = R2.inputs(s)
            rows, c81 = R2.reconstruct(pts, coef, alpha, eh)
            key = weight_S if st["sp"] == "S" else "P"
            for r in rows:
                assert abs(float(r["x"]) - tab[r["z"]]["x"]) < 1e-15
                r["dG"] = mp.mpf(tab[r["z"]][key])
                r["gnlog_r2"] = r["gnlog"]
                r["gnlog"] = r["gnlog"] - lam * r["dG"]
            fits = {k: R2.fit_variant(rows, coef, *k) for k in R2.variants()}
            c70, two_loop, T, uT = R2.target(coef, st["sp"])
            dstar, udstar = R2.d_star(st["sp"])
            res[s] = dict(rows=rows, coef=coef, fits=fits, T=T, uT=uT, dstar=dstar, udstar=udstar)
        V = R2.admissible(res)
        prim, Vp = R2.primary(res, V)
        cls = R2.classify(prim)
        return dict(res=res, V=V, Vp=Vp, primary=prim, cls=cls)


def fmt(v, n=4):
    return mp.nstr(v, n, min_fixed=-10, max_fixed=10)


def part3_r2(tab):
    say("Part 3. R2's analysis with the remainder subtracted (R2's code paths; plan 6c36296)")
    say("-" * 100)
    base = r2_rerun(tab, 0)
    full = r2_rerun(tab, 1)
    # check: lam = 0 reproduces R2's committed primary result
    r2json = json.load(open(ROOT / "helium/allorder-crosscheck/analysis/r2_results.json"))
    say("  lam = 0 (R2 itself): D = " + ", ".join(f"{fmt(base['primary'][s]['D'])}" for s in R2.STATES)
        + ";  U = " + ", ".join(f"{fmt(base['primary'][s]['U'])}" for s in R2.STATES)
        + f";  outcome {base['cls']['joint']['outcome']}  (R2 RESULT.md: D = -0.251, -0.242, -0.231; U = 0.236, 0.210, 0.219; O3)")
    flat = json.dumps(r2json)
    for s in R2.STATES:
        d = float(base["primary"][s]["D"])
        assert mp.nstr(base["primary"][s]["D"], 12)[:8] in flat or abs(d - {"2^3S_1": -0.251, "2^3P_0": -0.242, "2^3P_2": -0.231}[s]) < 6e-4
    say(f"  Admissible set V (uses no data values, so unchanged by the subtraction): {[a + '-' + b for a, b in full['V']]}"
        f"  [R2: {[a + '-' + b for a, b in base['V']]}]")
    assert full["V"] == base["V"]
    say()
    say("  Primary fit A-F2 with lam = 1 (N1's complete function, parameter-free), units m alpha^2 (Z alpha)^5:")
    say("  state    b0(lam=0)  b0(lam=1)    T        D      u_data  u_coef  u_model  u_T      U     |D|/U  verdict"
        "     D* +- u(D*)       gap test")
    out = {}
    for s in R2.STATES:
        p, c = full["primary"][s], full["cls"][s]
        say(f"  {s}  {fmt(base['primary'][s]['b0'], 5):>8}  {fmt(p['b0'], 5):>8}  {fmt(p['T'], 5):>7}  {fmt(p['D'], 3):>7}"
            f"  {fmt(p['u_data'], 2):>6}  {fmt(p['u_coef'], 2):>6}  {fmt(p['u_model'], 3):>6}  {fmt(p['uT'], 1):>6}"
            f"  {fmt(c['U'], 3):>6}  {fmt(abs(p['D']) / c['U'], 3):>5}  {c['verdict']:<10}  {fmt(p['dstar'], 3)} +- {fmt(p['udstar'], 2)}"
            f"  {c['gap']}")
        out[s] = dict(b0_lam0=float(base['primary'][s]['b0']), b0=float(p['b0']), T=float(p['T']), D=float(p['D']),
                      u_data=float(p['u_data']), u_coef=float(p['u_coef']), u_model=float(p['u_model']),
                      u_model_twice_F2_F1=float(p['u_model_twice_F2_F1']), u_model_spread=float(p['u_model_spread']),
                      uT=float(p['uT']), U=float(c['U']), ratio=float(abs(p['D']) / c['U']), verdict=c['verdict'],
                      dstar=float(p['dstar']), udstar=float(p['udstar']), gap=c['gap'])
    j = full["cls"]["joint"]
    say(f"  Joint (means): D = {fmt(j['D'], 3)}, U = {fmt(j['U'], 3)}, |D|/U = {fmt(abs(j['D']) / j['U'], 3)}: {j['verdict']}, "
        f"{j['gap']}; same sign: {j['same_sign']};  OUTCOME {j['outcome']} ({R2.OUTCOME_TEXT[j['outcome']]})")
    out["joint"] = dict(D=float(j['D']), U=float(j['U']), verdict=j['verdict'], gap=j['gap'], outcome=j['outcome'],
                        same_sign=bool(j['same_sign']))
    say("  u_model: " + "; ".join(f"{s}: 2|b0(F2) - b0(F1)| = {fmt(full['primary'][s]['u_model_twice_F2_F1'], 3)}, "
                                  f"spread over V' = {fmt(full['primary'][s]['u_model_spread'], 3)}" for s in R2.STATES))
    say()
    # every variant (X3-like)
    say("  All 18 fit variants (range-form): D with lam = 0 -> lam = 1   [u_data with lam = 1; in V marked *]")
    for s in R2.STATES:
        cells = []
        for k in R2.variants():
            d0 = base["res"][s]["fits"][k]["b0"] - base["res"][s]["T"]
            d1 = full["res"][s]["fits"][k]["b0"] - full["res"][s]["T"]
            star = "*" if k in full["V"] else " "
            cells.append(f"{k[0]}-{k[1]}{star} {fmt(d0, 3):>6} -> {fmt(d1, 3):>7} [{fmt(full['res'][s]['fits'][k]['u_data'], 2)}]")
        say(f"  {s}:")
        for i in range(0, len(cells), 3):
            say("     " + " | ".join(cells[i:i + 3]))
    say()
    # chi^2 of the primary fit before and after
    say("  chi^2 of the primary fit A-F2 (9 dof; linear-sum errors, so chi^2 << dof when a form fits): "
        + ", ".join(f"{s} {fmt(base['res'][s]['fits'][R2.PRIMARY]['chi2'], 3)} -> {fmt(full['res'][s]['fits'][R2.PRIMARY]['chi2'], 3)}"
                    for s in R2.STATES))
    for s in R2.STATES:
        out[s]["chi2_lam0"] = float(base['res'][s]['fits'][R2.PRIMARY]['chi2'])
        out[s]["chi2"] = float(full['res'][s]['fits'][R2.PRIMARY]['chi2'])
    say()
    return base, full, out


def part4_beyond(tab, base, full, out):
    say("Part 4. Beyond R2's rules (exploratory additions, labelled; they do not change Part 3's outcome)")
    say("-" * 100)
    # (a) linear in lam: D(lam) = D(0) - lam * K, K = sum_i c_i dG_i of the primary fit
    say("  (a) D is linear in lam: D(lam) = D(0) - lam K, K = the primary fit's intercept of dG. lam at which D = 0:")
    for s in R2.STATES:
        K = float(base["primary"][s]["D"] - full["primary"][s]["D"])
        lam0 = float(base["primary"][s]["D"]) / K
        Ul = float(full["cls"][s]["U"])
        out[s]["K"] = K
        out[s]["lam_D0"] = lam0
        say(f"      {s}: K = {K:+.4f};  D = 0 at lam = {lam0:.3f};  |D| <= U (lam = 1's U = {Ul:.3f}) for lam in "
            f"[{(float(base['primary'][s]['D']) + Ul) / K:.2f}, {(float(base['primary'][s]['D']) - Ul) / K:.2f}]")
    # (b) the subtraction's own uncertainty: a common scale error r on dG gives r |K| in D
    say("  (b) The subtracted function's own uncertainty, as a common relative error r on dG (fully correlated in Z):")
    say("      it moves D by r |K|. r = 0.03 (N6's helium budget, 0.10 of 3.6 alpha^7 m, carried over to 1/Z^1: judgment);")
    say("      r = 0.17 (N1's earlier bound, 0.6 of 3.6). Added linearly to U (not part of the plan):")
    for r in (0.03, 0.17):
        cells = []
        for s in R2.STATES:
            U2 = out[s]["U"] + r * abs(out[s]["K"])
            cells.append(f"{s} U = {U2:.3f}, |D|/U = {abs(out[s]['D']) / U2:.2f} ({R2.verdict(out[s]['D'], U2)})")
        say(f"      r = {r}: " + "; ".join(cells))
    # (c) direct-only weight for 2^3S
    di = r2_rerun(tab, 1, weight_S="S_direct")
    p, c = di["primary"]["2^3S_1"], di["cls"]["2^3S_1"]
    say(f"  (c) 2^3S with the direct term only (no electron exchange in psi(0, r2)): D = {fmt(p['D'], 3)}, U = {fmt(c['U'], 3)}, "
        f"{c['verdict']}; joint {di['cls']['joint']['verdict']}, {di['cls']['joint']['gap']}, outcome {di['cls']['joint']['outcome']}")
    out["2^3S_1"]["D_direct_only"] = float(p['D'])
    # (d) RV1's mechanism alone (80/88 of the log; no CT), with exchange, for comparison with RV1 FINDINGS 3.5
    tab_rv1 = {z: dict(x=v["x"], S=v["S_rv1"], P=v["P_rv1"]) for z, v in tab.items()}
    rv = r2_rerun(tab_rv1, 1)
    say("  (d) RV1's mechanism alone (classes T only, with exchange): D = "
        + ", ".join(f"{fmt(rv['primary'][s]['D'], 3)}" for s in R2.STATES)
        + f"; outcome {rv['cls']['joint']['outcome']} (the CT class is {100 * (1 - tab[20]['S_rv1'] / tab[20]['S']):.0f}% of dG at Z = 20)")
    # (e) the degree dependence that R2's X3 found, now: range A, F1..F4
    say("  (e) Range A, polynomial degree 1 to 4 (R2's X3 found D rising toward 0 with degree):")
    for s in R2.STATES:
        d0 = [fmt(base["res"][s]["fits"][("A", f)]["b0"] - base["res"][s]["T"], 3) for f in ("F1", "F2", "F3", "F4")]
        d1 = [fmt(full["res"][s]["fits"][("A", f)]["b0"] - full["res"][s]["T"], 3) for f in ("F1", "F2", "F3", "F4")]
        u1 = [fmt(full["res"][s]["fits"][("A", f)]["u_data"], 2) for f in ("F1", "F2", "F3", "F4")]
        say(f"      {s}: lam = 0: {', '.join(d0)};  lam = 1: {', '.join(d1)}  (u_data {', '.join(u1)})")
        out[s]["D_rangeA_F1_F4"] = [float(full["res"][s]["fits"][("A", f)]["b0"] - full["res"][s]["T"]) for f in ("F1", "F2", "F3", "F4")]
    # (f) R2's secondary analyses X1 (u_data in quadrature, V recomputed) and X2 (free single log), lam = 1
    say("  (f) R2's secondary analyses with lam = 1 (R2's code paths): X1, u_data in quadrature with V recomputed by the rule;")
    say("      X2, a free single log b_L L + b0 + b1 x on range A, 'consistent' if |b_L - c71| <= u_data(b_L) + u(c71):")
    for lam in (0, 1):
        r = full if lam == 1 else base
        V1 = R2.admissible(r["res"], quadrature=True)
        p1, _ = R2.primary(r["res"], V1, quadrature=True)
        c1 = R2.classify(p1)
        say(f"      X1, lam = {lam}: V(X1) = {[a + '-' + b for a, b in V1]}; D = "
            + ", ".join(f"{fmt(p1[s]['D'], 3)} (U {fmt(c1[s]['U'], 3)}, {c1[s]['verdict']})" for s in R2.STATES)
            + f"; joint {c1['joint']['verdict']}, {c1['joint']['gap']}, outcome {c1['joint']['outcome']}")
        if lam == 1:
            out["X1"] = {s: dict(D=float(p1[s]["D"]), U=float(c1[s]["U"]), verdict=c1[s]["verdict"]) for s in R2.STATES}
            out["X1"]["outcome"] = c1["joint"]["outcome"]
    with mp.workdps(50):
        for lam in (0, 1):
            r = full if lam == 1 else base
            cells = []
            for s in R2.STATES:
                rows = r["res"][s]["rows"]
                coef = r["res"][s]["coef"]
                xs, us = [q["x"] for q in rows], [q["u"] for q in rows]
                yp = [q["gnlog"] + coef["c1(7,1)"][0] * q["L"] for q in rows]
                b, C, chi2 = R2.wls(xs, yp, us, R2.X2_BASIS)
                bl_u = sum(abs(ci) * ui for ci, ui in zip(C[0], us))
                c71, u71 = coef["c1(7,1)"]
                ok = abs(b[0] - c71) <= bl_u + u71
                cells.append(f"{s} b_L - c71 = {fmt(b[0] - c71, 3)} (u {fmt(bl_u, 2)}) {'consistent' if ok else 'inconsistent'}")
                if lam == 1:
                    out[s]["X2_bL_minus_c71"] = float(b[0] - c71)
                    out[s]["X2_u"] = float(bl_u)
                    out[s]["X2_consistent"] = bool(ok)
            say(f"      X2, lam = {lam}: " + "; ".join(cells))
    say()


def main():
    t0 = time.time()
    say("N2b: N1's complete retardation function at 1/Z^1 against the all-order data (exploratory, D-007; estimates)")
    say("=" * 100)
    say(f"N1 grid: {len(G)} points, s = {G[0]['s'][:6]} ... {G[-1]['s'][:6]}; ln k0 = {LNK0}; alpha = 1/137.035999084 (CODATA 2018, as R2)")
    say()
    part1_checks()
    tab = part2_function()
    base, full, out = part3_r2(tab)
    part4_beyond(tab, base, full, out)
    say(f"runtime {time.time() - t0:.0f} s")
    res = {"dG": {str(z): {k: (v if isinstance(v, str) else float(v)) for k, v in d.items()} for z, d in tab.items()},
           "r2_rerun_lam1": out}
    (HERE / "n2b_subtract.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "n2b_subtract_output.txt").write_text("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
