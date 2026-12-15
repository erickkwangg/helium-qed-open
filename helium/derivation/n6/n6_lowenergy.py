#!/usr/bin/env python3
"""N6, step 2 (first part): the low-excitation end of the core response, from the two-electron wave functions.

Exploratory (DEVIATIONS.md D-010).  Exact steps are SymPy identities; numbers are estimates (quadrature).

Background (helium/derivation/n6/NOTES.md, sections 2, 3 and 10).  Per core excitation (energy w, strength f) the
part of N1's retardation energy beyond alpha^7 starts with a term that does not depend on the distance R:
    rho(x) = -(2 pi/3) x + ...,  x = w R/c   =>   E = -(2/3) alpha^6 f w^3 hartree  = -(2/3) alpha f w^3  alpha^7 m.
It comes from photons with wavelength c/w, far longer than the atom.  For such photons no multipole expansion, no
static outer electron and no frozen core is needed: the sum over the spectrum is a ground-state expectation value,
    Sum_n f_n w_n^3 = (2/3) <p (H - E)^2 p> = (2/3) <|grad V|^2>.
The sum diverges at the nucleus (that is the half-integer term, NOTES section 5), and N1's model has the same
divergence with the same coefficient, because the model is weighted with the true density at the nucleus.  So the
DIFFERENCE between the true atom and the model is finite:

    D3 = (2/3) [ Z^2 4 pi Int_0^inf dr (n(r) - n(0) e^{-2Zr})/r^2  +  2 <1/r12^4>  -  4 Z <r1^.r12^/(r1^2 r12^2)> ],

n(r) the spherically averaged density of both electrons, and the correction to the model at leading order in x is
    Delta E = -(2/3) alpha D3   (alpha^7 m).
(31/32 of the R-independent term is class T, for which this two-electron form holds; 1/32 is class CT, whose
two-electron form is not derived here and is taken with the same operator: part A.)
The first term is the change of the core's spectrum by the outer electron (and the outer electron's own density
near the nucleus, which the model treats as 1s-like).  The last two are the electron-electron force inside the
response (class T with both labelings: one electron's current twice, the other's seagull).  Exchange and
correlation are in the wave function.  The cross term between the two electrons' currents (one current each, the
seagull on either electron: a radiative correction to one-photon exchange, not part of T, SS or CT) is given
separately, per seagull electron.  Check of the algebra: T-class terms plus cross terms give the total-momentum
form (2/3) Z^2 <|r1^/r1^2 + r2^/r2^2|^2>, in which the electron-electron force cancels.

This script
  A. checks the two exact ingredients (SymPy): the R-independent term, and the regularized moment of a hydrogenic
     2s orbital, (1/3)(5/4 - 2 ln 2) Z^2... per electron (Z = 1 units);
  B. validates the regularized-moment identity on hydrogenic 2s against the exact oscillator strengths
     (n6_spectral.py), and uses run 1's 2s stress test to measure how much the leading-order form overestimates
     the full fold at n = 2 distances;
  C. computes D3 for the project's 2^3S and 2^3P wave functions (Omega = 6, 8, 10).

Run:  python3 helium/derivation/n6/n6_lowenergy.py        (about 3 minutes)
"""
import json
import math
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, HERE)

ALPHA = 1 / 137.035999084
ZC = 2
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


# ----------------------------------------------------------------------------------------------------------
# A. exact ingredients
# ----------------------------------------------------------------------------------------------------------
def part_A():
    say("A. Exact ingredients (SymPy)")
    u, z, r = sp.symbols("u z r", positive=True)
    b = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3
    c6 = sp.series(b, u, 0, 7).removeO().coeff(u, 6)
    # Finite part of Int_0^inf xi^4/(w^2 + xi^2) dxi: Mellin continuation of Int xi^a/(1 + xi^2) = pi/(2 cos(pi a/2)).
    a = sp.symbols("a")
    fp = sp.limit(sp.pi / (2 * sp.cos(sp.pi * a / 2)), a, 4)
    # E = -(1/(pi R^6)) Int dxi alpha(i xi) xi^-2 b(xi R/c): the u^6 term gives -(1/pi) c6 fp f w^3 / c^6
    coeff = -c6 * fp / sp.pi
    say(f"   b(u) has u^6 coefficient {c6}; finite part of Int xi^4/(w^2+xi^2) = ({fp}) w^3;")
    say(f"   so each excitation gives the R-independent energy ({coeff}) alpha^6 f w^3 hartree  [rho(x) = -(2 pi/3) x + ...]")
    assert coeff == sp.Rational(-2, 3)
    # Which class carries it?  b = (R^6/2)(Tr G^2 - Tr G_L^2), G = G_L + G_T (Coulomb and transverse parts of the
    # dipole field at imaginary frequency): (R^6/2) Tr G_T^2 is classes T + SS, R^6 Tr G_L G_T is class CT.
    n1, n2, n3 = sp.symbols("n1 n2 n3", real=True)
    nv = sp.Matrix([n1, n2, n3])
    unit = {n3**2: 1 - n1**2 - n2**2}
    Pl = 3 * nv * nv.T - sp.eye(3)                 # G_L R^3
    Gf = sp.exp(-u) * ((1 + u) * Pl + u**2 * (nv * nv.T - sp.eye(3)))     # G R^3
    Gt = Gf - Pl
    tr = lambda M: sp.simplify(sp.expand((M).trace()).subs(unit))
    b_tot = sp.simplify(tr(Gf * Gf) / 2 - tr(Pl * Pl) / 2)
    b_ct = sp.simplify(tr(Pl * Gt))
    b_tt = sp.simplify(tr(Gt * Gt) / 2)
    assert sp.simplify(b_tot - b) == 0 and sp.simplify(b_tt + b_ct - b) == 0
    ser_ct = sp.series(b_ct, u, 0, 7).removeO()
    shares = {k: sp.nsimplify(ser_ct.coeff(u, k) / sp.series(b, u, 0, 7).removeO().coeff(u, k)) for k in (2, 4, 5, 6)}
    say(f"   class CT's share of the u^2, u^4, u^5, u^6 coefficients of b: {shares[2]}, {shares[4]}, {shares[5]}, {shares[6]}")
    say("   (alpha^4 all, alpha^6 1/4, alpha^7 logarithm 8/88: N1's split, P-054(c); so the R-independent term is 31/32 class T)")
    assert shares[2] == 1 and shares[4] == sp.Rational(1, 4) and shares[5] == sp.Rational(1, 11) and shares[6] == sp.Rational(1, 32)
    # hydrogenic 2s (Z = 1): n(r) = (1/(8 pi)) (1 - r/2)^2 e^-r, n(0) e^{-2r} = (1/(8 pi)) e^{-2r}
    # Int_0^inf r^(z-1) [(1 - r/2)^2 e^-r - e^-2r] dr as a function of z, continued to z = -1 (the integrand is O(r^2))
    mell = sp.gamma(z) - sp.gamma(z + 1) + sp.gamma(z + 2) / 4 - sp.gamma(z) / 2**z
    val = sp.simplify(sp.limit(mell, z, -1))
    say(f"   hydrogenic 2s: Int_0^inf [(1 - r/2)^2 e^-r - e^-2r]/r^2 dr = {val} = {sp.N(val, 12)}")
    assert sp.simplify(val - (sp.Rational(5, 4) - 2 * sp.log(2))) == 0
    # numerical check; below delta the integrand is replaced by its SymPy series (direct evaluation cancels there)
    mp.mp.dps = 40
    ser = sp.series(((1 - r / 2)**2 * sp.exp(-r) - sp.exp(-2 * r)) / r**2, r, 0, 3).removeO()
    delta = mp.mpf(10)**-6
    small = mp.mpf(str(sp.N(sp.integrate(ser, (r, 0, sp.Rational(1, 10**6))), 40)))
    num = small + mp.quad(lambda t: ((1 - t / 2)**2 * mp.exp(-t) - mp.exp(-2 * t)) / t**2, [delta, mp.mpf(1) / 100, 1, 5, 20, mp.inf])
    say(f"   (numerical quadrature of the same integral: difference {mp.nstr(num - (mp.mpf(5) / 4 - 2 * mp.log(2)), 3)})")
    assert abs(num - (mp.mpf(5) / 4 - 2 * mp.log(2))) < mp.mpf(10)**-12
    d3_2s = sp.Rational(2, 3) * 4 * sp.pi * (1 / (8 * sp.pi)) * val     # (2/3) Z^2 4 pi Int (n - n0 e^-2r)/r^2
    say(f"   so D3(2s) = (2/3) 4 pi (1/(8 pi)) ({val}) = {sp.simplify(d3_2s)} = {sp.N(d3_2s, 12)}; per unit 1s contact density, 8 D3 = {sp.N(8 * d3_2s, 12)}")
    # the two-electron force terms: |grad_1 V|^2 and grad_1 V . grad_2 V for V = -Z/r1 - Z/r2 + 1/r12
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    Zs = sp.symbols("Z", positive=True)
    R1, R2 = sp.sqrt(x1**2 + y1**2 + z1**2), sp.sqrt(x2**2 + y2**2 + z2**2)
    R12 = sp.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
    V = -Zs / R1 - Zs / R2 + 1 / R12
    g1 = [sp.diff(V, q) for q in (x1, y1, z1)]
    g2 = [sp.diff(V, q) for q in (x2, y2, z2)]
    d1_12 = x1 * (x1 - x2) + y1 * (y1 - y2) + z1 * (z1 - z2)      # r1 . r12,  r12 = r1 - r2
    d2_12 = x2 * (x1 - x2) + y2 * (y1 - y2) + z2 * (z1 - z2)
    d1_2 = x1 * x2 + y1 * y2 + z1 * z2
    sq = sum(c**2 for c in g1)
    cr = sum(a_ * b_ for a_, b_ in zip(g1, g2))
    sq_claim = Zs**2 / R1**4 + 1 / R12**4 - 2 * Zs * d1_12 / (R1**3 * R12**3)
    cr_claim = Zs**2 * d1_2 / (R1**3 * R2**3) + Zs * d1_12 / (R1**3 * R12**3) - Zs * d2_12 / (R2**3 * R12**3) - 1 / R12**4
    # SymPy's gradients against the claimed forms at five rational points, 50 digits (simplify is too slow here)
    pts = [(1, 2, 3, -2, 1, 5, 2), (sp.Rational(1, 3), -1, 2, 4, sp.Rational(1, 2), -3, 3), (2, 0, -1, 1, 1, 1, 1),
           (-3, sp.Rational(2, 5), 1, sp.Rational(1, 7), 2, -2, 5), (1, 1, 1, -1, 2, sp.Rational(3, 4), sp.Rational(7, 2))]
    worst = 0
    for pt in pts:
        sub = dict(zip((x1, y1, z1, x2, y2, z2, Zs), pt))
        worst = max(worst, abs(sp.N((sq - sq_claim).subs(sub), 50)), abs(sp.N((cr - cr_claim).subs(sub), 50)))
    assert worst < sp.Float(10)**-40
    say("   |grad_1 V|^2 = Z^2/r1^4 + 1/r12^4 - 2Z r1^.r12^/(r1^2 r12^2);  grad_1 V . grad_2 V = Z^2 r1^.r2^/(r1^2 r2^2)")
    say(f"      + Z r1^.r12^/(r1^2 r12^2) - Z r2^.r12^/(r2^2 r12^2) - 1/r12^4   (r12 = r1 - r2; SymPy gradients against these forms at five rational points: largest difference {sp.N(worst, 2)})")
    say("   With <r2^.r12^/(r2^2 r12^2)> = -<r1^.r12^/(r1^2 r12^2)> = -Q18 (label exchange) and <1/r12^4> = Q10:")
    say("      Sum over both electrons of <|grad_i V|^2> = Z^2 <1/r1^4 + 1/r2^4> + 2 Q10 - 4Z Q18")
    return {"R_independent_coefficient": str(coeff), "CT_share_of_R_independent_term": str(shares[6]),
            "D3_2s_exact": str(sp.simplify(d3_2s)), "D3_2s_times_8": float(8 * d3_2s)}


# ----------------------------------------------------------------------------------------------------------
# B. validation on hydrogenic 2s against the exact oscillator strengths; calibration from run 1's stress test
# ----------------------------------------------------------------------------------------------------------
def part_B(resA):
    import n6_spectral as spec
    say()
    say("B. Validation on a hydrogenic 2s core (exact oscillator strengths from n6_spectral.py; estimates)")
    mp.mp.dps = 30
    h = lambda w: w**3

    def breaks(K):
        return [k for k in spec.KBREAK[:-1] if k < K] + [K]

    b1 = spec.disc_sum(h)
    rows = []
    for e in (3, 4, 5, 6, 7):
        W = mp.mpf(10)**e
        K1, K2 = mp.sqrt(2 * W - 1), mp.sqrt(2 * W - mp.mpf(1) / 4)
        c1 = spec.cont_int(h, breaks(K1))
        b2, c2 = spec.sum_2s(h, breaks(K2))
        rows.append((W, 8 * (b2 + c2) - (b1 + c1)))
        say(f"   Sum[8 f(2s) - f(1s)] w^3 up to w = 1e{e}: {mp.nstr(rows[-1][1], 12)}   (each sum alone: {mp.nstr(b1 + c1, 8)})")
    # Richardson in t = W^(-1/2): polynomial through the five points, value at t = 0
    ts = [1 / mp.sqrt(W) for W, _ in rows]
    vals = [v for _, v in rows]
    ext = mp.mpf(0)
    for i, ti in enumerate(ts):
        li = mp.mpf(1)
        for j, tj in enumerate(ts):
            if j != i:
                li *= (0 - tj) / (ti - tj)
        ext += li * vals[i]
    exact = mp.mpf(8) / 3 * (mp.mpf(5) / 4 - 2 * mp.log(2))
    say(f"   extrapolated to infinite w: {mp.nstr(ext, 12)};  density integral (part A): {mp.nstr(exact, 12)};  difference {mp.nstr(ext - exact, 3)}")
    assert abs(ext - exact) < mp.mpf(10)**-6
    say("   So the difference of the two divergent third moments is the regularized density integral, as claimed.")
    # calibration: run 1's stress test (n6_spectral.json, part E) against the leading-order form
    stress = json.load(open(os.path.join(HERE, "n6_spectral.json")))
    rows_e = None
    for v in stress.values():
        if isinstance(v, dict) and "rows" in v and v["rows"] and "rem_2s_times_8" in v["rows"][0]:
            rows_e = v["rows"]
    assert rows_e is not None
    say("   How good is the leading-order form at n = 2 distances?  Run 1's 2s test, [8 (T-Phi7)_2s - (T-Phi7)_1s],")
    say("   against the leading-order form -(pi^2/2) s 8 D3(2s):")
    say("      s | r2 for He+ (a.u.) | full difference | leading order | ratio c(s)")
    cal = []
    for rw in rows_e:
        s = float(rw["s"])
        full = float(rw["rem_2s_times_8"]) - float(rw["rem_1s"])
        lead = -(math.pi**2 / 2) * s * float(exact)
        cal.append({"s": s, "r2_He": s / (ZC**2 * ALPHA), "full": full, "leading": lead, "ratio": full / lead})
        say(f"      {s:6.3f} | {s / (ZC**2 * ALPHA):6.2f} | {full:+.6f} | {lead:+.6f} | {full / lead:.3f}")
    say("   The leading-order form has the right sign and overestimates the size: the difference of the spectra has a")
    say("   slowly falling tail (w^(-9/2) against w^(-7/2)), which the full function cuts off above w = c/r2.")
    return {"moment_rows": [[mp.nstr(W, 3), mp.nstr(v, 14)] for W, v in rows], "extrapolated": mp.nstr(ext, 14),
            "exact": mp.nstr(exact, 14), "calibration": cal}


# ----------------------------------------------------------------------------------------------------------
# C. helium 2^3S and 2^3P
# ----------------------------------------------------------------------------------------------------------
R1_EDGES = [0, 0.005, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 40, 60, 100]
R2_EDGES = [0, 0.05, 0.15, 0.4, 0.8, 1.5, 2.5, 4, 6, 9, 13, 18, 25, 35, 50, 70, 100]


def composite(edges, n):
    x, w = np.polynomial.legendre.leggauss(n)
    nodes, weights = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        nodes.append(0.5 * (b - a) * x + 0.5 * (b + a))
        weights.append(0.5 * (b - a) * w)
    return np.concatenate(nodes), np.concatenate(weights)


def density_profile(ev, sym, r1_nodes, n2=12, n12=20):
    """Unnormalized rho1(r1) = Int d^3r2 |Psi|^2 (m-averaged for P) and c12(r1) = 8 pi^2 Int dr2 dmu mu |Psi|^2.

    The angle is integrated through r12 (d mu = -r12 dr12/(r1 r2)), where |Psi|^2 is a polynomial: Gauss-Legendre
    with 20 nodes is exact there.  r2 is split at r2 = r1."""
    x12, w12 = np.polynomial.legendre.leggauss(n12)
    rho = np.zeros(len(r1_nodes))
    c12 = np.zeros(len(r1_nodes))
    for i, r1 in enumerate(r1_nodes):
        edges = sorted(set(R2_EDGES) | {float(r1)})
        R2, W2 = composite(edges, n2)
        lo, hi = np.abs(R2 - r1), R2 + r1
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        r12a = (mid[:, None] + half[:, None] * x12[None, :]).ravel()
        wt = (W2[:, None] * half[:, None] * w12[None, :]).ravel()
        r2a = np.repeat(R2, n12)
        r1a = np.full(r2a.shape, float(r1))
        F = ev(r1a, r2a, r12a)[:, 0]
        G = ev(r2a, r1a, r12a)[:, 0]
        dot2 = r1a**2 + r2a**2 - r12a**2            # 2 r1.r2
        if sym == "S":
            dens = (F - G)**2
        else:
            dens = (r1a**2 * F**2 + r2a**2 * G**2 - dot2 * F * G) / 3
        rho[i] = 2 * math.pi / r1 * np.sum(wt * r2a * r12a * dens)
        c12[i] = 8 * math.pi**2 / r1 * np.sum(wt * r12a * dens * dot2 / (2 * r1a * r2a) / r2a)
    return rho, c12


def helium_state(name, omega, h3):
    from quadrature import Evaluator
    from states import solve_state
    t0 = time.time()
    st = solve_state(name, omega)
    ev = Evaluator(st.float_coefficients())
    r1, w1 = composite(R1_EDGES, 10)
    rho, c12 = density_profile(ev, st.sym, r1)
    norm = 4 * math.pi * float(np.sum(w1 * r1**2 * rho))
    norm_exact = 2 * math.pi**2 * float(st.s.mid())
    q1 = float(st.Q1().mid())                       # <4 pi delta^3(r1)>
    q53 = float(st.exact["Q53"].mid())              # <1/r1>
    n0 = q1 / (2 * math.pi)                         # density of both electrons at the nucleus
    n = 2 * rho / norm
    inv_r = 4 * math.pi * float(np.sum(w1 * r1 * rho)) / norm
    integrand = (n - n0 * np.exp(-2 * ZC * r1)) / r1**2
    a_core = ZC**2 * 4 * math.pi * float(np.sum(w1 * integrand))
    cuts = [0.1, 0.5, 1.5, 4.0]
    split, lo = [], 0.0
    for c in cuts + [1e9]:
        m = (r1 >= lo) & (r1 < c)
        split.append(ZC**2 * 4 * math.pi * float(np.sum(w1[m] * integrand[m])))
        lo = c
    # cusp of the variational wave function: n(r) = n0 (1 - 2Z(1 + eps) r + ...) at the smallest nodes
    small = r1 < 0.004
    eps = float(np.polyfit(r1[small], (n[small] / n0 - 1) / (-2 * ZC * r1[small]), 1)[-1]) - 1
    c12v = float(np.sum(w1 * c12)) / norm
    q10, q18 = h3[omega]["Q10"], h3[omega]["Q18"]
    ee = 2 * q10 - 4 * ZC * q18
    d3 = 2.0 / 3 * (a_core + ee)
    cross = 4.0 / 3 * (ZC**2 * c12v + 2 * ZC * q18 - q10)
    rec = {"state": name, "omega": omega, "N": len(st.basis), "norm_rel_err": norm / norm_exact - 1,
           "inv_r_rel_err": inv_r / q53 - 1, "n0": n0, "cusp_eps": eps,
           "integrand_small_r": [[float(r1[k]), float(integrand[k] / n0)] for k in (0, 5, 12, 25, 35)],
           "A_core": a_core, "A_core_split_r_lt_0.1_0.5_1.5_4_inf": split, "Q10": q10, "Q18": q18, "ee_force": ee,
           "D3": d3, "dE_leading": -2.0 / 3 * ALPHA * d3, "C12": c12v, "cross": cross,
           "dE_cross_leading": -2.0 / 3 * ALPHA * cross, "seconds": time.time() - t0}
    say(f"   {name} Omega = {omega} (N = {rec['N']}): norm {rec['norm_rel_err']:+.1e}, <1/r1> {rec['inv_r_rel_err']:+.1e} (relative, against exact);"
        f" n(0) = {n0:.6f}; cusp error {eps:+.1e}")
    say(f"      core-spectrum term Z^2 4 pi Int (n - n(0) e^-2Zr)/r^2 = {a_core:+.5f}   [r < 0.1 / 0.1-0.5 / 0.5-1.5 / 1.5-4 / > 4 a.u.: "
        + " / ".join(f"{v:+.4f}" for v in split) + "]")
    say(f"      e-e force terms 2 <1/r12^4> - 4Z <r1^.r12^/(r1^2 r12^2)> = {ee:+.5f}   (Q10 = {q10:.6f}, Q18 = {q18:.6f}, H3's quadrature)")
    say(f"      D3 = {d3:+.5f} hartree^3;   Delta E (leading order) = -(2/3) alpha D3 = {rec['dE_leading']:+.6f} alpha^7 m")
    say(f"      cross term of the two currents (another diagram class; per seagull electron, the class is twice this): (4/3)[Z^2 <cos/(r1^2 r2^2)> + 2Z Q18 - Q10] = {cross:+.5f}"
        f"  (<cos/(r1^2 r2^2)> = {c12v:+.6f});  -(2/3) alpha x = {rec['dE_cross_leading']:+.6f}")
    return rec


def load_h3():
    out = {}
    for name, fn in (("2^3S", "results_23S.json"), ("2^3P", "results_23P.json")):
        data = json.load(open(os.path.join(ROOT, "helium", "checks", "h3", fn)))
        out[name] = {run["omega"]: {"Q10": run["quadrature"]["Q10"], "Q18": run["quadrature"]["Q18"]} for run in data["runs"]}
    return out


def part_C(resB, omegas=(6, 8, 10)):
    say()
    say("C. Helium: the regularized third moment with the project's wave functions (estimates; double precision)")
    h3 = load_h3()
    res = {}
    for name in ("2^3S", "2^3P"):
        recs = [helium_state(name, om, h3[name]) for om in omegas if om in h3[name]]
        res[name] = recs
    say()
    cal = {round(c["s"], 3): c["ratio"] for c in resB["calibration"]}
    c_lo, c_hi = cal[0.2], cal[0.03]
    say("   Summary (alpha^7 m).  'leading order' is the two-electron number; 'scaled' multiplies it by the ratio c(s)")
    say(f"   measured on the 2s test at s = 0.03 to 0.2 (r2 = 1 to 7 a.u.), c = {c_hi:.2f} to {c_lo:.2f} (a judgment that the shape carries over):")
    summ = {}
    for name in ("2^3S", "2^3P"):
        last, prev = res[name][-1], res[name][-2]
        lead = last["dE_leading"]
        summ[name] = {"dE_leading": lead, "change_from_previous_omega": lead - prev["dE_leading"],
                      "scaled_low": c_lo * lead, "scaled_high": c_hi * lead, "dE_cross_leading": last["dE_cross_leading"]}
        say(f"      {name}: leading order {lead:+.5f} (Omega {prev['omega']} -> {last['omega']}: {lead - prev['dE_leading']:+.1e});"
            f" scaled {c_lo * lead:+.5f} to {c_hi * lead:+.5f}; cross term of the currents {last['dE_cross_leading']:+.5f}")
    return {"states": res, "summary": summ, "c_range": [c_lo, c_hi]}


def main():
    t0 = time.time()
    say("N6 step 2, low-excitation part: the regularized third moment of the two-electron response (exploratory, D-010)")
    say("=" * 100)
    resA = part_A()
    resB = part_B(resA)
    resC = part_C(resB)
    say()
    say(f"total time {time.time() - t0:.0f} s")
    json.dump({"A": resA, "B": resB, "C": resC}, open(os.path.join(HERE, "n6_lowenergy.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_lowenergy_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
