#!/usr/bin/env python3
"""RV4 item 3: checks of the recoil line shape against exact limits and published results.

The fourth-order intermodulated signal derived in rv4_perturbative.py is

    S(D) ~ L(D - delta)/Ga + L(D + delta)/Gb - (beta gb / (Ga Gb)) * (L(D + u delta) + L(D - u delta))/2,

L(z) = gab/(gab^2 + z^2); Ga, Gb = loss rates of the velocity class in the lower and the upper level,
gb = radiative rate of the upper level, beta = branching back to the lower level, u = direction cosine
of the returned photon.  Its centre of gravity is  b = delta (Gb - Ga)/(Ga + Gb - beta gb).

Part A (exact, SymPy)
  A1  branching 3 3D1 -> 2 3P0,1,2 from 6j symbols: 5/9, 5/12, 1/36
  A2  direction of the returned photon: <u^2> = 2/5 for the pi decay seen along the beam, and the
      three-point rule used by the numerical solver
  A3  the three limits the task asks for: no recoil, hole alone, symmetric doublet
  A4  Kol'chenko, Rautian, Sokolovskii, Sov. Phys. JETP 28, 986 (1969), eq. (4.8): two Lorentzians at
      -+delta weighted by the lifetimes of the upper and the lower level
  A5  Borde, C. R. Acad. Sc. Paris 283 B, 181 (1976): lowest order of the strong-field line shape
  A6  light-pressure shift of a closed transition, Zelevinsky and Gabrielse, arXiv:physics/0401074v1,
      eqs. (1)-(3) (after Grimm and Mlynek): line shape 1/(2(x^2+1)) + eps tau x/(x^2+1)^2 and shift
      eps tau Gamma / 2
  A7  LU16's straight line through 100, 150, 200 mTorr: intercept = (11 f1 + 2 f2 - 7 f3)/6
Part B (numerical, double precision: estimates)
  B1  Lorentzian convolved with Lorentzian = Lorentzian with the widths added (used by the kernel model)
  B2  the fitted centre of the solver's weak-field signal is proportional to the recoil frequency and
      vanishes with it (helium rates, recoil scaled by 4, 2, 1)

Usage:  python reviews/RV4/rv4_checks.py
Output: rv4_checks_output.txt, rv4_checks.json
"""
import json
import math
import pathlib
import sys

import numpy as np
import sympy as sp
from sympy.physics.wigner import wigner_6j

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rv4_gobe import Gobe, lorentz_fit  # noqa: E402

lines = []


def out(s=""):
    lines.append(s)
    print(s, flush=True)


def branching(J, L, S, Lp):
    """Fractions of the decay of (L S) J to (L' S) J' for an electric dipole transition in LS coupling:
    (2L + 1)(2J' + 1) {J 1 J'; L' S L}^2  (they add up to 1 over J')."""
    res = {}
    for Jp in range(abs(Lp - S), Lp + S + 1):
        if abs(J - Jp) > 1 or (J == 0 and Jp == 0):
            res[Jp] = sp.Integer(0)
            continue
        res[Jp] = sp.nsimplify((2 * L + 1) * (2 * Jp + 1) * wigner_6j(J, 1, Jp, Lp, S, L) ** 2)
    return res


def centre_of_gravity(Ga, Gb, beta_gb, dl):
    """Centre of gravity of the fourth-order line: sum of weight * position over sum of weights.
    The returned-atom term is symmetric about 0, so it enters the denominator only."""
    return dl * (1 / Ga - 1 / Gb) / (1 / Ga + 1 / Gb - beta_gb / (Ga * Gb))


def main():
    res = {}
    out("RV4 item 3: checks against exact limits and published results")
    out("=" * 100)

    # ------------------------------------------------------------------ A1
    out("A1. Branching of 3 3D1 (LS coupling, electric dipole), exact")
    br = branching(1, 2, 1, 1)
    out(f"    3 3D1 -> 2 3P0 : {br[0]},   -> 2 3P1 : {br[1]},   -> 2 3P2 : {br[2]};   sum = {sum(br.values())}")
    assert br[0] == sp.Rational(5, 9) and br[1] == sp.Rational(5, 12) and br[2] == sp.Rational(1, 36)
    br2, br3 = branching(2, 2, 1, 1), branching(3, 2, 1, 1)
    out(f"    for comparison 3 3D2 -> 2 3P0,1,2 : {br2[0]}, {br2[1]}, {br2[2]};   3 3D3 -> 2 3P0,1,2 : {br3[0]}, {br3[1]}, {br3[2]}")
    out("    (an atom moved by a collision from 3 3D1 to 3 3D2 or 3 3D3 cannot return to 2 3P0; 3 3D1 -> 2 3S1 is not")
    out("    an electric dipole transition: 2 3S1 is reached only through 2 3P_J, at 1083 nm)")
    assert sum(br.values()) == 1 and br2[0] == 0 and br3[0] == 0 and sum(br2.values()) == 1 and sum(br3.values()) == 1
    res["branching_3D1"] = [str(br[j]) for j in (0, 1, 2)]

    # ------------------------------------------------------------------ A2
    out("")
    out("A2. Direction of the photon that returns the atom to 2 3P0 (M = 0 -> J = 0, dipole along the polarization,")
    out("    seen along the beam axis, which is perpendicular to it): p(u) = (3/8)(1 + u^2)")
    u = sp.Symbol("u", real=True)
    p = sp.Rational(3, 8) * (1 + u**2)
    norm = sp.integrate(p, (u, -1, 1)); m2 = sp.integrate(p * u**2, (u, -1, 1))
    rule = {-1: sp.Rational(1, 5), 0: sp.Rational(3, 5), 1: sp.Rational(1, 5)}
    out(f"    integral = {norm}, <u^2> = {m2};  three-point rule (1/5, 3/5, 1/5) at u = -1, 0, +1: <u^2> = {sum(w * k**2 for k, w in rule.items())}")
    assert norm == 1 and m2 == sp.Rational(2, 5) and sum(w * k**2 for k, w in rule.items()) == m2 and sum(rule.values()) == 1

    # ------------------------------------------------------------------ A3
    out("")
    out("A3. Limits of the centre of gravity b = delta (Gb - Ga)/(Ga + Gb - beta gb)  [formula: rv4_perturbative.py]")
    Ga, Gb, gb, beta, dl, gab = sp.symbols("Gamma_a Gamma_b gamma_b beta delta gamma_ab", positive=True)
    b = sp.simplify(centre_of_gravity(Ga, Gb, beta * gb, dl))
    assert sp.simplify(b - dl * (Gb - Ga) / (Ga + Gb - beta * gb)) == 0
    lim_norecoil = b.subs(dl, 0)
    lim_hole = sp.limit(b.subs(beta, 0), Gb, sp.oo)
    lim_sym = sp.simplify(b.subs({beta: 0, Gb: Ga}))
    out(f"    no recoil (delta = 0):                           b = {lim_norecoil}")
    out(f"    lower-level hole alone (Gb -> infinity, beta=0): b = {lim_hole}")
    out(f"    symmetric doublet (Ga = Gb, beta = 0):           b = {lim_sym}")
    assert lim_norecoil == 0 and lim_hole == dl and lim_sym == 0
    # the whole line shape at delta = 0 is even in D, and b is odd in delta
    D, uu = sp.symbols("D u", real=True)
    L = lambda z: gab / (gab**2 + z**2)                                           # noqa: E731
    S3 = L(D - dl) / Ga + L(D + dl) / Gb - beta * gb / (Ga * Gb) * (L(D + uu * dl) + L(D - uu * dl)) / 2
    assert sp.simplify(S3.subs(dl, 0) - S3.subs(dl, 0).subs(D, -D)) == 0
    assert sp.simplify(S3.subs({D: -D, dl: -dl}) - S3) == 0
    out("    the line shape at delta = 0 is even in D, and S(-D, -delta) = S(D, delta): every odd moment is odd in delta")

    # ------------------------------------------------------------------ A4
    out("")
    out("A4. Kol'chenko, Rautian and Sokolovskii (1969), eq. (4.8) [read from the paper]: saturation term")
    out("    (tau_m/tau) G^2/(G^2 + (Om + delta)^2) + (tau_n/tau) G^2/(G^2 + (Om - delta)^2), m = upper, n = lower level,")
    out("    tau_l = 1/Gamma_l.  Centre of gravity: delta (tau_n - tau_m)/(tau_n + tau_m)")
    tm, tn = sp.symbols("tau_m tau_n", positive=True)
    krs = dl * (tn - tm) / (tn + tm)
    mine = b.subs({beta: 0, Ga: 1 / tn, Gb: 1 / tm})
    out(f"    this work at beta = 0 minus KRS: {sp.simplify(mine - krs)}")
    assert sp.simplify(mine - krs) == 0
    krs_he = float(krs.subs({dl: 1, tn: 98.0, tm: 1e3 / (2 * math.pi * 11.26)}))
    out(f"    helium numbers (98 ns, 14.13 ns), no return of atoms: b = {krs_he:+.4f} delta")
    res["krs_no_return_over_delta"] = krs_he

    # ------------------------------------------------------------------ A5
    out("")
    out("A5. Borde (1976) [read from the paper], probe absorption to all orders in the saturating wave; with his")
    out("    labels a = upper, b = lower.  At lowest order his bracket reduces to 1/gamma_a for the term resonant at")
    out("    omega - omega0 = -delta and, by his interchange rule (gamma_a <-> gamma_b, delta -> -delta), 1/gamma_b at +delta:")
    out("    the same two Lorentzians as A4.  His terms in 3 delta carry a factor (Omega+)^2: they are of higher order in the")
    out("    light intensity, so they are absent from the fourth-order result and present in the numerical solver.")
    Om, Gs = sp.symbols("Omega Gamma_s", positive=True)       # Rabi frequency squared -> 0, Gamma = gamma_ab sqrt(1+S) -> gamma_ab
    w = sp.Symbol("w", real=True)                               # w = omega - omega0
    ga_, gb_ = sp.symbols("gamma_a gamma_b", positive=True)

    def borde_bracket(gam_this, gam_other, sgn):
        """Borde's square bracket for one of the two terms, as printed (sgn = +1: the term written out,
        resonant at w = -delta; sgn = -1: gamma_a <-> gamma_b and delta -> -delta)."""
        d = sgn * dl
        Dn = 1 + Om**2 * (1 / (gam_this + 2 * Gs - 2 * sp.I * (w + 3 * d)) + 1 / (gam_other + 2 * Gs - 2 * sp.I * (w + d))) * (
            1 / (gab + Gs - 2 * sp.I * (w + d)) + 1 / (gab + 3 * Gs - 2 * sp.I * (w + 3 * d)))
        S = 2 / gab * (1 / gam_this + 1 / gam_other) * Om**2
        inner = (1 / (gab + Gs - 2 * sp.I * (w + d))) * (
            1 / (gam_other + 2 * Gs - 2 * sp.I * (w + d)) + 1 / (gam_this + 2 * Gs - 2 * sp.I * (w + 3 * d))) * Om**2 / gam_this \
            + sp.Rational(1, 2) * (sp.sqrt(1 + S) - 1) / (gam_other + 2 * Gs - 2 * sp.I * (w + d))
        return 1 / gam_this - inner / Dn
    lead_a = sp.simplify(borde_bracket(ga_, gb_, +1).subs(Om, 0))
    lead_b = sp.simplify(borde_bracket(gb_, ga_, -1).subs(Om, 0))
    out(f"    bracket at zero saturating intensity: {lead_a} (term at -delta), {lead_b} (term at +delta)")
    assert lead_a == 1 / ga_ and lead_b == 1 / gb_
    # the 3 delta terms enter at relative order Omega^2
    d1 = sp.simplify(sp.diff(borde_bracket(ga_, gb_, +1), Om).subs(Om, 0))
    d2 = sp.simplify(sp.diff(borde_bracket(ga_, gb_, +1), Om, 2).subs(Om, 0))
    assert d1 == 0 and d2 != 0 and d2.has(dl)
    out("    first derivative of the bracket in the Rabi frequency at zero: 0;  second: non-zero, contains 3 delta  (checked)")

    # ------------------------------------------------------------------ A6
    out("")
    out("A6. Light-pressure shift of a closed transition (Zelevinsky and Gabrielse, arXiv:physics/0401074v1, eqs. (1)-(3))")
    out("    Their model: every atom leaves the beam after a time tau; upper level decays at Gamma back to the lower one.")
    out("    In this work's terms: Ga = 1/tau, Gb = Gamma + 1/tau, gb = Gamma, beta = 1, gamma_ab = Gamma/2.")
    Gm, tau, x = sp.symbols("Gamma tau x", positive=True)
    sub = {Ga: 1 / tau, Gb: Gm + 1 / tau, gb: Gm, beta: 1}
    b_lp = sp.simplify(b.subs(sub))
    out(f"    centre of gravity: b = {b_lp}      (published: delta_omega = eps_r tau Gamma / 2, with eps_r = delta)")
    assert sp.simplify(b_lp - dl * Gm * tau / 2) == 0
    S_lp = S3.subs(sub).subs(gab, Gm / 2)
    S0 = S_lp.subs(dl, 0)
    first = sp.diff(S_lp, dl).subs(dl, 0)
    shape = sp.simplify((S0 + dl * first) / (2 * S0 * (1 + x**2)) .subs(D, x * Gm / 2).subs(D, x * Gm / 2))
    shape = sp.simplify(((S0 + dl * first) / (2 * S0)).subs(D, x * Gm / 2) / (1 + x**2))
    target = 1 / (2 * (x**2 + 1)) + dl * tau * x / (x**2 + 1) ** 2
    out(f"    line shape to first order in delta, x = 2 D / Gamma, up to a constant factor: {sp.factor(shape)}")
    out("    published eq. (2):                                                           1/(2 (x^2 + 1)) + eps_r tau x/(x^2 + 1)^2")
    assert sp.simplify(shape - target) == 0
    out("    difference: 0   => the general formula contains the published light-pressure shift as a special case.")
    out("    (The 'closed transition' line of rv4_perturbative_output.txt, b = delta (Gb - Ga)/Ga, is the same formula with")
    out("    Gb = gb, i.e. no loss from the upper level other than decay; with Ga = 1/tau, Gb = Gamma it is delta (Gamma tau - 1),")
    out("    which differs from the published model only in that the published model also lets upper-level atoms leave.)")

    # ------------------------------------------------------------------ A7
    out("")
    out("A7. LU16's straight line through three equally spaced pressures 100, 150, 200 mTorr")
    f1, f2, f3, P = sp.symbols("f1 f2 f3 P")
    xs = [sp.Rational(1, 10), sp.Rational(3, 20), sp.Rational(1, 5)]
    a0, a1 = sp.symbols("a0 a1")
    chi = sum((a0 + a1 * xx - ff) ** 2 for xx, ff in zip(xs, (f1, f2, f3)))
    sol = sp.solve([sp.diff(chi, a0), sp.diff(chi, a1)], [a0, a1])
    out(f"    least-squares intercept at P = 0: {sp.factor(sol[a0])};  slope: {sp.factor(sol[a1])} per Torr")
    assert sp.simplify(sol[a0] - (11 * f1 + 2 * f2 - 7 * f3) / 6) == 0
    res["intercept_weights"] = ["11/6", "2/6", "-7/6"]

    # ------------------------------------------------------------------ B1
    out("")
    out("B1. (numerical) Lorentzian of half-width g1 convolved with a normalized Lorentzian of half-width g2")
    g1, g2 = 9.0, 20.0
    xg = np.linspace(-40000.0, 40000.0, 1600001)                       # MHz
    dxg = xg[1] - xg[0]
    worst = 0.0
    for D0 in (0.0, 7.0, 25.0):
        conv = float(np.sum(g1 / (g1**2 + (D0 - xg) ** 2) * (g2 / math.pi) / (g2**2 + xg**2)) * dxg)
        exact = (g1 + g2) / ((g1 + g2) ** 2 + D0**2)
        worst = max(worst, abs(conv / exact - 1))
    out(f"    against the Lorentzian of half-width g1 + g2, at D = 0, 7, 25 MHz: largest relative difference {worst:.1e}")
    assert worst < 1e-3
    res["convolution_check"] = worst

    # ------------------------------------------------------------------ B2
    out("")
    out("B2. (numerical) density-matrix solver, helium rates without collisions, weak light: fitted centre against")
    out("    the recoil frequency (the recoil is scaled by kappa; no recoil is the limit kappa -> 0)")
    DELTA = 0.144290
    GA, GB = 1e3 / (2 * math.pi * 98.0), 11.26
    GAB = 0.5 * (GA + GB)
    BG = 5.0 / 9.0 * GB
    exact = (GB - GA) / (GA + GB - BG)
    Dg = np.linspace(-30.0, 30.0, 25)
    rows = []
    for kappa in (4.0, 2.0, 1.0):
        d = kappa * DELTA
        N = int((30.0 + 16.0 * GAB) / (2 * d)) + 1
        G = Gobe(N, 4, d, GA, GB, GAB, BG)
        g = 0.03
        S = np.array([G.cross(Dv, g, g) for Dv in Dg])
        c, wfit, amp, off = lorentz_fit(Dg, S)
        rows.append((kappa, c, c / d, wfit))
        out(f"    kappa = {kappa:3.1f} (delta' = {1e3 * d:6.1f} kHz): fitted centre {1e3 * c:+8.2f} kHz = {c / d:+.4f} delta',  FWHM {wfit:.3f} MHz")
    out(f"    fourth-order formula: {exact:+.4f} delta';  natural FWHM {2 * GAB:.3f} MHz")
    dev = [r[2] / exact - 1 for r in rows]
    out("    centre / (formula * delta') - 1: " + ", ".join(f"{x:+.1e}" for x in dev)
        + f";  (delta'/gamma_ab)^2 = " + ", ".join(f"{(r[0] * DELTA / GAB) ** 2:.1e}" for r in rows))
    assert abs(dev[2]) < 1e-3 and abs(dev[1]) < 3e-3 and abs(dev[0]) < 3e-2
    assert abs(dev[0]) > abs(dev[1]) > abs(dev[2])
    assert rows[0][1] > rows[1][1] > rows[2][1] > 0
    out("    => the displacement is proportional to the recoil frequency, up to a correction that falls at least as")
    out("       fast as (delta'/gamma_ab)^2 (2% when the recoil is scaled by 4, 0.01% for helium's own recoil);")
    out("       it vanishes with the recoil: no recoil gives b = 0.")
    res["recoil_scaling"] = [{"kappa": r[0], "centre_MHz": r[1], "centre_over_delta": r[2], "fwhm_MHz": r[3]} for r in rows]
    res["b_radiative_over_delta"] = exact

    (HERE / "rv4_checks.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_checks_output.txt").write_text("\n".join(lines) + "\n")
    out("")
    out("all checks passed")


if __name__ == "__main__":
    main()
