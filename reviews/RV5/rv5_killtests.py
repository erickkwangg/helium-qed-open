#!/usr/bin/env python3
"""RV5, part 5 (item 3): what the lead predicts for other levels.  Exploratory (D-013); estimates.

The lead's energy, in alpha^7 m, for a state with radial contact weight |Psi(0, r)|^2:
  beyond alpha^7:  (Z/(2 pi)) <4 pi delta^3(r_1) Rem(Z^2 alpha r_2)/r_2>
  beyond alpha^6:  the same with Rem + U7,  U7(s) = (88/45)[ln s + gamma - 193/165 + ln k0],  ln k0 = 2.98412856 (H 1s, Ry)
"Beyond alpha^6" is what is missing when the published theory of a level has no two-electron alpha^7 term
(3D levels: arXiv:2006.05115; singlets: no complete alpha^7 theory).

Only 2^3S and 2^3P of helium have project wave functions (rv5_spectrum.py).  Everything else here uses a
product of hydrogenic orbitals: 1s of charge Z and n l of charge Z - 1, symmetrized (singlet S), antisymmetrized
(triplet S) or plain (l > 0, where the exchange term vanishes at the nucleus).  How good that is can be read
off the two states where both exist: the model/true ratio is printed.  The model numbers are sizes for the
kill-test table, not results.

Run:  python3 reviews/RV5/rv5_killtests.py    (under a minute)
"""
import json
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rv5_spectrum import load_grid, ALPHA  # noqa: E402

mp.mp.dps = 25
LNK0 = mp.mpf("2.984128555765498")
A7M_MHZ = float(ALPHA**5 * mp.mpf("6579683920.502"))     # alpha^7 m c^2/h = alpha^5 * 2 R_inf c, MHz


def hyd_radial(n, l, zeta):
    """normalized hydrogenic radial function R_nl(r) for charge zeta (mpmath)"""
    def R(r):
        rho = 2 * zeta * r / n
        norm = mp.sqrt((2 * zeta / n)**3 * mp.factorial(n - l - 1) / (2 * n * mp.factorial(n + l)))
        return norm * mp.exp(-rho / 2) * rho**l * mp.laguerre(n - l - 1, 2 * l + 1, rho)
    return R


def gl(breaks, npts=40):
    x, w = np.polynomial.legendre.leggauss(npts)
    out = []
    for a, b in zip(breaks[:-1], breaks[1:]):
        out += [(mp.mpf(0.5 * (b - a) * xi + 0.5 * (a + b)), mp.mpf(0.5 * (b - a) * wi)) for xi, wi in zip(x, w)]
    return out


def contact_average(Z, n, l, sign, h, zeta=None):
    """<4 pi delta^3(r_1) h(r_2)> for the (anti)symmetrized product 1s(Z) x nl(zeta); sign = -1 triplet, +1 singlet (S states)."""
    zeta = Z - 1 if zeta is None else zeta
    R1 = hyd_radial(1, 0, Z)
    Rn = hyd_radial(n, l, zeta)
    scale = n * n / mp.mpf(zeta)
    nodes = [(x * scale / 4, w * scale / 4) for x, w in gl([0, 0.005, 0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2, 3, 4, 6, 9, 13, 18, 25, 40], 32)]
    if l == 0:
        S = mp.fsum(w * r * r * R1(r) * Rn(r) for r, w in nodes)
        a0, b0 = R1(0), Rn(0)
        # |Psi(0,r)|^2 = (1/(4 pi)^2) [a0 Rn(r) + sign b0 R1(r)]^2 / (2 (1 + sign S^2)); 4 pi Int d^3r -> (4 pi)^2 Int r^2 dr
        return mp.fsum(w * r * r * (a0 * Rn(r) + sign * b0 * R1(r))**2 * h(r) for r, w in nodes) / (2 * (1 + sign * S * S))
    a0 = R1(0)
    return mp.fsum(w * r * r * (a0 * Rn(r))**2 * h(r) for r, w in nodes) / 2


def main():
    Rem, _, _ = load_grid()
    out = {"alpha7m_MHz": A7M_MHZ, "rows": []}

    def U7(s):
        return mp.mpf(88) / 45 * (mp.log(s) + mp.euler - mp.mpf(193) / 165 + LNK0)

    def shifts(Z, n, l, sign, zeta=None):
        s_of = lambda r: Z * Z * ALPHA * r      # noqa: E731
        q3 = contact_average(Z, n, l, sign, lambda r: 1 / r, zeta)
        rem = Z / (2 * mp.pi) * contact_average(Z, n, l, sign, lambda r: Rem(s_of(r)) / r, zeta)
        a7 = Z / (2 * mp.pi) * contact_average(Z, n, l, sign, lambda r: U7(s_of(r)) / r, zeta)
        return float(q3), float(rem), float(a7)

    true = json.load(open(os.path.join(HERE, "rv5_spectrum.json")))["states"]
    t = {"2^3S": float(true["2^3S_omega10"]["remainder_beyond_alpha7"]), "2^3P": float(true["2^3P_omega10"]["remainder_beyond_alpha7"])}
    print(f"alpha^7 m = {A7M_MHZ:.5f} MHz")
    print("Hydrogenic-product model (1s of charge Z, n l of charge Z - 1), in alpha^7 m; MHz in brackets")
    print(f"{'system':8} {'state':6} {'Q3 model':>9} {'beyond a^7':>12} {'model a^7 term':>15} {'beyond a^6':>12}")
    cases = [("He", 2, "2^3S", 2, 0, -1), ("He", 2, "2^1S", 2, 0, +1), ("He", 2, "2^3P/2^1P", 2, 1, 0),
             ("He", 2, "3^3S", 3, 0, -1), ("He", 2, "3^1S", 3, 0, +1), ("He", 2, "3P", 3, 1, 0), ("He", 2, "3D", 3, 2, 0), ("He", 2, "8D", 8, 2, 0),
             ("Li+", 3, "2^3S", 2, 0, -1), ("Li+", 3, "2^3P", 2, 1, 0),
             ("Be2+", 4, "2^3S", 2, 0, -1), ("Be2+", 4, "2^3P", 2, 1, 0),
             ("B3+", 5, "2^3S", 2, 0, -1), ("B3+", 5, "2^3P", 2, 1, 0)]
    res = {}
    for sysn, Z, st, n, l, sign in cases:
        q3, rem, a7 = shifts(Z, n, l, sign)
        res[(sysn, st)] = (q3, rem, a7)
        out["rows"].append({"system": sysn, "Z": Z, "state": st, "Q3_model": q3, "beyond_alpha7": rem, "alpha7_term": a7, "beyond_alpha6": rem + a7,
                            "beyond_alpha7_MHz": rem * A7M_MHZ, "beyond_alpha6_MHz": (rem + a7) * A7M_MHZ})
        print(f"{sysn:8} {st:10} {q3:9.4f} {rem:10.4f} ({rem * A7M_MHZ:+.3f}) {a7:13.4f} {rem + a7:10.4f} ({(rem + a7) * A7M_MHZ:+.3f})")
    print("\nHow good is the model?  Helium, model over the correlated wave function (remainder beyond alpha^7):")
    for st, key in (("2^3S", ("He", "2^3S")), ("2^3P", ("He", "2^3P/2^1P"))):
        print(f"  {st}: model {res[key][1]:.4f}, correlated {t[st]:.4f}, ratio {res[key][1] / t[st]:.3f}")
    out["model_over_true"] = {"2^3S": res[("He", "2^3S")][1] / t["2^3S"], "2^3P": res[("He", "2^3P/2^1P")][1] / t["2^3P"]}
    # 2^3S - 2^3P for the ions: the model difference and the same scaled by helium's model/true ratios
    print("\n2^3S - 2^3P transition: change of theory = E(2^3P) - E(2^3S) shift, MHz (model; then with helium's two ratios applied)")
    rS, rP = out["model_over_true"]["2^3S"], out["model_over_true"]["2^3P"]
    for sysn in ("He", "Li+", "Be2+", "B3+"):
        s_ = res[(sysn, "2^3S")][1]
        p_ = res[(sysn, "2^3P/2^1P" if sysn == "He" else "2^3P")][1]
        d_model = (p_ - s_) * A7M_MHZ
        d_scaled = (p_ / rP - s_ / rS) * A7M_MHZ
        print(f"  {sysn:5}: model {d_model:+.3f}; helium-scaled {d_scaled:+.3f}   (levels: 2^3S {s_ * A7M_MHZ:+.2f}, 2^3P {p_ * A7M_MHZ:+.2f} MHz)")
        out.setdefault("transition_2S_2P_MHz", {})[sysn] = {"model": d_model, "helium_scaled": d_scaled}
    # helium with the project's wave functions and N6's corrections (N6's numbers, quoted)
    print("\nHelium n = 2 with the correlated wave functions (mine, N1's form): 2^3S %.4f, 2^3P %.4f alpha^7 m;" % (t["2^3S"], t["2^3P"]))
    print("  N6's final values -3.63 +- 0.10 and -3.39 +- 0.10 add +0.012 and +0.009 (not re-derived here).")
    for nm, v in (("2^3S", -3.63), ("2^3P", -3.39)):
        print(f"  {nm}: {v} alpha^7 m = {v * A7M_MHZ:+.4f} MHz (+- {0.10 * A7M_MHZ:.4f})")
    print(f"  2^3S - 2^3P transition: theory changes by {(-3.39 + 3.63) * A7M_MHZ:+.4f} MHz")
    small_effects(Rem, res, out)
    table(res, out)
    json.dump(out, open(os.path.join(HERE, "rv5_killtests.json"), "w"), indent=1)


def small_effects(Rem, res, out):
    """Sizes of the lead's effect on the fine structure and on the isotope shift (orders of magnitude, not results)."""
    print("\nFine structure of 2^3P: the lead is spin-independent.  A spin-dependent partner needs the outer electron's")
    print("  orbital motion (for a static electron, charge x magnetic moment x a spherical core has no allowed scalar).")
    print("  Size of the spin-orbit term of an electron moving in the remainder as a potential V(r):")
    print("  H = (alpha^2/2) (1/r) dV/dr L.S,  V(r) = alpha^5 (Z^4/pi) Rem(Z^2 alpha r)/r hartree  (2p of charge 1, Z = 2)")
    Z = 2
    R2p = hyd_radial(2, 1, 1)
    V = lambda r: Z**4 / mp.pi * Rem(Z * Z * ALPHA * r) / r      # noqa: E731  in alpha^7 m
    nodes = gl([0.02, 0.05, 0.1, 0.2, 0.4, 0.7, 1, 1.5, 2, 3, 4, 6, 9, 13, 18, 25, 40], 24)
    dV = lambda r: (V(r * (1 + mp.mpf("1e-4"))) - V(r * (1 - mp.mpf("1e-4")))) / (2e-4 * r)      # noqa: E731
    vavg = mp.fsum(w * r * r * R2p(r)**2 * V(r) for r, w in nodes)
    c = ALPHA**2 / 2 * mp.fsum(w * r * r * R2p(r)**2 * dV(r) / r for r, w in nodes)     # alpha^7 m per unit of L.S
    c_hz = float(c) * A7M_MHZ * 1e6
    print(f"  check, <V> over 2p = {float(vavg):.4f} alpha^7 m (the table's 2^3P model value {res[('He', '2^3P/2^1P')][1]:.4f})")
    print(f"  c = {float(c):.3e} alpha^7 m = {c_hz:.2f} Hz per unit of L.S;  L.S = -2, -1, +1 for J = 0, 1, 2")
    print(f"  intervals: nu_01 changes by {-c_hz:+.2f} Hz, nu_12 by {-2 * c_hz:+.2f} Hz, nu_02 by {-3 * c_hz:+.2f} Hz")
    print("  (measured to 25-60 Hz, theory +-1700 Hz: no visible change.  Order of magnitude only: the magnetic part")
    print("   of the retarded interaction is not a potential, and can change the number by a factor of a few.)")
    out["fine_structure_Hz_per_LS"] = c_hz
    # isotope shift: the term scales as (reduced mass)^3 at leading order
    me_u = mp.mpf("5.48579909065e-4")
    m3, m4 = mp.mpf("3.014932247") , mp.mpf("4.001506179")       # nuclear masses, u (CODATA 2018 helion and alpha)
    fac = 3 * me_u * (1 / m3 - 1 / m4)
    d_sp = (-3.39 + 3.63) * A7M_MHZ
    d_ss = (res[("He", "2^1S")][1] - res[("He", "2^3S")][1]) * A7M_MHZ
    print(f"\nIsotope shift 3He - 4He: with a (reduced mass)^3 scaling the lead changes it by 3 m_e (1/M_3 - 1/M_4) = {float(fac):.3e} of itself:")
    print(f"  2^3S - 2^3P: {float(fac) * d_sp * 1e6:+.1f} Hz (today's tension with the muonic radius difference: 11.8(4.5) kHz)")
    print(f"  2^3S - 2^1S: {float(fac) * d_ss * 1e6:+.1f} Hz with the model's singlet-triplet difference {d_ss:+.3f} MHz (today: 0.9(7) kHz)")
    print(f"  each level: {float(fac) * 0.494 * 1e6:.0f} Hz.  Recoil corrections to the mechanism itself are of the same order, not computed.")
    out["isotope_factor"] = float(fac)


def table(res, out):
    """The kill-test table: theory - experiment today and with the lead.  Inputs: reviews/RV5/killtest_inputs.md (one transcription)."""
    S, P = 3.63 * A7M_MHZ, 3.39 * A7M_MHZ            # N6: the ionization energies go up by these (MHz)
    u = 0.10 * A7M_MHZ                               # N6's +-0.10 alpha^7 m
    D3, uD = 0.1179, 0.007                           # N1 (P-056): 3D, beyond alpha^6; my model gives the same number
    D8 = -res[("He", "8D")][1] * A7M_MHZ - res[("He", "8D")][2] * A7M_MHZ
    q = lambda *a: float(np.sqrt(sum(x * x for x in a)))      # noqa: E731
    rows = [
        # name, th-exp today, its unc, change of theory with the lead, unc of the change, unit, remark
        ("E_I(2^3S_1), C25", -0.4772, 0.0523, +S, u, "MHz", "the anomaly itself"),
        ("E_I(2^3P centroid), C25 - H24", -0.4420, 0.0171, +P, u, "MHz", "the anomaly itself (shares E_I(2^3S) with row 1)"),
        ("nu(2^3S - 2^3P centroid), H24", -0.0352, 0.0540, S - P, q(u, u), "MHz", "agrees before and after"),
        ("nu(2^3S_1 - 3^3D_1), DO97", -0.462, 0.076, S - D3, q(u, uD), "MHz", "3D theory has no two-electron alpha^7"),
        ("nu(2^3P_0 - 3^3D_1), LU16 as published", -0.489, 0.032, P - D3, q(u, uD), "MHz", "stays in conflict"),
        ("  same, LU16 lowered by 0.177(29) (P-069, RV4)", -0.312, 0.043, P - D3, q(u, uD), "MHz", "repository's own correction, not the experimenters'"),
        ("E_I(3^3D_1) route A, C25 - DO97", -0.0152, 0.0608, +D3, uD, "MHz", "agrees today"),
        ("E_I(3^3D_1) route B, C25 - H24 - LU16", +0.0473, 0.0367, +D3, uD, "MHz", "agrees today; conflict with the lead"),
        ("  same, LU16 lowered by 0.177(29)", +0.0473 - 0.177, q(0.006, 0.040, 0.023), +D3, uD, "MHz", ""),
        ("3^1D_2 - 3^3D_1 interval (Y20)", +0.086, 0.037, 0.0, 0.001, "MHz", "spin-independent: no change"),
        ("nu(2^3S_1 - 8^3D_1), Wu and Wang 2025", -0.421, 0.075, S - D8, u, "MHz", "experiment from the abstract only"),
        ("2^3P_0 - 2^3P_1, HE24", -2.52, 1.70, 0.0, 0.01, "kHz", "no change (Hz level)"),
        ("2^3P_1 - 2^3P_2, K18", +2.31, 1.70, 0.0, 0.01, "kHz", "no change"),
        ("2^3P_0 - 2^3P_2, K18 + HE24", -0.21, 1.70, 0.0, 0.01, "kHz", "no change"),
        ("isotope shift 2^3S - 2^1S (vs muonic), PPY25", +0.92, 0.72, 0.0, 0.02, "kHz", "no change (< 0.02 kHz)"),
        ("isotope shift 2^3S - 2^3P (vs muonic), H24", +11.8, 4.5, 0.0, 0.01, "kHz", "no change"),
    ]
    print("\nKILL-TEST TABLE.  d = theory - experiment; sigma = |d| / uncertainty; 'with the lead' adds the lead's change of theory")
    print(f"{'quantity':52} {'today':>18} {'sigma':>6} {'change':>9} {'with the lead':>18} {'sigma':>6}  remark")
    out["table"] = []
    for name, d0, u0, ch, uch, unit, rem_ in rows:
        d1, u1 = d0 + ch, q(u0, uch)
        print(f"{name:52} {d0:+9.4f}({u0:.4f}) {abs(d0) / u0:6.1f} {ch:+9.4f} {d1:+9.4f}({u1:.4f}) {abs(d1) / u1:6.1f}  {unit}; {rem_}")
        out["table"].append({"quantity": name, "today": d0, "unc_today": u0, "sigma_today": abs(d0) / u0, "change": ch,
                             "with_lead": d1, "unc_with_lead": u1, "sigma_with_lead": abs(d1) / u1, "unit": unit, "remark": rem_})
    # weighted mean of the two 3^3D_1 routes (they share C25; treated as independent, which slightly understates the error)
    a, ua, b, ub = -0.0152, 0.0608, 0.0473, 0.0367
    wm = (a / ua**2 + b / ub**2) / (1 / ua**2 + 1 / ub**2)
    um = (1 / ua**2 + 1 / ub**2) ** -0.5
    print(f"  E_I(3^3D_1), weighted mean of routes A and B: today {wm:+.4f}({um:.4f}) = {abs(wm) / um:.1f} sigma; "
          f"with the lead {wm + D3:+.4f}({q(um, uD):.4f}) = {abs(wm + D3) / q(um, uD):.1f} sigma")
    out["3D_mean"] = {"today": wm, "unc": um, "with_lead": wm + D3, "sigma_with_lead": abs(wm + D3) / q(um, uD)}
    # 3D three ways: the published theory has no two-electron alpha^7 term.  The strict alpha^7 term of the model and the
    # lead's resummed value move E_I(3D) in opposite directions.
    a7_3d = res[("He", "3D")][2] * A7M_MHZ            # level shift of the alpha^7 term alone, MHz (positive: E_I goes down)
    print(f"  3D three ways (MHz): the model's alpha^7 term alone moves the level by {a7_3d:+.4f} (E_I down); the lead by {-D3:+.4f} (E_I up).")
    print("    theory - experiment for E_I(3^3D_1):        as published      + alpha^7 term only      + the lead")
    for nm, d0, u0 in (("route A (C25 - DO97)", a, ua), ("route B (C25 - H24 - LU16)", b, ub), ("weighted mean", wm, um),
                       ("route B, LU16 lowered by 0.177(29)", b - 0.177, q(0.006, 0.040, 0.023))):
        cells = [(d0, u0), (d0 - a7_3d, q(u0, uD)), (d0 + D3, q(u0, uD))]
        print(f"    {nm:36} " + "   ".join(f"{d:+.3f}({u_:.3f}) {abs(d) / u_:3.1f} sig" for d, u_ in cells))
    out["3D_three_ways"] = {"alpha7_term_MHz": a7_3d, "lead_MHz": -D3}
    # rows without discriminating power: the lead's change against the theory uncertainty
    print("\nNo discriminating power today (theory uncertainty far above the predicted change); MHz:")
    m = {k: (v[1] * A7M_MHZ, (v[1] + v[2]) * A7M_MHZ) for k, v in res.items()}
    weak = [
        ("E_I(2^1S_0), CL21", -2.49, 1.90, -m[("He", "2^1S")][1], "alpha^7 of 2^1S is an estimate; change = model, beyond alpha^6"),
        ("nu(2^3S_1 - 2^1S_0), ST26 (48 Hz)", +1.25, 0.80, m[("He", "2^1S")][1] - m[("He", "2^3S")][1], "both alpha^7 terms estimated in PPY17; model, beyond alpha^6"),
        ("nu(2^1S_0 - 2^1P_1), Luo 2013", -1.4, 2.3, m[("He", "2^3P/2^1P")][1] - m[("He", "2^1S")][1], "model, beyond alpha^6"),
        ("nu(2^1S_0 - 3^1D_2), HU18", -2.5, 1.9, m[("He", "3D")][1] - m[("He", "2^1S")][1], "2^1S alpha^7 estimated; model, beyond alpha^6"),
        ("nu(2^3S_1 - 2^1P_1), NO14", +0.5, 1.5, m[("He", "2^3P/2^1P")][1] - m[("He", "2^3S")][1], "both alpha^7 terms estimated; model, beyond alpha^6"),
        ("nu(2^1P_1 - 3^1D_2), Luo 2013", -1.3, 0.5, m[("He", "3D")][1] - m[("He", "2^3P/2^1P")][1], "2^1P alpha^7 estimated (0.4 of the 0.5); model, beyond alpha^6"),
        ("nu(2^3S_1 - 3^3P_0), Pavone 1994", -0.1, 1.0, S - (-m[("He", "3P")][1]), "3P theory without alpha^7 (DB25); 2^3S beyond alpha^7, 3P model beyond alpha^6"),
        ("Li+ 2^3S_1 - 2^3P_0, Riis 1994", -1.26, 3.03, m[("Li+", "2^3P")][0] - m[("Li+", "2^3S")][0], "model; helium-scaled +0.25"),
        ("Li+ 2^3S_1 - 2^3P_2", -0.99, 3.03, m[("Li+", "2^3P")][0] - m[("Li+", "2^3S")][0], "model"),
        ("Be2+ 2^3S_1 - 2^3P_0, Scholl 1993", -44.4, 20.1, m[("Be2+", "2^3P")][0] - m[("Be2+", "2^3S")][0], "model; helium-scaled +1.6"),
        ("Be2+ 2^3S_1 - 2^3P_2", -98.3, 18.5, m[("Be2+", "2^3P")][0] - m[("Be2+", "2^3S")][0], "model; experiment doubted by YPP22"),
        ("B3+ 2^3S_1 - 2^3P_0, Dinneen 1991", -78.0, 394.0, m[("B3+", "2^3P")][0] - m[("B3+", "2^3S")][0], "model"),
        ("B3+ 2^3S_1 - 2^3P_2", +120.0, 276.0, m[("B3+", "2^3P")][0] - m[("B3+", "2^3S")][0], "model"),
    ]
    out["table_no_power"] = []
    for name, d0, u0, ch, rem_ in weak:
        print(f"{name:40} today {d0:+8.2f}({u0:.2f}) = {abs(d0) / u0:4.1f} sigma; change {ch:+7.2f}; then {d0 + ch:+8.2f} = {abs(d0 + ch) / u0:4.1f} sigma;  {rem_}")
        out["table_no_power"].append({"quantity": name, "today": d0, "unc": u0, "change_model": ch, "remark": rem_})


if __name__ == "__main__":
    main()
