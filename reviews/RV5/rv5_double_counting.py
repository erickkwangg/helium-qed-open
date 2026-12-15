#!/usr/bin/env python3
"""RV5, part 2 (item 1, double counting): the published terms of order alpha^4 ... alpha^7, evaluated in
the model's own limit, against the small-distance expansion of the retarded potential.  Exploratory (D-013).

The model limit ("frozen core"): one core electron bound to the nucleus, treated as a sum of dipole
excitations (energy w, oscillator strength f, <n|p|0> = i w <n|r|0>, d^2 = |<n|x|0>|^2 = f/(2w)); the
outer electron sits at a fixed point R, far outside the core, and its momentum operator acts on whatever
depends on R (rule for a real wave packet chi(R):  <O p_2> = -(i/2)[<phi|O grad phi> - <grad phi|O phi>]
with phi_R the core state in the field of the outer electron; proved below, and checked numerically).

Per core excitation, part 1 (rv5_kernel.py) gives the energy  E = (alpha^5/(pi R)) f w^2 g(x), x = w R alpha,
  g = pi/(2x^3) - 7/(6x^2) + pi/(2x) + (22/15)[ln 2x + gamma - 193/165] + rho(x).
In atomic units that is, order by order (energies in hartree; alpha^5 hartree = alpha^7 m):
  alpha^4 m:  alpha^2 f/(2 w R^4)
  alpha^5 m:  -(7/(6 pi)) alpha^3 f / R^3
  alpha^6 m:  alpha^4 f w/(2 R^2)                    (3/4 class T, 1/4 class CT)
  alpha^7 m:  (22/(15 pi)) alpha^5 f w^2 [ln(2 alpha R w) + gamma - 193/165] / R   (20/22 class T, 2/22 class CT)

Published operators (my transcriptions from the arXiv LaTeX sources; the lines are quoted in REPORT.md):
  H4_oo   = -(1/2) p_1^i (delta^ij/r + r^i r^j/r^3) p_2^j        arXiv:1808.00806v3 eq. label `H4` (orbit-orbit part)
  H5_exch = -(7/(6 pi)) / r^3                                     arXiv:2103.01037v2, after eq. label `so-exch`
  dH6     = Sum_a (1/2) (e A_a)^2, e A_a^i = Sum_b (alpha/(2 r_ab)) (delta^ij + r^i r^j/r^2) p_b^j   arXiv:physics/0411168v1 labels `52`, `57`
  H7_exch three-body term: (88/45) Z delta^3(r_1) (1/r) (-193/165 + ln(2 lambda) + ln alpha + gamma + ln r) + (1<->2)
                                                                  arXiv:2004.12728v2 eq. label `eq:H7exch`
  the same in the final formula: (1/pi){ -(22/45) ln(alpha^-2/2) Z Q3 + (-772/675 + (22/45) ln 2) Z Q3 + (44/45) Z Q52 }
                                                                  arXiv:2103.01037v2, the E_exch^(7) formula
  E_L2 = (4/(3 pi)) Int k dk <dj (E-H-k)^-1 P>, dj two-electron part -(1/2)(delta^ij/r + r^i r^j/r^3)(p_1^j + p_2^j)
                                                                  arXiv:1808.00806v3 eq. labels `eq:deltaj`, `eq:PL2:0`
  E_L3 = (2/(3 pi)) Int k dk P_L3,  P_L3 = (3/(8 pi)) Int dOmega (delta^ij - k^i k^j/k^2) Sum_ab
         <p_a^i (k.r_a) G (k.r_b) p_b^j - p_a^i (k.r_a)^2 G p_b^j>      arXiv:1808.00806v3 eq. label `eq:PL3b`
  finite parts: drop Lambda^n, sqrt(Lambda), ln^2 Lambda and ln Lambda, k in atomic units (eq. labels `eqL2`, `eqL3`;
         arXiv:2103.01037v2: "Lambda = lambda alpha^2 ... dropping lambda-divergent terms")

Run:  python3 reviews/RV5/rv5_double_counting.py     (about 10 s)
"""
import json
import os
import sys

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {}
FAILS = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{(': ' + detail) if detail else ''}")
    if not ok:
        FAILS.append(name)


# --------------------------------------------------------------------------------------------------
# A. The two matrix-element rules of the static outer electron, numerically, on an explicit core.
def osc_1d(n, w):
    a = np.diag(np.sqrt(np.arange(1, n)), 1)
    x = (a + a.T) / np.sqrt(2 * w)
    p = 1j * np.sqrt(w / 2) * (a.T - a)
    h = np.diag(w * (np.arange(n) + 0.5))
    return x, p, h


def part_a():
    print("A. The static-outer-electron rules on an explicit core (3D oscillator, exact diagonalization; estimates)")
    n, w = 7, 0.8
    x1, p1, h1 = osc_1d(n, w)
    I = np.eye(n)

    def k3(a, b, c):
        return np.kron(np.kron(a, b), c)
    X = [k3(x1, I, I), k3(I, x1, I), k3(I, I, x1)]
    P = [k3(p1, I, I), k3(I, p1, I), k3(I, I, p1)]
    H0 = k3(h1, I, I) + k3(I, h1, I) + k3(I, I, h1)

    def ground(R):
        Rn = np.linalg.norm(R)
        H = H0 + sum(X[i] * R[i] for i in range(3)) / Rn**3     # V_C = r_1.R/R^3, the dipole part of 1/|R - r_1|
        e, v = np.linalg.eigh(H)
        g = v[:, 0]
        g = g * np.sign(g[0].real)
        return e[0], g, H

    R0 = np.array([3.0, -2.0, 6.0]) * 4
    Rn = np.linalg.norm(R0)
    Rh = R0 / Rn
    d2 = 1 / (2 * w)
    t = (np.eye(3) - 3 * np.outer(Rh, Rh)) / Rn**3
    h = 1e-3
    kph = 0.37
    e0, g0, Hm = ground(R0)
    pp = np.zeros((3, 3), complex)
    pg = np.zeros((3, 3), complex)
    dim = H0.shape[0]

    def Gp(R, j):
        e, g, H = ground(R)
        return np.linalg.solve((e - kph) * np.eye(dim) - H, P[j] @ g), g
    for j in range(3):          # derivative direction
        dR = np.zeros(3)
        dR[j] = h
        _, gp, _ = ground(R0 + dR)
        _, gm, _ = ground(R0 - dR)
        dg = (gp - gm) / (2 * h)
        for i in range(3):
            # <p_1^i p_2^j> = -(i/2)[<phi|p^i d_j phi> - <d_j phi|p^i phi>]
            pp[i, j] = -0.5j * (g0.conj() @ (P[i] @ dg) - dg.conj() @ (P[i] @ g0))
        for i in range(3):      # <p_2^j G p_1^i> = -(i/2)[<phi|d_j(G p^i phi)> - <d_j phi|G p^i phi>]
            vp, _ = Gp(R0 + dR, i)
            vm, _ = Gp(R0 - dR, i)
            v0, _ = Gp(R0, i)
            pg[j, i] = -0.5j * (g0.conj() @ ((vp - vm) / (2 * h)) - dg.conj() @ v0)
    err1 = np.abs(pp - d2 * t).max() / np.abs(d2 * t).max()
    err2 = np.abs(pg + d2 / (w + kph) * t).max() / np.abs(d2 / (w + kph) * t).max()
    check("<p_1^i p_2^j> = d^2 (delta^ij - 3 R^i R^j/R^2)/R^3", err1 < 2e-3, f"largest relative difference {err1:.1e}")
    check("<p_2^i (E-H-k)^-1 p_1^j> = -(d^2/(w+k)) (delta^ij - 3 R^i R^j/R^2)/R^3", err2 < 2e-3, f"largest relative difference {err2:.1e}")
    OUT["rule_checks"] = [float(err1), float(err2)]
    print("    (the differences are of the size of the second-order terms in V_C at this distance, R = %.1f a.u.)" % Rn)


# --------------------------------------------------------------------------------------------------
def part_b():
    print("B. Published operators in the model limit against the expansion of g (exact, SymPy)")
    f, w, R, al, k, Lam, Z = sp.symbols("f w R alpha k Lambda Z", positive=True)
    th = sp.symbols("theta", positive=True)
    d2 = f / (2 * w)
    x = w * R * al
    g_terms = {4: sp.pi / (2 * x**3), 5: -sp.Rational(7, 6) / x**2, 6: sp.pi / (2 * x)}
    pref = al**5 * f * w**2 / (sp.pi * R)
    E_exp = {n: sp.simplify(pref * t) for n, t in g_terms.items()}

    # tensor algebra with R along z
    Rh = sp.Matrix([0, 0, 1])
    delta = sp.eye(3)
    RR = Rh * Rh.T
    tdip = delta - 3 * RR                  # R^3 d_i (R^j/R^3)

    # alpha^4: Breit orbit-orbit term in the state polarized by the outer electron
    #   <H4_oo> = -(1/(2R)) (delta + RR)^{ij} <p_1^i p_2^j>,  <p_1^i p_2^j> = d^2 tdip^{ij}/R^3   (rule A)
    E4 = -(al**2 / (2 * R)) * sum((delta + RR)[i, j] * tdip[i, j] for i in range(3) for j in range(3)) * d2 / R**3
    check("alpha^4: <H4 orbit-orbit> in the polarized state = alpha^2 f/(2 w R^4)", sp.simplify(E4 - E_exp[4]) == 0, str(sp.simplify(E4)))

    # alpha^5: Araki-Sucher operator; Thomas-Reiche-Kuhn Sum f = 1
    E5 = -sp.Rational(7, 6) / sp.pi * al**3 / R**3 * f
    check("alpha^5: -(7/(6 pi)) <1/r^3> = -(7/(6 pi)) alpha^3 (Sum f)/R^3", sp.simplify(E5 - E_exp[5]) == 0)

    # alpha^6, class T: dH6 for a = outer electron, field of the core's momentum.  <p^j p^k> = delta^jk <p^2>/3, <p^2> = (3/2) Sum f w
    M = (delta + RR) * (delta + RR)
    E6T = sp.Rational(1, 2) * (al**2 / (2 * R))**2 * sum(M[j, j] for j in range(3)) * (sp.Rational(3, 2) * f * w) / 3
    check("alpha^6, class T: <(1/2)(eA)^2> = (3/8) alpha^4 f w / R^2 (3/4 of the alpha^6 term)",
          sp.simplify(E6T - sp.Rational(3, 4) * E_exp[6]) == 0, str(sp.simplify(E6T)))

    # alpha^7, low-energy partner.
    # E_L2 cross term: dj^i -> -(1/(2R))(delta + RR)^{ij} p_1^j, P -> p_1;  <p_1^j G p_1^i> = -delta^{ij} (3/2) f w /(3 (w+k))
    PL2 = -(1 / (2 * R)) * sum((delta + RR)[i, i] for i in range(3)) * (-(sp.Rational(3, 2) * f * w) / (3 * (w + k)))
    EL2 = sp.Rational(4, 3) / sp.pi * sp.integrate(k * PL2, (k, 0, Lam))
    EL2 = sp.simplify(EL2)
    # E_L3 cross term: -(3/(8 pi)) Int dOmega (delta - kk)^{ij} (k.R)^2 <p_2^i G p_1^j>, <p_2^i G p_1^j> = -(d^2/(w+k)) tdip^{ij}/R^3
    mu, ph = sp.symbols("mu phi", real=True)
    kh = sp.Matrix([sp.sqrt(1 - mu**2) * sp.cos(ph), sp.sqrt(1 - mu**2) * sp.sin(ph), mu])
    ang = sum((delta - kh * kh.T)[i, j] * tdip[i, j] for i in range(3) for j in range(3)) * mu**2
    ang_int = sp.integrate(sp.integrate(sp.simplify(ang), (ph, 0, 2 * sp.pi)), (mu, -1, 1))
    check("angular integral Int dOmega (delta-kk)^{ij}(delta-3RR)^{ij} (k.R)^2/(kR)^2 = 16 pi/15", sp.simplify(ang_int - 16 * sp.pi / 15) == 0, str(ang_int))
    PL3 = -sp.Rational(3, 8) / sp.pi * ang_int * k**2 * R**2 * (-(d2 / (w + k)) / R**3)
    EL3 = sp.simplify(sp.Rational(2, 3) / sp.pi * sp.integrate(k * PL3, (k, 0, Lam)))

    def finite_part(E):
        """drop Lambda^n and ln Lambda at large Lambda (the published convention), keep the rest"""
        Linv = sp.symbols("Linv", positive=True)
        e = sp.expand(sp.expand_log(E.subs(Lam, 1 / Linv), force=True))
        e = sp.series(e, Linv, 0, 1).removeO()
        e = sp.expand(sp.expand_log(e, force=True))
        e = e.subs(sp.log(Linv), 0)
        return sp.simplify(sum(tm for tm in sp.Add.make_args(sp.expand(e)) if not tm.has(Linv)))

    EL2f, EL3f = finite_part(EL2), finite_part(EL3)
    print("    E_L2 cross, finite part:", EL2f, "   E_L3 cross, finite part:", EL3f)
    check("E_L2 cross (finite part) = (4/(3 pi R)) f w^2 ln w   [class T: 20/15]",
          sp.simplify(EL2f - sp.Rational(4, 3) / (sp.pi * R) * f * w**2 * sp.log(w)) == 0)
    check("E_L3 cross (finite part) = (2/(15 pi R)) f w^2 ln w  [class CT: 2/15]",
          sp.simplify(EL3f - sp.Rational(2, 15) / (sp.pi * R) * f * w**2 * sp.log(w)) == 0)
    # The published three-body term.  Sum rule (N6 run 4, re-derived in part C): Sum f w^2 = (4 pi Z/3) <delta^3(r_1)>.
    # For a core electron and a distinguishable outer one, Z Q3 = Z <4 pi delta^3(r_1)/r_2> (one label, antisymmetric state)
    # = 2 pi Z <delta^3(r_core)>/R = (3/2) Sum f w^2 / R, and Q52 = Q3 (ln R + gamma).
    lam = sp.symbols("lambda", positive=True)
    ZQ3 = sp.Rational(3, 2) * f * w**2 / R
    H7 = sp.Rational(88, 45) / (2 * sp.pi) * ZQ3 * (-sp.Rational(193, 165) + sp.log(2 * lam) + sp.log(al) + sp.EulerGamma + sp.log(R))
    final = (1 / sp.pi) * (-sp.Rational(22, 45) * sp.log(al**-2 / 2) * ZQ3 + (-sp.Rational(772, 675) + sp.Rational(22, 45) * sp.log(2)) * ZQ3
                           + sp.Rational(44, 45) * ZQ3 * (sp.log(R) + sp.EulerGamma))
    diff = sp.simplify(sp.expand(sp.expand_log(H7.subs(lam, 1) - final, force=True)))
    check("PYP21's final three-body terms = PYP20's operator with ln(2 lambda) -> ln 2 (lambda dropped)", diff == 0, str(diff))
    total7 = sp.expand(sp.expand_log(final + EL2f + EL3f, force=True))
    target7 = sp.expand(sp.expand_log(sp.Rational(22, 15) / (sp.pi * R) * f * w**2 * (sp.log(2 * al * R * w) + sp.EulerGamma - sp.Rational(193, 165)), force=True))
    check("alpha^7: published three-body term + E_L2 cross + E_L3 cross = (22/(15 pi R)) f w^2 [ln(2 alpha R w) + gamma - 193/165]",
          sp.simplify(total7 - target7) == 0)
    # the three other pairings a reader could make
    for name, shift in (("E_L finite part dropping ln(2 Lambda) instead of ln Lambda", -sp.log(2)),
                        ("ln(2 lambda) -> 0 in the exchange formula", -sp.log(2)),
                        ("cutoff in Z^2 hartree in E_L only (per unit Z=1 core)", None)):
        if shift is not None:
            print(f"    if instead: {name}: the alpha^7 term changes by (22/(15 pi R)) f w^2 x ({shift}) -> mismatch")
    OUT["alpha7_identity"] = True
    return


# --------------------------------------------------------------------------------------------------
def part_c():
    print("C. The contact sum rule for a 1s core, and the size of each alpha^7 piece (numbers are estimates)")
    r, Zs = sp.symbols("r Z", positive=True)
    psi = sp.sqrt(Zs**3 / sp.pi) * sp.exp(-Zs * r)
    # Sum f w^2 = (1/3) <lap V> for V = -Z/r: (4 pi Z/3) |psi(0)|^2 = 4 Z^4/3
    S2 = sp.Rational(4, 3) * sp.pi * Zs * psi.subs(r, 0)**2
    check("Sum f w^2 = (4 pi Z/3)|psi(0)|^2 = 4 Z^4/3 for a 1s core", sp.simplify(S2 - sp.Rational(4, 3) * Zs**4) == 0)
    # numbers for helium with PYP21 Table 4 (arXiv:2103.01037v2, table label `oprsQ1`: Q3 and Q52 rows)
    import mpmath as mp
    mp.mp.dps = 30
    alpha = mp.mpf("7.2973525693e-3")          # CODATA 2018 (only its logarithm enters)
    lnk0_H = mp.mpf("2.984128555765498")       # Bethe logarithm of H(1s), ln(k0/Ry); checked in rv5_spectrum.py from the spectrum
    Zv = 2
    rows = {}
    for st, Q3, Q52 in (("2^3S", mp.mpf("4.648724"), mp.mpf("8.125982")), ("2^3P", mp.mpf("4.349766"), mp.mpf("7.514290"))):
        exch = (1 / mp.pi) * (mp.mpf(44) / 45 * Zv) * (Q3 * (-mp.mpf(193) / 165 + mp.log(2) + mp.log(alpha)) + Q52)
        # partner: (44 Z/(45 pi)) Q3 ln(Z^2 k0/2) with k0 = 19.77 Ry, i.e. ln of the He+ 1s Bethe-logarithm energy in hartree
        lnk = lnk0_H - mp.log(2) + 2 * mp.log(Zv)
        partner = (1 / mp.pi) * (mp.mpf(44) / 45 * Zv) * Q3 * lnk
        rows[st] = {"three_body_exchange": mp.nstr(exch, 8), "low_energy_partner_model": mp.nstr(partner, 8), "sum": mp.nstr(exch + partner, 6)}
        print(f"    {st}: three-body exchange term {mp.nstr(exch, 8)}, model low-energy partner {mp.nstr(partner, 8)}, sum {mp.nstr(exch + partner, 6)} alpha^7 m")
    OUT["alpha7_numbers"] = rows
    check("2^3S: the two alpha^7 pieces cancel to 1% (-10.56 + 10.64 = +0.08)", abs(float(rows["2^3S"]["sum"])) < 0.1)


def part_d():
    """Is the cross term in the published number?  Published values only (arXiv:2103.01037v2, table `tab:ma7`, main.tex lines 846-851)."""
    print("D. The published E_L of helium against the hydrogenic one (estimates; a rough test)")
    import mpmath as mp
    mp.mp.dps = 20
    EL = {"2^3S": mp.mpf("-804.306"), "2^3P": mp.mpf("-767.828"), "He+": mp.mpf("-785.107")}
    rad2 = {"2^3S": mp.mpf("-72.471"), "2^3P": mp.mpf("-69.096"), "He+": mp.mpf("-69.885")}      # a pure contact term
    exch = {"2^3S": mp.mpf("-10.639"), "2^3P": mp.mpf("-9.950")}
    Q1 = {"2^3S": mp.mpf("16.592071"), "2^3P": mp.mpf("15.819309")}                              # table `oprsQ1`
    rows = {}
    for st in ("2^3S", "2^3P"):
        ratio = 2 * Q1[st] / 32                       # sum of both electrons' contact densities over He+'s 4 Z^3
        ratio_rad2 = rad2[st] / rad2["He+"]
        excess = EL[st] - ratio * EL["He+"]
        model = mp.mpf(OUT["alpha7_numbers"][st]["low_energy_partner_model"])
        three = mp.mpf(OUT["alpha7_numbers"][st]["three_body_exchange"])
        rows[st] = {"contact_ratio": mp.nstr(ratio, 8), "EL_excess_over_contact_scaled_He+": mp.nstr(excess, 5),
                    "model_cross_term": mp.nstr(model, 6), "Eexch_minus_three_body": mp.nstr(exch[st] - three, 3)}
        print(f"    {st}: contact ratio {mp.nstr(ratio, 7)} (E_rad2 ratio {mp.nstr(ratio_rad2, 7)}); E_L - ratio x E_L(He+) = {mp.nstr(excess, 5)} alpha^7 m; "
              f"the model's cross term {mp.nstr(model, 6)}; difference {mp.nstr(excess - model, 3)}")
        print(f"          published E_exch {exch[st]} against its three-body term alone {mp.nstr(three, 6)}: the other operators add {mp.nstr(exch[st] - three, 3)}")
        check(f"{st}: the contact ratio from Q1 equals the ratio of the pure contact term E_rad2", abs(ratio - ratio_rad2) < 2e-5)
        check(f"{st}: published E_L exceeds the contact-scaled He+ value by the model's cross term to 20%", abs(excess / model - 1) < 0.2)
    print("    (scaling E_L by the contact density is not exact: the outer electron's own relativistic Bethe logarithm and the")
    print("     core's change are not computed here.  The differences, -0.8 and -1.5, are 0.1-0.2% of E_L.)")
    OUT["published_EL_test"] = rows


def main():
    part_a()
    part_b()
    part_c()
    part_d()
    OUT["fails"] = FAILS
    json.dump(OUT, open(os.path.join(HERE, "rv5_double_counting.json"), "w"), indent=1)
    print(f"failed checks: {len(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
