"""Task R3 (W2): the published formulas for the lower-order corrections of a helium triplet
state, as exact SymPy expressions (Pass 1 conventions: the reference's own operator forms).

Units: E^(n) = m alpha^n * (script E)^(n); the functions return the dimensionless (script E)^(n).
D = <delta^3(r1) + delta^3(r2)> and R3 = <1/r12^3> are expectation values in atomic units.

Sources (arXiv LaTeX; SHA-256 of each e-print in NOTES.md):
- P06  = K. Pachucki, Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122v3 (h6hel.tex):
         E^(5): eq. (4) (label `04`) with the two unnumbered definitions after it;
         E_R1, E_R2: the unnumbered equations after eq. (11) (label `11`);
         Table II (label `TBL2`) lists contributions to the *ionization* energy: every entry is
         the helium value minus the He+(1s) value.
- PPY17 = Pachucki, Patkos, Yerokhin, Phys. Rev. A 95, 062510 (2017), arXiv:1704.06902v4
         (helsum.tex lines 279-286): the same H^(5).
For a triplet state <delta^3(r12)> = 0, so the terms proportional to it are left out, and the
Araki-Sucher term P(1/r^3) is the plain expectation value R3 (its counterterm is proportional to
delta^3(r12)).
"""

import sympy as sp

Z, alpha, lnk0, D, R3 = sp.symbols("Z alpha lnk0 D R3", positive=True)


def e5_triplet():
    """(script E)^(5) of a triplet state: P06 eq. (4) without the delta^3(r12) term."""
    return sp.Rational(4, 3) * Z * (sp.Rational(19, 30) + sp.log(alpha**-2) - lnk0) * D - sp.Rational(7, 6) / sp.pi * R3


def e5_hydrogenic_1s(lnk0_1s_z1):
    """(script E)^(5) of the hydrogen-like 1s state (one electron): D = Z^3/pi, no 1/r12 term,
    and ln k0 = ln k0(1s, Z = 1) + ln Z^2 (k0 scales as Z^2 Ry)."""
    return e5_triplet().subs({R3: 0, D: Z**3 / sp.pi, lnk0: lnk0_1s_z1 + sp.log(Z**2)})


def er1_triplet():
    """One-loop radiative m alpha^6 term E_R1 of a triplet state (P06, after eq. (11))."""
    return Z**2 * (sp.Rational(427, 96) - 2 * sp.log(2)) * sp.pi * D


def er2_triplet():
    """Two-loop radiative m alpha^6 term E_R2 of a triplet state (P06, after eq. (11))."""
    return Z * (-9 * sp.zeta(3) / (4 * sp.pi**2) - sp.Rational(2179, 648) / sp.pi**2
                + 3 * sp.log(2) / 2 - sp.Rational(10, 27)) * sp.pi * D


def dirac_1s_coefficient(order):
    """Coefficient of alpha^order in the Dirac 1s energy sqrt(1 - (Z alpha)^2) - 1 (units of m)."""
    a = sp.symbols("a")
    series = sp.series(sp.sqrt(1 - (Z * a) ** 2) - 1, a, 0, order + 1).removeO()
    return sp.Poly(series, a).coeff_monomial(a**order)


# Constants used for the conversion to MHz: those of PYP21 (arXiv:2103.01037v2), Table 6 caption,
# as listed in helium/targets/SOURCES.md section (b). E[Hz] = (script E)^(n) alpha^(n-2) 2 R_inf c.
RYDBERG_HZ = sp.Integer(32898419602508) * 100           # R_inf c = 3.289 841 960 250 8e15 Hz
ALPHA_INV = sp.Rational(137035999206, 10**9)            # 1/alpha = 137.035 999 206


def mhz_per_unit(order):
    """MHz per unit of (script E)^(order)."""
    return 2 * RYDBERG_HZ * (1 / ALPHA_INV) ** (order - 2) / 10**6
