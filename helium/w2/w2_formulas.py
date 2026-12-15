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


# ------------------------------------------------------------------------------------------------
# E_Q: the first-order operators of the m alpha^6 correction (run 2)

EQ_OPERATORS = ("Q1", "Q2", "Q3", "Q4", "Q5", "Q6", "Q6T", "Q7", "Q8", "Q9") + tuple(f"Q{i}" for i in range(11, 31))


def eq_first_order(Q, E, E4, sigma=1, charge=Z):
    """E_Q of P06 Table II: the expectation value of the first-order operators of P06 eq. (8)
    (label `08`, h6hel.tex lines 148 to 198; everything inside the angle brackets), written as a
    linear combination of the operators of P06 Table I (label `TBL1`; the names Q1 ... Q30 are the
    comments of that table in the LaTeX source, and PYP21 Table 4 uses the same numbers):

      Q1 4 pi delta(r1)      Q2 4 pi delta(r)       Q3 4 pi delta(r1)/r2    Q4 4 pi delta(r1) p2^2
      Q5 4 pi delta(r)/r1    Q6 4 pi delta(r) P^2   Q6T 4 pi p delta(r) p   Q7 1/r   Q8 1/r^2   Q9 1/r^3
      Q11 1/r1^2   Q12 1/(r1 r2)   Q13 1/(r1 r)   Q14 1/(r1 r2 r)   Q15 1/(r1^2 r2)   Q16 1/(r1^2 r)
      Q17 1/(r1 r^2)   Q18 r1.r/(r1^3 r^3)   Q19 r1.r/(r1^3 r^2)
      Q20 r1^i r2^j (r^i r^j - 3 delta^ij r^2)/(r1^3 r2^3 r)   Q21 p2^2/r1^2   Q22 p1 (1/r1^2) p1
      Q23 p1 (1/r^2) p1   Q24 p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j
      Q25 P^i (3 r^i r^j - delta^ij r^2)/r^5 P^j   Q26 p2^k r1^i/r1^3 (...) p2^j   Q27 p1^2 p2^2
      Q28 p1^2 (1/r1) p2^2   Q29 (p1 x p2)(1/r)(p1 x p2)   Q30 p1^k p2^l (...) p1^i p2^j

    Q: mapping name -> value; E: the nonrelativistic energy; E4 = <H^(4)>; sigma = <sigma1.sigma2>
    (1 for a triplet, -3 for a singlet). Each line below is one term of the equation, in its order.
    Terms printed with '+ (1 <-> 2)', and the two halves of (Z/r1 + Z/r2), give twice the
    one-electron operator for a state of definite exchange symmetry (the second half is the
    exchanged or Hermitian-conjugate operator, with the same real expectation value).
    The equation's last line (E_sec, E_R1, E_R2, the logarithm) is not part of E_Q.
    """
    s = sp.Integer(sigma)
    R = sp.Rational
    zc = sp.sympify(charge)
    c_delta = R(13, 12) + 8 / sp.pi**2 - R(3, 2) * sp.log(2) - 39 * sp.zeta(3) / (4 * sp.pi**2)
    terms = [
        -E**3 / 2,                                                              # -E^3/2
        zc / 8 * (-E * Q["Q1"] + R(3, 2) * Q["Q4"] + (1 - 2 * zc) * Q["Q3"]),   # [(-E + 3/2 p2^2 + (1-2Z)/r2) Z pi/4 delta(r1) + (1<->2)]
        Q["Q6"] / 24,                                                           # P^2/6 pi delta(r)
        -(3 + s) / 96 * Q["Q6T"],                                               # -(3+s)/24 pi p delta(r) p
        -zc / 4 * Q["Q5"],                                                      # -(Z/r1 + Z/r2) pi/2 delta(r)
        c_delta / 4 * Q["Q2"],                                                  # (13/12 + 8/pi^2 - 3/2 ln 2 - 39 zeta(3)/(4 pi^2)) pi delta(r)
        (E**2 + 2 * E4) / 4 * Q["Q7"],                                          # (E^2 + 2 E4)/(4 r)
        -E * (31 + 5 * s) / 32 * Q["Q8"],                                       # -E/r^2 (31+5s)/32
        -E * zc * Q["Q13"],                                                     # -E/(2r) (Z/r1 + Z/r2)
        E * zc**2 / 2 * (Q["Q11"] + Q["Q12"]),                                  # E/4 (Z/r1 + Z/r2)^2
        -(23 + 5 * s) / 32 * (2 * zc * Q["Q17"] - Q["Q9"]),                     # -1/r^2 (Z/r1 + Z/r2 - 1/r)(23+5s)/32
        -zc**2 / 2 * (Q["Q16"] + Q["Q14"]),                                     # -1/(4r) (Z/r1 + Z/r2)^2
        zc**2 / 2 * (E * Q["Q12"] + 2 * zc * Q["Q15"] - Q["Q14"]),              # Z^2/(2 r1 r2) (E + Z/r1 + Z/r2 - 1/r)
        -zc * (13 + 5 * s) / 32 * Q["Q18"],                                     # -Z (r1/r1^3 - r2/r2^3).r/r^3 (13+5s)/64
        zc / 2 * Q["Q19"],                                                      # Z/4 (r1/r1^3 - r2/r2^3).r/r^2
        -zc**2 / 8 * Q["Q20"],                                                  # -Z^2/8 r1^i/r1^3 (r^i r^j - 3 delta^ij r^2)/r r2^j/r2^3
        zc**2 / 4 * (Q["Q21"] + Q["Q22"]) + (47 + 5 * s) / 32 * Q["Q23"],       # [Z^2/8 p2^2/r1^2 + Z^2/8 p1 (1/r1^2) p1 + p1 (1/r^2) p1 (47+5s)/64 + (1<->2)]
        zc / 2 * Q["Q24"],                                                      # 1/4 p1^i (Z/r1 + Z/r2)(r^i r^j + delta^ij r^2)/r^3 p2^j
        (-3 + s) / 192 * Q["Q25"],                                              # P^i (3 r^i r^j - delta^ij r^2)/r^5 P^j (-3+s)/192
        -zc / 4 * Q["Q26"],                                                     # -[Z/8 p2^k r1^i/r1^3 (...) p2^j + (1<->2)]
        -E / 8 * Q["Q27"],                                                      # -E/8 p1^2 p2^2
        -zc / 2 * Q["Q28"],                                                     # -1/4 p1^2 (Z/r1 + Z/r2) p2^2
        Q["Q29"] / 4,                                                           # 1/4 (p1 x p2)(1/r)(p1 x p2)
        Q["Q30"] / 8,                                                           # 1/8 p1^k p2^l (...) p1^i p2^j
    ]
    return sum(terms, sp.Integer(0))


def e4_triplet_s(Q, E, orbit_orbit, charge=Z):
    """E4 = <H^(4)> of a triplet S state from expectation values: the Breit-Pauli Hamiltonian of P06
    eq. (3) (label `03`) without its delta(r) and spin-dependent terms, which vanish for a triplet
    S state:  -(p1^4 + p2^4)/8 + (Z pi/2)[delta(r1) + delta(r2)] - 1/2 p1^i (delta^ij/r + r^i r^j/r^3) p2^j.
    On an eigenfunction (p1^2 + p2^2) psi = 2 (E - V) psi, so <p1^4 + p2^4> = 4 <(E - V)^2> - 2 Q27,
    and with the virial theorem <V> = 2 E:  <(E - V)^2> = <V^2> - 3 E^2,
    <V^2> = 2 Z^2 (Q11 + Q12) - 4 Z Q13 + Q8.   orbit_orbit = <p1^i (delta^ij/r + r^i r^j/r^3) p2^j>."""
    zc = sp.sympify(charge)
    v2 = 2 * zc**2 * (Q["Q11"] + Q["Q12"]) - 4 * zc * Q["Q13"] + Q["Q8"]
    p4 = 4 * (v2 - 3 * E**2) - 2 * Q["Q27"]
    return -p4 / 8 + zc / 4 * Q["Q1"] - orbit_orbit / 2
