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


# ------------------------------------------------------------------------------------------------
# Recoil: the coefficient of m/M in the m alpha^5 correction, and the nonrelativistic m/M series
# (run 12)

# M/m of the helium-4 nucleus as PYP21 (arXiv:2103.01037v2) uses it: Table 6 caption,
# M/m = 7294.299 541 42(24), as listed in helium/targets/SOURCES.md section (b).
MASS_RATIO = sp.Rational(729429954142, 10**8)

dD, dR3, RN3, dlnk0 = sp.symbols("dD dR3 RN3 dlnk0", real=True)


def e5_recoil_triplet():
    """(script E)^(5,1) of a triplet state: the coefficient of m/M in (script E)^(5).

    PPY17 (arXiv:1704.06902v4, helsum.tex lines 277 to 308) prints H^(5) and its 'recoil addition'
        delta_M H^(5) = sum_a { (62/3 + ln alpha^-2 - 8 ln k0 - (4/Z) delta_M ln k0) (Z^2/3) delta^3(r_a)
                                - (7 Z^2/(6 pi)) P(1/r_a^3) },
    where delta_M ln k0 is the change of ln k0 'induced by the nonrelativistic kinetic energy'
    delta_M H = P^2/2, P = -(p1 + p2) (their eq. (10)). The paper does not print E^(5,1) itself. By
    the pattern of its printed E^(4,1) = 2 <H^(4) 1/(E - H)' delta_M H> + <delta_M H^(4)> I read
        E^(5,1) = 2 <H^(5) 1/(E - H)' delta_M H> + <delta_M H^(5)>,
    with ln k0 inside H^(5) held fixed (its change is the delta_M ln k0 term). This reading is
    checked on hydrogen below (recoil_check_hydrogen_1s).

    Symbols: D = <delta^3(r1) + delta^3(r2)>; dD and dR3: the first-order changes of D and of
    <1/r12^3> under H -> H + x delta_M H (d/dx at x = 0, which is 2 <O 1/(E - H)' delta_M H>);
    RN3 = <P(1/r1^3) + P(1/r2^3)> (the Araki-Sucher form at each nucleus, PPY17 lines 298 to 306);
    dlnk0 = delta_M ln k0. Triplet state: every delta^3(r12) term and its change vanish.
    """
    second_order = e5_triplet().subs({D: dD, R3: dR3}, simultaneous=True)
    first_order = (Z**2 / 3 * (sp.Rational(62, 3) + sp.log(alpha**-2) - 8 * lnk0 - 4 / Z * dlnk0) * D
                   - sp.Rational(7, 6) * Z**2 / sp.pi * RN3)
    return second_order + first_order


def hydrogenic_1s_recoil_inputs():
    """D, dD, RN3 and dlnk0 of the hydrogen-like 1s state, derived here (SymPy).

    With H(x) = (1 + x) p^2/2 - Z/r the 1s function is that of charge Z with every length divided
    by mu = 1/(1 + x): psi^2 = (mu Z)^3/pi exp(-2 mu Z r). So D(x) = (mu Z)^3/pi. Every energy is
    multiplied by mu, and k0 is an energy, so ln k0(x) = ln k0(0) + ln mu.
    <P(1/r^3)> = lim [int_eps rho(r)/r dr + rho(0)(gamma + ln eps)] with rho = 4 pi psi^2; by
    parts this is rho(0) gamma - int_0^inf rho'(r) ln r dr (the test compares both forms)."""
    r, x = sp.symbols("r x", positive=True)
    mu = 1 / (1 + x)
    density = (mu * Z) ** 3 / sp.pi * sp.exp(-2 * mu * Z * r)
    d_of_x = density.subs(r, 0)
    rho = (4 * sp.pi * density).subs(x, 0)
    rn3 = rho.subs(r, 0) * sp.EulerGamma - sp.integrate(sp.diff(rho, r) * sp.log(r), (r, 0, sp.oo))
    return {D: d_of_x.subs(x, 0), dD: sp.diff(d_of_x, x).subs(x, 0), dR3: sp.Integer(0),
            RN3: sp.simplify(rn3), dlnk0: sp.diff(sp.log(mu), x).subs(x, 0)}


def e5_recoil_hydrogenic_1s(lnk0_1s_z1):
    """(script E)^(5,1) of the hydrogen-like 1s state from the same formula (one electron)."""
    values = hydrogenic_1s_recoil_inputs()
    values[lnk0] = lnk0_1s_z1 + sp.log(Z**2)
    return e5_recoil_triplet().subs(values, simultaneous=True)


def recoil_check_hydrogen_1s(lnk0_1s_z1):
    """PPY17's formula on hydrogen-like 1s, minus what the hydrogen literature gives for the same
    coefficient of m/M; must simplify to zero.

    Literature (Eides, Grotch and Shelyuto, arXiv:hep-ph/0002158, REVIEW.TEX): the leading shift of
    an S level is (4/3) [ln(m (Z alpha)^-2 / m_r) - ln k0(n) + 19/30] alpha (Z alpha)^4/(pi n^3)
    (m_r/m)^3 m (eq. label `diracslope`, lines 1372 to 1378, gives the logarithm and the factor
    (m_r/m)^3; the constant is the H^(5) of this file), and the recoil correction of order
    (Z alpha)^5 (m/M) m is eq. label `totrecza5lamb` (lines 4959 to 4968; for n = 1, l = 0:
    psi(2) - psi(1) = 1). Its term with M^2 ln(m/m_r) is of second order in m/M and is left out.
    Units here: m alpha^5, so alpha (Z alpha)^4 -> Z^4 and (Z alpha)^5 -> Z^5."""
    x = sp.symbols("x", positive=True)                        # m/M;  m_r/m = 1/(1 + x)
    leading = (sp.Rational(4, 3) * (sp.log((1 + x) * alpha**-2 / Z**2) - lnk0_1s_z1 + sp.Rational(19, 30))
               * Z**4 / sp.pi / (1 + x) ** 3)
    reduced_mass = sp.diff(leading, x).subs(x, 0)
    salpeter = (sp.Rational(2, 3) * sp.log(1 / (Z * alpha)) + sp.Rational(14, 3) * (sp.log(2) + 1 + sp.Rational(1, 2))
                - sp.Rational(1, 9) - sp.Rational(8, 3) * lnk0_1s_z1) * Z**5 / sp.pi
    return sp.simplify(sp.expand_log(e5_recoil_hydrogenic_1s(lnk0_1s_z1) - reduced_mass - salpeter, force=True))


def nonrelativistic_recoil_hydrogenic(order):
    """Coefficient of (m/M)^order in the nonrelativistic 1s energy -Z^2/(2 (1 + x)), x = m/M."""
    x = sp.symbols("x")
    series = sp.series(-Z**2 / (2 * (1 + x)), x, 0, order + 1).removeO()
    return sp.Poly(series, x).coeff_monomial(x**order)


# Recoil at m alpha^6: the contact terms E_vii of PYP16 (run 13)

def e6_recoil_contact_coefficients(hydrogen_pi=False):
    """Coefficients (h8, h9, h10, h11) of [delta^3(r1) + delta^3(r2)] in H_8^M, H_9^M (per unit of
    m/M) and in H_10^M, H_11^M, AS PRINTED in PYP16 = Patkos, Yerokhin, Pachucki, Phys. Rev. A 94,
    052508 (2016), arXiv:1610.04060v1, herecoil.tex, eqs. (55) to (58) (lines 648 to 655; my
    transcription, not checked blind):
        H_8^M  = Z^3 (m/M) (4 ln 2 - 7/2) [..]                                  pure recoil
        H_9^M  = Z^2 (m/M) (35/36 - 448/(27 pi^2) - 2 ln 2 + 6 zeta(3)/pi^2) [..]  radiative recoil
        H_10^M = pi Z^2 (139/32 - 2 ln 2 + 5/48) [..]                            one loop
        H_11^M = (Z/pi) (-4358/1296 - (10/27) pi^2 + (3/2) pi^2 ln 2 - (9/4) zeta(3)) [..]  two loops
    h10 and h11 are the coefficients of P06's E_R1 and E_R2 (er1_triplet, er2_triplet; a test).

    hydrogen_pi=True multiplies h8 and h9 by pi. That is NOT what the paper prints. It is what the
    hydrogen results give that the paper says these terms are taken from: an energy c (Z alpha)^6/n^3
    of an nS state corresponds to the operator c pi Z^3 delta^3(r), because <delta^3(r)> = Z^3/(pi n^3)
    (e6_recoil_contact_hydrogen_check). Which form is right is an open question of this project
    (NOTES.md 19); the published Table 3 is reproduced by the printed form."""
    h8 = Z**3 * (4 * sp.log(2) - sp.Rational(7, 2))
    h9 = Z**2 * (sp.Rational(35, 36) - sp.Rational(448, 27) / sp.pi**2 - 2 * sp.log(2) + 6 * sp.zeta(3) / sp.pi**2)
    h10 = sp.pi * Z**2 * (sp.Rational(139, 32) - 2 * sp.log(2) + sp.Rational(5, 48))
    h11 = Z / sp.pi * (-sp.Rational(4358, 1296) - sp.Rational(10, 27) * sp.pi**2
                       + sp.Rational(3, 2) * sp.pi**2 * sp.log(2) - sp.Rational(9, 4) * sp.zeta(3))
    if hydrogen_pi:
        h8, h9 = sp.pi * h8, sp.pi * h9
    return h8, h9, h10, h11


def e6_recoil_contact(hydrogen_pi=False):
    """E_vii = <delta_M H_8 + delta_M H_9> + delta_M <H_10 + H_11> (PYP16 eq. label `Evii`, line 925),
    in units of m alpha^6 (m/M): (h8 + h9) D + (h10 + h11) dD, with dD the first-order change of
    D = <delta^3(r1) + delta^3(r2)> under H + x P^2/2 (the dD of e5_recoil_triplet)."""
    h8, h9, h10, h11 = e6_recoil_contact_coefficients(hydrogen_pi)
    return (h8 + h9) * D + (h10 + h11) * dD


def e6_recoil_contact_hydrogenic_1s(hydrogen_pi=False):
    """The same for the hydrogen-like 1s state: D = Z^3/pi, dD = -3 D (scaling)."""
    return e6_recoil_contact(hydrogen_pi).subs({D: Z**3 / sp.pi, dD: -3 * Z**3 / sp.pi}, simultaneous=True)


def e6_recoil_contact_hydrogen_check():
    """The printed H_8 and the vacuum-polarization part of the printed H_9 on hydrogen-like 1s,
    each divided by the hydrogen result for the same term (units m alpha^6 (m/M), so
    (Z alpha)^6 -> Z^6 and alpha (Z alpha)^5 -> Z^5). Returns the two ratios; 1 would mean that the
    printed operator reproduces the hydrogen result.

    Hydrogen results (Eides, Grotch and Shelyuto, arXiv:hep-ph/0002158, REVIEW.TEX; e-print SHA-256
    e6d45fd1...9a0b2a91): pure recoil, eq. label `tot` (lines 5264 to 5267):
        (4 ln 2 - 7/2) (Z alpha)^6/n^3 (m/M) m;
    radiative recoil, vacuum-polarization part, eq. label `polradrec` (lines 5657 to 5660):
        (2 pi^2/9 - 70/27) alpha (Z alpha)^5/(pi^2 n^3) (m/M) m.
    The printed H_9 holds that part as 2/9 - 70/(27 pi^2): 35/36 = 3/4 + 2/9 and 448/27 = 14 + 70/27;
    the rest, 3/4 - 14/pi^2 - 2 ln 2 + 6 zeta(3)/pi^2 = -1.3240, is the electron-line part (the
    review prints an older numerical value for it, -1.374, line 5878)."""
    h8, _, _, _ = e6_recoil_contact_coefficients()
    pure_recoil = (4 * sp.log(2) - sp.Rational(7, 2)) * Z**6
    h9_vp = Z**2 * (sp.Rational(2, 9) - sp.Rational(70, 27) / sp.pi**2)
    vp = (2 * sp.pi**2 / 9 - sp.Rational(70, 27)) * Z**5 / sp.pi**2
    density = Z**3 / sp.pi
    return sp.simplify(h8 * density / pure_recoil), sp.simplify(h9_vp * density / vp)


def e6_recoil_contact_codata_check():
    """Run 14: the printed H_8 and the WHOLE printed H_9 on hydrogen-like 1s, each divided by the
    hydrogen result as a second source prints it. Returns the two ratios; 1 would mean that the
    printed operator reproduces the hydrogen result.

    Source: Mohr, Taylor and Newell, CODATA 2010, Rev. Mod. Phys. 84, 1527 (2012),
    arXiv:1203.5425v1, paper.tex (e-print SHA-256 0196d65d...101a2c; my transcription, not checked
    blind). To lowest order in the mass ratio:
      pure recoil, eq. labels `err60etc` and `errd60s` (lines 973 to 986):
          E_R = (m_e/m_N) (Z alpha)^6/n^3 m_e c^2 [D_60 + ...],  D_60 = 4 ln 2 - 7/2 for nS;
      radiative recoil, eq. label `radrec` (lines 1765 to 1775):
          E_RR = (m_r^3/(m_e^2 m_N)) alpha (Z alpha)^5/(pi^2 n^3) m_e c^2
                 [6 zeta(3) - 2 pi^2 ln 2 + 35 pi^2/36 - 448/27 + ...]   (l = 0).
    Divided by pi^2 the bracket of E_RR is, term by term, the bracket that PYP16 prints in H_9. So
    the check of e6_recoil_contact_hydrogen_check, which reached only the vacuum-polarization part
    of H_9, now covers all of it."""
    h8, h9, _, _ = e6_recoil_contact_coefficients()
    density = Z**3 / sp.pi
    pure_recoil = (4 * sp.log(2) - sp.Rational(7, 2)) * Z**6
    radiative_recoil = (6 * sp.zeta(3) - 2 * sp.pi**2 * sp.log(2) + sp.Rational(35, 36) * sp.pi**2
                        - sp.Rational(448, 27)) * Z**5 / sp.pi**2
    return sp.simplify(h8 * density / pure_recoil), sp.simplify(h9 * density / radiative_recoil)


def e6_recoil_ev_coefficients(E, E4, charge=Z):
    """Run 14: the 27 coefficients c_i of E_v = sum_i c_i delta_M <Q_i>, the fifth of the seven
    parts of the alpha^6 m^2/M correction (PYP16 = arXiv:1610.04060v1, herecoil.tex, eq. label
    `Ev`, lines 893 to 906; my transcription, not checked blind). delta_M <Q_i> is the first-order
    change of <Q_i> under H + x P^2/2, Q_1 to Q_30 are the operators of the paper's first table
    (label `oprsQ`; Q_2, Q_5 and Q_10 do not occur), E is the nonrelativistic energy and E4 the
    expectation value of the Breit Hamiltonian, both in atomic units.

    Checked in recoil_e6_v_formula_check.py: with the paper's own printed delta_M <Q_i>, E and E4
    these coefficients return the printed E_v of 2^3S and 2^3P. No number of this project enters
    that check."""
    R = sp.Rational
    zc = sp.sympify(charge)
    return {1: -E * zc / 8, 3: zc * (1 - 2 * zc) / 8, 4: R(3, 16) * zc, 6: -R(1, 24),
            7: (E**2 + 2 * E4) / 4, 8: -R(9, 8) * E, 9: R(7, 8), 11: E * zc**2 / 2, 12: E * zc**2,
            13: -E * zc, 14: -zc**2, 15: zc**3, 16: -zc**2 / 2, 17: -R(7, 4) * zc, 18: -R(9, 16) * zc,
            19: zc / 2, 20: -zc**2 / 8, 21: zc**2 / 4, 22: zc**2 / 4, 23: R(13, 8), 24: zc / 2,
            25: -R(1, 96), 26: -zc / 4, 27: -E / 8, 28: -zc / 2, 29: R(1, 4), 30: R(1, 8)}


def e6_recoil_evi(Q, E, E4, dE, dE4, charge=Z):
    """Run 15: E_vi, the sixth of the seven parts of the alpha^6 m^2/M correction (PYP16 =
    arXiv:1610.04060v1, herecoil.tex, eq. label `Evi`, lines 908 to 922; my transcription, not
    checked blind): expectation values in the unperturbed state of 35 operators, Q_1 ... Q_28 of
    the paper's first table (label `oprsQ`) and Q_31 ... Q_50 without Q_33 of its second (label
    `oprsQ2`), with coefficients that hold Z, the energy E, the Breit energy E4 = E^(4), and their
    first-order recoil changes dE = delta_M E = <P^2/2> (eq. label `91`) and dE4 = delta_M E^(4).
    Q: mapping index -> value. Each line below is one group of terms of the equation, in its order.

    Checked in recoil_e6_vi_formula_check.py: with the paper's own printed <Q_i>, E, E4, dE and
    dE4 it returns the printed E_vi of 2^3S and 2^3P. No number of this project enters that check."""
    R = sp.Rational
    zc = sp.sympify(charge)
    terms = [
        -R(3, 2) * E**3 - 3 * E * E4 - 2 * E**2 * dE,
        -(3 * E + dE + 4 * zc**2) / 8 * zc * Q[1] - zc * (8 * zc - 3) / 8 * Q[3],
        (3 * E**2 + 2 * E * dE + 6 * E4 + 2 * dE4) / 4 * Q[7] - R(9, 8) * dE * Q[8],
        (2 * E + dE) / 2 * zc**2 * Q[11],
        (3 * E + dE) * (zc**2 * Q[12] - zc * Q[13]),
        -3 * zc**2 * Q[14] + R(5, 2) * zc**3 * Q[15] - zc**2 * Q[16] + R(3, 2) * zc * Q[17],
        zc**2 * Q[21] + R(3, 2) * zc**2 * Q[22] + R(3, 2) * zc * Q[24],
        -dE / 8 * Q[27] - R(3, 4) * zc * Q[28] + R(3, 8) * zc * Q[31] + R(19, 24) * zc**2 * Q[32],
        -R(3, 2) * E * zc * Q[34] + E / 2 * Q[35],
        -R(3, 4) * zc**2 * Q[36] - zc**2 * Q[37] + R(3, 2) * zc * Q[38] + R(5, 16) * Q[39] + R(3, 16) * Q[40],
        -Q[41] / 4 + zc**2 / 2 * Q[42] + zc**2 / 2 * Q[43] - zc / 2 * Q[44],
        zc / 2 * Q[45] + zc**2 / 4 * Q[46] + zc**3 / 2 * Q[47] + zc**2 / 4 * Q[48],
        -zc**2 / 4 * Q[49] + zc**2 / 4 * Q[50],
    ]
    return sum(terms, sp.Integer(0))


EVI_OPERATORS = (1, 3, 7, 8, 11, 12, 13, 14, 15, 16, 17, 21, 22, 24, 27, 28, 31, 32) + tuple(range(34, 51))
