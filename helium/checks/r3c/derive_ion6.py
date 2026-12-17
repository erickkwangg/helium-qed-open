"""R3c (blind checker), run 23: the He+(1s) part of PYP16's E_i + ... + E_vi, from its hydrogen limit (NOTES.md 8aq). SymPy.

PYP16 = arXiv:1610.04060v1, appendix "Hydrogen limit", subsection "Recoil correction for hydrogenic limit": eq. label `D31`,
    delta_M E^(6)(nS) = Z^6 (1/(2 n^6) - 1/n^5 + 3/(8 n^4) + 1/(8 n^3))      (units m alpha^6 per unit m/M),
the hydrogen analogue of E_i + ... + E_vi (the reduced-mass rescaling plus the extra recoil operators; the QED parts are E_vii),
and eq. label `D32`, the Dirac-equation result it is said to agree with, E_D^M = (1 - E_D^2)/2 (coefficient of m/M, units m).
Checked here: (a) the (Z alpha)^6 coefficient of (1 - E_D^2)/2, with E_D the Dirac energy of nS_1/2, equals D31 for every n;
(b) D31 vanishes at n = 1; (c) (1 - E_D^2)/2 is, independently, the m/M-linear part of the Barker-Glover form
m_r (f - 1) - m_r^2 (f - 1)^2 / (2 (m + M)) (my reading of the standard hydrogen recoil formula; f = E_D/m), so D32 is that
formula's first order. Controls (a changed coefficient in D31, or j = 3/2 in place of 1/2) fail.
"""
import sympy as sp

x, n, mM = sp.symbols("x n mM", positive=True)   # x = Z alpha; mM = m/M


def dirac_f(nv, j=sp.Rational(1, 2)):
    """Dirac energy over m for principal quantum number nv and total angular momentum j (Coulomb, point nucleus)."""
    nv = sp.Integer(nv)
    k = j + sp.Rational(1, 2)
    delta = k - sp.sqrt(k ** 2 - x ** 2)
    return 1 / sp.sqrt(1 + x ** 2 / (nv - delta) ** 2)


def d31(nv, c=(sp.Rational(1, 2), -1, sp.Rational(3, 8), sp.Rational(1, 8))):
    nv = sp.Integer(nv)
    return c[0] / nv ** 6 + c[1] / nv ** 5 + c[2] / nv ** 4 + c[3] / nv ** 3


def x6_coeff_d32(nv, j=sp.Rational(1, 2)):
    f = dirac_f(nv, j)
    return sp.series((1 - f ** 2) / 2, x, 0, 8).removeO().coeff(x, 6)


def barker_glover_first_order(nv):
    """m/M-linear part of m_r (f - 1) - m_r^2 (f - 1)^2 / (2 (m + M)), units m, with m_r = m/(1 + m/M)."""
    f = sp.Symbol("f")
    mr = 1 / (1 + mM)
    e = mr * (f - 1) - mr ** 2 * (f - 1) ** 2 / (2 * (1 + 1 / mM))
    lin = sp.series(e, mM, 0, 2).removeO().coeff(mM, 1)
    return sp.simplify(lin - (1 - f ** 2) / 2)


def checks(nmax=6):
    out = {"a": all(sp.simplify(x6_coeff_d32(nv) - d31(nv)) == 0 for nv in range(1, nmax + 1)),
           "b": d31(1) == 0,
           "c": barker_glover_first_order(1) == 0,
           "control_coeff": any(sp.simplify(x6_coeff_d32(nv) - d31(nv, (sp.Rational(1, 2), -1, sp.Rational(3, 8),
                                                                          sp.Rational(1, 4)))) != 0
                                for nv in range(1, nmax + 1)),
           "control_j": any(sp.simplify(x6_coeff_d32(nv, sp.Rational(3, 2)) - d31(nv)) != 0 for nv in range(2, nmax + 1))}
    return out


if __name__ == "__main__":
    print(checks())
