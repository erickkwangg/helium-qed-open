"""Formulas behind PYP21 Table 5, transcribed by hand into SymPy for check C0.

Task C0 (helium/TASKS.md): re-assemble every entry of PYP21 Table 5 from the printed formulas.
Each formula below is a transcription of a printed equation, with the file and line numbers of
the arXiv LaTeX source it was read from. Nothing here is derived: the expressions are copied,
term by term, in the order they are printed. `check_formula_transcription.py` re-reads the same
LaTeX lines mechanically and checks that they give exactly these expressions.

Sources (LaTeX downloaded from https://arxiv.org/e-print/<id> on 2026-12-13):
  PYP21  = Patkos, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2,
           file hea7lamb_v2.tex (gzip SHA-256 baae273ad400cb3a..., the file A2 read).
  PYP21r = Patkos, Yerokhin & Pachucki, Phys. Rev. A 103, 012803 (2021), arXiv:2012.00503v2,
           file hela7rad_corrected2.tex (gzip SHA-256 8d76171048e39e2f...).

Symbols (all in atomic units unless stated; energies of the alpha^7 m terms in units alpha^7 m):
  Z        nuclear charge (Z = 2 for helium)
  E0       nonrelativistic energy E_0 of the state
  E4       E^(4) = <H^(4)>, the Breit correction (PYP21 line 328)
  L        ln(alpha^-2 / 2)
  La       ln(alpha^-2)
  Q1 ...   expectation values Q_i of PYP21 Table 4 (Q6T is Q_{6T})
  S_HR     PYP21 Table 2/3 row 1: sum'_n <|H_R'|n><n|H_R|>/(E0 - En)
  S_EX     PYP21 Table 2/3 row 2: sum'_n <|H_exch^(5)|n><n|H_R|>/(E0 - En)
  S_SPIN   sum of the remaining (spin-dependent) rows of Table 2 or 3, each printed with its
           prefactor (2/(3 pi), 1/(3 pi), ...)
  B50      two-loop coefficient, printed B_50 = -21.554 47(13) (PYP21 line 414)
  a4       a_4 = sum 1/(2^n n^4) = Li_4(1/2) (PYP21 line 429)
  beta     printed beta = beta_1 + beta_2 + beta_3 = 27.25990948 (PYP21 line 686)
  lnZa     ln(Z alpha);  lnLam  ln(Lambda) with Lambda the cutoff of the He+ formulas
"""

import sympy as sp
from sympy import Rational as R, pi, log, zeta

Z, E0, E4, L, La = sp.symbols("Z E0 E4 L La")
S_HR, S_EX, S_SPIN = sp.symbols("S_HR S_EX S_SPIN")
B50, a4, beta = sp.symbols("B50 a4 beta")
lnZa, lnLam = sp.symbols("lnZa lnLam")

Q_NAMES = [
    "Q1", "Q3", "Q4", "Q6T", "Q7", "Q9", "Q10", "Q11", "Q12", "Q13", "Q14", "Q15", "Q16",
    "Q17", "Q18", "Q21", "Q22", "Q24", "Q25", "Q28", "Q51", "Q52", "Q53", "Q54", "Q55",
    "Q57", "Q58", "Q59", "Q60", "Q61", "Q62", "Q63",
]
Q = {name: sp.Symbol(name) for name in Q_NAMES}
globals().update(Q)
ln2 = log(2)

# ---------------------------------------------------------------------------------------------
# E_exch: PYP21 hea7lamb_v2.tex lines 245-258 (the equation after "The final expression for the
# photon-exchange contribution is"), first-order part; then E_exch^sec, lines 272-275.
EXCH_FIRST = (1 / pi) * (
    L * (-R(22, 45) * Z * Q3 - R(19, 90) * Q6T - R(4, 15) * Q10
         + R(2, 15) * Z * Q18
         - R(1, 15) * Z * Q62)
    + (-R(772, 675) + R(22, 45) * ln2) * Z * Q3
    + (R(7937, 2700) - R(9, 10) * ln2) * Q6T
    + (-R(617, 1800) - R(8, 15) * ln2) * Q10 + (R(841, 1800) + R(2, 3) * ln2) * Z * Q18
    + R(31, 240) * Q25 + R(44, 45) * Z * Q52
    + R(8, 15) * Q54 - R(33, 10) * Q55
    - R(4, 15) * Z * Q58 - R(7, 10) * Q60 + R(7, 24) * Q61
    + (R(14, 225) + R(1, 15) * ln2) * Z * Q62 + R(2, 15) * Z * Q63
)
# lines 272-275: E_exch^sec = 2 <H_exch^(5) G' H_R> + (7/(6 pi)) [Q9 (Z Q53 - Q7) + Q10 - Z Q59].
# Reading A (used): the Table 2/3 row S_EX is <H_exch^(5) G' H_R> with H_exch^(5) = -(7/(6 pi))/r^3
# (line 234) included, as its label says.
EXCH_SEC = 2 * S_EX + R(7, 6) / pi * (Q9 * (Z * Q53 - Q7) + Q10 - Z * Q59)
# Reading B (tested only): S_EX is the sum with 1/r^3 in place of H_exch^(5).
EXCH_SEC_READING_B = 2 * (-R(7, 6) / pi) * S_EX + R(7, 6) / pi * (Q9 * (Z * Q53 - Q7) + Q10 - Z * Q59)

# ---------------------------------------------------------------------------------------------
# E_SE: PYP21 lines 297-326, first-order part.
SE_FIRST = (1 / pi) * (
    -R(20, 9) * E0 * E4 + (R(491, 1800) * E0 + R(3641, 3600) * Z**2 - R(1289, 360) * Z**2 * ln2 - R(5, 36) * pi**2 * Z**2
                           + R(8, 3) * Z**2 * ln2**2 + R(5, 18) * Q7 + R(5, 4) * Z**2 * zeta(3)) * Z * Q1
    - (491 + 509 * Z) / R(1800) * Z * Q3
    + R(509, 3600) * Z * Q4 - R(1039, 1350) * Q6T
    + R(10, 9) * E4 * Q7
    + (R(403, 90) - R(2, 3) * ln2) * Q10
    + R(10, 9) * E0 * Z**2 * Q11
    + R(20, 9) * E0 * Z**2 * Q12 - R(20, 9) * E0 * Z * Q13
    - R(20, 9) * Z**2 * Q14
    + R(20, 9) * Z**3 * Q15 - R(10, 9) * Z**2 * Q16 + R(10, 9) * Z * Q17
    - R(1271, 360) * Z * Q18
    + R(5, 9) * Z**2 * Q21 + R(5, 9) * Z**2 * Q22
    + R(10, 9) * Z * Q24 + R(1, 60) * Q25 - R(5, 9) * Z * Q28
    + R(779, 3600) * Z * Q51 + R(10, 9) * E0**2 * Z * Q53 - R(4, 3) * Q54
    + R(163, 120) * Z**2 * Q57
    + L * (-R(8, 3) * E0 * E4 + (-E0 / 15 + R(53, 120) * Z**2 + R(5, 3) * Z**2 * ln2
                                 + R(1, 3) * Q7) * Z * Q1 + (1 - 11 * Z) / R(15) * Z * Q3
           + R(11, 30) * Z * Q4 - R(49, 45) * Q6T
           + R(4, 3) * E4 * Q7 + 2 * Q10
           + R(4, 3) * E0 * Z**2 * Q11 + R(8, 3) * E0 * Z**2 * Q12 - R(8, 3) * E0 * Z * Q13 - R(8, 3) * Z**2 * Q14
           + R(8, 3) * Z**3 * Q15 - R(4, 3) * Z**2 * Q16 + R(4, 3) * Z * Q17
           - R(8, 3) * Z * Q18 + R(2, 3) * Z**2 * Q21 + R(2, 3) * Z**2 * Q22 + R(4, 3) * Z * Q24 - R(2, 3) * Z * Q28
           + R(11, 30) * Z * Q51 + R(4, 3) * E0**2 * Z * Q53 + Z**2 * Q57)
    - R(1, 2) * L**2 * Z**3 * Q1
)
# lines 332-334 with the spin traces of lines 369-382:
# E_SE^sec = (1/pi)(5/9 + (2/3) L) <H_R' G' H_R> + [spin-dependent rows of Table 2 (2^3S) or 3 (2^3P)].
# The spin rows are printed with their prefactors 2/(3 pi), 1/(3 pi), ... and are added as printed.
SE_SEC = (1 / pi) * (R(5, 9) + R(2, 3) * L) * S_HR + S_SPIN

# ---------------------------------------------------------------------------------------------
# E_VP: PYP21 lines 389-396, first-order part; E_VP^sec, lines 402-403.
VP_FIRST = (1 / pi) * (
    R(8, 15) * E0 * E4 + (-E0 / 105 + R(137, 1050) * Z**2 - pi**2 / 54 * Z**2 - R(1, 15) * Q7 - R(1, 15) * Z**2 * La) * Z * Q1
    + (1 + 13 * Z) / R(105) * Z * Q3 - R(13, 210) * Z * Q4
    + R(13, 63) * Q6T - R(4, 15) * E4 * Q7 - R(4, 15) * E0 * Z**2 * Q11 - R(8, 15) * E0 * Z**2 * Q12
    + R(8, 15) * E0 * Z * Q13 + R(8, 15) * Z**2 * Q14 - R(8, 15) * Z**3 * Q15 + R(4, 15) * Z**2 * Q16
    - R(4, 15) * Z * Q17 - R(2, 15) * Z**2 * Q21
    - R(2, 15) * Z**2 * Q22 - R(4, 15) * Z * Q24 + R(2, 15) * Z * Q28
    - R(13, 210) * Z * Q51 - R(4, 15) * E0**2 * Z * Q53 + Z**2 / 15 * Q57
)
VP_SEC = -R(2, 15) / pi * S_HR

# ---------------------------------------------------------------------------------------------
# E_rad2: PYP21 eq:QED2, line 412.   E_rad3: PYP21 eq:QED3, lines 418-427.
RAD2 = Z**2 / (2 * pi**2) * Q1 * B50
RAD3_BRACKET = (
    -568 * a4 / R(9) + 85 * zeta(5) / R(24)
    - 121 * pi**2 * zeta(3) / R(72)
    - 84071 * zeta(3) / R(2304) - 71 * ln2**4 / R(27)
    - 239 * pi**2 * ln2**2 / R(135)
    + 4787 * pi**2 * ln2 / R(108)
    + 1591 * pi**4 / R(3240)
    - 252251 * pi**2 / R(9720) + R(679441, 93312)
)
RAD3 = Z / (2 * pi**3) * Q1 * RAD3_BRACKET

# ---------------------------------------------------------------------------------------------
# He+ (1S) column.
# PYP21 lines 679-682: E_SE(He+, 1S).  ln(2 Lambda) is written as ln 2 + lnLam.
HEP_SE = Z**6 / pi * (
    -R(121, 60) + R(5, 2) * zeta(3) - R(5, 18) * pi**2 - R(61, 90) * ln2
    - 3 * ln2**2 + lnZa * (R(163, 30) - 4 * (ln2 + lnLam))
    - R(5, 3) * lnLam - R(22, 3) * ln2 * lnLam + lnLam**2
)
# PYP21 lines 683-684: E_L(He+, 1S); ln[Lambda/(Z alpha)^2] = lnLam - 2 lnZa.
HEP_L = Z**6 / pi * (
    beta + (R(5, 3) + R(22, 3) * ln2) * (lnLam - 2 * lnZa)
    - (lnLam - 2 * lnZa)**2
)
# Not printed in PYP21: E_VP(He+). PYP21r hela7rad_corrected2.tex line 2215 (hydrogenic Uehling term,
# nS, here n = 1, so gamma + Psi(1) - ln(1/2) = ln 2) and line 2224 (Wichmann-Kroll term,
# (19/45 - pi^2/27) <Z^3 delta^3(r)> with <delta^3(r)> = Z^3/pi for 1S).
# ln[(Z alpha)^-2] = -2 lnZa.  Line 2215 prints Z^6[...] with no 1/pi; reading A adds 1/pi
# (the prefactor -2/(15 pi) of the expression it is the limit of), reading B takes it as printed.
_UE_BRACKET_1S = R(19, 35) - R(4, 15) - R(1724, 1575) + R(4, 15) * (sp.EulerGamma + sp.polygamma(0, 1) - log(R(1, 2))) - R(2, 15) * (-2 * lnZa)
HEP_VP = Z**6 / pi * _UE_BRACKET_1S + (R(19, 45) - pi**2 / 27) * Z**3 * (Z**3 / pi)
HEP_VP_READING_B = Z**6 * _UE_BRACKET_1S + (R(19, 45) - pi**2 / 27) * Z**3 * (Z**3 / pi)
# E_rad2(He+), E_rad3(He+): no formula printed. The helium formulas are the hydrogenic results times
# the contact density (PYP21 lines 406-410): (Z^2/(2 pi^2)) Q1 B50 = (Z^2/(4 pi^2)) B50 <sum_a 4 pi delta^3(r_a)>.
# For one 1S electron <4 pi delta^3(r)> = 4 Z^3, so Q1 -> 2 Z^3 in the helium formulas.
Q1_HEPLUS = 2 * Z**3

FORMULAS = {
    "EXCH_FIRST": EXCH_FIRST, "EXCH_SEC": EXCH_SEC, "SE_FIRST": SE_FIRST, "SE_SEC": SE_SEC,
    "VP_FIRST": VP_FIRST, "VP_SEC": VP_SEC, "RAD2": RAD2, "RAD3": RAD3,
    "HEP_SE": HEP_SE, "HEP_L": HEP_L, "HEP_VP": HEP_VP,
}

SOURCE_LINES = {  # formula -> (paper, file, first line, last line) of the printed equation
    "EXCH_FIRST": ("PYP21", "hea7lamb_v2.tex", 245, 258),
    "EXCH_SEC": ("PYP21", "hea7lamb_v2.tex", 272, 275),
    "SE_FIRST": ("PYP21", "hea7lamb_v2.tex", 297, 326),
    "SE_SEC": ("PYP21", "hea7lamb_v2.tex", 332, 334),
    "VP_FIRST": ("PYP21", "hea7lamb_v2.tex", 389, 396),
    "VP_SEC": ("PYP21", "hea7lamb_v2.tex", 402, 403),
    "RAD2": ("PYP21", "hea7lamb_v2.tex", 412, 412),
    "RAD3": ("PYP21", "hea7lamb_v2.tex", 418, 427),
    "HEP_SE": ("PYP21", "hea7lamb_v2.tex", 679, 682),
    "HEP_L": ("PYP21", "hea7lamb_v2.tex", 683, 684),
    "HEP_VP": ("PYP21r", "hela7rad_corrected2.tex", 2215, 2224),
}
