"""C1, part 1: bookkeeping of the cutoff (lambda) and 1/epsilon divergences of E_L (YPP18)
against E_SE (PYP21r) and E_exch (PYP20).

Task C1 in helium/TASKS.md (setup).  This script transcribes, with their source lines, the
divergent terms that each part of E^(7) drops or cancels, brings them to one cutoff
normalization (Lambda = m alpha^2 lambda) and checks that they cancel.  It compares no finite
value of E^(7) with any published number: every coefficient checked here multiplies ln(lambda),
ln^2(lambda), a power of lambda or 1/epsilon.

Representation.  Every expectation value is a commutative SymPy symbol.  For an operator X(1)
that carries an electron label, the symbol stands for <X(1) + X(2)>, the symmetrized operator
("+ (1<->2)" in the papers).  Symmetric operators (two-body ones such as 1/r^4, products of
expectation values such as E0*E4) stand for themselves.  So a symmetric term written inside the
papers' "{ ... + (1<->2)}" braces counts twice; see `brace()`.  Atomic units; the overall
alpha^7 m is dropped.  With Lambda = m alpha^2 lambda, the cutoff in atomic units is lambda, so
ln(Lambda [a.u.]) = ln(lambda).

Sources (arXiv LaTeX, downloaded 2026-12-13 into a scratch directory; SHA-256 of the e-print):
  YPP18  arXiv:1808.00806v3  bethe_rel_v4.tex          970ec38b552e33b1...
  PYP20  arXiv:2004.12728v2  heliuma7v13.tex           e5d6fb59bac8f92b...
  PYP21r arXiv:2012.00503v2  hela7rad_corrected2.tex   8d76171048e39e2f...
  PYP21  arXiv:2103.01037v2  hea7lamb_v2.tex           baae273ad400cb3a...
Line numbers below refer to these files.  Run with --sources DIR (DIR holding ypp18/, pyp20/,
pyp21r/, pyp21/) to check mechanically that every cited line contains the quoted LaTeX.

Usage: python helium/checks/c1/c1_lambda.py [--sources DIR] > c1_lambda_output.txt
"""
import argparse
import hashlib
import os
import sys

import sympy as sp

# --------------------------------------------------------------------------------------------
# Provenance: (source key, line, LaTeX fragment that must occur on that line, whitespace removed)
# --------------------------------------------------------------------------------------------
FILES = {
    "YPP18": "ypp18/bethe_rel_v4.tex",
    "PYP20": "pyp20/heliuma7v13.tex",
    "PYP21r": "pyp21r/hela7rad_corrected2.tex",
    "PYP21": "pyp21/hea7lamb_v2.tex",
}
EPRINT_SHA256 = {
    "YPP18": "970ec38b552e33b164f44ecb1207f7e711e46c9ea825bda44e464b758b14e76d",
    "PYP20": "e5d6fb59bac8f92b9a4f36ae3f3de03010c6a75bf22a22ee84d446e92cbe4c53",
    "PYP21r": "8d76171048e39e2f9b90f529f79e595f0606c943087a0eb4101d8d99f9d95e2c",
    "PYP21": "baae273ad400cb3ac6df6618194c67a4155e19980597f49e2ce2c573ca81488d",
}

CITES = []


def cite(key, line, fragment):
    CITES.append((key, line, fragment))


def check_provenance(srcdir):
    """Every cited line must contain its fragment (spaces ignored).  Returns (found, total)."""
    texts = {}
    for key, rel in FILES.items():
        with open(os.path.join(srcdir, rel), encoding="utf-8", errors="replace") as fh:
            texts[key] = fh.read().split("\n")
    found = 0
    missing = []
    for key, line, frag in CITES:
        have = texts[key][line - 1].replace(" ", "")
        if frag.replace(" ", "") in have:
            found += 1
        else:
            missing.append((key, line, frag))
    return found, len(CITES), missing


# --------------------------------------------------------------------------------------------
# Symbols
# --------------------------------------------------------------------------------------------
Z, eps, lam, k, K = sp.symbols("Z epsilon lambda k K", positive=True)
pi = sp.pi
ln2 = sp.log(2)

S = sp.Symbol  # shorthand
# second order and products of expectation values (symmetric)
SO = S("<H_R' G' H_R>")          # second-order term; YPP18's -2Z<H_A G'(r1.grad1/r1^3 + ...)>
E0E4 = S("E0*E4")                 # E0 <H^(4)>
E4ir = S("E4*<1/r>")              # <H^(4)> <1/r>
# one-electron-labelled operators, symmetrized: symbol = <X(1) + X(2)>
dE = S("piZd1*E0")                # pi Z delta^3(r1) E0
dr2 = S("piZd1/r2")               # pi Z delta^3(r1) / r2
dp22 = S("piZd1*p2^2")            # pi Z delta^3(r1) p2^2
dir_ = S("piZd1*<1/r>")           # pi Z delta^3(r1) <1/r>
dpure = S("piZd1")                # pi Z delta^3(r1) (pure electron-nucleus delta)
p1dp1 = S("p1.piZd1.p1")          # p1^i pi Z delta^3(r1) p1^i
Zr1r = S("Z r1.r/(r1^3 r^3)")     # Z r1.r/(r1^3 r^3), r = r1 - r2
T = S("Z(d^ij/r1^3-3r1^i r1^j/r1^5)r^i r^j/r^3")
Z2r14 = S("Z^2/r1^4")
Z3r13 = S("Z^3/r1^3")             # regularized (YPP18 lines 760-764)
W2Zr1 = S("W^2 Z/r1")             # W = E0 + Z/r2 - 1/r
WZ2r12 = S("W Z^2/r1^2")
p1Z2p1 = S("p1.Z^2/r1^2.p1")
p22Z2 = S("p2^2 Z^2/r1^2")
p1Zp2 = S("p1^2 Z/r1 p2^2")
p1Zrp2 = S("p1^i Z/(r1 r)(d^ij+r^i r^j/r^2) p2^j")
# two-body (symmetric)
pdp = S("p.delta(r).p")           # p^i delta^3(r) p^i, p = (p1 - p2)/2
r4 = S("1/r^4")
# momentum-space structures (expectation values with the photon-exchange kernel)
PP = S("[P1.P2]")
q2 = S("[q^2]")
sq2 = S("[sigma1.sigma2 q^2]")
PmPq = S("[((P1-P2).q)^2/q^2]")
PmP2 = S("[(P1-P2)^2]")
qabs = S("[q]")
B12 = S("[[p1^i,[Z/r1,p1^j]](-4d^ij+q^i q^j/q^2)/q^2]")  # + (1<->2)
B3 = S("[[p2^j,-Z/r2] q^j/q^2]")                          # + (1<->2), PYP20 form
B1 = S("[[p2^i,[-Z/r2,p2^j]] d^ij/q^2]")                   # + (1<->2), PYP20 form
B2 = S("[[p2^i,[-Z/r2,p2^j]] q^i q^j/q^4]")               # + (1<->2), PYP20 form
P1qP2q = S("[(P1.q)(P2.q)/q^2]")

Y1 = WZ2r12 - sp.Rational(1, 2) * p22Z2 - sp.Rational(1, 2) * p1Z2p1   # PYP21r line 641
X1 = Z3r13 + Y1        # YPP18 lines 765-767: X1 = Z^2/r1^2 (E - V - p2^2/2) - p1 Z^2/r1^2 p1 / 2
ZEV2 = Z3r13 + 2 * WZ2r12 + W2Zr1   # (Z/r1)(E - V)^2 with E - V = Z/r1 + W

DELTA_SYMBOLS = {dE, dr2, dp22, dir_, dpure, p1dp1}


def brace(sym_terms, two_body_terms=0):
    """A '{ one-electron terms + symmetric terms + (1<->2) }' brace: symmetric terms count twice."""
    return sym_terms + 2 * two_body_terms


R = sp.Rational

# ============================================================================================
# 1. YPP18: what E_L drops.  E_Li(Lambda) = pref_i * int_0^Lambda k P_Li(k) dk
# ============================================================================================
cite("YPP18", 211, r"E_{L1}(\Lambda) &\ = \frac{2}{3\,\pi} \int_0^{\Lambda} kdk\,P_{L1}(k)")
cite("YPP18", 263, r"E_{L2}(\Lambda) &\ = \frac{4}{3\,\pi} \int_0^{\Lambda} kdk\,P_{L2}(k)")
cite("YPP18", 295, r"E_{L3}(\Lambda) &\ = \frac{2}{3\,\pi} \int_0^{\Lambda} kdk\,P_{L3}(k)")
cite("YPP18", 239, r"\biggl(\frac{C_1\,\ln k}{k} + \frac{D_1}{k}\biggr) \theta(k-1)")
cite("YPP18", 280, r"\biggl(\frac{C_2\,\ln k}{k} + \frac{D_2}{k}\biggr) \theta(k-1)")
cite("YPP18", 334, r"\biggl[\frac{C_3\,\ln k}{k} + \frac{D_3}{k}\biggr] \theta(k-1)")
cite("YPP18", 246, r"- \biggl[ A_1\,K + 2\,B_1\,\sqrt{K} + \frac{C_1}{2}\ln^2K + D_1\,\ln K\biggr]")
cite("YPP18", 341, r"+ F_3 \frac{K^2}{2} + A_3\,K + 2\,B_3\,\sqrt{K} +\frac{C_3}{2}\ln^2K + D_3\ln K")
cite("YPP18", 176, r"\frac{D}{k}\,\theta(2k-1)")
PREF = {1: R(2, 3) / pi, 2: R(4, 3) / pi, 3: R(2, 3) / pi}


def dropped_terms(G, F, A, B, C, D, L):
    """Terms of pref*int_0^L k P(k) dk that the finite part drops: the asymptotic form
    k P(k) ~ G k^2 + F k + A + B/sqrt(k) + C ln k / k + D / k, with the last two subtracted
    only for k > 1 (theta(k - 1)).  Integrated by SymPy, not by hand."""
    x = sp.Symbol("x", positive=True)
    poly = sp.integrate(G * x**2 + F * x + A + B / sp.sqrt(x), (x, 0, L))
    logs = sp.integrate(C * sp.log(x) / x + D / x, (x, 1, L))
    return sp.expand(poly + logs)


def check_subtraction_bracket():
    G, F, A, B, C, D = sp.symbols("G F A B C D")
    got = dropped_terms(G, F, A, B, C, D, K)
    printed = G * K**3 / 3 + F * K**2 / 2 + A * K + 2 * B * sp.sqrt(K) + C / 2 * sp.log(K)**2 + D * sp.log(K)
    return sp.simplify(got - printed) == 0, got


# --- YPP18 asymptotic coefficients (Appendices A-C), as printed ------------------------------
# D1: low-energy part (lines 678-707) has the singular d-dim operators [Z/r1]_eps (E + [Z/r1 + Z/r2]_eps
# - 1/r)^2 (contains [Z^3/r1^3]_eps once) and (1/4)[Z^2/r1^4]_eps; identity A11 (lines 729-735):
# [Z^2/r1^4]_eps = -2 [Z^3/r1^3]_eps + finite; lines 757-759: <[Z^3/r1^3]_eps> = <Z^3/r1^3>_reg
# + Z^3 <pi delta^d(r1)> (1/eps + 2).  Unit of the pole: Z^3 <pi delta(r1)> per electron.
cite("YPP18", 685, r"+\,\biggl\langle \biggl[\frac{Z}{r_1}\biggr]_\epsilon\biggl(E")
cite("YPP18", 687, r"+\frac14\,\biggl[\frac{Z^2}{r_1^4}\biggr]_\epsilon")
cite("YPP18", 730, r"\biggl[\frac{Z^2}{r_1^4}\biggr]_\epsilon = &\ -2\biggl[\frac{Z^3}{r_1^3}\biggr]_\epsilon")
cite("YPP18", 759, r"\biggl(\frac{1}{\epsilon}+2\biggr)")
cite("YPP18", 725, r"\biggl(-8-\frac{1}{2\epsilon} + 9\ln 2\biggr)")
cite("YPP18", 800, r"\biggl[\frac{Z}{r_1}\biggr]_\epsilon^2")
cite("YPP18", 839, r"\biggl(8-\frac{1}{\epsilon}-6\ln2\biggr)")
cite("YPP18", 953, r"+Z^2\biggl(-\frac{8}{3\,\epsilon}-\frac{206}{45}\biggr)\biggr]\pi Z\,\delta^{(d)}(r_1)")
cite("YPP18", 1070, r"-\frac{23}{45}\frac{1}{r_2}-Z^2 \biggl(\frac{2}{3\,\epsilon}+\frac{103}{90}\biggr)")
cite("YPP18", 1094, r"\biggl(-\frac{73}{45}+\frac{2}{3\,\epsilon}+\frac{4}{3}\ln2\biggr)")
cite("YPP18", 720, r"C_1 &\ = Z^3\,\langle\pi\bigl[\delta^{(3)}(r_1)+\delta^{(3)}(r_2)\bigr]\rangle")
cite("YPP18", 834, r"C_2 =&  \frac{Z^3}{2} \, \lbr 4\pi \bigl[ \delta^3(r_1) + \delta^3(r_2)\bigr]\rbr")
cite("YPP18", 1088, r"C_3 =&\ -2\, Z^3 \, \lbr 4\pi \bigl[ \delta^3(r_1) + \delta^3(r_2)\bigr]\rbr")

ZETA = R(1)  # pole of [Z^3/r1^3]_eps in units of Z^3 pi delta(r1) / eps (YPP18 line 759)

# Poles, per electron, in units of Z^3 <pi delta(r1)> / eps.
POLES = {
    # D1^L: [Z^3/r1^3]_eps with coefficient 1 (from the cube) - 1/2 (from (1/4)[Z^2/r1^4], A11)
    "D1": {"low": (1 - R(1, 2)) * ZETA, "high": R(-1, 2)},
    # D2^L: [Z/r1]_eps^2 [Z/r1]_eps once (line 800); D2^H line 839
    "D2": {"low": 1 * ZETA, "high": R(-1)},
    # D3^L: explicit pole, line 1070: 3 * (1/2) * (-2/3) * [4 pi Z delta] -> -1 * 4 = -4.
    # (Same as D3a^L, line 953: (3/2) * (-8/3) = -4; the T_m terms of D3b^L are finite.)
    # D3^H, line 1094: Z^3 <4 pi [delta + delta]> * 2/(3 eps) -> +8/3.
    "D3": {"low": 3 * R(1, 2) * R(-2, 3) * 4, "high": R(2, 3) * 4},
}
# ln k / k coefficients C_i in the same unit (Z^3 pi delta(r1), per electron)
C_COEF = {"D1": R(1), "D2": R(1, 2) * 4, "D3": R(-2) * 4}


def check_poles():
    """1/eps cancellation between the low- and high-energy parts of D1, D2, D3 (YPP18), and the
    consistency relation C_i = -2 * (high-energy pole): in d = 3 - 2 eps the three-photon
    (two-loop) high-energy part scales as k^(-1-2 eps) relative to the low-energy part, so a
    pole a/eps comes with -2 a ln(k)/k once the poles cancel."""
    out = {}
    for name, pp in POLES.items():
        total = pp["low"] + pp["high"]
        out[name] = {
            "low": pp["low"], "high": pp["high"], "sum": total,
            "C": C_COEF[name], "-2*high": -2 * pp["high"],
        }
    return out


def d3_three_halves_hypothesis():
    """D3: the printed poles leave a remainder.  Test the reading that the printed D3^H (lines
    1092-1094) lacks the overall factor 3/2 that D3^L carries (L3a, line 910: (3/2) sum ...).
    Checks: pole cancellation, C3 = -2 a_H, and the delta(r1) coefficient of the printed final D3
    (lines 1103-1117), which is internal consistency of YPP18's printed formulas only."""
    low_pole = POLES["D3"]["low"]
    high_pole = R(3, 2) * POLES["D3"]["high"]
    # delta coefficients in units of 4 pi Z^3 delta(r1): low finite (line 1070), high finite (1094)
    low_fin = 3 * R(1, 2) * R(-103, 90)
    high_fin = R(-73, 45) + R(4, 3) * ln2
    final_printed = R(1, 5) * (R(-83, 4) + 10 * ln2)          # line 1115
    as_printed = sp.nsimplify(final_printed - (low_fin + high_fin))
    with_32 = sp.simplify(final_printed - (low_fin + R(3, 2) * high_fin))
    return {
        "pole_sum_as_printed": low_pole + POLES["D3"]["high"],
        "pole_sum_with_3/2": low_pole + high_pole,
        "C3_vs_-2aH_with_3/2": (C_COEF["D3"], -2 * high_pole),
        "final_minus_parts_as_printed": sp.simplify(final_printed - (low_fin + high_fin)),
        "final_minus_parts_with_3/2": with_32,
        "final_minus_parts_as_printed_value": as_printed,
    }


# --- ln^2(lambda): from the C_i -------------------------------------------------------------
def ln2_lambda_coefficient():
    """Coefficient of ln^2(lambda) in E_L(Lambda) - E_L: sum_i pref_i C_i / 2.
    In units of Z^3 <pi delta(r1)> per electron, i.e. times Z^3 <pi[delta(r1)+delta(r2)]>."""
    return sum(PREF[i] * C_COEF["D%d" % i] / 2 for i in (1, 2, 3))


def hydrogen_ln2_check():
    """Hydrogenic 1S: <pi delta^3(r)> = Z^3 (one electron).  E_L's ln^2(lambda) coefficient
    must then be -Z^6/pi, matching (i) PYP21r F2 (line 2736, Z = 1 units: -ln^2 lambda),
    (ii) PYP21 line 683-689 He+ formula (Z^6/pi){... - ln^2[Lambda/(Z alpha)^2]} with Lambda =
    alpha^2 lambda, and (iii) it must cancel F_H's + ln^2 Lambda (PYP21r line 1904, units
    Z^6/pi... see the report)."""
    c = ln2_lambda_coefficient()  # times Z^3 <pi delta>
    one_electron = c * Z**3 * Z**3
    return sp.simplify(one_electron * pi / Z**6)


cite("PYP21r", 2736, r"E_{\rm{Bethe}}^\lambda({\rm hydr},1S) = -\ln^2\lambda + \ln\lambda\bigg(\frac{5}{3}+\frac{22}{3}\ln2\bigg)")
cite("PYP21r", 1902, r"+\ln(Z\alpha)\bigg(\frac{163}{30} - 4 \ln2 - 4\ln\Lambda\bigg)")
cite("PYP21r", 1905, r"- \frac{5}{3}\ln\Lambda-\frac{22}{3}\ln2\ln\Lambda + \ln^2\Lambda")
cite("PYP21r", 393, r"\Lambda = \alpha^2\lambda")
cite("PYP21", 679, r"E^{(7)}_{\rm SE}({\rm He}^+,1S)  = &\ \frac{Z^6}{\pi}\biggl\{")
cite("PYP21", 681, r"+\ln(Z\,\alpha)\, \bigg[\frac{163}{30}-4\,\ln(2\,\Lambda)\bigg]")
cite("PYP21", 682, r"-\frac{5}{3}\,\ln\Lambda-\frac{22}{3}\, \ln 2\, \ln\Lambda+\ln^2\Lambda\biggr\}")
cite("PYP21", 683, r"E^{(7)}_{\rm L}({\rm He}^+,1S) =&\  \frac{Z^6}{\pi}\biggl\{")
cite("PYP21", 684, r"\beta + \biggl(\frac{5}{3} + \frac{22}{3}\,\ln2\biggr) \ln\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr]")
cite("PYP21", 684, r"- \ln^2\biggl[\frac{\Lambda}{(Z\,\alpha)^2}\biggr]")
cite("PYP21", 689, r"as $\Lambda\rightarrow\alpha^2$")


def hydrogen_full_lambda_cancellation():
    """He+ (1S, general Z): E_L's cutoff dependence from PYP21 lines 683-689,
    (Z^6/pi){beta + (5/3 + 22/3 ln 2) ln[Lambda/(Z alpha)^2] - ln^2[Lambda/(Z alpha)^2]},
    plus the one-loop F_H of PYP21r eq. annals (lines 1900-1907), (Z^6/pi) F_H [units, see
    report], with Lambda = alpha^2 lambda in both.  Returns the lambda-dependent remainder."""
    a = sp.Symbol("alpha", positive=True)
    LamL = sp.log(a**2 * lam)          # ln Lambda, Lambda in units of m
    L_EL = LamL - sp.log((Z * a)**2)   # ln[Lambda/(Z alpha)^2]
    EL = (R(5, 3) + R(22, 3) * ln2) * L_EL - L_EL**2
    FH = sp.log(Z * a) * (R(163, 30) - 4 * ln2 - 4 * LamL) - R(5, 3) * LamL - R(22, 3) * ln2 * LamL + LamL**2
    tot = sp.expand(sp.expand_log(EL + FH, force=True))
    dl = sp.simplify(sp.diff(tot, lam))
    return tot, dl


def he_plus_PYP21_cutoff_independence():
    """PYP21 lines 679-685: E_SE(He+,1S) + E_L(He+,1S), both (Z^6/pi){...}; the paper says the sum
    does not depend on Lambda.  Returns d/d ln(Lambda) of the sum (must be 0)."""
    a, LL = sp.symbols("alpha LL", positive=True)   # LL = ln Lambda
    lza = sp.log(Z) + sp.log(a)
    ese = lza * (R(163, 30) - 4 * (ln2 + LL)) - R(5, 3) * LL - R(22, 3) * ln2 * LL + LL**2
    lel = LL - 2 * lza
    el = (R(5, 3) + R(22, 3) * ln2) * lel - lel**2
    return sp.simplify(sp.diff(sp.expand(ese + el), LL))


def vp_has_no_cutoff(srcdir):
    """E_VP: the PYP21r vacuum-polarization sections (lines 2041-2330) contain no lambda/Lambda."""
    with open(os.path.join(srcdir, FILES["PYP21r"]), encoding="utf-8", errors="replace") as fh:
        lines = fh.read().split("\n")[2040:2330]
    return sum(("lambda" in t.replace("leftrightarrow", "")) or ("Lambda" in t) for t in lines)


# --- ln(lambda): E_Bethe^lambda from YPP18's final D1, D2, D3 --------------------------------
cite("YPP18", 739, r"-2\,Z\,\biggl\langle H_A^{(4)}\frac{1}{(E-H)'}")
cite("YPP18", 741, r"+\,E^{(4)} \biggl(\biggl\langle\frac2r\biggr\rangle-4E\biggr)")
cite("YPP18", 744, r"\frac Z2 \,\vec{p_1}\,\pi\,\delta^{(3)}(r_1)\,\vec{p}_1")
cite("YPP18", 745, r"+ \frac{Z}{r_1} (E - V)^2")
cite("YPP18", 746, r"- \frac{X_1}{2}")
cite("YPP18", 750, r"+\biggl[E-\frac{Z+1}{r_2}+\frac{p_2^2}{2}+\biggl\langle\frac1r\biggr\rangle  +")
cite("YPP18", 751, r"Z^2\bigl(-7+9\ln 2\bigr)\biggr]\,\pi Z\,\delta^{(3)}(r_1)")
cite("YPP18", 764, r"X_1 =&\ \frac{Z^2}{r_1^2}\biggl(E-V-\frac{p_2^2}{2}\biggr) -")
cite("YPP18", 843, r"D_2 &=& \biggl\langle\frac{Z}{4}\biggl(\frac{\delta^{ij}}{r}+\frac{r^ir^j}{r^3}\biggr)")
cite("YPP18", 845, r"- \biggl(\frac{E}{2}+\frac{3Z-1}{6r_2}")
cite("YPP18", 846, r"-Z^2\frac{5-3\ln 2}{2}-\frac{p_2^2}{4}\biggr)\,4\pi Z\,\delta^{(3)}(r_1)")
cite("YPP18", 847, r"+X_1 +\frac Z2\frac{\vec{r}_1}{r_1^3}\cdot\frac{\vec{r}}{r^3}")
cite("YPP18", 1108, r"\biggl< -3\,\vec{p}\,\,4\pi\,\delta^{(3)}(r)\,\vec{p}")
cite("YPP18", 1109, r"+ \frac{16}{r^4}")
cite("YPP18", 1111, r"3\frac{r_1^i r_1^j}{r_1^5 }\biggr)\frac{r^i r^j}{r^3} - 20\,X_1")
cite("YPP18", 1112, r"+\frac{3}{4}\,\vec{p}_1\,4\pi Z\,\delta^{(3)}(r_1)\,\vec{p}_1")
cite("YPP18", 1113, r"-14\,\frac{Z\vec{r}_1}{r_1^3}\cdot\frac{\vec{r}}{r^3}")
cite("YPP18", 1114, r"+\biggl(\frac{7E}{2}+\frac{7Z}{2}\frac{1}{r_2} -\frac{23}{6}\frac{1}{r_2}- \frac{7}{4}\,p_2^2")
cite("YPP18", 1115, r"-\frac{83Z^2}{4}+10\,Z^2\ln2\biggr)\,4\pi Z\,\delta^{(3)}(r_1)")
# Second-order operators: YPP18 H_A (lines 366-371) = PYP21r H_R (lines 555-558); PYP21r H_R'
# (lines 561-563) = -2Z(r1.grad1/r1^3 + r2.grad2/r2^3).  So YPP18's -2Z<H_A G'(...)> = <H_R' G' H_R>.
cite("PYP21r", 561, r"H_R'|\phi\rangle =&\ -2Z\alpha\bigg(\frac{\vec r_1\cdot\vec\nabla_1}{r_1^3}")
cite("YPP18", 368, r"H_A^{(4)} |\phi\rangle= &  \biggl[-\frac12 (E-V)^2 + \frac14 \nabla_1^2 \nabla_2^2 - \frac{Z}{4} \frac{\vec{r}_1}{r_1^3}\cdot\vec{\nabla}_1")


# Exact identity checks on explicit vectors: SymPy differentiates the explicit functions, and the
# results are evaluated exactly at integer points where |r1|, |r2| and |r1 - r2| are integers (so no
# square roots remain).  Coefficients are read off as exact numbers and must agree at all points.
POINTS = [((-6, -6, -3), (0, 0, 4)), ((-6, -6, 3), (0, 0, 6)), ((-6, -3, -6), (0, 4, 0))]


def _at(expr, pt):
    (a1, b1, c1), (a2, b2, c2) = pt
    sym = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    return sp.nsimplify(sp.expand(expr.subs(dict(zip(sym, (a1, b1, c1, a2, b2, c2))))))


def tensor_identity_D2():
    """YPP18 D2's first term, (Z/4)(d^ij/r + r^i r^j/r^3)(3 r1^i r1^j - d^ij r1^2)/r1^5, equals
    -(1/4) T with T = Z (d^ij/r1^3 - 3 r1^i r1^j/r1^5) r^i r^j / r^3 (exact at POINTS)."""
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    r1v = sp.Matrix([x1, y1, z1])
    rv = r1v - sp.Matrix([x2, y2, z2])
    r1n = sp.sqrt(r1v.dot(r1v))
    rn = sp.sqrt(rv.dot(rv))
    lhs = 0
    tt = 0
    for i in range(3):
        for j in range(3):
            dij = 1 if i == j else 0
            lhs += Z / 4 * (dij / rn + rv[i] * rv[j] / rn**3) * (3 * r1v[i] * r1v[j] - dij * r1n**2) / r1n**5
            tt += Z * (dij / r1n**3 - 3 * r1v[i] * r1v[j] / r1n**5) * rv[i] * rv[j] / rn**3
    return all(_at(lhs + tt / 4, pt) == 0 for pt in POINTS) and any(_at(tt, pt) != 0 for pt in POINTS)


def D_final():
    """YPP18's printed final D1, D2, D3 in the symmetrized basis (non-pure-delta and pure-delta
    parts together; pure delta = Z^2 * dpure)."""
    D1 = (SO + 2 * E4ir - 4 * E0E4
          + R(1, 2) * p1dp1 + ZEV2 - X1 / 2 - R(1, 2) * p1Zp2 + p1Zrp2
          + dE - (Z + 1) * dr2 + R(1, 2) * dp22 + dir_ + Z**2 * (-7 + 9 * ln2) * dpure)
    # D2: -(1/4) T; -(E/2 + (3Z-1)/(6 r2) - Z^2 (5 - 3 ln2)/2 - p2^2/4) 4 pi Z delta(r1); X1; (Z/2) Zr1r/Z
    D2 = (-R(1, 4) * T
          - 4 * (R(1, 2) * dE + (3 * Z - 1) / 6 * dr2 - Z**2 * (5 - 3 * ln2) / 2 * dpure - R(1, 4) * dp22)
          + X1 + R(1, 2) * Zr1r)
    D3 = R(1, 5) * (-3 * 4 * pi * pdp + 16 * r4
                    + 2 * T - 20 * X1 + R(3, 4) * 4 * p1dp1 - 14 * Zr1r
                    + 4 * (R(7, 2) * dE + R(7, 2) * Z * dr2 - R(23, 6) * dr2 - R(7, 4) * dp22
                           + (-R(83, 4) + 10 * ln2) * Z**2 * dpure))
    return D1, D2, D3


def E_bethe_lambda_from_YPP18():
    D1, D2, D3 = D_final()
    return sp.expand(PREF[1] * D1 + PREF[2] * D2 + PREF[3] * D3)


# --- PYP21r Appendix D (app:lambda), lines 2575-2706 ------------------------------------------
cite("PYP21r", 2592, r"\bigg\langle H_R'\frac{1}{(E_0-H_0)'}H_R\bigg\rangle+")
cite("PYP21r", 2595, r"-\frac{2}{15}\bigg(-E_0+\frac{1-11Z}{r_2}+\frac{11}{2}p_2^2\bigg)")
cite("PYP21r", 2599, r"+\frac{5}{3}\frac{Z\vec r_1}{r_1^3}\cdot\frac{\vec r}{r^3}")
cite("PYP21r", 2611, r"-\frac{2q^2}{9}\sigma_1\cdot\sigma_2+\frac{10\pi}{3}q")
cite("PYP21r", 2620, r"\frac{8}{15}\bigg[p_1^i,\bigg[\frac{Z}{r_1},p_1^j\bigg]\bigg]")
cite("PYP21r", 2621, r"\bigg(-4\delta^{ij}+\frac{q^i q^j}{q^2}\bigg)\frac{1}{q^2}")
cite("PYP21r", 2622, r"-\frac{7}{15\pi}")
cite("PYP21r", 2625, r"\frac45(\vec P_1-\vec P_2)^2")
cite("PYP21r", 2629, r"+\frac{2q^2}{9}\sigma_1\cdot\sigma_2 -\frac{6\pi}{5}q")
cite("PYP21r", 2645, r"-\frac{2}{15}\bigg(-E_0-\frac{41}{3r_2}-\frac{11Z}{r_2}+\frac{11}{2}p_2^2\bigg)")
cite("PYP21r", 2649, r"+\frac{6}{5}\frac{Z\vec r_1\cdot\vec r}{r_1^3 r^3}")
cite("PYP21r", 2657, r"+\frac{Z}{15}\frac{\big(\delta^{ij}r_1^2-3\,r_1^i r_1^j\big)}{r_1^3}\frac{r^i r^j}{r^3}")
cite("PYP21r", 2660, r"+\frac{8}{5}\vec p\,\delta^d(r)\,\vec p-\frac{32}{15\pi}\frac{1}{r^4}")
cite("PYP21r", 2673, r"-\frac{2}{15}\bigg(E_0+\frac{41}{3r_2}+\frac{11Z}{r_2}-\frac{11}{2}p_2^2\bigg)")
cite("PYP21r", 2676, r"\bigg]-\frac{6}{5}\frac{Z\vec r_1\cdot\vec r}{r_1^3 r^3}")
cite("PYP21r", 2680, r"-\frac{Z^3}{r_1^3}")
cite("PYP21r", 2683, r"+\frac23E^{(4)}\bigg\langle\frac{1}{r}\bigg\rangle -\frac53 Y_1")
cite("PYP21r", 2689, r"-\frac{8}{5}\vec p\,\delta^d(r)\,\vec p+\frac{32}{15\pi}\frac{1}{r^4}")
cite("PYP21r", 2697, r"\frac{Z^2}{r_1^4} = -2\frac{Z^3}{r_1^3} -2 Y_1 - 12 Z^3\pi\,\delta^d(r_1)")


def E_rad_lambda_D1():
    """PYP21r eq. D1 (lines 2589-2613): ln(lambda) coefficient of the radiative part."""
    coord = brace(
        dr2 * 0 + (-R(2, 15)) * (-dE + (1 - 11 * Z) * dr2 + R(11, 2) * dp22) - R(2, 3) * dir_
        - R(1, 2) * Z2r14 + R(5, 3) * Zr1r - R(11, 15) * p1dp1
        - R(2, 3) * W2Zr1 - R(4, 3) * WZ2r12 + R(1, 3) * p1Zp2
        + R(2, 3) * Y1 - R(2, 3) * p1Zrp2,
        two_body_terms=R(4, 3) * E0E4 - R(2, 3) * E4ir)
    mom = -R(8, 3) * PP - R(16, 15) * q2 - R(4, 3) * PmPq - R(2, 9) * sq2 + R(10, 3) * pi * qabs
    return sp.expand(-R(2, 3) / pi * SO + coord / pi + mom)


def E_exch_lambda_PYP21r():
    """PYP21r, lines 2615-2631: ln(lambda) coefficient of E_exch (momentum representation)."""
    return sp.expand(R(8, 15) * B12 - R(7, 15) / pi * Zr1r + R(4, 5) * PmP2 + R(16, 15) * q2
                     + R(8, 3) * PP + R(4, 3) * PmPq + R(2, 9) * sq2 - R(6, 5) * pi * qabs)


def E_lambda_sum_PYP21r():
    """PYP21r, lines 2640-2662: E^lambda = E_exch^lambda + E_rad^lambda, coordinate space.
    The T-term is printed with r1^3 in the denominator (line 2657); it is entered as T (r1^5),
    see the dimension note in the report and `fourier_b12()`."""
    coord = brace(
        -R(2, 15) * (-dE - R(41, 3) * dr2 - 11 * Z * dr2 + R(11, 2) * dp22) - R(2, 3) * dir_
        - R(1, 2) * Z2r14 + R(6, 5) * Zr1r - R(11, 15) * p1dp1
        - R(2, 3) * W2Zr1 - R(4, 3) * WZ2r12 + R(1, 3) * p1Zp2
        + R(2, 3) * Y1 - R(2, 3) * p1Zrp2 + R(1, 15) * T,
        two_body_terms=R(4, 3) * E0E4 - R(2, 3) * E4ir)
    return sp.expand(-R(2, 3) / pi * SO + coord / pi + R(8, 5) * pdp - R(32, 15) / pi * r4)


def E_bethe_lambda_PYP21r():
    """PYP21r, lines 2668-2690: the Bethe-logarithm part as the paper states it (pure
    electron-nucleus delta terms omitted, as in that appendix)."""
    coord = brace(
        -R(2, 15) * (dE + R(41, 3) * dr2 + 11 * Z * dr2 - R(11, 2) * dp22) + R(2, 3) * dir_
        - R(6, 5) * Zr1r + R(11, 15) * p1dp1
        + R(2, 3) * W2Zr1 + R(4, 3) * WZ2r12 - Z3r13 - R(1, 3) * p1Zp2
        - R(5, 3) * Y1 + R(2, 3) * p1Zrp2 - R(1, 15) * T,
        two_body_terms=-R(4, 3) * E0E4 + R(2, 3) * E4ir)
    return sp.expand(R(2, 3) / pi * SO + coord / pi - R(8, 5) * pdp + R(32, 15) / pi * r4)


def apply_Z2r14_identity(expr, keep_delta=False):
    """PYP21r line 2697: Z^2/r1^4 = -2 Z^3/r1^3 - 2 Y1 - 12 Z^3 pi delta(r1); the appendix drops
    the delta term (pure electron-nucleus delta).  In the symmetrized basis pi Z delta * Z^2 ->
    Z^2 * dpure."""
    rep = -2 * Z3r13 - 2 * Y1 - (12 * Z**2 * dpure if keep_delta else 0)
    return sp.expand(expr.subs(Z2r14, rep))


def drop_pure_delta(expr):
    return sp.expand(expr.subs(dpure, 0))


# --- PYP21r's radiative ln(lambda) part traced to its two sources -----------------------------
cite("PYP21r", 1056, r"-\frac{11}{15}\ln\Lambda_\epsilon \bigg(E_0-V-\frac{p_2^2}{2}\bigg)\bigg]")
cite("PYP21r", 1061, r"+\ln\Lambda_\epsilon\bigg(\frac{1}{3}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon")
cite("PYP21r", 1063, r"+\frac{11}{30}p_1^i\,\pi Z\alpha\,\delta^{d}(r_1)\,p_1^i\bigg)")
cite("PYP21r", 1065, r"+\pi\alpha^3\bigg\{-\frac{73}{45}-\frac43\ln\Lambda_{\epsilon}-\frac{8}{3}\ln2+\frac{8}{3}\ln q")
cite("PYP21r", 1073, r"\frac{4}{3}\vec P_1\cdot\vec P_2+\frac{8}{15} q^2\bigg)")
cite("PYP21r", 1074, r"+\sigma_1\cdot\sigma_2\bigg(\frac{7}{27}+\frac19\ln\Lambda_{\epsilon}\bigg)q^2\bigg\}")
cite("PYP20", 343, r"\ln{\Lambda_\epsilon} &=& \frac{1}{\epsilon}+2\ln[\alpha^{-2}]-2\ln(2\lambda)")
cite("PYP21r", 432, r"\ln{\Lambda_{\epsilon}} = \frac{1}{\epsilon}+2\ln(\alpha^{-2})-2\ln(2\lambda)")
cite("PYP21r", 649, r"+\frac{\alpha}{\pi}\bigg[\frac59+\frac23\ln(\alpha^{-2})-\frac23\ln(2\lambda)\bigg]")
cite("PYP21r", 654, r"E^{(4)}\bigg(\bigg\langle\frac{2\alpha}{r}\bigg\rangle-4 E_0\bigg)")
cite("PYP21r", 656, r"\bigg(2E_0+\bigg\langle\frac{\alpha}{r}\bigg\rangle\bigg)\,\pi Z \alpha\,\delta^3(r_1)")
cite("PYP21r", 663, r"- 2\pi Z\alpha^2")


def letot2_lnLambda_coefficient():
    """Coefficient of ln Lambda_eps in PYP21r LEtot2 (lines 1050-1075), the k > Lambda
    low-energy part of the self-energy.  delta^d(r1)[Z/r1]_eps = 0 (PYP21r line 585), so
    pi Z delta(r1)(E0 - V - p2^2/2) -> pi Z delta(r1)(E0 + (Z - 1)/r2 - p2^2/2)."""
    coord = brace(
        -R(11, 15) * (dE + (Z - 1) * dr2 - R(1, 2) * dp22)
        + R(1, 3) * Z2r14 - R(2, 3) * Zr1r + R(11, 30) * p1dp1)
    return sp.expand(coord / pi - R(4, 3) * pi * qabs + R(4, 3) * PP + R(8, 15) * q2 + R(1, 9) * sq2)


cite("PYP21r", 1204, r"H_M = \pi\alpha^3\,\bigg(\frac19+\frac{2}{3\epsilon}+\frac43\ln2-\frac83\ln q\bigg)\,q")
cite("PYP21r", 1742, r"+ \frac{1}{\epsilon}\bigg(-\frac{1}{3}\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon")
cite("PYP21r", 1744, r"&&+\frac23\bigg[\frac{Z\alpha\,\vec r_1}{r_1^3}\bigg]_\epsilon\cdot\bigg[\frac{\alpha\,\vec r}{r^3}\bigg]_\epsilon")
cite("PYP21r", 1745, r"-\frac{11}{30}\vec p_1\,\pi Z\alpha\,\delta^d(r_1)\,\vec p_1\bigg)")
cite("PYP21r", 1747, r"+\frac{11}{15\epsilon}\bigg(E_0-V-\frac{p_2^2}{2}\bigg)\bigg]")
cite("PYP21r", 1749, r"+\frac{2}{3\epsilon} + \frac43\ln2-\frac43\ln q\bigg\}q")
cite("PYP21r", 1751, r"+\frac1\epsilon\bigg(-\frac43\vec P_1\cdot\vec P_2-\frac{8}{15}q^2\bigg)")
cite("PYP21r", 1755, r"\bigg(-\frac{13}{216}-\frac{1}{9\epsilon}\bigg) q^2")


def se_explicit_poles():
    """Explicit 1/eps poles of the three photon-momentum regions of the one-loop self-energy
    (PYP21r).  E_L^Lambda: LEtot2 carries its cutoff and its pole only through
    ln Lambda_eps = 1/eps + ... (line 432), so its pole is the ln Lambda_eps coefficient.
    E_M: eq. EM (line 1204), pole (2/3) pi q.  E_H: eq. EH (lines 1736-1760), the explicit 1/eps
    terms.  Returns the three pole coefficients (each times 1/eps) and their sum.
    Not included: implicit poles hidden in d-dimensional operators such as [Z^2/r1^4]_eps (pure
    electron-nucleus delta terms, which PYP21r drops and restores by hydrogenic matching), and
    the second-order part, whose singularities PYP21r moves into such first-order operators
    (lines 527-545)."""
    low = letot2_lnLambda_coefficient()
    mid = R(2, 3) * pi * qabs
    high = (brace(-R(1, 3) * Z2r14 + R(2, 3) * Zr1r - R(11, 30) * p1dp1
                  + R(11, 15) * (dE + (Z - 1) * dr2 - R(1, 2) * dp22)) / pi
            + R(2, 3) * pi * qabs - R(4, 3) * PP - R(8, 15) * q2 - R(1, 9) * sq2)
    return low, mid, sp.expand(high), sp.expand(low + mid + high)


# --- 1/eps inside E_exch: explicit poles of PYP20's three photon-momentum regions ------------
cite("PYP20", 433, r"\bigg[\delta^{ij}\bigg(-\frac{316}{225}-\frac{16}{15}\ln{\Lambda_\epsilon}\bigg)")
cite("PYP20", 434, r"+\frac{q^i q^j}{q^2}\bigg(\frac{64}{225}+\frac{4}{15}\ln{\Lambda_\epsilon}\bigg)\bigg]\frac{1}{q^2}")
cite("PYP20", 435, r"&&+\bigg(-\frac{254}{225}-\frac{14}{15}\ln{\Lambda_\epsilon}\bigg)")
cite("PYP20", 439, r"\bigg(-\frac{14}{25}-\frac25\ln{\Lambda_\epsilon}\bigg)(\vec P_1-\vec P_2)^2")
cite("PYP20", 440, r"&&+\bigg(-\frac{188}{225}-\frac{8}{15}\ln{\Lambda_\epsilon}\bigg)q^2")
cite("PYP20", 441, r"+\bigg(-\frac{64}{45}-\frac43\ln{\Lambda_\epsilon}\bigg)\vec P_1\cdot\vec P_2")
cite("PYP20", 443, r"&&+\bigg(-\frac{10}{9}-\frac23\ln{\Lambda_\epsilon}\bigg)")
cite("PYP20", 445, r"+\sigma_1\cdot\sigma_2\bigg(-\frac{7}{27}-\frac19\ln{\Lambda_\epsilon}\bigg)\,q^2\bigg]")
cite("PYP20", 446, r"&&+\pi\frac{\alpha^3}{m^3}\bigg(\frac{43}{75}+\frac35\ln{\Lambda_\epsilon}+\frac{6}{5}\ln2-\frac{6}{5}\ln q\bigg)q")
cite("PYP20", 1534, r"H^{\rm 2ph}_M &=&\frac{\alpha^2}{m^3}\bigg\{")
cite("PYP20", 1539, r"&&+\,\frac{1}{\epsilon}\biggl[")
cite("PYP20", 1540, r"\frac{7}{30}(\vec{P}_1-\vec{P}_2)^2 + \frac73\vec{P}_1\cdot\vec{P}_2 + \frac{23}{15}q^2")
cite("PYP20", 1541, r"+\frac23 \frac{\bigl((\vec{P}_1-\vec{P}_2)\cdot\vec{q}\,\bigr)^2}{q^2}\biggr]")
cite("PYP20", 1544, r"-\frac{q^2}{24\epsilon} + \frac{q^2}{12}\ln q\biggr)\,\sigma_1\cdot\sigma_2\bigg\}")
cite("PYP20", 1548, r"H_M^{\rm 3ph} &=&\frac{\alpha^3}{m^3}\bigg\{")
cite("PYP20", 1549, r"\bigg(-\frac{14}{15}-\frac{3}{5\epsilon}-\frac{4}{15}\ln2+\frac{12}{5}\ln q\bigg)\,q")
cite("PYP20", 1550, r"&&+\bigg[p_2^i,-\frac{Z}{r_2}\bigg]_\epsilon\,\bigg(-\frac{2}{15}+\frac{14}{15\epsilon}")
cite("PYP20", 1553, r"\bigg(\delta^{ij}\bigg(-\frac{8}{15}+\frac{16}{15\epsilon}-\frac{32}{15}\ln q\bigg)")
cite("PYP20", 1554, r"+\frac{q^i q^j}{q^2}\bigg(-\frac43-\frac{4}{15\epsilon}+\frac{8}{15}\ln q\bigg)\bigg)\frac{1}{q^2}\bigg\}")
cite("PYP20", 673, r"\frac{\pi \alpha^3}{m^3}\bigg(-\frac{2}{5}+\frac{1}{15\epsilon}-\frac{4}{15}\ln q\bigg)\,q")
cite("PYP20", 676, r"\,\bigg(-\frac{2}{15}+\frac{14}{15\epsilon}-\frac{28}{15}\ln2-\frac{28}{15}\ln q\bigg)\frac{q^j}{q^2}")
cite("PYP20", 677, r"\bigg[\delta^{ij}\bigg(-\frac{4}{5}-\frac{4}{15\epsilon}+\frac{8}{15}\ln2+\frac{8}{15}\ln q\bigg)")
cite("PYP20", 678, r"+\frac{q^i q^j}{q^2}\bigg(\frac{16}{15}+\frac{16}{15\epsilon}-\frac{32}{15}\ln2-\frac{32}{15}\ln q\bigg)\bigg]\frac{1}{q^2}")
cite("PYP20", 679, r"&&+(1\leftrightarrow2)")
cite("PYP20", 969, r"\bigg[\delta^{mn}\bigg(\frac{4}{15}+\frac{4}{3\epsilon}-\frac{8}{15}\ln2-\frac{8}{3}\ln q\bigg)")
cite("PYP20", 970, r"+\frac{q^m q^n}{q^2}\bigg(-\frac{12}{5}-\frac{4}{3\epsilon}+\frac{32}{15}\ln2+\frac{8}{3}\ln q\bigg)\bigg]\frac{1}{q^2}")
cite("PYP20", 971, r"\nonumber\\ &&+ (1\leftrightarrow2)\bigg\}+")
cite("PYP20", 972, r"\pi\frac{\alpha^3}{m^3}\bigg(-\frac{8}{15}-\frac{2}{3\epsilon}-\frac{4}{15}\ln2+\frac83\ln q\bigg)\,q")
cite("PYP20", 1668, r"H_M &=& \frac{\alpha^2}{m^4}\bigg\{\biggl(-\frac{7q^2}{36}-\frac{q^2}{24\epsilon}")
cite("PYP20", 1671, r"&&+\biggl(-\frac{7}{15}(\vec{P}_1-\vec{P}_2)^2 - \frac{14}{3}\vec{P}_1\cdot\vec{P}_2 -\frac{46}{15}q^2")
cite("PYP20", 1672, r"\biggr)\bigg(-\frac{1}{2\epsilon}+\ln q\bigg)\bigg\}")
cite("PYP20", 1689, r"H_H &=&\frac{\alpha^2}{m^4}\bigg\{")
cite("PYP20", 1691, r"+\frac{1}{\epsilon}\biggl[\frac{1}{6}(\vec{P}_1-\vec{P}_2)^2 - \vec{P}_1\cdot\vec{P}_2 -q^2\biggr]")
cite("PYP20", 1693, r"\frac12\vec{P}_1\cdot\vec{P}_2 + \frac{7}{36}q^2 + \frac{11}{72\epsilon}q^2\biggr)\,\sigma_1\cdot\sigma_2\bigg\}")
cite("PYP20", 1696, r"and there is no three-photon high-energy part.")
cite("PYP20", 1680, r"contribution cannot be derived from the two-photon amplitude.")

EXCH_STRUCTS = ((PmP2, "[(P1-P2)^2]"), (q2, "[q^2]"), (PP, "[P1.P2]"), (PmPq, "[((P1-P2).q)^2/q^2]"),
                (P1qP2q, "[(P1.q)(P2.q)/q^2]"), (sq2, "[sigma1.sigma2 q^2]"), (qabs, "[q]"),
                (B1, "b1 [p2^i,[-Z/r2,p2^j]] d^ij/q^2"), (B2, "b2 [p2^i,[-Z/r2,p2^j]] q^i q^j/q^4"),
                (B3, "b3 [p2^j,-Z/r2] q^j/q^2"))


def exch_explicit_poles(as_printed=False):
    """Explicit 1/eps poles of PYP20's three photon-momentum regions of E_exch.  Units: two-body
    terms alpha^2/m^4, nuclear (three-body) terms alpha^3/m^3, [q] terms with pi alpha^3/m^3 (so the
    coefficient of qabs below includes the pi).  One symbol = the operator + (1<->2).
    Low: H_L (lines 430-446) carries its cutoff and pole only through ln Lambda_eps = 1/eps + ...
    (line 343), so its pole is its ln Lambda_eps coefficient.
    Middle: H_M = H_M^2ph (eq. 2phM, lines 1533-1545) + H_M^3ph (lines 1547-1555).
    High: H_H (lines 1689-1694); "there is no three-photon high-energy part" (line 1696).
    As printed, H_M^3ph's q term has no pi and its nuclear terms have no '+(1<->2)' (for an
    exchange-symmetric state, X alone = half the symbol); as_printed=True keeps both slips.
    Returns (low, middle, high, sum)."""
    low = (-R(2, 5) * PmP2 - R(8, 15) * q2 - R(4, 3) * PP - R(2, 3) * PmPq - R(1, 9) * sq2
           + R(3, 5) * pi * qabs - R(16, 15) * B1 + R(4, 15) * B2 - R(14, 15) * B3)
    two_ph = R(7, 30) * PmP2 + R(7, 3) * PP + R(23, 15) * q2 + R(2, 3) * PmPq - R(1, 24) * sq2
    q_pi = 1 if as_printed else pi
    nuc = R(1, 2) if as_printed else 1
    three_ph = -R(3, 5) * q_pi * qabs + nuc * (R(14, 15) * B3 + R(16, 15) * B1 - R(4, 15) * B2)
    mid = two_ph + three_ph
    high = R(1, 6) * PmP2 - PP - q2 + R(11, 72) * sq2
    return low, sp.expand(mid), high, sp.expand(low + mid + high)


def exch_middle_pieces_poles():
    """Poles of the three-photon pieces of PYP20's middle region as printed: H_1 (lines 672-680)
    and H_{4,3} (lines 964-972), each with pi on its q term and '+(1<->2)' on its nuclear terms.
    Their sum is H_M^3ph's pole part read with pi and (1<->2).  Also the scattering-amplitude form
    of H_M (lines 1668-1673, prefactor alpha^2/m^4): its poles equal those of eq. 2phM except the
    ((P1-P2).q)^2/q^2 term, which that form cannot give (lines 1675-1680)."""
    h1 = R(1, 15) * pi * qabs + R(14, 15) * B3 - R(4, 15) * B1 + R(16, 15) * B2
    h43 = R(4, 3) * B1 - R(4, 3) * B2 - R(2, 3) * pi * qabs
    scat = R(-1, 24) * sq2 - R(1, 2) * (-R(7, 15) * PmP2 - R(14, 3) * PP - R(46, 15) * q2)
    return sp.expand(h1 + h43), sp.expand(scat)


def E_rad_lambda_from_sources():
    """ln(lambda) part of the radiative correction rebuilt from (a) PYP21r LEtot2 (lines
    1050-1072), the k > Lambda low-energy part, whose cutoff enters only through
    ln Lambda_eps = 1/eps + 2 ln[alpha^-2] - 2 ln(2 lambda) (PYP20 line 343; PYP21r uses the same
    symbol), so d/d ln(lambda) = -2 x (coefficient of ln Lambda_eps); and (b) PYP21r Eseco:tot
    (lines 644-670), whose ln(lambda) coefficient is -2/(3 pi) times its bracket.
    In (a), delta^d(r1) [Z/r1]_eps = 0 in dimensional regularization (PYP21r line 585), so
    pi Z delta(r1) (E0 - V - p2^2/2) -> pi Z delta(r1) (E0 + (Z - 1)/r2 - p2^2/2)."""
    part_a = -2 * letot2_lnLambda_coefficient()
    bracket = (SO + 2 * E4ir - 4 * E0E4
               + brace((2 * dE + dir_) + W2Zr1 + 2 * WZ2r12 - Y1 - R(1, 2) * p1Zp2
                       - R(1, 4) * Z2r14 - 2 * dr2 + p1Zrp2))
    part_b = -R(2, 3) / pi * bracket
    return sp.expand(part_a + part_b)


# --- Fourier transforms (d = 3) and the Schroedinger-equation rewrite -------------------------
cite("PYP20", 1799, r"\int\frac{d^dq}{(2\pi)^d}\,q^m\,e^{i\vec{q}\cdot\vec{r}} &=&")
cite("PYP20", 1706, r"\biggl\langle \frac{1}{4}\bigl[p_1^2+p_2^2\,,\,\bigl[p_1^2+p_2^2\,,\,f(\vec r)\bigr]\bigr]\biggr\rangle =")
cite("PYP20", 1708, r"-\bigl\langle\bigl[V\,,\,\vec p_1\bigr]\,\bigl[\vec p_1\,,\,f(\vec r)\bigr]\bigr\rangle +")
cite("PYP20", 1744, r"\vec{q} = \vec p_1{}' -\vec p_1")
cite("PYP20", 1749, r"&=&q^2+4\, \vec p\cdot\vec p \,{}'\,,")

X1_, Y1_, Z1_, X2_, Y2_, Z2_ = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1V = sp.Matrix([X1_, Y1_, Z1_])
R2V = sp.Matrix([X2_, Y2_, Z2_])
RV = R1V - R2V


def _norm(v):
    return sp.sqrt(v.dot(v))


def ft_power(m, d=3):
    """int d^d q/(2 pi)^d q^m e^{i q.r} = c(m) / r^(d+m) (standard; PYP20 line 1799 at d = 3).
    Returns c(m)."""
    m = sp.nsimplify(m)
    return sp.simplify(2**m * sp.gamma((d + m) / 2) / (pi**sp.Rational(d, 2) * sp.gamma(-m / 2)))


def grad(f, which):
    vs = (X1_, Y1_, Z1_) if which == 1 else (X2_, Y2_, Z2_)
    return sp.Matrix([sp.diff(f, v) for v in vs])


def schroedinger_rewrite_PmPq():
    """[((P1 - P2).q)^2 / q^2] -> coordinate space.  [((P1-P2).q)^2 g(q)] equals
    <(1/4)[p1^2+p2^2,[p1^2+p2^2, G(r)]]> = -<[V,p1].[p1,G]> + (1<->2) = -<grad1 V . grad1 G>
    - <grad2 V . grad2 G> (PYP20 lines 1704-1709; [V, p^j] = i d_j V, [p^j, G] = -i d_j G),
    with G(r) = FT[1/q^2] = c(-2)/r.  V = -Z/r1 - Z/r2 + 1/r.  Checked exactly at POINTS against
    (Zr1r - 2/r^4)/(4 pi), where Zr1r = Z r1.r/(r1^3 r^3) - Z r2.r/(r2^3 r^3) (symmetrized)."""
    r1, r2, r = _norm(R1V), _norm(R2V), _norm(RV)
    V = -Z / r1 - Z / r2 + 1 / r
    G = ft_power(-2) / r
    expr = -(grad(V, 1).dot(grad(G, 1))) - (grad(V, 2).dot(grad(G, 2)))
    cand = (Z * R1V.dot(RV) / (r1**3 * r**3) - Z * R2V.dot(RV) / (r2**3 * r**3)) / (4 * pi) - 2 / (4 * pi * r**4)
    ok = all(_at(expr - cand, pt) == 0 for pt in POINTS)
    return ok, (Zr1r - 2 * r4) / (4 * pi)


def fourier_b12():
    """[p1^i,[Z/r1,p1^j]] K^ij(q) with K = (-4 d^ij + q^i q^j/q^2)/q^2, + (1<->2).
    [p^i,[V,p^j]] = d_i d_j V.  d_i d_j (1/r1) = (regular part) - (4 pi/3) d^ij delta^3(r1)
    (standard distributional identity; the regular part is SymPy's derivative away from r1 = 0).
    FT[d^ij/q^2] = d^ij c(-2)/r; FT[q^i q^j/q^4] = -d_i d_j FT[1/q^4], FT[1/q^4] = c(-4) r.
    Returns (a, b) with b12 = a * Z delta^3(r1)/r2 + b * T: b from the regular part (exact at
    POINTS, must be the same at each), a from the trace of K at r1 = 0 (r -> r2)."""
    r1, r = _norm(R1V), _norm(RV)
    c2, c4 = ft_power(-2), ft_power(-4)
    xs = (X1_, Y1_, Z1_)
    Kij = [[(-4 * c2 * (1 if i == j else 0) / r) - sp.diff(c4 * r, xs[i], xs[j]) for j in range(3)] for i in range(3)]
    reg = [[sp.diff(Z / r1, xs[i], xs[j]) for j in range(3)] for i in range(3)]
    regular = sum(reg[i][j] * Kij[i][j] for i in range(3) for j in range(3))
    Texpr = sum(Z * ((1 if i == j else 0) / r1**3 - 3 * R1V[i] * R1V[j] / r1**5) * RV[i] * RV[j] / r**3
                for i in range(3) for j in range(3))
    bs = {sp.nsimplify(_at(regular, pt) / _at(Texpr, pt)) for pt in POINTS}
    trace = sum(Kij[i][i] for i in range(3))
    ts = {sp.nsimplify(_at(trace * r, pt)) for pt in POINTS}
    assert len(bs) == 1 and len(ts) == 1, (bs, ts)
    b = bs.pop()
    a = sp.nsimplify(-R(4, 3) * pi * ts.pop())
    return a, b


def fourier_b3():
    """PYP20's [p2^j, -Z/r2] q^j/q^2 + (1<->2).  [p2^j, f] = -i d_{2j} f; FT[q^j/q^2] = -i d_j
    (c(-2)/r) with r = r1 - r2 (q = p1' - p1 is the momentum given to electron 1, PYP20 line
    1748).  Returns its value in units of the symmetrized Zr1r (exact at POINTS)."""
    r2n, r = _norm(R2V), _norm(RV)
    xs = (X1_, Y1_, Z1_)
    pf = [-sp.I * sp.diff(-Z / r2n, v) for v in (X2_, Y2_, Z2_)]
    ftq = [-sp.I * sp.diff(ft_power(-2) / r, xs[j]) for j in range(3)]
    term = sum(pf[j] * ftq[j] for j in range(3))
    unit = -Z * R2V.dot(RV) / (r2n**3 * r**3)   # the (1<->2) image of Z r1.r/(r1^3 r^3)
    vals = {sp.nsimplify(_at(term, pt) / _at(unit, pt)) for pt in POINTS}
    assert len(vals) == 1, vals
    return vals.pop()


def triplet_PmP2():
    """(P1 - P2)^2 = q^2 + 4 p.p' (PYP20 line 1754).  On a triplet state (psi(r=0) = 0,
    psi ~ r.A(R) near r = 0): <q^2> = <-lap delta^3(r)> = -2 <p delta^3(r) p>, and <p.p'> =
    <p delta^3(r) p>.  So <(P1 - P2)^2> = 2 <p delta(r) p>.  Checked on psi = (r.A) f(R)."""
    ax, ay, az = sp.symbols("a_x a_y a_z", real=True)
    x, y, z = sp.symbols("x y z", real=True)
    psi = ax * x + ay * y + az * z            # near r = 0, R-dependence factored out
    lap = sum(sp.diff(psi**2, v, 2) for v in (x, y, z))
    q2_val = -lap.subs({x: 0, y: 0, z: 0})    # <-lap delta> = -lap|psi|^2 at 0
    pdp_val = sum(sp.diff(psi, v)**2 for v in (x, y, z)).subs({x: 0, y: 0, z: 0})
    return sp.simplify(q2_val / pdp_val), sp.simplify((q2_val + 4 * pdp_val) / pdp_val)


def to_coordinate(expr):
    """Map the momentum-space structures to coordinate space (triplet states)."""
    ok, pmpq = schroedinger_rewrite_PmPq()
    assert ok
    a, b = fourier_b12()
    b3 = fourier_b3()
    q2_over_pdp, pmp2_over_pdp = triplet_PmP2()
    rep = {
        qabs: ft_power(1) * r4,
        PmPq: pmpq,
        B12: a / pi * dr2 + b * T,      # Z delta(r1)/r2 = (1/pi) * (pi Z delta(r1)/r2)
        B3: b3 * Zr1r,
        PmP2: pmp2_over_pdp * pdp,
        q2: q2_over_pdp * pdp,
    }
    return sp.expand(expr.subs(rep))


# --- PYP20's E_exch ln(2 lambda) coefficients (momentum-space total, lines 1712-1736) ---------
cite("PYP20", 1716, r"-\frac29q^2\ln[\alpha^{-2}]+\frac29q^2\ln(2\lambda)+\frac{1}{12}q^2\ln q \biggr)")
cite("PYP20", 1719, r"+\frac{4}{5}\ln(2\lambda)-\frac{7}{15}\ln q\bigg)(\vec P_1-\vec P_2)^2")
cite("PYP20", 1721, r"+\frac{16}{15}\ln(2\lambda)-\frac{46}{15}\ln q\bigg)q^2")
cite("PYP20", 1723, r"+\frac{8}{3}\ln(2\lambda)-\frac{14}{3}\ln q\bigg)\vec P_1\cdot\vec P_2")
cite("PYP20", 1726, r"-\frac{8}{15}\ln(2\lambda)+\frac{4}{5}\ln2+\frac{8}{15}\ln q\bigg)\,q")
cite("PYP20", 1729, r"+\frac{8}{15}\ln(2\lambda)-\frac85\ln2-\frac{8}{15}\ln q\bigg)\frac{q^j}{q^2}")
cite("PYP20", 1730, r"+\bigg[\bigg[p_2^i,-\frac{Z}{r_2}\bigg],p_2^j\bigg]\bigg[\delta^{ij}")
cite("PYP20", 1732, r"+\frac{32}{15}\ln(2\lambda)-\frac{32}{15}\ln q\bigg)")
cite("PYP20", 1734, r"-\frac{8}{15}\ln(2\lambda)+\frac{8}{15}\ln q\bigg)\bigg]\frac{1}{q^2}|\phi\rangle")
cite("PYP20", 1714, r"\begin{eqnarray} H_{\rm exch}^{(7)} &=& \frac{\alpha^2}{m^4}\bigg\{\,\sigma_1\cdot\sigma_2")


def E_exch_lambda_PYP20():
    """ln(lambda) coefficient (= ln(2 lambda) coefficient) of PYP20's momentum-space total.
    The b1/b2 structure [[p2^i,-Z/r2],p2^j][d^ij (32/15) + q^i q^j/q^2 (-8/15)]/q^2 equals
    -[p,[Z/r,p]] (...) = (8/15) [p,[Z/r,p]] (-4 d^ij + q^i q^j/q^2)/q^2, i.e. (8/15) B12, because
    [[p^i,V],p^j] = [p^i,[V,p^j]] = d_i d_j V.  The sigma1.sigma2 factor is kept as printed
    (PYP20 line 1757: sigma1.sigma2 = 2 vec-sigma1.vec-sigma2 in d = 3)."""
    return sp.expand(R(2, 9) * sq2 + R(4, 5) * PmP2 + R(16, 15) * q2 + R(8, 3) * PP
                     - R(8, 15) * pi * qabs + R(8, 15) * B3 + R(8, 15) * B12)


cite("PYP20", 1718, r"+\bigg(-\frac{527}{450}-\frac{4}{5}\ln[\alpha^{-2}]")
cite("PYP20", 1720, r"&&+\bigg(-\frac{151}{450}-\frac{16}{15}\ln[\alpha^{-2}]")
cite("PYP20", 1722, r"&&+\bigg(-\frac{109}{45}-\frac{8}{3}\ln[\alpha^{-2}]")
cite("PYP20", 1725, r"&&+ \frac{\pi\alpha^3}{m^3}\bigg(-\frac{161}{225}+\frac{8}{15}\ln[\alpha^{-2}]")
cite("PYP20", 1728, r"-\frac{8}{15}\ln[\alpha^{-2}]")
cite("PYP20", 1731, r"\bigg(-\frac{436}{225}-\frac{32}{15}\ln[\alpha^{-2}]")
cite("PYP20", 1733, r"+\frac{q^i q^j}{q^2}\bigg(-\frac{236}{225}+\frac{8}{15}\ln[\alpha^{-2}]")


def exch_total_cutoff_pairing():
    """One cutoff normalization in PYP20's momentum-space total (lines 1714-1736): for each
    structure, the coefficients of ln[alpha^-2] and ln(2 lambda) as printed.  With
    Lambda = m alpha^2 lambda (PYP20 line 286, as fixed by the erratum) the k > Lambda parts
    depend on lambda only through ln[alpha^-2] - ln(2 lambda) = -ln(2 Lambda/m), so each pair
    must sum to 0.  Returns (dict structure -> (ln alpha^-2 coeff, ln 2lambda coeff), and the
    ln(2 lambda) part rebuilt in the B12 basis minus E_exch_lambda_PYP20(), which must be 0)."""
    pairs = {sq2: (-R(2, 9), R(2, 9)), PmP2: (-R(4, 5), R(4, 5)), q2: (-R(16, 15), R(16, 15)),
             PP: (-R(8, 3), R(8, 3)), qabs: (R(8, 15) * pi, -R(8, 15) * pi),
             B3: (-R(8, 15), R(8, 15)), B1: (-R(32, 15), R(32, 15)), B2: (R(8, 15), -R(8, 15))}
    Xd, Xq = sp.symbols("Xd Xq")   # B1 = -[p,[Z/r,p]] d/q^2 = -Xd, B2 = -Xq, B12 = -4 Xd + Xq
    lam_part = sum(v[1] * k for k, v in pairs.items())
    diff = sp.expand(lam_part.subs({B1: -Xd, B2: -Xq})
                     - E_exch_lambda_PYP20().subs(B12, -4 * Xd + Xq))
    return pairs, diff


NAMES = [
    (SO, "<H_R' G' H_R> (second order)"), (E0E4, "E0 E^(4)"), (E4ir, "E^(4) <1/r>"),
    (dE, "pi Z delta(r1) E0"), (dr2, "pi Z delta(r1)/r2"), (dp22, "pi Z delta(r1) p2^2"),
    (dir_, "pi Z delta(r1) <1/r>"), (p1dp1, "p1 pi Z delta(r1) p1"), (Z2r14, "Z^2/r1^4"),
    (Z3r13, "Z^3/r1^3"), (W2Zr1, "W^2 Z/r1 (W = E0 + Z/r2 - 1/r)"), (WZ2r12, "W Z^2/r1^2"),
    (p22Z2, "p2^2 Z^2/r1^2"), (p1Z2p1, "p1 Z^2/r1^2 p1"), (p1Zp2, "p1^2 (Z/r1) p2^2"),
    (p1Zrp2, "p1^i Z/(r1 r)(d^ij + r^i r^j/r^2) p2^j"), (Zr1r, "Z r1.r/(r1^3 r^3)"),
    (T, "Z (d^ij/r1^3 - 3 r1^i r1^j/r1^5) r^i r^j/r^3"), (pdp, "p delta^3(r) p"), (r4, "1/r^4"),
    (PP, "[P1.P2] (momentum space)"), (sq2, "[sigma1.sigma2 q^2] (momentum space)"),
]


def lambda_table():
    """ln(lambda) coefficient of every operator, part by part (coordinate space, triplet rules,
    pure electron-nucleus delta terms dropped), before the Z^2/r1^4 identity.  Rows: operators;
    columns: E_L (YPP18), E_SE (PYP21r LEtot2 + Eseco:tot), E_exch (PYP20), identity, sum."""
    parts = {
        "E_L": drop_pure_delta(E_bethe_lambda_from_YPP18()),
        "E_SE": to_coordinate(E_rad_lambda_from_sources()),
        "E_exch": to_coordinate(E_exch_lambda_PYP20()),
    }
    total = sp.expand(sum(parts.values()))
    ident = sp.expand(apply_Z2r14_identity(total) - total)   # what the identity adds
    rows = []
    for sym, name in NAMES:
        cs = [sp.nsimplify(parts[k].coeff(sym)) for k in ("E_L", "E_SE", "E_exch")]
        idc = ident.coeff(sym)
        rows.append((name, *cs, idc, sp.simplify(sum(cs) + idc)))
    syms = [sym for sym, _ in NAMES]
    leftover = {k: sp.expand(v - sum(v.coeff(x) * x for x in syms)) for k, v in parts.items()}
    return rows, leftover


# ============================================================================================
def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args(argv)
    out = []
    w = out.append
    w("C1 part 1: lambda and 1/eps bookkeeping (E_L of YPP18; E_SE of PYP21r; E_exch of PYP20)")
    w("No finite value of E^(7) is computed or compared.  Exact SymPy arithmetic throughout.")
    w("")
    if args.sources:
        found, total, missing = check_provenance(args.sources)
        w(f"[provenance] {found} of {total} cited LaTeX fragments found on their cited lines")
        for m in missing:
            w(f"   MISSING {m}")
        for key, rel in FILES.items():
            with open(os.path.join(args.sources, rel), "rb") as fh:
                w(f"   {key}: {rel} sha256 {hashlib.sha256(fh.read()).hexdigest()}")
        w(f"   E_VP: lines with lambda or Lambda in PYP21r 2041-2330 (vacuum polarization): {vp_has_no_cutoff(args.sources)}")
        w("")

    ok, got = check_subtraction_bracket()
    w("[1] YPP18 subtraction: integral of the asymptotic form, theta(k-1) on C and D terms")
    w(f"    dropped terms = {got}")
    w(f"    equals YPP18's bracket (lines 247, 287, 343) at K: {ok}")
    w("    So E_L drops lambda^3 (G3), lambda^2 (F3), lambda (A_i), sqrt(lambda) (B_i),")
    w("    ln^2(lambda) (C_i/2) and ln(lambda) (D_i), with pref 2/(3pi), 4/(3pi), 2/(3pi).")
    w("")

    w("[2] YPP18 1/eps: low- plus high-energy parts of D1, D2, D3 (per electron, unit Z^3<pi delta(r1)>/eps)")
    for name, v in check_poles().items():
        w(f"    {name}: low {v['low']}, high {v['high']}, sum {v['sum']};  C = {v['C']}, -2*high = {v['-2*high']}")
    h = d3_three_halves_hypothesis()
    w("    D3 with the printed D3^H (line 1094) times 3/2:")
    w(f"       pole sum {h['pole_sum_with_3/2']};  C3 = {h['C3_vs_-2aH_with_3/2'][0]} vs -2*a_H = {h['C3_vs_-2aH_with_3/2'][1]}")
    w(f"       final D3 delta coefficient minus (D3^L + D3^H): as printed {h['final_minus_parts_as_printed']},"
      f" with 3/2: {h['final_minus_parts_with_3/2']}")
    w("")

    c = ln2_lambda_coefficient()
    w("[3] ln^2(lambda): sum_i pref_i C_i/2 (YPP18 lines 720, 834, 1088)")
    w(f"    = {sp.simplify(c)} x Z^3 <pi[delta(r1)+delta(r2)]>;  hydrogenic 1S: {hydrogen_ln2_check()} x Z^6/pi")
    tot, dl = hydrogen_full_lambda_cancellation()
    w(f"    He+ (general Z): d/dlambda [E_L(PYP21 l.683) + F_H(PYP21r annals)] with Lambda = alpha^2 lambda = {dl}")
    w(f"    He+ (PYP21 l.679-685 only): d/dln(Lambda) [E_SE(He+) + E_L(He+)] = {he_plus_PYP21_cutoff_independence()}")
    w("")

    w("[4] ln(lambda), non-delta operators")
    eb_ypp = E_bethe_lambda_from_YPP18()
    eb_pyp = E_bethe_lambda_PYP21r()
    diff = drop_pure_delta(eb_ypp - eb_pyp)
    w(f"    tensor identity (YPP18 D2 first term = -T/4): {tensor_identity_D2()}")
    w(f"    (2/3pi)(D1 + 2 D2 + D3) [YPP18] - E_Bethe^lambda [PYP21r l.2668-2690], pure delta dropped: {diff}")
    pure = sp.expand(eb_ypp).coeff(dpure)
    printed_pure = Z**2 * (R(-12, 5) + R(10, 3) * ln2) / pi
    w(f"    pure-delta part of (2/3pi)(D1+2D2+D3) minus PYP21r l.2726 [Z^2(-12/5 + 10/3 ln 2)/pi]: "
      f"{sp.simplify(sp.expand_log(pure - printed_pure, force=True))}")
    s = apply_Z2r14_identity(E_lambda_sum_PYP21r() + eb_pyp)
    w(f"    E^lambda + E_Bethe^lambda [PYP21r], with Z^2/r1^4 identity (l.2697, delta dropped): {s}")
    s2 = apply_Z2r14_identity(E_lambda_sum_PYP21r() + drop_pure_delta(eb_ypp))
    w(f"    E^lambda [PYP21r] + (2/3pi)(D1+2D2+D3) [YPP18], same identity: {s2}")
    w("")

    w("[5] radiative ln(lambda) part traced to its sources (PYP21r LEtot2 and Eseco:tot)")
    d_src = to_coordinate(E_rad_lambda_from_sources() - E_rad_lambda_D1())
    w(f"    [LEtot2 + Eseco:tot] - D1, after the Schroedinger rewrite and Fourier transforms: {d_src}")
    w("")

    w("[6] exchange ln(lambda) part: PYP20 (lines 1712-1736) against PYP21r (lines 2615-2631)")
    a, b = fourier_b12()
    ok, pmpq = schroedinger_rewrite_PmPq()
    w(f"    Fourier: [q] -> {ft_power(1)} /r^4;  [((P1-P2).q)^2/q^2] -> {pmpq} (rewrite check {ok})")
    w(f"    B12 -> {a} Z delta(r1)/r2 + {b} T;  PYP20 b3 -> {fourier_b3()} x Zr1r;  triplet (q^2, (P1-P2)^2) -> {triplet_PmP2()} x p.delta.p")
    dmom = sp.expand(E_exch_lambda_PYP20() - E_exch_lambda_PYP21r())
    w(f"    momentum-space difference PYP20 - PYP21r: {dmom}")
    w(f"    ... in coordinate space: {to_coordinate(dmom)}")
    w("")

    w("[7] E_rad^lambda + E_exch^lambda = E^lambda (PYP21r), coordinate space")
    lhs = to_coordinate(E_rad_lambda_D1() + E_exch_lambda_PYP21r())
    w(f"    momentum-space terms that cancel pairwise: P1.P2, q^2, sigma q^2, ((P1-P2).q)^2/q^2: "
      f"{[sp.expand(E_rad_lambda_D1() + E_exch_lambda_PYP21r()).coeff(x) for x in (PP, q2, sq2, PmPq)]}")
    w(f"    [D1 + E_exch^lambda] - E^lambda: {sp.expand(lhs - E_lambda_sum_PYP21r())}")
    full = apply_Z2r14_identity(to_coordinate(E_rad_lambda_from_sources() + E_exch_lambda_PYP20())
                                + drop_pure_delta(eb_ypp))
    w("")
    w("[8] end to end: LEtot2 + Eseco:tot (PYP21r) + PYP20 momentum-space total + (2/3pi)(D1+2D2+D3) (YPP18)")
    w(f"    ln(lambda) coefficient, pure delta dropped, Z^2/r1^4 identity applied: {drop_pure_delta(full)}")
    w("")
    lo, mi, hi, tot = se_explicit_poles()
    w("[10] 1/eps inside E_SE: explicit poles of E_L^Lambda (LEtot2), E_M (eq. EM), E_H (eq. EH), PYP21r")
    for sym, name in ((Z2r14, "[Z^2/r1^4]_eps"), (Zr1r, "[Z r1/r1^3].[r/r^3]"), (p1dp1, "p1 pi Z delta p1"),
                      (dE, "pi Z delta(r1) E0"), (dr2, "pi Z delta(r1)/r2"), (dp22, "pi Z delta(r1) p2^2"),
                      (qabs, "[q]"), (PP, "[P1.P2]"), (q2, "[q^2]"), (sq2, "[sigma1.sigma2 q^2]")):
        w(f"    {name}: low {sp.factor(lo.coeff(sym))}, middle {sp.factor(mi.coeff(sym))}, high {sp.factor(hi.coeff(sym))}")
    w(f"    sum of explicit poles: {tot}")
    w("")
    w("[11] 1/eps inside E_exch: explicit poles of H_L, H_M = H_M^2ph + H_M^3ph, H_H, PYP20")
    lo, mi, hi, tot = exch_explicit_poles()
    for sym, name in EXCH_STRUCTS:
        w(f"    {name}: low {sp.factor(lo.coeff(sym))}, middle {sp.factor(mi.coeff(sym))}, high {sp.factor(hi.coeff(sym))}")
    w(f"    sum of explicit poles: {tot}")
    w(f"    as printed (H_M^3ph without pi on q, without (1<->2)): sum {exch_explicit_poles(as_printed=True)[3]}")
    h3, scat = exch_middle_pieces_poles()
    three_ph = sp.expand(exch_explicit_poles()[1] - (R(7, 30) * PmP2 + R(7, 3) * PP + R(23, 15) * q2
                                                     + R(2, 3) * PmPq - R(1, 24) * sq2))
    w(f"    H_1 + H_43 poles minus H_M^3ph poles (read with pi and (1<->2)): {sp.expand(h3 - three_ph)}")
    w(f"    scattering-amplitude H_M poles minus eq. 2phM poles: {sp.expand(scat - (exch_explicit_poles()[1] - three_ph))}")
    w("    prefactor of eq. 2phM as printed: alpha^2/m^3 (line 1534); H_L, H_H, the scattering-amplitude H_M: alpha^2/m^4")
    w("")
    w("[12] one cutoff normalization in PYP20's total: coefficient of ln[alpha^-2] + coefficient of ln(2 lambda)")
    pairs, diff = exch_total_cutoff_pairing()
    names = dict(EXCH_STRUCTS)
    for sym, (ca, cl) in pairs.items():
        w(f"    {names[sym]}: ln[alpha^-2] {ca}, ln(2 lambda) {cl}, sum {sp.simplify(ca + cl)}")
    w(f"    ln(2 lambda) part minus the one used in [6]-[9]: {diff}")
    w("    PYP21r: Eseco:tot has 2/3 ln(alpha^-2) - 2/3 ln(2 lambda) (line 649); LEtot2 and PYP20's H_L enter through ln Lambda_eps (lines 432, 343)")
    w("")
    w("[9] table: ln(lambda) coefficient per operator and part (pure electron-nucleus delta dropped)")
    w("    | operator | E_L (YPP18) | E_SE (PYP21r) | E_exch (PYP20) | Z^2/r1^4 identity | sum |")
    w("    |---|---|---|---|---|---|")
    rows, leftover = lambda_table()
    for row in rows:
        w("    | " + " | ".join(str(x) for x in row) + " |")
    w(f"    terms outside the table: {leftover}")
    text = "\n".join(out)
    print(text)
    return text


if __name__ == "__main__":
    main()
