"""C1, part 2: the 1/epsilon poles hidden inside d-dimensional operators, and the poles of the
second-order and vacuum-polarization parts of E^(7).

Task C1 in helium/TASKS.md (setup).  Part 1 (c1_lambda.py) checked every ln(lambda) term and
every explicit 1/eps pole of the three photon-momentum regions.  This script covers what part 1
left open (REPORT.md section 6, items 1 and 2):

  [E1] The regulator of the second-order term.  PYP21r writes H'^(5)_SE with the prefactor
       (I_eps - 1/(6 eps)) (line 479).  The closed form of I_eps (line 426) is expanded in
       eps = (3 - d)/2: its pole must be exactly 1/(6 eps), and its ln(alpha) and ln(lambda)
       terms must be those of (1/6) ln(Lambda_eps) (lines 428, 432).
  [E2] Hidden poles of the d-dimensional singular operators [Z/r]^3_eps and
       [Z^2/r^4]_eps = [grad(Z/r)]^2_eps, derived in d = 3 - 2 eps from the d-dimensional Coulomb
       potential (PYP20's master formula, line 1799) and the d-dimensional cusp of the wave
       function at the nucleus.  Compared with YPP18 line 759 (the pole of [Z^3/r^3]_eps, used
       as an input in part 1) and with PYP21r's identity at lines 635-641.
  [E3] The second-order part: the coefficient of [Z^2/r1^4]_eps that X2 + X3 leave after the
       identity (lines 605, 624-628, 635-636) must be the -1/4 printed in Eseco:tot (line 661)
       and in the vacuum-polarization analogue (line 2124).
  [E4] Vacuum polarization: PYP21r keeps its electron-nucleus delta terms, so its poles can be
       checked: E_sec^en (lines 2117, 2122) against E_H2 (line 2175); E_H1, H_L^en and the
       electron-electron part carry none.  The pole at line 2122 is the hidden pole of
       -(1/4)[Z^2/r1^4]_eps, and the ln(alpha) next to it (line 2188) is paired with it as in
       ln(Lambda_eps).
  [E5] An inventory, made mechanically from the LaTeX, of every [...]_eps operator in PYP21r
       (lines 353-2340) and PYP20, with a classification: finite in d = 3, or a pole that is a
       pure electron-nucleus delta Z^3 delta^3(r_a).  The classification of the radial
       operators is computed ([E2]); that of the two-body and mixed operators is by power
       counting (stated, judgment).

No finite value of E^(7) is computed or compared: every coefficient checked here multiplies
1/eps, ln(alpha) or ln(lambda), or is the coefficient of a d-dimensional operator whose pole is
being tracked.

Units: atomic units with alpha^7 m pulled out, as in the papers' final formulas.  A pole "P" in
[E2]-[E4] means P * Z^3 <pi delta^d(r_a)> / eps per electron a.

Usage: python helium/checks/c1/c1_eps.py [--sources DIR] > helium/checks/c1/c1_eps_output.txt
(DIR as for c1_lambda.py: ypp18/, pyp20/, pyp21r/, pyp21/ with the arXiv LaTeX sources.)
"""
import argparse
import collections
import importlib.util
import os
import re
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("c1_lambda", os.path.join(HERE, "c1_lambda.py"))
c1 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c1)

FILES = c1.FILES
R = sp.Rational
pi = sp.pi
eps = sp.Symbol("epsilon", positive=True)
Z, r, rho0, Rcut = sp.symbols("Z r rho0 R", positive=True)
alpha, lam = sp.symbols("alpha lambda", positive=True)

CITES = []


def cite(key, line, fragment):
    CITES.append((key, line, fragment))


def check_provenance(srcdir):
    """Every cited line must contain its fragment (spaces ignored).  Returns (found, total, missing)."""
    texts = {}
    for key, rel in FILES.items():
        with open(os.path.join(srcdir, rel), encoding="utf-8", errors="replace") as fh:
            texts[key] = fh.read().split("\n")
    found, missing = 0, []
    for key, line, frag in CITES:
        if frag.replace(" ", "") in texts[key][line - 1].replace(" ", ""):
            found += 1
        else:
            missing.append((key, line, frag))
    return found, len(CITES), missing


# --------------------------------------------------------------------------------------------
# [E1] I_eps (PYP21r lines 424-432) and the second-order prefactor (line 479, line 649)
# --------------------------------------------------------------------------------------------
cite("PYP21r", 426, r"-\frac{2^{-d} (d-1) \pi ^{2-\frac{d}{2}} \left[\alpha^2\lambda\right]^{d-3}}{(d-3) \Gamma")
cite("PYP21r", 427, r"\left(\frac{d}{2}+1\right)}")
cite("PYP21r", 428, r"\frac16\ln\Lambda_\epsilon + O(\epsilon)")
cite("PYP21r", 432, r"\ln{\Lambda_{\epsilon}} = \frac{1}{\epsilon}+2\ln(\alpha^{-2})-2\ln(2\lambda)")
cite("PYP21r", 479, r"\frac{\alpha}{\pi }\bigg(\mathcal{I}_\epsilon-\frac{1}{6\epsilon}\bigg)")
cite("PYP21r", 483, r"\frac13\ln(\alpha^{-2})-\frac13\ln(2\lambda)")
cite("PYP21r", 649, r"\frac23\ln(\alpha^{-2})-\frac23\ln(2\lambda)")
cite("PYP20", 341, r"where")
cite("PYP20", 343, r"\ln{\Lambda_\epsilon} &=& \frac{1}{\epsilon}+2\ln[\alpha^{-2}]-2\ln(2\lambda)")


def I_eps_expansion(divide_loop_factor=True):
    """Laurent expansion of PYP21r's closed form of I_eps (line 426) in eps, d = 3 - 2 eps.
    With divide_loop_factor, the factor (4 pi)^eps Gamma(1 + eps) is divided out once (the
    convention A2 row SE16 reads from PYP20 lines 341-342); the pole and the ln(alpha),
    ln(lambda) coefficients do not depend on that choice (the factor is 1 + O(eps)).
    Returns (pole coefficient, coefficient of ln(alpha), coefficient of ln(lambda)) of the
    eps^-1 and eps^0 terms; the eps^0 constant is not returned (a finite value, not compared)."""
    d = 3 - 2 * eps
    la, ll = sp.symbols("La Ll")   # stand-ins for ln(alpha), ln(lambda)
    I = (-(2 ** (-d)) * (d - 1) * pi ** (2 - d / 2) * sp.exp((d - 3) * (2 * la + ll))
         / ((d - 3) * sp.gamma(d / 2 + 1)))
    if divide_loop_factor:
        I = I / ((4 * pi) ** eps * sp.gamma(1 + eps))
    ser = sp.series(I, eps, 0, 1).removeO()
    ser = sp.expand(ser)
    pole = sp.simplify(ser.coeff(eps, -1))
    fin = ser.coeff(eps, 0)
    return pole, sp.simplify(sp.diff(fin, la)), sp.simplify(sp.diff(fin, ll))


def lnLambda_eps_target():
    """(1/6) ln(Lambda_eps) = (1/6)(1/eps + 2 ln(alpha^-2) - 2 ln(2 lambda)) (lines 428, 432):
    pole 1/6, ln(alpha) coefficient -2/3, ln(lambda) coefficient -1/3."""
    return R(1, 6), R(1, 6) * 2 * (-2), R(1, 6) * (-2)


def second_order_prefactor_logs():
    """Eseco:tot (line 649) carries (alpha/pi)[5/9 + (2/3) ln(alpha^-2) - (2/3) ln(2 lambda)],
    which must be 2 (I_eps - 1/(6 eps)) at eps -> 0 (the 2 of E_sec = 2<H^(4) G' H^(5)>, line 511).
    Returns ((ln alpha, ln lambda) coefficients of 2 (I_eps - 1/(6 eps)), the same read from
    line 649) and the pole of I_eps - 1/(6 eps)."""
    pole, ca, cl = I_eps_expansion()
    printed_649 = (R(2, 3) * (-2), R(-2, 3))       # (2/3) ln(alpha^-2) -> -(4/3) ln(alpha)
    return (2 * ca, 2 * cl), printed_649, pole - R(1, 6)


# --------------------------------------------------------------------------------------------
# [E2] Hidden poles of [Z/r]^3_eps and [grad(Z/r)]^2_eps in d = 3 - 2 eps
# --------------------------------------------------------------------------------------------
cite("PYP20", 1799, r"\int\frac{d^dq}{(2\pi)^d}\,q^m\,e^{i\vec{q}\cdot\vec{r}} &=&")
cite("PYP20", 1800, r"\frac{\pi ^{-d/2} 2^m \left(r^2\right)^{\frac{1}{2} (-d-m)} \Gamma")
cite("YPP18", 697, r"Here, $[Z/r_1]_\epsilon$ is the $d$-dimensional form of the Coulomb potential")
cite("YPP18", 699, r"$[(Z/r_1)^3]_\epsilon$ and $[Z^2/r_1^4]_\epsilon$ contain singularities")
cite("YPP18", 757, r"\biggl\langle\biggl[\frac{Z^3}{r_1^3}\biggr]_\epsilon\biggr\rangle = &\ ")
cite("YPP18", 758, r"Z^3\langle\pi\delta^d(r_1)\rangle\,")
cite("YPP18", 759, r"\biggl(\frac{1}{\epsilon}+2\biggr)")
cite("PYP21r", 608, r"where $[(Z\,\alpha)^2/r_1^4]_\epsilon = [\nabla (Z\,\alpha/r_1)]^2_\epsilon$")
cite("PYP21r", 635, r"\left\langle\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon\right\rangle")
cite("PYP21r", 636, r"&=&\left\langle-2 \bigg[\frac{Z\alpha}{r_1}\bigg]^3_\epsilon-2\,Y_1\right\rangle")
cite("YPP18", 730, r"\biggl[\frac{Z^2}{r_1^4}\biggr]_\epsilon = &\ -2\biggl[\frac{Z^3}{r_1^3}\biggr]_\epsilon")
cite("YPP18", 731, r"+ \vec{p}_1 \frac{Z^2}{r_1^2}\,\vec{p}_1 + p_2^2\frac{Z^2}{r_1^2}")
cite("YPP18", 733, r"-2\biggl(E+\frac{Z}{r_2}-\frac{1}{r}\biggr)\frac{Z^2}{r_1^2},")
cite("PYP21r", 641, r"Y_1 = \bigg(E_0+\frac{Z\alpha}{r_2}-\frac{\alpha}{r}-\frac{p_2^2}{2}\bigg)\frac{(Z\alpha)^2}{r_1^2}-\frac12\,\vec p_1\frac{(Z\alpha)^2}{r_1^2}\,\vec p_1")


def coulomb_d():
    """[1/r]_eps = int d^d k/(2 pi)^d e^{ik.r} 4 pi/k^2 = c_d r^(2-d), from the master formula
    (PYP20 line 1799) at m = -2.  Returns (c_d as a function of d, its value at d = 3)."""
    d = sp.Symbol("d", positive=True)
    m = sp.Integer(-2)
    c_d = 4 * pi * pi ** (-d / 2) * sp.Integer(2) ** m * sp.gamma((d + m) / 2) / sp.gamma(-m / 2)
    return d, sp.simplify(c_d), sp.simplify(c_d.subs(d, 3))


def cusp_d():
    """d-dimensional cusp of an s-wave at the nucleus, potential -Z c_d r^(2-d): psi = psi0 (1 +
    a r^(4-d) + ...).  The radial operator -(1/2)(psi'' + (d-1) psi'/r) - Z c_d r^(2-d) psi
    must have no r^(2-d) term.  Returns (a, a at d = 3).  At d = 3 this is Kato's psi'(0) = -Z psi0.
    The other electron's coordinates enter only through psi0 -> psi(0, r2) (the remaining terms of
    H are regular at r1 = 0), so the same holds in helium."""
    d, c_d, _ = coulomb_d()
    a = sp.Symbol("a")
    rr = sp.Symbol("rr", positive=True)
    psi = 1 + a * rr ** (4 - d)
    expr = -R(1, 2) * (sp.diff(psi, rr, 2) + (d - 1) / rr * sp.diff(psi, rr)) - Z * c_d * rr ** (2 - d) * psi
    # expr / rr^(2-d) = [-(1/2) a (4-d)(3-d) - (1/2)(d-1) a (4-d) - Z c_d] - Z c_d a rr^(4-d):
    # the rr-independent bracket is the r^(2-d) coefficient and must vanish.
    lead = sp.expand(sp.powsimp(sp.expand(expr * rr ** (d - 2)), force=True))
    lead0, rest = lead.as_independent(rr)
    assert sp.simplify(rest + Z * c_d * a * rr ** (4 - d)) == 0   # only the higher-order term is left
    sol = sp.solve(sp.Eq(lead0, 0), a)[0]
    return d, sp.simplify(sol), sp.simplify(sol.subs(d, 3))


def hidden_pole(power_of_coulomb=None, grad_squared=False):
    """Pole of <O> near r_a = 0 for O = [Z/r]^n_eps (power_of_coulomb = n) or
    O = [grad(Z/r)]^2_eps (grad_squared), in units of Z^3 pi <delta^d(r_a)> / eps.

    <O> = Omega_d int_0^R dr r^(d-1) O(r) rho(r), with rho(r) = rho0 (1 + 2 a r^(4-d) + ...)
    the angular average of |psi|^2 (terms linear in r with an angular factor average to zero;
    O(r^2) and O(r^(8-2d)) terms cannot give a pole for these operators, see `pole_free_terms`).
    Each term integrates to R^e/e; a pole needs e -> 0 as eps -> 0.  Returns the residue (the
    coefficient of 1/eps) divided by Z^3 pi rho0, and the exponents e of the two density terms."""
    d_, c_d, _ = coulomb_d()
    _, a_c, _ = cusp_d()
    d = 3 - 2 * eps
    c = c_d.subs(d_, d)
    a = a_c.subs(d_, d)
    if grad_squared:
        # [grad(Z/r)]^2 = Z^2 c_d^2 (2-d)^2 r^(2(1-d))
        coef, s = Z ** 2 * c ** 2 * (2 - d) ** 2, -2 * (1 - d)
    else:
        n = power_of_coulomb
        coef, s = Z ** n * c ** n, n * (d - 2)
    omega = 2 * pi ** (d / 2) / sp.gamma(d / 2)
    total = 0
    exps = []
    for dens_coef, e_r in ((1, 0), (2 * a, 4 - d)):
        e = d - s + e_r                       # int_0^R dr r^(d-1-s+e_r) = R^e / e
        exps.append(sp.simplify(e))
        term = omega * coef * rho0 * dens_coef * Rcut ** e / e
        total += term
    residue = sp.limit(sp.simplify(eps * total), eps, 0)
    return sp.simplify(residue / (Z ** 3 * pi * rho0)), exps


def pole_free_terms():
    """Exponents e (pole iff e -> 0) for the density terms that `hidden_pole` leaves out, for
    [Z/r]^3 (s = 3(d-2)) and [grad Z/r]^2 (s = 2(d-1)): O(r^2) terms (e = d - s + 2) and the
    square of the cusp term (e = d - s + 2(4-d)).  None may vanish at eps = 0."""
    d = 3 - 2 * eps
    out = {}
    for name, s in (("[Z/r]^3", 3 * (d - 2)), ("[grad Z/r]^2", 2 * (d - 1))):
        out[name] = [sp.simplify((d - s + e_r).subs(eps, 0)) for e_r in (2, 2 * (4 - d))]
    return out


def identity_poles():
    """PYP21r lines 635-641: <[Z^2/r1^4]_eps> = <-2 [Z/r1]^3_eps - 2 Y1>.  Y1 holds Z^2/r1^2 times
    operators regular at r1 = 0 and p1 Z^2/r1^2 p1 (|grad psi|^2 finite at r1 = 0): radial power
    s = 2 at most, so no pole (checked with the same exponent rule).  Returns (pole of the left
    side, pole of the right side)."""
    lhs, _ = hidden_pole(grad_squared=True)
    cube, _ = hidden_pole(power_of_coulomb=3)
    d = 3 - 2 * eps
    # Y1: Z^2/r1^2 = [Z/r1]^2_eps: s = 2(d-2); density leading term e_r = 0
    e_Y1 = sp.simplify((d - 2 * (d - 2)).subs(eps, 0))
    assert e_Y1 != 0
    rhs = -2 * cube - 2 * 0
    return lhs, rhs, e_Y1


# --------------------------------------------------------------------------------------------
# [E3] Second-order part: coefficient of [Z^2/r1^4]_eps after X2 + X3 and the identity
# --------------------------------------------------------------------------------------------
cite("PYP21r", 605, r"&=&-\frac{1}4\bigg[\frac{(Z\alpha)^2}{r_1^4}+\frac{(Z\alpha)^2}{r_2^4}\bigg]_\epsilon")
cite("PYP21r", 612, r"\bigg\langle\,\frac18(p_1^4+p_2^4)\,Q'")
cite("PYP21r", 624, r"&=&\frac12\bigg[2(E_0-V)^2\bigg[\frac{Z\alpha}{r_1}+\frac{Z\alpha}{r_2}\bigg]_\epsilon")
cite("PYP21r", 625, r"+\bigg\{\bigg[\frac{(Z\alpha)^2}{r^4_1}\bigg]_\epsilon")
cite("PYP21r", 627, r"+(1\leftrightarrow2)\bigg\}")
cite("PYP21r", 661, r"-\frac{1}{4} \bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon")
cite("PYP21r", 2124, r"-\frac{1}{4}\frac{(Z\alpha)^2}{r_1^4}")


def second_order_Z2r14_coefficient():
    """Per electron (symbol X(1) stands for X(1) + X(2) as in part 1).
    X2 (line 605): -1/4 [Z^2/r1^4]_eps.
    X3 (lines 612, 624-627): (1/8)(p1^4 + p2^4) Q' = (1/2)[2 (E0 - V)^2 [Z/r1 + Z/r2]_eps
       + {[Z^2/r1^4]_eps - ... + (1<->2)} - ...]: +1/2 [Z^2/r1^4]_eps and (E0 - V)^2 [Z/r1]_eps once.
    (E0 - V)^2 Z/r1 = (W + Z/r1)^2 Z/r1 contains [Z/r1]^3_eps once (W = E0 + Z/r2 - 1/r regular).
    Identity (lines 635-636): [Z/r1]^3 = -(1/2)[Z^2/r1^4] - Y1.
    Returns the net coefficients (of [Z^2/r1^4]_eps, of [Z/r1]^3_eps) after the identity."""
    Z2r14, Z3r13, Y1 = sp.symbols("Z2r14 Z3r13 Y1")
    X2 = R(-1, 4) * Z2r14
    X3 = R(1, 2) * (2 * Z3r13 + Z2r14)          # the cube from (E0 - V)^2 [Z/r1], and the {..}
    total = sp.expand((X2 + X3).subs(Z3r13, -R(1, 2) * Z2r14 - Y1))
    return total.coeff(Z2r14), total.coeff(Z3r13)


def se_double_poles():
    """1/eps^2 in the first-order part of E_SE: an explicit region pole (part 1, [10]; e.g.
    H12 + H13, PYP21r lines 1640-1642, has -1/(3 eps) on [Z^2/r1^4]_eps) times the hidden pole
    of the same d-dimensional operator.  Only [Z^2/r1^4]_eps has both.  Returns the explicit pole
    coefficients of [Z^2/r1^4]_eps in the low, middle and high regions (part 1's units: symbol
    = X(1) + X(2), alpha^7 m) and the 1/eps^2 coefficient of the sum, in units of Z^3 pi delta."""
    low, mid, high, _ = c1.se_explicit_poles()
    p, _ = hidden_pole(grad_squared=True)
    coefs = [sp.expand(x).coeff(c1.Z2r14) for x in (low, mid, high)]
    return coefs, sp.simplify(sum(coefs) * p)


cite("PYP21r", 1641, r"\frac{11}{48}-\frac{1}{3\epsilon}+\frac14\epsilon\bigg)")
cite("PYP21r", 1642, r"\bigg\{\frac1\pi\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon")


def second_order_hidden_pole():
    """Hidden pole of the second-order part of E_SE, per electron: prefactor 2 (I_eps - 1/(6 eps))
    (finite, [E1]) times -1/4 times the pole of [Z^2/r1^4]_eps ([E2]).  A pure electron-nucleus
    delta term; returns its coefficient at eps -> 0 as an expression in ln(alpha), ln(lambda)
    without the finite constant of I_eps (not compared)."""
    c, _ = second_order_Z2r14_coefficient()
    p, _ = hidden_pole(grad_squared=True)
    return c * p     # times 2 (I_eps - 1/(6 eps)) * Z^3 pi delta / eps


# --------------------------------------------------------------------------------------------
# [E4] Vacuum polarization (PYP21r section from line 2041)
# --------------------------------------------------------------------------------------------
cite("PYP21r", 2098, r"-\frac{13\,\alpha^2}{210 }\vec\nabla^2 Z\,\delta^d(r_1) + (1\leftrightarrow2)")
cite("PYP21r", 2117, r"&=&-\frac{2\alpha}{15\pi}\,\bigg(")
cite("PYP21r", 2122, r"+\frac{(Z\alpha)^2}{2\epsilon}-2(Z\alpha)^2\Big)\,\pi Z\alpha\, \delta^3(r_1)")
cite("PYP21r", 2131, r"+(1\leftrightarrow2)\Big\}\Big\rangle")
cite("PYP21r", 2170, r"E_{H1} = -\frac27\alpha^4\Big< Z^3\delta^3(r_1)+Z^3\delta^3(r_2)\Big>")
cite("PYP21r", 2175, r"E_{H2} = \alpha^4\bigg(-\frac{32}{225}+\frac{1}{15\epsilon}\bigg)\Big< Z^3\delta^3(r_1)+Z^3\delta^3(r_2)\Big>")
cite("PYP21r", 2188, r"+\frac{127}{105}Z^2-2Z^2\ln\alpha\bigg)\,\pi Z \delta^3(r_1)")
cite("PYP21r", 2189, r"-\frac14\frac{Z^2}{r_1^4}")
cite("PYP21r", 2199, r"The term with $\ln\alpha$ comes from rescaling of the operator $(Z\alpha)^2/r_1^4$ into atomic units.")
cite("PYP21r", 2289, r"+\frac{127}{105}Z^2+Z^2\ln\alpha^{-2}\bigg)\,\pi Z \delta^3(r_1)")
cite("PYP21r", 2290, r"-\frac14\frac{Z^2}{r_1^4}")


def vp_poles():
    """Poles of the electron-nucleus vacuum polarization, per electron, in units of
    Z^3 <delta^3(r_a)> / eps (alpha^4 in natural units = alpha^7 m overall):
      E_sec^en: prefactor -2/(15 pi) (line 2117) times (Z^2/(2 eps)) pi Z delta (line 2122);
      E_H1 (line 2170): none;  E_H2 (line 2175): +1/15;  H_L^en (line 2098): none.
    Returns a dict and the sum."""
    sec = R(-2, 15) / pi * R(1, 2) * pi
    parts = {"E_sec^en (2117 x 2122)": sp.nsimplify(sec), "E_H1 (2170)": 0,
             "E_H2 (2175)": R(1, 15), "H_L^en (2098)": 0}
    return parts, sp.nsimplify(sum(parts.values()))


def vp_pole_is_hidden_pole():
    """The pole at line 2122, (Z^2/(2 eps)) pi Z delta = (1/2) Z^3 pi delta / eps inside the
    bracket, against -1/4 (line 2124, the coefficient of (Z alpha)^2/r1^4) times the hidden pole
    of [Z^2/r1^4]_eps ([E2]).  Returns (printed, derived)."""
    p, _ = hidden_pole(grad_squared=True)
    return R(1, 2), R(-1, 4) * p


def vp_ln_alpha_partner():
    """The ln(alpha) next to the pole.  PYP21r's appendix definition of <1/r^4> (lines 2759-2760)
    contains f'(0)(gamma + ln a), with f(r) the angular integral of the density and a the cutoff
    radius.  Rescaling r from natural units (1/m) to atomic units (1/(m alpha)) changes ln a by
    -ln(alpha), so <Z^2/r^4> gains -Z^2 f'(0) ln(alpha) with f'(0) = 2 a_c f(0) (the cusp, [E2];
    a_c = -Z at d = 3) and f(0) = 4 pi <delta^3(r)>.  Returns (ln(alpha) coefficient of the
    delta term generated by -(1/4) Z^2/r1^4, in units of Z^3 pi <delta>; the printed value at
    line 2188 (-2 Z^2 ln(alpha) times pi Z delta), and the ratio to the pole of line 2122)."""
    _, _, a3 = cusp_d()
    f0 = 4 * pi              # times <delta>
    fprime0 = 2 * a3 * f0    # times <delta>; a3 = -Z
    gen = R(-1, 4) * (-(Z ** 2) * fprime0)       # coefficient of ln(alpha), times <delta>
    gen_units = sp.simplify(gen / (Z ** 3 * pi))
    printed = R(-2)
    pole_printed, _ = vp_pole_is_hidden_pole()
    return gen_units, printed, sp.simplify(gen_units / pole_printed)


def vp_no_eps_outside(srcdir):
    """Lines of PYP21r's vacuum-polarization section (2041-2308) that contain epsilon: only the
    two poles above (2122, 2175) may appear."""
    with open(os.path.join(srcdir, FILES["PYP21r"]), encoding="utf-8", errors="replace") as fh:
        lines = fh.read().split("\n")
    return [n for n in range(2041, 2309) if "\\epsilon" in lines[n - 1]]


# --------------------------------------------------------------------------------------------
# [E5] Inventory of d-dimensional operators, and classification
# --------------------------------------------------------------------------------------------
_STRIP = re.compile(r"\\(biggl|biggr|bigg|Biggl|Biggr|Bigg|bigl|bigr|big|Bigl|Bigr|Big|left|right)")


def inventory(srcdir, key, lo, hi):
    """Every '[ ... ]_\\epsilon' (also ']^2_\\epsilon', ']^3_\\epsilon', ']_\\epsilon^n') in the
    given lines, with the bracket content found by walking back to the matching '['.  Returns an
    ordered dict normalized-content -> list of lines."""
    with open(os.path.join(srcdir, FILES[key]), encoding="utf-8", errors="replace") as fh:
        lines = fh.read().split("\n")
    out = collections.OrderedDict()
    pat = re.compile(r"\](\^\{?\d\}?)?\s*_\s*\\epsilon(\^\{?\d\}?)?")
    for n in range(lo, hi + 1):
        s = lines[n - 1]
        for m in pat.finditer(s):
            end, depth, j, i = m.start(), 0, None, m.start()
            while i >= 0:
                if s[i] == "]":
                    depth += 1
                elif s[i] == "[":
                    depth -= 1
                    if depth == 0:
                        j = i
                        break
                i -= 1
            if j is None:
                content = "(bracket opens on an earlier line)"
            else:
                content = _STRIP.sub("", s[j + 1:end]).replace(" ", "").replace("\\,", "")
            power = (m.group(1) or m.group(2) or "").replace("{", "").replace("}", "")
            out.setdefault(content + (" " + power if power else ""), []).append(n)
    return out


# Classification of each operator family (by reading the inventory; the radial families are
# computed in [E2], the rest is power counting stated in words: judgment).
CLASSES = [
    ("[Z/r_a]_eps, [Z/r_1 + Z/r_2]_eps, [alpha/r]_eps, [1/r]_eps (Coulomb potentials; Q, Q')",
     "finite", "s = d - 2: exponent e = 2 for the leading density term ([E2] rule); no pole"),
    ("[Z/r_a]^2_eps", "finite", "s = 2(d - 2): e = 1 at eps = 0; no pole"),
    ("[Z/r_a]^3_eps = [Z^3/r_a^3]_eps (also inside (E0 - V)^2 [Z/r_a]_eps)", "pole, pure delta",
     "computed [E2]: +Z^3 pi delta(r_a)/eps"),
    ("[(Z alpha)^2/r_a^4]_eps = [grad(Z alpha/r_a)]^2_eps", "pole, pure delta",
     "computed [E2]: -2 Z^3 pi delta(r_a)/eps"),
    ("[Z alpha r_1/r_1^3]_eps . [alpha r/r^3]_eps (mixed)", "finite (judgment)",
     "near r_1 = 0 it is r_1^(1-d) times an odd angular factor times a function regular there; "
     "the even part starts one power higher: e >= 1. Near r = 0 likewise; at r_1 = r_2 = 0 the "
     "2d-dimensional integral converges"),
    ("[delta^ij/r + r^i r^j/r^3]_eps (Breit, two-body)", "finite", "s = 1 at r = 0"),
    ("PYP20: [Z/r_2]_eps inside [p_2^i,[-[Z/r_2]_eps, p_2^j]] (nuclear b1, b2) and "
     "[p_2^j, -[Z/r_2]_eps] (b3)", "finite (judgment)",
     "the trace is -4 pi Z delta^d(r_2) exactly in d dimensions (Green's function); the "
     "traceless part has zero angular average, so against a density regular at r_2 = 0 it starts "
     "at e = 2; b3 is r_2^(1-d) times an odd factor"),
    ("PYP20: [alpha/r]_eps, [Z alpha/r_a]_eps in H^(4), H^(5) (spin and Breit terms)", "finite",
     "Coulomb potentials and their gradients times momenta"),
    ("delta^d(r_a) [Z/r_a]_eps (PYP21r line 585)", "zero", "scaleless in dimensional "
     "regularization; a power divergence, no pole"),
]

cite("PYP21r", 585, r"Here we used the identity $\delta^d(r)\,[1/r]_\epsilon = 0$")
cite("PYP21r", 1838, r"The operators $1/r_1^4$ and $1/r_1^3$ are understood as distributions")
cite("PYP21r", 1848, r"singular operator $[Z^2/r_1^4]_\epsilon$")
cite("PYP21r", 1824, r"\delta\,Z^3\,\Big<\delta^3(r_1) + \delta^3(r_2)\Big>")
cite("PYP21r", 1779, r"that are presently written in the momentum representation. We find that  all terms $\propto")
cite("PYP21r", 2759, r"\bigg\langle\phi\bigg| \frac{1}{r^4}\bigg|\psi\bigg\rangle")
cite("PYP21r", 2760, r"f'(0)\,(\gamma+\ln a)")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sources", default=None)
    args = ap.parse_args(argv)
    out = []
    w = out.append
    w("C1 part 2: 1/eps hidden in d-dimensional operators; second-order and vacuum-polarization poles")
    w("No finite value of E^(7) is computed or compared.  Exact SymPy arithmetic throughout.")
    w("Pole unit below: Z^3 <pi delta^d(r_a)> / eps per electron, unless stated.")
    w("")
    if args.sources:
        found, total, missing = check_provenance(args.sources)
        w(f"[provenance] {found} of {total} cited LaTeX fragments found on their cited lines")
        for m in missing:
            w(f"   MISSING {m}")
        w("")

    w("[E1] I_eps, PYP21r line 426, expanded in eps (d = 3 - 2 eps)")
    for flag in (True, False):
        pole, ca, cl = I_eps_expansion(divide_loop_factor=flag)
        lab = "with (4 pi)^eps Gamma(1+eps) divided out" if flag else "as printed (no factor divided out)"
        w(f"    {lab}: pole {pole}/eps, ln(alpha) coefficient {ca}, ln(lambda) coefficient {cl}")
    w(f"    (1/6) ln(Lambda_eps), lines 428 and 432: pole, ln(alpha), ln(lambda) = {lnLambda_eps_target()}")
    (ca2, cl2), printed, rest = second_order_prefactor_logs()
    w(f"    I_eps - 1/(6 eps) (line 479): pole {rest}/eps  -> the second-order prefactor is pole-free")
    w(f"    2 (I_eps - 1/(6 eps)): ln(alpha), ln(lambda) coefficients {(ca2, cl2)}; line 649 prints {printed}")
    w("    The eps^0 constant of I_eps is a finite value and is not compared.")
    w("")

    d_, c_d, c3 = coulomb_d()
    _, a_c, a3 = cusp_d()
    w("[E2] Hidden poles of the singular operators, derived in d dimensions")
    w(f"    [1/r]_eps = c_d r^(2-d), c_d = {c_d} (master formula, PYP20 line 1799, m = -2); c_3 = {c3}")
    w(f"    cusp: psi = psi0 (1 + a r^(4-d) + ...), a = {a_c}; at d = 3: a = {a3} (Kato)")
    p3, e3 = hidden_pole(power_of_coulomb=3)
    p4, e4 = hidden_pole(grad_squared=True)
    w(f"    [Z/r]^3_eps:        pole {p3}   (density-term exponents {e3})")
    w(f"    [grad(Z/r)]^2_eps:  pole {p4}   (density-term exponents {e4})")
    for n in (1, 2):
        pn, en = hidden_pole(power_of_coulomb=n)
        w(f"    [Z/r]^{n}_eps:        pole {pn}   (exponents {en})")
    w(f"    exponents of the omitted density terms at eps = 0 (O(r^2), cusp squared): {pole_free_terms()}")
    w(f"    YPP18 line 759: pole of [Z^3/r1^3]_eps = 1 (in this unit); derived {p3}; part 1 used ZETA = {c1.ZETA}")
    lhs, rhs, eY = identity_poles()
    w(f"    PYP21r identity (lines 635-641): pole of <[Z^2/r1^4]_eps> = {lhs}; of <-2[Z/r1]^3_eps - 2 Y1> = {rhs}"
      f" (Y1 pole-free: exponent {eY})")
    w("    YPP18's identity A11 (lines 730-733) has the same form, -2[Z^3/r1^3]_eps plus Z^2/r1^2 terms:"
      f" poles {lhs} = -2 x {p3}")
    w("")

    c4, c3c = second_order_Z2r14_coefficient()
    w("[E3] Second-order part (PYP21r lines 605-661): X2 + X3 with the identity")
    w(f"    coefficient of [Z^2/r1^4]_eps per electron: {c4} (line 661 and, for VP, line 2124: -1/4);"
      f" of [Z/r1]^3_eps: {c3c}")
    w(f"    hidden pole of the second-order part: 2 (I_eps - 1/(6 eps)) x {second_order_hidden_pole()}"
      " x Z^3 pi delta/eps: a pure electron-nucleus delta term")
    coefs, dbl = se_double_poles()
    w(f"    first-order part: explicit poles on [Z^2/r1^4]_eps (low, middle, high; part 1 [10]): {coefs};"
      f" times its hidden pole, the 1/eps^2 coefficient (unit Z^3 pi delta): {dbl}")
    w("")

    parts, s = vp_poles()
    w("[E4] Vacuum polarization, electron-nucleus (PYP21r lines 2078-2200), unit Z^3 <delta^3(r_a)>/eps")
    for k_, v in parts.items():
        w(f"    {k_}: {v}")
    w(f"    sum: {s}")
    pr, de = vp_pole_is_hidden_pole()
    w(f"    pole at line 2122 inside the bracket: {pr} (unit Z^3 pi delta/eps); -1/4 x hidden pole of [Z^2/r1^4]_eps: {de}")
    g, pl, ratio = vp_ln_alpha_partner()
    w(f"    ln(alpha) of the delta term from rescaling -(1/4) Z^2/r1^4 (App. definition, lines 2759-2760): {g};"
      f" line 2188 prints {pl}; ratio to the pole: {ratio} (ln(Lambda_eps) pairs 1/eps with -4 ln(alpha))")
    if args.sources:
        w(f"    lines with epsilon in the VP section (2041-2308): {vp_no_eps_outside(args.sources)}")
    w("")

    w("[E5] Inventory of d-dimensional ('[...]_eps') operators")
    if args.sources:
        for key, lo, hi in (("PYP21r", 353, 2340), ("PYP20", 1, 2861), ("YPP18", 1, 1317)):
            inv = inventory(args.sources, key, lo, hi)
            w(f"    {key} lines {lo}-{hi}: {sum(len(v) for v in inv.values())} occurrences, {len(inv)} distinct")
            for k_, v in inv.items():
                w(f"      {len(v):3d}  {k_}   lines {v}")
    else:
        w("    (needs --sources)")
    w("    Classification by family:")
    for fam, cls, why in CLASSES:
        w(f"      - {fam}: {cls}. {why}")
    w("")
    w("Summary: every hidden pole is a pure electron-nucleus delta, Z^3 delta^3(r_a).  In E_VP these")
    w("poles are kept and cancel exactly; in E_SE they are dropped with all other pure-delta terms and")
    w("restored by hydrogenic matching (PYP21r lines 1843-1855), so their cancellation is not visible in")
    w("the printed helium formulas.  E_exch has no hidden pole on triplet states (power counting).")
    print("\n".join(out))
    return out


if __name__ == "__main__":
    main()
