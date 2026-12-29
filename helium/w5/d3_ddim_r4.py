"""W5 stage D3, part 2a: the d-dimensional operator [Z^2/r^4]_eps written as the cutoff operator plus delta terms.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 17f item 1).
Exact (SymPy). No printed helium coefficient is used.

The second-order terms of E_SE and E_VP leave the singular operator [(Z alpha)^2/r_1^4]_eps = [nabla(Z alpha/r_1)]_eps^2
(PYP21r line 608) in d = 3 - 2 eps. Stage D7 part 2a defined the 3D operator Z^2/r^4 by a cutoff a -> 0
(<1/r^4> = lim [int_a^oo dr f/r^2 - f(0)/a + f'(0)(gamma + ln a)], f = int dOmega |phi|^2). Derived here:

  1. On an S-wave function near r = 0, the d-dimensional Coulomb potential is
         [Z/r]_eps = Z C / r^(1 - 2 eps),   C = (4 pi)^eps Gamma(1 - 2 eps)/Gamma(1 - eps)   (Fourier transform of 4 pi/q^2,
     re-derived below in d dimensions), and the radial equation gives phi(r) = phi(0)[1 - Z C r^(1+2eps)/(1+2eps) + O(r^2)]
     (as in stage D7 part 2a: r^(d-1) phi' = int_0^r 2 V phi(0) s^(d-1) ds).
  2. Split int d^d r at a small radius a. Outside, d -> 3 and the integral is the cutoff integral. Inside, the
     expansion of item 1 integrates in closed form (dimensional regularization: int_0^a r^(-2+2eps) dr is continued
     from eps > 1/2). The difference
         D = <[Z^2/r^4]_eps> - <Z^2/r^4>_cutoff
     has no 1/a and no ln a left (checked), and is a pole plus a constant times pi Z^3 phi(0)^2 = Z^2 <pi Z delta(r)>.
  3. The convention: a factor (4 pi)^eps Gamma(1 + eps) per loop pulled out. The script writes D with L such factors
     pulled out for L = 0, 1, 2, 3, and finds the L for which no ln(4 pi) and no Euler gamma remain.
  4. The change of units. In natural units (m = 1) the cutoff operator of a function phi_nat(r) = alpha^(3/2)
     phi_au(alpha r) is alpha^4 [<Z^2/r^4>_au - Z^2 f_au'(0) ln alpha]; for an S state f'(0) = -2 Z f(0), so the
     rescaling adds 8 ln(alpha) Z^2 <pi Z delta(r)> (derived with symbols below; checked on stage D7 part 2a's exact
     hydrogenic values, where a change of Z is a change of length unit).
  5. The consequence for E_VP: E_sec^en = -(2/(15 pi)) { ... + c_X2 [Z^2/r_1^4]_eps + ... } with c_X2 = -1/4 the total
     coefficient of [Z^2/r_1^4]_eps (X2's -1/4 from stage D3 part 1; X3's +1/2 and its [Z/r_1]^3_eps, converted by
     <[Z^2/r^4]_eps> = <-2 [Z/r]^3_eps - 2 Y1>, give +1/2 - 1/2, PYP21r lines 625, 635-636; that bookkeeping is read,
     not derived here). The delta coefficient this adds, and whether its pole cancels E_H2's (stage D8 part 2a), is
     computed below.

Output: helium/w5/d3_ddim_r4_output.txt and d3_ddim_r4.json.
Run:  python helium/w5/d3_ddim_r4.py   (a few seconds)

This script compares nothing with a printed formula; a comparison script does that, after this output is pushed.
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

eps = sp.Symbol("epsilon")
a, r, s, Z, phi0, alpha, q = sp.symbols("a r s Z phi0 alpha q", positive=True)
d = 3 - 2 * eps


def coulomb_constant():
    """C with int d^d q/(2 pi)^d e^(i q.r) 4 pi/q^2 = C / r^(1 - 2 eps) (d = 3 - 2 eps).

    Standard d-dimensional Fourier transform of a power: int d^d q/(2pi)^d e^(iqr) (q^2)^(-n)
    = Gamma(d/2 - n)/(4^n pi^(d/2) Gamma(n)) r^(2n - d). With n = 1: 4 pi Gamma(d/2 - 1)/(4 pi^(d/2)) r^(2 - d).
    Rewritten in the form (4 pi)^eps Gamma(1 - 2 eps)/Gamma(1 - eps) * (1/r^(1-2eps)) and checked equal below.
    """
    n = 1
    ft = 4 * sp.pi * sp.gamma(d / 2 - n) / (4 ** n * sp.pi ** (d / 2) * sp.gamma(n))   # coefficient of r^(2 - d)
    C = (4 * sp.pi) ** eps * sp.gamma(1 - 2 * eps) / sp.gamma(1 - eps)
    ratio = sp.simplify(sp.gammasimp(ft / C))
    # numerical check at a few eps (the two forms are equal by the duplication formula)
    num_ok = all(abs(sp.N((ft / C).subs(eps, e), 30) - 1) < 1e-25 for e in (sp.Rational(1, 10), sp.Rational(-1, 7), sp.Rational(1, 3)))
    return C, ratio, num_ok, sp.simplify(2 - d)


def near_origin_phi(C):
    """phi'(r) from r^(d-1) phi' = int_0^r 2 V phi(0) s^(d-1) ds, V = -Z C s^(-1+2eps); returns phi(r) - phi(0) to O(r)."""
    # the integrand 2 V phi(0) s^(d-1) is -2 Z C phi(0) s^(d - 2 + 2 eps) = -2 Z C phi(0) s^1 (power checked)
    power = sp.simplify((-1 + 2 * eps) + (d - 1))
    assert power == 1
    rhs = -2 * Z * C * phi0 * r ** (power + 1) / (power + 1)          # int_0^r s^power ds
    dphi = sp.simplify(rhs / r ** (d - 1))
    K = sp.simplify(dphi / r ** (2 * eps))
    assert not K.has(r)
    phi1 = K * r ** (1 + 2 * eps) / (1 + 2 * eps)                      # int_0^r K s^(2 eps) ds (eps > -1/2)
    return dphi, phi1


def difference(C, phi1):
    """D = <[Z^2/r^4]_eps> - <Z^2/r^4>_cutoff, per unit pi Z^3 phi(0)^2, as a Laurent series in eps (a -> 0 after)."""
    Omega = 2 * sp.pi ** (d / 2) / sp.gamma(d / 2)
    op = (sp.diff(Z * C / r ** (1 - 2 * eps), r)) ** 2                 # [nabla (Z/r)]_eps^2 on the radial direction
    op = sp.simplify(op)
    dens = phi0 ** 2 + 2 * phi0 * phi1                                  # |phi|^2 to first order in Z r^(1+2eps)
    # op = A r^(4 eps - 4), phi1 = K1 r^(1 + 2 eps), measure r^(d-1) = r^(2 - 2 eps): two powers, integrated exactly
    A = sp.simplify(op / r ** (4 * eps - 4))
    K1 = sp.simplify(phi1 / r ** (1 + 2 * eps))
    assert not A.has(r) and not K1.has(r)
    p0 = sp.simplify((4 * eps - 4) + (d - 1))                       # phi(0)^2 term
    p1 = sp.simplify((4 * eps - 4) + (d - 1) + (1 + 2 * eps))       # 2 phi(0) phi1 term
    assert (p0, p1) == (2 * eps - 2, 4 * eps - 1)
    # int_0^a r^p dr = a^(p+1)/(p+1), continued in eps (p0 = -2 + 2 eps: from eps > 1/2; p1 = -1 + 4 eps: from eps > 0)
    inner = Omega * A * (phi0 ** 2 * a ** (p0 + 1) / (p0 + 1) + 2 * phi0 * K1 * a ** (p1 + 1) / (p1 + 1))
    # cutoff counterterms of the 3D definition: -(-Z^2 f(0)/a + Z^2 f'(0)(gamma + ln a)), f = 4 pi phi^2 (3D, eps = 0)
    f0 = 4 * sp.pi * phi0 ** 2
    f1 = 4 * sp.pi * 2 * phi0 * (-Z * phi0)                               # 3D cusp: phi'(0) = -Z phi(0)
    D = inner + Z ** 2 * f0 / a - Z ** 2 * f1 * (sp.EulerGamma + sp.log(a))
    unit = sp.pi * Z ** 3 * phi0 ** 2
    return sp.simplify(D / unit), inner


def main():
    lines = []

    def log(x=""):
        print(x)
        lines.append(x)

    log("W5 stage D3 part 2a: [Z^2/r^4]_eps = Z^2/r^4 (cutoff) + delta terms (exact)")
    log("")
    C, ratio, num_ok, pw = coulomb_constant()
    log(f"1. d-dim Coulomb: 4 pi/q^2 -> C r^({pw}), C = (4 pi)^eps Gamma(1-2eps)/Gamma(1-eps); Fourier form / C = {ratio}"
        f" (numerically 1 at three eps: {num_ok})")
    assert num_ok
    dphi, phi1 = near_origin_phi(C)
    log(f"   near r = 0: phi'(r) = {dphi},  phi(r) - phi(0) = {phi1}")
    Dexpr, inner = difference(C, phi1)
    # Laurent expansion in eps at fixed a, then a -> 0
    ser = sp.series(Dexpr, eps, 0, 1).removeO()
    ser = sp.expand(sp.expand_log(sp.simplify(ser), force=True))
    pole = sp.simplify(ser.coeff(eps, -1))
    fin = sp.simplify(ser.coeff(eps, 0))
    fin_a0 = sp.limit(fin, a, 0)
    log("2. D / (pi Z^3 phi(0)^2), the inner region expanded, the cutoff counterterms removed:")
    log(f"   1/eps: {pole}")
    log(f"   eps^0: {sp.simplify(fin)}  -> a -> 0: {sp.simplify(fin_a0)}")
    no_a = (not sp.simplify(fin).has(a)) and (not pole.has(a))
    log(f"   no 1/a and no ln a left: {no_a}")
    assert no_a
    res_L = {}
    log("3. With L factors (4 pi)^eps Gamma(1+eps) pulled out: D = [(4 pi)^eps Gamma(1+eps)]^L (pole/eps + X_L)")
    clean_L = []
    for L in range(4):
        fac = ((4 * sp.pi) ** eps * sp.gamma(1 + eps)) ** L
        ser_L = sp.expand(sp.expand_log(sp.series(Dexpr / fac, eps, 0, 1).removeO(), force=True))
        X_L = sp.simplify(sp.limit(sp.simplify(ser_L.coeff(eps, 0)), a, 0))
        X_L = sp.expand(sp.expand_log(X_L, force=True))
        res_L[L] = str(X_L)
        clean = not (X_L.has(sp.EulerGamma) or X_L.has(sp.log(sp.pi)) or X_L.has(sp.log(2)))
        if clean:
            clean_L.append(L)
        log(f"   L = {L}: X_L = {X_L}{'   <- no ln(4 pi), no gamma' if clean else ''}")
    log("")
    # 4. change of units for the cutoff operator
    lam = sp.Symbol("lambda", positive=True)
    f_au = sp.Function("f")
    log("4. Change of units (cutoff operator): f_nat(r) = alpha^3 f_au(alpha r), a_nat = a, so")
    log("   int_a^oo f_nat/r^2 = alpha^4 int_(alpha a)^oo f_au/s^2; -f_nat(0)/a = -alpha^4 f_au(0)/(alpha a);")
    log("   f_nat'(0)(gamma + ln a) = alpha^4 f_au'(0)(gamma + ln(alpha a) - ln alpha)")
    log("   => <1/r^4>_nat = alpha^4 [<1/r^4>_au - f_au'(0) ln alpha]; S state: f'(0) = -2 Z f(0) = -8 pi Z phi(0)^2")
    shift = sp.Integer(8)    # -Z^2 f'(0) ln alpha / (pi Z^3 phi(0)^2) = 8 ln alpha
    # check on D7 part 2a's exact hydrogenic values: scaling Z -> lam Z is a change of length unit by lam
    d7 = json.loads((HERE / "d7_hydrogen_ops.json").read_text())
    Zs = sp.Symbol("Z", positive=True)
    v1 = sp.sympify(d7["states"]["1s"]["Z^2/r^4"], locals={"Z": Zs}) / Zs ** 2          # <1/r^4>(Z), 1s
    delta1 = sp.sympify(d7["states"]["1s"]["pi Z delta^3(r)"], locals={"Z": Zs, "pi": sp.pi}) / Zs   # pi <delta>(Z)
    lhs = sp.expand_log(v1.subs(Zs, lam * Zs), force=True)
    rhs = sp.expand_log(lam ** 4 * (v1 + shift * Zs * delta1 * sp.log(lam)), force=True)
    scaling_ok = sp.simplify(lhs - rhs) == 0
    log(f"   check on D7 part 2a's 1s values (Z -> lambda Z): <1/r^4>(lambda Z) = lambda^4[<1/r^4>(Z) + 8 ln(lambda) Z pi<delta>]: {scaling_ok}")
    assert scaling_ok
    log("")
    # 5. consequence for E_VP's delta coefficient
    L = 2 if 2 in clean_L else None
    X2 = sp.sympify(res_L[2]) if L == 2 else None
    cX2 = -sp.Rational(1, 4)
    dX = sp.expand(cX2 * (pole / eps + X2 + shift * sp.log(alpha)))
    log(f"5. E_sec^en: c_X2 [Z^2/r_1^4]_eps with c_X2 = {cX2} adds to the coefficient of pi Z delta(r_1), in units of Z^2:")
    log(f"   {dX}   (with L = {L}, natural-to-atomic units included)")
    d8h = json.loads((HERE / "d8_vp_highenergy.json").read_text())
    # E_VP = -(2/(15 pi)) { X pi Z delta } ; E_H2's pole in the same normalization is -(15/2)(1/15)/eps = -1/(2 eps)
    XH_pole = -sp.Rational(15, 2) * sp.Rational(d8h["E_H2"]["pole"])
    total_pole = sp.simplify(dX.coeff(eps, -1) + XH_pole)
    log(f"   E_H2's pole in the same normalization: {XH_pole}/eps (stage D8 part 2a); sum of the poles: {total_pole}")
    res = {
        "C": "(4 pi)^eps Gamma(1-2eps)/Gamma(1-eps)",
        "phi_near_origin": str(phi1),
        "D_pole": str(pole),
        "X_L": res_L,
        "L_without_ln4pi_and_gamma": clean_L,
        "unit_change_shift": "8 ln(alpha) (times Z^2 <pi Z delta>), from -Z^2 f'(0) ln alpha",
        "scaling_check_on_d7": bool(scaling_ok),
        "E_sec_delta_coefficient_from_cX2": str(dX),
        "pole_sum_with_E_H2": str(total_pole),
        "notes": "D = <[Z^2/r^4]_eps> - <Z^2/r^4>_cutoff in units of pi Z^3 phi(0)^2 = Z^2 <pi Z delta(r)>; "
                 "c_X2 = -1/4 is the total coefficient of [Z^2/r_1^4]_eps (X2 from D3 part 1; X3's +1/2 - 1/2 read from PYP21r).",
    }
    (HERE / "d3_ddim_r4.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d3_ddim_r4_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
