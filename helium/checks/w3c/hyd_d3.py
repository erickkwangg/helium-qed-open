"""W3c (blind checker), run 2: YPP18 appendix C's A_3 and D_3, read for one electron and evaluated exactly on 1s (SymPy).

YPP18 = arXiv:1808.00806v3, appendix C (`sec:app3`). One electron in V = -Z/r, phi = 1s, E = -Z^2/2.

A_3. Two routes from the definition, and the printed formula:
  (a) eq:PL3:0 expanded at large k (the a = b term only, with e^(-ik.r) f(p) e^(ik.r) = f(p + k) and the angular
      average (1/15)[4 d^ij d^mn - d^im d^jn - d^in d^jm]): A_3 = -(3/2)[(2/15)<p^4> + (2/3)<p (H - E) p>]
      = -(1/5)<p^4> - (1/2)<lap V> = -(4/5)<(E - V)^2> - 2 pi Z <delta(r)>;
  (b) eq:PL3c expanded at large k: A_3 = -(1/10)[3 ||(H - E) T+ phi||^2 - 2 <(H - E) W+ phi | (H - E) p phi>]
      (hyd_pl3.py's docstring; the two norms are computed in tests/test_w3c_hyd_pl3.py);
  (c) appendix C's printed A_3 with every term that has r12, r2 or p2 dropped:
      (1/10) < -(4/5)(E - V)^2 - 2 pi Z delta(r) >.
  (a) and (b) give -3 Z^4; (c) gives -3 Z^4/10. The rows of hyd_pl3.py follow -3 Z^4 (NOTES.md section 6).

D_3. Appendix C's final formula for D_3, with every term that has r12, r2 or p2 dropped (a reading, as for D_2 in
hyd_d2.py, not a derivation):
    D_3 = (1/5) < -20 X_1 + (3/4) p 4 pi Z delta(r) p + (7E/2 - 83 Z^2/4 + 10 Z^2 ln 2) 4 pi Z delta(r) >,
    X_1 = (Z^2/r^2)(E - V) - (1/2) p (Z^2/r^2) p  (appendix A, read for one electron; <1/r^3> regularized as there),
    <p 4 pi Z delta(r) p> = 4 pi Z |grad phi(0)|^2 = 4 Z^6 (|grad phi|^2 = Z^2 |phi|^2 on 1s has a limit at r = 0,
    so YPP18's remark on projecting onto L = 0 between the p's changes nothing here).

Run:  python helium/checks/w3c/hyd_d3.py
"""
import sympy as sp

import hyd_d2

Z, r = sp.symbols("Z r", positive=True)


def _ev(f):
    """<f(r)> on 1s, d^3r = 4 pi r^2 dr."""
    return sp.integrate(4 * sp.pi * r ** 2 * Z ** 3 / sp.pi * sp.exp(-2 * Z * r) * f, (r, 0, sp.oo))


def a3_routes():
    E = -Z ** 2 / 2
    V = -Z / r
    delta = Z ** 3 / sp.pi
    ev_EV2 = _ev((E - V) ** 2)
    p4 = 4 * ev_EV2                                     # p^4 phi = 4 (E - V)^2 phi away from r = 0; <p^4> = 4 <(E-V)^2>
    lapV = 4 * sp.pi * Z * delta                        # <lap V> = <4 pi Z delta(r)>
    a = -sp.Rational(1, 5) * p4 - lapV / 2
    printed = sp.Rational(1, 10) * (-sp.Rational(4, 5) * ev_EV2 - 2 * sp.pi * Z * delta)
    return sp.simplify(a), sp.simplify(printed), sp.simplify(ev_EV2)


def one_electron_d3():
    E = -Z ** 2 / 2
    delta = Z ** 3 / sp.pi
    _, inv_r3 = hyd_d2.one_electron_d2()               # YPP18's regularized <1/r^3> on 1s: -4 Z^3 ln(2Z)
    inv_r2 = _ev(1 / r ** 2)
    grad2_over_r2 = _ev(Z ** 2 / r ** 2)               # <|grad phi|^2 / r^2> = Z^2 <1/r^2>
    X1 = Z ** 2 * E * inv_r2 + Z ** 3 * inv_r3 - Z ** 2 * grad2_over_r2 / 2
    p_delta_p = 4 * sp.pi * Z * Z ** 2 * delta
    four_pi_Z_delta = 4 * sp.pi * Z * delta
    d3 = sp.Rational(1, 5) * (-20 * X1 + sp.Rational(3, 4) * p_delta_p
                              + (sp.Rational(7, 2) * E - sp.Rational(83, 4) * Z ** 2 + 10 * Z ** 2 * sp.log(2))
                              * four_pi_Z_delta)
    return sp.simplify(sp.expand_log(d3, force=True)), sp.simplify(sp.expand_log(X1, force=True))


def main():
    a, printed, ev = a3_routes()
    print("<(E - V)^2> on 1s =", ev)
    print("A_3 from eq:PL3:0 (one electron) =", a, "; printed appendix C formula read for one electron =", printed)
    d3, X1 = one_electron_d3()
    print("<X_1> on 1s =", X1)
    print("D_3 (one electron, the reading) =", d3)
    print("at Z = 1:", sp.N(d3.subs(Z, 1), 15))


if __name__ == "__main__":
    main()
