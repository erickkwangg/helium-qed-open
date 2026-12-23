"""W3c (blind checker), run 1: YPP18 appendix B's D_2, read for one electron and evaluated exactly on 1s (SymPy).

YPP18 = arXiv:1808.00806v3, appendix B (`sec:app2`), the last formula (the total D_2). For two electrons it is

    D_2 = < (Z/4)(delta^ij/r + r^i r^j/r^3)(3 r1^i r1^j - delta^ij r1^2)/r1^5
            - (E/2 + (3Z - 1)/(6 r2) - Z^2 (5 - 3 ln 2)/2 - p2^2/4) 4 pi Z delta(r1)
            + X_1 + (Z/2)(r1/r1^3).(r/r^3) + (1 <-> 2) >,
    X_1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1     (appendix A),

with <1/r1^3> regularized as lim_{a->0} < Theta(r1 - a)/r1^3 + 4 pi delta(r1)(gamma + ln a) > (appendix A).

The reading for one electron (a reading, not a derivation; NOTES.md section 4): every term with r = r12, r2 or p2
is dropped, V = -Z/r1, and E is the one-electron energy -Z^2/2. Then

    D_2(1 electron) = -(E/2 - Z^2 (5 - 3 ln 2)/2) <4 pi Z delta(r)> + Z^2 E <r^-2> + Z^3 <r^-3>_reg - (1/2) <p (Z^2/r^2) p>.

The run-1 rows of hyd_pl2.py give D_2 = 2.06853 (+-1e-5) for Z = 1 by a fit; this script gives the reading's value.
Run:  python helium/checks/w3c/hyd_d2.py
"""
import sympy as sp

Z, r, a = sp.symbols("Z r a", positive=True)


def one_electron_d2():
    """The reading of D_2 for one electron, on 1s, as an exact SymPy expression in Z."""
    phi2 = Z ** 3 / sp.pi * sp.exp(-2 * Z * r)                        # |phi|^2
    dphi2 = Z ** 2 * phi2                                              # |grad phi|^2 = Z^2 |phi|^2 for 1s
    E = -Z ** 2 / 2

    def ev(f):                                                         # <f(r)> with d^3r = 4 pi r^2 dr
        return sp.integrate(4 * sp.pi * r ** 2 * phi2 * f, (r, 0, sp.oo))

    delta = Z ** 3 / sp.pi                                             # <delta^3(r)> = |phi(0)|^2
    inv_r2 = ev(1 / r ** 2)
    # YPP18's regularized <1/r^3>: lim_{a->0} [ int_a^inf + 4 pi <delta> (gamma + ln a) ]
    # int_a^inf 4 pi r^2 |phi|^2 / r^3 dr = 4 Z^3 E_1(2 Z a), written with E_1 itself: SymPy's own integral
    # comes back through Ei(-x), whose branch adds a spurious i pi in the limit (seen in run 1)
    cut = 4 * Z ** 3 * sp.expint(1, 2 * Z * a)
    inv_r3 = sp.limit(cut + 4 * sp.pi * delta * (sp.EulerGamma + sp.log(a)), a, 0)
    p_r2_p = sp.integrate(4 * sp.pi * r ** 2 * dphi2 * Z ** 2 / r ** 2, (r, 0, sp.oo))   # <p (Z^2/r^2) p>
    d2 = (-(E / 2 - Z ** 2 * (5 - 3 * sp.log(2)) / 2) * 4 * sp.pi * Z * delta
          + Z ** 2 * E * inv_r2 + Z ** 3 * inv_r3 - p_r2_p / 2)
    return sp.simplify(sp.expand_log(d2, force=True)), sp.simplify(sp.expand_log(inv_r3, force=True))


def check_cut(Zv=1, av="0.1"):
    """The E_1 form of the cut integral against direct quadrature (mpmath), at one point."""
    import mpmath as mp
    mp.mp.dps = 30
    Zv, av = mp.mpf(Zv), mp.mpf(av)
    direct = mp.quad(lambda x: 4 * Zv ** 3 * mp.exp(-2 * Zv * x) / x, [av, 1, 10, mp.inf])
    return direct - 4 * Zv ** 3 * mp.expint(1, 2 * Zv * av)


def main():
    print("E_1 form of the cut integral minus quadrature (Z = 1, a = 0.1):", check_cut())
    d2, inv_r3 = one_electron_d2()
    print("<1/r^3>_reg on 1s =", inv_r3)
    print("D_2 (one electron, the reading) =", d2)
    print("at Z = 1:", sp.N(d2.subs(Z, 1), 15))


if __name__ == "__main__":
    main()
