"""RV1 (run 4) check of the reviewer's retardation model: the far-zone limit.

The model of thomson_model.py gives, beyond the order-alpha^6 term,
    dE(rho) - dE_6 = (4 alpha^5 Z^4 / (3 pi^2 rho)) * T_ex(s),   T_ex(s) = Int_0^inf W1(t) f(s t) dt,
with s = Z^2 alpha rho and W1(t) = t P1(t) + 1 (hydrogenic 1s dipole response, Z = 1).
For s -> infinity, T_ex(s) = sum_n (d^n W1/dt^n (0) / n!) M_n / s^(n+1), with the moments
    M_n = Int_0^inf x^n f(x) dx   (Abel-regularized: with a factor exp(-eps x), eps -> 0+),
and W1(0) = 1, dW1/dt(0) = P1(0) = -3/2 (the f-sum rule), (d^3 W1/dt^3)(0)/6 = P1''(0)/2
= -(3/2) alpha_d(Z = 1), where alpha_d is the static dipole polarizability of the core.

What this script computes: M_0 .. M_3, from f(x) built symbolically from the closed forms used in
thomson_model.py (so it re-checks those closed forms through four integrals over the whole axis).
Closed forms by SymPy; the regulator limit eps -> 0 is taken numerically (40 digits): estimates.

What the values mean (the reviewer's reading):
   M_0 = -3 pi^2/16 : at large distance the model cancels the order-alpha^6 term
                      alpha^4 <p^2>/(4 rho^2) exactly (the near-zone Breit-type term does not
                      survive in the far zone, as it must not);
   M_1 = -pi/4      : a far-zone term +alpha^3/(2 pi rho^3) (through the f-sum rule), the kind of
                      term that must cancel against the two-seagull exchange between free charges;
   M_2 = 0          : no 1/rho^4 term from this mechanism;
   M_3 = 5 pi/8     : a far-zone term -(5/(4 pi)) alpha alpha_d / rho^5.  The complete far-zone
                      potential of a charge and a polarizable ion is Kelsey and Spruch's
                      +(11/(4 pi)) alpha alpha_d / rho^5 (Phys. Rev. A 18, 15 (1978); quoted from the
                      reviewer's memory of the standard result, NOT re-read for this check), which
                      also contains the exchange of one Coulomb and one transverse photon that the
                      model leaves out.  So this is a consistency check of the model's function
                      (finite, simple multiples of pi, the right powers), not a proof of it.
"""
import sympy as sp
import mpmath as mp
from sympy.simplify.fu import TR8

x, eps, z = sp.symbols("x epsilon z", positive=True)
j0 = sp.sin(x) / x
a = (sp.sin(x) - x * sp.cos(x)) / x**3            # j1(x)/x
b = (3 / x**3 - 1 / x) * sp.sin(x) - 3 * sp.cos(x) / x**2   # j2(x)
J0 = -sp.pi / 2 * sp.cos(x)
Ja = sp.pi / (2 * x**2) * (1 - sp.cos(x)) - sp.pi / (2 * x) * sp.sin(x)
Jb = 3 * sp.pi / (2 * x**2) * (1 - sp.cos(x)) + sp.pi / 2 * sp.cos(x) - 3 * sp.pi / (2 * x) * sp.sin(x)
f = sp.expand(j0 * J0 + 3 * a * Ja - a * Jb - b * Ja + b * Jb)


def mellin_term(term):
    """Int_0^inf x^(z-1) exp(-eps x) * term dx for term = c * x^p * {1, sin(kx), cos(kx)}, analytic in z."""
    c, rest = term.as_independent(x)
    trig = sp.Integer(1)
    p = sp.Integer(0)
    for fac in sp.Mul.make_args(rest):
        if fac.func in (sp.sin, sp.cos):
            trig = fac
        else:
            base, ex = fac.as_base_exp()
            assert base == x, fac
            p += ex
    zz = z + p
    if trig == 1:
        return c * sp.gamma(zz) / eps**zz
    k = trig.args[0].coeff(x)
    r = sp.sqrt(eps**2 + k**2)
    th = sp.atan(k / eps)
    if trig.func == sp.sin:
        return c * sp.gamma(zz) * sp.sin(zz * th) / r**zz
    return c * sp.gamma(zz) * sp.cos(zz * th) / r**zz


def main():
    out = []
    out.append("RV1 far-zone check of the reviewer's retardation model (exploratory, D-004; estimates)")
    out.append("f(x) -> %s as x -> 0   (-2 pi/3 expected)" % sp.limit(f, x, 0))
    terms = sp.Add.make_args(sp.expand(TR8(sp.expand(f))))
    Mz = sum(mellin_term(t) for t in terms)              # Int_0^inf x^(z-1) exp(-eps x) f(x) dx
    mp.mp.dps = 40
    Mnum = sp.lambdify((z, eps), Mz, "mpmath")
    closed = {0: -3 * sp.pi**2 / 16, 1: -sp.pi / 4, 2: sp.Integer(0), 3: 5 * sp.pi / 8}
    for n in range(4):
        # single terms have poles at integer z that cancel in the sum: evaluate symmetrically
        # around z = n + 1, at decreasing eps
        vals = []
        for e in (mp.mpf("1e-3"), mp.mpf("1e-4"), mp.mpf("1e-5")):
            d = mp.mpf("1e-12")
            vals.append((Mnum(n + 1 + d, e) + Mnum(n + 1 - d, e)) / 2)
        out.append("M_%d(eps = 1e-3, 1e-4, 1e-5) = %s, %s, %s   closed form identified: %s = %s"
                   % (n, mp.nstr(vals[0], 12), mp.nstr(vals[1], 12), mp.nstr(vals[2], 12), closed[n],
                      mp.nstr(mp.mpf(sp.N(closed[n], 30)), 12)))
    out.append("=> far zone of the model: dE -> -dE_6 + alpha^3/(2 pi rho^3) - (5/(4 pi)) alpha alpha_d / rho^5 + ...")
    open(__file__.replace(".py", "_output.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
