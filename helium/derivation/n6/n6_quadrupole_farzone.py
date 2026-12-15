"""N6 step 1 (exploratory, DEVIATIONS.md D-010): the far zone of the quadrupole term.

The quadrupole term of the retardation energy (n6_quadrupole.py, NOTES.md section 4) is

    E_Q(R) = -(1/(12 pi R^8)) Int_0^inf dxi xi^-2 alpha_q(i xi) b_Q(xi R/c),
    b_Q(u) = e^{-2u} (u^6 + 6u^5 + 27u^4 + 84u^3 + 162u^2 + 180u + 90) - 90,

next to N1's dipole term  E_D(R) = -(1/(pi R^6)) Int dxi xi^-2 alpha_1(i xi) b_D(xi R/c),
b_D(u) = e^{-2u}(u^4 + 2u^3 + 5u^2 + 6u + 3) - 3.  For one core excitation (strength f,
energy w), alpha(i xi) = f/(w^2 + xi^2) and, with x = w R/c,

    Int dxi xi^-2 b(xi R/c)/(w^2 + xi^2) = w^-3 J(x),   J(x) = x Int_0^inf du b(u)/(u^2 (1 + u^2/x^2)).

Far zone, x -> infinity:  J(x)/x -> I = Int_0^inf b(u)/u^2 du, and the next term is
-(b(inf) pi/2)/x, with b(inf) = -3 (dipole) and -90 (quadrupole).  So (atomic units, 1/c = alpha):

    dipole:      E_D -> -(I_D/pi) alpha alpha_d/R^5        - (3/2)  S(-3)/R^6
    quadrupole:  E_Q -> -(I_Q/(12 pi)) alpha alpha_q/R^7   - (15/4) S_Q(-3)/R^8

Part A (exact, SymPy): I_D and I_Q from an antiderivative.  The dipole line must give the
Kelsey-Spruch coefficient 11/(4 pi) (claim P-054(c)) and N1c's next term -(3/2) S(-3)/R^6;
both are checks of this script.  The quadrupole line is the result.
Part B (estimates, mpmath): J(x)/x at large x against the two exact terms.

No source was checked for the quadrupole coefficient.  Run: python helium/derivation/n6/n6_quadrupole_farzone.py
"""
import json
import os

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(s=""):
    print(s)
    OUT.append(s)


u = sp.symbols("u", positive=True)
P_D = u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3
P_Q = u**6 + 6 * u**5 + 27 * u**4 + 84 * u**3 + 162 * u**2 + 180 * u + 90


def far_zone_integral(P):
    """Int_0^inf (e^{-2u} P(u) - P(0))/u^2 du, exactly, from the antiderivative
    F(u) = (e^{-2u} Q(u) + P(0))/u with a polynomial Q fixed by F' = (e^{-2u} P - P(0))/u^2."""
    n = sp.degree(P, u)
    cs = sp.symbols("q0:%d" % n)
    Q = sum(c * u**k for k, c in enumerate(cs))
    p0 = P.subs(u, 0)
    F = (sp.exp(-2 * u) * Q - p0 * (-1)) / u          # (e^{-2u} Q + P(0))/u
    resid = sp.expand(sp.simplify((sp.diff(F, u) - (sp.exp(-2 * u) * P - p0) / u**2) * u**2 * sp.exp(2 * u)))
    # resid = (Q' - 2Q) u - Q - P must vanish identically (the e^{2u} terms cancel)
    assert not resid.has(sp.exp), resid
    sol = sp.solve(sp.Poly(resid, u).all_coeffs(), cs, dict=True)
    assert len(sol) == 1
    F = F.subs(sol[0])
    assert sp.simplify(sp.diff(F, u) - (sp.exp(-2 * u) * P - p0) / u**2) == 0
    lim0 = sp.limit(F, u, 0, "+")
    liminf = sp.limit(F, u, sp.oo)
    assert liminf == 0
    return sp.nsimplify(liminf - lim0), F


say("N6 step 1: the far zone of the quadrupole term (exploratory, D-010)")
say("=" * 78)
say("A. Exact (SymPy)")
I_D, F_D = far_zone_integral(P_D)
I_Q, F_Q = far_zone_integral(P_Q)
b_D = sp.exp(-2 * u) * P_D - 3
b_Q = sp.exp(-2 * u) * P_Q - 90
say("   b_D(u) = %s" % sp.series(b_D, u, 0, 6))
say("   b_Q(u) = %s" % sp.series(b_Q, u, 0, 6))
say("   I_D = Int_0^inf b_D/u^2 du = %s      I_Q = Int_0^inf b_Q/u^2 du = %s" % (I_D, I_Q))
assert I_D == sp.Rational(-11, 4)
cD = -I_D / sp.pi                 # E_D -> cD alpha alpha_d / R^5
cQ = -I_Q / (12 * sp.pi)          # E_Q -> cQ alpha alpha_q / R^7
assert cD == sp.Rational(11, 4) / sp.pi
say("   dipole far zone:      E_D -> (%s) alpha alpha_d/R^5   [Kelsey-Spruch 11/(4 pi): reproduced]" % cD)
say("   quadrupole far zone:  E_Q -> (%s) alpha alpha_q/R^7 = %.6f alpha alpha_q/R^7" % (cQ, float(cQ)))
# next terms: J/x = I - (b(inf) pi/2)/x + ..., so the energy gets -(1/pi)(-b(inf) pi/2) = b(inf)/2 (dipole)
# and -(1/(12 pi))(-b(inf) pi/2) = b(inf)/24 (quadrupole), times f/w^3 summed, i.e. S(-3)
binf_D = sp.limit(b_D, u, sp.oo)
binf_Q = sp.limit(b_Q, u, sp.oo)
assert binf_D == -3 and binf_Q == -90
nD = binf_D / 2          # coefficient of S(-3)/R^6
nQ = binf_Q / 24         # coefficient of S_Q(-3)/R^8
assert nD == sp.Rational(-3, 2) and nQ == sp.Rational(-15, 4)
say("   next terms: dipole (%s) S(-3)/R^6   [N1c's -(3/2) S(-3)/R^6: reproduced];  quadrupole (%s) S_Q(-3)/R^8" % (nD, nQ))
# H(1s): alpha_q = 15/Z^6, so E_Q -> cQ * 15 * alpha/(Z^6 R^7)
h1s = sp.nsimplify(cQ * 15)
say("   for a hydrogenic 1s core (alpha_q = 15/Z^6): E_Q -> (%s) alpha/(Z^6 R^7) = %.5f alpha/(Z^6 R^7)" % (h1s, float(h1s)))
# where the near-zone leading term (27/4) alpha^2/(Z^4 R^6) equals the far-zone form
Rx = sp.nsimplify(h1s / sp.Rational(27, 4))
say("   it equals the near-zone term (27/4) alpha^2/(Z^4 R^6) at Z^2 alpha R = %s = %.3f" % (Rx, float(Rx)))

say()
say("B. Numerical check of the limit (estimates, mpmath, 40 digits)")
mp.mp.dps = 40


def make_b(P, order=14):
    ser = sp.series(sp.exp(-2 * u) * P - P.subs(u, 0), u, 0, order).removeO()
    coeffs = [mp.mpf(sp.Rational(ser.coeff(u, k)).p) / mp.mpf(sp.Rational(ser.coeff(u, k)).q) for k in range(order)]
    pc = [mp.mpf(int(c)) for c in sp.Poly(P, u).all_coeffs()]
    p0 = mp.mpf(int(P.subs(u, 0)))

    def b_over_u2(t):
        if t < mp.mpf("1e-3"):
            return sum(c * t ** (k - 2) for k, c in enumerate(coeffs) if k >= 2)
        return (mp.exp(-2 * t) * mp.polyval(pc, t) - p0) / t**2

    return b_over_u2


res = {}
for name, P, I, binf in (("dipole", P_D, I_D, -3), ("quadrupole", P_Q, I_Q, -90)):
    f = make_b(P)
    rows = []
    for x in (mp.mpf(100), mp.mpf(1000), mp.mpf(10000)):
        pts = [0, 1, 5, 20, 60, x / 10, x, 10 * x, 1000 * x, mp.inf]
        pts = sorted(set(pts))
        J_over_x = mp.quad(lambda t: f(t) / (1 + (t / x) ** 2), pts)
        lead = mp.mpf(I.p) / I.q
        rows.append((x, J_over_x, (J_over_x - lead) * x))
        say("   %-10s x = %-6s  J/x = %s   (J/x - I) x = %s" % (name, mp.nstr(x, 6), mp.nstr(J_over_x, 15), mp.nstr((J_over_x - lead) * x, 12)))
    target = -binf * mp.pi / 2
    say("   %-10s expected (J/x - I) x -> -b(inf) pi/2 = %s" % (name, mp.nstr(target, 12)))
    # the difference from the limit falls like 1/x
    assert abs(rows[-1][2] - target) < 1e-3 * abs(target), (name, rows[-1][2], target)
    assert abs(rows[-1][1] - mp.mpf(I.p) / I.q) < 2 * abs(target) / rows[-1][0]
    res[name] = {"I": str(I), "J_over_x": [[mp.nstr(r[0], 6), mp.nstr(r[1], 15), mp.nstr(r[2], 12)] for r in rows],
                 "next_coefficient_limit": mp.nstr(target, 15)}

say()
say("all checks passed")
json.dump({"I_D": str(I_D), "I_Q": str(I_Q), "far_zone_dipole": str(cD), "far_zone_quadrupole": str(cQ),
           "far_zone_quadrupole_float": float(cQ), "next_dipole": str(nD), "next_quadrupole": str(nQ),
           "H1s_far_zone_coefficient": str(h1s), "crossover_s": str(Rx), "numerical": res},
          open(os.path.join(HERE, "n6_quadrupole_farzone.json"), "w"), indent=1)
open(os.path.join(HERE, "n6_quadrupole_farzone_output.txt"), "w").write("\n".join(OUT) + "\n")
