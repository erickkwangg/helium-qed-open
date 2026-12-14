"""H2 run 5: leading-order values of the singular Z^5 operators of YPP23 eq:4 (mostly estimates).

c1^(7,0) needs the leading-order (Z -> infinity) values of ten Z^5 terms of YPP23 eq:4
(arXiv:2211.17062v1; e70_parts_output.txt, section 2, p = 5): Q25, Q61, Q59, Q9 Q53, Qt52, Qt55,
Qt58, Qt60, Qt63 and the second-order S_R3. Run 1's exact integrator (hydrogenic_lo.triangle_integral)
fails for 1/r^3 kernels (NOTES 6 (c)). This script takes nine of them (all but S_R3):

- Qt52 = <4 pi delta^3(r1) (ln r2 + gamma) / r2> exactly, from the closed form
  int_0^oo r^n e^(-lam r) (ln r + gamma) dr = n!/lam^(n+1) (H_n - ln lam)   (H_n the harmonic number),
  applied to run 1's contact density (hydrogenic_lo.expect_delta_r1). Q3 (no log) checks the route.
- Q9, Q53 (exact 5/8), Q59, Q61, Q25, Qt55, Qt58, Qt60, Qt63 with task H3's quadrature
  (helium/wavefunctions/quadrature.py: its operator definitions, the counterterms of Q55 and Q60, and
  the (ln r + gamma) of Q58 and Q63 were checked against PYP20 by task C4a). Its integrands match YPP23's
  Table oprsQ (lines 376-420, read in run 5): Q9 = 1/r^3, Q25 = P^i (3 r^i r^j - delta^ij r^2)/r^5 P^j,
  Q52 = 4 pi delta^3(r1)/r2 (ln r2 + gamma), Q55 = 1/r^5, Q58 = (r1.r)/(r1^3 r^3)(ln r + gamma),
  Q59 = 1/(r1 r^3), Q60 = p/r^3 p, Q61 = P/r^3 P, Q63 = r^i r^j (delta^ij r1^2 - 3 r1^i r1^j)/(r1^5 r^3)(ln r + gamma);
  the regularization of Q55 and Q60 is PYP20's (NOTES section 6). The leading-order states are
  of the Hylleraas form that code takes (Z = 1, Z-scaled units):
    2^3S: F = e^(-r1 - r2/2) (1 - r2/2), Psi = F(r1, r2, r12) - F(r2, r1, r12)   (1s 2s)
    2^3P: F = e^(-r1/2 - r2),            Psi_m = r1_m F - r2_m F(r2, r1, r12)    (2p 1s)
  Exact norms: 16 pi^2 (S) and 64 pi^2 per m (P), i.e. s = 8 and 32 in H3's convention <Psi|Psi> = 2 pi^2 s.

Z scaling. YPP23 lines 297-308 split Q52 = Qt52 - ln Z Q3, Q55 = Qt55 - (1/3) ln Z Q6T,
Q58 = Qt58 - ln Z Q18, Q60 = Qt60 - ln Z Q6T, Q63 = Qt63 - ln Z Q62. Scaling H3's definitions
(r -> r/Z turns ln r + gamma into ln r + gamma - ln Z, and the counterterm Q6T (gamma + ln a) into
Q6T (gamma + ln(Z a)) - Q6T ln Z) gives exactly these splits. So the leading-order Qt values are H3's
values for the Z = 1 states, and <Q>(Z) = Z^k <Q>_0 + ... with k = DIM in e70_parts.py.

Rigor: Q3, Qt52 and the norms are exact. Every quadrature value is a double-precision **estimate**.
Its uncertainty is the difference between quadrature orders n = 8 and n = 12, and the same orders are
checked against run 1's exact leading-order values (Q7, Q18, Q62: hydrogenic_lo.py; Q53 = 5/8).
The exact Q6T (run 1: 1/162 and 13/486, c1_parts_output.txt) is passed to the counterterms.

Output: the values, and each term's contribution coefficient x value to c1^(7,0) (an estimate, not a
result: S_R3 and the p = 5 terms with known values are still to be added, NOTES 6 (c)).
Run: python e70_lo_quadrature.py [--orders 8 12]   (about 2 minutes)
"""

import argparse
import math
import pathlib
import sys
import time

import sympy as sp
from sympy import Rational as R

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))
import e70_parts as e70  # noqa: E402
import hydrogenic_lo as h  # noqa: E402
from helium.wavefunctions.quadrature import expectation_values  # noqa: E402

# run 1 exact leading-order values (c1_parts_output.txt lines 108-125; hydrogenic_lo.py)
EXACT_RUN1 = {
    "S": {"Q3": R(49, 108), "Q6T": R(1, 162), "Q53": R(5, 8)},
    "P": {"Q3": R(1, 2), "Q6T": R(13, 486), "Q53": R(5, 8)},
}
QUAD_KEYS = ("Q9", "Q59", "Q61", "Q25", "Q55", "Q58", "Q60", "Q63")
CHECK_KEYS = ("Q7", "Q53", "Q18", "Q62")
# monomial of eq:4 (with E_sec inserted) at p = 5 for each value computed here
TERMS = {"Q25": "Q25", "Q61": "Q61", "Q59": "Q59*Z", "Q9": "Q53*Q9*Z", "Qt52": "Qt52*Z",
         "Q55": "Qt55", "Q58": "Qt58*Z", "Q60": "Qt60", "Q63": "Qt63*Z"}


class LeadingState:
    """The Z = 1 leading-order triplet state, in the interface of H3's quadrature (sym, coefficients, s)."""

    def __init__(self, sym):
        self.sym = sym
        if sym == "S":
            self._coeffs = {(1.0, 0.5): {(0, 0, 0): 1.0, (0, 1, 0): -0.5}}
            s = 8.0
        else:
            self._coeffs = {(0.5, 1.0): {(0, 0, 0): 1.0}}
            s = 32.0

        class _Ball:
            def mid(self_inner):
                return s

        self.s = _Ball()

    def float_coefficients(self):
        return self._coeffs


def radial_exact(expr, var, with_log):
    """int_0^oo expr [ln r + gamma] dr for expr = sum c r^n e^(-lam r), exactly."""
    total = sp.Integer(0)
    for term in sp.Add.make_args(sp.expand(sp.powsimp(sp.expand(expr), combine="exp"))):
        c, rest = term.as_independent(var, as_Add=False)
        n, lam = 0, sp.Integer(0)
        for f in sp.Mul.make_args(rest):
            if f == var:
                n += 1
            elif f.is_Pow and f.base == var:
                n += int(f.exp)
            elif f.func == sp.exp:
                lam -= sp.expand(f.args[0] / var)
            else:
                raise ValueError(f"unexpected factor {f}")
        base = sp.factorial(n) / lam ** (n + 1)
        total += c * base * ((sp.harmonic(n) - sp.log(lam)) if with_log else 1)
    return sp.expand(sp.expand_log(sp.expand(total), force=True))


def contact_density(st):
    """(1/2) r2^2 |Psi(0, r2)|^2, M-averaged: the integrand of <4 pi delta^3(r1) g(r2)> (hydrogenic_lo)."""
    r2 = h.r2
    if st == "S":
        b0 = (h.R10(0) * h.R20(r2) - h.R20(0) * h.R10(r2)) ** 2
    else:
        b0 = h.R10(0) ** 2 * h.R21(r2) ** 2
    return R(1, 2) * r2**2 * b0


def exact_values():
    out = {}
    for st in ("S", "P"):
        dens = contact_density(st)
        q3 = radial_exact(dens / h.r2, h.r2, with_log=False)
        qt52 = radial_exact(dens / h.r2, h.r2, with_log=True)
        out[st] = {"Q3": sp.nsimplify(q3), "Qt52": qt52}
    return out


def coefficients():
    full = sp.expand(e70.E70.subs(e70.S["Esec"], e70.ESEC))
    p5 = dict(e70.terms_by_power(full)[5])
    out = {}
    for key, mono in TERMS.items():
        m = sp.sympify(mono, locals=e70.S | {"Z": e70.Z})
        out[key] = (mono, p5[m])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orders", type=int, nargs=2, default=[8, 12])
    args = ap.parse_args()
    n_lo, n_hi = args.orders
    print("H2 run 5: leading-order values of the singular Z^5 operators of YPP23 eq:4. Exploratory (D-003).")
    print("Z-scaled units (Z = 1). Q3 and Qt52 exact; all other values are estimates (H3 quadrature,")
    print(f"double precision; u = |n={n_hi} - n={n_lo}|).")
    print()
    ex = exact_values()
    print("1. Exact contact terms <4 pi delta^3(r1) g(r2)> (closed form)")
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        q3 = ex[st]["Q3"]
        ok = sp.simplify(q3 - EXACT_RUN1[st]["Q3"]) == 0
        print(f"   {label} Q3   = {sp.sstr(q3)}  (run 1: {EXACT_RUN1[st]['Q3']}; same: {ok})")
        print(f"   {label} Qt52 = {sp.sstr(ex[st]['Qt52'])}  = {sp.N(ex[st]['Qt52'], 16)}")
    print()
    exact_checks = {}
    for st in ("S", "P"):
        exact_checks[st] = {"Q7": h.expect(st, h.MULTIPLICATIVE["Q7"][0]), "Q53": EXACT_RUN1[st]["Q53"],
                            "Q18": h.expect(st, h.MULTIPLICATIVE["Q18"][0]),
                            "Q62": h.expect(st, h.MULTIPLICATIVE["Q62"][0])}
    print("2. Quadrature (H3), with the exact Q6T in the counterterms of Q55 and Q60")
    quad = {}
    worst_check = 0.0
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        q6t = float(EXACT_RUN1[st]["Q6T"])
        res = {}
        for n in (n_lo, n_hi):
            t0 = time.time()
            res[n] = expectation_values(LeadingState(st), n=n, q6t=q6t)
            print(f"   {label} n = {n}: {res[n]['npoints']} points, {time.time() - t0:.0f} s; "
                  f"norm/exact - 1 = {res[n]['norm_quadrature'] / res[n]['norm_exact'] - 1:.1e}")
        for key in CHECK_KEYS:
            exact = float(exact_checks[st][key])
            dev = max(abs(res[n][key] - exact) for n in (n_lo, n_hi))
            worst_check = max(worst_check, dev)
            print(f"   {label} check {key:4s} exact {exact: .15e}  largest |quadrature - exact| {dev:.1e}")
        quad[st] = {}
        for key in QUAD_KEYS:
            v, u = res[n_hi][key], abs(res[n_hi][key] - res[n_lo][key])
            quad[st][key] = (v, u)
            name = "Qt" + key[1:] if key in ("Q55", "Q58", "Q60", "Q63") else key
            print(f"   {label} {name:5s} = {v: .13e}  u {u:.1e}")
    print(f"   largest deviation of the exact checks: {worst_check:.1e}")
    print()
    print("3. Contributions coefficient x value to c1^(7,0) (estimates; S_R3 and the p = 5 terms with")
    print("   known values are not included, so these do not add up to c1^(7,0))")
    coefs = coefficients()
    for st, label in (("S", "2^3S"), ("P", "2^3P (spin-independent part, same for every J)")):
        print(f"   {label}")
        total, utot = 0.0, 0.0
        for key, (mono, coef) in coefs.items():
            if key == "Qt52":
                v, u = float(ex[st]["Qt52"]), 0.0
            elif key == "Q9":
                v, u = quad[st]["Q9"][0] * float(EXACT_RUN1[st]["Q53"]), quad[st]["Q9"][1] * 5 / 8
            else:
                v, u = quad[st][key]
            c = float(coef)
            total += c * v
            utot += abs(c) * u
            print(f"     {mono:9s} coefficient {sp.sstr(coef):28s} x {v: .12e} = {c * v: .12e}")
        print(f"     sum of these nine: {total: .12e}  (u {utot:.1e}, linear sum of the quadrature u)")
    print()
    print("4. Note: <1/r^3> etc. here are for the antisymmetric (triplet) states, where the density vanishes")
    print("   like r^2 at r = 0, so Q9 and Q59 need no regularization.")


if __name__ == "__main__":
    main()
