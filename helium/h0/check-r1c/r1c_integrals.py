"""R1c (blind checker): exact two-electron integrals over Hylleraas-type functions.

Written for task R1c without opening R1's code or the S7-S9 integral code.

Every integral used here has the form

    I(A, B, C; a, b) = integral over R^6 of r1^A r2^B r12^C exp(-a r1 - b r2) d^3r1 d^3r2

with integers A, B >= -1, C >= -1 and rationals a, b > 0. We return
J = I / (8 pi^2), an exact rational (the common factor 8 pi^2 is dropped).

Reduction (checked by SymPy in r1c_derivations.py):
  1. Angular part. With x = cos(theta_12),
       integral dOmega1 dOmega2 r12^C = 8 pi^2 * int_{-1}^{1} (r1^2 + r2^2 - 2 r1 r2 x)^(C/2) dx
                                     = 8 pi^2 * [(r1 + r2)^(C+2) - |r1 - r2|^(C+2)] / ((C + 2) r1 r2).
  2. Radial part, split into r1 < r2 and r2 < r1. In r1 < r2 put r2 = r1 + t (t >= 0),
     so |r1 - r2| = t and everything is a polynomial in (r1, t) times
     exp(-(a + b) r1 - b t). Each monomial integrates to p! q! / ((a+b)^(p+1) b^(q+1)).
     The region r2 < r1 is the same with (A, a) and (B, b) swapped.
This is a different reduction from the usual one-dimensional W(l, m, n; alpha, beta, gamma)
recursions of the Hylleraas literature (e.g. Drake's): no recursion, no infinite series,
only finite sums of positive terms with integer coefficients.

Functions of (r1, r2, r12) are stored as
    {(alpha, beta): {(p, q, r): coefficient}}
meaning sum coefficient * r1^p r2^q r12^r exp(-alpha r1 - beta r2), with alpha, beta
as fractions.Fraction (used as dictionary keys) and coefficients as flint.fmpq.
"""

from fractions import Fraction
from functools import lru_cache

import flint

fmpq = flint.fmpq


def q(x):
    """Exact fmpq from an int, Fraction or decimal/rational string."""
    if isinstance(x, fmpq):
        return x
    if isinstance(x, str):
        x = Fraction(x)
    if isinstance(x, int):
        return fmpq(x)
    if isinstance(x, Fraction):
        return fmpq(x.numerator, x.denominator)
    raise TypeError(type(x))


# ---------------------------------------------------------------- base integral

def _poly_mul(p1, p2):
    out = {}
    for (i1, j1), c1 in p1.items():
        for (i2, j2), c2 in p2.items():
            k = (i1 + i2, j1 + j2)
            out[k] = out.get(k, 0) + c1 * c2
    return {k: v for k, v in out.items() if v}


def _poly_pow(p, n):
    out = {(0, 0): 1}
    for _ in range(n):
        out = _poly_mul(out, p)
    return out


@lru_cache(maxsize=None)
def region_poly(A, B, C):
    """Integer polynomial x^(A+1) (x + t)^(B+1) [(2x + t)^(C+2) - t^(C+2)] in (x, t),
    as a tuple of (p, q, coefficient) with x^p t^q."""
    if A < -1 or B < -1 or C < -1:
        raise ValueError(f"powers out of range: {(A, B, C)}")
    xpt = {(1, 0): 1, (0, 1): 1}            # x + t
    two_xpt = {(1, 0): 2, (0, 1): 1}        # 2x + t
    bracket = _poly_pow(two_xpt, C + 2)
    bracket[(0, C + 2)] = bracket.get((0, C + 2), 0) - 1
    bracket = {k: v for k, v in bracket.items() if v}
    poly = _poly_mul({(A + 1, 0): 1}, _poly_mul(_poly_pow(xpt, B + 1), bracket))
    return tuple((p, qq, c) for (p, qq), c in sorted(poly.items()))


_FACT = [1]
for _n in range(1, 80):
    _FACT.append(_FACT[-1] * _n)


@lru_cache(maxsize=None)
def _lap_table(s):
    """[n! / s^(n+1) for n = 0..79] as fmpq, s an fmpq-compatible Fraction."""
    sq = q(s)
    out = []
    inv = 1 / sq
    cur = inv
    for n in range(80):
        out.append(_FACT[n] * cur)
        cur = cur * inv
    return out


def _region(A, B, C, a, b):
    """Integral over r1 < r2 (r2 = r1 + t), without the 1/(C+2) factor."""
    fs = _lap_table(a + b)
    fb = _lap_table(b)
    total = fmpq(0)
    for p, qq, c in region_poly(A, B, C):
        total += c * fs[p] * fb[qq]
    return total


@lru_cache(maxsize=None)
def J(A, B, C, a, b):
    """I(A, B, C; a, b) / (8 pi^2) as an exact fmpq. a, b are Fractions > 0."""
    if not (a > 0 and b > 0):
        raise ValueError("exponents must be positive")
    val = _region(A, B, C, a, b) + _region(B, A, C, b, a)
    return val / (C + 2)


# ---------------------------------------------------------------- function algebra

def add_term(func, alpha, beta, mono, coef):
    if coef == 0:
        return
    grp = func.setdefault((alpha, beta), {})
    v = grp.get(mono, fmpq(0)) + coef
    if v == 0:
        grp.pop(mono, None)
    else:
        grp[mono] = v


def n_terms(func):
    return sum(len(g) for g in func.values())


def integrate(F, G, mult=None):
    """J-normalized integral of F * G * mult, mult a Laurent polynomial
    {(p, q, r): coefficient} in (r1, r2, r12) (default 1)."""
    if mult is None:
        mult = {(0, 0, 0): fmpq(1)}
    acc = {}
    for (a1, b1), g1 in F.items():
        for (a2, b2), g2 in G.items():
            a, b = a1 + a2, b1 + b2
            sub = {}
            for (p1, q1, r1), c1 in g1.items():
                for (p2, q2, r2), c2 in g2.items():
                    c12 = c1 * c2
                    for (pm, qm, rm), cm in mult.items():
                        k = (p1 + p2 + pm, q1 + q2 + qm, r1 + r2 + rm)
                        sub[k] = sub.get(k, 0) + c12 * cm
            for k, v in sub.items():
                kk = (k, a, b)
                acc[kk] = acc.get(kk, 0) + v
    total = fmpq(0)
    for ((A, B, C), a, b), v in acc.items():
        if v != 0:
            total += v * J(A, B, C, a, b)
    return total


# ---------------------------------------------------------------- trial function

def load_trial(cert):
    """psi = sum_k c_k [phi_k(r1, r2) + phi_k(r2, r1)] from the certificate dict."""
    funcs = cert["functions"]
    coefs = cert["coefficients"]
    if len(funcs) != len(coefs):
        raise ValueError("functions and coefficients differ in length")
    psi = {}
    for (a, b, c, al, be), ck in zip(funcs, coefs):
        if not all(isinstance(v, int) and v >= 0 for v in (a, b, c)):
            raise ValueError("powers must be non-negative integers")
        al, be = Fraction(al), Fraction(be)
        if not (al > 0 and be > 0):
            raise ValueError("exponents must be positive")
        cq = q(Fraction(ck))            # exact decimal
        add_term(psi, al, be, (a, b, c), cq)
        add_term(psi, be, al, (b, a, c), cq)  # exchanged copy
    return psi


# ---------------------------------------------------------------- operators

def _apply_mono_rule(F, rule):
    """Apply a linear operator given monomial-wise: rule(a, b, c, alpha, beta) returns
    a list of (coefficient, (dp, dq, dr)) such that op(m) = m * sum coef r1^dp r2^dq r12^dr."""
    out = {}
    for (al, be), g in F.items():
        for (a, b, c), coef in g.items():
            for cf, (dp, dq, dr) in rule(a, b, c, al, be):
                if cf != 0:
                    add_term(out, al, be, (a + dp, b + dq, c + dr), coef * q(cf))
    return out


def lap1_rule(a, b, c, al, be):
    """Delta_1 [r1^a r2^b r12^c e^(-al r1 - be r2)] / (same), as a Laurent polynomial.
    Uses Delta_1 = d11 + (2/r1) d1 + d33 + (2/r12) d3 + 2 (r1hat . grad_1 r12) d13,
    r1hat . grad_1 r12 = (r1^2 - r2^2 + r12^2) / (2 r1 r12)  (verified in r1c_derivations.py)."""
    al = Fraction(al)
    return [
        (Fraction(a * (a + 1)), (-2, 0, 0)),
        (-2 * al * (a + 1), (-1, 0, 0)),
        (al * al, (0, 0, 0)),
        (Fraction(c * (c + 1)), (0, 0, -2)),
        # cross term c (a - al r1)(r1^2 - r2^2 + r12^2) / (r1^2 r12^2)
        (Fraction(c * a), (0, 0, -2)),
        (Fraction(c * a), (-2, 0, 0)),
        (Fraction(-c * a), (-2, 2, -2)),
        (-c * al, (1, 0, -2)),
        (-c * al, (-1, 0, 0)),
        (c * al, (-1, 2, -2)),
    ]


def lap2_rule(a, b, c, al, be):
    """Delta_2, the mirror of lap1_rule (r1 <-> r2, a <-> b, al <-> be)."""
    return [(cf, (dq, dp, dr)) for cf, (dp, dq, dr) in lap1_rule(b, a, c, be, al)]


def d_r1_rule(a, b, c, al, be):
    return [(Fraction(a), (-1, 0, 0)), (-Fraction(al), (0, 0, 0))]


def d_r2_rule(a, b, c, al, be):
    return [(Fraction(b), (0, -1, 0)), (-Fraction(be), (0, 0, 0))]


def d_r12_rule(a, b, c, al, be):
    return [(Fraction(c), (0, 0, -1))]


def apply(F, rule):
    return _apply_mono_rule(F, rule)


ONE = {(0, 0, 0): fmpq(1)}
INV_R1 = {(-1, 0, 0): fmpq(1)}
INV_R2 = {(0, -1, 0): fmpq(1)}
INV_R12 = {(0, 0, -1): fmpq(1)}
# 2 r1hat . grad_1 r12 = (r1^2 - r2^2 + r12^2) / (r1 r12)
CROSS1 = {(1, 0, -1): fmpq(1), (-1, 2, -1): fmpq(-1), (-1, 0, 1): fmpq(1)}
# 2 r2hat . grad_2 r12 = (r2^2 - r1^2 + r12^2) / (r2 r12)
CROSS2 = {(0, 1, -1): fmpq(1), (2, -1, -1): fmpq(-1), (0, -1, 1): fmpq(1)}


def expectation_values(psi):
    """Return a dict of exact J-normalized integrals (common factor 8 pi^2 dropped):
    S = <psi|psi>; T_lap = <psi, -(1/2)(Delta1 + Delta2) psi> (with its two halves);
    T_grad = (1/2) int |grad1 psi|^2 + |grad2 psi|^2; V1 = <1/r1>, V2 = <1/r2>; W = <1/r12>."""
    out = {}
    out["S"] = integrate(psi, psi)
    out["V1"] = integrate(psi, psi, INV_R1)
    out["V2"] = integrate(psi, psi, INV_R2)
    out["W"] = integrate(psi, psi, INV_R12)
    L1 = integrate(psi, apply(psi, lap1_rule))
    L2 = integrate(psi, apply(psi, lap2_rule))
    out["T_lap_1"] = -L1 / 2
    out["T_lap_2"] = -L2 / 2
    out["T_lap"] = -(L1 + L2) / 2
    U1, U2, Wd = apply(psi, d_r1_rule), apply(psi, d_r2_rule), apply(psi, d_r12_rule)
    G1 = integrate(U1, U1) + integrate(Wd, Wd) + integrate(U1, Wd, CROSS1)
    G2 = integrate(U2, U2) + integrate(Wd, Wd) + integrate(U2, Wd, CROSS2)
    out["T_grad_1"] = G1 / 2
    out["T_grad_2"] = G2 / 2
    out["T_grad"] = (G1 + G2) / 2
    return out
