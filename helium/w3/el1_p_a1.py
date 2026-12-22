#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), E_L1: the large-k constant A_1 of P_L1 for a P state. Run 24 (2026-12-22):
the form, its exact one-electron tests, the pieces for helium 2^3P, and RULE A1P (below). The one-electron
part is exact (SymPy, rational arithmetic); every helium number is an **estimate**.

SOURCE. YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex): A_1 (label `A1`, lines 664-667), H_A (label `eq:HA`,
lines 359-372). The formulas are el1_a1.py's (run 8), which name no state:

    A_1 = -2 <H^(4) G' P^2> = -2 <H_A G' P^2> + 2 <(Q_Y - <Q_Y>) P^2>,      G' = 1/(E - H)',  P = p1 + p2,
    Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r),
    chi = G' (P^2 - <P^2>) psi            (the perturbed function on the P^2 side; smooth at a nucleus),
    plain route:        <H_A G' P^2> = <chi|H_A psi>,
    transformed route:  <H_A G' P^2> = <chi|H_A psi - g> - [<Q psi|P^2 psi> - <Q psi|psi><P^2>],
                        g = (H - E) Q psi,     Q psi = minus the part of G' H_A psi that powers of r1, r2
                        describe poorly.

WHAT IS NEW FOR A P STATE (derived here, `partial_wave`, and tested on nodeless one-electron functions).
Near a nucleus split psi into partial waves of the electron that is there, psi_l = r^l (1 - Z r/(l+1) + ...)
Y_l. With H_A psi = [-(1/2)(E - V)^2 - (Z/4) rhat.grad/r^2 + ...] psi:

    l = 0:   H_A psi_0 -> -(Z^2/4) r^-2 Y_0,                          G' H_A psi_0 holds -(Z^2/2) ln r psi_0;
    l >= 1:  H_A psi_l -> [-(Z l/4) r^(l-3) - (Z^2/4) r^(l-2)] Y_l,   G' H_A psi_l holds
             +(Z/4) psi_l/r - (Z^2/(2l+1)) ln r psi_l
(the coefficients of the two lowest powers of r, `partial_wave`; the terms with E and with the other
electron start one power higher).

So for l >= 1 there is, besides the logarithm with ANOTHER coefficient (Z^2/3 for a p wave, not Z^2/2), a
term (Z/4) psi_l/r: for a p wave a function that is finite at the nucleus and depends on the direction
there, (Z/4) rhat^i. The basis functions of a 3P^o state, r_1^i r_1^a ..., hold no such term (it would need
a = -1). For a 2^3S state these p-wave terms come only from the dependence on r12 and are small (NOTES.md
17c': the direction-dependent term of S_2). For a 2^3P state one of the two electrons IS a p wave at its
nucleus at leading order. The multiplier that takes both terms off a partial wave l is

    q_0(r) = (Z^2/2) ln r,        q_l(r) = (Z^2/(2l+1)) ln r - (Z/4)/r   (l >= 1),

with g = (H - E)(q_l psi_l): then H_A psi_l - g has no term more singular than psi_l/r.

EXACT TEST (`one_electron`, `closed_form`; SymPy, run by --check and by tests/test_w3_el1_p_a1.py). The
nodeless hydrogen-like functions r^l exp(-Z r/(l+1)) Y_l, l = 0, 1, 2 (1s, 2p, 3d):
- chi = (2Z/(l+1)) (r - <r>) psi solves (E - H) chi = (p^2 - <p^2>) psi exactly (residual 0);
- the plain and the transformed route (with q_l) give the same A_1, exactly;
- H_A psi has the two singular terms above, and H_A psi - g has none of them;
- an independent closed form: because p^2 = 2(H - V) and V = -Z/r scales with Z, chi = -2Z d psi/dZ (made
  orthogonal to psi), so A_1 = 2Z dE4/dZ - 2Z <dH^(4)/dZ>, with E4 = <H^(4)>. For l >= 1 the contact term
  of H^(4) is zero and E4 = -<p^4>/8, computed with Z as a symbol: A_1(2p) = -7 Z^4/48, A_1(3d) = -Z^4/45
  (E4 = -7 Z^4/384 and -Z^4/360). For 1s, A_1 = -2 Z^4 (run 1, P-133; el1_a1.one_electron_a1).

FOR THE NEXT CONSTANT, S_2 = <H_A G' W> with W = r1vec/r1^3 . grad1 + r2vec/r2^3 . grad2 (`partial_wave_w`,
`w_identity`; exact; nothing of helium). W psi_l starts with l r^(l-3) - Z r^(l-2). For l = 0 the multiplier
is run 8's 2Z ln r. For l >= 1 it is 1/r WITHOUT a logarithm, and exactly so: [H, 1/r] = W + 2 pi delta^3(r),
hence W psi = (H - E)(psi/r) on an eigenfunction that vanishes at the nucleus. So the part of G' W psi that
the basis lacks is -psi_l/r for a p wave and -2Z ln r psi_0 for an s wave.
`one_electron_s2`: S_2 of the nodeless 2p and 3d functions, exact, by two routes with two different perturbed
functions in closed form (G'(W - <W>) psi = -(1/r - <1/r>) psi; G'(H_A - <H_A>) psi = (al/r + be ln r + ga r
+ de) psi with al = Z/4, be = -Z^2/(2l+1)): S_2(2p) = 5 Z^5/384, the test case for the helium code of S_2.

FOR HELIUM 2^3P (`parts_derivatives`, `part_terms`, `prepare_p`, `a1_row_p`; estimates; before rule A1P
was pushed the only helium output was --smoke, which prints guard quantities and differences between the
three routes, never an A_1). psi_m = A_m + B_m with A_m = r_1m F(r1, r2, r12) and
B_m = -r_2m F(r2, r1, r12) (pstate.py). At nucleus 1, A is a p wave at leading order and B an s wave; at
nucleus 2 the other way round. So the multiplier acts by part:
    Q psi = [q_1(r1) + q_0(r2)] A + [q_0(r1) + q_1(r2)] B          (antisymmetric under exchange, like psi),
    g = (H - E) Q psi, pointwise from the two parts and their first and second derivatives
        (hessian.cartesian_derivatives builds psi from exactly these two parts).
What this leaves in: B's p wave at nucleus 1 (of relative order r1, from its dependence on r12) with q_0 in
place of q_1, the same kind of term as in a 2^3S state. chi needs the exact matrix of P^2 on the 3P^o basis:
P^2 = 2 T + 2 p1.p2 with mass_polarization.components_p (R3).

The three routes of a row: "plain"; "s" (run 8's multiplier Q_L = (Z^2/2)(ln r1 + ln r2) on the whole
function, el1_a1.integrands: right for the s waves only); "parts" (the multiplier by part above).
Guard quantities of a row (identities; none looks at a published number): the quadrature norm against the
exact one; <chi|psi> = 0; <D chi . D psi> against the exact c^T P2 x; <Q_Y> against the exact matrices;
<P^2> against the exact x^T P2 x; <psi|g> = 0 for both multipliers (true for an exact eigenstate); and, new,
<chi|g> against <(H - E) chi|Q psi> with (H - E) chi formed pointwise from chi's second derivatives: the
two are equal for ANY chi and psi, so their difference tests the typed g and the quadrature at the nuclei.

RULE A1P (fixed here; pushed before any helium row of A_1 of 2^3P is computed or read; rule R0 of NOTES.md;
the recipe of rules A1 and A3P)
- State: 2^3P on H3's double basis (states.STATE_SETUPS). `ea_prime.log_rule`. Four rows (Omega, order):
  (6, 10), (8, 10), (10, 8), (10, 10). The largest basis is chosen from timings only (the smoke rows below
  took 52 s at Omega = 6, order 8, and 87 s at Omega = 4, order 10).
- Value: A_1 by the route "parts" at Omega = 10, order 10.
- u, added linearly: 2 |A_1(Omega = 10) - A_1(Omega = 8)| at order 10 (route "parts");
  plus |A_1(order 10) - A_1(order 8)| at Omega = 10 (route "parts");
  plus |A_1 by route "s" - A_1 by route "parts"| at the value's row. The routes have the same limit and
  differ by how much of the perturbed function's error they let through; the third term counts in full
  what the choice of multiplier still matters at the value's row.
- Guards, each row (any failure: no value). All compare a quadrature with an exact matrix value, with zero,
  or with another quadrature of the same thing; none looks at a published number. Limits for order 10, and
  in brackets for the order-8 row:
  (i) quadrature norm / exact norm - 1 within 1e-9 [5e-8];   (ii) <chi|psi>/<psi|psi> within 1e-8 [1e-6];
  (iii) <D chi . D psi> within 1e-8 [1e-6] (relative) of the exact c^T P2 x;
  (iv) <Q_Y> within 1e-8 [1e-6] of the exact -(1/4)(2Z Q53 - 2 Q7);
  (v) <P^2> by quadrature within 1e-8 [1e-6] of the exact x^T P2 x;
  (vi) <psi|g> of the multiplier "s" within 1e-8 [1e-6] of zero (an identity for any psi: the quadrature at
       the nuclei);
  (vii) <chi|g> - <(H - E) chi|Q psi> for the multiplier by part within 1e-6 [2e-5] (an identity for any chi
       and psi: the typed g and the quadrature at the nuclei);
  (viii) the orthogonality of chi to psi in the 512-bit solve below 1e-20.
  And two guards over the rows, at order 10: (ix) |plain - parts| at Omega = 10 is below the same at
  Omega = 6; (x) |s - parts| at Omega = 10 is below the same at Omega = 6 (the routes must come together).
- Reported, not guards: the plain route and the route "s" on every row; <psi|g> of the multiplier by part
  (not an identity: it holds the state's own residual; -5.9e-5 at Omega = 4, -4.2e-6 at Omega = 6);
  delta_2 E = <P^2 G' P^2>.
- Then, and only after the value is pushed: compare_el1_p_constants.py compares it with YPP18 Table 1's A_1
  of 2^3P under the section 2 rule. An intermediate row of the preregistered E_L, not the confirmatory total.
- WHAT I KNEW when this rule was written. NOT BLIND: run 8 printed all of YPP18's Table 1, and the notes of
  that run (NOTES.md section 16), which I read today, print the published A_1 of 2^3P: -31.977 565 646.
  The rule uses none of it: the formula is YPP18's printed one, the multiplier is derived above and tested
  exactly on 1s, 2p, 3d, the typed integrands are tested against SymPy pointwise, and the guards are
  identities.
- Our own rows seen before the push (el1_p_a1_smoke.json; `smoke_view`: guard quantities and DIFFERENCES
  between the routes, no A_1 of helium was printed, read or stored): Omega = 4 at orders 6, 8, 10 and
  Omega = 6 at order 8. Seen: norm -2.2e-6, -9.3e-9, -2.7e-11 at orders 6, 8, 10 (-9.2e-9 at Omega = 6,
  order 8: rule A1's limit of 1e-8 would pass by a hair, so the order-8 limits above are set wider, from
  these rows); the identity (vii) -1.6e-4, -2.3e-6, -3.4e-8 (-2.6e-6 at Omega = 6, order 8); (ii) to (vi)
  at order 8 at most 3.0e-8 and at order 10 at most 6.2e-11; plain - parts 0.0524 (Omega = 4) and 0.0171
  (Omega = 6); s - parts 5.2e-4 and 1.3e-4. The limits were set after seeing these, with a factor of
  5 to 30 of room at order 8 and 16 to 300 at order 10.
- What I expect: s - parts fell by 3.9 from Omega = 4 to 6, so about 1e-5 at Omega = 10; the steps in Omega
  are not seen (for A_3 of 2^3P they gave u = 1.45e-4, for A_2 3.9e-6). So u between 2e-5 and 3e-4. A guard
  may fail: I have seen no row above Omega = 6 and no order-10 row above Omega = 4.

    python helium/w3/el1_p_a1.py --check
    python helium/w3/el1_p_a1.py --smoke        # Omega = 4, order 6: guards and route differences only
    python helium/w3/el1_p_a1.py --rows --omegas 10 --orders 8 10 --out rows_10.json      (one Omega per call)
    python helium/w3/el1_p_a1.py --assemble rows*.json --out helium/w3/el1_a1_23P.json
"""
import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for _p in ("wavefunctions", "w2", "checks/h5", "w3"):
    sys.path.insert(0, str(ROOT / "helium" / _p))

Z = 2

_r, _L = sp.symbols("r L", positive=True)
LAURENT = 12        # negative powers of r down to r^-12 are handled


def _terms(expr, a):
    """expr = exp(-a r) * sum c r^k (ln r)^j  ->  [((k, j), c), ...] (exact). Raises if expr has another form."""
    e = sp.expand(sp.expand(expr * sp.exp(a * _r)).subs(sp.log(_r), _L))
    if e.has(sp.exp) or any(t.has(_r) for t in e.atoms(sp.log)):       # a constant like ln 2 may stay
        raise ValueError("not exp(-a r) times a polynomial in r, 1/r and ln r")
    poly = sp.Poly(sp.expand(e * _r**LAURENT), _r, _L)
    return [((k - LAURENT, j), c) for (k, j), c in poly.terms()]


def radial_integral(expr, a):
    """int_0^oo expr r^2 dr for expr = exp(-a r) * sum c r^k (ln r)^j with j = 0 or 1 and k >= -2 (exact):
    int_0^oo r^m exp(-a r) dr = m!/a^(m+1), and with ln r the same times (H_m - gamma - ln a)."""
    total = sp.Integer(0)
    for (k, j), c in _terms(expr, a):
        m = k + 2
        if m < 0 or j > 1:
            raise ValueError("a term r^%d (ln r)^%d is not integrable here" % (k, j))
        base = sp.factorial(m) / a**(m + 1)
        total += c * base * ((sp.harmonic(m) - sp.EulerGamma - sp.log(a)) if j else 1)
    return total


def multiplier(charge, l):
    """q_l(r) of the docstring."""
    Zs = sp.Integer(charge)
    if l == 0:
        return Zs**2 / 2 * sp.log(_r)
    return Zs**2 / (2 * l + 1) * sp.log(_r) - Zs / (4 * _r)


def one_electron(charge, l):
    """Exact, for the nodeless hydrogen-like function r^l exp(-Z r/(l+1)) Y_l: a dict with A_1 by the plain and
    by the transformed route, the residual of chi's equation, <p^2>, and the terms of H_A psi and of
    H_A psi - g that are more singular than psi/r (as coefficients of psi/r^3 and psi/r^2)."""
    Zs, n = sp.Integer(charge), l + 1
    a = 2 * Zs / n
    R = _r**l * sp.exp(-Zs * _r / n)
    E = -Zs**2 / (2 * sp.Integer(n)**2)
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    norm = radial_integral(R**2, a)
    avg = lambda f: sp.simplify(radial_integral(f, a) / norm)                                  # noqa: E731
    p2R = -lap(R)
    p2 = avg(R * p2R)
    chi = 2 * Zs / n * (_r - avg(R * _r * R)) * R
    residual = sp.simplify(E * chi + lap(chi) / 2 + Zs / _r * chi - (p2R - p2 * R))
    hA = -sp.Rational(1, 2) * (E + Zs / _r)**2 * R - (Zs / 4) * sp.diff(R, _r) / _r**2
    QY = -Zs / (4 * _r)
    q = multiplier(charge, l)
    g = -lap(q * R) / 2 - Zs / _r * q * R - E * q * R
    second = 2 * (avg(QY * R * p2R) - avg(QY * R * R) * p2)
    plain = -2 * avg(chi * hA) + second
    transformed = -2 * (avg(chi * (hA - g)) - (avg(q * R * p2R) - avg(q * R * R) * p2)) + second

    def singular(f):
        """{power relative to psi: coefficient} of the terms of f/psi below 1/r, without logarithm; and whether a
        logarithm multiplies any term below 1/r."""
        out, log = {}, False
        for (k, j), c in _terms(f, a / 2):
            if k - l < -1:
                log = log or j > 0
                out[k - l] = out.get(k - l, 0) + c
        return {k: sp.nsimplify(v) for k, v in out.items() if v != 0}, log

    return {"plain": sp.simplify(plain), "transformed": sp.simplify(transformed), "residual": residual, "p2": p2,
            "singular_HA": singular(hA), "singular_rest": singular(hA - g), "chi_psi": avg(chi * R)}


def closed_form(l):
    """(E4, A_1) for the nodeless function of angular momentum l >= 1 with Z as a symbol: E4 = -<p^4>/8 (the
    contact term of H^(4) is zero for l >= 1) and A_1 = 2 Z dE4/dZ (docstring)."""
    if l < 1:
        raise ValueError("l >= 1: for an s state H^(4) has a contact term that depends on Z")
    Z = sp.symbols("Z", positive=True)
    n = l + 1
    R = _r**l * sp.exp(-Z * _r / n)
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    a = 2 * Z / n
    e4 = sp.simplify(-radial_integral(lap(R)**2, a) / 8 / radial_integral(R**2, a))
    return e4, sp.simplify(2 * Z * sp.diff(e4, Z)), Z


def partial_wave(l):
    """The local analysis of the docstring with Z as a symbol, for the first two orders of psi_l = r^l (1 -
    Z r/(l+1)) at a nucleus: returns (coefficients of r^(l-3) and r^(l-2) in the nuclear part of H_A psi_l,
    the same for (H - E)(q_l psi_l), both without the terms that hold E or the other electron)."""
    Z = sp.symbols("Z", positive=True)
    R = _r**l * (1 - Z * _r / (l + 1))
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    hA = -sp.Rational(1, 2) * (Z / _r)**2 * R - (Z / 4) * sp.diff(R, _r) / _r**2
    q = Z**2 / 2 * _L if l == 0 else Z**2 / (2 * l + 1) * _L - Z / (4 * _r)
    qR = (q * R).subs(_L, sp.log(_r))
    g = sp.expand((-lap(qR) / 2 - Z / _r * qR).subs(sp.log(_r), _L))
    hA = sp.expand(hA)
    pick = lambda f, k: sp.simplify(sp.expand(f * _r**(3 - l)).coeff(_r, k + 3 - l))           # noqa: E731
    return [pick(hA, l - 3), pick(hA, l - 2)], [pick(g, l - 3), pick(g, l - 2)]


# ------------------------------------------------------------------------------------------------
# For S_2 = <H_A G' W> (the next constant; nothing of helium here): the local terms of W psi, exact
# ------------------------------------------------------------------------------------------------
def multiplier_w(charge, l):
    """q^W_l(r) for W = rvec/r^3 . grad: 2Z ln r for l = 0 (run 8's Q_W = (4/Z) Q_L, NOTES.md 16d) and 1/r for
    l >= 1, WITHOUT a logarithm: [H, 1/r] = W + 2 pi delta^3(r), so on an eigenfunction that vanishes at the
    nucleus W psi = (H - E)(psi/r) exactly (`w_identity`)."""
    return 2 * sp.Integer(charge) * sp.log(_r) if l == 0 else 1 / _r


def partial_wave_w(l):
    """`partial_wave` for W: (coefficients of r^(l-3) and r^(l-2) in W psi_l, the same for (H - E)(q^W_l psi_l)),
    Z a symbol, psi_l = r^l (1 - Z r/(l+1)), terms with E or the other electron left out."""
    Z = sp.symbols("Z", positive=True)
    R = _r**l * (1 - Z * _r / (l + 1))
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    w = sp.expand(sp.diff(R, _r) / _r**2)
    q = 2 * Z * sp.log(_r) if l == 0 else 1 / _r
    g = sp.expand((-lap(q * R) / 2 - Z / _r * q * R).subs(sp.log(_r), _L))
    pick = lambda f, k: sp.simplify(sp.expand(f * _r**(3 - l)).coeff(_r, k + 3 - l))           # noqa: E731
    return [pick(w, l - 3), pick(w, l - 2)], [pick(g, l - 3), pick(g, l - 2)]


def w_identity(charge, l):
    """Exact, for the nodeless function r^l exp(-Z r/(l+1)) Y_l with l >= 1: W psi - (H - E)(psi/r) as a function
    of r > 0. It must be 0 identically."""
    if l < 1:
        raise ValueError("l >= 1: for an s state the identity has a delta function at the nucleus")
    Zs, n = sp.Integer(charge), l + 1
    R = _r**l * sp.exp(-Zs * _r / n)
    E = -Zs**2 / (2 * sp.Integer(n)**2)
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    f = R / _r
    return sp.simplify(sp.diff(R, _r) / _r**2 - (-lap(f) / 2 - Zs / _r * f - E * f))


def one_electron_s2(charge, l):
    """Exact S_2 = <H_A G' W> for the nodeless function r^l exp(-Z r/(l+1)) Y_l with l >= 1, by two routes with
    two different perturbed functions, both in closed form:
    W side:   chi_W = G'(W - <W>) psi = -(1/r - <1/r>) psi   (`w_identity`),          S_2 = <chi_W|H_A psi>;
    H_A side: phi_A = G'(H_A - <H_A>) psi = (al/r + be ln r + ga r + de) psi, the coefficients solved exactly
              from its equation (al = Z/4 and be = -Z^2/(2l+1) are the local terms of the docstring),
              S_2 = <phi_A|W psi>.
    Returns both S_2, the two residuals (0), the solved coefficients, <H_A> (= E4) and <W> (= 0 for l >= 1)."""
    if l < 1:
        raise ValueError("l >= 1 (the 1s case is el1_d1.one_electron_s2)")
    Zs, n = sp.Integer(charge), l + 1
    a = 2 * Zs / n
    R = _r**l * sp.exp(-Zs * _r / n)
    E = -Zs**2 / (2 * sp.Integer(n)**2)
    lap = lambda f: sp.diff(f, _r, 2) + 2 * sp.diff(f, _r) / _r - l * (l + 1) * f / _r**2      # noqa: E731
    norm = radial_integral(R**2, a)
    avg = lambda f: sp.simplify(radial_integral(f, a) / norm)                                  # noqa: E731
    hA = -sp.Rational(1, 2) * (E + Zs / _r)**2 * R - (Zs / 4) * sp.diff(R, _r) / _r**2
    wR = sp.diff(R, _r) / _r**2
    hA_mean, w_mean = avg(R * hA), avg(R * wR)
    chiW = -(1 / _r - avg(R * R / _r)) * R
    res_w = sp.simplify(E * chiW + lap(chiW) / 2 + Zs / _r * chiW - (wR - w_mean * R))
    al, be, ga, de = sp.symbols("al be ga de")
    phi = (al / _r + be * sp.log(_r) + ga * _r + de) * R
    eqs = [c for _, c in _terms(sp.expand(E * phi + lap(phi) / 2 + Zs / _r * phi - (hA - hA_mean * R)), a / 2)]
    sol = sp.solve(eqs, [al, be, ga], dict=True)
    if len(sol) != 1:
        raise ArithmeticError("the ansatz for phi_A does not close")
    phi = phi.subs(sol[0])
    phi = phi.subs(de, sp.solve(sp.Eq(radial_integral(phi * R, a), 0), de)[0])
    res_a = sp.simplify(sp.expand(E * phi + lap(phi) / 2 + Zs / _r * phi - (hA - hA_mean * R)))
    return {"S2_W_side": sp.simplify(avg(chiW * hA)), "S2_HA_side": sp.simplify(avg(phi * wR)), "residual_W": res_w,
            "residual_HA": res_a, "phi_A": {str(k): v for k, v in sol[0].items()}, "HA_mean": hA_mean, "W_mean": w_mean}


# ------------------------------------------------------------------------------------------------
# Helium 2^3P (estimates): the two parts of psi, the multiplier by part, one row
# ------------------------------------------------------------------------------------------------
def parts_derivatives(ev, r1, r2, r12):
    """((A, grad A, Hessian A), (B, grad B, Hessian B)) for the two parts of a P function, A_m = r_1m F and
    B_m = -r_2m G with G(r1, r2, r12) = F(r2, r1, r12): arrays (n, 3), (n, 3, 6), (n, 3, 6, 6) in the Cartesian
    coordinates (r1, r2) of quadrature.frame. A + B is hessian.cartesian_derivatives(ev, "P", ...) (a test);
    the geometry is copied from that function."""
    import hessian as hs
    n = r1.size
    v1, v2, vr = hs.frame(r1, r2, r12)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r12[:, None]
    eye = np.eye(3)[None]
    J = np.zeros((n, 3, 6))
    J[:, 0, :3], J[:, 1, 3:], J[:, 2, :3], J[:, 2, 3:] = u1, u2, ur, -ur
    K = np.zeros((n, 3, 6, 6))
    K[:, 0, :3, :3] = (eye - u1[:, :, None] * u1[:, None, :]) / r1[:, None, None]
    K[:, 1, 3:, 3:] = (eye - u2[:, :, None] * u2[:, None, :]) / r2[:, None, None]
    M = (eye - ur[:, :, None] * ur[:, None, :]) / r12[:, None, None]
    K[:, 2, :3, :3], K[:, 2, 3:, 3:], K[:, 2, :3, 3:], K[:, 2, 3:, :3] = M, M, -M, -M
    F, gF, hF = hs._chain(ev(r1, r2, r12), J, K)
    G, gG, hG = hs._chain(hs._swap_partials(ev(r2, r1, r12)), J, K)
    X = np.concatenate([v1, v2], axis=1)
    out = []
    for sign, f, gf, hf, off in ((1.0, F, gF, hF, 0), (-1.0, G, gG, hG, 3)):
        val, grad, hess = np.empty((n, 3)), np.empty((n, 3, 6)), np.empty((n, 3, 6, 6))
        for m in range(3):
            e = np.zeros(6)
            e[off + m] = 1.0
            x = X[:, off + m]
            val[:, m] = sign * x * f
            grad[:, m] = sign * (e * f[:, None] + x[:, None] * gf)
            hess[:, m] = sign * (x[:, None, None] * hf + e[None, :, None] * gf[:, None, :] + gf[:, :, None] * e[None, None, :])
        out.append((val, grad, hess))
    return tuple(out)


def part_terms(A, gA, hA, B, gB, hB, chi, cgrad, chess, x1, x2, xr, E0, charge=Z):
    """The integrands of the route "parts" for ONE Cartesian component (arrays (n,), gradients (n, 6), Hessians
    (n, 6, 6)): Q psi = q_A A + q_B B with q_A = q_1(r1) + q_0(r2), q_B = q_0(r1) + q_1(r2) (docstring),
    g = (H - E) Q psi = sum over the parts of q (V - E - lap/2) X - (lap q) X/2 - grad q . grad X."""
    dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731
    a1, a2, a = (np.sqrt(dot(v, v)) for v in (x1, x2, xr))
    u1, u2 = x1 / a1[:, None], x2 / a2[:, None]
    lam0, lam1, mu = charge**2 / 2, charge**2 / 3, charge / 4
    V = -charge / a1 - charge / a2 + 1 / a
    lap = lambda h: np.einsum("nii->n", h)                  # noqa: E731
    q0 = lambda t: lam0 * np.log(t)                         # noqa: E731
    q1 = lambda t: lam1 * np.log(t) - mu / t                # noqa: E731
    d0 = lambda t: lam0 / t                                 # noqa: E731   (dq/dr)
    d1 = lambda t: lam1 / t + mu / t**2                     # noqa: E731
    qA, qB = q1(a1) + q0(a2), q0(a1) + q1(a2)
    gqA = np.concatenate([d1(a1)[:, None] * u1, d0(a2)[:, None] * u2], axis=1)       # (n, 6)
    gqB = np.concatenate([d0(a1)[:, None] * u1, d1(a2)[:, None] * u2], axis=1)
    lqA, lqB = lam1 / a1**2 + lam0 / a2**2, lam0 / a1**2 + lam1 / a2**2             # no delta: A, B vanish there
    g = (qA * ((V - E0) * A - lap(hA) / 2) - lqA * A / 2 - dot(gqA, gA)
         + qB * ((V - E0) * B - lap(hB) / 2) - lqB * B / 2 - dot(gqB, gB))
    psi, gpsi = A + B, gA + gB
    Qpsi = qA * A + qB * B
    D = lambda v: v[:, :3] + v[:, 3:]                       # noqa: E731
    DQpsi = D(gqA) * A[:, None] + qA[:, None] * D(gA) + D(gqB) * B[:, None] + qB[:, None] * D(gB)
    return {"chi_gq": chi * g, "psi_gq": psi * g, "q": Qpsi * psi, "q_p2": dot(DQpsi, D(gpsi)),
            "hchi_q": ((V - E0) * chi - lap(chess) / 2) * Qpsi}


def prepare_p(state, workers=1):
    """What a row needs from the exact matrices of the 3P^o basis: the evaluators of psi and chi, <P^2>,
    <P^2 G' P^2>, the orthogonality check and s. P^2 = 2 T + 2 p1.p2 (mass_polarization.components_p, R3)."""
    import mass_polarization
    from el1_a1 import coefficient_dict, perturbed_function
    from hessian import Evaluator2
    S, T, V, W, M = mass_polarization.components_p(state.basis, workers=workers)
    c, p2, d2e, ortho, s = perturbed_function(S, T - Z * V + W, 2 * T + 2 * M, state.x, state.energy)
    return {"ev_psi": Evaluator2(state.float_coefficients()), "ev_chi": Evaluator2(coefficient_dict(state.basis, c)),
            "p2": float(p2.mid()), "d2e": float(d2e.mid()), "ortho": float(abs(ortho).mid()), "s": float(s.mid())}


def a1_row_p(state, n=8, chunk=20000, prep=None):
    """One row for a 3P^o state: A_1 by the three routes of the docstring and the guard quantities (estimates).
    Sums over the three Cartesian components; `ea_prime.log_rule` of order n."""
    import ea_prime
    import quadrature as qd
    from el1_a1 import integrands
    from hessian import cartesian_derivatives
    t0 = time.time()
    prep = prep or prepare_p(state)
    p2, d2e, s = prep["p2"], prep["d2e"], prep["s"]
    r1, r2, r, wq = ea_prime.log_rule(n)
    E0 = float(state.energy.mid())
    sums = {}
    for i in range(0, r1.size, chunk):
        sl = slice(i, i + chunk)
        (A, gA, hA), (B, gB, hB) = parts_derivatives(prep["ev_psi"], r1[sl], r2[sl], r[sl])
        chi, cgrad, chess = cartesian_derivatives(prep["ev_chi"], "P", r1[sl], r2[sl], r[sl])
        x1, x2, xr = qd.frame(r1[sl], r2[sl], r[sl])
        for m in range(3):
            vals = integrands(A[:, m] + B[:, m], gA[:, m] + gB[:, m], hA[:, m] + hB[:, m], chi[:, m], cgrad[:, m],
                              chess[:, m], x1, x2, xr, E0)
            vals.update(part_terms(A[:, m], gA[:, m], hA[:, m], B[:, m], gB[:, m], hB[:, m], chi[:, m], cgrad[:, m],
                                   chess[:, m], x1, x2, xr, E0))
            for k, v in vals.items():
                sums[k] = sums.get(k, 0.0) + float(np.sum(wq[sl] * v))
    norm = sums["norm"]
    q = {k: v / norm for k, v in sums.items()}
    qy_exact = -0.25 * (2 * Z * float(state.exact["Q53"].mid()) - 2 * float(state.exact["Q7"].mid()))
    second = 2 * (q["qy_p2"] - q["qy"] * p2)
    x_plain = q["plain"]
    x_s = (q["plain"] - q["chi_g"]) - (q["ql_p2"] - q["ql"] * p2)
    x_parts = (q["plain"] - q["chi_gq"]) - (q["q_p2"] - q["q"] * p2)
    return {"omega": state.omega, "N": len(state.basis), "order": n, "points": int(r1.size), "E": E0,
            "A1": -2 * x_parts + second, "A1_s": -2 * x_s + second, "A1_plain": -2 * x_plain + second,
            "QY_term": second, "P2_exact": p2, "delta2E": d2e, "ortho_arb": prep["ortho"],
            "norm_rel": norm / (3 * 2 * math.pi**2 * s) - 1, "chi_psi": q["chi_psi"],
            "chi_p2_rel": q["chi_p2"] / d2e - 1, "qy_minus_exact": q["qy"] - qy_exact,
            "p2_minus_exact": q["p2"] - p2, "psi_g_s": q["psi_g"], "psi_g_parts": q["psi_gq"],
            "g_identity": q["chi_gq"] - q["hchi_q"], "chi_g_parts": q["chi_gq"],
            "seconds": round(time.time() - t0)}


GUARD_KEYS = ("norm_rel", "chi_psi", "chi_p2_rel", "qy_minus_exact", "p2_minus_exact", "psi_g_s", "psi_g_parts",
              "g_identity", "ortho_arb")


NEED = [(6, 10), (8, 10), (10, 8), (10, 10)]
TOP = 10
LIMITS = {10: {"norm_rel": 1e-9, "chi_psi": 1e-8, "chi_p2_rel": 1e-8, "qy_minus_exact": 1e-8, "p2_minus_exact": 1e-8,
               "psi_g_s": 1e-8, "g_identity": 1e-6, "ortho_arb": 1e-20},
          8: {"norm_rel": 5e-8, "chi_psi": 1e-6, "chi_p2_rel": 1e-6, "qy_minus_exact": 1e-6, "p2_minus_exact": 1e-6,
              "psi_g_s": 1e-6, "g_identity": 2e-5, "ortho_arb": 1e-20}}


def guards(row):
    """The names of the per-row guards (i) to (viii) of rule A1P that fail on a row (empty: all pass)."""
    lim = LIMITS[row["order"]]
    return sorted(k for k in lim if not abs(row[k]) <= lim[k])


def apply_rule_a1p(rows):
    """Rule A1P of the docstring on rows of `a1_row_p`. 'value' is None if the rule gives none."""
    by = {(r["omega"], r["order"]): r for r in rows}
    missing = [k for k in NEED if k not in by]
    bad = {str(k): guards(by[k]) for k in NEED if k in by and guards(by[k])}
    if missing or bad:
        return {"value": None, "why": {"missing rows": missing, "failed guards": bad}}
    gap_plain = {om: abs(by[(om, 10)]["A1_plain"] - by[(om, 10)]["A1"]) for om in (6, 8, TOP)}
    gap_s = {om: abs(by[(om, 10)]["A1_s"] - by[(om, 10)]["A1"]) for om in (6, 8, TOP)}
    if not (gap_plain[TOP] < gap_plain[6] and gap_s[TOP] < gap_s[6]):
        return {"value": None, "why": {"missing rows": [], "failed guards": {"routes": {"plain": gap_plain, "s": gap_s}}}}
    top = by[(TOP, 10)]
    v = top["A1"]
    u_basis = 2 * abs(v - by[(TOP - 2, 10)]["A1"])
    u_quad = abs(v - by[(TOP, 8)]["A1"])
    u_routes = gap_s[TOP]
    return {"value": v, "u": u_basis + u_quad + u_routes, "u_basis": u_basis, "u_quadrature": u_quad, "u_routes": u_routes,
            "label": "estimate; rule A1P of el1_p_a1.py: the route 'parts' at Omega = 10, order 10; u = twice the change "
                     "from Omega = 8, plus the change from order 8, plus |route 's' - route 'parts'| at the value's row",
            "steps": {"Omega %d -> %d (order 10)" % (a, a + 2): by[(a + 2, 10)]["A1"] - by[(a, 10)]["A1"] for a in (6, 8)},
            "plain_minus_parts": {str(om): by[(om, 10)]["A1_plain"] - by[(om, 10)]["A1"] for om in (6, 8, TOP)},
            "s_minus_parts": {str(om): by[(om, 10)]["A1_s"] - by[(om, 10)]["A1"] for om in (6, 8, TOP)},
            "psi_g_parts": {str(om): by[(om, 10)]["psi_g_parts"] for om in (6, 8, TOP)},
            "delta2E_P2_G_P2": top["delta2E"], "P2": top["P2_exact"],
            "guards_at_the_value_row": {k: top[k] for k in LIMITS[10]}}


def smoke_view(row):
    """What --smoke may show of a row: its shape, the guard quantities, and differences between routes. No A_1."""
    out = {k: row[k] for k in ("omega", "N", "order", "points", "seconds")}
    out.update({k: row[k] for k in GUARD_KEYS})
    out["plain_minus_parts"] = row["A1_plain"] - row["A1"]
    out["s_minus_parts"] = row["A1_s"] - row["A1"]
    return out


def check():
    for l in (0, 1, 2):
        ha, g = partial_wave(l)
        print("l = %d: H_A psi_l -> (%s) r^(l-3) + (%s) r^(l-2);  (H - E) q_l psi_l -> %s, %s (with ln r: %s)" % (
            l, ha[0], ha[1], g[0].subs(_L, 0), g[1].subs(_L, 0), g[1].has(_L) or g[0].has(_L)))
        for charge in (1, 2):
            res = one_electron(charge, l)
            print("  Z = %d: A_1 plain %s, transformed %s; residual of chi %s; <chi|psi> %s; H_A psi below psi/r: %s; "
                  "H_A psi - g below psi/r: %s" % (charge, res["plain"], res["transformed"], res["residual"],
                                                     res["chi_psi"], res["singular_HA"], res["singular_rest"]))
    for l in (1, 2):
        e4, a1, _ = closed_form(l)
        print("closed form, l = %d: E4 = %s, A_1 = 2 Z dE4/dZ = %s" % (l, e4, a1))
    for l in (0, 1, 2):
        w, g = partial_wave_w(l)
        print("W, l = %d: W psi_l -> (%s) r^(l-3) + (%s) r^(l-2);  (H - E) q^W_l psi_l -> %s, %s%s" % (
            l, w[0], w[1], g[0].subs(_L, 0), g[1].subs(_L, 0),
            "" if l == 0 else ";  W psi - (H - E)(psi/r) on the nodeless function: %s" % w_identity(2, l)))
    for l in (1, 2):
        for charge in (1, 2):
            res = one_electron_s2(charge, l)
            print("S_2, l = %d, Z = %d: W side %s, H_A side %s; residuals %s, %s; phi_A %s; <H_A> %s; <W> %s" % (
                l, charge, res["S2_W_side"], res["S2_HA_side"], res["residual_W"], res["residual_HA"], res["phi_A"],
                res["HA_mean"], res["W_mean"]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="the exact one-electron tests (SymPy)")
    ap.add_argument("--smoke", action="store_true", help="helium 2^3P, Omega = 4, order 6: guards and route differences only")
    ap.add_argument("--omega", type=int, default=4)
    ap.add_argument("--order", type=int, default=6)
    ap.add_argument("--rows", action="store_true", help="rows of rule A1P: --omegas (one per call is best) and --orders")
    ap.add_argument("--omegas", type=int, nargs="+", default=[6])
    ap.add_argument("--orders", type=int, nargs="+", default=[10])
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--assemble", nargs="+", help="row files of --rows: apply rule A1P and write --out")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.assemble:
        rows = [r for f in args.assemble for r in json.loads(pathlib.Path(f).read_text())["rows"]]
        rows.sort(key=lambda r: (r["omega"], r["order"]))
        out = {"state": "2^3P", "quantity": "A_1 (YPP18 label A1; a.u.)", "rule": apply_rule_a1p(rows), "rows": rows}
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        print(json.dumps(out["rule"], indent=1))
    elif args.rows:
        from states import solve_state
        rows = []
        for omega in args.omegas:
            st = solve_state("2^3P", omega)
            prep = prepare_p(st, workers=args.workers)
            for n in args.orders:
                rows.append(a1_row_p(st, n, prep=prep))
                print(json.dumps({"omega": omega, "order": n, "failed guards": guards(rows[-1]) if n in LIMITS else None,
                                  "seconds": rows[-1]["seconds"]}), flush=True)
                pathlib.Path(args.out).write_text(json.dumps({"state": "2^3P", "rows": rows}, indent=1) + "\n")
    elif args.check:
        check()
    elif args.smoke:
        from states import solve_state
        print(json.dumps(smoke_view(a1_row_p(solve_state("2^3P", args.omega), args.order)), indent=1))
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
