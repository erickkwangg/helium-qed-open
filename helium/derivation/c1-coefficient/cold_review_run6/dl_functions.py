"""
Cold recomputation, step 1: one-electron Dalgarno-Lewis-type functions (exact, SymPy).

Z = 1 hydrogenic orbitals phi = R_nl(r) Y_lm.  The leading-order operator h_R0 acting on a
product phi_a(1) phi_b(2) with E0 = eps_a + eps_b reduces to O_a(1) + O_b(2), where for an
orbital of energy eps (radial part R, angular momentum l):

    O R = -(1/2)(eps + 1/r)^2 R - (1/4) R'(r) / r^2          [(r.grad)/r^3 = (1/r^2) d/dr]

(the cross term -(A B) of -(1/2)(A+B)^2, A = eps_a + 1/r1, B = eps_b + 1/r2, cancels against
(1/4) lap1 lap2 = (1/4)(-2A)(-2B) = A B; re-verified on the full two-electron functions in
two_electron_check.py).

For each orbital we solve exactly, in closed form,
    (eps - h_l) G = O R - c R,      c = <R|O|R>,     <R|G> = 0,
with G regular at r = 0 and decaying at infinity.  Construction: G = F R with
(r^2 R^2 F')' = 2 r^2 R (O R - c R), integrated from 0 (regularity at the origin).
All checks below are exact symbolic identities (residual of the ODE == 0, overlap == 0).

Every radial function is stored as exp(-a r) * (P0(r) + P1(r) ln r), P0, P1 Laurent polynomials.
"""
import pickle
import sympy as sp

r = sp.symbols('r', positive=True)
EG = sp.EulerGamma


def lap_l(G, l):
    return sp.diff(G, r, 2) + 2 * sp.diff(G, r) / r - l * (l + 1) * G / r**2


def h_l(G, l):
    return -sp.Rational(1, 2) * lap_l(G, l) - G / r


# R = exp(-r/n) * S(r)
ORBS = {
    '1s': dict(S=sp.Integer(2), eps=-sp.Rational(1, 2), l=0, n=1),
    '2s': dict(S=(1 - r / 2) / sp.sqrt(2), eps=-sp.Rational(1, 8), l=0, n=2),
    '2p': dict(S=r / (2 * sp.sqrt(6)), eps=-sp.Rational(1, 8), l=1, n=2),
}
EXPECT_C = {'1s': -sp.Rational(1, 8), '2s': -sp.Rational(5, 128), '2p': -sp.Rational(7, 384)}


def strip_exp(expr, a):
    """expr = exp(-a r)*(P0 + P1 ln r)  ->  (P0, P1) as cancelled rational functions."""
    e = sp.expand(sp.powsimp(sp.expand(expr * sp.exp(a * r)), combine='exp'))
    e = sp.expand(e)
    assert not e.has(sp.exp(r)) and not e.has(sp.exp(-r)), e
    P1 = sp.cancel(e.coeff(sp.log(r), 1))
    P2 = e.coeff(sp.log(r), 2)
    assert P2 == 0
    P0 = sp.cancel(sp.expand(e - P1 * sp.log(r)))
    assert not P0.has(sp.log(r))
    return P0, P1


def int_exp_laurent_log(P, k, beta):
    """exact  int_0^oo exp(-beta r) P(r) (ln r)^k dr  for polynomial P (k = 0, 1)."""
    P = sp.Poly(sp.expand(P), r)
    tot = 0
    for (m,), cf in P.terms():
        base = sp.factorial(m) / beta**(m + 1)
        if k == 0:
            tot += cf * base
        else:
            tot += cf * base * (sp.harmonic(m) - EG - sp.log(beta))
    return sp.nsimplify(sp.expand(tot)) if False else sp.expand(tot)


def solve_orbital(name):
    d = ORBS[name]
    S, eps, l, n = d['S'], d['eps'], d['l'], d['n']
    a = sp.Rational(1, n)
    R = sp.exp(-a * r) * S
    beta = 2 * a
    # sanity: normalisation and eigen-equation
    assert sp.simplify(int_exp_laurent_log(r**2 * S**2, 0, beta) - 1) == 0
    p0, p1 = strip_exp(h_l(R, l) - eps * R, a)
    assert p0 == 0 and p1 == 0
    OR = -sp.Rational(1, 2) * (eps + 1 / r)**2 * R - sp.Rational(1, 4) * sp.diff(R, r) / r**2
    OR0, OR1 = strip_exp(OR, a)              # O R = exp(-a r) * OR0
    assert OR1 == 0
    c = sp.simplify(int_exp_laurent_log(sp.cancel(r**2 * S * OR0), 0, beta))
    assert sp.simplify(c - EXPECT_C[name]) == 0, (name, c)
    rhs0 = sp.cancel(OR0 - c * S)            # rhs = exp(-a r) * rhs0
    # N(r) = int_0^r 2 s^2 R rhs ds = int_0^r exp(-beta s) P(s) ds,  P polynomial
    P = sp.Poly(sp.cancel(2 * r**2 * S * rhs0), r)
    assert all(m >= 0 for (m,) in P.monoms())
    # antiderivative -exp(-beta r) Q(r), Q = sum_k P^(k)/beta^(k+1)
    Q = 0
    Pk = P.as_expr()
    k = 0
    while Pk != 0:
        Q += Pk / beta**(k + 1)
        Pk = sp.diff(Pk, r)
        k += 1
    Q = sp.expand(Q)
    Q0 = Q.subs(r, 0)
    assert sp.simplify(Q0) == 0, ('rhs not orthogonal to R', Q0)   # N(inf) = Q(0) = 0
    # N(r) = Q(0) - exp(-beta r) Q(r) = -exp(-beta r) Q(r)
    w = sp.cancel(-Q / (r**2 * S**2))         # F' (rational)
    F = sp.integrate(sp.apart(w, r), r)
    # orthogonalise: G = (F + C) R
    G0 = sp.expand(F * S)                     # G*exp(a r) without the constant
    g0p, g0l = sp.cancel(G0.coeff(sp.log(r), 0)), sp.cancel(G0.coeff(sp.log(r), 1))
    assert not sp.cancel(g0p).has(sp.log(r))
    ov = (int_exp_laurent_log(sp.cancel(r**2 * S * g0p), 0, beta)
          + int_exp_laurent_log(sp.cancel(r**2 * S * g0l), 1, beta))
    Cc = sp.simplify(-ov / int_exp_laurent_log(sp.expand(r**2 * S**2), 0, beta))
    P0 = sp.cancel(g0p + Cc * S)
    P1 = sp.cancel(g0l)
    G = sp.exp(-a * r) * (P0 + P1 * sp.log(r))
    # ---- exact checks ----
    q0, q1 = strip_exp(eps * G - h_l(G, l) - sp.exp(-a * r) * rhs0, a)
    resid = (sp.simplify(q0), sp.simplify(q1))
    orth = sp.simplify(int_exp_laurent_log(sp.cancel(r**2 * S * P0), 0, beta)
                       + int_exp_laurent_log(sp.cancel(r**2 * S * P1), 1, beta))
    return dict(S=S, a=a, eps=eps, l=l, n=n, c=c, rhs0=rhs0, w=w, F=F, Cconst=Cc,
                P0=sp.expand(P0), P1=sp.expand(P1), resid=resid, orth=orth)


if __name__ == '__main__':
    out = {}
    for name in ['1s', '2s', '2p']:
        res = solve_orbital(name)
        out[name] = res
        print(f'--- {name}:  eps = {res["eps"]},  c = <O> = {res["c"]}')
        print('   F\' =', res['w'], '    F =', res['F'])
        print('   orth. const C =', res['Cconst'], '=', sp.N(res['Cconst'], 20))
        print('   G = exp(-r/%d) * (P0 + P1 ln r):' % res['n'])
        print('      P0 =', res['P0'])
        print('      P1 =', res['P1'])
        print('   exact ODE residual (non-log, log parts):', res['resid'])
        print('   exact overlap <R|G>                     :', res['orth'])
        Gexpr = sp.exp(-res['a'] * r) * (res['P0'] + res['P1'] * sp.log(r))
        print('   G near r=0:', sp.series(Gexpr, r, 0, 1).removeO())
    with open('/tmp/cold_review_run6/dl_functions.pkl', 'wb') as f:
        pickle.dump({k: dict(S=sp.srepr(v['S']), a=sp.srepr(v['a']), P0=sp.srepr(v['P0']),
                             P1=sp.srepr(v['P1']), c=sp.srepr(v['c']), eps=sp.srepr(v['eps']),
                             l=v['l'], n=v['n']) for k, v in out.items()}, f)
    print('saved dl_functions.pkl')
