"""Independent numerical route for the task-(4) double integrals (cross-check of s4.py).

Each radial factor is expanded into terms c r^n e^{-a r} (ln r)^m.  Region r2<r1: r2 = t r1; region
r1<r2: r1 = t r2.  The scaled radial integral is done in closed form
  int_0^inf r^N e^{-c r} (ln r)^m dr = d^m/ds^m [Gamma(s) c^{-s}] at s=N+1,
and the remaining t-integral over [0,1] by tanh-sinh quadrature at high precision.
"""
import sympy as sp
import mpmath as mp
from math import comb

import sys; mp.mp.dps = int(sys.argv[1])
r = sp.symbols('r', positive=True)
R10 = 2 * sp.exp(-r)
R21 = r * sp.exp(-r / 2) / (2 * sp.sqrt(6))
cA = sp.Rational(5, 2) - sp.EulerGamma - sp.log(2)
cX = sp.Rational(31, 3) - 4 * sp.EulerGamma
alpha = (r + sp.log(r) - 1 / (2 * r) - cA) * R10 / sp.pi
beta = (r + 4 * sp.log(r) - 12 / r - cX) * R21 / 48

def terms(expr):
    e = sp.expand(sp.powsimp(sp.expand(expr * r**2)))
    out = []
    for t in sp.Add.make_args(e):
        c = sp.Integer(1); n = 0; a = sp.Integer(0); m = 0
        for f in sp.Mul.make_args(t):
            if f.func == sp.exp:
                av = sp.simplify(-f.args[0] / r)
                assert not av.has(r), f
                a += av
            elif f == r:
                n += 1
            elif f.is_Pow and f.base == r:
                n += int(f.exp)
            elif f == sp.log(r):
                m += 1
            elif f.is_Pow and f.base == sp.log(r):
                m += int(f.exp)
            else:
                assert not f.has(r), f
                c *= f
        assert n >= 0, (t, n)
        out.append((mp.mpf(sp.N(c, mp.mp.dps + 20)), n, mp.mpf(sp.N(a, mp.mp.dps + 20)), m))
    return out

def Mr(N, c, m):
    # int_0^inf r^N e^{-c r} (ln r)^m dr
    s = N + 1
    G = mp.gamma(s) / c**s
    if m == 0:
        return G
    L = mp.digamma(s) - mp.log(c)
    if m == 1:
        return G * L
    if m == 2:
        return G * (L**2 + mp.psi(1, s))
    if m == 3:
        return G * (L**3 + 3 * L * mp.psi(1, s) + mp.psi(2, s))
    raise ValueError

def pair(T1, T2, e):
    """sum over terms of int int F(r1)G(r2) r1^{-1} t^e ... ; kernel 1/r> (e=0) or r</r>^2 (e=1).
    T1, T2 already include r^2 measure factors."""
    tot = mp.mpf(0)
    for (c1, n1, a1, m1) in T1:
        for (c2, n2, a2, m2) in T2:
            N = n1 + n2
            # region r2 < r1 : r2 = t r1 ; kernel = t^e / r1 ; dr2 = r1 dt
            def f_lo(t):
                s = mp.mpf(0)
                for j in range(m2 + 1):
                    s += comb(m2, j) * (mp.log(t)**(m2 - j) if m2 - j else 1) * Mr(N, a1 + a2 * t, m1 + j)
                return t**(n2 + e) * s
            # region r1 < r2 : r1 = t r2 ; kernel = t^e / r2 ; dr1 = r2 dt
            def f_hi(t):
                s = mp.mpf(0)
                for j in range(m1 + 1):
                    s += comb(m1, j) * (mp.log(t)**(m1 - j) if m1 - j else 1) * Mr(N, a2 + a1 * t, m2 + j)
                return t**(n1 + e) * s
            tot += c1 * c2 * (mp.quad(f_lo, [0, 1]) + mp.quad(f_hi, [0, 1]))
    return tot

TR10, TR21 = terms(R10), terms(R21)
J = pair(terms(R10**2), terms(R21**2), 0)
print('J =', J, ' vs 59/243 =', mp.mpf(59) / 243)
K = pair(terms(R10 * R21), terms(R10 * R21), 1) / 3
print('K =', K, ' vs 112/6561 =', mp.mpf(112) / 6561)
D = pair(terms(alpha * R10), terms(R21 * beta), 0)
X1 = pair(terms(alpha * R21), terms(R10 * beta), 1)
X2 = pair(terms(alpha * beta), terms(R21 * R10), 1)
res = 2 * D - (X1 + X2) / 3
print('D  =', D); print('X1 =', X1); print('X2 =', X2)
print('dS/dlambda =', res)
print('dS/dlambda * pi =', res * mp.pi)
# PSLQ attempt for a closed form of pi * dS/dlambda
v = res * mp.pi
L2, L3 = mp.log(2), mp.log(3)
basis = [v, mp.mpf(1), L2, L3, L2**2, L2*L3, L3**2, mp.pi**2, mp.polylog(2, mp.mpf(1)/3), mp.euler]
names = ['v', '1', 'ln2', 'ln3', 'ln2^2', 'ln2ln3', 'ln3^2', 'pi^2', 'Li2(1/3)', 'gamma']
rel = mp.pslq(basis, maxcoeff=10**12, maxsteps=10**6)
print('PSLQ relation:', rel and list(zip(names, rel)))
