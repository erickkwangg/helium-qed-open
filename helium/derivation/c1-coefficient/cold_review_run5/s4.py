"""Task (4): dS/dlambda at lambda=0 for S = <(d1+d2) phi|R|X phi>/<phi|phi>, 1s2p 3P (M_L=1).

Representation: (0,1)+(1,0) antisymmetric sector  <->  f(r1,r2), r1 = s-electron, r2 = p-electron,
  Psi_f = [f(r1,r2) Y00(1) Y11(2) - f(r2,r1) Y11(1) Y00(2)]/sqrt2 ,  <f|g> = int f g r1^2 r2^2.
  H0 -> h_0(r1) + h_1(r2);   V=1/r12 block -> (Vf)(r1,r2) = f(r1,r2)/r> - (1/3) (r</r>^2) f(r2,r1)
  A = d3(r1)+d3(r2) -> delta^3 on the s electron;  X -> 1/(4 r2^3)
Exact first-order functions (Dalgarno-Lewis):
  alpha = G'_s (delta^3 - 1/pi) R10 = (1/pi)(r + ln r - 1/(2r) - cA) R10,  cA = <1s|r+ln r-1/(2r)|1s>
  beta  = G'_p (1/(4r^3) - 1/96) R21 = (1/48)(r + 4 ln r - 12/r - cX) R21, cX = <2p|r+4ln r-12/r|2p>
Third-order formula (checked on matrices in toy_check.py), with interchange for the separable part:
  dS/dl = <V phi0 | alpha x beta> + <alpha x R21 | V - E1 | R10 x beta>
        = 2 D - (X1 + X2)/3
"""
import sympy as sp
import mpmath as mp

r = sp.symbols('r', positive=True)
g = sp.EulerGamma
R10 = 2 * sp.exp(-r)
R21 = r * sp.exp(-r / 2) / (2 * sp.sqrt(6))

def h(l, u):
    return -sp.Rational(1, 2) * (sp.diff(u, r, 2) + 2 * sp.diff(u, r) / r) + sp.Rational(l * (l + 1), 2) * u / r**2 - u / r

def ip(a, b):
    return sp.simplify(sp.integrate(sp.expand(a * b * r**2), (r, 0, sp.oo)))

print('norms:', ip(R10, R10), ip(R21, R21))
print('<1s|delta^3|1s> =', sp.simplify((R10.subs(r, 0) / sp.sqrt(4 * sp.pi))**2), '(expect 1/pi)')
print('<2p| 1/(4 r^3) |2p> =', ip(R21, R21 / (4 * r**3)), '(expect 1/96)')

cA = ip(R10, R10 * (r + sp.log(r) - 1 / (2 * r)))
cX = ip(R21, R21 * (r + 4 * sp.log(r) - 12 / r))
print('cA =', sp.simplify(cA), ' cX =', sp.simplify(cX))
alpha = (r + sp.log(r) - 1 / (2 * r) - cA) * R10 / sp.pi
beta = (r + 4 * sp.log(r) - 12 / r - cX) * R21 / 48
# ODE checks (r>0)
res_a = sp.simplify(-sp.Rational(1, 2) * alpha - h(0, alpha) - (-(1 / sp.pi) * R10))
res_b = sp.simplify(-sp.Rational(1, 8) * beta - h(1, beta) - (1 / (4 * r**3) - sp.Rational(1, 96)) * R21)
print('(e0-h0)alpha + R10/pi =', res_a, ';  (e0-h1)beta - (W-<W>)R21 =', res_b)
print('orthogonality <alpha|R10> =', ip(alpha, R10), ' <beta|R21> =', ip(beta, R21))
# delta normalisation: alpha ~ c/r near 0 -> distributional (1/2)lap gives -(c/2) d ; need (1/4pi) R10(0) d = d/(2pi)
c = sp.limit(alpha * r, r, 0)
print('alpha ~ c/r, c =', c, ' -> delta coefficient -(c/2) =', -c / 2, ' needed', R10.subs(r, 0) / (4 * sp.pi))
print('beta(0) =', sp.limit(beta, r, 0))

# E1 check (J - K)
mp.mp.dps = 30
fR10 = sp.lambdify(r, R10, 'mpmath'); fR21 = sp.lambdify(r, R21, 'mpmath')
fal = sp.lambdify(r, alpha, 'mpmath'); fbe = sp.lambdify(r, beta, 'mpmath')

def dbl(F, G, kind):
    """int int F(r1) G(r2) ker(r1,r2) r1^2 r2^2 dr1 dr2 ; kind 'D': 1/r>, 'K': r</r>^2"""
    def inner(r1):
        if kind == 'D':
            lo = mp.quad(lambda t: G(t) * t**2, [0, r1]) / r1
            hi = mp.quad(lambda t: G(t) * t, [r1, mp.inf])
        else:
            lo = mp.quad(lambda t: G(t) * t**3, [0, r1]) / r1**2
            hi = mp.quad(lambda t: G(t), [r1, mp.inf]) * r1
        return F(r1) * r1**2 * (lo + hi)
    return mp.quad(inner, [0, 1, 4, 12, mp.inf])

J = dbl(lambda x: fR10(x)**2, lambda x: fR21(x)**2, 'D')
K = dbl(lambda x: fR10(x) * fR21(x), lambda x: fR10(x) * fR21(x), 'K') / 3
print('J =', J, ' 59/243 =', mp.mpf(59) / 243)
print('K =', K, ' 112/6561 =', mp.mpf(112) / 6561)
print('E1 = J-K =', J - K, ' 1481/6561 =', mp.mpf(1481) / 6561)

D = dbl(lambda x: fal(x) * fR10(x), lambda x: fR21(x) * fbe(x), 'D')
X1 = dbl(lambda x: fal(x) * fR21(x), lambda x: fR10(x) * fbe(x), 'K')
X2 = dbl(lambda x: fal(x) * fbe(x), lambda x: fR21(x) * fR10(x), 'K')
res = 2 * D - (X1 + X2) / 3
print('D  =', D)
print('X1 =', X1)
print('X2 =', X2)
print('dS/dlambda = 2D - (X1+X2)/3 =', res)
print('times pi =', res * mp.pi)
