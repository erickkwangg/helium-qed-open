"""ODE residual checks for alpha and beta at sample points (exact sympy derivatives, 50-digit evaluation)."""
import sympy as sp
r = sp.symbols('r', positive=True)
R10 = 2 * sp.exp(-r); R21 = r * sp.exp(-r / 2) / (2 * sp.sqrt(6))
cA = sp.Rational(5, 2) - sp.EulerGamma - sp.log(2); cX = sp.Rational(31, 3) - 4 * sp.EulerGamma
alpha = (r + sp.log(r) - 1 / (2 * r) - cA) * R10 / sp.pi
beta = (r + 4 * sp.log(r) - 12 / r - cX) * R21 / 48
def h(l, u):
    return -sp.Rational(1, 2) * (sp.diff(u, r, 2) + 2 * sp.diff(u, r) / r) + sp.Rational(l * (l + 1), 2) * u / r**2 - u / r
ra = -sp.Rational(1, 2) * alpha - h(0, alpha) + R10 / sp.pi          # (e0-h0)alpha - (0 - 1/pi) R10 for r>0
rb = -sp.Rational(1, 8) * beta - h(1, beta) - (1 / (4 * r**3) - sp.Rational(1, 96)) * R21
for x in (sp.Rational(1, 7), sp.Rational(3, 2), 5, 13):
    print('r=%s  res_alpha=%s  res_beta=%s' % (x, sp.N(ra.subs(r, x), 30), sp.N(rb.subs(r, x), 30)))
print('alpha*r at 0 ->', sp.limit(alpha * r, r, 0), '(need -1/pi: (1/2)lap(c/r) -> -(c/2) d = d/(2pi) = R10(0) d/(4pi))')
print('beta at 0 ->', sp.limit(beta, r, 0))
