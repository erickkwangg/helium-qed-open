"""
Optional extra: exact closed form of <psi0| r12^-3 |psi0> (no logarithms in psi0, so the
t integrand of integrals.py is a rational function of t; SymPy integrates it exactly).
"""
import sys
sys.path.insert(0, '/tmp/cold_review_run6')
import sympy as sp
import integrals as I

t = sp.symbols('t', positive=True)


def t_rational(F, q, kt):
    tot = 0
    for (p1, k1, a1, p2, k2, a2), cf in F.items():
        assert k1 == 0 and k2 == 0
        s = 5 - q + p1 + p2
        tot += cf * t**(2 + p1) * sp.factorial(s) / (a1 * t + a2)**(s + 1)
    return sp.cancel(sp.together(tot * kt))


for state in ['S', 'P']:
    D, E, D0, E0 = I.build(state)
    DmE0 = I.add(D0, E0, signs=[1, -1])
    f = t_rational(DmE0, 3, 1 / (1 - t**2))
    if state == 'P':
        f = sp.cancel(sp.together(f + t_rational(E0, 3, 1 / (1 + t))))
    val = sp.integrate(sp.apart(f, t), (t, 0, 1))
    val = sp.nsimplify(sp.expand_log(sp.simplify(val), force=True))
    print(f'2^3{state}: <psi0|r12^-3|psi0> = {sp.simplify(val)} = {sp.N(val, 30)}')
