"""
Cold recomputation, step 2: exact check of the two-electron first-order equation

    (E0 - H0) chi = (h_R0 - <h_R0>) psi0,         <h_R0> = c_1s + c_2l,

with the FULL operator of the problem statement applied to psi0,
    h_R0 psi0 = [ -(1/2)(E0 + 1/r1 + 1/r2)^2 - (1/4)(r1.grad1)/r1^3 - (1/4)(r2.grad2)/r2^3
                  + (1/4) lap1 lap2 ] psi0,
and chi = (1/sqrt2)(1 - P12)[G_a(1) phi_b(2) + phi_a(1) G_b(2)]  built from dl_functions.py.

Angular channels: for 2^3S all four orbitals are s waves; for 2^3P the functions are
f(r1) Y00(1) g(r2) Y1M(2) [channel A] and its mirror [channel B]; every operator above maps a
channel into itself, acting on the radial factors with lap_l (l = 0 or 1).  The angular factor
is common to both sides and is dropped.
"""
import sys
sys.path.insert(0, '/tmp/cold_review_run6')
import sympy as sp
from common import load, r

r1, r2 = sp.symbols('r1 r2', positive=True)
F = load()


def lap(f, x, l):
    return sp.diff(f, x, 2) + 2 * sp.diff(f, x) / x - l * (l + 1) * f / x**2


def check(state):
    A, B = F['1s'], F['2s' if state == 'S' else '2p']
    lb = B['l']
    E0 = A['eps'] + B['eps']
    hexp = A['c'] + B['c']
    a = lambda x: A['R'].subs(r, x)
    b = lambda x: B['R'].subs(r, x)
    Ga = lambda x: A['G'].subs(r, x)
    Gb = lambda x: B['G'].subs(r, x)
    c = lambda x, y: Ga(x) * b(y) + a(x) * Gb(y)
    s2 = sp.sqrt(2)
    if state == 'S':
        channels = [((0, 0), (a(r1) * b(r2) - b(r1) * a(r2)) / s2, (c(r1, r2) - c(r2, r1)) / s2)]
    else:
        channels = [((0, lb), a(r1) * b(r2) / s2, c(r1, r2) / s2),
                    ((lb, 0), -b(r1) * a(r2) / s2, -c(r2, r1) / s2)]
    ok = True
    for (l1, l2), Psi, X in channels:
        H0X = -sp.Rational(1, 2) * (lap(X, r1, l1) + lap(X, r2, l2)) - X / r1 - X / r2
        hR = (-sp.Rational(1, 2) * (E0 + 1 / r1 + 1 / r2)**2 * Psi
              - sp.Rational(1, 4) * sp.diff(Psi, r1) / r1**2
              - sp.Rational(1, 4) * sp.diff(Psi, r2) / r2**2
              + sp.Rational(1, 4) * lap(lap(Psi, r2, l2), r1, l1))
        res = E0 * X - H0X - (hR - hexp * Psi)
        # strip exponentials: the residual is a sum over exp(-alpha r1 - beta r2) blocks
        res = sp.expand(res)
        blocks = {}
        for term in sp.Add.make_args(res):
            ex = [f for f in sp.Mul.make_args(term) if isinstance(f, sp.exp)
                  or (isinstance(f, sp.Pow) and isinstance(f.base, sp.exp))]
            key = sp.powsimp(sp.Mul(*ex))
            blocks[key] = blocks.get(key, 0) + term / key
        for key, val in blocks.items():
            v = sp.simplify(sp.expand(val))
            print(f'   state {state}, channel (l1,l2)=({l1},{l2}), block {key}: residual -> {v}')
            ok = ok and (v == 0)
    print(f'2^3{state}: E0 = {E0}, <h_R0> = c_1s + c_2l = {hexp};  exact residual zero: {ok}')
    return ok


if __name__ == '__main__':
    assert check('S')
    assert check('P')
