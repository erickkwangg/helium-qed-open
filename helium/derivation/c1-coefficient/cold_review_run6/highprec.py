"""
Optional extra: S_R3 at 60 digits (same semi-analytic route as integrals.py, faster integrand,
tanh-sinh at higher degree) to (i) bound the quadrature error of the 40-digit run and
(ii) look for a closed form with PSLQ in the basis {1, ln2, ln3, pi^2, ln^2 2, ln2 ln3, ln^2 3,
Li2(1/3)}  (Euler's gamma cancels analytically: every ln r enters as ln r + gamma).
"""
import sys
sys.path.insert(0, '/tmp/cold_review_run6')
import functools
import mpmath as mp
import sympy as sp
import integrals as I

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 60
mp.mp.dps = DPS


@functools.lru_cache(maxsize=None)
def gconst(s):
    return mp.gamma(s + 1), mp.digamma(s + 1), mp.psi(1, s + 1)


def fast_integrand(F, q, kt):
    Fm = [(mp.mpf(str(sp.N(v, DPS + 20))), k[0], k[1], mp.mpf(sp.Rational(k[2]).p) / sp.Rational(k[2]).q,
           k[3], k[4], mp.mpf(sp.Rational(k[5]).p) / sp.Rational(k[5]).q) for k, v in F.items()]

    def f(t):
        if t <= 0 or t >= 1:
            return mp.mpf(0)
        lt = mp.log(t)
        tot = mp.mpf(0)
        cache = {}
        for cf, p1, k1, a1, p2, k2, a2 in Fm:
            s = 5 - q + p1 + p2
            key = (a1, a2)
            if key not in cache:
                lam = a1 * t + a2
                cache[key] = (lam, mp.log(lam))
            lam, llam = cache[key]
            g, dg, tg = gconst(s)
            base = g / lam**(s + 1)
            L = dg - llam
            Ij = [base, base * L, base * (L * L + tg)]
            acc = mp.mpf(0)
            for j in range(k1 + 1):
                acc += mp.binomial(k1, j) * lt**(k1 - j) * Ij[j + k2]
            tot += cf * t**(2 + p1) * acc
        return tot * kt(t)
    return f


def SR3(state, maxdegree):
    D, E, D0, E0 = I.build(state)
    DmE = I.add(D, E, signs=[1, -1])
    pts = [0, mp.mpf(1) / 2, 1]
    val = mp.quad(fast_integrand(DmE, 3, I.KD), pts, maxdegree=maxdegree)
    if state == 'P':
        val += mp.quad(fast_integrand(E, 3, I.KE), pts, maxdegree=maxdegree)
    return val


if __name__ == '__main__':
    ref40 = {'S': mp.mpf('0.008606015625345823693840422'), 'P': mp.mpf('0.01127913991382735617727838')}
    l2, l3 = mp.log(2), mp.log(3)
    print(f'working precision {DPS} digits')
    basis_names = ['1', 'ln2', 'ln3', 'pi^2', 'ln2^2', 'ln2*ln3', 'ln3^2', 'Li2(1/3)']
    basis = [mp.mpf(1), l2, l3, mp.pi**2, l2**2, l2 * l3, l3**2, mp.polylog(2, mp.mpf(1) / 3)]
    for state in ['S', 'P']:
        v1 = SR3(state, 8)
        v2 = SR3(state, 10)
        print(f'2^3{state}: S_R3 ({DPS} dps, degree 8 ) = {mp.nstr(v1, 50)}')
        print(f'2^3{state}: S_R3 ({DPS} dps, degree 10) = {mp.nstr(v2, 50)}')
        print(f'        |deg8 - deg10| = {mp.nstr(abs(v1 - v2), 3)},  |this run - 40dps run| = {mp.nstr(abs(v2 - ref40[state]), 3)}')
        mp.mp.dps = DPS - 5
        rel = mp.pslq([v2] + basis, maxcoeff=10**12, maxsteps=10**7)
        mp.mp.dps = DPS
        if rel:
            expr = ' + '.join(f'({-c}/{rel[0]})*{n}' for c, n in zip(rel[1:], basis_names) if c)
            chk = -sum(c * b for c, b in zip(rel[1:], basis)) / rel[0]
            print(f'        PSLQ: S_R3 = {expr}')
            print(f'        check: closed form - value = {mp.nstr(chk - v2, 3)}')
        else:
            print('        PSLQ: no relation found')
