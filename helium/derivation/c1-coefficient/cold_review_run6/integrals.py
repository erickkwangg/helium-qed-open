"""
Cold recomputation, step 3: the two-electron integrals (semi-analytic, mpmath, 40 digits).

M-averaged (the result is M independent) product of the antisymmetric functions:
    psi0* chi  ->  (1/(32 pi^2)) [ D - x E ]          (2^3P; x = cos theta_12)
    psi0* chi  ->  (1/(32 pi^2)) [ D - E ]            (2^3S; all s waves)
with  D = a1 b2 c12 + b1 a2 c21,  E = a1 b2 c21 + b1 a2 c12,
      a = R_1s, b = R_2s or R_2p,  c12 = G_1s(r1) b(r2) + a(r1) G_b(r2),  c21 = c12(r1<->r2).
d^3r1 d^3r2 -> 8 pi^2 r1^2 r2^2 dr1 dr2 dx, and the exact x integrals
    int_{-1}^{1} dx r12^-3        = 2 / (r>(r>^2 - r<^2))      =: 2 K_D   (divergent at r1=r2)
    int_{-1}^{1} dx (1-x) r12^-3  = 2 / (r>^2 (r1 + r2))       =: 2 K_E   (finite)
    int_{-1}^{1} dx r12^-1 = 2/r>,     int_{-1}^{1} dx x r12^-1 = 2 r< / (3 r>^2)
give (D - E vanishes like (r1-r2)^2 on the diagonal, so every integral below converges):
    S(2^3S) = int_{r1<r2} r1^2 r2^2 (D-E) K_D
    S(2^3P) = int_{r1<r2} r1^2 r2^2 [ (D-E) K_D + E K_E ]
Region r1 < r2 (the integrands are symmetric): r1 = t rho, r2 = rho.  Every function is a
sum of  r^p (ln r)^k exp(-alpha r), so the rho integral is done in closed form
    int_0^oo rho^s e^{-lam rho} (ln rho)^j = Gamma(s+1)/lam^(s+1) * {1, psi - ln lam,
                                               (psi - ln lam)^2 + psi'}   (psi at s+1)
with lam = alpha1 t + alpha2, leaving a 1D integral over t in [0,1] done by mpmath quad.
"""
import sys
sys.path.insert(0, '/tmp/cold_review_run6')
import itertools
import mpmath as mp
import sympy as sp
from common import load, terms_of, r

mp.mp.dps = 40
FN = load()


# ---------------- term algebra ----------------
def one(name, which):
    d = FN[name]
    expr = d['R'] if which == 'R' else d['G']
    return [(cf, p, k, d['a']) for cf, p, k, _ in terms_of(expr, d['a'])]


def prod(f, g):
    """f(r1) g(r2) -> two-electron term dict  {(p1,k1,a1,p2,k2,a2): coef}  (exact coefs)."""
    out = {}
    for (cf, p1, k1, a1), (cg, p2, k2, a2) in itertools.product(f, g):
        key = (p1, k1, a1, p2, k2, a2)
        out[key] = out.get(key, 0) + cf * cg
    return out


def swap(F):
    return {(k[3], k[4], k[5], k[0], k[1], k[2]): v for k, v in F.items()}


def add(*Fs, signs=None):
    out = {}
    signs = signs or [1] * len(Fs)
    for s, F in zip(signs, Fs):
        for k, v in F.items():
            out[k] = out.get(k, 0) + s * v
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def mul(F, G):
    out = {}
    for (k1, v1), (k2, v2) in itertools.product(F.items(), G.items()):
        key = (k1[0] + k2[0], k1[1] + k2[1], k1[2] + k2[2], k1[3] + k2[3], k1[4] + k2[4], k1[5] + k2[5])
        out[key] = out.get(key, 0) + v1 * v2
    return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}


def to_mp(F):
    return [(mp.mpf(str(sp.N(v, 60))), k[0], k[1], mp.mpf(sp.Rational(k[2]).p) / sp.Rational(k[2]).q,
             k[3], k[4], mp.mpf(sp.Rational(k[5]).p) / sp.Rational(k[5]).q) for k, v in F.items()]


# ---------------- region integral ----------------
def rho_int(s, lam, j):
    g = mp.gamma(s + 1) / lam**(s + 1)
    if j == 0:
        return g
    L = mp.digamma(s + 1) - mp.log(lam)
    if j == 1:
        return g * L
    if j == 2:
        return g * (L**2 + mp.psi(1, s + 1))
    raise ValueError


def t_integrand(Fm, q, kt):
    def f(t):
        if t <= 0 or t >= 1:
            return mp.mpf(0)
        lt = mp.log(t)
        tot = mp.mpf(0)
        for cf, p1, k1, a1, p2, k2, a2 in Fm:
            s = 5 - q + p1 + p2
            lam = a1 * t + a2
            acc = mp.mpf(0)
            for j in range(k1 + 1):
                acc += mp.binomial(k1, j) * lt**(k1 - j) * rho_int(s, lam, j + k2)
            tot += cf * t**(2 + p1) * acc
        return tot * kt(t)
    return f


KD = lambda t: 1 / (1 - t * t)
KE = lambda t: 1 / (1 + t)
ONE = lambda t: mp.mpf(1)
DIP = lambda t: t / 3


def region(F, q, kt, method='tanh-sinh', pts=(0, mp.mpf(1) / 2, 1)):
    Fm = to_mp(F)
    return mp.quad(t_integrand(Fm, q, kt), list(pts), method=method, maxdegree=10)


# ---------------- states ----------------
def build(state):
    bname = '2s' if state == 'S' else '2p'
    a, b = one('1s', 'R'), one(bname, 'R')
    Ga, Gb = one('1s', 'G'), one(bname, 'G')
    ab = prod(a, b)
    ba = swap(ab)
    c12 = add(prod(Ga, b), prod(a, Gb))
    c21 = swap(c12)
    D = add(mul(ab, c12), mul(ba, c21))
    E = add(mul(ab, c21), mul(ba, c12))
    D0 = add(mul(ab, ab), mul(ba, ba))      # chi -> psi0
    E0 = add(mul(ab, ba), mul(ba, ab))
    return D, E, D0, E0


def evaluate(state, method='tanh-sinh', pts=(0, mp.mpf(1) / 2, 1)):
    D, E, D0, E0 = build(state)
    DmE, DmE0 = add(D, E, signs=[1, -1]), add(D0, E0, signs=[1, -1])
    res = {}
    if state == 'S':
        res['norm'] = region(DmE0, 0, ONE, method, pts)
        res['overlap'] = region(DmE, 0, ONE, method, pts)
        res['r12^-1'] = region(DmE0, 1, ONE, method, pts)
        res['r12^-3 psi0'] = region(DmE0, 3, KD, method, pts)
        res['S_R3'] = region(DmE, 3, KD, method, pts)
    else:
        res['norm'] = region(D0, 0, ONE, method, pts)
        res['overlap'] = region(D, 0, ONE, method, pts)
        res['r12^-1'] = region(D0, 1, ONE, method, pts) - region(E0, 1, DIP, method, pts)
        res['r12^-3 psi0'] = region(DmE0, 3, KD, method, pts) + region(E0, 3, KE, method, pts)
        res['S_R3'] = region(DmE, 3, KD, method, pts) + region(E, 3, KE, method, pts)
    return res


if __name__ == '__main__':
    exact_r12 = {'S': mp.mpf(137) / 729, 'P': mp.mpf(1481) / 6561}
    for state in ['S', 'P']:
        r_ts = evaluate(state)
        r_gl = evaluate(state, method='gauss-legendre', pts=(0, mp.mpf(1) / 4, mp.mpf(1) / 2, mp.mpf(3) / 4, 1))
        print(f'===== 2^3{state} =====')
        for k in r_ts:
            print(f'  {k:12s}  tanh-sinh: {mp.nstr(r_ts[k], 25):>32s}   gauss-leg: {mp.nstr(r_gl[k], 25):>32s}'
                  f'   diff {mp.nstr(abs(r_ts[k] - r_gl[k]), 3)}')
        print(f'  <1/r12> exact (J-K) = {mp.nstr(exact_r12[state], 25)}, '
              f'diff {mp.nstr(r_ts["r12^-1"] - exact_r12[state], 3)}')
