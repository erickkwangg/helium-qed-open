"""
Cold recomputation, step 4: independent brute-force check (numpy, double precision).

Second code path for the two-electron integrals that does NOT use the D/E algebra, the x-kernels
K_D, K_E, the term lists or the closed-form rho integrals of integrals.py:
  * psi0 and chi are evaluated as explicit 3D functions at explicit geometries
    r1_vec = r1 z^,  r2_vec = r2 (sin th, 0, cos th); for 2^3P the M average is done as
    (1/3) sum over the three real Cartesian p orbitals (px, py, pz)  (rotation invariant);
  * integration in Hylleraas-type variables, d^3r1 d^3r2 -> 8 pi^2 r1 r2 r12 dr1 dr2 dr12,
    restricted to r1 < r2 (x2 by symmetry), r1 = t rho, r2 = rho, r12 = u rho:
        <f / r12^q> = 16 pi^2 int dt int drho int du  t u^(1-q) rho^(5-q) f,
    u in [1-t, 1+t] mapped as u = (1-t)^(1-v) (1+t)^v (resolves the r12 -> 0 corner),
    t: tanh-sinh, rho: exp-sinh, v: Gauss-Legendre.  Run at two resolutions.
Also: pointwise check of the closed-form x-kernels against mpmath quadrature.
"""
import sys
sys.path.insert(0, '/tmp/cold_review_run6')
import numpy as np
import sympy as sp
import mpmath as mp
from common import load, r

FN = load()
f_np = {k: (sp.lambdify(r, v['R'], 'numpy'), sp.lambdify(r, v['G'], 'numpy')) for k, v in FN.items()}
Y00 = 1 / np.sqrt(4 * np.pi)
CP = np.sqrt(3 / (4 * np.pi))


def tanh_sinh(h, T):
    tau = np.arange(-T, T + h / 2, h)
    s = np.pi * np.sinh(tau)
    t = 1 / (1 + np.exp(-s))
    omt = 1 / (1 + np.exp(s))          # 1 - t, accurate near t = 1
    # d t / d tau = (pi cosh tau) t (1-t)
    w = h * np.pi * np.cosh(tau) * t * omt
    return t, omt, w


def exp_sinh(h, T):
    tau = np.arange(-T, T + h / 2, h)
    rho = np.exp(np.pi / 2 * np.sinh(tau))
    w = h * (np.pi / 2) * np.cosh(tau) * rho
    return rho, w


def integrand_f(state, r1, r2, x, which):
    """M-averaged psi0 * X at geometry (r1, r2, cos th = x); X = chi or psi0."""
    R1s, G1s = f_np['1s']
    if state == 'S':
        R2, G2 = f_np['2s']
        a1, a2, b1, b2 = R1s(r1) * Y00, R1s(r2) * Y00, R2(r1) * Y00, R2(r2) * Y00
        ga1, ga2, gb1, gb2 = G1s(r1) * Y00, G1s(r2) * Y00, G2(r1) * Y00, G2(r2) * Y00
        psi = (a1 * b2 - b1 * a2) / np.sqrt(2)
        if which == 'psi':
            return psi * psi
        chi = (ga1 * b2 + a1 * gb2 - ga2 * b1 - a2 * gb1) / np.sqrt(2)
        return psi * chi
    R2, G2 = f_np['2p']
    sth = np.sqrt(np.clip(1 - x * x, 0, None))
    n1 = [np.zeros_like(x), np.zeros_like(x), np.ones_like(x)]   # unit vector of r1
    n2 = [sth, np.zeros_like(x), x]                              # unit vector of r2
    a1, a2 = R1s(r1) * Y00, R1s(r2) * Y00
    ga1, ga2 = G1s(r1) * Y00, G1s(r2) * Y00
    tot = 0
    for i in range(3):
        b1, b2 = R2(r1) * CP * n1[i], R2(r2) * CP * n2[i]
        gb1, gb2 = G2(r1) * CP * n1[i], G2(r2) * CP * n2[i]
        psi = (a1 * b2 - b1 * a2) / np.sqrt(2)
        if which == 'psi':
            tot = tot + psi * psi
        else:
            chi = (ga1 * b2 + a1 * gb2 - ga2 * b1 - a2 * gb1) / np.sqrt(2)
            tot = tot + psi * chi
    return tot / 3


def integral(state, q, which, h_t, h_r, nv, T_t=3.2, T_r=4.0):
    t, omt, wt = tanh_sinh(h_t, T_t)
    rho, wr = exp_sinh(h_r, T_r)
    vv, wv = np.polynomial.legendre.leggauss(nv)
    v, wv = (vv + 1) / 2, wv / 2
    total = 0.0
    for ti, oi, wti in zip(t, omt, wt):
        if oi <= 0 or ti <= 0:
            continue
        lo, hi = oi, 1 + ti
        L = np.log(hi / lo)
        u = lo * np.exp(v * L)                 # u = lo^(1-v) hi^v
        wu = wv * u * L
        x = (ti * ti + 1 - u * u) / (2 * ti)   # cos th12
        x = np.clip(x, -1, 1)
        R1 = ti * rho[:, None]
        R2 = rho[:, None] * np.ones_like(u)[None, :]
        X = x[None, :] * np.ones_like(rho)[:, None]
        f = integrand_f(state, R1, R2, X, which)
        val = (ti * u[None, :]**(1 - q) * rho[:, None]**(5 - q) * f)
        total += wti * np.sum(wr[:, None] * wu[None, :] * val)
    return 16 * np.pi**2 * total


def kernel_check():
    mp.mp.dps = 30
    worst = 0
    for r1v, r2v in [(0.3, 1.7), (1.0, 1.01), (2.5, 0.4), (3.0, 2.999)]:
        A, B = r1v**2 + r2v**2, 2 * r1v * r2v
        rg, rl = max(r1v, r2v), min(r1v, r2v)
        kd_num = mp.quad(lambda x: (A - B * x)**mp.mpf(-1.5), [-1, 1])
        ke_num = mp.quad(lambda x: (1 - x) * (A - B * x)**mp.mpf(-1.5), [-1, 1])
        kd = 2 / (rg * (rg**2 - rl**2))
        ke = 2 / (rg**2 * (r1v + r2v))
        worst = max(worst, abs(kd_num / kd - 1), abs(ke_num / ke - 1))
    print(f'x-kernel closed forms vs mpmath quadrature: worst relative deviation {float(worst):.1e}')


if __name__ == '__main__':
    kernel_check()
    exact = {('S', 1): 137 / 729, ('P', 1): 1481 / 6561}
    for state in ['S', 'P']:
        print(f'===== 2^3{state} (brute force, double precision) =====')
        for label, q, which in [('norm', 0, 'psi'), ('overlap <psi0|chi>', 0, 'chi'),
                                ('<1/r12>', 1, 'psi'), ('<psi0|r12^-3|psi0>', 3, 'psi'),
                                ('S_R3 = <psi0|r12^-3|chi>', 3, 'chi')]:
            lo = integral(state, q, which, h_t=1 / 8, h_r=1 / 8, nv=24)
            hi = integral(state, q, which, h_t=1 / 16, h_r=1 / 16, nv=48)
            extra = f'   (exact {exact[(state, q)]:.15f})' if (state, q) in exact and which == 'psi' else ''
            print(f'  {label:28s} coarse {lo: .15f}   fine {hi: .15f}   diff {abs(hi - lo):.1e}{extra}')
