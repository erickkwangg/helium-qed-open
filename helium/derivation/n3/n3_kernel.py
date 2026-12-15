"""N3 (blind checker): the exact dipole (velocity-form) response of the hydrogenic 1s electron.

W(t) = t * S1(t),  S1(t) = sum_n |<n|p|1s>|^2 w_n/(w_n^2 + t^2) = Re J(i t),
J(zeta) = <1s| p (H - E_1s + zeta)^{-1} p |1s>   (hydrogen, Z = 1, atomic units;
for charge Z the response is the same function of t = photon energy / (Z^2 hartree)).

Closed form from the l = 1 Coulomb-Sturmian expansion of the Green's function at
E = -1/2 - zeta, kappa = sqrt(1 + 2 zeta), nu = 1/kappa, x = ((1-kappa)/(1+kappa))^2:
  G_1(r, r') = sum_{n>=2} s_n(r) s_n(r') / (n kappa - 1),
  s_n(r) = N_n r e^{-kappa r} L^3_{n-2}(2 kappa r),  int s_n^2 r dr = 1,
  p_z psi_1s has radial part (2/sqrt3) e^{-r}, so
  J = 4 sum_n a_n^2/(n kappa - 1),
  a_n^2 = (2 kappa)^4 ((m+3)!/m!) (1-kappa)^{2m} / (1+kappa)^{2m+8},  m = n - 2,
  J = (64 kappa^3/(1+kappa)^8) sum_m (m+1)(m+2)(m+3) x^m/(m + 2 - nu)
    = (64 kappa^3/(1+kappa)^8) [ sum_m Q(m) x^m + P(nu - 2) Phi(x, 1, 2 - nu) ],
  with P(m) = (m+1)(m+2)(m+3), P(m) = Q(m)(m + 2 - nu) + P(nu - 2), and the Lerch
  function Phi(x, 1, a) = sum_m x^m/(m+a) = 2F1(1, a; a+1; x)/a.

Run: python helium/derivation/n3/n3_kernel.py   (about 1 minute)
Output: n3_kernel_output.txt.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------------------------ numerics
def J(zeta, dps=None):
    """J(zeta) = <p (H - E + zeta)^-1 p> for hydrogen 1s, any complex zeta off the cut."""
    kap = mp.sqrt(1 + 2 * zeta)
    nu = 1 / kap
    xx = ((1 - kap) / (1 + kap)) ** 2
    a = 2 - nu
    # Q(m) = m^2 + (6 - a) m + (11 - 6 a + a^2); P(-a) = (1-a)(2-a)(3-a)
    q2, q1, q0 = 1, 6 - a, 11 - 6 * a + a**2
    s0 = 1 / (1 - xx)
    s1 = xx / (1 - xx) ** 2
    s2 = xx * (1 + xx) / (1 - xx) ** 3
    Pma = (1 - a) * (2 - a) * (3 - a)
    lerch = mp.hyp2f1(1, a, a + 1, xx) / a
    return 64 * kap**3 / (1 + kap) ** 8 * (q2 * s2 + q1 * s1 + q0 * s0 + Pma * lerch)


def J_series(zeta, nterms):
    """Direct partial sum of the Sturmian series (independent of the Lerch reduction)."""
    kap = mp.sqrt(1 + 2 * zeta)
    xx = ((1 - kap) / (1 + kap)) ** 2
    tot = 0
    xm = 1
    for m in range(nterms):
        tot += (m + 1) * (m + 2) * (m + 3) * xm / ((m + 2) * kap - 1)
        xm *= xx
    return 64 * kap**4 / (1 + kap) ** 8 * tot


def S1(t):
    """Velocity-form response at imaginary frequency, S1(t) = Re J(i t)."""
    return mp.re(J(mp.mpc(0, t)))


def W(t):
    return t * S1(t)


# ------------------------------------------------------------------ exact checks
def sympy_checks(say):
    ok = True
    r, kap = sp.symbols("r kappa", positive=True)
    for m in range(5):
        L = sp.assoc_laguerre(m, 3, 2 * kap * r)
        ov = sp.integrate(r**3 * sp.exp(-(kap + 1) * r) * L, (r, 0, sp.oo))
        ov_f = sp.factorial(m + 3) / sp.factorial(m) * (1 - kap) ** m / (1 + kap) ** (m + 4)
        nr = sp.integrate(r**3 * sp.exp(-2 * kap * r) * L**2, (r, 0, sp.oo))
        nr_f = sp.factorial(m + 3) / sp.factorial(m) / (2 * kap) ** 4
        # Sturmian equation for the l = 1 radial function R = r e^{-kappa r} L:
        # [-(1/2)(R'' + 2R'/r) + R/r^2 + kappa^2 R/2] = (n kappa / r) R, n = m + 2
        R = r * sp.exp(-kap * r) * L
        lhs = -sp.Rational(1, 2) * (sp.diff(R, r, 2) + 2 * sp.diff(R, r) / r) + R / r**2 + kap**2 * R / 2
        d_eq = sp.simplify(lhs - (m + 2) * kap / r * R)
        d_ov = sp.simplify(ov - ov_f)
        d_nr = sp.simplify(nr - nr_f)
        say(f"  m={m}: overlap formula residual {d_ov}; normalization residual {d_nr}; Sturmian equation residual {d_eq}")
        ok &= d_ov == 0 and d_nr == 0 and d_eq == 0
    # p_z psi_1s = i cos(theta) e^{-r}/sqrt(pi) = i (2/sqrt3) Y_10 e^{-r}
    th = sp.symbols("theta", positive=True)
    psi = sp.exp(-r) / sp.sqrt(sp.pi)
    # -i d/dz psi = -i cos(theta) dpsi/dr ; |.|^2 integrated over angles of cos^2 = 4 pi/3
    rad = sp.simplify(sp.diff(psi, r) * sp.sqrt(4 * sp.pi / 3))
    say("  radial part of p_z psi (times Y_10 and i):", rad, "(must be -(2/sqrt3) e^{-r})")
    ok &= sp.simplify(rad + 2 / sp.sqrt(3) * sp.exp(-r)) == 0
    # Lerch reduction
    m, a = sp.symbols("m a")
    P = (m + 1) * (m + 2) * (m + 3)
    Q = m**2 + (6 - a) * m + (11 - 6 * a + a**2)
    Pma = (1 - a) * (2 - a) * (3 - a)
    d_l = sp.expand(P - (Q * (m + a) + Pma))
    say("  P(m) - [Q(m)(m+a) + P(-a)] =", d_l)
    ok &= d_l == 0
    # Taylor coefficients of J at zeta = 0: J = sum_k (-zeta)^k sum_n |p|^2 / w^{k+1}
    zt = sp.symbols("zeta")
    kz = sp.sqrt(1 + 2 * zt)
    xz = ((1 - kz) / (1 + kz)) ** 2
    Jz = 64 * kz**4 / (1 + kz) ** 8 * sum((mm + 1) * (mm + 2) * (mm + 3) * xz**mm / ((mm + 2) * kz - 1) for mm in range(4))
    ser = sp.series(Jz, zt, 0, 5).removeO()
    sums = [sp.nsimplify(sp.simplify((-1) ** kk * ser.coeff(zt, kk))) for kk in range(5)]
    say("  sum_n |p_n0|^2 / w_n^(k+1), k = 0..4:", sums)
    say("    (k=0: 3/2 is the Thomas-Reiche-Kuhn sum; k=2: 27/4 = (3/2) alpha_d with alpha_d = 9/2)")
    ok &= sums[0] == sp.Rational(3, 2) and sums[2] == sp.Rational(27, 4)
    return ok, sums


def main():
    out = []

    def say(*a):
        s = " ".join(str(v) for v in a)
        print(s)
        out.append(s)

    say("N3 kernel output: exact 1s dipole response (velocity form)")
    say("== exact checks (SymPy) ==")
    ok, sums = sympy_checks(say)
    mp.mp.dps = 40
    say("== numerical checks (mpmath, 40 digits) ==")
    # Lerch closed form vs direct Sturmian partial sums
    for t in ["0.05", "0.6", "3", "20"]:
        zc = mp.mpc(0, mp.mpf(t))
        a = J(zc)
        b = J_series(zc, 4000)
        say(f"  t={t}: J(it) closed {mp.nstr(a, 20)}; partial sum (4000 terms) {mp.nstr(b, 20)}; |diff| {mp.nstr(abs(a - b), 3)}")
        ok &= abs(a - b) < mp.mpf("1e-25")
    # zeta = 0 and Taylor sums
    say("  J(0) =", mp.nstr(J(mp.mpf("1e-30")), 25), "(TRK: 3/2)")
    # integral of S1 = (pi/2) <p^2> = pi/2
    I0 = mp.quad(S1, [0, 0.1, 1, 10, 100, 1e3, 1e4, 1e6, 1e8, mp.inf])
    say("  int_0^oo S1(t) dt =", mp.nstr(I0, 20), " pi/2 =", mp.nstr(mp.pi / 2, 20), " diff", mp.nstr(I0 - mp.pi / 2, 3))
    ok &= abs(I0 - mp.pi / 2) < mp.mpf("1e-15")
    # Bethe logarithm: ln k0 [hartree] = (1/2) int_0^oo [2t/(1+t^2) - W(t)] dt
    mp.mp.dps = 50
    L = mp.quad(lambda t: (2 * t / (1 + t**2) - W(t)) / 2, [0, 0.1, 0.375, 1, 3, 10, 100, 1e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12, 1e14, 1e16, 1e18])
    tail = mp.quad(lambda t: (2 * t / (1 + t**2) - 2 / t + 4 * t ** mp.mpf(-1.5)) / 2, [1e18, mp.inf])  # W ~ 2/t - 4 t^-3/2
    lnk0 = L + tail + mp.log(2)
    ref = mp.mpf("2.984128555765498")  # 1s Bethe logarithm (Z^2 Ry units), e.g. Drake & Swainson PRA 41, 1243 (1990)
    say("  ln k0 from W (Z^2 Ry units) =", mp.nstr(lnk0, 18), " literature 2.984128555765498, diff", mp.nstr(lnk0 - ref, 3))
    ok &= abs(lnk0 - ref) < mp.mpf("1e-13")
    # large-t behaviour: W(t) - 2/t -> -4 t^{-3/2}
    for t in ["1e4", "1e6", "1e8", "1e10"]:
        tt = mp.mpf(t)
        say(f"  t={t}: (W(t) - 2/t) t^(3/2) = {mp.nstr((W(tt) - 2 / tt) * tt ** mp.mpf(1.5), 12)}  (limit -4)")
    tt = mp.mpf("1e10")
    ok &= abs((W(tt) - 2 / tt) * tt ** mp.mpf(1.5) + 4) < mp.mpf("1e-3")
    # small-t: W(t) = (3/2) t - (27/4) t^3 + ...
    tt = mp.mpf("1e-4")
    say("  t=1e-4: (W - 3t/2)/t^3 =", mp.nstr((W(tt) - mp.mpf(3) / 2 * tt) / tt**3, 12), "(limit -27/4 = -6.75)")
    table = []
    for t in ["0.01", "0.1", "0.375", "1", "3", "10", "100", "1000"]:
        table.append((t, W(mp.mpf(t))))
    say("  W(t) table:", ", ".join(f"W({t}) = {mp.nstr(v, 16)}" for t, v in table))
    say("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    with open(os.path.join(HERE, "n3_kernel_output.txt"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
