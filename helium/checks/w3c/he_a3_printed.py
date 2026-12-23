"""W3c run 18: the three terms of YPP18 appendix C's printed A3 (arXiv:1808.00806v3, source lines 889 to 905) that run 17
left out, on psi (helium 2³S, he_pl2's function), by task H3's double-precision quadrature
(helium/wavefunctions/quadrature.py). Blind; NOTES.md section 28. Every quadrature number is an estimate (double
precision; its accuracy is shown by two quadrature orders and by the exact checks below).

The printed formula is A3 = (1/10) < Z^2 [4 (r1.r2) r^2 - 2 (r1.r) (r2.r)] / (r1^3 r2^3) - 2/r^2 - (4/5)(E - V)^2
- 6 (p1.p2)^2 + 6 p1^2 p2^2 + [ p2^j (Z r1^i/r1^3 - r^i/r^3)(3 d^ik r^j + 3 d^ij r^k - 2 d^jk r^i) p2^k
+ 2 (Z r1/r1^3).(r/r) - 2 pi Z delta^3(r1) + (1 <-> 2) ] >, r = r1 - r2. Run 17 (he_pl3_sub.printed_a3_simple) did
-(4/5)<(E - V)^2>, -2 pi Z <delta(r1) + delta(r2)>, -2<1/r^2> and -6<(p1.p2)^2> + 6<p1^2 p2^2>. This file does

    (i)   Z^2 <[4 (r1.r2) r^2 - 2 (r1.r)(r2.r)] / (r1^3 r2^3)>,
    (ii)  <p2^j M^jk p2^k> + (1 <-> 2) = 2 <grad2 psi . M . grad2 psi> / N,  M^jk = 3 a^k r^j + 3 a^j r^k - 2 d^jk (a.r),
          a = Z r1/r1^3 - r/r^3, so g.M.g = 6 (a.g)(r.g) - 2 (a.r) |g|^2 with g = grad2 psi = psi_2 r2^ - psi_r r^,
    (iii) <2 Z r1.r / (r1^3 r)> + (1 <-> 2) = 4 Z <r1.r / (r1^3 r)>,

each before the printed overall 1/10. (i) and (iii) converge only conditionally at r1 = 0 (their leading part there is
cos(r1, r2)/r1^2): they need the angles first around the nucleus, which is the order of H3's rule (outer r, middle r1,
inner r2 at fixed r and r1, i.e. the angle between r1 and r). (ii) converges absolutely. psi^2, (i), and the pairs
(ii) + exchange and (iii) + exchange are symmetric under 1 <-> 2, so (ii) and (iii) are integrated once and doubled,
and (i), singular at both nuclei, is integrated as 2 <(i) chi> with the smooth partition chi = r2^4 / (r1^4 + r2^4),
which removes its r2 = 0 singularity and leaves the r1 = 0 one.

Checks: the quadrature's norm against the exact one, and <1/r^2>, <(E - V)^2> and <1/r1^2> against he_pl2's exact
integrals; and (iii) against an exact route. With f = 1/r1, r1.r/(r1^3 r) = -grad1 f . r^, so by parts (the surface
terms vanish) <r1.r/(r1^3 r)> = <(1/r1) div1(psi^2 r^)> / N = < psi psi_1 (r1^2 + r^2 - r2^2) / (r1^2 r)
+ 2 psi psi_r / r1 + 2 psi^2 / (r1 r) > / N, every monomial of which is integrable on its own (he_pl2, with run 17's
closed-form r^-2 integrals).

Run:  python helium/checks/w3c/he_a3_printed.py OMEGA_PSI [N_QUAD...]
      python helium/checks/w3c/he_a3_printed.py product [N_QUAD]     (product_test: the e-e interaction switched off)
"""
import math
import os
import sys
import time

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import he_pl2 as hp  # noqa: E402
import he_pl3_sub as hs  # noqa: E402
import quadrature as hq  # noqa: E402
from flint import fmpq  # noqa: E402

Z = 2


def _fl(q):
    if isinstance(q, fmpq):
        return int(q.p) / int(q.q)
    return float(q)


def float_fn(f):
    """A he_pl2 function dict {(alpha, beta): {(a, b, c): coefficient}} with float exponents and coefficients."""
    out = {}
    for (a, b), mons in f.items():
        key = (_fl(a), _fl(b))
        d = out.setdefault(key, {})
        for m, v in mons.items():
            d[m] = d.get(m, 0.0) + _fl(v)
    return out


def quad_terms(psi, n=16, rmax=90.0, chunk=20000, lam=1):
    """Quadrature sums: norm, <1/r^2>, <1/r1^2>, <1/r1>, <1/r>, <1/(r1 r2)>, <1/(r1 r)>, and terms (i), (ii), (iii) of the
    docstring (each divided by the quadrature norm; (ii) and (iii) with their exchange partners). lam multiplies the
    e-e part r/r^3 of a in (ii) (lam = 0 for product_test)."""
    ev = hq.Evaluator(float_fn(psi))
    r1, r2, r, w, _, _, _ = hq.triangle_rule(n, rmax)
    keys = ("norm", "rm2", "r1m2", "r1m1", "rm1", "r1r2", "r1r", "i", "ii", "iii")
    s = dict.fromkeys(keys, 0.0)
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        a1, a2, a, ww = r1[sl], r2[sl], r[sl], w[sl]
        F = ev(a1, a2, a)
        f, f2, fr = F[:, 0], F[:, 2], F[:, 3]
        rho = ww * f * f
        p = (a1 ** 2 + (a2 - a) * (a2 + a)) / 2              # r1.r2
        r1r = (a1 ** 2 + (a - a2) * (a + a2)) / 2            # r1.r = r1^2 - r1.r2
        r2r = -(a2 ** 2 + (a - a1) * (a + a1)) / 2           # r2.r = r1.r2 - r2^2
        s["norm"] += rho.sum()
        s["rm2"] += (rho / a ** 2).sum()
        s["r1m2"] += (rho / a1 ** 2).sum()
        s["r1m1"] += (rho / a1).sum()
        s["rm1"] += (rho / a).sum()
        s["r1r2"] += (rho / (a1 * a2)).sum()
        s["r1r"] += (rho / (a1 * a)).sum()
        chi = a2 ** 4 / (a1 ** 4 + a2 ** 4)
        s["i"] += 2 * (rho * chi * Z ** 2 * (4 * p * a ** 2 - 2 * r1r * r2r) / (a1 ** 3 * a2 ** 3)).sum()
        s["iii"] += 2 * (rho * 2 * Z * r1r / (a1 ** 3 * a)).sum()
        # g = grad2 psi = psi_2 r2^ - psi_r r^ ; a = Z r1/r1^3 - r/r^3
        r1g = f2 * p / a2 - fr * r1r / a                       # r1 . g
        rg = f2 * r2r / a2 - fr * a                            # r . g    (r^.r = r)
        g2 = f2 ** 2 + fr ** 2 - 2 * f2 * fr * r2r / (a2 * a)   # |g|^2   (r2^.r^ = r2.r / (r2 r))
        ag = Z * r1g / a1 ** 3 - lam * rg / a ** 3
        ar = Z * r1r / a1 ** 3 - lam / a
        s["ii"] += 2 * (ww * (6 * ag * rg - 2 * ar * g2)).sum()
    nrm = s.pop("norm")
    out = {k: v / nrm for k, v in s.items()}
    out["norm"] = nrm
    out["npoints"] = int(r1.size)
    return out


def exact_checks(psi, E):
    """Exact <1/r^2>, <1/r1^2>, <1/r1>, <1/r>, <1/(r1 r2)>, <1/(r1 r)>, N (/pi^2) and term (iii) by parts (docstring)."""
    hs.use_exact_rm2()
    N = hp.psi_expect(psi, {(0, 0, 0): fmpq(1)})

    def ex(m):
        return hp.psi_expect(psi, {m: fmpq(1)}) / N
    out = {"N": N, "rm2": ex((0, 0, -2)), "r1m2": ex((-2, 0, 0)), "r1m1": ex((-1, 0, 0)), "rm1": ex((0, 0, -1)),
           "r1r2": ex((-1, -1, 0)), "r1r": ex((-1, 0, -1))}
    f1, fr = hp.clean(hp.fd1(psi)), hp.clean(hp.fdr(psi))
    t1 = hp.pair_integral(psi, f1, extra={(0, 0, -1): fmpq(1), (-2, 0, 1): fmpq(1), (-2, 2, -1): fmpq(-1)})
    t2 = hp.pair_integral(psi, fr, extra={(-1, 0, 0): fmpq(2)})
    t3 = hp.psi_expect(psi, {(-1, 0, -1): fmpq(2)})
    out["q_r1r"] = (t1 + t2 + t3) / N                  # <r1.r / (r1^3 r)>
    out["iii"] = 4 * Z * out["q_r1r"]
    return out


def p_terms(psi):
    """<p1^2 p2^2> and <(p1.p2)^2> (/N) by run 17's routes (he_pl3_sub.printed_a3_simple), and the norm N (/pi^2)."""
    hs.use_exact_rm2()
    N = hp.psi_expect(psi, {(0, 0, 0): fmpq(1)})
    L1 = hp.clean(hp.lap1(psi))
    L2 = hp.clean(hs._swap(hp.lap1(hs._swap(psi))))
    G = hs.grad12(psi)
    return hp.pair_integral(L1, L2) / N, hp.pair_integral(G, G) / N, N


def product_test(n=12):
    """The printed A3 with the e-e interaction switched off, on psi = 1s(1) 2s(2) - 2s(1) 1s(2) (hydrogenic, Z = 2,
    E = -Z^2/2 - Z^2/8). There T+ psi, W+ psi and P psi of the two orbitals do not mix (they are d and p waves, the
    orbitals s waves), so the exact A3 is A3(1s) + A3(2s), each the one-electron -(4/5)<(E_n - V)^2> - 2 pi Z <delta>
    of section 6 (route one, exact for any one-electron s eigenstate): -3 Z^4 - (33/80) Z^4 = -54.6. The printed formula's
    terms that are of zeroth order in the e-e coupling (by the scaling Z^(4 - n) of a term of order n: (i), the Z part of
    (ii), -(4/5)(E - V)^2, -6 (p1.p2)^2 + 6 p1^2 p2^2 and the delta term) must give the same; -2/r^2, the r/r^3 part of
    (ii) and (iii) are of first or second order and are left out (lam = 0)."""
    mp.mp.dps = hp.DPS
    one, two = fmpq(1), fmpq(2)
    psi = {(two, one): {(0, 0, 0): fmpq(1), (0, 1, 0): fmpq(-1)}, (one, two): {(0, 0, 0): fmpq(-1), (1, 0, 0): fmpq(1)}}
    E = mp.mpf(-Z ** 2) / 2 - mp.mpf(Z ** 2) / 8
    p2p2, pp2, N = p_terms(psi)

    def ex(m):
        return hp.psi_expect(psi, {m: fmpq(1)}) / N
    ev2 = E ** 2 + 4 * E * Z * ex((-1, 0, 0)) + 2 * Z ** 2 * ex((-2, 0, 0)) + 2 * Z ** 2 * ex((-1, -1, 0))
    d4 = mp.mpf(4) * (Z ** 3 + mp.mpf(Z ** 3) / 8)        # 4 pi <delta(r1) + delta(r2)> = 4 Z^3 (1 + 1/8)
    q = quad_terms(psi, n, lam=0)
    exact = -3 * Z ** 4 - mp.mpf(33) / 80 * Z ** 4
    parts = {"-(4/5)<(E-V)^2>": -mp.mpf(4) / 5 * ev2, "-2 pi Z <delta>": -Z * d4 / 2, "-6<(p1.p2)^2>": -6 * pp2,
             "6<p1^2 p2^2>": 6 * p2p2, "(i)": mp.mpf(q["i"]), "(ii), Z part": mp.mpf(q["ii"])}
    tot = mp.fsum(parts.values())
    print(f"product test (e-e off, 1s2s triplet, Z = 2; quadrature n {n}, norm / exact - 1 "
          f"{q['norm'] / (float(N) * math.pi ** 2) - 1:.1e}):")
    for k, v in parts.items():
        print(f"  {k:18s} {mp.nstr(v, 12)}")
    print(f"  printed formula (no 1/10) {mp.nstr(tot, 12)}   exact A3(1s) + A3(2s) {mp.nstr(exact, 12)}   difference "
          f"{mp.nstr(tot - exact, 8)};  -(8/5)<T1 T2> = -(2/5)<p1^2 p2^2> {mp.nstr(-mp.mpf(2) / 5 * p2p2, 10)}")
    one = parts["-(4/5)<(E-V)^2>"] + parts["-2 pi Z <delta>"]
    print(f"  with the 1/10 on the two-electron terms only: {mp.nstr(one + (tot - one) / 10, 15)}  (difference "
          f"{mp.nstr(one + (tot - one) / 10 - exact, 3)});  as printed, 1/10 on all: {mp.nstr(tot / 10, 10)}")
    return parts, tot, exact


def main(omega_psi, ns=(12, 16)):
    t0 = time.time()
    mp.mp.dps = hp.DPS
    basis, xs, E = hp.solve_psi(omega_psi)
    psi, L1, _, _ = hp.psi_functions(basis, xs)
    ex = exact_checks(psi, E)
    N = ex["N"]
    ev2 = (E ** 2 + 2 * Z ** 2 * ex["r1m2"] + ex["rm2"] + 4 * E * Z * ex["r1m1"] - 2 * E * ex["rm1"]
           + 2 * Z ** 2 * ex["r1r2"] - 4 * Z * ex["r1r"])
    d4 = 32 * hp.delta_sum(basis, xs) / N                   # 4 pi <delta(r1) + delta(r2)>, as he_pl2.rows
    p2p2, pp2, _ = p_terms(psi)
    t2 = (2 * hp.pair_integral(L1, L1) / N + 2 * p2p2) / 4  # <T^2> = (1/4)<(p1^2 + p2^2)^2>, = <(E - V)^2> if H psi = E psi
    print(f"omega_psi {omega_psi}  E {mp.nstr(E, 15)}  (exact parts {round(time.time() - t0, 1)} s)")
    print(f"  exact: <1/r^2> {mp.nstr(ex['rm2'], 15)}  <1/r1^2> {mp.nstr(ex['r1m2'], 15)}  <1/r1> {mp.nstr(ex['r1m1'], 15)}"
          f"  <1/r> {mp.nstr(ex['rm1'], 15)}")
    print(f"  exact: <(E - V)^2> {mp.nstr(ev2, 15)}  <T^2> {mp.nstr(t2, 15)}  4 pi <delta(r1) + delta(r2)> {mp.nstr(d4, 15)}"
          f"  <p1^2 p2^2> {mp.nstr(p2p2, 15)}  <(p1.p2)^2> {mp.nstr(pp2, 15)}")
    print(f"  exact, by parts: <r1.r/(r1^3 r)> {mp.nstr(ex['q_r1r'], 15)}  so (iii) = 4Z<...> = {mp.nstr(ex['iii'], 15)}")
    res = {}
    for n in ns:
        t1 = time.time()
        q = quad_terms(psi, n)
        res[n] = q
        nex = float(N) * math.pi ** 2          # psi_expect is / pi^2; the rule's weights carry 8 pi^2 r1 r2 r
        qev2 = (float(E) ** 2 + 2 * Z ** 2 * q["r1m2"] + q["rm2"] + 4 * float(E) * Z * q["r1m1"] - 2 * float(E) * q["rm1"]
                + 2 * Z ** 2 * q["r1r2"] - 4 * Z * q["r1r"])
        print(f"  quadrature n {n} ({q['npoints']} points, {round(time.time() - t1, 1)} s): norm / exact - 1 "
              f"{q['norm'] / nex - 1:.2e};  <1/r^2> {q['rm2']:.15f} ({q['rm2'] - float(ex['rm2']):.1e})  "
              f"<1/r1^2> {q['r1m2']:.15f} ({q['r1m2'] - float(ex['r1m2']):.1e})  <(E - V)^2> {qev2:.12f} "
              f"({qev2 - float(ev2):.1e})")
        print(f"    (i) {q['i']:.12f}   (ii) {q['ii']:.12f}   (iii) {q['iii']:.12f} (by parts {float(ex['iii']):.12f}, "
              f"difference {q['iii'] - float(ex['iii']):.1e})   (i)+(ii)+(iii) {q['i'] + q['ii'] + q['iii']:.12f}")
    n = max(ns)
    q, q0 = res[n], quad_terms(psi, n, lam=0)
    print(f"  (ii) split at n {n}: nuclear part (lam = 0) {q0['ii']:.12f}, e-e part {q['ii'] - q0['ii']:.12f}")
    one = -mp.mpf(4) / 5 * ev2 - Z * d4 / 2
    one_t = -mp.mpf(4) / 5 * t2 - Z * d4 / 2
    br = -2 * ex["rm2"] + (-6 * pp2 + 6 * p2p2) + mp.mpf(q["i"]) + mp.mpf(q["ii"]) + mp.mpf(q["iii"])
    print(f"  one-electron terms -(4/5)<(E - V)^2> - 2 pi Z <delta(r1) + delta(r2)> {mp.nstr(one, 12)} "
          f"(with <T^2> for <(E - V)^2>: {mp.nstr(one_t, 12)});  the other six terms together {mp.nstr(br, 12)}")
    print(f"  A3 as printed (1/10 on everything) {mp.nstr((one + br) / 10, 10)};  all at face value {mp.nstr(one + br, 10)};"
          f"  the 1/10 on the six two-electron terms only (product_test's reading) {mp.nstr(one + br / 10, 10)}"
          f" (with <T^2>: {mp.nstr(one_t + br / 10, 10)})")
    print(f"seconds {round(time.time() - t0, 1)}")
    return ex, res


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "product":
        product_test(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
        sys.exit(0)
    om = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    ns = tuple(int(a) for a in sys.argv[2:]) or (12, 16)
    main(om, ns)
