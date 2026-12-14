#!/usr/bin/env python3
"""RV1 area G: Q11 = <1/r1^2>, Q56 = <1/r1^3>, Q57 = <1/r1^4> for helium 2^3S from the reviewer's
own wave function (indep_hyl.py), in closed form (no quadrature, no cutoff extrapolation).

Definitions (arXiv:2012.00503v2 main.tex, appendix "Expectation values of singular operators",
lines 2750-2761; f(r) = int dOmega phi* psi, the density of electron 1 integrated over angles and
over electron 2, so that int r^2 f dr = 1):
  <1/r^3> = lim_{a->0} [ int_a^inf f(r)/r   dr + f(0) (gamma + ln a) ]
  <1/r^4> = lim_{a->0} [ int_a^inf f(r)/r^2 dr - f(0)/a + f'(0) (gamma + ln a) ]
For a Hylleraas wave function, f(r) is a finite sum of c_n r^n e^{-kappa r}, n >= -1 (the n = -1
terms cancel in the sum at r -> 0).  Term by term, with the divergent pieces cancelling in the sum:
  <1/r^2>: n=-1: -ln kappa ;                          n>=0: n!/kappa^(n+1)
  <1/r^3>: n=-1: kappa (ln kappa - 1) ; n=0: -ln kappa ;                   n>=1: (n-1)!/kappa^n
  <1/r^4>: n=-1: kappa^2 (3/4 - ln(kappa)/2) ; n=0: kappa (ln kappa - 1) ; n=1: -ln kappa ;
           n>=2: (n-2)!/kappa^(n-1)
These follow from the small-x expansions of the incomplete gamma functions Gamma(0,x), Gamma(-1,x),
Gamma(-2,x); the script checks them numerically against mpmath (function check_reg) and checks
the hydrogenic values <1/r^4>_1s = 8 Z^4 (ln 2Z - 1), <1/r^3>_1s = -4 Z^3 ln 2Z (same paper,
lines 2781-2784 at n = 1).

f(r1) is obtained by integrating psi^2 r2 r12 over r12 in [|r1-r2|, r1+r2] and r2 in (0, inf):
  t(r1; m, n; beta) = int_0^inf dr2 r2^m e^{-beta r2} int dr12 r12^n = A(r1) + e^{-beta r1} B(r1).
All numbers are ESTIMATES (finite variational basis); arithmetic in mpmath at 90 digits.

Usage: python3 indep_q57.py wf.json
"""
import sys, json, math
import mpmath as mp

mp.mp.dps = 90
FACT = [mp.mpf(math.factorial(k)) for k in range(200)]


def frac(s):
    if "/" in s:
        p, q = s.split("/")
        return mp.mpf(int(p)) / int(q)
    return mp.mpf(int(s))


_tcache = {}


def tpoly(m, n, beta):
    """A, B (dicts power -> coeff) with int dr2 r2^m e^{-beta r2} int_{|r1-r2|}^{r1+r2} r12^n dr12 = A + e^{-beta r1} B."""
    key = (m, n, beta)
    if key in _tcache:
        return _tcache[key]
    A, B = {}, {}

    def E(p):       # int_{r1}^inf r2^p e^{-beta r2} dr2 = e^{-beta r1} sum_s p!/s! r1^s / beta^(p+1-s)
        return [(s, FACT[p] / FACT[s] / beta ** (p + 1 - s)) for s in range(p + 1)]

    pref = mp.mpf(2) / (n + 1)
    for k in range(1, n + 2, 2):
        cb = pref * math.comb(n + 1, k)
        p = m + k                      # r2 < r1 : r1^(n+1-k) r2^k
        A[n + 1 - k] = A.get(n + 1 - k, 0) + cb * FACT[p] / beta ** (p + 1)
        for s, c in E(p):
            B[n + 1 - k + s] = B.get(n + 1 - k + s, 0) - cb * c
        p2 = m + n + 1 - k             # r2 > r1 : r2^(n+1-k) r1^k
        for s, c in E(p2):
            B[k + s] = B.get(k + s, 0) + cb * c
    _tcache[key] = (A, B)
    return A, B


def reg(kind, n, kappa):
    lk = mp.log(kappa)
    if kind == "norm":      # int r^(n+2) e^{-kappa r}
        return FACT[n + 2] / kappa ** (n + 3)
    if kind == "1/r":
        return FACT[n + 1] / kappa ** (n + 2)
    if kind == "1/r^2":
        return -lk if n == -1 else FACT[n] / kappa ** (n + 1)
    if kind == "1/r^3":
        if n == -1:
            return kappa * (lk - 1)
        if n == 0:
            return -lk
        return FACT[n - 1] / kappa ** n
    if kind == "1/r^4":
        if n == -1:
            return kappa ** 2 * (mp.mpf(3) / 4 - lk / 2)
        if n == 0:
            return kappa * (lk - 1)
        if n == 1:
            return -lk
        return FACT[n - 2] / kappa ** (n - 1)
    raise ValueError(kind)


KINDS = ("norm", "1/r", "1/r^2", "1/r^3", "1/r^4")


def check_reg():
    """Numerical check of the regularised term formulas against cutoff integrals (mpmath)."""
    kappa = mp.mpf("1.7")
    g = mp.euler
    worst = 0
    for a in (mp.mpf(10) ** -8, mp.mpf(10) ** -10):
        la = mp.log(a)
        I3 = lambda n: kappa ** (-(n - 1) - 1) * mp.gammainc(n - 1 + 1, kappa * a)   # int_a^inf r^(n-1) e^{-kr}
        I4 = lambda n: kappa ** (-(n - 2) - 1) * mp.gammainc(n - 2 + 1, kappa * a)   # int_a^inf r^(n-2) e^{-kr}
        # each term's own f(0), f'(0) contributions:  r^n e^{-kr}: n=-1: f0=-k (after dropping 1/r), f1=k^2/2 ; n=0: 1,-k ; n=1: 0,1
        f0 = {-1: -kappa, 0: 1, 1: 0, 2: 0}
        f1 = {-1: kappa ** 2 / 2, 0: -kappa, 1: 1, 2: 0}
        sing = {-1: 1, 0: 0, 1: 0, 2: 0}          # coefficient of the 1/r part
        for n in (-1, 0, 1, 2):
            v3 = I3(n) - sing[n] / a + f0[n] * (g + la)
            v4 = I4(n) - sing[n] / (2 * a * a) - f0[n] / a + f1[n] * (g + la)
            worst = max(worst, abs(v3 - reg("1/r^3", n, kappa)), abs(v4 - reg("1/r^4", n, kappa)))
    return worst


def expect(basis, c, a, b):
    """Returns dict kind -> integral (T-normalised, not yet divided by the norm)."""
    CD, CX = {}, {}
    nb = len(basis)
    for x in range(nb):
        i, j, k = basis[x]
        cx = c[x]
        for y in range(nb):
            i2, j2, k2 = basis[y]
            v = cx * c[y]
            key = (i + i2, j + j2, k + k2)
            CD[key] = CD.get(key, 0) + v
            key = (i + j2, j + i2, k + k2)
            CX[key] = CX.get(key, 0) + v
    tot = {kd: mp.mpf(0) for kd in KINDS}

    def add(coef, L, M, N, alpha, beta):
        # psi^2-term coef * r1^L r2^M r12^N e^{-alpha r1 - beta r2}; measure r1 r2 r12
        A, B = tpoly(M + 1, N + 1, beta)
        for poly, kappa in ((A, alpha), (B, alpha + beta)):
            for s, cc in poly.items():
                if cc == 0:
                    continue
                n = L - 1 + s            # f-term power: D(r1)/r1
                for kd in KINDS:
                    tot[kd] += coef * cc * reg(kd, n, kappa)

    for (L, M, N), v in CD.items():
        add(v, L, M, N, 2 * a, 2 * b)        # p_n p_m
        add(v, M, L, N, 2 * b, 2 * a)        # P p_n P p_m
    for (L, M, N), v in CX.items():
        add(-2 * v, L, M, N, a + b, a + b)   # - p_n P p_m - P p_n p_m
    return tot


def main():
    print("check of the regularised term formulas against cutoff integrals: max deviation %s" % mp.nstr(check_reg(), 5))
    # hydrogenic 1s check through the same machinery: psi = e^{-Z r1} e^{-Z r2} (symmetric product; use add directly)
    Z = mp.mpf(2)
    tot = {kd: mp.mpf(0) for kd in KINDS}
    A, B = tpoly(1, 1, 2 * Z)
    for poly, kappa in ((A, 2 * Z), (B, 4 * Z)):
        for s, cc in poly.items():
            for kd in KINDS:
                tot[kd] += cc * reg(kd, -1 + s, kappa)
    print("hydrogenic 1s^2 product (Z=2): <1/r>=%s (2)  <1/r^2>=%s (8)  <1/r^3>=%s (%s)  <1/r^4>=%s (%s)" % (
        mp.nstr(tot["1/r"] / tot["norm"], 15), mp.nstr(tot["1/r^2"] / tot["norm"], 15),
        mp.nstr(tot["1/r^3"] / tot["norm"], 15), mp.nstr(-4 * Z ** 3 * mp.log(2 * Z), 15),
        mp.nstr(tot["1/r^4"] / tot["norm"], 15), mp.nstr(8 * Z ** 4 * (mp.log(2 * Z) - 1), 15)))
    for fn in sys.argv[1:]:
        d = json.load(open(fn))
        basis = [tuple(e) for e in d["basis"]]
        c = [mp.mpf(s) for s in d["coeffs"]]
        a, b = frac(d["a"]), frac(d["b"])
        _tcache.clear()
        tot = expect(basis, c, a, b)
        N = tot["norm"]
        print("omega=%d N=%d a=%s b=%s  norm/NT=%s  Q53=<1/r1>=%s (matrix: %s)  Q11=<1/r1^2>=%s  Q56=<1/r1^3>=%s  Q57=<1/r1^4>=%s" % (
            d["omega"], d["N"], d["a"], d["b"], mp.nstr(N / mp.mpf(d["NT"]), 15), mp.nstr(tot["1/r"] / N, 13),
            d["Q53_<1/r1>"], mp.nstr(tot["1/r^2"] / N, 11), mp.nstr(tot["1/r^3"] / N, 11), mp.nstr(tot["1/r^4"] / N, 11)))


if __name__ == "__main__":
    main()
