#!/usr/bin/env python3
"""RV1 area G: reviewer's own variational wave function for helium 2^3S (infinite nuclear mass).

Independent of the project's code: imports nothing from the repository.
Differences from the project's route (helium/wavefunctions/):
  * basis: ONE Hylleraas exponent pair (a, b) (project: two pairs (5/2,4/5) and (4,4));
  * integrals: perimetric coordinates u,v,w, every term of the triple sum positive
    (project: its own closed forms in integrals.py);
  * kinetic energy: symmetric gradient form (1/2)<grad f . grad g>;
  * eigenvector: inverse iteration with Arb LU solves.

Basis functions:  phi = r1^i r2^j r12^k exp(-a r1 - b r2)  -  (1 <-> 2),   i+j+k <= Omega.
All matrix elements are exact rationals (python-flint fmpq); the eigenvector is solved in Arb
at 600 bits; the final numbers are ESTIMATES (variational, finite basis).

Normalisation convention used internally ("T-normalisation"):
  int d^3r1 d^3r2 F(r1,r2,r12) = 8 pi^2 int r1 r2 r12 F dr1 dr2 dr12,  and the 8 pi^2 is dropped.
  T(l,m,n) = int_0^inf dr1 int_0^inf dr2 int_{|r1-r2|}^{r1+r2} dr12  r1^l r2^m r12^n e^{-alpha r1 - beta r2}
With u = -r1+r2+r12, v = r1-r2+r12, w = r1+r2-r12 (each 0..inf): r1=(v+w)/2, r2=(u+w)/2,
r12=(u+v)/2, dr1 dr2 dr12 = du dv dw / 4.

Delta-function operators (PYP21 Table 4 convention: the operator as written, electron 1 only):
  <4 pi delta^3(r1) f(r2)> = 2 int_0^inf r^2 f(r) psi(0,r,r)^2 dr / N_T ,  N_T = c.S.c .

Usage: python3 indep_hyl.py OMEGA A_NUM A_DEN B_NUM B_DEN [outfile.json]
"""
import sys, json, math, time
from flint import fmpq, fmpq_mat, arb, arb_mat, ctx
import mpmath as mp

FACT = [math.factorial(k) for k in range(400)]


class TTable:
    """Exact T(l,m,n; alpha,beta) by the perimetric triple sum (all terms positive)."""

    def __init__(self, alpha, beta):
        self.X = {'A': alpha / 2, 'B': beta / 2, 'C': (alpha + beta) / 2}
        self._F, self._G, self._T = {}, {}, {}

    def F(self, which, k):
        key = (which, k)
        v = self._F.get(key)
        if v is None:
            v = fmpq(FACT[k]) / self.X[which] ** (k + 1)
            self._F[key] = v
        return v

    def G(self, q, p, n):
        key = (q, p, n)
        v = self._G.get(key)
        if v is None:
            v = fmpq(0)
            for s in range(n + 1):
                v += math.comb(n, s) * self.F('B', q + s) * self.F('A', p + n - s)
            self._G[key] = v
        return v

    def T(self, l, m, n):
        key = (l, m, n)
        v = self._T.get(key)
        if v is None:
            if l < 0 or m < 0 or n < 0:
                raise ValueError("negative power %r" % (key,))
            v = fmpq(0)
            for p in range(l + 1):
                cl = math.comb(l, p)
                for q in range(m + 1):
                    v += cl * math.comb(m, q) * self.F('C', l - p + m - q) * self.G(q, p, n)
            v = v / (4 * 2 ** (l + m + n))
            self._T[key] = v
        return v


def pmul(A, B, extra=((0, 0, 0),), coef=1):
    """Product of two polynomials (lists of ((l,m,n), c)), times sum of monomials 'extra'."""
    out = {}
    for ea, ca in A:
        for eb, cb in B:
            c = ca * cb * coef
            for ex in extra:
                if len(ex) == 2:
                    (dl, dm, dn), cx = ex
                else:
                    (dl, dm, dn), cx = ex, 1
                e = (ea[0] + eb[0] + dl, ea[1] + eb[1] + dm, ea[2] + eb[2] + dn)
                out[e] = out.get(e, 0) + c * cx
    return out


def padd(*dicts):
    out = {}
    for d in dicts:
        for e, c in d.items():
            out[e] = out.get(e, 0) + c
    return out


def pint(P, tt):
    s = fmpq(0)
    for e, c in P.items():
        if c != 0:
            s += c * tt.T(*e)
    return s


def derivs(p):
    """d/dr1, d/dr2, d/dr12 of r1^i r2^j r12^k e^{-a r1 - b r2} as polynomial lists."""
    i, j, k, a, b = p
    f1 = [((i, j, k), -a)] + ([((i - 1, j, k), i)] if i else [])
    f2 = [((i, j, k), -b)] + ([((i, j - 1, k), j)] if j else [])
    f12 = [((i, j, k - 1), k)] if k else []
    return f1, f2, f12


def prim_me(p, q, tt):
    """Overlap, <1/r1+1/r2>, <1/r12>, kinetic energy between two primitives (T-normalised)."""
    i, j, k, a, b = p
    i2, j2, k2, a2, b2 = q
    L, M, N = i + i2, j + j2, k + k2
    S = tt.T(L + 1, M + 1, N + 1)
    Vn = tt.T(L, M + 1, N + 1) + tt.T(L + 1, M, N + 1)
    Vee = tt.T(L + 1, M + 1, N)
    f1, f2, f12 = derivs(p)
    g1, g2, g12 = derivs(q)
    h = fmpq(1, 2)
    qd = fmpq(1, 4)
    vol = ((1, 1, 1),)
    # (1/2) r1 r2 r12 [f1 g1 + f2 g2 + 2 f12 g12]
    P = padd(pmul(f1, g1, vol, h), pmul(f2, g2, vol, h), pmul(f12, g12, vol, 1))
    # (1/4) r2 (r1^2 + r12^2 - r2^2) (f1 g12 + f12 g1)
    e1 = (((2, 1, 0), 1), ((0, 1, 2), 1), ((0, 3, 0), -1))
    P = padd(P, pmul(f1, g12, e1, qd), pmul(f12, g1, e1, qd))
    # (1/4) r1 (r2^2 + r12^2 - r1^2) (f2 g12 + f12 g2)
    e2 = (((1, 2, 0), 1), ((1, 0, 2), 1), ((3, 0, 0), -1))
    P = padd(P, pmul(f2, g12, e2, qd), pmul(f12, g2, e2, qd))
    K = pint(P, tt)
    return S, Vn, Vee, K


def build(omega, a, b, Z=2):
    basis = [(i, j, k) for i in range(omega + 1) for j in range(omega + 1 - i)
             for k in range(omega + 1 - i - j)]
    n = len(basis)
    ttd = TTable(2 * a, 2 * b)      # direct:   p_n * p_m
    ttx = TTable(a + b, a + b)      # exchange: p_n * P12 p_m
    Sm = [[None] * n for _ in range(n)]
    Vnm = [[None] * n for _ in range(n)]
    Vem = [[None] * n for _ in range(n)]
    Km = [[None] * n for _ in range(n)]
    for x in range(n):
        i, j, k = basis[x]
        p = (i, j, k, a, b)
        for y in range(x, n):
            i2, j2, k2 = basis[y]
            qd_ = (i2, j2, k2, a, b)
            qx_ = (j2, i2, k2, b, a)
            d = prim_me(p, qd_, ttd)
            e = prim_me(p, qx_, ttx)
            vals = [2 * (d[t] - e[t]) for t in range(4)]
            for mat, v in zip((Sm, Vnm, Vem, Km), vals):
                mat[x][y] = v
                mat[y][x] = v
    return basis, Sm, Vnm, Vem, Km


def to_mpf(x):
    m, e = x.mid().man_exp()
    return mp.mpf(int(m)) * mp.mpf(2) ** int(e)


def solve_lowest(Hq, Sq, n, sigma0=fmpq(-22, 10), iters=14):
    Ha = arb_mat(fmpq_mat(n, n, [Hq[x][y] for x in range(n) for y in range(n)]))
    Sa = arb_mat(fmpq_mat(n, n, [Sq[x][y] for x in range(n) for y in range(n)]))
    x = arb_mat(n, 1, [1 + (t % 3) for t in range(n)])
    sigma = arb(sigma0)
    E = None
    hist = []
    for it in range(iters):
        Mm = Ha - Sa * sigma
        y = Mm.solve(Sa * x)
        y = y.mid()
        big = max(abs(float(y[t, 0])) for t in range(n))
        x = (y * (arb(1) / arb(big))).mid()
        num = (x.transpose() * Ha * x)[0, 0]
        den = (x.transpose() * Sa * x)[0, 0]
        E = (num / den)
        hist.append(to_mpf(E))
        if it >= 2:
            # move the shift close to (but below) the current estimate
            sigma = arb(E.mid()) - arb(10) ** (-6)
        if it >= 4 and abs(hist[-1] - hist[-2]) < mp.mpf(10) ** (-45):
            break
    return x, E, hist


def harmonic(n):
    return sum(mp.mpf(1) / k for k in range(1, n + 1))


def delta_ops(basis, c, a, b, NT):
    """Q1, Q3, Q52 from psi(0, r, r) = Pb(r) e^{-b r} - Pa(r) e^{-a r}."""
    Pa, Pb = {}, {}
    for (i, j, k), cn in zip(basis, c):
        if i == 0:
            Pb[j + k] = Pb.get(j + k, 0) + cn     # r1^0 r2^j r12^k e^{-a*0 - b r2}
        if j == 0:
            Pa[i + k] = Pa.get(i + k, 0) + cn     # exchange term: r1^0 r2^i r12^k e^{-a r2}
    am, bm = mp.mpf(int(a.p)) / int(a.q), mp.mpf(int(b.p)) / int(b.q)

    def I(n, cc, log):
        base = mp.factorial(n) / cc ** (n + 1)
        return base * (harmonic(n) - mp.log(cc)) if log else base

    def quad(w, log):
        tot = mp.mpf(0)
        for (PA, PB, cc, sgn) in ((Pb, Pb, 2 * bm, 1), (Pa, Pb, am + bm, -2), (Pa, Pa, 2 * am, 1)):
            for m1, c1 in PA.items():
                for m2, c2 in PB.items():
                    tot += sgn * c1 * c2 * I(m1 + m2 + w, cc, log)
        return tot

    Q1 = 2 * quad(2, False) / NT
    Q3 = 2 * quad(1, False) / NT
    Q52 = 2 * quad(1, True) / NT       # (ln r + gamma): int r^n (ln r+gamma) e^{-cr} = n!/c^{n+1}(H_n - ln c)
    return Q1, Q3, Q52


def main():
    omega = int(sys.argv[1])
    a = fmpq(int(sys.argv[2]), int(sys.argv[3]))
    b = fmpq(int(sys.argv[4]), int(sys.argv[5]))
    out = sys.argv[6] if len(sys.argv) > 6 else None
    ctx.prec = 600
    mp.mp.dps = 60
    t0 = time.time()

    # self-tests of the integral table (exact)
    tt = TTable(fmpq(3), fmpq(5, 2))
    al, be = fmpq(3), fmpq(5, 2)
    assert tt.T(1, 1, 1) == 8 / (al ** 3 * be ** 3)            # (1/8pi^2) int e^{-al r1} e^{-be r2}
    assert tt.T(0, 1, 1) == 4 / (al ** 2 * be ** 3)            # <1/r1>
    assert tt.T(3, 1, 1) == 8 * 12 / (al ** 5 * be ** 3)        # <r1^2>: int r^4 e^{-al r} = 24/al^5
    # <1/r12> between 1s-type exponentials: (1/8pi^2) int int e^{-al r1-be r2}/r12
    #   = 4 (al^2 + 3 al be + be^2) / (al^2 be^2 (al+be)^3)   [standard two-centre result]
    assert tt.T(1, 1, 0) == 4 * (al ** 2 + 3 * al * be + be ** 2) / (al ** 2 * be ** 2 * (al + be) ** 3)
    # <r12^2> = <r1^2> + <r2^2>  (cross term averages to zero)
    assert tt.T(1, 1, 3) == tt.T(3, 1, 1) + tt.T(1, 3, 1)

    basis, Sm, Vnm, Vem, Km = build(omega, a, b)
    n = len(basis)
    Z = 2
    Hm = [[Km[x][y] - Z * Vnm[x][y] + Vem[x][y] for y in range(n)] for x in range(n)]
    t1 = time.time()
    x, E, hist = solve_lowest(Hm, Sm, n)
    t2 = time.time()
    c = [to_mpf(x[t, 0]) for t in range(n)]

    def ev(M):
        s = mp.mpf(0)
        for xx in range(n):
            row = M[xx]
            acc = mp.mpf(0)
            for yy in range(n):
                v = row[yy]
                acc += (mp.mpf(int(v.p)) / mp.mpf(int(v.q))) * c[yy]
            s += c[xx] * acc
        return s

    NT = ev(Sm)
    Ekin = ev(Km) / NT
    Vn = ev(Vnm) / NT
    Vee = ev(Vem) / NT
    Etot = Ekin - Z * Vn + Vee
    Q1, Q3, Q52 = delta_ops(basis, c, a, b, NT)
    res = {
        "state": "2^3S", "omega": omega, "N": n, "a": str(a), "b": str(b),
        "E": mp.nstr(Etot, 20), "E_history_last": [mp.nstr(h, 20) for h in hist[-3:]],
        "virial_minus_V_over_2T": mp.nstr(-(Etot - Ekin) / (2 * Ekin), 15),
        "T": mp.nstr(Ekin, 15), "Q53_<1/r1>": mp.nstr(Vn / 2, 15), "Q7_<1/r12>": mp.nstr(Vee, 15),
        "Q1": mp.nstr(Q1, 15), "Q3": mp.nstr(Q3, 15), "Q52": mp.nstr(Q52, 15),
        "seconds_build": round(t1 - t0, 1), "seconds_solve": round(t2 - t1, 1),
    }
    print(json.dumps(res, indent=1))
    if out:
        res["basis"] = basis
        res["coeffs"] = [mp.nstr(v, 40) for v in c]
        res["NT"] = mp.nstr(NT, 40)
        with open(out, "w") as fh:
            json.dump(res, fh)


if __name__ == "__main__":
    main()
