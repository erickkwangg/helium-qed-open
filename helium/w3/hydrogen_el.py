#!/usr/bin/env python3
"""Task W3, step 2: the relativistic Bethe logarithm of a hydrogen-like 1s state (one-electron limit).

All numbers are **estimates** (ball arithmetic for the sums; the k integrals and the tail are numerical).
Plan and rule: helium/w3/NOTES.md sections 2 and 4 (rule H, pushed in 011f65f before this file existed).

Definitions (YPP18 = arXiv:1808.00806v3, one electron, charge Z, atomic units, alpha^7 m dropped):
    E_L1 = (2/3pi) FP int k dk P_L1,  P_L1 = 2 <H4 R' p G p> + <p G (H4 - <H4>) G p>,  H4 = -p^4/8 + (Z pi/2) delta
    E_L2 = (4/3pi) FP int k dk P_L2,  P_L2 = <dj G p>,   dj = -p p^2/2
    E_L3 = (2/3pi) FP int k dk P_L3,  P_L3 = (k^2/10) [3 <T G T> - 2 <W G p>]      (label eq:PL3c, L^2 = 0)
with G = 1/(E - H - k), R' = 1/(E - H)', and FP the finite part of NOTES.md section 2.

Radial form for the 1s state, R(r) = 2 Z^(3/2) exp(-Z r), reduced functions u = r * (radial function),
g_l = (H_l - eps)^-1 > 0 with eps = E - k (the angular algebra is checked in tests/test_w3_hydrogen.py):
    P    = -<r R'| g_1 |r R'>                                   (the dipole response)
    P_L2 = +<r [(E + Z/r) R]'| g_1 |r R'>
    P_L3 = (k^2/5) ( <r^3 R'| g_1 |r R'> - <r^2 R'| g_2 |r^2 R'> )
    P_L1 = -2 <r dR'| g_1 |r R'> - (1/2) ||t||^2 - E4 <y|y>,
           y = -g_1 r R',  t = (eps + Z/r) y - r R'  (so that p^4 on the p wave is 4 ||t||^2),
           dR = R' H4 R, the perturbed 1s function, in closed form (derived and checked by SymPy below).

Sturmian sums. With kappa = sqrt(-2 eps), nu = Z/kappa, S_n = (2 kappa r)^(l+1) exp(-kappa r) L_n^(2l+1)(2 kappa r):
    (H_l - eps) S_n = [kappa (n + l + 1) - Z] S_n / r,   int S_m S_n / r = delta_mn N_n,  N_n = (n + 2l + 1)!/n!,
    <f| g_l |h> = sum_n <f|S_n> <S_n|h> / (N_n [kappa (n + l + 1) - Z]).
For f = r^m exp(-Z r):  <S_n|f> = (2 kappa)^(-m-1) Gamma(mu+1) s^(-mu-1) [t^n] (1-t)^(m-l) (1+q t)^(-mu-1),
mu = l + 1 + m, s = (1 + nu)/2, q = (1 - nu)/(1 + nu); a factor ln r is the derivative with respect to mu.
Run:  python helium/w3/hydrogen_el.py --help
"""
import argparse
import functools
import json
import math
import pathlib
import sys

import sympy as sp
from flint import arb, ctx

HERE = pathlib.Path(__file__).resolve().parent


# ----------------------------------------------------------------------------------------------
# 1. Derivations (SymPy): the sources, the perturbed 1s function, the large-k constants
# ----------------------------------------------------------------------------------------------
_r, _Z = sp.symbols("r Z", positive=True)


def _lap(f, l=0):
    """Radial Laplacian on a function of r times a harmonic of order l."""
    return sp.diff(f, _r, 2) + 2 / _r * sp.diff(f, _r) - l * (l + 1) / _r**2 * f


def _avg(f):
    """int_0^oo f r^2 dr (f already contains the radial functions)."""
    return sp.simplify(sp.integrate(sp.expand(f * _r**2), (_r, 0, sp.oo)))


def _terms(expr):
    """expr = exp(-Z r) * sum c r^m ln(r)^j  ->  list of (c, m, j), with c a SymPy expression in Z."""
    L = sp.Symbol("L")
    body = sp.expand(sp.expand_log(sp.expand(sp.simplify(expr * sp.exp(_Z * _r))), force=True))
    body = sp.expand(body.subs(sp.log(_r), L))
    out = []
    for term in sp.Add.make_args(body):
        j = sp.degree(term, L) if term.has(L) else 0
        c, m = (term / L**j).as_coeff_exponent(_r)
        assert not c.has(_r) and not c.has(L), term
        out.append((sp.simplify(c), int(m), int(j)))
    return out


@functools.lru_cache(maxsize=None)
def derive():
    """Everything exact for the 1s state, as SymPy expressions in Z."""
    r, Z = _r, _Z
    R = 2 * Z ** sp.Rational(3, 2) * sp.exp(-Z * r)
    E = -Z**2 / 2
    assert _avg(R * R) == 1
    assert sp.simplify(-_lap(R) / 2 - Z / r * R - E * R) == 0
    delta = sp.simplify(R.subs(r, 0) ** 2 / (4 * sp.pi))  # <delta^3(r)>
    p2R = -_lap(R)
    p4 = _avg(p2R * p2R)  # <p^4> = ||p^2 psi||^2
    E4 = sp.simplify(-p4 / 8 + sp.pi * Z / 2 * delta)

    # perturbed function dR = [1/(E-H)'] H4 R:  (E - H) dR = (H4 - E4) R, <R|dR> = 0
    c = sp.Symbol("c")
    f = -Z**2 / 2 * sp.log(r) + Z / (4 * r) + c
    c_val = sp.solve(_avg(f * R * R), c)[0]
    dR = f.subs(c, c_val) * R
    lhs = _lap(dR) / 2 + (Z / r + E) * dR  # (E - H) dR for r > 0
    rhs = -_lap(_lap(R)) / 8 - E4 * R  # (H4 - E4) R for r > 0
    assert sp.simplify((lhs - rhs) / R) == 0
    # the delta function at the origin: lap(a/r) = -4 pi a delta. Left: (1/2) lap of the Z/(4r) term of dR.
    # Right: -(1/8) p^4 R has -(1/8) (-lap)(2Z/r R) -> -(1/8) 8 pi Z, plus the + pi Z/2 of H4.
    left_delta = sp.Rational(1, 2) * (-4 * sp.pi) * sp.limit(f * r, r, 0)
    right_delta = -sp.Rational(1, 8) * (4 * sp.pi) * sp.limit(sp.simplify(p2R / R) * r, r, 0) + sp.pi * Z / 2
    assert sp.simplify(left_delta - right_delta) == 0

    # the same through YPP18's regularized operator (label eq:HA): H4 R = H_A R + (H - E) Q R, Q = -Z/(4r)
    HA_R = -(E + Z / r) ** 2 / 2 * R - Z / 4 * sp.diff(R, r) / r**2
    cA = sp.Symbol("cA")
    fA = -Z**2 / 2 * sp.log(r) + cA
    dRA = fA.subs(cA, sp.solve(_avg(fA * R * R), cA)[0]) * R
    assert sp.simplify((_lap(dRA) / 2 + (Z / r + E) * dRA - (HA_R - E4 * R)) / R) == 0
    Q = -Z / (4 * r)
    assert sp.simplify((dR - (dRA - (Q - _avg(Q * R * R)) * R)) / R) == 0

    src = {
        "p": _terms(r * sp.diff(R, r)),  # r R'
        "R1": _terms(sp.diff(R, r)),  # R' (for <y| 1/r |r R'>)
        "dj": _terms(r * sp.diff((E + Z / r) * R, r)),
        "q1": _terms(r**3 * sp.diff(R, r)),
        "q2": _terms(r**2 * sp.diff(R, r)),
        "d1": _terms(r * sp.diff(dR, r)),
    }

    # --- large-k constants: our own expansion g_l = 1/k - h/k^2 + h^2/k^3 - ..., h = H_l - E
    def h(u, l):  # on reduced functions
        return -sp.diff(u, r, 2) / 2 + l * (l + 1) / (2 * r**2) * u - Z / r * u - E * u

    def ip(u, v):
        return sp.simplify(sp.integrate(sp.expand(u * v), (r, 0, sp.oo)))

    up, udj = r * sp.diff(R, r), r * sp.diff((E + Z / r) * R, r)
    u1, u2, ud1 = r**3 * sp.diff(R, r), r**2 * sp.diff(R, r), r * sp.diff(dR, r)
    own = {
        "P2": ip(up, up),  # <p^2>
        "D": ip(up, h(up, 1)),  # k P = -<p^2> + D/k
        "A1": -2 * ip(ud1, up),
        "A2": ip(udj, up),
        "G3": (ip(u1, up) - ip(u2, u2)) / 5,
        "F3": -(ip(u1, h(up, 1)) - ip(u2, h(u2, 2))) / 5,
        "A3": (ip(h(u1, 1), h(up, 1)) - ip(h(u2, 2), h(u2, 2))) / 5,
    }

    # --- YPP18's printed formulas in the one-electron limit (terms with the second electron dropped)
    # <1/r^3> regularized as in YPP18 lines 760-763: lim_a [int_a^oo R^2/r dr + 4 pi <delta> (gamma + ln a)].
    # By parts, int_a^oo R^2/r dr = -R(a)^2 ln a - int_a^oo (R^2)' ln r dr, and 4 pi <delta> = R(0)^2, so the
    # ln a terms cancel in the limit (SymPy's direct limit of the incomplete integral returns a spurious i pi;
    # tests/test_w3_hydrogen.py checks this form against the definition at small a with mpmath).
    r3 = sp.simplify(sp.EulerGamma * R.subs(r, 0) ** 2 - sp.integrate(sp.diff(R * R, r) * sp.log(r), (r, 0, sp.oo)))
    assert sp.im(r3.subs(Z, 2)) == 0
    EV2 = _avg(((E + Z / r) * R) ** 2)  # <(E - V)^2>
    X1 = Z**2 * E * _avg(R * R / r**2) + Z**3 * r3 - Z**2 / 2 * _avg(sp.diff(R, r) ** 2 / r**2)
    pdp = 0  # <p delta p> with YPP18's L = 0 projection (lines 1119-1122): p psi is a pure p wave
    sec = -2 * Z * _avg(dRA * sp.diff(R, r) / r**2)  # -2Z <H_A R' (r/r^3 . grad)>
    ln2 = sp.log(2)
    ypp = {
        "B1": sp.sqrt(2) * Z**2 * sp.pi * delta,
        "C1": Z**3 * sp.pi * delta,
        "D1": sec - 4 * E * E4 + Z / 2 * sp.pi * pdp + Z * (E**2 * _avg(R * R / r) + 2 * E * Z * _avg(R * R / r**2)
              + Z**2 * r3) - X1 / 2 + (E + Z**2 * (-7 + 9 * ln2)) * sp.pi * Z * delta,
        "A2": 2 * EV2,
        "B2": -sp.sqrt(2) * Z**2 * 4 * sp.pi * delta,
        "C2": Z**3 / 2 * 4 * sp.pi * delta,
        "D2": -(E / 2 - Z**2 * (5 - 3 * ln2) / 2) * 4 * sp.pi * Z * delta + X1,
        "G3": sp.Integer(0),
        "F3": _avg((E + Z / r) * R * R),
        "A3_printed": (-sp.Rational(4, 5) * EV2 - 2 * sp.pi * Z * delta) / 10,  # lines 893-905 as printed
        "B3": 2 * sp.sqrt(2) * Z**2 * 4 * sp.pi * delta,
        "C3": -2 * Z**3 * 4 * sp.pi * delta,
        "D3": (-20 * X1 + sp.Rational(3, 4) * 4 * sp.pi * Z * pdp
               + (7 * E / 2 - 83 * Z**2 / 4 + 10 * Z**2 * ln2) * 4 * sp.pi * Z * delta) / 5,
    }
    ypp = {k_: sp.simplify(v) for k_, v in ypp.items()}
    return {"R": R, "E": E, "E4": E4, "delta": delta, "dR": dR, "src": src, "own": own, "ypp": ypp,
            "r3": r3, "X1": sp.simplify(X1)}


def constants(Z=1):
    """The constants of the finite parts at charge Z, as SymPy numbers: A to G for i = 1, 2, 3.
    A_i, F3, G3 from our own expansion; B_i, C_i, D_i from YPP18's formulas (checked by the free fit)."""
    d = derive()
    s = lambda e: sp.simplify(e.subs(_Z, Z))  # noqa: E731
    o, y = d["own"], d["ypp"]
    return {
        1: {"G": sp.Integer(0), "F": sp.Integer(0), "A": s(o["A1"]), "B": s(y["B1"]), "C": s(y["C1"]), "D": s(y["D1"])},
        2: {"G": sp.Integer(0), "F": sp.Integer(0), "A": s(o["A2"]), "B": s(y["B2"]), "C": s(y["C2"]), "D": s(y["D2"])},
        3: {"G": s(o["G3"]), "F": s(o["F3"]), "A": s(o["A3"]), "B": s(y["B3"]), "C": s(y["C3"]), "D": s(y["D3"])},
    }


# ----------------------------------------------------------------------------------------------
# 2. Sturmian sums in ball arithmetic
# ----------------------------------------------------------------------------------------------
def _to_arb(e, Z):
    """A SymPy expression in Z -> arb at the current precision."""
    e = sp.sympify(e).subs(_Z, Z)
    digits = int(ctx.prec * 0.30103) + 10
    return arb(str(sp.N(e, digits)))


class Sturm:
    """Sturmian sums for one (Z, k, l). Z a positive rational or int, k an arb >= 0."""

    def __init__(self, Z, k, l, nterms=None):
        self.Z, self.l, self.a = Z, l, 2 * l + 1
        self.Zb = arb(Z) if isinstance(Z, int) else _to_arb(sp.Rational(Z), 1)
        self.k = arb(k)
        self.kappa = (self.Zb * self.Zb + 2 * self.k).sqrt()
        self.nu = self.Zb / self.kappa
        self.s = (1 + self.nu) / 2
        self.q = (1 - self.nu) / (1 + self.nu)
        qf = float(self.q.mid())
        if nterms is None:
            need = ctx.prec * math.log(2) + 80
            nterms = 60 if qf < 1e-6 else int(need / -math.log(qf)) + 60
        self.N = nterms
        a = self.a
        self.Nn = [None] * self.N  # N_n = Gamma(n + a + 1)/n!
        v = arb(math.factorial(a))
        for n in range(self.N):
            self.Nn[n] = v
            v = v * (n + a + 1) / (n + 1)
        self.dn = [self.kappa * (n + l + 1) - self.Zb for n in range(self.N)]
        self._cache = {}

    def _series(self, sigma, e, logs):
        """[t^n] (1-t)^(-e) (1+qt)^(-sigma), and the same times [ln(1-t) - ln(1+qt)] if logs."""
        key = (sigma, e, logs)
        if key in self._cache:
            return self._cache[key]
        N, q = self.N, self.q
        b = [arb(1)] * N
        for n in range(N - 1):
            b[n + 1] = -b[n] * q * (sigma + n) / (n + 1)
        lg = None
        if logs:
            hcoef = arb(1)  # [t^n] (1+qt)^(1-sigma)
            Hs = arb(0)  # partial sums of hcoef
            g = [arb(0)] * N  # [t^n] (1+qt)^(-sigma) ln(1-t):  g_{n+1} = -[q (n+sigma) g_n + Hs_n]/(n+1)
            harm = arb(0)  # sum_{j<n} 1/(sigma + j)
            lg = [arb(0)] * N
            for n in range(N):
                Hs = Hs + hcoef
                lg[n] = g[n] + b[n] * harm  # minus B ln(1+qt) = + b_n harm_n
                if n + 1 < N:
                    g[n + 1] = -(q * (n + sigma) * g[n] + Hs) / (n + 1)
                harm = harm + arb(1) / (sigma + n)
                hcoef = -hcoef * q * (sigma - 1 + n) / (n + 1)

        def shift(c):
            c = list(c)
            for _ in range(max(e, 0)):  # divide by (1 - t): partial sums
                acc = arb(0)
                for n in range(N):
                    acc = acc + c[n]
                    c[n] = acc
            for _ in range(max(-e, 0)):  # multiply by (1 - t): differences
                for n in range(N - 1, 0, -1):
                    c[n] = c[n] - c[n - 1]
            return c

        out = (shift(b), shift(lg) if logs else None)
        self._cache[key] = out
        return out

    def overlaps(self, terms):
        """<S_n| sum c r^m ln(r)^j exp(-Z r)> for n < N. terms: list of (c as SymPy in Z, m, j), j in {0, 1}."""
        out = [arb(0)] * self.N
        for c, m, j in terms:
            mu = self.l + 1 + m
            assert mu >= 0 and j in (0, 1)
            c0, clog = self._series(mu + 1, self.l - m, j == 1)
            pref = _to_arb(c, self.Z) * arb(math.factorial(mu)) / ((2 * self.kappa) ** (m + 1) * self.s ** (mu + 1))
            if j == 0:
                for n in range(self.N):
                    out[n] = out[n] + pref * c0[n]
            else:
                const = arb(mu + 1).digamma() - self.s.log() - (2 * self.kappa).log()
                for n in range(self.N):
                    out[n] = out[n] + pref * (const * c0[n] + clog[n])
        return out

    def element(self, cf, cg):
        """<f| (H_l - eps)^-1 |g> from the overlap lists."""
        tot = arb(0)
        for n in range(self.N):
            tot = tot + cf[n] * cg[n] / (self.Nn[n] * self.dn[n])
        return tot


def responses(Z, k, parts=(1, 2, 3)):
    """P (dipole), P_L1, P_L2, P_L3 of the 1s state at photon energy k (arb), plus pieces for checks."""
    d = derive()
    src = d["src"]
    k = arb(k)
    Zb = _to_arb(sp.Rational(Z), 1)
    eps = -Zb * Zb / 2 - k
    s1 = Sturm(Z, k, 1)
    cp = s1.overlaps(src["p"])
    out = {"P": -s1.element(cp, cp)}
    if 2 in parts:
        out["P_L2"] = s1.element(s1.overlaps(src["dj"]), cp)
    if 3 in parts:
        s2 = Sturm(Z, k, 2, nterms=s1.N)
        c2 = s2.overlaps(src["q2"])
        out["P_L3"] = k * k / 5 * (s1.element(s1.overlaps(src["q1"]), cp) - s2.element(c2, c2))
    if 1 in parts:
        N, a, kap = s1.N, s1.a, s1.kappa
        y = [-cp[n] / (s1.Nn[n] * s1.dn[n]) for n in range(N)]
        cR1 = s1.overlaps(src["R1"])
        yy = arb(0)  # <y|y>: tridiagonal overlap of the Sturmians
        y1 = arb(0)  # <y|1/r|y>
        yp = arb(0)  # <y|r R'>
        yR = arb(0)  # <y|R'>
        for n in range(N):
            yy = yy + (2 * n + a + 1) * s1.Nn[n] * y[n] * y[n]
            if n + 1 < N:
                yy = yy - 2 * (n + 1) * s1.Nn[n + 1] * y[n] * y[n + 1]
            y1 = y1 + s1.Nn[n] * y[n] * y[n]
            yp = yp + y[n] * cp[n]
            yR = yR + y[n] * cR1[n]
        yy = yy / (2 * kap)
        y2 = arb(0)  # <y|1/r^2|y> = (2 kappa/a) sum_mn y_m y_n N_min(m,n)
        suffix = arb(0)
        for n in range(N - 1, -1, -1):
            y2 = y2 + s1.Nn[n] * y[n] * (y[n] + 2 * suffix)
            suffix = suffix + y[n]
        y2 = y2 * 2 * kap / a
        p2 = _to_arb(d["own"]["P2"], Z)
        E4 = _to_arb(d["E4"], Z)
        t2 = eps * eps * yy + 2 * eps * Zb * y1 + Zb * Zb * y2 - 2 * eps * yp - 2 * Zb * yR + p2
        pwf = -2 * s1.element(s1.overlaps(src["d1"]), cp)
        ver = -t2 / 2 - E4 * yy
        out.update({"P_L1": pwf + ver, "pwf": pwf, "ver": ver, "yy": yy, "y1": y1, "y2": y2, "yR": yR, "t2": t2})
    return out


def kP(Z, k, i):
    """k P_Li(k) as an arb."""
    return arb(k) * responses(Z, k, parts=(i,))["P_L%d" % i]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--constants", action="store_true", help="print the exact constants at Z = 1 and Z = 2")
    ap.add_argument("--point", type=float, help="print P, P_L1, P_L2, P_L3 at this k (Z = 1)")
    ap.add_argument("--prec", type=int, default=256)
    args = ap.parse_args()
    ctx.prec = args.prec
    if args.constants:
        d = derive()
        for name in ("own", "ypp"):
            for k_, v in d[name].items():
                print(name, k_, "=", v, "  Z=1:", sp.N(v.subs(_Z, 1), 20))
        print("E4 =", d["E4"], " <1/r^3> =", d["r3"], " X1 =", d["X1"])
    if args.point is not None:
        for k_, v in responses(1, arb(str(args.point))).items():
            print(k_, v)
