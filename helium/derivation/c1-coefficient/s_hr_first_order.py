"""H2 run 4: S_HR,1, the 1/Z coefficient of S_HR = <H_R' (E - H)'^-1 H_R>, with the singular parts exact (exploratory, D-003).

S(lambda) = <h' phi| R |h_R(lambda) phi> (Z-scaled, lambda = 1/Z; reading of run 3: both operators act on the
eigenstate phi). With psi1 = d phi/d lambda (<psi0|psi1> = 0), E1 = <1/r12>_0 and
dR/dlambda = R (V - E1) R - |psi0><psi1| R - R |psi1><psi0| (checked in code: s1_formula_check.py), the first-order
coefficient is S1 = T1 + T2 + T3 + T4a + T4b + T4c:
  T1  = <h' psi1 | chi_R>                    chi_R = R0 h_R0 psi0   (closed form, s_hr_dl.py)
  T2  = <chi' | h_R0 psi1>                   chi'  = R0 h' psi0     (closed form, s_hr_dl.py)
  T3  = <chi' | h_R1 psi0>,  h_R1 = -(E0 + 1/r1 + 1/r2)(E1 - 1/r12) + orbit-orbit (lambda^1 part of h_R)
  T4a = <chi' | (V - E1) | chi_R>
  T4b = -<h' psi0|psi0> <psi1|chi_R>
  T4c = -<chi'|psi1> <h_R0>_0
(normalized psi0; the code uses pair_function.py's unnormalized psi0 and divides by N0). h_R0 acting on psi1 is
the operator form -(1/2)(E0 + 1/r1 + 1/r2)^2 - (1/4) sum_a r_a^-2 d/dr_a + (1/4) lap_1 lap_2 (YPP23 lines 323-336).

psi1 comes from pair_function.py (the state's own channel, exact rational Galerkin solve per basis); only that
channel enters, because chi', chi_R, h' and h_R0 keep each electron's l, and V's channel block is the monopole
(3S) or monopole and exchange dipole (3P). The orbit-orbit part of T3 vanishes for 3S (the s-s angular
cancellation, sections 4b and 4c); for 3P it is not included here (flagged in the output) but computed by
oo_t3_3p.py and added in c1_71_result.py.

Arithmetic: mpmath at 40 digits. One-electron integrals int r^n ln^k r e^(-g r) in closed form (digamma);
two-electron integrals int int (...) r<^k/r>^(k+1) by the closed form
  int_0^inf dx x^p e^(-a x) int_0^x dy y^q e^(-b y) = Gamma(p+q+2) / ((q+1)(a+b)^(p+q+2)) 2F1(1, p+q+2; q+2; b/(a+b)),
with ln x, ln y factors as derivatives in p, q (mpmath.diff); checked against pair_function.K's exact rationals.
T1, T2, T4b, T4c depend on the basis through psi1 only; their limits are ESTIMATES (sequence of bases).
T3 and T4a use only closed forms (no basis): numerically exact to far more digits than needed.
"""

import argparse
import pathlib
import sys
import time
from fractions import Fraction
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pair_function as pf  # noqa: E402
import s_hr_dl as dl  # noqa: E402

mp.mp.dps = 40
E0 = Fraction(-5, 8)


def mpq(x):
    """fmpq / Fraction / sympy number -> mpf."""
    if isinstance(x, Fraction):
        return mp.mpf(x.numerator) / x.denominator
    if hasattr(x, "p") and hasattr(x, "q") and not isinstance(x, sp.Basic):  # fmpq
        return mp.mpf(int(x.p)) / int(x.q)
    return mp.mpf(str(sp.N(x, 60)))


# ------------------------------------------------------------------ integrals
@lru_cache(maxsize=None)
def I1(n, k, g):
    """int_0^inf r^n ln^k r e^(-g r) dr (n >= 0 integer, k <= 4)."""
    if n < 0:
        raise ValueError(f"divergent r^{n}")
    gg = mpq(g)
    if k == 0:
        return mp.factorial(n) / gg ** (n + 1)
    return mp.diff(lambda s: mp.gamma(s + 1) / gg ** (s + 1), n, k)


@lru_cache(maxsize=None)
def _G(p, kp, gp, q, kq, gq):
    """int_0^inf dx x^p ln^kp x e^(-gp x) int_0^x dy y^q ln^kq y e^(-gq y)."""
    a, b = mpq(gp), mpq(gq)

    def G(pp, qq):
        return (mp.gamma(pp + qq + 2) / ((qq + 1) * (a + b) ** (pp + qq + 2))
                * mp.hyp2f1(1, pp + qq + 2, qq + 2, b / (a + b)))
    if kp == 0 and kq == 0:
        return G(mp.mpf(p), mp.mpf(q))
    return mp.diff(G, (mp.mpf(p), mp.mpf(q)), (kp, kq))


@lru_cache(maxsize=None)
def J(a, ka, ga, b, kb, gb, k):
    """int int x^a ln^ka x e^(-ga x) y^b ln^kb y e^(-gb y) r<^k / r>^(k+1) dx dy."""
    return _G(a - k - 1, ka, ga, b + k, kb, gb) + _G(b - k - 1, kb, gb, a + k, ka, ga)


# ------------------------------------------------------------------ one-electron term dicts {(n, k, g): c}
def d_dr(f):
    out = {}
    for (n, k, g), c in f.items():
        for key, cc in (((n - 1, k, g), c * n), ((n, k, g), -c * mpq(g)), ((n - 1, k - 1, g), c * k)):
            if key[1] >= 0 and cc != 0:
                out[key] = out.get(key, 0) + cc
    return out


def shift(f, p, coef=1):
    return {(n + p, k, g): coef * c for (n, k, g), c in f.items()}


def addd(*fs):
    out = {}
    for f in fs:
        for key, c in f.items():
            out[key] = out.get(key, 0) + c
    return out


def p2(f, l):
    """p^2 = -lap on f(r) Y_lm."""
    d1 = d_dr(f)
    d2 = d_dr(d1)
    return addd(shift(d2, 0, -1), shift(d1, -1, -2), shift(f, -2, l * (l + 1)))


def rdr(f):
    """r^-2 d/dr."""
    return shift(d_dr(f), -2)


# ------------------------------------------------------------------ two-electron functions {(t1, t2): c}
def prod(f1, f2, coef=1):
    return {(a, b): coef * c1 * c2 for a, c1 in f1.items() for b, c2 in f2.items()}


def add2(*Fs):
    out = {}
    for F in Fs:
        for key, c in F.items():
            out[key] = out.get(key, 0) + c
    return {k_: c for k_, c in out.items() if c != 0}


def swap(F):
    return {(b, a): c for (a, b), c in F.items()}


def apply1(F, op, which):
    """Apply a one-electron op (term dict -> term dict) to electron `which` (0 or 1)."""
    out = {}
    for (a, b), c in F.items():
        res = op({a: c}) if which == 0 else op({b: c})
        for t, cc in res.items():
            key = (t, b) if which == 0 else (a, t)
            out[key] = out.get(key, 0) + cc
    return out


def mulpow(F, p1, p2_, coef=1):
    return {((a[0] + p1,) + a[1:], (b[0] + p2_,) + b[1:]): coef * c for (a, b), c in F.items()}


def ovl(A, B):
    tot = mp.mpf(0)
    for (a1, a2), ca in A.items():
        for (b1, b2), cb in B.items():
            tot += ca * cb * I1(a1[0] + b1[0] + 2, a1[1] + b1[1], a1[2] + b1[2]) * \
                I1(a2[0] + b2[0] + 2, a2[1] + b2[1], a2[2] + b2[2])
    return tot


def vform(A, B, state):
    """<A| 1/r12 |B> in the channel (3S: monopole; 3P: monopole - exchange dipole/3, F(rs, rp) convention)."""
    tot = mp.mpf(0)
    for (a1, a2), ca in A.items():
        for (b1, b2), cb in B.items():
            d = J(a1[0] + b1[0] + 2, a1[1] + b1[1], a1[2] + b1[2], a2[0] + b2[0] + 2, a2[1] + b2[1], a2[2] + b2[2], 0)
            if state == "3S":
                tot += ca * cb * d
            else:
                x = J(a1[0] + b2[0] + 2, a1[1] + b2[1], a1[2] + b2[2], a2[0] + b1[0] + 2, a2[1] + b1[1], a2[2] + b1[2], 1)
                tot += ca * cb * (d - x / 3)
    return tot


# ------------------------------------------------------------------ the state's functions
def orbitals(state):
    def conv(f):
        return {(n, k, Fraction(int(g.p), int(g.q))): mpq(c) for (n, k, g), c in f.items()}
    u = conv(dl.ORB["1s"][0])
    v = conv(dl.ORB["2s" if state == "3S" else "2p"][0])
    return u, v, conv


def build(state):
    """psi0, chi' (R0 h' psi0), chi_R (R0 h_R0 psi0) as two-electron dicts (pair_function's conventions)."""
    u, v, conv = orbitals(state)
    D = dl.dl_functions(state)
    vn = "2s" if state == "3S" else "2p"
    wpu, wpv = conv(D[("hp", "1s")][0]), conv(D[("hp", vn)][0])
    wru, wrv = conv(D[("hr", "1s")][0]), conv(D[("hr", vn)][0])
    if state == "3S":
        def A(F):
            return add2(F, {k_: -c for k_, c in swap(F).items()})
        psi0 = A(prod(u, v))
        chip = A(add2(prod(wpu, v), prod(u, wpv)))
        chir = A(add2(prod(wru, v), prod(u, wrv)))
    else:  # F(rs, rp): s electron first
        psi0 = prod(u, v)
        chip = add2(prod(wpu, v), prod(u, wpv))
        chir = add2(prod(wru, v), prod(u, wrv))
    return psi0, chip, chir


def l2_of(state):
    return 0 if state == "3S" else 1


def op_hp(F, state):
    """h' = -2 sum_a r_a^-2 d/dr_a."""
    return {k_: -2 * c for k_, c in add2(apply1(F, rdr, 0), apply1(F, rdr, 1)).items()}


def op_W(F):
    """(E0 + 1/r1 + 1/r2) F."""
    return add2({k_: mpq(E0) * c for k_, c in F.items()}, mulpow(F, -1, 0), mulpow(F, 0, -1))


def op_hR0(F, state):
    """Operator form of h_R at lambda^0: -(1/2)(E0 + 1/r1 + 1/r2)^2 - (1/4) sum r^-2 d/dr + (1/4) p1^2 p2^2."""
    l2 = l2_of(state)
    W2 = op_W(op_W(F))
    der = add2(apply1(F, rdr, 0), apply1(F, rdr, 1))
    pp = apply1(apply1(F, lambda f: p2(f, 0), 0), lambda f: p2(f, l2), 1)
    return add2({k_: -c / 2 for k_, c in W2.items()}, {k_: -c / 4 for k_, c in der.items()},
                {k_: c / 4 for k_, c in pp.items()})


def psi1_dict(sol):
    out = {}
    for c, n1, m1, n2, m2 in sol["psi1"]:
        key = ((n1, 0, Fraction(m1, 2)), (n2, 0, Fraction(m2, 2)))
        out[key] = out.get(key, 0) + mpq(c)
    return out


def closed_form_parts(state):
    """Everything that does not involve psi1: S0 (check), T3 (without orbit-orbit), T4a, and the pieces of T4b/T4c."""
    psi0, chip, chir = build(state)
    N0 = ovl(psi0, psi0)
    E1 = vform(psi0, psi0, state) / N0
    hp0 = op_hp(psi0, state)
    S0 = ovl(hp0, chir) / N0
    hr0 = op_hR0(psi0, state)
    E40 = ovl(psi0, hr0) / N0
    # checks: chi' and chi_R orthogonal to psi0; (E0 - H0) chi = O psi0 - <O> psi0 tested by overlaps below
    o1 = ovl(psi0, chip) / N0
    o2 = ovl(psi0, chir) / N0
    Wpsi0 = op_W(psi0)
    T3 = (-E1 * ovl(chip, Wpsi0) + vform(op_W_bra(chip), psi0, state)) / N0
    T4a = (vform(chip, chir, state) - E1 * ovl(chip, chir)) / N0
    hp_mean = ovl(hp0, psi0) / N0
    return dict(N0=N0, E1=E1, S0=S0, E40=E40, orth=(o1, o2), T3=T3, T4a=T4a, hp_mean=hp_mean,
                psi0=psi0, chip=chip, chir=chir, hp0=hp0)


def op_W_bra(F):
    """(E0 + 1/r1 + 1/r2) is multiplicative and real, so it can act on the bra."""
    return op_W(F)


def psi1_parts(state, cf, n_in, n_out, n_extra=0):
    sol = pf.solve_first_order(state, n_in, n_out, n_extra)
    psi1 = psi1_dict(sol)
    N0 = cf["N0"]
    assert abs(mpq(sol["N0"]) - N0) < mp.mpf(10) ** -30
    T1 = ovl(op_hp(psi1, state), cf["chir"]) / N0
    T2 = ovl(cf["chip"], op_hR0(psi1, state)) / N0
    T4b = -cf["hp_mean"] * ovl(psi1, cf["chir"]) / N0
    T4c = -ovl(cf["chip"], psi1) / N0 * cf["E40"]
    return dict(T1=T1, T2=T2, T4b=T4b, T4c=T4c, size=sol["size"])


def selftest():
    """Log-free two-electron integrals against pair_function.K (exact rationals)."""
    worst = 0
    for (a, b, m1, m2, k) in [(2, 2, 2, 1, 0), (3, 2, 2, 2, 0), (4, 3, 3, 1, 1), (2, 5, 1, 1, 1), (6, 2, 4, 3, 0)]:
        ex = mpq(pf.K(a, b, m1, m2, k))
        got = J(a, 0, Fraction(m1, 2), b, 0, Fraction(m2, 2), k)
        worst = max(worst, abs(got - ex) / abs(ex))
    # a log case against direct quadrature
    f = lambda x, y: x**2 * mp.log(x) * mp.exp(-x) * y**3 * mp.log(y) ** 2 * mp.exp(-y / 2) / max(x, y)
    q = mp.quad(lambda x: mp.quad(lambda y: f(x, y), [0, x]) + mp.quad(lambda y: f(x, y), [x, mp.inf]), [0, mp.inf])
    got = J(2, 1, Fraction(1), 3, 2, Fraction(1, 2), 0)
    return worst, abs(got - q)


BASES = {"3S": [(8, 8), (12, 12), (16, 16), (20, 20), (20, 20, 10)],
         "3P": [(8, 8, 4), (12, 12, 6), (16, 16, 8), (20, 20, 10)]}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--state", default="both")
    args = ap.parse_args()
    print("H2 run 4: S_HR,1 with closed-form Dalgarno-Lewis functions and psi1 from pair_function. Exploratory (D-003).")
    mp.mp.dps = 30
    w, wl = selftest()
    print(f"self-test: log-free 2D integrals vs exact rationals, worst rel. diff {mp.nstr(w, 3)};"
          f" a log case vs quadrature, diff {mp.nstr(wl, 3)}")
    mp.mp.dps = 40
    states = ("3S", "3P") if args.state == "both" else (args.state,)
    for state in states:
        t0 = time.time()
        cf = closed_form_parts(state)
        print(f"== {state} ==  [closed-form parts {time.time() - t0:.0f} s]")
        print(f"  N0 = {mp.nstr(cf['N0'], 12)}, E1 = {mp.nstr(cf['E1'], 15)}, <h_R>_0 = {mp.nstr(cf['E40'], 15)},"
              f" <h'>_0 = {mp.nstr(cf['hp_mean'], 15)}")
        print(f"  <psi0|chi'>, <psi0|chi_R> = {mp.nstr(cf['orth'][0], 3)}, {mp.nstr(cf['orth'][1], 3)} (must be 0)")
        print(f"  S0 = {mp.nstr(cf['S0'], 20)} (exact value from s_hr_dl.py)")
        print(f"  T3 = {mp.nstr(cf['T3'], 15)}" + ("" if state == "3S" else "  (orbit-orbit part NOT included)"))
        print(f"  T4a = {mp.nstr(cf['T4a'], 15)}")
        bases = BASES[state][:2] if args.quick else BASES[state]
        rows = []
        for b in bases:
            t0 = time.time()
            p = psi1_parts(state, cf, *b)
            S1 = p["T1"] + p["T2"] + cf["T3"] + cf["T4a"] + p["T4b"] + p["T4c"]
            rows.append((b, p, S1))
            print(f"    basis {b}: {p['size']} functions: T1 = {mp.nstr(p['T1'], 12)}, T2 = {mp.nstr(p['T2'], 12)},"
                  f" T4b = {mp.nstr(p['T4b'], 12)}, T4c = {mp.nstr(p['T4c'], 12)}; S1 = {mp.nstr(S1, 12)}"
                  f"  [{time.time() - t0:.0f} s]")
            sys.stdout.flush()
        if len(rows) >= 3:
            last = rows[-1][2]
            u = max(abs(last - rows[-2][2]), abs(last - rows[-3][2]))
            tag = "S_HR_1" if state == "3S" else "S_HR_1 without the orbit-orbit part of T3"
            print(f"  {tag} = {mp.nstr(last, 10)} (u = {mp.nstr(u, 2)}; ESTIMATE: u = largest difference between the"
                  f" largest basis and the two next-largest, a judgment)")
            print(f"  RESULT {state} S_HR_1 {mp.nstr(last, 12)} {mp.nstr(u, 3)}"
                  + ("" if state == "3S" else " INCOMPLETE (orbit-orbit part of T3 missing)"))


if __name__ == "__main__":
    main()
