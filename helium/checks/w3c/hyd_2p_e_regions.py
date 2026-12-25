"""W3c (blind checker), run 67: the k^(-3/2) coefficient E of the one-electron 2p tail of P_L3, by the method of regions
in momentum space (NOTES.md section 80). One electron only: no helium state, no value of E_L3, no QED number.

Why: run 66 (section 79 items 2 and 6) observed on exact rows that the 2p part of k R/10 has, after A3 and D3/k, a term
E k^(-3/2) with E = -(5 sqrt2/3) Z^2 <p.4pi delta(r) p> (to 6e-7 on 2p, 2e-5 on 3p), and asked (Next 3) for a
derivation. This script derives it.

Set-up (as hyd_2p_tail.py; phi^m = x^m f(r), V = -Z/r, G = (E - H - k)^-1, X = x_j d_i phi^m made symmetric and
traceless in ij, Y = 2 r^2 d_j phi^m - x_j (x.grad) phi^m, v = d_j phi^m, N = sum_m <phi^m|phi^m>):
    k R/10 = (k/10N) [3 sum <a_X|G|a_X> - 2 sum <a_Y|G|a_v>],   a_Q = (E - H) Q,
and <a_A|G|a_B> = <A|E - H - k|B> + 2k <A|B> + k^2 <A|G|B>, so the non-analytic part of k R/10 is
(k^3/10N) [3 sum <X|G|X> - 2 sum <Y|G|v>]_na. With K = k - E and G = -(K + p^2/2 + V)^-1,
    <A|G|B> = -<A|G0|B> + <A|G0 V G0|B> - <A|G0 V G0 V G0|B> + ...,   G0 = (K + p^2/2)^-1 (diagonal in p).
Fourier convention f~(p) = Int e^(-i p.r) f d^3r, <f|g> = Int d^3p/(2pi)^3 f~* g~, V~(q) = -4 pi Z/q^2.

Regions. Each momentum between the sources is soft (p ~ Z) or hard (p ~ sqrt K). Half-integer powers of K come only
from regions with a hard momentum, and there the sources enter through their local form at r = 0:
  - hard: the tail of a source's Fourier transform, from its non-analytic local terms. For phi = x^m f, f = f0 + f1 r +
    ..., the leading one is f1 x^m r (f1 = -Z f0/2 for an l = 1 Coulomb state, the cusp), FT[x^m r] = 32 pi i p^m/p^6;
  - soft: moments Int d^3p/(2pi)^3 A~*(p) p^alpha = i^|alpha| d^alpha A*(0) of the analytic leading part of a source
    (for 2p: X0 = f0 symtl(x_j d_im), Y0 = f0 (2 r^2 d_jm - x_j x_m), v0 = f0 d_jm).
Counting powers of Z and K (each V brings Z, each tail f1 ~ Z f0, the soft data f0) leaves at order Z^2 f0^2 K^(-9/2):
  T0  free, both legs hard (tail x tail);
  T1  one V, one leg soft and the other hard (both assignments);
  T2  two V's, both legs soft, the middle momentum hard.
(Two hard legs with a V, or a soft leg in the middle, give Z^3 or scaleless integrals.) Each hard integral is a radial
Mellin integral Int_0^inf q^(s-1)/(K + q^2/2) dq = (pi/2) 2^(s/2) K^(s/2-1)/sin(pi s/2), continued in s; its value at
odd s is the coefficient of the half-integer power (the overlap with the soft region gives integer powers only). The
angular integrals are of monomials on the unit sphere, in closed form.

Check of the method: for 1s (phi = f, f1 = -Z f0) the sources have no analytic part at order Z^0, so only T0 enters
B3 (K^(-7/2)); it must give hyd_pl3's exact B3 = 8 sqrt2 Z^5, that is 2 sqrt2 Z^2 <4 pi delta>.

Run:  python helium/checks/w3c/hyd_2p_e_regions.py        (output hyd_2p_e_regions_output.txt; under a minute)
      python helium/checks/w3c/hyd_2p_e_regions.py trial  (output hyd_2p_e_regions_trial_output.txt; E(rho) by regions
      against EGHI fits of hyd_2p_tail.py's exact rows on x^m e^(-beta r) with beta = Z/4 and Z; about a minute)
"""
import functools
import time

import sympy as sp

P = sp.symbols("p_x p_y p_z", real=True)
Q = sp.symbols("q_x q_y q_z", real=True)
XS = sp.symbols("x_1 x_2 x_3", real=True)
K = sp.symbols("K", positive=True)
T = sp.symbols("t", positive=True)       # t = 1/K, so that powers of K stay in numerators
Z, f0, N = sp.symbols("Z f0 N", positive=True)
LAM = sp.symbols("lambda")
R3 = range(3)


def d(a, b):
    return 1 if a == b else 0


def sq(v):
    return v[0] ** 2 + v[1] ** 2 + v[2] ** 2


# --- angular integrals and the radial Mellin integral ------------------------------------------------------------------

@functools.lru_cache(maxsize=None)
def sphere_monomial(a, b, c):
    """Int n_x^a n_y^b n_z^c dOmega over the unit sphere."""
    if a % 2 or b % 2 or c % 2:
        return sp.Integer(0)
    h = sp.Rational
    return 2 * sp.gamma(h(a + 1, 2)) * sp.gamma(h(b + 1, 2)) * sp.gamma(h(c + 1, 2)) / sp.gamma(h(a + b + c + 3, 2))


def homogeneous_parts(expr, v):
    """Split expr (rational in v, denominators powers of |v|^2 only) into {degree: numerator polynomial / |v|^(2n)}
    and return {degree: Int over the unit sphere}."""
    expr = sp.expand(expr)
    out = {}
    for term in sp.Add.make_args(expr):
        num, den = sp.fraction(sp.together(term))
        den = sp.factor(den)
        # den = const * (v.v)^n
        n_pow = sp.Poly(den, *v).total_degree()
        assert n_pow % 2 == 0
        c_den = sp.simplify(den / sq(v) ** (n_pow // 2))
        assert not c_den.has(*v), den
        poly = sp.Poly(sp.expand(num), *v)
        for mon, coef in poly.terms():
            deg = sum(mon) - n_pow
            out[deg] = out.get(deg, 0) + coef / c_den * sphere_monomial(*mon)
    return {k_: sp.simplify(val) for k_, val in out.items()}


def mellin(s):
    """Coefficient of K^(s/2 - 1) in Int_0^inf q^(s-1)/(K + q^2/2) dq, continued in s (s odd here)."""
    s = sp.Integer(s)
    assert s % 2 == 1, s
    return sp.pi / 2 * 2 ** (s / 2) / sp.sin(sp.pi * s / 2)


def hard_integral(expr, v, power):
    """Coefficient of K^power in Int d^3v/(2pi)^3 expr/(K + v^2/2), expr = sum_n t^n h_n(v) with t = 1/K and each h_n
    a sum of homogeneous parts. Only the parts that land on K^power are kept (each gives one power)."""
    expr = sp.expand(expr)
    total = sp.Integer(0)
    groups = {}
    for term in sp.Add.make_args(expr):
        c, dep = term.as_independent(T, as_Add=False)
        n = 0 if dep == 1 else int(sp.degree(dep, T))
        assert dep == T ** n, dep
        groups[n] = groups.get(n, 0) + c
    for n, coef in groups.items():
        kpow = -n
        for deg, ang in homogeneous_parts(coef, v).items():
            if ang == 0:
                continue
            s = 3 + deg                      # Int q^2 dq q^deg/(K + q^2/2): q^(s-1) with s = 3 + deg
            if s % 2 == 0:
                raise ValueError(f"even s = {s}: a logarithm, not a half-integer power")
            if sp.Rational(s, 2) - 1 + kpow == power:
                total += ang * mellin(s) / (2 * sp.pi) ** 3
    return sp.simplify(total)


# --- the states: tails (momentum space) and analytic leading parts (coordinate space) ----------------------------------

def tails(name, rho=1):
    """Hard tails of X, Y, v (dicts by component), from the leading non-analytic term of phi. rho = f1/f1_cusp: 1 for a
    Coulomb eigenstate (f1 = -Z f0/2 for 2p, -Z f0 for 1s); other values describe a trial function with the wrong cusp."""
    p = P
    D = lambda g, i: sp.diff(g, p[i])
    lap = lambda g: sum(D(D(g, i), i) for i in R3)
    if name == "2p":
        f1 = -Z * f0 / 2 * rho
        phi = {m: f1 * 32 * sp.pi * sp.I * p[m] / sq(p) ** 3 for m in R3}
        ms = list(R3)
    elif name == "1s":
        f1 = -Z * f0 * rho
        phi = {None: f1 * (-8 * sp.pi) / sq(p) ** 2}
        ms = [None]
    else:
        raise ValueError(name)
    X, Y, v = {}, {}, {}
    for m in ms:
        raw = {(i, j): -D(p[i] * phi[m], j) for i in R3 for j in R3}
        tr = sum(raw[(k_, k_)] for k_ in R3)
        for i in R3:
            for j in R3:
                X[(i, j, m)] = (raw[(i, j)] + raw[(j, i)]) / 2 - d(i, j) * tr / 3
        for j in R3:
            Y[(j, m)] = -2 * sp.I * lap(p[j] * phi[m]) + sp.I * sum(D(D(p[i] * phi[m], i), j) for i in R3)
            v[(j, m)] = sp.I * p[j] * phi[m]
    return {"X": X, "Y": Y, "v": v}


def analytic(name):
    """Analytic leading parts (order Z^0) of X, Y, v in coordinate space; 1s has none."""
    x = XS
    if name == "1s":
        return None
    X, Y, v = {}, {}, {}
    for m in R3:
        raw = {(i, j): f0 * x[j] * d(i, m) for i in R3 for j in R3}
        tr = sum(raw[(k_, k_)] for k_ in R3)
        for i in R3:
            for j in R3:
                X[(i, j, m)] = (raw[(i, j)] + raw[(j, i)]) / 2 - d(i, j) * tr / 3
        for j in R3:
            Y[(j, m)] = f0 * (2 * sq(x) * d(j, m) - x[j] * x[m])
            v[(j, m)] = f0 * d(j, m)
    return {"X": X, "Y": Y, "v": v}


# --- the soft contraction ----------------------------------------------------------------------------------------------

def soft(F, var, A, side):
    """Int d^3p/(2pi)^3 A~*(p) F(p) (side 'bra') or Int F(p) A~(p) (side 'ket'), A a homogeneous polynomial in XS of
    degree a: only F's degree-a Taylor part in var contributes, contracted as i^a sum c_alpha conj(a_alpha) alpha!
    (bra) or (-i)^a sum c_alpha a_alpha alpha! (ket)."""
    A = sp.expand(A)
    if A == 0:
        return sp.Integer(0)
    pa = sp.Poly(A, *XS)
    degs = {sum(mn) for mn, _ in pa.terms()}
    assert len(degs) == 1, A
    a = degs.pop()
    Fa = sp.expand(sp.series(F.subs({var[i]: LAM * var[i] for i in R3}), LAM, 0, a + 1).removeO().coeff(LAM, a))
    pf = sp.Poly(Fa, *var)
    coeffs_a = dict(pa.terms())
    total = sp.Integer(0)
    for mon, c in pf.terms():
        if mon in coeffs_a:
            fact = sp.factorial(mon[0]) * sp.factorial(mon[1]) * sp.factorial(mon[2])
            aa = coeffs_a[mon]
            total += c * (sp.conjugate(aa) if side == "bra" else aa) * fact
    phase = sp.I ** a if side == "bra" else (-sp.I) ** a
    return sp.expand(phase * total)


def Vt(u):
    return -4 * sp.pi * Z / sq(u)


def G0(u):
    """(K + u^2/2)^-1 written with t = 1/K."""
    return T / (1 + T * sq(u) / 2)


def pair_terms(name, A_key, B_key, power, rho=1):
    """Coefficient of K^power in sum over components of <A|G|B> = -T0 + T1 - T2 (regions above)."""
    tl = tails(name, rho)
    an = analytic(name)
    keys = list(tl[A_key].keys())
    assert keys == list(tl[B_key].keys())
    T0 = T1 = T2 = sp.Integer(0)
    # T0: both legs hard (G0 kept whole, inside hard_integral)
    expr = sum(sp.conjugate(tl[A_key][c]).subs({P[i]: Q[i] for i in R3}) * tl[B_key][c].subs({P[i]: Q[i] for i in R3})
               for c in keys)
    T0 = hard_integral(expr, Q, power)
    if an is not None:
        for c in keys:
            A0, B0 = an[A_key][c], an[B_key][c]
            tA = sp.conjugate(tl[A_key][c]).subs({P[i]: Q[i] for i in R3})
            tB = tl[B_key][c].subs({P[i]: Q[i] for i in R3})
            # T1, bra soft (momentum P), ket hard (Q): Int A~*(p) G0(p) V(q - p) G0(q) B~(q)
            if sp.expand(A0) != 0:
                F = G0(P) * Vt([Q[i] - P[i] for i in R3])
                T1 += hard_integral(sp.expand(soft(F, P, A0, "bra") * tB), Q, power)
            # T1, bra hard (Q), ket soft (P): Int A~*(q) G0(q) V(q - p) G0(p) B~(p)
            if sp.expand(B0) != 0:
                F = Vt([Q[i] - P[i] for i in R3]) * G0(P)
                T1 += hard_integral(sp.expand(tA * soft(F, P, B0, "ket")), Q, power)
            # T2, both legs soft, middle hard: Int A~*(p) G0(p) V(p - q) G0(q) V(q - p') G0(p') B~(p')
            if sp.expand(A0) != 0 and sp.expand(B0) != 0:
                FL = G0(P) * Vt([Q[i] - P[i] for i in R3])
                FR = Vt([Q[i] - P[i] for i in R3]) * G0(P)
                T2 += hard_integral(sp.expand(soft(FL, P, A0, "bra") * soft(FR, P, B0, "ket")), Q, power)
    T1, T2 = sp.simplify(T1), sp.simplify(T2)
    return {"T0": -T0, "T1": T1, "T2": -T2, "total": sp.simplify(-T0 + T1 - T2)}


def root2(x):
    """x, a rational multiple of sqrt 2 (asserted), in that form."""
    c = sp.expand(sp.simplify(x / sp.sqrt(2)))
    if c.free_symbols:                       # a polynomial in rho (trial functions)
        assert all(t.is_Rational for t in sp.Poly(c, *c.free_symbols).coeffs()), x
    else:
        assert c.is_Rational, x
    return c * sp.sqrt(2)


def coefficient(name, rho=1):
    """E (2p, K^-9/2) or B3 (1s, K^-7/2) of k R/10 in units of Z^2 <p.4pi delta p> (or Z^2 <4pi delta>), by region and
    by pair, against the closed forms (which hold for rho = 1)."""
    power = sp.Rational(-9, 2) if name == "2p" else sp.Rational(-7, 2)
    XX = pair_terms(name, "X", "X", power, rho)
    Yv = pair_terms(name, "Y", "v", power, rho)
    if name == "2p":
        unit = Z ** 2 * 3 * 4 * sp.pi * f0 ** 2 / N          # Z^2 <p.4pi delta p>, m-averaged
        target = -5 * sp.sqrt(2) / 3
    else:
        unit = Z ** 2 * 4 * sp.pi * f0 ** 2 / N              # Z^2 <4 pi delta>
        target = 2 * sp.sqrt(2)
    out = {}
    for part in ("T0", "T1", "T2", "total"):
        val = (3 * XX[part] - 2 * Yv[part]) / (10 * N)
        out[part] = root2(val / unit)
        out["XX_" + part] = root2(3 * XX[part] / (10 * N) / unit)
        out["Yv_" + part] = root2(-2 * Yv[part] / (10 * N) / unit)
    out["target"] = target
    out["residual"] = sp.simplify(out["total"] - target)
    return out


def trial_state(Z, beta, E):
    """phi^m = x^m e^(-beta r) in hyd_2p_tail.state's form (named "2p" so that its exact A3 and D3 are formed). For
    beta != Z/2 it is no eigenstate: f1/f0 = -beta, rho = 2 beta/Z. E only sets a_Q = (E - H) Q and K = k - E."""
    import hyd_2p_tail as ht
    r = ht.r
    W = ht.weights()
    f = sp.exp(-beta * r)
    fp = sp.diff(f, r)
    N = sp.integrate(f ** 2 * r ** 4, (r, 0, sp.oo)) * W["V1"]
    parts = {"X": [(1, f / 2 + r * fp / 5, W["X1"]), (3, fp / r, W["X3"])],
             "Y": [(0, r ** 2 * (5 * f + r * fp) / 3, W["D0"]), (2, r * fp - f, W["H2"])],
             "v": [(0, f + r * fp / 3, W["D0"]), (2, fp / r, W["H2"])]}
    return {"name": "2p", "Z": sp.Integer(Z), "E": E, "N": N, "parts": parts, "beta": beta}


def trial_point(Z, rv, ladder="L120", lo=8, hi=20):
    """(E from an EGHI fit of hyd_2p_tail.py's exact rows of the trial function at k = 10^(lo/2) .. 10^(hi/2), E by
    regions), as mpmath numbers, for rho = rv (beta = rv Z/2). Sets mpmath's dps to 40, as trial() does."""
    import mpmath as mp
    import hyd_2p_tail as ht
    mp.mp.dps = 40                        # y = k^1.5 Rs at k = 1e10 needs the rows to about 30 digits
    beta = sp.Rational(rv) * Z / 2
    st = trial_state(Z, beta, -sp.Rational(Z ** 2, 8))
    c = {k_: mp.mpf(sp.N(v, 50)) for k_, v in ht.exact_constants(st).items()}
    pred = coefficient("2p", sp.Rational(rv))["total"] * Z ** 2 * ht.p_delta_p(st)
    sol, rms = ht.fit_high(ht.Rows(st, ht.LADDERS[ladder]), c, lo, hi)
    return sol[0], mp.mpf(sp.N(pred, 40))


def trial(Z=2, rhos=(sp.Rational(1, 2), 2)):
    """E(rho) by regions against EGHI fits of hyd_2p_tail.py's exact rows (unchanged code) on trial functions with the
    wrong cusp: T0, T1, T2 scale as rho^2, rho, 1, so two values of rho besides rho = 1 test each region."""
    import mpmath as mp
    import hyd_2p_tail as ht
    mp.mp.dps = 40
    t0 = time.time()
    rho = sp.symbols("rho", positive=True)
    parts = {}
    for part in ("T0", "T1", "T2"):
        parts[part] = coefficient("2p", rho)[part]
    poly = sp.expand(sum(parts.values()))
    print(f"E(rho)/(Z^2 <p.4pi delta p>) by regions = {poly}   (T0 {parts['T0']}, T1 {parts['T1']}, T2 {parts['T2']})")
    for rv in rhos:
        beta = sp.Rational(rv) * Z / 2
        st = trial_state(Z, beta, -sp.Rational(Z ** 2, 8))
        cx = ht.exact_constants(st)
        c = {k_: mp.mpf(sp.N(v, 50)) for k_, v in cx.items()}
        pdp = ht.p_delta_p(st)
        pred = sp.simplify(poly.subs(rho, rv) * Z ** 2 * pdp)
        predf = mp.mpf(sp.N(pred, 40))
        print(f"rho = {rv} (beta = {beta}, Z = {Z}, E = -Z^2/8): A3 {cx['A3']}, D3 {cx['D3']}, <p.4pi delta p> {pdp}; "
              f"regions: E = {pred} = {mp.nstr(predf, 12)}")
        R = {lad: ht.Rows(st, ht.LADDERS[lad]) for lad in ("L96", "L120")}
        for e in (4, 6, 8, 10):
            k = mp.mpf(10) ** e
            ys = [k ** mp.mpf("1.5") * ht.rs_of(ht.to_mp(R[lad].kr(10 ** e)), k, c) for lad in ("L96", "L120")]
            print(f"  k 1e{e}: y L96 {mp.nstr(ys[0], 10)}, L120 {mp.nstr(ys[1], 10)}")
        for lad, (lo, hi) in (("L120", (8, 20)), ("L120", (12, 20)), ("L96", (8, 18))):
            sol, rms = ht.fit_high(R[lad], c, lo, hi)
            print(f"  EGHI on {lad}, k = 10^{lo / 2:.0f} to 10^{hi / 2:.0f}: E {mp.nstr(sol[0], 10)} (E/regions - 1 = "
                  f"{mp.nstr(sol[0] / predf - 1, 2)}), G {mp.nstr(sol[1], 6)}, H {mp.nstr(sol[2], 6)}, rms {mp.nstr(rms, 2)}")
    print(f"done in {time.time() - t0:.0f} s")


def main():
    t0 = time.time()
    print(__doc__.split("\n")[0])
    for name in ("1s", "2p"):
        out = coefficient(name)
        what = "B3 / (Z^2 <4 pi delta>)" if name == "1s" else "E / (Z^2 <p.4pi delta p>)"
        print(f"\n{name}: {what}, by region (T0 free; T1 one V; T2 two V's), and by pair (3 XX, -2 Yv):")
        for part in ("T0", "T1", "T2", "total"):
            print(f"  {part:5s} = {out[part]}   (3XX: {out['XX_' + part]};  -2Yv: {out['Yv_' + part]})")
        ref = "hyd_pl3's exact B3 = 8 sqrt2 Z^5" if name == "1s" else "section 79's observed E"
        print(f"  closed form ({ref}): {out['target']};  total - closed form = {out['residual']}")
    print(f"\n({time.time() - t0:.1f} s)")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "trial":
        trial()
    else:
        main()
