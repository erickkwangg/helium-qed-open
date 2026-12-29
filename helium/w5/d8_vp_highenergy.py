"""W5 stage D8, part 2a: the high-energy electron-nucleus vacuum polarization at alpha^7 m, in d dimensions.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D8: "E_H1, E_H2 (formula a8)").
Derived here, in exact arithmetic, without using any printed helium coefficient:

  1. The amplitude. The high-energy part is phi^2(0) times the forward amplitude of a free electron at
     rest (m = 1, E = 1) scattered three times by the static Coulomb field of the nucleus, with one
     Uehling insertion on one of the three photons. Third order in the potential:
         u^dag V(-q2) G(q2) V(q2 - q1) G(q1) V(q1) u,   G(q) = (E - alpha.q - beta)^(-1) at E = 1,
     V(q) = -(4 pi Z alpha / q^2) [1 - omega(-q^2)] (static photon, q0 = 0), spin-averaged over the
     two rest spinors. The script builds G from explicit Dirac matrices (and checks that it inverts
     E - alpha.q - beta), averages over the rest spinors, and keeps the term linear in omega. It gives
         E_H = (4 pi Z alpha)^3 phi^2(0) int int  T(q1, q2) [omega(-q1^2) + omega(-q2^2) + omega(-q12^2)]
                                                     / (q1^4 q2^4 q12^2),
     q12 = q1 - q2, int = int d^d q / (2 pi)^d, with the spin-averaged numerator T found below.
     A second route for T: the Clifford trace rules, valid in any dimension (Tr 1 = 4).
  2. The Uehling function, spacelike: omega(-Q^2) = -(alpha/pi) int_4^oo dt (u(t)/t) Q^2/(t + Q^2), with
     the one-loop spectral function u(t) = (1/3) sqrt(1 - 4/t)(1 + 2/t) (as in stage D8 part 1).
     The t integrals are done in closed form: M(s) = int_4^oo dt u(t) t^s
         = (4^(1+s)/3) [B(-1-s, 3/2) + B(-s, 3/2)/2],
     checked against direct integration (the moments 1/15, 1/140, 1/945 of part 1).
  3. The two-loop integrals in d = 3 - 2 eps (dimensional regularization; scaleless integrals vanish).
     Partial fractions leave one massive line 1/(q_X^2 + t); each term is then the integral
         A(n1, n2, n3; m^2) = int int 1/[k^2]^n1 1/[(k - q)^2]^n2 1/[q^2 + m^2]^n3,
     which the script derives by a second route: the massless one-loop bubble inside the massive
     tadpole, both one-loop formulas checked numerically in d = 3. (This is the formula PYP21r calls
     a8; it is derived here, not read.)
  4. The Laurent expansion with the convention of PYP21r (and NOTES section 0): a factor
     (4 pi)^eps Gamma(1 + eps) per loop is pulled out; here there are two loops.

E_H1 is the part with the constant of T, E_H2 the part with q1.q2. Each is a coefficient times
alpha^4 <Z^3 delta^d(r_1) + Z^3 delta^d(r_2)> (phi^2(0) -> <delta^d(r_a)>, summed over the electrons),
in natural units (m = 1); in atomic units the same number multiplies alpha^7 m Z^3 <delta^3(r_a)>.

Output: helium/w5/d8_vp_highenergy_output.txt and d8_vp_highenergy.json (exact strings).
Run:  python helium/w5/d8_vp_highenergy.py   (under a minute)

This script compares nothing with a printed helium coefficient; compare_d8b.py does that, after this
output is pushed.
"""

import json
import sys
import time
from pathlib import Path

import mpmath as mp
import sympy as sp

HERE = Path(__file__).resolve().parent

EPS = sp.Symbol("epsilon")
D = 3 - 2 * EPS

# ------------------------------------------------------------------------------------------------
# 1. Dirac algebra (Dirac representation) and the forward amplitude

I2 = sp.eye(2)
Z2 = sp.zeros(2)
SIG = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.Matrix([[1, 0], [0, -1]])]


def block(a, b, c, d):
    return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))


GAMMA0 = block(I2, Z2, Z2, -I2)
GAMMA = [block(Z2, s, -s, Z2) for s in SIG]
ALPHA = [GAMMA0 * g for g in GAMMA]
BETA = GAMMA0
I4 = sp.eye(4)


def vec(name):
    return list(sp.symbols(f"{name}x {name}y {name}z", real=True))


def pslash(q, E=1):
    """gamma^0 E - gamma^i q^i (metric + - - -)."""
    return GAMMA0 * E - sum((GAMMA[i] * q[i] for i in range(3)), sp.zeros(4))


def green(q):
    """(E - alpha.q - beta)^(-1) at E = 1, written as (pslash + 1) gamma^0 / (p^2 - 1), p = (1, q)."""
    q2 = sum(c ** 2 for c in q)
    return (pslash(q) + I4) * GAMMA0 / (1 - q2 - 1)


def forward_numerator():
    """Spin-averaged u^dag G(q2) G(q1) u at rest, times (p1^2 - 1)(p2^2 - 1) = q1^2 q2^2.

    Returns (T, check) with T the spin-averaged numerator of u^dag (pslash2 + 1) gamma0 (pslash1 + 1) gamma0 u
    and check = True if G inverts E - alpha.q - beta.
    """
    q1, q2 = vec("q1"), vec("q2")
    # check of G
    ok = True
    for q in (q1, q2):
        H = I4 * 1 - sum((ALPHA[i] * q[i] for i in range(3)), sp.zeros(4)) - BETA
        prod = (H * green(q)).applyfunc(sp.simplify)
        ok = ok and prod == I4
    num = (pslash(q2) + I4) * GAMMA0 * (pslash(q1) + I4) * GAMMA0
    rest = [sp.Matrix([1, 0, 0, 0]), sp.Matrix([0, 1, 0, 0])]      # u^dag u = 1, at rest
    avg = sp.Rational(1, 2) * sum((u.H * num * u)[0, 0] for u in rest)
    trace_form = (num * (GAMMA0 + I4)).trace() / 4
    q1q2 = sum(q1[i] * q2[i] for i in range(3))
    return sp.expand(avg), sp.expand(trace_form), sp.expand(q1q2), ok


def clifford_trace_route():
    """T by the Clifford rules alone (any D, Tr 1 = 4): Tr[(pslash2 + 1) g0 (pslash1 + 1)(g0 + 1)]/4.

    Dot products of 4-vectors: n = (1, 0) (for gamma^0), p_i = (1, q_i); n.n = 1, n.p_i = 1,
    p1.p2 = 1 - q1.q2, with q1.q2 a symbol. Tr of an odd number of gammas is 0; Tr(a b) = 4 a.b;
    Tr(a b c d) = 4[(a.b)(c.d) - (a.c)(b.d) + (a.d)(b.c)].
    """
    w = sp.Symbol("q1q2")
    dot = {("n", "n"): 1, ("n", "p1"): 1, ("n", "p2"): 1, ("p1", "p1"): 0, ("p2", "p2"): 0, ("p1", "p2"): 1 - w}
    # p_i^2 = 1 - q_i^2 is not needed: p_i appears once in each term

    def d(a, b):
        return dot.get((a, b), dot.get((b, a)))

    def tr(seq):
        if len(seq) % 2:
            return 0
        if len(seq) == 0:
            return 4
        if len(seq) == 2:
            return 4 * d(*seq)
        if len(seq) == 4:
            a, b, c, e = seq
            return 4 * (d(a, b) * d(c, e) - d(a, c) * d(b, e) + d(a, e) * d(b, c))
        raise ValueError(seq)

    # (p2slash + 1) n (p1slash + 1)(n + 1): expand into words
    total = 0
    for x in (["p2"], []):
        for y in (["p1"], []):
            for z in (["n"], []):
                total += tr(x + ["n"] + y + z)
    return sp.expand(total / 4), w


# ------------------------------------------------------------------------------------------------
# 2. The spectral integrals


def M_closed(s):
    """int_4^oo dt u(t) t^s, u(t) = (1/3) sqrt(1 - 4/t)(1 + 2/t); by t = 4/x a sum of two Beta functions."""
    return 4 ** (1 + s) / 3 * (sp.beta(-1 - s, sp.Rational(3, 2)) + sp.beta(-s, sp.Rational(3, 2)) / 2)


def M_direct(s):
    t = sp.symbols("t", positive=True)
    u = sp.Rational(1, 3) * sp.sqrt(1 - 4 / t) * (1 + 2 / t)
    return sp.nsimplify(sp.simplify(sp.integrate(u * t ** s, (t, 4, sp.oo))))


# ------------------------------------------------------------------------------------------------
# 3. Two-loop integrals


def bubble(a, b, d):
    """int d^d k/(2pi)^d 1/([k^2]^a [(k-q)^2]^b) = (q^2)^(d/2-a-b) * bubble(a, b, d)."""
    return (sp.gamma(d / 2 - a) * sp.gamma(d / 2 - b) * sp.gamma(a + b - d / 2)
            / (sp.gamma(a) * sp.gamma(b) * sp.gamma(d - a - b)) / (4 * sp.pi) ** (d / 2))


def tadpole(s, c, d):
    """int d^d q/(2pi)^d (q^2)^(-s) / (q^2 + m^2)^c = (m^2)^(d/2-s-c) * tadpole(s, c, d)."""
    return sp.gamma(d / 2 - s) * sp.gamma(s + c - d / 2) / (sp.gamma(d / 2) * sp.gamma(c)) / (4 * sp.pi) ** (d / 2)


def a8_nested(n1, n2, n3, d):
    """A(n1, n2, n3; m^2 = 1) from the bubble inside the tadpole (s = n1 + n2 - d/2)."""
    return bubble(n1, n2, d) * tadpole(n1 + n2 - d / 2, n3, d)


def a8_closed(n1, n2, n3, d):
    """The closed form the nesting simplifies to; A(n1,n2,n3;m^2) = (m^2)^(d-n1-n2-n3) * a8_closed."""
    return (sp.gamma(d / 2 - n1) * sp.gamma(d / 2 - n2) * sp.gamma(n1 + n2 - d / 2) * sp.gamma(n1 + n2 + n3 - d)
            / (sp.gamma(n1) * sp.gamma(n2) * sp.gamma(n3) * sp.gamma(d / 2)) / (4 * sp.pi) ** d)


def numeric_one_loop_checks():
    """The two one-loop formulas against direct numerical integration in d = 3."""
    mp.mp.dps = 30
    out = []
    # bubble a = b = 1, d = 3, |q| = 1: (1/(2pi)^3) 2pi int_0^oo dk k^2 int_-1^1 dc 1/(k^2 (k^2 + 1 - 2kc))
    f = lambda k: (2 * mp.pi) * mp.log(((k + 1) / (k - 1)) ** 2) / (2 * k) if k != 1 else 0
    num = mp.quad(f, [0, 1, 2, mp.inf]) / (2 * mp.pi) ** 3
    form = sp.N(bubble(1, 1, sp.Integer(3)), 30)
    out.append(("bubble(1,1), d=3, q^2=1", num, form))
    # bubble a = 1, b = 3/4 (non-integer, d = 3): the angular integral in closed form,
    # int_-1^1 dc (k^2 + 1 - 2kc)^(-3/4) = (2/k) [(k+1)^(1/2) - |k-1|^(1/2)]
    h = lambda k: 2 * mp.pi * (2 / k) * (mp.sqrt(k + 1) - mp.sqrt(abs(k - 1)))
    num2 = mp.quad(h, [0, 1, mp.inf]) / (2 * mp.pi) ** 3
    form2 = sp.N(bubble(1, sp.Rational(3, 4), sp.Integer(3)), 30)
    out.append(("bubble(1,3/4), d=3, q^2=1", num2, form2))
    # tadpole s = 1/2, c = 2, d = 3, m = 1: (4 pi/(2pi)^3) int q^2 dq q^-1 /(q^2+1)^2
    num3 = 4 * mp.pi * mp.quad(lambda q: q ** 2 * q ** -1 / (q ** 2 + 1) ** 2, [0, mp.inf]) / (2 * mp.pi) ** 3
    form3 = sp.N(tadpole(sp.Rational(1, 2), 2, sp.Integer(3)), 30)
    out.append(("tadpole(1/2,2), d=3, m=1", num3, form3))
    # tadpole s = -1/4, c = 3, d = 3
    num4 = 4 * mp.pi * mp.quad(lambda q: q ** 2 * q ** mp.mpf(0.5) / (q ** 2 + 1) ** 3, [0, mp.inf]) / (2 * mp.pi) ** 3
    form4 = sp.N(tadpole(sp.Rational(-1, 4), 3, sp.Integer(3)), 30)
    out.append(("tadpole(-1/4,3), d=3, m=1", num4, form4))
    return [(name, float(abs(n - mp.mpf(str(f))) / abs(n))) for name, n, f in out]


LINES = ("1", "2", "12")


def reduce_term(coef, a, X):
    """Reduce coef * prod_L (q_L^2)^(-a_L) / (q_X^2 + t) to terms coef' * A(n1, n2, 1; t).

    coef may contain the symbol t. Returns a list of (coef', n1, n2), the exponents of the two
    massless lines. Massless two-loop integrals (scaleless) are dropped.
    """
    t = sp.Symbol("t", positive=True)
    a = dict(a)
    out = []
    while a[X] != 0:
        if a[X] > 0:          # 1/(q^2 (q^2 + t)) = (1/t)[1/q^2 - 1/(q^2 + t)]; the massless piece vanishes
            coef = -coef / t
            a[X] -= 1
        else:                 # q^2/(q^2 + t) = 1 - t/(q^2 + t); the massless piece vanishes
            coef = -coef * t
            a[X] += 1
    others = [L for L in LINES if L != X]
    n1, n2 = a[others[0]], a[others[1]]
    if n1 <= 0 or n2 <= 0:    # a massless one-loop factor with no scale: zero
        return []
    out.append((sp.simplify(coef), n1, n2))
    return out


def integrand_terms(T_terms):
    """T/(q1^4 q2^4 q12^2) * q_X^2/(q_X^2 + t) for X = 1, 2, 12, as (coef, exponents, X).

    T_terms: list of (coef, numerator exponents {line: power}) with q1.q2 = (q1^2 + q2^2 - q12^2)/2.
    """
    base = {"1": 2, "2": 2, "12": 1}
    terms = []
    for X in LINES:
        for c, num in T_terms:
            a = dict(base)
            for L, pw in num.items():
                a[L] -= pw
            a[X] -= 1                 # the q_X^2 of q_X^2/(q_X^2 + t)
            terms.append((c, a, X))
    return terms


def evaluate(T_terms, label, log):
    """(4 pi Z alpha)^3 phi^2(0) (-alpha/pi) int dt u/t sum_X int int ...; returns the Laurent series in eps
    of the coefficient of alpha^4 Z^3 phi^2(0), with [(4 pi)^eps Gamma(1 + eps)]^2 pulled out."""
    t = sp.Symbol("t", positive=True)
    total = 0
    log(f"  {label}:")
    for c, a, X in integrand_terms(T_terms):
        for coef, n1, n2 in reduce_term(sp.Integer(c) if isinstance(c, int) else c, a, X):
            # coef = c' * t^k
            k = sp.degree(sp.numer(sp.together(coef)), t) - sp.degree(sp.denom(sp.together(coef)), t)
            cprime = sp.simplify(coef / t ** k)
            s = k + D - n1 - n2 - 1 - 1          # u(t)/t * t^k * t^(d - n1 - n2 - 1)
            term = cprime * a8_closed(n1, n2, 1, D) * M_closed(s)
            log(f"    X = q{X}^2 massive, exponents {a}: {cprime} * t^{k} * A({n1},{n2},1; t)")
            total += term
    pref = (4 * sp.pi) ** 3 * (-1 / sp.pi)                     # (4 pi)^3 from (4 pi Z alpha)^3; -alpha/pi from omega
    loopfac = ((4 * sp.pi) ** EPS * sp.gamma(1 + EPS)) ** 2
    expr = pref * total / loopfac
    ser = sp.series(expr, EPS, 0, 1).removeO()
    ser = sp.expand(sp.simplify(ser))
    def clean(x):
        return sp.nsimplify(sp.simplify(sp.gammasimp(sp.expand_func(sp.sympify(x).rewrite(sp.gamma)))))
    return clean(ser.coeff(EPS, -1)), clean(ser.coeff(EPS, 0))


def main():
    t0 = time.time()
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    log("W5 stage D8 part 2a: the high-energy electron-nucleus vacuum polarization (E_H1, E_H2) in d = 3 - 2 eps")
    log("Exact (SymPy); no printed helium coefficient is used. Units m = 1; coefficients of alpha^4 Z^3 phi^2(0).")
    log("")

    # 1. the numerator
    T_avg, T_trace, q1q2, ok_green = forward_numerator()
    T_minus = sp.expand(T_avg - 4 - q1q2)
    log("1. The forward amplitude (explicit Dirac matrices, d = 3 components):")
    log(f"   G(q) = (pslash + 1) gamma0/(p^2 - 1) inverts E - alpha.q - beta at E = 1: {ok_green}")
    log(f"   spin-averaged u^dag (pslash2 + 1) g0 (pslash1 + 1) g0 u = {T_avg}")
    log(f"   the same as Tr[(pslash2 + 1) g0 (pslash1 + 1)(g0 + 1)]/4: {sp.expand(T_avg - T_trace) == 0}")
    log(f"   T - (4 + q1.q2) = {T_minus}")
    T_cl, w = clifford_trace_route()
    log(f"   Clifford rules (any D, Tr 1 = 4): T = {T_cl}  (q1q2 = q1.q2)")
    log("   Sign: (-4 pi Z alpha)^3 from the three potentials, (-q1^2)(-q2^2) from p_i^2 - 1, and -omega from")
    log("   [1 - omega]: E_H = +(4 pi Z alpha)^3 phi^2(0) int int T [omega_1 + omega_2 + omega_12]/(q1^4 q2^4 q12^2).")
    assert ok_green and T_minus == 0 and sp.expand(T_cl - 4 - w) == 0
    log("")

    # 2. spectral integrals
    log("2. M(s) = int_4^oo dt u(t) t^s, closed form against direct integration:")
    mom = {}
    for s in (-2, -3, -4):
        cf = sp.nsimplify(sp.simplify(M_closed(sp.Integer(s))))
        di = M_direct(s)
        mom[s] = cf
        log(f"   s = {s}: closed {cf}, direct {di}, equal: {sp.simplify(cf - di) == 0}")
        assert sp.simplify(cf - di) == 0
    log("")

    # 3. a8 by nesting
    n1s, n2s, n3s = sp.symbols("n1 n2 n3", positive=True)
    dd = sp.Symbol("d", positive=True)
    ratio = sp.gammasimp(a8_nested(n1s, n2s, n3s, dd) / a8_closed(n1s, n2s, n3s, dd))
    log("3. The two-loop formula A(n1, n2, n3) from the bubble inside the tadpole:")
    log(f"   nested / closed = {ratio}  (symbolic n1, n2, n3, d)")
    assert ratio == 1
    for name, rel in numeric_one_loop_checks():
        log(f"   one-loop formula vs numerical integral, {name}: relative difference {rel:.1e}")
        assert rel < 1e-12
    log("")

    # 4. reduction and evaluation
    # T = 4 + q1.q2, q1.q2 = (q1^2 + q2^2 - q12^2)/2
    T1 = [(4, {})]
    T2 = [(sp.Rational(1, 2), {"1": 1}), (sp.Rational(1, 2), {"2": 1}), (sp.Rational(-1, 2), {"12": 1})]
    log("4. Partial fractions to one massive line, then A(n1, n2, 1; t), then the t integral, then eps:")
    pole1, fin1 = evaluate(T1, "E_H1 (the 4 of T)", log)
    pole2, fin2 = evaluate(T2, "E_H2 (the q1.q2 of T)", log)
    log("")
    log("Results (coefficients of alpha^4 <Z^3 delta^d(r_1) + Z^3 delta^d(r_2)>, [(4 pi)^eps Gamma(1+eps)]^2 pulled out):")
    log(f"   E_H1 = {fin1}  + ({pole1})/eps")
    log(f"   E_H2 = {fin2}  + ({pole2})/eps")
    log(f"   pole of E_H2 / the leading Uehling moment m1 = {sp.simplify(pole2 / mom[-2])}  (m1 = {mom[-2]})")
    log(f"   E_H1 / the second moment m2 = {sp.simplify(fin1 / mom[-3])}  (m2 = {mom[-3]})")
    log("")
    log(f"runtime {time.time() - t0:.1f} s")

    res = {
        "T_numerator": "4 + q1.q2",
        "green_check": bool(ok_green),
        "a8_nested_equals_closed": True,
        "moments": {str(s): str(v) for s, v in mom.items()},
        "E_H1": {"finite": str(fin1), "pole": str(pole1)},
        "E_H2": {"finite": str(fin2), "pole": str(pole2)},
        "convention": "d = 3 - 2 eps; [(4 pi)^eps Gamma(1 + eps)] per loop pulled out (two loops); "
                      "coefficients of alpha^4 <Z^3 delta^d(r_1) + Z^3 delta^d(r_2)>, m = 1",
        "notes": "Exact. The high-energy (hard) region: three static Coulomb exchanges with one Uehling insertion, "
                 "free Dirac propagators, electron at rest; scaleless integrals set to zero.",
    }
    (HERE / "d8_vp_highenergy.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d8_vp_highenergy_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
