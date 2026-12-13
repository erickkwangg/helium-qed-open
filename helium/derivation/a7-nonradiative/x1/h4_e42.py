"""Task H4, item (iii): the two-body (kinetic) part of the single-seagull retardation E_4, in X1's
representation, to test whether the b3 term of claim P-012 is compensated (exploratory, D-003).

Derived from the same six time-ordered terms as middle_e4.py (X1 step 3); PYP20 (arXiv:2004.12728v2,
heliuma7v13.tex) is used only for comparison, never as input. Exact computer algebra (SymPy); the
one integral is done exactly (elliptic coordinates) and checked by mpmath quadrature.

Why E_4,2 matters for the question. PYP20 does not keep the two-photon structure [(P1 - P2).q]^2/q^2
in its final operator: the Schroedinger-equation rewrite (lines 1701-1713) turns it into b3-type
(three-body) terms. X1 (NOTES.md section 5d) showed by arithmetic on the printed coefficients that
PYP20's b3 total (lines 1726-1729) equals b3(H_L) + b3(H_1) + 0 * b3(H_4) - X, where X is the total
coefficient of [(P1 - P2).q]^2/q^2 in H_L and H_M^2ph. H_4,2 (lines 940-949) feeds X through its
coefficient f2 = 17/15 - (8/5) ln 2 of [(P1.q)^2 + (P2.q)^2]/q^2. So the extra b3 term of P-012,
delta = -32/15 + (8/5) ln 2, could be compensated through H_4,2 only if the true f2 differed from the
printed one (by +delta with X1's sign of the rewrite, i.e. f2 = 17/15 - 32/15 = -1; the ln 2 terms
cancel). This script tests E_4,2 only; other contributions to X and the evaluation of H_4,3 are
outside it. PYP20's own scattering-amplitude cross-check cannot test [(P1 - P2).q]^2/q^2 terms
(lines 1675-1685), so f2 had no independent check before.

Method (same conventions as middle_e4.py: mirror configuration, seagull S = e^{iq.r1} on electron 1,
p.A vertices a = (e1.p2) e^{-ik1.r2}, b = (e2.p2) e^{-ik2.r2} on electron 2, k2 = q - k1):
  1. The six first-order terms coefficient * <X (H - E) Y>, evaluated as <X [T, Y]> and <[X, T] Y>
     with T = (p1^2 + p2^2)/2 (the kinetic part of H; the nuclear part was X1 step 3, the e-e part
     is E_4,3's two-body term, not done here). Two-photon polarization sum. Terms of odd degree in
     P1, P2 dropped (real wave functions, kernels.drop_linear_P's argument); degree 0 and 2 kept.
  2. Integrand comparison with PYP20's E_4,2 (lines 926-936, mirrored; its integrand is even in k)
     and with E_4,4 = 0 (lines 975-1002), after symmetrizing in K1 <-> K2 (k1 -> q - k1).
  3. Tensor reduction of k1 (rank <= 2) in d dimensions, giving scalar integrands for the structures
     P2^2, (P2.q)^2/q^2, q^2 (and any P1 terms).
  4. f2, the coefficient of (P2.q)^2/q^2: its d = 3 integrand is checked to be finite (no pole, no
     log), then integrated exactly in elliptic coordinates; quadrature check. Coefficient in units
     alpha^2/m^4: 16 pi^2 * int d^3k1/(2pi)^3 G (e^4 = 16 pi^2 alpha^2, as in middle_e4.py's b3).
     Normalization check: the same pipeline applied to PYP20's printed integrand.

Run:  python3 h4_e42.py   (writes h4_e42_output.txt next to this file)
"""

import importlib.util
import pathlib

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def _private_kernels():
    """A private instance of kernels.py. Its registry of scalar-product symbols is module state;
    this file creates P1.P1, P1.P2 and P2.P2, which X1's kernels.drop_linear_P does not expect
    (P1.P2 would appear twice in its generator list), so it must not share X1's instance."""
    spec = importlib.util.spec_from_file_location("kernels_h4_e42", HERE / "kernels.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


kn = _private_kernels()
comm, mul, op, vec = kn.comm, kn.mul, kn.op, kn.vec

K1, K2 = sp.symbols("K1 K2", positive=True)
dd = kn.d

Q, k1, P1, P2 = vec("Q"), vec("k1"), vec("P1"), vec("P2")
k2 = Q - k1
e1, e2 = vec("e1"), vec("e2")

QQ = kn.dot_symbol("Q", "Q")
k1k1, Qk1 = kn.dot_symbol("k1", "k1"), kn.dot_symbol("Q", "k1")

A_OP = op((("P", 2, e1), ("X", 2, k1.scale(-1))))
B_OP = op((("P", 2, e2), ("X", 2, k2.scale(-1))))
S_OP = op((("X", 1, Q),))
T_OP = op((("T",),))

DELTA1 = Q            # transferred to electron 1 (seagull)
DELTA2 = Q.scale(-1)  # to electron 2 (the two photons), no nucleus

LN2 = sp.log(2)
# PYP20 H_4,2 (lines 940-949), regrouped with (P1-P2)^2 + 2 P1.P2 = P1^2 + P2^2 and
# [(P1-P2).q]^2 + 2 (P1.q)(P2.q) = (P1.q)^2 + (P2.q)^2: coefficient of (P2.q)^2/q^2 (units alpha^2/m^4)
PYP20_F2 = sp.Rational(17, 15) - sp.Rational(8, 5) * LN2
DELTA_P012 = -sp.Rational(32, 15) + sp.Rational(8, 5) * LN2   # P-012's b3(H_4)
F2_IF_COMPENSATED = sp.simplify(PYP20_F2 + DELTA_P012)          # = -1


def six_terms():
    """As middle_e4.six_terms: (name, coefficient, X, Y), term = coefficient * <X (H - E) Y>."""
    a, b, S = A_OP, B_OP, S_OP
    return [
        ("(b)i: a(H-E)Sb", -1 / (K1**2 * K2), a, mul(S, b)),
        ("(b)ii: aS(H-E)b", -1 / (K1 * K2**2), mul(a, S), b),
        ("(c)i: a(H-E)bS", -1 / (K1**2 * (K1 + K2)), a, mul(b, S)),
        ("(c)ii: ab(H-E)S", -1 / (K1 * (K1 + K2)**2), mul(a, b), S),
        ("(a)i: S(H-E)ab", -1 / ((K1 + K2)**2 * K2), S, mul(a, b)),
        ("(a)ii: Sa(H-E)b", -1 / ((K1 + K2) * K2**2), mul(S, a), b),
    ]


def p_symbols():
    return kn.symbols_with("P1") + kn.symbols_with("P2")


def keep_even_P(expr):
    """Drop the terms of odd degree in P1, P2 (zero expectation value for a real wave function:
    with p_a = P_a - Delta_a/2, the substitution P -> -P at fixed transfers maps the expectation
    value onto itself, so a kernel odd in P averages to zero); keep degrees 0 and 2. Single terms
    <X [T, Y]> are one commutator, so degree 3 occurs there; degree 4 would signal an error."""
    expr = sp.expand(expr)
    ps = sorted(set(p_symbols()), key=str)
    if not ps:
        return expr
    # P-degree of each scalar-product symbol: P2.P2 and P1.P2 count 2, P2.Q counts 1
    weight = [sum(1 for v in str(s).split(".") if v in ("P1", "P2")) for s in ps]
    poly = sp.Poly(expr, *ps)
    out = sp.Integer(0)
    for monom, coeff in poly.terms():
        deg = sum(w * m for w, m in zip(weight, monom))
        assert deg <= 3, ("degree", deg)
        if deg % 2 == 0:
            out += coeff * sp.Mul(*[s**m for s, m in zip(ps, monom)])
    return sp.expand(out)


def finish(ker):
    ker = kn.polarization_sum_two(ker, k1, k2, K1, K2)
    ker = keep_even_P(ker)
    return sp.expand(ker.subs({k1k1: K1**2, Qk1: (QQ + K1**2 - K2**2) / 2}))


def kin_kernel(o):
    """Kernel of operator o (only kinetic words occur: H -> T), finished as above."""
    return finish(kn.kernel(o, DELTA1, DELTA2))


def derived_integrand(mode="right"):
    """Sum over the six terms of coefficient * <X [T, Y]> (or <[X, T] Y>) / (4 K1 K2)."""
    total = sp.Integer(0)
    per = []
    for name, coeff, X, Y in six_terms():
        o = mul(X, comm(T_OP, Y)) if mode == "right" else mul(comm(X, T_OP), Y)
        ker = kin_kernel(o)
        per.append((name, ker))
        total += coeff * ker / (4 * K1 * K2)
    return sp.expand(total), per


def pyp20_e42_integrand():
    """PYP20 E_4,2, second form (lines 926-936), mirrored (vertices on electron 2; the bracket is
    even in k, so k -> -k changes nothing):
      -(e^4/8) int int 1/(k1^3 k2) (1/k2 + 1/(k1+k2))
         < p2'^m [ -2 k1.k2 D^{nm} - (k1-k2)^n k2^k D^{km} + (k1-k2)^m k1^k D^{nk} ] p2^n >,
    D^{ab} = dperp^{ia}(k1) dperp^{ib}(k2), p2 = P2 - DELTA2/2 incoming, p2' = P2 + DELTA2/2.
    In the normalization of derived_integrand (16 pi^2 * int d^dk1/(2pi)^d), the prefactor is -1/8.
    e1 carries the index of dperp(k1), e2 that of dperp(k2)."""
    p_in = P2 - DELTA2.scale(sp.Rational(1, 2))
    p_out = P2 + DELTA2.scale(sp.Rational(1, 2))
    dot = kn.dot
    ker = (-2 * dot(k1, k2) * dot(e1, p_in) * dot(e2, p_out)
           - dot(k1 - k2, p_in) * dot(e1, k2) * dot(e2, p_out)
           + dot(k1 - k2, p_out) * dot(e1, p_in) * dot(e2, k1))
    ker = finish(ker)
    w = 1 / (K1**3 * K2) * (1 / K2 + 1 / (K1 + K2))
    return sp.expand(-sp.Rational(1, 8) * w * ker)


def symmetrize(f):
    f = sp.sympify(f)
    return sp.together((f + f.subs({K1: K2, K2: K1}, simultaneous=True)) / 2)


def structures(expr):
    """Tensor reduction of k1 in d dimensions at fixed q (rank <= 2 in k1 contracted with P1, P2),
    then the coefficients of the scalar structures. Returns {name: scalar integrand}."""
    expr = sp.expand(expr)
    kq = (QQ + K1**2 - K2**2) / 2
    P1k1, P2k1 = kn.dot_symbol("P1", "k1"), kn.dot_symbol("P2", "k1")
    P1Q, P2Q = kn.dot_symbol("P1", "Q"), kn.dot_symbol("P2", "Q")
    P1P1, P2P2, P1P2 = kn.dot_symbol("P1", "P1"), kn.dot_symbol("P2", "P2"), kn.dot_symbol("P1", "P2")
    A = (K1**2 - kq**2 / QQ) / (dd - 1)               # coefficient of delta^{ij}
    B = (dd * kq**2 / QQ - K1**2) / ((dd - 1) * QQ)   # coefficient of q^i q^j
    rule2 = {
        (2, 0): A * P1P1 + B * P1Q**2,
        (0, 2): A * P2P2 + B * P2Q**2,
        (1, 1): A * P1P2 + B * P1Q * P2Q,
    }
    poly = sp.Poly(expr, P1k1, P2k1)
    red = sp.Integer(0)
    for (a1, a2), c in poly.terms():
        if a1 + a2 == 0:
            red += c
        elif a1 + a2 == 1:
            red += c * kq / QQ * (P1Q if a1 else P2Q)
        else:
            red += c * rule2[(a1, a2)]
    red = sp.expand(red)
    names = {P2P2: "P2^2", P1P1: "P1^2", P1P2: "P1.P2"}
    out = {}
    poly = sp.Poly(red, P1P1, P2P2, P1P2, P1Q, P2Q)
    for monom, c in poly.terms():
        m = dict(zip(("P1P1", "P2P2", "P1P2", "P1Q", "P2Q"), monom))
        if m["P2P2"] == 1:
            key, c = "P2^2", c
        elif m["P1P1"] == 1:
            key = "P1^2"
        elif m["P1P2"] == 1:
            key = "P1.P2"
        elif m["P2Q"] == 2:
            key, c = "(P2.q)^2/q^2", c * QQ
        elif m["P1Q"] == 2:
            key, c = "(P1.q)^2/q^2", c * QQ
        elif m["P1Q"] == 1 and m["P2Q"] == 1:
            key, c = "(P1.q)(P2.q)/q^2", c * QQ
        elif sum(monom) == 0:
            key, c = "q^2", c / QQ
        else:
            raise AssertionError(monom)
        out[key] = sp.together(out.get(key, 0) + c)
    del names
    return out


def powers(F):
    """Leading powers of F(K1, K2) (|q| = 1, d = 3) at K1 -> 0 (any direction), K2 -> 0 (mirror)
    and K1 -> oo. The d^3k1 integral converges if the K -> 0 powers exceed -3 and the UV decay
    exceeds K1^-3."""
    c, x = sp.symbols("c x", real=True)
    k2_of = sp.sqrt(1 + K1**2 - 2 * K1 * c)

    def lead(expr, var, order=1):
        ser = sp.series(expr, var, 0, order).removeO()
        ser = sp.expand(sp.simplify(ser))
        if ser == 0:
            return None
        return min(sp.Poly(sp.expand(ser * var**12), var).monoms())[0] - 12

    ir1 = lead(F.subs(K2, k2_of), K1)
    Fs = F.subs({K1: K2, K2: K1}, simultaneous=True)
    ir2 = lead(Fs.subs(K2, k2_of), K1)
    uvp = lead(F.subs({K1: 1 / x, K2: k2_of.subs(K1, 1 / x)}), x, order=9)
    return ir1, ir2, (None if uvp is None else -uvp)


def integral_exact(F):
    """int d^3k1/(2pi)^3 F(K1, K2), |q| = 1, in elliptic coordinates s = K1 + K2 in [1, oo),
    t = K1 - K2 in [-1, 1]: d^3k1 = 2 pi K1 K2 dK1 dK2 and dK1 dK2 = ds dt / 2."""
    s_, t_ = sp.symbols("s t", real=True)
    k1e, k2e = (s_ + t_) / 2, (s_ - t_) / 2
    g = sp.factor(sp.together(F.subs({K1: k1e, K2: k2e}, simultaneous=True)
                              * 2 * sp.pi * k1e * k2e / 2 / (2 * sp.pi)**3))
    inner = sp.simplify(sp.integrate(sp.apart(g, t_), (t_, -1, 1)))
    return sp.simplify(sp.integrate(inner, (s_, 1, sp.oo))), g


def integral_numeric(F, dps=20):
    """The same integral by mpmath quadrature in spherical coordinates (k1, c = cos theta), the
    angular integral innermost: the UV tail g(c)/K1^3 has zero angular average, so the integral
    converges only angle first (as in the elliptic coordinates, t first)."""
    import mpmath as mp
    mp.mp.dps = dps
    f = sp.lambdify((K1, K2), F, "mpmath")

    def radial(k):
        # the closed form cancels at large k1 (terms ~k1^4 leave ~k1^2, and the angular average
        # of the k1^-3 tail is zero): raise the working precision by 4 log10(k1) digits
        extra = 10 + 4 * max(0, int(mp.log10(k)) + 1)
        with mp.workdps(dps + extra):
            kk = mp.mpf(k)

            def ang(c):
                kk2 = mp.sqrt(1 + kk * kk - 2 * kk * c)
                return f(kk, kk2)
            val = mp.quad(ang, [-1, 0, 1]) * 2 * mp.pi * kk * kk / (2 * mp.pi)**3
        return +val

    return mp.quad(radial, [0, 0.5, 1, 2, 8, mp.inf])


EPS = sp.Symbol("eps")


def angular_average_c(poly_c, c, dim):
    """Average over the direction of k1 in dim dimensions of a polynomial in c = cos(k1, q):
    <c^(2n)> = prod_{j<n} (2j+1)/(dim+2j); odd powers average to zero."""
    poly = sp.Poly(sp.expand(poly_c), c)
    out = sp.Integer(0)
    for (m,), coeff in poly.terms():
        if m % 2:
            continue
        avg = sp.Integer(1)
        for j in range(m // 2):
            avg *= sp.Integer(2 * j + 1) / (dim + 2 * j)
        out += coeff * avg
    return out


def uv_leading(F):
    """F(K1, K2) (|q| = 1, may depend on d) behaves as g(c)/K1^3 + O(K1^-4) at K1 -> oo with
    K2 = sqrt(1 + K1^2 - 2 K1 c); returns g(c) and asserts that no slower terms occur."""
    c, x = sp.symbols("c x", real=True)
    k2_of = sp.sqrt(1 + K1**2 - 2 * K1 * c)
    ser = sp.expand(sp.series(F.subs({K1: 1 / x, K2: k2_of.subs(K1, 1 / x)}), x, 0, 4).removeO())
    for j in range(-12, 3):
        assert sp.simplify(ser.coeff(x, j)) == 0, ("slower UV term", j)
    return sp.simplify(ser.coeff(x, 3)), c


def dimreg_correction(Fd):
    """For an integrand Fd(K1, K2, d) whose d^dk1 integral is IR finite near d = 3 and whose UV
    tail is g_d(c)/K1^3 with zero d = 3 angular average (so no pole): the dimensionally regularized
    integral minus the d = 3 integral done angle first (equivalently, in elliptic coordinates with
    t first) is lim_{eps->0} int d^dk1/(2pi)^d g_d(c)/(K1^2 + 1)^{3/2} = a1/(4 pi^2), where
    <g_d>_d = a1 eps + O(eps^2). (Subtract U = g_d(c)/(K1^2+1)^{3/2}: Fd - U is UV convergent, its
    eps -> 0 limit is the d = 3 integral, and U integrates to zero angle first in d = 3.)
    Returns (a1, correction, <g_3>_3)."""
    g, c = uv_leading(Fd)
    dim = 3 - 2 * EPS
    avg = sp.simplify(angular_average_c(g.subs(dd, dim), c, dim))
    avg0 = sp.simplify(avg.subs(EPS, 0))
    a1 = sp.simplify(sp.diff(avg, EPS).subs(EPS, 0))
    # the exact limit, as a check of a1/(4 pi^2)
    full = (2 * sp.pi**(dim / 2) / sp.gamma(dim / 2) / (2 * sp.pi)**dim * avg
            * sp.gamma(dim / 2) * sp.gamma(EPS) / (2 * sp.gamma(sp.Rational(3, 2))))
    lim = sp.simplify(sp.limit(full, EPS, 0)) if avg0 == 0 else sp.oo
    assert avg0 != 0 or sp.simplify(lim - a1 / (4 * sp.pi**2)) == 0
    return a1, lim, avg0


def toy_check():
    """Validation of dimreg_correction on T = int d^dk/(2pi)^d [(k.q)^2 - K1^2/3]/(K1^4 K2), |q| = 1,
    whose dimensionally regularized value is exact from the one-loop formula (middle_e1.f_d, after
    (k.q)^2 = ((K1^2 + 1 - K2^2)/2)^2): UV tail (c^2 - 1/3)/K1^3, IR finite."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("middle_e1", str(HERE / "middle_e1.py"))
    me = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(me)
    dim = 3 - 2 * EPS
    x1, x2 = sp.symbols("x1 x2", positive=True)  # K1^2, K2^2
    num = sp.expand(((x1 + 1 - x2) / 2)**2 - x1 / 3)
    exact = sp.Integer(0)
    for term in sp.Add.make_args(sp.expand(num / (x1**2 * sp.sqrt(x2)))):
        coeff, rest = term.as_independent(x1, x2)
        pw = rest.as_powers_dict()
        exact += coeff * me.f_d(-2 * pw.get(x1, 0), -2 * pw.get(x2, 0), dim)
    exact0 = sp.simplify(sp.series(exact, EPS, 0, 1).removeO())
    F = (((K1**2 + 1 - K2**2) / 2)**2 - K1**2 / 3) / (K1**4 * K2)
    J3, _ = integral_exact(F)
    a1, corr, avg0 = dimreg_correction(F)
    method = sp.simplify(J3 + corr)
    return {"exact_dimreg": exact0, "d3_elliptic": J3, "a1": a1, "correction": corr,
            "d3_plus_correction": method, "difference": sp.simplify(method - exact0)}


def main(path=None):
    path = path or (HERE / "h4_e42_output.txt")
    lines = []
    out = lines.append
    out("Task H4, item (iii): two-body (kinetic) part of the single-seagull retardation E_4, in X1's")
    out("representation (exploratory, D-003). PYP20 = arXiv:2004.12728v2, used for comparison only.")
    out("Mirror configuration as in middle_e4.py (seagull on electron 1, p.A vertices on electron 2).")
    out("Normalization: coefficient (units alpha^2/m^4) = 16 pi^2 int d^dk1/(2pi)^d (integrand).")
    out("")
    out("1. The six first-order terms, kinetic part (H -> T = (p1^2 + p2^2)/2), after the two-photon")
    out("   polarization sum, odd powers of P dropped:")
    tot_r, per_r = derived_integrand("right")
    tot_l, _ = derived_integrand("left")
    for n, kr in per_r:
        out(f"   {n}: {'zero' if kr == 0 else 'nonzero'}")
    out("")
    out("2. Integrand checks after the d-dimensional tensor reduction of k1 (differences after")
    out("   symmetrizing in K1 <-> K2, exact in d; 0 = identical):")
    pyp = pyp20_e42_integrand()
    s_r, s_l, s_p = structures(tot_r), structures(tot_l), structures(pyp)
    keys = sorted(set(s_r) | set(s_l) | set(s_p))
    out(f"   structures that occur: derived {sorted(s_r)}; PYP20 {sorted(s_p)}")
    ok = True
    for k in keys:
        d_rl = sp.simplify(symmetrize(s_r.get(k, 0) - s_l.get(k, 0)))
        d_rp = sp.simplify(symmetrize(s_r.get(k, 0) - s_p.get(k, 0)))
        ok = ok and d_rl == 0 and d_rp == 0
        out(f"   {k}: <X[T,Y]> vs <[X,T]Y>: {d_rl}; derived vs PYP20 E_4,2 (lines 926-936) + E_4,4 = 0: {d_rp}")
    out(f"   all identical: {ok}. (Before the reduction the kernels differ by terms whose k1 integral")
    out("   vanishes, e.g. P2.k1 - (k1.q)(P2.q)/q^2; no P1 structure survives, as E_4,4 = 0 requires.)")
    out("")
    out("3. f2, the coefficient of (P2.q)^2/q^2, i.e. of [(P1 - P2).q]^2/q^2 in PYP20's (1<->2)-symmetric")
    out("   basis (units alpha^2/m^4), |q| = 1:")
    Gd = sp.factor(symmetrize(s_r["(P2.q)^2/q^2"].subs({QQ: 1})))
    out(f"   integrand in d dimensions G_d = {Gd}")
    G = sp.factor(Gd.subs(dd, 3))
    ir1, ir2, uv = powers(G)
    out(f"   d = 3: leading powers K1 -> 0: K1^{ir1}; K2 -> 0: K2^{ir2}; K1 -> oo: K1^{uv}")
    g, c = uv_leading(Gd)
    avg_d = sp.simplify(angular_average_c(g, c, dd))
    out(f"   UV tail g_d(c)/K1^3 with g_d(c) = {sp.factor(g)}, g_3(c) = {sp.factor(g.subs(dd, 3))};")
    out(f"   its angular average in d dimensions is {avg_d} (identically in d): no pole and no ln q;")
    out("   the d = 3 integral converges angle first (IR powers > -3).")
    J, _ = integral_exact(G)
    num = integral_numeric(G)
    a1, corr, avg0 = dimreg_correction(Gd)
    out(f"   d = 3, elliptic coordinates (t first): int d^3k1/(2pi)^3 G = {J} = {sp.N(J, 20)}")
    out(f"   quadrature (mpmath, angle first, 20 digits): {num}")
    out(f"   dimensional-regularization correction: <g_d>_d = a1 eps + O(eps^2) with a1 = {a1}, so the")
    out(f"   correction a1/(4 pi^2) = {corr} (<g_3>_3 = {avg0})")
    f2 = sp.simplify(sp.expand_log(16 * sp.pi**2 * (J + corr), force=True))
    out(f"   f2 = 16 pi^2 (that + correction) = {f2} = {sp.N(f2, 15)}")
    out(f"   PYP20 H_4,2 (lines 940-949): {PYP20_F2}; difference {sp.simplify(f2 - PYP20_F2)}")
    out(f"   value that would compensate P-012's b3 term through the rewrite (lines 1701-1713):")
    out(f"   PYP20 + delta = {PYP20_F2} + ({DELTA_P012}) = {F2_IF_COMPENSATED}; derived - that = "
        f"{sp.simplify(f2 - F2_IF_COMPENSATED)} = {sp.N(f2 - F2_IF_COMPENSATED, 15)}")
    out("")
    out("4. Check of the correction method on T = int d^dk/(2pi)^d [(k.q)^2 - K1^2/3]/(K1^4 K2), |q| = 1")
    out("   (UV tail (c^2 - 1/3)/K1^3, exact value from the one-loop formula middle_e1.f_d):")
    tc = toy_check()
    out(f"   exact (dim. reg.): {tc['exact_dimreg']}; d = 3 elliptic: {tc['d3_elliptic']}; correction "
        f"{tc['correction']} (a1 = {tc['a1']}); sum - exact = {tc['difference']}")
    out("")
    out("5. Conclusion: the kinetic part of E_4 derived from the time-ordered diagrams equals PYP20's")
    out("   E_4,2 integrand (and E_4,4 = 0), and its [(P1 - P2).q]^2/q^2 coefficient is exactly PYP20's")
    out("   17/15 - (8/5) ln 2, not -1. So E_4,2 does not compensate the b3 term of P-012.")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    print(text, end="")
    return {"f2": f2, "ok": ok, "correction": corr, "toy": tc, "J": J, "num": num}


if __name__ == "__main__":
    main()
