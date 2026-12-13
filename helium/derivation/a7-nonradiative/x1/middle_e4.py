"""Task X1, step 3: three-body part of the single-seagull retardation E_4 (exploratory, D-001).

Derived here from the time-ordered diagrams; PYP20 (arXiv:2004.12728v2, heliuma7v13.tex) is used
only for comparison, never as input. Exact computer algebra (SymPy); no numerical uncertainty.

Diagram (PYP20 Table I, row E_4; our own derivation of its time orderings, NOTES.md section 5c):
the seagull (e^2/2m) A^2 on one electron and two vertices -(e/m) p.A on the other, joined by two
transverse photons k1, k2. With the photon field A = int d^dk/sqrt((2pi)^d 2k) eps (a e^{ikr} + h.c.)
the seagull gives (e^2/2m) * 2 (two ways to contract A^2), the two p.A vertices (e/m)^2, so the
prefactor is e^4/m^3 (m = 1), each photon line carries int d^dk/((2pi)^d 2k) and the polarization
sums give dperp^{ni}(k1) dperp^{im}(k2). Third-order perturbation theory has three time orderings:

  (b) p.A emits k2, seagull turns k2 into k1, p.A absorbs k1:  < a G(k1) S G(k2) b >
  (c) seagull emits k1 and k2, p.A absorbs k2, then k1:         < a G(k1) b G(k1+k2) S >
  (a) p.A emits k2, then k1, seagull absorbs both:              < S G(k1+k2) a G(k2) b >

with G(x) = 1/(E - H - x) and x a sum of photon energies (magnitudes). In this file the seagull
sits on electron 1 and the p.A vertices on electron 2 (the mirror of PYP20's display; its "+(1<->2)"),
so the nucleus that enters through H acts on electron 2, as in the structures b1, b2, b3 of
low_energy.py. After k -> -k (the integrand is even) electron 1 receives q = k1 + k2:

  a = (e1.p2) e^{-i k1.r2},  b = (e2.p2) e^{-i k2.r2},  S = e^{i q.r1},  k2 = q - k1.

Order alpha^7 m is the first order of G(x) = -1/x + (H - E)/x^2 - ...: six terms <X (H - E) Y>.
Each is evaluated as <X [H, Y]> ("right") and, as a check, as <[X, H] Y> ("left"); both are exact
for an eigenstate. Only words with one nuclear potential of electron 2 (VN2) are kept: S commutes
with V_N(r2) and with everything on electron 2, so these are all the three-body terms.

Then: two-photon polarization sum, terms linear in P dropped (real wave functions), k1.k1 = K1^2,
q.k1 = (q^2 + K1^2 - K2^2)/2, and d-dimensional tensor reduction of k1.s. The result is a scalar
integrand for each structure (s.s, (s.q)^2, s.q): a rational function of K1 = |k1|, K2 = |q - k1|.

Comparison: the same integrand built from PYP20's reduced E_4,3 (lines 954-961) and from PYP20's
intermediate form (E4) (lines 858-873); the change of variables k1 -> q - k1 (K1 <-> K2) leaves every
integral unchanged, so integrands are compared after symmetrizing in K1 <-> K2.

Run:  python3 middle_e4.py   (writes middle_e4_output.txt next to this file)
"""

import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kernels as kn  # noqa: E402
from kernels import comm, mul, op, vec  # noqa: E402

K1, K2 = sp.symbols("K1 K2", positive=True)
dd = kn.d  # number of space dimensions (symbol)

Q, s, k1, P2 = vec("Q"), vec("s"), vec("k1"), vec("P2")
k2 = Q - k1
e1, e2 = vec("e1"), vec("e2")

QQ, sQ, ss = kn.dot_symbol("Q", "Q"), kn.dot_symbol("s", "Q"), kn.dot_symbol("s", "s")
k1k1, Qk1, sk1 = kn.dot_symbol("k1", "k1"), kn.dot_symbol("Q", "k1"), kn.dot_symbol("s", "k1")

# operators (mirror configuration, see the module docstring)
A_OP = op((("P", 2, e1), ("X", 2, k1.scale(-1))))
B_OP = op((("P", 2, e2), ("X", 2, k2.scale(-1))))
S_OP = op((("X", 1, Q),))
H_OP = op((("T",),), (("VN2",),))   # the parts of H that can give a VN2 word (one H per term)

DELTA1 = Q          # momentum transferred to electron 1
DELTA2 = s - Q      # to electron 2 (nucleus s, photons -(k1 + k2))


def six_terms():
    """The first-order (H - E) terms of the three time orderings: (coefficient, X, Y) with the
    term equal to coefficient * <X (H - E) Y>. Denominators: G(x) -> (H - E)/x^2 at the expanded
    position, -1/x elsewhere."""
    a, b, S = A_OP, B_OP, S_OP
    return [
        ("(b)i: a(H-E)Sb", -1 / (K1**2 * K2), a, mul(S, b)),
        ("(b)ii: aS(H-E)b", -1 / (K1 * K2**2), mul(a, S), b),
        ("(c)i: a(H-E)bS", -1 / (K1**2 * (K1 + K2)), a, mul(b, S)),
        ("(c)ii: ab(H-E)S", -1 / (K1 * (K1 + K2)**2), mul(a, b), S),
        ("(a)i: S(H-E)ab", -1 / ((K1 + K2)**2 * K2), S, mul(a, b)),
        ("(a)ii: Sa(H-E)b", -1 / ((K1 + K2) * K2**2), mul(S, a), b),
    ]


def vn2_kernel(o):
    """Kernel of the VN2 words of operator o (V_N(s) factored out), polarization-summed,
    P-linear terms dropped, k1.k1 and q.k1 eliminated."""
    ker = kn.kernel(o, DELTA1, DELTA2, select=lambda w: kn.count(w, "VN2") == 1)
    ker = kn.polarization_sum_two(ker, k1, k2, K1, K2)
    ker = kn.drop_linear_P(ker)
    ker = sp.expand(ker.subs({k1k1: K1**2, Qk1: (QQ + K1**2 - K2**2) / 2}))
    return ker


def tensor_reduce(expr):
    """d-dimensional tensor reduction of k1.s (degree <= 2) under int d^dk1 at fixed q:
    k1^i -> (k1.q) q^i/q^2, k1^i k1^j -> [K1^2 - (k1.q)^2/q^2]/(d-1) delta^ij
                                        + [d (k1.q)^2/q^2 - K1^2]/((d-1) q^2) q^i q^j.
    Returns {structure: scalar integrand} for 's.s', '(s.q)^2', 's.q', '1'."""
    expr = sp.expand(expr)
    kq = (QQ + K1**2 - K2**2) / 2
    poly = sp.Poly(expr, sk1)
    assert poly.degree() <= 2, poly.degree()
    red = sp.Integer(0)
    for (deg,), c in poly.terms():
        if deg == 0:
            red += c
        elif deg == 1:
            red += c * kq * sQ / QQ
        else:
            red += c * ((K1**2 - kq**2 / QQ) / (dd - 1) * ss
                        + (dd * kq**2 / QQ - K1**2) / ((dd - 1) * QQ) * sQ**2)
    red = sp.expand(red)
    out = {}
    polys = sp.Poly(red, ss, sQ)
    for (pss, psq), c in polys.terms():
        key = {(1, 0): "s.s", (0, 2): "(s.q)^2", (0, 1): "s.q", (0, 0): "1"}.get((pss, psq))
        assert key is not None, (pss, psq)
        out[key] = sp.together(out.get(key, 0) + c)
    return out


def symmetrize(f):
    """(f(K1, K2) + f(K2, K1))/2: the change of variables k1 -> q - k1 swaps K1 and K2."""
    f = sp.sympify(f)
    sw = f.subs({K1: K2, K2: K1}, simultaneous=True)
    return sp.together((f + sw) / 2)


def derived_integrand(mode="right"):
    """Sum over the six terms of coefficient * <X (H-E) Y> (VN2 part), times the photon measure
    1/(2K1 2K2), as scalar integrands per structure (common factor e^4 V_N(s) left out)."""
    total = {}
    per_term = []
    for name, coeff, X, Y in six_terms():
        o = mul(X, comm(H_OP, Y)) if mode == "right" else mul(comm(X, H_OP), Y)
        red = tensor_reduce(vn2_kernel(o))
        per_term.append((name, red))
        for key, val in red.items():
            total[key] = sp.together(total.get(key, 0) + coeff * val / (4 * K1 * K2))
    return total, per_term


def pyp20_reduced_integrand():
    """PYP20's reduced E_4,3 (lines 954-961), mirror configuration:
    -(e^4/4) int int 1/(k1^3 k2) (1/k2 + 1/(k1+k2)) dperp^{in}(k1) dperp^{im}(k2)
        <[p2^m, [V, p2^n]] e^{i q.r}>,  [p2^m,[V,p2^n]] -> -s^m s^n V_N(s)."""
    ker = -kn.dot(e1, s) * kn.dot(e2, s)
    ker = kn.polarization_sum_two(ker, k1, k2, K1, K2)
    ker = sp.expand(ker.subs({k1k1: K1**2, Qk1: (QQ + K1**2 - K2**2) / 2}))
    red = tensor_reduce(ker)
    pref = -sp.Rational(1, 4) / (K1**3 * K2) * (1 / K2 + 1 / (K1 + K2))
    return {k: sp.together(pref * v) for k, v in red.items()}


def pyp20_e4_form_integrand():
    """PYP20's intermediate form (E4) (lines 858-873), three-body part only: the first term,
    -(e^4/2) int int 1/(2k1 2k2) C_s(k1,k2) dperp dperp <[[j^n(k1)e^{..}, H-E], j^m(k2)e^{..}] S>,
    C_s = 1/(k1^2 k2) + 1/(k1 k2^2) + 1/(k1^2 (k1+k2)) + 1/(k2^2 (k1+k2)); the second term
    ([H-E, S] = [T_1, S]) has no nuclear potential. Mirror configuration as above."""
    cs = 1 / (K1**2 * K2) + 1 / (K1 * K2**2) + 1 / (K1**2 * (K1 + K2)) + 1 / (K2**2 * (K1 + K2))
    o = mul(comm(comm(A_OP, H_OP), B_OP), S_OP)
    red = tensor_reduce(vn2_kernel(o))
    pref = -sp.Rational(1, 2) * cs / (4 * K1 * K2)
    return {k: sp.together(pref * v) for k, v in red.items()}


def compare(f, g):
    """Is sym(f) - sym(g) identically zero (as a rational function of K1, K2, d, q^2)?"""
    diff = sp.simplify(sp.together(symmetrize(f) - symmetrize(g)))
    return diff


def b3_integrand():
    """Scalar integrand of the s.q structure (|q| = 1), as derived."""
    tot, _ = derived_integrand("right")
    return sp.factor(tot["s.q"].subs(QQ, 1))


def b3_finiteness(F):
    """Leading powers of F at K1 -> 0, K2 -> 0 (any direction) and K1 -> oo (|q| = 1, d = 3).
    The d^3k1 integral converges if the K1 -> 0 and K2 -> 0 powers exceed -3 and the UV one
    exceeds 3 (F ~ K1^-p with p > 3)."""
    c, x = sp.symbols("c x", real=True)
    k2_of = sp.sqrt(1 + K1**2 - 2 * K1 * c)
    ir1 = sp.series(F.subs(K2, k2_of), K1, 0, 0).removeO()
    lead_ir1 = min(sp.Poly(sp.expand(ir1 * K1**10), K1).monoms())[0] - 10 if ir1 != 0 else None
    # K2 -> 0 is the mirror of K1 -> 0 because F is symmetric
    sym = sp.simplify(F - F.subs({K1: K2, K2: K1}, simultaneous=True)) == 0
    uv = sp.series(F.subs({K1: 1 / x, K2: k2_of.subs(K1, 1 / x)}), x, 0, 7).removeO()
    lead_uv = min(sp.Poly(sp.expand(uv * x**0), x).monoms())[0]
    return lead_ir1, sym, lead_uv


def b3_integral_exact(F):
    """int d^3k1/(2pi)^3 F(K1, K2), |q| = 1, exactly, in elliptic coordinates s = K1 + K2,
    t = K1 - K2 (d^3k1 = 2 pi K1 K2 dK1 dK2 / q, dK1 dK2 = ds dt / 2), as in seagull_integrals."""
    s_, t_ = sp.symbols("s t", real=True)
    k1e, k2e = (s_ + t_) / 2, (s_ - t_) / 2
    g = sp.factor(sp.together(F.subs({K1: k1e, K2: k2e}, simultaneous=True)
                              * 2 * sp.pi * k1e * k2e / 2 / (2 * sp.pi)**3))
    inner = sp.simplify(sp.integrate(sp.apart(g, t_), (t_, -1, 1)))
    return sp.simplify(sp.integrate(inner, (s_, 1, sp.oo))), g


def b3_integral_numeric(dps=15):
    """The same integral by mpmath quadrature in elliptic coordinates (factorized integrand)."""
    import mpmath as mp
    mp.mp.dps = dps

    def g(s_, t_):
        return ((s_ * s_ - 1) * (3 * s_ * s_ + t_ * t_) * (t_ * t_ - 1) * (s_ * s_ + t_ * t_ - 2)
                / (8 * mp.pi**2 * s_ * (s_ - t_)**4 * (s_ + t_)**4))
    return mp.quad(lambda s_: mp.quad(lambda t_: g(s_, t_), [-1, 0, 1]), [1, 1.5, 3, mp.inf])


# PYP20 (arXiv:2004.12728v2) H_4,3 three-body part, lines 966-970, for comparison only
PYP20_H43 = {"b3": sp.Integer(0)}


def main(path=None):
    path = path or (HERE / "middle_e4_output.txt")
    lines = []
    out = lines.append
    out("Task X1, step 3: three-body part of the single-seagull retardation E_4 (exploratory, D-001)")
    out("Derived from the three time-ordered diagrams (module docstring); PYP20 = arXiv:2004.12728v2,")
    out("used for comparison only. Structures b1, b2, b3 as in low_energy_output.txt; units alpha^3/m^3.")
    out("")
    out("1. The six first-order terms coefficient * <X (H-E) Y>, nuclear (VN2) part, after the")
    out("   polarization sum, dropping P-linear terms and tensor reduction (scalar integrands):")
    tot_r, per_r = derived_integrand("right")
    tot_l, per_l = derived_integrand("left")
    nonzero = [(n, r) for n, r in per_r if any(sp.simplify(v) != 0 for v in r.values())]
    ref = nonzero[0][1]
    for n, r in per_r:
        if all(sp.simplify(v) == 0 for v in r.values()):
            out(f"   {n}: zero")
        else:
            same = all(sp.simplify(r.get(k, 0) - ref.get(k, 0)) == 0 for k in set(r) | set(ref))
            out(f"   {n}: nonzero, {'equal to' if same else 'DIFFERENT from'} the common integrand I below")
    for k in ("s.s", "(s.q)^2", "s.q"):
        out(f"   I[{k}] = {sp.factor(ref.get(k, 0))}")
    cs = 1 / (K1**2 * K2) + 1 / (K1 * K2**2) + 1 / (K1**2 * (K1 + K2)) + 1 / (K2**2 * (K1 + K2))
    chk = all(sp.simplify(tot_r.get(k, 0) + cs / (4 * K1 * K2) * ref.get(k, 0)) == 0
              for k in ("s.s", "(s.q)^2", "s.q", "1"))
    out(f"   sum of the six terms = -C_s/(4 K1 K2) * I with C_s = 1/(K1^2 K2) + 1/(K1 K2^2)")
    out(f"   + (1/K1^2 + 1/K2^2)/(K1+K2): {chk}")
    out("")
    out("2. Checks of the integrand (differences after symmetrizing in K1 <-> K2; 0 = identical):")
    pyp_red = pyp20_reduced_integrand()
    pyp_e4 = pyp20_e4_form_integrand()
    for k in ("s.s", "(s.q)^2", "s.q", "1"):
        d_rl = compare(tot_r.get(k, 0), tot_l.get(k, 0))
        d_e4 = compare(tot_r.get(k, 0), pyp_e4.get(k, 0))
        d_red = sp.factor(compare(tot_r.get(k, 0), pyp_red.get(k, 0)))
        out(f"   {k}: <X[H,Y]> vs <[X,H]Y>: {d_rl}; vs PYP20 form (E4), lines 858-873: {d_e4};")
        out(f"        vs PYP20 reduced E_4,3, lines 954-961: {d_red}")
    out("")
    out("3. b1, b2: the derived integrand is identical to PYP20's reduced E_4,3 integrand (section 2),")
    out("   so its integrals are those computed exactly in seagull_integrals.py:")
    import seagull_integrals as sgi
    res, _ = sgi.reduced_e43_coefficients()
    b1, b2 = res["delta"], res["qq"]
    out(f"   b1 = {b1}")
    out(f"        PYP20 H_4,3 (lines 966-970): {sgi.PYP20_H43['delta']}; difference {sp.simplify(b1 - sgi.PYP20_H43['delta'])}")
    out(f"   b2 = {b2}")
    out(f"        PYP20 H_4,3 (lines 966-970): {sgi.PYP20_H43['qq']}; difference {sp.simplify(b2 - sgi.PYP20_H43['qq'])}")
    contact = sp.expand(b1 + b2 / 3)
    eps = sgi.eps
    out(f"   contact combination b1 + b2/3 = {contact}")
    out(f"   its 1/eps pole: {contact.coeff(eps, -1)} (steps 1-2 require +8/9: "
        f"{contact.coeff(eps, -1) == sp.Rational(8, 9)})")
    out("")
    out("4. b3 (one derivative of V_N; not part of the target): the s.q integrand, |q| = 1:")
    F = b3_integrand()
    out(f"   F = {F}")
    lead_ir, sym, lead_uv = b3_finiteness(F)
    out(f"   leading power at K1 -> 0: K1^{lead_ir}; symmetric in K1 <-> K2 (so the same at K2 -> 0): {sym};")
    out(f"   at K1 -> oo: K1^-{lead_uv}. Finite in d = 3 (needs > -3 and > 3): {lead_ir > -3 and lead_uv > 3}")
    J, g = b3_integral_exact(F)
    c3 = sp.simplify(sp.expand_log(16 * sp.pi**2 * J, force=True))
    out(f"   int d^3k1/(2pi)^3 F = {J} = {sp.N(J, 20)}")
    out(f"   quadrature (mpmath, elliptic coordinates, 15 digits): {b3_integral_numeric()}")
    out(f"   b3 = 16 pi^2 * that = {c3} = {sp.N(c3, 15)}   (no pole, no ln q)")
    out(f"   PYP20 H_4,3 (lines 966-970) shows no b3 term ({PYP20_H43['b3']}).")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    print(text, end="")
    return {"b1": b1, "b2": b2, "b3": c3, "contact": contact}


if __name__ == "__main__":
    main()
