"""Task H4, item (iii), second part: the electron-electron (two-body) partner of P-012's term
(exploratory, D-003).

Derived from the same six time-ordered terms of the single seagull as middle_e4.py (X1 step 3);
PYP20 (arXiv:2004.12728v2, heliuma7v13.tex) is used for comparison only, never as input. Exact
computer algebra (SymPy) for every coefficient; the energy sizes at the end are estimates.

The question (NOTES.md section 5f, open point (a)). P-012: the derived H_4 contains the term
i k1^m d^n V e^{iq.r} (from the exact potential part [p^m, [V, p^n] e^{iq.r}]), which PYP20's E_4,3
(lines 954-961, [p^m, [V, p^n]] e^{iq.r}) does not show. With V = -Z/r1 - Z/r2 + 1/r, the same bracket
placement drops the term for both parts of V. Its nuclear part is P-012's b3 term (X1 step 3). This
script computes the e-e part, and checks the e-e piece PYP20 does keep.

Method.
  1. The six first-order terms (middle_e4.six_terms, same weights and mirror configuration: seagull
     S = e^{iq.r1} on electron 1, p.A vertices on electron 2). H contains T, the nuclear potential of
     electron 2 (VN2) and the e-e potential 1/r. The e-e potential is the word ("VeeNoFactor", -s):
     it shifts p2 by +s and p1 by -s, with kernel 4 pi alpha/s^2 left out, as VN2 shifts p2 by +s with
     V_N(s) = -4 pi Z alpha/s^2 left out. Words with one e-e potential are kept. Polarization sum,
     P-linear terms dropped, d-dimensional tensor reduction of k1.s at fixed photon-pair momentum q:
     scalar integrands for s.s, (s.q)^2 and s.q. Check: they equal the nuclear (VN2) integrands
     exactly, structure by structure. (S and 1/r commute, and p1 occurs in no vertex, so only p2 sees
     the potential; the code confirms it.) So the photon loop gives the same coefficients b1, b2, b3
     as X1 step 3, with V_N(s)/alpha -> 4 pi/s^2.
  2. The e-e potential's momentum s is then a second loop. The two-body transfer to electron 1 is
     Q = q - s (q from the seagull, -s from 1/r), so the operator is
        H_ee(Q) = 2 int d^ds/(2pi)^d (4 pi/s^2) [ -b1(q) s.s/q^2 - b2(q) (s.q)^2/q^4 + b3(q) s.q/q^2 ],
     q = Q + s, in units alpha^3/m^3; the factor 2 is the (1<->2) partner, which gives the same
     function of |Q|. In d dimensions b_j(q) = b_j(eps) q^(-2 eps) (one loop, exactly a power of q).
     With s.q = (q^2 + s^2 - Q^2)/2 each term is a massless one-loop integral (PYP20 Eq. C4,
     middle_e1.f_d), exact in d. The b1 term is scaleless (zero). The b2 term is the e-e part of
     PYP20's [p^m,[V,p^n]] (the "kept" piece): compare with H_4,3's
        pi (-8/15 - 2/(3 eps) - (4/15) ln 2 + (8/3) ln q) q  (line 972).
     The b3 term is the dropped piece. It needs b3 only at O(eps^0), because its s loop has no pole.
     (In d = 3 both s loops are linearly divergent, but the divergence does not depend on Q: it is a
     delta^3(r) term, scaleless in dimensional regularization and zero for triplet states, so the
     coefficient of pi |Q| is the same in any scheme. A cold review checked this with a cutoff.)
  3. Normalization. X1 divides every loop by (4 pi)^eps Gamma(1 + eps) (NOTES.md section 3). The
     kept piece is a pole times O(eps) terms, so its constant depends on how the s loop is
     normalized. Both readings are computed: (A) the s loop divided by the same factor, (B) not.
     The dropped piece is finite, so it does not depend on this.
  4. Coordinate-space check of the dropped piece (independent of the s loop, and the only test of
     the sign of s in q = Q + s for this odd structure, which the kept-piece match cannot test):
     FT[q^j/q^2] = -i d^j F with F = 1/(4 pi r) (PYP20 lines 1810-1811), so the b3 structure is
     b3 [p2^j, V] (-i d^j_r F) = b3 (d_r V).(d_r F) for V = V(r); with V = 1/r it is b3/(4 pi r^4)
     per configuration, b3/(2 pi r^4) in all, and (1/r^4)_eps <-> -pi^2 q (lines 1855-1870).
  5. Consistency of the map with PYP20 (not an independent computation of the dropped piece: it
     uses the same s-loop integral J3 and the same factor 2 * 4 pi). PYP20 rewrites the two-photon
     term <[(P1 - P2).q]^2 f(q)> as -<[V, p1][p1, f]> + (1<->2) (lines 1701-1713). The dropped term
     with the full V has this form (by hand: the two configurations give -b3 (grad2 V.grad1 F +
     grad1 V.grad2 F), i.e. Y = -b3), so its e-e part is the two-body image of that rewrite. The
     map is computed with the same s-loop integrals (f~(q) = c/q^2 and c ln q/q^2, d = 3). Check:
     PYP20's printed pi q total (lines 1725-1726) minus the pi q terms of H_L (line 446), H_1
     (line 673) and H_4,3 (line 972) must equal the image of X, the total [(P1 - P2).q]^2/q^2
     coefficient of H_L (line 443) and H_M^2ph (lines 1533-1545). E_H has no pi q term (lines
     1688-1696). This tests the map's normalization and its ln q formula against printed numbers.
  6. Coordinate space, with PYP20's Fourier transforms (lines 1855-1888), and the size of the dropped
     piece with PYP21's <1/r^4> = <Q10> (Table 4, transcription-checked, T-002). ESTIMATE.

Run:  python3 h4_ee.py   (writes h4_ee_output.txt next to this file; about 20 seconds)
"""

import importlib.util
import pathlib

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def _private_kernels():
    """A private instance of kernels.py (its scalar-product registry is module state; see the
    engine note in NOTES.md section 5f). This file creates only symbols X1 also creates."""
    spec = importlib.util.spec_from_file_location("kernels_h4_ee", HERE / "kernels.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


kn = _private_kernels()
comm, mul, op, vec = kn.comm, kn.mul, kn.op, kn.vec

K1, K2 = sp.symbols("K1 K2", positive=True)
dd = kn.d
EPS = sp.Symbol("eps")
LN2 = sp.log(2)

Q, s, k1 = vec("Q"), vec("s"), vec("k1")   # Q here is the photon pair's momentum q = k1 + k2
k2 = Q - k1
e1, e2 = vec("e1"), vec("e2")
QQ, sQ, ss = kn.dot_symbol("Q", "Q"), kn.dot_symbol("s", "Q"), kn.dot_symbol("s", "s")
k1k1, Qk1, sk1 = kn.dot_symbol("k1", "k1"), kn.dot_symbol("Q", "k1"), kn.dot_symbol("s", "k1")

A_OP = op((("P", 2, e1), ("X", 2, k1.scale(-1))))
B_OP = op((("P", 2, e2), ("X", 2, k2.scale(-1))))
S_OP = op((("X", 1, Q),))
# H: kinetic energy, nuclear potential of electron 2, e-e potential (shifts p2 by +s, p1 by -s)
H_OP = op((("T",),), (("VN2",),), (("VeeNoFactor", s.scale(-1)),))

KINDS = {
    # name: (word selector, transfer to electron 1, transfer to electron 2)
    "VN2": (lambda w: kn.count(w, "VN2") == 1, Q, s - Q),
    "Vee": (lambda w: kn.count(w, "VeeNoFactor") == 1, Q - s, s - Q),
}

# X1's results used here (units alpha^3/m^3), as committed in middle_e4_output.txt section 3-4:
# b2 = 8 lnq/3 - 12/5 + 32 log(2)/15 - 4/(3 eps), i.e. b2(eps) q^(-2 eps) with the coefficients below;
# b3 = -32/15 + (8/5) ln 2 (P-012). Their O(eps) terms are kept as symbols to show they drop out.
B1_EPS = sp.Symbol("b1_eps")            # b1(eps): multiplies a scaleless integral, never needed
B2_M1, B2_0, B2_1 = -sp.Rational(4, 3), -sp.Rational(12, 5) + sp.Rational(32, 15) * LN2, sp.Symbol("b2_1")
B3_0, B3_1 = -sp.Rational(32, 15) + sp.Rational(8, 5) * LN2, sp.Symbol("b3_1")
# middle_e4_output.txt section 4: the s.q integrand F at |q| = 1, d = 3 (here it is d-independent)
F_X1 = ((K1 - K2 - 1) * (K1 - K2 + 1) * (K1 + K2 - 1) * (K1 + K2 + 1) * (K1**2 + K2**2 - 1)
        * (K1**2 + K1 * K2 + K2**2) / (32 * K1**5 * K2**5 * (K1 + K2)))

# PYP20 (arXiv:2004.12728v2) printed pi q coefficients, units pi alpha^3/m^3 (comparison only).
lnA, ln2l, lnq = sp.symbols("lnA ln2lam lnq")   # ln[alpha^-2], ln(2 lambda), ln q
L_EPS = 1 / EPS + 2 * lnA - 2 * ln2l           # ln Lambda_eps (NOTES.md section 2)
PYP20_PIQ = {
    "H_L (line 446)": sp.Rational(43, 75) + sp.Rational(3, 5) * L_EPS + sp.Rational(6, 5) * LN2
    - sp.Rational(6, 5) * lnq,
    "H_1 (line 673)": -sp.Rational(2, 5) + 1 / (15 * EPS) - sp.Rational(4, 15) * lnq,
    "H_4,3 (line 972)": -sp.Rational(8, 15) - 2 / (3 * EPS) - sp.Rational(4, 15) * LN2
    + sp.Rational(8, 3) * lnq,
}
PYP20_PIQ_TOTAL = (-sp.Rational(161, 225) + sp.Rational(8, 15) * lnA - sp.Rational(8, 15) * ln2l
                   + sp.Rational(4, 5) * LN2 + sp.Rational(8, 15) * lnq)    # lines 1725-1726
# total [(P1 - P2).q]^2/q^2 coefficient X (units alpha^2/m^4): H_L line 443, H_M^2ph lines 1533-1545
PYP20_X_PARTS = {
    "H_L (line 443)": -sp.Rational(10, 9) - sp.Rational(2, 3) * L_EPS,
    "H_M^2ph (lines 1533-1545)": -sp.Rational(4, 15) + 2 / (3 * EPS) - sp.Rational(4, 3) * lnq
    - sp.Rational(4, 15) * LN2,
}
# eq:H7exch (lines 1924-1925): (8/(15 pi r^4)) (-19/120 - (3/2) ln 2 + ln(2 lambda) + ln alpha + gamma + ln r)
PYP20_R4_CONST = -sp.Rational(19, 120) - sp.Rational(3, 2) * LN2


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


def potential_kernel(o, kind):
    sel, d1, d2 = KINDS[kind]
    ker = kn.kernel(o, d1, d2, select=sel)
    ker = kn.polarization_sum_two(ker, k1, k2, K1, K2)
    ker = kn.drop_linear_P(ker)
    return sp.expand(ker.subs({k1k1: K1**2, Qk1: (QQ + K1**2 - K2**2) / 2}))


def tensor_reduce(expr):
    """As middle_e4.tensor_reduce: k1.s (degree <= 2) reduced in d dimensions at fixed q."""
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
    for (pss, psq), c in sp.Poly(red, ss, sQ).terms():
        key = {(1, 0): "s.s", (0, 2): "(s.q)^2", (0, 1): "s.q", (0, 0): "1"}.get((pss, psq))
        assert key is not None, (pss, psq)
        out[key] = sp.together(out.get(key, 0) + c)
    return out


def derived_integrand(kind, mode="right"):
    """Sum over the six terms of coefficient * <X [H, Y]> (or <[X, H] Y>) / (4 K1 K2), words with
    one potential of the given kind, as scalar integrands per structure."""
    total = {}
    for _name, coeff, X, Y in six_terms():
        o = mul(X, comm(H_OP, Y)) if mode == "right" else mul(comm(X, H_OP), Y)
        for key, val in tensor_reduce(potential_kernel(o, kind)).items():
            total[key] = sp.together(total.get(key, 0) + coeff * val / (4 * K1 * K2))
    return total


def pyp20_e4_form_integrand(kind):
    """PYP20's intermediate form (E4) (lines 858-873), first term, as in
    middle_e4.pyp20_e4_form_integrand: -(1/2) C_s/(4 K1 K2) <[[A, H], B] S>, with
    C_s = 1/(K1^2 K2) + 1/(K1 K2^2) + (1/K1^2 + 1/K2^2)/(K1 + K2). Its second term contains
    [H - E, S] = [T, S] (S commutes with both potentials), so it has no potential words."""
    cs = 1 / (K1**2 * K2) + 1 / (K1 * K2**2) + 1 / (K1**2 * (K1 + K2)) + 1 / (K2**2 * (K1 + K2))
    o = mul(comm(comm(A_OP, H_OP), B_OP), S_OP)
    red = tensor_reduce(potential_kernel(o, kind))
    return {k: sp.together(-sp.Rational(1, 2) * cs / (4 * K1 * K2) * v) for k, v in red.items()}


def symmetrize(f):
    f = sp.sympify(f)
    return sp.together((f + f.subs({K1: K2, K2: K1}, simultaneous=True)) / 2)


# ------------------------------------------------------------------ the s loop (exact in d)

def f_d(a, b, dim):
    """int d^ds/(2pi)^d s^-a |s - p|^-b at |p| = 1 (PYP20 Eq. C4; the same formula as
    middle_e1.f_d); zero when a or b is a non-positive even integer (scaleless)."""
    a, b, dim = sp.sympify(a), sp.sympify(b), sp.sympify(dim)
    for x in (a, b):
        if x.is_number and x <= 0 and x % 2 == 0:
            return sp.Integer(0)
    return (sp.gamma((a + b - dim) / 2) * sp.gamma((dim - a) / 2) * sp.gamma((dim - b) / 2)
            / ((4 * sp.pi) ** (dim / 2) * sp.gamma(a / 2) * sp.gamma(b / 2)
               * sp.gamma(dim - (a + b) / 2)))


S2, Q2 = sp.symbols("S2 Q2", positive=True)   # s^2 and q^2 in the s-loop numerators (|Q| = 1)


def s_loop(numer, qpow, beta, dim):
    """int d^ds/(2pi)^d numer(S2, Q2) / (s^2 q^qpow) * q^-beta at |Q| = 1, q = |Q + s|, numer a
    polynomial in S2 = s^2 and Q2 = q^2: a sum of f_d(2 - 2i, qpow - 2j + beta)."""
    out = sp.Integer(0)
    for (i, j), c in sp.Poly(sp.expand(numer), S2, Q2).terms():
        out += c * f_d(2 - 2 * i, qpow - 2 * j + beta, dim)
    return out


SQ_NUM = (Q2 + S2 - 1) / 2   # s.q with |Q| = 1, since Q = q - s


def laurent(expr, order=1):
    return sp.expand(sp.series(expr, EPS, 0, order).removeO())


def ee_operator(norm):
    """H_ee(Q) at |Q| = 1 in units pi alpha^3/m^3, eps-expanded to O(eps^0). norm = 'A' divides the
    s loop by (4 pi)^eps Gamma(1 + eps), as X1 does for every loop; 'B' does not."""
    dim = 3 - 2 * EPS
    n_s = (4 * sp.pi)**EPS * sp.gamma(1 + EPS) if norm == "A" else sp.Integer(1)
    beta = 2 * EPS
    J1 = s_loop(S2, 2, beta, dim)                 # s.s/q^2  -> scaleless
    J2 = s_loop(SQ_NUM**2, 4, beta, dim)          # (s.q)^2/q^4
    J3 = s_loop(SQ_NUM, 2, beta, dim)             # s.q/q^2
    b2 = B2_M1 / EPS + B2_0 + B2_1 * EPS
    b3 = B3_0 + B3_1 * EPS
    pref = 2 * 4 * sp.pi / sp.pi                  # (1<->2) times 4 pi/s^2; result in units of pi
    kept = laurent(pref * (-B1_EPS * J1 - b2 * J2) / n_s)
    dropped = laurent(pref * b3 * J3 / n_s)
    return {"J1": J1, "J2_0": laurent(J2, 2), "J3_0": laurent(J3, 2),
            "kept": sp.nsimplify(sp.simplify(kept), [sp.log(2)]) if kept.free_symbols <= {EPS} else kept,
            "dropped": sp.simplify(dropped)}


def with_lnq(c):
    """A two-loop result C(eps) Q^(1 - 4 eps), given at |Q| = 1, written with ln q (Q = q)."""
    pole = sp.expand(c).coeff(EPS, -1)
    return sp.expand(c - 4 * pole * lnq)


# ------------------------------------------------------------------ coordinate-space check

def coordinate_check():
    """The b3 structure b3 [p2^j, V] q^j/q^2 in coordinate space, with explicit r1, r2:
    [p2^j, V] = -i d V/d r2^j and FT[q^j/q^2] = i r^j/(4 pi r^3) = -i d F/d r1^j, F = 1/(4 pi r),
    r = r1 - r2 (PYP20 lines 1810-1811; the transfer q goes to electron 1, as in the s loop).
    Returns the e-e operator per configuration (V = 1/r) and, as a check of the sign convention,
    the nuclear one (V = -Z/r2), whose (1<->2) partner must have the coefficient -b3/(4 pi) of
    Z (r1.r)/(r1^3 r^3) that b3_size_estimate.py reads off eq:H7exch (lines 1926-1928)."""
    x1v, x2v = sp.symbols("x1:4", real=True), sp.symbols("y1:4", real=True)
    rv = [a - b for a, b in zip(x1v, x2v)]
    r = sp.sqrt(sum(c**2 for c in rv))
    r2 = sp.sqrt(sum(c**2 for c in x2v))
    F = 1 / (4 * sp.pi * r)
    Z = sp.Symbol("Z", positive=True)

    def b3_operator(V):
        return sp.simplify(sum((-sp.I * sp.diff(V, x2v[j])) * (-sp.I * sp.diff(F, x1v[j]))
                               for j in range(3)))
    ee = sp.simplify(b3_operator(1 / r) * r**4)              # times r^4
    nuc = b3_operator(-Z / r2)
    # nucleus at electron 2: expect Z (r2.r)/(4 pi r2^3 r^3); its (1<->2) partner is then
    # -Z (r1.r)/(4 pi r1^3 r^3) (r -> -r), i.e. coefficient -1/(4 pi) per unit b3
    r2dotr = sum(a * b for a, b in zip(x2v, rv))
    nuc_ratio = sp.simplify(nuc / (Z * r2dotr / (r2**3 * r**3)))
    return ee, nuc_ratio


# ------------------------------------------------------------------ route 2: the rewrite's image

def rewrite_image(x0, x1):
    """Two-body image (units pi alpha^3/m^3, coefficient of q) of PYP20's rewrite (lines 1701-1713) of
    (x0 + x1 ln q) [(P1 - P2).q]^2/q^2 (units alpha^2/m^4): its e-e part is
    -2 <[1/r, p1][p1, f]> with f~(q) = (x0 + x1 ln q)/q^2, i.e. in momentum space
    H(Q) = -2 * 4 pi int d^3s/(2pi)^3 (s.q)/s^2 f~(q), q = Q + s.  (The nuclear part of the same
    rewrite is the b3 structure with coefficient -(x0 + x1 ln q), X1 NOTES.md section 5d.)
    ln q = -d/dbeta of q^-beta; d = 3 (X is pole free)."""
    beta = sp.Symbol("beta")
    J = s_loop(SQ_NUM, 2, beta, sp.Integer(3))        # q^-beta weight, |Q| = 1
    # J has 1/Gamma(beta/2) factors (zero at beta = 0) times finite Gammas: expand in beta
    ser = sp.expand(sp.series(J, beta, 0, 2).removeO())
    j0 = sp.simplify(ser.coeff(beta, 0))
    # with |Q| general: J(beta) = c(beta) Q^(1 - beta); ln q weight: -dJ/dbeta = Q (c ln Q - c')
    jlog_const = sp.simplify(-ser.coeff(beta, 1))
    image = -2 * 4 * (x0 * j0 + x1 * (jlog_const + j0 * lnq))   # in units of pi (4 pi / pi = 4)
    return sp.expand(image), j0, jlog_const


# ------------------------------------------------------------------ sizes (estimates)

ALPHA = mp.mpf("7.2973525693e-3")       # CODATA 2018 (as b3_size_estimate.py)
RINF_C = mp.mpf("3.2898419602508e15")   # CODATA 2018 R_inf c, Hz


def table4_values(tag):
    """<Q_tag> for 2^3S and 2^3P from helium/targets/reference_values.yaml (PYP21 Table 4)."""
    text = (ROOT / "helium" / "targets" / "reference_values.yaml").read_text().split("\n  - ")
    out = {}
    for block in text:
        if f"$Q_{{{tag}}}$ " in block and 'key: "PYP21"' in block:
            state = block.split('state: "')[1].split('"')[0]
            out[state] = mp.mpf(block.split('value: "')[1].split('"')[0])
    return out


def main(path=None):
    path = path or (HERE / "h4_ee_output.txt")
    lines = []
    out = lines.append
    out("Task H4, item (iii), second part: the e-e (two-body) partner of P-012's term (exploratory, D-003).")
    out("PYP20 = arXiv:2004.12728v2 (heliuma7v13.tex), used for comparison only. Units alpha^3/m^3.")
    out("")
    out("1. Photon loop: six first-order seagull terms (middle_e4.py), words with one e-e potential")
    out("   (shifts p2 by +s, p1 by -s) against words with one nuclear potential of electron 2.")
    vee_r, vee_l = derived_integrand("Vee", "right"), derived_integrand("Vee", "left")
    vn_r = derived_integrand("VN2", "right")
    keys = sorted(set(vee_r) | set(vn_r) | set(vee_l))
    same = True
    for k in keys:
        d_ee_vn = sp.simplify(vee_r.get(k, 0) - vn_r.get(k, 0))
        d_rl = sp.simplify(symmetrize(vee_r.get(k, 0) - vee_l.get(k, 0)))
        same = same and d_ee_vn == 0 and d_rl == 0
        out(f"   {k}: e-e minus nuclear integrand: {d_ee_vn}; e-e <X[H,Y]> minus <[X,H]Y> (symmetrized): {d_rl}")
    e4 = pyp20_e4_form_integrand("Vee")
    d_e4 = {k: sp.simplify(symmetrize(vee_r.get(k, 0) - e4.get(k, 0))) for k in keys}
    same = same and all(v == 0 for v in d_e4.values())
    out(f"   e-e part of PYP20's own intermediate form (E4) (lines 858-873) minus derived: {d_e4}")
    out("   (so (E4) contains the e-e s.q term too, as it does the nuclear one (X1 step 3); PYP20's")
    out("   reduced E_4,3 (lines 954-961) does not)")
    F = sp.factor(symmetrize(vn_r["s.q"]).subs(QQ, 1))
    dF = sp.simplify(F - symmetrize(F_X1))
    out(f"   all identical: {same}. The s.q integrand at |q| = 1 minus X1's F (middle_e4_output.txt): {dF}")
    out(f"   d-dependence of the s.q integrand: {sp.simplify(sp.diff(vee_r['s.q'], dd))} (none, so b3 is")
    out("   the d = 3 value at O(eps^0): F decays as K1^-5 and is IR finite for d near 3).")
    out("   So the photon loop gives X1's b1, b2, b3 with V_N(s)/alpha -> 4 pi/s^2.")
    out("")
    out("2. The s loop, exact in d = 3 - 2 eps (|Q| = 1; q = |Q + s|, s.q = (q^2 + s^2 - Q^2)/2):")
    res = {n: ee_operator(n) for n in ("A", "B")}
    rA = res["A"]
    out(f"   b1 term: int s.s/(s^2 q^(2+2eps)) = {rA['J1']} (scaleless)")
    out(f"   int (s.q)^2/(s^2 q^(4+2eps)) = {rA['J2_0']} + O(eps^2)")
    out(f"   int (s.q)/(s^2 q^(2+2eps))   = {rA['J3_0']} + O(eps^2)   (finite: no pole)")
    out("   (both without the (4 pi)^eps Gamma(1+eps) normalization of the s loop)")
    out("")
    out("3. Kept piece (the e-e part of PYP20's [p^m,[V,p^n]]), units pi alpha^3/m^3, coefficient of q:")
    pyp_kept = PYP20_PIQ["H_4,3 (line 972)"]
    for n in ("A", "B"):
        kept = with_lnq(res[n]["kept"])
        diff = sp.simplify(sp.expand(kept - pyp_kept))
        label = "(A) s loop / [(4 pi)^eps Gamma(1+eps)]" if n == "A" else "(B) s loop unnormalized"
        out(f"   {label}: {kept}")
        out(f"       minus PYP20 H_4,3 (line 972) {pyp_kept}: {diff}")
    out("   b2's O(eps) term (b2_1) and b1 (b1_eps) do not appear: the result needs only X1's printed b2.")
    out("")
    out("4. Dropped piece i k1^m d^n(1/r) e^{iq.r} (the e-e partner of P-012), units pi alpha^3/m^3:")
    dropA, dropB = res["A"]["dropped"], res["B"]["dropped"]
    out(f"   (A): {dropA};  (B): {dropB}  (finite, so the same; b3_1 drops out)")
    pred = sp.simplify(-B3_0 / 2)
    out(f"   = -b3(P-012)/2 = {pred}: difference {sp.simplify(dropA - pred)}")
    out("")
    out("4b. Coordinate-space check (no s loop; the only test of the sign of s in q = Q + s here):")
    ee_r4, nuc_ratio = coordinate_check()
    out(f"   b3 [p2^j, 1/r] FT[q^j/q^2] = b3 ({ee_r4})/r^4 per configuration, so b3/(2 pi r^4) in all;")
    coord = sp.simplify(2 * ee_r4 * (-sp.pi**2) * B3_0 / sp.pi)   # (1/r^4)_eps <-> -pi^2 q, units pi
    out(f"   with (1/r^4)_eps <-> -pi^2 q (lines 1855-1870): {coord} pi q; minus section 4: {sp.simplify(coord - dropA)}")
    out(f"   nuclear check: b3 [p2^j, -Z/r2] FT[q^j/q^2] = b3 Z (r2.r)/(r2^3 r^3) * ({nuc_ratio}); its (1<->2)")
    out("   partner is then -b3/(4 pi) Z (r1.r)/(r1^3 r^3), the coefficient b3_size_estimate.py uses.")
    out("")
    out("5. Route 2: the two-body image of PYP20's rewrite (lines 1701-1713), checked on PYP20's numbers.")
    out("   (Not an independent computation of section 4: it uses the same s-loop integral and factor")
    out("   2 * 4 pi. It checks the map's normalization and its ln q formula against printed numbers.)")
    X = sp.expand(sum(PYP20_X_PARTS.values()))
    out(f"   X = sum of the [(P1-P2).q]^2/q^2 coefficients {list(PYP20_X_PARTS)} = {X}")
    x1 = X.coeff(lnq)
    x0 = sp.expand(X - x1 * lnq)
    img, j0, jl = rewrite_image(x0, x1)
    out(f"   s-loop integrals (d = 3): int (s.q)/(s^2 q^2) = {j0} Q; with ln q: Q ({j0} ln Q + {jl})")
    out(f"   image of X (coefficient of pi q): {img}")
    rest = sp.expand(PYP20_PIQ_TOTAL - sum(PYP20_PIQ.values()))
    out(f"   PYP20 total (lines 1725-1726) minus H_L + H_1 + H_4,3: {rest}")
    chk = sp.simplify(img - rest)
    out(f"   difference: {chk}  -> the map reproduces PYP20's printed pi q total: {chk == 0}")
    img_c, _, _ = rewrite_image(sp.Integer(1), sp.Integer(0))
    out(f"   map for a constant coefficient c: c [(P1-P2).q]^2/q^2 -> ({img_c}) c pi q (two-body),")
    out("   and -c times the b3 structure (three-body; NOTES.md section 5d).")
    out("   The dropped term (with the full V) has the rewrite's form, so its nuclear and e-e parts are")
    out("   the images of one coefficient Y: nuclear -Y = b3(P-012), so Y = -b3, e-e (1/2) Y pi q =")
    out(f"   {sp.simplify(img_c * (-B3_0))} pi q; difference from section 4: {sp.simplify(img_c * (-B3_0) - dropA)}")
    out("   (zero by construction once Y = -b3: the same J3. Y = -b3 is a hand argument: the two")
    out("   configurations give -b3 (grad2 V.grad1 F + grad1 V.grad2 F), the rewrite's form.)")
    out("")
    out("6. Effect on PYP20's final pi q coefficient and on eq:H7exch's 1/r^4 term:")
    new_total = sp.expand(PYP20_PIQ_TOTAL + dropA)
    out(f"   printed {PYP20_PIQ_TOTAL}")
    out(f"   with the dropped piece {new_total}   (no bare ln 2 left: {new_total.coeff(LN2) == 0})")
    # pi A q -> -(A/pi) (1/r^4) (PYP20 lines 1855-1870); bracket of 8/(15 pi r^4) changes by -(15/8) A
    dbr = sp.simplify(-sp.Rational(15, 8) * dropA)
    out(f"   1/r^4 bracket of eq:H7exch (lines 1924-1925): {PYP20_R4_CONST} -> {sp.expand(PYP20_R4_CONST + dbr)}")
    out(f"   (change {dbr}; coefficient of 1/r^4 changes by -dropped/pi = {sp.simplify(-dropA / sp.pi)})")
    out("")
    out("7. Size (ESTIMATE: arithmetic on PYP21 Table 4 values, T-002; alpha^7 m c^2 from CODATA 2018")
    out("   without recoil; good to about 3 digits as arithmetic; whether the term belongs is the question):")
    mp.mp.dps = 20
    unit_khz = ALPHA**5 * 2 * RINF_C / 1000
    coef_ee = -mp.mpf(sp.N(dropA, 30)) / mp.pi
    b3n = mp.mpf(sp.N(B3_0, 30))
    q10, q18 = table4_values(10), table4_values(18)
    dE = {}
    for st in ("2^3S", "2^3P"):
        ee = coef_ee * q10[st] * unit_khz
        nuc = -b3n / (4 * mp.pi) * 2 * 2 * q18[st] * unit_khz   # as b3_size_estimate.py (Z = 2, x2)
        dE[st] = (ee, nuc, ee + nuc)
        out(f"   {st}: <1/r^4> = {q10[st]} -> e-e part {mp.nstr(ee, 3)} kHz; nuclear part (P-012, "
            f"b3_size_estimate.py) {mp.nstr(nuc, 3)} kHz; sum {mp.nstr(ee + nuc, 3)} kHz")
    out(f"   2^3S ionization energy: {mp.nstr(-dE['2^3S'][2], 3)} kHz; 2^3S-2^3P transition: "
        f"{mp.nstr(dE['2^3P'][2] - dE['2^3S'][2], 3)} kHz (estimates). Anomaly: 477(52) kHz (T-001).")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    print(text, end="")
    return {"same": same, "dF": dF, "res": res, "dropped": dropA, "route2_check": chk,
            "coord_ee_r4": ee_r4, "coord_nuc_ratio": nuc_ratio, "coord_dropped": coord,
            "route2_ee": sp.simplify(img_c * (-B3_0)), "new_total": new_total, "dE": dE}


if __name__ == "__main__":
    main()
