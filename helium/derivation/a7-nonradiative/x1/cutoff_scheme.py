"""Task X1, step 5: the three-body contact term in a second scheme (exploratory, D-001).

Scheme 2: everything in d = 3, with a sharp cutoff mu on the transverse-photon momentum between
the low-energy region (Lambda < |k| < mu) and the middle-energy region (|k| > mu), instead of
dimensional regularization (scheme 1, steps 1-4). Nothing below uses d = 3 - 2 eps, the
(4 pi)^eps Gamma(1 + eps) normalization, the massless one-loop Gamma-function formula or any
eps x 1/eps term: the integrands derived in steps 1-3 are taken at d = 3 (polarization sum
delta - n n; angular average and tensor reduction at d = 3, where H_4's integrand and the
low-energy kernels come from the general-d formulas of middle_e4.tensor_reduce and
kernels.angular_average evaluated at d = 3, which are the d = 3 formulas) and integrated directly
over the cut regions.

Why the totals must agree: both schemes compute the same quantity, the integral over |k| > Lambda
of the full d = 3 integrand, split into regions. Scheme 1 regulates the region boundary
dimensionally, scheme 2 with the cutoff mu (mα^2 << mu << mα); mu must drop out of the sum, and the
mu-independent total, written with ln(2 lambda), must equal scheme 1's. In particular the factor 2
of ln(2 lambda), which scheme 1 gets from its normalization and the d-dimensional matching, must
come out of the d = 3 middle-energy integrals unaided.

Parts (units alpha^3/m^3, structures b1, b2, b3 of low_energy.py, |q| = 1 inside the integrals;
the q dependence is restored by dimensional analysis: each middle-energy part is
A ln(q/mu) + B + powers of mu/q):

  low energy (E_L2 + E_L3): c_L(d = 3) times 16 pi^2 int_{Lambda<|k|<mu} d^3k/((2pi)^3 2k^3)
                            = 4 c_L(3) ln(mu/Lambda), with the step-1 kernels at d = 3;
  H_1 (triple retardation): int_{|k|>mu} d^3k/(2pi)^3 of the step-2 integrand (both orientations
                            averaged), photon k cut, the Coulomb line |k - q| not cut;
  H_4 (single seagull):     int over |k1| > mu and |k2| = |q - k1| > mu of the step-3 integrand
                            (both photons cut). The integrand is symmetric under k1 -> q - k1, so
                            the region is twice its half with K1 < K2, where only K1 can be soft.

Integration (d = 3, |q| = 1): bipolar coordinates K1 = |k1|, K2 = |q - k1|,
d^3k1 = 2 pi K1 K2 dK1 dK2 over |K1 - K2| <= 1 <= K1 + K2. The K2 integral is done exactly
(SymPy, rational integrand), giving h(K1). Its Laurent expansion at K1 -> 0 is computed exactly:
the 1/K1 coefficient gives the exact ln mu coefficient, the 1/K1^3 and 1/K1^2 terms give pure
powers of mu (dropped: they cancel against other orders in alpha and cannot produce a log or a
constant with a sharp cutoff on the same variable). The finite constant B is the convergent
integral of h minus its singular terms, computed by mpmath quadrature at two working precisions
(the difference is the stated numerical uncertainty). B is a numerical estimate; its closed form
is then identified by an integer-relation search (PSLQ) in the basis {1, ln 2} and checked to the
working precision.

Run: python3 cutoff_scheme.py  (about 35-60 seconds) -> cutoff_scheme_output.txt
"""

import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import assemble as asm  # noqa: E402
import kernels as kn  # noqa: E402
import low_energy as le  # noqa: E402
import middle_e1 as me1  # noqa: E402
import middle_e4 as me4  # noqa: E402

K1, K2 = me4.K1, me4.K2
QQ, sQ, ss = me4.QQ, me4.sQ, me4.ss
LN2 = sp.log(2)
lnA = asm.lnA  # ln[alpha^-2], the symbol of assemble.py

# structure -> (name of the scalar integrand in middle_e4 / below, sign): b1 <-> -s.s/q^2,
# b2 <-> -(s.q)^2/q^4, b3 <-> +s.q/q^2 (the kernels of low_energy.decompose)
STRUCT = {"b1": ("s.s", -1), "b2": ("(s.q)^2", -1), "b3": ("s.q", +1)}

# Scheme-1 totals (steps 1-4, assemble_output.txt; equal to PYP20 lines 1730-1733 for b1, b2):
# alpha_X + beta_X (lnA - ln(2 lambda) + lnq). b3 is the partial sum of the three parts.
SCHEME1 = {
    "b1": (-sp.Rational(436, 225), -sp.Rational(32, 15)),
    "b2": (-sp.Rational(236, 225), sp.Rational(8, 15)),
    "b3": (-sp.Rational(764, 225) - sp.Rational(4, 15) * LN2, -sp.Rational(28, 15)),
}


# ------------------------------------------------------------------ integrands at d = 3

def tensor_reduce_d3(expr, ks, kq, K):
    """d = 3 tensor reduction of k.s (degree <= 2) at fixed q (|q|^2 = QQ):
    k^i -> (k.q) q^i/q^2,  k^i k^j -> [K^2 - (k.q)^2/q^2]/2 delta^ij + [3 (k.q)^2/q^2 - K^2]/(2 q^2) q^i q^j.
    The cut region |k| > mu is rotation invariant, so the d = 3 reduction holds inside it."""
    poly = sp.Poly(sp.expand(expr), ks)
    assert poly.degree() <= 2, poly.degree()
    red = sp.Integer(0)
    for (deg,), c in poly.terms():
        if deg == 0:
            red += c
        elif deg == 1:
            red += c * kq * sQ / QQ
        else:
            red += c * ((K**2 - kq**2 / QQ) / 2 * ss + (3 * kq**2 / QQ - K**2) / (2 * QQ) * sQ**2)
    return sp.expand(red)


def structures(red):
    """{'s.s', '(s.q)^2', 's.q', '1'} coefficients of a reduced integrand (|q| = 1)."""
    out = {}
    polys = sp.Poly(sp.expand(red), ss, sQ)
    for (pss, psq), c in polys.terms():
        key = {(1, 0): "s.s", (0, 2): "(s.q)^2", (0, 1): "s.q", (0, 0): "1"}.get((pss, psq))
        assert key is not None, (pss, psq)
        out[key] = sp.cancel(out.get(key, 0) + c)
    return out


def h1_integrands():
    """H_1 (step 2) scalar integrands at d = 3, |q| = 1, as rational functions of K1 = |k| (photon)
    and K2 = |k - q| (Coulomb line), averaged over the two orientations; measure d^3k/(2pi)^3."""
    K = kn.K
    nQ, ns, kQ, ks = me1.nQ, me1.ns, me1.kQ, me1.ks
    acc = {}
    for a_el, b_el, sign in ((1, 2, +1), (2, 1, -1)):
        ker = me1.kernel_orientation(a_el, b_el, sign)
        if sign != 1:
            ker = ker.subs({nQ: -nQ, ns: -ns})  # k -> -k: Coulomb factor |q - k|^2 in both
        expr = sp.expand(ker.subs({nQ: kQ / K, ns: ks / K}) / (2 * K**5))
        red = tensor_reduce_d3(expr, ks, kQ, K)
        red = sp.expand(red.subs(kQ, (K**2 + QQ - K2**2) / 2)).subs(QQ, 1).subs(K, K1) / K2**2
        for key, val in structures(red).items():
            acc[key] = sp.cancel(acc.get(key, 0) + val / 2)
    return acc


def h4_integrands():
    """H_4 (step 3) scalar integrands at d = 3, |q| = 1, symmetrized in K1 <-> K2; measure d^3k1/(2pi)^3."""
    tot, _ = me4.derived_integrand("right")
    return {k: sp.cancel(me4.symmetrize(v.subs({me4.dd: 3, QQ: 1}))) for k, v in tot.items()}


def low_energy_d3():
    """Step-1 kernels at d = 3: {part: {b1, b2, b3}} (coefficients before the k integral)."""
    c2, _ = le.e_l2()
    c3, rest, _ = le.e_l3()
    assert rest == 0
    return {"E_L2": {k: sp.nsimplify(v.subs(kn.d, 3)) for k, v in c2.items()},
            "E_L3": {k: sp.nsimplify(v.subs(kn.d, 3)) for k, v in c3.items()}}


# ------------------------------------------------------------------ the cut integrals

def primitive_K2(G):
    """Exact antiderivative in K2 of a rational function of K1, K2 (term by term after apart)."""
    out = sp.Integer(0)
    for term in sp.Add.make_args(sp.apart(sp.cancel(G), K2)):
        out += sp.integrate(term, K2)
    return out


def radial_pieces(F, part):
    """Branches (a, b, h(K1)) of h(K1) = int dK2 K1 K2 F for the cut region of `part`, with the
    multiplicity (1 for H_1, 2 for H_4: twice the half K1 < K2)."""
    prim = primitive_K2(sp.cancel(K1 * K2 * F))
    if part == "H_1":
        return 1, [(0, 1, prim.subs(K2, 1 + K1) - prim.subs(K2, 1 - K1)),
                   (1, sp.oo, prim.subs(K2, K1 + 1) - prim.subs(K2, K1 - 1))]
    if part == "H_4":
        half = sp.Rational(1, 2)
        return 2, [(0, half, prim.subs(K2, 1 + K1) - prim.subs(K2, 1 - K1)),
                   (half, sp.oo, prim.subs(K2, K1 + 1) - prim.subs(K2, K1))]
    raise ValueError(part)


def laurent_at_zero(h0):
    """Exact coefficients h_-3, h_-2, h_-1 of h0(K1) at K1 -> 0 (and a check that nothing more
    singular, and no ln K1, appears)."""
    ser = sp.expand(sp.series(h0, K1, 0, 1).removeO())
    assert not ser.has(sp.log(K1)), ser
    powers = {sp.Poly(sp.expand(t * K1**12), K1).degree() - 12 for t in sp.Add.make_args(ser) if t != 0}
    assert not powers or min(powers) >= -5, powers  # anything more singular would be missed below
    coeffs = {n: sp.nsimplify(sp.simplify(ser.coeff(K1, n))) for n in (-5, -4, -3, -2, -1)}
    assert coeffs[-5] == 0 and coeffs[-4] == 0, coeffs
    return coeffs


def _mpq(x):
    x = sp.Rational(x)
    return mp.mpf(x.p) / x.q


def finite_constant(branches, sing, dps, guard=120, delta=sp.Rational(1, 32), tail=32):
    """B = lim_{mu->0} [int_mu^oo h dK1 + h_-1 ln mu - h_-3/(2 mu^2) - h_-2/mu] by quadrature.

    h is evaluated from its closed form, which cancels heavily at small and at large K1 (terms up
    to K1^-6 times logs combine into K1^-1). So: [0, delta] and the tail [tail, oo) (as
    u = 1/K1 in [0, 1/tail]) use Gauss-Legendre, whose nodes stay away from the endpoints, with
    the integrand evaluated at dps + guard digits; the middle intervals use tanh-sinh (which
    handles the integrable ln|1 - K1| endpoint of H_1) at dps + guard/2 digits."""
    mp.mp.dps = dps
    hm3, hm2, hm1 = (_mpq(sing[n]) for n in (-3, -2, -1))  # base precision: boundary terms only
    a0, b0, h0 = branches[0]
    b0m, dm = _mpq(b0), _mpq(delta)

    def lift(fn, extra):
        def g(x):
            with mp.extradps(extra):
                return +fn(+x)
        return g

    f0 = sp.lambdify(K1, h0, "mpmath")

    def reg(k):
        # the subtraction runs at the raised working precision of lift(), with the exact rational
        # pole coefficients converted there (converting them at base precision and dividing by
        # k^3 near k = 0 would magnify their rounding error)
        c3, c2, c1 = (_mpq(sing[n]) for n in (-3, -2, -1))
        return f0(k) - c3 / k**3 - c2 / k**2 - c1 / k
    val = mp.quad(lift(reg, guard), [0, dm / 2, dm], method="gauss-legendre")
    val += mp.quad(lift(reg, guard // 2), [dm, b0m / 2, b0m])
    val += -hm3 / (2 * b0m**2) - hm2 / b0m + hm1 * mp.log(b0m)
    for a, b, h in branches[1:]:
        assert b == sp.oo
        f = sp.lambdify(K1, h, "mpmath")
        am = _mpq(a)
        val += mp.quad(lift(f, guard // 2), [am, am + 1, am + 4, mp.mpf(tail)])
        val += mp.quad(lift(lambda u: f(1 / u) / u**2, guard), [0, 1 / mp.mpf(4 * tail), 1 / mp.mpf(tail)],
                       method="gauss-legendre")
    return val


def cut_part(F, part, dps_list=(40, 60)):
    """Coefficient of one structure: A ln(q/mu) + B (|q| = 1 inside), times sign/normalization
    applied by the caller. Returns (A_h = h_-1 * mult, [B values at each precision], sing, mult)."""
    mult, branches = radial_pieces(F, part)
    sing = laurent_at_zero(branches[0][2])
    vals = [finite_constant(branches, sing, dps) for dps in dps_list]
    return mult, sing, vals


def identify(x, dps):
    """Integer relation x = (p0 + p1 ln 2)/den (PSLQ at working precision dps); returns a SymPy
    number or None, and the residual."""
    mp.mp.dps = dps
    rel = mp.pslq([x, mp.mpf(1), mp.log(2)], maxcoeff=10**7, maxsteps=10**6)
    if rel is None or rel[0] == 0:
        return None, None
    c0, c1, c2 = rel
    val = -(sp.Rational(c1, c0) + sp.Rational(c2, c0) * LN2)
    resid = x - mp.mpf(sp.N(val, dps + 10))
    return val, resid


def per_part_conversion(res, low):
    """Scheme-1 finite parts of H_1, H_4 (committed outputs, via assemble.read_parts) converted to
    the cutoff scheme with the d-dimensional infrared kernel of the matching low-energy part."""
    parts1 = asm.read_parts()
    eps = sp.Symbol("eps_conv")
    dim = 3 - 2 * eps
    omega = 2 * sp.pi ** (dim / 2) / sp.gamma(dim / 2)
    norm = (4 * sp.pi) ** eps * sp.gamma(1 + eps)
    kernels_d = {"H_1": le.e_l3()[0], "H_4": le.e_l2()[0]}
    out = {}
    for part, key1 in (("H_1", "H_1 (step 2)"), ("H_4", "H_4 (step 3)")):
        out[part] = {}
        for k in ("b1", "b2", "b3"):
            val = sp.expand(parts1[key1][k])
            syms = {x.name: x for x in val.free_symbols}
            f1 = val
            for name in ("eps", "epsilon", "lnq"):
                if name in syms:
                    f1 = f1.subs(syms[name], 0) if name == "lnq" else sp.expand(f1 - f1.coeff(syms[name], -1) / syms[name])
            a = 8 * sp.pi**2 * kernels_d[part][k].subs(kn.d, dim) * omega / ((2 * sp.pi) ** dim * norm)
            a1 = sp.series(a, eps, 0, 2).removeO().coeff(eps, 1)
            pred = sp.nsimplify(sp.expand(sp.expand_log(sp.simplify(f1 + a1 / 2), force=True)), [sp.log(2)])
            got = res[part][k]["B_closed"]
            out[part][k] = {"F1": f1, "pred": sp.expand(pred),
                            "diff": None if got is None else sp.simplify(sp.expand(got - pred))}
    return out


# ------------------------------------------------------------------ assembly

def run(path=None):
    saved = mp.mp.dps
    try:
        return _run(path)
    finally:
        mp.mp.dps = saved


def _run(path=None):
    path = path or (HERE / "cutoff_scheme_output.txt")
    lines = []

    def out(text):
        lines.append(text)
        print(text, flush=True)
    out("Task X1, step 5: scheme 2 (d = 3, sharp photon-momentum cutoff mu between regions)")
    out("Exploratory (D-001). Units alpha^3/m^3; structures b1, b2, b3 as in low_energy_output.txt;")
    out("lnA = ln[alpha^-2], Lambda = m alpha^2 lambda (m = 1). Middle-energy parts: A ln(q/mu) + B.")
    out("Exact: A, the low-energy kernels, the ln mu and ln q coefficients, scheme 1's values and the")
    out("per-part predictions of section 5. B is a quadrature (two precisions); its closed form is an")
    out("identification by PSLQ in the basis {1, ln 2}, checked to the residual shown. 'closed forms 0'")
    out("and 'difference 0' compare these identified forms; 'numerical' compares the quadrature itself.")
    out("")
    hp = 60
    low = low_energy_d3()
    out("1. Low-energy part, d = 3 kernels (step 1 at d = 3), times 4 ln(mu/Lambda):")
    cL = {}
    for part in ("E_L2", "E_L3"):
        out(f"   {part}: " + ", ".join(f"{k} = {low[part][k]}" for k in ("b1", "b2", "b3")))
    for k in ("b1", "b2", "b3"):
        cL[k] = low["E_L2"][k] + low["E_L3"][k]
    out("   sum c_L(3): " + ", ".join(f"{k} = {cL[k]}" for k in ("b1", "b2", "b3"))
        + "  -> low-energy part 4 c_L(3) (lnmu - lnLambda)")
    out("")
    integrands = {"H_1": h1_integrands(), "H_4": h4_integrands()}
    res = {}
    for part in ("H_1", "H_4"):
        F = integrands[part]
        extra = sp.simplify(F.get("1", 0))
        label = "2a" if part == "H_1" else "2b"
        out(f"{label}. {part}: middle-energy part, d = 3, photon momenta > mu (structure-free remainder: {extra})")
        res[part] = {}
        for k, (name, sgn) in STRUCT.items():
            mult, sing, vals = cut_part(F[name], part)
            norm = sgn * 4 * mult  # 16 pi^2 * 1/(4 pi^2) * sign * multiplicity
            A = sp.nsimplify(norm * sing[-1])
            Bvals = [norm * v for v in vals]
            mp.mp.dps = hp
            err = abs(Bvals[1] - Bvals[0])
            closed, resid = identify(Bvals[1], 50)
            res[part][k] = {"A": A, "B": Bvals[1], "B_closed": closed, "err": err,
                            "powers": (norm * sing[-3], norm * sing[-2])}
            out(f"   {k}: A = {A};  B = {mp.nstr(Bvals[1], 30)}  (|40-digit - 60-digit run| = "
                f"{mp.nstr(err, 3)})")
            out(f"       B identified: {closed}  (residual {mp.nstr(resid, 3) if resid is not None else '-'});"
                f"  power terms: mu^-2 x {sp.nsimplify(norm * sing[-3] / 2)}, mu^-1 x {sp.nsimplify(norm * sing[-2])}")
        out("")
    out("3. Sum over the parts, per structure:")
    totals = {}
    for k in ("b1", "b2", "b3"):
        sumA = sp.nsimplify(res["H_1"][k]["A"] + res["H_4"][k]["A"])
        lowA = 4 * cL[k]
        # total = sumA ln(q/mu) + 4 cL ln(mu/Lambda) + sum B; mu drops out iff sumA = 4 cL
        mu_coeff = sp.simplify(-sumA + lowA)
        sumB = res["H_1"][k]["B"] + res["H_4"][k]["B"]
        sumB_closed = None
        if res["H_1"][k]["B_closed"] is not None and res["H_4"][k]["B_closed"] is not None:
            sumB_closed = sp.expand(res["H_1"][k]["B_closed"] + res["H_4"][k]["B_closed"])
        alpha1, beta1 = SCHEME1[k]
        # scheme 2 written like scheme 1: beta (lnq + lnA - lnlam) + sumB
        #   = beta (lnA - ln(2 lambda) + lnq) + [sumB + beta ln 2]
        want_B = sp.expand(alpha1 - beta1 * LN2)
        mp.mp.dps = hp
        diff_num = sumB - mp.mpf(sp.N(want_B, hp + 10))
        totals[k] = {"beta": lowA, "mu": mu_coeff, "sumB": sumB, "sumB_closed": sumB_closed,
                     "want_B": want_B, "diff_num": diff_num}
        out(f"   {k}: ln mu coefficient (must be 0): {mu_coeff};  ln(q/Lambda) coefficient {lowA}"
            f" (scheme 1: {beta1})")
        out(f"       constant sum B = {mp.nstr(sumB, 30)}  closed form {sumB_closed}")
        out(f"       scheme 1 requires B = alpha_1 - beta_1 ln 2 = {want_B} = {sp.N(want_B, 30)}")
        out(f"       difference: numerical {mp.nstr(diff_num, 3)}; closed forms "
            f"{sp.simplify(sumB_closed - want_B) if sumB_closed is not None else '-'}")
    out("")
    # contact combination and the PYP20-form constant
    cB = totals["b1"]["sumB_closed"] + totals["b2"]["sumB_closed"] / 3
    cbeta = totals["b1"]["beta"] + totals["b2"]["beta"] / 3
    cmu = totals["b1"]["mu"] + totals["b2"]["mu"] / 3
    mp.mp.dps = hp
    cB_num = totals["b1"]["sumB"] + totals["b2"]["sumB"] / 3
    # c(q) = cbeta (lnq + lnA - lnlam) + cB = cbeta (lnA - ln2lam + lnq) + (cB + cbeta ln 2)
    const_like_scheme1 = sp.expand(cB + cbeta * LN2)
    out("4. Contact combination b1 + b2/3 (coefficient of Z delta^3(r2)/q^2 x 4 pi):")
    out(f"   ln mu coefficient {cmu};  c(q) = {cbeta} (lnq + lnA - lnlam) + B_c, B_c = {sp.expand(cB)}"
        f" = {mp.nstr(cB_num, 30)} (quadrature)")
    out(f"   = {cbeta} (lnA - ln(2 lambda) + lnq) + {const_like_scheme1}")
    out(f"   scheme 1 (steps 1-4, = PYP20): -88/45 (lnA - ln(2 lambda) + lnq) - 1544/675;"
        f" differences: ln coefficient {cbeta + sp.Rational(88, 45)}, constant "
        f"{sp.simplify(const_like_scheme1 + sp.Rational(1544, 675))}")
    # coordinate space exactly as in assemble.py: 1/q^2 -> 1/(4 pi r), ln q/q^2 -> -(ln r + gamma)/(4 pi r),
    # 4 pi Z delta^3(r2) from the trace, then atomic units (r -> r/alpha, lnA = -2 ln alpha)
    ft0, ft1 = asm.fourier_d3()
    a_part = sp.expand(cbeta * (lnA - asm.ln2lam) + const_like_scheme1)
    coord = sp.expand(4 * sp.pi * (a_part * ft0 + cbeta * ft1) * asm.r)
    coord_au = sp.expand(coord.subs({asm.lnr: asm.lnr - asm.lnalpha, lnA: -2 * asm.lnalpha}))
    coef = coord_au.coeff(asm.lnr, 1)
    K_const = sp.simplify((coord_au - coef * (asm.lnr + asm.lnalpha + asm.ln2lam + asm.EG)) / coef)
    rest = sp.simplify(coord_au - coef * (K_const + asm.ln2lam + asm.lnalpha + asm.EG + asm.lnr))
    out("   coordinate space (Fourier transforms and atomic units as in assemble.py):")
    out(f"   {coef} * Z delta^3(r2)/r * ({K_const} + ln(2 lambda) + ln alpha + gamma + ln r)  [remainder {rest}]")
    out(f"   PYP20 eq:H7exch: 88/45 * Z delta^3(r1)/r * (-193/165 + ln(2 lambda) + ln alpha + gamma + ln r) + (1<->2)")
    out(f"   coefficient difference {sp.simplify(coef - sp.Rational(88, 45))}, constant difference "
        f"{sp.simplify(K_const + sp.Rational(193, 165))}")
    out("")
    conv = per_part_conversion(res, low)
    out("5. Per-part check against scheme 1 (not needed for the total; it localizes agreement). A")
    out("   middle-energy part whose infrared kernel in d dimensions is c(d)/(2k^3) has, in the cutoff")
    out("   scheme, B = F_1 + a_1/2, where F_1 is its scheme-1 finite part (lnq = 0) and a_1 the order-eps")
    out("   coefficient of 8 pi^2 c(d) Omega_d / ((2pi)^d (4pi)^eps Gamma(1+eps)). Pairing read off the")
    out("   pole coefficients: H_1 <-> E_L3, H_4 <-> E_L2 (step-1 kernels as functions of d).")
    for part in ("H_1", "H_4"):
        for k in ("b1", "b2", "b3"):
            c = conv[part][k]
            out(f"   {part} {k}: scheme-1 F_1 = {c['F1']}; predicted B = {c['pred']}; cutoff B (closed form) = "
                f"{res[part][k]['B_closed']}; difference {c['diff']}")
    text = "\n".join(lines) + "\n"
    pathlib.Path(path).write_text(text)
    return {"conv": conv, "res": res, "totals": totals, "contact_beta": cbeta, "contact_const": const_like_scheme1,
            "contact_mu": cmu, "K": K_const, "coefficient": coef, "remainder": rest, "low": low}


if __name__ == "__main__":
    run()
