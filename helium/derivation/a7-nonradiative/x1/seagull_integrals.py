"""X1 step 3 groundwork: one-loop integrals with the seagull energy denominator 1/(k1 + k2).

Exploratory (DEVIATIONS.md D-001). Exact computer algebra (SymPy); no numerical uncertainty.

The single-seagull retardation H_4 (PYP20 = arXiv:2004.12728v2, Sec. on E_4, lines 820-1021 of
heliuma7v13.tex) has two transverse photons k1, k2 that both end on one electron, so after the
Fourier transform k1 + k2 = q is fixed and one loop over k1 remains, with k2 = |q - k1|. Its energy
denominators contain the magnitudes in the combination 1/(k1 + k2), which the standard massless
one-loop formula (PYP20 Eq. C4; f_d in middle_e1.py) does not cover.

Technique (independent of PYP20's App. C g_d functions): split off the infrared-singular part,
    1/(k1^3 k2) (1/k2 + 1/(k1 + k2)) = 2/(k1^3 k2^2) - 1/(k1^2 k2^2 (k1 + k2)),
where the first term is a standard massless one-loop integral (dimensional regularization, each loop
divided by (4 pi)^eps Gamma(1 + eps)) and the second is finite in d = 3 (no infrared or ultraviolet
divergence: ~1/k1^2 at k1 -> 0, ~1/k2^2 at k2 -> 0, ~1/k^5 at large k). The finite part is
integrated exactly in elliptic coordinates s = k1 + k2 in [q, oo), t = k1 - k2 in [-q, q]:
d^3k1 = 2 pi k1 k2 dk1 dk2 / q and dk1 dk2 = ds dt / 2.

What this file checks (a technique check, NOT the step-3 derivation): PYP20's reduced form of the
three-body part of E_4,3 (lines 954-961),
    E_4,3 = -(e^4/(4 m^3)) int int d^dk1 d^dk2/(2 pi)^(2d) 1/(k1^3 k2) (1/k2 + 1/(k1 + k2))
            dperp^{in}(k1) dperp^{im}(k2) <[p1^m, [V, p1^n]] e^{i(k1+k2).r}> + (1<->2),
with V -> the nuclear potential, so [p1^m, [V, p1^n]] = d^m d^n V_N is the b1/b2 operator; its
coefficients of delta^{mn}/q^2 and q^m q^n/q^4 (units alpha^3/m^3, e^2 = 4 pi alpha) are computed
and compared with PYP20's printed H_4,3 (lines 966-970). Step 3 proper must first derive this
reduced form (or an equivalent one) from the three time-ordered seagull diagrams (lines 824-838).

Run: python3 seagull_integrals.py  (about 1 minute) -> seagull_integrals_output.txt
"""

import importlib.util
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))


def _load(name):
    if HERE not in sys.path:
        sys.path.insert(0, HERE)
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


me = _load("middle_e1")

eps = sp.Symbol("eps")
lnq = sp.Symbol("lnq")
d = 3 - 2 * eps
LN2 = sp.log(2)

# PYP20 H_4,3, three-body part (lines 966-970), coefficients of delta^{mn}/q^2 and q^m q^n/q^4
PYP20_H43 = {
    "delta": sp.Rational(4, 15) + sp.Rational(4, 3) / eps - sp.Rational(8, 15) * LN2
    - sp.Rational(8, 3) * lnq,
    "qq": -sp.Rational(12, 5) - sp.Rational(4, 3) / eps + sp.Rational(32, 15) * LN2
    + sp.Rational(8, 3) * lnq,
}


def split_identity_residual():
    """1/(k1^3 k2)(1/k2 + 1/(k1+k2)) - [2/(k1^3 k2^2) - 1/(k1^2 k2^2 (k1+k2))]; must be 0."""
    k1, k2 = sp.symbols("k1 k2", positive=True)
    lhs = 1 / (k1**3 * k2) * (1 / k2 + 1 / (k1 + k2))
    rhs = 2 / (k1**3 * k2**2) - 1 / (k1**2 * k2**2 * (k1 + k2))
    return sp.simplify(lhs - rhs)


def _contractions_d3(k1, k2):
    """delta^{mn} and qhat^m qhat^n contractions of dperp^{in}(k1) dperp^{im}(k2), d = 3, |q| = 1."""
    k1k2 = (1 - k1**2 - k2**2) / 2  # k1.k2 with k2 = q - k1
    qk1 = (1 + k1**2 - k2**2) / 2
    qk2 = (1 - k1**2 + k2**2) / 2
    trace = 1 + k1k2**2 / (k1**2 * k2**2)
    qq = 1 - qk1**2 / k1**2 - qk2**2 / k2**2 + qk1 * qk2 * k1k2 / (k1**2 * k2**2)
    return trace, qq


def finite_remainder():
    """Exact d = 3 values (|q| = 1) of int d^3k1/(2pi)^3 [-1/(k1^2 k2^2 (k1+k2))] C, for the two
    contractions C (trace, qq) of dperp(k1) dperp(k2). Returns (trace, qq)."""
    s, t = sp.symbols("s t", real=True)
    k1 = (s + t) / 2
    k2 = (s - t) / 2
    measure = 2 * sp.pi * k1 * k2 / 2 / (2 * sp.pi) ** 3  # d^3k1 = 2 pi k1 k2 dk1 dk2, dk1 dk2 = ds dt/2
    base = -1 / (k1**2 * k2**2 * (k1 + k2))
    out = []
    for c in _contractions_d3(k1, k2):
        f = sp.factor(sp.together(base * c * measure))
        inner = sp.simplify(sp.integrate(sp.apart(f, t), (t, -1, 1)))
        out.append(sp.simplify(sp.integrate(inner, (s, 1, sp.oo))))
    return tuple(out)


def finite_remainder_numeric(dps=15):
    """The same two integrals by mpmath quadrature in spherical coordinates (independent check)."""
    import mpmath as mp

    mp.mp.dps = dps

    def integrand(k1, c, which):
        k2 = mp.sqrt(k1 * k1 + 1 - 2 * k1 * c)
        tr, qq = _contractions_d3(k1, k2)
        num = tr if which == 0 else qq
        return -num / (k1**2 * k2**2 * (k1 + k2)) * 2 * mp.pi * k1**2 / (2 * mp.pi) ** 3

    return tuple(mp.quad(lambda k, c: integrand(k, c, w), [0, 0.5, 1, 2, mp.inf], [-1, 0, 0.9, 1])
                 for w in (0, 1))


def standard_part():
    """int d^dk1/(2pi)^d dperp^{in}(k1) dperp^{im}(k2) / (k1^3 k2^2), dim reg, normalized by
    (4pi)^eps Gamma(1+eps), q^(-2 eps) -> exp(-2 eps lnq), to O(eps^0). Returns the coefficients
    (J_delta, J_qq) of delta^{mn}/q^2 and q^m q^n/q^4 (d-dimensional tensor decomposition)."""
    x1, x2 = sp.symbols("x1 x2", positive=True)  # x1 = k1^2, x2 = k2^2, |q| = 1
    k1k2 = (1 - x1 - x2) / 2
    qk1 = (1 + x1 - x2) / 2
    qk2 = (1 - x1 + x2) / 2
    num_tr = (d - 2) + k1k2**2 / (x1 * x2)
    num_qq = 1 - qk1**2 / x1 - qk2**2 / x2 + qk1 * qk2 * k1k2 / (x1 * x2)
    norm = (4 * sp.pi) ** eps * sp.gamma(1 + eps)

    def integral(num):
        expr = sp.expand(num / (x1 * sp.sqrt(x1) * x2))
        total = sp.Integer(0)
        for term in sp.Add.make_args(expr):
            coeff, rest = term.as_independent(x1, x2)
            powers = rest.as_powers_dict()
            a = -2 * powers.get(x1, 0)  # k1^(-a)
            b = -2 * powers.get(x2, 0)  # k2^(-b)
            total += coeff * me.f_d(a, b, d)
        # expand each contraction first (expanding after the solve is far slower); the order-eps
        # terms are kept although 1/(d-1) below has no pole, so order eps^0 would suffice
        return sp.series(total * sp.exp(-2 * eps * lnq) / norm, eps, 0, 2).removeO()

    jd, jq = sp.symbols("jd jq")
    sol = sp.solve([d * jd + jq - integral(num_tr), jd + jq - integral(num_qq)], [jd, jq])
    return tuple(sp.series(sp.expand(sol[x]), eps, 0, 1).removeO() for x in (jd, jq))


def reduced_e43_coefficients():
    """Coefficients (units alpha^3/m^3) of [p1^m,[-Z/r1,p1^n]] delta^{mn}/q^2 and q^m q^n/q^4 from
    PYP20's reduced E_4,3 integral: -(e^4/4) I^{mn} with e^4 = 16 pi^2 alpha^2, I = 2 J + F."""
    tr, qq = finite_remainder()
    f_delta = (tr - qq) / 2  # d = 3: trace = 3 F_d + F_q, qq = F_d + F_q
    f_qq = qq - f_delta
    j_delta, j_qq = standard_part()
    res = {}
    for key, j, f in (("delta", j_delta, f_delta), ("qq", j_qq, f_qq)):
        res[key] = sp.expand(sp.expand_log(-4 * sp.pi**2 * (2 * j + f), force=True))
    return res, (tr, qq)


def main(path=None):
    path = path or os.path.join(HERE, "seagull_integrals_output.txt")
    lines = []
    out = lines.append
    out("X1 step 3 groundwork: integrals with the seagull denominator 1/(k1+k2) (exploratory, D-001).")
    out("Technique check on PYP20's reduced E_4,3 (arXiv:2004.12728v2 lines 954-961); NOT the derivation.")
    out("")
    out(f"split identity residual: {split_identity_residual()}")
    res, (tr, qq) = reduced_e43_coefficients()
    out(f"finite remainder, |q| = 1, d = 3: trace = {tr}, qq = {qq}")
    out("")
    out("Coefficients of [p1^m,[-Z/r1,p1^n]] (units alpha^3/m^3), lnq = ln q:")
    for key, label in (("delta", "delta^{mn}/q^2"), ("qq", "q^m q^n/q^4")):
        out(f"  {label}: {res[key]}")
        out(f"    PYP20 lines 966-970: {PYP20_H43[key]}")
        out(f"    difference {sp.simplify(res[key] - PYP20_H43[key])}")
    contact = sp.expand(res["delta"] + res["qq"] / 3)
    out("")
    out(f"contact combination delta + qq/3: {contact}  (pole 8/(9 eps), the value section 5b requires)")
    text = "\n".join(lines) + "\n"
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(text, end="")
    return res


if __name__ == "__main__":
    main()
