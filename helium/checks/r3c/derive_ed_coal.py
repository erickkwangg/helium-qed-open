"""R3c (blind checker), run 11: SymPy derivation of E_D's coalescence function (NOTES.md 5v). No E_D value is formed.

E_D's source is Q_D psi = -(3/2) P[r r] psi / r^5 (derive_de.py; r = r1 - r2, P the traceless part). For a triplet
psi = (r1 - r2) Phi(r1, r2, r), Phi symmetric, it grows like 1/r^2 where the electrons meet, with the angular factor
P[r^ r^] (R^ . r^) in the relative direction (R = (r1 + r2)/2). That factor holds l = 3 and l = 1 parts, and a constant
times an l-harmonic answers a 1/r^2 source (-lap_r gives l(l + 1)/r^2), so the response tends there to a direction-
dependent limit that the basis P[t_c] r1^a r2^b r^c (c >= 0) cannot form (NOTES.md 5u). The claim checked here:

    chi_D = (1/8) [ P[r r] psi / r^3  +  P[t_1 - t_2] (psi_1 - psi_2) / ((r1 + r2) r) ]

(t_1 - t_2 = r1 r1 - r2 r2 = R r + r R; psi_1, psi_2 the partials in the Hylleraas coordinates) satisfies

    T chi_D = (3/2) P[r r] psi / r^5 + O(1/r),   T = -(lap_1 + lap_2)/2,

so (E - H) chi_D = Q_D psi + O(1/r) (V chi_D is O(1/r), chi_D being bounded): what is left of the source grows only like
1/r, as E_C's whole source does (5e). The first term alone, with any factor (5u's lead had 1/4), leaves a 1/r^2 part:
the kinetic cross terms c1 f_1r, c2 f_2r and the channel couplings of derive_de.py are of the same order there.

Method (no hand algebra). chi_D in channel form, sum_c P[t_c] f_c with f_1 = y + z, f_2 = y - z, f_3 = -y,
y = c_y psi/r^3, z = c_z (psi_1 - psi_2)/((r1 + r2) r). Phi's partials are independent symbols p_ijk; derivatives in
(r1, r2, r) act by the chain rule. T acts by derive_de.py's channel identities (checked there in Cartesian form), with the
S-form kinetic operator of derive_pe.py's identity (0). The residual tensor sum_c P[t_c] e_c is built in the frame
r1 = (0, 0, A), r = eps (sin th, 0, cos th), r2 = r1 - r, approached along r2 = A - eps kappa (so cos th =
kappa + eps (1 - kappa^2)/(2A)), with kappa symbolic (every direction in the xz plane; the rest by rotation about r1) and
A = 1: the coefficient of p_ijk is homogeneous in the lengths, of degree i + j + k - 2 (T chi_D and the source are both
Phi/length^2), so its order in eps is the same for every A. The components 00, 11, 22 are rational in eps once
sin^2 th = 1 - cos^2 th; the 02 component is sin th times a rational function, and 01, 12 vanish. For every p_ijk the
coefficient of each component, times eps^2, must vanish as eps -> 0 (its lowest power of eps, numerator minus
denominator, must be positive). That is sufficient: the p_ijk are bounded near the coalescence. Controls: the claim with c_y = 1/4, c_z = 0 (5u's lead),
c_y = 1/8, c_z = 0, c_y = 1/8, c_z = 1/4, and no chi_D at all, each leave a 1/eps^2 part.
Run:  python helium/checks/r3c/derive_ed_coal.py      (prints each check and OK, or raises)
"""
import sympy as sp

S1, S2, S = sp.symbols("s1 s2 s", positive=True)
VARS = (S1, S2, S)
EPS = sp.Symbol("epsilon", positive=True)
KAPPA = sp.Symbol("kappa", real=True)
CLAIM = (sp.Rational(1, 8), sp.Rational(1, 8))


def p(i, j, k):
    return sp.Symbol(f"p{i}{j}{k}")


def _is_p(sym):
    n = sym.name
    return len(n) == 4 and n[0] == "p" and n[1:].isdigit()


def hd(expr, v):
    """Partial derivative in s1, s2 or s (v = 0, 1, 2), with Phi's partials p_ijk by the chain rule."""
    out = sp.diff(expr, VARS[v])
    for sym in expr.free_symbols:
        if isinstance(sym, sp.Symbol) and _is_p(sym):
            idx = [int(ch) for ch in sym.name[1:]]
            idx[v] += 1
            out += sp.diff(expr, sym) * p(*idx)
    return out


def t_s(f):
    """The S-form kinetic operator -(lap_1 + lap_2)/2 on f(r1, r2, r) (derive_pe.py, identity (0))."""
    f1, f2, fs = hd(f, 0), hd(f, 1), hd(f, 2)
    c1 = (S1 ** 2 - S2 ** 2 + S ** 2) / (2 * S1 * S)
    c2 = (S1 ** 2 - S2 ** 2 - S ** 2) / (2 * S2 * S)
    lap1 = hd(f1, 0) + 2 * f1 / S1 + hd(fs, 2) + 2 * fs / S + 2 * c1 * hd(f1, 2)
    lap2 = hd(f2, 1) + 2 * f2 / S2 + hd(fs, 2) + 2 * fs / S - 2 * c2 * hd(f2, 2)
    return -(lap1 + lap2) / 2


def kinetic_image(f):
    """Channels of T (sum_c P[t_c] f_c), by derive_de.py: T(P[t_b] g) = sum_c P[t_c] K_bc g with H_S -> T_S."""
    d = {c: (hd(f[c], 0), hd(f[c], 1), hd(f[c], 2)) for c in (1, 2, 3)}
    img1 = t_s(f[1]) - 2 * d[1][0] / S1 - 2 * d[1][2] / S + 2 * d[3][2] / S
    img2 = t_s(f[2]) - 2 * d[2][1] / S2 - 2 * d[2][2] / S + 2 * d[3][2] / S
    img3 = d[1][2] / S + d[2][2] / S + t_s(f[3]) - d[3][0] / S1 - d[3][1] / S2 - 2 * d[3][2] / S
    return {1: img1, 2: img2, 3: img3}


def psi_parts():
    psi = (S1 - S2) * p(0, 0, 0)
    return psi, hd(psi, 0), hd(psi, 1)


def chi_channels(cy, cz):
    psi, psi1, psi2 = psi_parts()
    y = cy * psi / S ** 3
    z = cz * (psi1 - psi2) / ((S1 + S2) * S)
    return {1: y + z, 2: y - z, 3: -y}


def residual_channels(cy, cz):
    """e_c of T chi - (3/2) P[r r] psi/r^5, with P[r r] = P[t_1] + P[t_2] - P[t_3]."""
    psi = psi_parts()[0]
    img = kinetic_image(chi_channels(cy, cz))
    src = sp.Rational(3, 2) * psi / S ** 5
    return {1: img[1] - src, 2: img[2] - src, 3: img[3] + src}


def frame(a=sp.Integer(1)):
    """Substitution and the traceless channel tensors (components 00, 11, 22, and 02 / sin th) in the frame (a a SymPy
    number: a Python int would turn a / 3 into a float)."""
    ct = KAPPA + EPS * (1 - KAPPA ** 2) / (2 * a)
    st2 = 1 - ct ** 2                      # sin^2 th
    sub = {S1: a, S2: a - EPS * KAPPA, S: EPS}
    # r1 = (0, 0, a), r2 = (-eps st, 0, a - eps ct); x components carry st
    r2z = a - EPS * ct
    tr1, tr2, tr3 = a ** 2, (a - EPS * KAPPA) ** 2, 2 * a * r2z
    comps = {
        "00": {1: -tr1 / 3, 2: EPS ** 2 * st2 - tr2 / 3, 3: -tr3 / 3},
        "11": {1: -tr1 / 3, 2: -tr2 / 3, 3: -tr3 / 3},
        "22": {1: a ** 2 - tr1 / 3, 2: r2z ** 2 - tr2 / 3, 3: 2 * a * r2z - tr3 / 3},
        "02/st": {1: sp.Integer(0), 2: -EPS * r2z, 3: -EPS * a},
    }
    return sub, comps


def eps_order(expr):
    """Lowest power of eps in a rational function of eps (numerator minus denominator); 99 for zero."""
    num, den = sp.fraction(sp.together(expr))
    num, den = sp.expand(num), sp.expand(den)
    if num == 0:
        return 99
    return min(m[0] for m in sp.Poly(num, EPS).monoms()) - min(m[0] for m in sp.Poly(den, EPS).monoms())


def leading_orders(cy, cz):
    """For each component and each p_ijk: the lowest power of eps in eps^2 * coefficient. The claim needs all > 0."""
    return orders_of(residual_channels(cy, cz))


def orders_of(e):
    """For channels e_c (in s1, s2, s and the p_ijk), each component and each p_ijk: the lowest power of eps in
    eps^2 * coefficient (99 for zero)."""
    sub, comps = frame()
    syms = sorted({s for c in e for s in e[c].free_symbols if _is_p(s)}, key=lambda s: s.name)
    co = {}
    for c in (1, 2, 3):
        ex = sp.expand(e[c])
        for sym in syms:
            co[(c, sym)] = ex.coeff(sym).subs(sub)
    out = {}
    for name, tens in comps.items():
        for sym in syms:
            out[(name, sym.name)] = eps_order(EPS ** 2 * sum(tens[c] * co[(c, sym)] for c in (1, 2, 3)))
    return out


def check_claim(cy=CLAIM[0], cz=CLAIM[1]):
    orders = leading_orders(cy, cz)
    bad = {k: v for k, v in orders.items() if v <= 0}
    if bad:
        raise AssertionError(f"chi_D with c_y = {cy}, c_z = {cz} leaves a 1/r^2 part: {sorted(bad.items())}")
    print(f"chi_D (c_y = {cy}, c_z = {cz}): every coefficient of the residual is O(1/r): OK "
          f"({len(orders)} coefficients, lowest order of eps^2 x coefficient = {min(orders.values())})")
    return orders


def check_controls():
    for cy, cz in ((sp.Rational(1, 4), 0), (sp.Rational(1, 8), 0), (sp.Rational(1, 8), sp.Rational(1, 4)), (0, 0)):
        orders = leading_orders(cy, cz)
        if min(orders.values()) > 0:
            raise AssertionError(f"control c_y = {cy}, c_z = {cz} was not rejected")
        print(f"control c_y = {cy}, c_z = {cz}: leaves a 1/r^2 part, as it must: OK")


def power_orders(n, cy=CLAIM[0], cz=CLAIM[1]):
    """orders_of for T(r^n chi_D), with no source (run 12, NOTES.md 5y)."""
    f = chi_channels(cy, cz)
    return orders_of(kinetic_image({c: S ** n * f[c] for c in f}))


def check_damping(nmax=3):
    """Run 12 (NOTES.md 5y): a damping factor g(r) of r alone, analytic at r = 0 with g(0) = 1 (as (1 + gamma r)^-k), keeps
    the claim. T is linear, so with g = 1 + sum_n g_n r^n, T(g chi_D) - src = (T chi_D - src) + sum_n g_n T(r^n chi_D); and
    (V - E) g chi_D is O(1/r) as before (g is bounded). Checked: T(r^n chi_D) is O(r^(n - 2)) for n = 1, 2, 3 (eps^2 times
    every coefficient has order >= n), so every term with n >= 1 is O(1/r) or smaller. The terms beyond n = 3 follow the same
    power count (r^n lowers the order of T by at most two powers of r); that step is not checked here. Control: n = 0,
    T chi_D alone, which carries the source's 1/r^2 part (order 0)."""
    for n in range(1, nmax + 1):
        o = power_orders(n)
        if min(o.values()) < n:
            raise AssertionError(f"T(r^{n} chi_D) is larger than r^{n - 2}: {sorted((k, v) for k, v in o.items() if v < n)}")
        print(f"T(r^{n} chi_D) = O(r^{n - 2}): OK (lowest order of eps^2 x coefficient = {min(o.values())})")
    o0 = power_orders(0)
    if min(o0.values()) != 0:
        raise AssertionError("control: T chi_D should carry a 1/r^2 part")
    print("control n = 0: T chi_D carries a 1/r^2 part, as it must: OK")


def main():
    check_claim()
    check_controls()
    check_damping()


if __name__ == "__main__":
    main()
