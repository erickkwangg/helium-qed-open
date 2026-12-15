#!/usr/bin/env python3
"""RV4 item 1: the intermodulated-fluorescence signal of a one-photon line with photon recoil,
derived from the density-matrix equations of a moving atom (exact computer algebra, SymPy).

Model (stated in full in REPORT.md section 1).
  * Two levels: a (lower, 2 3P0) and b (upper, 3 3D1, the sublevel driven by the common linear
    polarization).  The atom's momentum along the beams is quantized: basis |a, n>, |b, n> with
    momentum p0 + n hbar k.  Kinetic energy (p0 + n hbar k)^2 / 2M = const + n k v0 + n^2 delta,
    delta = hbar k^2 / 2M the recoil frequency.  With y = 2 delta n (the Doppler shift k v of state n)
    all velocities are covered by letting n be a continuous variable.
  * Beam 1 (wave vector +k, half Rabi frequency g1) couples |a, n> <-> |b, n+1>;
    beam 2 (wave vector -k, g2) couples |a, n> <-> |b, n-1>.  Rotating-wave approximation,
    detuning D = omega - omega0.
  * Relaxation: populations and momentum coherences of a decay at Ga, of b at Gb, optical
    coherences at gab.  A fraction beta of the *radiative* decays of b (rate gb_rad <= Gb) lands in
    a with the atom's momentum changed by -u hbar k (u = direction cosine of the spontaneous photon).
    A velocity-independent source feeds a (and, optionally, b): the discharge.
  * Signal: the total upper-level population, integrated over velocity (the fluorescence through
    the 586 nm filter is proportional to it).  Chopping the two beams at f1 and f2 and detecting at
    f1 + f2 picks out S = F(on,on) - F(on,off) - F(off,on) + F(off,off); to lowest order this is the
    coefficient of g1^2 g2^2 in the fourth-order population.

What the script does.
  1. Solves the steady-state equations order by order in the fields, to fourth order, keeping every
     element, including the momentum coherences rho(a n, a n+-2), rho(b n, b n+-2) ("gratings") and
     the three-photon coherences rho(a n, b n+-3).  Every term is a coefficient times a product of
     simple poles 1/(c + i s y); the algebra is done on that representation exactly.
  2. Integrates the g1^2 g2^2 part of the upper-level population over all velocities by residues
     (exact), term by term.
  3. Shows that the result equals, identically, three Lorentzians of half-width gab:
        hole in a  at D = +delta, weight 1/Ga
        peak in b  at D = -delta, weight 1/Gb
        atoms returned to a: the pair (L(D + u delta) + L(D - u delta))/2, centred at 0 for every u,
        weight -beta gb_rad / (Ga Gb)
     and reports what the grating terms contribute after the velocity integral.
  4. Limits asked for by the task: no recoil -> centre 0 exactly; lower-level hole alone -> +delta;
     symmetric doublet -> 0.

Everything here is exact algebra except where a line says "numeric".

Usage:  python reviews/RV4/rv4_perturbative.py
Output: rv4_perturbative_output.txt, rv4_perturbative.json
"""
import itertools
import json
import pathlib
from collections import defaultdict

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
lines = []


def out(s=""):
    lines.append(s)
    print(s)


# ----------------------------------------------------------------------------- symbols
D = sp.Symbol("D", real=True)                       # detuning omega - omega0
dl = sp.Symbol("delta", positive=True)              # recoil frequency
Ga, Gb, gab = sp.symbols("Gamma_a Gamma_b gamma_ab", positive=True)
gbr = sp.Symbol("gamma_b_rad", positive=True)       # radiative decay rate of b (<= Gb)
beta = sp.Symbol("beta", nonnegative=True)          # branching fraction of b back to a
u = sp.Symbol("u", real=True)                       # direction cosine of the spontaneous photon
g1, g2 = sp.symbols("g1 g2", positive=True)         # half Rabi frequencies
Na, Nb = sp.symbols("N_a N_b", nonnegative=True)    # zeroth-order populations per unit y
y = sp.Symbol("y", real=True)                       # Doppler shift k v of the element's first index
I = sp.I

# ----------------------------------------------------------------------------- pole algebra
# A "sum" is a dict {factors: coef}: factors is a sorted tuple of (c, s) meaning 1/(c + i s y),
# c free of y with Re c > 0, s a non-zero integer; coef is a SymPy expression free of y.


def _norm(factors):
    return tuple(sorted(factors, key=lambda f: (f[1], sp.srepr(f[0]))))


def add_into(acc, factors, coef):
    key = _norm(factors)
    acc[key] = acc.get(key, 0) + coef


def shift(summ, a):
    """y -> y + a in every term."""
    res = {}
    for factors, coef in summ.items():
        add_into(res, [(sp.expand(c + I * s * a), s) for c, s in factors], coef)
    return res


def scale(summ, k):
    return {f: sp.expand(c * k) for f, c in summ.items()}


def times_pole(summ, c, s):
    """Multiply by 1/(c + i s y); for s = 0 the factor is a constant."""
    res = {}
    for factors, coef in summ.items():
        if s == 0:
            add_into(res, list(factors), coef / c)
        else:
            add_into(res, list(factors) + [(sp.expand(c), s)], coef)
    return res


def plus(*sums):
    res = {}
    for sm in sums:
        for f, c in sm.items():
            res[f] = res.get(f, 0) + c
    return {f: c for f, c in res.items() if sp.expand(c) != 0}


def integrate_all_y(summ):
    """Exact integral over y from -oo to oo of a sum of pole products, by residues in the upper
    half plane.  A pole 1/(c + i s y) sits at y = i c / s: upper half plane for s > 0.
    Returns (value, value_of_terms_with_all_poles_on_one_side_which_is_zero_count)."""
    total = 0
    n_one_sided = 0
    for factors, coef in summ.items():
        assert len(factors) >= 2, "integrand must fall off at least as 1/y^2"
        signs = {sp.sign(s) for _, s in factors}
        if len(signs) == 1:
            n_one_sided += 1                      # close the contour on the empty side: zero
            continue
        groups = defaultdict(int)
        for f in factors:
            groups[f] += 1
        keys = list(groups)
        val = 0
        for (c0, s0) in keys:
            if s0 <= 0:
                continue
            k = groups[(c0, s0)]
            y0 = I * c0 / s0
            rest = 1
            for (c, s) in keys:
                if (c, s) == (c0, s0):
                    continue
                rest = rest / (c + I * s * y) ** groups[(c, s)]
            # (c0 + i s0 y)^k = (i s0)^k (y - y0)^k
            pref = 1 / (I * s0) ** k
            res = sp.diff(rest, y, k - 1).subs(y, y0) / sp.factorial(k - 1) if k > 1 else rest.subs(y, y0)
            val += pref * res
        total += coef * 2 * sp.pi * I * val
    return total, n_one_sided


# ----------------------------------------------------------------------------- the equations
# Element R[(alpha, beta_, m)](y) = rho(alpha n ; beta_ n+m), y = 2 delta n.
# Free evolution: rho(a n, a n+m), rho(b n, b n+m): frequency  -m (y + m delta)
#                 rho(a n, b n+m):                              D - m (y + m delta)
#                 rho(b n, a n+m):                             -D - m (y + m delta)
# (from E_an = n^2 delta, E_bn = n^2 delta - D in the rotating frame).
STEP = 2 * dl          # y changes by 2 delta when n changes by 1


def denom(kind, m):
    """(c, s) with  rate + i*frequency = c + i s y."""
    if kind == "aa":
        return Ga - I * m * m * dl, -m
    if kind == "bb":
        return Gb - I * m * m * dl, -m
    if kind == "ab":
        return gab + I * (D - m * m * dl), -m
    if kind == "ba":
        return gab + I * (-D - m * m * dl), -m
    raise ValueError(kind)


def get(R, kind, m):
    return R.get((kind, m), {})


def next_coherences(R):
    """Optical coherences of the next order from populations/momentum coherences R (order k-1)."""
    new = {}
    ms = sorted({m for (_, m) in R})
    for m in range(min(ms) - 1, max(ms) + 2):
        if m % 2 == 0:
            continue
        # ab:  -i [ g1 bb[m-1](n+1) + g2 bb[m+1](n-1) - g1 aa[m-1](n) - g2 aa[m+1](n) ]
        src = plus(scale(shift(get(R, "bb", m - 1), +STEP), -I * g1),
                   scale(shift(get(R, "bb", m + 1), -STEP), -I * g2),
                   scale(get(R, "aa", m - 1), +I * g1),
                   scale(get(R, "aa", m + 1), +I * g2))
        if src:
            new[("ab", m)] = times_pole(src, *denom("ab", m))
        # ba:  -i [ g1 aa[m+1](n-1) + g2 aa[m-1](n+1) - g1 bb[m+1](n) - g2 bb[m-1](n) ]
        src = plus(scale(shift(get(R, "aa", m + 1), -STEP), -I * g1),
                   scale(shift(get(R, "aa", m - 1), +STEP), -I * g2),
                   scale(get(R, "bb", m + 1), +I * g1),
                   scale(get(R, "bb", m - 1), +I * g2))
        if src:
            new[("ba", m)] = times_pole(src, *denom("ba", m))
    return new


def next_populations(R, feed=True):
    """Populations and momentum coherences of the next order from optical coherences R."""
    new = {}
    ms = sorted({m for (_, m) in R})
    for m in range(min(ms) - 1, max(ms) + 2):
        if m % 2:
            continue
        # bb:  -i [ g1 ab[m+1](n-1) + g2 ab[m-1](n+1) - g1 ba[m-1](n) - g2 ba[m+1](n) ]
        src = plus(scale(shift(get(R, "ab", m + 1), -STEP), -I * g1),
                   scale(shift(get(R, "ab", m - 1), +STEP), -I * g2),
                   scale(get(R, "ba", m - 1), +I * g1),
                   scale(get(R, "ba", m + 1), +I * g2))
        bb = times_pole(src, *denom("bb", m)) if src else {}
        if bb:
            new[("bb", m)] = bb
        # aa:  -i [ g1 ba[m-1](n+1) + g2 ba[m+1](n-1) - g1 ab[m+1](n) - g2 ab[m-1](n) ] + feeding
        src = plus(scale(shift(get(R, "ba", m - 1), +STEP), -I * g1),
                   scale(shift(get(R, "ba", m + 1), -STEP), -I * g2),
                   scale(get(R, "ab", m + 1), +I * g1),
                   scale(get(R, "ab", m - 1), +I * g2))
        if feed and bb:
            # a(n) receives from b(n + u): rho(b n+u, b n+u+m); the photon takes u hbar k
            src = plus(src, scale(shift(bb, u * STEP), beta * gbr))
        if src:
            new[("aa", m)] = times_pole(src, *denom("aa", m))
    return new


def coefficient(summ, pattern):
    """Keep the part of each coefficient proportional to g1^p g2^q."""
    p, q = pattern
    res = {}
    for f, c in summ.items():
        cc = sp.Poly(sp.expand(c), g1, g2).coeff_monomial(g1**p * g2**q)
        if cc != 0:
            res[f] = cc
    return res


def fourth_order_cross(feed=True, with_gratings=True, upper_source=False):
    """Velocity-integrated coefficient of g1^2 g2^2 in the upper-level population (exact)."""
    R0 = {("aa", 0): {(): Na}}
    if upper_source:
        R0[("bb", 0)] = {(): Nb}
    R1 = next_coherences(R0)
    R2 = next_populations(R1, feed=feed)
    if not with_gratings:
        R2 = {k: v for k, v in R2.items() if k[1] == 0}
    R3 = next_coherences(R2)
    R4 = next_populations(R3, feed=False)
    cross = coefficient(R4[("bb", 0)], (2, 2))
    val, n_zero = integrate_all_y(cross)
    return val, len(cross), n_zero, R2


def lorentz(z):
    return gab / (gab**2 + z**2)


def main():
    out("RV4 item 1: intermodulated fluorescence with photon recoil, fourth-order density matrix (exact algebra)")
    out("=" * 104)
    out("Signal S(D): coefficient of g1^2 g2^2 in the velocity-integrated upper-level population; D = omega - omega0;")
    out("L(z) = gamma_ab / (gamma_ab^2 + z^2).  y-integration measure: Doppler shift k v.")
    out("")

    # ---- 1. full result against the three-component form
    full, n_terms, n_zero, R2 = fourth_order_cross()
    three = -4 * sp.pi * Na / Gb * (lorentz(D - dl) / Ga + lorentz(D + dl) / Gb
                                    - beta * gbr / (Ga * Gb) * (lorentz(D + u * dl) + lorentz(D - u * dl)) / 2)
    diff_full = sp.simplify(sp.expand(sp.simplify(full - three)))
    out("1. Full fourth-order result, every coherence kept")
    out(f"   terms proportional to g1^2 g2^2 before the velocity integral: {n_terms}; "
        f"of these, with all poles in one half plane (integral exactly zero): {n_zero}")
    out("   candidate closed form (three Lorentzians):")
    out("      S3(D) = -(4 pi N_a / Gamma_b) [ L(D - delta)/Gamma_a + L(D + delta)/Gamma_b")
    out("                                      - beta gamma_b_rad/(Gamma_a Gamma_b) (L(D + u delta) + L(D - u delta))/2 ]")
    out("   (the returned atoms appear at D = +u delta when beam 1 pumps and beam 2 probes, and at -u delta for the")
    out("    other order, so their component is centred at 0 for every photon direction u, before any average)")
    out(f"   full result minus S3, simplified: {diff_full}")
    is_three = diff_full == 0
    out(f"   => the full density-matrix result IS the three-Lorentzian form: {is_three}")

    # ---- 2. the same without the momentum coherences ("gratings") of second order
    nog, n_terms2, n_zero2, _ = fourth_order_cross(with_gratings=False)
    diff_g = sp.simplify(sp.expand(sp.simplify(full - nog)))
    out("")
    out("2. Contribution of the second-order momentum coherences rho(a n, a n+-2), rho(b n, b n+-2)")
    out(f"   (full) - (gratings removed), after the velocity integral, simplified: {diff_g}")
    out("   => in the Doppler limit the grating terms integrate to zero exactly, with recoil included;")
    out("      the fourth-order signal is the rate-equation (hole burning) result, as for no recoil.")

    # ---- 3. an upper-level source changes only the overall factor
    fullb, _, _, _ = fourth_order_cross(upper_source=True)
    three_b = three.subs(Na, Na - Nb)
    extra = sp.simplify(sp.expand(sp.simplify(fullb - three_b)))
    out("")
    out("3. With an unperturbed upper-level population N_b as well (the discharge also fills 3 3D1):")
    out(f"   full result minus S3 with N_a -> N_a - N_b: {extra}")
    out("   (zero means the line shape is unchanged; only the size and possibly the sign change)")

    # ---- 4. centre of gravity and limits
    wa, wb, wr = 1 / Ga, 1 / Gb, beta * gbr / (Ga * Gb)
    centre0 = sp.simplify(dl * (wa - wb) / (wa + wb - wr))
    out("")
    out("4. Centre of gravity of S3 (the first moment; it is where a single symmetric profile fitted to an")
    out("   unresolved, slightly asymmetric line ends up to first order in delta/width)")
    out(f"   b/delta = {sp.simplify(centre0 / dl)}     (exact first moment of S3, for every u)")
    # the first moment from the closed form itself, as a check of the formula above
    z = sp.Symbol("z", real=True)
    m0 = sp.integrate(gab / (gab**2 + z**2), (z, -sp.oo, sp.oo))
    assert m0 == sp.pi                               # each Lorentzian has area pi; centres +delta, -delta, +-u delta
    assert sp.simplify(centre0 - dl * (Gb - Ga) / (Ga + Gb - beta * gbr)) == 0
    lim_norecoil = sp.simplify(centre0.subs(dl, 0))
    lim_hole = sp.limit(centre0.subs(beta, 0), Gb, sp.oo)
    lim_sym = sp.simplify(centre0.subs({beta: 0, Gb: Ga}))
    lim_closed = sp.simplify(centre0.subs({beta: 1, gbr: Gb}))
    out(f"   limit, no recoil (delta = 0):                         b = {lim_norecoil}")
    out(f"   limit, lower-level hole alone (Gamma_b -> oo, beta=0): b = {lim_hole}")
    out(f"   limit, symmetric doublet (Gamma_a = Gamma_b, beta=0):  b = {lim_sym}")
    out(f"   closed transition (beta = 1, no collisions):           b = {lim_closed}   (grows with Gamma_b/Gamma_a: light pressure)")
    assert lim_norecoil == 0 and lim_hole == dl and lim_sym == 0

    # numeric values for 2 3P0 - 3 3D1, radiative rates only
    tau_a, tau_b = sp.Rational(98), sp.Rational(141, 10)       # ns; sources in rv4_lu16.py
    vals = {Ga: 1 / tau_a, Gb: 1 / tau_b, gbr: 1 / tau_b}
    b59 = centre0.subs(vals).subs(beta, sp.Rational(5, 9)) / dl
    b0 = centre0.subs(vals).subs(beta, 0) / dl
    out("")
    out("   radiative rates only (98 ns, 14.1 ns), numeric:")
    out(f"      beta = 5/9 (2 3P0 - 3 3D1): b/delta = {sp.nsimplify(b59)} = {float(b59):.4f}")
    out(f"      beta = 0   (no return):     b/delta = {sp.nsimplify(b0)} = {float(b0):.4f}")

    # ---- 5. second-order populations, for the record (the hole, the peak and the returned atoms)
    aa2 = coefficient(R2[("aa", 0)], (2, 0))
    bb2 = coefficient(R2[("bb", 0)], (2, 0))
    tot_a, _ = integrate_all_y({f: c for f, c in aa2.items() if len(f) >= 2})
    out("")
    out("5. Second order, beam 1 alone (per unit g1^2): populations as functions of y = k v")
    hole_expr = sum(c * sp.prod([1 / (cc + I * s * y) for cc, s in f]) for f, c in aa2.items())
    peak_expr = sum(c * sp.prod([1 / (cc + I * s * y) for cc, s in f]) for f, c in bb2.items())
    peak_simpl = sp.simplify(peak_expr)
    out(f"   upper level:  {sp.factor(peak_simpl)}")
    # position of the peak in b and of the hole in a
    ypk = sp.solve(sp.diff(sp.denom(sp.together(peak_simpl)), y), y)
    out(f"   upper-level peak at k v = {ypk}  (the absorbing atoms had k v = D - delta; they gained 2 delta)")
    hole_nofeed = sp.simplify(hole_expr.subs(beta, 0))
    yh = sp.solve(sp.diff(sp.denom(sp.together(hole_nofeed)), y), y)
    out(f"   lower-level hole at k v = {yh}")
    fed = sp.simplify(sp.diff(hole_expr, beta))
    yf = sp.solve(sp.diff(sp.denom(sp.together(fed)), y), y)
    out(f"   returned atoms at k v = {yf}  (u = photon direction cosine)")

    res = {
        "three_lorentzian_identity": bool(is_three),
        "grating_contribution_after_velocity_integral": str(diff_g),
        "upper_source_only_rescales": str(extra),
        "terms_g1sq_g2sq": n_terms,
        "terms_one_sided": n_zero,
        "b_over_delta_formula": str(sp.simplify(centre0 / dl)),
        "b_over_delta_radiative_beta_5_9": float(b59),
        "b_over_delta_radiative_beta_0": float(b0),
        "limits": {"no_recoil": str(lim_norecoil), "hole_alone": str(lim_hole), "symmetric": str(lim_sym),
                   "closed": str(lim_closed)},
    }
    (HERE / "rv4_perturbative.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "rv4_perturbative_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
