#!/usr/bin/env python3
"""W3b item 1, first step (run 3, 2026-12-29, exploratory; deviation D-007): the B/sqrt(k) term that the LABEL
pieces of E_L3's response carry from where the two electrons meet, derived in SymPy. NOTES.md 41l had it as a
judgment from counting degrees; this script is the derivation. B_ee itself is compared with no published number
(none exists that I know of), and no table of E_L3's label pieces exists yet: THE CONSTANT IS DERIVED BUT NOT
TESTED ON ROWS. The recipe is tested on a known case (below): at a nucleus it gives YPP18's published B_3.

CORRECTION (run 4, 2026-12-29; el3_m1_form.py, NOTES.md 42): the "label-cross part" written below has two of its
three channels. The third, the magnetic-dipole one, (k/2) <m_1|(X + k)^-1|m_1> with m_1 = -(r_1 x r_2) psi/r^3,
carries -B_ee/sqrt(k). So B_ee is the constant of the two channels treated here, and the label-cross part of E_L3
as a whole has NO B/sqrt(k) term from where the electrons meet; the paragraph "WHAT IT MEANS FOR ITEM 1" and the
last sentence of part d of `derive`'s output do not hold. The code and its stored outputs are unchanged.

    python helium/w3/el3_tail_form.py derive            (about 10 s)
    python helium/w3/el3_tail_form.py number            (our own radial moment for 2^3S; an estimate)
    python helium/w3/el3_tail_form.py analog            (a numerical test of the recipe on one electron)

WHAT IS DERIVED. E_L3's response is (el3_pl3.py, el3_a3.py; YPP18 = arXiv:1808.00806v3, label `eq:PL3c`)
    kPt(k) = (k/10) [3 <S|G|S> - 2 <u|G|v>],   G = 1/(E - H - k) = -(X + k)^-1,   X = H - E,
with S = sum_a S_a, u = sum_a u_a, v = sum_a v_a over the electrons a = 1, 2 (el3_a3.py's docstring):
    S_a^ij = [-d_a^i d_a^j psi - r_a^j (d_a^i V) psi]^(2),      v_a^j = -(d_a^j V) psi,
    u_a^j  = -5 d_a^j psi - 3 (r_a.d_a) d_a^j psi + r_a^j lap_a psi - 2 r_a^2 (d_a^j V) psi + r_a^j (r_a.d_a V) psi.
Label-cross part (the photon leaves one electron and is absorbed by the other), label-direct part the rest:
    kPt_cross(k) = (k/10) [6 <S_1|G|S_2> - 2 (<u_1|G|v_2> + <u_2|G|v_1>)].
Where the electrons meet (r = r_1 - r_2 -> 0 at a fixed pair position b = (r_1 + r_2)/2) a triplet state is
psi -> a(b).r, and V = 1/r + (smooth). Each label source then has a part of degree -1 in r (`leading_forms`):
    S_1 -> +s,  S_2 -> -s,   s^ij = [r^i b^j]^(2) (a.r)/r^3;
    u_1 -> +U,  u_2 -> -U,   U^j = (2 b^2 r^j - b^j (b.r)) (a.r)/r^3;
    v_1 -> +w,  v_2 -> -w,   w^j = r^j (a.r)/r^3.
In the sums over a these parts cancel, so the whole response has no such term (YPP18's B_3 has the nuclei only).
For two functions f, g with parts of degree -1 the closure <f|g> exists but <f|X g> does not, and
    <f|(X + k)^-1|g> = <f|g>/k - (1/k) <f| X (X + k)^-1 |g>,
    <f| X (X + k)^-1 |g>  ->  int d^3b int d^3q/(2 pi)^3  F[f] F[g] q^2/(q^2 + k)  =  c(f, g)/sqrt(k),
with the free resolvent of the relative motion (reduced mass 1/2: X -> q^2), F the Fourier transform in r of the
leading forms (degree -2 in q: F[r (a.r)/r^3] = 4 pi (1 - 2 qhat qhat) a/q^2, el2_tail_form.py), so
    k <f|G|g> = -<f|g> + c(f, g)/sqrt(k) + ...,
    c(f, g) = (1/(2 pi)^3) (pi/2) int d^3b int dOmega_q [q^4 F[f] F[g]].
Then, from where the electrons meet,
    kPt_cross(k) = A_cross + B_ee/sqrt(k) + ...,      B_ee = (1/10) [-6 c(s, s) + 4 c(U, w)],
and kPt_direct carries -B_ee/sqrt(k) beside the nuclei's term. `derive` computes B_ee as a quadratic form in a
and b, and for an S state (a parallel to b) as a multiple of
    Q_6T(b^2) = 4 pi int d^3b b^2 |a(b)|^2        (Q_6T itself is 4 pi int d^3b |a|^2; PYP21 = arXiv:2103.01037 C4a).

WHAT IT MEANS FOR ITEM 1. E_L3 = (2/3 pi) lim_K { int_0^K kPt dk - [A K + 2 B sqrt(K) + ...] }: the finite part of
the label-cross piece exists only after 2 B_ee sqrt(K) is subtracted for that piece (and whatever logarithm
follows it, not derived here). Reviewer RV5's model has no such term.

KNOWN CASE (`known_case_nuclei`): the same recipe where one electron meets the nucleus gives YPP18's published
B_3 = 2 sqrt(2) Z^2 (2 Q_1) exactly (8 sqrt(2) Z^5 for a hydrogen-like 1s state). That tests the recipe; the
leading forms where the electrons meet are checked on the model of the coalescence (`leading_forms`).

NUMERICAL TEST ON ONE ELECTRON (`analog`, about 6 s): for a hydrogen-like p state psi = (a.r) h(r) and the source
w = -(grad V) psi = -Z r (a.r) h/r^3 on both sides (the lead form of every label source where the electrons meet),
the recipe with m = 1/2 predicts sqrt(k) [<w|w> - k <w|(X + k)^-1|w>] -> 2 sqrt(2) pi Z^2 |a|^2; the radial solver of
el2_tail_hydrogen.py finds it to 0.0003 % (2p, Z = 1), 0.001 % (2p, Z = 2) and 0.0003 % (3p), by free fits to k = 1e7.

NOT DONE HERE: (i) no test on rows (none exist); (ii) the terms after B_ee/sqrt(k); (iii) the nuclei's part of the label-cross piece
(by the same counting it starts at (C ln k + D)/k: one source is of degree -1 at a nucleus, the other is smooth
there apart from the cusp; a judgment, not derived); (iv) the general state (2^3P needs both structures of the
quadratic form; printed).
I worked the coefficient out in reasoning before the script ran ((4/15) Q_6T(b^2) for an S state); the script is
the record and reproduces it.
"""
import argparse
import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import el2_tail_form as tf  # noqa: E402

x, y, z = tf.x, tf.y, tf.z
XS = tf.XS
AV = tf.AV
RV = tf.RV
b1, b2, b3 = sp.symbols("b1 b2 b3", real=True)
BV = sp.Matrix([b1, b2, b3])
RHO = sp.Symbol("rho", positive=True)          # |r| as a symbol of its own, with d rho/d x_i = x_i/rho
T = sp.Symbol("t", positive=True)


def d(f, i):
    return sp.diff(f, XS[i]) + XS[i] / RHO * sp.diff(f, RHO)


def back(expr):
    """rho -> sqrt(x^2 + y^2 + z^2), simplified."""
    return sp.simplify(expr.subs(RHO, tf.R))


def sym_traceless(M):
    return (M + M.T) / 2 - M.trace() * sp.eye(3) / 3


def label_sources(psi, V, pos, sgn):
    """(S, u, v) of one electron at the position `pos` whose gradient is sgn x d (d: the derivative in x, y, z);
    el3_a3.py's `pieces`, one electron's term."""
    hess = sp.Matrix(3, 3, lambda i, j: d(d(psi, i), j))                 # d_a^i d_a^j: the sign squares away
    dpsi = [sgn * d(psi, i) for i in range(3)]
    dV = [sgn * d(V, i) for i in range(3)]
    M = sp.Matrix(3, 3, lambda i, j: -hess[i, j] - dV[i] * pos[j] * psi)
    r2 = (pos.T * pos)[0]
    pos_dV = sum(pos[m] * dV[m] for m in range(3))
    u = sp.Matrix([-5 * dpsi[j] - 3 * sum(pos[m] * hess[m, j] for m in range(3)) + pos[j] * hess.trace()
                   - 2 * r2 * dV[j] * psi + pos[j] * pos_dV * psi for j in range(3)])
    v = sp.Matrix([-dV[j] * psi for j in range(3)])
    return sym_traceless(M), u, v


def model_sources():
    """The label sources {1: (S, u, v), 2: ...} on the model of the coalescence: psi = (a.r)(1 + r/4) with a
    constant a (the p-wave cusp of two electrons), V = 1/r, r_1 = b + r/2, r_2 = b - r/2, d_1 = d, d_2 = -d."""
    ar = (AV.T * RV)[0]
    psi = ar * (1 + RHO / 4)
    V = 1 / RHO
    return {lab: label_sources(psi, V, BV + sgn * RV / 2, sgn) for lab, sgn in ((1, 1), (2, -1))}


def lead_forms():
    """(s, U, w) of the docstring, in x, y, z and rho."""
    ar = (AV.T * RV)[0]
    bsq = (BV.T * BV)[0]
    s = sym_traceless(RV * BV.T) * ar / RHO**3
    U = (2 * bsq * RV - BV * (BV.T * RV)[0]) * ar / RHO**3
    w = RV * ar / RHO**3
    return s, U, w


def degree_parts(expr, upto=-1):
    """The parts of degree -3, ..., upto of an expression in x, y, z, rho (a sum of monomials over a power of rho),
    and whether nothing more singular than degree -3 is present."""
    scaled = sp.expand(sp.expand(expr).subs({x: T * x, y: T * y, z: T * z, RHO: T * RHO}, simultaneous=True) * T**3)
    clean = not sp.together(scaled).as_numer_denom()[1].has(T)
    return [back(scaled.coeff(T, n)) for n in range(upto + 4)], clean


def leading_forms():
    """Each label source minus (sign) x (lead form): no part of degree -3, -2 or -1."""
    s, U, w = lead_forms()
    out = {}
    for lab, (S, u, v) in model_sources().items():
        sgn = 1 if lab == 1 else -1
        for name, full, lead in (("S", S, s), ("u", u, U), ("v", v, w)):
            ok, nonzero = True, False
            for e, l in zip(full, lead):
                parts, clean = degree_parts(e - sgn * l)
                ok = ok and clean and all(p == 0 for p in parts)
                lead_parts, _ = degree_parts(l)
                nonzero = nonzero or lead_parts[2] != 0
            out[f"{name}_{lab} - ({'+' if sgn > 0 else '-'}lead) has no part of degree -1 or below"] = bool(ok)
            out[f"{name}_{lab}: the lead form is of degree -1 and not zero"] = bool(nonzero)
    return out


def coefficients():
    """c(s, s) and c(U, w) per unit volume of b, as polynomials in a and b; B_ee's density; its two structures."""
    _, ft, _ = tf.transforms()                         # F[r (a.r)/r^3] q^2 = 4 pi (1 - 2 qhat qhat) a
    pref = 1 / (2 * sp.pi)**3
    rad = sp.simplify(tf.radial(1) * sp.sqrt(tf.KK))   # int_0^oo dq/(q^2 + k) = (pi/2)/sqrt(k)
    bsq = (BV.T * BV)[0]
    asq = (AV.T * AV)[0]
    ab = (AV.T * BV)[0]
    s = sym_traceless(ft * BV.T)
    U = 2 * bsq * ft - BV * (BV.T * ft)[0]
    c_ss = sp.expand(pref * tf.sphere(sum(s[i, j]**2 for i in range(3) for j in range(3))) * rad)
    c_uw = sp.expand(pref * tf.sphere((U.T * ft)[0]) * rad)
    dens = sp.expand((-6 * c_ss + 4 * c_uw) / 10)
    al, be = sp.symbols("alpha beta")
    forms = {}
    for name, expr in (("c(s, s)", c_ss), ("c(U, w)", c_uw), ("B_ee density", dens)):
        # alpha a^2 b^2 + beta (a.b)^2: read alpha and beta from two monomials, then check every monomial
        poly = sp.Poly(expr, a1, a2, a3, b1, b2, b3)
        alpha = poly.coeff_monomial(a1**2 * b2**2)
        beta = poly.coeff_monomial(a1**2 * b1**2) - alpha
        same = sp.expand(expr - (alpha * asq * bsq + beta * ab**2)) == 0
        forms[name] = (sp.nsimplify(alpha), sp.nsimplify(beta), bool(same))
    return {"radial integral times sqrt(k)": rad, "forms": forms}


a1, a2, a3 = tf.a1, tf.a2, tf.a3
_CACHE = {}


def cached_coefficients():
    if "c" not in _CACHE:
        _CACHE["c"] = coefficients()
    return _CACHE["c"]


def s_state_factor():
    """B_ee = factor x Q_6T(b^2) for an S state (a parallel to b: (a.b)^2 = a^2 b^2), Q_6T(b^2) = 4 pi int b^2 |a|^2."""
    alpha, beta, _ = cached_coefficients()["forms"]["B_ee density"]
    return sp.nsimplify((alpha + beta) / (4 * sp.pi))


ZS, PSI0 = sp.symbols("Z psi0", positive=True)


def known_case_nuclei():
    """KNOWN CASE. The same recipe where ONE electron meets the nucleus: mass 1, so X -> q^2/2 and the radial
    integral is int_0^oo dq (1/2)/(q^2/2 + k) = pi/(2 sqrt(2 k)); psi -> psi0 (1 - Z r), V = -Z/r. Leading forms:
    S -> 2 Z psi0 [dd r]^(2) (degree -1),  u -> 2 Z psi0 d r (degree 0),  v -> Z psi0 d(1/r) (degree -2): the pairs
    (S, S) and (u, v) have total degree -2, as where the electrons meet. Transforms from F[r] = -8 pi/q^4,
    F[1/r] = 4 pi/q^2, d_j -> i q_j. The recipe gives B_3 per nucleus-electron pair, (1/10)[3 c(S, S) - 2 c(u, v)];
    the published one is YPP18's B_3 = 2 sqrt(2) Z^2 (2 Q_1) (arXiv:1808.00806v3, bethe_rel_v4.tex line 1084, as
    read by el3_d3.py; Q_1 = <4 pi delta^3(r_1)>), which is 8 sqrt(2) pi Z^2 psi0^2 per pair, and 8 sqrt(2) Z^5
    for a hydrogen-like 1s state (psi0^2 = Z^3/pi)."""
    psi = PSI0 * (1 - ZS * RHO)
    S, u, v = label_sources(psi, -ZS / RHO, RV, 1)
    lead_S = 2 * ZS * PSI0 * sym_traceless(sp.Matrix(3, 3, lambda i, j: d(d(RHO, i), j)))
    lead_u = 2 * ZS * PSI0 * sp.Matrix([d(RHO, j) for j in range(3)])
    lead_v = ZS * PSI0 * sp.Matrix([d(1 / RHO, j) for j in range(3)])
    checks = {}
    for name, full, lead, upto in (("S", S, lead_S, -1), ("u", u, lead_u, 0), ("v", v, lead_v, -2)):
        ok = True
        for e, l in zip(full, lead):
            parts, clean = degree_parts(e - l, upto)
            ok = ok and clean and all(part == 0 for part in parts)
        checks[f"nucleus: {name} - lead has no part of degree {upto} or below"] = bool(ok)
    qh = tf.QH
    f_S = 2 * ZS * PSI0 * sym_traceless(8 * sp.pi * qh * qh.T)             # F[dd r] q^2 = (i q)(i q)(-8 pi/q^4) q^2
    f_u = 2 * ZS * PSI0 * (-8 * sp.pi * sp.I) * qh                         # F[d r] q^3
    f_v = ZS * PSI0 * (4 * sp.pi * sp.I) * qh                              # F[d (1/r)] q
    pref = 1 / (2 * sp.pi)**3
    rad = sp.simplify(sp.Rational(1, 2) * tf.radial(sp.Rational(1, 2)) * sp.sqrt(tf.KK))
    c_ss = pref * tf.sphere(sum(f_S[i, j]**2 for i in range(3) for j in range(3))) * rad
    c_uv = pref * tf.sphere(sp.expand((f_u.conjugate().T * f_v)[0])) * rad
    b3 = sp.simplify((3 * c_ss - 2 * c_uv) / 10)
    published = 8 * sp.sqrt(2) * sp.pi * ZS**2 * PSI0**2
    checks["nucleus: the recipe's B_3 per pair equals YPP18's, 8 sqrt(2) pi Z^2 psi0^2"] = sp.simplify(b3 - published) == 0
    return {"checks": checks, "radial integral times sqrt(k)": rad, "c(S, S)": sp.simplify(c_ss), "c(u, v)": sp.simplify(c_uv),
            "B_3 per pair": b3, "B_3 of a hydrogen-like 1s state": sp.simplify(b3.subs(PSI0, sp.sqrt(ZS**3 / sp.pi)))}


ANALOG_KS = (1e2, 1e3, 1e4, 1e5, 1e6, 1e7)
ANALOG_TRIPLES = ((1e2, 1e3, 1e4), (1e3, 1e4, 1e5), (1e4, 1e5, 1e6), (1e5, 1e6, 1e7))


def analog_prediction():
    """The recipe for ONE electron (m = 1/2) and the source w = -(grad V) psi = -Z r (a.r) h/r^3 of a hydrogen-like
    p state psi = (a.r) h(r), h(0) = 1, on both sides: sqrt(k) [<w|w> - k <w|(X + k)^-1|w>] -> c(w, w) per |a|^2.
    The lead form r (a.r)/r^3 is the one of every label source where the electrons meet (s, U and w above)."""
    _, ft, _ = tf.transforms()
    pref = 1 / (2 * sp.pi)**3
    rad = sp.simplify(sp.Rational(1, 2) * tf.radial(sp.Rational(1, 2)) * sp.sqrt(tf.KK))
    c = sp.simplify(pref * tf.sphere(sp.expand((ft.T * ft)[0])) * rad / (AV.T * AV)[0])
    return c * ZS**2


def one_electron_analog(ks=ANALOG_KS, Z=1.0, n=40000, state="2p"):
    """NUMERICAL TEST of the recipe on a hydrogen-like p state (el2_tail_hydrogen.py's radial solver: second-order
    finite differences on a logarithmic grid, s and d channels): y(k) = sqrt(k) [<w|w> - k <w|(X + k)^-1|w>]/N^2
    with w = X grad psi = -(grad V) psi, against `analog_prediction`. The closure <w|w> is exact (SymPy). An
    ESTIMATE in floating point; the grid error is read from halving the grid."""
    import math
    import numpy as np
    import el2_tail_hydrogen as th
    ch = th.channels("p3", state)
    energy = float(th.STATES[state][1].subs(th.Zs, Z))
    rmax = 80.0 if state == "2p" else 160.0
    num = lambda e: sp.lambdify(th.r, e.subs(th.Zs, Z), "numpy")                        # noqa: E731
    angs = ((0, 4 * sp.pi), (2, 8 * sp.pi / 9))
    closure = float(sum(ang * sp.integrate(sp.simplify(th.r**2 * ch["xg"][l // 2]**2), (th.r, 0, sp.oo))
                        for l, ang in angs).subs(th.Zs, Z))
    ys = []
    for k in ks:
        w_k = 0.0
        for l, ang in angs:
            src = num(ch["xg"][l // 2])
            rr, u, hh = th.solve_channel(l, src, k, Z, n, rmax=rmax, energy=energy)
            integrand = rr**3 * src(rr) * u                                             # r^2 dr = r^3 dt
            w_k += float(ang) * float(np.sum(integrand) - 0.5 * (integrand[0] + integrand[-1])) * hh
        ys.append(math.sqrt(k) * (closure - k * w_k))
    return closure, ys


def analog(args):
    pred_form = analog_prediction()
    lines = ["W3b item 1, first step: a numerical test of the recipe on one electron (ESTIMATES; floating point)", "",
             f"  predicted limit of y(k) = sqrt(k) [<w|w> - k <w|(X + k)^-1|w>]/N^2:  {pred_form}", ""]
    record = {"prediction": str(pred_form), "states": {}}
    ok = True
    for state, Z in (("2p", 1.0), ("2p", 2.0), ("3p", 1.0)):
        pred = float(pred_form.subs(ZS, Z))
        closure, ys = one_electron_analog(Z=Z, state=state)
        _, ys_half = one_electron_analog(Z=Z, state=state, n=20000)
        grid = max(abs(a - b) for a, b in zip(ys, ys_half))
        fits = [tf.free_fit(tr, [ys[ANALOG_KS.index(k)] for k in tr])[0] for tr in ANALOG_TRIPLES]
        lines += [f"  state {state}, Z = {Z:g}:  <w|w>/N^2 = {closure:.9f};  predicted limit {pred:.6f}",
                  "    k:    " + "  ".join(f"{k:9.0e}" for k in ANALOG_KS),
                  "    y(k): " + "  ".join(f"{v:9.5f}" for v in ys),
                  f"    largest change of y when the grid is halved (40000 -> 20000 points): {grid:.1e}",
                  "    free fits y = E + (C ln k + D)/sqrt(k) on three points: " + "  ".join(f"{e:.5f}" for e in fits),
                  "    against the prediction: " + "  ".join(f"{100 * (e / pred - 1):+.3f} %" for e in fits), ""]
        record["states"][f"{state}, Z = {Z:g}"] = {"closure": closure, "predicted": pred, "ks": list(ANALOG_KS), "y": ys,
                                                   "grid": grid, "fits": fits}
        ok = ok and abs(fits[-1] / pred - 1) < 2e-3
    lines.append(f"the last free fit of each state is within 0.2 % of the prediction: {ok}")
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        record["ok"] = bool(ok)
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n")
    return 0 if ok else 1


def derive(args):
    lines = ["W3b item 1, first step: the B/sqrt(k) term of E_L3's label pieces from where the electrons meet (SymPy)", ""]
    checks = leading_forms()
    lines.append("a. the leading forms of the label sources on the model of the coalescence")
    for name, ok in checks.items():
        lines.append(f"   {'OK  ' if ok else 'FAIL'} {name}")
    c = cached_coefficients()
    lines += ["", f"b. the radial integral: sqrt(k) int_0^oo dq/(q^2 + k) = {c['radial integral times sqrt(k)']}", "",
              "c. the coefficients per unit volume of b, as  alpha a^2 b^2 + beta (a.b)^2"]
    for name, (alpha, beta, same) in c["forms"].items():
        lines.append(f"   {name:13s}: alpha = {alpha},  beta = {beta}    {'OK  ' if same else 'FAIL'} (every monomial)")
    f = s_state_factor()
    alpha, beta, _ = c["forms"]["B_ee density"]
    lines += ["", "d. the result",
              "   kPt_cross(k) = A_cross + B_ee/sqrt(k) + ...,   kPt_direct(k) carries -B_ee/sqrt(k) beside the nuclei's term;",
              f"   B_ee = int d^3b [({alpha}) a^2 b^2 + ({beta}) (a.b)^2]",
              f"   S state (a parallel to b):  B_ee = ({f}) Q_6T(b^2),   Q_6T(b^2) = 4 pi int d^3b b^2 |a(b)|^2.",
              "   Derived, not tested on rows (none exist). B_ee itself is compared with no published number."]
    kc = known_case_nuclei()
    lines += ["", "e. known case: the same recipe where one electron meets the nucleus (mass 1; YPP18's B_3)"]
    for name, good in kc["checks"].items():
        lines.append(f"   {'OK  ' if good else 'FAIL'} {name}")
    lines += [f"   radial integral times sqrt(k) = {kc['radial integral times sqrt(k)']};  c(S, S) = {kc['c(S, S)']};  c(u, v) = {kc['c(u, v)']}",
              f"   B_3 per nucleus-electron pair = {kc['B_3 per pair']};  hydrogen-like 1s: {kc['B_3 of a hydrogen-like 1s state']}",
              "   This tests the recipe (the factor, the mass rule, the subtraction of the closure, the 3 and the -2, the",
              "   signs). It does not test the leading forms where the electrons meet (part a does, on the model)."]
    ok = all(checks.values()) and all(v[2] for v in c["forms"].values()) and all(kc["checks"].values())
    lines += ["", f"all checks pass: {ok}"]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        record = {"checks": checks, "radial": str(c["radial integral times sqrt(k)"]),
                  "forms": {k: {"alpha": str(v[0]), "beta": str(v[1]), "every monomial": v[2]} for k, v in c["forms"].items()},
                  "S state: B_ee / Q_6T(b^2)": str(f), "all checks pass": bool(ok),
                  "known case": {"checks": {k: bool(v) for k, v in kc["checks"].items()}, "B_3 per pair": str(kc["B_3 per pair"]),
                                 "B_3 of a hydrogen-like 1s state": str(kc["B_3 of a hydrogen-like 1s state"])},
                  "status": "derived in SymPy; the recipe reproduces YPP18's B_3 at a nucleus; not tested on rows; "
                            "an exploratory result (D-007)"}
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(record, indent=1) + "\n")
    return 0 if ok else 1


def radial_moments(state="2^3S", omegas=(8, 10, 12)):
    """Q_6T and Q_6T(b^2) of our own state at several Omega (exact arithmetic for the given basis; the state is
    variational, so each is an ESTIMATE; u from the last step in Omega). For an S state Q_6T = 8 <B|B>_2/s with
    the radial sum B of states.q6t_radial (b = r_1 = r_2 at r = 0), so Q_6T(b^2) = 8 <B|B>_4/s."""
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    import flint
    from states import solve_state
    rows = []
    for om in omegas:
        st = solve_state(state, om)
        old = flint.ctx.prec
        flint.ctx.prec = st.prec
        try:
            _, B = st.q6t_radial()
            q6t = 8 * B.square_moment(B, 2) / st.s
            q6t_b2 = 8 * B.square_moment(B, 4) / st.s
            rows.append({"omega": om, "N": len(st.basis), "Q6T": float(q6t.mid()), "Q6T by the state's own method": float(st.Q6T().mid()),
                         "Q6T(b^2)": float(q6t_b2.mid())})
        finally:
            flint.ctx.prec = old
    return rows


def number(args):
    f = float(s_state_factor())
    rows = radial_moments("2^3S", tuple(args.omegas))
    lines = ["W3b item 1, first step: our own Q_6T(b^2) for 2^3S and the constant B_ee (ESTIMATES; exploratory)", "",
             f"  {'Omega':>5s} {'N':>5s} {'Q_6T':>14s} {'Q_6T(b^2)':>14s} {'B_ee':>14s}"]
    for r in rows:
        lines.append(f"  {r['omega']:5d} {r['N']:5d} {r['Q6T']:14.9f} {r['Q6T(b^2)']:14.9f} {f * r['Q6T(b^2)']:14.9f}")
    last, prev = rows[-1], rows[-2]
    u = 2 * abs(f) * abs(last["Q6T(b^2)"] - prev["Q6T(b^2)"])
    same = all(abs(r["Q6T"] - r["Q6T by the state's own method"]) < 1e-12 for r in rows)
    lines += ["", f"  Q_6T here against the state's own Q6T(): {'the same' if same else 'DIFFERENT'}",
              f"  B_ee(2^3S) = {f * last['Q6T(b^2)']:.7f}, u {u:.1e} (twice the last step in Omega); 2 B_ee sqrt(K) at K = 30: "
              f"{2 * f * last['Q6T(b^2)'] * 30**0.5:.5f}",
              "  An estimate from our own variational state. The constant's FORM is derived (derive); it is not tested on rows."]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(
            {"factor": f, "rows": rows, "B_ee": f * last["Q6T(b^2)"], "u": u, "same Q6T": bool(same)}, indent=1) + "\n")
    return 0 if same else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("derive")
    p.add_argument("--out")
    p = sub.add_parser("number")
    p.add_argument("--omegas", type=int, nargs="+", default=[8, 10, 12])
    p.add_argument("--out")
    p = sub.add_parser("analog")
    p.add_argument("--out")
    args = ap.parse_args()
    return {"derive": derive, "number": number, "analog": analog}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
