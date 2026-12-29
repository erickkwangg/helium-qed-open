#!/usr/bin/env python3
"""W3b item 1 (run 4, 2026-12-29, exploratory; deviation D-007): the MAGNETIC-DIPOLE channel of E_L3's label pieces.
It corrects run 3's el3_tail_form.py (NOTES.md 41m, claim P-181), which wrote the label-cross part of E_L3's
response without this channel. Every number from this file is an **estimate** unless a line says SymPy. Nothing
here is compared with a published number, and no value of E_L3 or of its cross part is formed.

    python helium/w3/el3_m1_form.py derive                      (SymPy; about 1 minute)
    python helium/w3/el3_m1_form.py number                      (the channel's constants of 2^3S from the state alone)
    python helium/w3/el3_m1_form.py row --omega-s 8 --omega 8 --out helium/w3/el3_m1_rows/S8_O8.json
    python helium/w3/el3_m1_form.py read helium/w3/el3_m1_rows/*.json
    python helium/w3/el3_m1_form.py labels                      (G_3, F_3, A_3 of 2^3S by label, from the state alone;
                                                                 added after the push of the derivation, see LABELS)

WHAT WAS WRONG IN RUN 3. E_L3's response is defined (YPP18 = arXiv:1808.00806v3, labels `eq:PL3:0`, `eq:PL3b`; the
form task N2 used, helium/derivation/n2/n2_l3_cross.py) as the k^2 coefficient of
    (3/2) k sum_ab int dOmega_k/(4 pi) (delta^ij - khat^i khat^j) < p_a^i e^{-ik.r_a} G p_b^j e^{ik.r_b} >,   G = 1/(E - H - k).
`multipole_split` does the average over the photon's directions for two generic tensors (SymPy). With the real
vectors t_a^ij = [r_a^j d_a^i psi]^(2), l_a = r_a x grad_a psi (i L_a psi), w_a, d_a of el3_a3.py:
    k P_L3 = sum_ab { (k^3/10) [3 <t_a|G|t_b> - <w_a|G|d_b> - <d_a|G|w_b>]  +  (k^3/4) <l_a|G|l_b> }.
Summed over a and b the last term is (k^3/4) <l|G|l> with l = i L psi, and [H, L] = 0 turns it into the printed
-(k^2/4) <L^2> of `eq:PL3c`, which vanishes for an S state. BY LABEL IT DOES NOT: L_1 alone does not commute with H.
Run 3 took the label-cross part to be (k/10)[6 <S_1|G|S_2> - 2 (<u_1|G|v_2> + <u_2|G|v_1>)], the first bracket only.

THE CHANNEL. X = H - E. X l_a = [H, r_a x grad_a] psi = -(r_a x grad_a V) psi =: m_a (`commutator`, SymPy, generic
psi and V). The nuclei drop out (r_a x r_a = 0), and with V = 1/r, n = r_1 x r_2:
    m_1 = -n psi/r^3,   m_2 = +n psi/r^3 = -m_1        (any state: the total L commutes with H),
    l_1 = -n (d psi/d r)/r = -l_2                      (an S state psi(r_1, r_2, r)).
The label-cross part of the channel, (k^3/4)[<l_1|G|l_2> + <l_2|G|l_1>], is then (G = -1/k + X/k^2 + X G X/k^2)
    -(k^2/2) <l_1|l_2> + (k/2) <l_1|m_2> + kPt_M1(k),      kPt_M1(k) = (k/2) <m_1|(X + k)^-1|m_1>   (>= 0),
so the channel adds  -<l_1|l_2>/2  to the label-cross G_3,  <l_1|m_2>/2  to the label-cross F_3, and to kPt_cross
    kPt_M1(k) = A_M1 + B_M1/sqrt(k) + ...,     A_M1 = <m_1|m_1>/2,     B_M1 = -c(m, m)/2,
with c(f, g) the recipe of el3_tail_form.py (41m) and m the lead form of m_1 where the electrons meet,
m = (b x r)(a.r)/r^3 (degree -1; `lead_form`, on run 3's model of the coalescence). The label-direct part has the
opposite of all of this. The intermediate states are exchange-symmetric P^e functions n (phi - phi~).

THE RESULT (`derive`, SymPy). c(m, m) = (44 pi/15) a^2 b^2 - (4 pi/5) (a.b)^2 per unit volume of b, so
    B_M1 = -int d^3b [(22 pi/15) a^2 b^2 - (2 pi/5) (a.b)^2] = -B_ee          (monomial by monomial, any a and b),
where B_ee is run 3's constant of the other two channels. THE LABEL-CROSS PART OF E_L3 HAS NO B/sqrt(k) TERM FROM
WHERE THE ELECTRONS MEET, and neither has the label-direct part: the three channels' terms cancel. That is what the
definition asks for: in the a != b terms the photon's phases combine to e^{ik.(r_b - r_a)}, which does not know
where the pair is, and each channel's lead form is proportional to the pair's position b. Run 3's B_ee stands as
the constant of the two channels it treated; its statement that the label-cross part needs 2 B_ee sqrt(K)
subtracted, and that reviewer RV5's model lacks such a term, is withdrawn.

WHAT ITEM 1 NEEDS FROM HERE. Three channels on exchange-symmetric functions: 1P^o-like (u, v; sym_p.py),
1D^e-like (S; not written) and 1P^e-like (m_1; pe_states.py with sigma = -1 has the exact matrices). Each alone
has a +-B/sqrt(k) tail, so a row of one channel must not be cut at the top of its ladder by itself: the rule must
treat the three together at one photon energy.

THE ROW (`row`; a test of B_M1 = -B_ee on helium, stated here before any row exists). Basis: the bulk sets
pe_states.pe_set(Omega, 5/2, 4/5, -1) and pe_set(Omega, 4, 4, -1), the 2^3S state's two exponent pairs; exact
matrices (pe_states._PeElements, on several cores); the vectors mu_N = sum_j <Phi_N^j|m_1^j>/(2 pi^2) and
lambda_N (the same with l_1) by quadrature.symmetric_rule. With s = x^T S x of the state and the projections on
the S-orthonormal eigenvectors,
    kPt_M1(k) = (k/(2 s)) sum_n mu_n^2/(omega_n + k).
Checks of every row: (1) the quadrature's overlap of the first functions against the exact one; (2) the spectrum
against a 512-bit linear solve at three k; (3) sum rules against the state alone (`number`): sum lambda^2/s ->
<l_1|l_1>, sum omega lambda^2/s -> <l_1|m_1>, sum mu^2/s -> <m_1|m_1> (the last slowly, from below); (4) mu_n
against omega_n lambda_n for the lowest states.
READING, fixed before the rows (a judgment; no value is formed): y(k) = sqrt(k) [kPt_M1(k) - A_M1] with A_M1 of
the state alone, at k = 3, 10, 30, 100, beside the predicted limit -B_ee(2^3S) = -0.007 076 4 (el3_tail_number.json).
On the pairs of item 2 the next term was 4 to 15 % of the first at k = 10 and 30 (41c), and those rows resolved
k <= 30 only. So I call the rows "in support" if y is negative and within 30 % of the limit at k = 10 and at 30 on
the largest row, with the two largest rows agreeing there to 10 % of the limit; "against" if the two largest rows
agree to 10 % and y is more than 30 % off at both; "not resolved" otherwise. What I know before the rows: nothing
of this channel's numbers; the constants of `number` are computed first.

LABELS (`labels`; added at 01:18 UTC, after the text above was pushed in 43ff517 and while the rows were being
built; readings of the state alone, no rule, no value of E_L3). With the pieces of el3_a3.py kept apart by electron
(t_a, S_a, w_a, u_a, d_a, v_a) and l_a, m_a of this file, the three closure constants of k P_L3 by label pair are
    G_3(a, b) = -(1/10) [3 <t_a|t_b> - <w_a|d_b> - <d_a|w_b>] - (1/4) <l_a|l_b>,
    F_3(a, b) = +(1/10) [3 <t_a|S_b> - <w_a|v_b> - <d_a|u_b>] + (1/4) <l_a|m_b>,
    A_3(a, b) = -(1/10) [3 <S_a|S_b> - <u_a|v_b> - <v_a|u_b>] - (1/4) <m_a|m_b>,
cross = (1, 2) + (2, 1), direct = (1, 1) + (2, 2). Sum check: cross + direct is el3_a3.moments' whole (the same
points; the magnetic-dipole terms cancel for an S state), which rule A3's stored rows hold for (Omega, order) =
(8, 10) and (10, 10). The label integrands are singular like 1/r^2 where the electrons meet, which the whole's are
not, so the quadrature's order is part of each number's u.
"""
import argparse
import itertools
import json
import math
import pathlib
import sys
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el2_tail_form as tf  # noqa: E402
import el3_tail_form as t3  # noqa: E402

AV, BV, RV, RHO = t3.AV, t3.BV, t3.RV, t3.RHO
KS_READ = (3.0, 10.0, 30.0, 100.0)


# ------------------------------------------------------------------------------------------------
# SymPy
def sphere_average():
    """avg(i, j, ...): the average of khat_i khat_j ... over the directions, by integration (cached)."""
    cache = {}

    def avg(*idx):
        key = tuple(sorted(idx))
        if key not in cache:
            e = sp.Integer(1)
            for i in key:
                e *= tf.QH[i]
            cache[key] = tf.sphere(e) / (4 * sp.pi)
        return cache[key]
    return avg


def multipole_split():
    """The average over the photon's directions of the k^2 terms of (delta^ij - khat^i khat^j) e^{-ik.r_a} ... e^{ik.r_b}.
    First order on both sides: W^ijlm M^li N^mj for generic tensors M^li (r_a^l p_a^i) and N^mj (r_b^m p_b^j), with
    W^ijlm = <(delta^ij - khat^i khat^j) khat^l khat^m>. Second order on one side: -(1/2) W^ijlm r^l r^m p^i q^j."""
    avg = sphere_average()
    kd = lambda i, j: 1 if i == j else 0                                                  # noqa: E731
    W = lambda i, j, l, m: kd(i, j) * avg(l, m) - avg(i, j, l, m)                         # noqa: E731
    M = sp.Matrix(3, 3, lambda l, i: sp.Symbol(f"M{l}{i}", real=True))
    N = sp.Matrix(3, 3, lambda l, i: sp.Symbol(f"N{l}{i}", real=True))
    rng = range(3)
    first = sum(W(i, j, l, m) * M[l, i] * N[m, j] for i, j, l, m in itertools.product(rng, repeat=4))
    M2, N2 = t3.sym_traceless(M), t3.sym_traceless(N)
    lM = [sum(sp.LeviCivita(n, l, i) * M[l, i] for l in rng for i in rng) for n in rng]   # (r x p)^n = eps^nli r^l p^i
    lN = [sum(sp.LeviCivita(n, l, i) * N[l, i] for l in rng for i in rng) for n in rng]
    e2 = sum(M2[l, i] * N2[l, i] for l in rng for i in rng)
    m1 = sum(a * b for a, b in zip(lM, lN))
    r = sp.Matrix(sp.symbols("r1:4", real=True))
    p = sp.Matrix(sp.symbols("p1:4", real=True))
    q = sp.Matrix(sp.symbols("q1:4", real=True))
    second = -sp.Rational(1, 2) * sum(W(i, j, l, m) * r[l] * r[m] * p[i] * q[j] for i, j, l, m in itertools.product(rng, repeat=4))
    wd = 2 * (r.T * r)[0] * (p.T * q)[0] - (r.T * p)[0] * (r.T * q)[0]                    # (2 r^2 p - r (r.p)).q
    norm = sp.Rational(3, 2)                                                              # YPP18 eq:PL3:0 (N2's form)
    return {
        "first order on both sides = (1/5) M2:N2 + (1/6) (r x p)_a.(r x p)_b, no trace term":
            sp.expand(first - sp.Rational(1, 5) * e2 - sp.Rational(1, 6) * m1) == 0,
        "second order on one side = -(1/15) (2 r^2 p - r (r.p)).q": sp.expand(second + sp.Rational(1, 15) * wd) == 0,
        "W^ijlm delta^il = 0 (transverse: the order of r and p does not matter)":
            all(sp.simplify(sum(W(i, j, i, m) for i in rng)) == 0 for j in rng for m in rng),
        "with the factor 3/2: 3/10 (E2), -1/10 for each of <w|G|d> and <d|G|w>, 1/4 (M1)":
            (norm * sp.Rational(1, 5), -norm * sp.Rational(1, 15), norm * sp.Rational(1, 6))
            == (sp.Rational(3, 10), -sp.Rational(1, 10), sp.Rational(1, 4)),
    }


def closure_identities():
    """Two pointwise identities of the k^2 constant's integrand (added at 01:20 UTC, after the first push), for
    generic positions x_a and gradients g_a = grad_a psi. In the closure the phases of the a = b terms cancel and those
    of the a != b terms depend on r = r_1 - r_2 only, so with EVERY channel in place
      direct:  -(1/10) [3 t_a:t_a - 2 w_a.d_a] - (1/4) l_a.l_a = 0                           (each electron);
      cross:   -(1/10) [6 t_1:t_2 - 2 (w_1.d_2 + w_2.d_1)] - (1/2) l_1.l_2 = (1/5) [2 r^2 g_1.g_2 - (r.g_1)(r.g_2)].
    Neither holds without the magnetic-dipole term: a check of its coefficient 1/4 that does not use `multipole_split`."""
    x1, x2, g1, g2 = (sp.Matrix(sp.symbols(f"{n}1:4", real=True)) for n in ("xa", "xb", "ga", "gb"))
    dot = lambda a, b: (a.T * b)[0]                                                       # noqa: E731
    ddot = lambda A, B: sum(A[i, j] * B[i, j] for i in range(3) for j in range(3))       # noqa: E731
    t = lambda x, g: t3.sym_traceless(g * x.T)                                            # noqa: E731
    w = lambda x, g: 2 * dot(x, x) * g - x * dot(x, g)                                    # noqa: E731
    ell = lambda x, g: x.cross(g)                                                         # noqa: E731
    half = sp.Rational(1, 2)
    direct = -sp.Rational(1, 10) * (3 * ddot(t(x1, g1), t(x1, g1)) - 2 * dot(w(x1, g1), g1))
    cross = -sp.Rational(1, 10) * (6 * ddot(t(x1, g1), t(x2, g2)) - 2 * (dot(w(x1, g1), g2) + dot(w(x2, g2), g1)))
    r = x1 - x2
    target = sp.Rational(1, 5) * (2 * dot(r, r) * dot(g1, g2) - dot(r, g1) * dot(r, g2))
    return {
        "direct: -(1/10)[3 t_a:t_a - 2 w_a.d_a] - (1/4) l_a.l_a = 0 at every point":
            sp.expand(direct - sp.Rational(1, 4) * dot(ell(x1, g1), ell(x1, g1))) == 0,
        "direct: not zero without the magnetic-dipole term": sp.expand(direct) != 0,
        "cross: with -(1/2) l_1.l_2 the integrand is (1/5)[2 r^2 g_1.g_2 - (r.g_1)(r.g_2)], r = r_1 - r_2":
            sp.expand(cross - half * dot(ell(x1, g1), ell(x2, g2)) - target) == 0,
        "cross: without it the integrand is not a function of r_1 - r_2 alone":
            sp.expand(cross - target) != 0,
    }


def phase_identity():
    """Why the same-electron part of the k constant F_3 is the kinetic energy (added at 01:32 UTC, after `labels`'
    first row showed F_3,direct = -E to nine digits). For a = b the photon's phases stand on both sides of the
    resolvent: e^{-ik.r_a} (H - E) e^{ik.r_a} = (H - E) + k.p_a + k^2/2 (checked here on a generic f and V), so the
    k^2 term of <p_a^i e^{-ik.r_a} (H - E) e^{ik.r_a} p_a^j> is <p_a^i p_a^j>/2, and with the transverse average
    (2/3) delta^ij and the factor 3/2:  F_3(a, a) = <p_a^2>/2.  It holds for an exact eigenstate (the multipole form
    reaches it through (H - E) psi = 0), so on our variational state it is a check to the state's accuracy."""
    xs = sp.symbols("x y z", real=True)
    ks = sp.symbols("k1 k2 k3", real=True)
    f, V = sp.Function("f")(*xs), sp.Function("V")(*xs)
    lap = lambda g: sum(sp.diff(g, v, 2) for v in xs)                                     # noqa: E731
    phase = sp.exp(sp.I * sum(k * v for k, v in zip(ks, xs)))
    lhs = sp.simplify((-lap(phase * f) / 2 + V * phase * f) / phase)
    rhs = -lap(f) / 2 + V * f - sp.I * sum(k * sp.diff(f, v) for k, v in zip(ks, xs)) + sum(k**2 for k in ks) / 2 * f
    avg = sphere_average()
    return {"e^{-ik.r} H e^{ik.r} f = H f + k.p f + (k^2/2) f  (p = -i grad)": sp.simplify(sp.expand(lhs - rhs)) == 0,
            "<delta^ij - khat^i khat^j> = (2/3) delta^ij, so (3/2)(2/3)(1/2) <p_a^2> = <p_a^2>/2":
                all((1 if i == j else 0) - avg(i, j) == sp.Rational(2, 3) * (1 if i == j else 0) for i in range(3) for j in range(3))}


def commutator():
    """[H, r_a x grad_a] f = -(r_a x grad_a V) f for a generic f and V of the six coordinates; then V = -Z/r1 - Z/r2 +
    1/r: r_1 x grad_1 V = +n/r^3 and r_2 x grad_2 V = -n/r^3 (n = r_1 x r_2), so m_1 = -n psi/r^3 = -m_2; and for a
    function of r1, r2, r (chain rule, gradient = F_1 r_1/r1 + F_r (r_1 - r_2)/r): r_1 x grad_1 F = -n F_r/r."""
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    f, V = sp.Function("f")(*X), sp.Function("V")(*X)
    pos = (sp.Matrix(X[:3]), sp.Matrix(X[3:]))
    grad = lambda g, a: sp.Matrix([sp.diff(g, v) for v in X[3 * a:3 * a + 3]])            # noqa: E731
    H = lambda g: -sp.Rational(1, 2) * sum(sp.diff(g, v, 2) for v in X) + V * g           # noqa: E731
    out = {}
    for a in (0, 1):
        ell = pos[a].cross(grad(f, a))
        resid = ell.applyfunc(H) - pos[a].cross(grad(H(f), a)) + pos[a].cross(grad(V, a)) * f
        out[f"[H, r_{a + 1} x grad_{a + 1}] f = -(r_{a + 1} x grad_{a + 1} V) f"] = all(sp.simplify(e) == 0 for e in resid)
    Zs = sp.Symbol("Z", positive=True)
    r1 = sp.sqrt(sum(v**2 for v in X[:3]))
    r2 = sp.sqrt(sum(v**2 for v in X[3:]))
    rr = sp.sqrt(sum((u - v)**2 for u, v in zip(X[:3], X[3:])))
    Vc = -Zs / r1 - Zs / r2 + 1 / rr
    n = pos[0].cross(pos[1])
    out["r_1 x grad_1 V = +n/r^3 for V = -Z/r1 - Z/r2 + 1/r (the nuclei drop out)"] = all(
        sp.simplify(e) == 0 for e in pos[0].cross(grad(Vc, 0)) - n / rr**3)
    out["r_2 x grad_2 V = -n/r^3 (so m_2 = -m_1 for any state)"] = all(
        sp.simplify(e) == 0 for e in pos[1].cross(grad(Vc, 1)) + n / rr**3)
    F1, Fr, s1, sr = sp.symbols("F_1 F_r s1 sr", real=True)
    chain = F1 * pos[0] / s1 + Fr * (pos[0] - pos[1]) / sr
    out["r_1 x grad_1 F(r1, r2, r) = -n F_r/r"] = all(sp.expand(e) == 0 for e in pos[0].cross(chain) + n * Fr / sr)
    return out


def lead_form():
    """On run 3's model of the coalescence (psi = (a.r)(1 + r/4), V = 1/r, r_1,2 = b +- r/2): m_1 - m and m_2 + m
    have no part of degree -1 or below, m = (b x r)(a.r)/r^3."""
    ar = (AV.T * RV)[0]
    psi = ar * (1 + RHO / 4)
    V = 1 / RHO
    lead = BV.cross(RV) * ar / RHO**3
    out = {}
    for lab, sgn in ((1, 1), (2, -1)):
        pos = BV + sgn * RV / 2
        dV = sp.Matrix([sgn * t3.d(V, i) for i in range(3)])
        m = -pos.cross(dV) * psi
        ok, nonzero = True, False
        for e, l in zip(m, lead):
            parts, clean = t3.degree_parts(e - sgn * l)
            ok = ok and clean and all(part == 0 for part in parts)
            nonzero = nonzero or t3.degree_parts(l)[0][2] != 0
        out[f"m_{lab} - ({'+' if sgn > 0 else '-'}m) has no part of degree -1 or below"] = bool(ok)
        out[f"m_{lab}: the lead form is of degree -1 and not zero"] = bool(nonzero)
    return out


def coefficients():
    """c(m, m) per unit volume of b; the M1 channel's density of B; its sum with run 3's B_ee density."""
    _, ft, _ = tf.transforms()                             # F[r (a.r)/r^3] q^2 = 4 pi (1 - 2 qhat qhat) a
    pref = 1 / (2 * sp.pi)**3
    rad = sp.simplify(tf.radial(1) * sp.sqrt(tf.KK))
    fm = BV.cross(ft)                                      # F[(b x r)(a.r)/r^3] q^2
    c_mm = sp.expand(pref * tf.sphere((fm.T * fm)[0]) * rad)
    asq, bsq, ab = (AV.T * AV)[0], (BV.T * BV)[0], (AV.T * BV)[0]
    poly = sp.Poly(c_mm, t3.a1, t3.a2, t3.a3, t3.b1, t3.b2, t3.b3)
    alpha = poly.coeff_monomial(t3.a1**2 * t3.b2**2)
    beta = poly.coeff_monomial(t3.a1**2 * t3.b1**2) - alpha
    same = sp.expand(c_mm - (alpha * asq * bsq + beta * ab**2)) == 0
    ee_alpha, ee_beta, ee_same = t3.cached_coefficients()["forms"]["B_ee density"]
    dens_m1 = -c_mm / 2
    dens_ee = ee_alpha * asq * bsq + ee_beta * ab**2
    return {"c(m, m)": (sp.nsimplify(alpha), sp.nsimplify(beta), bool(same)),
            "B_ee density (run 3)": (ee_alpha, ee_beta, bool(ee_same)),
            "B_M1 density + B_ee density = 0, every monomial": sp.expand(dens_m1 + dens_ee) == 0,
            "S state: B_M1 / Q_6T(b^2)": sp.nsimplify(-(alpha + beta) / 2 / (4 * sp.pi))}


def derive(args):
    lines = ["W3b item 1: the magnetic-dipole channel of E_L3's label pieces (SymPy)", ""]
    ok = True
    for title, checks in (("a. the average over the photon's directions, for two labels", multipole_split()),
                          ("a'. the k^2 constant with every channel: no same-electron part, and r_1 - r_2 only", closure_identities()),
                          ("a''. the k constant's same-electron part is the kinetic energy", phase_identity()),
                          ("b. the channel's source", commutator()),
                          ("c. its lead form where the electrons meet", lead_form())):
        lines.append(title)
        for name, good in checks.items():
            lines.append(f"   {'OK  ' if good else 'FAIL'} {name}")
            ok = ok and bool(good)
        lines.append("")
    c = coefficients()
    al, be, same = c["c(m, m)"]
    ea, eb, esame = c["B_ee density (run 3)"]
    cancel = c["B_M1 density + B_ee density = 0, every monomial"]
    lines += ["d. the coefficient of 1/sqrt(k), per unit volume of b",
              f"   c(m, m) = ({al}) a^2 b^2 + ({be}) (a.b)^2    {'OK  ' if same else 'FAIL'} (every monomial)",
              f"   B_M1 density = -c(m, m)/2;  run 3's B_ee density = ({ea}) a^2 b^2 + ({eb}) (a.b)^2",
              f"   {'OK  ' if cancel else 'FAIL'} B_M1 density + B_ee density = 0, every monomial",
              f"   S state: B_M1 = ({c['S state: B_M1 / Q_6T(b^2)']}) Q_6T(b^2)", "",
              "e. the result",
              "   kPt_cross(k) = (k/10)[6 <S_1|G|S_2> - 2 (<u_1|G|v_2> + <u_2|G|v_1>)] + (k/2) <m_1|(X + k)^-1|m_1>;",
              "   the first bracket has +B_ee/sqrt(k) from where the electrons meet, the last term -B_ee/sqrt(k):",
              "   the label-cross part of E_L3 has no B/sqrt(k) term from there, and neither has the label-direct part.",
              "   Run 3's statement that the label-cross part needs 2 B_ee sqrt(K) subtracted is withdrawn."]
    ok = ok and same and esame and cancel
    lines += ["", f"all checks pass: {ok}"]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(
            {"c(m, m)": {"alpha": str(al), "beta": str(be)}, "B_ee density": {"alpha": str(ea), "beta": str(eb)},
             "cancel": bool(cancel), "S state: B_M1 / Q_6T(b^2)": str(c["S state: B_M1 / Q_6T(b^2)"]),
             "all checks pass": bool(ok),
             "status": "derived in SymPy; exploratory (D-007); corrects NOTES 41m and claim P-181"}, indent=1) + "\n")
    return 0 if ok else 1


# ------------------------------------------------------------------------------------------------
# numbers of the state alone (estimates)
def point_fields(ev, r1, r2, r):
    """psi, n.n, and the scalars L, M with l_1 = L n and m_1 = M n at the points, by two routes each:
    L = -(d psi/d r)/r from the partial derivative and from the Cartesian gradient (r_1 x grad_1 psi).n/n.n;
    M = -psi/r^3 and from el3_a3.potential_gradients. Returns psi, nn, L, M and the largest route differences."""
    import numpy as np
    import el3_a3
    import quadrature as qd
    from hessian import cartesian_derivatives
    psi, grad, _ = cartesian_derivatives(ev, "S", r1, r2, r)
    psi, grad = psi[:, 0], grad[:, 0]
    x1, x2, _ = qd.frame(r1, r2, r)
    n = np.cross(x1, x2)
    nn = np.einsum("ni,ni->n", n, n)
    l1 = np.cross(x1, grad[:, :3])
    l2 = np.cross(x2, grad[:, 3:])
    dV1, _ = el3_a3.potential_gradients(x1, x2)
    m1 = -np.cross(x1, dV1) * psi[:, None]
    M = -psi / r**3
    F = ev(r1, r2, r)[:, 3] - ev(r2, r1, r)[:, 3]          # d psi/d r12 of psi = F(r1, r2, r) - F(r2, r1, r)
    L = -F / r
    scale = np.sqrt(nn) + 1e-300
    diffs = (float(np.max(np.abs(l1 - L[:, None] * n) / (scale[:, None] * (np.abs(L)[:, None] + 1e-30) + 1e-12))),
             float(np.max(np.abs(m1 - M[:, None] * n) / (scale[:, None] * (np.abs(M)[:, None] + 1e-30) + 1e-12))),
             float(np.max(np.abs(l1 + l2) / (scale[:, None] * (np.abs(L)[:, None] + 1e-30) + 1e-12))))
    return psi, nn, L, M, diffs


def state_row(state, order, chunk=20000):
    """<l_1|l_1>, <l_1|m_1>, <m_1|m_1> of an S state by quadrature.symmetric_rule (estimates)."""
    import numpy as np
    import quadrature as qd
    from hessian import Evaluator2
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(order)
    sums = dict.fromkeys(("norm", "ll", "lm", "mm"), 0.0)
    worst = [0.0, 0.0, 0.0]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, nn, L, M, diffs = point_fields(ev, r1[sl], r2[sl], r[sl])
        ww = w[sl]
        sums["norm"] += float(np.sum(ww * psi**2))
        sums["ll"] += float(np.sum(ww * nn * L * L))
        sums["lm"] += float(np.sum(ww * nn * L * M))
        sums["mm"] += float(np.sum(ww * nn * M * M))
        worst = [max(a, b) for a, b in zip(worst, diffs)]
    norm = sums["norm"]
    return {"omega": state.omega, "N": len(state.basis), "order": order, "points": int(r1.size),
            "norm_rel": norm / (2 * math.pi**2 * float(state.s.mid())) - 1,
            "ll": sums["ll"] / norm, "lm": sums["lm"] / norm, "mm": sums["mm"] / norm,
            "route differences (l_1, m_1, l_1 + l_2), relative": worst}


def number(args):
    from states import solve_state
    rows = []
    for om, order in ((8, 10), (10, 10), (10, 12)):
        if args.quick and (om, order) != (8, 10):
            continue
        rows.append(state_row(solve_state("2^3S", om), order))
        print(rows[-1], flush=True)
    last = rows[-1]
    lines = ["W3b item 1: the magnetic-dipole channel's constants of 2^3S from the state alone (ESTIMATES; exploratory)", "",
             "  l_1 = r_1 x grad_1 psi = L n,  m_1 = X l_1 = M n,  n = r_1 x r_2;  quadrature.symmetric_rule", "",
             f"  {'Omega':>5s} {'order':>5s} {'norm - 1':>10s} {'<l1|l1>':>14s} {'<l1|m1>':>14s} {'<m1|m1>':>14s}"]
    for r in rows:
        lines.append(f"  {r['omega']:5d} {r['order']:5d} {r['norm_rel']:10.1e} {r['ll']:14.10f} {r['lm']:14.10f} {r['mm']:14.10f}")
    rec = {"rows": rows}
    if len(rows) == 3:
        u = {k: 2 * abs(rows[1][k] - rows[0][k]) + abs(rows[2][k] - rows[1][k]) for k in ("ll", "lm", "mm")}
        rec.update({"G3_cross_M1": last["ll"] / 2, "F3_cross_M1": -last["lm"] / 2, "A_M1": last["mm"] / 2,
                    "u": {"G3_cross_M1": u["ll"] / 2, "F3_cross_M1": u["lm"] / 2, "A_M1": u["mm"] / 2}})
        lines += ["", "  the channel's share of the label-cross constants (value: the row (10, 12); u: twice the state's step",
                  "  8 -> 10 at order 10 plus the order's step 10 -> 12):",
                  f"    G_3,cross gets  +<l_1|l_1>/2 = {rec['G3_cross_M1']:+.10f}  (u {rec['u']['G3_cross_M1']:.1e})",
                  f"    F_3,cross gets  -<l_1|m_1>/2 = {rec['F3_cross_M1']:+.10f}  (u {rec['u']['F3_cross_M1']:.1e})",
                  f"    A_cross   gets  +<m_1|m_1>/2 = {rec['A_M1']:+.10f}  (u {rec['u']['A_M1']:.1e})",
                  "  the label-direct constants get the opposite. Two routes to each field agree at every point to "
                  f"{max(max(r['route differences (l_1, m_1, l_1 + l_2), relative']) for r in rows):.1e} (relative)."]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(rec, indent=1) + "\n")
    return 0


def label_fields(psi, grad, hess, x1, x2, dV1, dV2):
    """el3_a3.pieces with the two electrons kept apart: [(t_a, S_a, w_a, u_a, d_a, v_a, l_a, m_a) for a = 1, 2]."""
    import numpy as np
    import el3_a3
    out = []
    for x, g, h, dV in ((x1, grad[:, :3], hess[:, :3, :3], dV1), (x2, grad[:, 3:], hess[:, 3:, 3:], dV2)):
        r2 = np.einsum("ni,ni->n", x, x)
        t = np.einsum("ni,nj->nij", g, x)
        M = -h - np.einsum("ni,nj->nij", dV, x) * psi[:, None, None]
        xg = np.einsum("ni,ni->n", x, g)
        w = 2 * r2[:, None] * g - x * xg[:, None]
        u = (-5 * g - 3 * np.einsum("nm,nmj->nj", x, h) + x * np.einsum("nii->n", h)[:, None]
             + psi[:, None] * (-2 * r2[:, None] * dV + x * np.einsum("ni,ni->n", x, dV)[:, None]))
        v = -dV * psi[:, None]
        out.append((el3_a3.sym_traceless(t), el3_a3.sym_traceless(M), w, u, g, v, np.cross(x, g), -np.cross(x, dV) * psi[:, None]))
    return out


def label_integrands(fields):
    """The integrands of G_3, F_3, A_3 by label pair: {'G3': {'cross', 'direct', 'cross M1'}, ...} at the points."""
    import numpy as np
    dot = lambda a, b: np.sum(a * b, axis=tuple(range(1, a.ndim)))                        # noqa: E731
    (t1, S1, w1, u1, d1, v1, l1, m1), (t2, S2, w2, u2, d2, v2, l2, m2) = fields
    out = {}
    for key, sign, A, B, C, D, E, Fv in (("G3", -1, (t1, t2), (t1, t2), (w1, w2), (d1, d2), (l1, l2), (l1, l2)),
                                         ("F3", +1, (t1, t2), (S1, S2), (w1, w2), (v1, v2), (l1, l2), (m1, m2)),
                                         ("A3", -1, (S1, S2), (S1, S2), (u1, u2), (v1, v2), (m1, m2), (m1, m2))):
        # symmetrized in the two orders: <A_a|B_b> + <B_a|A_b> over 2, and <C_a|D_b> + <D_a|C_b>
        e2 = lambda a, b: sign * 3 * (dot(A[a], B[b]) + dot(B[a], A[b])) / 20                   # noqa: E731
        e1 = lambda a, b: -sign * (dot(C[a], D[b]) + dot(D[a], C[b])) / 10                       # noqa: E731
        mag = lambda a, b: sign * (dot(E[a], Fv[b]) + dot(Fv[a], E[b])) / 8                      # noqa: E731
        pair = lambda a, b: e2(a, b) + e1(a, b)                                                  # noqa: E731
        out[key] = {"cross": pair(0, 1) + pair(1, 0) + mag(0, 1) + mag(1, 0),
                    "direct": pair(0, 0) + pair(1, 1) + mag(0, 0) + mag(1, 1),
                    "cross M1": mag(0, 1) + mag(1, 0),
                    # by channel (added at 01:38 UTC: the sum-rule targets of the other two channels' rows):
                    # E2 = the tensor channel (t, S; D^e states), E1E3 = the vector channel (w, u, d, v; P^o states)
                    "cross E2": e2(0, 1) + e2(1, 0), "direct E2": e2(0, 0) + e2(1, 1),
                    "cross E1E3": e1(0, 1) + e1(1, 0), "direct E1E3": e1(0, 0) + e1(1, 1)}
    return out


def label_row(state, order, chunk=20000):
    """G_3, F_3, A_3 of an S state by label, with the whole from el3_a3.moments on the same points (estimates)."""
    import numpy as np
    import el3_a3
    import quadrature as qd
    from hessian import Evaluator2, cartesian_derivatives
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, wq, *_ = qd.symmetric_rule(order)
    parts = ("cross", "direct", "cross M1", "cross E2", "direct E2", "cross E1E3", "direct E1E3")
    sums = {"norm": 0.0, "whole": dict.fromkeys(("G3", "F3", "A3"), 0.0),
            "labels": {k: dict.fromkeys(parts, 0.0) for k in ("G3", "F3", "A3")}}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, "S", r1[sl], r2[sl], r[sl])
        psi, grad, hess, ww = psi[:, 0], grad[:, 0], hess[:, 0], wq[sl]
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        dV1, dV2 = el3_a3.potential_gradients(x1, x2)
        sums["norm"] += float(np.sum(ww * psi**2))
        mom = el3_a3.moments(psi, grad, hess, x1, x2)
        for key, name, sign in (("G3", "m0", -1), ("F3", "m1", 1), ("A3", "m2", -1)):
            sums["whole"][key] += sign * float(np.sum(ww * mom[name])) / 10
        for key, parts in label_integrands(label_fields(psi, grad, hess, x1, x2, dV1, dV2)).items():
            for part, val in parts.items():
                sums["labels"][key][part] += float(np.sum(ww * val))
    norm = sums["norm"]
    row = {"omega": state.omega, "N": len(state.basis), "order": order, "points": int(r1.size),
           "norm_rel": norm / (2 * math.pi**2 * float(state.s.mid())) - 1}
    for key in ("G3", "F3", "A3"):
        row[key] = {"whole": sums["whole"][key] / norm, **{p: v / norm for p, v in sums["labels"][key].items()}}
        row[key]["cross + direct - whole"] = row[key]["cross"] + row[key]["direct"] - row[key]["whole"]
    return row


def labels(args):
    from states import solve_state
    rows = []
    if args.from_json:                                     # print again from stored rows (no computation)
        rows = json.loads(pathlib.Path(args.from_json).read_text())["rows"]
    for om, order in ((8, 10), (10, 10), (10, 12)):
        if args.from_json or (args.quick and (om, order) != (8, 10)):
            continue
        rows.append(label_row(solve_state("2^3S", om), order))
        print(rows[-1], flush=True)
    stored = {(r["omega"], r["order"]): r for r in json.loads((HERE / "el3_a3_23S.json").read_text())["rows"]}
    lines = ["W3b item 1: G_3, F_3, A_3 of 2^3S by label, from the state alone (ESTIMATES; readings; exploratory)", "",
             "  cross: the photon leaves one electron and is absorbed by the other; direct: the same electron;",
             "  'cross M1': the magnetic-dipole channel's share of the cross part (the direct part has the opposite)", ""]
    for key in ("G3", "F3", "A3"):
        lines.append(f"  {key}:  {'Omega':>5s} {'order':>5s} {'cross':>16s} {'direct':>16s} {'cross M1':>16s} {'whole':>16s} {'c + d - whole':>13s} {'whole - rule A3 row':>19s}")
        for r in rows:
            ref = stored.get((r["omega"], r["order"]))
            d = f"{r[key]['whole'] - ref[key]:19.1e}" if ref else f"{'(no stored row)':>19s}"
            lines.append(f"        {r['omega']:5d} {r['order']:5d} {r[key]['cross']:16.10f} {r[key]['direct']:16.10f} {r[key]['cross M1']:16.10f} "
                         f"{r[key]['whole']:16.10f} {r[key]['cross + direct - whole']:13.1e} {d}")
        lines.append("")
    lines += ["  by channel, the row of the largest (Omega, order): the share of each constant from the tensor channel (E2: t, S;",
              "  D^e states), the vector channel (E1E3: w, u, d, v; P^o states) and the magnetic-dipole channel (M1; P^e states).",
              "  Sum-rule targets for the rows still to build: a row of one channel on exchange-symmetric functions, with the",
              "  difference sources f^- = f_1 - f_2 and the whole's prefactors, has <f^-|g^-> = <f_1|g_1> + <f_2|g_2> - <f_1|g_2> - <f_2|g_1>,",
              "  so its closure for each constant is (direct share) - (cross share) of that channel; the row on antisymmetric",
              "  functions has their sum.",
              f"  {'':4s} {'cross E2':>16s} {'direct E2':>16s} {'cross E1E3':>16s} {'direct E1E3':>16s} {'cross M1':>16s}"]
    for key in ("G3", "F3", "A3"):
        r = rows[-1][key]
        lines.append(f"  {key:4s} {r['cross E2']:16.10f} {r['direct E2']:16.10f} {r['cross E1E3']:16.10f} {r['direct E1E3']:16.10f} {r['cross M1']:16.10f}")
    lines.append("")
    rec = {"rows": rows}
    if len(rows) == 3:
        rec["values"] = {}
        lines.append("  readings (the row (10, 12); u: twice the state's step 8 -> 10 at order 10 plus the order's step 10 -> 12):")
        for key in ("G3", "F3", "A3"):
            for part in ("cross", "direct"):
                val = rows[2][key][part]
                u = 2 * abs(rows[1][key][part] - rows[0][key][part]) + abs(rows[2][key][part] - rows[1][key][part])
                rec["values"][f"{key} {part}"] = {"value": val, "u": u}
                lines.append(f"    {key} {part:6s} = {val:+.9f}  (u {u:.1e})")
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(rec, indent=1) + "\n")
    return 0


def labels_check(args):
    """Two exact statements about the label split, beside the rows of `labels` (a reading of stored numbers and of
    the state's own exact <T>): G_3,direct = 0 (`closure_identities`) and F_3,direct = <T> (`phase_identity`)."""
    from states import solve_state
    rec = json.loads((HERE / "el3_m1_labels.json").read_text())
    lines = ["W3b item 1: two exact checks of the label split of 2^3S (ESTIMATES beside exact statements; exploratory)", "",
             f"  {'Omega':>5s} {'order':>5s} {'G3 direct':>12s} {'F3 direct':>16s} {'<T> of the state':>18s} {'F3 direct - <T>':>16s} {'-E - <T>':>10s}"]
    out = []
    for r in rec["rows"]:
        st = solve_state("2^3S", r["omega"])
        T = float(st.exact["T"].mid())
        E = float(st.energy.mid())
        out.append({"omega": r["omega"], "order": r["order"], "G3 direct": r["G3"]["direct"], "F3 direct": r["F3"]["direct"],
                    "T": T, "F3 direct - T": r["F3"]["direct"] - T, "-E - T": -E - T})
        lines.append(f"  {r['omega']:5d} {r['order']:5d} {r['G3']['direct']:12.1e} {r['F3']['direct']:16.10f} {T:18.10f} "
                     f"{r['F3']['direct'] - T:16.1e} {-E - T:10.1e}")
    lines += ["", "  G_3 is all label-cross: its same-electron part vanishes at every point once the magnetic-dipole term is in.",
              "  F_3's same-electron part is the kinetic energy, so F_3,cross = F_3 - <T>."]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps({"rows": out}, indent=1) + "\n")
    return 0


# ------------------------------------------------------------------------------------------------
# a row on exchange-symmetric P^e functions (estimates; convergence data)
_PE = {}


def _rows_pe(span):
    basis, el, sigma = _PE["basis"], _PE["el"], _PE["sigma"]
    el.tables.clear()
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            dd = el.pair(f, g)
            ee = el.pair(f, g.swapped())
            row.append(tuple((int((x + sigma * y).p), int((x + sigma * y).q)) for x, y in zip(dd, ee)))
        out.append((i, row))
    return out


def components_pe_signed(prims, sigma, workers=1):
    """(S, T, V, W) as fmpq_mat, equal to pe_states.build_components_pe(prims, sigma), on several cores (pfam.py's
    components_pe with the sign as an argument)."""
    import flint
    import parallel_build
    import pe_states as pe
    _PE.clear()
    _PE.update(basis=prims, el=pe._PeElements(max(f.a + f.b + f.c for f in prims)), sigma=sigma)
    n = len(prims)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    spans, start = [], 0
    for i in range(1, n + 1):
        if i == n or (prims[i].alpha, prims[i].beta) != (prims[start].alpha, prims[start].beta) or i - start >= 24:
            spans.append((start, i))
            start = i
    try:
        for i, row in parallel_build._run(_rows_pe, spans, workers):
            for offset, entry in enumerate(row):
                for Mx, (pp, qq) in zip(mats, entry):
                    Mx[i, i + offset] = Mx[i + offset, i] = flint.fmpq(pp, qq)
    finally:
        _PE.clear()
    return mats


def m1_basis(omega, omega44=None, extra=()):
    """The bulk sets of the docstring; `extra`: further exponent pairs "alpha,beta" to the same Omega (exploratory)."""
    import pe_states as pe
    fs = pe.pe_set(omega, "5/2", "4/5", -1) + pe.pe_set(omega if omega44 is None else omega44, "4", "4", -1)
    for pair in extra:
        al, be = pair.split(",")
        fs += pe.pe_set(omega, al, be, -1)
    return fs


def quadrature_vectors(state, prims, order, chunk=4000):
    """mu_N, lambda_N (divided by 2 pi^2) and the quadrature's overlap of the first functions with all others."""
    import numpy as np
    import quadrature as qd
    from hessian import Evaluator2
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(order)
    a = np.array([f.a for f in prims], float)
    b = np.array([f.b for f in prims], float)
    c = np.array([f.c for f in prims], float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in prims])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in prims])
    mu = np.zeros(len(prims))
    lam = np.zeros(len(prims))
    nchk = min(4, len(prims))
    ovl = np.zeros((nchk, len(prims)))
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, nn, L, M, _ = point_fields(ev, r1[sl], r2[sl], r[sl])
        l1, l2, lr = np.log(r1[sl])[:, None], np.log(r2[sl])[:, None], np.log(r[sl])[:, None]
        R1, R2 = r1[sl][:, None], r2[sl][:, None]
        phi = np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2) - np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1)
        wn = w[sl] * nn
        mu += phi.T @ (wn * M)
        lam += phi.T @ (wn * L)
        ovl += (phi[:, :nchk] * wn[:, None]).T @ phi
    f = 2 * math.pi**2
    return mu / f, lam / f, ovl / f, int(r1.size)


def build_row(omega_s, omega, order=12, workers=3, omega44=None, extra=()):
    import numpy as np
    import el2_pl2
    import el3_pl3
    from states import solve_state
    t0 = time.time()
    st = solve_state("2^3S", omega_s)
    prims = m1_basis(omega, omega44, extra)
    s = float(st.s.mid())
    mu, lam, ovl, points = quadrature_vectors(st, prims, order)
    t1 = time.time()
    S, T, V, W = components_pe_signed(prims, -1, workers)
    H = T - 2 * V + W
    nchk = ovl.shape[0]
    exact = np.array([[float(S[i, j].p) / float(S[i, j].q) for j in range(len(prims))] for i in range(nchk)])
    check1 = float(np.max(np.abs(ovl - exact)) / np.max(np.abs(exact)))
    om, (mun, lamn), info = el2_pl2.spectrum(H, S, st.energy, [list(mu), list(lam)])
    kcheck = [0.1, 10.0, 1000.0]
    direct = el3_pl3.direct_form(H, S, st.energy, mu, kcheck)
    spec = [float(np.sum(mun**2 / (om + k))) for k in kcheck]
    n5 = min(5, om.size)
    row = {"label": "convergence data (estimates); no value of E_L3", "omega_s": omega_s, "N_S": len(st.basis),
           "E": float(st.energy.mid()), "s": s, "omega": omega, "omega44": omega44, "extra": list(extra), "order": order,
           "points": points, "N": len(prims), "check1_overlap_quadrature_relative": check1,
           "check2_spectrum_minus_solve_relative": [a / b - 1 for a, b in zip(spec, direct)], "spectrum_info": info,
           "sum_ll": float(np.sum(lamn**2) / s), "sum_lm": float(np.sum(om * lamn**2) / s), "sum_mm": float(np.sum(mun**2) / s),
           "check4_mu_over_omega_lambda": [float(mun[i] / (om[i] * lamn[i])) for i in range(n5)],
           "omegas": [float(x) for x in om], "mu": [float(x) for x in mun], "lambda": [float(x) for x in lamn],
           "seconds": {"vectors": t1 - t0, "matrices and spectrum": time.time() - t1}}
    return row


def kpt_m1(row, ks):
    import numpy as np
    om, mu = np.array(row["omegas"]), np.array(row["mu"])
    ks = np.atleast_1d(np.asarray(ks, float))
    return ks * np.sum(mu**2 / (om + ks[:, None]), axis=1) / (2 * row["s"])


def row(args):
    r = build_row(args.omega_s, args.omega, args.order, args.workers, args.omega44, tuple(args.extra))
    for k in ("N", "points", "check1_overlap_quadrature_relative", "check2_spectrum_minus_solve_relative", "sum_ll",
              "sum_lm", "sum_mm", "check4_mu_over_omega_lambda", "seconds"):
        print(f"  {k}: {r[k]}", flush=True)
    print(f"  lowest omega {min(r['omegas']):.6f}, highest {max(r['omegas']):.3e}", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(r) + "\n")
    return 0


def verdict(y_big, y_prev, limit):
    """The reading of the docstring from y at k = 10 and 30 on the two largest rows."""
    agree = all(abs(a - b) <= 0.10 * abs(limit) for a, b in zip(y_big, y_prev))
    near = all(v < 0 and abs(v / limit - 1) <= 0.30 for v in y_big)
    far = all(abs(v / limit - 1) > 0.30 for v in y_big)
    if near and agree:
        return "in support"
    if far and agree:
        return "against"
    return "not resolved"


def read(args):
    import numpy as np
    rows = sorted((json.loads(pathlib.Path(f).read_text()) for f in args.files), key=lambda r: r["N"])
    num = json.loads((HERE / "el3_m1_number.json").read_text())
    bee = json.loads((HERE / "el3_tail_number.json").read_text())["B_ee"]
    target = {"ll": num["rows"][-1]["ll"], "lm": num["rows"][-1]["lm"], "mm": num["rows"][-1]["mm"]}
    a_m1 = num["A_M1"]
    lines = ["W3b item 1: the magnetic-dipole channel on exchange-symmetric P^e functions, 2^3S (ESTIMATES; a reading; no value)", "",
             f"  state alone: <l1|l1> = {target['ll']:.9f}, <l1|m1> = {target['lm']:.9f}, <m1|m1> = {target['mm']:.9f}; A_M1 = {a_m1:.9f}",
             f"  predicted limit of y(k) = sqrt(k) [kPt_M1(k) - A_M1]:  -B_ee = {-bee:.7f}", "",
             f"  {'row':>14s} {'N':>5s} {'check1':>8s} {'check2':>8s} {'sum ll/t-1':>11s} {'sum lm/t-1':>11s} {'sum mm/t-1':>11s} {'omega_min':>10s} {'omega_max':>10s}"]
    rec = {"B_M1 predicted": -bee, "A_M1": a_m1, "rows": []}
    ys = []
    for r in rows:
        name = f"S{r['omega_s']}_O{r['omega']}" + (f"_Q{r['omega44']}" if r.get("omega44") is not None else "") + ("_x" if r.get("extra") else "")
        lines.append(f"  {name:>14s} {r['N']:5d} {r['check1_overlap_quadrature_relative']:8.1e} "
                     f"{max(abs(v) for v in r['check2_spectrum_minus_solve_relative']):8.1e} {r['sum_ll'] / target['ll'] - 1:+11.2e} "
                     f"{r['sum_lm'] / target['lm'] - 1:+11.2e} {r['sum_mm'] / target['mm'] - 1:+11.2e} {min(r['omegas']):10.5f} {max(r['omegas']):10.3e}")
        kp = kpt_m1(r, KS_READ)
        y_state = np.sqrt(np.array(KS_READ)) * (kp - a_m1)
        y_own = np.sqrt(np.array(KS_READ)) * (kp - r["sum_mm"] / 2)
        ys.append((name, y_state, y_own))
        rec["rows"].append({"name": name, "N": r["N"], "kPt_M1": [float(v) for v in kp], "y with the state's A": [float(v) for v in y_state],
                            "y with the row's own A": [float(v) for v in y_own]})
    lines += ["", "  y(k) with the state's A_M1 (and with the row's own closure in brackets):",
              "  " + f"{'row':>14s} " + " ".join(f"{'k = %g' % k:>24s}" for k in KS_READ)]
    for name, y_state, y_own in ys:
        lines.append("  " + f"{name:>14s} " + " ".join(f"{a:+11.6f} ({b:+9.6f})" for a, b in zip(y_state, y_own)))
    lines.append("  " + f"{'predicted limit':>14s} " + " ".join(f"{-bee:+11.6f} {'':11s}" for _ in KS_READ))
    if len(ys) >= 2:
        i10, i30 = KS_READ.index(10.0), KS_READ.index(30.0)
        v = verdict([ys[-1][1][i10], ys[-1][1][i30]], [ys[-2][1][i10], ys[-2][1][i30]], -bee)
        rec["verdict"] = v
        lines += ["", f"  the reading fixed before the rows (y at k = 10 and 30, the two largest rows): {v}",
                  f"    y/limit - 1 on the largest row: {ys[-1][1][i10] / -bee - 1:+.1%} (k = 10), {ys[-1][1][i30] / -bee - 1:+.1%} (k = 30);"
                  f" the two largest rows differ there by {abs(ys[-1][1][i10] - ys[-2][1][i10]) / bee:.1%} and {abs(ys[-1][1][i30] - ys[-2][1][i30]) / bee:.1%} of the limit"]
    text = "\n".join(lines)
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text + "\n")
        pathlib.Path(args.out).with_suffix(".json").write_text(json.dumps(rec, indent=1) + "\n")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("derive")
    p.add_argument("--out")
    p = sub.add_parser("number")
    p.add_argument("--quick", action="store_true")
    p.add_argument("--out")
    p = sub.add_parser("labels")
    p.add_argument("--quick", action="store_true")
    p.add_argument("--from-json")
    p.add_argument("--out")
    p = sub.add_parser("labels-check")
    p.add_argument("--out")
    p = sub.add_parser("row")
    p.add_argument("--omega-s", type=int, default=8)
    p.add_argument("--omega", type=int, default=8)
    p.add_argument("--omega44", type=int)
    p.add_argument("--extra", nargs="*", default=[])
    p.add_argument("--order", type=int, default=12)
    p.add_argument("--workers", type=int, default=3)
    p.add_argument("--out")
    p = sub.add_parser("read")
    p.add_argument("files", nargs="+")
    p.add_argument("--out")
    args = ap.parse_args()
    return {"derive": derive, "number": number, "labels": labels, "labels-check": labels_check, "row": row, "read": read}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
