#!/usr/bin/env python3
"""Task R3 (W2), run 20: E_i of the alpha^6 m^2/M recoil correction of helium 2^3S (PYP16 =
arXiv:1610.04060v1, eq. label `Ei`): the regularizing functions, the cross sum and the perturbed
sum of the split of run 19 (recoil_e6_i.py, NOTES.md 25e),

    E_i = -E'_A + dN/dkappa + X_Y,      X_Y = 2 <Y psi|G'|D_R psi> = X_d - X_b,

with X_d = 2 <D_d psi|G'|D_R psi> (D_d: PYP16's label `62`), X_b = 2 <bracket psi|G'|D_R psi> (the
bracket of the stretching law), and N(t, kappa) = <D_R phi|G'|D_R phi> for the 2^3S state phi of
H(t, kappa) = (1 + t) T + V + kappa p1.p2, with the expression D_R kept (the energy of the atom at
rest inside it).

    python helium/w2/recoil_e6_i_cross.py --singular 6                       # cancellation at points (stored)
    python helium/w2/recoil_e6_i_cross.py --point 8 --order 8 --out FILE     # one point (t = kappa = 0)
    python helium/w2/recoil_e6_i_cross.py --point 8 --kappa 1/100 --out FILE # N at a perturbed state

**This module forms no value of E_i and compares nothing with a published number** (the rule and
the value are in recoil_e6_i_value.py). Everything numerical is an estimate (double-precision
quadrature; the matrices are exact).

1. The regularizing functions (`regularizer_terms`, `Pointwise`). Each sum <a|G'|b> converges slowly
   in the state's own basis when a psi or b psi is as singular as 1/r1^2 at a nucleus or 1/r12^3
   where the electrons meet. For any U, G'(H - E)U = -U' with U' = U - psi <psi|U>, so with
   g_a = (H - E) U_a
       <f_a|G'|f_b> = <f_a - g_a|G'|f_b - g_b> - <U_a'|f_b> + <U_a'|g_b> - <f_a|U_b'>
   for the exact state; U_a is chosen so that g_a holds the singular terms of f_a = (A - <A>) psi.
   Run 19 derived the terms of order 1/r1^2 at nucleus 1 for an unspecified function s
   (recoil_e6_i.nuclear_leading_terms; c the cosine between r1 and r2, c00' the derivative along the
   line r1 = 0, c10 = ds/dr1, c01 = ds/dr12):
       D_R s:  -(Z^2/4) c00 - (Z/4)(c10 + Z c00) + (Z/4) c c01
       D_d s:  (3Z/4) c c00'
       Y s:    (Z/2)(c10 + Z c00) + Z c [(3/4) c00' - (1/2) c01]
   and measured r12^3 Y psi -> -3 r12^3 D_R psi = +(3/2) psi where the electrons meet, with none for D_d.
   - u_lead = [r1hat.grad2 + r2hat.grad1 + Z r1hat.r2hat] psi tends to c [c00' + (c10 + Z c00)] - c01 at
     nucleus 1 (and the mirror at nucleus 2): for a state with the right cusp, c c00' plus a constant.
     -(1/2) lap1 of a function linear in r1hat is that function over r1^2 (run 6). So U_d = (3Z/4) u_lead.
     (r1hat.grad2 psi alone would do at nucleus 1, but at nucleus 2 it tends to -Z c psi; its mirror and
     Z r1hat.r2hat psi repair that.)
   - u_3 = [r1hat.grad1 + r2hat.grad2] psi tends to c10 - c c01 (run 8's third term is U3 = -(Z/4) u_3).
   - [H, mu/r12] psi = mu (rhat.grad1 - rhat.grad2) psi / r12^2 -> 2 mu psi/r12^3 for a triplet.
   So:  U_R = [(Z^2/2)(ln r1 + ln r2) - 1/(4 r12)] psi - (Z/4) u_3            (run 9),
        U_d = (3Z/4) u_lead,
        U_b = -(Z/2) u_3 - (3/4) psi/r12,          U_Y = U_d - U_b.
   The S-wave rest (Z/2)(c10 + Z c00)/r1^2 of Y and of the bracket vanishes for the exact state and
   gets no term. `singular_points` measures what each function minus its g leaves.
2. Perturbed states. For H(t, kappa) the same U_R needs factors, because the singular terms of
   D_R phi depend on the cusps of phi: at a nucleus d phi/d r1 = -Z phi/(1 + t), so the S-wave term is
   [-Z^2/2 + Z^2/(4 (1 + t))] phi/r1^2 and the logarithm's coefficient is Z^2 (1 + 2t)/(2 (1 + t)^2);
   u_3 is divided by 1 + t; where the electrons meet the relative kinetic energy is -(1 + t - kappa)
   lap_r and the cusp of a triplet is r/(4 (1 + t - kappa)), so (1/4) lap1 lap2 phi ->
   -(1/2) phi/((1 + t - kappa) r12^3) and mu = -1/(4 (1 + t - kappa)^2). `singular_points` checks these
   by the cancellation at points; with other powers the cancellation fails (a test).
3. `point` gives, for one basis and one (t, kappa): N by the plain sum and by the transformed one,
   and at t = kappa = 0 also X_d and X_b in four forms each (plain, one side transformed, the other
   side, both).
"""

import argparse
import json
import math
import pathlib
import sys
import time
from fractions import Fraction
from functools import lru_cache

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import recoil_e6_i as ri  # noqa: E402

MU_Y = 0.75        # U_Y holds MU_Y psi/r12 (U_b holds -MU_Y psi/r12)
MU_R = -0.25       # run 8's term of U_R
SLOPE_KAPPA = Fraction(7442, 10**6)      # <p1.p2> of 2^3S, for the shift of the eigenvalue solver only
SLOPE_T = Fraction(2175, 1000)           # <T> = -E, likewise


@lru_cache(maxsize=1)
def regularizer_terms():
    """On one primitive (SymPy), for u_lead = (r1hat.grad2 + r2hat.grad1) primitive/primitive + Z r1hat.r2hat
    and u_3 = (r1hat.grad1 + r2hat.grad2) primitive/primitive: the monomial terms of u, H u, T u and
    p1.p2 u (each as (operator (u primitive))/primitive), H = T + V, T = -(lap1 + lap2)/2, p1.p2 = -grad1.grad2."""
    import ea_pointwise as eap
    import spin_second_order as sso
    from pstate import _monomial_terms, _r1, _r2, _r12

    ops = dict(eap.generic_operators())
    ops.update(ri.generic_recoil_operators())
    Zs = sp.Integer(eap.Z)
    V = -Zs / _r1 - Zs / _r2 + 1 / _r12
    cosine = (_r1**2 + _r2**2 - _r12**2) / (2 * _r1 * _r2)
    us = {"lead": _r1**2 * eap.apply(ops["cross1"]) + _r2**2 * eap.apply(ops["cross2"]) + Zs * cosine,
          "three": _r1 * eap.apply(ops["rad1"]) + _r2 * eap.apply(ops["rad2"])}
    out = {}
    for name, u in us.items():
        u = sp.expand(u)
        kin = sp.expand(-(eap.apply(ops["lap1"], u) + eap.apply(ops["lap2"], u)) / 2)
        mix = sp.expand(-eap.apply(ops["mix"], u))
        out[name] = {key: sso._with_d(_monomial_terms(expr))
                     for key, expr in (("u", u), ("Hu", sp.expand(kin + V * u)), ("Tu", kin), ("ppu", mix))}
    return out


@lru_cache(maxsize=1)
def _recoil_terms():
    import spin_second_order as sso
    from pstate import _monomial_terms

    return {name: sso._with_d(_monomial_terms(expr)) for name, expr in ri.recoil_operators_on_primitive().items()}


def log_coefficient(Zn, t):
    """The coefficient of ln r1 + ln r2 in U_R for the state of (1 + t) T + V + kappa p1.p2 (docstring, 2)."""
    return Zn**2 * (1 + 2 * t) / (2 * (1 + t) ** 2)


def ee_coefficient(t, kappa):
    """The coefficient of 1/r12 in U_R for that state."""
    return MU_R / (1 + t - kappa) ** 2


class Pointwise:
    """The functions of the split at given points (double precision) for a 2^3S state of H(t, kappa).
    rest_energy: the energy of the atom at rest (inside D_R, D_d and the bracket). dE = <P^2/2> of the
    atom at rest (needed for D_d only). powers: (p_log, p_three, p_ee) overrides the factors of U_R, for
    the test that wrong factors fail: the logarithm's coefficient becomes Z^2/(2 (1 + t)^p_log), u_3 is
    divided by (1 + t)^p_three, and mu = MU_R/(1 + t - kappa)^p_ee."""

    def __init__(self, state, rest_energy, dE=0.0, t=0.0, kappa=0.0, powers=None):
        import ea_pointwise as eap
        import spin_second_order as sso

        self.eap, self.sso = eap, sso
        self.t, self.kappa, self.dE = float(t), float(kappa), float(dE)
        self.E0, self.E = float(rest_energy), float(state.energy.mid())
        self.pw = eap.PointwiseState(state)
        self.pw.energy = self.E0                         # D_R keeps the energy of the atom at rest
        psi = self.pw.psi
        self.wr = {name: psi.weights(rows) for name, rows in _recoil_terms().items()}
        self.wg = {name: {k: psi.weights(rows) for k, rows in d.items()} for name, d in regularizer_terms().items()}
        Zn = eap.Z
        if powers is None:
            self.lam, self.three, self.mu = log_coefficient(Zn, self.t), 1 / (1 + self.t), ee_coefficient(self.t, self.kappa)
        else:
            self.lam = Zn**2 / (2 * (1 + self.t) ** powers[0])
            self.three = 1 / (1 + self.t) ** powers[1]
            self.mu = MU_R / (1 + self.t - self.kappa) ** powers[2]

    def fields(self, a1, a2, a12, recoil=True):
        """{'psi', 'D_R', 'U_R', 'g_R'} and, with recoil (t = kappa = 0 only), {'D_d', 'b', 'U_d', 'g_d',
        'U_b', 'g_b'} at the points; g = (H(t, kappa) - E(t, kappa)) U."""
        sso, Zn, t, kappa = self.sso, self.eap.Z, self.t, self.kappa
        base = self.pw.fields(a1, a2, a12)
        vals = self.pw.psi.values(a1, a2, a12)
        comb = lambda wt: sso.Primitives.combine(vals, *wt, a1, a2, a12)
        psi = base["psi"]
        cross1, cross2 = comb(self.wr["cross1"]), comb(self.wr["cross2"])
        w3 = self.wg["three"]
        u3 = comb(w3["u"])
        hu3 = comb(w3["Hu"]) - self.E * u3                               # (H(t, kappa) - E) u_3
        if t:
            hu3 = hu3 + t * comb(w3["Tu"])
        if kappa:
            hu3 = hu3 + kappa * comb(w3["ppu"])
        ee = (base["rel1"] - base["rel2"]) / a12**2                      # [T, 1/r12] psi = -[p1.p2, 1/r12] psi (triplet)
        lam, mu = self.lam, self.mu
        g_log = (1 + t) * (-(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (base["rad1"] + base["rad2"]))
        if kappa:
            g_log = g_log - kappa * lam * (a1 * cross1 + a2 * cross2)    # kappa [p1.p2, lam ln r1 r2] psi
        out = {"psi": psi, "D_R": base["HA"],
               "U_R": (lam * (np.log(a1) + np.log(a2)) + mu / a12) * psi - 0.25 * Zn * self.three * u3,
               "g_R": g_log + (1 + t - kappa) * mu * ee - 0.25 * Zn * self.three * hu3}
        if not recoil:
            return out
        if t or kappa:
            raise ValueError("D_d and the bracket are formed for the atom at rest only")
        g = {name: comb(self.wr[name]) for name in ("mix", "v11", "v12", "v22", "v21")}
        V = -Zn / a1 - Zn / a2 + 1 / a12
        nuclear = -0.5 * (base["lap1"] + base["lap2"]) - g["mix"]        # (P^2/2) psi
        out["D_d"] = ((self.E0 - V) * (nuclear - self.dE * psi) + 0.75 * Zn * (cross1 + cross2)
                      + Zn * (g["v11"] + g["v12"] + g["v22"] + g["v21"]))
        out["b"] = ((0.5 * self.E0**2 - 0.5 * V**2) * psi - 0.5 * Zn * base["rad"] + 2 * base["oo"]
                    + 0.75 * base["lap1lap2"])
        wl = self.wg["lead"]
        ul = comb(wl["u"])
        out["U_d"] = 0.75 * Zn * ul
        out["g_d"] = 0.75 * Zn * (comb(wl["Hu"]) - self.E * ul)
        out["U_b"] = -0.5 * Zn * u3 - MU_Y * psi / a12
        out["g_b"] = -0.5 * Zn * hu3 - MU_Y * ee
        return out


def setup(omega, t=0, kappa=0, prec=512):
    """(rest state, state of H(t, kappa), exact matrices (S, H(t, kappa)), <P^2/2> of the rest state)."""
    import recoil_e5 as re5

    t, kappa = Fraction(t), Fraction(kappa)
    basis, comp, P2 = re5.matrices(omega)
    p1p2 = P2 / 2 - comp.T
    rest = re5.solve_at(basis, comp, p1p2, 0, SLOPE_KAPPA, prec=prec)
    dE = float(re5.form(rest, P2).mid()) / 2
    H = comp.T - 2 * comp.V + comp.W
    if t and kappa:
        raise ValueError("one perturbation at a time")
    if t:
        state = re5.solve_at(basis, comp, comp.T, t, SLOPE_T, prec=prec)
        H = H + re5.to_fmpq(t) * comp.T
    elif kappa:
        state = re5.solve_at(basis, comp, p1p2, kappa, SLOPE_KAPPA, prec=prec)
        H = H + re5.to_fmpq(kappa) * p1p2
    else:
        state = rest
    return rest, state, comp.S, H, dE


def singular_points(omega, t=0, kappa=0, radii=(1e-2, 1e-3, 1e-4), r2=2.0, centre=1.3, cosines=(1.0, 0.0, -1.0),
                    prec=512, powers=None):
    """What each function minus its g leaves at a nucleus and where the electrons meet (a measurement at
    points, estimates), for the state of H(t, kappa). The geometry is that of recoil_e6_i.singular_points.
    Per function A in (D_R; and at rest D_d, b, Y = D_d - b): at nucleus 1 d^2 A/psi, d^2 (A - g_A)/psi and
    d (A - g_A)/psi with d = r1; where the electrons meet d^3 A/psi, d^3 (A - g_A)/psi, d^2 (A - g_A)/psi
    with d = r12."""
    rest, state, _, _, dE = setup(omega, t, kappa, prec)
    at_rest = not (t or kappa)
    pt = Pointwise(state, float(rest.energy.mid()), dE, t=float(Fraction(t)), kappa=float(Fraction(kappa)), powers=powers)
    names = ("D_R", "D_d", "b", "Y") if at_rest else ("D_R",)
    out = {"omega": omega, "t": str(t), "kappa": str(kappa), "nucleus": [], "coalescence": []}

    def functions(a1, a2, a12):
        f = {k: v[0] for k, v in pt.fields(a1, a2, a12, recoil=at_rest).items()}
        pairs = {"D_R": (f["D_R"], f["g_R"])}
        if at_rest:
            pairs.update({"D_d": (f["D_d"], f["g_d"]), "b": (f["b"], f["g_b"]),
                          "Y": (f["D_d"] - f["b"], f["g_d"] - f["g_b"])})
        return f["psi"], pairs

    for c in cosines:
        for eps in radii:
            a1, a2 = np.array([eps]), np.array([r2])
            a12 = np.sqrt(a1**2 + a2**2 - 2 * a1 * a2 * c)
            psi, pairs = functions(a1, a2, a12)
            row = {"cos": c, "r1": eps}
            for k in names:
                A, g = pairs[k]
                row.update({f"d^2 {k}/psi": eps**2 * A / psi, f"d^2 ({k} - g)/psi": eps**2 * (A - g) / psi,
                            f"d ({k} - g)/psi": eps * (A - g) / psi})
            out["nucleus"].append(row)
    for c in cosines:
        if c == 0.0:
            continue                                     # psi vanishes to higher order there
        for eps in radii:
            a12 = np.array([eps])
            a1 = np.sqrt(centre**2 + eps**2 / 4 + centre * eps * c) * np.ones(1)
            a2 = np.sqrt(centre**2 + eps**2 / 4 - centre * eps * c) * np.ones(1)
            psi, pairs = functions(a1, a2, a12)
            row = {"cos": c, "r12": eps}
            for k in names:
                A, g = pairs[k]
                row.update({f"d^3 {k}/psi": eps**3 * A / psi, f"d^3 ({k} - g)/psi": eps**3 * (A - g) / psi,
                            f"d^2 ({k} - g)/psi": eps**2 * (A - g) / psi})
            out["coalescence"].append(row)
    return out


FUNCTIONS = ("D_R", "g_R", "D_d", "g_d", "b", "g_b")
PAIRS = (("psi", "psi"), ("psi", "D_R"), ("psi", "U_R"), ("psi", "g_R"), ("U_R", "D_R"), ("U_R", "g_R"))
PAIRS_RECOIL = tuple(p for A in ("d", "b") for p in (
    ("psi", f"U_{A}"), ("psi", f"g_{A}"), (f"U_{A}", "D_R"), (f"U_{A}", "g_R"), ("U_R", f"g_{A}"))) + (
    ("psi", "D_d"), ("psi", "b"), ("U_R", "D_d"), ("U_R", "b"))


def point_vectors(pt, basis, n=8, chunk=20000, recoil=True, extra=None):
    """The vectors <Phi_n|F> over `basis` for the functions F of `Pointwise.fields`, and the integrals
    <A|B> that the transformed sums need, at the points of ea_prime.log_rule(n), divided by 2 pi^2 like
    the solver's matrices. extra: {name: function(a1, a2, a12, fields) -> values} adds vectors and their
    integrals with psi, D_R and U_R (the known-answer test)."""
    sso = pt.sso
    prim = sso.Primitives.of_state(basis, np.ones(len(basis)), -1)
    r1, r2, r12, w = sso.quadrature_rule("log", n)
    names = [k for k in FUNCTIONS if recoil or k in ("D_R", "g_R")] + sorted(extra or {})
    vec = {k: np.zeros(len(basis)) for k in names}
    pairs = list(PAIRS) + (list(PAIRS_RECOIL) if recoil else [])
    pairs += [(a, b) for b in sorted(extra or {}) for a in ("psi", "D_R", "U_R")]
    sums = {p: 0.0 for p in pairs}
    for c0 in range(0, r1.size, chunk):
        sl = slice(c0, c0 + chunk)
        a1, a2, a12 = r1[sl], r2[sl], r12[sl]
        f = pt.fields(a1, a2, a12, recoil=recoil)
        for name, fun in (extra or {}).items():
            f[name] = fun(a1, a2, a12, f)
        pv = prim.values(a1, a2, a12)
        pv = pv[:, 0::2] - pv[:, 1::2]
        for k in names:
            vec[k] += pv.T @ (w[sl] * f[k])
        for a, b in pairs:
            sums[(a, b)] += float(np.sum(w[sl] * f[a] * f[b]))
    scale = 1 / (2 * math.pi**2)
    return {k: v * scale for k, v in vec.items()}, {f"{a}|{b}": v * scale for (a, b), v in sums.items()}


def reduced_bilinear(S, H, state, lefts, rights, prec=512):
    """({(l, r): <l'|G'|r'>/<psi|psi>}, {name: <psi|v>/<psi|psi>}, <psi|psi>, largest |<psi|G' r>|) with G' the
    reduced resolvent of the exact matrices (S, H) at the state's energy, in the state's own basis, and
    l' = l - psi <psi|l>/<psi|psi>; lefts and rights are {name: vector over the basis}."""
    import flint

    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in state.x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        A = Sa * state.energy - Ha + Sx * Sx.transpose()
        cols = {k: flint.arb_mat([[flint.arb(float(v))] for v in b]) for k, b in {**lefts, **rights}.items()}
        mean = {k: (xa.transpose() * b)[0, 0] / s for k, b in cols.items()}
        sol = {k: A.solve(cols[k] - Sx * mean[k]) for k in rights}
        ortho = max(abs(float(((Sx.transpose() * c)[0, 0] / s).mid())) for c in sol.values())
        out = {(l, r): float(((cols[l].transpose() * sol[r])[0, 0] / s).mid()) for l in lefts for r in rights}
        return out, {k: float(v.mid()) for k, v in mean.items()}, float(s.mid()), ortho
    finally:
        flint.ctx.prec = old


def sums_of(vec, sums, S, H, state, at_rest, prec=512):
    """The sums of one point from its vectors and integrals (`point_vectors`)."""
    s = sums["psi|psi"]

    def cov(a, b):                                       # <a'|b>/<psi|psi> with a' = a - <psi|a> psi
        key = f"{a}|{b}" if f"{a}|{b}" in sums else f"{b}|{a}"
        return sums[key] / s - (sums[f"psi|{a}"] / s) * (sums[f"psi|{b}"] / s)

    vectors = {"R": vec["D_R"], "Rt": vec["D_R"] - vec["g_R"]}
    if at_rest:
        vectors.update({"d": vec["D_d"], "dt": vec["D_d"] - vec["g_d"], "b": vec["b"], "bt": vec["b"] - vec["g_b"]})
    G, mean, s_exact, ortho = reduced_bilinear(S, H, state, vectors, {"R": vectors["R"], "Rt": vectors["Rt"]}, prec=prec)
    ur_fr, ur_gr = cov("U_R", "D_R"), cov("U_R", "g_R")
    row = {"norm_ratio": s / s_exact, "ortho_check": ortho,
           "mean_D_R": sums["psi|D_R"] / s, "mean_D_R_vector": mean["R"], "mean_g_R": sums["psi|g_R"] / s,
           "N_plain": G[("R", "R")], "N_second_order": G[("Rt", "Rt")], "U_R_f_R": ur_fr, "U_R_g_R": ur_gr,
           "N_transformed": G[("Rt", "Rt")] - 2 * ur_fr + ur_gr}
    if at_rest:
        for A, name in (("d", "D_d"), ("b", "b")):
            ua_fr, ua_gr, fa_ur = cov(f"U_{A}", "D_R"), cov(f"U_{A}", "g_R"), cov("U_R", name)
            row.update({f"mean_{name}": sums[f"psi|{name}"] / s, f"mean_g_{A}": sums[f"psi|g_{A}"] / s,
                        f"X_{A}_plain": 2 * G[(A, "R")],
                        f"X_{A}_right": 2 * (G[(A, "Rt")] - fa_ur),
                        f"X_{A}_left": 2 * (G[(A + "t", "R")] - ua_fr),
                        f"X_{A}_both": 2 * (G[(A + "t", "Rt")] - ua_fr + ua_gr - fa_ur),
                        f"X_{A}_second_order": 2 * G[(A + "t", "Rt")],
                        f"U_{A}_f_R": ua_fr, f"U_{A}_g_R": ua_gr, f"f_{A}_U_R": fa_ur,
                        f"U_R_g_{A}": cov("U_R", f"g_{A}")})
        for form in ("plain", "right", "left", "both"):
            row[f"X_Y_{form}"] = row[f"X_d_{form}"] - row[f"X_b_{form}"]
    return row


def point(omega, n=8, t=0, kappa=0, prec=512, log=print, save=None):
    """One point: N(t, kappa) plain and transformed; at t = kappa = 0 also X_d and X_b in four forms.
    save: an .npz file for the vectors and integrals (for `noise_test`)."""
    t0 = time.time()
    rest, state, S, H, dE = setup(omega, t, kappa, prec)
    at_rest = not (Fraction(t) or Fraction(kappa))
    pt = Pointwise(state, float(rest.energy.mid()), dE, t=float(Fraction(t)), kappa=float(Fraction(kappa)))
    vec, sums = point_vectors(pt, state.basis, n=n, recoil=at_rest)
    if save:
        np.savez(save, sums=json.dumps(sums), **vec)
    row = {"omega": omega, "N": len(state.basis), "quadrature_n": n, "t": str(t), "kappa": str(kappa),
           "E": state.energy.str(25, radius=False), "E_rest": rest.energy.str(25, radius=False), "dE": dE}
    row.update(sums_of(vec, sums, S, H, state, at_rest, prec=prec))
    row["seconds"] = round(time.time() - t0)
    text = f"  Omega = {omega} (N = {row['N']}), order {n}, t = {t}, kappa = {kappa}: N plain {row['N_plain']:.9f}, "
    text += f"transformed {row['N_transformed']:.9f}"
    if at_rest:
        text += (f"; X_Y plain {row['X_Y_plain']:.9f}, right {row['X_Y_right']:.9f}, left {row['X_Y_left']:.9f}, "
                 f"both {row['X_Y_both']:.9f}; X_b both {row['X_b_both']:.9f}")
    log(text + f" ({row['seconds']} s)")
    return row


def noise_test(omega, path, t=0, kappa=0, eps=1e-15, draws=3, seed=20261216, prec=512):
    """The stored vectors of one point (`point(..., save=path)`), each element multiplied by 1 + eps xi with
    xi standard normal: the largest change of N_transformed (and of X_Y with both sides transformed, at
    rest) over `draws` draws. eps = 1e-15 is the size of double-precision rounding in the vectors."""
    rest, state, S, H, _ = setup(omega, t, kappa, prec)
    at_rest = not (Fraction(t) or Fraction(kappa))
    data = np.load(path)
    sums = json.loads(str(data["sums"]))
    vec = {k: data[k] for k in data.files if k != "sums"}
    keys = ["N_transformed"] + (["X_Y_both"] if at_rest else [])
    base = sums_of(vec, sums, S, H, state, at_rest, prec=prec)
    rng = np.random.default_rng(seed)
    out = {"omega": omega, "t": str(t), "kappa": str(kappa), "eps": eps, "draws": draws,
           "base": {k: base[k] for k in keys}, "changes": {k: [] for k in keys}}
    for _ in range(draws):
        noisy = {k: v * (1 + eps * rng.standard_normal(v.shape)) for k, v in vec.items()}
        row = sums_of(noisy, sums, S, H, state, at_rest, prec=prec)
        for k in keys:
            out["changes"][k].append(row[k] - base[k])
    out["largest"] = {k: max(abs(v) for v in out["changes"][k]) for k in keys}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--singular", type=int, help="the cancellation at the singular points, at this Omega")
    parser.add_argument("--point", type=int, help="one point at this Omega")
    parser.add_argument("--order", type=int, default=8)
    parser.add_argument("--t", default="0")
    parser.add_argument("--kappa", default="0")
    parser.add_argument("--out", help="file for the point, or for the singular points")
    parser.add_argument("--vectors", help="with --point: store the vectors here (.npz); with --noise: read them")
    parser.add_argument("--noise", type=int, help="the noise test on the stored vectors of a point at this Omega")
    args = parser.parse_args()
    if args.singular:
        out = singular_points(args.singular, t=Fraction(args.t), kappa=Fraction(args.kappa))
        out["label"] = ("recoil_e6_i_cross.singular_points: what D_R psi, D_d psi, the bracket and Y psi of helium 2^3S "
                        "leave, each minus its regularizing g, at a nucleus (r2 = 2) and where the electrons meet "
                        "(midpoint at 1.3 from the nucleus); a measurement at points, estimates")
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        for key in ("nucleus", "coalescence"):
            for row in out[key]:
                print(key, " ".join(f"{k}={v:.5g}" for k, v in row.items()))
        return
    if args.noise:
        out = noise_test(args.noise, args.vectors, t=Fraction(args.t), kappa=Fraction(args.kappa))
        out["label"] = ("recoil_e6_i_cross.noise_test: the sums of one point again with relative noise on its stored "
                        "vectors (a rounding test; estimates)")
        print(json.dumps(out))
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")
        return
    if args.point:
        row = point(args.point, n=args.order, t=Fraction(args.t), kappa=Fraction(args.kappa), save=args.vectors)
        row["label"] = ("recoil_e6_i_cross.point: one point of the sums of E_i's split for helium 2^3S (estimates; "
                        "no value by itself; nothing compared)")
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(row, indent=1) + "\n")


if __name__ == "__main__":
    main()
