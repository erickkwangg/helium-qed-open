#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3b (NOTES 45b step 3, 48f): chi of delta H_3 at photon mass (scheme R2) from its own
amplitude.

    python helium/w5/d1_chi_mu_hard.py            # writes d1_chi_mu_hard.json and d1_chi_mu_hard_output.txt
    python helium/w5/d1_chi_mu_hard.py --order 0  # a quick run through lambda^0 only; writes nothing

Pushed before its output. No printed value is read. Code: step 2's amplitude (d1_chi_hard.py: the four diagrams,
traces with t, u1, u2, u3, k, the exact tree propagators, the division by p2^2 - 1), step 2b's relabelling
(d1_chi_sym.py) and step 3a's photon-mass integral table, form factors and self-energy (d1_chi_mu_engine.py), all
imported unchanged. Units: alpha/pi, m = 1; the photon propagator -i g/(k^2 - mu^2); D = 4 - 2 eps for the
ultraviolet poles only; mu -> 0 with O(mu) dropped; ln_mu = ln(mu/m).

What changes from step 2: every loop integral is step 3a's J_mu expansion, a dict of components (power of mu,
mu^(-2 eps), Gamma(1/2 + eps)/Gamma(1 + eps)), each with a coefficient exact in eps. Everything after the integrals
is linear, so each component is carried separately: the counterterms dm, dZ and the subtracted form factors (step 3a's
form_factor_components, exact in eps per component, F1 through Q^2 and F2 through Q^1 as in step 2), the division by
p2^2 - 1, and the symmetrization p2 -> p1 + p3 - p2 (46c). Each component is Lorentz invariant on its own, since the
functions of mu it multiplies are independent, so the division can be checked per component. The components are
summed and expanded in eps only at the end.

What is read off: the symmetrized lam^2 kernel per component. Its mu^0 part (ln_mu and constant, through eps^0) is
chi_R2 times q1.q2 if it has that form. Terms with negative powers of mu are recorded with their structure (45b:
the counterparts of the higher orders in binding/mu that R2's NRQED soft regions drop). 45b: if any of them has the
structure q1.q2, the design is revisited before chi_R2 is read; check 7 is that gate, and the JSON marks chi_R2 as
gated when it fails.

Checks (all must pass; the JSON records each):
  1. T^(0)'s numerator is 2 at lam^0 (as step 2);
  2. the Ward identity at photon mass: dZ = -F1(0)_unren per component (exact in eps);
  3. no pole left: per component, the subtracted vertices' numerators vanish at p2^2 = 1 and the renormalized
     self-energy's to second order (the off-shell vertex check at photon mass);
  4. no lam^1 part in any component, and no lam^0 part in the mu^0 components (the lam^0 parts with negative powers
     of mu are recorded);
  5. the mu^0 part of the symmetrized lam^2 kernel is a multiple of q1.q2, exactly through eps^0;
  6. its ln_mu coefficient is 2 chi_{-1} = -2/3 (45b; chi_{-1} = -1/3 from step 2b, our own; the rule of F1');
  7. the gate of 45b: no negative-power component of the symmetrized lam^2 kernel has the structure q1.q2 (each is
     tested: a nonzero multiple of q1.q2, or containing one, fails);
  8. the reading at rest (p1 = p3 = 0, no symmetrization; chi = -(the s22 coefficient)) gives the same mu^0 part;
  9. negative controls: F2 of the wrong sign leaves V1's pole in some component; the soft region left out of every
     integral (the hard region alone) brings back d dimensions' chi pole -1/(3 eps) at mu^0 with no ln_mu.
"""

import argparse
import json
import pathlib
import sys
import time
from functools import lru_cache

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_engine as eng  # noqa: E402
import d1_chi_hard as hard  # noqa: E402  (step 2: traces, diagrams, division by W)
import d1_chi_mu_engine as me  # noqa: E402  (step 3a: J_mu, components, form factors, self-energy at photon mass)
import d1_chi_sym as sym  # noqa: E402  (step 2b: the relabelling)

eps, D = eng.eps, eng.D
kk, kt = eng.kk, eng.kt
lam, Es, W = hard.lam, hard.Es, hard.W
KU = hard.KU
s11, s22, s12, s13, s23 = hard.SYMS
SYMS, Q1Q2 = hard.SYMS, hard.Q1Q2
L = me.L
B0s = sp.Symbol("B0s")
HARD_ONLY = {"flag": False}


@lru_cache(maxsize=None)
def scalar_int_mu(i, j, n, a0, b0, hard_only):
    """int_J kk^i kt^j (kk - kt^2)^n / ((kk - mu^2)^a0 B0^b0) / Gamma(1 + eps), divided by prod_{m<n} (D - 1 + 2m),
    through mu^0, as a tuple of ((p, m, r), coefficient). Step 2's scalar_int with step 3a's J_mu."""
    red = sp.expand(kk ** i * ((kk - B0s) / 2) ** j * (kk - ((kk - B0s) / 2) ** 2) ** n)
    tot = {}
    for (ii, jj), cc in sp.Poly(red, kk, B0s).terms():
        for r in range(ii + 1):
            a_, b_ = a0 - r, b0 - jj
            shift = 2 * (ii - r)
            me.ms_add(tot, me.J_mu(a_, b_, me.PMAX - shift, hard_only), factor=cc * sp.binomial(ii, r) * me.sgn(a_ + b_),
                      shift=shift)
    den = sp.Integer(1)
    for m in range(n):
        den *= (D - 1 + 2 * m)
    items = []
    for k, v in tot.items():
        v = sp.cancel(v / den)
        if v != 0:
            items.append((k, v))
    return tuple(sorted(items))


def k_int_mu(expr, a0, b0):
    """Step 2's k_int at photon mass: {(p, m, r): coefficient}."""
    expr = sp.expand(expr)
    if expr == 0:
        return {}
    tot = {}
    for (i, j, a, b, c), cc in sp.Poly(expr, kk, kt, KU[1], KU[2], KU[3]).terms():
        if (a + b + c) % 2:
            continue
        me.ms_add(tot, scalar_int_mu(i, j, (a + b + c) // 2, a0, b0, HARD_ONLY["flag"]),
                  factor=cc * hard.pairing(a, b, c))
    return tot


def loop_mu(num, props, order):
    """Step 2's loop with k_int_mu: (1/4) int_J num / ((k^2 - mu^2) prod_i ((p_i - k)^2 - 1)) through lam^order."""
    e1 = hard.E_series(order) - 1
    X = [2 * (e1 * kt + lam * KU[i]) - wi for i, wi in props]
    np_ = len(props)

    def tuples(k, m):
        if k == 0:
            yield ()
            return
        for a in range(m + 1):
            for rest in tuples(k - 1, m - a):
                yield (a,) + rest
    total = {}
    for m in range(order + 1):
        fac = 0
        for tup in tuples(np_, m):
            if sum(tup) != m:
                continue
            term = sp.Integer(1)
            for x, n in zip(X, tup):
                term *= x ** n
            fac += term
        fac = hard.trunc(fac, order)
        integrand = hard.trunc(sp.expand(num * fac), order)
        if integrand == 0:
            continue
        me.ms_add(total, k_int_mu(integrand, 1, np_ + m))
    return {k: sp.expand(sp.Rational(1, 4) * v) for k, v in total.items()}


def raw_pieces(order, hard_only=False):
    HARD_ONLY["flag"] = hard_only
    raw = {}
    nN, nS = order + 2, order + 4
    w2 = lam ** 2 * (s22 - s11)
    on = sp.Integer(0)
    raw.update(order=order, nN=nN, nS=nS)
    # step 3a's form factors per component (exact in eps): F1 through Q^2, F2 through Q^1, as step 2
    comps, _, _ = me.form_factor_components(6, hard_only=hard_only)
    raw["F10"] = {k: v[0][0] for k, v in comps.items() if v[0][0] != 0}
    f1 = {k: [sp.Integer(0), v[0][1], v[0][2]] for k, v in comps.items()}
    f2 = {k: [v[1][0], v[1][1]] for k, v in comps.items()}
    raw["N0"] = hard.subs_E(sp.Rational(1, 8) * hard.tr_el(eng.product(hard.pslash(1), hard.G0, hard.pslash(2), hard.G0,
                                                                         hard.pslash(3))), nN)
    num = sp.Rational(1, 8) * hard.tr_el(eng.product(hard.pslash(1), eng.gam("nu"), hard.pslash(1, True), hard.G0,
                                                     hard.pslash(2, True), eng.gam("nu"), hard.pslash(2), hard.G0,
                                                     hard.pslash(3)))
    raw["V1"] = loop_mu(hard.subs_E(num, nN), [(1, on), (2, w2)], nN)
    for sg in (1, -1):
        raw[f"FF1_{sg}"] = {k: hard.subs_E(sp.Rational(1, 8) * hard.tr_el(eng.product(
            hard.pslash(1), hard.G_vertex(1, 2, f1[k], f2[k], sg), hard.pslash(2), hard.G0, hard.pslash(3))), nN)
            for k in comps}
    num = sp.Rational(1, 8) * hard.tr_el(eng.product(hard.pslash(1), hard.G0, hard.pslash(2), eng.gam("nu"),
                                                     hard.pslash(2, True), hard.G0, hard.pslash(3, True),
                                                     eng.gam("nu"), hard.pslash(3)))
    raw["V2"] = loop_mu(hard.subs_E(num, nN), [(2, w2), (3, on)], nN)
    raw["FF2"] = {k: hard.subs_E(sp.Rational(1, 8) * hard.tr_el(eng.product(
        hard.pslash(1), hard.G0, hard.pslash(2), hard.G_vertex(2, 3, f1[k], f2[k], 1), hard.pslash(3))), nN)
        for k in comps}
    # the self-energy at photon mass through w^3 (step 3a), renormalized per component
    nw = nS // 2
    Ac, Bc = me.self_energy_mu(nw) if not hard_only else self_energy_hard_only(nw)
    dm = me.combine((1, Ac[0]), (1, Bc[0]))
    dZ = me.combine((1, Ac[0]), (2, Ac[1]), (2, Bc[1]))
    AR = [me.combine((1, Ac[0]), (-1, dZ))] + Ac[1:]
    BR = [me.combine((1, Bc[0]), (-1, dm), (1, dZ))] + Bc[1:]
    asym, bsym = sp.symbols("a_sig b_sig")
    numS = sp.expand(sp.Rational(1, 8) * hard.tr_el(eng.product(hard.pslash(1), hard.G0, hard.pslash(2),
                                                                eng.vec(t=asym * Es, u2=asym * lam, m=bsym),
                                                                hard.pslash(2), hard.G0, hard.pslash(3))))
    cA, cB = numS.coeff(asym), numS.coeff(bsym)
    keys = set().union(*[set(x) for x in AR + BR])
    raw["SE"] = {}
    for k in keys:
        Aw = sum(AR[n].get(k, 0) * w2 ** n for n in range(nw + 1))
        Bw = sum(BR[n].get(k, 0) * w2 ** n for n in range(nw + 1))
        val = hard.subs_E(sp.expand(cA * Aw + cB * Bw), nS)
        if val != 0:
            raw["SE"][k] = val
    raw.update(dm=dm, dZ=dZ)
    num = sp.Rational(1, 8) * hard.tr_el(eng.product(hard.pslash(1), eng.gam("nu"), hard.pslash(1, True), hard.G0,
                                                     hard.pslash(2, True), hard.G0, hard.pslash(3, True),
                                                     eng.gam("nu"), hard.pslash(3)))
    raw["B"] = loop_mu(hard.subs_E(num, order), [(1, on), (2, w2), (3, on)], order)
    HARD_ONLY["flag"] = False
    return raw


def self_energy_hard_only(nw):
    """For control 9 only: step 3a's self-energy with the hard region alone (no soft terms)."""
    saved = me.k_integral_mu
    me.k_integral_mu = lambda poly, a0, b0, pmax=me.PMAX, hard_only=False, odd_sign=1: saved(poly, a0, b0, pmax, True)
    try:
        return me.self_energy_mu(nw)
    finally:
        me.k_integral_mu = saved


def assemble(raw, signF2=1):
    """T^(1) per component through lam^order, the exact propagators divided out (checked exact per component)."""
    order, nN, nS = raw["order"], raw["nN"], raw["nS"]
    keys = set(raw["V1"]) | set(raw["V2"]) | set(raw["SE"]) | set(raw["B"]) | set(raw["F10"])
    total, pieces_all, ok = {}, {}, {"V1": True, "V2": True, "SE": True}
    for k in sorted(keys):
        F10 = raw["F10"].get(k, 0)
        V1n = sp.expand(raw["V1"].get(k, 0) - F10 * raw["N0"] - raw[f"FF1_{signF2}"].get(k, 0))
        V2n = sp.expand(raw["V2"].get(k, 0) - F10 * raw["N0"] - raw["FF2"].get(k, 0))
        cV1, cV2 = hard.lam_coeffs(V1n, nN), hard.lam_coeffs(V2n, nN)
        cSE = hard.lam_coeffs(raw["SE"].get(k, sp.Integer(0)), nS)
        qV1, o1 = hard.divide_by_W(cV1, 1)
        qV2, o2 = hard.divide_by_W(cV2, 1)
        qSE, oS = hard.divide_by_W(cSE, 2)
        o1 = o1 and all(sp.cancel(cV1[n]) == 0 for n in range(2))
        o2 = o2 and all(sp.cancel(cV2[n]) == 0 for n in range(2))
        oS = oS and all(sp.cancel(cSE[n]) == 0 for n in range(4))
        ok["V1"], ok["V2"], ok["SE"] = ok["V1"] and o1, ok["V2"] and o2, ok["SE"] and oS
        pieces = {"B": hard.lam_coeffs(raw["B"].get(k, sp.Integer(0)), order),
                  "V1": [qV1[n + 2] for n in range(order + 1)],
                  "V2": [qV2[n + 2] for n in range(order + 1)],
                  "SE": [qSE[n + 4] for n in range(order + 1)]}
        tot = [sp.expand(sum(pieces[p][n] for p in pieces)) for n in range(order + 1)]
        if any(sp.cancel(x) != 0 for x in tot):
            total[k] = tot
        pieces_all[k] = pieces
    return total, pieces_all, ok


def structure(expr):
    """For a linear form in the five symbols: (is it c q1.q2, c, does it contain a q1.q2 part)."""
    co, is_lin = hard.linear_form(expr)
    c = co["s12"]
    multiple = is_lin and sp.cancel(sp.expand(expr) - c * Q1Q2) == 0
    return multiple, c, co


def mu0_series(comp):
    return me.mu0_laurent(comp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=2)
    args = ap.parse_args()
    order = args.order
    t0 = time.time()
    raw = raw_pieces(order)
    total, pieces, pole_free = assemble(raw)
    checks = {}
    checks["1_T0_numerator_is_2_at_lam0"] = sp.simplify(sp.expand(raw["N0"]).subs(lam, 0) - 2) == 0
    ward = me.combine((1, raw["dZ"]), (1, raw["F10"]))
    checks["2_Ward_dZ_equals_minus_F1(0)_per_component"] = ward == {}
    checks["3_no_pole_left_per_component"] = all(pole_free.values())
    lam1_zero = all(sp.cancel(v[1]) == 0 for v in total.values()) if order >= 1 else True
    lam0_mu0 = all(sp.cancel(v[0]) == 0 for k, v in total.items() if k[0] == 0)
    lam0_neg = {str(k): str(sp.factor(v[0])) for k, v in total.items() if k[0] < 0 and sp.cancel(v[0]) != 0}
    checks["4_no_lam1_and_no_lam0_at_mu0"] = lam1_zero and lam0_mu0
    res = {"order": order, "seconds": round(time.time() - t0, 1), "components": [str(k) for k in total],
           "lam0_negative_power_parts": lam0_neg, "pole_free": pole_free}
    if order < 2:
        print(json.dumps(res, indent=1, default=str), {k: bool(v) for k, v in checks.items()})
        return 0

    K = {k: v[2] for k, v in total.items()}
    Ksym = {k: sp.expand((v + sym.relabel(v)) / 2) for k, v in K.items()}
    # the mu^0 part: hard (0,0,0) and soft (0,1,0) components, summed and expanded in eps
    struct0 = {}
    chi_comp = {}
    ok5 = True
    for k in ((0, 0, 0), (0, 1, 0)):
        if k in Ksym:
            mult, c, co = structure(Ksym[k])
            struct0[str(k)] = {"multiple_of_q1q2": bool(mult), "coefficients": {a: str(sp.factor(b)) for a, b in co.items()}}
            chi_comp[k] = c
            ok5 = ok5 and mult
    # also test the summed mu^0 kernel through eps^0 (the components may combine)
    lin_mu0 = {str(s_): me.mu0_laurent({k: sp.cancel(sp.expand(Ksym[k]).coeff(s_)) for k in ((0, 0, 0), (0, 1, 0))
                                        if k in Ksym}) for s_ in SYMS}
    chi_R2 = sp.expand(lin_mu0["s12"])
    sum_mult = (sp.expand(lin_mu0["s11"]) == 0 and sp.expand(lin_mu0["s13"] + chi_R2) == 0
                and sp.expand(lin_mu0["s22"] + chi_R2) == 0 and sp.expand(lin_mu0["s23"] - chi_R2) == 0)
    checks["5_mu0_symmetrized_kernel_is_chi_q1.q2"] = bool(sum_mult)
    checks["6_ln_mu_coefficient_is_2_chi_m1"] = sp.expand(chi_R2.coeff(L) + sp.Rational(2, 3)) == 0 and \
        sp.expand(chi_R2).coeff(eps, -1) == 0
    # the negative powers: per component, structure after symmetrization, at eps = 0
    neg = {}
    gate = True
    for k, v in Ksym.items():
        if k[0] >= 0:
            continue
        val = {}
        for s_ in SYMS:
            c = sp.cancel(sp.expand(v).coeff(s_))
            ser = sp.series(c, eps, 0, 1).removeO()
            val[str(s_)] = sp.cancel(ser.coeff(eps, 0)) * (sp.sqrt(sp.pi) if k[2] else 1)
            if sp.cancel(ser.coeff(eps, -1)) != 0:
                val[str(s_) + "_pole"] = sp.cancel(ser.coeff(eps, -1))
        form = sp.expand(sum(val.get(str(s_), 0) * s_ for s_ in SYMS))
        qpart = val.get("s12", 0)
        has_q = sp.cancel(qpart) != 0
        neg[str(k)] = {"at_eps0": {a: str(b) for a, b in val.items()}, "q1q2_coefficient": str(qpart),
                       "is_multiple_of_q1q2": bool(sp.cancel(form - qpart * Q1Q2) == 0 and has_q)}
        gate = gate and not has_q
    checks["7_gate_no_negative_power_q1.q2_part"] = gate
    # the reading at rest, no symmetrization
    rest = {k: sp.cancel(-sp.expand(v.subs({s11: 0, s12: 0, s13: 0, s23: 0})).coeff(s22))
            for k, v in K.items() if k[0] == 0}
    chi_rest = me.mu0_laurent(rest)
    checks["8_reading_at_rest_agrees"] = sp.expand(chi_rest - chi_R2) == 0

    # negative controls
    _, _, pc = assemble(raw, signF2=-1)
    c_sign = not pc["V1"]
    rawH = raw_pieces(order, hard_only=True)
    totH, _, _ = assemble(rawH)
    KH = {k: sp.expand((v[2] + sym.relabel(v[2])) / 2) for k, v in totH.items()}
    chiH = me.mu0_laurent({k: sp.cancel(sp.expand(v).coeff(s12)) for k, v in KH.items() if k[0] == 0})
    c_hard = sp.expand(chiH.coeff(eps, -1) + sp.Rational(1, 3)) == 0 and not chiH.has(L)
    checks["9_negative_controls_fail"] = bool(c_sign and c_hard)
    checks = {k: bool(v) for k, v in checks.items()}

    gated = not checks["7_gate_no_negative_power_q1.q2_part"]
    out = {
        "stage": "W5 D1 part 2, step 3b (NOTES 45b step 3, 48f): chi of delta H_3 at photon mass from its own amplitude",
        "units": "alpha/pi; photon mass mu, mu -> 0 with O(mu) dropped, ln_mu = ln(mu/m), m = 1; D = 4 - 2 eps for the "
                 "ultraviolet poles only; (4 pi)^eps Gamma(1 + eps) pulled out; T^(1) = chi q1.q2 at lam^2",
        "method": "step 2's amplitude (Feynman gauge, on-shell scheme, exact tree propagators, form factors subtracted) "
                  "with step 3a's J_mu; every component (power of mu, mu^(-2 eps), Gamma(1/2 + eps)) carried "
                  "separately through the division by p2^2 - 1 and step 2b's symmetrization",
        "chi_R2_mu0_through_eps0": str(chi_R2),
        "chi_R2_gated_by_check_7": gated,
        "chi_at_rest_mu0_through_eps0": str(chi_rest),
        "mu0_components_structure": struct0,
        "mu0_symmetrized_kernel_through_eps0": {a: str(b) for a, b in lin_mu0.items()},
        "negative_power_parts_symmetrized_lam2": neg,
        "lam0_negative_power_parts": lam0_neg,
        "renormalization": {"dm_mu0": str(me.mu0_laurent(raw["dm"])), "dZ_mu0": str(me.mu0_laurent(raw["dZ"]))},
        "negative_controls": {"F2_wrong_sign_V1_pole_free": bool(pc["V1"]), "hard_region_alone_chi_mu0": str(chiH)},
        "pole_free": {k: bool(v) for k, v in pole_free.items()},
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_engine.py, d1_chi_hard.py, d1_chi_sym.py, d1_chi_mu_engine.py (imported "
                   "unchanged; step 3a's form factors and self-energy recomputed here, exact in eps per component)"],
    }
    secs = round(time.time() - t0, 1)
    lines = ["W5 stage D1 part 2, step 3b: chi of delta H_3 at photon mass from its own amplitude (NOTES 45b, 48f)",
             "Units: " + out["units"], "",
             f"  mu^0 part of the symmetrized lam^2 kernel (through eps^0): {out['mu0_symmetrized_kernel_through_eps0']}",
             f"  chi_R2 (mu^0, through eps^0): {chi_R2}   gated by check 7: {gated}",
             f"  reading at rest: {chi_rest}",
             f"  negative-power parts (symmetrized, lam^2): {json.dumps(neg)}",
             f"  lam^0 negative-power parts: {lam0_neg}",
             f"  dm, dZ (mu^0): {out['renormalization']}",
             f"  negative controls: {out['negative_controls']}", ""]
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    print("\n".join(lines))
    print(f"({secs} s)")
    (HERE / "d1_chi_mu_hard.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    (HERE / "d1_chi_mu_hard_output.txt").write_text("\n".join(lines) + "\n")
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
