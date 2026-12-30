#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 2b: the massive radiative photon's longitudinal and scalar modes in E_M, from
current conservation with the field-dressed Hamiltonian, set beside run 33's targets (NOTES 42g item 2, 43).
Internal: no printed value is read.

    python helium/w5/d10_r2_em_ls.py   # writes d10_r2_em_ls.json and _output.txt (seconds)

Run 33 left one constant open in R2's pi q block: the longitudinal and scalar (LS) modes of the radiative photon in
E_M must give -2/9 in E_M's six orderings at photon mass mu << q (part 2a', d10_r2_em_dropped.json), or, the same
statement in the other bookkeeping, +2/9 in the soft region q << mu that D5's kept terms bring (part 2a,
d10_r2_em_soft_transverse.json).

Rule, fixed before the output existed:
  1. Current conservation with the field-dressed H. H = sum_a (1/2)(p_a - e A(r_a, phi))^2 + V(r1, r2) + H_f, with
     A a generic vector function of the electron's position and of a field coordinate phi (the transverse exchange
     field; field operators commute with electron operators), H_f = -(1/2) d_phi^2 + W(phi). Pointwise on a generic
     test function of (r1, r2, phi): (a) v2 = i[H, r2] = p2 - e A(r2, phi); (b) e^{-i t k.r2} H e^{i t k.r2} =
     H + t k.v2 + t^2 k^2/2 exactly (no t^3 term), electron 1's coupling, the seagulls and H_f included. So step 1's
     LS kernel e^2/(2 omega) <rho^+ F(X) rho>, F = -(X - omega)/k^2 - (mu^2/k^2)/(X + omega), rho = e^{i k.r2}, holds
     for the full system with D1 = k.v2 and D2 = k^2/2 (step 3b checked the same for the instantaneous orbit-orbit
     form, D2 = 0; its function bch_checks is rerun here).
  2. F's first part is state-independent: <rho^+ X rho> = <D1> + k^2/2, and <D1> = i<[H, k.r2]> = 0 in a stationary
     state (exact matrix model). Of (X + D1 + D2)^3 only D1 X D1 survives at order k^2 (step 3b's words_k2).
  3. The 1/6 rule. The transverse soft term and the LS soft term are linear in the same tensor M^ij = <v2^i X v2^j>
     (X-linear term of the radiative resolvent; the shift e^{-ik.r2}(eps.v2) = (eps.v2)e^{-ik.r2} needs eps.k = 0):
     transverse e^2/(2 omega^3) delta_perp^ij M^ij, LS e^2 mu^2/(2 k^2 omega^5) k^i k^j M^ij. With the averages 2/3
     and 1/3 (step 1's polarization_averages) and int_0^K k^2/omega^3 dk = ln(2K/mu) - 1, int_0^oo mu^2 k^2/omega^5 dk
     = 1/3: LS = (1/6) x the coefficient of ln(2K/mu) in the transverse term, for any M. Checked against step 1
     (1/3 -> 1/18) and step 3b (2/3 per unit <v.X v> -> 1/9).
  4. Regions of E_M's six orderings (per unit of D5's kept operator, the radiative photon's measure 1/(2 omega)
     included): kept term -2/(k1^2 (k1 + omega))/(2 omega), dropped term -2/(k1 omega^2)/(2 omega) (part 2a', NOTES
     42h). The soft term is the coefficient of 1/omega^3:
     (a) q << mu (expansion in k1/omega): kept + dropped have no 1/omega^3 term, so the six orderings' transverse soft
         region is 0 and, by item 3 with the same M, so is their LS soft region;
     (b) mu << q (expansion in omega/k1, the exchange photon hard): the kept term has no 1/omega^3 term, the dropped
         term is homogeneous (the same in both regions). So the mu-free LS part, which only k2 ~ mu can give (it
         carries mu^2; scaling checks: mu^2 int k^2/omega^4 and mu^2 int 1/omega^2 vanish as mu -> 0,
         mu^2 int k^2/omega^5 does not), is the dropped term's partner: (1/6) x its ln(2K/mu) coefficient, which is
         minus T_M's (d10_r2_em_soft_transverse.json).
  5. Bookkeeping 1 (six orderings at photon mass, mu << q): E_M = part 2a''s transverse value + item 4b's LS, set
     beside U (step 5a, d10_r2_em_cutoff.json). Bookkeeping 2 (kept terms, soft region q << mu): the kept terms' LS
     soft part = item 4a's 0 minus the dropped term's partner, set beside part 2a's L_M; then 4 S = T_M + LS.
  Negative controls: transverse modes alone (bookkeeping 1 misses U by 2/9); step 1's kernel with the wrong sign of
  A0 (its residue at mu = 0 is not zero, so F's first part would not be state-independent); the longitudinal mode
  given the transverse average 2/3 instead of 1/3 (another ratio); the current without the exchange field, k.p2,
  which is not D1 for the field-dressed H (the seagull with the exchange field is needed).
Not covered (a reading, NOTES 43): that the six orderings' mu-free LS part at mu << q is the effective theory's soft
term, with the exchange photon integrated out (item 4b's scalings show only k2 ~ mu can contribute, and there the
states with an exchange photon have X ~ k1 >> omega); which part of E_L the dropped term's k2 << q region matches.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d10_r2_hydrogen as h1  # noqa: E402
import d10_r2_l12_soft as l12  # noqa: E402


def load(name):
    return json.loads((HERE / name).read_text())


def field_dressed_checks():
    """Item 1 (and the control): pointwise on a generic test function of (r1, r2, phi)."""
    co = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    phi = sp.Symbol("phi", real=True)
    e, t = sp.symbols("e t", real=True)
    kk = sp.symbols("ka kb kc", real=True)
    r1, r2 = co[:3], co[3:]
    psi = sp.Function("psi")(*co, phi)
    A1 = [sp.Function(f"A{c}")(*r1, phi) for c in "xyz"]      # the same field functions at r1 ...
    A2 = [sp.Function(f"A{c}")(*r2, phi) for c in "xyz"]      # ... and at r2
    V = sp.Function("V")(*co)
    W = sp.Function("W")(phi)
    p = lambda h, c: -sp.I * sp.diff(h, c)  # noqa: E731

    def kin(h, rr, AA, coupled=True):
        # (1/2)(p - eA)^2 h, as an operator: (1/2) sum_c (p_c - e A_c)(p_c - e A_c) h
        out = 0
        for c, a in zip(rr, AA):
            a_ = a if coupled else 0
            inner = p(h, c) - e * a_ * h
            out += (p(inner, c) - e * a_ * inner) / 2
        return out

    def H(h, coupled2=True):
        return (kin(h, r1, A1) + kin(h, r2, A2, coupled2) + V * h - sp.diff(h, phi, 2) / 2 + W * h)

    res = {}
    # (a) v2 = i[H, r2] = p2 - e A(r2)
    ok_v = True
    for c, a in zip(r2, A2):
        comm = sp.I * (H(c * psi) - c * H(psi))
        ok_v &= sp.simplify(sp.expand(comm - (p(psi, c) - e * a * psi))) == 0
    res["1a_v2_is_p2_minus_eA(r2)"] = bool(ok_v)
    # (b) e^{-itk.r2} H e^{itk.r2} = H + t k.v2 + t^2 k^2/2
    phase = sp.exp(sp.I * t * sum(a * b for a, b in zip(kk, r2)))
    conj = sp.expand(sp.simplify(H(phase * psi) / phase))
    d0 = sp.expand(conj.subs(t, 0) - H(psi))
    d1 = sp.expand(sp.diff(conj, t).subs(t, 0))
    d2 = sp.expand(sp.diff(conj, t, 2).subs(t, 0) / 2)
    d3 = sp.expand(sp.diff(conj, t, 3).subs(t, 0) / 6)
    kv2 = sum(kv * (p(psi, c) - e * a * psi) for kv, c, a in zip(kk, r2, A2))
    k2 = sum(kv**2 for kv in kk)
    res["1b_t^0_is_H"] = sp.simplify(d0) == 0
    res["1c_D1_is_k.v2_with_the_field"] = sp.simplify(sp.expand(d1 - kv2)) == 0
    res["1d_D2_is_k^2/2"] = sp.simplify(sp.expand(d2 - k2 * psi / 2)) == 0
    res["1e_no_t^3_term"] = sp.simplify(d3) == 0
    # control: the current without the exchange field (k.p2, no seagull) is not i[H, k.r2] for the field-dressed H
    kp2 = sum(kv * p(psi, c) for kv, c in zip(kk, r2))
    res["1f_control_current_without_the_field_is_not_D1"] = sp.simplify(sp.expand(d1 - kp2)) != 0
    return res


def stationary_check():
    """Item 2: <n|[H, O]|n> = 0 on an exact matrix model (H diagonal, O generic)."""
    n = 4
    Hm = sp.diag(*[sp.Rational(j, 3) for j in range(n)])
    O = sp.Matrix(n, n, lambda i, j: sp.Rational(i + 2 * j + 1, 7))
    C = Hm * O - O * Hm
    return all(C[i, i] == 0 for i in range(n))


def main(outdir=HERE):
    chk = {}
    k, K, mu, k1, x = sp.symbols("k K mu k1 x", positive=True)
    lnK, lnmu, lnq = sp.symbols("ln_K ln_mu lnq")
    loc = {"ln_K": lnK, "ln_mu": lnmu, "lnq": lnq}
    om = sp.sqrt(k**2 + mu**2)

    # ---- 1. current conservation with the field-dressed H
    fd = field_dressed_checks()
    for name, v in fd.items():
        if not name.startswith("_"):
            chk[name] = v
    bch = l12.bch_checks()
    chk["1g_step_3b_orbit_orbit_D1_is_k.v_D2_zero"] = (bch["orbit-orbit form p1^x f p2^y + h.c."]["D1_equals_k.v"]
                                                       and bch["orbit-orbit form p1^x f p2^y + h.c."]["D2_is_zero"])

    # ---- 2. F's first part state-independent; the k^2 words
    F, resid, poly_part, Xs, ks, oms = h1.longitudinal_scalar_identity(-1)
    resid_k = sp.simplify(resid.subs(ks, k))
    chk["2a_kernel_residue_is_-mu^2/k^2"] = sp.simplify(resid_k + mu**2 / k**2) == 0
    chk["2b_first_part_is_-(X-omega)/k^2"] = sp.simplify(poly_part + (Xs - oms) / ks**2) == 0
    chk["2c_stationary_<[H,O]>=0"] = stationary_check()
    surv, _ = l12.words_k2()
    chk["2d_only_D1_X_D1_at_order_k^2"] = surv == [("D1", "X", "D1")]
    _, residw, _, _, _, _ = h1.longitudinal_scalar_identity(+1)
    chk["2e_control_wrong_A0_sign_residue_at_mu=0_not_zero"] = sp.simplify(residw.subs(mu, 0)) != 0

    # ---- 3. the 1/6 rule
    Tavg, Lavg, okpol = h1.polarization_averages()
    chk["3a_averages_2/3_and_1/3"] = bool(okpol)
    # per unit tr M and per unit e^2/(2 pi^2) (measure k^2 dk/(2 pi^2)); n = 3 sign (-1)^3 with the residue -mu^2/k^2
    T_int = k**2 * Tavg / (2 * om**3)
    LS_int = sp.simplify(k**2 * (resid_k * (-1) ** 3) * Lavg * k**2 / (2 * om * om**4))
    chk["3b_LS_integrand_is_T_integrand_x_mu^2/(2omega^2)"] = sp.simplify(LS_int - T_int * mu**2 / (2 * om**2)) == 0

    def asym(expr):
        expr = sp.expand_log(sp.simplify(expr.replace(sp.asinh, lambda a: sp.log(a + sp.sqrt(a**2 + 1)))), force=True)
        s = sp.series(expr, mu, 0, 1).removeO()
        return sp.expand(sp.expand_log(s, force=True)).subs({sp.log(mu): lnmu, sp.log(K): lnK})

    T_val = asym(sp.integrate(T_int, (k, 0, K)))
    LS_val = sp.simplify(sp.integrate(LS_int, (k, 0, sp.oo)))
    a_T = sp.simplify(T_val.coeff(lnK))
    ratio = sp.simplify(LS_val / a_T)
    chk["3c_T_is_a_T[ln(2K/mu)-1]"] = sp.simplify(T_val - a_T * (lnK - lnmu + sp.log(2) - 1)) == 0
    chk["3d_LS_over_T_log_coefficient_is_1/6"] = ratio == sp.Rational(1, 6)
    S1 = load("d10_r2_hydrogen.json")
    S = sp.sympify(S1["soft_S"], locals=loc)
    step1_T = sp.Rational(1, 3)
    step1_LS = sp.simplify(sp.expand(S - step1_T * (lnK - lnmu + sp.log(2) - 1)))
    chk["3e_reproduces_step_1_(1/3_->_1/18)"] = sp.simplify(step1_LS - step1_T * ratio) == 0
    l12j = load("d10_r2_l12_soft.json")
    soft_unit = sp.sympify(l12j["per_unit_vXv"]["soft"], locals=loc)
    chk["3f_reproduces_step_3b_(2/3_->_1/9)"] = sp.simplify(
        sp.expand(soft_unit - sp.Rational(2, 3) * (lnK - lnmu + sp.log(2) - 1)) - sp.Rational(2, 3) * ratio) == 0
    dip_ctrl = sp.simplify(sp.integrate(k**2 * mu**2 * Tavg / (2 * om**5), (k, 0, sp.oo)) / a_T)
    chk["3g_control_longitudinal_mode_with_the_transverse_average_2/3_gives_another_ratio"] = (
        sp.simplify(dip_ctrl - ratio) != 0)

    # ---- 4. regions of E_M's six orderings (per unit of D5's kept operator)
    kept = -2 / (k1**2 * (k1 + x)) / (2 * x)          # x = omega
    drop = -2 / (k1 * x**2) / (2 * x)
    # (a) q << mu: expansion in k1/omega; the coefficient of 1/omega^3 (x^-3) in kept + dropped
    u = sp.Symbol("u", positive=True)
    soft_series = sp.series((kept + drop).subs(x, 1 / u), u, 0, 5).removeO()
    soft_c3 = sp.simplify(soft_series.coeff(u, 3))
    kept_c3 = sp.simplify(sp.series(kept.subs(x, 1 / u), u, 0, 5).removeO().coeff(u, 3))
    chk["4a_q<<mu_six_orderings_soft_term_is_0"] = soft_c3 == 0 and sp.simplify(kept_c3 - 1 / k1) == 0
    # (b) mu << q: expansion in omega/k1
    hard_series = sp.series(kept, x, 0, 3).removeO()
    kept_hard_cm3 = sp.simplify(hard_series.coeff(x, -3))
    chk["4b_mu<<q_kept_term_has_no_1/omega^3"] = kept_hard_cm3 == 0
    chk["4c_dropped_term_is_homogeneous_1/omega^3"] = sp.simplify(drop * x**3 + 1 / k1) == 0
    # scalings: only k2 ~ mu with 1/omega^5 survives mu^2 (k2 up to K, then mu -> 0)
    sc = {
        "mu^2 int k^2/omega^4": sp.limit(mu**2 * sp.integrate(k**2 / om**4, (k, 0, sp.oo)), mu, 0),
        "mu^2 int 1/omega^2": sp.limit(mu**2 * sp.integrate(1 / om**2, (k, 0, sp.oo)), mu, 0),
        "mu^2 int k^2/omega^5": sp.limit(mu**2 * sp.integrate(k**2 / om**5, (k, 0, sp.oo)), mu, 0),
    }
    chk["4d_scalings"] = sc["mu^2 int k^2/omega^4"] == 0 and sc["mu^2 int 1/omega^2"] == 0 and sc[
        "mu^2 int k^2/omega^5"] == sp.Rational(1, 3)
    tr = load("d10_r2_em_soft_transverse.json")
    T_M = sp.sympify(tr["T_M_transverse"], locals=loc)
    dropped_val = -T_M                                  # part 2a' (NOTES 42h): the dropped term is -T_M at photon mass
    a_drop = sp.simplify(dropped_val.coeff(lnK))
    LS_drop = sp.simplify(a_drop * ratio)
    chk["4e_dropped_term_log_coefficient_-4/3"] = a_drop == -sp.Rational(4, 3)

    # ---- 5. both bookkeepings
    dr = load("d10_r2_em_dropped.json")
    E_six_T = sp.sympify(dr["E_M_six_orderings_transverse"], locals=loc)
    em = load("d10_r2_em_cutoff.json")
    U = sp.sympify(em["U"], locals=loc)
    E_six = sp.expand(E_six_T + LS_drop)
    delta1 = sp.simplify(E_six - U)
    chk["5a_bookkeeping_1_E_M_six_at_photon_mass_equals_U"] = delta1 == 0
    ctrl1 = sp.simplify(E_six_T - U)
    chk["5b_control_transverse_only_misses_U"] = ctrl1 != 0
    LS_six_soft = sp.simplify(ratio * 0)                # item 4a: the six orderings' soft term is 0
    LS_kept_soft = sp.simplify(LS_six_soft - LS_drop)
    L_M = sp.Rational(tr["L_M_longitudinal_and_scalar_required"])
    chk["5c_bookkeeping_2_kept_LS_soft_equals_L_M"] = sp.simplify(LS_kept_soft - L_M) == 0
    req4S = sp.sympify(tr["required_4S"], locals=loc)
    chk["5d_T_M_plus_LS_is_4S"] = sp.simplify(sp.expand(T_M + LS_kept_soft - req4S)) == 0
    chk["5e_4S_is_4_x_step_1s_S"] = sp.simplify(sp.expand(req4S - 4 * S)) == 0

    allok = all(chk.values())
    lines = [
        "W5 stage D10 part 5, step 5b part 2b: the longitudinal and scalar modes in E_M (d10_r2_em_ls.py)",
        "Units: pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m). Internal: no printed value is read.",
        "",
        "1. Field-dressed H (transverse exchange field A(r, phi), seagulls, electron 1's coupling, H_f):",
        "   " + "; ".join(f"{a}: {b}" for a, b in fd.items()),
        f"   step 3b's orbit-orbit check (instantaneous exchange): D1 = k.v, D2 = 0: {chk['1g_step_3b_orbit_orbit_D1_is_k.v_D2_zero']}",
        f"2. LS kernel: residue {resid_k}, first part {poly_part} (state-independent: <D1> = 0, D2 = k^2/2);"
        f" surviving k^2 words {[' '.join(w) for w in surv]}",
        f"3. per unit tr M: transverse {T_val}; LS {LS_val}; LS / (ln(2K/mu) coefficient) = {ratio}",
        f"   step 1: (1/3) -> {step1_LS}; step 3b per unit <v.X v>: (2/3) -> {sp.Rational(2, 3) * ratio}",
        f"   control: the longitudinal mode with the transverse average 2/3 would give the ratio {dip_ctrl}",
        "4. regions of the six orderings (per unit of D5's kept operator):",
        f"   q << mu: 1/omega^3 coefficient of kept + dropped = {soft_c3} (kept alone {kept_c3}): no soft term, so no "
        "LS soft term",
        f"   mu << q: kept term's 1/omega^3 coefficient {kept_hard_cm3}; dropped term = {sp.simplify(drop * x**3)}/omega^3 "
        "in both regions",
        "   scalings: " + "; ".join(f"{a} -> {b}" for a, b in sc.items()),
        f"   dropped term at photon mass = -T_M = {sp.expand(dropped_val)}; its LS partner = {LS_drop}",
        f"5. bookkeeping 1 (six orderings, photon mass, mu << q): E_M = {E_six_T} + ({LS_drop}) = {E_six}",
        f"   U (step 5a) = {U}; E_M - U = {delta1}; control, transverse only: {ctrl1}",
        f"   bookkeeping 2 (kept terms, soft region q << mu): LS = 0 - ({LS_drop}) = {LS_kept_soft} (L_M = {L_M}); "
        f"T_M + LS = {sp.expand(T_M + LS_kept_soft)} = 4 S",
        "",
        "Checks: " + ", ".join(f"{a}: {'pass' if v else 'FAIL'}" for a, v in chk.items()),
        f"All checks pass: {allok}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 2b (the longitudinal and scalar modes of the radiative photon in E_M)",
        "units": "pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m)",
        "checks": {a: bool(v) for a, v in chk.items()}, "all_checks_pass": bool(allok),
        "field_dressed": {a: bool(b) for a, b in fd.items()},
        "LS_over_T_log_coefficient": str(ratio), "per_unit_trM": {"transverse": str(T_val), "LS": str(LS_val)},
        "control_ratio_longitudinal_with_average_2/3": str(dip_ctrl),
        "regions": {"q<<mu_soft_coefficient_six": str(soft_c3), "q<<mu_soft_coefficient_kept": str(kept_c3),
                    "mu<<q_kept_1/omega^3": str(kept_hard_cm3), "dropped_x_omega^3": str(sp.simplify(drop * x**3)),
                    "scalings": {a: str(b) for a, b in sc.items()}},
        "dropped_term_at_photon_mass": str(sp.expand(dropped_val)), "LS_dropped": str(LS_drop),
        "bookkeeping_1": {"E_M_six_transverse": str(E_six_T), "LS": str(LS_drop), "E_M_six": str(E_six),
                          "U": str(U), "E_M_minus_U": str(delta1), "control_transverse_only": str(ctrl1)},
        "bookkeeping_2": {"LS_six_soft": str(LS_six_soft), "LS_kept_soft": str(LS_kept_soft), "L_M": str(L_M),
                          "T_M_plus_LS": str(sp.expand(T_M + LS_kept_soft)), "required_4S": str(req4S)},
        "not_done": ["the reading of item 4b: the mu-free LS part at mu << q is the effective theory's soft term "
                     "(exchange photon integrated out); scalings checked, the effective theory not built",
                     "which part of E_L the dropped term's k2 << q region matches",
                     "chi at photon mass from its own amplitude; the off-shell vertex check"],
        "inputs": ["d10_r2_hydrogen.py and .json (kernel, averages, S)", "d10_r2_l12_soft.py and .json (bch_checks, "
                   "words_k2, per unit <v.X v>)", "d10_r2_em_soft_transverse.json (T_M, L_M, 4S)",
                   "d10_r2_em_dropped.json (E_M six orderings, transverse)", "d10_r2_em_cutoff.json (U)"],
    }
    (pathlib.Path(outdir) / "d10_r2_em_ls.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (pathlib.Path(outdir) / "d10_r2_em_ls_output.txt").write_text(text + "\n")
    print(text)
    return 0 if allok else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
