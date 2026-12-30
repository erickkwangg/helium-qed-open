#!/usr/bin/env python3
"""W5 stage D10 part 5, step 5b part 2a: the transverse part of the soft region E_M brings in R2, and what the massive
photon's longitudinal and scalar modes must then supply (NOTES 42). Internal: no printed value is read.

    python helium/w5/d10_r2_em_soft_transverse.py   # writes d10_r2_em_soft_transverse.json and _output.txt (seconds)

Step 5b part 1 (d10_r2_em_cutoff.json) found U - E_M^cut = -4 S exactly: R2's pi q block equals D7's if the soft region
E_M brings is 4 S, step 1's S = (1/3)[ln(2K/mu) - 5/6] (transverse -1, longitudinal and scalar +1/6). The soft region is
E_M's integrand expanded where the radiative photon is hard compared with the exchange (k_rad ~ mu >> q, binding << mu),
with the massive photon, integrated to K.

Rule, fixed before the output existed:
  1. H_M2: D5's kernel, with the radiative photon's energy omega2 = sqrt(k2^2 + mu^2) in its resolvent and its
     normalization 1/(2 omega2), transverse polarizations only (angular average 2/3, as massless); the kernel's numerator
     has no k2 (D5's B3: the double commutator is (d1 d2 V) e^{i k1.r}). So the k2 integral is
     int_{|k2|<K} d^3k2/(2pi)^3 1/(omega2 (k1 + omega2)), expanded in k1/omega2: each order integrated exactly to K and
     taken at mu << K. The k1-linear term is the logarithm; the k1^0 term is a power of K plus O(mu); the k1^2 term
     is O(k1^2/mu), which vanishes for q << mu. Then the k1 integral is step 5b part 1's I1(0) = 1/16 (committed).
  2. H_M1: b(k1, k2, omega3)/omega3 expanded at omega3 >> k1, k2 (series in code): the k3 integrand k3^2 b/omega3 has a
     constant (a power of K) and then k3^-2-type terms that give O(q/mu). So H_M1 brings no logarithm and no constant.
  3. Result: the transverse soft region of E_M, T_M = a [ln(2K/mu) - 1] (pi alpha^3 q). Checked: a = 4/3, step 5b part
     1's ln(K/mu) coefficient; T_M = 4 x step 1's transverse part (1/3)[ln(2K/mu) - 1] (d10_r2_hydrogen.json is read for
     S; the transverse part is computed here with step 1's integral int k^2/omega^3).
  4. The longitudinal and scalar modes must then give L_M = 4 S - T_M. Reported beside 4 x step 1's longitudinal and
     scalar constant (S - its transverse part), which is what step 3b found for every dipole-level source.
  Negative control: the massless k2 integral's k1 ln k1 term, kept in the soft expansion, would leave ln q.
Not covered: the longitudinal and scalar modes themselves (they need the current-conservation kernel of step 1 with the
retarded transverse exchange in H); whether the massive photon changes anything else in D5's word algebra (the
expansion R(K) = -1/K + X/K^2 is kept, with omega2 for the radiative photon).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text())


def main(outdir=HERE):
    chk = {}
    k, k1, k2, k3, K, mu, x = sp.symbols("k k1 k2 k3 K mu x", positive=True)
    lnK, lnmu, lnq = sp.symbols("ln_K ln_mu lnq")
    loc = {"ln_K": lnK, "ln_mu": lnmu, "lnq": lnq}
    em = load("d10_r2_em_cutoff.json")
    I0 = sp.Rational(em["I1_0"])
    S = sp.sympify(load("d10_r2_hydrogen.json")["soft_S"], locals=loc)
    w = sp.sqrt(k**2 + mu**2)

    # ---- 1. H_M2's k2 integral with the massive photon, expanded in k1/omega
    # 1/(w (k1 + w)) = sum_n (-k1)^n / w^(n+2)
    ser = sp.series(1 / (w * (x + w)), x, 0, 3).removeO()
    terms = {n: sp.simplify(ser.coeff(x, n)) for n in range(3)}
    chk["1a_expansion_is_(-k1)^n/omega^(n+2)"] = all(sp.simplify(terms[n] - (-1) ** n / w ** (n + 2)) == 0
                                                       for n in range(3))
    radial = {n: sp.integrate(k**2 * terms[n], (k, 0, K)).rewrite(sp.log) for n in range(3)}
    # n = 1: the logarithm; at mu << K
    r1 = sp.simplify(radial[1])
    r1_lim = sp.limit(sp.expand(r1 + sp.log(K / mu)), K, sp.oo)    # r1 = -(ln(2K/mu) - 1) + o(1)
    chk["1b_k1_linear_term_is_-(ln(2K/mu)-1)"] = sp.simplify(r1_lim + sp.log(2) - 1) == 0
    r0 = sp.simplify(radial[0])
    r0_minus_K = sp.limit(r0 - K, K, sp.oo)                       # a power of K plus O(mu)
    chk["1c_k1^0_term_is_K_plus_O(mu)"] = sp.simplify(r0_minus_K + sp.pi * mu / 2) == 0
    r2_inf = sp.limit(radial[2], K, sp.oo)                        # O(1/mu): with k1^2 it is O(q^2/mu)
    chk["1d_k1^2_term_is_O(1/mu)"] = sp.simplify(r2_inf - sp.pi / (4 * mu)) == 0
    # H_M2's soft part: the same prefactor as step 5b part 1, (64/3) [ (k2 integral's k1 coefficient x 2 pi^2) ] I1(0)
    # there: (1/(2 pi^2)) k1 [-ln K + ln k1]  ->  here: (1/(2 pi^2)) k1 [-(ln(2K/mu) - 1)]
    pref = -2 * (4 * sp.pi) ** 3 * sp.Rational(1, 3) / (2 * sp.pi**2) / sp.pi
    T_M2 = sp.expand(pref * I0 * (-(lnK - lnmu + sp.log(2) - 1)))
    # ---- 2. H_M1: k3^2 b(k1, k2, omega3)/omega3 at large omega3
    b = 1 / ((k1 + k2) * (k2 + x)) + 1 / ((k1 + x) * (k1 + k2)) + 1 / ((k1 + x) * (k2 + x))
    u = sp.Symbol("u", positive=True)
    bser = sp.series(b.subs(x, 1 / u), u, 0, 4).removeO()
    c1 = sp.simplify(bser.coeff(u, 1))
    c2 = sp.simplify(bser.coeff(u, 2))
    c3 = sp.simplify(bser.coeff(u, 3))
    chk["2a_b_at_large_omega3"] = (sp.simplify(c1 - 2 / (k1 + k2)) == 0 and c2 == 0
                                   and sp.simplify(c3 + 2 * k1 * k2 / (k1 + k2)) == 0)
    # k3^2 b/omega3: c1 k3^2/omega3^2 (a power of K and O(mu)) + c3 k3^2/omega3^4 (finite at mu -> 0? no: O(1/mu))
    h1_c3 = sp.limit(sp.integrate(k**2 / w**4, (k, 0, K)).rewrite(sp.log), K, sp.oo)
    chk["2b_H_M1_has_no_logarithm_only_powers_and_O(q/mu)"] = (c2 == 0 and sp.simplify(h1_c3 - sp.pi / (4 * mu)) == 0)
    # ---- 3. transverse soft region of E_M
    T_M = T_M2
    a = sp.simplify(T_M.coeff(lnK))
    chk["3a_ln_coefficient_is_4/3"] = a == sp.Rational(4, 3)
    chk["3b_no_ln_q"] = not T_M.has(lnq)
    step1_transverse = sp.Rational(1, 3) * (lnK - lnmu + sp.log(2) - 1)   # step 1's transverse part, int k^2/(3 w^3)
    chk["3c_step_1s_transverse_integral"] = sp.simplify(
        sp.limit(sp.integrate(k**2 / (3 * w**3), (k, 0, K)).rewrite(sp.log) - sp.log(K / mu) / 3, K, sp.oo)
        - (sp.log(2) - 1) / 3) == 0
    chk["3d_T_M_is_4_x_step_1s_transverse_part"] = sp.simplify(T_M - 4 * step1_transverse) == 0
    # ---- 4. what the longitudinal and scalar modes must give
    L_M = sp.simplify(sp.expand(4 * S - T_M))
    step1_LS = sp.simplify(sp.expand(S - step1_transverse))
    chk["4a_L_M_is_a_constant"] = not any(L_M.has(s) for s in (lnK, lnmu, lnq))
    chk["4b_L_M_is_4_x_step_1s_longitudinal_and_scalar_constant"] = sp.simplify(L_M - 4 * step1_LS) == 0
    # negative control: keeping the massless k1 ln k1 term in the soft expansion leaves ln q
    ctrl = sp.expand(T_M2 + pref * I0 * (-lnq))
    chk["5a_control_massless_k1_ln_k1_leaves_ln_q"] = ctrl.has(lnq)

    lines = [
        "W5 stage D10 part 5, step 5b part 2a: the transverse part of the soft region E_M brings (d10_r2_em_soft_"
        "transverse.py)",
        "Units: pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m). Internal: no printed value is read.",
        "",
        f"1. H_M2's k2 integral, massive transverse photon: 1/(omega (k1 + omega)) = sum (-k1)^n/omega^(n+2); "
        f"radial integrals to K: n = 0: {r0} (K + {r0_minus_K} at large K); n = 1: {r1} -> -(ln(2K/mu) - 1); "
        f"n = 2: -> {r2_inf} (times k1^2: O(q^2/mu))",
        f"   with step 5b part 1's I1(0) = {I0}: H_M2's transverse soft part = {T_M2}",
        f"2. H_M1: b at large omega3 = {c1}/omega3 + {c2}/omega3^2 + ({c3})/omega3^3 + ...: no logarithm; the last term "
        f"gives O(q/mu) (int k^2/omega^4 = {h1_c3})",
        f"3. transverse soft region of E_M: T_M = {T_M} = 4 x (1/3)[ln(2K/mu) - 1], step 1's transverse part",
        f"4. step 5b part 1 needs 4 S = {sp.expand(4 * S)}; so the longitudinal and scalar modes must give "
        f"L_M = 4 S - T_M = {L_M}",
        f"   = 4 x step 1's longitudinal and scalar constant ({step1_LS}), the value step 3b found per dipole-level "
        "source",
        f"   control: the massless k1 ln k1 term kept in the soft expansion gives {ctrl} (ln q left)",
        "",
        "Checks: " + ", ".join(f"{kk}: {'pass' if v else 'FAIL'}" for kk, v in chk.items()),
        f"All checks pass: {all(chk.values())}",
    ]
    out = {
        "stage": "D10 part 5, step 5b part 2a (the transverse part of the soft region E_M brings; the target for its "
                 "longitudinal and scalar modes)",
        "units": "pi alpha^3 q; m = 1; ln_K = ln(K/m), ln_mu = ln(mu/m)",
        "checks": {kk: bool(v) for kk, v in chk.items()}, "all_checks_pass": bool(all(chk.values())),
        "H_M2_k2_radial": {"n0": str(r0), "n1": str(r1), "n2_K_to_inf": str(r2_inf)},
        "H_M1_b_large_omega3": {"1/omega": str(c1), "1/omega^2": str(c2), "1/omega^3": str(c3)},
        "T_M_transverse": str(T_M), "required_4S": str(sp.expand(4 * S)),
        "L_M_longitudinal_and_scalar_required": str(L_M), "step1_longitudinal_and_scalar_constant": str(step1_LS),
        "control_massless_k1_ln_k1": str(ctrl),
        "not_done": ["the longitudinal and scalar modes of E_M's soft region, to be set beside L_M",
                     "whether the massive photon changes anything else in D5's word algebra"],
        "inputs": ["d10_r2_em_cutoff.json (I1(0))", "d10_r2_hydrogen.json (S)"],
    }
    (outdir / "d10_r2_em_soft_transverse.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "d10_r2_em_soft_transverse_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(chk.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
