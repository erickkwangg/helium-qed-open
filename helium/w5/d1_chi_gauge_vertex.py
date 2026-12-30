#!/usr/bin/env python3
"""W5 stage D1 part 2, step 4b (NOTES 47): step 4's check 1 with a valid zero test, and check 7 without its gate.

    python helium/w5/d1_chi_gauge_vertex.py      # writes d1_chi_gauge_vertex.json and d1_chi_gauge_vertex_output.txt

Pushed before its output. No printed value is read. Inputs: step 4's code (d1_chi_gauge.py, its vertex routine and
exact integral table) and step 4's, step 2's and step 2b's committed outputs (d1_chi_gauge.json, d1_chi_hard.json,
d1_chi_sym.json, our own).

Why (NOTES 47c). Step 4's check 1 asked that the on-shell vertex's gauge part vanish through s^6 and tested it with
sp.expand(v) == 0. That test is not valid for sums of rational functions of eps: expand does not bring terms with
different denominators together, so a sum that is zero can stay a list of nonzero terms. A scratch run after step 4's
output (outside any rule, nothing written) found every lam coefficient of all three projections zero once each is put
over a common denominator, at every order_s from 2 to 6. Step 4's check 7 failed only through its gate on check 1's
flag. Step 4's other zero tests used sp.cancel, except two: check 4b's combined numerator (sp.expand == 0, which can
only err toward "nonzero", so its pass stands) and control 8c (sp.expand != 0, which can err; its committed
coefficient is retested here). The count of nonzero single terms in control 8d also used sp.expand and is redone.

Checks (all must pass; the JSON records each):
  1'. the vertex's gauge part (step 4's vertex_projections_gauge, through s^6): every lam coefficient of the gamma,
      P and q projections is zero under sp.cancel; and step 4's test, sp.expand(v) == 0, is false for at least one
      projection (this reproduces step 4's failure from the same routine);
  2'. control: the same vertex with both external electrons off the shell by c (E^2 = 1 + lam^2 s^2/4 + lam^2 c, so
      p^2 = p'^2 = 1 + lam^2 c, each propagator expanded with X = 2 k.P - lam^2 c) has a nonzero gauge part, and that
      part is zero at c = 0: the vanishing needs the shell, as the identity k = (p - 1) - (p - k - 1) does;
  3'. single terms (n1, n2, lam order) of the on-shell gamma and P projections with a nonzero integral under
      sp.cancel: at least two each, so the vanishing is a cancellation among nonzero terms;
  4'. step 4's control 8c, retested: its committed first nonzero coefficient of the off-shell combined numerator is
      nonzero under sp.cancel;
  5'. check 7 without its gate: with 1', the counterterms and the form-factor subtraction have no gauge part, so step
      4's assembly is the whole gauge part; step 2's committed lam^2 kernel plus a times step 4's committed sum of the
      gauge parts, symmetrized as in step 2b, is chi(a) q1.q2 with chi(a) equal to step 2b's committed chi.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_engine as eng  # noqa: E402
import d1_chi_gauge as gauge  # noqa: E402  (step 4: vertex_projections_gauge, the exact k_integral)
import d1_chi_sym as sym  # noqa: E402

eps, lam, s = eng.eps, gauge.lam, eng.s
kt, kz = eng.kt, eng.kz
A_GAUGE, C = sp.Symbol("a"), sp.Symbol("c_v")
ORDER_S = 6


def is_zero(expr):
    return sp.cancel(sp.together(sp.expand(expr))) == 0


def lam_coeff_zero(expr, order):
    expr = sp.expand(expr)
    return all(is_zero(expr.coeff(lam, n)) for n in range(order + 1))


def vertex_gauge_off_shell(order_s, c):
    """Step 4's vertex_projections_gauge with both legs off the shell by c: p^2 = p'^2 = 1 + lam^2 c."""
    Ev = sp.series(sp.sqrt(1 + lam ** 2 * s ** 2 / 4 + lam ** 2 * c), lam, 0, order_s + 1).removeO()
    kP = (Ev - 1) * kt - lam * s / 2 * kz
    kPp = (Ev - 1) * kt + lam * s / 2 * kz
    Np = eng.vec(t=Ev, z=-lam * s / 2, k=-1, m=1)
    Npp = eng.vec(t=Ev, z=lam * s / 2, k=-1, m=1)
    left = eng.vec(t=Ev, z=lam * s / 2, m=1)
    right = eng.vec(t=Ev, z=-lam * s / 2, m=1)
    out = {}
    for name, O in (("gamma", None), ("P", {"t": 2 * Ev}), ("q", {"z": lam * s})):
        if O is None:
            el = eng.product(left, gauge.KS, Npp, eng.gam("mu"), Np, gauge.KS, right, eng.gam("mu"))
        else:
            el = eng.product(left, gauge.KS, Npp, eng.vec(**O), Np, gauge.KS, right)
        num = eng.series_trunc(-eng.trace_element(el), order_s)
        total = 0
        for n1 in range(order_s + 1):
            for n2 in range(order_s + 1 - n1):
                fac = eng.series_trunc(sp.expand((2 * kP - lam ** 2 * c) ** n1 * (2 * kPp - lam ** 2 * c) ** n2),
                                       order_s)
                integrand = eng.series_trunc(sp.expand(num * fac), order_s)
                if integrand == 0:
                    continue
                for o in range(order_s + 1):
                    co = integrand.coeff(lam, o)
                    if co == 0:
                        continue
                    total += lam ** o * gauge.k_integral(co, 2, n1 + n2 + 2)
        out[name] = sp.expand(sp.Rational(1, 4) * total)
    return out


def single_terms_nonzero(order_s):
    """Step 4's count of single terms with a nonzero integral, with sp.cancel as the zero test."""
    Ev = sp.series(sp.sqrt(1 + lam ** 2 * s ** 2 / 4), lam, 0, order_s + 1).removeO()
    kP = (Ev - 1) * kt - lam * s / 2 * kz
    kPp = (Ev - 1) * kt + lam * s / 2 * kz
    Np = eng.vec(t=Ev, z=-lam * s / 2, k=-1, m=1)
    Npp = eng.vec(t=Ev, z=lam * s / 2, k=-1, m=1)
    left = eng.vec(t=Ev, z=lam * s / 2, m=1)
    right = eng.vec(t=Ev, z=-lam * s / 2, m=1)
    counts = {}
    for name, O in (("gamma", None), ("P", {"t": 2 * Ev})):
        if O is None:
            el = eng.product(left, gauge.KS, Npp, eng.gam("mu"), Np, gauge.KS, right, eng.gam("mu"))
        else:
            el = eng.product(left, gauge.KS, Npp, eng.vec(**O), Np, gauge.KS, right)
        num = eng.series_trunc(-eng.trace_element(el), order_s)
        nz = 0
        for n1 in range(order_s + 1):
            for n2 in range(order_s + 1 - n1):
                fac = eng.series_trunc(sp.expand((2 * kP) ** n1 * (2 * kPp) ** n2), order_s)
                integrand = eng.series_trunc(sp.expand(num * fac), order_s)
                if integrand == 0:
                    continue
                for o in range(order_s + 1):
                    co = integrand.coeff(lam, o)
                    if co == 0:
                        continue
                    if not is_zero(gauge.k_integral(co, 2, n1 + n2 + 2)):
                        nz += 1
        counts[name] = nz
    return counts


def main():
    checks = {}
    # 1'
    Pi, _ = gauge.vertex_projections_gauge(ORDER_S)
    zero_by_cancel = {k: lam_coeff_zero(v, ORDER_S) for k, v in Pi.items()}
    expand_test = {k: sp.expand(v) == 0 for k, v in Pi.items()}
    n_terms_after_expand = {k: len(sp.Add.make_args(sp.expand(v))) if sp.expand(v) != 0 else 0 for k, v in Pi.items()}
    checks["1'_vertex_gauge_part_zero_under_cancel_and_step_4_test_false"] = (all(zero_by_cancel.values())
                                                                             and not all(expand_test.values()))
    # 2'
    Poff = vertex_gauge_off_shell(ORDER_S, C)
    off_nonzero = {k: not lam_coeff_zero(v, ORDER_S) for k, v in Poff.items()}
    at_c0 = {k: lam_coeff_zero(v.subs(C, 0), ORDER_S) for k, v in Poff.items()}
    first_off = {}
    for k, v in Poff.items():
        v = sp.expand(v)
        n0 = next((n for n in range(ORDER_S + 1) if not is_zero(v.coeff(lam, n))), None)
        first_off[k] = None if n0 is None else {"lam_order": n0, "coefficient": str(sp.factor(sp.cancel(
            sp.together(v.coeff(lam, n0)))))}
    checks["2'_off_shell_control_nonzero_and_zero_at_c=0"] = (off_nonzero["gamma"] and off_nonzero["P"]
                                                             and all(at_c0.values()))
    # 3'
    counts = single_terms_nonzero(ORDER_S)
    checks["3'_cancellation_of_nonzero_single_terms"] = counts["gamma"] >= 2 and counts["P"] >= 2
    # 4'
    g = json.loads((HERE / "d1_chi_gauge.json").read_text())
    nc = g["negative_controls"]
    coeff8c = sp.sympify(nc["off_shell_combined_numerator_at_that_order"],
                         locals={"epsilon": eps, "c_off": sp.Symbol("c_off")})
    checks["4'_step_4_control_8c_nonzero_under_cancel"] = not is_zero(coeff8c)
    # 5'
    hard_json = json.loads((HERE / "d1_chi_hard.json").read_text())
    sym_json = json.loads((HERE / "d1_chi_sym.json").read_text())
    K_F = sym.form(hard_json["T1_lam2_total"])
    K_gauge = sp.expand(sum(sym.form(g["gauge_parts"][k]["lam^2"]) for k in ("B", "V1", "V2", "SE")))
    chi_2b = sp.sympify(sym_json["chi_exact_in_eps"], locals={"epsilon": eps})
    K_a = sp.expand(K_F + A_GAUGE * K_gauge)
    K_as = sp.expand((K_a + sym.relabel(K_a)) / 2)
    chi_a = sp.cancel(K_as.coeff(sym.s12))
    rest = sp.cancel(K_as - chi_a * sym.Q1Q2)
    checks["5'_chi(a)_equals_step_2b_chi_for_every_a"] = bool(checks["1'_vertex_gauge_part_zero_under_cancel_and_"
                                                                    "step_4_test_false"]
                                                             and is_zero(K_gauge) and rest == 0
                                                             and sp.cancel(chi_a - chi_2b) == 0)
    checks = {k: bool(v) for k, v in checks.items()}
    out = {
        "stage": "W5 D1 part 2, step 4b (NOTES 47): step 4's check 1 with a valid zero test, check 7 without its gate",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out; m = 1; gauge part = coefficient of "
                 "a = 1 - xi",
        "vertex_gauge_part_order_s": ORDER_S,
        "vertex_gauge_part_zero_under_cancel": {k: bool(v) for k, v in zero_by_cancel.items()},
        "step_4_test_expand_equals_zero": {k: bool(v) for k, v in expand_test.items()},
        "terms_left_by_expand": n_terms_after_expand,
        "off_shell_control": {"nonzero": {k: bool(v) for k, v in off_nonzero.items()},
                              "zero_at_c=0": {k: bool(v) for k, v in at_c0.items()},
                              "first_nonzero": first_off},
        "nonzero_single_terms_under_cancel": counts,
        "step_4_control_8c_coefficient": str(sp.factor(coeff8c)),
        "chi_general_gauge": str(sp.factor(chi_a)),
        "chi_step_2b": str(sp.factor(chi_2b)),
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_gauge.py (step 4's code, imported; pushed in 180a408)",
                   "helium/w5/d1_chi_gauge.json (step 4, committed in 5c24f0e)",
                   "helium/w5/d1_chi_hard.json (step 2), helium/w5/d1_chi_sym.json (step 2b)"],
    }
    (HERE / "d1_chi_gauge_vertex.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    lines = ["W5 stage D1 part 2, step 4b: step 4's check 1 with a valid zero test, check 7 without its gate (NOTES 47)",
             "Units: " + out["units"], ""]
    lines.append("  vertex gauge part through s^%d, zero under cancel: %s" % (ORDER_S, json.dumps(
        out["vertex_gauge_part_zero_under_cancel"])))
    lines.append("  step 4's test (expand == 0): %s; terms left by expand: %s" % (json.dumps(
        out["step_4_test_expand_equals_zero"]), json.dumps(n_terms_after_expand)))
    lines.append("  off-shell control: " + json.dumps(out["off_shell_control"]))
    lines.append("  nonzero single terms (cancel): " + json.dumps(counts))
    lines.append("  step 4's control 8c coefficient: " + out["step_4_control_8c_coefficient"])
    lines.append(f"  chi in a general covariant gauge: {out['chi_general_gauge']}")
    lines.append(f"  chi of step 2b:                   {out['chi_step_2b']}")
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    (HERE / "d1_chi_gauge_vertex_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
