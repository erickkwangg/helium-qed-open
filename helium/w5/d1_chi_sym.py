#!/usr/bin/env python3
"""W5 stage D1 part 2, step 2b (NOTES 46): chi read from the kernel that delta H sees, from committed JSON only.

    python helium/w5/d1_chi_sym.py      # writes d1_chi_sym.json and d1_chi_sym_output.txt

Pushed before its output. Reads only d1_chi_hard.json (step 2's committed output) and d1_chi_engine.json (step 1's).
No printed value is read.

Why (NOTES 46c). Step 2 computed one ordering's local kernel K(p1, p2, p3) at lam^2 and found
K = X q1.q2 + f11 (p2^2 - 1), f11 = F1'(0), so its check 5 (K a multiple of q1.q2) failed. But both static photons
come from the same potential V. The second-order amplitude is int d^3p2 V(p1 - p2) K V(p2 - p3); the change of
variable p2 -> p1 + p3 - p2 swaps the two V's, so only the symmetrized kernel (K + K')/2 enters, with K' the kernel
at p2' = p1 + p3 - p2 (45b already says this: "the convolution over q1 at fixed q1 + q2 covers the other ordering").
In the symbols of step 2 (Minkowski products of the spatial u_i, u3.u3 = u1.u1): u2 -> u1 + u3 - u2, so
  s22 -> 2 s11 + s22 + 2 s13 - 2 s12 - 2 s23,  s12 -> s11 + s13 - s12,  s23 -> s11 + s13 - s23,  s11, s13 fixed.
chi is the coefficient of q1.q2 in the symmetrized kernel.

Checks (all must pass; the JSON records each):
  1. the map is an involution and leaves q1.q2 and u3.u3 = u1.u1 unchanged;
  2. (W + W')/2 = -q1.q2 with W = p2^2 - 1 = s22 - s11 (the identity behind the reading);
  3. the symmetrized lam^2 kernel is exactly chi q1.q2: no s11 term, s12 : s13 : s22 : s23 = 1 : -1 : -1 : 1;
  4. the part of K that the symmetrization removes is f11 (W + q1.q2), with f11 equal to step 1's F1 slope
     (d1_chi_engine.json, F1 - F1(0) at Q^1), exact in eps;
  5. a second reading that needs no symmetrization: at p1 = p3 = 0 (u1 = u3 = 0) only s22 survives, q1.q2 = -s22 and
     W = -q1.q2, so chi = -(the s22 coefficient of K); it must equal check 3's chi;
  6. chi's pole equals our own -1/3 (26b, from the pole cancellation in E_SE);
  7. negative controls, each must fail check 3: K itself (no symmetrization), and K symmetrized under u2 -> -u2 (a
     map that is not the relabelling).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
eps = sp.Symbol("epsilon")
s11, s22, s12, s13, s23 = sp.symbols("s11 s22 s12 s13 s23")
SYMS = (s11, s22, s12, s13, s23)
Q1Q2 = s12 - s13 - s22 + s23
W = s22 - s11
RELABEL = {s22: 2 * s11 + s22 + 2 * s13 - 2 * s12 - 2 * s23, s12: s11 + s13 - s12, s23: s11 + s13 - s23}
PARITY2 = {s12: -s12, s23: -s23}  # u2 -> -u2: not the relabelling (control)


def relabel(expr, m=RELABEL):
    return sp.expand(sp.sympify(expr).xreplace(m))


def form(d):
    """A linear form from step 2's JSON {coefficients: {s11: str, ...}}."""
    return sp.expand(sum(sp.sympify(d["coefficients"][str(s)], locals={"epsilon": eps}) * s for s in SYMS))


def coeffs(expr):
    expr = sp.expand(expr)
    return {str(s): sp.cancel(expr.coeff(s)) for s in SYMS}


def is_multiple_of_q1q2(expr):
    c = coeffs(expr)
    chi = c["s12"]
    rest = sp.cancel(sp.expand(expr) - chi * Q1Q2)
    return rest == 0, chi


def main():
    hard = json.loads((HERE / "d1_chi_hard.json").read_text())
    engine = json.loads((HERE / "d1_chi_engine.json").read_text())
    f11 = sp.sympify(engine["F1_minus_F1_0_exact"]["Q^1"], locals={"epsilon": eps})
    K = form(hard["T1_lam2_total"])
    checks = {}

    # 1. the map
    inv = all(sp.expand(relabel(relabel(s)) - s) == 0 for s in SYMS)
    checks["1_relabelling_is_an_involution_and_keeps_q1.q2"] = inv and sp.expand(relabel(Q1Q2) - Q1Q2) == 0

    # 2. the identity behind the reading
    checks["2_(W+W')/2_equals_-q1.q2"] = sp.expand((W + relabel(W)) / 2 + Q1Q2) == 0

    # 3. the symmetrized kernel
    Ks = sp.expand((K + relabel(K)) / 2)
    ok3, chi = is_multiple_of_q1q2(Ks)
    chi = sp.factor(chi)
    checks["3_symmetrized_kernel_is_chi_q1.q2"] = ok3

    # 4. what the symmetrization removes
    removed = sp.expand(K - Ks)
    checks["4_removed_part_is_F1_slope_times_(W+q1.q2)"] = sp.cancel(removed - f11 * (W + Q1Q2)) == 0

    # 5. the second reading at p1 = p3 = 0
    at_rest = sp.expand(K.subs({s11: 0, s12: 0, s13: 0, s23: 0}))
    chi_rest = sp.cancel(-at_rest.coeff(s22))
    checks["5_chi_at_p1=p3=0_equals_chi"] = sp.cancel(chi_rest - chi) == 0

    # 6. the pole
    laurent = sp.series(chi, eps, 0, 2).removeO()
    chi_m1, chi_0, chi_1 = (sp.cancel(laurent.coeff(eps, n)) for n in (-1, 0, 1))
    checks["6_chi_pole_is_our_-1/3"] = chi_m1 == sp.Rational(-1, 3)

    # 7. controls
    ok_raw, _ = is_multiple_of_q1q2(K)
    ok_par, _ = is_multiple_of_q1q2(sp.expand((K + relabel(K, PARITY2)) / 2))
    checks["7_controls_fail_check_3"] = (not ok_raw) and (not ok_par)
    checks = {k: bool(v) for k, v in checks.items()}

    # the pieces, symmetrized (recorded, not checked: each alone need not be a multiple of q1.q2)
    pieces = {}
    for name, d in hard["T1_lam2_pieces"].items():
        P = form(d)
        Ps = sp.expand((P + relabel(P)) / 2)
        okp, chip = is_multiple_of_q1q2(Ps)
        pieces[name] = {"symmetrized": {k: str(sp.factor(v)) for k, v in coeffs(Ps).items()},
                        "multiple_of_q1.q2": bool(okp),
                        "q1.q2_coefficient": str(sp.factor(chip))}

    out = {
        "stage": "W5 D1 part 2, step 2b (NOTES 46): chi from the symmetrized kernel of step 2, committed JSON only",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out; m = 1; T^(1) = chi q1.q2 at lam^2",
        "reading": "only (K + K')/2 enters the second-order amplitude, K' the kernel at p2' = p1 + p3 - p2 "
                   "(the two static photons come from the same V)",
        "chi_exact_in_eps": str(chi),
        "chi_laurent": {"eps^-1": str(chi_m1), "eps^0": str(chi_0), "eps^1": str(chi_1)},
        "chi_at_rest_external": str(sp.factor(chi_rest)),
        "removed_part": {"coefficients": {k: str(sp.factor(v)) for k, v in coeffs(removed).items()},
                         "equals": "f11 (W + q1.q2), f11 = F1 slope of step 1"},
        "pieces_symmetrized": pieces,
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_hard.json (step 2, committed in 3aafa91)",
                   "helium/w5/d1_chi_engine.json (step 1): F1 - F1(0) at Q^1"],
    }
    (HERE / "d1_chi_sym.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    lines = ["W5 stage D1 part 2, step 2b: chi from the symmetrized kernel of step 2 (NOTES 46)",
             "Units: " + out["units"], "Reading: " + out["reading"], ""]
    lines.append(f"  chi (exact in eps): {out['chi_exact_in_eps']}")
    lines.append(f"  chi = ({chi_m1})/eps + ({chi_0}) + ({chi_1}) eps + O(eps^2)")
    lines.append(f"  chi from the s22 coefficient at p1 = p3 = 0: {out['chi_at_rest_external']}")
    lines.append("  removed part: " + json.dumps(out["removed_part"]))
    for k, v in pieces.items():
        lines.append(f"  piece {k}, symmetrized: multiple of q1.q2: {v['multiple_of_q1.q2']}; "
                     f"q1.q2 coefficient {v['q1.q2_coefficient']}")
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    (HERE / "d1_chi_sym_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
