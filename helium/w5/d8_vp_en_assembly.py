"""W5 stage D8, part 2b: the low-energy operator H_L^en rewritten, and the delta-type terms of E_VP^en assembled.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D8; section 17).
Exact (SymPy). What is ours and what is not:

  ours  - H_L^en = c_L Z nabla_1^2 delta^d(r_1) + (1<->2), c_L = -13/210 (alpha^2, m = 1): stage D8 part 1
          (d8_vp_lowenergy.json, the Uehling q^4 moment plus the Darwin term of the leading moment).
        - its rewriting on an eigenstate of H_0 (derived here):
            nabla^2 f = -[p,[p,f]] = -(p^2 f - 2 p f p + f p^2)   (checked on a generic function),
            p_1^2 phi = [2(E_0 - V) - p_2^2] phi,
          so <nabla_1^2 delta^d(r_1)> = 2<p_1 delta^d(r_1) p_1> - 4<(E_0 - V - p_2^2/2) delta^d(r_1)>, and
          V delta^d(r_1) = (-Z/r_2 + 1/r_2) delta^d(r_1), since [Z/r_1]_eps delta^d(r_1) = 0 in dimensional
          regularization and r = r_2 at r_1 = 0.
        - E_H = E_H1 + E_H2 = (-2/7 - 32/225 + 1/(15 eps)) alpha^4 <Z^3 delta^d(r_a)>: stage D8 part 2a
          (d8_vp_highenergy.json).
  input - the delta coefficient of the first-order leftovers of E_sec^en, taken AS PRINTED (PYP21r
          lines 2121-2122): (2 E_0 - 2/r_2 + <1/r> + Z^2/(2 eps) - 2 Z^2), in E_sec^en = -(2/(15 pi)){ ...
          pi Z delta^3(r_1) ... }. Its d-dimensional derivation (the Z^2/(2 eps) - 2 Z^2, from the
          singular operators X_2 and X_3) is not done; it is the part of E_VP^en that is not ours yet.

All terms are written in PYP21r's normalization, E = -(2/(15 pi)) { X pi Z delta^3(r_1) + Y p_1 pi Z delta^3(r_1) p_1
+ ... + (1<->2) } in alpha^7 m, atomic units (the conversion from m = 1 is the same alpha^7 for every term
here; the ln alpha that the rescaling of (Z alpha)^2/r_1^4 gives is not part of this assembly).

Output: helium/w5/d8_vp_en_assembly_output.txt and d8_vp_en_assembly.json.
Run:  python helium/w5/d8_vp_en_assembly.py   (a few seconds)

This script compares nothing with the printed final formula (PYP21r lines 2190-2195, VP:total); a
comparison script does that, after this output is pushed.
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

x, y, z = sp.symbols("x y z", real=True)
F = sp.Function("f")(x, y, z)
G = sp.Function("g")(x, y, z)
X3 = (x, y, z)


def grad(h):
    return [sp.diff(h, c) for c in X3]


def lap(h):
    return sum(sp.diff(h, c, 2) for c in X3)


def p_op(h):
    """p = -i nabla acting on h (a list of three components)."""
    return [-sp.I * sp.diff(h, c) for c in X3]


def double_commutator_check():
    """-(p^2 f - 2 p.f p + f p^2) g equals (nabla^2 f) g for generic f, g."""
    p2 = lambda h: -lap(h)
    pfp = -sp.I * sum(sp.diff(F * (-sp.I) * sp.diff(G, c), c) for c in X3)   # p_i (f p_i g)
    lhs = -(p2(F * G) - 2 * pfp + F * p2(G))
    return sp.simplify(sp.expand(lhs - lap(F) * G)) == 0


def main():
    lines = []

    def log(s=""):
        print(s)
        lines.append(s)

    d8a = json.loads((HERE / "d8_vp_lowenergy.json").read_text())
    d8h = json.loads((HERE / "d8_vp_highenergy.json").read_text())
    Z, E0, eps, inv_r2, p2sq, inv_r_avg = sp.symbols("Z E0 epsilon inv_r2 p2sq inv_r_avg")
    # c_L from part 1: "-(13*Z/210) alpha^2 nabla^2 delta^3(r_a), per electron"
    cL = -sp.Rational(13, 210)
    assert d8a["en_q2_kernel_coefficient_alpha2"] == "13*Z/210"
    log("W5 stage D8 part 2b: H_L^en rewritten, and the delta-type terms of E_VP^en assembled (exact)")
    log("")
    ok = double_commutator_check()
    log(f"1. nabla^2 f = -(p^2 f - 2 p f p + f p^2), on generic f, g: {ok}")
    assert ok
    # <nabla_1^2 delta(r_1)> = 2 <p1 delta p1> - 4 <(E0 - V - p2^2/2) delta(r_1)>, V delta(r_1) = (-Z + 1)/r_2 delta(r_1)
    V_at = (-Z + 1) * inv_r2
    lap_delta = {"pdp": 2, "delta": -4 * (E0 - V_at - p2sq / 2)}
    log("2. On an eigenstate: <nabla_1^2 delta^d(r_1)> = 2<p_1 delta p_1> - 4<(E_0 - V - p_2^2/2) delta^d(r_1)>,")
    log("   V delta^d(r_1) = (1 - Z)(1/r_2) delta^d(r_1)  ([Z/r_1]_eps delta^d(r_1) = 0; r = r_2 at r_1 = 0)")
    HL_delta = sp.expand(cL * Z * lap_delta["delta"])          # coefficient of delta^3(r_1), per electron, alpha^7 m
    HL_pdp = sp.expand(cL * Z * lap_delta["pdp"])              # coefficient of p_1 delta^3(r_1) p_1
    log(f"   H_L^en = c_L Z nabla_1^2 delta(r_1) + (1<->2), c_L = {cL} (part 1):")
    log(f"          = [{HL_delta}] delta^3(r_1) + [{HL_pdp}] p_1 delta^3(r_1) p_1 + (1<->2)")
    # normalization N = -(2/(15 pi)) * pi Z: E = N * X * delta(r_1)
    N = -sp.Rational(2, 15) * Z
    X_L = sp.expand(HL_delta / N)
    Y_L = sp.expand(HL_pdp / N)
    log(f"   in -(2/(15 pi)){{X pi Z delta(r_1) + Y p_1 pi Z delta(r_1) p_1}}: X_L = {X_L}, Y_L = {Y_L}")
    # E_H: (E_H1 + E_H2) Z^3 delta(r_1) per electron
    EH = sp.Rational(d8h["E_H1"]["finite"]) + sp.Rational(d8h["E_H2"]["finite"]) + sp.Rational(d8h["E_H2"]["pole"]) / eps
    X_H = sp.expand(EH * Z ** 3 / N)
    log(f"3. E_H = E_H1 + E_H2 = {EH} (part 2a) -> X_H = {X_H}")
    # E_sec^en's leftover delta coefficient, as printed (input)
    X_sec_printed = 2 * E0 - 2 * inv_r2 + inv_r_avg + Z ** 2 / (2 * eps) - 2 * Z ** 2
    log(f"4. Input, as printed (PYP21r lines 2121-2122): X_sec = {X_sec_printed}")
    X_tot = sp.expand(X_sec_printed + X_L + X_H)
    log("")
    log(f"Sum X_sec + X_L + X_H = {X_tot}")
    pole_tot = sp.simplify(sp.expand(X_tot * eps).subs(eps, 0))
    log(f"   its 1/eps part: {pole_tot}")
    log(f"   Y (the p_1 pi Z delta p_1 term) = {Y_L}  (only H_L^en has one)")
    res = {
        "double_commutator_identity": bool(ok),
        "c_L": str(cL),
        "H_L_en": {"delta(r_1) coefficient": str(HL_delta), "p1 delta(r_1) p1 coefficient": str(HL_pdp)},
        "X_L": str(X_L), "Y_L": str(Y_L), "X_H": str(X_H),
        "X_sec_input_as_printed": str(X_sec_printed),
        "X_total": str(X_tot),
        "X_total_pole": str(pole_tot),
        "symbols": "inv_r2 = 1/r_2, p2sq = p_2^2, inv_r_avg = <1/r>, E0 = E_0; per electron, (1<->2) added",
        "not_included": "the ln alpha from rescaling (Z alpha)^2/r_1^4 to atomic units; E_sec^en's other leftovers; WK",
    }
    (HERE / "d8_vp_en_assembly.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d8_vp_en_assembly_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
