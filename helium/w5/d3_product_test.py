"""W5 stage D3, part 2c: a product-state test of the two-electron bookkeeping in the second-order leftover of stage D3
part 2b (d3_x3.json), which the one-electron (hydrogen-like) limit cannot test.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 18g). Exact (SymPy). An internal test: no printed value
is used and nothing is compared with a paper.

The idea. Switch the electron-electron interaction off: V = -Z/r1 - Z/r2, no Breit term, no delta^3(r) terms, and
Q = -(Z/4)(1/r1 + 1/r2) (the b/r part of Q is there only to remove electron-electron terms, so b = 0). Then
H0 = h1 + h2, and the product phi_a(r1) phi_b(r2) of two hydrogenic nS orbitals is an eigenstate, E0 = e_a + e_b. It is
not antisymmetrized; the leftover's per-electron-plus-(1<->2) form does not need that, and with the electron-electron
interaction off no step used the triplet property. On this state:
  - <A G' B> (A = [P,[V,P]], B = H'^(4)) is the sum of the two one-electron terms: both operators are one-body, and G'
    cannot connect a change of electron 1 to a change of electron 2.
  - S_HR = <H_R' G' H_R> is a sum too: H_R' is one-body, and on the product H_R phi = (h_R(1) + h_R(2)) phi, with h_R(i)
    the one-electron H_R at that electron's own energy (the cross terms of -(1/2)(E0 - V)^2 and (1/4) nabla1^2 nabla2^2
    cancel; check 1 below).
  - So the rest, X1 + leftover, must be additive as well:
      [X1 + leftover] (two-electron form, on phi_a phi_b) = [X1 + leftover]_1e (a) + [X1 + leftover]_1e (b),
    the one-electron form being d3_x3.json's "one_electron". Both sides are exact in Z.
This tests the terms that couple the two electrons, which the one-electron limit does not see: X1 = -4 E0 E^(4) with
E0 = e_a + e_b and E^(4) = E4_a + E4_b, the E0 in the delta(r1) coefficient, the Z/r2 in u1 = E0 + Z/r2, the p2^2 in
Y1, the term -(1/2) p1^2 (Z/r1) p2^2, and the delta(r1)/r2 term, whose Z-dependent parts (from the third term and the
Darwin term) must cancel. It does not test the electron-electron pieces (<1/r>, the 1/r in u1 and Y1, the Breit
term), which are off.

The electron-electron pieces removed from d3_x3.json's leftover: Ev_inv_r = <1/r> -> 0; the -1/r in u1 and in Y1; the
Breit term p1^i (Z/r1) X^ij p2^j; and, from the delta(r1)/r2 coefficient, the -4 b that Q's b/r gives through the
third term (b = 1/2, d3_second_order.json).

Hydrogenic values: d7_hydrogen_ops.json (stage D7 part 2a): <Z^2/r^2>, <p Z^2/r^2 p>, <pi Z delta^3(r)>, E0 and E4;
<Z/r> = <p^2> = -2 E0 (virial theorem), and <p^2 (Z/r)> = <(p^2 phi) (Z/r) phi> = 2 E0 <Z/r> + 2 <Z^2/r^2>. The
singular <[Z^2/r^4]_eps> is one-body and has the same coefficient on both sides; it is kept as one symbol per orbital.
The same comparison with every one-orbital value a symbol (check 2) shows what the cross terms reduce to.

Output: helium/w5/d3_product_test.json and d3_product_test_output.txt.
Run:  python helium/w5/d3_product_test.py   (a few seconds)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent

Z = sp.Symbol("Z", positive=True)
E0, E4, EVR = sp.symbols("E0 E4 Ev_inv_r")
BREIT = "p1^i (Z/r1) X^ij p2^j"
DR2 = "pi Z delta(r1)/r2"
CONTROLS = ("X1 without its cross term", "delta(r1) coefficient 2 e_1 instead of 2 E0", "u1 without its Z/r2",
            "Y1 without its p2^2", "p1^2 (Z/r1) p2^2 dropped", "delta(r1)/r2 coefficient -Z (Darwin cross term twice)")


def hr_cross_cancels():
    """On phi_a(r1) phi_b(r2) with nabla_i^2 phi = -2 (e_i + Z/r_i) phi: H_R phi - (h_R(1) + h_R(2)) phi = 0 for the
    -(1/2)(E0 - V)^2 + (1/4) nabla1^2 nabla2^2 part (the -(Z/4) r_i.nabla_i/r_i^3 part is one-body)."""
    ea, eb, r1, r2 = sp.symbols("e_a e_b r_1 r_2", positive=True)
    w1, w2 = ea + Z / r1, eb + Z / r2
    two = -(w1 + w2) ** 2 / 2 + (-2 * w1) * (-2 * w2) / 4
    one = -w1**2 / 2 - w2**2 / 2
    return sp.expand(two - one) == 0


def ee_off(x3, b):
    """d3_x3.json's leftover and X1 with the electron-electron pieces removed (u1 and Y1 lose their 1/r by definition)."""
    loc = {"E0": E0, "E4": E4, "Ev_inv_r": EVR, "Z": Z}
    L = {k: sp.expand(sp.sympify(v, locals=loc).subs(EVR, 0)) for k, v in x3["leftover_d_dim"].items() if k != BREIT}
    L[DR2] = sp.expand(L[DR2] - 4 * (-b))
    x1 = sp.expand(sp.sympify(x3["X1"], locals=loc).subs(EVR, 0))
    return x1, L


def orbital(st, ops):
    """One-orbital expectation values: from d7_hydrogen_ops.json for a state name, or symbols if ops is None."""
    if ops is None:
        e, e4, d, s, pp, r4 = sp.symbols(f"e_{st} E4_{st} D_{st} S_{st} P_{st} R4_{st}")
        v = {"E0": e, "E4": e4, "pi Z delta^3(r)": d, "Z^2/r^2": s, "p Z^2/r^2 p": pp, "R4": r4}
    else:
        v = {k: sp.sympify(x, locals={"Z": Z}) for k, x in ops["states"][st].items() if not k.startswith("numeric")}
        v["R4"] = sp.Symbol(f"R4_{st}")
    e = v["E0"]
    v["Z/r"] = -2 * e
    v["1/r"] = -2 * e / Z
    v["p^2"] = -2 * e
    v["p^2 (Z/r)"] = 2 * e * v["Z/r"] + 2 * v["Z^2/r^2"]
    return v


def two_electron(x1, L, A, B, broken=None):
    """X1 + leftover on phi_A(r1) phi_B(r2); the (1<->2) partner is the same operator with electron 1 in B.
    'broken' names one deliberate error (a negative control)."""
    e0 = A["E0"] + B["E0"]
    if broken == CONTROLS[0]:
        tot = -4 * (A["E0"] * A["E4"] + B["E0"] * B["E4"])
    else:
        tot = x1.subs({E0: e0, E4: A["E4"] + B["E4"]})
    for P, R in ((A, B), (B, A)):               # electron 1 in orbital P, electron 2 in orbital R
        zr2 = 0 if broken == CONTROLS[2] else R["Z/r"]
        zr2_sq = 0 if broken == CONTROLS[2] else R["Z^2/r^2"]
        p2sq = 0 if broken == CONTROLS[3] else R["p^2"]
        ev = {"pi Z delta(r1)": P["pi Z delta^3(r)"], DR2: P["pi Z delta^3(r)"] * R["1/r"],
              "u1^2 Z/r1": (e0**2 + 2 * e0 * zr2 + zr2_sq) * P["Z/r"], "u1 Z^2/r1^2": (e0 + zr2) * P["Z^2/r^2"],
              "Y1": (e0 + R["Z/r"] - p2sq / 2) * P["Z^2/r^2"] - P["p Z^2/r^2 p"] / 2,
              "p1^2 (Z/r1) p2^2": P["p^2 (Z/r)"] * R["p^2"], "[Z^2/r1^4]_eps": P["R4"]}
        for k, c in L.items():
            if broken == CONTROLS[1] and k == "pi Z delta(r1)":
                c = c.subs(E0, P["E0"])
            if broken == CONTROLS[4] and k == "p1^2 (Z/r1) p2^2":
                c = 0
            if broken == CONTROLS[5] and k == DR2:
                c = c - Z
            tot += c.subs(E0, e0) * ev[k] if hasattr(c, "subs") else c * ev[k]
    return sp.expand(tot)


def one_electron(x3, A):
    one = {k: sp.sympify(v, locals={"E0": E0}) for k, v in x3["one_electron"]["leftover_d_dim"].items()}
    x1 = sp.sympify(x3["one_electron"]["X1"], locals={"E0": E0, "E4": E4})
    e = A["E0"]
    ev = {"pi Z delta(r)": A["pi Z delta^3(r)"], "[Z^2/r^4]": A["R4"], "E0^2 Z/r": e**2 * A["Z/r"],
          "E0 Z^2/r^2": e * A["Z^2/r^2"], "p Z^2/r^2 p": A["p Z^2/r^2 p"]}
    return sp.expand(x1.subs({E0: e, E4: A["E4"]}) + sum(c.subs(E0, e) * ev[k] for k, c in one.items()))


def K(o):
    """E4 - <pi Z delta>/2 - (3/2) e^2 + <Z^2/r^2>/2, which is 0 when E4 = <-p^4/8 + (pi Z/2) delta>."""
    return o["E4"] - o["pi Z delta^3(r)"] / 2 - sp.Rational(3, 2) * o["E0"] ** 2 + o["Z^2/r^2"] / 2


def main():
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    x3 = json.loads((HERE / "d3_x3.json").read_text())
    ops = json.loads((HERE / "d7_hydrogen_ops.json").read_text())
    b = sp.Rational(json.loads((HERE / "d3_second_order.json").read_text())["A_identities"]["Q"]["b"])
    log("W5 stage D3 part 2c: the product-state test of the two-electron bookkeeping in the second-order leftover")
    log("(exact, SymPy; internal, no printed value used)")
    log("")
    ok1 = hr_cross_cancels()
    log(f"1. On a product of hydrogenic orbitals, H_R phi = (h_R(1) + h_R(2)) phi: {ok1}  (so S_HR is additive)")
    x1, L = ee_off(x3, b)
    log(f"   X1 + leftover with the electron-electron interaction off (from d3_x3.json; Q's b = {b} removed):")
    log(f"   X1 = {x1};  " + "; ".join(f"{k}: {v}" for k, v in L.items()))
    ok_dr2 = L[DR2] == 0
    log(f"   the delta(r1)/r2 coefficient is {L[DR2]} (the third term's +Z and the Darwin term's -Z cancel): {ok_dr2}")
    # 2. symbolic orbitals: what the cross terms reduce to
    A, B = orbital("a", None), orbital("b", None)
    diff_sym = sp.factor(two_electron(x1, L, A, B) - one_electron(x3, A) - one_electron(x3, B))
    ok2 = sp.expand(diff_sym + 4 * (B["E0"] * K(A) + A["E0"] * K(B))) == 0
    log("2. With a symbol for each one-orbital value, (two-electron form) - (sum of one-electron forms) =")
    log(f"   {diff_sym}")
    log(f"   = -4 (e_b K_a + e_a K_b) with K = E4 - <pi Z delta>/2 - (3/2) e^2 + <Z^2/r^2>/2: {ok2}")
    log("   K = 0 says E4 = <-p^4/8 + (pi Z/2) delta>, with <p^4> = 4 <(e + Z/r)^2> = 4 (<Z^2/r^2> - 3 e^2).")
    kvals = {st: str(sp.simplify(K(orbital(st, ops)))) for st in ("1s", "2s", "3s", "4s", "5s")}
    ok_k = all(v == "0" for v in kvals.values())
    log(f"   K for the five D7 orbitals: {kvals}: all zero: {ok_k}")
    # 3. the hydrogenic orbitals themselves: pairs with a = b and both orders
    pairs = [("1s", "1s"), ("1s", "2s"), ("2s", "1s"), ("2s", "2s"), ("2s", "3s"), ("1s", "4s"), ("3s", "5s"), ("4s", "5s")]
    res3 = {}
    for a, bb in pairs:
        oa, ob = orbital(a, ops), orbital(bb, ops)
        res3[f"{a} {bb}"] = str(sp.simplify(two_electron(x1, L, oa, ob) - one_electron(x3, oa) - one_electron(x3, ob)))
        log(f"3. product {a} x {bb}: (two-electron form) - (sum of one-electron forms) = {res3[f'{a} {bb}']}")
    ok3 = all(v == "0" for v in res3.values())
    # negative controls on 1s x 2s: each deliberate error in a cross term must break the identity
    controls = {}
    oa, ob = orbital("1s", ops), orbital("2s", ops)
    for name in CONTROLS:
        d = sp.simplify(two_electron(x1, L, oa, ob, broken=name) - one_electron(x3, oa) - one_electron(x3, ob))
        controls[name] = str(d)
        log(f"   negative control ({name}), 1s x 2s: difference {d}")
    ok_neg = all(v != "0" for v in controls.values())
    log(f"   every negative control gives a nonzero difference: {ok_neg}")
    ok = ok1 and ok_dr2 and ok2 and ok_k and ok3 and ok_neg
    log("")
    log(f"All checks pass: {ok}")
    assert ok
    res = {"stage": "D3 part 2c",
           "what": "X1 + leftover of d3_x3.json, electron-electron interaction off, on products of hydrogenic nS orbitals, "
                   "minus the sum of the one-electron forms (d3_x3.json one_electron); must vanish",
           "hr_cross_cancels": ok1, "Q_b_removed": str(b),
           "ee_off": {"X1": str(x1), "leftover": {k: str(v) for k, v in L.items()}},
           "delta_r1_over_r2_cancels": ok_dr2,
           "symbolic_difference": str(diff_sym), "symbolic_difference_is_minus4_eb_Ka_plus_ea_Kb": ok2,
           "K_hydrogenic": kvals, "pairs": res3, "negative_controls_1s_2s": controls, "all_pass": ok}
    (HERE / "d3_product_test.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d3_product_test_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
