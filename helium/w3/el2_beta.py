#!/usr/bin/env python3
"""W3 step 3 (2^3S): beta_L2, our E_L2 in the convention of YPP22b (arXiv:2207.04722v1). Run 4 (2026-12-21).
Every number is an **estimate**. The same quantity as E_L2 in another convention: reported beside YPP22b
Table 1, not counted as a second test (NOTES.md section 2, "What is compared").

    python helium/w3/el2_beta.py --out helium/w3/el2_beta_23S.json
    python helium/w3/el2_beta.py --e2b helium/w3/el2_23S_c.json --rule-name E2c --out helium/w3/el2_beta_23S_c.json
(The second line is run 5's: the same rule BL2 with rule E2c's value as its input; the formula, the u and the
built-in check are unchanged. Only the label of the input changes.)

RULE BL2 (written and pushed while rule E2b's rows were being computed; no E2b value existed, and I had not
opened YPP22b's tables or the target records' values).
YPP22b, the unnumbered equation after its Tables (source lines 712-716), moves the cut of the logarithmic terms
from 1 a.u. to Z^2 a.u. and divides by the density at the nucleus:
    beta_Li = [E_Li + (2/3 pi) ((C_i/2) ln^2 Z^2 + D_i ln Z^2)] / (Z^3 <delta(r1) + delta(r2)>),
with YPP22b's own constants. For i = 2 its P_L2, C_2 and D_2 are twice YPP18's (source lines 601-602), so in
YPP18's normalization, which is the one of this folder (E_L2 = (4/3 pi) int ...):
    beta_L2 = [E_L2 + (4/3 pi) ((C_2/2) ln^2 Z^2 + D_2 ln Z^2)] / (Z^3 <delta>),     <delta> = -B_2/(4 sqrt2 Z^2 pi).
Inputs: E_L2 and its u from rule E2b (el2_23S_b.json); C_2, D_2, B_2 and their u from run 2 (el2_d2_23S.json).
    u(beta_L2) = [u(E_L2) + (4/3 pi) ((ln^2 Z^2/2) u(C_2) + ln Z^2 u(D_2))] / (Z^3 <delta>)
                 + |beta_L2| u(B_2)/|B_2|.
If rule E2b gives no value, this rule gives none.

BUILT-IN CHECK (our own numbers only; any failure: no value). For one electron beta_L2 cannot depend on Z. With
run 1's E_L2 and exact constants of the hydrogen-like 1s state (hydrogen_el_Z1.json, hydrogen_el_Z2.json,
hydrogen_el.constants) the formula must give the same number at Z = 1, where both logarithms vanish and
beta_L2 = pi E_L2, and at Z = 2, to 1e-10. This tests the factor 4/3 pi, the power of Z and the sign of the
logarithmic terms.

THEN, and only after el2_beta_23S.json is pushed: compare_el2_beta.py compares it with YPP22b Table 1 (row
Z = 2, column beta_L2) under the section 2 rule.
"""
import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

PREF = 4 / (3 * math.pi)


def beta_l2(e_l2, c2, d2, delta_sum, Z):
    """beta_L2 of the docstring; c2, d2 in YPP18's normalization, delta_sum = <delta(r1) + delta(r2)>."""
    lz = math.log(Z * Z)
    return (e_l2 + PREF * (c2 / 2 * lz * lz + d2 * lz)) / (Z**3 * delta_sum)


def delta_from_b2(b2, Z):
    return -b2 / (4 * math.sqrt(2) * Z * Z * math.pi)


def one_electron_check():
    """beta_L2 of the hydrogen-like 1s state at Z = 1 and Z = 2 from run 1's numbers; they must agree."""
    import hydrogen_el as hyd
    out = {}
    for Z in (1, 2):
        c = {k: float(v) for k, v in hyd.constants(Z)[2].items()}
        e = float(json.loads((HERE / f"hydrogen_el_Z{Z}.json").read_text())["parts"]["E_L2"]["value"])
        out[Z] = beta_l2(e, c["C"], c["D"], delta_from_b2(c["B"], Z), Z)
    return out


def apply_rule(e2b, d2file, Z=2, rule_name="E2b"):
    res = {"value": None,
           "label": "estimate; rule BL2 of el2_beta.py (E_L2 of rule %s in YPP22b's convention)" % rule_name}
    chk = one_electron_check()
    res["one_electron_beta_L2"] = {"Z=1": chk[1], "Z=2": chk[2], "difference": chk[2] - chk[1]}
    if abs(chk[2] - chk[1]) > 1e-10:
        res["why"] = "the one-electron check fails"
        return res
    if e2b["rule"]["value"] is None:
        res["why"] = "rule %s gives no value" % rule_name
        return res
    e, ue = e2b["rule"]["value"], e2b["rule"]["u"]
    b2, c2, d2 = (d2file[k]["value"] for k in ("B2", "C2", "D2"))
    ub, uc, ud = (d2file[k]["u"] for k in ("B2", "C2", "D2"))
    delta = delta_from_b2(b2, Z)
    lz = math.log(Z * Z)
    value = beta_l2(e, c2, d2, delta, Z)
    budget = {"E_L2 (rule %s)" % rule_name: ue / (Z**3 * delta),
              "C_2": PREF * lz * lz / 2 * uc / (Z**3 * delta),
              "D_2": PREF * lz * ud / (Z**3 * delta),
              "delta (through B_2)": abs(value) * ub / abs(b2)}
    res.update({"value": value, "u": sum(budget.values()), "budget": budget,
                "inputs": {"E_L2": e, "u(E_L2)": ue, "C_2": c2, "D_2": d2, "delta_sum": delta, "Z": Z,
                           "log_terms_(4/3pi)(C/2 ln^2 Z^2 + D ln Z^2)": PREF * (c2 / 2 * lz * lz + d2 * lz)}})
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--e2b", default=str(HERE / "el2_23S_b.json"))
    ap.add_argument("--rule-name", default="E2b", help="the rule whose value --e2b holds (run 5: E2c)")
    ap.add_argument("--out")
    args = ap.parse_args()
    res = apply_rule(json.loads(pathlib.Path(args.e2b).read_text()),
                     json.loads((HERE / "el2_d2_23S.json").read_text()), rule_name=args.rule_name)
    print(json.dumps(res, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps({"state": "2^3S", "quantity": "beta_L2 (YPP22b's convention)",
                                                      "rule": res}, indent=1) + "\n")


if __name__ == "__main__":
    main()
