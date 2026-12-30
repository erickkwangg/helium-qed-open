#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3 comparison (NOTES 45b "What it tests" (b), 48g item 2), written after step 3c's output
(d1_chi_mu_gate.json, 93e5fa3).

    python helium/w5/compare_d1_chi_mu.py   # writes compare_d1_chi_mu.json and compare_d1_chi_mu_output.txt

Internal: every value is our own committed output; no printed value is read. Exact values agree only by equality
(PREREGISTRATION.md section 2).

Rows:
  1. chi_R2 from its own amplitude (step 3b's mu^0 part, read by step 3c) against 41b's chi_R2, the value R2's
     Z^2/r1^4 block requires (d10_r2_chi_blocks.json);
  2. their constants;
  3. the ln_mu coefficient against 2 chi_{-1}, with chi_{-1} from step 2b (d1_chi_sym.json), our d-dimensional chi;
  4. word A's gap (37b, d10_r2_l3_soft.json) against chi_R2's constant minus step 2b's chi_0: the scheme difference
     that only an independent chi_R2 can test (41c);
  5. a control: 41b's chi_R2 with word A taken without its gap (d10_r2_chi_blocks.json) must differ from row 1's
     value, so the comparison can fail.
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ln_mu = sp.symbols("ln_mu")
LOC = {"ln_mu": ln_mu}


def main():
    gate = json.loads((HERE / "d1_chi_mu_gate.json").read_text())
    blocks = json.loads((HERE / "d10_r2_chi_blocks.json").read_text())
    l3 = json.loads((HERE / "d10_r2_l3_soft.json").read_text())
    symj = json.loads((HERE / "d1_chi_sym.json").read_text())
    if not gate.get("gate_open") or gate.get("chi_R2_read") is None:
        print("step 3c's gate is closed: nothing to compare")
        return 1
    ours = sp.sympify(gate["chi_R2_read"], locals=LOC)
    req = sp.sympify(blocks["chi_R2"], locals=LOC)
    req_c = sp.sympify(blocks["chi_R2_constant"])
    laur = symj["chi_laurent"]
    if isinstance(laur, str):
        laur = json.loads(laur.replace("'", '"'))
    chi_m1, chi_0 = sp.Rational(laur["eps^-1"]), sp.Rational(laur["eps^0"])
    gap_A = sp.Rational(l3["A_word_gap"])
    ctl = sp.sympify(blocks["control_chi_R2_word_A_without_gap"], locals=LOC)
    ours_c = sp.expand(ours).subs(ln_mu, 0)
    rows = [
        ("1_chi_R2_equals_41b", str(ours), str(req), sp.expand(ours - req) == 0),
        ("2_constant_equals_41b", str(ours_c), str(req_c), sp.expand(ours_c - req_c) == 0),
        ("3_ln_mu_coefficient_is_2_chi_m1", str(sp.expand(ours).coeff(ln_mu)), str(2 * chi_m1),
         sp.expand(sp.expand(ours).coeff(ln_mu) - 2 * chi_m1) == 0),
        ("4_word_A_gap_equals_chi_R2_const_minus_chi0", str(ours_c - chi_0), str(gap_A),
         sp.expand(ours_c - chi_0 - gap_A) == 0),
        ("5_control_word_A_without_gap_differs", str(ctl), str(ours), sp.expand(ctl - ours) != 0),
    ]
    out = {
        "stage": "W5 D1 part 2, step 3 comparison: chi_R2 from its own amplitude against R2's bookkeeping",
        "units": "alpha/pi; ln_mu = ln(mu/m)",
        "inputs": ["helium/w5/d1_chi_mu_gate.json (step 3c: chi_R2 read from step 3b's mu^0 part)",
                   "helium/w5/d10_r2_chi_blocks.json (41b: chi_R2 required by the Z^2/r1^4 block; its control)",
                   "helium/w5/d10_r2_l3_soft.json (37b: word A's gap)",
                   "helium/w5/d1_chi_sym.json (step 2b: chi_{-1} and chi_0 in d dimensions)"],
        "rows": {r[0]: {"ours": r[1], "against": r[2], "equal_or_as_required": bool(r[3])} for r in rows},
        "all_rows_pass": bool(all(r[3] for r in rows)),
    }
    lines = ["W5 D1 part 2, step 3 comparison (internal; exact values agree only by equality)"]
    lines += [f"  {r[0]}: ours {r[1]}; against {r[2]}; {'pass' if r[3] else 'FAIL'}" for r in rows]
    lines.append(f"  all rows pass: {out['all_rows_pass']}")
    (HERE / "compare_d1_chi_mu.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    (HERE / "compare_d1_chi_mu_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if out["all_rows_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
