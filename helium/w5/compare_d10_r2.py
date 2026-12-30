#!/usr/bin/env python3
"""W5 stage D10 part 5, step 1: compare R2's one-electron operator (d10_r2_hydrogen.json, pushed in 927f70b before
this script) with the d-dimensional result of D2 part 1 (d2_h5_se.json) and with D3 part 1's c0. Internal: no printed
value is read here. (D3 part 1 fixed c0 by matching CODATA 2022's hydrogen nS self-energy and D2 part 1 derived the
same c0 from the Feynman rules; this script reads only their committed JSON.)

    python helium/w5/compare_d10_r2.py      # writes compare_d10_r2.json and compare_d10_r2_output.txt (seconds)

Rows (all in units of alpha/pi times nabla^2 V per electron, m = 1, Lambda = alpha^2 lambda):
  1. the whole spin-independent H'^(5)_SE: R2 against D2's d -> 3 limit;
  2. the same against D3's c0;
  3. term by term (expected to differ, a reading of where each scheme puts the constant):
     the vertex part, R2's [F1' + F2/4] above K against D2's E_H0 = F1' + F2/4 at d -> 3 (only its pole and finite part);
     the tail, R2's T(Lambda, K) against D2's I_eps (pole and finite part).
"""

import json
import pathlib
import sys

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def main(outdir=HERE):
    r2 = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    d2 = json.loads((HERE / "d2_h5_se.json").read_text())
    d3 = json.loads((HERE / "d3_second_order.json").read_text())["D_coefficients"]
    al, lam = sp.symbols("alpha lambda", positive=True)
    lnLam, lnK, lnmu, eps = sp.symbols("ln_Lambda ln_K ln_mu epsilon")
    loc = {"ln_Lambda": lnLam, "ln_K": lnK, "ln_mu": lnmu}
    R2 = sp.sympify(r2["R2"], locals=loc)
    R2_al = sp.expand(R2.subs(lnLam, 2 * sp.log(al) + sp.log(lam)))
    def parse(s):  # "lambda" is a Python keyword, so it is renamed before parsing
        s = s.replace("ln(", "log(").replace("lambda", "lam")
        return sp.expand(sp.expand_log(sp.sympify(s, locals={"alpha": al, "lam": lam}), force=True))
    D2 = parse(d2["d3_limit_at_Lambda_alpha2_lambda"])
    C0 = parse(d3["c0_SE_over_alpha_over_pi"])
    rows = []
    rows.append(("1 whole H'(5)_SE, R2 vs D2 part 1 (d -> 3)", str(R2_al), str(D2), sp.simplify(R2_al - D2) == 0))
    rows.append(("2 whole H'(5)_SE, R2 vs D3 part 1's c0", str(R2_al), str(C0), sp.simplify(R2_al - C0) == 0))
    # term by term: where the constant 5/18 sits
    above = sp.sympify(r2["vertex_above_K"], locals=loc)
    tailR2 = sp.sympify(r2["tail_T"], locals=loc)
    EH0 = sp.sympify(d2["E_H0_spin_independent_exact"], locals={"epsilon": eps})
    Ieps_full = sp.sympify(d2["H5_SE_spin_independent_exact"].replace("I_eps", "0"), locals={"epsilon": eps})
    same_split = sp.simplify(EH0 - Ieps_full) == 0  # D2's string is I_eps + (E_H0)
    const_vertex_R2 = sp.expand(above.subs(lnK, 0))
    const_tail_R2 = sp.expand(tailR2.subs({lnK: 0, lnLam: 0}))
    EH0_finite = sp.expand(sp.series(EH0, eps, 0, 1).removeO() - sp.series(EH0, eps, 0, 1).removeO().coeff(eps, -1) / eps)
    rows.append(("3a vertex part's constant: R2 above K (at ln K = 0) vs D2's E_H0 finite part",
                 str(const_vertex_R2), str(EH0_finite), None))
    rows.append(("3b the tail: R2's T(Lambda, K) (its constant, at ln K = ln Lambda = 0) vs I_eps of D3 part 1 (pole; finite part)",
                 f"{tailR2} (constant {const_tail_R2})", f"{d3['I_eps_pole']}/eps; {d3['I_eps_finite']}", None))
    lines = ["W5 stage D10 part 5, step 1: R2's one-electron operator against D2 part 1 and D3 part 1 (compare_d10_r2.py)",
             "Units: alpha/pi times nabla^2 V per electron, m = 1, Lambda = alpha^2 lambda. Internal: no printed value read.", ""]
    for name, a, b, eq in rows:
        verdict = "equal" if eq else ("DIFFERENT" if eq is False else "(a reading, not a check)")
        lines.append(f"{name}:\n   R2: {a}\n   other: {b}\n   -> {verdict}")
    checks = {"1_R2_equals_D2": rows[0][3], "2_R2_equals_D3_c0": rows[1][3], "D2_split_is_I_eps_plus_E_H0": same_split,
              "R2_inputs_all_checks_pass": bool(r2["all_checks_pass"]), "D2_all_checks_pass": bool(d2["all_checks_pass"])}
    lines.append("")
    lines.append("Reading: in d dimensions the constant 5/18 sits in the tail I_eps and E_H0 is a pure pole; in R2 the"
                 " tail has no constant and 5/18 = (1/3)(5/6) sits in the vertex above K, from the soft region's -5/6"
                 " (transverse -1, longitudinal + scalar +1/6). The parts differ; the sums are equal.")
    lines.append("")
    lines.append("Checks: " + ", ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    lines.append(f"All checks pass: {all(checks.values())}")
    out = {"stage": "D10 part 5, step 1 comparison", "rows": [{"row": r[0], "R2": r[1], "other": r[2],
                                                               "equal": r[3]} for r in rows],
           "checks": {k: bool(v) for k, v in checks.items()}, "all_checks_pass": bool(all(checks.values())),
           "inputs": ["d10_r2_hydrogen.json (927f70b)", "d2_h5_se.json", "d3_second_order.json (c0)"]}
    (outdir / "compare_d10_r2.json").write_text(json.dumps(out, indent=1) + "\n")
    text = "\n".join(lines)
    (outdir / "compare_d10_r2_output.txt").write_text(text + "\n")
    print(text)
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    od = HERE
    if len(sys.argv) > 2 and sys.argv[1] == "--outdir":
        od = pathlib.Path(sys.argv[2])
    sys.exit(main(od))
