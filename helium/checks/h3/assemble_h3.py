#!/usr/bin/env python3
"""Task H3: compare our expectation values with PYP21 Table 4 and assemble E_exch (exploratory, D-003).

Run from the repository root after run_h3.py:

    python helium/checks/h3/assemble_h3.py > helium/checks/h3/assemble_h3_output.txt

Inputs
------
- Our values: helium/checks/h3/results_23S.json and results_23P.json (run_h3.py). The value of
  each operator is the one at the largest basis size Ω_max. Its uncertainty is an **estimate**:
  u = (basis-tail estimate from the last two changes with Ω, see basis_uncertainty) + |v(n) − v(n')|,
  the change between two quadrature orders at Ω_max (zero for the exact operators).
- PYP21 = Patkos, Yerokhin & Pachucki, Phys. Rev. A 103, 042809 (2021), arXiv:2103.01037v2:
  Table 4 (Q_i), Tables 2-3 row 2 (the second-order sum S_EX), Table 5 (E_exch), all from the
  transcription-checked helium/targets/reference_values.yaml (claim T-002), read with C0's reader.
- The formula: E_exch = EXCH_FIRST + EXCH_SEC from helium/checks/c0/formulas.py, the
  transcription of PYP21 lines 245-258 and 272-275 that C0's check_formula_transcription.py
  confirmed mechanically. Its coefficients come from PYP20's eq:H7exch, whose dominant term
  X1 re-derived (claims P-011, P-013) and whose mapping to the Q_i C4a checked (claim P-018).
- 1/α = 137.035999206 (PYP21 Table 6 caption, line 865, as C0); L = ln(α⁻²/2); Z = 2.
"""

import json
import pathlib
import sys
from decimal import Decimal

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
import formulas as fm  # noqa: E402
from c0_reassemble import load_inputs, load_records  # noqa: E402

STATES = ("2^3S", "2^3P")
FILES = {"2^3S": HERE / "results_23S.json", "2^3P": HERE / "results_23P.json"}
EXACT_OPS = ("Q1", "Q3", "Q52", "Q6T", "Q7", "Q53")
QUAD_OPS = ("Q9", "Q10", "Q18", "Q25", "Q54", "Q55", "Q58", "Q59", "Q60", "Q61", "Q62", "Q63")
EXCH_OPS = ("Q3", "Q6T", "Q10", "Q18", "Q25", "Q52", "Q54", "Q55", "Q58", "Q60", "Q61", "Q62", "Q63")
SEC_OPS = ("Q7", "Q9", "Q10", "Q53", "Q59")
INV_ALPHA = "137.035999206"


def our_values(state):
    data = json.loads(FILES[state].read_text())
    runs = data["runs"]
    last, prev = runs[-1], runs[-2]
    qcheck = data.get("quadrature_check", {}).get("values", {})
    vals, unc, table = {}, {}, {}
    for op in EXACT_OPS + QUAD_OPS:
        src = "exact" if op in EXACT_OPS else "quadrature"
        series = [(r["omega"], r["N"], float(r[src][op])) for r in runs]
        v = float(last[src][op])
        u = basis_uncertainty([x for _, _, x in series])
        if src == "quadrature" and op in qcheck:
            u += abs(v - float(qcheck[op]))
        vals[op], unc[op], table[op] = v, u, series
    meta = {"omega": last["omega"], "N": last["N"], "E": last["exact"]["E"], "E_series": [
        (r["omega"], r["N"], r["exact"]["E"]) for r in runs], "runs": runs, "qcheck": qcheck}
    return vals, unc, table, meta


def basis_uncertainty(values):
    """Estimate of the basis-truncation error of the last value of a sequence (Ω step 2).

    With d2 the last change and d1 the one before, and q = |d2/d1|: if q < 0.8, the geometric
    tail |d2| q/(1 − q); otherwise (irregular or slow convergence) 3|d2|. Never less than |d2|.
    This is an estimate, not a bound.
    """
    d2 = abs(values[-1] - values[-2])
    d1 = abs(values[-2] - values[-3]) if len(values) >= 3 else 0.0
    if d1 > 0 and d2 / d1 < 0.8:
        q = d2 / d1
        return max(d2, d2 * q / (1 - q))
    return 3 * d2


def digits_agreeing(ours, printed):
    """True if our value, rounded to the printed number of decimals, equals the printed value."""
    d = -Decimal(printed).as_tuple().exponent
    q = Decimal(1).scaleb(-d)
    return Decimal(repr(ours)).quantize(q) == Decimal(printed)


def evaluate(expr, env):
    """Evaluate a SymPy expression at 40 digits with the given symbol values (decimal strings)."""
    subs = {sp.Symbol(k): sp.Float(v, 40) if isinstance(v, str) else v for k, v in env.items()}
    return float(sp.N(expr.subs(subs), 40))


def main():
    records = load_records()
    inp, t5, _ = load_inputs(records)
    common = {"Z": sp.Integer(2), "L": sp.log(sp.Rational(INV_ALPHA) ** 2 / 2)}
    first, sec = fm.EXCH_FIRST, fm.EXCH_SEC
    out = {}
    print("Task H3: our expectation values versus PYP21 Table 4, and E_exch (exploratory, DEVIATIONS.md D-003)")
    print("Estimates unless marked exact; u = basis-tail estimate (basis_uncertainty) + |v(n=14) − v(n=18)| (an estimate).")
    print()
    for st in STATES:
        vals, unc, table, meta = our_values(st)
        print(f"== {st}: Ω_max = {meta['omega']}, N = {meta['N']}, E = {meta['E']}")
        print(f"{'op':5} {'ours':>16} {'u (est.)':>9} {'Table 4':>12} {'ours−T4':>11} {'agree':>5}")
        rows = {}
        for op in EXACT_OPS + QUAD_OPS:
            printed = inp[st].get(op)
            if printed is None:
                print(f"{op:5} {vals[op]:16.10f} {unc[op]:9.1e} {'—':>12}")
                continue
            diff = vals[op] - float(printed)
            ok = digits_agreeing(vals[op], printed)
            rows[op] = {"ours": vals[op], "u": unc[op], "table4": printed, "diff": diff, "rounds_to_table": ok}
            tag = "exact" if op in EXACT_OPS else ""
            print(f"{op:5} {vals[op]:16.10f} {unc[op]:9.1e} {printed:>12} {diff:11.2e} {('yes' if ok else 'NO'):>5} {tag}")
        # E_exch
        env_ours = dict(common)
        env_t4 = dict(common)
        for name in fm.Q_NAMES:
            if name in inp[st]:
                env_t4[name] = inp[st][name]
        for op in EXCH_OPS + SEC_OPS:
            env_ours[op] = repr(vals[op])
        env_ours["S_EX"] = env_t4["S_EX"] = inp[st]["S_EX"]
        e1_ours, e1_t4 = evaluate(first, env_ours), evaluate(first, env_t4)
        e2_ours, e2_t4 = evaluate(sec, env_ours), evaluate(sec, env_t4)
        # sensitivity: dE/dQ for each operator, and the error budget
        budget, contrib = 0.0, {}
        for op in EXCH_OPS + SEC_OPS:
            c = evaluate(sp.diff(first + sec, sp.Symbol(op)), env_ours)
            contrib[op] = {"coeff": c, "delta_E": c * (vals[op] - float(inp[st][op])), "u_E": abs(c) * unc[op]}
            budget += abs(c) * unc[op]
        t5_val = t5[("$E^{(7)}_{\\rm exch}$", st)]["value"]
        print()
        print(f"E_exch first order:  ours {e1_ours:.6f}   from Table 4 {e1_t4:.6f}")
        print(f"E_exch^sec:          ours {e2_ours:.6f}   from Table 4 {e2_t4:.6f}"
              f"   (S_EX = {inp[st]['S_EX']} from PYP21 Table {2 if st == '2^3S' else 3}, not recomputed)")
        tot_o, tot_t = e1_ours + e2_ours, e1_t4 + e2_t4
        print(f"E_exch total:        ours {tot_o:.6f} ± {budget:.1e} (estimate)   "
              f"from Table 4 {tot_t:.6f}   PYP21 Table 5 {t5_val}")
        print(f"ours − Table 5 = {tot_o - float(t5_val):+.6f} α⁷m; ours − (Table 4 assembled) = {tot_o - tot_t:+.6f} α⁷m")
        print("Contribution of each operator's difference (ours − Table 4) to E_exch, in α⁷m:")
        for op in EXCH_OPS + SEC_OPS:
            c = contrib[op]
            print(f"   {op:5} dE/dQ = {c['coeff']:+10.5f}   ΔE = {c['delta_E']:+.2e}   u_E = {c['u_E']:.1e}")
        print()
        out[st] = {"operators": rows, "E_exch_first_ours": e1_ours, "E_exch_first_t4": e1_t4,
                   "E_exch_sec_ours": e2_ours, "E_exch_ours": tot_o, "E_exch_u": budget,
                   "E_exch_t4": tot_t, "E_exch_table5": t5_val, "contributions": contrib,
                   "omega_max": meta["omega"], "N": meta["N"], "E": meta["E"]}
    (HERE / "assemble_h3.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
