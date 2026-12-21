#!/usr/bin/env python3
"""W3 (E_L3, ahead of its turn): the large-k constant F_3 of P_L3 for 2^3S and 2^3P. Run 2 (2026-12-21).
A quick check of the conventions of E_L3 (NOTES.md section 9f, item 4). Every number is an **estimate**.

Source: YPP18 = arXiv:1808.00806v3 (bethe_rel_v4.tex), lines 880-885: F_3 = <E - V - 1/(5 r)>, the coefficient
of k in k P_L3(k) (label `eq:PL3`). With V = -Z/r1 - Z/r2 + 1/r and PYP21 Table 4's Q53 = <1/r1>, Q7 = <1/r>:

    F_3 = E + 2 Z Q53 - (6/5) Q7.

One electron: F_3 = E + Z <1/r> = Z^2/2, run 1's exact value (tested against hydrogen_el.constants).

RULE F3 (fixed here, pushed before the number is formed; rule R0 of NOTES.md)
- Inputs: E, Q53 and Q7 as H3 stored them, exact for each variational state (helium/checks/h3/results_23S.json,
  results_23P.json, the runs of Omega = 16 and 18).
- Value: F_3 at Omega = 18. u = 2 |F_3(18) - F_3(16)| (PREREGISTRATION.md section 2).
- Reported beside it, not part of the value: -E - Q7/5, which equals F_3 when the virial theorem <V> = 2E holds.
- Then, and only after the value is pushed: compare_el3_constants.py compares F_3 with YPP18 Table 1.
  I have not seen Table 1's F_3 in this run (the lines printed earlier were A_2, D_2 and E_L2).

    python helium/w3/el3_f3.py --out helium/w3/el3_f3.json
"""
import argparse
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
H3 = HERE.parents[0] / "checks" / "h3"


def f3(E, Z, q53, q7):
    """F_3 = <E - V - 1/(5 r)> for two electrons with <1/r1> = <1/r2> = q53. Floats, Fractions or SymPy."""
    return E + 2 * Z * q53 - 6 * q7 / 5


def helium_f3(state, Z=2):
    runs = {r["omega"]: r["exact"] for r in json.loads((H3 / f"results_{state.replace('^', '')}.json").read_text())["runs"]}
    rows = {}
    for omega in (16, 18):
        e = runs[omega]
        E, q53, q7 = float(e["E"]), float(e["Q53"]), float(e["Q7"])
        rows[omega] = {"F3": f3(E, Z, q53, q7), "virial_form": -E - q7 / 5, "E": E, "Q53": q53, "Q7": q7}
    value = rows[18]["F3"]
    return {"state": state, "F3": {"value": value, "u": 2 * abs(value - rows[16]["F3"])},
            "virial_form_minus_F3": rows[18]["virial_form"] - value, "rows": rows,
            "label": "estimate; rule F3 of el3_f3.py: exact matrix values of H3 at Omega = 18; u = twice the step from 16"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    args = ap.parse_args()
    out = {state: helium_f3(state) for state in ("2^3S", "2^3P")}
    print(json.dumps({s: {k: v for k, v in o.items() if k != "rows"} for s, o in out.items()}, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
