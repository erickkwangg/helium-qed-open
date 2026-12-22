#!/usr/bin/env python3
"""W3 run 14 (addendum): does a third exponent pair give a better 2^3P state for the response functions?
A **diagnostic of the state only**: no response, no value of any part of E_L, nothing compared with a
published number. Every number is an **estimate**.

    python helium/w3/state_p_scan.py --omega 6 --third 1 2 --out helium/w3/state_p_scan_rows/O6_1_2.json
    python helium/w3/state_p_scan.py --table helium/w3/state_p_scan_rows/*.json

Why (NOTES.md 22e): a row's response P_L2(k) of 2^3P tends at large k to the state's own direct A_2 (rule A2P's
first route, el2_p_a2.row_p), not to the true one, and that constant converges slowly with the standard pairs
(3/5, 2), (5/2, 5/2) of helium/wavefunctions/states.py: 5.65e-4, 1.00e-4, 2.0e-5 above rule A2P's value at
Omega = 6, 8, 10. The measure here: the own A_2 of a state with a third pair minus rule A2P's value (our own
number, from expectation values that converge fast), against the number of functions, beside the energy.
"""
import argparse
import json
import pathlib
import sys
import time
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))

STANDARD = [(Fraction(3, 5), Fraction(2)), (Fraction(5, 2), Fraction(5, 2))]


def a2_value():
    return json.loads((HERE / "el2_a2_g3_23P.json").read_text())["rules"]["A2"]["value"]


def one(third, omega, order):
    import el2_p_a2
    from states import solve_state
    sets = STANDARD + ([tuple(Fraction(x) for x in third)] if third else [])
    t0 = time.time()
    st = solve_state("2^3P", omega, sets=sets)
    t1 = time.time()
    own = el2_p_a2.row_p(st, order)
    return {"label": "diagnostic of the 2^3P state (estimates); no response, no value", "omega": omega, "order": order,
            "sets": [[str(a), str(b)] for a, b in sets], "N": len(st.basis), "E": float(st.energy.mid()),
            "A2_own": own["A2"], "A2_own_minus_rule_A2P": own["A2"] - a2_value(),
            "norm_rel": own["norm_rel"], "T_minus_exact": own["T_minus_exact"],
            "seconds": {"solve": t1 - t0, "row": time.time() - t1}}


def table(files):
    rows = sorted((json.loads(pathlib.Path(f).read_text()) for f in files), key=lambda r: (len(r["sets"]), r["N"]))
    L = ["W3 run 14 (addendum): the 2^3P state with a third exponent pair (state_p_scan.py). A diagnostic of the state:",
         "its own direct A_2 minus rule A2P's value, and its energy. No response, no value, nothing compared.", "",
         "%-34s %5s %5s %22s %14s %10s %10s" % ("pairs", "Omega", "N", "E", "own A2 - A2P", "norm", "<T>")]
    for r in rows:
        L.append("%-34s %5d %5d %22.15f %14.3e %10.1e %10.1e" % (" ".join(f"({a},{b})" for a, b in r["sets"]), r["omega"], r["N"],
                                                                r["E"], r["A2_own_minus_rule_A2P"], r["norm_rel"], r["T_minus_exact"]))
    return "\n".join(L) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", nargs="+")
    ap.add_argument("--omega", type=int, default=6)
    ap.add_argument("--third", nargs=2, help="the third exponent pair (vector electron, other electron), e.g. 1 2")
    ap.add_argument("--order", type=int, default=8)
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.table:
        text = table(args.table)
        print(text)
        if args.out:
            pathlib.Path(args.out).write_text(text)
        return
    row = one(args.third, args.omega, args.order)
    print(json.dumps(row))
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
