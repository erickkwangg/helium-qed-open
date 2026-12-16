#!/usr/bin/env python3
"""Task R3 (W2), run 7: the summation-order test of NOTES.md 12a for E_B and E_C (estimates).

    python helium/w2/spin_second_order_summation.py OUT.json ORDER OMEGA_S OMEGA_P [OMEGA_P ...]
    (the committed spin_second_order_summation.json: OUT ORDER OMEGA_S OMEGA_P = ... 6 12 10)

Run 6 measured the effect of rounding on E'_A by summing the same right-hand side in another
order, and left that test undone for E_B and E_C (NOTES.md 12d, 12f item 2). Here the right-hand
side b_F - b_g of the transformed sum is computed twice, with the quadrature points in chunks of
20000 and of 15000, which changes only the order of the floating-point additions; the
second-order part (with its weight 2/3 or 1/3) is computed from both with one factorization.
A diagnostic: the rule of spin_second_order_23S.py and the values of E_B and E_C are not changed.
"""
import json
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import ed_second_order as ed  # noqa: E402
import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
from states import solve_state  # noqa: E402

CHUNKS = (20000, 15000)


def main():
    out_path, order, omega_s, *omega_ps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), *map(int, sys.argv[4:])
    state = solve_state("2^3S", omega_s)
    s = float(state.s.mid())
    out = []
    for omega_p in omega_ps:
        t0 = time.time()
        bases = {name: sso.pe_basis(omega_p, sso.OPERATORS[name]["sigma"]) for name in ("B", "C")}
        ints = [sso.integrals(state, bases, n=order, rule="log", chunk=c) for c in CHUNKS]
        for name in ("B", "C"):
            spec = sso.OPERATORS[name]
            S, T, V, W = pe.build_components_pe(bases[name], spec["sigma"])
            H = T - 2 * V + W
            columns = [d[name]["bF"] - d[name]["bg"] for d in ints]
            first, other = (float(spec["weight"]) * float(v.mid()) / s for v in ed.resolvent_forms(S, H, state.energy, columns))
            row = {"name": name, "omega_S": omega_s, "omega_P": omega_p, "N_P": len(bases[name]), "quadrature_n": order,
                   "chunks": list(CHUNKS), "second_order": first, "second_order_other_order": other,
                   "change": other - first, "seconds": round(time.time() - t0)}
            print(json.dumps(row), flush=True)
            out.append(row)
            json.dump({"label": "E_B and E_C, helium 2^3S: change of the second-order part of the transformed sum (with its "
                                "weight 2/3 or 1/3) when the right-hand side is summed in chunks of 15000 quadrature "
                                "points instead of 20000; log_rule (diagnostic of run 7, estimates)",
                       "rows": out}, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
