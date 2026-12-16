#!/usr/bin/env python3
"""Task R3 (W2), run 7: the two rounding diagnostics of NOTES.md 12a for E_D (estimates).

    python helium/w2/ed_noise.py OUT.json ORDER OMEGA_S OMEGA_D [OMEGA_D ...]
    (the committed ed_noise.json: OUT ORDER OMEGA_S OMEGA_D = ... 6 12 8 6)

For each basis, on the second-order part of the transformed sum (with its weight 1/3):
  - noise: every component of the right-hand side b_F - b_g is multiplied by
    1 + eps x (standard normal), three draws per eps (fixed seed);
  - summation order: the same right-hand side summed in chunks of 15000 quadrature points
    instead of 20000, which changes only the order of the floating-point additions.
All right-hand sides of one basis are solved with one factorization. The rule for the value
(ed_23S.py) adds the largest noise change at eps = 1e-12 and the summation-order change to u.
"""
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import de_states as de  # noqa: E402
import ed_second_order as ed  # noqa: E402
from states import solve_state  # noqa: E402

EPS = (1e-14, 1e-12, 1e-10)
CHUNKS = (20000, 15000)


def diagnose(state, omega_d, order):
    t0 = time.time()
    basis = de.de_basis(omega_d)
    rhs, rhs_alt = (d["bF"] - d["bg"] for d in (ed.integrals(state, basis, n=order, rule="log", chunk=c) for c in CHUNKS))
    S, T, V, W = de.build_components_de(basis)
    H = T - 2 * V + W
    rng = np.random.default_rng(20261216)
    columns = [rhs, rhs_alt] + [rhs * (1 + eps * rng.standard_normal(rhs.size)) for eps in EPS for _ in range(3)]
    s = float(state.s.mid())
    values = [float(ed.WEIGHT) * float(v.mid()) / s for v in ed.resolvent_forms(S, H, state.energy, columns)]
    base = values[0]
    return {"name": "D", "omega_S": state.omega, "omega_D": omega_d, "N_D": len(basis), "quadrature_n": order,
            "second_order": base,
            "changes": {f"{eps:.0e}": [values[2 + 3 * k + j] - base for j in range(3)] for k, eps in enumerate(EPS)},
            "summation_order": {"chunks": list(CHUNKS), "second_order_other_order": values[1], "change": values[1] - base},
            "seconds": round(time.time() - t0)}


def main():
    out_path, order, omega_s, *omega_ds = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), *map(int, sys.argv[4:])
    state = solve_state("2^3S", omega_s)
    out = []
    for omega_d in omega_ds:
        row = diagnose(state, omega_d, order)
        print(json.dumps(row), flush=True)
        out.append(row)
        json.dump({"label": "E_D, helium 2^3S: change of the second-order part of the transformed sum (with its weight "
                            "1/3) (a) when each component of the right-hand side is multiplied by 1 + eps x (standard "
                            "normal), three draws per eps, and (b) when the right-hand side is summed in chunks of "
                            "15000 points instead of 20000; log_rule (diagnostics of run 7, estimates)",
                   "rows": out}, open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main()
