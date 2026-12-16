#!/usr/bin/env python3
"""Task R3 (W2), run 6: a diagnostic of rounding noise for E_B and E_C (estimates).

    python helium/w2/spin_second_order_noise.py OUT.json ORDER OMEGA_S OMEGA_P [OMEGA_P ...]
    (the committed spin_second_order_noise.json: OUT ORDER OMEGA_S OMEGA_P = ... 6 12 10 8)

A second-order sum b^T (E S - H)^-1 b in a large Hylleraas basis amplifies errors of b: the matrix
is nearly singular along directions that the basis holds almost twice, and noise in b has
components along them. This script multiplies every component of the right-hand side b_F - b_g of
the transformed sum by 1 + eps x (standard normal), three draws per eps (fixed seed), and records
the change of the second-order part (with its weight 2/3 or 1/3). The rule for the values
(spin_second_order_23S.py) adds the largest change at eps = 1e-12 for the value's basis to u.
"""
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import pe_states as pe
import spin_second_order as sso
from states import solve_state

out_path, order, omega_s, *omega_ps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), *map(int, sys.argv[4:])
state = solve_state("2^3S", omega_s)
s = float(state.s.mid())
out = []
for omega_p in omega_ps:
    t0 = time.time()
    bases = {name: sso.pe_basis(omega_p, sso.OPERATORS[name]["sigma"]) for name in ("B", "C")}
    ints = sso.integrals(state, bases, n=order, rule="log")
    for name in ("B", "C"):
        spec = sso.OPERATORS[name]
        S, T, V, W = pe.build_components_pe(bases[name], spec["sigma"])
        H = T - 2 * V + W
        weight = float(spec["weight"])
        rhs = ints[name]["bF"] - ints[name]["bg"]
        base = weight * float(sso.resolvent_form(S, H, state.energy, rhs).mid()) / s
        row = {"name": name, "omega_S": omega_s, "omega_P": omega_p, "N_P": len(bases[name]), "quadrature_n": order,
               "second_order": base, "changes": {}}
        rng = np.random.default_rng(20261216)
        for eps in (1e-14, 1e-12, 1e-10):
            row["changes"][f"{eps:.0e}"] = [
                weight * float(sso.resolvent_form(S, H, state.energy, rhs * (1 + eps * rng.standard_normal(rhs.size))).mid()) / s - base
                for _ in range(3)]
        row["seconds"] = round(time.time() - t0)
        print(json.dumps(row), flush=True)
        out.append(row)
        json.dump({"label": "E_B and E_C, helium 2^3S: change of the second-order part of the transformed sum (with its "
                            "weight 2/3 or 1/3) when each component of the right-hand side is multiplied by "
                            "1 + eps x (standard normal); three draws per eps; log_rule (diagnostic of run 6, estimates)",
                   "rows": out}, open(out_path, "w"), indent=1)
