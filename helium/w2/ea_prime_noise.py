#!/usr/bin/env python3
"""Task R3 (W2), run 6: a diagnostic of rounding noise for E'_A (estimates).

    python helium/w2/ea_prime_noise.py OUT.json OMEGA [OMEGA ...]      (the committed ea_prime_noise.json: 8 10 12)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK         (one value for the key `summation_order`)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK longdouble   (for `summation_order_longdouble`, run 8)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK longdouble ee   (the same with the term mu/r12, NOTES.md 14c)

How much does the second-order part of the transformed E'_A sum (NOTES.md 11c) change when every
component of its right-hand side b - g is multiplied by 1 + eps x (standard normal)? Three draws
per eps, fixed seed, log_rule at order 6. Found in run 6 (NOTES.md 12a): the change grows by orders
of magnitude with every step of Omega, so the rows of E'_A at Omega >= 10 depend on rounding
errors of the double-precision right-hand side.
"""
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import ea_prime as ea
from rayleigh import build_components
from states import solve_state

if sys.argv[1] == "--summation":
    # the same sum with the quadrature points taken in chunks of CHUNK: only the order of the
    # floating-point additions changes, so the change of the result is the actual rounding effect
    omega, chunk = int(sys.argv[2]), int(sys.argv[3])
    st = solve_state("2^3S", omega, prec=512)
    comp = build_components(st.basis, triplet=True)
    arithmetic = sys.argv[4] if len(sys.argv) > 4 else "double"
    mu = ea.MU_EE if len(sys.argv) > 5 and sys.argv[5] == "ee" else 0.0
    vectors = ea.vectors_regularized_ld if arithmetic == "longdouble" else ea.vectors_regularized
    t0 = time.time()
    b, gv, _ = vectors(st, st.energy.mid(), n=6, rule="log", chunk=chunk, mu=mu)
    value = ea.second_order_energy(comp.S, comp.T - 2 * comp.V + comp.W, st.x, st.energy, b - gv, prec=512)[0]
    print(json.dumps({"omega": omega, "N": len(st.basis), "quadrature_n": 6, "chunk": chunk, "arithmetic": arithmetic, "mu": mu,
                      "second_order": value.str(20, radius=False), "seconds": round(time.time() - t0)}))
    sys.exit(0)

out = []
for omega in (int(a) for a in sys.argv[2:]):
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=512)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    b, gv, sums = ea.vectors_regularized(st, st.energy.mid(), n=6, rule="log")
    rhs = b - gv
    base = float(ea.second_order_energy(comp.S, H, st.x, st.energy, rhs, prec=512)[0].mid())
    row = {"omega": omega, "N": len(st.basis), "quadrature_n": 6, "second_order": base, "changes": {}}
    rng = np.random.default_rng(20261216)
    for eps in (1e-14, 1e-12, 1e-10, 1e-8):
        changes = []
        for _ in range(3):
            pert = rhs * (1 + eps * rng.standard_normal(rhs.size))
            changes.append(float(ea.second_order_energy(comp.S, H, st.x, st.energy, pert, prec=512)[0].mid()) - base)
        row["changes"][f"{eps:.0e}"] = changes
    row["seconds"] = round(time.time() - t0)
    print(json.dumps(row), flush=True)
    out.append(row)
    json.dump({"label": "E'_A, helium 2^3S: change of the second-order part of the transformed sum when each component "
                        "of the right-hand side is multiplied by 1 + eps x (standard normal); three draws per eps; "
                        "log_rule, order 6 (diagnostic of run 6, estimates)", "rows": out}, open(sys.argv[1], "w"), indent=1)
