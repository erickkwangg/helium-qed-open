#!/usr/bin/env python3
"""Task R3 (W2), run 6: a diagnostic of rounding noise for E'_A (estimates).

    python helium/w2/ea_prime_noise.py OUT.json OMEGA [OMEGA ...]      (the committed ea_prime_noise.json: 8 10 12)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK         (one value for the key `summation_order`)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK longdouble   (for `summation_order_longdouble`, run 8)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK longdouble ee   (the same with the term mu/r12, NOTES.md 14c)
    python helium/w2/ea_prime_noise.py --summation OMEGA CHUNK longdouble third   (with three terms taken out, NOTES.md 15a)
    python helium/w2/ea_prime_noise.py --store KEY FILE_A FILE_B           (two such outputs become one stored row)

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

if sys.argv[1] == "--store":
    # ea_prime_noise.py --store KEY FILE_A FILE_B: the outputs of two --summation runs of one basis,
    # which differ only in the chunk, become one row of the key KEY of ea_prime_noise.json (run 8:
    # `summation_order_longdouble`, and `summation_order_longdouble_ee` for the sum with mu/r12)
    from decimal import Decimal
    key, (a, b) = sys.argv[2], (json.loads(pathlib.Path(f).read_text()) for f in sys.argv[3:5])
    same = ("omega", "N", "quadrature_n", "arithmetic", "mu", "third")
    if any(a.get(k) != b.get(k) for k in same) or a["chunk"] == b["chunk"]:
        raise SystemExit("the two runs must differ in the chunk only")
    path = HERE / "ea_prime_noise.json"
    data = json.loads(path.read_text())
    block = data.setdefault(key, {"label": "the same right-hand side (log_rule, order 6; basis functions and sums in long double"
                                           + (", Q with the term -1/(4 r12)" if a.get("mu") else "")
                                           + (", and the third term U3" if a.get("third") else "") + ") summed with the "
                                           "quadrature points in chunks of two sizes: second-order part of the transformed "
                                           "E'_A sum and its change (ea_prime_noise.py --summation ... longdouble"
                                           + (" third" if a.get("third") else " ee" if a.get("mu") else "")
                                           + ", then --store)", "rows": []})
    block["rows"] = [r for r in block["rows"] if r["omega"] != a["omega"]] + [{
        "omega": a["omega"], "N": a["N"], "chunk_a": a["chunk"], "second_order_a": a["second_order"],
        "chunk_b": b["chunk"], "second_order_b": b["second_order"],
        "change": float(Decimal(b["second_order"]) - Decimal(a["second_order"]))}]
    block["rows"].sort(key=lambda r: r["omega"])
    path.write_text(json.dumps(data, indent=1) + "\n")
    print(json.dumps(block["rows"]))
    sys.exit(0)

if sys.argv[1] == "--summation":
    # the same sum with the quadrature points taken in chunks of CHUNK: only the order of the
    # floating-point additions changes, so the change of the result is the actual rounding effect
    omega, chunk = int(sys.argv[2]), int(sys.argv[3])
    st = solve_state("2^3S", omega, prec=512)
    comp = build_components(st.basis, triplet=True)
    arithmetic = sys.argv[4] if len(sys.argv) > 4 else "double"
    third = len(sys.argv) > 5 and sys.argv[5] == "third"
    mu = ea.MU_EE if len(sys.argv) > 5 and sys.argv[5] in ("ee", "third") else 0.0
    vectors = ea.vectors_regularized_ld if arithmetic == "longdouble" else ea.vectors_regularized
    t0 = time.time()
    if third:
        b, gv, gv3, _ = vectors(st, st.energy.mid(), n=6, rule="log", chunk=chunk, mu=mu, third=True)
        gv = gv + gv3
    else:
        b, gv, _ = vectors(st, st.energy.mid(), n=6, rule="log", chunk=chunk, mu=mu)
    value = ea.second_order_energy(comp.S, comp.T - 2 * comp.V + comp.W, st.x, st.energy, b - gv, prec=512)[0]
    print(json.dumps({"omega": omega, "N": len(st.basis), "quadrature_n": 6, "chunk": chunk, "arithmetic": arithmetic, "mu": mu,
                      **({"third": True} if third else {}),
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
