#!/usr/bin/env python3
"""Task R3 (W2), run 9: a rounding diagnostic for the three-term E'_A sum, from stored blocks (estimates).

    python helium/w2/ea_prime_third_noise.py OUT.json BLOCK_0.npz BLOCK_1.npz ...

The blocks are those of `ea_prime.py --third --part K M --save` for one row. Every component of the
right-hand side b - g - g3 (long double) is multiplied by 1 + eps x (standard normal), two draws per
eps, fixed seed, and the second-order part is solved again (512 bits). The change says what rounding
errors of relative size eps in single components of the right-hand side, different from one basis
function to the next, would do to the row. Long double has eps = 1.1e-19 on x86-64. This is the
test of NOTES.md 12a (ea_prime_noise.py) for the vectors of run 9; the test of two summation orders
(`ea_prime_noise.py --summation ... third`) only reorders additions and is known to understate
rounding (NOTES.md 14a). No basis function is evaluated here: the cost is the solves.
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
import ea_prime as ea  # noqa: E402
from rayleigh import build_components  # noqa: E402
from states import solve_state  # noqa: E402

LD = np.longdouble


def main():
    out, paths = sys.argv[1], sys.argv[2:]
    t0 = time.time()
    loaded = [np.load(f) for f in paths]
    omega, n, _, m, _ = (int(v) for v in loaded[0]["meta"])
    if sorted(int(d["meta"][2]) for d in loaded) != list(range(m)):
        raise SystemExit("not the m blocks of one row")
    b, gv, gv3 = (sum((d[k] for d in loaded[1:]), loaded[0][k]) for k in ("b", "gv", "gv3"))
    rhs = b - gv - gv3
    st = solve_state("2^3S", omega, prec=512)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    solve = lambda v: ea.second_order_energy(comp.S, H, st.x, st.energy, v, prec=512)[0]
    base = solve(rhs)
    row = {"omega": omega, "N": len(st.basis), "quadrature_n": n, "blocks": m,
           "second_order": base.str(20, radius=False), "changes": {}}
    rng = np.random.default_rng(20261216)
    for eps in (1e-18, 1e-17, 1e-16):
        changes = []
        for _ in range(2):
            pert = rhs * (LD(1) + LD(eps) * rng.standard_normal(rhs.size).astype(LD))
            changes.append(float((solve(pert) - base).mid()))
        row["changes"][f"{eps:.0e}"] = changes
        print(json.dumps({f"{eps:.0e}": changes}), flush=True)
    row["seconds"] = round(time.time() - t0)
    pathlib.Path(out).write_text(json.dumps({
        "label": "E'_A with three terms taken out, helium 2^3S: change of the second-order part when each component of "
                 "the right-hand side b - g - g3 (long double, from the stored blocks) is multiplied by 1 + eps x "
                 "(standard normal); two draws per eps (ea_prime_third_noise.py; diagnostic of run 9, estimates)",
        "rows": [row]}, indent=1) + "\n")


if __name__ == "__main__":
    main()
