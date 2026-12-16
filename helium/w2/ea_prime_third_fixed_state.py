#!/usr/bin/env python3
"""Task R3 (W2), run 9: the second-order part of the three-term E'_A sum for ONE fixed state in two
nested bases (a diagnostic of the failed check of ea_prime_third_23S.py; estimates).

    python helium/w2/ea_prime_third_fixed_state.py OUT.json OMEGA_SMALL BLOCK_0.npz BLOCK_1.npz ...

The blocks are those of `ea_prime.py --third --part K M --save` for the row of the large basis
(Omega = 12 in run 9). They hold <Phi_n|f - g - g3> for the state psi of the large basis and every
function Phi_n of that basis. The basis of OMEGA_SMALL is a subset of it (checked here), so the same
numbers, restricted to the subset, are the right-hand side of the SAME state in the smaller basis: no
new quadrature is needed.

Hylleraas' principle for a fixed right-hand side ft and a fixed constraint (chi orthogonal to psi):
    E2(basis) = min over chi in the basis, <psi|chi> = 0, of  <chi|(H - E)|chi> + 2 <chi|ft>,
so E2 can only fall when the basis grows. The rows of ea_prime_third_23S.json compare different
states (each basis with its own psi), where the principle does not apply strictly; this script makes
the comparison at a fixed state.

In the sub-basis psi is not an eigenvector, so the constraint is imposed explicitly: with
A = E S - H (sub-basis), v_n = <Phi_n|psi>, r = ft - v <psi|ft>/<psi|psi>, M = A + v v^T,
    y1 = M^-1 r, y2 = M^-1 v, lam = (v.y1)/(v.y2), c = y1 - lam y2, E2 = r.c/<psi|psi>
(c is stationary for the functional above under v.c = 0; in the full basis lam = 0 and this is
ea_prime.second_order_energy, which the script reproduces as a check). S and H are exact; the solves
have 512 bits.
"""
import json
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import ea_prime as ea  # noqa: E402
from rayleigh import build_components  # noqa: E402
from states import solve_state  # noqa: E402


def key(f):
    return (int(f.a), int(f.b), int(f.c), str(f.alpha), str(f.beta))


def constrained(Sa, Ha, energy, r, v, s, idx):
    """(E2, lam) in the sub-basis `idx` by the formulas of the module docstring (arb)."""
    sub = lambda m: flint.arb_mat([[m[i, j] for j in idx] for i in idx])
    col = lambda m: flint.arb_mat([[m[i, 0]] for i in idx])
    rs, vs = col(r), col(v)
    M = sub(Sa) * energy - sub(Ha) + vs * vs.transpose()
    y1, y2 = M.solve(rs), M.solve(vs)
    lam = (vs.transpose() * y1)[0, 0] / (vs.transpose() * y2)[0, 0]
    c = y1 - y2 * lam
    return (rs.transpose() * c)[0, 0] / s, lam, (vs.transpose() * c)[0, 0]


def main():
    out, omega_small, paths = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    t0 = time.time()
    loaded = [np.load(f) for f in paths]
    omega, n, _, m, _ = (int(v) for v in loaded[0]["meta"])
    if sorted(int(d["meta"][2]) for d in loaded) != list(range(m)):
        raise SystemExit("not the m blocks of one row")
    b, gv, gv3 = (sum((d[k] for d in loaded[1:]), loaded[0][k]) for k in ("b", "gv", "gv3"))
    rhs = b - gv - gv3
    st = solve_state("2^3S", omega, prec=512)
    small = solve_state("2^3S", omega_small, prec=512)
    where = {key(f): i for i, f in enumerate(st.basis)}
    if len(where) != len(st.basis) or any(key(f) not in where for f in small.basis):
        raise SystemExit("the small basis is not a subset of the large one")
    idx = [where[key(f)] for f in small.basis]
    comp = build_components(st.basis, triplet=True)
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        Sa, Ha = flint.arb_mat(comp.S), flint.arb_mat(comp.T - 2 * comp.V + comp.W)
        xa = flint.arb_mat([[v] for v in st.x])
        v = Sa * xa
        s = (xa.transpose() * v)[0, 0]
        f = flint.arb_mat([[ea.to_arb(val)] for val in rhs])
        r = f - v * ((xa.transpose() * f)[0, 0] / s)
        full, lam_full, ortho_full = constrained(Sa, Ha, st.energy, r, v, s, list(range(len(st.basis))))
        sub, lam_sub, ortho_sub = constrained(Sa, Ha, st.energy, r, v, s, idx)
        reference = ea.second_order_energy(comp.S, comp.T - 2 * comp.V + comp.W, st.x, st.energy, rhs, prec=512)[0]
        row = {"omega_state": omega, "N": len(st.basis), "quadrature_n": n, "omega_small": omega_small, "N_small": len(idx),
               "second_order_large_basis": full.str(20, radius=False),
               "second_order_small_basis_same_state": sub.str(20, radius=False),
               "large_minus_small": float((full - sub).mid()),
               "check_against_second_order_energy": float((full - reference).mid()),
               "lambda_large": float(lam_full.mid()), "lambda_small": float(lam_sub.mid()),
               "constraint_large": float(ortho_full.mid()), "constraint_small": float(ortho_sub.mid()),
               "E_state": st.energy.str(22, radius=False), "E_small_basis_own_state": small.energy.str(22, radius=False),
               "seconds": round(time.time() - t0)}
    finally:
        flint.ctx.prec = old
    print(json.dumps(row, indent=1))
    # run 10: a row of another (state, small basis, order) already in the file is kept
    same = lambda r: (r["omega_state"], r["omega_small"], r["quadrature_n"]) == (omega, omega_small, n)
    kept = [r for r in json.loads(pathlib.Path(out).read_text())["rows"] if not same(r)] if pathlib.Path(out).exists() else []
    pathlib.Path(out).write_text(json.dumps({
        "label": "E'_A with three terms taken out, helium 2^3S: the second-order part for ONE state (that of the large "
                 "basis) in two nested bases, from the stored blocks of the large row; Hylleraas' principle demands "
                 "large_minus_small <= 0 (ea_prime_third_fixed_state.py; diagnostic of run 9, estimates)",
        "rows": sorted(kept + [row], key=lambda r: (r["omega_state"], r["omega_small"], r["quadrature_n"]))}, indent=1) + "\n")


if __name__ == "__main__":
    main()
