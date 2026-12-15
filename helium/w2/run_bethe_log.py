#!/usr/bin/env python3
"""Task R3 (W2): Bethe logarithm of the 2^3S state of helium, and of an exactly solvable test.

    python helium/w2/run_bethe_log.py --case test       # two electrons without 1/r12 (known answer)
    python helium/w2/run_bethe_log.py --case helium --steps 30 --omega-s 10 --out FILE.json

The 3P pseudostate basis is a union of sectors r1_m r1^a r2^b r12^c exp(-alpha r1 - beta r2)
(antisymmetrized as in pstate.py); electron 1 carries the p wave:
  'inner'  : alpha on a geometric ladder (the excited inner electron), beta near the 2s electron;
  'outer'  : alpha on a geometric ladder (the excited outer electron), beta = Z (the 1s electron);
  'bulk'   : full Hylleraas sets a + b + c <= omega_p for the low-lying 3P states and correlation.
Everything printed is an **estimate**; the uncertainty comes from the convergence tables.

Test case: Z = 2 without the electron-electron repulsion. The 2^3S state is the antisymmetrized
1s2s product (exact in the basis (2, 1), omega = 1), E0 = -5/2, and because the cross terms
vanish by parity and orthogonality, ln k0 = [D_1s b_1s + D_2s b_2s] / (D_1s + D_2s) + ln Z^2
with D_ns proportional to 1/n^3 and b_ns the hydrogen values (hydrogen_bethe.py).
"""

import argparse
import json
import pathlib
import sys
import time
from fractions import Fraction

import flint

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
from bethe_log import bethe_sums, gradient_vector, spectral_weights  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from rayleigh import build_components  # noqa: E402
from solver import Primitive, hylleraas_set, lowest_eigenvalue  # noqa: E402


def ladder_set(alpha0, ratio, steps, beta, amax, bmax, cmax, total=None):
    """Primitives with alpha = alpha0 ratio^j (j < steps), a <= amax, b <= bmax, c <= cmax
    (and a + b + c <= total if given)."""
    alpha0, ratio, beta = to_fmpq(alpha0), to_fmpq(ratio), to_fmpq(beta)
    out = []
    for j in range(steps):
        alpha = alpha0 * ratio**j
        for a in range(amax + 1):
            for b in range(bmax + 1):
                for c in range(cmax + 1):
                    if total is None or a + b + c <= total:
                        out.append(Primitive(a, b, c, alpha, beta))
    return out


def dedupe(basis):
    seen, out = set(), []
    for f in basis:
        key = (f.a, f.b, f.c, f.alpha, f.beta)
        if key not in seen:
            seen.add(key)
            out.append(f)
    return out


def solve_s_state(sets, omega, Z, repulsion, shift, prec):
    basis = []
    for alpha, beta in sets:
        basis += hylleraas_set(omega, alpha, beta, triplet=True)
    comp = build_components(basis, triplet=True)
    H = comp.T - to_fmpq(Z) * comp.V + (comp.W if repulsion else 0 * comp.W)
    energy, x = lowest_eigenvalue(H, comp.S, shift, prec=prec)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xs = [x[k, 0] for k in range(x.nrows())]
        xa = flint.arb_mat([[v] for v in xs])
        s = (xa.transpose() * flint.arb_mat(comp.S) * xa)[0, 0]
    finally:
        flint.ctx.prec = old
    return basis, xs, s, energy


def bethe_logarithm(s_sets, omega_s, p_basis, Z=2, repulsion=True, shift=Fraction(-2175, 1000), prec=512,
                    log=print):
    t0 = time.time()
    s_basis, x, s, E0 = solve_s_state(s_sets, omega_s, Z, repulsion, shift, prec)
    log(f"  S state: N = {len(s_basis)}, E0 = {E0.str(22, radius=False)}  ({time.time() - t0:.0f} s)")
    t0 = time.time()
    Sp, Tp, Vp, Wp = build_components_p(p_basis)
    Hp = Tp - to_fmpq(Z) * Vp + (Wp if repulsion else 0 * Wp)
    log(f"  P basis: N = {len(p_basis)}, exact matrices built ({time.time() - t0:.0f} s)")
    t0 = time.time()
    b = gradient_vector(p_basis, s_basis, x, prec=prec)
    log(f"  gradient vector built ({time.time() - t0:.0f} s)")
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        K = flint.arb_mat(Hp) - E0 * flint.arb_mat(Sp)
        omegas, weights, checks = spectral_weights(K, flint.arb_mat(Sp), b, prec=prec)
        weights = [3 * w / s for w in weights]
        N, D, P2 = bethe_sums(omegas, weights, prec=prec)
        lnk0 = N / D
    finally:
        flint.ctx.prec = old
    log(f"  spectrum done ({time.time() - t0:.0f} s); checks {checks}")
    om = sorted(float(o) for o in omegas)
    return {"lnk0": lnk0.str(20, radius=False), "N": N.str(20, radius=False), "D": D.str(20, radius=False),
            "P2": P2.str(20, radius=False), "E0": E0.str(25, radius=False), "n_s": len(s_basis),
            "n_p": len(p_basis), "omega_min": om[0], "omega_max": om[-1], "checks": checks}


def test_case(steps=30, prec=512, log=print):
    """Z = 2 without repulsion: returns the result dict with the expected value added."""
    p_basis = dedupe(ladder_set(1, 2, steps, 1, 3, 1, 0) + ladder_set(Fraction(1, 2), 2, steps, 2, 3, 0, 0))
    res = bethe_logarithm([(2, 1)], 1, p_basis, Z=2, repulsion=False, shift=Fraction(-2501, 1000), prec=prec,
                          log=log)
    return res


def helium_basis(steps, omega_p, amax=2, ratio=2):
    """The 3P basis for helium 2^3S (see the module docstring)."""
    inner = ladder_set(2, ratio, steps, Fraction(4, 5), amax, 1, 1, total=amax + 1)
    outer = ladder_set(Fraction(1, 2), ratio, steps, 2, amax, 0, 1, total=amax + 1)
    bulk = (pstate_set(omega_p, Fraction(3, 5), 2) + pstate_set(omega_p, 2, Fraction(3, 5))
            + pstate_set(max(omega_p - 2, 1), Fraction(5, 2), Fraction(5, 2)))
    return dedupe(bulk + inner + outer)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["test", "helium"], required=True)
    ap.add_argument("--steps", type=int, default=30)
    ap.add_argument("--omega-s", type=int, default=8)
    ap.add_argument("--omega-p", type=int, default=4)
    ap.add_argument("--amax", type=int, default=2)
    ap.add_argument("--prec", type=int, default=512)
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.case == "test":
        res = test_case(args.steps, args.prec)
    else:
        p_basis = helium_basis(args.steps, args.omega_p, args.amax)
        res = bethe_logarithm([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], args.omega_s, p_basis, prec=args.prec)
        res.update({"steps": args.steps, "omega_s": args.omega_s, "omega_p": args.omega_p, "amax": args.amax})
    print(json.dumps(res, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
