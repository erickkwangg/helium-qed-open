#!/usr/bin/env python3
"""Task R3 (W2): Bethe logarithm of the 2^3S state of helium, and of an exactly solvable test.

    python helium/w2/run_bethe_log.py --case test       # two electrons without 1/r12 (known answer)
    python helium/w2/run_bethe_log.py --case helium --steps 6 --ratio 4 --omega-sec 3 --omega-bulk 4 \
        --omega-s 6 --prec 320 --out FILE.json

The 3P pseudostate basis is a union of full Hylleraas sets r1_m r1^a r2^b r12^c
exp(-alpha r1 - beta r2), a + b + c <= omega (antisymmetrized as in pstate.py; electron 1 carries
the p wave):
  'bulk'   : (3/5, 2) and (2, 3/5) with omega_bulk, for the low-lying 3P states and correlation;
  'inner'  : alpha = 2 ratio^j (j < steps), beta = 4/5, omega_sec: the excited inner electron,
             with the outer (2s-like) electron as spectator;
  'outer'  : alpha = (1/2) ratio^j, beta = 2, omega_sec: the excited outer electron, 1s spectator.
Everything printed is an **estimate**; the uncertainty comes from the convergence tables.
Run 1 finding: the ladder sectors need the full sets (omega_sec >= 3). With only a few functions
per rung (the first design, commit 24b35bf: a <= 2, b <= 1, c <= 1) the sum rule D came out 2.8%
too large and ln k0 = 4.996; see NOTES.md section 5.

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
from lanczos import bethe_sums_tridiagonal, lanczos_tridiagonal  # noqa: E402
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


def solve_s_state(sets, omega, Z, repulsion, shift, prec, kinetic_scale=1, mass_polarization=0):
    basis = []
    for alpha, beta in sets:
        basis += hylleraas_set(omega, alpha, beta, triplet=True)
    comp = build_components(basis, triplet=True)
    H = to_fmpq(kinetic_scale) * comp.T - to_fmpq(Z) * comp.V + (comp.W if repulsion else 0 * comp.W)
    if mass_polarization != 0:
        import mass_polarization as mp

        H = H + to_fmpq(mass_polarization) * mp.matrix_s(basis, comp)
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
                    log=print, solver="qr", dump=None, workers=1, kinetic_scale=1, mass_polarization=0):
    """solver "qr": eigen-decomposition (bethe_log.spectral_weights). solver "lanczos": tridiagonal
    reduction and the integral over k (lanczos.py); needs every omega_n > 0, so not the test case,
    whose lowest P state is degenerate with the S state.
    dump (lanczos only): a path; the tridiagonal matrix is written there (60 digits), so that
    J(k) = sum_n w_n/(omega_n + k) of this basis can be evaluated later (response.py, run 3).
    workers > 1 (run 4): the exact P matrices and the gradient matrix are built by that many
    processes (parallel_build.py); the entries are the same rationals, so the result is the same.
    kinetic_scale (run 12): the kinetic energy of both electrons is multiplied by this number, in the
    S state and in the P space alike: H = kinetic_scale * T + V. With 1 + t every length is divided
    by 1 + t and every energy too, so ln k0 must change by exactly -ln(1 + t): a test with a known
    answer of how well a fixed basis follows a perturbed atom (NOTES.md 18h). 1 changes nothing.
    mass_polarization (run 13): a coefficient kappa of p1.p2, in the S state and in the P space
    alike: H = T + V + kappa p1.p2 (exact matrices of mass_polarization.py). The derivative of
    ln k0 at kappa = 0 is y, the part of the Bethe logarithm's mass dependence that the m alpha^5
    recoil row needs (NOTES.md 18a, 19). 0 changes nothing: the default path is not touched."""
    t0 = time.time()
    kinetic_scale = Fraction(kinetic_scale)
    mass_polarization = Fraction(mass_polarization)
    if kinetic_scale != 1:
        shift = Fraction(shift) / kinetic_scale
    s_basis, x, s, E0 = solve_s_state(s_sets, omega_s, Z, repulsion, shift, prec, kinetic_scale, mass_polarization)
    log(f"  S state: N = {len(s_basis)}, E0 = {E0.str(22, radius=False)}  ({time.time() - t0:.0f} s)")
    t0 = time.time()
    Mp = None
    if mass_polarization != 0:
        import mass_polarization as mp

        Sp, Tp, Vp, Wp, Mp = mp.components_p(p_basis, workers=workers)
    elif workers > 1:
        import parallel_build

        Sp, Tp, Vp, Wp = parallel_build.components_p(p_basis, workers=workers)
    else:
        Sp, Tp, Vp, Wp = build_components_p(p_basis)
    Hp = to_fmpq(kinetic_scale) * Tp - to_fmpq(Z) * Vp + (Wp if repulsion else 0 * Wp)
    if Mp is not None:
        Hp = Hp + to_fmpq(mass_polarization) * Mp
    log(f"  P basis: N = {len(p_basis)}, exact matrices built ({time.time() - t0:.0f} s)")
    t0 = time.time()
    if workers > 1:
        old = flint.ctx.prec
        flint.ctx.prec = prec
        try:
            b = flint.arb_mat(parallel_build.gradient_matrix(p_basis, s_basis, workers=workers)) \
                * flint.arb_mat([[v] for v in x])
        finally:
            flint.ctx.prec = old
    else:
        b = gradient_vector(p_basis, s_basis, x, prec=prec)
    log(f"  gradient vector built ({time.time() - t0:.0f} s)")
    t0 = time.time()
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        K = flint.arb_mat(Hp) - E0 * flint.arb_mat(Sp)
        if solver == "lanczos":
            alphas, betas, norm2, checks = lanczos_tridiagonal(K, flint.arb_mat(Sp), b, prec=prec)
            N, D, P2, more = bethe_sums_tridiagonal(alphas, betas, (3 * norm2 / s).mid(), prec=prec)
            checks.update(more)
            if dump:
                pathlib.Path(dump).write_text(json.dumps({
                    "norm2": (3 * norm2 / s).mid().str(60, radius=False),
                    "alphas": [a.str(60, radius=False) for a in alphas],
                    "betas": [x.str(60, radius=False) for x in betas]}) + "\n")
            om = [None]
        else:
            omegas, weights, checks = spectral_weights(K, flint.arb_mat(Sp), b, prec=prec)
            weights = [3 * w / s for w in weights]
            N, D, P2 = bethe_sums(omegas, weights, prec=prec)
            om = sorted(float(o) for o in omegas)
        lnk0 = N / D
    finally:
        flint.ctx.prec = old
    log(f"  spectrum done with solver {solver} ({time.time() - t0:.0f} s); checks {checks}")
    return {"lnk0": lnk0.str(20, radius=False), "N": N.str(20, radius=False), "D": D.str(20, radius=False),
            "P2": P2.str(20, radius=False), "E0": E0.str(25, radius=False), "n_s": len(s_basis),
            "n_p": len(p_basis), "omega_min": om[0], "omega_max": om[-1], "checks": checks}


def test_case(steps=30, prec=512, log=print):
    """Z = 2 without repulsion: returns the result dict with the expected value added."""
    p_basis = dedupe(ladder_set(1, 2, steps, 1, 3, 1, 0) + ladder_set(Fraction(1, 2), 2, steps, 2, 3, 0, 0))
    res = bethe_logarithm([(2, 1)], 1, p_basis, Z=2, repulsion=False, shift=Fraction(-2501, 1000), prec=prec,
                          log=log)
    return res


def helium_basis(steps, ratio, omega_sec, omega_bulk):
    """The 3P basis for helium 2^3S (see the module docstring)."""
    out = pstate_set(omega_bulk, Fraction(3, 5), 2) + pstate_set(omega_bulk, 2, Fraction(3, 5))
    for j in range(steps):
        out += pstate_set(omega_sec, 2 * Fraction(ratio) ** j, Fraction(4, 5))
        out += pstate_set(omega_sec, Fraction(1, 2) * Fraction(ratio) ** j, 2)
    return dedupe(out)


def helium_basis_product(steps, ratio, omega_sec, omega_bulk, product_from, amax, bmax, cmax, common=None,
                          spectators=None, cmax_low=None, low_below=None):
    """As helium_basis, but the rungs j >= product_from carry product sets in place of full sets:
    r1^a r2^b r12^c with a <= amax, b <= bmax, c <= cmax (independent ranges), so every spectator
    power b comes with all amax + 1 powers of the excited electron's r1 (run 2; NOTES.md section 8).
    common: if given, both spectator exponents (4/5 and 2) use the same ladder alpha = common *
    ratio^j, so the one-electron ladder is the one of hydrogen_bethe(alpha0=common, powers=amax+1).
    spectators (run 3; needs common): the spectator exponents, in place of (4/5, 2). The S basis has
    the exponent pairs (5/2, 4/5) and (4, 4), so the part of (p1 + p2) Psi that is singular at a
    nucleus comes with the spectator exponents 4/5, 5/2 and 4.
    cmax_low, low_below (run 4; both or neither): the product rungs with alpha < low_below carry
    c <= cmax_low in place of c <= cmax (direction "C" of NOTES.md 9h: powers of r12 only where the
    excited electron is not yet far inside the other one's orbit)."""
    if (cmax_low is None) != (low_below is None):
        raise ValueError("cmax_low and low_below must be given together")
    out = pstate_set(omega_bulk, Fraction(3, 5), 2) + pstate_set(omega_bulk, 2, Fraction(3, 5))
    starts = (Fraction(2), Fraction(1, 2)) if common is None else (Fraction(common), Fraction(common))
    for j in range(steps):
        if spectators is None:
            pairs = ((starts[0] * Fraction(ratio) ** j, Fraction(4, 5)), (starts[1] * Fraction(ratio) ** j, 2))
        else:
            pairs = tuple((Fraction(common) * Fraction(ratio) ** j, Fraction(b)) for b in spectators)
        for alpha, beta in pairs:
            if j < product_from:
                out += pstate_set(omega_sec, alpha, beta)
            else:
                al, be = to_fmpq(alpha), to_fmpq(beta)
                top_c = cmax_low if cmax_low is not None and alpha < Fraction(low_below) else cmax
                out += [Primitive(a, b, c, al, be) for a in range(amax + 1) for b in range(bmax + 1)
                        for c in range(top_c + 1)]
    return dedupe(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--case", choices=["test", "helium"], required=True)
    ap.add_argument("--steps", type=int, default=30)
    ap.add_argument("--ratio", type=int, default=4)
    ap.add_argument("--omega-s", type=int, default=6)
    ap.add_argument("--omega-sec", type=int, default=3)
    ap.add_argument("--omega-bulk", type=int, default=4)
    ap.add_argument("--prec", type=int, default=512)
    ap.add_argument("--solver", choices=["qr", "lanczos"], default="qr")
    ap.add_argument("--product-from", type=int, default=None,
                    help="rungs j >= this carry product sets (a <= amax, b <= bmax, c <= cmax)")
    ap.add_argument("--amax", type=int, default=4)
    ap.add_argument("--bmax", type=int, default=3)
    ap.add_argument("--cmax", type=int, default=0)
    ap.add_argument("--common-ladder", default=None,
                    help="with --product-from: one ladder alpha = this * ratio^j for both spectator exponents")
    ap.add_argument("--spectators", default=None,
                    help="with --common-ladder: spectator exponents 'b1,b2,...' in place of 4/5,2 (run 3)")
    ap.add_argument("--cmax-low", type=int, default=None,
                    help="with --low-below: c <= this on the product rungs with alpha below --low-below (run 4)")
    ap.add_argument("--low-below", default=None, help="see --cmax-low; an exponent such as 64")
    ap.add_argument("--extra-sets", default=None,
                    help="more full sets, 'alpha,beta,omega;...' (run 3: sectors with the S basis' own "
                         "exponent pairs, to close the sum rule for P^2)")
    ap.add_argument("--workers", type=int, default=1,
                    help="processes for the exact matrices (run 4; the result does not depend on it)")
    ap.add_argument("--kinetic-scale", default="1",
                    help="multiply the kinetic energy by this fraction, e.g. 1001/1000 (run 12: the scaling "
                         "test; ln k0 must change by minus its logarithm)")
    ap.add_argument("--mass-polarization", default="0",
                    help="a coefficient kappa of p1.p2 in the S state and the P space, e.g. 1/100 (run 13: "
                         "y is the derivative of ln k0 at kappa = 0)")
    ap.add_argument("--out")
    ap.add_argument("--dump-tridiagonal", default=None,
                    help="with --solver lanczos: write the tridiagonal matrix to this file (run 3)")
    args = ap.parse_args()
    if args.case == "test":
        res = test_case(args.steps, args.prec)
    else:
        if args.product_from is None:
            p_basis = helium_basis(args.steps, args.ratio, args.omega_sec, args.omega_bulk)
        else:
            p_basis = helium_basis_product(args.steps, args.ratio, args.omega_sec, args.omega_bulk,
                                           args.product_from, args.amax, args.bmax, args.cmax,
                                           common=args.common_ladder,
                                           spectators=args.spectators.split(",") if args.spectators else None,
                                           cmax_low=args.cmax_low, low_below=args.low_below)
        if args.extra_sets:
            for item in args.extra_sets.split(";"):
                al, be, om = item.split(",")
                p_basis += pstate_set(int(om), Fraction(al), Fraction(be))
            p_basis = dedupe(p_basis)
        t0 = time.time()
        res = bethe_logarithm([(Fraction(5, 2), Fraction(4, 5)), (4, 4)], args.omega_s, p_basis, prec=args.prec,
                              solver=args.solver, dump=args.dump_tridiagonal, workers=args.workers,
                              kinetic_scale=Fraction(args.kinetic_scale),
                              mass_polarization=Fraction(args.mass_polarization))
        if Fraction(args.kinetic_scale) != 1:
            res["kinetic_scale"] = args.kinetic_scale
        if Fraction(args.mass_polarization) != 0:
            res["mass_polarization"] = args.mass_polarization
        res.update({"steps": args.steps, "ratio": args.ratio, "omega_sec": args.omega_sec,
                    "omega_bulk": args.omega_bulk, "omega_s": args.omega_s, "prec": args.prec,
                    "solver": args.solver, "seconds_total": round(time.time() - t0)})
        if args.product_from is not None:
            res.update({"product_from": args.product_from, "amax": args.amax, "bmax": args.bmax,
                        "cmax": args.cmax, "common_ladder": args.common_ladder})
        if args.extra_sets:
            res["extra_sets"] = args.extra_sets
        if args.spectators:
            res["spectators"] = args.spectators
        if args.cmax_low is not None:
            res.update({"cmax_low": args.cmax_low, "low_below": args.low_below})
    print(json.dumps(res, indent=1))
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
