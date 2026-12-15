#!/usr/bin/env python3
"""Task R3 (W2), run 2: the truncation error of a one-electron exponent ladder, measured on the
hydrogen-like 1s state with Z = 2, for use as the tail correction of the helium Bethe logarithm.

    python helium/w2/ladder_reference.py --steps 14 18 22 --powers 5 --out helium/w2/ladder_reference.json

Idea (NOTES.md section 8). At photon energies far above the binding energies the response of
helium is that of one electron close to the nucleus, with the other electron as a spectator: the
high-energy part of the spectral sums is the hydrogen-like one for the same nuclear charge,
scaled by D. A helium P basis whose rungs are products (one-electron ladder functions
r1^(1+a) exp(-alpha_j r1), a < powers) x (spectator functions) therefore truncates the sums as
the same ladder truncates the hydrogen-like Z = 2 sums. With
    l_b    = N_b/D_b of the hydrogen-like state in this ladder (atomic units, so it includes ln Z^2),
    eta    = 1 - D_b/D_exact,
    l_inf  = the converged hydrogen-like value (this project's own long-ladder value + ln Z^2),
and the same relative deficits assumed for helium, the corrected helium value is
    ln k0(He) = l_inf + (1 - eta) [ l_b(He) - l_b ] .
(For the hydrogen-like state itself this is an identity.) The assumption is tested by the
stability of the corrected helium value when the ladder's length changes. All numbers are
**estimates**. Hydrogen-like sums: hydrogen_bethe.py with the Lanczos solver.
"""

import argparse
import json
import pathlib
import sys

import flint

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogen_bethe as hb  # noqa: E402


def ladder_row(steps, powers, alpha0=(1, 2), ratio=(2, 1), Z=2, prec=320):
    r = hb.hydrogen_bethe("1s", Z, alpha0, ratio, steps, powers, prec=prec, solver="lanczos")
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        eta = 1 - r["D"] / r["D_exact"]
        return {"steps": steps, "powers": powers, "alpha0": f"{alpha0[0]}/{alpha0[1]}", "ratio": f"{ratio[0]}/{ratio[1]}",
                "Z": Z, "prec": prec, "n": r["n"],
                "lnk0_basis_units_Z2Ry": r["lnk0"].str(25, radius=False),
                "eta": eta.str(15, radius=False),
                "checks": r["checks"]}
    finally:
        flint.ctx.prec = old


def corrected(lnk0_helium_basis, row, lnk0_1s_inf):
    """l_inf + (1 - eta)(l_b(He) - l_b); arguments as decimal strings, result a float pair
    (corrected value, the correction applied)."""
    import mpmath
    mpmath.mp.dps = 40
    ln_z2 = mpmath.log(row["Z"] ** 2)
    l_b = mpmath.mpf(row["lnk0_basis_units_Z2Ry"]) + ln_z2
    l_inf = mpmath.mpf(lnk0_1s_inf) + ln_z2
    value = l_inf + (1 - mpmath.mpf(row["eta"])) * (mpmath.mpf(lnk0_helium_basis) - l_b)
    return value, value - mpmath.mpf(lnk0_helium_basis)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--steps", type=int, nargs="+", required=True)
    ap.add_argument("--powers", type=int, nargs="+", default=[5])
    ap.add_argument("--alpha0", default="1/2")
    ap.add_argument("--prec", type=int, default=320)
    ap.add_argument("--out", required=True)
    ap.add_argument("--append", action="store_true", help="keep the rows already in the output file")
    args = ap.parse_args()
    a0 = tuple(int(x) for x in args.alpha0.split("/"))
    rows = []
    if args.append and pathlib.Path(args.out).exists():
        rows = json.loads(pathlib.Path(args.out).read_text())["rows"]
    for powers in args.powers:
        for steps in args.steps:
            row = ladder_row(steps, powers, alpha0=a0, prec=args.prec)
            rows.append(row)
            print(steps, powers, row["lnk0_basis_units_Z2Ry"], row["eta"], flush=True)
    pathlib.Path(args.out).write_text(json.dumps({"label": "hydrogen-like Z = 2 ladder truncation (estimates)",
                                                  "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
