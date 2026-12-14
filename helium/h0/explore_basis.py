"""Record of the basis exploration behind certify.BASIS (task R1). Floating point only.

Run 1 of R1 chose the basis by a short exploration in scratch scripts that were
not committed (they are in the run transcript, runs/transcripts/gha-49238844362.md,
steps 14 to 24). This script repeats that exploration from the committed code,
with the same candidates in the same order, so the choice can be re-run.

For each candidate basis it prints:
- N, the number of symmetrized functions;
- the binding margin −Z²/2 − E₀ of the lowest eigenvalue E₀ at the contract
  charge Z = 0.9111 (positive: the basis binds there);
- Z_low, the smallest charge at which the lowest eigenvector computed at the
  optimization charge Z_opt still binds (lower root of s Z² − 2 v Z + 2 (t + w) = 0),
  which is roughly the Z* that basis could certify;
- the wall time.

These are numerical estimates (384-bit arithmetic, eigenvectors not
rationalized). Nothing here is a certificate; certify.py and check_certificate.py
are.

Usage: python helium/h0/explore_basis.py > helium/h0/explore_basis_output.txt
"""

import pathlib
import sys
import time
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wavefunctions"))
sys.path.insert(0, str(HERE))

import flint  # noqa: E402

from certify import BASIS, CONTRACT, PREC, _forms_arb, _z_low, primitives  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from rayleigh import build_components  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402

OUTER4 = (("19/20", "1/2", 6), ("19/20", "1/5", 6), ("19/20", "1/12", 6), ("19/20", "1/30", 5))
OUTER5 = (("19/20", "3/5", 6), ("19/20", "1/4", 6), ("19/20", "1/10", 6), ("19/20", "1/25", 6), ("19/20", "1/60", 5))

# (basis sets, optimization charge Z_opt), in the order run 1 tried them.
CANDIDATES = [
    ((("19/20", "1/5", 6),), "0.9111"),
    ((("19/20", "1/10", 6),), "0.9111"),
    ((("19/20", "1/5", 5), ("19/20", "1/20", 5)), "0.9111"),
    ((("19/20", "1/5", 8),), "0.9111"),
    ((("19/20", "3/10", 8),), "0.91104"),
    ((("1", "1/5", 8),), "0.9111"),
    ((("9/10", "1/5", 8),), "0.9111"),
    ((("19/20", "1/5", 6), ("19/20", "1/15", 6)), "0.9111"),
    ((("19/20", "3/10", 10),), "0.91104"),
    ((("19/20", "1/5", 10),), "0.91104"),
    ((("19/20", "2/5", 6), ("19/20", "1/8", 6), ("19/20", "1/25", 5)), "0.91104"),
    ((("19/20", "2/5", 7), ("19/20", "1/8", 7), ("19/20", "1/25", 6)), "0.91103"),
    (OUTER4, "0.91103"),
    ((("1", "2/5", 6), ("19/20", "1/8", 6), ("9/10", "1/25", 5)), "0.91103"),
    (OUTER5, "0.91103"),
    ((("19/20", "1/2", 7), ("19/20", "1/5", 7), ("19/20", "1/12", 7), ("19/20", "1/30", 6)), "0.91103"),
    (OUTER4 + (("2", "2", 4),), "0.91103"),
    (OUTER5 + (("2", "2", 5),), "0.9110283"),
    (OUTER4 + (("2", "2", 5), ("5", "5", 3)), "0.9110283"),  # the chosen basis, certify.BASIS
    (OUTER4 + (("9/5", "9/10", 5),), "0.9110283"),
    (OUTER4 + (("19/20", "1/80", 4), ("2", "2", 5), ("5", "5", 3)), "0.9110283"),
    ((("19/20", "1/2", 7), ("19/20", "1/5", 7), ("19/20", "1/12", 6), ("19/20", "1/30", 5), ("2", "2", 5),
      ("5", "5", 3)), "0.9110283"),
]

assert CANDIDATES[18][0] == BASIS


def _lowest_pair(comps, z):
    zq = to_fmpq(z)
    H = comps.hamiltonian(zq)
    return lowest_eigenvalue(H, comps.S, -zq * zq / 2 - flint.fmpq(1, 10**5), prec=PREC, tol=1e-30)


def evaluate(basis_sets, z_opt):
    start = time.perf_counter()
    comps = build_components(primitives(basis_sets), triplet=False)
    old = flint.ctx.prec
    flint.ctx.prec = PREC
    try:
        energy, _ = _lowest_pair(comps, CONTRACT)
        margin = flint.arb(to_fmpq(-CONTRACT * CONTRACT / 2)) - energy
        _, x = _lowest_pair(comps, z_opt)
        z_low = _z_low(*_forms_arb(comps, x))
    finally:
        flint.ctx.prec = old
    return comps.S.nrows(), margin, z_low, time.perf_counter() - start


def label(basis_sets):
    return " + ".join(f"({a}, {b}, {o})" for a, b, o in basis_sets)


def main():
    print("basis sets (alpha, beta, Omega) | N | margin at Z = 0.9111 | Z_opt | Z_low | seconds")
    for basis_sets, z_opt in CANDIDATES:
        n, margin, z_low, seconds = evaluate(basis_sets, Fraction(z_opt))
        chosen = "  <- certify.BASIS" if basis_sets == BASIS else ""
        print(f"{label(basis_sets)} | {n} | {margin.str(4, radius=False)} | {z_opt} | "
              f"{z_low.str(12, radius=False)} | {seconds:.0f}{chosen}", flush=True)


if __name__ == "__main__":
    main()
