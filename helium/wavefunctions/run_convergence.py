#!/usr/bin/env python3
"""Basis-size convergence of the 1¹S and 2³S energies; writes convergence.md (task S8).

Run from the repository root:  python helium/wavefunctions/run_convergence.py
"""

import datetime
import pathlib
import platform
import sys
import time
from fractions import Fraction

import flint

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from solver import solve  # noqa: E402

PREC = 512
# Aznabaev, Bekbaev and Korobov, Phys. Rev. A 98, 012510 (2018), Table II (arXiv:1810.11288).
REFERENCE = {
    "1¹S": "-2.90372437703411959831115924519440443",
    "2³S": "-2.17522937823679130573897827820681125",
}
STATES = [
    {
        "name": "1¹S",
        "triplet": False,
        "sets": [(2, 2), (6, 6)],
        "omegas": range(2, 13),
        "shift": Fraction(-2903, 1000),
        "basis": "double basis: exponent pairs (α, β) = (2, 2) and (6, 6), all a + b + c ≤ Ω, a ≤ b",
    },
    {
        "name": "2³S",
        "triplet": True,
        "sets": [(Fraction(5, 2), Fraction(4, 5))],
        "omegas": range(2, 17),
        "shift": Fraction(-2175, 1000),
        "basis": "single basis: (α, β) = (5/2, 4/5), all a + b + c ≤ Ω",
    },
]


def fmt(x, digits):
    return x.mid().str(digits, radius=False)


def agreeing_digits(value, reference, limit=20):
    """Largest k such that both numbers, rounded to j significant digits, are equal for every j <= k."""
    from decimal import Decimal, ROUND_HALF_EVEN

    a, b = Decimal(value), Decimal(reference)
    agree = 0
    for k in range(1, limit + 1):
        quantum = Decimal(1).scaleb(b.adjusted() - k + 1)
        if a.quantize(quantum, ROUND_HALF_EVEN) != b.quantize(quantum, ROUND_HALF_EVEN):
            break
        agree = k
    return agree


def main():
    flint.ctx.prec = PREC
    lines = [
        "# Convergence of the nonrelativistic energies (task S8)",
        "",
        "Helium with an infinitely heavy nucleus, in hartree. Produced by "
        "`python helium/wavefunctions/run_convergence.py` on "
        f"{datetime.date.today().isoformat()} (Python {platform.python_version()}, python-flint {flint.__version__}, "
        f"{PREC}-bit arithmetic).",
        "",
        "These energies are numerical estimates. Each is a variational upper bound up to rounding in the "
        "eigenvalue solve. The convergence uncertainty is judged from the change between consecutive basis sizes.",
        "",
        "Reference values: Aznabaev, Bekbaev and Korobov, *Nonrelativistic energy levels of helium atom*, "
        "Phys. Rev. A **98**, 012510 (2018), Table II, arXiv:1810.11288 (computed with up to 22 000 "
        "exponential basis functions):",
        "",
        f"- 1¹S: {REFERENCE['1¹S']}",
        f"- 2³S: {REFERENCE['2³S']}",
        "",
    ]
    summary = []
    for state in STATES:
        ref = flint.arb(REFERENCE[state["name"]])
        lines += [
            f"## {state['name']}",
            "",
            f"Basis: {state['basis']}.",
            "",
            "| Ω | N | Energy | Change from previous Ω | Minus reference |",
            "|---|---|---|---|---|",
        ]
        previous = None
        for omega in state["omegas"]:
            start = time.time()
            energy, n = solve(state["sets"], omega, 2, state["triplet"], state["shift"], prec=PREC)
            change = "" if previous is None else f"{float((energy - previous).mid()):.3e}"
            minus_ref = f"{float((energy - ref).mid()):.3e}"
            lines.append(f"| {omega} | {n} | {fmt(energy, 16)} | {change} | {minus_ref} |")
            print(f"{state['name']} Ω={omega} N={n} E={fmt(energy, 16)} ({time.time() - start:.1f} s)", flush=True)
            previous = energy
        error = abs(float((previous - ref).mid()))
        agree = agreeing_digits(fmt(previous, 25), REFERENCE[state["name"]])
        summary.append(f"- {state['name']}: the largest basis differs from the reference by {error:.1e} hartree; "
                       f"rounded to {agree} significant digits the two values are identical.")
        lines.append("")
    lines += ["## Result", ""] + summary + [""]
    out = HERE / "convergence.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
