#!/usr/bin/env python3
"""Task R3 (W2), run 2: this project's helium 2^3S Bethe logarithm from the stored product-rung runs
(bethe_helium_runs.json, 'product_runs') with the hydrogen-like tail correction
(ladder_reference.py), and its uncertainty.

    python helium/w2/bethe_log_23S.py        # writes helium/w2/bethe_log_23S.json

The rule below was written down before any of the convergence runs it uses had finished
(NOTES.md section 8), and uses no published helium value:
- family: common ladder alpha = 2^j / 2 for both spectator exponents (4/5 and 2), five powers of
  r1 per rung (a <= 4), spectator powers b <= B, r12 powers c <= C, bulk sets Omega_bulk,
  S state at Omega_S; n rungs;
- value: the tail-corrected ln k0 of the largest basis of the main line (n = 18, the largest B run,
  C = 0, Omega_bulk = 4, Omega_S = 8);
- u (PREREGISTRATION.md section 2, estimate): twice the change at the last step of every
  direction that was varied, added linearly, plus the u of the hydrogen value used:
    B:        (n = 18)  B_max against B_max - 1
    n:        (B = 3)   22 rungs against 18
    C:        (n = 14, B = 3)  C = 1 against C = 0
    Omega_bulk: (n = 14, B = 3)  6 against 4
    Omega_S:  (n = 14, B = 3)  12 against 8
  A direction with a single step counts with twice its whole effect.
Amendment (run 2, made and pushed before compare_w2.py was run on the value): two extra runs,
started after the rule was committed, added a second step in two directions (Omega_bulk 8,
Omega_S 14). The Omega_bulk step 6 -> 8 is -1.36e-5, four times the first step and of the
opposite sign: the low-energy part of the basis is not converged. The value stays the main
line's (at Omega_bulk = 4, Omega_S = 8), so for these two directions u now takes twice the
LARGEST measured step instead of the first one. This can only enlarge u (here from 1.94e-5 to
3.94e-5). The first version of bethe_log_23S.json (commit 3cdf12b) had the smaller u.
Run 3 (2026-12-15): one more run of the Omega_bulk direction (Omega_bulk = 10, N_P = 1132) was
added. Its step, 8 -> 10, is +2.07e-5, the largest so far, so by the amended rule above u grows
again (from 3.94e-5 to 5.36e-5); the value does not change. This was applied, committed and
pushed before compare_w2.py was run again. Run 3 also found what these steps are (NOTES.md
section 9): the weight that a basis puts on its highest pseudostates changes from basis to basis,
and the logarithm amplifies it; the low-energy part itself moves by a few 1e-7 per step.
All numbers are **estimates**.
"""

import json
import pathlib
import sys

import mpmath

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import tail_corrected as tc  # noqa: E402

BASE = {"common_ladder": "1/2", "ratio": 2, "product_from": 0, "amax": 4, "cmax": 0, "omega_bulk": 4, "omega_s": 8}


def pick(runs, **want):
    spec = dict(BASE, **want)
    hits = [(r, v) for r, v in runs if all(r[k] == x for k, x in spec.items())]
    if len(hits) != 1:
        raise LookupError(f"{want}: {len(hits)} runs")
    return hits[0]


def largest_step(runs, key, sizes):
    """(value after, value before, text) of the largest change between consecutive sizes of one
    direction, at n = 14, b <= 3 (sizes without a stored run are skipped)."""
    have = []
    for size in sizes:
        try:
            have.append((size, pick(runs, steps=14, bmax=3, **{key: size})[1]))
        except LookupError:
            pass
    steps = [(abs(b[1] - a[1]), a, b) for a, b in zip(have, have[1:])]
    _, a, b = max(steps, key=lambda t: t[0])
    return b[1], a[1], f"n = 14, b <= 3: {key} {b[0]} against {a[0]} (the largest of {len(steps)} measured steps)"


def main():
    mpmath.mp.dps = 40
    runs = tc.corrected_runs()
    b_values = sorted(r["bmax"] for r, _ in runs if all(r[k] == x for k, x in dict(BASE, steps=18).items()))
    b_max = b_values[-1]
    main_run, value = pick(runs, steps=18, bmax=b_max)
    steps = {
        "B": (pick(runs, steps=18, bmax=b_max)[1], pick(runs, steps=18, bmax=b_max - 1)[1],
              f"n = 18: b <= {b_max} against b <= {b_max - 1}"),
        "n": (pick(runs, steps=22, bmax=3)[1], pick(runs, steps=18, bmax=3)[1], "b <= 3: 22 rungs against 18"),
        "C": (pick(runs, steps=14, bmax=3, cmax=1)[1], pick(runs, steps=14, bmax=3)[1], "n = 14, b <= 3: c <= 1 against c = 0"),
        "Omega_bulk": largest_step(runs, "omega_bulk", (4, 6, 8, 10)),
        "Omega_S": largest_step(runs, "omega_s", (8, 12, 14)),
    }
    own = tc.own_hydrogen()
    budget = {k: {"change": mpmath.nstr(a - b, 6), "what": what} for k, (a, b, what) in steps.items()}
    u = sum(2 * abs(a - b) for a, b, _ in steps.values()) + mpmath.mpf(own["u"]["lnk0_1s"])
    out = {"state": "2^3S",
           "label": "estimate; tail-corrected pseudostate sum; u = twice the last change in every varied direction, added linearly, plus u of the hydrogen value",
           "values": {"lnk0": mpmath.nstr(value, 16)}, "u": {"lnk0": mpmath.nstr(u, 3)},
           "main_run": {k: main_run[k] for k in ("steps", "amax", "bmax", "cmax", "omega_bulk", "omega_s", "n_p", "lnk0")},
           "hydrogen_lnk0_1s": own["values"]["lnk0_1s"], "u_hydrogen": own["u"]["lnk0_1s"],
           "changes": budget}
    (HERE / "bethe_log_23S.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
