#!/usr/bin/env python3
"""Task R3a (`needs-spark`), written in run 11 of R3: the helium 2^3S Bethe-logarithm runs that do not fit
the cloud sandbox (NOTES.md 9h, 10f, 11a, 11g item 3, and section 17). It starts the existing
`run_bethe_log.py` and `response.py` with fixed options; it holds no new physics code. Everything it
produces is an **estimate** and **convergence data**: this script computes no ln k0 value and makes no
comparison. The value by the rule below, and its comparison, are for a later run of R3.

    python helium/w2/bethe_family_spark.py --list                             # the runs, their sizes and commands
    python helium/w2/bethe_family_spark.py --run NAME --dir DIR [--workers 4]  # one run
    python helium/w2/bethe_family_spark.py --all --dir DIR --jobs 9 [--workers 2]   # all runs that are not in DIR yet
    python helium/w2/bethe_family_spark.py --analyse --dir DIR                 # the tables, from the runs in DIR

DIR is any directory outside the repository; each run writes NAME.json (the row) and tri_NAME.json (its
tridiagonal matrix, about 300 kB) there. `--analyse` writes into helium/w2/: bethe_family_spark_runs.json
(the rows), bethe_family_spark_top.json and .txt (`response.py top`, K = 10^4 ... 10^9) and, for each
nested pair, bethe_family_spark_J_SMALL__LARGE.json and .txt (`response.py compare`). Commit those.

The basis family (NOTES.md 9h; fixed further by runs 4 and 5): common ladder from 1/2 with ratio 2, five
powers of the excited electron per rung (a <= 4); spectator exponents 4/5, 5/2, 4; spectator powers
b <= B; powers of r12, c <= C, on the rungs with exponent below 64 and c = 0 above; the sets (5/2, 4/5),
(4/5, 5/2), (4, 4) with Omega_x; bulk sets with Omega_bulk = 4; Omega_sec = 3; S state at Omega_S.
Known from runs 4 and 5 (14 rungs, K = 1e5): B 3 -> 4 moves the estimate by +1.01e-6 and 4 -> 5 by +9.7e-9;
Omega_S 8 -> 12 by -1.48e-6 and 12 -> 14 by +3e-9; C 0 -> 1 by +1.22e-6 (at B = 3); Omega_x 6 -> 7 by
+1.35e-7 and 7 -> 8 by +1.26e-7 (at B = 3, C = 0), so that direction was not converging.

Rule for the next ln k0 value: the rule of NOTES.md 9h with the amendment of 10f, restated here for one
final basis. Written on 2026-12-16 (run 11), BEFORE any run of this script; no published helium number
enters it. What the agent had seen: the steps above, run 2's value, and the published value.
  - estimator: `response.top_replaced` (NOTES.md 9d);
  - final basis F: B = 5, C = 2, Omega_x = 8, Omega_S = 12;
  - value: F with 22 rungs at K = 1e9;
  - u, added linearly: for each direction, twice its last step at 14 rungs and K = 1e5 (B: 4 -> 5;
    C: 1 -> 2; Omega_x: 7 -> 8; Omega_S: 12 -> 14, each with the other three as in F); but a direction whose
    last two steps differ by less than a factor of two counts with the whole measured change in that
    direction (the sum of the sizes of its steps; the step before is C: 0 -> 1 and Omega_x: 6 -> 7 from
    the runs below, B: 3 -> 4 and Omega_S: 8 -> 12 from runs 4 and 5); plus twice the change from K = 1e8
    to 1e9 at 22 rungs; plus twice the change from 18 to 22 rungs at K = 1e6; plus u of the hydrogen value;
  - fallback, to be labelled as such, if F cannot be run with 22 rungs: its 14-rung value at K = 1e5 plus
    the offset (22 rungs at K = 1e9 minus 14 rungs at K = 1e5) of the largest basis that can, with twice
    the difference of that offset between two bases added to u;
  - checks that must hold for every row used: J grows against the next smaller basis at every grid point
    (`response.py compare`); sum w is below the exact <P^2> of the same S state; solver traces better
    than 1e-30 (`checks` in the row).
Whether this rule needs the owner's approval before it is applied has been asked since run 3 (TASKS.md).
"""
import argparse
import concurrent.futures
import json
import os
import pathlib
import subprocess
import sys
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE                    # where --analyse writes its tables
OMEGA_SEC, OMEGA_BULK, RATIO, AMAX, LADDER, SPECTATORS, LOW_BELOW = 3, 4, 2, 4, "1/2", "4/5,5/2,4", "64"
FINAL = {"steps": 14, "bmax": 5, "c": 2, "omega_x": 8, "omega_s": 12}
# name: what differs from the final basis F at 14 rungs
RUNS = {
    "F14": {},
    "B4": {"bmax": 4},
    "C1": {"c": 1},
    "C0": {"c": 0},
    "X7": {"omega_x": 7},
    "X6": {"omega_x": 6},
    "S14": {"omega_s": 14},
    "F18": {"steps": 18},
    "F22": {"steps": 22},
}
# nested P bases with the same S state, smaller first: J must grow at every grid point (the rule's first check)
NESTED = (("B4", "F14"), ("C0", "C1"), ("C1", "F14"), ("X6", "X7"), ("X7", "F14"), ("F14", "F18"), ("F18", "F22"))
PREC_LIMIT = 3100             # 512 bits up to this many P functions, 640 above (the trace check loses about
                              # five digits per 150 functions: NOTES.md 9h)


def parameters(name):
    return {**FINAL, **RUNS[name]}


def extra_sets(omega_x):
    return f"4,4,{omega_x};5/2,4/5,{omega_x};4/5,5/2,{omega_x}"


def basis_size(name):
    """Number of 3P functions of a run (the basis is built as run_bethe_log.py builds it; no matrix)."""
    sys.path.insert(0, str(HERE))
    sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
    import run_bethe_log as rb
    from pstate import pstate_set

    p = parameters(name)
    basis = rb.helium_basis_product(p["steps"], RATIO, OMEGA_SEC, OMEGA_BULK, 0, AMAX, p["bmax"], 0, common=LADDER,
                                    spectators=SPECTATORS.split(","), cmax_low=p["c"] or None,
                                    low_below=LOW_BELOW if p["c"] else None)
    for item in extra_sets(p["omega_x"]).split(";"):
        al, be, om = item.split(",")
        basis += pstate_set(int(om), Fraction(al), Fraction(be))
    return len(rb.dedupe(basis))


def command(name, directory, workers=1, size=None):
    p = parameters(name)
    size = basis_size(name) if size is None else size
    cmd = [sys.executable, str(HERE / "run_bethe_log.py"), "--case", "helium", "--steps", str(p["steps"]),
           "--ratio", str(RATIO), "--omega-s", str(p["omega_s"]), "--omega-sec", str(OMEGA_SEC),
           "--omega-bulk", str(OMEGA_BULK), "--prec", str(512 if size <= PREC_LIMIT else 640), "--solver", "lanczos",
           "--product-from", "0", "--amax", str(AMAX), "--bmax", str(p["bmax"]), "--cmax", "0",
           "--common-ladder", LADDER, "--spectators", SPECTATORS, "--extra-sets", extra_sets(p["omega_x"]),
           "--workers", str(workers), "--out", str(pathlib.Path(directory) / f"{name}.json"),
           "--dump-tridiagonal", str(pathlib.Path(directory) / f"tri_{name}.json")]
    if p["c"]:
        cmd += ["--cmax-low", str(p["c"]), "--low-below", LOW_BELOW]
    return cmd


def run(name, directory, workers=1):
    out = pathlib.Path(directory) / f"{name}.json"
    if out.exists() and (pathlib.Path(directory) / f"tri_{name}.json").exists():
        return name, "already there"
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with open(pathlib.Path(directory) / f"{name}.log", "w") as log:
        done = subprocess.run(command(name, directory, workers), env=env, stdout=log, stderr=subprocess.STDOUT)
    return name, "done" if done.returncode == 0 else f"FAILED (exit {done.returncode}; see {name}.log)"


def analyse(directory):
    directory = pathlib.Path(directory)
    have = [n for n in RUNS if (directory / f"{n}.json").exists() and (directory / f"tri_{n}.json").exists()]
    if not have:
        raise SystemExit("no finished run in " + str(directory))
    rows = [dict(json.loads((directory / f"{n}.json").read_text()), name=n) for n in have]
    (OUT / "bethe_family_spark_runs.json").write_text(json.dumps({
        "label": "helium 2^3S Bethe logarithm, the runs of bethe_family_spark.py (task R3a): rows of run_bethe_log.py; "
                 "estimates, convergence data, NOT a result", "rows": rows}, indent=1) + "\n")
    response = [sys.executable, str(HERE / "response.py")]
    subprocess.run(response + ["top", "--tri", str(directory), "--names", *have, "--cuts", "4", "5", "6", "7", "8", "9",
                               "--out", str(OUT / "bethe_family_spark_top.json")], check=True)
    for small, large in NESTED:
        if small in have and large in have:
            subprocess.run(response + ["compare", "--tri", str(directory), "--names", small, large, "--out",
                                       str(OUT / f"bethe_family_spark_J_{small}__{large}.json")], check=True)
    print("analysed:", ", ".join(have), "| missing:", ", ".join(n for n in RUNS if n not in have) or "none")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--run")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--analyse", action="store_true")
    ap.add_argument("--dir")
    ap.add_argument("--jobs", type=int, default=1, help="with --all: runs at a time (each needs one core for hours)")
    ap.add_argument("--workers", type=int, default=1, help="processes for the exact matrices of each run")
    args = ap.parse_args()
    if args.list:
        for name in RUNS:
            size = basis_size(name)
            print(f"{name:4s} N_P = {size:5d}  {parameters(name)}")
            print("     " + " ".join(command(name, args.dir or "DIR", args.workers, size)))
        return
    if not args.dir:
        raise SystemExit("--dir is needed")
    pathlib.Path(args.dir).mkdir(parents=True, exist_ok=True)
    if args.run:
        print(*run(args.run, args.dir, args.workers))
    elif args.all:
        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for name, state in pool.map(lambda n: run(n, args.dir, args.workers), list(RUNS)):
                print(name, state, flush=True)
    if args.analyse:
        analyse(args.dir)


if __name__ == "__main__":
    main()
