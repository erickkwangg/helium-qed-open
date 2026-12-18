#!/usr/bin/env python3
"""Task H5, run 2: two checks of run 1's stored rows (results_h5_23*.json), exploratory (D-003).

    python helium/checks/h5/review_run1.py --cache DIR > helium/checks/h5/review_run1_output.txt

(a) Reproduction: run 1's rows were made by a local agent whose work was not reviewed. The Ω = 6
    rows of both states are recomputed here with the committed code (run_h5.run_one, order 10) and
    compared value by value with the stored ones.
(b) The 2³P quadrature-order check that run 1 left unfinished (it was to be at Ω = 18, which does not
    fit this sandbox). Proxy: Ω = 10 at order 12 against the stored Ω = 10 row at order 10. The
    change is meant for u of the 2³P operators (file review_run1.json). That the
    quadrature error at Ω = 10 stands for the one at Ω = 18 is a judgment, not shown.
    Run 2 ran (a) only; (b) was stopped (time), and assemble_h5.py does not read review_run1.json.
"""

import argparse
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "wavefunctions"))
import run_h5  # noqa: E402
from states import load_cached_state  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True)
    ap.add_argument("--skip-b", action="store_true")
    args = ap.parse_args()
    cache = pathlib.Path(args.cache)
    out = {}
    for tag in ("23S", "23P"):
        stored = {r["omega"]: r for r in json.loads((HERE / f"results_h5_{tag}.json").read_text())["runs"]}
        new = run_h5.run_one(load_cached_state(cache / f"{tag}_6.json"), 10)
        diffs = {k: v - stored[6]["values"][k] for k, v in new["values"].items()}
        worst = max(diffs, key=lambda k: abs(diffs[k]) / max(1.0, abs(new["values"][k])))
        print(f"(a) {tag} Ω = 6, order 10: largest difference from the stored row: {worst} {diffs[worst]:+.2e}")
        out[f"reproduce_{tag}_6"] = {"max_op": worst, "max_diff": diffs[worst], "diffs": diffs}
        (HERE / "review_run1.json").write_text(json.dumps(out, indent=1))
    if not args.skip_b:
        stored = {r["omega"]: r for r in json.loads((HERE / "results_h5_23P.json").read_text())["runs"]}
        new = run_h5.run_one(load_cached_state(cache / "23P_10.json"), 12)
        diffs = {k: v - stored[10]["values"][k] for k, v in new["values"].items()}
        for k in sorted(diffs, key=lambda k: -abs(diffs[k]))[:12]:
            print(f"(b) 23P Ω = 10, order 12 − order 10: {k:14s} {diffs[k]:+.2e}")
        out["quadrature_23P_10"] = {"n": 12, "diffs": diffs}
        (HERE / "review_run1.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
