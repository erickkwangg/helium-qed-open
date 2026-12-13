#!/usr/bin/env python3
"""Task H5: the remaining PYP21 Table 4 operators for 2³S and 2³P versus basis size (exploratory, D-003).

    python helium/checks/h5/solve_cache.py --state 2^3S --omegas 6 8 10 12 14 16 18 --cache DIR
    python helium/checks/h5/run_h5.py --state 2^3S --omegas 6 8 10 12 14 16 18 --cache DIR

Writes helium/checks/h5/results_h5_<state>.json, rewritten after each Ω. All values are estimates
(table4_ops.py). Q57 is given twice: with the basis' own f′(0) (the definition applied to our wave
function) and with the exact cusp value f′(0) = −2Z f(0) (Kato), which the exact wave function obeys.
"""

import argparse
import datetime
import json
import pathlib
import sys
import time

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / "wavefunctions"))
import table4_ops as T  # noqa: E402
from states import load_cached_state  # noqa: E402


def run_one(st, n):
    t = time.time()
    c = T.contact_operators(st)
    q31, q31_eps = T.q31(st)
    f0 = float(st.Q1().mid())
    nuc = T.nucleus_operators(st, f0, c["f1_nucleus"], n=n)
    nuc_kato = T.nucleus_operators(st, f0, -4.0 * f0, n=n)
    bulk = T.bulk_operators(st, n=n)
    vals = dict(bulk)
    vals.update({"Q4": c["Q4"], "Q51": c["Q51"], "Q31": q31, "Q56": nuc["Q56"], "Q57": nuc["Q57"],
                 "Q57_kato_cusp": nuc_kato["Q57"]})
    checks = {"Q1_exact": f0, "Q1_contact": c["Q1_contact"], "f1_nucleus": c["f1_nucleus"],
              "f1_kato": -4.0 * f0, "f0_fit": nuc["f0_fit"], "f1_fit": nuc["f1_fit"], "Q31_eps": q31_eps,
              "T_exact": float(st.exact["T"].mid()), "norm_exact": 2 * 3.141592653589793**2 * float(st.s.mid())}
    return {"omega": st.omega, "N": len(st.basis), "E": st.energy.str(25, radius=False), "values": vals,
            "checks": checks, "quadrature_n": n, "seconds": round(time.time() - t, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True)
    ap.add_argument("--omegas", type=int, nargs="+", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--n", type=int, default=12)
    ap.add_argument("--extra-n", type=int, default=14)
    args = ap.parse_args()
    tag = args.state.replace("^", "")
    out = HERE / f"results_h5_{tag}.json"
    data = {"state": args.state, "generated": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
            "runs": []}
    for omega in args.omegas:
        st = load_cached_state(pathlib.Path(args.cache) / f"{tag}_{omega}.json")
        data["runs"].append(run_one(st, args.n))
        out.write_text(json.dumps(data, indent=1))
        print(args.state, omega, data["runs"][-1]["seconds"], flush=True)
    st = load_cached_state(pathlib.Path(args.cache) / f"{tag}_{args.omegas[-1]}.json")
    data["quadrature_check"] = run_one(st, args.extra_n)
    out.write_text(json.dumps(data, indent=1))
    print("done", flush=True)


if __name__ == "__main__":
    main()
