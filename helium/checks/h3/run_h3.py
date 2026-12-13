#!/usr/bin/env python3
"""Task H3: energies and E_exch operator expectation values of 2³S and 2³P versus basis size.

Run from the repository root, one state per process (each takes up to about an hour):

    python helium/checks/h3/run_h3.py --state 2^3S --omegas 6 8 10 12 14 16
    python helium/checks/h3/run_h3.py --state 2^3P --omegas 6 8 10 12 14

Results go to helium/checks/h3/results_<state>.json (one entry per Ω, rewritten after each Ω).
Exact quantities (energy, Q1, Q3, Q52, Q6T and the checks T, Q7, Q53) are arb balls from the
rational matrices and the 512-bit eigenvector; everything else is double-precision quadrature
(estimates). See REPORT.md.
"""

import argparse
import datetime
import json
import pathlib
import platform
import sys
import time

import flint

ROOT = pathlib.Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
from quadrature import expectation_values  # noqa: E402
from states import solve_state  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent


def ball(x, digits=20):
    return x.str(digits, radius=False)


def run_one(state, omega, n, prec):
    t0 = time.time()
    st = solve_state(state, omega, prec=prec)
    t1 = time.time()
    exact = {
        "E": ball(st.energy, 25),
        "Q1": ball(st.Q1()),
        "Q3": ball(st.Q3()),
        "Q52": ball(st.Q52()),
        "Q6T": ball(st.Q6T()),
        "T": ball(st.exact["T"]),
        "Q7": ball(st.exact["Q7"]),
        "Q53": ball(st.exact["Q53"]),
    }
    q6t = float(st.Q6T().mid())
    quad = expectation_values(st, n=n, q6t=q6t)
    t2 = time.time()
    return {
        "omega": omega,
        "N": len(st.basis),
        "sets": [[str(a), str(b)] for a, b in st.sets],
        "exact": exact,
        "quadrature": quad,
        "quadrature_n": n,
        "seconds_solve": round(t1 - t0, 1),
        "seconds_quadrature": round(t2 - t1, 1),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True, choices=["2^3S", "2^3P"])
    ap.add_argument("--omegas", type=int, nargs="+", required=True)
    ap.add_argument("--n", type=int, default=14, help="Gauss-Legendre points per cell")
    ap.add_argument("--extra-n", type=int, default=18, help="second quadrature order at the largest omega")
    ap.add_argument("--prec", type=int, default=512)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    out = pathlib.Path(args.out) if args.out else HERE / f"results_{args.state.replace('^', '')}.json"
    data = {
        "state": args.state,
        "generated": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "prec_bits": args.prec,
        "runs": [],
    }
    for omega in args.omegas:
        res = run_one(args.state, omega, args.n, args.prec)
        data["runs"].append(res)
        print(f"{args.state} Ω={omega} N={res['N']} E={res['exact']['E']} "
              f"solve {res['seconds_solve']} s, quadrature {res['seconds_quadrature']} s", flush=True)
        out.write_text(json.dumps(data, indent=1))
    # quadrature-order check at the largest omega
    omega = args.omegas[-1]
    st = solve_state(args.state, omega, prec=args.prec)
    data["quadrature_check"] = {
        "omega": omega,
        "n": args.extra_n,
        "values": expectation_values(st, n=args.extra_n, q6t=float(st.Q6T().mid())),
    }
    out.write_text(json.dumps(data, indent=1))
    print("done", flush=True)


if __name__ == "__main__":
    main()
