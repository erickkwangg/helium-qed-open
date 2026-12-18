#!/usr/bin/env python3
"""Task H5, run 2: Q56 = ⟨1/r1³⟩ and Q57 = ⟨1/r1⁴⟩ by a route with no subtraction (exploratory, D-003).

    python helium/checks/h5/solve_cache.py --state 2^3S --omegas 6 8 10 12 14 --cache DIR
    python helium/checks/h5/q57_log.py --state 2^3S --omegas 6 8 10 12 14 --cache DIR [--n 10] [--check-n 8]

Why (seen before this code was written, and after Table 4 had been read): run 1's route
(table4_ops.nucleus_operators) forms f(r1) by quadrature and subtracts f(0) and f′(0) r1 inside
∫ dr1 (…)/r1². Any mismatch δ between the quadrature f and the exact f(0) is amplified by 1/r1; its
2³S rows move by 3e-6 from Ω = 12 to 14 and then by 2.7e-4 and 5.3e-3 (Ω = 16, 18), its 2³P rows by
1.3e-4 and 1.7e-2, against smooth rows of every other operator. Those rows fail a check that needs
no reference value: the steps grow with the basis.

The route here. With f(r) = ∫dΩ1 ∫d³r2 ρ (normalized, so f(0) = Q1), the definitions of PYP21r
appendix E (C4a; arXiv:2012.00503v2 lines 2755, 2760),
    Q56 = lim_a [∫_a f/r dr + f(0)(γ + ln a)],
    Q57 = lim_a [∫_a f/r² dr − f(0)/a + f′(0)(γ + ln a)],
become, after integration by parts (boundary terms checked symbolically in tests/test_h5_q57_log.py),
    Q56 = f(0) γ − ∫_0^∞ f′(r) ln r dr,
    Q57 = f′(0)(1 + γ) − ∫_0^∞ f″(r) ln r dr.
In six dimensions, ∫ dr ln r f^(k)(r) = ⟨(ln r1 / r1²) ∂^k_{r1} ρ⟩ with ∂_{r1} = r̂1·∇1 along the ray at
fixed r⃗2, so ∂_{r1}ρ = 2ψ r̂1·∇1ψ and ∂²_{r1}ρ = 2(r̂1·∇1ψ)² + 2ψ r̂1·H11·r̂1. The kernel ln r1/r1²
leaves only ln r1 after the measure: no subtraction, no 1/r amplification. The quadrature is
ea_prime.log_rule (panels down to 1e-12 r12 at the nuclei), built for exactly this ln r1 behaviour.
f′(0) is the basis' own (table4_ops.contact_operators, as run 1's Q57 column), and Q57 is also
given with Kato's f′(0) = −2Z f(0) (column Q57_kato_cusp). f(0) = Q1 in exact arithmetic (H3).

Rule for the value and u, written before any row of this script was computed: the value is the row
of the largest Ω in the run at order --n; u = assemble_h3.basis_uncertainty over the Ω series plus
|order n − order check-n| at the largest Ω. Run 1's rows at Ω = 16 and 18 for Q56 and Q57 are not
used. Every value is an estimate (double-precision quadrature of a finite variational function).
"""

import argparse
import datetime
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import quadrature as qd  # noqa: E402
import table4_ops as T  # noqa: E402
from ea_prime import log_rule  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

GAMMA = qd.EULER_GAMMA


def radial_derivative_integrands(psi, grad, hess, r1, r2, r):
    """ρ, ∂_{r1}ρ and ∂²_{r1}ρ (averaged over components), at the given points."""
    nc = psi.shape[1]
    v1, _, _ = qd.frame(r1, r2, r)
    u1 = v1 / r1[:, None]
    d1 = np.einsum("nmi,ni->nm", grad[:, :, :3], u1)
    h11 = np.einsum("nmij,ni,nj->nm", hess[:, :, :3, :3], u1, u1)
    rho = (psi**2).sum(1) / nc
    drho = (2 * psi * d1).sum(1) / nc
    d2rho = (2 * d1**2 + 2 * psi * h11).sum(1) / nc
    return rho, drho, d2rho


def log_moments(state, n=10, chunk=3000):
    """⟨ln r1/r1² ∂_{r1}ρ⟩, ⟨ln r1/r1² ∂²_{r1}ρ⟩ and two control integrals, normalized."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w = log_rule(n)
    s = {"norm": 0.0, "L1": 0.0, "L2": 0.0, "Q11": 0.0, "lnr1": 0.0}
    for a in range(0, r1.size, chunk):
        sl = slice(a, a + chunk)
        psi, grad, hess = cartesian_derivatives(ev, state.sym, r1[sl], r2[sl], r[sl])
        rho, drho, d2rho = radial_derivative_integrands(psi, grad, hess, r1[sl], r2[sl], r[sl])
        k = np.log(r1[sl]) / r1[sl] ** 2
        ww = w[sl]
        s["norm"] += float(np.sum(ww * rho))
        s["L1"] += float(np.sum(ww * k * drho))
        s["L2"] += float(np.sum(ww * k * d2rho))
        s["Q11"] += float(np.sum(ww * rho / r1[sl] ** 2))
        s["lnr1"] += float(np.sum(ww * rho * np.log(r1[sl])))
    norm = s.pop("norm")
    out = {k: v / norm for k, v in s.items()}
    out["norm_quadrature"] = norm
    out["points"] = int(r1.size)
    return out


def run_one(st, n):
    t = time.time()
    c = T.contact_operators(st)
    f0 = float(st.Q1().mid())
    f1 = c["f1_nucleus"]
    m = log_moments(st, n=n)
    vals = {"Q56": f0 * GAMMA - m["L1"],
            "Q57": f1 * (1 + GAMMA) - m["L2"],
            "Q57_kato_cusp": -4.0 * f0 * (1 + GAMMA) - m["L2"]}
    checks = {"f0_exact": f0, "f1_nucleus": f1, "f1_kato": -4.0 * f0, "L1": m["L1"], "L2": m["L2"],
              "Q11_control": m["Q11"], "ln_r1": m["lnr1"], "norm_quadrature": m["norm_quadrature"],
              "norm_exact": 2 * math.pi**2 * float(st.s.mid()), "points": m["points"]}
    return {"omega": st.omega, "N": len(st.basis), "quadrature_n": n, "values": vals, "checks": checks,
            "seconds": round(time.time() - t, 1)}


def main():
    from states import load_cached_state
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", required=True)
    ap.add_argument("--omegas", type=int, nargs="+", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--check-n", type=int, default=8)
    args = ap.parse_args()
    tag = args.state.replace("^", "")
    out = HERE / f"q57_log_{tag}.json"
    data = {"state": args.state, "route": "integration by parts, ea_prime.log_rule",
            "generated": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"), "runs": []}
    for omega in args.omegas:
        st = load_cached_state(pathlib.Path(args.cache) / f"{tag}_{omega}.json")
        data["runs"].append(run_one(st, args.n))
        out.write_text(json.dumps(data, indent=1))
        r = data["runs"][-1]
        print(args.state, omega, r["values"], r["seconds"], flush=True)
    st = load_cached_state(pathlib.Path(args.cache) / f"{tag}_{args.omegas[-1]}.json")
    data["quadrature_check"] = run_one(st, args.check_n)
    out.write_text(json.dumps(data, indent=1))
    print("check", data["quadrature_check"]["values"], flush=True)


if __name__ == "__main__":
    main()
