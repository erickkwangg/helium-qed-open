#!/usr/bin/env python3
"""Task R3 (W2): the first-order pieces of the m alpha^5 and m alpha^6 corrections of helium 2^3S
that need only <delta^3(r1)> and <1/r12^3> (infinite nuclear mass).

    python helium/w2/first_order.py --omegas 8 10 12 14 --out helium/w2/first_order_23S.json

For each basis size: Q1 = <4 pi delta^3(r1)> (exact reduction, arb; helium/wavefunctions/states.py)
and Q9 = <1/r12^3> (double-precision quadrature, helium/wavefunctions/quadrature.py). Then, with
w2_formulas.py (D = Q1/(2 pi)):
  E5 = c_const - c_log * ln k0     (m alpha^5; ln k0 is computed separately, run_bethe_log.py)
  E_R1, E_R2                       (m alpha^6 radiative terms)
each as the contribution to the ionization energy (helium minus He+(1s)), like the reference.
All values are **estimates**. Uncertainty u (PREREGISTRATION.md section 2): twice the change
between the two largest bases; for Q9 the change of the quadrature order is added.
"""

import argparse
import json
import pathlib
import sys
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import w2_formulas as fm  # noqa: E402
from quadrature import expectation_values  # noqa: E402
from states import solve_state  # noqa: E402

DIGITS = 30


def pieces(q1, q9):
    """Ionization-energy pieces from Q1 and Q9 (SymPy numbers at DIGITS digits), for Z = 2."""
    alpha = 1 / fm.ALPHA_INV
    d_he = q1 / (2 * sp.pi)
    d_ion = sp.Integer(2) ** 3 / sp.pi
    e5 = fm.e5_triplet().subs({fm.Z: 2, fm.alpha: alpha})
    c_log = -sp.diff(e5, fm.lnk0)                       # E5 = c_const - c_log ln k0
    c_const = (e5 + c_log * fm.lnk0).subs({fm.D: d_he, fm.R3: q9})
    out = {
        "D": d_he,
        "E5_const": c_const,
        "E5_log_coefficient": c_log.subs(fm.D, d_he),
        "E5_const_ion": (e5 + c_log * fm.lnk0).subs({fm.D: d_ion, fm.R3: 0}),
        "E5_log_coefficient_ion": c_log.subs(fm.D, d_ion),
        "E_R1": fm.er1_triplet().subs(fm.Z, 2).subs(fm.D, d_he - d_ion),
        "E_R2": fm.er2_triplet().subs(fm.Z, 2).subs(fm.D, d_he - d_ion),
    }
    return {k: sp.N(v, DIGITS) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omegas", type=int, nargs="+", default=[8, 10, 12, 14])
    ap.add_argument("--quadrature-n", type=int, default=14)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rows = []
    for omega in args.omegas:
        t = time.time()
        st = solve_state("2^3S", omega)
        q1 = sp.Float(st.Q1().str(DIGITS, radius=False), DIGITS)
        ev = expectation_values(st, n=args.quadrature_n)
        row = {"omega": omega, "N": len(st.basis), "E": st.energy.str(25, radius=False),
               "Q1": str(q1), "Q9": repr(ev["Q9"]),
               "norm_check": ev["norm_quadrature"] / ev["norm_exact"] - 1}
        if omega == args.omegas[-1]:
            ev2 = expectation_values(st, n=args.quadrature_n + 4)
            row["Q9_higher_order"] = repr(ev2["Q9"])
        row["pieces"] = {k: str(v) for k, v in pieces(q1, sp.Float(ev["Q9"], 17)).items()}
        row["seconds"] = round(time.time() - t, 1)
        rows.append(row)
        print(omega, row["N"], row["E"], row["Q1"], row["Q9"], row["seconds"], flush=True)
    last, prev = rows[-1], rows[-2]
    u = {}
    for key in ("Q1", "Q9"):
        u[key] = 2 * abs(sp.Float(last[key], DIGITS) - sp.Float(prev[key], DIGITS))
    u["Q9"] += abs(sp.Float(last["Q9_higher_order"], 17) - sp.Float(last["Q9"], 17))
    for key in last["pieces"]:
        u[key] = 2 * abs(sp.Float(last["pieces"][key], DIGITS) - sp.Float(prev["pieces"][key], DIGITS))
    u["E5_const"] += sp.Rational(7, 6) / sp.pi * abs(sp.Float(last["Q9_higher_order"], 17) - sp.Float(last["Q9"], 17))
    result = {"state": "2^3S", "label": "estimates; u = twice the change between the two largest bases",
              "constants": {"alpha_inv": str(sp.N(fm.ALPHA_INV, 15)), "rydberg_hz": str(sp.N(fm.RYDBERG_HZ, 17))},
              "runs": rows, "values": {k: last["pieces"][k] for k in last["pieces"]},
              "Q1": last["Q1"], "Q9": last["Q9"], "u": {k: str(sp.N(v, 3)) for k, v in u.items()}}
    pathlib.Path(args.out).write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({"values": result["values"], "u": result["u"]}, indent=1))


if __name__ == "__main__":
    main()
