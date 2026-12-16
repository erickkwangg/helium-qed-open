#!/usr/bin/env python3
"""Task R3 (W2), run 10: how much do the expectation values of the three-term E'_A sum depend on the
last bit of the wave function's coefficients? (a diagnostic of the row of Omega = 14; estimates)

    python helium/w2/ea_prime_third_coefficients.py OUT.json OMEGA [OMEGA ...]

Why. psi and everything formed from it at the quadrature points (its derivatives, U3, g3 = (H - E) U3,
H'_A psi) are evaluated in double precision from the coefficients x_f rounded to double
(`TripletState.float_coefficients`, `ea_pointwise.PointwiseState`). Run 9 argued that this is harmless
for the SOLVE, because an error in a function of the point is the same for every basis function
(NOTES.md 14a, 15a). It did not ask what the rounding does to the expectation values themselves. In the
row of Omega = 14 (run 10) the checks that are zero for an eigenfunction got fifty to almost four
hundred times worse than at Omega = 12, and the expectation part moved by -2.0e-6 (NOTES.md 16b).

What. The expectation values alone (`vectors_regularized_ld(third=True, with_basis=False)`, log_rule
at order 6, where a sum over the points takes about a minute) for the state as the production code
sees it, and for the same state with EVERY coefficient moved to the neighbouring double, up or down
at random (numpy.nextafter; two draws, fixed seed). That is a relative change of 1.1e-16 to 2.2e-16
per coefficient, two to four times the rounding the production code commits when it converts the
coefficients to double. The quadrature error of order 6 is the same in all three evaluations and
drops out of the changes. Nothing is solved.

Reported per Omega: the largest |coefficient|, and for each draw the change of the expectation part
-2 (Q_f + X_f3) + Q_g + X_g3, of its four pieces, and of the checks <psi|g3> and
<Q psi|H'_A psi> (at the points) - (by parts).
"""
import json
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import ea_prime as ea  # noqa: E402
from states import solve_state  # noqa: E402

ORDER = 6


class Moved:
    """The state `st` with other coefficients (a list of floats); everything else is st's own."""

    def __init__(self, st, x):
        self._st = st
        self.x = [flint.arb(float(v)) for v in x]

    def __getattr__(self, name):
        return getattr(self._st, name)

    def float_coefficients(self):
        out = {}
        for c, f in zip(self.x, self._st.basis):
            d = out.setdefault((f.alpha, f.beta), {})
            d[(f.a, f.b, f.c)] = d.get((f.a, f.b, f.c), 0.0) + float(c.mid())
        return out


def pieces(state, s, chunk=3000):
    """The expectation part and its pieces, by the lines of `ea_prime.ea_prime_third(psi_only=True)`."""
    _, _, _, sums = ea.vectors_regularized_ld(state, state.energy.mid(), n=ORDER, rule="log", chunk=chunk, mu=ea.MU_EE,
                                              third=True, with_basis=False)
    qbar, hr, psi_g = sums["q"] / s, sums["f"] / s, sums["g"] / s
    qf = sums["qf"] / s - qbar * hr
    qg = sums["qg"] / s - qbar * psi_g
    tp = ea.third_term_parts(sums, s, qbar, psi_g)
    return {"expectation_part": -2 * (qf + tp["X_f3"]) + qg + tp["X_g3"], "Q_f": qf, "Q_g": qg, "X_f3": tp["X_f3"],
            "X_g3": tp["X_g3"], "psi_g3": tp["third"]["psi_g3"], "norm_ratio": sums["norm"] / s,
            "Q_f_pointwise_minus_by_parts": tp["third"]["Q_f_pointwise_minus_by_parts"]}


def main():
    out, omegas = sys.argv[1], [int(a) for a in sys.argv[2:]]
    rows = []
    for omega in omegas:
        t0 = time.time()
        st = solve_state("2^3S", omega, prec=512)
        s = float(st.s.mid())
        x = np.array([float(v.mid()) for v in st.x])
        base = pieces(Moved(st, x), s)
        same = pieces(st, s)
        row = {"omega": omega, "N": len(st.basis), "quadrature_n": ORDER, "largest_coefficient": float(np.max(np.abs(x))),
               "base": base, "wrapper_minus_state": max(abs(base[k] - same[k]) for k in base), "draws": []}
        rng = np.random.default_rng(20261216)
        for _ in range(2):
            moved = np.nextafter(x, np.where(rng.random(x.size) < 0.5, np.inf, -np.inf))
            p = pieces(Moved(st, moved), s)
            row["draws"].append({k: p[k] - base[k] for k in base})
            print(omega, json.dumps(row["draws"][-1]), flush=True)
        row["seconds"] = round(time.time() - t0)
        rows.append(row)
        pathlib.Path(out).write_text(json.dumps({
            "label": "E'_A with three terms taken out, helium 2^3S: change of the expectation values (log_rule, order 6, no "
                     "solve) when every coefficient of the wave function is moved to the neighbouring double, up or down at "
                     "random; two draws (ea_prime_third_coefficients.py; diagnostic of run 10, estimates)",
            "rows": rows}, indent=1) + "\n")


if __name__ == "__main__":
    main()
