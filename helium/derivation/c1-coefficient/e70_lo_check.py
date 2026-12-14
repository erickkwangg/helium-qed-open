"""H2 run 5: a second code path for three of e70_lo_quadrature.py's values (estimates).

Run 4's (r1, r2, r12) quadrature (oo_t3_3p.integrate: graded Gauss-Legendre panels, r12 innermost at fixed
r1, r2) applied to the m-averaged leading-order densities, written here directly:
  2^3S: rho = [e^(-r1) (1 - r2/2) e^(-r2/2) - (1 - r1/2) e^(-r1/2) e^(-r2)]^2
  2^3P: rho = [r1^2 A^2 + r2^2 B^2 - 2 r1 r2 cos12 A B]/3,  A = e^(-r1/2 - r2), B = e^(-r2/2 - r1)
(sum over m of |r1_m A - r2_m B|^2, divided by 3). Unnormalized: every value is divided by the norm.
Only kernels that are absolutely integrable are checked: Q9 = 1/r^3, Q59 = 1/(r1 r^3) and
Qt58 = (r1.r)/(r1^3 r^3)(ln r + gamma), with Q18 = (r1.r)/(r1^3 r^3) as a control against run 1's exact
value. (Q62, Q63 need C4a's angles-first rule around r1 = 0, and the gradient and counterterm operators need
H3's machinery, so they are not checked here.)
Run: python e70_lo_check.py   (about 1 minute; nodes 16, 24, 32)
"""

import pathlib
import re
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import oo_t3_3p as oo  # noqa: E402

GAMMA = 0.57721566490153286061
NODES = (16, 24, 32)
Q18_EXACT = {"S": 1.6729294061271327e-03, "P": 1.0743843747066750e-02}  # run 1 (check_lo_numeric_output.txt)


def rho(st):
    if st == "S":
        def f(a, b, c, s):
            return (np.exp(-a) * (1 - b / 2) * np.exp(-b / 2) - (1 - a / 2) * np.exp(-a / 2) * np.exp(-b)) ** 2
    else:
        def f(a, b, c, s):
            A, B = np.exp(-a / 2 - b), np.exp(-b / 2 - a)
            return (a * a * A * A + b * b * B * B - 2 * a * b * c * A * B) / 3
    return f


def kernels(st):
    d = rho(st)

    def r12(a, b, c):
        return np.sqrt(np.clip(a * a + b * b - 2 * a * b * c, 1e-300, None))

    def dot(a, b, c):  # r1 . (r1 - r2)
        return a * a - a * b * c

    return {
        "norm": d,
        "Q9": lambda a, b, c, s: d(a, b, c, s) / r12(a, b, c) ** 3,
        "Q59": lambda a, b, c, s: d(a, b, c, s) / (a * r12(a, b, c) ** 3),
        "Q18": lambda a, b, c, s: d(a, b, c, s) * dot(a, b, c) / (a**3 * r12(a, b, c) ** 3),
        "Qt58": lambda a, b, c, s: d(a, b, c, s) * dot(a, b, c) / (a**3 * r12(a, b, c) ** 3)
        * (np.log(r12(a, b, c)) + GAMMA),
    }


def committed():
    txt = (HERE / "e70_lo_quadrature_output.txt").read_text()
    out = {}
    for st, label in (("S", "2\\^3S"), ("P", "2\\^3P")):
        for name in ("Q9", "Q59", "Qt58"):
            out[(st, name)] = float(re.search(rf"{label} {name}\s+=\s+(\S+)", txt).group(1))
    return out


def main():
    print("H2 run 5: Q9, Q59, Qt58 at leading order by run 4's quadrature (a second code path; estimates).")
    ref = committed()
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        ks = kernels(st)
        vals = {}
        for nodes in NODES:
            norm = oo.integrate(ks["norm"], nodes, oo.EDGES)
            vals[nodes] = {k: oo.integrate(f, nodes, oo.EDGES) / norm for k, f in ks.items() if k != "norm"}
        top = NODES[-1]
        q18 = vals[top]["Q18"]
        print(f"  {label} control Q18 = {q18:.13e} (run 1 exact {Q18_EXACT[st]:.13e}; diff {q18 - Q18_EXACT[st]:.1e})")
        for k in ("Q9", "Q59", "Qt58"):
            seq = ", ".join(f"{vals[n][k] - ref[(st, k)]:+.1e}" for n in NODES)
            print(f"  {label} {k:5s} = {vals[top][k]:.13e}; e70_lo_quadrature {ref[(st, k)]:.13e}; "
                  f"this minus that at nodes {NODES}: {seq}")


if __name__ == "__main__":
    main()
