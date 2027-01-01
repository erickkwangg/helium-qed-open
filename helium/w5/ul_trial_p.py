#!/usr/bin/env python3
"""Task W5, run 89: a trial of stage D13's log term U_L in the Q_B electron-electron u of PT1's transformed sum, on
the 3D^o (Q_B) row of 2^3P (a tool for scratch trials; every number from it is an **estimate**, and no rule uses
it).

    python helium/w5/ul_trial_p.py trial --omega 4 --omega-d 3 --n 6 --out FILE.json            # with U_L
    python helium/w5/ul_trial_p.py trial --omega 4 --omega-d 3 --n 6 --coef 0 --out FILE.json   # without (PT1's u)

Why (NOTES 96d, 97e). In PD1's 3D^o (Q_B) rows and PT1's and PT10's 3P^o (Q_B) rows only the electron-electron unit
form T(E, E) still converges slowly in the basis. Stage D13 (d13_ee_residual.py, exact) found that PT1's u_E =
(w/(2r)) [r x (grad1 - grad2) Psi^i]^j leaves a 1/r term -(1/2)[n x A^{i.}]^j / r in f - (H - E) u where the
electrons meet (l = 1 in the direction n; r Y_1 is harmonic, so G maps it to an r ln r term), and that adding

    U_L = (w/12) ln(r/(1 + r)) [r x (grad1 - grad2) Psi^i]^j

to u_E removes it. D13 also found a term of the same kind at each nucleus, where the sums converge fast, so only a
trial can tell whether U_L speeds up T(E, E). This file is that trial's tool. It does not change any committed
tool: it runs run 87's D^o tool (do_transformed_p.row, unchanged) with two of PT1's functions, which that tool looks
up at call time (pt.scalars and pt.terms), replaced while the row runs and restored after:

  - pt.scalars gains one scalar, "w/2r+L" = w/(2r) + coef (w) ln(r/(1 + r)), with its gradient in (r1, r2):
    grad[w ln(r/(1+r))] = ln(r/(1+r)) grad w + w (r1 - r2, r2 - r1)/(r^2 (1 + r)), grad w = w (2 x1/r1^2 -
    4 x1/s, 2 x2/r2^2 - 4 x2/s), s = r1^2 + r2^2 (PT1's own w and its gradient's first two terms);
  - pt.terms gives family B's electron-electron unit of u the term (r, grad1 - grad2, "w/2r+L") in place of
    (r, grad1 - grad2, "w/2r"). Family C (1D^o) keeps u_E = 0, and the nuclear units and the sources are PT1's.

coef = 1/12 is D13's (the default); coef = 0 gives PT1's u exactly (tests/test_w5_ul_trial.py checks that the row
is then the unchanged tool's, bit for bit). U_L is bounded (r ln r where the electrons meet, w ~ r_a^2 at a
nucleus) and decays (ln(r/(1 + r)) ~ -1/r), and its gradient is square integrable (ln r at worst), so PT1's weak
form holds; the tool's check C (s_g by the Laplacian and the kinetic routes) tests the gradient, and check D is
independent of u. Built-in checks and normalization are run 87's tool's (do_transformed_p.py's docstring).

Not blind: run 87's trials, PD1's rows and D13's output were known. No published number is used or compared here.
"""

import argparse
import contextlib
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import do_transformed_p as do  # noqa: E402
import pt_transformed_p as pt  # noqa: E402

COEF = 1.0 / 12.0  # D13's coefficient of U_L
SCALAR = "w/2r+L"
_SCALARS, _TERMS = pt.scalars, pt.terms  # PT1's functions, as committed


def scalars_ul(a1, a2, a, x1, x2, xr, coef=COEF):
    """PT1's scalars and their gradients, with "w/2r+L" = w/(2r) + coef w ln(r/(1 + r)) added."""
    out = _SCALARS(a1, a2, a, x1, x2, xr)
    c0, g0 = out["w/2r"]
    s2 = a1**2 + a2**2
    w = 4 * a1**2 * a2**2 / s2**2
    lg = np.log(a / (1 + a))
    gw = w[:, None] * np.hstack([2 * x1 / a1[:, None] ** 2 - 4 * x1 / s2[:, None],
                                 2 * x2 / a2[:, None] ** 2 - 4 * x2 / s2[:, None]])
    glg = np.hstack([xr, -xr]) / (a**2 * (1 + a))[:, None]
    out[SCALAR] = (c0 + coef * w * lg, g0 + coef * (lg[:, None] * gw + w[:, None] * glg))
    return out


def terms_ul(fam, which):
    """PT1's terms, with family B's electron-electron unit of u on the scalar "w/2r+L"."""
    out = _TERMS(fam, which)
    if which == "u" and fam == "B":
        assert out["E"] == [("r", "g12", "w/2r", 1.0)], out["E"]
        out["E"] = [("r", "g12", SCALAR, 1.0)]
    return out


@contextlib.contextmanager
def installed(coef=COEF):
    """pt.scalars and pt.terms replaced by the U_L versions while the block runs; PT1's restored after."""
    pt.scalars = lambda a1, a2, a, x1, x2, xr: scalars_ul(a1, a2, a, x1, x2, xr, coef=coef)
    pt.terms = terms_ul
    try:
        yield
    finally:
        pt.scalars, pt.terms = _SCALARS, _TERMS


def row(omega, omega_d, n=6, coef=COEF, **kw):
    """Run 87's row with U_L in family B's u_E (coef 0: PT1's u)."""
    with installed(coef):
        out = do.row(omega, omega_d, n=n, **kw)
    out["variant"] = {"U_L": coef != 0, "coef": coef, "tool": "ul_trial_p.py on do_transformed_p.row"}
    return out


def row_po(omega, n=8, coef=COEF, **kw):
    """Run 90: PT1's own row (pt.row, unchanged: the 3P^o (Q_B) and 1P^o (Q_C) rows, intermediate states in the
    state's own basis) with U_L in family B's u_E (coef 0: PT1's u). pt.row's quadrature looks up pt.scalars and
    pt.terms (through pt.fields) at call time, as run 87's tool does, and forms s_g by the weak form from u's values
    and gradients only, so installed() applies unchanged. Only variant 'full' of family B uses u_E; variant
    'nuclear' and family C (1P^o) must come out as without U_L."""
    with installed(coef):
        out = pt.row(omega, n=n, **kw)
    out["variant"] = {"U_L": coef != 0, "coef": coef, "tool": "ul_trial_p.py on pt_transformed_p.row"}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=4)
    t.add_argument("--omega-d", type=int, default=3)
    t.add_argument("--n", type=int, default=6)
    t.add_argument("--coef", type=float, default=COEF)
    t.add_argument("--out")
    tp = sub.add_parser("trial-po", help="run 90: PT1's 3P^o and 1P^o rows (pt.row) with U_L")
    tp.add_argument("--omega", type=int, default=4)
    tp.add_argument("--n", type=int, default=8)
    tp.add_argument("--coef", type=float, default=COEF)
    tp.add_argument("--out")
    args = ap.parse_args(argv)
    if args.cmd == "trial-po":
        out = row_po(args.omega, n=args.n, coef=args.coef)
    else:
        out = row(args.omega, args.omega_d, n=args.n, coef=args.coef)
    text = json.dumps(out, indent=1, default=float) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
