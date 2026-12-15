#!/usr/bin/env python3
"""Task R3 (W2), run 4: how well the spectator powers of the rungs can hold the spectator function
of the S state (estimates; a diagnostic of the basis, NOT a result).

    python helium/w2/spectator_function.py            # prints and writes spectator_function_output.txt

When electron 1 sits at the nucleus, the other electron of the 2^3S state is in
    g0(r) = psi(r1 = 0, r2 = r, r12 = r)
          = sum_f x_f [ delta(a_f, 0) r^(b_f + c_f) exp(-beta_f r) - delta(b_f, 0) r^(a_f + c_f) exp(-alpha_f r) ]
for psi = sum_f x_f [phi_f(r1, r2) - phi_f(r2, r1)], phi_f = r1^a r2^b r12^c exp(-alpha r1 - beta r2).
With the exponent pairs (5/2, 4/5) and (4, 4) of the S basis, g0 is a sum of three exponentials
(4/5, 5/2, 4) times polynomials of degree up to Omega_S.

A product rung of run_bethe_log.py carries the spectator functions r^b exp(-beta r), b <= B, with
beta = 4/5, 5/2, 4. This script computes the part of g0 that they cannot hold,
    eps(B) = min || g0 - sum c_(b, beta) r^b exp(-beta r) ||^2 / || g0 ||^2 ,   || u ||^2 = int u^2 r^2 dr,
that is the fraction of the density at the nucleus, <delta^3(r1)>, whose spectator part is outside
the rungs (NOTES.md section 10d). Radial integrals are closed forms; the least-squares problem is
solved in mpmath at 100 digits (the Gram matrices are badly conditioned).
"""
import pathlib
import sys
from fractions import Fraction

import mpmath

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import run_bethe_log as rb  # noqa: E402

S_SETS = [(Fraction(5, 2), Fraction(4, 5)), (4, 4)]
SPECTATORS = (Fraction(4, 5), Fraction(5, 2), Fraction(4))


def g0_terms(basis, x):
    """{(power, exponent): coefficient} of g0 (mpmath numbers; exponent a Fraction)."""
    out = {}
    for f, v in zip(basis, x):
        v = mpmath.mpf(v.str(60, radius=False))
        al, be = Fraction(int(f.alpha.p), int(f.alpha.q)), Fraction(int(f.beta.p), int(f.beta.q))
        if f.a == 0:
            out[(f.b + f.c, be)] = out.get((f.b + f.c, be), 0) + v
        if f.b == 0:
            out[(f.a + f.c, al)] = out.get((f.a + f.c, al), 0) - v
    return out


def radial(n, gamma):
    """int_0^inf r^n exp(-gamma r) r^2 dr."""
    return mpmath.factorial(n + 2) / mpmath.mpf(gamma.numerator) ** (n + 3) * mpmath.mpf(gamma.denominator) ** (n + 3)


def missing_fraction(terms, B):
    """eps(B): the relative squared distance of g0 from span{r^b exp(-beta r), b <= B}."""
    funcs = [(b, beta) for beta in SPECTATORS for b in range(B + 1)]
    norm = sum(c1 * c2 * radial(n1 + n2, g1 + g2) for (n1, g1), c1 in terms.items() for (n2, g2), c2 in terms.items())
    G = mpmath.matrix(len(funcs), len(funcs))
    t = mpmath.matrix(len(funcs), 1)
    for i, (b1, be1) in enumerate(funcs):
        for j, (b2, be2) in enumerate(funcs):
            G[i, j] = radial(b1 + b2, be1 + be2)
        t[i] = sum(c * radial(b1 + n, be1 + g) for (n, g), c in terms.items())
    c = mpmath.lu_solve(G, t)
    return (norm - sum(c[i] * t[i] for i in range(len(funcs)))) / norm


def _fmt(e):
    """Three digits; rounding noise of the 100-digit solve (b <= degree holds g0 exactly) prints as 0."""
    return "0" if abs(e) < mpmath.mpf(10) ** -60 else mpmath.nstr(e, 3)


def table(omegas=(8, 12), prec=320):
    mpmath.mp.dps = 100
    lines = ["Helium 2^3S: the part of the spectator function g0(r) = psi(0, r, r) that the spectator powers",
             "r^b exp(-beta r), b <= B, beta = 4/5, 5/2, 4, of a rung cannot hold (estimates; a diagnostic of",
             "the basis, NOT a result). eps(B) is the missing fraction of || g0 ||^2 = <delta^3(r1)> (unnormalized).",
             "Omega_S  degree of g0   " + "  ".join(f"B = {B:<6d}" for B in range(0, 9))]
    rows = {}
    for omega in omegas:
        basis, xs, s, energy = rb.solve_s_state(S_SETS, omega, 2, True, Fraction(-2175, 1000), prec)
        terms = g0_terms(basis, xs)
        assert {g for _, g in terms} <= set(SPECTATORS)
        degree = max(n for n, _ in terms)
        rows[omega] = {"degree": degree, "eps": [missing_fraction(terms, B) for B in range(0, degree + 1)]}
        lines.append(f"{omega:7d}  {degree:12d}   " + "  ".join(f"{_fmt(e):10s}" for e in rows[omega]["eps"][:9]))
        if degree > 8:
            lines.append("         B = 9 ... " + str(degree) + ":   " + "  ".join(_fmt(e) for e in rows[omega]["eps"][9:]))
    return rows, "\n".join(lines) + "\n"


def main():
    _, text = table()
    print(text, end="")
    (HERE / "spectator_function_output.txt").write_text(text)


if __name__ == "__main__":
    main()
