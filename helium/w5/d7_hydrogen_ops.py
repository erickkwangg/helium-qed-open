"""W5 stage D7, part 2a: hydrogenic nS expectation values of the alpha^7 m first-order operators, exact.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D7; section 16e item 2).
PYP21r fixes E_SE's electron-nucleus delta coefficient, and checks E_VP, by the one-electron limit
of its helium formulas. Besides S_HR (part 1) that limit needs the hydrogenic values of the
first-order operators. This script derives them for the nS states n = 1..5 of a hydrogen-like ion
with nuclear charge Z, in exact arithmetic, without using a printed value:

  - Z^2/r^4 and Z^3/r^3, singular, taken in the sense of distributions with a cutoff a -> 0:
        <1/r^3> = lim [ int_a^oo dr f(r)/r   + f(0) (gamma + ln a) ],
        <1/r^4> = lim [ int_a^oo dr f(r)/r^2 - f(0)/a + f'(0) (gamma + ln a) ],
    f(r) = int dOmega |phi(r)|^2 = R_n0(r)^2. (These are the usual cutoff definitions; they are the
    ones PYP21r's Appendix app:singular states, which compare_d7b.py checks. The counterterms are the
    only ones that make the limit finite and leave no 1/a or ln a; the constant gamma is the
    convention.) The limits are taken in closed form: f = e^(-beta r) sum_k c_k r^k, and
    int_a^oo r^m e^(-beta r) dr is expanded at small a (m = -1: -gamma - ln(beta a); m = -2:
    1/a - beta + beta (gamma + ln(beta a))); a numerical check at small a with mpmath follows.
  - Z^2/r^2, p (Z^2/r^2) p = Z^2 int dr R'(r)^2, and pi Z delta^3(r) = Z R(0)^2/4 (regular).
  - p pi Z delta^d(r) p in d = 3 - 2 eps: near r = 0 the d-dimensional Coulomb potential goes as
    r^(-1+2 eps), so the radial equation gives phi'(r) ~ r^(2 eps) -> 0; the expectation value is 0
    in dimensional regularization (shown symbolically below).
  - E_0 and E^(4) (the Dirac alpha^2 term) for completeness, as in part 1.

Output: helium/w5/d7_hydrogen_ops_output.txt and d7_hydrogen_ops.json (exact strings, Z symbolic).
Run:  python helium/w5/d7_hydrogen_ops.py   (under a minute)

This script compares nothing with a printed formula; compare_d7b.py does that, after this output is
pushed.
"""

import json
import sys
import time
from pathlib import Path

import mpmath as mp
import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = Path(__file__).resolve().parent

Z = sp.Symbol("Z", positive=True)
r = sp.Symbol("r", positive=True)
NS = (1, 2, 3, 4, 5)


def radial_parts(n):
    """f(r) = R_n0(r)^2 = e^(-beta r) * sum_k c_k r^k; returns (beta, {k: c_k}, R)."""
    R = R_nl(n, 0, r, Z)
    beta = 2 * Z / n
    poly = sp.expand(sp.simplify(R ** 2 * sp.exp(beta * r)))
    P = sp.Poly(poly, r)
    coeffs = {m[0]: c for m, c in zip(P.monoms(), P.coeffs())}
    return beta, coeffs, R


def inv_r3(n):
    """<1/r^3> by the cutoff definition, closed form: -c0 ln(beta) + sum_{k>=1} c_k (k-1)!/beta^k."""
    beta, c, _ = radial_parts(n)
    val = -c.get(0, 0) * sp.log(beta)
    val += sum(ck * sp.factorial(k - 1) / beta ** k for k, ck in c.items() if k >= 1)
    return sp.simplify(val)


def inv_r4(n):
    """<1/r^4> by the cutoff definition: -c0 beta + (c0 beta - c1) ln(beta) + sum_{k>=2} c_k (k-2)!/beta^(k-1)."""
    beta, c, _ = radial_parts(n)
    c0, c1 = c.get(0, 0), c.get(1, 0)
    val = -c0 * beta + (c0 * beta - c1) * sp.log(beta)
    val += sum(ck * sp.factorial(k - 2) / beta ** (k - 1) for k, ck in c.items() if k >= 2)
    return sp.simplify(val)


def numeric_check(n, Zval=2, a=mp.mpf("1e-25")):
    """The two limits at a small cutoff, numerically (mpmath, 60 digits), against the closed forms."""
    mp.mp.dps = 60
    R = sp.lambdify(r, R_nl(n, 0, r, Zval), "mpmath")
    f = lambda x: R(x) ** 2
    fp = lambda x: mp.diff(f, x)
    f0 = f(mp.mpf(0))
    f1 = fp(mp.mpf(0))
    pts = [a, mp.mpf("1e-20"), mp.mpf("1e-15"), mp.mpf("1e-10"), mp.mpf("1e-5"), mp.mpf("0.1"), 1, 10, 40, mp.inf]
    I3 = mp.quad(lambda x: f(x) / x, pts) + f0 * (mp.euler + mp.log(a))
    I4 = mp.quad(lambda x: f(x) / x ** 2, pts) - f0 / a + f1 * (mp.euler + mp.log(a))
    c3 = sp.N(inv_r3(n).subs(Z, Zval), 50)
    c4 = sp.N(inv_r4(n).subs(Z, Zval), 50)
    return float(abs(I3 - mp.mpf(str(c3)))), float(abs(I4 - mp.mpf(str(c4))))


def regular_values(n):
    _, _, R = radial_parts(n)
    r2 = sp.integrate(sp.expand(R ** 2), (r, 0, sp.oo))                # <1/r^2> = int R^2 dr
    pr2p = sp.integrate(sp.expand(sp.diff(R, r) ** 2), (r, 0, sp.oo))   # <p (1/r^2) p> = int R'^2 dr (S state)
    delta = sp.limit(R, r, 0) ** 2 / (4 * sp.pi)                        # |phi(0)|^2
    norm = sp.integrate(sp.expand(R ** 2 * r ** 2), (r, 0, sp.oo))
    return sp.simplify(r2), sp.simplify(pr2p), sp.simplify(delta), sp.simplify(norm)


def ddim_pdeltap():
    """phi'(r) near r = 0 in d = 3 - 2 eps with V = -Z c r^(-1+2 eps): r^(d-1) phi' = int_0^r 2 V phi(0) s^(d-1) ds."""
    eps, s, c, phi0 = sp.symbols("epsilon s c phi0", positive=True)
    d = 3 - 2 * eps
    rhs = sp.integrate(2 * (-Z * c * s ** (-1 + 2 * eps)) * phi0 * s ** (d - 1), (s, 0, r))
    dphi = sp.simplify(rhs / r ** (d - 1))
    return dphi


def main():
    t0 = time.time()
    lines = []

    def log(x=""):
        print(x)
        lines.append(x)

    log("W5 stage D7 part 2a: hydrogenic nS expectation values of the first-order operators (exact, Z symbolic)")
    log("No printed value is used. Cutoff definitions of <1/r^3> and <1/r^4> as in the docstring.")
    log("")
    res = {"states": {}, "definitions": {
        "1/r^3": "lim_{a->0} [int_a^oo dr f/r + f(0)(gamma + ln a)], f = int dOmega |phi|^2",
        "1/r^4": "lim_{a->0} [int_a^oo dr f/r^2 - f(0)/a + f'(0)(gamma + ln a)]"}}
    for n in NS:
        E0 = -Z ** 2 / (2 * n ** 2)
        E4 = Z ** 4 * (sp.Rational(3, 8) / n ** 4 - sp.Rational(1, 2) / n ** 3)   # Dirac alpha^2 term (part 1 checks it)
        z2r4 = sp.expand(sp.expand_log(Z ** 2 * inv_r4(n), force=True))
        z3r3 = sp.expand(sp.expand_log(Z ** 3 * inv_r3(n), force=True))
        r2, pr2p, delta, norm = regular_values(n)
        e3, e4 = numeric_check(n)
        assert sp.simplify(norm - 1) == 0
        row = {
            "Z^2/r^4": str(z2r4),
            "Z^3/r^3": str(z3r3),
            "Z^2/r^2": str(sp.simplify(Z ** 2 * r2)),
            "p Z^2/r^2 p": str(sp.simplify(Z ** 2 * pr2p)),
            "pi Z delta^3(r)": str(sp.simplify(sp.pi * Z * delta)),
            "E0": str(E0),
            "E4": str(E4),
            "numeric_check_abs_diff (Z=2, a=1e-25)": {"1/r^3": f"{e3:.1e}", "1/r^4": f"{e4:.1e}"},
        }
        res["states"][f"{n}s"] = row
        log(f"{n}s:")
        for k in ("Z^2/r^4", "Z^3/r^3", "Z^2/r^2", "p Z^2/r^2 p", "pi Z delta^3(r)"):
            log(f"   <{k}> = {row[k]}")
        log(f"   numerical check of the two limits at a = 1e-25 (Z = 2): |diff| = {e3:.1e} (1/r^3), {e4:.1e} (1/r^4)")
        assert e3 < 1e-20 and e4 < 1e-20
    dphi = ddim_pdeltap()
    log("")
    log(f"d = 3 - 2 eps near r = 0: phi'(r) = {dphi}  (-> 0 as r -> 0 for eps > 0), so <p pi Z delta^d(r) p> = 0")
    res["p pi Z delta^d(r) p"] = "0 (dimensional regularization: phi'(r) ~ r^(2 eps) at r -> 0)"
    res["dphi_near_origin"] = str(dphi)
    log("")
    log(f"runtime {time.time() - t0:.1f} s")
    (HERE / "d7_hydrogen_ops.json").write_text(json.dumps(res, indent=2) + "\n")
    (HERE / "d7_hydrogen_ops_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
