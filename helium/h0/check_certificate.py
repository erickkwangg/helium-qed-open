"""Re-check the stored H-0 certificate from its file of rationals (task R1).

Reads certificate.json (written by certify.py), rebuilds the exact overlap,
kinetic, nuclear-attraction and electron-repulsion matrices of the stored
functions with the exact integrals of task S7 (helium/wavefunctions), evaluates
the Rayleigh quotient of the stored coefficient vector at the stored Z* in exact
rational arithmetic, and checks

    0 < Z* < 9111/10000   (the contract value is fixed here, not read from the file),
    <ψ|ψ> > 0,
    margin = −Z*²/2 − R(Z*) > 0.

It also checks the inputs (non-negative integer powers, positive rational
exponents, exact rational coefficients) and, if present, that the exact margin
equals the one stored in certificate_margin_exact.txt.

This uses the same integral code as the search (S7–S9), so it re-checks the
arithmetic and the stored file, not the integral formulas; an independent
integral code is the job of the blind checker task R1c.

Usage:
    python helium/h0/check_certificate.py [certificate.json]
Exit status 0 if the certificate holds.
"""

import json
import pathlib
import sys
import time
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wavefunctions"))

import flint  # noqa: E402

from integrals import to_fmpq  # noqa: E402
from rayleigh import build_components, rayleigh_quotient  # noqa: E402
from solver import Primitive  # noqa: E402

__all__ = ["CONTRACT", "load", "check"]

CONTRACT = Fraction(9111, 10000)  # PREREGISTRATION.md section 2, H-0


def load(path=HERE / "certificate.json"):
    path = pathlib.Path(path)
    data = json.loads(path.read_text())
    margin_file = path.parent / data.get("margin_exact_file", "")
    margin_text = margin_file.read_text().strip() if data.get("margin_exact_file") and margin_file.exists() else None
    return data, margin_text


def _rational(text, what):
    if not isinstance(text, str):
        raise ValueError(f"{what} must be a string holding an exact rational, not {type(text).__name__}")
    return Fraction(text)  # exact for 'p/q', integers and decimal strings


def check(data, margin_text=None, comps=None):
    """Exact re-check. Returns a dict; raises ValueError on malformed input.

    `comps` may pass matrices already built for the same functions (used by the
    tests to re-check altered coefficients or charges quickly).
    """
    z_star = _rational(data["Z_star"], "Z_star")
    functions = []
    for k, entry in enumerate(data["functions"]):
        a, b, c, alpha, beta = entry
        if not all(isinstance(p, int) and not isinstance(p, bool) and p >= 0 for p in (a, b, c)):
            raise ValueError(f"function {k}: powers must be non-negative integers")
        alpha, beta = _rational(alpha, "alpha"), _rational(beta, "beta")
        if alpha <= 0 or beta <= 0:
            raise ValueError(f"function {k}: exponents must be positive")
        functions.append(Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta)))
    coefficients = [_rational(c, "coefficient") for c in data["coefficients"]]
    if len(coefficients) != len(functions):
        raise ValueError("number of coefficients differs from number of functions")

    start = time.perf_counter()
    if comps is None:
        comps = build_components(functions, triplet=False)
    t_matrices = time.perf_counter() - start
    start = time.perf_counter()
    R = rayleigh_quotient(comps, coefficients)  # raises if <ψ|ψ> = 0
    zq = to_fmpq(z_star)
    quotient = R.at(zq)
    threshold = -zq * zq / 2
    margin = threshold - quotient
    t_quotient = time.perf_counter() - start

    result = {
        "Z_star": z_star,
        "n_functions": len(functions),
        "norm_positive": bool(R.s > 0),
        "charge_below_contract": bool(0 < z_star < CONTRACT),
        "margin": margin,
        "margin_positive": bool(margin > 0),
        "quotient": quotient,
        "threshold": threshold,
        "components": R,
        "matrices": comps,
        "timings_s": {"exact_matrices": t_matrices, "exact_quotient": t_quotient},
    }
    if margin_text is not None:
        result["margin_matches_file"] = bool(to_fmpq(Fraction(margin_text)) == margin)
    result["passed"] = (result["norm_positive"] and result["charge_below_contract"] and result["margin_positive"]
                        and result.get("margin_matches_file", True))
    return result


def main():
    path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "certificate.json"
    data, margin_text = load(path)
    result = check(data, margin_text)
    old = flint.ctx.prec
    flint.ctx.prec = 200
    try:
        margin = flint.arb(result["margin"])
        quotient = flint.arb(result["quotient"])
        threshold = flint.arb(result["threshold"])
    finally:
        flint.ctx.prec = old
    print(f"certificate: {path}")
    print(f"functions: {result['n_functions']}")
    print(f"Z* = {result['Z_star']} = {float(result['Z_star']):.9f}; below 9111/10000: {result['charge_below_contract']}")
    print(f"R(Z*)     = {quotient.str(30, radius=False)}")
    print(f"-Z*^2/2   = {threshold.str(30, radius=False)}")
    print(f"margin    = {margin.str(15, radius=False)} (exact rational, positive: {result['margin_positive']})")
    if "margin_matches_file" in result:
        print(f"exact margin equals the stored one: {result['margin_matches_file']}")
    print(f"timings: exact matrices {result['timings_s']['exact_matrices']:.1f} s, "
          f"exact quotient {result['timings_s']['exact_quotient']:.2f} s")
    print("CERTIFICATE HOLDS" if result["passed"] else "CERTIFICATE FAILS")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
