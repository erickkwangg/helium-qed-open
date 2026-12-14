"""Certified upper bound on the critical nuclear charge of two-electron atoms (task R1, H-0).

The question (PREREGISTRATION.md section 2, H-0): is the critical nuclear charge
Z_c of two-electron atoms below 0.9111, by a certified bound?

This script finds a rational charge Z* and a rational trial function ψ (a
symmetrized Hylleraas expansion with rational exponents and rational
coefficients) such that the exact Rayleigh quotient satisfies

    R(Z*) = <ψ|H(Z*)|ψ> / <ψ|ψ>  <  −Z*²/2,

the bottom of the essential spectrum. The argument that this proves Z_c ≤ Z* is
in NOTES.md section 2. Only the last step is a proof, and it is done in exact
rational arithmetic: the search before it is ordinary high-precision floating
point and may be as rough as it likes, because the final inequality is checked
exactly for whatever vector the search produced.

Steps (every choice is fixed here, before the run):

1. Basis: the sets in BASIS, each (α, β, Ω) giving all r₁^a r₂^b r₁₂^c e^(−αr₁−βr₂)
   with a + b + c ≤ Ω (solver.hylleraas_set; singlet symmetrization).
2. Exact matrices T, V, W, S (rayleigh.build_components, task S9).
3. Charge used for the optimization: start at the contract value 0.9111 and
   iterate Z ← Z_low(ψ(Z)), where ψ(Z) is the lowest eigenvector of the basis at
   Z and Z_low(ψ) is the smallest charge at which ψ itself binds (the lower root
   of s Z² − 2 v Z + 2 (t + w) = 0). This converges to the basis's own critical
   charge. It does not use the published value of Z_c.
4. Rationalize ψ: each coefficient rounded to DIGITS_COEFF significant decimal
   digits (an exact rational).
5. Z* = Z_low of the rationalized ψ, rounded *up* to DECIMALS_Z decimals.
6. Exact check: margin = −Z*²/2 − R(Z*) > 0 and Z* < 9111/10000, in fmpq.

Usage:
    python helium/h0/certify.py           # writes certificate.json and certificate_margin_exact.txt
    python helium/h0/certify.py --small   # same pipeline on a small basis; prints only
"""

import argparse
import hashlib
import json
import math
import pathlib
import sys
import time
from fractions import Fraction

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "wavefunctions"))

import flint  # noqa: E402

from integrals import to_fmpq  # noqa: E402
from rayleigh import build_components, rayleigh_quotient  # noqa: E402
from solver import hylleraas_set, lowest_eigenvalue  # noqa: E402

__all__ = ["CONTRACT", "BASIS", "SMALL_BASIS", "primitives", "certify", "fmpq_str", "decimal_str"]

CONTRACT = Fraction(9111, 10000)  # PREREGISTRATION.md section 2, H-0

# (α, β, Ω). Inner exponent 19/20 with four outer length scales (1/2 to 1/30),
# plus two short-range symmetric sets for electron correlation near the nucleus.
# Chosen by the short exploration recorded in NOTES.md section 3.
BASIS = (
    ("19/20", "1/2", 6),
    ("19/20", "1/5", 6),
    ("19/20", "1/12", 6),
    ("19/20", "1/30", 5),
    ("2", "2", 5),
    ("5", "5", 3),
)

# One set with one outer length scale: enough to answer the preregistered
# question, used by the tests to run the whole pipeline quickly.
SMALL_BASIS = (("19/20", "3/10", 8),)

DIGITS_COEFF = 40  # significant decimal digits kept in each coefficient
DECIMALS_Z = 9  # Z* is Z_low rounded up to this many decimals
DECIMALS_ITER = 12  # charge used in the optimization, rounded to this many decimals
PREC = 384  # bits for the floating-point eigenproblem
MAX_ITER = 8


def primitives(basis_sets):
    """The unsymmetrized functions of the basis, in a fixed order."""
    functions = []
    for alpha, beta, omega in basis_sets:
        functions += hylleraas_set(omega, Fraction(alpha), Fraction(beta), triplet=False)
    return functions


def fmpq_str(q):
    """'p/q' string of an fmpq or Fraction."""
    q = to_fmpq(q)
    return f"{int(q.p)}/{int(q.q)}"


def decimal_str(q, digits=30):
    """A decimal string of an exact rational, correctly rounded to `digits` significant digits."""
    f = Fraction(int(to_fmpq(q).p), int(to_fmpq(q).q))
    if f == 0:
        return "0"
    sign = "-" if f < 0 else ""
    f = abs(f)
    exponent = math.floor(math.log10(f.numerator) - math.log10(f.denominator))
    # fix possible off-by-one of the floating log
    while Fraction(10) ** exponent > f:
        exponent -= 1
    while Fraction(10) ** (exponent + 1) <= f:
        exponent += 1
    scaled = f / Fraction(10) ** (exponent - digits + 1)
    mantissa = int(scaled + Fraction(1, 2))  # round half up
    if mantissa >= 10**digits:
        mantissa //= 10
        exponent += 1
    text = str(mantissa)
    return f"{sign}{text[0]}.{text[1:]}e{exponent}"


def _round_sig(value, digits):
    """Round an arb midpoint to `digits` significant decimal digits; return a Fraction (exact)."""
    text = value.mid().str(digits, radius=False, more=False)
    return Fraction(text)


def _round_decimals(value, decimals, up):
    """Fraction(value) rounded to `decimals` decimals, up (ceiling) or to nearest."""
    scale = 10**decimals
    scaled = value * scale
    integer = math.ceil(scaled) if up else math.floor(scaled + Fraction(1, 2))
    return Fraction(integer, scale)


def _z_low(t, v, w, s):
    """Lower root of s Z² − 2 v Z + 2 (t + w) = 0 (arb). Below it, the trial function does not bind."""
    a = v / s
    disc = a * a - 2 * (t + w) / s
    return a - disc.sqrt()


def _forms_arb(comps, x):
    xt = x.transpose()

    def form(M):
        return (xt * flint.arb_mat(M) * x)[0, 0]

    return form(comps.T), form(comps.V), form(comps.W), form(comps.S)


def _lowest(comps, Z, shift_below):
    """Lowest eigenpair at charge Z by inverse iteration (two passes: rough shift, then close shift)."""
    H = comps.hamiltonian(Z)
    threshold = -to_fmpq(Z) ** 2 / 2
    energy, x = lowest_eigenvalue(H, comps.S, threshold - to_fmpq(shift_below), prec=PREC, tol=1e-60, max_iter=80)
    close = _round_sig(energy, 30) - Fraction(1, 10**14)
    energy, x = lowest_eigenvalue(H, comps.S, close, prec=PREC, tol=1e-80, max_iter=40)
    return energy, x


def certify(basis_sets, log=print):
    """Run steps 1-6. Returns a dict with the certificate and diagnostics."""
    timings = {}
    old_prec = flint.ctx.prec
    flint.ctx.prec = PREC
    try:
        start = time.perf_counter()
        functions = primitives(basis_sets)
        comps = build_components(functions, triplet=False)
        timings["exact_matrices_s"] = time.perf_counter() - start
        log(f"basis: {len(functions)} functions; exact matrices in {timings['exact_matrices_s']:.1f} s")

        # Step 3: optimization charge by fixed-point iteration.
        start = time.perf_counter()
        Z = CONTRACT
        history = []
        x = None
        for _ in range(MAX_ITER):
            energy, x = _lowest(comps, Z, Fraction(1, 10**5))
            t, v, w, s = _forms_arb(comps, x)
            z_next = _z_low(t, v, w, s)
            margin = flint.arb(to_fmpq(-Z * Z / 2)) - energy
            history.append({"Z": str(Z), "E": energy.str(25, radius=False), "margin": margin.str(8, radius=False),
                            "Z_low": z_next.str(20, radius=False)})
            log(f"  Z = {float(Z):.12f}: E = {energy.str(22, radius=False)}, margin {margin.str(6, radius=False)},"
                f" Z_low(ψ) = {z_next.str(16, radius=False)}")
            z_new = _round_decimals(_round_sig(z_next, 30), DECIMALS_ITER, up=False)
            if z_new >= Z:
                break
            Z = z_new
        timings["optimization_s"] = time.perf_counter() - start

        # Step 4: rationalize the coefficients.
        n = x.nrows()
        largest = max(range(n), key=lambda k: abs(x[k, 0].mid()))
        scale = x[largest, 0].mid()
        coefficients = [_round_sig(x[k, 0] / scale, DIGITS_COEFF) for k in range(n)]

        # Step 5 and 6: exact quotient, Z*, exact margin.
        start = time.perf_counter()
        R = rayleigh_quotient(comps, coefficients)
        timings["exact_quotient_s"] = time.perf_counter() - start
        z_low = _z_low(*(flint.arb(q) for q in (R.t, R.v, R.w, R.s)))
        z_star = _round_decimals(_round_sig(z_low, 40), DECIMALS_Z, up=True)
        zq = to_fmpq(z_star)
        quotient = R.at(zq)
        threshold = -zq * zq / 2
        margin = threshold - quotient
        passed = bool(margin > 0) and z_star < CONTRACT and R.s > 0
        log(f"Z* = {z_star} ({float(z_star):.9f}); exact margin {decimal_str(margin, 12)}; "
            f"certificate {'PASSES' if passed else 'FAILS'}")
        return {
            "functions": functions,
            "comps": comps,
            "coefficients": coefficients,
            "quotient": R,
            "Z_star": z_star,
            "Z_low": z_low,
            "margin": margin,
            "rayleigh": quotient,
            "threshold": threshold,
            "passed": passed,
            "history": history,
            "timings": timings,
        }
    finally:
        flint.ctx.prec = old_prec


def _coefficient_str(c):
    """Exact decimal string of a coefficient (each is a terminating decimal by construction)."""
    f = Fraction(c)
    den = f.denominator
    twos = fives = 0
    while den % 2 == 0:
        den //= 2
        twos += 1
    while den % 5 == 0:
        den //= 5
        fives += 1
    if den != 1:
        return f"{f.numerator}/{f.denominator}"
    k = max(twos, fives)
    integer = f.numerator * (10**k // f.denominator)
    sign = "-" if integer < 0 else ""
    digits = str(abs(integer)).rjust(k + 1, "0")
    text = digits[:-k] + "." + digits[-k:] if k else digits
    result = sign + text.rstrip("0").rstrip(".") if "." in text else sign + text
    assert Fraction(result) == f
    return result


FORMAT = (
    "Hamiltonian H(Z) = -(1/2)Δ₁ - (1/2)Δ₂ - Z/r₁ - Z/r₂ + 1/r₁₂ on L²(R⁶), hartree atomic units, infinitely "
    "heavy nucleus. Trial function ψ(r₁, r₂) = Σ_k c_k [φ_k(r₁, r₂) + φ_k(r₂, r₁)] (spatially symmetric, "
    "singlet), with φ_k = r₁^a r₂^b r₁₂^c exp(-α r₁ - β r₂) for the k-th entry [a, b, c, α, β] of 'functions' "
    "and c_k the k-th entry of 'coefficients' (exact decimals). Claim: R(Z*) = <ψ|H(Z*)|ψ>/<ψ|ψ> < -Z*²/2, "
    "with Z* = 'Z_star' (exact rational). 'margin' = -Z*²/2 - R(Z*)."
)


def write_certificate(result, basis_sets, path_json, path_margin, extra_timings=None):
    margin_text = fmpq_str(result["margin"])
    data = {
        "task": "R1 (H-0), helium-qed-open",
        "format": FORMAT,
        "Z_star": fmpq_str(result["Z_star"]),
        "Z_star_decimal": f"{float(result['Z_star']):.{DECIMALS_Z}f}",
        "contract": fmpq_str(CONTRACT),
        "basis_sets": [list(entry) for entry in basis_sets],
        "functions": [[f.a, f.b, f.c, fmpq_str(f.alpha), fmpq_str(f.beta)] for f in result["functions"]],
        "coefficients": [_coefficient_str(c) for c in result["coefficients"]],
        "summary_decimal": {
            "rayleigh_quotient_at_Z_star": decimal_str(result["rayleigh"], 30),
            "threshold_at_Z_star": decimal_str(result["threshold"], 30),
            "margin": decimal_str(result["margin"], 20),
            "t_over_s": decimal_str(result["quotient"].t / result["quotient"].s, 30),
            "v_over_s": decimal_str(result["quotient"].v / result["quotient"].s, 30),
            "w_over_s": decimal_str(result["quotient"].w / result["quotient"].s, 30),
            "Z_low_of_this_psi": result["Z_low"].str(25, radius=False),
        },
        "margin_exact_file": path_margin.name,
        "margin_exact_sha256": hashlib.sha256(margin_text.encode()).hexdigest(),
        "margin_exact_digits": {"numerator": len(margin_text.split("/")[0].lstrip("-")),
                                "denominator": len(margin_text.split("/")[1])},
        "optimization_history": result["history"],
        "settings": {"DIGITS_COEFF": DIGITS_COEFF, "DECIMALS_Z": DECIMALS_Z, "DECIMALS_ITER": DECIMALS_ITER,
                     "PREC_bits": PREC},
        "timings_s": {k: round(v, 2) for k, v in {**result["timings"], **(extra_timings or {})}.items()},
        "environment": {"python": sys.version.split()[0], "python_flint": flint.__version__},
    }
    path_json.write_text(dump_json(data))
    path_margin.write_text(margin_text + "\n")


def dump_json(data):
    """JSON with one top-level key per line and one list element per line (diff-friendly)."""
    lines = []
    for key, value in data.items():
        if isinstance(value, list):
            inner = ",\n  ".join(json.dumps(entry, ensure_ascii=False) for entry in value)
            lines.append(f" {json.dumps(key)}: [\n  {inner}\n ]")
        else:
            lines.append(f" {json.dumps(key)}: {json.dumps(value, ensure_ascii=False)}")
    text = "{\n" + ",\n".join(lines) + "\n}\n"
    assert json.loads(text) == data
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--small", action="store_true", help="run the pipeline on SMALL_BASIS and write nothing")
    args = parser.parse_args()
    basis_sets = SMALL_BASIS if args.small else BASIS
    total = time.perf_counter()
    result = certify(basis_sets)
    elapsed = time.perf_counter() - total
    print(f"total {elapsed:.1f} s")
    if not result["passed"]:
        raise SystemExit("no certificate: the exact margin is not positive")
    if not args.small:
        write_certificate(result, basis_sets, HERE / "certificate.json", HERE / "certificate_margin_exact.txt",
                          extra_timings={"total_s": elapsed})
        print("wrote certificate.json and certificate_margin_exact.txt")


if __name__ == "__main__":
    main()
