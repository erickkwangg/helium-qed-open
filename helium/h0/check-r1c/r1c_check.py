"""R1c (blind checker): recompute the H-0 certificate's exact margin with independent code.

Reads only helium/h0/certificate.json and helium/h0/certificate_margin_exact.txt.
Usage: python r1c_check.py [path/to/certificate.json] > r1c_check_output.txt

Checks, all in exact rational arithmetic (python-flint fmpq):
  1. S = <psi|psi> > 0.
  2. Kinetic energy by two routes: <psi, -(1/2) Delta psi> (Laplacian applied to psi)
     and (1/2) int |grad psi|^2 (quadratic-form route). They must be equal.
     Electron 1 and electron 2 halves must also be equal (psi is exchange-symmetric).
  3. <1/r1> = <1/r2>.
  4. R(Z*) = (T - Z* (V1 + V2) + W) / S and margin = -Z*^2/2 - R(Z*) > 0.
  5. Z* < 9111/10000 (the contract value, typed in here, not read from the file).
  6. margin equals the stored exact rational in certificate_margin_exact.txt.
  7. Scaling: for every Z >= Z*, the dilated trial function psi(Z x / Z*) has margin
     (Z/Z*)^2 [margin(Z*) + (W/S) (1 - Z*/Z)] > 0 (identity verified in r1c_derivations.py);
     here we check its inputs: t, v, w > 0.
"""

import hashlib
import json
import os
import sys
import time
from fractions import Fraction

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r1c_integrals as ri  # noqa: E402

CONTRACT = Fraction(9111, 10000)  # typed in by the checker from PREREGISTRATION.md / Left to Solve


def fq(fr):
    return flint.fmpq(fr.numerator, fr.denominator)


def run(cert_path):
    t0 = time.time()
    with open(cert_path) as fh:
        cert = json.load(fh)
    zstar = Fraction(cert["Z_star"])
    psi = ri.load_trial(cert)
    print(f"certificate: {os.path.relpath(cert_path, HERE)}")
    print(f"functions: {len(cert['functions'])}; primitive terms after exchange-symmetrization "
          f"and merging: {ri.n_terms(psi)} in {len(psi)} exponent groups")
    ev = ri.expectation_values(psi)
    t1 = time.time()
    S, V1, V2, W = ev["S"], ev["V1"], ev["V2"], ev["W"]
    T = ev["T_grad"]
    checks = {}
    checks["S > 0"] = S > 0
    checks["T_lap == T_grad (exact)"] = ev["T_lap"] == ev["T_grad"]
    checks["T_lap_1 == T_lap_2 (exact)"] = ev["T_lap_1"] == ev["T_lap_2"]
    checks["T_grad_1 == T_grad_2 (exact)"] = ev["T_grad_1"] == ev["T_grad_2"]
    checks["V1 == V2 (exact)"] = V1 == V2
    Z = fq(zstar)
    R = (T - Z * (V1 + V2) + W) / S
    margin = -Z * Z / 2 - R
    checks["margin > 0"] = margin > 0
    checks["Z* < 9111/10000"] = zstar < CONTRACT
    t_, v_, w_ = T / S, (V1 + V2) / S, W / S
    checks["t, v, w > 0"] = t_ > 0 and v_ > 0 and w_ > 0
    with open(os.path.join(os.path.dirname(cert_path), cert["margin_exact_file"])) as fh:
        margin_text = fh.read().strip()
    num, den = margin_text.split("/")
    stored = flint.fmpq(int(num), int(den))
    # the certificate states the SHA-256 of the margin text (without the trailing newline)
    checks["stored margin text matches the certificate's margin_exact_sha256"] = (
        hashlib.sha256(margin_text.encode()).hexdigest() == cert["margin_exact_sha256"])
    checks["margin == stored exact rational"] = margin == stored

    flint.ctx.dps = 60

    def dec(x, n=30):
        return flint.arb(x).str(n, radius=False)

    print(f"Z* = {zstar} = {float(zstar)!r}")
    print(f"exact integrals (common factor 8 pi^2 dropped): digits num/den")
    for k in ("S", "V1", "V2", "W", "T_lap", "T_grad"):
        v = ev[k]
        print(f"  {k:7s} {len(str(abs(v.p)))}/{len(str(v.q))} digits; = {dec(v)}")
    print(f"t = T/S = {dec(t_)}")
    print(f"v = <1/r1 + 1/r2>/S = {dec(v_)}")
    print(f"w = <1/r12>/S = {dec(w_)}")
    print(f"R(Z*) = {dec(R, 30)}")
    print(f"-Z*^2/2 = {dec(-Z * Z / 2, 30)}")
    print(f"margin = -Z*^2/2 - R(Z*) = {dec(margin, 25)} hartree "
          f"({len(str(margin.p))}/{len(str(margin.q))} digits)")
    print(f"stored margin              = {dec(stored, 25)}")
    print(f"margin - stored (exact)    = {margin - stored}")
    print("checks:")
    for k, v in checks.items():
        print(f"  [{'PASS' if v else 'FAIL'}] {k}")
    print(f"ALL PASS: {all(checks.values())}")
    print(f"time: integrals {t1 - t0:.1f} s")
    return {"ev": ev, "margin": margin, "stored": stored, "checks": checks, "zstar": zstar}


if __name__ == "__main__":
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "certificate.json")
    res = run(os.path.abspath(path))
    sys.exit(0 if all(res["checks"].values()) else 1)
