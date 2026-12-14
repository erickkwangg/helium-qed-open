#!/usr/bin/env python3
"""RV1 area G: exact re-evaluation of R1's stored certificate (helium/h0/certificate.json) with the
reviewer's OWN integral code (indep_hyl.TTable / prim_me: perimetric-coordinate sums, gradient-form
kinetic energy).  Nothing is imported from the project; the certificate file is read as data.

psi = sum_k c_k [phi_k(r1,r2) + phi_k(r2,r1)],  phi_k = r1^a r2^b r12^c exp(-alpha r1 - beta r2).
R(Z) = (T - Z V + W)/S in exact rational arithmetic (python-flint fmpq); margin = -Z*^2/2 - R(Z*).
EXACT (rational arithmetic), given the integral formulas of indep_hyl.py.
"""
import json, os, sys, time
from fractions import Fraction
from flint import fmpq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_hyl import TTable, prim_me

HERE = os.path.dirname(os.path.abspath(__file__))
H0 = os.path.join(HERE, "..", "..", "..", "helium", "h0")


def fq(text):
    f = Fraction(text)
    return fmpq(f.numerator, f.denominator)


def main():
    t0 = time.time()
    d = json.load(open(os.path.join(H0, "certificate.json")))
    funcs = [(a, b, c, fq(al), fq(be)) for a, b, c, al, be in d["functions"]]
    coef = [fq(c) for c in d["coefficients"]]
    Zs = fq(d["Z_star"])
    n = len(funcs)
    tables = {}

    def tt(al, be):
        key = (al.p, al.q, be.p, be.q)
        if key not in tables:
            tables[key] = TTable(al, be)
        return tables[key]

    tot = [fmpq(0)] * 4          # S, V(=1/r1+1/r2), W(=1/r12), T(kinetic)
    for x in range(n):
        p = funcs[x]
        for y in range(x, n):
            q = funcs[y]
            qx = (q[1], q[0], q[2], q[4], q[3])           # P12 q
            dd = prim_me(p, q, tt(p[3] + q[3], p[4] + q[4]))
            ee = prim_me(p, qx, tt(p[3] + qx[3], p[4] + qx[4]))
            w = coef[x] * coef[y] * (1 if x == y else 2)
            for t in range(4):
                tot[t] = tot[t] + w * (dd[t] + ee[t])      # common factor 2 dropped (cancels in R)
    S, V, W, T = tot
    R = (T - Zs * V + W) / S
    margin = -Zs * Zs / 2 - R
    stored = open(os.path.join(H0, d["margin_exact_file"])).read().strip()
    num, den = stored.split("/")
    stored_q = fmpq(int(num), int(den))
    print("functions: %d ; exponent-sum tables: %d ; time %.1f s" % (n, len(tables), time.time() - t0))
    print("Z* = %s ; Z* < 9111/10000: %s" % (Zs, Zs < fmpq(9111, 10000)))
    print("norm S > 0: %s" % (S > 0))
    print("T/S = %.20f  V/S = %.20f  W/S = %.20f" % (float(T / S), float(V / S), float(W / S)))
    print("R(Z*)   = %.25f" % float(R))
    print("-Z*^2/2 = %.25f" % float(-Zs * Zs / 2))
    print("margin (exact rational, my integrals) = %.15e ; positive: %s" % (float(margin), margin > 0))
    print("my exact margin == the project's stored exact margin (certificate_margin_exact.txt): %s" % (margin == stored_q))


if __name__ == "__main__":
    main()
