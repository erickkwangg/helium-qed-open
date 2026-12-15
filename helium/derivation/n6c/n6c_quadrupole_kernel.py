#!/usr/bin/env python3
"""Task N6c, run 1 (addendum): step 2 started, the quadrupole kernel (exact parts only; no 1s response yet).

Written after this run read the claim texts (P-059(a) states a kernel): an independent derivation, not blind.

The outer electron, a free charge, acts as a fluctuating dipole d at R (polarizability 1/xi^2 at imaginary
frequency); its field at the core is E_j = G_jk(r) d_k with the dipole propagator at imaginary frequency
    G_jk(r) = e^-u [(3 n_j n_k - delta_jk)(1 + u) - u^2 (delta_jk - n_j n_k)] / r^3,  u = xi r / c.
The core's electric quadrupole couples to the symmetric part of the field gradient, S_ijk = (d_i G_jk + d_j G_ik)/2.
The dipole analogue of the Casimir-Polder kernel is Tr G^2 (P-054(a); n6c_ct.py checks it against the printed P(u)).
Here: K_Q(u) = R^8 sum_ijk S_ijk^2 on the z axis, and its static (Coulomb) part K_Q(0).
Checks: K_Q against P-059(a)'s polynomial u^6 + 6u^5 + 27u^4 + 84u^3 + 162u^2 + 180u + 90 (times 2 e^-2u, or
whatever overall factor comes out, reported as found); the far-zone integral int_0^oo b_Q u^-2 du with
b_Q = e^-2u P_Q - P_Q(0); the small-u series. The normalization of E_Q relative to alpha_q (the factor in
front) is not derived here: it needs the quadrupole coupling convention and is left for the next run.
"""

import json
import pathlib

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


X = sp.symbols("x1 x2 x3", real=True)
xi, Rs = sp.symbols("xi R", positive=True)
r = sp.sqrt(sum(v**2 for v in X))
u_r = xi * r
n = [v / r for v in X]
d = lambda a, b: 1 if a == b else 0  # noqa: E731
G = [[sp.exp(-u_r) * ((3 * n[j] * n[k] - d(j, k)) * (1 + u_r) - u_r**2 * (d(j, k) - n[j] * n[k])) / r**3
      for k in range(3)] for j in range(3)]

# symmetric field gradient
at = {X[0]: 0, X[1]: 0, X[2]: Rs}
T = [[[sp.diff(G[j][k], X[i]) for k in range(3)] for j in range(3)] for i in range(3)]
tot = 0
for i in range(3):
    for j in range(3):
        for k in range(3):
            Sijk = (T[i][j][k] + T[j][i][k]) / 2
            tot += sp.simplify(Sijk.subs(at)) ** 2
u = sp.symbols("u", positive=True)
KQ = sp.simplify(sp.expand(tot * Rs**8).subs(xi, u / Rs))
KQ = sp.simplify(KQ)
poly = sp.simplify(sp.expand(KQ * sp.exp(2 * u)))
say("R^8 sum S_ijk^2 = e^-2u *", sp.factor(poly))
PQ = u**6 + 6 * u**5 + 27 * u**4 + 84 * u**3 + 162 * u**2 + 180 * u + 90
ratio = sp.simplify(poly / PQ)
say("ratio to P-059(a)'s polynomial:", ratio)

# antisymmetric part (magnetic): for the record
tot_a = 0
for i in range(3):
    for j in range(3):
        for k in range(3):
            Aijk = (T[i][j][k] - T[j][i][k]) / 2
            tot_a += sp.simplify(Aijk.subs(at)) ** 2
KA = sp.simplify(sp.expand(tot_a * Rs**8).subs(xi, u / Rs) * sp.exp(2 * u))
say("antisymmetric (curl) part, R^8 sum A^2 * e^2u =", sp.factor(KA), "(zero in the static limit, as curl E = 0 there)")

# Coulomb part: static gradient of the static dipole field
P0 = sp.simplify(poly.subs(u, 0))
say("static value K_Q(0) =", P0)
bQ = sp.exp(-2 * u) * PQ - 90
far = sp.integrate(sp.expand(bQ / u**2), (u, 0, sp.oo))
say("int_0^oo b_Q u^-2 du =", sp.simplify(far), "(P-059(c): -273/4)")
ser = sp.series(bQ, u, 0, 8).removeO()
say("b_Q small-u series:", sp.expand(ser))
res = {"poly": str(sp.expand(poly)), "ratio_to_P059_poly": str(ratio), "antisymmetric": str(sp.expand(KA)),
       "far_integral": str(sp.simplify(far)), "bQ_series": str(sp.expand(ser))}
(HERE / "n6c_quadrupole_kernel.json").write_text(json.dumps(res, indent=1))
(HERE / "n6c_quadrupole_kernel_output.txt").write_text("\n".join(OUT) + "\n")
