"""W3c (blind checker), run 64: the one-electron hydrogen-like 2p state's A3 and D3 of P_L3 (Z given), by another route
than he_2p_d3_own.py: SymPy applies T+, W+, P and H to phi^m = x^m e^(-Z r/2) in Cartesian coordinates, and the integrals
are a numerical quadrature (Gauss-Legendre in cos theta, 24 nodes; trapezoid in phi, 48; mpmath.quad in r). For 2p every
pairing converges (no finite part, no pole: the p electron vanishes at the nucleus), so

    A3 = -(3 sum |a_X|^2 - 2 sum a_Y a_v) / (10 N),   D3 = (3 sum a_X (H - E) a_X - 2 sum ((H - E) a_Y) a_v) / (10 N),

with he_2p_d3_own.py's definitions for one electron. Used by NOTES.md section 77's check (Q): the product 1s(r1) 2p(r2)
of he_2p_d3_own.py must give the exact 1s values plus these. At Z = 2 this prints A3 = -0.46667 (-7/15) and D3 = 6.53333
(98/15) to about 1e-14. An estimate (double-precision quadrature); not part of any rule.

Run:  python helium/checks/w3c/hyd_2p_pl3.py [Z]      (output hyd_2p_pl3_output.txt)
"""
import sys, math
import numpy as np
import sympy as sp
import mpmath as mp

Z = sp.Integer(int(sys.argv[1]) if len(sys.argv) > 1 else 2)
x, y, z = X = sp.symbols("x y z", real=True)
r = sp.sqrt(x**2 + y**2 + z**2)
E = -Z**2 / 8
phi = [X[m] * sp.exp(-Z * r / 2) for m in range(3)]
d = lambda i, f: sp.diff(f, X[i])
H = lambda f: -sum(sp.diff(f, c, 2) for c in X) / 2 - Z / r * f
Yr = [[[X[j] * d(i, phi[m]) for m in range(3)] for j in range(3)] for i in range(3)]
Xt = {(i, j, m): (Yr[i][j][m] + Yr[j][i][m]) / 2 - (sum(Yr[k][k][m] for k in range(3)) / 3 if i == j else 0)
      for i in range(3) for j in range(3) for m in range(3)}
W = {(j, m): 2 * r**2 * d(j, phi[m]) - X[j] * sum(X[i] * d(i, phi[m]) for i in range(3)) for j in range(3) for m in range(3)}
v = {(j, m): d(j, phi[m]) for j in range(3) for m in range(3)}
aX = {k: sp.simplify(E * f - H(f)) for k, f in Xt.items()}
aY = {k: sp.simplify(E * f - H(f)) for k, f in W.items()}
av = {k: sp.simplify(E * f - H(f)) for k, f in v.items()}
waX = {k: H(f) - E * f for k, f in aX.items()}
waY = {k: H(f) - E * f for k, f in aY.items()}
dens = {
    "N": sum(f**2 for f in phi),
    "A3num": -(3 * sum(f**2 for f in aX.values()) - 2 * sum(aY[k] * av[k] for k in aY)) / 10,
    "D3num": (3 * sum(aX[k] * waX[k] for k in aX) - 2 * sum(waY[k] * av[k] for k in aY)) / 10,
}
fns = {k: sp.lambdify(X, e, modules="numpy") for k, e in dens.items()}
# angular rule: Gauss-Legendre in cos(theta) (24 nodes), trapezoid in phi (48 nodes)
ct, wct = np.polynomial.legendre.leggauss(24)
ph = np.arange(48) * 2 * np.pi / 48
wph = np.full(48, 2 * np.pi / 48)
CT, PH = np.meshgrid(ct, ph, indexing="ij")
WA = np.outer(wct, wph)
ST = np.sqrt(1 - CT**2)
nx, ny, nz = ST * np.cos(PH), ST * np.sin(PH), CT

def radial(fn):
    def g(rr):
        rr = float(rr)
        val = fn(rr * nx, rr * ny, rr * nz)
        return float(np.sum(WA * val)) * rr * rr
    return g
out = {}
for k, fn in fns.items():
    out[k] = float(mp.quad(radial(fn), [0, 0.5, 2, 8, 30, mp.inf]))
print(f"one-electron 2p, Z = {Z}: N {out['N']!r}, A3 {out['A3num'] / out['N']!r}, D3 {out['D3num'] / out['N']!r}")
