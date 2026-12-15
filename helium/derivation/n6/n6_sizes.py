"""N6 (exploratory, DEVIATIONS.md D-010): two sizes quoted in NOTES.md section 6.

How much does a static outer electron at distance R change the energy of the He+ 1s
core level, beyond the constant 1/R that every compact core state shares?

  (1) first order (penetration): <1s| 1/|r - R| |1s> - 1/R, exact (SymPy);
  (2) second order (polarization), leading term only: -alpha_d/(2 R^4) with the exact
      alpha_d = 9/(2 Z^4).  This term overestimates where the electron is inside the core.

These are sizes for a judgment, not results.  Run: python helium/derivation/n6/n6_sizes.py
"""
import sympy as sp

r, R, Z = sp.symbols("r R Z", positive=True)

# 1s radial density; the angle average of 1/|r - R| is 1/max(r, R)
dens = 4 * Z**3 * r**2 * sp.exp(-2 * Z * r)
assert sp.integrate(dens, (r, 0, sp.oo)) == 1
V = sp.integrate(dens / R, (r, 0, R)) + sp.integrate(dens / r, (r, R, sp.oo))
pen = sp.simplify(V - 1 / R)
assert sp.simplify(pen + sp.exp(-2 * Z * R) * (1 + Z * R) / R) == 0
print("penetration shift of the 1s level (exact): ", sp.factor(pen))

alpha_d = sp.Rational(9, 2) / Z**4
pol = -alpha_d / (2 * R**4)
gap = Z**2 * (1 - sp.Rational(1, 4)) / 2
print("leading polarization shift: ", pol, "   1s-2s gap: ", gap)

print("\nZ = 2 (He+ core), hartree:")
print("  R (a.u.)   penetration   polarization (leading)   sum / (1s-2s gap = %s)" % gap.subs(Z, 2))
rows = []
for Rv in (1, sp.Rational(3, 2), 2, 3, 4):
    a = float(pen.subs({Z: 2, R: Rv}))
    b = float(pol.subs({Z: 2, R: Rv}))
    g = float(gap.subs(Z, 2))
    rows.append((float(Rv), a, b, (abs(a) + abs(b)) / g))
    print("  %-9s  %+.5f      %+.5f                 %.4f" % (Rv, a, b, (abs(a) + abs(b)) / g))

# the numbers quoted in NOTES.md section 6
assert abs(rows[0][1] + 0.0549) < 1e-4 and abs(rows[0][2] + 0.1406) < 1e-4
assert abs(rows[2][1]) < 1e-3 and abs(rows[2][2]) < 0.01
print("\nall checks passed")
