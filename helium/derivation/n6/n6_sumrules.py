#!/usr/bin/env python3
"""N6 run 4: the two sum rules that N6 used as standard results, derived in code.

Exploratory (DEVIATIONS.md D-010).  Everything here is exact (SymPy).

N6 rests on two closure sums over the spectrum of the core electron's dipole excitations (NOTES.md section 11, list
"What the result rests on", item 5):
    Sum_n f_n w_n^2 = (1/3) <lap_1 V>      -> (4 pi Z/3) <delta^3(r1)> for a triplet state (N1's contact weight;
                                              run 1's alpha^7 term, sections 2 and 3),
    Sum_n f_n w_n^3 = (2/3) <|grad_1 V|^2> (run 2's D3, section 10),
with f_n = (2/3) w_n |<n| r1 |0>|^2 and w_n = E_n - E_0, for the two-electron Hamiltonian
    H = -(1/2)(lap_1 + lap_2) + V,   V = -Z/r1 - Z/r2 + 1/r12.
Runs 1 to 3 took them as standard results.  This script derives them:

  A1. the commutators [H, x1] = -d/dx1 and [H, [H, x1]] = dV/dx1, for an arbitrary potential V(r1, r2) acting on an
      arbitrary function psi(r1, r2) (and the same for the total dipole x1 + x2);
  A2. closure, Sum_n w_n^k |<n|X|0>|^2 = <0| X (H - E0)^k X |0> with (H - E0) X|0> = [H, X]|0>, checked in exact
      rational arithmetic on a 6 x 6 model Hamiltonian with rational eigenvectors (a linear-algebra identity);
  A3. the integrations by parts that turn k = 1, 3 into expectation values (total-derivative identities for an
      arbitrary real psi and V); k = 2 and k = 4 need none;
  A4. the distributional Laplacian of helium's V in electron 1: zero away from r1 = 0 and r1 = r2, and fluxes
      4 pi Z and -4 pi through small spheres around them, so lap_1 V = 4 pi Z delta^3(r1) - 4 pi delta^3(r12);
      for a spatially antisymmetric (triplet) state <delta^3(r12)> = 0;
  A5. a check that needs no distribution: for a one-electron s state, -Int psi grad psi . grad V d^3r equals
      2 pi Z psi(0)^2 for any regular psi, so Sum f w^2 = (4 pi Z/3) psi(0)^2.  For hydrogenic 1s and 2s (Z = 1)
      this is 4/3 and 1/6, the values run 1 reproduced from the exact oscillator strengths (n6_spectral.json:
      differences 4.7e-22 and 7.0e-23).

What this does not do: it does not check the regularity conditions (boundary terms at infinity vanish for bound
states; the singular points are handled by A4).  Sum f w^3 diverges for any state with density at the nucleus
(<|grad_1 V|^2> contains Z^2 <1/r1^4>); run 2 uses it only as a difference of two such sums, which is finite.

Run:  python3 helium/derivation/n6/n6_sumrules.py        (a few seconds)
"""
import json
import os
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


X1, Y1, Z1, X2, Y2, Z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
COORDS = (X1, Y1, Z1, X2, Y2, Z2)
PSI = sp.Function("psi")(*COORDS)
V = sp.Function("V")(*COORDS)


def ham(f):
    """H f = -(1/2)(lap_1 + lap_2) f + V f, for arbitrary V."""
    return -sp.Rational(1, 2) * sum(sp.diff(f, c, 2) for c in COORDS) + V * f


def part_a1():
    say("A1. Commutators for an arbitrary potential V(r1, r2) acting on an arbitrary psi(r1, r2) (SymPy):")
    res = {}
    for name, X, dX in (("x1", X1, lambda f: sp.diff(f, X1)),
                        ("x1 + x2", X1 + X2, lambda f: sp.diff(f, X1) + sp.diff(f, X2))):
        c1 = sp.expand(ham(X * PSI) - X * ham(PSI))
        assert sp.simplify(c1 + dX(PSI)) == 0
        # [H, [H, X]] psi = H(C1 psi) - C1(H psi), with C1 = -dX as an operator
        c2 = sp.expand(ham(-dX(PSI)) - (-dX(ham(PSI))))
        assert sp.simplify(c2 - dX(V) * PSI) == 0
        res[name] = {"[H,X]": "-d/dX", "[H,[H,X]]": "dV/dX"}
        say(f"    X = {name}:  [H, X] psi = -(d/dX) psi,   [H, [H, X]] psi = (dV/dX) psi   (d/dX = sum of d/dx_a over X)")
    return res


def part_a2():
    say("A2. Closure, checked in exact rational arithmetic on one 6 x 6 model (the identity holds for any Hermitian H and X):")
    n = 6
    S = sp.Matrix(n, n, lambda i, j: 0 if i == j else (sp.Rational((i + 2 * j) % 5 + 1, 3 + i + j) * (1 if i < j else -1)))
    S = (S - S.T) / 2                                     # skew-symmetric, rational
    Q = (sp.eye(n) - S) * (sp.eye(n) + S).inv()          # Cayley transform: rational orthogonal matrix
    assert sp.simplify(Q.T * Q - sp.eye(n)) == sp.zeros(n, n)
    E = [sp.Rational(-7, 2), sp.Rational(-1, 3), sp.Rational(1, 5), 1, sp.Rational(9, 4), 6]
    H = Q * sp.diag(*E) * Q.T
    X = sp.Matrix(n, n, lambda i, j: sp.Rational((3 * i + 5 * j + i * j) % 7 - 3, 1 + (i + j) % 4))
    X = (X + X.T) / 2
    q0 = Q[:, 0]                                          # ground state, E0 = -7/2
    Hm = H - E[0] * sp.eye(n)
    assert Hm * X * q0 == (H * X - X * H) * q0           # (H - E0) X|0> = [H, X]|0>
    checks = []
    for k in range(5):
        lhs = sum((E[m] - E[0]) ** k * ((Q[:, m].T * X * q0)[0, 0]) ** 2 for m in range(n))
        rhs = (q0.T * X * Hm ** k * X * q0)[0, 0]
        assert sp.simplify(lhs - rhs) == 0
        checks.append(str(sp.nsimplify(lhs)))
    say("    Sum_n w_n^k |X_n0|^2 = <0|X (H - E0)^k X|0> exactly for k = 0..4 (values " +
        ", ".join(f"{float(sp.Rational(v)):.10g}" for v in checks) + "; exact fractions in the .json),")
    say("    and (H - E0) X|0> = [H, X]|0>.")
    say("    So Sum w^2|X|^2 = <[H,X]0|[H,X]0>, Sum w^3|X|^2 = <[H,X]0|[H,[H,X]]0>, Sum w^4|X|^2 = <[H,[H,X]]0|[H,[H,X]]0>.")
    return {"k_values": checks}


def part_a3():
    say("A3. Integration by parts (identities for arbitrary real psi and V; the total derivative integrates to zero):")
    d = lambda f: sp.diff(f, X1)  # noqa: E731
    # k = 1: <X0|[H,X]0> = -Int psi x psi_x = (1/2) Int psi^2  (TRK)
    lhs1 = -PSI * X1 * d(PSI)
    rhs1 = sp.Rational(1, 2) * PSI ** 2 - d(X1 * PSI ** 2 / 2)
    assert sp.simplify(lhs1 - rhs1) == 0
    # k = 3: <[H,X]0|[H,[H,X]]0> = Int (-psi_x)(V_x psi) = (1/2) Int psi^2 V_xx
    lhs3 = (-d(PSI)) * (d(V) * PSI)
    rhs3 = sp.Rational(1, 2) * PSI ** 2 * d(d(V)) - d(PSI ** 2 * d(V) / 2)
    assert sp.simplify(lhs3 - rhs3) == 0
    say("    k = 1: -psi x psi_x = (1/2) psi^2 - d/dx[x psi^2/2]                 => Sum w|x|^2 = 1/2 (TRK; Sum f = 1)")
    say("    k = 3: (-psi_x)(V_x psi) = (1/2) psi^2 V_xx - d/dx[psi^2 V_x/2]      => Sum w^3|x|^2 = (1/2)<V_xx>")
    say("    k = 4: no integration by parts               => Sum w^4|x|^2 = <(V_x)^2>")
    say("    Summed over x, y, z with f_n = (2/3) w_n |<n|r1|0>|^2:")
    say("      Sum f = 1,  Sum f w^2 = (2/3)(1/2)<lap_1 V> = (1/3)<lap_1 V>,  Sum f w^3 = (2/3)<|grad_1 V|^2>.")
    return {"k1": "Sum f = 1", "k3": "Sum f w^2 = (1/3)<lap_1 V>", "k4": "Sum f w^3 = (2/3)<|grad_1 V|^2>"}


def part_a4():
    say("A4. The Laplacian of helium's potential in electron 1 (SymPy):")
    Zs = sp.symbols("Z", positive=True)
    r1 = sp.sqrt(X1 ** 2 + Y1 ** 2 + Z1 ** 2)
    r2 = sp.sqrt(X2 ** 2 + Y2 ** 2 + Z2 ** 2)
    r12 = sp.sqrt((X1 - X2) ** 2 + (Y1 - Y2) ** 2 + (Z1 - Z2) ** 2)
    Vh = -Zs / r1 - Zs / r2 + 1 / r12
    # Away from the singular points: -Z/r2 does not depend on r1; -Z/r1 and 1/r12 are 1/|r| (times constants) at
    # r = r1 and r = r1 - r2, and the Laplacian in r1 is the Laplacian in r (translation).  So one 3D identity does.
    xs, ys, zs = sp.symbols("x y z", real=True)
    inv_r = 1 / sp.sqrt(xs ** 2 + ys ** 2 + zs ** 2)
    assert sp.simplify(sum(sp.diff(inv_r, cc, 2) for cc in (xs, ys, zs))) == 0
    assert all(sp.diff(-Zs / r2, cc) == 0 for cc in (X1, Y1, Z1))
    assert sp.simplify(r12.subs({X2: 0, Y2: 0, Z2: 0}) - r1) == 0
    say("    lap_1 V = 0 wherever r1 != 0 and r1 != r2 (lap 1/|r| = 0 for r != 0; -Z/r2 does not depend on r1).")
    eps, th, ph, rr = sp.symbols("epsilon theta phi r", positive=True)
    nvec = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    assert sp.trigsimp(sum(nn ** 2 for nn in nvec)) == 1            # unit normal, so |r| = eps on the sphere
    # grad (1/|r|) = -r/|r|^3 (checked), so on a sphere of radius eps the outward flux of grad(c/|r|) is
    # Int (-c eps/eps^3) eps^2 dOmega = -4 pi c, whatever the centre.
    grad_inv = [sp.diff(inv_r, cc) for cc in (xs, ys, zs)]
    assert all(sp.simplify(g + cc * inv_r ** 3) == 0 for g, cc in zip(grad_inv, (xs, ys, zs)))
    on_sphere = {xs: eps * nvec[0], ys: eps * nvec[1], zs: eps * nvec[2]}
    radial = sum((-cc / rr ** 3).subs(on_sphere) * nn for cc, nn in zip((xs, ys, zs), nvec)).subs(rr, eps)
    flux_unit = sp.integrate(sp.integrate(sp.trigsimp(radial) * eps ** 2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
    assert flux_unit == -4 * sp.pi
    flux0 = sp.expand(-Zs * flux_unit)     # -Z/r1 around r1 = 0
    flux12 = sp.expand(1 * flux_unit)      # +1/r12 around r1 = r2
    assert flux0 == 4 * sp.pi * Zs and flux12 == -4 * sp.pi
    # the other terms of V are smooth at each point (finite gradient), so their flux is O(eps^2) -> 0
    a, b, c = sp.Rational(3, 2), sp.Rational(-1, 3), sp.Rational(2, 5)
    g12_at_0 = [sp.diff(1 / r12, cc).subs({X1: 0, Y1: 0, Z1: 0, X2: a, Y2: b, Z2: c}) for cc in (X1, Y1, Z1)]
    g1_at_r2 = [sp.diff(-Zs / r1, cc).subs({X1: a, Y1: b, Z1: c}) for cc in (X1, Y1, Z1)]
    assert all(v.is_finite for v in g12_at_0 + g1_at_r2)
    say("    flux of grad_1 V through a small sphere around r1 = 0: 4 pi Z; around r1 = r2: -4 pi (the other terms of V")
    say("    give a flux that vanishes with the radius).  So lap_1 V = 4 pi Z delta^3(r1) - 4 pi delta^3(r12), and")
    say("      Sum f w^2 = (4 pi Z/3) <delta^3(r1)> - (4 pi/3) <delta^3(r12)>.")
    # triplet: the spatial wave function is antisymmetric, so it vanishes at r1 = r2
    f = sp.Function("u")
    anti = f(X1, X2) - f(X2, X1)
    assert sp.simplify(anti.subs(X1, X2)) == 0
    say("    A spatially antisymmetric (triplet) wave function vanishes at r1 = r2, so <delta^3(r12)> = 0 and")
    say("      Sum f w^2 = (4 pi Z/3) <delta^3(r1)>: N1's contact weight (for 2^3S and 2^3P).")
    return {"lap1V": "4 pi Z delta3(r1) - 4 pi delta3(r12)", "flux_nucleus": str(flux0), "flux_r12": str(flux12)}


def part_a5():
    say("A5. Check without distributions, for a one-electron s state (V = -Z/r):")
    r, Zs = sp.symbols("r Z", positive=True)
    u = sp.Function("u")
    # -Int psi grad psi . grad V d^3r = -4 pi Int r^2 psi psi' (Z/r^2) dr = -2 pi Z [psi^2]_0^inf = 2 pi Z psi(0)^2
    integrand = -4 * sp.pi * r ** 2 * u(r) * sp.diff(u(r), r) * Zs / r ** 2
    antider = -2 * sp.pi * Zs * u(r) ** 2
    assert sp.simplify(sp.diff(antider, r) - integrand) == 0
    say("    -Int psi grad psi . grad V d^3r = -2 pi Z [psi^2] from 0 to inf = 2 pi Z psi(0)^2 for any regular s state,")
    say("    so Sum f w^2 = (2/3) 2 pi Z psi(0)^2 = (4 pi Z/3) psi(0)^2, the contact form, with no delta function.")
    vals = {}
    for name, psi in (("1s", sp.exp(-r) / sp.sqrt(sp.pi)),
                      ("2s", (1 - r / 2) * sp.exp(-r / 2) / sp.sqrt(8 * sp.pi))):
        norm = sp.integrate(4 * sp.pi * r ** 2 * psi ** 2, (r, 0, sp.oo))
        assert sp.simplify(norm - 1) == 0
        direct = sp.integrate(-4 * sp.pi * r ** 2 * psi * sp.diff(psi, r) / r ** 2, (r, 0, sp.oo))   # Z = 1
        s2 = sp.Rational(2, 3) * direct
        contact = sp.Rational(4, 3) * sp.pi * psi.subs(r, 0) ** 2
        assert sp.simplify(s2 - contact) == 0
        vals[name] = str(sp.nsimplify(s2))
        say(f"    hydrogenic {name} (Z = 1): Sum f w^2 = {sp.nsimplify(s2)} from the direct form = (4 pi/3) psi(0)^2")
    assert vals == {"1s": "4/3", "2s": "1/6"}
    spec = json.load(open(os.path.join(HERE, "n6_spectral.json")))
    d1 = spec["B_rebuild"]["sum_rule_differences"]["S(2)"]
    d2 = spec["E_2s_core"]["sum_rule_differences_2s"]["S(2)"]
    say(f"    run 1 summed the exact oscillator strengths to these values: differences {d1} (1s) and {d2} (2s)")
    say("    (n6_spectral.json).  So the sum rule is checked against the exact spectrum for two states, and derived above.")
    return {"1s": vals["1s"], "2s": vals["2s"], "spectral_difference_1s": d1, "spectral_difference_2s": d2}


def main():
    t0 = time.time()
    say("N6 run 4: the sum rules Sum f w^2 and Sum f w^3 for the two-electron Hamiltonian, derived (exploratory, D-010)")
    say("=" * 100)
    res = {"A1": part_a1(), "A2": part_a2(), "A3": part_a3(), "A4": part_a4(), "A5": part_a5()}
    say()
    say("Result (exact): for the two-electron atom, with f_n = (2/3) w_n |<n|r1|0>|^2 over all two-electron states n,")
    say("    Sum f = 1,   Sum f w^2 = (4 pi Z/3)<delta^3(r1)> - (4 pi/3)<delta^3(r12)>,   Sum f w^3 = (2/3)<|grad_1 V|^2>,")
    say("and <delta^3(r12)> = 0 for triplet states.  These are the identities N1 (contact weight) and run 2 (D3) used.")
    say()
    say(f"total time {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n6_sumrules.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_sumrules_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
