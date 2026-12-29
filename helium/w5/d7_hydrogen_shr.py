"""W5 stage D7, parts 1 and 1b: the one-electron limit of S_HR = <H_R' G' H_R>, exactly, for the hydrogen-like
1s and 2s states (part 1) and the 3s and 4s states (part 1b).

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stages D3 and D7). PYP21r fixes the
electron-nucleus delta coefficient of E_SE by matching the one-electron (hydrogen-like) limit of its
helium formula to the hydrogen 1S result, and for that it needs the hydrogenic value of the second-order
term. This script derives that value from our own operators (stage D3 part 1, d3_second_order.py), with
no printed number: compare_d7.py compares it with PYP21r's closed formula after this output is pushed.

One electron, atomic units, m = 1: H0 = p^2/2 - Z/r, E0 = -Z^2/(2 n^2). The one-electron reduction of the
derived operators (d3_second_order.py, part A, with r2 -> infinity and no electron-electron terms):
    H_R  = -(1/2)(E0 - V)^2 - (Z/4) r.nabla/r^3,     H_R' = -2 Z r.nabla/r^3,     V = -Z/r,
both acting on the ket. Part A of this script re-derives this reduction (the same pointwise identity on
a generic function of three coordinates, with the delta terms booked from nabla^2 (1/r) = -4 pi delta).
For an nS state both H_R phi and H_R' phi are s waves, so only s-wave intermediate states contribute, and

    S_HR(nS) = <H_R' phi | psi1> / <phi|phi>,    (E0 - H0) psi1 = (H_R - <H_R>) phi,    <phi|psi1> = 0.

psi1 is found exactly: for 1s by the Dalgarno-Lewis form psi1 = F(r) phi (F' from a first integral), and
for 1s and 2s by an ansatz psi1 = exp(-Z r/n) [P(r) + ln(r) R(r)] with polynomials P, R whose
coefficients solve a linear system exactly; the residual of the radial equation must vanish identically.
The two routes must agree for 1s. Every integral is exact (SymPy).

Part 1b (added later in run 7, after part 1's comparison with n = 1 and 2): the same for 3s and 4s (the
hydrogen radial functions of sympy.physics.hydrogen), and the unique S_HR(nS)/Z^6 = sum_{k=3..6} c_k/n^k
through n = 1 to 4. Four states fix those four constants.

Output: helium/w5/d7_hydrogen_shr.json and d7_hydrogen_shr_output.txt.
Run:  python helium/w5/d7_hydrogen_shr.py   (several minutes; 4s is the slow part)
"""

import json
import sys
import time
from pathlib import Path

import sympy as sp
from sympy.physics.hydrogen import R_nl

HERE = Path(__file__).resolve().parent
NS = (1, 2, 3, 4, 5)   # run 7 part 1 had (1, 2); part 1b adds 3s and 4s and the fit (section D); part 1c adds 5s

r = sp.symbols("r", positive=True)
Z = sp.symbols("Z", positive=True)


def radial_op(psi, E0):
    """(E0 - H0) psi for an s wave psi(r): (1/2)(psi'' + 2 psi'/r) + (Z/r + E0) psi."""
    return sp.diff(psi, r, 2) / 2 + sp.diff(psi, r) / r + (Z / r + E0) * psi


def expect(gphi, phi):
    """<phi| g |phi> / <phi|phi>, given the function gphi = g phi (g already applied to the ket)."""
    num = sp.integrate(sp.expand(phi * gphi * r**2), (r, 0, sp.oo))
    den = sp.integrate(sp.expand(phi**2 * r**2), (r, 0, sp.oo))
    return sp.simplify(num / den)


def braket(u, v):
    return sp.integrate(sp.expand(u * v * r**2), (r, 0, sp.oo))


def part_a(log):
    """The one-electron reduction of trans:1 and trans:2, pointwise on a generic f(x, y, z), and the delta terms."""
    x, y, z = sp.symbols("x y z", real=True)
    C = (x, y, z)
    f = sp.Function("f")(x, y, z)
    E0 = sp.symbols("E0")
    rr = sp.sqrt(x**2 + y**2 + z**2)
    V = -Z / rr
    lap = lambda g: sum(sp.diff(g, c, 2) for c in C)
    T = lambda g: -lap(g) / 2
    H0mE0 = lambda g: T(g) + V * g - E0 * g
    rdot = lambda g: sum(c * sp.diff(g, c) for c in C) / rr**3
    a, ap = sp.symbols("a ap")
    Q, Qp = a * Z / rr, ap * Z / rr
    rho = H0mE0(f)
    H4 = -lap(lap(f)) / 8
    HR = -(E0 - V) ** 2 * f / 2 - (Z / 2 + a * Z) * rdot(f)
    lhs = H4 - (H0mE0(Q * f) + Q * H0mE0(f)) - HR - (-H0mE0(rho) / 2 - (E0 - V) * rho - 2 * Q * rho)
    HRp = -ap * Z * rdot(f)
    lhs2 = -(H0mE0(Qp * f) + Qp * H0mE0(f)) - HRp + 2 * Qp * rho
    pts = [dict(zip(C, (sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3)))),
           dict(zip(C, (sp.Rational(3, 7), sp.Rational(6, 7), sp.Rational(-2, 7) * 1))),
           dict(zip(C, (sp.Rational(-4, 9), sp.Rational(4, 9), sp.Rational(7, 9))))]
    for p in pts:
        assert rr.subs(p).is_rational

    def zero(e):
        derivs = sorted(e.atoms(sp.Derivative), key=sp.default_sort_key)
        rep = {d: sp.Symbol(f"D{k}") for k, d in enumerate(derivs)}
        ee = e.xreplace(rep).xreplace({f: sp.Symbol("F")})
        return all(sp.expand(ee.subs(p)) == 0 for p in pts)

    ok1, ok2 = zero(lhs), zero(lhs2)
    # delta terms: H'(4) = -p^4/8 + (pi Z/2) delta; -(1/2) T^2 phi carries -(1/4)(nabla^2 V) phi = -pi Z delta;
    # [T, Q] phi carries -(1/2)(nabla^2 Q) phi = 2 pi a Z delta; [P,[V,P]] = nabla^2 V = 4 pi Z delta
    D = sp.Symbol("D")
    hr_delta = sp.pi * Z / 2 * D - sp.pi * Z * D - 2 * sp.pi * a * Z * D
    hrp_delta = 4 * sp.pi * Z * D - 2 * sp.pi * ap * Z * D
    A = sp.solve(hr_delta, a)[0]
    Ap = sp.solve(hrp_delta, ap)[0]
    log(f"A.  one electron: trans:1 pointwise (a symbolic): {ok1}; trans:2 pointwise: {ok2}; no delta in H_R -> a = {A};"
        f" no delta in H_R' -> a' = {Ap}")
    log(f"    H_R = -(1/2)(E0 - V)^2 - ({sp.simplify(Z / 2 + A * Z)}) r.nabla/r^3,  H_R' = -({Ap * Z}) r.nabla/r^3"
        f"  (the one-electron reduction of d3_second_order.py)")
    assert ok1 and ok2 and A == sp.Rational(-1, 4) and Ap == 2
    return {"a": str(A), "ap": str(Ap)}


def sources(n):
    E0 = -Z**2 / (2 * n**2)
    if n == 1:
        phi = sp.exp(-Z * r)
    elif n == 2:
        phi = (1 - Z * r / 2) * sp.exp(-Z * r / 2)
    else:   # run 7, part 1b: the hydrogen radial function (normalization drops out of S_HR)
        phi = sp.expand(sp.simplify(R_nl(n, 0, r, Z) * sp.exp(Z * r / n))) * sp.exp(-Z * r / n)
    assert sp.simplify(radial_op(phi, E0)) == 0
    dphi = sp.diff(phi, r)
    HRphi = -(E0 + Z / r) ** 2 * phi / 2 - (Z / 4) * dphi / r**2
    HRpphi = -2 * Z * dphi / r**2
    E4 = expect(HRphi, phi)
    return E0, phi, HRphi, HRpphi, E4


def shr_ansatz(n, K=4):
    E0, phi, HRphi, HRpphi, E4 = sources(n)
    a = sp.symbols(f"a0:{K + 1}")
    b = sp.symbols(f"b0:{K + 1}")
    P = sum(a[k] * r**k for k in range(K + 1))
    R = sum(b[k] * r**k for k in range(K + 1))
    psi = sp.exp(-Z * r / n) * (P + sp.log(r) * R)
    res = sp.expand(sp.simplify((radial_op(psi, E0) - (HRphi - E4 * phi)) * sp.exp(Z * r / n) * r**2))
    # collect in powers of r and ln r
    L = sp.Symbol("L")
    poly = sp.Poly(res.subs(sp.log(r), L), r, L)
    eqs = list(poly.coeffs())
    sol = sp.solve(eqs, list(a) + list(b), dict=True)
    assert sol, n
    sol = sol[0]
    psi1 = psi.subs(sol)
    free = sorted(psi1.free_symbols - {r, Z}, key=str)
    psi1 = psi1.subs({s: 0 for s in free})          # the homogeneous part is fixed next, by orthogonality
    check = sp.simplify(radial_op(psi1, E0) - (HRphi - E4 * phi))
    assert check == 0, check
    c = sp.Symbol("c")
    psi1 = psi1 + c * phi
    csol = sp.solve(sp.Eq(braket(phi, psi1), 0), c)[0]
    psi1 = sp.simplify(psi1.subs(c, csol))
    S = sp.simplify(braket(HRpphi, psi1) / braket(phi, phi))
    # symmetric route: <H_R phi | psi1'> with (E0 - H0) psi1' = (H_R' - <H_R'>) phi must give the same S only if
    # the operators were Hermitian; they are not (they act on kets), so this is not used as a check.
    return {"E0": E0, "E4": E4, "S": S, "free_homogeneous": [str(s) for s in free], "psi1": psi1}


def shr_dalgarno_lewis_1s():
    E0, phi, HRphi, HRpphi, E4 = sources(1)
    s = sp.simplify(HRphi / phi - E4)
    t = sp.symbols("t", positive=True)
    integral = sp.integrate(2 * t**2 * sp.exp(-2 * Z * t) * s.subs(r, t), (t, 0, r))
    Fp = sp.simplify(sp.exp(2 * Z * r) * integral / r**2)
    F = sp.integrate(Fp, r)
    c = sp.Symbol("c")
    psi1 = (F + c) * phi
    csol = sp.solve(sp.Eq(braket(phi, psi1), 0), c)[0]
    psi1 = psi1.subs(c, csol)
    assert sp.simplify(radial_op(psi1, E0) - (HRphi - E4 * phi)) == 0
    S = sp.simplify(braket(HRpphi, psi1) / braket(phi, phi))
    return Fp, S


def main():
    t0 = time.time()
    lines = []

    def log(s):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    log("W5 stage D7, parts 1 to 1c: S_HR = <H_R' G' H_R> in the one-electron limit, hydrogen-like 1s to 5s (exact, SymPy)")
    log("Nothing here is compared with a printed number; compare_d7.py does that after this output is pushed.")
    log("")
    out = {"stage": "D7 part 1", "reduction": part_a(log), "states": {}}
    log("")
    Fp, S_dl = shr_dalgarno_lewis_1s()
    log(f"B.  1s, Dalgarno-Lewis: F'(r) = {Fp}; S_HR(1s) = {S_dl}")
    for n in NS:
        res = shr_ansatz(n, K=4 if n <= 2 else n + 3)
        log(f"C.  {n}s, ansatz exp(-Z r/{n})[P + ln(r) R]: E0 = {res['E0']}, <H_R> = E^(4) = {res['E4']},"
            f" S_HR({n}s) = {res['S']}  (free homogeneous coefficients set by orthogonality: {res['free_homogeneous']})")
        log(f"    psi1 = {res['psi1']}")
        out["states"][f"{n}s"] = {"E0": str(res["E0"]), "E4": str(res["E4"]), "S_HR": str(sp.factor(res["S"]))}
    same = sp.simplify(S_dl - sp.sympify(out["states"]["1s"]["S_HR"], locals={"Z": Z})) == 0
    log(f"    1s: the two routes agree: {same}")
    assert same
    # Dirac check of E^(4): the Breit energy of an nS state is -(Z^4/(2 n^4))(n - 3/4) (j = 1/2)
    for n in NS:
        e4 = sp.sympify(out["states"][f"{n}s"]["E4"], locals={"Z": Z})
        dirac = -(Z**4 / (2 * n**4)) * (n - sp.Rational(3, 4))
        log(f"    {n}s: <H_R> = {e4} equals the Dirac alpha^2 term {sp.simplify(dirac)}: {sp.simplify(e4 - dirac) == 0}")
        assert sp.simplify(e4 - dirac) == 0
    # part 1b: the unique S_HR(nS)/Z^6 = sum_{k=3..6} c_k / n^k through the four states (a form with four
    # constants, as a closed formula for nS states would have; four states fix it)
    cs = sp.symbols("c3:7")
    eqs = [sp.Eq(sum(c / sp.Integer(n) ** (k + 3) for k, c in enumerate(cs)),
                 sp.sympify(out["states"][f"{n}s"]["S_HR"], locals={"Z": Z}) / Z**6) for n in NS[:4]]
    sol = sp.solve(eqs, cs, dict=True)
    assert len(sol) == 1
    fit = {f"1/n^{k + 3}": str(sol[0][c]) for k, c in enumerate(cs)}
    log(f"D.  the unique S_HR(nS)/Z^6 = c3/n^3 + c4/n^4 + c5/n^5 + c6/n^6 through n = 1 to 4: {fit}")
    out["fit_n1_to_n4"] = fit
    # part 1c: the fit through n = 1 to 4, evaluated at n = 5, against the direct 5s value (a test of the form)
    pred5 = sum(sol[0][c] / sp.Integer(5) ** (k + 3) for k, c in enumerate(cs)) * Z**6
    s5 = sp.sympify(out["states"]["5s"]["S_HR"], locals={"Z": Z})
    same5 = sp.simplify(pred5 - s5) == 0
    log(f"E.  the fit through n = 1 to 4 predicts S_HR(5s) = {pred5}; the direct 5s value is {s5}: {'equal' if same5 else 'DIFFER'}")
    out["fit_predicts_5s"] = {"predicted": str(pred5), "direct": str(s5), "equal": same5}
    log("")
    log(f"Runtime {time.time() - t0:.0f} s; sympy {sp.__version__}")
    (HERE / "d7_hydrogen_shr.json").write_text(json.dumps(out, indent=1) + "\n")
    (HERE / "d7_hydrogen_shr_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
