#!/usr/bin/env python3
"""W5 stage D9, part 4b: PYP21's expectation-value identity (ident), derived.

PYP21 = arXiv:2103.01037v2, hea7lamb_v2.tex lines 262-266 (eq. ident), used by stage D9 part 4 (d9_se_qbasis.py) to put
our coefficients in the paper's operator basis:
    p^i (delta^ij/r^3 - 3 r^i r^j/r^5) p^j = (2 pi/3) p delta^3(r) p + (Z/4)(r1/r1^3 - r2/r2^3).r/r^3 - 1/(2 r^4),
an identity between expectation values on eigenstates of H0 = p1^2/2 + p2^2/2 - Z/r1 - Z/r2 + 1/r whose spatial wave
function vanishes at r = 0 (triplets). Here r = r1 - r2, p = (p1 - p2)/2 (conjugate to r), P = p1 + p2, R = (r1 + r2)/2,
so p1^2/2 + p2^2/2 = P^2/4 + p^2. Exact (SymPy); nothing printed is used except the statement being derived.

Derivation (each step checked in code below):
  1. W = F.p + p.F with F = r/r^3 = -grad(1/r) (in r, at fixed R). For an eigenstate, <[H0, W]> = 0.
  2. [p^2, W] = -2i [M^ij p^j p^i + p^i M^ij p^j] - [G^i p^i + p^i G^i], M^ij = d_j F^i, G^i = lap F^i (checked on a
     test function with explicit F, away from r = 0). [P^2/4, W] = 0. [V, W] = 2i F.grad_r V (checked likewise).
  3. For a real state: <G.p + p.G> = 0; <M^ij p^j p^i> = T1 - (1/2) int (d_i d_j M^ij) psi^2 with T1 = <p^i M^ij p^j>
     (integration by parts; tested together with steps 4 and 5 by the exact model checks of step 6).
  4. Distributions at r = 0: d_j (r^i/r^3) = PV[delta^ij/r^3 - 3 r^i r^j/r^5] + (4 pi/3) delta^ij delta^3(r) (the flux
     of r^i n^j/r^3 through a small sphere, integrated exactly), and lap(1/r) = -4 pi delta^3(r) (flux 4 pi), so
     d_i d_j M^ij = 4 pi lap delta^3(r). For psi(r = 0) = 0: int psi^2 lap delta^3 = 2 |grad_r psi|^2 at r = 0 =
     2 <p delta^3(r) p>.
  5. Hence (solved in code from the fluxes of step 4) Q64 = (2 pi/3) <p delta p> + (1/2) <F.grad_r V>, with
     F.grad_r V = (Z/2)(r1/r1^3 - r2/r2^3).r/r^3 - 1/r^4 for helium's V (checked symbolically): eq. (ident).
  6. The general form Q64 = (2 pi/3)|grad psi(0)|^2 + (1/2)<F.grad V> is checked exactly on two solvable p-wave states
     of one particle in r: psi = z exp(-r^2/2) of p^2 + r^2, and psi = z exp(-kappa r) of p^2 - 4 kappa/r (Coulomb).
     Negative controls: without the (2 pi/3) term, or with a state that is not an eigenstate, the identity fails.
  7. With 1 <-> 2 symmetry, (r2/r2^3).r/r^3 has the expectation value -Q18, so (ident) reads
     Q64 = Q6T/6 + (Z/2) Q18 - Q10/2, the form d9_se_qbasis.py uses.

Output: helium/w5/d9_ident.json and d9_ident_output.txt.   Run: python helium/w5/d9_ident.py   (about 10 s)
"""

import json
import sys
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
x, y, z = sp.symbols("x y z", real=True)
X = (x, y, z)
rr = sp.sqrt(x**2 + y**2 + z**2)
I = sp.I


def grad(f):
    return [sp.diff(f, v) for v in X]


def p_op(i, f):          # p^i f = -i d_i f
    return -I * sp.diff(f, X[i])


def psq(f):              # p^2 f = -lap f
    return -sum(sp.diff(f, v, 2) for v in X)


def W_op(F, f):          # (F.p + p.F) f
    return sum(F[i] * p_op(i, f) + p_op(i, F[i] * f) for i in range(3))


def main():
    lines, checks = [], []

    def log(s=""):
        print(s)
        lines.append(s)
        sys.stdout.flush()

    def check(name, ok, detail=""):
        checks.append({"check": name, "pass": bool(ok), "detail": str(detail)})
        log(f"  [{'pass' if ok else 'FAIL'}] {name}" + (f": {detail}" if detail else ""))

    log("W5 stage D9 part 4b: PYP21's identity (ident), lines 262-266, derived (exact, SymPy)")
    F = [v / rr**3 for v in X]
    M = [[sp.diff(F[i], X[j]) for j in range(3)] for i in range(3)]
    G = [sum(sp.diff(F[i], v, 2) for v in X) for i in range(3)]
    f = sp.Function("f")(x, y, z)
    pt = {x: sp.Rational(3, 7), y: -sp.Rational(2, 5), z: sp.Rational(5, 11)}
    log("1-2. Commutators on a test function f, at a point away from r = 0:")
    lhs = psq(W_op(F, f)) - W_op(F, psq(f))
    rhs = (-2 * I * sum(M[i][j] * p_op(j, p_op(i, f)) + p_op(i, M[i][j] * p_op(j, f)) for i in range(3) for j in range(3))
           - sum(G[i] * p_op(i, f) + p_op(i, G[i] * f) for i in range(3)))
    d = sp.simplify(sp.expand((lhs - rhs).doit()))
    check("[p^2, W] = -2i [M^ij p^j p^i + p^i M^ij p^j] - [G.p + p.G], M^ij = d_j F^i, G = lap F", d == 0)
    check("G = lap(r/r^3) = 0 away from r = 0", all(sp.simplify(g) == 0 for g in G))
    Vt = sp.Function("V")(x, y, z)
    dV = sp.simplify(sp.expand((Vt * W_op(F, f) - W_op(F, Vt * f)).doit() - 2 * I * sum(F[i] * sp.diff(Vt, X[i]) for i in range(3)) * f))
    check("[V, W] = 2i F.grad V for any multiplicative V", dV == 0)
    # helium's potential in r at fixed R: r1 = R + r/2, r2 = R - r/2
    Rx, Ry, Rz, Z = sp.symbols("Rx Ry Rz Z", real=True)
    r1 = [Rx + x / 2, Ry + y / 2, Rz + z / 2]
    r2 = [Rx - x / 2, Ry - y / 2, Rz - z / 2]
    n1 = sp.sqrt(sum(c**2 for c in r1))
    n2 = sp.sqrt(sum(c**2 for c in r2))
    V = -Z / n1 - Z / n2 + 1 / rr
    FdV = sum(F[i] * sp.diff(V, X[i]) for i in range(3))
    target = Z / 2 * sum((r1[i] / n1**3 - r2[i] / n2**3) * X[i] for i in range(3)) / rr**3 - 1 / rr**4
    ptR = dict(pt)
    ptR.update({Rx: sp.Rational(1, 3), Ry: sp.Rational(1, 4), Rz: -sp.Rational(2, 9), Z: 2})
    check("helium: F.grad_r V = (Z/2)(r1/r1^3 - r2/r2^3).r/r^3 - 1/r^4 (exact at a rational point and simplified)",
          sp.simplify(FdV - target) == 0 and sp.simplify((FdV - target).subs(ptR)) == 0)
    log("4. Distributions at r = 0 (fluxes through a sphere of radius a, exact):")
    th, ph, a = sp.symbols("theta phi a", positive=True)
    nvec = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    flux = [[sp.integrate(sp.integrate(nvec[i] * nvec[j] / a**2 * a**2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
             for j in range(3)] for i in range(3)]
    check("flux of r^i n^j/r^3 through the sphere = (4 pi/3) delta^ij, so d_j(r^i/r^3) has (4 pi/3) delta^ij delta^3(r)",
          all(sp.simplify(flux[i][j] - (4 * sp.pi / 3 if i == j else 0)) == 0 for i in range(3) for j in range(3)))
    fl = sp.integrate(sp.integrate(sum(-c / a**2 * c for c in nvec) * a**2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
    check("flux of grad(1/r) = -4 pi, so lap(1/r) = -4 pi delta^3(r)", sp.simplify(fl + 4 * sp.pi) == 0)
    trace_pv = sp.simplify(sum(M[i][i] for i in range(3)))
    check("the principal-value part of d_j(r^i/r^3) is traceless away from r = 0", trace_pv == 0)
    log("5. <[p^2, W]> + <[V, W]> = 0 solved for Q64 (symbols: D = <p delta^3(r) p>, A = <F.grad V>):")
    T, D, A = sp.symbols("Q64 D A")
    c_delta = sp.simplify(flux[0][0])          # d_j(r^i/r^3) = PV + c_delta delta^ij delta^3(r)
    c_lap = sp.simplify(-fl)                   # d_i d_j M^ij = d_i lap F^i = c_lap lap delta^3(r)
    T1 = T + c_delta * D                       # <p^i M^ij p^j> = Q64 + c_delta <p delta p>
    Mpp = T1 - sp.Rational(1, 2) * c_lap * 2 * D   # <M^ij p^j p^i>, with int psi^2 lap delta = 2 <p delta p>
    sol = sp.solve(sp.Eq(-2 * I * (Mpp + T1) + 2 * I * A, 0), T)
    Q64_formula = sp.expand(sol[0])
    log(f"   Q64 = {Q64_formula}")
    check("the solved form is Q64 = (2 pi/3) D + A/2", sp.simplify(Q64_formula - (2 * sp.pi / 3 * D + A / 2)) == 0)
    log("6. Exact checks on solvable p-wave states (one particle in r; Q64 by angular average first):")
    r_, c_, s_ = sp.symbols("r c s", positive=True)

    def model(psi, Vm, E_expected, label):
        # eigenstate test
        Hpsi = psq(psi) + Vm * psi
        eig = sp.simplify(Hpsi / psi)
        # Q64 = int (d psi) K (d psi), K = (delta r^2 - 3 r r)/r^5, angular average first
        gp = grad(psi)
        K = [[((1 if i == j else 0) * rr**2 - 3 * X[i] * X[j]) / rr**5 for j in range(3)] for i in range(3)]
        dens = sum(gp[i] * K[i][j] * gp[j] for i in range(3) for j in range(3))
        sph = {x: r_ * sp.sin(th) * sp.cos(ph), y: r_ * sp.sin(th) * sp.sin(ph), z: r_ * sp.cos(th)}
        dens_s = sp.simplify(dens.subs(sph))
        ang = sp.integrate(sp.integrate(sp.expand(sp.simplify(dens_s * sp.sin(th))), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi))
        Q64 = sp.integrate(sp.simplify(ang * r_**2), (r_, 0, sp.oo))
        g0 = sp.simplify(sum(sp.limit(sp.limit(sp.limit(g, x, 0), y, 0), z, 0)**2 for g in gp))
        FdVm = sp.simplify(sum(F[i] * sp.diff(Vm, X[i]) for i in range(3)) * psi**2)
        avg = sp.integrate(sp.integrate(sp.expand(sp.simplify(FdVm.subs(sph) * sp.sin(th))), (ph, 0, 2 * sp.pi)),
                           (th, 0, sp.pi))
        FdV_exp = sp.integrate(sp.simplify(avg * r_**2), (r_, 0, sp.oo))
        rhs = Q64_formula.subs({D: g0, A: FdV_exp})
        lap0 = sp.limit(sp.limit(sp.limit(sp.simplify(-psq(psi**2)), x, 0), y, 0), z, 0)
        return eig, sp.simplify(Q64), sp.simplify(g0), sp.simplify(FdV_exp), sp.simplify(rhs), sp.simplify(lap0)

    out_models = {}
    for label, psi, Vm, Eexp in (("oscillator p-state z exp(-r^2/2), H = p^2 + r^2", z * sp.exp(-rr**2 / 2), rr**2, 5),
                                 ("Coulomb p-state z exp(-r/2), H = p^2 - 2/r", z * sp.exp(-rr / 2), -2 / rr,
                                  -sp.Rational(1, 4))):
        eig, Q64, g0, FdV_exp, rhs, lap0 = model(psi, Vm, Eexp, label)
        log(f"   {label}: H psi/psi = {eig}; Q64 = {Q64}; |grad psi(0)|^2 = {g0}; <F.grad V> = {FdV_exp}")
        check(f"{label}: an eigenstate (eigenvalue {Eexp})", sp.simplify(eig - Eexp) == 0)
        check(f"{label}: psi(0) = 0 and lap(psi^2) at 0 = 2 |grad psi(0)|^2 (the rule of step 4)",
              sp.limit(sp.limit(sp.limit(psi, x, 0), y, 0), z, 0) == 0 and sp.simplify(lap0 - 2 * g0) == 0)
        check(f"{label}: Q64 = (2 pi/3)|grad psi(0)|^2 + (1/2)<F.grad V> (the solved form)", sp.simplify(Q64 - rhs) == 0,
              f"{Q64} = {rhs}")
        check(f"{label}: negative control, without the (2 pi/3) term it fails",
              sp.simplify(Q64 - FdV_exp / 2) != 0)
        out_models[label] = {"Q64": str(Q64), "grad_psi0_sq": str(g0), "F.gradV": str(FdV_exp)}
    # a state that is not an eigenstate of the oscillator Hamiltonian: the identity must fail
    eig, Q64, g0, FdV_exp, rhs, _ = model(z * sp.exp(-rr**2), rr**2, None, "control")
    check("negative control: z exp(-r^2) is no eigenstate of p^2 + r^2, and the identity fails for it",
          sp.simplify(eig - sp.simplify(eig).subs({x: 0, y: 0, z: 1})) != 0 and sp.simplify(Q64 - rhs) != 0,
          f"Q64 = {Q64}, rhs = {rhs}")
    log("7. On helium's triplet states, with 1 <-> 2 symmetry: <(r2/r2^3).r/r^3> = -Q18, <4 pi p delta p> = Q6T, so")
    log("   (ident) is Q64 = Q6T/6 + (Z/2) Q18 - Q10/2 (the form used by d9_se_qbasis.py).")
    six = sp.Rational(2, 3) * sp.pi / (4 * sp.pi)
    check("(2 pi/3) <p delta p> = Q6T/6 and (Z/4)(Q18 + Q18) = (Z/2) Q18", six == sp.Rational(1, 6))
    ok = all(c["pass"] for c in checks)
    log(f"All {len(checks)} checks pass: {ok}")
    res = {"stage": "W5 D9 part 4b: PYP21's identity (ident) derived",
           "statement": "Q64 = (2 pi/3) <p delta^3(r) p> + (Z/4) <(r1/r1^3 - r2/r2^3).r/r^3> - <1/r^4>/2 on eigenstates "
                        "of H0 whose spatial wave function vanishes at r = 0; with 1 <-> 2 symmetry Q64 = Q6T/6 + (Z/2) Q18 "
                        "- Q10/2",
           "route": "<[H0, W]> = 0 with W = F.p + p.F, F = r/r^3; distributions d_j(r^i/r^3) and lap(1/r) at r = 0",
           "models": out_models, "checks": checks, "all_checks_pass": ok}
    (HERE / "d9_ident.json").write_text(json.dumps(res, indent=1) + "\n")
    (HERE / "d9_ident_output.txt").write_text("\n".join(lines) + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
