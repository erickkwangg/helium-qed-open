#!/usr/bin/env python3
"""Task W5, run 88, stage D13: what PT1's u leaves where the electrons meet, and at a nucleus (exact; SymPy).

    python helium/w5/d13_ee_residual.py      # writes d13_ee_residual_output.txt and d13_ee_residual.json

Why. NOTES 96d: in run 87's D^o trials (and in PT1's committed 3P^o rows) only the electron-electron unit form
T(E, E) of the Q_B rows still converges slowly. It gave a lead, not derived in code: PT1's u_E removes the 1/r^2
term of the source where the electrons meet, but (H - E) u_E also has the Coulomb term (1/r) u_E, of order 1/r with
a direction-dependent factor, and the source has a 1/r term of its own from the state's cusp. This file derives,
exactly, the 1/r^2 and 1/r terms of f - g = F - (H - E) U where the electrons meet (unit 'E' of Q_B) and, for
comparison, at nucleus 1 (unit 'N'), for every component of the full tensors F^{ji}, U^{ji} (so for the P^o and
D^o parts at once: they are fixed linear maps on (j, i), NOTES 96b).

Model (local expansions; every coefficient a free symbol or exact number):
  - Electrons meet: r = r1 - r2, R = (r1 + r2)/2 fixed; grad1 - grad2 = 2 grad_r and
    -(1/2)(lap1 + lap2) = -lap_r - (1/4) lap_R exactly. The triplet state is odd in r, so
        Psi^i = A_ik r_k (1 + r/4) + C_iklm r_k r_l r_m + r^2 D_ik r_k + O(r^4),
    the p-wave cusp factor (1 + r/4) being Kato's for the relative motion -lap_r + 1/r (a = 1/(2(l + 1)), l = 1;
    checked below from the radial equation). Source F_E^{ji} = (1/r^3)[r x (grad1 - grad2) Psi^i]^j; PT1's u,
    U_E^{ji} = (w/(2r))[r x (grad1 - grad2) Psi^i]^j with w = 1 - (R.r)^2/(R^2 + r^2/4)^2 (PT1's
    w = 4 r1^2 r2^2/(r1^2 + r2^2)^2 written in r and R; even in r, 1 - O(r^2)). g_E = (-lap_r + 1/r) U_E; the terms
    -(1/4) lap_R U_E, (V_N - E) U_E are bounded where the electrons meet (U_E is bounded there), so they cannot
    change the 1/r^2 and 1/r terms, and are left out.
  - Nucleus 1: r1 small, r2 fixed: Psi^i = S_i (1 - Z r1) + A_ik r1_k (1 - Z r1/2) + B_ikl r1_k r1_l + O(r1^3)
    (Kato's factors for -(1/2) lap1 - Z/r1: a = -Z/(l + 1)); F_N^{ji} = (1/r1^3)[r1 x grad1 Psi^i]^j,
    U_N^{ji} = (1/r1)[r1 x grad1 Psi^i]^j, g_N = (-(1/2) lap1 - Z/r1) U_N (the other terms are bounded).
Each residual is expanded along a ray r = t n (n one of three rational unit vectors) in powers of t; since it is
linear in the coefficients, taking each coefficient in turn (the others zero) gives the general result exactly.

A candidate u term is then tested the same way: the log term U_L^{ji} = (w/12) ln(r/(1 + r)) [r x (grad1 - grad2)
Psi^i]^j, which should remove the electron-electron 1/r term (the l = 1 part: r Y_1 is harmonic, so -lap_r of
r ln r Y_1 gives -3 Y_1/r, and 1/r of an l = 1 term has no power-law preimage; this is the r ln r part that
Hylleraas-type bases reach only slowly). Nothing here is a number of any row; it is a derivation, for a later
tool and rule.
"""

import json
import pathlib

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT_TXT = HERE / "d13_ee_residual_output.txt"
OUT_JSON = HERE / "d13_ee_residual.json"

x, y, z = sp.symbols("x y z", real=True)
t = sp.Symbol("t", positive=True)
Zs = sp.Symbol("Z", positive=True)
X = (x, y, z)
RAYS = ((sp.Rational(2, 7), sp.Rational(3, 7), sp.Rational(6, 7)),
        (sp.Rational(1, 3), sp.Rational(-2, 3), sp.Rational(2, 3)),
        (sp.Rational(-2, 11), sp.Rational(6, 11), sp.Rational(9, 11)))
R_FIXED = (sp.Rational(1, 2), sp.Rational(-1, 3), sp.Rational(3, 4))   # R for w (any R off the nuclei)


def eps(j, k, l):
    return sp.LeviCivita(j, k, l)


def cross_grad(psi, scale=1):
    """[r x (scale grad) psi]^j for j = 0, 1, 2 (psi a scalar function of x, y, z)."""
    g = [scale * sp.diff(psi, c) for c in X]
    return [sum(eps(j, k, l) * X[k] * g[l] for k in range(3) for l in range(3)) for j in range(3)]


def lap(f):
    return sum(sp.diff(f, c, 2) for c in X)


def on_ray(expr, n):
    """expr on the ray r = t n (n a unit vector, t > 0, so sqrt(x^2 + y^2 + z^2) becomes t)."""
    return expr.subs({x: t * n[0], y: t * n[1], z: t * n[2]}, simultaneous=True)


def laurent(expr, n, order=1):
    """The coefficients of t^-2, t^-1 and the rest (as an expression) of expr on the ray r = t n (t > 0)."""
    e = on_ray(expr, n)
    s = sp.expand(sp.series(e, t, 0, order).removeO())
    c2 = sp.simplify(s.coeff(t, -2))
    c1 = sp.simplify(s.coeff(t, -1))
    return c2, c1, s - c2 * t**-2 - c1 * t**-1


def cusp_factor(l, charge, mass_term):
    """Kato's a in r^l (1 + a r) for -mass_term lap + charge/r (radial equation at order r^(l-1))."""
    a = sp.Symbol("a", real=True)
    r = sp.Symbol("r", positive=True)
    f = r**l * (1 + a * r)
    eq = -mass_term * (sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r - l * (l + 1) * f / r**2) + charge * f / r
    lead = sp.expand(sp.simplify(eq / r**(l - 1))).subs(r, 0)
    return sp.solve(sp.Eq(lead, 0), a)[0]


def ee_fields(psi, with_log=False):
    """F_E and U_E (and U_L, if asked) components (j) for one scalar component psi of Psi^i (a function of r)."""
    r = sp.sqrt(x**2 + y**2 + z**2)
    Rv = R_FIXED
    Rr = sum(Rv[k] * X[k] for k in range(3))
    R2 = sum(c**2 for c in Rv)
    w = 1 - Rr**2 / (R2 + r**2 / 4) ** 2
    cg = cross_grad(psi, scale=2)                       # r x (grad1 - grad2) psi = r x 2 grad_r psi
    F = [c / r**3 for c in cg]
    U = [w / (2 * r) * c for c in cg]
    if with_log:
        U = [u + w / 12 * sp.log(r / (1 + r)) * c for u, c in zip(U, cg)]
    g = [-lap(u) + u / r for u in U]
    return F, U, g


def nuc_fields(psi):
    r1 = sp.sqrt(x**2 + y**2 + z**2)
    cg = cross_grad(psi)
    F = [c / r1**3 for c in cg]
    U = [c / r1 for c in cg]
    g = [-sp.Rational(1, 2) * lap(u) - Zs * u / r1 for u in U]
    return F, U, g


def ee_psi_terms():
    """The terms of one component Psi^i of the electron-meeting model, each with its free coefficient set to 1."""
    r = sp.sqrt(x**2 + y**2 + z**2)
    a = cusp_factor(1, 1, 1)
    out = {}
    for k in range(3):
        out[f"A_{k}"] = X[k] * (1 + a * r)
    out["C_xxy"] = x * x * y
    out["C_xyz"] = x * y * z
    out["C_zzz"] = z**3
    out["D_y"] = r**2 * y
    return out, a


def nuc_psi_terms():
    r1 = sp.sqrt(x**2 + y**2 + z**2)
    a0, a1 = cusp_factor(0, -Zs, sp.Rational(1, 2)), cusp_factor(1, -Zs, sp.Rational(1, 2))
    out = {"S": 1 + a0 * r1}
    for k in range(3):
        out[f"A_{k}"] = X[k] * (1 + a1 * r1)
    out["B_xy"] = x * y
    out["B_zz"] = z * z
    return out, (a0, a1)


def predicted_ee(name, n, with_log):
    """The derived 1/r coefficient for the electron-meeting residual: -(1/2)[n x e_k]^j for the A_k term
    (zero with the log term, and zero for the cubic terms)."""
    if not name.startswith("A_") or with_log:
        return [0, 0, 0]
    k = int(name[2])
    e = [1 if m == k else 0 for m in range(3)]
    return [-sp.Rational(1, 2) * sum(eps(j, p, q) * n[p] * e[q] for p in range(3) for q in range(3))
            for j in range(3)]


def predicted_nuc(name, n):
    """The derived 1/r1 coefficient at the nucleus: +(Z/2)[n x e_k]^j for the A_k term, -2 [n x B n]^j for the
    quadratic terms (an l = 2 part only), 0 for S."""
    if name == "S":
        return [0, 0, 0]
    if name.startswith("A_"):
        k = int(name[2])
        e = [1 if m == k else 0 for m in range(3)]
        return [Zs / 2 * sum(eps(j, p, q) * n[p] * e[q] for p in range(3) for q in range(3)) for j in range(3)]
    Bm = sp.zeros(3, 3)
    if name == "B_xy":
        Bm[0, 1] = Bm[1, 0] = sp.Rational(1, 2)
    else:
        Bm[2, 2] = 1
    Bn = [sum(Bm[q, m] * n[m] for m in range(3)) for q in range(3)]
    # F has (1/r1^3) r1 x (2 B r1) = (2/r1) n x B n; -(1/2) lap1 of U = 2 r1 (n x B n) (an l = 2 function of n)
    # gives (1/2)(6 - 2)(2/r1) = 4/r1 times it; the residual is (2 - 4)/r1
    return [-2 * sum(eps(j, p, q) * n[p] * Bn[q] for p in range(3) for q in range(3)) for j in range(3)]


def run():
    lines = ["Stage D13: the 1/r^2 and 1/r terms of f - g = F - (H - E) U, where the electrons meet (unit E of Q_B)",
             "and at nucleus 1 (unit N), for PT1's u and for PT1's u plus the log term U_L (exact, SymPy)", ""]
    record = {"stage": "D13", "cusp": {}, "ee": {}, "ee_log": {}, "nucleus": {}}
    ee_terms, a_ee = ee_psi_terms()
    nuc_terms, (a0, a1) = nuc_psi_terms()
    record["cusp"] = {"ee_p_wave": str(a_ee), "nucleus_s_wave": str(a0), "nucleus_p_wave": str(a1)}
    lines.append(f"Kato cusp factors from the radial equations: electrons meet, l = 1: a = {a_ee}; nucleus, l = 0: "
                 f"a = {a0}, l = 1: a = {a1}")
    all_ok = True
    for key, with_log in (("ee", False), ("ee_log", True)):
        lines += ["", ("PT1's u_E plus the log term U_L" if with_log else "PT1's u_E") + ", electrons meet:"]
        for name, psi in ee_terms.items():
            F, U, g = ee_fields(psi, with_log=with_log)
            for ni, n in enumerate(RAYS):
                c2s, c1s = [], []
                for j in range(3):
                    c2, c1, _ = laurent(F[j] - g[j], n)
                    c2s.append(c2)
                    c1s.append(c1)
                pred = predicted_ee(name, n, with_log)
                ok = all(sp.simplify(c) == 0 for c in c2s) and all(sp.simplify(c - p) == 0 for c, p in zip(c1s, pred))
                all_ok &= ok
                record[key][f"{name} ray{ni}"] = {"t^-2": [str(c) for c in c2s], "t^-1": [str(c) for c in c1s],
                                                  "predicted_t^-1": [str(p) for p in pred], "ok": bool(ok)}
                lines.append(f"  {name:6s} ray {ni}: t^-2 {[str(c) for c in c2s]}, t^-1 {[str(c) for c in c1s]}"
                             f" {'= derived' if ok else 'DIFFERS from derived'}")
    lines += ["", "PT1's u_N, nucleus 1:"]
    for name, psi in nuc_terms.items():
        F, U, g = nuc_fields(psi)
        for ni, n in enumerate(RAYS):
            c2s, c1s = [], []
            for j in range(3):
                c2, c1, _ = laurent(F[j] - g[j], n)
                c2s.append(c2)
                c1s.append(c1)
            pred = predicted_nuc(name, n)
            ok = all(sp.simplify(c) == 0 for c in c2s) and all(sp.simplify(c - p) == 0 for c, p in zip(c1s, pred))
            all_ok &= ok
            record["nucleus"][f"{name} ray{ni}"] = {"t^-2": [str(c) for c in c2s], "t^-1": [str(c) for c in c1s],
                                                    "predicted_t^-1": [str(p) for p in pred], "ok": bool(ok)}
            lines.append(f"  {name:6s} ray {ni}: t^-2 {[str(c) for c in c2s]}, t^-1 {[str(c) for c in c1s]}"
                         f" {'= derived' if ok else 'DIFFERS from derived'}")
    record["all_as_derived"] = bool(all_ok)
    lines += ["", "Result (exact, for every component (j, i) and hence for the P^o and D^o parts alike):",
              "  electrons meet, PT1's u_E: no 1/r^2 term; a 1/r term -(1/2)[n x A^(i.)]^j / r from the p-wave part",
              "    (source +(1/2), Coulomb term of (H - E) u_E -1); the cubic terms give none. It is an l = 1 term.",
              "  with U_L = (w/12) ln(r/(1 + r)) [r x (grad1 - grad2) Psi^i]^j added: no 1/r^2 and no 1/r term.",
              "  nucleus, PT1's u_N: no 1/r1^2 term; a 1/r1 term +(Z/2)[n x A^(i.)]^j / r1 (l = 1) from the p-wave part",
              "    and -2 [n x B^(i) n]^j / r1 (l = 2) from the d-wave part; the s-wave part gives none.",
              f"All coefficients as derived: {all_ok}"]
    text = "\n".join(lines) + "\n"
    return record, text


def main():
    record, text = run()
    OUT_JSON.write_text(json.dumps(record, indent=1) + "\n")
    OUT_TXT.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
