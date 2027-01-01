#!/usr/bin/env python3
"""Task W5, run 78: stage D12, an explicit function u_D for the Q_D sources of the 2^3P spin rows, so that
PT1's transformed second-order sum (pt_transformed_p.py) can be applied to them. A derivation in code: parts 1
to 3 are exact (SymPy); part 4 is a numerical check on model functions (mpmath at 50 digits), an **estimate**.
No row, value or published number is computed or used here.

    python helium/w5/d12_qd_uc.py        # writes d12_qd_uc.json and prints the record (d12_qd_uc_output.txt)

Why (NOTES 86f, 86i). Rule PS2 (ps_sources.qd_row) forms PYP21 Table 3's three Q_D rows of 2^3P (3P^o, 3D^o,
3F^o) as plain sums, because the source X^{ijk} = Q_D^{ij} Psi^k, Q_D^{ij} = (delta^ij/r^3 - 3 r^i r^j/r^5)/2,
r = r1 - r2, behaves like 1/r^2 where the electrons meet: it is not square integrable, and the plain sums
converge slowly (PS2's 3P^o tail has power 0.84). PT1's identity (pt_transformed_p.py's docstring)

    <f|G|f> = <f - g|G|f - g> - 2 <f|P u> + <g|P u>,   g = (H - E) u,

holds for any u of the family's symmetry, but its code builds u only for Q_B and Q_C. This file derives a u
for Q_D whose g cancels X's 1/r^2 term, so that f - g is square integrable, as PT1's u does for Q_B and Q_C.

What is derived.
 1. Near r = 0, at fixed R = (r1 + r2)/2, a spin-triplet state is odd in r, so
        Psi^k = r^l A^{lk}(R) + |r| r^l B^{lk}(R) + O(r^3)        (the |r| term is the electrons' cusp),
        X^{ijk} = S^{ijl}(n) A^{lk} / r^2 + O(1/r),   S^{ijl} = (1/2)(delta^ij n^l - 3 n^i n^j n^l),  n = r/|r|.
    With R and r, -(lap1 + lap2)/2 = -lap_R/4 - lap_r, so on a bounded u near r = 0, H - E = -lap_r + O(1/r).
 2. Ansatz u0^{ijk} = M^{ijl}(n) A^{lk} with M = a delta^ij n^l + b n^i n^j n^l + c (delta^il n^j + delta^jl n^i):
    the general function of degree 0 in r that is odd in n, symmetric in (i, j) and linear in A with A's second
    index k kept (-lap_r does not touch k). Requiring -lap_r u0 = S A/r^2 for all 27 components (exactly, as
    polynomial identities) gives a linear system in (a, b, c) whose only solution is
        a = 1/8,  b = -1/8,  c = -1/8.
    M is traceless in (i, j). (A degree-0 harmonic function is a constant, which is even, so no odd function
    of degree 0 can be added: the solution is unique, as the system's rank 3 shows.)
    Control: the same ansatz for PT1's 'E' source of Q_B, F^{ji} = [r x (grad1 - grad2) Psi^i]^j / r^3
    = 2 eps^{jab} n^a A^{bi}/r^2, gives u^{ji} = eps^{jab} n^a A^{bi} = [r x (grad1 - grad2) Psi^i]^j/(2|r|),
    which is PT1's u ('1/r^3 -> w/(2r)') with w = 1.
 3. Field form, for code that has Psi and its gradient (as PT1's code has): with d_r = (grad1 - grad2)/2 (the
    gradient in r at fixed R) and Psi linear in r,
        M^{ijl} A^{lk} = U^{ijk} = (1/8) [ (delta^ij - n^i n^j) Psi^k/|r| - n^j d_r^i Psi^k - n^i d_r^j Psi^k ]
    (exactly, for any constant A). For the full Psi, U's trace in (i, j) is (Psi^k - r . d_r Psi^k)/(4|r|), which
    is O(|r|) (the cusp term), so taking U's traceless part changes U only at O(|r|). Then
        u_D = w U_tl,   w = 4 r1^2 r2^2/(r1^2 + r2^2)^2     (PT1's w: 1 - O(r^2) where the electrons meet,
                                                            ~ 4 r_a^2/r_b^2 at nucleus a),
    U_tl = U - (1/3) delta^ij U^{llk}. Without w, U has a direction-dependent constant at each nucleus (from the
    nuclear cusp of d_r Psi), and -lap of that would give a 1/r_a^2 term (NOTES 12c's lesson, in PT1's docstring).
    u_D has X's symmetries: covariant under rotations, odd under exchange (triplet), odd under parity. Its family
    parts (el3_p_sym.parts: T1 for 3P^o, T2 for 3D^o, T3 for 3F^o) are linear with constant coefficients, so
    (H - E) commutes with them and each part of f - g is the part of X - (H - E) u_D.
 4. Model check (an estimate, mpmath at 50 digits, Laplacians by central differences with step h = 1e-8 of the
    distance to the singular point): two model triplet P^o functions Psi^k = r1^k phi(r1, r2, r12)
    - r2^k phi(r2, r1, r12) with nuclear and electron cusps (MODELS); the residual rho = X - (H - E) u at points
    approaching (a) the electron coalescence (R fixed, r = t m, three directions m) and (b) nucleus 1 (r2 fixed,
    r1 = t m), t = 1e-2 to 1e-5; for u = 0, u = U_tl (no w) and u = u_D. A term ~ t^-p shows as max |rho| t^p
    tending to a nonzero constant. Expected: (a) X ~ t^-2; with U_tl or u_D, rho ~ t^-1 (square integrable);
    (b) X bounded; u_D's rho at most ~ t^-1; U_tl's ~ t^-2 (not square integrable: w is needed).

What is not done here: any row. A rule that forms PS2's 3P^o (Q_D) row by PT1's transformed sum with T1(u_D)
(and the 3D^o and 3F^o rows with T2, T3) needs u_D's values and gradients at the quadrature points (the
gradient takes Psi's Hessian, which hessian.cartesian_derivatives gives, as PT1's code uses), checks like PT1's
A to F, and a push before its rows.
"""

import json
import math
import pathlib
import sys
import time
from itertools import product

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT_JSON = HERE / "d12_qd_uc.json"

COEFFS = {"a": sp.Rational(1, 8), "b": sp.Rational(-1, 8), "c": sp.Rational(-1, 8)}   # the derived values
DPS = 50
Z = 2
with mp.workprec(53):                # any constant: it multiplies the bounded u only. Parsed at 53 bits whatever
    E_MODEL = mp.mpf("-2.133")       # precision is current at import (run 90): the committed record was made in a
                                     # fresh process, at mpmath's default 53 bits (its E_model, printed at 50 digits,
                                     # is that value); an earlier module left at more digits gave another E_MODEL
TS = ("1e-2", "1e-3", "1e-4", "1e-5")
R_FIXED = ("0.31", "-0.22", "0.47")  # R for the coalescence points
R2_FIXED = ("0.5", "0.3", "-0.4")    # r2 for the points at nucleus 1
DIRECTIONS = (("1", "0", "0"), ("1", "2", "-2"), ("-0.6", "0.48", "0.64"))
MODELS = {   # phi(r1, r2, r12): nuclear cusp exp(-2 r1); an r12 term gives the electrons' cusp |r| r^l B^{lk}
    "F1": "exp(-2*s1 - s2/2)*(1 + s12/4)",
    "F2": "exp(-2*s1 - 7*s2/10)*(1 + s2/2 + 3*s12/10 + s1*s12/5)",
}

_x, _y, _z = sp.symbols("x y z", real=True)
_XS = (_x, _y, _z)
_D = sp.eye(3)


def _n():
    r = sp.sqrt(_x**2 + _y**2 + _z**2)
    return r, [v / r for v in _XS]


def _lap(f, xs=_XS):
    return sum(sp.diff(f, v, 2) for v in xs)


def _poly_zero_coeffs(expr, r):
    """expr is P(x, y, z)/r^3 with P a polynomial: the coefficients of P (exact)."""
    num = sp.expand(sp.simplify(expr * r**3))
    return sp.Poly(num, *_XS).coeffs()      # raises PolynomialError if num is not a polynomial


def part_ansatz(log=print):
    """Part 2: -lap_r M^{ijl} = S^{ijl}/r^2 for all 27 (i, j, l): the linear system in (a, b, c), its rank and
    its solution; the solution checked as an identity; M's trace; the control for Q_B's 'E' term."""
    r, n = _n()
    a, b, c = sp.symbols("a b c")

    def M(i, j, l, aa=a, bb=b, cc=c):
        return aa * _D[i, j] * n[l] + bb * n[i] * n[j] * n[l] + cc * (_D[i, l] * n[j] + _D[j, l] * n[i])

    def S(i, j, l):
        return sp.Rational(1, 2) * (_D[i, j] * n[l] - 3 * n[i] * n[j] * n[l])

    eqs = []
    for i, j, l in product(range(3), repeat=3):
        eqs += [e for e in _poly_zero_coeffs(-_lap(M(i, j, l)) * r**2 - S(i, j, l), r) if e != 0]
    eqs = list(dict.fromkeys(sp.expand(e) for e in eqs))
    A, rhs = sp.linear_eq_to_matrix(eqs, [a, b, c])
    sol = sp.solve(eqs, [a, b, c], dict=True)
    log(f"  part 2: {len(eqs)} distinct linear equations in (a, b, c), rank {A.rank()}; solution {sol}")
    if len(sol) != 1 or {k.name: v for k, v in sol[0].items()} != COEFFS:
        raise RuntimeError(f"ansatz solution {sol} is not {COEFFS}")
    # the solution as an identity, component by component (exact)
    ident = all(sp.simplify(-_lap(M(i, j, l, *COEFFS.values())) * r**2 - S(i, j, l)) == 0
                for i, j, l in product(range(3), repeat=3))
    trace = all(sp.simplify(sum(M(i, i, l, *COEFFS.values()) for i in range(3))) == 0 for l in range(3))
    sym = all(sp.simplify(M(i, j, l, *COEFFS.values()) - M(j, i, l, *COEFFS.values())) == 0
              for i, j, l in product(range(3), repeat=3))
    # the source has both an L = 1 and an L = 3 part (so both kinds of term are needed)
    Y3 = lambda i, j, l: n[i] * n[j] * n[l] - (_D[i, j] * n[l] + _D[i, l] * n[j] + _D[j, l] * n[i]) / 5
    s_l3 = sp.simplify(sum((S(i, j, l) * Y3(i, j, l)) for i, j, l in product(range(3), repeat=3)))
    s_l1 = sp.simplify(sum(S(i, i, l) * n[l] + S(i, l, i) * n[l] for i, l in product(range(3), repeat=2)))
    # control: Q_B's 'E' source near r = 0, F^{ji} = 2 eps^{jab} n^a A^{bi}/r^2; ansatz u^{ji} = k eps^{jab} n^a A^{bi}
    k = sp.symbols("k")
    Asym = sp.Matrix(3, 3, lambda p, q: sp.Symbol(f"A{p}{q}"))
    eps3 = sp.LeviCivita
    ctrl_eqs = []
    for jj, ii in product(range(3), repeat=2):
        u = sum(k * eps3(jj, aa_, bb_) * n[aa_] * Asym[bb_, ii] for aa_ in range(3) for bb_ in range(3))
        F = sum(2 * eps3(jj, aa_, bb_) * n[aa_] * Asym[bb_, ii] for aa_ in range(3) for bb_ in range(3)) / r**2
        diff = sp.simplify((-_lap(u) - F) * r**3)
        ctrl_eqs += [e for e in sp.Poly(sp.expand(diff), *_XS, *Asym).coeffs() if e != 0]
    ctrl = sp.solve(list(dict.fromkeys(ctrl_eqs)), [k], dict=True)
    log(f"  part 2: the solution satisfies all 27 components exactly: {ident}; M traceless in (i, j): {trace}; "
        f"symmetric: {sym}")
    log(f"  part 2: the source's L = 3 part (S . Y3) = {s_l3}, its L = 1 contractions = {s_l1} (both nonzero: "
        f"both kinds of term are needed)")
    log(f"  part 2 control (Q_B's 'E' term): k = {ctrl}; PT1's u = [r x (grad1 - grad2) Psi]/(2|r|) is k = 1")
    return {"equations": len(eqs), "rank": int(A.rank()), "solution": {k_.name: str(v) for k_, v in sol[0].items()},
            "identity_all_27": bool(ident), "traceless": bool(trace), "symmetric": bool(sym),
            "source_L3_norm": str(s_l3), "source_L1_contraction": str(s_l1),
            "control_QB_E_k": [str(s[k]) for s in ctrl]}


def part_field_form(log=print):
    """Part 3: U^{ijk} = (1/8)[(delta^ij - n^i n^j) Psi^k/|r| - n^j d_r^i Psi^k - n^i d_r^j Psi^k] equals
    M^{ijl} A^{lk} for Psi^k = r^l A^{lk} (A constant, all nine entries symbols); U's trace for
    Psi^k = r^l A^{lk} + |r| r^l B^{lk}."""
    r, n = _n()
    A = sp.Matrix(3, 3, lambda p, q: sp.Symbol(f"A{p}{q}"))
    B = sp.Matrix(3, 3, lambda p, q: sp.Symbol(f"B{p}{q}"))
    a, b, c = COEFFS.values()

    def U(psi):
        dpsi = [[sp.diff(psi[k], _XS[i]) for k in range(3)] for i in range(3)]      # d_r^i Psi^k
        return {(i, j, k): sp.Rational(1, 8) * ((_D[i, j] - n[i] * n[j]) * psi[k] / r - n[j] * dpsi[i][k]
                                                - n[i] * dpsi[j][k])
                for i, j, k in product(range(3), repeat=3)}

    psi_lin = [sum(_XS[l] * A[l, k] for l in range(3)) for k in range(3)]
    Ul = U(psi_lin)
    ok = all(sp.simplify(Ul[i, j, k] - sum((a * _D[i, j] * n[l] + b * n[i] * n[j] * n[l]
                                             + c * (_D[i, l] * n[j] + _D[j, l] * n[i])) * A[l, k]
                                            for l in range(3))) == 0
             for i, j, k in product(range(3), repeat=3))
    psi_cusp = [psi_lin[k] + r * sum(_XS[l] * B[l, k] for l in range(3)) for k in range(3)]
    Uc = U(psi_cusp)
    tr_expected = [sp.Rational(-1, 4) * sum(_XS[l] * B[l, k] for l in range(3)) for k in range(3)]  # (Psi - r.d_r Psi)/(4r)
    tr_ok = all(sp.simplify(sum(Uc[i, i, k] for i in range(3)) - tr_expected[k]) == 0 for k in range(3))
    log(f"  part 3: U = M A for Psi linear in r, all 27 components, A general: {ok}")
    log(f"  part 3: with the cusp term, U's trace in (i, j) is -(1/4) r^l B^{{lk}} = O(|r|): {tr_ok}")
    return {"field_form_equals_MA": bool(ok), "trace_with_cusp_is_O_r": bool(tr_ok),
            "trace_with_cusp": "-(1/4) r^l B^{lk}"}


# ------------------------------------------------------------------ part 4: model check (mpmath)

def _model_functions(phi_text):
    """Psi^k and its gradients (6) for a model, as mpmath callables of the six coordinates."""
    x1 = sp.symbols("x1 y1 z1", real=True)
    x2 = sp.symbols("x2 y2 z2", real=True)
    s1 = sp.sqrt(sum(v**2 for v in x1))
    s2 = sp.sqrt(sum(v**2 for v in x2))
    s12 = sp.sqrt(sum((p - q) ** 2 for p, q in zip(x1, x2)))
    S1, S2, S12 = sp.symbols("s1 s2 s12")
    phi = sp.sympify(phi_text, locals={"s1": S1, "s2": S2, "s12": S12})
    phi12 = phi.subs({S1: s1, S2: s2, S12: s12}, simultaneous=True)
    phi21 = phi.subs({S1: s2, S2: s1, S12: s12}, simultaneous=True)
    psi = [x1[k] * phi12 - x2[k] * phi21 for k in range(3)]
    coords = list(x1) + list(x2)
    grad = [[sp.diff(psi[k], v) for v in coords] for k in range(3)]
    f_psi = sp.lambdify(coords, psi, "mpmath")
    f_grad = sp.lambdify(coords, grad, "mpmath")
    return f_psi, f_grad


def _tensors(f_psi, f_grad, q, with_w):
    """X^{ijk}, U_tl^{ijk} (times w if with_w) at the point q = (r1, r2), as dicts of mpf (27 entries)."""
    r1v, r2v = q[:3], q[3:]
    rv = [r1v[i] - r2v[i] for i in range(3)]
    rr = mp.sqrt(sum(v * v for v in rv))
    n = [v / rr for v in rv]
    psi = f_psi(*q)
    grad = f_grad(*q)
    dr = [[(grad[k][i] - grad[k][3 + i]) / 2 for k in range(3)] for i in range(3)]      # d_r^i Psi^k
    U = {}
    for i, j, k in product(range(3), repeat=3):
        dij = 1 if i == j else 0
        U[i, j, k] = ((dij - n[i] * n[j]) * psi[k] / rr - n[j] * dr[i][k] - n[i] * dr[j][k]) / 8
    tr = [sum(U[l, l, k] for l in range(3)) for k in range(3)]
    for i, j, k in product(range(3), repeat=3):
        if i == j:
            U[i, j, k] -= tr[k] / 3
    if with_w:
        a1 = sum(v * v for v in r1v)
        a2 = sum(v * v for v in r2v)
        w = 4 * a1 * a2 / (a1 + a2) ** 2
        for key in U:
            U[key] *= w
    X = {}
    for i, j, k in product(range(3), repeat=3):
        dij = 1 if i == j else 0
        X[i, j, k] = (dij - 3 * n[i] * n[j]) / (2 * rr**3) * psi[k]
    return X, U


def residual(f_psi, f_grad, q, mode, h):
    """rho = X - (H - E) u at q, for mode 'none' (u = 0), 'U' (U_tl) or 'uD' (w U_tl); Laplacians by central
    differences with step h (mpmath, DPS digits)."""
    X, u0 = _tensors(f_psi, f_grad, q, mode == "uD")
    if mode == "none":
        return X
    lap = {key: mp.mpf(0) for key in u0}
    for m in range(6):
        qp = list(q)
        qm = list(q)
        qp[m] += h
        qm[m] -= h
        _, up = _tensors(f_psi, f_grad, qp, mode == "uD")
        _, um = _tensors(f_psi, f_grad, qm, mode == "uD")
        for key in u0:
            lap[key] += (up[key] - 2 * u0[key] + um[key]) / h**2
    r1v, r2v = q[:3], q[3:]
    a1 = mp.sqrt(sum(v * v for v in r1v))
    a2 = mp.sqrt(sum(v * v for v in r2v))
    a12 = mp.sqrt(sum((r1v[i] - r2v[i]) ** 2 for i in range(3)))
    vme = -Z / a1 - Z / a2 + 1 / a12 - E_MODEL
    return {key: X[key] - (-lap[key] / 2 + vme * u0[key]) for key in u0}


def t1_part(T):
    """el3_p_sym.parts' T1 (the 3P^o part) of a (3, 3, 3) dict: (3 T^{ill} - T^{lli})/10."""
    return [(3 * sum(T[i, l, l] for l in range(3)) - sum(T[l, l, i] for l in range(3))) / 10 for i in range(3)]


def _unit(v):
    v = [mp.mpf(c) for c in v]
    nv = mp.sqrt(sum(c * c for c in v))
    return [c / nv for c in v]


def part_model_check(log=print):
    mp.mp.dps = DPS
    out = {}
    for name, phi_text in MODELS.items():
        f_psi, f_grad = _model_functions(phi_text)
        res = {}
        for region in ("coalescence", "nucleus"):
            for mode in ("none", "U", "uD"):
                rows = []
                for t_text in TS:
                    t = mp.mpf(t_text)
                    mx = mx1 = mp.mpf(0)
                    for dtext in DIRECTIONS:
                        m = _unit(dtext)
                        if region == "coalescence":
                            R = [mp.mpf(v) for v in R_FIXED]
                            q = [R[i] + t * m[i] / 2 for i in range(3)] + [R[i] - t * m[i] / 2 for i in range(3)]
                        else:
                            q = [t * m[i] for i in range(3)] + [mp.mpf(v) for v in R2_FIXED]
                        rho = residual(f_psi, f_grad, q, mode, t * mp.mpf("1e-8"))
                        mx = max(mx, max(abs(v) for v in rho.values()))
                        mx1 = max(mx1, max(abs(v) for v in t1_part(rho)))
                    rows.append({"t": t_text, "max_abs": float(mx), "max_abs_t1": float(mx1),
                                 "t1_times": float(mx * t), "t2_times": float(mx * t * t),
                                 "T1_t1_times": float(mx1 * t), "T1_t2_times": float(mx1 * t * t)})
                res[f"{region}/{mode}"] = rows
                log(f"  part 4 {name} {region:11s} u={mode:4s}: max|rho| t = "
                    + ", ".join(f"{r_['t1_times']:.3e}" for r_ in rows) + "; max|rho| t^2 = "
                    + ", ".join(f"{r_['t2_times']:.3e}" for r_ in rows))
        out[name] = res
    return out


def readings(model):
    """The model check's verdicts: a term ~ t^-p shows as max|rho| t^p settling to a nonzero constant."""
    def settles(rows, key):
        v = [r_[key] for r_ in rows]
        return v[-1] > 0 and 0.5 < v[-1] / v[-2] < 2 and v[-1] > 1e-6

    def falls(rows, key):
        v = [r_[key] for r_ in rows]
        return all(v[i + 1] < 0.5 * v[i] for i in range(len(v) - 1))

    out = {}
    for name, res in model.items():
        out[name] = {
            "coalescence: X ~ t^-2": settles(res["coalescence/none"], "t2_times"),
            "coalescence: T1 part of X ~ t^-2": settles(res["coalescence/none"], "T1_t2_times"),
            "coalescence: U_tl leaves at most t^-1": settles(res["coalescence/U"], "t1_times")
            and falls(res["coalescence/U"], "t2_times"),
            "coalescence: u_D leaves at most t^-1": settles(res["coalescence/uD"], "t1_times")
            and falls(res["coalescence/uD"], "t2_times"),
            "coalescence: T1 part of u_D's rho at most t^-1": falls(res["coalescence/uD"], "T1_t2_times"),
            "nucleus: X bounded": falls(res["nucleus/none"], "t1_times"),
            "nucleus: U_tl leaves t^-2 (w needed)": settles(res["nucleus/U"], "t2_times"),
            "nucleus: u_D leaves at most t^-1": falls(res["nucleus/uD"], "t2_times"),
        }
    return out


def symmetry_check(log=print):
    """u_D is odd under exchange and under parity, and rotates as a rank-3 tensor (model F2, one point)."""
    mp.mp.dps = DPS
    f_psi, f_grad = _model_functions(MODELS["F2"])
    q = [mp.mpf(v) for v in ("0.4", "-0.3", "0.2", "-0.1", "0.5", "0.35")]
    _, u = _tensors(f_psi, f_grad, q, True)
    _, ux = _tensors(f_psi, f_grad, q[3:] + q[:3], True)
    _, up = _tensors(f_psi, f_grad, [-v for v in q], True)
    exch = max(abs(u[k] + ux[k]) for k in u)
    par = max(abs(u[k] + up[k]) for k in u)
    th = mp.mpf("0.7")
    Rm = [[mp.cos(th), -mp.sin(th), 0], [mp.sin(th), mp.cos(th), 0], [0, 0, 1]]
    rot = lambda v: [sum(Rm[i][j] * v[j] for j in range(3)) for i in range(3)]
    _, ur = _tensors(f_psi, f_grad, rot(q[:3]) + rot(q[3:]), True)
    rot_err = mp.mpf(0)
    for i, j, k in product(range(3), repeat=3):
        val = sum(Rm[i][a] * Rm[j][b] * Rm[k][c] * u[a, b, c] for a, b, c in product(range(3), repeat=3))
        rot_err = max(rot_err, abs(ur[i, j, k] - val))
    scale = max(abs(v) for v in u.values())
    log(f"  symmetries of u_D (model F2): exchange {float(exch / scale):.1e}, parity {float(par / scale):.1e}, "
        f"rotation {float(rot_err / scale):.1e} (relative to max |u_D| = {float(scale):.3e})")
    return {"exchange_odd": float(exch / scale), "parity_odd": float(par / scale),
            "rotation": float(rot_err / scale)}


def main(argv=None):
    t0 = time.time()
    log = print
    log("Stage D12: an explicit u for the Q_D sources of 2^3P (helium/w5/d12_qd_uc.py)")
    ans = part_ansatz(log)
    ff = part_field_form(log)
    sym = symmetry_check(log)
    model = part_model_check(log)
    rd = readings(model)
    for name, r_ in rd.items():
        for key, val in r_.items():
            log(f"  reading {name}: {key}: {val}")
    passed = (ans["rank"] == 3 and ans["identity_all_27"] and ans["traceless"] and ans["symmetric"]
              and ans["control_QB_E_k"] == ["1"] and ff["field_form_equals_MA"] and ff["trace_with_cusp_is_O_r"]
              and max(sym.values()) < 1e-30 and all(all(r_.values()) for r_ in rd.values()))
    out = {"stage": "D12", "task": "W5", "run": 78, "what": "u_D for the Q_D sources of the 2^3P spin rows",
           "u_D": "w U_tl; U^{ijk} = (1/8)[(delta^ij - n^i n^j) Psi^k/|r| - n^j d_r^i Psi^k - n^i d_r^j Psi^k], "
                  "d_r = (grad1 - grad2)/2, n = r/|r|, r = r1 - r2; U_tl = U - (1/3) delta^ij U^{llk}; "
                  "w = 4 r1^2 r2^2/(r1^2 + r2^2)^2",
           "ansatz": ans, "field_form": ff, "symmetries": sym, "model_check": model, "readings": rd,
           "dps": DPS, "models": MODELS, "E_model": str(E_MODEL), "all_pass": bool(passed),
           "seconds": round(time.time() - t0)}
    OUT_JSON.write_text(json.dumps(out, indent=1) + "\n")
    log(f"  all parts pass: {passed} ({out['seconds']} s); written {OUT_JSON.name}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
